//! planet-tui — attach to planetd and explore the persistent world.

mod render;

use anyhow::{anyhow, Context, Result};
use clap::{Parser, ValueEnum};
use crossterm::event::{self, Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use crossterm::execute;
use crossterm::terminal::{disable_raw_mode, enable_raw_mode, EnterAlternateScreen, LeaveAlternateScreen};
use planet_core::protocol::*;
use ratatui::backend::{CrosstermBackend, TestBackend};
use ratatui::style::Color;
use ratatui::Terminal;
use render::ColorMode;
use std::fs;
use std::io::{self, Write as IoWrite};
use std::os::unix::net::UnixStream;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

#[derive(Parser, Debug)]
#[command(name = "planet-tui", version, about = "Graphical terminal client for the TERRA persistent planet")]
struct Args {
    #[arg(long, default_value = "/srv/raid/planet-sim/planetd.sock")]
    socket: PathBuf,
    /// Colour mode for the Braille globe: auto, truecolor or 256.
    #[arg(long, default_value = "auto")]
    color: ColorArg,
    /// Start with a fixed globe instead of slow auto-rotation.
    #[arg(long)]
    no_auto_rotate: bool,
    /// Render one frame to a JSON cell grid (for screenshots/tests) and exit.
    #[arg(long)]
    dump_cells: Option<PathBuf>,
    #[arg(long, default_value_t = 160)]
    dump_width: u16,
    #[arg(long, default_value_t = 45)]
    dump_height: u16,
    /// Layer slot 0..20 to select on startup / for --dump-cells (default 4 = Biomes).
    #[arg(long, default_value_t = 4)]
    layer: usize,
    /// Auto-detach after this many seconds (0 = run until q). Useful for smoke tests.
    #[arg(long, default_value_t = 0.0)]
    duration: f64,
    /// With --dump-cells: render the equirectangular map view instead of the globe.
    #[arg(long)]
    dump_map: bool,
    /// With --dump-cells: centre longitude of the fixed view.
    #[arg(long, default_value_t = 10.0)]
    dump_lon: f32,
    /// With --dump-cells: centre latitude of the fixed view.
    #[arg(long, default_value_t = 22.0)]
    dump_lat: f32,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum ColorArg {
    Auto,
    Truecolor,
    #[value(name = "256")]
    Ansi256,
}

pub struct WindParticle {
    pub lon: f32,
    pub lat: f32,
    pub age: f32,
    pub max_age: f32,
}

pub struct App {
    pub snapshot: Option<Snapshot>,
    pub layer: usize,
    pub center_lon: f32,
    pub center_lat: f32,
    pub auto_rotate: bool,
    pub terminator: bool,
    pub map_mode: bool,
    pub help: bool,
    pub zen: bool,
    pub connected: bool,
    pub toast: Option<(String, Instant)>,
    pub color_mode: ColorMode,
    pub star_seed: u64,
    pub wind_particles: Vec<WindParticle>,
    pub socket_display: String,
    rng: u64,
}

impl App {
    fn new(mode: ColorMode, socket_display: String, auto_rotate: bool, layer: usize) -> Self {
        let seed = SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_nanos() as u64).unwrap_or(0x9e3779b97f4a7c15);
        let mut app = Self {
            snapshot: None,
            layer: layer % N_DISPLAY_LAYERS,
            center_lon: 10.0,
            center_lat: 22.0,
            auto_rotate,
            terminator: true,
            map_mode: false,
            help: false,
            zen: false,
            connected: false,
            toast: None,
            color_mode: mode,
            star_seed: seed,
            wind_particles: Vec::new(),
            socket_display,
            rng: seed | 1,
        };
        app.init_wind_particles();
        app
    }

    fn next_rand(&mut self) -> f32 {
        // xorshift64* — visual only.
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        let v = self.rng.wrapping_mul(0x2545F4914F6CDD1D);
        ((v >> 40) as f32) / ((1u32 << 24) as f32)
    }

    fn init_wind_particles(&mut self) {
        self.wind_particles.clear();
        for _ in 0..260 {
            let lon = self.next_rand() * 360.0 - 180.0;
            let lat = self.next_rand() * 150.0 - 75.0;
            let max_age = 2.0 + self.next_rand() * 4.0;
            let age = self.next_rand() * max_age;
            self.wind_particles.push(WindParticle { lon, lat, age, max_age });
        }
    }

    fn wrap_lon(lon: f32) -> f32 {
        let mut l = lon;
        while l > 180.0 { l -= 360.0; }
        while l < -180.0 { l += 360.0; }
        l
    }

    fn advance_wind(&mut self, dt: f32) {
        if self.wind_particles.is_empty() {
            self.init_wind_particles();
        }
        let Some(snap) = self.snapshot.as_ref() else { return };
        let sw = snap.grid_w as usize;
        let sh = snap.grid_h as usize;
        let layers = &snap.layers;
        let mut rng = self.rng;
        let mut nrand = || -> f32 {
            rng ^= rng >> 12;
            rng ^= rng << 25;
            rng ^= rng >> 27;
            let v = rng.wrapping_mul(0x2545F4914F6CDD1D);
            ((v >> 40) as f32) / ((1u32 << 24) as f32)
        };
        let dl = render::snapshot_layer(self.layer);
        for p in self.wind_particles.iter_mut() {
            let (u, v) = if dl == L_CURR {
                render::sample_current_from_layers(layers, sw, sh, p.lat, p.lon)
            } else if dl == L_ATM_SPEED {
                render::sample_atm_wind_from_layers(layers, sw, sh, p.lat, p.lon)
            } else {
                render::sample_wind_from_layers(layers, sw, sh, p.lat, p.lon)
            };
            let cl = (p.lat.to_radians().cos()).abs().max(0.25);
            let gain = if dl == L_CURR { 35.0 } else if dl == L_ATM_SPEED { 0.35 } else { 1.55 };
            p.lon = Self::wrap_lon(p.lon + u * dt * gain / cl);
            p.lat = (p.lat + v * dt * gain).clamp(-88.0, 88.0);
            p.age += dt;
            if p.age >= p.max_age {
                p.lon = nrand() * 360.0 - 180.0;
                p.lat = nrand() * 150.0 - 75.0;
                p.max_age = 2.0 + nrand() * 4.0;
                p.age = 0.0;
            }
        }
        self.rng = rng;
    }

    fn set_toast(&mut self, msg: impl Into<String>) {
        self.toast = Some((msg.into(), Instant::now()));
    }

    fn apply_snapshot(&mut self, snap: Snapshot) {
        if self.snapshot.is_none() {
            // First snapshot: keep a nice default view.
            self.center_lon = 10.0;
            self.center_lat = 22.0;
        }
        self.snapshot = Some(snap);
    }

    fn handle_net(&mut self, ev: NetEvent) {
        match ev {
            NetEvent::Snapshot(s) => self.apply_snapshot(*s),
            NetEvent::Ack { message } => self.set_toast(message),
            NetEvent::Connected => {}
            NetEvent::Disconnected => {}
        }
    }

    /// Returns true when the user wants to detach.
    fn handle_key(&mut self, key: KeyEvent, shared: &Shared, duration: f64) -> bool {
        let _ = duration;
        if self.help {
            self.help = false;
            return false;
        }
        let Some(snap) = self.snapshot.as_ref() else { return false };
        let paused = snap.paused;
        let speed = snap.speed;
        match key.code {
            KeyCode::Char('q') | KeyCode::Esc => return true,
            KeyCode::Char('?') => self.help = true,
            KeyCode::Char(' ') => {
                let _ = send_req(shared, &Request::SetPaused { paused: !paused });
            }
            KeyCode::Char('+') | KeyCode::Char('=') => {
                let ns = next_speed(speed, true);
                let _ = send_req(shared, &Request::SetSpeed { speed: ns });
            }
            KeyCode::Char('-') | KeyCode::Char('_') => {
                let ns = next_speed(speed, false);
                let _ = send_req(shared, &Request::SetSpeed { speed: ns });
            }
            KeyCode::Char(c @ '0'..='9') => {
                self.layer = if c == '0' { 9 } else { c as usize - '1' as usize };
                let name = render::LAYERS[self.layer].name;
                self.set_toast(format!("Layer · {name}"));
            }
            KeyCode::Tab | KeyCode::Char(']') => {
                self.layer = (self.layer + 1) % N_DISPLAY_LAYERS;
                self.set_toast(format!("Layer · {}", render::LAYERS[self.layer].name));
            }
            KeyCode::BackTab | KeyCode::Char('[') => {
                self.layer = (self.layer + N_DISPLAY_LAYERS - 1) % N_DISPLAY_LAYERS;
                self.set_toast(format!("Layer · {}", render::LAYERS[self.layer].name));
            }
            KeyCode::Left => self.center_lon = Self::wrap_lon(self.center_lon - 8.0),
            KeyCode::Right => self.center_lon = Self::wrap_lon(self.center_lon + 8.0),
            KeyCode::Up => self.center_lat = (self.center_lat + 6.0).min(85.0),
            KeyCode::Down => self.center_lat = (self.center_lat - 6.0).max(-85.0),
            KeyCode::Char('a') => {
                self.auto_rotate = !self.auto_rotate;
                self.set_toast(if self.auto_rotate { "Auto-rotation on" } else { "Auto-rotation off" });
            }
            KeyCode::Char('t') => {
                self.terminator = !self.terminator;
                self.set_toast(if self.terminator { "Day/night terminator on" } else { "Day/night terminator off" });
            }
            KeyCode::Char('g') => {
                self.map_mode = !self.map_mode;
                self.set_toast(if self.map_mode { "Equirectangular map" } else { "Orthographic globe" });
            }
            KeyCode::Char('z') => self.zen = !self.zen,
            KeyCode::Char('p') => {
                self.layer = 10; // display slot 10 = Tectonics
                self.set_toast("Layer · Tectonic plates");
            }
            KeyCode::Char('o') => {
                self.layer = 11; // display slot 11 = Ocean currents
                self.set_toast("Layer · Ocean currents");
            }
            KeyCode::Char('d') => {
                self.layer = 12; // display slot 12 = Deep ocean
                self.set_toast("Layer · Deep ocean");
            }
            KeyCode::Char('i') => {
                self.layer = 13; // display slot 13 = Ice sheets
                self.set_toast("Layer · Ice sheets");
            }
            KeyCode::Char('j') => {
                self.layer = 14; // display slot 14 = Upper air / jet
                self.set_toast("Layer · Upper air");
            }
            KeyCode::Char('m') => {
                self.layer = 15; // display slot 15 = Marine life
                self.set_toast("Layer · Marine life");
            }
            KeyCode::Char('f') => {
                self.layer = 16; // display slot 16 = Soil & fire
                self.set_toast("Layer · Soil & fire");
            }
            KeyCode::Char('v') => {
                self.layer = 17; // display slot 17 = Volcanism / plumes
                self.set_toast("Layer · Volcanism");
            }
            KeyCode::Char('b') => {
                self.layer = 18; // display slot 18 = Ocean biogeochemistry / O2
                self.set_toast("Layer · Ocean BGC");
            }
            KeyCode::Char('e') => {
                self.layer = 19; // display slot 19 = Ecosystems / biodiversity
                self.set_toast("Layer · Ecosystems");
            }
            KeyCode::Char('k') => {
                self.layer = 20; // display slot 20 = Deep ocean currents
                self.set_toast("Layer · Deep currents");
            }
            KeyCode::Char('x') => {
                self.layer = 21; // display slot 21 = Cloud water / microphysics
                self.set_toast("Layer · Cloud water");
            }
            KeyCode::Char('y') => {
                self.layer = 22; // display slot 22 = Hydrology / lake depth
                self.set_toast("Layer · Hydrology");
            }
            KeyCode::Char('w') => {
                self.layer = 23; // display slot 23 = Civilisation / population
                self.set_toast("Layer · Civilisation");
            }
            KeyCode::Char('s') => {
                let _ = send_req(shared, &Request::Save);
            }
            KeyCode::Char('r') | KeyCode::Char('l') | KeyCode::Char('h') | KeyCode::Char('c') | KeyCode::Char('n') => {
                let kind = match key.code {
                    KeyCode::Char('r') => TerraformKind::RaiseLand,
                    KeyCode::Char('l') => TerraformKind::LowerLand,
                    KeyCode::Char('h') => TerraformKind::Warm,
                    KeyCode::Char('c') => TerraformKind::Cool,
                    _ => TerraformKind::Rain,
                };
                let _ = send_req(shared, &Request::Terraform { lat: self.center_lat, lon: self.center_lon, radius_deg: 4.0, kind });
            }
            _ => {}
        }
        false
    }
}

// ---------------------------------------------------------------------------
// Networking
// ---------------------------------------------------------------------------
#[derive(Clone)]
struct Shared {
    stream: Arc<Mutex<Option<UnixStream>>>,
    connected: Arc<AtomicBool>,
}

enum NetEvent {
    Snapshot(Box<Snapshot>),
    Ack { message: String },
    Connected,
    Disconnected,
}

fn send_req(shared: &Shared, req: &Request) -> bool {
    let guard = match shared.stream.lock() {
        Ok(g) => g,
        Err(_) => return false,
    };
    let Some(s) = guard.as_ref() else { return false };
    match s.try_clone() {
        Ok(mut w) => write_frame(&mut w, req).is_ok(),
        Err(_) => false,
    }
}

fn spawn_net(socket: PathBuf, tx: Sender<NetEvent>, client_name: String) -> Shared {
    let shared = Shared { stream: Arc::new(Mutex::new(None)), connected: Arc::new(AtomicBool::new(false)) };
    let sh = shared.clone();
    std::thread::spawn(move || loop {
        match UnixStream::connect(&socket) {
            Ok(mut s) => {
                if write_frame(&mut s, &Request::Hello { client: client_name.clone() }).is_err() {
                    std::thread::sleep(Duration::from_millis(600));
                    continue;
                }
                match s.try_clone() {
                    Ok(clone) => {
                        if let Ok(mut g) = sh.stream.lock() {
                            *g = Some(clone);
                        }
                        sh.connected.store(true, Ordering::Relaxed);
                        let _ = tx.send(NetEvent::Connected);
                    }
                    Err(_) => {
                        std::thread::sleep(Duration::from_millis(600));
                        continue;
                    }
                }
                loop {
                    match read_frame::<ServerMsg>(&mut s) {
                        Ok(ServerMsg::Snapshot(snap)) => {
                            if tx.send(NetEvent::Snapshot(snap)).is_err() {
                                return;
                            }
                        }
                        Ok(ServerMsg::Ack { ok: _, message }) => {
                            let _ = tx.send(NetEvent::Ack { message });
                        }
                        Ok(ServerMsg::Status(_)) => {}
                        Ok(_) => {}
                        Err(_) => break,
                    }
                }
                if let Ok(mut g) = sh.stream.lock() {
                    *g = None;
                }
                sh.connected.store(false, Ordering::Relaxed);
                let _ = tx.send(NetEvent::Disconnected);
            }
            Err(_) => {}
        }
        std::thread::sleep(Duration::from_millis(600));
    });
    shared
}

// ---------------------------------------------------------------------------
// Screenshot / cell-dump support
// ---------------------------------------------------------------------------
fn color_rgb(c: Color, default: [u8; 3]) -> [u8; 3] {
    match c {
        Color::Rgb(r, g, b) => [r, g, b],
        Color::Reset => default,
        Color::Black => [0, 0, 0],
        Color::White => [255, 255, 255],
        Color::Red => [205, 49, 49],
        Color::Green => [13, 188, 121],
        Color::Yellow => [229, 229, 16],
        Color::Blue => [36, 114, 200],
        Color::Magenta => [188, 63, 188],
        Color::Cyan => [17, 168, 205],
        Color::Gray => [204, 204, 204],
        Color::DarkGray => [118, 118, 118],
        Color::LightRed => [241, 76, 76],
        Color::LightGreen => [35, 209, 139],
        Color::LightYellow => [245, 245, 67],
        Color::LightBlue => [59, 142, 234],
        Color::LightMagenta => [214, 112, 214],
        Color::LightCyan => [41, 184, 219],
        Color::Indexed(i) => indexed_rgb(i),
    }
}

fn indexed_rgb(i: u8) -> [u8; 3] {
    const ANSI16: [[u8; 3]; 16] = [
        [0, 0, 0], [205, 49, 49], [13, 188, 121], [229, 229, 16], [36, 114, 200], [188, 63, 188], [17, 168, 205], [204, 204, 204],
        [118, 118, 118], [241, 76, 76], [35, 209, 139], [245, 245, 67], [59, 142, 234], [214, 112, 214], [41, 184, 219], [229, 229, 229],
    ];
    if i < 16 {
        return ANSI16[i as usize];
    }
    if i >= 232 {
        let g = 8 + (i as u16 - 232) * 10;
        return [g as u8, g as u8, g as u8];
    }
    let n = i - 16;
    let levels = [0u8, 95, 135, 175, 215, 255];
    let r = levels[(n / 36) as usize % 6];
    let g = levels[(n / 6) as usize % 6];
    let b = levels[(n % 6) as usize];
    [r, g, b]
}

fn json_escape(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn fetch_snapshot_blocking(socket: &Path, timeout: Duration) -> Result<Snapshot> {
    let deadline = Instant::now() + timeout;
    let mut stream = loop {
        match UnixStream::connect(socket) {
            Ok(s) => break s,
            Err(e) => {
                if Instant::now() >= deadline {
                    return Err(anyhow!("connect to {}: {e}", socket.display()));
                }
                std::thread::sleep(Duration::from_millis(150));
            }
        }
    };
    write_frame(&mut stream, &Request::Hello { client: "tui-dump".into() })?;
    stream.set_read_timeout(Some(Duration::from_millis(500))).ok();
    loop {
        if Instant::now() >= deadline {
            return Err(anyhow!("timed out waiting for a snapshot from planetd"));
        }
        match read_frame::<ServerMsg>(&mut stream) {
            Ok(ServerMsg::Snapshot(snap)) => return Ok(*snap),
            Ok(_) => continue,
            Err(e) if e.kind() == io::ErrorKind::WouldBlock || e.kind() == io::ErrorKind::TimedOut => continue,
            Err(e) => return Err(anyhow!("read snapshot: {e}")),
        }
    }
}

fn run_dump(args: &Args, path: &Path) -> Result<()> {
    let snap = fetch_snapshot_blocking(&args.socket, Duration::from_secs(8))?;
    let mode = match args.color {
        ColorArg::Ansi256 => ColorMode::Ansi256,
        _ => ColorMode::TrueColor,
    };
    let mut app = App::new(mode, args.socket.display().to_string(), false, args.layer);
    app.connected = true;
    app.apply_snapshot(snap);
    // Fixed, reproducible view for screenshots.
    app.auto_rotate = false;
    app.map_mode = args.dump_map;
    app.center_lon = args.dump_lon;
    app.center_lat = args.dump_lat;
    app.advance_wind(0.0);

    let w = args.dump_width.max(40);
    let h = args.dump_height.max(18);
    let backend = TestBackend::new(w, h);
    let mut terminal = Terminal::new(backend)?;
    terminal.draw(|f| render::draw_ui(f, &app))?;
    let buf = terminal.backend().buffer();
    let (bw, bh) = (buf.area.width as usize, buf.area.height as usize);
    let mut out = String::new();
    out.push_str(&format!("{{\"width\":{bw},\"height\":{bh},\"cells\":["));
    let mut first = true;
    for y in 0..bh {
        for x in 0..bw {
            let cell = &buf.content[y * bw + x];
            let f = color_rgb(cell.fg, [232, 239, 255]);
            let b = color_rgb(cell.bg, [9, 14, 28]);
            if !first {
                out.push(',');
            }
            first = false;
            out.push_str(&format!(
                "{{\"x\":{x},\"y\":{y},\"s\":\"{}\",\"fg\":[{},{},{}],\"bg\":[{},{},{}]}}",
                json_escape(cell.symbol()), f[0], f[1], f[2], b[0], b[1], b[2]
            ));
        }
    }
    out.push_str("]}");
    fs::write(path, out).with_context(|| format!("write {}", path.display()))?;
    println!("wrote {} cells to {}", bw * bh, path.display());
    Ok(())
}

// ---------------------------------------------------------------------------
// Live TUI
// ---------------------------------------------------------------------------
fn run_live(args: &Args) -> Result<()> {
    let mode = match args.color {
        ColorArg::Truecolor => ColorMode::TrueColor,
        ColorArg::Ansi256 => ColorMode::Ansi256,
        ColorArg::Auto => ColorMode::from_env(),
    };
    let (tx, rx): (Sender<NetEvent>, Receiver<NetEvent>) = mpsc::channel();
    let term = std::env::var("TERM").unwrap_or_else(|_| "?".into());
    let colorterm = std::env::var("COLORTERM").unwrap_or_else(|_| "-".into());
    let client_name = format!("tui-{}[{:?} term={} colorterm={}]", std::process::id(), mode, term, colorterm);
    let shared = spawn_net(args.socket.clone(), tx, client_name);
    let mut app = App::new(mode, args.socket.display().to_string(), !args.no_auto_rotate, args.layer);

    enable_raw_mode()?;
    let mut stdout = io::stdout();
    execute!(stdout, EnterAlternateScreen)?;
    let backend = CrosstermBackend::new(stdout);
    let mut terminal = Terminal::new(backend)?;
    terminal.clear().ok();

    let started = Instant::now();
    let mut last_frame = Instant::now();
    let result: Result<()> = (|| {
        loop {
            while let Ok(ev) = rx.try_recv() {
                app.handle_net(ev);
            }
            app.connected = shared.connected.load(Ordering::Relaxed);
            let now = Instant::now();
            let dt = now.duration_since(last_frame).as_secs_f32().min(0.1);
            last_frame = now;
            if app.auto_rotate && app.snapshot.is_some() && !app.help {
                app.center_lon = App::wrap_lon(app.center_lon + dt * 3.2);
            }
            let vdl = render::snapshot_layer(app.layer);
            if vdl == L_WIND || vdl == L_CURR || vdl == L_ATM_SPEED {
                app.advance_wind(dt);
            }
            if args.duration > 0.0 && started.elapsed().as_secs_f64() >= args.duration {
                break;
            }
            terminal.draw(|f| render::draw_ui(f, &app))?;

            if event::poll(Duration::from_millis(16))? {
                match event::read()? {
                    Event::Key(key) if matches!(key.kind, KeyEventKind::Press | KeyEventKind::Repeat) => {
                        if key.modifiers.contains(KeyModifiers::CONTROL) && key.code == KeyCode::Char('c') {
                            break;
                        }
                        if app.handle_key(key, &shared, args.duration) {
                            break;
                        }
                    }
                    _ => {}
                }
            }
        }
        Ok(())
    })();

    let _ = disable_raw_mode();
    let _ = execute!(terminal.backend_mut(), LeaveAlternateScreen);
    let _ = terminal.show_cursor();
    result
}

fn main() -> Result<()> {
    let args = Args::parse();
    if let Some(path) = &args.dump_cells {
        return run_dump(&args, path);
    }
    run_live(&args)
}

// Keep `IoWrite` import alive for future log-file support.
#[allow(dead_code)]
fn _unused_write(_w: &mut dyn IoWrite) {}
