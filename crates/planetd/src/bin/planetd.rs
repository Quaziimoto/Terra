//! planetd — persistent TERRA world daemon.
//!
//! Owns the authoritative simulation, advances it in wall-clock time, writes
//! checkpoints to disk and serves snapshots/controls over a Unix socket.

use anyhow::{anyhow, Context, Result};
use clap::Parser;
use planet_core::persist;
use planet_core::protocol::*;
use planet_core::world::{date_label, World};
use std::collections::{HashMap, HashSet, VecDeque};
use std::fs;
use std::io;
use std::os::unix::fs::PermissionsExt;
use std::os::unix::net::{UnixListener, UnixStream};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::{self, Receiver, Sender, TryRecvError};
use std::sync::Arc;
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};
use tracing::{info, warn};

#[derive(Parser, Debug)]
#[command(name = "planetd", version, about = "Persistent TERRA planet daemon")]
struct Args {
    /// Root directory for world data (checkpoints, journal, history, events).
    #[arg(long, default_value = "/srv/raid/planet-sim")]
    data_dir: PathBuf,
    /// World name / subdirectory.
    #[arg(long, default_value = "terra")]
    world: String,
    /// Unix socket for TUI and planetctl clients.
    #[arg(long, default_value = "/srv/raid/planet-sim/planetd.sock")]
    socket: PathBuf,
    /// Grid width in cells.
    #[arg(long, default_value_t = 720)]
    width: usize,
    /// Grid height in cells.
    #[arg(long, default_value_t = 360)]
    height: usize,
    /// World-generation seed (only used when creating a new world).
    #[arg(long, default_value_t = 20261227)]
    seed: u64,
    /// Rayon worker threads for the simulation.
    #[arg(long, default_value_t = 12)]
    threads: usize,
    /// Fast-forward at most this many simulated days when restarting after downtime.
    #[arg(long, default_value_t = 30.0)]
    offline_cap_days: f64,
    /// Checkpoint at least every N ticks (and at least 10 s wall time).
    #[arg(long, default_value_t = 20)]
    checkpoint_every: u64,
    /// Years of climate spin-up when creating a new world.
    #[arg(long, default_value_t = 2.0)]
    spinup_years: f64,
    /// Initial speed for a newly created world.
    #[arg(long, default_value_t = 4.0)]
    speed: f32,
    /// Create a new world if needed, save it, and exit.
    #[arg(long)]
    init_only: bool,
    /// Delete the existing world directory before starting (destructive).
    #[arg(long)]
    reset: bool,
}

enum Ev {
    Register { id: u64, tx: Sender<ServerMsg> },
    Request { id: u64, req: Request },
    Disconnect { id: u64 },
}

fn unix_now() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)
}

struct RateMeter {
    start: Instant,
    ticks: VecDeque<Instant>,
}
impl RateMeter {
    fn new() -> Self {
        Self { start: Instant::now(), ticks: VecDeque::new() }
    }
    fn record(&mut self) {
        self.ticks.push_back(Instant::now());
    }
    fn tps(&mut self) -> f32 {
        let now = Instant::now();
        while let Some(&front) = self.ticks.front() {
            if now.duration_since(front) > Duration::from_secs(8) {
                self.ticks.pop_front();
            } else {
                break;
            }
        }
        let window = now.duration_since(self.start).as_secs_f64().clamp(0.5, 8.0);
        (self.ticks.len() as f64 / window) as f32
    }
}

fn handle_client_read(mut stream: UnixStream, in_tx: Sender<Ev>, id: u64, out_tx: Sender<ServerMsg>) {
    if in_tx.send(Ev::Register { id, tx: out_tx }).is_err() {
        return;
    }
    loop {
        match read_frame::<Request>(&mut stream) {
            Ok(req) => {
                if in_tx.send(Ev::Request { id, req }).is_err() {
                    break;
                }
            }
            Err(e) => {
                if e.kind() != io::ErrorKind::UnexpectedEof && e.kind() != io::ErrorKind::ConnectionReset {
                    // Malformed or abandoned client: simply disconnect.
                }
                break;
            }
        }
    }
    let _ = in_tx.send(Ev::Disconnect { id });
}

fn handle_client_write(mut stream: UnixStream, out_rx: Receiver<ServerMsg>) {
    while let Ok(msg) = out_rx.recv() {
        if write_frame(&mut stream, &msg).is_err() {
            let _ = stream.shutdown(std::net::Shutdown::Both);
            break;
        }
    }
    let _ = stream.shutdown(std::net::Shutdown::Both);
}

fn status_info(world: &World, paused: bool, actual_tps: f32, viewers: u32, last_saved_wall: u64, last_checkpoint_tick: u64) -> StatusInfo {
    let m = &world.last_metrics;
    let now = unix_now();
    StatusInfo {
        world_name: world.name.clone(),
        tick: world.tick,
        date_label: date_label(world.tick),
        paused,
        speed: world.speed,
        target_tps: if paused { 0.0 } else { (BASE_TICKS_PER_SEC as f32) * world.speed },
        actual_tps,
        viewers,
        mean_temp_c: m.mean_temp_c,
        ice_fraction: m.ice_fraction,
        land_fraction: m.land_fraction,
        last_checkpoint_tick,
        last_save_age_s: now.saturating_sub(last_saved_wall) as f32,
        civ_population_millions: world.civ_pop_millions,
        civ_emissions_gtc_yr: world.civ_emissions_gtc_yr,
        civ_stage: world.civ_stage,
    }
}

fn send_msg(clients: &HashMap<u64, Sender<ServerMsg>>, id: u64, msg: ServerMsg) {
    if let Some(tx) = clients.get(&id) {
        let _ = tx.send(msg);
    }
}

fn main() -> Result<()> {
    let args = Args::parse();
    tracing_subscriber::fmt()
        .with_env_filter(tracing_subscriber::EnvFilter::try_from_default_env().unwrap_or_else(|_| "info".into()))
        .with_target(false)
        .compact()
        .init();

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.max(1))
        .build_global()
        .map_err(|e| anyhow!("rayon pool: {e}"))?;

    fs::create_dir_all(&args.data_dir).with_context(|| format!("create {}", args.data_dir.display()))?;
    let wdir = persist::world_dir(&args.data_dir, &args.world);
    if args.reset && wdir.exists() {
        info!("removing existing world directory {} (--reset)", wdir.display());
        fs::remove_dir_all(&wdir)?;
    }
    fs::create_dir_all(persist::checkpoint_dir(&args.data_dir, &args.world))?;

    let wall_start = unix_now();
    let loaded = persist::load_latest(&args.data_dir, &args.world).context("load checkpoint")?;
    let mut last_checkpoint_tick;
    let mut last_saved_wall;
    let mut world;
    let mut created = false;
    let mut offline_ticks = 0u64;

    match loaded {
        Some(l) => {
            world = l.world;
            last_checkpoint_tick = world.tick;
            last_saved_wall = l.saved_wall_unix;
            info!(
                "loaded {} at tick {} ({}) from {} (saved {} s ago)",
                world.name,
                world.tick,
                date_label(world.tick),
                l.path.display(),
                wall_start.saturating_sub(l.saved_wall_unix)
            );
        }
        None => {
            created = true;
            info!("no checkpoint found; creating new world '{}' ({}x{}, seed {})", args.world, args.width, args.height, args.seed);
            let t0 = Instant::now();
            let mut w = World::new(args.width, args.height, args.seed, &args.world);
            w.speed = args.speed.clamp(0.0, 128.0);
            let spin_ticks = (args.spinup_years.max(0.0) * 365.25 * TICKS_PER_DAY as f64).round() as u64;
            info!("terrain ready in {:.2}s; spinning up {} ticks ({:.1} years) on {} threads", t0.elapsed().as_secs_f64(), spin_ticks, args.spinup_years, args.threads);
            let spin_start = Instant::now();
            for k in 1..=spin_ticks {
                w.step();
                if k % 1460 == 0 {
                    let m = &w.last_metrics;
                    info!(
                        "spin-up {:.1}% · {} · T={:.2}°C · ice={:.1}% · rain={:.2} mm/d · biomass={:.0} Gt C · {:.1}s",
                        100.0 * k as f64 / spin_ticks.max(1) as f64,
                        date_label(w.tick),
                        m.mean_temp_c,
                        m.ice_fraction * 100.0,
                        m.mean_precip_mm_day,
                        m.total_biomass_gt,
                        spin_start.elapsed().as_secs_f64()
                    );
                }
            }
            w.clear_chronicle();
            w.add_event(EventKind::Info, format!("World '{}' awakened after {:.1} years of spin-up.", args.world, args.spinup_years));
            let evs = std::mem::take(&mut w.pending_events);
            let _ = persist::append_events(&args.data_dir, &args.world, &evs);
            let path = persist::save_checkpoint(&args.data_dir, &args.world, &w, unix_now())?;
            info!("init saved {} (tick {}); spin-up took {:.1}s", path.display(), w.tick, spin_start.elapsed().as_secs_f64());
            last_checkpoint_tick = w.tick;
            last_saved_wall = unix_now();
            world = w;
        }
    }

    if !created && !args.init_only {
        // Persistent offline progression: fast-forward wall-clock time while no daemon ran.
        let now = unix_now();
        let gap_s = now.saturating_sub(last_saved_wall) as f64;
        let cap_days = args.offline_cap_days.max(0.0);
        let days_per_sec = BASE_TICKS_PER_SEC * 0.25;
        let sim_days = (gap_s * days_per_sec).min(cap_days);
        offline_ticks = (sim_days * TICKS_PER_DAY as f64).floor() as u64;
        if offline_ticks > 0 {
            let t0 = Instant::now();
            info!("offline gap {} s → fast-forwarding {} ticks ({:.2} sim days, cap {:.0} days)", gap_s as u64, offline_ticks, offline_ticks as f64 * 0.25, cap_days);
            for k in 1..=offline_ticks {
                world.step();
                if k % 40 == 0 {
                    let evs = std::mem::take(&mut world.pending_events);
                    let _ = persist::append_events(&args.data_dir, &args.world, &evs);
                }
            }
            world.add_event(EventKind::Info, format!("Fast-forwarded {:.1} sim days while detached.", offline_ticks as f64 * 0.25));
            let evs = std::mem::take(&mut world.pending_events);
            let _ = persist::append_events(&args.data_dir, &args.world, &evs);
            last_saved_wall = unix_now();
            let _ = persist::save_checkpoint(&args.data_dir, &args.world, &world, last_saved_wall);
            last_checkpoint_tick = world.tick;
            info!("offline catch-up done in {:.1}s → tick {} ({})", t0.elapsed().as_secs_f64(), world.tick, date_label(world.tick));
        }
    }

    if args.init_only {
        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("init --init-only tick {}", world.tick));
        info!("init-only complete at tick {} ({})", world.tick, date_label(world.tick));
        return Ok(());
    }

    // --- IPC server -----------------------------------------------------------
    if let Some(parent) = args.socket.parent() {
        fs::create_dir_all(parent).ok();
    }
    if args.socket.exists() {
        let _ = fs::remove_file(&args.socket);
    }
    let listener = UnixListener::bind(&args.socket).with_context(|| format!("bind {}", args.socket.display()))?;
    let _ = fs::set_permissions(&args.socket, fs::Permissions::from_mode(0o660));
    info!("listening on {}", args.socket.display());

    let stop = Arc::new(AtomicBool::new(false));
    signal_hook::flag::register(signal_hook::consts::SIGTERM, stop.clone()).ok();
    signal_hook::flag::register(signal_hook::consts::SIGINT, stop.clone()).ok();

    let (in_tx, in_rx) = mpsc::channel::<Ev>();
    let accept_stop = stop.clone();
    let accept_socket = args.socket.clone();
    let accept_thread = thread::spawn(move || {
        let _ = listener.set_nonblocking(true);
        let next_id = AtomicU64::new(1);
        while !accept_stop.load(Ordering::Relaxed) {
            match listener.accept() {
                Ok((stream, _addr)) => {
                    let _ = stream.set_nonblocking(false);
                    let id = next_id.fetch_add(1, Ordering::Relaxed);
                    let (out_tx, out_rx) = mpsc::channel::<ServerMsg>();
                    match stream.try_clone() {
                        Ok(wstream) => {
                            let rtx = in_tx.clone();
                            let otx = out_tx.clone();
                            thread::spawn(move || handle_client_write(wstream, out_rx));
                            thread::spawn(move || handle_client_read(stream, rtx, id, otx));
                        }
                        Err(e) => warn!("client clone failed: {e}"),
                    }
                }
                Err(e) if e.kind() == io::ErrorKind::WouldBlock => {
                    thread::sleep(Duration::from_millis(25));
                }
                Err(e) => {
                    warn!("accept error: {e}");
                    thread::sleep(Duration::from_millis(100));
                }
            }
        }
        let _ = accept_socket;
    });

    let _ = persist::append_journal(
        &args.data_dir,
        &args.world,
        unix_now(),
        &format!("planetd start tick {} date {} speed {} threads {} created {} offline_ticks {}", world.tick, date_label(world.tick), world.speed, args.threads, created, offline_ticks),
    );

    // --- Main loop ------------------------------------------------------------
    let mut clients: HashMap<u64, Sender<ServerMsg>> = HashMap::new();
    let mut viewers: HashSet<u64> = HashSet::new();
    let mut paused = false;
    let mut rate = RateMeter::new();
    let mut budget = 0.0f64;
    let mut last_loop = Instant::now();
    let mut last_broadcast = Instant::now() - Duration::from_secs(1);
    let mut last_ckpt_wall = Instant::now() - Duration::from_secs(3600);
    let mut last_hist_day = world.tick / TICKS_PER_DAY;
    let mut steps_total = 0u64;
    let mut next_log = world.tick + 200;
    let mut step_ms_sum = 0.0f64;
    let mut step_ms_n = 0u64;
    let mut snap_ms_sum = 0.0f64;
    let mut snap_ms_n = 0u64;
    let mut async_save: Option<thread::JoinHandle<()>> = None;

    let save_now = |world: &World,
                    clients: &HashMap<u64, Sender<ServerMsg>>,
                    requester: Option<u64>,
                    last_saved: &mut u64,
                    last_ckpt_tick: &mut u64,
                    last_ckpt_wall: &mut Instant| {
        let now = unix_now();
        let t_save = Instant::now();
        match persist::save_checkpoint(&args.data_dir, &args.world, world, now) {
            Ok(p) => {
                *last_saved = now;
                *last_ckpt_tick = world.tick;
                *last_ckpt_wall = Instant::now();
                info!("checkpoint saved: {} (tick {}, {:.2}s)", p.display(), world.tick, t_save.elapsed().as_secs_f64());
                if let Some(id) = requester {
                    send_msg(clients, id, ServerMsg::Ack { ok: true, message: format!("Checkpoint saved at {} ({})", date_label(world.tick), p.file_name().and_then(|n| n.to_str()).unwrap_or("?")) });
                }
            }
            Err(e) => {
                warn!("checkpoint failed: {e}");
                if let Some(id) = requester {
                    send_msg(clients, id, ServerMsg::Ack { ok: false, message: format!("Checkpoint failed: {e}") });
                }
            }
        }
    };

    info!("planetd running: {} at {} · speed {}x · {} threads", world.name, date_label(world.tick), world.speed, args.threads);

    while !stop.load(Ordering::Relaxed) {
        // --- Drain IPC events -------------------------------------------------
        loop {
            match in_rx.try_recv() {
                Ok(Ev::Register { id, tx }) => {
                    clients.insert(id, tx);
                }
                Ok(Ev::Disconnect { id }) => {
                    clients.remove(&id);
                    viewers.remove(&id);
                }
                Ok(Ev::Request { id, req }) => match req {
                    Request::Hello { client } => {
                        viewers.insert(id);
                        info!("viewer attached: {} (id {}), {} viewers", client, id, viewers.len());
                        let rt = RuntimeInfo {
                            paused,
                            actual_tps: rate.tps(),
                            viewers: viewers.len() as u32,
                            last_save_age_s: unix_now().saturating_sub(last_saved_wall) as f32,
                            last_checkpoint_tick,
                            wall_unix: unix_now(),
                        };
                        let snap = world.build_snapshot(&rt);
                        send_msg(&clients, id, ServerMsg::Snapshot(Box::new(snap)));
                    }
                    Request::Status => {
                        let st = status_info(&world, paused, rate.tps(), viewers.len() as u32, last_saved_wall, last_checkpoint_tick);
                        send_msg(&clients, id, ServerMsg::Status(Box::new(st)));
                    }
                    Request::Save => {
                        if let Some(h) = async_save.take() {
                            let _ = h.join();
                        }
                        save_now(&world, &clients, Some(id), &mut last_saved_wall, &mut last_checkpoint_tick, &mut last_ckpt_wall);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), "command save");
                    }
                    Request::SetSpeed { speed } => {
                        let s = if speed.is_finite() { speed.clamp(0.0, 128.0) } else { 1.0 };
                        if s <= 0.0 {
                            paused = true;
                        } else {
                            world.speed = s;
                            paused = false;
                        }
                        info!("speed set to {}x (paused={})", world.speed, paused);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command set_speed {} paused {}", world.speed, paused));
                        send_msg(&clients, id, ServerMsg::Ack { ok: true, message: if paused { "Paused".into() } else { format!("Speed set to {}", speed_label(world.speed)) } });
                    }
                    req @ (Request::TogglePause | Request::SetPaused { .. }) => {
                        paused = match req {
                            Request::SetPaused { paused: p } => p,
                            _ => !paused,
                        };
                        if !paused && world.speed <= 0.0 {
                            world.speed = 1.0;
                        }
                        info!("paused={} speed={}x", paused, world.speed);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command paused {}", paused));
                        send_msg(&clients, id, ServerMsg::Ack { ok: true, message: if paused { "Paused at ".to_string() + &date_label(world.tick) } else { format!("Running at {}", speed_label(world.speed)) } });
                    }
                    Request::Terraform { lat, lon, radius_deg, kind } => {
                        let msg = world.terraform(lat, lon, radius_deg, kind);
                        let evs = std::mem::take(&mut world.pending_events);
                        let _ = persist::append_events(&args.data_dir, &args.world, &evs);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command terraform {:?} lat {:.2} lon {:.2} radius {:.2} -> {}", kind, lat, lon, radius_deg, msg));
                        info!("terraform: {}", msg);
                        send_msg(&clients, id, ServerMsg::Ack { ok: true, message: msg });
                    }
                    Request::Geoengineering { solar, ocean_fe, co2_drawdown } => {
                        world.geo_solar = if solar.is_finite() { solar.clamp(0.0, 1.0) } else { 0.0 };
                        world.geo_fertilize = if ocean_fe.is_finite() { ocean_fe.clamp(0.0, 1.0) } else { 0.0 };
                        world.geo_drawdown = if co2_drawdown.is_finite() { co2_drawdown.clamp(0.0, 1.0) } else { 0.0 };
                        let msg = format!(
                            "Geoengineering set · solar {:.2} · ocean Fe {:.2} · CO2 drawdown {:.2}",
                            world.geo_solar, world.geo_fertilize, world.geo_drawdown
                        );
                        world.add_event(EventKind::User, msg.clone());
                        let evs = std::mem::take(&mut world.pending_events);
                        let _ = persist::append_events(&args.data_dir, &args.world, &evs);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command {}", msg));
                        send_msg(&clients, id, ServerMsg::Ack { ok: true, message: msg });
                    }
                    Request::Scenario { name } => {
                        match world.apply_scenario(&name) {
                            Ok(msg) => {
                                let evs = std::mem::take(&mut world.pending_events);
                                let _ = persist::append_events(&args.data_dir, &args.world, &evs);
                                let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command {}", msg));
                                send_msg(&clients, id, ServerMsg::Ack { ok: true, message: msg });
                            }
                            Err(e) => send_msg(&clients, id, ServerMsg::Ack { ok: false, message: e }),
                        }
                    }
                    Request::Policy { tax, green, fisheries } => {
                        world.civ_tax = if tax.is_finite() { tax.clamp(0.0, 1.0) } else { 0.0 };
                        world.civ_green = if green.is_finite() { green.clamp(0.0, 1.0) } else { 0.0 };
                        world.civ_fisheries = if fisheries.is_finite() { fisheries.clamp(0.0, 1.0) } else { 0.0 };
                        let msg = format!("Policy set · tax {:.2} · green {:.2} · fisheries {:.2}",
                            world.civ_tax, world.civ_green, world.civ_fisheries);
                        world.add_event(EventKind::User, msg.clone());
                        let evs = std::mem::take(&mut world.pending_events);
                        let _ = persist::append_events(&args.data_dir, &args.world, &evs);
                        let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("command {}", msg));
                        send_msg(&clients, id, ServerMsg::Ack { ok: true, message: msg });
                    }
                    Request::Report => {
                        send_msg(&clients, id, ServerMsg::Report(world.summary_report()));
                    }
                    Request::Section { lat, lon } => {
                        let sec = world.section(lat, lon);
                        send_msg(&clients, id, ServerMsg::Section(Box::new(sec)));
                    }
                    Request::History { limit } => {
                        let lim = limit.clamp(1, 5000);
                        let total = world.history.len();
                        let start = total.saturating_sub(lim);
                        send_msg(&clients, id, ServerMsg::History(world.history[start..].to_vec()));
                    }
                    Request::Events { limit } => {
                        let lim = limit.clamp(1, 5000);
                        let evs: Vec<Event> = world.events.iter().rev().take(lim).rev().cloned().collect();
                        send_msg(&clients, id, ServerMsg::Events(evs));
                    }
                    Request::Branch { name } => {
                        let valid = !name.is_empty()
                            && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-');
                        if !valid {
                            send_msg(&clients, id, ServerMsg::Ack { ok: false, message: "Invalid branch name (use letters, digits, _ or -)".into() });
                        } else {
                            let branch_root = args.data_dir.join("branches");
                            let wclone = world.clone();
                            let now = unix_now();
                            let from_world = world.name.clone();
                            let from_tick = world.tick;
                            let txb = clients.get(&id).cloned();
                            let name_bg = name.clone();
                            let _ = persist::append_journal(
                                &args.data_dir,
                                &args.world,
                                now,
                                &format!("command branch {} from tick {}", name, from_tick),
                            );
                            info!("branch checkpoint requested: {} from tick {}", name, from_tick);
                            thread::spawn(move || {
                                let msg = match persist::save_checkpoint(&branch_root, &name_bg, &wclone, now) {
                                    Ok(p) => {
                                        let _ = persist::append_journal(
                                            &branch_root,
                                            &name_bg,
                                            now,
                                            &format!("branch created from world {} at tick {} ({})", from_world, from_tick, date_label(from_tick)),
                                        );
                                        info!("branch checkpoint saved: {}", p.display());
                                        ServerMsg::Ack {
                                            ok: true,
                                            message: format!(
                                                "Branch '{}' saved from {} tick {} → {}",
                                                name_bg, from_world, from_tick, p.display()
                                            ),
                                        }
                                    }
                                    Err(e) => {
                                        warn!("branch checkpoint failed: {e}");
                                        ServerMsg::Ack { ok: false, message: format!("Branch save failed: {e}") }
                                    }
                                };
                                if let Some(tx) = txb {
                                    let _ = tx.send(msg);
                                }
                            });
                        }
                    }
                },
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => break,
            }
        }

        // --- Advance simulation ------------------------------------------------
        let now = Instant::now();
        let real_dt = now.duration_since(last_loop).as_secs_f64();
        last_loop = now;
        if !paused && world.speed > 0.0 {
            budget += real_dt * BASE_TICKS_PER_SEC * world.speed as f64;
            budget = budget.min(8.0);
        } else {
            budget = 0.0;
        }
        let mut did = 0;
        while budget >= 1.0 && did < 8 {
            let t_step = Instant::now();
            world.step();
            step_ms_sum += t_step.elapsed().as_secs_f64() * 1000.0;
            step_ms_n += 1;
            budget -= 1.0;
            did += 1;
            steps_total += 1;
            rate.record();
            let day = world.tick / TICKS_PER_DAY;
            if day != last_hist_day {
                last_hist_day = day;
                let _ = persist::append_history(&args.data_dir, &args.world, &world);
            }
            let evs = std::mem::take(&mut world.pending_events);
            if !evs.is_empty() {
                let _ = persist::append_events(&args.data_dir, &args.world, &evs);
            }
            let ticks_since = world.tick.saturating_sub(last_checkpoint_tick);
            if ticks_since >= args.checkpoint_every && last_ckpt_wall.elapsed() >= Duration::from_secs(10) {
                // Reap a completed background save; skip this trigger if one is still writing.
                if let Some(h) = async_save.take() {
                    if h.is_finished() {
                        let _ = h.join();
                    } else {
                        async_save = Some(h);
                    }
                }
                if async_save.is_none() {
                    let now = unix_now();
                    let tick = world.tick;
                    let t_clone = Instant::now();
                    let world_clone = world.clone();
                    let clone_ms = t_clone.elapsed().as_secs_f64() * 1000.0;
                    let data_dir = args.data_dir.clone();
                    let wname = args.world.clone();
                    let handle = thread::spawn(move || {
                        let t_save = Instant::now();
                        match persist::save_checkpoint(&data_dir, &wname, &world_clone, now) {
                            Ok(p) => info!(
                                "checkpoint saved async: {} (tick {}, {:.2}s)",
                                p.display(),
                                tick,
                                t_save.elapsed().as_secs_f64()
                            ),
                            Err(e) => warn!("async checkpoint failed: {e}"),
                        }
                    });
                    async_save = Some(handle);
                    last_saved_wall = now;
                    last_checkpoint_tick = world.tick;
                    last_ckpt_wall = Instant::now();
                    info!("checkpoint queued async: tick {} (clone {:.1} ms; main loop resumed)", tick, clone_ms);
                }
            }
            if stop.load(Ordering::Relaxed) {
                break;
            }
        }
        if world.tick >= next_log {
            next_log = world.tick + 200;
            let m = &world.last_metrics;
            info!(
                "{} · T={:.2}°C · ice={:.1}% · rain={:.2} mm/d · biomass={:.0} Gt C · speed {}x actual {:.2} tps · viewers {} · step {:.1} ms avg ({} ticks) · snap {:.1} ms avg ({} builds)",
                date_label(world.tick), m.mean_temp_c, m.ice_fraction * 100.0, m.mean_precip_mm_day, m.total_biomass_gt, world.speed, rate.tps(), viewers.len(),
                if step_ms_n > 0 { step_ms_sum / step_ms_n as f64 } else { 0.0 }, step_ms_n,
                if snap_ms_n > 0 { snap_ms_sum / snap_ms_n as f64 } else { 0.0 }, snap_ms_n
            );
            step_ms_sum = 0.0; step_ms_n = 0; snap_ms_sum = 0.0; snap_ms_n = 0;
        }

        // --- Broadcast snapshots (4 Hz when viewers are attached) ----------------
        if now.duration_since(last_broadcast) >= Duration::from_millis(250) {
            last_broadcast = now;
            if !viewers.is_empty() {
                let rt = RuntimeInfo {
                    paused,
                    actual_tps: rate.tps(),
                    viewers: viewers.len() as u32,
                    last_save_age_s: unix_now().saturating_sub(last_saved_wall) as f32,
                    last_checkpoint_tick,
                    wall_unix: unix_now(),
                };
                let t_snap = Instant::now();
                let snap = Box::new(world.build_snapshot(&rt));
                snap_ms_sum += t_snap.elapsed().as_secs_f64() * 1000.0;
                snap_ms_n += 1;
                let mut dead: Vec<u64> = Vec::new();
                for id in viewers.iter().copied() {
                    if let Some(tx) = clients.get(&id) {
                        if tx.send(ServerMsg::Snapshot(snap.clone())).is_err() {
                            dead.push(id);
                        }
                    } else {
                        dead.push(id);
                    }
                }
                for id in dead {
                    viewers.remove(&id);
                    clients.remove(&id);
                }
            }
        }

        if did == 0 && budget < 1.0 {
            thread::sleep(Duration::from_millis(4));
        }
    }

    // --- Graceful shutdown -----------------------------------------------------
    if let Some(h) = async_save.take() {
        info!("waiting for background checkpoint before shutdown");
        let _ = h.join();
    }
    info!("shutdown requested; saving checkpoint");
    save_now(&world, &clients, None, &mut last_saved_wall, &mut last_checkpoint_tick, &mut last_ckpt_wall);
    let _ = persist::append_journal(&args.data_dir, &args.world, unix_now(), &format!("planetd stop tick {} date {}", world.tick, date_label(world.tick)));
    stop.store(true, Ordering::Relaxed);
    let _ = accept_thread.join();
    let _ = fs::remove_file(&args.socket);
    let _ = steps_total;
    Ok(())
}
