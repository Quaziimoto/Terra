//! planet-ensemble — optional launcher / comparison dashboard for multiple
//! independent TERRA worlds (M26). Each world gets its own data-dir, socket,
//! checkpoint set and a split thread budget. The live `terra` daemon is never
//! touched; use only on spare CPU/RAM (not enabled by default on ankaa-2).

use anyhow::{anyhow, Context, Result};
use clap::{Parser, Subcommand};
use planet_core::protocol::{read_frame, write_frame, Request, ServerMsg, StatusInfo};
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::os::unix::net::UnixStream;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Duration;

#[derive(Parser)]
#[command(name = "planet-ensemble", version, about = "Launch and compare an ensemble of independent TERRA worlds")]
struct Cli {
    /// Ensemble root directory (world data dirs, sockets, logs, PIDs).
    #[arg(long, default_value = "/srv/raid/terra-ensemble")]
    root: PathBuf,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Launch N independent background planetd worlds with split thread budgets.
    Launch {
        #[arg(long, default_value_t = 4)]
        worlds: usize,
        #[arg(long, default_value_t = 2)]
        threads: usize,
        #[arg(long, default_value_t = 180)]
        width: usize,
        #[arg(long, default_value_t = 90)]
        height: usize,
        #[arg(long, default_value_t = 20261227)]
        seed_base: u64,
        #[arg(long, default_value_t = 4.0)]
        speed: f32,
        #[arg(long, default_value_t = 0.0)]
        spinup_years: f32,
        #[arg(long, default_value = "/usr/local/bin/planetd")]
        planetd: PathBuf,
        #[arg(long, default_value = "ens")]
        prefix: String,
        /// Optional shell command run after all worlds have been started.
        #[arg(long)]
        wait_seconds: u64,
    },
    /// Show status for every reachable ensemble world.
    Status {
        #[arg(long)]
        csv: Option<PathBuf>,
    },
    /// Alias for status with optional comparative metrics and JSON/CSV output.
    Compare {
        #[arg(long)]
        json: bool,
        #[arg(long)]
        csv: Option<PathBuf>,
    },
    /// Aggregate min/mean/max statistics across reachable worlds (M41).
    Summary {
        #[arg(long)]
        json: bool,
    },
    /// Stop all ensemble worlds (SIGTERM to recorded PIDs).
    Stop,
}

fn socket_path(root: &Path, name: &str) -> PathBuf {
    root.join("sockets").join(format!("{name}.sock"))
}

fn query_status(socket: &Path) -> Result<StatusInfo> {
    let mut s = UnixStream::connect(socket)
        .with_context(|| format!("connect {}", socket.display()))?;
    s.set_read_timeout(Some(Duration::from_secs(3))).ok();
    s.set_write_timeout(Some(Duration::from_secs(3))).ok();
    write_frame(&mut s, &Request::Status)?;
    loop {
        match read_frame::<ServerMsg>(&mut s)? {
            ServerMsg::Status(st) => return Ok(*st),
            ServerMsg::Snapshot(_) | ServerMsg::Section(_) | ServerMsg::History(_) | ServerMsg::Events(_) | ServerMsg::Report(_) => continue,
            ServerMsg::Ack { ok, message } => {
                if ok { continue; }
                return Err(anyhow!(message));
            }
        }
    }
}

fn list_sockets(root: &Path) -> Vec<(String, PathBuf)> {
    let dir = root.join("sockets");
    let mut out = Vec::new();
    if let Ok(rd) = fs::read_dir(&dir) {
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().and_then(|s| s.to_str()) == Some("sock") {
                if let Some(name) = p.file_stem().and_then(|s| s.to_str()) {
                    out.push((name.to_string(), p));
                }
            }
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

fn write_csv(path: &Path, rows: &[(String, StatusInfo)]) -> Result<()> {
    let mut f = File::create(path).with_context(|| format!("create {}", path.display()))?;
    writeln!(f, "world,tick,date,paused,speed,target_tps,actual_tps,viewers,mean_temp_c,ice_fraction,land_fraction,last_checkpoint_tick,last_save_age_s")?;
    for (name, st) in rows {
        writeln!(
            f,
            "{},{},{},{},{:.1},{:.3},{:.3},{},{:.3},{:.4},{:.4},{},{:.0}",
            name, st.tick, st.date_label, st.paused, st.speed, st.target_tps, st.actual_tps,
            st.viewers, st.mean_temp_c, st.ice_fraction, st.land_fraction,
            st.last_checkpoint_tick, st.last_save_age_s
        )?;
    }
    Ok(())
}

fn print_rows(root: &Path, json: bool, csv: Option<&Path>) -> Result<()> {
    let sockets = list_sockets(root);
    if sockets.is_empty() {
        println!("No ensemble sockets found under {}", root.join("sockets").display());
        return Ok(());
    }
    let mut rows: Vec<(String, StatusInfo)> = Vec::new();
    for (name, path) in &sockets {
        match query_status(path) {
            Ok(st) => rows.push((name.clone(), st)),
            Err(e) => eprintln!("warning: {name}: {e}"),
        }
    }
    if let Some(p) = csv {
        write_csv(p, &rows)?;
    }
    if json {
        print!("[");
        for (i, (name, st)) in rows.iter().enumerate() {
            if i > 0 { print!(","); }
            print!(
                "{{\"name\":\"{}\",\"world\":\"{}\",\"tick\":{},\"date\":\"{}\",\"paused\":{},\"speed\":{:.1},\"target_tps\":{:.3},\"actual_tps\":{:.3},\"viewers\":{},\"mean_temp_c\":{:.2},\"ice_fraction\":{:.4},\"land_fraction\":{:.4},\"last_checkpoint_tick\":{},\"last_save_age_s\":{:.0}}}",
                name, st.world_name, st.tick, st.date_label, st.paused, st.speed,
                st.target_tps, st.actual_tps, st.viewers, st.mean_temp_c,
                st.ice_fraction, st.land_fraction, st.last_checkpoint_tick, st.last_save_age_s
            );
        }
        println!("]");
    } else {
        println!("{:<14} {:>10} {:<22} {:>7} {:>7} {:>6} {:>7} {:>8} {:>8}", "WORLD", "TICK", "DATE", "SPEED", "TARGET", "ACTUAL", "VIEWERS", "TEMP°C", "SEA ICE%");
        for (name, st) in &rows {
            println!(
                "{:<14} {:>10} {:<22} {:>6.1}x {:>7.2} {:>6.2} {:>7} {:>8.2} {:>8.2}",
                name, st.tick, st.date_label, st.speed, st.target_tps, st.actual_tps,
                st.viewers, st.mean_temp_c, st.ice_fraction * 100.0
            );
        }
        println!("{} world(s) reachable under {}", rows.len(), root.display());
    }
    Ok(())
}

fn launch(root: &Path, worlds: usize, threads: usize, width: usize, height: usize, seed_base: u64, speed: f32, spinup_years: f32, planetd: &Path, prefix: &str, wait_seconds: u64) -> Result<()> {
    if worlds == 0 || threads == 0 { return Err(anyhow!("worlds and threads must be > 0")); }
    if !planetd.exists() { return Err(anyhow!("planetd binary not found at {}", planetd.display())); }
    fs::create_dir_all(root.join("sockets"))?;
    fs::create_dir_all(root.join("logs"))?;
    for k in 0..worlds {
        let name = format!("{}_{:02}", prefix, k);
        let data_dir = root.join(&name);
        let sock = socket_path(root, &name);
        let log_path = root.join("logs").join(format!("{name}.log"));
        let pid_path = root.join(format!("{name}.pid"));
        if sock.exists() {
            if query_status(&sock).is_ok() {
                println!("{name}: already running on {} — skipping", sock.display());
                continue;
            }
            let _ = fs::remove_file(&sock);
        }
        let log = OpenOptions::new().create(true).append(true).open(&log_path)
            .with_context(|| format!("open {}", log_path.display()))?;
        let log2 = log.try_clone()?;
        let seed = seed_base.wrapping_add(k as u64);
        let child = Command::new("nohup")
            .arg(planetd)
            .arg("--data-dir").arg(&data_dir)
            .arg("--world").arg("world")
            .arg("--socket").arg(&sock)
            .arg("--width").arg(width.to_string())
            .arg("--height").arg(height.to_string())
            .arg("--seed").arg(seed.to_string())
            .arg("--threads").arg(threads.to_string())
            .arg("--speed").arg(format!("{speed}"))
            .arg("--spinup-years").arg(format!("{spinup_years}"))
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(log2))
            .spawn()
            .with_context(|| format!("spawn planetd for {name}"))?;
        let mut pf = File::create(&pid_path)?;
        writeln!(pf, "{}", child.id())?;
        println!(
            "{name}: started pid {} · seed {} · {}×{} · {} thread(s)/world · socket {} · data {}",
            child.id(), seed, width, height, threads, sock.display(), data_dir.display()
        );
    }
    println!("Ensemble root: {}", root.display());
    println!("Compare with: planet-ensemble --root {} compare [--json] [--csv path]", root.display());
    println!("Stop with:    planet-ensemble --root {} stop", root.display());
    if wait_seconds > 0 {
        std::thread::sleep(Duration::from_secs(wait_seconds));
    }
    Ok(())
}

fn stop(root: &Path) -> Result<()> {
    let mut any = false;
    if let Ok(rd) = fs::read_dir(root) {
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().and_then(|s| s.to_str()) == Some("pid") {
                if let Ok(txt) = fs::read_to_string(&p) {
                    if let Ok(pid) = txt.trim().parse::<u32>() {
                        let status = Command::new("kill").arg("-TERM").arg(pid.to_string()).status();
                        match status {
                            Ok(s) if s.success() => {
                                println!("stopped {} (pid {})", p.file_stem().and_then(|s| s.to_str()).unwrap_or("?"), pid);
                                any = true;
                            }
                            _ => eprintln!("warning: could not signal pid {} from {}", pid, p.display()),
                        }
                    }
                }
            }
        }
    }
    if !any { println!("No ensemble PIDs found under {}", root.display()); }
    Ok(())
}

fn print_summary(root: &Path, json: bool) -> Result<()> {
    let sockets = list_sockets(root);
    let mut rows: Vec<(String, StatusInfo)> = Vec::new();
    for (name, path) in &sockets {
        if let Ok(st) = query_status(path) { rows.push((name.clone(), st)); }
    }
    if rows.is_empty() {
        println!("No reachable ensemble worlds under {}", root.display());
        return Ok(());
    }
    let n = rows.len() as f64;
    let mean = |f: fn(&StatusInfo) -> f64| rows.iter().map(|r| f(&r.1)).sum::<f64>() / n;
    let min = |f: fn(&StatusInfo) -> f64| rows.iter().map(|r| f(&r.1)).fold(f64::INFINITY, f64::min);
    let max = |f: fn(&StatusInfo) -> f64| rows.iter().map(|r| f(&r.1)).fold(f64::NEG_INFINITY, f64::max);
    let mt_mean = mean(|s| s.mean_temp_c as f64);
    let mt_min = min(|s| s.mean_temp_c as f64);
    let mt_max = max(|s| s.mean_temp_c as f64);
    let ice_mean = mean(|s| s.ice_fraction as f64 * 100.0);
    let ice_min = min(|s| s.ice_fraction as f64 * 100.0);
    let ice_max = max(|s| s.ice_fraction as f64 * 100.0);
    let tps_mean = mean(|s| s.actual_tps as f64);
    let tps_min = min(|s| s.actual_tps as f64);
    let tps_max = max(|s| s.actual_tps as f64);
    let tick_mean = mean(|s| s.tick as f64);
    let viewers: u32 = rows.iter().map(|r| r.1.viewers).sum();
    if json {
        println!(
            "{{\"worlds\":{},\"viewers\":{},\"mean_temp_c\":{{\"mean\":{:.3},\"min\":{:.3},\"max\":{:.3}}},\"sea_ice_pct\":{{\"mean\":{:.3},\"min\":{:.3},\"max\":{:.3}}},\"actual_tps\":{{\"mean\":{:.3},\"min\":{:.3},\"max\":{:.3}}},\"mean_tick\":{:.1}}}",
            rows.len(), viewers, mt_mean, mt_min, mt_max, ice_mean, ice_min, ice_max, tps_mean, tps_min, tps_max, tick_mean
        );
    } else {
        println!("Ensemble summary · {} reachable world(s) · {} viewer(s)", rows.len(), viewers);
        println!("  mean tick       {:.1}", tick_mean);
        println!("  mean temp °C    mean {:.2} · min {:.2} · max {:.2}", mt_mean, mt_min, mt_max);
        println!("  sea ice %       mean {:.2} · min {:.2} · max {:.2}", ice_mean, ice_min, ice_max);
        println!("  actual ticks/s  mean {:.2} · min {:.2} · max {:.2}", tps_mean, tps_min, tps_max);
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match &cli.cmd {
        Cmd::Launch { worlds, threads, width, height, seed_base, speed, spinup_years, planetd, prefix, wait_seconds } => {
            launch(&cli.root, *worlds, *threads, *width, *height, *seed_base, *speed, *spinup_years, planetd, prefix, *wait_seconds)
        }
        Cmd::Status { csv } => print_rows(&cli.root, false, csv.as_deref()),
        Cmd::Compare { json, csv } => print_rows(&cli.root, *json, csv.as_deref()),
        Cmd::Summary { json } => print_summary(&cli.root, *json),
        Cmd::Stop => stop(&cli.root),
    }
}
