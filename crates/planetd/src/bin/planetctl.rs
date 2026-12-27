//! planetctl — headless control/status/analysis CLI for planetd.

use anyhow::{anyhow, Context, Result};
use clap::{Parser, Subcommand, ValueEnum};
use planet_core::protocol::*;
use planet_core::world::date_label;
use std::os::unix::net::UnixStream;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "planetctl", version, about = "Control and inspect the running TERRA planet daemon")]
struct Cli {
    #[arg(long, default_value = "/srv/raid/planet-sim/planetd.sock")]
    socket: PathBuf,
    /// Print machine-readable JSON where supported.
    #[arg(long)]
    json: bool,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Show whether the world is running, current date, speed and climate.
    Status,
    /// Save a checkpoint now.
    Save,
    /// Set the speed multiplier (0 pauses; up to 128x).
    Speed { speed: f32 },
    /// Pause simulation time.
    Pause,
    /// Resume simulation at the saved speed.
    Resume,
    /// Apply a localized terraforming nudge at a latitude/longitude.
    Terraform {
        #[arg(long, allow_hyphen_values = true)]
        lat: f32,
        #[arg(long, allow_hyphen_values = true)]
        lon: f32,
        #[arg(long, default_value_t = 4.0)]
        radius: f32,
        #[arg(long, value_enum, default_value_t = TerraArg::Rain)]
        kind: TerraArg,
    },
    /// Print a vertical atmosphere + ocean cross-section at a column.
    Section {
        #[arg(long, allow_hyphen_values = true)]
        lat: f32,
        #[arg(long, allow_hyphen_values = true)]
        lon: f32,
    },
    /// Export recent daily history samples (oldest first).
    History {
        #[arg(long, default_value_t = 40)]
        limit: usize,
    },
    /// Export recent chronicle events (oldest first).
    Events {
        #[arg(long, default_value_t = 30)]
        limit: usize,
    },
    /// Save a deterministic branch checkpoint of the current world for replay.
    Branch { name: String },
    /// Set M39 planetary-engineering scenario controls (0..1 each).
    Geoengineering {
        #[arg(long, default_value_t = 0.0)]
        solar: f32,
        #[arg(long, default_value_t = 0.0)]
        ocean_fe: f32,
        #[arg(long, default_value_t = 0.0)]
        co2_drawdown: f32,
    },
    /// Print a full-state human-readable summary report.
    Report,
    /// Dashboard: report + recent chronicle + common alerts.
    Dashboard {
        #[arg(long, default_value_t = 8)]
        events: usize,
    },
    /// Apply a named scenario preset (M50).
    Scenario {
        name: String,
        #[arg(long)]
        list: bool,
    },
    /// Set civilisation policy controls (M43).
    Policy {
        #[arg(long, default_value_t = 0.15)]
        tax: f32,
        #[arg(long, default_value_t = 0.25)]
        green: f32,
        #[arg(long, default_value_t = 0.35)]
        fisheries: f32,
    },
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum TerraArg {
    Raise,
    Lower,
    Warm,
    Cool,
    Rain,
}

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"").replace('\n', " ").replace('\r', " ")
}

fn json_f32(v: f32) -> String {
    if v.is_finite() { format!("{:.4}", v) } else { "null".into() }
}

fn json_arr(v: &[f32]) -> String {
    let mut out = String::from("[");
    for (i, x) in v.iter().enumerate() {
        if i > 0 { out.push(','); }
        out.push_str(&json_f32(*x));
    }
    out.push(']');
    out
}

fn print_section_human(sec: &SectionData, json: bool) {
    if json {
        println!(
            "{{\"world\":\"{}\",\"tick\":{},\"date\":\"{}\",\"lat\":{:.2},\"lon\":{:.2},\"cell_x\":{},\"cell_y\":{},\"is_ocean\":{},\"elevation_m\":{:.1},\"surface_temp_c\":{:.2},\"surface_pressure_hpa\":{:.1},\"atm_sigma\":{},\"atm_t_c\":{},\"atm_q_gkg\":{},\"atm_cloud\":{},\"atm_u_ms\":{},\"atm_v_ms\":{},\"atm_omega_pa_s\":{},\"atm_clw_gkg\":{},\"atm_ciw_gkg\":{},\"ocean_depth_m\":{},\"ocean_t_c\":{},\"ocean_s_psu\":{},\"ocean_nutr\":{},\"ocean_o2\":{},\"ocean_dic\":{},\"ocean_alk\":{}}}",
            esc(&sec.world_name), sec.tick, esc(&sec.date_label), sec.lat_deg, sec.lon_deg,
            sec.cell_x, sec.cell_y, sec.is_ocean, sec.elevation_m, sec.surface_temp_c, sec.surface_pressure_hpa,
            json_arr(&sec.atm_sigma), json_arr(&sec.atm_t_c), json_arr(&sec.atm_q_gkg), json_arr(&sec.atm_cloud),
            json_arr(&sec.atm_u_ms), json_arr(&sec.atm_v_ms), json_arr(&sec.atm_omega_pa_s),
            json_arr(&sec.atm_clw_gkg), json_arr(&sec.atm_ciw_gkg),
            json_arr(&sec.ocean_depth_m), json_arr(&sec.ocean_t_c), json_arr(&sec.ocean_s_psu),
            json_arr(&sec.ocean_nutr), json_arr(&sec.ocean_o2), json_arr(&sec.ocean_dic), json_arr(&sec.ocean_alk)
        );
        return;
    }
    println!("{} · tick {} · {}", sec.world_name, sec.tick, sec.date_label);
    println!(
        "column ({}, {}) · lat {:.2} lon {:.2} · {} · elev {:.0} m · surface T {:.2}°C · ps {:.1} hPa",
        sec.cell_x, sec.cell_y, sec.lat_deg, sec.lon_deg,
        if sec.is_ocean { "ocean" } else { "land" },
        sec.elevation_m, sec.surface_temp_c, sec.surface_pressure_hpa
    );
    if !sec.atm_sigma.is_empty() {
        println!("ATMOSPHERE  k  sigma   T(°C)    q(g/kg)  cloud  u(m/s)  v(m/s)  omega(Pa/s)  clw(g/kg)  ciw(g/kg)");
        for k in 0..sec.atm_sigma.len() {
            println!(
                "            {:>2}  {:.3}  {:>7.2}  {:>7.3}  {:>5.2}  {:>6.2}  {:>6.2}  {:>10.3}  {:>8.4}  {:>8.4}",
                k + 1, sec.atm_sigma[k], sec.atm_t_c[k], sec.atm_q_gkg[k], sec.atm_cloud[k],
                sec.atm_u_ms[k], sec.atm_v_ms[k], sec.atm_omega_pa_s[k], sec.atm_clw_gkg[k], sec.atm_ciw_gkg[k]
            );
        }
    }
    if !sec.ocean_depth_m.is_empty() {
        println!("OCEAN  k  depth(m)  T(°C)   S(PSU)  NO3    O2(mg/L)  DIC(µmol/kg)  Alk(µmol/kg)");
        for k in 0..sec.ocean_depth_m.len() {
            println!(
                "       {:>2}  {:>7.0}  {:>6.2}  {:>6.2}  {:>5.2}  {:>8.2}  {:>12.1}  {:>12.1}",
                k + 1, sec.ocean_depth_m[k], sec.ocean_t_c[k], sec.ocean_s_psu[k],
                sec.ocean_nutr[k], sec.ocean_o2[k], sec.ocean_dic[k], sec.ocean_alk[k]
            );
        }
    } else {
        println!("OCEAN  (land column — no ocean levels)");
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let mut stream = UnixStream::connect(&cli.socket)
        .with_context(|| format!("connect to {} (is planetd running?)", cli.socket.display()))?;
    let req = match &cli.cmd {
        Cmd::Status => Request::Status,
        Cmd::Save => Request::Save,
        Cmd::Speed { speed } => Request::SetSpeed { speed: *speed },
        Cmd::Pause => Request::SetPaused { paused: true },
        Cmd::Resume => Request::SetPaused { paused: false },
        Cmd::Terraform { lat, lon, radius, kind } => Request::Terraform {
            lat: *lat,
            lon: *lon,
            radius_deg: *radius,
            kind: match kind {
                TerraArg::Raise => TerraformKind::RaiseLand,
                TerraArg::Lower => TerraformKind::LowerLand,
                TerraArg::Warm => TerraformKind::Warm,
                TerraArg::Cool => TerraformKind::Cool,
                TerraArg::Rain => TerraformKind::Rain,
            },
        },
        Cmd::Section { lat, lon } => Request::Section { lat: *lat, lon: *lon },
        Cmd::History { limit } => Request::History { limit: *limit },
        Cmd::Events { limit } => Request::Events { limit: *limit },
        Cmd::Branch { name } => Request::Branch { name: name.clone() },
        Cmd::Geoengineering { solar, ocean_fe, co2_drawdown } => Request::Geoengineering {
            solar: *solar, ocean_fe: *ocean_fe, co2_drawdown: *co2_drawdown,
        },
        Cmd::Report => Request::Report,
        Cmd::Dashboard { .. } => Request::Report,
        Cmd::Scenario { name, list } => {
            if *list {
                println!("Scenarios: snowball, hothouse, impact_winter, supervolcano, geoengineering, preindustrial, custom");
                return Ok(());
            }
            Request::Scenario { name: name.clone() }
        }
        Cmd::Policy { tax, green, fisheries } => Request::Policy { tax: *tax, green: *green, fisheries: *fisheries },
    };
    write_frame(&mut stream, &req)?;

    match &cli.cmd {
        Cmd::Status => loop {
            match read_frame::<ServerMsg>(&mut stream)? {
                ServerMsg::Status(st) => {
                    if cli.json {
                        println!(
                            "{{\"world\":\"{}\",\"tick\":{},\"date\":\"{}\",\"paused\":{},\"speed\":{:.1},\"target_tps\":{:.3},\"actual_tps\":{:.3},\"viewers\":{},\"mean_temp_c\":{:.2},\"ice_fraction\":{:.4},\"land_fraction\":{:.4},\"last_checkpoint_tick\":{},\"last_save_age_s\":{:.0},\"civ_population_millions\":{:.2},\"civ_emissions_gtc_yr\":{:.3},\"civ_stage\":{}}}",
                            st.world_name, st.tick, st.date_label, st.paused, st.speed, st.target_tps, st.actual_tps, st.viewers, st.mean_temp_c, st.ice_fraction, st.land_fraction, st.last_checkpoint_tick, st.last_save_age_s, st.civ_population_millions, st.civ_emissions_gtc_yr, st.civ_stage
                        );
                    } else {
                        println!("world        {} · tick {} · {}", st.world_name, st.tick, st.date_label);
                        println!(
                            "state        {} · speed {} · target {:.2} ticks/s · actual {:.2} ticks/s · {} viewer(s)",
                            if st.paused { "PAUSED" } else { "RUNNING" },
                            speed_label(st.speed),
                            st.target_tps,
                            st.actual_tps,
                            st.viewers
                        );
                        println!("climate      mean {:.2}°C · sea ice {:.1}% · land {:.1}%", st.mean_temp_c, st.ice_fraction * 100.0, st.land_fraction * 100.0);
                        println!("checkpoint   tick {} · last save {:.0}s ago", st.last_checkpoint_tick, st.last_save_age_s);
                        println!("civilisation pop {:.1}M · CO₂ {:.2} GtC/yr · stage {}", st.civ_population_millions, st.civ_emissions_gtc_yr, st.civ_stage);
                    }
                    break;
                }
                ServerMsg::Snapshot(_) | ServerMsg::Section(_) | ServerMsg::History(_) | ServerMsg::Events(_) | ServerMsg::Report(_) => continue,
                ServerMsg::Ack { ok, message } => {
                    if !ok { return Err(anyhow!(message)); }
                    println!("{message}");
                    break;
                }
            }
        },
        Cmd::Section { .. } => match read_frame::<ServerMsg>(&mut stream)? {
            ServerMsg::Section(sec) => print_section_human(&sec, cli.json),
            ServerMsg::Ack { ok, message } => if ok { println!("{message}"); } else { return Err(anyhow!(message)); },
            _ => return Err(anyhow!("unexpected reply to section request")),
        },
        Cmd::History { .. } => match read_frame::<ServerMsg>(&mut stream)? {
            ServerMsg::History(samples) => {
                if cli.json {
                    print!("[");
                    for (i, h) in samples.iter().enumerate() {
                        if i > 0 { print!(","); }
                        print!(
                            "{{\"tick\":{},\"date\":\"{}\",\"mean_temp_c\":{:.2},\"ice_fraction\":{:.4},\"precip_mm_day\":{:.3},\"biomass_gt\":{:.1},\"cloud\":{:.3}}}",
                            h.tick, esc(&date_label(h.tick)), h.mean_temp_c, h.ice_fraction,
                            h.mean_precip_mm_day, h.total_biomass_gt, h.mean_cloud
                        );
                    }
                    println!("]");
                } else {
                    println!("tick,date,mean_temp_c,ice_fraction,precip_mm_day,biomass_gt,cloud");
                    for h in &samples {
                        println!(
                            "{},{},{:.2},{:.4},{:.3},{:.1},{:.3}",
                            h.tick, date_label(h.tick), h.mean_temp_c, h.ice_fraction,
                            h.mean_precip_mm_day, h.total_biomass_gt, h.mean_cloud
                        );
                    }
                }
            }
            ServerMsg::Ack { ok, message } => if ok { println!("{message}"); } else { return Err(anyhow!(message)); },
            _ => return Err(anyhow!("unexpected reply to history request")),
        },
        Cmd::Events { .. } => match read_frame::<ServerMsg>(&mut stream)? {
            ServerMsg::Events(events) => {
                if cli.json {
                    print!("[");
                    for (i, e) in events.iter().enumerate() {
                        if i > 0 { print!(","); }
                        print!(
                            "{{\"tick\":{},\"time\":\"{}\",\"kind\":\"{:?}\",\"message\":\"{}\"}}",
                            e.tick, esc(&e.time_label), e.kind, esc(&e.message)
                        );
                    }
                    println!("]");
                } else {
                    for e in &events {
                        println!("[{}] {:?} {}", e.time_label, e.kind, e.message);
                    }
                }
            }
            ServerMsg::Ack { ok, message } => if ok { println!("{message}"); } else { return Err(anyhow!(message)); },
            _ => return Err(anyhow!("unexpected reply to events request")),
        },
        Cmd::Report => match read_frame::<ServerMsg>(&mut stream)? {
            ServerMsg::Report(text) => println!("{text}"),
            ServerMsg::Ack { ok, message } => if ok { println!("{message}"); } else { return Err(anyhow!(message)); },
            _ => return Err(anyhow!("unexpected reply to report request")),
        },
        Cmd::Dashboard { events } => {
            match read_frame::<ServerMsg>(&mut stream)? {
                ServerMsg::Report(text) => {
                    println!("=== TERRA DASHBOARD ===");
                    println!("{text}");
                }
                ServerMsg::Ack { ok, message } => if ok { println!("{message}"); } else { return Err(anyhow!(message)); },
                _ => return Err(anyhow!("unexpected reply to dashboard request")),
            }
            let mut stream2 = UnixStream::connect(&cli.socket)
                .with_context(|| format!("reconnect to {}", cli.socket.display()))?;
            write_frame(&mut stream2, &Request::Events { limit: *events })?;
            if let Ok(ServerMsg::Events(evs)) = read_frame::<ServerMsg>(&mut stream2) {
                println!("=== RECENT CHRONICLE ===");
                for e in evs { println!("[{}] {:?} {}", e.time_label, e.kind, e.message); }
            }
        }
        _ => match read_frame::<ServerMsg>(&mut stream)? {
            ServerMsg::Ack { ok, message } => {
                println!("{message}");
                if !ok { std::process::exit(1); }
            }
            ServerMsg::Status(st) => println!("{} {} {}", st.world_name, st.date_label, speed_label(st.speed)),
            ServerMsg::Report(text) => println!("{text}"),
            ServerMsg::Snapshot(_) | ServerMsg::Section(_) | ServerMsg::History(_) | ServerMsg::Events(_) => println!("ok"),
        },
    }
    Ok(())
}
