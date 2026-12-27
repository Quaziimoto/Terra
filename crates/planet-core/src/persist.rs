//! Checkpoints, journal and chronicle logs.

use crate::protocol::{Event, EventKind};
use crate::world::{World, WorldV1, WorldV2, WorldV3, WorldV4, WorldV5, WorldV6, WorldV7, WorldV8, WorldV12, WorldV14, WorldV15, WorldV16, WorldV17, WorldV18, WorldV19, WorldV20, WorldV21, WorldV22, WorldV23};
use serde::{Deserialize, Serialize};
use std::fmt;
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

const MAGIC: &[u8; 8] = b"TERRA1\0\0";
const FORMAT_VERSION: u32 = 24;
const KEEP_CHECKPOINTS: usize = 5;

#[derive(Debug)]
pub enum PersistError {
    Io(io::Error),
    Corrupt(String),
}
impl fmt::Display for PersistError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PersistError::Io(e) => write!(f, "io error: {e}"),
            PersistError::Corrupt(s) => write!(f, "corrupt checkpoint: {s}"),
        }
    }
}
impl std::error::Error for PersistError {}
impl From<io::Error> for PersistError {
    fn from(e: io::Error) -> Self {
        PersistError::Io(e)
    }
}

#[derive(Serialize, Deserialize)]
struct Checkpoint {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: World,
}

/// Borrowed writer view of the current checkpoint layout: avoids cloning the
/// whole world (now >150 MB with the 3-D ocean and atmosphere) before saving.
#[derive(Serialize)]
struct CheckpointRef<'a> {
    format_version: u32,
    app_version: &'a str,
    saved_wall_unix: u64,
    world: &'a World,
}

/// Checkpoint layout written before plate tectonics (format version 1).
#[derive(Serialize, Deserialize)]
struct CheckpointV1 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV1,
}

/// Checkpoint layout with plate tectonics but before the 3-D ocean (version 2).
#[derive(Serialize, Deserialize)]
struct CheckpointV2 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV2,
}

/// Checkpoint layout with 3-D ocean but before ice sheets/carbon cycle (v3).
#[derive(Serialize, Deserialize)]
struct CheckpointV3 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV3,
}

/// Checkpoint layout with ice sheets/sea level/carbon but before 3-D atmosphere (v4).
#[derive(Serialize, Deserialize)]
struct CheckpointV4 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV4,
}

/// Checkpoint layout with the 3-D atmosphere but before marine biosphere/soil carbon/fire (v5).
#[derive(Serialize, Deserialize)]
struct CheckpointV5 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV5,
}

/// Checkpoint layout with marine biosphere/soil/fire but kinematic plates (v6).
#[derive(Serialize, Deserialize)]
struct CheckpointV6 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV6,
}

/// Checkpoint layout with force-balanced plates/hotspots but no 3-D ocean BGC (v7).
#[derive(Serialize, Deserialize)]
struct CheckpointV7 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV7,
}

/// Checkpoint layout with 3-D ocean BGC but before M12-M15 extensions (v8).
#[derive(Serialize, Deserialize)]
struct CheckpointV8 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV8,
}

/// Checkpoint layout after M12-M15 but before M16-M17 (v12).
#[derive(Serialize, Deserialize)]
struct CheckpointV12 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV12,
}

/// Checkpoint layout after M16-M17 but before M18 (v14).
#[derive(Serialize, Deserialize)]
struct CheckpointV14 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV14,
}

/// Checkpoint layout after M18 but before M19 (v15).
#[derive(Serialize, Deserialize)]
struct CheckpointV15 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV15,
}

/// Checkpoint layout after M19 but before M20 (v16).
#[derive(Serialize, Deserialize)]
struct CheckpointV16 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV16,
}

/// Checkpoint layout after M20 but before M21 (v17).
#[derive(Serialize, Deserialize)]
struct CheckpointV17 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV17,
}

/// Checkpoint layout after M21 but before M22 (v18).
#[derive(Serialize, Deserialize)]
struct CheckpointV18 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV18,
}

/// Checkpoint layout after M22 but before M23 (v19).
#[derive(Serialize, Deserialize)]
struct CheckpointV19 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV19,
}

/// Checkpoint layout after M23 but before M24 (v20).
#[derive(Serialize, Deserialize)]
struct CheckpointV20 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV20,
}

/// Checkpoint layout after M24 but before M27 civilisation (v21).
#[derive(Serialize, Deserialize)]
struct CheckpointV21 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV21,
}

/// Checkpoint layout after M27 civilisation but before M28-M39 (v22).
#[derive(Serialize, Deserialize)]
struct CheckpointV22 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV22,
}

/// Checkpoint layout after M28-M39 batch but before M42-M52 (v23).
#[derive(Serialize, Deserialize)]
struct CheckpointV23 {
    format_version: u32,
    app_version: String,
    saved_wall_unix: u64,
    world: WorldV23,
}

#[derive(Clone, Debug)]
pub struct LoadedWorld {
    pub world: World,
    pub saved_wall_unix: u64,
    pub path: PathBuf,
}

pub fn world_dir(data_dir: &Path, world: &str) -> PathBuf {
    data_dir.join("worlds").join(world)
}
pub fn checkpoint_dir(data_dir: &Path, world: &str) -> PathBuf {
    world_dir(data_dir, world).join("checkpoints")
}
pub fn journal_path(data_dir: &Path, world: &str) -> PathBuf {
    world_dir(data_dir, world).join("journal.jsonl")
}
pub fn events_path(data_dir: &Path, world: &str) -> PathBuf {
    world_dir(data_dir, world).join("events.jsonl")
}
pub fn history_path(data_dir: &Path, world: &str) -> PathBuf {
    world_dir(data_dir, world).join("history.csv")
}

fn ensure_world_dirs(data_dir: &Path, world: &str) -> io::Result<()> {
    fs::create_dir_all(checkpoint_dir(data_dir, world))?;
    fs::create_dir_all(world_dir(data_dir, world))?;
    Ok(())
}

pub fn list_checkpoints(data_dir: &Path, world: &str) -> Vec<PathBuf> {
    let dir = checkpoint_dir(data_dir, world);
    let mut v: Vec<PathBuf> = match fs::read_dir(&dir) {
        Ok(rd) => rd
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .map(|n| n.starts_with("checkpoint_") && n.ends_with(".pcp"))
                    .unwrap_or(false)
            })
            .collect(),
        Err(_) => Vec::new(),
    };
    // Filenames are checkpoint_<zero-padded tick>_<unix>.pcp, so reverse lexical
    // order is newest tick first.
    v.sort();
    v.reverse();
    v
}

/// Save a checkpoint atomically and prune old ones. Returns the new path.
pub fn save_checkpoint(data_dir: &Path, world: &str, world_state: &World, wall_unix: u64) -> Result<PathBuf, PersistError> {
    ensure_world_dirs(data_dir, world)?;
    let dir = checkpoint_dir(data_dir, world);
    let cp = CheckpointRef {
        format_version: FORMAT_VERSION,
        app_version: env!("CARGO_PKG_VERSION"),
        saved_wall_unix: wall_unix,
        world: world_state,
    };
    let payload = bincode::serialize(&cp).map_err(|e| PersistError::Corrupt(e.to_string()))?;
    let crc = crc32fast::hash(&payload);
    let final_path = dir.join(format!("checkpoint_{:012}_{}.pcp", world_state.tick, wall_unix));
    let tmp_path = dir.join(format!("checkpoint_{:012}_{}.pcp.tmp", world_state.tick, wall_unix));
    {
        let mut f = File::create(&tmp_path)?;
        f.write_all(MAGIC)?;
        f.write_all(&FORMAT_VERSION.to_le_bytes())?;
        f.write_all(&(payload.len() as u64).to_le_bytes())?;
        f.write_all(&crc.to_le_bytes())?;
        f.write_all(&payload)?;
        f.sync_all()?;
    }
    fs::rename(&tmp_path, &final_path)?;
    // Best-effort directory fsync.
    if let Ok(d) = File::open(&dir) {
        let _ = d.sync_all();
    }
    prune_checkpoints(&dir, KEEP_CHECKPOINTS);
    Ok(final_path)
}

fn prune_checkpoints(dir: &Path, keep: usize) {
    let mut files: Vec<PathBuf> = match fs::read_dir(dir) {
        Ok(rd) => rd
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .map(|n| n.starts_with("checkpoint_") && n.ends_with(".pcp"))
                    .unwrap_or(false)
            })
            .collect(),
        Err(_) => return,
    };
    files.sort();
    files.reverse();
    for p in files.into_iter().skip(keep) {
        let _ = fs::remove_file(p);
    }
}

fn load_file(path: &Path) -> Result<LoadedWorld, PersistError> {
    let data = fs::read(path)?;
    if data.len() < 24 {
        return Err(PersistError::Corrupt("file shorter than header".into()));
    }
    if &data[0..8] != MAGIC {
        return Err(PersistError::Corrupt("bad magic".into()));
    }
    let version = u32::from_le_bytes(data[8..12].try_into().unwrap());
    if version == 0 || version > FORMAT_VERSION {
        return Err(PersistError::Corrupt(format!("unsupported format version {version}")));
    }
    let len = u64::from_le_bytes(data[12..20].try_into().unwrap()) as usize;
    let crc = u32::from_le_bytes(data[20..24].try_into().unwrap());
    if data.len() != 24 + len {
        return Err(PersistError::Corrupt("length mismatch".into()));
    }
    let payload = &data[24..];
    if crc32fast::hash(payload) != crc {
        return Err(PersistError::Corrupt("CRC mismatch".into()));
    }
    if version == 1 {
        let cp: CheckpointV1 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 1 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // Pre-plate-tectonics world: add plates and the 3-D ocean in place.
        let world = World::from_v1(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 2 {
        let cp: CheckpointV2 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 2 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // Plate-tectonics world without 3-D ocean: add the 32-level ocean in place.
        let world = World::from_v2(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 3 {
        let cp: CheckpointV3 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 3 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // 3-D-ocean world without ice sheets/carbon cycle: add those in place.
        let world = World::from_v3(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 4 {
        let cp: CheckpointV4 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 4 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // Ice/sea-level/carbon world without the 3-D atmosphere: add it in place.
        let world = World::from_v4(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 5 {
        let cp: CheckpointV5 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 5 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // 3-D-atmosphere world without marine biosphere/soil carbon/fire: add in place.
        let world = World::from_v5(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 6 {
        let cp: CheckpointV6 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 6 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // Marine/soil/fire world with kinematic plates: seed hotspots + forces in place.
        let world = World::from_v6(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 7 {
        let cp: CheckpointV7 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 7 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // Force-balanced geodynamics world without 3-D ocean BGC: expand columns in place.
        let world = World::from_v7(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 8 {
        let cp: CheckpointV8 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 8 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        // BGC world without M12-M15 extensions: initialise them in place.
        let world = World::from_v8(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 12 {
        let cp: CheckpointV12 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 12 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v12(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 14 {
        let cp: CheckpointV14 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 14 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v14(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 15 {
        let cp: CheckpointV15 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 15 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v15(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 16 {
        let cp: CheckpointV16 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 16 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v16(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 17 {
        let cp: CheckpointV17 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 17 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v17(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 18 {
        let cp: CheckpointV18 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 18 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v18(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 19 {
        let cp: CheckpointV19 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 19 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v19(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 20 {
        let cp: CheckpointV20 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 20 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v20(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 21 {
        let cp: CheckpointV21 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 21 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v21(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 22 {
        let cp: CheckpointV22 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 22 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v22(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    if version == 23 {
        let cp: CheckpointV23 = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
        if cp.format_version != 23 {
            return Err(PersistError::Corrupt("inner format mismatch".into()));
        }
        let world = World::from_v23(cp.world);
        return Ok(LoadedWorld { world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() });
    }
    let cp: Checkpoint = bincode::deserialize(payload).map_err(|e| PersistError::Corrupt(e.to_string()))?;
    if cp.format_version != FORMAT_VERSION {
        return Err(PersistError::Corrupt("inner format mismatch".into()));
    }
    Ok(LoadedWorld { world: cp.world, saved_wall_unix: cp.saved_wall_unix, path: path.to_path_buf() })
}

/// Try checkpoints newest-first; return the newest valid one together with
/// any corruption warnings encountered.
pub fn load_latest(data_dir: &Path, world: &str) -> Result<Option<LoadedWorld>, PersistError> {
    let files = list_checkpoints(data_dir, world);
    let mut errors = Vec::new();
    for p in files {
        match load_file(&p) {
            Ok(mut loaded) => {
                for e in errors {
                    eprintln!("warning: skipping corrupt checkpoint: {e}");
                }
                loaded.world.pending_events.clear();
                return Ok(Some(loaded));
            }
            Err(e) => errors.push(format!("{}: {e}", p.display())),
        }
    }
    if let Some(last) = errors.pop() {
        eprintln!("warning: no valid checkpoint ({last})");
    }
    Ok(None)
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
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

fn kind_name(k: EventKind) -> &'static str {
    match k {
        EventKind::Info => "info",
        EventKind::Season => "season",
        EventKind::Climate => "climate",
        EventKind::Life => "life",
        EventKind::Geology => "geology",
        EventKind::User => "user",
    }
}

/// Append human-facing chronicle events to `events.jsonl`.
pub fn append_events(data_dir: &Path, world: &str, events: &[Event]) -> io::Result<()> {
    if events.is_empty() {
        return Ok(());
    }
    ensure_world_dirs(data_dir, world)?;
    let mut f = OpenOptions::new().create(true).append(true).open(events_path(data_dir, world))?;
    for e in events {
        writeln!(
            f,
            "{{\"tick\":{},\"time\":\"{}\",\"kind\":\"{}\",\"message\":\"{}\"}}",
            e.tick,
            json_escape(&e.time_label),
            kind_name(e.kind),
            json_escape(&e.message)
        )?;
    }
    f.flush()
}

/// Append a free-form daemon journal entry.
pub fn append_journal(data_dir: &Path, world: &str, wall_unix: u64, message: &str) -> io::Result<()> {
    ensure_world_dirs(data_dir, world)?;
    let mut f = OpenOptions::new().create(true).append(true).open(journal_path(data_dir, world))?;
    writeln!(f, "{{\"wall_unix\":{},\"message\":\"{}\"}}", wall_unix, json_escape(message))?;
    f.flush()
}

/// Append one line of daily diagnostics to `history.csv` (chronological).
pub fn append_history(data_dir: &Path, world: &str, world_state: &World) -> io::Result<()> {
    ensure_world_dirs(data_dir, world)?;
    let path = history_path(data_dir, world);
    let new_file = !path.exists();
    let mut f = OpenOptions::new().create(true).append(true).open(&path)?;
    if new_file {
        writeln!(f, "tick,date,mean_temp_c,ice_fraction,mean_precip_mm_day,total_biomass_gt,mean_cloud")?;
    }
    let m = &world_state.last_metrics;
    writeln!(
        f,
        "{},{},{:.3},{:.5},{:.4},{:.3},{:.4}",
        world_state.tick,
        crate::world::date_label(world_state.tick),
        m.mean_temp_c,
        m.ice_fraction,
        m.mean_precip_mm_day,
        m.total_biomass_gt,
        m.cloud_fraction
    )?;
    f.flush()
}
