//! Shared wire protocol and snapshot types for `planetd`, `planet-tui` and `planetctl`.

use serde::{Deserialize, Serialize};
use std::io::{self, Read, Write};

/// Number of 6-hour ticks in one simulated day.
pub const TICKS_PER_DAY: u64 = 4;
/// Ticks per real second at speed 1x: one 6-hour tick every 2 seconds = 1 sim day / 8 s.
pub const BASE_TICKS_PER_SEC: f64 = 0.5;
pub const MAX_FRAME_BYTES: usize = 64 * 1024 * 1024;

// Snapshot layer indices. Layers 0..=9 are displayable; 10..=12 are auxiliary.
pub const L_TEMP: usize = 0;
pub const L_PRECIP: usize = 1;
pub const L_CLOUD: usize = 2;
pub const L_ELEV: usize = 3;
pub const L_BIOME: usize = 4;
pub const L_VEG: usize = 5;
pub const L_SOIL: usize = 6;
pub const L_SNOWICE: usize = 7;
pub const L_RIVER: usize = 8;
pub const L_WIND: usize = 9;
/// Encoded tectonics: `plate_id + 32 * boundary_code` (boundary_code 0 = interior,
/// 1 = convergent, 2 = divergent, 3 = transform). Sample with nearest-neighbour.
pub const L_TECT: usize = 10;
pub const L_CRUST_AGE: usize = 11;
pub const L_CRUST_THICK: usize = 12;
pub const L_VOLCANO: usize = 13;
/// Ocean surface current speed (m/s), displayable as the "Currents" layer.
pub const L_CURR: usize = 14;
pub const L_CURR_U: usize = 15;
pub const L_CURR_V: usize = 16;
/// Deep-ocean temperature (deg C, depth-averaged below the mixed layer).
pub const L_DEEP_T: usize = 20;
/// Deep-ocean salinity (PSU).
pub const L_DEEP_S: usize = 21;
/// Land ice-sheet thickness (metres; zero on ocean and ice-free land).
pub const L_ICE_SHEET: usize = 22;
/// Upper-troposphere (~300 hPa) temperature, deg C (format v5).
pub const L_ATM_T: usize = 23;
/// Upper-troposphere (~300 hPa) wind speed, m/s.
pub const L_ATM_SPEED: usize = 24;
/// Upper-troposphere (~300 hPa) wind components, m/s.
pub const L_ATM_U: usize = 25;
pub const L_ATM_V: usize = 26;
/// Column-mean cloud fraction from the 16-level atmosphere, 0..1.
pub const L_ATM_CLOUD: usize = 27;
/// Marine biosphere & soil carbon/fire (format v6).
pub const L_PLANKTON: usize = 28;
pub const L_FISH: usize = 29;
pub const L_NUTRIENT: usize = 30;
pub const L_SOIL_C: usize = 31;
pub const L_FIRE: usize = 32;
/// Ocean biogeochemistry (format v8): surface O2 mg/L, surface pH, deep nutrient mmol/m3.
pub const L_O2: usize = 33;
pub const L_PH: usize = 34;
pub const L_NUTRIENT_DEEP: usize = 35;
/// Carbonate chemistry and terrestrial fauna (format v12).
pub const L_OMEGA: usize = 36;
pub const L_DIC: usize = 37;
pub const L_ALK: usize = 38;
pub const L_HERBIVORE: usize = 39;
pub const L_PREDATOR: usize = 40;
pub const L_BIODIV: usize = 41;
pub const L_SEAICE_THICK: usize = 42;
pub const L_DEEP_CURR: usize = 43;
pub const L_DEEP_CURR_U: usize = 44;
pub const L_DEEP_CURR_V: usize = 45;
pub const L_GROUNDWATER: usize = 46;
pub const L_WETLAND: usize = 47;
pub const L_SOIL_N: usize = 48;
pub const L_PFT_DOM: usize = 49;
pub const L_PFT_FRAC: usize = 50;
pub const L_GUILD_DOM: usize = 51;
pub const L_CALCIFIER: usize = 52;
pub const L_TRAIT_HEAT: usize = 53;
pub const L_TRAIT_COLD: usize = 54;
pub const L_PERMAFROST: usize = 55;
pub const L_PERMAFROST_C: usize = 56;
/// M20 prognostic atmosphere & cloud microphysics (format v17).
pub const L_CWP: usize = 57;
pub const L_LWP: usize = 58;
pub const L_IWP: usize = 59;
pub const L_AEROSOL: usize = 60;
pub const L_OMEGA500: usize = 61;
pub const L_PS_ANOM: usize = 62;
/// M21 land hydrology depth & sediment routing (format v18).
pub const L_LAKE_DEPTH: usize = 63;
pub const L_WETLAND_DEPTH: usize = 64;
pub const L_GW_FLUX: usize = 65;
pub const L_SEDIMENT: usize = 66;
pub const L_FLOOD_SED: usize = 67;
pub const L_DELTA_SED: usize = 68;
pub const L_SOIL_FROST: usize = 69;
/// M22 biogeochemical completeness (format v19).
pub const L_SOIL_P: usize = 70;
pub const L_OCEAN_P: usize = 71;
pub const L_OCEAN_FE: usize = 72;
pub const L_CARB_SED: usize = 73;
/// M23 deep geodynamics & mantle evolution (format v20).
pub const L_DYNAMIC_TOPO: usize = 74;
/// M24 animal behaviour, migration & evolution (format v21).
pub const L_MIGRATION: usize = 75;
pub const L_FISH_TOP: usize = 76;
pub const L_HERB_TRAIT: usize = 77;
pub const L_PRED_TRAIT: usize = 78;
/// M27 civilisation layer (format v22).
pub const L_POP: usize = 79;
pub const L_CIV_DEV: usize = 80;
pub const L_AGRI: usize = 81;
pub const L_EMISSIONS: usize = 82;
pub const L_CIV_TRADE: usize = 83;
/// M28-M39 expanded systems (format v23).
pub const L_STORM: usize = 84;
pub const L_ICE_SHELF: usize = 85;
pub const L_ICEBERG: usize = 86;
pub const L_VOLC_AEROSOL: usize = 87;
pub const L_OZONE: usize = 88;
pub const L_FLOOD_DEPTH: usize = 89;
pub const L_CLATHRATE: usize = 90;
pub const L_LAND_SPECIES: usize = 91;
pub const L_OCEAN_SPECIES: usize = 92;
pub const L_SOIL_MICROBE: usize = 93;
pub const L_MANTLE_FLOW: usize = 94;
/// M42-M52 batch (format v24).
pub const L_CIV_POLLUTION: usize = 95;
pub const L_SOIL_SALINITY: usize = 96;
pub const L_PRECIP_CONV: usize = 97;
pub const L_SNOW_ALBEDO: usize = 98;
pub const L_TOXICITY: usize = 99;
pub const L_LITHO_STRENGTH: usize = 100;
pub const L_LAND_SPECIES_AGE: usize = 101;
pub const L_OCEAN_SPECIES_AGE: usize = 102;
pub const L_ICE_BASAL_MELT: usize = 103;
pub const L_FLOOD_EXTENT: usize = 104;
pub const L_WIND_U: usize = 17;
pub const L_WIND_V: usize = 18;
pub const L_LAND: usize = 19;
pub const N_SNAP_LAYERS: usize = 105;
pub const N_DISPLAY_LAYERS: usize = 24;

// Biome codes (must stay in sync with planet-tui's palette).
pub const B_OCEAN: u8 = 0;
pub const B_SEAICE: u8 = 1;
pub const B_ICE: u8 = 2;
pub const B_TUNDRA: u8 = 3;
pub const B_BOREAL: u8 = 4;
pub const B_TEMPERATE: u8 = 5;
pub const B_GRASSLAND: u8 = 6;
pub const B_DESERT: u8 = 7;
pub const B_SAVANNA: u8 = 8;
pub const B_TROPICAL: u8 = 9;
pub const B_ALPINE: u8 = 10;

#[derive(Serialize, Deserialize, Clone, Debug)]
pub enum Request {
    /// Register as a TUI viewer and subscribe to snapshots.
    Hello { client: String },
    /// Fetch a one-off status reply (used by `planetctl`).
    Status,
    /// Save a checkpoint immediately.
    Save,
    SetSpeed { speed: f32 },
    TogglePause,
    SetPaused { paused: bool },
    Terraform {
        lat: f32,
        lon: f32,
        radius_deg: f32,
        kind: TerraformKind,
    },
    /// Vertical atmosphere/ocean cross-section at a latitude/longitude.
    Section { lat: f32, lon: f32 },
    /// Recent history samples (tail of the history ring).
    History { limit: usize },
    /// Recent chronicle events (tail, oldest first).
    Events { limit: usize },
    /// Save a branch checkpoint of the current world for rereplay/branching.
    Branch { name: String },
    /// M39 planetary engineering scenario controls (0..1 each).
    Geoengineering { solar: f32, ocean_fe: f32, co2_drawdown: f32 },
    /// M40 human-readable full-state summary report.
    Report,
    /// M50 named scenario/preset (snowball, hothouse, impact_winter, geoengineering, supervolcano, preindustrial, custom).
    Scenario { name: String },
    /// M43 civilisation policy controls (tax 0..1, green 0..1, fisheries 0..1).
    Policy { tax: f32, green: f32, fisheries: f32 },
}

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
pub enum TerraformKind {
    RaiseLand,
    LowerLand,
    Warm,
    Cool,
    Rain,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub enum ServerMsg {
    Snapshot(Box<Snapshot>),
    Status(Box<StatusInfo>),
    Section(Box<SectionData>),
    History(Vec<HistorySample>),
    Events(Vec<Event>),
    Report(String),
    Ack { ok: bool, message: String },
}

/// Vertical cross-section through one model column (M25 observability).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct SectionData {
    pub world_name: String,
    pub tick: u64,
    pub date_label: String,
    pub lat_deg: f32,
    pub lon_deg: f32,
    pub cell_x: u32,
    pub cell_y: u32,
    pub is_ocean: bool,
    pub elevation_m: f32,
    pub surface_temp_c: f32,
    pub surface_pressure_hpa: f32,
    pub atm_sigma: Vec<f32>,
    pub atm_t_c: Vec<f32>,
    pub atm_q_gkg: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u_ms: Vec<f32>,
    pub atm_v_ms: Vec<f32>,
    pub atm_omega_pa_s: Vec<f32>,
    pub atm_clw_gkg: Vec<f32>,
    pub atm_ciw_gkg: Vec<f32>,
    pub ocean_depth_m: Vec<f32>,
    pub ocean_t_c: Vec<f32>,
    pub ocean_s_psu: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct StatusInfo {
    pub world_name: String,
    pub tick: u64,
    pub date_label: String,
    pub paused: bool,
    pub speed: f32,
    pub target_tps: f32,
    pub actual_tps: f32,
    pub viewers: u32,
    pub mean_temp_c: f32,
    pub ice_fraction: f32,
    pub land_fraction: f32,
    pub last_checkpoint_tick: u64,
    pub last_save_age_s: f32,
    pub civ_population_millions: f32,
    pub civ_emissions_gtc_yr: f32,
    pub civ_stage: u8,
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Event {
    pub tick: u64,
    pub time_label: String,
    pub kind: EventKind,
    pub message: String,
}

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventKind {
    Info,
    Season,
    Climate,
    Life,
    Geology,
    User,
}

#[derive(Serialize, Deserialize, Clone, Debug, Default)]
pub struct HistorySample {
    pub tick: u64,
    pub mean_temp_c: f32,
    pub ice_fraction: f32,
    pub mean_precip_mm_day: f32,
    pub total_biomass_gt: f32,
    pub mean_cloud: f32,
}

#[derive(Serialize, Deserialize, Clone, Debug, Default)]
pub struct GlobalMetrics {
    pub mean_temp_c: f32,
    pub min_temp_c: f32,
    pub max_temp_c: f32,
    pub ice_fraction: f32,
    pub land_fraction: f32,
    pub cloud_fraction: f32,
    pub mean_precip_mm_day: f32,
    pub mean_evap_mm_day: f32,
    pub mean_soil_fraction: f32,
    pub mean_veg: f32,
    pub total_biomass_gt: f32,
    pub river_outflow_sv: f32,
    pub co2_ppm: f32,
}

/// M21 land hydrology / sediment diagnostics (separate from the frozen
/// GlobalMetrics layout stored in historical checkpoints).
#[derive(Serialize, Deserialize, Clone, Debug, Default)]
pub struct HydroMetrics {
    pub flood_fraction: f32,
    pub drought_fraction: f32,
    pub mean_lake_depth_m: f32,
    pub mean_sed_conc: f32,
    pub mean_frost: f32,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Snapshot {
    pub world_name: String,
    pub tick: u64,
    pub sim_days: f64,
    pub year: u32,
    pub day_of_year: f64,
    pub hour: f32,
    pub season: String,
    pub subsolar_lat: f32,
    pub subsolar_lon: f32,
    pub speed: f32,
    pub paused: bool,
    pub target_tps: f32,
    pub actual_tps: f32,
    pub viewers: u32,
    pub grid_w: u16,
    pub grid_h: u16,
    /// `N_SNAP_LAYERS` planar grids, row-major, north to south, west to east.
    pub layers: Vec<Vec<f32>>,
    pub global: GlobalMetrics,
    pub history: Vec<HistorySample>,
    pub events: Vec<Event>,
    pub last_save_age_s: f32,
    pub last_checkpoint_tick: u64,
    pub wall_unix: u64,
    /// Eustatic sea-level anomaly vs. world creation, metres (+ = higher).
    pub sea_level_m: f32,
    /// Area fraction of land covered by thick land ice (> 1 m).
    pub land_ice_fraction: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    /// 3-D atmosphere summary (format v5).
    pub atm_mean_temp_c: f32,
    pub atm_upper_temp_c: f32,
    pub atm_upper_speed_ms: f32,
    pub atm_cloud_fraction: f32,
    /// Marine biosphere & soil carbon/fire summaries (format v6).
    pub plankton_gt_c: f32,
    pub fish_gt_c: f32,
    pub soil_carbon_gt_c: f32,
    pub fire_area_fraction: f32,
    pub marine_export_gtc_yr: f32,
    pub ocean_nutrient_mean: f32,
    /// Geodynamic diagnostics (format v7): per-plate surface speed and
    /// normalised slab-pull / ridge-push drive, plus continental cycle state.
    pub plate_speed_km_yr: Vec<f32>,
    pub plate_slab_pull: Vec<f32>,
    pub plate_ridge_push: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub hotspot_count: u8,
    /// Ocean biogeochemistry summaries (format v8).
    pub ocean_mean_o2_mg_l: f32,
    pub ocean_mean_ph: f32,
    pub ocean_deep_nutrient_mean: f32,
    /// Format v12 summaries: steric sea level, carbonate saturation, fauna.
    pub steric_sea_level_m: f32,
    pub ocean_mean_omega: f32,
    pub herbivore_gt_c: f32,
    pub predator_gt_c: f32,
    pub mean_biodiversity: f32,
    /// M19 orbital forcing / permafrost / methane.
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub permafrost_fraction: f32,
    pub glacial_state: u8,
    /// M20 prognostic atmosphere / cloud microphysics summaries.
    pub atm_mean_omega_pa_s: f32,
    pub atm_mean_cwp_gm2: f32,
    pub atm_aerosol_mean: f32,
    pub atm_ps_anom_rms_hpa: f32,
    /// M21 hydrology / sediment diagnostics.
    pub hydro: HydroMetrics,
    /// M22 methane clathrate reservoir and release diagnostic.
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
    /// M23 mantle thermal state and metamorphic degassing.
    pub mantle_temp_c: f32,
    pub metamorphic_degassing_gtc_yr: f32,
    pub hotspot_head_max_km: f32,
    /// M24 fauna life cycles / migration / marine food web.
    pub species_richness: f32,
    pub fish_top_gt_c: f32,
    pub herb_juv_gt_c: f32,
    pub pred_juv_gt_c: f32,
    /// M27 civilisation summaries.
    pub civ_population_millions: f32,
    pub civ_emissions_gtc_yr: f32,
    pub civ_methane_gtc_yr: f32,
    pub civ_development_mean: f32,
    pub civ_agriculture_fraction: f32,
    pub civ_trade_index: f32,
    pub civ_stage: u8,
    /// M28-M39 summaries.
    pub civ_stability_mean: f32,
    pub civ_infra_mean: f32,
    pub urban_fraction: f32,
    pub civ_energy_tw: f32,
    pub storm_mean: f32,
    pub ice_shelf_volume_gt: f32,
    pub iceberg_volume_gt: f32,
    pub volcanic_aerosol_mean: f32,
    pub ozone_mean_du: f32,
    pub n2o_ppb: f32,
    pub seafloor_weathering_gtc_yr: f32,
    pub land_species_total: f32,
    pub ocean_species_total: f32,
    pub fishery_harvest_gtc_yr: f32,
    pub wetland_methane_gtc_yr: f32,
    pub mantle_flow_mean: f32,
    pub moon_phase: f32,
    pub solar_lum_factor: f32,
    pub magnetic_dipole: f32,
    pub impact_winter: f32,
    pub catastrophe_count: u32,
    pub geo_solar: f32,
    pub geo_fertilize: f32,
    pub geo_drawdown: f32,
    /// M42-M52 summaries.
    pub scenario: String,
    pub precip_conv_mean: f32,
    pub precip_large_mean: f32,
    pub mean_snow_albedo: f32,
    pub soil_salinity_mean: f32,
    pub civ_wealth_mean: f32,
    pub civ_pollution_mean: f32,
    pub civ_unrest_mean: f32,
    pub toxicity_mean: f32,
    pub mean_lineage_age_myr: f32,
    pub ice_basal_melt_total: f32,
    pub flood_extent_mean: f32,
}

impl Snapshot {
    pub fn layer(&self, layer: usize) -> Option<&[f32]> {
        self.layers.get(layer).map(|v| v.as_slice())
    }
}

/// Runtime-only values supplied by the daemon when assembling a snapshot.
#[derive(Clone, Debug, Default)]
pub struct RuntimeInfo {
    pub paused: bool,
    pub actual_tps: f32,
    pub viewers: u32,
    pub last_save_age_s: f32,
    pub last_checkpoint_tick: u64,
    pub wall_unix: u64,
}

pub fn write_frame<T: Serialize>(w: &mut impl Write, msg: &T) -> io::Result<()> {
    let bytes = bincode::serialize(msg).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    if bytes.len() > MAX_FRAME_BYTES {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "frame too large"));
    }
    w.write_all(&(bytes.len() as u32).to_le_bytes())?;
    w.write_all(&bytes)?;
    w.flush()
}

pub fn read_frame<T: for<'de> Deserialize<'de>>(r: &mut impl Read) -> io::Result<T> {
    let mut len_buf = [0u8; 4];
    r.read_exact(&mut len_buf)?;
    let len = u32::from_le_bytes(len_buf) as usize;
    if len == 0 || len > MAX_FRAME_BYTES {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid frame length"));
    }
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    bincode::deserialize(&buf).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Sequential speed steps exposed by the TUI and `planetctl`.
pub const SPEED_STEPS: [f32; 9] = [0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];

pub fn next_speed(current: f32, up: bool) -> f32 {
    let idx = SPEED_STEPS
        .iter()
        .position(|s| (*s - current).abs() < 0.01)
        .unwrap_or(3);
    if up {
        SPEED_STEPS[(idx + 1).min(SPEED_STEPS.len() - 1)]
    } else {
        SPEED_STEPS[idx.saturating_sub(1)]
    }
}

pub fn speed_label(speed: f32) -> String {
    if speed <= 0.0 {
        "PAUSED".to_string()
    } else if (speed.fract()).abs() < 0.01 {
        format!("{speed:.0}x")
    } else {
        format!("{speed:.1}x")
    }
}
