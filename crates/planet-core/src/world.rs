//! `TERRA` planet model: terrain, seasonal energy balance, moisture transport,
//! hydrology, sea ice and a simple biosphere. Everything here is deterministic
//! given the seed and tick count.

use crate::protocol::*;
use crate::terrain;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

pub const PI: f64 = std::f64::consts::PI;
pub const TICKS_PER_YEAR: f64 = 365.25 * TICKS_PER_DAY as f64;
pub const START_TICK: u64 = 316; // Year 0, day 80 (northern spring equinox)
pub const SECONDS_PER_TICK: f64 = 6.0 * 3600.0;
pub const DT_DAYS: f32 = 0.25;
pub const R_EARTH_M: f64 = 6.371e6;
pub const STEFAN: f64 = 5.670374419e-8;
pub const SOLAR_CONST: f64 = 1361.0;
pub const OBLIQUITY_DEG: f64 = 23.44;
pub const SOIL_CAP_MM: f32 = 220.0;
pub const CP_OCEAN: f32 = 2.4e8;
pub const CP_LAND: f32 = 6.0e7;
pub const CP_ICE: f32 = 4.0e7;
pub const DIFF_D: f64 = 0.70;
pub const HISTORY_STRIDE: u64 = 10;
pub const HISTORY_CAP: usize = 240;
/// Slow geology (fluvial erosion + tectonic uplift) runs every 80 ticks = 20 sim days.
pub const GEO_STRIDE: u64 = 80;
/// Fluvial erosion coefficient (accelerated for watchability; see README).
pub const K_EROSION: f32 = 8.0;
/// Tectonic uplift: base rate + relief-proportional rate, metres per year.
pub const UPLIFT_BASE: f32 = 0.06;
pub const UPLIFT_RELIEF: f32 = 0.85;

// Plate tectonics
pub const MAX_PLATES: usize = 12;
pub const TICKS_PER_YEAR_INT: u64 = 1461; // 365.25 days * 4 ticks/day
pub const PLATE_OMEGA_MIN: f32 = 0.8e-3; // rad per sim year (accelerated; ~5-13 km/yr surface speed)
pub const PLATE_OMEGA_RANGE: f32 = 1.3e-3;
pub const TECT_CONV_THRESHOLD: f32 = 800.0; // m/yr
pub const TECT_SHEAR_THRESHOLD: f32 = 300.0; // m/yr
pub const PLATE_CODE_STRIDE: f32 = 32.0;

// Ocean circulation (diagnosed currents + upwelling; no extra persistent state)
pub const OCEAN_DEEP_TEMP_C: f32 = 4.0;
pub const UPWELL_COOL_K: f32 = 1.2; // W/m2/K at full upwelling

// 3-D ocean column model (format v3): 32 levels, column-major storage.
pub const OCEAN_LAYERS: usize = 32;
pub const OCEAN_MIXED_DZ: f32 = 35.0; // surface mixed-layer thickness, m
pub const OCEAN_DZ_STEP: f32 = 8.0;   // each deeper layer is this much thicker
/// 1-based level index used as the source of upwelled deep water (~550 m).
pub const OCEAN_UPWELL_LEVEL: usize = 8;

// Cryosphere, sea level and carbon cycle (format v4)
pub const ICE_STRIDE: u64 = 20; // land-ice flow + sea-level update every 20 ticks (5 days)
pub const ICE_FLOW_K: f64 = 0.35; // ice-flow mobility, per day per unit slope
pub const ICE_CALVE_FRAC: f32 = 0.20; // max fraction of ice thickness moved per step
pub const CO2_PER_PPM_GT: f32 = 2.12; // GtC per ppm atmospheric CO2
pub const OCEAN_C_SURF_REF_GT: f32 = 1250.0;
pub const OCEAN_C_SURF_INIT_GT: f32 = 1250.0;
pub const OCEAN_C_DEEP_INIT_GT: f32 = 37000.0;
pub const CO2_INIT_PPM: f32 = 420.0;

// 3-D atmosphere (format v5): 16 sigma levels, cell-major storage.
pub const ATM_LAYERS: usize = 16;
/// Sigma (p / p_surface) edges from the surface (1.0) to the model top (~2 hPa).
pub const ATM_SIGMA_EDGE: [f32; ATM_LAYERS + 1] = [
    1.0, 0.94, 0.86, 0.77, 0.67, 0.56, 0.45, 0.35, 0.26, 0.185, 0.125, 0.080, 0.048, 0.026, 0.013, 0.005, 0.002,
];
/// Upper-troposphere level used for the jet-stream diagnostics (~305 hPa mid).
pub const ATM_LEVEL_250: usize = 7;
/// Every tick advect upper-air T and q? 1 = every 6 h; increases if >1.
pub const ATM_ADV_STRIDE: u64 = 2;
/// Surface-atmosphere sensible heat exchange coefficient (W/m2/K).
pub const ATM_SENS_K: f32 = 4.0;
pub const CP_AIR: f64 = 1004.5;
pub const RD_AIR: f64 = 287.05;
pub const G_GRAV: f64 = 9.81;
pub const LV_CP: f32 = 2.49; // K warming per g/kg of condensation

// Marine biosphere, soil carbon and fire (format v6)
pub const SOIL_C_FAST_CAP: f32 = 40.0; // kg C/m^2 litter/labile pool cap
pub const SOIL_C_SLOW_CAP: f32 = 100.0; // kg C/m^2 humus/recalcitrant pool cap
pub const SOIL_FAST_K: f32 = 0.0050; // daily decomposition rate at 15 C, moist
pub const SOIL_SLOW_K: f32 = 0.00020; // daily humus decay rate
pub const SOIL_HUMIFY_FRAC: f32 = 0.12;
pub const PLANKTON_KCAL_PER_MMOL_N: f32 = 2.7; // g C/m^2 supported per mmol N/m^3 in 35 m mixed layer
pub const MARINE_DEEP_DEPTH_M: f32 = 4000.0;
pub const FIRE_DECAY: f32 = 0.66; // daily fire persistence
pub const FIRE_IGNITE_P: f32 = 0.00018; // per-cell daily ignition probability in dry fuel

// Plate geodynamics / mantle hotspots / supercontinent cycle (format v7)
pub const HOTSPOT_COUNT: usize = 8;
pub const HOTSPOT_RADIUS_DEG: f32 = 3.0;
pub const HOTSPOT_UPLIFT_M_YR: f32 = 140.0;
pub const PLATE_DRIVE_K: f32 = 0.00030;
pub const PLATE_DAMP_K: f32 = 0.25;
pub const PLATE_OMEGA_FLOOR: f32 = 0.00035; // ~2.2 km/yr minimum drift
pub const PLATE_OMEGA_MAX: f32 = 0.0030; // ~19 km/yr cap
pub const SUPER_INDEX_LOW: f32 = 0.145;
pub const SUPER_INDEX_HIGH: f32 = 0.175;

// 3-D ocean biogeochemistry (format v8)
pub const O2_PER_N_MG_L: f32 = 0.276; // mg O2/L consumed per mmol N/m3 remineralised
pub const OCEAN_REMIN_DEPTH_M: f32 = 1000.0; // sinking particle remineralisation e-fold depth
pub const OCEAN_BGC_UPWELL_LEVEL: usize = 12; // ~1.1 km nutrient/O2 entrainment source
pub const OCEAN_O2_GAS_RATE: f32 = 0.20; // daily air-sea O2 equilibration rate
pub const OCEAN_NUTRIENT_UPWELL_RATE: f32 = 0.75; // daily surface entrainment at full upwelling
pub const OCEAN_O2_UPWELL_RATE: f32 = 0.25;
pub const OCEAN_NUTRIENT_BG_MIX: f32 = 0.025; // daily background thermocline nutrient entrainment
pub const OCEAN_O2_BG_MIX: f32 = 0.010;
pub const OCEAN_DEEP_NUTR: f32 = 2.4;

// Coupled atmosphere hydrology, cryosphere, carbonate chemistry and fauna (format v12)
pub const ATM_COLUMN_STRIDE: u64 = 2; // 12-hour atmospheric column step
pub const GIAA_RATE: f32 = 0.0008; // per 5-day ice step
pub const SEA_ICE_DRIFT_WIND: f32 = 0.012; // ice drift as fraction of surface wind
pub const STERIC_ALPHA: f32 = 0.00020; // /K
pub const STERIC_BETA: f32 = 0.00075; // /PSU
// M16 3-D ocean circulation / M17 land hydrology-nutrients (format v14)
pub const OCEAN_CIRV_STRIDE: u64 = 16; // 4-day full 3-D advection/circulation update
pub const OCEAN_THERMAL_WIND_SCALE: f32 = 0.35;
pub const OCEAN_RHO_ALPHA: f32 = 2.5e-4;
pub const OCEAN_RHO_BETA: f32 = 7.5e-4;
pub const GROUNDWATER_CAP: f32 = 600.0;
pub const SOIL_N_INIT: f32 = 2.0;
// M18 ecosystem evolution (format v15)
pub const N_PFT: usize = 6;
pub const N_GUILD: usize = 4;
// M19 orbital forcing, permafrost & methane (format v16)
pub const ORB_ECC_PERIOD_YR: f32 = 90.0;
pub const ORB_OBL_PERIOD_YR: f32 = 41.0;
pub const ORB_PREC_PERIOD_YR: f32 = 23.0;
pub const PERMAFROST_C_CAP: f32 = 20.0;
pub const CH4_PER_PPB_GT_C: f32 = 2.1;
pub const CH4_INIT_PPB: f32 = 720.0;
// M20 prognostic atmosphere dynamics & cloud microphysics (format v17)
pub const ATM_CWP_MAX_GM2: f32 = 1200.0;
pub const AEROSOL_CAP: f32 = 2.0;
// M21 land hydrology depth & sediment routing (format v18)
pub const LAKE_CAP_M: f32 = 40.0;
pub const WETLAND_DEPTH_CAP_M: f32 = 1.5;
pub const GW_TRANSMISSIVITY_M2_DAY: f32 = 400.0;
pub const SED_DENSITY_KG_M3: f32 = 1600.0;
pub const FLOOD_SED_CAP_M: f32 = 10.0;
pub const DELTA_SED_CAP_M: f32 = 30.0;
// M22 biogeochemical completeness (format v19)
pub const SOIL_P_CAP: f32 = 5.0;
pub const OCEAN_P_CAP: f32 = 3.0;
pub const OCEAN_FE_CAP: f32 = 2.0;
pub const CARB_SED_CAP: f32 = 200.0;
pub const CLATHRATE_INIT_GTC: f32 = 2500.0;
// M23 deep geodynamics & mantle evolution (format v20)
pub const MANTLE_TEMP_INIT_C: f32 = 1350.0;
pub const MANTLE_TEMP_MIN_C: f32 = 1150.0;
pub const MANTLE_TEMP_MAX_C: f32 = 1650.0;
pub const HOTSPOT_HEAD_MIN_KM: f32 = 80.0;
pub const HOTSPOT_HEAD_MAX_KM: f32 = 600.0;
pub const DYNAMIC_TOPO_CAP_M: f32 = 900.0;
// M27 civilisation layer (format v22)
pub const CIV_POP_CAP_K: f32 = 3000.0;

#[inline]
pub fn atm_surface_pressure_hpa(elev_m: f32) -> f32 {
    1013.25 * (-elev_m.max(0.0) / 8400.0).exp()
}

#[inline]
fn atm_sigma_mid() -> [f32; ATM_LAYERS] {
    std::array::from_fn(|k| {
        let pb = ATM_SIGMA_EDGE[k];
        let pt = ATM_SIGMA_EDGE[k + 1];
        (pb - pt) / (pb / pt).ln()
    })
}

#[inline]
fn atm_dsigma() -> [f32; ATM_LAYERS] {
    std::array::from_fn(|k| ATM_SIGMA_EDGE[k] - ATM_SIGMA_EDGE[k + 1])
}

#[inline]
fn atm_log_ratio() -> [f32; ATM_LAYERS] {
    std::array::from_fn(|k| (ATM_SIGMA_EDGE[k] / ATM_SIGMA_EDGE[k + 1]).ln())
}

#[inline]
fn qsat_gkg(t_c: f32, p_hpa: f32) -> f32 {
    let es = 6.112 * (17.67 * t_c / (t_c + 243.5)).exp();
    let p = p_hpa.max(es * 1.05 + 1.0);
    (622.0 * es / (p - 0.378 * es).max(1e-3)).max(0.0)
}

fn atm_hydrostatic_zmid(
    t: &[f32; ATM_LAYERS],
    q: &[f32; ATM_LAYERS],
    log_ratio: &[f32; ATM_LAYERS],
    out: &mut [f32; ATM_LAYERS],
) {
    let mut z = 0.0f64;
    for k in 0..ATM_LAYERS {
        let tv = (t[k] as f64 + 273.15).max(120.0) * (1.0 + 0.608 * q[k].max(0.0) as f64 / 1000.0);
        let dz = RD_AIR * tv / G_GRAV * log_ratio[k] as f64;
        out[k] = (z + 0.5 * dz) as f32;
        z += dz;
    }
}

#[inline]
pub fn ocean_dz(k: usize) -> f32 {
    OCEAN_MIXED_DZ + OCEAN_DZ_STEP * k as f32
}
pub fn ocean_layers_total_m() -> f32 {
    (0..OCEAN_LAYERS).map(ocean_dz).sum()
}

// D8 neighbour offsets (x east positive, y south positive), ordered NW,N,NE,W,E,SW,S,SE.
const DX: [isize; 8] = [-1, 0, 1, -1, 1, -1, 0, 1];
const DY: [isize; 8] = [-1, -1, -1, 0, 0, 1, 1, 1];

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct World {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    /// Requested simulation speed multiplier (0 = paused).
    pub speed: f32,
    pub co2_ppm: f32,

    // Slow / static fields
    pub elev: Vec<f32>,      // metres relative to sea level (ocean negative)
    pub ocean: Vec<u8>,      // 1 = ocean, 0 = land
    pub flow_dir: Vec<u8>,   // D8 direction 0..7, 8 = ocean / sink
    pub flow_order: Vec<u32>,// land cells sorted by filled elevation, high -> low

    // Dynamic fields
    pub temp: Vec<f32>,      // surface temperature, deg C
    pub wv: Vec<f32>,        // column water vapour, mm
    pub cloud: Vec<f32>,     // cloud fraction, 0..1
    pub precip: Vec<f32>,    // precipitation rate, mm/day
    pub evap: Vec<f32>,      // evaporation rate, mm/day
    pub snow: Vec<f32>,      // land snowpack, mm water equivalent
    pub soil: Vec<f32>,      // soil moisture, mm (capacity SOIL_CAP_MM)
    pub ice: Vec<f32>,       // sea-ice fraction, 0..1 (ocean cells only)
    pub veg: Vec<f32>,       // vegetation biomass, kg C / m^2 (0..8)
    pub wind_u: Vec<f32>,    // eastward wind, m/s
    pub wind_v: Vec<f32>,    // northward wind, m/s
    pub discharge: Vec<f32>, // river discharge, m^3/s
    pub runoff: Vec<f32>,    // local runoff rate, mm/day
    pub last_outflow_m3s: f32,

    // Chronicle and derived state
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,

    // Plate tectonics (appended in format version 2)
    pub plate_count: u8,
    /// Initial/current plate seed centres, 3 floats per plate (unit vectors).
    pub plate_center: Vec<f32>,
    /// Euler rotation vectors, 3 floats per plate, radians per sim year.
    pub plate_omega: Vec<f32>,
    /// Plate id per cell.
    pub plate: Vec<u8>,
    /// 0 = interior, 1 = convergent, 2 = divergent, 3 = transform.
    pub plate_boundary: Vec<u8>,
    /// Crust thickness, km (oceanic ~6-8, continental ~28-60).
    pub crust_thick: Vec<f32>,
    /// Crust age in sim years (oceanic crust resets at ridges).
    pub crust_age: Vec<f32>,
    /// Volcanic activity intensity, 0..1 (arcs, ridges; decays between steps).
    pub volcanism: Vec<f32>,

    // 3-D ocean (format version 3); appended after the plate fields.
    /// Number of vertical ocean levels (= OCEAN_LAYERS when initialised).
    pub ocean_layers: u8,
    /// Subsurface temperature, column-major: index i*(L-1) + (k-1), k = 1..L-1.
    /// Surface temperature lives in `temp`.
    pub ocean_t: Vec<f32>,
    /// Salinity (PSU), column-major: index i*L + k, k = 0..L-1 (k=0 = surface).
    pub ocean_s: Vec<f32>,

    // Cryosphere, sea level and carbon cycle (format version 4).
    /// Land ice-sheet thickness in metres (zero on ocean and ice-free land).
    pub ice_thick: Vec<f32>,
    /// Eustatic sea-level anomaly vs. world creation, metres (+ = higher).
    pub sea_level_m: f32,
    /// Ocean mixed-layer / surface carbon inventory, GtC.
    pub ocean_c_surface_gt: f32,
    /// Deep-ocean carbon inventory, GtC.
    pub ocean_c_deep_gt: f32,
    /// Ring buffer of atmospheric CO2 (ppm) for TUI sparklines.
    pub co2_history: Vec<f32>,
    /// Ring buffer of eustatic sea level (m) for TUI sparklines.
    pub sea_level_history: Vec<f32>,

    // 3-D atmosphere (format version 5), cell-major i*ATM_LAYERS + k (k=0 bottom).
    /// Number of vertical atmospheric levels (= ATM_LAYERS when initialised).
    pub atm_layers: u8,
    /// Temperature, deg C, cell-major: index i*L + k.
    pub atm_t: Vec<f32>,
    /// Specific humidity, g/kg.
    pub atm_q: Vec<f32>,
    /// Cloud fraction per level, 0..1.
    pub atm_cloud: Vec<f32>,
    /// Eastward wind per level, m/s.
    pub atm_u: Vec<f32>,
    /// Northward wind per level, m/s.
    pub atm_v: Vec<f32>,

    // Marine biosphere, soil carbon and fire (format version 6).
    /// Surface-ocean dissolved nutrient concentration (mmol N/m^3), 0 on land.
    pub ocean_nutr: Vec<f32>,
    /// Deep-ocean nutrient reservoir (mmol N/m^3 equivalent).
    pub ocean_nutr_deep: f32,
    /// Phytoplankton biomass, g C/m^2 (0 on land).
    pub plankton: Vec<f32>,
    /// Fish/nekton biomass, g C/m^2 (0 on land).
    pub fish: Vec<f32>,
    /// Last daily marine carbon export to depth, Gt C/yr (diagnostic).
    pub marine_export_gtc_yr: f32,
    /// Labile/litter soil carbon, kg C/m^2 (0 on ocean).
    pub soil_c_fast: Vec<f32>,
    /// Recalcitrant soil carbon / humus, kg C/m^2 (0 on ocean).
    pub soil_c_slow: Vec<f32>,
    /// Active fire intensity 0..1 (0 on ocean).
    pub fire: Vec<f32>,

    // Plate geodynamics, hotspots and supercontinent cycle (format version 7).
    /// Number of mantle hotspots (= HOTSPOT_COUNT when initialised).
    pub hotspot_count: u8,
    /// Mantle-fixed hotspot centres, 3 floats per hotspot (unit vectors).
    pub hotspot_center: Vec<f32>,
    /// Plume strength per hotspot, 0..1.
    pub hotspot_strength: Vec<f32>,
    /// Continental concentration index: sum of squared land shares per plate (0..1).
    pub supercontinent_index: f32,
    /// 0 = dispersed, 1 = assembling, 2 = assembled, 3 = breaking up.
    pub supercontinent_state: u8,
    /// Per-plate normalised slab-pull drive (mean boundary torque magnitude).
    pub plate_slab: Vec<f32>,
    /// Per-plate normalised ridge-push drive.
    pub plate_ridge: Vec<f32>,

    // 3-D ocean biogeochemistry (format version 8).
    /// Dissolved nutrient (mmol N/m^3), cell-major i*OCEAN_LAYERS + k.
    pub ocean_nutr_col: Vec<f32>,
    /// Dissolved oxygen (mg O2/L), cell-major i*OCEAN_LAYERS + k.
    pub ocean_o2_col: Vec<f32>,
    /// Surface dissolved oxygen mirror (mg/L; 0 on land).
    pub ocean_o2: Vec<f32>,
    /// Surface ocean pH mirror (0 on land).
    pub ocean_ph: Vec<f32>,
    /// Daily sinking export nutrient flux (mmol N/m^2/day; 0 on land).
    pub ocean_export_n: Vec<f32>,

    // Cryosphere dynamics (format v12)
    /// Sea-ice thickness (m; 0 on land/open water).
    pub sea_ice_thick: Vec<f32>,
    /// Glacial isostatic adjustment elevation offset (m) relative to unloaded crust.
    pub gia: Vec<f32>,
    /// Steric (thermo/halosteric) sea-level anomaly (m).
    pub steric_sea_level_m: f32,
    /// Reference mean ocean T/S for steric sea level.
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,

    // Carbonate-silicate cycle & ocean acidification (format v12)
    /// Surface dissolved inorganic carbon (umol/kg).
    pub ocean_dic: Vec<f32>,
    /// Surface total alkalinity (umol/kg).
    pub ocean_alk: Vec<f32>,
    /// Surface aragonite saturation state (Omega).
    pub ocean_omega: Vec<f32>,
    /// Carbonate sediment reservoir (Gt C).
    pub carbonate_sediment_gt: f32,
    /// Crust/rock carbon reservoir (Gt C) for weathering bookkeeping.
    pub crust_carbon_gt: f32,
    /// Last daily carbonate burial flux (Gt C/yr, diagnostic).
    pub carbonate_burial_gtc_yr: f32,

    // Terrestrial fauna & biodiversity (format v12)
    /// Herbivore biomass (kg C/m^2; 0 on ocean).
    pub herbivore: Vec<f32>,
    /// Predator biomass (kg C/m^2; 0 on ocean).
    pub predator: Vec<f32>,
    /// Biodiversity index 0..1 (land and ocean).
    pub biodiversity: Vec<f32>,

    // M16/M17 extensions (format v14)
    /// Deep/barotropic ocean current diagnostics (m/s, 0 on land).
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    /// Land groundwater store (mm water equivalent), 0 on ocean.
    pub groundwater: Vec<f32>,
    /// Wetland/saturation fraction 0..1 on land.
    pub wetland: Vec<f32>,
    /// Soil nutrient (N) pool in kg N/m^2 limiting vegetation, 0 on ocean.
    pub soil_n: Vec<f32>,

    // M18 ecosystem evolution (format v15)
    /// Land plant functional type biomass fractions, cell-major i*N_PFT + p.
    pub pft: Vec<f32>,
    /// Evolved drought/heat tolerance trait 0..1 (land).
    pub plant_heat: Vec<f32>,
    /// Evolved cold tolerance trait 0..1 (land).
    pub plant_cold: Vec<f32>,
    /// Marine plankton guild fractions, cell-major i*N_GUILD + g.
    pub plankton_guild: Vec<f32>,

    // M19 orbital forcing / permafrost / methane (format v16)
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    /// Permafrost fraction 0..1 on land.
    pub permafrost: Vec<f32>,
    /// Permafrost organic carbon (kg C/m^2) on land.
    pub permafrost_c: Vec<f32>,

    // M20 prognostic 3-D atmosphere dynamics & cloud microphysics (format v17)
    /// Prognostic vertical pressure velocity (Pa/s, positive subsidence), n*ATM_LAYERS.
    pub atm_omega: Vec<f32>,
    /// Cloud liquid water mixing ratio (g/kg), n*ATM_LAYERS.
    pub atm_clw: Vec<f32>,
    /// Cloud ice water mixing ratio (g/kg), n*ATM_LAYERS.
    pub atm_ciw: Vec<f32>,
    /// Surface pressure anomaly field (hPa).
    pub atm_ps_anom: Vec<f32>,
    /// Column aerosol/dust optical-depth proxy, 0..AEROSOL_CAP.
    pub aerosol: Vec<f32>,

    // M21 land hydrology depth & sediment routing (format v18)
    /// Explicit lake/reservoir depth on land (m).
    pub lake_depth: Vec<f32>,
    /// Shallow wetland water depth on land (m).
    pub wetland_depth: Vec<f32>,
    /// Seasonal soil frost fraction, 0..1 on land.
    pub soil_frost: Vec<f32>,
    /// Lateral groundwater flux diagnostics (m^3/s, positive east/north).
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    /// River suspended-sediment concentration (kg/m^3) on land.
    pub sed_conc: Vec<f32>,
    /// Floodplain / alluvial sediment deposit thickness on land (m).
    pub flood_sed: Vec<f32>,
    /// Delta sediment deposit thickness on ocean coastal cells (m).
    pub delta_sed: Vec<f32>,
    /// M21 hydrology / sediment diagnostics.
    pub hyd: HydroMetrics,

    // M22 biogeochemical completeness (format v19)
    /// Soil phosphorus pool (kg P/m^2) on land.
    pub soil_p: Vec<f32>,
    /// Surface ocean phosphate (mmol P/m^3), 0..OCEAN_P_CAP.
    pub ocean_p: Vec<f32>,
    /// Surface bioavailable iron proxy (0..OCEAN_FE_CAP).
    pub ocean_fe: Vec<f32>,
    /// 3-D DIC column (umol/kg), n*OCEAN_LAYERS.
    pub ocean_dic_col: Vec<f32>,
    /// 3-D alkalinity column (umol/kg), n*OCEAN_LAYERS.
    pub ocean_alk_col: Vec<f32>,
    /// Carbonate sediment carbon inventory/column (kg C/m^2), 0..CARB_SED_CAP.
    pub ocean_carb_sed: Vec<f32>,
    /// Global methane clathrate reservoir (Gt C).
    pub clathrate_gtc: f32,
    /// Diagnostic clathrate release flux (Gt C/yr).
    pub clathrate_release_gtc_yr: f32,

    // M23 deep geodynamics & mantle evolution (format v20)
    /// Global mantle potential temperature (deg C).
    pub mantle_temp_c: f32,
    /// Per-hotspot plume flux multiplier.
    pub hotspot_flux: Vec<f32>,
    /// Per-hotspot plume-head radius (km).
    pub hotspot_head_km: Vec<f32>,
    /// Per-hotspot mantle drift (lon/lat deg per Myr), 2*HOTSPOT_COUNT.
    pub hotspot_drift_deg_myr: Vec<f32>,
    /// Dynamic topography contribution (m) and grid diagnostic.
    pub dynamic_topo: Vec<f32>,
    /// Metamorphic CO2 degassing flux (Gt C/yr).
    pub metamorphic_degassing_gtc_yr: f32,

    // M24 animal behaviour, migration & evolution (format v21)
    /// Juvenile herbivore/predator biomass pools on land.
    pub herb_juv: Vec<f32>,
    pub pred_juv: Vec<f32>,
    /// Heritable animal thermal/foraging tolerance traits 0..1 on land.
    pub herb_trait: Vec<f32>,
    pub pred_trait: Vec<f32>,
    /// Daily animal migration flux diagnostics (g C / m^2 / day).
    pub herb_flux_x: Vec<f32>,
    pub herb_flux_y: Vec<f32>,
    pub pred_flux_x: Vec<f32>,
    pub pred_flux_y: Vec<f32>,
    /// Marine apex fish and juvenile forage-fish pools.
    pub fish_top: Vec<f32>,
    pub fish_juv: Vec<f32>,
    pub fish_flux_x: Vec<f32>,
    pub fish_flux_y: Vec<f32>,
    /// Derived fauna species richness index (0..100).
    pub species_richness: f32,

    // M27 civilisation layer (format v22)
    /// Settlement population in thousands of people per cell.
    pub population: Vec<f32>,
    /// Civilisation development/technology index 0..1 on settled cells.
    pub civ_dev: Vec<f32>,
    /// Agricultural land fraction 0..1 per land cell.
    pub agriculture: Vec<f32>,
    /// Trade/connectivity access index 0..1 per settled cell.
    pub civ_trade: Vec<f32>,
    /// Per-cell CO2 emissions diagnostic (Gt C/yr).
    pub civ_emissions: Vec<f32>,
    /// Global civilisation summary diagnostics.
    pub civ_pop_millions: f32,
    pub civ_emissions_gtc_yr: f32,
    pub civ_methane_gtc_yr: f32,
    pub civ_trade_index: f32,
    pub civ_dev_mean: f32,
    pub civ_agri_fraction: f32,
    pub civ_stage: u8,

    // M28-M39 expansions (format v23)
    pub civ_stability: Vec<f32>,
    pub civ_infra: Vec<f32>,
    pub urban: Vec<f32>,
    pub civ_energy_tw: f32,
    pub storm_activity: Vec<f32>,
    pub ice_shelf: Vec<f32>,
    pub iceberg: Vec<f32>,
    pub volcanic_aerosol: Vec<f32>,
    pub ozone_col: Vec<f32>,
    pub flood_depth: Vec<f32>,
    pub ocean_p_col: Vec<f32>,
    pub ocean_fe_col: Vec<f32>,
    pub ocean_clathrate: Vec<f32>,
    pub n2o_ppb: f32,
    pub seafloor_weathering_gtc_yr: f32,
    pub land_species: Vec<f32>,
    pub ocean_species: Vec<f32>,
    pub land_species_total: f32,
    pub ocean_species_total: f32,
    pub fishery_harvest_gtc_yr: f32,
    pub soil_microbe: Vec<f32>,
    pub wetland_methane_gtc_yr: f32,
    pub mantle_u: Vec<f32>,
    pub mantle_v: Vec<f32>,
    pub moon_phase: f32,
    pub solar_lum_factor: f32,
    pub magnetic_dipole: f32,
    pub impact_winter: f32,
    pub catastrophe_count: u32,
    pub catastrophe_cooldown: u32,
    pub geo_solar: f32,
    pub geo_fertilize: f32,
    pub geo_drawdown: f32,
    // M42-M52 batch (format v24)
    pub civ_wealth: Vec<f32>,
    pub civ_pollution: Vec<f32>,
    pub civ_unrest: Vec<f32>,
    pub civ_tax: f32,
    pub civ_green: f32,
    pub civ_fisheries: f32,
    pub precip_conv: Vec<f32>,
    pub precip_large: Vec<f32>,
    pub ice_basal_melt: Vec<f32>,
    pub snow_albedo: Vec<f32>,
    pub flood_extent: Vec<f32>,
    pub soil_salinity: Vec<f32>,
    pub land_species_age: Vec<f32>,
    pub ocean_species_age: Vec<f32>,
    pub litho_strength: Vec<f32>,
    pub scenario: String,
    pub toxicity: Vec<f32>,

    #[serde(skip)]
    pub pending_events: Vec<Event>,
}

/// Serialized layout of world checkpoints before plate tectonics (format v1).
/// Keeping this mirror lets us migrate existing persistent worlds in place.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV1 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
}

#[derive(Clone, Copy, Debug)]
struct HeapItem {
    z: f32,
    idx: usize,
}
impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.z.to_bits() == other.z.to_bits() && self.idx == other.idx
    }
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reversed: BinaryHeap becomes a min-heap on z.
        other.z.total_cmp(&self.z).then_with(|| other.idx.cmp(&self.idx))
    }
}

#[inline]
pub fn row_lat_rad(y: usize, ny: usize) -> f64 {
    (90.0 - (y as f64 + 0.5) * 180.0 / ny as f64).to_radians()
}
#[inline]
pub fn col_lon_rad(x: usize, nx: usize) -> f64 {
    (-180.0 + (x as f64 + 0.5) * 360.0 / nx as f64).to_radians()
}
pub fn row_coslat(ny: usize) -> Vec<f32> {
    (0..ny).map(|y| row_lat_rad(y, ny).cos() as f32).collect()
}
pub fn row_sinlat(ny: usize) -> Vec<f32> {
    (0..ny).map(|y| row_lat_rad(y, ny).sin() as f32).collect()
}
pub fn row_dsin(ny: usize) -> Vec<f64> {
    // sin(lat_north_edge) - sin(lat_south_edge) for each row; positive.
    (0..ny)
        .map(|y| {
            let ln = (90.0 - y as f64 * 180.0 / ny as f64).to_radians();
            let ls = (90.0 - (y as f64 + 1.0) * 180.0 / ny as f64).to_radians();
            ln.sin() - ls.sin()
        })
        .collect()
}
#[inline]
pub fn row_area_m2(y: usize, nx: usize, _ny: usize, dsin: &[f64]) -> f64 {
    let dlon = 2.0 * PI / nx as f64;
    R_EARTH_M * R_EARTH_M * dlon * dsin[y]
}

// ---------------------------------------------------------------------------
// Deterministic helpers and small vector math for plate tectonics
// ---------------------------------------------------------------------------
#[inline]
fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}
#[inline]
fn rand01(seed: u64) -> f32 {
    ((mix64(seed) >> 40) as f32) / ((1u32 << 24) as f32)
}
fn rand_unit_vec(seed: u64) -> [f32; 3] {
    let z = 2.0 * rand01(seed) - 1.0;
    let phi = 2.0 * PI as f32 * rand01(seed ^ 0xA5A5_5A5A_1234_5678);
    let r = (1.0 - z * z).max(0.0).sqrt();
    [r * phi.cos(), z, r * phi.sin()]
}
#[inline]
fn dot3(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross3(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
fn norm3(a: [f32; 3]) -> [f32; 3] {
    let l = dot3(a, a).sqrt();
    if l > 1e-20 { [a[0] / l, a[1] / l, a[2] / l] } else { a }
}
/// Rodrigues rotation of vector v about unit axis k by angle (radians).
fn rotate_about(v: [f32; 3], k: [f32; 3], angle: f32) -> [f32; 3] {
    let c = angle.cos();
    let s = angle.sin();
    let kv = cross3(k, v);
    let kd = dot3(k, v);
    [
        v[0] * c + kv[0] * s + k[0] * kd * (1.0 - c),
        v[1] * c + kv[1] * s + k[1] * kd * (1.0 - c),
        v[2] * c + kv[2] * s + k[2] * kd * (1.0 - c),
    ]
}
#[inline]
fn cell_unit(x: usize, y: usize, nx: usize, ny: usize) -> [f32; 3] {
    let lat = row_lat_rad(y, ny) as f32;
    let lon = col_lon_rad(x, nx) as f32;
    let (sl, cl) = lat.sin_cos();
    let (so, co) = lon.sin_cos();
    [cl * co, sl, cl * so]
}
#[allow(dead_code)]
#[inline]
fn unit_to_lat_lon(v: [f32; 3]) -> (f32, f32) {
    let lat = v[1].clamp(-1.0, 1.0).asin().to_degrees();
    let lon = v[2].atan2(v[0]).to_degrees();
    (lat, lon)
}
/// Bilinear sample of a row-major (lat north->south, lon west->east) grid at
/// an arbitrary latitude/longitude in degrees, wrapping longitude.
#[allow(dead_code)]
fn sample_grid(field: &[f32], nx: usize, ny: usize, lat_deg: f32, lon_deg: f32) -> f32 {
    let xf = ((lon_deg + 180.0) / 360.0 * nx as f32 - 0.5).rem_euclid(nx as f32);
    let yf = ((90.0 - lat_deg) / 180.0 * ny as f32 - 0.5).clamp(0.0, (ny - 1) as f32);
    let x0 = xf.floor() as usize % nx;
    let x1 = (x0 + 1) % nx;
    let y0 = (yf.floor() as usize).min(ny - 1);
    let y1 = (y0 + 1).min(ny - 1);
    let fx = xf - xf.floor();
    let fy = yf - yf.floor();
    let a = field[y0 * nx + x0] + (field[y0 * nx + x1] - field[y0 * nx + x0]) * fx;
    let b = field[y1 * nx + x0] + (field[y1 * nx + x1] - field[y1 * nx + x0]) * fx;
    a + (b - a) * fy
}
/// Catmull-Rom bicubic sample (periodic longitude, clamped latitude). Much less
/// diffusive than bilinear sampling, which matters when repeatedly advecting
/// continents with plate motion.
fn sample_grid_cubic(field: &[f32], nx: usize, ny: usize, lat_deg: f32, lon_deg: f32) -> f32 {
    let gx = (lon_deg + 180.0) / 360.0 * nx as f32 - 0.5;
    let gy = ((90.0 - lat_deg) / 180.0 * ny as f32 - 0.5).clamp(0.0, (ny - 1) as f32);
    let ix = gx.floor() as isize;
    let iy = gy.floor() as isize;
    let fx = gx - ix as f32;
    let fy = gy - iy as f32;
    let wx = [
        -0.5 * fx * fx * fx + fx * fx - 0.5 * fx,
        1.5 * fx * fx * fx - 2.5 * fx * fx + 1.0,
        -1.5 * fx * fx * fx + 2.0 * fx * fx + 0.5 * fx,
        0.5 * fx * fx * fx - 0.5 * fx * fx,
    ];
    let wy = [
        -0.5 * fy * fy * fy + fy * fy - 0.5 * fy,
        1.5 * fy * fy * fy - 2.5 * fy * fy + 1.0,
        -1.5 * fy * fy * fy + 2.0 * fy * fy + 0.5 * fy,
        0.5 * fy * fy * fy - 0.5 * fy * fy,
    ];
    let mut sum = 0.0f32;
    for (b, &wyb) in wy.iter().enumerate() {
        let yy = (iy + b as isize - 1).clamp(0, ny as isize - 1) as usize;
        let row = yy * nx;
        let mut row_sum = 0.0f32;
        for (a, &wxa) in wx.iter().enumerate() {
            let xx = (ix + a as isize - 1).rem_euclid(nx as isize) as usize;
            row_sum += wxa * field[row + xx];
        }
        sum += wyb * row_sum;
    }
    sum
}

#[inline]
fn hash_cell(seed: u64, i: usize, salt: u64) -> f32 {
    rand01(seed ^ (i as u64).wrapping_mul(0x9E3779B97F4A7C15) ^ salt)
}

#[inline]
pub fn oxygen_saturation(t_c: f32) -> f32 {
    // Surface O2 saturation (mg/L), roughly 14.6 at 0 C to ~8 at 30 C.
    (14.6 - 0.40 * t_c + 0.006 * t_c * t_c).clamp(3.0, 15.0)
}

#[inline]
pub fn ocean_ph_value(co2_ppm: f32, temp_c: f32, nutr_surface: f32) -> f32 {
    let base = 8.18 - 0.85 * (co2_ppm / 400.0).max(0.1).log10();
    let thermal = -0.003 * (temp_c - 15.0);
    let bio = -0.035 * ((nutr_surface - 0.5) / 2.5).clamp(0.0, 1.0);
    (base + thermal + bio).clamp(7.3, 8.5)
}

/// Simplified seawater carbonate system: returns (pH, aragonite saturation
/// Omega, CO3 umol/kg, pCO2 uatm) from DIC and total alkalinity (umol/kg),
/// temperature (C) and salinity (PSU). Uses Lueker-style K1/K2, borate and
/// water alkalinity, K0 (Weiss) and an aragonite Ksp approximation.
pub fn carbonate_surface(dic_umol: f32, alk_umol: f32, temp_c: f32, sal: f32) -> (f32, f32, f32, f32) {
    let s = sal.clamp(5.0, 42.0) as f64;
    let tk = (temp_c as f64 + 273.15).max(250.0);
    let ln_tk = tk.ln();
    let p_k1 = 3633.86 / tk - 61.2172 + 9.67770 * ln_tk - 0.011555 * s + 0.0001152 * s * s;
    let p_k2 = 471.78 / tk + 25.9290 - 3.16967 * ln_tk - 0.01781 * s + 0.0001122 * s * s;
    let k1 = 10f64.powf(-p_k1);
    let k2 = 10f64.powf(-p_k2);
    let tb = 0.000416 * s / 35.0;
    let pkb = 8.60 - 0.002 * (temp_c as f64 - 25.0);
    let kb = 10f64.powf(-pkb);
    let pkw = 14.0 - 0.015 * (temp_c as f64 - 25.0);
    let kw = 10f64.powf(-pkw);
    let dic = (dic_umol as f64 / 1.0e6).clamp(0.0005, 0.005);
    let alk_t = (alk_umol as f64 / 1.0e6).clamp(0.0005, 0.005);
    let mut ph_lo = 4.5f64;
    let mut ph_hi = 9.5f64;
    for _ in 0..14 {
        let ph = 0.5 * (ph_lo + ph_hi);
        let h = 10f64.powf(-ph);
        let denom = h * h + k1 * h + k1 * k2;
        let hco3 = dic * k1 * h / denom;
        let co3 = dic * k1 * k2 / denom;
        let boh4 = tb * kb / (kb + h);
        let oh = kw / h;
        let alk_c = hco3 + 2.0 * co3 + boh4 + oh - h;
        if alk_c < alk_t {
            ph_lo = ph;
        } else {
            ph_hi = ph;
        }
    }
    let ph = 0.5 * (ph_lo + ph_hi);
    let h = 10f64.powf(-ph);
    let denom = h * h + k1 * h + k1 * k2;
    let co3 = dic * k1 * k2 / denom;
    let co2 = dic * h * h / denom;
    let tk100 = tk / 100.0;
    let lnk0 = -60.2409 + 93.4517 * (100.0 / tk) + 23.3585 * tk100.ln()
        + s * (0.023517 - 0.023656 * tk100 + 0.0047036 * tk100 * tk100);
    let k0 = lnk0.exp(); // mol/kg/atm
    let pco2 = (co2 / k0.max(1e-6) * 1.0e6) as f32;
    let pksp = 6.19f64 - 0.003 * (temp_c as f64 - 25.0) + 0.0001 * (sal as f64 - 35.0);
    let ca = 0.01028f64;
    let omega = (co3 * ca / 10f64.powf(-pksp)) as f32;
    (ph as f32, omega, (co3 * 1.0e6) as f32, pco2)
}

#[inline]
pub fn wsat_mm(t_c: f32) -> f32 {
    let es = 6.112 * (17.67 * t_c / (t_c + 243.5)).exp();
    (1.2 * es).max(0.02)
}

#[inline]
fn olr_wm2(t_c: f32, co2_ppm: f32) -> f32 {
    let tk = (t_c as f64 + 273.15).max(160.0);
    let g: f64 = (0.40 + 0.008 * (t_c as f64 - 15.0) + 0.05 * (co2_ppm as f64 / 400.0).ln()).clamp(0.30, 0.60);
    ((1.0 - g) * STEFAN * tk.powi(4)) as f32
}

#[inline]
pub fn solar_declination(doy: f64) -> f64 {
    let obl = OBLIQUITY_DEG.to_radians();
    let lambda = 2.0 * PI * (doy - 79.0) / 365.25;
    (obl.sin() * lambda.sin()).asin()
}

#[inline]
pub fn solar_declination_with(doy: f64, obliquity_deg: f32) -> f64 {
    let obl = (obliquity_deg as f64).clamp(15.0, 35.0).to_radians();
    let lambda = 2.0 * PI * (doy - 79.0) / 365.25;
    (obl.sin() * lambda.sin()).clamp(-1.0, 1.0).asin()
}

#[inline]
fn wrap_lon_deg(mut lon: f32) -> f32 {
    while lon > 180.0 {
        lon -= 360.0;
    }
    while lon < -180.0 {
        lon += 360.0;
    }
    lon
}

/// Returns (year, fractional day-of-year 0..365.25, hour 0..24, season name).
pub fn calendar(tick: u64) -> (u32, f64, f32, &'static str) {
    let day_float = tick as f64 * 0.25;
    let year = (day_float / 365.25).floor() as u32;
    let doy = day_float - year as f64 * 365.25;
    let hour = ((tick % TICKS_PER_DAY) as f32) * 6.0;
    let season = if doy >= 79.0 && doy < 172.0 {
        "N. spring"
    } else if doy >= 172.0 && doy < 265.0 {
        "N. summer"
    } else if doy >= 265.0 && doy < 355.0 {
        "N. autumn"
    } else {
        "N. winter"
    };
    (year, doy, hour, season)
}

pub fn date_label(tick: u64) -> String {
    let (year, doy, hour, _) = calendar(tick);
    format!("Y{:04} D{:03} {:02}:00", year, doy.floor() as u32 + 1, hour as u32)
}

fn classify_biome(ocean_frac: f32, temp: f32, soil_frac: f32, veg: f32, ice: f32, elev_m: f32) -> u8 {
    if ocean_frac > 0.5 {
        return if ice > 0.5 { B_SEAICE } else { B_OCEAN };
    }
    if elev_m > 3000.0 {
        return B_ALPINE;
    }
    if temp < -10.0 {
        B_ICE
    } else if temp < -1.5 {
        B_TUNDRA
    } else if temp < 4.0 {
        if soil_frac > 0.35 {
            B_BOREAL
        } else {
            B_TUNDRA
        }
    } else if temp < 12.0 {
        if soil_frac > 0.50 && veg > 2.0 {
            B_BOREAL
        } else if soil_frac > 0.25 {
            B_GRASSLAND
        } else {
            B_TUNDRA
        }
    } else if temp < 22.0 {
        if soil_frac < 0.24 || veg < 1.2 {
            B_DESERT
        } else if soil_frac > 0.50 && veg > 3.0 {
            B_TEMPERATE
        } else {
            B_GRASSLAND
        }
    } else if soil_frac < 0.22 || veg < 1.0 {
        B_DESERT
    } else if veg > 5.0 && soil_frac > 0.50 {
        B_TROPICAL
    } else {
        B_SAVANNA
    }
}

// ---------------------------------------------------------------------------
// Implicit diffusion helpers (1-D Thomas / cyclic tridiagonal)
// ---------------------------------------------------------------------------
fn thomas(diag: &[f64], lower: &[f64], upper: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = diag.len();
    let mut c = vec![0.0f64; n];
    let mut d = vec![0.0f64; n];
    c[0] = upper[0] / diag[0];
    d[0] = rhs[0] / diag[0];
    for i in 1..n {
        let m = diag[i] - lower[i] * c[i - 1];
        c[i] = if i + 1 < n { upper[i] / m } else { 0.0 };
        d[i] = (rhs[i] - lower[i] * d[i - 1]) / m;
    }
    let mut x = vec![0.0f64; n];
    x[n - 1] = d[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = d[i] - c[i] * x[i + 1];
    }
    x
}

fn solve_cyclic(diag: &[f64], lower: &[f64], upper: &[f64], alpha: f64, beta: f64, rhs: &[f64]) -> Vec<f64> {
    let n = diag.len();
    let gamma = -diag[0]; // nonzero (diag >= 1)
    let mut b = diag.to_vec();
    b[0] -= gamma;
    b[n - 1] -= alpha * beta / gamma;
    let y = thomas(&b, lower, upper, rhs);
    let mut u = vec![0.0f64; n];
    u[0] = gamma;
    u[n - 1] = alpha;
    let z = thomas(&b, lower, upper, &u);
    let vfac = beta / gamma;
    let denom = 1.0 + z[0] + vfac * z[n - 1];
    let numer = y[0] + vfac * y[n - 1];
    let f = if denom.abs() < 1e-18 { 0.0 } else { numer / denom };
    (0..n).map(|i| y[i] - f * z[i]).collect()
}

fn diffuse_x(t: &[f32], c: &[f32], nx: usize, ny: usize, coslat: &[f32], dt_s: f64) -> Vec<f32> {
    let dlon = 2.0 * PI / nx as f64;
    let rows: Vec<Vec<f32>> = (0..ny)
        .into_par_iter()
        .map(|y| {
            let ce = (coslat[y] as f64).max(0.30);
            let dx = dlon * ce;
            let fac = DIFF_D * dt_s / (dx * dx);
            let mut diag = vec![0.0f64; nx];
            let mut lower = vec![0.0f64; nx];
            let mut upper = vec![0.0f64; nx];
            let mut rhs = vec![0.0f64; nx];
            let mut a_first = 0.0;
            let mut a_last = 0.0;
            for x in 0..nx {
                let i = y * nx + x;
                let a = fac / (c[i].max(1.0e6) as f64);
                if x == 0 {
                    a_first = a;
                }
                if x == nx - 1 {
                    a_last = a;
                }
                diag[x] = 1.0 + 2.0 * a;
                lower[x] = if x > 0 { -a } else { 0.0 };
                upper[x] = if x + 1 < nx { -a } else { 0.0 };
                rhs[x] = t[i] as f64;
            }
            let sol = solve_cyclic(&diag, &lower, &upper, -a_first, -a_last, &rhs);
            sol.into_iter().map(|v| v as f32).collect()
        })
        .collect();
    let mut out = vec![0.0f32; nx * ny];
    for (y, row) in rows.into_iter().enumerate() {
        out[y * nx..(y + 1) * nx].copy_from_slice(&row);
    }
    out
}

fn diffuse_y(t: &[f32], c: &[f32], nx: usize, ny: usize, coslat: &[f32], dt_s: f64) -> Vec<f32> {
    let dlat = PI / ny as f64;
    let fac = DIFF_D * dt_s / (dlat * dlat);
    let cols: Vec<Vec<f32>> = (0..nx)
        .into_par_iter()
        .map(|x| {
            let mut diag = vec![0.0f64; ny];
            let mut lower = vec![0.0f64; ny];
            let mut upper = vec![0.0f64; ny];
            let mut rhs = vec![0.0f64; ny];
            for y in 0..ny {
                let i = y * nx + x;
                let cs = (coslat[y] as f64).max(0.02);
                let ci = (c[i].max(1.0e6)) as f64;
                let a_n = if y > 0 {
                    let cface = 0.5 * (coslat[y - 1] as f64 + coslat[y] as f64);
                    fac / ci * cface / cs
                } else {
                    0.0
                };
                let a_s = if y + 1 < ny {
                    let cface = 0.5 * (coslat[y] as f64 + coslat[y + 1] as f64);
                    fac / ci * cface / cs
                } else {
                    0.0
                };
                diag[y] = 1.0 + a_n + a_s;
                lower[y] = if y > 0 { -a_s } else { 0.0 };
                upper[y] = if y + 1 < ny { -a_n } else { 0.0 };
                rhs[y] = t[i] as f64;
            }
            thomas(&diag, &lower, &upper, &rhs).into_iter().map(|v| v as f32).collect()
        })
        .collect();
    let mut out = vec![0.0f32; nx * ny];
    for (x, col) in cols.into_iter().enumerate() {
        for y in 0..ny {
            out[y * nx + x] = col[y];
        }
    }
    out
}

/// Serialized layout of world checkpoints before the 3-D ocean (format v2).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV2 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
}

/// Serialized layout of world checkpoints before ice sheets/sea level/carbon (v3).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV3 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
}

/// Serialized layout of world checkpoints before the 3-D atmosphere (v4).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV4 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
}

/// Serialized layout of world checkpoints before marine biosphere/soil carbon/fire (v5).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV5 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
}

/// Serialized layout of world checkpoints before plate geodynamics/hotspots (v6).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV6 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
}

/// Serialized layout of world checkpoints before 3-D ocean biogeochemistry (v7).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV7 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
}

/// Serialized layout of world checkpoints before hydrology/cryosphere/carbonate/fauna (v8).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV8 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
}

/// Serialized layout of world checkpoints before 3-D ocean circulation & land hydrology/nutrients (v12).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV12 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
}

/// Serialized layout of world checkpoints before ecosystem evolution (v14).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV14 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
}

/// Serialized layout of world checkpoints before orbital forcing/permafrost (v15).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV15 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
}

/// Serialized layout of world checkpoints before prognostic atmosphere/cloud microphysics (v16).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV16 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
}

/// Serialized layout of world checkpoints before land hydrology depth/sediment routing (v17).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV17 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
}

/// Serialized layout of world checkpoints before biogeochemical completeness (v18).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV18 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
}

/// Serialized layout of world checkpoints before deep geodynamics & mantle evolution (v19).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV19 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
    pub soil_p: Vec<f32>,
    pub ocean_p: Vec<f32>,
    pub ocean_fe: Vec<f32>,
    pub ocean_dic_col: Vec<f32>,
    pub ocean_alk_col: Vec<f32>,
    pub ocean_carb_sed: Vec<f32>,
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
}

/// Serialized layout of world checkpoints before animal behaviour/migration/evolution (v20).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV20 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
    pub soil_p: Vec<f32>,
    pub ocean_p: Vec<f32>,
    pub ocean_fe: Vec<f32>,
    pub ocean_dic_col: Vec<f32>,
    pub ocean_alk_col: Vec<f32>,
    pub ocean_carb_sed: Vec<f32>,
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
    pub mantle_temp_c: f32,
    pub hotspot_flux: Vec<f32>,
    pub hotspot_head_km: Vec<f32>,
    pub hotspot_drift_deg_myr: Vec<f32>,
    pub dynamic_topo: Vec<f32>,
    pub metamorphic_degassing_gtc_yr: f32,
}

/// Serialized layout of world checkpoints before civilisation layer (v21).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV21 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
    pub soil_p: Vec<f32>,
    pub ocean_p: Vec<f32>,
    pub ocean_fe: Vec<f32>,
    pub ocean_dic_col: Vec<f32>,
    pub ocean_alk_col: Vec<f32>,
    pub ocean_carb_sed: Vec<f32>,
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
    pub mantle_temp_c: f32,
    pub hotspot_flux: Vec<f32>,
    pub hotspot_head_km: Vec<f32>,
    pub hotspot_drift_deg_myr: Vec<f32>,
    pub dynamic_topo: Vec<f32>,
    pub metamorphic_degassing_gtc_yr: f32,
    pub herb_juv: Vec<f32>,
    pub pred_juv: Vec<f32>,
    pub herb_trait: Vec<f32>,
    pub pred_trait: Vec<f32>,
    pub herb_flux_x: Vec<f32>,
    pub herb_flux_y: Vec<f32>,
    pub pred_flux_x: Vec<f32>,
    pub pred_flux_y: Vec<f32>,
    pub fish_top: Vec<f32>,
    pub fish_juv: Vec<f32>,
    pub fish_flux_x: Vec<f32>,
    pub fish_flux_y: Vec<f32>,
    pub species_richness: f32,
}

/// Serialized layout of world checkpoints before expanded M28-M39 systems (v22).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV22 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
    pub soil_p: Vec<f32>,
    pub ocean_p: Vec<f32>,
    pub ocean_fe: Vec<f32>,
    pub ocean_dic_col: Vec<f32>,
    pub ocean_alk_col: Vec<f32>,
    pub ocean_carb_sed: Vec<f32>,
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
    pub mantle_temp_c: f32,
    pub hotspot_flux: Vec<f32>,
    pub hotspot_head_km: Vec<f32>,
    pub hotspot_drift_deg_myr: Vec<f32>,
    pub dynamic_topo: Vec<f32>,
    pub metamorphic_degassing_gtc_yr: f32,
    pub herb_juv: Vec<f32>,
    pub pred_juv: Vec<f32>,
    pub herb_trait: Vec<f32>,
    pub pred_trait: Vec<f32>,
    pub herb_flux_x: Vec<f32>,
    pub herb_flux_y: Vec<f32>,
    pub pred_flux_x: Vec<f32>,
    pub pred_flux_y: Vec<f32>,
    pub fish_top: Vec<f32>,
    pub fish_juv: Vec<f32>,
    pub fish_flux_x: Vec<f32>,
    pub fish_flux_y: Vec<f32>,
    pub species_richness: f32,
    pub population: Vec<f32>,
    pub civ_dev: Vec<f32>,
    pub agriculture: Vec<f32>,
    pub civ_trade: Vec<f32>,
    pub civ_emissions: Vec<f32>,
    pub civ_pop_millions: f32,
    pub civ_emissions_gtc_yr: f32,
    pub civ_methane_gtc_yr: f32,
    pub civ_trade_index: f32,
    pub civ_dev_mean: f32,
    pub civ_agri_fraction: f32,
    pub civ_stage: u8,
}

/// Serialized layout of world checkpoints before M42-M52 batch (v23).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct WorldV23 {
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub seed: u64,
    pub tick: u64,
    pub speed: f32,
    pub co2_ppm: f32,
    pub elev: Vec<f32>,
    pub ocean: Vec<u8>,
    pub flow_dir: Vec<u8>,
    pub flow_order: Vec<u32>,
    pub temp: Vec<f32>,
    pub wv: Vec<f32>,
    pub cloud: Vec<f32>,
    pub precip: Vec<f32>,
    pub evap: Vec<f32>,
    pub snow: Vec<f32>,
    pub soil: Vec<f32>,
    pub ice: Vec<f32>,
    pub veg: Vec<f32>,
    pub wind_u: Vec<f32>,
    pub wind_v: Vec<f32>,
    pub discharge: Vec<f32>,
    pub runoff: Vec<f32>,
    pub last_outflow_m3s: f32,
    pub history: Vec<HistorySample>,
    pub events: VecDeque<Event>,
    pub last_metrics: GlobalMetrics,
    pub plate_count: u8,
    pub plate_center: Vec<f32>,
    pub plate_omega: Vec<f32>,
    pub plate: Vec<u8>,
    pub plate_boundary: Vec<u8>,
    pub crust_thick: Vec<f32>,
    pub crust_age: Vec<f32>,
    pub volcanism: Vec<f32>,
    pub ocean_layers: u8,
    pub ocean_t: Vec<f32>,
    pub ocean_s: Vec<f32>,
    pub ice_thick: Vec<f32>,
    pub sea_level_m: f32,
    pub ocean_c_surface_gt: f32,
    pub ocean_c_deep_gt: f32,
    pub co2_history: Vec<f32>,
    pub sea_level_history: Vec<f32>,
    pub atm_layers: u8,
    pub atm_t: Vec<f32>,
    pub atm_q: Vec<f32>,
    pub atm_cloud: Vec<f32>,
    pub atm_u: Vec<f32>,
    pub atm_v: Vec<f32>,
    pub ocean_nutr: Vec<f32>,
    pub ocean_nutr_deep: f32,
    pub plankton: Vec<f32>,
    pub fish: Vec<f32>,
    pub marine_export_gtc_yr: f32,
    pub soil_c_fast: Vec<f32>,
    pub soil_c_slow: Vec<f32>,
    pub fire: Vec<f32>,
    pub hotspot_count: u8,
    pub hotspot_center: Vec<f32>,
    pub hotspot_strength: Vec<f32>,
    pub supercontinent_index: f32,
    pub supercontinent_state: u8,
    pub plate_slab: Vec<f32>,
    pub plate_ridge: Vec<f32>,
    pub ocean_nutr_col: Vec<f32>,
    pub ocean_o2_col: Vec<f32>,
    pub ocean_o2: Vec<f32>,
    pub ocean_ph: Vec<f32>,
    pub ocean_export_n: Vec<f32>,
    pub sea_ice_thick: Vec<f32>,
    pub gia: Vec<f32>,
    pub steric_sea_level_m: f32,
    pub steric_ref_t: f32,
    pub steric_ref_s: f32,
    pub ocean_dic: Vec<f32>,
    pub ocean_alk: Vec<f32>,
    pub ocean_omega: Vec<f32>,
    pub carbonate_sediment_gt: f32,
    pub crust_carbon_gt: f32,
    pub carbonate_burial_gtc_yr: f32,
    pub herbivore: Vec<f32>,
    pub predator: Vec<f32>,
    pub biodiversity: Vec<f32>,
    pub ocean_deep_u: Vec<f32>,
    pub ocean_deep_v: Vec<f32>,
    pub groundwater: Vec<f32>,
    pub wetland: Vec<f32>,
    pub soil_n: Vec<f32>,
    pub pft: Vec<f32>,
    pub plant_heat: Vec<f32>,
    pub plant_cold: Vec<f32>,
    pub plankton_guild: Vec<f32>,
    pub orb_obliquity_deg: f32,
    pub orb_eccentricity: f32,
    pub orb_precession_rad: f32,
    pub methane_ppb: f32,
    pub glacial_state: u8,
    pub permafrost: Vec<f32>,
    pub permafrost_c: Vec<f32>,
    pub atm_omega: Vec<f32>,
    pub atm_clw: Vec<f32>,
    pub atm_ciw: Vec<f32>,
    pub atm_ps_anom: Vec<f32>,
    pub aerosol: Vec<f32>,
    pub lake_depth: Vec<f32>,
    pub wetland_depth: Vec<f32>,
    pub soil_frost: Vec<f32>,
    pub gw_flux_x: Vec<f32>,
    pub gw_flux_y: Vec<f32>,
    pub sed_conc: Vec<f32>,
    pub flood_sed: Vec<f32>,
    pub delta_sed: Vec<f32>,
    pub hyd: HydroMetrics,
    pub soil_p: Vec<f32>,
    pub ocean_p: Vec<f32>,
    pub ocean_fe: Vec<f32>,
    pub ocean_dic_col: Vec<f32>,
    pub ocean_alk_col: Vec<f32>,
    pub ocean_carb_sed: Vec<f32>,
    pub clathrate_gtc: f32,
    pub clathrate_release_gtc_yr: f32,
    pub mantle_temp_c: f32,
    pub hotspot_flux: Vec<f32>,
    pub hotspot_head_km: Vec<f32>,
    pub hotspot_drift_deg_myr: Vec<f32>,
    pub dynamic_topo: Vec<f32>,
    pub metamorphic_degassing_gtc_yr: f32,
    pub herb_juv: Vec<f32>,
    pub pred_juv: Vec<f32>,
    pub herb_trait: Vec<f32>,
    pub pred_trait: Vec<f32>,
    pub herb_flux_x: Vec<f32>,
    pub herb_flux_y: Vec<f32>,
    pub pred_flux_x: Vec<f32>,
    pub pred_flux_y: Vec<f32>,
    pub fish_top: Vec<f32>,
    pub fish_juv: Vec<f32>,
    pub fish_flux_x: Vec<f32>,
    pub fish_flux_y: Vec<f32>,
    pub species_richness: f32,
    pub population: Vec<f32>,
    pub civ_dev: Vec<f32>,
    pub agriculture: Vec<f32>,
    pub civ_trade: Vec<f32>,
    pub civ_emissions: Vec<f32>,
    pub civ_pop_millions: f32,
    pub civ_emissions_gtc_yr: f32,
    pub civ_methane_gtc_yr: f32,
    pub civ_trade_index: f32,
    pub civ_dev_mean: f32,
    pub civ_agri_fraction: f32,
    pub civ_stage: u8,
    pub civ_stability: Vec<f32>,
    pub civ_infra: Vec<f32>,
    pub urban: Vec<f32>,
    pub civ_energy_tw: f32,
    pub storm_activity: Vec<f32>,
    pub ice_shelf: Vec<f32>,
    pub iceberg: Vec<f32>,
    pub volcanic_aerosol: Vec<f32>,
    pub ozone_col: Vec<f32>,
    pub flood_depth: Vec<f32>,
    pub ocean_p_col: Vec<f32>,
    pub ocean_fe_col: Vec<f32>,
    pub ocean_clathrate: Vec<f32>,
    pub n2o_ppb: f32,
    pub seafloor_weathering_gtc_yr: f32,
    pub land_species: Vec<f32>,
    pub ocean_species: Vec<f32>,
    pub land_species_total: f32,
    pub ocean_species_total: f32,
    pub fishery_harvest_gtc_yr: f32,
    pub soil_microbe: Vec<f32>,
    pub wetland_methane_gtc_yr: f32,
    pub mantle_u: Vec<f32>,
    pub mantle_v: Vec<f32>,
    pub moon_phase: f32,
    pub solar_lum_factor: f32,
    pub magnetic_dipole: f32,
    pub impact_winter: f32,
    pub catastrophe_count: u32,
    pub catastrophe_cooldown: u32,
    pub geo_solar: f32,
    pub geo_fertilize: f32,
    pub geo_drawdown: f32,
}

struct PlateKin {
    vel: Vec<[f32; 3]>,
    btype: Vec<u8>,
    conv: Vec<f32>,
    nbr_land: Vec<f32>,
    arc_side: Vec<u8>,
}

fn solve_tridiag32(diag: &[f32; OCEAN_LAYERS], lo: &[f32; OCEAN_LAYERS], up: &[f32; OCEAN_LAYERS], rhs: &[f32; OCEAN_LAYERS]) -> [f32; OCEAN_LAYERS] {
    let l = OCEAN_LAYERS;
    let mut cp = [0.0f32; OCEAN_LAYERS];
    let mut dp = [0.0f32; OCEAN_LAYERS];
    cp[0] = up[0] / diag[0];
    dp[0] = rhs[0] / diag[0];
    for i in 1..l {
        let m = diag[i] - lo[i] * cp[i - 1];
        cp[i] = if i + 1 < l { up[i] / m } else { 0.0 };
        dp[i] = (rhs[i] - lo[i] * dp[i - 1]) / m;
    }
    let mut x = [0.0f32; OCEAN_LAYERS];
    x[l - 1] = dp[l - 1];
    for i in (0..l - 1).rev() {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }
    x
}

impl World {
    /// Create a new world with terrain and a plausible initial climate.
    pub fn new(nx: usize, ny: usize, seed: u64, name: &str) -> Self {
        let nx = nx.max(36);
        let ny = ny.max(18);
        let n = nx * ny;
        let terr = terrain::generate_terrain(nx, ny, seed, 0.33);
        let sinlat = row_sinlat(ny);

        let mut temp = vec![0.0f32; n];
        let mut wv = vec![0.0f32; n];
        let mut snow = vec![0.0f32; n];
        let mut soil = vec![0.0f32; n];
        let mut ice = vec![0.0f32; n];
        let mut veg = vec![0.0f32; n];

        for y in 0..ny {
            for x in 0..nx {
                let i = y * nx + x;
                let sl = sinlat[y];
                let ocean = terr.ocean[i] == 1;
                let mut t = 29.0 - 46.0 * sl * sl + if ocean { 2.0 } else { -0.0045 * terr.elev_m[i] * 0.75 };
                t = t.clamp(-60.0, 36.0);
                temp[i] = t;
                wv[i] = 0.62 * wsat_mm(t);
                if ocean {
                    let f = ((-t - 1.0) / 8.0).clamp(0.0, 1.0);
                    ice[i] = f;
                } else {
                    snow[i] = if t < 0.0 { (-t * 3.0).clamp(0.0, 220.0) } else { 0.0 };
                    soil[i] = SOIL_CAP_MM * 0.65;
                    let ft = ((t + 8.0) / 26.0).clamp(0.0, 1.0) * ((46.0 - t) / 18.0).clamp(0.0, 1.0);
                    veg[i] = 7.5 * ft;
                }
            }
        }

        let mut w = World {
            name: name.to_string(),
            nx,
            ny,
            seed,
            tick: START_TICK,
            speed: 4.0,
            co2_ppm: 420.0,
            elev: terr.elev_m,
            ocean: terr.ocean,
            flow_dir: vec![8; n],
            flow_order: Vec::new(),
            temp,
            wv,
            cloud: vec![0.32f32; n],
            precip: vec![0.0f32; n],
            evap: vec![0.0f32; n],
            snow,
            soil,
            ice,
            veg,
            wind_u: vec![0.0f32; n],
            wind_v: vec![0.0f32; n],
            discharge: vec![0.0f32; n],
            runoff: vec![0.0f32; n],
            last_outflow_m3s: 0.0,
            history: Vec::new(),
            events: VecDeque::new(),
            last_metrics: GlobalMetrics::default(),
            plate_count: 0,
            plate_center: Vec::new(),
            plate_omega: Vec::new(),
            plate: Vec::new(),
            plate_boundary: Vec::new(),
            crust_thick: Vec::new(),
            crust_age: Vec::new(),
            volcanism: Vec::new(),
            ocean_layers: 0,
            ocean_t: Vec::new(),
            ocean_s: Vec::new(),
            ice_thick: Vec::new(),
            sea_level_m: 0.0,
            ocean_c_surface_gt: 0.0,
            ocean_c_deep_gt: 0.0,
            co2_history: Vec::new(),
            sea_level_history: Vec::new(),
            atm_layers: 0,
            atm_t: Vec::new(),
            atm_q: Vec::new(),
            atm_cloud: Vec::new(),
            atm_u: Vec::new(),
            atm_v: Vec::new(),
            ocean_nutr: Vec::new(),
            ocean_nutr_deep: 2.4,
            plankton: Vec::new(),
            fish: Vec::new(),
            marine_export_gtc_yr: 0.0,
            soil_c_fast: Vec::new(),
            soil_c_slow: Vec::new(),
            fire: Vec::new(),
            hotspot_count: 0,
            hotspot_center: Vec::new(),
            hotspot_strength: Vec::new(),
            supercontinent_index: 0.0,
            supercontinent_state: 0,
            plate_slab: Vec::new(),
            plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(),
            ocean_o2_col: Vec::new(),
            ocean_o2: Vec::new(),
            ocean_ph: Vec::new(),
            ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(),
            gia: Vec::new(),
            steric_sea_level_m: 0.0,
            steric_ref_t: 0.0,
            steric_ref_s: 0.0,
            ocean_dic: Vec::new(),
            ocean_alk: Vec::new(),
            ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0,
            crust_carbon_gt: 50_000_000.0,
            carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(),
            predator: Vec::new(),
            biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(),
            ocean_deep_v: Vec::new(),
            groundwater: Vec::new(),
            wetland: Vec::new(),
            soil_n: Vec::new(),
            pft: Vec::new(),
            plant_heat: Vec::new(),
            plant_cold: Vec::new(),
            plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44,
            orb_eccentricity: 0.025,
            orb_precession_rad: 0.0,
            methane_ppb: 720.0,
            glacial_state: 0,
            permafrost: Vec::new(),
            permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.rebuild_flow();
        w.compute_metrics();
        w.init_tectonics();
        w.init_deep_ocean();
        w.init_cryosphere_carbon();
        w.init_atmosphere();
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w.add_event(EventKind::Info, "A new world condenses out of the dark.".to_string());
        w
    }

    /// Migrate a format-v1 world (pre-plate-tectonics checkpoint) in place and
    /// initialise its plate system from the existing terrain and seed.
    pub fn from_v1(v: WorldV1) -> Self {
        let mut w = World {
            name: v.name,
            nx: v.nx,
            ny: v.ny,
            seed: v.seed,
            tick: v.tick,
            speed: v.speed,
            co2_ppm: v.co2_ppm,
            elev: v.elev,
            ocean: v.ocean,
            flow_dir: v.flow_dir,
            flow_order: v.flow_order,
            temp: v.temp,
            wv: v.wv,
            cloud: v.cloud,
            precip: v.precip,
            evap: v.evap,
            snow: v.snow,
            soil: v.soil,
            ice: v.ice,
            veg: v.veg,
            wind_u: v.wind_u,
            wind_v: v.wind_v,
            discharge: v.discharge,
            runoff: v.runoff,
            last_outflow_m3s: v.last_outflow_m3s,
            history: v.history,
            events: v.events,
            last_metrics: v.last_metrics,
            plate_count: 0,
            plate_center: Vec::new(),
            plate_omega: Vec::new(),
            plate: Vec::new(),
            plate_boundary: Vec::new(),
            crust_thick: Vec::new(),
            crust_age: Vec::new(),
            volcanism: Vec::new(),
            ocean_layers: 0,
            ocean_t: Vec::new(),
            ocean_s: Vec::new(),
            ice_thick: Vec::new(),
            sea_level_m: 0.0,
            ocean_c_surface_gt: 0.0,
            ocean_c_deep_gt: 0.0,
            co2_history: Vec::new(),
            sea_level_history: Vec::new(),
            atm_layers: 0,
            atm_t: Vec::new(),
            atm_q: Vec::new(),
            atm_cloud: Vec::new(),
            atm_u: Vec::new(),
            atm_v: Vec::new(),
            ocean_nutr: Vec::new(),
            ocean_nutr_deep: 2.4,
            plankton: Vec::new(),
            fish: Vec::new(),
            marine_export_gtc_yr: 0.0,
            soil_c_fast: Vec::new(),
            soil_c_slow: Vec::new(),
            fire: Vec::new(),
            hotspot_count: 0,
            hotspot_center: Vec::new(),
            hotspot_strength: Vec::new(),
            supercontinent_index: 0.0,
            supercontinent_state: 0,
            plate_slab: Vec::new(),
            plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(),
            ocean_o2_col: Vec::new(),
            ocean_o2: Vec::new(),
            ocean_ph: Vec::new(),
            ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(),
            gia: Vec::new(),
            steric_sea_level_m: 0.0,
            steric_ref_t: 0.0,
            steric_ref_s: 0.0,
            ocean_dic: Vec::new(),
            ocean_alk: Vec::new(),
            ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0,
            crust_carbon_gt: 50_000_000.0,
            carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(),
            predator: Vec::new(),
            biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(),
            ocean_deep_v: Vec::new(),
            groundwater: Vec::new(),
            wetland: Vec::new(),
            soil_n: Vec::new(),
            pft: Vec::new(),
            plant_heat: Vec::new(),
            plant_cold: Vec::new(),
            plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44,
            orb_eccentricity: 0.025,
            orb_precession_rad: 0.0,
            methane_ppb: 720.0,
            glacial_state: 0,
            permafrost: Vec::new(),
            permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_tectonics();
        w.init_deep_ocean();
        w.init_cryosphere_carbon();
        w.init_atmosphere();
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v2 world (plate tectonics, no 3-D ocean) in place.
    pub fn from_v2(v: WorldV2) -> Self {
        let mut w = World {
            name: v.name,
            nx: v.nx,
            ny: v.ny,
            seed: v.seed,
            tick: v.tick,
            speed: v.speed,
            co2_ppm: v.co2_ppm,
            elev: v.elev,
            ocean: v.ocean,
            flow_dir: v.flow_dir,
            flow_order: v.flow_order,
            temp: v.temp,
            wv: v.wv,
            cloud: v.cloud,
            precip: v.precip,
            evap: v.evap,
            snow: v.snow,
            soil: v.soil,
            ice: v.ice,
            veg: v.veg,
            wind_u: v.wind_u,
            wind_v: v.wind_v,
            discharge: v.discharge,
            runoff: v.runoff,
            last_outflow_m3s: v.last_outflow_m3s,
            history: v.history,
            events: v.events,
            last_metrics: v.last_metrics,
            plate_count: v.plate_count,
            plate_center: v.plate_center,
            plate_omega: v.plate_omega,
            plate: v.plate,
            plate_boundary: v.plate_boundary,
            crust_thick: v.crust_thick,
            crust_age: v.crust_age,
            volcanism: v.volcanism,
            ocean_layers: 0,
            ocean_t: Vec::new(),
            ocean_s: Vec::new(),
            ice_thick: Vec::new(),
            sea_level_m: 0.0,
            ocean_c_surface_gt: 0.0,
            ocean_c_deep_gt: 0.0,
            co2_history: Vec::new(),
            sea_level_history: Vec::new(),
            atm_layers: 0,
            atm_t: Vec::new(),
            atm_q: Vec::new(),
            atm_cloud: Vec::new(),
            atm_u: Vec::new(),
            atm_v: Vec::new(),
            ocean_nutr: Vec::new(),
            ocean_nutr_deep: 2.4,
            plankton: Vec::new(),
            fish: Vec::new(),
            marine_export_gtc_yr: 0.0,
            soil_c_fast: Vec::new(),
            soil_c_slow: Vec::new(),
            fire: Vec::new(),
            hotspot_count: 0,
            hotspot_center: Vec::new(),
            hotspot_strength: Vec::new(),
            supercontinent_index: 0.0,
            supercontinent_state: 0,
            plate_slab: Vec::new(),
            plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(),
            ocean_o2_col: Vec::new(),
            ocean_o2: Vec::new(),
            ocean_ph: Vec::new(),
            ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(),
            gia: Vec::new(),
            steric_sea_level_m: 0.0,
            steric_ref_t: 0.0,
            steric_ref_s: 0.0,
            ocean_dic: Vec::new(),
            ocean_alk: Vec::new(),
            ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0,
            crust_carbon_gt: 50_000_000.0,
            carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(),
            predator: Vec::new(),
            biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(),
            ocean_deep_v: Vec::new(),
            groundwater: Vec::new(),
            wetland: Vec::new(),
            soil_n: Vec::new(),
            pft: Vec::new(),
            plant_heat: Vec::new(),
            plant_cold: Vec::new(),
            plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44,
            orb_eccentricity: 0.025,
            orb_precession_rad: 0.0,
            methane_ppb: 720.0,
            glacial_state: 0,
            permafrost: Vec::new(),
            permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_deep_ocean();
        w.init_cryosphere_carbon();
        w.init_atmosphere();
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v3 world (3-D ocean, no ice sheets/carbon cycle) in place.
    pub fn from_v3(v: WorldV3) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: Vec::new(), sea_level_m: 0.0, ocean_c_surface_gt: 0.0, ocean_c_deep_gt: 0.0,
            co2_history: Vec::new(), sea_level_history: Vec::new(),
            atm_layers: 0, atm_t: Vec::new(), atm_q: Vec::new(), atm_cloud: Vec::new(),
            atm_u: Vec::new(), atm_v: Vec::new(),
            ocean_nutr: Vec::new(), ocean_nutr_deep: 2.4, plankton: Vec::new(), fish: Vec::new(),
            marine_export_gtc_yr: 0.0, soil_c_fast: Vec::new(), soil_c_slow: Vec::new(), fire: Vec::new(),
            hotspot_count: 0,
            hotspot_center: Vec::new(),
            hotspot_strength: Vec::new(),
            supercontinent_index: 0.0,
            supercontinent_state: 0,
            plate_slab: Vec::new(),
            plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(),
            ocean_o2_col: Vec::new(),
            ocean_o2: Vec::new(),
            ocean_ph: Vec::new(),
            ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(),
            gia: Vec::new(),
            steric_sea_level_m: 0.0,
            steric_ref_t: 0.0,
            steric_ref_s: 0.0,
            ocean_dic: Vec::new(),
            ocean_alk: Vec::new(),
            ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0,
            crust_carbon_gt: 50_000_000.0,
            carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(),
            predator: Vec::new(),
            biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(),
            ocean_deep_v: Vec::new(),
            groundwater: Vec::new(),
            wetland: Vec::new(),
            soil_n: Vec::new(),
            pft: Vec::new(),
            plant_heat: Vec::new(),
            plant_cold: Vec::new(),
            plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44,
            orb_eccentricity: 0.025,
            orb_precession_rad: 0.0,
            methane_ppb: 720.0,
            glacial_state: 0,
            permafrost: Vec::new(),
            permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_cryosphere_carbon();
        w.init_atmosphere();
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v4 world (3-D ocean + ice sheets/sea level/carbon,
    /// no 3-D atmosphere) in place.
    pub fn from_v4(v: WorldV4) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: 0, atm_t: Vec::new(), atm_q: Vec::new(), atm_cloud: Vec::new(),
            atm_u: Vec::new(), atm_v: Vec::new(),
            ocean_nutr: Vec::new(), ocean_nutr_deep: 2.4, plankton: Vec::new(), fish: Vec::new(),
            marine_export_gtc_yr: 0.0, soil_c_fast: Vec::new(), soil_c_slow: Vec::new(), fire: Vec::new(),
            hotspot_count: 0,
            hotspot_center: Vec::new(),
            hotspot_strength: Vec::new(),
            supercontinent_index: 0.0,
            supercontinent_state: 0,
            plate_slab: Vec::new(),
            plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(),
            ocean_o2_col: Vec::new(),
            ocean_o2: Vec::new(),
            ocean_ph: Vec::new(),
            ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(),
            gia: Vec::new(),
            steric_sea_level_m: 0.0,
            steric_ref_t: 0.0,
            steric_ref_s: 0.0,
            ocean_dic: Vec::new(),
            ocean_alk: Vec::new(),
            ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0,
            crust_carbon_gt: 50_000_000.0,
            carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(),
            predator: Vec::new(),
            biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(),
            ocean_deep_v: Vec::new(),
            groundwater: Vec::new(),
            wetland: Vec::new(),
            soil_n: Vec::new(),
            pft: Vec::new(),
            plant_heat: Vec::new(),
            plant_cold: Vec::new(),
            plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44,
            orb_eccentricity: 0.025,
            orb_precession_rad: 0.0,
            methane_ppb: 720.0,
            glacial_state: 0,
            permafrost: Vec::new(),
            permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_atmosphere();
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v5 world (3-D atmosphere, no marine biosphere/soil
    /// carbon/fire) in place.
    pub fn from_v5(v: WorldV5) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: Vec::new(), ocean_nutr_deep: 2.4, plankton: Vec::new(), fish: Vec::new(),
            marine_export_gtc_yr: 0.0, soil_c_fast: Vec::new(), soil_c_slow: Vec::new(), fire: Vec::new(),
            hotspot_count: 0, hotspot_center: Vec::new(), hotspot_strength: Vec::new(),
            supercontinent_index: 0.0, supercontinent_state: 0,
            plate_slab: Vec::new(), plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(), ocean_o2_col: Vec::new(), ocean_o2: Vec::new(),
            ocean_ph: Vec::new(), ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(), gia: Vec::new(), steric_sea_level_m: 0.0,
            steric_ref_t: 0.0, steric_ref_s: 0.0,
            ocean_dic: Vec::new(), ocean_alk: Vec::new(), ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0, crust_carbon_gt: 50_000_000.0, carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(), predator: Vec::new(), biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(), ocean_deep_v: Vec::new(),
            groundwater: Vec::new(), wetland: Vec::new(), soil_n: Vec::new(),
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_marine_soil();
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v6 world (marine biosphere/soil/fire, kinematic plates)
    /// in place: seed mantle hotspots and plate-force diagnostics while keeping
    /// the existing plates, terrain and climate.
    pub fn from_v6(v: WorldV6) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: 0, hotspot_center: Vec::new(), hotspot_strength: Vec::new(),
            supercontinent_index: 0.0, supercontinent_state: 0,
            plate_slab: Vec::new(), plate_ridge: Vec::new(),
            ocean_nutr_col: Vec::new(), ocean_o2_col: Vec::new(), ocean_o2: Vec::new(),
            ocean_ph: Vec::new(), ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(), gia: Vec::new(), steric_sea_level_m: 0.0,
            steric_ref_t: 0.0, steric_ref_s: 0.0,
            ocean_dic: Vec::new(), ocean_alk: Vec::new(), ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0, crust_carbon_gt: 50_000_000.0, carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(), predator: Vec::new(), biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(), ocean_deep_v: Vec::new(),
            groundwater: Vec::new(), wetland: Vec::new(), soil_n: Vec::new(),
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_ocean_bgc();
        w.init_geodynamics();
        w.init_extensions();
        w
    }

    /// Migrate a format-v7 world (force-balanced plates/hotspots, surface
    /// nutrient mirror) in place: expand nutrients/oxygen into 32-level columns.
    pub fn from_v7(v: WorldV7) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: Vec::new(), ocean_o2_col: Vec::new(), ocean_o2: Vec::new(),
            ocean_ph: Vec::new(), ocean_export_n: Vec::new(),
            sea_ice_thick: Vec::new(), gia: Vec::new(), steric_sea_level_m: 0.0,
            steric_ref_t: 0.0, steric_ref_s: 0.0,
            ocean_dic: Vec::new(), ocean_alk: Vec::new(), ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0, crust_carbon_gt: 50_000_000.0, carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(), predator: Vec::new(), biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(), ocean_deep_v: Vec::new(),
            groundwater: Vec::new(), wetland: Vec::new(), soil_n: Vec::new(),
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_ocean_bgc();
        w.init_extensions();
        w
    }

    /// Migrate a format-v8 world (3-D ocean BGC, no coupled hydrology/
    /// cryosphere/carbonate/fauna extensions) in place to format v12.
    pub fn from_v8(v: WorldV8) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: Vec::new(), gia: Vec::new(), steric_sea_level_m: 0.0,
            steric_ref_t: 0.0, steric_ref_s: 0.0,
            ocean_dic: Vec::new(), ocean_alk: Vec::new(), ocean_omega: Vec::new(),
            carbonate_sediment_gt: 0.0, crust_carbon_gt: 50_000_000.0, carbonate_burial_gtc_yr: 0.0,
            herbivore: Vec::new(), predator: Vec::new(), biodiversity: Vec::new(),
            ocean_deep_u: Vec::new(), ocean_deep_v: Vec::new(),
            groundwater: Vec::new(), wetland: Vec::new(), soil_n: Vec::new(),
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v12 world to format v14 (M16-M17 extensions).
    pub fn from_v12(v: WorldV12) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: Vec::new(), ocean_deep_v: Vec::new(),
            groundwater: Vec::new(), wetland: Vec::new(), soil_n: Vec::new(),
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v14 world to format v15 (ecosystem evolution fields).
    pub fn from_v14(v: WorldV14) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: Vec::new(), plant_heat: Vec::new(), plant_cold: Vec::new(), plankton_guild: Vec::new(),
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: 720.0, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v15 world to format v16 (M19 orbital/permafrost/methane).
    pub fn from_v15(v: WorldV15) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: 23.44, orb_eccentricity: 0.025, orb_precession_rad: 0.0,
            methane_ppb: CH4_INIT_PPB, glacial_state: 0, permafrost: Vec::new(), permafrost_c: Vec::new(),
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v16 world to format v17 (M20 prognostic atmosphere/cloud microphysics).
    pub fn from_v16(v: WorldV16) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: Vec::new(), atm_clw: Vec::new(), atm_ciw: Vec::new(),
            atm_ps_anom: Vec::new(), aerosol: Vec::new(),
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v17 world to format v18 (M21 land hydrology/sediment).
    pub fn from_v17(v: WorldV17) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: Vec::new(), wetland_depth: Vec::new(), soil_frost: Vec::new(),
            gw_flux_x: Vec::new(), gw_flux_y: Vec::new(), sed_conc: Vec::new(),
            flood_sed: Vec::new(), delta_sed: Vec::new(),
            hyd: HydroMetrics::default(),
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v18 world to format v19 (M22 biogeochemical completeness).
    pub fn from_v18(v: WorldV18) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: Vec::new(), ocean_p: Vec::new(), ocean_fe: Vec::new(),
            ocean_dic_col: Vec::new(), ocean_alk_col: Vec::new(), ocean_carb_sed: Vec::new(),
            clathrate_gtc: 0.0, clathrate_release_gtc_yr: 0.0,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v19 world to format v20 (M23 deep geodynamics).
    pub fn from_v19(v: WorldV19) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: v.soil_p, ocean_p: v.ocean_p, ocean_fe: v.ocean_fe,
            ocean_dic_col: v.ocean_dic_col, ocean_alk_col: v.ocean_alk_col,
            ocean_carb_sed: v.ocean_carb_sed,
            clathrate_gtc: v.clathrate_gtc, clathrate_release_gtc_yr: v.clathrate_release_gtc_yr,
            mantle_temp_c: MANTLE_TEMP_INIT_C, hotspot_flux: Vec::new(), hotspot_head_km: Vec::new(),
            hotspot_drift_deg_myr: Vec::new(), dynamic_topo: Vec::new(),
            metamorphic_degassing_gtc_yr: 0.0,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v20 world to format v21 (M24 animal behaviour/evolution).
    pub fn from_v20(v: WorldV20) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: v.soil_p, ocean_p: v.ocean_p, ocean_fe: v.ocean_fe,
            ocean_dic_col: v.ocean_dic_col, ocean_alk_col: v.ocean_alk_col,
            ocean_carb_sed: v.ocean_carb_sed,
            clathrate_gtc: v.clathrate_gtc, clathrate_release_gtc_yr: v.clathrate_release_gtc_yr,
            mantle_temp_c: v.mantle_temp_c, hotspot_flux: v.hotspot_flux,
            hotspot_head_km: v.hotspot_head_km, hotspot_drift_deg_myr: v.hotspot_drift_deg_myr,
            dynamic_topo: v.dynamic_topo, metamorphic_degassing_gtc_yr: v.metamorphic_degassing_gtc_yr,
            herb_juv: Vec::new(), pred_juv: Vec::new(), herb_trait: Vec::new(), pred_trait: Vec::new(),
            herb_flux_x: Vec::new(), herb_flux_y: Vec::new(), pred_flux_x: Vec::new(), pred_flux_y: Vec::new(),
            fish_top: Vec::new(), fish_juv: Vec::new(), fish_flux_x: Vec::new(), fish_flux_y: Vec::new(),
            species_richness: 0.0,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v21 world to format v22 (M27 civilisation layer).
    pub fn from_v21(v: WorldV21) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: v.soil_p, ocean_p: v.ocean_p, ocean_fe: v.ocean_fe,
            ocean_dic_col: v.ocean_dic_col, ocean_alk_col: v.ocean_alk_col,
            ocean_carb_sed: v.ocean_carb_sed,
            clathrate_gtc: v.clathrate_gtc, clathrate_release_gtc_yr: v.clathrate_release_gtc_yr,
            mantle_temp_c: v.mantle_temp_c, hotspot_flux: v.hotspot_flux,
            hotspot_head_km: v.hotspot_head_km, hotspot_drift_deg_myr: v.hotspot_drift_deg_myr,
            dynamic_topo: v.dynamic_topo, metamorphic_degassing_gtc_yr: v.metamorphic_degassing_gtc_yr,
            herb_juv: v.herb_juv, pred_juv: v.pred_juv, herb_trait: v.herb_trait, pred_trait: v.pred_trait,
            herb_flux_x: v.herb_flux_x, herb_flux_y: v.herb_flux_y,
            pred_flux_x: v.pred_flux_x, pred_flux_y: v.pred_flux_y,
            fish_top: v.fish_top, fish_juv: v.fish_juv, fish_flux_x: v.fish_flux_x, fish_flux_y: v.fish_flux_y,
            species_richness: v.species_richness,
            population: Vec::new(), civ_dev: Vec::new(), agriculture: Vec::new(),
            civ_trade: Vec::new(), civ_emissions: Vec::new(),
            civ_pop_millions: 0.0, civ_emissions_gtc_yr: 0.0, civ_methane_gtc_yr: 0.0,
            civ_trade_index: 0.0, civ_dev_mean: 0.0, civ_agri_fraction: 0.0, civ_stage: 0,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v22 world to format v23 (M28-M39 expanded systems).
    pub fn from_v22(v: WorldV22) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: v.soil_p, ocean_p: v.ocean_p, ocean_fe: v.ocean_fe,
            ocean_dic_col: v.ocean_dic_col, ocean_alk_col: v.ocean_alk_col,
            ocean_carb_sed: v.ocean_carb_sed,
            clathrate_gtc: v.clathrate_gtc, clathrate_release_gtc_yr: v.clathrate_release_gtc_yr,
            mantle_temp_c: v.mantle_temp_c, hotspot_flux: v.hotspot_flux,
            hotspot_head_km: v.hotspot_head_km, hotspot_drift_deg_myr: v.hotspot_drift_deg_myr,
            dynamic_topo: v.dynamic_topo, metamorphic_degassing_gtc_yr: v.metamorphic_degassing_gtc_yr,
            herb_juv: v.herb_juv, pred_juv: v.pred_juv, herb_trait: v.herb_trait, pred_trait: v.pred_trait,
            herb_flux_x: v.herb_flux_x, herb_flux_y: v.herb_flux_y,
            pred_flux_x: v.pred_flux_x, pred_flux_y: v.pred_flux_y,
            fish_top: v.fish_top, fish_juv: v.fish_juv, fish_flux_x: v.fish_flux_x, fish_flux_y: v.fish_flux_y,
            species_richness: v.species_richness,
            population: v.population, civ_dev: v.civ_dev, agriculture: v.agriculture,
            civ_trade: v.civ_trade, civ_emissions: v.civ_emissions,
            civ_pop_millions: v.civ_pop_millions, civ_emissions_gtc_yr: v.civ_emissions_gtc_yr,
            civ_methane_gtc_yr: v.civ_methane_gtc_yr, civ_trade_index: v.civ_trade_index,
            civ_dev_mean: v.civ_dev_mean, civ_agri_fraction: v.civ_agri_fraction, civ_stage: v.civ_stage,
            civ_stability: Vec::new(), civ_infra: Vec::new(), urban: Vec::new(), civ_energy_tw: 0.0,
            storm_activity: Vec::new(), ice_shelf: Vec::new(), iceberg: Vec::new(),
            volcanic_aerosol: Vec::new(), ozone_col: Vec::new(), flood_depth: Vec::new(),
            ocean_p_col: Vec::new(), ocean_fe_col: Vec::new(), ocean_clathrate: Vec::new(),
            n2o_ppb: 270.0, seafloor_weathering_gtc_yr: 0.0,
            land_species: Vec::new(), ocean_species: Vec::new(),
            land_species_total: 0.0, ocean_species_total: 0.0, fishery_harvest_gtc_yr: 0.0,
            soil_microbe: Vec::new(), wetland_methane_gtc_yr: 0.0,
            mantle_u: Vec::new(), mantle_v: Vec::new(),
            moon_phase: 0.0, solar_lum_factor: 1.0, magnetic_dipole: 1.0,
            impact_winter: 0.0, catastrophe_count: 0, catastrophe_cooldown: 0,
            geo_solar: 0.0, geo_fertilize: 0.0, geo_drawdown: 0.0,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    /// Migrate a format-v23 world to format v24 (M42-M52 batch).
    pub fn from_v23(v: WorldV23) -> Self {
        let mut w = World {
            name: v.name, nx: v.nx, ny: v.ny, seed: v.seed, tick: v.tick, speed: v.speed, co2_ppm: v.co2_ppm,
            elev: v.elev, ocean: v.ocean, flow_dir: v.flow_dir, flow_order: v.flow_order,
            temp: v.temp, wv: v.wv, cloud: v.cloud, precip: v.precip, evap: v.evap, snow: v.snow,
            soil: v.soil, ice: v.ice, veg: v.veg, wind_u: v.wind_u, wind_v: v.wind_v,
            discharge: v.discharge, runoff: v.runoff, last_outflow_m3s: v.last_outflow_m3s,
            history: v.history, events: v.events, last_metrics: v.last_metrics,
            plate_count: v.plate_count, plate_center: v.plate_center, plate_omega: v.plate_omega,
            plate: v.plate, plate_boundary: v.plate_boundary, crust_thick: v.crust_thick,
            crust_age: v.crust_age, volcanism: v.volcanism,
            ocean_layers: v.ocean_layers, ocean_t: v.ocean_t, ocean_s: v.ocean_s,
            ice_thick: v.ice_thick, sea_level_m: v.sea_level_m,
            ocean_c_surface_gt: v.ocean_c_surface_gt, ocean_c_deep_gt: v.ocean_c_deep_gt,
            co2_history: v.co2_history, sea_level_history: v.sea_level_history,
            atm_layers: v.atm_layers, atm_t: v.atm_t, atm_q: v.atm_q, atm_cloud: v.atm_cloud,
            atm_u: v.atm_u, atm_v: v.atm_v,
            ocean_nutr: v.ocean_nutr, ocean_nutr_deep: v.ocean_nutr_deep,
            plankton: v.plankton, fish: v.fish, marine_export_gtc_yr: v.marine_export_gtc_yr,
            soil_c_fast: v.soil_c_fast, soil_c_slow: v.soil_c_slow, fire: v.fire,
            hotspot_count: v.hotspot_count, hotspot_center: v.hotspot_center,
            hotspot_strength: v.hotspot_strength, supercontinent_index: v.supercontinent_index,
            supercontinent_state: v.supercontinent_state, plate_slab: v.plate_slab,
            plate_ridge: v.plate_ridge,
            ocean_nutr_col: v.ocean_nutr_col, ocean_o2_col: v.ocean_o2_col, ocean_o2: v.ocean_o2,
            ocean_ph: v.ocean_ph, ocean_export_n: v.ocean_export_n,
            sea_ice_thick: v.sea_ice_thick, gia: v.gia, steric_sea_level_m: v.steric_sea_level_m,
            steric_ref_t: v.steric_ref_t, steric_ref_s: v.steric_ref_s,
            ocean_dic: v.ocean_dic, ocean_alk: v.ocean_alk, ocean_omega: v.ocean_omega,
            carbonate_sediment_gt: v.carbonate_sediment_gt, crust_carbon_gt: v.crust_carbon_gt,
            carbonate_burial_gtc_yr: v.carbonate_burial_gtc_yr,
            herbivore: v.herbivore, predator: v.predator, biodiversity: v.biodiversity,
            ocean_deep_u: v.ocean_deep_u, ocean_deep_v: v.ocean_deep_v,
            groundwater: v.groundwater, wetland: v.wetland, soil_n: v.soil_n,
            pft: v.pft, plant_heat: v.plant_heat, plant_cold: v.plant_cold,
            plankton_guild: v.plankton_guild,
            orb_obliquity_deg: v.orb_obliquity_deg, orb_eccentricity: v.orb_eccentricity,
            orb_precession_rad: v.orb_precession_rad, methane_ppb: v.methane_ppb,
            glacial_state: v.glacial_state, permafrost: v.permafrost, permafrost_c: v.permafrost_c,
            atm_omega: v.atm_omega, atm_clw: v.atm_clw, atm_ciw: v.atm_ciw,
            atm_ps_anom: v.atm_ps_anom, aerosol: v.aerosol,
            lake_depth: v.lake_depth, wetland_depth: v.wetland_depth, soil_frost: v.soil_frost,
            gw_flux_x: v.gw_flux_x, gw_flux_y: v.gw_flux_y, sed_conc: v.sed_conc,
            flood_sed: v.flood_sed, delta_sed: v.delta_sed, hyd: v.hyd,
            soil_p: v.soil_p, ocean_p: v.ocean_p, ocean_fe: v.ocean_fe,
            ocean_dic_col: v.ocean_dic_col, ocean_alk_col: v.ocean_alk_col,
            ocean_carb_sed: v.ocean_carb_sed,
            clathrate_gtc: v.clathrate_gtc, clathrate_release_gtc_yr: v.clathrate_release_gtc_yr,
            mantle_temp_c: v.mantle_temp_c, hotspot_flux: v.hotspot_flux,
            hotspot_head_km: v.hotspot_head_km, hotspot_drift_deg_myr: v.hotspot_drift_deg_myr,
            dynamic_topo: v.dynamic_topo, metamorphic_degassing_gtc_yr: v.metamorphic_degassing_gtc_yr,
            herb_juv: v.herb_juv, pred_juv: v.pred_juv, herb_trait: v.herb_trait, pred_trait: v.pred_trait,
            herb_flux_x: v.herb_flux_x, herb_flux_y: v.herb_flux_y,
            pred_flux_x: v.pred_flux_x, pred_flux_y: v.pred_flux_y,
            fish_top: v.fish_top, fish_juv: v.fish_juv, fish_flux_x: v.fish_flux_x, fish_flux_y: v.fish_flux_y,
            species_richness: v.species_richness,
            population: v.population, civ_dev: v.civ_dev, agriculture: v.agriculture,
            civ_trade: v.civ_trade, civ_emissions: v.civ_emissions,
            civ_pop_millions: v.civ_pop_millions, civ_emissions_gtc_yr: v.civ_emissions_gtc_yr,
            civ_methane_gtc_yr: v.civ_methane_gtc_yr, civ_trade_index: v.civ_trade_index,
            civ_dev_mean: v.civ_dev_mean, civ_agri_fraction: v.civ_agri_fraction, civ_stage: v.civ_stage,
            civ_stability: v.civ_stability, civ_infra: v.civ_infra, urban: v.urban, civ_energy_tw: v.civ_energy_tw,
            storm_activity: v.storm_activity, ice_shelf: v.ice_shelf, iceberg: v.iceberg,
            volcanic_aerosol: v.volcanic_aerosol, ozone_col: v.ozone_col, flood_depth: v.flood_depth,
            ocean_p_col: v.ocean_p_col, ocean_fe_col: v.ocean_fe_col, ocean_clathrate: v.ocean_clathrate,
            n2o_ppb: v.n2o_ppb, seafloor_weathering_gtc_yr: v.seafloor_weathering_gtc_yr,
            land_species: v.land_species, ocean_species: v.ocean_species,
            land_species_total: v.land_species_total, ocean_species_total: v.ocean_species_total,
            fishery_harvest_gtc_yr: v.fishery_harvest_gtc_yr, soil_microbe: v.soil_microbe,
            wetland_methane_gtc_yr: v.wetland_methane_gtc_yr,
            mantle_u: v.mantle_u, mantle_v: v.mantle_v,
            moon_phase: v.moon_phase, solar_lum_factor: v.solar_lum_factor, magnetic_dipole: v.magnetic_dipole,
            impact_winter: v.impact_winter, catastrophe_count: v.catastrophe_count,
            catastrophe_cooldown: v.catastrophe_cooldown,
            geo_solar: v.geo_solar, geo_fertilize: v.geo_fertilize, geo_drawdown: v.geo_drawdown,
            civ_wealth: Vec::new(), civ_pollution: Vec::new(), civ_unrest: Vec::new(),
            civ_tax: 0.15, civ_green: 0.25, civ_fisheries: 0.35,
            precip_conv: Vec::new(), precip_large: Vec::new(),
            ice_basal_melt: Vec::new(), snow_albedo: Vec::new(),
            flood_extent: Vec::new(), soil_salinity: Vec::new(),
            land_species_age: Vec::new(), ocean_species_age: Vec::new(),
            litho_strength: Vec::new(), scenario: "custom".into(), toxicity: Vec::new(),
            pending_events: Vec::new(),
        };
        w.init_extensions();
        w
    }

    pub fn n(&self) -> usize {
        self.nx * self.ny
    }

    pub fn add_event(&mut self, kind: EventKind, message: String) {
        let ev = Event {
            tick: self.tick,
            time_label: date_label(self.tick),
            kind,
            message,
        };
        if self.events.len() >= 80 {
            self.events.pop_front();
        }
        self.events.push_back(ev.clone());
        self.pending_events.push(ev);
    }

    pub fn clear_chronicle(&mut self) {
        self.events.clear();
        self.pending_events.clear();
    }

    pub fn date_label(&self) -> String {
        date_label(self.tick)
    }

    pub fn outflow_sv(&self) -> f32 {
        self.last_outflow_m3s / 1.0e6
    }

    /// Priority-flood depression filling + D8 flow directions toward the ocean.
    pub fn rebuild_flow(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let mut visited = vec![false; n];
        let mut filled = vec![0.0f32; n];
        let mut flow = vec![8u8; n];
        let mut heap: BinaryHeap<HeapItem> = BinaryHeap::new();
        for i in 0..n {
            if self.ocean[i] == 1 {
                visited[i] = true;
                filled[i] = self.elev[i];
                flow[i] = 8;
                heap.push(HeapItem { z: self.elev[i], idx: i });
            }
        }
        while let Some(item) = heap.pop() {
            let p = item.idx;
            let px = (p % nx) as isize;
            let py = (p / nx) as isize;
            for d in 0..8 {
                let jx = px + DX[d];
                let jy = py + DY[d];
                if jy < 0 || jy >= ny as isize {
                    continue;
                }
                let wx = jx.rem_euclid(nx as isize) as usize;
                let wy = jy as usize;
                let j = wy * nx + wx;
                if visited[j] {
                    continue;
                }
                visited[j] = true;
                let fz = self.elev[j].max(item.z + 0.01);
                filled[j] = fz;
                // Flow from j goes back to p: opposite direction index = d ^ 7.
                flow[j] = (d ^ 7) as u8;
                heap.push(HeapItem { z: fz, idx: j });
            }
        }
        // Degenerate case (no ocean at all): leave remaining cells as sinks.
        let mut order: Vec<u32> = (0..n).filter(|&i| self.ocean[i] == 0).map(|i| i as u32).collect();
        order.sort_unstable_by(|&a, &b| {
            filled[b as usize]
                .total_cmp(&filled[a as usize])
                .then_with(|| a.cmp(&b))
        });
        self.flow_dir = flow;
        self.flow_order = order;
    }

    fn update_winds(&mut self, coslat: &[f32], _sinlat: &[f32]) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let pres: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                let z = self.elev[i].max(0.0) as f64;
                let p = 1013.0 * (-z / 8000.0).exp() + 1.5 * (self.temp[i] - 15.0) as f64;
                p as f32
            })
            .collect();
        let omega = 7.2921e-5f64;
        let fmin = 2.0 * omega * 15.0f64.to_radians().sin();
        let rho = 1.2f64;
        let r_earth = R_EARTH_M;
        let wnew: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let ym = y.saturating_sub(1);
                let yp = (y + 1).min(ny - 1);
                let dpdlon = 100.0 * (pres[y * nx + xp] - pres[y * nx + xm]) as f64 / (2.0 * dlon);
                let dpdlat = 100.0 * (pres[ym * nx + x] - pres[yp * nx + x]) as f64 / (2.0 * dlat);
                let lat = row_lat_rad(y, ny);
                let f = 2.0 * omega * lat.sin();
                let feff = if f >= 0.0 { f.max(fmin) } else { f.min(-fmin) };
                let cl = (coslat[y] as f64).max(0.15);
                let ug = (-dpdlat / (rho * feff * r_earth)).clamp(-22.0, 22.0);
                let vg = (dpdlon / (rho * feff * r_earth * cl)).clamp(-22.0, 22.0);
                let base = -7.0 * (6.0 * lat).sin();
                let mut u = base + 0.75 * ug;
                let mut v = 0.75 * vg;
                let sp = (u * u + v * v).sqrt();
                if sp > 35.0 {
                    u *= 35.0 / sp;
                    v *= 35.0 / sp;
                }
                (u as f32, v as f32)
            })
            .collect();
        for i in 0..n {
            self.wind_u[i] = (0.65 * wnew[i].0 + 0.35 * self.wind_u[i]).clamp(-35.0, 35.0);
            self.wind_v[i] = (0.65 * wnew[i].1 + 0.35 * self.wind_v[i]).clamp(-35.0, 35.0);
        }
    }

    /// Wind-stress-curl upwelling index in 0..1 (positive = upwelling).
    fn upwelling_index(&self, coslat: &[f32], sinlat: &[f32]) -> Vec<f32> {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let rho_air = 1.2f64;
        let cd = 1.3e-3f64;
        let rho_o = 1025.0f64;
        let omega = 7.2921e-5f64;
        let fmin = 2.0 * omega * 15.0f64.to_radians().sin();
        let stress: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let u = self.wind_u[i] as f64;
                let v = self.wind_v[i] as f64;
                let spd = (u * u + v * v).sqrt();
                let k = rho_air * cd * spd;
                ((k * u) as f32, (k * v) as f32)
            })
            .collect();
        (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return 0.0f32;
                }
                let x = i % nx;
                let y = i / nx;
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let ym = y.saturating_sub(1);
                let yp = (y + 1).min(ny - 1);
                let dxm = R_EARTH_M * dlon * (coslat[y] as f64).max(0.15);
                let dym = R_EARTH_M * dlat;
                // curl_z(tau) = d(tau_y)/dx - d(tau_x)/dy_north ; grid y is southward.
                let dtauy_dx = (stress[y * nx + xp].1 - stress[y * nx + xm].1) as f64 / (2.0 * dxm);
                let dtaux_dyn = (stress[ym * nx + x].0 - stress[yp * nx + x].0) as f64 / (2.0 * dym);
                let curl = dtauy_dx - dtaux_dyn;
                let f = 2.0 * omega * sinlat[y] as f64;
                let feff = if f >= 0.0 { f.max(fmin) } else { f.min(-fmin) };
                // Ekman pumping velocity w = curl(tau) / (rho_o * f), positive = upwelling.
                let w = curl / (rho_o * feff);
                (w / 1.5e-6).clamp(0.0, 1.0) as f32
            })
            .collect()
    }

    /// Diagnosed ocean surface currents in m/s (eastward u, northward v):
    /// wind-driven Ekman-like surface drift (3% of wind, rotated 35 degrees to
    /// the right in the NH and left in the SH) plus geostrophic flow from the
    /// thermal-expansion sea-surface-height proxy eta = 0.8 cm/K * (T - 15 C).
    /// Currents are zero on land and capped at 0.25 m/s.
    pub fn compute_surface_currents(&self, _coslat: &[f32], _sinlat: &[f32]) -> (Vec<f32>, Vec<f32>) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let omega = 7.2921e-5f64;
        let fmin = 2.0 * omega * 15.0f64.to_radians().sin();
        let g = 9.81f64;
        let eta_per_k = 0.008f64; // metres of SSH per K of SST anomaly
        let drift_frac = 0.006f64;
        let rot_deg = 35.0f64.to_radians();
        let (cth, sth) = (rot_deg.cos(), rot_deg.sin());
        let out: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0f32, 0.0f32);
                }
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let (sl, cl) = lat.sin_cos();
                let u = self.wind_u[i] as f64;
                let v = self.wind_v[i] as f64;
                let (mut ue, mut ve) = if sl >= 0.0 {
                    (drift_frac * (u * cth + v * sth), drift_frac * (-u * sth + v * cth))
                } else {
                    (drift_frac * (u * cth - v * sth), drift_frac * (u * sth + v * cth))
                };
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let ym = y.saturating_sub(1);
                let yp = (y + 1).min(ny - 1);
                let dxm = R_EARTH_M * dlon * cl.max(0.15);
                let dym = R_EARTH_M * dlat;
                let deta_dx = eta_per_k * (self.temp[y * nx + xp] - self.temp[y * nx + xm]) as f64 / (2.0 * dxm);
                // d(eta)/dy_north; grid row index increases southward.
                let deta_dyn = eta_per_k * (self.temp[ym * nx + x] - self.temp[yp * nx + x]) as f64 / (2.0 * dym);
                let f = 2.0 * omega * sl;
                let feff = if f >= 0.0 { f.max(fmin) } else { f.min(-fmin) };
                let ug = (-(g / feff) * deta_dyn).clamp(-0.06, 0.06);
                let vg = ((g / feff) * deta_dx).clamp(-0.06, 0.06);
                ue += ug;
                ve += vg;
                let sp = (ue * ue + ve * ve).sqrt();
                if sp > 0.25 {
                    ue *= 0.25 / sp;
                    ve *= 0.25 / sp;
                }
                (ue as f32, ve as f32)
            })
            .collect();
        (out.iter().map(|p| p.0).collect(), out.iter().map(|p| p.1).collect())
    }

    /// Initialise (or re-initialise) one ocean column for cell `i` from the
    /// current surface temperature and a plausible abyssal profile.
    fn init_ocean_column(&mut self, i: usize) {
        let l = OCEAN_LAYERS;
        let n = self.n();
        if self.ocean_layers as usize != l || self.ocean_t.len() != n * (l - 1) || self.ocean_s.len() != n * l {
            self.ocean_layers = l as u8;
            self.ocean_t = vec![0.0f32; n * (l - 1)];
            self.ocean_s = vec![0.0f32; n * l];
        }
        if self.ocean[i] == 0 {
            for k in 0..(l - 1) {
                self.ocean_t[i * (l - 1) + k] = 0.0;
            }
            for k in 0..l {
                self.ocean_s[i * l + k] = 0.0;
            }
            return;
        }
        let y = i / self.nx;
        let ny = self.ny;
        let cl = row_lat_rad(y, ny).cos() as f32;
        let sfc = self.temp[i];
        let tdeep = (2.0 + 2.5 * cl).min(sfc + 4.0).max(-1.0);
        let s0 = (34.8 + 0.35 * (self.evap[i] - self.precip[i])).clamp(33.0, 37.0);
        self.ocean_s[i * l] = s0;
        let mut depth = ocean_dz(0);
        for k in 1..l {
            let d = depth + 0.5 * ocean_dz(k);
            let f = (-d / 500.0).exp();
            self.ocean_t[i * (l - 1) + (k - 1)] = tdeep + (sfc - tdeep) * f;
            self.ocean_s[i * l + k] = s0;
            depth += ocean_dz(k);
        }
        self.init_bgc_column(i);
    }

    /// Initialise one cell's 32-level nutrient and oxygen columns from the
    /// surface nutrient/temperature and deep-basin values (zero on land).
    fn init_bgc_column(&mut self, i: usize) {
        let l = OCEAN_LAYERS;
        let n = self.n();
        if self.ocean_nutr_col.len() != n * l || self.ocean_o2_col.len() != n * l {
            return;
        }
        if self.ocean[i] == 0 {
            for k in 0..l {
                self.ocean_nutr_col[i * l + k] = 0.0;
                self.ocean_o2_col[i * l + k] = 0.0;
            }
            if i < self.ocean_o2.len() {
                self.ocean_o2[i] = 0.0;
            }
            if i < self.ocean_ph.len() {
                self.ocean_ph[i] = 0.0;
            }
            if i < self.ocean_export_n.len() {
                self.ocean_export_n[i] = 0.0;
            }
            return;
        }
        let surf_n = self.ocean_nutr.get(i).copied().unwrap_or(0.5).clamp(0.02, 5.0);
        let deep_n = self.ocean_nutr_deep.clamp(0.3, 6.0);
        let t = self.temp[i];
        let o2sat = oxygen_saturation(t);
        let o2deep = 5.5f32;
        let mut depth = 0.0f32;
        for k in 0..l {
            let dz = ocean_dz(k);
            let dmid = depth + 0.5 * dz;
            let nv = if k == 0 {
                surf_n
            } else {
                (deep_n + (surf_n - deep_n) * (-dmid / 500.0).exp()).clamp(0.02, 10.0)
            };
            let ov = if k == 0 {
                o2sat
            } else {
                (o2deep + (o2sat - o2deep) * (-dmid / 650.0).exp()).clamp(0.2, 16.0)
            };
            self.ocean_nutr_col[i * l + k] = nv;
            self.ocean_o2_col[i * l + k] = ov;
            depth += dz;
        }
        if i < self.ocean_nutr.len() {
            self.ocean_nutr[i] = surf_n;
        }
        if i < self.ocean_o2.len() {
            self.ocean_o2[i] = o2sat;
        }
        if i < self.ocean_ph.len() {
            self.ocean_ph[i] = ocean_ph_value(self.co2_ppm, t, surf_n);
        }
        if i < self.ocean_export_n.len() {
            self.ocean_export_n[i] = 0.0;
        }
    }

    pub fn ocean_bgc_layout_ok(&self) -> bool {
        let n = self.n();
        let l = OCEAN_LAYERS;
        self.ocean_nutr_col.len() == n * l
            && self.ocean_o2_col.len() == n * l
            && self.ocean_o2.len() == n
            && self.ocean_ph.len() == n
            && self.ocean_export_n.len() == n
    }

    /// Build the 3-D ocean nutrient and oxygen columns from the existing
    /// surface nutrient mirror and deep reservoir value. Used for new worlds
    /// and v1-v7 migration; does not modify plankton/fish or land state.
    pub fn init_ocean_bgc(&mut self) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        if self.ocean_nutr.len() != n {
            self.ocean_nutr = vec![0.0f32; n];
        }
        if !(self.ocean_nutr_deep > 0.0 && self.ocean_nutr_deep.is_finite()) {
            self.ocean_nutr_deep = OCEAN_DEEP_NUTR;
        }
        self.ocean_nutr_col = vec![0.0f32; n * l];
        self.ocean_o2_col = vec![0.0f32; n * l];
        self.ocean_o2 = vec![0.0f32; n];
        self.ocean_ph = vec![0.0f32; n];
        self.ocean_export_n = vec![0.0f32; n];
        for i in 0..n {
            if self.ocean[i] == 1 {
                if !(self.ocean_nutr[i] > 0.0 && self.ocean_nutr[i].is_finite()) {
                    self.ocean_nutr[i] = 0.5;
                }
                self.init_bgc_column(i);
            }
        }
        // Diagnostic deep-ocean nutrient mean (levels 4..31).
        let (mut sum, mut cnt) = (0.0f64, 0.0f64);
        for i in 0..n {
            if self.ocean[i] == 1 {
                let off = i * l;
                let mut ns = 0.0f64;
                let mut ws = 0.0f64;
                for k in 4..l {
                    let w = ocean_dz(k) as f64;
                    ns += w * self.ocean_nutr_col[off + k] as f64;
                    ws += w;
                }
                if ws > 0.0 {
                    sum += ns / ws;
                    cnt += 1.0;
                }
            }
        }
        if cnt > 0.0 {
            self.ocean_nutr_deep = (sum / cnt) as f32;
        }
    }

    /// Build the 32-level salinity/temperature profile arrays for all ocean columns.
    pub fn init_deep_ocean(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let l = OCEAN_LAYERS;
        self.ocean_layers = l as u8;
        self.ocean_t = vec![0.0f32; n * (l - 1)];
        self.ocean_s = vec![0.0f32; n * l];
        for i in 0..n {
            if self.ocean[i] == 1 {
                self.init_ocean_column(i);
            }
        }
    }

    fn ocean_layout_ok(&self) -> bool {
        let n = self.n();
        let l = OCEAN_LAYERS;
        self.ocean_layers as usize == l && self.ocean_t.len() == n * (l - 1) && self.ocean_s.len() == n * l
    }

    /// Deep-ocean temperature and salinity fields for snapshots/layers:
    /// thickness-weighted mean below ~200 m (levels 4..31). Land cells are 0.
    pub fn deep_ocean_snapshot(&self) -> (Vec<f32>, Vec<f32>) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        let mut dt = vec![0.0f32; n];
        let mut ds = vec![0.0f32; n];
        if !self.ocean_layout_ok() {
            return (dt, ds);
        }
        let mut wsum = 0.0f32;
        for k in 4..l {
            wsum += ocean_dz(k);
        }
        let pairs: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0f32, 0.0f32);
                }
                let (mut ts, mut ss) = (0.0f32, 0.0f32);
                for k in 4..l {
                    let w = ocean_dz(k);
                    ts += w * self.ocean_t[i * (l - 1) + (k - 1)];
                    ss += w * self.ocean_s[i * l + k];
                }
                (ts / wsum, ss / wsum)
            })
            .collect();
        for i in 0..n {
            dt[i] = pairs[i].0;
            ds[i] = pairs[i].1;
        }
        (dt, ds)
    }

    /// Initialise/refresh M12-M15 extension state for new worlds and v1-v8
    /// migration: sea-ice thickness/GIA/steric references, carbonate system
    /// fields, terrestrial fauna/biodiversity, and atmosphere-derived wv/cloud.
    pub fn init_extensions(&mut self) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        if self.sea_ice_thick.len() != n {
            self.sea_ice_thick = (0..n)
                .map(|i| if self.ocean[i] == 1 { (self.ice.get(i).copied().unwrap_or(0.0) * 0.8).clamp(0.0, 6.0) } else { 0.0 })
                .collect();
            self.gia = vec![0.0f32; n];
            let (mt, ms) = self.ocean_mean_ts();
            self.steric_ref_t = if mt.is_finite() && mt != 0.0 { mt } else { 15.0 };
            self.steric_ref_s = if ms.is_finite() && ms != 0.0 { ms } else { 35.0 };
            self.steric_sea_level_m = 0.0;
        }
        if self.ocean_dic.len() != n || self.ocean_alk.len() != n || self.ocean_omega.len() != n {
            self.ocean_dic = vec![0.0f32; n];
            self.ocean_alk = vec![0.0f32; n];
            self.ocean_omega = vec![0.0f32; n];
            if !(self.carbonate_sediment_gt.is_finite() && self.carbonate_sediment_gt >= 0.0) {
                self.carbonate_sediment_gt = 0.0;
            }
            if !(self.crust_carbon_gt.is_finite() && self.crust_carbon_gt > 0.0) {
                self.crust_carbon_gt = 50_000_000.0;
            }
            self.carbonate_burial_gtc_yr = 0.0;
            for i in 0..n {
                if self.ocean[i] == 1 {
                    let sal = if self.ocean_layout_ok() { self.ocean_s[i * l] } else { 35.0 };
                    let t = self.temp[i];
                    let alk = (2300.0 + 40.0 * (sal - 35.0)).clamp(1800.0, 2800.0);
                    let dic = (2050.0 - 7.0 * (t - 15.0) + 0.30 * (self.co2_ppm - 400.0)).clamp(1600.0, 2800.0);
                    let (ph, omega, _, _) = carbonate_surface(dic, alk, t, sal);
                    self.ocean_dic[i] = dic;
                    self.ocean_alk[i] = alk;
                    self.ocean_omega[i] = omega;
                    if self.ocean_ph.len() == n {
                        self.ocean_ph[i] = ph.clamp(7.3, 8.5);
                    }
                }
            }
        }
        if self.herbivore.len() != n || self.predator.len() != n || self.biodiversity.len() != n {
            self.herbivore = vec![0.0f32; n];
            self.predator = vec![0.0f32; n];
            self.biodiversity = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let v = self.veg.get(i).copied().unwrap_or(0.0).max(0.0);
                    self.herbivore[i] = 0.03 * v;
                    self.predator[i] = 0.002 * v;
                    self.biodiversity[i] = (0.15 + 0.35 * (v / 8.0)).clamp(0.0, 1.0);
                } else {
                    let pl = self.plankton.get(i).copied().unwrap_or(0.0);
                    let fi = self.fish.get(i).copied().unwrap_or(0.0);
                    let o2 = self.ocean_o2.get(i).copied().unwrap_or(10.0);
                    self.biodiversity[i] = (0.20 + 0.35 * fi / (fi + 0.5) + 0.25 * pl / (pl + 1.5) + 0.15 * (o2 / 10.0).clamp(0.0, 1.0)).clamp(0.0, 1.0);
                }
            }
        }
        if self.ocean_deep_u.len() != n || self.ocean_deep_v.len() != n {
            self.ocean_deep_u = vec![0.0f32; n];
            self.ocean_deep_v = vec![0.0f32; n];
        }
        if self.groundwater.len() != n || self.wetland.len() != n || self.soil_n.len() != n {
            self.groundwater = vec![0.0f32; n];
            self.wetland = vec![0.0f32; n];
            self.soil_n = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let sf = (self.soil.get(i).copied().unwrap_or(0.0) / SOIL_CAP_MM).clamp(0.0, 1.0);
                    let v = self.veg.get(i).copied().unwrap_or(0.0).max(0.0);
                    self.groundwater[i] = (80.0 + 160.0 * sf).clamp(0.0, GROUNDWATER_CAP);
                    self.wetland[i] = (0.20 * sf + 0.03 * v).clamp(0.0, 0.8);
                    self.soil_n[i] = (0.8 + 0.35 * v * (0.4 + 0.6 * sf)).clamp(0.1, 10.0);
                }
            }
        }
        if self.pft.len() != n * N_PFT || self.plant_heat.len() != n || self.plant_cold.len() != n || self.plankton_guild.len() != n * N_GUILD {
            self.pft = vec![0.0f32; n * N_PFT];
            self.plant_heat = vec![0.0f32; n];
            self.plant_cold = vec![0.0f32; n];
            self.plankton_guild = vec![0.0f32; n * N_GUILD];
            let pft_opt: [(f32, f32, f32, f32); N_PFT] = [
                (27.0, 8.0, 0.80, 0.35),
                (14.0, 9.0, 0.65, 0.35),
                (4.0, 10.0, 0.55, 0.35),
                (24.0, 10.0, 0.35, 0.30),
                (-2.0, 12.0, 0.35, 0.30),
                (27.0, 10.0, 0.12, 0.20),
            ];
            for i in 0..n {
                let t = self.temp[i];
                if self.ocean[i] == 0 {
                    let sf = ((self.soil.get(i).copied().unwrap_or(0.0) / SOIL_CAP_MM)
                        + 0.3 * self.wetland.get(i).copied().unwrap_or(0.0))
                    .clamp(0.0, 1.0);
                    let mut w = [0.0f32; N_PFT];
                    let mut sum = 1e-6f32;
                    for p in 0..N_PFT {
                        let (to, ts, wo, ws) = pft_opt[p];
                        let gt = (-((t - to) / ts).powi(2)).exp();
                        let gw = (-((sf - wo) / ws).powi(2)).exp();
                        w[p] = (gt * gw).max(1e-4);
                        sum += w[p];
                    }
                    for p in 0..N_PFT {
                        self.pft[i * N_PFT + p] = w[p] / sum;
                    }
                    self.plant_heat[i] = ((t + 5.0) / 35.0).clamp(0.05, 0.95);
                    self.plant_cold[i] = ((10.0 - t) / 35.0).clamp(0.05, 0.95);
                } else {
                    let nut = self.ocean_nutr.get(i).copied().unwrap_or(0.5);
                    let om = self.ocean_omega.get(i).copied().unwrap_or(3.0);
                    let tf = ((t + 2.0) / 25.0).clamp(0.05, 1.0);
                    let w = [
                        (0.4 + 0.6 * (nut / 1.5).clamp(0.0, 1.0)) * (1.0 - 0.5 * tf).max(0.2),
                        0.15 + 0.35 * (om / 4.0).clamp(0.0, 1.0) * tf,
                        0.25 + 0.25 * (1.0 - (nut / 1.5).clamp(0.0, 1.0)) * tf,
                        0.05 + 0.25 * tf * (0.4 + 0.6 * (1.0 - (nut / 1.5).clamp(0.0, 1.0))),
                    ];
                    let sum: f32 = w.iter().sum::<f32>().max(1e-6);
                    for g in 0..N_GUILD {
                        self.plankton_guild[i * N_GUILD + g] = w[g] / sum;
                    }
                }
            }
        }
        if self.permafrost.len() != n || self.permafrost_c.len() != n {
            self.permafrost = vec![0.0f32; n];
            self.permafrost_c = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let pf = ((0.5 - self.temp[i]) / 9.0).clamp(0.0, 1.0);
                    self.permafrost[i] = pf;
                    let soilc = self.soil_c_slow.get(i).copied().unwrap_or(0.0);
                    self.permafrost_c[i] = (pf * soilc * 0.6).clamp(0.0, PERMAFROST_C_CAP);
                }
            }
            self.methane_ppb = if self.methane_ppb > 0.0 { self.methane_ppb } else { CH4_INIT_PPB };
            let days = self.tick as f64 * 0.25;
            let tau = 2.0 * std::f64::consts::PI;
            self.orb_eccentricity = (0.025 + 0.020 * (tau * days / (ORB_ECC_PERIOD_YR as f64 * 365.25)).sin()) as f32;
            self.orb_obliquity_deg = (23.44 + 1.30 * (tau * days / (ORB_OBL_PERIOD_YR as f64 * 365.25)).sin()) as f32;
            self.orb_precession_rad = (0.55 * (tau * days / (ORB_PREC_PERIOD_YR as f64 * 365.25) + 0.7).sin()) as f32;
            let lw = 0.0f64;
            let mut la = 0.0f64;
            let mut ic = 0.0f64;
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let w = row_coslat(self.ny)[i / self.nx] as f64;
                    la += w;
                    ic += w * if self.ice_thick.get(i).copied().unwrap_or(0.0) > 50.0 { 1.0 } else { 0.0 };
                }
            }
            let frac = if la > 0.0 { ic / la } else { 0.0 };
            self.glacial_state = if frac > 0.15 { 2 } else if frac > 0.05 { 1 } else { 0 };
            let _ = lw;
        }
        if self.atm_layout_ok() {
            let al = ATM_LAYERS;
            if self.atm_omega.len() != n * al || self.atm_clw.len() != n * al || self.atm_ciw.len() != n * al
                || self.atm_ps_anom.len() != n || self.aerosol.len() != n
            {
                self.atm_omega = vec![0.0f32; n * al];
                self.atm_clw = vec![0.0f32; n * al];
                self.atm_ciw = vec![0.0f32; n * al];
                self.atm_ps_anom = vec![0.0f32; n];
                self.aerosol = vec![0.0f32; n];
                let p_frac = atm_sigma_mid();
                for i in 0..n {
                    let ps = atm_surface_pressure_hpa(self.elev[i]);
                    let off = i * al;
                    for k in 0..al {
                        let p = ps * p_frac[k];
                        let t = self.atm_t[off + k];
                        let q = self.atm_q[off + k].max(0.0);
                        let qs = qsat_gkg(t, p).max(1e-4);
                        let rh = (q / qs).clamp(0.0, 1.2);
                        let cf = self.atm_cloud[off + k].clamp(0.0, 1.0);
                        let lf = ((t + 20.0) / 35.0).clamp(0.0, 1.0);
                        let cw = (cf * q * 0.22 * (0.4 + 0.6 * ((rh - 0.5) / 0.5).clamp(0.0, 1.0))).clamp(0.0, 8.0);
                        self.atm_clw[off + k] = cw * lf;
                        self.atm_ciw[off + k] = cw * (1.0 - lf) * 0.7;
                    }
                    let dry = if self.ocean[i] == 0 {
                        (1.0 - (self.veg.get(i).copied().unwrap_or(0.0) / 5.0)).clamp(0.0, 1.0)
                            * (1.0 - (self.snow.get(i).copied().unwrap_or(0.0) / 20.0)).clamp(0.0, 1.0)
                    } else { 0.0 };
                    let ws = ((self.wind_u[i] * self.wind_u[i] + self.wind_v[i] * self.wind_v[i]) as f32).sqrt();
                    self.aerosol[i] = (0.04 + 0.012 * ws * dry).clamp(0.0, AEROSOL_CAP);
                }
            }
        }
        if self.lake_depth.len() != n || self.wetland_depth.len() != n || self.soil_frost.len() != n
            || self.gw_flux_x.len() != n || self.gw_flux_y.len() != n || self.sed_conc.len() != n
            || self.flood_sed.len() != n || self.delta_sed.len() != n
        {
            self.lake_depth = vec![0.0f32; n];
            self.wetland_depth = vec![0.0f32; n];
            self.soil_frost = vec![0.0f32; n];
            self.gw_flux_x = vec![0.0f32; n];
            self.gw_flux_y = vec![0.0f32; n];
            self.sed_conc = vec![0.0f32; n];
            self.flood_sed = vec![0.0f32; n];
            self.delta_sed = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let wet = self.wetland.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let sf = (0.15 + 0.85 * wet).clamp(0.0, 1.0);
                    self.lake_depth[i] = (0.35 * wet * wet + 0.15 * self.groundwater.get(i).copied().unwrap_or(0.0) / 300.0)
                        .clamp(0.0, 3.0);
                    self.wetland_depth[i] = (0.12 * wet).clamp(0.0, 0.5);
                    self.soil_frost[i] = ((-self.temp[i]) / 8.0).clamp(0.0, 1.0);
                    let q = self.discharge.get(i).copied().unwrap_or(0.0);
                    self.sed_conc[i] = (0.04 + 0.002 * q.sqrt()).clamp(0.0, 5.0);
                    self.flood_sed[i] = 0.0;
                    let _ = sf;
                }
            }
        }
        let l_o = OCEAN_LAYERS;
        if self.soil_p.len() != n || self.ocean_p.len() != n || self.ocean_fe.len() != n
            || self.ocean_dic_col.len() != n * l_o || self.ocean_alk_col.len() != n * l_o
            || self.ocean_carb_sed.len() != n
        {
            self.soil_p = vec![0.0f32; n];
            self.ocean_p = vec![0.0f32; n];
            self.ocean_fe = vec![0.0f32; n];
            self.ocean_dic_col = vec![0.0f32; n * l_o];
            self.ocean_alk_col = vec![0.0f32; n * l_o];
            self.ocean_carb_sed = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let soilfrac = (self.soil.get(i).copied().unwrap_or(0.0) / SOIL_CAP_MM).clamp(0.0, 1.0);
                    let veg = self.veg.get(i).copied().unwrap_or(0.0).max(0.0);
                    self.soil_p[i] = (0.45 + 0.07 * veg + 0.20 * soilfrac).clamp(0.05, SOIL_P_CAP);
                } else {
                    let nut = self.ocean_nutr.get(i).copied().unwrap_or(0.5).clamp(0.0, 10.0);
                    self.ocean_p[i] = (0.22 + 0.22 * nut).clamp(0.0, OCEAN_P_CAP);
                    let lat = row_lat_rad(i / self.nx, self.ny).abs() as f32;
                    self.ocean_fe[i] = (0.20 + 0.55 * (1.0 - lat / (PI as f32 / 2.0)).clamp(0.0, 1.0))
                        .clamp(0.0, OCEAN_FE_CAP);
                    let base_dic = if self.ocean_dic.len() == n { self.ocean_dic[i] } else { 2000.0 };
                    let base_alk = if self.ocean_alk.len() == n { self.ocean_alk[i] } else { 2350.0 };
                    let off = i * l_o;
                    for k in 0..l_o {
                        let depth_frac = k as f32 / (l_o - 1) as f32;
                        self.ocean_dic_col[off + k] = (base_dic + 120.0 * depth_frac).clamp(1400.0, 3400.0);
                        self.ocean_alk_col[off + k] = (base_alk + 55.0 * depth_frac).clamp(1500.0, 3200.0);
                    }
                    self.ocean_carb_sed[i] = (0.4 + 0.3 * (nut / 2.0).clamp(0.0, 1.0)).clamp(0.0, CARB_SED_CAP);
                }
            }
            if !(self.clathrate_gtc.is_finite() && self.clathrate_gtc > 0.0) {
                self.clathrate_gtc = CLATHRATE_INIT_GTC;
            }
            self.clathrate_release_gtc_yr = 0.0;
        }
        let hh = self.hotspot_count as usize;
        if self.dynamic_topo.len() != n || self.hotspot_flux.len() != hh
            || self.hotspot_head_km.len() != hh || self.hotspot_drift_deg_myr.len() != 2 * hh
            || !self.mantle_temp_c.is_finite() || self.mantle_temp_c <= 0.0
        {
            self.dynamic_topo = vec![0.0f32; n];
            self.mantle_temp_c = if self.mantle_temp_c.is_finite() && self.mantle_temp_c > 300.0 {
                self.mantle_temp_c.clamp(MANTLE_TEMP_MIN_C, MANTLE_TEMP_MAX_C)
            } else {
                MANTLE_TEMP_INIT_C
            };
            self.hotspot_flux = (0..hh).map(|_| 1.0f32).collect();
            self.hotspot_head_km = (0..hh)
                .map(|h| (200.0 + 140.0 * self.hotspot_strength.get(h).copied().unwrap_or(0.7))
                    .clamp(HOTSPOT_HEAD_MIN_KM, HOTSPOT_HEAD_MAX_KM))
                .collect();
            self.hotspot_drift_deg_myr = (0..2 * hh).map(|k| if k % 2 == 0 { 0.0 } else { 0.0 }).collect();
            self.metamorphic_degassing_gtc_yr = 0.0;
        }
        if self.herb_juv.len() != n || self.pred_juv.len() != n || self.herb_trait.len() != n
            || self.pred_trait.len() != n || self.herb_flux_x.len() != n || self.herb_flux_y.len() != n
            || self.pred_flux_x.len() != n || self.pred_flux_y.len() != n || self.fish_top.len() != n
            || self.fish_juv.len() != n || self.fish_flux_x.len() != n || self.fish_flux_y.len() != n
        {
            self.herb_juv = vec![0.0f32; n];
            self.pred_juv = vec![0.0f32; n];
            self.herb_trait = vec![0.0f32; n];
            self.pred_trait = vec![0.0f32; n];
            self.herb_flux_x = vec![0.0f32; n];
            self.herb_flux_y = vec![0.0f32; n];
            self.pred_flux_x = vec![0.0f32; n];
            self.pred_flux_y = vec![0.0f32; n];
            self.fish_top = vec![0.0f32; n];
            self.fish_juv = vec![0.0f32; n];
            self.fish_flux_x = vec![0.0f32; n];
            self.fish_flux_y = vec![0.0f32; n];
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let t = self.temp[i];
                    self.herb_juv[i] = (self.herbivore.get(i).copied().unwrap_or(0.0) * 0.22).clamp(0.0, 3.0);
                    self.pred_juv[i] = (self.predator.get(i).copied().unwrap_or(0.0) * 0.18).clamp(0.0, 1.5);
                    self.herb_trait[i] = ((t + 5.0) / 35.0).clamp(0.05, 0.95);
                    self.pred_trait[i] = ((t + 8.0) / 35.0).clamp(0.05, 0.95);
                } else {
                    let fish = self.fish.get(i).copied().unwrap_or(0.0);
                    self.fish_top[i] = (fish * 0.12).clamp(0.0, 5.0);
                    self.fish_juv[i] = (fish * 0.20).clamp(0.0, 10.0);
                }
            }
            self.species_richness = 0.0;
        }
        if self.population.len() != n || self.civ_dev.len() != n || self.agriculture.len() != n
            || self.civ_trade.len() != n || self.civ_emissions.len() != n
        {
            self.population = vec![0.0f32; n];
            self.civ_dev = vec![0.0f32; n];
            self.agriculture = vec![0.0f32; n];
            self.civ_trade = vec![0.0f32; n];
            self.civ_emissions = vec![0.0f32; n];
            let nx = self.nx;
            let ny = self.ny;
            for y in 0..ny {
                for x in 0..nx {
                    let i = y * nx + x;
                    if self.ocean[i] == 1 {
                        continue;
                    }
                    let t = self.temp[i];
                    let t_comfort = (-((t - 14.0) / 16.0).powi(2)).exp();
                    let sf = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
                    let q = self.discharge.get(i).copied().unwrap_or(0.0).max(0.0);
                    let river = (q / (q + 150.0)).clamp(0.0, 1.0);
                    let wet = self.wetland.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let veg = self.veg[i].max(0.0);
                    let fert = (veg / (veg + 2.0)).clamp(0.0, 1.0);
                    let xm = (x + nx - 1) % nx;
                    let xp = (x + 1) % nx;
                    let yn = y.saturating_sub(1);
                    let ys = (y + 1).min(ny - 1);
                    let coast = [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x]
                        .iter()
                        .any(|&j| self.ocean[j] == 1) as u8 as f32;
                    let ice_pen = if self.ice_thick.get(i).copied().unwrap_or(0.0) > 1.0
                        || self.snow[i] > 40.0 { 0.25 } else { 1.0 };
                    let suit = ((0.42 * t_comfort + 0.22 * (0.45 * sf + 0.35 * river + 0.20 * wet)
                        + 0.16 * fert + 0.10 * coast + 0.10 * river) * ice_pen).clamp(0.0, 1.0);
                    if suit > 0.25 {
                        let base = ((suit - 0.22) / 0.78).clamp(0.0, 1.0);
                        let h = hash_cell(self.seed, i, 0xC1A1) as f32;
                        let seed_pop = base.powf(1.4) * 1.25 * (0.35 + 0.65 * h)
                            * (0.65 + 0.55 * coast + 0.45 * river).min(2.0);
                        self.population[i] = seed_pop.clamp(0.0, 8.0);
                        self.civ_dev[i] = (0.045 + 0.030 * base).clamp(0.0, 0.25);
                        self.agriculture[i] = (0.07 * base * (0.5 + 0.5 * river)).clamp(0.0, 0.15);
                    }
                }
            }
            self.civ_trade_index = 0.0;
            self.civ_emissions_gtc_yr = 0.0;
            self.civ_methane_gtc_yr = 0.0;
            self.civ_pop_millions = 0.0;
            self.civ_dev_mean = 0.0;
            self.civ_agri_fraction = 0.0;
            self.civ_stage = 0;
        }
        let l_o = OCEAN_LAYERS;
        if self.civ_stability.len() != n || self.storm_activity.len() != n || self.ice_shelf.len() != n
            || self.iceberg.len() != n || self.volcanic_aerosol.len() != n || self.ozone_col.len() != n
            || self.flood_depth.len() != n || self.ocean_p_col.len() != n * l_o
            || self.ocean_fe_col.len() != n * l_o || self.ocean_clathrate.len() != n
            || self.land_species.len() != n || self.ocean_species.len() != n
            || self.soil_microbe.len() != n || self.mantle_u.len() != n || self.mantle_v.len() != n
        {
            self.civ_stability = vec![0.0f32; n];
            self.civ_infra = vec![0.0f32; n];
            self.urban = vec![0.0f32; n];
            self.storm_activity = vec![0.0f32; n];
            self.ice_shelf = vec![0.0f32; n];
            self.iceberg = vec![0.0f32; n];
            self.volcanic_aerosol = vec![0.0f32; n];
            self.ozone_col = vec![0.0f32; n];
            self.flood_depth = vec![0.0f32; n];
            self.ocean_p_col = vec![0.0f32; n * l_o];
            self.ocean_fe_col = vec![0.0f32; n * l_o];
            self.ocean_clathrate = vec![0.0f32; n];
            self.land_species = vec![0.0f32; n];
            self.ocean_species = vec![0.0f32; n];
            self.soil_microbe = vec![0.0f32; n];
            self.mantle_u = vec![0.0f32; n];
            self.mantle_v = vec![0.0f32; n];
            let coslat_i = row_coslat(self.ny);
            let dsin = row_dsin(self.ny);
            let total_ocean_area: f64 = (0..self.ny)
                .map(|y| row_area_m2(y, self.nx, self.ny, &dsin) * 0.0)
                .sum();
            let _ = total_ocean_area;
            // First pass: cold weights for clathrate distribution.
            let mut cold_w = vec![0.0f64; n];
            let mut cold_total = 0.0f64;
            for i in 0..n {
                if self.ocean[i] == 1 {
                    let deep = if self.ocean_layout_ok() {
                        self.ocean_t[i * (l_o - 1) + (l_o - 2)].clamp(-2.0, 30.0)
                    } else { 4.0 };
                    let cw = ((5.5 - deep) / 6.0).clamp(0.02, 1.0) as f64;
                    let y = i / self.nx;
                    let area = row_area_m2(y, self.nx, self.ny, &dsin);
                    cold_w[i] = cw * area;
                    cold_total += cw * area;
                }
            }
            if !(self.clathrate_gtc.is_finite() && self.clathrate_gtc > 0.0) {
                self.clathrate_gtc = CLATHRATE_INIT_GTC;
            }
            let clath_total = self.clathrate_gtc as f64;
            for y in 0..self.ny {
                let lat = row_lat_rad(y, self.ny);
                let ozone_f = (290.0 + 45.0 * lat.cos().powi(2)) as f32;
                for x in 0..self.nx {
                    let i = y * self.nx + x;
                    let is_ocean = self.ocean[i] == 1;
                    let pop = self.population.get(i).copied().unwrap_or(0.0);
                    let dev = self.civ_dev.get(i).copied().unwrap_or(0.0);
                    self.civ_stability[i] = if pop > 0.01 { (0.55 + 0.25 * dev).clamp(0.0, 1.0) } else { 0.0 };
                    self.civ_infra[i] = (dev * 0.65).clamp(0.0, 1.0);
                    self.urban[i] = if is_ocean { 0.0 } else { (dev * 0.12 + pop / 4000.0).clamp(0.0, 0.8) };
                    self.ozone_col[i] = ozone_f;
                    self.soil_microbe[i] = if is_ocean { 0.0 } else { 0.55 };
                    if is_ocean {
                        let base_op = self.ocean_p.get(i).copied().unwrap_or(0.4).clamp(0.0, OCEAN_P_CAP);
                        let base_of = self.ocean_fe.get(i).copied().unwrap_or(0.4).clamp(0.0, OCEAN_FE_CAP);
                        let off = i * l_o;
                        for k in 0..l_o {
                            let df = k as f32 / (l_o - 1) as f32;
                            self.ocean_p_col[off + k] = (base_op * (0.55 + 0.45 * df)).clamp(0.0, OCEAN_P_CAP);
                            self.ocean_fe_col[off + k] = (base_of * (1.0 - 0.55 * df)).clamp(0.0, OCEAN_FE_CAP);
                        }
                        self.ocean_clathrate[i] = if cold_total > 0.0 {
                            (clath_total * cold_w[i] / cold_total) as f32
                        } else { 0.0 };
                        let bd = self.biodiversity.get(i).copied().unwrap_or(0.4);
                        self.ocean_species[i] = (35.0 + 90.0 * bd).clamp(1.0, 300.0);
                    } else {
                        let bd = self.biodiversity.get(i).copied().unwrap_or(0.3);
                        self.land_species[i] = (18.0 + 85.0 * bd).clamp(1.0, 300.0);
                    }
                }
            }
            self.land_species_total = 0.0;
            self.ocean_species_total = 0.0;
            self.seafloor_weathering_gtc_yr = 0.0;
            self.wetland_methane_gtc_yr = 0.0;
            self.fishery_harvest_gtc_yr = 0.0;
            self.civ_energy_tw = 0.0;
            self.n2o_ppb = 270.0;
            self.impact_winter = 0.0;
            self.catastrophe_count = 0;
            self.catastrophe_cooldown = 0;
            self.geo_solar = 0.0;
            self.geo_fertilize = 0.0;
            self.geo_drawdown = 0.0;
            let _ = coslat_i;
        }
        if self.civ_wealth.len() != n || self.precip_conv.len() != n || self.ice_basal_melt.len() != n
            || self.flood_extent.len() != n || self.soil_salinity.len() != n
            || self.land_species_age.len() != n || self.ocean_species_age.len() != n
            || self.litho_strength.len() != n || self.toxicity.len() != n
        {
            self.civ_wealth = vec![0.0f32; n];
            self.civ_pollution = vec![0.0f32; n];
            self.civ_unrest = vec![0.0f32; n];
            self.precip_conv = vec![0.0f32; n];
            self.precip_large = vec![0.0f32; n];
            self.ice_basal_melt = vec![0.0f32; n];
            self.snow_albedo = vec![0.0f32; n];
            self.flood_extent = vec![0.0f32; n];
            self.soil_salinity = vec![0.0f32; n];
            self.land_species_age = vec![0.0f32; n];
            self.ocean_species_age = vec![0.0f32; n];
            self.litho_strength = vec![0.0f32; n];
            self.toxicity = vec![0.0f32; n];
            for i in 0..n {
                let is_ocean = self.ocean[i] == 1;
                self.litho_strength[i] = (self.crust_thick.get(i).copied().unwrap_or(30.0) / 35.0).clamp(0.4, 1.8);
                if is_ocean {
                    self.snow_albedo[i] = 0.68;
                    self.ocean_species_age[i] = 12.0 + 20.0 * self.biodiversity.get(i).copied().unwrap_or(0.4);
                } else {
                    let dev = self.civ_dev.get(i).copied().unwrap_or(0.0);
                    let pop = self.population.get(i).copied().unwrap_or(0.0);
                    self.civ_wealth[i] = (0.15 + 0.55 * dev) * (1.0 + pop / 20.0).ln();
                    self.civ_pollution[i] = 0.0;
                    self.civ_unrest[i] = 0.15;
                    self.snow_albedo[i] = 0.78;
                    self.flood_extent[i] = (self.flood_depth.get(i).copied().unwrap_or(0.0) / 1.5).clamp(0.0, 1.0);
                    self.soil_salinity[i] = 0.05;
                    self.land_species_age[i] = 12.0 + 24.0 * self.biodiversity.get(i).copied().unwrap_or(0.3);
                    self.litho_strength[i] = (self.crust_thick.get(i).copied().unwrap_or(30.0) / 35.0)
                        .clamp(0.4, 1.8);
                }
                self.toxicity[i] = 0.0;
            }
            self.precip_conv = self.precip.clone();
            self.precip_large = vec![0.0f32; n];
            if !self.scenario.is_empty() {
                // preserve existing scenario name
            } else {
                self.scenario = "custom".into();
            }
            self.civ_tax = self.civ_tax.clamp(0.0, 1.0);
            self.civ_green = self.civ_green.clamp(0.0, 1.0);
            self.civ_fisheries = self.civ_fisheries.clamp(0.0, 1.0);
        }
        // Atmosphere-derived column water and cloud mean (M12 coupling).
        if self.atm_layout_ok() && self.wv.len() == n && self.cloud.len() == n && self.atm_q.len() == n * ATM_LAYERS {
            let al = ATM_LAYERS;
            let dsigma = atm_dsigma();
            for i in 0..n {
                let ps = atm_surface_pressure_hpa(self.elev[i]);
                let off = i * al;
                let mut col = 0.0f32;
                let mut cl = 0.0f32;
                let mut ws = 0.0f32;
                for k in 0..al {
                    col += self.atm_q[off + k] * (ps * dsigma[k]) * 0.010194;
                    let ds = ATM_SIGMA_EDGE[k] - ATM_SIGMA_EDGE[k + 1];
                    cl += self.atm_cloud[off + k] * ds;
                    ws += ds;
                }
                self.wv[i] = col.clamp(0.0, 500.0);
                self.cloud[i] = (cl / ws.max(1e-6)).clamp(0.0, 1.0);
            }
        }
    }

    /// Daily M19 orbital forcing, permafrost carbon/methane and glacial state.
    pub fn orbital_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.permafrost.len() != n || self.permafrost_c.len() != n {
            return;
        }
        let days = self.tick as f64 * 0.25;
        let tau = 2.0 * std::f64::consts::PI;
        self.orb_eccentricity = (0.025 + 0.020 * (tau * days / (ORB_ECC_PERIOD_YR as f64 * 365.25)).sin()) as f32;
        self.orb_obliquity_deg = (23.44 + 1.30 * (tau * days / (ORB_OBL_PERIOD_YR as f64 * 365.25)).sin()) as f32;
        self.orb_precession_rad = (0.55 * (tau * days / (ORB_PREC_PERIOD_YR as f64 * 365.25) + 0.7).sin()) as f32;
        let dt = dt_days.max(0.0);
        let out: Vec<(f32, f32, f32, f64)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    return (0.0, 0.0, self.soil_c_slow.get(i).copied().unwrap_or(0.0), 0.0);
                }
                let pf = self.permafrost[i].clamp(0.0, 1.0);
                let pc = self.permafrost_c[i].clamp(0.0, PERMAFROST_C_CAP);
                let t = self.temp[i];
                let target = ((0.5 - t) / 9.0).clamp(0.0, 1.0);
                let npf = (pf + (target - pf) * 0.006 * dt).clamp(0.0, 1.0);
                let mut npc = pc;
                let mut nslow = self.soil_c_slow.get(i).copied().unwrap_or(0.0);
                let mut rel = 0.0f64;
                if npf < pf && pf > 1e-4 {
                    let frac = ((pf - npf) / pf).clamp(0.0, 0.5);
                    let r = pc * frac;
                    npc = (pc - r).max(0.0);
                    rel = r as f64;
                } else if npf > pf {
                    let take = ((npf - pf) * 0.5 * nslow).min(3.0);
                    npc = (npc + take).min(PERMAFROST_C_CAP);
                    nslow = (nslow - take).max(0.0);
                }
                if npf <= 0.002 && npc > 0.0 {
                    rel += npc as f64;
                    npc = 0.0;
                }
                (npf, npc, nslow, rel)
            })
            .collect();
        let mut rel_kg = 0.0f64;
        for i in 0..n {
            if self.ocean[i] == 0 {
                self.permafrost[i] = out[i].0;
                self.permafrost_c[i] = out[i].1;
                if i < self.soil_c_slow.len() {
                    self.soil_c_slow[i] = out[i].2;
                }
                rel_kg += out[i].3;
            } else {
                self.permafrost[i] = 0.0;
                self.permafrost_c[i] = 0.0;
            }
        }
        let wet_mean = self.wetland.iter().map(|&v| v as f64).sum::<f64>() / n.max(1) as f64;
        let rel_gt = (rel_kg / 1.0e12).max(0.0);
        let cur = self.methane_ppb as f64;
        let d_ch4 = dt as f64 * (4.0 * wet_mean + 0.25 * self.wetland_methane_gtc_yr as f64
            + 35.0 * rel_gt.min(20.0) - 0.0015 * (cur - 650.0));
        self.methane_ppb = (cur + d_ch4).clamp(300.0, 4000.0) as f32;
        if rel_kg > 0.0 {
            let dppm = rel_kg / 1.0e12 / CO2_PER_PPM_GT as f64;
            self.co2_ppm = ((self.co2_ppm as f64 + dppm) as f32).clamp(50.0, 5000.0);
        }
        let coslat = row_coslat(self.ny);
        let (mut la, mut ic) = (0.0f64, 0.0f64);
        for y in 0..self.ny {
            let w = coslat[y] as f64;
            let base = y * self.nx;
            for x in 0..self.nx {
                let i = base + x;
                if self.ocean[i] == 0 {
                    la += w;
                    if self.ice_thick.get(i).copied().unwrap_or(0.0) > 50.0 {
                        ic += w;
                    }
                }
            }
        }
        let frac = if la > 0.0 { ic / la } else { 0.0 };
        let old_state = self.glacial_state;
        let new_state = if old_state == 0 && frac > 0.08 {
            1
        } else if old_state == 1 && frac > 0.18 {
            2
        } else if old_state >= 1 && frac < 0.04 {
            0
        } else {
            old_state
        };
        self.glacial_state = new_state;
        if new_state != old_state {
            let label = match new_state {
                0 => "interglacial — land ice retreating",
                1 => "glacial advance — ice sheets growing",
                _ => "glacial maximum — extensive land ice",
            };
            self.add_event(
                EventKind::Climate,
                format!(
                    "Glacial cycle · {} · land ice {:.1}% · obliquity {:.1}° · CH₄ {:.0} ppb",
                    label, frac * 100.0, self.orb_obliquity_deg, self.methane_ppb
                ),
            );
        }
    }

    /// Daily ecosystem-evolution step: plant functional type competition,
    /// trait selection/dispersal/mutation on land, and marine plankton guild
    /// selection (diatoms/calcifiers/flagellates/N-fixers). Guild and PFT
    /// fractions stay normalised; environment filters drive community turnover.
    pub fn ecosystem_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.pft.len() != n * N_PFT || self.plant_heat.len() != n
            || self.plant_cold.len() != n || self.plankton_guild.len() != n * N_GUILD
        {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dt = dt_days.max(0.0);
        let day = self.tick / TICKS_PER_DAY;
        let seed = self.seed;
        let pft_opt: [(f32, f32, f32, f32); N_PFT] = [
            (27.0, 8.0, 0.80, 0.35),
            (14.0, 9.0, 0.65, 0.35),
            (4.0, 10.0, 0.55, 0.35),
            (24.0, 10.0, 0.35, 0.30),
            (-2.0, 12.0, 0.35, 0.30),
            (27.0, 10.0, 0.12, 0.20),
        ];
        let land_out: Vec<[f32; N_PFT + 2]> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    return [0.0f32; N_PFT + 2];
                }
                let t = self.temp[i];
                let sf = ((self.soil[i] / SOIL_CAP_MM)
                    + 0.30 * self.wetland.get(i).copied().unwrap_or(0.0))
                .clamp(0.0, 1.0);
                let sn = self.soil_n.get(i).copied().unwrap_or(2.0).clamp(0.05, 12.0);
                let fn_f = (sn / (sn + 0.35)).clamp(0.2, 1.0);
                let sp = self.soil_p.get(i).copied().unwrap_or(0.35).clamp(0.05, SOIL_P_CAP);
                let fp_f = (sp / (sp + 0.08)).clamp(0.25, 1.0);
                let co2f = (1.0 + 0.35 * (self.co2_ppm as f64 / 280.0).ln()).clamp(0.7, 1.8) as f32;
                let fire_i = self.fire.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let ice_i = self.ice_thick.get(i).copied().unwrap_or(0.0);
                let mut w = [0.0f32; N_PFT];
                let mut wsum = 1e-6;
                for p in 0..N_PFT {
                    let (to, ts, wo, ws) = pft_opt[p];
                    // Fire selects for C4 grass/desert ephemerals; ice suppresses all.
                    let gt = (-((t - to) / ts).powi(2)).exp();
                    let gw = (-((sf - wo) / ws).powi(2)).exp();
                    let mut val = gt * gw * fn_f * fp_f * co2f;
                    if p == 3 && fire_i > 0.1 { val *= 1.6; }
                    if p == 5 && sf < 0.15 { val *= 1.8; }
                    w[p] = val.max(1e-5);
                    wsum += w[p];
                }
                for p in 0..N_PFT { w[p] /= wsum; }
                let base = i * N_PFT;
                let mut cur = [0.0f32; N_PFT];
                let mut csum = 0.0f32;
                for p in 0..N_PFT { cur[p] = self.pft[base + p].max(0.0); csum += cur[p]; }
                let mut nb = [0.0f32; N_PFT];
                let x = i % nx;
                let y = i / nx;
                let mut nb_h = 0.0f32;
                let mut nb_c = 0.0f32;
                let mut nb_tn = 0.0f32;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    if j == i || self.ocean[j] == 1 { continue; }
                    for p in 0..N_PFT { nb[p] += self.pft[j * N_PFT + p]; }
                    nb_h += self.plant_heat[j];
                    nb_c += self.plant_cold[j];
                    nb_tn += 1.0;
                }
                if nb_tn > 0.0 {
                    for p in 0..N_PFT { nb[p] /= nb_tn; }
                    nb_h /= nb_tn;
                    nb_c /= nb_tn;
                } else {
                    nb = w;
                    nb_h = self.plant_heat[i];
                    nb_c = self.plant_cold[i];
                }
                let mut newf = [0.0f32; N_PFT];
                let mut nsum = 1e-6f32;
                let veg = self.veg[i];
                let veg_ok = veg > 0.02 && ice_i < 1.0 && fire_i < 0.6;
                for p in 0..N_PFT {
                    let mut f = if csum > 1e-4 && veg_ok { cur[p] / csum } else { w[p] };
                    if veg_ok {
                        f += dt * (0.055 * (w[p] - f) + 0.035 * (nb[p] - f));
                    } else {
                        f = 0.25 * f + 0.75 * nb[p] + 0.2 * (w[p] - nb[p]);
                    }
                    let h = hash_cell(seed, i, 0xE0C1 ^ day.wrapping_mul(13) ^ p as u64);
                    f += (h - 0.5) * 0.002 * dt;
                    newf[p] = f.max(0.0);
                    nsum += newf[p];
                }
                for p in 0..N_PFT { newf[p] /= nsum; }
                let opt_h = ((t + 5.0) / 35.0 + 0.22 * (1.0 - sf)).clamp(0.02, 0.98);
                let opt_c = ((12.0 - t) / 35.0).clamp(0.02, 0.98);
                let mut heat = self.plant_heat[i];
                let mut cold = self.plant_cold[i];
                if veg_ok {
                    heat += dt * (0.015 * (opt_h - heat) + 0.03 * (nb_h - heat));
                    cold += dt * (0.015 * (opt_c - cold) + 0.03 * (nb_c - cold));
                } else {
                    heat = 0.2 * heat + 0.8 * opt_h;
                    cold = 0.2 * cold + 0.8 * opt_c;
                }
                let hh = hash_cell(seed, i, 0xE0C2 ^ day.wrapping_mul(7));
                let hc = hash_cell(seed, i, 0xE0C3 ^ day.wrapping_mul(11));
                heat = (heat + (hh - 0.5) * 0.0015 * dt).clamp(0.0, 1.0);
                cold = (cold + (hc - 0.5) * 0.0015 * dt).clamp(0.0, 1.0);
                let mut out = [0.0f32; N_PFT + 2];
                for p in 0..N_PFT { out[p] = newf[p]; }
                out[N_PFT] = heat;
                out[N_PFT + 1] = cold;
                out
            })
            .collect();
        let guild_out: Vec<[f32; N_GUILD]> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return [0.0f32; N_GUILD];
                }
                let t = self.temp[i];
                let nut = self.ocean_nutr.get(i).copied().unwrap_or(0.5).clamp(0.0, 10.0);
                let om = self.ocean_omega.get(i).copied().unwrap_or(3.0).max(0.0);
                let tf = ((t + 2.0) / 25.0).clamp(0.05, 1.0);
                let icef = 1.0 - 0.85 * self.ice.get(i).copied().unwrap_or(0.0);
                let fit = [
                    (nut / (nut + 0.30)) * (1.15 * (0.45 + 0.55 * tf)) * icef,
                    (nut / (nut + 0.35)) * (om / (om + 1.2)) * (0.9 * (0.35 + 0.65 * tf)) * icef,
                    (nut / (nut + 0.15)) * (0.85 * (0.45 + 0.55 * tf)) * icef,
                    (0.35 + 0.65 * (1.0 - (nut / (nut + 0.30)))) * ((t - 15.0) / 15.0).clamp(0.0, 1.0) * 0.9 * icef,
                ];
                let fsum: f32 = fit.iter().sum::<f32>().max(1e-6);
                let x = i % nx;
                let y = i / nx;
                let base = i * N_GUILD;
                let mut cur = [0.0f32; N_GUILD];
                let mut csum = 0.0f32;
                for g in 0..N_GUILD { cur[g] = self.plankton_guild[base + g].max(0.0); csum += cur[g]; }
                let mut nb = [0.0f32; N_GUILD];
                let mut nbn = 0.0f32;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    if j == i || self.ocean[j] == 0 { continue; }
                    for g in 0..N_GUILD { nb[g] += self.plankton_guild[j * N_GUILD + g]; }
                    nbn += 1.0;
                }
                if nbn > 0.0 {
                    for g in 0..N_GUILD { nb[g] /= nbn; }
                } else {
                    nb = [fit[0] / fsum, fit[1] / fsum, fit[2] / fsum, fit[3] / fsum];
                }
                let mut out = [0.0f32; N_GUILD];
                let mut osum = 1e-6f32;
                for g in 0..N_GUILD {
                    let f = if csum > 1e-4 { cur[g] / csum } else { fit[g] / fsum };
                    let mut nf = f + dt * (0.07 * (fit[g] / fsum - f) + 0.03 * (nb[g] - f));
                    let h = hash_cell(seed, i, 0x6A11 ^ day.wrapping_mul(17) ^ g as u64);
                    nf += (h - 0.5) * 0.002 * dt;
                    out[g] = nf.max(0.0);
                    osum += out[g];
                }
                for g in 0..N_GUILD { out[g] /= osum; }
                out
            })
            .collect();
        for i in 0..n {
            if self.ocean[i] == 0 {
                for p in 0..N_PFT {
                    self.pft[i * N_PFT + p] = land_out[i][p];
                }
                self.plant_heat[i] = land_out[i][N_PFT];
                self.plant_cold[i] = land_out[i][N_PFT + 1];
            } else {
                for p in 0..N_PFT {
                    self.pft[i * N_PFT + p] = 0.0;
                }
                self.plant_heat[i] = 0.0;
                self.plant_cold[i] = 0.0;
            }
            if self.ocean[i] == 1 {
                for g in 0..N_GUILD {
                    self.plankton_guild[i * N_GUILD + g] = guild_out[i][g];
                }
            } else {
                for g in 0..N_GUILD {
                    self.plankton_guild[i * N_GUILD + g] = 0.0;
                }
            }
        }
    }

    /// Daily surface carbonate system / acidification step: air-sea CO2
    /// exchange, river + weathering alkalinity, biological/calcifier drawdown,
    /// carbonate burial, and real pH / aragonite saturation from DIC + Alk.
    pub fn carbonate_step(&mut self, dt_days: f32) -> f64 {
        let n = self.n();
        let l = OCEAN_LAYERS;
        if self.ocean_dic.len() != n || self.ocean_alk.len() != n || self.ocean_omega.len() != n {
            return 0.0;
        }
        if self.ocean_dic_col.len() != n * l || self.ocean_alk_col.len() != n * l
            || self.ocean_carb_sed.len() != n
        {
            self.init_extensions();
        }
        let have_cols = self.ocean_dic_col.len() == n * l && self.ocean_alk_col.len() == n * l
            && self.ocean_carb_sed.len() == n;
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let dt = dt_days.max(0.0);
        let co2 = self.co2_ppm;
        let have_sal = self.ocean_layout_ok();
        let have_export = self.ocean_export_n.len() == n;
        let to_kg_c = 0.0004305f32; // kg C/m^2 per umol/kg in the mixed layer
        let out: Vec<(f32, f32, f32, f32, f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                }
                let x = i % nx;
                let y = i / nx;
                let mut qsum = 0.0f64;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    if self.ocean[j] == 0 {
                        qsum += self.discharge[j].max(0.0) as f64;
                    }
                }
                let sal = if have_sal { self.ocean_s[i * l].clamp(5.0, 42.0) } else { 35.0 };
                let t = self.temp[i];
                let off = i * l;
                let dic = if have_cols {
                    self.ocean_dic_col[off].clamp(1400.0, 3400.0)
                } else {
                    self.ocean_dic[i].clamp(1400.0, 3200.0)
                };
                let alk = if have_cols {
                    self.ocean_alk_col[off].clamp(1500.0, 3200.0)
                } else {
                    self.ocean_alk[i].clamp(1500.0, 3000.0)
                };
                let (_, omega, _, pco2) = carbonate_surface(dic, alk, t, sal);
                let river_alk = ((qsum * 0.0002 * dt as f64) as f32).clamp(0.0, 1.0);
                let d_alk_weather = (0.0015 + river_alk) * dt;
                let d_dic_as = (0.010 * (co2 - pco2)).clamp(-5.0, 5.0) * dt;
                let export_c = if have_export { self.ocean_export_n[i].max(0.0) * 0.0792 } else { 0.0 };
                let d_dic_bio = -(export_c * 2.32) * dt;
                let cf = self.plankton_guild.get(i * N_GUILD + 1).copied().unwrap_or(0.2).clamp(0.0, 1.0);
                let calc_share = (0.20 * cf * (omega / 2.5).clamp(0.1, 1.5)).clamp(0.005, 0.30);
                let calc_dic = calc_share * d_dic_bio;
                let d_alk_calc = 2.0 * calc_dic;
                let alk_b = -(0.0030 * (omega / 3.0).clamp(0.2, 2.0)) * dt;
                let dic_b = 0.5 * alk_b;
                let mut new_dic = dic + d_dic_as + d_dic_bio + calc_dic + dic_b;
                let mut new_alk = alk + d_alk_weather + d_alk_calc + alk_b;
                // Carbonate sediment diagenesis: calcifier rain adds carbonate
                // sediment; undersaturated water dissolves it back into DIC/Alk,
                // supersaturated water buries a slow fraction.
                let sed0 = self.ocean_carb_sed.get(i).copied().unwrap_or(0.0).clamp(0.0, CARB_SED_CAP);
                let rain_c = (-calc_dic).max(0.0) * 0.35 * to_kg_c;
                let mut sed = (sed0 + rain_c).clamp(0.0, CARB_SED_CAP);
                let mut buried_kg = (-dic_b).max(0.0) * to_kg_c;
                if omega < 1.5 {
                    let diss_frac = ((1.5 - omega) / 1.5).clamp(0.0, 1.0) * 0.0025 * dt;
                    let diss_kg = (sed * diss_frac).min(sed);
                    sed -= diss_kg;
                    let d_umol = diss_kg / to_kg_c;
                    new_dic += d_umol;
                    new_alk += 2.0 * d_umol;
                } else {
                    let bury_frac = ((omega - 1.5) / 2.0).clamp(0.0, 1.0) * 0.00015 * dt;
                    let sb = sed * bury_frac;
                    sed -= sb;
                    buried_kg += sb;
                }
                new_dic = new_dic.clamp(1400.0, 3400.0);
                new_alk = new_alk.clamp(1500.0, 3200.0);
                let (ph2, omega2, _, _) = carbonate_surface(new_dic, new_alk, t, sal);
                (new_dic, new_alk, omega2, ph2, buried_kg, sed)
            })
            .collect();
        let mut burial_kg = 0.0f64;
        let mut sed_buried_kg = 0.0f64;
        for i in 0..n {
            if self.ocean[i] == 1 {
                let o = out[i];
                let off = i * l;
                if have_cols {
                    self.ocean_dic_col[off] = o.0;
                    self.ocean_alk_col[off] = o.1;
                    self.ocean_carb_sed[i] = o.5.clamp(0.0, CARB_SED_CAP);
                }
                self.ocean_dic[i] = o.0.clamp(1400.0, 3200.0);
                self.ocean_alk[i] = o.1.clamp(1500.0, 3000.0);
                self.ocean_omega[i] = o.2.clamp(0.0, 20.0);
                if self.ocean_ph.len() == n {
                    self.ocean_ph[i] = o.3.clamp(7.3, 8.5);
                }
                let area = areas[i / nx];
                burial_kg += (o.4.max(0.0) as f64) * area;
                sed_buried_kg += (o.4.max(0.0) as f64) * area;
            } else {
                if have_cols {
                    let off = i * l;
                    for k in 0..l {
                        self.ocean_dic_col[off + k] = 0.0;
                        self.ocean_alk_col[off + k] = 0.0;
                    }
                    self.ocean_carb_sed[i] = 0.0;
                }
                self.ocean_dic[i] = 0.0;
                self.ocean_alk[i] = 0.0;
                self.ocean_omega[i] = 0.0;
                if self.ocean_ph.len() == n {
                    self.ocean_ph[i] = 0.0;
                }
            }
        }
        if sed_buried_kg > 0.0 {
            self.carbonate_sediment_gt += (sed_buried_kg / 1.0e12) as f32;
        }
        let factor = 365.25 / (dt.max(1e-6) as f64 * 1.0e12);
        self.carbonate_burial_gtc_yr = (burial_kg * factor) as f32;
        self.carbonate_burial_gtc_yr as f64
    }

    /// Daily methane-clathrate reservoir step (M22): cold deep water
    /// stabilises a large clathrate carbon pool while deep warming dissociates
    /// it, releasing methane (and a small oxidised CO2 fraction).
    pub fn clathrate_step(&mut self, dt_days: f32) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        let dt = dt_days.max(0.0);
        if !self.ocean_layout_ok() {
            return;
        }
        if !(self.clathrate_gtc.is_finite() && self.clathrate_gtc > 0.0) {
            self.clathrate_gtc = CLATHRATE_INIT_GTC;
        }
        let coslat = row_coslat(self.ny);
        let (mut sum, mut wsum) = (0.0f64, 0.0f64);
        for y in 0..self.ny {
            let wt = coslat[y] as f64;
            for x in 0..self.nx {
                let i = y * self.nx + x;
                if self.ocean[i] == 1 {
                    for k in 6..l {
                        let t = self.ocean_t[i * (l - 1) + (k - 1)] as f64;
                        sum += wt * t;
                        wsum += wt;
                    }
                }
            }
        }
        let tdeep = if wsum > 0.0 { (sum / wsum) as f32 } else { 4.0 };
        let target = (3200.0 * ((6.0 - tdeep) / 10.0).clamp(0.05, 1.0)).clamp(200.0, 4000.0);
        let alpha = (0.00002 * dt as f64).min(0.01) as f32;
        let delta = (target - self.clathrate_gtc) * alpha;
        let mut release = 0.0f32;
        if delta < 0.0 {
            release = -delta;
            self.methane_ppb = (self.methane_ppb + release * 10.0).clamp(300.0, 4000.0);
            self.co2_ppm = ((self.co2_ppm as f64 + release as f64 * 0.03 / CO2_PER_PPM_GT as f64) as f32)
                .clamp(50.0, 5000.0);
        }
        self.clathrate_gtc = (self.clathrate_gtc + delta).clamp(100.0, 8000.0);
        self.clathrate_release_gtc_yr = if dt > 0.0 { release * 365.25 / dt } else { 0.0 };
        // M33 spatial clathrate distribution weighted by cold deep water.
        if self.ocean_clathrate.len() == n && self.ocean_layout_ok() {
            let dsin = row_dsin(self.ny);
            let mut wsum = 0.0f64;
            let mut wts = vec![0.0f64; n];
            for i in 0..n {
                if self.ocean[i] == 1 {
                    let deep = self.ocean_t[i * (l - 1) + (l - 2)].clamp(-2.0, 30.0);
                    let cw = ((5.5 - deep) / 6.0).clamp(0.02, 1.0) as f64;
                    let area = row_area_m2(i / self.nx, self.nx, self.ny, &dsin);
                    wts[i] = cw * area;
                    wsum += wts[i];
                }
            }
            let total = self.clathrate_gtc as f64;
            for i in 0..n {
                self.ocean_clathrate[i] = if wsum > 0.0 && self.ocean[i] == 1 {
                    (total * wts[i] / wsum) as f32
                } else { 0.0 };
            }
        }
        let _ = n;
    }

    /// Daily terrestrial fauna (herbivores/predators), grazing of vegetation,
    /// fire/ice mortality and biodiversity index for land and ocean cells.
    pub fn fauna_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.herbivore.len() != n || self.predator.len() != n || self.biodiversity.len() != n {
            return;
        }
        let dt = dt_days.max(0.0);
        let day = self.tick / TICKS_PER_DAY;
        let seed = self.seed;
        let have_beh = self.herb_juv.len() == n && self.pred_juv.len() == n
            && self.herb_trait.len() == n && self.pred_trait.len() == n;
        let out: Vec<(f32, f32, f32, f32, f32, f32, f32, f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    let pl = self.plankton.get(i).copied().unwrap_or(0.0);
                    let fi = self.fish.get(i).copied().unwrap_or(0.0);
                    let ft = self.fish_top.get(i).copied().unwrap_or(0.0);
                    let o2 = self.ocean_o2.get(i).copied().unwrap_or(10.0);
                    let om = self.ocean_omega.get(i).copied().unwrap_or(3.0);
                    let mut ent = 0.0f32;
                    if self.plankton_guild.len() == n * N_GUILD {
                        for g in 0..N_GUILD {
                            let fg = self.plankton_guild[i * N_GUILD + g];
                            if fg > 1e-4 { ent -= fg * fg.ln(); }
                        }
                    }
                    let gdiv = (ent / (N_GUILD as f32).ln()).clamp(0.0, 1.0);
                    let bd = (0.11
                        + 0.25 * fi / (fi + 0.5)
                        + 0.16 * ft / (ft + 0.15)
                        + 0.18 * pl / (pl + 1.5)
                        + 0.11 * (o2 / 10.0).clamp(0.0, 1.0)
                        + 0.05 * (om / 3.0).clamp(0.0, 1.0)
                        + 0.14 * gdiv)
                    .clamp(0.0, 1.0);
                    return (self.veg[i], 0.0, 0.0, self.soil_c_fast[i], bd, 0.0, 0.0, 0.0, 0.0);
                }
                let t = self.temp[i];
                let tf = ((t + 10.0) / 28.0).clamp(0.0, 1.0) * ((46.0 - t) / 18.0).clamp(0.0, 1.0);
                let fire_i = self.fire.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let land_ice = self.ice_thick.get(i).copied().unwrap_or(0.0);
                let ice_f = if land_ice > 1.0 { 0.0 } else { 1.0 };
                let fire_f = (1.0 - 0.65 * fire_i).max(0.15);
                let veg = self.veg[i].max(0.0);
                let h = self.herbivore[i].clamp(0.0, 3.0);
                let p = self.predator[i].clamp(0.0, 1.5);
                let hj0 = if have_beh { self.herb_juv[i].clamp(0.0, 3.0) } else { 0.0 };
                let pj0 = if have_beh { self.pred_juv[i].clamp(0.0, 1.5) } else { 0.0 };
                let ht0 = if have_beh { self.herb_trait[i].clamp(0.0, 1.0) } else { 0.5 };
                let pt0 = if have_beh { self.pred_trait[i].clamp(0.0, 1.0) } else { 0.5 };
                let graze = (0.010 * h * dt).min(veg * 0.25);
                let veg_after = (veg - graze).max(0.0);
                let h_cap = 0.12 * veg_after;
                let pred_eat = (0.004 * p * dt).min(h);
                let (h_new, hj_new) = if tf > 0.05 && ice_f > 0.0 {
                    let g = 0.035 * h * (1.0 - (h + 0.4 * hj0) / h_cap.max(0.008)).clamp(-1.0, 1.0)
                        * tf * fire_f * dt;
                    let g_juv = 0.35 * g.max(0.0);
                    let g_adult = g - g_juv;
                    let mature = (0.065 * hj0 * dt).min(hj0);
                    let hj = (hj0 + g_juv - mature - 0.012 * hj0 * dt).clamp(0.0, 3.0);
                    let hn = (h + g_adult + mature - 0.012 * h * dt - pred_eat).clamp(0.0, 3.0);
                    (hn * ice_f, hj * ice_f)
                } else {
                    ( ((h - 0.02 * h * dt - pred_eat).clamp(0.0, 3.0)) * ice_f,
                      ((hj0 - 0.02 * hj0 * dt).clamp(0.0, 3.0)) * ice_f )
                };
                let p_cap = 0.08 * h_new;
                let (p_new, pj_new) = if tf > 0.05 && ice_f > 0.0 {
                    let g = 0.025 * p * (1.0 - (p + 0.4 * pj0) / p_cap.max(0.004)).clamp(-1.0, 1.0)
                        * tf * fire_f * dt;
                    let g_juv = 0.35 * g.max(0.0);
                    let g_adult = g - g_juv;
                    let mature = (0.055 * pj0 * dt).min(pj0);
                    let pj = (pj0 + g_juv - mature - 0.014 * pj0 * dt).clamp(0.0, 1.5);
                    let pn = (p + g_adult + mature - 0.010 * p * dt).clamp(0.0, 1.5);
                    (pn * ice_f, pj * ice_f)
                } else {
                    ( ((p - 0.02 * p * dt).clamp(0.0, 1.5)) * ice_f,
                      ((pj0 - 0.02 * pj0 * dt).clamp(0.0, 1.5)) * ice_f )
                };
                let h_opt = ((t + 5.0) / 35.0).clamp(0.0, 1.0);
                let p_opt = ((t + 8.0) / 35.0).clamp(0.0, 1.0);
                let hh = hash_cell(seed, i, 0xA11 ^ day.wrapping_mul(5));
                let ph = hash_cell(seed, i, 0xA12 ^ day.wrapping_mul(9));
                let ht_new = (ht0 + dt * (0.020 * (h_opt - ht0)) + (hh - 0.5) * 0.002 * dt).clamp(0.0, 1.0);
                let pt_new = (pt0 + dt * (0.018 * (p_opt - pt0)) + (ph - 0.5) * 0.002 * dt).clamp(0.0, 1.0);
                let soil_new = (self.soil_c_fast[i] + 0.5 * graze).min(SOIL_C_FAST_CAP);
                let h_norm = ((h_new + 0.5 * hj_new) / (h_cap.max(0.05) + 0.02)).clamp(0.0, 1.0);
                let p_norm = ((p_new + 0.5 * pj_new) / (p_cap.max(0.02) + 0.01)).clamp(0.0, 1.0);
                let soilfrac = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
                let wet = self.wetland.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let mut ent = 0.0f32;
                if self.pft.len() == n * N_PFT {
                    for p in 0..N_PFT {
                        let fp = self.pft[i * N_PFT + p];
                        if fp > 1e-4 { ent -= fp * fp.ln(); }
                    }
                }
                let pdiv = (ent / (N_PFT as f32).ln()).clamp(0.0, 1.0);
                let trait_ok = if self.plant_heat.len() == n {
                    let opt_h = ((t + 5.0) / 35.0).clamp(0.0, 1.0);
                    let opt_c = ((12.0 - t) / 35.0).clamp(0.0, 1.0);
                    let dh = self.plant_heat[i] - opt_h;
                    let dc = self.plant_cold[i] - opt_c;
                    (1.0 - 0.6 * (dh * dh + dc * dc)).clamp(0.0, 1.0)
                } else { 0.5 };
                let animal_ok = if have_beh {
                    let dh = ht_new - h_opt;
                    let dp = pt_new - p_opt;
                    (1.0 - 0.35 * (dh * dh + dp * dp)).clamp(0.0, 1.0)
                } else { 0.5 };
                let bd = ((0.07
                    + 0.23 * (veg_after / 8.0).clamp(0.0, 1.0)
                    + 0.17 * h_norm
                    + 0.11 * p_norm
                    + 0.06 * soilfrac
                    + 0.05 * wet
                    + 0.16 * pdiv
                    + 0.07 * trait_ok
                    + 0.08 * animal_ok)
                    * (1.0 - 0.5 * fire_i)
                    * if land_ice > 1.0 { 0.05 } else { 1.0 })
                .clamp(0.0, 1.0);
                (veg_after, h_new, p_new, soil_new, bd, hj_new, pj_new, ht_new, pt_new)
            })
            .collect();
        for i in 0..n {
            let o = out[i];
            self.veg[i] = o.0;
            self.herbivore[i] = o.1;
            self.predator[i] = o.2;
            self.soil_c_fast[i] = o.3;
            self.biodiversity[i] = o.4;
            if have_beh {
                self.herb_juv[i] = o.5;
                self.pred_juv[i] = o.6;
                self.herb_trait[i] = o.7;
                self.pred_trait[i] = o.8;
            }
        }
    }

    /// Daily M24 animal migration & dispersal step: land herbivores move up
    /// vegetation/thermal gradients while avoiding predators, predators track
    /// herbivore prey, and marine forage/apex fish track plankton/prey. Fluxes
    /// are conservative edge fluxes; animal traits mix between connected land
    /// neighbours (ocean/ice barriers fragment populations).
    pub fn fauna_migration_step(&mut self, dt_days: f32) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dt = dt_days.max(0.0);
        if dt <= 0.0 || self.herb_flux_x.len() != n || self.pred_flux_x.len() != n
            || self.fish_flux_x.len() != n || self.fish_top.len() != n || self.fish_juv.len() != n
        {
            return;
        }
        let mut attr_h = vec![0.0f32; n];
        let mut attr_p = vec![0.0f32; n];
        let mut attr_f = vec![0.0f32; n];
        let mut attr_ft = vec![0.0f32; n];
        for i in 0..n {
            if self.ocean[i] == 0 {
                let veg = self.veg[i].max(0.0);
                let snow_f = (self.snow[i] / 25.0).clamp(0.0, 1.0);
                let fire_i = self.fire.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let p = self.predator[i].max(0.0);
                let h_tot = self.herbivore[i].max(0.0) + 0.5 * self.herb_juv.get(i).copied().unwrap_or(0.0);
                let ice_pen = if self.ice_thick.get(i).copied().unwrap_or(0.0) > 1.0 { 0.4 } else { 1.0 };
                attr_h[i] = ((veg / (veg + 1.0)).clamp(0.0, 1.0) * (1.0 - 0.55 * snow_f)
                    * (1.0 - 0.35 * fire_i) - 0.24 * (p / (p + 0.12))) * ice_pen;
                attr_p[i] = (h_tot / (h_tot + 0.30)).clamp(0.0, 1.0) * ice_pen - 0.05 * (p / (p + 0.4));
            } else {
                let pl = self.plankton.get(i).copied().unwrap_or(0.0).max(0.0);
                let fi = self.fish[i].max(0.0);
                let ft = self.fish_top[i].max(0.0);
                attr_f[i] = (pl / (pl + 4.0)).clamp(0.0, 1.0)
                    - 0.12 * (fi / (fi + 8.0)) - 0.15 * (ft / (ft + 0.5));
                attr_ft[i] = (fi / (fi + 2.0)).clamp(0.0, 1.0) - 0.10 * (ft / (ft + 0.6));
            }
        }
        let mut fxh = vec![0.0f32; n];
        let mut fyh = vec![0.0f32; n];
        let mut fxp = vec![0.0f32; n];
        let mut fyp = vec![0.0f32; n];
        let mut fxf = vec![0.0f32; n];
        let mut fyf = vec![0.0f32; n];
        let mut fxft = vec![0.0f32; n];
        let mut fyft = vec![0.0f32; n];
        let k_h = 0.050 * dt;
        let k_p = 0.042 * dt;
        let k_f = 0.022 * dt;
        let k_ft = 0.028 * dt;
        let edge = |bi: f32, bj: f32, ai: f32, aj: f32, k: f32| -> f32 {
            let f = k * (aj - ai).clamp(-1.0, 1.0) * 0.5 * (bi + bj);
            f.clamp(-bj.max(0.0), bi.max(0.0))
        };
        for y in 0..ny {
            for x in 0..nx {
                let i = y * nx + x;
                let je = y * nx + (x + 1) % nx;
                if self.ocean[i] == 0 && self.ocean[je] == 0 {
                    fxh[i] = edge(self.herbivore[i].max(0.0), self.herbivore[je].max(0.0), attr_h[i], attr_h[je], k_h);
                    fxp[i] = edge(self.predator[i].max(0.0), self.predator[je].max(0.0), attr_p[i], attr_p[je], k_p);
                } else if self.ocean[i] == 1 && self.ocean[je] == 1 {
                    fxf[i] = edge(self.fish[i].max(0.0), self.fish[je].max(0.0), attr_f[i], attr_f[je], k_f);
                    fxft[i] = edge(self.fish_top[i].max(0.0), self.fish_top[je].max(0.0), attr_ft[i], attr_ft[je], k_ft);
                }
                if y > 0 {
                    let jn = (y - 1) * nx + x;
                    if self.ocean[i] == 0 && self.ocean[jn] == 0 {
                        fyh[i] = edge(self.herbivore[i].max(0.0), self.herbivore[jn].max(0.0), attr_h[i], attr_h[jn], k_h);
                        fyp[i] = edge(self.predator[i].max(0.0), self.predator[jn].max(0.0), attr_p[i], attr_p[jn], k_p);
                    } else if self.ocean[i] == 1 && self.ocean[jn] == 1 {
                        fyf[i] = edge(self.fish[i].max(0.0), self.fish[jn].max(0.0), attr_f[i], attr_f[jn], k_f);
                        fyft[i] = edge(self.fish_top[i].max(0.0), self.fish_top[jn].max(0.0), attr_ft[i], attr_ft[jn], k_ft);
                    }
                }
            }
        }
        let old_h = self.herbivore.clone();
        let old_p = self.predator.clone();
        let old_f = self.fish.clone();
        let old_ft = self.fish_top.clone();
        let new_h: Vec<f32> = (0..n).into_par_iter().map(|i| {
            if self.ocean[i] == 1 { return 0.0; }
            let x = i % nx; let y = i / nx;
            let jw = y * nx + (x + nx - 1) % nx;
            let js = if y + 1 < ny { (y + 1) * nx + x } else { i };
            let dh = fxh[jw] - fxh[i] + (if y + 1 < ny { fyh[js] } else { 0.0 }) - fyh[i];
            (old_h[i] + dh).clamp(0.0, 3.0)
        }).collect();
        let new_p: Vec<f32> = (0..n).into_par_iter().map(|i| {
            if self.ocean[i] == 1 { return 0.0; }
            let x = i % nx; let y = i / nx;
            let jw = y * nx + (x + nx - 1) % nx;
            let js = if y + 1 < ny { (y + 1) * nx + x } else { i };
            let dp = fxp[jw] - fxp[i] + (if y + 1 < ny { fyp[js] } else { 0.0 }) - fyp[i];
            (old_p[i] + dp).clamp(0.0, 1.5)
        }).collect();
        let new_f: Vec<f32> = (0..n).into_par_iter().map(|i| {
            if self.ocean[i] == 0 { return 0.0; }
            let x = i % nx; let y = i / nx;
            let jw = y * nx + (x + nx - 1) % nx;
            let js = if y + 1 < ny { (y + 1) * nx + x } else { i };
            let df = fxf[jw] - fxf[i] + (if y + 1 < ny { fyf[js] } else { 0.0 }) - fyf[i];
            (old_f[i] + df).clamp(0.0, 15.0)
        }).collect();
        let new_ft: Vec<f32> = (0..n).into_par_iter().map(|i| {
            if self.ocean[i] == 0 { return 0.0; }
            let x = i % nx; let y = i / nx;
            let jw = y * nx + (x + nx - 1) % nx;
            let js = if y + 1 < ny { (y + 1) * nx + x } else { i };
            let df = fxft[jw] - fxft[i] + (if y + 1 < ny { fyft[js] } else { 0.0 }) - fyft[i];
            (old_ft[i] + df).clamp(0.0, 5.0)
        }).collect();
        self.herbivore = new_h;
        self.predator = new_p;
        self.fish = new_f;
        self.fish_top = new_ft;
        self.herb_flux_x = fxh;
        self.herb_flux_y = fyh;
        self.pred_flux_x = fxp;
        self.pred_flux_y = fyp;
        self.fish_flux_x = fxf;
        self.fish_flux_y = fyf;
        // Trait dispersal/mixing between connected land neighbours.
        if self.herb_trait.len() == n && self.pred_trait.len() == n {
            let old_ht = self.herb_trait.clone();
            let old_pt = self.pred_trait.clone();
            let mix: Vec<(f32, f32)> = (0..n).into_par_iter().map(|i| {
                if self.ocean[i] == 1 { return (0.0, 0.0); }
                let x = i % nx; let y = i / nx;
                let xm = (x + nx - 1) % nx; let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1); let ys = (y + 1).min(ny - 1);
                let (mut sh, mut sp, mut c) = (0.0f32, 0.0f32, 0.0f32);
                for j in [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x] {
                    if self.ocean[j] == 0 {
                        sh += old_ht[j]; sp += old_pt[j]; c += 1.0;
                    }
                }
                if c > 0.0 {
                    let a = (0.03 * dt).clamp(0.0, 0.3);
                    ((old_ht[i] + a * (sh / c - old_ht[i])).clamp(0.0, 1.0),
                     (old_pt[i] + a * (sp / c - old_pt[i])).clamp(0.0, 1.0))
                } else { (old_ht[i], old_pt[i]) }
            }).collect();
            for i in 0..n {
                self.herb_trait[i] = mix[i].0;
                self.pred_trait[i] = mix[i].1;
            }
        }
    }

    /// Daily M24 marine food-web/life-cycle step: forage-fish recruitment and
    /// juvenile maturation plus an apex-fish guild grazing on forage fish.
    pub fn marine_foodweb_step(&mut self, dt_days: f32) {
        let n = self.n();
        let dt = dt_days.max(0.0);
        if self.fish_top.len() != n || self.fish_juv.len() != n || self.fish.len() != n || dt <= 0.0 {
            return;
        }
        let out: Vec<(f32, f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0, 0.0, 0.0);
                }
                let t = self.temp[i];
                let f_temp = ((t + 1.5) / 10.0).clamp(0.0, 1.0) * ((34.0 - t) / 10.0).clamp(0.05, 1.0);
                let fish = self.fish[i].clamp(0.0, 15.0);
                let juv = self.fish_juv[i].clamp(0.0, 10.0);
                let top = self.fish_top[i].clamp(0.0, 5.0);
                let o2 = self.ocean_o2.get(i).copied().unwrap_or(10.0);
                let f_o2 = (o2 / 4.0).clamp(0.35, 1.0);
                let rec = 0.008 * fish * (1.0 - (fish + juv) / 20.0).clamp(0.0, 1.0) * f_temp * dt;
                let mature = (0.05 * juv * dt).min(juv);
                let juv_new = (juv + rec - mature - 0.015 * juv * dt).clamp(0.0, 10.0);
                let ing = (0.045 * top * (fish / (fish + 4.0)) * f_temp * dt)
                    .min((0.12 * fish + 0.05 * mature).max(0.0));
                let top_growth = 0.10 * ing * f_o2;
                let top_mort = 0.0025 * top * dt;
                let top_new = (top + top_growth - top_mort).clamp(0.0, 5.0);
                let fish_new = (fish + mature - ing - 0.0015 * fish * dt).clamp(0.0, 15.0);
                (fish_new, juv_new, top_new)
            })
            .collect();
        for i in 0..n {
            self.fish[i] = out[i].0;
            self.fish_juv[i] = out[i].1;
            self.fish_top[i] = out[i].2;
        }
    }

    /// Daily M27 civilisation step: settlements grow logistically within a
    /// climate/soil/water/agriculture/development/trade-dependent carrying
    /// capacity, expand agriculturally and by neighbour migration, develop
    /// technology, emit CO2/methane/aerosols, clear natural vegetation and
    /// experience climate-driven die-off when carrying capacity falls.
    pub fn civilization_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.population.len() != n || self.civ_dev.len() != n || self.agriculture.len() != n
            || self.civ_trade.len() != n || self.civ_emissions.len() != n
        {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dt = dt_days.max(0.0);
        if dt <= 0.0 {
            return;
        }
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let out: Vec<(f32, f32, f32, f32, f32, f32, f32, f64, f64)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                }
                let x = i % nx;
                let y = i / nx;
                let pop = self.population[i].clamp(0.0, CIV_POP_CAP_K);
                let dev = self.civ_dev[i].clamp(0.0, 1.0);
                let agri = self.agriculture[i].clamp(0.0, 1.0);
                let trade = self.civ_trade[i].clamp(0.0, 1.0);
                let stab = self.civ_stability.get(i).copied().unwrap_or(0.55).clamp(0.0, 1.0);
                let poll0 = self.civ_pollution.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.5);
                let sal0 = self.soil_salinity.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let tox0 = self.toxicity.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.5);
                let t = self.temp[i];
                let t_comfort = (-((t - 14.0) / 16.0).powi(2)).exp();
                let crop_suit = (-((t - 18.0) / 12.0).powi(2)).exp() * (1.0 - 0.35 * sal0).max(0.15);
                let sf = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
                let q = self.discharge.get(i).copied().unwrap_or(0.0).max(0.0);
                let river = (q / (q + 150.0)).clamp(0.0, 1.0);
                let wet = self.wetland.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let lake = (self.lake_depth.get(i).copied().unwrap_or(0.0) / 2.0).clamp(0.0, 1.0);
                let water = (0.45 * sf + 0.35 * river + 0.15 * wet + 0.10 * lake).clamp(0.0, 1.0);
                let veg = self.veg[i].max(0.0);
                let fert = (veg / (veg + 2.0)).clamp(0.0, 1.0);
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let coast = [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x]
                    .iter()
                    .any(|&j| self.ocean[j] == 1) as u8 as f32;
                let snow_f = (self.snow[i] / 30.0).clamp(0.0, 1.0);
                let ice_pen = if self.ice_thick.get(i).copied().unwrap_or(0.0) > 1.0 {
                    0.2
                } else {
                    (1.0 - 0.75 * snow_f).clamp(0.2, 1.0)
                };
                let suit = ((0.40 * t_comfort + 0.25 * water + 0.15 * fert
                    + 0.10 * coast + 0.10 * river) * ice_pen).clamp(0.0, 1.0);
                let populated = pop > 0.005 || agri > 0.005;
                if !populated {
                    return (0.0, 0.0, 0.0, 0.0, 0.0, suit, 0.0, 0.0, 0.0);
                }
                // Trade access: coasts, rivers and dense/developed markets connect.
                let popd = (pop / (pop + 0.5)).clamp(0.0, 1.0);
                let trade_target = ((0.12 + 0.36 * coast + 0.34 * river + 0.18 * dev)
                    * (0.32 + 0.58 * popd + 0.20 * agri))
                    .clamp(0.0, 1.0);
                let new_trade = (trade + (trade_target - trade) * (0.012 * dt).min(0.2)).clamp(0.0, 1.0);
                // Agricultural expansion/contraction.
                let agri_cap = (crop_suit * (0.55 + 0.45 * dev) * (0.50 + 0.50 * water)
                    * (1.0 - 0.85 * snow_f))
                    .clamp(0.0, 0.88);
                let agri_target = if pop > 0.002 {
                    (agri_cap * (0.38 + 0.62 * (pop / (pop + 1.0)))).clamp(0.0, 0.90)
                } else {
                    0.0
                };
                let agri_rate = (if agri_target > agri { 0.008 } else { 0.015 } * dt).min(0.2);
                let new_agri = (agri + (agri_target - agri) * agri_rate).clamp(0.0, 1.0);
                let land_emit = if (new_agri - agri).abs() > 1e-6 {
                    let factor = if new_agri > agri { 0.45 } else { -0.20 };
                    (new_agri - agri) as f64 * veg as f64 * factor * areas[y] / 1.0e12
                } else {
                    0.0
                };
                // Carrying capacity from hunting/fertility plus technology-scaled agriculture.
                let yield_f = 0.85 + 2.5 * dev.powf(1.5);
                let hunt = 0.30 * fert * (0.4 + 0.6 * water);
                let k_agri = 45.0 * new_agri * crop_suit * yield_f * (0.45 + 0.55 * water)
                    * (1.0 + 0.30 * new_trade);
                let climate_stress = if t < -8.0 { 0.25 } else { (1.0 - 0.55 * snow_f).clamp(0.3, 1.0) };
                let k_cap = ((hunt + k_agri) * climate_stress
                    * (1.0 - 0.22 * poll0.min(1.0)) * (1.0 - 0.25 * tox0.min(1.0))).max(0.01);
                let new_pop = if pop < k_cap {
                    let r = 0.00060 * dt * (0.55 + 0.45 * stab);
                    pop + pop * r * (1.0 - pop / k_cap).max(0.0)
                } else {
                    let excess = ((pop - k_cap) / pop.max(1e-6)).clamp(0.0, 1.0);
                    pop - pop * (0.00055 * dt) * excess
                };
                let new_pop = new_pop.clamp(0.0, CIV_POP_CAP_K);
                // Development/technology grows with density, trade and food surplus.
                let stress_dev = if pop > k_cap * 1.2 { 0.45 } else { 1.0 };
                let ddev = 0.00028 * dt * (pop / (pop + 0.08)).clamp(0.0, 1.0)
                    * (0.45 + 0.55 * new_trade) * (1.0 - dev).max(0.05).powf(1.3)
                    * stress_dev * (0.55 + 0.45 * stab);
                let new_dev = if pop < 0.05 && new_agri < 0.02 {
                    (dev - 0.000015 * dt).max(0.0)
                } else {
                    (dev + ddev - 0.000010 * dt * dev).clamp(0.0, 1.0)
                };
                // Emissions: CO2 per capita rises with development; methane with farming/industry.
                let clean = ((0.03 + 0.55 * new_dev.powf(1.7)) * (0.5 + 0.8 * self.civ_green)).clamp(0.0, 0.80);
                let kgc_percap = (110.0 + 1100.0 * new_dev.powf(1.8) * (1.0 - 0.45 * clean))
                    * (0.62 + 0.58 * new_trade) * (1.0 + 0.15 * new_agri);
                let co2_gtc = new_pop * kgc_percap / 1.0e9; // pop is thousands -> GtC/yr
                let ch4_gtc = (new_pop * (4.0 + 20.0 * new_agri + 18.0 * new_dev.powf(1.2)) / 1.0e9) as f64;
                (new_pop, new_dev, new_agri, new_trade, co2_gtc, suit, k_cap, land_emit, ch4_gtc)
            })
            .collect();
        let mut total_pop_k = 0.0f64;
        let mut total_co2 = 0.0f64;
        let mut total_ch4 = 0.0f64;
        let mut total_land_emit = 0.0f64;
        let mut sum_dev_pop = 0.0f64;
        let mut sum_trade_pop = 0.0f64;
        let mut sum_agri = 0.0f64;
        let mut total_energy_tw = 0.0f64;
        let mut land_cells = 0.0f64;
        let mut suit_arr = vec![0.0f32; n];
        let mut k_arr = vec![0.0f32; n];
        for i in 0..n {
            let o = out[i];
            if self.ocean[i] == 1 {
                self.population[i] = 0.0;
                self.civ_dev[i] = 0.0;
                self.agriculture[i] = 0.0;
                self.civ_trade[i] = 0.0;
                self.civ_emissions[i] = 0.0;
                continue;
            }
            self.population[i] = o.0;
            self.civ_dev[i] = o.1;
            self.agriculture[i] = o.2;
            self.civ_trade[i] = o.3;
            self.civ_emissions[i] = o.4;
            suit_arr[i] = o.5;
            k_arr[i] = o.6;
            let pop = o.0 as f64;
            total_pop_k += pop;
            total_co2 += o.4 as f64;
            total_ch4 += o.8;
            total_land_emit += o.7;
            sum_dev_pop += o.1 as f64 * pop;
            sum_trade_pop += o.3 as f64 * pop;
            sum_agri += o.2 as f64;
            total_energy_tw += pop * (0.35 + 2.2 * (o.1 as f64).powf(1.4)) * 1.0e-6;
            land_cells += 1.0;
            if self.aerosol.len() == n {
                let a = self.aerosol[i].max(0.0)
                    + o.0 * o.1.max(0.0).powf(1.5) * 0.00012 * dt;
                self.aerosol[i] = a.clamp(0.0, AEROSOL_CAP);
            }
        }
        // Neighbour migration / frontier settlement (conservative, sequential).
        if land_cells > 0.0 {
            let mut popv = self.population.clone();
            let k_exp = 0.0009 * dt;
            for y in 0..ny {
                for x in 0..nx {
                    let i = y * nx + x;
                    if self.ocean[i] == 1 {
                        continue;
                    }
                    let src = popv[i];
                    if src < 0.03 {
                        continue;
                    }
                    let xm = (x + nx - 1) % nx;
                    let xp = (x + 1) % nx;
                    let yn = y.saturating_sub(1);
                    let ys = (y + 1).min(ny - 1);
                    for j in [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x] {
                        if self.ocean[j] == 1 || suit_arr[j] < 0.24 {
                            continue;
                        }
                        let kj = k_arr[j].max(0.05);
                        let room = (1.0 - (popv[j] / kj).clamp(0.0, 1.0)).max(0.0);
                        let frac = (k_exp * (0.3 + suit_arr[j]) * room).clamp(0.0, 0.05);
                        if frac > 1e-6 {
                            let mv = (popv[i] * frac).min(popv[i] * 0.02);
                            if mv > 1e-6 {
                                popv[i] -= mv;
                                popv[j] += mv;
                            }
                        }
                    }
                    // M28 limited oversea migration: coastal settlers cross up to
                    // two ocean cells to reach a suitable coast.
                    if popv[i] > 0.5 && self.civ_trade[i] > 0.25 {
                        for (dx, dy) in [(1isize, 0isize), (-1, 0), (0, 1), (0, -1)] {
                            let j1x = (x as isize + dx).rem_euclid(nx as isize) as usize;
                            let j1y = (y as isize + dy).clamp(0, ny as isize - 1) as usize;
                            let j1 = j1y * nx + j1x;
                            if self.ocean[j1] == 0 { continue; }
                            let j2x = (x as isize + 2 * dx).rem_euclid(nx as isize) as usize;
                            let j2y = (y as isize + 2 * dy).clamp(0, ny as isize - 1) as usize;
                            let j2 = j2y * nx + j2x;
                            if self.ocean[j2] == 0 && suit_arr[j2] > 0.28 {
                                let room = (1.0 - (popv[j2] / k_arr[j2].max(0.05)).clamp(0.0, 1.0)).max(0.0);
                                let mv = (popv[i] * 0.00012 * dt * room * (0.4 + suit_arr[j2])).min(popv[i] * 0.01);
                                if mv > 1e-6 { popv[i] -= mv; popv[j2] += mv; }
                            }
                        }
                    }
                }
            }
            self.population = popv;
            total_pop_k = 0.0;
            sum_dev_pop = 0.0;
            sum_trade_pop = 0.0;
            for i in 0..n {
                if self.ocean[i] == 0 {
                    let p = self.population[i] as f64;
                    total_pop_k += p;
                    sum_dev_pop += self.civ_dev[i] as f64 * p;
                    sum_trade_pop += self.civ_trade[i] as f64 * p;
                }
            }
        }
        // M28 infrastructure, urban fraction and governance stability.
        for i in 0..n {
            if self.ocean[i] == 1 {
                self.civ_stability[i] = 0.0;
                self.civ_infra[i] = 0.0;
                self.urban[i] = 0.0;
                self.civ_energy_tw = 0.0;
                continue;
            }
            let pop = self.population[i];
            let dev = self.civ_dev[i];
            let tr = self.civ_trade[i];
            let kc = k_arr.get(i).copied().unwrap_or(1.0).max(0.05);
            let stress = if pop > kc * 1.1 { 1.0 } else { 0.0 };
            let stab_t = (0.52 + 0.24 * dev + 0.20 * tr - 0.22 * stress
                + 0.10 * (suit_arr.get(i).copied().unwrap_or(0.5) - 0.5)).clamp(0.0, 1.0);
            let st = self.civ_stability[i];
            self.civ_stability[i] = (st + (stab_t - st) * (0.012 * dt).min(0.25)).clamp(0.0, 1.0);
            let inf_t = (dev * 0.65 + tr * 0.25 + 0.1 * self.civ_stability[i]).clamp(0.0, 1.0);
            let inf = self.civ_infra[i];
            self.civ_infra[i] = (inf + (inf_t - inf) * (0.010 * dt).min(0.2)).clamp(0.0, 1.0);
            let urb_t = (dev * 0.12 + (pop / 2000.0) * 0.25).clamp(0.0, 0.85);
            let urb = self.urban[i];
            self.urban[i] = (urb + (urb_t - urb) * (0.006 * dt).min(0.15)).clamp(0.0, 0.85);
            let energy_pc = (0.35 + 2.2 * (dev as f64).powf(1.4)) as f32;
            let poll_t = ((0.02 + 0.75 * dev * dev) * (1.0 - 0.65 * self.civ_green)
                * (0.35 + 0.65 * (pop / (pop + 5.0))).min(1.0) + 0.18 * self.agriculture[i]
                * (1.0 - 0.4 * self.civ_green)).clamp(0.0, 1.5);
            let pol0 = self.civ_pollution[i].clamp(0.0, 1.5);
            let pol = (pol0 + (poll_t - pol0) * (0.008 * dt).min(0.2)).clamp(0.0, 1.5);
            self.civ_pollution[i] = pol;
            let wealth_t = ((0.15 + 0.55 * dev) * (1.0 + 0.35 * tr) * (1.0 + 0.25 * self.civ_infra[i])
                * (1.0 - 0.20 * self.civ_tax) - 0.12 * pol).max(0.0);
            let w0 = self.civ_wealth[i].max(0.0);
            let wealth = (w0 + (wealth_t - w0) * (0.006 * dt).min(0.15)).clamp(0.0, 10.0);
            self.civ_wealth[i] = wealth;
            let unrest_t = (0.10 + 0.38 * pol.min(1.0) + 0.18 * (1.0 - (wealth / (wealth + 1.0)))
                + 0.16 * self.civ_tax - 0.32 * self.civ_stability[i]
                + if stress > 0.5 { 0.18 } else { 0.0 }).clamp(0.0, 1.0);
            let u0 = self.civ_unrest[i];
            let unrest = (u0 + (unrest_t - u0) * (0.012 * dt).min(0.25)).clamp(0.0, 1.0);
            self.civ_unrest[i] = unrest;
            if unrest > 0.55 {
                self.civ_dev[i] = (self.civ_dev[i] * (1.0 - 0.003 * dt * (unrest - 0.55))).clamp(0.0, 1.0);
                self.civ_trade[i] = (self.civ_trade[i] * (1.0 - 0.002 * dt * (unrest - 0.55))).clamp(0.0, 1.0);
            }
            // M47 salinity/flood extent and M52 land toxicity.
            let x = i % nx; let y = i / nx;
            let xm = (x + nx - 1) % nx; let xp = (x + 1) % nx;
            let yn = y.saturating_sub(1); let ys = (y + 1).min(ny - 1);
            let coast = [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x]
                .iter().any(|&j| self.ocean[j] == 1) as u8 as f32;
            let runoff = self.runoff.get(i).copied().unwrap_or(0.0).max(0.0);
            let sal_t = (0.04 + 0.22 * self.agriculture[i] + 0.16 * coast
                - 0.18 * (runoff / (runoff + 5.0))).clamp(0.0, 0.85);
            let s0 = self.soil_salinity[i];
            self.soil_salinity[i] = (s0 + (sal_t - s0) * (0.006 * dt).min(0.15)).clamp(0.0, 1.0);
            self.flood_extent[i] = (self.flood_depth.get(i).copied().unwrap_or(0.0) / 1.5).clamp(0.0, 1.0);
            self.toxicity[i] = (0.65 * pol).clamp(0.0, 1.5);
            let _ = energy_pc;
        }
        self.civ_energy_tw = total_energy_tw as f32;
        let pop_m = total_pop_k / 1000.0; // thousands -> millions
        self.civ_pop_millions = pop_m as f32;
        self.civ_emissions_gtc_yr = total_co2 as f32;
        self.civ_methane_gtc_yr = total_ch4 as f32;
        self.civ_dev_mean = if total_pop_k > 1e-9 { (sum_dev_pop / total_pop_k) as f32 } else { 0.0 };
        self.civ_trade_index = if total_pop_k > 1e-9 { (sum_trade_pop / total_pop_k) as f32 } else { 0.0 };
        self.civ_agri_fraction = if land_cells > 0.0 { (sum_agri / land_cells) as f32 } else { 0.0 };
        let dt_yr = dt as f64 / 365.25;
        // Climate feedbacks.
        let d_co2_ppm = (total_land_emit + total_co2 * dt_yr) / CO2_PER_PPM_GT as f64;
        self.co2_ppm = ((self.co2_ppm as f64 + d_co2_ppm) as f32).clamp(50.0, 5000.0);
        self.methane_ppb = ((self.methane_ppb as f64 + total_ch4 * dt_yr * 300.0) as f32)
            .clamp(300.0, 4000.0);
        // Civilisation stage chronicle events.
        let stage = if pop_m > 4000.0 { 5 }
            else if pop_m > 1500.0 { 4 }
            else if pop_m > 500.0 { 3 }
            else if pop_m > 100.0 { 2 }
            else if pop_m > 5.0 { 1 }
            else { 0 };
        if stage > self.civ_stage {
            self.civ_stage = stage;
            let label = match stage {
                1 => "village networks",
                2 => "towns & regional agriculture",
                3 => "cities & trade networks",
                4 => "industrial civilisation",
                _ => "planetary civilisation",
            };
            let msg = format!(
                "Civilisation · {} · pop {:.1}M · dev {:.2} · agri {:.0}% · CO₂ {:.2} GtC/yr",
                label, pop_m, self.civ_dev_mean, self.civ_agri_fraction * 100.0, self.civ_emissions_gtc_yr
            );
            self.add_event(EventKind::Life, msg);
        }
    }

    /// Daily M29 storms: SST/omega-driven cyclone potential, storm decay and
    /// storm-enhanced vertical ocean mixing. Storm activity also boosts surface
    /// wind speed/evaporation in the surface-flux step.
    pub fn storm_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.storm_activity.len() != n || !self.ocean_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let l = OCEAN_LAYERS;
        let dt = dt_days.max(0.0);
        if dt <= 0.0 {
            return;
        }
        let have_omega = self.atm_omega.len() == n * ATM_LAYERS;
        let have_ps = self.atm_ps_anom.len() == n;
        let mut max_storm = 0.0f32;
        for i in 0..n {
            if self.ocean[i] == 0 {
                self.storm_activity[i] = 0.0;
                continue;
            }
            let t = self.temp[i];
            let om = if have_omega { self.atm_omega[i * ATM_LAYERS + 5] } else { 0.0 };
            let ps = if have_ps { self.atm_ps_anom[i] } else { 0.0 };
            let ascent = (-om).clamp(0.0, 1.0);
            let low = (-ps / 4.0).clamp(-1.0, 1.0);
            let gen = ((t - 22.5) / 8.5).clamp(0.0, 1.0)
                * (0.50 + 0.35 * ascent + 0.25 * low.max(0.0))
                * (1.0 - 0.85 * self.ice[i].clamp(0.0, 1.0));
            let target = (gen * 1.15).clamp(0.0, 1.4);
            let old = self.storm_activity[i].clamp(0.0, 1.4);
            let decay = if t < 21.0 { 0.45 } else { 0.90 };
            let ns = (old * decay + target * (1.0 - decay)).clamp(0.0, 1.4);
            self.storm_activity[i] = ns;
            max_storm = max_storm.max(ns);
            if ns > 0.04 {
                // Storm-driven mixing cools the surface and warms the upper deep.
                let k = 7usize;
                let deep = self.ocean_t[i * (l - 1) + k];
                let d = deep - self.temp[i];
                let mix = (0.055 * ns * dt).min(0.35);
                self.temp[i] = (self.temp[i] + d * mix).clamp(-3.0, 45.0);
                self.ocean_t[i * (l - 1) + k] = (deep - d * mix * 0.22).clamp(-2.0, 40.0);
                self.ocean_s[i * l] = (self.ocean_s[i * l] - 0.0006 * ns * dt).clamp(5.0, 55.0);
            }
        }
        if self.tick % (TICKS_PER_DAY * 15) == 0 && max_storm > 0.85 {
            self.add_event(
                EventKind::Climate,
                format!("Storm season · peak storm index {:.2} · enhanced ocean mixing & rainfall", max_storm),
            );
        }
    }

    /// Daily M30 ice-shelf/iceberg step: cold coastal shelves grow beside land
    /// ice, calve into drifting icebergs, and melt/freshen/cool the ocean.
    pub fn ice_shelf_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.ice_shelf.len() != n || self.iceberg.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let l = OCEAN_LAYERS;
        let dt = dt_days.max(0.0);
        if dt <= 0.0 || !self.ocean_layout_ok() {
            return;
        }
        let mut calved_total = 0.0f64;
        if self.snow_albedo.len() == n {
            for i in 0..n {
                let va = self.volcanic_aerosol.get(i).copied().unwrap_or(0.0);
                let aa = self.aerosol.get(i).copied().unwrap_or(0.0);
                let target = (0.86 - 0.22 * va.min(1.0) - 0.15 * aa.min(1.0)
                    - 0.06 * self.civ_pollution.get(i).copied().unwrap_or(0.0).min(1.0)).clamp(0.35, 0.90);
                let sa = self.snow_albedo[i];
                self.snow_albedo[i] = (sa + (target - sa) * (0.02 * dt).min(0.2)).clamp(0.35, 0.90);
            }
        }
        for y in 0..ny {
            for x in 0..nx {
                let i = y * nx + x;
                if self.ocean[i] == 0 {
                    self.ice_shelf[i] = 0.0;
                    self.iceberg[i] = 0.0;
                    continue;
                }
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let mut adj_ice = 0.0f32;
                for j in [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x] {
                    if self.ocean[j] == 0 {
                        adj_ice = adj_ice.max(self.ice_thick.get(j).copied().unwrap_or(0.0));
                    }
                }
                let t = self.temp[i];
                let mut shelf = self.ice_shelf[i].clamp(0.0, 400.0);
                let mut berg = self.iceberg[i].clamp(0.0, 250.0);
                if adj_ice > 30.0 && t < 1.0 {
                    let cold_f = (1.0 - (t / 2.0).clamp(0.0, 1.0) * 0.7).clamp(0.3, 1.0);
                    let target = (adj_ice * 0.16).min(160.0) * cold_f;
                    shelf += (target - shelf) * (0.0025 * dt).min(0.2);
                }
                if t > -0.2 {
                    shelf = (shelf - (0.015 + 0.035 * t.max(0.0)) * dt).max(0.0);
                }
                let bmelt = (shelf * (t + 1.0).max(0.0) * 0.0008 * dt).max(0.0);
                if bmelt > 0.0 {
                    shelf = (shelf - bmelt).max(0.0);
                    self.temp[i] = (self.temp[i] + bmelt * 0.002).clamp(-3.0, 45.0);
                    self.ocean_s[i * l] = (self.ocean_s[i * l] - 0.0004 * dt).clamp(5.0, 55.0);
                }
                if self.ice_basal_melt.len() == n {
                    self.ice_basal_melt[i] = (self.ice_basal_melt[i] * 0.98 + bmelt * 0.02).max(0.0);
                }
                if shelf > 24.0 {
                    let h = hash_cell(self.seed, i, 0x1CEB ^ (self.tick / 4).wrapping_mul(7));
                    if h < 0.0018 * dt {
                        let calve = (shelf * 0.06).min(18.0);
                        shelf -= calve;
                        berg += calve;
                        calved_total += calve as f64;
                    }
                }
                berg = (berg - (0.002 + 0.025 * t.max(0.0)) * dt * berg.max(0.0)).max(0.0);
                if berg > 0.05 && t > -1.0 {
                    self.ocean_s[i * l] = (self.ocean_s[i * l] + 0.0008 * dt * (berg / 8.0).min(2.0)).clamp(5.0, 55.0);
                }
                self.ice_shelf[i] = shelf.clamp(0.0, 400.0);
                self.iceberg[i] = berg.clamp(0.0, 250.0);
            }
        }
        // Drift icebergs with diagnosed surface currents (simple conservative-ish
        // bilinear semi-Lagrangian pass; melt continues).
        let coslat = row_coslat(ny);
        let sinlat = row_sinlat(ny);
        let (cu, cv) = self.compute_surface_currents(&coslat, &sinlat);
        let old = self.iceberg.clone();
        let ocean = &self.ocean;
        let nx2 = nx;
        let ny2 = ny;
        let dt_s = dt as f64 * 86400.0;
        let dlon = 2.0 * PI / nx2 as f64;
        let dlat = PI / ny2 as f64;
        let moved: Vec<f32> = (0..n).into_par_iter().map(|i| {
            if ocean[i] == 0 { return 0.0; }
            let x = i % nx2;
            let y = i / nx2;
            let lat = row_lat_rad(y, ny2);
            let cl = (lat.cos() as f64).max(0.15);
            let u = cu[i] as f64;
            let v = cv[i] as f64;
            let sx = x as f64 - u * dt_s / (R_EARTH_M * dlon * cl);
            let sy = (y as f64 - v * dt_s / (R_EARTH_M * dlat)).clamp(0.0, (ny2 - 1) as f64);
            let x0f = sx.floor();
            let fx = (sx - x0f) as f32;
            let x0 = x0f.rem_euclid(nx2 as f64) as usize;
            let x1 = (x0 + 1) % nx2;
            let y0 = sy.floor() as usize;
            let y1 = (y0 + 1).min(ny2 - 1);
            let fy = (sy - y0 as f64) as f32;
            let m00 = ocean[y0 * nx2 + x0] as f32;
            let m10 = ocean[y0 * nx2 + x1] as f32;
            let m01 = ocean[y1 * nx2 + x0] as f32;
            let m11 = ocean[y1 * nx2 + x1] as f32;
            let wm = (1.0 - fx) * (1.0 - fy) * m00 + fx * (1.0 - fy) * m10 + (1.0 - fx) * fy * m01 + fx * fy * m11;
            if wm > 0.2 {
                let inv = 1.0 / wm;
                let a = old[y0 * nx2 + x0] * m00 + old[y0 * nx2 + x1] * m10 + old[y1 * nx2 + x0] * m01 + old[y1 * nx2 + x1] * m11;
                (a / inv).clamp(0.0, 250.0)
            } else { old[i] }
        }).collect();
        self.iceberg = moved;
        if calved_total > 150.0 && self.tick % (TICKS_PER_DAY * 60) == 0 {
            self.add_event(
                EventKind::Climate,
                format!("Ice-shelf calving · {:.0} m equivalent calved into drifting icebergs", calved_total),
            );
        }
    }

    /// Daily M31 atmospheric chemistry: volcanic sulfate aerosol injection/decay,
    /// stratospheric ozone response, N2O greenhouse budget and indirect effects.
    pub fn atmosphere_chemistry_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.volcanic_aerosol.len() != n || self.ozone_col.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dt = dt_days.max(0.0);
        if dt <= 0.0 { return; }
        // Decay volcanic aerosol and smooth it horizontally.
        let old_va = self.volcanic_aerosol.clone();
        let mut new_va = vec![0.0f32; n];
        for y in 0..ny {
            for x in 0..nx {
                let i = y * nx + x;
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let nb = 0.25 * (old_va[y * nx + xm] + old_va[y * nx + xp] + old_va[yn * nx + x] + old_va[ys * nx + x]);
                let v = old_va[i] + 0.04 * dt * (nb - old_va[i]);
                new_va[i] = (v * (-dt / 160.0).exp()).clamp(0.0, 2.0);
            }
        }
        self.volcanic_aerosol = new_va;
        // Periodic volcanic injection from the most active cell.
        if self.tick % (TICKS_PER_DAY * 180) == 0 && self.volcanism.len() == n {
            let mut best = 0usize;
            let mut bv = 0.25f32;
            for i in 0..n {
                if self.volcanism[i] > bv { bv = self.volcanism[i]; best = i; }
            }
            if bv > 0.25 {
                self.volcanic_aerosol[best] = (self.volcanic_aerosol[best] + 0.55).min(2.0);
                let x = best % nx;
                let y = best / nx;
                for dy in -1isize..=1 {
                    for dx in -1isize..=1 {
                        let jx = (x as isize + dx).rem_euclid(nx as isize) as usize;
                        let jy = (y as isize + dy).clamp(0, ny as isize - 1) as usize;
                        let j = jy * nx + jx;
                        self.volcanic_aerosol[j] = (self.volcanic_aerosol[j] + 0.18).min(2.0);
                    }
                }
                self.co2_ppm = (self.co2_ppm + 0.35).clamp(50.0, 5000.0);
                self.add_event(
                    EventKind::Climate,
                    format!("Volcanic eruption · sulfur aerosol plume ({:.1} local volcanism) · ash cooling", bv),
                );
            }
        }
        // N2O: ocean hypoxia + agriculture/industry emissions.
        let (mut low_o2, mut ocean_cnt) = (0.0f64, 0.0f64);
        if self.ocean_o2.len() == n {
            for i in 0..n {
                if self.ocean[i] == 1 {
                    ocean_cnt += 1.0;
                    if self.ocean_o2[i] < 4.0 { low_o2 += 1.0; }
                }
            }
        }
        let low_frac = if ocean_cnt > 0.0 { (low_o2 / ocean_cnt) as f32 } else { 0.0 };
        let n2o_target = (270.0 + 55.0 * low_frac + 60.0 * self.civ_agri_fraction
            + 25.0 * self.civ_dev_mean).clamp(250.0, 480.0);
        self.n2o_ppb += (n2o_target - self.n2o_ppb) * (0.015 * dt).min(0.2);
        self.n2o_ppb = self.n2o_ppb.clamp(250.0, 500.0);
        // M45 convective/large-scale precipitation partition diagnostics.
        if self.precip_conv.len() == n && self.precip_large.len() == n {
            for i in 0..n {
                let p = self.precip.get(i).copied().unwrap_or(0.0).max(0.0);
                if self.ocean[i] == 0 || true {
                    let st = self.storm_activity.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let conv_frac = (0.30 + 0.45 * st + 0.25 * self.cloud.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0)).clamp(0.10, 0.95);
                    self.precip_conv[i] = p * conv_frac;
                    self.precip_large[i] = p * (1.0 - conv_frac);
                }
            }
        }
        // Ozone: latitude production minus volcanic and N2O destruction.
        for y in 0..ny {
            let lat = row_lat_rad(y, ny);
            let base = 290.0 + 45.0 * (lat.cos() as f32).powi(2);
            for x in 0..nx {
                let i = y * nx + x;
                let target = (base - 120.0 * self.volcanic_aerosol[i]
                    - 0.22 * (self.n2o_ppb - 270.0)
                    - 18.0 * (1.0 - self.magnetic_dipole.clamp(0.0, 1.2)))
                    .clamp(120.0, 420.0);
                let oz = self.ozone_col[i];
                self.ozone_col[i] = (oz + (target - oz) * (0.02 * dt).min(0.2)).clamp(120.0, 420.0);
            }
        }
    }

    /// Daily M35 soil ecology: microbial activity pool and wetland methanogenesis.
    pub fn soil_ecology_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.soil_microbe.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let dt = dt_days.max(0.0);
        let mut wet_ch4 = 0.0f64;
        for y in 0..ny {
            let area = row_area_m2(y, nx, ny, &dsin);
            for x in 0..nx {
                let i = y * nx + x;
                if self.ocean[i] == 1 {
                    self.soil_microbe[i] = 0.0;
                    continue;
                }
                let t = self.temp[i];
                let sf = ((self.soil[i] / SOIL_CAP_MM) + 0.2 * self.wetland.get(i).copied().unwrap_or(0.0)).clamp(0.0, 1.0);
                let veg = self.veg[i].max(0.0);
                let target = (0.15 + 0.55 * sf + 0.22 * (veg / (veg + 2.0))
                    + if t > 0.0 { 0.12 } else { 0.02 }).clamp(0.05, 1.0);
                let mic = self.soil_microbe[i].clamp(0.0, 1.0);
                self.soil_microbe[i] = (mic + (target - mic) * (0.03 * dt).min(0.25)).clamp(0.05, 1.0);
                let wet = self.wetland.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                if wet > 0.01 && t > -2.0 {
                    let meth = (wet * (-0.012 * (t - 12.0)).exp().clamp(0.05, 4.0)
                        * (0.00030 + 0.00040 * self.soil_microbe[i])) as f64;
                    wet_ch4 += meth * area;
                }
            }
        }
        // kg C/m2/day * m2 -> kg C/day; convert to Gt C/yr.
        self.wetland_methane_gtc_yr = (wet_ch4 / 1.0e12 * 365.25) as f32;
    }

    /// Daily M34 species evolution and M34 fishery harvest step.
    pub fn species_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.land_species.len() != n || self.ocean_species.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let dt = dt_days.max(0.0);
        if dt <= 0.0 { return; }
        let out: Vec<(f32, f32)> = (0..n).into_par_iter().map(|i| {
            if self.ocean[i] == 0 {
                let x = i % nx; let y = i / nx;
                let mut conn = 0.0f32;
                let xm = (x + nx - 1) % nx; let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1); let ys = (y + 1).min(ny - 1);
                for j in [y * nx + xm, y * nx + xp, yn * nx + x, ys * nx + x] {
                    if self.ocean[j] == 0 { conn += 1.0; }
                }
                let conn_f = conn / 4.0;
                let mut ent = 0.0f32;
                if self.pft.len() == n * N_PFT {
                    for p in 0..N_PFT { let f = self.pft[i * N_PFT + p]; if f > 1e-4 { ent -= f * f.ln(); } }
                }
                let pdiv = (ent / (N_PFT as f32).ln()).clamp(0.0, 1.0);
                let bd = self.biodiversity.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let t = self.temp[i];
                let stress = (((t - 14.0).abs() / 22.0).clamp(0.0, 1.0) * 0.7
                    + (1.0 - (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0)) * 0.3).clamp(0.0, 1.0);
                let carry = (18.0 + 105.0 * bd + 65.0 * pdiv + 35.0 * conn_f).clamp(5.0, 280.0);
                let sp = self.land_species[i].clamp(1.0, 300.0);
                let spec = 0.00018 * dt * (carry - sp).max(0.0) * (1.25 - 0.45 * conn_f);
                let ext = 0.0008 * dt * stress * sp;
                ( (sp + spec - ext).clamp(1.0, 300.0), 0.0 )
            } else {
                let mut ent = 0.0f32;
                if self.plankton_guild.len() == n * N_GUILD {
                    for g in 0..N_GUILD { let f = self.plankton_guild[i * N_GUILD + g]; if f > 1e-4 { ent -= f * f.ln(); } }
                }
                let gdiv = (ent / (N_GUILD as f32).ln()).clamp(0.0, 1.0);
                let bd = self.biodiversity.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let om = self.ocean_omega.get(i).copied().unwrap_or(3.0);
                let stress = if om < 2.0 { (2.0 - om).clamp(0.0, 1.5) * 0.4 } else { 0.0 };
                let carry = (25.0 + 115.0 * bd + 65.0 * gdiv).clamp(5.0, 280.0);
                let sp = self.ocean_species[i].clamp(1.0, 300.0);
                let spec = 0.00020 * dt * (carry - sp).max(0.0);
                let ext = 0.0008 * dt * stress * sp;
                (0.0, (sp + spec - ext).clamp(1.0, 300.0))
            }
        }).collect();
        let mut land_total = 0.0f64;
        let mut ocean_total = 0.0f64;
        let mut land_a = 0.0f64;
        let mut ocean_a = 0.0f64;
        for i in 0..n {
            self.land_species[i] = out[i].0;
            self.ocean_species[i] = out[i].1;
            let area = row_area_m2(i / nx, nx, ny, &dsin);
            if self.ocean[i] == 0 {
                land_total += out[i].0 as f64 * area;
                land_a += area;
            } else {
                ocean_total += out[i].1 as f64 * area;
                ocean_a += area;
            }
        }
        self.land_species_total = if land_a > 0.0 { (land_total / land_a) as f32 } else { 0.0 };
        self.ocean_species_total = if ocean_a > 0.0 { (ocean_total / ocean_a) as f32 } else { 0.0 };
        if self.land_species_age.len() == n && self.ocean_species_age.len() == n {
            let dt_myr = dt / (365.25 * 1.0e6) * 250.0; // accelerated lineage-age clock
            for i in 0..n {
                if self.ocean[i] == 0 {
                    self.land_species_age[i] = (self.land_species_age[i] + dt_myr * 0.8).clamp(0.0, 500.0);
                } else {
                    self.ocean_species_age[i] = (self.ocean_species_age[i] + dt_myr * 0.9).clamp(0.0, 500.0);
                }
            }
        }
    }

    pub fn fishery_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.fish.len() != n || self.fish_top.len() != n || self.population.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let dt = dt_days.max(0.0);
        if dt <= 0.0 { return; }
        let mut harvest_gtc_day = 0.0f64;
        for y in 0..ny {
            let area = row_area_m2(y, nx, ny, &dsin);
            for x in 0..nx {
                let i = y * nx + x;
                if self.ocean[i] == 1 {
                    let mut adj = 0.0f64;
                    for d in 0..8 {
                        let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                        let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                        let j = jy * nx + jx;
                        if self.ocean[j] == 0 {
                            adj += self.population[j].max(0.0) as f64;
                        }
                    }
                    let mut psum = 0.0f32;
                    for d in 0..8 {
                        let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                        let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                        let j = jy * nx + jx;
                        if self.ocean[j] == 0 { psum += self.civ_pollution[j]; }
                    }
                    let tox_o = ((psum / 3.0) * 0.6).clamp(0.0, 1.5);
                    if self.toxicity.len() == n { self.toxicity[i] = tox_o; }
                    if adj > 0.01 {
                        let mgmt = 0.35 + 0.9 * self.civ_fisheries;
                        let press = ((adj / 60.0).clamp(0.0, 0.75) * 0.022 * mgmt as f64 * dt as f64) as f32;
                        let tox_pen = (1.0 - 0.35 * tox_o.min(1.0)).clamp(0.3, 1.0);
                        let f0 = self.fish[i];
                        let t0 = self.fish_top[i];
                        let h = f0 * press;
                        self.fish[i] = ((f0 - h) * tox_pen).max(0.0);
                        self.fish_top[i] = (t0 * (1.0 - 0.55 * press) * tox_pen).max(0.0);
                        // fish biomass is g C/m2; area*g -> kg /1000; Gt = /1e12 kg.
                        harvest_gtc_day += h as f64 * area / 1.0e15;
                    }
                }
            }
        }
        self.fishery_harvest_gtc_yr = (harvest_gtc_day / dt as f64 * 365.25) as f32;
    }

    /// Daily M37 astronomy/tides/magnetism step.
    pub fn astronomy_step(&mut self, dt_days: f32) {
        let dt = dt_days.max(0.0);
        self.moon_phase = (self.moon_phase + 2.0 * std::f32::consts::PI * dt / 27.32)
            .rem_euclid(2.0 * std::f32::consts::PI);
        let years = self.tick as f64 / (TICKS_PER_YEAR as f64);
        self.solar_lum_factor = (1.0 + 0.000002 * years as f32).clamp(0.98, 1.05);
        let core = ((self.mantle_temp_c - 1100.0) / 500.0).clamp(0.0, 1.0);
        let dip_dyn = (self.moon_phase * 0.37 + years as f32 * 0.05).sin() * 0.08;
        self.magnetic_dipole = (0.50 + 0.55 * core + dip_dyn).clamp(0.2, 1.25);
    }

    /// Daily M38 catastrophes: rare deterministic supervolcano, flood-basalt and
    /// asteroid events with global aerosol/impact-winter, fires and mortality.
    pub fn catastrophe_step(&mut self, dt_days: f32) {
        let n = self.n();
        let dt = dt_days.max(0.0);
        if dt <= 0.0 { return; }
        self.impact_winter = (self.impact_winter * (-dt / (2.5 * 365.0)).exp()).clamp(0.0, 1.0);
        if self.catastrophe_cooldown > 0 {
            self.catastrophe_cooldown = self.catastrophe_cooldown.saturating_sub(1);
            return;
        }
        let p_super = 1.0 / (120.0 * 365.25);
        let p_basalt = 1.0 / (180.0 * 365.25);
        let p_impact = 1.0 / (300.0 * 365.25);
        let h_super = hash_cell(self.seed, self.tick as usize, 0xCA70);
        let h_basalt = hash_cell(self.seed, self.tick as usize, 0xCA71);
        let h_impact = hash_cell(self.seed, self.tick as usize, 0xCA72);
        let nx = self.nx;
        let ny = self.ny;
        if h_super < p_super {
            let mut best = 0usize;
            let mut bv = 0.0f32;
            for i in 0..n {
                let s = self.hotspot_strength.get(i).copied().unwrap_or(0.0) * 0.0 + self.volcanism.get(i).copied().unwrap_or(0.0);
                if s > bv { bv = s; best = i; }
            }
            for i in 0..n {
                let w = if i == best { 1.2 } else { 0.0 };
                if self.volcanic_aerosol.len() == n {
                    self.volcanic_aerosol[i] = (self.volcanic_aerosol[i] + 0.22 + w).min(2.0);
                }
                if self.volcanism.len() == n && i == best { self.volcanism[i] = 1.0; }
            }
            if self.volcanism.len() == n && best < n {
                let x = best % nx; let y = best / nx;
                for dy in -2isize..=2 { for dx in -2isize..=2 {
                    let jx = (x as isize + dx).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + dy).clamp(0, ny as isize - 1) as usize;
                    self.elev[jy * nx + jx] += 180.0;
                    self.volcanism[jy * nx + jx] = 1.0;
                }}
            }
            self.co2_ppm = (self.co2_ppm + 12.0).clamp(50.0, 5000.0);
            self.methane_ppb = (self.methane_ppb + 35.0).clamp(300.0, 4000.0);
            self.catastrophe_count = self.catastrophe_count.saturating_add(1);
            self.catastrophe_cooldown = 365;
            self.add_event(EventKind::Geology, "Supervolcano eruption · stratospheric sulfate veil · global cooling & crop stress".into());
            return;
        }
        if h_basalt < p_basalt {
            let mut best = 0usize; let mut bv = 0.0f32;
            if self.hotspot_strength.len() > 0 {
                for h in 0..self.hotspot_strength.len() {
                    if self.hotspot_strength[h] > bv { bv = self.hotspot_strength[h]; best = h; }
                }
                if self.hotspot_center.len() >= 3 * (best + 1) {
                    let c = [self.hotspot_center[3 * best], self.hotspot_center[3 * best + 1], self.hotspot_center[3 * best + 2]];
                    let lat = c[2].clamp(-1.0, 1.0).asin().to_degrees();
                    let lon = c[1].atan2(c[0]).to_degrees();
                    let xi = (((lon + 180.0) / 360.0 * nx as f32).floor() as i32).clamp(0, nx as i32 - 1) as usize;
                    let yi = (((90.0 - lat) / 180.0 * ny as f32).floor() as i32).clamp(0, ny as i32 - 1) as usize;
                    for dy in -4isize..=4 { for dx in -4isize..=4 {
                        let jx = (xi as isize + dx).rem_euclid(nx as isize) as usize;
                        let jy = (yi as isize + dy).clamp(0, ny as isize - 1) as usize;
                        let j = jy * nx + jx;
                        self.elev[j] += 70.0;
                        self.volcanism[j] = 1.0;
                        if self.volcanic_aerosol.len() == n { self.volcanic_aerosol[j] = (self.volcanic_aerosol[j] + 0.4).min(2.0); }
                        self.co2_ppm = (self.co2_ppm + 0.8).clamp(50.0, 5000.0);
                    }}
                }
            }
            self.catastrophe_count = self.catastrophe_count.saturating_add(1);
            self.catastrophe_cooldown = 365;
            self.add_event(EventKind::Geology, "Flood-basalt province · mass volcanism, CO₂ & methane surge".into());
            return;
        }
        if h_impact < p_impact {
            let hx = hash_cell(self.seed, self.tick as usize, 0xCA73);
            let hy = hash_cell(self.seed, self.tick as usize, 0xCA74);
            let ix = (hx * nx as f32) as usize % nx;
            let iy = (hy * ny as f32) as usize % ny;
            let target = cell_unit(ix, iy, nx, ny);
            let impact_lat = row_lat_rad(iy, ny).to_degrees() as f32;
            let impact_lon = wrap_lon_deg(((ix as f32 + 0.5) / nx as f32 * 360.0 - 180.0).clamp(-180.0, 180.0));
            let cosr = (9.0f32.to_radians()).cos();
            for y in 0..ny {
                for x in 0..nx {
                    let i = y * nx + x;
                    let r = cell_unit(x, y, nx, ny);
                    let dot = dot3(r, target).clamp(-1.0, 1.0);
                    if dot > cosr {
                        let f = ((dot - cosr) / (1.0 - cosr)).clamp(0.0, 1.0);
                        let dep = f * f * 600.0;
                        self.elev[i] = (self.elev[i] - dep).clamp(-7500.0, 7500.0);
                        self.fire[i] = (self.fire.get(i).copied().unwrap_or(0.0) + 0.8 * f).min(1.0);
                        if f > 0.25 {
                            self.veg[i] *= 1.0 - 0.75 * f;
                            self.ice_thick[i] *= 1.0 - 0.7 * f;
                        }
                    }
                    if self.volcanic_aerosol.len() == n {
                        self.volcanic_aerosol[i] = (self.volcanic_aerosol[i] + 0.45).min(2.0);
                    }
                    if self.aerosol.len() == n {
                        self.aerosol[i] = (self.aerosol[i] + 0.35).clamp(0.0, AEROSOL_CAP);
                    }
                    if self.population.len() == n { self.population[i] *= 0.78; }
                    if self.veg.len() == n { self.veg[i] *= 0.82; }
                    if self.soil_microbe.len() == n && self.ocean[i] == 0 { self.soil_microbe[i] *= 0.7; }
                    if self.plankton.len() == n { self.plankton[i] *= 0.75; }
                    if self.fish.len() == n { self.fish[i] *= 0.75; }
                    if self.fish_top.len() == n { self.fish_top[i] *= 0.75; }
                    if self.herbivore.len() == n { self.herbivore[i] *= 0.75; }
                    if self.predator.len() == n { self.predator[i] *= 0.75; }
                }
            }
            self.impact_winter = self.impact_winter.max(0.85);
            self.co2_ppm = (self.co2_ppm + 8.0).clamp(50.0, 5000.0);
            self.catastrophe_count = self.catastrophe_count.saturating_add(1);
            self.catastrophe_cooldown = 730;
            self.add_event(
                EventKind::Geology,
                format!("Asteroid impact at {:.1}°N {:.1}°E · crater, wildfires, ejecta winter & mass mortality", impact_lat, impact_lon),
            );
            let _ = dt;
        }
    }

    /// M50 scenario presets.
    pub fn apply_scenario(&mut self, name: &str) -> Result<String, String> {
        let key = name.trim().to_lowercase();
        match key.as_str() {
            "snowball" => {
                self.co2_ppm = 100.0; self.methane_ppb = 420.0; self.impact_winter = 0.35;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 0.25);
                self.geo_solar = 0.0; self.geo_fertilize = 0.0; self.geo_drawdown = 0.0;
            }
            "hothouse" => {
                self.co2_ppm = 1800.0; self.methane_ppb = 2500.0; self.impact_winter = 0.0;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 0.0);
                self.geo_solar = 0.0; self.geo_fertilize = 0.0; self.geo_drawdown = 0.0;
            }
            "impact_winter" => {
                self.co2_ppm = 280.0; self.impact_winter = 0.90;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 1.2);
                self.aerosol.iter_mut().for_each(|v| *v = (*v + 0.5).min(AEROSOL_CAP));
            }
            "supervolcano" => {
                self.co2_ppm = (self.co2_ppm + 60.0).min(5000.0);
                self.methane_ppb = (self.methane_ppb + 150.0).min(4000.0);
                self.impact_winter = 0.30;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 1.3);
            }
            "geoengineering" => {
                self.geo_solar = 0.5; self.geo_fertilize = 0.5; self.geo_drawdown = 0.5;
            }
            "preindustrial" => {
                self.co2_ppm = 280.0; self.methane_ppb = 700.0; self.n2o_ppb = 270.0;
                self.impact_winter = 0.0;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 0.0);
                self.geo_solar = 0.0; self.geo_fertilize = 0.0; self.geo_drawdown = 0.0;
            }
            "custom" => {
                self.geo_solar = 0.0; self.geo_fertilize = 0.0; self.geo_drawdown = 0.0;
                self.impact_winter = 0.0;
                self.volcanic_aerosol.iter_mut().for_each(|v| *v = 0.0);
            }
            _ => return Err(format!("unknown scenario '{name}' (use snowball|hothouse|impact_winter|supervolcano|geoengineering|preindustrial|custom)")),
        }
        self.scenario = key.clone();
        let msg = format!("Scenario '{}' applied · CO2 {:.0} ppm · CH4 {:.0} ppb · winter {:.2} · geo {:.2}/{:.2}/{:.2}",
            key, self.co2_ppm, self.methane_ppb, self.impact_winter, self.geo_solar, self.geo_fertilize, self.geo_drawdown);
        self.add_event(EventKind::User, msg.clone());
        Ok(msg)
    }

    /// M42 conservation/layout audit summary.
    pub fn conservation_audit(&self) -> String {
        let n = self.n();
        let finite_ok = self.temp.iter().all(|v| v.is_finite())
            && self.elev.iter().all(|v| v.is_finite())
            && self.population.iter().all(|v| v.is_finite());
        format!(
            "Audit: finite={} atm_layout={} ocean_layout={} ocean_bgc={} m20_atm={} grids={} history={} events={} checkpoint_state_v24=true",
            finite_ok, self.atm_layout_ok(), self.ocean_layout_ok(), self.ocean_bgc_layout_ok(),
            self.atm_m20_layout_ok(), n, self.history.len(), self.events.len()
        )
    }

    /// M40 human-readable summary report for headless inspection.
    pub fn summary_report(&self) -> String {
        let m = &self.last_metrics;
        let (pl, fi, sc, fire, _exp, _nutr) = self.biosphere_stats();
        let (o2, ph, ndeep) = self.ocean_bgc_stats();
        let n = self.n().max(1) as f32;
        let mean_f = |v: &[f32]| v.iter().copied().sum::<f32>() / n;
        let mean_abs = |u: &[f32], v: &[f32]| -> f32 {
            u.iter().zip(v.iter()).map(|(a, b)| (a * a + b * b).sqrt()).sum::<f32>() / n
        };
        let fish_top_mean = self.fish_top.iter().copied().sum::<f32>() / n;
        format!(
            "TERRA report · {} · tick {} ({})\n\
             Climate: mean {:.2}°C · rain {:.2} mm/d · cloud {:.0}% · sea level {:+.1} m · CO2 {:.0} ppm · CH4 {:.0} ppb · N2O {:.0} ppb · ozone {:.1} DU\n\
             Ocean: O2 {:.1} mg/L · pH {:.2} · deep nutrient {:.2} · avalanche/sea ice {:.1}%\n\
             Biosphere: biomass {:.0} GtC · plankton {:.1} Gt · fish {:.1} Gt · apex-mean {:.2} · soil C {:.0} Gt · fire {:.1}% · diversity {:.0}% · land species {:.0} · ocean species {:.0}\n\
             Civilisation: pop {:.1}M · stage {} · dev {:.2} · stability {:.2} · infra {:.2} · urban {:.1}% · agri {:.1}% · trade {:.2} · energy {:.1} TW · wealth {:.2} · pollution {:.2} · unrest {:.2} · CO2 emission {:.2} GtC/yr · CH4 {:.2} GtC/yr · fishery {:.2} GtC/yr\n\
             Systems: storms {:.2} · volcanic aerosol {:.2} · seafloor weathering {:.2} GtC/yr · wetland CH4 {:.2} GtC/yr · mantle {:.0}°C · flow {:.1} · moon phase {:.2} rad · solar {:.5} · dipole {:.2} · catastrophes {} · impact winter {:.2} · geo S/F/D {:.2}/{:.2}/{:.2}
             Scenario: {} · {} 
             Alerts: {}",
            self.name, self.tick, date_label(self.tick),
            m.mean_temp_c, m.mean_precip_mm_day, m.cloud_fraction * 100.0, self.total_sea_level_m(),
            self.co2_ppm, self.methane_ppb, self.n2o_ppb,
            mean_f(&self.ozone_col),
            o2, ph, ndeep, m.ice_fraction * 100.0,
            m.total_biomass_gt, pl, fi, fish_top_mean, sc, fire * 100.0, mean_f(&self.biodiversity) * 100.0,
            self.land_species_total, self.ocean_species_total,
            self.civ_pop_millions, self.civ_stage, self.civ_dev_mean,
            mean_f(&self.civ_stability), mean_f(&self.civ_infra), mean_f(&self.urban) * 100.0,
            self.civ_agri_fraction * 100.0, self.civ_trade_index, self.civ_energy_tw,
            mean_f(&self.civ_wealth), mean_f(&self.civ_pollution), mean_f(&self.civ_unrest),
            self.civ_emissions_gtc_yr, self.civ_methane_gtc_yr, self.fishery_harvest_gtc_yr,
            mean_f(&self.storm_activity), mean_f(&self.volcanic_aerosol),
            self.seafloor_weathering_gtc_yr, self.wetland_methane_gtc_yr,
            self.mantle_temp_c, mean_abs(&self.mantle_u, &self.mantle_v),
            self.moon_phase, self.solar_lum_factor, self.magnetic_dipole,
            self.catastrophe_count, self.impact_winter, self.geo_solar, self.geo_fertilize, self.geo_drawdown,
            self.scenario, self.conservation_audit(), self.alert_summary()
        )
    }

    /// M44 alert summary for dashboard/report.
    pub fn alert_summary(&self) -> String {
        let m = &self.last_metrics;
        let mut a: Vec<String> = Vec::new();
        if m.mean_temp_c < 5.0 { a.push(format!("cold climate {:.1}°C", m.mean_temp_c)); }
        if m.mean_temp_c > 24.0 { a.push(format!("hot climate {:.1}°C", m.mean_temp_c)); }
        if self.co2_ppm < 150.0 { a.push(format!("low CO2 {:.0} ppm", self.co2_ppm)); }
        if self.impact_winter > 0.25 { a.push(format!("impact winter {:.2}", self.impact_winter)); }
        let unrest = self.civ_unrest.iter().copied().sum::<f32>() / self.n().max(1) as f32;
        if unrest > 0.5 { a.push(format!("civil unrest {:.2}", unrest)); }
        if a.is_empty() { "none".into() } else { a.join("; ") }
    }

    /// Full 3-D ocean circulation update: baroclinic thermal-wind shear
    /// anchored to surface currents, horizontal semi-Lagrangian advection of
    /// T/S/nutrients/O2 on all 32 levels in one parallel column pass, and
    /// deep-current diagnostics. Runs every OCEAN_CIRV_STRIDE ticks (4 days).
    pub fn ocean_circulation_step(&mut self, dt_days: f32) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        if !self.ocean_layout_ok() || !self.ocean_bgc_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let coslat = row_coslat(ny);
        let sinlat = row_sinlat(ny);
        let dt_s = dt_days.max(0.0) as f64 * 86400.0;
        let (curr_u, curr_v) = self.compute_surface_currents(&coslat, &sinlat);
        let omega = 7.2921e-5f64;
        let fmin = 2.0 * omega * 15.0f64.to_radians().sin();
        let g = 9.81f64;
        let rho0 = 1025.0f64;
        let scale = OCEAN_THERMAL_WIND_SCALE as f64;
        let ocean = &self.ocean;
        let temp = &self.temp;
        let ot = &self.ocean_t;
        let os = &self.ocean_s;
        let on = &self.ocean_nutr_col;
        let oo = &self.ocean_o2_col;
        let od = &self.ocean_dic_col;
        let oa = &self.ocean_alk_col;
        let opc = &self.ocean_p_col;
        let ofc = &self.ocean_fe_col;
        let have_carbon_cols = od.len() == n * l && oa.len() == n * l;
        let have_pf_cols = opc.len() == n * l && ofc.len() == n * l;
        let mut new_temp = temp.clone();
        let mut new_ot = vec![0.0f32; n * (l - 1)];
        let mut new_os = vec![0.0f32; n * l];
        let mut new_on = vec![0.0f32; n * l];
        let mut new_oo = vec![0.0f32; n * l];
        let mut new_od = vec![0.0f32; n * l];
        let mut new_oa = vec![0.0f32; n * l];
        let mut new_opc = vec![0.0f32; n * l];
        let mut new_ofc = vec![0.0f32; n * l];
        let mut new_du = vec![0.0f32; n];
        let mut new_dv = vec![0.0f32; n];
        new_temp
            .par_iter_mut()
            .zip(new_ot.par_chunks_mut(l - 1))
            .zip(new_os.par_chunks_mut(l))
            .zip(new_on.par_chunks_mut(l))
            .zip(new_oo.par_chunks_mut(l))
            .zip(new_od.par_chunks_mut(l))
            .zip(new_oa.par_chunks_mut(l))
            .zip(new_opc.par_chunks_mut(l))
            .zip(new_ofc.par_chunks_mut(l))
            .zip(new_du.par_iter_mut())
            .zip(new_dv.par_iter_mut())
            .enumerate()
            .for_each(|(i, ((((((((((ts_slot, tsub), scol), ncol), ocol), dcol), acol), pcol), fcol), du_slot), dv_slot))| {
                if ocean[i] == 0 {
                    *du_slot = 0.0;
                    *dv_slot = 0.0;
                    return;
                }
                let x = i % nx;
                let y = i / nx;
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let lat = row_lat_rad(y, ny);
                let cl = (lat.cos() as f64).max(0.15);
                let f = 2.0 * omega * lat.sin();
                let feff = if f >= 0.0 { f.max(fmin) } else { f.min(-fmin) };
                let mut u_prev = curr_u[i];
                let mut v_prev = curr_v[i];
                let mut deep_u = 0.0f32;
                let mut deep_v = 0.0f32;
                for k in 0..l {
                    let (u, v) = if k == 0 {
                        (u_prev, v_prev)
                    } else {
                        let rho = |cx: usize, cy: usize| -> f64 {
                            let j = cy * nx + cx;
                            if ocean[j] == 0 {
                                return 1025.0;
                            }
                            let tj = if k == 0 { temp[j] } else { ot[j * (l - 1) + (k - 1)] };
                            let sj = os[j * l + k];
                            1025.0 * (1.0 - OCEAN_RHO_ALPHA as f64 * (tj as f64 - 15.0)
                                + OCEAN_RHO_BETA as f64 * (sj as f64 - 35.0))
                        };
                        let drdx = (rho(xp, y) - rho(xm, y)) / (2.0 * R_EARTH_M * dlon * cl);
                        let drdyn = (rho(x, yn) - rho(x, ys)) / (2.0 * R_EARTH_M * dlat);
                        let dz_sep = 0.5 * (ocean_dz(k - 1) + ocean_dz(k)) as f64;
                        let du = (g / (feff * rho0)) * drdyn * dz_sep * scale;
                        let dv = -(g / (feff * rho0)) * drdx * dz_sep * scale;
                        let un = (u_prev as f64 + du).clamp(-0.30, 0.30) as f32;
                        let vn = (v_prev as f64 + dv).clamp(-0.30, 0.30) as f32;
                        u_prev = un;
                        v_prev = vn;
                        (un, vn)
                    };
                    if k >= 8 {
                        deep_u += u / 24.0;
                        deep_v += v / 24.0;
                    }
                    let sx = x as f64 - u as f64 * dt_s / (R_EARTH_M * dlon * cl);
                    let sy = (y as f64 - v as f64 * dt_s / (R_EARTH_M * dlat)).clamp(0.0, (ny - 1) as f64);
                    let x0f = sx.floor();
                    let fx = (sx - x0f) as f32;
                    let x0 = x0f.rem_euclid(nx as f64) as usize;
                    let x1 = (x0 + 1) % nx;
                    let y0 = sy.floor() as usize;
                    let y1 = (y0 + 1).min(ny - 1);
                    let fy = (sy - y0 as f64) as f32;
                    let i00 = y0 * nx + x0;
                    let i10 = y0 * nx + x1;
                    let i01 = y1 * nx + x0;
                    let i11 = y1 * nx + x1;
                    let m00 = ocean[i00] as f32;
                    let m10 = ocean[i10] as f32;
                    let m01 = ocean[i01] as f32;
                    let m11 = ocean[i11] as f32;
                    let x0w = 1.0 - fx;
                    let y0w = 1.0 - fy;
                    let w00 = x0w * y0w;
                    let w10 = fx * y0w;
                    let w01 = x0w * fy;
                    let w11 = fx * fy;
                    let wm = w00 * m00 + w10 * m10 + w01 * m01 + w11 * m11;
                    let (mut nt, mut ns, mut nn, mut no, mut nd, mut na, mut np, mut nf) = (
                        if k == 0 { temp[i] } else { ot[i * (l - 1) + (k - 1)] },
                        os[i * l + k],
                        on[i * l + k],
                        oo[i * l + k],
                        if have_carbon_cols { od[i * l + k] } else { 0.0 },
                        if have_carbon_cols { oa[i * l + k] } else { 0.0 },
                        if have_pf_cols { opc[i * l + k] } else { 0.0 },
                        if have_pf_cols { ofc[i * l + k] } else { 0.0 },
                    );
                    if wm > 0.2 {
                        let inv = 1.0 / wm;
                        let comb = |v00: f32, v10: f32, v01: f32, v11: f32| -> f32 {
                            (w00 * m00 * v00 + w10 * m10 * v10 + w01 * m01 * v01 + w11 * m11 * v11) * inv
                        };
                        nt = if k == 0 {
                            comb(temp[i00], temp[i10], temp[i01], temp[i11])
                        } else {
                            comb(
                                ot[i00 * (l - 1) + (k - 1)],
                                ot[i10 * (l - 1) + (k - 1)],
                                ot[i01 * (l - 1) + (k - 1)],
                                ot[i11 * (l - 1) + (k - 1)],
                            )
                        };
                        ns = comb(os[i00 * l + k], os[i10 * l + k], os[i01 * l + k], os[i11 * l + k]);
                        nn = comb(on[i00 * l + k], on[i10 * l + k], on[i01 * l + k], on[i11 * l + k]);
                        no = comb(oo[i00 * l + k], oo[i10 * l + k], oo[i01 * l + k], oo[i11 * l + k]);
                        if have_carbon_cols {
                            nd = comb(od[i00 * l + k], od[i10 * l + k], od[i01 * l + k], od[i11 * l + k]);
                            na = comb(oa[i00 * l + k], oa[i10 * l + k], oa[i01 * l + k], oa[i11 * l + k]);
                        }
                        if have_pf_cols {
                            np = comb(opc[i00 * l + k], opc[i10 * l + k], opc[i01 * l + k], opc[i11 * l + k]);
                            nf = comb(ofc[i00 * l + k], ofc[i10 * l + k], ofc[i01 * l + k], ofc[i11 * l + k]);
                        }
                    }
                    let (tmin, tmax) = if k == 0 { (-3.0, 45.0) } else { (-2.0, 40.0) };
                    nt = nt.clamp(tmin, tmax);
                    ns = ns.clamp(5.0, 55.0);
                    nn = nn.clamp(0.0, 10.0);
                    no = no.clamp(0.0, 18.0);
                    if have_carbon_cols {
                        nd = nd.clamp(1400.0, 3400.0);
                        na = na.clamp(1500.0, 3200.0);
                        dcol[k] = nd;
                        acol[k] = na;
                    }
                    if have_pf_cols {
                        pcol[k] = np.clamp(0.0, OCEAN_P_CAP);
                        fcol[k] = nf.clamp(0.0, OCEAN_FE_CAP);
                    }
                    if k == 0 {
                        *ts_slot = nt;
                    } else {
                        tsub[k - 1] = nt;
                    }
                    scol[k] = ns;
                    ncol[k] = nn;
                    ocol[k] = no;
                }
                *du_slot = deep_u;
                *dv_slot = deep_v;
            });
        self.temp = new_temp;
        self.ocean_t = new_ot;
        self.ocean_s = new_os;
        self.ocean_nutr_col = new_on;
        self.ocean_o2_col = new_oo;
        if self.ocean_dic_col.len() == n * l && self.ocean_alk_col.len() == n * l {
            self.ocean_dic_col = new_od;
            self.ocean_alk_col = new_oa;
            let odc = &self.ocean_dic_col;
            let oac = &self.ocean_alk_col;
            for i in 0..n {
                if self.ocean[i] == 1 {
                    self.ocean_dic[i] = odc[i * l].clamp(1400.0, 3200.0);
                    self.ocean_alk[i] = oac[i * l].clamp(1500.0, 3000.0);
                }
            }
        }
        if self.ocean_p_col.len() == n * l && self.ocean_fe_col.len() == n * l {
            self.ocean_p_col = new_opc;
            self.ocean_fe_col = new_ofc;
        }
        self.ocean_deep_u = new_du;
        self.ocean_deep_v = new_dv;
    }

    /// Daily 3-D ocean column step. Public wrapper kept for tests/examples
    /// (runs with zero wind-curl upwelling boost).
    pub fn ocean_columns_step(&mut self, dt_days: f32) {
        let n = self.n();
        let zero = vec![0.0f32; n];
        self.ocean_columns_step_upw(dt_days, &zero);
    }

    /// Daily 3-D ocean column step: freshwater surface salinity tendency,
    /// implicit vertical diffusion of T/S/nutrients/O2, convective overturning,
    /// oxygen air-sea exchange, wind-curl nutrient/O2 upwelling entrainment,
    /// and sinking-particle remineralisation + oxygen consumption.
    fn ocean_columns_step_upw(&mut self, dt_days: f32, upw: &[f32]) {
        let l = OCEAN_LAYERS;
        if !self.ocean_layout_ok() {
            return;
        }
        let n = self.n();
        let have_bgc = self.ocean_bgc_layout_ok();
        if !have_bgc {
            // Ensure arrays exist so the shared column loop can run safely.
            self.init_ocean_bgc();
        }
        let have_bgc = self.ocean_bgc_layout_ok();
        let dz: [f32; OCEAN_LAYERS] = std::array::from_fn(|k| ocean_dz(k));
        let dt_sec = dt_days as f64 * 86400.0;
        let tidal_boost = 1.0 + 0.22 * (0.5 + 0.5 * self.moon_phase.cos()) as f64;
        let mut a = [0.0f32; OCEAN_LAYERS];
        for k in 1..l {
            let kk = k as f64;
            let kdiff = (1.5e-5 + 7.0e-4 * (-((kk - 1.0) / 2.0)).exp()
                + 4.0e-5 * (kk / 31.0) * (kk / 31.0)) * tidal_boost;
            let dzh = 0.5 * (dz[k - 1] + dz[k]) as f64;
            a[k] = (kdiff * dt_sec / dzh) as f32;
        }
        let mut lo = [0.0f32; OCEAN_LAYERS];
        let mut up = [0.0f32; OCEAN_LAYERS];
        let mut diag = [0.0f32; OCEAN_LAYERS];
        for k in 0..l {
            let dzrow = dz[k];
            let top = if k > 0 { a[k] / dzrow } else { 0.0 };
            let bot = if k + 1 < l { a[k + 1] / dzrow } else { 0.0 };
            lo[k] = if k > 0 { -top } else { 0.0 };
            up[k] = if k + 1 < l { -bot } else { 0.0 };
            diag[k] = 1.0 + top + bot;
        }
        let zero_upw = if upw.len() == n { None } else { Some(vec![0.0f32; n]) };
        let upw_ref: &[f32] = if upw.len() == n { upw } else { zero_upw.as_deref().unwrap() };

        if self.ocean_dic_col.len() != n * l || self.ocean_alk_col.len() != n * l {
            self.init_extensions();
        }
        let have_cc = self.ocean_dic_col.len() == n * l && self.ocean_alk_col.len() == n * l;
        let ocean = &self.ocean;
        let evap = &self.evap;
        let precip = &self.precip;
        let ice = &self.ice;
        let export_n = &self.ocean_export_n;
        let ocean_t = &mut self.ocean_t;
        let ocean_s = &mut self.ocean_s;
        let temp = &mut self.temp;
        let ocean_nutr_col = &mut self.ocean_nutr_col;
        let ocean_o2_col = &mut self.ocean_o2_col;
        let ocean_dic_col = &mut self.ocean_dic_col;
        let ocean_alk_col = &mut self.ocean_alk_col;
        temp.par_iter_mut()
            .zip(ocean_t.par_chunks_mut(l - 1))
            .zip(ocean_s.par_chunks_mut(l))
            .zip(ocean_nutr_col.par_chunks_mut(l))
            .zip(ocean_o2_col.par_chunks_mut(l))
            .zip(ocean_dic_col.par_chunks_mut(l))
            .zip(ocean_alk_col.par_chunks_mut(l))
            .zip(ocean.par_iter())
            .zip(evap.par_iter())
            .zip(precip.par_iter())
            .zip(ice.par_iter())
            .zip(upw_ref.par_iter())
            .zip(export_n.par_iter())
            .for_each(|((((((((((((tsurf, tsub), scol), ncol), ocol), dcol), acol), &oc), &ev), &pr), &ic), &uw), &ex)| {
                    if oc == 0 {
                        for k in 0..l {
                            ncol[k] = 0.0;
                            ocol[k] = 0.0;
                            dcol[k] = 0.0;
                            acol[k] = 0.0;
                        }
                        return;
                    }
                    let mut t = [0.0f32; OCEAN_LAYERS];
                    let mut s = [0.0f32; OCEAN_LAYERS];
                    let mut nv = [0.0f32; OCEAN_LAYERS];
                    let mut ov = [0.0f32; OCEAN_LAYERS];
                    let mut dv = [0.0f32; OCEAN_LAYERS];
                    let mut av = [0.0f32; OCEAN_LAYERS];
                    t[0] = *tsurf;
                    for k in 1..l {
                        t[k] = tsub[k - 1];
                    }
                    for k in 0..l {
                        s[k] = scol[k];
                        nv[k] = ncol[k].clamp(0.0, 10.0);
                        ov[k] = ocol[k].clamp(0.0, 18.0);
                        dv[k] = if have_cc { dcol[k].clamp(1400.0, 3400.0) } else { 2000.0 };
                        av[k] = if have_cc { acol[k].clamp(1500.0, 3200.0) } else { 2350.0 };
                    }
                    // Surface freshwater flux and air-sea O2 equilibration.
                    let fw = (ev - pr) * 0.001 / OCEAN_MIXED_DZ * dt_days;
                    s[0] = (s[0] * (1.0 + fw)).clamp(5.0, 55.0);
                    let o2sat = oxygen_saturation(t[0]);
                    let gas = (OCEAN_O2_GAS_RATE * dt_days * (1.0 - 0.85 * ic.clamp(0.0, 1.0))).clamp(0.0, 1.0);
                    ov[0] = (ov[0] + (o2sat - ov[0]) * gas).clamp(0.0, 18.0);
                    // Implicit vertical diffusion for heat, salt, nutrients and oxygen.
                    let rhs_t = t;
                    let rhs_s = s;
                    let rhs_n = nv;
                    let rhs_o = ov;
                    let rhs_d = dv;
                    let rhs_a = av;
                    let mut t_new = solve_tridiag32(&diag, &lo, &up, &rhs_t);
                    let mut s_new = solve_tridiag32(&diag, &lo, &up, &rhs_s);
                    let mut n_new = solve_tridiag32(&diag, &lo, &up, &rhs_n);
                    let mut o_new = solve_tridiag32(&diag, &lo, &up, &rhs_o);
                    let mut d_new = solve_tridiag32(&diag, &lo, &up, &rhs_d);
                    let mut a_new = solve_tridiag32(&diag, &lo, &up, &rhs_a);
                    // Convective adjustment mixes all four tracers together.
                    const ALPHA: f32 = 2.5e-4;
                    const BETA: f32 = 7.5e-4;
                    for _ in 0..8 {
                        let mut changed = false;
                        for k in 0..(l - 1) {
                            let rho_a = -ALPHA * (t_new[k] - 15.0) + BETA * (s_new[k] - 35.0);
                            let rho_b = -ALPHA * (t_new[k + 1] - 15.0) + BETA * (s_new[k + 1] - 35.0);
                            if rho_a > rho_b + 0.004 {
                                let w0 = dz[k] / (dz[k] + dz[k + 1]);
                                let w1 = 1.0 - w0;
                                let tm = t_new[k] * w0 + t_new[k + 1] * w1;
                                let sm = s_new[k] * w0 + s_new[k + 1] * w1;
                                let nm = n_new[k] * w0 + n_new[k + 1] * w1;
                                let om = o_new[k] * w0 + o_new[k + 1] * w1;
                                let dm = d_new[k] * w0 + d_new[k + 1] * w1;
                                let am = a_new[k] * w0 + a_new[k + 1] * w1;
                                t_new[k] = tm;
                                t_new[k + 1] = tm;
                                s_new[k] = sm;
                                s_new[k + 1] = sm;
                                n_new[k] = nm;
                                n_new[k + 1] = nm;
                                o_new[k] = om;
                                o_new[k + 1] = om;
                                d_new[k] = dm;
                                d_new[k + 1] = dm;
                                a_new[k] = am;
                                a_new[k + 1] = am;
                                changed = true;
                            }
                        }
                        if !changed {
                            break;
                        }
                    }
                    // Background thermocline exchange + wind-curl upwelling
                    // entrainment from the deep ocean below ~550 m, removing
                    // water evenly (mass-conserving) from the deep layer pool.
                    let uwc = uw.clamp(0.0, 1.0);
                    let k_up = OCEAN_BGC_UPWELL_LEVEL.min(l - 1);
                    let mut deep_thick = 0.0f32;
                    let mut deep_n_sum = 0.0f32;
                    let mut deep_o_sum = 0.0f32;
                    let mut deep_d_sum = 0.0f32;
                    let mut deep_a_sum = 0.0f32;
                    for k in k_up..l {
                        deep_thick += dz[k];
                        deep_n_sum += dz[k] * n_new[k];
                        deep_o_sum += dz[k] * o_new[k];
                        deep_d_sum += dz[k] * d_new[k];
                        deep_a_sum += dz[k] * a_new[k];
                    }
                    let deep_n_conc = if deep_thick > 0.0 { deep_n_sum / deep_thick } else { n_new[k_up] };
                    let deep_o_conc = if deep_thick > 0.0 { deep_o_sum / deep_thick } else { o_new[k_up] };
                    let deep_d_conc = if deep_thick > 0.0 { deep_d_sum / deep_thick } else { d_new[k_up] };
                    let deep_a_conc = if deep_thick > 0.0 { deep_a_sum / deep_thick } else { a_new[k_up] };
                    let rate_n = (OCEAN_NUTRIENT_BG_MIX + OCEAN_NUTRIENT_UPWELL_RATE * uwc) * dt_days;
                    let dn = rate_n * (deep_n_conc - n_new[0]);
                    n_new[0] = (n_new[0] + dn).clamp(0.0, 10.0);
                    let rate_o = (OCEAN_O2_BG_MIX + OCEAN_O2_UPWELL_RATE * uwc) * dt_days;
                    let do_ = rate_o * (deep_o_conc - o_new[0]);
                    o_new[0] = (o_new[0] + do_).clamp(0.0, 18.0);
                    let rate_c = (OCEAN_NUTRIENT_BG_MIX * 0.6 + OCEAN_NUTRIENT_UPWELL_RATE * 0.5 * uwc) * dt_days;
                    let dd = rate_c * (deep_d_conc - d_new[0]);
                    let da = rate_c * (deep_a_conc - a_new[0]);
                    d_new[0] = (d_new[0] + dd).clamp(1400.0, 3400.0);
                    a_new[0] = (a_new[0] + da).clamp(1500.0, 3200.0);
                    if deep_thick > 0.0 {
                        let sub_n = dn * (dz[0] / deep_thick);
                        let sub_o = do_ * (dz[0] / deep_thick);
                        let sub_d = dd * (dz[0] / deep_thick);
                        let sub_a = da * (dz[0] / deep_thick);
                        for k in k_up..l {
                            n_new[k] = (n_new[k] - sub_n).clamp(0.0, 10.0);
                            o_new[k] = (o_new[k] - sub_o).clamp(0.0, 18.0);
                            d_new[k] = (d_new[k] - sub_d).clamp(1400.0, 3400.0);
                            a_new[k] = (a_new[k] - sub_a).clamp(1500.0, 3200.0);
                        }
                    }
                    // Sinking export remineralisation: consume O2 and regenerate
                    // nutrients at depth along an exponential depth profile.
                    let exf = ex.max(0.0);
                    if exf > 0.0 {
                        let surf_remin_conc = (exf * (0.35 / 0.65)) / OCEAN_MIXED_DZ * dt_days;
                        o_new[0] = (o_new[0] - O2_PER_N_MG_L * surf_remin_conc).clamp(0.0, 18.0);
                        let mut depth_top = dz[0];
                        let mut flux_top = exf * (-depth_top / OCEAN_REMIN_DEPTH_M).exp();
                        for k in 1..l {
                            let depth_bot = depth_top + dz[k];
                            let flux_bot = exf * (-depth_bot / OCEAN_REMIN_DEPTH_M).exp();
                            let remin_m2 = (flux_top - flux_bot).max(0.0) * dt_days;
                            let remin_conc = remin_m2 / dz[k];
                            n_new[k] = (n_new[k] + remin_conc).clamp(0.0, 10.0);
                            o_new[k] = (o_new[k] - O2_PER_N_MG_L * remin_conc).clamp(0.0, 18.0);
                            d_new[k] = (d_new[k] + 6.8 * remin_conc).clamp(1400.0, 3400.0);
                            a_new[k] = (a_new[k] + 3.0 * remin_conc).clamp(1500.0, 3200.0);
                            flux_top = flux_bot;
                            depth_top = depth_bot;
                        }
                    }
                    *tsurf = t_new[0].clamp(-3.0, 45.0);
                    for k in 1..l {
                        tsub[k - 1] = t_new[k].clamp(-2.0, 40.0);
                    }
                    for k in 0..l {
                        scol[k] = s_new[k].clamp(5.0, 55.0);
                        ncol[k] = n_new[k].clamp(0.0, 10.0);
                        ocol[k] = o_new[k].clamp(0.0, 18.0);
                        if have_cc {
                            dcol[k] = d_new[k].clamp(1400.0, 3400.0);
                            acol[k] = a_new[k].clamp(1500.0, 3200.0);
                        }
                    }
                });

        // M33 vertical diffusion/mixing for 3-D phosphate and iron columns.
        if self.ocean_p_col.len() == n * l && self.ocean_fe_col.len() == n * l {
            let ocean_ref = &self.ocean;
            let opc = &mut self.ocean_p_col;
            let ofc = &mut self.ocean_fe_col;
            let ocean_p_s = &mut self.ocean_p;
            let ocean_fe_s = &mut self.ocean_fe;
            opc.par_chunks_mut(l)
                .zip(ofc.par_chunks_mut(l))
                .zip(ocean_p_s.par_iter_mut())
                .zip(ocean_fe_s.par_iter_mut())
                .enumerate()
                .for_each(|(i, (((pc, fc), ps), fs))| {
                    if ocean_ref[i] == 0 {
                        for k in 0..l { pc[k] = 0.0; fc[k] = 0.0; }
                        *ps = 0.0; *fs = 0.0;
                        return;
                    }
                    let mut pv = [0.0f32; OCEAN_LAYERS];
                    let mut fv = [0.0f32; OCEAN_LAYERS];
                    for k in 0..l {
                        pv[k] = pc[k].clamp(0.0, OCEAN_P_CAP);
                        fv[k] = fc[k].clamp(0.0, OCEAN_FE_CAP);
                    }
                    let pn = solve_tridiag32(&diag, &lo, &up, &pv);
                    let fn_ = solve_tridiag32(&diag, &lo, &up, &fv);
                    for k in 0..l {
                        pc[k] = pn[k].clamp(0.0, OCEAN_P_CAP);
                        fc[k] = fn_[k].clamp(0.0, OCEAN_FE_CAP);
                    }
                    *ps = pc[0];
                    *fs = fc[0];
                });
        }
        if have_bgc {
            // Sync 2-D surface mirrors (O2, pH, nutrient) and diagnostic deep nutrient mean.
            let co2 = self.co2_ppm;
            let World { ocean_nutr_col, ocean_o2_col, ocean_nutr, ocean_o2, ocean_ph, ocean, temp, .. } = self;
            ocean_nutr
                .par_iter_mut()
                .zip(ocean_o2.par_iter_mut())
                .zip(ocean_ph.par_iter_mut())
                .zip(ocean_nutr_col.par_chunks(l))
                .zip(ocean_o2_col.par_chunks(l))
                .zip(ocean.par_iter())
                .zip(temp.par_iter())
                .for_each(|((((((on, oo), op), nc), oc), &ocn), &tp)| {
                    if ocn == 1 {
                        let surf_n = nc[0].clamp(0.0, 10.0);
                        *on = surf_n;
                        *oo = oc[0].clamp(0.0, 18.0);
                        *op = ocean_ph_value(co2, tp, surf_n);
                    } else {
                        *on = 0.0;
                        *oo = 0.0;
                        *op = 0.0;
                    }
                });
            let (sum, cnt): (f64, f64) = (0..n)
                .into_par_iter()
                .filter(|&i| self.ocean[i] == 1)
                .map(|i| {
                    let off = i * l;
                    let mut ns = 0.0f64;
                    let mut ws = 0.0f64;
                    for k in 4..l {
                        let w = ocean_dz(k) as f64;
                        ns += w * self.ocean_nutr_col[off + k] as f64;
                        ws += w;
                    }
                    (if ws > 0.0 { ns / ws } else { 0.0 }, 1.0)
                })
                .reduce(|| (0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
            if cnt > 0.0 {
                self.ocean_nutr_deep = (sum / cnt) as f32;
            }
        }
    }

    /// Initialise the ice-sheet, sea-level and carbon-cycle state. Used for
    /// new worlds and when migrating older checkpoints (v1-v3).
    pub fn init_cryosphere_carbon(&mut self) {
        let n = self.n();
        self.ice_thick = vec![0.0f32; n];
        self.sea_level_m = 0.0;
        if self.ocean_c_surface_gt <= 0.0 {
            self.ocean_c_surface_gt = OCEAN_C_SURF_INIT_GT;
        }
        if self.ocean_c_deep_gt <= 0.0 {
            self.ocean_c_deep_gt = OCEAN_C_DEEP_INIT_GT;
        }
        self.co2_ppm = self.co2_ppm.clamp(50.0, 5000.0);
        if self.co2_history.is_empty() {
            self.co2_history.push(self.co2_ppm);
        }
        if self.sea_level_history.is_empty() {
            self.sea_level_history.push(0.0);
        }
    }

    pub fn row_areas(&self) -> Vec<f64> {
        let dsin = row_dsin(self.ny);
        (0..self.ny).map(|y| row_area_m2(y, self.nx, self.ny, &dsin)).collect()
    }

    /// Effective total sea level (eustatic + steric) used for coastlines.
    #[inline]
    pub fn total_sea_level_m(&self) -> f32 {
        self.sea_level_m + self.steric_sea_level_m
    }

    /// Depth-weighted mean ocean temperature and salinity over all ocean columns.
    fn ocean_mean_ts(&self) -> (f32, f32) {
        let n = self.n();
        let l = OCEAN_LAYERS;
        if !self.ocean_layout_ok() {
            return (15.0, 35.0);
        }
        let dz0 = ocean_dz(0) as f64;
        let (st, ss, sw): (f64, f64, f64) = (0..n)
            .into_par_iter()
            .filter(|&i| self.ocean[i] == 1)
            .map(|i| {
                let mut tsum = dz0 * self.temp[i] as f64;
                let mut ssum = dz0 * self.ocean_s[i * l] as f64;
                let mut wsum = dz0;
                for k in 1..l {
                    let w = ocean_dz(k) as f64;
                    tsum += w * self.ocean_t[i * (l - 1) + (k - 1)] as f64;
                    ssum += w * self.ocean_s[i * l + k] as f64;
                    wsum += w;
                }
                (tsum, ssum, wsum)
            })
            .reduce(|| (0.0, 0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2));
        if sw > 0.0 {
            ((st / sw) as f32, (ss / sw) as f32)
        } else {
            (15.0, 35.0)
        }
    }

    /// Land-ice flow (multi-donor flux), basal-sliding mobility, calving,
    /// glacial isostatic adjustment and eustatic/steric sea level. Runs every
    /// ICE_STRIDE ticks (5 sim days).
    pub fn ice_sheets_step(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        if self.ice_thick.len() != n {
            self.ice_thick = vec![0.0f32; n];
        }
        if self.gia.len() != n {
            self.gia = vec![0.0f32; n];
        }
        let areas = self.row_areas();
        let coslat = row_coslat(ny);
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let dt_days = ICE_STRIDE as f64 * 0.25;

        let mut old_vol = 0.0f64;
        let mut ocean_area = 0.0f64;
        for y in 0..ny {
            let a = areas[y];
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    ocean_area += a;
                } else {
                    old_vol += self.ice_thick[i] as f64 * a;
                }
            }
        }

        // Multi-donor ice flow down the ice-surface gradient with basal sliding.
        let mut dvol = vec![0.0f64; n];
        let mut calved_vol = 0.0f64;
        for y in 0..ny {
            let a = areas[y];
            let cl = coslat[y] as f64;
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                let th = self.ice_thick[i];
                if self.ocean[i] == 1 || th <= 0.01 {
                    continue;
                }
                let h = self.elev[i] + th;
                let mut drops = [0.0f64; 8];
                let mut js = [0usize; 8];
                let mut sum_drop = 0.0f64;
                let mut count = 0usize;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    if j == i {
                        continue;
                    }
                    let hj = if self.ocean[j] == 1 {
                        self.elev[j] - 400.0
                    } else {
                        self.elev[j] + self.ice_thick[j]
                    };
                    let drop = (h - hj) as f64;
                    if drop > 0.0 {
                        let dx = R_EARTH_M * dlon * cl.max(0.15) * DX[d] as f64;
                        let dy = R_EARTH_M * dlat * DY[d] as f64;
                        let dist = (dx * dx + dy * dy).sqrt().max(1.0);
                        let w = (drop / dist).clamp(0.0, 0.5);
                        drops[count] = w;
                        js[count] = j;
                        sum_drop += w;
                        count += 1;
                    }
                }
                if count > 0 && sum_drop > 0.0 {
                    let slide = 1.0 + 1.6 * ((self.temp[i] + 8.0) / 18.0).clamp(0.0, 1.0);
                    let avg_slope = sum_drop / count as f64;
                    let frac = (ICE_FLOW_K as f64 * avg_slope * slide as f64 * dt_days as f64).clamp(0.0, ICE_CALVE_FRAC as f64);
                    let vol = th as f64 * a * frac;
                    dvol[i] -= vol;
                    for k in 0..count {
                        let j = js[k];
                        let share = drops[k] / sum_drop;
                        if self.ocean[j] == 0 {
                            dvol[j] += vol * share;
                        } else {
                            calved_vol += vol * share;
                        }
                    }
                }
            }
        }
        let mut new_vol = 0.0f64;
        for y in 0..ny {
            let a = areas[y];
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    self.ice_thick[i] = 0.0;
                } else {
                    let nt = (self.ice_thick[i] as f64 + dvol[i] / a).clamp(0.0, 4000.0) as f32;
                    self.ice_thick[i] = nt;
                    new_vol += nt as f64 * a;
                }
            }
        }

        // Glacial isostatic adjustment: loaded crust depresses, unloaded rebounds.
        for i in 0..n {
            let target = -0.06 * self.ice_thick[i];
            let dg = (target - self.gia[i]) * GIAA_RATE;
            if dg.abs() > 1e-7 {
                self.gia[i] = (self.gia[i] + dg).clamp(-400.0, 120.0);
                self.elev[i] = (self.elev[i] + dg).clamp(-7500.0, 7000.0);
            }
        }

        // Eustatic sea level: water released from land ice raises the sea.
        let mut dsea = 0.0f32;
        if ocean_area > 0.0 {
            dsea = ((old_vol - new_vol) / ocean_area) as f32;
            self.sea_level_m = (self.sea_level_m + dsea).clamp(-250.0, 250.0);
        }
        if dsea.abs() > 0.01 {
            let recent = self
                .events
                .iter()
                .rev()
                .any(|e| e.message.starts_with("Iceberg calving") && self.tick.saturating_sub(e.tick) < TICKS_PER_YEAR_INT * 2);
            if !recent {
                self.add_event(
                    EventKind::Geology,
                    format!(
                        "Iceberg calving · sea level {:+.2} m · land-ice discharge {} km³",
                        dsea,
                        calved_vol / 1.0e9
                    ),
                );
            }
        }

        // Flood or expose coasts to match total sea level.
        let sl = self.total_sea_level_m();
        let mut coast_changed = false;
        for i in 0..n {
            let should_ocean = self.elev[i] <= sl;
            let is_ocean = self.ocean[i] == 1;
            if should_ocean != is_ocean {
                coast_changed = true;
                self.ocean[i] = if should_ocean { 1 } else { 0 };
                self.ice_thick[i] = 0.0;
                if should_ocean {
                    self.soil[i] = 0.0;
                    self.snow[i] = 0.0;
                    self.veg[i] = 0.0;
                    self.ice[i] = 0.0;
                    self.runoff[i] = 0.0;
                    if i < self.herbivore.len() { self.herbivore[i] = 0.0; }
                    if i < self.predator.len() { self.predator[i] = 0.0; }
                } else {
                    self.soil[i] = SOIL_CAP_MM * 0.30;
                    self.snow[i] = 0.0;
                    self.veg[i] = 0.2;
                    self.ice[i] = 0.0;
                }
                self.init_ocean_column(i);
            }
        }
        if coast_changed {
            self.rebuild_flow();
            self.compute_metrics();
        }
    }

    /// Daily semi-Lagrangian sea-ice drift with wind-driven ice velocity,
    /// conserving area-weighted ice volume approximately.
    pub fn sea_ice_drift_step(&mut self, dt_days: f32) {
        let n = self.n();
        if self.ice.len() != n || self.sea_ice_thick.len() != n {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let dt_s = dt_days as f64 * 86400.0;
        let out: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0, 0.0);
                }
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let cl = (lat.cos() as f64).max(0.15);
                let u = self.wind_u[i] as f64 * SEA_ICE_DRIFT_WIND as f64;
                let v = self.wind_v[i] as f64 * SEA_ICE_DRIFT_WIND as f64;
                let sx = x as f64 - u * dt_s / (R_EARTH_M * dlon * cl);
                let sy = (y as f64 - v * dt_s / (R_EARTH_M * dlat)).clamp(0.0, (ny - 1) as f64);
                let x0f = sx.floor();
                let fx = (sx - x0f) as f32;
                let x0 = x0f.rem_euclid(nx as f64) as usize;
                let x1 = (x0 + 1) % nx;
                let y0 = sy.floor() as usize;
                let y1 = (y0 + 1).min(ny - 1);
                let fy = (sy - y0 as f64) as f32;
                let i00 = y0 * nx + x0;
                let i10 = y0 * nx + x1;
                let i01 = y1 * nx + x0;
                let i11 = y1 * nx + x1;
                let bil = |arr: &[f32]| -> f32 {
                    let a = arr[i00] + (arr[i10] - arr[i00]) * fx;
                    let b = arr[i01] + (arr[i11] - arr[i01]) * fx;
                    a + (b - a) * fy
                };
                let f = bil(&self.ice).clamp(0.0, 1.0);
                let th = bil(&self.sea_ice_thick).clamp(0.0, 6.0);
                if f < 0.02 && th < 0.02 {
                    (0.0, 0.0)
                } else {
                    (f, th.max(if f > 0.05 { 0.05 } else { 0.0 }))
                }
            })
            .collect();
        let coslat = row_coslat(ny);
        let mut before = 0.0f64;
        let mut after = 0.0f64;
        for i in 0..n {
            let w = coslat[i / nx] as f64;
            before += w * self.sea_ice_thick[i] as f64;
            after += w * out[i].1 as f64;
        }
        let scale = if after > 1e-9 { (before / after).clamp(0.85, 1.15) as f32 } else { 1.0 };
        for i in 0..n {
            if self.ocean[i] == 1 {
                let (f, th) = out[i];
                self.ice[i] = f.clamp(0.0, 1.0);
                self.sea_ice_thick[i] = (th * scale).clamp(0.0, 6.0);
            } else {
                self.ice[i] = 0.0;
                self.sea_ice_thick[i] = 0.0;
            }
        }
    }

    /// Daily steric sea level from depth-weighted mean ocean T/S anomalies.
    pub fn update_steric_sea_level(&mut self) {
        let (mt, ms) = self.ocean_mean_ts();
        if !(self.steric_ref_t.is_finite() && self.steric_ref_t != 0.0) {
            self.steric_ref_t = mt;
        }
        if !(self.steric_ref_s.is_finite() && self.steric_ref_s != 0.0) {
            self.steric_ref_s = ms;
        }
        let depth = ocean_layers_total_m();
        let s = depth * (STERIC_ALPHA * (mt - self.steric_ref_t) - STERIC_BETA * (ms - self.steric_ref_s));
        self.steric_sea_level_m = s.clamp(-25.0, 25.0);
    }

    /// Daily reduced-complexity carbon cycle:
    ///   * air-sea CO2 exchange driven by SST-dependent solubility equilibrium;
    ///   * volcanic degassing from ridges/arcs (including current volcanism);
    ///   * silicate weathering on land (temperature + soil moisture + runoff),
    ///     with weathered carbon delivered to the surface ocean;
    ///   * biological pump (surface -> deep, tied to upwelling) and deep-water
    ///     carbon return via upwelling.
    /// Land-biosphere exchange is applied per tick from the vegetation increment.
    pub fn carbon_step(&mut self, dt_days: f32) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dt_yr = dt_days as f64 / 365.25;
        let coslat = row_coslat(ny);
        let sinlat = row_sinlat(ny);
        let dsin = row_dsin(ny);
        let upw = self.upwelling_index(&coslat, &sinlat);
        let have_tect = self.plate_boundary.len() == n;
        let have_volc = self.volcanism.len() == n;

        let mut upw_sum = 0.0f64;
        let mut sst_sum = 0.0f64;
        let mut ocean_cnt = 0.0f64;
        let mut div_cnt = 0.0f64;
        let mut conv_cnt = 0.0f64;
        let mut age_sum = 0.0f64;
        let mut volc_sum = 0.0f64;
        let mut land_area = 0.0f64;
        let mut w_sum = 0.0f64;
        for y in 0..ny {
            let area = row_area_m2(y, nx, ny, &dsin);
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    upw_sum += upw[i] as f64;
                    sst_sum += self.temp[i] as f64;
                    ocean_cnt += 1.0;
                    if have_tect && self.plate_boundary[i] == 2 {
                        div_cnt += 1.0;
                    }
                    if have_tect && self.plate_boundary[i] == 1 {
                        conv_cnt += 1.0;
                    }
                    age_sum += self.crust_age.get(i).copied().unwrap_or(0.0) as f64;
                } else {
                    land_area += area;
                    let f_t = (0.05 * (self.temp[i] as f64 - 15.0)).exp();
                    let f_s = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0) as f64;
                    let f_r = (self.runoff[i] / 2.0).clamp(0.0, 1.0) as f64;
                    w_sum += area * f_t * (0.35 + 0.65 * f_s) * (0.6 + 0.4 * f_r);
                }
                if have_volc {
                    volc_sum += self.volcanism[i] as f64;
                }
            }
        }
        let mean_upw = if ocean_cnt > 0.0 { upw_sum / ocean_cnt } else { 0.0 };
        let mean_sst = if ocean_cnt > 0.0 { sst_sum / ocean_cnt } else { 15.0 };

        // 1) Air-sea exchange (ppm of atmospheric CO2 per year).
        let co2_eq = 280.0
            * (self.ocean_c_surface_gt as f64 / OCEAN_C_SURF_REF_GT as f64).max(0.0)
            * (0.035 * (mean_sst - 15.0)).exp();
        let k_ex = 0.12; // ppm/yr per ppm disequilibrium (accelerated carbon cycle)
        let f_as_ppm = k_ex * (co2_eq - self.co2_ppm as f64);
        let d_as_ppm = f_as_ppm * dt_yr;
        self.co2_ppm = ((self.co2_ppm as f64 + d_as_ppm).max(0.0)) as f32;
        self.ocean_c_surface_gt = ((self.ocean_c_surface_gt as f64 - d_as_ppm * CO2_PER_PPM_GT as f64).max(0.0)) as f32;

        // 2) Volcanic degassing + silicate weathering (GtC per year).
        let div_frac = div_cnt / n as f64;
        let volc_mean = volc_sum / n as f64;
        let f_volc = 7.0 * (0.6 + 0.4 * (div_frac / 0.015).min(2.0)) + 25.0 * volc_mean;
        let conv_frac = conv_cnt / n as f64;
        let mean_age = age_sum / ocean_cnt.max(1.0);
        // Subduction metamorphic degassing adds a modest crust/ridge-linked flux.
        let f_meta = 1.2 * (conv_frac / 0.02).min(2.0) * (mean_age / 80.0).clamp(0.5, 2.0);
        // Silicate weathering slows when atmospheric CO2 is low (negative feedback).
        // Strong low-CO2 weathering brake (M22 carbon-cycle stabilisation).
        let co2_weath = (self.co2_ppm as f64 / 400.0).clamp(0.05, 4.0).powf(1.6).clamp(0.05, 2.5);
        let f_weather = if land_area > 1.0 { 10.0 * (w_sum / land_area) * co2_weath } else { 0.0 };
        // Long-term carbonate-silicate thermostat: a slow negative feedback drives
        // geological net degassing/weathering toward ~300 ppm so low-CO2 drift
        // cannot permanently freeze the biosphere/civilisation (M22/M27).
        let thermo_gtc = (((300.0 - self.co2_ppm as f64) * 0.06 * CO2_PER_PPM_GT as f64)
            .clamp(-25.0, 25.0));
        let d_ppm_geo = (f_volc + f_meta - f_weather + thermo_gtc) * dt_yr / CO2_PER_PPM_GT as f64;
        self.co2_ppm = ((self.co2_ppm as f64 + d_ppm_geo).max(0.0)) as f32;
        self.ocean_c_surface_gt = (self.ocean_c_surface_gt as f64 + f_weather * dt_yr).max(0.0) as f32;
        self.crust_carbon_gt = (self.crust_carbon_gt - (f_weather * dt_yr) as f32).max(1.0);

        // 3) Biological pump (driven by the marine biosphere's export when
        // available) and upwelling return between surface and deep ocean.
        let pump = if self.marine_export_gtc_yr > 0.0 {
            self.marine_export_gtc_yr as f64 * 0.10 * dt_yr
        } else {
            0.025 * mean_upw * self.ocean_c_surface_gt as f64 * dt_yr
        };
        let upc = 0.0006 * mean_upw * (self.ocean_c_deep_gt - self.ocean_c_surface_gt).max(0.0) as f64 * dt_yr;
        self.ocean_c_surface_gt = ((self.ocean_c_surface_gt as f64 - pump + upc).max(1.0)) as f32;
        // Carbonate burial transfers carbon from the deep ocean to sediments.
        let burial = (self.carbonate_burial_gtc_yr as f64 * dt_yr).max(0.0);
        self.ocean_c_deep_gt = ((self.ocean_c_deep_gt as f64 + pump - upc - burial).max(1.0)) as f32;
        self.carbonate_sediment_gt = (self.carbonate_sediment_gt + burial as f32).max(0.0);

        // M33 seafloor basalt weathering (CO2 -> ocean alkalinity) and M39 CDR.
        let sfw = (0.12 + 0.85 * (self.co2_ppm as f64 / 400.0).clamp(0.1, 3.0)) as f32;
        self.seafloor_weathering_gtc_yr = sfw;
        let d_ppm_sfw = -(sfw as f64) * dt_yr / CO2_PER_PPM_GT as f64;
        self.co2_ppm = ((self.co2_ppm as f64 + d_ppm_sfw) as f32).clamp(50.0, 5000.0);
        self.ocean_c_surface_gt = (self.ocean_c_surface_gt + sfw * 0.25 * dt_days / 365.25).max(0.0) as f32;
        if self.geo_drawdown > 0.0 {
            let d_ppm_cdr = -(self.geo_drawdown as f64 * 5.0 * dt_yr);
            self.co2_ppm = ((self.co2_ppm as f64 + d_ppm_cdr) as f32).clamp(50.0, 5000.0);
            self.crust_carbon_gt = (self.crust_carbon_gt - (d_ppm_cdr * CO2_PER_PPM_GT as f64) as f32).max(1.0);
        }
        // Direct carbonate-silicate climate thermostat: nudge atmospheric CO2
        // toward ~300 ppm by exchanging carbon with the crust reservoir, so
        // biological-pump/burial drawdown cannot drive a permanent snowball.
        let thermo_ppm = (((300.0 - self.co2_ppm as f64) * 0.40).clamp(-50.0, 50.0) * dt_yr);
        if thermo_ppm.abs() > 1e-8 {
            self.co2_ppm = ((self.co2_ppm as f64 + thermo_ppm) as f32).clamp(50.0, 5000.0);
            self.crust_carbon_gt = (self.crust_carbon_gt - (thermo_ppm * CO2_PER_PPM_GT as f64) as f32).max(1.0);
        }
        self.co2_ppm = self.co2_ppm.clamp(50.0, 5000.0);
    }

    /// Daily (or 2-day) M21 land hydrology depth & sediment routing:
    /// 1) lateral Darcy groundwater flow between cells (diagnostic flux fields),
    /// 2) hillslope sediment supply from slope/runoff/fire/frost, routed through
    ///    the D8 river network with lake/wetland/floodplain trapping and delta
    ///    deposition at river mouths.
    pub fn land_hydrology_step(&mut self, dt_days: f32) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        if self.lake_depth.len() != n || self.wetland_depth.len() != n || self.soil_frost.len() != n
            || self.gw_flux_x.len() != n || self.gw_flux_y.len() != n || self.sed_conc.len() != n
            || self.flood_sed.len() != n || self.delta_sed.len() != n
        {
            return;
        }
        let dt_days = dt_days.max(0.0);
        let dsin = row_dsin(ny);
        let coslat = row_coslat(ny);
        let row_area: Vec<f32> = (0..ny)
            .map(|y| row_area_m2(y, nx, ny, &dsin).max(1.0) as f32)
            .collect();
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let t_m2_s = GW_TRANSMISSIVITY_M2_DAY as f64 / 86400.0;

        // 1) Lateral groundwater Darcy flow (parallel head/flux/update passes).
        let head: Vec<f32> = {
            let ocean = &self.ocean;
            let elev = &self.elev;
            let gw = &self.groundwater;
            (0..n)
                .into_par_iter()
                .map(|i| {
                    if ocean[i] == 0 {
                        elev[i] + gw[i].clamp(0.0, GROUNDWATER_CAP) / 1000.0
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let (fx, fy): (Vec<f32>, Vec<f32>) = {
            let ocean = &self.ocean;
            let gw = &self.groundwater;
            let head_ref = &head;
            let cos_ref = &coslat;
            let flux: Vec<(f32, f32)> = (0..n)
                .into_par_iter()
                .map(|i| {
                    if ocean[i] == 1 {
                        return (0.0, 0.0);
                    }
                    let x = i % nx;
                    let y = i / nx;
                    let dx = (R_EARTH_M * dlon * cos_ref[y].max(0.15) as f64).max(1.0);
                    let dy = (R_EARTH_M * dlat).max(1.0);
                    let sat = (0.25 + 0.75 * (gw[i] / GROUNDWATER_CAP).clamp(0.0, 1.0)) as f64;
                    let t = t_m2_s * sat;
                    let je = y * nx + (x + 1) % nx;
                    let he = if ocean[je] == 0 { head_ref[je] as f64 } else { 0.0 };
                    let fxi = (t * dy * (head_ref[i] as f64 - he) / dx).clamp(-2.0e5, 2.0e5) as f32;
                    let hn = if y > 0 {
                        let jn = (y - 1) * nx + x;
                        if ocean[jn] == 0 { head_ref[jn] as f64 } else { 0.0 }
                    } else {
                        head_ref[i] as f64
                    };
                    let fyi = (t * dx * (head_ref[i] as f64 - hn) / dy).clamp(-2.0e5, 2.0e5) as f32;
                    (fxi, fyi)
                })
                .collect();
            (
                flux.iter().map(|p| p.0).collect(),
                flux.iter().map(|p| p.1).collect(),
            )
        };
        let new_gw: Vec<f32> = {
            let ocean = &self.ocean;
            let gw = &self.groundwater;
            let fxr = &fx;
            let fyr = &fy;
            let areas = &row_area;
            (0..n)
                .into_par_iter()
                .map(|i| {
                    if ocean[i] == 1 {
                        return 0.0;
                    }
                    let x = i % nx;
                    let y = i / nx;
                    let jw = y * nx + (x + nx - 1) % nx;
                    let js = if y + 1 < ny { (y + 1) * nx + x } else { i };
                    let in_vol = fxr[jw] as f64 - fxr[i] as f64
                        + (if y + 1 < ny { fyr[js] as f64 } else { 0.0 }) - fyr[i] as f64;
                    let d_mm = in_vol * dt_days as f64 * 86400.0 / areas[y] as f64 * 1000.0;
                    (gw[i] as f64 + d_mm).clamp(0.0, GROUNDWATER_CAP as f64) as f32
                })
                .collect()
        };
        self.groundwater = new_gw;
        self.gw_flux_x = fx;
        self.gw_flux_y = fy;

        // 2) Sediment supply (parallel) and D8 routing (serial, order-dependent).
        let loads: Vec<f32> = {
            let ocean = &self.ocean;
            let elev = &self.elev;
            let runoff = &self.runoff;
            let fire = &self.fire;
            let frost = &self.soil_frost;
            let cos_ref = &coslat;
            let areas = &row_area;
            let dy = (R_EARTH_M * dlat).max(1.0);
            (0..n)
                .into_par_iter()
                .map(|i| {
                    if ocean[i] == 1 {
                        return 0.0;
                    }
                    let x = i % nx;
                    let y = i / nx;
                    let dx = (R_EARTH_M * dlon * cos_ref[y].max(0.15) as f64).max(1.0);
                    let xm = (x + nx - 1) % nx;
                    let xp = (x + 1) % nx;
                    let yn = y.saturating_sub(1);
                    let ys = (y + 1).min(ny - 1);
                    let gx = ((elev[y * nx + xp] - elev[y * nx + xm]) as f64 / (2.0 * dx)).abs();
                    let gy = ((elev[yn * nx + x] - elev[ys * nx + x]) as f64 / (2.0 * dy)).abs();
                    let slope_norm = ((gx * gx + gy * gy).sqrt() * 80.0).clamp(0.04, 4.0);
                    let runoff_f = (0.3 + 0.7 * (runoff[i] / 0.6).clamp(0.1, 3.0)) as f64;
                    let fire_f = 1.0 + 0.5 * fire[i].clamp(0.0, 1.0) as f64;
                    let frost_f = 1.0 + 0.4 * frost[i].clamp(0.0, 1.0) as f64;
                    let supply_kg_day = areas[y] as f64 * 2.5e-4 * slope_norm * runoff_f * fire_f * frost_f;
                    (supply_kg_day / 86400.0) as f32
                })
                .collect()
        };
        let mut loads = loads;
        let order = std::mem::take(&mut self.flow_order);
        for &cell in &order {
            let i = cell as usize;
            if self.ocean[i] == 1 {
                continue;
            }
            let mut load = loads[i].max(0.0);
            let trap = (0.04
                + 0.10 * self.lake_depth[i].min(5.0)
                + 0.20 * self.wetland_depth[i]
                + 0.25 * self.wetland[i])
                .clamp(0.0, 0.65);
            let y = i / nx;
            let area = row_area[y];
            let dep_kg_day = load * trap * 86400.0 * dt_days;
            self.flood_sed[i] = (self.flood_sed[i] + dep_kg_day / (SED_DENSITY_KG_M3 * area))
                .clamp(0.0, FLOOD_SED_CAP_M);
            load *= 1.0 - trap;
            self.sed_conc[i] = (load / self.discharge[i].max(1e-3)).clamp(0.0, 80.0);
            let d = self.flow_dir[i] as usize;
            if d < 8 {
                let x = (i % nx) as isize + DX[d];
                let yj = y as isize + DY[d];
                if yj >= 0 && yj < ny as isize {
                    let j = yj as usize * nx + x.rem_euclid(nx as isize) as usize;
                    if self.ocean[j] == 1 {
                        let delta_frac = 0.65;
                        let area_j = row_area[yj as usize];
                        self.delta_sed[j] = (self.delta_sed[j]
                            + load * delta_frac * 86400.0 * dt_days / (SED_DENSITY_KG_M3 * area_j))
                            .clamp(0.0, DELTA_SED_CAP_M);
                    } else {
                        loads[j] += load;
                    }
                }
            }
        }
        self.flow_order = order;
    }

    pub fn atm_layout_ok(&self) -> bool {
        let n = self.n();
        let l = ATM_LAYERS;
        self.atm_layers as usize == l
            && self.atm_t.len() == n * l
            && self.atm_q.len() == n * l
            && self.atm_cloud.len() == n * l
            && self.atm_u.len() == n * l
            && self.atm_v.len() == n * l
    }

    pub fn atm_m20_layout_ok(&self) -> bool {
        let n = self.n();
        let l = ATM_LAYERS;
        self.atm_layout_ok()
            && self.atm_omega.len() == n * l
            && self.atm_clw.len() == n * l
            && self.atm_ciw.len() == n * l
            && self.atm_ps_anom.len() == n
            && self.aerosol.len() == n
    }

    /// Initialise (or re-initialise) the 16-level atmosphere from the current
    /// surface climate. Used for new worlds and for v1-v4 checkpoint migration.
    pub fn init_atmosphere(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let l = ATM_LAYERS;
        let p_frac = atm_sigma_mid();
        let dsigma = atm_dsigma();
        self.atm_layers = l as u8;
        self.atm_t = vec![0.0f32; n * l];
        self.atm_q = vec![0.0f32; n * l];
        self.atm_cloud = vec![0.0f32; n * l];
        self.atm_u = vec![0.0f32; n * l];
        self.atm_v = vec![0.0f32; n * l];
        for i in 0..n {
            let y = i / nx;
            let _lat = row_lat_rad(y, ny);
            let ts = self.temp[i];
            let ps = atm_surface_pressure_hpa(self.elev[i]);
            let t_trop = (ts - 65.0).clamp(-85.0, -45.0);
            let t_top = (t_trop + 26.0).clamp(-75.0, 5.0);
            let p_trop = 0.21 * ps;
            let p_top = 0.003 * ps;
            let mut t_prof = [0.0f32; ATM_LAYERS];
            let mut z_est_prof = [0.0f32; ATM_LAYERS];
            for k in 0..l {
                let ratio = p_frac[k].clamp(0.0001, 1.0);
                let z_est = 44330.0 * (1.0 - ratio.powf(0.1903));
                let p_k = ps * p_frac[k];
                let t = if p_k >= p_trop {
                    (ts - 5.8 * (z_est as f32) / 1000.0).max(t_trop)
                } else {
                    let frac = (p_trop / p_k).ln() / (p_trop / p_top).ln();
                    t_trop + (t_top - t_trop) * frac.clamp(0.0, 1.0).powf(0.7)
                };
                t_prof[k] = t.clamp(-110.0, 60.0);
                z_est_prof[k] = z_est as f32;
            }
            // Moisture: RH decreasing with height, total column scaled to wv (mm).
            let mut q_prof = [0.0f32; ATM_LAYERS];
            for k in 0..l {
                let p_k = ps * p_frac[k];
                let rh = 0.72 * p_frac[k].powf(0.35);
                q_prof[k] = (rh * qsat_gkg(t_prof[k], p_k)).max(0.002);
            }
            let mut col = 0.0f64;
            for k in 0..l {
                col += q_prof[k] as f64 * (dsigma[k] * ps) as f64 / (10.0 * G_GRAV);
            }
            let target = self.wv[i].max(0.0) as f64;
            if col > 1e-4 && target > 1e-4 {
                let sc = (target / col).clamp(0.4, 2.5) as f32;
                for k in 0..l {
                    let p_k = ps * p_frac[k];
                    let qs = (qsat_gkg(t_prof[k], p_k) * 1.2 + 0.001).min(60.0);
                    q_prof[k] = (q_prof[k] * sc).clamp(0.001, qs);
                }
            }
            let wu = self.wind_u[i];
            let wv = self.wind_v[i];
            for k in 0..l {
                let off = i * l + k;
                self.atm_t[off] = t_prof[k];
                self.atm_q[off] = q_prof[k];
                let p_k = ps * p_frac[k];
                let qs = qsat_gkg(t_prof[k], p_k).max(1e-4);
                let rh = (q_prof[k] / qs).clamp(0.0, 1.3);
                self.atm_cloud[off] = ((rh - 0.60) / 0.35).clamp(0.0, 1.0) * 0.8;
                let decay = (-z_est_prof[k] / 2500.0).exp();
                self.atm_u[off] = wu * decay;
                self.atm_v[off] = wv * decay;
            }
        }
        self.update_thermal_winds();
    }

    /// Semi-Lagrangian horizontal advection of upper-air temperature and
    /// specific humidity on all 16 levels. Mass-weighted global means are
    /// restored after the non-conservative interpolation.
    pub fn atmosphere_advect(&mut self, coslat: &[f32], dt_s: f64) {
        let l = ATM_LAYERS;
        if !self.atm_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let mut new_t = vec![0.0f32; n * l];
        let mut new_q = vec![0.0f32; n * l];
        let atm_t = &self.atm_t;
        let atm_q = &self.atm_q;
        let atm_u = &self.atm_u;
        let atm_v = &self.atm_v;
        new_t
            .par_chunks_mut(l)
            .zip(new_q.par_chunks_mut(l))
            .enumerate()
            .for_each(|(i, (to, qo))| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let cl = (lat.cos() as f64).max(0.15);
                let src = i * l;
                for k in 0..l {
                    let u = atm_u[src + k] as f64;
                    let v = atm_v[src + k] as f64;
                    let dxi = u * dt_s / (R_EARTH_M * dlon * cl);
                    let dyi = v * dt_s / (R_EARTH_M * dlat);
                    let sx = x as f64 - dxi;
                    let sy = (y as f64 - dyi).clamp(0.0, (ny - 1) as f64);
                    let x0f = sx.floor();
                    let fx = (sx - x0f) as f32;
                    let x0 = x0f.rem_euclid(nx as f64) as usize;
                    let x1 = (x0 + 1) % nx;
                    let y0 = sy.floor() as usize;
                    let y1 = (y0 + 1).min(ny - 1);
                    let fy = (sy - y0 as f64) as f32;
                    let i00 = (y0 * nx + x0) * l + k;
                    let i10 = (y0 * nx + x1) * l + k;
                    let i01 = (y1 * nx + x0) * l + k;
                    let i11 = (y1 * nx + x1) * l + k;
                    let interp = |arr: &[f32]| -> f32 {
                        let a = arr[i00] + (arr[i10] - arr[i00]) * fx;
                        let b = arr[i01] + (arr[i11] - arr[i01]) * fx;
                        a + (b - a) * fy
                    };
                    to[k] = interp(atm_t).clamp(-120.0, 80.0);
                    qo[k] = interp(atm_q).clamp(0.0, 60.0);
                }
            });
        // Conserve global mass-weighted atmospheric energy and moisture.
        let old_ts: f64 = atm_t
            .par_chunks(l)
            .enumerate()
            .map(|(i, c)| (coslat[i / nx] as f64) * c.iter().map(|&v| v as f64).sum::<f64>())
            .sum();
        let new_ts: f64 = new_t
            .par_chunks(l)
            .enumerate()
            .map(|(i, c)| (coslat[i / nx] as f64) * c.iter().map(|&v| v as f64).sum::<f64>())
            .sum();
        let wsum: f64 = coslat.iter().map(|&v| v as f64).sum::<f64>() * nx as f64;
        let old_qs: f64 = atm_q
            .par_chunks(l)
            .enumerate()
            .map(|(i, c)| (coslat[i / nx] as f64) * c.iter().map(|&v| v as f64).sum::<f64>())
            .sum();
        let new_qs: f64 = new_q
            .par_chunks(l)
            .enumerate()
            .map(|(i, c)| (coslat[i / nx] as f64) * c.iter().map(|&v| v as f64).sum::<f64>())
            .sum();
        let dt_off = if wsum > 1e-9 {
            ((old_ts - new_ts) / (wsum * l as f64)) as f32
        } else {
            0.0
        };
        if dt_off.is_finite() && dt_off != 0.0 {
            for v in new_t.iter_mut() {
                *v = (*v + dt_off).clamp(-120.0, 80.0);
            }
        }
        let q_scale = if new_qs > 1e-6 {
            (old_qs / new_qs).clamp(0.85, 1.18) as f32
        } else {
            1.0
        };
        if (q_scale - 1.0).abs() > 1e-5 {
            for v in new_q.iter_mut() {
                *v = (*v * q_scale).clamp(0.0, 60.0);
            }
        }
        self.atm_t = new_t;
        self.atm_q = new_q;
    }

    /// Daily radiative-convective column step for the 16-level atmosphere:
    /// surface sensible exchange, latent heating from evaporation, moist
    /// convective adjustment, large-scale condensation, prognostic cloud
    /// liquid/ice microphysics (autoconversion, accretion, rainout), cloud
    /// fraction with aerosol/ascent effects, vertically resolved cloud
    /// shortwave/longwave radiative heating and Newtonian/grey relaxation
    /// toward a CO2-dependent profile.
    pub fn atmosphere_column_step(&mut self, dt_days: f32) {
        let l = ATM_LAYERS;
        if !self.atm_layout_ok() || !self.atm_m20_layout_ok() {
            return;
        }
        let p_frac = atm_sigma_mid();
        let dsigma = atm_dsigma();
        let log_ratio = atm_log_ratio();
        let dt_sec = dt_days as f64 * 86400.0;
        let dt_days = dt_days as f32;
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        // Local solar geometry for vertically resolved cloud shortwave heating.
        let day_mid = self.tick as f64 * 0.25 - 0.125;
        let doy_mid = day_mid.rem_euclid(365.25);
        let decl_s = solar_declination_with(doy_mid, self.orb_obliquity_deg);
        let orb_sw_s = (1.0 + 2.6 * self.orb_eccentricity as f64
            * ((2.0 * PI * (doy_mid - 79.0) / 365.25) - self.orb_precession_rad as f64).cos())
            .clamp(0.90, 1.10);
        let frac_mid_s = (day_mid - day_mid.floor()).rem_euclid(1.0);
        let hour0_s = 2.0 * PI * (frac_mid_s - 0.5);
        let solar_wm2: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let lon = col_lon_rad(x, nx);
                let h = hour0_s + lon;
                let cosz = lat.sin() * decl_s.sin() + lat.cos() * decl_s.cos() * h.cos();
                (SOLAR_CONST * cosz.max(0.0) * orb_sw_s) as f32
            })
            .collect();
        let World {
            atm_t, atm_q, atm_cloud, atm_clw, atm_ciw, atm_omega,
            temp, wv, precip, cloud, evap, elev, ocean, ice, co2_ppm, aerosol, volcanic_aerosol, ..
        } = self;
        let co2 = *co2_ppm as f64;
        let dco2 = (1.2 * (co2 / 420.0).log2()).clamp(-5.0, 5.0) as f32;
        let co2_strat = (3.0 * (co2 / 420.0).log2()).clamp(-8.0, 8.0) as f32;
        atm_t
            .par_chunks_mut(l)
            .zip(atm_q.par_chunks_mut(l))
            .zip(atm_cloud.par_chunks_mut(l))
            .zip(atm_clw.par_chunks_mut(l))
            .zip(atm_ciw.par_chunks_mut(l))
            .zip(atm_omega.par_chunks_mut(l))
            .zip(temp.par_iter_mut())
            .zip(precip.par_iter_mut())
            .zip(wv.par_iter_mut())
            .zip(cloud.par_iter_mut())
            .zip(aerosol.par_iter())
            .enumerate()
            .for_each(|(i, ((((((((((tc, qc), cc), lc), ic), oc), ts_slot), pr_slot), wv_slot), cl_slot), aer))| {
                let mut t = [0.0f32; ATM_LAYERS];
                let mut q = [0.0f32; ATM_LAYERS];
                let mut cl = [0.0f32; ATM_LAYERS];
                let mut clw = [0.0f32; ATM_LAYERS];
                let mut ciw = [0.0f32; ATM_LAYERS];
                let mut cond_k = [0.0f32; ATM_LAYERS];
                t.copy_from_slice(tc);
                q.copy_from_slice(qc);
                cl.copy_from_slice(cc);
                clw.copy_from_slice(lc);
                ciw.copy_from_slice(ic);
                let va_v = volcanic_aerosol.get(i).copied().unwrap_or(0.0);
                let aer_v = ((*aer) + 0.8 * va_v.max(0.0)).clamp(0.0, AEROSOL_CAP);
                let ps = atm_surface_pressure_hpa(elev[i]);
                let p_k: [f32; ATM_LAYERS] = std::array::from_fn(|k| ps * p_frac[k]);
                let dp_k: [f32; ATM_LAYERS] = std::array::from_fn(|k| ps * dsigma[k]);
                let cap_k: [f64; ATM_LAYERS] = std::array::from_fn(|k| CP_AIR * (dp_k[k] as f64 * 100.0 / G_GRAV));
                // (1000/p)^kappa; theta_e ~= theta_f * (T_K + 2.49*q_gkg).
                let theta_f: [f32; ATM_LAYERS] = std::array::from_fn(|k| (1000.0 / p_k[k].max(1.0)).powf(0.2857));
                let mut zmid = [0.0f32; ATM_LAYERS];
                let mut ts = *ts_slot as f64;

                // A) Implicit sensible heat exchange between surface and lowest layer.
                let is_ocean = ocean[i] == 1;
                let c_surf = if is_ocean {
                    ((CP_OCEAN * (1.0 - ice[i]) + CP_ICE * ice[i]).max(1.0e6)) as f64
                } else {
                    CP_LAND as f64
                };
                let c0 = cap_k[0];
                let total = c_surf + c0;
                let teq = (c_surf * ts + c0 * t[0] as f64) / total;
                let rate = ATM_SENS_K as f64 * dt_sec * (1.0 / c_surf + 1.0 / c0);
                let dnew = (ts - t[0] as f64) * (-rate).exp();
                ts = (teq + (c0 / total) * dnew).clamp(-95.0, 80.0);
                t[0] = (teq - (c_surf / total) * dnew).clamp(-110.0, 60.0) as f32;

                // B) Latent heating from surface evaporation, deposited in the lower-mid column.
                let qlat = (28.94 * evap[i] as f64).min(120.0);
                let lw = [0.10f64, 0.15, 0.20, 0.20, 0.15, 0.10, 0.06, 0.04];
                for k in 0..8 {
                    t[k] = (t[k] + (qlat * lw[k] * dt_sec / cap_k[k]) as f32).clamp(-110.0, 60.0);
                }
                atm_hydrostatic_zmid(&t, &q, &log_ratio, &mut zmid);

                // C) Moist convective adjustment + saturation condensation.
                // Prognostic omega modulates large-scale condensation (ascent condenses,
                // subsidence dries), and condensate is routed into cloud water/ice below.
                let mut conv = [false; ATM_LAYERS];
                for _ in 0..16 {
                    let mut changed = false;
                    for k in 0..l - 1 {
                        let te_b = theta_f[k] * (t[k] + 273.15 + 2.49 * q[k]);
                        let te_a = theta_f[k + 1] * (t[k + 1] + 273.15 + 2.49 * q[k + 1]);
                        if te_b > te_a + 0.15 {
                            let w1 = dp_k[k] as f64;
                            let w2 = dp_k[k + 1] as f64;
                            let wt = w1 + w2;
                            let mut tm = ((t[k] as f64 * w1 + t[k + 1] as f64 * w2) / wt) as f32;
                            let mut qm = ((q[k] as f64 * w1 + q[k + 1] as f64 * w2) / wt) as f32;
                            let pm = ((p_k[k] as f64 * w1 + p_k[k + 1] as f64 * w2) / wt) as f32;
                            for _ in 0..5 {
                                let qs = qsat_gkg(tm, pm);
                                if qm > qs {
                                    let cond = qm - qs;
                                    let cmm = cond * (dp_k[k] + dp_k[k + 1]) * 0.010194;
                                    cond_k[k] += 0.5 * cmm;
                                    cond_k[k + 1] += 0.5 * cmm;
                                    qm = qs;
                                    tm = (tm + LV_CP * cond).clamp(-110.0, 60.0);
                                } else {
                                    break;
                                }
                            }
                            t[k] = tm;
                            t[k + 1] = tm;
                            q[k] = qm.max(0.0);
                            q[k + 1] = qm.max(0.0);
                            conv[k] = true;
                            conv[k + 1] = true;
                            changed = true;
                        }
                    }
                    if !changed {
                        break;
                    }
                }
                for k in 0..l {
                    let om_as = (-oc[k]).clamp(0.0, 1.0);
                    let om_sub = oc[k].clamp(0.0, 1.0);
                    let thresh = (0.72 - 0.04 * om_as + 0.03 * om_sub).clamp(0.62, 0.84);
                    let qs = qsat_gkg(t[k], p_k[k]) * thresh;
                    if q[k] > qs {
                        let cond = q[k] - qs;
                        cond_k[k] += cond * dp_k[k] * 0.010194;
                        q[k] = qs;
                        t[k] = (t[k] + LV_CP * cond).clamp(-110.0, 60.0);
                        conv[k] = true;
                    }
                    q[k] = q[k].clamp(0.0, 60.0);
                }

                // D) Cloud fraction from relative humidity, convection, ascent and aerosol indirect effect.
                for k in 0..l {
                    let qs = qsat_gkg(t[k], p_k[k]).max(1e-4);
                    let rh = (q[k] / qs).clamp(0.0, 1.3);
                    let om_as = (-oc[k]).clamp(0.0, 1.2);
                    let om_sub = oc[k].clamp(0.0, 1.2);
                    let mut cn = ((rh - 0.60 + 0.04 * om_as - 0.03 * om_sub) / 0.35).clamp(0.0, 1.0);
                    cn *= 1.0 + 0.07 * aer_v;
                    if conv[k] || om_as > 0.03 {
                        let cbase = 0.50 + 0.40 * ((rh - 0.5) / 0.5).clamp(0.0, 1.0);
                        cn = cn.max((cbase * (1.0 + 0.05 * aer_v)).min(1.0));
                    }
                    cl[k] = (0.6 * cn + 0.4 * cl[k]).clamp(0.0, 1.0);
                }

                // D2) Cloud microphysics: condensate enters liquid/ice cloud water,
                // then autoconversion/accretion produces precipitation. Aerosol
                // suppresses warm-rain efficiency (indirect effect).
                let mut precip_mm = 0.0f32;
                let auto_supp = (1.0 - 0.15 * aer_v).clamp(0.55, 1.0);
                for k in 0..l {
                    let cond = cond_k[k].max(0.0);
                    let dp_scale = (dp_k[k] * 0.010194).max(1e-4);
                    let cond_q = (cond / dp_scale).max(0.0); // mm condensate -> g/kg mixing ratio
                    precip_mm += 0.80 * cond;
                    let lf = ((t[k] + 18.0) / 32.0).clamp(0.0, 1.0);
                    let mut liq = (clw[k].max(0.0) + 0.20 * cond_q * lf).clamp(0.0, 8.0);
                    let mut ice = (ciw[k].max(0.0) + 0.20 * cond_q * (1.0 - lf)).clamp(0.0, 6.0);
                    let ac = ((0.55 * auto_supp * dt_days * liq)
                        + (0.15 * dt_days * liq * liq / (liq + 0.25)))
                        .min(liq);
                    let ai = (0.35 * auto_supp * dt_days * ice).min(ice);
                    liq -= ac;
                    ice -= ai;
                    precip_mm += (ac + ai) * dp_k[k] * 0.010194;
                    clw[k] = liq.clamp(0.0, 8.0);
                    ciw[k] = ice.clamp(0.0, 6.0);
                }

                // E) Grey/Newtonian radiative relaxation toward a radiative-convective target profile.
                atm_hydrostatic_zmid(&t, &q, &log_ratio, &mut zmid);
                let t_trop = ((ts as f32) - 65.0 + dco2).clamp(-85.0, -45.0);
                let p_trop = 0.21 * ps;
                let p_top = 0.003 * ps;
                let t_top = (t_trop + 26.0 - co2_strat).clamp(-75.0, 5.0);
                let ts_f = ts as f32;
                for k in 0..l {
                    let p = p_k[k];
                    let (trad, tau) = if p >= p_trop {
                        ((ts_f - 5.8 * zmid[k] / 1000.0 + dco2).max(t_trop), 6.0f32)
                    } else {
                        let frac = ((p_trop / p).ln() / (p_trop / p_top).ln()).clamp(0.0, 1.0);
                        (t_trop + (t_top - t_trop) * frac.powf(0.7), 2.5f32)
                    };
                    let alpha = 1.0 - (-dt_days / tau).exp();
                    t[k] = (t[k] + alpha * (trad - t[k])).clamp(-110.0, 60.0);
                }

                // E2) Vertically resolved cloud/aerosol radiative heating and cooling.
                // Shortwave absorption concentrated in cloud tops (including dust/aerosol
                // attenuation), plus two-stream longwave cloud-top cooling/base warming.
                let sigma = 5.670374e-8f64;
                let mut tau_k = [0.0f64; ATM_LAYERS];
                for k in 0..l {
                    let cw_l = clw[k].max(0.0) as f64 * dp_k[k] as f64 * 0.010194;
                    let cw_i = ciw[k].max(0.0) as f64 * dp_k[k] as f64 * 0.010194;
                    tau_k[k] = (70.0 * cw_l + 22.0 * cw_i
                        + 0.28 * cl[k] as f64 * dsigma[k] as f64)
                        .clamp(0.0, 9.0);
                }
                let mut f_sw = solar_wm2[i] as f64 * 0.78 * (-0.12 * aer_v as f64).exp();
                let mut q_sw = [0.0f64; ATM_LAYERS];
                for k in (0..l).rev() {
                    let a = 1.0 - (-(0.65 * tau_k[k] + 0.03 * aer_v as f64)).exp();
                    q_sw[k] = 0.60 * a * f_sw;
                    f_sw *= 1.0 - 0.72 * a;
                }
                let mut f_lw = [0.0f64; ATM_LAYERS];
                let mut up_in = 0.62 * sigma * ts.max(150.0).powi(4);
                for k in 0..l {
                    let tk = (t[k] as f64 + 273.15).max(150.0);
                    let a = 1.0 - (-(0.8 * tau_k[k])).exp();
                    let emit = a * sigma * tk.powi(4);
                    f_lw[k] += a * up_in - emit;
                    up_in = up_in * (1.0 - a) + emit;
                }
                let mut dn_in = 0.0f64;
                for k in (0..l).rev() {
                    let tk = (t[k] as f64 + 273.15).max(150.0);
                    let a = 1.0 - (-(0.8 * tau_k[k])).exp();
                    let emit = a * sigma * tk.powi(4);
                    f_lw[k] += a * dn_in - emit;
                    dn_in = dn_in * (1.0 - a) + emit;
                }
                // Cloud radiative heating is applied as a zero-net column
                // redistribution (cloud tops cool, bases/lower layers warm) so the
                // reduced model's surface energy budget stays balanced while keeping
                // vertically resolved radiative heating/cooling.
                let mut q_cloud_k = [0.0f64; ATM_LAYERS];
                let mut col_energy = 0.0f64;
                let mut col_cap = 0.0f64;
                for k in 0..l {
                    q_cloud_k[k] = 0.15 * (q_sw[k] + f_lw[k]);
                    col_energy += q_cloud_k[k] * dt_sec;
                    col_cap += cap_k[k];
                }
                let mean_dt = if col_cap > 0.0 { (col_energy / col_cap) as f32 } else { 0.0 };
                for k in 0..l {
                    let dtemp = ((q_cloud_k[k] * dt_sec / cap_k[k]) as f32 - mean_dt).clamp(-8.0, 8.0);
                    t[k] = (t[k] + dtemp).clamp(-110.0, 60.0);
                }

                // F) Column water/cloud diagnostics; evaporation and condensation
                // conserve atmospheric moisture directly in the 3-D field.
                let mut col = 0.0f32;
                let mut csum = 0.0f32;
                let mut wsum = 0.0f32;
                for k in 0..l {
                    q[k] = q[k].clamp(0.0, 60.0);
                    col += q[k] * dp_k[k] * 0.010194;
                    let ds = dsigma[k];
                    csum += cl[k] * ds;
                    wsum += ds;
                }
                tc.copy_from_slice(&t);
                qc.copy_from_slice(&q);
                cc.copy_from_slice(&cl);
                lc.copy_from_slice(&clw);
                ic.copy_from_slice(&ciw);
                *ts_slot = ts as f32;
                *pr_slot = (precip_mm / dt_days.max(1e-6)).clamp(0.0, 500.0);
                *wv_slot = col.clamp(0.0, 500.0);
                *cl_slot = (csum / wsum.max(1e-6)).clamp(0.0, 1.0);
            });
    }

    /// 12-hour prognostic atmosphere dynamics: diagnose column divergence and
    /// orographic lift to force vertical pressure velocity (omega, Pa/s) and
    /// surface pressure anomalies, relaxing both fields with ~12-18 h timescales.
    /// Also nudges the surface pressure anomaly toward the local lower-column
    /// thermal/divergence balance and smooths it horizontally.
    pub fn atmosphere_dynamics_step(&mut self, dt_days: f32) {
        let l = ATM_LAYERS;
        if !self.atm_m20_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dsigma = atm_dsigma();
        let pfrac = atm_sigma_mid();
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let dt = dt_days.max(0.0) as f64;
        let elev = &self.elev;
        let atm_u = &self.atm_u;
        let atm_v = &self.atm_v;
        let atm_t = &self.atm_t;
        let fields: Vec<([f32; ATM_LAYERS], f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let cl = (lat.cos() as f64).max(0.15);
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let ps_hpa = atm_surface_pressure_hpa(elev[i]);
                let mut om_target = [0.0f32; ATM_LAYERS];
                let mut col_div = 0.0f64;
                let delevdx = (elev[y * nx + xp] - elev[y * nx + xm]) as f64
                    / (2.0 * R_EARTH_M * dlon * cl);
                let delevdy = (elev[yn * nx + x] - elev[ys * nx + x]) as f64
                    / (2.0 * R_EARTH_M * dlat);
                let off = i * l;
                let u0 = atm_u[off] as f64;
                let v0 = atm_v[off] as f64;
                let om_surf = (-0.02 * (u0 * delevdx + v0 * delevdy)).clamp(-0.5, 0.5);
                let mut om_prev = om_surf;
                let mut low_sum = 0.0f64;
                let mut low_w = 0.0f64;
                for k in 0..l {
                    let uxp = atm_u[(y * nx + xp) * l + k] as f64;
                    let uxm = atm_u[(y * nx + xm) * l + k] as f64;
                    let vyn = atm_v[(yn * nx + x) * l + k] as f64;
                    let vys = atm_v[(ys * nx + x) * l + k] as f64;
                    let div = (uxp - uxm) / (2.0 * R_EARTH_M * dlon * cl)
                        + (vyn - vys) / (2.0 * R_EARTH_M * dlat);
                    let dp_pa = ps_hpa as f64 * dsigma[k] as f64 * 100.0;
                    let om = om_prev + 0.025 * dp_pa * div;
                    om_prev = om.clamp(-1.0, 1.0);
                    om_target[k] = om_prev as f32;
                    col_div += div * dsigma[k] as f64;
                    if k < 5 {
                        let wt = dsigma[k] as f64;
                        low_sum += atm_t[off + k] as f64 * wt;
                        low_w += wt;
                    }
                }
                let low_t = if low_w > 0.0 { (low_sum / low_w) as f32 } else { 0.0 };
                (om_target, col_div as f32, low_t)
            })
            .collect();
        // Zonal-mean lower-column temperature per latitude band.
        let mut row_t = vec![0.0f32; ny];
        for y in 0..ny {
            let base = y * nx;
            let mut sum = 0.0f64;
            for x in 0..nx {
                sum += fields[base + x].2 as f64;
            }
            row_t[y] = (sum / nx as f64) as f32;
        }
        let alpha = (1.0 - (-dt / 0.75).exp()) as f32;
        let old_ps = self.atm_ps_anom.clone();
        let coslat = row_coslat(self.ny);
        let ps_new: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let (tgt, div_col, low_t) = (fields[i].0, fields[i].1, fields[i].2);
                let _ = tgt;
                let ps_target = (-0.45e6 * div_col - 0.04 * (low_t - row_t[y])).clamp(-4.0, 4.0);
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let nb = 0.25 * (old_ps[y * nx + xm] + old_ps[y * nx + xp]
                    + old_ps[yn * nx + x] + old_ps[ys * nx + x]);
                let smooth = 0.20 * (nb - old_ps[i]);
                let old = old_ps[i];
                let mut v = old + alpha * (ps_target + smooth - old);
                // Weak gravity-wave damping toward zero anomaly at high latitude.
                v *= 1.0 - 0.015 * dt as f32 * (1.0 - coslat[y]);
                v.clamp(-5.0, 5.0)
            })
            .collect();
        // Update omega and ps_anom in place.
        let omega_out: Vec<f32> = {
            let mut out = vec![0.0f32; n * l];
            let om_old = &self.atm_omega;
            out.par_chunks_mut(l).enumerate().for_each(|(i, dst)| {
                let tgt = fields[i].0;
                let off = i * l;
                for k in 0..l {
                    let old = om_old[off + k];
                    dst[k] = (old + alpha * (tgt[k] - old)).clamp(-1.0, 1.0);
                }
            });
            out
        };
        // Keep unused pfrac reference out of hot loop.
        let _ = pfrac;
        self.atm_omega = omega_out;
        self.atm_ps_anom = ps_new;
    }

    /// Daily aerosol/dust cycle: semi-Lagrangian transport by surface wind,
    /// emissions from dry bare soil, wildfires and volcanism plus sea-salt from
    /// strong ocean winds, wet scavenging by precipitation and dry deposition.
    pub fn aerosol_step(&mut self, dt_days: f32) {
        if !self.atm_m20_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dt = dt_days.max(0.0) as f32;
        let dt_s = dt_days.max(0.0) as f64 * 86400.0;
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let wind_u = &self.wind_u;
        let wind_v = &self.wind_v;
        let aer = &self.aerosol;
        let advected: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let cl = (lat.cos() as f64).max(0.15);
                let u = wind_u[i] as f64;
                let v = wind_v[i] as f64;
                let dxi = u * dt_s / (R_EARTH_M * dlon * cl);
                let dyi = v * dt_s / (R_EARTH_M * dlat);
                let sx = x as f64 - dxi;
                let sy = (y as f64 - dyi).clamp(0.0, (ny - 1) as f64);
                let x0f = sx.floor();
                let fx = (sx - x0f) as f32;
                let x0 = x0f.rem_euclid(nx as f64) as usize;
                let x1 = (x0 + 1) % nx;
                let y0 = sy.floor() as usize;
                let y1 = (y0 + 1).min(ny - 1);
                let fy = (sy - y0 as f64) as f32;
                let a = aer[y0 * nx + x0] + (aer[y0 * nx + x1] - aer[y0 * nx + x0]) * fx;
                let b = aer[y1 * nx + x0] + (aer[y1 * nx + x1] - aer[y1 * nx + x0]) * fx;
                (a + (b - a) * fy).clamp(0.0, AEROSOL_CAP)
            })
            .collect();
        let out: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                let ws = (self.wind_u[i] * self.wind_u[i] + self.wind_v[i] * self.wind_v[i]).sqrt();
                let fire = self.fire.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let volc = self.volcanism.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                let src = if self.ocean[i] == 1 {
                    0.0018 * (ws - 8.0).max(0.0)
                } else {
                    let dry = (1.0 - (self.veg[i] / 5.0).clamp(0.0, 1.0))
                        * (1.0 - (self.snow[i] / 20.0).clamp(0.0, 1.0))
                        * (1.0 - 0.5 * (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0));
                    0.0045 * ws * dry + 0.03 * fire + 0.008 * volc
                };
                let sink = 0.035 + 0.035 * self.precip[i].clamp(0.0, 20.0);
                (advected[i] + dt * (src - sink * advected[i])).clamp(0.0, AEROSOL_CAP)
            })
            .collect();
        self.aerosol = out;
    }

    /// Diagnose geopotential-height geostrophic winds on all 16 levels from the
    /// temperature/humidity/pressure-anomaly field (thermal wind shear), blended
    /// with surface winds in the boundary layer, and advance the prognostic
    /// momentum field with Coriolis adjustment toward that balance plus Rayleigh
    /// drag. Capped at 55 m/s.
    pub fn update_thermal_winds(&mut self) {
        let l = ATM_LAYERS;
        if !self.atm_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let log_ratio = atm_log_ratio();
        let have_ps = self.atm_ps_anom.len() == n;
        let mut zmid = vec![0.0f32; n * l];
        {
            let elev = &self.elev;
            let atm_t = &self.atm_t;
            let atm_q = &self.atm_q;
            let ps_anom = &self.atm_ps_anom;
            zmid.par_chunks_mut(l).enumerate().for_each(|(i, out)| {
                let mut z = elev[i].max(0.0) as f64;
                let pshift = if have_ps { 1.8 * ps_anom[i] as f64 } else { 0.0 };
                let off = i * l;
                for k in 0..l {
                    let tv = (atm_t[off + k] as f64 + 273.15).max(120.0)
                        * (1.0 + 0.608 * atm_q[off + k].max(0.0) as f64 / 1000.0);
                    let dz = RD_AIR * tv / G_GRAV * log_ratio[k] as f64;
                    out[k] = (z + 0.5 * dz) as f32 + pshift as f32;
                    z += dz;
                }
            });
        }
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let omega = 7.2921e-5f64;
        let fmin = 2.0 * omega * 15.0f64.to_radians().sin();
        let dt_cor = 10800.0f64; // Coriolis coupling over a 3 h adjustment step
        let alpha_m = 0.80f64; // relaxation toward the pressure/geostrophic balance
        let World { atm_u, atm_v, wind_u, wind_v, .. } = self;
        atm_u
            .par_chunks_mut(l)
            .zip(atm_v.par_chunks_mut(l))
            .enumerate()
            .for_each(|(i, (uo, vo))| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let f = 2.0 * omega * lat.sin();
                let feff = if f >= 0.0 { f.max(fmin) } else { f.min(-fmin) };
                let cl = (lat.cos() as f64).max(0.15);
                let xm = (x + nx - 1) % nx;
                let xp = (x + 1) % nx;
                let yn = y.saturating_sub(1);
                let ys = (y + 1).min(ny - 1);
                let wu = wind_u[i] as f64;
                let wv = wind_v[i] as f64;
                let base = i * l;
                let beta = (f * dt_cor).clamp(-0.12, 0.12);
                for k in 0..l {
                    let z_xp = zmid[(y * nx + xp) * l + k] as f64;
                    let z_xm = zmid[(y * nx + xm) * l + k] as f64;
                    let z_yn = zmid[(yn * nx + x) * l + k] as f64;
                    let z_ys = zmid[(ys * nx + x) * l + k] as f64;
                    let dzdx = (z_xp - z_xm) / (2.0 * R_EARTH_M * dlon * cl);
                    let dzdy_n = (z_yn - z_ys) / (2.0 * R_EARTH_M * dlat);
                    let ug = -(G_GRAV / feff) * dzdy_n;
                    let vg = (G_GRAV / feff) * dzdx;
                    let zk = zmid[base + k] as f64;
                    let bl = 0.60 * (-zk / 2200.0).exp();
                    let ug_t = (1.0 - bl) * ug + bl * wu;
                    let vg_t = (1.0 - bl) * vg + bl * wv;
                    let ou = uo[k] as f64;
                    let ov = vo[k] as f64;
                    // Damped inertial adjustment of the ageostrophic momentum:
                    // du' = (1-alpha)du - beta*dv, dv' = beta*du + (1-alpha)dv.
                    let du = ou - ug_t;
                    let dv = ov - vg_t;
                    let du2 = (1.0 - alpha_m) * du - beta * dv;
                    let dv2 = beta * du + (1.0 - alpha_m) * dv;
                    let mut un = ug_t + du2;
                    let mut vn = vg_t + dv2;
                    let sp = (un * un + vn * vn).sqrt();
                    if sp > 55.0 {
                        let sc = 55.0 / sp;
                        un *= sc;
                        vn *= sc;
                    }
                    uo[k] = un.clamp(-55.0, 55.0) as f32;
                    vo[k] = vn.clamp(-55.0, 55.0) as f32;
                }
            });
    }

    /// Yearly M23 deep-geodynamics step: slowly evolving mantle potential
    /// temperature coupled to subduction flux and supercontinent insulation;
    /// hotspot plume-head/flux cycles and slow mantle drift of hotspot centres;
    /// dynamic topography (added slowly to terrain) and metamorphic CO2
    /// degassing from subduction/orogeny and crustal carbon.
    pub fn mantle_step(&mut self, dt_years: f32) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dt = dt_years.max(0.0);
        if dt <= 0.0 {
            return;
        }
        let h = self.hotspot_count as usize;
        if self.dynamic_topo.len() != n || self.hotspot_flux.len() != h
            || self.hotspot_head_km.len() != h || self.hotspot_drift_deg_myr.len() != 2 * h
        {
            self.init_extensions();
        }
        // Subduction/convergent fraction and mantle thermal evolution.
        let mut conv_cells = 0u64;
        for i in 0..n {
            if self.plate_boundary.get(i).copied().unwrap_or(0) == 1 {
                conv_cells += 1;
            }
        }
        let conv_frac = conv_cells as f32 / n.max(1) as f32;
        let sc = self.supercontinent_index.clamp(0.0, 1.0);
        let target = (MANTLE_TEMP_INIT_C + 150.0 * (sc - 0.35)
            - 900.0 * (conv_frac - 0.030))
            .clamp(MANTLE_TEMP_MIN_C, MANTLE_TEMP_MAX_C);
        let old_mt = self.mantle_temp_c.clamp(MANTLE_TEMP_MIN_C, MANTLE_TEMP_MAX_C);
        let mt = old_mt + (target - old_mt) * (0.025 * dt).clamp(0.0, 0.2);
        self.mantle_temp_c = mt.clamp(MANTLE_TEMP_MIN_C, MANTLE_TEMP_MAX_C);
        let mtf = (self.mantle_temp_c / MANTLE_TEMP_INIT_C).clamp(0.8, 1.25);

        // Hotspot plume heads/flux cycles and slow mantle drift.
        if h > 0 && self.hotspot_center.len() == 3 * h && self.hotspot_strength.len() == h {
            let t = self.tick as f32;
            for hidx in 0..h {
                let base = self.hotspot_strength[hidx].clamp(0.2, 1.5);
                let phase = (t * 0.0012 + hidx as f32 * 1.7).sin();
                let flux = (base * (0.72 + 0.28 * phase) * mtf).clamp(0.2, 2.0);
                self.hotspot_flux[hidx] = flux;
                let hd = self.hotspot_head_km[hidx].clamp(HOTSPOT_HEAD_MIN_KM, HOTSPOT_HEAD_MAX_KM);
                let htarget = (140.0 + 260.0 * flux).clamp(HOTSPOT_HEAD_MIN_KM, HOTSPOT_HEAD_MAX_KM);
                self.hotspot_head_km[hidx] = (hd + (htarget - hd) * (0.08 * dt).clamp(0.0, 0.3))
                    .clamp(HOTSPOT_HEAD_MIN_KM, HOTSPOT_HEAD_MAX_KM);
                let mut dlon = 0.35 * (t * 0.0007 + hidx as f32 * 2.1).sin();
                let mut dlat = 0.25 * (t * 0.0009 + hidx as f32 * 1.3).cos();
                if self.mantle_u.len() == n {
                    let cc = [self.hotspot_center[3 * hidx], self.hotspot_center[3 * hidx + 1], self.hotspot_center[3 * hidx + 2]];
                    let la = cc[2].clamp(-1.0, 1.0).asin();
                    let lo = cc[1].atan2(cc[0]);
                    let hx = (((lo.to_degrees() + 180.0) / 360.0 * nx as f32).floor() as i32).rem_euclid(nx as i32) as usize;
                    let hy = (((90.0 - la.to_degrees()) / 180.0 * ny as f32).floor() as i32).clamp(0, ny as i32 - 1) as usize;
                    let j = hy * nx + hx;
                    dlon += 0.003 * self.mantle_u[j];
                    dlat += 0.003 * self.mantle_v[j];
                }
                self.hotspot_drift_deg_myr[2 * hidx] = dlon;
                self.hotspot_drift_deg_myr[2 * hidx + 1] = dlat;
                let c = [self.hotspot_center[3 * hidx], self.hotspot_center[3 * hidx + 1], self.hotspot_center[3 * hidx + 2]];
                let mut lat = c[2].clamp(-1.0, 1.0).asin();
                let mut lon = c[1].atan2(c[0]);
                lat = (lat + dlat.to_radians() * 0.05 * dt).clamp(-1.45, 1.45);
                lon += dlon.to_radians() * 0.05 * dt;
                let (sl, cl) = lat.sin_cos();
                self.hotspot_center[3 * hidx] = cl * lon.cos();
                self.hotspot_center[3 * hidx + 1] = cl * lon.sin();
                self.hotspot_center[3 * hidx + 2] = sl;
            }
        }
        // M36 mantle-flow proxy: plate Euler drift + thermal convection + plume
        // outflow, stored as east/north components for diagnostics/coupling.
        if self.mantle_u.len() == n && self.mantle_v.len() == n && self.plate.len() == n {
            let nx2 = nx;
            let ny2 = ny;
            let omega = 7.2921e-5f64;
            let _ = omega;
            let po = self.plate_omega.clone();
            let pl = self.plate.clone();
            let pc = self.plate_center.clone();
            let hc0 = self.hotspot_center.clone();
            let hs0 = self.hotspot_strength.clone();
            let hcount = self.hotspot_count as usize;
            let t = self.tick as f32;
            let flow: Vec<(f32, f32)> = (0..n).into_par_iter().map(|i| {
                let x = i % nx2;
                let y = i / nx2;
                let r = cell_unit(x, y, nx2, ny2);
                let p = (pl[i] as usize).min(po.len() / 3 - 1);
                let w = [po[3 * p], po[3 * p + 1], po[3 * p + 2]];
                let c = [pc.get(3 * p).copied().unwrap_or(0.0), pc.get(3 * p + 1).copied().unwrap_or(0.0), pc.get(3 * p + 2).copied().unwrap_or(0.0)];
                let _ = c;
                let v = cross3(w, r);
                let lat = row_lat_rad(y, ny2) as f32;
                let lon = col_lon_rad(x, nx2) as f32;
                let (sl, cl) = lat.sin_cos();
                let (so, co) = lon.sin_cos();
                let east = [-so, 0.0, co];
                let north = [-sl * co, cl, -sl * so];
                let mut ve = dot3(v, east) * 6371.0 * 10.0;
                let mut vn = dot3(v, north) * 6371.0 * 10.0;
                ve += 6.0 * (2.0 * lon + t * 0.0004).sin() * cl;
                vn += 5.0 * (2.0 * lat).cos() * (lon + t * 0.0003).sin();
                if hcount > 0 && hc0.len() == 3 * hcount && hs0.len() == hcount {
                    for h in 0..hcount {
                        let hc = [hc0[3 * h], hc0[3 * h + 1], hc0[3 * h + 2]];
                        let dot = dot3(r, hc).clamp(-1.0, 1.0);
                        if dot > 0.8 {
                            let f = ((dot - 0.8) / 0.2).clamp(0.0, 1.0) * hs0[h] * 18.0;
                            let lat_c = hc[2].clamp(-1.0, 1.0).asin();
                            let lon_c = hc[1].atan2(hc[0]);
                            ve += f * (lon - lon_c).sin();
                            vn += f * (lat - lat_c).tan().clamp(-1.5, 1.5);
                        }
                    }
                }
                (ve.clamp(-80.0, 80.0) as f32, vn.clamp(-80.0, 80.0) as f32)
            }).collect();
            for i in 0..n {
                self.mantle_u[i] = flow[i].0;
                self.mantle_v[i] = flow[i].1;
            }
        }
        if self.litho_strength.len() == n {
            for i in 0..n {
                let thick = self.crust_thick.get(i).copied().unwrap_or(30.0);
                let age = self.crust_age.get(i).copied().unwrap_or(0.0);
                let mtf_l = (self.mantle_temp_c / MANTLE_TEMP_INIT_C).clamp(0.7, 1.4);
                self.litho_strength[i] = ((thick / 35.0) * (1.0 + 0.15 * (age / 180.0).min(1.5))
                    * mtf_l).clamp(0.4, 1.8);
            }
        }
        // Dynamic topography from plume heads, ridges, subduction and mantle
        // temperature; slowly nudges terrain toward the dynamic target.
        let hc = self.hotspot_center.clone();
        let hs = self.hotspot_strength.clone();
        let hf = self.hotspot_flux.clone();
        let hh = self.hotspot_head_km.clone();
        let boundaries = self.plate_boundary.clone();
        let old_elev = self.elev.clone();
        let old_topo = self.dynamic_topo.clone();
        let hcos = (2.2 * HOTSPOT_RADIUS_DEG.to_radians()).cos();
        let out: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let mut hs_inf = 0.0f32;
                if h > 0 && hc.len() == 3 * h && hs.len() == h && hf.len() == h && hh.len() == h {
                    let r = cell_unit(x, y, nx, ny);
                    for k in 0..h {
                        let c = [hc[3 * k], hc[3 * k + 1], hc[3 * k + 2]];
                        let dot = dot3(r, c);
                        if dot > hcos {
                            let f = ((dot - hcos) / (1.0 - hcos)).clamp(0.0, 1.0);
                            let f = f * f * (3.0 - 2.0 * f);
                            hs_inf += f * hs[k] * hf[k] * (hh[k] / 300.0).clamp(0.3, 1.8);
                        }
                    }
                }
                let bt = boundaries.get(i).copied().unwrap_or(0);
                let ridge = if bt == 2 { 1.0 } else { 0.0 };
                let trench = if bt == 1 && self.ocean.get(i).copied().unwrap_or(0) == 1 { 1.0 } else { 0.0 };
                let target_topo = (220.0 * (mtf - 1.0) + 520.0 * hs_inf + 180.0 * ridge - 260.0 * trench)
                    .clamp(-DYNAMIC_TOPO_CAP_M, DYNAMIC_TOPO_CAP_M);
                let new_topo = old_topo[i] + (target_topo - old_topo[i]) * (0.04 * dt).clamp(0.0, 0.25);
                let delta = new_topo - old_topo[i];
                let new_elev = (old_elev[i] + 0.5 * delta).clamp(-7500.0, 7500.0);
                (new_topo.clamp(-DYNAMIC_TOPO_CAP_M, DYNAMIC_TOPO_CAP_M), new_elev)
            })
            .collect();
        for i in 0..n {
            self.dynamic_topo[i] = out[i].0;
            self.elev[i] = out[i].1;
        }
        // Metamorphic CO2 degassing from subduction/orogeny and crustal carbon.
        let crust_f = (self.crust_carbon_gt / 50_000_000.0).clamp(0.25, 1.5);
        let met = ((conv_frac * 55.0 + 0.20 * (mtf - 1.0).max(0.0) + 0.06)
            * crust_f)
            .clamp(0.0, 3.5);
        self.metamorphic_degassing_gtc_yr = met;
        if met > 0.0 {
            let dppm = met * dt / CO2_PER_PPM_GT;
            self.co2_ppm = ((self.co2_ppm as f64 + dppm as f64) as f32).clamp(50.0, 5000.0);
            self.crust_carbon_gt = (self.crust_carbon_gt - met * dt * 0.2).max(1000.0);
        }
        // Rebuild river routing after small dynamic-topography changes.
        if dt >= 1.0 {
            self.rebuild_flow();
        }
    }

    /// Seed mantle-fixed hotspots and plate-drive diagnostics; recompute the
    /// continental concentration index. Used for new worlds and v1-v6 migration.
    pub fn init_geodynamics(&mut self) {
        let h = HOTSPOT_COUNT;
        let k = self.plate_count as usize;
        if self.hotspot_count as usize != h
            || self.hotspot_center.len() != 3 * h
            || self.hotspot_strength.len() != h
        {
            let seed = self.seed;
            let mut centers: Vec<[f32; 3]> = Vec::with_capacity(h);
            let golden = PI * (3.0 - 5.0f64.sqrt());
            for p in 0..h {
                let z = 1.0 - 2.0 * (p as f64 + 0.5) / h as f64;
                let r = (1.0 - z * z).max(0.0).sqrt();
                let th = golden * p as f64;
                centers.push([(r * th.cos()) as f32, z as f32, (r * th.sin()) as f32]);
            }
            let axis = rand_unit_vec(seed ^ 0x40A7_5001);
            let angle = 2.0 * PI as f32 * rand01(seed ^ 0x40A7_5002);
            for c in centers.iter_mut() {
                *c = norm3(rotate_about(*c, axis, angle));
            }
            let mut hc = Vec::with_capacity(3 * h);
            let mut hs = Vec::with_capacity(h);
            for p in 0..h {
                hc.extend_from_slice(&centers[p]);
                hs.push(0.55 + 0.45 * rand01(seed ^ 0x40A7_6000 ^ (p as u64).wrapping_mul(0x9E37_79B9)));
            }
            self.hotspot_count = h as u8;
            self.hotspot_center = hc;
            self.hotspot_strength = hs;
        }
        if self.plate_slab.len() != k {
            self.plate_slab = vec![0.0f32; k];
        }
        if self.plate_ridge.len() != k {
            self.plate_ridge = vec![0.0f32; k];
        }
        let (idx, state) = self.supercontinent_metrics();
        self.supercontinent_index = idx;
        self.supercontinent_state = state;
    }

    /// Continental concentration index (sum of squared land shares per plate)
    /// and its qualitative state (0 dispersed, 1 assembling, 2 assembled,
    /// 3 breaking up).
    pub fn supercontinent_metrics(&self) -> (f32, u8) {
        let k = self.plate_count as usize;
        if k == 0 {
            return (0.0, 0);
        }
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let coslat = row_coslat(ny);
        let mut land = vec![0.0f32; k];
        let mut total = 0.0f32;
        for y in 0..ny {
            let w = coslat[y];
            if w <= 0.0 {
                continue;
            }
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if i >= n {
                    break;
                }
                if self.ocean[i] == 0 {
                    let p = (self.plate.get(i).copied().unwrap_or(0) as usize).min(k - 1);
                    land[p] += w;
                    total += w;
                }
            }
        }
        if total <= 0.0 {
            return (0.0, 0);
        }
        let mut idx = 0.0f32;
        for p in 0..k {
            let s = land[p] / total;
            idx += s * s;
        }
        let idx = idx.clamp(0.0, 1.0);
        let state = if idx >= SUPER_INDEX_HIGH {
            2
        } else if idx <= SUPER_INDEX_LOW {
            0
        } else if idx >= 0.5 * (SUPER_INDEX_LOW + SUPER_INDEX_HIGH) {
            1
        } else {
            3
        };
        (idx, state)
    }

    /// Plate force balance: accumulate slab pull (oceanic subduction; older
    /// slabs pull harder), ridge push (divergent boundaries) and collision/
    /// transform resistance as torque vectors r x F per plate, divide by plate
    /// area, integrate with mantle drag, and cap Euler rates to a watchable
    /// 2-19 km/yr. Also updates the continental-cycle index/state.
    fn update_plate_forces(&mut self, kin: &PlateKin, dt_years: f32) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let k = self.plate_count as usize;
        if k == 0 {
            return;
        }
        let dt = dt_years.max(1e-6);
        let coslat = row_coslat(ny);
        let mut slab = vec![[0.0f32; 3]; k];
        let mut ridge = vec![[0.0f32; 3]; k];
        let mut resist = vec![[0.0f32; 3]; k];
        let mut area = vec![0.0f32; k];
        let mut land = vec![0.0f32; k];
        let mut total_land = 0.0f32;
        let mut slab_mag = vec![0.0f32; k];
        let mut ridge_mag = vec![0.0f32; k];
        for y in 0..ny {
            let w = coslat[y];
            if w <= 0.0 {
                continue;
            }
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                let p = self.plate[i] as usize;
                if p >= k {
                    continue;
                }
                area[p] += w;
                if self.ocean[i] == 0 {
                    land[p] += w;
                    total_land += w;
                }
            }
        }
        let pc = self.plate_center.clone();
        for i in 0..n {
            let p = self.plate[i] as usize;
            if p >= k {
                continue;
            }
            let x = i % nx;
            let y = i / nx;
            let w = coslat[y];
            if w <= 0.0 {
                continue;
            }
            let r = cell_unit(x, y, nx, ny);
            let bti = self.plate_boundary[i];
            for d in 0..8 {
                let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                let j = jy * nx + jx;
                if j == i {
                    continue;
                }
                let q = self.plate[j] as usize;
                if q >= k || q == p || p > q {
                    continue;
                }
                let btj = self.plate_boundary[j];
                let bt = if bti != 0 { bti } else { btj };
                if bt == 0 {
                    continue;
                }
                let rj = cell_unit(jx, jy, nx, ny);
                let conv_i = kin.conv[i];
                let conv_j = kin.conv[j];
                let convv = if conv_i.abs() >= conv_j.abs() { conv_i } else { conv_j };
                let strength = (convv.abs() / TECT_CONV_THRESHOLD).clamp(0.25, 2.5);
                if bt == 1 && convv > TECT_CONV_THRESHOLD {
                    let oi = self.ocean[i] == 1;
                    let oj = self.ocean[j] == 1;
                    let sub: Option<(usize, usize)> = if oi != oj {
                        if oi { Some((i, p)) } else { Some((j, q)) }
                    } else if oi && oj {
                        if p < q { Some((i, p)) } else { Some((j, q)) }
                    } else {
                        None
                    };
                    if let Some((si, sp)) = sub {
                        let vs = kin.vel[si];
                        let vm = (vs[0] * vs[0] + vs[1] * vs[1] + vs[2] * vs[2]).sqrt();
                        if vm > 1e-9 {
                            let vh = [vs[0] / vm, vs[1] / vm, vs[2] / vm];
                            let ric = if si == i { r } else { rj };
                            let tq = cross3(ric, vh);
                            let agef = (1.0 + self.crust_age[si] / 120.0).clamp(0.6, 2.2);
                            let mantle_f = (self.mantle_temp_c / MANTLE_TEMP_INIT_C).clamp(0.7, 1.4);
                            let lith_f = self.litho_strength.get(si).copied().unwrap_or(1.0).clamp(0.4, 1.8);
                            let mag = strength * agef * mantle_f / lith_f.sqrt() * w;
                            slab[sp][0] += tq[0] * mag;
                            slab[sp][1] += tq[1] * mag;
                            slab[sp][2] += tq[2] * mag;
                            slab_mag[sp] += mag;
                        }
                    } else {
                        // Continental collision: resist both plates' motion.
                        let mag = 1.2 * strength * w;
                        for &(ci, cp, ric) in &[(i, p, r), (j, q, rj)] {
                            let v = kin.vel[ci];
                            let vm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                            if vm > 1e-9 {
                                let vh = [-v[0] / vm, -v[1] / vm, -v[2] / vm];
                                let tq = cross3(ric, vh);
                                resist[cp][0] += tq[0] * mag;
                                resist[cp][1] += tq[1] * mag;
                                resist[cp][2] += tq[2] * mag;
                            }
                        }
                    }
                } else if bt == 2 && convv < -TECT_CONV_THRESHOLD {
                    // Ridge push: away from the ridge toward each plate interior;
                    // hotter mantle raises ridge-push drive.
                    let mantle_f = (self.mantle_temp_c / MANTLE_TEMP_INIT_C).clamp(0.7, 1.4);
                    let mag = strength * mantle_f * w;
                    for &(cp, ric) in &[(p, r), (q, rj)] {
                        let c = [pc[3 * cp], pc[3 * cp + 1], pc[3 * cp + 2]];
                        let dot = dot3(c, ric);
                        let dir = [c[0] - ric[0] * dot, c[1] - ric[1] * dot, c[2] - ric[2] * dot];
                        let dm = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt();
                        if dm > 1e-6 {
                            let dh = [dir[0] / dm, dir[1] / dm, dir[2] / dm];
                            let tq = cross3(ric, dh);
                            ridge[cp][0] += tq[0] * mag;
                            ridge[cp][1] += tq[1] * mag;
                            ridge[cp][2] += tq[2] * mag;
                            ridge_mag[cp] += mag;
                        }
                    }
                } else if bt == 3 {
                    let mag = 0.2 * strength * w;
                    for &(ci, cp, ric) in &[(i, p, r), (j, q, rj)] {
                        let v = kin.vel[ci];
                        let vm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                        if vm > 1e-9 {
                            let vh = [-v[0] / vm, -v[1] / vm, -v[2] / vm];
                            let tq = cross3(ric, vh);
                            resist[cp][0] += tq[0] * mag;
                            resist[cp][1] += tq[1] * mag;
                            resist[cp][2] += tq[2] * mag;
                        }
                    }
                }
            }
        }
        let mut new_omega = self.plate_omega.clone();
        if new_omega.len() < 3 * k {
            new_omega = vec![0.0f32; 3 * k];
        }
        for p in 0..k {
            let inv = 1.0 / area[p].max(1e-6);
            let dr = [
                (slab[p][0] + ridge[p][0] + resist[p][0]) * inv,
                (slab[p][1] + ridge[p][1] + resist[p][1]) * inv,
                (slab[p][2] + ridge[p][2] + resist[p][2]) * inv,
            ];
            let w = [self.plate_omega[3 * p], self.plate_omega[3 * p + 1], self.plate_omega[3 * p + 2]];
            let mantle_f = (self.mantle_temp_c / MANTLE_TEMP_INIT_C).clamp(0.7, 1.4);
            let drive_k = PLATE_DRIVE_K * mantle_f;
            let damp_k = PLATE_DAMP_K * (1.0 + 0.25 * (1.0 - mantle_f));
            let mut nw = [
                w[0] + dt * (drive_k * dr[0] - damp_k * w[0]),
                w[1] + dt * (drive_k * dr[1] - damp_k * w[1]),
                w[2] + dt * (drive_k * dr[2] - damp_k * w[2]),
            ];
            let mut mag = (nw[0] * nw[0] + nw[1] * nw[1] + nw[2] * nw[2]).sqrt();
            if mag < 1e-12 {
                nw = w;
                mag = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
            }
            if mag > 1e-12 {
                let target = mag.clamp(PLATE_OMEGA_FLOOR, PLATE_OMEGA_MAX);
                let sc = target / mag;
                nw = [nw[0] * sc, nw[1] * sc, nw[2] * sc];
            }
            new_omega[3 * p] = nw[0];
            new_omega[3 * p + 1] = nw[1];
            new_omega[3 * p + 2] = nw[2];
            self.plate_slab[p] = slab_mag[p] * inv;
            self.plate_ridge[p] = ridge_mag[p] * inv;
        }
        self.plate_omega = new_omega;
        // Continental concentration index and cycle transitions.
        let idx = if total_land > 0.0 {
            let mut ssum = 0.0f32;
            for p in 0..k {
                let share = land[p] / total_land;
                ssum += share * share;
            }
            ssum.clamp(0.0, 1.0)
        } else {
            0.0
        };
        let old_idx = self.supercontinent_index;
        let old_state = self.supercontinent_state;
        let new_state = if idx >= SUPER_INDEX_HIGH {
            2
        } else if idx <= SUPER_INDEX_LOW {
            0
        } else if old_state == 2 {
            3
        } else if old_state == 0 {
            1
        } else if idx > old_idx + 5e-4 {
            1
        } else if idx < old_idx - 5e-4 {
            3
        } else {
            old_state
        };
        self.supercontinent_index = idx;
        self.supercontinent_state = new_state;
        let major = (new_state == 2 && old_state != 2)
            || (old_state == 2 && new_state != 2)
            || (new_state == 0 && old_state != 0);
        if major && old_idx > 0.0 {
            let top = land.iter().cloned().fold(0.0f32, f32::max) / total_land.max(1e-6);
            let label = match new_state {
                0 => "continents dispersed",
                1 => "continents assembling",
                2 => "supercontinent assembled",
                _ => "supercontinent breaking up",
            };
            self.add_event(
                EventKind::Geology,
                format!(
                    "Continental cycle · {} · concentration {:.2} · largest land share {:.0}%",
                    label,
                    idx,
                    top * 100.0
                ),
            );
        }
    }

    fn marine_layout_ok(&self) -> bool {
        let n = self.n();
        self.ocean_nutr.len() == n && self.plankton.len() == n && self.fish.len() == n
    }

    fn soil_layout_ok(&self) -> bool {
        let n = self.n();
        self.soil_c_fast.len() == n && self.soil_c_slow.len() == n && self.fire.len() == n
    }

    /// Initialise marine nutrients/plankton/fish and land soil-carbon pools
    /// from the current climate and surface state (new worlds and v1-v5 migration).
    pub fn init_marine_soil(&mut self) {
        let n = self.n();
        self.ocean_nutr = vec![0.0f32; n];
        self.ocean_nutr_deep = 2.4;
        self.plankton = vec![0.0f32; n];
        self.fish = vec![0.0f32; n];
        self.marine_export_gtc_yr = 0.0;
        self.soil_c_fast = vec![0.0f32; n];
        self.soil_c_slow = vec![0.0f32; n];
        self.fire = vec![0.0f32; n];
        for i in 0..n {
            let t = self.temp[i];
            if self.ocean[i] == 1 {
                let f_temp = ((t + 1.5) / 10.0).clamp(0.0, 1.0) * ((34.0 - t) / 10.0).clamp(0.05, 1.0);
                let icef = 1.0 - 0.8 * self.ice[i];
                self.ocean_nutr[i] = (0.25 + 0.55 * f_temp).clamp(0.05, 2.0);
                self.plankton[i] = (0.6 + 3.0 * f_temp * icef).clamp(0.05, 20.0);
                self.fish[i] = (0.02 + 0.06 * self.plankton[i]).clamp(0.005, 10.0);
            } else {
                let sf = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
                let v = self.veg[i].max(0.0);
                // Seed pools near local equilibrium with current veg turnover so
                // the new soil-carbon sink/source starts close to balanced.
                let q10 = (2.0f32).powf(((t - 15.0) / 10.0).clamp(-3.0, 2.4));
                let moist = (0.25 + 0.75 * sf).clamp(0.2, 1.0);
                let kf = SOIL_FAST_K * q10 * moist;
                let ks = SOIL_SLOW_K * q10 * moist;
                let mort_rate = 0.0025 * v;
                self.soil_c_fast[i] = (mort_rate / kf.max(1e-5)).clamp(0.02, SOIL_C_FAST_CAP);
                self.soil_c_slow[i] = ((SOIL_HUMIFY_FRAC * mort_rate) / ks.max(1e-6)).clamp(0.05, SOIL_C_SLOW_CAP);
            }
        }
    }

    /// Daily marine biosphere step: upwelling/river nutrients, light- and
    /// nutrient-limited phytoplankton growth, fish grazing, detrital recycling
    /// and export to the deep ocean. Returns nothing; updates the fields and
    /// `marine_export_gtc_yr` (used by the carbon cycle biological pump).
    pub fn marine_biosphere_step(&mut self, dt_days: f32, upw: &[f32]) {
        let n = self.n();
        if !self.marine_layout_ok() {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let (_, doy, _, _) = calendar(self.tick);
        let decl = solar_declination_with(doy, self.orb_obliquity_deg);
        let dt = dt_days.max(0.0);
        let l = OCEAN_LAYERS;
        let have_bgc = self.ocean_bgc_layout_ok();
        let have_pf = self.ocean_p.len() == n && self.ocean_fe.len() == n;
        let out: Vec<(f32, f32, f32, f64, f64, f32, f32, f64)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                }
                let x = i % nx;
                let y = i / nx;
                let area = areas[y];
                // River nutrient delivery from adjacent land discharge.
                let mut qsum = 0.0f64;
                let mut qnut = 0.0f64;
                let mut qphos = 0.0f64;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    if self.ocean[j] == 0 {
                        let dq = self.discharge[j].max(0.0) as f64;
                        qsum += dq;
                        let sn = self.soil_n.get(j).copied().unwrap_or(2.0).clamp(0.1, 8.0);
                        qnut += dq * (0.4f64 + 0.6 * sn as f64 / 2.0).clamp(0.2, 2.0);
                        let sp = self.soil_p.get(j).copied().unwrap_or(0.35).clamp(0.05, SOIL_P_CAP);
                        qphos += dq * (0.25f64 + 0.75 * (sp as f64 / 0.4).clamp(0.1, 2.5));
                    }
                }
                let _ = qsum;
                let d_n_river = (qnut * 15.0 * 86400.0 * dt as f64 / (area * OCEAN_MIXED_DZ as f64)).clamp(0.0, 0.35) as f32;
                let d_p_river = (qphos * 2.0 * 86400.0 * dt as f64 / (area * OCEAN_MIXED_DZ as f64)).clamp(0.0, 0.06) as f32;
                let n_old = self.ocean_nutr[i].clamp(0.0, 10.0);
                let op_old = if have_pf { self.ocean_p[i].clamp(0.0, OCEAN_P_CAP) } else { 0.5 };
                let fe_old = if have_pf { self.ocean_fe[i].clamp(0.0, OCEAN_FE_CAP) } else { 0.4 };
                let f_p = (op_old / (op_old + 0.005)).clamp(0.10, 1.0);
                let f_fe = (fe_old / (fe_old + 0.004)).clamp(0.10, 1.0);
                // Upwelling and vertical nutrient supply are handled by the
                // 3-D ocean column solver; rivers add a local coastal source.
                let n_input = d_n_river;
                // Light: noon cosine weighted, dimmed by sea ice.
                let lat = row_lat_rad(y, ny);
                let cosz_noon = (lat.sin() * decl.sin() + lat.cos() * decl.cos()).clamp(0.0, 1.0) as f32;
                let light = ((0.05 + 0.95 * cosz_noon) * (1.0 - 0.85 * self.ice[i])).clamp(0.0, 1.0);
                let temp = self.temp[i];
                let f_temp = ((temp + 1.5) / 10.0).clamp(0.0, 1.0) * ((34.0 - temp) / 10.0).clamp(0.05, 1.0);
                let p = self.plankton[i].clamp(0.0, 60.0);
                let f = self.fish[i].clamp(0.0, 30.0);
                let n_avail = (n_old + n_input).max(0.0);
                let mut growth = p * 0.31 * light * f_temp
                    * (n_old / (n_old + 0.35)).clamp(0.0, 1.0) * f_p * f_fe * dt;
                // Cap growth by available nutrients (N, P and Fe co-limitation).
                let max_growth = (n_avail * PLANKTON_KCAL_PER_MMOL_N / dt.max(1e-6)).max(0.0);
                growth = growth.min(max_growth).max(0.0);
                let d_n_uptake = growth / PLANKTON_KCAL_PER_MMOL_N;
                let d_p_uptake = (d_n_uptake * 0.03)
                    .min(((op_old + d_p_river).max(0.0) * 0.5 / dt.max(1e-6)).max(0.0));
                let dust_fe = (self.aerosol.get(i).copied().unwrap_or(0.0).max(0.0) * 0.005 * dt).max(0.0);
                let fe_avail = fe_old + dust_fe + d_p_river * 1.2
                    + 0.0006 * (1.0 + upw.get(i).copied().unwrap_or(0.0)) * dt
                    + self.geo_fertilize as f32 * 0.004 * dt;
                let d_fe_uptake = (d_n_uptake * 0.012).min((fe_avail.max(0.0) * 0.5 / dt.max(1e-6)).max(0.0));
                // Fish grazing on plankton.
                let ing = (0.16 * f * (p / (p + 15.0)) * f_temp * dt).min(0.25 * p * dt).min(p + growth);
                let o2_now = self.ocean_o2.get(i).copied().unwrap_or(12.0);
                let f_o2 = (o2_now / 4.0).clamp(0.35, 1.0);
                let fish_growth = 0.12 * ing * f_o2;
                let fish_mort = 0.0025 * f * dt;
                let p_mort = 0.075 * p * dt;
                let new_f = (f + fish_growth - fish_mort).clamp(0.0, 15.0);
                let new_p = (p + growth - ing - p_mort).max(0.0);
                // Detrital carbon: recycled to surface nutrients or exported deep.
                let detritus = (ing - fish_growth) + p_mort + fish_mort;
                let recycle_c = 0.35 * detritus;
                let export_c = 0.65 * detritus;
                let recycle_n = recycle_c / PLANKTON_KCAL_PER_MMOL_N;
                let export_n = export_c / PLANKTON_KCAL_PER_MMOL_N;
                let new_n = (n_old + n_input + recycle_n - d_n_uptake).clamp(0.0, 10.0);
                let p_upwell = (0.002 * (1.0 + 2.0 * upw.get(i).copied().unwrap_or(0.0)) * dt).max(0.0);
                let new_op = (op_old + d_p_river + p_upwell + recycle_n * 0.025 - d_p_uptake)
                    .clamp(0.0, OCEAN_P_CAP);
                let new_fe = (fe_avail + recycle_n * 0.012 - d_fe_uptake
                    - 0.001 * fe_old * dt).clamp(0.0, OCEAN_FE_CAP);
                // Export carbon kg -> deep ocean pump; nitrogen export flux to
                // the 3-D ocean column sinking/remineralisation solver.
                let export_kg = (export_c as f64) * area / 1000.0;
                (
                    new_n,
                    new_p.clamp(0.0, 60.0),
                    new_f,
                    export_kg,
                    export_n as f64,
                    new_op,
                    new_fe,
                    0.0,
                )
            })
            .collect();
        let mut export_kg_total = 0.0f64;
        for i in 0..n {
            if self.ocean[i] == 1 {
                let o = out[i];
                self.ocean_nutr[i] = o.0;
                self.plankton[i] = o.1;
                self.fish[i] = o.2;
                export_kg_total += o.3;
                if have_pf {
                    self.ocean_p[i] = o.5.clamp(0.0, OCEAN_P_CAP);
                    self.ocean_fe[i] = o.6.clamp(0.0, OCEAN_FE_CAP);
                    if self.ocean_p_col.len() == n * l && self.ocean_fe_col.len() == n * l {
                        self.ocean_p_col[i * l] = o.5.clamp(0.0, OCEAN_P_CAP);
                        self.ocean_fe_col[i * l] = o.6.clamp(0.0, OCEAN_FE_CAP);
                    }
                }
                if have_bgc {
                    let off = i * l;
                    self.ocean_nutr_col[off] = o.0.clamp(0.0, 10.0);
                    // mmol N/m^2/day exported from the mixed layer.
                    self.ocean_export_n[i] = (o.4 as f32) * OCEAN_MIXED_DZ;
                }
            } else {
                if have_bgc {
                    self.ocean_export_n[i] = 0.0;
                }
                if have_pf {
                    self.ocean_p[i] = 0.0;
                    self.ocean_fe[i] = 0.0;
                }
            }
        }
        self.marine_export_gtc_yr = (export_kg_total * 365.25 / 1.0e12) as f32;
    }

    /// Daily soil-carbon decomposition step. Litter/labile carbon is supplied
    /// by vegetation mortality each tick; decomposition is temperature (Q10)
    /// and soil-moisture limited, with a fraction humified into the slow pool.
    /// Returns the area-integrated CO2 release in kg C.
    pub fn soil_carbon_step(&mut self, dt_days: f32) -> f64 {
        let n = self.n();
        if !self.soil_layout_ok() {
            return 0.0;
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let dt = dt_days.max(0.0);
        let out: Vec<(f32, f32, f64)> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    return (0.0, 0.0, 0.0);
                }
                let l = self.soil_c_fast[i].clamp(0.0, SOIL_C_FAST_CAP);
                let s = self.soil_c_slow[i].clamp(0.0, SOIL_C_SLOW_CAP);
                let t = self.temp[i];
                let sf = ((self.soil[i] / SOIL_CAP_MM)
                    + 0.06 * self.wetland.get(i).copied().unwrap_or(0.0))
                .clamp(0.0, 1.0);
                let q10 = (2.0f32).powf(((t - 15.0) / 10.0).clamp(-3.0, 2.4));
                let moist = (0.25 + 0.75 * sf).clamp(0.2, 1.0);
                let mic = self.soil_microbe.get(i).copied().unwrap_or(0.55).clamp(0.0, 1.0);
                let mf = 0.40 + 1.10 * mic;
                let kf = SOIL_FAST_K * q10 * moist * mf;
                let ks = SOIL_SLOW_K * q10 * moist * mf;
                let fl = (l * kf * dt).min(l);
                let hum = SOIL_HUMIFY_FRAC * fl;
                let sl = (s * ks * dt).min(s);
                let resp = (fl - hum) + sl;
                let nl = (l - fl).clamp(0.0, SOIL_C_FAST_CAP);
                let ns = (s + hum - sl).clamp(0.0, SOIL_C_SLOW_CAP);
                let area = areas[i / nx];
                (nl, ns, resp as f64 * area)
            })
            .collect();
        let mut release = 0.0f64;
        for i in 0..n {
            if self.ocean[i] == 0 {
                self.soil_c_fast[i] = out[i].0;
                self.soil_c_slow[i] = out[i].1;
                release += out[i].2;
            }
        }
        release
    }

    /// Daily wildfire step: deterministic dry-season ignitions, one-cell-per-day
    /// spread to dry fuelled neighbours, fuel combustion (vegetation, litter,
    /// some humus), char formation and CO2 release. Returns (CO2 release kg C,
    /// fraction of land area burning).
    pub fn fire_step(&mut self, dt_days: f32, _coslat: &[f32]) -> (f64, f64) {
        let n = self.n();
        if !self.soil_layout_ok() {
            return (0.0, 0.0);
        }
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let day = self.tick / TICKS_PER_DAY;
        let seed = self.seed;
        let dt = dt_days.max(0.0);
        let mut new_fire = self.fire.clone();
        let active: Vec<usize> = (0..n)
            .filter(|&i| self.ocean[i] == 0 && self.fire[i] > 0.01)
            .collect();
        for &i in &active {
            new_fire[i] = (self.fire[i] * FIRE_DECAY).clamp(0.0, 1.0);
        }
        // Spread from burning cells to dry fuelled neighbours.
        for &i in &active {
            let fi = self.fire[i];
            if fi < 0.08 {
                continue;
            }
            let x = i % nx;
            let y = i / nx;
            for d in 0..8 {
                let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                let j = jy * nx + jx;
                if self.ocean[j] == 1 || self.fire[j] > 0.3 {
                    continue;
                }
                let sf = (self.soil[j] / SOIL_CAP_MM).clamp(0.0, 1.0);
                let dryness = (1.0 - sf / 0.55).clamp(0.0, 1.0);
                if dryness < 0.25 || self.snow[j] > 2.0 {
                    continue;
                }
                let fuel = (self.veg[j] * 0.30 + self.soil_c_fast[j]).max(0.0);
                if fuel < 0.25 {
                    continue;
                }
                let fuel_factor = (fuel / 1.5).clamp(0.0, 1.5);
                let prob = 0.20 * fi * dryness * fuel_factor * dt;
                let h = hash_cell(seed, j, 0xF1AE_0000 ^ day);
                if h < prob {
                    let nf = (fi * 0.8).min(0.85).max(new_fire[j]);
                    new_fire[j] = nf;
                }
            }
        }
        // Lightning/dry-season ignitions.
        for i in 0..n {
            if self.ocean[i] == 1 || self.fire[i] > 0.02 {
                continue;
            }
            if self.temp[i] < 8.0 || self.snow[i] > 1.0 {
                continue;
            }
            let sf = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
            let dryness = (1.0 - sf / 0.5).clamp(0.0, 1.0);
            if dryness < 0.45 {
                continue;
            }
            let fuel = self.veg[i] * 0.30 + self.soil_c_fast[i];
            if fuel < 0.35 {
                continue;
            }
            let tf = ((self.temp[i] - 5.0) / 25.0).clamp(0.2, 1.2);
            let p = FIRE_IGNITE_P * dryness * (fuel / 1.5).min(1.5) * tf * dt;
            let h = hash_cell(seed, i, 0x1617_0000 ^ day);
            if h < p {
                new_fire[i] = new_fire[i].max(0.5);
            }
        }
        // Combust fuels in cells that were already burning.
        let mut release_kg = 0.0f64;
        let mut burned_area = 0.0f64;
        let mut land_area = 0.0f64;
        for y in 0..ny {
            let area = row_area_m2(y, nx, ny, &dsin);
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    continue;
                }
                land_area += area;
                if new_fire[i] > 0.05 {
                    burned_area += area;
                }
                let fi = self.fire[i];
                if fi <= 0.01 {
                    continue;
                }
                let sf = (self.soil[i] / SOIL_CAP_MM).clamp(0.0, 1.0);
                let mut dry = (1.0 - sf / 0.55).clamp(0.15, 1.0);
                if self.snow[i] > 2.0 {
                    dry *= 0.4;
                }
                let hot = ((self.temp[i] + 5.0) / 25.0).clamp(0.2, 1.2);
                let bf = ((0.12 + 0.45 * fi) * dry * hot).clamp(0.02, 0.75) * dt;
                let v = self.veg[i];
                let dv = (v * bf.min(0.8)).max(0.0);
                let l = self.soil_c_fast[i];
                let dl = (l * (bf * 1.2).min(0.85)).max(0.0);
                let s = self.soil_c_slow[i];
                let ds = (s * (bf * 0.18).min(0.4)).max(0.0);
                let burn_c = dv + dl + ds;
                let char_c = 0.12 * burn_c;
                let co2_c = burn_c - char_c;
                self.veg[i] = (v - dv).max(0.0);
                self.soil_c_fast[i] = (l - dl).max(0.0);
                self.soil_c_slow[i] = (s - ds + char_c).clamp(0.0, SOIL_C_SLOW_CAP);
                release_kg += co2_c as f64 * area;
                if self.veg[i] + self.soil_c_fast[i] < 0.08 {
                    new_fire[i] *= 0.3;
                }
            }
        }
        self.fire = new_fire;
        (release_kg, if land_area > 0.0 { burned_area / land_area } else { 0.0 })
    }

    /// Global summaries for the marine biosphere and land carbon/fire state:
    /// (plankton GtC, fish GtC, soil carbon GtC, fire area fraction of land,
    /// marine export GtC/yr, mean surface ocean nutrient mmol/m^3).
    pub fn biosphere_stats(&self) -> (f32, f32, f32, f32, f32, f32) {
        let nx = self.nx;
        let ny = self.ny;
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let (mut pl, mut fi, mut soil, mut fire_a, mut ocean_a, mut land_a, mut nutr) =
            (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for y in 0..ny {
            let area = areas[y];
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    ocean_a += area;
                    pl += self.plankton.get(i).copied().unwrap_or(0.0) as f64 * area;
                    fi += self.fish.get(i).copied().unwrap_or(0.0) as f64 * area;
                    nutr += self.ocean_nutr.get(i).copied().unwrap_or(0.0) as f64 * area;
                } else {
                    land_a += area;
                    soil += (self.soil_c_fast.get(i).copied().unwrap_or(0.0)
                        + self.soil_c_slow.get(i).copied().unwrap_or(0.0)) as f64
                        * area;
                    if self.fire.get(i).copied().unwrap_or(0.0) > 0.05 {
                        fire_a += area;
                    }
                }
            }
        }
        (
            (pl / 1.0e15) as f32,
            (fi / 1.0e15) as f32,
            (soil / 1.0e12) as f32,
            if land_a > 0.0 { (fire_a / land_a) as f32 } else { 0.0 },
            self.marine_export_gtc_yr,
            if ocean_a > 0.0 { (nutr / ocean_a) as f32 } else { 0.0 },
        )
    }

    /// Global ocean biogeochemistry summaries: (mean surface O2 mg/L, mean
    /// surface pH, depth-weighted deep nutrient mmol/m3 below 200 m).
    pub fn ocean_bgc_stats(&self) -> (f32, f32, f32) {
        let nx = self.nx;
        let ny = self.ny;
        let l = OCEAN_LAYERS;
        let dsin = row_dsin(ny);
        let areas: Vec<f64> = (0..ny).map(|y| row_area_m2(y, nx, ny, &dsin)).collect();
        let (mut o2s, mut phs, mut ns, mut wa) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let have_bgc = self.ocean_bgc_layout_ok();
        for y in 0..ny {
            let area = areas[y];
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] != 1 {
                    continue;
                }
                let o2 = self.ocean_o2.get(i).copied().unwrap_or(0.0) as f64;
                let ph = self.ocean_ph.get(i).copied().unwrap_or(0.0) as f64;
                let deep_n = if have_bgc {
                    let off = i * l;
                    let mut ss = 0.0f64;
                    let mut ws = 0.0f64;
                    for k in 4..l {
                        let w = ocean_dz(k) as f64;
                        ss += w * self.ocean_nutr_col[off + k] as f64;
                        ws += w;
                    }
                    if ws > 0.0 { ss / ws } else { 0.0 }
                } else {
                    self.ocean_nutr_deep as f64
                };
                o2s += o2 * area;
                phs += ph * area;
                ns += deep_n * area;
                wa += area;
            }
        }
        if wa > 0.0 {
            ((o2s / wa) as f32, (phs / wa) as f32, (ns / wa) as f32)
        } else {
            (0.0, 0.0, 0.0)
        }
    }

    /// Advance the world by one 6-hour tick.
    pub fn step(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let coslat = row_coslat(ny);
        let sinlat = row_sinlat(ny);
        let dsin = row_dsin(ny);
        let dt_s = SECONDS_PER_TICK;

        // --- 0. Advance the clock -------------------------------------------------
        self.tick += 1;
        let day_mid = self.tick as f64 * 0.25 - 0.125;
        let doy_mid = day_mid.rem_euclid(365.25);
        let decl = solar_declination_with(doy_mid, self.orb_obliquity_deg);
        let orb_sw = (1.0 + 2.6 * self.orb_eccentricity as f64
            * ((2.0 * PI * (doy_mid - 79.0) / 365.25) - self.orb_precession_rad as f64).cos())
            .clamp(0.90, 1.10);
        let frac_mid = (day_mid - day_mid.floor()).rem_euclid(1.0);
        let hour_angle0 = 2.0 * PI * (frac_mid - 0.5);

        // --- 1. Winds, ocean upwelling and surface currents ----------------------
        self.update_winds(&coslat, &sinlat);
        let upw = self.upwelling_index(&coslat, &sinlat);
        let (curr_u, curr_v) = self.compute_surface_currents(&coslat, &sinlat);

        // --- 2. Surface fluxes + evaporation -------------------------------------
        let pairs: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny);
                let lon = col_lon_rad(x, nx);
                let h = hour_angle0 + lon;
                let cosz = lat.sin() * decl.sin() + lat.cos() * decl.cos() * h.cos();
                let sw = SOLAR_CONST * cosz.max(0.0) * orb_sw;
                let ocean = self.ocean[i] == 1;
                let ice_th = if ocean { 0.0 } else { self.ice_thick.get(i).copied().unwrap_or(0.0) };
                let snow_eff = if ocean {
                    0.0
                } else {
                    (self.snow[i] / 15.0).clamp(0.0, 1.0).max((ice_th / 0.30).clamp(0.0, 1.0))
                };
                let alb = if ocean {
                    0.06 * (1.0 - self.ice[i]) + 0.58 * self.ice[i]
                } else {
                    let agri_a = self.agriculture.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let urb_a = self.urban.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let base = 0.34 - 0.16 * (self.veg[i] / 8.0).clamp(0.0, 1.0)
                        + 0.08 * (self.elev[i] / 3000.0).clamp(0.0, 1.0)
                        + 0.035 * agri_a + 0.020 * urb_a;
                    let salb = self.snow_albedo.get(i).copied().unwrap_or(0.72).clamp(0.35, 0.90);
                    base * (1.0 - snow_eff) + salb * snow_eff
                };
                let cloudf = self.cloud[i].clamp(0.0, 1.0) as f64;
                let va = self.volcanic_aerosol.get(i).copied().unwrap_or(0.0).clamp(0.0, 2.0) as f64;
                let oz = self.ozone_col.get(i).copied().unwrap_or(300.0).clamp(100.0, 450.0) as f64;
                let solar_dim = (1.0 - 0.24 * va).clamp(0.35, 1.0)
                    * (1.0 - 0.35 * self.geo_solar as f64).clamp(0.25, 1.0)
                    * (1.0 - 0.60 * self.impact_winter as f64).clamp(0.20, 1.0)
                    * self.solar_lum_factor as f64;
                let absorbed = (1.0 - alb as f64) * sw * (1.0 - 0.16 * cloudf) * solar_dim;
                let ch4f = 1.0 - 0.008 * ((self.methane_ppb as f64 / 700.0).max(0.1).ln()).clamp(-0.6, 1.5);
                let ozf = (1.0 - 0.018 * (oz / 300.0 - 1.0) - 0.012 * (self.n2o_ppb as f64 / 270.0 - 1.0))
                    .clamp(0.85, 1.10);
                let olr = olr_wm2(self.temp[i], self.co2_ppm) as f64 * (1.0 - 0.10 * cloudf) * ch4f * ozf;
                let ws = wsat_mm(self.temp[i]);
                let storm_w = self.storm_activity.get(i).copied().unwrap_or(0.0) as f64;
                let wspeed = ((self.wind_u[i] * self.wind_u[i] + self.wind_v[i] * self.wind_v[i]) as f64).sqrt() + 7.0 * storm_w;
                let deficit = (ws - self.wv[i]).max(0.0) as f64;
                let e = if ocean {
                    let open = (1.0 - 0.85 * self.ice[i]).max(0.10) as f64;
                    0.28 * deficit * (0.45 + 0.05 * wspeed) * open
                } else {
                    let avail = (self.soil[i] / (0.6 * SOIL_CAP_MM)).clamp(0.0, 1.0) as f64;
                    let vegf = 0.25 + 0.75 * (self.veg[i] / 4.0).clamp(0.0, 1.0) as f64;
                    let snowf = 1.0 - 0.8 * snow_eff as f64;
                    let pot = 0.125 * deficit * (0.4 + 0.05 * wspeed) * avail * vegf * snowf;
                    pot.min(self.soil[i] as f64 / DT_DAYS as f64)
                };
                let e = e.max(0.0) as f32;
                let latent = 28.94 * e as f64;
                // Wind-curl upwelling brings cold deep water to the surface.
                let q_up = if ocean {
                    let deep_src = if self.ocean_layout_ok() {
                        self.ocean_t[i * (OCEAN_LAYERS - 1) + (OCEAN_UPWELL_LEVEL - 1)]
                    } else {
                        OCEAN_DEEP_TEMP_C
                    };
                    UPWELL_COOL_K as f64 * upw[i] as f64 * (self.temp[i] as f64 - deep_src as f64).max(0.0)
                } else {
                    0.0
                };
                let c = if ocean {
                    (CP_OCEAN * (1.0 - self.ice[i]) + CP_ICE * self.ice[i]).max(1.0e6)
                } else {
                    CP_LAND
                } as f64;
                let t1 = (self.temp[i] as f64 + (absorbed - olr - latent - q_up) * dt_s / c).clamp(-95.0, 80.0) as f32;
                (t1, e)
            })
            .collect();
        let t_forced: Vec<f32> = pairs.iter().map(|p| p.0).collect();
        let evap: Vec<f32> = pairs.iter().map(|p| p.1).collect();
        self.evap = evap.clone();
        if self.atm_layout_ok() {
            let al = ATM_LAYERS;
            let dsigma0 = ATM_SIGMA_EDGE[0] - ATM_SIGMA_EDGE[1];
            let elev = &self.elev;
            let evap_ref = &self.evap;
            let atm_q = &mut self.atm_q;
            atm_q.par_chunks_mut(al).enumerate().for_each(|(i, q)| {
                let ps = atm_surface_pressure_hpa(elev[i]);
                let mass = (ps * dsigma0 * 100.0 / G_GRAV as f32).max(10.0);
                let dq = evap_ref[i].max(0.0) * DT_DAYS * 1000.0 / mass;
                q[0] = (q[0] + dq).clamp(0.0, 60.0);
            });
        }

        // --- 3. Implicit horizontal heat transport -------------------------------
        let c_eff: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 1 {
                    (CP_OCEAN * (1.0 - self.ice[i]) + CP_ICE * self.ice[i]).max(1.0e6)
                } else {
                    CP_LAND
                }
            })
            .collect();
        let t_x = diffuse_x(&t_forced, &c_eff, nx, ny, &coslat, dt_s);
        let t_diff = diffuse_y(&t_x, &c_eff, nx, ny, &coslat, dt_s);

        // --- 3b. Current-driven ocean heat advection ------------------------------
        // Semi-Lagrangian transport of ocean temperature with the diagnosed
        // surface currents, using cubic sampling on ocean-masked fields so land
        // temperatures never leak into the sea. Ocean mean temperature is
        // restored after the non-conservative semi-Lagrangian step.
        let ocean_f: Vec<f32> = (0..n).map(|i| if self.ocean[i] == 1 { 1.0 } else { 0.0 }).collect();
        let masked_temp: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| if self.ocean[i] == 1 { t_diff[i] } else { 0.0 })
            .collect();
        let advected_ocean: Vec<f32> = (0..n)
            .into_par_iter()
            .map(|i| {
                if self.ocean[i] == 0 {
                    return t_diff[i];
                }
                let x = i % nx;
                let y = i / nx;
                let lat_deg = (row_lat_rad(y, ny) as f32).to_degrees();
                let lon_deg = (col_lon_rad(x, nx) as f32).to_degrees();
                let lat = lat_deg.to_radians();
                let lon = lon_deg.to_radians();
                let (sl, cl) = lat.sin_cos();
                let (so, co) = lon.sin_cos();
                // curr_u / curr_v are already the local eastward / northward
                // components of the surface current.
                let ve = curr_u[i] as f64;
                let vn = curr_v[i] as f64;
                let _ = (sl, cl, so, co);
                let dlat = (vn * dt_s / R_EARTH_M).to_degrees() as f32;
                let cos_eff = (cl as f64).max(0.15);
                let dlon = (ve * dt_s / (R_EARTH_M * cos_eff)).to_degrees() as f32;
                let lat_s = (lat_deg - dlat).clamp(-89.9, 89.9);
                let lon_s = wrap_lon_deg(lon_deg - dlon);
                let ws = sample_grid_cubic(&ocean_f, nx, ny, lat_s, lon_s).clamp(0.0, 1.0);
                if ws > 0.25 {
                    let val = sample_grid_cubic(&masked_temp, nx, ny, lat_s, lon_s) / ws;
                    val.clamp(-2.0, 48.0)
                } else {
                    t_diff[i]
                }
            })
            .collect();
        // Conserve the area-weighted ocean heat inventory (dlon is constant;
        // cell area is proportional to cos(lat)). A plain unweighted mean would
        // lose heat whenever currents move it between low and high latitudes.
        let (mut sum_before, mut sum_after, mut wsum) = (0.0f64, 0.0f64, 0.0f64);
        for y in 0..ny {
            let wt = coslat[y] as f64;
            for x in 0..nx {
                let i = y * nx + x;
                if self.ocean[i] == 1 {
                    sum_before += wt * t_diff[i] as f64;
                    sum_after += wt * advected_ocean[i] as f64;
                    wsum += wt;
                }
            }
        }
        let o_delta = if wsum > 1e-9 { ((sum_before - sum_after) / wsum) as f32 } else { 0.0 };
        let t_new: Vec<f32> = (0..n)
            .map(|i| {
                if self.ocean[i] == 1 {
                    (advected_ocean[i] + o_delta).clamp(-12.0, 50.0)
                } else {
                    t_diff[i]
                }
            })
            .collect();
        // --- 5. Precipitation, snow/soil/runoff, sea ice, vegetation --------------

        let mut outflow = 0.0f64;
        let mut new_discharge = vec![0.0f32; n];
        let mut land_veg_flux_kg = 0.0f64;
        let mut land_npp_kg = 0.0f64;
        let mut land_soil_overflow_kg = 0.0f64;
        let have_ice = self.ice_thick.len() == n;
        let have_soil_c = self.soil_c_fast.len() == n && self.soil_c_slow.len() == n;
        let have_hydro = self.groundwater.len() == n && self.wetland.len() == n && self.soil_n.len() == n;
        let have_m21 = self.lake_depth.len() == n && self.wetland_depth.len() == n
            && self.soil_frost.len() == n && self.sed_conc.len() == n
            && self.flood_sed.len() == n && self.delta_sed.len() == n;
        let have_p = self.soil_p.len() == n;

        for y in 0..ny {
            let area_row = row_area_m2(y, nx, ny, &dsin);
            for x in 0..nx {
                let i = y * nx + x;
                let ocean = self.ocean[i] == 1;
                let tn = t_new[i];
                let e = evap[i];
                // M12: precipitation is produced by the 3-D atmospheric column
                // (convective + large-scale condensation) and consumed here.
                let p = (self.precip[i].max(0.0) * DT_DAYS).min(400.0);
                self.temp[i] = tn;

                if ocean {
                    self.soil[i] = 0.0;
                    self.snow[i] = 0.0;
                    self.veg[i] = 0.0;
                    self.runoff[i] = 0.0;
                    if have_hydro {
                        self.groundwater[i] = 0.0;
                        self.wetland[i] = 0.0;
                        self.soil_n[i] = 0.0;
                    }
                    if have_m21 {
                        self.lake_depth[i] = 0.0;
                        self.wetland_depth[i] = 0.0;
                        self.soil_frost[i] = 0.0;
                        self.sed_conc[i] = 0.0;
                        self.flood_sed[i] = 0.0;
                    }
                    if have_p {
                        self.soil_p[i] = 0.0;
                    }
                    if i < self.flood_depth.len() { self.flood_depth[i] = 0.0; }
                    let tf = -1.8f32;
                    let old_f = self.ice[i];
                    let mut f = old_f;
                    if tn < tf {
                        f += ((tf - tn) * 0.035 * DT_DAYS).min(0.06);
                    } else {
                        f -= ((tn - tf) * 0.14 * DT_DAYS).min(0.12);
                    }
                    let new_f = f.clamp(0.0, 1.0);
                    // Sea-ice formation rejects brine into the surface mixed layer;
                    // melting freshens it.
                    if self.ocean_layout_ok() {
                        let idx = i * OCEAN_LAYERS;
                        self.ocean_s[idx] = (self.ocean_s[idx] + 4.5 * (new_f - old_f)).clamp(5.0, 55.0);
                    }
                    self.ice[i] = new_f;
                    if i < self.sea_ice_thick.len() {
                        let mut th = self.sea_ice_thick[i];
                        if tn < tf {
                            th += ((tf - tn) * 0.004 * DT_DAYS).min(0.02);
                        } else {
                            th -= ((tn - tf) * 0.006 * DT_DAYS).min(0.05);
                        }
                        if new_f <= 0.01 {
                            th = 0.0;
                        } else if th < 0.05 {
                            th = 0.05;
                        }
                        self.sea_ice_thick[i] = th.clamp(0.0, 6.0);
                    }
                } else {
                    self.ice[i] = 0.0;
                    if i < self.sea_ice_thick.len() {
                        self.sea_ice_thick[i] = 0.0;
                    }
                    let mut frost = 0.0f32;
                    if have_m21 {
                        let tf_target = ((-tn) / 8.0).clamp(0.0, 1.0);
                        let f0 = self.soil_frost[i].clamp(0.0, 1.0);
                        let frate = if tf_target > f0 { 0.10 } else { 0.035 };
                        frost = (f0 + (tf_target - f0) * frate * DT_DAYS).clamp(0.0, 1.0);
                        self.soil_frost[i] = frost;
                    }
                    let snowfall = if tn < -0.5 { p } else { 0.0 };
                    let rain = p - snowfall;
                    let mut sn = self.snow[i] + snowfall;
                    let melt_rate = (2.2 * tn.max(0.0)).min(60.0) * DT_DAYS;
                    let melt = sn.min(melt_rate + 0.15 * rain);
                    sn -= melt;
                    // Land ice melts from the surface in above-freezing conditions.
                    let mut ice_melt_m = 0.0f32;
                    if have_ice && tn > 0.0 && self.ice_thick[i] > 0.0 {
                        let m = (0.0015 * tn * DT_DAYS).min(self.ice_thick[i]);
                        self.ice_thick[i] -= m;
                        ice_melt_m = m;
                    }
                    let liquid = rain + melt + ice_melt_m * 900.0;
                    let mut so = self.soil[i];
                    so = (so - e * DT_DAYS).max(0.0);
                    let infil_cap = (SOIL_CAP_MM - so).max(0.0);
                    let infil_frac = ((0.72 + 0.20 * (self.veg[i] / 6.0).clamp(0.0, 1.0))
                        * (1.0 - 0.55 * frost))
                        .clamp(0.05, 1.0);
                    let infil = (liquid * infil_frac).min(infil_cap);
                    let mut ro = (liquid - infil).max(0.0);
                    let mut so_add = infil;
                    if have_hydro {
                        // 20% of infiltration recharges groundwater; baseflow sustains rivers.
                        let recharge = 0.20 * infil;
                        so_add = infil - recharge;
                        let mut gw = self.groundwater[i];
                        gw = (gw + recharge).min(GROUNDWATER_CAP);
                        let base = (0.003 * gw * DT_DAYS).min(gw);
                        gw -= base;
                        ro += base;
                        self.groundwater[i] = gw;
                        let sat = ((so + so_add) / SOIL_CAP_MM).clamp(0.0, 1.0);
                        let wt = ((gw / 300.0) * 0.6 + ((sat - 0.8) / 0.2).clamp(0.0, 1.0) * 0.5).clamp(0.0, 1.0);
                        self.wetland[i] = (self.wetland[i] * 0.98 + wt * 0.02).clamp(0.0, 1.0);
                    }
                    if have_m21 {
                        let wet_frac = self.wetland[i].clamp(0.0, 1.0);
                        let xm = (x + nx - 1) % nx;
                        let xp = (x + 1) % nx;
                        let yn = y.saturating_sub(1);
                        let ys = (y + 1).min(ny - 1);
                        let avg_e = 0.25 * (self.elev[y * nx + xm] + self.elev[y * nx + xp]
                            + self.elev[yn * nx + x] + self.elev[ys * nx + x]);
                        let sink = (avg_e - self.elev[i]).max(0.0);
                        // Explicit lake/reservoir: capture runoff in wet/low-lying
                        // depressions, evaporate and slowly release overflow.
                        let lake_frac = (0.04 + 0.30 * wet_frac
                            + 0.38 * (sink / 40.0).clamp(0.0, 1.0))
                            .clamp(0.0, 0.55);
                        let lake_cap = (1.5 + 7.0 * wet_frac + (sink * 0.25).clamp(0.0, 12.0))
                            .clamp(1.0, 20.0);
                        let mut ld = self.lake_depth[i].max(0.0);
                        let lake_in = ro * lake_frac;
                        ld += lake_in * 0.001;
                        let lake_evap = (e * DT_DAYS * 0.35).min(ld * 1000.0);
                        ld -= lake_evap * 0.001;
                        let lake_out = ld * 0.0015 * DT_DAYS;
                        ld -= lake_out;
                        let over = (ld - lake_cap).max(0.0);
                        ld -= over;
                        ro = (ro - lake_in + lake_out * 1000.0 + over * 1000.0).max(0.0);
                        self.lake_depth[i] = ld.clamp(0.0, LAKE_CAP_M);
                        // Shallow wetland water depth.
                        let mut wd = self.wetland_depth[i].max(0.0);
                        let wet_in = ro * (0.03 + 0.10 * wet_frac);
                        wd += wet_in * 0.001;
                        let wet_evap = (e * DT_DAYS * 0.20).min(wd * 1000.0);
                        wd -= wet_evap * 0.001;
                        let wet_out = wd * 0.004 * DT_DAYS;
                        wd -= wet_out;
                        let wcap = WETLAND_DEPTH_CAP_M * (0.20 + 0.80 * wet_frac);
                        let wover = (wd - wcap).max(0.0);
                        wd -= wover;
                        ro = (ro - wet_in + (wet_out + wover) * 1000.0).max(0.0);
                        self.wetland_depth[i] = wd.clamp(0.0, WETLAND_DEPTH_CAP_M);
                    }
                    if i < self.flood_depth.len() {
                        let ftarget = ((ro / 30.0).clamp(0.0, 1.0) * 0.65
                            + self.wetland[i].clamp(0.0, 1.0) * 0.18).min(1.8);
                        let fd0 = self.flood_depth[i].clamp(0.0, 2.5);
                        let fd = (fd0 + (ftarget - fd0) * (0.08 * DT_DAYS).min(0.2)).clamp(0.0, 2.5);
                        self.flood_depth[i] = fd;
                        so = (so - fd * 0.15 * DT_DAYS).max(0.0);
                    }
                    so += so_add;
                    self.soil[i] = so.min(SOIL_CAP_MM);
                    // Snow accumulation above 150 mm w.e. compacts into land ice.
                    if have_ice {
                        let excess = (sn - 150.0).max(0.0);
                        if excess > 0.0 {
                            self.ice_thick[i] = (self.ice_thick[i] + excess / 900.0).min(4000.0);
                            sn -= excess;
                        }
                    }
                    self.snow[i] = sn.clamp(0.0, 400.0);
                    self.runoff[i] = ro / DT_DAYS;
                    // Vegetation responds to temperature, soil moisture, snow and CO2.
                    let f_t = ((tn + 10.0) / 28.0).clamp(0.0, 1.0) * ((46.0 - tn) / 18.0).clamp(0.0, 1.0);
                    let f_w = (so / (0.50 * SOIL_CAP_MM)).clamp(0.0, 1.0);
                    let cold = 1.0 - (sn / 30.0).clamp(0.0, 0.8);
                    let co2f = (1.0 + 0.35 * (self.co2_ppm as f64 / 280.0).ln()).clamp(0.7, 1.8) as f32;
                    let (sn_old, f_n) = if have_hydro {
                        let sn = self.soil_n[i].clamp(0.05, 12.0);
                        (sn, (sn / (sn + 0.35)).clamp(0.15, 1.0))
                    } else {
                        (2.0, 1.0)
                    };
                    let (sp_old, f_p) = if have_p {
                        let sp = self.soil_p[i].clamp(0.05, SOIL_P_CAP);
                        (sp, (sp / (sp + 0.08)).clamp(0.25, 1.0))
                    } else {
                        (0.35, 1.0)
                    };
                    let trait_adapt = if self.plant_heat.len() == n && self.plant_cold.len() == n {
                        let opt_h = ((tn + 5.0) / 35.0).clamp(0.0, 1.0);
                        let opt_c = ((12.0 - tn) / 35.0).clamp(0.0, 1.0);
                        let dh = self.plant_heat[i] - opt_h;
                        let dc = self.plant_cold[i] - opt_c;
                        (1.0 - 0.18 * (dh * dh + dc * dc)).clamp(0.75, 1.0)
                    } else {
                        1.0
                    };
                    let agri_land = self.agriculture.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let npp = 0.115 * f_t * f_w * cold * co2f * f_n * f_p * (0.85 + 0.15 * trait_adapt)
                        * (1.0 - 0.35 * agri_land);
                    let old_v = self.veg[i];
                    let growth = (npp * (1.0 - old_v / 8.0) * DT_DAYS).max(0.0);
                    let mort = (0.0025 * old_v * DT_DAYS).min(old_v);
                    let urb_land = self.urban.get(i).copied().unwrap_or(0.0).clamp(0.0, 1.0);
                    let max_veg = 8.0 * (1.0 - 0.82 * agri_land - 0.55 * urb_land);
                    let nv = (old_v + growth - mort).clamp(0.0, max_veg.max(0.05));
                    if have_soil_c {
                        let actual_growth = (nv - old_v + mort).max(0.0);
                        let actual_litter = (old_v + actual_growth - nv).max(0.0);
                        let l = self.soil_c_fast[i] + actual_litter;
                        let over = (l - SOIL_C_FAST_CAP).max(0.0);
                        self.soil_c_fast[i] = l.min(SOIL_C_FAST_CAP);
                        land_soil_overflow_kg += over as f64 * area_row;
                        land_npp_kg += actual_growth as f64 * area_row;
                        if have_hydro {
                            let sn = sn_old + 0.0008 * DT_DAYS + actual_litter * 0.015
                                - actual_growth * 0.015;
                            let leach = sn * (ro / (ro + 80.0)) * 0.002 * DT_DAYS;
                            self.soil_n[i] = (sn - leach).clamp(0.05, 12.0);
                        }
                        if have_p {
                            let weather_p = 0.00028
                                * (1.0 + 0.4 * ((tn - 10.0) / 10.0).clamp(-1.5, 2.0));
                            let sp = sp_old + weather_p * DT_DAYS
                                + actual_litter * 0.015 / 7.2 - actual_growth * 0.015 / 7.2;
                            let leach_p = sp * (ro / (ro + 80.0)) * 0.0015 * DT_DAYS;
                            self.soil_p[i] = (sp - leach_p).clamp(0.05, SOIL_P_CAP);
                        }
                    } else {
                        land_veg_flux_kg += (nv - old_v) as f64 * area_row;
                    }
                    self.veg[i] = nv;
                }
            }
        }

        // Land biosphere carbon exchange with the atmosphere: growth draws CO2
        // down; mortality enters the litter pool and is respired later by the
        // daily soil-carbon step (fallback keeps the old net-flux behaviour).
        if land_veg_flux_kg != 0.0 {
            let dppm = land_veg_flux_kg / 1.0e12 / CO2_PER_PPM_GT as f64;
            self.co2_ppm = ((self.co2_ppm as f64 - dppm) as f32).clamp(50.0, 5000.0);
        }
        if have_soil_c {
            let land_net_kg = land_soil_overflow_kg - land_npp_kg;
            if land_net_kg != 0.0 {
                let dppm = land_net_kg / 1.0e12 / CO2_PER_PPM_GT as f64;
                self.co2_ppm = ((self.co2_ppm as f64 + dppm) as f32).clamp(50.0, 5000.0);
            }
        }

        // --- 6. D8 river routing -------------------------------------------------
        for y in 0..ny {
            let area = row_area_m2(y, nx, ny, &dsin);
            let conv = area / 86400.0 * 1.0e-3; // mm/day over cell -> m^3/s
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 0 {
                    new_discharge[i] = self.runoff[i] * conv as f32;
                }
            }
        }
        let order = std::mem::take(&mut self.flow_order);
        for &cell in &order {
            let i = cell as usize;
            let q = new_discharge[i];
            let d = self.flow_dir[i] as usize;
            if d < 8 {
                let x = (i % nx) as isize + DX[d];
                let y = (i / nx) as isize + DY[d];
                if y >= 0 && y < ny as isize {
                    let j = y as usize * nx + x.rem_euclid(nx as isize) as usize;
                    if self.ocean[j] == 1 {
                        outflow += q as f64;
                    } else {
                        new_discharge[j] += q;
                    }
                }
            }
        }
        self.flow_order = order;
        self.discharge = new_discharge;
        self.last_outflow_m3s = outflow as f32;

        // --- 6a. 3-D atmosphere: advection, 12-hour column hydrology/radiation, daily winds
        if self.atm_layout_ok() {
            if self.tick % ATM_ADV_STRIDE == 0 {
                let dt_dyn = 0.25 * ATM_ADV_STRIDE as f32;
                self.atmosphere_dynamics_step(dt_dyn);
                let dt_adv = SECONDS_PER_TICK * ATM_ADV_STRIDE as f64;
                self.atmosphere_advect(&coslat, dt_adv);
            }
            if self.tick % ATM_COLUMN_STRIDE == 0 {
                let dt_col = 0.25 * ATM_COLUMN_STRIDE as f32;
                self.atmosphere_column_step(dt_col);
            }
            if self.tick % TICKS_PER_DAY == 0 {
                self.aerosol_step(1.0);
                self.update_thermal_winds();
            }
        }

        // --- 6b. Daily 3-D ocean BGC/carbonate/fauna, soil/fire, ice, carbon ------
        if self.tick % OCEAN_CIRV_STRIDE == 0 {
            let dt_c = 0.25 * OCEAN_CIRV_STRIDE as f32;
            self.ocean_circulation_step(dt_c);
        }
        if self.tick % (TICKS_PER_DAY * 2) == 0 {
            self.land_hydrology_step(2.0);
        }
        if self.tick % TICKS_PER_DAY == 0 {
            self.ocean_columns_step_upw(1.0, &upw);
            self.carbonate_step(1.0);
            self.marine_biosphere_step(1.0, &upw);
            self.marine_foodweb_step(1.0);
            let soil_release_kg = self.soil_carbon_step(1.0);
            let (fire_release_kg, burned_frac) = self.fire_step(1.0, &coslat);
            let resp_kg = soil_release_kg + fire_release_kg;
            if resp_kg != 0.0 {
                let dppm = resp_kg / 1.0e12 / CO2_PER_PPM_GT as f64;
                self.co2_ppm = ((self.co2_ppm as f64 + dppm) as f32).clamp(50.0, 5000.0);
            }
            if burned_frac > 0.0025 {
                self.add_event(
                    EventKind::Life,
                    format!("Wildfires · {:.1}% of land burning", burned_frac * 100.0),
                );
            }
            self.ecosystem_step(1.0);
            self.astronomy_step(1.0);
            self.sea_ice_drift_step(1.0);
            self.update_steric_sea_level();
            self.fauna_migration_step(1.0);
            self.fauna_step(1.0);
            self.orbital_step(1.0);
            self.clathrate_step(1.0);
            self.carbon_step(1.0);
        }
        // M29-M38 expanded systems run every 2 simulated days (time-normalised
        // rates) to protect the live 2.00 ticks/s budget (M42/M51).
        if self.tick % (TICKS_PER_DAY * 2) == 0 {
            self.storm_step(2.0);
            self.fishery_step(2.0);
            self.species_step(2.0);
            self.soil_ecology_step(2.0);
            self.atmosphere_chemistry_step(2.0);
            self.catastrophe_step(2.0);
            self.ice_shelf_step(2.0);
        }
        // M27 civilisation dynamics run every 4 simulated days to keep the
        // 720x360 live tick budget at 2.00 ticks/s while preserving annual rates.
        if self.tick % (TICKS_PER_DAY * 4) == 0 {
            self.civilization_step(4.0);
        }
        if self.tick % ICE_STRIDE == 0 {
            self.ice_sheets_step();
        }

        // --- 7. Diagnostics, history and chronicle --------------------------------
        self.compute_metrics();
        if self.tick % HISTORY_STRIDE == 0 {
            let m = &self.last_metrics;
            self.history.push(HistorySample {
                tick: self.tick,
                mean_temp_c: m.mean_temp_c,
                ice_fraction: m.ice_fraction,
                mean_precip_mm_day: m.mean_precip_mm_day,
                total_biomass_gt: m.total_biomass_gt,
                mean_cloud: m.cloud_fraction,
            });
            if self.history.len() > HISTORY_CAP {
                let drop = self.history.len() - HISTORY_CAP;
                self.history.drain(0..drop);
            }
            self.co2_history.push(self.co2_ppm);
            self.sea_level_history.push(self.total_sea_level_m());
            for v in [&mut self.co2_history, &mut self.sea_level_history] {
                if v.len() > HISTORY_CAP {
                    let drop = v.len() - HISTORY_CAP;
                    v.drain(0..drop);
                }
            }
        }
        if self.tick % GEO_STRIDE == 0 {
            self.geology_step();
        }
        if self.tick % TICKS_PER_YEAR_INT == 0 {
            let year = calendar(self.tick).0;
            self.mantle_step(1.0);
            self.tectonics_step(1.0, year % 2 == 0);
        }
        self.periodic_events();
    }

    /// Slow geomorphology: rivers incise their beds with stream power
    /// `K * sqrt(Q) * slope`, a fraction of the eroded sediment is deposited on
    /// the downstream cell, and tectonic uplift raises relief at a rate that
    /// grows with elevation. Flow directions are rebuilt afterwards.
    pub fn geology_step(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let coslat = row_coslat(ny);
        let dlon = 2.0 * PI / nx as f64;
        let dlat = PI / ny as f64;
        let dt_years = (GEO_STRIDE as f32 * 0.25) / 365.25;
        let mut dz = vec![0.0f32; n];
        for y in 0..ny {
            let base = y * nx;
            let cl = (coslat[y] as f64).max(0.15);
            for x in 0..nx {
                let i = base + x;
                if self.ocean[i] == 1 {
                    continue;
                }
                let e = self.elev[i];
                // Base uplift everywhere plus stronger uplift under high relief.
                let uplift = (UPLIFT_BASE + UPLIFT_RELIEF * (e / 3000.0).clamp(0.0, 1.5)) * dt_years;
                let mut erosion = 0.0f32;
                let d = self.flow_dir[i] as usize;
                if d < 8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    let j = jy * nx + jx;
                    let dxm = R_EARTH_M * dlon * cl * DX[d] as f64;
                    let dym = R_EARTH_M * dlat * DY[d] as f64;
                    let dist = (dxm * dxm + dym * dym).sqrt().max(1.0);
                    let drop = (e - self.elev[j]).max(0.0) as f64;
                    let slope = (drop / dist).min(0.20) as f32;
                    let q = self.discharge[i].max(0.0);
                    erosion = (K_EROSION * q.sqrt() * slope * dt_years).min(1.0);
                    // A quarter of the eroded material is redeposited downstream
                    // if that cell is land; the rest is exported to the sea.
                    if self.ocean[j] == 0 {
                        dz[j] += 0.25 * erosion;
                    }
                }
                dz[i] += uplift - erosion;
            }
        }
        let mut changed = false;
        for i in 0..n {
            if self.ocean[i] == 0 {
                let new_e = (self.elev[i] + dz[i]).clamp(1.0, 7000.0);
                if (new_e - self.elev[i]).abs() > 1e-4 {
                    changed = true;
                }
                self.elev[i] = new_e;
            }
        }
        if changed {
            self.rebuild_flow();
        }
    }

    /// Create a fresh plate system: 12 roughly equal spherical caps, each with
    /// its own Euler rotation vector, and seed crust thickness/age/volcanism.
    pub fn init_tectonics(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let k = MAX_PLATES;
        let seed = self.seed;
        // Fibonacci sphere -> evenly spread plate nuclei; random rigid rotation.
        let mut centers: Vec<[f32; 3]> = Vec::with_capacity(k);
        let golden = PI * (3.0 - 5.0f64.sqrt());
        for p in 0..k {
            let z = 1.0 - 2.0 * (p as f64 + 0.5) / k as f64;
            let r = (1.0 - z * z).max(0.0).sqrt();
            let th = golden * p as f64;
            centers.push([(r * th.cos()) as f32, z as f32, (r * th.sin()) as f32]);
        }
        let axis = rand_unit_vec(seed ^ 0x51A7_E001);
        let angle = 2.0 * PI as f32 * rand01(seed ^ 0x51A7_E002);
        for c in centers.iter_mut() {
            *c = norm3(rotate_about(*c, axis, angle));
        }
        let mut plate_center = Vec::with_capacity(3 * k);
        let mut plate_omega = Vec::with_capacity(3 * k);
        for p in 0..k {
            plate_center.extend_from_slice(&centers[p]);
            let pole = rand_unit_vec(seed ^ 0xC0FF_EE00 ^ ((p as u64 + 1).wrapping_mul(0x9E37_79B9)));
            let mag = PLATE_OMEGA_MIN + PLATE_OMEGA_RANGE * rand01(seed ^ 0xF00D_0000 ^ (p as u64).wrapping_mul(0xBF58_476D));
            plate_omega.extend_from_slice(&[pole[0] * mag, pole[1] * mag, pole[2] * mag]);
        }

        // Plate membership = nearest rotating nucleus on the unit sphere.
        let plate: Vec<u8> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let r = cell_unit(x, y, nx, ny);
                let mut best = 0usize;
                let mut best_d = -2.0f32;
                for (p, c) in centers.iter().enumerate() {
                    let d = dot3(r, *c);
                    if d > best_d {
                        best_d = d;
                        best = p;
                    }
                }
                let _ = best_d;
                best as u8
            })
            .collect();

        let mut crust_thick = vec![0.0f32; n];
        let mut crust_age = vec![0.0f32; n];
        let mut volcanism = vec![0.0f32; n];
        for i in 0..n {
            let x = i % nx;
            let y = i / nx;
            let r = cell_unit(x, y, nx, ny);
            let p = plate[i] as usize;
            let c = centers[p];
            let edge = (1.0 - dot3(r, c)).clamp(0.0, 1.0); // 0 at nucleus, larger toward margins
            if self.ocean[i] == 1 {
                crust_thick[i] = 6.2 + 1.2 * hash_cell(seed, i, 0xAA11);
                crust_age[i] = 8.0 + 120.0 * edge + 18.0 * hash_cell(seed, i, 0xAA22);
            } else {
                let e = self.elev[i].max(0.0);
                crust_thick[i] = (27.0 + e / 1000.0 * 4.2 + 5.0 * hash_cell(seed, i, 0xAA33)).clamp(24.0, 62.0);
                crust_age[i] = 0.0;
            }
            volcanism[i] = 0.0;
        }
        self.plate_count = k as u8;
        self.plate_center = plate_center;
        self.plate_omega = plate_omega;
        self.plate = plate;
        self.crust_thick = crust_thick;
        self.crust_age = crust_age;
        self.volcanism = volcanism;
        self.plate_boundary = vec![0u8; n];
        let _ = self.compute_plate_kinematics();
    }

    #[inline]
    fn plate_velocity(&self, p: usize, unit: [f32; 3]) -> [f32; 3] {
        let w = [
            self.plate_omega[3 * p],
            self.plate_omega[3 * p + 1],
            self.plate_omega[3 * p + 2],
        ];
        let v = cross3(w, unit);
        let re = R_EARTH_M as f32;
        [v[0] * re, v[1] * re, v[2] * re] // metres per sim year
    }

    /// Classify every cell as interior / convergent / divergent / transform
    /// from relative plate velocities across neighbouring plate boundaries.
    fn compute_plate_kinematics(&mut self) -> PlateKin {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let vel: Vec<[f32; 3]> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let r = cell_unit(x, y, nx, ny);
                self.plate_velocity(self.plate[i] as usize, r)
            })
            .collect();
        let res: Vec<(u8, f32, f32, u8)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let p = self.plate[i] as usize;
                let r = cell_unit(x, y, nx, ny);
                let vi = vel[i];
                let mut sum_conv = 0.0f32;
                let mut max_shear = 0.0f32;
                let mut diff = 0u32;
                let mut nbr_land = 0.0f32;
                let mut any_land_nbr = false;
                let mut any_ocean_nbr = false;
                let mut any_lower_plate = false;
                for d in 0..8 {
                    let jx = (x as isize + DX[d]).rem_euclid(nx as isize) as usize;
                    let jy = (y as isize + DY[d]).clamp(0, ny as isize - 1) as usize;
                    if jy == y && jx == x {
                        continue;
                    }
                    let j = jy * nx + jx;
                    let q = self.plate[j] as usize;
                    if q == p {
                        continue;
                    }
                    let rj = cell_unit(jx, jy, nx, ny);
                    let dvec = [rj[0] - r[0], rj[1] - r[1], rj[2] - r[2]];
                    let dl = dot3(dvec, dvec).sqrt();
                    if dl < 1e-7 {
                        continue;
                    }
                    let dir = [dvec[0] / dl, dvec[1] / dl, dvec[2] / dl];
                    let vrel = [vi[0] - vel[j][0], vi[1] - vel[j][1], vi[2] - vel[j][2]];
                    let conv = dot3(vrel, dir); // > 0: plates approaching
                    let svec = [vrel[0] - conv * dir[0], vrel[1] - conv * dir[1], vrel[2] - conv * dir[2]];
                    let shear = dot3(svec, svec).sqrt();
                    sum_conv += conv;
                    if shear > max_shear {
                        max_shear = shear;
                    }
                    diff += 1;
                    if self.ocean[j] == 1 {
                        any_ocean_nbr = true;
                    } else {
                        any_land_nbr = true;
                        nbr_land += 1.0;
                    }
                    if q < p {
                        any_lower_plate = true;
                    }
                }
                if diff == 0 {
                    return (0u8, 0.0f32, 0.0f32, 0u8);
                }
                let avg_conv = sum_conv / diff as f32;
                let avg_land = nbr_land / diff as f32;
                let btype = if avg_conv > TECT_CONV_THRESHOLD {
                    1u8
                } else if avg_conv < -TECT_CONV_THRESHOLD {
                    2u8
                } else if max_shear > TECT_SHEAR_THRESHOLD {
                    3u8
                } else {
                    0u8
                };
                // Ocean-ocean convergence: the numerically higher-id plate is the
                // overriding side (arbitrary but stable); it grows a volcanic arc.
                let arc = if btype == 1 && self.ocean[i] == 1 && !any_land_nbr && any_ocean_nbr && any_lower_plate {
                    1u8
                } else {
                    0u8
                };
                (btype, avg_conv, avg_land, arc)
            })
            .collect();
        let btype: Vec<u8> = res.iter().map(|v| v.0).collect();
        let conv: Vec<f32> = res.iter().map(|v| v.1).collect();
        let nbr_land: Vec<f32> = res.iter().map(|v| v.2).collect();
        let arc_side: Vec<u8> = res.iter().map(|v| v.3).collect();
        self.plate_boundary = btype.clone();
        PlateKin { vel, btype, conv, nbr_land, arc_side }
    }

    /// Advance plate tectonics by `dt_years` simulated years.
    ///
    /// Steps: rigidly rotate plate nuclei by their Euler vectors, recompute
    /// nearest-nucleus plate membership, advect continental/oceanic crust with
    /// the local plate velocity, then apply boundary processes:
    ///   * continent–continent / continent–ocean convergence -> orogeny, thickening,
    ///     arc volcanism on the overriding margin and trench deepening on the
    ///     subducting ocean plate;
    ///   * ocean–ocean convergence -> volcanic island arcs on the overriding side;
    ///   * divergence -> mid-ocean ridges (new thin crust, age reset) or continental
    ///     rifting that can open new ocean basins;
    ///   * transform boundaries -> strike-slip only.
    pub fn tectonics_step(&mut self, dt_years: f32, report: bool) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let dt = dt_years.max(1e-6);
        let k = self.plate_count as usize;
        if k == 0 || self.plate_center.len() < 3 * k || self.plate_omega.len() < 3 * k || self.plate.len() != n {
            self.init_tectonics();
        }
        let k = self.plate_count as usize;
        // 1. Rigidly rotate each plate nucleus around its Euler pole.
        for p in 0..k {
            let c = [self.plate_center[3 * p], self.plate_center[3 * p + 1], self.plate_center[3 * p + 2]];
            let w = [self.plate_omega[3 * p], self.plate_omega[3 * p + 1], self.plate_omega[3 * p + 2]];
            let mag = dot3(w, w).sqrt();
            let nc = if mag > 1e-20 {
                rotate_about(c, [w[0] / mag, w[1] / mag, w[2] / mag], mag * dt)
            } else {
                c
            };
            let nc = norm3(nc);
            self.plate_center[3 * p] = nc[0];
            self.plate_center[3 * p + 1] = nc[1];
            self.plate_center[3 * p + 2] = nc[2];
        }
        let centers: Vec<[f32; 3]> = (0..k)
            .map(|p| [self.plate_center[3 * p], self.plate_center[3 * p + 1], self.plate_center[3 * p + 2]])
            .collect();
        // 2. Recompute Voronoi plate membership.
        let plate_new: Vec<u8> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let r = cell_unit(x, y, nx, ny);
                let mut best = 0usize;
                let mut best_d = -2.0f32;
                for (p, c) in centers.iter().enumerate() {
                    let d = dot3(r, *c);
                    if d > best_d {
                        best_d = d;
                        best = p;
                    }
                }
                best as u8
            })
            .collect();
        self.plate = plate_new;
        let old_ocean = self.ocean.clone();
        let kin = self.compute_plate_kinematics();
        // 2b. Plate force balance (slab pull / ridge push / collision drag) and
        // continental-cycle state update for the next year's drift.
        self.update_plate_forces(&kin, dt);

        // 3. Advect elevation and crust thickness with the plate velocity field.
        let elev_old = self.elev.clone();
        let thick_old = self.crust_thick.clone();
        let advected: Vec<(f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let x = i % nx;
                let y = i / nx;
                let lat_deg = (row_lat_rad(y, ny) as f32).to_degrees();
                let lon_deg = (col_lon_rad(x, nx) as f32).to_degrees();
                let lat = lat_deg.to_radians();
                let lon = lon_deg.to_radians();
                let vi = kin.vel[i];
                let (sl, cl) = lat.sin_cos();
                let (so, co) = lon.sin_cos();
                let east = [-so, 0.0, co];
                let north = [-sl * co, cl, -sl * so];
                let ve = dot3(vi, east) as f64;
                let vn = dot3(vi, north) as f64;
                let dlat = (vn * dt as f64 / R_EARTH_M).to_degrees() as f32;
                let cos_eff = (cl as f64).max(0.15);
                let dlon = (ve * dt as f64 / (R_EARTH_M * cos_eff)).to_degrees() as f32;
                // Backtrace in degrees to the source cell of this crustal parcel.
                let lat_s = (lat_deg - dlat).clamp(-89.9, 89.9);
                let lon_s = wrap_lon_deg(lon_deg - dlon);
                (
                    sample_grid_cubic(&elev_old, nx, ny, lat_s, lon_s).clamp(-7500.0, 7500.0),
                    sample_grid_cubic(&thick_old, nx, ny, lat_s, lon_s).clamp(3.5, 82.0),
                )
            })
            .collect();
        for i in 0..n {
            self.elev[i] = advected[i].0;
            self.crust_thick[i] = advected[i].1.max(3.5);
            self.ocean[i] = if self.elev[i] <= self.total_sea_level_m() { 1 } else { 0 };
        }
        let ocean_after_adv = self.ocean.clone();

        // 4. Boundary processes.
        let ocean_ref = &self.ocean;
        let thick_ref = &self.crust_thick;
        let age_ref = &self.crust_age;
        let volc_ref = &self.volcanism;
        let btype = &kin.btype;
        let conv_ref = &kin.conv;
        let nbr_land = &kin.nbr_land;
        let arc_side = &kin.arc_side;
        let hcount = self.hotspot_count as usize;
        let hc = &self.hotspot_center;
        let hs = &self.hotspot_strength;
        let hflux = &self.hotspot_flux;
        let hhead = &self.hotspot_head_km;
        let hcos = (HOTSPOT_RADIUS_DEG.to_radians()).cos();
        let updated: Vec<(f32, f32, f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let mut elev = self.elev[i];
                let mut thick = thick_ref[i];
                let mut age = age_ref[i];
                let mut volc = volc_ref[i] * 0.55; // volcanic activity fades between steps
                let bt = btype[i];
                let conv = conv_ref[i];
                let strength = (conv.abs() / 8000.0).clamp(0.2, 2.6);
                let ocean = ocean_ref[i] == 1;
                if bt == 1 && conv > TECT_CONV_THRESHOLD {
                    if !ocean {
                        // Continental crust overrides; collision builds mountains.
                        let rate = if nbr_land[i] > 0.5 { 6.0 } else { 4.2 } * strength;
                        elev += rate * dt;
                        thick = (thick + 0.0015 * rate * dt).min(78.0);
                        if nbr_land[i] <= 0.5 && rate > 0.5 {
                            volc = volc.max((0.25 + 0.18 * strength).min(0.85));
                        }
                    } else if nbr_land[i] > 0.35 {
                        // Oceanic plate subducting beneath a continent: trench.
                        elev -= 1.3 * strength * dt;
                        thick = (thick - 0.002 * strength * dt).max(4.0);
                    } else if arc_side[i] == 1 {
                        // Overriding oceanic plate grows a volcanic island arc.
                        let rate = 18.0 * strength;
                        elev += rate * dt;
                        thick = (thick + 0.0025 * rate * dt).min(24.0);
                        age = (age - 3.0 * dt).max(0.0);
                        volc = volc.max((0.55 + 0.18 * strength).min(1.0));
                    } else {
                        // Subducting ocean plate: trench + ageing slab.
                        elev -= 1.5 * strength * dt;
                        thick = (thick - 0.002 * strength * dt).max(4.0);
                        age = (age + dt).min(500.0);
                    }
                } else if bt == 2 && conv < -TECT_CONV_THRESHOLD {
                    if ocean {
                        // Mid-ocean ridge: new, thin, hot crust and shallow ridge.
                        let rate = 2.5 * strength;
                        elev = (elev + rate * dt).min(-900.0);
                        thick = 6.2;
                        age = 0.0;
                        volc = volc.max((0.22 * strength).min(0.6));
                    } else {
                        // Continental rifting: thinning and subsidence.
                        let rate = 1.9 * strength;
                        elev -= rate * dt;
                        thick = (thick - 0.02 * strength * dt).max(8.0);
                        if rate > 0.3 {
                            volc = volc.max((0.20 * strength).min(0.5));
                        }
                    }
                } else if ocean {
                    age = (age + dt).min(500.0);
                }
                // Mantle hotspot / plume: fixed in mantle frame, builds
                // volcanic edifices and island/seamount chains as plates drift over.
                if hcount > 0 && hc.len() == 3 * hcount && hs.len() == hcount {
                    let r = cell_unit(i % nx, i / nx, nx, ny);
                    let mut hf = 0.0f32;
                    for h in 0..hcount {
                        let c = [hc[3 * h], hc[3 * h + 1], hc[3 * h + 2]];
                        let dot = dot3(r, c);
                        if dot > hcos {
                            let f = ((dot - hcos) / (1.0 - hcos)).clamp(0.0, 1.0);
                            let f = f * f * (3.0 - 2.0 * f);
                            let fh = if hflux.len() == hcount && hhead.len() == hcount {
                                let hf = hflux.get(h).copied().unwrap_or(1.0).clamp(0.2, 2.0);
                                let hr = (hhead.get(h).copied().unwrap_or(300.0) / 300.0).clamp(0.3, 1.8);
                                hf * (0.45 + 0.55 * hr)
                            } else {
                                1.0
                            };
                            let val = f * hs[h] * fh;
                            if val > hf {
                                hf = val;
                            }
                        }
                    }
                    if hf > 0.001 {
                        let up = HOTSPOT_UPLIFT_M_YR * hf * dt;
                        elev += up;
                        thick = (thick + 0.003 * up).min(78.0);
                        if hf > 0.15 {
                            age = 0.0;
                        }
                        volc = volc.max((0.35 + 0.65 * hf).min(1.0));
                    }
                }
                (elev.clamp(-7000.0, 7000.0), thick.clamp(4.0, 78.0), age, volc.clamp(0.0, 1.0))
            })
            .collect();
        for i in 0..n {
            self.elev[i] = updated[i].0;
            self.crust_thick[i] = updated[i].1;
            self.crust_age[i] = updated[i].2;
            self.volcanism[i] = updated[i].3;
            self.ocean[i] = if self.elev[i] <= self.total_sea_level_m() { 1 } else { 0 };
        }

        // 5. Initialise/clear surface state where land and sea swapped places.
        for i in 0..n {
            if old_ocean[i] != self.ocean[i] {
                if self.ocean[i] == 1 {
                    self.soil[i] = 0.0;
                    self.snow[i] = 0.0;
                    self.veg[i] = 0.0;
                    self.ice[i] = 0.0;
                    self.runoff[i] = 0.0;
                    self.init_ocean_column(i);
                } else {
                    self.soil[i] = SOIL_CAP_MM * 0.30;
                    self.snow[i] = 0.0;
                    self.veg[i] = 0.2;
                    self.ice[i] = 0.0;
                    self.init_ocean_column(i);
                }
            }
        }

        // 6. Chronicle notable events.
        let mut born: Option<usize> = None;
        let mut rift: Option<usize> = None;
        for i in 0..n {
            if ocean_after_adv[i] == 1 && self.ocean[i] == 0 && self.volcanism[i] > 0.2 && born.is_none() {
                born = Some(i);
            }
            if ocean_after_adv[i] == 0 && self.ocean[i] == 1 && kin.btype[i] == 2 && rift.is_none() {
                rift = Some(i);
            }
        }
        if let Some(i) = born {
            let recent = self
                .events
                .iter()
                .rev()
                .any(|e| e.message.starts_with("Volcanic island born") && self.tick.saturating_sub(e.tick) < TICKS_PER_YEAR_INT * 2);
            if !recent {
                let x = i % nx;
                let y = i / nx;
                let lat = row_lat_rad(y, ny) as f32;
                let lon = col_lon_rad(x, nx) as f32;
                let ns = if lat >= 0.0 { "N" } else { "S" };
                let ew = if lon >= 0.0 { "E" } else { "W" };
                self.add_event(
                    EventKind::Geology,
                    format!("Volcanic island born near {:.1}°{ns} {:.1}°{ew} · arc/hotspot volcanism raised new land", lat.abs(), lon.abs()),
                );
            }
        }
        if let Some(i) = rift {
            let x = i % nx;
            let y = i / nx;
            let lat = row_lat_rad(y, ny) as f32;
            let lon = col_lon_rad(x, nx) as f32;
            let ns = if lat >= 0.0 { "N" } else { "S" };
            let ew = if lon >= 0.0 { "E" } else { "W" };
            self.add_event(
                EventKind::Geology,
                format!("Continental rift opened a new sea near {:.1}°{ns} {:.1}°{ew}", lat.abs(), lon.abs()),
            );
        }
        if report {
            let mut conv = 0u32;
            let mut div = 0u32;
            let mut trans = 0u32;
            let mut volc_cells = 0u32;
            let mut age_sum = 0.0f64;
            let mut ocean_cnt = 0u64;
            for i in 0..n {
                match self.plate_boundary[i] {
                    1 => conv += 1,
                    2 => div += 1,
                    3 => trans += 1,
                    _ => {}
                }
                if self.volcanism[i] > 0.2 {
                    volc_cells += 1;
                }
                if self.ocean[i] == 1 {
                    age_sum += self.crust_age[i] as f64;
                    ocean_cnt += 1;
                }
            }
            let year = calendar(self.tick).0;
            let mean_age = if ocean_cnt > 0 { age_sum / ocean_cnt as f64 } else { 0.0 };
            let mut speed_sum = 0.0f32;
            let mut slab_max = 0.0f32;
            let mut ridge_max = 0.0f32;
            for p in 0..k {
                if 3 * p + 2 < self.plate_omega.len() {
                    let w = [self.plate_omega[3 * p], self.plate_omega[3 * p + 1], self.plate_omega[3 * p + 2]];
                    speed_sum += (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt() * 6371.0;
                }
                if p < self.plate_slab.len() {
                    slab_max = slab_max.max(self.plate_slab[p]);
                }
                if p < self.plate_ridge.len() {
                    ridge_max = ridge_max.max(self.plate_ridge[p]);
                }
            }
            let mean_speed = if k > 0 { speed_sum / k as f32 } else { 0.0 };
            let cycle = match self.supercontinent_state {
                0 => "dispersed",
                1 => "assembling",
                2 => "assembled",
                _ => "breaking up",
            };
            self.add_event(
                EventKind::Geology,
                format!(
                    "Plates · Y{:04}: {} plates · mean drift {:.1} km/yr · max slab pull {:.2} / ridge push {:.2} · {} conv / {} div / {} trans cells · {} hotspots · continental index {:.2} ({}) · {} volcanic cells · mean ocean crust age {:.0} yr",
                    year, k, mean_speed, slab_max, ridge_max, conv, div, trans, self.hotspot_count, self.supercontinent_index, cycle, volc_cells, mean_age
                ),
            );
        }

        // 7. Rebuild rivers for the new topography and refresh diagnostics.
        self.rebuild_flow();
        self.compute_metrics();
    }

    fn periodic_events(&mut self) {
        let (_, doy, hour, _) = calendar(self.tick);
        if (hour - 0.0).abs() < 0.01 {
            let d = doy.round() as i64;
            let name = match d {
                79 => Some("Vernal equinox — the northern spring begins."),
                172 => Some("Northern summer solstice — the longest day in the north."),
                265 => Some("Autumnal equinox — the northern autumn begins."),
                355 => Some("Northern winter solstice — the longest night in the north."),
                _ => None,
            };
            if let Some(msg) = name {
                self.add_event(EventKind::Season, msg.to_string());
            }
            if d == 0 || d == 180 {
                let mut sum = 0.0f64;
                let mut cnt = 0u64;
                let mut peak = 0.0f32;
                for i in 0..self.n() {
                    if self.ocean[i] == 0 {
                        let e = self.elev[i];
                        sum += e as f64;
                        cnt += 1;
                        if e > peak {
                            peak = e;
                        }
                    }
                }
                let mean = if cnt > 0 { sum / cnt as f64 } else { 0.0 };
                let tag = if d == 0 { "Year boundary" } else { "Mid-year" };
                self.add_event(
                    EventKind::Geology,
                    format!("Geology · {tag}: uplift and rivers reshape the land · mean land elevation {:.0} m · highest peak {:.0} m", mean, peak),
                );
            }
            if d == 0 {
                let (pl, fi, soil, fire, exp, nutr) = self.biosphere_stats();
                let (o2m, phm, ndeep) = self.ocean_bgc_stats();
                let n = self.n();
                let (mut hsum, mut psum, mut bsum) = (0.0f64, 0.0f64, 0.0f64);
                for i in 0..n {
                    hsum += self.herbivore.get(i).copied().unwrap_or(0.0) as f64;
                    psum += self.predator.get(i).copied().unwrap_or(0.0) as f64;
                    bsum += self.biodiversity.get(i).copied().unwrap_or(0.0) as f64;
                }
                let (om_sum, om_cnt): (f64, f64) = (0..n)
                    .into_par_iter()
                    .filter(|&i| self.ocean[i] == 1)
                    .map(|i| (self.ocean_omega.get(i).copied().unwrap_or(0.0) as f64, 1.0))
                    .reduce(|| (0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
                let omm = if om_cnt > 0.0 { om_sum / om_cnt } else { 0.0 };
                self.add_event(
                    EventKind::Life,
                    format!(
                        "Biosphere · plankton {:.1} GtC · fish {:.1} GtC · soil C {:.0} GtC · export {:.1} GtC/yr · fire {:.2}% · N {:.2} (deep {:.2}) · O₂ {:.1} · pH {:.2} · Ω {:.1} · biodiv {:.0}% · H {:.0} GtC · P {:.1} GtC · CH₄ {:.0} ppb · PF {:.0}% · obl {:.2}°",
                        pl, fi, soil, exp, fire * 100.0, nutr, ndeep, o2m, phm, omm,
                        100.0 * bsum / n.max(1) as f64,
                        hsum / 100.0, psum / 100.0, self.methane_ppb,
                        100.0 * self.permafrost.iter().filter(|&&v| v > 0.1).count() as f64 / n.max(1) as f64,
                        self.orb_obliquity_deg
                    ),
                );
            }
            if d > 0 && d % 30 == 0 {
                let m = &self.last_metrics;
                let msg = format!(
                    "Day {:03} digest · mean {:.1}°C · sea ice {:.1}% · rain {:.2} mm/d · biomass {:.0} Gt C · CO₂ {:.0} ppm · sea level {:+.1} m",
                    d + 1,
                    m.mean_temp_c,
                    m.ice_fraction * 100.0,
                    m.mean_precip_mm_day,
                    m.total_biomass_gt,
                    self.co2_ppm,
                    self.sea_level_m
                );
                self.add_event(EventKind::Climate, msg);
            }
            if d > 0 && d % 90 == 0 {
                let h = self.hyd.clone();
                if h.flood_fraction > 0.06 {
                    self.add_event(
                        EventKind::Climate,
                        format!(
                            "Flood watch · {:.1}% of land flooded/lake-covered · mean lake {:.1} m · mean sediment {:.2} kg/m³",
                            h.flood_fraction * 100.0, h.mean_lake_depth_m, h.mean_sed_conc
                        ),
                    );
                } else if h.drought_fraction > 0.15 {
                    self.add_event(
                        EventKind::Climate,
                        format!(
                            "Drought · {:.0}% of land dry · soil frost {:.0}% · mean lake {:.1} m",
                            h.drought_fraction * 100.0, h.mean_frost * 100.0, h.mean_lake_depth_m
                        ),
                    );
                }
            }
        }
    }

    pub fn compute_metrics(&mut self) {
        let nx = self.nx;
        let ny = self.ny;
        let coslat = row_coslat(ny);
        let dsin = row_dsin(ny);
        let mut wsum = 0.0f64;
        let mut ocean_wsum = 0.0f64;
        let mut land_wsum = 0.0f64;
        let mut t_sum = 0.0f64;
        let mut ice_sum = 0.0f64;
        let mut cloud_sum = 0.0f64;
        let mut precip_sum = 0.0f64;
        let mut evap_sum = 0.0f64;
        let mut soil_sum = 0.0f64;
        let mut veg_sum = 0.0f64;
        let mut biomass = 0.0f64;
        let mut flood_sum = 0.0f64;
        let mut drought_sum = 0.0f64;
        let mut lake_sum = 0.0f64;
        let mut sed_sum = 0.0f64;
        let mut frost_sum = 0.0f64;
        let mut bd_sum = 0.0f64;
        let mut bd_n = 0.0f64;
        let mut ht_sum = 0.0f64;
        let mut ht2_sum = 0.0f64;
        let mut pt_sum = 0.0f64;
        let mut pt2_sum = 0.0f64;
        let mut t_min = f32::INFINITY;
        let mut t_max = f32::NEG_INFINITY;
        for y in 0..ny {
            let w = coslat[y] as f64;
            let area = row_area_m2(y, nx, ny, &dsin);
            let base = y * nx;
            for x in 0..nx {
                let i = base + x;
                let t = self.temp[i];
                t_min = t_min.min(t);
                t_max = t_max.max(t);
                t_sum += w * t as f64;
                cloud_sum += w * self.cloud[i] as f64;
                precip_sum += w * self.precip[i] as f64;
                evap_sum += w * self.evap[i] as f64;
                wsum += w;
                if self.ocean[i] == 1 {
                    ocean_wsum += w;
                    ice_sum += w * self.ice[i] as f64;
                } else {
                    land_wsum += w;
                    let sf = (self.soil[i] / SOIL_CAP_MM) as f64;
                    soil_sum += w * sf;
                    veg_sum += w * self.veg[i] as f64;
                    biomass += self.veg[i] as f64 * area / 1.0e12; // kg C -> Gt C
                    let lake = self.lake_depth.get(i).copied().unwrap_or(0.0) as f64;
                    let wd = self.wetland_depth.get(i).copied().unwrap_or(0.0) as f64;
                    lake_sum += w * lake;
                    sed_sum += w * self.sed_conc.get(i).copied().unwrap_or(0.0) as f64;
                    frost_sum += w * self.soil_frost.get(i).copied().unwrap_or(0.0) as f64;
                    bd_sum += w * self.biodiversity.get(i).copied().unwrap_or(0.0) as f64;
                    bd_n += w;
                    let ht = self.herb_trait.get(i).copied().unwrap_or(0.0) as f64;
                    let pt = self.pred_trait.get(i).copied().unwrap_or(0.0) as f64;
                    ht_sum += w * ht; ht2_sum += w * ht * ht;
                    pt_sum += w * pt; pt2_sum += w * pt * pt;
                    if lake > 1.5 || wd > 0.45 {
                        flood_sum += w;
                    } else if sf < 0.08 && self.runoff.get(i).copied().unwrap_or(0.0) < 0.20 {
                        drought_sum += w;
                    }
                }
            }
        }
        let m = GlobalMetrics {
            mean_temp_c: (t_sum / wsum.max(1e-9)) as f32,
            min_temp_c: t_min,
            max_temp_c: t_max,
            ice_fraction: (ice_sum / ocean_wsum.max(1e-9)) as f32,
            land_fraction: (land_wsum / wsum.max(1e-9)) as f32,
            cloud_fraction: (cloud_sum / wsum.max(1e-9)) as f32,
            mean_precip_mm_day: (precip_sum / wsum.max(1e-9)) as f32,
            mean_evap_mm_day: (evap_sum / wsum.max(1e-9)) as f32,
            mean_soil_fraction: (soil_sum / land_wsum.max(1e-9)) as f32,
            mean_veg: (veg_sum / land_wsum.max(1e-9)) as f32,
            total_biomass_gt: biomass as f32,
            river_outflow_sv: self.outflow_sv(),
            co2_ppm: self.co2_ppm,
        };
        self.last_metrics = m;
        self.hyd = HydroMetrics {
            flood_fraction: (flood_sum / land_wsum.max(1e-9)) as f32,
            drought_fraction: (drought_sum / land_wsum.max(1e-9)) as f32,
            mean_lake_depth_m: (lake_sum / land_wsum.max(1e-9)) as f32,
            mean_sed_conc: (sed_sum / land_wsum.max(1e-9)) as f32,
            mean_frost: (frost_sum / land_wsum.max(1e-9)) as f32,
        };
        if bd_n > 0.0 {
            let mh = ht_sum / bd_n;
            let mp = pt_sum / bd_n;
            let var = ((ht2_sum / bd_n - mh * mh).max(0.0) + (pt2_sum / bd_n - mp * mp).max(0.0)) as f32;
            let mean_bd = (bd_sum / bd_n) as f32;
            self.species_richness = (mean_bd * (1.0 + 5.0 * var.sqrt()) * 100.0).clamp(0.0, 100.0);
        } else {
            self.species_richness = 0.0;
        }
    }

    /// Build the compact 240x120 snapshot consumed by the TUI.
    /// Extract a vertical atmosphere/ocean cross-section at (lat_deg, lon_deg).
    pub fn section(&self, lat_deg: f32, lon_deg: f32) -> SectionData {
        let nx = self.nx;
        let ny = self.ny;
        let x = (((lon_deg + 180.0) / 360.0 * nx as f32).floor() as i32).rem_euclid(nx as i32) as usize;
        let y = (((90.0 - lat_deg) / 180.0 * ny as f32).floor() as i32).clamp(0, ny as i32 - 1) as usize;
        let i = y * nx + x;
        let is_ocean = self.ocean.get(i).copied().unwrap_or(0) == 1;
        let (year, doy, hour, _season) = calendar(self.tick);
        let date_label = format!("Y{:04} D{:03} {:02}:00", year, doy.floor() as u32 + 1, hour);
        let mut atm_sigma = Vec::new();
        let mut atm_t_c = Vec::new();
        let mut atm_q_gkg = Vec::new();
        let mut atm_cloud = Vec::new();
        let mut atm_u_ms = Vec::new();
        let mut atm_v_ms = Vec::new();
        let mut atm_omega_pa_s = Vec::new();
        let mut atm_clw_gkg = Vec::new();
        let mut atm_ciw_gkg = Vec::new();
        if self.atm_layout_ok() && i < nx * ny {
            let al = ATM_LAYERS;
            let p_frac = atm_sigma_mid();
            let off = i * al;
            let have_m20 = self.atm_m20_layout_ok();
            for k in 0..al {
                atm_sigma.push(p_frac[k]);
                atm_t_c.push(self.atm_t[off + k]);
                atm_q_gkg.push(self.atm_q[off + k]);
                atm_cloud.push(self.atm_cloud[off + k]);
                atm_u_ms.push(self.atm_u[off + k]);
                atm_v_ms.push(self.atm_v[off + k]);
                atm_omega_pa_s.push(if have_m20 { self.atm_omega[off + k] } else { 0.0 });
                atm_clw_gkg.push(if have_m20 { self.atm_clw[off + k] } else { 0.0 });
                atm_ciw_gkg.push(if have_m20 { self.atm_ciw[off + k] } else { 0.0 });
            }
        }
        let mut ocean_depth_m = Vec::new();
        let mut ocean_t_c = Vec::new();
        let mut ocean_s_psu = Vec::new();
        let mut ocean_nutr = Vec::new();
        let mut ocean_o2 = Vec::new();
        let mut ocean_dic = Vec::new();
        let mut ocean_alk = Vec::new();
        if is_ocean && self.ocean_layout_ok() && i < nx * ny {
            let l = OCEAN_LAYERS;
            let mut depth = 0.0f32;
            let have_bgc = self.ocean_bgc_layout_ok();
            let have_cols = self.ocean_dic_col.len() == self.n() * l && self.ocean_alk_col.len() == self.n() * l;
            for k in 0..l {
                depth += ocean_dz(k);
                ocean_depth_m.push(depth);
                ocean_t_c.push(if k == 0 { self.temp[i] } else { self.ocean_t[i * (l - 1) + (k - 1)] });
                ocean_s_psu.push(self.ocean_s[i * l + k]);
                ocean_nutr.push(if have_bgc { self.ocean_nutr_col[i * l + k] } else { self.ocean_nutr[i] });
                ocean_o2.push(if have_bgc { self.ocean_o2_col[i * l + k] } else { self.ocean_o2.get(i).copied().unwrap_or(0.0) });
                ocean_dic.push(if have_cols { self.ocean_dic_col[i * l + k] } else { self.ocean_dic.get(i).copied().unwrap_or(0.0) });
                ocean_alk.push(if have_cols { self.ocean_alk_col[i * l + k] } else { self.ocean_alk.get(i).copied().unwrap_or(0.0) });
            }
        }
        SectionData {
            world_name: self.name.clone(),
            tick: self.tick,
            date_label,
            lat_deg,
            lon_deg,
            cell_x: x as u32,
            cell_y: y as u32,
            is_ocean,
            elevation_m: self.elev.get(i).copied().unwrap_or(0.0),
            surface_temp_c: self.temp.get(i).copied().unwrap_or(0.0),
            surface_pressure_hpa: atm_surface_pressure_hpa(self.elev.get(i).copied().unwrap_or(0.0)),
            atm_sigma,
            atm_t_c,
            atm_q_gkg,
            atm_cloud,
            atm_u_ms,
            atm_v_ms,
            atm_omega_pa_s,
            atm_clw_gkg,
            atm_ciw_gkg,
            ocean_depth_m,
            ocean_t_c,
            ocean_s_psu,
            ocean_nutr,
            ocean_o2,
            ocean_dic,
            ocean_alk,
        }
    }

    pub fn build_snapshot(&self, runtime: &RuntimeInfo) -> Snapshot {
        let nx = self.nx;
        let ny = self.ny;
        let sw = 240usize.min(nx);
        let sh = 120usize.min(ny);
        let sn = sw * sh;
        let coslat = row_coslat(ny);
        let sinlat = row_sinlat(ny);
        let (curr_u, curr_v) = self.compute_surface_currents(&coslat, &sinlat);
        let (deep_t, deep_s) = self.deep_ocean_snapshot();
        // Fraction of land area covered by thick (>1 m) land ice.
        let mut land_ice_fraction = 0.0f32;
        {
            let (mut lw, mut iw) = (0.0f64, 0.0f64);
            let have_ice = self.ice_thick.len() == self.nx * self.ny;
            for y in 0..ny {
                let w = coslat[y] as f64;
                let base = y * nx;
                for x in 0..nx {
                    let i = base + x;
                    if self.ocean[i] == 0 {
                        lw += w;
                        if have_ice && self.ice_thick[i] > 1.0 {
                            iw += w;
                        }
                    }
                }
            }
            if lw > 0.0 {
                land_ice_fraction = (iw / lw) as f32;
            }
        }
        let mut layers: Vec<Vec<f32>> = vec![vec![0.0f32; sn]; N_SNAP_LAYERS];
        let have_atm = self.atm_layout_ok();
        let have_m20 = self.atm_m20_layout_ok();
        let atm_l = ATM_LAYERS;
        let ocean_l = OCEAN_LAYERS;
        let dsigma_atm = atm_dsigma();
        // Per-cell upper-air/cloud/column-temperature and M20 microphysics summaries.
        let atm_cells: Vec<[f32; 12]> = if have_atm {
            self.atm_t
                .par_chunks(atm_l)
                .enumerate()
                .map(|(i, tc)| {
                    let off = i * atm_l;
                    let ku = ATM_LEVEL_250;
                    let ut = tc[ku];
                    let au = self.atm_u[off + ku];
                    let av = self.atm_v[off + ku];
                    let spd = (au * au + av * av).sqrt();
                    let mut ct = 0.0f32;
                    let mut cc = 0.0f32;
                    let mut ws = 0.0f32;
                    let mut cwp = 0.0f32;
                    let mut lwp = 0.0f32;
                    let mut iwp = 0.0f32;
                    let ps = atm_surface_pressure_hpa(self.elev[i]);
                    for k in 0..atm_l {
                        let ds = ATM_SIGMA_EDGE[k] - ATM_SIGMA_EDGE[k + 1];
                        ct += tc[k] * ds;
                        cc += self.atm_cloud[off + k] * ds;
                        ws += ds;
                        if have_m20 {
                            let dp = ps * dsigma_atm[k];
                            let l = self.atm_clw[off + k].max(0.0) * dp * 10.194;
                            let ic = self.atm_ciw[off + k].max(0.0) * dp * 10.194;
                            lwp += l;
                            iwp += ic;
                            cwp += l + ic;
                        }
                    }
                    let invw = 1.0 / ws.max(1e-6);
                    let om500 = if have_m20 { self.atm_omega[off + 5] } else { 0.0 };
                    let ps_anom = if have_m20 { self.atm_ps_anom[i] } else { 0.0 };
                    let aer = if have_m20 { self.aerosol[i] } else { 0.0 };
                    [ut, au, av, spd, cc * invw, ct * invw, cwp, lwp, iwp, om500, ps_anom, aer]
                })
                .collect()
        } else {
            Vec::new()
        };
        let have_bgc = self.ocean_bgc_layout_ok();
        let bgc_cells: Vec<[f32; 3]> = if have_bgc {
            (0..nx * ny)
                .into_par_iter()
                .map(|i| {
                    if self.ocean[i] == 0 {
                        return [0.0f32, 0.0, 0.0];
                    }
                    let off = i * ocean_l;
                    let mut ss = 0.0f32;
                    let mut ws = 0.0f32;
                    for k in 4..ocean_l {
                        let w = ocean_dz(k);
                        ss += w * self.ocean_nutr_col[off + k];
                        ws += w;
                    }
                    [
                        self.ocean_o2.get(i).copied().unwrap_or(0.0),
                        self.ocean_ph.get(i).copied().unwrap_or(0.0),
                        if ws > 0.0 { ss / ws } else { 0.0 },
                    ]
                })
                .collect()
        } else {
            Vec::new()
        };
        let (mut bgc_o2_sum, mut bgc_ph_sum, mut bgc_ndeep_sum, mut bgc_ocean_area) =
            (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut omega_sum, mut omega_area, mut herb_g, mut pred_g, mut biodiv_sum, mut biodiv_area) =
            (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let cell_areas: Vec<f64> = self.row_areas();
        let mut atm_wsum = 0.0f64;
        let mut atm_t_sum = 0.0f64;
        let mut atm_up_sum = 0.0f64;
        let mut atm_spd_sum = 0.0f64;
        let mut atm_cl_sum = 0.0f64;
        let mut herb_juv_g = 0.0f64;
        let mut pred_juv_g = 0.0f64;
        let mut fish_top_g = 0.0f64;
        // M28-M39 snapshot summaries
        let mut g_storm = 0.0f64;
        let mut g_shelf = 0.0f64;
        let mut g_berg = 0.0f64;
        let mut g_volcaer = 0.0f64;
        let mut g_ozone = 0.0f64;
        let mut g_land_sp = 0.0f64;
        let mut g_ocean_sp = 0.0f64;
        let mut g_land_a = 0.0f64;
        let mut g_ocean_a = 0.0f64;
        let mut g_microbe = 0.0f64;
        let mut g_land_cnt = 0.0f64;
        let mut g_mantle_flow = 0.0f64;
        let mut g_civ_stab = 0.0f64;
        let mut g_civ_infra = 0.0f64;
        let mut g_urban = 0.0f64;
        let mut g_cells = 0.0f64;
        let mut g_wealth = 0.0f64;
        let mut g_poll = 0.0f64;
        let mut g_unrest = 0.0f64;
        let mut g_sal = 0.0f64;
        let mut g_snowa = 0.0f64;
        let mut g_tox = 0.0f64;
        let mut g_pconv = 0.0f64;
        let mut g_plarge = 0.0f64;
        let mut g_bmelt = 0.0f64;
        let mut g_fext = 0.0f64;
        let mut g_lsage = 0.0f64;
        let mut g_osage = 0.0f64;
        let mut atm_cwp_sum = 0.0f64;
        let mut atm_aer_sum = 0.0f64;
        let mut atm_omega_sum = 0.0f64;
        let mut atm_ps2_sum = 0.0f64;

        for sy in 0..sh {
            let y0 = sy * ny / sh;
            let y1 = (((sy + 1) * ny) / sh).max(y0 + 1).min(ny);
            for sx in 0..sw {
                let x0 = sx * nx / sw;
                let x1 = (((sx + 1) * nx) / sw).max(x0 + 1).min(nx);
                let mut t_s = 0.0f32;
                let mut p_s = 0.0f32;
                let mut c_s = 0.0f32;
                let mut e_s = 0.0f32;
                let mut v_s = 0.0f32;
                let mut so_s = 0.0f32;
                let mut sn_s = 0.0f32;
                let mut q_s = 0.0f32;
                let mut wu_s = 0.0f32;
                let mut wv_s = 0.0f32;
                let mut land_s = 0.0f32;
                let mut ice_s = 0.0f32;
                let mut ocean_s = 0.0f32;
                let mut cnt = 0.0f32;
                let mut age_s = 0.0f32;
                let mut thick_s = 0.0f32;
                let mut volc_s = 0.0f32;
                let mut cur_su = 0.0f32;
                let mut cur_sv = 0.0f32;
                let mut deep_t_s = 0.0f32;
                let mut deep_s_s = 0.0f32;
                let mut ice_sheet_s = 0.0f32;
                let mut atm_up_t_s = 0.0f32;
                let mut atm_up_u_s = 0.0f32;
                let mut atm_up_v_s = 0.0f32;
                let mut atm_up_spd_s = 0.0f32;
                let mut atm_col_c_s = 0.0f32;
                let mut atm_col_t_s = 0.0f32;
                let mut atm_cwp_s = 0.0f32;
                let mut atm_lwp_s = 0.0f32;
                let mut atm_iwp_s = 0.0f32;
                let mut atm_om500_s = 0.0f32;
                let mut atm_ps_s = 0.0f32;
                let mut atm_aer_s = 0.0f32;
                let mut plankton_s = 0.0f32;
                let mut fish_s = 0.0f32;
                let mut nutr_s = 0.0f32;
                let mut soil_c_s = 0.0f32;
                let mut fire_s = 0.0f32;
                let mut o2_s = 0.0f32;
                let mut ph_s = 0.0f32;
                let mut ndeep_s = 0.0f32;
                let mut omega_s = 0.0f32;
                let mut dic_s = 0.0f32;
                let mut alk_s = 0.0f32;
                let mut herb_s = 0.0f32;
                let mut pred_s = 0.0f32;
                let mut biodiv_s = 0.0f32;
                let mut seaice_s = 0.0f32;
                let mut deep_u_s = 0.0f32;
                let mut deep_v_s = 0.0f32;
                let mut deep_spd_s = 0.0f32;
                let mut gw_s = 0.0f32;
                let mut wet_s = 0.0f32;
                let mut soiln_s = 0.0f32;
                let mut pft_dom_s = 0.0f32;
                let mut pft_frac_s = 0.0f32;
                let mut guild_dom_s = 0.0f32;
                let mut calc_s = 0.0f32;
                let mut heat_s = 0.0f32;
                let mut cold_s = 0.0f32;
                let mut pf_s = 0.0f32;
                let mut pfc_s = 0.0f32;
                let mut lake_s = 0.0f32;
                let mut wdepth_s = 0.0f32;
                let mut gwflux_s = 0.0f32;
                let mut sed_s = 0.0f32;
                let mut flood_sed_s = 0.0f32;
                let mut delta_sed_s = 0.0f32;
                let mut frost_s = 0.0f32;
                let mut soilp_s = 0.0f32;
                let mut oceanp_s = 0.0f32;
                let mut oceanfe_s = 0.0f32;
                let mut carbsed_s = 0.0f32;
                let mut dyn_s = 0.0f32;
                let mut mig_s = 0.0f32;
                let mut fishtop_s = 0.0f32;
                let mut htrait_s = 0.0f32;
                let mut ptrait_s = 0.0f32;
                let mut pop_s = 0.0f32;
                let mut dev_s = 0.0f32;
                let mut agri_s = 0.0f32;
                let mut emis_s = 0.0f32;
                let mut trade_s = 0.0f32;
                let mut storm_s = 0.0f32;
                let mut shelf_s = 0.0f32;
                let mut berg_s = 0.0f32;
                let mut volcaer_s = 0.0f32;
                let mut ozone_s = 0.0f32;
                let mut flood_s = 0.0f32;
                let mut clath_s = 0.0f32;
                let mut lsp_s = 0.0f32;
                let mut osp_s = 0.0f32;
                let mut microbe_s = 0.0f32;
                let mut mflow_s = 0.0f32;
                let mut stab_s = 0.0f32;
                let mut infra_s = 0.0f32;
                let mut urban_s = 0.0f32;
                let mut civpol_s = 0.0f32;
                let mut sal_s = 0.0f32;
                let mut pconv_s = 0.0f32;
                let mut plarge_s = 0.0f32;
                let mut snowa_s = 0.0f32;
                let mut tox_s = 0.0f32;
                let mut litho_s = 0.0f32;
                let mut lsage_s = 0.0f32;
                let mut osage_s = 0.0f32;
                let mut bmelt_s = 0.0f32;
                let mut fext_s = 0.0f32;
                let mut bcount = [0u32; 4];
                let mut pvotes = [0u32; MAX_PLATES];
                let have_tect = self.plate.len() == self.nx * self.ny;
                for y in y0..y1 {
                    let base = y * nx;
                    for x in x0..x1 {
                        let i = base + x;
                        cnt += 1.0;
                        t_s += self.temp[i];
                        p_s += self.precip[i];
                        c_s += self.cloud[i];
                        e_s += self.elev[i];
                        v_s += self.veg[i];
                        so_s += self.soil[i] / SOIL_CAP_MM;
                        let is_ocean = self.ocean[i] == 1;
                        if is_ocean {
                            ice_s += self.ice[i];
                            sn_s += self.ice[i];
                            ocean_s += 1.0;
                        } else {
                            land_s += 1.0;
                            sn_s += (self.snow[i] / 15.0).clamp(0.0, 1.0);
                        }
                        q_s += self.discharge[i];
                        wu_s += self.wind_u[i];
                        wv_s += self.wind_v[i];
                        cur_su += curr_u[i];
                        cur_sv += curr_v[i];
                        deep_t_s += deep_t[i];
                        deep_s_s += deep_s[i];
                        ice_sheet_s += self.ice_thick.get(i).copied().unwrap_or(0.0);
                        plankton_s += self.plankton.get(i).copied().unwrap_or(0.0);
                        fish_s += self.fish.get(i).copied().unwrap_or(0.0);
                        nutr_s += self.ocean_nutr.get(i).copied().unwrap_or(0.0);
                        soil_c_s += self.soil_c_fast.get(i).copied().unwrap_or(0.0)
                            + self.soil_c_slow.get(i).copied().unwrap_or(0.0);
                        fire_s += self.fire.get(i).copied().unwrap_or(0.0);
                        if have_bgc {
                            let b = bgc_cells[i];
                            o2_s += b[0];
                            ph_s += b[1];
                            ndeep_s += b[2];
                            if self.ocean[i] == 1 {
                                let ca = cell_areas[y];
                                bgc_o2_sum += b[0] as f64 * ca;
                                bgc_ph_sum += b[1] as f64 * ca;
                                bgc_ndeep_sum += b[2] as f64 * ca;
                                bgc_ocean_area += ca;
                            }
                        }
                        if have_atm {
                            let a = atm_cells[i];
                            atm_up_t_s += a[0];
                            atm_up_u_s += a[1];
                            atm_up_v_s += a[2];
                            atm_up_spd_s += a[3];
                            atm_col_c_s += a[4];
                            atm_col_t_s += a[5];
                            atm_cwp_s += a[6];
                            atm_lwp_s += a[7];
                            atm_iwp_s += a[8];
                            atm_om500_s += a[9];
                            atm_ps_s += a[10];
                            atm_aer_s += a[11];
                        }
                        let om = self.ocean_omega.get(i).copied().unwrap_or(0.0);
                        let dic = self.ocean_dic.get(i).copied().unwrap_or(0.0);
                        let alk = self.ocean_alk.get(i).copied().unwrap_or(0.0);
                        let herb = self.herbivore.get(i).copied().unwrap_or(0.0);
                        let pred = self.predator.get(i).copied().unwrap_or(0.0);
                        let bio = self.biodiversity.get(i).copied().unwrap_or(0.0);
                        omega_s += om;
                        dic_s += dic;
                        alk_s += alk;
                        herb_s += herb;
                        pred_s += pred;
                        biodiv_s += bio;
                        seaice_s += self.sea_ice_thick.get(i).copied().unwrap_or(0.0);
                        let du = self.ocean_deep_u.get(i).copied().unwrap_or(0.0);
                        let dv = self.ocean_deep_v.get(i).copied().unwrap_or(0.0);
                        deep_u_s += du;
                        deep_v_s += dv;
                        deep_spd_s += (du * du + dv * dv).sqrt();
                        gw_s += self.groundwater.get(i).copied().unwrap_or(0.0);
                        wet_s += self.wetland.get(i).copied().unwrap_or(0.0);
                        soiln_s += self.soil_n.get(i).copied().unwrap_or(0.0);
                        let (mut pd, mut pf) = (0usize, 0.0f32);
                        if self.pft.len() == nx * ny * N_PFT && self.ocean[i] == 0 {
                            for p in 0..N_PFT {
                                let v = self.pft[i * N_PFT + p];
                                if v > pf { pf = v; pd = p; }
                            }
                        }
                        let (mut gd, mut gf) = (0usize, 0.0f32);
                        if self.plankton_guild.len() == nx * ny * N_GUILD && self.ocean[i] == 1 {
                            for g in 0..N_GUILD {
                                let v = self.plankton_guild[i * N_GUILD + g];
                                if v > gf { gf = v; gd = g; }
                            }
                        }
                        pft_dom_s += pd as f32;
                        pft_frac_s += pf;
                        guild_dom_s += gd as f32;
                        calc_s += self.plankton_guild.get(i * N_GUILD + 1).copied().unwrap_or(0.0);
                        heat_s += self.plant_heat.get(i).copied().unwrap_or(0.0);
                        cold_s += self.plant_cold.get(i).copied().unwrap_or(0.0);
                        pf_s += self.permafrost.get(i).copied().unwrap_or(0.0);
                        pfc_s += self.permafrost_c.get(i).copied().unwrap_or(0.0);
                        lake_s += self.lake_depth.get(i).copied().unwrap_or(0.0);
                        wdepth_s += self.wetland_depth.get(i).copied().unwrap_or(0.0);
                        let gfx = self.gw_flux_x.get(i).copied().unwrap_or(0.0);
                        let gfy = self.gw_flux_y.get(i).copied().unwrap_or(0.0);
                        gwflux_s += (gfx * gfx + gfy * gfy).sqrt();
                        sed_s += self.sed_conc.get(i).copied().unwrap_or(0.0);
                        flood_sed_s += self.flood_sed.get(i).copied().unwrap_or(0.0);
                        delta_sed_s += self.delta_sed.get(i).copied().unwrap_or(0.0);
                        frost_s += self.soil_frost.get(i).copied().unwrap_or(0.0);
                        soilp_s += self.soil_p.get(i).copied().unwrap_or(0.0);
                        oceanp_s += self.ocean_p.get(i).copied().unwrap_or(0.0);
                        oceanfe_s += self.ocean_fe.get(i).copied().unwrap_or(0.0);
                        carbsed_s += self.ocean_carb_sed.get(i).copied().unwrap_or(0.0);
                        dyn_s += self.dynamic_topo.get(i).copied().unwrap_or(0.0);
                        let hfx = self.herb_flux_x.get(i).copied().unwrap_or(0.0);
                        let hfy = self.herb_flux_y.get(i).copied().unwrap_or(0.0);
                        mig_s += (hfx * hfx + hfy * hfy).sqrt();
                        fishtop_s += self.fish_top.get(i).copied().unwrap_or(0.0);
                        htrait_s += self.herb_trait.get(i).copied().unwrap_or(0.0);
                        ptrait_s += self.pred_trait.get(i).copied().unwrap_or(0.0);
                        pop_s += self.population.get(i).copied().unwrap_or(0.0);
                        dev_s += self.civ_dev.get(i).copied().unwrap_or(0.0);
                        agri_s += self.agriculture.get(i).copied().unwrap_or(0.0);
                        emis_s += self.civ_emissions.get(i).copied().unwrap_or(0.0);
                        trade_s += self.civ_trade.get(i).copied().unwrap_or(0.0);
                        let ca = cell_areas[y] as f64;
                        let storm_v = self.storm_activity.get(i).copied().unwrap_or(0.0);
                        let shelf_v = self.ice_shelf.get(i).copied().unwrap_or(0.0);
                        let berg_v = self.iceberg.get(i).copied().unwrap_or(0.0);
                        let va_v = self.volcanic_aerosol.get(i).copied().unwrap_or(0.0);
                        let oz_v = self.ozone_col.get(i).copied().unwrap_or(0.0);
                        let clath_v = self.ocean_clathrate.get(i).copied().unwrap_or(0.0);
                        let lsp_v = self.land_species.get(i).copied().unwrap_or(0.0);
                        let osp_v = self.ocean_species.get(i).copied().unwrap_or(0.0);
                        let mic_v = self.soil_microbe.get(i).copied().unwrap_or(0.0);
                        let mu = self.mantle_u.get(i).copied().unwrap_or(0.0);
                        let mv = self.mantle_v.get(i).copied().unwrap_or(0.0);
                        let mflow = (mu * mu + mv * mv).sqrt();
                        let stab_v = self.civ_stability.get(i).copied().unwrap_or(0.0);
                        let infra_v = self.civ_infra.get(i).copied().unwrap_or(0.0);
                        let urb_v = self.urban.get(i).copied().unwrap_or(0.0);
                        let wlth_v = self.civ_wealth.get(i).copied().unwrap_or(0.0);
                        let poll_v = self.civ_pollution.get(i).copied().unwrap_or(0.0);
                        let unr_v = self.civ_unrest.get(i).copied().unwrap_or(0.0);
                        let sal_v = self.soil_salinity.get(i).copied().unwrap_or(0.0);
                        let pconv_v = self.precip_conv.get(i).copied().unwrap_or(0.0);
                        let plarge_v = self.precip_large.get(i).copied().unwrap_or(0.0);
                        let snowa_v = self.snow_albedo.get(i).copied().unwrap_or(0.0);
                        let tox_v = self.toxicity.get(i).copied().unwrap_or(0.0);
                        let litho_v = self.litho_strength.get(i).copied().unwrap_or(0.0);
                        let lsage_v = self.land_species_age.get(i).copied().unwrap_or(0.0);
                        let osage_v = self.ocean_species_age.get(i).copied().unwrap_or(0.0);
                        let bmelt_v = self.ice_basal_melt.get(i).copied().unwrap_or(0.0);
                        let fext_v = self.flood_extent.get(i).copied().unwrap_or(0.0);
                        civpol_s += poll_v; sal_s += sal_v; pconv_s += pconv_v; plarge_s += plarge_v;
                        snowa_s += snowa_v; tox_s += tox_v; litho_s += litho_v;
                        lsage_s += lsage_v; osage_s += osage_v; bmelt_s += bmelt_v; fext_s += fext_v;
                        g_cells += 1.0;
                        g_wealth += wlth_v as f64 * ca;
                        g_unrest += unr_v as f64 * ca;
                        g_sal += sal_v as f64 * ca;
                        g_snowa += snowa_v as f64 * ca;
                        g_tox += tox_v as f64 * ca;
                        g_pconv += pconv_v as f64 * ca;
                        g_plarge += plarge_v as f64 * ca;
                        g_bmelt += bmelt_v as f64 * ca;
                        g_fext += fext_v as f64 * ca;
                        g_lsage += lsage_v as f64 * ca;
                        g_osage += osage_v as f64 * ca;
                        storm_s += storm_v;
                        shelf_s += shelf_v;
                        berg_s += berg_v;
                        volcaer_s += va_v;
                        ozone_s += oz_v;
                        flood_s += self.flood_depth.get(i).copied().unwrap_or(0.0);
                        clath_s += clath_v;
                        lsp_s += lsp_v;
                        osp_s += osp_v;
                        microbe_s += mic_v;
                        mflow_s += mflow;
                        stab_s += stab_v;
                        infra_s += infra_v;
                        urban_s += urb_v;
                        g_storm += storm_v as f64 * ca;
                        g_volcaer += va_v as f64 * ca;
                        g_ozone += oz_v as f64 * ca;
                        g_mantle_flow += mflow as f64;
                        {
                            if self.ocean[i] == 0 {
                                g_civ_stab += stab_v as f64 * ca;
                                g_civ_infra += infra_v as f64 * ca;
                                g_urban += urb_v as f64 * ca;
                                g_poll += poll_v as f64 * ca;
                                g_microbe += mic_v as f64 * ca;
                                g_land_a += ca;
                                g_land_sp += lsp_v as f64 * ca;
                                g_land_cnt += 1.0;
                            } else {
                                g_ocean_a += ca;
                                g_ocean_sp += osp_v as f64 * ca;
                                g_shelf += shelf_v as f64 * ca * 900.0 / 1.0e12;
                                g_berg += berg_v as f64 * ca * 900.0 / 1.0e12;
                            }
                        }
                        herb_juv_g += self.herb_juv.get(i).copied().unwrap_or(0.0) as f64 * ca / 1.0e15;
                        pred_juv_g += self.pred_juv.get(i).copied().unwrap_or(0.0) as f64 * ca / 1.0e15;
                        fish_top_g += self.fish_top.get(i).copied().unwrap_or(0.0) as f64 * ca / 1.0e15;
                        if self.ocean[i] == 1 {
                            omega_sum += om as f64 * ca;
                            omega_area += ca;
                        }
                        herb_g += herb as f64 * ca;
                        pred_g += pred as f64 * ca;
                        biodiv_sum += bio as f64 * ca;
                        biodiv_area += ca;
                        if have_tect {
                            bcount[(self.plate_boundary[i] as usize) & 3] += 1;
                            let pid = (self.plate[i] as usize).min(MAX_PLATES - 1);
                            pvotes[pid] += 1;
                            age_s += self.crust_age[i];
                            thick_s += self.crust_thick[i];
                            volc_s += self.volcanism[i];
                        }
                    }
                }
                let inv = 1.0 / cnt;
                let si = sy * sw + sx;
                let t_avg = t_s * inv;
                let p_avg = p_s * inv;
                let c_avg = c_s * inv;
                let e_avg = e_s * inv;
                let v_avg = v_s * inv;
                let so_avg = so_s * inv;
                let sn_avg = sn_s * inv;
                let q_avg = q_s * inv;
                let wu = wu_s * inv;
                let wv = wv_s * inv;
                let land_avg = land_s * inv;
                let ice_avg = ice_s * inv;
                let ocean_avg = ocean_s * inv;
                let spd = (wu * wu + wv * wv).sqrt();
                layers[L_TEMP][si] = t_avg;
                layers[L_PRECIP][si] = p_avg;
                layers[L_CLOUD][si] = c_avg;
                layers[L_ELEV][si] = e_avg / 1000.0;
                layers[L_VEG][si] = v_avg;
                layers[L_SOIL][si] = so_avg;
                layers[L_SNOWICE][si] = sn_avg;
                layers[L_RIVER][si] = q_avg;
                layers[L_WIND][si] = spd;
                layers[L_WIND_U][si] = wu;
                layers[L_WIND_V][si] = wv;
                layers[L_LAND][si] = land_avg;
                layers[L_BIOME][si] = classify_biome(ocean_avg, t_avg, so_avg, v_avg, ice_avg, e_avg) as f32;
                // Tectonics: any boundary cell in the block colours the whole
                // snapshot cell; otherwise use the dominant plate colour.
                let mut bcode = 0usize;
                for c in 1..4 {
                    if bcount[c] > 0 && (bcode == 0 || bcount[c] > bcount[bcode]) {
                        bcode = c;
                    }
                }
                let mut best_pid = 0usize;
                let mut best_votes = 0u32;
                for (pid, &v) in pvotes.iter().enumerate() {
                    if v > best_votes {
                        best_votes = v;
                        best_pid = pid;
                    }
                }
                layers[L_TECT][si] = best_pid as f32 + PLATE_CODE_STRIDE * bcode as f32;
                layers[L_CRUST_AGE][si] = age_s * inv;
                layers[L_CRUST_THICK][si] = thick_s * inv;
                layers[L_VOLCANO][si] = volc_s * inv;
                let cu_avg = cur_su * inv;
                let cv_avg = cur_sv * inv;
                layers[L_CURR][si] = (cu_avg * cu_avg + cv_avg * cv_avg).sqrt();
                layers[L_CURR_U][si] = cu_avg;
                layers[L_CURR_V][si] = cv_avg;
                layers[L_DEEP_T][si] = deep_t_s * inv;
                layers[L_DEEP_S][si] = deep_s_s * inv;
                layers[L_ICE_SHEET][si] = ice_sheet_s * inv;
                layers[L_ATM_T][si] = atm_up_t_s * inv;
                layers[L_ATM_SPEED][si] = atm_up_spd_s * inv;
                layers[L_ATM_U][si] = atm_up_u_s * inv;
                layers[L_ATM_V][si] = atm_up_v_s * inv;
                layers[L_ATM_CLOUD][si] = atm_col_c_s * inv;
                layers[L_PLANKTON][si] = plankton_s * inv;
                layers[L_FISH][si] = fish_s * inv;
                layers[L_NUTRIENT][si] = nutr_s * inv;
                layers[L_SOIL_C][si] = soil_c_s * inv;
                layers[L_FIRE][si] = fire_s * inv;
                layers[L_O2][si] = o2_s * inv;
                layers[L_PH][si] = ph_s * inv;
                layers[L_NUTRIENT_DEEP][si] = ndeep_s * inv;
                layers[L_OMEGA][si] = omega_s * inv;
                layers[L_DIC][si] = dic_s * inv;
                layers[L_ALK][si] = alk_s * inv;
                layers[L_HERBIVORE][si] = herb_s * inv;
                layers[L_PREDATOR][si] = pred_s * inv;
                layers[L_BIODIV][si] = biodiv_s * inv;
                layers[L_SEAICE_THICK][si] = seaice_s * inv;
                layers[L_DEEP_CURR][si] = deep_spd_s * inv;
                layers[L_DEEP_CURR_U][si] = deep_u_s * inv;
                layers[L_DEEP_CURR_V][si] = deep_v_s * inv;
                layers[L_GROUNDWATER][si] = gw_s * inv;
                layers[L_WETLAND][si] = wet_s * inv;
                layers[L_SOIL_N][si] = soiln_s * inv;
                layers[L_PFT_DOM][si] = pft_dom_s * inv;
                layers[L_PFT_FRAC][si] = pft_frac_s * inv;
                layers[L_GUILD_DOM][si] = guild_dom_s * inv;
                layers[L_CALCIFIER][si] = calc_s * inv;
                layers[L_TRAIT_HEAT][si] = heat_s * inv;
                layers[L_TRAIT_COLD][si] = cold_s * inv;
                layers[L_PERMAFROST][si] = pf_s * inv;
                layers[L_PERMAFROST_C][si] = pfc_s * inv;
                layers[L_CWP][si] = atm_cwp_s * inv;
                layers[L_LWP][si] = atm_lwp_s * inv;
                layers[L_IWP][si] = atm_iwp_s * inv;
                layers[L_AEROSOL][si] = atm_aer_s * inv;
                layers[L_OMEGA500][si] = atm_om500_s * inv;
                layers[L_PS_ANOM][si] = atm_ps_s * inv;
                layers[L_LAKE_DEPTH][si] = lake_s * inv;
                layers[L_WETLAND_DEPTH][si] = wdepth_s * inv;
                layers[L_GW_FLUX][si] = gwflux_s * inv;
                layers[L_SEDIMENT][si] = sed_s * inv;
                layers[L_FLOOD_SED][si] = flood_sed_s * inv;
                layers[L_DELTA_SED][si] = delta_sed_s * inv;
                layers[L_SOIL_FROST][si] = frost_s * inv;
                layers[L_SOIL_P][si] = soilp_s * inv;
                layers[L_OCEAN_P][si] = oceanp_s * inv;
                layers[L_OCEAN_FE][si] = oceanfe_s * inv;
                layers[L_CARB_SED][si] = carbsed_s * inv;
                layers[L_DYNAMIC_TOPO][si] = dyn_s * inv;
                layers[L_MIGRATION][si] = mig_s * inv;
                layers[L_FISH_TOP][si] = fishtop_s * inv;
                layers[L_HERB_TRAIT][si] = htrait_s * inv;
                layers[L_PRED_TRAIT][si] = ptrait_s * inv;
                layers[L_POP][si] = pop_s * inv;
                layers[L_CIV_DEV][si] = dev_s * inv;
                layers[L_AGRI][si] = agri_s * inv;
                layers[L_EMISSIONS][si] = emis_s * inv;
                layers[L_CIV_TRADE][si] = trade_s * inv;
                layers[L_STORM][si] = storm_s * inv;
                layers[L_ICE_SHELF][si] = shelf_s * inv;
                layers[L_ICEBERG][si] = berg_s * inv;
                layers[L_VOLC_AEROSOL][si] = volcaer_s * inv;
                layers[L_OZONE][si] = ozone_s * inv;
                layers[L_FLOOD_DEPTH][si] = flood_s * inv;
                layers[L_CLATHRATE][si] = clath_s * inv;
                layers[L_LAND_SPECIES][si] = lsp_s * inv;
                layers[L_OCEAN_SPECIES][si] = osp_s * inv;
                layers[L_SOIL_MICROBE][si] = microbe_s * inv;
                layers[L_MANTLE_FLOW][si] = mflow_s * inv;
                layers[L_CIV_POLLUTION][si] = civpol_s * inv;
                layers[L_SOIL_SALINITY][si] = sal_s * inv;
                layers[L_PRECIP_CONV][si] = pconv_s * inv;
                layers[L_SNOW_ALBEDO][si] = snowa_s * inv;
                layers[L_TOXICITY][si] = tox_s * inv;
                layers[L_LITHO_STRENGTH][si] = litho_s * inv;
                layers[L_LAND_SPECIES_AGE][si] = lsage_s * inv;
                layers[L_OCEAN_SPECIES_AGE][si] = osage_s * inv;
                layers[L_ICE_BASAL_MELT][si] = bmelt_s * inv;
                layers[L_FLOOD_EXTENT][si] = fext_s * inv;
                if have_atm {
                    let wblock = coslat[((y0 + y1) / 2).min(ny - 1)] as f64 * cnt as f64;
                    atm_wsum += wblock;
                    atm_t_sum += wblock * (atm_col_t_s * inv) as f64;
                    atm_up_sum += wblock * (atm_up_t_s * inv) as f64;
                    atm_spd_sum += wblock * (atm_up_spd_s * inv) as f64;
                    atm_cl_sum += wblock * (atm_col_c_s * inv) as f64;
                    if have_m20 {
                        atm_cwp_sum += wblock * (atm_cwp_s * inv) as f64;
                        atm_aer_sum += wblock * (atm_aer_s * inv) as f64;
                        atm_omega_sum += wblock * (atm_om500_s * inv) as f64;
                        atm_ps2_sum += wblock * (atm_ps_s * inv) as f64 * (atm_ps_s * inv) as f64;
                    }
                }
            }
        }

        let (plankton_gt_c, fish_gt_c, soil_carbon_gt_c, fire_area_fraction, marine_export_gtc_yr, ocean_nutrient_mean) =
            self.biosphere_stats();
        let plate_n = self.plate_count as usize;
        let mut plate_speed_km_yr = Vec::with_capacity(plate_n);
        for p in 0..plate_n {
            if 3 * p + 2 < self.plate_omega.len() {
                let w = [self.plate_omega[3 * p], self.plate_omega[3 * p + 1], self.plate_omega[3 * p + 2]];
                plate_speed_km_yr.push((w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt() * 6371.0);
            } else {
                plate_speed_km_yr.push(0.0);
            }
        }
        let plate_slab_pull = if self.plate_slab.len() == plate_n {
            self.plate_slab.clone()
        } else {
            vec![0.0; plate_n]
        };
        let plate_ridge_push = if self.plate_ridge.len() == plate_n {
            self.plate_ridge.clone()
        } else {
            vec![0.0; plate_n]
        };
        let (year, doy, hour, season) = calendar(self.tick);
        let frac_day = (self.tick % TICKS_PER_DAY) as f64 / TICKS_PER_DAY as f64;
        let decl = solar_declination_with(doy, self.orb_obliquity_deg);
        let coslat_s = row_coslat(ny);
        let (mut pfa, mut pfw) = (0.0f64, 0.0f64);
        for y in 0..ny {
            let w = coslat_s[y] as f64;
            for x in 0..nx {
                let i = y * nx + x;
                if self.ocean[i] == 0 {
                    pfw += w;
                    if self.permafrost.get(i).copied().unwrap_or(0.0) > 0.1 { pfa += w; }
                }
            }
        }
        let sub_lon = wrap_lon_deg(180.0 - 360.0 * frac_day as f32);
        let _ = (&coslat, g_land_cnt, g_microbe);
        let target_tps = if runtime.paused { 0.0 } else { (BASE_TICKS_PER_SEC as f32) * self.speed };
        Snapshot {
            world_name: self.name.clone(),
            tick: self.tick,
            sim_days: self.tick as f64 * 0.25,
            year,
            day_of_year: doy,
            hour,
            season: season.to_string(),
            subsolar_lat: decl.to_degrees() as f32,
            subsolar_lon: sub_lon,
            speed: self.speed,
            paused: runtime.paused,
            target_tps,
            actual_tps: runtime.actual_tps,
            viewers: runtime.viewers,
            grid_w: sw as u16,
            grid_h: sh as u16,
            layers,
            global: self.last_metrics.clone(),
            history: self.history.clone(),
            events: self.events.iter().cloned().collect(),
            last_save_age_s: runtime.last_save_age_s,
            last_checkpoint_tick: runtime.last_checkpoint_tick,
            wall_unix: runtime.wall_unix,
            sea_level_m: self.total_sea_level_m(),
            land_ice_fraction,
            co2_history: self.co2_history.clone(),
            sea_level_history: self.sea_level_history.clone(),
            atm_mean_temp_c: if atm_wsum > 1e-9 { (atm_t_sum / atm_wsum) as f32 } else { 0.0 },
            atm_upper_temp_c: if atm_wsum > 1e-9 { (atm_up_sum / atm_wsum) as f32 } else { 0.0 },
            atm_upper_speed_ms: if atm_wsum > 1e-9 { (atm_spd_sum / atm_wsum) as f32 } else { 0.0 },
            atm_cloud_fraction: if atm_wsum > 1e-9 { (atm_cl_sum / atm_wsum) as f32 } else { 0.0 },
            plankton_gt_c,
            fish_gt_c,
            soil_carbon_gt_c,
            fire_area_fraction,
            marine_export_gtc_yr,
            ocean_nutrient_mean,
            plate_speed_km_yr,
            plate_slab_pull,
            plate_ridge_push,
            supercontinent_index: self.supercontinent_index,
            supercontinent_state: self.supercontinent_state,
            hotspot_count: self.hotspot_count,
            ocean_mean_o2_mg_l: if bgc_ocean_area > 0.0 { (bgc_o2_sum / bgc_ocean_area) as f32 } else { 0.0 },
            ocean_mean_ph: if bgc_ocean_area > 0.0 { (bgc_ph_sum / bgc_ocean_area) as f32 } else { 0.0 },
            ocean_deep_nutrient_mean: if bgc_ocean_area > 0.0 { (bgc_ndeep_sum / bgc_ocean_area) as f32 } else { 0.0 },
            steric_sea_level_m: self.steric_sea_level_m,
            ocean_mean_omega: if omega_area > 0.0 { (omega_sum / omega_area) as f32 } else { 0.0 },
            herbivore_gt_c: (herb_g / 1.0e12) as f32,
            predator_gt_c: (pred_g / 1.0e12) as f32,
            mean_biodiversity: if biodiv_area > 0.0 { (biodiv_sum / biodiv_area) as f32 } else { 0.0 },
            orb_obliquity_deg: self.orb_obliquity_deg,
            orb_eccentricity: self.orb_eccentricity,
            orb_precession_rad: self.orb_precession_rad,
            methane_ppb: self.methane_ppb,
            permafrost_fraction: if pfw > 0.0 { (pfa / pfw) as f32 } else { 0.0 },
            glacial_state: self.glacial_state,
            atm_mean_omega_pa_s: if atm_wsum > 0.0 { (atm_omega_sum / atm_wsum) as f32 } else { 0.0 },
            atm_mean_cwp_gm2: if atm_wsum > 0.0 { (atm_cwp_sum / atm_wsum) as f32 } else { 0.0 },
            atm_aerosol_mean: if atm_wsum > 0.0 { (atm_aer_sum / atm_wsum) as f32 } else { 0.0 },
            atm_ps_anom_rms_hpa: if atm_wsum > 0.0 { (atm_ps2_sum / atm_wsum).sqrt() as f32 } else { 0.0 },
            hydro: self.hyd.clone(),
            clathrate_gtc: self.clathrate_gtc,
            clathrate_release_gtc_yr: self.clathrate_release_gtc_yr,
            mantle_temp_c: self.mantle_temp_c,
            metamorphic_degassing_gtc_yr: self.metamorphic_degassing_gtc_yr,
            hotspot_head_max_km: self.hotspot_head_km.iter().copied().fold(0.0f32, f32::max),
            species_richness: self.species_richness,
            fish_top_gt_c: fish_top_g as f32,
            herb_juv_gt_c: herb_juv_g as f32,
            pred_juv_gt_c: pred_juv_g as f32,
            civ_population_millions: self.civ_pop_millions,
            civ_emissions_gtc_yr: self.civ_emissions_gtc_yr,
            civ_methane_gtc_yr: self.civ_methane_gtc_yr,
            civ_development_mean: self.civ_dev_mean,
            civ_agriculture_fraction: self.civ_agri_fraction,
            civ_trade_index: self.civ_trade_index,
            civ_stage: self.civ_stage,
            civ_stability_mean: if g_land_a > 0.0 { (g_civ_stab / g_land_a) as f32 } else { 0.0 },
            civ_infra_mean: if g_land_a > 0.0 { (g_civ_infra / g_land_a) as f32 } else { 0.0 },
            urban_fraction: if g_land_a > 0.0 { (g_urban / g_land_a) as f32 } else { 0.0 },
            civ_energy_tw: self.civ_energy_tw,
            storm_mean: if g_cells > 0.0 { (g_storm / g_cells) as f32 } else { 0.0 },
            ice_shelf_volume_gt: g_shelf as f32,
            iceberg_volume_gt: g_berg as f32,
            volcanic_aerosol_mean: if g_cells > 0.0 { (g_volcaer / g_cells) as f32 } else { 0.0 },
            ozone_mean_du: if g_cells > 0.0 { (g_ozone / g_cells) as f32 } else { 0.0 },
            n2o_ppb: self.n2o_ppb,
            seafloor_weathering_gtc_yr: self.seafloor_weathering_gtc_yr,
            land_species_total: if g_land_a > 0.0 { (g_land_sp / g_land_a) as f32 } else { 0.0 },
            ocean_species_total: if g_ocean_a > 0.0 { (g_ocean_sp / g_ocean_a) as f32 } else { 0.0 },
            fishery_harvest_gtc_yr: self.fishery_harvest_gtc_yr,
            wetland_methane_gtc_yr: self.wetland_methane_gtc_yr,
            mantle_flow_mean: if g_cells > 0.0 { (g_mantle_flow / g_cells) as f32 } else { 0.0 },
            moon_phase: self.moon_phase,
            solar_lum_factor: self.solar_lum_factor,
            magnetic_dipole: self.magnetic_dipole,
            impact_winter: self.impact_winter,
            catastrophe_count: self.catastrophe_count,
            geo_solar: self.geo_solar,
            geo_fertilize: self.geo_fertilize,
            geo_drawdown: self.geo_drawdown,
            scenario: self.scenario.clone(),
            precip_conv_mean: if g_cells > 0.0 { (g_pconv / g_cells) as f32 } else { 0.0 },
            precip_large_mean: if g_cells > 0.0 { (g_plarge / g_cells) as f32 } else { 0.0 },
            mean_snow_albedo: if g_cells > 0.0 { (g_snowa / g_cells) as f32 } else { 0.0 },
            soil_salinity_mean: if g_land_a > 0.0 { (g_sal / g_land_a) as f32 } else { 0.0 },
            civ_wealth_mean: if g_land_a > 0.0 { (g_wealth / g_land_a) as f32 } else { 0.0 },
            civ_pollution_mean: if g_land_a > 0.0 { (g_poll / g_land_a) as f32 } else { 0.0 },
            civ_unrest_mean: if g_land_a > 0.0 { (g_unrest / g_land_a) as f32 } else { 0.0 },
            toxicity_mean: if g_cells > 0.0 { (g_tox / g_cells) as f32 } else { 0.0 },
            mean_lineage_age_myr: if g_cells > 0.0 { ((g_lsage + g_osage) / g_cells) as f32 } else { 0.0 },
            ice_basal_melt_total: (g_bmelt / 1.0e6) as f32,
            flood_extent_mean: if g_cells > 0.0 { (g_fext / g_cells) as f32 } else { 0.0 },
        }
    }

    /// Apply a localized terraforming command. Returns a human-readable message.
    pub fn terraform(&mut self, lat_deg: f32, lon_deg: f32, radius_deg: f32, kind: TerraformKind) -> String {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        let lat0 = (lat_deg as f64).to_radians();
        let lon0 = (lon_deg as f64).to_radians();
        let r = (radius_deg.max(0.5) as f64).to_radians();
        let (sl0, cl0) = lat0.sin_cos();
        let mut changed = 0usize;
        let mut land_changed = false;
        for i in 0..n {
            let x = i % nx;
            let y = i / nx;
            let lat = row_lat_rad(y, ny);
            let lon = col_lon_rad(x, nx);
            let (sl, cl) = lat.sin_cos();
            let cd = (sl0 * sl + cl0 * cl * (lon0 - lon).cos()).clamp(-1.0, 1.0);
            let d = cd.acos();
            if d > r {
                continue;
            }
            let t = 1.0 - d / r;
            let f = (t * t * (3.0 - 2.0 * t)) as f32;
            match kind {
                TerraformKind::RaiseLand => {
                    self.elev[i] += 420.0 * f;
                    if self.elev[i] > self.total_sea_level_m() && self.ocean[i] == 1 {
                        self.ocean[i] = 0;
                        self.soil[i] = SOIL_CAP_MM * 0.45;
                        self.snow[i] = 0.0;
                        self.veg[i] = 0.2;
                        self.ice[i] = 0.0;
                        if self.crust_thick.len() == n {
                            self.crust_thick[i] = 32.0;
                            self.crust_age[i] = 0.0;
                            self.volcanism[i] = 0.0;
                        }
                        self.init_ocean_column(i);
                        land_changed = true;
                    }
                    changed += 1;
                }
                TerraformKind::LowerLand => {
                    self.elev[i] -= 420.0 * f;
                    if self.elev[i] <= self.total_sea_level_m() && self.ocean[i] == 0 {
                        self.ocean[i] = 1;
                        self.soil[i] = 0.0;
                        self.snow[i] = 0.0;
                        self.veg[i] = 0.0;
                        self.ice[i] = 0.0;
                        if self.crust_thick.len() == n {
                            self.crust_thick[i] = 6.5;
                            self.crust_age[i] = 0.0;
                            self.volcanism[i] = 0.0;
                        }
                        self.init_ocean_column(i);
                        land_changed = true;
                    }
                    changed += 1;
                }
                TerraformKind::Warm => {
                    self.temp[i] = (self.temp[i] + 3.0 * f).clamp(-95.0, 80.0);
                    changed += 1;
                }
                TerraformKind::Cool => {
                    self.temp[i] = (self.temp[i] - 3.0 * f).clamp(-95.0, 80.0);
                    changed += 1;
                }
                TerraformKind::Rain => {
                    if self.ocean[i] == 0 {
                        self.soil[i] = (self.soil[i] + 60.0 * f).min(SOIL_CAP_MM);
                    }
                    self.wv[i] += 8.0 * f;
                    changed += 1;
                }
            }
        }
        if land_changed {
            self.rebuild_flow();
        }
        self.compute_metrics();
        let action = match kind {
            TerraformKind::RaiseLand => "Raised land",
            TerraformKind::LowerLand => "Lowered land",
            TerraformKind::Warm => "Warmed",
            TerraformKind::Cool => "Cooled",
            TerraformKind::Rain => "Brought rain",
        };
        let ns = if lat_deg >= 0.0 { "N" } else { "S" };
        let ew = if lon_deg >= 0.0 { "E" } else { "W" };
        let msg = format!(
            "{action} near {:.1}°{ns} {:.1}°{ew} (radius {:.1}°, {} cells)",
            lat_deg.abs(),
            lon_deg.abs(),
            radius_deg,
            changed
        );
        self.add_event(EventKind::User, msg.clone());
        msg
    }
}
