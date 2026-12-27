//! TUI drawing for TERRA: Braille globe, layer legends, inspector, sparklines,
//! chronicle and overlays.

use crate::App;
use planet_core::protocol::*;
use ratatui::buffer::Buffer;
use ratatui::layout::{Alignment, Constraint, Direction, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Borders, Clear, Paragraph, Wrap};
use ratatui::Frame;

pub const R_EARTH_KM: f32 = 6371.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ColorMode {
    TrueColor,
    Ansi256,
}

impl ColorMode {
    pub fn from_env() -> Self {
        let ct = std::env::var("COLORTERM").unwrap_or_default().to_lowercase();
        let term = std::env::var("TERM").unwrap_or_default().to_lowercase();
        let modern = ["kitty", "wezterm", "direct", "alacritty", "ghostty", "foot", "rio", "contour", "iterm", "vscode"];
        if ct.contains("truecolor") || ct.contains("24bit") || modern.iter().any(|m| term.contains(m)) {
            ColorMode::TrueColor
        } else {
            ColorMode::Ansi256
        }
    }
}

#[derive(Clone, Copy)]
pub struct LayerMeta {
    pub name: &'static str,
    pub units: &'static str,
    #[allow(dead_code)]
    pub min: f32,
    #[allow(dead_code)]
    pub max: f32,
    pub legend_lo: &'static str,
    pub legend_hi: &'static str,
}

pub const LAYERS: [LayerMeta; N_DISPLAY_LAYERS] = [
    LayerMeta { name: "Temperature", units: "°C", min: -45.0, max: 42.0, legend_lo: "−45°C", legend_hi: "+42°C" },
    LayerMeta { name: "Precipitation", units: "mm/day", min: 0.0, max: 12.0, legend_lo: "0", legend_hi: "12 mm/day" },
    LayerMeta { name: "Clouds", units: "fraction", min: 0.0, max: 1.0, legend_lo: "clear", legend_hi: "overcast" },
    LayerMeta { name: "Elevation", units: "km", min: -5.0, max: 4.0, legend_lo: "−5 km", legend_hi: "+4 km" },
    LayerMeta { name: "Biomes", units: "class", min: 0.0, max: 10.0, legend_lo: "biome palette", legend_hi: "11 classes" },
    LayerMeta { name: "Vegetation", units: "kg C/m²", min: 0.0, max: 8.0, legend_lo: "barren", legend_hi: "8 kg C/m²" },
    LayerMeta { name: "Soil moisture", units: "fraction", min: 0.0, max: 1.0, legend_lo: "dry", legend_hi: "saturated" },
    LayerMeta { name: "Snow & ice", units: "fraction", min: 0.0, max: 1.0, legend_lo: "none", legend_hi: "full cover" },
    LayerMeta { name: "Rivers", units: "m³/s", min: 0.0, max: 5.0, legend_lo: "1 m³/s", legend_hi: "10⁵ m³/s" },
    LayerMeta { name: "Wind", units: "m/s", min: 0.0, max: 25.0, legend_lo: "calm", legend_hi: "25 m/s" },
    LayerMeta { name: "Tectonics", units: "plates", min: 0.0, max: 11.0, legend_lo: "12 plates", legend_hi: "red conv · cyan div · yellow trans" },
    LayerMeta { name: "Ocean currents", units: "m/s", min: 0.0, max: 0.15, legend_lo: "calm", legend_hi: "0.15 m/s" },
    LayerMeta { name: "Deep ocean", units: "°C", min: 0.0, max: 10.0, legend_lo: "cold abyss", legend_hi: "warm deep" },
    LayerMeta { name: "Ice sheets", units: "m", min: 0.0, max: 3000.0, legend_lo: "bare", legend_hi: "3 km" },
    LayerMeta { name: "Upper air", units: "m/s", min: 0.0, max: 55.0, legend_lo: "calm", legend_hi: "55 m/s jet" },
    LayerMeta { name: "Marine life", units: "g C/m²", min: 0.0, max: 20.0, legend_lo: "oligotrophic", legend_hi: "20 g C/m² bloom" },
    LayerMeta { name: "Soil & fire", units: "kg C/m²", min: 0.0, max: 10.0, legend_lo: "bare / dry", legend_hi: "10 kg C/m² humus · orange = fire" },
    LayerMeta { name: "Volcanism", units: "activity", min: 0.0, max: 1.0, legend_lo: "quiet", legend_hi: "arcs · rifts · mantle plumes" },
    LayerMeta { name: "Ocean BGC", units: "mg O₂/L", min: 0.0, max: 14.0, legend_lo: "anoxic", legend_hi: "14 mg/L O₂-rich" },
    LayerMeta { name: "Ecosystems", units: "index", min: 0.0, max: 1.0, legend_lo: "barren", legend_hi: "rich biosphere" },
    LayerMeta { name: "Deep currents", units: "m/s", min: 0.0, max: 0.25, legend_lo: "calm", legend_hi: "0.25 m/s deep flow" },
    LayerMeta { name: "Cloud water", units: "g/m²", min: 0.0, max: 400.0, legend_lo: "clear / dry", legend_hi: "400 g/m² cloud path" },
    LayerMeta { name: "Hydrology", units: "m", min: 0.0, max: 20.0, legend_lo: "dry land", legend_hi: "20 m lake depth" },
    LayerMeta { name: "Civilisation", units: "k pop/cell", min: 0.0, max: 100.0, legend_lo: "unsettled", legend_hi: "100k people / cell" },
];

const PLATE_COLORS: [[u8; 3]; 12] = [
    [88, 166, 255], [255, 145, 120], [120, 220, 150], [240, 200, 90],
    [190, 140, 255], [90, 220, 220], [250, 130, 200], [170, 220, 90],
    [255, 175, 90], [120, 160, 240], [220, 160, 255], [110, 210, 190],
];
fn tect_boundary_color(bcode: i32) -> [u8; 3] {
    match bcode {
        1 => [255, 72, 72],
        2 => [40, 230, 255],
        3 => [255, 225, 70],
        _ => [120, 130, 150],
    }
}
fn tect_decode(v: f32) -> (usize, i32) {
    let iv = v.round() as i32;
    let b = iv.div_euclid(32);
    let p = (iv - b * 32).clamp(0, 11) as usize;
    (p, b)
}

pub const BIOME_NAMES: [&str; 11] = [
    "Ocean", "Sea ice", "Ice sheet", "Tundra", "Boreal forest", "Temperate forest",
    "Grassland", "Desert", "Savanna", "Tropical forest", "Alpine",
];
const BIOME_COLORS: [[u8; 3]; 11] = [
    [21, 48, 104], [186, 230, 253], [224, 242, 254], [139, 154, 107], [22, 101, 52],
    [34, 197, 94], [163, 177, 138], [224, 176, 96], [168, 148, 88], [6, 95, 70], [156, 163, 175],
];

// Theme (RGB)
const PANEL: [u8; 3] = [9, 14, 28];
const PANEL2: [u8; 3] = [13, 20, 39];
const TOPBG: [u8; 3] = [12, 20, 40];
const SPACE: [u8; 3] = [4, 6, 14];
const INK: [u8; 3] = [232, 239, 255];
const MUTED: [u8; 3] = [143, 161, 199];
const DIM: [u8; 3] = [92, 110, 150];
const ACCENT: [u8; 3] = [255, 180, 84];
const CYAN: [u8; 3] = [77, 208, 225];
const GREEN: [u8; 3] = [126, 231, 135];
const PINK: [u8; 3] = [255, 123, 156];
const BORDER: [u8; 3] = [40, 57, 94];
const BORDER_HI: [u8; 3] = [77, 208, 225];

#[inline]
fn q256(r: u8, g: u8, b: u8) -> u8 {
    let levels = [0i32, 95, 135, 175, 215, 255];
    let mut best = 16u8;
    // NOTE: compare as i32. Using u32::MAX cast to i32 (-1) here previously made
    // every colour collapse to Indexed(16) (black), which broke the 256-colour
    // fallback on terminals without COLORTERM (e.g. TERM=alacritty over SSH).
    let mut best_d = i32::MAX;
    for (ri, &rv) in levels.iter().enumerate() {
        for (gi, &gv) in levels.iter().enumerate() {
            for (bi, &bv) in levels.iter().enumerate() {
                let d = (rv - r as i32).pow(2) + (gv - g as i32).pow(2) + (bv - b as i32).pow(2);
                if d < best_d {
                    best_d = d;
                    best = 16 + (ri * 36 + gi * 6 + bi) as u8;
                }
            }
        }
    }
    let avg = (r as i32 + g as i32 + b as i32) / 3;
    let gi = ((avg - 8).clamp(0, 230) / 10) as u8;
    let gv = 8 + gi as i32 * 10;
    let d = (gv - r as i32).pow(2) + (gv - g as i32).pow(2) + (gv - b as i32).pow(2);
    if d < best_d {
        232 + gi
    } else {
        best
    }
}

#[inline]
fn col(mode: ColorMode, rgb: [u8; 3]) -> Color {
    match mode {
        ColorMode::TrueColor => Color::Rgb(rgb[0], rgb[1], rgb[2]),
        ColorMode::Ansi256 => Color::Indexed(q256(rgb[0], rgb[1], rgb[2])),
    }
}

#[inline]
fn fg(color: Color) -> Style {
    Style::default().fg(color)
}

fn lerp3(a: [u8; 3], b: [u8; 3], t: f32) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0);
    [
        (a[0] as f32 + (b[0] as f32 - a[0] as f32) * t).round() as u8,
        (a[1] as f32 + (b[1] as f32 - a[1] as f32) * t).round() as u8,
        (a[2] as f32 + (b[2] as f32 - a[2] as f32) * t).round() as u8,
    ]
}

fn gradient(stops: &[(f32, [u8; 3])], v: f32) -> [u8; 3] {
    if v <= stops[0].0 {
        return stops[0].1;
    }
    let last = stops[stops.len() - 1];
    if v >= last.0 {
        return last.1;
    }
    for w in stops.windows(2) {
        let (t0, c0) = w[0];
        let (t1, c1) = w[1];
        if v >= t0 && v <= t1 {
            return lerp3(c0, c1, (v - t0) / (t1 - t0));
        }
    }
    last.1
}

fn temp_color(v: f32) -> [u8; 3] {
    gradient(
        &[
            (-45.0, [30, 41, 120]),
            (-30.0, [37, 99, 235]),
            (-15.0, [34, 211, 238]),
            (0.0, [52, 211, 153]),
            (10.0, [163, 230, 53]),
            (20.0, [253, 224, 71]),
            (30.0, [251, 146, 60]),
            (40.0, [220, 38, 38]),
        ],
        v,
    )
}
fn precip_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [10, 18, 38]), (0.3, [22, 43, 92]), (1.0, [30, 64, 175]), (3.0, [37, 99, 235]), (6.0, [56, 189, 248]), (10.0, [165, 243, 252]), (14.0, [240, 249, 255])], v)
}
fn cloud_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [12, 20, 40]), (0.35, [51, 65, 95]), (0.7, [148, 163, 184]), (1.0, [248, 250, 252])], v)
}
fn cwp_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [8, 14, 30]), (40.0, [22, 48, 96]), (120.0, [36, 120, 190]), (240.0, [120, 210, 245]), (380.0, [238, 250, 255]), (700.0, [255, 255, 255])], v)
}
fn civ_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [10, 16, 30]), (0.04, [42, 38, 44]), (0.4, [150, 90, 46]), (4.0, [235, 160, 55]), (25.0, [255, 225, 120]), (90.0, [255, 252, 235])], v)
}
fn lake_color(v: f32, land: f32) -> [u8; 3] {
    if land < 0.5 {
        [8, 18, 38]
    } else if v < 0.05 {
        [24, 34, 26]
    } else {
        gradient(&[(0.0, [24, 34, 26]), (0.2, [20, 58, 72]), (1.0, [24, 92, 145]), (5.0, [40, 156, 214]), (20.0, [150, 233, 255])], v)
    }
}
fn elev_color(v: f32) -> [u8; 3] {
    if v < 0.0 {
        gradient(&[(-5.0, [8, 20, 48]), (-3.0, [16, 42, 96]), (-1.5, [23, 78, 166]), (-0.3, [14, 116, 190]), (0.0, [56, 152, 210])], v)
    } else {
        gradient(&[(0.0, [22, 101, 52]), (0.4, [34, 150, 74]), (1.0, [132, 160, 70]), (2.0, [190, 140, 76]), (3.0, [150, 100, 70]), (4.0, [235, 240, 248])], v)
    }
}
fn veg_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [101, 87, 52]), (1.0, [122, 128, 58]), (3.0, [79, 153, 70]), (6.0, [30, 130, 76]), (8.0, [10, 78, 50])], v)
}
fn soil_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [120, 83, 48]), (0.35, [178, 138, 88]), (0.65, [80, 160, 130]), (0.85, [30, 160, 200]), (1.0, [30, 90, 210])], v)
}
fn snowice_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [12, 24, 48]), (0.25, [23, 78, 126]), (0.55, [103, 232, 249]), (0.85, [224, 242, 254]), (1.0, [255, 255, 255])], v)
}
fn river_color(q: f32, land: f32) -> [u8; 3] {
    if land < 0.5 {
        return [8, 18, 40];
    }
    let lv = (q + 1.0).log10();
    gradient(&[(0.0, [13, 21, 40]), (0.8, [18, 52, 96]), (2.0, [14, 116, 190]), (3.5, [56, 189, 248]), (5.0, [224, 247, 255])], lv)
}
fn wind_color(v: f32) -> [u8; 3] {
    gradient(&[(0.0, [10, 18, 38]), (3.0, [25, 55, 100]), (7.0, [30, 140, 150]), (12.0, [80, 200, 120]), (18.0, [250, 204, 21]), (25.0, [255, 120, 160]), (32.0, [255, 240, 250])], v)
}
fn current_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [8, 20, 46]), (0.004, [18, 44, 105]), (0.012, [26, 95, 170]), (0.022, [35, 170, 190]), (0.035, [70, 215, 150]), (0.050, [190, 235, 95]), (0.070, [255, 220, 80]), (0.095, [255, 140, 110]), (0.125, [255, 115, 180]), (0.155, [255, 240, 250])],
        v,
    )
}
fn deep_color(v: f32) -> [u8; 3] {
    gradient(
        &[(-1.0, [8, 16, 50]), (0.5, [18, 55, 140]), (2.0, [24, 110, 180]), (4.0, [30, 175, 190]), (6.0, [70, 215, 150]), (8.0, [190, 235, 100]), (10.0, [255, 220, 85]), (13.0, [255, 160, 120])],
        v,
    )
}
fn ice_sheet_color(v: f32) -> [u8; 3] {
    // Log-scaled thickness (metres): bare land -> thin ice -> kilometre-thick sheets.
    let lv = (1.0 + v.max(0.0)).log10();
    gradient(
        &[(0.0, [28, 36, 54]), (0.08, [55, 95, 135]), (0.30, [90, 170, 215]), (1.00, [160, 225, 245]), (2.00, [225, 245, 252]), (3.60, [255, 255, 255])],
        lv,
    )
}
fn jet_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [14, 24, 48]), (6.0, [30, 80, 150]), (14.0, [40, 175, 200]), (24.0, [140, 230, 140]), (34.0, [250, 220, 90]), (44.0, [255, 140, 90]), (55.0, [255, 255, 255])],
        v,
    )
}
fn plankton_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [8, 26, 62]), (0.8, [14, 64, 120]), (2.5, [20, 140, 150]), (6.0, [70, 210, 130]), (12.0, [225, 230, 90]), (20.0, [255, 120, 120])],
        v,
    )
}
fn soil_carbon_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [42, 44, 48]), (0.8, [92, 78, 58]), (2.5, [132, 102, 66]), (5.0, [96, 128, 72]), (8.0, [50, 105, 85]), (10.0, [34, 80, 72])],
        v,
    )
}
fn volcano_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [14, 16, 28]), (0.06, [48, 30, 52]), (0.22, [130, 42, 34]), (0.5, [240, 100, 32]), (0.75, [255, 200, 70]), (1.0, [255, 255, 232])],
        v,
    )
}
fn oxygen_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [90, 24, 96]), (2.0, [52, 44, 130]), (4.5, [24, 92, 140]), (7.0, [28, 165, 130]), (9.5, [130, 210, 105]), (12.0, [235, 235, 140]), (14.0, [255, 255, 255])],
        v,
    )
}
fn bio_color(v: f32) -> [u8; 3] {
    gradient(
        &[(0.0, [38, 36, 34]), (0.15, [92, 78, 55]), (0.35, [80, 128, 70]), (0.55, [42, 170, 92]), (0.75, [225, 205, 80]), (0.9, [248, 125, 180]), (1.0, [255, 245, 255])],
        v,
    )
}

/// Map a display-layer slot (0..14, the order shown in the UI) to the
/// snapshot layer index.
#[inline]
pub fn snapshot_layer(slot: usize) -> usize {
    match slot % N_DISPLAY_LAYERS {
        10 => L_TECT,
        11 => L_CURR,
        12 => L_DEEP_T,
        13 => L_ICE_SHEET,
        14 => L_ATM_SPEED,
        15 => L_PLANKTON,
        16 => L_SOIL_C,
        17 => L_VOLCANO,
        18 => L_O2,
        19 => L_BIODIV,
        20 => L_DEEP_CURR,
        21 => L_CWP,
        22 => L_LAKE_DEPTH,
        23 => L_POP,
        x => x,
    }
}

pub fn layer_value_color(layer: usize, v: f32, land: f32) -> [u8; 3] {
    match layer {
        L_TEMP => temp_color(v),
        L_PRECIP => precip_color(v),
        L_CLOUD => cloud_color(v),
        L_ELEV => elev_color(v),
        L_BIOME => {
            let bi = (v.round() as i32).clamp(0, 10) as usize;
            BIOME_COLORS[bi]
        }
        L_VEG => {
            if land < 0.5 { [9, 24, 52] } else { veg_color(v) }
        }
        L_SOIL => {
            if land < 0.5 { [9, 24, 52] } else { soil_color(v) }
        }
        L_SNOWICE => snowice_color(v),
        L_RIVER => river_color(v, land),
        L_WIND => wind_color(v),
        L_TECT => {
            let (p, b) = tect_decode(v);
            if b == 0 { PLATE_COLORS[p] } else { tect_boundary_color(b) }
        }
        L_CURR => {
            if land > 0.5 { [12, 19, 32] } else { current_color(v) }
        }
        L_DEEP_T => {
            if land > 0.5 { [14, 18, 28] } else { deep_color(v) }
        }
        L_ICE_SHEET => {
            if land < 0.5 { [8, 20, 42] } else { ice_sheet_color(v) }
        }
        L_ATM_SPEED => jet_color(v),
        L_PLANKTON => {
            if land > 0.5 { [16, 20, 24] } else { plankton_color(v) }
        }
        L_SOIL_C => {
            if land < 0.5 { [8, 20, 42] } else { soil_carbon_color(v) }
        }
        L_VOLCANO => volcano_color(v),
        L_O2 => {
            if land > 0.5 { [22, 24, 22] } else { oxygen_color(v) }
        }
        L_BIODIV => bio_color(v),
        L_DEEP_CURR => {
            if land > 0.5 { [12, 19, 32] } else { current_color(v) }
        }
        L_CWP => cwp_color(v),
        L_LAKE_DEPTH => lake_color(v, land),
        L_POP => if land < 0.5 { [8, 18, 38] } else { civ_color(v) },
        _ => [255, 0, 255],
    }
}

pub fn layer_gradient_rgb(layer: usize, t: f32) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0);
    match layer {
        L_TEMP => temp_color(-45.0 + t * 87.0),
        L_PRECIP => precip_color(t * 12.0),
        L_CLOUD => cloud_color(t),
        L_ELEV => elev_color(-5.0 + t * 9.0),
        L_BIOME => BIOME_COLORS[((t * 10.999) as usize).min(10)],
        L_VEG => veg_color(t * 8.0),
        L_SOIL => soil_color(t),
        L_SNOWICE => snowice_color(t),
        L_RIVER => river_color(10f32.powf(t * 5.0).max(1.0) - 1.0, 1.0),
        L_WIND => wind_color(t * 25.0),
        L_TECT => PLATE_COLORS[((t * 11.999) as usize).min(11)],
        L_CURR => current_color(t * 0.15),
        L_DEEP_T => deep_color(t * 10.0),
        L_ICE_SHEET => ice_sheet_color(10f32.powf(t * 3.6) - 1.0),
        L_ATM_SPEED => jet_color(t * 55.0),
        L_PLANKTON => plankton_color(t * 20.0),
        L_SOIL_C => soil_carbon_color(t * 10.0),
        L_VOLCANO => volcano_color(t),
        L_O2 => oxygen_color(t * 14.0),
        L_BIODIV => bio_color(t),
        L_DEEP_CURR => current_color(t * 0.25),
        L_CWP => cwp_color(t * 400.0),
        L_LAKE_DEPTH => lake_color(t * 20.0, 1.0),
        L_POP => civ_color(t * 100.0),
        _ => [0, 0, 0],
    }
}

// ---------------------------------------------------------------------------
// Snapshot sampling
// ---------------------------------------------------------------------------
fn sample_bilinear(data: &[f32], sw: usize, sh: usize, lat: f32, lon: f32) -> f32 {
    let xf = ((lon + 180.0) / 360.0 * sw as f32 - 0.5).rem_euclid(sw as f32);
    let yf = (((90.0 - lat) / 180.0 * sh as f32 - 0.5).clamp(0.0, (sh - 1) as f32)).max(0.0);
    let x0 = xf.floor() as usize % sw;
    let x1 = (x0 + 1) % sw;
    let y0 = (yf.floor() as usize).min(sh - 1);
    let y1 = (y0 + 1).min(sh - 1);
    let fx = xf - xf.floor();
    let fy = yf - yf.floor();
    let a = data[y0 * sw + x0] + (data[y0 * sw + x1] - data[y0 * sw + x0]) * fx;
    let b = data[y1 * sw + x0] + (data[y1 * sw + x1] - data[y1 * sw + x0]) * fx;
    a + (b - a) * fy
}

fn sample_nearest(data: &[f32], sw: usize, sh: usize, lat: f32, lon: f32) -> f32 {
    let ix = (((lon + 180.0) / 360.0 * sw as f32).floor() as isize).rem_euclid(sw as isize) as usize;
    let iy = (((90.0 - lat) / 180.0 * sh as f32).floor() as isize).clamp(0, (sh - 1) as isize) as usize;
    data[iy * sw + ix]
}

#[allow(dead_code)]
pub fn sample_scalar(layer: usize, snap: &Snapshot, lat: f32, lon: f32) -> f32 {
    let sw = snap.grid_w as usize;
    let sh = snap.grid_h as usize;
    let dl = snapshot_layer(layer);
    let data = &snap.layers[dl];
    if matches!(dl, L_BIOME | L_TECT) {
        sample_nearest(data, sw, sh, lat, lon)
    } else {
        sample_bilinear(data, sw, sh, lat, lon)
    }
}

pub fn sample_wind_from_layers(layers: &[Vec<f32>], sw: usize, sh: usize, lat: f32, lon: f32) -> (f32, f32) {
    (
        sample_bilinear(&layers[L_WIND_U], sw, sh, lat, lon),
        sample_bilinear(&layers[L_WIND_V], sw, sh, lat, lon),
    )
}

#[allow(dead_code)]
fn sample_wind(snap: &Snapshot, lat: f32, lon: f32) -> (f32, f32) {
    sample_wind_from_layers(&snap.layers, snap.grid_w as usize, snap.grid_h as usize, lat, lon)
}

pub fn sample_current_from_layers(layers: &[Vec<f32>], sw: usize, sh: usize, lat: f32, lon: f32) -> (f32, f32) {
    (
        sample_bilinear(&layers[L_CURR_U], sw, sh, lat, lon),
        sample_bilinear(&layers[L_CURR_V], sw, sh, lat, lon),
    )
}

pub fn sample_atm_wind_from_layers(layers: &[Vec<f32>], sw: usize, sh: usize, lat: f32, lon: f32) -> (f32, f32) {
    (
        sample_bilinear(&layers[L_ATM_U], sw, sh, lat, lon),
        sample_bilinear(&layers[L_ATM_V], sw, sh, lat, lon),
    )
}

fn smoothstep(e0: f32, e1: f32, x: f32) -> f32 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Orbit camera: returns (lat, lon) in degrees for a visible globe point.
fn project_globe(lat_deg: f32, lon_deg: f32, center_lat_deg: f32, center_lon_deg: f32) -> Option<(f32, f32, f32)> {
    let lat = lat_deg.to_radians() as f64;
    let lon = lon_deg.to_radians() as f64;
    let lat0 = (center_lat_deg.to_radians()) as f64;
    let lon0 = (center_lon_deg.to_radians()) as f64;
    let (sl, cl) = lat.sin_cos();
    let (so, co) = lon.sin_cos();
    let p = [cl * co, sl, cl * so];
    let (sl0, cl0) = lat0.sin_cos();
    let (so0, co0) = lon0.sin_cos();
    let forward = [cl0 * co0, sl0, cl0 * so0];
    let right = [-so0, 0.0, co0];
    let up = [-sl0 * co0, cl0, -sl0 * so0];
    let x = p[0] * right[0] + p[1] * right[1] + p[2] * right[2];
    let y = p[0] * up[0] + p[1] * up[1] + p[2] * up[2];
    let z = p[0] * forward[0] + p[1] * forward[1] + p[2] * forward[2];
    Some((x as f32, y as f32, z as f32))
}

fn unproject_globe(nx: f32, ny: f32, center_lat_deg: f32, center_lon_deg: f32) -> Option<(f32, f32)> {
    let r2 = nx * nx + ny * ny;
    if r2 > 1.0 {
        return None;
    }
    let z = (1.0 - r2).sqrt();
    let lat0 = (center_lat_deg.to_radians()) as f64;
    let lon0 = (center_lon_deg.to_radians()) as f64;
    let (sl0, cl0) = lat0.sin_cos();
    let (so0, co0) = lon0.sin_cos();
    let forward = [cl0 * co0, sl0, cl0 * so0];
    let right = [-so0, 0.0, co0];
    let up = [-sl0 * co0, cl0, -sl0 * so0];
    let mut p = [0.0f64; 3];
    for k in 0..3 {
        p[k] = nx as f64 * right[k] + ny as f64 * up[k] + z as f64 * forward[k];
    }
    let lat = p[1].clamp(-1.0, 1.0).asin().to_degrees() as f32;
    let lon = p[2].atan2(p[0]).to_degrees() as f32;
    Some((lat, lon))
}

fn pixel_color_at(app: &App, snap: &Snapshot, dl: usize, lat: f32, lon: f32) -> [u8; 3] {
    let sw = snap.grid_w as usize;
    let sh = snap.grid_h as usize;
    let land = sample_bilinear(&snap.layers[L_LAND], sw, sh, lat, lon);
    let mut rgb = if dl == L_BIOME {
        let b = sample_nearest(&snap.layers[L_BIOME], sw, sh, lat, lon).round().clamp(0.0, 10.0) as usize;
        BIOME_COLORS[b]
    } else if dl == L_TECT {
        let v = sample_nearest(&snap.layers[L_TECT], sw, sh, lat, lon);
        layer_value_color(dl, v, land)
    } else if dl == L_SOIL_C {
        let v = sample_bilinear(&snap.layers[dl], sw, sh, lat, lon);
        let mut c = if land < 0.5 { [8, 20, 42] } else { soil_carbon_color(v) };
        let firev = sample_bilinear(&snap.layers[L_FIRE], sw, sh, lat, lon);
        if land > 0.5 && firev > 0.03 {
            c = lerp3(c, [255, 95, 45], (firev * 1.3).clamp(0.0, 0.85));
        }
        c
    } else {
        let v = sample_bilinear(&snap.layers[dl], sw, sh, lat, lon);
        let mut c = layer_value_color(dl, v, land);
        // Subtle relief so that continents read even on smooth scalar fields
        // (temperature, precipitation, clouds, wind).
        if !matches!(dl, L_ELEV | L_BIOME | L_VEG | L_SOIL | L_RIVER | L_TECT | L_CURR | L_DEEP_T | L_ICE_SHEET | L_ATM_SPEED | L_PLANKTON | L_SOIL_C | L_VOLCANO | L_O2 | L_BIODIV | L_DEEP_CURR | L_CWP | L_LAKE_DEPTH | L_POP) {
            let elev_km = sample_bilinear(&snap.layers[L_ELEV], sw, sh, lat, lon);
            let f = if land < 0.5 {
                0.78
            } else {
                (1.0 + 0.11 * (elev_km / 4.0).clamp(0.0, 1.0)).min(1.15)
            };
            c = [(c[0] as f32 * f).min(255.0) as u8, (c[1] as f32 * f).min(255.0) as u8, (c[2] as f32 * f).min(255.0) as u8];
        }
        c
    };
    if app.terminator {
        let d = (lat.to_radians()) as f64;
        let sub_lat = (snap.subsolar_lat.to_radians()) as f64;
        let dl_on = ((lon - snap.subsolar_lon) as f64).to_radians();
        let cosz = d.sin() * sub_lat.sin() + d.cos() * sub_lat.cos() * dl_on.cos();
        let shade = 0.52 + 0.48 * smoothstep(-0.10, 0.15, cosz as f32);
        rgb = [(rgb[0] as f32 * shade) as u8, (rgb[1] as f32 * shade) as u8, (rgb[2] as f32 * shade) as u8];
    }
    rgb
}

#[inline]
fn braille_bit(sx: usize, sy: usize) -> u16 {
    // 2 columns x 4 rows per cell
    1u16 << match (sx, sy) {
        (0, 0) => 0,
        (0, 1) => 1,
        (0, 2) => 2,
        (1, 0) => 3,
        (1, 1) => 4,
        (1, 2) => 5,
        (0, 3) => 6,
        _ => 7,
    }
}

#[inline]
fn star_hash(x: usize, y: usize) -> u32 {
    let mut h = (x as u32).wrapping_mul(374761393).wrapping_add((y as u32).wrapping_mul(668265263));
    h = (h ^ (h >> 13)).wrapping_mul(1274126177);
    h ^ (h >> 16)
}

fn truncate_chars(s: &str, max: usize) -> String {
    if max == 0 {
        return String::new();
    }
    let count = s.chars().count();
    if count <= max {
        s.to_string()
    } else if max == 1 {
        "…".to_string()
    } else {
        let mut out: String = s.chars().take(max - 1).collect();
        out.push('…');
        out
    }
}

// ---------------------------------------------------------------------------
// Globe / map panel
// ---------------------------------------------------------------------------
fn draw_map(frame: &mut Frame, area: Rect, app: &App, snap: &Snapshot) {
    let w = area.width as usize;
    let h = area.height as usize;
    if w == 0 || h == 0 {
        return;
    }
    let sub_w = 2 * w;
    let sub_h = 4 * h;
    let cx = (sub_w as f32 - 1.0) * 0.5;
    let cy = (sub_h as f32 - 1.0) * 0.5;
    let radius = ((sub_w.min(sub_h) as f32) * 0.5 - 3.0).max(5.0);
    let mode = app.color_mode;
    let layer = snapshot_layer(app.layer);
    let space = col(mode, SPACE);

    let mut lines: Vec<Line<'static>> = Vec::with_capacity(h);
    for cy_cell in 0..h {
        let mut spans: Vec<Span<'static>> = Vec::with_capacity(w);
        for cx_cell in 0..w {
            let mut bits = 0u16;
            let mut rsum = 0u32;
            let mut gsum = 0u32;
            let mut bsum = 0u32;
            let mut cnt = 0u32;
            for sy in 0..4 {
                for sx in 0..2 {
                    let px = (cx_cell * 2 + sx) as f32;
                    let py = (cy_cell * 4 + sy) as f32;
                    let latlon = if app.map_mode {
                        let lon = -180.0 + (px + 0.5) / sub_w as f32 * 360.0 + app.center_lon;
                        let lat = 90.0 - (py + 0.5) / sub_h as f32 * 180.0;
                        Some((lat, lon))
                    } else {
                        let nx = (px - cx) / radius;
                        let ny = (cy - py) / radius;
                        unproject_globe(nx, ny, app.center_lat, app.center_lon)
                    };
                    if let Some((lat, lon)) = latlon {
                        let rgb = pixel_color_at(app, snap, layer, lat, lon);
                        bits |= braille_bit(sx, sy);
                        rsum += rgb[0] as u32;
                        gsum += rgb[1] as u32;
                        bsum += rgb[2] as u32;
                        cnt += 1;
                    }
                }
            }
            if cnt > 0 {
                let rgb = [(rsum / cnt) as u8, (gsum / cnt) as u8, (bsum / cnt) as u8];
                let fg_c = col(mode, rgb);
                let bg_c = col(mode, [(rgb[0] / 7 + 2), (rgb[1] / 7 + 3), (rgb[2] / 7 + 6)]);
                let ch = char::from_u32(0x2800 + bits as u32).unwrap_or(' ');
                spans.push(Span::styled(ch.to_string(), Style::default().fg(fg_c).bg(bg_c)));
            } else {
                // Stars outside the globe.
                let hash = star_hash(cx_cell.wrapping_add(app.star_seed as usize), cy_cell.wrapping_add((app.star_seed >> 16) as usize));
                if !app.map_mode && hash % 53 == 0 {
                    let bright = 130 + (hash % 100) as u8;
                    spans.push(Span::styled(
                        if hash % 5 == 0 { "·" } else { " " }.to_string(),
                        Style::default().fg(Color::Rgb(bright, bright, (bright as u16 + 30).min(255) as u8)).bg(space),
                    ));
                } else {
                    spans.push(Span::styled(" ".to_string(), Style::default().bg(space)));
                }
            }
        }
        lines.push(Line::from(spans));
    }
    frame.render_widget(Paragraph::new(lines), area);

    // Wind tracers, overlays and scale bar are painted directly into the buffer.
    let buf = frame.buffer_mut();
    if (layer == L_WIND || layer == L_CURR) && !app.map_mode {
        for p in &app.wind_particles {
            if let Some((gx, gy, gz)) = project_globe(p.lat, p.lon, app.center_lat, app.center_lon) {
                if gz <= 0.02 {
                    continue;
                }
                let px = cx + gx * radius;
                let py = cy - gy * radius;
                let tx = area.x + (px / 2.0).floor() as u16;
                let ty = area.y + (py / 4.0).floor() as u16;
                if tx >= area.x && tx < area.x + area.width && ty >= area.y && ty < area.y + area.height {
                    let age_f = (p.age / p.max_age).clamp(0.0, 1.0);
                    let c = if layer == L_CURR {
                        [
                            (190.0 - 70.0 * age_f) as u8,
                            (245.0 - 50.0 * age_f) as u8,
                            (255.0 - 20.0 * age_f) as u8,
                        ]
                    } else {
                        [
                            (255.0 * (1.0 - 0.45 * age_f)) as u8,
                            (235.0 * (1.0 - 0.35 * age_f)) as u8,
                            (150.0 + 60.0 * age_f) as u8,
                        ]
                    };
                    buf.set_string(tx, ty, if age_f < 0.5 { "•" } else { "·" }, Style::default().fg(col(mode, c)).bg(col(mode, [8, 20, 44])));
                }
            }
        }
    }

    // Selected centre marker.
    let mx = area.x + area.width / 2;
    let my = area.y + area.height / 2;
    buf.set_string(mx, my, "⊕", Style::default().fg(Color::Rgb(255, 214, 102)).bg(Color::Rgb(20, 28, 50)).add_modifier(Modifier::BOLD));

    // Scale bar (3000 km) at the bottom-left.
    let bar_cells = if app.map_mode {
        (3000.0 / 40075.0 * sub_w as f32 / 2.0).round() as usize
    } else {
        (3000.0 / (2.0 * std::f32::consts::PI * R_EARTH_KM) * 2.0 * radius / 2.0).round() as usize
    };
    let bar_cells = bar_cells.clamp(2, 24);
    let scale = format!("├{}┤ 3000 km", "─".repeat(bar_cells.saturating_sub(2)));
    let sy = area.y + area.height.saturating_sub(1);
    let max_w = area.width.saturating_sub(2) as usize;
    let scale = truncate_chars(&scale, max_w);
    buf.set_string(area.x + 1, sy, format!(" {} ", scale), Style::default().fg(Color::Rgb(230, 238, 255)).bg(Color::Rgb(5, 9, 20)));

    // Projection tag top-left.
    let tag = if app.map_mode { " EQUIRECTANGULAR " } else { " ORTHOGRAPHIC GLOBE " };
    buf.set_string(area.x + 1, area.y, tag, Style::default().fg(col(mode, MUTED)).bg(col(mode, [5, 9, 20])));

    // Toast (terraform / save feedback) above the scale bar.
    if let Some((msg, when)) = &app.toast {
        if when.elapsed().as_secs_f32() < 4.5 {
            let ty = area.y + area.height.saturating_sub(3).max(1);
            let text = truncate_chars(&format!(" ✦ {} ", msg), area.width.saturating_sub(2) as usize);
            buf.set_string(area.x + 1, ty, text, Style::default().fg(Color::Rgb(10, 14, 26)).bg(Color::Rgb(255, 200, 110)).add_modifier(Modifier::BOLD));
        }
    }
}

// ---------------------------------------------------------------------------
// Sidebar widgets
// ---------------------------------------------------------------------------
fn sparkline(values: &[f32], width: usize, color: [u8; 3], mode: ColorMode) -> Span<'static> {
    if width == 0 {
        return Span::raw("");
    }
    if values.is_empty() {
        return Span::styled("·".repeat(width), fg(col(mode, DIM)));
    }
    let n = values.len();
    let sampled: Vec<f32> = (0..width)
        .map(|i| {
            let idx = if width <= 1 { n - 1 } else { i * (n - 1) / (width - 1) };
            values[idx]
        })
        .collect();
    let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
    for v in &sampled {
        lo = lo.min(*v);
        hi = hi.max(*v);
    }
    let span = (hi - lo).max(1e-6);
    let chars = ['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    let s: String = sampled
        .iter()
        .map(|v| {
            let t = ((*v - lo) / span).clamp(0.0, 1.0);
            chars[((t * 7.999) as usize).min(7)]
        })
        .collect();
    Span::styled(s, fg(col(mode, color)))
}

fn block(title: &str, hi: bool, mode: ColorMode) -> Block<'static> {
    let bc = if hi { BORDER_HI } else { BORDER };
    Block::default()
        .borders(Borders::ALL)
        .border_style(Style::default().fg(col(mode, bc)).bg(col(mode, PANEL)))
        .style(Style::default().bg(col(mode, PANEL)).fg(col(mode, INK)))
        .title(Span::styled(format!(" {title} "), Style::default().fg(col(mode, if hi { ACCENT } else { MUTED })).bg(col(mode, PANEL)).add_modifier(Modifier::BOLD)))
}

fn inspector_lines(app: &App, snap: &Snapshot, width: usize) -> Vec<Line<'static>> {
    let mode = app.color_mode;
    let sw = snap.grid_w as usize;
    let sh = snap.grid_h as usize;
    let lat = app.center_lat;
    let lon = {
        let mut l = app.center_lon;
        while l > 180.0 { l -= 360.0; }
        while l < -180.0 { l += 360.0; }
        l
    };
    let ix = (((lon + 180.0) / 360.0 * sw as f32).floor() as isize).rem_euclid(sw as isize) as usize;
    let iy = (((90.0 - lat) / 180.0 * sh as f32).floor() as isize).clamp(0, (sh - 1) as isize) as usize;
    let idx = iy * sw + ix;
    let lv = |layer: usize| snap.layers[layer][idx];
    let land = lv(L_LAND) > 0.5;
    let biome = lv(L_BIOME).round().clamp(0.0, 10.0) as usize;
    let ns = if lat >= 0.0 { "N" } else { "S" };
    let ew = if lon >= 0.0 { "E" } else { "W" };
    let coords = format!("{:.1}°{ns}  {:.1}°{ew}", lat.abs(), lon.abs());
    let mut lines = Vec::new();
    lines.push(Line::from(vec![
        Span::styled(coords, fg(col(mode, INK)).add_modifier(Modifier::BOLD)),
        Span::styled("  ·  ", fg(col(mode, DIM))),
        Span::styled(BIOME_NAMES[biome], fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD)),
    ]));
    let elev = lv(L_ELEV) * 1000.0;
    let t = lv(L_TEMP);
    lines.push(Line::from(Span::styled(
        if land { format!("Elev {:>5.0} m   T {:>5.1}°C", elev, t) } else { format!("Depth {:>5.0} m   SST {:>5.1}°C", -elev, t) },
        fg(col(mode, INK)),
    )));
    lines.push(Line::from(Span::styled(
        format!("Rain {:>5.2} mm/d · Cloud {:>3.0}%", lv(L_PRECIP), lv(L_CLOUD) * 100.0),
        fg(col(mode, MUTED)),
    )));
    let u = lv(L_WIND_U);
    let v = lv(L_WIND_V);
    let spd = (u * u + v * v).sqrt();
    let dir = wind_dir(u, v);
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!("Wind {:>4.1} m/s {:<3} · Soil {:>3.0}% · Storm {:.2}", spd, dir, lv(L_SOIL) * 100.0, lv(L_STORM)), width),
        fg(col(mode, MUTED)),
    )));
    let au = lv(L_ATM_U);
    let av = lv(L_ATM_V);
    let aspd = (au * au + av * av).sqrt();
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!(
            "Upper {:>5.1}°C · {:>4.1}m/s {} · cloud {:>2.0}% · O₃ {:.0} · VA {:.2}",
            lv(L_ATM_T), aspd, flow_dir(au, av), lv(L_ATM_CLOUD) * 100.0, lv(L_OZONE), lv(L_VOLC_AEROSOL)
        ), width),
        fg(col(mode, [150, 200, 255])),
    )));
    let cwp = lv(L_CWP);
    let _lwp = lv(L_LWP);
    let _iwp = lv(L_IWP);
    let aod = lv(L_AEROSOL);
    let om500 = lv(L_OMEGA500);
    let psan = lv(L_PS_ANOM);
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!("Cld {:>3.0} g/m² · ω{:+.2} Pa/s · p′{:+.1} · AOD {:.2}", cwp, om500, psan, aod), width),
        fg(col(mode, [140, 185, 240])),
    )));
    if land {
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Biomass {:>4.1} kg C/m² · Snow {:>3.0} mm · Ice {:.1} m", lv(L_VEG), lv(L_SNOWICE) * 15.0, lv(L_ICE_SHEET)), width),
            fg(col(mode, GREEN)),
        )));
        lines.push(Line::from(Span::styled(
            format!("River {:>7.0} m³/s", lv(L_RIVER)),
            fg(col(mode, CYAN)),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Soil C {:.1} · P {:.2} · Fire {:.0}% · Mic {:.2}", lv(L_SOIL_C), lv(L_SOIL_P), lv(L_FIRE) * 100.0, lv(L_SOIL_MICROBE)), width),
            fg(col(mode, [210, 175, 115])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Fauna H{:.2} · P{:.3} kg/m² · Bio {:.0}%", lv(L_HERBIVORE), lv(L_PREDATOR), lv(L_BIODIV) * 100.0), width),
            fg(col(mode, [150, 230, 150])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Juv {:.2}/{:.3}Gt · mig {:.3} · traits {:.2}/{:.2} · sp {:.0}", snap.herb_juv_gt_c, snap.pred_juv_gt_c, lv(L_MIGRATION), lv(L_HERB_TRAIT), lv(L_PRED_TRAIT), snap.species_richness), width),
            fg(col(mode, [165, 220, 175])),
        )));
        let gf = lv(L_GW_FLUX);
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("GW {:.0}mm · Wet {:.0}% · N {:.1} · Lake {:.2}m · Flood {:.2} · Frost {:.0}%", lv(L_GROUNDWATER), lv(L_WETLAND) * 100.0, lv(L_SOIL_N), lv(L_LAKE_DEPTH), lv(L_FLOOD_DEPTH), lv(L_SOIL_FROST) * 100.0), width),
            fg(col(mode, [120, 200, 235])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Wet depth {:.2} m · GW flow {:.0} m³/s", lv(L_WETLAND_DEPTH), gf), width),
            fg(col(mode, [110, 195, 240])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Sed {:.2} kg/m³ · flood sed {:.2} m · GW flow {:.0} m³/s", lv(L_SEDIMENT), lv(L_FLOOD_SED), gf), width),
            fg(col(mode, [190, 170, 125])),
        )));
        let pft_names = ["Tropical", "Temperate", "Boreal", "C4 grass", "Tundra", "Desert"];
        let pd = (lv(L_PFT_DOM).round() as i32).clamp(0, 5) as usize;
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("PFT {} {:.0}% · traits H{:.2} C{:.2}", pft_names[pd], lv(L_PFT_FRAC) * 100.0, lv(L_TRAIT_HEAT), lv(L_TRAIT_COLD)), width),
            fg(col(mode, [180, 235, 150])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Permafrost {:.0}% · C {:.1} kg/m² · CH₄ {:.0} ppb · obl {:.2}°", lv(L_PERMAFROST) * 100.0, lv(L_PERMAFROST_C), snap.methane_ppb, snap.orb_obliquity_deg), width),
            fg(col(mode, [150, 200, 240])),
        )));
    } else {
        let cu = lv(L_CURR_U);
        let cv = lv(L_CURR_V);
        let cs = (cu * cu + cv * cv).sqrt();
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Current {:.2}m/s {} · Ice {:.0}% · Shelf {:.0}m · Berg {:.1}m", cs, flow_dir(cu, cv), lv(L_SNOWICE) * 100.0, lv(L_ICE_SHELF), lv(L_ICEBERG)), width),
            fg(col(mode, [120, 220, 235])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Deep {:.1}°C · S {:.1} PSU", lv(L_DEEP_T), lv(L_DEEP_S)), width),
            fg(col(mode, [120, 200, 235])),
        )));
        let dou = lv(L_DEEP_CURR_U);
        let dov = lv(L_DEEP_CURR_V);
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Deep flow {:.2} m/s {}", (dou * dou + dov * dov).sqrt(), flow_dir(dou, dov)), width),
            fg(col(mode, [100, 180, 230])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Plankton {:.1} gC/m² · Fish {:.1} gC/m² · N {:.2}", lv(L_PLANKTON), lv(L_FISH), lv(L_NUTRIENT)), width),
            fg(col(mode, [120, 230, 170])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Apex {:.2} gC/m² · species {:.0}/100", lv(L_FISH_TOP), snap.species_richness), width),
            fg(col(mode, [150, 225, 190])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("O₂ {:.1} · pH {:.2} · Ω {:.1} · DIC {:.0} · Alk {:.0} · Bio {:.0}%", lv(L_O2), lv(L_PH), lv(L_OMEGA), lv(L_DIC), lv(L_ALK), lv(L_BIODIV) * 100.0), width),
            fg(col(mode, [150, 210, 255])),
        )));
        let guild_names = ["Diatoms", "Calcifiers", "Flagellates", "N-fixers"];
        let gd = (lv(L_GUILD_DOM).round() as i32).clamp(0, 3) as usize;
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Guild {} · calcifiers {:.0}% of plankton", guild_names[gd], lv(L_CALCIFIER) * 100.0), width),
            fg(col(mode, [150, 235, 205])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("PO₄ {:.2} · Fe {:.2} · Csed {:.1} · N₂O {:.0}ppb", lv(L_OCEAN_P), lv(L_OCEAN_FE), lv(L_CARB_SED), snap.n2o_ppb), width),
            fg(col(mode, [180, 225, 180])),
        )));
        lines.push(Line::from(Span::styled(
            truncate_chars(&format!("Δsed {:.2} m · clath {:.0} Gt · rel {:.2} Gt/y · CH₄ {:.0}", lv(L_DELTA_SED), snap.clathrate_gtc, snap.clathrate_release_gtc_yr, snap.methane_ppb), width),
            fg(col(mode, [170, 205, 235])),
        )));
    }
    // Plate tectonic context for the selected cell.
    let tect = lv(L_TECT);
    let (pid, bcode) = tect_decode(tect);
    let bname = match bcode {
        1 => "convergent",
        2 => "divergent",
        3 => "transform",
        _ => "interior",
    };
    let thick = lv(L_CRUST_THICK);
    let vol = lv(L_VOLCANO);
    let pspeed = snap.plate_speed_km_yr.get(pid).copied().unwrap_or(0.0);
    let pslab = snap.plate_slab_pull.get(pid).copied().unwrap_or(0.0);
    let pridge = snap.plate_ridge_push.get(pid).copied().unwrap_or(0.0);
    let extra = if vol > 0.15 {
        format!(" V{:.1}", vol)
    } else if !land {
        format!(" {:.0}yr", lv(L_CRUST_AGE))
    } else {
        String::new()
    };
    let pcol = if bcode == 0 { MUTED } else { tect_boundary_color(bcode) };
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!("P{:02} {} · {:.0}km · {:.1}km/y · S{:.2} R{:.2}{}", pid + 1, bname, thick, pspeed, pslab, pridge, extra), width),
        fg(col(mode, pcol)),
    )));
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!("Civ {:.0}k · dev{:.2}/st{:.2} · agri{:.0}% · tr{:.2} · CO₂{:.2}Gt/y · {:.0}M", lv(L_POP), lv(L_CIV_DEV), snap.civ_stability_mean, lv(L_AGRI) * 100.0, lv(L_CIV_TRADE), snap.civ_emissions_gtc_yr, snap.civ_population_millions), width),
        fg(col(mode, [255, 205, 120])),
    )));
    lines.push(Line::from(Span::styled(
        truncate_chars(&format!("Mantle {:.0}°C · plume {:.0}km · flow {:.0} · dTopo {:+.0}m · metCO₂ {:.1} · impact {:.2}", snap.mantle_temp_c, snap.hotspot_head_max_km, lv(L_MANTLE_FLOW), lv(L_DYNAMIC_TOPO), snap.metamorphic_degassing_gtc_yr, snap.impact_winter), width),
        fg(col(mode, [235, 175, 145])),
    )));
    let _ = width;
    lines
}

fn flow_dir(u: f32, v: f32) -> &'static str {
    let spd = (u * u + v * v).sqrt();
    if spd < 0.02 {
        return "calm";
    }
    let toward = (u.atan2(v).to_degrees().rem_euclid(360.0)) as usize;
    let dirs = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"];
    dirs[((toward + 22) / 45) % 8]
}

fn wind_dir(u: f32, v: f32) -> &'static str {
    // Meteorological "from" direction from the vector components.
    let spd = (u * u + v * v).sqrt();
    if spd < 0.3 {
        return "calm";
    }
    let ang = u.atan2(v).to_degrees(); // direction toward
    let toward = ((ang + 360.0) % 360.0) as usize;
    let dirs = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"];
    // Convert "toward" to "from" (add 180 deg).
    dirs[((toward / 45 + 4) % 8) as usize]
}

fn history_series(snap: &Snapshot, pick: fn(&HistorySample) -> f32) -> Vec<f32> {
    snap.history.iter().map(pick).collect()
}

fn trend_line(label: &str, value: String, values: &[f32], width: usize, color: [u8; 3], mode: ColorMode) -> Line<'static> {
    let fixed = 14usize; // label (9) + value (10-ish)
    let spark_w = width.saturating_sub(fixed + 1).max(4);
    let mut spans = vec![
        Span::styled(format!("{:<9}", truncate_chars(label, 9)), fg(col(mode, MUTED))),
        Span::styled(format!("{:>9}", value), fg(col(mode, color)).add_modifier(Modifier::BOLD)),
        Span::raw(" "),
    ];
    spans.push(sparkline(values, spark_w, color, mode));
    Line::from(spans)
}

fn check_badge(ok: bool, mode: ColorMode) -> Span<'static> {
    if ok {
        Span::styled("● LIVE", Style::default().fg(col(mode, GREEN)).add_modifier(Modifier::BOLD))
    } else {
        Span::styled("○ RECONNECTING", Style::default().fg(col(mode, PINK)).add_modifier(Modifier::BOLD))
    }
}

// ---------------------------------------------------------------------------
// Top-level draw
// ---------------------------------------------------------------------------
pub fn draw_ui(frame: &mut Frame, app: &App) {
    let area = frame.area();
    let mode = app.color_mode;
    let base = Style::default().bg(col(mode, PANEL)).fg(col(mode, INK));
    frame.buffer_mut().set_style(area, base);

    let chunks = Layout::default()
        .direction(Direction::Vertical)
        .constraints([Constraint::Length(1), Constraint::Min(8), Constraint::Length(1)])
        .split(area);
    let top = chunks[0];
    let main = chunks[1];
    let bottom = chunks[2];

    draw_top_bar(frame, top, app);
    draw_bottom_bar(frame, bottom, app);

    let Some(snap) = app.snapshot.as_ref() else {
        let lines = vec![
            Line::from(Span::styled("T E R R A", Style::default().fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD))),
            Line::from(""),
            Line::from(Span::styled("Connecting to planetd …", fg(col(mode, INK)))),
            Line::from(Span::styled(format!("socket: {}", app.socket_display), fg(col(mode, MUTED)))),
            Line::from(Span::styled("The world keeps running while you are detached.", fg(col(mode, DIM)))),
        ];
        let p = Paragraph::new(lines).alignment(Alignment::Center).block(Block::default().borders(Borders::ALL).border_style(fg(col(mode, BORDER))).style(Style::default().bg(col(mode, PANEL))));
        let rect = centered_rect(70, 9, main);
        frame.render_widget(Clear, rect);
        frame.render_widget(p, rect);
        return;
    };

    let (left, right) = if app.zen || main.width < 70 {
        (main, Rect::default())
    } else {
        let c = Layout::default()
            .direction(Direction::Horizontal)
            .constraints([Constraint::Percentage(63), Constraint::Percentage(37)])
            .split(main);
        (c[0], c[1])
    };

    // --- Globe panel ----------------------------------------------------------
    let map_block = block(
        &format!("{} · {} · {}", snap.world_name.to_uppercase(), LAYERS[app.layer % N_DISPLAY_LAYERS].name.to_uppercase(), if app.map_mode { "MAP" } else { "GLOBE" }),
        true,
        mode,
    );
    let map_inner = map_block.inner(left);
    frame.render_widget(map_block, left);
    draw_map(frame, map_inner, app, snap);

    // --- Sidebar --------------------------------------------------------------
    if !app.zen && right.width > 0 && right.height > 0 {
        let h = right.height;
        let constraints = if h >= 40 {
            [Constraint::Length(6), Constraint::Length(20), Constraint::Length(10), Constraint::Min(4)]
        } else if h >= 32 {
            [Constraint::Length(5), Constraint::Length(16), Constraint::Length(8), Constraint::Min(3)]
        } else {
            [Constraint::Length(4), Constraint::Length(14), Constraint::Length(7), Constraint::Min(3)]
        };
        let rows = Layout::default().direction(Direction::Vertical).constraints(constraints).split(right);
        draw_layer_panel(frame, rows[0], app, snap);
        draw_inspector_panel(frame, rows[1], app, snap);
        draw_trends_panel(frame, rows[2], app, snap);
        draw_events_panel(frame, rows[3], app, snap);
    }

    // --- Help overlay ---------------------------------------------------------
    if app.help {
        draw_help(frame, app);
    }
    // --- Reconnect notice -----------------------------------------------------
    if !app.connected {
        let buf = frame.buffer_mut();
        let msg = " ○ DAEMON UNREACHABLE — showing last snapshot, retrying… ";
        let x = main.x + main.width.saturating_sub(msg.chars().count() as u16) / 2;
        buf.set_string(x, main.y + main.height.saturating_sub(1), truncate_chars(msg, main.width as usize), Style::default().fg(Color::Rgb(10, 14, 26)).bg(Color::Rgb(255, 123, 156)).add_modifier(Modifier::BOLD));
    }
}

fn draw_top_bar(frame: &mut Frame, area: Rect, app: &App) {
    let mode = app.color_mode;
    let bg = col(mode, TOPBG);
    let mut spans: Vec<Span<'static>> = Vec::new();
    spans.push(Span::styled(" ◈ TERRA ", Style::default().fg(Color::Rgb(10, 14, 26)).bg(col(mode, ACCENT)).add_modifier(Modifier::BOLD)));
    spans.push(Span::raw(" "));
    if let Some(snap) = &app.snapshot {
        if snap.world_name.to_lowercase() != "terra" {
            spans.push(Span::styled(format!("{}  ", snap.world_name.to_uppercase()), Style::default().fg(col(mode, INK)).bg(bg).add_modifier(Modifier::BOLD)));
        }
        spans.push(Span::styled(
            format!("  Y{:04} · D{:03} · {:02}:00  ·  {}", snap.year, snap.day_of_year.floor() as u32 + 1, snap.hour as u32, snap.season),
            Style::default().fg(col(mode, CYAN)).bg(bg),
        ));
        spans.push(Span::styled("  │  ", Style::default().fg(col(mode, BORDER)).bg(bg)));
        let running = !snap.paused;
        spans.push(Span::styled(
            if running { format!(" ▶ {}", speed_label(snap.speed)) } else { " ⏸ PAUSED".to_string() },
            Style::default().fg(col(mode, if running { GREEN } else { ACCENT })).bg(bg).add_modifier(Modifier::BOLD),
        ));
        spans.push(Span::styled(
            format!("  actual {:.2} tps  (target {:.2})  ·  {} viewer{}", snap.actual_tps, snap.target_tps, snap.viewers, if snap.viewers == 1 { "" } else { "s" }),
            Style::default().fg(col(mode, MUTED)).bg(bg),
        ));
        spans.push(Span::styled("  │  ", Style::default().fg(col(mode, BORDER)).bg(bg)));
        spans.push(check_badge(app.connected, mode));
        spans.push(Span::styled(
            format!("  ·  saved {:.0}s ago  ·  tick {}", snap.last_save_age_s, snap.tick),
            Style::default().fg(col(mode, DIM)).bg(bg),
        ));
        let left_len: usize = spans.iter().map(|s| s.content.chars().count()).sum();
        let hint = " ankaa-2 · ? help · q detach ";
        if (left_len + hint.chars().count()) < area.width as usize {
            spans.push(Span::styled(" ".repeat(area.width as usize - left_len - hint.chars().count()), Style::default().bg(bg)));
            spans.push(Span::styled(hint, Style::default().fg(col(mode, DIM)).bg(bg)));
        }
    } else {
        spans.push(Span::styled("connecting to planetd…", Style::default().fg(col(mode, MUTED)).bg(bg)));
    }
    frame.render_widget(Paragraph::new(Line::from(spans)).style(Style::default().bg(bg)), area);
}

fn draw_bottom_bar(frame: &mut Frame, area: Rect, app: &App) {
    let mode = app.color_mode;
    let bg = col(mode, PANEL2);
    let keys: &[(&str, &str)] = &[
        ("space", "pause"), ("+/−", "speed"), ("0-9", "layer"), ("p", "plates"), ("o", "ocean"), ("i", "ice"), ("j", "air"),
        ("m", "sea"), ("b", "bgc"), ("e", "eco"), ("k", "flow"), ("x", "cloud"), ("y", "lake"), ("w", "civ"), ("←↑↓→", "turn"), ("?", "help"), ("q", "quit"),
    ];
    let mut spans = Vec::new();
    for (k, v) in keys.iter() {
        spans.push(Span::styled(format!(" {k} "), Style::default().fg(Color::Rgb(10, 14, 26)).bg(col(mode, MUTED)).add_modifier(Modifier::BOLD)));
        spans.push(Span::styled(format!("{v}  "), Style::default().fg(col(mode, MUTED)).bg(bg)));
    }
    let _ = app.zen;
    frame.render_widget(Paragraph::new(Line::from(spans)).style(Style::default().bg(bg)), area);
}

fn draw_layer_panel(frame: &mut Frame, area: Rect, app: &App, snap: &Snapshot) {
    let mode = app.color_mode;
    let slot = app.layer % N_DISPLAY_LAYERS;
    let dl = snapshot_layer(slot);
    let b = block(&format!(" LAYER {}/{} ", slot + 1, N_DISPLAY_LAYERS), true, mode);
    let inner = b.inner(area);
    frame.render_widget(b, area);
    let meta = &LAYERS[slot];
    let mut lines: Vec<Line<'static>> = Vec::new();
    lines.push(Line::from(vec![
        Span::styled(meta.name.to_string(), fg(col(mode, INK)).add_modifier(Modifier::BOLD)),
        Span::styled(format!("  ·  {}", meta.units), fg(col(mode, MUTED))),
    ]));
    let bar_w = inner.width.max(4) as usize;
    let mut spans: Vec<Span<'static>> = Vec::new();
    for i in 0..bar_w {
        let t = i as f32 / (bar_w - 1).max(1) as f32;
        let rgb = layer_gradient_rgb(dl, t);
        spans.push(Span::styled(" ", Style::default().bg(col(mode, rgb))));
    }
    lines.push(Line::from(spans));
    lines.push(Line::from(vec![
        Span::styled(meta.legend_lo.to_string(), fg(col(mode, MUTED))),
        Span::styled(" ".repeat(inner.width.saturating_sub(meta.legend_lo.chars().count() as u16 + meta.legend_hi.chars().count() as u16) as usize), Style::default()),
        Span::styled(meta.legend_hi.to_string(), fg(col(mode, MUTED))),
    ]));
    let hint = if dl == L_WIND {
        "1–9/0/p select · Tab cycles · white streaks = wind tracers"
    } else if dl == L_TECT {
        "p plates · red=convergent · cyan=divergent · yellow=transform"
    } else if dl == L_CURR {
        "o currents · pale streaks = drifting water parcels · 0–0.15 m/s"
    } else if dl == L_DEEP_T {
        "d deep · 32-level ocean · mean T & S below 200 m"
    } else if dl == L_ICE_SHEET {
        "i ice sheets · log thickness · sea level shifts coasts"
    } else if dl == L_ATM_SPEED {
        "j upper air · ~300 hPa wind · white streaks = jet tracers"
    } else if dl == L_PLANKTON {
        "m marine life · plankton g C/m² · fish & nutrients in Inspector"
    } else if dl == L_SOIL_C {
        "f soil & fire · organic carbon kg C/m² · orange = burning"
    } else if dl == L_VOLCANO {
        "v volcanism · arcs, rifts & mantle plumes · Inspector shows plate drive"
    } else if dl == L_O2 {
        "b ocean BGC · surface O₂ mg/L · Inspector shows pH, Ω, DIC/Alk & fish"
    } else if dl == L_BIODIV {
        "e ecosystems · biodiversity · Inspector shows PFT/guild, traits, fauna & hydrology"
    } else if dl == L_DEEP_CURR {
        "k deep currents · 32-level thermal-wind / baroclinic flow · 0–0.25 m/s"
    } else if dl == L_CWP {
        "x cloud water · liquid+ice path g/m² · aerosol attenuates SW & suppresses rain"
    } else if dl == L_LAKE_DEPTH {
        "y hydrology · lake depth m (blue) · Inspector: wetland depth, frost, GW flow, sediment & deltas"
    } else if dl == L_POP {
        "w civilisation · settlement population (k/cell) · Inspector: pop, dev, agri, trade, global CO₂"
    } else {
        "1–9/0/p/o/d/i/j/m/f/v/b/e/k/x/y/w · Tab cycles · arrows rotate"
    };
    // The hint is printed only when the panel is tall enough; truncate to avoid overflow.
    if inner.height > 3 {
        lines.push(Line::from(Span::styled(truncate_chars(hint, inner.width as usize), fg(col(mode, DIM)))));
    }
    let _ = snap;
    frame.render_widget(Paragraph::new(lines), inner);
}

fn draw_inspector_panel(frame: &mut Frame, area: Rect, app: &App, snap: &Snapshot) {
    let mode = app.color_mode;
    let b = block(" INSPECTOR · centre cell ", false, mode);
    let inner = b.inner(area);
    frame.render_widget(b, area);
    let mut lines = inspector_lines(app, snap, inner.width as usize);
    lines.truncate(inner.height as usize);
    frame.render_widget(Paragraph::new(lines), inner);
}

fn draw_trends_panel(frame: &mut Frame, area: Rect, app: &App, snap: &Snapshot) {
    let mode = app.color_mode;
    let b = block(" GLOBAL TRENDS ", false, mode);
    let inner = b.inner(area);
    frame.render_widget(b, area);
    let w = inner.width as usize;
    let g = &snap.global;
    let temps = history_series(snap, |h| h.mean_temp_c);
    let ices = history_series(snap, |h| h.ice_fraction * 100.0);
    let rains = history_series(snap, |h| h.mean_precip_mm_day);
    let bios = history_series(snap, |h| h.total_biomass_gt);
    let co2s = if snap.co2_history.is_empty() { vec![g.co2_ppm] } else { snap.co2_history.clone() };
    let mut lines = vec![
        trend_line("Mean T", format!("{:.1}°C", g.mean_temp_c), &temps, w, ORANGE_RGB, mode),
        trend_line("Sea ice", format!("{:.1}%", g.ice_fraction * 100.0), &ices, w, CYAN, mode),
        trend_line("Rain", format!("{:.2}", g.mean_precip_mm_day), &rains, w, [96, 165, 250], mode),
        trend_line("Biomass", format!("{:.0}Gt", g.total_biomass_gt), &bios, w, GREEN, mode),
        trend_line("CO₂", format!("{:.0}ppm", g.co2_ppm), &co2s, w, [255, 150, 100], mode),
        Line::from(Span::styled(
            truncate_chars(&format!("Atm {:+.1}°C · 300hPa {:+.1}°C · jet {:.1} m/s", snap.atm_mean_temp_c, snap.atm_upper_temp_c, snap.atm_upper_speed_ms), w),
            fg(col(mode, [150, 200, 255])),
        )),
        Line::from(Span::styled(
            truncate_chars(&format!("Plank {:.1} Gt · Fish {:.1} Gt · Soil {:.0} Gt · Fire {:.2}%", snap.plankton_gt_c, snap.fish_gt_c, snap.soil_carbon_gt_c, snap.fire_area_fraction * 100.0), w),
            fg(col(mode, [140, 225, 175])),
        )),
        Line::from(Span::styled(
            truncate_chars(&format!("Sea level {:+.1} m · Ice {:.1}% · Cloud {:.0}% · Outflow {:.2} Sv", snap.sea_level_m, snap.land_ice_fraction * 100.0, g.cloud_fraction * 100.0, g.river_outflow_sv), w),
            fg(col(mode, MUTED)),
        )),
        Line::from(Span::styled(
            truncate_chars(&format!(
                "Plates {:.1} km/y · {} {:.2} · {} plumes",
                if snap.plate_speed_km_yr.is_empty() { 0.0 } else { snap.plate_speed_km_yr.iter().sum::<f32>() / snap.plate_speed_km_yr.len() as f32 },
                match snap.supercontinent_state { 0 => "dispersed", 1 => "assembling", 2 => "assembled", _ => "breakup" },
                snap.supercontinent_index,
                snap.hotspot_count
            ), w),
            fg(col(mode, [255, 170, 110])),
        )),
    ];
    lines.truncate(inner.height as usize);
    frame.render_widget(Paragraph::new(lines), inner);
}
const ORANGE_RGB: [u8; 3] = [255, 180, 84];

fn compact_time(label: &str) -> String {
    let parts: Vec<&str> = label.split_whitespace().collect();
    if parts.len() >= 2 {
        let y = parts[0].trim_start_matches('Y').parse::<u32>().unwrap_or(0);
        let d = parts[1].trim_start_matches('D');
        let t = parts.get(2).copied().unwrap_or("00:00");
        if t == "00:00" {
            return format!("Y{y} {d}");
        }
        return format!("Y{y} {d} {t}");
    }
    label.to_string()
}

fn event_color(kind: EventKind) -> [u8; 3] {
    match kind {
        EventKind::Info => MUTED,
        EventKind::Season => [255, 209, 102],
        EventKind::Climate => CYAN,
        EventKind::Life => GREEN,
        EventKind::Geology => [212, 165, 116],
        EventKind::User => ACCENT,
    }
}

fn draw_events_panel(frame: &mut Frame, area: Rect, app: &App, snap: &Snapshot) {
    let mode = app.color_mode;
    let b = block(" CHRONICLE ", false, mode);
    let inner = b.inner(area);
    frame.render_widget(b, area);
    let w = inner.width as usize;
    let max_lines = inner.height as usize;
    let mut lines: Vec<Line<'static>> = Vec::new();
    if snap.events.is_empty() {
        lines.push(Line::from(Span::styled("No entries yet. The world is young.", fg(col(mode, DIM)))));
    } else {
        let glyphs = ["◆", "◆", "◆", "◆", "◆", "✦"];
        for ev in snap.events.iter().rev().take(max_lines) {
            let kc = event_color(ev.kind);
            let prefix = format!("{} {}  ", glyphs[(ev.kind as usize).min(glyphs.len() - 1)], compact_time(&ev.time_label));
            let pw = prefix.chars().count();
            let msg = if w > pw { truncate_chars(&ev.message, w - pw) } else { String::new() };
            lines.push(Line::from(vec![
                Span::styled(prefix, fg(col(mode, kc)).add_modifier(Modifier::BOLD)),
                Span::styled(msg, fg(col(mode, INK))),
            ]));
        }
    }
    frame.render_widget(Paragraph::new(lines), inner);
}

fn centered_rect(pct_w: u16, h: u16, area: Rect) -> Rect {
    let w = (area.width as u32 * pct_w as u32 / 100) as u16;
    let w = w.max(20).min(area.width);
    let h = h.min(area.height);
    let x = area.x + (area.width.saturating_sub(w)) / 2;
    let y = area.y + (area.height.saturating_sub(h)) / 2;
    Rect { x, y, width: w, height: h }
}

fn draw_help(frame: &mut Frame, app: &App) {
    let mode = app.color_mode;
    let area = frame.area();
    let rect = centered_rect(98, 45.min(area.height.saturating_sub(2)), area);
    frame.render_widget(Clear, rect);
    let b = block(" CONTROLS ", true, mode);
    let lines = vec![
        Line::from(Span::styled("VIEW", fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD))),
        Line::from("  1–9, 0, p, o, d, i, j, m, f, v, b, e, k, x, y, w  layers: 1 T  2 rain  3 clouds  4 elevation  5 biomes  6 plants  7 soil  8 snow/ice  9 rivers"),
        Line::from("                0 wind  p PLATES  o CURRENTS  d DEEP OCEAN  i ICE SHEETS  j UPPER AIR  m MARINE LIFE  f SOIL & FIRE  v VOLCANISM  b OCEAN BGC  e ECOSYSTEMS  k DEEP CURRENTS  x CLOUD WATER  y HYDROLOGY  w CIVILISATION"),
        Line::from("  Tab / [ ]      cycle all 24 layers"),
        Line::from("  ← ↑ ↓ →        rotate globe (up/down tilt)"),
        Line::from("  a              toggle auto-rotation"),
        Line::from("  t              toggle day/night terminator shading"),
        Line::from("  g              toggle orthographic globe / equirectangular map"),
        Line::from("  z              zen mode (hide sidebar)"),
        Line::from(""),
        Line::from(Span::styled("TIME & PERSISTENCE", fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD))),
        Line::from("  Space          pause / resume (the world keeps running while detached)"),
        Line::from("  + / −          speed up / slow down · 1× = 1 sim day per 8 s, up to 128×"),
        Line::from("  s              save checkpoint now · q detach from the daemon"),
        Line::from("  ?              close this help"),
        Line::from(""),
        Line::from(Span::styled("TERRAFORM AT THE ⊕ CURSOR (radius 4°)", fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD))),
        Line::from("  r  raise land    l  lower land    h  warm +3°C    c  cool −3°C    n  bring rain"),
        Line::from(""),
        Line::from(Span::styled("LAYERS", fg(col(mode, ACCENT)).add_modifier(Modifier::BOLD))),
        Line::from("  The globe is a Braille bitmap (2×4 subpixels per cell). Colours are truecolor when available, otherwise 256-colour."),
        Line::from("  The Inspector always describes the cell under the ⊕ at the centre of the globe — including its plate, boundary"),
        Line::from("  type, crust thickness/age and volcanic activity (V)."),
        Line::from("  TECTONICS layer: plate colours; red = convergent, cyan = divergent, yellow = transform."),
        Line::from("  OCEAN CURRENTS layer: blue→green→yellow→pink = speed; pale streaks drift with wind-driven + geostrophic flow."),
        Line::from("  DEEP OCEAN layer: 32-level column mean temperature below 200 m; Inspector shows deep T and salinity (PSU)."),
        Line::from("  ICE SHEETS layer: log thickness of land ice; ice flow + melt drive sea level, which floods/exposes coasts."),
        Line::from("  UPPER AIR layer: ~300 hPa wind speed from the 16-level atmosphere (thermal-wind jet); Inspector shows upper T/q/cloud."),
        Line::from("  A 16-level atmosphere is advected every tick with a daily radiative-convective column and thermal winds."),
        Line::from("  MARINE LIFE layer: phytoplankton biomass (g C/m²); Inspector adds fish biomass and surface nutrients; blooms track upwelling."),
        Line::from("  SOIL & FIRE layer: soil organic carbon (litter + humus, kg C/m²), orange glow = active wildfire; Inspector shows fire cover."),
        Line::from("  VOLCANISM layer: arcs, rifts, mid-ocean ridges and 8 mantle hotspots/plumes; Inspector shows per-plate drift speed and slab/ridge drive."),
        Line::from("  Plates are now force-balanced: slab pull, ridge push, collision drag and mantle damping; the continental index tracks supercontinent cycles."),
        Line::from("  OCEAN BGC layer: surface dissolved oxygen (mg O₂/L) from the 32-level nutrient/O₂ columns; Inspector adds pH, Ω, DIC/Alk & fish."),
        Line::from("  Oxygen is ventilated by mixing/overturning and consumed by remineralising export; low-O₂ water stresses fish stocks."),
        Line::from("  ECOSYSTEMS layer: biodiversity from PFT/guild entropy, evolved traits, vegetation, fauna, O2 and Omega; Inspector shows dominant PFT/guild."),
        Line::from("  M12-M15: 3-D atmospheric moisture/cloud-radiation coupling, dynamic sea ice/glaciers + GIA + steric sea level,"),
        Line::from("  carbonate chemistry/acidification + carbonate burial, and terrestrial herbivore/predator food webs."),
        Line::from("  M16-M17: 32-level baroclinic thermal-wind ocean currents + horizontal T/S/nutrient/O2 advection; land groundwater,"),
        Line::from("  baseflow, wetlands and soil N limitation with river nutrient export."),
        Line::from("  M18-M19: 6 land PFTs + 4 plankton guilds with heritable heat/cold traits; accelerated orbital forcing, permafrost"),
        Line::from("  carbon/methane and glacial-cycle states."),
        Line::from("  CLOUD WATER layer (x): liquid+ice cloud water path g/m²; Inspector adds omega500, pressure anomaly and AOD."),
        Line::from("  M20: prognostic omega/pressure/momentum, cloud liquid/ice microphysics, vertically resolved cloud radiative"),
        Line::from("  heating/cooling, and dust/aerosol emission, transport, radiative attenuation and rain-suppression effects."),
        Line::from("  HYDROLOGY layer (y): lake depth (m); Inspector adds wetland depth, soil frost, lateral groundwater flux,"),
        Line::from("  suspended river sediment, floodplain deposition and delta sediment. M21 adds lakes/wetlands, Darcy"),
        Line::from("  groundwater flow, snowmelt/soil frost, sediment routing and flood/drought chronicle events."),
        Line::from("  M22: 3-D DIC/alkalinity columns advected/mixed on 32 levels; carbonate sediment diagenesis/burial; land"),
        Line::from("  soil phosphorus + rock weathering; ocean phosphate/iron co-limitation; methane clathrate reservoir;"),
        Line::from("  stronger low-CO2 silicate-weathering brake. Inspector shows soil P, PO4, Fe, carbonate sediment & clathrate."),
        Line::from("  M23: evolving mantle potential temperature drives slab-pull/ridge-push & plate drag; hotspot plume-head/flux"),
        Line::from("  cycles and slow mantle drift; dynamic topography nudges terrain; metamorphic CO2 degassing from subduction."),
        Line::from("  M24: juvenile/adult animal life cycles + heritable thermal/foraging traits; herbivore/predator migration and"),
        Line::from("  marine apex fish guild; trait dispersal across connected land, barriers fragment populations; species richness."),
        Line::from("  M27 CIVILISATION layer (w): settlement population (k/cell); climate/soil/water/agri/tech/trade carrying capacity;"),
        Line::from("  cities grow, farm (clearing vegetation), trade, emit CO2/CH4/aerosols and can die back under climate stress."),
        Line::from(""),
        Line::from("  M28-M39: civilisation stability/infrastructure/urban/energy; storms & ocean mixing; ice shelves & icebergs;"),
        Line::from("  volcanic aerosol/ozone/N2O; flood depth & lake spill; 3-D P/Fe columns, spatial clathrates, seafloor weathering;"),
        Line::from("  land/ocean species richness & fisheries; soil microbes/wetland CH4; mantle flow proxy; moon tides/solar/dipole;"),
        Line::from("  supervolcano/flood-basalt/asteroid catastrophes; planetctl geoengineering --solar --ocean-fe --co2-drawdown."),
        Line::from("  M40/M41: planetctl report (full summary); planet-ensemble summary [--json] (ensemble statistics)."),
        Line::from(Span::styled("  Press any key to return to the world.", fg(col(mode, MUTED)))),
    ];
    let p = Paragraph::new(lines).block(b).style(Style::default().bg(col(mode, PANEL)).fg(col(mode, INK))).wrap(Wrap { trim: false });
    frame.render_widget(p, rect);
}

// Keep the compiler honest about buffer use for overlays.
#[allow(dead_code)]
fn _unused(_buf: &mut Buffer) {}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ansi256_palette_is_not_all_black() {
        // Regression test for the 256-colour fallback: ink, accent and panel
        // must map to distinct, non-16 indices.
        let ink = q256(232, 239, 255);
        let accent = q256(255, 180, 84);
        let cyan = q256(77, 208, 225);
        let panel = q256(9, 14, 28);
        assert_ne!(ink, 16, "light text must not collapse to black");
        assert_ne!(accent, 16);
        assert_ne!(cyan, 16);
        assert_ne!(ink, panel);
        assert!(ink >= 231, "near-white should use the light end of the palette, got {ink}");
        assert_eq!(q256(255, 255, 255), 231);
        assert_eq!(q256(0, 0, 0), 16);
        // A mid grey should prefer the 24-step grey ramp over the cube.
        let grey = q256(128, 128, 128);
        assert!((232..=255).contains(&grey), "mid grey mapped to {grey}");
    }
}
