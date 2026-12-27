//! Deterministic procedural terrain on the sphere.

use rayon::prelude::*;

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

#[inline]
fn hash3(ix: i32, iy: i32, iz: i32, seed: u64) -> f64 {
    let mut h = seed;
    h ^= (ix as i64 as u64).wrapping_mul(0x9E3779B185EBCA87);
    h ^= (iy as i64 as u64).wrapping_mul(0xC2B2AE3D27D4EB4F);
    h ^= (iz as i64 as u64).wrapping_mul(0x165667B19E3779F9);
    let v = splitmix64(h);
    // Map the top 53 bits into [-1, 1].
    ((v >> 11) as f64) * (1.0 / 4503599627370496.0) - 1.0
}

#[inline]
fn fade(t: f64) -> f64 {
    t * t * t * (t * (t * 6.0 - 15.0) + 10.0)
}

#[inline]
fn lerp(a: f64, b: f64, t: f64) -> f64 {
    a + (b - a) * t
}

/// Smooth trilinear value noise in [-1, 1].
pub fn value_noise(x: f64, y: f64, z: f64, seed: u64) -> f64 {
    let xi = x.floor() as i32;
    let yi = y.floor() as i32;
    let zi = z.floor() as i32;
    let xf = x - xi as f64;
    let yf = y - yi as f64;
    let zf = z - zi as f64;
    let u = fade(xf);
    let v = fade(yf);
    let w = fade(zf);
    let c000 = hash3(xi, yi, zi, seed);
    let c100 = hash3(xi + 1, yi, zi, seed);
    let c010 = hash3(xi, yi + 1, zi, seed);
    let c110 = hash3(xi + 1, yi + 1, zi, seed);
    let c001 = hash3(xi, yi, zi + 1, seed);
    let c101 = hash3(xi + 1, yi, zi + 1, seed);
    let c011 = hash3(xi, yi + 1, zi + 1, seed);
    let c111 = hash3(xi + 1, yi + 1, zi + 1, seed);
    let x00 = lerp(c000, c100, u);
    let x10 = lerp(c010, c110, u);
    let x01 = lerp(c001, c101, u);
    let x11 = lerp(c011, c111, u);
    let y0 = lerp(x00, x10, v);
    let y1 = lerp(x01, x11, v);
    lerp(y0, y1, w)
}

pub fn fbm(p: [f64; 3], octaves: u32, seed: u64, lacunarity: f64, gain: f64) -> f64 {
    let mut amp = 1.0;
    let mut freq = 1.0;
    let mut sum = 0.0;
    let mut norm = 0.0;
    for o in 0..octaves {
        let s = seed.wrapping_add((o as u64).wrapping_mul(0x9E3779B97F4A7C15));
        sum += amp * value_noise(p[0] * freq, p[1] * freq, p[2] * freq, s);
        norm += amp;
        amp *= gain;
        freq *= lacunarity;
    }
    sum / norm
}

/// Ridged multifractal in [0, 1].
pub fn ridged(p: [f64; 3], octaves: u32, seed: u64) -> f64 {
    let mut amp = 1.0;
    let mut freq = 1.0;
    let mut sum = 0.0;
    let mut norm = 0.0;
    for o in 0..octaves {
        let s = seed.wrapping_add((o as u64).wrapping_mul(0xBF58476D1CE4E5B9));
        let n = value_noise(p[0] * freq, p[1] * freq, p[2] * freq, s);
        let r = 1.0 - n.abs();
        sum += amp * r * r;
        norm += amp;
        amp *= 0.5;
        freq *= 2.07;
    }
    sum / norm
}

pub struct Terrain {
    pub elev_m: Vec<f32>,
    pub ocean: Vec<u8>,
    pub land_fraction: f32,
}

/// Generate continents, ocean basins and mountain belts. Land fraction is
/// controlled by choosing the sea level as a quantile of the height field.
pub fn generate_terrain(nx: usize, ny: usize, seed: u64, target_land: f32) -> Terrain {
    let n = nx * ny;
    let mut raw = vec![0.0f64; n];
    let warp_seed = seed ^ 0xA5A5_5A5A_1234_9876;
    raw.par_iter_mut().enumerate().for_each(|(i, out)| {
        let x = i % nx;
        let y = i / nx;
        let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / nx as f64).to_radians();
        let lat = (90.0 - (y as f64 + 0.5) * 180.0 / ny as f64).to_radians();
        let (sl, cl) = lat.sin_cos();
        let (so, co) = lon.sin_cos();
        let p = [cl * co, sl, cl * so];
        // Low-frequency domain warp breaks up circular blobs.
        let w = [
            fbm([p[0] * 0.85 + 11.3, p[1] * 0.85 - 4.1, p[2] * 0.85 + 7.7], 4, warp_seed, 2.0, 0.5),
            fbm([p[0] * 0.85 - 3.3, p[1] * 0.85 + 9.1, p[2] * 0.85 - 6.2], 4, warp_seed ^ 0x1111, 2.0, 0.5),
            fbm([p[0] * 0.85 + 5.9, p[1] * 0.85 + 2.4, p[2] * 0.85 + 13.1], 4, warp_seed ^ 0x2222, 2.0, 0.5),
        ];
        let q = [p[0] + 0.55 * w[0], p[1] + 0.55 * w[1], p[2] + 0.55 * w[2]];
        let continents = fbm([q[0] * 1.45 + 1.7, q[1] * 1.45 - 2.2, q[2] * 1.45 + 0.4], 6, seed, 2.03, 0.52);
        let regional = fbm([q[0] * 0.62 - 8.1, q[1] * 0.62 + 3.3, q[2] * 0.62 + 5.5], 4, seed ^ 0x3333, 2.0, 0.5);
        *out = 0.68 * continents + 0.32 * regional;
    });

    let mut sorted = raw.clone();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let target_land = target_land.clamp(0.15, 0.65) as f64;
    let sea_idx = ((1.0 - target_land) * (n - 1) as f64).round() as usize;
    let sea_level = sorted[sea_idx.min(n - 1)];
    let min_h = sorted[0];
    let max_h = sorted[n - 1];
    drop(sorted);

    let mut elev_m = vec![0.0f32; n];
    elev_m.par_iter_mut().enumerate().for_each(|(i, out)| {
        let x = i % nx;
        let y = i / nx;
        let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / nx as f64).to_radians();
        let lat = (90.0 - (y as f64 + 0.5) * 180.0 / ny as f64).to_radians();
        let (sl, cl) = lat.sin_cos();
        let (so, co) = lon.sin_cos();
        let p = [cl * co, sl, cl * so];
        let h = raw[i];
        if h <= sea_level {
            let u = ((sea_level - h) / (sea_level - min_h).max(1e-9)).clamp(0.0, 1.0);
            // Shallow shelves near the coast, abyssal plains far out.
            let depth = 60.0 + 1250.0 * u.powf(0.8) + 3600.0 * u.powf(2.2);
            *out = -depth as f32;
        } else {
            let u = ((h - sea_level) / (max_h - sea_level).max(1e-9)).clamp(0.0, 1.0);
            let r = ridged([p[0] * 2.7 + 3.1, p[1] * 2.7 - 1.4, p[2] * 2.7 + 6.6], 5, seed ^ 0x7777);
            let belt = (u * 1.6).clamp(0.0, 1.0);
            let mountains = 2900.0 * belt * r.powf(1.8);
            let highland = 1350.0 * u.powf(0.8);
            let hills = 180.0 * fbm([p[0] * 7.0 + 1.0, p[1] * 7.0 - 2.0, p[2] * 7.0 + 4.0], 4, seed ^ 0x9999, 2.0, 0.5);
            *out = (35.0 + highland + mountains + hills.max(-60.0)) as f32;
        }
    });
    let mut ocean = vec![0u8; n];
    let mut land_count = 0usize;
    for i in 0..n {
        if elev_m[i] <= 0.0 {
            ocean[i] = 1;
        } else {
            land_count += 1;
        }
    }
    let land_fraction = land_count as f32 / n as f32;
    Terrain { elev_m, ocean, land_fraction }
}
