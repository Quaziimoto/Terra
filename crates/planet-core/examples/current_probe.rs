use planet_core::persist;
use planet_core::world::{row_coslat, row_sinlat};
fn main() {
    let dir = std::env::args().nth(1).unwrap_or_else(|| "/srv/raid/planet-sim".into());
    let l = persist::load_latest(std::path::Path::new(&dir), "terra").unwrap().unwrap();
    let w = &l.world;
    let (cu, cv) = w.compute_surface_currents(&row_coslat(w.ny), &row_sinlat(w.ny));
    let mut v: Vec<f32> = (0..w.n()).filter(|&i| w.ocean[i] == 1).map(|i| (cu[i]*cu[i]+cv[i]*cv[i]).sqrt()).collect();
    v.sort_by(|a,b| a.total_cmp(b));
    let p = |q: f32| v[((v.len()-1) as f32 * q) as usize];
    println!("ocean cells {} current m/s: p10={:.3} p25={:.3} p50={:.3} p75={:.3} p90={:.3} p99={:.3} max={:.3} mean={:.3}", v.len(), p(0.1), p(0.25), p(0.5), p(0.75), p(0.9), p(0.99), v[v.len()-1], v.iter().sum::<f32>()/v.len() as f32);
    let mut vu: Vec<f32> = (0..w.n()).filter(|&i| w.ocean[i]==1).map(|i| cu[i].abs()).collect(); vu.sort_by(|a,b| a.total_cmp(b)); println!("|u| p50={:.3} p90={:.3}", vu[vu.len()/2], vu[vu.len()*9/10]);
}
