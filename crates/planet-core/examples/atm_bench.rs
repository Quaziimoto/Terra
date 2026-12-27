use planet_core::world::{row_coslat, row_sinlat, World};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nx: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(720);
    let ny: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(360);
    let threads: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    let mut w = World::new(nx, ny, 20261227, "bench");
    // Warm up one full step and each component.
    w.step();
    let coslat = row_coslat(ny);
    let t = Instant::now();
    for _ in 0..5 { w.atmosphere_advect(&coslat, 6.0 * 3600.0); }
    println!("advect   {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 5.0);
    let t = Instant::now();
    for _ in 0..5 { w.atmosphere_column_step(1.0); }
    println!("column   {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 5.0);
    let t = Instant::now();
    for _ in 0..5 { w.update_thermal_winds(); }
    println!("thermal  {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 5.0);
    let t = Instant::now();
    for _ in 0..8 { w.step(); }
    println!("full step {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 8.0);
    let t = Instant::now();
    let mut big = 0usize;
    for i in 0..3 {
        let s = w.build_snapshot(&planet_core::protocol::RuntimeInfo::default());
        big += s.layers.len() + (s.tick as usize & 0);
        std::hint::black_box(&s);
        let _ = i;
    }
    println!("snapshot {:.1} ms (layers {})", t.elapsed().as_secs_f64() * 1000.0 / 3.0, big / 3);
    let sinlat = row_sinlat(ny);
    let t = Instant::now();
    for _ in 0..3 { std::hint::black_box(w.compute_surface_currents(&coslat, &sinlat)); }
    println!("currents {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 3.0);
    let t = Instant::now();
    for _ in 0..3 { std::hint::black_box(w.deep_ocean_snapshot()); }
    println!("deep     {:.1} ms", t.elapsed().as_secs_f64() * 1000.0 / 3.0);
}
