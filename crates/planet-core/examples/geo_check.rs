use planet_core::world::World;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nx: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(96);
    let ny: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(48);
    let years: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(200);
    let _ = rayon::ThreadPoolBuilder::new().num_threads(12).build_global();
    let mut w = World::new(nx, ny, 20261227, "geo");
    let report = |w: &World, tag: &str| {
        let k = w.plate_count as usize;
        let mut sp: Vec<f32> = (0..k)
            .map(|p| {
                let x = w.plate_omega[3 * p];
                let y = w.plate_omega[3 * p + 1];
                let z = w.plate_omega[3 * p + 2];
                (x * x + y * y + z * z).sqrt() * 6371.0
            })
            .collect();
        sp.sort_by(|a, b| a.total_cmp(b));
        let slab = w.plate_slab.iter().cloned().fold(0.0f32, f32::max);
        let ridge = w.plate_ridge.iter().cloned().fold(0.0f32, f32::max);
        let volc = w.volcanism.iter().filter(|&&v| v > 0.2).count();
        println!(
            "{tag:>6} Y{:03}: speed km/y min {:.1} med {:.1} max {:.1} · slab {:.3} ridge {:.3} · index {:.3} state {} · hotspots {} · volc cells {} · land {:.3} · events {}",
            w.tick / 1461,
            sp[0], sp[k / 2], sp[k - 1], slab, ridge,
            w.supercontinent_index, w.supercontinent_state, w.hotspot_count, volc,
            w.last_metrics.land_fraction, w.events.len()
        );
    };
    report(&w, "init");
    let t = Instant::now();
    for y in 1..=years {
        w.tectonics_step(1.0, y % 2 == 0);
        if y % (years / 5).max(1) == 0 {
            report(&w, "year");
        }
    }
    println!("avg tectonics step: {:.2} ms", t.elapsed().as_secs_f64() * 1000.0 / years as f64);
    for e in w.events.iter().rev().take(8) {
        println!("  [{}] {}", e.time_label, e.message);
    }
}
