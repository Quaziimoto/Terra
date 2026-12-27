use planet_core::world::{row_coslat, World, HISTORY_STRIDE};
use planet_core::protocol::{EventKind, RuntimeInfo};
use std::time::Instant;

fn atm_stats(w: &World) -> (f32, f32, f32) {
    use planet_core::world::{ATM_LAYERS, ATM_LEVEL_250};
    if !w.atm_layout_ok() {
        return (0.0, 0.0, 0.0);
    }
    let n = w.n();
    let (mut ts, mut us, mut sp) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..n {
        let off = i * ATM_LAYERS;
        let mut tcol = 0.0f64;
        for k in 0..ATM_LAYERS {
            tcol += w.atm_t[off + k] as f64;
        }
        ts += tcol / ATM_LAYERS as f64;
        us += w.atm_t[off + ATM_LEVEL_250] as f64;
        let u = w.atm_u[off + ATM_LEVEL_250] as f64;
        let v = w.atm_v[off + ATM_LEVEL_250] as f64;
        sp += (u * u + v * v).sqrt();
    }
    ( (ts / n as f64) as f32, (us / n as f64) as f32, (sp / n as f64) as f32 )
}

fn ext_stats(w: &World) -> (f32, f32, f32, f32, f32) {
    let n = w.n();
    let (mut om, mut omc, mut herb, mut pred, mut bio, mut ice_th) = (0f64, 0f64, 0f64, 0f64, 0f64, 0f64);
    for i in 0..n {
        if w.ocean[i] == 1 {
            om += w.ocean_omega.get(i).copied().unwrap_or(0.0) as f64 * w.ocean_dic.get(i).copied().unwrap_or(0.0) as f64 * 0.0;
            omc += 1.0;
            ice_th += w.sea_ice_thick.get(i).copied().unwrap_or(0.0) as f64;
        }
        herb += w.herbivore.get(i).copied().unwrap_or(0.0) as f64;
        pred += w.predator.get(i).copied().unwrap_or(0.0) as f64;
        bio += w.biodiversity.get(i).copied().unwrap_or(0.0) as f64;
    }
    let mut oms = 0f64;
    let mut omcn = 0f64;
    for i in 0..n {
        if w.ocean[i] == 1 { oms += w.ocean_omega.get(i).copied().unwrap_or(0.0) as f64; omcn += 1.0; }
    }
    let _ = (om, omc);
    (if omcn > 0.0 { (oms / omcn) as f32 } else { 0.0 }, (herb / 100.0) as f32, (pred / 100.0) as f32, (100.0 * bio / n.max(1) as f64) as f32, (ice_th / n as f64) as f32)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nx: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(360);
    let ny: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(180);
    let seed: u64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(20261227);
    let years: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(2);
    let threads: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(8);
    let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    let t0 = Instant::now();
    let mut w = World::new(nx, ny, seed, "terra");
    let t_terrain = t0.elapsed().as_secs_f64();
    println!("terrain {nx}x{ny}: {:.2}s  land={:.1}%  elev[{:.0},{:.0}]", t_terrain, w.last_metrics.land_fraction * 100.0, w.elev.iter().cloned().fold(f32::INFINITY, f32::min), w.elev.iter().cloned().fold(f32::NEG_INFINITY, f32::max));
    let mut total_ticks = 0usize;
    let mut tick_time = 0.0;
    let coslat = row_coslat(ny);
    let _ = coslat;
    for yr in 0..years {
        let t1 = Instant::now();
        let target = ((yr + 1) as f64 * 365.25 * 4.0) as u64;
        while w.tick < target {
            let tt = Instant::now();
            w.step();
            tick_time += tt.elapsed().as_secs_f64();
            total_ticks += 1;
            if total_ticks % 100 == 0 {
                let m = &w.last_metrics;
                let net = m.mean_precip_mm_day - m.mean_evap_mm_day;
                let (atm_t, up_t, jet) = atm_stats(&w);
                let (pl, fi, sc, fire, exp, _) = w.biosphere_stats();
                let (o2m, phm, ndeep) = w.ocean_bgc_stats();
                let (omm, herbgt, predgt, biodiv, iceth) = ext_stats(&w);
                println!(
                    "  tick {:5} {:.2}s/tick  T={:6.2} [{:6.1},{:6.1}]  ice={:5.1}%  CO2={:4.0}  cloud={:4.2}  P={:4.2} E={:4.2} net={:+.3}  soil={:4.2}  veg={:4.2}  biomass={:6.0} GtC  Qout={:.3} Sv  atm={:5.1} up={:6.1} jet={:4.1}  pl={:.2} fish={:.2} soilC={:.0} fire={:.2}% exp={:.1} O2={:.1} pH={:.2} Ndeep={:.2} Om={:.2} H={:.0}Gt P={:.1}Gt bio={:.0}% iceTh={:.2} st={:+.2}  t={:.1}s",
                    w.tick, tick_time / total_ticks as f64, m.mean_temp_c, m.min_temp_c, m.max_temp_c,
                    m.ice_fraction * 100.0, w.co2_ppm, m.cloud_fraction, m.mean_precip_mm_day, m.mean_evap_mm_day, net,
                    m.mean_soil_fraction, m.mean_veg, m.total_biomass_gt, m.river_outflow_sv,
                    atm_t, up_t, jet, pl, fi, sc, fire * 100.0, exp, o2m, phm, ndeep, omm, herbgt, predgt, biodiv, iceth, w.steric_sea_level_m,
                    t1.elapsed().as_secs_f64()
                );
            }
        }
        let m = &w.last_metrics;
        let (atm_t, up_t, jet) = atm_stats(&w);
        let (pl, fi, sc, fire, exp, nutr) = w.biosphere_stats();
        let (o2m, phm, ndeep) = w.ocean_bgc_stats();
        let (omm, herbgt, predgt, biodiv, iceth) = ext_stats(&w);
        let snap = w.build_snapshot(&RuntimeInfo::default());
        {
            let n = w.n();
            let (mut wvs, mut wss, mut oms, mut omabs, mut asc) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let (mut sps, mut ops, mut fes, mut cs, mut landc, mut oceanc) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for i in 0..n {
                wvs += w.wv[i] as f64;
                wss += ((w.wind_u[i] * w.wind_u[i] + w.wind_v[i] * w.wind_v[i]) as f32).sqrt() as f64;
                let om = w.atm_omega.get(i * planet_core::world::ATM_LAYERS + 5).copied().unwrap_or(0.0) as f64;
                oms += om; omabs += om.abs(); if om < -0.02 { asc += 1.0; }
                if w.ocean[i] == 1 {
                    oceanc += 1.0;
                    ops += w.ocean_p.get(i).copied().unwrap_or(0.0) as f64;
                    fes += w.ocean_fe.get(i).copied().unwrap_or(0.0) as f64;
                    cs += w.ocean_carb_sed.get(i).copied().unwrap_or(0.0) as f64;
                } else {
                    landc += 1.0;
                    sps += w.soil_p.get(i).copied().unwrap_or(0.0) as f64;
                }
            }
            println!("  diag: wv={:.2}mm wind={:.2}m/s om500={:+.3} |om|={:.3} asc={:.1}% | lake={:.2}m sed={:.2}kg/m3 flood={:.1}% drought={:.1}% frost={:.0}% | soilP={:.2} oceanP={:.2} Fe={:.2} Csed={:.1} clath={:.0}Gt rel={:.2}", wvs/n as f64, wss/n as f64, oms/n as f64, omabs/n as f64, 100.0*asc/n as f64, w.hyd.mean_lake_depth_m, w.hyd.mean_sed_conc, w.hyd.flood_fraction*100.0, w.hyd.drought_fraction*100.0, w.hyd.mean_frost*100.0, sps/landc.max(1.0), ops/oceanc.max(1.0), fes/oceanc.max(1.0), cs/oceanc.max(1.0), w.clathrate_gtc, w.clathrate_release_gtc_yr); println!("  diag2: mantle={:.0}C metaCO2={:.2}Gt/y plume_max={:.0}km dtopo_range=({:.0},{:.0})m", w.mantle_temp_c, w.metamorphic_degassing_gtc_yr, w.hotspot_head_km.iter().copied().fold(0.0f32,f32::max), w.dynamic_topo.iter().copied().fold(0.0f32,f32::min), w.dynamic_topo.iter().copied().fold(0.0f32,f32::max)); println!("  diag3: civ pop={:.1}M dev={:.2} agri={:.1}% trade={:.2} CO2em={:.2}Gt/y CH4em={:.2}Gt/y stage={}", w.civ_pop_millions, w.civ_dev_mean, w.civ_agri_fraction*100.0, w.civ_trade_index, w.civ_emissions_gtc_yr, w.civ_methane_gtc_yr, w.civ_stage);
        }
        println!(
            "== year {} done: T={:.2}  ice={:.1}%  CO2={:.0}  CH4={:.0}ppb  PF={:.1}%  obl={:.2}  CWP={:.0}g/m²  AOD={:.2}  ps′rms={:.1}hPa  ω={:+.3}Pa/s  cloud={:.2}  P={:.2}  E={:.2}  soil={:.2}  veg={:.2}  biomass={:.0} GtC  Qout={:.3} Sv  atm={:.1} up={:.1} jet={:.1}  pl={:.2} fish={:.2} soilC={:.0} fire={:.2}% exp={:.1} N={:.2} O2={:.1} pH={:.2} Ndeep={:.2} Om={:.2} H={:.0}Gt P={:.1}Gt bio={:.0}% iceTh={:.2} st={:+.2}  events={}  hist={}  elapsed={:.2}s",
            yr + 1, m.mean_temp_c, m.ice_fraction * 100.0, w.co2_ppm,
            w.methane_ppb,
            100.0 * w.permafrost.iter().filter(|&&v| v > 0.1).count() as f64 / w.n().max(1) as f64,
            w.orb_obliquity_deg, snap.atm_mean_cwp_gm2, snap.atm_aerosol_mean, snap.atm_ps_anom_rms_hpa,
            snap.atm_mean_omega_pa_s, m.cloud_fraction, m.mean_precip_mm_day, m.mean_evap_mm_day,
            m.mean_soil_fraction, m.mean_veg, m.total_biomass_gt, m.river_outflow_sv, atm_t, up_t, jet,
            pl, fi, sc, fire * 100.0, exp, nutr, o2m, phm, ndeep, omm, herbgt, predgt, biodiv, iceth, w.steric_sea_level_m, w.events.len(), w.history.len(), t1.elapsed().as_secs_f64()
        );
    }
    println!("last events:");
    for e in w.events.iter().rev().take(6) {
        println!("  [{}] {} {:?}", e.time_label, e.message, e.kind);
    }
    w.add_event(EventKind::Info, "test".into());
    let _ = HISTORY_STRIDE;
    println!("avg step: {:.2} ms", tick_time / total_ticks.max(1) as f64 * 1000.0);
}
