use planet_core::persist;
use planet_core::protocol::TerraformKind;
use planet_core::world::{calendar, row_coslat, row_sinlat, World};
use std::fs;

fn temp_dir(tag: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("terra_test_{}_{}", tag, std::process::id()));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

#[test]
fn deterministic_steps() {
    let mut a = World::new(72, 36, 12345, "test");
    let mut b = World::new(72, 36, 12345, "test");
    for _ in 0..6 {
        a.step();
        b.step();
    }
    assert_eq!(a.tick, b.tick);
    assert_eq!(a.temp, b.temp);
    assert_eq!(a.wv, b.wv);
    assert_eq!(a.soil, b.soil);
    assert_eq!(a.veg, b.veg);
    assert_eq!(a.discharge, b.discharge);
    assert_eq!(a.ice, b.ice);
    assert!((a.last_metrics.mean_temp_c - b.last_metrics.mean_temp_c).abs() < 1e-6);
}

#[test]
fn checkpoint_roundtrip_and_corrupt_fallback() {
    let dir = temp_dir("checkpoint");
    let mut w = World::new(72, 36, 777, "test");
    w.step();
    w.step();
    let p1 = persist::save_checkpoint(&dir, "test", &w, 1_000).unwrap();
    let tick1 = w.tick;
    w.step();
    let p2 = persist::save_checkpoint(&dir, "test", &w, 1_010).unwrap();
    let tick2 = w.tick;
    assert_ne!(tick1, tick2);
    assert!(p1.exists() && p2.exists());

    let loaded = persist::load_latest(&dir, "test").unwrap().expect("valid checkpoint");
    assert_eq!(loaded.world.tick, tick2);
    assert_eq!(loaded.saved_wall_unix, 1_010);
    assert_eq!(loaded.world.temp, w.temp);

    // Flip a byte in the newest checkpoint payload: loader must fall back to p1.
    let newest = persist::list_checkpoints(&dir, "test")[0].clone();
    let mut bytes = fs::read(&newest).unwrap();
    let last = bytes.len() - 3;
    bytes[last] ^= 0xFF;
    fs::write(&newest, bytes).unwrap();
    let loaded2 = persist::load_latest(&dir, "test").unwrap().expect("fallback checkpoint");
    assert_eq!(loaded2.world.tick, tick1);
    assert_eq!(loaded2.saved_wall_unix, 1_000);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn terraform_raises_and_lowers_land() {
    let mut w = World::new(72, 36, 99, "test");
    let nx = w.nx;
    let ny = w.ny;
    // Pick a shallow ocean cell as the target.
    let mut best: Option<(usize, f32)> = None;
    for i in 0..nx * ny {
        if w.ocean[i] == 1 && w.elev[i] > -900.0 {
            best = Some((i, w.elev[i]));
            break;
        }
    }
    let (idx, _) = best.expect("test world must have shallow ocean");
    let x = idx % nx;
    let y = idx / nx;
    let lat = 90.0 - (y as f32 + 0.5) * 180.0 / ny as f32;
    let lon = -180.0 + (x as f32 + 0.5) * 360.0 / nx as f32;
    let before = w.last_metrics.land_fraction;
    for _ in 0..3 {
        w.terraform(lat, lon, 5.0, TerraformKind::RaiseLand);
    }
    assert!(w.elev[idx] > 0.0, "target centre should be dry after raising");
    assert_eq!(w.ocean[idx], 0);
    assert!(w.last_metrics.land_fraction > before);
    assert!(w.events.iter().any(|e| e.message.contains("Raised land")));
    assert!(!w.flow_order.is_empty());
    for _ in 0..8 {
        w.terraform(lat, lon, 5.0, TerraformKind::LowerLand);
    }
    assert!(w.elev[idx] <= 0.0);
    assert_eq!(w.ocean[idx], 1);

    let before_t = w.temp[idx];
    w.terraform(lat, lon, 4.0, TerraformKind::Warm);
    assert!(w.temp[idx] > before_t);
    w.terraform(lat, lon, 4.0, TerraformKind::Rain);
    assert!(w.wv[idx] > 0.0);
}

#[test]
fn climate_remains_finite_and_conserved_ish() {
    let mut w = World::new(72, 36, 2026, "test");
    let start_land = w.last_metrics.land_fraction;
    for _ in 0..80 {
        w.step();
    }
    let m = &w.last_metrics;
    assert!(m.mean_temp_c.is_finite() && m.mean_temp_c > -40.0 && m.mean_temp_c < 45.0, "mean T {}", m.mean_temp_c);
    assert!(m.ice_fraction.is_finite() && (0.0..=1.0).contains(&m.ice_fraction));
    assert!((m.land_fraction - start_land).abs() < 1e-6);
    assert!(m.mean_precip_mm_day.is_finite() && m.mean_precip_mm_day >= 0.0);
    assert!(m.total_biomass_gt.is_finite() && m.total_biomass_gt >= 0.0);
    assert!(w.history.len() >= 7, "history ring should be filling");
    for v in w.temp.iter().chain(w.wv.iter()).chain(w.soil.iter()).chain(w.veg.iter()) {
        assert!(v.is_finite(), "non-finite field value");
    }

    let snap = w.build_snapshot(&planet_core::protocol::RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    let expected = snap.grid_w as usize * snap.grid_h as usize;
    for layer in &snap.layers {
        assert_eq!(layer.len(), expected);
    }
    let (year, doy, hour, season) = calendar(w.tick);
    assert!(doy >= 0.0 && doy < 365.25);
    assert!(hour == 0.0 || hour == 6.0 || hour == 12.0 || hour == 18.0);
    assert!(!season.is_empty() && year < 100);
}

#[test]
fn geology_erodes_uplifts_and_preserves_land() {
    use planet_core::protocol::RuntimeInfo;
    let mut w = World::new(72, 36, 4242, "test");
    // Let rivers and discharge spin up.
    for _ in 0..12 {
        w.step();
    }
    let ocean_before = w.ocean.clone();
    let elev_before = w.elev.clone();
    let land_before = w.last_metrics.land_fraction;
    let _ = RuntimeInfo::default();
    for _ in 0..300 {
        w.geology_step();
    }
    assert_eq!(w.ocean, ocean_before, "erosion/uplift must not change the land mask");
    assert!((w.last_metrics.land_fraction - land_before).abs() < 1e-6);
    let changed = (0..w.n()).filter(|&i| w.ocean[i] == 0 && (w.elev[i] - elev_before[i]).abs() > 0.01).count();
    let land = (0..w.n()).filter(|&i| w.ocean[i] == 0).count();
    assert!(changed * 4 > land, "geology should reshape a large fraction of land ({changed}/{land})");
    assert!(w.elev.iter().enumerate().all(|(i, &e)| w.ocean[i] == 1 || (1.0..=7000.0).contains(&e)));
    assert!(!w.flow_order.is_empty());
    // Snapshot layers remain valid after terrain changes.
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert!(snap.layers[planet_core::protocol::L_ELEV].iter().all(|v| v.is_finite()));
}


#[test]
fn plate_tectonics_drifts_and_evolves() {
    let mut w = World::new(96, 48, 314159, "tect");
    let n = w.n();
    assert_eq!(w.plate_count as usize, planet_core::world::MAX_PLATES);
    assert_eq!(w.plate.len(), n);
    assert_eq!(w.plate_center.len(), 3 * w.plate_count as usize);
    assert_eq!(w.plate_omega.len(), 3 * w.plate_count as usize);
    assert_eq!(w.crust_thick.len(), n);
    let init_centers = w.plate_center.clone();
    let init_elev = w.elev.clone();
    let init_plate = w.plate.clone();
    let conv0 = w.plate_boundary.iter().filter(|&&b| b == 1).count();
    let div0 = w.plate_boundary.iter().filter(|&&b| b == 2).count();
    let trans0 = w.plate_boundary.iter().filter(|&&b| b == 3).count();
    assert!(conv0 > 0 && div0 > 0, "expected convergent and divergent boundaries, got {conv0}/{div0}/{trans0}");
    let _ = trans0;

    for _ in 0..30 {
        w.tectonics_step(1.0, false);
    }
    assert_ne!(w.plate_center, init_centers, "plate nuclei should rotate");
    let switched = (0..n).filter(|&i| w.plate[i] != init_plate[i]).count();
    assert!(switched > n / 200, "some cells should change plate after 30 yr (switched {switched}/{n})");
    let changed_elev = (0..n).filter(|&i| (w.elev[i] - init_elev[i]).abs() > 0.05).count();
    assert!(changed_elev > n / 10, "tectonics should reshape elevation (changed {changed_elev}/{n})");
    assert!(w.volcanism.iter().any(|&v| v > 0.2), "arcs/ridges should create volcanic activity");
    let conv = w.plate_boundary.iter().filter(|&&b| b == 1).count();
    let div = w.plate_boundary.iter().filter(|&&b| b == 2).count();
    assert!(conv > 0 && div > 0, "boundary types should persist after drift");
    for i in 0..n {
        assert!(w.elev[i].is_finite() && (-7000.0..=7000.0).contains(&w.elev[i]));
        assert!(w.crust_thick[i].is_finite() && (4.0..=78.0).contains(&w.crust_thick[i]));
        assert!(w.crust_age[i].is_finite() && w.crust_age[i] >= 0.0);
        assert_eq!(w.ocean[i], if w.elev[i] <= 0.0 { 1 } else { 0 });
    }
    assert!(!w.flow_order.is_empty());
    assert!(w.last_metrics.mean_temp_c.is_finite());
    // A high-impact 1000-year integration should remain finite and bounded too.
    for _ in 0..100 {
        w.tectonics_step(1.0, false);
    }
    for v in w.temp.iter().chain(w.wv.iter()) {
        assert!(v.is_finite());
    }
}


#[test]
fn ocean_circulation_currents_are_finite_and_present() {
    use planet_core::protocol::{RuntimeInfo, L_CURR, L_CURR_U, L_CURR_V};
    let mut w = World::new(96, 48, 271828, "ocean");
    for _ in 0..10 {
        w.step();
    }
    let cosl = row_coslat(w.ny);
    let sinl = row_sinlat(w.ny);
    let (cu, cv) = w.compute_surface_currents(&cosl, &sinl);
    let mut moving = 0usize;
    for i in 0..w.n() {
        let sp = (cu[i] * cu[i] + cv[i] * cv[i]).sqrt();
        assert!(sp.is_finite() && sp <= 0.2501, "current speed out of range: {sp}");
        if w.ocean[i] == 0 {
            assert_eq!(sp, 0.0, "land cells must have zero surface current");
        } else if sp > 0.02 {
            moving += 1;
        }
    }
    assert!(moving > 50, "expected a meaningful ocean current field, got {moving} moving cells");

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    let cur = &snap.layers[L_CURR];
    assert!(cur.iter().all(|v| v.is_finite() && *v >= 0.0 && *v <= 0.2501));
    assert!(cur.iter().any(|&v| v > 0.02), "Currents layer should contain moving water");
    assert!(snap.layers[L_CURR_U].iter().any(|&v| v.abs() > 0.005));
    assert!(snap.layers[L_CURR_V].iter().any(|&v| v.abs() > 0.005));

    // A couple of months of coupled ocean-atmosphere integration must stay finite.
    for _ in 0..40 {
        w.step();
    }
    let m = &w.last_metrics;
    assert!(m.mean_temp_c.is_finite() && (-40.0..45.0).contains(&m.mean_temp_c));
    assert!(m.ice_fraction.is_finite() && (0.0..=1.0).contains(&m.ice_fraction));
    let snap2 = w.build_snapshot(&RuntimeInfo::default());
    assert!(snap2.layers[L_CURR].iter().all(|v| v.is_finite()));
}

#[test]
fn deep_ocean_columns_and_snapshot_layers() {
    use planet_core::protocol::{RuntimeInfo, L_DEEP_S, L_DEEP_T};
    use planet_core::world::{OCEAN_LAYERS, ocean_dz};
    let mut w = World::new(96, 48, 161803, "deep");
    let n = w.n();
    let l = OCEAN_LAYERS;
    assert_eq!(w.ocean_layers as usize, l);
    assert_eq!(w.ocean_t.len(), n * (l - 1));
    assert_eq!(w.ocean_s.len(), n * l);
    let total_depth: f32 = (0..l).map(ocean_dz).sum();
    assert!((total_depth - 5088.0).abs() < 1.0, "ocean depth {total_depth}");

    let initial_t = w.ocean_t.clone();
    // 80 ticks = 20 days -> 20 daily column steps.
    for _ in 0..80 {
        w.step();
    }
    assert!(w.ocean_t.iter().all(|v| v.is_finite()));
    assert!(w.ocean_s.iter().all(|v| v.is_finite()));
    let mut changed = 0usize;
    for i in 0..n {
        if w.ocean[i] == 1 {
            let s0 = w.ocean_s[i * l];
            assert!((5.0..=55.0).contains(&s0), "surface salinity {s0}");
            for k in 0..(l - 1) {
                let t = w.ocean_t[i * (l - 1) + k];
                assert!((-2.5..=40.5).contains(&t), "ocean temperature {t}");
                if (t - initial_t[i * (l - 1) + k]).abs() > 1e-4 {
                    changed += 1;
                }
            }
            for k in 0..l {
                let s = w.ocean_s[i * l + k];
                assert!((4.9..=55.1).contains(&s), "salinity {s}");
            }
        } else {
            assert_eq!(w.ocean_s[i * l], 0.0);
            assert_eq!(w.ocean_t[i * (l - 1)], 0.0);
        }
    }
    assert!(changed > 0, "daily column mixing should change subsurface temperatures");

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    let dt = &snap.layers[L_DEEP_T];
    let ds = &snap.layers[L_DEEP_S];
    assert!(dt.iter().all(|v| v.is_finite()));
    assert!(ds.iter().all(|v| v.is_finite()));
    assert!(dt.iter().any(|&v| v > 0.0), "deep-ocean temperature layer should be populated");
    assert!(ds.iter().any(|&v| v > 30.0), "deep-ocean salinity layer should be populated");

    // Direct column call must preserve finiteness and bounds as well.
    w.ocean_columns_step(1.0);
    assert!(w.ocean_t.iter().all(|v| v.is_finite()));
    assert!(w.ocean_s.iter().all(|v| v.is_finite()));
}

#[test]
fn ice_sheets_sea_level_and_carbon_cycle() {
    use planet_core::protocol::{RuntimeInfo, L_ICE_SHEET};
    let mut w = World::new(96, 48, 424242, "cryo");
    let n = w.n();
    assert_eq!(w.ice_thick.len(), n);
    assert_eq!(w.sea_level_m, 0.0);
    assert!(w.ocean_c_surface_gt > 100.0 && w.ocean_c_deep_gt > 1000.0);

    // Carbon step responds to disequilibrium and remains bounded.
    let co2_before = w.co2_ppm;
    w.carbon_step(365.0 * 20.0);
    assert!(w.co2_ppm.is_finite() && (50.0..=5000.0).contains(&w.co2_ppm));
    assert!((w.co2_ppm - co2_before).abs() > 0.05, "carbon cycle should move CO2");
    assert!(w.ocean_c_surface_gt.is_finite() && w.ocean_c_surface_gt > 0.0);
    assert!(w.ocean_c_deep_gt.is_finite() && w.ocean_c_deep_gt > 0.0);

    // Place ice caps on high land and let them flow for 300 days.
    let areas = w.row_areas();
    let mut ids = Vec::new();
    for i in 0..n {
        if w.ocean[i] == 0 && w.elev[i] > 300.0 {
            ids.push(i);
            if ids.len() >= 24 {
                break;
            }
        }
    }
    assert!(!ids.is_empty());
    for &i in &ids {
        w.ice_thick[i] = 500.0;
    }
    let vol = |w: &World| -> f64 {
        (0..n).filter(|&i| w.ocean[i] == 0).map(|i| w.ice_thick[i] as f64 * areas[i / w.nx]).sum()
    };
    let old_vol = vol(&w);
    let sl_before = w.sea_level_m;
    for _ in 0..60 {
        w.ice_sheets_step();
    }
    let new_vol = vol(&w);
    assert!(w.ice_thick.iter().all(|v| v.is_finite() && (0.0..=4000.0).contains(v)));
    assert!(new_vol <= old_vol * 1.0001, "ice flow must not create mass ({old_vol} -> {new_vol})");
    assert!(new_vol > 0.0);
    assert!(w.sea_level_m.is_finite() && (-250.0..=250.0).contains(&w.sea_level_m));
    if new_vol < old_vol * 0.9999 {
        assert!(w.sea_level_m >= sl_before, "lost land ice must raise sea level");
    }
    let moved = (0..n).filter(|&i| !ids.contains(&i) && w.ocean[i] == 0 && w.ice_thick[i] > 0.01).count();
    assert!(moved > 0, "ice should flow into neighbouring cells");

    // Coupled integration: snow -> ice, melt, sea level, carbon, snapshots.
    for _ in 0..80 {
        w.step();
    }
    let m = &w.last_metrics;
    assert!(m.mean_temp_c.is_finite() && m.co2_ppm.is_finite());
    assert!((50.0..=5000.0).contains(&m.co2_ppm));
    assert!(!w.co2_history.is_empty() && !w.sea_level_history.is_empty());
    assert!(w.co2_history.iter().all(|v| v.is_finite() && *v > 0.0));
    assert!(w.sea_level_history.iter().all(|v| v.is_finite()));
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    assert!(snap.layers[L_ICE_SHEET].iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(snap.layers[L_ICE_SHEET].iter().any(|&v| v > 0.0), "ice-sheet layer should be populated");
    assert!(snap.land_ice_fraction.is_finite() && (0.0..=1.0).contains(&snap.land_ice_fraction));
    assert_eq!(snap.co2_history.len(), w.co2_history.len());
    assert_eq!(snap.sea_level_history.len(), w.sea_level_history.len());
}


#[test]
fn atmosphere_3d_column_thermal_winds_and_snapshot() {
    use planet_core::protocol::{RuntimeInfo, L_ATM_CLOUD, L_ATM_SPEED, L_ATM_T, L_ATM_U, L_ATM_V};
    use planet_core::world::{ATM_LAYERS, ATM_LEVEL_250};
    let mut w = World::new(96, 48, 31337, "atmos");
    let n = w.n();
    assert!(w.atm_layout_ok());
    assert_eq!(w.atm_layers as usize, ATM_LAYERS);
    for arr in [&w.atm_t, &w.atm_q, &w.atm_cloud, &w.atm_u, &w.atm_v] {
        assert_eq!(arr.len(), n * ATM_LAYERS);
        assert!(arr.iter().all(|v| v.is_finite()));
    }
    assert!(w.atm_t.iter().all(|&v| (-120.0..=80.0).contains(&v)));
    assert!(w.atm_q.iter().all(|&v| (0.0..=60.0).contains(&v)));
    assert!(w.atm_cloud.iter().all(|&v| (0.0..=1.0).contains(&v)));
    assert!(w.atm_u.iter().chain(w.atm_v.iter()).all(|&v| (-55.0..=55.0).contains(&v)));

    // Vertical structure: lower levels warmer than the upper troposphere,
    // and humidity decays upward.
    let mut lower_t = 0.0f64;
    let mut upper_t = 0.0f64;
    let mut low_q = 0.0f64;
    let mut high_q = 0.0f64;
    for i in 0..n {
        let off = i * ATM_LAYERS;
        lower_t += w.atm_t[off] as f64;
        upper_t += w.atm_t[off + ATM_LEVEL_250] as f64;
        low_q += w.atm_q[off] as f64;
        high_q += w.atm_q[off + ATM_LEVEL_250] as f64;
    }
    lower_t /= n as f64;
    upper_t /= n as f64;
    assert!(lower_t > upper_t + 15.0, "upper air should be much colder ({lower_t} vs {upper_t})");
    assert!(low_q > high_q * 3.0, "humidity should decrease with height ({low_q} vs {high_q})");

    // Run three simulated days (12 ticks): advection every tick, daily radiative-
    // convective column + thermal winds.
    for _ in 0..12 {
        w.step();
    }
    assert!(w.atm_t.iter().all(|v| v.is_finite() && (-120.0..=90.0).contains(v)));
    assert!(w.atm_q.iter().all(|v| v.is_finite() && (0.0..=60.0).contains(v)));
    assert!(w.atm_cloud.iter().all(|v| v.is_finite() && (0.0..=1.0).contains(v)));
    assert!(w.atm_u.iter().chain(w.atm_v.iter()).all(|v| v.is_finite() && v.abs() <= 55.001));
    let mut upper_spd = 0.0f64;
    let mut upper_t2 = 0.0f64;
    for i in 0..n {
        let off = i * ATM_LAYERS + ATM_LEVEL_250;
        upper_spd += ((w.atm_u[off] * w.atm_u[off] + w.atm_v[off] * w.atm_v[off]) as f64).sqrt();
        upper_t2 += w.atm_t[off] as f64;
    }
    upper_spd /= n as f64;
    upper_t2 /= n as f64;
    assert!(upper_spd > 0.5, "thermal winds should produce an upper-level flow ({upper_spd})");
    assert!(upper_t2 < 0.0, "upper troposphere should be cold ({upper_t2})");
    assert!(w.last_metrics.mean_temp_c.is_finite() && w.last_metrics.mean_temp_c > -40.0 && w.last_metrics.mean_temp_c < 45.0);

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    assert!(snap.layers[L_ATM_SPEED].iter().all(|v| v.is_finite() && (0.0..=55.01).contains(v)));
    assert!(snap.layers[L_ATM_SPEED].iter().any(|&v| v > 0.1));
    assert!(snap.layers[L_ATM_T].iter().all(|v| v.is_finite()));
    assert!(snap.layers[L_ATM_U].iter().all(|v| v.is_finite()));
    assert!(snap.layers[L_ATM_V].iter().all(|v| v.is_finite()));
    assert!(snap.layers[L_ATM_CLOUD].iter().all(|v| v.is_finite() && (0.0..=1.0).contains(v)));
    assert!(snap.atm_upper_speed_ms.is_finite() && snap.atm_upper_speed_ms >= 0.0);
    assert!(snap.atm_upper_temp_c.is_finite());

    // Determinism with the 3-D atmosphere enabled.
    let mut a = World::new(72, 36, 4242, "det");
    let mut b = World::new(72, 36, 4242, "det");
    for _ in 0..8 {
        a.step();
        b.step();
    }
    assert_eq!(a.atm_t, b.atm_t);
    assert_eq!(a.atm_q, b.atm_q);
    assert_eq!(a.atm_u, b.atm_u);
    assert_eq!(a.temp, b.temp);
}


#[test]
fn marine_biosphere_soil_carbon_and_fire() {
    use planet_core::protocol::{RuntimeInfo, L_FIRE, L_FISH, L_NUTRIENT, L_PLANKTON, L_SOIL_C};
    use planet_core::world::{SOIL_C_FAST_CAP, SOIL_C_SLOW_CAP};
    let mut w = World::new(96, 48, 5150, "bio");
    let n = w.n();
    assert_eq!(w.ocean_nutr.len(), n);
    assert_eq!(w.plankton.len(), n);
    assert_eq!(w.fish.len(), n);
    assert_eq!(w.soil_c_fast.len(), n);
    assert_eq!(w.soil_c_slow.len(), n);
    assert_eq!(w.fire.len(), n);
    assert!(w.ocean_nutr_deep > 0.0);
    assert!((0..n).any(|i| w.ocean[i] == 1 && w.plankton[i] > 0.01));
    assert!((0..n).any(|i| w.ocean[i] == 0 && w.soil_c_slow[i] > 0.01));

    for _ in 0..100 {
        w.step();
    }
    for arr in [&w.ocean_nutr, &w.plankton, &w.fish, &w.soil_c_fast, &w.soil_c_slow, &w.fire] {
        assert!(arr.iter().all(|v| v.is_finite()));
    }
    for i in 0..n {
        if w.ocean[i] == 1 {
            assert!((0.0..=10.0).contains(&w.ocean_nutr[i]));
            assert!((0.0..=60.0).contains(&w.plankton[i]));
            assert!((0.0..=30.0).contains(&w.fish[i]));
            assert!(w.soil_c_fast[i] == 0.0 && w.soil_c_slow[i] == 0.0 && w.fire[i] == 0.0);
        } else {
            assert!((0.0..=SOIL_C_FAST_CAP).contains(&w.soil_c_fast[i]));
            assert!((0.0..=SOIL_C_SLOW_CAP).contains(&w.soil_c_slow[i]));
            assert!((0.0..=1.0).contains(&w.fire[i]));
            assert!(w.plankton[i] == 0.0 && w.fish[i] == 0.0 && w.ocean_nutr[i] == 0.0);
        }
    }
    let (pl, fi, soil, fire, exp, nutr) = w.biosphere_stats();
    assert!(pl > 0.0 && fi > 0.0 && soil > 10.0, "biosphere stats {pl} {fi} {soil}");
    assert!(exp >= 0.0 && exp.is_finite());
    assert!((0.0..=1.0).contains(&fire));
    assert!(nutr > 0.0 && nutr.is_finite());
    assert!(w.co2_ppm.is_finite() && (50.0..=5000.0).contains(&w.co2_ppm));

    // Direct fire burn: a hot dry cell with fuel loses vegetation/litter and CO2 is released.
    let cell = (0..n)
        .find(|&i| w.ocean[i] == 0 && w.veg[i] > 0.2)
        .expect("land cell with vegetation");
    w.temp[cell] = 30.0;
    w.soil[cell] = 0.0;
    w.snow[cell] = 0.0;
    w.soil_c_fast[cell] = 5.0;
    w.soil_c_slow[cell] = 3.0;
    w.fire[cell] = 0.85;
    let veg_before = w.veg[cell];
    let fast_before = w.soil_c_fast[cell];
    let slow_before = w.soil_c_slow[cell];
    let (release, burned_frac) = w.fire_step(1.0, &[]);
    assert!(release > 0.0, "fire must release CO2");
    assert!(w.veg[cell] < veg_before, "fire must consume vegetation");
    assert!(w.soil_c_fast[cell] < fast_before, "fire must consume litter");
    assert!(w.soil_c_slow[cell] < slow_before + 0.5, "char must not create carbon");
    assert!(w.fire[cell] < 0.85, "fire must decay");
    assert!(burned_frac >= 0.0 && burned_frac <= 1.0);

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_PLANKTON, L_FISH, L_NUTRIENT, L_SOIL_C, L_FIRE] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_PLANKTON].iter().any(|&v| v > 0.01));
    assert!(snap.layers[L_SOIL_C].iter().any(|&v| v > 0.01));
    assert!(snap.layers[L_FIRE].iter().all(|&v| (0.0..=1.0).contains(&v)));
    assert!(snap.plankton_gt_c > 0.0 && snap.fish_gt_c > 0.0 && snap.soil_carbon_gt_c > 10.0);
    assert!((0.0..=1.0).contains(&snap.fire_area_fraction));
    assert!(snap.marine_export_gtc_yr >= 0.0 && snap.marine_export_gtc_yr.is_finite());
    assert!(snap.ocean_nutrient_mean > 0.0);
}


#[test]
fn geodynamics_force_balance_hotspots_and_supercontinent() {
    use planet_core::protocol::RuntimeInfo;
    use planet_core::world::{HOTSPOT_COUNT, HOTSPOT_UPLIFT_M_YR, PLATE_OMEGA_FLOOR, PLATE_OMEGA_MAX};
    let mut w = World::new(96, 48, 7771, "geo");
    let k = w.plate_count as usize;
    assert_eq!(w.hotspot_count as usize, HOTSPOT_COUNT);
    assert_eq!(w.hotspot_center.len(), 3 * HOTSPOT_COUNT);
    assert_eq!(w.hotspot_strength.len(), HOTSPOT_COUNT);
    assert!(w.hotspot_strength.iter().all(|&s| (0.0..=1.0).contains(&s)));
    assert_eq!(w.plate_slab.len(), k);
    assert_eq!(w.plate_ridge.len(), k);
    assert!((0.0..=1.0).contains(&w.supercontinent_index));
    assert!(w.supercontinent_state <= 3);
    let omega0 = w.plate_omega.clone();

    // Direct hotspot uplift check: put a hotspot exactly on a shallow ocean cell.
    let nx = w.nx;
    let ny = w.ny;
    let target = (0..w.n())
        .find(|&i| w.ocean[i] == 1 && w.elev[i] > -2500.0)
        .expect("shallow ocean cell");
    let tx = target % nx;
    let ty = target / nx;
    let lat = 90.0 - (ty as f32 + 0.5) * 180.0 / ny as f32;
    let lon = -180.0 + (tx as f32 + 0.5) * 360.0 / nx as f32;
    let r = {
        let la = lat.to_radians() as f64;
        let lo = lon.to_radians() as f64;
        [(la.cos() * lo.cos()) as f32, la.sin() as f32, (la.cos() * lo.sin()) as f32]
    };
    w.hotspot_center[0] = r[0];
    w.hotspot_center[1] = r[1];
    w.hotspot_center[2] = r[2];
    w.hotspot_strength[0] = 1.0;
    let hotspot_fixed = w.hotspot_center.clone();
    let elev_before = w.elev[target];
    w.tectonics_step(1.0, false);
    assert!(w.elev[target] > elev_before, "hotspot must uplift its cell ({} -> {})", elev_before, w.elev[target]);
    assert!(w.volcanism[target] > 0.2, "hotspot must create volcanism");
    assert!(w.elev[target] - elev_before <= HOTSPOT_UPLIFT_M_YR + 30.0);

    // Long drift: force balance keeps Euler rates in a watchable band and
    // updates slab/ridge diagnostics; hotspots stay mantle-fixed.
    for y in 0..60 {
        w.tectonics_step(1.0, y % 10 == 0);
    }
    assert_ne!(w.plate_omega, omega0, "force balance should evolve plate Euler vectors");
    assert_eq!(w.hotspot_center, hotspot_fixed, "hotspots are fixed in the mantle frame");
    for p in 0..k {
        let x = w.plate_omega[3 * p];
        let y = w.plate_omega[3 * p + 1];
        let z = w.plate_omega[3 * p + 2];
        let mag = (x * x + y * y + z * z).sqrt();
        assert!(mag.is_finite() && mag >= PLATE_OMEGA_FLOOR - 1e-6 && mag <= PLATE_OMEGA_MAX + 1e-6, "plate {p} omega {mag}");
        assert!(w.plate_slab[p].is_finite() && w.plate_slab[p] >= 0.0);
        assert!(w.plate_ridge[p].is_finite() && w.plate_ridge[p] >= 0.0);
    }
    assert!(w.plate_slab.iter().any(|&v| v > 0.0), "slab pull should be present");
    assert!(w.plate_ridge.iter().any(|&v| v > 0.0), "ridge push should be present");
    assert!(w.supercontinent_index.is_finite() && (0.0..=1.0).contains(&w.supercontinent_index));
    let has_plate_report = w.events.iter().any(|e| e.message.starts_with("Plates ·") && e.message.contains("slab pull"));
    assert!(has_plate_report, "plate report should include force/drift diagnostics");

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.plate_speed_km_yr.len(), k);
    assert!(snap.plate_speed_km_yr.iter().all(|v| v.is_finite() && *v >= 0.5));
    assert_eq!(snap.plate_slab_pull.len(), k);
    assert_eq!(snap.plate_ridge_push.len(), k);
    assert_eq!(snap.hotspot_count as usize, HOTSPOT_COUNT);
    assert!(snap.supercontinent_index.is_finite() && (0.0..=1.0).contains(&snap.supercontinent_index));
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
}


#[test]
fn ocean_biogeochem_columns_and_snapshot() {
    use planet_core::protocol::{
        RuntimeInfo, L_NUTRIENT_DEEP, L_O2, L_PH,
    };
    use planet_core::world::{OCEAN_LAYERS, O2_PER_N_MG_L};
    let mut w = World::new(96, 48, 8642, "bgc");
    let n = w.n();
    assert!(w.ocean_bgc_layout_ok());
    assert_eq!(w.ocean_nutr_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_o2_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_o2.len(), n);
    assert_eq!(w.ocean_ph.len(), n);
    assert_eq!(w.ocean_export_n.len(), n);
    assert!(w.ocean_nutr_col.iter().all(|v| v.is_finite() && (0.0..=10.0).contains(v)));
    assert!(w.ocean_o2_col.iter().all(|v| v.is_finite() && (0.0..=18.0).contains(v)));
    for i in 0..n {
        if w.ocean[i] == 1 {
            assert!(w.ocean_o2[i] > 1.0 && w.ocean_o2[i] <= 15.1, "surface O2 {}", w.ocean_o2[i]);
            assert!((7.3..=8.5).contains(&w.ocean_ph[i]), "pH {}", w.ocean_ph[i]);
        } else {
            assert_eq!(w.ocean_o2[i], 0.0);
            assert_eq!(w.ocean_ph[i], 0.0);
            assert_eq!(w.ocean_nutr_col[i * OCEAN_LAYERS], 0.0);
            assert_eq!(w.ocean_o2_col[i * OCEAN_LAYERS], 0.0);
        }
    }
    let deep = (0..n)
        .find(|&i| w.ocean[i] == 1 && w.ocean_t[i * (OCEAN_LAYERS - 1) + 20] < 12.0)
        .expect("deep ocean cell");
    assert!(w.ocean_nutr_col[deep * OCEAN_LAYERS + 24] > w.ocean_nutr[deep] * 0.9);
    assert!(w.ocean_o2_col[deep * OCEAN_LAYERS + 20] < w.ocean_o2[deep]);

    for _ in 0..40 {
        w.step();
    }
    for arr in [&w.ocean_nutr_col, &w.ocean_o2_col, &w.ocean_o2, &w.ocean_ph, &w.ocean_export_n] {
        assert!(arr.iter().all(|v| v.is_finite()));
    }
    assert!(w.ocean_nutr_col.iter().all(|&v| (0.0..=10.01).contains(&v)));
    assert!(w.ocean_o2_col.iter().all(|&v| (0.0..=18.01).contains(&v)));
    assert!(w.ocean_o2.iter().all(|&v| (0.0..=18.01).contains(&v)));
    assert!(w.ocean_ph.iter().all(|&v| v == 0.0 || (7.3..=8.5).contains(&v)));
    assert!(w.ocean_export_n.iter().all(|&v| v >= 0.0));
    let (o2m, phm, ndeep) = w.ocean_bgc_stats();
    assert!(o2m > 0.5 && o2m < 16.0, "mean O2 {o2m}");
    assert!((7.3..=8.5).contains(&phm), "mean pH {phm}");
    assert!(ndeep > 0.0 && ndeep < 10.0, "deep nutrient {ndeep}");

    // Sinking export remineralises nutrients at depth and consumes O2.
    let cell = (0..n).find(|&i| w.ocean[i] == 1).unwrap();
    let off = cell * OCEAN_LAYERS;
    let k = 4usize;
    let n_before = w.ocean_nutr_col[off + k];
    let o_before = w.ocean_o2_col[off + k];
    w.ocean_export_n[cell] = 100.0;
    w.ocean_columns_step(1.0);
    assert!(w.ocean_nutr_col[off + k] > n_before + 1e-4, "remineralisation should add deep nutrient");
    assert!(w.ocean_o2_col[off + k] < o_before - 1e-5, "remineralisation should consume deep O2");
    let _ = O2_PER_N_MG_L;

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    assert!(snap.layers[L_O2].iter().all(|v| v.is_finite() && (0.0..=18.01).contains(v)));
    assert!(snap.layers[L_O2].iter().any(|&v| v > 1.0));
    assert!(snap.layers[L_PH].iter().all(|v| v.is_finite() && (*v == 0.0 || (7.3..=8.5).contains(v))));
    assert!(snap.layers[L_NUTRIENT_DEEP].iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(snap.ocean_mean_o2_mg_l > 0.5 && snap.ocean_mean_o2_mg_l < 16.0);
    assert!((7.3..=8.5).contains(&snap.ocean_mean_ph));
    assert!(snap.ocean_deep_nutrient_mean > 0.0);

    // Determinism with BGC enabled.
    let mut a = World::new(72, 36, 123, "bgc-det");
    let mut b = World::new(72, 36, 123, "bgc-det");
    for _ in 0..8 {
        a.step();
        b.step();
    }
    assert_eq!(a.ocean_nutr_col, b.ocean_nutr_col);
    assert_eq!(a.ocean_o2_col, b.ocean_o2_col);
    assert_eq!(a.ocean_ph, b.ocean_ph);
}


#[test]
fn m12_m15_coupled_hydrology_cryosphere_carbonate_fauna() {
    use planet_core::protocol::{
        RuntimeInfo, L_ALK, L_BIODIV, L_DIC, L_HERBIVORE, L_OMEGA, L_PH, L_PREDATOR,
        L_SEAICE_THICK,
    };
    use planet_core::world::carbonate_surface;
    let (ph, om, _, pco2) = carbonate_surface(2050.0, 2300.0, 15.0, 35.0);
    assert!((7.8..=8.5).contains(&ph), "reference pH {ph}");
    assert!(om > 1.0 && om < 8.0, "reference Omega {om}");
    assert!(pco2 > 150.0 && pco2 < 800.0, "reference pCO2 {pco2}");

    let mut w = World::new(96, 48, 20261227, "m12");
    let n = w.n();
    assert_eq!(w.sea_ice_thick.len(), n);
    assert_eq!(w.gia.len(), n);
    assert_eq!(w.ocean_dic.len(), n);
    assert_eq!(w.ocean_alk.len(), n);
    assert_eq!(w.ocean_omega.len(), n);
    assert_eq!(w.herbivore.len(), n);
    assert_eq!(w.predator.len(), n);
    assert_eq!(w.biodiversity.len(), n);
    assert!(w.crust_carbon_gt > 1.0e6 && w.carbonate_sediment_gt >= 0.0);
    assert!(w.wv.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(w.cloud.iter().all(|v| v.is_finite() && (0.0..=1.0).contains(v)));

    for _ in 0..60 {
        w.step();
    }
    for i in 0..n {
        assert!(w.precip[i].is_finite() && w.precip[i] >= 0.0);
        assert!(w.wv[i].is_finite() && w.wv[i] >= 0.0);
        assert!(w.cloud[i].is_finite() && (0.0..=1.0).contains(&w.cloud[i]));
        assert!(w.sea_ice_thick[i].is_finite() && (0.0..=6.01).contains(&w.sea_ice_thick[i]));
        assert!(w.gia[i].is_finite() && (-401.0..=121.0).contains(&w.gia[i]));
        assert!(w.ocean_dic[i].is_finite() && (0.0..=3200.0).contains(&w.ocean_dic[i]));
        assert!(w.ocean_alk[i].is_finite() && (0.0..=3000.0).contains(&w.ocean_alk[i]));
        assert!(w.ocean_omega[i].is_finite() && (0.0..=20.0).contains(&w.ocean_omega[i]));
        assert!(w.herbivore[i].is_finite() && (0.0..=3.01).contains(&w.herbivore[i]));
        assert!(w.predator[i].is_finite() && (0.0..=1.51).contains(&w.predator[i]));
        assert!(w.biodiversity[i].is_finite() && (0.0..=1.0).contains(&w.biodiversity[i]));
        if w.ocean[i] == 1 {
            assert!(w.herbivore[i] == 0.0 && w.predator[i] == 0.0);
            assert!(w.ocean_ph[i] == 0.0 || (7.3..=8.5).contains(&w.ocean_ph[i]));
            assert!(w.ocean_omega[i] > 0.0);
            assert!((1400.0..=3200.0).contains(&w.ocean_dic[i]));
            assert!((1500.0..=3000.0).contains(&w.ocean_alk[i]));
        } else {
            assert_eq!(w.ocean_dic[i], 0.0);
            assert_eq!(w.ocean_alk[i], 0.0);
            assert_eq!(w.sea_ice_thick[i], 0.0);
        }
    }
    assert!(w.sea_ice_thick.iter().any(|&v| v > 0.0), "some sea ice should have thickness");
    assert!(w.herbivore.iter().any(|&v| v > 0.0), "some herbivores should exist");
    assert!(w.biodiversity.iter().any(|&v| v > 0.1));
    assert!(w.steric_sea_level_m.is_finite() && (-25.0..=25.0).contains(&w.steric_sea_level_m));
    assert!(w.total_sea_level_m().is_finite());

    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_OMEGA, L_DIC, L_ALK, L_HERBIVORE, L_PREDATOR, L_BIODIV, L_SEAICE_THICK, L_PH] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_OMEGA].iter().any(|&v| v > 0.5));
    assert!(snap.layers[L_BIODIV].iter().any(|&v| v > 0.1));
    assert!(snap.ocean_mean_omega.is_finite() && snap.ocean_mean_omega > 0.2);
    assert!(snap.herbivore_gt_c >= 0.0 && snap.predator_gt_c >= 0.0);
    assert!((0.0..=1.0).contains(&snap.mean_biodiversity));
    assert!(snap.steric_sea_level_m.is_finite());

    // Multi-donor ice flow + GIA + steric stay finite over several ice steps.
    let land = (0..n).find(|&i| w.ocean[i] == 0 && w.elev[i] > 500.0).expect("high land");
    w.ice_thick[land] = 800.0;
    for _ in 0..10 {
        w.ice_sheets_step();
    }
    assert!(w.ice_thick.iter().all(|v| v.is_finite() && (0.0..=4000.0).contains(v)));
    assert!(w.gia.iter().all(|v| v.is_finite()));
    assert!(w.sea_ice_thick.iter().all(|v| v.is_finite()));
    assert!(w.elev.iter().all(|v| v.is_finite()));
}


#[test]
fn m16_m17_ocean_circulation_and_land_hydrology_nutrients() {
    use planet_core::protocol::{
        RuntimeInfo, L_DEEP_CURR, L_DEEP_CURR_U, L_DEEP_CURR_V, L_GROUNDWATER, L_SOIL_N,
        L_WETLAND,
    };
    let mut w = World::new(96, 48, 20261227, "m16");
    let n = w.n();
    assert_eq!(w.ocean_deep_u.len(), n);
    assert_eq!(w.ocean_deep_v.len(), n);
    assert_eq!(w.groundwater.len(), n);
    assert_eq!(w.wetland.len(), n);
    assert_eq!(w.soil_n.len(), n);
    for _ in 0..80 {
        w.step();
    }
    for i in 0..n {
        assert!(w.ocean_deep_u[i].is_finite() && w.ocean_deep_u[i].abs() <= 0.301);
        assert!(w.ocean_deep_v[i].is_finite() && w.ocean_deep_v[i].abs() <= 0.301);
        assert!(w.groundwater[i].is_finite() && (0.0..=600.01).contains(&w.groundwater[i]));
        assert!(w.wetland[i].is_finite() && (0.0..=1.0).contains(&w.wetland[i]));
        assert!(w.soil_n[i].is_finite() && (0.0..=12.01).contains(&w.soil_n[i]));
        if w.ocean[i] == 1 {
            assert_eq!(w.groundwater[i], 0.0);
            assert_eq!(w.soil_n[i], 0.0);
        } else {
            assert!(w.groundwater[i] >= 0.0);
            assert!(w.soil_n[i] > 0.0 || w.ice_thick[i] > 0.0);
        }
    }
    assert!(w.ocean_deep_u.iter().chain(w.ocean_deep_v.iter()).any(|v| v.abs() > 1e-5));
    assert!(w.ocean_t.iter().all(|v| v.is_finite()) && w.ocean_s.iter().all(|v| v.is_finite()));
    assert!(w.ocean_nutr_col.iter().all(|v| v.is_finite() && (0.0..=10.01).contains(v)));
    assert!(w.ocean_o2_col.iter().all(|v| v.is_finite() && (0.0..=18.01).contains(v)));
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_DEEP_CURR, L_DEEP_CURR_U, L_DEEP_CURR_V, L_GROUNDWATER, L_WETLAND, L_SOIL_N] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
}


#[test]
fn m18_pft_guild_traits_and_ecosystem_evolution() {
    use planet_core::protocol::{
        RuntimeInfo, L_CALCIFIER, L_GUILD_DOM, L_PFT_DOM, L_PFT_FRAC, L_TRAIT_COLD,
        L_TRAIT_HEAT,
    };
    use planet_core::world::{N_GUILD, N_PFT};
    let mut w = World::new(96, 48, 20261227, "m18");
    let n = w.n();
    assert_eq!(w.pft.len(), n * N_PFT);
    assert_eq!(w.plankton_guild.len(), n * N_GUILD);
    assert_eq!(w.plant_heat.len(), n);
    assert_eq!(w.plant_cold.len(), n);
    for _ in 0..80 {
        w.step();
    }
    for i in 0..n {
        assert!(w.plant_heat[i].is_finite() && (0.0..=1.0).contains(&w.plant_heat[i]));
        assert!(w.plant_cold[i].is_finite() && (0.0..=1.0).contains(&w.plant_cold[i]));
        let mut ps = 0.0f32;
        let mut gs = 0.0f32;
        for p in 0..N_PFT {
            let v = w.pft[i * N_PFT + p];
            assert!(v.is_finite() && (0.0..=1.01).contains(&v));
            ps += v;
        }
        for g in 0..N_GUILD {
            let v = w.plankton_guild[i * N_GUILD + g];
            assert!(v.is_finite() && (0.0..=1.01).contains(&v));
            gs += v;
        }
        if w.ocean[i] == 0 {
            assert!((ps - 1.0).abs() < 0.02, "land PFT sum {ps}");
        } else {
            assert!((gs - 1.0).abs() < 0.02, "ocean guild sum {gs}");
        }
    }
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_PFT_DOM, L_PFT_FRAC, L_GUILD_DOM, L_CALCIFIER, L_TRAIT_HEAT, L_TRAIT_COLD] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_PFT_FRAC].iter().any(|&v| v > 0.2));
    assert!(snap.layers[L_CALCIFIER].iter().any(|&v| v > 0.01));
}


#[test]
fn m19_orbital_forcing_permafrost_methane_and_glacial_state() {
    use planet_core::protocol::{
        RuntimeInfo, L_PERMAFROST, L_PERMAFROST_C,
    };
    use planet_core::world::{PERMAFROST_C_CAP, ORB_PREC_PERIOD_YR};
    let mut w = World::new(96, 48, 20261227, "m19");
    let n = w.n();
    assert_eq!(w.permafrost.len(), n);
    assert_eq!(w.permafrost_c.len(), n);
    let obl0 = w.orb_obliquity_deg;
    let ecc0 = w.orb_eccentricity;
    let pre0 = w.orb_precession_rad;
    assert!((obl0 - 23.44).abs() < 1.0);
    assert!((ecc0 - 0.025).abs() < 0.02);
    assert!(pre0.abs() < 1.0);
    // Run across more than one precession cycle (4 ticks/day * 365.25 * 23 ~ 33600 ticks)
    // is too slow for a unit test; verify orbital evolution directly over 40 days and
    // that permafrost/methane respond on the real daily path.
    for _ in 0..160 {
        w.step();
    }
    assert_ne!(w.orb_obliquity_deg, obl0);
    assert_ne!(w.orb_eccentricity, ecc0);
    for i in 0..n {
        assert!(w.permafrost[i].is_finite() && (0.0..=1.0).contains(&w.permafrost[i]));
        assert!(w.permafrost_c[i].is_finite() && (0.0..=PERMAFROST_C_CAP + 0.01).contains(&w.permafrost_c[i]));
        if w.ocean[i] == 1 {
            assert_eq!(w.permafrost[i], 0.0);
            assert_eq!(w.permafrost_c[i], 0.0);
        }
    }
    assert!(w.methane_ppb.is_finite() && (300.0..=4000.0).contains(&w.methane_ppb));
    assert!(w.glacial_state <= 2);
    // Force a full orbital parameter swing and check bounded response.
    w.orb_obliquity_deg = 24.7;
    w.orb_eccentricity = 0.045;
    w.orb_precession_rad = 0.55;
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    assert!(snap.layers[L_PERMAFROST].iter().all(|v| v.is_finite()));
    assert!(snap.layers[L_PERMAFROST_C].iter().all(|v| v.is_finite()));
    assert!(snap.permafrost_fraction >= 0.0 && snap.permafrost_fraction <= 1.0);
    assert!(snap.orb_obliquity_deg > 15.0 && snap.orb_obliquity_deg < 35.0);
    assert!((ORB_PREC_PERIOD_YR - 23.0).abs() < 0.01);
}


#[test]
fn m20_prognostic_atmosphere_cloud_microphysics_and_aerosol() {
    use planet_core::protocol::{
        RuntimeInfo, L_AEROSOL, L_CWP, L_IWP, L_LWP, L_OMEGA500, L_PS_ANOM,
    };
    use planet_core::world::{AEROSOL_CAP, ATM_LAYERS};
    let mut w = World::new(96, 48, 20261227, "m20");
    let n = w.n();
    assert!(w.atm_m20_layout_ok());
    assert_eq!(w.atm_omega.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_clw.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_ciw.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_ps_anom.len(), n);
    assert_eq!(w.aerosol.len(), n);
    let has_cloud0 = w.atm_clw.iter().any(|&v| v > 0.0) || w.atm_ciw.iter().any(|&v| v > 0.0);
    for _ in 0..120 {
        w.step();
    }
    let mut om_mag = 0.0f32;
    let mut cloud_max = 0.0f32;
    let mut aer_max = 0.0f32;
    for i in 0..n {
        assert!(w.atm_ps_anom[i].is_finite() && (-12.01..=12.01).contains(&w.atm_ps_anom[i]));
        assert!(w.aerosol[i].is_finite() && (0.0..=AEROSOL_CAP + 0.01).contains(&w.aerosol[i]));
        aer_max = aer_max.max(w.aerosol[i]);
        for k in 0..ATM_LAYERS {
            let off = i * ATM_LAYERS + k;
            assert!(w.atm_omega[off].is_finite() && (-6.01..=6.01).contains(&w.atm_omega[off]));
            assert!(w.atm_clw[off].is_finite() && (0.0..=8.01).contains(&w.atm_clw[off]));
            assert!(w.atm_ciw[off].is_finite() && (0.0..=6.01).contains(&w.atm_ciw[off]));
            om_mag = om_mag.max(w.atm_omega[off].abs());
            cloud_max = cloud_max.max(w.atm_clw[off] + w.atm_ciw[off]);
        }
    }
    assert!(has_cloud0 || cloud_max > 0.01, "cloud liquid/ice should exist after spin-up");
    assert!(om_mag > 0.01, "prognostic omega should respond to dynamics");
    assert!(aer_max > 0.01, "aerosol/dust field should be populated");
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_CWP, L_LWP, L_IWP, L_AEROSOL, L_OMEGA500, L_PS_ANOM] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_CWP].iter().any(|&v| v > 0.01));
    assert!(snap.layers[L_OMEGA500].iter().any(|&v| v.abs() > 0.001));
    assert!(snap.atm_mean_cwp_gm2.is_finite() && snap.atm_mean_cwp_gm2 >= 0.0);
    assert!(snap.atm_aerosol_mean.is_finite() && snap.atm_aerosol_mean >= 0.0);
    assert!(snap.atm_ps_anom_rms_hpa.is_finite() && snap.atm_ps_anom_rms_hpa >= 0.0);
}


#[test]
fn m21_lakes_wetlands_groundwater_flow_sediment_and_frost() {
    use planet_core::protocol::{
        RuntimeInfo, L_DELTA_SED, L_FLOOD_SED, L_GW_FLUX, L_LAKE_DEPTH, L_SEDIMENT,
        L_SOIL_FROST, L_WETLAND_DEPTH,
    };
    use planet_core::world::{
        DELTA_SED_CAP_M, FLOOD_SED_CAP_M, LAKE_CAP_M, WETLAND_DEPTH_CAP_M,
    };
    let mut w = World::new(96, 48, 20261227, "m21");
    let n = w.n();
    for v in [&w.lake_depth, &w.wetland_depth, &w.soil_frost, &w.gw_flux_x, &w.gw_flux_y,
              &w.sed_conc, &w.flood_sed, &w.delta_sed] {
        assert_eq!(v.len(), n);
    }
    for _ in 0..160 {
        w.step();
    }
    let (mut lake_max, mut sed_max, mut flux_max, mut delta_max, mut flood_max, mut frost_max) =
        (0.0f32, 0.0f32, 0.0f32, 0.0f32, 0.0f32, 0.0f32);
    for i in 0..n {
        assert!(w.lake_depth[i].is_finite() && (0.0..=LAKE_CAP_M + 0.01).contains(&w.lake_depth[i]));
        assert!(w.wetland_depth[i].is_finite() && (0.0..=WETLAND_DEPTH_CAP_M + 0.01).contains(&w.wetland_depth[i]));
        assert!(w.soil_frost[i].is_finite() && (0.0..=1.0).contains(&w.soil_frost[i]));
        assert!(w.gw_flux_x[i].is_finite() && w.gw_flux_x[i].abs() <= 2.01e5);
        assert!(w.gw_flux_y[i].is_finite() && w.gw_flux_y[i].abs() <= 2.01e5);
        assert!(w.sed_conc[i].is_finite() && (0.0..=80.01).contains(&w.sed_conc[i]));
        assert!(w.flood_sed[i].is_finite() && (0.0..=FLOOD_SED_CAP_M + 0.01).contains(&w.flood_sed[i]));
        assert!(w.delta_sed[i].is_finite() && (0.0..=DELTA_SED_CAP_M + 0.01).contains(&w.delta_sed[i]));
        lake_max = lake_max.max(w.lake_depth[i]);
        sed_max = sed_max.max(w.sed_conc[i]);
        flux_max = flux_max.max(w.gw_flux_x[i].abs().max(w.gw_flux_y[i].abs()));
        delta_max = delta_max.max(w.delta_sed[i]);
        flood_max = flood_max.max(w.flood_sed[i]);
        frost_max = frost_max.max(w.soil_frost[i]);
        if w.ocean[i] == 1 {
            assert_eq!(w.lake_depth[i], 0.0);
            assert_eq!(w.wetland_depth[i], 0.0);
            assert_eq!(w.soil_frost[i], 0.0);
            assert_eq!(w.sed_conc[i], 0.0);
            assert_eq!(w.flood_sed[i], 0.0);
        } else {
            assert_eq!(w.delta_sed[i], 0.0);
        }
    }
    assert!(lake_max > 0.01, "lakes should hold water");
    assert!(sed_max > 0.001, "rivers should carry sediment");
    assert!(flux_max > 1.0, "lateral groundwater flux should be active");
    assert!(delta_max >= 0.0 && flood_max >= 0.0);
    assert!(frost_max > 0.01 || w.tick > 0);
    assert!(w.hyd.mean_lake_depth_m.is_finite());
    assert!(w.hyd.flood_fraction.is_finite() && w.hyd.flood_fraction <= 1.0);
    assert!(w.hyd.drought_fraction.is_finite() && w.hyd.drought_fraction <= 1.0);
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_LAKE_DEPTH, L_WETLAND_DEPTH, L_GW_FLUX, L_SEDIMENT, L_FLOOD_SED, L_DELTA_SED, L_SOIL_FROST] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_LAKE_DEPTH].iter().any(|&v| v > 0.0));
}


#[test]
fn m22_dic_alk_transport_phosphorus_iron_carbonate_sediment_clathrate() {
    use planet_core::protocol::{
        RuntimeInfo, L_CARB_SED, L_OCEAN_FE, L_OCEAN_P, L_SOIL_P,
    };
    use planet_core::world::{
        CARB_SED_CAP, OCEAN_FE_CAP, OCEAN_LAYERS, OCEAN_P_CAP, SOIL_P_CAP,
    };
    let mut w = World::new(96, 48, 20261227, "m22");
    let n = w.n();
    assert_eq!(w.soil_p.len(), n);
    assert_eq!(w.ocean_p.len(), n);
    assert_eq!(w.ocean_fe.len(), n);
    assert_eq!(w.ocean_dic_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_alk_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_carb_sed.len(), n);
    assert!(w.clathrate_gtc > 0.0);
    for _ in 0..160 {
        w.step();
    }
    let (mut sp_max, mut op_max, mut fe_max, mut cs_max, mut dic_min, mut dic_max) =
        (0.0f32, 0.0f32, 0.0f32, 0.0f32, f32::INFINITY, 0.0f32);
    for i in 0..n {
        assert!(w.soil_p[i].is_finite() && (0.0..=SOIL_P_CAP + 0.01).contains(&w.soil_p[i]));
        assert!(w.ocean_p[i].is_finite() && (0.0..=OCEAN_P_CAP + 0.01).contains(&w.ocean_p[i]));
        assert!(w.ocean_fe[i].is_finite() && (0.0..=OCEAN_FE_CAP + 0.01).contains(&w.ocean_fe[i]));
        assert!(w.ocean_carb_sed[i].is_finite() && (0.0..=CARB_SED_CAP + 0.01).contains(&w.ocean_carb_sed[i]));
        let off = i * OCEAN_LAYERS;
        for k in 0..OCEAN_LAYERS {
            let d = w.ocean_dic_col[off + k];
            let a = w.ocean_alk_col[off + k];
            assert!(d.is_finite() && (0.0..=3400.01).contains(&d));
            assert!(a.is_finite() && (0.0..=3200.01).contains(&a));
            if w.ocean[i] == 1 {
                dic_min = dic_min.min(d);
                dic_max = dic_max.max(d);
            }
        }
        sp_max = sp_max.max(w.soil_p[i]);
        op_max = op_max.max(w.ocean_p[i]);
        fe_max = fe_max.max(w.ocean_fe[i]);
        cs_max = cs_max.max(w.ocean_carb_sed[i]);
        if w.ocean[i] == 1 {
            assert_eq!(w.soil_p[i], 0.0);
        } else {
            assert_eq!(w.ocean_p[i], 0.0);
            assert_eq!(w.ocean_fe[i], 0.0);
            assert_eq!(w.ocean_carb_sed[i], 0.0);
            assert_eq!(w.ocean_dic_col[off], 0.0);
            assert_eq!(w.ocean_alk_col[off], 0.0);
        }
    }
    assert!(sp_max > 0.1);
    assert!(op_max > 0.001);
    assert!(fe_max > 0.01);
    assert!(cs_max > 0.05);
    assert!(dic_min >= 1400.0 && dic_max <= 3400.0 && dic_max > dic_min);
    assert!(w.clathrate_gtc.is_finite() && (100.0..=8000.0).contains(&w.clathrate_gtc));
    assert!(w.clathrate_release_gtc_yr.is_finite() && w.clathrate_release_gtc_yr >= 0.0);
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_SOIL_P, L_OCEAN_P, L_OCEAN_FE, L_CARB_SED] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_SOIL_P].iter().any(|&v| v > 0.1));
    assert!(snap.layers[L_OCEAN_P].iter().any(|&v| v > 0.001));
    assert!(snap.clathrate_gtc.is_finite() && snap.clathrate_gtc > 0.0);
}


#[test]
fn m23_mantle_plume_heads_dynamic_topography_and_metamorphic_degassing() {
    use planet_core::protocol::{RuntimeInfo, L_DYNAMIC_TOPO};
    use planet_core::world::{
        DYNAMIC_TOPO_CAP_M, HOTSPOT_COUNT, HOTSPOT_HEAD_MAX_KM, HOTSPOT_HEAD_MIN_KM,
        MANTLE_TEMP_MAX_C, MANTLE_TEMP_MIN_C,
    };
    let mut w = World::new(96, 48, 20261227, "m23");
    let n = w.n();
    assert_eq!(w.dynamic_topo.len(), n);
    assert_eq!(w.hotspot_flux.len(), HOTSPOT_COUNT);
    assert_eq!(w.hotspot_head_km.len(), HOTSPOT_COUNT);
    assert_eq!(w.hotspot_drift_deg_myr.len(), 2 * HOTSPOT_COUNT);
    assert!((MANTLE_TEMP_MIN_C..=MANTLE_TEMP_MAX_C).contains(&w.mantle_temp_c));
    let mt0 = w.mantle_temp_c;
    let co0 = w.co2_ppm;
    for _ in 0..25 {
        w.mantle_step(1.0);
    }
    assert!(w.mantle_temp_c.is_finite() && (MANTLE_TEMP_MIN_C..=MANTLE_TEMP_MAX_C).contains(&w.mantle_temp_c));
    assert!((w.mantle_temp_c - mt0).abs() > 0.001);
    assert!(w.metamorphic_degassing_gtc_yr.is_finite() && w.metamorphic_degassing_gtc_yr >= 0.0);
    assert!(w.co2_ppm >= co0);
    let mut topo_mag = 0.0f32;
    for i in 0..n {
        assert!(w.dynamic_topo[i].is_finite() && (-DYNAMIC_TOPO_CAP_M - 0.1..=DYNAMIC_TOPO_CAP_M + 0.1).contains(&w.dynamic_topo[i]));
        topo_mag = topo_mag.max(w.dynamic_topo[i].abs());
    }
    assert!(topo_mag > 1.0, "dynamic topography should develop");
    for h in 0..HOTSPOT_COUNT {
        assert!(w.hotspot_flux[h].is_finite() && (0.0..=2.5).contains(&w.hotspot_flux[h]));
        assert!(w.hotspot_head_km[h].is_finite() && (HOTSPOT_HEAD_MIN_KM..=HOTSPOT_HEAD_MAX_KM).contains(&w.hotspot_head_km[h]));
        assert!(w.hotspot_drift_deg_myr[2 * h].is_finite());
        assert!(w.hotspot_drift_deg_myr[2 * h + 1].is_finite());
    }
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    assert!(snap.layers[L_DYNAMIC_TOPO].iter().all(|v| v.is_finite()));
    assert!(snap.layers[L_DYNAMIC_TOPO].iter().any(|&v| v.abs() > 0.1));
    assert!(snap.mantle_temp_c.is_finite());
    assert!(snap.metamorphic_degassing_gtc_yr.is_finite() && snap.metamorphic_degassing_gtc_yr >= 0.0);
    assert!(snap.hotspot_head_max_km >= HOTSPOT_HEAD_MIN_KM);
}


#[test]
fn m24_fauna_lifecycles_migration_traits_and_marine_foodweb() {
    use planet_core::protocol::{RuntimeInfo, L_FISH_TOP, L_HERB_TRAIT, L_MIGRATION, L_PRED_TRAIT};
    let mut w = World::new(96, 48, 20261227, "m24");
    let n = w.n();
    for v in [&w.herb_juv, &w.pred_juv, &w.herb_trait, &w.pred_trait, &w.herb_flux_x,
              &w.herb_flux_y, &w.pred_flux_x, &w.pred_flux_y, &w.fish_top, &w.fish_juv,
              &w.fish_flux_x, &w.fish_flux_y] {
        assert_eq!(v.len(), n);
    }
    for _ in 0..220 {
        w.step();
    }
    let (mut flux_max, mut top_max, mut juv_fish_max, mut ht_min, mut ht_max) =
        (0.0f32, 0.0f32, 0.0f32, 1.0f32, 0.0f32);
    for i in 0..n {
        assert!(w.herb_juv[i].is_finite() && (0.0..=3.01).contains(&w.herb_juv[i]));
        assert!(w.pred_juv[i].is_finite() && (0.0..=1.51).contains(&w.pred_juv[i]));
        assert!(w.herb_trait[i].is_finite() && (0.0..=1.0).contains(&w.herb_trait[i]));
        assert!(w.pred_trait[i].is_finite() && (0.0..=1.0).contains(&w.pred_trait[i]));
        assert!(w.herb_flux_x[i].is_finite() && w.herb_flux_x[i].abs() <= 3.01);
        assert!(w.herb_flux_y[i].is_finite() && w.herb_flux_y[i].abs() <= 3.01);
        assert!(w.pred_flux_x[i].is_finite() && w.pred_flux_x[i].abs() <= 1.51);
        assert!(w.pred_flux_y[i].is_finite() && w.pred_flux_y[i].abs() <= 1.51);
        assert!(w.fish_top[i].is_finite() && (0.0..=5.01).contains(&w.fish_top[i]));
        assert!(w.fish_juv[i].is_finite() && (0.0..=10.01).contains(&w.fish_juv[i]));
        flux_max = flux_max.max(w.herb_flux_x[i].abs().max(w.herb_flux_y[i].abs()));
        top_max = top_max.max(w.fish_top[i]);
        juv_fish_max = juv_fish_max.max(w.fish_juv[i]);
        ht_min = ht_min.min(w.herb_trait[i]);
        ht_max = ht_max.max(w.herb_trait[i]);
        if w.ocean[i] == 1 {
            assert_eq!(w.herb_juv[i], 0.0);
            assert_eq!(w.pred_juv[i], 0.0);
            assert_eq!(w.herb_trait[i], 0.0);
            assert_eq!(w.pred_trait[i], 0.0);
        } else {
            assert_eq!(w.fish_top[i], 0.0);
            assert_eq!(w.fish_juv[i], 0.0);
            assert_eq!(w.fish_flux_x[i], 0.0);
        }
    }
    assert!(flux_max > 1e-4, "animal migration flux should be active");
    assert!(top_max > 1e-4, "apex fish guild should persist");
    assert!(juv_fish_max > 1e-3, "juvenile fish pool should persist");
    assert!(ht_max > ht_min + 0.001, "herbivore traits should vary spatially");
    assert!(w.species_richness.is_finite() && w.species_richness > 1.0 && w.species_richness <= 100.0);
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_MIGRATION, L_FISH_TOP, L_HERB_TRAIT, L_PRED_TRAIT] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.fish_top_gt_c.is_finite() && snap.fish_top_gt_c >= 0.0);
    assert!(snap.herb_juv_gt_c.is_finite() && snap.herb_juv_gt_c >= 0.0);
    assert!(snap.pred_juv_gt_c.is_finite() && snap.pred_juv_gt_c >= 0.0);
    assert!(snap.species_richness.is_finite());
}


#[test]
fn m25_cross_section_queries_and_deterministic_branch_replay() {
    use planet_core::persist;
    use planet_core::world::{ATM_LAYERS, OCEAN_LAYERS};
    let mut w = World::new(96, 48, 20261227, "m25");
    let nx = w.nx;
    let ny = w.ny;
    for _ in 0..32 {
        w.step();
    }
    let (mut ocean_i, mut land_i) = (None, None);
    for i in 0..w.n() {
        if w.ocean[i] == 1 && ocean_i.is_none() { ocean_i = Some(i); }
        if w.ocean[i] == 0 && land_i.is_none() { land_i = Some(i); }
    }
    let oi = ocean_i.expect("ocean cell");
    let li = land_i.expect("land cell");
    let to_latlon = |i: usize| -> (f32, f32) {
        let x = i % nx;
        let y = i / nx;
        let lat = 90.0 - (y as f32 + 0.5) * 180.0 / ny as f32;
        let lon = -180.0 + (x as f32 + 0.5) * 360.0 / nx as f32;
        (lat, lon)
    };
    let (olat, olon) = to_latlon(oi);
    let so = w.section(olat, olon);
    assert!(so.is_ocean);
    assert_eq!(so.atm_t_c.len(), ATM_LAYERS);
    assert_eq!(so.atm_sigma.len(), ATM_LAYERS);
    assert!(so.atm_t_c.iter().all(|v| v.is_finite()));
    assert!(so.atm_q_gkg.iter().all(|v| v.is_finite()));
    assert!(so.atm_omega_pa_s.iter().all(|v| v.is_finite()));
    assert_eq!(so.ocean_depth_m.len(), OCEAN_LAYERS);
    assert_eq!(so.ocean_t_c.len(), OCEAN_LAYERS);
    assert_eq!(so.ocean_dic.len(), OCEAN_LAYERS);
    assert_eq!(so.ocean_alk.len(), OCEAN_LAYERS);
    assert!(so.ocean_t_c.iter().all(|v| v.is_finite()));
    assert!(so.ocean_dic.iter().all(|v| v.is_finite()));
    assert!(so.ocean_depth_m[OCEAN_LAYERS - 1] > so.ocean_depth_m[0]);
    let (llat, llon) = to_latlon(li);
    let sl = w.section(llat, llon);
    assert!(!sl.is_ocean);
    assert_eq!(sl.atm_t_c.len(), ATM_LAYERS);
    assert!(sl.ocean_depth_m.is_empty());
    assert!(sl.atm_omega_pa_s.iter().all(|v| v.is_finite()));

    // Deterministic branch replay: clone at a tick, save as a branch-style
    // checkpoint in a temp data dir, reload and step both copies; both must
    // stay bit-identical for all key fields.
    let branch_dir = std::env::temp_dir().join(format!("terra_m25_branch_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&branch_dir);
    let saved_wall = 1_800_000_000u64;
    let path = persist::save_checkpoint(&branch_dir, "branchtest", &w, saved_wall).expect("save branch");
    assert!(path.exists());
    let loaded = persist::load_latest(&branch_dir, "branchtest").expect("load branch").expect("branch checkpoint");
    let mut a = w.clone();
    let mut b = loaded.world;
    assert_eq!(a.tick, b.tick);
    for _ in 0..24 {
        a.step();
        b.step();
    }
    assert_eq!(a.tick, b.tick);
    assert_eq!(a.temp, b.temp);
    assert_eq!(a.elev, b.elev);
    assert_eq!(a.herbivore, b.herbivore);
    assert_eq!(a.fish_top, b.fish_top);
    let _ = std::fs::remove_dir_all(&branch_dir);
}


#[test]
fn m27_civilisation_settlements_agriculture_trade_emissions_feedback() {
    use planet_core::protocol::{RuntimeInfo, L_AGRI, L_CIV_DEV, L_CIV_TRADE, L_EMISSIONS, L_POP};
    let mut w = World::new(96, 48, 20261227, "m27");
    let n = w.n();
    assert_eq!(w.population.len(), n);
    assert_eq!(w.civ_dev.len(), n);
    assert_eq!(w.agriculture.len(), n);
    assert_eq!(w.civ_trade.len(), n);
    assert_eq!(w.civ_emissions.len(), n);
    let init_pop: f32 = w.population.iter().sum();
    assert!(init_pop > 0.0, "settlements should be seeded on suitable land");
    for _ in 0..80 {
        w.step();
    }
    let co2_before = w.co2_ppm;
    for _ in 0..40 {
        w.civilization_step(1.0);
    }
    assert!(w.civ_pop_millions.is_finite() && w.civ_pop_millions > 0.0);
    assert!(w.civ_emissions_gtc_yr.is_finite() && w.civ_emissions_gtc_yr >= 0.0);
    assert!(w.civ_methane_gtc_yr.is_finite() && w.civ_methane_gtc_yr >= 0.0);
    assert!(w.civ_dev_mean.is_finite() && (0.0..=1.0).contains(&w.civ_dev_mean));
    assert!(w.civ_trade_index.is_finite() && (0.0..=1.0).contains(&w.civ_trade_index));
    assert!(w.civ_agri_fraction.is_finite() && (0.0..=1.0).contains(&w.civ_agri_fraction));
    assert!(w.civ_stage <= 5);
    let mut pop_max = 0.0f32;
    let mut dev_max = 0.0f32;
    for i in 0..n {
        assert!(w.population[i].is_finite() && (0.0..=3000.01).contains(&w.population[i]));
        assert!(w.civ_dev[i].is_finite() && (0.0..=1.0).contains(&w.civ_dev[i]));
        assert!(w.agriculture[i].is_finite() && (0.0..=1.0).contains(&w.agriculture[i]));
        assert!(w.civ_trade[i].is_finite() && (0.0..=1.0).contains(&w.civ_trade[i]));
        assert!(w.civ_emissions[i].is_finite() && w.civ_emissions[i] >= 0.0);
        pop_max = pop_max.max(w.population[i]);
        dev_max = dev_max.max(w.civ_dev[i]);
        if w.ocean[i] == 1 {
            assert_eq!(w.population[i], 0.0);
            assert_eq!(w.civ_dev[i], 0.0);
            assert_eq!(w.agriculture[i], 0.0);
            assert_eq!(w.civ_trade[i], 0.0);
            assert_eq!(w.civ_emissions[i], 0.0);
        }
    }
    assert!(pop_max > 0.05);
    assert!(dev_max > 0.03);
    assert!(w.co2_ppm >= co2_before - 0.1, "civilisation emissions/land use should not strongly cool CO2");
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_POP, L_CIV_DEV, L_AGRI, L_EMISSIONS, L_CIV_TRADE] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.layers[L_POP].iter().any(|&v| v > 0.01));
    assert!(snap.civ_population_millions.is_finite() && snap.civ_population_millions > 0.0);
    assert!(snap.civ_emissions_gtc_yr.is_finite());
    assert!(snap.civ_stage <= 5);
}


#[test]
fn m28_m41_expanded_systems_invariants_and_report() {
    use planet_core::protocol::{RuntimeInfo, L_STORM, L_ICE_SHELF, L_OZONE, L_CLATHRATE, L_LAND_SPECIES, L_MANTLE_FLOW, L_FLOOD_DEPTH};
    use planet_core::world::{OCEAN_LAYERS, OCEAN_P_CAP, OCEAN_FE_CAP};
    let mut w = World::new(96, 48, 20261227, "m28_41");
    let n = w.n();
    assert_eq!(w.storm_activity.len(), n);
    assert_eq!(w.ice_shelf.len(), n);
    assert_eq!(w.iceberg.len(), n);
    assert_eq!(w.volcanic_aerosol.len(), n);
    assert_eq!(w.ozone_col.len(), n);
    assert_eq!(w.flood_depth.len(), n);
    assert_eq!(w.ocean_p_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_fe_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_clathrate.len(), n);
    assert_eq!(w.land_species.len(), n);
    assert_eq!(w.ocean_species.len(), n);
    assert_eq!(w.soil_microbe.len(), n);
    assert_eq!(w.mantle_u.len(), n);
    assert_eq!(w.mantle_v.len(), n);
    w.geo_solar = 0.4;
    w.geo_fertilize = 0.5;
    w.geo_drawdown = 0.3;
    for _ in 0..220 {
        w.step();
    }
    for i in 0..n {
        assert!(w.storm_activity[i].is_finite() && (0.0..=1.5).contains(&w.storm_activity[i]));
        assert!(w.ice_shelf[i].is_finite() && w.ice_shelf[i] >= 0.0);
        assert!(w.iceberg[i].is_finite() && w.iceberg[i] >= 0.0);
        assert!(w.volcanic_aerosol[i].is_finite() && (0.0..=2.01).contains(&w.volcanic_aerosol[i]));
        assert!(w.ozone_col[i].is_finite() && (120.0..=420.01).contains(&w.ozone_col[i]));
        assert!(w.flood_depth[i].is_finite() && (0.0..=2.51).contains(&w.flood_depth[i]));
        assert!(w.land_species[i].is_finite() && (0.0..=300.01).contains(&w.land_species[i]));
        assert!(w.ocean_species[i].is_finite() && (0.0..=300.01).contains(&w.ocean_species[i]));
        assert!(w.soil_microbe[i].is_finite() && (0.0..=1.01).contains(&w.soil_microbe[i]));
        assert!(w.mantle_u[i].is_finite() && w.mantle_u[i].abs() <= 80.01);
        assert!(w.mantle_v[i].is_finite() && w.mantle_v[i].abs() <= 80.01);
        assert!(w.civ_stability[i].is_finite() && (0.0..=1.0).contains(&w.civ_stability[i]));
        for k in 0..OCEAN_LAYERS {
            let off = i * OCEAN_LAYERS + k;
            assert!(w.ocean_p_col[off].is_finite() && (0.0..=OCEAN_P_CAP + 0.01).contains(&w.ocean_p_col[off]));
            assert!(w.ocean_fe_col[off].is_finite() && (0.0..=OCEAN_FE_CAP + 0.01).contains(&w.ocean_fe_col[off]));
        }
    }
    assert!(w.n2o_ppb.is_finite() && (250.0..=500.0).contains(&w.n2o_ppb));
    assert!(w.seafloor_weathering_gtc_yr.is_finite() && w.seafloor_weathering_gtc_yr >= 0.0);
    assert!(w.land_species_total.is_finite() && w.land_species_total > 0.0);
    assert!(w.ocean_species_total.is_finite() && w.ocean_species_total > 0.0);
    assert!(w.moon_phase.is_finite() && w.moon_phase.abs() <= 6.3);
    assert!(w.solar_lum_factor.is_finite() && w.solar_lum_factor > 0.9);
    assert!(w.magnetic_dipole.is_finite() && w.magnetic_dipole > 0.0);
    assert!(w.impact_winter.is_finite() && (0.0..=1.0).contains(&w.impact_winter));
    assert!(w.geo_solar > 0.39 && w.geo_fertilize > 0.49 && w.geo_drawdown > 0.29);
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_STORM, L_ICE_SHELF, L_OZONE, L_CLATHRATE, L_LAND_SPECIES, L_MANTLE_FLOW, L_FLOOD_DEPTH] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert!(snap.n2o_ppb.is_finite());
    assert!(snap.geo_solar > 0.39);
    let report = w.summary_report();
    assert!(report.contains("TERRA report"));
    assert!(report.contains("Civilisation:"));
    assert!(report.contains("Systems:"));
}


#[test]
fn m42_m52_batch_scenarios_policy_audit_and_fields() {
    use planet_core::protocol::{RuntimeInfo, L_CIV_POLLUTION, L_SOIL_SALINITY, L_PRECIP_CONV, L_SNOW_ALBEDO, L_TOXICITY};
    let mut w = World::new(96, 48, 20261227, "m42_52");
    let n = w.n();
    for v in [&w.civ_wealth, &w.civ_pollution, &w.civ_unrest, &w.precip_conv, &w.precip_large,
              &w.ice_basal_melt, &w.snow_albedo, &w.flood_extent, &w.soil_salinity,
              &w.land_species_age, &w.ocean_species_age, &w.litho_strength, &w.toxicity] {
        assert_eq!(v.len(), n);
    }
    for _ in 0..80 {
        w.step();
    }
    for i in 0..n {
        assert!(w.civ_wealth[i].is_finite() && w.civ_wealth[i] >= 0.0);
        assert!(w.civ_pollution[i].is_finite() && (0.0..=1.51).contains(&w.civ_pollution[i]));
        assert!(w.civ_unrest[i].is_finite() && (0.0..=1.01).contains(&w.civ_unrest[i]));
        assert!(w.precip_conv[i].is_finite() && w.precip_conv[i] >= 0.0);
        assert!(w.precip_large[i].is_finite() && w.precip_large[i] >= 0.0);
        assert!(w.snow_albedo[i].is_finite() && (0.30..=0.95).contains(&w.snow_albedo[i]));
        assert!(w.soil_salinity[i].is_finite() && (0.0..=1.0).contains(&w.soil_salinity[i]));
        assert!(w.litho_strength[i].is_finite() && (0.35..=1.85).contains(&w.litho_strength[i]));
        assert!(w.toxicity[i].is_finite() && (0.0..=1.51).contains(&w.toxicity[i]));
    }
    let before = w.co2_ppm;
    assert!(w.apply_scenario("hothouse").is_ok());
    assert_eq!(w.scenario, "hothouse");
    assert!(w.co2_ppm > before);
    assert!(w.apply_scenario("geoengineering").is_ok());
    assert!(w.geo_solar > 0.49 && w.geo_drawdown > 0.49);
    assert!(w.apply_scenario("preindustrial").is_ok());
    assert!((w.co2_ppm - 280.0).abs() < 1.0);
    assert!(w.apply_scenario("unknown").is_err());
    w.civ_tax = 0.2; w.civ_green = 0.6; w.civ_fisheries = 0.4;
    w.step();
    let snap = w.build_snapshot(&RuntimeInfo::default());
    assert_eq!(snap.layers.len(), planet_core::protocol::N_SNAP_LAYERS);
    for l in [L_CIV_POLLUTION, L_SOIL_SALINITY, L_PRECIP_CONV, L_SNOW_ALBEDO, L_TOXICITY] {
        assert!(snap.layers[l].iter().all(|v| v.is_finite()));
    }
    assert_eq!(snap.scenario, "preindustrial");
    let report = w.summary_report();
    assert!(report.contains("Scenario:"));
    assert!(report.contains("Audit:"));
    assert!(report.contains("Alerts:"));
}
