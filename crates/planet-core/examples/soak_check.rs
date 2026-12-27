//! Long-soak, restart and recovery checker for TERRA.
//!
//! Runs the full coupled model for simulated days in segments, saving a
//! checkpoint at each segment boundary, reloading it, validating that the
//! reloaded world is bit-identical on key fields, and checking numerical
//! invariants. Finally corrupts the newest checkpoint to prove fallback to
//! the previous valid checkpoint works.
//!
//! Usage: soak_check [nx] [ny] [seed] [sim_days] [segment_days] [threads]

use planet_core::persist;
use planet_core::world::{
    World, AEROSOL_CAP, ATM_LAYERS, CARB_SED_CAP, CIV_POP_CAP_K, DELTA_SED_CAP_M, DYNAMIC_TOPO_CAP_M,
    FLOOD_SED_CAP_M, HOTSPOT_COUNT, HOTSPOT_HEAD_MAX_KM, HOTSPOT_HEAD_MIN_KM, LAKE_CAP_M,
    MANTLE_TEMP_MAX_C, MANTLE_TEMP_MIN_C, N_GUILD, N_PFT, OCEAN_FE_CAP, OCEAN_LAYERS,
    OCEAN_P_CAP, PERMAFROST_C_CAP, SOIL_P_CAP, WETLAND_DEPTH_CAP_M,
    PLATE_OMEGA_FLOOR, PLATE_OMEGA_MAX, SOIL_C_FAST_CAP, SOIL_C_SLOW_CAP,
};
use std::path::PathBuf;
use std::time::Instant;

fn check_invariants(w: &World, tag: &str) {
    let n = w.n();
    let m = &w.last_metrics;
    assert!(m.mean_temp_c.is_finite() && (-80.0..=70.0).contains(&m.mean_temp_c), "{tag}: mean temp {}", m.mean_temp_c);
    assert!(m.ice_fraction.is_finite() && (0.0..=1.0).contains(&m.ice_fraction), "{tag}: ice {}", m.ice_fraction);
    assert!(m.cloud_fraction.is_finite() && (0.0..=1.0).contains(&m.cloud_fraction), "{tag}: cloud {}", m.cloud_fraction);
    assert!(m.mean_precip_mm_day.is_finite() && m.mean_precip_mm_day >= 0.0, "{tag}: precip {}", m.mean_precip_mm_day);
    assert!(m.total_biomass_gt.is_finite() && m.total_biomass_gt >= 0.0, "{tag}: biomass {}", m.total_biomass_gt);
    assert!(w.co2_ppm.is_finite() && (50.0..=5000.0).contains(&w.co2_ppm), "{tag}: co2 {}", w.co2_ppm);
    assert!(w.sea_level_m.is_finite() && (-250.0..=250.0).contains(&w.sea_level_m), "{tag}: sea level {}", w.sea_level_m);
    assert_eq!(w.temp.len(), n);
    assert_eq!(w.elev.len(), n);
    assert_eq!(w.soil.len(), n);
    assert_eq!(w.veg.len(), n);
    assert_eq!(w.wv.len(), n);
    for i in 0..n {
        assert!(w.temp[i].is_finite() && (-110.0..=90.0).contains(&w.temp[i]), "{tag}: temp[{i}]={}", w.temp[i]);
        assert!(w.elev[i].is_finite() && (-8000.0..=7500.0).contains(&w.elev[i]), "{tag}: elev[{i}]={}", w.elev[i]);
        assert!(w.soil[i].is_finite() && (-0.01..=221.0).contains(&w.soil[i]), "{tag}: soil[{i}]={}", w.soil[i]);
        assert!(w.veg[i].is_finite() && (-0.01..=8.01).contains(&w.veg[i]), "{tag}: veg[{i}]={}", w.veg[i]);
        assert!(w.wv[i].is_finite() && w.wv[i] >= 0.0, "{tag}: wv[{i}]={}", w.wv[i]);
        assert!(w.ice[i].is_finite() && (-0.01..=1.01).contains(&w.ice[i]), "{tag}: ice[{i}]={}", w.ice[i]);
        assert!(w.crust_thick[i].is_finite() && (3.0..=82.0).contains(&w.crust_thick[i]), "{tag}: crust[{i}]={}", w.crust_thick[i]);
        assert!(w.crust_age[i].is_finite() && w.crust_age[i] >= 0.0, "{tag}: age[{i}]={}", w.crust_age[i]);
        assert!(w.volcanism[i].is_finite() && (0.0..=1.01).contains(&w.volcanism[i]), "{tag}: volc[{i}]={}", w.volcanism[i]);
    }
    assert!(w.atm_layout_ok(), "{tag}: atmosphere layout");
    assert!(w.atm_m20_layout_ok(), "{tag}: M20 atmosphere layout");
    assert_eq!(w.atm_layers as usize, ATM_LAYERS);
    assert_eq!(w.atm_omega.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_clw.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_ciw.len(), n * ATM_LAYERS);
    assert_eq!(w.atm_ps_anom.len(), n);
    assert_eq!(w.aerosol.len(), n);
    for i in 0..n {
        assert!(w.atm_ps_anom[i].is_finite() && (-12.01..=12.01).contains(&w.atm_ps_anom[i]), "{tag}: ps anomaly");
        assert!(w.aerosol[i].is_finite() && (0.0..=AEROSOL_CAP + 0.01).contains(&w.aerosol[i]), "{tag}: aerosol");
        for k in 0..ATM_LAYERS {
            let off = i * ATM_LAYERS + k;
            assert!(w.atm_omega[off].is_finite() && (-6.01..=6.01).contains(&w.atm_omega[off]), "{tag}: omega");
            assert!(w.atm_clw[off].is_finite() && (0.0..=8.01).contains(&w.atm_clw[off]), "{tag}: cloud liquid");
            assert!(w.atm_ciw[off].is_finite() && (0.0..=6.01).contains(&w.atm_ciw[off]), "{tag}: cloud ice");
        }
    }
    for i in 0..n * ATM_LAYERS {
        assert!(w.atm_t[i].is_finite() && (-120.0..=90.0).contains(&w.atm_t[i]), "{tag}: atm_t[{i}]={}", w.atm_t[i]);
        assert!(w.atm_q[i].is_finite() && (0.0..=60.01).contains(&w.atm_q[i]), "{tag}: atm_q[{i}]={}", w.atm_q[i]);
        assert!(w.atm_cloud[i].is_finite() && (0.0..=1.01).contains(&w.atm_cloud[i]), "{tag}: atm_cloud[{i}]={}", w.atm_cloud[i]);
        assert!(w.atm_u[i].is_finite() && w.atm_u[i].abs() <= 55.01, "{tag}: atm_u[{i}]={}", w.atm_u[i]);
        assert!(w.atm_v[i].is_finite() && w.atm_v[i].abs() <= 55.01, "{tag}: atm_v[{i}]={}", w.atm_v[i]);
    }
    assert_eq!(w.ocean_layers as usize, OCEAN_LAYERS);
    assert_eq!(w.ocean_t.len(), n * (OCEAN_LAYERS - 1));
    assert_eq!(w.ocean_s.len(), n * OCEAN_LAYERS);
    for i in 0..n {
        assert!(w.plankton[i].is_finite() && (0.0..=60.01).contains(&w.plankton[i]), "{tag}: plankton[{i}]={}", w.plankton[i]);
        assert!(w.fish[i].is_finite() && (0.0..=30.01).contains(&w.fish[i]), "{tag}: fish[{i}]={}", w.fish[i]);
        assert!(w.ocean_nutr[i].is_finite() && (0.0..=10.01).contains(&w.ocean_nutr[i]), "{tag}: nutrient[{i}]={}", w.ocean_nutr[i]);
        assert!(w.soil_c_fast[i].is_finite() && (0.0..=SOIL_C_FAST_CAP + 0.01).contains(&w.soil_c_fast[i]), "{tag}: soil_c_fast[{i}]={}", w.soil_c_fast[i]);
        assert!(w.soil_c_slow[i].is_finite() && (0.0..=SOIL_C_SLOW_CAP + 0.01).contains(&w.soil_c_slow[i]), "{tag}: soil_c_slow[{i}]={}", w.soil_c_slow[i]);
        assert!(w.fire[i].is_finite() && (0.0..=1.01).contains(&w.fire[i]), "{tag}: fire[{i}]={}", w.fire[i]);
        if w.ocean[i] == 1 {
            assert!(w.ocean_t[i * 31].is_finite());
            assert!(w.ocean_s[i * 32].is_finite());
        }
    }
    assert!(w.ocean_nutr_deep.is_finite() && (0.3..=6.0).contains(&w.ocean_nutr_deep), "{tag}: deep nutrient {}", w.ocean_nutr_deep);
    assert!(w.ocean_bgc_layout_ok(), "{tag}: ocean BGC layout");
    for i in 0..n * OCEAN_LAYERS {
        assert!(w.ocean_nutr_col[i].is_finite() && (0.0..=10.01).contains(&w.ocean_nutr_col[i]), "{tag}: ocean_nutr_col[{i}]={}", w.ocean_nutr_col[i]);
        assert!(w.ocean_o2_col[i].is_finite() && (0.0..=18.01).contains(&w.ocean_o2_col[i]), "{tag}: ocean_o2_col[{i}]={}", w.ocean_o2_col[i]);
    }
    for i in 0..n {
        assert!(w.ocean_o2[i].is_finite() && (0.0..=18.01).contains(&w.ocean_o2[i]), "{tag}: ocean_o2[{i}]={}", w.ocean_o2[i]);
        assert!(w.ocean_ph[i].is_finite() && (w.ocean_ph[i] == 0.0 || (7.3..=8.5).contains(&w.ocean_ph[i])), "{tag}: ocean_ph[{i}]={}", w.ocean_ph[i]);
        assert!(w.ocean_export_n[i].is_finite() && w.ocean_export_n[i] >= 0.0, "{tag}: ocean_export_n[{i}]={}", w.ocean_export_n[i]);
        if w.ocean[i] == 0 {
            assert_eq!(w.ocean_o2[i], 0.0);
            assert_eq!(w.ocean_ph[i], 0.0);
        }
    }
    assert_eq!(w.hotspot_count as usize, HOTSPOT_COUNT);
    assert_eq!(w.hotspot_center.len(), 3 * HOTSPOT_COUNT);
    assert_eq!(w.hotspot_strength.len(), HOTSPOT_COUNT);
    assert!(w.supercontinent_index.is_finite() && (0.0..=1.0).contains(&w.supercontinent_index), "{tag}: super index {}", w.supercontinent_index);
    assert!(w.supercontinent_state <= 3);
    assert_eq!(w.sea_ice_thick.len(), n);
    assert_eq!(w.gia.len(), n);
    assert_eq!(w.ocean_dic.len(), n);
    assert_eq!(w.ocean_alk.len(), n);
    assert_eq!(w.ocean_omega.len(), n);
    assert_eq!(w.herbivore.len(), n);
    assert_eq!(w.predator.len(), n);
    assert_eq!(w.biodiversity.len(), n);
    assert_eq!(w.ocean_deep_u.len(), n);
    assert_eq!(w.ocean_deep_v.len(), n);
    assert_eq!(w.groundwater.len(), n);
    assert_eq!(w.wetland.len(), n);
    assert_eq!(w.soil_n.len(), n);
    assert_eq!(w.lake_depth.len(), n);
    assert_eq!(w.wetland_depth.len(), n);
    assert_eq!(w.soil_frost.len(), n);
    assert_eq!(w.gw_flux_x.len(), n);
    assert_eq!(w.gw_flux_y.len(), n);
    assert_eq!(w.sed_conc.len(), n);
    assert_eq!(w.flood_sed.len(), n);
    assert_eq!(w.delta_sed.len(), n);
    assert_eq!(w.soil_p.len(), n);
    assert_eq!(w.ocean_p.len(), n);
    assert_eq!(w.ocean_fe.len(), n);
    assert_eq!(w.ocean_dic_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_alk_col.len(), n * OCEAN_LAYERS);
    assert_eq!(w.ocean_carb_sed.len(), n);
    assert!(w.clathrate_gtc.is_finite() && (100.0..=8000.0).contains(&w.clathrate_gtc), "{tag}: clathrate");
    assert!(w.clathrate_release_gtc_yr.is_finite() && w.clathrate_release_gtc_yr >= 0.0, "{tag}: clathrate release");
    assert!(w.mantle_temp_c.is_finite() && (MANTLE_TEMP_MIN_C..=MANTLE_TEMP_MAX_C).contains(&w.mantle_temp_c), "{tag}: mantle temp");
    assert_eq!(w.hotspot_flux.len(), HOTSPOT_COUNT);
    assert_eq!(w.hotspot_head_km.len(), HOTSPOT_COUNT);
    assert_eq!(w.hotspot_drift_deg_myr.len(), 2 * HOTSPOT_COUNT);
    assert_eq!(w.dynamic_topo.len(), n);
    assert!(w.metamorphic_degassing_gtc_yr.is_finite() && w.metamorphic_degassing_gtc_yr >= 0.0, "{tag}: meta degassing");
    assert_eq!(w.herb_juv.len(), n);
    assert_eq!(w.pred_juv.len(), n);
    assert_eq!(w.herb_trait.len(), n);
    assert_eq!(w.pred_trait.len(), n);
    assert_eq!(w.herb_flux_x.len(), n);
    assert_eq!(w.herb_flux_y.len(), n);
    assert_eq!(w.pred_flux_x.len(), n);
    assert_eq!(w.pred_flux_y.len(), n);
    assert_eq!(w.fish_top.len(), n);
    assert_eq!(w.fish_juv.len(), n);
    assert_eq!(w.fish_flux_x.len(), n);
    assert_eq!(w.fish_flux_y.len(), n);
    assert!(w.species_richness.is_finite() && (0.0..=100.0).contains(&w.species_richness), "{tag}: species richness");
    assert_eq!(w.population.len(), n);
    assert_eq!(w.civ_dev.len(), n);
    assert_eq!(w.agriculture.len(), n);
    assert_eq!(w.civ_trade.len(), n);
    assert_eq!(w.civ_emissions.len(), n);
    assert!(w.civ_pop_millions.is_finite() && w.civ_pop_millions >= 0.0, "{tag}: civ pop");
    assert!(w.civ_emissions_gtc_yr.is_finite() && w.civ_emissions_gtc_yr >= 0.0, "{tag}: civ emissions");
    assert!(w.civ_methane_gtc_yr.is_finite() && w.civ_methane_gtc_yr >= 0.0, "{tag}: civ methane");
    assert!(w.civ_trade_index.is_finite() && (0.0..=1.0).contains(&w.civ_trade_index), "{tag}: civ trade");
    assert!(w.civ_dev_mean.is_finite() && (0.0..=1.0).contains(&w.civ_dev_mean), "{tag}: civ dev");
    assert!(w.civ_agri_fraction.is_finite() && (0.0..=1.0).contains(&w.civ_agri_fraction), "{tag}: civ agri");
    assert!(w.civ_stage <= 5, "{tag}: civ stage");
    for (name, v) in [
        ("civ_stability", &w.civ_stability), ("civ_infra", &w.civ_infra), ("urban", &w.urban),
        ("storm", &w.storm_activity), ("ice_shelf", &w.ice_shelf), ("iceberg", &w.iceberg),
        ("volcanic_aerosol", &w.volcanic_aerosol), ("ozone", &w.ozone_col), ("flood_depth", &w.flood_depth),
        ("ocean_p_col", &w.ocean_p_col), ("ocean_fe_col", &w.ocean_fe_col),
        ("ocean_clathrate", &w.ocean_clathrate), ("land_species", &w.land_species),
        ("ocean_species", &w.ocean_species), ("soil_microbe", &w.soil_microbe),
        ("mantle_u", &w.mantle_u), ("mantle_v", &w.mantle_v),
    ] {
        let want = if name == "ocean_p_col" || name == "ocean_fe_col" { n * OCEAN_LAYERS } else { n };
        assert_eq!(v.len(), want, "{tag}: {name} len");
    }
    assert!(w.civ_energy_tw.is_finite() && w.civ_energy_tw >= 0.0, "{tag}: civ energy");
    assert!(w.n2o_ppb.is_finite() && (250.0..=500.0).contains(&w.n2o_ppb), "{tag}: n2o");
    assert!(w.seafloor_weathering_gtc_yr.is_finite() && w.seafloor_weathering_gtc_yr >= 0.0, "{tag}: sfw");
    assert!(w.land_species_total.is_finite() && w.land_species_total >= 0.0, "{tag}: land species total");
    assert!(w.ocean_species_total.is_finite() && w.ocean_species_total >= 0.0, "{tag}: ocean species total");
    assert!(w.fishery_harvest_gtc_yr.is_finite() && w.fishery_harvest_gtc_yr >= 0.0, "{tag}: fishery");
    assert!(w.wetland_methane_gtc_yr.is_finite() && w.wetland_methane_gtc_yr >= 0.0, "{tag}: wetland methane");
    assert!(w.moon_phase.is_finite() && w.moon_phase.abs() <= 6.3, "{tag}: moon phase");
    assert!(w.solar_lum_factor.is_finite() && w.solar_lum_factor > 0.9, "{tag}: solar lum");
    assert!(w.magnetic_dipole.is_finite() && w.magnetic_dipole > 0.0, "{tag}: dipole");
    assert!(w.impact_winter.is_finite() && (0.0..=1.0).contains(&w.impact_winter), "{tag}: impact winter");
    assert!(w.geo_solar.is_finite() && (0.0..=1.0).contains(&w.geo_solar), "{tag}: geosolar");
    assert!(w.geo_fertilize.is_finite() && (0.0..=1.0).contains(&w.geo_fertilize), "{tag}: geofert");
    assert!(w.geo_drawdown.is_finite() && (0.0..=1.0).contains(&w.geo_drawdown), "{tag}: geodraw");
    for (name, v) in [
        ("civ_wealth", &w.civ_wealth), ("civ_pollution", &w.civ_pollution), ("civ_unrest", &w.civ_unrest),
        ("precip_conv", &w.precip_conv), ("precip_large", &w.precip_large),
        ("ice_basal_melt", &w.ice_basal_melt), ("snow_albedo", &w.snow_albedo),
        ("flood_extent", &w.flood_extent), ("soil_salinity", &w.soil_salinity),
        ("land_species_age", &w.land_species_age), ("ocean_species_age", &w.ocean_species_age),
        ("litho_strength", &w.litho_strength), ("toxicity", &w.toxicity),
    ] { assert_eq!(v.len(), n, "{tag}: {name} len"); }
    assert!(w.civ_tax.is_finite() && (0.0..=1.0).contains(&w.civ_tax), "{tag}: civ tax");
    assert!(w.civ_green.is_finite() && (0.0..=1.0).contains(&w.civ_green), "{tag}: civ green");
    assert!(w.civ_fisheries.is_finite() && (0.0..=1.0).contains(&w.civ_fisheries), "{tag}: civ fisheries");
    for h in 0..HOTSPOT_COUNT {
        assert!(w.hotspot_flux[h].is_finite() && (0.0..=2.5).contains(&w.hotspot_flux[h]), "{tag}: plume flux");
        assert!(w.hotspot_head_km[h].is_finite() && (HOTSPOT_HEAD_MIN_KM..=HOTSPOT_HEAD_MAX_KM).contains(&w.hotspot_head_km[h]), "{tag}: plume head");
        assert!(w.hotspot_drift_deg_myr[2 * h].is_finite() && w.hotspot_drift_deg_myr[2 * h].abs() <= 2.0, "{tag}: plume drift lon");
        assert!(w.hotspot_drift_deg_myr[2 * h + 1].is_finite() && w.hotspot_drift_deg_myr[2 * h + 1].abs() <= 2.0, "{tag}: plume drift lat");
    }
    assert_eq!(w.pft.len(), n * N_PFT);
    assert_eq!(w.plankton_guild.len(), n * N_GUILD);
    assert_eq!(w.plant_heat.len(), n);
    assert_eq!(w.plant_cold.len(), n);
    assert_eq!(w.permafrost.len(), n);
    assert_eq!(w.permafrost_c.len(), n);
    assert!(w.methane_ppb.is_finite() && (300.0..=4000.0).contains(&w.methane_ppb), "{tag}: methane");
    assert!(w.orb_obliquity_deg.is_finite() && (15.0..=35.0).contains(&w.orb_obliquity_deg), "{tag}: obliquity");
    assert!(w.orb_eccentricity.is_finite() && (0.0..=0.08).contains(&w.orb_eccentricity), "{tag}: eccentricity");
    assert!(w.glacial_state <= 2, "{tag}: glacial state");
    for i in 0..n {
        assert!(w.sea_ice_thick[i].is_finite() && (0.0..=6.01).contains(&w.sea_ice_thick[i]), "{tag}: sea ice thick");
        assert!(w.gia[i].is_finite() && (-401.0..=121.0).contains(&w.gia[i]), "{tag}: gia");
        assert!(w.ocean_dic[i].is_finite() && (0.0..=3200.0).contains(&w.ocean_dic[i]), "{tag}: dic");
        assert!(w.ocean_alk[i].is_finite() && (0.0..=3000.0).contains(&w.ocean_alk[i]), "{tag}: alk");
        assert!(w.ocean_omega[i].is_finite() && (0.0..=20.0).contains(&w.ocean_omega[i]), "{tag}: omega");
        if w.ocean[i] == 1 {
            assert!((1400.0..=3200.0).contains(&w.ocean_dic[i]), "{tag}: dic ocean {i}");
            assert!((1500.0..=3000.0).contains(&w.ocean_alk[i]), "{tag}: alk ocean {i}");
        } else {
            assert_eq!(w.ocean_dic[i], 0.0);
            assert_eq!(w.ocean_alk[i], 0.0);
            assert_eq!(w.ocean_omega[i], 0.0);
        }
        assert!(w.herbivore[i].is_finite() && (0.0..=3.01).contains(&w.herbivore[i]), "{tag}: herb");
        assert!(w.predator[i].is_finite() && (0.0..=1.51).contains(&w.predator[i]), "{tag}: pred");
        assert!(w.biodiversity[i].is_finite() && (0.0..=1.0).contains(&w.biodiversity[i]), "{tag}: biodiv");
        assert!(w.cloud[i].is_finite() && (0.0..=1.0).contains(&w.cloud[i]), "{tag}: cloud");
        assert!(w.precip[i].is_finite() && w.precip[i] >= 0.0, "{tag}: precip");
        assert!(w.ocean_deep_u[i].is_finite() && w.ocean_deep_u[i].abs() <= 0.301, "{tag}: deep u");
        assert!(w.ocean_deep_v[i].is_finite() && w.ocean_deep_v[i].abs() <= 0.301, "{tag}: deep v");
        assert!(w.groundwater[i].is_finite() && (0.0..=600.01).contains(&w.groundwater[i]), "{tag}: gw");
        assert!(w.wetland[i].is_finite() && (0.0..=1.0).contains(&w.wetland[i]), "{tag}: wetland");
        assert!(w.soil_n[i].is_finite() && (0.0..=12.01).contains(&w.soil_n[i]), "{tag}: soil n");
        assert!(w.plant_heat[i].is_finite() && (0.0..=1.0).contains(&w.plant_heat[i]), "{tag}: heat trait");
        assert!(w.plant_cold[i].is_finite() && (0.0..=1.0).contains(&w.plant_cold[i]), "{tag}: cold trait");
        for p in 0..N_PFT {
            let v = w.pft[i * N_PFT + p];
            assert!(v.is_finite() && (0.0..=1.01).contains(&v), "{tag}: pft");
        }
        for g in 0..N_GUILD {
            let v = w.plankton_guild[i * N_GUILD + g];
            assert!(v.is_finite() && (0.0..=1.01).contains(&v), "{tag}: guild");
        }
        assert!(w.permafrost[i].is_finite() && (0.0..=1.0).contains(&w.permafrost[i]), "{tag}: permafrost");
        assert!(w.permafrost_c[i].is_finite() && (0.0..=PERMAFROST_C_CAP + 0.01).contains(&w.permafrost_c[i]), "{tag}: permafrost C");
        assert!(w.lake_depth[i].is_finite() && (0.0..=LAKE_CAP_M + 0.01).contains(&w.lake_depth[i]), "{tag}: lake depth");
        assert!(w.wetland_depth[i].is_finite() && (0.0..=WETLAND_DEPTH_CAP_M + 0.01).contains(&w.wetland_depth[i]), "{tag}: wetland depth");
        assert!(w.soil_frost[i].is_finite() && (0.0..=1.0).contains(&w.soil_frost[i]), "{tag}: soil frost");
        assert!(w.gw_flux_x[i].is_finite() && w.gw_flux_x[i].abs() <= 2.01e5, "{tag}: gw flux x");
        assert!(w.gw_flux_y[i].is_finite() && w.gw_flux_y[i].abs() <= 2.01e5, "{tag}: gw flux y");
        assert!(w.sed_conc[i].is_finite() && (0.0..=80.01).contains(&w.sed_conc[i]), "{tag}: sediment conc");
        assert!(w.flood_sed[i].is_finite() && (0.0..=FLOOD_SED_CAP_M + 0.01).contains(&w.flood_sed[i]), "{tag}: flood sediment");
        assert!(w.delta_sed[i].is_finite() && (0.0..=DELTA_SED_CAP_M + 0.01).contains(&w.delta_sed[i]), "{tag}: delta sediment");
        assert!(w.soil_p[i].is_finite() && (0.0..=SOIL_P_CAP + 0.01).contains(&w.soil_p[i]), "{tag}: soil P");
        assert!(w.ocean_p[i].is_finite() && (0.0..=OCEAN_P_CAP + 0.01).contains(&w.ocean_p[i]), "{tag}: ocean P");
        assert!(w.ocean_fe[i].is_finite() && (0.0..=OCEAN_FE_CAP + 0.01).contains(&w.ocean_fe[i]), "{tag}: ocean Fe");
        assert!(w.ocean_carb_sed[i].is_finite() && (0.0..=CARB_SED_CAP + 0.01).contains(&w.ocean_carb_sed[i]), "{tag}: carb sediment");
        assert!(w.dynamic_topo[i].is_finite() && (-DYNAMIC_TOPO_CAP_M - 0.1..=DYNAMIC_TOPO_CAP_M + 0.1).contains(&w.dynamic_topo[i]), "{tag}: dynamic topo");
        assert!(w.herb_juv[i].is_finite() && (0.0..=3.01).contains(&w.herb_juv[i]), "{tag}: herb juv");
        assert!(w.pred_juv[i].is_finite() && (0.0..=1.51).contains(&w.pred_juv[i]), "{tag}: pred juv");
        assert!(w.herb_trait[i].is_finite() && (0.0..=1.0).contains(&w.herb_trait[i]), "{tag}: herb trait");
        assert!(w.pred_trait[i].is_finite() && (0.0..=1.0).contains(&w.pred_trait[i]), "{tag}: pred trait");
        assert!(w.herb_flux_x[i].is_finite() && w.herb_flux_x[i].abs() <= 3.01, "{tag}: herb flux x");
        assert!(w.herb_flux_y[i].is_finite() && w.herb_flux_y[i].abs() <= 3.01, "{tag}: herb flux y");
        assert!(w.pred_flux_x[i].is_finite() && w.pred_flux_x[i].abs() <= 1.51, "{tag}: pred flux x");
        assert!(w.pred_flux_y[i].is_finite() && w.pred_flux_y[i].abs() <= 1.51, "{tag}: pred flux y");
        assert!(w.fish_top[i].is_finite() && (0.0..=5.01).contains(&w.fish_top[i]), "{tag}: fish top");
        assert!(w.fish_juv[i].is_finite() && (0.0..=10.01).contains(&w.fish_juv[i]), "{tag}: fish juv");
        assert!(w.fish_flux_x[i].is_finite() && w.fish_flux_x[i].abs() <= 15.01, "{tag}: fish flux x");
        assert!(w.fish_flux_y[i].is_finite() && w.fish_flux_y[i].abs() <= 15.01, "{tag}: fish flux y");
        assert!(w.population[i].is_finite() && (0.0..=CIV_POP_CAP_K + 0.01).contains(&w.population[i]), "{tag}: civ population");
        assert!(w.civ_dev[i].is_finite() && (0.0..=1.0).contains(&w.civ_dev[i]), "{tag}: civ dev");
        assert!(w.agriculture[i].is_finite() && (0.0..=1.0).contains(&w.agriculture[i]), "{tag}: civ agri");
        assert!(w.civ_trade[i].is_finite() && (0.0..=1.0).contains(&w.civ_trade[i]), "{tag}: civ trade cell");
        assert!(w.civ_emissions[i].is_finite() && w.civ_emissions[i] >= 0.0 && w.civ_emissions[i] < 1.0, "{tag}: civ emissions cell");
        assert!(w.civ_stability[i].is_finite() && (0.0..=1.0).contains(&w.civ_stability[i]), "{tag}: stability");
        assert!(w.civ_infra[i].is_finite() && (0.0..=1.0).contains(&w.civ_infra[i]), "{tag}: infra");
        assert!(w.urban[i].is_finite() && (0.0..=1.0).contains(&w.urban[i]), "{tag}: urban");
        assert!(w.storm_activity[i].is_finite() && (0.0..=1.5).contains(&w.storm_activity[i]), "{tag}: storm");
        assert!(w.ice_shelf[i].is_finite() && (0.0..=400.1).contains(&w.ice_shelf[i]), "{tag}: shelf");
        assert!(w.iceberg[i].is_finite() && (0.0..=250.1).contains(&w.iceberg[i]), "{tag}: berg");
        assert!(w.volcanic_aerosol[i].is_finite() && (0.0..=2.01).contains(&w.volcanic_aerosol[i]), "{tag}: volcaer");
        assert!(w.ozone_col[i].is_finite() && (120.0..=420.01).contains(&w.ozone_col[i]), "{tag}: ozone");
        assert!(w.flood_depth[i].is_finite() && (0.0..=2.51).contains(&w.flood_depth[i]), "{tag}: flood");
        assert!(w.land_species[i].is_finite() && (0.0..=300.01).contains(&w.land_species[i]), "{tag}: land sp");
        assert!(w.ocean_species[i].is_finite() && (0.0..=300.01).contains(&w.ocean_species[i]), "{tag}: ocean sp");
        assert!(w.soil_microbe[i].is_finite() && (0.0..=1.01).contains(&w.soil_microbe[i]), "{tag}: microbe");
        assert!(w.mantle_u[i].is_finite() && w.mantle_u[i].abs() <= 80.01, "{tag}: mantle u");
        assert!(w.mantle_v[i].is_finite() && w.mantle_v[i].abs() <= 80.01, "{tag}: mantle v");
        for k in 0..OCEAN_LAYERS {
            let off = i * OCEAN_LAYERS + k;
            assert!(w.ocean_p_col[off].is_finite() && (0.0..=OCEAN_P_CAP + 0.01).contains(&w.ocean_p_col[off]), "{tag}: ocean p col");
            assert!(w.ocean_fe_col[off].is_finite() && (0.0..=OCEAN_FE_CAP + 0.01).contains(&w.ocean_fe_col[off]), "{tag}: ocean fe col");
        }
        assert!(w.ocean_clathrate[i].is_finite() && w.ocean_clathrate[i] >= 0.0, "{tag}: local clathrate");
        assert!(w.civ_wealth[i].is_finite() && (0.0..=10.01).contains(&w.civ_wealth[i]), "{tag}: wealth");
        assert!(w.civ_pollution[i].is_finite() && (0.0..=1.51).contains(&w.civ_pollution[i]), "{tag}: pollution");
        assert!(w.civ_unrest[i].is_finite() && (0.0..=1.01).contains(&w.civ_unrest[i]), "{tag}: unrest");
        assert!(w.precip_conv[i].is_finite() && w.precip_conv[i] >= 0.0, "{tag}: pconv");
        assert!(w.precip_large[i].is_finite() && w.precip_large[i] >= 0.0, "{tag}: plarge");
        assert!(w.ice_basal_melt[i].is_finite() && w.ice_basal_melt[i] >= 0.0, "{tag}: bmelt");
        assert!(w.snow_albedo[i].is_finite() && (0.30..=0.95).contains(&w.snow_albedo[i]), "{tag}: salb");
        assert!(w.flood_extent[i].is_finite() && (0.0..=1.01).contains(&w.flood_extent[i]), "{tag}: fext");
        assert!(w.soil_salinity[i].is_finite() && (0.0..=1.0).contains(&w.soil_salinity[i]), "{tag}: salinity");
        assert!(w.land_species_age[i].is_finite() && w.land_species_age[i] >= 0.0, "{tag}: ls age");
        assert!(w.ocean_species_age[i].is_finite() && w.ocean_species_age[i] >= 0.0, "{tag}: os age");
        assert!(w.litho_strength[i].is_finite() && (0.35..=1.85).contains(&w.litho_strength[i]), "{tag}: litho");
        assert!(w.toxicity[i].is_finite() && (0.0..=1.51).contains(&w.toxicity[i]), "{tag}: toxicity");
        for k in 0..OCEAN_LAYERS {
            let off = i * OCEAN_LAYERS + k;
            assert!(w.ocean_dic_col[off].is_finite() && (0.0..=3400.01).contains(&w.ocean_dic_col[off]), "{tag}: DIC col");
            assert!(w.ocean_alk_col[off].is_finite() && (0.0..=3200.01).contains(&w.ocean_alk_col[off]), "{tag}: Alk col");
        }
        if w.ocean[i] == 1 {
            assert_eq!(w.permafrost[i], 0.0, "{tag}: ocean permafrost");
            assert_eq!(w.permafrost_c[i], 0.0, "{tag}: ocean permafrost C");
            assert_eq!(w.lake_depth[i], 0.0, "{tag}: ocean lake");
            assert_eq!(w.wetland_depth[i], 0.0, "{tag}: ocean wetland depth");
            assert_eq!(w.soil_frost[i], 0.0, "{tag}: ocean frost");
            assert_eq!(w.sed_conc[i], 0.0, "{tag}: ocean sed conc");
            assert_eq!(w.flood_sed[i], 0.0, "{tag}: ocean flood sed");
            assert_eq!(w.soil_p[i], 0.0, "{tag}: ocean soil P");
            assert!(w.ocean_carb_sed[i] > 0.0, "{tag}: ocean carb sediment");
            assert_eq!(w.herb_juv[i], 0.0, "{tag}: ocean herb juv");
            assert_eq!(w.pred_juv[i], 0.0, "{tag}: ocean pred juv");
            assert_eq!(w.herb_trait[i], 0.0, "{tag}: ocean herb trait");
            assert_eq!(w.pred_trait[i], 0.0, "{tag}: ocean pred trait");
            assert_eq!(w.population[i], 0.0, "{tag}: ocean population");
            assert_eq!(w.civ_dev[i], 0.0, "{tag}: ocean dev");
            assert_eq!(w.agriculture[i], 0.0, "{tag}: ocean agri");
            assert_eq!(w.civ_trade[i], 0.0, "{tag}: ocean trade");
            assert_eq!(w.civ_emissions[i], 0.0, "{tag}: ocean emissions");
            assert!(w.ocean_p_col[i * OCEAN_LAYERS] >= 0.0, "{tag}: ocean p col");
            assert!(w.ocean_fe_col[i * OCEAN_LAYERS] >= 0.0, "{tag}: ocean fe col");
            assert!(w.ocean_clathrate[i] >= 0.0, "{tag}: ocean local clathrate");
            assert_eq!(w.soil_microbe[i], 0.0, "{tag}: ocean microbe");
            assert_eq!(w.herb_flux_x[i], 0.0, "{tag}: ocean herb flux x");
            assert_eq!(w.pred_flux_x[i], 0.0, "{tag}: ocean pred flux x");
            let off = i * OCEAN_LAYERS;
            assert!(w.ocean_dic_col[off] >= 1400.0, "{tag}: ocean DIC col");
            assert!(w.ocean_alk_col[off] >= 1500.0, "{tag}: ocean Alk col");
        } else {
            assert_eq!(w.delta_sed[i], 0.0, "{tag}: land delta sed");
            assert!(w.soil_p[i] >= 0.05 - 1e-4, "{tag}: soil P floor");
            assert_eq!(w.ocean_p[i], 0.0, "{tag}: land ocean P");
            assert_eq!(w.ocean_fe[i], 0.0, "{tag}: land ocean Fe");
            assert_eq!(w.ocean_carb_sed[i], 0.0, "{tag}: land carb sediment");
            assert_eq!(w.fish_top[i], 0.0, "{tag}: land fish top");
            assert_eq!(w.fish_juv[i], 0.0, "{tag}: land fish juv");
            assert_eq!(w.fish_flux_x[i], 0.0, "{tag}: land fish flux x");
            assert_eq!(w.fish_flux_y[i], 0.0, "{tag}: land fish flux y");
            let off = i * OCEAN_LAYERS;
            assert_eq!(w.ocean_dic_col[off], 0.0, "{tag}: land DIC col");
            assert_eq!(w.ocean_alk_col[off], 0.0, "{tag}: land Alk col");
            assert_eq!(w.storm_activity[i], 0.0, "{tag}: land storm");
            assert_eq!(w.ice_shelf[i], 0.0, "{tag}: land shelf");
            assert_eq!(w.iceberg[i], 0.0, "{tag}: land berg");
            assert_eq!(w.ocean_p_col[off], 0.0, "{tag}: land p col");
            assert_eq!(w.ocean_fe_col[off], 0.0, "{tag}: land fe col");
            assert_eq!(w.ocean_clathrate[i], 0.0, "{tag}: land clathrate");
            assert!(w.soil_microbe[i] >= 0.05, "{tag}: land microbe");
        }
    }
    assert!(w.steric_sea_level_m.is_finite() && (-25.0..=25.0).contains(&w.steric_sea_level_m));
    assert!(w.carbonate_sediment_gt.is_finite() && w.carbonate_sediment_gt >= 0.0);
    assert!(w.crust_carbon_gt.is_finite() && w.crust_carbon_gt > 0.0);
    let k = w.plate_count as usize;
    assert_eq!(w.plate_omega.len(), 3 * k);
    assert_eq!(w.plate_slab.len(), k);
    assert_eq!(w.plate_ridge.len(), k);
    for p in 0..k {
        let x = w.plate_omega[3 * p];
        let y = w.plate_omega[3 * p + 1];
        let z = w.plate_omega[3 * p + 2];
        let mag = (x * x + y * y + z * z).sqrt();
        assert!(mag.is_finite() && mag >= PLATE_OMEGA_FLOOR - 1e-6 && mag <= PLATE_OMEGA_MAX + 1e-6, "{tag}: plate {p} omega {mag}");
        assert!(w.plate_slab[p].is_finite() && w.plate_slab[p] >= 0.0);
        assert!(w.plate_ridge[p].is_finite() && w.plate_ridge[p] >= 0.0);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nx: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(360);
    let ny: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(180);
    let seed: u64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(20261227);
    let sim_days: u64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(730);
    let segment_days: u64 = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(60);
    let threads: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(12);
    let _ = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build_global();

    let base = if std::path::Path::new("/srv/raid").is_dir() {
        PathBuf::from("/srv/raid")
    } else {
        std::env::temp_dir().join("opencode")
    };
    let dir = base.join(format!("planet-soak-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let mut w = World::new(nx, ny, seed, "soak");
    let start_tick = w.tick;
    check_invariants(&w, "initial");
    println!(
        "SOAK start: {}x{} seed {} · {} days ({} ticks) · segment {} days · {} threads · dir {}",
        nx, ny, seed, sim_days, sim_days * 4, segment_days, threads, dir.display()
    );

    let total_ticks = sim_days * 4;
    let seg_ticks = (segment_days * 4).max(1);
    let mut done_ticks = 0u64;
    let mut seg_idx = 0usize;
    let mut last_tick: Option<u64> = None;
    let mut prev_stats: Option<(f32, f32, f32, f64)> = None;
    let mut first_stats: Option<(f32, f32, f32, f64)> = None;
    let mut wall_unix = 2_000_000_000u64;
    let mut tick_ms_total = 0.0f64;
    let mut tick_ms_max = 0.0f64;
    let mut tick_count = 0u64;
    let mut saves: Vec<(PathBuf, u64)> = Vec::new();

    while done_ticks < total_ticks {
        let this_seg = seg_ticks.min(total_ticks - done_ticks);
        let seg_start = Instant::now();
        for k in 0..this_seg {
            let t = Instant::now();
            w.step();
            let ms = t.elapsed().as_secs_f64() * 1000.0;
            tick_ms_total += ms;
            tick_ms_max = tick_ms_max.max(ms);
            tick_count += 1;
            done_ticks += 1;
            if k % 40 == 39 {
                assert!(w.last_metrics.mean_temp_c.is_finite());
                assert!(w.co2_ppm.is_finite());
                assert!(w.tick == start_tick + done_ticks);
            }
        }
        check_invariants(&w, &format!("after segment {}", seg_idx + 1));
        seg_idx += 1;
        let before = w.clone();
        wall_unix += segment_days * 24 * 3600;
        let t_save = Instant::now();
        let path = persist::save_checkpoint(&dir, "soak", &w, wall_unix).expect("save checkpoint");
        let save_ms = t_save.elapsed().as_secs_f64() * 1000.0;
        let size = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
        let t_load = Instant::now();
        let loaded = persist::load_latest(&dir, "soak")
            .expect("load latest")
            .expect("checkpoint present");
        let load_ms = t_load.elapsed().as_secs_f64() * 1000.0;
        let lw = loaded.world;
        assert_eq!(lw.tick, before.tick, "reloaded tick mismatch");
        assert_eq!(lw.temp, before.temp, "reloaded temperature mismatch");
        assert_eq!(lw.elev, before.elev, "reloaded elevation mismatch");
        assert_eq!(lw.ocean, before.ocean, "reloaded ocean mask mismatch");
        assert_eq!(lw.atm_t, before.atm_t, "reloaded atmosphere mismatch");
        assert_eq!(lw.ocean_s, before.ocean_s, "reloaded ocean salinity mismatch");
        assert_eq!(lw.ocean_nutr_col, before.ocean_nutr_col, "reloaded ocean nutrient mismatch");
        assert_eq!(lw.ocean_o2_col, before.ocean_o2_col, "reloaded ocean oxygen mismatch");
        assert_eq!(lw.ocean_ph, before.ocean_ph, "reloaded ocean pH mismatch");
        assert_eq!(lw.ocean_dic, before.ocean_dic, "reloaded DIC mismatch");
        assert_eq!(lw.ocean_alk, before.ocean_alk, "reloaded Alk mismatch");
        assert_eq!(lw.ocean_omega, before.ocean_omega, "reloaded Omega mismatch");
        assert_eq!(lw.sea_ice_thick, before.sea_ice_thick, "reloaded sea ice mismatch");
        assert_eq!(lw.herbivore, before.herbivore, "reloaded herbivore mismatch");
        assert_eq!(lw.biodiversity, before.biodiversity, "reloaded biodiversity mismatch");
        assert_eq!(lw.ocean_deep_u, before.ocean_deep_u, "reloaded deep u mismatch");
        assert_eq!(lw.groundwater, before.groundwater, "reloaded groundwater mismatch");
        assert_eq!(lw.soil_n, before.soil_n, "reloaded soil N mismatch");
        assert_eq!(lw.pft, before.pft, "reloaded PFT mismatch");
        assert_eq!(lw.plankton_guild, before.plankton_guild, "reloaded guild mismatch");
        assert_eq!(lw.plant_heat, before.plant_heat, "reloaded heat trait mismatch");
        assert_eq!(lw.plant_cold, before.plant_cold, "reloaded cold trait mismatch");
        assert_eq!(lw.permafrost, before.permafrost, "reloaded permafrost mismatch");
        assert_eq!(lw.permafrost_c, before.permafrost_c, "reloaded permafrost C mismatch");
        assert_eq!(lw.methane_ppb, before.methane_ppb, "reloaded methane mismatch");
        assert_eq!(lw.orb_obliquity_deg, before.orb_obliquity_deg, "reloaded obliquity mismatch");
        assert_eq!(lw.glacial_state, before.glacial_state, "reloaded glacial state mismatch");
        assert_eq!(lw.atm_omega, before.atm_omega, "reloaded omega mismatch");
        assert_eq!(lw.atm_clw, before.atm_clw, "reloaded cloud liquid mismatch");
        assert_eq!(lw.atm_ciw, before.atm_ciw, "reloaded cloud ice mismatch");
        assert_eq!(lw.atm_ps_anom, before.atm_ps_anom, "reloaded pressure anomaly mismatch");
        assert_eq!(lw.aerosol, before.aerosol, "reloaded aerosol mismatch");
        assert_eq!(lw.lake_depth, before.lake_depth, "reloaded lake depth mismatch");
        assert_eq!(lw.wetland_depth, before.wetland_depth, "reloaded wetland depth mismatch");
        assert_eq!(lw.soil_frost, before.soil_frost, "reloaded soil frost mismatch");
        assert_eq!(lw.gw_flux_x, before.gw_flux_x, "reloaded gw flux x mismatch");
        assert_eq!(lw.gw_flux_y, before.gw_flux_y, "reloaded gw flux y mismatch");
        assert_eq!(lw.sed_conc, before.sed_conc, "reloaded sediment mismatch");
        assert_eq!(lw.flood_sed, before.flood_sed, "reloaded flood sediment mismatch");
        assert_eq!(lw.delta_sed, before.delta_sed, "reloaded delta sediment mismatch");
        assert_eq!(lw.soil_p, before.soil_p, "reloaded soil P mismatch");
        assert_eq!(lw.ocean_p, before.ocean_p, "reloaded ocean P mismatch");
        assert_eq!(lw.ocean_fe, before.ocean_fe, "reloaded ocean Fe mismatch");
        assert_eq!(lw.ocean_dic_col, before.ocean_dic_col, "reloaded DIC column mismatch");
        assert_eq!(lw.ocean_alk_col, before.ocean_alk_col, "reloaded Alk column mismatch");
        assert_eq!(lw.ocean_carb_sed, before.ocean_carb_sed, "reloaded carb sediment mismatch");
        assert_eq!(lw.clathrate_gtc, before.clathrate_gtc, "reloaded clathrate mismatch");
        assert_eq!(lw.mantle_temp_c, before.mantle_temp_c, "reloaded mantle temp mismatch");
        assert_eq!(lw.hotspot_flux, before.hotspot_flux, "reloaded plume flux mismatch");
        assert_eq!(lw.hotspot_head_km, before.hotspot_head_km, "reloaded plume head mismatch");
        assert_eq!(lw.hotspot_drift_deg_myr, before.hotspot_drift_deg_myr, "reloaded plume drift mismatch");
        assert_eq!(lw.dynamic_topo, before.dynamic_topo, "reloaded dynamic topo mismatch");
        assert_eq!(lw.metamorphic_degassing_gtc_yr, before.metamorphic_degassing_gtc_yr, "reloaded meta degassing mismatch");
        assert_eq!(lw.herb_juv, before.herb_juv, "reloaded herb juv mismatch");
        assert_eq!(lw.pred_juv, before.pred_juv, "reloaded pred juv mismatch");
        assert_eq!(lw.herb_trait, before.herb_trait, "reloaded herb trait mismatch");
        assert_eq!(lw.pred_trait, before.pred_trait, "reloaded pred trait mismatch");
        assert_eq!(lw.herb_flux_x, before.herb_flux_x, "reloaded herb flux x mismatch");
        assert_eq!(lw.pred_flux_y, before.pred_flux_y, "reloaded pred flux y mismatch");
        assert_eq!(lw.fish_top, before.fish_top, "reloaded fish top mismatch");
        assert_eq!(lw.fish_juv, before.fish_juv, "reloaded fish juv mismatch");
        assert_eq!(lw.fish_flux_x, before.fish_flux_x, "reloaded fish flux x mismatch");
        assert_eq!(lw.species_richness, before.species_richness, "reloaded species richness mismatch");
        assert_eq!(lw.population, before.population, "reloaded population mismatch");
        assert_eq!(lw.civ_dev, before.civ_dev, "reloaded civ dev mismatch");
        assert_eq!(lw.agriculture, before.agriculture, "reloaded agriculture mismatch");
        assert_eq!(lw.civ_trade, before.civ_trade, "reloaded civ trade mismatch");
        assert_eq!(lw.civ_emissions, before.civ_emissions, "reloaded civ emissions mismatch");
        assert_eq!(lw.civ_pop_millions, before.civ_pop_millions, "reloaded civ pop total mismatch");
        assert_eq!(lw.civ_emissions_gtc_yr, before.civ_emissions_gtc_yr, "reloaded civ emissions total mismatch");
        assert_eq!(lw.civ_stage, before.civ_stage, "reloaded civ stage mismatch");
        assert_eq!(lw.civ_stability, before.civ_stability, "reloaded stability mismatch");
        assert_eq!(lw.civ_infra, before.civ_infra, "reloaded infra mismatch");
        assert_eq!(lw.storm_activity, before.storm_activity, "reloaded storm mismatch");
        assert_eq!(lw.ice_shelf, before.ice_shelf, "reloaded shelf mismatch");
        assert_eq!(lw.iceberg, before.iceberg, "reloaded berg mismatch");
        assert_eq!(lw.volcanic_aerosol, before.volcanic_aerosol, "reloaded volcaer mismatch");
        assert_eq!(lw.ozone_col, before.ozone_col, "reloaded ozone mismatch");
        assert_eq!(lw.flood_depth, before.flood_depth, "reloaded flood mismatch");
        assert_eq!(lw.ocean_p_col, before.ocean_p_col, "reloaded p col mismatch");
        assert_eq!(lw.ocean_fe_col, before.ocean_fe_col, "reloaded fe col mismatch");
        assert_eq!(lw.ocean_clathrate, before.ocean_clathrate, "reloaded local clathrate mismatch");
        assert_eq!(lw.land_species, before.land_species, "reloaded land species mismatch");
        assert_eq!(lw.ocean_species, before.ocean_species, "reloaded ocean species mismatch");
        assert_eq!(lw.soil_microbe, before.soil_microbe, "reloaded microbe mismatch");
        assert_eq!(lw.mantle_u, before.mantle_u, "reloaded mantle u mismatch");
        assert_eq!(lw.n2o_ppb, before.n2o_ppb, "reloaded n2o mismatch");
        assert_eq!(lw.moon_phase, before.moon_phase, "reloaded moon mismatch");
        assert_eq!(lw.geo_solar, before.geo_solar, "reloaded geo mismatch");
        assert_eq!(lw.civ_wealth, before.civ_wealth, "reloaded wealth mismatch");
        assert_eq!(lw.civ_pollution, before.civ_pollution, "reloaded pollution mismatch");
        assert_eq!(lw.civ_unrest, before.civ_unrest, "reloaded unrest mismatch");
        assert_eq!(lw.precip_conv, before.precip_conv, "reloaded pconv mismatch");
        assert_eq!(lw.ice_basal_melt, before.ice_basal_melt, "reloaded bmelt mismatch");
        assert_eq!(lw.snow_albedo, before.snow_albedo, "reloaded salb mismatch");
        assert_eq!(lw.soil_salinity, before.soil_salinity, "reloaded salinity mismatch");
        assert_eq!(lw.land_species_age, before.land_species_age, "reloaded ls age mismatch");
        assert_eq!(lw.litho_strength, before.litho_strength, "reloaded litho mismatch");
        assert_eq!(lw.toxicity, before.toxicity, "reloaded toxicity mismatch");
        assert_eq!(lw.scenario, before.scenario, "reloaded scenario mismatch");
        assert_eq!(lw.plankton, before.plankton, "reloaded plankton mismatch");
        assert_eq!(lw.soil_c_slow, before.soil_c_slow, "reloaded soil carbon mismatch");
        assert_eq!(lw.plate_omega, before.plate_omega, "reloaded plate omega mismatch");
        assert_eq!(lw.hotspot_center, before.hotspot_center, "reloaded hotspot mismatch");
        w = lw;
        let (pl, fi, sc, fire, exp, _nutr) = w.biosphere_stats();
        let m = &w.last_metrics;
        let k = w.plate_count as usize;
        let mean_speed = (0..k)
            .map(|p| {
                let x = w.plate_omega[3 * p];
                let y = w.plate_omega[3 * p + 1];
                let z = w.plate_omega[3 * p + 2];
                (x * x + y * y + z * z).sqrt() * 6371.0
            })
            .sum::<f32>()
            / k.max(1) as f32;
        let stats = (m.mean_temp_c, w.co2_ppm, pl, sc as f64);
        if first_stats.is_none() {
            first_stats = Some(stats);
        }
        let drift = prev_stats.map(|(t0, c0, p0, s0)| {
            format!(
                "ΔT {:+.2} ΔCO2 {:+.0} Δplankton {:+.2} ΔsoilC {:+.0}",
                stats.0 - t0, stats.1 - c0, stats.2 - p0, stats.3 - s0
            )
        }).unwrap_or_default();
        println!(
            "SEG {:02}: tick {:5} · T={:.2}°C CO2={:.0} ice={:.1}% biomass={:.0}·pl={:.2}·fish={:.2}·soilC={:.0}·fire={:.2}%·exp={:.1}·cycle={:.2}/{}·drift={:.1}km/y · save {:.0}ms ({:.1}MB) load {:.0}ms · seg {:.1}s · {drift}",
            seg_idx, w.tick, m.mean_temp_c, w.co2_ppm, m.ice_fraction * 100.0, m.total_biomass_gt,
            pl, fi, sc, fire * 100.0, exp, w.supercontinent_index, w.supercontinent_state, mean_speed,
            save_ms, size as f64 / (1024.0 * 1024.0), load_ms, seg_start.elapsed().as_secs_f64()
        );
        saves.push((path, w.tick));
        last_tick = Some(w.tick);
        prev_stats = Some(stats);
    }
    check_invariants(&w, "final");
    assert!(saves.len() >= 2, "need at least two checkpoints for corruption fallback");

    // Corrupt the newest checkpoint and prove fallback to the previous valid one.
    let (newest, newest_tick) = saves.last().unwrap().clone();
    let (prev_path, prev_tick) = saves[saves.len() - 2].clone();
    let mut bytes = std::fs::read(&newest).expect("read newest");
    let last = bytes.len() - 3;
    bytes[last] ^= 0xFF;
    std::fs::write(&newest, bytes).expect("corrupt newest");
    let fallback = persist::load_latest(&dir, "soak").expect("load fallback").expect("fallback present");
    assert_eq!(fallback.world.tick, prev_tick, "fallback should be previous checkpoint ({} != {})", fallback.world.tick, prev_tick);
    assert_eq!(fallback.path, prev_path);
    check_invariants(&fallback.world, "fallback");
    println!(
        "RECOVERY OK: corrupted newest tick {} skipped, fell back to tick {}",
        newest_tick, prev_tick
    );

    if let (Some(a), Some(b)) = (first_stats, prev_stats) {
        println!(
            "CONVERGENCE: first T={:.2} CO2={:.0} plankton={:.2} soilC={:.0} → last T={:.2} CO2={:.0} plankton={:.2} soilC={:.0} (ΔT {:+.2}, ΔCO2 {:+.0})",
            a.0, a.1, a.2, a.3, b.0, b.1, b.2, b.3, b.0 - a.0, b.1 - a.1
        );
    }
    println!(
        "PERF: avg step {:.2} ms · max step {:.2} ms · {} ticks · checks passed",
        tick_ms_total / tick_count.max(1) as f64, tick_ms_max, tick_count
    );
    let _ = last_tick;
    let _ = std::fs::remove_dir_all(&dir);
    println!("SOAK OK");
}
