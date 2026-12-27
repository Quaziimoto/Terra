use planet_core::world::carbonate_surface;
fn main() {
    for &(dic, alk, t, s) in &[(2050.0f32,2300.0f32,15.0f32,35.0f32),(2050.0,2350.0,15.0,35.0),(1960.0,2320.0,5.0,34.0),(2100.0,2400.0,25.0,36.0),(2200.0,2450.0,10.0,35.0),(2050.0,2300.0,15.0,30.0)] {
        let (ph, om, co3, pco2) = carbonate_surface(dic, alk, t, s);
        println!("dic {dic} alk {alk} T {t} S {s} -> pH {ph:.3} Omega {om:.2} CO3 {co3:.0} pCO2 {pco2:.0}");
    }
}
