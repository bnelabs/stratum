// scratch: melt sliver profile along the basalt continuation path
use stratum_core::thermo;
fn main() {
    let bulk = thermo::bulk_from_wt_pct(&[
        ("SiO2".to_string(), 50.5), ("Al2O3".to_string(), 14.5), ("CaO".to_string(), 11.0),
        ("MgO".to_string(), 9.0), ("FeO".to_string(), 10.0), ("Na2O".to_string(), 2.6),
        ("K2O".to_string(), 0.2), ("H2O".to_string(), 2.2),
    ]).unwrap();
    let sys = thermo::active_system(&bulk);
    let melt_idx = (sys.groups.len() - 1) as i64;
    let mut prev: Option<Vec<Vec<f64>>> = None;
    let mut out = String::new();
    for t_c in (850..=1300).step_by(25) {
        let t = t_c as f64 + 273.15;
        let c = sys.gibbs_at(t, 5e8);
        let sol = stratum_core::solver::minimize_solutions(
            &sys.matrix, &sys.bulk, &c, &sys.groups, &sys.models, t, 5e8, prev.as_deref(),
        ).unwrap();
        prev = Some(sol.x.clone());
        let melt: f64 = sol.col_group.iter().zip(sol.amounts.iter())
            .filter(|(g, _)| **g == melt_idx).map(|(_, v)| v).sum();
        out.push_str(&format!("{t_c}:{melt:.4} "));
    }
    println!("{out}");
}
