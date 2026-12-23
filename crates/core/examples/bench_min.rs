// scratch: how expensive is one brute-force minimize on a realistic column set?
use stratum_core::thermo;
fn main() {
    let bulk = thermo::bulk_from_wt_pct(&[
        ("SiO2".to_string(), 50.5), ("Al2O3".to_string(), 14.5), ("CaO".to_string(), 11.0),
        ("MgO".to_string(), 9.0), ("FeO".to_string(), 10.0), ("Na2O".to_string(), 2.6),
        ("K2O".to_string(), 0.2), ("H2O".to_string(), 2.2),
    ]).unwrap();
    let sys = thermo::active_system(&bulk);
    let t = 1133.15; let p = 5e8;
    let c = sys.gibbs_at(t, p);
    let n = c.len(); let m = sys.bulk.len();
    // realistic column set: pure endmembers + 8 group pseudo-columns (uniform x)
    let pure = sys.pure_columns();
    let mut cols: Vec<Vec<f64>> = pure.iter().map(|&j| sys.matrix.iter().map(|r| r[j]).collect()).collect();
    let mut cg: Vec<f64> = pure.iter().map(|&j| c[j]).collect();
    for (k, g) in sys.groups.iter().enumerate() {
        let mut col = vec![0.0; m];
        let x = 1.0 / g.len() as f64;
        for &j in g { for r in 0..m { col[r] += x * sys.matrix[r][j]; } }
        cols.push(col);
        cg.push(c[g[0]] + 1e4 * k as f64);
    }
    // first solve a real point to obtain a FEASIBLE column set of realistic
    // size; timing an infeasible set would measure the wrong thing
    let sol = stratum_core::solver::minimize_solutions(
        &sys.matrix, &sys.bulk, &c, &sys.groups, &sys.models, t, p, None,
    ).unwrap();
    let cols = sol.col_comp.clone();
    let cg = sol.col_g.clone();
    eprintln!("feasible column set: n={} m={}", cols.len(), m);
    let rows: Vec<Vec<f64>> = (0..m).map(|r| cols.iter().map(|col| col[r]).collect()).collect();
    let t0 = std::time::Instant::now();
    const REPS: u32 = 20;
    let mut best = f64::INFINITY;
    for _ in 0..REPS {
        let s = stratum_core::solver::minimize(&rows, &sys.bulk, &cg).unwrap();
        best = best.min(s.amounts.iter().enumerate().map(|(j, a)| cg[j] * a).sum());
    }
    println!("n={n} m={m} C(n,m)={} per-minimize={:.1} ms", binom(n, m), t0.elapsed().as_secs_f64() * 1000.0 / REPS as f64);
    // simplex vs enumeration on the same feasible set
    let e = stratum_core::solver::minimize_enum_pub(&rows, &sys.bulk, &cg).unwrap();
    let oe: f64 = e.amounts.iter().enumerate().map(|(j, v)| cg[j] * v).sum();
    let t1 = std::time::Instant::now();
    let s = stratum_core::solver::minimize_simplex_pub(&rows, &sys.bulk, &cg);
    let dt = t1.elapsed().as_secs_f64() * 1000.0;
    match &s {
        Ok(ss) => {
            let os: f64 = ss.amounts.iter().enumerate().map(|(j, v)| cg[j] * v).sum();
            println!("enum obj={oe:.6} simplex obj={os:.6} simplex_ms={dt:.3}");
            let da: f64 = e.amounts.iter().zip(ss.amounts.iter()).map(|(x, y)| (x - y).abs()).sum();
            println!("amount L1 diff={da:.6}  enum_amt={:?} simp_amt={:?}",
                e.amounts.iter().map(|v| (v*1e4).round()/1e4).collect::<Vec<f64>>(),
                ss.amounts.iter().map(|v| (v*1e4).round()/1e4).collect::<Vec<f64>>());
        }
        Err(err) => println!("simplex Err: {err} (enum obj={oe:.6}, {dt:.3} ms)"),
    }
}
fn binom(n: usize, k: usize) -> u128 {
    let mut r = 1u128;
    for i in 0..k { r = r * (n - i) as u128 / (i + 1) as u128; }
    r
}
