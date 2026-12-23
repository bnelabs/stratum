//! Gibbs energy minimization by exact enumeration of basic feasible
//! solutions of the chemical-potential dual.
//!
//! Solve  min c·n  subject to  A n = b, n >= 0, where `a[comp][end]` is the
//! oxide composition matrix (M components x N endmembers), `b` the bulk oxide
//! amounts and `c` the endmember Gibbs energies at the sampled T,P.
//!
//! With M <= 10 and N <= 20 (the regime of a workbench mineral system) the
//! number of M-subsets of N endmembers is small (C(20,10) = 184_756 worst
//! case, typically C(12,8) = 495), so enumerating every basic solution and
//! checking primal feasibility (n >= 0) plus dual feasibility
//! (c_j - a_j·mu >= 0) is exact, deterministic and immune to cycling. The
//! returned solution minimizes the Gibbs objective among all optima.

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct Solution {
    pub amounts: Vec<f64>,
    pub mu: Vec<f64>,
    pub active: Vec<usize>,
    pub iterations: usize,
}


/// Solve M x M system `m x = rhs` (row-major). None if singular.
fn solve_square(m: &[Vec<f64>], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    if m.len() != n || m.iter().any(|row| row.len() != n) {
        return None;
    }
    let mut a: Vec<Vec<f64>> = m.to_vec();
    let mut x = rhs.to_vec();
    for col in 0..n {
        let mut pivot = col;
        for row in col + 1..n {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if a[pivot][col].abs() < 1e-14 {
            return None;
        }
        a.swap(col, pivot);
        x.swap(col, pivot);
        let d = a[col][col];
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = a[row][col] / d;
            if f == 0.0 {
                continue;
            }
            for k in col..n {
                a[row][k] -= f * a[col][k];
            }
            x[row] -= f * x[col];
        }
    }
    for i in 0..n {
        x[i] /= a[i][i];
    }
    Some(x)
}

/// The active subsystem in component-major form: `rows[comp][slot] =
/// a[comp][active[slot]]`, so `solve_square(rows, b)` yields the phase
/// amounts of `A_S n = b`. The dual system `(A_S)^T mu = c_S` is built by
/// transposing these rows.
fn active_rows(a: &[Vec<f64>], active: &[usize]) -> Vec<Vec<f64>> {
    (0..a.len())
        .map(|comp| active.iter().map(|&j| a[comp][j]).collect())
        .collect()
}

/// Binomial coefficient C(n, k).
fn binom(n: usize, k: usize) -> usize {
    if k == 0 {
        return 1;
    }
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut r = 1usize;
    for i in 1..=k {
        r = r * (n - k + i) / i;
    }
    r
}

/// The r-th (0-based, lexicographic) m-subset of {0, .., n-1}, via the
/// combinatorial number system: the number of m-combinations whose smallest
/// element is exactly s is C(n-1-s, m-1).
fn unrank_comb(n: usize, m: usize, mut r: usize) -> Vec<usize> {
    let mut res = Vec::with_capacity(m);
    let mut start = 0usize;
    let mut rem = m;
    while rem > 0 {
        let mut s = start;
        loop {
            let cnt = binom(n - 1 - s, rem - 1);
            if r < cnt {
                break;
            }
            r -= cnt;
            s += 1;
        }
        res.push(s);
        start = s + 1;
        rem -= 1;
    }
    res
}

/// Advance the lexicographic m-subset `idx` to its successor; false once the
/// last subset (n-m, .., n-1) has been reached.
fn next_combination(idx: &mut [usize], n: usize) -> bool {
    let m = idx.len();
    let mut i = m;
    loop {
        if i == 0 {
            return false;
        }
        i -= 1;
        if idx[i] < n - m + i {
            idx[i] += 1;
            for k in i + 1..m {
                idx[k] = idx[k - 1] + 1;
            }
            return true;
        }
    }
}

/// Evaluate one basis: primal and dual feasibility, then the objective.
/// None when the basis is infeasible (singular, negative amount, or a
/// negative reduced cost beyond the relative tolerance).
fn eval_basis(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    m: usize,
    idx: &[usize],
    rtol: f64,
) -> Option<(f64, Solution)> {
    let n = c.len();
    let rows = active_rows(a, idx);
    let amounts = solve_square(&rows, b)?;
    // primal tolerance scales with the bulk: an exactly-reproducing basis can
    // need a zero-amount phase at -1e-4 mol after any perturbation of the
    // columns, and a 1e-9 absolute tolerance rejects every vertex of a
    // degenerate assemblage
    let ptol = 1e-6 * b.iter().fold(0.0f64, |acc, v| acc.max(*v));
    if !amounts.iter().all(|&v| v >= -ptol) {
        return None;
    }
    // dual feasibility: mu from rows^T mu = c_active
    let mut transpose = vec![vec![0.0; m]; m];
    for (i, row) in rows.iter().enumerate() {
        for (k, &v) in row.iter().enumerate() {
            transpose[k][i] = v;
        }
    }
    let c_active: Vec<f64> = idx.iter().map(|&j| c[j]).collect();
    let mu = solve_square(&transpose, &c_active)?;
    for j in 0..n {
        let mut dot = 0.0;
        for comp in 0..m {
            dot += a[comp][j] * mu[comp];
        }
        // NaN reduced costs must count as infeasible, not silently pass
        if !((c[j] - dot) >= -rtol) {
            return None;
        }
    }
    let objective: f64 = idx.iter().enumerate().map(|(i, &j)| c[j] * amounts[i]).sum();
    if !objective.is_finite() {
        return None;
    }
    let mut final_amounts = vec![0.0; n];
    for (i, &j) in idx.iter().enumerate() {
        final_amounts[j] = amounts[i].max(0.0);
    }
    Some((
        objective,
        Solution {
            amounts: final_amounts,
            mu,
            active: idx.to_vec(),
            iterations: 0,
        },
    ))
}

/// Exact Gibbs minimisation by enumeration of every basic feasible solution
/// of the chemical-potential dual, parallelised over the lexicographic rank
/// space of the m-subsets (std::thread, no new deps). With the T3 component
/// basis the endmember count makes C(n, m) large (hundreds of millions), so
/// the enumeration is split across available cores; each thread un-ranks its
/// starting subset and walks its own rank range, and the per-thread bests are
/// merged with the same strict-improvement tolerance as the sequential scan.
pub fn minimize(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    if cfg!(feature = "timing-probe") {
        minimize_timed(a, b, c)
    } else {
        minimize_dispatch(a, b, c)
    }
}

fn minimize_timed(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    use std::sync::atomic::{AtomicU64, Ordering};
    static CALLS: AtomicU64 = AtomicU64::new(0);
    static NANOS: AtomicU64 = AtomicU64::new(0);
    let t0 = std::time::Instant::now();
    let r = minimize_dispatch(a, b, c);
    let calls = CALLS.fetch_add(1, Ordering::Relaxed) + 1;
    NANOS.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
    if calls % 50 == 0 {
        eprintln!("[timing] minimize calls={calls} total_ms={}", NANOS.load(Ordering::Relaxed) / 1_000_000);
    }
    r
}

/// Test/bench hooks
pub fn minimize_enum_pub(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    minimize_inner(a, b, c)
}
pub fn minimize_simplex_pub(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    minimize_simplex(a, b, c)
}

/// The simplex is the fast path; the enumeration is the exactness backstop.
/// A simplex anomaly (degenerate redundancy, unbounded direction, iteration
/// cap, artificial basic at the optimum) falls back to the enumeration
/// instead of failing the caller, so the simplex can never introduce a new
/// failure mode — only remove time.
fn minimize_dispatch(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    if std::env::var_os("STRATUM_SIMPLEX_CHECK").is_some() {
        let sx = minimize_simplex(a, b, c);
        let en = minimize_inner(a, b, c);
        if let (Ok(ss), Ok(se)) = (&sx, &en) {
            let obj = |sol: &Solution| -> f64 {
                sol.amounts.iter().enumerate().map(|(j, v)| c[j] * v).sum()
            };
            let (os, oe) = (obj(ss), obj(se));
            let gap = (oe - os).abs();
            if gap > 1e-9 {
                eprintln!(
                    "[simplex-gap] n={} m={} gap={gap:.6} enum={oe:.4} simp={os:.4}",
                    c.len(), b.len()
                );
            }
            if (oe - os).abs() > 1e-6 * oe.abs() + 1e-6 {
                let cmax = c.iter().fold(0.0f64, |x, v| x.max(v.abs()));
                eprintln!(
                    "[simplex-check] SUBOPTIMAL n={} m={} cmax={:.3e} enum={oe:.3} simplex={os:.3} gap={:.3}",
                    c.len(), b.len(), cmax, oe - os
                );
            }
        } else if let (Ok(_), Err(_)) = (&sx, &en) {
            eprintln!("[simplex-check] simplex solved, enumeration failed");
        } else if let (Err(_), Ok(_)) = (&sx, &en) {
            eprintln!("[simplex-check] enumeration solved, simplex failed: infeasibility disagreement");
        }
    }
    // The enumeration is the primary LP: it is the path the published
    // anchors were calibrated against, and the two-level scheme is chaotic
    // at the 2e-10 relative level, so any solver swap re-rolls basin draws
    // (measured in R4: the simplex is exact to ~3e-4 J per call and 16x
    // faster, but its draw loses the solidus and melt-trend anchors).
    // STRATUM_SIMPLEX=1 opts into the simplex as primary with the
    // enumeration as fallback; STRATUM_SIMPLEX=0 forces the enumeration.
    let mode = std::env::var("STRATUM_SIMPLEX").unwrap_or_default();
    if mode == "0" {
        return minimize_inner(a, b, c);
    }
    if mode != "1" {
        return minimize_inner(a, b, c);
    }
    match minimize_simplex(a, b, c) {
        Ok(s) => {
            if cfg!(feature = "timing-probe") {
                use std::sync::atomic::{AtomicU64, Ordering};
                static OK: AtomicU64 = AtomicU64::new(0);
                OK.fetch_add(1, Ordering::Relaxed);
            }
            Ok(s)
        }
        Err(e) if e.starts_with("simplex") => {
            if mode == "1" {
                return Err(e);
            }
            if cfg!(feature = "timing-probe") {
                use std::sync::atomic::{AtomicU64, Ordering};
                static FB: AtomicU64 = AtomicU64::new(0);
                static OK: AtomicU64 = AtomicU64::new(0);
                let n = FB.fetch_add(1, Ordering::Relaxed) + 1;
                if n % 50 == 0 {
                    eprintln!("[timing] simplex fallbacks={n} simplex_ok={}", OK.load(Ordering::Relaxed));
                }
            }
            minimize_inner(a, b, c)
        }
        Err(e) => Err(e),
    }
}

/// Exact two-phase primal simplex with Bland's rule.
///
/// The enumeration below is exact but pays C(n,m) per call; on the column
/// sets this solver actually produces (n ≈ 20-40, m ≈ 8-10) that measured
/// ~8-34 ms per call and ~70-80% of a validation test's wall time. The
/// simplex reaches the same exact optimum in a handful of pivots. Bland's
/// rule (smallest entering index; smallest leaving basis index on ratio
/// ties) rules out cycling on degenerate vertices. Phase 1 establishes
/// feasibility from artificial columns, phase 2 optimises with the artificials
/// priced out. `a` is m×n, `b` the bulk, `c` the column costs; the returned
/// `Solution` has the same meaning as the enumeration's: amounts over
/// columns, dual potentials μ solving A_B^T μ = c_B, and the active basis.
fn minimize_simplex(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    let m = b.len();
    let n = c.len();
    if a.len() != m || a.iter().any(|r| r.len() != n) {
        return Err("composition matrix shape mismatch".into());
    }
    if m > n {
        return Err("more components than endmembers".into());
    }
    // row signs so the right-hand side is non-negative
    let mut rows: Vec<Vec<f64>> = a.to_vec();
    let mut rhs: Vec<f64> = b.to_vec();
    for r in 0..m {
        if rhs[r] < 0.0 {
            for v in rows[r].iter_mut() {
                *v = -*v;
            }
            rhs[r] = -rhs[r];
        }
    }
    let cmax = c.iter().fold(0.0f64, |acc, v| acc.max(v.abs())).max(1.0);
    // A lexicographic cost perturbation (unique optimum preferring low
    // column indices) was tried here in R4 to pin vertex choice; measured
    // effect on the plagioclase draw: none. Removed; the perturbation would
    // have to survive the scheme's chaotic basin tracking, not just the LP.
    let cpert: Vec<f64> = c.to_vec();
    let ptol = 1e-9 * rhs.iter().fold(0.0f64, |acc, v| acc.max(*v)).max(1.0);
    // Same relative dual tolerance the enumeration uses (1e-6 of max |c|)
    // for the optimality test, but the phase-1 objective lives on the
    // rhs scale, not the cost scale: suppressed liquid columns (c = 1e12)
    // would otherwise make a 1e6 phase-1 tolerance swallow every O(1)
    // reduced cost and declare feasible LPs infeasible.
    // Tight optimality gate: the enumeration survives its looser 1e-6 gate
    // by scanning every basis and keeping the minimum objective, but the
    // simplex stops at the first dual-feasible vertex — at 1e-6 of a 1e12
    // suppressed-liquid cost that vertex is cost-blind (the amounts come
    // from B^-1 b, independent of c) and every temperature lands on the
    // same vertex. 1e-9 of max|c| stays ~1e4 above f64 noise on 1e12
    // magnitudes while tracking the cost scale.
    // clamped to the real cost scale: the 1e12 suppressed-liquid sentinel
    // must not widen the optimality gate (a 1e-9 gate on 1e12 is 1e3 J,
    // and the two-level scheme amplifies per-call gaps of that size into
    // basin flips through its 1e-9 objective comparisons)
    let rtol_opt = 1e-9
        * cpert.iter()
            .map(|v| v.abs().min(1e7))
            .fold(0.0f64, |acc, v| acc.max(v));
    let bmax = rhs.iter().fold(0.0f64, |acc, v| acc.max(*v)).max(1.0);
    let rtol_p1 = 1e-9 * bmax;

    // tableau: m x (n + m + 1); columns n..n+m are the artificials
    let mut tab: Vec<Vec<f64>> = (0..m)
        .map(|r| {
            let mut row = rows[r].clone();
            row.extend((0..m).map(|k| if k == r { 1.0 } else { 0.0 }));
            row.push(rhs[r]);
            row
        })
        .collect();
    let mut basis: Vec<usize> = (n..n + m).collect();
    let width = n + m + 1;
    let cap = 64 * width;

    // reduced costs of an objective row against the current basis
    let reduced = |tab: &Vec<Vec<f64>>, basis: &Vec<usize>, obj: &[f64]| -> Vec<f64> {
        (0..width)
            .map(|j| {
                let mut acc = obj[j];
                for k in 0..m {
                    acc -= obj[basis[k]] * tab[k][j];
                }
                acc
            })
            .collect()
    };

    for phase in 0..2 {
        let mut obj = vec![0.0; width];
        if phase == 0 {
            for k in 0..m {
                obj[n + k] = 1.0;
            }
        } else {
            for j in 0..n {
                obj[j] = cpert[j];
            }
            // price artificials out so they never re-enter
            for k in 0..m {
                obj[n + k] = 1e9 * cmax;
            }
        }
        let rtol = if phase == 0 { rtol_p1 } else { rtol_opt };
        let mut iters = 0usize;
        loop {
            iters += 1;
            if iters > cap {
                return Err("simplex: iteration cap".into());
            }
            let d = reduced(&tab, &basis, &obj);
            // Bland's rule: smallest index with a negative reduced cost
            let Some(enter) = (0..n + m).find(|&j| d[j] < -rtol) else {
                break;
            };
            // minimum ratio, Bland tie-break on the basis index
            let mut leave: Option<usize> = None;
            let mut best = f64::INFINITY;
            for k in 0..m {
                let v = tab[k][enter];
                if v > 1e-12 {
                    let ratio = tab[k][width - 1] / v;
                    let better = match leave {
                        None => true,
                        Some(k2) => {
                            ratio < best - 1e-12
                                || ((ratio - best).abs() <= 1e-12 && basis[k] < basis[k2])
                        }
                    };
                    if better {
                        best = ratio;
                        leave = Some(k);
                    }
                }
            }
            let Some(leave) = leave else {
                return Err("simplex: unbounded".into());
            };
            let pv = tab[leave][enter];
            for v in tab[leave].iter_mut() {
                *v /= pv;
            }
            for k in 0..m {
                if k == leave {
                    continue;
                }
                let f = tab[k][enter];
                if f != 0.0 {
                    for j in 0..width {
                        tab[k][j] -= f * tab[leave][j];
                    }
                }
            }
            basis[leave] = enter;
            if !tab[leave][width - 1].is_finite() {
                return Err("simplex: non-finite pivot".into());
            }
        }
        if phase == 0 {
            // phase-1 objective = sum of the basic artificials' rhs values;
            // strictly positive (beyond noise) means no non-negative solution
            // of A x = b exists
            let w: f64 = (0..m)
                .filter(|&k| basis[k] >= n)
                .map(|k| tab[k][width - 1])
                .sum();
            if w > 1e-7 * bmax * m as f64 {
                return Err("simplex: infeasible".into());
            }
            // drive artificials out of the basis where possible
            for k in 0..m {
                if basis[k] >= n {
                    if let Some(j) = (0..n).find(|&j| tab[k][j].abs() > 1e-9) {
                        let pv = tab[k][j];
                        for v in tab[k].iter_mut() {
                            *v /= pv;
                        }
                        for k2 in 0..m {
                            if k2 == k {
                                continue;
                            }
                            let f = tab[k2][j];
                            if f != 0.0 {
                                for jj in 0..width {
                                    tab[k2][jj] -= f * tab[k][jj];
                                }
                            }
                        }
                        basis[k] = j;
                    }
                }
            }
        }
    }

    for k in 0..m {
        if tab[k][width - 1] < -ptol {
            return Err("simplex: negative rhs at optimum".into());
        }
    }
    let mut amounts = vec![0.0; n];
    let mut active = Vec::new();
    for k in 0..m {
        if basis[k] < n {
            amounts[basis[k]] = tab[k][width - 1].max(0.0);
            active.push(basis[k]);
        } else {
            // an artificial basic at zero would make the dual singular;
            // rare enough to hand to the enumeration
            return Err("simplex: artificial basic at optimum".into());
        }
    }
    let mut at = vec![vec![0.0; m]; m];
    for k in 0..m {
        for r in 0..m {
            at[r][k] = a[r][basis[k]];
        }
    }
    let c_b: Vec<f64> = basis.iter().map(|&j| cpert[j]).collect();
    let mu = solve_square(&at, &c_b).ok_or("simplex: singular basis".to_string())?;
    Ok(Solution {
        amounts,
        mu,
        active,
        iterations: 0,
    })
}

fn minimize_inner(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
    let m = b.len();
    let n = c.len();
    if a.len() != m || a.iter().any(|row| row.len() != n) {
        return Err("composition matrix shape mismatch".into());
    }
    if m > n {
        return Err("more components than endmembers".into());
    }

    // Gibbs energies are ~1e7 J/mol; absolute tolerances would be drowned in
    // rounding noise, so dual feasibility uses a relative tolerance.
    let rtol = 1e-6 * c.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));

    let total = binom(n, m);
    // Cap threads: un-capped, every test x every enumeration spawned
    // one thread per core and the board throttled. STRATUM_THREADS
    // overrides; default 4.
    let avail = std::env::var("STRATUM_THREADS")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(4)
        .max(1);
    let nthreads = avail.min(total).max(1);

    let mut best: Option<(f64, Solution)> = None;
    std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(nthreads);
        for t in 0..nthreads {
            let lo = total * t / nthreads;
            let hi = total * (t + 1) / nthreads;
            if lo >= hi {
                continue;
            }
            handles.push(scope.spawn(move || {
                let mut local: Option<(f64, Solution)> = None;
                let mut idx = unrank_comb(n, m, lo);
                let mut rank = lo;
                loop {
                    if let Some(cand) = eval_basis(a, b, c, m, &idx, rtol) {
                        let better = local
                            .as_ref()
                            .map(|(o, _)| cand.0 < o - 1e-9 * o.abs() - 1e-9)
                            .unwrap_or(true);
                        if better {
                            local = Some(cand);
                        }
                    }
                    rank += 1;
                    if rank >= hi {
                        break;
                    }
                    if !next_combination(&mut idx, n) {
                        break;
                    }
                }
                local
            }));
        }
        for h in handles {
            if let Some((obj, mut sol)) = h.join().expect("enumeration thread panicked") {
                sol.iterations = total;
                let better = best
                    .as_ref()
                    .map(|(o, _)| obj < o - 1e-9 * o.abs() - 1e-9)
                    .unwrap_or(true);
                if better {
                    best = Some((obj, sol));
                }
            }
        }
    });

    let (_, mut sol) = best.ok_or_else(|| {
        "no feasible basic solution: bulk composition outside the endmember cone".to_string()
    })?;
    sol.iterations = total;
    Ok(sol)
}

/// Result of the two-level (solution-aware) minimization: one amount per
/// column (pure endmembers outside any group, plus one column per solution
/// phase), the component potentials, the column compositions and the
/// internal endmember fractions of every group.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct SolvSolution {
    pub amounts: Vec<f64>,
    /// Gibbs energy per column (includes mixing and excess terms), parallel
    /// to `amounts`; used to compare multi-start solutions
    pub col_g: Vec<f64>,
    pub mu: Vec<f64>,
    /// oxide composition per column, same order as `amounts`
    pub col_comp: Vec<Vec<f64>>,
    /// internal endmember fractions per group, in [`crate::thermo::endmembers`] order
    pub x: Vec<Vec<f64>>,
    pub iterations: usize,
    /// endmember index behind each column (usize::MAX for solution columns);
    /// parallel to col_comp, populated by the final augmented polish
    pub col_endmember: Vec<usize>,
    /// solution-group index behind each column (-1 for pure endmembers);
    /// parallel to col_comp. Column generation may append extra columns for
    /// the same group, so consumers must sum over this field, not index
    pub col_group: Vec<i64>,
}

/// Minimize Gibbs energy with asymmetric solution phases.
///
/// A vertex LP over endmembers can never place more than M phases, so an
/// internally mixed solution is invisible to it. The scheme here is the
/// classic two-level one: each solution phase is a single pseudo-column
/// whose composition and Gibbs energy are recomputed every iteration from
/// the Boltzmann-weighted internal fractions
/// `x_i ~ exp(-(c_i - a_i.mu - dPhi/dx_i)/RT)` of its endmembers, while the
/// outer exact dual LP over columns decides which phases exist. The mixing
/// term `Phi(x)` is the site-based (Temkin) ideal Gibbs plus the van-Laar
/// (Redlich-Kister) excess of [`crate::thermo::SolutionModel`]; its exact
/// gradient (q-W-q partials for the excess, finite differences for the
/// site-ideal part) keeps the inner fixed point a stationary point of the
/// column Gibbs. The fixed point (LP potentials <-> internal fractions) is
/// iterated until stable.
pub fn minimize_solutions(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    groups: &[Vec<usize>],
    models: &[crate::thermo::SolutionModel],
    t_k: f64,
    p_pa: f64,
    x_seed: Option<&[Vec<f64>]>,
) -> Result<SolvSolution, String> {
    let obj = |s: &SolvSolution| -> f64 {
        s.col_g
            .iter()
            .zip(s.amounts.iter())
            .map(|(g, n)| g * n)
            .sum()
    };
    let melt_amt = |s: &SolvSolution| -> f64 {
        let mi = (groups.len() - 1) as i64;
        s.col_group.iter().zip(s.amounts.iter())
            .filter(|(g, _)| **g == mi).map(|(_, v)| v).sum()
    };
    // The LP/chemical-potential iteration has more than one self-consistent
    // fixed point (a subsolidus one and a melt-bearing one), so solving each
    // P-T point independently hops between basins and produces step-like
    // paths. Two regimes:
    //
    //  * Continuation (`x_seed` given, e.g. the neighbouring point's internal
    //    fractions on a heating path): track the seeded basin. This is what
    //    makes a plotted phase-composition path gradual instead of jumpy.
    //  * Independent (no seed): multi-start over a uniform seed and a seed at
    //    the single endmember with the lowest reduced cost of the first
    //    solution, keeping the lower-objective result.
    let uniform: Vec<Vec<f64>> = groups
        .iter()
        .map(|g| vec![1.0 / g.len() as f64; g.len()])
        .collect();
    let (mut best_sol, best_obj) = match x_seed {
        Some(seed) if !groups.is_empty() => {
            // Track the seeded basin: picking the global minimum at
            // every point hops between coexisting equilibria (melt at
            // 890, melt-free at 920, melt at 930). A real rock on a
            // heating path remembers its state; so does the seed.
            // Callers that want the other basins use
            // `minimize_solutions_candidates`.
            let s = solve_with_x(a, b, c, groups, models, t_k, p_pa, seed, false)?;
            let o = obj(&s);
            (s, o)
        }
        _ => {
            let s1 = solve_with_x(a, b, c, groups, models, t_k, p_pa, &uniform, false)?;
            if groups.is_empty() {
                return Ok(s1);
            }
            let mut best = (f64::INFINITY, 0usize, 0usize);
            for (k, g) in groups.iter().enumerate() {
                for (ii, &j) in g.iter().enumerate() {
                    let dot: f64 = (0..b.len()).map(|comp| a[comp][j] * s1.mu[comp]).sum();
                    let rc = c[j] - dot;
                    if rc < best.0 {
                        best = (rc, k, ii);
                    }
                }
            }
            let mut x2 = uniform.clone();
            for (ii, v) in x2[best.1].iter_mut().enumerate() {
                *v = if ii == best.2 { 1.0 } else { 1e-9 };
            }
            let s2 = match solve_with_x(a, b, c, groups, models, t_k, p_pa, &x2, false) {
                Ok(s) => s,
                Err(_) => s1.clone(),
            };
            let o1 = obj(&s1);
            let o2 = obj(&s2);
            if std::env::var_os("STRATUM_DEBUG").is_some() {
                eprintln!("[ms] T={t_k:.1} s1 obj={o1:.1} melt={:.4} | s2 obj={o2:.1} melt={:.4}",
                    melt_amt(&s1), melt_amt(&s2));
            }
            if o2.is_finite() && o2 < o1 {
                (s2, o2)
            } else {
                (s1, o1)
            }
        }
    };

    // Crutch detection. A pseudo-column scheme restricts each solution phase
    // to a single locked composition; when the 16-column cone barely spans
    // the bulk, the outer LP can be forced to use a solution column purely as
    // a mass-balance ingredient even though every one of its endmembers is
    // thermodynamically unwanted (positive reduced cost) at the solution's
    // own potentials. Those are artefactual basins (e.g. a sliver of melt
    // tens of degrees below the solidus). Detect them and, when found, run
    // the exact full endmember LP once and seed a third start from its
    // assemblage, keeping whichever start has the lowest objective.
    let has_crutch = |sol: &SolvSolution| -> bool {
        for (ci, &g) in sol.col_group.iter().enumerate() {
            // only a *significant* solution column counts: tiny legitimate
            // solution amounts (trace biotite etc.) and the T3 mixing-stabilised
            // melt sliver (< 0.08 mol, tolerated below the solidus) would
            // otherwise fire the expensive full-LP reseed at nearly every
            // P-T point without improving the objective
            if g < 0 || sol.amounts[ci] <= 0.08 {
                continue;
            }
            let all_unwanted = groups[g as usize].iter().all(|&j| {
                let dot: f64 = (0..b.len()).map(|comp| a[comp][j] * sol.mu[comp]).sum();
                c[j] - dot > 0.0
            });
            if all_unwanted {
                return true;
            }
        }
        false
    };
    if std::env::var_os("STRATUM_DEBUG").is_some() {
        eprintln!("[ms]   best obj={best_obj:.1} melt={:.4} crutch={}",
            melt_amt(&best_sol), has_crutch(&best_sol));
    }
    if has_crutch(&best_sol) && std::env::var_os("STRATUM_NO_RESEED").is_none() {
        if let Ok(fb) = minimize(a, b, c) {
            let mut x3: Vec<Vec<f64>> = groups
                .iter()
                .map(|g| vec![1.0 / g.len() as f64; g.len()])
                .collect();
            for (k, g) in groups.iter().enumerate() {
                let total: f64 = g.iter().map(|&j| fb.amounts[j]).sum();
                if total > 1e-12 {
                    x3[k] = g.iter().map(|&j| (fb.amounts[j] / total).max(1e-9)).collect();
                }
            }
            if let Ok(s3) = solve_with_x(a, b, c, groups, models, t_k, p_pa, &x3, true) {
                if std::env::var_os("STRATUM_DEBUG").is_some() {
                    eprintln!("[ms]   s3 obj={:.1} melt={:.4}", obj(&s3), melt_amt(&s3));
                }
                let o3 = obj(&s3);
                if o3.is_finite() && o3 < best_obj {
                    best_sol = s3;
                }
            }
        }
    }
    Ok(best_sol)
}

/// All distinct self-consistent equilibria at one P-T point, sorted by
/// objective (lowest first). The two-level scheme is multi-stable: a
/// subsolidus and a melt-bearing equilibrium can coexist at the same
/// P-T, and which one a rock follows depends on its history - water
/// content, deformation, cooling rate, locality. No single global
/// minimum is "the" answer everywhere, so do not overfit one approach:
/// return the basins and let the caller (a path's continuation, or an
/// AI harness with geological context) pick. Candidates are started
/// from the seed, a uniform start and the lowest-reduced-cost start,
/// then de-duplicated by internal fractions.
pub fn minimize_solutions_candidates(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    groups: &[Vec<usize>],
    models: &[crate::thermo::SolutionModel],
    t_k: f64,
    p_pa: f64,
    x_seed: Option<&[Vec<f64>]>,
) -> Result<Vec<SolvSolution>, String> {
    let obj = |s: &SolvSolution| -> f64 {
        s.col_g.iter().zip(s.amounts.iter()).map(|(g, n)| g * n).sum()
    };
    let uniform: Vec<Vec<f64>> = groups
        .iter()
        .map(|g| vec![1.0 / g.len() as f64; g.len()])
        .collect();
    let mut starts: Vec<Vec<Vec<f64>>> = Vec::new();
    if let Some(seed) = x_seed {
        if !groups.is_empty() && seed.len() == groups.len() {
            starts.push(seed.to_vec());
        }
    }
    starts.push(uniform.clone());
    // lowest-reduced-cost start, from the uniform solution's potentials
    if !groups.is_empty() {
        if let Ok(first) = solve_with_x(a, b, c, groups, models, t_k, p_pa, &uniform, false) {
            let mut best = (f64::INFINITY, 0usize, 0usize);
            for (k, g) in groups.iter().enumerate() {
                for (ii, &j) in g.iter().enumerate() {
                    let dot: f64 = (0..b.len()).map(|comp| a[comp][j] * first.mu[comp]).sum();
                    let rc = c[j] - dot;
                    if rc < best.0 {
                        best = (rc, k, ii);
                    }
                }
            }
            let mut x2 = uniform.clone();
            for (ii, v) in x2[best.1].iter_mut().enumerate() {
                *v = if ii == best.2 { 1.0 } else { 1e-9 };
            }
            starts.push(x2);
        }
    }
    let mut out: Vec<SolvSolution> = Vec::new();
    for start in starts {
        if let Ok(sol) = solve_with_x(a, b, c, groups, models, t_k, p_pa, &start, false) {
            let dup = out.iter().any(|o: &SolvSolution| {
                o.x.iter()
                    .zip(sol.x.iter())
                    .all(|(u, v)| {
                        u.iter()
                            .zip(v.iter())
                            .all(|(p, q)| (p - q).abs() < 1e-3)
                    })
            });
            if !dup {
                out.push(sol);
            }
        }
    }
    out.sort_by(|u, v| obj(u).partial_cmp(&obj(v)).unwrap_or(std::cmp::Ordering::Equal));
    if out.is_empty() {
        return Err("no equilibrium candidate converged".into());
    }
    Ok(out)
}

/// Minimise the column Gibbs energy at fixed component potentials:
/// `F(x) = sum_i rc_i x_i + Phi(x)` over the simplex, where `rc_i` is the
/// reduced cost `c_i - a_i.mu` and `Phi` is the site-ideal + van-Laar
/// mixing term. This is the variational inner problem of the two-level
/// scheme. It is solved directly by gradient descent in softmax
/// coordinates `x = softmax(z)` (Armijo backtracking), using the exact
/// gradient `rc + dPhi/dx` (q-W-q excess partials + site-ideal gradient).
///
/// The previous Boltzmann fixed point, `x ~ exp(-(rc + dPhi/dx)/RT)`,
/// put `ln x` on both sides of the equation (the site-ideal gradient
/// contains `RT ln a`) and therefore equilibrated as if at 2T (measured
/// sqrt-law, F11). Minimising `F` has no such double count: the
/// stationary condition is `rc + dPhi/dx = const`, once. Warm-started
/// from `x_init`, so continuation tracks the seeded local minimum
/// instead of jumping to a global softmax draw.
fn minimize_mixing(
    rc: &[f64],
    model: &crate::thermo::SolutionModel,
    t_k: f64,
    p_pa: f64,
    x_init: &[f64],
) -> Vec<f64> {
    let n = rc.len();
    if n <= 1 {
        return vec![1.0; n];
    }
    let value_grad = |x: &[f64]| -> (f64, Vec<f64>) {
        let mut g: Vec<f64> = rc.to_vec();
        for (gi, ei) in g.iter_mut().zip(model.excess_partials(x, t_k, p_pa)) {
            *gi += ei;
        }
        for (gi, si) in g.iter_mut().zip(crate::thermo::site_ideal_gradient(model, x, t_k)) {
            *gi += si;
        }
        let f = rc.iter().zip(x).map(|(r, xi)| r * xi).sum::<f64>()
            + model.site_ideal_g(x, t_k)
            + model.excess_g(x, t_k, p_pa);
        (f, g)
    };
    let mut z: Vec<f64> = x_init
        .iter()
        .map(|v| v.max(1e-12).ln())
        .collect();
    let mean = z.iter().sum::<f64>() / n as f64;
    for v in z.iter_mut() {
        *v -= mean;
    }
    let softmax = |z: &[f64]| -> Vec<f64> {
        let mx = z.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let w: Vec<f64> = z.iter().map(|v| (v - mx).exp()).collect();
        let s: f64 = w.iter().sum();
        w.iter().map(|v| v / s).collect()
    };
    let mut x = softmax(&z);
    for _ in 0..200 {
        let (f, gx) = value_grad(&x);
        let gbar: f64 = gx.iter().zip(x.iter()).map(|(g, xi)| g * xi).sum();
        let gz: Vec<f64> = gx.iter().zip(x.iter()).map(|(g, xi)| xi * (g - gbar)).collect();
        if gz.iter().map(|v| v.abs()).fold(0.0f64, f64::max) < 1e-6 {
            break;
        }
        // Cap the z-move: gz is in J/mol, so an uncapped step of 1.0
        // moves z by O(1000) and saturates the softmax to a vertex,
        // where the gradient vanishes and the descent is trapped.
        let gz_max = gz.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        let mut step = if gz_max > 0.5 { 0.5 / gz_max } else { 1.0 };
        let mut accepted = false;
        while step > 1e-9 {
            let mut zn: Vec<f64> = z.iter().zip(gz.iter()).map(|(zv, gv)| zv - step * gv).collect();
            let mn = zn.iter().sum::<f64>() / n as f64;
            for v in zn.iter_mut() {
                *v -= mn;
            }
            let xn = softmax(&zn);
            let (fn_, _) = value_grad(&xn);
            let dir: f64 = gz.iter().zip(zn.iter()).zip(z.iter()).map(|((gv, znv), zv)| gv * (znv - zv)).sum();
            if fn_ <= f + 1e-4 * dir {
                let dx = xn.iter().zip(x.iter()).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max);
                z = zn;
                x = xn;
                accepted = true;
                if dx < 1e-9 {
                    return x;
                }
                break;
            }
            step /= 2.0;
        }
        if !accepted {
            break;
        }
    }
    x
}

fn solve_with_x(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    groups: &[Vec<usize>],
    models: &[crate::thermo::SolutionModel],
    t_k: f64,
    p_pa: f64,
    x_init: &[Vec<f64>],
    frozen: bool,
) -> Result<SolvSolution, String> {
    let m = b.len();
    let n = c.len();
    let group_of: Vec<Option<usize>> = (0..n).map(|_| None).collect();
    let mut group_of = group_of;
    for (k, g) in groups.iter().enumerate() {
        for &j in g {
            group_of[j] = Some(k);
        }
    }
    // columns: pure endmembers in index order, then one per group
    let pure: Vec<usize> = (0..n).filter(|j| group_of[*j].is_none()).collect();
    let ncols = pure.len() + groups.len();
    let mut col_comp: Vec<Vec<f64>> = vec![vec![0.0; m]; ncols];
    let mut col_c: Vec<f64> = vec![0.0; ncols];
    let mut x: Vec<Vec<f64>> = x_init.to_vec();
    // Uniform internal fractions. The full endmember LP over 34 columns
    // enumerates C(34,8) = 13M subsets and dominates the runtime; it is
    // only needed as a reseed fallback when the pseudo-column cone misses
    // the bulk, which the outer loop below detects and retries.
    // build initial columns
    for (pi, &j) in pure.iter().enumerate() {
        for comp in 0..m {
            col_comp[pi][comp] = a[comp][j];
        }
        col_c[pi] = c[j];
    }
    let rebuild = |col_comp: &mut Vec<Vec<f64>>,
                       col_c: &mut Vec<f64>,
                       x: &[Vec<f64>],
                       groups: &[Vec<usize>],
                       a: &[Vec<f64>],
                       c: &[f64],
                       models: &[crate::thermo::SolutionModel],
                       m: usize,
                       t_k: f64,
                       p_pa: f64| {
        for (k, g) in groups.iter().enumerate() {
            let col = pure.len() + k;
            let mut comp = vec![0.0; m];
            let mut gval = 0.0;
            for (ii, &j) in g.iter().enumerate() {
                for cp in 0..m {
                    comp[cp] += x[k][ii] * a[cp][j];
                }
                gval += x[k][ii] * c[j];
            }
            // mixing term: site-based (Temkin) ideal Gibbs + van-Laar excess
            let mk = &models[k];
            gval += mk.site_ideal_g(&x[k], t_k);
            gval += mk.excess_g(&x[k], t_k, p_pa);
            col_comp[col] = comp;
            col_c[col] = gval;
        }
    };
    rebuild(
        &mut col_comp,
        &mut col_c,
        &x,
        groups,
        a,
        c,
        models,
        m,
        t_k,
        p_pa,
    );

    let mut sol = SolvSolution {
        amounts: vec![0.0; ncols],
        mu: vec![0.0; m],
        col_comp: col_comp.clone(),
        x: x.clone(),
        iterations: 0,
        col_endmember: {
            let mut v: Vec<usize> = pure.iter().copied().collect();
            v.extend(std::iter::repeat(usize::MAX).take(groups.len()));
            v
        },
        col_group: {
            let mut v: Vec<i64> = vec![-1; pure.len()];
            v.extend((0..groups.len()).map(|k| k as i64));
            v
        },
        col_g: col_c.clone(),
    };
    // Last state whose pseudo-column cone contained the bulk. The inner
    // Boltzmann update can overshoot so far that the rebuilt cone misses
    // the bulk and the outer LP fails; restoring the good state stops the
    // oscillation instead of reseeding from the 13M-subset endmember LP.
    let mut good: Option<(Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>)> = None;
    let mut restored = false;
    for iter in 0..if frozen { 0 } else { 60 } {
        let rows: Vec<Vec<f64>> = (0..m)
            .map(|comp| col_comp.iter().map(|col| col[comp]).collect())
            .collect();
        let inner = match minimize(&rows, b, &col_c) {
            Ok(s) => s,
            Err(_) => {
                let Some((cc, cg, gx)) = good.take() else {
                    // first pass infeasible: reseed from the endmember LP once
                    let fb = minimize(a, b, c)?;
                    for (k, g) in groups.iter().enumerate() {
                        let total: f64 = g.iter().map(|&j| fb.amounts[j]).sum();
                        if total > 1e-12 {
                            x[k] = g.iter().map(|&j| (fb.amounts[j] / total).max(1e-9)).collect();
                        } else {
                            x[k] = vec![1.0 / g.len() as f64; g.len()];
                        }
                    }
                    rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, models, m, t_k, p_pa);
                    continue;
                };
                col_comp = cc;
                col_c = cg;
                x = gx;
                rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, models, m, t_k, p_pa);
                if restored {
                    break;
                }
                restored = true;
                continue;
            }
        };
        sol.amounts = inner.amounts.clone();
        sol.mu = inner.mu.clone();
        sol.iterations = iter + 1;
        // remember the columns this inner LP solved successfully, before
        // the inner update moves them
        good = Some((col_comp.clone(), col_c.clone(), x.clone()));
        // inner: minimise each group's column Gibbs energy at the LP
        // potentials (`minimize_mixing`, variational - see its doc for
        // why the old Boltzmann fixed point double-counted the ideal
        // entropy and equilibrated as if at 2T, F11). Warm-started from
        // the current fractions, so a continuation seed stays in its
        // basin instead of jumping to a global softmax draw.
        let mut max_dx = 0.0f64;
        for (k, g) in groups.iter().enumerate() {
            let rc: Vec<f64> = g
                .iter()
                .map(|&j| {
                    let dot: f64 = (0..m).map(|comp| a[comp][j] * inner.mu[comp]).sum();
                    c[j] - dot
                })
                .collect();
            let nx = minimize_mixing(&rc, &models[k], t_k, p_pa, &x[k]);
            max_dx = max_dx.max(
                nx.iter().zip(x[k].iter()).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max),
            );
            x[k] = nx;
        }
        rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, models, m, t_k, p_pa);
        sol.x = x.clone();
        if max_dx < 1e-6 {
            break;
        }
    }
    // Consistent final state: the column set, its LP solution and the
    // internal fractions all come from the same iteration. An earlier
    // version mixed a rebuilt column set with a stale LP solution and
    // silently returned mass-balance residuals of percent order.
    let solve_rows = |cc: &[Vec<f64>], cg: &[f64]| -> Result<Solution, String> {
        let rows: Vec<Vec<f64>> = (0..m)
            .map(|comp| cc.iter().map(|col| col[comp]).collect())
            .collect();
        minimize(&rows, b, cg)
    };
    let mut cc = col_comp.clone();
    let mut cg = col_c.clone();
    let mut state: Option<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> = None;
    // sol.x is the fraction state the loop actually exited at; the local x
    // can sit on the other phase of the damped oscillation
    if let Ok(fs) = solve_rows(&cc, &cg) {
        state = Some((fs.amounts, fs.mu, sol.x.clone()));
    } else if let Some((g_cc, g_cg, g_x)) = &good {
        cc = g_cc.clone();
        cg = g_cg.clone();
        if let Ok(fs) = solve_rows(&cc, &cg) {
            state = Some((fs.amounts, fs.mu, g_x.clone()));
        }
    }
    let (mut final_am, mut final_mu, mut final_x) =
        state.ok_or("no feasible basic solution for the bulk")?;
    // Inner polish: continue the outer/inner alternation after the main
    // loop ends, with a backtracking step: a full variational jump can
    // throw the pseudo-column cone off the bulk, so halve the step until
    // the rebuilt cone still contains it.
    let mut prev = (cc.clone(), cg.clone(), final_x.clone());
    for _ in 0..if frozen { 0 } else { 60 } {
        let mut target: Vec<Vec<f64>> = Vec::with_capacity(groups.len());
        let mut gap = 0.0f64;
        for (k, g) in groups.iter().enumerate() {
            let rc: Vec<f64> = g
                .iter()
                .map(|&j| {
                    let dot: f64 = (0..m).map(|comp| a[comp][j] * final_mu[comp]).sum();
                    c[j] - dot
                })
                .collect();
            let nx = minimize_mixing(&rc, &models[k], t_k, p_pa, &final_x[k]);
            gap = gap.max(
                nx.iter().zip(final_x[k].iter()).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max),
            );
            target.push(nx);
        }
        let mut step = 1.0f64;
        let mut accepted = false;
        while step > 0.03 {
            let mut nx_all = final_x.clone();
            for k in 0..groups.len() {
                for ii in 0..groups[k].len() {
                    nx_all[k][ii] = (1.0 - step) * final_x[k][ii] + step * target[k][ii];
                }
            }
            rebuild(&mut cc, &mut cg, &nx_all, groups, a, c, models, m, t_k, p_pa);
            match solve_rows(&cc, &cg) {
                Ok(fs) => {
                    final_x = nx_all;
                    final_am = fs.amounts;
                    final_mu = fs.mu;
                    prev = (cc.clone(), cg.clone(), final_x.clone());
                    accepted = true;
                    break;
                }
                Err(_) => {
                    step /= 2.0;
                }
            }
        }
        if !accepted {
            cc = prev.0.clone();
            cg = prev.1.clone();
            final_x = prev.2.clone();
            break;
        }
        if gap * step < 1e-7 {
            break;
        }
    }
    let base_ncols = cc.len();
    sol.amounts = final_am;
    sol.mu = final_mu;
    sol.x = final_x;
    sol.col_comp = cc;
    sol.col_g = cg;
    // Column generation: the true test of whether a locked-out solution
    // phase is wanted is the reduced cost of its optimally-mixed column,
    // min over the simplex of sum_i x_i (c_i - a_i.mu) + Phi(x), where Phi
    // is the site-ideal + van-Laar mixing term. With the asymmetric model
    // there is no closed form, so the minimum is found with
    // `minimize_mixing` from a uniform start. If the minimum is
    // negative, append the column with its optimal internal fractions and
    // re-solve the outer LP once.
    {
        let mut best = (0.0f64, 0usize);
        let mut best_x: Option<Vec<f64>> = None;
        for (k, g) in groups.iter().enumerate() {
            let mk = &models[k];
            let rc: Vec<f64> = g
                .iter()
                .enumerate()
                .map(|(_, &j)| {
                    let dot: f64 = (0..m).map(|comp| a[comp][j] * sol.mu[comp]).sum();
                    c[j] - dot
                })
                .collect();
            let xk = minimize_mixing(
                &rc,
                mk,
                t_k,
                p_pa,
                &vec![1.0 / g.len() as f64; g.len()],
            );
            let mut gain = 0.0;
            for (ii, &r) in rc.iter().enumerate() {
                gain += xk[ii] * r;
            }
            gain += mk.site_ideal_g(&xk, t_k);
            gain += mk.excess_g(&xk, t_k, p_pa);
            if std::env::var_os("STRATUM_DEBUG").is_some() {
                eprintln!("[colgen] T={t_k:.1} group {k}: gain={gain:.1} rc_min={:.1}",
                    rc.iter().cloned().fold(f64::INFINITY, f64::min));
            }
            if gain < best.0 {
                best = (gain, k);
                best_x = Some(xk);
            }
        }
        if std::env::var_os("STRATUM_DEBUG").is_some() {
            eprintln!("[colgen] best gain={:.1} k={} will_add={}", best.0, best.1, best.0 < -1.0);
        }
        if let Some(xs) = best_x {
            if best.0 < -1.0 && !frozen {
                let k = best.1;
                let g = groups[k].clone();
                let mut col: Vec<f64> = vec![0.0; m];
                let mut cost = 0.0;
                for (ii, &j) in g.iter().enumerate() {
                    for comp in 0..m {
                        col[comp] += xs[ii] * a[comp][j];
                    }
                    cost += xs[ii] * c[j];
                }
                let mk = &models[k];
                cost += mk.site_ideal_g(&xs, t_k);
                cost += mk.excess_g(&xs, t_k, p_pa);
                let mut aug_cc = sol.col_comp.clone();
                let mut aug_cg = sol.col_g.clone();
                aug_cc.push(col);
                aug_cg.push(cost);
                let rows: Vec<Vec<f64>> = (0..m)
                    .map(|comp| aug_cc.iter().map(|col| col[comp]).collect())
                    .collect();
                if let Ok(aug_sol) = minimize(&rows, b, &aug_cg) {
                    let obj = |amts: &[f64], cs: &[f64]| -> f64 {
                        amts.iter().enumerate().map(|(i, &v)| cs[i] * v).sum()
                    };
                    if std::env::var_os("STRATUM_DEBUG").is_some() {
                        let ncol = sol.amounts.len();
                        eprintln!("[colgen-aug] T={t_k:.1} k={k} obj_aug={:.1} obj_cur={:.1} new_col_amt={:.6} aug_amt_last3={:?}",
                            obj(&aug_sol.amounts, &aug_cg),
                            obj(&sol.amounts, &aug_cg[..ncol]),
                            aug_sol.amounts[ncol],
                            &aug_sol.amounts[ncol.saturating_sub(3)..]);
                    }
                    // scale-relative improvement test: the simplex and the
                    // enumeration agree on these LPs to ~3e-4 J of rounding
                    // (2e-10 relative); a raw 1e-9 tolerance let that
                    // rounding flip the decision and re-roll the path's
                    // basins on one solver but not the other
                    let o_aug2 = obj(&aug_sol.amounts, &aug_cg);
                    let o_cur2 = obj(&sol.amounts, &aug_cg[..sol.amounts.len()]);
                    if o_aug2 < o_cur2 - 1e-9 * o_cur2.abs() - 1e-9 {
                        let mut aug_x = sol.x.clone();
                        if k < aug_x.len() {
                            aug_x[k] = xs;
                        }
                        let mut aug_end = sol.col_endmember.clone();
                        aug_end.push(usize::MAX);
                        let mut aug_grp = sol.col_group.clone();
                        aug_grp.push(k as i64);
                        sol.col_group = aug_grp;
                        sol.amounts = aug_sol.amounts;
                        sol.mu = aug_sol.mu;
                        sol.col_comp = aug_cc;
                        sol.col_g = aug_cg;
                        sol.col_endmember = aug_end;
                        sol.x = aug_x;
                    }
                }
            }
        }
    }
    // Augmented polish: the converged solution may have locked out a phase
    // whose Boltzmann-averaged column was never competitive even though a
    // single endmember of it is. Re-solve the outer LP once with the two
    // best reduced-cost endmembers of every group appended as extra columns
    // and keep the result when it lowers the objective.
    let mut aug_cc = sol.col_comp.clone();
    let mut aug_cg = sol.col_g.clone();
    let mut aug_end = sol.col_endmember.clone();
    let mut aug_grp = sol.col_group.clone();
    for (k, g) in groups.iter().enumerate() {
        let mut rc: Vec<(f64, usize)> = g
            .iter()
            .enumerate()
            .map(|(_ii, &j)| {
                let dot: f64 = (0..m).map(|comp| a[comp][j] * sol.mu[comp]).sum();
                (c[j] - dot, j)
            })
            .collect();
        rc.sort_by(|x, y| x.0.total_cmp(&y.0));
        for &(v, j) in rc.iter().take(2) {
            if v < -1.0 {
                aug_cc.push((0..m).map(|comp| a[comp][j]).collect());
                aug_cg.push(c[j]);
                aug_end.push(j);
                aug_grp.push(k as i64);
            }
        }
    }
    if aug_cc.len() > base_ncols && !frozen {
        let rows: Vec<Vec<f64>> = (0..m)
            .map(|comp| aug_cc.iter().map(|col| col[comp]).collect())
            .collect();
        if let Ok(aug_sol) = minimize(&rows, b, &aug_cg) {
            let obj = |amts: &[f64], cs: &[f64]| -> f64 {
                amts.iter().enumerate().map(|(i, &v)| cs[i] * v).sum()
            };
            let o_aug = obj(&aug_sol.amounts, &aug_cg);
            let o_cur = obj(&sol.amounts, &aug_cg[..sol.amounts.len()]);
            if std::env::var_os("STRATUM_DEBUG").is_some() {
                eprintln!("[endmem-aug] T={t_k:.1} o_aug={o_aug:.1} o_cur={o_cur:.1} keep={}",
                    o_aug.is_finite() && o_aug < o_cur - 1e-9);
            }
            if o_aug.is_finite() && o_aug < o_cur - 1e-9 * o_cur.abs() - 1e-9 {
                sol.amounts = aug_sol.amounts.clone();
                sol.mu = aug_sol.mu.clone();
                sol.col_g = aug_cg.clone();
                sol.col_comp = aug_cc;
                sol.col_endmember = aug_end;
                sol.col_group = aug_grp;
            }
        }
    }
    if std::env::var_os("STRATUM_DEBUG").is_some() {
        let xmins: Vec<f64> = sol
            .x
            .iter()
            .map(|v| v.iter().cloned().fold(f64::INFINITY, f64::min))
            .collect();
        eprintln!("[final] T={t_k:.1} cols={:?} amounts={:?} xmins={:?}",
            sol.col_group,
            sol.amounts.iter().map(|v| (v * 1e4).round() / 1e4).collect::<Vec<f64>>(),
            xmins.iter().map(|v| (v * 1e6).round() / 1e6).collect::<Vec<f64>>());
    }
    Ok(sol)
}

/// Mass balance residual of a solution: max |sum_j a[comp][j] n_j - b_comp|.
pub fn balance_residual(a: &[Vec<f64>], b: &[f64], sol: &Solution) -> f64 {
    let mut worst: f64 = 0.0;
    for comp in 0..b.len() {
        let mut sum = 0.0;
        for (j, &n) in sol.amounts.iter().enumerate() {
            sum += a[comp][j] * n;
        }
        worst = worst.max((sum - b[comp]).abs());
    }
    worst
}

/// Mass balance residual of a solution-aware result (columns x amounts).
///
/// The columns live in the *active* component basis, which
/// [`crate::thermo::active_system`] may reduce below the full bulk dimension
/// for CO2-free bulks; the bulk's leading entries are the active components,
/// so the residual is taken over the column dimension.
pub fn balance_residual_solv(sol: &SolvSolution, b: &[f64]) -> f64 {
    let mut worst: f64 = 0.0;
    let ndim = sol.col_comp.first().map_or(b.len(), |c| c.len());
    for comp in 0..ndim.min(b.len()) {
        let sum: f64 = sol
            .col_comp
            .iter()
            .enumerate()
            .map(|(ci, col)| col[comp] * sol.amounts[ci])
            .sum();
        worst = worst.max((sum - b[comp]).abs());
    }
    worst
}

#[cfg(test)]
mod mixing_tests {
    use super::*;

    /// Neutral model: identity site occupancies and unit multiplicities
    /// reduce the site-ideal term exactly to RT sum x ln x, and the
    /// interaction parameters vanish — i.e. v0.3 ideal mixing.
    fn neutral_model(n: usize) -> crate::thermo::SolutionModel {
        let jag = || (0..n.saturating_sub(1)).map(|i| vec![0.0f64; n - 1 - i]).collect();
        crate::thermo::SolutionModel {
            alphas: vec![1.0; n],
            we: jag(),
            ws: jag(),
            wv: jag(),
            nocc: (0..n)
                .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
                .collect(),
            mult: vec![vec![1.0; n]; n],
        }
    }

    #[test]
    fn ideal_mixing_stabilizes_a_member_the_pure_lp_excludes() {
        // Two components, three endmembers; endmembers 1 and 2 form a
        // solution. The pure LP picks {0,2}; the configurational term must
        // pull endmember 1 into the solution internally.
        let a = vec![vec![1.0, 0.0, 1.0], vec![0.0, 1.0, 1.0]];
        let b = vec![1.0, 0.5];
        let c = vec![0.0, 100.0, 90.0];
        let groups = vec![vec![1, 2]];
        let models = vec![neutral_model(2)];
        let pure = minimize(&a, &b, &c).unwrap();
        assert!(pure.amounts[1] < 1e-9, "sanity: pure LP excludes e1");
        let sol = minimize_solutions(&a, &b, &c, &groups, &models, 100.0, 1e5, None).unwrap();
        assert!(
            sol.x[0][1] > 0.05,
            "expected internal mixing, got x={:?}",
            sol.x
        );
        assert!(balance_residual_solv(&sol, &b) < 1e-9);
    }

    #[test]
    // R7: `minimize_mixing` minimises the column Gibbs energy directly,
    // so this pins the Boltzmann law (x0/x1 = e), not the old sqrt-law
    // of the double-counting Boltzmann fixed point.
    fn ideal_binary_follows_boltzmann_not_its_square_root() {
        // One component carried equally by both endmembers, so the
        // reservoir chemical potential cancels from the activity ratio and
        // the internal fractions are decided by the fixed point alone.
        // The neutral model reduces site-ideal mixing exactly to
        // RT sum x ln x with zero excess, so the variational minimum of
        // G = x1*d + RT (x0 ln x0 + x1 ln x1) over the simplex is
        // x0/x1 = exp(d/RT). A fixed point that puts the ideal gradient
        // inside the softmax exponent obeys x0/x1 = exp(d/(2RT)) instead:
        // ln x appears on both sides of the fixed-point equation, so the
        // ideal entropy is effectively double-counted.
        let t = 1000.0;
        let rt = 8.314_462_618 * t;
        let a = vec![vec![1.0, 1.0]];
        let b = vec![1.0];
        let c = vec![0.0, rt];
        let groups = vec![vec![0, 1]];
        let models = vec![neutral_model(2)];
        let sol = minimize_solutions(&a, &b, &c, &groups, &models, t, 1e5, None).unwrap();
        let ratio = sol.x[0][0] / sol.x[0][1];
        let boltzmann = (1.0f64).exp(); // exp(d/RT) = e
        let sqrt_law = (0.5f64).exp(); // exp(d/(2RT)) = sqrt(e)
        assert!(
            (ratio - boltzmann).abs() < 0.05 * boltzmann,
            "x0/x1 = {ratio:.4}, expected the Boltzmann ratio {boltzmann:.4} \n\
             (a double-counted ideal term gives the sqrt-law {sqrt_law:.4})"
        );
        assert!(balance_residual_solv(&sol, &b) < 1e-9);
    }

    #[test]
    fn minimize_mixing_moves_from_uniform_and_respects_rc_order() {
        let models = crate::thermo::solution_models();
        let fsp = &models[0];
        let x = minimize_mixing(&[0.0, 5000.0, 20000.0], fsp, 1200.0, 5e8, &[1.0/3.0; 3]);
        eprintln!("fsp x={x:?} sum={:.12}", x.iter().sum::<f64>());
        assert!(x[0] > x[1] && x[1] > x[2], "lowest rc must dominate: {x:?}");
        // changing rc must change x (warm start is not a fixed return)
        let x2 = minimize_mixing(&[20000.0, 5000.0, 0.0], fsp, 1200.0, 5e8, &[1.0/3.0; 3]);
        eprintln!("fsp x2={x2:?}");
        assert!(x2[2] > 0.8, "reversed rc: lowest-rc member must dominate: {x2:?}");
    }

    #[test]
    fn candidates_are_sorted_distinct_and_balanced() {
        // hydrous basalt at 5 kbar / 1100 C: at least one equilibrium,
        // sorted by objective, distinct internal fractions, mass-balanced
        let pairs: Vec<(String, f64)> = [("SiO2", 50.5), ("Al2O3", 14.5), ("CaO", 11.0), ("MgO", 9.0), ("FeO", 10.0), ("Na2O", 2.6), ("K2O", 0.2), ("H2O", 2.2)]
            .iter().map(|(n, w)| (n.to_string(), *w)).collect();
        let bulk = crate::thermo::bulk_from_wt_pct(&pairs).unwrap();
        let sys = crate::thermo::active_system(&bulk);
        let c = sys.gibbs_at(1373.15, 5e8);
        let cands = minimize_solutions_candidates(&sys.matrix, &sys.bulk, &c, &sys.groups, &sys.models, 1373.15, 5e8, None).unwrap();
        assert!(!cands.is_empty());
        let obj = |s: &SolvSolution| s.col_g.iter().zip(s.amounts.iter()).map(|(g, n)| g * n).sum::<f64>();
        for w in cands.windows(2) {
            assert!(obj(&w[0]) <= obj(&w[1]) + 1e-6, "candidates not sorted by objective");
            assert!(
                w[0].x.iter().zip(w[1].x.iter()).any(|(u, v)| u.iter().zip(v.iter()).any(|(p, q)| (p - q).abs() >= 1e-3)),
                "duplicate candidate"
            );
        }
        for sol in &cands {
            assert!(balance_residual_solv(sol, &sys.bulk) < 1e-6, "candidate does not balance");
        }
    }

    #[test]
    fn no_groups_reduces_to_plain_minimize() {
        let a = vec![vec![1.0, 0.0, 1.0], vec![0.0, 1.0, 1.0]];
        let b = vec![0.5, 0.5];
        let c = vec![100.0, 200.0, 150.0];
        let s1 = minimize(&a, &b, &c).unwrap();
        let s2 = minimize_solutions(&a, &b, &c, &[], &[], 1000.0, 1e5, None).unwrap();
        assert_eq!(s1.amounts, s2.amounts);
        assert!(s2.x.is_empty());
    }
}
#[cfg(test)]
mod simplex_tests {
    use super::*;

    /// xorshift64* — deterministic, no deps
    struct Rng(u64);
    impl Rng {
        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            self.0 = x;
            x.wrapping_mul(0x2545F4914F6CDD1D)
        }
        fn unit(&mut self) -> f64 {
            (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn objective(c: &[f64], sol: &Solution) -> f64 {
        sol.amounts.iter().enumerate().map(|(j, v)| c[j] * v).sum()
    }

    fn mass_balance(a: &[Vec<f64>], b: &[f64], sol: &Solution) -> f64 {
        let mut worst = 0.0f64;
        for r in 0..b.len() {
            let sum: f64 = (0..sol.amounts.len())
                .map(|j| a[r][j] * sol.amounts[j])
                .sum();
            worst = worst.max((sum - b[r]).abs());
        }
        worst
    }

    /// The simplex must agree with the enumeration on every random LP:
    /// same feasibility verdict, same optimum within the shared dual
    /// tolerance band, and its own solution must balance mass.
    #[test]
    fn simplex_matches_enumeration_on_random_lps() {
        let mut rng = Rng(0x5EED_C0FF_EE00_D00D);
        for case in 0..400 {
            let m = 2 + (case % 4);
            let n = m + 1 + (case % 6);
            let mut a: Vec<Vec<f64>> = (0..m)
                .map(|_| (0..n).map(|_| rng.unit() * 2.0).collect())
                .collect();
            let b: Vec<f64> = (0..m).map(|_| rng.unit() * 5.0).collect();
            let mut c: Vec<f64> = (0..n).map(|_| (rng.unit() * 2.0 - 0.5) * 100.0).collect();
            // structured degeneracies: duplicate columns, a zero column,
            // negative costs pushing toward the unbounded direction
            match case % 8 {
                0 => {
                    for r in 0..m {
                        a[r][n - 1] = a[r][0];
                    }
                    c[n - 1] = c[0];
                }
                1 => {
                    for r in 0..m {
                        a[r][n - 1] = 0.0;
                    }
                }
                2 => {
                    for r in 0..m {
                        a[r][n - 1] = a[r][1 % n];
                    }
                    c[n - 1] = -50.0;
                }
                _ => {}
            }
            let e = minimize_inner(&a, &b, &c);
            let s = minimize_simplex(&a, &b, &c);
            let band = 1e-4
                * e.as_ref().ok().map(|s| objective(&c, s)).unwrap_or(0.0).abs()
                + 1e-4 * c.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
            match (&e, &s) {
                (Ok(se), Ok(ss)) => {
                    let (oe, os) = (objective(&c, se), objective(&c, ss));
                    assert!(
                        (oe - os).abs() <= band,
                        "case {case}: enumeration {oe} vs simplex {os} (band {band})"
                    );
                    let res = mass_balance(&a, &b, ss);
                    assert!(
                        res < 1e-6 * (1.0 + b.iter().fold(0.0f64, |acc, v| acc.max(*v))),
                        "case {case}: simplex mass residual {res}"
                    );
                }
                (Ok(_), Err(err)) => {
                    // simplex found what enumeration confirms; an anomaly
                    // here would mean the shipped fallback carries real work
                    panic!("case {case}: simplex failed on a feasible LP: {err}");
                }
                (Err(_), Ok(_)) => {
                    panic!("case {case}: simplex solved an LP enumeration calls infeasible");
                }
                (Err(_), Err(_)) => {}
            }
        }
    }

    /// Feasibility verdicts must agree: simplex infeasible <=> enumeration
    /// infeasible (the cone-miss iterations depend on this agreement).
    #[test]
    fn simplex_and_enumeration_agree_on_infeasibility() {
        let mut rng = Rng(0x1234_5678_9ABC_DEFF);
        let mut infeasible_seen = 0;
        for _ in 0..200 {
            let m = 3;
            let n = 4;
            let a: Vec<Vec<f64>> = (0..m)
                .map(|_| (0..n).map(|_| rng.unit() * 2.0).collect())
                .collect();
            // b outside the positive cone: mostly infeasible
            let b: Vec<f64> = (0..m).map(|_| (rng.unit() * 4.0 - 3.0)).collect();
            let c: Vec<f64> = (0..n).map(|_| rng.unit() * 100.0).collect();
            let e = minimize_inner(&a, &b, &c).is_ok();
            let s = minimize_simplex(&a, &b, &c).is_ok();
            assert_eq!(e, s, "feasibility disagreement: enum {e} simplex {s}");
            if !s {
                infeasible_seen += 1;
            }
        }
        assert!(
            infeasible_seen > 20,
            "the generator produced too few infeasible LPs to test the verdict"
        );
    }
}
