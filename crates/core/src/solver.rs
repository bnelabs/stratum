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

pub fn minimize(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> Result<Solution, String> {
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

    let mut best: Option<(f64, Solution)> = None;
    let mut idx: Vec<usize> = (0..m).collect();
    let mut iterations = 0usize;
    let last: Vec<usize> = (n - m..n).collect();

    loop {
        iterations += 1;
        let rows = active_rows(a, &idx); // (body processes idx; see break below)
        if let Some(amounts) = solve_square(&rows, b) {
            // primal tolerance scales with the bulk: an exactly-reproducing
            // basis can need a zero-amount phase at -1e-4 mol after any
            // perturbation of the columns, and a 1e-9 absolute tolerance
            // rejects every vertex of a degenerate assemblage
            let ptol = 1e-6 * b.iter().fold(0.0f64, |acc, v| acc.max(*v));
            if amounts.iter().all(|&v| v >= -ptol) {
                // dual feasibility: mu from rows^T mu = c_active
                let mut transpose = vec![vec![0.0; m]; m];
                for (i, row) in rows.iter().enumerate() {
                    for (k, &v) in row.iter().enumerate() {
                        transpose[k][i] = v;
                    }
                }
                let c_active: Vec<f64> = idx.iter().map(|&j| c[j]).collect();
                if let Some(mu) = solve_square(&transpose, &c_active) {
                    let mut feasible = true;
                    for j in 0..n {
                        let mut dot = 0.0;
                        for comp in 0..m {
                            dot += a[comp][j] * mu[comp];
                        }
                        // NaN reduced costs must count as infeasible, not
                        // silently pass the comparison
                        if !((c[j] - dot) >= -rtol) {
                            feasible = false;
                            break;
                        }
                    }
                    if feasible {
                        let objective: f64 = idx
                            .iter()
                            .enumerate()
                            .map(|(i, &j)| c[j] * amounts[i])
                            .sum();
                        let better = objective.is_finite()
                            && best
                                .as_ref()
                                .map(|(obj, _)| objective < *obj - 1e-9 * obj.abs() - 1e-9)
                                .unwrap_or(true);
                        if better {
                            let mut final_amounts = vec![0.0; n];
                            for (i, &j) in idx.iter().enumerate() {
                                final_amounts[j] = amounts[i].max(0.0);
                            }
                            best = Some((
                                objective,
                                Solution {
                                    amounts: final_amounts,
                                    mu,
                                    active: idx.clone(),
                                    iterations,
                                },
                            ));
                        }
                    }
                }
            }
        }

        if idx == last {
            break;
        }

        // advance to the next M-subset
        let mut i = m;
        loop {
            if i == 0 {
                break;
            }
            i -= 1;
            if idx[i] < n - m + i {
                idx[i] += 1;
                for k in i + 1..m {
                    idx[k] = idx[k - 1] + 1;
                }
                break;
            }
        }
    }

    let (_, sol) = best.ok_or_else(|| {
        "no feasible basic solution: bulk composition outside the endmember cone".to_string()
    })?;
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

/// Minimize Gibbs energy with ideal-mixing solution phases.
///
/// A vertex LP over endmembers can never place more than M phases, so an
/// internally mixed solution is invisible to it. The scheme here is the
/// classic two-level one: each solution phase is a single pseudo-column
/// whose composition and Gibbs energy are recomputed every iteration from
/// the Boltzmann-weighted internal fractions `x_i ~ exp(-(c_i - a_i.mu)/RT)`
/// of its endmembers, while the outer exact dual LP over columns decides
/// which phases exist. The fixed point (LP potentials <-> internal
/// fractions) is iterated until stable.
pub fn minimize_solutions(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    groups: &[Vec<usize>],
    w: &[Vec<Vec<f64>>],
    t_k: f64,
) -> Result<SolvSolution, String> {
    // Multi-start: the LP/chemical-potential iteration has more than one
    // self-consistent fixed point (a subsolidus one and a melt-bearing one),
    // and which one uniform seeding lands in is a coin flip. Run a second
    // start seeded at the single endmember with the lowest reduced cost of
    // the first solution and keep the lower-objective result.
    let uniform: Vec<Vec<f64>> = groups
        .iter()
        .map(|g| vec![1.0 / g.len() as f64; g.len()])
        .collect();
    let s1 = solve_with_x(a, b, c, groups, w, t_k, &uniform)?;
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
    let s2 = match solve_with_x(a, b, c, groups, w, t_k, &x2) {
        Ok(s) => s,
        Err(_) => s1.clone(),
    };
    let obj = |s: &SolvSolution| -> f64 {
        s.col_g
            .iter()
            .zip(s.amounts.iter())
            .map(|(g, n)| g * n)
            .sum()
    };
    if obj(&s2).is_finite() && obj(&s2) < obj(&s1) {
        Ok(s2)
    } else {
        Ok(s1)
    }
}

fn solve_with_x(
    a: &[Vec<f64>],
    b: &[f64],
    c: &[f64],
    groups: &[Vec<usize>],
    w: &[Vec<Vec<f64>>],
    t_k: f64,
    x_init: &[Vec<f64>],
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
                       m: usize,
                       rt: f64| {
        for (k, g) in groups.iter().enumerate() {
            let col = pure.len() + k;
            let mut comp = vec![0.0; m];
            let mut gval = 0.0;
            for (ii, &j) in g.iter().enumerate() {
                for cp in 0..m {
                    comp[cp] += x[k][ii] * a[cp][j];
                }
                gval += x[k][ii] * c[j];
                if x[k][ii] > 0.0 {
                    gval += rt * x[k][ii] * x[k][ii].ln();
                }
                // symmetric subregular excess: sum_{i<j} W_ij x_i x_j
                let wk = w.get(k);
                for jj in (ii + 1)..g.len() {
                    if let Some(wm) = wk.and_then(|row| row.get(ii)).and_then(|r| r.get(jj)) {
                        gval += wm * x[k][ii] * x[k][jj];
                    }
                }
            }
            col_comp[col] = comp;
            col_c[col] = gval;
        }
    };
    rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, m, 8.314_462_618 * t_k);

    let rt = 8.314_462_618 * t_k;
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
    for iter in 0..60 {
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
                    rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, m, rt);
                    continue;
                };
                col_comp = cc;
                col_c = cg;
                x = gx;
                rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, m, rt);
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
        // inner: damped Boltzmann-weighted internal fractions from reduced
        // costs. Undamped updates overshoot by O(1) and destabilise the
        // outer cone; 50% relaxation converges without oscillation.
        let mut max_dx = 0.0f64;
        for (k, g) in groups.iter().enumerate() {
            let mut mu_i = Vec::with_capacity(g.len());
            for (ii, &j) in g.iter().enumerate() {
                let dot: f64 = (0..m).map(|comp| a[comp][j] * inner.mu[comp]).sum();
                // d/dx_i of the symmetric excess term: sum_j W_ij x_j
                let excess: f64 = w
                    .get(k)
                    .and_then(|row| row.get(ii))
                    .map(|row| {
                        row.iter()
                            .enumerate()
                            .filter(|&(jj, _)| jj != ii && jj < g.len())
                            .map(|(jj, &wij)| wij * x[k][jj])
                            .sum()
                    })
                    .unwrap_or(0.0);
                mu_i.push(c[j] - dot + excess);
            }
            let mmin = mu_i.iter().cloned().fold(f64::INFINITY, f64::min);
            let w: Vec<f64> = mu_i
                .iter()
                .map(|v| (-(v - mmin) / rt).clamp(-60.0, 60.0).exp())
                .collect();
            let sw: f64 = w.iter().sum();
            for ii in 0..g.len() {
                let target = w[ii] / sw;
                let nx = 0.5 * x[k][ii] + 0.5 * target;
                max_dx = max_dx.max((nx - x[k][ii]).abs());
                x[k][ii] = nx;
            }
        }
        rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, m, rt);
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
    // Inner polish: continue the outer/inner alternation after the damped
    // loop ends, with a backtracking step: the undamped Boltzmann jump can
    // throw the pseudo-column cone off the bulk, so halve the step until the
    // rebuilt cone still contains it.
    let mut prev = (cc.clone(), cg.clone(), final_x.clone());
    for _ in 0..60 {
        let mut target: Vec<Vec<f64>> = Vec::with_capacity(groups.len());
        let mut gap = 0.0f64;
        for (k, g) in groups.iter().enumerate() {
            let mut neg: Vec<f64> = g
                .iter()
                .enumerate()
                .map(|(ii, &j)| {
                    let dot: f64 = (0..m).map(|comp| a[comp][j] * final_mu[comp]).sum();
                    let excess: f64 = w
                        .get(k)
                        .and_then(|row| row.get(ii))
                        .map(|row| {
                            row.iter()
                                .enumerate()
                                .take(final_x[k].len())
                                .filter(|(jj, _)| *jj != ii)
                                .map(|(jj, &wj)| wj * final_x[k][jj])
                                .sum()
                        })
                        .unwrap_or(0.0);
                    c[j] - dot + excess
                })
                .collect();
            let mmin = neg.iter().cloned().fold(f64::INFINITY, f64::min);
            let mut z = 0.0;
            for v in neg.iter_mut() {
                *v = (-(*v - mmin) / rt).clamp(-60.0, 60.0).exp();
                z += *v;
            }
            for v in neg.iter_mut() {
                *v /= z;
            }
            for ii in 0..g.len() {
                gap = gap.max((neg[ii] - final_x[k][ii]).abs());
            }
            target.push(neg);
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
            rebuild(&mut cc, &mut cg, &nx_all, groups, a, c, m, rt);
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
    // min over the simplex of sum_i x_i (c_i - a_i.mu) + RT sum x ln x, which
    // in closed form is -RT ln sum_i exp(-(c_i - a_i.mu)/RT). If that is
    // negative, append the column with its optimal internal fractions and
    // re-solve the outer LP once.
    {
        let mut best = (0.0f64, 0usize);
        let mut best_x: Option<Vec<f64>> = None;
        for (k, g) in groups.iter().enumerate() {
            let mut neg: Vec<f64> = g
                .iter()
                .enumerate()
                .map(|(_, &j)| {
                    let dot: f64 = (0..m).map(|comp| a[comp][j] * sol.mu[comp]).sum();
                    c[j] - dot
                })
                .collect();
            let mmin = neg.iter().cloned().fold(f64::INFINITY, f64::min);
            let mut z = 0.0;
            for v in neg.iter_mut() {
                *v = (-(*v - mmin) / rt).clamp(-60.0, 60.0).exp();
                z += *v;
            }
            for v in neg.iter_mut() {
                *v /= z;
            }
            let gain = -rt * z.ln();
            if gain < best.0 {
                best = (gain, k);
                best_x = Some(neg);
            }
        }
        if let Some(xs) = best_x {
            if best.0 < -1.0 {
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
                cost += rt * xs.iter().map(|&v| v * v.ln()).sum::<f64>();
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
                    if obj(&aug_sol.amounts, &aug_cg) < obj(&sol.amounts, &aug_cg[..sol.amounts.len()]) - 1e-9
                    {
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
    if aug_cc.len() > base_ncols {
        let rows: Vec<Vec<f64>> = (0..m)
            .map(|comp| aug_cc.iter().map(|col| col[comp]).collect())
            .collect();
        if let Ok(aug_sol) = minimize(&rows, b, &aug_cg) {
            let obj = |amts: &[f64], cs: &[f64]| -> f64 {
                amts.iter().enumerate().map(|(i, &v)| cs[i] * v).sum()
            };
            let o_aug = obj(&aug_sol.amounts, &aug_cg);
            let o_cur = obj(&sol.amounts, &aug_cg[..sol.amounts.len()]);
            if o_aug.is_finite() && o_aug < o_cur - 1e-9 {
                sol.amounts = aug_sol.amounts.clone();
                sol.mu = aug_sol.mu.clone();
                sol.col_g = aug_cg.clone();
                sol.col_comp = aug_cc;
                sol.col_endmember = aug_end;
                sol.col_group = aug_grp;
            }
        }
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
pub fn balance_residual_solv(sol: &SolvSolution, b: &[f64]) -> f64 {
    let mut worst: f64 = 0.0;
    for comp in 0..b.len() {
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

    #[test]
    fn ideal_mixing_stabilizes_a_member_the_pure_lp_excludes() {
        // Two components, three endmembers; endmembers 1 and 2 form a
        // solution. The pure LP picks {0,2}; the configurational term must
        // pull endmember 1 into the solution internally.
        let a = vec![vec![1.0, 0.0, 1.0], vec![0.0, 1.0, 1.0]];
        let b = vec![1.0, 0.5];
        let c = vec![0.0, 100.0, 90.0];
        let groups = vec![vec![1, 2]];
        let pure = minimize(&a, &b, &c).unwrap();
        assert!(pure.amounts[1] < 1e-9, "sanity: pure LP excludes e1");
        let sol = minimize_solutions(&a, &b, &c, &groups, &[], 100.0).unwrap();
        assert!(
            sol.x[0][1] > 0.05,
            "expected internal mixing, got x={:?}",
            sol.x
        );
        assert!(balance_residual_solv(&sol, &b) < 1e-9);
    }

    #[test]
    fn no_groups_reduces_to_plain_minimize() {
        let a = vec![vec![1.0, 0.0, 1.0], vec![0.0, 1.0, 1.0]];
        let b = vec![0.5, 0.5];
        let c = vec![100.0, 200.0, 150.0];
        let s1 = minimize(&a, &b, &c).unwrap();
        let s2 = minimize_solutions(&a, &b, &c, &[], &[], 1000.0).unwrap();
        assert_eq!(s1.amounts, s2.amounts);
        assert!(s2.x.is_empty());
    }
}