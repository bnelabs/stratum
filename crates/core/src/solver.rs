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

const TOL: f64 = 1e-9;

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
            if amounts.iter().all(|&v| v >= -TOL) {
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
                        if c[j] - dot < -rtol {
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
                        let better = best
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
    pub mu: Vec<f64>,
    /// oxide composition per column, same order as `amounts`
    pub col_comp: Vec<Vec<f64>>,
    /// internal endmember fractions per group, in [`crate::thermo::endmembers`] order
    pub x: Vec<Vec<f64>>,
    pub iterations: usize,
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
    t_k: f64,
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
    let mut x: Vec<Vec<f64>> = Vec::new();
    // Seed internal fractions from the full endmember LP (feasible by
    // construction in v1-style systems); uniform averages can miss the bulk
    // cone and make the very first outer LP fail.
    let seed = minimize(a, b, c);
    for g in groups {
        let total: f64 = match &seed {
            Ok(s) => g.iter().map(|&j| s.amounts[j]).sum(),
            Err(_) => 0.0,
        };
        if total > 1e-12 {
            let s = seed.as_ref().unwrap();
            x.push(g.iter().map(|&j| (s.amounts[j] / total).max(1e-9)).collect());
        } else {
            x.push(vec![1.0 / g.len() as f64; g.len()]);
        }
    }
    // build initial columns
    for (pi, &j) in pure.iter().enumerate() {
        for comp in 0..m {
            col_comp[pi][comp] = a[comp][j];
        }
        col_c[pi] = c[j];
    }
    let mut rebuild = |col_comp: &mut Vec<Vec<f64>>,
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
    };
    for iter in 0..80 {
        // outer exact LP over columns (comp-major view of col_comp)
        let rows: Vec<Vec<f64>> = (0..m)
            .map(|comp| col_comp.iter().map(|col| col[comp]).collect())
            .collect();
        let inner = match minimize(&rows, b, &col_c) {
            Ok(s) => s,
            Err(_) => {
                // the pseudo-column cone missed the bulk: reseed internal
                // fractions from the full endmember LP and retry next round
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
            }
        };
        sol.amounts = inner.amounts.clone();
        sol.mu = inner.mu.clone();
        sol.iterations = iter + 1;
        // inner: Boltzmann-weighted internal fractions from reduced costs
        let mut max_dx = 0.0f64;
        for (k, g) in groups.iter().enumerate() {
            let mut mu_i = Vec::with_capacity(g.len());
            for &j in g {
                let dot: f64 = (0..m).map(|comp| a[comp][j] * inner.mu[comp]).sum();
                mu_i.push(c[j] - dot);
            }
            let mmin = mu_i.iter().cloned().fold(f64::INFINITY, f64::min);
            let w: Vec<f64> = mu_i
                .iter()
                .map(|v| (-(v - mmin) / rt).clamp(-60.0, 60.0).exp())
                .collect();
            let s: f64 = w.iter().sum();
            for ii in 0..g.len() {
                let nx = w[ii] / s;
                max_dx = max_dx.max((nx - x[k][ii]).abs());
                x[k][ii] = nx;
            }
        }
        rebuild(&mut col_comp, &mut col_c, &x, groups, a, c, m, rt);
        sol.x = x.clone();
        if max_dx < 1e-7 {
            break;
        }
    }
    sol.col_comp = col_comp;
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
        let sol = minimize_solutions(&a, &b, &c, &groups, 100.0).unwrap();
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
        let s2 = minimize_solutions(&a, &b, &c, &[], 1000.0).unwrap();
        assert_eq!(s1.amounts, s2.amounts);
        assert!(s2.x.is_empty());
    }
}