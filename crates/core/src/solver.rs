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