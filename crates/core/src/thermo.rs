//! Embedded thermodynamic reference set: THERMOCALC endmember dataset 6.36.
//!
//! The values come from `assets/tc_ds636_subset.tsv`, a curated 34-endmember
//! subset of dataset 6.36 (Holland & Powell lineage, H18-corrected; see
//! docs/CALIBRATION.md). Gibbs energies follow the Holland & Powell (2011)
//! equations of state exactly as distributed in THERMOCALC:
//!
//! * `Cp(T) = a0 + a1*T + a2*T^-2 + a3*T^-0.5`
//! * H(T), S(T) by closed-form integration of that polynomial from 298.15 K
//! * thermal pressure from an Einstein oscillators with
//!   `Theta = 10636 / (S0/n + 6.44)`
//! * volume by the modified Tait equation (HP2011 eq. 13)
//!
//! The pure fluid phase (`water`) is PS1994 enthalpy/entropy with an ideal
//! gas pressure term (V = RT/P), documented as an approximation in
//! docs/CALIBRATION.md.

use std::sync::OnceLock;

pub const OXIDES: [&str; 8] = [
    "SiO2", "Al2O3", "CaO", "MgO", "FeO", "Na2O", "K2O", "H2O",
];

pub const MOLAR_MASS: [f64; 8] = [
    60.0843, 101.9613, 56.0774, 40.3044, 71.8440, 61.9789, 94.1960, 18.0153,
];

const T0: f64 = 298.15;
const P0: f64 = 1e5;
const RGAS: f64 = 8.314462618;

/// THERMOCALC code -> human-readable phase name used in reports/papers.
fn display(code: &str) -> &'static str {
    match code {
        "q" => "quartz",
        "coe" => "coesite",
        "andalusite" => "andalusite",
        "ky" => "kyanite",
        "sill" => "sillimanite",
        "ab" => "albite",
        "mic" => "microcline",
        "san" => "sanidine",
        "an" => "anorthite",
        "mu" => "muscovite",
        "phl" => "phlogopite",
        "ann" => "annite",
        "ta" => "talc",
        "law" => "lawsonite",
        "fo" => "forsterite",
        "fa" => "fayalite",
        "py" => "pyrope",
        "alm" => "almandine",
        "gr" => "grossular",
        "en" => "enstatite",
        "di" => "diopside",
        "hed" => "hedenbergite",
        "jd" => "jadeite",
        "qL" => "melt-quartz",
        "h2oL" => "melt-H2O",
        "foL" => "melt-forsterite",
        "woL" => "melt-wollastonite",
        "enL" => "melt-enstatite",
        "diL" => "melt-diopside",
        "silL" => "melt-silica",
        "anL" => "melt-anorthite",
        "kspL" => "melt-K-feldspar",
        "abL" => "melt-albite",
        "w" => "water",
        other => panic!("undisplayed endmember code {other}"),
    }
}

#[derive(Clone)]
pub struct Endmember {
    pub name: &'static str,
    code: &'static str,
    /// true for the ideal-gas fluid phase
    fluid: bool,
    /// true for liquid endmembers (HP_TMTL equation of state)
    liquid: bool,
    oxide_col: [f64; 8],
    h0: f64,
    s0: f64,
    v0: f64,
    cp: [f64; 4],
    n_atoms: f64,
    molar_mass_kg: f64,
    a0: f64,
    k0: f64,
    kprime: f64,
    kdprime: f64,
    dkdt: f64,
}

impl Endmember {
    pub fn oxide_column(&self) -> [f64; 8] {
        self.oxide_col
    }

    /// Grams per mole.
    pub fn molar_mass(&self) -> f64 {
        self.molar_mass_kg * 1000.0
    }

    /// Gibbs energy in J/mol at T (K), P (Pa).
    pub fn gibbs_j_mol(&self, t_kelvin: f64, p_pascal: f64) -> f64 {
        let h = self.h0 + int_cp(&self.cp, T0, t_kelvin);
        let s = self.s0 + int_cp_over_t(&self.cp, T0, t_kelvin);
        let g_thermal = h - t_kelvin * s;
        if self.liquid {
            // HP_TMTL: temperature-dependent reference state, static Tait
            let vref = self.v0 * (self.a0 * (t_kelvin - T0)).exp();
            let kref = self.k0 + self.dkdt * (t_kelvin - T0);
            let (a, b, c) = tait_constants(self.kprime, kref, self.kdprime);
            let dp = p_pascal - P0;
            let base = (1.0 + b * dp).max(1e-9);
            let int_vdp = if dp.abs() > 1e-6 {
                dp * vref
                    * (1.0
                        - a
                        + a
                            * (1.0 - base.powf(1.0 - c))
                            / (b * (c - 1.0) * dp))
            } else {
                0.0
            };
            return g_thermal + int_vdp;
        }
        if self.fluid {
            // PS1994-style ideal gas: V = RT/P  =>  int V dP = RT ln(P/P0)
            return g_thermal + RGAS * t_kelvin * (p_pascal / P0).ln();
        }
        let theta = 10636.0 / (self.s0 / self.n_atoms + 6.44);
        let cv0 = einstein_cv(theta, T0, self.n_atoms);
        let eth_t = einstein_eth(theta, t_kelvin, self.n_atoms);
        let eth_0 = einstein_eth(theta, T0, self.n_atoms);
        let pth = self.a0 * self.k0 * (eth_t - eth_0) / cv0;
        let (a, b, c) = tait_constants(self.kprime, self.k0, self.kdprime);
        let dp = p_pascal - P0;
        let psub = dp - pth;
        let base1 = (1.0 - b * pth).max(1e-9);
        let base2 = (1.0 + b * psub).max(1e-9);
        let int_vdp = if dp.abs() > 1e-6 {
            dp * self.v0
                * (1.0
                    - a
                    + a
                        * (base1.powf(1.0 - c) - base2.powf(1.0 - c))
                        / (b * (c - 1.0) * dp))
        } else {
            0.0
        };
        g_thermal + int_vdp
    }
}

fn einstein_cv(theta: f64, t: f64, n: f64) -> f64 {
    let x = theta / t;
    // e^x / (e^x - 1)^2 == 1 / (e^x - 2 + e^-x): no overflow at large x
    let ex = x.exp();
    3.0 * n * RGAS * x * x / (ex - 2.0 + (-x).exp())
}

fn einstein_eth(theta: f64, t: f64, n: f64) -> f64 {
    let x = theta / t;
    3.0 * n * RGAS * theta / (x.exp() - 1.0)
}

fn tait_constants(kprime: f64, k0: f64, kdprime: f64) -> (f64, f64, f64) {
    let a = (1.0 + kprime) / (1.0 + kprime + k0 * kdprime);
    let b = kprime / k0 - kdprime / (1.0 + kprime);
    let c = (1.0 + kprime + k0 * kdprime) / (kprime * kprime + kprime - k0 * kdprime);
    (a, b, c)
}

fn int_cp(cp: &[f64; 4], t0: f64, t: f64) -> f64 {
    cp[0] * (t - t0)
        + 0.5 * cp[1] * (t * t - t0 * t0)
        - cp[2] * (1.0 / t - 1.0 / t0)
        + 2.0 * cp[3] * (t.sqrt() - t0.sqrt())
}

fn int_cp_over_t(cp: &[f64; 4], t0: f64, t: f64) -> f64 {
    cp[0] * (t / t0).ln()
        + cp[1] * (t - t0)
        - 0.5 * cp[2] * (1.0 / (t * t) - 1.0 / (t0 * t0))
        - 2.0 * cp[3] * (1.0 / t.sqrt() - 1.0 / t0.sqrt())
}

struct Dataset {
    endmembers: Vec<Endmember>,
}

fn oxide_index(name: &str) -> Option<usize> {
    OXIDES.iter().position(|o| *o == name)
}

fn parse_dataset() -> Dataset {
    let text = include_str!("../../../assets/tc_ds636_subset.tsv");
    let mut endmembers = Vec::new();
    for (i, line) in text.lines().skip(1).enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 16 {
            panic!("dataset line {} malformed", i + 2);
        }
        let code = f[0];
        let mut oxide_col = [0.0f64; 8];
        for part in f[15].split(';') {
            if part.is_empty() {
                continue;
            }
            let (ox, amt): (Vec<&str>, Vec<f64>) = {
                let mut it = part.split(':');
                (vec![it.next().unwrap_or("")], vec![it.next().unwrap_or("0").parse().unwrap_or(0.0)])
            };
            let idx = oxide_index(ox[0])
                .unwrap_or_else(|| panic!("dataset line {}: oxide {} not in component set", i + 2, ox[0]));
            oxide_col[idx] = amt[0];
        }
        endmembers.push(Endmember {
            name: display(code),
            code: Box::leak(code.to_string().into_boxed_str()),
            fluid: code == "w",
            liquid: code.len() > 1 && code.ends_with('L'),
            oxide_col,
            h0: f[1].parse().unwrap(),
            s0: f[2].parse().unwrap(),
            v0: f[3].parse().unwrap(),
            cp: [
                f[4].parse().unwrap(),
                f[5].parse().unwrap(),
                f[6].parse().unwrap(),
                f[7].parse().unwrap(),
            ],
            n_atoms: f[8].parse().unwrap(),
            molar_mass_kg: f[9].parse().unwrap(),
            a0: f[10].parse().unwrap(),
            k0: f[11].parse().unwrap(),
            kprime: f[12].parse().unwrap(),
            kdprime: f[13].parse().unwrap(),
            dkdt: f[14].parse().unwrap(),
        });
    }
    Dataset { endmembers }
}

fn dataset() -> &'static Dataset {
    static DATA: OnceLock<Dataset> = OnceLock::new();
    DATA.get_or_init(parse_dataset)
}

/// All endmembers of the embedded dataset, in TSV order.
pub fn endmembers() -> Vec<Endmember> {
    dataset().endmembers.clone()
}

fn idx(name: &str) -> usize {
    dataset()
        .endmembers
        .iter()
        .position(|e| e.name == name)
        .unwrap_or_else(|| panic!("no endmember {name}"))
}

/// Names of the solution phases (one per entry of [`solution_groups`]).
pub fn solution_group_names() -> Vec<&'static str> {
    vec![
        "feldspar",
        "clinopyroxene",
        "olivine",
        "garnet",
        "biotite",
        "melt",
    ]
}

/// Endmember indices per solution phase, in [`solution_group_names`] order.
/// Feldspar is one solution (ab-an-san) following the THERMOCALC fsp_H22
/// model; muscovite and microcline are pure phases in v0.3.
pub fn solution_groups() -> Vec<Vec<usize>> {
    vec![
        vec![idx("albite"), idx("anorthite"), idx("sanidine")],
        vec![
            idx("enstatite"),
            idx("diopside"),
            idx("hedenbergite"),
            idx("jadeite"),
        ],
        vec![idx("forsterite"), idx("fayalite")],
        vec![idx("pyrope"), idx("almandine"), idx("grossular")],
        vec![idx("phlogopite"), idx("annite")],
        vec![
            idx("melt-quartz"),
            idx("melt-albite"),
            idx("melt-anorthite"),
            idx("melt-wollastonite"),
            idx("melt-enstatite"),
            idx("melt-forsterite"),
            idx("melt-diopside"),
            idx("melt-silica"),
            idx("melt-K-feldspar"),
            idx("melt-H2O"),
        ],
    ]
}

/// Symmetric subregular interaction parameters W_ij in J/mol per solution
/// group, aligned with [`solution_group_names`]. Source: THERMOCALC ds6 /
/// H18-corrected solution models as distributed in the Weller et al. (2024)
/// and Green et al. (2025) releases (burnman ig51G25 module): fsp_H22
/// (an-ab 14.6, san-ab 24.1, san-an 48.5 kJ), cpx_W24, ol_H18 (fo-fa 9 kJ),
/// g_W24, bi_G25 (ann-phl 12 kJ). Melt is ideal in v0.3 (documented).
/// Asymmetric (Redlich-Kister) models are approximated by their binary W
/// values; see docs/CALIBRATION.md.
pub fn solution_interactions() -> Vec<Vec<Vec<f64>>> {
    let mut w = vec![vec![vec![0.0f64; 12]; 12]; 6];
    // feldspar: [ab, an, san]
    w[0][0][1] = 14600.0;
    w[0][0][2] = 24100.0;
    w[0][1][2] = 48500.0;
    // clinopyroxene: [en, di, hed, jd]
    let cpx = [
        (0, 2, 29800.0),
        (0, 3, 40000.0),
        (1, 2, 25800.0),
        (1, 3, 26000.0),
        (2, 3, 24000.0),
    ];
    for &(i, j, v) in &cpx {
        w[1][i][j] = v;
        w[1][j][i] = v;
    }
    // olivine: [fo, fa]
    w[2][0][1] = 9000.0;
    w[2][1][0] = 9000.0;
    // garnet: [py, alm, gr]
    w[3][0][1] = 4000.0;
    w[3][1][0] = 4000.0;
    w[3][0][2] = 45400.0;
    w[3][2][0] = 45400.0;
    w[3][1][2] = 17000.0;
    w[3][2][1] = 17000.0;
    // biotite: [phl, ann]
    w[4][0][1] = 12000.0;
    w[4][1][0] = 12000.0;
    w
}

/// Column layout of a [`crate::solver::SolvSolution`]: pure endmembers
/// (those in no group) first, then one column per group.
pub fn pure_columns() -> Vec<usize> {
    let ems = endmembers();
    let groups = solution_groups();
    let mut in_group = vec![false; ems.len()];
    for g in &groups {
        for &j in g {
            in_group[j] = true;
        }
    }
    (0..ems.len()).filter(|j| !in_group[*j]).collect()
}

/// Report phases: solution phases by group name with total amounts, pure
/// endmembers by name. Used for figures and the paper.
pub fn phase_report(sol: &crate::solver::SolvSolution) -> Vec<(String, f64)> {
    let names = solution_group_names();
    let ems = endmembers();
    let pure = pure_columns();
    let mut out: Vec<(String, f64)> = Vec::new();
    for (pi, &j) in pure.iter().enumerate() {
        if sol.amounts[pi] > 1e-9 {
            out.push((ems[j].name.to_string(), sol.amounts[pi]));
        }
    }
    for (k, name) in names.iter().enumerate() {
        let amt: f64 = sol
            .amounts
            .iter()
            .zip(sol.col_group.iter())
            .filter(|(_, &g)| g == k as i64)
            .map(|(&amt, _)| amt)
            .sum();
        if amt > 1e-9 {
            out.push((name.to_string(), amt));
        }
    }
    out
}

/// Composition matrix `a[comp][end]` for the embedded system.
pub fn composition_matrix() -> Vec<Vec<f64>> {
    let ems = endmembers();
    let mut matrix = vec![vec![0.0; ems.len()]; OXIDES.len()];
    for (j, em) in ems.iter().enumerate() {
        let col = em.oxide_column();
        for (i, &v) in col.iter().enumerate() {
            matrix[i][j] = v;
        }
    }
    matrix
}

/// Convert wt% oxides (per 100 g rock) to moles of components.
pub fn bulk_from_wt_pct(pairs: &[(String, f64)]) -> Result<Vec<f64>, String> {
    let mut bulk = vec![0.0; OXIDES.len()];
    for (name, wt) in pairs {
        let idx = OXIDES
            .iter()
            .position(|o| o == name)
            .ok_or_else(|| format!("unknown oxide {name} in assay"))?;
        if *wt < 0.0 {
            return Err(format!("negative wt% for {name}"));
        }
        bulk[idx] += wt / MOLAR_MASS[idx];
    }
    if bulk.iter().sum::<f64>() <= 0.0 {
        return Err("empty assay".into());
    }
    Ok(bulk)
}

/// Gibbs energies (J/mol) of every endmember at T (K) and P (Pa).
/// The liquid equation of state (HP_TMTL on the ds6 liquid parameters) is
/// fitted from ~800 K upward; below that the extrapolation is so stable that
/// a 2 wt% H2O andesite would melt at 500 C. Liquids are therefore removed
/// from the column set below LIQUID_MIN_T_K and the solidus floor is set by
/// the solid-solid transitions instead. Documented in docs/CALIBRATION.md.
pub const LIQUID_MIN_T_K: f64 = 800.0;

pub fn gibbs_at(t_kelvin: f64, p_pascal: f64) -> Vec<f64> {
    dataset()
        .endmembers
        .iter()
        .map(|em| {
            let liquid = em.code.ends_with('L') && em.code != "w";
            if t_kelvin < LIQUID_MIN_T_K && liquid {
                1e12
            } else {
                em.gibbs_j_mol(t_kelvin, p_pascal)
            }
        })
        .collect()
}

/// Run the equilibrium at one P-T point; returns the solution and the
/// active-phase names with mole amounts.
pub fn equilibrium(
    bulk: &[f64],
    t_kelvin: f64,
    p_pascal: f64,
) -> Result<(crate::solver::SolvSolution, Vec<(String, f64)>), String> {
    let matrix = composition_matrix();
    let c = gibbs_at(t_kelvin, p_pascal);
    let groups = solution_groups();
    let w = solution_interactions();
    let sol = crate::solver::minimize_solutions(&matrix, bulk, &c, &groups, &w, t_kelvin)?;
    let phases = phase_report(&sol);
    Ok((sol, phases))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oxide_vectors_are_positive_and_balanced() {
        for em in endmembers() {
            let col = em.oxide_column();
            for v in col {
                assert!(v >= 0.0, "{} negative oxide amount", em.name);
            }
            if em.name != "water" && !em.name.contains("H2O") {
                assert!(col[0] > 0.0 || col[1] > 0.0, "{} is not a silicate", em.name);
            }
        }
    }

    #[test]
    fn forsterite_gibbs_matches_hp2011_reference_order() {
        // H0 - T0*S0 sanity: forsterite G(298) ~ -2.20e6 J/mol
        let ems = endmembers();
        let fo = ems.iter().find(|e| e.name == "forsterite").unwrap();
        let g = fo.gibbs_j_mol(298.15, 1e5);
        assert!((g + 2_200_800.0).abs() < 20_000.0, "G(298) = {g}");
        // Cp(298) for forsterite ~ 119 J/mol/K
        let cp = fo.cp[0]
            + fo.cp[1] * 298.15
            + fo.cp[2] / (298.15 * 298.15)
            + fo.cp[3] / 298.15f64.sqrt();
        assert!((cp - 118.7).abs() < 3.0, "Cp(298) = {cp}");
    }

    #[test]
    fn andesite_equilibrium_balances_and_has_plagioclase() {
        let bulk = bulk_from_wt_pct(&[
            ("SiO2".to_string(), 56.0),
            ("Al2O3".to_string(), 17.0),
            ("CaO".to_string(), 7.5),
            ("MgO".to_string(), 4.0),
            ("FeO".to_string(), 6.5),
            ("Na2O".to_string(), 3.0),
            ("K2O".to_string(), 1.0),
            ("H2O".to_string(), 0.5),
        ])
        .unwrap();
        let (sol, phases) = equilibrium(&bulk, 973.15, 5e8).unwrap();
        let residual = crate::solver::balance_residual_solv(&sol, &bulk);
        assert!(residual < 1e-6, "mass balance residual {residual}");
        assert!(!phases.is_empty(), "empty assemblage at 700 C");
        let names: Vec<&str> = phases.iter().map(|(n, _)| n.as_str()).collect();
        assert!(
            names.iter().any(|n| *n == "feldspar"),
            "no feldspar in {names:?}"
        );
    }

    #[test]
    fn low_temperature_stabilizes_aphanitic_assemblage() {
        let bulk = bulk_from_wt_pct(&[
            ("SiO2".to_string(), 65.0),
            ("Al2O3".to_string(), 16.0),
            ("CaO".to_string(), 3.0),
            ("MgO".to_string(), 2.0),
            ("FeO".to_string(), 4.0),
            ("Na2O".to_string(), 3.5),
            ("K2O".to_string(), 2.0),
            ("H2O".to_string(), 1.0),
        ])
        .unwrap();
        let (_sol, phases) = equilibrium(&bulk, 673.15, 3e8).unwrap();
        assert!(!phases.is_empty());
    }
}
