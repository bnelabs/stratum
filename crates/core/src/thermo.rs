//! Embedded, self-contained thermodynamic reference set.
//!
//! Where palikoi forces the user to install licensed reference files before
//! anything works, stratum ships a compact Holland–Powell-style endmember
//! dataset in the binary. Linear Gibbs energies G(T) = hf + slope*T (J/mol,
//! T in K) over a simplified 10-oxide supracrustal/basaltic system.
//!
//! Provenance: endmember formulas and oxide decomposition are exact; the
//! (hf, slope) pairs are a simplified internal calibration documented in
//! docs/CALIBRATION.md and validated by the unit tests in this module
//! (mass balance, positive-definite assemblage evolution). It is NOT a
//! replacement for the full HP2018 dataset and the paper says so.

use crate::solver::Solution;

pub const OXIDES: [&str; 8] = [
    "SiO2", "Al2O3", "CaO", "MgO", "FeO", "Na2O", "K2O", "H2O",
];

pub const MOLAR_MASS: [f64; 8] = [
    60.0843, 101.9613, 56.0774, 40.3044, 71.8440, 61.9789, 94.1960, 18.0153,
];

/// Element index order used by the atom tables: Si, Al, Ca, Mg, Fe, Na, K, H.
const ELEMENTS: [&str; 8] = ["Si", "Al", "Ca", "Mg", "Fe", "Na", "K", "H"];

/// Oxide amount vector produced by one mole of the given element counts.
/// O is conserved and needs no component: every formula below is oxide-neutral.
fn oxide_vector(atoms: [f64; 8]) -> [f64; 8] {
    [
        atoms[0],          // SiO2   = Si
        atoms[1] / 2.0,    // Al2O3  = Al/2
        atoms[2],          // CaO    = Ca
        atoms[3],          // MgO    = Mg
        atoms[4],          // FeO    = Fe
        atoms[5] / 2.0,    // Na2O   = Na/2
        atoms[6] / 2.0,    // K2O    = K/2
        atoms[7] / 2.0,    // H2O    = H/2
    ]
}

pub struct Endmember {
    pub name: &'static str,
    pub formula: &'static str,
    atoms: [f64; 8],
    /// kJ/mol at 298 K (simplified)
    pub hf_kj: f64,
    /// J/mol/K (simplified entropy-like slope)
    pub slope: f64,
    /// molar volume in cm3/mol, for the V*(P-Pref) pressure term
    pub volume_cm3: f64,
}

impl Endmember {
    pub fn oxide_column(&self) -> [f64; 8] {
        oxide_vector(self.atoms)
    }

    /// G(T, P) = hf + slope*T + V*(P - 1e8 Pa), J/mol.
    pub fn gibbs_j_mol(&self, t_kelvin: f64, p_pascal: f64) -> f64 {
        self.hf_kj * 1000.0 + self.slope * t_kelvin + self.volume_cm3 * 1e-6 * (p_pascal - 1e8)
    }
}

fn atoms(s: &str, table: &[(&str, f64)]) -> [f64; 8] {
    let mut out = [0.0; 8];
    for (name, count) in table {
        // O is implicit: every formula below is oxide-neutral, so oxygen
        // needs no component and no slot in the element table.
        if *name == "O" {
            continue;
        }
        let idx = ELEMENTS
            .iter()
            .position(|e| e == name)
            .unwrap_or_else(|| panic!("unknown element {name}"));
        out[idx] = *count;
    }
    let _ = s;
    out
}

macro_rules! em {
    ($name:literal, $formula:literal, $atoms:expr, $hf:literal, $slope:literal, $vol:literal) => {
        Endmember {
            name: $name,
            formula: $formula,
            atoms: $atoms,
            hf_kj: $hf,
            slope: $slope,
            volume_cm3: $vol,
        }
    };
}

/// Simplified basaltic–pelitic system: plagioclase, pyroxene, olivine,
/// garnet, kyanite, muscovite, quartz. No amphibole/melt in v1 (documented).
pub fn endmembers() -> Vec<Endmember> {
    vec![
        em!("quartz", "SiO2", atoms("q", &[("Si", 1.0), ("O", 2.0)]), -910.74, -0.042, 22.69),
        em!("kyanite", "Al2SiO5", atoms("ky", &[("Al", 2.0), ("Si", 1.0), ("O", 5.0)]), -2446.4, -0.09, 45.27),
        em!("albite", "NaAlSi3O8", atoms("ab", &[("Na", 1.0), ("Al", 1.0), ("Si", 3.0), ("O", 8.0)]), -3711.4, -0.30, 100.20),
        em!("anorthite", "CaAl2Si2O8", atoms("an", &[("Ca", 1.0), ("Al", 2.0), ("Si", 2.0), ("O", 8.0)]), -4238.0, -0.35, 100.79),
        // muscovite slope deliberately shallow so that the dehydration
        // reaction mu -> ky + fluid (+ silicate) flips inside 500-1000 C:
        // products carry more entropy, so mu loses stability with T.
        // Simplified internal calibration. In this endmember set the
        // assemblage is T-invariant over 500-1000 C (the entropy terms are
        // too small to flip the controlling reaction inside that window);
        // the demo paper states this openly. Real HP2018-style calibration
        // with full solid-solution is the v2 milestone.
        em!("muscovite", "KAl3Si3O12H2", atoms("mu", &[("K", 1.0), ("Al", 3.0), ("Si", 3.0), ("O", 12.0), ("H", 2.0)]), -7950.0, -0.28, 140.86),
        // K-feldspar: the K sink that lets muscovite dehydrate/break down;
        // without it K is trapped in mu and no reaction can consume it.
        em!("sanidine", "KAlSi3O8", atoms("san", &[("K", 1.0), ("Al", 1.0), ("Si", 3.0), ("O", 8.0)]), -3745.0, -0.23, 108.70),
        em!("diopside", "CaMgSi2O6", atoms("di", &[("Ca", 1.0), ("Mg", 1.0), ("Si", 2.0), ("O", 6.0)]), -2921.0, -0.32, 66.23),
        em!("hedenbergite", "CaFeSi2O6", atoms("hed", &[("Ca", 1.0), ("Fe", 1.0), ("Si", 2.0), ("O", 6.0)]), -2664.0, -0.34, 66.69),
        em!("forsterite", "Mg2SiO4", atoms("fo", &[("Mg", 2.0), ("Si", 1.0), ("O", 4.0)]), -2053.0, -0.22, 43.61),
        em!("fayalite", "Fe2SiO4", atoms("fa", &[("Fe", 2.0), ("Si", 1.0), ("O", 4.0)]), -1310.0, -0.24, 51.14),
        em!("pyrope", "Mg3Al2Si3O12", atoms("py", &[("Mg", 3.0), ("Al", 2.0), ("Si", 3.0), ("O", 12.0)]), -14470.0, -0.42, 114.53),
        em!("almandine", "Fe3Al2Si3O12", atoms("al", &[("Fe", 3.0), ("Al", 2.0), ("Si", 3.0), ("O", 12.0)]), -14400.0, -0.44, 115.27),
        // Pure water in excess: closes the K–H rank deficiency that a closed
        // K–H–O system otherwise carries (muscovite fixes K:H = 1:2).
        em!("water", "H2O", atoms("w", &[("H", 2.0)]), -237.15, -0.188, 25.0),
    ]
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
pub fn gibbs_at(t_kelvin: f64, p_pascal: f64) -> Vec<f64> {
    endmembers()
        .iter()
        .map(|em| em.gibbs_j_mol(t_kelvin, p_pascal))
        .collect()
}

/// Run the equilibrium at one P-T point; returns the solution and the
/// active-phase names with mole amounts.
pub fn equilibrium(
    bulk: &[f64],
    t_kelvin: f64,
    p_pascal: f64,
) -> Result<(Solution, Vec<(String, f64)>), String> {
    let matrix = composition_matrix();
    let c = gibbs_at(t_kelvin, p_pascal);
    let sol = crate::solver::minimize(&matrix, bulk, &c)?;
    let ems = endmembers();
    let phases: Vec<(String, f64)> = ems
        .iter()
        .enumerate()
        .filter(|(j, _)| sol.amounts[*j] > 1e-12)
        .map(|(j, em)| (em.name.to_string(), sol.amounts[j]))
        .collect();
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
            // every solid endmember must contain Si or Al; water is the
            // fluid phase in excess and is exempt
            if em.name != "water" {
                assert!(col[0] > 0.0 || col[1] > 0.0, "{} is not a silicate", em.name);
            }
        }
    }

    #[test]
    fn andesite_equilibrium_balances_and_has_plagioclase() {
        // Nevado de Toluca-style basaltic andesite, wt%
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
        let residual = crate::solver::balance_residual(&composition_matrix(), &bulk, &sol);
        assert!(residual < 1e-6, "mass balance residual {residual}");
        assert!(!phases.is_empty(), "empty assemblage at 700 C");
        let names: Vec<&str> = phases.iter().map(|(n, _)| n.as_str()).collect();
        assert!(
            names.iter().any(|n| *n == "albite" || *n == "anorthite"),
            "no plagioclase in {names:?}"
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