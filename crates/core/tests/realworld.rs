//! Real-world case validation — docs/REALWORLD.md.
//!
//! The scientific approach: for each published geological case, state the
//! expectation from the literature, run stratum's equilibrium solver on a real
//! bulk composition, and compare the predicted assemblage / reaction to the
//! published pattern. These are pattern tests (assemblage sequences, reaction
//! directions, facies transitions), not exact-temperature tests, because
//! stratum carries a simplified embedded calibration (docs/CALIBRATION.md).

use stratum_core::thermo;

/// Average modern MORB (Gale et al. 2013-style, total iron as FeO, 0.5 wt% H2O).
const MORB: [(&str, f64); 8] = [
    ("SiO2", 50.0),
    ("Al2O3", 14.5),
    ("CaO", 11.0),
    ("MgO", 8.0),
    ("FeO", 8.5),
    ("Na2O", 2.8),
    ("K2O", 0.15),
    ("H2O", 0.5),
];

/// Average pelite (roughly Pa87 / typical greywacke-pelite).
const PELITE: [(&str, f64); 8] = [
    ("SiO2", 60.0),
    ("Al2O3", 18.0),
    ("CaO", 1.0),
    ("MgO", 2.5),
    ("FeO", 6.0),
    ("Na2O", 1.0),
    ("K2O", 3.5),
    ("H2O", 1.5),
];

/// A calcite+quartz marble (contact-metamorphism protolith).
const MARBLE: [(&str, f64); 3] = [("CaO", 28.0), ("SiO2", 50.0), ("CO2", 22.0)];

fn solve(bulk_wt: &[(&str, f64)], t_c: f64, p_pa: f64) -> Vec<(String, f64)> {
    let bulk = thermo::bulk_from_wt_pct(
        &bulk_wt
            .iter()
            .map(|&(n, w)| (n.to_string(), w))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let sys = thermo::active_system(&bulk);
    let t = t_c + 273.15;
    let c = sys.gibbs_at(t, p_pa);
    let sol = stratum_core::solver::minimize_solutions(
        &sys.matrix,
        &sys.bulk,
        &c,
        &sys.groups,
        &sys.models,
        t,
        p_pa,
        None,
    )
    .unwrap();
    sys.phase_report(&sol)
}

fn amount(phases: &[(String, f64)], name: &str) -> f64 {
    phases
        .iter()
        .find(|(n, _)| n == name)
        .map(|(_, a)| *a)
        .unwrap_or(0.0)
}

/// Modern MORB: ol + plagioclase + clinopyroxene at ridge conditions, and a
/// hydrous solidus near ~1000-1200 C at 0.3 GPa.
#[test]
fn realworld_morb_assemblage_and_solidus() {
    let sub = solve(&MORB, 700.0, 0.3e9);
    println!("MORB 700 C / 0.3 GPa: {sub:?}");
    assert!(
        amount(&sub, "feldspar") > 1e-6,
        "MORB should carry plagioclase"
    );
    assert!(
        amount(&sub, "clinopyroxene") > 1e-6,
        "MORB should carry clinopyroxene"
    );
    let hot = solve(&MORB, 1300.0, 0.3e9);
    println!("MORB 1300 C / 0.3 GPa: {hot:?}");
    assert!(
        amount(&hot, "melt") > 1e-6,
        "MORB at 1300 C / 0.3 GPa should be above its solidus"
    );
}

/// Subducted MORB crosses into the eclogite facies: plagioclase gives way to
/// garnet + omphacite (jadeite-rich clinopyroxene) with increasing pressure.
#[test]
fn realworld_eclogite_facies_transition() {
    let low = solve(&MORB, 800.0, 1.0e9);
    let high = solve(&MORB, 800.0, 2.5e9);
    println!("MORB 800 C / 1.0 GPa: {low:?}");
    println!("MORB 800 C / 2.5 GPa: {high:?}");
    // Plagioclase-out: the feldspar group shrinks as pressure crosses into the
    // eclogite facies, which is garnet + omphacite (jadeite-rich clinopyroxene).
    assert!(
        amount(&high, "feldspar") < amount(&low, "feldspar"),
        "plagioclase should give way with pressure (plagioclase-out)"
    );
    assert!(
        amount(&high, "garnet") > 1e-6 && amount(&high, "clinopyroxene") > 1e-6,
        "eclogite facies = garnet + omphacite"
    );
}

/// Calcite + quartz marble: contact metamorphism drives
/// calcite + quartz = wollastonite + CO2 above the decarbonation reaction.
#[test]
fn realworld_marble_decarbonation() {
    let cold = solve(&MARBLE, 500.0, 0.3e9);
    let hot = solve(&MARBLE, 850.0, 0.3e9);
    println!("marble 500 C / 0.3 GPa: {cold:?}");
    println!("marble 850 C / 0.3 GPa: {hot:?}");
    assert_eq!(
        amount(&cold, "wollastonite"),
        0.0,
        "no wollastonite below the decarbonation reaction"
    );
    assert!(
        amount(&hot, "wollastonite") > 1e-6,
        "wollastonite should appear above the decarbonation reaction"
    );
}

/// Barrovian pelite (partial — stratum carries no chlorite or staurolite):
/// biotite then garnet enter the assemblage with increasing temperature.
#[test]
fn realworld_pelite_index_mineral_sequence() {
    let low = solve(&PELITE, 450.0, 0.5e9);
    let high = solve(&PELITE, 700.0, 0.5e9);
    println!("pelite 450 C / 0.5 GPa: {low:?}");
    println!("pelite 700 C / 0.5 GPa: {high:?}");
    assert!(
        amount(&low, "biotite") > 1e-6 || amount(&high, "biotite") > 1e-6,
        "biotite should be in the pelite sequence"
    );
    assert!(
        amount(&high, "garnet") > 1e-6,
        "garnet should be in the sequence"
    );
    // Al2SiO5 polymorph transition: kyanite is the low-T polymorph, sillimanite
    // the high-T one — a real Barrovian index-mineral signal.
    assert!(
        amount(&low, "kyanite") > 1e-6,
        "kyanite is the low-T Al2SiO5 polymorph"
    );
    assert!(
        amount(&high, "sillimanite") > 1e-6,
        "sillimanite is the high-T Al2SiO5 polymorph"
    );
}