//! Embedded thermodynamic reference set: THERMOCALC endmember dataset 6.36
//! plus the asymmetric (van-Laar / Redlich-Kister) solution models of the
//! THERMOCALC igG25 release.
//!
//! The endmember table comes from `assets/tc_ds636_subset.tsv`, a curated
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
//!
//! The melt is no longer a set of ideal stoichiometric sinks: it is the
//! burnman `liq_G25w` activity model (Green et al. 2025, after Holland et
//! al. 2018), restricted to the 8-oxide component basis. Its endmembers are
//! composite liquids (`q4L = 4 qL + dE - T dS + dV (P - P0)` and friends,
//! burnman `CombinedMineral` / MechanicalSolution semantics) built on eight
//! liquid bases carried as internal, non-column endmembers. Every solution
//! group carries the full asymmetric model: site-based (Temkin) ideal
//! mixing plus van-Laar excess with temperature- and pressure-dependent
//! interaction parameters ([`SolutionModel`], [`solution_models`]).

use std::sync::OnceLock;

pub const OXIDES: [&str; 10] = [
    "SiO2", "Al2O3", "CaO", "MgO", "FeO", "Na2O", "K2O", "H2O", "TiO2", "CO2",
];

pub const MOLAR_MASS: [f64; 10] = [
    60.0843, 101.9613, 56.0774, 40.3044, 71.8440, 61.9789, 94.1960, 18.0153, 79.8658,
    44.0095,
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
        // liq_G25w composite melt endmembers (T2)
        "q4L" => "melt-quartz",
        "slL" => "melt-silica",
        "wo1L" => "melt-wollastonite",
        "fo2L" => "melt-forsterite",
        "fa2L" => "melt-fayalite",
        "jdL" => "melt-jadeite",
        "kjL" => "melt-K-feldspar",
        "ctL" => "melt-Ca-tschermaks",
        "h2o1L" => "melt-H2O",
        // T3: Ti oxide + epidote-group + amphibole endmembers
        "ru" => "rutile",
        "ilm" => "ilmenite",
        "sph" => "titanite",
        "zo" => "zoisite",
        "cz" => "clinozoisite",
        "tr" => "tremolite",
        "ged" => "gedrite",
        // T4: carbonate + CO2 fluid endmembers + wollastonite (decarbonation)
        "cc" => "calcite",
        "dol" => "dolomite",
        "sid" => "siderite",
        "co2" => "carbon dioxide",
        "wo" => "wollastonite",
        "w" => "water",
        other => panic!("undisplayed endmember code {other}"),
    }
}

#[derive(Clone)]
pub struct Endmember {
    pub name: &'static str,
    pub code: &'static str,
    /// true for the ideal-gas fluid phase
    fluid: bool,
    /// true for liquid endmembers (HP_TMTL equation of state)
    liquid: bool,
    /// Composite (burnman `CombinedMineral` / MechanicalSolution) endmember:
    /// a linear combination of liquid bases (indices into `Dataset::bases`)
    /// plus constant adjustments, with
    /// `G = sum_i n_i G_i(T,P) + dE - T dS + dV (P - P0)` in J/mol, J/mol/K
    /// and m3/mol. `None` for ordinary (single-basis) endmembers.
    composite: Option<(Vec<(usize, f64)>, f64, f64, f64)>,
    /// CoRK (Holland & Powell 1991) fluid equation of state — the T4 CO2
    /// fluid. `None` for every other endmember.
    cork: Option<CorkParams>,
    oxide_col: [f64; 10],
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

/// CoRK (Compensated Redlich-Kwong, Holland & Powell 1991) fluid EOS
/// parameters: the 4x2 CoRK coefficient matrix plus the critical point
/// (T_c, P_c). Used for the T4 CO2 fluid.
#[derive(Clone, Copy)]
pub struct CorkParams {
    pub coeffs: [[f64; 2]; 4],
    pub t_c: f64,
    pub p_c: f64,
}

impl Endmember {
    pub fn oxide_column(&self) -> [f64; 10] {
        self.oxide_col
    }

    /// Grams per mole.
    pub fn molar_mass(&self) -> f64 {
        self.molar_mass_kg * 1000.0
    }

    /// Gibbs energy in J/mol at T (K), P (Pa).
    pub fn gibbs_j_mol(&self, t_kelvin: f64, p_pascal: f64) -> f64 {
        if let Some((parts, de, ds, dv)) = &self.composite {
            // MechanicalSolution semantics: the composite Gibbs is the
            // linear combination of the base endmember Gibbs energies plus
            // the constant energy/entropy/volume adjustments.
            let mut g = de - t_kelvin * ds + dv * (p_pascal - P0);
            for &(bi, n) in parts {
                g += n * dataset().bases[bi].gibbs_j_mol(t_kelvin, p_pascal);
            }
            return g;
        }
        let h = self.h0 + int_cp(&self.cp, T0, t_kelvin);
        let s = self.s0 + int_cp_over_t(&self.cp, T0, t_kelvin);
        let g_thermal = h - t_kelvin * s;
        if let Some(cork) = &self.cork {
            // CoRK fluid (Holland & Powell 1991 eq. 8): the pressure term is
            // the analytic integral of the CoRK volume from the 1 bar reference.
            return g_thermal + cork_rtlnf(cork, t_kelvin, p_pascal);
        }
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

/// The CoRK pressure term `RT ln f` (Holland & Powell 1991 eq. 8): the
/// analytic integral of the CoRK molar volume from the 1 bar reference state.
/// The CO2 reference pressure is P_0 = 0 (as distributed in burnman), so the
/// relative pressure is the absolute pressure and the ideal-gas logarithm is
/// referenced to 1 bar via the `1e-5` factor.
fn cork_rtlnf(cork: &CorkParams, t: f64, p: f64) -> f64 {
    if cork.t_c == 0.0 {
        return 0.0;
    }
    let rt = RGAS * t;
    let tc = cork.t_c;
    let pc = cork.p_c;
    let c = &cork.coeffs;
    // temperature-dependent CoRK coefficients (_cork_variables, HP1991)
    let c0 = c[0][0] * tc.powf(2.5) / pc + c[0][1] * tc.powf(1.5) / pc * t;
    let c1 = c[1][0] * tc / pc;
    let c2 = c[2][0] * tc / pc.powf(1.5) + c[2][1] / pc.powf(1.5) * t;
    let c3 = c[3][0] * tc / pc.powf(2.0) + c[3][1] / pc.powf(2.0) * t;
    let pr = p;
    rt * (1e-5 * pr).ln()
        + c1 * pr
        + c0 / (c1 * t.sqrt()) * ((rt + c1 * pr).ln() - (rt + 2.0 * c1 * pr).ln())
        + (2.0 / 3.0) * c2 * pr * pr.sqrt()
        + (c3 / 2.0) * pr * pr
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
    /// Internal liquid bases: the components of the composite melt
    /// endmembers. Not columns of the minimisation, not reported phases.
    bases: Vec<Endmember>,
}

fn oxide_index(name: &str) -> Option<usize> {
    OXIDES.iter().position(|o| *o == name)
}

/// Liquid endmember bases of the liq_G25w melt model (THERMOCALC ds6.36
/// HP_TMTL parameters as distributed in burnman `HPx_ds636.py`). These are
/// the building blocks of the composite melt endmembers, not phases.
struct LiquidBase {
    code: &'static str,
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
    oxide_col: [f64; 10],
}

const LIQUID_BASES: &[LiquidBase] = &[
    LiquidBase { code: "qL", h0: -921102.0, s0: 16.4, v0: 2.73e-5, cp: [82.5, 0.0, 0.0, 0.0], n_atoms: 3.0, molar_mass_kg: 0.0600843, a0: 0.0, k0: 2.2e10, kprime: 9.46, kdprime: -4.3e-10, dkdt: -3.5e6, oxide_col: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] },
    LiquidBase { code: "h2oL", h0: -281655.0, s0: 66.6, v0: 1.3355e-5, cp: [65.0, 0.0, 0.0, 0.0], n_atoms: 3.0, molar_mass_kg: 0.01801528, a0: 6.26e-4, k0: 4.228e9, kprime: 4.0, kdprime: -9.46073793755913e-10, dkdt: -1.06e6, oxide_col: [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0] },
    LiquidBase { code: "foL", h0: -2237206.0, s0: -62.0, v0: 4.312e-5, cp: [269.4, 0.0, 0.0, 0.0], n_atoms: 7.0, molar_mass_kg: 0.1406931, a0: 9.2e-5, k0: 3.62e10, kprime: 10.06, kdprime: -2.7790055248618786e-10, dkdt: -4.4e6, oxide_col: [1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] },
    LiquidBase { code: "faL", h0: -1462697.0, s0: 96.0, v0: 4.677e-5, cp: [243.7, 0.0, 0.0, 0.0], n_atoms: 7.0, molar_mass_kg: 0.2037731, a0: 1.071e-4, k0: 2.9e10, kprime: 10.42, kdprime: -3.593103448275862e-10, dkdt: -5.5e6, oxide_col: [1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0] },
    LiquidBase { code: "woL", h0: -1642633.0, s0: 22.5, v0: 3.985e-5, cp: [167.4, 0.0, 0.0, 0.0], n_atoms: 5.0, molar_mass_kg: 0.1161617, a0: 6.69e-5, k0: 3.25e10, kprime: 9.38, kdprime: -2.8861538461538464e-10, dkdt: -2.0e6, oxide_col: [1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] },
    LiquidBase { code: "silL", h0: -2593972.0, s0: 10.0, v0: 6.051e-5, cp: [253.0, 0.0, 0.0, 0.0], n_atoms: 8.0, molar_mass_kg: 0.1620455, a0: 4.08e-5, k0: 2.2e10, kprime: 6.36, kdprime: -2.890909090909091e-10, dkdt: -2.9e6, oxide_col: [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] },
    LiquidBase { code: "kspL", h0: -3985140.0, s0: 129.2, v0: 1.1431e-4, cp: [368.0, 0.0, 0.0, 0.0], n_atoms: 13.0, molar_mass_kg: 0.2783315, a0: 4.93e-5, k0: 1.73e10, kprime: 6.84, kdprime: -3.953757225433526e-10, dkdt: -9.0e5, oxide_col: [3.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0] },
    LiquidBase { code: "abL", h0: -3925460.0, s0: 149.9, v0: 1.0858e-4, cp: [358.0, 0.0, 0.0, 0.0], n_atoms: 13.0, molar_mass_kg: 0.262223, a0: 3.37e-5, k0: 1.76e10, kprime: 14.35, kdprime: -8.153409090909091e-10, dkdt: -2.6e6, oxide_col: [3.0, 0.5, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0] },
];

/// liq_G25w composite melt endmembers restricted to the 8-oxide basis
/// (burnman ig51G25 `CombinedMineral` definitions; the Fe3+/Cr/Ti-bearing
/// hmL, ekL and tiL endmembers return with the T3 component expansion).
/// `parts` are (base code, stoichiometric coefficient); adjustments are
/// [dE, dS, dV] in J/mol, J/mol/K, m3/mol.
struct CompositeDef {
    code: &'static str,
    parts: &'static [(&'static str, f64)],
    de: f64,
    ds: f64,
    dv: f64,
}

const LIQ_G25W: &[CompositeDef] = &[
    CompositeDef { code: "q4L", parts: &[("qL", 4.0)], de: 1570.0, ds: -0.0, dv: -3.1e-7 },
    CompositeDef { code: "slL", parts: &[("silL", 1.0)], de: 7070.0, ds: -0.0, dv: -3.34e-6 },
    CompositeDef { code: "wo1L", parts: &[("woL", 1.0)], de: 650.0, ds: -0.0, dv: -1.3e-6 },
    CompositeDef { code: "fo2L", parts: &[("foL", 2.0)], de: 7740.0, ds: -0.0, dv: -1.56e-6 },
    CompositeDef { code: "fa2L", parts: &[("faL", 2.0)], de: 13850.0, ds: -0.0, dv: -5.4e-7 },
    CompositeDef { code: "jdL", parts: &[("abL", 1.0), ("qL", -1.0)], de: 11310.0, ds: -0.0, dv: -9.2e-7 },
    CompositeDef { code: "kjL", parts: &[("kspL", 1.0), ("qL", -1.0)], de: 11690.0, ds: -0.0, dv: -2.02e-6 },
    CompositeDef { code: "ctL", parts: &[("woL", 1.0), ("silL", 1.0), ("qL", -1.0)], de: -106160.0, ds: -55.0, dv: 5.2e-7 },
    CompositeDef { code: "h2o1L", parts: &[("h2oL", 1.0)], de: 3590.0, ds: 4.1, dv: 6.5e-9 },
];

fn parse_dataset() -> Dataset {
    let text = include_str!("../../../assets/tc_ds636_subset.tsv");
    let mut endmembers = Vec::new();
    for (i, line) in text.lines().skip(1).enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 16 {
            panic!("dataset line {} malformed", i + 2);
        }
        let code = f[0];
        let mut oxide_col = [0.0f64; 10];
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
            composite: None,
            cork: None,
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

    // internal liquid bases (components of the composite melt endmembers)
    let mut bases = Vec::new();
    for lb in LIQUID_BASES {
        bases.push(Endmember {
            name: Box::leak(lb.code.to_string().into_boxed_str()),
            code: Box::leak(lb.code.to_string().into_boxed_str()),
            fluid: false,
            liquid: true,
            composite: None,
            cork: None,
            oxide_col: lb.oxide_col,
            h0: lb.h0,
            s0: lb.s0,
            v0: lb.v0,
            cp: lb.cp,
            n_atoms: lb.n_atoms,
            molar_mass_kg: lb.molar_mass_kg,
            a0: lb.a0,
            k0: lb.k0,
            kprime: lb.kprime,
            kdprime: lb.kdprime,
            dkdt: lb.dkdt,
        });
    }
    let base_index = |code: &str| {
        bases
            .iter()
            .position(|b| b.code == code)
            .unwrap_or_else(|| panic!("liquid base {code} not defined"))
    };

    // composite melt endmembers (liq_G25w, 8-oxide restriction)
    for cd in LIQ_G25W {
        let parts: Vec<(usize, f64)> = cd.parts.iter().map(|&(c, n)| (base_index(c), n)).collect();
        let mut oxide_col = [0.0f64; 10];
        let (mut molar_mass, mut n_atoms) = (0.0, 0.0);
        let (mut h0, mut s0, mut v0) = (0.0, 0.0, 0.0);
        let mut cp = [0.0f64; 4];
        for &(bi, n) in &parts {
            let b = &bases[bi];
            for k in 0..10 {
                oxide_col[k] += n * b.oxide_col[k];
            }
            molar_mass += n * b.molar_mass_kg;
            n_atoms += n * b.n_atoms;
            h0 += n * b.h0;
            s0 += n * b.s0;
            v0 += n * b.v0;
            for k in 0..4 {
                cp[k] += n * b.cp[k];
            }
        }
        // nominal pure-endmember parameters (the composite branch of
        // gibbs_j_mol supersedes them; kept consistent for reporting)
        h0 += cd.de;
        s0 += cd.ds;
        v0 += cd.dv;
        endmembers.push(Endmember {
            name: display(cd.code),
            code: Box::leak(cd.code.to_string().into_boxed_str()),
            fluid: false,
            liquid: true,
            composite: Some((parts, cd.de, cd.ds, cd.dv)),
            cork: None,
            oxide_col,
            h0,
            s0,
            v0,
            cp,
            n_atoms,
            molar_mass_kg: molar_mass,
            a0: 0.0,
            k0: 0.0,
            kprime: 0.0,
            kdprime: 0.0,
            dkdt: 0.0,
        });
    }

    // T4: the CO2 fluid endmember (CoRK equation of state, Holland & Powell
    // 1991). A pure fluid phase like water, but its pressure term is the
    // analytic CoRK volume integral rather than the ideal-gas term; it is the
    // carbon dioxide component of the decarbonation reactions (T4).
    endmembers.push(Endmember {
        name: display("co2"),
        code: Box::leak("co2".to_string().into_boxed_str()),
        fluid: true,
        liquid: false,
        composite: None,
        cork: Some(CorkParams {
            coeffs: [
                [54.5963, -8.6392],
                [0.918301, 0.0],
                [-0.0330558, 0.00230524],
                [0.000693054, -8.38293e-05],
            ],
            t_c: 304.2,
            p_c: 7.38e6,
        }),
        oxide_col: [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
        h0: -393510.0,
        s0: 213.7,
        v0: 0.0,
        cp: [87.8, -0.002644, 706400.0, -998.9],
        n_atoms: 3.0,
        molar_mass_kg: 0.0440095,
        a0: 0.0,
        k0: 0.0,
        kprime: 0.0,
        kdprime: 0.0,
        dkdt: 0.0,
    });

    Dataset { endmembers, bases }
}

fn dataset() -> &'static Dataset {
    static DATA: OnceLock<Dataset> = OnceLock::new();
    DATA.get_or_init(parse_dataset)
}

/// All endmembers of the embedded dataset, in TSV order followed by the
/// composite melt endmembers.
pub fn endmembers() -> Vec<Endmember> {
    dataset().endmembers.clone()
}

/// Names of the solution phases (one per entry of [`solution_groups`]).
pub fn solution_group_names() -> Vec<&'static str> {
    vec![
        "feldspar",
        "clinopyroxene",
        "olivine",
        "garnet",
        "biotite",
        "epidote",
        "amphibole",
        "melt",
    ]
}

/// A neutral solution model: identity site occupancies and unit
/// multiplicities reduce the site-ideal term exactly to `RT sum x ln x`, and
/// the interaction parameters vanish — ideal mixing. Used for the T3
/// epidote (zoisite-clinozoisite) and amphibole (tremolite-gedrite) joins,
/// whose reference ig51 models (ep_H11, amp_G16) carry Fe3+/Na/K/Ti
/// endmembers outside the Fe2+ component basis; the joins are therefore
/// carried as ideal until the component basis widens (docs/CALIBRATION.md).
fn neutral_model(n: usize) -> SolutionModel {
    let jag = || (0..n.saturating_sub(1)).map(|i| vec![0.0f64; n - 1 - i]).collect();
    SolutionModel {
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

/// Endmember indices per solution phase, in [`solution_group_names`] order.
/// Feldspar is one solution (ab-an-san) following the THERMOCALC fsp_H22
/// model; muscovite and microcline are pure phases. The melt group carries
/// the liq_G25w composite endmembers in model order
/// [q4L, slL, wo1L, fo2L, fa2L, jdL, kjL, ctL, h2o1L].
pub fn solution_groups() -> Vec<Vec<usize>> {
    groups_for(&endmembers())
}

/// The solution groups resolved against a specific endmember list (used by
/// [`solution_groups`] and by [`active_system`] for the CO2-free reduction,
/// where the endmember indices differ from the global list).
fn groups_for(ems: &[Endmember]) -> Vec<Vec<usize>> {
    let at = |name: &str| {
        ems.iter()
            .position(|e| e.name == name)
            .unwrap_or_else(|| panic!("no endmember {name}"))
    };
    vec![
        vec![at("albite"), at("anorthite"), at("sanidine")],
        vec![
            at("enstatite"),
            at("diopside"),
            at("hedenbergite"),
            at("jadeite"),
        ],
        vec![at("forsterite"), at("fayalite")],
        vec![at("pyrope"), at("almandine"), at("grossular")],
        vec![at("phlogopite"), at("annite")],
        vec![at("zoisite"), at("clinozoisite")],
        vec![at("tremolite"), at("gedrite")],
        vec![
            at("melt-quartz"),
            at("melt-silica"),
            at("melt-wollastonite"),
            at("melt-forsterite"),
            at("melt-fayalite"),
            at("melt-jadeite"),
            at("melt-K-feldspar"),
            at("melt-Ca-tschermaks"),
            at("melt-H2O"),
        ],
    ]
}

/// The thermodynamic system actually active for a bulk composition.
///
/// Carrying every component through every LP makes equilibria that lack a
/// component combinatorially expensive (C(n,10) instead of C(n,8)) for
/// dimensions that are degenerate there. [`active_system`] therefore drops the
/// components a bulk carries none of — and that no solution-group member
/// carries, so the groups and their activity models stay intact — together
/// with the pure endmembers carrying them (the carbonates and CO2 fluid for a
/// CO2-free bulk; rutile, ilmenite and titanite for a TiO2-free one). The
/// reduced bulk, composition matrix, group indices and endmember subset are
/// all consistent, so the solver runs unchanged on either basis.
pub struct ActiveSystem {
    pub endmembers: Vec<Endmember>,
    /// Composition matrix `a[comp][end]`, `comp` in `0..bulk.len()`.
    pub matrix: Vec<Vec<f64>>,
    pub groups: Vec<Vec<usize>>,
    pub models: Vec<SolutionModel>,
    /// Bulk reduced to the active component basis.
    pub bulk: Vec<f64>,
    /// Indices into the full [`OXIDES`] basis of the active components, in the
    /// order they appear in [`Self::matrix`] / [`Self::bulk`], for consumers
    /// that need full-basis quantities (e.g. molar masses).
    pub active_comp: Vec<usize>,
}

impl ActiveSystem {
    /// Gibbs energies (J/mol) of the active endmembers at T (K), P (Pa), with
    /// the [`LIQUID_MIN_T_K`] liquid suppression.
    pub fn gibbs_at(&self, t_kelvin: f64, p_pascal: f64) -> Vec<f64> {
        self.endmembers
            .iter()
            .map(|em| {
                let liquid = em.code.ends_with('L') && em.code != "w";
                if liquid && t_kelvin < liquid_min_stability_t(em) {
                    1e12
                } else {
                    em.gibbs_j_mol(t_kelvin, p_pascal)
                }
            })
            .collect()
    }

    /// Indices of the pure (ungrouped) endmembers — the leading columns.
    pub fn pure_columns(&self) -> Vec<usize> {
        let mut in_group = vec![false; self.endmembers.len()];
        for g in &self.groups {
            for &j in g {
                in_group[j] = true;
            }
        }
        (0..self.endmembers.len()).filter(|j| !in_group[*j]).collect()
    }

    /// Report phases: solution phases by group name with total amounts, pure
    /// endmembers by name.
    pub fn phase_report(&self, sol: &crate::solver::SolvSolution) -> Vec<(String, f64)> {
        let names = solution_group_names();
        let pure = self.pure_columns();
        let mut out: Vec<(String, f64)> = Vec::new();
        for (pi, &j) in pure.iter().enumerate() {
            if sol.amounts[pi] > 1e-9 {
                out.push((self.endmembers[j].name.to_string(), sol.amounts[pi]));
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

    /// Amount-weighted anorthite fraction (0..=1) of the feldspar group,
    /// computed from the actual column compositions rather than from
    /// `sol.x`: column generation and the augmented polish append extra
    /// columns tagged with the feldspar group whose compositions `sol.x`
    /// does not track, so reading `sol.x` misreports the zoning after any
    /// augmentation. Each feldspar endmember carries exactly one of
    /// CaO/Na2O/K2O per mole of feldspar (an: 1 CaO, ab: 0.5 Na2O,
    /// san: 0.5 K2O — assets/tc_ds636_subset.tsv), so a column's anorthite
    /// fraction is CaO / (CaO + 2 (Na2O + K2O)), which equals its CaO
    /// content for a normalised feldspar column. Group 0 is feldspar in
    /// every [`groups_for`] resolution. `None` when no feldspar is present.
    pub fn plagioclase_an_frac(&self, sol: &crate::solver::SolvSolution) -> Option<f64> {
        if self.groups.is_empty() {
            return None;
        }
        let ox = |name: &str| {
            let full = OXIDES.iter().position(|o| *o == name)?;
            self.active_comp.iter().position(|&c| c == full)
        };
        let (cao, nao, ko) = (ox("CaO")?, ox("Na2O")?, ox("K2O")?);
        let (mut num, mut den) = (0.0f64, 0.0f64);
        for (ci, &g) in sol.col_group.iter().enumerate() {
            if g != 0 || sol.amounts[ci] <= 0.0 {
                continue;
            }
            let col = &sol.col_comp[ci];
            let denom = col[cao] + 2.0 * (col[nao] + col[ko]);
            if denom <= 1e-12 {
                continue;
            }
            num += sol.amounts[ci] * (col[cao] / denom);
            den += sol.amounts[ci];
        }
        if den > 1e-9 {
            Some(num / den)
        } else {
            None
        }
    }
}

/// Build the active system for a full (10-component) bulk composition.
/// See [`ActiveSystem`].
pub fn active_system(bulk_full: &[f64]) -> ActiveSystem {
    let tol = 1e-12;
    let all = endmembers();
    // A component joins the active basis when the bulk carries it, or when any
    // solution-group member carries it (so the group and its activity model
    // stay intact). Trace components that the bulk carries none of and that no
    // group member carries — TiO2 and CO2 for a typical silicate bulk — are
    // dropped, along with the pure endmembers carrying them.
    let groups_full = groups_for(&all);
    let mut active_comp: Vec<usize> = Vec::new();
    for i in 0..OXIDES.len() {
        let carried = bulk_full.get(i).copied().unwrap_or(0.0) > tol;
        let in_group = groups_full
            .iter()
            .flatten()
            .any(|&j| all[j].oxide_column()[i].abs() > tol);
        if carried || in_group {
            active_comp.push(i);
        }
    }
    let m = active_comp.len();
    let ems: Vec<Endmember> = all
        .into_iter()
        .filter(|e| {
            let col = e.oxide_column();
            (0..OXIDES.len()).all(|i| active_comp.contains(&i) || col[i].abs() <= tol)
        })
        .collect();
    let mut matrix = vec![vec![0.0f64; ems.len()]; m];
    for (j, em) in ems.iter().enumerate() {
        let col = em.oxide_column();
        for (ri, &ci) in active_comp.iter().enumerate() {
            matrix[ri][j] = col[ci];
        }
    }
    let groups = groups_for(&ems);
    let models = solution_models();
    let bulk: Vec<f64> = active_comp
        .iter()
        .map(|&ci| bulk_full.get(ci).copied().unwrap_or(0.0))
        .collect();
    ActiveSystem {
        endmembers: ems,
        matrix,
        groups,
        models,
        bulk,
        active_comp,
    }
}

/// Asymmetric (van-Laar / Redlich-Kister) solution model with site-based
/// (Temkin) ideal mixing, ported 1:1 from the burnman ig51G25 module.
///
/// The non-ideal part follows burnman's `AsymmetricRegularSolution`
/// (HP2003 asymmetric regular solution): with
/// `phi_i = alpha_i x_i / sum_k alpha_k x_k` and
/// `q_ij = delta_ij - phi_j`, the non-ideal partial Gibbs energies are
/// `mu_i = -alpha_i sum_{j<k} q_ij W_jk q_ik` with the Redlich-Kister
/// transform `W_jk = 2 (wE_jk - T wS_jk + P wV_jk) / (alpha_j + alpha_k)`.
/// The ideal part is the site model: `RT ln a_i^site` from the endmember
/// site occupancies [`nocc`] and multiplicities [`mult`], using burnman's
/// regularised logarithm ([`logish`]).
#[derive(Clone, Debug)]
pub struct SolutionModel {
    /// Redlich-Kister asymmetry parameters, one per group endmember.
    pub alphas: Vec<f64>,
    /// Raw upper-triangular interaction energies wE_ij [J/mol], jagged
    /// row-major: row i holds the pairs (i, i+1) ... (i, n-1).
    pub we: Vec<Vec<f64>>,
    /// Raw upper-triangular entropy interactions wS_ij [J/mol/K].
    pub ws: Vec<Vec<f64>>,
    /// Raw upper-triangular volume interactions wV_ij [m3/mol].
    pub wv: Vec<Vec<f64>>,
    /// Site occupancies `nocc[i][s]`: species s on the sites of endmember
    /// i (burnman `endmember_noccupancies`).
    pub nocc: Vec<Vec<f64>>,
    /// Site multiplicities (burnman `site_multiplicities`).
    pub mult: Vec<Vec<f64>>,
}

/// burnman's regularised logarithm: `ln(x)` for `x > eps`, and a second-
/// order Taylor pad about `eps` below it, so that occupancies of exactly
/// zero stay finite (burnman `logish`, eps = f64::EPSILON).
pub fn logish(v: f64) -> f64 {
    let eps = f64::EPSILON;
    if v > eps {
        v.ln()
    } else {
        let f = 1.0 - v / eps;
        eps.ln() - f - f * f / 2.0
    }
}

/// Effective pair interaction `W_jk(T, P)` including the Redlich-Kister
/// transform and the `-T wS + P wV` assembly (burnman semantics).
fn pair_w(m: &SolutionModel, lo: usize, hi: usize, t: f64, p: f64) -> f64 {
    let raw = m.we[lo][hi - lo - 1] - t * m.ws[lo][hi - lo - 1] + p * m.wv[lo][hi - lo - 1];
    2.0 * raw / (m.alphas[lo] + m.alphas[hi])
}

impl SolutionModel {
    /// Log ideal (site-based Temkin) activities `ln a_i^site`, including
    /// burnman's per-endmember normalisation constants.
    pub fn log_ideal_activities(&self, x: &[f64]) -> Vec<f64> {
        let n = self.alphas.len();
        let ns = self.nocc[0].len();
        let mut sn = vec![0.0f64; ns];
        let mut sm = vec![0.0f64; ns];
        for k in 0..n {
            for s in 0..ns {
                sn[s] += x[k] * self.nocc[k][s];
                sm[s] += x[k] * self.mult[k][s];
            }
        }
        let ls: Vec<f64> = sn.iter().map(|&v| logish(v)).collect();
        let lm: Vec<f64> = sm.iter().map(|&v| logish(v)).collect();
        (0..n)
            .map(|i| {
                let mut acc = 0.0;
                for s in 0..ns {
                    acc += self.nocc[i][s] * (ls[s] - lm[s]);
                    // normalisation constant: -sum_s nocc_is (logish nocc_is
                    // - logish mult_is), i.e. minus the pure-endmember
                    // configurational entropy in R units
                    acc -= self.nocc[i][s] * (logish(self.nocc[i][s]) - logish(self.mult[i][s]));
                }
                acc
            })
            .collect()
    }

    /// Site-based ideal partial Gibbs energies `RT ln a_i^site` [J/mol].
    pub fn site_ideal_partials(&self, x: &[f64], t: f64) -> Vec<f64> {
        let rt = RGAS * t;
        self.log_ideal_activities(x)
            .into_iter()
            .map(|v| rt * v)
            .collect()
    }

    /// Total site-based ideal Gibbs energy `sum_i x_i RT ln a_i^site` [J/mol].
    pub fn site_ideal_g(&self, x: &[f64], t: f64) -> f64 {
        let rt = RGAS * t;
        self.log_ideal_activities(x)
            .iter()
            .zip(x.iter())
            .map(|(l, xi)| rt * l * xi)
            .sum()
    }

    /// van-Laar non-ideal partial Gibbs energies (q-W-q) [J/mol]. These are
    /// simultaneously the partial molar and the ambient gradient of the
    /// total excess (verified against burnman to 1e-10 J/mol).
    pub fn excess_partials(&self, x: &[f64], t: f64, p: f64) -> Vec<f64> {
        let n = self.alphas.len();
        let s: f64 = (0..n).map(|k| self.alphas[k] * x[k]).sum();
        let phi: Vec<f64> = (0..n).map(|k| self.alphas[k] * x[k] / s).collect();
        (0..n)
            .map(|i| {
                let mut acc = 0.0;
                for j in 0..n {
                    let qij = if i == j { 1.0 - phi[j] } else { -phi[j] };
                    if qij == 0.0 {
                        continue;
                    }
                    for k in 0..n {
                        if j == k {
                            continue;
                        }
                        let qik = if i == k { 1.0 - phi[k] } else { -phi[k] };
                        if qik == 0.0 {
                            continue;
                        }
                        let lo = j.min(k);
                        let hi = j.max(k);
                        acc += qij * pair_w(self, lo, hi, t, p) * qik;
                    }
                }
                -0.5 * self.alphas[i] * acc
            })
            .collect()
    }

    /// Total van-Laar excess Gibbs energy `sum_i x_i mu_i^qWq` [J/mol].
    pub fn excess_g(&self, x: &[f64], t: f64, p: f64) -> f64 {
        let mu = self.excess_partials(x, t, p);
        mu.iter().zip(x.iter()).map(|(m, xi)| m * xi).sum()
    }

    /// Full activity `a_i = exp(ln a_i^site + mu_i^qWq / RT)` (burnman
    /// `activities`): the quantity that enters mass-action expressions.
    pub fn activities(&self, x: &[f64], t: f64, p: f64) -> Vec<f64> {
        let rt = RGAS * t;
        let lna = self.log_ideal_activities(x);
        let mu = self.excess_partials(x, t, p);
        lna.iter()
            .zip(mu.iter())
            .map(|(l, m)| (l + m / rt).exp())
            .collect()
    }
}

/// Ambient gradient of the site-based ideal Gibbs term,
/// `d/dx_i sum_j x_j RT ln a_j^site`, by central finite differences
/// (one-sided near the simplex boundary). The van-Laar part contributes its
/// exact q-W-q partials, which are the ambient gradient of the excess by
/// construction, so the two together are the exact gradient of the total
/// mixing term up to finite-difference error (~1e-9 J/mol).
///
/// Used by the `minimize_solutions` Boltzmann fixed point: the ideal
/// gradient enters the softmax exponent alongside the excess partials.
/// (See the F11 note in `minimize_solutions` for why the corrected
/// variational exponent is not the shipped one.)
pub fn site_ideal_gradient(m: &SolutionModel, x: &[f64], t: f64) -> Vec<f64> {
    let n = x.len();
    let h = 1e-7;
    let base = m.site_ideal_g(x, t);
    (0..n)
        .map(|i| {
            let mut xp = x.to_vec();
            if xp[i] > 2.0 * h {
                let mut xm = x.to_vec();
                xp[i] += h;
                xm[i] -= h;
                (m.site_ideal_g(&xp, t) - m.site_ideal_g(&xm, t)) / (2.0 * h)
            } else {
                xp[i] += h;
                (m.site_ideal_g(&xp, t) - base) / h
            }
        })
        .collect()
}

/// Asymmetric (van-Laar / Redlich-Kister) solution models ported 1:1 from
/// the burnman ig51G25 module (THERMOCALC igG25-H18corr release,
/// 2024-12-21). Raw upper-triangular interaction parameters w_ij are stored
/// exactly as distributed; the 2/(alpha_j+alpha_k) Redlich-Kister transform
/// and the -T*wS + P*wV assembly happen in `pair_w`. Entropy/volume columns
/// are burnman SI values (J/mol/K, m3/mol).
pub fn solution_models() -> Vec<SolutionModel> {
    vec![
        // feldspar (ab, an, san) — burnman fsp_H22
        SolutionModel {
            alphas: vec![0.674, 0.55, 1.0],
            we: vec![
                vec![14600.0, 24100.000000000004],
                vec![48500.0],
            ],
            ws: vec![
                vec![9.350000000000001, 9.57],
                vec![-0.0],
            ],
            wv: vec![
                vec![-4.0000000000000003e-07, 3.380000000000001e-06],
                vec![-1.3e-06],
            ],
            nocc: vec![
                vec![1.0, 0.0, 0.0, 0.25, 0.75],
                vec![0.0, 1.0, 0.0, 0.5, 0.5],
                vec![0.0, 0.0, 1.0, 0.25, 0.75],
            ],
            mult: vec![
                vec![1.0, 1.0, 1.0, 1.0, 1.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0],
            ],
        },
        // clinopyroxene (en, di, hed, jd) — burnman cpx_W24 [cen, di, cess, jd]
        SolutionModel {
            alphas: vec![1.0, 1.2, 1.9, 1.2],
            we: vec![
                vec![29800.0, 57300.0, 40000.0],
                vec![8000.0, 26000.0],
                vec![3000.0],
            ],
            ws: vec![
                vec![0.0, 0.0, 0.0],
                vec![0.0, 0.0],
                vec![0.0],
            ],
            wv: vec![
                vec![-3.0000000000000004e-07, 0.0, 0.0],
                vec![0.0, 0.0],
                vec![0.0],
            ],
            nocc: vec![
                vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.5, 0.0],
                vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.25, 0.25],
                vec![0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 0.0],
            ],
            mult: vec![
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5],
            ],
        },
        // olivine (fo, fa) — burnman ol_H18 [fo, fa]
        SolutionModel {
            alphas: vec![1.0, 1.0],
            we: vec![
                vec![9000.0],
            ],
            ws: vec![
                vec![0.0],
            ],
            wv: vec![
                vec![0.0],
            ],
            nocc: vec![
                vec![1.0, 0.0, 0.0, 0.0, 1.0],
                vec![0.0, 1.0, 0.0, 1.0, 0.0],
            ],
            mult: vec![
                vec![1.0, 1.0, 1.0, 1.0, 1.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0],
            ],
        },
        // garnet (py, alm, gr) — burnman g_W24 restricted to [py, alm, gr]
        SolutionModel {
            alphas: vec![1.0, 1.0, 2.5],
            we: vec![
                vec![4000.0, 45400.0],
                vec![17000.0],
            ],
            ws: vec![
                vec![-0.0, 10.0],
                vec![10.0],
            ],
            wv: vec![
                vec![1.0e-06, 4e-07],
                vec![1.0e-06],
            ],
            nocc: vec![
                vec![3.0, 0.0, 0.0, 2.0],
                vec![0.0, 3.0, 0.0, 2.0],
                vec![0.0, 0.0, 3.0, 2.0],
            ],
            mult: vec![
                vec![3.0, 3.0, 3.0, 2.0],
                vec![3.0, 3.0, 3.0, 2.0],
                vec![3.0, 3.0, 3.0, 2.0],
            ],
        },
        // biotite (phl, ann) — burnman bi_G25 [phl, ann]
        SolutionModel {
            alphas: vec![1.0, 1.0],
            we: vec![
                vec![12000.0],
            ],
            ws: vec![
                vec![0.0],
            ],
            wv: vec![
                vec![0.0],
            ],
            nocc: vec![
                vec![1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 1.0, 1.0, 2.0, 0.0],
                vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0, 1.0, 2.0, 0.0],
            ],
            mult: vec![
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0],
            ],
        },
        // epidote (zo, cz) — ideal polymorphic join (ep_H11 needs Fe3+)
        neutral_model(2),
        // amphibole (tr, ged) — ideal join (amp_G16 needs Na/K/Ti/Fe3+)
        neutral_model(2),
        // melt (liq_G25w restricted to the 8-oxide basis) — burnman liq_G25w
        // [q4L, slL, wo1L, fo2L, fa2L, jdL, kjL, ctL, h2o1L]
        SolutionModel {
            alphas: vec![100.0, 120.0, 140.0, 240.0, 100.0, 120.0, 100.0, 100.0, 65.0],
            we: vec![
                vec![9199.999999999998, -10300.0, -47600.0, -13100.0, -15500.0, -20100.0, -14200.0, 18700.0],
                vec![-28500.000000000004, 1200.0, 2500.0, 18800.0, 6900.0, 3699.9999999999995, 24300.0],
                vec![25900.0, 13900.0, 100.0, -500.00000000000006, 9600.0, 53200.0],
                vec![17900.0, 100.0, 3800.0, -7600.0, 21000.0],
                vec![8300.0, 9400.0, -6100.0, 20900.0],
                vec![-4700.0, 6799.999999999999, -10100.0],
                vec![-5400.0, 2000.0],
                vec![8900.0],
            ],
            ws: vec![
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            ],
            wv: vec![
                vec![-8e-07, 0.0, -4.309999999999999e-05, -5.300000000000001e-06, -1.1e-06, -5.000000000000001e-07, 3.0000000000000004e-07, -7.100000000000001e-06],
                vec![8.3e-06, 1.0000000000000002e-06, 0.0, 4e-07, 1.0000000000000002e-06, 0.0, -9.4e-06],
                vec![7.000000000000001e-07, 0.0, -3.0000000000000004e-07, 1.0000000000000002e-06, -4e-07, -1.1000000000000001e-05],
                vec![3.0000000000000004e-07, 7.000000000000001e-07, 7.000000000000001e-07, 0.0, -1.67e-05],
                vec![-4e-07, 1.0000000000000002e-06, 0.0, -1.6000000000000003e-05],
                vec![1.0000000000000002e-06, 0.0, -6.000000000000001e-07],
                vec![0.0, 6.000000000000001e-07],
                vec![-3.0000000000000004e-07],
            ],
            nocc: vec![
                vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0],
            ],
            mult: vec![
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0],
                vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0],
            ],
        },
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

/// The HP_TMTL liquid equation of state (ds6 liquid parameters) is calibrated
/// from ~800 K upward; below that its exponential thermal-reference
/// extrapolation is so stable that volatile-bearing liquids appear to melt
/// rock at ~500 C. [`liquid_min_stability_t`] expresses this EoS validity
/// floor per endmember (the T4 principled low-temperature guard); all current
/// liquids share the calibration floor. Documented in docs/CALIBRATION.md.
pub const LIQUID_MIN_T_K: f64 = 800.0;

/// Minimum stability temperature (K) of a liquid endmember: the HP_TMTL EoS
/// calibration floor, below which the liquid is suppressed out of the column
/// set (its Gibbs is replaced by a large positive value) and the solidus is
/// set by the solid-solid transitions instead. Exposed per endmember so
/// individual liquids can be given a fitted minimum-stability temperature as
/// they are validated; every liquid currently shares the EoS floor.
pub fn liquid_min_stability_t(_em: &Endmember) -> f64 {
    LIQUID_MIN_T_K
}

pub fn gibbs_at(t_kelvin: f64, p_pascal: f64) -> Vec<f64> {
    dataset()
        .endmembers
        .iter()
        .map(|em| {
            let liquid = em.code.ends_with('L') && em.code != "w";
            if liquid && t_kelvin < liquid_min_stability_t(em) {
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
    let sys = active_system(bulk);
    let c = sys.gibbs_at(t_kelvin, p_pascal);
    let sol = crate::solver::minimize_solutions(
        &sys.matrix,
        &sys.bulk,
        &c,
        &sys.groups,
        &sys.models,
        t_kelvin,
        p_pascal,
        None,
    )?;
    let phases = sys.phase_report(&sol);
    Ok((sol, phases))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oxide_vectors_are_positive_and_balanced() {
        // pure oxide / carbonate / molecular phases (not silicates) are exempt
        // from the silicate check
        const NON_SILICATES: [&str; 7] = [
            "water",
            "rutile",
            "ilmenite",
            "calcite",
            "dolomite",
            "siderite",
            "carbon dioxide",
        ];
        for em in endmembers() {
            let col = em.oxide_column();
            for v in col {
                assert!(v >= 0.0, "{} negative oxide amount", em.name);
            }
            assert!(col.iter().sum::<f64>() > 0.0, "{} has no oxide content", em.name);
            if !NON_SILICATES.contains(&em.name) && !em.name.contains("H2O") {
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
    fn composite_melt_gibbs_is_mechanical_solution() {
        // q4L = 4 qL + [1570, 0, -3.1e-7]: the composite branch must equal
        // the explicit MechanicalSolution combination of the qL base.
        let ems = endmembers();
        let q4 = ems.iter().find(|e| e.name == "melt-quartz").unwrap();
        // qL liquid EoS inline (HP_TMTL with a0 = 0, cp1..3 = 0)
        let ql_g = |t: f64, p: f64| -> f64 {
            let h = -921102.0 + 82.5 * (t - 298.15);
            let s = 16.4 + 82.5 * (t / 298.15).ln();
            let g_thermal = h - t * s;
            let vref = 2.73e-5;
            let kref = 2.2e10 - 3.5e6 * (t - 298.15);
            let (a, b, c) = tait_constants(9.46, kref, -4.3e-10);
            let dp = p - 1e5;
            let base = (1.0 + b * dp).max(1e-9);
            let int_vdp =
                dp * vref * (1.0 - a + a * (1.0 - base.powf(1.0 - c)) / (b * (c - 1.0) * dp));
            g_thermal + int_vdp
        };
        for &(t, p) in &[(1273.15f64, 5e8f64), (973.15, 1e9), (1473.15, 2e8)] {
            let expected = 4.0 * ql_g(t, p) + 1570.0 - 3.1e-7 * (p - 1e5);
            let g4 = q4.gibbs_j_mol(t, p);
            assert!(
                (g4 - expected).abs() < 1e-6,
                "q4L G({t},{p}) = {g4}, MechanicalSolution expectation {expected}"
            );
        }
        // and the composite must fall smoothly with T (no step artefacts)
        let g4a = q4.gibbs_j_mol(1273.15, 5e8);
        let g4b = q4.gibbs_j_mol(1274.15, 5e8);
        let dgd_t = g4b - g4a;
        assert!(dgd_t < 0.0 && dgd_t > -2000.0, "q4L dG/dT = {dgd_t}");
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

    #[test]
    fn plagioclase_an_frac_tracks_augmented_columns() {
        // Regression test for the stale sol.x read: after the augmented
        // polish appends a pure-endmember column tagged with the feldspar
        // group, the anorthite content must reflect the actual column
        // compositions, not the single per-group fraction state.
        let bulk = bulk_from_wt_pct(&[
            ("SiO2".to_string(), 55.0),
            ("Al2O3".to_string(), 20.0),
            ("CaO".to_string(), 10.0),
            ("Na2O".to_string(), 4.0),
            ("MgO".to_string(), 5.0),
            ("FeO".to_string(), 4.0),
            ("K2O".to_string(), 1.0),
            ("H2O".to_string(), 1.0),
        ])
        .unwrap();
        let sys = active_system(&bulk);
        let idx = |name: &str| sys.endmembers.iter().position(|e| e.name == name).unwrap();
        let (i_ab, i_an, i_san) = (idx("albite"), idx("anorthite"), idx("sanidine"));
        // pin the oxide-column convention the fraction formula relies on
        assert_eq!(sys.matrix[sys.active_comp.iter().position(|&c| c == 2).unwrap()][i_an], 1.0);
        assert_eq!(sys.matrix[sys.active_comp.iter().position(|&c| c == 5).unwrap()][i_ab], 0.5);
        assert_eq!(sys.matrix[sys.active_comp.iter().position(|&c| c == 6).unwrap()][i_san], 0.5);
        let m = sys.active_comp.len();
        // a mixed fsp pseudo-column (60 ab / 30 an / 10 san) and an
        // appended pure-anorthite column (0.5 mol), both tagged group 0
        let mixed: Vec<f64> = (0..m)
            .map(|r| 0.6 * sys.matrix[r][i_ab] + 0.3 * sys.matrix[r][i_an] + 0.1 * sys.matrix[r][i_san])
            .collect();
        let pure_an: Vec<f64> = (0..m).map(|r| sys.matrix[r][i_an]).collect();
        let sol = crate::solver::SolvSolution {
            amounts: vec![1.0, 0.5],
            col_g: vec![0.0, 0.0],
            mu: vec![0.0; m],
            col_comp: vec![mixed, pure_an.clone()],
            x: vec![vec![0.6, 0.3, 0.1]],
            iterations: 0,
            col_endmember: vec![usize::MAX, i_an],
            col_group: vec![0, 0],
        };
        // (1.0 * 0.3 + 0.5 * 1.0) / 1.5 — the stale sol.x read would have
        // reported 0.3
        let frac = sys.plagioclase_an_frac(&sol).expect("feldspar present");
        assert!((frac - 0.8 / 1.5).abs() < 1e-12, "an_frac = {frac}");
        // no feldspar columns -> None
        let none = crate::solver::SolvSolution {
            amounts: vec![1.0],
            col_g: vec![0.0],
            mu: vec![0.0; m],
            col_comp: vec![pure_an],
            x: vec![],
            iterations: 0,
            col_endmember: vec![i_an],
            col_group: vec![-1],
        };
        assert!(sys.plagioclase_an_frac(&none).is_none());
    }
}