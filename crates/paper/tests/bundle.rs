//! Regression tests for the paper compiler (`stratum-paper`).
//!
//! The compiler turns a study bundle into the citable PDF; the tests build
//! synthetic bundles in a temp dir and assert the compilation survives
//! markup-hostile titles, hostile figure ids and missing figures — the
//! three ways a study document can break typst markup.

use std::path::{Path, PathBuf};

use stratum_core::types::{
    Analysis, FigureSpec, LayerSpec, PaperSpec, PtPath, RefEntry, StudyDoc, WholeRockAssay,
};
use stratum_paper::compile_from_bundle;

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "stratum-paper-test-{}-{}",
        tag,
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("figures")).unwrap();
    dir
}

fn study(title: &str, fig_id: &str) -> StudyDoc {
    StudyDoc {
        format: "stratum-study/1".into(),
        title: title.into(),
        abstract_text: "A synthetic study used to exercise the paper compiler.".into(),
        authors: vec!["QA".into()],
        layers: vec![],
        analyses: vec![Analysis::WholeRockPt {
            id: "a1".into(),
            label: "synthetic path".into(),
            assay: WholeRockAssay {
                name: "synthetic".into(),
                oxides_wt_pct: vec![
                    ("SiO2".to_string(), 60.0),
                    ("Al2O3".to_string(), 17.0),
                    ("CaO".to_string(), 6.0),
                    ("MgO".to_string(), 4.0),
                    ("FeO".to_string(), 5.0),
                    ("Na2O".to_string(), 3.5),
                    ("K2O".to_string(), 1.5),
                    ("H2O".to_string(), 1.5),
                ],
                citation: "synthetic".into(),
            },
            path: PtPath {
                p_min_kbar: 3.0,
                p_max_kbar: 3.0,
                t_min_c: 850.0,
                t_max_c: 850.0,
                steps: 1,
            },
        }],
        figures: vec![FigureSpec::LineChart {
            id: fig_id.into(),
            title: "synthetic chart".into(),
            x_label: "T".into(),
            y_label: "mol".into(),
            from: "a1".into(),
            series: vec!["derived:melt_wt_pct".into()],
        }],
        paper: PaperSpec {
            template: "journal-a4".into(),
            references: vec![RefEntry {
                key: "test".into(),
                citation: "synthetic reference".into(),
                doi: None,
            }],
            out_name: "paper.pdf".into(),
        },
    }
}

fn write_bundle(dir: &Path, doc: &StudyDoc, write_figure: bool) {
    std::fs::write(
        dir.join("study.json"),
        serde_json::to_string_pretty(doc).unwrap(),
    )
    .unwrap();
    std::fs::write(dir.join("receipts.json"), "[]").unwrap();
    std::fs::write(dir.join("results.json"), "{}").unwrap();
    if write_figure {
        for fig in &doc.figures {
            let id = fig.id();
            std::fs::write(
                dir.join("figures").join(format!("{id}.svg")),
                "<?xml version=\"1.0\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"10\" height=\"10\"></svg>\n",
            )
            .unwrap();
        }
    }
}

fn assert_pdf(out: &Path) {
    let bytes = std::fs::read(out).expect("pdf written");
    assert!(bytes.starts_with(b"%PDF"), "not a PDF: {:?}", &bytes[..8]);
    assert!(bytes.len() > 500, "implausibly small PDF");
}

#[test]
fn compiles_a_bundle_with_markup_hostile_titles() {
    let dir = temp_dir("hostile");
    // `*` opens bold, `{` opens a code span, `#` a function call and `$`
    // math in typst markup. The balanced pairs are merely mis-rendered
    // when unescaped; the UNBALANCED `*` and `{` at the end fail the typst
    // parse outright unless escaped — that is what the R1 esc() extension
    // (adding `*{}`) guards, and what this title discriminates.
    let doc = study(
        "Study *of* {melt} #1 $x$ [refs] Ore-forming *study {melt",
        "fig-hostile",
    );
    write_bundle(&dir, &doc, true);
    let out = dir.join("paper.pdf");
    compile_from_bundle(&dir, &out).expect("markup-hostile title must compile");
    assert_pdf(&out);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn compiles_with_a_hostile_figure_id() {
    let dir = temp_dir("id");
    // the id reaches both a typst string (image path) and a label
    let doc = study("ids", "fig \"odd\" 1");
    write_bundle(&dir, &doc, true);
    let out = dir.join("paper.pdf");
    compile_from_bundle(&dir, &out).expect("quoted figure id must compile");
    assert_pdf(&out);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_figure_renders_as_not_rendered() {
    let dir = temp_dir("missing");
    let doc = study("missing fig", "fig-gone");
    write_bundle(&dir, &doc, false);
    let out = dir.join("paper.pdf");
    compile_from_bundle(&dir, &out).expect("missing figure must not fail the compile");
    assert_pdf(&out);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_study_json_is_an_error() {
    let dir = temp_dir("nostudy");
    let out = dir.join("paper.pdf");
    let err = compile_from_bundle(&dir, &out).unwrap_err();
    assert!(err.contains("study.json"), "error must name the file: {err}");
    let _ = std::fs::remove_dir_all(&dir);
}
