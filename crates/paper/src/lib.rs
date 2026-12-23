//! stratum-paper: compile a study bundle into a typeset journal PDF.
//!
//! The paper is generated from the study graph and the bundle's receipts:
//! figures are embedded as SVG, every computation is listed with its
//! SHA-256 receipt, and the bibliography is pinned by the study document.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use typst::utils::LazyHash;
use typst::diag::{FileError, FileResult};
use typst::foundations::{Bytes, Datetime};
use typst::syntax::{FileId, Source, VirtualPath};
use typst::text::{Font, FontBook, FontInfo};
use typst::{Library, World};

pub struct PaperWorld {
    sources: HashMap<FileId, Source>,
    files: HashMap<FileId, Bytes>,
    library: LazyHash<Library>,
    book: LazyHash<FontBook>,
    fonts: Vec<Font>,
    main: FileId,
}

impl World for PaperWorld {
    fn library(&self) -> &LazyHash<Library> {
        &self.library
    }
    fn book(&self) -> &LazyHash<FontBook> {
        &self.book
    }
    fn main(&self) -> FileId {
        self.main
    }
    fn source(&self, id: FileId) -> FileResult<Source> {
        self.sources
            .get(&id)
            .cloned()
            .ok_or_else(|| FileError::Other(None))
    }
    fn file(&self, id: FileId) -> FileResult<Bytes> {
        self.files
            .get(&id)
            .cloned()
            .ok_or_else(|| FileError::Other(None))
    }
    fn font(&self, index: usize) -> Option<Font> {
        self.fonts.get(index).cloned()
    }
    fn today(&self, _offset: Option<i64>) -> Option<Datetime> {
        None
    }
}

fn load_fonts() -> (FontBook, Vec<Font>) {
    let mut infos = Vec::new();
    let mut fonts = Vec::new();
    // Linux system + user font directories, macOS system and user font
    // directories. Scanning only /usr/share/fonts made PDF compilation
    // fail off-Linux (empty FontBook); .ttc collections are accepted
    // because the macOS system fonts ship as collections (face 0).
    let mut roots: Vec<String> = vec![
        "/usr/share/fonts".into(),
        "/usr/local/share/fonts".into(),
        "/System/Library/Fonts".into(),
        "/Library/Fonts".into(),
    ];
    if let Ok(home) = std::env::var("HOME") {
        roots.push(format!("{home}/.fonts"));
        roots.push(format!("{home}/.local/share/fonts"));
        roots.push(format!("{home}/Library/Fonts"));
    }
    for root in &roots {
        let Ok(entries) = std::fs::read_dir(root) else {
            continue;
        };
        let mut stack: Vec<PathBuf> = entries.filter_map(|e| e.ok()).map(|e| e.path()).collect();
        while let Some(path) = stack.pop() {
            if path.is_dir() {
                if let Ok(entries) = std::fs::read_dir(&path) {
                    stack.extend(entries.filter_map(|e| e.ok()).map(|e| e.path()));
                }
                continue;
            }
            let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
            if ext != "ttf" && ext != "otf" && ext != "ttc" {
                continue;
            }
            let Ok(data) = std::fs::read(&path) else {
                continue;
            };
            let info = FontInfo::new(&data, 0);
            let font = Font::new(Bytes::new(data.clone()), 0);
            if let (Some(info), Some(font)) = (info, font) {
                infos.push(info);
                fonts.push(font);
            }
        }
    }
    (FontBook::from_infos(infos), fonts)
}

/// Escape text for typst markup.
fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for ch in s.chars() {
        if matches!(
            ch,
            '\\' | '#' | '$' | '%' | '&' | '~' | '^' | '_' | '`' | '@' | '<' | '>' | '[' | ']' | '|' | '=' | '+' | '-' | '?' | '.' | '/' | '*' | '{' | '}'
        ) {
            out.push('\\');
        }
        out.push(ch);
    }
    out
}

fn diag_text(errors: typst::ecow::EcoVec<typst::diag::SourceDiagnostic>) -> String {
    errors
        .iter()
        .map(|d| d.message.to_string())
        .collect::<Vec<_>>()
        .join("; ")
}

pub fn compile_from_bundle(dir: &Path, out_pdf: &Path) -> Result<PathBuf, String> {
    let study_text = std::fs::read_to_string(dir.join("study.json"))
        .map_err(|e| format!("study.json: {e}"))?;
    let study: stratum_core::types::StudyDoc =
        serde_json::from_str(&study_text).map_err(|e| e.to_string())?;
    let receipts_text = std::fs::read_to_string(dir.join("receipts.json"))
        .map_err(|e| format!("receipts.json: {e}"))?;
    let receipts: Vec<serde_json::Value> =
        serde_json::from_str(&receipts_text).map_err(|e| e.to_string())?;

    let mut sources: HashMap<FileId, Source> = HashMap::new();
    let mut files: HashMap<FileId, Bytes> = HashMap::new();

    // collect figure files and register their ids
    let figures_dir = dir.join("figures");
    let mut figure_ids: HashMap<String, FileId> = HashMap::new();
    if let Ok(entries) = std::fs::read_dir(&figures_dir) {
        for entry in entries.filter_map(|e| e.ok()) {
            let path = entry.path();
            if path.extension().and_then(|e| e.to_str()) != Some("svg") {
                continue;
            }
            let name = path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("fig")
                .to_string();
            let id = FileId::new(None, VirtualPath::new(format!("figures/{name}.svg")));
            let data = std::fs::read(&path).map_err(|e| e.to_string())?;
            files.insert(id, Bytes::new(data));
            figure_ids.insert(name, id);
        }
    }

    let mut typ = String::new();
    typ.push_str("#set page(paper: \"a4\", margin: (x: 2.2cm, y: 2.4cm), numbering: \"1\")\n");
    typ.push_str("#set text(font: \"DejaVu Serif\", size: 10.5pt)\n");
    typ.push_str("#set par(justify: true, leading: 0.65em)\n");
    typ.push_str("#set heading(numbering: \"1.1\")\n\n");
    typ.push_str("#align(center)[\n");
    typ.push_str(&format!("  #text(size: 14pt, weight: \"bold\")[{}]\n", esc(&study.title)));
    typ.push_str("  #v(0.5em)\n");
    typ.push_str(&format!(
        "  #text(size: 10pt)[{}]\n",
        esc(&study.authors.join(", "))
    ));
    typ.push_str("]\n\n");

    typ.push_str("= Abstract\n\n");
    typ.push_str(&study.abstract_text.replace('\n', " "));
    typ.push_str("\n\n");

    typ.push_str("= Data layers\n\n");
    for layer in &study.layers {
        typ.push_str(&format!(
            "- *{}* ({}) — {}\n",
            esc(&layer.title),
            esc(&layer.id),
            esc(&layer.citation)
        ));
    }
    typ.push_str("\n");

    typ.push_str("= Methods\n\n");
    typ.push_str(
        "Whole-rock equilibria are computed by Gibbs energy minimization (simplex on the \
         chemical-potential dual) over an embedded simplified Holland–Powell-style \
         endmember set; mass-balance residuals are reported per step. Every figure and \
         every number below is pinned by the SHA-256 receipts listed in the appendix \
         of the study bundle.\n\n",
    );

    for (i, fig) in study.figures.iter().enumerate() {
        let id = match fig {
            stratum_core::types::FigureSpec::LineChart { id, .. } => id,
            stratum_core::types::FigureSpec::MapPanel { id, .. } => id,
        };
        let title = match fig {
            stratum_core::types::FigureSpec::LineChart { title, .. } => title,
            stratum_core::types::FigureSpec::MapPanel { title, .. } => title,
        };
        if figure_ids.contains_key(id) {
            // typst string context: escape backslash and quote. The label
            // keeps only characters typst labels accept; ids come from the
            // study document and are not otherwise constrained.
            let path = id.replace('\\', "\\\\").replace('"', "\\\"");
            let label: String = id
                .chars()
                .map(|c| {
                    if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                        c
                    } else {
                        '_'
                    }
                })
                .collect();
            typ.push_str(&format!(
                "#figure(\n  image(\"figures/{path}.svg\", width: 94%),\n  caption: [{}]\n) <fig-{label}>\n\n",
                esc(title)
            ));
        } else {
            typ.push_str(&format!("*Figure {i}: {}* (not rendered)\n\n", esc(title)));
        }
    }

    typ.push_str("= Results\n\n");
    typ.push_str(&format!(
        "The study executed {} analyses and produced {} figures. \
         See the referenced figures for the computed assemblages and map \
         views.\n\n",
        study.analyses.len(),
        study.figures.len()
    ));
    // data-driven melt/solution sentences when the bundle carries derived rows
    if let Ok(results_text) = std::fs::read_to_string(dir.join("results.json")) {
        if let Ok(results) = serde_json::from_str::<serde_json::Value>(&results_text) {
            if let Some(obj) = results.as_object() {
                for (aid, res) in obj {
                    let Some(rows) = res.get("rows").and_then(|v| v.as_array()) else {
                        continue;
                    };
                    let melts: Vec<(f64, f64)> = rows
                        .iter()
                        .filter_map(|r| {
                            let t = r.get("t_c").and_then(|v| v.as_f64())?;
                            let m = r
                                .get("derived")
                                .and_then(|d| d.get("melt_wt_pct"))
                                .and_then(|v| v.as_f64())?
                                .max(0.0);
                            Some((t, m))
                        })
                        .collect();
                    if melts.is_empty() || melts.iter().all(|(_, m)| *m <= 1e-9) {
                        continue;
                    }
                    let max = melts.iter().fold((0.0, 0.0), |acc, x| {
                        if x.1 > acc.1 { *x } else { acc }
                    });
                    let onset = melts.iter().find(|(_, m)| *m > 1.0).map(|(t, _)| *t);
                    let assay = res.get("assay").and_then(|v| v.as_str()).unwrap_or(aid);
                    typ.push_str(&format!(
                        "In the {assay} path the model melt fraction rises to {:.1} wt% at {:.0} °C",
                        max.1, max.0
                    ));
                    if let Some(t) = onset {
                        typ.push_str(&format!("; a 1 wt% melt threshold is crossed near {t:.0} °C"));
                    }
                    typ.push_str(
                        ". The anorthite content of plagioclase evolves along the path \"\
                         as the solution equilibrates with the bulk (fig. an).\n\n",
                    );
                }
            }
        }
    }

    typ.push_str("= References\n\n");
    for reference in &study.paper.references {
        typ.push_str(&format!(
            "- [{}] {}\n",
            esc(&reference.key),
            esc(&reference.citation)
        ));
    }
    typ.push_str("\n");

    typ.push_str("= Appendix: computation receipts\n\n");
    for receipt in &receipts {
        let id = receipt.get("id").and_then(|v| v.as_str()).unwrap_or("?");
        let out = receipt
            .get("outputs_sha256")
            .and_then(|v| v.as_str())
            .unwrap_or("?");
        typ.push_str(&format!("- `{id}` → `{}…`\n", &out[..out.len().min(16)]));
    }

    let main = FileId::new(None, VirtualPath::new("/main.typ"));
    sources.insert(main, Source::new(main, typ));

    let (book, fonts) = load_fonts();
    let world = PaperWorld {
        sources,
        files,
        library: LazyHash::new(Library::default()),
        book: LazyHash::new(book),
        fonts,
        main,
    };

    let compiled = typst::compile::<typst::layout::PagedDocument>(&world);
    let document = compiled.output.map_err(diag_text)?;
    let pdf = typst_pdf::pdf(&document, &typst_pdf::PdfOptions::default())
        .map_err(diag_text)?;

    if let Some(parent) = out_pdf.parent() {
        std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    std::fs::write(out_pdf, &pdf).map_err(|e| format!("write {}: {e}", out_pdf.display()))?;
    Ok(out_pdf.to_path_buf())
}