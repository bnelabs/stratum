//! Minimal deterministic SVG writer.

pub struct Svg {
    pub width: f64,
    pub height: f64,
    body: String,
}

impl Svg {
    pub fn new(width: f64, height: f64) -> Self {
        Self {
            width,
            height,
            body: String::new(),
        }
    }

    pub fn push(&mut self, fragment: impl Into<String>) {
        self.body.push_str(&fragment.into());
        self.body.push('\n');
    }

    pub fn text(
        &mut self,
        x: f64,
        y: f64,
        content: &str,
        size: f64,
        color: &str,
        anchor: &str,
    ) {
        self.push(format!(
            "<text x=\"{}\" y=\"{}\" font-family=\"DejaVu Sans, sans-serif\" font-size=\"{}\" fill=\"{}\" text-anchor=\"{}\">{}</text>",
            crate::fmt(x),
            crate::fmt(y),
            crate::fmt(size),
            color,
            anchor,
            escape(content)
        ));
    }

    pub fn line(&mut self, x1: f64, y1: f64, x2: f64, y2: f64, color: &str, width: f64) {
        self.push(format!(
            "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"{}\"/>",
            crate::fmt(x1),
            crate::fmt(y1),
            crate::fmt(x2),
            crate::fmt(y2),
            color,
            crate::fmt(width)
        ));
    }

    pub fn polyline(&mut self, points: &[(f64, f64)], color: &str, width: f64) {
        let coords: Vec<String> = points
            .iter()
            .map(|(x, y)| format!("{},{}", crate::fmt(*x), crate::fmt(*y)))
            .collect();
        self.push(format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{}\" stroke-linejoin=\"round\"/>",
            coords.join(" "),
            color,
            crate::fmt(width)
        ));
    }

    pub fn circle(&mut self, x: f64, y: f64, r: f64, fill: &str, opacity: f64) {
        self.push(format!(
            "<circle cx=\"{}\" cy=\"{}\" r=\"{}\" fill=\"{}\" fill-opacity=\"{}\"/>",
            crate::fmt(x),
            crate::fmt(y),
            crate::fmt(r),
            fill,
            crate::fmt(opacity)
        ));
    }

    pub fn rect(&mut self, x: f64, y: f64, w: f64, h: f64, fill: &str, stroke: &str) {
        self.push(format!(
            "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"{}\" stroke=\"{}\"/>",
            crate::fmt(x),
            crate::fmt(y),
            crate::fmt(w),
            crate::fmt(h),
            fill,
            stroke
        ));
    }

    pub fn to_string(self) -> String {
        format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{}\" viewBox=\"0 0 {} {}\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n{}\n</svg>\n",
            crate::fmt(self.width),
            crate::fmt(self.height),
            crate::fmt(self.width),
            crate::fmt(self.height),
            self.body
        )
    }
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}