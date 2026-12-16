//! stratum-gui: the native desktop viewer.
//!
//! Reads a packed bundle (stratum pack / stratum serve bundle.json) and
//! shows the same layers the paper and the wasm viewer use: raster
//! backdrops, point layers and polyline layers in an equirectangular map
//! panel, plus an orthographic globe rendered by stratum-view.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use egui::{Color32, ColorImage, Pos2, Rect, Vec2};
use serde_json::Value;

#[derive(Clone)]
#[allow(dead_code)]
struct GuiLayer {
    id: String,
    title: String,
    citation: String,
    source: String,
    endpoint: String,
    license: String,
    sha256: String,
    color: Color32,
    points: Vec<(f64, f64)>,
    polylines: Vec<Vec<(f64, f64)>>,
    raster_png: Option<Vec<u8>>,
    raster: Option<ColorImage>,
    bbox: Option<(f64, f64, f64, f64)>,
}

struct App {
    layers: Vec<GuiLayer>,
    visible: Vec<bool>,
    title: String,
    selected: Option<usize>,
    show_globe: bool,
    globe: Option<ColorImage>,
    /// Screenshot mode (`--screenshot`): sender for the captured frame and
    /// the rendered-frame counter that schedules the capture and the close.
    shot_tx: Option<std::sync::mpsc::Sender<ColorImage>>,
    frame: u32,
}

fn color_image_from_rgb(w: usize, h: usize, rgb: &[u8]) -> ColorImage {
    let mut pixels = Vec::with_capacity(w * h);
    for i in 0..w * h {
        pixels.push(Color32::from_rgb(rgb[i * 3], rgb[i * 3 + 1], rgb[i * 3 + 2]));
    }
    ColorImage { size: [w, h], pixels }
}

fn load_bundle(json: &str) -> Result<(String, Vec<GuiLayer>), String> {
    let bundle: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
    let title = bundle
        .pointer("/study/title")
        .and_then(|v| v.as_str())
        .unwrap_or("untitled study")
        .to_string();
    let mut layers = Vec::new();
    for l in bundle
        .get("layers")
        .and_then(|v| v.as_array())
        .map(|a| a.as_slice())
        .unwrap_or(&[])
    {
        let color_arr = l.get("color").and_then(|v| v.as_array());
        let color = Color32::from_rgb(
            color_arr.and_then(|c| c.first()).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
            color_arr.and_then(|c| c.get(1)).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
            color_arr.and_then(|c| c.get(2)).and_then(|v| v.as_u64()).unwrap_or(200) as u8,
        );
        let raster_png = l
            .get("raster_b64")
            .and_then(|v| v.as_str())
            .and_then(|b| stratum_view::b64_decode(b).ok());
        let raster = raster_png
            .as_deref()
            .and_then(|bytes| stratum_view::decode_png(bytes).ok())
            .map(|r| color_image_from_rgb(r.width, r.height, &r.rgb));
        let bbox = l
            .get("raster_bbox")
            .and_then(|v| v.as_array())
            .and_then(|a| {
                if a.len() == 4 {
                    Some((
                        a[0].as_f64()?,
                        a[1].as_f64()?,
                        a[2].as_f64()?,
                        a[3].as_f64()?,
                    ))
                } else {
                    None
                }
            });
        layers.push(GuiLayer {
            id: l.get("id").and_then(|v| v.as_str()).unwrap_or("?").to_string(),
            title: l
                .get("title")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            citation: l
                .get("citation")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            source: l
                .get("source")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            endpoint: l
                .get("endpoint")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            license: l
                .get("license")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            sha256: l
                .get("sha256")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            color,
            points: l
                .get("points")
                .and_then(|v| v.as_array())
                .map(|a| {
                    a.iter()
                        .filter_map(|p| Some((p.get(0)?.as_f64()?, p.get(1)?.as_f64()?)))
                        .collect()
                })
                .unwrap_or_default(),
            polylines: l
                .get("polylines")
                .and_then(|v| v.as_array())
                .map(|a| {
                    a.iter()
                        .filter_map(|t| {
                            t.as_array().map(|coords| {
                                coords
                                    .iter()
                                    .filter_map(|c| {
                                        Some((c.get(0)?.as_f64()?, c.get(1)?.as_f64()?))
                                    })
                                    .collect::<Vec<_>>()
                            })
                        })
                        .collect()
                })
                .unwrap_or_default(),
            raster_png,
            raster,
            bbox,
        });
    }
    Ok((title, layers))
}

impl App {
    fn ensure_globe(&mut self) {
        let visible: Vec<stratum_view::GeoLayer> = self
            .layers
            .iter()
            .enumerate()
            .filter(|(i, _)| self.visible[*i])
            .map(|(_, l)| stratum_view::GeoLayer {
                id: l.id.clone(),
                color: [l.color[0], l.color[1], l.color[2]],
                points: l.points.clone(),
                polylines: l.polylines.clone(),
            })
            .collect();
        let (lon, lat) = self
            .layers
            .iter()
            .enumerate()
            .filter(|(i, _)| self.visible[*i])
            .find_map(|(_, l)| l.points.first().map(|p| (p.1, p.0)))
            .unwrap_or((15.0, 38.0));
        let params = stratum_view::GlobeParams {
            lon,
            lat,
            size: 720,
            raster: None,
        };
        if let Ok(png) = stratum_view::render_globe(&visible, &params) {
            if let Ok(r) = stratum_view::decode_png(&png) {
                self.globe = Some(color_image_from_rgb(r.width, r.height, &r.rgb));
            }
        }
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        // Screenshot mode: request a capture of the next frame (the globe/map
        // and its texture are up by then), pick the reply out of the input
        // events, hand it to the caller and close so the process exits.
        if self.shot_tx.is_some() {
            self.frame += 1;
            if self.frame == 2 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::new(
                    0u32,
                )));
            }
            let mut done = false;
            for ev in ctx.input(|i| i.events.clone()) {
                if let egui::Event::Screenshot { image, .. } = ev {
                    if let Some(tx) = self.shot_tx.take() {
                        let _ = tx.send((*image).clone());
                    }
                    done = true;
                    break;
                }
            }
            if done || self.frame >= 30 {
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
        egui::SidePanel::left("layers").resizable(true).show(&ctx, |ui| {
            ui.heading("stratum");
            ui.separator();
            for (i, layer) in self.layers.iter().enumerate() {
                let label = if layer.title.is_empty() {
                    layer.id.clone()
                } else {
                    layer.title.clone()
                };
                ui.horizontal(|ui| {
                    ui.checkbox(&mut self.visible[i], "");
                    if ui
                        .selectable_label(self.selected == Some(i), &label)
                        .clicked()
                    {
                        self.selected = Some(i);
                    }
                });
            }
            ui.separator();
            if let Some(i) = self.selected {
                let l = &self.layers[i];
                ui.heading("layer metadata");
                ui.separator();
                ui.label(format!("id: {}", l.id));
                ui.label(format!("source: {}", l.source));
                ui.label(format!("endpoint: {}", l.endpoint));
                ui.label(format!("license: {}", l.license));
                if !l.sha256.is_empty() {
                    ui.label(format!("sha256: {}", l.sha256));
                }
                if let Some((w, s, e, n)) = l.bbox {
                    ui.label(format!("bbox: {w:.2}, {s:.2}, {e:.2}, {n:.2}"));
                }
                if !l.citation.is_empty() {
                    ui.separator();
                    ui.label(egui::RichText::new(&l.citation).small());
                }
                ui.separator();
            }
            if ui.button("render globe").clicked() {
                self.show_globe = true;
                self.ensure_globe();
            }
            if self.show_globe {
                if ui.button("back to map").clicked() {
                    self.show_globe = false;
                }
            }
        });

        egui::CentralPanel::default().show(&ctx, |ui| {
            ui.label(&self.title);
            ui.separator();
            if self.show_globe {
                if self.globe.is_none() {
                    self.ensure_globe();
                }
                if let Some(img) = self.globe.clone() {
                    let avail = ui.available_size();
                    let side = avail.x.min(avail.y).max(64.0);
                    let (rect, _) =
                        ui.allocate_exact_size(Vec2::new(avail.x, side), egui::Sense::hover());
                    let square =
                        Rect::from_center_size(rect.center(), Vec2::splat(side.min(avail.y)));
                    let tex = ctx.load_texture(
                        "stratum-globe",
                        img,
                        egui::TextureOptions::LINEAR,
                    );
                    ui.painter().image(
                        tex.id(),
                        square,
                        Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)),
                        Color32::WHITE,
                    );
                }
                return;
            }
            // map: pick the first visible raster layer as backdrop
            let backdrop = self
                .layers
                .iter()
                .enumerate()
                .filter(|(i, _)| self.visible[*i])
                .find(|(_, l)| l.raster.is_some());
            let (rect, _) = ui.allocate_exact_size(
                Vec2::new(
                    ui.available_width(),
                    (ui.available_height() - 40.0).max(100.0),
                ),
                egui::Sense::hover(),
            );
            let painter = ui.painter_at(rect);
            painter.rect_filled(rect, 0.0, Color32::from_rgb(13, 17, 22));
            let map_rect = match backdrop {
                Some((_, l)) if l.bbox.is_some() => {
                    // raster keeps its bbox in equirectangular space; place it
                    // centered, scaled to fit, so overlays stay consistent
                    let (west, south, east, north) = l.bbox.unwrap();
                    let w_deg = east - west;
                    let h_deg = north - south;
                    let ar = (w_deg / h_deg.max(1e-9)) as f32;
                    let mut rw = rect.width();
                    let mut rh = rw / ar;
                    if rh > rect.height() {
                        rh = rect.height();
                        rw = rh * ar;
                    }
                    Rect::from_center_size(rect.center(), Vec2::new(rw, rh))
                }
                _ => rect,
            };
            if let Some((_, l)) = backdrop {
                if let (Some(img), Some(bbox)) = (l.raster.clone(), l.bbox) {
                    let (west, south, east, north) = bbox;
                    let to_screen = |lon: f64, lat: f64| -> Pos2 {
                        let u = (lon - west) / (east - west);
                        let v = (north - lat) / (north - south);
                        Pos2::new(
                            (map_rect.left() as f64 + u * map_rect.width() as f64) as f32,
                            (map_rect.top() as f64 + v * map_rect.height() as f64) as f32,
                        )
                    };
                    // blit the raster by scaling a mesh of texture coordinates
                    let tex = ctx.load_texture(
                        "stratum-backdrop",
                        img,
                        egui::TextureOptions::LINEAR,
                    );
                    painter.image(
                        tex.id(),
                        map_rect,
                        Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)),
                        Color32::WHITE,
                    );
                    let _ = to_screen(0.0, 0.0);
                }
            }
            // overlays use the same mapping (world-wide when no raster)
            let (west, south, east, north) = backdrop
                .and_then(|(_, l)| l.bbox)
                .unwrap_or((-180.0, -90.0, 180.0, 90.0));
            let proj = |lon: f64, lat: f64| -> Pos2 {
                let u = (lon - west) / (east - west);
                let v = (north - lat) / (north - south);
                if backdrop.is_some() {
                    Pos2::new(
                        (map_rect.left() as f64 + u * map_rect.width() as f64) as f32,
                        (map_rect.top() as f64 + v * map_rect.height() as f64) as f32,
                    )
                } else {
                    Pos2::new(
                        (rect.left() as f64 + u * rect.width() as f64) as f32,
                        (rect.top() as f64 + v * rect.height() as f64) as f32,
                    )
                }
            };
            for (i, layer) in self.layers.iter().enumerate() {
                if !self.visible[i] {
                    continue;
                }
                for trace in &layer.polylines {
                    for pair in trace.windows(2) {
                        painter.line_segment(
                            [proj(pair[0].1, pair[0].0), proj(pair[1].1, pair[1].0)],
                            egui::Stroke::new(1.2_f32, layer.color),
                        );
                    }
                }
                for &(la, lo) in &layer.points {
                    painter.circle_filled(proj(lo, la), 4.0, layer.color);
                }
            }
        });
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let want_globe = args.iter().any(|a| a == "--globe");
    let mut shot_path: Option<String> = None;
    let mut path: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--globe" => {}
            "--screenshot" => {
                shot_path = args.get(i + 1).cloned();
                i += 1;
            }
            other => {
                if path.is_none() {
                    path = Some(other.to_string());
                }
            }
        }
        i += 1;
    }
    let path = path.unwrap_or_else(|| {
        eprintln!("usage: stratum-gui BUNDLE.json [--globe] [--screenshot OUT.png]");
        std::process::exit(2);
    });
    let json = std::fs::read_to_string(&path).unwrap_or_else(|e| {
        eprintln!("read {path}: {e}");
        std::process::exit(1);
    });
    let (title, layers) = load_bundle(&json).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1);
    });
    let visible = vec![true; layers.len()];
    let opts = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1180.0, 800.0])
            .with_title(format!("stratum — {title}")),
        ..Default::default()
    };
    let (shot_tx, shot_rx) = std::sync::mpsc::channel();
    let want_shot = shot_path.is_some();
    let _ = eframe::run_native(
        "stratum",
        opts,
        Box::new(move |_cc| {
            Ok(Box::new(App {
                layers: layers.clone(),
                visible,
                title: title.clone(),
                // in screenshot mode, pre-select the first layer so the
                // metadata panel is part of the captured artifact
                selected: if want_shot {
                    Some(0)
                } else {
                    None
                },
                show_globe: want_globe,
                globe: None,
                shot_tx: if want_shot {
                    Some(shot_tx.clone())
                } else {
                    None
                },
                frame: 0,
            }))
        }),
    );
    if let Some(p) = shot_path {
        match shot_rx.recv_timeout(std::time::Duration::from_secs(60)) {
            Ok(img) => {
                let w = img.size[0];
                let h = img.size[1];
                let mut rgb = Vec::with_capacity(w * h * 3);
                for c in &img.pixels {
                    rgb.push(c[0]);
                    rgb.push(c[1]);
                    rgb.push(c[2]);
                }
                match stratum_view::encode_png_rgb(w, h, &rgb) {
                    Ok(png) => match std::fs::write(&p, png) {
                        Ok(()) => eprintln!("wrote {p} ({w}x{h})"),
                        Err(e) => eprintln!("write {p}: {e}"),
                    },
                    Err(e) => eprintln!("encode png: {e}"),
                }
            }
            Err(e) => eprintln!("screenshot: {e}"),
        }
    }
}