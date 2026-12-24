mod guide;

use super::*;
use eframe::egui::text::{LayoutJob, TextFormat};
use eframe::egui::{
    Align, Align2, FontId, Layout, Margin, Pos2, Rect, Sense, Stroke, StrokeKind, ThemePreference,
    pos2, vec2,
};
use std::path::{Path, PathBuf};
use theme::{CONTROL_HEIGHT, Palette, SIDE_BUTTON_WIDTH};

const INDICATORS: [(Indicator, &str, &str); 3] = [
    (
        Indicator::ConnectedHabitat,
        "Connected habitat",
        "Connectivity adjusted by habitat condition",
    ),
    (
        Indicator::Parc,
        "PARC-connectedness",
        "Connectivity to protected areas",
    ),
    (
        Indicator::Beri,
        "BERI",
        "Change in connectivity through time",
    ),
];

const ACTION_HEIGHT: f32 = 34.0;
const NUMBER_WIDTH: f32 = 64.0;
const LIST_WIDTH: f32 = 220.0;
/// Tile rows or columns the Advanced tab offers.
const MAX_TILES: usize = 64;
/// Cells read per cell computed above which tiles are flagged as small for their context.
const HIGH_READ_RATIO: f64 = 3.0;
/// Divisors the Input scaling card accepts.
const SCALE_RANGE: std::ops::RangeInclusive<f32> = 0.001..=1_000_000.0;
const CARD_GAP: f32 = 10.0;
const ROW_GAP: f32 = 8.0;
const INLINE_GAP: f32 = 10.0;
/// Future-climate rows shown before the list scrolls.
const SCENARIO_ROWS: f32 = 3.0;
const SCENARIO_ROW_HEIGHT: f32 = 28.0;
/// Control-column widths needed to keep a second setting on the same row;
/// narrower windows give that setting its own labelled row.
const DISPERSAL_ROW_WIDTH: f32 = 500.0;
const SPATIAL_ROW_WIDTH: f32 = 600.0;

const GEOTIFF_HINT: &str = "Select or drop a GeoTIFF…";
const PROTECTED_AREAS_HINT: &str = "Select or drop a proportion GeoTIFF or polygons…";

const CONTEXT_HELP: &str = "Each tile also reads this far beyond its edges, so cells near the edges see the same neighbourhood as in a whole-raster run: (outer window + 4) × largest resolution level, plus the NoData crossing width, as in the eco-connectivity Python package.";

const CROSSING_MODES: [(Option<CrossingMode>, &str); 3] = [
    (Some(CrossingMode::Strict), "Strict"),
    (Some(CrossingMode::Landmass), "Landmass"),
    (None, "None (legacy)"),
];

const CROSSING_TOOLTIPS: [&str; 3] = [
    "No NoData gap wider than the width is crossed anywhere, at any level, including rivers and inlets inside one landmass",
    "Separate landmasses are linked only across gaps up to the width; within one landmass, coarse levels still link land across wider water",
    "The legacy handling of Eco-Connectivity 0.1 and the Python package 2.x, which ignores width and cost",
];

const CROSSING_WIDTH_HELP: &str = "Widest NoData gap crossed, in kilometres: a hard limit, whatever the cost. 0 crosses no gap; use it when NoData marks areas that should not be traversed.";

const CROSSING_COST_HELP: &str = "Movement cost of crossed NoData per unit distance, relative to intact land, at least 1: 4 costs four times as much. It is independent of the maximum traversal cost and resistance, and may exceed them.";

const REACH_HELP: &str = "Approximate one-sided reach at the raster centre: outer window × largest resolution level × base-cell size. A range shows east–west to north–south reach when the two differ.";

#[derive(Clone, Copy, PartialEq, Eq)]
enum PathKind {
    Input,
    Output,
}

/// What a path field asks of the app this frame.
enum PathRequest {
    Browse,
    Drop(Vec<PathBuf>),
}

#[derive(Clone, Copy)]
struct Segments {
    height: f32,
    font_size: f32,
    /// Stretch the segments to fill the available width.
    fill: bool,
    /// Mark the selected segment in the accent colour.
    accent: bool,
}

const INDICATOR_SEGMENTS: Segments = Segments {
    height: CONTROL_HEIGHT + 2.0,
    font_size: 13.5,
    fill: true,
    accent: true,
};

const FORM_SEGMENTS: Segments = Segments {
    height: CONTROL_HEIGHT,
    font_size: 13.0,
    fill: false,
    accent: false,
};

const HEADER_SEGMENTS: Segments = Segments {
    height: 28.0,
    font_size: 12.5,
    fill: false,
    accent: false,
};

/// Lays out `add_contents` in a centred column that fills the width inside the page margins.
fn centered<R>(ui: &mut egui::Ui, add_contents: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let available = ui.available_rect_before_wrap();
    let width = (available.width() - 2.0 * theme::PAGE_MARGIN).max(0.0);
    let left = available.left() + (available.width() - width) / 2.0;
    let rect = Rect::from_x_y_ranges(left..=left + width, available.y_range());
    ui.scope_builder(
        egui::UiBuilder::new()
            .max_rect(rect)
            .layout(Layout::top_down(Align::Min)),
        add_contents,
    )
    .inner
}

fn logo(ui: &mut egui::Ui, texture: &egui::TextureHandle) {
    let (rect, _) = ui.allocate_exact_size(vec2(32.0, 32.0), Sense::hover());
    let uv = Rect::from_min_max(pos2(0.0, 0.0), pos2(1.0, 1.0));
    ui.painter().image(texture.id(), rect, uv, Color32::WHITE);
}

fn card(
    ui: &mut egui::Ui,
    step: Option<u8>,
    title: &str,
    subtitle: &str,
    body: impl FnOnce(&mut egui::Ui),
) {
    let p = theme::palette(ui.ctx());
    egui::Frame::new()
        .fill(p.surface)
        .stroke(Stroke::new(1.0_f32, p.border))
        .corner_radius(10)
        .inner_margin(Margin::symmetric(18, 12))
        .shadow(theme::card_shadow(&p))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = ROW_GAP;
            let header = vec2(ui.available_width(), 20.0);
            ui.allocate_ui_with_layout(header, Layout::left_to_right(Align::Center), |ui| {
                if let Some(step) = step {
                    let (rect, _) = ui.allocate_exact_size(vec2(20.0, 20.0), Sense::hover());
                    ui.painter()
                        .circle_filled(rect.center(), 10.0, p.accent_soft);
                    ui.painter().text(
                        rect.center(),
                        Align2::CENTER_CENTER,
                        step.to_string(),
                        theme::medium_font(11.5),
                        p.accent_text,
                    );
                    ui.add_space(2.0);
                }
                let mut job = LayoutJob::default();
                job.append(
                    title,
                    0.0,
                    TextFormat::simple(theme::medium_font(14.5), p.text),
                );
                job.append(
                    subtitle,
                    12.0,
                    TextFormat::simple(FontId::proportional(12.5), p.muted),
                );
                ui.add(egui::Label::new(job).truncate().selectable(false));
            });
            ui.add_space(2.0);
            body(ui);
        });
}

/// A form row: fixed-width label column, control column filling the rest.
fn field(
    ui: &mut egui::Ui,
    label: &str,
    required: bool,
    body: impl FnOnce(&mut egui::Ui),
) -> egui::Response {
    let p = theme::palette(ui.ctx());
    let mut job = LayoutJob::default();
    let font = FontId::proportional(13.5);
    job.append(label, 0.0, TextFormat::simple(font.clone(), p.secondary));
    if required {
        job.append(" *", 0.0, TextFormat::simple(font, p.danger));
    }
    ui.with_layout(Layout::left_to_right(Align::Min), |ui| {
        let label = ui
            .allocate_ui_with_layout(
                vec2(theme::LABEL_WIDTH, CONTROL_HEIGHT),
                Layout::left_to_right(Align::Center),
                |ui| {
                    ui.set_min_size(vec2(theme::LABEL_WIDTH, CONTROL_HEIGHT));
                    ui.add(egui::Label::new(job).selectable(false))
                },
            )
            .inner;
        ui.vertical(|ui| {
            ui.spacing_mut().item_spacing.y = 6.0;
            body(ui);
        });
        label
    })
    .inner
}

fn note(ui: &mut egui::Ui, text: &str, color: Color32) {
    ui.label(RichText::new(composed(text)).size(12.5).color(color));
}

/// `width` is the outer width, including the text margin.
fn text_field<'a>(value: &'a mut String, hint: &str, width: f32) -> egui::TextEdit<'a> {
    let margin = Margin::symmetric(10, 0);
    egui::TextEdit::singleline(value)
        .hint_text(hint)
        .margin(margin)
        .desired_width(width - margin.sum().x)
        .min_size(vec2(0.0, CONTROL_HEIGHT))
        .vertical_align(Align::Center)
}

fn side_button(ui: &mut egui::Ui, enabled: bool, text: &str) -> egui::Response {
    ui.add_enabled(
        enabled,
        egui::Button::new(text).min_size(vec2(SIDE_BUTTON_WIDTH, CONTROL_HEIGHT)),
    )
}

fn number(ui: &mut egui::Ui, value: egui::DragValue<'_>) -> egui::Response {
    ui.add_sized([NUMBER_WIDTH, CONTROL_HEIGHT], value)
}

/// A secondary label inside the control column, for a row holding several settings.
fn inline_label(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = theme::palette(ui.ctx());
    ui.add(egui::Label::new(RichText::new(text).size(13.5).color(p.secondary)).selectable(false))
}

fn unit(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = theme::palette(ui.ctx());
    ui.add(egui::Label::new(RichText::new(text).size(13.0).color(p.muted)).selectable(false))
}

fn control_width(ui: &egui::Ui) -> f32 {
    ui.available_width() - theme::LABEL_WIDTH - ui.spacing().item_spacing.x
}

/// Window sizes are odd so the window centres on a cell; an even entry moves
/// on to the next odd value in the direction of the change. Range ends must be odd.
fn odd_cells(
    ui: &mut egui::Ui,
    value: &mut i32,
    range: std::ops::RangeInclusive<i32>,
) -> egui::Response {
    let before = *value;
    let response = number(
        ui,
        egui::DragValue::new(value)
            .range(range.clone())
            .update_while_editing(false),
    );
    if *value % 2 == 0 {
        *value += if *value < before { -1 } else { 1 };
    }
    *value = (*value).clamp(*range.start(), *range.end());
    response
}

fn max_cost_input(ui: &mut egui::Ui, max_cost: &mut f32) {
    number(
        ui,
        egui::DragValue::new(max_cost)
            .speed(0.1)
            .range(1.0..=f32::MAX),
    );
}

fn threads_input(ui: &mut egui::Ui, threads: &mut String) {
    ui.add(text_field(threads, "Auto", NUMBER_WIDTH))
        .on_hover_text("Leave empty to use all available cores.");
}

/// A divisor for a raster's values, beside the range it maps onto [0, 1].
fn scale_input(ui: &mut egui::Ui, scale: &mut f32) {
    ui.horizontal(|ui| {
        number(
            ui,
            egui::DragValue::new(scale)
                .range(SCALE_RANGE)
                .max_decimals(3)
                .update_while_editing(false),
        )
        .on_hover_text("Values are divided by this number; 1 leaves them unchanged.");
        unit(ui, &format!("0–{scale} becomes 0–1"));
    });
}

fn reach_value(ui: &mut egui::Ui, radius_reach: &str) {
    if radius_reach == "—" {
        unit(ui, "—").on_hover_text("Choose a habitat raster to estimate the reach.");
    } else {
        value_chip(ui, &format!("{radius_reach} km")).on_hover_text(REACH_HELP);
    }
}

fn tint_border(ui: &mut egui::Ui, color: Color32) {
    let widgets = &mut ui.visuals_mut().widgets;
    widgets.inactive.bg_stroke.color = color;
    widgets.hovered.bg_stroke.color = color;
}

/// Where files dragged in from another application are, in window points. The
/// system pointer is read where it can be; elsewhere egui's last position is used.
fn file_drag_pos(ctx: &egui::Context) -> Option<Pos2> {
    let (window, native_pixels_per_point) = ctx.input(|i| {
        let viewport = i.viewport();
        (viewport.inner_rect, viewport.native_pixels_per_point)
    });
    window
        .zip(cursor::screen_position(
            native_pixels_per_point.unwrap_or(1.0),
        ))
        .map(|(window, screen)| screen / ctx.pixels_per_point() - window.min.to_vec2())
        .or_else(|| ctx.input(|i| i.pointer.latest_pos()))
}

/// Outlines `rect` while files are dragged over the window, in the accent colour
/// when they are over it, and returns the files dropped inside it.
fn drop_zone(ui: &egui::Ui, rect: Rect) -> Option<Vec<PathBuf>> {
    // Run logs restore settings wherever they are dropped, so the boxes neither light up for
    // them nor take them
    let (hovering, dropped) = ui.input(|i| {
        let dropped: Vec<_> = i
            .raw
            .dropped_files
            .iter()
            .filter_map(|file| file.path.clone())
            .filter(|path| !is_run_log(path))
            .collect();
        let hovering = i
            .raw
            .hovered_files
            .iter()
            .any(|file| !file.path.as_deref().is_some_and(is_run_log));
        (hovering, dropped)
    });
    if !hovering && dropped.is_empty() {
        return None;
    }
    let target = ui.clip_rect().intersect(rect);
    let over = file_drag_pos(ui.ctx()).is_some_and(|pos| target.contains(pos));
    if hovering {
        let p = theme::palette(ui.ctx());
        let (fill, stroke) = if over {
            (
                p.accent.gamma_multiply(0.08),
                Stroke::new(2.0_f32, p.accent),
            )
        } else {
            (
                Color32::TRANSPARENT,
                Stroke::new(1.0_f32, p.accent.gamma_multiply(0.5)),
            )
        };
        let radius = ui.visuals().widgets.inactive.corner_radius;
        ui.painter()
            .rect(rect, radius, fill, stroke, StrokeKind::Inside);
    }
    (over && !dropped.is_empty()).then_some(dropped)
}

/// Covers the window while a run log is dragged over it, saying what dropping it does.
fn log_drop_overlay(ctx: &egui::Context, p: &Palette) {
    let layer = egui::LayerId::new(egui::Order::Foreground, egui::Id::new("run-log-drop"));
    let painter = ctx.layer_painter(layer);
    let rect = ctx.content_rect();
    painter.rect_filled(rect, 0, p.canvas.gamma_multiply(0.9));
    painter.rect(
        rect.shrink(12.0),
        10,
        p.accent.gamma_multiply(0.08),
        Stroke::new(2.0_f32, p.accent),
        StrokeKind::Inside,
    );
    painter.text(
        rect.center() - vec2(0.0, 12.0),
        Align2::CENTER_CENTER,
        "Drop the run log to restore its settings",
        theme::medium_font(17.0),
        p.accent_text,
    );
    painter.text(
        rect.center() + vec2(0.0, 14.0),
        Align2::CENTER_CENTER,
        "Inputs that still exist are filled too; the output path is kept.",
        FontId::proportional(13.0),
        p.secondary,
    );
}

/// Asks to browse when the enabled button is clicked; an input also takes files
/// dropped on its box.
fn path_input(
    ui: &mut egui::Ui,
    value: &mut String,
    hint: &str,
    kind: PathKind,
    browse_enabled: bool,
) -> Option<PathRequest> {
    let p = theme::palette(ui.ctx());
    let path = Path::new(value.trim());
    let problem = match kind {
        PathKind::Input if !value.trim().is_empty() && !path.is_file() => {
            Some((p.danger, "File not found"))
        }
        PathKind::Output if !value.trim().is_empty() && path.exists() => Some((
            p.warning,
            "A file already exists at this path; choose a new name",
        )),
        _ => None,
    };
    // The stable `ui.id()` is shared by every field; focus only needs a per-frame unique id
    let id = ui.unique_id().with("path-input");
    // A valid path rests as its file name; editing or a problem shows the full path
    let summarize =
        problem.is_none() && path.file_name().is_some() && !ui.memory(|m| m.has_focus(id));
    let (clicked, field_rect) = ui
        .horizontal(|ui| {
            let width = ui.available_width() - SIDE_BUTTON_WIDTH - ui.spacing().item_spacing.x;
            let field_rect = ui
                .scope(|ui| {
                    if summarize {
                        path_summary(ui, id, value, width);
                    } else {
                        if let Some((color, _)) = problem {
                            tint_border(ui, color);
                        }
                        ui.add(text_field(value, hint, width).id(id));
                    }
                })
                .response
                .rect;
            let label = match kind {
                PathKind::Input => "Browse…",
                PathKind::Output => "Save as…",
            };
            (side_button(ui, browse_enabled, label).clicked(), field_rect)
        })
        .inner;
    // An output names a new file, so only inputs take dropped files
    let dropped = match kind {
        PathKind::Input => drop_zone(ui, field_rect),
        PathKind::Output => None,
    };
    if let Some((color, message)) = problem {
        note(ui, message, color);
    }
    if clicked {
        Some(PathRequest::Browse)
    } else {
        dropped.map(PathRequest::Drop)
    }
}

/// A path field at rest: the file name, then its folder in muted text, with the
/// full path on hover. Clicking or tabbing in hands focus to the text field
/// sharing `id`, with the cursor at the end.
fn path_summary(ui: &mut egui::Ui, id: egui::Id, value: &str, width: f32) {
    let p = theme::palette(ui.ctx());
    let (_, rect) = ui.allocate_space(vec2(width, CONTROL_HEIGHT));
    let response = ui
        .interact(rect, id, Sense::click())
        .on_hover_text(composed(value.trim()))
        .on_hover_cursor(egui::CursorIcon::Text);
    let visuals = ui.style().interact(&response);
    ui.painter().rect(
        rect,
        visuals.corner_radius,
        ui.visuals().text_edit_bg_color(),
        visuals.bg_stroke,
        StrokeKind::Inside,
    );

    let text_rect = rect.shrink2(vec2(10.0, 0.0));
    let galley = path_galley(ui, Path::new(value.trim()), text_rect.width(), p.text);
    let top = rect.center().y - galley.size().y / 2.0;
    ui.painter()
        .galley(pos2(text_rect.left(), top), galley, p.text);

    if response.clicked() || response.gained_focus() {
        let mut state = egui::TextEdit::load_state(ui.ctx(), id).unwrap_or_default();
        let end = egui::text::CCursor::new(value.chars().count());
        state
            .cursor
            .set_char_range(Some(egui::text::CCursorRange::one(end)));
        egui::TextEdit::store_state(ui.ctx(), id, state);
        ui.memory_mut(|m| m.request_focus(id));
        ui.ctx().request_repaint();
    }
}

/// One line for `path`: its file name, then as much of its folder as fits in
/// muted text, dropping leading folders first.
fn path_galley(
    ui: &egui::Ui,
    path: &Path,
    max_width: f32,
    name_color: Color32,
) -> std::sync::Arc<egui::Galley> {
    let p = theme::palette(ui.ctx());
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let name = composed(&name);
    let folder = path.parent().unwrap_or(Path::new(""));
    let layout = |folder: &str| {
        let folder = composed(folder);
        let mut job = LayoutJob::default();
        let font = egui::TextStyle::Body.resolve(ui.style());
        job.append(&name, 0.0, TextFormat::simple(font, name_color));
        job.append(
            &folder,
            10.0,
            TextFormat::simple(FontId::proportional(13.0), p.muted),
        );
        job.wrap.max_width = max_width;
        job.wrap.max_rows = 1;
        job.wrap.break_anywhere = true;
        ui.painter().layout_job(job)
    };
    // Drop leading folders until the row fits, then the folder entirely
    let mut text = folder.display().to_string();
    let mut rest = folder.components();
    loop {
        let galley = layout(&text);
        if !galley.elided || text.is_empty() {
            return galley;
        }
        rest.next();
        text = if rest.as_path().as_os_str().is_empty() {
            String::new()
        } else {
            format!("…{}{}", std::path::MAIN_SEPARATOR, rest.as_path().display())
        };
    }
}

/// Future scenarios as ticked rows inside a field-styled box; more than
/// `SCENARIO_ROWS` rows scroll. Returns the files dropped on the box.
fn scenario_list(ui: &mut egui::Ui, scenarios: &mut Vec<FutureClimate>) -> Option<Vec<PathBuf>> {
    let p = theme::palette(ui.ctx());
    let frame = egui::Frame::new()
        .fill(ui.visuals().text_edit_bg_color())
        .stroke(ui.visuals().widgets.inactive.bg_stroke)
        .corner_radius(ui.visuals().widgets.inactive.corner_radius)
        .inner_margin(Margin::symmetric(10, 1));
    if scenarios.is_empty() {
        let empty = frame.show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.allocate_ui_with_layout(
                vec2(ui.available_width(), CONTROL_HEIGHT - 2.0),
                Layout::left_to_right(Align::Center),
                |ui| {
                    ui.label(
                        RichText::new("Optional · add or drop one or more future scenarios")
                            .color(ui.visuals().weak_text_color()),
                    );
                },
            );
        });
        return drop_zone(ui, empty.response.rect);
    }
    let mut removed = None;
    let list = frame.show(ui, |ui| {
        let spacing = ui.spacing_mut();
        spacing.item_spacing.y = 0.0;
        spacing.interact_size.y = SCENARIO_ROW_HEIGHT;
        // A faded text-colour handle: the theme's widget fill matches the field background
        spacing.scroll = egui::style::ScrollStyle {
            foreground_color: true,
            dormant_handle_opacity: 0.3,
            active_handle_opacity: 0.45,
            interact_handle_opacity: 0.6,
            dormant_background_opacity: 0.0,
            active_background_opacity: 0.0,
            interact_background_opacity: 0.0,
            ..egui::style::ScrollStyle::thin()
        };
        egui::ScrollArea::vertical()
            .id_salt("future-climates")
            .max_height(SCENARIO_ROWS * SCENARIO_ROW_HEIGHT)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                for (index, scenario) in scenarios.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        let found = scenario.path.is_file();
                        let spacing = ui.spacing();
                        let label_width = ui.available_width()
                            - spacing.icon_width
                            - spacing.icon_spacing
                            - SCENARIO_ROW_HEIGHT
                            - spacing.item_spacing.x;
                        let color = if found { p.text } else { p.danger };
                        let galley = path_galley(ui, &scenario.path, label_width, color);
                        let tip = if found {
                            scenario.path.display().to_string()
                        } else {
                            format!("File not found: {}", scenario.path.display())
                        };
                        let tip = composed(&tip).into_owned();
                        ui.checkbox(&mut scenario.selected, galley)
                            .on_hover_text(tip);
                        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                            let remove = egui::Button::new(RichText::new("×").size(16.0))
                                .frame(false)
                                .min_size(vec2(SCENARIO_ROW_HEIGHT, SCENARIO_ROW_HEIGHT));
                            if ui.add(remove).on_hover_text("Remove").clicked() {
                                removed = Some(index);
                            }
                        });
                    });
                }
            });
    });
    if let Some(index) = removed {
        scenarios.remove(index);
    }
    if scenarios.len() > 1 {
        let selected = scenarios.iter().filter(|s| s.selected).count();
        let mut all = selected == scenarios.len();
        ui.horizontal(|ui| {
            let select_all = egui::Checkbox::new(&mut all, "Select all")
                .indeterminate(selected > 0 && selected < scenarios.len());
            if ui.add(select_all).changed() {
                for scenario in scenarios.iter_mut() {
                    scenario.selected = all;
                }
            }
            unit(ui, &format!("{selected} of {} selected", scenarios.len()));
        });
    }
    drop_zone(ui, list.response.rect)
}

fn focus_ring(ui: &egui::Ui, response: &egui::Response, rect: Rect, radius: u8, p: &Palette) {
    if response.has_focus() {
        ui.painter().rect_stroke(
            rect.expand(2.0),
            radius + 2,
            Stroke::new(2.0_f32, p.accent.gamma_multiply(0.6)),
            StrokeKind::Outside,
        );
    }
}

/// A segmented choice; `tooltips` is either empty or one entry per option.
fn segmented<T: Copy + PartialEq>(
    ui: &mut egui::Ui,
    value: &mut T,
    options: &[(T, &str)],
    tooltips: &[&str],
    style: Segments,
) -> egui::Response {
    let p = theme::palette(ui.ctx());
    let inset = 3.0;
    let galleys: Vec<_> = options
        .iter()
        .map(|(_, label)| {
            ui.painter().layout_no_wrap(
                label.to_string(),
                theme::medium_font(style.font_size),
                Color32::PLACEHOLDER,
            )
        })
        .collect();
    let segment = if style.fill {
        (ui.available_width() - 2.0 * inset) / options.len() as f32
    } else {
        galleys.iter().map(|g| g.size().x).fold(0.0, f32::max) + style.height
    };
    let size = vec2(segment * options.len() as f32 + 2.0 * inset, style.height);
    let (rect, mut response) = ui.allocate_exact_size(size, Sense::hover());
    ui.painter().rect(
        rect,
        7,
        p.track,
        Stroke::new(1.0_f32, p.border),
        StrokeKind::Inside,
    );
    for (index, ((option, label), galley)) in options.iter().zip(galleys).enumerate() {
        let segment_rect = Rect::from_min_size(
            pos2(
                rect.left() + inset + index as f32 * segment,
                rect.top() + inset,
            ),
            vec2(segment, style.height - 2.0 * inset),
        );
        let selected = *value == *option;
        let mut segment_response =
            ui.interact(segment_rect, response.id.with(index), Sense::click());
        if let Some(tooltip) = tooltips.get(index) {
            segment_response = segment_response.on_hover_text(*tooltip);
        }
        if segment_response.clicked() && !selected {
            *value = *option;
            response.mark_changed();
        }
        segment_response.widget_info(|| {
            egui::WidgetInfo::selected(egui::WidgetType::RadioButton, true, selected, *label)
        });
        let hovered = segment_response.hovered();
        let painter = ui.painter();
        if selected {
            let (fill, stroke) = if style.accent {
                (p.accent_soft, Stroke::new(1.0_f32, p.accent))
            } else {
                (p.raised, Stroke::new(1.0_f32, p.control_border))
            };
            painter.rect(segment_rect, 5, fill, stroke, StrokeKind::Inside);
        } else if hovered {
            painter.rect_filled(segment_rect, 5, p.hover);
        }
        focus_ring(ui, &segment_response, segment_rect, 5, &p);
        let color = match (selected, style.accent) {
            (true, true) => p.accent_text,
            (true, false) => p.text,
            (false, _) if hovered => p.text,
            (false, _) => p.secondary,
        };
        let pos = segment_rect.center() - galley.size() / 2.0;
        painter.galley(pos, galley, color);
    }
    response
}

fn tab_button(ui: &mut egui::Ui, selected: bool, text: &str) -> egui::Response {
    let p = theme::palette(ui.ctx());
    let galley = ui.painter().layout_no_wrap(
        text.to_owned(),
        theme::medium_font(13.5),
        Color32::PLACEHOLDER,
    );
    let (rect, response) =
        ui.allocate_exact_size(vec2(galley.size().x + 24.0, 30.0), Sense::click());
    response.widget_info(|| {
        egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel, true, selected, text)
    });
    let painter = ui.painter();
    let color = if selected {
        painter.rect_filled(rect, 6, p.accent_soft);
        p.accent_text
    } else if response.hovered() {
        painter.rect_filled(rect, 6, p.hover);
        p.text
    } else {
        p.secondary
    };
    focus_ring(ui, &response, rect, 6, &p);
    painter.galley(rect.center() - galley.size() / 2.0, galley, color);
    response
}

fn value_chip(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = theme::palette(ui.ctx());
    let galley =
        ui.painter()
            .layout_no_wrap(text.to_owned(), theme::medium_font(13.5), p.accent_text);
    let (rect, response) =
        ui.allocate_exact_size(vec2(galley.size().x + 20.0, 26.0), Sense::hover());
    ui.painter().rect_filled(rect, 6, p.accent_soft);
    ui.painter()
        .galley(rect.center() - galley.size() / 2.0, galley, p.accent_text);
    response
}

/// A bar of the tiles a tiled run has finished.
fn progress_bar(ui: &mut egui::Ui, done: usize, total: usize, p: &Palette) {
    let (rect, response) = ui.allocate_exact_size(vec2(ui.available_width(), 12.0), Sense::hover());
    let fraction = done as f32 / total.max(1) as f32;
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::WidgetType::ProgressIndicator,
            true,
            format!("{done} of {total} tiles"),
        )
    });
    let painter = ui.painter();
    painter.rect_filled(rect, 6, p.track);
    let fill = Rect::from_min_size(rect.min, vec2(rect.width() * fraction, rect.height()));
    painter.rect_filled(fill, 6, p.accent);
}

fn status_icon(ui: &mut egui::Ui, tone: Tone, p: &Palette) {
    if tone == Tone::Busy {
        ui.add(egui::Spinner::new().size(16.0).color(p.accent_text));
        return;
    }
    let (rect, _) = ui.allocate_exact_size(vec2(16.0, 16.0), Sense::hover());
    let c = rect.center();
    let painter = ui.painter();
    match tone {
        Tone::Neutral => {
            painter.circle_filled(c, 4.0, p.muted);
        }
        Tone::Success => {
            painter.circle_filled(c, 8.0, p.accent);
            painter.line(
                vec![
                    c + vec2(-3.6, 0.2),
                    c + vec2(-1.1, 2.8),
                    c + vec2(3.8, -2.6),
                ],
                Stroke::new(1.8_f32, Color32::WHITE),
            );
        }
        Tone::Warning | Tone::Error => {
            let fill = if tone == Tone::Warning {
                p.warning
            } else {
                p.danger
            };
            painter.circle_filled(c, 8.0, fill);
            painter.line_segment(
                [c + vec2(0.0, -4.2), c + vec2(0.0, 1.0)],
                Stroke::new(1.8_f32, p.chrome),
            );
            painter.circle_filled(c + vec2(0.0, 3.8), 1.1, p.chrome);
        }
        Tone::Busy => {}
    }
}

fn primary_button(ui: &mut egui::Ui, text: &str, enabled: bool) -> egui::Response {
    let p = theme::palette(ui.ctx());
    ui.scope(|ui| {
        let widgets = &mut ui.visuals_mut().widgets;
        widgets.noninteractive.weak_bg_fill = p.accent;
        widgets.inactive.weak_bg_fill = p.accent;
        widgets.hovered.weak_bg_fill = p.accent_hover;
        widgets.active.weak_bg_fill = p.accent_pressed;
        for state in [
            &mut widgets.noninteractive,
            &mut widgets.inactive,
            &mut widgets.hovered,
            &mut widgets.active,
        ] {
            state.bg_stroke = Stroke::NONE;
        }
        let label = RichText::new(text)
            .font(theme::medium_font(14.0))
            .color(Color32::WHITE);
        ui.add_enabled(
            enabled,
            egui::Button::new(label).min_size(vec2(148.0, ACTION_HEIGHT)),
        )
    })
    .inner
}

impl Studio {
    /// A single-path field: its button opens the file dialog, and GeoTIFFs dropped on an
    /// input's box fill it.
    fn path_field(&mut self, ui: &mut egui::Ui, field: PathField, hint: &str, can_browse: bool) {
        let kind = if field == PathField::Output {
            PathKind::Output
        } else {
            PathKind::Input
        };
        let Some(value) = self.path_mut(field) else {
            return;
        };
        match path_input(ui, value, hint, kind, can_browse) {
            Some(PathRequest::Browse) => self.browse(ui.ctx(), field),
            Some(PathRequest::Drop(paths)) => self.drop_files(field, paths),
            None => {}
        }
    }

    /// The band of a multi-band habitat raster, shown only for one.
    fn band_selector(&mut self, ui: &mut egui::Ui) {
        let Some(bands) = self.habitat_bands().map(<[_]>::to_vec) else {
            return;
        };
        if bands.len() < 2 {
            return;
        }
        let label = |band: usize| match &bands[band - 1] {
            Some(name) => format!("{band} · {name}"),
            None => band.to_string(),
        };
        let mut chosen = self.chosen_band().filter(|band| *band <= bands.len());
        let previous = chosen;
        ui.horizontal(|ui| {
            unit(ui, "Band");
            egui::ComboBox::from_id_salt("habitat_band")
                .selected_text(chosen.map_or_else(|| "Choose a band".to_owned(), label))
                .height(320.0)
                .show_ui(ui, |ui| {
                    for band in 1..=bands.len() {
                        ui.selectable_value(&mut chosen, Some(band), label(band));
                    }
                })
                .response
                .on_hover_text(
                    "The band to analyse. Protected-area and resistance rasters must have one \
                     band, used with whichever band is chosen.",
                );
            unit(ui, &format!("of {}", bands.len()));
        });
        if chosen != previous {
            self.band = chosen.map(|band| (self.habitat.trim().to_owned(), band));
        }
    }

    fn header(&mut self, ui: &mut egui::Ui, p: &Palette) {
        centered(ui, |ui| {
            ui.horizontal(|ui| {
                logo(ui, &self.logo);
                ui.add_space(2.0);
                ui.vertical(|ui| {
                    ui.spacing_mut().item_spacing.y = 0.0;
                    ui.label(
                        RichText::new("Eco-Connectivity Studio")
                            .font(theme::medium_font(16.0))
                            .color(p.text),
                    );
                    ui.label(
                        RichText::new("Landscape connectivity indicators")
                            .size(12.0)
                            .color(p.muted),
                    );
                });
                ui.add_space(24.0);
                ui.spacing_mut().item_spacing.x = 4.0;
                for (tab, label) in [
                    (Tab::Analysis, "Analysis"),
                    (Tab::Advanced, "Advanced"),
                    (Tab::Guide, "Guide"),
                ] {
                    if tab_button(ui, self.tab == tab, label).clicked() {
                        self.tab = tab;
                    }
                }
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.spacing_mut().item_spacing.x = 8.0;
                    let options = [
                        (ThemePreference::System, "Auto"),
                        (ThemePreference::Light, "Light"),
                        (ThemePreference::Dark, "Dark"),
                    ];
                    if segmented(ui, &mut self.appearance, &options, &[], HEADER_SEGMENTS)
                        .on_hover_text("Appearance")
                        .changed()
                    {
                        theme::apply_preference(ui.ctx(), self.appearance);
                    }
                    ui.add_space(6.0);
                    ui.label(
                        RichText::new(concat!("v", env!("CARGO_PKG_VERSION")))
                            .size(12.0)
                            .color(p.muted),
                    );
                });
            });
        });
    }

    fn action_bar(&mut self, ui: &mut egui::Ui, p: &Palette) {
        centered(ui, |ui| {
            if let Some((done, total)) = self.progress {
                progress_bar(ui, done, total, p);
                ui.add_space(8.0);
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let run_label = if self.running.is_some() {
                    "Running…"
                } else {
                    "Run analysis"
                };
                if primary_button(ui, run_label, self.running.is_none()).clicked() {
                    self.start(ui.ctx());
                }
                let validate =
                    egui::Button::new("Validate inputs").min_size(vec2(0.0, ACTION_HEIGHT));
                if ui.add(validate).clicked() {
                    self.validate();
                }
                ui.add_space(16.0);
                ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
                    // A run that started with a warning keeps its spinner
                    let icon = if self.running.is_some() {
                        Tone::Busy
                    } else {
                        self.tone
                    };
                    status_icon(ui, icon, p);
                    let color = match self.tone {
                        Tone::Neutral => p.secondary,
                        Tone::Busy | Tone::Success => p.text,
                        Tone::Warning => p.warning,
                        Tone::Error => p.danger,
                    };
                    ui.add(egui::Label::new(RichText::new(&self.status).color(color)).wrap());
                    if let Some(started) = self.started {
                        let seconds = started.elapsed().as_secs();
                        let elapsed = format!("{}:{:02}", seconds / 60, seconds % 60);
                        ui.label(RichText::new(elapsed).monospace().color(p.muted));
                    }
                    if let Some(tiling) = self.suggestion
                        && self.running.is_none()
                    {
                        let text = format!("Use {} × {} tiles", tiling.rows, tiling.cols);
                        if ui
                            .button(text)
                            .on_hover_text("Turn on tiled processing with this layout")
                            .clicked()
                        {
                            self.use_suggestion();
                        }
                    }
                });
            });
        });
    }

    fn analysis_tab(&mut self, ui: &mut egui::Ui, radius_reach: &str) {
        let description = INDICATORS
            .iter()
            .find(|(indicator, ..)| *indicator == self.indicator)
            .map_or("", |(_, _, description)| *description);
        let can_browse = self.dialog.is_none();
        let previous = self.indicator;
        card(ui, Some(1), "Indicator", description, |ui| {
            let options = INDICATORS.map(|(indicator, title, _)| (indicator, title));
            let tooltips = INDICATORS.map(|(_, _, description)| description);
            segmented(
                ui,
                &mut self.indicator,
                &options,
                &tooltips,
                INDICATOR_SEGMENTS,
            );
        });
        if self.indicator != previous {
            self.sync_output_name();
        }
        card(
            ui,
            Some(2),
            "Input data",
            if self.indicator == Indicator::Parc {
                "GeoTIFF rasters on the same grid, transform and EPSG CRS; protected areas may also be polygons."
            } else {
                "GeoTIFF rasters on the same grid, transform and EPSG CRS."
            },
            |ui| {
                field(ui, "Habitat condition raster", true, |ui| {
                    self.path_field(ui, PathField::Habitat, GEOTIFF_HINT, can_browse);
                    self.band_selector(ui);
                });
                field(ui, "Resistance raster", false, |ui| {
                    self.path_field(
                        ui,
                        PathField::Resistance,
                        "Optional · habitat condition is used when empty",
                        can_browse,
                    );
                })
                .on_hover_text(
                    "Leave resistance empty to use habitat condition for movement cost.",
                );
                if self.indicator == Indicator::Parc {
                    field(ui, "Protected areas", true, |ui| {
                        self.path_field(
                            ui,
                            PathField::ProtectedAreas,
                            PROTECTED_AREAS_HINT,
                            can_browse,
                        );
                        ui.checkbox(&mut self.pa_to_pa, "Count only protected destinations");
                    })
                    .on_hover_text(
                        "A GeoTIFF of the proportion of each cell protected, or polygons \
                         (.shp, .gpkg or .geojson) whose exact coverage of each cell is computed.",
                    );
                }
                if self.indicator == Indicator::Beri {
                    field(ui, "Current climate transgrid", true, |ui| {
                        self.path_field(ui, PathField::CurrentClimate, GEOTIFF_HINT, can_browse);
                    });
                    field(ui, "Future climate transgrids", false, |ui| {
                        ui.with_layout(Layout::left_to_right(Align::Min), |ui| {
                            let width = ui.available_width()
                                - SIDE_BUTTON_WIDTH
                                - ui.spacing().item_spacing.x;
                            let dropped = ui
                                .vertical(|ui| {
                                    ui.set_width(width);
                                    ui.spacing_mut().item_spacing.y = 6.0;
                                    scenario_list(ui, &mut self.future_climates)
                                })
                                .inner;
                            if let Some(paths) = dropped {
                                self.drop_files(PathField::FutureClimates, paths);
                            }
                            if side_button(ui, can_browse, "Add files…").clicked() {
                                self.browse(ui.ctx(), PathField::FutureClimates);
                            }
                        });
                    });
                }
            },
        );
        card(
            ui,
            Some(3),
            "Connectivity settings",
            "Dispersal distances and movement cost.",
            |ui| {
                let inline = control_width(ui) >= DISPERSAL_ROW_WIDTH;
                field(ui, "Dispersal scales", false, |ui| {
                    ui.horizontal(|ui| {
                        ui.add(text_field(&mut self.lambdas, "e.g. 2, 20, 200", LIST_WIDTH))
                            .on_hover_text("Comma-separated dispersal scales in kilometres.");
                        unit(ui, "km");
                        if inline {
                            ui.add_space(INLINE_GAP * 2.0);
                            inline_label(ui, "Maximum traversal cost");
                            max_cost_input(ui, &mut self.max_cost);
                        }
                    });
                });
                if !inline {
                    field(ui, "Maximum traversal cost", false, |ui| {
                        max_cost_input(ui, &mut self.max_cost);
                    });
                }
                if self.indicator == Indicator::ConnectedHabitat {
                    field(ui, "Habitat output", false, |ui| {
                        egui::ComboBox::from_id_salt("habitat-output")
                            .width(LIST_WIDTH)
                            .selected_text(match self.habitat_output {
                                HabitatOutput::Connectedness => "Connectedness",
                                HabitatOutput::ConditionTimesConnectedness => {
                                    "Connectedness × condition"
                                }
                                HabitatOutput::SquareRoot => "√(connectedness × condition)",
                            })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(
                                    &mut self.habitat_output,
                                    HabitatOutput::Connectedness,
                                    "Connectedness",
                                );
                                ui.selectable_value(
                                    &mut self.habitat_output,
                                    HabitatOutput::ConditionTimesConnectedness,
                                    "Connectedness × condition",
                                );
                                ui.selectable_value(
                                    &mut self.habitat_output,
                                    HabitatOutput::SquareRoot,
                                    "√(connectedness × condition)",
                                );
                            });
                    });
                }
            },
        );
        card(
            ui,
            Some(4),
            "Multi-resolution and spatial window",
            "Overview levels, threads and moving-window extents.",
            |ui| {
                let inline = control_width(ui) >= SPATIAL_ROW_WIDTH;
                field(ui, "Multi-resolution levels", false, |ui| {
                    ui.horizontal(|ui| {
                        number(
                            ui,
                            egui::DragValue::new(&mut self.level_count).range(1..=MAX_LEVELS),
                        )
                        .on_hover_text("Number of resolution levels, each twice the previous one.");
                        let levels = self
                            .levels()
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(", ");
                        value_chip(ui, &levels).on_hover_text(
                            "Overviews are computed by connectivity-core; output is a standard GeoTIFF.",
                        );
                        if inline {
                            ui.add_space(INLINE_GAP * 2.0);
                            inline_label(ui, "CPU threads");
                            threads_input(ui, &mut self.threads);
                        }
                    });
                });
                if !inline {
                    field(ui, "CPU threads", false, |ui| {
                        threads_input(ui, &mut self.threads)
                    });
                }
                field(ui, "Spatial windows", false, |ui| {
                    ui.horizontal(|ui| {
                        segmented(
                            ui,
                            &mut self.square_window,
                            &[(false, "Circular"), (true, "Square")],
                            &[],
                            FORM_SEGMENTS,
                        );
                        ui.add_space(INLINE_GAP);
                        inline_label(ui, "Local");
                        odd_cells(ui, &mut self.window_size, 1..=MAX_WINDOW)
                            .on_hover_text("Local window size in cells; odd numbers only");
                        self.outer_window = self.outer_window.max(self.window_size);
                        inline_label(ui, "Outer");
                        odd_cells(
                            ui,
                            &mut self.outer_window,
                            self.window_size..=MAX_OUTER_WINDOW,
                        )
                        .on_hover_text(
                            "Outer window size in cells; odd and at least the local window",
                        );
                        unit(ui, "cells");
                        if inline {
                            ui.add_space(INLINE_GAP);
                            inline_label(ui, "Reach").on_hover_text(REACH_HELP);
                            reach_value(ui, radius_reach);
                        }
                    });
                });
                if !inline {
                    field(ui, "Radius reach", false, |ui| {
                        ui.horizontal(|ui| reach_value(ui, radius_reach));
                    })
                    .on_hover_text(REACH_HELP);
                }
            },
        );
        card(
            ui,
            Some(5),
            "Output",
            "Compressed float32 GeoTIFF with NaN NoData. Existing files are never replaced.",
            |ui| {
                field(ui, "Output GeoTIFF", true, |ui| {
                    self.path_field(ui, PathField::Output, "result.tif", can_browse);
                });
            },
        );
    }

    fn advanced_tab(&mut self, ui: &mut egui::Ui) {
        let p = theme::palette(ui.ctx());
        let max_level = 1usize << self.level_count.saturating_sub(1);
        let preview = if self.tiled {
            self.tile_preview()
        } else {
            Err(String::new())
        };
        self.crossing_card(ui, &p);
        card(
            ui,
            None,
            "Tiled processing",
            "Analyse a raster too large for memory in balanced tiles, one at a time.",
            |ui| {
                field(ui, "Processing", false, |ui| {
                    segmented(
                        ui,
                        &mut self.tiled,
                        &[(false, "Whole raster"), (true, "Tiles")],
                        &[
                            "Analyse the whole raster at once",
                            "Analyse balanced tiles one at a time to lower peak memory",
                        ],
                        FORM_SEGMENTS,
                    );
                });
                if !self.tiled {
                    note(
                        ui,
                        "Validate inputs estimates the memory a run needs and suggests tiles when it may not fit.",
                        p.muted,
                    );
                    return;
                }
                field(ui, "Tile layout", false, |ui| {
                    ui.horizontal(|ui| {
                        number(
                            ui,
                            egui::DragValue::new(&mut self.tile_rows).range(1..=MAX_TILES),
                        )
                        .on_hover_text("Rows of tiles");
                        unit(ui, "rows ×");
                        number(
                            ui,
                            egui::DragValue::new(&mut self.tile_cols).range(1..=MAX_TILES),
                        )
                        .on_hover_text("Tiles in each row");
                        unit(ui, "columns");
                        ui.add_space(INLINE_GAP);
                        let count = self.tile_rows * self.tile_cols;
                        value_chip(
                            ui,
                            &format!("{count} {}", if count == 1 { "tile" } else { "tiles" }),
                        );
                    });
                });
                field(ui, "Context per tile", false, |ui| {
                    ui.horizontal(|ui| match &preview {
                        Ok(preview) => {
                            let km = km_range(preview.context_km);
                            let help = if preview.crossing_px > 0 {
                                format!(
                                    "{CONTEXT_HELP} {} of these cells are for the NoData crossing.",
                                    preview.crossing_px
                                )
                            } else {
                                CONTEXT_HELP.to_owned()
                            };
                            value_chip(ui, &format!("{} cells · {km} km", preview.context_px))
                                .on_hover_text(help);
                        }
                        Err(_) => {
                            unit(ui, "—").on_hover_text(
                                "Choose a habitat raster to see the context each tile reads.",
                            );
                        }
                    });
                });
                match &preview {
                    Ok(_) if self.crossing_mode == Some(CrossingMode::Landmass) => note(
                        ui,
                        "In tiles, landmass crossing treats land joined only outside a tile's context as separate landmasses, so results near such land can differ from a whole-raster run.",
                        p.warning,
                    ),
                    Ok(preview) if preview.read_ratio > HIGH_READ_RATIO => note(
                        ui,
                        &format!(
                            "Tiles read about {:.1} times the cells they compute because of their context; fewer, larger tiles read less.",
                            preview.read_ratio
                        ),
                        p.warning,
                    ),
                    Err(error) if !error.is_empty() => note(ui, error, p.danger),
                    _ => {}
                }
                note(
                    ui,
                    &format!(
                        "Tile edges fall on the {max_level}-cell grid of the coarsest level and are balanced by valid habitat cells. Each finished row of tiles is written to the output, and results match a whole-raster run to float32 precision."
                    ),
                    p.muted,
                );
            },
        );
        card(
            ui,
            None,
            "Input scaling",
            "Divide raster values to bring them into [0, 1].",
            |ui| {
                field(ui, "Habitat condition", false, |ui| {
                    scale_input(ui, &mut self.habitat_scale);
                });
                field(ui, "Resistance", false, |ui| {
                    scale_input(ui, &mut self.resistance_scale);
                });
                if self.indicator == Indicator::Parc {
                    let polygons = self.protected_areas_are_polygons();
                    field(ui, "Protected-area proportion", false, |ui| {
                        ui.add_enabled_ui(!polygons, |ui| {
                            scale_input(ui, &mut self.protected_areas_scale);
                        })
                        .response
                        .on_disabled_hover_text(
                            "Polygon coverage is a proportion already, so it is not scaled.",
                        );
                    });
                }
                note(
                    ui,
                    "Use 100 for percentages or 255 for 8-bit rasters. After scaling, habitat and protected areas must be in [0, 1]. Negative resistance stops the run. Values above 1 cost as much as 1.",
                    p.muted,
                );
            },
        );
        card(
            ui,
            None,
            "Run log",
            "A text record of the settings behind each output.",
            |ui| {
                field(ui, "Run log", false, |ui| {
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut self.save_log, "Save run log")
                            .on_hover_text("Write a .toml file beside each output");
                        if self.save_log {
                            let output = self.output.trim();
                            let output = if output.is_empty() {
                                "result.tif"
                            } else {
                                output
                            };
                            if let Some(name) = log_path(Path::new(output)).file_name() {
                                unit(ui, &format!("as {}", composed(&name.to_string_lossy())));
                            }
                        }
                    });
                });
                note(
                    ui,
                    "The log records the indicator, settings, inputs and output of a finished run. Drop a run log anywhere on this window to restore its settings and the inputs that still exist; logs written by the connectivity R and Python packages restore too.",
                    p.muted,
                );
            },
        );
    }

    /// How paths cross NoData cells of the habitat raster, with the eco-connectivity Python
    /// package's options and defaults.
    fn crossing_card(&mut self, ui: &mut egui::Ui, p: &Palette) {
        card(
            ui,
            None,
            "NoData crossing",
            "How paths cross NoData gaps in the habitat raster, such as sea, lakes and rivers.",
            |ui| {
                field(ui, "Crossing", false, |ui| {
                    ui.horizontal(|ui| {
                        segmented(
                            ui,
                            &mut self.crossing_mode,
                            &CROSSING_MODES,
                            &CROSSING_TOOLTIPS,
                            FORM_SEGMENTS,
                        );
                        ui.add_space(INLINE_GAP);
                        let defaults = self.crossing() == Some(DEFAULT_CROSSING);
                        let reset = side_button(ui, !defaults, "Defaults").on_hover_text(format!(
                            "Strict, {} km and a cost of {}, as in the eco-connectivity Python package 3.0",
                            DEFAULT_CROSSING.width, DEFAULT_CROSSING.cost
                        ));
                        if reset.clicked() {
                            self.crossing_mode = Some(DEFAULT_CROSSING.mode);
                            self.crossing_width = DEFAULT_CROSSING.width;
                            self.crossing_cost = DEFAULT_CROSSING.cost;
                        }
                    });
                });
                let legacy = self.crossing_mode.is_none();
                let ignored = "Ignored by the legacy handling.";
                field(ui, "Widest gap", false, |ui| {
                    ui.add_enabled_ui(!legacy, |ui| {
                        ui.horizontal(|ui| {
                            number(
                                ui,
                                egui::DragValue::new(&mut self.crossing_width)
                                    .speed(0.05)
                                    .range(0.0..=f32::MAX)
                                    .max_decimals(3)
                                    .update_while_editing(false),
                            )
                            .on_hover_text(CROSSING_WIDTH_HELP);
                            unit(ui, "km");
                        });
                    })
                    .response
                    .on_disabled_hover_text(ignored);
                });
                field(ui, "Crossing cost", false, |ui| {
                    ui.add_enabled_ui(!legacy && self.crossing_width > 0.0, |ui| {
                        ui.horizontal(|ui| {
                            number(
                                ui,
                                egui::DragValue::new(&mut self.crossing_cost)
                                    .speed(0.1)
                                    .range(1.0..=f32::MAX)
                                    .max_decimals(3)
                                    .update_while_editing(false),
                            )
                            .on_hover_text(CROSSING_COST_HELP);
                            unit(ui, "× intact land");
                        });
                    })
                    .response
                    .on_disabled_hover_text(if legacy {
                        ignored
                    } else {
                        "No gap is crossed at a width of 0, so the cost has no effect."
                    });
                });
                let text = if legacy {
                    "The legacy handling of Eco-Connectivity 0.1 and the Python package 2.x: the finest level never crosses NoData, but coarser levels link land on both sides of gaps narrower than about twice their cell size, at no cost. Results still differ slightly from those versions, whose path lengths were rounded."
                } else {
                    "NoData in gaps up to the widest gap is crossed at the crossing cost and carries no habitat, protected area or climate; wider gaps are never crossed. The defaults, strict with 1 km and a cost of 4, are those of the eco-connectivity Python package 3.0: pragmatic choices, not calibrated ecological thresholds, so suit them to the species, resolution and timescale."
                };
                note(ui, text, p.muted);
            },
        );
    }
}

impl eframe::App for Studio {
    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        eframe::set_value(storage, APPEARANCE_KEY, &self.appearance);
    }

    /// Inputs, settings and tabs start from their defaults in each session.
    fn persist_egui_memory(&self) -> bool {
        false
    }

    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.poll_job();
        self.poll_dialog();
        // A run log dropped anywhere restores its settings; GeoTIFFs go to the box they land on
        let dropped_log = ctx.input(|i| {
            i.raw
                .dropped_files
                .iter()
                .filter_map(|file| file.path.clone())
                .find(|path| is_run_log(path))
        });
        if let Some(path) = dropped_log {
            self.restore_log(&path);
        }
        let radius_reach = self.radius_reach_label();
        if self.running.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_millis(150));
        }
        // No pointer events arrive while files are dragged in, so redraw to follow the pointer
        if ctx.input(|i| !i.raw.hovered_files.is_empty()) {
            ctx.request_repaint();
        }
        let p = theme::palette(ctx);
        egui::TopBottomPanel::top("header")
            .frame(
                egui::Frame::new()
                    .fill(p.chrome)
                    .inner_margin(Margin::symmetric(0, 9)),
            )
            .show(ctx, |ui| self.header(ui, &p));
        egui::TopBottomPanel::bottom("actions")
            .frame(
                egui::Frame::new()
                    .fill(p.chrome)
                    .inner_margin(Margin::symmetric(0, 9)),
            )
            .show(ctx, |ui| self.action_bar(ui, &p));
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(p.canvas))
            .show(ctx, |ui| {
                egui::ScrollArea::vertical()
                    .auto_shrink([false; 2])
                    .show(ui, |ui| {
                        ui.add_space(14.0);
                        centered(ui, |ui| {
                            ui.spacing_mut().item_spacing.y = CARD_GAP;
                            match self.tab {
                                Tab::Analysis => self.analysis_tab(ui, &radius_reach),
                                Tab::Advanced => self.advanced_tab(ui),
                                Tab::Guide => guide::show(ui),
                            }
                        });
                        ui.add_space(12.0);
                    });
            });
        let log_hovered = ctx.input(|i| {
            i.raw
                .hovered_files
                .iter()
                .any(|file| file.path.as_deref().is_some_and(is_run_log))
        });
        if log_hovered {
            log_drop_overlay(ctx, &p);
        }
    }
}
