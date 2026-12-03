use eframe::egui::{self, Color32, FontFamily, FontId, Shadow, Stroke, TextStyle, Theme};
use std::sync::Arc;

const MEDIUM_FAMILY: &str = "Roboto Medium";

pub const CONTROL_HEIGHT: f32 = 30.0;
pub const LABEL_WIDTH: f32 = 212.0;
pub const PAGE_MARGIN: f32 = 24.0;
pub const SIDE_BUTTON_WIDTH: f32 = 96.0;

pub fn medium_font(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name(MEDIUM_FAMILY.into()))
}

fn configure_fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();
    fonts.font_data.insert(
        "Roboto Regular".into(),
        Arc::new(egui::FontData::from_static(include_bytes!(
            "../../assets/fonts/Roboto-Regular.ttf"
        ))),
    );
    fonts.font_data.insert(
        MEDIUM_FAMILY.into(),
        Arc::new(egui::FontData::from_static(include_bytes!(
            "../../assets/fonts/Roboto-Medium.ttf"
        ))),
    );
    let fallbacks = super::fonts::system_fallbacks();
    for family in [FontFamily::Proportional, FontFamily::Monospace] {
        if let Some(names) = fonts.families.get_mut(&family) {
            names.extend(fallbacks.iter().map(|(name, _)| name.clone()));
        }
    }
    for (name, data) in fallbacks {
        fonts.font_data.insert(name, Arc::new(data));
    }
    let proportional = fonts
        .families
        .get_mut(&FontFamily::Proportional)
        .expect("egui provides a proportional font family");
    proportional.insert(0, "Roboto Regular".into());
    let mut medium = proportional.clone();
    medium.insert(0, MEDIUM_FAMILY.into());
    fonts
        .families
        .insert(FontFamily::Name(MEDIUM_FAMILY.into()), medium);
    ctx.set_fonts(fonts);
}

/// Semantic colours. Neutral layers provide depth; green is reserved for
/// selection, focus and the main action.
#[derive(Clone, Copy)]
pub struct Palette {
    pub canvas: Color32,
    pub chrome: Color32,
    pub surface: Color32,
    pub inset: Color32,
    pub track: Color32,
    pub raised: Color32,
    pub field: Color32,
    pub button: Color32,
    pub hover: Color32,
    pub pressed: Color32,
    pub border: Color32,
    pub control_border: Color32,
    pub hover_border: Color32,
    pub separator: Color32,
    pub text: Color32,
    pub secondary: Color32,
    pub muted: Color32,
    pub accent: Color32,
    pub accent_hover: Color32,
    pub accent_pressed: Color32,
    pub accent_soft: Color32,
    pub accent_text: Color32,
    pub text_selection: Color32,
    pub danger: Color32,
    pub warning: Color32,
    pub shadow: Color32,
}

const LIGHT: Palette = Palette {
    canvas: Color32::from_rgb(243, 245, 247),
    chrome: Color32::from_rgb(255, 255, 255),
    surface: Color32::from_rgb(255, 255, 255),
    inset: Color32::from_rgb(248, 249, 251),
    track: Color32::from_rgb(238, 241, 244),
    raised: Color32::from_rgb(255, 255, 255),
    field: Color32::from_rgb(255, 255, 255),
    button: Color32::from_rgb(255, 255, 255),
    hover: Color32::from_rgb(242, 244, 247),
    pressed: Color32::from_rgb(231, 235, 240),
    border: Color32::from_rgb(225, 229, 234),
    control_border: Color32::from_rgb(206, 212, 220),
    hover_border: Color32::from_rgb(160, 170, 183),
    separator: Color32::from_rgb(232, 235, 239),
    text: Color32::from_rgb(23, 30, 38),
    secondary: Color32::from_rgb(66, 77, 90),
    muted: Color32::from_rgb(104, 115, 129),
    accent: Color32::from_rgb(24, 121, 78),
    accent_hover: Color32::from_rgb(19, 105, 67),
    accent_pressed: Color32::from_rgb(15, 89, 57),
    accent_soft: Color32::from_rgb(234, 246, 239),
    accent_text: Color32::from_rgb(20, 106, 68),
    text_selection: Color32::from_rgb(196, 230, 211),
    danger: Color32::from_rgb(192, 45, 32),
    warning: Color32::from_rgb(166, 98, 0),
    shadow: Color32::from_black_alpha(14),
};

const DARK: Palette = Palette {
    canvas: Color32::from_rgb(19, 21, 25),
    chrome: Color32::from_rgb(25, 28, 33),
    surface: Color32::from_rgb(29, 33, 39),
    inset: Color32::from_rgb(24, 27, 32),
    track: Color32::from_rgb(20, 23, 27),
    raised: Color32::from_rgb(50, 56, 66),
    field: Color32::from_rgb(22, 25, 30),
    button: Color32::from_rgb(37, 42, 49),
    hover: Color32::from_rgb(45, 51, 60),
    pressed: Color32::from_rgb(52, 59, 69),
    border: Color32::from_rgb(43, 48, 56),
    control_border: Color32::from_rgb(61, 68, 79),
    hover_border: Color32::from_rgb(92, 102, 116),
    separator: Color32::from_rgb(40, 45, 53),
    text: Color32::from_rgb(233, 236, 240),
    secondary: Color32::from_rgb(181, 189, 200),
    muted: Color32::from_rgb(137, 147, 160),
    accent: Color32::from_rgb(30, 132, 87),
    accent_hover: Color32::from_rgb(36, 148, 98),
    accent_pressed: Color32::from_rgb(26, 116, 77),
    accent_soft: Color32::from_rgb(27, 47, 39),
    accent_text: Color32::from_rgb(105, 208, 153),
    text_selection: Color32::from_rgb(36, 78, 58),
    danger: Color32::from_rgb(242, 116, 104),
    warning: Color32::from_rgb(232, 175, 78),
    shadow: Color32::from_black_alpha(70),
};

pub fn palette(ctx: &egui::Context) -> Palette {
    match ctx.theme() {
        Theme::Light => LIGHT,
        Theme::Dark => DARK,
    }
}

pub fn card_shadow(p: &Palette) -> Shadow {
    Shadow {
        offset: [0, 1],
        blur: 6,
        spread: 0,
        color: p.shadow,
    }
}

fn visuals(theme: Theme) -> egui::Visuals {
    let (p, mut v) = match theme {
        Theme::Light => (LIGHT, egui::Visuals::light()),
        Theme::Dark => (DARK, egui::Visuals::dark()),
    };
    v.panel_fill = p.chrome;
    v.window_fill = p.surface;
    v.window_stroke = Stroke::new(1.0_f32, p.border);
    v.window_shadow = Shadow {
        offset: [0, 6],
        blur: 20,
        spread: 0,
        color: p.shadow,
    };
    v.popup_shadow = v.window_shadow;
    v.faint_bg_color = p.inset;
    v.extreme_bg_color = p.field;
    v.text_edit_bg_color = Some(p.field);
    v.code_bg_color = p.inset;
    v.override_text_color = None;
    v.weak_text_color = Some(p.muted);
    v.selection.bg_fill = p.text_selection;
    v.selection.stroke = Stroke::new(1.0_f32, p.accent);
    v.hyperlink_color = p.accent_text;
    v.error_fg_color = p.danger;
    v.warn_fg_color = p.warning;

    let w = &mut v.widgets;
    w.noninteractive.bg_fill = p.surface;
    w.noninteractive.weak_bg_fill = p.surface;
    w.noninteractive.bg_stroke = Stroke::new(1.0_f32, p.separator);
    w.noninteractive.fg_stroke = Stroke::new(1.0_f32, p.text);
    w.inactive.bg_fill = p.field;
    w.inactive.weak_bg_fill = p.button;
    w.inactive.bg_stroke = Stroke::new(1.0_f32, p.control_border);
    w.inactive.fg_stroke = Stroke::new(1.0_f32, p.text);
    w.hovered.bg_fill = p.field;
    w.hovered.weak_bg_fill = p.hover;
    w.hovered.bg_stroke = Stroke::new(1.0_f32, p.hover_border);
    w.hovered.fg_stroke = Stroke::new(1.5_f32, p.text);
    w.active.bg_fill = p.field;
    w.active.weak_bg_fill = p.pressed;
    w.active.bg_stroke = Stroke::new(1.0_f32, p.accent);
    w.active.fg_stroke = Stroke::new(1.5_f32, p.text);
    w.open = w.hovered;
    for widget in [
        &mut w.noninteractive,
        &mut w.inactive,
        &mut w.hovered,
        &mut w.active,
        &mut w.open,
    ] {
        widget.corner_radius = 6.into();
        widget.expansion = 0.0;
    }
    v.window_corner_radius = 10.into();
    v.menu_corner_radius = 8.into();
    v.disabled_alpha = 0.45;
    v.interact_cursor = Some(egui::CursorIcon::PointingHand);
    v.collapsing_header_frame = false;
    v
}

pub fn configure(ctx: &egui::Context, preference: egui::ThemePreference) {
    configure_fonts(ctx);
    apply_preference(ctx, preference);
    ctx.set_visuals_of(Theme::Light, visuals(Theme::Light));
    ctx.set_visuals_of(Theme::Dark, visuals(Theme::Dark));
    ctx.all_styles_mut(|style| {
        style
            .text_styles
            .insert(TextStyle::Body, FontId::proportional(14.0));
        style
            .text_styles
            .insert(TextStyle::Button, medium_font(13.5));
        style
            .text_styles
            .insert(TextStyle::Small, FontId::proportional(12.0));
        style
            .text_styles
            .insert(TextStyle::Monospace, FontId::monospace(13.0));
        style
            .text_styles
            .insert(TextStyle::Heading, medium_font(17.0));
        let spacing = &mut style.spacing;
        spacing.item_spacing = egui::vec2(8.0, 8.0);
        spacing.button_padding = egui::vec2(14.0, 6.0);
        spacing.interact_size = egui::vec2(44.0, CONTROL_HEIGHT);
        spacing.combo_width = 260.0;
        spacing.icon_width = 16.0;
        spacing.icon_width_inner = 8.0;
        spacing.icon_spacing = 8.0;
        spacing.tooltip_width = 340.0;
        spacing.menu_margin = egui::Margin::same(6);
    });
}

/// Keeps the native title bar in step with the in-app theme choice.
pub fn apply_preference(ctx: &egui::Context, preference: egui::ThemePreference) {
    ctx.set_theme(preference);
    ctx.send_viewport_cmd(egui::ViewportCommand::SetTheme(match preference {
        egui::ThemePreference::System => egui::SystemTheme::SystemDefault,
        egui::ThemePreference::Light => egui::SystemTheme::Light,
        egui::ThemePreference::Dark => egui::SystemTheme::Dark,
    }));
}
