// TEMPORARY development hook for screenshots; remove before finishing.
use super::*;

pub fn hook(studio: &mut Studio, ctx: &egui::Context) {
    let Ok(out) = std::env::var("ECO_SHOT") else {
        return;
    };
    let frame = ctx.cumulative_frame_nr();
    if frame == 1 {
        match std::env::var("ECO_SHOT_INDICATOR").as_deref() {
            Ok("parc") => studio.indicator = Indicator::Parc,
            Ok("beri") => studio.indicator = Indicator::Beri,
            _ => {}
        }
        if std::env::var("ECO_SHOT_TAB").as_deref() == Ok("advanced") {
            studio.tab = Tab::Advanced;
        }
        if let Ok(h) = std::env::var("ECO_SHOT_HABITAT") {
            studio.habitat = h;
        }
        if let Ok(size) = std::env::var("ECO_SHOT_SIZE") {
            let mut it = size.split('x').map(|s| s.parse::<f32>().unwrap());
            let (w, h) = (it.next().unwrap(), it.next().unwrap());
            ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(egui::vec2(w, h)));
        }
        if let Ok(t) = std::env::var("ECO_SHOT_THEME") {
            ctx.set_theme(if t == "light" { egui::Theme::Light } else { egui::Theme::Dark });
        }
    }
    if frame == 30 {
        ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
    }
    ctx.request_repaint();
    let image = ctx.input(|i| {
        i.raw.events.iter().find_map(|e| match e {
            egui::Event::Screenshot { image, .. } => Some(image.clone()),
            _ => None,
        })
    });
    if let Some(image) = image {
        let [w, h] = image.size;
        let mut bytes = Vec::with_capacity(54 + w * h * 4);
        let file_size = (54 + w * h * 4) as u32;
        bytes.extend_from_slice(b"BM");
        bytes.extend_from_slice(&file_size.to_le_bytes());
        bytes.extend_from_slice(&[0; 4]);
        bytes.extend_from_slice(&54u32.to_le_bytes());
        bytes.extend_from_slice(&40u32.to_le_bytes());
        bytes.extend_from_slice(&(w as i32).to_le_bytes());
        bytes.extend_from_slice(&(-(h as i32)).to_le_bytes());
        bytes.extend_from_slice(&1u16.to_le_bytes());
        bytes.extend_from_slice(&32u16.to_le_bytes());
        bytes.extend_from_slice(&[0; 24]);
        for p in &image.pixels {
            bytes.extend_from_slice(&[p.b(), p.g(), p.r(), 255]);
        }
        std::fs::write(out, bytes).unwrap();
        std::process::exit(0);
    }
}
