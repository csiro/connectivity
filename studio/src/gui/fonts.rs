//! Fallback fonts from the system for scripts the bundled Roboto lacks, such
//! as Hangul, kana and Han, so file names in those scripts show as text rather
//! than empty boxes. Bundling CJK fonts would add tens of megabytes to the app.

use eframe::egui::FontData;
use std::fs::File;
use std::path::{Path, PathBuf};

/// Installed fonts to fall back on, in order, each as a name and its data.
/// Every file is memory-mapped once and kept for the life of the process, so
/// only the parts that glyphs are drawn from are read from disk.
pub fn system_fallbacks() -> Vec<(String, FontData)> {
    let mut seen = Vec::new();
    let mut fonts = Vec::new();
    for (path, index) in candidates() {
        if seen.contains(&(path.clone(), index)) {
            continue;
        }
        seen.push((path.clone(), index));
        if let Some(bytes) = map(&path)
            // egui panics on a font it cannot parse, so check each one first
            && ab_glyph::FontRef::try_from_slice_and_index(bytes, index).is_ok()
        {
            let mut data = FontData::from_static(bytes);
            data.index = index;
            fonts.push((format!("system:{}#{index}", path.display()), data));
        }
    }
    fonts
}

fn map(path: &Path) -> Option<&'static [u8]> {
    let file = File::open(path).ok()?;
    // SAFETY: system font files are not rewritten while programs run
    let mmap = unsafe { memmap2::Mmap::map(&file) }.ok()?;
    Some(&**Box::leak(Box::new(mmap)))
}

#[cfg(target_os = "macos")]
fn candidates() -> Vec<(PathBuf, u32)> {
    [
        // Korean
        "/System/Library/Fonts/AppleSDGothicNeo.ttc",
        // Japanese
        "/System/Library/Fonts/ヒラギノ角ゴシック W3.ttc",
        // Simplified and traditional Chinese
        "/System/Library/Fonts/Hiragino Sans GB.ttc",
        "/System/Library/Fonts/STHeiti Light.ttc",
        // Most other scripts
        "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
    ]
    .into_iter()
    .map(|path| (PathBuf::from(path), 0))
    .collect()
}

#[cfg(target_os = "windows")]
fn candidates() -> Vec<(PathBuf, u32)> {
    let fonts = std::env::var_os("WINDIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"C:\Windows"))
        .join("Fonts");
    [
        // Korean
        "malgun.ttf",
        // Japanese
        "YuGothR.ttc",
        "meiryo.ttc",
        // Simplified and traditional Chinese
        "msyh.ttc",
        "msjh.ttc",
        // Most other scripts
        "segoeui.ttf",
        "Nirmala.ttf",
    ]
    .into_iter()
    .map(|name| (fonts.join(name), 0))
    .collect()
}

/// Asks fontconfig for the best sans-serif font for each language.
#[cfg(not(any(target_os = "macos", target_os = "windows")))]
fn candidates() -> Vec<(PathBuf, u32)> {
    ["ko", "ja", "zh-cn", "zh-tw"]
        .into_iter()
        .filter_map(|lang| {
            let output = std::process::Command::new("fc-match")
                .args(["--format=%{file}\n%{index}", &format!("sans-serif:lang={lang}")])
                .output()
                .ok()?;
            let text = String::from_utf8(output.stdout).ok()?;
            let (file, index) = text.split_once('\n')?;
            Some((PathBuf::from(file), index.trim().parse().unwrap_or(0)))
        })
        .collect()
}
