//! The system pointer's position. winit reports no pointer movement while files are
//! dragged in from another application, so egui cannot tell where they are dropped.

use eframe::egui::{Pos2, pos2};

/// The pointer's position on screen in physical pixels, the units of winit's window
/// positions; `None` where it cannot be read.
#[cfg(target_os = "macos")]
pub fn screen_position(native_pixels_per_point: f32) -> Option<Pos2> {
    use std::ffi::c_void;

    #[repr(C)]
    struct CGPoint {
        x: f64,
        y: f64,
    }
    #[link(name = "CoreGraphics", kind = "framework")]
    unsafe extern "C" {
        fn CGEventCreate(source: *const c_void) -> *const c_void;
        fn CGEventGetLocation(event: *const c_void) -> CGPoint;
    }
    #[link(name = "CoreFoundation", kind = "framework")]
    unsafe extern "C" {
        fn CFRelease(object: *const c_void);
    }
    // SAFETY: an event created without a source carries the current pointer location,
    // in points from the top left of the main display, and is released once read.
    let location = unsafe {
        let event = CGEventCreate(std::ptr::null());
        if event.is_null() {
            return None;
        }
        let location = CGEventGetLocation(event);
        CFRelease(event);
        location
    };
    Some(pos2(location.x as f32, location.y as f32) * native_pixels_per_point)
}

#[cfg(windows)]
pub fn screen_position(_native_pixels_per_point: f32) -> Option<Pos2> {
    #[repr(C)]
    struct Point {
        x: i32,
        y: i32,
    }
    #[link(name = "user32")]
    unsafe extern "system" {
        fn GetCursorPos(point: *mut Point) -> i32;
    }
    let mut point = Point { x: 0, y: 0 };
    // SAFETY: GetCursorPos only writes the point it is given. winit makes the process
    // DPI aware, so the position is in physical pixels.
    let found = unsafe { GetCursorPos(&mut point) } != 0;
    found.then(|| pos2(point.x as f32, point.y as f32))
}

#[cfg(not(any(target_os = "macos", windows)))]
pub fn screen_position(_native_pixels_per_point: f32) -> Option<Pos2> {
    None
}
