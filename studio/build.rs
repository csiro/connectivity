/// Windows takes an executable's icon and name in Explorer, the taskbar, Task Manager and
/// shortcuts from resources embedded in it; other systems take them from the installed bundle.
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=packaging/icons/icon.ico");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        winresource::WindowsResource::new()
            .set_icon("packaging/icons/icon.ico")
            .set("ProductName", "Eco-Connectivity")
            .set("FileDescription", "Eco-Connectivity")
            .compile()
            .expect("could not embed the Windows icon and version information");
    }
}
