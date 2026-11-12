/// Windows takes an executable's icon and name in Explorer, the taskbar, Task Manager and
/// shortcuts from resources embedded in it; other systems take them from the installed bundle.
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=packaging/icons/icon.ico");
    println!("cargo:rerun-if-changed=Cargo.lock");
    // Run logs name the engine version, which the lock file pins
    println!(
        "cargo:rustc-env=CONNECTIVITY_CORE_VERSION={}",
        locked_version("connectivity-core").unwrap_or_else(|| "unknown".into())
    );
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        winresource::WindowsResource::new()
            .set_icon("packaging/icons/icon.ico")
            .set("ProductName", "Eco-Connectivity Studio")
            .set("FileDescription", "Eco-Connectivity Studio")
            .compile()
            .expect("could not embed the Windows icon and version information");
    }
}

/// The version of `package` in the lock file, when there is one.
fn locked_version(package: &str) -> Option<String> {
    let lock = std::fs::read_to_string("Cargo.lock").ok()?;
    let name = format!("name = \"{package}\"");
    lock.split("[[package]]").find_map(|block| {
        let mut lines = block.lines().map(str::trim);
        lines.any(|line| line == name).then_some(())?;
        lines
            .find_map(|line| line.strip_prefix("version = \""))
            .and_then(|rest| rest.strip_suffix('"'))
            .map(str::to_owned)
    })
}
