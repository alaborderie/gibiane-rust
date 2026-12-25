//! Lets the binary and the tests find an HDF5 outside the system directories.

fn main() {
    println!("cargo::rerun-if-env-changed=HDF5_DIR");
    if let Ok(dir) = std::env::var("HDF5_DIR") {
        println!("cargo::rustc-link-arg=-Wl,-rpath,{dir}/lib");
    }
}
