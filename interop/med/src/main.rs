//! The `gibiane` command, with MED files.

fn main() -> std::process::ExitCode {
    gibiane_interp::med::install(&gibiane_med::Hdf5);
    gibiane_cli::main()
}
