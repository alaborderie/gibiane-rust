//! `IMPE`, the operator of the linear harmonic response. The system it builds is
//! solved by `RESO`; see `gibiane_fem::impedance` for the conventions.

use super::fem::matrix_value;
use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{Error, Result, Value};
use gibiane_fem::{self as gf, Part};

/// `IMPE K|M|C (OMEGA) 'RAIDEUR'|'MASSE'|'AMORTISSEMENT'`, `OMEGA` in rad/s,
/// 1 by default.
pub fn impedance(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    if args.keyword(&["QUEL", "FLAM"]).is_some() {
        return Err(Error::unsupported("IMPE QUELCONQUE ou FLAM"));
    }
    let part = match args.keyword(&["RAID", "MASS", "AMOR"]) {
        Some("RAID") => Part::Stiffness,
        Some("MASS") => Part::Mass,
        Some(_) => Part::Damping,
        None => return Err(args.missing("MOT (RAIDEUR, MASSE, AMORTISSEMENT)")),
    };
    let matrix = args.need_stiffness()?;
    if args.stiffness().is_some() {
        return Err(Error::unsupported("IMPE de deux RIGIDITE (couplage de modes de Fourier)"));
    }
    let omega = args.real().unwrap_or(1.0);
    matrix_value(gf::impedance(&mut it.nodes, &matrix, part, omega)?)
}
