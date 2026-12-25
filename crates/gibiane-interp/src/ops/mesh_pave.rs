//! `PAVE` operator.

use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{Error, Result, Value};
use gibiane_mesh as gm;
use std::rc::Rc;

/// `VOL = PAVE S1 S2 S3 S4 S5 S6`: the hexahedra inside the box of three pairs of
/// opposite faces. The degree follows that of the faces, not `OPTI ELEM`.
pub fn pave(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    if it.options.dim != 3 {
        return Err(Error::value("PAVE : il faut OPTI DIME 3"));
    }
    let mut faces = Vec::with_capacity(6);
    for _ in 0..6 {
        faces.push(args.need_mesh()?);
    }
    let faces = [&*faces[0], &*faces[1], &*faces[2], &*faces[3], &*faces[4], &*faces[5]];
    let out = gm::pave(&mut it.nodes, faces, &it.options.color)?;
    Ok(vec![Value::Mesh(Rc::new(out))])
}
