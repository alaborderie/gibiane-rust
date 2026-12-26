//! `COMP`: the constitutive laws alone, between two states.

use super::fem::Out;
use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{Error, Value};
use gibiane_fem as gf;
use std::rc::Rc;

/// `CHE1 = COMP MOD1 CHE2 CHE3`: the state at the end of a step, from the one at its
/// start `CHE2` and the strains, material, temperature and time at its end `CHE3`.
pub fn integrate(_: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let fields = args.elem_fields();
    let [before, after] = fields.as_slice() else {
        return Err(Error::operand(format!(
            "COMP attend deux MCHAML, l'etat initial puis l'etat final, pas {}",
            fields.len()
        )));
    };
    Ok(vec![Value::ElemField(Rc::new(gf::integrate(&model, before, after)?))])
}
