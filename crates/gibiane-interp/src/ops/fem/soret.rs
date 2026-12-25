use super::{Out, matrix_value};
use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::Error;
use gibiane_fem as gf;

/// `SORET MMODE1 MAT1 CHAM1 CHPO1`: the first `MCHAML` is the material, the
/// second the multiplier `K`.
pub fn soret(it: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let fields = args.elem_fields();
    let [material, factor] = fields.as_slice() else {
        return Err(Error::operand(format!(
            "SORET attend deux MCHAML, le materiau puis le multiplicateur K, on en a {}",
            fields.len()
        )));
    };
    let potential = args.need_node_field()?;
    if let [first, _, ..] = potential.comps.as_slice() {
        it.warn(format!("SORET : seule la premiere composante du potentiel, {}, est utilisee", first.0));
    }
    matrix_value(gf::soret(&it.nodes, &model, material, factor, &potential)?)
}
