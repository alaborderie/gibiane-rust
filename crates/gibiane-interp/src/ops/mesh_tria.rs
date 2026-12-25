//! `TRIA` operator.

use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{ElemKind, Error, Result, Value};
use gibiane_mesh as gm;
use std::rc::Rc;

/// `SURF = TRIA LIG1 (N1)`: the triangles inside a contour. `GEO = TRIA POIN1
/// ('CONV')`: the Delaunay triangulation of a mesh of points.
pub fn triangulate(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    if args.keyword(&["TOPO"]).is_some() {
        return Err(Error::unsupported("TRIA 'TOPO'"));
    }
    // The hull of the exact triangulation is convex: nothing left to check.
    let convex = args.keyword(&["CONV"]).is_some();
    let source = args.need_mesh()?;
    let max_nodes = args.int();
    if args.number().is_some() {
        return Err(Error::unsupported("TRIA avec une taille de maille cible (FLOTTANT)"));
    }
    if args.mesh().is_some() {
        return Err(Error::operand("TRIA : un seul maillage attendu"));
    }
    let max_nodes =
        max_nodes.map(|n| usize::try_from(n).map_err(|_| Error::value("TRIA : N1 negatif"))).transpose()?;
    let cloud = source.element_count() > 0 && source.filled().all(|z| z.kind == ElemKind::Poi1);
    let out = if cloud {
        if it.options.dim == 3 {
            return Err(Error::unsupported("TRIA d'un nuage de points en dimension 3 (TET4)"));
        }
        if max_nodes.is_some() {
            return Err(Error::operand("TRIA : pas de N1 pour un nuage de points"));
        }
        gm::triangulate_points(&mut it.nodes, &source, &it.options.color)?
    } else {
        if convex {
            return Err(Error::operand("TRIA : 'CONV' ne s'emploie qu'avec un nuage de points"));
        }
        let asked = gm::Tria {
            max_nodes,
            quadratic: it.options.elem == Some(ElemKind::Tri6),
            density: it.options.density,
            color: &it.options.color,
        };
        gm::triangulate_contour(&mut it.nodes, &source, &asked)?
    };
    Ok(vec![Value::Mesh(Rc::new(out))])
}
