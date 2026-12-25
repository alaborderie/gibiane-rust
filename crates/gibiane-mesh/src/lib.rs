//! Mesh construction, selection and transformation.

mod build;
mod convert;
mod envelope;
mod generate;
mod homothety;
mod join;
mod measure;
mod meridian;
mod overlap;
mod pave;
mod select;
mod sharp;
mod skin;
mod star;
mod topology;
mod transform;
mod tria;

pub use build::{
    Grading, Style, arc, arc_about, arc_through, close_or_extend, line, ruled, surface, translate_line,
};
pub use envelope::fill;
pub use generate::{
    Path, face, revolve_line, rotation, ruled_volume, sweep_surface, swept_elements, transition, triangulate,
};
pub use homothety::homothety;
pub use join::{Joined, join};
pub use measure::{Measure, Target, centroid, edge_sizes, measure, projection, simplices};
pub use pave::pave;
pub use select::{
    Surface, boundary, closest, containing, element, elements_of_color, elements_of_kind, end_points,
    lying_on, on_surface, polyline, polylines, segment_between, select_elements,
};
pub use sharp::sharp_edges;
pub use star::star;
pub use topology::{area_vector, difference, envelope, intersection, orient, signed_volume};
pub use transform::{
    change_kind, eliminate, mapped, points_of, reverse, to_faces, to_lines, to_points, transformed, unite,
    with_color,
};
pub use tria::{Tria, triangulate_contour, triangulate_points};

use gibiane_core::{Error, ErrorKind};

pub(crate) fn mesh_error(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Mesh, message)
}
