//! MED files over the HDF5 library. `docs/med.md` gives the layout and where it
//! comes from.

mod read;
mod write;

use gibiane_core::ElemKind;
use gibiane_interp::med::{Codec, Document};

/// Name of the only computing step of a mesh that does not change.
const MESH_STEP: &str = "-0000000000000000001-0000000000000000001";
const NO_PROFILE: &str = "MED_NO_PROFILE_INTERNAL";

/// Width of component and coordinate names.
const NAME: usize = 16;
/// Width of group names.
const GROUP_NAME: usize = 80;
/// `MED_FLOAT64`.
const FLOAT64: i64 = 6;

/// MED name and number of each geometric type.
const KINDS: [(ElemKind, &str, i32); 13] = [
    (ElemKind::Poi1, "PO1", 1),
    (ElemKind::Seg2, "SE2", 102),
    (ElemKind::Seg3, "SE3", 103),
    (ElemKind::Tri3, "TR3", 203),
    (ElemKind::Tri6, "TR6", 206),
    (ElemKind::Qua4, "QU4", 204),
    (ElemKind::Qua8, "QU8", 208),
    (ElemKind::Tet4, "TE4", 304),
    (ElemKind::Pyr5, "PY5", 305),
    (ElemKind::Pri6, "PE6", 306),
    (ElemKind::Cub8, "HE8", 308),
    (ElemKind::Te10, "T10", 310),
    (ElemKind::Cu20, "H20", 320),
];

/// The codec to give to [`gibiane_interp::med::install`].
pub struct Hdf5;

impl Codec for Hdf5 {
    fn write(&self, path: &str, document: &Document) -> Result<(), String> {
        write::write(path, document)
    }

    fn read(&self, path: &str) -> Result<Document, String> {
        read::read(path)
    }
}
