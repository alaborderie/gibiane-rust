//! Operator registry. A new operator is one function and one row.

mod arithmetic;
mod clock;
mod comp;
mod ecro;
mod empty;
mod evol_integral;
mod fem;
mod field;
mod geometry;
mod harmonic;
mod io;
mod list;
mod mesh;
mod mesh_pave;
mod mesh_tria;
mod nonlinear;
mod objects;
mod plot;
mod posi;
mod prec;
mod precont;
mod procedures;
mod random;
mod seismic;
mod spectral;
mod symt;
mod text;

use crate::args::{Args, short};
use crate::eval::Interp;
use gibiane_core::{Error, Result, Value};

type Run = fn(&mut Interp, &mut Args) -> Result<Vec<Value>>;

pub use clock::Timers;
pub use io::{Input, acquire, restore, save};

pub struct Operator {
    /// Up to four significant letters.
    pub name: &'static str,
    /// Reads the operands that touch it instead of searching by type.
    pub infix: bool,
    pub run: Run,
}

const fn op(name: &'static str, run: Run) -> Operator {
    Operator { name, infix: false, run }
}

const fn infix(name: &'static str, run: Run) -> Operator {
    Operator { name, infix: true, run }
}

const OPERATORS: &[Operator] = &[
    infix("+", arithmetic::add),
    infix("-", arithmetic::subtract),
    infix("*", arithmetic::multiply),
    infix("/", arithmetic::divide),
    infix("**", arithmetic::power),
    infix("<", arithmetic::less),
    infix(">", arithmetic::greater),
    infix("<EG", arithmetic::less_or_equal),
    infix(">EG", arithmetic::greater_or_equal),
    infix("EGA", arithmetic::equal),
    infix("NEG", arithmetic::different),
    infix("ET", arithmetic::and),
    infix("OU", arithmetic::or),
    op("NON", arithmetic::not),
    op("ABS", arithmetic::abs),
    op("SIN", arithmetic::sin),
    op("COS", arithmetic::cos),
    op("TAN", arithmetic::tan),
    op("ASIN", arithmetic::asin),
    op("ACOS", arithmetic::acos),
    op("ATG", arithmetic::atan),
    op("EXP", arithmetic::exp),
    op("LOG", arithmetic::log),
    op("SQRT", arithmetic::sqrt),
    op("ENTI", arithmetic::to_int),
    op("FLOT", arithmetic::to_real),
    op("MAXI", arithmetic::maximum),
    op("MINI", arithmetic::minimum),
    op("RESU", arithmetic::resultant),
    op("PROG", list::reals),
    op("LECT", list::ints),
    op("MOTS", list::words),
    op("SUIT", list::fields),
    op("TABL", list::table),
    op("INDE", list::indices),
    op("EXTR", list::extract),
    op("DIME", list::dimension),
    op("EXIS", list::exists),
    op("ENLE", list::remove),
    op("INSE", list::insert),
    op("REMP", list::replace),
    op("ORDO", list::sort),
    op("EVOL", list::evolution),
    op("IPOL", list::interpolate),
    op("ECRO", ecro::hardening),
    op("SOMM", list::integrate),
    op("OPTI", text::options),
    op("VALE", text::option_value),
    op("MESS", text::message),
    op("LIST", text::list),
    op("CHAI", text::concatenate),
    op("VENV", text::environment),
    op("MOT", text::word),
    op("TYPE", text::type_of),
    op("TITR", text::title),
    op("SAUT", text::skip),
    op("ERRE", text::raise),
    op("POIN", mesh::point),
    op("NOEU", mesh::node_number),
    op("DROI", mesh::line),
    op("D", mesh::line),
    op("CERC", mesh::arc),
    op("C", mesh::arc),
    op("DALL", mesh::surface),
    op("PAVE", mesh_pave::pave),
    op("REGL", mesh::ruled),
    op("TRAN", mesh::translation),
    op("VOLU", mesh::volume),
    op("COTE", mesh::side),
    op("CONT", mesh::contour),
    op("INVE", mesh::reverse),
    op("COUL", mesh::color),
    op("NBNO", mesh::node_count),
    op("NBEL", mesh::element_count),
    op("COOR", mesh::coordinates),
    op("ELEM", mesh::elements),
    op("CHAN", mesh::change),
    op("ELIM", mesh::eliminate),
    op("PLUS", mesh::translate),
    op("MOIN", mesh::translate_back),
    op("TOUR", mesh::rotate),
    op("HOMO", mesh::homothety),
    op("CER3", mesh::arc_three_points),
    op("SYMT", symt::symmetry_conditions),
    op("POSI", posi::position),
    // Mesh generation, selection and orientation.
    op("ENVE", mesh::envelope),
    op("ORIE", mesh::orient),
    op("SYME", mesh::symmetry),
    op("ROTA", mesh::revolve),
    op("DIFF", mesh::difference),
    op("INTE", mesh::intersection),
    op("SURF", mesh::triangulate),
    op("TRIA", mesh_tria::triangulate),
    op("COUT", mesh::transition),
    op("ARET", mesh::sharp_edges),
    op("DENS", mesh::density),
    op("FACE", mesh::face),
    op("RACC", mesh::join_lines),
    op("LIAI", mesh::join_surfaces),
    // Field algebra and integration.
    op("NORM", field::norm),
    op("PSCA", field::scalar_product),
    op("PVEC", field::vector_product),
    op("INTG", field::integrate),
    op("PROI", field::project),
    // Loads, pictures and point clouds.
    op("CHAR", objects::loading),
    op("TIRE", objects::sample),
    op("DEFO", objects::deformed),
    op("VECT", objects::arrows),
    op("NUAG", objects::cloud),
    // Files and graphics.
    op("SORT", io::output),
    op("TRAC", plot::draw),
    op("DESS", plot::graph),
    op("TEMP", clock::time),
    // Wave 3B: fields, geometry, files and standard procedures.
    op("MASQ", field::mask),
    op("COLI", field::combination),
    op("DIV", field::divergence),
    op("BARY", mesh::barycentre),
    op("PROJ", mesh::project_geometry),
    op("DEDU", mesh::deduce),
    op("ACQU", io::acquire_misused),
    op("LIRE", io::read_table),
    op("@EXCEL1", procedures::excel),
    op("EXTR_RESU", procedures::extract_results),
    op("CHARTHER", procedures::thermal_loading),
    op("DECONV", seismic::deconvolution),
    op("G_THETA", procedures::energy_release),
    // Engine extension: Cast3M 2026 has no `PRECONT` notice.
    op("PRECONT", precont::prestress),
    op("PREC", prec::prestress_losses),
    op("MODE", fem::model),
    op("MATE", fem::material),
    op("CARA", fem::material),
    op("RIGI", fem::stiffness),
    op("COND", fem::conductivity),
    op("SORE", fem::soret),
    op("CAPA", fem::capacity),
    op("CONV", fem::convection),
    op("MASS", fem::mass),
    op("AMOR", fem::damping),
    op("VIBR", fem::vibration),
    op("BLOQ", fem::block),
    op("RELA", fem::relation),
    op("DEPI", fem::impose),
    op("FORC", fem::force),
    op("MOME", fem::moment),
    op("FLUX", fem::flux),
    op("SOUR", fem::source),
    op("RESO", fem::solve),
    op("IMPE", harmonic::impedance),
    op("REAC", fem::reactions),
    op("SIGM", fem::stress),
    op("EPSI", fem::strain),
    op("GRAD", fem::gradient),
    op("EPTH", fem::thermal_strain),
    op("THET", fem::thermal_stress),
    op("ELAS", fem::hooke_law),
    op("COMP", comp::integrate),
    op("BSIG", fem::internal_forces),
    op("PRES", nonlinear::pressure),
    op("VMIS", nonlinear::von_mises),
    op("PRIN", nonlinear::principal),
    op("DIAG", nonlinear::diagonal),
    op("DIAGNEG", nonlinear::negative_eigenvalues),
    op("POD", spectral::pod),
    op("SPO", seismic::spectrum),
    op("LUMP", nonlinear::lumped),
    op("HOOK", nonlinear::hooke_matrix),
    op("KTAN", nonlinear::tangent_stiffness),
    op("KSIG", nonlinear::geometric_stiffness),
    op("ZERO", nonlinear::zero),
    op("XTX", nonlinear::scalar_square),
    op("XTY", nonlinear::scalar_product),
    op("RAYO", nonlinear::radiation),
    op("KRES", nonlinear::krylov),
    op("PASA", nonlinear::pasapas),
    op("DYNE", nonlinear::dyne),
    op("DYN_NL", nonlinear::dyn_nl),
    op("MANU", field::manual),
    op("EXCO", field::component),
    op("NOMC", field::rename),
    op("REDU", field::restrict),
    // Wave 13-A: laws applied to fields, empty objects, random values and the
    // coordinates that every object shares.
    op("VARI", field::vary),
    op("VIDE", empty::empty),
    op("BRUI", random::noise),
    op("MESU", geometry::measure),
    op("DEPL", geometry::displace),
    op("FORM", geometry::configuration),
    op("TASS", geometry::compact),
];

/// Real Cast3M operators this engine lacks. Naming them gives a clear refusal
/// instead of a confusing operand error.
const MISSING: &[&str] = &["ACCR", "CAPI", "ELFE", "FILT", "INCL"];

/// Cast3M 2026 names whose first four letters are those of an unrelated operator
/// above. `CONTINU` is not `CONT`: without this list it would run as such.
/// Reviewed against the notices, see `inventory/notices-2026`.
const COLLISIONS: &[&str] = &[
    "CHANOLII", "CHANUOBJ", "CHANVCOM", "CHANVESP", "CHANVSOS", "CONDENS", "CONTINU", "CONTSEG3", "CONVT",
    "DEDUADAP", "DEFO_IMP", "DIFFANIS", "KRESP", "LIREFLOT", "NORMALIM", "ORDOVIBC", "POINTCYL", "POINTSPH",
    "PROJGRIL", "RESO_ASY", "ROTA_IMP", "TABLO2D", "TABLO3D", "TRAC3D", "TRAC3D_2", "TRACHIS", "TRACHIT",
    "TRACMECA", "TRACPART", "TRACTUFI", "TRANGEOL", "TRANSFER", "TRANSGEN", "TRANSIT0", "TRANSIT1",
    "TRANSIT2", "TRANSIT3", "TRANSLIN", "TRANSNON", "VARIHC", "VARIHCSU",
];

pub const UNAVAILABLE: Operator =
    op("NON DISPONIBLE", |_, _| Err(Error::unsupported("operateur Cast3M non disponible dans ce moteur")));

/// The operator a word stands for: four significant letters, upper case, one
/// word. Names of [`COLLISIONS`] are only themselves.
pub fn find(word: &str) -> Option<&'static Operator> {
    let word = word.trim_end();
    if word.is_empty() || word.contains(char::is_whitespace) || word != word.to_uppercase() {
        return None;
    }
    let symbol = OPERATORS.iter().find(|o| o.name == word);
    if symbol.is_some() {
        return symbol;
    }
    if COLLISIONS.contains(&word) {
        return Some(&UNAVAILABLE);
    }
    let name = short(word);
    // `PREC` is exact only: it must not take `PRECISION`.
    if name.chars().count() < 4 || name == "PREC" {
        return None;
    }
    if let Some(found) = OPERATORS.iter().find(|o| o.name == name) {
        return Some(found);
    }
    MISSING.contains(&name.as_str()).then_some(&UNAVAILABLE)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colliding_names_reach_no_operator() {
        for name in COLLISIONS {
            assert_eq!(find(name).map(|o| o.name), Some(UNAVAILABLE.name), "{name}");
            // The list only holds names that need it.
            assert!(OPERATORS.iter().any(|o| o.name == short(name)), "{name}");
            assert!(OPERATORS.iter().all(|o| o.name != *name), "{name}");
        }
    }

    #[test]
    fn four_letters_still_name_an_operator() {
        for (word, name) in [
            ("CONTOUR", "CONT"),
            ("CONT", "CONT"),
            ("TRANSLATION", "TRAN"),
            ("TRAN", "TRAN"),
            ("DROIT", "DROI"),
            ("TABLE", "TABL"),
            ("LIRE", "LIRE"),
            ("TRACER", "TRAC"),
            ("RESOUD", "RESO"),
            ("PASAPAS", "PASA"),
            ("ELIMINATION", "ELIM"),
            ("ERREUR", "ERRE"),
            ("ARETE", "ARET"),
            ("COUTURE", "COUT"),
            ("SUITE", "SUIT"),
            ("DIAG", "DIAG"),
            ("DIAGONAL", "DIAG"),
            ("DIAGNEG", "DIAGNEG"),
            ("VARI", "VARI"),
            ("VIDE", "VIDE"),
            ("BRUIT", "BRUI"),
            ("MESURE", "MESU"),
            ("DEPLACER", "DEPL"),
            ("FORME", "FORM"),
            ("TASSER", "TASS"),
        ] {
            assert_eq!(find(word).map(|o| o.name), Some(name), "{word}");
        }
        assert!(find("PRECISION").is_none());
    }
}
