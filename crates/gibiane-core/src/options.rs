//! State of the `OPTI` directive.

use crate::{ElemKind, Space};

/// Format `SORT` writes without a format word (`OPTI SORT 'VTK' 'file'`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SortFormat {
    Vtk,
    Exce,
    Avs,
    Gibi,
    Med,
}

impl SortFormat {
    pub const ALL: [Self; 5] = [Self::Vtk, Self::Exce, Self::Avs, Self::Gibi, Self::Med];

    pub fn name(self) -> &'static str {
        match self {
            Self::Vtk => "VTK",
            Self::Exce => "EXCE",
            Self::Avs => "AVS",
            Self::Gibi => "GIBI",
            Self::Med => "MED",
        }
    }
}

/// What `TRAC` and `DESS` write (`OPTI TRAC`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlotDevice {
    Svg,
    PostScript,
    /// Raster, without text.
    Png,
}

impl PlotDevice {
    pub fn name(self) -> &'static str {
        match self {
            Self::Svg => "SVG",
            Self::PostScript => "PSC",
            Self::Png => "PNG",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Options {
    /// 0 until `OPTI DIME` is given, as in Cast3M.
    pub dim: usize,
    pub elem: Option<ElemKind>,
    pub space: Space,
    pub echo: i64,
    pub density: f64,
    pub color: String,
    /// `OPTI RESO ITERATIVE`: `RESO` iterates without being told to.
    pub iterative: bool,
    /// Given by `OPTI PREC`, only read by `VALE`.
    pub precision: f64,
    /// Options with no effect on this engine, kept for `VALE`.
    pub ignored: Vec<(String, String)>,
    /// Files named by `OPTI SORT`, `SAUV` and `REST`.
    pub sort_file: Option<String>,
    pub sort_format: Option<SortFormat>,
    pub save_file: Option<String>,
    pub restore_file: Option<String>,
    /// File named by `OPTI ACQU`, read by `ACQU` and `LIRE`.
    pub acqu_file: Option<String>,
    /// File named by `OPTI LECT`, read by `LIRE` without a file name.
    pub lect_file: Option<String>,
    /// Without a device `TRAC` and `DESS` do nothing.
    pub plot_device: Option<PlotDevice>,
    /// File named by `OPTI TRAC 'file'` or `OPTI FTRA`.
    pub plot_file: Option<String>,
    pub plots: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            dim: 0,
            elem: None,
            space: Space::PlaneStrain,
            echo: 1,
            density: 0.0,
            color: "DEFA".into(),
            iterative: false,
            precision: f64::EPSILON,
            ignored: Vec::new(),
            sort_file: None,
            sort_format: None,
            save_file: None,
            restore_file: None,
            acqu_file: None,
            lect_file: None,
            plot_device: None,
            plot_file: None,
            plots: 0,
        }
    }
}

impl Options {
    /// Changing the dimension also resets the calculation mode.
    pub fn set_dim(&mut self, dim: usize) {
        self.dim = dim;
        self.space = match dim {
            1 => Space::Line,
            2 => Space::PlaneStrain,
            _ => Space::Solid,
        };
    }
}
