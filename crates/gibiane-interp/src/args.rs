//! Operands of one operator call.
//!
//! Like Cast3M, an operator picks its operands by type, not by position: it
//! takes the first one of the type it needs, wherever it stands around the
//! operator name.

use gibiane_core::{
    Arrows, ElemField, Error, Evolution, Load, Mesh, Model, NodeField, NodeId, Real, Result, Stiffness,
    Table, Value,
};
use std::cell::RefCell;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Origin {
    /// Written in the instruction: a word may still name an operator.
    Source,
    /// Bare name that holds no value; it reads as the word itself.
    Unset,
    /// `+`, `*`, `<`...
    Symbol,
    /// Parenthesised value; never read as an operator name.
    Computed,
    /// Result of the call of that number; never read as an operator name.
    Result(u64),
}

#[derive(Clone, Debug)]
pub struct Item {
    pub value: Value,
    pub origin: Origin,
}

impl Item {
    pub fn computed(value: Value) -> Self {
        Self { value, origin: Origin::Computed }
    }

    pub fn is_symbol(&self, symbol: &str) -> bool {
        self.origin == Origin::Symbol && matches!(&self.value, Value::Word(w) if &**w == symbol)
    }

    pub fn as_word(&self) -> Option<&str> {
        match &self.value {
            Value::Word(w) if self.origin != Origin::Symbol => Some(w),
            _ => None,
        }
    }

    pub fn describe(&self) -> String {
        match (&self.value, self.origin) {
            (Value::Word(w), Origin::Unset) => format!("{w} (nom non defini)"),
            (Value::Word(w), Origin::Symbol) => format!("symbole {w}"),
            (Value::Word(w), _) => format!("MOT '{w}'"),
            (Value::Int(v), _) => format!("ENTIER {v}"),
            (Value::Real(v), _) => format!("FLOTTANT {}", v.value()),
            (v, _) => v.type_name().to_owned(),
        }
    }
}

/// First four letters, the significant part of a keyword.
pub fn short(word: &str) -> String {
    word.trim_end().chars().take(4).collect::<String>().trim_end().to_uppercase()
}

#[derive(Debug, Default)]
pub struct Args {
    pub items: Vec<Item>,
    /// How many items stood before the operator.
    pub split: usize,
}

macro_rules! typed {
    ($($take:ident $need:ident $variant:ident $name:literal $ty:ty;)*) => {$(
        pub fn $take(&mut self) -> Option<$ty> {
            let at = self.items.iter().position(|i| matches!(i.value, Value::$variant(_)))?;
            match self.remove(at).value {
                Value::$variant(v) => Some(v),
                _ => None,
            }
        }

        #[allow(dead_code)]
        pub fn $need(&mut self) -> Result<$ty> {
            self.$take().ok_or_else(|| self.missing($name))
        }
    )*};
}

impl Args {
    typed! {
        int need_int Int "ENTIER" i64;
        logical need_logical Bool "LOGIQUE" bool;
        point need_point Point "POINT" NodeId;
        mesh need_mesh Mesh "MAILLAGE" Rc<Mesh>;
        reals need_reals Reals "LISTREEL" Rc<Vec<f64>>;
        ints need_ints Ints "LISTENTI" Rc<Vec<i64>>;
        words need_words Words "LISTMOTS" Rc<Vec<String>>;
        node_field need_node_field NodeField "CHPOINT" Rc<NodeField>;
        node_fields need_node_fields NodeFields "LISTCHPO" Rc<Vec<NodeField>>;
        elem_field need_elem_field ElemField "MCHAML" Rc<ElemField>;
        model need_model Model "MMODEL" Rc<Model>;
        stiffness need_stiffness Stiffness "RIGIDITE" Rc<Stiffness>;
        table need_table Table "TABLE" Rc<RefCell<Table>>;
        evolution need_evolution Evolution "EVOLUTIO" Rc<Evolution>;
        loading need_loading Loading "CHARGEMENT" Rc<Vec<Load>>;
        vectors need_vectors Vectors "VECTEUR" Rc<Vec<Arrows>>;
    }

    /// The missing-operand message, naming what is there instead.
    pub fn missing(&self, wanted: &str) -> Error {
        let found: Vec<String> = self.items.iter().map(Item::describe).collect();
        Error::operand(if found.is_empty() {
            format!("il manque un operande de type {wanted}")
        } else {
            format!("on attend un operande de type {wanted}, on a : {}", found.join(", "))
        })
    }

    pub fn remove(&mut self, at: usize) -> Item {
        if at < self.split {
            self.split -= 1;
        }
        self.items.remove(at)
    }

    pub fn pop(&mut self) -> Option<Item> {
        (!self.items.is_empty()).then(|| self.remove(0))
    }

    pub fn take_all(&mut self) -> Vec<Item> {
        self.split = 0;
        std::mem::take(&mut self.items)
    }

    /// First integer or real.
    pub fn real(&mut self) -> Option<f64> {
        self.number().map(Real::value)
    }

    /// First integer or real, with where it comes from.
    pub fn number(&mut self) -> Option<Real> {
        let at = self.items.iter().position(|i| exact_number(&i.value).is_some())?;
        exact_number(&self.remove(at).value)
    }

    pub fn need_real(&mut self) -> Result<f64> {
        self.real().ok_or_else(|| self.missing("FLOTTANT"))
    }

    pub fn word(&mut self) -> Option<String> {
        let at = self.items.iter().position(|i| i.as_word().is_some())?;
        self.remove(at).as_word().map(|w| w.trim_end().to_owned())
    }

    pub fn need_word(&mut self) -> Result<String> {
        self.word().ok_or_else(|| self.missing("MOT"))
    }

    /// Consumes the first keyword that belongs to `list` and returns it.
    pub fn keyword(&mut self, list: &[&'static str]) -> Option<&'static str> {
        self.keyword_at(list).map(|(at, k)| {
            self.remove(at);
            k
        })
    }

    fn keyword_at(&self, list: &[&'static str]) -> Option<(usize, &'static str)> {
        self.items.iter().enumerate().find_map(|(i, item)| {
            let word = short(item.as_word()?);
            list.iter().find(|k| **k == word).map(|k| (i, *k))
        })
    }

    /// Consumes `keyword value` and returns the value.
    pub fn after(&mut self, keyword: &'static str) -> Result<Option<Item>> {
        let Some((at, _)) = self.keyword_at(&[keyword]) else {
            return Ok(None);
        };
        self.remove(at);
        if at < self.items.len() {
            Ok(Some(self.remove(at)))
        } else {
            Err(Error::operand(format!("il manque une valeur apres {keyword}")))
        }
    }

    pub fn real_after(&mut self, keyword: &'static str) -> Result<Option<f64>> {
        match self.after(keyword)? {
            None => Ok(None),
            Some(item) => number(&item).map(Some).ok_or_else(|| {
                Error::operand(format!("{keyword} attend un nombre, pas {}", item.describe()))
            }),
        }
    }

    /// A MAILLAGE, or a POINT read as a one-point mesh, whichever comes first.
    pub fn geometry(&mut self) -> Option<Rc<Mesh>> {
        let at = self.items.iter().position(|i| matches!(i.value, Value::Mesh(_) | Value::Point(_)))?;
        as_geometry(&self.remove(at).value)
    }

    pub fn need_geometry(&mut self) -> Result<Rc<Mesh>> {
        self.geometry().ok_or_else(|| self.missing("MAILLAGE ou POINT"))
    }

    /// Every field by element, in order.
    pub fn elem_fields(&mut self) -> Vec<Rc<ElemField>> {
        std::iter::from_fn(|| self.elem_field()).collect()
    }
}

pub fn as_geometry(value: &Value) -> Option<Rc<Mesh>> {
    match value {
        Value::Mesh(m) => Some(m.clone()),
        Value::Point(p) => Some(Rc::new(Mesh::points(vec![*p], "DEFA"))),
        _ => None,
    }
}

pub fn exact_number(value: &Value) -> Option<Real> {
    match value {
        Value::Int(v) => Some((*v).into()),
        Value::Real(v) => Some(*v),
        _ => None,
    }
}

pub fn number(item: &Item) -> Option<f64> {
    exact_number(&item.value).map(Real::value)
}
