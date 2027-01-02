// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Datums: a datum feature with its letters, and what a datum system refers to.

use super::datum_modifier::DatumModifier;

/// A material modifier, on a tolerance or a datum reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Material {
    /// Ⓜ.
    Maximum,
    /// Ⓛ.
    Least,
}

/// A datum feature and the datum it establishes. A datum without a feature is in
/// [`Pmi::on_targets`](super::Pmi::on_targets).
#[derive(Clone, Debug, PartialEq)]
pub struct Datum<I> {
    /// The datum's letters (`A`, `AB`).
    pub letters: String,
    /// The items of its datum feature, at least one.
    pub items: Vec<I>,
}

/// One compartment of a datum system: one datum, or several of equal weight (a common datum
/// `A-B`, RP 4.1 §6.9.8), in order.
#[derive(Clone, Debug, PartialEq)]
pub struct Compartment {
    /// Its datums, at least one, each once.
    pub references: Vec<DatumRef>,
    /// Modifiers of the common datum as a whole. For a single datum this is empty
    /// and the modifiers are on its [`DatumRef`].
    pub modifiers: Vec<DatumModifier>,
}

impl Compartment {
    /// A compartment with no modifiers of its own.
    #[must_use]
    pub fn new(references: Vec<DatumRef>) -> Self {
        Self {
            references,
            modifiers: Vec::new(),
        }
    }
}

impl From<DatumRef> for Compartment {
    fn from(d: DatumRef) -> Self {
        Self::new(vec![d])
    }
}

/// A datum of a compartment.
#[derive(Clone, Debug, PartialEq)]
pub struct DatumRef {
    /// The letters of a datum of the same part.
    pub letters: String,
    /// Its modifiers, each once: Ⓜ or Ⓛ and the rest of RP 4.1 Table 15.
    pub modifiers: Vec<DatumModifier>,
}

impl DatumRef {
    /// A reference to the datum `letters` with no modifier.
    #[must_use]
    pub fn new(letters: impl Into<String>) -> Self {
        Self {
            letters: letters.into(),
            modifiers: Vec::new(),
        }
    }

    /// Its material modifier, the first if it has both.
    #[must_use]
    pub fn material(&self) -> Option<Material> {
        self.modifiers.iter().find_map(DatumModifier::material)
    }
}
