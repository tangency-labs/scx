// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! The dimensioning standard a part's PMI follows.

/// The dimensioning standard a part's PMI follows, one of the values RP 4.1 §4 (Figure 1)
/// accepts, or another a file names: a document named by its product and, for ASME, its edition.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Standard {
    /// ASME Y14.5-2009.
    Asme2009,
    /// ASME Y14.5M-1994.
    Asme1994,
    /// ISO 1101 (ISO names the document, with no edition).
    Iso1101,
    /// Another standard, as a file names it (`ASME Y14.5-2018`). RP 4.1 has no agreed text for
    /// it, so the writer writes the part without it and says so.
    Other {
        /// The document's product id.
        product: String,
        /// The id of the product's formation, where the file names one.
        edition: Option<String>,
    },
}

impl Standard {
    /// Every standard RP 4.1 §4 names.
    pub const ALL: [Self; 3] = [Self::Asme2009, Self::Asme1994, Self::Iso1101];

    /// The document's product id.
    #[must_use]
    pub fn product(&self) -> &str {
        match self {
            Self::Other { product, .. } => product,
            Self::Asme2009 | Self::Asme1994 => "ASME Y14.5",
            Self::Iso1101 => "ISO 1101",
        }
    }

    /// The edition, the id of the product's formation; ISO has none and no formation.
    #[must_use]
    pub fn edition(&self) -> Option<&str> {
        match self {
            Self::Other { edition, .. } => edition.as_deref(),
            Self::Asme2009 => Some("ASME Y14.5-2009"),
            Self::Asme1994 => Some("ASME Y14.5M-1994"),
            Self::Iso1101 => None,
        }
    }

    /// The standard RP 4.1 §4 names with a document's product and edition; an ASME edition may also be written
    /// with a colon (`ASME Y14.5:2009`, as NIST's `stc_07` does).
    pub(super) fn of(product: &str, edition: Option<&str>) -> Option<Self> {
        let edition = edition.map(|e| e.replacen(':', "-", 1));
        Self::ALL
            .into_iter()
            .find(|s| s.product() == product && s.edition() == edition.as_deref())
    }
}
