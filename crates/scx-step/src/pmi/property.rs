// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The `pmi validation property` as every reader of one finds it: the counts of a part, the
//! figures of a PMI element, of an annotation and of a view, and the text a drawing states.

use scx_p21::exchange::{Exchange, Instance, Param};

/// The name every PMI validation property carries.
pub(crate) const PROPERTY: &str = "pmi validation property";

/// Most items the properties of one file have together, one shared by several once for each.
const MAX_LISTED: usize = 1_000_000;

/// The attributes of `e` if it is a PMI validation property: by its name, or by its description
/// where the name is the figure's (NIST `stc_09`).
pub(crate) fn property(e: &Instance) -> Option<&[Param]> {
    let p = e.record("PROPERTY_DEFINITION")?;
    let is = |k: usize| {
        let word = p.get(k).and_then(Param::as_str).unwrap_or("");
        word.trim().eq_ignore_ascii_case(PROPERTY)
    };
    (is(0) || is(1)).then_some(p)
}

/// What PMI validation property `#id` is of; `None` for any other entity.
pub(crate) fn target(ex: &Exchange, id: u64) -> Option<u64> {
    property(ex.get(id)?)?.get(2)?.as_ref_id()
}

/// The items the representations of a file's properties may still list. Many properties may name
/// one representation, so a file made to asks for the square of its size.
pub(crate) struct Listed {
    left: usize,
}

impl Listed {
    pub(crate) const fn new() -> Self {
        Self { left: MAX_LISTED }
    }

    /// The items of a representation, whose attributes are `rep`; `None` where they are more than
    /// are left, which leaves what is left for the representations after it.
    pub(crate) fn items<'e>(&mut self, rep: &'e [Param]) -> Option<&'e [Param]> {
        let items = rep.get(1).and_then(Param::as_list).unwrap_or(&[]);
        self.left = self.left.checked_sub(items.len())?;
        Some(items)
    }
}
