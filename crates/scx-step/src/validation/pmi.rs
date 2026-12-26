// Written for solidcorex. Apache-2.0.
//! The numbers of PMI records a file states of its parts (a `pmi validation property`), against
//! the records read, counted as [`crate::pmi::counts`] counts them: an answer for each value.

use scx_p21::Exchange;

use super::outcome::{Kind, Why};
use super::{Judged, Unread, count, counted, item_name};
use crate::pmi::Read;
use crate::pmi::counts::{Count, Figures};

/// The name every PMI validation property carries.
pub(super) const NAME: &str = "pmi validation property";

/// The number of records item `#id` states.
pub(super) fn stated(ex: &Exchange, id: u64) -> Result<(Count, u64), Unread<'_>> {
    let e = ex.get(id).ok_or(Unread::Value(Kind::Other))?;
    let name = item_name(e);
    let of = Count::of(name).ok_or(Unread::Name(name))?;
    let n = count(e).ok_or(Unread::Value(Kind::Pmi(of)))?;
    Ok((of, n))
}

/// How many records of each part were read.
pub(super) struct Records(Figures);

impl Records {
    pub(super) fn new(ex: &Exchange, read: &Read) -> Self {
        Self(Figures::new(ex, read))
    }

    /// The outcome for `n` records of `count` that the file states of the part shape `#shape`, as
    /// [`crate::pmi::counts::check`] has it: a part without a record has none.
    pub(super) fn judged(&self, ex: &Exchange, shape: u64, count: Count, n: u64) -> Judged {
        if !ex
            .get(shape)
            .is_some_and(|e| e.has("PRODUCT_DEFINITION_SHAPE"))
        {
            return Judged::Skipped(Why::Unsupported);
        }
        counted(n, self.0.of(shape, count))
    }
}
