// Written for solidcorex. Apache-2.0.
//! When one point may stand for a stretch of curve (rows PF6573, PF6749).
//!
//! That each of two points is within the tolerance of a third does not put them within it of each
//! other, and a value that cannot be told from zero does not say how many zeros there are. So a
//! stretch is left out of an answer, or answered as one contact, only where its whole length is
//! bounded: an enclosure, not an estimate at one place on it.

/// Whether a stretch proved no longer than `length` is one place at the coincidence `tol`.
pub(crate) fn one_place(length: f64, tol: f64) -> bool {
    length <= tol
}
