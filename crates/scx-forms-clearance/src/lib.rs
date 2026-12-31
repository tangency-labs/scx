// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! Proving that the limit surface of a Forms control cage stays clear of a body.
//!
//! - [`separate`]: a plane between two point sets' hulls (Gilbert, Johnson and Keerthi).
//! - [`round`]: the closed-form hulls of round faces, and the point of a Bézier patch, or of a
//!   curve on it, nearest another point (a guide, never a proof).
//! - [`target`]: the body's faces as a tree of certified pieces, kept from a cell of the Form
//!   by planes, and seen from a point.
//! - [`clearance`]: whether the surface over some faces of a cage keeps an offset from the
//!   body, kept, broken or not proved, with the least distance measured.
//! - [`raise`]: the smallest raises of given control points that bring it there (a guide; the
//!   caller proves the result with [`clearance`]).
//! - [`error`]: what refuses a request ([`ClearanceError`]).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod clearance;
pub mod error;
pub mod raise;
pub mod round;
pub mod separate;
pub mod target;

pub use clearance::{Answer, Clearance, MAX_LOOKS, Want, Why, clearance};
pub use error::ClearanceError;
pub use raise::{Raises, raise};
