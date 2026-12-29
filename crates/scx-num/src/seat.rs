// Derived from solidcore `solidcore/crates/solidcore/src/teeth/seat.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Where a spline
// sits on a round face of a part, and the measures a caller that cuts it takes of the face and
// of what it cuts.
// Changes: moved out of `scx-teeth`, which re-exports both types, so that `scx-bodyq` reads a
// seat without the tooth crate. The side is an enum, the plane an exact [`Frame`].
//! The free end of a round face as plain numbers: the plane square to its axis there, the side
//! the face runs on to, its length and a point picked on it.

use crate::frame::Frame;
use crate::vector3d::Point3;

/// The side a round face runs on to from its free end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Inward {
    /// Along the plane's normal.
    Along,
    /// Against it.
    Against,
}

impl Inward {
    /// 1 for [`Inward::Along`], -1 for [`Inward::Against`].
    #[must_use]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Along => 1.0,
            Self::Against => -1.0,
        }
    }

    /// The other side.
    #[must_use]
    pub const fn flipped(self) -> Self {
        match self {
            Self::Along => Self::Against,
            Self::Against => Self::Along,
        }
    }
}

/// The free end of a round face, as a frame to measure and build from: `scx-bodyq` reads bodies
/// in it, `scx-teeth` plans a spline on it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeatFrame {
    /// The plane square to the axis at the free end: its x is angle 0, its z the axis.
    pub plane: Frame,
    /// The side the face runs on to from the free end.
    pub inward: Inward,
    /// The length of the face along its axis.
    pub room: f64,
    /// The pick, brought onto the face's cylinder along its radius.
    pub at: Point3,
}
