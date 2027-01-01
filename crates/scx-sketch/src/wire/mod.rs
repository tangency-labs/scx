// Written for solidcorex. Apache-2.0.
//! The 3-D wire sketch solve (research 88 PT25; the pin's `sketch::wire_solve`): drawn
//! points in space, the curves through them and the constraints between them, solved by
//! Levenberg–Marquardt per connected group with its freedoms counted by rank.
//!
//! The caller (the application's sketch record) resolves every constraint's references to
//! [`Operand`]s: a drawn point, or a fixed place (a model edge's end, a point of the sketch's
//! own frame). A constraint it cannot resolve (the geometry is gone, a model plane is not yet
//! placed) is given no operands and fails, as the pin's does.
//!
//! Derivatives are exact, from a private forward-mode dual with the pin's small-value
//! cut-offs ([`num`]): a residual at a point where its derivative does not exist (two lines
//! exactly parallel that must make an angle) gives a zero gradient there, which the solve
//! detects as a stall and nudges off.
//!
//! [`fillet_lines`] is the pin's Sketch Fillet on two drawn 3-D lines (research 88 PT40,
//! `wire_fillet`): the round arc added, the lines shortened to it and held tangent, and what
//! held the corner moved to a point kept there.

mod fillet;
mod kind;
mod meter;
pub mod num;
mod place;
mod rollback;
mod solve;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod fillet_tests;

use scx_num::vector3d::Point3;

pub use fillet::{DrawnFillet, FilletRefusal, fillet_lines};
pub use kind::{WireKind, WirePlane, axis_unit};
pub use solve::{ACCEPT, MAX_COORD, MAX_WIRE_ROWS, MAX_WIRE_VARS, WIRE_WORK, solve_wires};

/// A constraint's operand: a drawn point of the system (by index into
/// [`WireSystem::points`]), or a fixed place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Operand {
    /// A drawn point, moved by the solve.
    Moving(usize),
    /// Fixed geometry: held where it is.
    Fixed(Point3),
}

/// How a drawn curve is built through its points: what a moved point must still allow.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveShape {
    /// A line, polyline or spline through its points.
    Through,
    /// A spline by its control points.
    Control,
    /// A circular arc through start, through and end.
    Arc,
}

/// A drawn curve: its points, a run of [`WireSystem::points`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WireCurve {
    /// Its first point's index.
    pub first: usize,
    /// How many points.
    pub len: usize,
    /// How it is built.
    pub shape: CurveShape,
}

impl WireCurve {
    /// Its points' indices, however many it says it has.
    fn slots(&self) -> core::ops::Range<usize> {
        self.first..self.first.saturating_add(self.len)
    }
}

/// A constraint: its kind and its operands, `None` when the caller could not place them.
#[derive(Clone, Debug, PartialEq)]
pub struct WireConstraint {
    /// What it holds.
    pub kind: WireKind,
    /// Its operand points in [`WireKind`]'s order.
    pub operands: Option<Vec<Operand>>,
}

/// A wire sketch to solve: its points, the curves through them and the (driving)
/// constraints. A constraint's index is its id in a [`WireReport`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WireSystem {
    /// Every drawn point, where it is.
    pub points: Vec<Point3>,
    /// The curves through them.
    pub curves: Vec<WireCurve>,
    /// The constraints.
    pub constraints: Vec<WireConstraint>,
}

/// The largest connected group refused for its size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Oversized {
    /// Its unknowns.
    pub unknowns: usize,
    /// Its residuals.
    pub rows: usize,
}

/// How a solve went.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WireReport {
    /// Every constraint holds.
    pub ok: bool,
    /// Freedoms left (when counted).
    pub dof: usize,
    /// The constraints that failed, by index. One that is undone because another failed (a
    /// join, where its points go back with their group) may not hold either and is not always
    /// among them. None is named for a group that is [`WireReport::oversized`], for what was
    /// left when the work ran out, nor for a moved curve that is drawn through a point that is
    /// no number. The order says nothing of which matters more, and may change between versions.
    pub failing: Vec<usize>,
    /// The largest group too large to solve.
    pub oversized: Option<Oversized>,
    /// The work ran out: a group was left unsolved, or the points were not all judged and every
    /// one stays where it was.
    pub out_of_time: bool,
    /// The freedoms could not all be counted in the work given.
    pub uncounted: bool,
}

impl WireReport {
    fn new() -> WireReport {
        WireReport {
            ok: true,
            dof: 0,
            failing: Vec::new(),
            oversized: None,
            out_of_time: false,
            uncounted: false,
        }
    }
}

/// A solve's result: every point where it is placed, and the report.
#[derive(Clone, Debug, PartialEq)]
pub struct WireSolved {
    /// The points, in [`WireSystem::points`]' order.
    pub points: Vec<Point3>,
    /// How it went.
    pub report: WireReport,
}

/// The circle through an arc's start, through and end points: its centre and radius, `None`
/// when the points are (nearly) in a line or the radius is out of range (the pin's
/// `arc_from_3_points`).
pub fn arc_through(s: Point3, t: Point3, e: Point3) -> Option<(Point3, f64)> {
    use num::V;
    let (s, t, e) = (
        V::<f64>::of(kind::xyz(s)),
        V::of(kind::xyz(t)),
        V::of(kind::xyz(e)),
    );
    let (b, c) = (t - s, e - s);
    let (bb, cc) = (b.dot(b), c.dot(c));
    if bb < 1e-18 || cc < 1e-18 {
        return None;
    }
    let n = b.cross(c);
    let nn = n.dot(n);
    if nn < 1e-18 * bb * cc {
        return None;
    }
    let center = s + (n.cross(b).scale(cc) + c.cross(n).scale(bb)).scale(0.5 / nn);
    let radius = (center - s).len();
    (radius.is_finite() && radius > 1e-9 && radius < MAX_COORD)
        .then(|| (Point3::new(center.x, center.y, center.z), radius))
}
