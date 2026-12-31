// Written for solidcorex. Apache-2.0.
//! [`loft_spirals`]: a loft held to spiral guides (task `CO32c`, research 74).
//!
//! A [`Spiral`] turns about an axis at a steady rate while its radius and its height along the
//! axis change linearly: a helix when the radius is held, a conical spiral when it is not. No
//! spiral is rational, so no NURBS rail is one. The loft takes each spiral to a clamped cubic
//! rail by FT3's certified fit ([`fit_within`]), every span proved within half the tolerance
//! of the spiral at the same parameter, and holds the loft to those rails by
//! [`loft_rails`](super::loft_rails), whose stations are proved within the other half. So
//! every guided edge is proved within the tolerance of its spiral: no sample decides it.
//!
//! The pin's route is `create_helix` (a cubic fit of the spiral, checked by sampling) into
//! its rail loft. The rail loft's stations and certificate are the pin's (`MK10`, `MK10b`);
//! what is new is the certified fit, so the guide's own error is counted with the station's.
//!
//! **Refused**, naming why: a spiral not finite, its radius not above the resolution at
//! either end, or with no rise ([`LoftRefusal::Spiral`]); a spiral whose fit cannot be proved
//! within half the tolerance ([`LoftRefusal::SpiralFit`]); and [`loft_rails`](super::loft_rails)'s
//! own.

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length};
use scx_nurbs::NurbsCurve;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};

use super::build::{Loft, LoftFaces};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::rails::loft_rails_within;
use super::section::Section;
use crate::Made;
use crate::error::MakeError;
use crate::sweep::RailFit;

/// A spiral about the `z` axis of a frame, over the parameter `t` in `[0, 1]`: at `t` it is
/// at the radius `radius[0] + (radius[1] - radius[0]) t` from the axis, turned
/// `angle[0] + (angle[1] - angle[0]) t` radians right-handed about `z` from the frame's `x`,
/// and at the height `height[0] + (height[1] - height[0]) t` along `z`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spiral {
    /// The axis (its `z`) and the zero angle (its `x`).
    pub axis: Frame,
    /// The radius at the start and at the end (mm).
    pub radius: [f64; 2],
    /// The angle at the start and at the end (radians).
    pub angle: [f64; 2],
    /// The height at the start and at the end (mm).
    pub height: [f64; 2],
}

impl Spiral {
    /// Whether the spiral is finite, off the axis at both ends and rising.
    fn holds(&self, res: f64) -> bool {
        let all = self.radius.iter().chain(&self.angle).chain(&self.height);
        let finite = all.into_iter().all(|v| v.is_finite());
        let off_axis = self.radius.iter().all(|r| *r > res);
        let rises = (self.height[1] - self.height[0]).abs() > res;
        finite && off_axis && rises
    }
}

/// A spiral over its domain `[0, 1]`, as the fit reads it.
struct Source<'a> {
    spiral: &'a Spiral,
    domain: Extent1d,
}

impl CurveFn<3> for Source<'_> {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let sp = self.spiral;
        let lerp = |v: [f64; 2]| T::lift(v[0]) + T::lift(v[1] - v[0]) * t;
        let (r, a, h) = (lerp(sp.radius), lerp(sp.angle), lerp(sp.height));
        let (s, c) = a.sin_cos();
        let (x, y) = (r * c, r * s);
        let (o, ex, ey, ez) = (sp.axis.origin(), sp.axis.x(), sp.axis.y(), sp.axis.z());
        let at = |o: f64, ex: f64, ey: f64, ez: f64| {
            T::lift(o) + x * T::lift(ex) + y * T::lift(ey) + h * T::lift(ez)
        };
        [
            at(o.x, ex.x, ey.x, ez.x),
            at(o.y, ex.y, ey.y, ez.y),
            at(o.z, ex.z, ey.z, ez.z),
        ]
    }
}

/// The loft through `sections`, made `how`, held to the `spirals` within `tolerance`: each
/// spiral fitted as a cubic rail within half of it, and the loft held to the rails within the
/// other half by [`loft_rails`](super::loft_rails) (the [module](self)'s construction).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: [`LoftRefusal::Spiral`] or
/// [`LoftRefusal::SpiralFit`] naming the spiral; a tolerance whose half is below the
/// document's resolution ([`LoftRefusal::Tolerance`]); the fit's budget and stop;
/// [`loft_rails`](super::loft_rails)'s own.
#[allow(clippy::too_many_arguments)] // the loft's inputs, the spirals' and the run's
pub fn loft_spirals(
    sections: &[Section],
    how: &Loft,
    spirals: &[Spiral],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    how.rules.check()?;
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_spirals_within(sections, how, spirals, fit, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_spirals`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_spirals_within(
    sections: &[Section],
    how: &Loft,
    spirals: &[Spiral],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    super::leave::plain_only(how.ends)?;
    super::build::no_corners(how)?;
    let res = doc.resolution().zone().mm();
    let half = Accuracy::new(Length::from_mm(tolerance.length().mm() / 2.0)).ok_or_else(|| {
        LoftError::Refused(LoftRefusal::Tolerance {
            value: tolerance.length().mm(),
        })
    })?;
    let mut rails: Vec<NurbsCurve<3>> = Vec::with_capacity(spirals.len());
    for (rail, spiral) in spirals.iter().enumerate() {
        if !spiral.holds(res) {
            return Err(LoftError::Refused(LoftRefusal::Spiral { rail }).into());
        }
        let aim = FitAim {
            within: half.length().mm(),
            degree: 3,
            start: None,
            end: None,
        };
        let source = Source {
            spiral,
            domain: Extent1d::new(0.0, 1.0).ok_or(LoftError::Defect(LoftDefect::Matching))?,
        };
        let fitted = fit_within(&source, &aim, budget, stop).map_err(|e| match e {
            FitError::Exhausted(x) => LoftError::Exhausted(x),
            FitError::Stopped(x) => LoftError::Stopped(x),
            _ => LoftError::Refused(LoftRefusal::SpiralFit {
                rail,
                bound: f64::INFINITY,
            }),
        })?;
        let proved = fitted.bound <= half.length().mm();
        if fitted.ended != Ended::Within || !proved {
            return Err(LoftError::Refused(LoftRefusal::SpiralFit {
                rail,
                bound: fitted.bound,
            })
            .into());
        }
        rails.push(fitted.curve);
    }
    loft_rails_within(sections, how, &rails, fit, half, cx, budget)
}
