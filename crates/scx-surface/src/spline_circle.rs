// Written for solidcorex. Apache-2.0.
//! A rational B-spline that is exactly a circle or an arc of one, read as that circle (the
//! pin's `topology::swept::spline_circle`, PF1123): an exporter's NURBS circle as the edge of a
//! circle (the STEP reader's `circle_edge`) and as the generator of a swept surface
//! ([`revolved`](crate::revolved), [`extruded`](crate::extruded)).

use core::f64::consts::PI;

use scx_curve::Circle;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::{Approach, NurbsCurve};

use crate::certificate::{Proof, on_circle};

/// Samples a spline's angle round its circle is read at (the pin's `CIRCLE_SAMPLES`).
const CIRCLE_SAMPLES: u32 = 64;

/// A circle a spline is, its angle starting at the spline's start and running its way.
#[derive(Clone, Copy, Debug)]
pub struct SplineCircle {
    /// The circle.
    pub circle: Circle,
    /// The angle the spline sweeps round it (a full turn or more for one that closes).
    pub swept: f64,
    /// The certified bound of every point of the spline from the circle, mm.
    pub bound: f64,
}

/// The rational B-spline `n` as the circle it is, or `None` for any other spline. The circle
/// is the one through the spline's points at the start and a third and two thirds of the way
/// along its domain. The whole spline lies on it to within 1e-9 of the spline's own size (its
/// samples' spread, the same wherever it lies), proved on its control points
/// ([`on_circle`], charged to `budget`), not at samples. The angle it sweeps is read at
/// [`CIRCLE_SAMPLES`] + 1 samples a fraction of a turn apart; a step back is not a circle. An
/// arc that bows out of its chord by no more than 1e-6 of the spline's size is not its
/// circle's: a spline that straight lies within the proof's reach of a circle of almost any
/// radius (the pin's #20805 and #21379 cases). The pin's constants, kept.
pub fn spline_circle(n: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop) -> Option<SplineCircle> {
    if !n.is_rational() {
        return None;
    }
    let d = n.domain();
    let at = |s: f64| {
        let p = n.point(d.min() + d.length() * s, Approach::Above).ok()?;
        let p = Point3::new(p[0], p[1], p[2]);
        p.is_finite().then_some(p)
    };
    let samples: Vec<Point3> = (0..=CIRCLE_SAMPLES)
        .map(|k| at(f64::from(k) / f64::from(CIRCLE_SAMPLES)))
        .collect::<Option<_>>()?;
    let (a, m, c) = (at(0.0)?, at(1.0 / 3.0)?, at(2.0 / 3.0)?);
    let (ab, ac) = (m - a, c - a);
    let nrm = ab.cross(ac);
    let nn = nrm.dot(nrm);
    if nn.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // The circumcentre of a, m and c.
    let centre = a + (nrm.cross(ab) * ac.dot(ac) + ac.cross(nrm) * ab.dot(ab)) * (0.5 / nn);
    let radius = (a - centre).length();
    let frame = Frame::new(centre, nrm, a - centre)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
    // The spline's own size: its samples' spread.
    let first = samples.first()?.to_vec();
    let (mut lo, mut hi) = (first, first);
    for p in &samples {
        let v = p.to_vec();
        lo = Vec3::new(lo.x.min(v.x), lo.y.min(v.y), lo.z.min(v.z));
        hi = Vec3::new(hi.x.max(v.x), hi.y.max(v.y), hi.z.max(v.z));
    }
    let size = (hi - lo).length();
    let reach = Accuracy::new(Length::from_mm(1e-9 * size))?;
    let bound = match on_circle(n, &circle, reach, budget, stop).ok()? {
        Proof::Proved { bound } => bound.mm(),
        Proof::Refuted { .. } | Proof::Undecided { .. } => return None,
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let (mut swept, mut last) = (0.0, 0.0);
    for p in &samples {
        let w = *p - centre;
        let angle = fmath::atan2(w.dot(y), w.dot(x));
        // Samples a fraction of a turn apart: a step back is not this spline's way round. Exactly
        // half a turn may be either way, and counts as one back: the signs make it -π.
        let step = -wrap_angle(last - angle);
        if step.is_nan() || step < -1e-9 {
            return None;
        }
        swept += step;
        last = angle;
    }
    let sagitta = 2.0 * radius * fmath::powi(fmath::sin(0.25 * swept.min(PI)), 2);
    if sagitta.is_nan() || sagitta <= 1e-6 * size {
        return None;
    }
    Some(SplineCircle {
        circle,
        swept,
        bound,
    })
}
