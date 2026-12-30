// Written for solidcorex. Apache-2.0.
//! Which way the one rail of a loft runs where it meets a section (tangency-labs/scx#3217).
//!
//! A straight section lies in every plane through its line, so its curve does not say which way it
//! faces. Along one rail it faces as the rail runs there ([`met_planes`](super::space)). Facing along the
//! chord to the next section instead, two sections at the ends of a bend are parallel: the loft sees no
//! turn, and a strip that stands on its edge tips over to reach the rail.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::error::LoftError;
use super::guide::{breakpoints, joints, pay, way_out};
use super::space::space_hit;

/// The least sine of the angle between a rail and a straight section's line at which the rail says which
/// way the section faces. At a smaller one the rail runs almost along the section, and a slight turn of it
/// would swing the plane right round the line.
const ACROSS: f64 = 0.05;

/// Where the one `rail` of a loft meets its `sections`: each as drawn, on `[0, 1]`, and the same as a
/// [`Curve`].
pub(super) struct AlongRail<'a> {
    rail: &'a NurbsCurve<3>,
    curves: &'a [NurbsCurve<3>],
    on: &'a [Curve],
    /// How far from a section the rail may meet it ([`Reach::within`](super::rails::Reach)), and how near a
    /// joint of the rail is on the section.
    within: f64,
    /// The resolution.
    res: f64,
    /// Where it meets each section, once that is found ([`AlongRail::meets`]).
    met: Vec<Option<f64>>,
}

impl<'a> AlongRail<'a> {
    pub(super) fn new(
        rail: &'a NurbsCurve<3>,
        curves: &'a [NurbsCurve<3>],
        on: &'a [Curve],
        within: f64,
        res: f64,
    ) -> Self {
        Self {
            rail,
            curves,
            on,
            within,
            res,
            met: vec![None; curves.len()],
        }
    }

    /// The normal of the plane through the straight section `i`, whose line runs along the unit `line`, that
    /// faces along the rail where it meets the section, on the way the loft goes. Where the rail turns a
    /// corner there the plane halves the corner, and at the loft's first and last section it faces along the
    /// leg the loft goes on.
    ///
    /// `None` where the rail does not meet the section or the one beside it, has no direction there, or runs
    /// almost along the section ([`ACROSS`]).
    ///
    /// **Cost.** A search of the rail for its nearest place to each section ([`space_hit`]), once if it meets
    /// it, and its joints near that place.
    ///
    /// # Errors
    ///
    /// The search's.
    pub(super) fn faces(
        &mut self,
        i: usize,
        line: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, LoftError> {
        let last = i + 1 == self.curves.len();
        let Some(j) = (if last { i.checked_sub(1) } else { Some(i + 1) }) else {
            return Ok(None);
        };
        let (Some(t), Some(x)) = (self.meets(i, budget, stop)?, self.meets(j, budget, stop)?)
        else {
            return Ok(None);
        };
        // Whether the loft goes up the rail, and the rail's way as the loft goes.
        let up = (t < x) != last;
        let on_loft = |d: Vec3| if up { d } else { -d };
        let mut corner: Option<[f64; 2]> = None;
        joints(self.rail, t, self.within, budget, stop, |k, _, _, _| {
            let [a, b] = corner.unwrap_or([k, k]);
            corner = Some([a.min(k), b.max(k)]);
            Ok(false)
        })?;
        let Some([a, b]) = corner else {
            let way = self.tangent(t, budget, stop)?;
            return Ok(way.and_then(|d| square(on_loft(d), line)));
        };
        let below = way_out(self.rail, a, false, budget, stop)?.map(|(d, _)| -d);
        let above = way_out(self.rail, b, true, budget, stop)?.map(|(d, _)| d);
        let [into, on] = if up { [below, above] } else { [above, below] };
        let way = |d: Option<Vec3>| square(on_loft(d?), line)?.normalized();
        Ok(if i == 0 {
            way(on)
        } else if last {
            way(into)
        } else {
            way(into)
                .zip(way(on))
                .and_then(|(a, b)| (a.as_vec() + b.as_vec()).normalized())
        }
        .map(UnitVec3::as_vec))
    }

    /// The rail's parameter where it meets section `i`, `None` where it does not.
    fn meets(
        &mut self,
        i: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LoftError> {
        if let Some(Some(t)) = self.met.get(i) {
            return Ok(Some(*t));
        }
        let (Some(on), Some(curve)) = (self.on.get(i), self.curves.get(i)) else {
            return Ok(None);
        };
        let hit = space_hit(self.rail, on, curve, self.within, budget, stop)?;
        let met = (hit.foot.distance <= self.within).then_some(hit.t);
        if let Some(slot) = self.met.get_mut(i) {
            *slot = met;
        }
        Ok(met)
    }

    /// The rail's direction at `t`, where it turns no corner; `None` where it stands still. On a piece no
    /// longer than the resolution, which a drawn rail may begin or end with, that would be a rounding's: there
    /// it is the direction of the rail beside the piece.
    fn tangent(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<Option<Vec3>, LoftError> {
        let way = |k: f64, up: bool, budget: &mut Budget| {
            let out = way_out(self.rail, k, up, budget, stop)?;
            Ok::<_, LoftError>(out.map(|(d, _)| if up { d } else { -d }))
        };
        let d = self.rail.domain();
        let next = |up: bool| breakpoints(self.rail, t, up).map(|(k, _)| k);
        let above = next(true).find(|k| *k > t);
        let below = next(false).find(|k| *k < t || above.is_some());
        let [a, b] = [
            below.unwrap_or_else(|| d.min()),
            above.unwrap_or_else(|| d.max()),
        ];
        pay(2, budget, stop)?;
        let [p, q] = [a, b].map(|t| self.rail.point(t, Approach::Above));
        if Point3::from_array(p?).distance(Point3::from_array(q?)) <= self.res {
            if a > d.min() {
                return way(a, false, budget);
            }
            if b < d.max() {
                return way(b, true, budget);
            }
        }
        // a rail may come to a stand at its end and still has its direction there
        if t <= d.min() {
            return way(d.min(), true, budget);
        }
        if t >= d.max() {
            return way(d.max(), false, budget);
        }
        let [_, d] = self.rail.derivs::<2>(t, Approach::Above)?;
        Ok(Some(Vec3::from_array(d)))
    }
}

/// `d` turned square to the unit `line`, `None` where it runs almost along it ([`ACROSS`]).
fn square(d: Vec3, line: Vec3) -> Option<Vec3> {
    let d = d.normalized()?.as_vec();
    let n = d - line * d.dot(line);
    (n.length() > ACROSS).then_some(n)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use scx_nurbs::KnotVector;

    use super::*;

    /// A rail that begins and ends with a piece a rounding long, whichever way that goes, says as much as one
    /// without: round a quarter of a circle of 30, from a section to one square to it.
    #[test]
    fn a_hair_at_the_end_of_the_rail_does_not_say_how_a_section_faces() {
        let line = |x: f64, y: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(knots, vec![[x, y, 0.0], [x, y, 10.0]], None).unwrap()
        };
        let curves = [line(0.0, 0.0), line(-30.0, 30.0)];
        let on = [0, 1].map(|i| Curve::Nurbs(Arc::new(curves[i].clone())));
        for way in [
            [0.0, 0.0],
            [1.0, 0.0],
            [-1.0, 0.0],
            [0.0, 1.0],
            [0.0, -1.0],
            [1.0, 1.0],
        ] {
            let [x, y] = way.map(|v| v * 1.5e-14);
            let points = vec![
                [x, y, 5.0],
                [0.5 * x, 0.5 * y, 5.0],
                [0.0, 0.0, 5.0],
                [0.0, 30.0, 5.0],
                [-30.0, 30.0, 5.0],
                [-30.0 + 0.5 * x, 30.0 + 0.5 * y, 5.0],
                [-30.0 + x, 30.0 + y, 5.0],
            ];
            let w = core::f64::consts::FRAC_1_SQRT_2;
            let knots = vec![0.0, 0.0, 0.0, 0.4, 0.4, 0.6, 0.6, 1.0, 1.0, 1.0];
            let knots = KnotVector::new(2, knots).unwrap();
            let weights = vec![1.0, 1.0, 1.0, w, 1.0, 1.0, 1.0];
            let rail = NurbsCurve::new(knots, points, Some(weights)).unwrap();
            let mut all = AlongRail::new(&rail, &curves, &on, 4e-3, 1e-5);
            for (i, right) in [
                (0, Vec3::new(0.0, 1.0, 0.0)),
                (1, Vec3::new(-1.0, 0.0, 0.0)),
            ] {
                let up = Vec3::new(0.0, 0.0, 1.0);
                let got = all.faces(i, up, &mut Budget::unlimited(), &Stop::new());
                let got = got.unwrap().unwrap().normalized().unwrap().as_vec();
                assert!((got - right).length() < 1e-9, "{way:?}, {i}: {got:?}");
            }
        }
    }
}
