// Written for solidcorex. Apache-2.0.
//! A true knee (PF2147, ruled 12-08 option (B), as a proof): a radius reading of tests 13
//! (a UV trim, [`TrimFault::Sharp`](crate::TrimFault::Sharp)) or 14 (an edge's curve,
//! `ShapeTest::Radius`) below the pin's scale tolerance is passed over where the turn is the
//! definition's, not a fit's: where two surfaces cross nearly tangent, their true crossing
//! turns as tightly as `|k1 - k2| / sin(angle)` (a hyperbola's knee: a round ending on a
//! cylinder `1e-4` rad from tangent turns at about `minor * 1e-4`). The pin's tolerance
//! (`bounded_scale`, a ten-thousandth of the curve's size per parameter) cannot tell that knee
//! from noise; the edge's certificate and the surfaces' closed forms can.
//!
//! A reading at the edge's parameter `t` is a true knee only when all of these hold:
//!
//! 1. the edge's recorded accuracy `a` is [`Basis::Certified`] with
//!    [`Claim::CurveToIntersection`]: the edge is proved within `a` of the crossing of its
//!    faces' surfaces. Or it is [`Basis::Decided`] (a crossing a sampled decision traced
//!    under `Proofs::Sample`, such as a blend's rib cut, row PF3784): `a` is then the
//!    sampled march's own bound, not a proof, and the knee is read on it as on a certified
//!    one; the check lists the edge as unchecked
//!    ([`Findings::unchecked`](crate::Findings::unchecked)), so the body is not proved
//!    either way. Or it is [`Basis::Sampled`] owing [`Owed::TracedSpan`] (a crossing the
//!    Boolean's refit took by the pin's sampled span test, row PF3845, ruling 12-13): `a` is
//!    the branch's largest sampled deviation, read as a decided one's; a knee passed on it
//!    lists the edge as unchecked owing that proof ([`sampled_knees`]), never as checked;
//! 2. the edge has exactly two uses, on two faces, each with a pcurve, and the faces' points at
//!    `t` lie within `a` (plus the use's own recorded bound) of the edge's point there. A trim
//!    may run on past its edge's end, and its readings cover the whole trim, as the pin's do:
//!    a reading there is read on the same run-on, and only within the knee's own length
//!    `1 / k` of the edge's end;
//! 3. the crossing's curvature `k` there, from the two surfaces' normals and normal
//!    curvatures ([`scx_surface::meet_curvature`]), has `8 a k < 1`: the accuracy is far below
//!    the true radius;
//! 4. the reading's image radius `r` on the surface (the trim's image's at its reading; for
//!    the edge's curve, its least radius on the span holding the failure, [`least_radius`])
//!    agrees with it: `|1 / r - k| <= 8 a k^2`. This is the sag bound: a curve kept within
//!    `a` of another over an arc of the knee's own length `1 / k` differs from it in mean
//!    curvature by at most `8 a k^2`.
//!
//! Otherwise the reading stands, as before. A fit's kink on a certified intersection reads a
//! small radius where the true one is large, so `|1 / r - k|` is far above `8 a k^2` and it
//! still fails.
//!
//! **Basis.** Conditions 1 to 3 are the certificate and closed forms, rounding aside. The
//! comparison in 4 is read at the reading's one parameter, as the readings themselves are (the
//! trims' readings are sampled, owed `TrimShape`). Each pass is recorded as a [`Knee`] in
//! [`Findings::knees`](crate::Findings::knees).
//!
//! **Work.** Only a reading below the tolerance asks; the first condition is a field read, so
//! an edge that is not a certified intersection costs nothing more.

use scx_brep::{Brep, Drafting, Edge, EdgeId, EdgeShape, Entity, FaceId, Stage, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Surface, meet_curvature};

use crate::{CheckError, trims};

/// A radius reading passed over as the definition's own knee (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Knee {
    /// The edge.
    pub edge: EdgeId,
    /// The face whose trim was read (test 13), `None` for the edge's curve (test 14).
    pub face: Option<FaceId>,
    /// The edge's parameter.
    pub at: f64,
    /// The image radius read there, mm.
    pub reading: f64,
    /// The true crossing's radius there, `1 / k`, mm; 0 where it turns a corner on a crease of one
    /// of its surfaces (row PF11407).
    pub radius: f64,
}

/// Whether an edge recorded on `basis` is a crossing of its two faces whose knee [`true_knee`]
/// may pass over: a certified crossing, a decided one, or a traced span's. A constructor that
/// would cut such a knee off as its own edge (row PF4052) leaves it to the check where
/// [`knees_pass`].
pub fn reads_knees(basis: &Basis) -> bool {
    // of several debts the leading one speaks
    match basis.lead() {
        Basis::Certified(cert) => cert.claim == Claim::CurveToIntersection,
        Basis::Decided { .. }
        | Basis::Sampled {
            owed: Owed::TracedSpan,
        } => true,
        Basis::Measured
        | Basis::Unproven(_)
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Several(_) => false,
    }
}

/// The true crossing's radius at `t` where a reading of image radius `reading` there is the
/// definition's knee (module docs); `None` where it is not: where `edge` is not a certified
/// crossing of its two faces, the accuracy is not far below the true radius, or the reading
/// disagrees with it.
#[must_use]
pub fn true_knee(edge: Edge<'_>, t: f64, reading: f64) -> Option<f64> {
    let mut uses = edge.uses();
    if uses.len() != 2 {
        return None;
    }
    let uses = [uses.next()?, uses.next()?];
    Crossing::new(edge.accuracy()?, edge.shape(), uses)?.true_knee(t, reading)
}

/// Whether the check passes every radius reading of `edge` below its tolerance as a true knee
/// ([`true_knee`]): `edge` a crossing of a draft with its faces written. For a constructor that
/// cuts a bend off as an edge of its own (row PF4052) where the check would not pass it: a
/// crossing known to no better than an eighth of its bend's radius is not one the check can tell
/// from a fit's (row PF10355).
///
/// The questions are the check's own, of the part of each curve it reads (the whole spans over the
/// edge's interval): test 13's readings of each pcurve against the tolerance of the recorded
/// trim, and the certified test 14 of the edge's curve, both asking [`true_knee`] of what is below.
/// `true` is only for an edge they pass. `false` may also be an edge the check clears by what is
/// not asked here (a trim's image or its end's stretch, an end where the faces are tangent, the
/// corner of a crease under one of the faces), an edge with a test left undecided, or one that is no NURBS crossing of two faces. Tests of other things
/// than a radius are not judged.
///
/// # Errors
///
/// [`CheckError::Exhausted`]: the budget, charged a unit for each reading of a pcurve, for each
/// piece test 14 looks at and for each 1,024 control points. [`CheckError::Cancelled`]: `stop`,
/// polled at each charge.
pub fn knees_pass(
    edge: Edge<'_, Drafting<'_>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let mut uses = edge.uses();
    if uses.len() != 2 {
        return Ok(false);
    }
    let (Some(accuracy), Some(shape), Some(Some(a)), Some(Some(b))) =
        (edge.accuracy(), edge.shape(), uses.next(), uses.next())
    else {
        return Ok(false);
    };
    let Some(crossing) = Crossing::new(accuracy, shape, [a, b]) else {
        return Ok(false);
    };
    let ask = |t, reading| crossing.true_knee(t, reading).is_some();
    crossing.knees_pass(ask, res, budget, stop)
}

/// Where a face of an edge is at one parameter of the edge.
#[derive(Clone, Copy)]
pub(crate) struct Foot<'a> {
    pub(crate) surface: &'a Surface,
    pub(crate) uv: Point2,
    pub(crate) trim: &'a Curve2,
}

/// The points of the two faces of `edge` at `t`, and its accuracy, mm: condition 2 of a true knee
/// (module docs), whatever the record's basis; `None` where it does not hold.
pub(crate) fn feet(edge: Edge<'_>, t: f64) -> Option<([Foot<'_>; 2], f64)> {
    // before a use is looked for or a surface read: an edge may have any number of them
    let mut uses = edge.uses();
    if uses.len() != 2 {
        return None;
    }
    let uses = [uses.next()?, uses.next()?];
    let crossing = Crossing::between(edge.accuracy()?, edge.shape(), uses)?;
    Some((crossing.feet(t)?, crossing.accuracy))
}

/// An edge as [`true_knee`] reads it: its curve recorded within `accuracy` of the crossing of its
/// two uses' faces.
struct Crossing<'a> {
    accuracy: f64,
    curve: &'a Curve,
    interval: Extent1d,
    uses: [Side<'a>; 2],
}

/// A crossing's use: its face's surface, and its pcurve over its interval with its own recorded
/// bound.
struct Side<'a> {
    surface: &'a Surface,
    trim: &'a Curve2,
    interval: Extent1d,
    bound: f64,
}

impl<'a> Side<'a> {
    /// `None` without a pcurve.
    fn new<S: Stage>(u: Use<'a, S>) -> Option<Self> {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        Some(Self {
            surface: u.face().surface(),
            trim: curve,
            interval: *interval,
            bound: u.bound().map_or(0.0, |b| b.acc.length().mm()),
        })
    }
}

impl<'a> Crossing<'a> {
    /// `None` where conditions 1 and 2 (module docs) fail for the record, or the uses are not on
    /// two faces with a pcurve each.
    fn new<S: Stage>(
        accuracy: &Recorded,
        shape: &'a EdgeShape,
        uses: [Use<'a, S>; 2],
    ) -> Option<Self> {
        if !reads_knees(&accuracy.basis) {
            return None;
        }
        Self::between(accuracy, shape, uses)
    }

    /// [`new`](Self::new) on a record of any basis.
    fn between<S: Stage>(
        accuracy: &Recorded,
        shape: &'a EdgeShape,
        [a, b]: [Use<'a, S>; 2],
    ) -> Option<Self> {
        if a.face().id() == b.face().id() {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = shape else {
            return None;
        };
        Some(Self {
            accuracy: accuracy.acc.length().mm(),
            curve,
            interval: *interval,
            uses: [Side::new(a)?, Side::new(b)?],
        })
    }

    /// [`knees_pass`], `ask` answering for a reading at a parameter.
    fn knees_pass(
        &self,
        mut ask: impl FnMut(f64, f64) -> bool,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CheckError> {
        let Curve::Nurbs(own) = self.curve else {
            return Ok(false);
        };
        // the pcurves first, the cheaper; each at the reading itself, as test 13 asks
        for side in &self.uses {
            let Curve2::Nurbs(scale) = side.trim else {
                return Ok(false);
            };
            let passes = |trim: &NurbsCurve<2>, t: f64, at: Approach| {
                (trim.derivs::<3>(t, at).ok())
                    .and_then(|[uv, d1, d2]| image_radius(side.surface, uv, d1, d2))
                    .is_some_and(|r| ask(t, r))
            };
            if !trims::sharp_pass(scale, side.interval, side.surface, passes, budget, stop)? {
                return Ok(false);
            }
        }
        // the curve's own, read as test 14's failure is: where the span turns tightest
        let passes = |t| least_radius(self.curve, t).is_some_and(|(r, at)| ask(at, r));
        crate::curves::radius_pass(own, self.interval, res, passes, budget, stop)
    }

    /// The faces' points at `t`; `None` where one lies further from the edge's point than the
    /// accuracy and its use's own bound (condition 2).
    fn feet(&self, t: f64) -> Option<[Foot<'a>; 2]> {
        // a trim may run on past its edge's end, and the trims' readings cover the whole trim (as
        // the pin's); past the end the feet are read on the same run-on
        let p = self.curve.point(t);
        let foot = |side: &Side<'a>| {
            let uv = side.trim.point(t);
            // a NaN distance is refused too
            let off = side.surface.point(uv).distance(p);
            matches!(
                off.partial_cmp(&(self.accuracy + side.bound)),
                Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
            )
            .then_some(Foot {
                surface: side.surface,
                uv,
                trim: side.trim,
            })
        };
        let [a, b] = &self.uses;
        Some([foot(a)?, foot(b)?])
    }

    /// [`true_knee`].
    fn true_knee(&self, t: f64, reading: f64) -> Option<f64> {
        let (a, interval) = (self.accuracy, self.interval);
        let [fa, fb] = self.feet(t)?;
        let k = meet_curvature(fa.surface, fa.uv, fb.surface, fb.uv, [Approach::Below; 2])?;
        // past the edge's end, only within the knee's own length of it: the same knee run on
        let near = (interval.min()..=interval.max()).contains(&t)
            || (self.curve)
                .point(t.clamp(interval.min(), interval.max()))
                .distance(self.curve.point(t))
                <= 1.0 / k;
        let agrees = near && 8.0 * a * k < 1.0 && (1.0 / reading - k).abs() <= 8.0 * a * k * k;
        agrees.then(|| 1.0 / k)
    }
}

/// The radius of curvature of the image of the UV trim's point and derivatives `uv`, `d1`, `d2`
/// on `surface`, mm (infinite where it does not turn).
pub(crate) fn image_radius(
    surface: &Surface,
    uv: [f64; 2],
    d1: [f64; 2],
    d2: [f64; 2],
) -> Option<f64> {
    let jet = surface.jet::<2>(Point2::new(uv[0], uv[1]), [Approach::Below; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    let c1 = su * d1[0] + sv * d1[1];
    let c2 = suu * (d1[0] * d1[0])
        + suv * (2.0 * d1[0] * d1[1])
        + svv * (d1[1] * d1[1])
        + su * d2[0]
        + sv * d2[1];
    Some(radius3(c1, c2))
}

/// `|c'|^3 / |c' x c''|`.
pub(crate) fn radius3(c1: Vec3, c2: Vec3) -> f64 {
    let cross = c1.cross(c2).length();
    let speed = c1.length();
    if cross > 0.0 {
        speed * speed * speed / cross
    } else {
        f64::INFINITY
    }
}

/// The least radius of curvature of `curve` read on the span holding `t` (between the distinct
/// knots about it): at `t`, at each end and at [`SAMPLES`](trims::SAMPLES) points
/// inside, each from its span's side; with its parameter. A test 14 failure's parameter is
/// where the radius crosses the tolerance, the edge of the stretch below it, so the knee is
/// read where the span turns tightest, sampled as the trims' readings are.
pub(crate) fn least_radius(curve: &Curve, t: f64) -> Option<(f64, f64)> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    let dom = c.domain();
    // the span above `t`
    let knots = c.knots();
    let past = knots.partition_point(|&k| k <= t);
    let lo = past.checked_sub(1).and_then(|i| knots.get(i));
    let lo = lo.map_or_else(|| dom.min(), |&k| k.max(dom.min()));
    let hi = knots
        .get(past)
        .map_or_else(|| dom.max(), |&k| k.min(dom.max()));
    let v = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
    let n = trims::SAMPLES + 1;
    let at = |s: f64, side: Approach| -> Option<(f64, f64)> {
        let [_, d1, d2] = c.derivs::<3>(s, side).ok()?;
        Some((radius3(v(d1), v(d2)), s))
    };
    let mut least = at(t, Approach::Above)?;
    for j in 0..=n {
        // usize to f64: a sample count, exact
        #[allow(clippy::cast_precision_loss)]
        let s = lo + (hi - lo) * (j as f64 / n as f64);
        let side = if j == n {
            Approach::Below
        } else {
            Approach::Above
        };
        if let Some(r) = at(s, side)
            && r.0 < least.0
        {
            least = r;
        }
    }
    Some(least)
}

/// The edges among `knees` whose record is [`Basis::Sampled`] ([`Owed::TracedSpan`], or at a
/// crease's corner [`Owed::ScxRetry`]), each with that proof: a knee passed on a sampled record (condition 1) leaves the edge
/// unchecked ([`Findings::unchecked`](crate::Findings::unchecked)), its debt in sight.
#[must_use]
pub(crate) fn sampled_knees(body: &Brep, knees: &[Knee]) -> Vec<(Entity, Owed)> {
    let mut out: Vec<(Entity, Owed)> = knees
        .iter()
        .filter_map(|k| {
            let rec = body.edge(k.edge)?.accuracy()?;
            match rec.basis.lead() {
                Basis::Sampled { owed } => Some((Entity::Edge(k.edge), owed)),
                Basis::Certified(_)
                | Basis::Decided { .. }
                | Basis::Measured
                | Basis::Unproven(_)
                | Basis::Stated
                | Basis::Deferred { .. }
                | Basis::Several(_) => None,
            }
        })
        .collect();
    out.sort();
    out.dedup();
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_surface::Plane;

    use super::*;

    /// The B-spline of degree 2 with the control points `pts`, in space at `z = 0` and in the plane.
    fn quadratic(knots: Vec<f64>, pts: &[[f64; 2]]) -> (Curve, Curve2) {
        let knots = KnotVector::new(2, knots).unwrap();
        let up = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
        (
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots.clone(), up, None).unwrap())),
            Curve2::Nurbs(Arc::new(
                NurbsCurve::new(knots, pts.to_vec(), None).unwrap(),
            )),
        )
    }

    /// What `ask` is asked, and the answer, of the edge `c` between two faces on the plane `z = 0`,
    /// its pcurves the same curve, read over `interval`.
    fn asked(
        (curve, trim): &(Curve, Curve2),
        [a, b]: [f64; 2],
        ask: impl Fn(f64, f64) -> bool,
        budget: &mut Budget,
        stop_at: Option<(usize, &Stop)>,
    ) -> (Vec<(f64, f64)>, Result<bool, CheckError>) {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let interval = Extent1d::new(a, b).unwrap();
        let side = || Side {
            surface: &plane,
            trim,
            interval,
            bound: 0.0,
        };
        let crossing = Crossing {
            accuracy: 1e-6,
            curve,
            interval,
            uses: [side(), side()],
        };
        let mut all = Vec::new();
        let clear = Stop::new();
        let stop = stop_at.map_or(&clear, |(_, stop)| stop);
        let ask = |t, r| {
            all.push((t, r));
            if stop_at.is_some_and(|(n, _)| n == all.len()) {
                stop.set();
            }
            ask(t, r)
        };
        let got = crossing.knees_pass(ask, Resolution::DEFAULT, budget, stop);
        (all, got)
    }

    /// A leg that turns by a radius of `2e-6` into the knot at 1, `(1, 0.001)`, and on from it a
    /// straight one.
    fn turned_into_a_knot() -> (Curve, Curve2) {
        let pts = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.001], [1.0, 0.5], [1.0, 1.0]];
        quadratic(vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0], &pts)
    }

    /// Row PF10355: a turn read below the tolerance only on the near side of a knot is asked of
    /// that side, and not of the straight span past it.
    #[test]
    fn a_turn_into_a_knot_is_asked_of_its_own_side() {
        let c = turned_into_a_knot();
        let (all, got) = asked(&c, [0.0, 2.0], |_, _| false, &mut Budget::unlimited(), None);
        assert_eq!(got, Ok(false));
        assert_eq!(all.len(), 1, "{all:?}");
        assert!(
            all[0].0 == 1.0 && (all[0].1 - 2e-6).abs() < 1e-12,
            "{all:?}"
        );
        // each pcurve asks that once; the rest are the curve's
        let (all, got) = asked(
            &c,
            [0.0, 2.0],
            |_, r| r < 1e-5,
            &mut Budget::unlimited(),
            None,
        );
        assert_eq!(got, Ok(true));
        let near = |&(t, r): &(f64, f64)| (t - 1.0).abs() < 1e-9 && (r - 2e-6).abs() < 1e-9;
        assert!(all.len() > 2 && all.iter().all(near), "{all:?}");
    }

    /// Row PF10355: a tight turn on the part of the curves past the edge's end is not asked, as
    /// the check does not read it; one on the edge is.
    #[test]
    fn a_tight_turn_past_the_edge_s_end_is_not_asked() {
        let c = turned_into_a_knot();
        for (over, all_pass) in [([1.0, 2.0], true), ([1.2, 1.9], true), ([0.3, 1.0], false)] {
            let (all, got) = asked(&c, over, |_, _| false, &mut Budget::unlimited(), None);
            assert_eq!((all.is_empty(), got), (all_pass, Ok(all_pass)), "{over:?}");
        }
    }

    /// Row PF10355: on a curve with thousands of tight turns, and its two pcurves, a grant that
    /// falls short anywhere is reported as spent, and a stop set in the middle of either
    /// pcurve's readings ends them there.
    #[test]
    fn a_long_crossing_s_knees_pay_and_stop_as_they_are_read() {
        let n = 3000_u32;
        let h = 1.0 / f64::from(n - 2);
        let knots = [0.0, 0.0]
            .into_iter()
            .chain((0..=n - 2).map(|i| if i == n - 2 { 1.0 } else { h * f64::from(i) }))
            .chain([1.0, 1.0])
            .collect();
        let pts: Vec<[f64; 2]> = (0..n)
            .map(|i| [1e-3 * f64::from(i), if i % 2 == 0 { 0.0 } else { 3e-3 }])
            .collect();
        let c = quadratic(knots, &pts);
        let mut budget = Budget::unlimited();
        let (all, got) = asked(&c, [0.0, 1.0], |_, _| true, &mut budget, None);
        let full = budget.used();
        assert_eq!(got, Ok(true));
        // the two pcurves' readings, and a unit for each 1,024 points copied or boxed
        let each = 10 * u64::from(n - 2);
        assert!(full > 2 * each);
        for limit in [0, 1, each / 2, each, 3 * each / 2, 2 * each + 20, full - 1] {
            let (_, got) = asked(&c, [0.0, 1.0], |_, _| true, &mut Budget::new(limit), None);
            assert_eq!(got, Err(CheckError::Exhausted { limit }));
        }
        let per = (0..all.len()).find(|&i| i > 0 && all[i] == all[0]).unwrap();
        assert!(all.len() > 2 * per, "the curve is asked too");
        for at in [1, per / 2, per, per + per / 2, 2 * per - 1] {
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let (seen, got) = asked(&c, [0.0, 1.0], |_, _| true, &mut budget, Some((at, &stop)));
            assert_eq!(got, Err(CheckError::Cancelled), "{at}");
            assert!(seen.len() < at + 10, "{at}: {}", seen.len());
            assert!(budget.used() < full);
        }
    }

    /// Row PF10355: a stop set, or the budget spent, in the curve's own test 14 after both pcurves
    /// passed ends it there, on a curve with a run to every double knot.
    #[test]
    fn a_long_curve_s_own_test_pays_and_stops() {
        let n = 2000_u32;
        let knots = (0..=n)
            .flat_map(|i| {
                let held = if i == 0 || i == n { 3 } else { 2 };
                core::iter::repeat_n(f64::from(i), held)
            })
            .collect();
        // an arch over the middle run, its top tighter than the tolerance
        let pts: Vec<[f64; 2]> = (0..=2 * n)
            .map(|i| [0.5 * f64::from(i), if i == n + 1 { 1e4 } else { 0.0 }])
            .collect();
        let c = quadratic(knots, &pts);
        let over = [0.0, f64::from(n)];
        let mut budget = Budget::unlimited();
        let (all, got) = asked(&c, over, |_, _| true, &mut budget, None);
        assert_eq!(got, Ok(true));
        // no reading of a pcurve falls on the arch's top: only the curve's own test finds it
        assert!(!all.is_empty());
        let trims = 2 * (10 * u64::from(n) + 3 * (u64::from(2 * n + 1) / 1024));
        let full = budget.used();
        assert!(full > trims + u64::from(n), "{full}");
        for limit in [trims + 10, trims + u64::from(n), full - 1] {
            let (_, got) = asked(&c, over, |_, _| true, &mut Budget::new(limit), None);
            assert_eq!(got, Err(CheckError::Exhausted { limit }));
        }
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let (seen, got) = asked(&c, over, |_, _| true, &mut budget, Some((1, &stop)));
        assert_eq!((seen.len(), got), (1, Err(CheckError::Cancelled)));
        assert!(trims < budget.used() && budget.used() < full);
    }
}
