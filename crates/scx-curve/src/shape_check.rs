// Written for solidcorex. Apache-2.0.
//! The curve check's tests on a NURBS curve in space, each proved, refuted or undecided: the
//! pin's `BSplineCurve::assert_valid` (`nurbs::b_spline_curve::p3`, `assert_valid_with`) on a
//! 3D curve of any number of spans, which its body check runs on every edge's curve.
//! [`check_cubic`](crate::check_cubic) is the same check on one cubic span (DCS5-1); this one
//! adds what several spans bring: the kink tests at inner knots, runs between them, and the
//! pin's WR-668 zero-speed tangent ends.
//!
//! The tests, in the pin's order:
//! - test 1: the end knots held `degree + 1` times (a clamped knot vector). Tests 0, 2 and 16
//!   hold for every built [`NurbsCurve`] (it has a net, refuses an inner knot past the
//!   degree, and its counts agree);
//! - the degenerate gate: a curve whose control points' box is no wider than the
//!   intersection tolerance on every axis (`SmTol::IsDegenerate`) skips tests 3 to 14;
//! - tests 3 and 4: the first (last) two control points within the pin's scaled zero of the
//!   end point ([`ShapeTest::StartPoles`], [`ShapeTest::EndPoles`]), except at a zero-speed
//!   tangent end (below);
//! - tests 6 and 8, at each inner knot held at least `degree` times (where the curve may turn
//!   a corner): the first derivative from either side shorter than `EFF_ZERO`
//!   ([`ShapeTest::NoTangent`]), or the two tangents more than the pin's one degree apart
//!   (`SM_CONTINUITY_ANGLE`, [`ShapeTest::Kink`]);
//! - test 12: a local least of the speed inside the curve below the tolerance
//!   ([`ShapeTest::Speed`]): a ten-thousandth of the control box's diagonal over the
//!   parameter length (the pin's `bounded_scale`);
//! - test 14: the radius of curvature below that tolerance ([`ShapeTest::Radius`]);
//! - test 15: the `degree + 1` control points of a span all within a tenth of the default zone
//!   of the first ([`ShapeTest::InnerPoles`], the pin's `HasInternalPole`).
//!
//! **Runs.** Between two knots held `degree` times the curve is `C^1`; at one it may turn
//! (tests 6 and 8). Tests 12 and 14 are decided run by run on the certified zeros of
//! [`Property::SpeedRate`] and [`Property::Radius`], as [`check_cubic`](crate::check_cubic)
//! decides them on its one span. A run's end at an inner knot is inside the curve: the speed
//! read there, from the run's side, is a least of the curve where it falls towards the knot,
//! and one below the tolerance fails test 12 (the pin's search finds it as a solution on that
//! span; only solutions at the curve's own ends are passed over).
//!
//! **Zero-speed tangent ends** (the pin's WR-668, `is_zero_speed_tangent_end` and
//! `zero_speed_radius_stretch`). An edge ending where its faces are tangent may stop there:
//! its last two control points coincide by construction, and its radius of curvature grows
//! from 0 as `rate |t - t_end|`, `rate = 2 |C''|³ / |C'' × C'''|`. The caller says which ends
//! are vertices of the curve's edge at which its faces are tangent ([`ShapeCheck`]'s
//! `ends`, [`EndSupport::FacesTangent`]); at such an end with coincident end control points and a second derivative
//! that does not vanish, test 3 (4) is passed over, and test 14 is not read over the stretch
//! where that growth puts the radius below the tolerance (`tol / rate`, kept only where the
//! radius at its far end is within half the tolerance of it, as the pin; where it is not
//! kept, the radius below the tolerance at the stop fails test 14, as the pin's solution
//! there does). Past the stretch the radius is still climbing through the tolerance: as far
//! again from the end is passed with it, and from there out it is proved at least the
//! tolerance on pieces growing geometrically from the end, until a piece is not
//! ([`ShapeCheck::cleared`]); the property search reads the rest. A regular curve
//! reparametrised to stop at the end (`C = G o h`, `h'(end) = 0`, as a kinked concave
//! N x N fill's rib edges, row `PF2421`) has `C'' x C''' = 0` there, so no such growth: its
//! radius tends to `G`'s, `3 |C''|^3 / |C'' x C''''|` (ruling 12-09), which, read enclosed
//! above the tolerance, is cleared the same way from twice the stretch the end's own
//! rounding stands for ([`ShapeCheck::limit_start`]); below it, test 14 fails at the end. The pin passes over only
//! the solutions within the stretch: a least of its sampled search in the second stretch
//! fails there and passes here. The pin's test 4 reads the start
//! pair's values (an upstream slip; a curve whose last two points coincide fails test 14 at
//! any tolerance away from a tangent end, `bug:curve-check-end-pair-reads-start-pair`); here
//! it reads the end pair, with the same tangent-end rule as test 3.
//!
//! **Zero-speed ends of a planar outline** (solidcore after tangency-labs/solidcraft#26442,
//! later than the pin: [`EndSupport::BoundsPlane`]). A font draws a letter with cubics whose
//! handle on a shared point is collapsed: the curve stops there, `P + 3u^2 a + u^3 b` near
//! it, its tangent the limit `a` and its radius growing from 0 as `u`, which no regular
//! curve through the same points does. The exact outline is the planar face's boundary, so
//! at a vertex of an edge that bounds a planar face (not where planes alone meet, whose
//! edge is a line) such an end is accepted whatever the angle between the faces, but only
//! on proof, never a threshold: the end leg is zero exactly and the next leg is not
//! (`C' = 0` and the limit tangent is that leg), and the radius is proved to grow at least
//! as `tol u / from` over the whole passed stretch ([`ShapeCheck::grows`], the solidcore
//! fix's `stretch_clears`), so a turn of the curve's own there is still found. Past it the
//! radius is cleared as at a tangent end. A pair that coincides only within the pin's zero
//! there is still a finding.
//!
//! **Basis.** Every reading is an interval enclosure, every search the certified property
//! search: nothing is sampled. The pin reads tests 12 and 14 from its sampled
//! `GlobalPropertyAnalysis`; a test the enclosures cannot settle answers
//! [`ShapeVerdict::Undecided`] with the reason, never a guess. The size behind the tolerance
//! is the diagonal of the pin's `CalculateBoundingBox`: the control points' box, or for one
//! span of degree 2 or 3 the box of its two halves' control points (as
//! [`check_cubic`](crate::check_cubic)). The pin's line case there (a straight one-span
//! curve boxed by its end points) is not ported, as in `check_cubic`: it differs only where
//! such a span runs past its ends, which a quadratic or cubic the pin takes for a line cannot
//! (it is linear in its parameter), and a quartic or higher can, the pin's box then not
//! holding it (`bug:line-bezier-box-from-its-ends`). The stretch of a tangent end is the pin's
//! floating-point reading (a place to stop looking, not a certificate): its owed proof is the
//! trims' `Owed::TrimShape` one.

use std::sync::Arc;

use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, bezier};

use crate::cubic::{Undecided, dot, point_sized, polygon_box, within, within_strict};
use crate::property::{charge_units, piece_units};
use crate::{Curve, Property, PropertyError, Zero};

/// Cosine of the pin's `SM_CONTINUITY_ANGLE` (one degree), as `AssertValid` writes it.
pub const COSINE_TOL: f64 = 0.999_847_695_156_391_3;

/// Test 15's zone ([`ShapeTest::InnerPoles`], the pin's `HasInternalPole`): a span whose
/// control points all lie within it of the first is an inner pole, and a curve no wider than
/// it is not tested for one. A tenth of the default zone, as the pin's `AssertValid` reads it.
/// Writers that cut a curve next to a vertex read it too, so that a span they write is not
/// one the check fails.
pub const INNER_POLE_ZONE: f64 = ZONE_DEFAULT / 10.0;

/// A test of the curve check on a NURBS curve ([`ShapeCheck::run`]), with the pin's
/// `AssertValid` number.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ShapeTest {
    /// Test 1: an end knot is not held `degree + 1` times (the knot vector is not clamped).
    EndKnots,
    /// Test 3: the first two control points coincide.
    StartPoles,
    /// Test 4: the last two control points coincide.
    EndPoles,
    /// Test 6: the first derivative vanishes on a side of an inner knot held `degree` times.
    NoTangent,
    /// Test 8: the tangent turns more than one degree at an inner knot held `degree` times.
    Kink,
    /// Test 12: the speed has a local least below the tolerance inside the curve.
    Speed,
    /// Test 14: the radius of curvature falls below the tolerance.
    Radius,
    /// Test 15: a span's control points all coincide.
    InnerPoles,
}

impl ShapeTest {
    /// The pin's `AssertValid` test number (a curve in space).
    #[must_use]
    pub const fn pin_test(self) -> u8 {
        match self {
            Self::EndKnots => 1,
            Self::StartPoles => 3,
            Self::EndPoles => 4,
            Self::NoTangent => 6,
            Self::Kink => 8,
            Self::Speed => 12,
            Self::Radius => 14,
            Self::InnerPoles => 15,
        }
    }
}

/// The check's verdict ([`ShapeCheck::run`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ShapeVerdict {
    /// Every test is proved to pass.
    Passes,
    /// A test is proved to fail (the first found), near the parameter `at`.
    Fails {
        /// The test.
        test: ShapeTest,
        /// Where (the curve's start for a test of the whole curve).
        at: f64,
    },
    /// No test is proved to fail, and this one (the first such) could not decide.
    Undecided {
        /// The test.
        test: ShapeTest,
        /// Why.
        why: Undecided,
    },
}

/// What a curve's edge says of one end of the curve ([`ShapeCheck::ends`], the pin's
/// `EdgeEnds`): whether a zero-speed end may stop there (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EndSupport {
    /// Not a vertex of the edge, or a vertex where neither rule below holds: a zero-speed end
    /// there fails tests 3 (4) and 14.
    Free,
    /// A vertex of the edge at which the edge's faces are tangent (the pin's
    /// `EdgeEnds::faces_tangent`, WR-668).
    FacesTangent,
    /// A vertex of an edge that bounds a planar face and is not where two or more planes alone
    /// meet (the pin's `EdgeEnds::bounds_plane`, solidcore after tangency-labs/solidcraft#26442):
    /// a planar outline drawn with a cubic whose handle on the end point is collapsed, as fonts
    /// draw letters. Held to the exact rule (module docs).
    BoundsPlane,
}

/// The curve check on a NURBS curve in space (module docs).
#[derive(Clone, Debug)]
pub struct ShapeCheck {
    /// The curve.
    pub curve: Arc<NurbsCurve<3>>,
    /// For the start (`[0]`) and the end (`[1]`): what the curve's edge says of it (the pin's
    /// `EdgeEnds`). `[EndSupport::Free; 2]` for a curve on no edge.
    pub ends: [EndSupport; 2],
    /// The resolution: its intersection tolerance is the degenerate gate's.
    pub res: Resolution,
}

impl ShapeCheck {
    /// The tests (module docs), in the pin's order; the first proved failure is the answer,
    /// otherwise the first undecided test, otherwise [`ShapeVerdict::Passes`].
    ///
    /// # Errors
    ///
    /// The property searches' (the budget, one unit a piece looked at, and the stop).
    pub fn run(&self, budget: &mut Budget, stop: &Stop) -> Result<ShapeVerdict, PropertyError> {
        self.scan(None, &mut |_, _| false, budget, stop)
    }

    /// [`run`](Self::run), where `pass(test, at)` may pass over a proved failure: the reading
    /// goes on past it as though it had passed. For a caller that can prove a reading is the
    /// curve's definition rather than a defect (the body check's true knees, PF2147); asked
    /// only of a failure, so a curve that passes costs what [`run`](Self::run) costs.
    ///
    /// # Errors
    ///
    /// As [`run`](Self::run).
    pub fn run_passing(
        &self,
        pass: &mut dyn FnMut(ShapeTest, f64) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<ShapeVerdict, PropertyError> {
        self.scan(None, pass, budget, stop)
    }

    /// Every failure the tests prove, in the pin's order (`AssertValid` with a report list,
    /// which the pin's cusp heal reads for each test 14 parameter, `heal::curve_cusps`):
    /// where [`run`](Self::run) answers with the first, this goes on past each, so a test
    /// read run by run (12, 14) gives one failure per run, and a corner test one per knot.
    /// An unclamped knot vector (test 1) ends the reading, as the other tests then read
    /// nothing meaningful. Undecided tests are not listed. Costs what [`run`](Self::run)
    /// costs on a curve that passes.
    ///
    /// # Errors
    ///
    /// As [`run`](Self::run).
    pub fn failures(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(ShapeTest, f64)>, PropertyError> {
        let mut all = Vec::new();
        let _ = self.scan(Some(&mut all), &mut |_, _| false, budget, stop)?;
        Ok(all)
    }

    /// [`run`](Self::run), or with `all` every failure pushed there and the reading carried
    /// on past it ([`failures`](Self::failures)).
    fn scan(
        &self,
        mut all: Option<&mut Vec<(ShapeTest, f64)>>,
        pass: &mut dyn FnMut(ShapeTest, f64) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<ShapeVerdict, PropertyError> {
        // `Some(verdict)` to answer with; `None` when `all` takes the failure, or `pass` passes
        // over it, and reading goes on
        let mut fail = |test: ShapeTest, at: f64| {
            if pass(test, at) {
                return None;
            }
            match all.as_deref_mut() {
                Some(list) => {
                    list.push((test, at));
                    None
                }
                None => Some(ShapeVerdict::Fails { test, at }),
            }
        };
        let c = &*self.curve;
        let domain = c.domain();
        let (lo_t, hi_t) = (domain.min(), domain.max());
        if !c.knot_vector().is_clamped() {
            let at = lo_t;
            return Ok(
                fail(ShapeTest::EndKnots, at).unwrap_or(ShapeVerdict::Fails {
                    test: ShapeTest::EndKnots,
                    at,
                }),
            );
        }
        let points: Vec<Point3> = c
            .points()
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let mut first_undecided: Option<(ShapeTest, Undecided)> = None;
        let mut note = |test: ShapeTest, why: Undecided| {
            first_undecided.get_or_insert((test, why));
        };
        let (lo, hi) = polygon_box(&points);
        let degenerate = point_sized(lo, hi, self.res.xsect().mm());
        if !degenerate {
            let curve = Curve::Nurbs(Arc::clone(&self.curve));
            let stops = [
                self.zero_speed_end(&points, 0),
                self.zero_speed_end(&points, 1),
            ];
            // Tests 3 and 4.
            let n = points.len();
            for (test, end, next, at, stopped) in [
                (ShapeTest::StartPoles, 0, 1, lo_t, stops[0]),
                (ShapeTest::EndPoles, n - 1, n - 2, hi_t, stops[1]),
            ] {
                let (Some(&e), Some(&x)) = (points.get(end), points.get(next)) else {
                    continue;
                };
                if stopped {
                    continue;
                }
                match within(e, x, EFF_ZERO * (1.0 + e.max_dimension())) {
                    Some(true) => {
                        if let Some(v) = fail(test, at) {
                            return Ok(v);
                        }
                    }
                    Some(false) => {}
                    None => note(test, Undecided::AtThreshold),
                }
            }

            // Tests 6 and 8 at the corners, which also cut the curve into runs.
            let p = c.degree();
            let mut cuts = vec![lo_t];
            for &k in distinct_inner(c.knots()) {
                if c.knot_vector().multiplicity(k) < p {
                    continue;
                }
                cuts.push(k);
                match corner(&curve, k) {
                    Corner::Smooth => {}
                    Corner::Fails(test) => {
                        if let Some(v) = fail(test, k) {
                            return Ok(v);
                        }
                    }
                    Corner::Undecided(test) => note(test, Undecided::Touch { at: k }),
                }
            }
            cuts.push(hi_t);

            // Tests 12 and 14, run by run.
            let size = box_diagonal(c, lo, hi);
            let tol = (size / domain.length()) / 10_000.0;
            let edge = EFF_ZERO * (1.0 + domain.length());
            let breaks: Vec<f64> = distinct_inner(c.knots()).copied().collect();
            for w in cuts.windows(2) {
                let [a, b] = *w else { continue };
                if a >= b {
                    continue;
                }
                let run = Run {
                    curve: &curve,
                    a,
                    b,
                    inner: [a > lo_t, b < hi_t],
                    edge,
                };
                let mut slow_at = None;
                match run.speed_test(tol, size, &breaks, budget, stop)? {
                    None => {}
                    Some(Verdict::Fails(at)) => {
                        if let Some(v) = fail(ShapeTest::Speed, at) {
                            return Ok(v);
                        }
                        slow_at = Some(at);
                    }
                    Some(Verdict::Undecided(why)) => note(ShapeTest::Speed, why),
                }
                let mut skip = [None; 2];
                for (end, at, here) in [(0, lo_t, a == lo_t), (1, hi_t, b == hi_t)] {
                    if !here || !stops.get(end).copied().unwrap_or(false) {
                        continue;
                    }
                    // the radius vanishes at a stopped end (`C''` does not); where it does not
                    // grow as the stretch reads, it is below the tolerance there
                    // (a reparametrised regular end, `C'' x C''' = 0`: its certified limit,
                    // [`ShapeCheck::limit_start`])
                    let from = self
                        .stretch(end, tol)
                        .map(|(s, local)| (2.0 * s, local))
                        .or_else(|| self.limit_start(end, tol));
                    // a planar end's passed stretch is proved to hold no turn of its own
                    // ([`ShapeCheck::grows`]); a tangent end's is the pin's reading, as it was
                    let from = match (from, self.ends.get(end)) {
                        (Some((from, local)), Some(EndSupport::BoundsPlane)) => {
                            Self::grows(&local, end, from, tol, budget, stop)?
                                .then_some((from, local))
                        }
                        (from, _) => from,
                    };
                    match from {
                        Some((from, local)) => {
                            let cleared =
                                Self::cleared(&local, end, from, (at, b - a), tol, budget, stop)?;
                            if let Some(slot) = skip.get_mut(end) {
                                *slot = Some(cleared);
                            }
                        }
                        None => {
                            if let Some(v) = fail(ShapeTest::Radius, at) {
                                return Ok(v);
                            }
                        }
                    }
                }
                match run.radius_test(tol, skip, slow_at, budget, stop)? {
                    None => {}
                    Some(Verdict::Fails(at)) => {
                        if let Some(v) = fail(ShapeTest::Radius, at) {
                            return Ok(v);
                        }
                    }
                    Some(Verdict::Undecided(why)) => note(ShapeTest::Radius, why),
                }
            }
        }

        // Test 15, unless the curve is degenerate at its tolerance.
        let pole_tol = INNER_POLE_ZONE;
        if !point_sized(lo, hi, pole_tol) {
            match inner_pole(c, &points, pole_tol) {
                Pole::At(at) => {
                    if let Some(v) = fail(ShapeTest::InnerPoles, at) {
                        return Ok(v);
                    }
                }
                Pole::Clear => {}
                Pole::Undecided => note(ShapeTest::InnerPoles, Undecided::AtThreshold),
            }
        }

        Ok(match first_undecided {
            None => ShapeVerdict::Passes,
            Some((test, why)) => ShapeVerdict::Undecided { test, why },
        })
    }

    /// Whether end `end` (0: start, 1: end) is a zero-speed end the curve may stop at (the
    /// pin's `is_zero_speed_tangent_end`, WR-668, and its planar case after
    /// tangency-labs/solidcraft#26442). At a [`EndSupport::FacesTangent`] end, as the pin: its
    /// two end control points within the scaled zero of the end, and the second derivative
    /// there longer than it. At an [`EndSupport::BoundsPlane`] end, exactly: the two end
    /// control points the same point (a zero leg, so `C' = 0` there exactly) and the next
    /// leg not (so `C''` is a positive multiple of it there and the limit tangent is that
    /// leg's direction, proved without a threshold); the pin's thresholds are not read.
    fn zero_speed_end(&self, points: &[Point3], end: usize) -> bool {
        let n = points.len();
        let support = self.ends.get(end).copied().unwrap_or(EndSupport::Free);
        if n < 3 || support == EndSupport::Free {
            return false;
        }
        let (i, j, k) = if end == 0 {
            (0, 1, 2)
        } else {
            (n - 1, n - 2, n - 3)
        };
        let (Some(&e), Some(&x), Some(&y)) = (points.get(i), points.get(j), points.get(k)) else {
            return false;
        };
        if support == EndSupport::BoundsPlane {
            return e == x && x != y;
        }
        let zero = EFF_ZERO * (1.0 + e.max_dimension());
        if e.distance(x) > zero {
            return false;
        }
        let d = self.curve.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        self.curve
            .derivs::<3>(t, side)
            .is_ok_and(|[_, _, d2]| norm(d2) > zero)
    }

    /// The stretch from end `end` over which the radius's growth from a zero-speed end keeps
    /// it below `tol` ([`zero_speed_stretch`] on the curve moved so the end's control point
    /// is the origin, #17744), with that moved curve; `None` where the radius does not grow
    /// so.
    fn stretch(&self, end: usize, tol: f64) -> Option<(f64, Curve)> {
        let local = self.moved(end)?;
        zero_speed_stretch(&local, end, tol).map(|s| (s, Curve::Nurbs(Arc::new(local))))
    }

    /// The curve moved so that its control point at end `end` is the origin (#17744).
    fn moved(&self, end: usize) -> Option<NurbsCurve<3>> {
        let c = &*self.curve;
        let pts = c.points();
        let o = if end == 0 { pts.first()? } else { pts.last()? };
        let moved: Vec<[f64; 3]> = pts
            .iter()
            .map(|p| [p[0] - o[0], p[1] - o[1], p[2] - o[2]])
            .collect();
        NurbsCurve::new(
            c.knot_vector().clone(),
            moved,
            c.weights().map(<[f64]>::to_vec),
        )
        .ok()
    }

    /// Where the radius's certified reading starts at the zero-speed end `end` of a curve
    /// whose radius has a finite limit there (ruling 12-09, row `PF2421`), with the curve
    /// moved to the end: a regular curve reparametrised to stop there (`C = G o h`,
    /// `h' = 0`), as a kinked concave N x N fill's rib edges leave `fa` and `fb`. Its `C''`
    /// and `C'''` are both along `G'`, so [`zero_speed_stretch`]'s growth does not apply
    /// (`C'' x C'''` within the pin's zero of it); its radius tends to `G`'s. Read on
    /// [`EndJet`]'s `A` (`C' = A / w^2`, the radius `|A|^3 / (w^2 |A x A'|)`), with `A = 0`
    /// at the end that limit is `3 |A'|^3 / (w^2 |A' x A'''|)` (for a polynomial curve
    /// `3 |C''|^3 / |C'' x C''''|`, `G`'s `|G'|^3 / |G' x G''|`), enclosed and kept only
    /// where it is above `tol`: otherwise the radius is below the tolerance at the end and
    /// test 14 fails there, as before.
    ///
    /// The reading starts twice the stretch the end's own rounding stands for, as
    /// [`zero_speed_stretch`]'s does: the pin's growth `tol w^2 |A' x A''| / (2 |A'|^3)` of
    /// the residual turn, or `(tol w^2 |A| |A'|)^(1/3) / |A'|` where the end's speed (within
    /// the scaled zero that made it a zero-speed end) would hold the radius below `tol`,
    /// whichever is longer; [`cleared`](Self::cleared) proves the radius from there. Only
    /// for an end already accepted as a tangent zero-speed end (the caller's) and a curve
    /// [`EndJet`] reads; `None` otherwise. The short piece before it is the same
    /// floating-point reading as the stretch's, owed the same proof (module docs).
    fn limit_start(&self, end: usize, tol: f64) -> Option<(f64, Curve)> {
        let local = self.moved(end)?;
        let d = local.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        // the pin's reading of the turn: zero ([`zero_speed_stretch`]'s gate)
        let [_, _, d2, d3] = local.derivs::<4>(t, side).ok()?;
        let d2_len = norm(d2);
        if norm(cross(d2, d3)) > EFF_ZERO * d2_len * d2_len {
            return None;
        }
        let jet = EndJet::of(&local, end)?;
        let [a0, a1, a2, a3] = [0, 1, 2, 3].map(|k| jet.a.get(k).copied().unwrap_or(ZERO3));
        let w0 = jet.w.first().copied().unwrap_or_else(|| Ivl::from(1.0));
        let len = |v: Vec3<Ivl>| dot(v, v).sqrt();
        let (speed, bend) = (len(a0), len(a1));
        let cube = bend * bend * bend;
        let w2 = w0 * w0;
        // the limit 3 |A'|^3 / (w^2 |A' x A'''|) above tol
        let limit_clears =
            (Ivl::from(3.0) * cube - Ivl::from(tol) * w2 * len(cross_ivl(a1, a3))).lo > 0.0;
        if !limit_clears || bend.lo <= 0.0 {
            return None;
        }
        let turn = len(cross_ivl(a1, a2));
        let by_turn = (Ivl::from(tol) * w2 * turn / (Ivl::from(2.0) * cube)).hi;
        let by_speed = scx_num::fmath::cbrt((Ivl::from(tol) * w2 * speed * bend).hi) / bend.lo;
        let from = 2.0 * by_turn.max(by_speed);
        (from.is_finite() && from > 0.0 && from < d.length())
            .then_some((from, Curve::Nurbs(Arc::new(local))))
    }

    /// Whether the radius grows from the exactly stopped end `end` of `local` (the curve moved
    /// to the end, its end leg zero: [`EndSupport::BoundsPlane`]) at least as `tol u / from`
    /// over the whole passed stretch `0 <= u <= from` (`u` the distance from the end): the
    /// curve turns there only as its zero-speed end makes it, so a turn of its own inside the
    /// stretch is still found (the pin's `stretch_clears`, whose pieces ask `tol near /
    /// (2 stretch)`, the same bound at `from` twice the stretch). On [`EndJet`]'s Taylor
    /// polynomials: with `A(end) = 0` (exactly, by the zero leg) `|A| = u |e(u)|` and
    /// `|A x A'| = u^2 |v'(u)|` (`v`'s constant term vanishes exactly, module docs of
    /// [`cleared`](Self::cleared)), so the radius is `u |e|^3 / (w^2 |v'|)` and the bound
    /// holds on a piece where `from |e|^3 >= tol w^2 |v'|`, read by interval Horner over the
    /// piece, from 0 on: no threshold and no sliver left out. Pieces are halved where not
    /// proved, one unit of the budget each, within the pin's bounds ([`GROWS_PIECES`],
    /// [`GROWS_HALVINGS`]); `false` where a piece is not proved within them, or for a curve
    /// [`EndJet`] does not read.
    fn grows(
        local: &Curve,
        end: usize,
        from: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PropertyError> {
        let Curve::Nurbs(n) = local else {
            return Ok(false);
        };
        let Some(jet) = EndJet::of(n, end) else {
            return Ok(false);
        };
        let series = jet.series();
        let terms = jet.terms;
        let v = series.v.get(1..2 * terms).unwrap_or(&[]);
        let e = series.e.get(..terms).unwrap_or(&series.e);
        let mut pieces = vec![(0.0, from, 0usize)];
        let mut read = 0usize;
        while let Some((a, b, depth)) = pieces.pop() {
            read += 1;
            if read > GROWS_PIECES {
                return Ok(false);
            }
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let u = Ivl::new(a, b);
            let ev = horner(e, u);
            let vv = horner(v, u);
            let wv = series
                .omega
                .iter()
                .rev()
                .fold(Ivl::from(0.0), |acc, &c| acc * u + c);
            let bend = Ivl::from(dot(ev, ev).sqrt().lo);
            let turn = Ivl::from(dot(vv, vv).sqrt().hi);
            let w_hi = Ivl::from(wv.lo.abs().max(wv.hi.abs()));
            let proved = bend.lo > 0.0
                && wv.lo > 0.0
                && (Ivl::from(from) * bend * bend * bend - Ivl::from(tol) * w_hi * w_hi * turn).lo
                    >= 0.0;
            if proved {
                continue;
            }
            let m = 0.5 * (a + b);
            if depth >= GROWS_HALVINGS || !(a < m && m < b) {
                return Ok(false);
            }
            pieces.push((a, m, depth + 1));
            pieces.push((m, b, depth + 1));
        }
        Ok(true)
    }

    /// How far from the stopped end `end` the radius is passed: from `from` (twice the
    /// stretch: its growth, the pin's passed solutions and the climb through the tolerance,
    /// module docs; or [`limit_start`](Self::limit_start)'s), the radius proved at least `tol`
    /// piece by piece, each piece `1/16` longer than its distance from the end, out to the
    /// first inner knot (or `reach`). Stops at the first piece not proved.
    ///
    /// The property search cannot read the radius there: its enclosure of `tol κ - 1`
    /// divides by `|C'|³`, which falls as the cube of the distance to the stop, and the
    /// enclosure of `C' × C''` over a piece is as wide as the piece times `|C''|²` while the
    /// cross product itself is of the order of the distance squared (a cubic stopped at its
    /// start, stretch 1.6e-6: 2.7M pieces from 3.3e-6 on). Here the first span is read as
    /// Taylor polynomials at the end ([`EndJet`]: `C' = A / w^2`, `A = C'` and `w = 1` for a
    /// polynomial curve), on `local` (the curve moved to the end): with `u` the distance
    /// from the end, `A(u) = A(end) + u e(u)` and `A(u) × A'(u) = A(end) × A'(u) + u v(u)`,
    /// `v = e × A'` multiplied out as polynomials (its constant term `A' × A'` vanishes
    /// exactly, each pair of terms taken together), so the radius
    /// `|A|^3 / (w^2 |A × A'|)` is at least `tol` on a piece where
    /// `(u |e| - |A(end)|)³ >= tol w^2 (u |v| + |A(end)| |A'|)`, each read by interval Horner
    /// over the piece (the jet's enclosures at the end carry every rounding). At most
    /// `16 ln(reach / from) + 1` pieces, one unit of the budget each (and a poll of the
    /// stop). A curve [`EndJet`] does not read is not read so: its radius is searched from
    /// `from`.
    fn cleared(
        local: &Curve,
        end: usize,
        from: f64,
        (t_end, reach): (f64, f64),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, PropertyError> {
        let mut x = from;
        let Curve::Nurbs(n) = local else {
            return Ok(x.min(reach));
        };
        let Some(jet) = EndJet::of(n, end) else {
            return Ok(x.min(reach));
        };
        let terms = jet.terms;
        // the first span from the end
        let span = distinct_inner(n.knots())
            .map(|&k| (k - t_end).abs())
            .fold(reach, f64::min);
        let Series { e, f, v, omega } = jet.series();
        // |A(end)|: within the scaled zero, not always 0 (the end's two control points
        // coincide within it)
        let d0 = jet.a.first().copied().unwrap_or(ZERO3);
        let start = Ivl::from(dot(d0, d0).sqrt().hi);
        while x < span {
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let y = (x * (1.0 + 1.0 / 16.0)).min(span);
            let u = Ivl::new(x, y);
            let ev = horner(e.get(..terms).unwrap_or(&e), u);
            let vv = horner(v.get(..2 * terms).unwrap_or(&v), u);
            let fv = horner(f.get(..terms).unwrap_or(&f), u);
            let wv = omega
                .iter()
                .rev()
                .fold(Ivl::from(0.0), |acc, &c| acc * u + c);
            let w_hi = Ivl::from(wv.lo.abs().max(wv.hi.abs()));
            let norm_hi = |v: Vec3<Ivl>| Ivl::from(dot(v, v).sqrt().hi);
            // |A| >= u |e| - |A(end)|, |A × A'| <= u |v| + |A(end)| |A'|
            let speed = u * Ivl::from(dot(ev, ev).sqrt().lo) - start;
            let least = Ivl::from(speed.lo);
            let most = (u * norm_hi(vv) + start * norm_hi(fv)) * w_hi * w_hi;
            let clears = speed.lo > 0.0
                && wv.lo > 0.0
                && most.hi.is_finite()
                && (least * least * least - Ivl::from(tol) * Ivl::from(most.hi)).lo >= 0.0;
            if !clears {
                break;
            }
            x = y;
        }
        Ok(x.min(reach))
    }
}

/// The zero vector in intervals.
const ZERO3: Vec3<Ivl> = Vec3 {
    x: Ivl::new(0.0, 0.0),
    y: Ivl::new(0.0, 0.0),
    z: Ivl::new(0.0, 0.0),
};

/// The Taylor data at a stopped end of a curve ([`ShapeCheck::cleared`]), along the
/// distance from the end (signs turned at the end `1`): `a[k]`, the `k`-th derivative of
/// `A = w P' - w' P` (`P` the weighted points' curve, `w` the weights', so
/// `C' = A / w^2`; `A = C'` for a polynomial curve), and `w[m]`, the weight's `m`-th
/// derivative (`[1]` for a polynomial curve). Both polynomials on the first span, so the
/// terms are their whole Taylor expansions there.
struct EndJet {
    a: [Vec3<Ivl>; TAYLOR_ORDER],
    w: Vec<Ivl>,
    /// The terms of `a` that can be other than 0 on the first span: `A`'s degree plus 1
    /// (a polynomial curve's degree; twice a rational one's less 1), at most
    /// [`TAYLOR_ORDER`] and at least 1.
    terms: usize,
}

impl EndJet {
    /// The jet of `n` at its end `end` (0: start, 1: end), enclosed; `None` for a curve whose
    /// `A` is of degree past the terms kept ([`TAYLOR_ORDER`]: a polynomial curve's degree,
    /// twice a rational one's).
    fn of(n: &NurbsCurve<3>, end: usize) -> Option<Self> {
        let p = n.degree();
        let d = n.domain();
        let (t, side) = if end == 0 {
            (d.min(), Approach::Above)
        } else {
            (d.max(), Approach::Below)
        };
        // along the distance from the end at `1`: the k-th derivative times (-1)^k
        let turn = |k: usize| Ivl::from(if end == 1 && k % 2 == 1 { -1.0 } else { 1.0 });
        let mut a = [ZERO3; TAYLOR_ORDER];
        let Some(weighted) = n.weighted_points() else {
            if p > TAYLOR_ORDER {
                return None;
            }
            let (_, c) = n.jet_over::<Ivl, TAYLOR_ORDER>(Ivl::from(t), side);
            for (k, (ak, ck)) in a.iter_mut().zip(c).enumerate() {
                let [x, y, z] = ck;
                *ak = scale(Vec3::new(x, y, z), turn(k + 1));
            }
            return Some(Self {
                a,
                w: vec![Ivl::from(1.0)],
                terms: p.max(1),
            });
        };
        if 2 * p > TAYLOR_ORDER {
            return None;
        }
        let weights = n.weights()?;
        let hom: Vec<[f64; 4]> = weighted
            .iter()
            .zip(weights)
            .map(|(q, &w)| [q[0], q[1], q[2], w])
            .collect();
        let h = NurbsCurve::<4>::new(n.knot_vector().clone(), hom, None).ok()?;
        let (h0, hd) = h.jet_over::<Ivl, TAYLOR_ORDER>(Ivl::from(t), side);
        // H^(m), m = 0..=TAYLOR_ORDER, along the distance
        let hm = |m: usize| -> [Ivl; 4] {
            let raw = if m == 0 {
                h0
            } else {
                hd.get(m - 1).copied().unwrap_or([Ivl::new(0.0, 0.0); 4])
            };
            raw.map(|c| c * turn(m))
        };
        let pv = |m: usize| {
            let [x, y, z, _] = hm(m);
            Vec3::new(x, y, z)
        };
        let wv = |m: usize| {
            let [_, _, _, w] = hm(m);
            w
        };
        // A^(k) = sum_j C(k, j) (w^(j) P^(k-j+1) - w^(j+1) P^(k-j))
        for (k, ak) in a.iter_mut().enumerate() {
            let mut sum = ZERO3;
            let mut binom = Ivl::from(1.0);
            for j in 0..=k {
                let term = add(
                    scale(pv(k - j + 1), wv(j)),
                    scale(pv(k - j), Ivl::from(-1.0) * wv(j + 1)),
                );
                sum = add(sum, scale(term, binom));
                binom = binom * Ivl::from((k - j) as f64) / Ivl::from((j + 1) as f64);
            }
            *ak = sum;
        }
        Some(Self {
            a,
            w: (0..=p).map(wv).collect(),
            terms: (2 * p).saturating_sub(1).max(1),
        })
    }
}

/// [`EndJet`]'s terms as the radius readings take them ([`ShapeCheck::cleared`],
/// [`ShapeCheck::grows`]), along the distance `u` from the end: `A(u) = A(end) + u e(u)`,
/// `A'(u) = f(u)`, `A(u) x A'(u) = A(end) x f(u) + u v(u)`, and the weight `w(u) = omega(u)`.
struct Series {
    /// `e_i = D[i+1] / (i+1)!`.
    e: [Vec3<Ivl>; TAYLOR_ORDER],
    /// `f_i = D[i+1] / i!`.
    f: [Vec3<Ivl>; TAYLOR_ORDER],
    /// `v = e x f` multiplied out, its constant term exactly 0.
    v: [Vec3<Ivl>; 2 * TAYLOR_ORDER],
    /// The weight's `w^(m) / m!`.
    omega: Vec<Ivl>,
}

impl EndJet {
    /// The jet's [`Series`].
    fn series(&self) -> Series {
        let (d, terms) = (&self.a, self.terms);
        let factorial = |n: usize| (1..=n).fold(Ivl::from(1.0), |acc, k| acc * Ivl::from(k as f64));
        // e_i = D[i+1] / (i+1)!, f_i = D[i+1] / i!, the weight's ω_m = w^(m) / m!
        let mut e = [ZERO3; TAYLOR_ORDER];
        let mut f = [ZERO3; TAYLOR_ORDER];
        // perf: only the terms `A` has (`terms`), not all TAYLOR_ORDER
        for i in 0..terms - 1 {
            let di = d.get(i + 1).copied().unwrap_or(ZERO3);
            if let Some(fi) = f.get_mut(i) {
                *fi = scale(di, Ivl::from(1.0) / factorial(i));
            }
            if let Some(ei) = e.get_mut(i) {
                *ei = scale(di, Ivl::from(1.0) / factorial(i + 1));
            }
        }
        let omega: Vec<Ivl> = self
            .w
            .iter()
            .enumerate()
            .map(|(m, &w)| w / factorial(m))
            .collect();
        // v_k = sum over i + j = k of e_i x f_j, each pair i < j taken together:
        // e_i x f_j + e_j x f_i = D[i+1] x D[j+1] (j - i) / ((i+1)! (j+1)!), and i = j is 0
        // (a vector crossed with itself, exactly: so `v`'s constant term and the residual
        // turn's are read without the width of an enclosure crossed with itself)
        let mut v = [ZERO3; 2 * TAYLOR_ORDER];
        for i in 0..terms - 1 {
            for j in i + 1..terms - 1 {
                let (Some(&di), Some(&dj)) = (d.get(i + 1), d.get(j + 1)) else {
                    continue;
                };
                let c = Ivl::from((j - i) as f64) / (factorial(i + 1) * factorial(j + 1));
                if let Some(vk) = v.get_mut(i + j) {
                    *vk = add(*vk, scale(cross_ivl(di, dj), c));
                }
            }
        }
        Series { e, f, v, omega }
    }
}

/// The most pieces [`ShapeCheck::grows`] reads before it gives up, and the most times it
/// halves one: the pin's `trim_image::MAX_PIECES` and `MAX_HALVINGS`, the bounds of its own
/// radius certificate over a zero-speed stretch (`radius_clears_on_surface`,
/// `radius_clears_in_space`).
const GROWS_PIECES: usize = 4096;
/// See [`GROWS_PIECES`].
const GROWS_HALVINGS: usize = 64;

/// The terms the Taylor reading of a stopped end takes ([`ShapeCheck::cleared`]): a
/// polynomial curve of degree up to this, a rational one up to half of it (its `A` is of
/// degree below twice the curve's). Within the evaluator's [`scx_nurbs::MAX_ORDER`].
const TAYLOR_ORDER: usize = 24;

/// The zero-speed stretch at end `end` (0: the start, 1: the end) of `local`, a curve in
/// the plane or in space moved so that its end control point there is the origin (the pin's
/// `zero_speed_radius_stretch`, the fork's WR-668 `sm_ZeroSpeedRadiusStretch`, #17744): with
/// the second and third derivatives `C''`, `C'''` at the end, the radius of curvature grows
/// from it as `rate |t - t_end|`, `rate = 2 |C''|^3 / |C'' x C'''|`, so it stays below `tol`
/// over `tol / rate`. `None` where it does not grow so: `|C'' x C'''|` is within
/// `EFF_ZERO |C''|^2` of 0, the stretch is not shorter than the curve's domain, or the radius
/// at the stretch's far end (read from above) is off `tol` by more than half of it. A curve
/// of a dimension other than 2 or 3 has none.
///
/// One reading for the UV trims of the body check (`scx-check`, on the trim mapped by its
/// surface's metric) and for [`ShapeCheck`] on a curve in space. The caller decides that the
/// end is a zero-speed one (its two end control points coincide and `C''` does not vanish)
/// and that it is a tangent end of its edge. It is the pin's floating-point reading, a place
/// to stop looking, not a certificate: the proof owed is `Owed::TrimShape`'s.
#[must_use]
pub fn zero_speed_stretch<const D: usize>(
    local: &NurbsCurve<D>,
    end: usize,
    tol: f64,
) -> Option<f64> {
    let d = local.domain();
    let (t, side) = if end == 0 {
        (d.min(), Approach::Above)
    } else {
        (d.max(), Approach::Below)
    };
    let [_, _, d2, d3] = local.derivs::<4>(t, side).ok()?;
    let turn = wedge(d2, d3)?;
    let d2_len = length(d2);
    if turn <= EFF_ZERO * d2_len * d2_len {
        return None;
    }
    let stretch = tol * turn / (2.0 * d2_len * d2_len * d2_len);
    if stretch.partial_cmp(&d.length()) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let at = if end == 0 { t + stretch } else { t - stretch };
    let [_, a1, a2] = local.derivs::<3>(at, Approach::Above).ok()?;
    let speed = length(a1);
    let at_wedge = wedge(a1, a2)?;
    if at_wedge.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    ((speed * speed * speed / at_wedge - tol).abs() <= 0.5 * tol).then_some(stretch)
}

/// The length of `v`: `hypot` in the plane, the root of the sum of squares in space.
fn length<const D: usize>(v: [f64; D]) -> f64 {
    match *v.as_slice() {
        [x, y] => hypot(x, y),
        _ => v.iter().fold(0.0, |acc, x| acc + x * x).sqrt(),
    }
}

/// `|a x b|` in the plane or in space; `None` in any other dimension.
fn wedge<const D: usize>(a: [f64; D], b: [f64; D]) -> Option<f64> {
    match (a.as_slice(), b.as_slice()) {
        (&[a0, a1], &[b0, b1]) => Some((a0 * b1 - a1 * b0).abs()),
        (&[a0, a1, a2], &[b0, b1, b2]) => Some(norm(cross([a0, a1, a2], [b0, b1, b2]))),
        _ => None,
    }
}

fn scale(v: Vec3<Ivl>, k: Ivl) -> Vec3<Ivl> {
    Vec3::new(v.x * k, v.y * k, v.z * k)
}

fn add(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

fn cross_ivl(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}

/// `sum c[k] u^k`, by Horner's rule.
fn horner(c: &[Vec3<Ivl>], u: Ivl) -> Vec3<Ivl> {
    let zero = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
    c.iter().rev().fold(zero, |acc, &ck| add(scale(acc, u), ck))
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The diagonal of the pin's `CalculateBoundingBox` of the curve (module docs): one span of
/// degree 2 or 3 halved at its middle (in homogeneous coordinates, as the pin splits it),
/// otherwise the control points' box `lo`, `hi`.
pub(crate) fn box_diagonal(c: &NurbsCurve<3>, lo: Point3, hi: Point3) -> f64 {
    let p = c.degree();
    if !(2..=3).contains(&p) || c.knots().len() != 2 * (p + 1) {
        return (hi - lo).length();
    }
    let homogeneous: Vec<[f64; 4]> = match c.weights() {
        None => c.points().iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
        Some(w) => c
            .points()
            .iter()
            .zip(w)
            .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
            .collect(),
    };
    let Ok((a, b)) = bezier::split(&homogeneous, 0.5) else {
        return (hi - lo).length();
    };
    let halves: Vec<Point3> = a
        .iter()
        .chain(&b)
        .map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w))
        .collect();
    let (lo, hi) = polygon_box(&halves);
    (hi - lo).length()
}

/// The distinct inner knots, in order.
fn distinct_inner(knots: &[f64]) -> impl Iterator<Item = &f64> {
    let (first, last) = (knots.first().copied(), knots.last().copied());
    let mut prev: Option<f64> = None;
    knots.iter().filter(move |&&k| {
        let fresh = prev != Some(k) && Some(k) != first && Some(k) != last;
        prev = Some(k);
        fresh
    })
}

/// The inner knots of `curve` held at least its degree times (where it may turn a corner) at
/// which tests 6 and 8 do not pass: the tangents either side are proved more than
/// [`COSINE_TOL`]'s angle apart or not proved within it, or one is not proved longer than
/// `EFF_ZERO`. The body check reads each as a finding or an undecided test; a writer that may
/// leave such a joint where its curve is smooth (a trace's chords about a tight bend) reads
/// it to refit the joint away (`scx_ssi`'s compaction, row PF2836). In order; empty for a
/// curve that is not a NURBS curve. Each knot costs the two one-sided enclosed tangents the
/// check reads there.
#[must_use]
pub fn unsmooth_corners(curve: &Curve) -> Vec<f64> {
    let Curve::Nurbs(c) = curve else {
        return Vec::new();
    };
    let p = c.degree();
    distinct_inner(c.knots())
        .copied()
        .filter(|&k| {
            c.knot_vector().multiplicity(k) >= p && !matches!(corner(curve, k), Corner::Smooth)
        })
        .collect()
}

/// A test's answer when it does not pass.
enum Verdict {
    /// Proved to fail near this parameter.
    Fails(f64),
    Undecided(Undecided),
}

/// What the tests at an inner knot held `degree` times found.
enum Corner {
    Smooth,
    Fails(ShapeTest),
    Undecided(ShapeTest),
}

/// Tests 6 and 8 at the knot `k`: each side's tangent enclosed.
fn corner(curve: &Curve, k: f64) -> Corner {
    let below = first_derivative(curve, k, Approach::Below);
    let above = first_derivative(curve, k, Approach::Above);
    let (sb, sa) = (dot(below, below).sqrt(), dot(above, above).sqrt());
    if sb.hi < EFF_ZERO || sa.hi < EFF_ZERO {
        return Corner::Fails(ShapeTest::NoTangent);
    }
    if sb.lo < EFF_ZERO || sa.lo < EFF_ZERO {
        return Corner::Undecided(ShapeTest::NoTangent);
    }
    let cos = dot(below, above) / (sb * sa);
    if cos.hi < COSINE_TOL {
        Corner::Fails(ShapeTest::Kink)
    } else if cos.lo < COSINE_TOL {
        Corner::Undecided(ShapeTest::Kink)
    } else {
        Corner::Smooth
    }
}

/// The enclosed first and second derivatives at `t`, from `side`.
fn derivs(curve: &Curve, t: f64, side: Approach) -> (Vec3<Ivl>, Vec3<Ivl>) {
    let j = curve.jet_over::<Ivl, 2>(Ivl::from(t), side);
    let [d1, d2] = j.d;
    (d1, d2)
}

fn first_derivative(curve: &Curve, t: f64, side: Approach) -> Vec3<Ivl> {
    derivs(curve, t, side).0
}

/// A run of the curve between two cuts, `C^1` inside.
struct Run<'a> {
    curve: &'a Curve,
    a: f64,
    b: f64,
    /// Whether the run's start (end) is an inner knot, not an end of the curve.
    inner: [bool; 2],
    /// How near the curve's own ends a least is passed over (the pin's
    /// `EFF_ZERO (1 + domain length)`).
    edge: f64,
}

impl Run<'_> {
    /// The side a reading at `t` is taken from: into the run.
    fn side(&self, t: f64) -> Approach {
        if t >= self.b {
            Approach::Below
        } else {
            Approach::Above
        }
    }

    fn speed(&self, t: f64) -> Ivl {
        let (d1, _) = derivs(self.curve, t, self.side(t));
        dot(d1, d1).sqrt()
    }

    fn speed_rate(&self, t: f64) -> Ivl {
        let (d1, d2) = derivs(self.curve, t, self.side(t));
        dot(d1, d2) / dot(d1, d1).sqrt()
    }

    fn radius_excess(&self, t: f64, tol: f64) -> Ivl {
        let (d1, d2) = derivs(self.curve, t, self.side(t));
        let c = Vec3::new(
            d1.y * d2.z - d1.z * d2.y,
            d1.z * d2.x - d1.x * d2.z,
            d1.x * d2.y - d1.y * d2.x,
        );
        let s = dot(d1, d1).sqrt();
        Ivl::from(tol) * (dot(c, c).sqrt() / (s * s * s)) - Ivl::from(1.0)
    }

    /// Test 12 on the run (as [`check_cubic`](crate::check_cubic)'s, which it generalises):
    /// the speed's stationary places are the zeros of [`Property::SpeedRate`]; a proved
    /// least below `tol` fails, one not separated or a flat stretch below both ends' speed
    /// fails, else is undecided. A run end at an inner knot is a least of the curve where the
    /// speed falls towards it, and fails below `tol`.
    fn speed_test(
        &self,
        tol: f64,
        size: f64,
        breaks: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Verdict>, PropertyError> {
        let (a, b) = (self.a, self.b);
        let mut undecided = None;
        // the run's inner ends
        for (inner, t, sign) in [(self.inner[0], a, 1.0), (self.inner[1], b, -1.0)] {
            if !inner {
                continue;
            }
            let s = self.speed(t);
            if s.lo >= tol {
                continue;
            }
            // falling towards the knot: the rate into the run, signed, positive
            let rising_away = self.speed_rate(t) * Ivl::from(sign);
            if rising_away.lo > 0.0 && s.hi < tol {
                return Ok(Some(Verdict::Fails(t)));
            }
            if rising_away.hi >= 0.0 {
                undecided.get_or_insert(Undecided::Touch { at: t });
            }
        }
        // The search leaves out the bands at the curve's own ends where a least is passed
        // over: at a zero-speed end the rate's enclosure, `C' · C'' / |C'|`, has no bound on a
        // piece that holds the end.
        let lo_cut = if self.inner[0] { a } else { a + self.edge };
        let hi_cut = if self.inner[1] { b } else { b - self.edge };
        let Some(over) = Extent1d::new(lo_cut, hi_cut) else {
            return Ok(undecided.map(Verdict::Undecided));
        };
        let rate_tol = EFF_ZERO * (1.0 + size);
        let ends = self.speed(a).lo.min(self.speed(b).lo);
        let below_ends = |s: Ivl| s.hi < tol && s.hi < ends;
        // A stationary place where the speed is at least `tol` is passed over below, so the
        // search looks only where it is not proved to be ([`Run::slow_pieces`]); each
        // piece's first reading is taken from its start, which no zero lies between and the
        // zero before it (perf: the search on a curve of near-constant speed, a traced
        // contact line, halves each span to the rounding; this reads each span once).
        let mut zeros = Vec::new();
        for (from, to) in self.slow_pieces(over, breaks, tol, budget, stop)? {
            let Some(piece) = Extent1d::new(from, to) else {
                continue;
            };
            let found =
                self.curve
                    .property_zeros(piece, Property::SpeedRate, rate_tol, budget, stop)?;
            zeros.push((from, found));
        }
        for (from, found) in zeros {
            let mut prev = from;
            for z in &found {
                let (za, zb) = (z.start().max(lo_cut), z.end().min(hi_cut));
                if za > zb {
                    prev = z.end();
                    continue;
                }
                let s = match *z {
                    Zero::At(t) | Zero::Near(t) => self.speed(t),
                    Zero::Along(_) => {
                        let slack = Ivl::new(-rate_tol * (zb - za), rate_tol * (zb - za));
                        self.speed(za).hull(self.speed(zb)) + slack
                    }
                };
                if s.lo >= tol {
                    prev = z.end();
                    continue;
                }
                if below_ends(s) {
                    return Ok(Some(Verdict::Fails(z.start())));
                }
                match *z {
                    Zero::At(t) => {
                        let before = self.speed_rate(0.5 * prev + 0.5 * t);
                        if before.hi < 0.0 {
                            if s.hi < tol {
                                return Ok(Some(Verdict::Fails(t)));
                            }
                            undecided.get_or_insert(Undecided::AtThreshold);
                        } else if before.lo <= 0.0 {
                            undecided.get_or_insert(Undecided::Touch { at: t });
                        }
                    }
                    Zero::Near(t) => {
                        undecided.get_or_insert(Undecided::Touch { at: t });
                    }
                    Zero::Along(e) => {
                        undecided.get_or_insert(Undecided::Flat { over: e });
                    }
                }
                prev = z.end();
            }
        }
        Ok(undecided.map(Verdict::Undecided))
    }

    /// The stretches of `over` where the speed is not proved at least `tol`, in order, those
    /// that meet joined: `over` cut at the curve's `breaks`, and a piece proved where the
    /// first derivative's enclosure over it ([`Curve::enclose_derivs_over`], the hodograph's
    /// hull) along its own middle direction is at least `tol` (`|C'| >= u . C'` for a unit
    /// `u`). [`piece_units`] of the budget a piece.
    fn slow_pieces(
        &self,
        over: Extent1d,
        breaks: &[f64],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(f64, f64)>, PropertyError> {
        let (lo, hi) = (over.min(), over.max());
        let mut cuts = vec![lo];
        cuts.extend(breaks.iter().copied().filter(|&k| k > lo && k < hi));
        cuts.push(hi);
        let mut out: Vec<(f64, f64)> = Vec::new();
        let units = piece_units(self.curve);
        for w in cuts.windows(2) {
            let [x, y] = *w else { continue };
            charge_units(budget, stop, units)?;
            if self.fast_over(x, y, tol) {
                continue;
            }
            match out.last_mut() {
                Some((_, end)) if *end == x => *end = y,
                _ => out.push((x, y)),
            }
        }
        Ok(out)
    }

    /// Whether the speed over `[x, y]` is proved at least `tol` ([`Run::slow_pieces`]).
    fn fast_over(&self, x: f64, y: f64, tol: f64) -> bool {
        let [d] = self.curve.enclose_derivs_over::<1>(Ivl::new(x, y)).d;
        let mid = [d.x.mid(), d.y.mid(), d.z.mid()];
        let len = norm(mid);
        if !(len.is_finite() && len > 0.0) {
            return false;
        }
        let u = Vec3::new(Ivl::from(mid[0]), Ivl::from(mid[1]), Ivl::from(mid[2]));
        let along = dot(u, d) / dot(u, u).sqrt();
        along.lo >= tol
    }

    /// Test 14 on the run, less the stretches `skip` at the curve's stopped ends
    /// ([`ShapeCheck::cleared`]): `tol κ - 1` ([`Property::Radius`]) keeps one sign between its
    /// zeros; a proved crossing fails, and so does a gap whose middle reads a radius below
    /// `tol`.
    fn radius_test(
        &self,
        tol: f64,
        skip: [Option<f64>; 2],
        slow_at: Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Verdict>, PropertyError> {
        let a = self.a + skip[0].unwrap_or(0.0);
        let b = self.b - skip[1].unwrap_or(0.0);
        if a >= b {
            return Ok(None);
        }
        // Where test 12 failed inside the run (a least of the speed below its tolerance, a
        // cusp where it is zero), the radius `|C'|^3 / |C' x C''|` there is read first: one
        // proved below the tolerance (there or just beside it) is the run's failure (the test
        // reports one a run). The
        // search would otherwise split towards a zero of `C'`, where the enclosure of the
        // curvature has no bound, until the budget runs out (PF2148).
        if let Some(t) = slow_at {
            // at a zero of `C'` the enclosure has no bound: the points beside it are read too
            let w = b - a;
            for d in [0.0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-3, -1e-3] {
                let u = t + d * w;
                if u > a && u < b && self.radius_excess(u, tol).lo > 0.0 {
                    return Ok(Some(Verdict::Fails(u)));
                }
            }
        }
        let Some(over) = Extent1d::new(a, b) else {
            return Ok(None);
        };
        // A radius proved below the tolerance where it is read is the run's failure, so the
        // search ends at the first ([`Curve::property_zeros_to_positive`], row `PF3293`).
        let zeros = self.curve.property_zeros_to_positive(
            over,
            Property::Radius(tol),
            EFF_ZERO,
            budget,
            stop,
        )?;
        let kept = zeros.as_slice();
        if let Some(z) = kept.iter().find(|z| matches!(z, Zero::At(_))) {
            return Ok(Some(Verdict::Fails(z.start())));
        }
        let mut undecided = None;
        let (mut from, to) = (a, b);
        let mut gaps = Vec::with_capacity(kept.len() + 1);
        for z in kept {
            gaps.push((from, z.start()));
            from = z.end();
            undecided.get_or_insert(match *z {
                Zero::Along(e) => Undecided::Flat { over: e },
                Zero::At(t) | Zero::Near(t) => Undecided::Touch { at: t },
            });
        }
        gaps.push((from, to));
        for (x, y) in gaps {
            if x >= y {
                continue;
            }
            let f = self.radius_excess(0.5 * x + 0.5 * y, tol);
            if f.lo > 0.0 {
                return Ok(Some(Verdict::Fails(0.5 * x + 0.5 * y)));
            }
            if f.hi >= 0.0 {
                undecided.get_or_insert(Undecided::AtThreshold);
            }
        }
        Ok(undecided.map(Verdict::Undecided))
    }
}

/// Test 15's answer ([`inner_pole`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pole {
    /// The span starting at this knot has its `degree + 1` control points within `tol` of
    /// its first.
    At(f64),
    /// No span has.
    Clear,
    /// A distance's enclosure holds `tol`.
    Undecided,
}

/// Test 15 (`HasInternalPole`), span by span.
fn inner_pole(c: &NurbsCurve<3>, points: &[Point3], tol: f64) -> Pole {
    let p = c.degree();
    let knots = c.knots();
    let mut undecided = false;
    let mut count = 0;
    let mut i = 0;
    while let Some(&k) = knots.get(i) {
        let m = knots.iter().skip(i).take_while(|&&x| x == k).count();
        count += m;
        i += m;
        if i >= knots.len() {
            break;
        }
        let Some(first) = count.checked_sub(1 + p) else {
            continue;
        };
        let Some(span) = points.get(first..=first + p) else {
            continue;
        };
        let Some((&p0, rest)) = span.split_first() else {
            continue;
        };
        let mut all = Some(true);
        for q in rest {
            all = match (all, within_strict(p0, *q, tol)) {
                (Some(false), _) | (_, Some(false)) => Some(false),
                (Some(true), Some(true)) => Some(true),
                _ => None,
            };
        }
        match all {
            Some(true) => return Pole::At(k),
            Some(false) => {}
            None => undecided = true,
        }
    }
    if undecided {
        Pole::Undecided
    } else {
        Pole::Clear
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_nurbs::KnotVector;

    /// Test 15 (`HasInternalPole`): a degree-1 span whose two points are 1e-9 apart (inside a
    /// tenth of the default zone, 1e-6) is an inner pole at its knot; 1e-3 apart is not.
    #[test]
    fn a_span_of_coincident_points_is_an_inner_pole() {
        let pole = |gap: f64| {
            let knots = KnotVector::new(1, vec![0., 0., 1., 2., 2.]).unwrap();
            let pts = vec![[0., 0., 0.], [5., 0., 0.], [5. + gap, 0., 0.]];
            let c = NurbsCurve::new(knots, pts, None).unwrap();
            let points: Vec<Point3> = c
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect();
            inner_pole(&c, &points, INNER_POLE_ZONE)
        };
        assert_eq!(pole(1e-9), Pole::At(1.0));
        assert_eq!(pole(1e-3), Pole::Clear);
        assert_eq!(ShapeTest::InnerPoles.pin_test(), 15);
    }

    /// PF2148: the Bezier `(0,0) (1,1) (0,1) (1,0)` has `C'(1/2) = 0`, an exact cusp inside.
    /// Listing every failure decides it at once (test 12 at the cusp, test 14 beside it, where
    /// the radius is proved below the tolerance), in a few hundred units of budget, not split
    /// towards the zero of `C'` until the budget runs out.
    #[test]
    fn an_exact_interior_cusp_is_listed_quickly() {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = vec![[0., 0., 0.], [1., 1., 0.], [0., 1., 0.], [1., 0., 0.]];
        let check = ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        let mut budget = Budget::new(10_000);
        let all = check.failures(&mut budget, &Stop::new()).unwrap();
        assert!(budget.used() < 10_000);
        assert_eq!(all.len(), 2, "{all:?}");
        for (test, at) in all {
            assert!(matches!(test, ShapeTest::Speed | ShapeTest::Radius));
            assert!((at - 0.5).abs() < 1e-5, "{test:?} {at}");
        }
    }

    /// The parabola `G(s) = (s, a s^2, 0)` reparametrised to stop at its vertex,
    /// `C(t) = G(t^2) = (t^2, a t^4, 0)` on `[0, 1]` (its quartic Bezier points), with a
    /// tangent start: `C'(0) = 0` and `C'' x C''' = 0` there, as a kinked fill's rib edge.
    fn stopped_parabola(a: f64) -> ShapeCheck {
        let knots = KnotVector::new(4, vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();
        let pts = vec![
            [0., 0., 0.],
            [0., 0., 0.],
            [1. / 6., 0., 0.],
            [0.5, 0., 0.],
            [1., a, 0.],
        ];
        ShapeCheck {
            curve: Arc::new(NurbsCurve::new(knots, pts, None).unwrap()),
            ends: [EndSupport::FacesTangent, EndSupport::Free],
            res: Resolution::DEFAULT,
        }
    }

    /// Row `PF2421` (ruling 12-09): at a zero-speed tangent end with `C'' x C''' = 0` the
    /// radius is read by its certified limit `3 |C''|^3 / |C'' x C''''|`, `G`'s radius at the
    /// vertex, `1 / (2a)`. With `a = 0.5` (limit 1, tolerance about 1e-4) the curve passes;
    /// before the ruling test 14 failed at the start (no growth for the stretch to read).
    /// With `a = 1000` (limit 5e-4 below its tolerance, about 0.1) test 14 still fails at
    /// the start.
    #[test]
    fn a_reparametrised_stop_reads_its_radius_by_its_limit() {
        let mut budget = Budget::new(100_000);
        let v = stopped_parabola(0.5)
            .run(&mut budget, &Stop::new())
            .unwrap();
        assert_eq!(v, ShapeVerdict::Passes);
        let mut budget = Budget::new(100_000);
        let v = stopped_parabola(1000.0)
            .run(&mut budget, &Stop::new())
            .unwrap();
        assert_eq!(
            v,
            ShapeVerdict::Fails {
                test: ShapeTest::Radius,
                at: 0.0
            }
        );
    }

    /// Row `PF2421` (ruling 12-09): the three rib edges of a kinked concave N x N fill
    /// (`curved_step`'s block on a cylinder of radius 20, the three corner edges only, `K`
    /// chamfered 0.3 and `A`, `B` rounded 0.5), as built: each leaves `fa` or `fb` at zero
    /// speed, a regular curve reparametrised there (`C'' x C''' = 0`). `A`'s and `B`'s are
    /// rational (degrees 9 and 11, their round's arcs), `K`'s the line between `fa` and `fb`
    /// (degree 6, weights within an ulp of 1, stopped at both ends). Before the ruling test
    /// 14 failed at each stopped end; read by the limit along the curve, each passes.
    #[test]
    fn a_kinked_fills_rib_edges_pass_by_their_limit_radius() {
        // (degree, points, weights)
        let ribs: [(usize, Vec<[f64; 3]>, Vec<f64>); 3] = [
            (
                9,
                vec![
                    [4.493588689617926, 1.0, 0.2999999999999998],
                    [4.493588689617925, 1.0, 0.2999999999999998],
                    [4.512676056324827, 1.0, 0.2999999999999998],
                    [4.549852412736032, 1.0, 0.2999999999999998],
                    [4.609987417384471, 0.9962820085404492, 0.2999999999999998],
                    [4.699702154511103, 0.9811315250588035, 0.2999999999999998],
                    [4.816238526662224, 0.9351193853384323, 0.29999999999999993],
                    [4.930018360993571, 0.8305412704273166, 0.2999999999999998],
                    [4.989447189121223, 0.6678767248632366, 0.2999999999999999],
                    [4.993424297044027, 0.5128205128205099, 0.2999999999999998],
                ],
                vec![
                    1.0,
                    1.0,
                    1.0157713958866983,
                    1.0337958483286394,
                    1.0399442571530015,
                    1.0245936352974496,
                    0.995419293689759,
                    0.9799532782237436,
                    1.0,
                    1.0,
                ],
            ),
            (
                11,
                vec![
                    [4.456618411224503, 1.2999999999999996, 0.0],
                    [4.456618411224503, 1.2999999999999996, 0.0],
                    [
                        4.4693111107105885,
                        1.3008480666569677,
                        -1.8218859545819483e-16,
                    ],
                    [
                        4.494168879475174,
                        1.3025089461947665,
                        -5.389922826808115e-16,
                    ],
                    [
                        4.532783490752804,
                        1.3050889934362728,
                        -0.0014636350060772995,
                    ],
                    [4.587847110401429, 1.3087680862791438, -0.007316286331249352],
                    [4.661134111410145, 1.3136647800055505, -0.023442412088333697],
                    [4.750073868612196, 1.319607317496853, -0.059891026116229436],
                    [4.843169322243192, 1.3258275191353082, -0.12898488806728053],
                    [4.91869675288796, 1.3308739078634522, -0.23690069829142268],
                    [4.955506062794355, 1.3333333333333328, -0.37143513069335593],
                    [4.955506062794355, 1.3333333333333333, -0.5],
                ],
                vec![
                    1.0,
                    1.0,
                    1.010650662502307,
                    1.0248515458387166,
                    1.0351976475428772,
                    1.0354648837897187,
                    1.0235810482743035,
                    1.004002579314913,
                    0.9874174639651594,
                    0.9856946079199355,
                    1.0,
                    1.0,
                ],
            ),
            (
                6,
                vec![
                    [4.456618411224504, 1.2999999999999998, 0.0],
                    [4.456618411224505, 1.3, 0.0],
                    [4.464012466903188, 1.2399999999999998, 0.05999999999999998],
                    [4.475103550421216, 1.1500000000000001, 0.14999999999999997],
                    [4.486194633939242, 1.06, 0.23999999999999988],
                    [4.493588689617927, 1.0, 0.2999999999999999],
                    [4.493588689617926, 1.0, 0.2999999999999999],
                ],
                vec![
                    1.0,
                    0.9999999999999999,
                    1.0,
                    1.0,
                    1.0,
                    0.9999999999999999,
                    1.0,
                ],
            ),
        ];
        for (p, pts, w) in ribs {
            let mut knots = vec![0.0; p + 1];
            knots.extend(vec![1.0; p + 1]);
            let check = ShapeCheck {
                curve: Arc::new(
                    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts, Some(w)).unwrap(),
                ),
                ends: [EndSupport::FacesTangent; 2],
                res: Resolution::DEFAULT,
            };
            let mut budget = Budget::new(1_000_000);
            let v = check.run(&mut budget, &Stop::new()).unwrap();
            assert_eq!(v, ShapeVerdict::Passes, "degree {p}");
        }
    }
}
