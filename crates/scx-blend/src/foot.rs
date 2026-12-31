// Written for solidcorex. Apache-2.0.
//! A foot read by inversion, its refusals typed (row `PF1555`): the pin's drops answer
//! `None` only where the drop was unsuccessful and pass every other error up (`?`, e.g.
//! `strip_below_resolution`, `trim_at_creases.rs`). scx's inversions find the global foot or
//! fail, so a failure is not "no foot": only [`SurfaceError::Undecided`] (a box nothing
//! proved, which the caller reads as unclean) and [`SurfaceError::NotReached`] are taken as
//! none; the budget and `stop` are themselves, and the rest is [`Unread`], a typed refusal
//! (or defect, as its cause says) of the caller's step.

use core::fmt;
use std::collections::BTreeMap;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::SurfaceError;

use crate::flat::{Halt, pay};

impl From<Halt> for CurveError {
    fn from(halt: Halt) -> Self {
        match halt {
            Halt::Exhausted(x) => Self::Exhausted(x),
            Halt::Stopped => Self::Stopped,
        }
    }
}

/// How far `e` is recorded to stand off its faces: an edge of an import may, by its writer's rounding, and
/// what is held to it there is held no nearer than that (row `PF12829`).
pub(crate) fn off_faces(e: &scx_brep::Edge<'_>) -> f64 {
    e.accuracy().map_or(0.0, |r| r.acc.length().mm())
}

/// Whether the edge along `curve` over `interval` passes within `tol` of `q`: `None` where that is not
/// read.
///
/// The nearest point of an open conic's whole curve may lie past the edge, and then neither end need be
/// the edge's nearest: a branch that nearly closes on itself comes back beside `q` between them. Such
/// an edge is searched itself ([`open_conic_near`]). A foot past an edge of any other kind is the nearer
/// end's, or an ellipse's second one ([`Curve::foot_within_metered`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped. A spline is searched by an index over all
/// its spans, built whole at its first use and kept: a unit a pole is paid, and the stop asked, before
/// the search asks for it. That is paid at each question, whether or not the index was built before, so
/// that the sum does not depend on what was read earlier; a finite grant can run out on it, and the
/// blend with it, where the searches alone would have fitted.
pub(crate) fn near_edge(
    curve: &Curve,
    interval: Extent1d,
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Halt> {
    let read = if matches!(curve, Curve::Parabola(_) | Curve::Hyperbola(_)) {
        open_conic_near(curve, interval, q, tol, budget, stop)
    } else {
        distance(curve, interval, q, budget, stop).map(|d| (!d.is_nan()).then_some(d <= tol))
    };
    match read {
        Ok(near) => Ok(near),
        Err(CurveError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Halt::Stopped),
        Err(_) => Ok(None),
    }
}

/// The distance of `q` from the edge along `curve` over `interval`, no open conic's.
fn distance(
    curve: &Curve,
    interval: Extent1d,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CurveError> {
    index_paid(curve, budget, stop)?;
    let whole = curve.invert_within(q, Some(&interval), budget, stop)?;
    Ok(curve
        .foot_within_metered(&interval, q, whole, budget, stop)?
        .distance)
}

/// The parts of an open conic's edge looked at before [`open_conic_near`] gives up.
const PARTS: usize = 2048;

/// The displacement from `q` of an open conic's points over `t`, rounding included: `None` for a curve
/// of any other kind. `q` is taken from the frame's origin before the curve's own terms are added, so
/// the box is as wide as the curve's size rounds, however far out both lie.
fn open_conic_from(curve: &Curve, t: Ivl, q: Point3) -> Option<Vec3<Ivl>> {
    let of = Ivl::from;
    let (frame, along, aside) = match curve {
        Curve::Parabola(c) => {
            let f = c.focal().mm();
            let side = of(2.0 * f * c.sense().sign());
            (c.frame(), of(f) * t.square(), side * t)
        }
        Curve::Hyperbola(c) => {
            let (sinh, cosh) = t.sinh_cosh();
            let side = of(c.semi_y().mm() * c.sense().sign());
            (c.frame(), of(c.semi_x().mm()) * cosh, side * sinh)
        }
        _ => return None,
    };
    let o = frame.origin();
    let origin = Vec3::new(
        Ivl::difference(o.x, q.x),
        Ivl::difference(o.y, q.y),
        Ivl::difference(o.z, q.z),
    );
    let (x, y) = (frame.x().as_vec().map(of), frame.y().as_vec().map(of));
    Some(origin + (x * along + y * aside))
}

/// [`near_edge`] on a parabola or a hyperbola.
///
/// Both answers are proved on the edge itself, by the displacement from `q` with its rounding
/// ([`open_conic_from`]). A hit is a parameter of the edge whose point is no farther than `tol` at the
/// most: tried are the whole curve's foot, the place across the axis from it, the ends, and the middle
/// of each part looked at. A miss needs every part of the edge in a box farther than `tol`. The part
/// whose box is nearest is halved first. Where one can't be halved any more, or after [`PARTS`] of
/// them, neither is told.
///
/// # Errors
///
/// The budget's, a unit first and one a part before it is halved, and the stop's. Only the parts not yet
/// proved apart are kept, in order, so a unit is one point, two boxes and a step in a sorted map.
fn open_conic_near(
    curve: &Curve,
    interval: Extent1d,
    q: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, CurveError> {
    pay(1, budget, stop)?;
    let (a, b) = (interval.min(), interval.max());
    let whole = curve.invert_within(q, Some(&interval), budget, stop)?;
    let foot = whole.foot();
    // the distance of `q` from the points over `t`: no bound where it is not read
    let off = |t: Ivl| {
        open_conic_from(curve, t, q).map_or_else(Ivl::whole, |d| {
            (d.x.square() + d.y.square() + d.z.square()).sqrt()
        })
    };
    let hit = |t: f64| (a..=b).contains(&t) && off(Ivl::from(t)).hi <= tol;
    let across = -foot.at;
    if [foot.at, a, b, across.next_down(), across, across.next_up()]
        .into_iter()
        .any(hit)
    {
        return Ok(Some(true));
    }
    // the parts not proved apart, the nearest box first: a bound that is not negative orders as its bits
    let mut live = BTreeMap::new();
    let mut made = 0_usize;
    let mut keep = |live: &mut BTreeMap<(u64, usize), (f64, f64)>, lo: f64, hi: f64| {
        let least = off(Ivl::new(lo, hi)).lo;
        let least = if least > 0.0 { least } else { 0.0 };
        if least <= tol {
            made += 1;
            live.insert((least.to_bits(), made), (lo, hi));
        }
    };
    keep(&mut live, a, b);
    for _ in 0..PARTS {
        let Some((_, (lo, hi))) = live.pop_first() else {
            return Ok(Some(false));
        };
        pay(1, budget, stop)?;
        let mid = 0.5 * lo + 0.5 * hi;
        if hit(mid) {
            return Ok(Some(true));
        }
        if !(lo < mid && mid < hi) {
            return Ok(None);
        }
        keep(&mut live, lo, mid);
        keep(&mut live, mid, hi);
    }
    Ok(live.is_empty().then_some(false))
}

/// Pays for the index of a spline's spans before it is asked for ([`near_edge`]).
fn index_paid(curve: &Curve, budget: &mut Budget, stop: &Stop) -> Result<(), CurveError> {
    match curve {
        Curve::Nurbs(n) if n.degree() > 1 => Ok(pay(n.points().len() as u64, budget, stop)?),
        _ => Ok(()),
    }
}

/// Why an inversion gave no foot, other than the budget or `stop`: its cause.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Unread {
    /// A surface's inversion.
    Surface(SurfaceError),
    /// A curve's inversion.
    Curve(CurveError),
}

impl Unread {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            Self::Curve(e) => e.kind(),
        }
    }
}

impl fmt::Display for Unread {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Surface(e) => write!(f, "a foot on a surface was not read: {e}"),
            Self::Curve(e) => write!(f, "a foot on a curve was not read: {e}"),
        }
    }
}

/// An inversion that gave no foot and is not taken as none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Footless {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// `stop` was set.
    Stopped,
    /// Anything else (module docs).
    Unread(Unread),
}

/// The foot of a surface's inversion: `None` for an undecided or unreached one (module docs).
pub(crate) fn on_surface<T>(r: Result<T, SurfaceError>) -> Result<Option<T>, Footless> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(SurfaceError::Undecided { .. } | SurfaceError::NotReached { .. }) => Ok(None),
        Err(SurfaceError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Surface(e))),
    }
}

/// The foot of a curve's inversion: a curve's inversion has no undecided answer, so only the
/// budget and `stop` are not [`Unread`].
pub(crate) fn on_curve<T>(r: Result<T, CurveError>) -> Result<T, Footless> {
    match r {
        Ok(v) => Ok(v),
        Err(CurveError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Curve(e))),
    }
}

impl From<Footless> for crate::InsertError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::PlanError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::TraceError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::GeomError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::CornerError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::runout::Missed {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(_) => Self::Unread,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use super::*;
    use crate::InsertError;
    use scx_curve::{Hyperbola, Parabola, Unsupported};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// An undecided foot is none; a spent budget and a stop are themselves; any other
    /// failure is a typed refusal or defect of the step, never "no foot" (row `PF1555`).
    #[test]
    fn only_an_undecided_foot_is_none() {
        let exhausted = Exhausted { limit: 7 };
        let undecided = on_surface::<()>(Err(SurfaceError::Undecided { t: 0.5 }));
        assert_eq!(undecided, Ok(None));
        assert_eq!(on_surface(Ok(1)), Ok(Some(1)));
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Exhausted(exhausted))),
            Err(Footless::Exhausted(exhausted))
        );
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Stopped)),
            Err(Footless::Stopped)
        );
        let defect = SurfaceError::Defect {
            reason: "a box lost",
        };
        assert_eq!(
            on_surface::<()>(Err(defect)),
            Err(Footless::Unread(Unread::Surface(defect)))
        );
        let refused = CurveError::Unsupported(Unsupported::NurbsInversion);
        assert_eq!(
            on_curve::<()>(Err(refused)),
            Err(Footless::Unread(Unread::Curve(refused)))
        );
        assert_eq!(
            on_curve::<()>(Err(CurveError::Stopped)),
            Err(Footless::Stopped)
        );
        // the blend's refusal keeps the inversion's cause and its kind
        let err = InsertError::from(Footless::Unread(Unread::Curve(refused)));
        assert_eq!(err, InsertError::Foot(Unread::Curve(refused)));
        assert_eq!(err.kind(), refused.kind());
        assert_eq!(err.name(), "blend_foot");
    }

    fn near(curve: &Curve, [a, b]: [f64; 2], q: Point3) -> Option<bool> {
        let over = Extent1d::new(a, b).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        near_edge(curve, over, q, 5e-6, &mut budget, &stop).unwrap()
    }

    /// A parabola that nearly closes on itself, 4e-6 between its branches at 200, and a hyperbola
    /// 4.7e-6 between them at 1: a point of the branch beside is near the edge between its ends,
    /// though the whole curve's nearest point is the point itself, past the edge. Farther out the
    /// branches part, and there the point is a miss, as it is beside an edge that stops short of it.
    #[test]
    fn an_open_conics_edge_is_searched_between_its_ends() {
        let mm = Length::from_mm;
        let (at, sense) = (Frame::WORLD, Sense::Forward);
        let parabola = Curve::Parabola(Parabola::new(at, mm(5e-9), sense).unwrap());
        let hyperbola = Curve::Hyperbola(Hyperbola::new(at, mm(1.0), mm(2e-6), sense).unwrap());
        for (curve, over, t, short, far) in [
            (&parabola, [150.0, 250.0], 200.0, [150.0, 160.0], 1000.0),
            (&hyperbola, [0.75, 1.25], 1.0, [0.75, 0.8], 2.0),
        ] {
            let (own, beside) = (curve.point(t), curve.point(-t));
            assert!((own - beside).length() < 5e-6);
            assert_eq!(near(curve, over, own), Some(true));
            assert_eq!(near(curve, over, beside), Some(true), "{curve:?}");
            assert_eq!(near(curve, short, beside), Some(false));
            assert_eq!(near(curve, over, curve.point(-far)), Some(false));
            assert_eq!(near(curve, over, curve.point(-over[0])), Some(true));
            // off the curve altogether
            assert_eq!(near(curve, over, own + Vec3::Z), Some(false));
        }
    }

    /// The hyperbolas of 1401K, trimmed a quarter either way of `t`, asked at the point across the axis from
    /// `C(t)`, which stands within the tolerance of it: one of ordinary size, one whose coordinates
    /// round by more than the margin, and one within `1e-14` of the tolerance. None is a miss, and the
    /// first is found; the second's points are not known to the tolerance, not even its own. A trim that stops short of `t` is a miss where the rounding lets it be
    /// proved, and the point 1 off the plane always.
    #[test]
    fn an_edge_across_a_flat_hyperbola_is_never_a_miss() {
        let mm = Length::from_mm;
        for (major, minor, t, found) in [
            (10.0, 1.999_657_601_362_405_5e-6, 1.0, true),
            (1e10, 1.999_657_601_362_405_5e-6, 1.0, false),
            (10_000.0, 1.369_732_685_883_008_6e-8, 5.9, false),
        ] {
            let curve = Hyperbola::new(Frame::WORLD, mm(major), mm(minor), Sense::Forward);
            let curve = Curve::Hyperbola(curve.unwrap());
            let (own, beside) = (curve.point(t), curve.point(-t));
            assert!((own - beside).length() < 5e-6);
            let over = [t - 0.25, t + 0.25];
            let got = near(&curve, over, beside);
            assert_ne!(got, Some(false), "{major}");
            assert!(!found || got == Some(true), "{major}");
            assert_ne!(near(&curve, over, own), Some(false), "{major}");
            assert!(major > 1e9 || near(&curve, over, own) == Some(true));
            assert_eq!(near(&curve, [t - 0.25, t - 0.125], beside), Some(false));
            assert_eq!(near(&curve, over, beside + Vec3::Z), Some(false));
        }
    }

    /// The hyperbola of 1402M, far from the origin of the coordinates: its vertex is 5.4147e-6 from the
    /// point, though the distance as the points round there is 3.8e-6. A miss at any distance, and a
    /// point 1.6e-6 from the vertex a hit, read at the edge's end as at a middle of it.
    #[test]
    fn an_open_conics_edge_far_out_is_read_as_at_the_origin() {
        let mm = Length::from_mm;
        // the last is 2^34, where doubles are 2^-18 apart
        for k in [0.0, 1e10, 17_179_869_184.0] {
            let at = Frame::from_axes(Point3::new(k, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
            let curve = Hyperbola::new(at, mm(10.000_001_6), mm(3.0), Sense::Forward).unwrap();
            let curve = Curve::Hyperbola(curve);
            let short = Point3::new(k + 10.0 - 1.0 / 262_144.0, 0.0, 0.0);
            let on = Point3::new(k + 10.0, 0.0, 0.0);
            for over in [[0.0, 0.2], [-0.2, 0.0], [-0.2, 0.2], [-0.1, 0.2]] {
                assert_eq!(near(&curve, over, short), Some(false), "{k} {over:?}");
                assert_eq!(near(&curve, over, on), Some(true), "{k} {over:?}");
            }
        }
    }

    /// An ordinary hyperbola and a point beside its middle, farther than the tolerance by `past`: the
    /// nearer, the more parts, and in the end neither is told. One unit a part and one before.
    #[test]
    fn a_near_miss_of_an_open_conic_takes_a_bounded_search() {
        let mm = Length::from_mm;
        let curve = Hyperbola::new(Frame::WORLD, mm(10.0), mm(3.0), Sense::Forward).unwrap();
        let (sinh, cosh) = scx_num::fmath::sinh_cosh(0.5);
        let aside = Vec3::new(-3.0 * cosh, 10.0 * sinh, 0.0);
        let (foot, aside) = (curve.point(0.5), aside * aside.length().recip());
        let curve = Curve::Hyperbola(curve);
        let over = Extent1d::new(0.0, 2.5).unwrap();
        let got = [1e-6, 1e-10, 1e-11, 1e-12].map(|past| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let q = foot + aside * (5e-6 + past);
            let near = near_edge(&curve, over, q, 5e-6, &mut budget, &stop).unwrap();
            (near, budget.used())
        });
        let told = [
            (Some(false), 25),
            (Some(false), 671),
            (None, 2049),
            (None, 2049),
        ];
        assert_eq!(got, told);
        // and as far inside it, a hit at once
        let q = foot + aside * (5e-6 - 1e-12);
        assert_eq!(near(&curve, [0.0, 2.5], q), Some(true));
    }

    /// The search of an open conic's edge is paid for: a grant one short ends in a spent budget, and a
    /// stop ends it. A point that is no number is not read.
    #[test]
    fn the_search_of_an_open_conics_edge_is_paid_for() {
        let mm = Length::from_mm;
        let curve = Parabola::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let curve = Curve::Parabola(curve);
        let over = Extent1d::new(-5.0, 5.0).unwrap();
        let ask = |q: Point3, budget: &mut Budget, stop: &Stop| {
            near_edge(&curve, over, q, 5e-6, budget, stop)
        };
        // within the bend, 4 off the edge: in the box of the whole, so parts have to be looked at
        let q = Point3::new(5.0, 0.0, 0.0);
        let mut all = Budget::unlimited();
        assert_eq!(ask(q, &mut all, &Stop::new()), Ok(Some(false)));
        assert!(all.used() > 1, "{}", all.used());
        for grant in [0, all.used() - 1] {
            let got = ask(q, &mut Budget::new(grant), &Stop::new());
            assert!(matches!(got, Err(Halt::Exhausted(_))), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(q, &mut Budget::unlimited(), &stop), Err(Halt::Stopped));
        let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
        assert_eq!(
            ask(nowhere, &mut Budget::unlimited(), &Stop::new()),
            Ok(None)
        );
    }

    /// The index over a spline's spans is built whole at its first use, so it is paid for and the stop
    /// asked before: a grant that does not cover it, or a stop, leaves it unbuilt, however small the
    /// part of the curve asked. The sum is the same once it is built.
    #[test]
    fn a_splines_index_is_paid_for_before_it_is_built() {
        for spans in [64_u32, 10_000] {
            let fresh = || {
                let n = f64::from(spans);
                let mut knots = vec![0.0; 3];
                knots.extend((1..spans).map(f64::from));
                knots.extend([n; 3]);
                let poles = (0..spans + 2)
                    .map(|k| [f64::from(k), f64::from(k % 3), 0.0])
                    .collect();
                let knots = KnotVector::new(2, knots).unwrap();
                Arc::new(NurbsCurve::<3>::new(knots, poles, None).unwrap())
            };
            // two clones share the index only where it was built before the second was made
            let built = |n: &NurbsCurve<3>| {
                let again = n.clone();
                Arc::ptr_eq(n.span_tree(), again.span_tree())
            };
            assert!(!built(&fresh()));
            let poles = u64::from(spans) + 2;
            let ask = |n: &Arc<NurbsCurve<3>>, budget: &mut Budget, stop: &Stop| {
                let (first, q) = (Extent1d::new(0.0, 1.0).unwrap(), Point3::new(9.0, 9.0, 9.0));
                near_edge(&Curve::Nurbs(Arc::clone(n)), first, q, 5e-6, budget, stop)
            };
            for grant in [0, 1, poles - 1] {
                let n = fresh();
                let got = ask(&n, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(Halt::Exhausted(_))), "{spans} {grant}");
                assert!(!built(&n), "{spans} {grant}");
            }
            let (n, stop) = (fresh(), Stop::new());
            stop.set();
            assert_eq!(ask(&n, &mut Budget::unlimited(), &stop), Err(Halt::Stopped));
            assert!(!built(&n));
            let n = fresh();
            let [mut cold, mut warm] = [Budget::unlimited(), Budget::unlimited()];
            assert_eq!(ask(&n, &mut cold, &Stop::new()), Ok(Some(false)));
            assert!(built(&n));
            assert_eq!(ask(&n, &mut warm, &Stop::new()), Ok(Some(false)));
            assert_eq!(cold.used(), warm.used());
            assert!(cold.used() > poles);
        }
    }
}
