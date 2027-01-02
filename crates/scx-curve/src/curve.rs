// Written for solidcorex. Apache-2.0.
//! [`Curve`] and [`Curve2`]: every curve kind as one value, dispatched by `match` (63 §3.2,
//! 01 C10; enums, not trait objects, because a `dyn` interface cannot carry the
//! scalar-generic evaluator, 63 A7).
//!
//! Each method is the kind's own call under one `match`, so a dispatched result has the
//! kind's bits. [`Curve::eval_many`] matches once per batch, outside the loop.
//!
//! The `Nurbs` arm holds its [`NurbsCurve`] behind an `Arc` (63 A7): cloning a curve is a
//! count, and the enum keeps the size of its largest analytic arm. Its calls are the curve's
//! own: [`NurbsCurve::point`] on the piece above `t`, [`NurbsCurve::jet`] on the piece
//! `side` picks, and [`NurbsCurve::point_over`] and [`NurbsCurve::jet_over`] over the
//! scalar. The `f64` calls cannot fail here, so where the curve's call errs (a parameter
//! that is not finite, a value that overflows, a jet past [`scx_nurbs::MAX_ORDER`]) every
//! coordinate is NaN, as a conic's are at an infinite angle.
//!
//! The enums are `#[non_exhaustive]` (01 C10): `Procedural` joins in step 5, so a match
//! outside this crate keeps a wildcard arm. They are not `Copy`:
//! the `Nurbs` arm holds an `Arc`.

use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::{CurveJet, CurveJet2};
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::angle_line::{AngleAxis, AngleLine2, AngleWave2};
use crate::boost_line::BoostLine2;
use crate::chart::OnChart;
use crate::conic::{Circle, Circle2, Ellipse, Ellipse2};
use crate::hull::{derivatives, derivatives_continued, hull, hull_point};
use crate::line::{Line, Line2};
use crate::open_conic::{Hyperbola, Hyperbola2, Parabola, Parabola2};

/// A curve in space: one of the kinds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Curve {
    /// A line, over every `t`.
    Line(Line),
    /// A circle, `t` the angle in radians.
    Circle(Circle),
    /// An ellipse, `t` the angle in radians.
    Ellipse(Ellipse),
    /// A parabola, over every `t`.
    Parabola(Parabola),
    /// A hyperbola's branch, over every `t`.
    Hyperbola(Hyperbola),
    /// A NURBS curve, over its knots' domain and continuing its end pieces past it.
    Nurbs(Arc<NurbsCurve<3>>),
}

/// A curve in the plane (a parameter-space curve): one of the kinds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Curve2 {
    /// A line, over every `t`.
    Line(Line2),
    /// A circle, `t` the angle in radians.
    Circle(Circle2),
    /// An ellipse, `t` the angle in radians.
    Ellipse(Ellipse2),
    /// A parabola, over every `t`.
    Parabola(Parabola2),
    /// A hyperbola's branch, over every `t`.
    Hyperbola(Hyperbola2),
    /// A NURBS curve, as [`Curve::Nurbs`].
    Nurbs(Arc<NurbsCurve<2>>),
    /// A line in angle and height in the NURBS-compatible uv, `t` the angle in radians: a
    /// circle's pcurve on a surface of revolution (63 §4.11).
    AngleLine(AngleLine2),
    /// A plane's section of a cylinder in the NURBS-compatible uv: `u` the arc parameter
    /// of an angle linear in `t`, `v` a sinusoid in `t`, `t` the ellipse's own angle in
    /// radians (63 §4.14).
    AngleWave(AngleWave2),
    /// A line in a hyperbola spline's parameter and height, `t` the hyperbola's own
    /// parameter: a hyperbola's seam on its revolved spline ([`crate::Boosts`]).
    BoostLine(BoostLine2),
    /// An exact 3-D curve through an analytic surface's closed-form chart inverse, at the
    /// curve's own parameter ([`OnChart`], research 73 SM1); behind an `Arc` for its size.
    OnChart(Arc<OnChart>),
}

// The largest arm (an ellipse: a frame of nine `f64`, two semi-axes and a sense) plus the
// tag; an arm that would grow past this goes behind an `Arc` (63 A7), as `Nurbs` does.
const _: () = assert!(size_of::<Curve>() <= 104);
const _: () = assert!(size_of::<Curve2>() <= 64);

/// Every method once, for both enums: each analytic arm calls the kind's method of the same
/// name, the `Nurbs` arm the second expression.
macro_rules! dispatch {
    ($self:expr, $c:ident => $call:expr, $n:ident => $nurbs:expr) => {
        match $self {
            Self::Line($c) => $call,
            Self::Circle($c) => $call,
            Self::Ellipse($c) => $call,
            Self::Parabola($c) => $call,
            Self::Hyperbola($c) => $call,
            Self::Nurbs($n) => $nurbs,
        }
    };
    ($self:expr, $c:ident => $call:expr, $n:ident => $nurbs:expr, $a:ident => $angle:expr) => {
        match $self {
            Self::Line($c) => $call,
            Self::Circle($c) => $call,
            Self::Ellipse($c) => $call,
            Self::Parabola($c) => $call,
            Self::Hyperbola($c) => $call,
            Self::Nurbs($n) => $nurbs,
            Self::AngleLine($a) => $angle,
            Self::AngleWave($a) => $angle,
            Self::BoostLine($a) => $angle,
            Self::OnChart($a) => $angle,
        }
    };
}

/// A NURBS curve's point on the piece above `t`, NaN where it errs.
#[inline]
fn nurbs_point<const N: usize>(c: &NurbsCurve<N>, t: f64) -> [f64; N] {
    c.point(t, Approach::Above).unwrap_or([f64::NAN; N])
}

/// A NURBS curve's point and first `D` derivatives on the piece `side` picks, NaN where it
/// errs.
#[inline]
fn nurbs_jet<const N: usize, const D: usize>(
    c: &NurbsCurve<N>,
    t: f64,
    side: Approach,
) -> ([f64; N], [[f64; N]; D]) {
    c.jet::<D>(t, side)
        .unwrap_or(([f64::NAN; N], [[f64::NAN; N]; D]))
}

/// A jet's point and first derivative, the seed of [`derivatives`]' quotient rule.
fn seed3<const K: usize>(j: &CurveJet<K, Ivl>) -> ([Ivl; 3], [Ivl; 3]) {
    let w = Ivl::whole();
    let d = j.d.first().map_or([w; 3], |d| [d.x, d.y, d.z]);
    ([j.point.x, j.point.y, j.point.z], d)
}

/// [`seed3`] in the plane.
fn seed2<const K: usize>(j: &CurveJet2<K, Ivl>) -> ([Ivl; 2], [Ivl; 2]) {
    let w = Ivl::whole();
    let d = j.d.first().map_or([w; 2], |d| [d.x, d.y]);
    ([j.point.x, j.point.y], d)
}

fn point3<T>([x, y, z]: [T; 3]) -> Point3<T> {
    Point3::new(x, y, z)
}

fn jet3<T, const D: usize>((p, d): ([T; 3], [[T; 3]; D])) -> CurveJet<D, T> {
    CurveJet {
        point: point3(p),
        d: d.map(|[x, y, z]| Vec3::new(x, y, z)),
    }
}

fn point2<T>([x, y]: [T; 2]) -> Point2<T> {
    Point2::new(x, y)
}

fn jet2<T, const D: usize>((p, d): ([T; 2], [[T; 2]; D])) -> CurveJet2<D, T> {
    CurveJet2 {
        point: point2(p),
        d: d.map(|[x, y]| Vec2::new(x, y)),
    }
}

/// A pole `h / w` of a curve, as its stored numerator and weight.
#[derive(Clone, Copy)]
struct StoredPole {
    h: Point3,
    w: f64,
}

/// The segment from `a` to `b` a curve's poles are read against ([`Curve::line_within`]). Each
/// answer is decided in intervals, and in exact sums where those leave it open (a pole on the line
/// at no tolerance, say).
struct Chord {
    a: Point3,
    b: Point3,
    tol: f64,
}

/// The sum of the squares of `v`, exactly.
fn squared([x, y, z]: &[Expansion; 3]) -> Expansion {
    x.mul(x).add(&y.mul(y)).add(&z.mul(z))
}

impl Chord {
    /// `b - a`.
    fn along(&self) -> Vec3<Ivl> {
        let less = |b: f64, a: f64| Ivl::from(b) - Ivl::from(a);
        let (a, b) = (self.a, self.b);
        Vec3::new(less(b.x, a.x), less(b.y, a.y), less(b.z, a.z))
    }

    fn along_exact(&self) -> [Expansion; 3] {
        let (a, b) = (self.a, self.b);
        [(b.x, a.x), (b.y, a.y), (b.z, a.z)].map(|(b, a)| Expansion::difference(b, a))
    }

    /// `h - w a`: `w` times the pole from `a`.
    fn off(&self, p: StoredPole) -> Vec3<Ivl> {
        let by = |x: f64, a: f64| Ivl::from(x) - Ivl::from(p.w) * Ivl::from(a);
        let (h, a) = (p.h, self.a);
        Vec3::new(by(h.x, a.x), by(h.y, a.y), by(h.z, a.z))
    }

    fn off_exact(&self, p: StoredPole) -> [Expansion; 3] {
        let (h, a, w) = (p.h, self.a, Expansion::of(p.w));
        [(h.x, a.x), (h.y, a.y), (h.z, a.z)]
            .map(|(x, a)| Expansion::of(x).sub(&w.mul(&Expansion::of(a))))
    }

    /// `w |b - a|` times how far the pole stands along the chord from `a`.
    fn way_exact(&self, p: StoredPole) -> Expansion {
        let ([x, y, z], [d, e, f]) = (self.off_exact(p), self.along_exact());
        x.mul(&d).add(&y.mul(&e)).add(&z.mul(&f))
    }

    /// Whether `p`, `w > 0`, stands no farther than `tol` from the line through `a` and `b`:
    /// `|(h - w a) x (b - a)| <= w tol |b - a|`, by its squares. `false` for a `tol` below 0 or
    /// anything not finite.
    fn near(&self, p: StoredPole) -> bool {
        let finite = |p: Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
        let (a, b, tol) = (self.a, self.b, self.tol);
        let sound = tol >= 0.0 && tol.is_finite() && p.w.is_finite();
        if !(sound && finite(p.h) && finite(a) && finite(b)) {
            return false;
        }
        let along = self.along();
        let bar = Ivl::from(p.w) * Ivl::from(tol);
        let far = self.off(p).cross(along).norm_squared();
        let near = bar * bar * along.norm_squared();
        if far.hi <= near.lo {
            return true;
        }
        if far.lo > near.hi {
            return false;
        }
        // perf: exact sums, only for a pole the intervals cannot place
        let ([x, y, z], d) = (self.off_exact(p), self.along_exact());
        let [i, j, k] = &d;
        let far = squared(&[
            y.mul(k).sub(&z.mul(j)),
            z.mul(i).sub(&x.mul(k)),
            x.mul(j).sub(&y.mul(i)),
        ]);
        let bar = Expansion::of(p.w).mul(&Expansion::of(tol));
        far.sub(&bar.mul(&bar).mul(&squared(&d))).sign() <= 0
    }

    /// Whichever of `top` and `p` stands farther along the chord; `None` where `p` stands back
    /// from `top` by more than `tol`. With `s` a pole's [`Self::way_exact`], `p` is back by
    /// `(s_top w - s w_top) / (w_top w |b - a|)`; the numerator's sign, and its square against
    /// `(tol w_top w)^2 |b - a|^2`, decide, so no quotient is rounded.
    fn farther(&self, top: StoredPole, p: StoredPole) -> Option<StoredPole> {
        let along = self.along();
        let way = |q: StoredPole| self.off(q).dot(along);
        let back = way(top) * Ivl::from(p.w) - way(p) * Ivl::from(top.w);
        if back.hi <= 0.0 {
            return Some(p);
        }
        let bar = Ivl::from(self.tol) * Ivl::from(top.w) * Ivl::from(p.w);
        let bar = bar * bar * along.norm_squared();
        if back.lo > 0.0 {
            let back = back * back;
            if back.hi <= bar.lo {
                return Some(top);
            }
            if back.lo > bar.hi {
                return None;
            }
        }
        // perf: exact sums, only for two poles the intervals cannot order
        let of = Expansion::of;
        let back = self.way_exact(top).mul(&of(p.w));
        let back = back.sub(&self.way_exact(p).mul(&of(top.w)));
        if back.sign() <= 0 {
            return Some(p);
        }
        let bar = of(self.tol).mul(&of(top.w)).mul(&of(p.w));
        let bar = bar.mul(&bar).mul(&squared(&self.along_exact()));
        (back.mul(&back).sub(&bar).sign() <= 0).then_some(top)
    }
}

impl Curve {
    /// How many numbers and points this curve is stored in, 1 for a kind of a few: what a caller
    /// that compares it, or goes through all of it, pays for.
    #[must_use]
    pub fn stored_len(&self) -> usize {
        match self {
            Self::Nurbs(n) => n.knots().len() + n.points().len(),
            Self::Line(_)
            | Self::Circle(_)
            | Self::Ellipse(_)
            | Self::Parabola(_)
            | Self::Hyperbola(_) => 1,
        }
    }

    /// The parameter's domain: [`ParamDomain::Unbounded`] for a line, a parabola and a
    /// hyperbola, [`ParamDomain::TURN`] for a circle and an ellipse, [`ParamDomain::Bounded`] by its knots for a NURBS
    /// curve.
    #[inline]
    #[must_use]
    pub fn domain(&self) -> ParamDomain {
        dispatch!(self, c => c.domain(), n => ParamDomain::Bounded(n.domain()))
    }

    /// The line this curve is, by the same parameter: a [`Curve::Line`] as it is, or a NURBS
    /// curve of degree 1 with two control points of one weight, which runs between them at an
    /// even speed (and on past its knots, as the line does). `None` for every other curve, and
    /// for two control points at one place.
    #[must_use]
    pub fn as_line(&self) -> Option<Line> {
        let n = match self {
            Self::Line(l) => return Some(*l),
            Self::Nurbs(n) => n,
            _ => return None,
        };
        let [p, q] = n.points() else { return None };
        // two stored numbers, equal or not
        let uneven = matches!(n.weights(), Some([a, b]) if a != b);
        if n.degree() != 1 || uneven {
            return None;
        }
        let over = n.domain();
        let (p, q) = (point3(*p), point3(*q));
        let velocity = (q - p) / over.length();
        Line::new(p - velocity * over.min(), velocity).ok()
    }

    /// The start and unit direction of the line this curve lies on over `interval`, within
    /// `tol`: a line as it is, or a NURBS curve with positive weights whose stored poles all lie
    /// within `tol` of the line through its ends and run along it one way, none back by more than
    /// `tol` from the farthest before it. The line is the one through the curve's two ends as
    /// evaluated, rounded points.
    ///
    /// A point of the curve is the quotient of one blend of the stored numerators and weights, so
    /// with positive weights it is a convex combination of the poles `H / w` (the strong convex hull
    /// property) and stands no farther from the line than they do. Poles that run one way exactly
    /// (`tol` 0) cover the segment between the ends once; at a `tol` above 0 the curve may turn back,
    /// by no more than `tol`. Distance and order are decided without rounding ([`Chord`]). A rational
    /// curve's control points do not say either: `H` is their rounded product with `w` (row PF7990).
    /// `None` for anything else, and for ends at one place.
    #[must_use]
    pub fn line_within(&self, interval: Extent1d, tol: f64) -> Option<(Point3, Vec3)> {
        let read = self.line_within_paid(interval, tol, || Ok::<_, core::convert::Infallible>(()));
        match read {
            Ok(line) => line,
            Err(never) => match never {},
        }
    }

    /// [`Curve::line_within`], with `each` asked before the curve's ends are evaluated and before each
    /// pole is read, for a caller that pays for the read or may stop it: a curve that leaves its line at
    /// its last pole is read to there. A line is not read.
    ///
    /// # Errors
    ///
    /// `each`'s, at once.
    pub fn line_within_paid<E>(
        &self,
        interval: Extent1d,
        tol: f64,
        mut each: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<(Point3, Vec3)>, E> {
        let unit = |v: Vec3| {
            let l = v.length();
            (l > 0.0 && l.is_finite()).then(|| v / l)
        };
        match self {
            Self::Line(l) => Ok(unit(l.direction()).map(|d| (l.point(interval.min()), d))),
            Self::Nurbs(n) => {
                each()?;
                let (a, b) = (self.point(interval.min()), self.point(interval.max()));
                let Some(dir) = unit(b - a) else {
                    return Ok(None);
                };
                let chord = Chord { a, b, tol };
                let mut top: Option<StoredPole> = None;
                let mut runs = |h: &[f64; 3], w: f64| {
                    let p = StoredPole { h: point3(*h), w };
                    let far = chord.near(p).then(|| match top {
                        Some(t) => chord.farther(t, p),
                        None => Some(p),
                    });
                    top = far.flatten();
                    top.is_some()
                };
                if let (Some(h), Some(w)) = (n.weighted_points(), n.weights()) {
                    for (h, &w) in h.iter().zip(w) {
                        each()?;
                        if !(w > 0.0 && runs(h, w)) {
                            return Ok(None);
                        }
                    }
                } else {
                    for p in n.points() {
                        each()?;
                        if !runs(p, 1.0) {
                            return Ok(None);
                        }
                    }
                }
                Ok(Some((a, dir)))
            }
            _ => Ok(None),
        }
    }

    /// The point at `t` (on the piece above `t` for a NURBS curve, which is continuous).
    #[inline]
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        dispatch!(self, c => c.point(t), n => point3(nurbs_point(n, t)))
    }

    /// The point and the first `D` derivatives at `t`, from `side` where the curve is not
    /// smooth there (at a NURBS curve's knot; an analytic kind is smooth everywhere).
    #[inline]
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        dispatch!(self, c => c.jet(t, side), n => jet3(nurbs_jet(n, t, side)))
    }

    /// The point at `t` in the scalar `T` (an enclosure in
    /// [`Ivl`](scx_num::interval::Ivl)).
    #[inline]
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point3<T> {
        dispatch!(self, c => c.point_over(t), n => point3(n.point_over(t, Approach::Above)))
    }

    /// The point and the first `D` derivatives at `t` in the scalar `T`, from `side` as
    /// [`Curve::jet`]. An interval holding a knot holds both sides' values there.
    #[inline]
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T, side: Approach) -> CurveJet<D, T> {
        dispatch!(self, c => c.jet_over(t), n => jet3(n.jet_over::<T, D>(t, side)))
    }

    /// [`Curve::jet_over`] with the point moved by `-about` (the derivatives as they are).
    ///
    /// A line or a circle or ellipse sums its point from its origin and local terms; here
    /// the origin is taken less `about` first, so for `about` near the curve the point
    /// carries the roundings of its distance from `about`, not of its distance from the
    /// coordinate origin (research 74 §83: a pcurve seen through a chart 1e6 mm out). The other
    /// kinds subtract `about` from the point.
    pub(crate) fn jet_about_over<T: Trig, const D: usize>(
        &self,
        t: T,
        side: Approach,
        about: Point3,
    ) -> CurveJet<D, T> {
        match self {
            Self::Line(c) => c.jet_about_over(t, about),
            Self::Circle(c) => c.jet_about_over(t, about),
            Self::Ellipse(c) => c.jet_about_over(t, about),
            _ => {
                let mut j = self.jet_over::<T, D>(t, side);
                let l = T::lift;
                let p = j.point;
                j.point = Point3::new(p.x - l(about.x), p.y - l(about.y), p.z - l(about.z));
                j
            }
        }
    }

    /// The displacement of the point at `t` from `about`, in the scalar `T`. For a line, circle
    /// or ellipse it carries the roundings of its distance from `about`, not of its distance
    /// from the coordinate origin; the other kinds subtract `about` from the point.
    #[must_use]
    pub fn point_about<T: Trig>(&self, t: T, about: Point3) -> Vec3<T> {
        self.jet_about_over::<T, 0>(t, Approach::Above, about)
            .point
            .to_vec()
    }

    /// An enclosure of the points over `[a, b]`, `a < b`: a NURBS curve's control hull over
    /// the range where its weights there are positive (crate `hull`), else
    /// [`Curve::point_over`]'s.
    #[must_use]
    pub fn enclose_over(&self, a: f64, b: f64) -> Point3<Ivl> {
        if let Self::Nurbs(n) = self
            && let Some(h) = hull_point(n, a, b)
        {
            return point3(h);
        }
        self.point_over(Ivl::new(a, b))
    }

    /// An enclosure of the points and first derivatives over `[a, b]`, `a < b`, each
    /// apart, as [`Curve::enclose_over`]: else [`Curve::jet_over`]'s from above (which holds
    /// both sides at a knot inside the range).
    #[must_use]
    pub fn enclose_jet_over(&self, a: f64, b: f64) -> CurveJet<1, Ivl> {
        if let Self::Nurbs(n) = self
            && let Some(h) = hull(n, a, b)
        {
            let [x, y, z] = h.d;
            return CurveJet {
                point: point3(h.point),
                d: [Vec3::new(x, y, z)],
            };
        }
        self.jet_over::<Ivl, 1>(Ivl::new(a, b), Approach::Above)
    }

    /// How many spans of a NURBS curve [`Curve::enclose_over`] and [`Curve::enclose_jet_over`] read at most
    /// over `[a, b]`, `a <= b`, repeated knots counted each; 1 for any other curve. A search of the knots, so
    /// a caller can pay for the reading before it.
    #[must_use]
    pub fn spans_over(&self, a: f64, b: f64) -> usize {
        let Self::Nurbs(n) = self else {
            return 1;
        };
        let knots = n.knots();
        let past = knots.partition_point(|&k| k <= a);
        1 + knots.partition_point(|&k| k < b).saturating_sub(past)
    }

    /// [`Curve::jet_over`] from above over `t`, met, where `t` is wider than a point and the
    /// curve is a NURBS curve, with the control hulls: the point and first derivative with
    /// [`Curve::enclose_jet_over`]'s, and each higher derivative with the hull of that
    /// order's hodograph control points over the spans `t` meets (crate `hull`; a rational
    /// curve's by the quotient rule from its homogeneous points' and weight's, seeded with
    /// the point and first derivative met here). Each enclosure is never wider than
    /// `jet_over`'s. On a traced curve of many short spans, or a short rational piece cut
    /// from a longer curve (row `PF992`), the interval evaluator's derivatives over a run
    /// that meets a span in part are many times their true variation, which a box test over
    /// the run sees as an ill-conditioned system (research 80, `BL31c`); the hulls are not.
    #[must_use]
    pub fn enclose_derivs_over<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        self.derivs_over::<K>(t, false, false)
    }

    /// [`Curve::enclose_derivs_over`] with a NURBS curve's derivatives of each order below
    /// `K` also centred on the next ([`NurbsCurve::jet_centred_over`]): never wider, much
    /// narrower over a piece far shorter than its spans. For the property search, which
    /// halves pieces down to the floats (PF2407: a radius search on spans `1e-6` long did
    /// not end).
    #[must_use]
    pub fn enclose_derivs_centred<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        self.derivs_over::<K>(t, false, true)
    }

    /// [`Curve::enclose_derivs_over`] that also reads a NURBS curve over a range wholly past
    /// an end of its domain, no farther than the domain is long: each higher derivative
    /// the end piece's hull continued there (crate `hull`, `derivatives_continued`). For a
    /// caller that reads a curve past its ends on purpose: a round's spine read past its
    /// vertex by the trace's run-out (row `PF1756`, a twisted sweep's helical rim). Every
    /// other caller keeps [`Curve::enclose_derivs_over`], where such a range has only the
    /// interval evaluator's enclosure.
    #[must_use]
    pub fn enclose_derivs_continued<const K: usize>(&self, t: Ivl) -> CurveJet<K, Ivl> {
        self.derivs_over::<K>(t, true, false)
    }

    /// The point and first two derivatives over `t`, wider than a point, from a NURBS
    /// curve's control hulls alone (crate `hull`), with the second derivative also centred
    /// on the third about `t`'s middle `m`: `C''(m) + C'''(t) (t - m)`, where no knot lies
    /// inside `t` (the mean value theorem on one polynomial piece). The interval evaluator
    /// is not run: its enclosure of the second derivative over a piece of a span grows with
    /// the control points' size over the knot spacing cubed times the piece's width (on a
    /// screw's seam of 16,348 rational spans, `|C''|` about 21.5, a quarter span gave
    /// `[-3593, 3599]`), the hulls' only with the curve's own variation: the point and the
    /// first derivative by the blossoms over `t` itself, the second and third by the
    /// hodographs' control points over the spans met, the second then narrowed to `C'''`'s
    /// size times `t`'s width (row PF2661). Every enclosure holds its value at each
    /// parameter of `t`. A curve that is not NURBS, a range with no hull (a weight not
    /// positive, a range past the domain) or an empty range takes [`Curve::jet_over`]'s from
    /// above.
    #[must_use]
    pub fn enclose_jet2_hull_centred(&self, t: Ivl) -> CurveJet<2, Ivl> {
        let basis = || self.jet_over::<Ivl, 2>(t, Approach::Above);
        let Self::Nurbs(n) = self else {
            return basis();
        };
        if t.lo.partial_cmp(&t.hi) != Some(core::cmp::Ordering::Less) {
            return basis();
        }
        let Some(h) = hull(n, t.lo, t.hi) else {
            return basis();
        };
        let Some([d1, d2, d3]) = derivatives::<3, 3>(n, t.lo, t.hi, (h.point, h.d)) else {
            return basis();
        };
        let knots = n.knots();
        let inside = knots.partition_point(|&k| k <= t.lo) < knots.partition_point(|&k| k < t.hi);
        let d2 = if inside {
            d2
        } else {
            let m = 0.5 * t.lo + 0.5 * t.hi;
            let (_, [_, at]) = n.jet_over::<Ivl, 2>(Ivl::from(m), Approach::Above);
            let dt = t - Ivl::from(m);
            [0, 1, 2].map(|i| match (d2.get(i), at.get(i), d3.get(i)) {
                (Some(&x), Some(&c), Some(&dx)) => x.narrowed(c + dx * dt),
                _ => Ivl::whole(),
            })
        };
        let d1 = [0, 1, 2].map(|i| match (h.d.get(i), d1.get(i)) {
            (Some(&x), Some(&y)) => x.narrowed(y),
            _ => Ivl::whole(),
        });
        jet3((h.point, [d1, d2]))
    }

    /// [`Curve::enclose_derivs_over`], with `past` [`Curve::enclose_derivs_continued`] and
    /// with `centre` [`Curve::enclose_derivs_centred`].
    fn derivs_over<const K: usize>(&self, t: Ivl, past: bool, centre: bool) -> CurveJet<K, Ivl> {
        let mut j = match self {
            Self::Nurbs(n) if centre => jet3(n.jet_centred_over::<Ivl, K>(t, Approach::Above)),
            _ => self.jet_over::<Ivl, K>(t, Approach::Above),
        };
        let Self::Nurbs(n) = self else {
            return j;
        };
        if t.lo.is_nan() || t.hi.is_nan() || t.lo >= t.hi {
            return j;
        }
        let meet3 = |v: &mut Vec3<Ivl>, h: [Ivl; 3]| {
            let [x, y, z] = h;
            *v = Vec3::new(v.x.narrowed(x), v.y.narrowed(y), v.z.narrowed(z));
        };
        if let Some(h) = hull(n, t.lo, t.hi) {
            let [x, y, z] = h.point;
            j.point = Point3::new(
                j.point.x.narrowed(x),
                j.point.y.narrowed(y),
                j.point.z.narrowed(z),
            );
            if let Some(d) = j.d.first_mut() {
                meet3(d, h.d);
            }
        }
        let hd = match (K > 1, past) {
            (false, _) => None,
            (true, true) => derivatives_continued::<3, K>(n, t.lo, t.hi, seed3(&j)),
            (true, false) => derivatives::<3, K>(n, t.lo, t.hi, seed3(&j)),
        };
        if let Some(hd) = hd {
            for (d, h) in j.d.iter_mut().zip(hd).skip(1) {
                meet3(d, h);
            }
        }
        j
    }

    /// The point at each of `ts`, into `out`: `out[i]` is [`Curve::point`]`(ts[i])`, bit
    /// for bit (a NaN is a NaN; Rust leaves its sign and payload open). The kind is matched
    /// once, and a conic reads its frame's axes once.
    ///
    /// # Panics
    ///
    /// If `ts` and `out` differ in length.
    pub fn eval_many(&self, ts: &[f64], out: &mut [Point3]) {
        assert_eq!(
            ts.len(),
            out.len(),
            "eval_many: ts and out differ in length"
        );
        match self {
            Self::Line(l) => {
                for (p, &t) in out.iter_mut().zip(ts) {
                    *p = l.point(t);
                }
            }
            Self::Circle(c) => c.fill(ts, out),
            Self::Ellipse(e) => e.fill(ts, out),
            Self::Parabola(c) => c.fill(ts, out),
            Self::Hyperbola(c) => c.fill(ts, out),
            Self::Nurbs(n) => {
                for (p, &t) in out.iter_mut().zip(ts) {
                    *p = point3(nurbs_point(n, t));
                }
            }
        }
    }
}

/// The coordinates the control points `at` of `n` all share, as real numbers ([`Curve2::held`]).
fn held_by(n: &NurbsCurve<2>, at: core::ops::Range<usize>) -> [Option<f64>; 2] {
    let held = |k: usize| {
        let points = n.points().get(at.clone())?;
        let first = points.first()?.get(k).copied()?;
        let on = Expansion::of(first);
        let all = match n.weighted_points().zip(n.weights()) {
            None => points.iter().all(|p| p.get(k) == Some(&first)),
            Some((q, w)) => q
                .get(at.clone())?
                .iter()
                .zip(w.get(at.clone())?)
                .all(|(q, w)| {
                    q.get(k).is_some_and(|&q| {
                        Expansion::of(q).sub(&on.mul(&Expansion::of(*w))).sign() == 0
                    })
                }),
        };
        all.then_some(first)
    };
    [held(0), held(1)]
}

impl Curve2 {
    /// How many numbers and points this curve is stored in, as [`Curve::stored_len`]: of one
    /// through a chart ([`OnChart`]), the 3-D curve's.
    #[must_use]
    pub fn stored_len(&self) -> usize {
        match self {
            Self::Nurbs(n) => n.knots().len() + n.points().len(),
            Self::OnChart(on) => 1 + on.curve().stored_len(),
            Self::Line(_)
            | Self::Circle(_)
            | Self::Ellipse(_)
            | Self::Parabola(_)
            | Self::Hyperbola(_)
            | Self::AngleLine(_)
            | Self::AngleWave(_)
            | Self::BoostLine(_) => 1,
        }
    }

    /// The line this curve is, by the same parameter, as [`Curve::as_line`]: a
    /// [`Curve2::Line`] as it is, or a NURBS curve of degree 1 with two control points of one
    /// weight (a recorded pcurve's straight piece). `None` for every other curve, and for two
    /// control points at one place.
    #[must_use]
    pub fn as_line(&self) -> Option<Line2> {
        let n = match self {
            Self::Line(l) => return Some(*l),
            Self::Nurbs(n) => n,
            _ => return None,
        };
        let [p, q] = n.points() else { return None };
        // two stored numbers, equal or not
        let uneven = matches!(n.weights(), Some([a, b]) if a != b);
        if n.degree() != 1 || uneven {
            return None;
        }
        let over = n.domain();
        let (p, q) = (point2(*p), point2(*q));
        let velocity = (q - p) / over.length();
        Line2::new(p - velocity * over.min(), velocity).ok()
    }

    /// The coordinates this curve holds exactly, `[x, y]`: an axis-parallel line's, or one that
    /// every control point of a NURBS curve shares. A rational curve is read from its stored
    /// homogeneous points `q` and weights `w`, so it holds `k` only where every `q` is `k w` as
    /// real numbers: a `q` rounded off that moves the curve off `k` between its control points,
    /// by an ulp of `k`, which is no small part of a net's span far from zero.
    #[must_use]
    pub fn held(&self) -> [Option<f64>; 2] {
        match self {
            Self::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                [(d.x == 0.0).then_some(o.x), (d.y == 0.0).then_some(o.y)]
            }
            Self::Nurbs(n) => held_by(n, 0..n.points().len()),
            _ => [None, None],
        }
    }

    /// The coordinates this curve holds exactly on the one polynomial piece `t` lies in, on
    /// `side` of a knot: [`Curve2::held`] of that piece's own control points, so a curve can
    /// come up to a line on one piece and run along it on the next.
    ///
    /// `None` says only that no double is proved to be held: the piece moves in the coordinate,
    /// or it holds a number that is not a double (every `q` 1 and every `w` 3 is a third
    /// throughout), or `t` lies in no span of the curve's knots.
    #[must_use]
    pub fn held_at(&self, t: f64, side: Approach) -> [Option<f64>; 2] {
        match self {
            Self::Nurbs(n) => n.knot_vector().span(t, side).map_or([None, None], |i| {
                held_by(n, i.saturating_sub(n.degree())..i + 1)
            }),
            _ => self.held(),
        }
    }

    /// The parameter's domain, as [`Curve::domain`].
    #[inline]
    #[must_use]
    pub fn domain(&self) -> ParamDomain {
        dispatch!(self, c => c.domain(), n => ParamDomain::Bounded(n.domain()), a => a.domain())
    }

    /// The point at `t`, as [`Curve::point`].
    #[inline]
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        dispatch!(self, c => c.point(t), n => point2(nurbs_point(n, t)), a => a.point(t))
    }

    /// The point and the first `D` derivatives at `t`, from `side` as [`Curve::jet`].
    #[inline]
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet2<D> {
        dispatch!(self, c => c.jet(t, side), n => jet2(nurbs_jet(n, t, side)), a => a.jet(t, side))
    }

    /// The point at `t` in the scalar `T`.
    #[inline]
    #[must_use]
    pub fn point_over<T: Trig>(&self, t: T) -> Point2<T> {
        dispatch!(
            self,
            c => c.point_over(t),
            n => point2(n.point_over(t, Approach::Above)),
            a => a.point_over(t)
        )
    }

    /// The point and the first `D` derivatives at `t` in the scalar `T`, from `side` as
    /// [`Curve::jet_over`].
    #[inline]
    #[must_use]
    pub fn jet_over<T: Trig, const D: usize>(&self, t: T, side: Approach) -> CurveJet2<D, T> {
        dispatch!(
            self,
            c => c.jet_over(t),
            n => jet2(n.jet_over::<T, D>(t, side)),
            a => a.jet_over(t, side)
        )
    }

    /// An enclosure of the points over `[a, b]`, `a < b`: a NURBS curve's control hull over
    /// the range where its weights there are positive, an [`OnChart`]'s chart of its 3-D
    /// curve's [`Curve::enclose_over`], else [`Curve2::point_over`]'s.
    #[must_use]
    pub fn enclose_over(&self, a: f64, b: f64) -> Point2<Ivl> {
        match self {
            Self::Nurbs(n) => match hull_point(n, a, b) {
                Some(h) => point2(h),
                None => self.point_over(Ivl::new(a, b)),
            },
            Self::OnChart(c) => c.enclose_over(a, b),
            _ => self.point_over(Ivl::new(a, b)),
        }
    }

    /// [`Curve2::enclose_over`], an [`OnChart`]'s by [`OnChart::enclose_boxed_over`].
    #[must_use]
    pub fn enclose_boxed_over(&self, a: f64, b: f64) -> Point2<Ivl> {
        match self {
            Self::OnChart(c) => c.enclose_boxed_over(a, b),
            _ => self.enclose_over(a, b),
        }
    }

    /// [`Curve2::enclose_boxed_over`], and no wider than what the curve's own numbers say
    /// exactly, so that a pcurve along its surface's end is not taken past it by an enclosure's
    /// rounding. A NURBS curve with no weights keeps within its control points, a line at the
    /// coordinate it does not move along, an [`AngleLine2`] of no rate at its other one.
    /// A rational curve is its weighted points over its weights, and those products are rounded
    /// where it is made, so its control points do not bound it: its enclosure stands.
    #[must_use]
    pub fn enclose_held_over(&self, a: f64, b: f64) -> Point2<Ivl> {
        let near = self.enclose_boxed_over(a, b);
        let [x, y] = match self {
            Self::Line(line) => {
                let (o, d) = (line.origin(), line.direction());
                [(o.x, d.x), (o.y, d.y)].map(|(o, d)| (d == 0.0).then_some(Ivl::from(o)))
            }
            Self::AngleLine(c) if c.rate() == 0.0 => {
                let other = Some(Ivl::from(c.other()));
                match c.axis() {
                    AngleAxis::U => [None, other],
                    AngleAxis::V => [other, None],
                }
            }
            Self::Nurbs(n)
                if n.domain().min() <= a && b <= n.domain().max() && !n.is_rational() =>
            {
                let over = |k: usize| {
                    let at = n.points().iter().filter_map(|p| p.get(k)).copied();
                    Extent1d::hull(at).map(|e| Ivl::new(e.min(), e.max()))
                };
                [over(0), over(1)]
            }
            _ => [None, None],
        };
        let meet = |x: Ivl, exact: Option<Ivl>| exact.map_or(x, |e| x.narrowed(e));
        Point2::new(meet(near.x, x), meet(near.y, y))
    }

    /// An enclosure of the points and first derivatives over `[a, b]`, `a < b`, each
    /// apart, as [`Curve2::enclose_over`]: else [`Curve2::jet_over`]'s from above.
    #[must_use]
    pub fn enclose_jet_over(&self, a: f64, b: f64) -> CurveJet2<1, Ivl> {
        match self {
            Self::Nurbs(n) => match hull(n, a, b) {
                Some(h) => {
                    let [x, y] = h.d;
                    CurveJet2 {
                        point: point2(h.point),
                        d: [Vec2::new(x, y)],
                    }
                }
                None => self.jet_over::<Ivl, 1>(Ivl::new(a, b), Approach::Above),
            },
            Self::OnChart(c) => c.enclose_jet_over(a, b),
            _ => self.jet_over::<Ivl, 1>(Ivl::new(a, b), Approach::Above),
        }
    }

    /// [`Curve2::jet_over`] from above over `t`, met with the control hulls where `t` is
    /// wider than a point and the curve is a NURBS curve, as [`Curve::enclose_derivs_over`]:
    /// each enclosure is never wider than `jet_over`'s, and each order's hull is the same
    /// whatever `K`.
    #[must_use]
    pub fn enclose_derivs_over<const K: usize>(&self, t: Ivl) -> CurveJet2<K, Ivl> {
        let mut j = self.jet_over::<Ivl, K>(t, Approach::Above);
        let Self::Nurbs(n) = self else {
            return j;
        };
        if t.lo.is_nan() || t.hi.is_nan() || t.lo >= t.hi {
            return j;
        }
        let meet2 = |v: &mut Vec2<Ivl>, h: [Ivl; 2]| {
            let [x, y] = h;
            *v = Vec2::new(v.x.narrowed(x), v.y.narrowed(y));
        };
        if let Some(h) = hull(n, t.lo, t.hi) {
            let [x, y] = h.point;
            j.point = Point2::new(j.point.x.narrowed(x), j.point.y.narrowed(y));
            if let Some(d) = j.d.first_mut() {
                meet2(d, h.d);
            }
        }
        if K > 1
            && let Some(hd) = derivatives::<2, K>(n, t.lo, t.hi, seed2(&j))
        {
            for (d, h) in j.d.iter_mut().zip(hd).skip(1) {
                meet2(d, h);
            }
        }
        j
    }

    /// The point at each of `ts`, into `out`, as [`Curve::eval_many`].
    ///
    /// # Panics
    ///
    /// If `ts` and `out` differ in length.
    pub fn eval_many(&self, ts: &[f64], out: &mut [Point2]) {
        assert_eq!(
            ts.len(),
            out.len(),
            "eval_many: ts and out differ in length"
        );
        match self {
            Self::Line(l) => {
                for (p, &t) in out.iter_mut().zip(ts) {
                    *p = l.point(t);
                }
            }
            Self::Circle(c) => c.fill(ts, out),
            Self::Ellipse(e) => e.fill(ts, out),
            Self::Parabola(c) => c.fill(ts, out),
            Self::Hyperbola(c) => c.fill(ts, out),
            Self::Nurbs(n) => {
                for (p, &t) in out.iter_mut().zip(ts) {
                    *p = point2(nurbs_point(n, t));
                }
            }
            Self::AngleLine(a) => a.fill(ts, out),
            Self::AngleWave(a) => a.fill(ts, out),
            Self::BoostLine(a) => a.fill(ts, out),
            Self::OnChart(a) => a.fill(ts, out),
        }
    }
}

macro_rules! from_kind {
    ($enum:ident: $($kind:ident => $arm:ident),*) => {$(
        impl From<$kind> for $enum {
            fn from(c: $kind) -> Self {
                Self::$arm(c)
            }
        }
    )*};
}

from_kind!(Curve: Line => Line, Circle => Circle, Ellipse => Ellipse, Parabola => Parabola, Hyperbola => Hyperbola);
from_kind!(Curve2: Line2 => Line, Circle2 => Circle, Ellipse2 => Ellipse, Parabola2 => Parabola, Hyperbola2 => Hyperbola, AngleLine2 => AngleLine, AngleWave2 => AngleWave, BoostLine2 => BoostLine);

impl From<OnChart> for Curve2 {
    fn from(c: OnChart) -> Self {
        Self::OnChart(Arc::new(c))
    }
}

macro_rules! from_nurbs {
    ($enum:ident, $d:literal) => {
        impl From<Arc<NurbsCurve<$d>>> for $enum {
            fn from(c: Arc<NurbsCurve<$d>>) -> Self {
                Self::Nurbs(c)
            }
        }

        impl From<NurbsCurve<$d>> for $enum {
            fn from(c: NurbsCurve<$d>) -> Self {
                Self::Nurbs(Arc::new(c))
            }
        }
    };
}

from_nurbs!(Curve, 3);
from_nurbs!(Curve2, 2);

/// Whether the control points `points` stop exactly at end `end` (0: the start, 1: the end):
/// the end leg zero (the two end points the same point) and the next leg not, so the speed
/// vanishes there and the limit tangent is that next leg's direction, with no threshold read
/// (the planar rule of [`scx_curve::EndSupport::BoundsPlane`]).
pub fn exact_zero_leg<P: PartialEq>(points: &[P], end: usize) -> bool {
    let n = points.len();
    if n < 3 {
        return false;
    }
    let (i, j, k) = if end == 0 {
        (0, 1, 2)
    } else {
        (n - 1, n - 2, n - 3)
    };
    match (points.get(i), points.get(j), points.get(k)) {
        (Some(e), Some(x), Some(y)) => e == x && x != y,
        _ => false,
    }
}

impl Curve {
    /// Whether the curve stops at `t` with zero speed, exactly (row `PF3223`): a NURBS curve
    /// clamped at the end of its domain that is `t`, its end leg zero and the next not
    /// ([`exact_zero_leg`]: `C'(t) = 0` and `C''(t)` a positive multiple of the next leg
    /// from the end, a rational curve's too). Then a chord of any run from that end points
    /// within the cone of `C''` over the run ([`Curve::stops_at`]'s callers, the loop check's
    /// shared vertex). `false` for every other kind and place.
    #[must_use]
    pub fn stops_at(&self, t: f64) -> bool {
        let Self::Nurbs(n) = self else {
            return false;
        };
        let (d, p, k) = (n.domain(), n.degree(), n.knots());
        if t == d.min() && k.iter().take(p + 1).all(|&x| x == t) {
            exact_zero_leg(n.points(), 0)
        } else if t == d.max() && k.iter().rev().take(p + 1).all(|&x| x == t) {
            exact_zero_leg(n.points(), 1)
        } else {
            false
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use scx_base::hash::Rng;
    use scx_num::frame::{Frame, Frame2, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    use crate::arcs::Arcs;

    const SIDES: [Approach; 2] = [Approach::Below, Approach::Above];

    /// An angle line of no rate is held at its other coordinate, to the bit; one with a rate is not.
    #[test]
    fn an_angle_line_is_held_at_the_coordinate_it_does_not_move_along() {
        let arcs = Arcs::half();
        for axis in [AngleAxis::U, AngleAxis::V] {
            for (other, rate) in [(-1.0, 0.0), (0.7, 0.0), (0.0, 0.0), (0.7, 1e-16)] {
                let line = AngleLine2::new(arcs, axis, 0.2, Sense::Forward, other, rate).unwrap();
                let at = Curve2::AngleLine(line).enclose_held_over(0.1, 0.9);
                let (moves, still) = match axis {
                    AngleAxis::U => (at.x, at.y),
                    AngleAxis::V => (at.y, at.x),
                };
                assert!(moves.hi - moves.lo > 0.1, "{moves:?}");
                let held = still.lo == other && still.hi == other;
                assert_eq!(held, rate == 0.0, "{other} {rate}: {still:?}");
            }
        }
    }

    /// A segment stored as a NURBS curve is its line by the same parameter: over knots that do
    /// not start at 0 or run the segment's length, either way along it, from any part of it,
    /// and past its knots. Equal weights change nothing; unequal ones bend the parameter, so
    /// that one is no line by its own.
    #[test]
    fn a_nurbs_segment_is_a_line_by_its_own_parameter() {
        let (p, q) = ([3.0, -7.0, 11.0], [-40.0, 25.0, 2.5]);
        let nurbs = |knots: [f64; 2], ends: [[f64; 3]; 2], w: Option<Vec<f64>>| {
            let [a, b] = knots;
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends.to_vec(), w).unwrap()))
        };
        for knots in [[0.0, 1.0], [0.0, 54.3], [-12.5, -3.25], [5.0, 905.0]] {
            for ends in [[p, q], [q, p]] {
                for w in [None, Some(vec![1.0; 2]), Some(vec![0.3; 2])] {
                    let c = nurbs(knots, ends, w);
                    let line = Curve::Line(c.as_line().unwrap());
                    let [a, b] = knots;
                    for s in [-0.25, 0.0, 0.125, 0.5, 0.8, 1.0, 1.5] {
                        let t = a + s * (b - a);
                        let (x, y) = (c.jet::<2>(t, SIDES[0]), line.jet::<2>(t, SIDES[0]));
                        assert!((x.point - y.point).length() < 1e-12, "{knots:?} {s}");
                        assert!((x.d[0] - y.d[0]).length() < 1e-13, "{knots:?} {s}");
                        assert!(x.d[1].length() < 1e-13, "{knots:?} {s}");
                    }
                }
            }
        }
        assert_eq!(
            nurbs([0.0, 1.0], [p, q], Some(vec![1.0, 2.0])).as_line(),
            None
        );
        assert_eq!(nurbs([0.0, 1.0], [p, p], None).as_line(), None);
    }

    fn signed(rng: &mut Rng, scale: f64) -> f64 {
        scale * rng.next_signed_unit()
    }

    fn sense(i: usize) -> Sense {
        if i.is_multiple_of(2) {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    }

    /// NURBS curves of every knot and weight kind, degrees 1..=4 and 9 (the wide kernel),
    /// without the picks whose interior knot repeats `p + 1` times, which are not curves.
    fn nurbs<const D: usize>(rng: &mut Rng) -> Vec<NurbsCurve<D>> {
        let mut out = Vec::new();
        for degree in [1, 2, 3, 4, 9] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = Spec {
                        degree,
                        count: degree + 3,
                        knots,
                    };
                    let d = sample::curve::<D>(rng, spec, weights);
                    let c = KnotVector::new(d.degree, d.knots)
                        .and_then(|k| NurbsCurve::new(k, d.points, d.weights));
                    out.extend(c.ok());
                }
            }
        }
        assert!(out.len() > 30, "{}", out.len());
        out
    }

    pub(crate) fn curves(seed: u64) -> Vec<Curve> {
        let mut rng = Rng::new(seed);
        let mut out: Vec<Curve> = nurbs::<3>(&mut rng).into_iter().map(Curve::from).collect();
        for (i, scale) in [1.0, 1e-3, 1e4].into_iter().cycle().take(60).enumerate() {
            let p = Point3::from(core::array::from_fn(|_| signed(&mut rng, scale)));
            let v = Vec3::from(core::array::from_fn(|_| signed(&mut rng, scale)));
            let x = Vec3::from(core::array::from_fn(|_| signed(&mut rng, 1.0)));
            let (a, b) = (
                Length::from_mm(scale * (0.25 + rng.next_f64())),
                Length::from_mm(scale * (0.25 + rng.next_f64())),
            );
            if let Ok(l) = Line::new(p, v) {
                out.push(l.into());
            }
            if let Some(f) = Frame::new(p, v, x) {
                out.push(Circle::new(f, a, sense(i)).unwrap().into());
                out.push(Ellipse::new(f, a, b, sense(i)).unwrap().into());
                out.push(Parabola::new(f, a, sense(i)).unwrap().into());
                out.push(Hyperbola::new(f, a, b, sense(i)).unwrap().into());
            }
        }
        out
    }

    pub(crate) fn curves2(seed: u64) -> Vec<Curve2> {
        let mut rng = Rng::new(seed);
        let mut out: Vec<Curve2> = nurbs::<2>(&mut rng).into_iter().map(Curve2::from).collect();
        for (i, scale) in [1.0, 1e-3, 1e4].into_iter().cycle().take(60).enumerate() {
            let p = Point2::new(signed(&mut rng, scale), signed(&mut rng, scale));
            let v = Vec2::new(signed(&mut rng, scale), signed(&mut rng, scale));
            let (a, b) = (
                Length::from_mm(scale * (0.25 + rng.next_f64())),
                Length::from_mm(scale * (0.25 + rng.next_f64())),
            );
            if let Ok(l) = Line2::new(p, v) {
                out.push(l.into());
            }
            if let Some(f) = Frame2::new(p, v) {
                out.push(Circle2::new(f, a, sense(i)).unwrap().into());
                out.push(Ellipse2::new(f, a, b, sense(i)).unwrap().into());
                out.push(Parabola2::new(f, a, sense(i)).unwrap().into());
                out.push(Hyperbola2::new(f, a, b, sense(i)).unwrap().into());
            }
        }
        out
    }

    /// Angle waves on two turns, each sense.
    pub(crate) fn angle_waves() -> Vec<Curve2> {
        let mut out = Vec::new();
        for arcs in [Arcs::turn(1.0), Arcs::turn(40.0)] {
            for sense in [Sense::Forward, Sense::Reversed] {
                out.push(
                    AngleWave2::new(arcs, -0.7, sense, 2.0, 0.5, -1.25)
                        .unwrap()
                        .into(),
                );
            }
        }
        out
    }

    /// Boost lines on three pieces, each sense and axis.
    pub(crate) fn boost_lines() -> Vec<Curve2> {
        let b = crate::Boosts::new(-1.25, 1.5, 3).unwrap();
        let mut out = Vec::new();
        for axis in [AngleAxis::U, AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                out.push(
                    BoostLine2::new(b, axis, 0.3, sense, 2.0, 0.5)
                        .unwrap()
                        .into(),
                );
            }
        }
        out
    }

    /// Angle lines on a turn and the half turn, each sense and axis.
    pub(crate) fn angle_lines() -> Vec<Curve2> {
        let mut out = Vec::new();
        for arcs in [Arcs::turn(1.0), Arcs::turn(40.0), Arcs::half()] {
            for axis in [AngleAxis::U, AngleAxis::V] {
                for sense in [Sense::Forward, Sense::Reversed] {
                    out.push(
                        AngleLine2::new(arcs, axis, -0.7, sense, 2.0, 0.5)
                            .unwrap()
                            .into(),
                    );
                }
            }
        }
        out
    }

    /// Ordinary parameters, large angles, signed zero, infinities and NaN, and parameters
    /// inside a NURBS curve's domain, `[0, 1]`.
    pub(crate) fn params(rng: &mut Rng) -> Vec<f64> {
        let mut t = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            1e-300,
            1e6,
            -3.75e5,
            f64::INFINITY,
            f64::NAN,
        ];
        t.extend((0..24).map(|_| 10.0 * rng.next_signed_unit()));
        t.extend((0..12).map(|_| rng.next_f64()));
        t
    }

    /// The bits, with every NaN one pattern: Rust leaves a NaN's sign and payload
    /// unspecified (an optimised loop and a single call may differ), so no caller can key on
    /// them. Signed zeros stay apart.
    pub(crate) fn bits(x: f64) -> u64 {
        if x.is_nan() {
            f64::NAN.to_bits()
        } else {
            x.to_bits()
        }
    }

    pub(crate) fn bits3(p: Point3) -> [u64; 3] {
        p.to_array().map(bits)
    }

    pub(crate) fn bits2(p: Point2) -> [u64; 2] {
        p.to_array().map(bits)
    }

    fn ibits(i: Ivl) -> [u64; 2] {
        [bits(i.lo), bits(i.hi)]
    }

    fn jbits<const D: usize>(j: &CurveJet<D>) -> Vec<[u64; 3]> {
        core::iter::once(bits3(j.point))
            .chain(j.d.iter().map(|v| v.to_array().map(bits)))
            .collect()
    }

    fn jbits2<const D: usize>(j: &CurveJet2<D>) -> Vec<[u64; 2]> {
        core::iter::once(bits2(j.point))
            .chain(j.d.iter().map(|v| v.to_array().map(bits)))
            .collect()
    }

    /// The kind's own calls, for comparison with the dispatch.
    struct Direct3 {
        domain: ParamDomain,
        point: Point3,
        jet: CurveJet<4>,
        jet0: CurveJet<0>,
        over: Point3<Ivl>,
        jet_over: CurveJet<2, Ivl>,
    }

    fn direct3(c: &Curve, t: f64, side: Approach) -> Direct3 {
        let w = Ivl::new(t, t + 0.25);
        macro_rules! of {
            ($k:expr) => {
                Direct3 {
                    domain: $k.domain(),
                    point: $k.point(t),
                    jet: $k.jet::<4>(t, side),
                    jet0: $k.jet::<0>(t, side),
                    over: $k.point_over(w),
                    jet_over: $k.jet_over::<Ivl, 2>(w),
                }
            };
        }
        match c {
            Curve::Line(k) => of!(k),
            Curve::Circle(k) => of!(k),
            Curve::Ellipse(k) => of!(k),
            Curve::Parabola(k) => of!(k),
            Curve::Hyperbola(k) => of!(k),
            // The curve's own calls: the jet as `derivs`, the order and the point together.
            Curve::Nurbs(n) => {
                let jet = |d: &[[f64; 3]]| CurveJet {
                    point: Point3::from_array(d[0]),
                    d: core::array::from_fn(|k| Vec3::from_array(d[k + 1])),
                };
                let nan = [[f64::NAN; 3]; 5];
                let (over, (q, d)) = (
                    n.point_over(w, Approach::Above),
                    n.jet_over::<Ivl, 2>(w, side),
                );
                Direct3 {
                    domain: ParamDomain::Bounded(n.domain()),
                    point: Point3::from_array(n.point(t, Approach::Above).unwrap_or(nan[0])),
                    jet: jet(&n.derivs::<5>(t, side).unwrap_or(nan)),
                    jet0: CurveJet {
                        point: Point3::from_array(n.derivs::<1>(t, side).map_or(nan[0], |d| d[0])),
                        d: [],
                    },
                    over: Point3::new(over[0], over[1], over[2]),
                    jet_over: CurveJet {
                        point: Point3::new(q[0], q[1], q[2]),
                        d: d.map(|[x, y, z]| Vec3::new(x, y, z)),
                    },
                }
            }
        }
    }

    #[test]
    fn dispatch_has_the_bits_of_the_kind() {
        let mut rng = Rng::new(21);
        let mut n = 0;
        for c in curves(20) {
            for t in params(&mut rng) {
                for side in SIDES {
                    let want = direct3(&c, t, side);
                    let w = Ivl::new(t, t + 0.25);
                    assert_eq!(c.domain(), want.domain);
                    assert_eq!(bits3(c.point(t)), bits3(want.point), "{c:?} {t}");
                    assert_eq!(jbits(&c.jet::<4>(t, side)), jbits(&want.jet));
                    assert_eq!(jbits(&c.jet::<0>(t, side)), jbits(&want.jet0));
                    let (got, exp) = (c.point_over(w).to_array(), want.over.to_array());
                    assert_eq!(got.map(ibits), exp.map(ibits));
                    let (got, exp) = (c.jet_over::<Ivl, 2>(w, side), want.jet_over);
                    assert_eq!(
                        got.point.to_array().map(ibits),
                        exp.point.to_array().map(ibits)
                    );
                    for k in 0..2 {
                        assert_eq!(
                            got.d[k].to_array().map(ibits),
                            exp.d[k].to_array().map(ibits)
                        );
                    }
                    n += 1;
                }
            }
        }
        assert!(n > 10_000, "{n}");
    }

    #[test]
    fn plane_dispatch_has_the_bits_of_the_kind() {
        let mut rng = Rng::new(23);
        let mut n = 0;
        for c in curves2(22)
            .into_iter()
            .chain(angle_lines())
            .chain(angle_waves())
            .chain(boost_lines())
            .chain(
                crate::chart::tests::pairs()
                    .into_iter()
                    .map(|(c, _)| c.into()),
            )
        {
            for t in params(&mut rng) {
                let w = Ivl::new(t, t + 0.25);
                for side in SIDES {
                    macro_rules! check {
                        ($k:expr) => {{
                            assert_eq!(c.domain(), $k.domain());
                            assert_eq!(bits2(c.point(t)), bits2($k.point(t)), "{c:?} {t}");
                            assert_eq!(jbits2(&c.jet::<4>(t, side)), jbits2(&$k.jet::<4>(t, side)));
                            assert_eq!(jbits2(&c.jet::<0>(t, side)), jbits2(&$k.jet::<0>(t, side)));
                            let (got, exp) = (c.point_over(w), $k.point_over(w));
                            assert_eq!([ibits(got.x), ibits(got.y)], [ibits(exp.x), ibits(exp.y)]);
                            let (got, exp) =
                                (c.jet_over::<Ivl, 1>(w, side), $k.jet_over::<Ivl, 1>(w));
                            let ivls = |j: CurveJet2<1, Ivl>| {
                                [j.point.x, j.point.y, j.d[0].x, j.d[0].y].map(ibits)
                            };
                            assert_eq!(ivls(got), ivls(exp));
                        }};
                    }
                    macro_rules! angle_check {
                        ($a:expr) => {{
                            let a = $a;
                            assert_eq!(c.domain(), a.domain());
                            assert_eq!(bits2(c.point(t)), bits2(a.point(t)), "{c:?} {t}");
                            assert_eq!(jbits2(&c.jet::<4>(t, side)), jbits2(&a.jet::<4>(t, side)));
                            let (got, exp) = (c.point_over(w), a.point_over(w));
                            assert_eq!([ibits(got.x), ibits(got.y)], [ibits(exp.x), ibits(exp.y)]);
                            let (got, exp) =
                                (c.jet_over::<Ivl, 1>(w, side), a.jet_over::<Ivl, 1>(w, side));
                            assert_eq!(
                                [got.point.x, got.point.y, got.d[0].x, got.d[0].y].map(ibits),
                                [exp.point.x, exp.point.y, exp.d[0].x, exp.d[0].y].map(ibits)
                            );
                            let mut out = [Point2::ORIGIN; 1];
                            c.eval_many(&[t], &mut out);
                            assert_eq!(bits2(out[0]), bits2(a.point(t)));
                        }};
                    }
                    match &c {
                        Curve2::Line(k) => check!(k),
                        Curve2::Circle(k) => check!(k),
                        Curve2::Ellipse(k) => check!(k),
                        Curve2::Parabola(k) => check!(k),
                        Curve2::Hyperbola(k) => check!(k),
                        Curve2::AngleLine(a) => angle_check!(a),
                        Curve2::AngleWave(a) => angle_check!(a),
                        Curve2::BoostLine(a) => angle_check!(a),
                        Curve2::OnChart(a) => angle_check!(a),
                        Curve2::Nurbs(n) => {
                            let nan = [[f64::NAN; 2]; 5];
                            let p = n.point(t, Approach::Above).unwrap_or(nan[0]);
                            let want = n.derivs::<5>(t, side).unwrap_or(nan);
                            let got = c.jet::<4>(t, side);
                            assert_eq!(c.domain(), ParamDomain::Bounded(n.domain()));
                            assert_eq!(bits2(c.point(t)), p.map(bits), "{c:?} {t}");
                            assert_eq!(bits2(got.point), want[0].map(bits));
                            for (g, w) in got.d.iter().zip(&want[1..]) {
                                assert_eq!(g.to_array().map(bits), w.map(bits));
                            }
                            let want0 = n.derivs::<1>(t, side).map_or(nan[0], |d| d[0]);
                            assert_eq!(bits2(c.jet::<0>(t, side).point), want0.map(bits));
                            let (got, exp) = (c.point_over(w), n.point_over(w, Approach::Above));
                            assert_eq!([ibits(got.x), ibits(got.y)], exp.map(ibits));
                            let got = c.jet_over::<Ivl, 1>(w, side);
                            let (q, d) = n.jet_over::<Ivl, 1>(w, side);
                            assert_eq!(
                                [got.point.x, got.point.y, got.d[0].x, got.d[0].y].map(ibits),
                                [q[0], q[1], d[0][0], d[0][1]].map(ibits)
                            );
                        }
                    }
                    n += 1;
                }
            }
        }
        assert!(n > 10_000, "{n}");
    }

    #[test]
    fn eval_many_has_the_bits_of_point() {
        let mut rng = Rng::new(25);
        for c in curves(24) {
            let ts = params(&mut rng);
            let mut out = vec![Point3::ORIGIN; ts.len()];
            c.eval_many(&ts, &mut out);
            for (p, &t) in out.iter().zip(&ts) {
                assert_eq!(bits3(*p), bits3(c.point(t)), "{c:?} {t}");
            }
            c.eval_many(&[], &mut []);
        }
        for c in curves2(26) {
            let ts = params(&mut rng);
            let mut out = vec![Point2::ORIGIN; ts.len()];
            c.eval_many(&ts, &mut out);
            for (p, &t) in out.iter().zip(&ts) {
                assert_eq!(bits2(*p), bits2(c.point(t)), "{c:?} {t}");
            }
        }
    }

    #[test]
    #[should_panic(expected = "differ in length")]
    fn eval_many_refuses_slices_of_different_lengths() {
        let c = Curve::from(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        c.eval_many(&[0.0, 1.0], &mut [Point3::ORIGIN]);
    }

    #[test]
    fn every_kind_converts_into_its_arm() {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let r = Length::from_mm(2.0);
        let l = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let c = Circle::new(f, r, Sense::Forward).unwrap();
        let e = Ellipse::new(f, r, Length::from_mm(1.0), Sense::Reversed).unwrap();
        assert_eq!(Curve::from(l), Curve::Line(l));
        assert_eq!(Curve::from(c), Curve::Circle(c));
        assert_eq!(Curve::from(e), Curve::Ellipse(e));
        assert_eq!(Curve::from(l).domain(), ParamDomain::Unbounded);
        assert_eq!(Curve::from(e).domain(), ParamDomain::TURN);
        let p = Parabola::new(f, r, Sense::Forward).unwrap();
        let h = Hyperbola::new(f, r, Length::from_mm(1.0), Sense::Reversed).unwrap();
        assert_eq!(Curve::from(p), Curve::Parabola(p));
        assert_eq!(Curve::from(h), Curve::Hyperbola(h));
        assert_eq!(Curve::from(h).domain(), ParamDomain::Unbounded);
        let f2 = Frame2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        let l2 = Line2::new(Point2::ORIGIN, Vec2::new(0.0, 1.0)).unwrap();
        let c2 = Circle2::new(f2, r, Sense::Forward).unwrap();
        let e2 = Ellipse2::new(f2, r, Length::from_mm(1.0), Sense::Forward).unwrap();
        assert_eq!(Curve2::from(l2), Curve2::Line(l2));
        assert_eq!(Curve2::from(c2), Curve2::Circle(c2));
        assert_eq!(Curve2::from(e2), Curve2::Ellipse(e2));
        let p2 = Parabola2::new(f2, r, Sense::Forward).unwrap();
        let h2 = Hyperbola2::new(f2, r, r, Sense::Forward).unwrap();
        assert_eq!(Curve2::from(p2), Curve2::Parabola(p2));
        assert_eq!(Curve2::from(h2), Curve2::Hyperbola(h2));
        assert_ne!(
            Curve::from(c),
            Curve::from(Ellipse::new(f, r, r, Sense::Forward).unwrap())
        );
        let mut rng = Rng::new(27);
        let n = nurbs::<3>(&mut rng).swap_remove(0);
        let shared = Arc::new(n.clone());
        assert_eq!(Curve::from(n.clone()), Curve::Nurbs(shared.clone()));
        assert!(matches!(Curve::from(shared.clone()), Curve::Nurbs(a) if Arc::ptr_eq(&a, &shared)));
        assert_eq!(
            Curve::from(n).domain(),
            ParamDomain::Bounded(shared.domain())
        );
        let n2 = nurbs::<2>(&mut rng).swap_remove(0);
        assert_eq!(Curve2::from(n2.clone()), Curve2::Nurbs(Arc::new(n2)));
    }

    /// The `f64` calls of a NURBS arm are NaN where the curve's own err, and a clone shares
    /// the curve.
    #[test]
    fn nurbs_failures_are_nan_and_clones_share() {
        let mut rng = Rng::new(28);
        let n = Arc::new(nurbs::<3>(&mut rng).swap_remove(3));
        let c = Curve::Nurbs(n.clone());
        for t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(c.point(t).to_array().iter().all(|x| x.is_nan()));
            let j = c.jet::<2>(t, Approach::Below);
            assert!(jbits(&j).iter().flatten().all(|&b| b == f64::NAN.to_bits()));
        }
        let j = c.jet::<32>(0.5, Approach::Above);
        assert!(j.d.iter().all(|v| v.to_array().iter().all(|x| x.is_nan())));
        let copy = c.clone();
        assert_eq!(Arc::strong_count(&n), 3);
        assert_eq!(copy, c);
    }
    /// A traced cubic pcurve of forty short spans (a circle's points, as a marcher leaves
    /// them): over a box across several knots, [`Curve2::enclose_derivs_over`] holds every
    /// sampled point and derivative, is never wider than `jet_over`'s at any order, is the
    /// same at each order whatever `K`, and is much narrower in the first derivative.
    #[test]
    fn a_traced_pcurve_box_jet_meets_the_hulls() {
        let spans = 40;
        let mut knots = vec![0.0; 4];
        knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
        knots.extend([1.0; 4]);
        let pts: Vec<[f64; 2]> = (0..spans + 3)
            .map(|i| {
                let a = 1.5 * f64::from(i) / f64::from(spans + 2);
                [2.0 * scx_num::fmath::cos(a), 2.0 * scx_num::fmath::sin(a)]
            })
            .collect();
        let kv = KnotVector::new(3, knots).unwrap();
        let c = Curve2::Nurbs(Arc::new(NurbsCurve::<2>::new(kv, pts, None).unwrap()));
        let width = |v: Ivl| v.hi - v.lo;
        for (a, b) in [(0.31, 0.52), (0.0, 0.2), (0.6, 0.61), (0.2, 0.9)] {
            let t = Ivl::new(a, b);
            let met = c.enclose_derivs_over::<3>(t);
            let low = c.enclose_derivs_over::<1>(t);
            let plain = c.jet_over::<Ivl, 3>(t, Approach::Above);
            assert_eq!(met.point, low.point);
            assert_eq!(met.d[0], low.d[0]);
            for k in 0..3 {
                for (m, p) in [(met.d[k].x, plain.d[k].x), (met.d[k].y, plain.d[k].y)] {
                    assert!(p.lo <= m.lo && m.hi <= p.hi, "order {} {m:?} {p:?}", k + 1);
                }
            }
            for i in 0..=64 {
                let at = a + (b - a) * f64::from(i) / 64.0;
                let j = c.jet_over::<f64, 3>(at, Approach::Above);
                let holds = |v: Ivl, x: f64| v.lo <= x && x <= v.hi;
                assert!(holds(met.point.x, j.point.x) && holds(met.point.y, j.point.y));
                for k in 0..2 {
                    assert!(holds(met.d[k].x, j.d[k].x) && holds(met.d[k].y, j.d[k].y));
                }
            }
            if b - a > 0.1 {
                assert!(width(met.d[0].x) * 2.0 < width(plain.d[0].x), "{a} {b}");
            }
        }
    }

    /// Row PF2661: a rational quadratic of many quarter-circle spans (a coil's seam, made of
    /// arcs): over a box inside one span [`Curve::enclose_jet2_hull_centred`] holds every
    /// sampled point and first and second derivative and its second derivative is several times
    /// narrower than `jet_over`'s (the hodograph box about the middle's value, not the
    /// interval quotient rule); over a box across knots it still holds every sample. A
    /// polynomial cubic's holds its samples too.
    #[test]
    fn a_many_span_arc_curve_box_jet_is_its_hulls_centred() {
        let spans = 40;
        let h = core::f64::consts::FRAC_PI_4;
        let at = |a: f64, r: f64| {
            [
                r * scx_num::fmath::cos(a),
                r * scx_num::fmath::sin(a),
                0.1 * a,
            ]
        };
        let mut pts = vec![at(0.0, 2.0)];
        let mut w = vec![1.0];
        let mut knots = vec![0.0; 3];
        for k in 0..spans {
            let a = 2.0 * h * f64::from(k);
            let mid = at(a + h, 2.0 * core::f64::consts::SQRT_2);
            pts.push([mid[0], mid[1], 0.1 * (a + h)]);
            pts.push(at(a + 2.0 * h, 2.0));
            w.extend([core::f64::consts::FRAC_1_SQRT_2, 1.0]);
            knots.extend([f64::from(k + 1); 2]);
        }
        knots.push(f64::from(spans));
        let kv = KnotVector::new(2, knots).unwrap();
        let rational = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, Some(w)).unwrap()));
        let mut cubic_knots = vec![0.0; 4];
        cubic_knots.extend((1..spans).map(f64::from));
        cubic_knots.extend([f64::from(spans); 4]);
        let cubic_pts: Vec<[f64; 3]> = (0..spans + 3)
            .map(|i| at(0.7 * f64::from(i), 3.0 + 0.01 * f64::from(i * i)))
            .collect();
        let cubic = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(3, cubic_knots).unwrap(), cubic_pts, None).unwrap(),
        ));
        let width = |v: Ivl| v.hi - v.lo;
        let holds = |v: Ivl, x: f64| v.lo <= x && x <= v.hi;
        for (c, is_rational) in [(&rational, true), (&cubic, false)] {
            for (a, b) in [
                (7.0, 7.25),
                (7.25, 7.5),
                (12.6, 12.7),
                (0.0, 0.25),
                (39.75, 40.0),
                (6.8, 7.3),
            ] {
                let t = Ivl::new(a, b);
                let got = c.enclose_jet2_hull_centred(t);
                for i in 0..=64 {
                    let s = a + (b - a) * f64::from(i) / 64.0;
                    let j = c.jet_over::<f64, 2>(s, Approach::Above);
                    let ok = |v: [Ivl; 3], x: [f64; 3]| (0..3).all(|k| holds(v[k], x[k]));
                    let p = |q: Point3<Ivl>| [q.x, q.y, q.z];
                    let f = |q: Point3<f64>| [q.x, q.y, q.z];
                    let v = |q: Vec3<Ivl>| [q.x, q.y, q.z];
                    let g = |q: Vec3<f64>| [q.x, q.y, q.z];
                    assert!(ok(p(got.point), f(j.point)), "point {a} {b} at {s}");
                    assert!(ok(v(got.d[0]), g(j.d[0])), "d1 {a} {b} at {s}");
                    assert!(ok(v(got.d[1]), g(j.d[1])), "d2 {a} {b} at {s}");
                }
                if is_rational && b - a <= 0.25 {
                    let plain = c.jet_over::<Ivl, 2>(t, Approach::Above);
                    let across = |q: Vec3<Ivl>| width(q.x) + width(q.y) + width(q.z);
                    let (m, q) = (across(got.d[1]), across(plain.d[1]));
                    assert!(m * 3.0 < q, "{a} {b}: {m} against {q}");
                }
            }
        }
    }

    /// A cubic stops at an end exactly where its end leg is zero and the next is not
    /// (row `PF3223`); never by a threshold, never inside its domain, never for a line.
    #[test]
    fn a_cubic_stops_where_its_end_handle_is_collapsed() {
        let cubic = |pts: Vec<[f64; 3]>| {
            let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
        };
        let (a, c, t) = ([0.0, 0.0, 0.0], [6.0, 0.0, 0.0], [10.0, 10.0, 0.0]);
        let end = cubic(vec![a, c, t, t]);
        assert!(end.stops_at(2.0) && !end.stops_at(0.0) && !end.stops_at(1.0));
        let start = cubic(vec![a, a, c, t]);
        assert!(start.stops_at(0.0) && !start.stops_at(2.0));
        let near = cubic(vec![a, c, [10.0, 10.0f64.next_up(), 0.0], t]);
        assert!(!near.stops_at(2.0));
        let cusp = cubic(vec![a, t, t, t]);
        assert!(!cusp.stops_at(2.0), "the next leg zero too");
    }
}
