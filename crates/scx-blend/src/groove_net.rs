// Written for solidcorex. Apache-2.0.
//! The ball rolling on a sphere and on a groove's kept rim (row `PF6362`, D98): the piece of
//! [`crate::groove_ring`]'s round over a flat face past which the wall has run out.
//!
//! **Geometry.** The rim there is the wall's torus cut by a flat face along the groove's axis,
//! at distance `d` from it. With `n` the face's outward normal, `a` the axis and `m = a x n`,
//! the rim's point at offset `t` along `m` is, from the tube circle's centre,
//! `q(t) = d n + t m + z(t) a`, `z^2 = minor^2 - (sqrt(d^2 + t^2) - major)^2`. The ball of
//! radius `r` touches the rim at `q` (its centre `C = q + r u`, `u` square to `q'`) and the
//! sphere (centre `s`, radius `R`) from outside, `|C - s| = R + r`: so
//! `u . (q - s) = (R^2 + 2 R r - |q - s|^2) / (2 r)`, and `u` is one of two directions in the
//! plane square to `q'`, the one between the wall's normal and the face's. Its foot on the
//! sphere is `F = s + (C - s) R / (R + r)`, and the section is the arc about `C` from `F` to
//! `q`. Nothing is solved: square roots only.
//!
//! **On a rounded rim** (row `PF6364`): the rim's own round, of radius `l` between the wall and
//! the flat face, is the envelope of a ball whose centre runs at `d - l` from the axis and
//! `minor + l` from the tube's circle: the rim of a wider groove on a nearer flat. The rolling
//! ball touches it where its centre is `r + l` from that curve, so the formulas are the same
//! with `q` on it, `C = q + (r + l) u` and the contact at `q + l u`; `l = 0` is the sharp rim.
//!
//! **Where the rim gives way** (row `PF6364`, both rounds in one blend): the ball of the rim's
//! round, radius `l` in the material, rolls on the junction's round where that has taken the
//! wall, a torus with its tube's circle at `(c0, c1)` in `(rho, height)` and radius `r`. Its
//! centre stays at `d - l` from the axis and is `l + r` from that circle, again the rim of a
//! groove: `C = (d - l) n + t m + z a`, `(z - c1)^2 = (l + r)^2 - (rho - c0)^2`. Its feet are
//! `C + l n` on the flat face and `C` moved `l` towards the circle on the torus ([`OnRing`]).
//!
//! **On a rim held as its curve** (row `PF6827`, [`OnCurve`]): where the outer face is not read as
//! a flat one (geometry promotion disabled, a face stored as a NURBS surface), the ball turns
//! about the rim edge's own stored curve `K`. The formulas are the first ones with `q = K(u)`
//! and `K'` the tangent: they ask for no surface but the sphere, and no side is read as a plane.
//! The ball lies between the wall's normal and the outer face's, the latter enclosed over the
//! face ([`Surface::normal_over`]).
//!
//! **Net.** `u` is `t`, `v` the arc's own rational quadratic from `F` (`v = 0`) to `q`
//! (`v = 1`). Along `u` each homogeneous control point `Q_j = (w_j P_j, w_j)` is its cubic
//! Hermite interpolant between the span ends, as [`scx_surface::blend`]'s nets are.
//!
//! **Certified.** The same formulas in interval series ([`Ser`]) enclose each `Q_j`'s fourth
//! Taylor coefficient over a span, so the interpolant's gap (`h^4 / 16 |q_4|`), the end data's
//! rounding, that the ball stays on its branch and between the two normals, and that the round
//! does not fold (the centre line's radius of curvature above `r`), hold at every `t`. A span
//! over the allowance, or with one of these undecided, is halved. Two spans share one section;
//! where the curve turned about bends or steps between them, the exact round has two, and the
//! later span's gap counts the way from its own ([`Span::follow`]): a bend the allowance does not
//! hold is refused.

use std::sync::Arc;

use scx_brep::FaceId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::series::{GnScalar, Ser, Trunc, VSer};
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::InsertError;
use crate::groove_rim::Groove;

mod post;
mod wall;
pub(crate) use post::Track;
pub(crate) use wall::{Contact, Wall};

/// The narrowest span, as a share of the run: past it the net is refused.
const NARROWEST: f64 = 1.0 / 4096.0;

/// A flat face along the groove's axis, cutting its wall.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Flat {
    /// The distance from the axis of the curve the ball turns about, above 0: the rim's (the
    /// face's own), or its round's centre line's, nearer by `lead`.
    pub(crate) off: f64,
    /// The radius of the rim's round, 0 for a sharp rim.
    pub(crate) lead: f64,
    /// The flat face itself, and its wall's tube: the radius of its circle and its own.
    pub(crate) face: FaceId,
    pub(crate) wall: [f64; 2],
    /// Its outward unit normal, square to the axis.
    pub(crate) out: Vec3,
    /// The axis crossed with `out`: offsets along it grow with the azimuth.
    pub(crate) along: Vec3,
}

impl Flat {
    /// The offset either way at which a ball whose contact on the wall is on the circle of
    /// radius `rho` about the axis reaches the rim or its round; `None` where it does not. The
    /// contact is there on the wall's normal through the curve turned about, `lead` past the
    /// wall: that point is `rho + (rho - major) lead / minor` from the axis.
    ///
    /// 0 where the two contacts meet in one point: the wall between them, in the flat face's
    /// middle, is at most `one` wide, within which two points are one. A strip rolled there
    /// would be no wider.
    pub(crate) fn reach(&self, rho: f64, one: f64) -> Option<f64> {
        let [major, minor] = self.wall;
        let past = rho + (rho - major) * (self.lead / minor);
        let own = major + (self.off - major) * (minor / (minor + self.lead));
        let height = |rho: f64| (minor * minor - (rho - major) * (rho - major)).sqrt();
        if fmath::hypot(rho - own, height(rho) - height(own)) <= one {
            return Some(0.0);
        }
        let s = (past - self.off) * (past + self.off);
        (s > 0.0).then(|| s.sqrt())
    }

    /// [`Self::reach`] where the contact crosses the rim: not where it only meets it.
    pub(crate) fn crosses(&self, rho: f64, one: f64) -> Option<f64> {
        self.reach(rho, one).filter(|s| *s > 0.0)
    }

    /// The offset of the curve's point in the half plane through the axis and `p`, `p` taken
    /// from the axis: a contact on the wall and the ball's centre there share it.
    pub(crate) fn offset(&self, p: Vec3) -> f64 {
        p.dot(self.along) * (self.off / p.dot(self.out))
    }
}

/// The rolling ball's formulas on one flat's rim.
#[derive(Clone, Copy, Debug)]
pub(crate) struct OnRim {
    flat: Flat,
    axis: Vec3,
    major: f64,
    minor: f64,
    /// The sphere's centre along the axis from the tube circle's, and its radius.
    sphere: (f64, f64),
    r: f64,
    /// The rim's side of the tube circle along the axis, and the ball's branch: 1 or -1.
    up: f64,
    branch: f64,
}

/// One station: the section's homogeneous control points, the ball's centre and direction and
/// the rim's tangent, as series in the offset.
pub(crate) struct Station<T: GnScalar> {
    points: [VSer<T>; 3],
    weight: Ser<T>,
    centre: VSer<T>,
    to_ball: VSer<T>,
    tangent: VSer<T>,
}

/// The net over a run.
#[derive(Clone, Debug)]
pub(crate) struct RimNet {
    pub(crate) surface: Arc<NurbsSurface<3>>,
    /// Its side `v = 0`, on the sphere, or on the junction's round.
    pub(crate) rail: Arc<NurbsCurve<3>>,
    /// Its side `v = 1`, on the rim or its round, or on the flat face.
    pub(crate) crest: Arc<NurbsCurve<3>>,
    /// Its sections at the run's two ends, from its rail (0) to its crest (1).
    pub(crate) ends: [Arc<NurbsCurve<3>>; 2],
    /// How far a point of it is at most from the exact round's of the same parameters.
    pub(crate) gap: f64,
    /// The most the rim runs along itself per unit offset.
    pub(crate) speed: f64,
}

/// The coefficients of a span's four homogeneous control points along `u`, of each section
/// point.
type Bezier = [[[f64; 4]; 4]; 3];

pub(crate) struct Span {
    a: f64,
    b: f64,
    rows: Bezier,
    /// How far the homogeneous points stand off the exact round's: their vectors and weights.
    far: f64,
    off: f64,
    /// The least weight, and the farthest point of either from the tube circle's centre.
    least: f64,
    reach: f64,
    speed: f64,
}

impl Span {
    /// How far a point of the span is at most from the exact round's of the same parameters.
    fn gap(&self) -> f64 {
        (self.far + self.reach * self.off) / self.least * (1.0 + 16.0 * f64::EPSILON)
    }

    /// Starts the span on the section `last` ends in, which the net has once for both. What that
    /// moves the span's own first section by is added to its gap (a Bezier row moves no point by
    /// more than it moves itself): nothing within one piece of the curve turned about; where two
    /// pieces meet in different tangents, or a hair apart, the two sections of the ball there.
    fn follow(&mut self, last: &Self) {
        let (mut far, mut off) = (0.0_f64, 0.0_f64);
        for ([own, ..], [.., shared]) in self.rows.iter_mut().zip(&last.rows) {
            let [x, y, z, w] = *shared;
            let [dx, dy, dz, dw] = {
                let [p, q, r, v] = *own;
                [(p, x), (q, y), (r, z), (v, w)].map(|(a, b)| (Ivl::from(a) - Ivl::from(b)).mag())
            };
            far = far.max(scx_num::interval::norm3_upper([dx, dy, dz]));
            off = off.max(dw);
            self.least = self.least.min(w);
            self.reach = self.reach.max((x * x + y * y + z * z).sqrt() / w);
            *own = *shared;
        }
        if far > 0.0 || off > 0.0 {
            self.far = (self.far + far).next_up();
            self.off = (self.off + off).next_up();
        }
    }
}

fn scalar<T: GnScalar>(x: f64) -> Ser<T> {
    Ser::constant(T::of(x))
}

/// `x` in the scalar's own arithmetic: products and quotients of the inputs are formed there,
/// so an enclosure holds their exact values and not their rounded ones.
fn exact<T: GnScalar>(x: T) -> Ser<T> {
    Ser::constant(x)
}

fn vector<T: GnScalar>(v: Vec3) -> VSer<T> {
    VSer::constant(v.map(T::of))
}

/// `x` to the one half, and its inverse; `None` where `x` is not proved positive.
fn root<T: GnScalar>(x: &Ser<T>, tr: Trunc) -> Option<(Ser<T>, Ser<T>)> {
    let i = x.inv_sqrt(tr).ok()?;
    Some((x.mul(&i, tr), i))
}

/// The derivative's series, one order shorter.
fn rate<T: GnScalar>(x: &Ser<T>, tr: Trunc) -> Ser<T> {
    let mut d = Ser::constant(T::of(0.0));
    let mut k = 1.0;
    for i in 0..=tr.s() {
        d.set(i, 0, x.at(i + 1, 0) * T::of(k));
        k += 1.0;
    }
    d
}

impl OnRim {
    /// The formulas for the ball of radius `r` on `g`'s rim over `flat`, on the side of the
    /// tube circle `up` along the axis, over offsets `run`; `None` where not exactly one of the
    /// two balls lies between the wall's normal and the face's at the run's middle.
    pub(crate) fn new(g: &Groove, flat: Flat, r: f64, up: f64, run: Extent1d) -> Option<Self> {
        let mut out = None;
        for branch in [1.0, -1.0] {
            let c = Self {
                flat,
                axis: g.axis,
                major: g.major,
                minor: g.minor,
                sphere: ((g.ball.0 - g.centre).dot(g.axis), g.ball.1),
                r,
                up,
                branch,
            };
            let t = run.mid();
            let s = c.station::<f64>(t)?;
            let at = |v: &VSer<f64>| value(v, 0);
            let u = at(&s.to_ball);
            let q = at(&s.points[2]) - u * flat.lead;
            let radial = q - g.axis * q.dot(g.axis);
            let wall = crate::crease::unit(crate::crease::unit(radial)? * g.major - q)?;
            if crate::on_edge::in_fan(u, wall, flat.out, BETWEEN) && out.replace(c).is_some() {
                return None;
            }
        }
        out
    }
}

impl Rolling for OnRim {
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>> {
        let (long, tr) = (Trunc::new(5, 0).ok()?, Trunc::new(4, 0).ok()?);
        let (r, off, lead) = (T::of(self.r), T::of(self.flat.off), T::of(self.flat.lead));
        let (sh, big) = (T::of(self.sphere.0), T::of(self.sphere.1));
        // the wall's radius at the curve the ball turns about
        let minor = T::of(self.minor) + lead;
        let mut x = Ser::constant(t);
        x.set(1, 0, T::of(1.0));
        // the point of the rim, or of its round's centre line
        let rho2 = x.mul(&x, long).add(&exact(off * off), long);
        let (rho, _) = root(&rho2, long)?;
        let h = rho.sub(&scalar(self.major), long);
        let z2 = exact(minor * minor).sub(&h.mul(&h, long), long);
        let (z, _) = root(&z2, long)?;
        let q = vector(self.flat.out)
            .times(&exact(off), long)
            .add(&vector(self.flat.along).times(&x, long), long)
            .add(
                &vector(self.axis).times(&z.scale(T::of(self.up), long), long),
                long,
            );
        let s = vector(self.axis).times(&exact(sh), tr);
        turning(&q, (&s, big), (r, lead), self.branch, tr)
    }

    fn piece(&self, _: f64) -> Self {
        *self
    }

    /// Between the two normals: the ball never turns past the face's.
    fn clear(&self, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool {
        short_of(self.flat.out.map(Ivl::from), over, middle)
    }

    fn radius(&self) -> f64 {
        self.r
    }
}

/// Whether the ball's direction stays on one side of `n`, the outer face's normals or a positive
/// multiple of each: over a span and at its middle.
fn short_of(n: Vec3<Ivl>, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool {
    let turned = |s: &Station<Ivl>| {
        coefficient(&s.to_ball, 0)
            .cross(n)
            .dot(coefficient(&s.tangent, 0))
    };
    let (now, at_middle) = (turned(over), turned(middle));
    (now.is_positive() && at_middle.is_positive())
        || ((Ivl::from(0.0) - now).is_positive() && (Ivl::from(0.0) - at_middle).is_positive())
}

/// The station of the ball of radius `r` whose centre lies `r + lead` from `q`, a point of the
/// curve it turns about as a series one order past `tr`, square to the curve, and which touches
/// the sphere of centre `s` and radius `big` (module docs).
fn turning<T: GnScalar>(
    q: &VSer<T>,
    (s, big): (&VSer<T>, T),
    (r, lead): (T, T),
    branch: f64,
    tr: Trunc,
) -> Option<Station<T>> {
    let (one, half) = (T::of(1.0), T::of(0.5));
    // from the ball's centre to the curve it turns about
    let arm = r + lead;
    let [qx, qy, qz] = &q.a;
    let dq = VSer {
        a: [rate(qx, tr), rate(qy, tr), rate(qz, tr)],
    };
    // the ball's direction from it, square to the rim
    let along = dq.times(&dq.dot(&dq, tr).inv_sqrt(tr).ok()?, tr);
    let w = q.sub(s, tr);
    let k = exact((big + r) * (big + r) - arm * arm)
        .sub(&w.dot(&w, tr), tr)
        .scale(half / arm, tr);
    let across = w.sub(&along.times(&w.dot(&along, tr), tr), tr);
    let il = across.dot(&across, tr).inv_sqrt(tr).ok()?;
    let e1 = across.times(&il, tr);
    let e2 = along.cross(&e1, tr);
    let cos = k.mul(&il, tr);
    let (sin, _) = root(&exact(one).sub(&cos.mul(&cos, tr), tr), tr)?;
    let u = e1
        .times(&cos, tr)
        .add(&e2.times(&sin.scale(T::of(branch), tr), tr), tr);
    let c = q.add(&u.times(&exact(arm), tr), tr);
    let touch = q.add(&u.times(&exact(lead), tr), tr);
    // its foot on the sphere, and the arc between
    let from = c.sub(s, tr);
    let foot = s.add(&from.times(&exact(big / (big + r)), tr), tr);
    let to_foot = from.times(&exact(T::of(-1.0) / (big + r)), tr);
    let to_rim = u.times(&scalar(-1.0), tr);
    let (mid, weight) = arc_middle(&c, [&to_foot, &to_rim], r, tr)?;
    Some(Station {
        points: [foot, mid, touch],
        weight,
        centre: c,
        to_ball: u,
        tangent: along,
    })
}

/// The Taylor series to order 5 of `curve`, one Bezier piece, about `t`.
///
/// A polynomial piece of degree at most 5 is the series about the middle of `t`, moved: exact,
/// and over a range far narrower than the derivatives' own enclosure there, which the net would
/// halve its spans for.
fn taylor<T: GnScalar + Trig>(curve: &Curve, t: T) -> VSer<T> {
    const ORDER: usize = 5;
    let (lo, hi) = t.ends();
    let moved =
        lo < hi && matches!(curve, Curve::Nurbs(n) if n.weights().is_none() && n.degree() <= ORDER);
    let at = if moved { T::of(0.5 * (lo + hi)) } else { t };
    let jet = curve.jet_over::<T, ORDER>(at, scx_nurbs::Approach::Above);
    let p = jet.point;
    let mut c = [Vec3::new(p.x, p.y, p.z); ORDER + 1];
    let mut share = 1.0;
    for ((out, d), k) in c.iter_mut().skip(1).zip(&jet.d).zip(1_u32..) {
        share *= f64::from(k);
        *out = d.map(|x| x / T::of(share));
    }
    if moved {
        // Horner's rule repeated: each pass leaves one coefficient of the series about `t`
        let by = t - at;
        for first in 0..ORDER {
            for k in (first..ORDER).rev() {
                if let Some([low, high]) = c
                    .get_mut(k..k + 2)
                    .and_then(|x| <&mut [_; 2]>::try_from(x).ok())
                {
                    *low = Vec3::new(
                        low.x + high.x * by,
                        low.y + high.y * by,
                        low.z + high.z * by,
                    );
                }
            }
        }
    }
    let [first, rest @ ..] = c;
    let mut q = VSer::constant(first);
    for (k, v) in rest.into_iter().enumerate() {
        let [x, y, z] = &mut q.a;
        x.set(k + 1, 0, v.x);
        y.set(k + 1, 0, v.y);
        z.set(k + 1, 0, v.z);
    }
    q
}

/// One Bezier piece of the rim's stored curves, over its own span of the run.
#[derive(Clone, Debug)]
pub(crate) struct RimSpan {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    /// The outer face's normals, or a positive multiple of each, out of the material.
    pub(crate) out: Vec3<Ivl>,
}

/// The rolling ball on the rim's own stored curve (module docs).
#[derive(Clone, Debug)]
pub(crate) struct OnCurve {
    /// Ascending, each from where the last ends.
    spans: Arc<[RimSpan]>,
    /// The span the formulas are read on.
    now: usize,
    /// The tube circle's centre, about which the net's points are held.
    centre: Point3,
    axis: Vec3,
    /// The sphere's centre along the axis from it, and its radius.
    sphere: (f64, f64),
    r: f64,
    branch: f64,
}

impl OnCurve {
    /// The formulas for the ball of radius `r` on the rim `spans` of `g`; `None` where not
    /// exactly one of the two balls lies between the wall's normal and the outer face's at the
    /// run's middle.
    pub(crate) fn new(g: &Groove, spans: Vec<RimSpan>, r: f64) -> Option<Self> {
        let t = 0.5 * (spans.first()?.over.min() + spans.last()?.over.max());
        let mut out = None;
        let spans: Arc<[RimSpan]> = spans.into();
        for branch in [1.0, -1.0] {
            let c = Self {
                spans: Arc::clone(&spans),
                now: 0,
                centre: g.centre,
                axis: g.axis,
                sphere: ((g.ball.0 - g.centre).dot(g.axis), g.ball.1),
                r,
                branch,
            }
            .piece(t);
            let s = c.station::<f64>(t)?;
            let (u, q) = (value(&s.to_ball, 0), value(s.points.last()?, 0));
            let radial = crate::crease::unit(q - g.axis * q.dot(g.axis))?;
            let wall = crate::crease::unit(radial * g.major - q)?;
            let n = crate::crease::unit(c.spans.get(c.now)?.out.map(Ivl::mid))?;
            if crate::on_edge::in_fan(u, wall, n, BETWEEN) && out.replace(c).is_some() {
                return None;
            }
        }
        out
    }

    /// The ball's foot on the sphere at offset `t`, from the tube circle's centre.
    #[cfg(test)]
    pub(crate) fn foot(&self, t: f64) -> Option<Point3> {
        let s = self.piece(t).station::<f64>(t)?;
        Some(self.centre + value(s.points.first()?, 0))
    }

    /// The run the spans take.
    pub(crate) fn run(&self) -> Option<Extent1d> {
        Extent1d::new(
            self.spans.first()?.over.min(),
            self.spans.last()?.over.max(),
        )
    }
}

impl Rolling for OnCurve {
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>> {
        let (long, tr) = (Trunc::new(5, 0).ok()?, Trunc::new(4, 0).ok()?);
        let q = taylor(&self.spans.get(self.now)?.curve, t);
        let c = self.centre;
        let q = q.sub(&vector(Vec3::new(c.x, c.y, c.z)), long);
        let (sh, big) = self.sphere;
        let s = vector(self.axis).times(&exact(T::of(sh)), tr);
        let sizes = (T::of(self.r), T::of(0.0));
        turning(&q, (&s, T::of(big)), sizes, self.branch, tr)
    }

    fn clear(&self, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool {
        self.spans
            .get(self.now)
            .is_some_and(|s| short_of(s.out, over, middle))
    }

    fn radius(&self) -> f64 {
        self.r
    }

    fn piece(&self, t: f64) -> Self {
        let last = self.spans.len().saturating_sub(1);
        let now = self.spans.iter().position(|s| t < s.over.max());
        Self {
            now: now.unwrap_or(last),
            ..self.clone()
        }
    }

    fn breaks(&self) -> Vec<f64> {
        self.spans.iter().skip(1).map(|s| s.over.min()).collect()
    }
}

/// The homogeneous middle control point of the arc of radius `r` about `c` between the unit
/// directions `ends` from it, and its weight; `None` where they are not proved off opposite.
fn arc_middle<T: GnScalar>(
    c: &VSer<T>,
    [a, b]: [&VSer<T>; 2],
    r: T,
    tr: Trunc,
) -> Option<(VSer<T>, Ser<T>)> {
    let sum = a.add(b, tr);
    // |a + b|^2 = 2 (1 + a.b) = 4 w^2
    let (twice, inverse) = root(&sum.dot(&sum, tr), tr)?;
    let weight = twice.scale(T::of(0.5), tr);
    let mid = c
        .times(&weight, tr)
        .add(&sum.times(&inverse.scale(r, tr), tr), tr);
    Some((mid, weight))
}

fn coefficient(v: &VSer<Ivl>, k: usize) -> Vec3<Ivl> {
    let [x, y, z] = &v.a;
    Vec3::new(x.at(k, 0), y.at(k, 0), z.at(k, 0))
}

/// The ball of a rim's round rolling on its flat face and on the junction's round, a torus
/// about the groove's axis (module docs).
#[derive(Clone, Copy, Debug)]
pub(crate) struct OnRing {
    pub(crate) flat: Flat,
    pub(crate) axis: Vec3,
    /// The torus's tube circle, `(rho, height)` from the groove's centre, and its radius.
    pub(crate) circle: [f64; 2],
    pub(crate) r: f64,
    /// The rim's side of the groove along the axis: 1 or -1.
    pub(crate) up: f64,
}

impl Rolling for OnRing {
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>> {
        let (long, tr) = (Trunc::new(5, 0).ok()?, Trunc::new(4, 0).ok()?);
        let (l, off) = (T::of(self.flat.lead), T::of(self.flat.off));
        let reach = l + T::of(self.r);
        let [c0, c1] = self.circle.map(T::of);
        let mut x = Ser::constant(t);
        x.set(1, 0, T::of(1.0));
        let rho2 = x.mul(&x, long).add(&exact(off * off), long);
        let (rho, inverse) = root(&rho2, long)?;
        let h = rho.sub(&exact(c0), long);
        let z2 = exact(reach * reach).sub(&h.mul(&h, long), long);
        let (z, _) = root(&z2, long)?;
        let z = z.scale(T::of(self.up), long);
        let flat = vector(self.flat.out)
            .times(&exact(off), long)
            .add(&vector(self.flat.along).times(&x, long), long);
        let up = vector(self.axis);
        let c = flat.add(&up.times(&z.add(&exact(c1), long), long), long);
        let [cx, cy, cz] = &c.a;
        let tangent = VSer {
            a: [rate(cx, tr), rate(cy, tr), rate(cz, tr)],
        };
        // from the tube's circle to the centre, in the half plane through the axis
        let from = flat
            .times(&inverse.mul(&h, long), long)
            .add(&up.times(&z, long), long);
        let to_ring = from.times(&exact(T::of(-1.0) / reach), tr);
        let to_flat = vector(self.flat.out);
        let (mid, weight) = arc_middle(&c, [&to_ring, &to_flat], l, tr)?;
        Some(Station {
            points: [
                c.add(&to_ring.times(&exact(l), tr), tr),
                mid,
                c.add(&to_flat.times(&exact(l), tr), tr),
            ],
            weight,
            centre: c,
            to_ball: to_ring,
            tangent,
        })
    }

    /// Its feet are where its centre's offsets from the two surfaces are, on every branch.
    fn clear(&self, _: &Station<Ivl>, _: &Station<Ivl>) -> bool {
        true
    }

    fn radius(&self) -> f64 {
        self.flat.lead
    }

    fn piece(&self, _: f64) -> Self {
        *self
    }
}

/// A ball rolling over offsets along a flat face, and the net its arcs sweep.
pub(crate) trait Rolling: Sized {
    /// The station at offset `t`: exact to rounding in `f64`, an enclosure over `t` in [`Ivl`].
    fn station<T: GnScalar + Trig>(&self, t: T) -> Option<Station<T>>;

    /// Whether the ball touches where it is meant to all over a span, by the station over it
    /// and the one at its middle.
    fn clear(&self, over: &Station<Ivl>, middle: &Station<Ivl>) -> bool;

    /// The ball's radius.
    fn radius(&self) -> f64;

    /// The formulas over the span about `t`, where the curve turned about is held in pieces.
    fn piece(&self, t: f64) -> Self;

    /// The offsets within the run at which one of those pieces ends and the next begins: no span
    /// of the net holds one.
    fn breaks(&self) -> Vec<f64> {
        Vec::new()
    }

    /// The span `[a, b]`; `None` where a condition is not proved over it.
    fn span(&self, a: f64, b: f64) -> Option<Span> {
        let this = self.piece(0.5 * (a + b));
        let over = this.station::<Ivl>(Ivl::checked(a, b))?;
        let middle = this.station::<Ivl>(Ivl::from(0.5 * (a + b)))?;
        // no fold: |C''| r < |C'|^2
        let (c1, c2) = (coefficient(&over.centre, 1), coefficient(&over.centre, 2));
        let r = Ivl::from(this.radius());
        let bend = c2.dot(c2) * Ivl::from(4.0) * r * r;
        let run = c1.dot(c1);
        if !this.clear(&over, &middle) || !(run * run - bend).is_positive() {
            return None;
        }
        let h = Ivl::from(b) - Ivl::from(a);
        let h4 = (h * h * h * h * Ivl::from(1.0 / 16.0)).mag();
        let third = h / Ivl::from(3.0);
        let ends = [
            this.station::<Ivl>(Ivl::from(a))?,
            this.station::<Ivl>(Ivl::from(b))?,
        ];
        let one = Ser::constant(Ivl::from(1.0));
        let pick = |s: &Station<Ivl>, j: usize, k: usize| -> Option<[Ivl; 4]> {
            let v = coefficient(s.points.get(j)?, k);
            let w = if j == 1 { &s.weight } else { &one };
            Some([v.x, v.y, v.z, w.at(k, 0)])
        };
        let mut rows: Bezier = [[[0.0; 4]; 4]; 3];
        let (mut far, mut off, mut least, mut reach) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
        for (j, row) in rows.iter_mut().enumerate() {
            let [lo, hi] = &ends;
            let (q0, d0) = (pick(lo, j, 0)?, pick(lo, j, 1)?);
            let (q1, d1) = (pick(hi, j, 0)?, pick(hi, j, 1)?);
            let q4 = pick(&over, j, 4)?;
            // the Hermite data's own error: each stored value against its enclosure
            let mut error = [0.0_f64; 4];
            let [p0, p1, p2, p3] = row;
            for (i, e) in error.iter_mut().enumerate() {
                let (&x0, &v0, &x1, &v1) = (q0.get(i)?, d0.get(i)?, q1.get(i)?, d1.get(i)?);
                for (p, exact) in [
                    (&mut *p0, x0),
                    (&mut *p1, x0 + third * v0),
                    (&mut *p2, x1 - third * v1),
                    (&mut *p3, x1),
                ] {
                    let m = exact.mid();
                    *p.get_mut(i)? = m;
                    // and the rounding of its division by the weight and back
                    let kept = (exact - Ivl::from(m)).mag() + 8.0 * f64::EPSILON * m.abs();
                    *e = e.max(kept);
                }
                *e += h4 * q4.get(i)?.mag();
            }
            let [ex, ey, ez, ew] = error;
            far = far.max(scx_num::interval::norm3_upper([ex, ey, ez]));
            off = off.max(ew);
            for p in row.iter() {
                let [x, y, z, w] = *p;
                least = least.min(w);
                reach = reach.max((x * x + y * y + z * z).sqrt() / w);
            }
        }
        // the exact round's points lie within the ball's reach of its centre
        let c = coefficient(&over.centre, 0);
        let reach = reach
            .max(scx_num::interval::norm3_upper([c.x.mag(), c.y.mag(), c.z.mag()]) + this.radius());
        let q1 = coefficient(over.points.last()?, 1);
        let speed = scx_num::interval::norm3_upper([q1.x.mag(), q1.y.mag(), q1.z.mag()]);
        let span = Span {
            a,
            b,
            rows,
            far,
            off,
            least,
            reach,
            speed,
        };
        (least > 0.0 && span.gap().is_finite() && speed.is_finite()).then_some(span)
    }

    /// The net over offsets `run` about `origin` (the tube circle's centre), within `within` of
    /// the exact round, the rounding of its points moved to `origin` counted; `None` where a
    /// span's conditions are not proved down to the narrowest, or that rounding alone is more.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`], [`InsertError::Stopped`].
    fn net(
        &self,
        origin: Point3,
        run: Extent1d,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<RimNet>, InsertError> {
        // each span is held to what the move leaves of the promise
        let share = (within - moved(origin)).next_down();
        if share.is_nan() || share <= 0.0 {
            return Ok(None);
        }
        let narrowest = (run.max() - run.min()) * NARROWEST;
        let mut spans: Vec<Span> = Vec::new();
        let mut knots = vec![run.min()];
        knots.extend(self.breaks());
        knots.push(run.max());
        let mut left: Vec<[f64; 2]> = knots
            .windows(2)
            .filter_map(|k| <[f64; 2]>::try_from(k).ok())
            .collect();
        left.reverse();
        while let Some([a, b]) = left.pop() {
            if stop.is_set() {
                return Err(InsertError::Stopped);
            }
            budget.charge(1)?;
            let span = self.span(a, b).map(|mut s| {
                if let Some(last) = spans.last() {
                    s.follow(last);
                }
                s
            });
            if let Some(s) = span.filter(|s| s.gap() <= share) {
                spans.push(s);
            } else {
                // a very short run far from 0 is halved down to adjacent numbers first
                let m = 0.5 * (a + b);
                if b - a <= narrowest || !(a < m && m < b) {
                    return Ok(None);
                }
                left.push([m, b]);
                left.push([a, m]);
            }
        }
        Ok(assembled(&spans, origin).filter(|n| n.gap <= within))
    }
}

/// The angle the ball's direction must keep from each normal at a run's middle, where the
/// branch is chosen.
const BETWEEN: f64 = 1e-9;

fn value(v: &VSer<f64>, k: usize) -> Vec3 {
    let [x, y, z] = &v.a;
    Vec3::new(x.at(k, 0), y.at(k, 0), z.at(k, 0))
}

/// How far a net's points may stand off for being moved to `origin`: one rounding of a sum in
/// each coordinate, the point's own size held in its span's gap.
fn moved(origin: Point3) -> f64 {
    let size = [origin.x, origin.y, origin.z]
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    4.0 * f64::EPSILON * size
}

/// The spans' net, about `origin`: each span's first section is the last one's end
/// ([`Span::follow`]).
fn assembled(spans: &[Span], origin: Point3) -> Option<RimNet> {
    let (first, last) = (spans.first()?, spans.last()?);
    let mut knots = vec![first.a; 4];
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    let mut push = |s: &Span, i: usize| -> Option<()> {
        for row in &s.rows {
            let [x, y, z, w] = *row.get(i)?;
            let p = origin + Vec3::new(x / w, y / w, z / w);
            points.push([p.x, p.y, p.z]);
            weights.push(w);
        }
        Some(())
    };
    push(first, 0)?;
    for s in spans {
        for i in 1..4 {
            push(s, i)?;
        }
        let times = if s.b < last.b { 3 } else { 4 };
        knots.extend(std::iter::repeat_n(s.b, times));
    }
    let rows = points.len() / 3;
    let arc = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    let along = KnotVector::new(3, knots).ok()?;
    let column =
        |j: usize| -> Vec<[f64; 3]> { points.iter().skip(j).step_by(3).copied().collect() };
    let rail = NurbsCurve::new(along.clone(), column(0), None).ok()?;
    let crest = NurbsCurve::new(along.clone(), column(2), None).ok()?;
    let end = |row: usize| -> Option<Arc<NurbsCurve<3>>> {
        let p = points.get(3 * row..3 * row + 3)?.to_vec();
        let w = weights.get(3 * row..3 * row + 3)?.to_vec();
        NurbsCurve::new(arc.clone(), p, Some(w)).ok().map(Arc::new)
    };
    let ends = [end(0)?, end(rows - 1)?];
    let surface = NurbsSurface::new(
        along,
        arc.clone(),
        Net::new(rows, 3, points.clone()).ok()?,
        Some(Net::new(rows, 3, weights.clone()).ok()?),
    )
    .ok()?;
    Some(RimNet {
        surface: Arc::new(surface),
        rail: Arc::new(rail),
        crest: Arc::new(crest),
        ends,
        gap: spans.iter().fold(0.0_f64, |m, s| m.max(s.gap())) + moved(origin),
        speed: spans.iter().fold(0.0_f64, |m, s| m.max(s.speed)),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::FaceId;

    use super::*;

    /// Brett's groove (tube circle 12, tube 5, ball 10 at the centre) on the cube's face at 10.
    fn rolled(r: f64, run: Extent1d) -> OnRim {
        let g = Groove {
            face: FaceId::from_raw(0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            major: 12.0,
            minor: 5.0,
            ball: (Point3::ORIGIN, 10.0),
            up: 1.0,
        };
        let flat = Flat {
            off: 10.0,
            out: Vec3::X,
            along: Vec3::Y,
            lead: 0.0,
            face: g.face,
            wall: [g.major, g.minor],
        };
        OnRim::new(&g, flat, r, 1.0, run).unwrap()
    }

    fn net(on: &OnRim, origin: Point3, run: Extent1d, within: f64) -> Option<RimNet> {
        on.net(origin, run, within, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// The farthest the net's ball centre distances are off the ball's radius over the run: each
    /// net point against the section circle about the centre at the same offset.
    fn off_the_ball(on: &OnRim, n: &RimNet, origin: Point3, run: Extent1d) -> f64 {
        let mut worst = 0.0_f64;
        for i in 0..=200 {
            let t = run.min() + (run.max() - run.min()) * f64::from(i) / 200.0;
            let c = value(&on.station::<f64>(t).unwrap().centre, 0);
            for j in 0..=8 {
                let uv = [t, f64::from(j) / 8.0];
                let p = n
                    .surface
                    .point(uv, [scx_nurbs::Approach::Above; 2])
                    .unwrap();
                let p = Point3::new(p[0], p[1], p[2]);
                worst = worst.max((((p - origin) - c).length() - on.r).abs());
            }
        }
        worst
    }

    /// The run nearly to the rim's corner (`sqrt 21` along the face, the round's limit 25/14),
    /// at the origin and moved far off it: the stated gap keeps the promise and holds the net.
    #[test]
    fn a_net_near_the_limit_and_moved_keeps_its_promise() {
        let y = 21.0_f64.sqrt() - 1e-3;
        let run = Extent1d::new(-y, y).unwrap();
        let on = rolled(1.785, run);
        for origin in [
            Point3::ORIGIN,
            Point3::new(1_000.0, -20_000.0, 300.0),
            Point3::new(-1.0e6, 3.0e5, 7.0),
        ] {
            for within in [2.5e-6, 1e-8] {
                let n = net(&on, origin, run, within).unwrap();
                assert!(n.gap <= within, "{origin:?}: {} past {within}", n.gap);
                assert!(n.gap > moved(origin), "{origin:?}: the move is counted");
                let off = off_the_ball(&on, &n, origin, run);
                // the comparison's own rounding beside the move's
                assert!(
                    off <= n.gap + moved(origin),
                    "{origin:?}: {off} past {}",
                    n.gap
                );
            }
        }
    }

    /// So far off that moving the points alone costs more than is promised: no net, where the
    /// spans by themselves would have passed.
    #[test]
    fn a_move_past_the_promise_makes_no_net() {
        let run = Extent1d::new(-1.0, 1.0).unwrap();
        let on = rolled(1.1, run);
        let within = 1e-9;
        assert!(net(&on, Point3::ORIGIN, run, within).is_some());
        let far = Point3::new(1.2e6, 0.0, 0.0);
        assert!(moved(far) > within);
        assert!(net(&on, far, run, within).is_none());
    }

    /// A run a few numbers wide, far from 0, whose spans cannot keep the promise: refused where
    /// a half would be the span itself, not halved on until the budget is spent.
    #[test]
    fn a_run_a_few_numbers_wide_is_refused_not_halved_for_ever() {
        let a = 4.5_f64;
        let run = Extent1d::new(a, a + 3.0 * f64::EPSILON * 4.0).unwrap();
        let on = rolled(1.785, Extent1d::new(-a, a).unwrap());
        // under any gap: the stored points' own rounding is more
        let within = 1e-300;
        let made = on.net(
            Point3::ORIGIN,
            run,
            within,
            &mut Budget::new(1_000),
            &Stop::new(),
        );
        assert!(matches!(made, Ok(None)), "{made:?}");
    }

    /// The rim's ball, 1, on the junction's round 1 (its circle at `(10.375, sqrt(121 -
    /// 10.375^2))`): both feet at the ball's radius from its centre, one on the flat face, the
    /// other on the torus, and the net on the ball between.
    #[test]
    fn a_rims_ball_on_a_ring_touches_the_ring_and_the_flat() {
        let c0 = 10.375_f64;
        let c1 = (121.0 - c0 * c0).sqrt();
        let on = OnRing {
            flat: Flat {
                off: 9.0,
                lead: 1.0,
                face: FaceId::from_raw(0),
                wall: [12.0, 5.0],
                out: Vec3::X,
                along: Vec3::Y,
            },
            axis: Vec3::Z,
            circle: [c0, c1],
            r: 1.0,
            up: 1.0,
        };
        let run = Extent1d::new(-3.2, 3.2).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let n = on
            .net(Point3::ORIGIN, run, 2.5e-6, &mut budget, &stop)
            .unwrap()
            .unwrap();
        for i in 0..=100 {
            let t = -3.2 + 6.4 * f64::from(i) / 100.0;
            let c = value(&on.station::<f64>(t).unwrap().centre, 0);
            let at = |v: f64| {
                let p = n.surface.point([t, v], [scx_nurbs::Approach::Above; 2]);
                let p = p.unwrap();
                Vec3::new(p[0], p[1], p[2])
            };
            for j in 0..=8 {
                let off = (at(f64::from(j) / 8.0) - c).length() - 1.0;
                assert!(off.abs() <= n.gap, "{t} {j}: {off} past {}", n.gap);
            }
            let (ring, flat) = (at(0.0), at(1.0));
            let tube = (ring.x * ring.x + ring.y * ring.y).sqrt() - c0;
            let tube = (tube * tube + (ring.z - c1) * (ring.z - c1)).sqrt();
            assert!((tube - 1.0).abs() <= n.gap, "{t}: {tube}");
            assert!((flat.x - 10.0).abs() <= n.gap && (flat.y - t).abs() <= n.gap);
        }
    }

    /// The enclosure holds the exact square of a distance one bit off a round number, whose
    /// last bits a rounded square drops: `|q|^2 = off^2 + z^2` at offset 0 is
    /// `2 major off + minor^2 - major^2`, linear in `off` and so exact here.
    #[test]
    fn the_station_encloses_its_inputs_squares() {
        let g = Groove {
            face: FaceId::from_raw(0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            major: 2.0,
            minor: 2.0,
            ball: (Point3::ORIGIN, 0.5),
            up: 1.0,
        };
        let off = 1.0 + f64::EPSILON;
        let flat = Flat {
            off,
            out: Vec3::X,
            along: Vec3::Y,
            lead: 0.0,
            face: g.face,
            wall: [g.major, g.minor],
        };
        let c = OnRim {
            flat,
            axis: g.axis,
            major: g.major,
            minor: g.minor,
            sphere: (0.0, 0.5),
            r: 1.0,
            up: 1.0,
            branch: 1.0,
        };
        let s = c.station::<Ivl>(Ivl::from(0.0)).unwrap();
        let q = &s.points[2].a;
        let square = q[0].at(0, 0) * q[0].at(0, 0) + q[2].at(0, 0) * q[2].at(0, 0);
        let exact = Ivl::from(4.0 * off);
        assert!(square.lo <= exact.lo && exact.hi <= square.hi, "{square:?}");
        assert!(square.lo < square.hi);
    }
}
