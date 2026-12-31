// Written for solidcorex. Apache-2.0.
//! Pairs along one sweep (12-05 ruling "Extrusion SSI route"; research 88, boolean-strips
//! port slice 1 as built): a NURBS surface that is an extrusion, against a cylinder whose
//! axis runs along the sweep, a plane that does or an extrusion along it; and a NURBS revolution against a
//! cylinder on its axis (row PF2241), the same reading turned.
//!
//! **The extrusion.** A net whose rows along one direction are translates of its first row
//! along one line, `P[i][j] = P[0][j] + lambda_i e` with `e` a unit vector and the
//! `lambda_i` strictly monotone, and whose weights are the first row's times one ratio per
//! row (`w[i][j] = alpha_i w[0][j]`), is exactly `S(s, p) = G(p) + lambda(s) e`. Here `G` is
//! the first row's curve (the profile), and `lambda` is the rational function of the
//! `lambda_i` with weights `alpha_i`. It is monotone, as its control values are. This is the
//! pin's `IsNurbSurfaceSurfOfExtrusion` (any net whose rows are translates), for any degree.
//! The net's largest distance from the exact translates, plus the rounding, is `off`. Every
//! point of the surface is a convex combination of the net's points with positive weights,
//! so it lies within `off` of the extrusion. Recognition is proved only when `off` is within
//! the resolution. Any other net, and a periodic one, falls through to the existing route
//! unchanged.
//!
//! **The section.** Each ruling `G(p) + lambda e` stands at a fixed distance from a cylinder
//! along `e`, or from a plane along `e`. So the pair meets along whole rulings: at the roots
//! of the profile's signed distance `d(p)` from the other surface (`|G - axis| - r`, or
//! `n . (G - p0)`). The profile runs at the middle of the sweep's range, so a small tilt of
//! `e` off the axis or the plane moves a point by at most half the range times the tilt.
//! That tilt, `off` and the rounding are the slack `w` added to every bound. A tilt that
//! moves a point by more than a quarter of the tolerance falls through.
//!
//! `d` is enclosed over pieces of the profile window, cut at its knots and halved, on each
//! piece's own control points (a rational curve with positive weights lies in their hull):
//! - for a plane, the least and greatest `n . (Q - p0)`;
//! - for a cylinder, the greatest distance of a point `Q` from the axis, and the least
//!   radial component along the direction of the piece's middle point. Both bound every
//!   point of the hull.
//!
//! Every enclosure is widened by `w`. A piece is in the **band** when its enclosure lies
//! within the tolerance, and **clear** when it lies past half of it on one side. Otherwise
//! it is halved, and past [`MAX_PIECES`] or [`MIN_SPLIT`] the pair falls through. Once a
//! piece's enclosure is narrower than half the tolerance, it is always one or the other.
//!
//! The scx tangency rule (as in [`super`]) then reads the pieces in order:
//! - **A run of band pieces between clear pieces on opposite sides** is a crossing. Its
//!   ruling is at the root of `d`, found by bisection between the run's ends, where the
//!   signs are known. Contact: `Transversal`, or `Tangent` where the normals there stand
//!   within the tangent angle (the pin's 2 degrees, as in [`super::extruded`]): a crossing
//!   of odd order `k >= 3`, where `d` is flat to the order `k - 1` and its root is
//!   ill-conditioned (a cubic `d = c y^3` is below the rounding over `|y| <= 4.6e-5` at
//!   `c = 0.01` and radius 10). Its ruling is the simple zero of `h^(k - 1)`, `h` the
//!   distance's smooth form (`n . (G - p0)`, or `|R|^2 - r^2` with `R` the offset from the
//!   axis, from the profile's derivatives by Leibniz's rule), for `k` 3 or 5, where that
//!   changes sign over the run, the zero is simple and `d` there is within the slack (row
//!   PF2036).
//! - **A run between clear pieces on one side** is one tangent ruling at its deepest point,
//!   the extremum of `d` away from that side. The run's own samples are not the touch: `d` is
//!   flat there, so one within `tol / 1000` of the surface may stand `sqrt(tol r / 500)` along
//!   it from the touch, far past the tolerance, and an edge ending at the touch then has two
//!   ends (row PF8174). From the deepest of the run's piece ends and middles, downhill, the
//!   zero of `h'` is held between two points where its sign is past rounding. Where that
//!   bracket is within the resolution along the surface its middle is the touch. Where it is
//!   wider (a touch of order 4, or a flat minimum) nothing read tells where in it the touch
//!   is, a higher derivative's zero no more than a small depth (t2 1267N), and the sample
//!   stands; so it does where the extremum is shallower than the sample. Where the
//!   parameter's own steps are wider than the resolution there, the form is left. The surfaces
//!   part there by no more than the tolerance. Contact: `Tangent`. Where the run passes the
//!   other surface and comes back (a cylinder), the two rulings it crosses at stand beside the
//!   tangent one, and are the answer where the extents keep some of them and not of it ([`lost`],
//!   row PF8112).
//! - **A run that reaches an end of the window** is a crossing only when `d` at that end is
//!   clearly (past `w`) on the side opposite the run's other neighbour; otherwise it is one
//!   ruling at its deepest point, a crossing (`Transversal`) where the normals there stand
//!   past the tangent angle (row `PF5879`: a meet on the window's end ruling, square to the
//!   other surface), else tangent. This is the #18166 case: a G2 round meets a cylinder
//!   along its boundary ruling, inside the tolerance over a strip beside it. The answer is that ruling (the
//!   face's edge), once. The pin marched the strip and dropped the copies afterwards
//!   (`topology_intersector::duplicate_edge_run`, `curved_strip`); here they are never made.
//! - **A run of clear pieces within the tolerance that touches no band** (a miss between
//!   half the tolerance and the tolerance) falls through, as does a window wholly in the
//!   band (a coincidence, left to the general route). Before that, each of its pieces whose
//!   enclosure is wider than half the tolerance is halved again (row PF2049): the cylinder's
//!   lower bound is loose on a wide piece, which may lie past the tolerance; only a run of
//!   pieces enclosed within half the tolerance stands as a miss.
//!
//! Each ruling is clipped to the sweep's range and to the other surface's extent. Its
//! crossings with the other's sides are linear, as in [`super::clip`], and a span is kept
//! where its middle lies inside. A transversal ruling runs along `n_a x n_b`. A tangent one
//! runs along `e`, the construction's direction. A span no longer than the tolerance is a
//! point.
//!
//! **Two extrusions along one sweep** (row PF7702) meet along the rulings where their
//! profiles cross, a problem of two plane curves: [`pair`].
//!
//! **The revolution (row PF2241).** A net that [`net_revolution`] proves the revolution of a
//! meridian `M` about an axis, against a cylinder on that axis, is the same problem turned:
//! each parallel (the circle of `M(p)` about the axis) stands at one distance from the
//! cylinder, `|M(p) - axis| - r`, so the pair meets along whole parallels at that
//! distance's roots. The meridian is read exactly as a profile above (shift 0), with the
//! reading's gap and the axes' misfit (the centre's offset from the cylinder's axis, plus
//! the net's reach from its centre times the sine between the axes; past a quarter of the
//! tolerance the pair falls through) in `w`, and the tangent test's normal the net's own at
//! the meridian's point. Each root's parallel is the circle of the cylinder's radius about
//! its axis at the meridian point's height, cut to the cylinder's extent and to the net's
//! turn, the angles the net's extent reaches about the axis at that parallel (read from the
//! net's points at its window's ends, knots and middles, a step at a time). A crossing runs
//! along `n_a x n_b`, a tangent parallel right-handed about the cylinder's axis. The pin
//! meets such pairs with its general NURBS-cylinder intersector; scx's general route left
//! row PF2241's pair (a parallel the two touch along beside a crossing) unresolved.

use core::f64::consts::{PI, TAU};

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Plane, Surface, net_revolution};

use super::clip::{Axes, Clip, Over, Part, Raw, Shape};
use super::extruded::parallel::fine::Fine;
use super::section::Order;
use super::{Beyond, Contact, Intersection, IntersectionCurve, IntersectionPoint, TANGENT_SINE};
use crate::one_place;

/// The relative rounding allowed each bound's terms, as [`super::extruded`]'s.
const REL_SLACK: f64 = 1e-12;

/// The rounding of a point of a profile relative to the numbers it is computed from: 32 units
/// in the last place, for a de Boor evaluation of moderate degree.
const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// The most pieces one profile may be cut into; past it the pair falls through.
const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the window, a halving may make: `2^-30`.
const MIN_SPLIT: f64 = 1.0 / 1_073_741_824.0;

/// How often a run is halved to tell where in it the plane may be, and the most pieces kept open
/// ([`one_meeting`]).
const MEETING_HALVINGS: usize = 40;
const MEETING_PIECES: usize = 32;

/// The most halvings of a crossing's bisection (each halves the bracket).
const BISECTIONS: usize = 128;

/// The orders `m` of `h^(m)` a tangent crossing is placed by: the crossings of odd order
/// `k = m + 1`, 3 and 5 (module docs).
const PLACING: [usize; 2] = [2, 4];

/// A ruling found, its contact, and the stretch of the profile it was read from.
#[derive(Clone, Copy, Debug)]
struct Ruling {
    at: f64,
    contact: Contact,
    run: [f64; 2],
    /// A tangent ruling's run that passes the other surface and comes back: the two crossings,
    /// against a cylinder. Against a plane one ruling stands for all of its run ([`one_each`]).
    passes: Option<[(f64, Contact); 2]>,
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn vc(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// A NURBS surface that is an extrusion (module docs): `S(s, p) = G(p) + lambda(s) e`.
#[derive(Clone)]
struct Swept {
    /// `G`, the first row's curve, along the profile's axis.
    profile: NurbsCurve<3>,
    /// `lambda`, along the sweep's axis.
    lambda: NurbsCurve<1>,
    /// The sweep's unit direction.
    e: Vec3,
    /// Which of the surface's axes is the sweep's.
    sweep: ParamAxis,
    /// Whether `lambda` increases along the sweep's parameter.
    rising: bool,
    /// The net's distance from the exact extrusion, with its rounding.
    off: f64,
    /// The same with no more than a few roundings allowed for ([`one_meeting`]).
    close: f64,
}

impl Swept {
    /// `n` as an extrusion proved within `bar` mm, or `None`.
    fn of(n: &NurbsSurface<3>, bar: f64) -> Option<Self> {
        if n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some() {
            return None;
        }
        [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .find_map(|sweep| Self::along(n, sweep, bar))
    }

    fn along(n: &NurbsSurface<3>, sweep: ParamAxis, bar: f64) -> Option<Self> {
        let net = n.points();
        let across = match sweep {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let (ns, np) = match sweep {
            ParamAxis::U => (net.nrows(), net.ncols()),
            ParamAxis::V => (net.ncols(), net.nrows()),
        };
        if ns < 2 || np < 2 {
            return None;
        }
        let at = |i: usize, j: usize| match sweep {
            ParamAxis::U => net.get(i, j).copied(),
            ParamAxis::V => net.get(j, i).copied(),
        };
        let weight = |i: usize, j: usize| match (n.weights(), sweep) {
            (None, _) => Some(1.0),
            (Some(w), ParamAxis::U) => w.get(i, j).copied(),
            (Some(w), ParamAxis::V) => w.get(j, i).copied(),
        };
        let first: Vec<[f64; 3]> = (0..np).map(|j| at(0, j)).collect::<Option<_>>()?;
        let base = vc(*first.first()?);
        let (len, e) = (vc(at(ns - 1, 0)?) - base).length_and_unit()?;
        let e = Vec3::from(e);
        if len.partial_cmp(&bar) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let mut lambda = Vec::with_capacity(ns);
        let mut alpha = Vec::with_capacity(ns);
        let (mut off, mut scale) = (0.0_f64, 0.0_f64);
        let w00 = weight(0, 0)?;
        for i in 0..ns {
            let li = (vc(at(i, 0)?) - base).dot(e);
            let ai = weight(i, 0)? / w00;
            for (j, &q) in first.iter().enumerate() {
                let p = at(i, j)?;
                off = off.max((vc(p) - (vc(q) + e * li)).length());
                scale = p.iter().fold(scale, |m, x| m.max(x.abs()));
                let (wi, w0) = (weight(i, j)?, weight(0, j)?);
                if !(wi > 0.0 && w0 > 0.0) || (wi - ai * w0).abs() > 4.0 * f64::EPSILON * wi {
                    return None;
                }
            }
            lambda.push([li]);
            alpha.push(ai);
        }
        let rising = lambda
            .windows(2)
            .all(|w| matches!(w, [a, b] if b[0] > a[0]));
        let falling = lambda
            .windows(2)
            .all(|w| matches!(w, [a, b] if b[0] < a[0]));
        if !(rising || falling) {
            return None;
        }
        // the weights are the first row's to 4 roundings, which move a point 8 of its net's size
        let close = off + 32.0 * f64::EPSILON * scale;
        let off = off + REL_SLACK * (1.0 + scale);
        if off.is_nan() || off > bar {
            return None;
        }
        let pw = match n.weights() {
            None => None,
            Some(_) => Some((0..np).map(|j| weight(0, j)).collect::<Option<Vec<_>>>()?),
        };
        let profile = NurbsCurve::new(n.knot_vector(across).clone(), first, pw).ok()?;
        let lw = n.weights().map(|_| alpha);
        let lambda = NurbsCurve::new(n.knot_vector(sweep).clone(), lambda, lw).ok()?;
        Some(Self {
            profile,
            lambda,
            e,
            sweep,
            rising,
            off,
            close,
        })
    }

    /// The windows of `ne` along the sweep and the profile.
    fn windows(&self, ne: &Extent2d) -> ([f64; 2], [f64; 2]) {
        let (u, v) = ([ne.min().x, ne.max().x], [ne.min().y, ne.max().y]);
        match self.sweep {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        }
    }

    /// The surface's normal direction along the ruling at `p` (`S_u x S_v`, unnormalised),
    /// the profile's derivative read from `side` (at a knot the two sides differ).
    fn normal(&self, p: f64, side: Approach) -> Option<Vec3> {
        let [_, d] = self.profile.derivs::<2>(p, side).ok()?;
        Some(self.normal_of(vc(d)))
    }

    /// [`Swept::normal`] where the profile's derivative is `g`.
    fn normal_of(&self, g: Vec3) -> Vec3 {
        let s = if self.rising { self.e } else { -self.e };
        match self.sweep {
            ParamAxis::U => s.cross(g),
            ParamAxis::V => g.cross(s),
        }
    }
}

/// The surface the extrusion meets.
#[derive(Clone, Copy)]
enum Other<'a> {
    Cylinder(&'a Cylinder),
    Plane(&'a Plane),
}

impl Other<'_> {
    /// The signed distance of `p` from the surface.
    fn at(self, p: Point3) -> f64 {
        match self {
            Self::Cylinder(c) => radial(c, p).length() - c.radius().mm(),
            Self::Plane(k) => Vec3::from(k.frame().z()).dot(p - k.frame().origin()),
        }
    }

    /// An enclosure of the signed distance over the hull of `q`, `mid` a point of it.
    fn gap(self, q: &[Point3], mid: Point3) -> [f64; 2] {
        match self {
            Self::Cylinder(c) => {
                let r = c.radius().mm();
                let hi = q.iter().fold(0.0_f64, |m, &x| m.max(radial(c, x).length()));
                let lo = radial(c, mid).normalized().map_or(0.0, |er| {
                    let er = Vec3::from(er);
                    q.iter()
                        .fold(f64::INFINITY, |m, &x| m.min(radial(c, x).dot(er)))
                        .max(0.0)
                });
                [lo - r, hi - r]
            }
            Self::Plane(_) => q
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], &x| {
                    let d = self.at(x);
                    [a.min(d), b.max(d)]
                }),
        }
    }

    /// How far a unit step along `e` moves a point's distance from the surface.
    fn tilt(self, e: Vec3) -> f64 {
        match self {
            Self::Cylinder(c) => e.cross(Vec3::from(c.frame().z())).length(),
            Self::Plane(k) => e.dot(Vec3::from(k.frame().z())).abs(),
        }
    }

    /// The surface's unit normal at its point nearest `p`.
    fn normal(self, p: Point3) -> Option<Vec3> {
        match self {
            Self::Cylinder(c) => Some(Vec3::from(radial(c, p).normalized()?) * c.sense().sign()),
            Self::Plane(k) => Some(Vec3::from(k.frame().z())),
        }
    }

    /// `h^(m)(p)` for `m >= 1`, where `h` is a function of the profile point with the signs
    /// and zeros of the signed distance, and `g[i]` the profile's `i`th derivative at `p`
    /// (`g[0]` the point): `n . G^(m)` for a plane; for a cylinder, `h = R . R - r^2` with
    /// `R` the offset from the axis, `h^(m) = sum C(m, i) R^(i) . R^(m - i)` (Leibniz).
    /// `None` where `g` is too short.
    fn power(self, g: &[Vec3], m: usize) -> Option<f64> {
        match self {
            Self::Plane(k) => Some(Vec3::from(k.frame().z()).dot(*g.get(m)?)),
            Self::Cylinder(c) => {
                let z = Vec3::from(c.frame().z());
                let r = |i: usize| -> Option<Vec3> {
                    let v = *g.get(i)?;
                    Some(if i == 0 {
                        radial(c, Point3::new(v.x, v.y, v.z))
                    } else {
                        v - z * v.dot(z)
                    })
                };
                let mut sum = 0.0;
                let mut binom = 1.0;
                for i in 0..=m {
                    sum += binom * r(i)?.dot(r(m - i)?);
                    binom = binom * (m - i) as f64 / (i + 1) as f64;
                }
                Some(sum)
            }
        }
    }

    /// A bound of what [`Self::power`] is off by for `h'` at a point and a derivative `g` of the
    /// profile, each off by its `e`.
    fn slope_noise(self, g: [Vec3; 2], e: [f64; 2]) -> f64 {
        let ([at, along], [off, slope_off]) = (g, e);
        match self {
            Self::Plane(_) => slope_off,
            Self::Cylinder(c) => {
                let r = radial(c, Point3::new(at.x, at.y, at.z)).length();
                4.0 * (r * slope_off + along.length() * off)
            }
        }
    }

    /// The size of the numbers `d` is computed from over a profile of `points` moved by
    /// `shift`: on a plane the terms of the heights alone, all that its derivatives read.
    fn size(self, points: &[[f64; 3]], shift: Vec3) -> f64 {
        let of = |p: &[f64; 3]| {
            let p = vc(*p) + shift;
            match self {
                Self::Plane(k) => {
                    let z = Vec3::from(k.frame().z());
                    (z.x * p.x).abs() + (z.y * p.y).abs() + (z.z * p.z).abs()
                }
                Self::Cylinder(_) => self.scale() + p.x.abs() + p.y.abs() + p.z.abs(),
            }
        };
        points.iter().map(of).fold(0.0, f64::max)
    }

    /// The scale of the surface's own data, for the rounding.
    fn scale(self) -> f64 {
        let (o, r) = match self {
            Self::Cylinder(c) => (c.frame().origin(), c.radius().mm()),
            Self::Plane(k) => (k.frame().origin(), 0.0),
        };
        r + o.x.abs().max(o.y.abs()).max(o.z.abs())
    }
}

/// `p`'s offset from the cylinder's axis, square to it.
fn radial(c: &Cylinder, p: Point3) -> Vec3 {
    let z = Vec3::from(c.frame().z());
    let d = p - c.frame().origin();
    d - z * d.dot(z)
}

/// The NURBS surface `n` over `ne` against the cylinder `c` (the surface `s`) over `ce`
/// (module docs), `nurbs_first` when `n` is the pair's first surface. `None` falls through.
pub(super) fn cylinder(
    n: &NurbsSurface<3>,
    ne: &Extent2d,
    (s, c): (&Surface, &Cylinder),
    (ce, beyond): (&Extent2d, Beyond<'_>),
    tol: f64,
    res: f64,
    nurbs_first: bool,
) -> Option<Intersection> {
    let part = Part::of(s, ce)?;
    meet(
        n,
        ne,
        Other::Cylinder(c),
        (part, beyond),
        tol,
        res,
        nurbs_first,
    )
}

/// The NURBS net `n` (the surface `ns`) over `ne`, proved a revolution
/// ([`net_revolution`]) about the axis of the cylinder `c` (the surface `s`) over `ce`
/// (module docs, row PF2241), `nurbs_first` when `n` is the pair's first surface. `None`
/// falls through: any other net, axes apart by more than a quarter of the tolerance over
/// the net's reach, or the profile cases [`find`] leaves.
pub(super) fn revolution(
    (ns, n): (&Surface, &NurbsSurface<3>),
    ne: &Extent2d,
    (s, c): (&Surface, &Cylinder),
    ce: &Extent2d,
    tol: f64,
    res: f64,
    nurbs_first: bool,
) -> Option<Intersection> {
    // perf: one pass over the net (two where `v` is of degree 2 and `u` does not turn) for
    // a NURBS-cylinder pair the extrusion route left.
    let nr = net_revolution(n)?;
    if nr.gap.partial_cmp(&res) == Some(core::cmp::Ordering::Greater) || nr.gap.is_nan() {
        return None;
    }
    let other = Other::Cylinder(c);
    let cz = Vec3::from(c.frame().z());
    // A point of the net at distance `l` from its centre stands as far from the cylinder's
    // axis as from the net's, within the centre's offset from that axis and `l` times the
    // sine between the axes; the net's points bound `l` over the surface.
    let reach = n
        .points()
        .points()
        .iter()
        .fold(0.0_f64, |m, &p| m.max((pt(p) - nr.centre).length()));
    let lean = radial(c, nr.centre).length() + reach * nr.axis.cross(cz).length();
    let (u, v) = ([ne.min().x, ne.max().x], [ne.min().y, ne.max().y]);
    let (turn, [p0, p1]) = match nr.turn {
        ParamAxis::U => (u, v),
        ParamAxis::V => (v, u),
    };
    if lean.is_nan()
        || lean > 0.25 * tol
        || p1.partial_cmp(&p0) != Some(core::cmp::Ordering::Greater)
    {
        return None;
    }
    let scale = nr
        .meridian
        .points()
        .iter()
        .flatten()
        .fold(other.scale().max(reach), |m, x| m.max(x.abs()));
    let w = nr.gap + lean + REL_SLACK * (1.0 + scale);
    let uv = |t: f64, p: f64| match nr.turn {
        ParamAxis::U => Point2::new(t, p),
        ParamAxis::V => Point2::new(p, t),
    };
    // The meridian is the net's iso line at the start of its turn's knots.
    let start = n.knot_vector(nr.turn).domain().min();
    let normal = |p: f64, side: Approach| -> Option<Vec3> {
        let sides = match nr.turn {
            ParamAxis::U => [Approach::Above, side],
            ParamAxis::V => [side, Approach::Above],
        };
        Some(Vec3::from(ns.normal(uv(start, p), sides)?))
    };
    let rulings = find(
        &nr.meridian,
        Vec3::ZERO,
        &normal,
        other,
        [p0, p1],
        w,
        [tol, res],
    )?;
    let axes = Axes::new(c.frame(), Sense::Forward);
    let angle = |q: Point3| {
        let [x, y, _] = axes.local(q);
        fmath::atan2(y, x)
    };
    // The turn's parameters where its angle is read: its window's ends, the knots inside it
    // and the middles between, so each step turns by less than a quarter turn (a rational
    // quadratic piece turns by less than a half).
    let mut ts = vec![turn[0]];
    let mut prev = turn[0];
    let inside = n
        .knot_vector(nr.turn)
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > turn[0] && k < turn[1]);
    for k in inside.chain([turn[1]]) {
        if k > prev {
            ts.extend([0.5 * (prev + k), k]);
            prev = k;
        }
    }
    let part = Part::of(s, ce)?;
    let r = c.radius().mm();
    let mut curves = Vec::new();
    let mut points = Vec::new();
    // A closed meridian finds a root at its seam from both ends: one parallel.
    let mut seen: Vec<Point3> = Vec::new();
    for Ruling { at: p, contact, .. } in rulings {
        let m = pt(nr.meridian.point(p, Approach::Above).ok()?);
        if seen.iter().any(|&q| (q - m).length() <= tol) {
            continue;
        }
        seen.push(m);
        let out = radial(c, m);
        if out.length() <= tol {
            return None;
        }
        // The turn's angles on this parallel, unwrapped step by step from its start.
        let mut at = ts.iter().map(|&t| ns.point(uv(t, p)));
        let first = angle(at.next()?);
        let (mut last, mut turned) = (first, 0.0_f64);
        for q in at {
            let a = angle(q);
            let step = (a - last + PI).rem_euclid(TAU) - PI;
            turned += step;
            last = a;
        }
        let window = if turned >= 0.0 {
            [first, first + turned]
        } else {
            [first + turned, first]
        };
        let h = (m - c.frame().origin()).dot(cz);
        let centre = c.frame().origin() + cz * h;
        let (x, y) = (axes.x * r, axes.y * r);
        // Along `n_a x n_b`: the turn region has no normal, so the clip keeps the circle's
        // own sense, set here from the normals at the meridian's point.
        let back = contact == Contact::Transversal && {
            let (nn, no) = (normal(p, read_side(p, [p0, p1]))?, other.normal(m)?);
            let cross = if nurbs_first {
                nn.cross(no)
            } else {
                no.cross(nn)
            };
            cross.dot(cz.cross(out)) < 0.0
        };
        let shape = Shape::Conic {
            c: centre,
            a: x,
            b: if back { -y } else { y },
            circle: true,
        };
        let clip = Clip::new(part, Part::turn(axes, window), tol);
        clip.clip(vec![Raw::new(shape, contact)], &mut curves, &mut points)?;
    }
    Some(Intersection::pieces(curves, points))
}

/// The NURBS surface `n` over `ne` against the plane `plane` over `pe`, ordered by `order`
/// (module docs). `None` falls through.
pub(super) fn plane(
    n: &NurbsSurface<3>,
    ne: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    res: f64,
    order: Order,
) -> Option<Intersection> {
    let part = Part::plane(plane, pe);
    let first = order == Order::PlaneSecond;
    let part = (part, Beyond::default());
    meet(n, ne, Other::Plane(plane), part, tol, res, first)
}

/// How a piece of the profile stands from the other surface.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Class {
    /// Within the tolerance over the whole piece.
    Band,
    /// Past half the tolerance on the side `positive`; `near` when not past the whole of it,
    /// `loose` when its enclosure is wider than half the tolerance (halving may show it past
    /// the whole of it).
    Clear {
        positive: bool,
        near: bool,
        loose: bool,
    },
}

fn meet(
    n: &NurbsSurface<3>,
    ne: &Extent2d,
    other: Other<'_>,
    (part, beyond): (Part<'_>, Beyond<'_>),
    tol: f64,
    res: f64,
    nurbs_first: bool,
) -> Option<Intersection> {
    let sw = Swept::of(n, res)?;
    let ([s0, s1], [p0, p1]) = sw.windows(ne);
    let l0 = sw.lambda.point(s0, Approach::Above).ok()?[0];
    let l1 = sw.lambda.point(s1, Approach::Below).ok()?[0];
    let (l0, l1) = (l0.min(l1), l0.max(l1));
    let mid = 0.5 * (l0 + l1);
    let shift = sw.e * mid;
    let lean = 0.5 * (l1 - l0) * other.tilt(sw.e);
    if lean.is_nan()
        || lean > 0.25 * tol
        || p1.partial_cmp(&p0) != Some(core::cmp::Ordering::Greater)
    {
        return None;
    }
    let scale = sw
        .profile
        .points()
        .iter()
        .flatten()
        .fold(other.scale(), |m, x| m.max(x.abs()))
        + mid.abs();
    let w = sw.off + lean + REL_SLACK * (1.0 + scale);
    let close = sw.close + lean + 32.0 * f64::EPSILON * scale;
    let rulings = find(
        &sw.profile,
        shift,
        &|p, side| sw.normal(p, side),
        other,
        [p0, p1],
        w,
        [tol, res],
    )?;
    let rulings = one_each(&sw.profile, shift, other, rulings, close, tol)?;
    let mut curves = Vec::new();
    let mut points = Vec::new();
    let clip = Clip::new(part, part, tol);
    // The ruling at the profile's `p`: its point and its spans inside both extents.
    let cut_to = |clip: &Clip<'_>, p: f64| -> Option<(Point3, Vec<[f64; 2]>)> {
        let o = pt(sw.profile.point(p, Approach::Above).ok()?);
        let mut cuts = vec![l0, l1];
        for (wv, c) in clip.sides() {
            let along = wv.dot(sw.e);
            if along != 0.0 {
                let t = -(wv.dot(o.to_vec()) + c) / along;
                if t > l0 && t < l1 {
                    cuts.push(t);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut spans: Vec<[f64; 2]> = Vec::new();
        for win in cuts.windows(2) {
            let [t0, t1] = [*win.first()?, *win.last()?];
            if !clip.contains(o + sw.e * (0.5 * (t0 + t1))) {
                continue;
            }
            match spans.last_mut() {
                Some(last) if last[1] == t0 => last[1] = t1,
                _ => spans.push([t0, t1]),
            }
        }
        Some((o, spans))
    };
    let mut read = Vec::new();
    for mut ruling in rulings {
        // A tangent ruling's run is proved within the tolerance all along: a touch to that caller.
        if beyond.is_untold() {
            ruling.passes = None;
        }
        let (o, spans) = cut_to(&clip, ruling.at)?;
        // What the faces hold of the tangent ruling, over the other face's seams too.
        let mut on = Vec::new();
        if ruling.passes.is_some() {
            for &run in &spans {
                on.extend(beyond.held(None, (o, sw.e), run));
            }
            for (i, part) in Over::of(beyond.0[1]).parts() {
                for run in cut_to(&Clip::new(part, part, tol), ruling.at)?.1 {
                    on.extend(beyond.held(Some(i), (o, sw.e), run));
                }
            }
        }
        let mut beside = Vec::new();
        let mut gone = false;
        for (p, contact) in ruling.passes.into_iter().flatten() {
            let (q, runs) = cut_to(&clip, p)?;
            let apart = (q - o).length();
            // Past a face's rim there is nothing to lose.
            let mut on = on.clone();
            for &run in &spans {
                on.extend(beyond.clear((o, sw.e), run, apart + tol));
            }
            gone |= lost(apart, &on, &runs, tol);
            beside.push((p, contact, q, runs));
        }
        if gone {
            read.extend(beside);
        } else {
            read.push((ruling.at, ruling.contact, o, spans));
        }
    }
    // A closed profile (its ends one point) finds a root at its seam from both ends: one
    // ruling.
    let mut seen: Vec<Point3> = Vec::new();
    for (p, contact, o, spans) in read {
        if seen.iter().any(|&q| (q - o).length() <= tol) {
            continue;
        }
        seen.push(o);
        for [t0, t1] in spans {
            let at = o + sw.e * (0.5 * (t0 + t1));
            if t1 - t0 <= tol {
                points.push(IntersectionPoint {
                    point: at,
                    contact,
                    narrow: false,
                });
                continue;
            }
            let back = contact == Contact::Transversal && {
                let (nn, no) = (sw.normal(p, read_side(p, [p0, p1]))?, other.normal(at)?);
                let cross = if nurbs_first {
                    nn.cross(no)
                } else {
                    no.cross(nn)
                };
                cross.dot(sw.e) < 0.0
            };
            let (d, span) = if back {
                (-sw.e, Extent1d::new(-t1, -t0)?)
            } else {
                (sw.e, Extent1d::new(t0, t1)?)
            };
            curves.push(IntersectionCurve::new(
                Curve::Line(Line::new(o, d).ok()?),
                span,
                contact,
            ));
        }
    }
    Some(Intersection::pieces(curves, points))
}

/// Whether a tangent ruling the extents leave `kept` of loses some of a crossing `apart` from it
/// along one sweep, of which they leave `runs`: one that is not the same line and has a place more
/// than `tol` past every run kept (row PF8112).
pub(super) fn lost(apart: f64, kept: &[[f64; 2]], runs: &[[f64; 2]], tol: f64) -> bool {
    apart > tol && !runs.iter().all(|&run| covers(kept.to_vec(), run, tol))
}

/// Whether every place of `run` is within `tol` of one of the runs `over`.
pub(super) fn covers(mut over: Vec<[f64; 2]>, [from, to]: [f64; 2], tol: f64) -> bool {
    over.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut upto = None;
    for [lo, hi] in over {
        let at = upto.unwrap_or(from);
        if lo - tol <= at && at <= hi + tol {
            upto = Some(hi + tol);
        }
    }
    upto.is_some_and(|at| at >= to)
}

/// The side a derivative of the profile is read from at `p` in the window `[p0, p1]`: from
/// below at the window's high end, from above anywhere else (at its low end, inside it).
/// Classification and the crossing's orientation read it alike.
fn read_side(p: f64, [_, p1]: [f64; 2]) -> Approach {
    if p >= p1 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The profile parameters and contacts of the rulings where `curve`, moved by `shift` and
/// over `[p0, p1]`, meets `other` (module docs), every bound widened by `w`; `normal` is the
/// NURBS surface's normal direction along the ruling at a profile parameter. `None` where
/// the pair falls through.
fn find(
    curve: &NurbsCurve<3>,
    shift: Vec3,
    normal: &dyn Fn(f64, Approach) -> Option<Vec3>,
    other: Other<'_>,
    [p0, p1]: [f64; 2],
    w: f64,
    [tol, res]: [f64; 2],
) -> Option<Vec<Ruling>> {
    // The profile at the middle of the sweep, and the distance there.
    let g = |p: f64| -> Option<Point3> { Some(pt(curve.point(p, Approach::Above).ok()?) + shift) };
    let f = |p: f64| g(p).map(|x| other.at(x));
    let classify = |a: f64, b: f64| -> Option<Option<Class>> {
        let piece = curve.trimmed(Extent1d::new(a, b)?).ok()?;
        let q: Vec<Point3> = piece.points().iter().map(|&x| pt(x) + shift).collect();
        let [lo, hi] = other.gap(&q, g(0.5 * (a + b))?);
        let (lo, hi) = (lo - w, hi + w);
        let loose = hi - lo > 0.5 * tol;
        Some(if lo >= -tol && hi <= tol {
            Some(Class::Band)
        } else if lo > 0.5 * tol {
            Some(Class::Clear {
                positive: true,
                near: lo <= tol,
                loose,
            })
        } else if hi < -0.5 * tol {
            Some(Class::Clear {
                positive: false,
                near: hi >= -tol,
                loose,
            })
        } else {
            None
        })
    };
    // A crossing (a run of band pieces between opposite sides) is at the root of `d`. Where
    // the normals there stand within the tangent angle (the pin's rule, as `extruded`'s) it is
    // a tangent crossing, of odd order `k >= 3`: `d` and its first `k - 1` derivatives vanish
    // at it, so its root is ill-conditioned (any point where `|d|` is below its rounding
    // passes), while `h^(k - 1)` has a simple zero exactly there. The ruling is placed at
    // the first such zero, `k` 3 then 5, where `h^(k - 1)` changes sign over the run, the zero
    // is simple (`h^(k)` of one sign there and at the ends, and not small at it) and `d`
    // there is within `w`; else it is left at the root of `d`.
    let power = |q: f64, m: usize| -> Option<f64> {
        // from inside the window, as the normals below
        let d: [[f64; 3]; 6] = curve.derivs::<6>(q, read_side(q, [p0, p1])).ok()?;
        let mut v = d.map(vc);
        if let Some(v0) = v.first_mut() {
            *v0 += shift;
        }
        other.power(&v, m)
    };
    // Whether the normals at `p` stand within the tangent angle, the profile's read from
    // inside the window ([`read_side`]: at its high end from below, so a knot there does not
    // lend the span past the window its derivative). A missing normal, or one whose angle
    // is not a number (a zero derivative), leaves the contact unresolved (`None`).
    let tangent_at = |p: f64| -> Option<bool> {
        let (nn, no) = (normal(p, read_side(p, [p0, p1]))?, other.normal(g(p)?)?);
        let sine = nn.cross(no).length() / (nn.length() * no.length());
        sine.is_finite().then_some(sine <= TANGENT_SINE)
    };
    let crossing = |a: f64, b: f64| -> Option<(f64, Contact)> {
        let p = root(&f, a, b)?;
        if !tangent_at(p)? {
            return Some((p, Contact::Transversal));
        }
        for m in PLACING {
            let hm = |q: f64| power(q, m);
            let (ha, hb) = (hm(a)?, hm(b)?);
            if ha == 0.0 || hb == 0.0 || (ha > 0.0) == (hb > 0.0) {
                continue;
            }
            let q = root(&hm, a, b)?;
            // A simple zero: `h^(m + 1)` of one sign at the ends and the zero, and there no
            // less than half its least end value (a zero of higher order, as `h''`'s of an
            // order-5 crossing, is as ill-conditioned as `d`'s; the next `m` places it).
            let [ea, eq, eb] = [a, q, b].map(|x| power(x, m + 1));
            let (ea, eq, eb) = (ea?, eq?, eb?);
            let simple = (ea > 0.0) == (eq > 0.0)
                && (eq > 0.0) == (eb > 0.0)
                && eq.abs() >= 0.5 * ea.abs().min(eb.abs());
            if simple && f(q)?.abs() <= w {
                return Some((q, Contact::Tangent));
            }
        }
        Some((p, Contact::Tangent))
    };
    // `h'` at `q` read from `side`, and its rounding there: the profile's derivative is a
    // combination of its points' differences over the knot span read, `2 n / span` of their size.
    let size = other.size(curve.points(), shift);
    let degree = curve.degree() as f64;
    let read = |q: f64, side: Approach| -> Option<[f64; 2]> {
        let knots = curve.knots();
        let i = match side {
            Approach::Above => knots.partition_point(|&k| k <= q),
            Approach::Below => knots.partition_point(|&k| k < q),
        };
        let span = *knots.get(i)? - *knots.get(i.checked_sub(1)?)?;
        let [at, along] = curve.derivs::<2>(q, side).ok()?.map(vc);
        let v = [at + shift, along];
        let off = ROUNDING * size;
        let noise = other.slope_noise(v, [off, off * 2.0 * degree / span]);
        Some([other.power(&v, 1)?, noise])
    };
    // A touch: the extremum of `d` beside `at`, the sample where `d` is deepest away from the
    // side `positive`, between the samples `a` and `b` either side of it (module docs).
    // perf: a few hundred readings of the profile's derivatives a tangent run.
    let touch = |[a, at, b]: [f64; 3], positive: bool| -> Option<f64> {
        // the sign of `h'` where past its rounding, turned so that `d` is least at the touch
        let sign = |q: f64, side: Approach| -> Option<bool> {
            let [h, e] = read(q, side)?;
            (h.abs() > e).then_some((h > 0.0) == positive)
        };
        // downhill from the sample, and both ways where it is level there. The sample may be a
        // knot, whose two spans run at speeds of their own: each side is read by its own span
        let before = (at > a).then(|| sign(at, Approach::Below)).flatten();
        let after = (at < b).then(|| sign(at, Approach::Above)).flatten();
        let [a, b] = match [before, after] {
            [Some(true), _] => [a, at],
            [_, Some(false)] => [at, b],
            [Some(false), Some(true)] => return Some(at),
            _ => [a, b],
        };
        // from inside `[a, b]`
        let slope = |q: f64| {
            let side = if q < b {
                Approach::Above
            } else {
                Approach::Below
            };
            sign(q, side)
        };
        if slope(a) != Some(false) {
            return Some(at);
        }
        let Some([lo, hi]) = bracket(&slope, a, b) else {
            return Some(at);
        };
        let mid = 0.5 * (lo + hi);
        let foot = g(mid)?;
        // along the surface, not in height: `d` is flat here
        let here = |q: f64| g(q).map(|x| (x - foot).length() <= res);
        if !(here(lo)? && here(hi)?) {
            // Neighbouring numbers further apart than the resolution: no parameter places the
            // touch, the sample's no more than another.
            if mid <= lo || mid >= hi {
                return None;
            }
            // Within its rounding `h'` is zero over a longer stretch, and nothing read there
            // tells where in it the touch is. The zero of a higher derivative does not: a flat
            // minimum's stands beside the touch as a touch of order 4's stands on it, and the
            // two differ by less than the rounding (t2 1267N).
            return Some(at);
        }
        // an extremum shallower than the sample is not the one the sample stands beside
        let above = if positive {
            f(mid)? - f(at)?
        } else {
            f(at)? - f(mid)?
        };
        Some(if above <= REL_SLACK * (1.0 + size) {
            mid
        } else {
            at
        })
    };
    let pieces = cut(curve, p0, p1, &classify)?;
    let pieces = settle(pieces, (p1 - p0) * MIN_SPLIT, &classify)?;
    rulings(&pieces, [p0, p1], &f, w, &crossing, &touch, &tangent_at)
}

/// The rulings of `found`, each with the run it was read from, where one stands for all the run
/// may hold: against a plane, the places of the run not proved off it, every height widened by `close`,
/// lie within the tolerance of the ruling. `None` where they are not proved to (PF7402): a run
/// within the tolerance may be a dip whose two crossings are farther apart than that, or one arm of a
/// section that opens along the sweep. Against a cylinder the runs are read as before.
// perf: up to some hundred heights to twice the precision for a contact with a plane.
fn one_each(
    curve: &NurbsCurve<3>,
    shift: Vec3,
    other: Other<'_>,
    mut found: Vec<Ruling>,
    close: f64,
    tol: f64,
) -> Option<Vec<Ruling>> {
    if let Other::Plane(k) = other
        && !found.is_empty()
    {
        let f = k.frame();
        let fine = Fine::new(curve, f.origin() - shift, *f.z())?;
        for r in &mut found {
            one_meeting(curve, &fine, r, close, tol).then_some(())?;
            r.passes = None;
        }
    }
    Some(found)
}

/// Whether all of the run of `r` not proved off the plane is within `tol` of its ruling.
fn one_meeting(curve: &NurbsCurve<3>, fine: &Fine<'_>, r: &Ruling, close: f64, tol: f64) -> bool {
    let mut open = vec![r.run];
    for _ in 0..MEETING_HALVINGS {
        open.retain(|&x| fine.over(x).is_none_or(|h| h.mig() <= close));
        let (Some([a, _]), Some([_, b])) = (open.first(), open.last()) else {
            return true;
        };
        // the hull of the profile over all that is left, from the ruling
        let hull = Extent1d::new(a.min(r.at), b.max(r.at)).and_then(|e| curve.trimmed(e).ok());
        let near = hull.is_some_and(|c| {
            let at = curve.point(r.at, Approach::Above);
            at.is_ok_and(|at| {
                c.points()
                    .iter()
                    .all(|&q| one_place((pt(q) - pt(at)).length(), tol))
            })
        });
        if near {
            return true;
        }
        if open.len() > MEETING_PIECES {
            return false;
        }
        open = open
            .into_iter()
            .flat_map(|[a, b]| {
                let m = 0.5 * (a + b);
                [[a, m], [m, b]]
            })
            .collect();
    }
    false
}

/// The window `[p0, p1]` cut at the profile's knots and halved until `classify` decides
/// each piece; `None` past [`MAX_PIECES`] or [`MIN_SPLIT`], or where `classify` fails.
fn cut(
    profile: &NurbsCurve<3>,
    p0: f64,
    p1: f64,
    classify: &dyn Fn(f64, f64) -> Option<Option<Class>>,
) -> Option<Vec<([f64; 2], Class)>> {
    let mut cuts = vec![p0];
    cuts.extend(
        profile
            .knots()
            .iter()
            .copied()
            .filter(|&k| k > p0 && k < p1),
    );
    cuts.push(p1);
    cuts.dedup();
    let todo: Vec<[f64; 2]> = cuts
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] => Some([a, b]),
            _ => None,
        })
        .collect();
    decide(todo, (p1 - p0) * MIN_SPLIT, 0, classify)
}

/// The windows `spans` (in order) halved until `classify` decides each piece; `None` where
/// the pieces, with `others` more, pass [`MAX_PIECES`], one is no wider than `narrowest`
/// undecided, or `classify` fails.
fn decide(
    spans: Vec<[f64; 2]>,
    narrowest: f64,
    others: usize,
    classify: &dyn Fn(f64, f64) -> Option<Option<Class>>,
) -> Option<Vec<([f64; 2], Class)>> {
    let mut todo = spans;
    todo.reverse();
    let mut out = Vec::new();
    while let Some([a, b]) = todo.pop() {
        if others + out.len() + todo.len() >= MAX_PIECES {
            return None;
        }
        if let Some(class) = classify(a, b)? {
            out.push(([a, b], class));
            continue;
        }
        if b - a <= narrowest {
            return None;
        }
        let m = 0.5 * (a + b);
        todo.push([m, b]);
        todo.push([a, m]);
    }
    Some(out)
}

/// Whether a piece is clear within the tolerance (past half of it only).
fn near(c: Class) -> bool {
    matches!(c, Class::Clear { near: true, .. })
}

/// The pieces with each run of near pieces that touches no band (module docs) halved where
/// a piece of it is loose, until every such run holds only pieces whose enclosures are
/// within half the tolerance (row PF2049: the cylinder's lower bound is loose on a wide
/// piece, which stood near though it lies past the tolerance). `None` past [`MAX_PIECES`] or
/// `narrowest`, as [`cut`].
fn settle(
    mut pieces: Vec<([f64; 2], Class)>,
    narrowest: f64,
    classify: &dyn Fn(f64, f64) -> Option<Option<Class>>,
) -> Option<Vec<([f64; 2], Class)>> {
    let band = |p: &[([f64; 2], Class)], j: Option<usize>| {
        j.and_then(|j| p.get(j))
            .is_some_and(|(_, c)| *c == Class::Band)
    };
    loop {
        let mut loose = None;
        let mut i = 0;
        while let Some((_, class)) = pieces.get(i) {
            if !near(*class) {
                i += 1;
                continue;
            }
            let start = i;
            while pieces.get(i).is_some_and(|(_, c)| near(*c)) {
                i += 1;
            }
            if !band(&pieces, start.checked_sub(1)) && !band(&pieces, Some(i)) {
                loose = (start..i).find(|&k| {
                    pieces
                        .get(k)
                        .is_some_and(|(_, c)| matches!(c, Class::Clear { loose: true, .. }))
                });
                if loose.is_some() {
                    break;
                }
            }
        }
        let Some(k) = loose else {
            return Some(pieces);
        };
        let [a, b] = pieces.get(k)?.0;
        if b - a <= narrowest {
            return None;
        }
        let m = 0.5 * (a + b);
        let halves = decide(vec![[a, m], [m, b]], narrowest, pieces.len() - 1, classify)?;
        pieces.splice(k..=k, halves);
    }
}

/// The rulings the classified pieces meet the other surface along (module docs): each
/// run of band pieces read by its neighbours. `None` where the pair falls through.
fn rulings(
    pieces: &[([f64; 2], Class)],
    [p0, p1]: [f64; 2],
    f: &dyn Fn(f64) -> Option<f64>,
    w: f64,
    crossing_at: &dyn Fn(f64, f64) -> Option<(f64, Contact)>,
    touch_at: &dyn Fn([f64; 3], bool) -> Option<f64>,
    tangent_at: &dyn Fn(f64) -> Option<bool>,
) -> Option<Vec<Ruling>> {
    let side = |i: Option<usize>| match i.and_then(|i| pieces.get(i)) {
        Some((_, Class::Clear { positive, .. })) => Some(*positive),
        _ => None,
    };
    // A near piece must touch the band through near pieces.
    let mut i = 0;
    while let Some((_, class)) = pieces.get(i) {
        if near(*class) {
            let start = i;
            while pieces.get(i).is_some_and(|(_, c)| near(*c)) {
                i += 1;
            }
            let banded = |j: Option<usize>| {
                j.and_then(|j| pieces.get(j))
                    .is_some_and(|(_, c)| *c == Class::Band)
            };
            if !banded(start.checked_sub(1)) && !banded(Some(i)) {
                return None;
            }
        } else {
            i += 1;
        }
    }
    let mut out = Vec::new();
    let mut i = 0;
    while let Some((_, class)) = pieces.get(i) {
        if *class != Class::Band {
            i += 1;
            continue;
        }
        let start = i;
        while pieces.get(i).is_some_and(|(_, c)| *c == Class::Band) {
            i += 1;
        }
        let a = pieces.get(start)?.0[0];
        let b = pieces.get(i - 1)?.0[1];
        let (left, right) = (side(start.checked_sub(1)), side(Some(i)));
        let clearly = |v: f64| f(v).filter(|d| d.abs() > w).map(|d| d > 0.0);
        let (crossing, at_end) = match (left, right) {
            (Some(l), Some(r)) => ((l != r).then_some((a, b)), false),
            (Some(l), None) if b == p1 => ((clearly(b) == Some(!l)).then_some((a, b)), true),
            (None, Some(r)) if a == p0 => ((clearly(a) == Some(!r)).then_some((a, b)), true),
            _ => return None,
        };
        let run = [a, b];
        let mut passes = None;
        let (at, contact) = if let Some((a, b)) = crossing {
            crossing_at(a, b)?
        } else {
            // Clear of one side at both its ends, on the other between them.
            let band = pieces.get(start..i)?;
            if let (Some(from), Some(to)) = (clearly(a), clearly(b))
                && from == to
            {
                let m = farthest(band, f, !from)?;
                if clearly(m) == Some(!from) {
                    passes = Some([crossing_at(a, m)?, crossing_at(m, b)?]);
                }
            }
            // Every point of the run is a contact within the tolerance; the ruling is placed
            // at the touch, the extremum of `d` beside the deepest of the run's samples.
            let positive = left.or(right)?;
            let q = touch_at(deepest(band, f, positive)?, positive)?;
            // A run at the window's end the surfaces cross at with their normals apart (past
            // the tangent angle, read from inside the window) is a crossing there, on the end
            // (row `PF5879`: an offset cubic starting square to the floor's offset, met at its
            // first ruling); one whose normals stand within it is the tangent ruling (#18166).
            if at_end && !tangent_at(q)? {
                (q, Contact::Transversal)
            } else {
                (q, Contact::Tangent)
            }
        };
        out.push(Ruling {
            at,
            contact,
            run,
            passes,
        });
    }
    Some(out)
}

/// The root of `f` in `[a, b]`, where its signs at the ends differ: bisection.
fn root(f: &dyn Fn(f64) -> Option<f64>, mut a: f64, mut b: f64) -> Option<f64> {
    let mut fa = f(a)?;
    for _ in 0..BISECTIONS {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        let fm = f(m)?;
        if fm == 0.0 {
            return Some(m);
        }
        if (fm > 0.0) == (fa > 0.0) {
            (a, fa) = (m, fm);
        } else {
            b = m;
        }
    }
    Some(0.5 * (a + b))
}

/// The part of `[a, b]` a zero lies in for certain: `sign` reads a side only where the
/// function is past its rounding, and the two ends returned are read so, one each way. `None`
/// where `a` and `b` are not.
fn bracket(sign: &dyn Fn(f64) -> Option<bool>, mut a: f64, mut b: f64) -> Option<[f64; 2]> {
    let from = sign(a)?;
    if sign(b)? == from {
        return None;
    }
    // Both ends close in until a point has no sign; from there each comes up to it alone.
    let mut level = None;
    for _ in 0..BISECTIONS {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        match sign(m) {
            Some(x) if x == from => a = m,
            Some(_) => b = m,
            None => {
                level = Some(m);
                break;
            }
        }
    }
    let Some(level) = level else {
        return Some([a, b]);
    };
    let up_to = |mut end: f64, is: bool| {
        let mut near = level;
        for _ in 0..BISECTIONS {
            let m = 0.5 * (end + near);
            if m == end || m == near {
                break;
            }
            if sign(m) == Some(is) {
                end = m;
            } else {
                near = m;
            }
        }
        end
    };
    Some([up_to(a, from), up_to(b, !from)])
}

/// The point of the run's piece ends and middles where `f` is deepest, the least where the
/// surfaces part on the side `positive` and else the greatest, between the points either side of
/// it (itself at an end of the run).
fn deepest(
    run: &[([f64; 2], Class)],
    f: &dyn Fn(f64) -> Option<f64>,
    positive: bool,
) -> Option<[f64; 3]> {
    let mut at: Vec<f64> = Vec::with_capacity(2 * run.len() + 1);
    at.extend(run.first().map(|([a, _], _)| *a));
    for ([a, b], _) in run {
        at.extend([0.5 * (a + b), *b]);
    }
    let mut best: Option<(usize, f64)> = None;
    for (i, &p) in at.iter().enumerate() {
        let d = if positive { f(p)? } else { -f(p)? };
        if best.is_none_or(|(_, bd)| d < bd) {
            best = Some((i, d));
        }
    }
    let (i, _) = best?;
    let p = *at.get(i)?;
    let beside = |k: Option<usize>| k.and_then(|k| at.get(k)).copied().unwrap_or(p);
    Some([beside(i.checked_sub(1)), p, beside(i.checked_add(1))])
}

/// Where `f` is farthest to one side over the run: from the farthest of its piece ends and
/// middles, narrowed between that one's neighbours. A dip that starts and ends between two of them
/// is found where `f` turns once there, as beside a tangent ruling it does. That is not proved
/// (PF8379): where a dip is missed the tangent ruling stands, and an `Empty` that rests on it is a
/// sampled answer, no proof that the faces do not meet.
fn farthest(
    run: &[([f64; 2], Class)],
    f: &dyn Fn(f64) -> Option<f64>,
    positive: bool,
) -> Option<f64> {
    let up = |p: f64| f(p).map(|d| if positive { d } else { -d });
    let mut at = Vec::with_capacity(2 * run.len() + 1);
    at.extend(run.first().map(|&([a, _], _)| a));
    for &([a, b], _) in run {
        at.extend([0.5 * (a + b), b]);
    }
    let mut best: Option<(usize, f64, f64)> = None;
    for (i, &p) in at.iter().enumerate() {
        let d = up(p)?;
        if best.is_none_or(|(_, _, bd)| d > bd) {
            best = Some((i, p, d));
        }
    }
    let (i, at_best, _) = best?;
    let beside = |j: Option<usize>| j.and_then(|j| at.get(j)).copied().unwrap_or(at_best);
    let (mut a, mut b) = (beside(i.checked_sub(1)), beside(i.checked_add(1)));
    for _ in 0..BISECTIONS {
        let (x, y) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
        if !(a < x && x < y && y < b) {
            break;
        }
        if up(x)? < up(y)? {
            a = x;
        } else {
            b = y;
        }
    }
    Some(0.5 * (a + b))
}

pub(super) mod pair;
pub(super) use pair::{pair, profile_poles};

#[cfg(test)]
mod tests;
