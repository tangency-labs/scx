// Written for solidcorex. Apache-2.0.
//! Two ring tori of one tube radius on parallel axes, their centres level, each read on the
//! outside of its centre circle (issue #636): the top edges of two posts rounded alike, where the
//! posts have a part in common. [`section`] answers them from circles that cross to circles that
//! stand apart, the touch between them included. There the tubes are one tangent circle's width of
//! each other all along the meridian through the touch, and the general method finds no end of it.
//!
//! # The closed form
//!
//! Let the centre circles have the radii `M_0` and `M_1`, their centres `D` apart, the tubes the
//! radius `r`. In the plane of the circles let `rho_i` be a point's distance from centre `i`, and
//! `w` its height over the plane. It is on tube `i` where `(rho_i - M_i)^2 + w^2 = r^2`, so on both
//! where `rho_0 - M_0 = +-(rho_1 - M_1)`. On the outside of both circles neither is negative, and
//! the two are one `d`, `0 <= d <= r`, `w = +-sqrt(r^2 - d^2)`. The other sign leaves `d = 0`, a
//! point of these. (Inside one circle and outside the other it is an ellipse, or the meridian
//! [`super::bend`] answers.)
//!
//! `rho_0 - rho_1 = M_0 - M_1` is one branch of a hyperbola about both centres. With `x` from its
//! middle towards the second centre, `y` across, `a = (M_0 - M_1) / 2`, `b^2 = D^2 / 4 - a^2` and
//! `C = sqrt(1 + y^2 / b^2)`,
//!
//! `x = a C`, `d = (D C - M_0 - M_1) / 2`.
//!
//! The tubes' outsides end where `d = r`, at `C_r = (M_0 + M_1 + 2 r) / D` and
//! `y_r = b sqrt(C_r^2 - 1)`. With `y = y_r sin s` and `q = C_r^2 - 1`
//!
//! `w = cos s sqrt(q D (r + d) / (2 (C_r + C)))`
//!
//! is smooth in `s` through the outside (`cos s = 0`) and through the middle (`s = 0`), and
//! nothing in it cancels where `d` is near `r`: one turn of `s` is the whole section where the
//! circles stand apart, and where they touch or cross, the part from `d = 0` out.
//!
//! **What the extents hold.** Both tubes have the angle `f` there, `d = r cos f`, `w = r sin f`, so
//! their two ranges of it are one range, and its ends give those of `s`. Where the range ends within
//! the tolerance of the middle `s = 0` the two sides are one curve through it: the extents hold a
//! point that near past their sides, and two circles that cross by so little touch
//! ([`super`]'s depth rule).
//! Where a side of the one meets a side of the other on the section and no part of it lies beside
//! in both, that place is an isolated point, as [`Clip::clip`] has it for the other closed forms.
//!
//! **Fitted and proved.** The curve is a C1 spline of cubics as [`super::crossing`]'s, each halved
//! until it turns no more than [`TURN`] and is proved within the goal of both tubes. Along a cubic
//!
//! `F = (x^2 + y^2 + w^2 + M^2 - r^2)^2 - 4 M^2 (x^2 + y^2)`, about the torus's centre,
//!
//! is of degree 12, bounded by its Bernstein coefficients, and is
//! `((rho - M)^2 + w^2 - r^2) ((rho + M)^2 + w^2 - r^2)`. The first factor is
//! `(t - r) (t + r)`, `t` the distance from the centre circle, so the point stands
//! `|t - r| <= |F| / (r ((rho + M)^2 - r^2))` off the tube. That distance is what the curve states
//! ([`on_surfaces`](super::IntersectionCurve::on_surfaces)).
//!
//! **What the extents keep.** Near both tubes is not near the section: at the angle `f` a tube
//! `e` higher, or wider by `e`, moves the section by about `e / cos f`, and at the tops by the root
//! of `2 r e`: 1.7e-4 for a lift of 1.5e-8 on a tube of radius 1. A narrow extent then holds
//! a part of the section that the level curve never enters. So the way between the curve written and
//! the section of the tubes as stored is bounded ([`Pair::sway`]), their own lift, tilt and radii
//! read exactly, and the curve is cut by both extents that much wider and that much
//! narrower too: all three must keep the same pieces, their ends within the tolerance. The section
//! is then in as many pieces, each beside its own. Any other pair is the general method's.
//!
//! *The middle.* Where the circles touch or nearly do, `d` turns at the middle `s = 0`, at
//! `d_m = (D - M_0 - M_1) / 2`. Of tubes `e` from alike and level the section is not there where `d`
//! is under about half the root of `2 r e`: it has turned back over a top, out of the outside, and
//! two pieces end up to the root of a length apart (2.6e-3 for `e = 2^-42`, radii 10 and 1). Each
//! cut above joins the sides there, as the angle still ends within the tolerance. So of tubes not
//! exactly alike and level the middle is answered only where `d_m` is twice that root and the
//! extents hold it plainly; the rest of them are declined before anything is fitted
//! ([`Pair::breaks`]). Where `d_m` is under that either way and both extents hold the whole gap
//! between the two pieces with room, round the circles and over the tubes, the general method is not
//! asked either, but answers at once that the touch is not resolved ([`undecided`]): it halved the
//! gap there for a minute to say so. An extent that ends in the gap, or beside it, holds nothing there or
//! one piece, which the general method tells.
//!
//! *The bound.* A point of the stored section is on the first tube, `d_0` past its circle, and `d_1`
//! past the second's, `|d_0^2 - d_1^2| <= 2 r e + e^2`, so `|d_0 - d_1|` is no more than the root of
//! that. A step along the hyperbola's normal changes `rho_0 - rho_1` at the rate `2 S`,
//! `S = b / sqrt(rho_0 rho_1)` the sine of half the angle between the directions to the centres: near
//! the tops that step and the height's own change are the way. Elsewhere it is `e` over the sine
//! of the angle between the normals, `2 z sqrt(1 - z^2)`, `z = S cos f`. Both grow or fall one way
//! between two quarter turns, so a cubic's ends bound them. The cubic itself stands off
//! both tubes by what is proved, and off the hyperbola by `|x - a C|`, which the coefficients of
//! `x^2 - a^2 (1 + y^2 / b^2)` bound.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::binomial::bernstein_product;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface, Torus};

use super::clip::{Axes, Clip, FULL_TURN, Part};
use super::crossing::{Cubic, Place, ROUND, Run, TURN, clipped, hermite, norm, sub, written};
use super::{Contact, Intersection, IntersectionCurve, IntersectionPoint};

/// The deepest halving of a quarter turn of `s`.
const DEPTH: u32 = 24;

/// The share of the tolerance the curve may stand off either tube.
const SHARE: f64 = 1.0 / 64.0;

/// The share of the goal the cubics are first proved within, so that one a clip cuts to a stub and
/// joins to its neighbour still is ([`Run::joined`]).
const FIRST: f64 = 0.98;

/// The share of the tolerance a cubic may stray along the tubes from their section.
const STRAY: f64 = 1.0 / 64.0;

/// The room over a bound on the way between the two that a slightly wider extent leaves.
const ROOM: f64 = 1.25;

/// The share of the tolerance the curve may stand off the section of the tubes as stored.
const SWAY: f64 = 0.25;

/// `a` over `ae` against `b` over `be` where they are two such tori within `tol` (module docs),
/// clipped to both extents. `None` for any other pair, for tubes that differ in radius or height
/// by more than a rounding, for a pair whose section the extents may cut another way or that may
/// hold none at its middle (module docs), for tubes that overlap by no more than the tolerance or
/// whose circles nearly touch from inside, and for extents that reach inside a centre circle.
// perf: a few products for every pair of tori; the spline's proof where it answers, in place of
// the general method's trace.
pub(super) fn section(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (pair, f) = Pair::over([a, b], [ae, be], tol)?;
    if pair.breaks(f, tol) {
        return None;
    }
    let parts = (Part::of(a, ae)?, Part::of(b, be)?);
    let clip = Clip::new(parts.0, parts.1, tol);
    let (goal, stray) = (SHARE * tol, STRAY * tol);
    // The runs over tube angles `by` wider.
    let traced = |by: f64| -> Option<Vec<Run>> {
        let f = [f[0] - by / pair.r, f[1] + by / pair.r];
        if f[1] <= f[0] {
            return None;
        }
        let of = |(s, closed)| pair.trace(s, closed, FIRST * goal, stray);
        pair.stretches(f, tol).into_iter().map(of).collect()
    };
    let cut = |runs: &[Run], clip: &Clip<'_>| -> Option<Kept> {
        let sides = clip.sides();
        let mut kept = Kept::default();
        for run in runs {
            let (parts, lone) = clipped(run, clip, &sides, tol)?;
            kept.points.extend(lone);
            for part in parts {
                // As [`Clip::clip`] has it: a part no longer than the tolerance is a point.
                if part.length() <= tol {
                    kept.points.push(part.cubics.first()?.point(0.5)?);
                } else {
                    kept.runs.push(part);
                }
            }
        }
        Some(kept)
    };
    // The runs end where the level section itself does at the tube angles; the cubics between
    // are cut round the circles.
    let runs = traced(0.0)?;
    let [level, whole] = pair.swayed(&runs)?.map(|by| ROOM * by + pair.rounding);
    if whole.is_nan() || whole > SWAY * tol {
        return None;
    }
    let mut kept = cut(&runs, &clip)?;
    for sign in [1.0, -1.0] {
        let runs = traced(sign * level)?;
        let [l, w] = pair.swayed(&runs)?;
        if !(l <= level && w <= whole) {
            return None;
        }
        let by = sign * whole;
        let clip = Clip::new(parts.0.widened(by), parts.1.widened(by), tol);
        if !kept.alike(&cut(&runs, &clip)?, tol) {
            return None;
        }
    }
    let mut curves: Vec<IntersectionCurve> = Vec::new();
    for run in &mut kept.runs {
        let proved = |q: &[[f64; 3]; 4]| {
            let off = pair.proved(q)?;
            (pair.sway(q, [pair.bent(q), off], 0.0)? <= stray).then_some(off)
        };
        run.joined(goal, proved, |p| pair.space(p))?;
        let mut curve = written(run, &clip, goal, widest(run))?;
        curve.on_surfaces = Some(Length::from_mm(goal));
        curves.push(curve);
    }
    let lone = |point| IntersectionPoint {
        point,
        contact: Contact::Transversal,
        narrow: false,
    };
    let points = kept.points.into_iter().map(lone).collect();
    Some(Closed::Solved(Intersection::pieces(curves, points)))
}

/// The place where two such tubes not exactly alike and level touch by so little that nothing at the
/// tolerance tells whether they meet there: circles that touch to within twice the root of the
/// module docs, both extents holding the touch and the gap there may be about it, with room
/// ([`Pair::spans`]). The general method halves that gap down to its own limit and is none the wiser.
// perf: a few products for a pair of tori that has no closed form.
pub(super) fn undecided(s: [&Surface; 2], e: [&Extent2d; 2], tol: f64) -> Option<Point3> {
    let (pair, f) = Pair::over(s, e, tol)?;
    if !pair.breaks(f, tol) || pair.past().abs() >= pair.clear() {
        return None;
    }
    let up = pair.spans(s, e, f)?;
    let [x, y, z] = pair.space([pair.a, 0.0, up * pair.r]);
    Some(Point3::new(x, y, z))
}

/// What both extents hold of the section: its pieces, and the lone places on it.
#[derive(Default)]
struct Kept {
    runs: Vec<Run>,
    points: Vec<Point3>,
}

impl Kept {
    /// Whether the two hold the same but for the pieces' ends and the places, each within `tol` of
    /// its own.
    fn alike(&self, two: &Self, tol: f64) -> bool {
        let ends = |r: &Run| Some([r.cubics.first()?.ends[0].p, r.cubics.last()?.ends[1].p]);
        let beside = |a: &Run, b: &Run| {
            let (Some(p), Some(q)) = (ends(a), ends(b)) else {
                return false;
            };
            a.closed == b.closed
                && (a.closed || p.iter().zip(&q).all(|(p, q)| norm(sub(*p, *q)) <= tol))
        };
        self.runs.len() == two.runs.len()
            && self.runs.iter().zip(&two.runs).all(|(a, b)| beside(a, b))
            && self.points.len() == two.points.len()
            && (self.points.iter().zip(&two.points)).all(|(p, q)| p.distance(*q) <= tol)
    }
}

/// The two tubes in the axes of the module docs.
struct Pair {
    /// The middle between the centres.
    o: Point3,
    /// The unit directions of `x`, `y` and the height.
    axes: [Vec3; 3],
    /// The centre circles' radii, `M_0` and `M_1`.
    major: [f64; 2],
    r: f64,
    /// The centres' distance `D`.
    d: f64,
    a: f64,
    b: f64,
    /// `C_r`, and `q = C_r^2 - 1`, not by the difference.
    end: f64,
    q: f64,
    /// How far a point may be off its place, and the tubes off being alike and level, by rounding.
    rounding: f64,
    /// How far the second tube as stored stands from one like the first and level with it: zero
    /// only where it is one.
    apart: f64,
}

impl Pair {
    /// Two such tubes with the range of the tube angle both extents hold. `None` where they are no
    /// such pair, hold no more than the tolerance, or reach inside a centre circle.
    fn over([a, b]: [&Surface; 2], [ae, be]: [&Extent2d; 2], tol: f64) -> Option<(Self, [f64; 2])> {
        let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
            return None;
        };
        let pair = Self::of(ta, tb, tol)?;
        // A point past the outside by the angle `lean` lies on the other curve of the module docs,
        // no farther than half the tolerance from where the circles cross.
        let lean = 0.5 * tol * pair.parting() / pair.r;
        let (fa, fb) = (pair.angles(ta, ae, lean)?, pair.angles(tb, be, lean)?);
        let f = [fa[0].max(fb[0]), fa[1].min(fb[1])];
        ((f[1] - f[0]) * pair.r > tol).then_some((pair, f))
    }

    fn of(ta: &Torus, tb: &Torus, tol: f64) -> Option<Self> {
        let (xa, xb) = (
            Axes::new(ta.frame(), ta.sense()),
            Axes::new(tb.frame(), tb.sense()),
        );
        let (ma, mb, r) = (ta.major().mm(), tb.major().mm(), ta.minor().mm());
        let between = xb.o - xa.o;
        let z = xa.z;
        let lift = height(xa.o, xb.o, z);
        let flat = between - z * lift;
        let d = flat.length();
        let size = xa.o.to_vec().length() + xb.o.to_vec().length() + ma + mb + r;
        let rounding = ROUND * size;
        // no angle only between two axes that are one, bit for bit
        let tilt = if xb.z == z || xb.z == -z {
            0.0
        } else {
            z.cross(xb.z).length().max(f64::EPSILON)
        };
        let apart = lift.abs() + tilt * (mb + r) + (tb.minor().mm() - r).abs();
        // The tubes' overlap over the line of centres, and the circles' distance from nesting.
        let (over, clear) = (ma + mb + 2.0 * r - d, d - (ma - mb).abs());
        if !(apart <= rounding && over > 2.0 * tol && clear > 2.0 * tol && rounding < SHARE * tol) {
            return None;
        }
        let x = flat * (1.0 / d);
        let rise = over / d;
        Some(Self {
            o: xa.o + x * (0.5 * d),
            axes: [x, z.cross(x), z],
            major: [ma, mb],
            r,
            d,
            a: 0.5 * (ma - mb),
            b: 0.5 * ((d - (ma - mb)) * (d + (ma - mb))).sqrt(),
            end: 1.0 + rise,
            q: rise * (2.0 + rise),
            rounding: rounding + apart,
            apart,
        })
    }

    /// How fast the other curve of the module docs leaves the circles' crossing, as a share of its
    /// length: the sine of half the angle between the directions to the centres. One at a touch.
    fn parting(&self) -> f64 {
        let [ma, mb] = self.major;
        (self.b / (ma * mb).sqrt()).min(1.0)
    }

    /// The range of the tube angle `f` over `t`'s extent `e`, up the pair's own height. `None`
    /// where it reaches past the outside by more than `lean`.
    fn angles(&self, t: &Torus, e: &Extent2d, lean: f64) -> Option<[f64; 2]> {
        let (v0, v1) = (t.to_step(e.min()).y, t.to_step(e.max()).y);
        // A torus's own angle runs up its frame's `z` turned by its sense.
        let [_, _, up] = self.axes;
        let [v0, v1] = if Axes::new(t.frame(), t.sense()).z.dot(up) < 0.0 {
            [-v1, -v0]
        } else {
            [v0, v1]
        };
        let turns = (0.5 * (v0 + v1) / TAU).round() * TAU;
        let f = [v0 - turns, v1 - turns];
        (f[0] >= -FRAC_PI_2 - lean && f[1] <= FRAC_PI_2 + lean).then_some(f)
    }

    /// The tube angle at the middle `s = 0`: past a quarter turn where the circles cross.
    fn middle(&self) -> f64 {
        fmath::acos((self.past() / self.r).clamp(-1.0, 1.0))
    }

    /// The most `|d_0^2 - d_1^2|` comes to on the section of the tubes as stored, as a length.
    fn root(&self) -> f64 {
        (2.0 * self.r * self.apart + self.apart * self.apart).sqrt()
    }

    /// How far both circles are past at the middle, `d_m`: negative where they cross.
    fn past(&self) -> f64 {
        let [ma, mb] = self.major;
        0.5 * (self.d - ma - mb)
    }

    /// How far past both circles the middle is there for certain.
    fn clear(&self) -> f64 {
        2.0 * self.root() + self.rounding
    }

    /// Whether the tube angles `f` may reach the section's middle where the tubes as stored may
    /// have none (module docs). Never of tubes exactly alike and level.
    fn breaks(&self, [low, high]: [f64; 2], tol: f64) -> bool {
        if self.apart == 0.0 {
            return false;
        }
        let (middle, room) = (self.middle(), SWAY * tol / self.r);
        // where [`Self::stretches`] may join the sides, over the widest angles asked
        let near = middle - tol / self.r - room;
        let there = self.past() >= self.clear();
        [high, -low]
            .into_iter()
            .any(|f| f >= near && !(there && f >= middle + room))
    }

    /// The side of the tubes, up or down, where both extents hold the whole of the gap there may be
    /// about the middle, with room: as far round the circles as takes the section
    /// [`clear`](Self::clear) past both, twice as far as the gap or more, and the tube angles `f`
    /// from there up to the tops. `None` where one ends short of that.
    fn spans(&self, s: [&Surface; 2], e: [&Extent2d; 2], [low, high]: [f64; 2]) -> Option<f64> {
        let clear = self.clear();
        let deep = fmath::acos((clear / self.r).min(1.0));
        // over the tops to well within the gap's own depth, half a root or so
        let top = |f: f64| self.r * fmath::cos(f.min(FRAC_PI_2)) <= 0.25 * self.root();
        let up = if top(high) && low <= deep {
            1.0
        } else if top(-low) && -high <= deep {
            -1.0
        } else {
            return None;
        };
        // both circles stand `y^2 / (4 M_0) + y^2 / (4 M_1)` farther out beside the middle
        let [ma, mb] = self.major;
        let y = (4.0 * (clear - self.past()).max(0.0) * ma * mb / (ma + mb)).sqrt();
        let [ex, ..] = self.axes;
        let round = |s: &Surface, e: &Extent2d, way: Vec3, m: f64| {
            let Surface::Torus(t) = s else { return false };
            let (u0, u1) = (t.to_step(e.min()).x, t.to_step(e.max()).x);
            let [across, along, _] = Axes::new(t.frame(), t.sense()).local_vec(way);
            let room = y / m;
            // the copy of the middle next above the extent's start
            let on = (fmath::atan2(along, across) - u0).rem_euclid(TAU);
            u1 - u0 >= FULL_TURN || (on >= room && on <= u1 - u0 - room)
        };
        let both = round(s[0], e[0], ex, ma) && round(s[1], e[1], -ex, mb);
        both.then_some(up)
    }

    /// `s` in `[0, pi]` at the tube angle `f` on the side `y >= 0`.
    fn turn(&self, f: f64) -> f64 {
        let [ma, mb] = self.major;
        let out = 2.0 * self.r * fmath::cos(f);
        let above = ((ma + mb - self.d) + out) / self.d;
        if above.is_nan() || above <= 0.0 {
            return if f > 0.0 { 0.0 } else { PI };
        }
        // `y / b` and `y_r cos s / b`, of which `C_r - C = 4 r sin^2(f / 2) / D`.
        let y = (above * (2.0 + above)).sqrt();
        let across =
            2.0 * fmath::sin(0.5 * f) * (self.r * (self.end + 1.0 + above) / self.d).sqrt();
        fmath::atan2(y, across)
    }

    /// The stretches of `s` over the tube angles `f`, each with whether it is a whole turn.
    fn stretches(&self, [low, high]: [f64; 2], tol: f64) -> Vec<([f64; 2], bool)> {
        let reach = self.middle() - tol / self.r;
        let (over, under) = (high >= reach, low <= -reach);
        let (s0, s1) = (self.turn(high), self.turn(low));
        match (over, under) {
            (true, true) => vec![([0.0, TAU], true)],
            (true, false) => vec![([-s1, s1], false)],
            (false, true) => vec![([s0, TAU - s0], false)],
            (false, false) => vec![([s0, s1], false), ([-s1, -s0], false)],
        }
    }

    /// The section's point at `s` with its unit tangent the way `s` grows.
    fn at(&self, s: f64) -> Option<Place> {
        let [ma, mb] = self.major;
        let (sin, cos) = fmath::sin_cos(s);
        let far = self.b * self.q.sqrt();
        let c = (1.0 + self.q * sin * sin).sqrt();
        let dc = self.q * sin * cos / c;
        let out = self.r + 0.5 * (self.d * c - ma - mb);
        let both = self.end + c;
        let k = (0.5 * self.q * self.d * out / both).sqrt();
        let dk = 0.5 * k * (0.5 * self.d * dc / out - dc / both);
        let t = [self.a * dc, far * cos, cos * dk - sin * k];
        let l = norm(t);
        (l > 0.0 && l.is_finite()).then(|| Place {
            p: [self.a * c, far * sin, cos * k],
            d: t.map(|x| x / l),
        })
    }

    /// The point `p` of the pair's axes in space.
    fn space(&self, [x, y, w]: [f64; 3]) -> [f64; 3] {
        let [ex, ey, ez] = self.axes;
        let p = self.o + ex * x + ey * y + ez * w;
        [p.x, p.y, p.z]
    }

    /// The most the level section over `runs`, and their cubics, stand off the section of the tubes
    /// as stored (module docs).
    fn swayed(&self, runs: &[Run]) -> Option<[f64; 2]> {
        let mut most = [0.0_f64; 2];
        for c in runs.iter().flat_map(|r| &r.cubics) {
            let [from, to] = &c.ends;
            let q = hermite(from, to)?.0;
            let own = [self.bent(&q), self.proved(&q)?];
            for (m, off) in most.iter_mut().zip([[0.0; 2], own]) {
                *m = m.max(self.sway(&q, off, self.apart)?);
            }
        }
        Some(most)
    }

    /// The most the cubic `q`, `bent` off the hyperbola and `off` both tubes at most, stands off the section of the first tube
    /// and one `apart` from the second, twice over for what the first order leaves out.
    fn sway(&self, q: &[[f64; 3]; 4], [bent, off]: [f64; 2], apart: f64) -> Option<f64> {
        let ([ma, mb], r) = (self.major, self.r);
        // a place's rounding moves it by no more than itself, wherever it is
        let off = (off - self.rounding).max(0.0);
        let [p0, .., p3] = *q;
        let root = if apart > 0.0 { self.root() } else { 0.0 };
        let at = |[x, y, w]: [f64; 3]| {
            let (ra, rb) = (
                fmath::hypot(x + 0.5 * self.d, y),
                fmath::hypot(x - 0.5 * self.d, y),
            );
            let d = (0.5 * ((ra - ma) + (rb - mb))).max(0.0);
            let half = self.b / (ra * rb).sqrt();
            // `1 - z^2` as `sin^2 f + cos^2 f (1 - S^2)`.
            let (c, s) = (d / r, w / r);
            let rest = ((ra + rb - self.d) * (ra + rb + self.d) / (4.0 * ra * rb)).max(0.0);
            let across = 2.0 * c * half * (s * s + c * c * rest).sqrt();
            let own = apart + 2.0 * off;
            let plain = if own > 0.0 { 2.0 * own / across } else { 0.0 };
            if d > 0.5 * r {
                return plain;
            }
            plain.min((2.0 * root + 3.0 * own) / half + 4.0 * (bent + off))
        };
        let most = at(p0).max(at(p3));
        most.is_finite().then_some(most)
    }

    /// How far `q` may stand off the hyperbola along `x`.
    fn bent(&self, q: &[[f64; 3]; 4]) -> f64 {
        let (a, b) = (self.a, self.b);
        let most = |v: &mut dyn Iterator<Item = f64>| v.fold(0.0_f64, |m, x| m.max(x.abs()));
        let (xs, ys) = (q.map(|[x, _, _]| x), q.map(|[_, y, _]| y));
        let far = most(&mut ys.into_iter()) / b;
        let either = most(&mut xs.into_iter()) + a.abs() * (1.0 + far * far).sqrt();
        if a == 0.0 || xs.iter().any(|x| x * a <= 0.0) {
            return either;
        }
        let (xx, yy) = (bernstein_product(&xs, &xs), bernstein_product(&ys, &ys));
        let off = xx
            .iter()
            .zip(&yy)
            .map(|(x, y)| x - a * a - y * (a / b) * (a / b));
        // what the squares and their sum round by, which the difference may hide
        let size = most(&mut xx.iter().copied())
            + a * a
            + most(&mut yy.iter().copied()) * (a / b) * (a / b);
        either.min((most(&mut { off }) + ROUND * size) / a.abs())
    }

    /// The cubics from `s[0]` to `s[1]`, each within `goal` of the tubes and `stray` of their section; the last ends where the first starts
    /// where `closed`.
    fn trace(&self, [s0, s1]: [f64; 2], closed: bool, goal: f64, stray: f64) -> Option<Run> {
        // Joints at the quarter turns: the middles and the outsides, where the section mirrors.
        let mut joints = vec![s0];
        joints.extend(
            (-4_i32..=4)
                .map(|k| f64::from(k) * FRAC_PI_2)
                .filter(|s| *s > s0 && *s < s1),
        );
        joints.push(s1);
        let first = self.at(s0)?;
        let mut cubics = Vec::new();
        let mut from = (s0, first);
        for (i, &s) in joints.iter().enumerate().skip(1) {
            let to = if closed && i + 1 == joints.len() {
                first
            } else {
                self.at(s)?
            };
            self.fit(from, (s, to), [goal, stray], 0, &mut cubics)?;
            from = (s, to);
        }
        Some(Run { cubics, closed })
    }

    /// The cubics between two places, halved until each is proved within `goal` and `stray`, onto
    /// `cubics`.
    fn fit(
        &self,
        (s0, from): (f64, Place),
        (s1, to): (f64, Place),
        [goal, stray]: [f64; 2],
        depth: u32,
        cubics: &mut Vec<Cubic>,
    ) -> Option<()> {
        if norm(sub(to.d, from.d)) <= TURN
            && let Some((q, length)) = hermite(&from, &to)
            && let Some(off) = self.proved(&q)
            && off <= goal
            && self
                .sway(&q, [self.bent(&q), off], 0.0)
                .is_some_and(|by| by <= stray)
        {
            cubics.push(Cubic {
                p: q.iter().map(|p| self.space(*p)).collect(),
                ends: [from, to],
                length,
            });
            return Some(());
        }
        if depth >= DEPTH {
            return None;
        }
        let s = 0.5 * (s0 + s1);
        let mid = (s, self.at(s)?);
        self.fit((s0, from), mid, [goal, stray], depth + 1, cubics)?;
        self.fit(mid, (s1, to), [goal, stray], depth + 1, cubics)
    }

    /// How far the cubic `q`, in the pair's axes, may stand off either tube (module docs), its
    /// place in space and the tubes' rounding included.
    fn proved(&self, q: &[[f64; 3]; 4]) -> Option<f64> {
        let [ma, mb] = self.major;
        let off = self
            .off(q, ma, -0.5 * self.d)?
            .max(self.off(q, mb, 0.5 * self.d)?);
        Some(off + self.rounding)
    }

    /// How far `q` may stand off the tube about the circle of radius `m` centred at `x`.
    fn off(&self, q: &[[f64; 3]; 4], m: f64, x: f64) -> Option<f64> {
        let r = self.r;
        let square = |c: [f64; 4]| bernstein_product(&c, &c);
        let (xx, yy, ww) = (
            square(q.map(|[px, _, _]| px - x)),
            square(q.map(|[_, py, _]| py)),
            square(q.map(|[_, _, pw]| pw)),
        );
        let flat: Vec<f64> = xx.iter().zip(&yy).map(|(a, b)| a + b).collect();
        let whole: Vec<f64> = flat
            .iter()
            .zip(&ww)
            .map(|(f, w)| f + w + (m - r) * (m + r))
            .collect();
        let raised = bernstein_product(&flat, &[1.0; 7]);
        let most = bernstein_product(&whole, &whole)
            .iter()
            .zip(&raised)
            .map(|(p, f)| (p - 4.0 * m * m * f).abs())
            .fold(0.0, f64::max);
        let large = whole.iter().fold(0.0_f64, |l, v| l.max(v.abs()));
        // The least `rho`: the hull's least reach along the way to the cubic's first point.
        let [p0, ..] = *q;
        let (hx, hy) = (p0[0] - x, p0[1]);
        let h = fmath::hypot(hx, hy);
        let rho = q
            .iter()
            .map(|p| ((p[0] - x) * hx + p[1] * hy) / h)
            .fold(f64::INFINITY, f64::min);
        let under = r * ((rho + m) * (rho + m) - r * r);
        (rho > 0.0 && under > 0.0).then(|| (most + ROUND * large * large) / under)
    }
}

/// How far `p` stands over `o` along `z`, summed exactly: a rounding of it is the root of itself at
/// the tops.
fn height(o: Point3, p: Point3, z: Vec3) -> f64 {
    let whole = [(p.x, o.x, z.x), (p.y, o.y, z.y), (p.z, o.z, z.z)]
        .into_iter()
        .fold(Expansion::of(0.0), |sum, (p, o, z)| {
            sum.add(&Expansion::difference(p, o).mul(&Expansion::of(z)))
        })
        .enclosure();
    0.5 * (whole.lo + whole.hi)
}

/// The length along `run` at the joint farthest out from the tubes' tops, where the tubes cross
/// most plainly: at the tops of circles that touch their normals are one.
fn widest(run: &Run) -> f64 {
    let height = |p: &Place| {
        let [_, _, w] = p.p;
        w.abs()
    };
    let mut best = (f64::INFINITY, 0.0);
    let mut at = 0.0;
    for c in &run.cubics {
        let [from, to] = &c.ends;
        if height(from) < best.0 {
            best = (height(from), at);
        }
        at += c.length;
        if height(to) < best.0 {
            best = (height(to), at);
        }
    }
    best.1
}

#[cfg(test)]
mod tests;
