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
//!
//! **Fitted and proved.** The curve is a C1 spline of cubics as [`super::crossing`]'s, each halved
//! until it turns no more than [`TURN`] and is proved within the goal of both tubes. Along a cubic
//!
//! `F = (x^2 + y^2 + w^2 + M^2 - r^2)^2 - 4 M^2 (x^2 + y^2)`, about the torus's centre,
//!
//! is of degree 12, bounded by its Bernstein coefficients, and is
//! `((rho - M)^2 + w^2 - r^2) ((rho + M)^2 + w^2 - r^2)`. The first factor is
//! `(t - r) (t + r)`, `t` the distance from the centre circle, so the point stands
//! `|t - r| <= |F| / (r ((rho + M)^2 - r^2))` off the tube. That distance is all that is proved
//! ([`on_surfaces`](super::IntersectionCurve::on_surfaces)): beside a touch the section of tubes a
//! rounding apart stands farther off.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface, Torus};

use super::clip::{Axes, Clip, Part};
use super::crossing::{
    Cubic, Place, ROUND, Run, TURN, clipped, hermite, norm, sub, times, written,
};
use super::{Intersection, IntersectionCurve};

/// The deepest halving of a quarter turn of `s`.
const DEPTH: u32 = 24;

/// The share of the tolerance the curve may stand off either tube.
const SHARE: f64 = 1.0 / 64.0;

/// The share of the goal the cubics are first proved within, so that one a clip cuts to a stub and
/// joins to its neighbour still is ([`Run::joined`]).
const FIRST: f64 = 0.98;

/// `a` over `ae` against `b` over `be` where they are two such tori within `tol` (module docs),
/// clipped to both extents. `None` for any other pair, for tubes that differ in radius or height
/// by more than a rounding, that overlap by no more than the tolerance or whose circles nearly
/// touch from inside, and for extents that reach inside a centre circle.
// perf: a few products for every pair of tori; the spline's proof where it answers, in place of
// the general method's trace.
pub(super) fn section(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
        return None;
    };
    let pair = Pair::of(ta, tb, tol)?;
    // A point past the outside by the angle `lean` lies on the other curve of the module docs,
    // no farther than half the tolerance from where the circles cross.
    let lean = 0.5 * tol * pair.parting() / pair.r;
    let (fa, fb) = (pair.angles(ta, ae, lean)?, pair.angles(tb, be, lean)?);
    let f = [fa[0].max(fb[0]), fa[1].min(fb[1])];
    if (f[1] - f[0]) * pair.r <= tol {
        return None;
    }
    let clip = Clip::new(Part::of(a, ae)?, Part::of(b, be)?, tol);
    let (goal, sides) = (SHARE * tol, clip.sides());
    let mut curves: Vec<IntersectionCurve> = Vec::new();
    for (s, closed) in pair.stretches(f, tol) {
        let run = pair.trace(s, closed, FIRST * goal)?;
        for mut kept in clipped(&run, &clip, &sides, tol)? {
            kept.joined(goal, |q| pair.proved(q), |p| pair.space(p))?;
            if kept.length() > tol {
                let mut curve = written(&kept, &clip, goal, widest(&kept))?;
                curve.on_surfaces = Some(Length::from_mm(goal));
                curves.push(curve);
            }
        }
    }
    Some(Closed::Solved(Intersection::pieces(curves, Vec::new())))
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
}

impl Pair {
    fn of(ta: &Torus, tb: &Torus, tol: f64) -> Option<Self> {
        let (xa, xb) = (
            Axes::new(ta.frame(), ta.sense()),
            Axes::new(tb.frame(), tb.sense()),
        );
        let (ma, mb, r) = (ta.major().mm(), tb.major().mm(), ta.minor().mm());
        let between = xb.o - xa.o;
        let z = xa.z;
        let lift = between.dot(z);
        let flat = between - z * lift;
        let d = flat.length();
        let size = xa.o.to_vec().length() + xb.o.to_vec().length() + ma + mb + r;
        let rounding = ROUND * size;
        let apart = lift.abs() + z.cross(xb.z).length() * (mb + r) + (tb.minor().mm() - r).abs();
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
        // A torus's own angle runs up its frame's `z`, whatever its sense.
        let [_, _, up] = self.axes;
        let [v0, v1] = if t.frame().z().as_vec().dot(up) < 0.0 {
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
        let [ma, mb] = self.major;
        fmath::acos((0.5 * (self.d - ma - mb) / self.r).clamp(-1.0, 1.0))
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

    /// The cubics from `s[0]` to `s[1]`, each within `goal`; the last ends where the first starts
    /// where `closed`.
    fn trace(&self, [s0, s1]: [f64; 2], closed: bool, goal: f64) -> Option<Run> {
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
            self.fit(from, (s, to), goal, 0, &mut cubics)?;
            from = (s, to);
        }
        Some(Run { cubics, closed })
    }

    /// The cubics between two places, halved until each is proved within `goal`, onto `cubics`.
    fn fit(
        &self,
        (s0, from): (f64, Place),
        (s1, to): (f64, Place),
        goal: f64,
        depth: u32,
        cubics: &mut Vec<Cubic>,
    ) -> Option<()> {
        if norm(sub(to.d, from.d)) <= TURN
            && let Some((q, length)) = hermite(&from, &to)
            && self.proved(&q).is_some_and(|off| off <= goal)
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
        self.fit((s0, from), mid, goal, depth + 1, cubics)?;
        self.fit(mid, (s1, to), goal, depth + 1, cubics)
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
        let square = |c: [f64; 4]| times(&c, &c);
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
        let raised = times(&flat, &[1.0; 7]);
        let most = times(&whole, &whole)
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
