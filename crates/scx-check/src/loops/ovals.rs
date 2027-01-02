// Written for solidcorex. Apache-2.0.
//! One circle or ellipse of a flat proved to lie inside another by a gap, by how far the two reach in each direction.
//!
//! With `h(n)` the farthest a shape reaches along the unit direction `n` of the flat, `b` grown by `gap` lies in
//! `a` where `h_a(n) - h_b(n) >= gap` for every `n`, and then no place of `b` is nearer than `gap` to the curve
//! round `a`. The least of it is the distance itself, so a gap that is the resolution to a rounding is told, which
//! pieces of two rims beside each other all the way round never tell. The whole circle or ellipse is read, so of two
//! arcs whose whole curves come nearer nothing is said.
//!
//! A rational quadratic spline is read as the ellipse one of its spans lies on, with the most it is proved to stray
//! from it: where the ellipse is the unit circle, `x^2 + y^2 - w^2` over a span is a quartic, whose Bernstein
//! coefficients are worked out exactly.

use scx_curve::{Curve, CurveError, bezier_controls};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

/// The most ranges of directions read for one shape in another.
const CELLS: u32 = 1024;

/// The ranges the directions are first cut into, an eighth of a turn each.
const EIGHTHS: u32 = 8;

/// A vector of the flat, by its two axes.
type Flat = [Ivl; 2];

/// An ellipse or a circle: its centre, and the squares of its reach as the form `xx c^2 + 2 xy c s + yy s^2`
/// of the direction `(c, s)`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Oval {
    at: Point3,
    form: Form,
    /// A curve along it runs between the ellipse smaller by this part of itself and the one larger by it.
    pub(super) play: f64,
}

/// The coefficients `xx`, `xy` and `yy` of such a form.
#[derive(Clone, Copy, Debug)]
struct Form([Ivl; 3]);

/// What asks for a unit of work before it is done.
type Pay<'p> = &'p mut dyn FnMut(u64) -> Result<(), CurveError>;

fn dot(v: [Ivl; 3], axis: Vec3) -> Ivl {
    let [x, y, z] = v;
    x.mul_ulp(Ivl::from(axis.x))
        .add_ulp(y.mul_ulp(Ivl::from(axis.y)))
        .add_ulp(z.mul_ulp(Ivl::from(axis.z)))
}

/// The vector `v` by the two axes of `f`.
fn flat(v: [Ivl; 3], f: &Frame) -> Flat {
    [f.x(), f.y()].map(|a| dot(v, a.as_vec()))
}

fn exactly(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

/// The vector from `q` to `p` in the flat of `f`.
fn from_to(q: Point3, p: Point3, f: &Frame) -> Flat {
    flat(
        [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(p, q)| Ivl::difference(p, q)),
        f,
    )
}

/// `d` along the direction `(c, s)`.
fn along([x, y]: Flat, [c, s]: Flat) -> Ivl {
    x.mul_ulp(c).add_ulp(y.mul_ulp(s))
}

impl Form {
    /// The form of the curve `p cos t + q sin t` about its centre.
    fn of(p: Flat, q: Flat) -> Self {
        let ([px, py], [qx, qy]) = (p, q);
        Self([
            px.square_ulp().add_ulp(qx.square_ulp()),
            px.mul_ulp(py).add_ulp(qx.mul_ulp(qy)),
            py.square_ulp().add_ulp(qy.square_ulp()),
        ])
    }

    /// The form of the ellipse `by` times as large.
    fn times(self, by: Ivl) -> Self {
        let square = by.square_ulp();
        Self(self.0.map(|x| x.mul_ulp(square)))
    }

    fn less(self, other: Self) -> Self {
        let ([a, b, c], [x, y, z]) = (self.0, other.0);
        Self([a.sub_ulp(x), b.sub_ulp(y), c.sub_ulp(z)])
    }

    fn at(self, [c, s]: Flat) -> Ivl {
        let [xx, xy, yy] = self.0;
        let twice = Ivl::from(2.0).mul_ulp(xy.mul_ulp(c).mul_ulp(s));
        xx.mul_ulp(c.square_ulp())
            .add_ulp(yy.mul_ulp(s.square_ulp()))
            .add_ulp(twice)
    }

    /// Half the rate of [`Self::at`] as the direction turns.
    fn half_rate(self, [c, s]: Flat) -> Ivl {
        let [xx, xy, yy] = self.0;
        let square = c.square_ulp().sub_ulp(s.square_ulp());
        yy.sub_ulp(xx)
            .mul_ulp(c.mul_ulp(s))
            .add_ulp(xy.mul_ulp(square))
    }
}

impl Oval {
    /// The circle or ellipse `curve` is over `over` in the flat of `f`, and the most the curve strays from it past its
    /// play, the two together no more than `most`; `None` for any other curve.
    ///
    /// # Errors
    ///
    /// `pay`'s own, asked for a unit before each span of a spline is read.
    pub(super) fn of(
        curve: &Curve,
        over: Extent1d,
        f: &Frame,
        most: f64,
        pay: Pay<'_>,
    ) -> Result<Option<(Self, f64)>, CurveError> {
        let (on, [a, b]) = match curve {
            Curve::Circle(c) => (c.frame(), [c.radius().mm(); 2]),
            Curve::Ellipse(e) => (e.frame(), [e.semi_x().mm(), e.semi_y().mm()]),
            Curve::Nurbs(n) => {
                return Self::along(n, over, f, most, pay);
            }
            _ => return Ok(None),
        };
        let axis = |v: Vec3, r: f64| flat(exactly(v), f).map(|x| x.mul_ulp(Ivl::from(r)));
        let form = Form::of(axis(on.x().as_vec(), a), axis(on.y().as_vec(), b));
        let at = on.origin();
        let play = 0.0;
        Ok(Some((Self { at, form, play }, 0.0)))
    }

    /// [`Self::of`] a rational quadratic spline: the ellipse is its span's that turns the most.
    fn along(
        n: &NurbsCurve<3>,
        over: Extent1d,
        f: &Frame,
        most: f64,
        pay: Pay<'_>,
    ) -> Result<Option<(Self, f64)>, CurveError> {
        let (Some(weights), 2) = (n.weights(), n.degree()) else {
            return Ok(None);
        };
        let knots = n.knots();
        let spans = knots.partition_point(|&k| k <= over.min()).max(3) - 1
            ..knots
                .partition_point(|&k| k < over.max())
                .min(weights.len());
        // Two knots at one place.
        let none = |s: usize| knots.get(s) >= knots.get(s + 1);
        let (mut best, mut least) = (None, 1.0);
        for s in spans.clone() {
            pay(1)?;
            let Some(&[x, y, z]) = n.points().get(s) else {
                return Ok(None);
            };
            if none(s) {
                continue;
            }
            let held = controls(n, s, [x, y, z]);
            let Some(one) = held.and_then(|h| Conic::of(&h, f)) else {
                return Ok(None);
            };
            if one.bulge < least {
                least = one.bulge;
                best = Some((one, Point3::new(x, y, z)));
            }
        }
        let Some((one, near)) = best else {
            return Ok(None);
        };
        let [x, y] = one.centre;
        let at = near + f.x().as_vec() * x + f.y().as_vec() * y;
        let (long, mut play, mut off) = (one.long(), 0.0_f64, 0.0_f64);
        for s in spans {
            pay(1)?;
            if none(s) {
                continue;
            }
            let held = controls(n, s, [at.x, at.y, at.z]);
            let Some([part, more]) = held.and_then(|h| one.stray(&h, long, f)) else {
                return Ok(None);
            };
            (play, off) = (play.max(part), off.max(more));
            // Asked this way round, a NaN is not near.
            let near = Ivl::from(play).mul_ulp(long).add_ulp(Ivl::from(off)).hi <= most;
            if !near {
                return Ok(None);
            }
        }
        let [p, q] = one.axes.map(|v| v.map(Ivl::from));
        let form = Form::of(p, q);
        Ok(Some((Self { at, form, play }, off)))
    }

    /// How far it reaches from its centre along the direction `n`.
    fn reach(&self, n: Flat) -> Ivl {
        let square = self.form.at(n);
        Ivl::new(square.lo.max(0.0), square.hi.max(0.0)).sqrt_ulp()
    }

    /// The rate of [`Self::reach`].
    fn rate(&self, n: Flat, reach: Ivl) -> Ivl {
        self.form.half_rate(n).div_ulp(reach)
    }
}

/// The ellipse of a span, about the flat's axes: its centre from where the span's points are read, two half axes that
/// need not be square to each other, and how far the span bulges, from 0 for half a turn to 1 for a parabola.
struct Conic {
    centre: [f64; 2],
    axes: [[f64; 2]; 2],
    bulge: f64,
}

impl Conic {
    /// Of the points `P0`, `P1`, `P2` and weights of a span, with `k^2 = w1^2 / (w0 w2)`: the centre is
    /// `(P0 + P2 - 2 k^2 P1) / (2 - 2 k^2)`, one half axis runs along the chord and is the chord's half over
    /// `sqrt(1 - k^2)`, the other runs to the shoulder `(P0 + P2 + 2 k P1) / (2 + 2 k)`. A guess, in doubles, which
    /// [`Self::stray`] proves. `None` for a span of no ellipse.
    fn of(held: &[([Ivl; 3], Ivl)], f: &Frame) -> Option<Self> {
        let &[p0, p1, p2] = held else { return None };
        let [w0, w1, w2] = [p0, p1, p2].map(|(_, w)| w.mid());
        let at = |(h, w): ([Ivl; 3], Ivl)| flat(h, f).map(|x| x.mid() / w.mid());
        let [[ax, ay], [bx, by], [cx, cy]] = [p0, p1, p2].map(at);
        let square = w1 * w1 / (w0 * w2);
        if !(w0 > 0.0 && w1 > 0.0 && w2 > 0.0 && square < 1.0) {
            return None;
        }
        let (k, left) = (square.sqrt(), 1.0 - square);
        let centre = |a: f64, b: f64, c: f64| (a + c - 2.0 * square * b) / (2.0 * left);
        let centre = [centre(ax, bx, cx), centre(ay, by, cy)];
        let [ox, oy] = centre;
        let half = 2.0 * left.sqrt();
        let top = |a: f64, b: f64, c: f64| (a + c + 2.0 * k * b) / (2.0 + 2.0 * k);
        let axes = [
            [(cx - ax) / half, (cy - ay) / half],
            [top(ax, bx, cx) - ox, top(ay, by, cy) - oy],
        ];
        let all = [ox, oy, square]
            .into_iter()
            .chain(axes.into_iter().flatten());
        all.into_iter().all(f64::is_finite).then_some(Self {
            centre,
            axes,
            bulge: square,
        })
    }

    /// The longer half axis: no place of the ellipse is farther from its centre.
    fn long(&self) -> Ivl {
        let [[px, py], [qx, qy]] = self.axes.map(|v| v.map(Ivl::from));
        let both = px
            .square_ulp()
            .add_ulp(py.square_ulp())
            .add_ulp(qx.square_ulp())
            .add_ulp(qy.square_ulp());
        let twice = px
            .mul_ulp(qy)
            .sub_ulp(py.mul_ulp(qx))
            .mul_ulp(Ivl::from(2.0));
        let apart = both.square_ulp().sub_ulp(twice.square_ulp()).hi.max(0.0);
        both.add_ulp(Ivl::from(apart).sqrt_ulp())
            .div_ulp(Ivl::from(2.0))
            .sqrt_ulp()
    }

    /// The most a span, its points read from the centre, stands off the ellipse, whose longer half axis is `long`: as
    /// a part of the ellipse's own size there, and the rounding of its points past that. `None` where that isn't told.
    fn stray(&self, held: &[([Ivl; 3], Ivl)], long: Ivl, f: &Frame) -> Option<[f64; 2]> {
        let (one, two) = (Ivl::from(1.0), Ivl::from(2.0));
        let [[px, py], [qx, qy]] = self.axes.map(|v| v.map(Expansion::of));
        let det = px.mul(&qy).sub(&py.mul(&qx));
        // The span of the middles of what is held, where the ellipse is the unit circle, its weights times `det`; and
        // how far the held points and weights are off those.
        let (mut slack, mut least) = (Ivl::from(0.0), f64::INFINITY);
        let mut points = Vec::with_capacity(3);
        for &(h, w) in held {
            let [x, y] = flat(h, f);
            let off = |v: Ivl| Ivl::from(v.sub_ulp(Ivl::from(v.mid())).mag());
            let here = off(x).add_ulp(off(y));
            // No place is read more than twice as far out as the ellipse's (`e` below).
            let here = here.add_ulp(off(w).mul_ulp(two).mul_ulp(long));
            slack = Ivl::from(slack.hi.max(here.hi));
            least = least.min(w.lo);
            let [x, y, w] = [x, y, w].map(|v| Expansion::of(v.mid()));
            points.push([
                x.mul(&qy).sub(&y.mul(&qx)),
                y.mul(&px).sub(&x.mul(&py)),
                w.mul(&det),
            ]);
        }
        let [a, b, c] = points.as_slice() else {
            return None;
        };
        let weighed = least > 0.0;
        if !weighed {
            return None;
        }
        // `x^2 + y^2 - w^2` and `w^2`, a coefficient each.
        let of = |u: &[Expansion; 3], v: &[Expansion; 3]| {
            let ([x, y, w], [s, t, z]) = (u, v);
            let weight = w.mul(z);
            (x.mul(s).add(&y.mul(t)).sub(&weight), weight)
        };
        let (ends, tops) = (of(a, c), of(b, b));
        let twice = |v: &Expansion| v.add(v);
        let middle = (ends.0.add(&twice(&tops.0)), ends.1.add(&twice(&tops.1)));
        let mut e = 0.0_f64;
        for (over, weight) in [of(a, a), of(a, b), middle, of(b, c), of(c, c)] {
            e = e.max(over.enclosure().div_ulp(weight.enclosure()).mag());
        }
        let small = e < 0.5;
        if !small {
            return None;
        }
        // `|r^2 - 1|` is no more than `e`, so `|r - 1|` no more than `e / (1 + sqrt(1 - e))`.
        let e = Ivl::from(e);
        let round = e.div_ulp(one.add_ulp(one.sub_ulp(e).sqrt_ulp()));
        let off = slack.div_ulp(Ivl::from(least)).hi;
        (round.hi.is_finite() && off.is_finite()).then_some([round.hi, off])
    }
}

/// The weighted points of span `s` of a spline of degree 2, read from `about`, and their weights: those it is stored
/// with where its knots part it from its neighbours, else worked out.
fn controls(n: &NurbsCurve<3>, s: usize, about: [f64; 3]) -> Option<Vec<([Ivl; 3], Ivl)>> {
    let knots = n.knots();
    let &[before, lo, hi, after] = knots.get(s.checked_sub(1)?..s + 3)? else {
        return None;
    };
    if !(before == lo && hi == after) {
        return bezier_controls(n, s, about);
    }
    let over = s.checked_sub(2)?..s + 1;
    let (points, weights) = (
        n.weighted_points()?.get(over.clone())?,
        n.weights()?.get(over)?,
    );
    let held = points.iter().zip(weights).map(|(h, &w)| {
        let mut h = h.map(Ivl::from);
        for (x, o) in h.iter_mut().zip(about) {
            *x = x.sub_ulp(Ivl::from(w).mul_ulp(Ivl::from(o)));
        }
        (h, Ivl::from(w))
    });
    Some(held.collect())
}

/// The most a vector grows as it is read along the axes of `f`, which are unit and square to a rounding.
fn growth(f: &Frame) -> f64 {
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let one = Ivl::from(1.0);
    let off = [
        dot(exactly(x), x).sub_ulp(one),
        dot(exactly(y), y).sub_ulp(one),
        dot(exactly(x), y),
    ];
    off.iter()
        .fold(one, |sum, v| sum.add_ulp(Ivl::from(v.mag())))
        .hi
}

/// Whether one of the two is proved to lie in the other, `gap` or more from it everywhere. `false` proves nothing. `pay`
/// is asked for a unit before each range of directions is read, and may refuse it or stop.
///
/// # Errors
///
/// `pay`'s own, which say nothing of the two.
pub(super) fn apart(
    a: &Oval,
    b: &Oval,
    f: &Frame,
    gap: f64,
    pay: Pay<'_>,
) -> Result<bool, CurveError> {
    let gap = Ivl::from(gap).mul_ulp(Ivl::from(growth(f))).hi;
    Ok(gap.is_finite() && (inside(a, b, f, gap, pay)? || inside(b, a, f, gap, pay)?))
}

/// Whether `b` grown by `gap` lies in `a`. Over a range of directions `h_a - h_b` is no less than at its middle less
/// half the range times the most of its rate. The two reaches are parted by the difference of their squares,
/// which is small where the two are alike, so neither their size nor their own rate is in the bound.
fn inside(a: &Oval, b: &Oval, f: &Frame, gap: f64, pay: Pay<'_>) -> Result<bool, CurveError> {
    // Each with its play: `a` no larger than its curve leaves room for, `b` no smaller than its curve takes.
    let one = Ivl::from(1.0);
    let room = one.sub_ulp(Ivl::from(a.play));
    let (a, b) = (
        Oval {
            form: a.form.times(room),
            ..*a
        },
        Oval {
            form: b.form.times(one.add_ulp(Ivl::from(b.play))),
            ..*b
        },
    );
    let d = from_to(b.at, a.at, f);
    let more = a.form.less(b.form);
    // The last eighth ends past the turn.
    let eighth = (f64::from(EIGHTHS).recip() * core::f64::consts::TAU).next_up();
    let mut left: Vec<(f64, f64)> = (0..EIGHTHS)
        .map(|k| (eighth * f64::from(k), eighth * f64::from(k + 1)))
        .collect();
    let mut read = 0;
    while let Some((lo, hi)) = left.pop() {
        read += 1;
        if read > CELLS {
            return Ok(false);
        }
        pay(1)?;
        let mid = lo.midpoint(hi);
        let (s, c) = Ivl::from(mid).sin_cos();
        let n = [c, s];
        let both = a.reach(n).add_ulp(b.reach(n));
        let here = along(d, n).add_ulp(more.at(n).div_ulp(both));
        if here.hi < gap || !here.is_finite() {
            return Ok(false);
        }
        let (s, c) = Ivl::new(lo, hi).sin_cos();
        let n = [c, s];
        let (ra, rb) = (a.reach(n), b.reach(n));
        let both = ra.add_ulp(rb);
        let turning = a.rate(n, ra).add_ulp(b.rate(n, rb));
        let rate = along(d, [Ivl::new(-s.hi, -s.lo), c])
            .add_ulp(Ivl::from(2.0).mul_ulp(more.half_rate(n)).div_ulp(both))
            .sub_ulp(more.at(n).mul_ulp(turning).div_ulp(both.square_ulp()));
        let half = Ivl::from(hi).sub_ulp(Ivl::from(mid)).hi;
        let half = half.max(Ivl::from(mid).sub_ulp(Ivl::from(lo)).hi);
        let least = here.sub_ulp(Ivl::from(rate.mag()).mul_ulp(Ivl::from(half)));
        if least.lo >= gap {
            continue;
        }
        if mid <= lo || mid >= hi {
            return Ok(false);
        }
        left.extend([(lo, mid), (mid, hi)]);
    }
    Ok(true)
}
