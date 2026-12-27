// Written for solidcorex. Apache-2.0.
//! Whether one cubic crosses itself, in closed form ([`crosses_itself`], issue #738).
//!
//! # Why it is asked of the whole cubic
//!
//! A region holds a cubic that turns a half turn or more in halves
//! ([`crate::drawn::halve_turning`]), and its contacts then ask whether two halves meet away
//! from the joint they share. What lies within a joint's reach (`4 sqrt(r res) + 4 res`) they
//! give to the joint, for two curves that leave it side by side stay near each other that far. A
//! small loop at the cut lies within that reach whole, its crossing with it: 0.056 mm tall and
//! 0.0025 mm wide, at the default resolution of 1e-5 mm, on a curve 10 mm wide.
//!
//! # The closed form
//!
//! With `B(t) = a t^3 + b t^2 + c t + d`, `B(t1) = B(t2)` for `t1 != t2` is
//! `a (t1^2 + t1 t2 + t2^2) + b (t1 + t2) + c = 0`. Its cross products with `a` and with `b` give
//! the two parameters' sum `s = -(a x c) / (a x b)` and
//! `t1^2 + t1 t2 + t2^2 = (b x c) / (a x b)`: one pair at most. It is `m - h` and `m + h`, with
//! `m = s / 2` and `h^2 = (b x c) / (a x b) - 3 m^2`. The curve crosses itself where `h^2 > 0` and
//! both lie in `[0, 1]`. Times `(a x b)^2` each of these is a polynomial of the coordinates, and
//! its sign is read exactly ([`Expansion`]): nothing about the crossing is left open. Where
//! `a x b = 0` there is no such pair: a quadratic raised to a cubic, a parabola, or a curve that
//! goes back and forth along a line, which is left to the region's contacts.
//!
//! # How far the loop reaches
//!
//! At `m + u`, for `u` from `-h` to `h`, the loop is `(u^2 - h^2) (q + u a)` from the crossing, with
//! `q = 3 m a + b`. Half way round, at `u = 0`, that is `h^2 q`, but a loop whose two sides run along
//! each other reaches further on the way (`q` small beside `h a`): 0.104 mm where half way round is
//! 9.8e-6 mm from the crossing. So it is read where it is greatest ([`widest`]). Where no point of the
//! loop is further off than the resolution the loop is one point to every reader of the region, and
//! nothing is said of it here.

use scx_num::certified::Verdict;
use scx_num::expansion::Expansion;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, greater};
use crate::segment::Segment;

/// A vector with exact coordinates.
struct Exact {
    x: Expansion,
    y: Expansion,
}

impl Exact {
    /// `to - from`.
    fn between(from: Point2, to: Point2) -> Self {
        Self {
            x: Expansion::difference(to.x, from.x),
            y: Expansion::difference(to.y, from.y),
        }
    }

    fn add(&self, o: &Self) -> Self {
        Self {
            x: self.x.add(&o.x),
            y: self.y.add(&o.y),
        }
    }

    fn thrice(&self) -> Self {
        let three = Expansion::of(3.0);
        Self {
            x: self.x.mul(&three),
            y: self.y.mul(&three),
        }
    }

    fn cross(&self, o: &Self) -> Expansion {
        self.x.mul(&o.y).sub(&self.y.mul(&o.x))
    }

    fn enclosure(&self) -> IP {
        IP {
            x: Iv(self.x.enclosure()),
            y: Iv(self.y.enclosure()),
        }
    }
}

/// Whether `seg` is a cubic that crosses itself in a loop with a point further than `res` from the
/// crossing. A crossing at an end of the curve counts: the curve runs into its own end there. The
/// two ends on one point do not, which is a curve that closes.
///
/// Certified: whether there is a crossing on the curve is decided exactly, and that the loop reaches
/// further than `res` rests on an interval that excludes the other answer.
// perf: some twenty exact products of a few terms each, for a cubic that turns a half turn or more
pub(crate) fn crosses_itself(seg: &Segment, res: f64) -> bool {
    let Segment::Cubic { start, c1, c2, end } = *seg else {
        return false;
    };
    if start == end {
        return false;
    }
    let c = Exact::between(start, c1).thrice();
    let b = (Exact::between(c1, start).add(&Exact::between(c1, c2))).thrice();
    let a = Exact::between(start, end).add(&Exact::between(c2, c1).thrice());
    let (ab, ac, bc) = (a.cross(&b), a.cross(&c), b.cross(&c));
    if ab.sign() == 0 {
        return false;
    }
    let (ab_ab, ab_ac, ac_ac, bc_ab) = (ab.mul(&ab), ab.mul(&ac), ac.mul(&ac), bc.mul(&ab));
    // each `(a x b)^2` times what it is named for, which leaves its sign
    let twice_h_squared = Expansion::of(4.0)
        .mul(&bc_ab)
        .sub(&Expansion::of(3.0).mul(&ac_ac));
    if twice_h_squared.sign() <= 0 {
        return false;
    }
    // `t1 t2` and `t1 + t2`, and the same of `1 - t1` and `1 - t2`: none of the two below 0
    let from_start = [ac_ac.sub(&bc_ab), ab_ac.neg()];
    let from_end = [
        ab_ab.add(&ab_ac).add(&from_start[0]),
        ab_ab.add(&ab_ab).add(&ab_ac),
    ];
    if from_start.iter().chain(&from_end).any(|x| x.sign() < 0) {
        return false;
    }
    let [ab, ac, ab_ab, twice_h_squared] =
        [&ab, &ac, &ab_ab, &twice_h_squared].map(|x| Iv(x.enclosure()));
    let m = (-ac).div(Iv::exact(2.0) * ab);
    let h2 = twice_h_squared.div(Iv::exact(4.0) * ab_ab);
    let (a, b) = (a.enclosure(), b.enclosure());
    let q = a.scale(Iv::exact(3.0) * m).add(b);
    let at_h = a.scale(h2.sqrt());
    let w = Iv::exact(widest(q, at_h));
    let off = q.add(at_h.scale(w)).scale(h2 * (Iv::exact(1.0) - w.sq()));
    greater(off.norm2(), Iv::exact(res).sq()) == Verdict::Yes
}

/// The part `w` of the way from the middle of a loop to its crossing, from -1 to 1, at which
/// `(1 - w^2) |q + w a|` is greatest: how far the loop is from its crossing there, over `h^2`.
///
/// It lies to the side `q . a` points to, for `|q + w a|` is the greater there. With `w` counted that
/// way the slope is 0 where `3 a.a w^3 + 5 |q.a| w^2 + (2 q.q - a.a) w - |q.a|` is, whose
/// coefficients change sign once: one place at most past 0, the slope up before it and down after.
///
/// A choice of where to look, in doubles: any `w` between -1 and 1 is a point of the loop, and what is
/// read there is certified.
fn widest(q: IP, a: IP) -> f64 {
    let [qq, qa, aa] = [q.norm2(), q.dot(a), a.norm2()].map(|x| x.0.mid());
    let off = qa.abs();
    let (mut below, mut above) = (0.0_f64, 1.0_f64);
    for _ in 0..HALVINGS {
        let w = 0.5 * (below + above);
        if ((3.0 * aa * w + 5.0 * off) * w + 2.0 * qq - aa) * w < off {
            below = w;
        } else {
            above = w;
        }
    }
    below.copysign(qa)
}

/// How often [`widest`] halves: its place to 1e-9 of the loop, and the reach there, whose slope is 0,
/// to the square of that.
const HALVINGS: usize = 30;
