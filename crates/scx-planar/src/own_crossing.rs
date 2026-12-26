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
//! both lie in `[0, 1]`.
//!
//! Half way between them the curve is `h^2 (3 m a + b)` from the crossing. That is how far the
//! loop reaches at least, so its two passes are at least twice that apart along the curve. Where
//! it is no more than the resolution the loop is one point to every reader of the region, and
//! nothing is said of it here.

use scx_num::certified::Verdict;

use crate::cert::{IP, Iv, greater};
use crate::segment::Segment;

/// Whether `seg` is a cubic proved to cross itself in a loop that reaches further than `res` from
/// the crossing. A crossing at an end of the curve, or too near one to be told from it, counts:
/// the curve runs into its own end there. The two ends on one point do not, which is a curve that
/// closes.
///
/// Certified: every refusal rests on intervals that exclude the other answer. What they do not
/// settle (`a` and `b` parallel to rounding: a quadratic raised to a cubic, or a curve that goes
/// back and forth along a line) has no crossing here, and is left to the region's contacts.
pub(crate) fn crosses_itself(seg: &Segment, res: f64) -> bool {
    let Segment::Cubic { start, c1, c2, end } = *seg else {
        return false;
    };
    if start == end {
        return false;
    }
    let [p0, p1, p2, p3] = [start, c1, c2, end].map(IP::exact);
    let three = Iv::exact(3.0);
    let a = p3.sub(p0).add(p1.sub(p2).scale(three));
    let b = p0.sub(p1).add(p2.sub(p1)).scale(three);
    let c = p1.sub(p0).scale(three);
    // where the divisor may be 0 the quotient is the whole line, and decides nothing below
    let ab = a.cross(b);
    let m = (-a.cross(c)).div(Iv::exact(2.0) * ab);
    let h2 = b.cross(c).div(ab) - three * m.sq();
    if h2.pos() != Verdict::Yes {
        return false;
    }
    let h = h2.sqrt();
    let outside =
        (m - h).neg_sign() == Verdict::Yes || greater(m + h, Iv::exact(1.0)) == Verdict::Yes;
    let far = a.scale(three * m).add(b).scale(h2);
    !outside && greater(far.norm2(), Iv::exact(res).sq()) == Verdict::Yes
}
