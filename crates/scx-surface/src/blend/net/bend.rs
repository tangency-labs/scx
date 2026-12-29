// Written for solidcorex. Apache-2.0.
//! A held chamfer's bend over a small turn of its spine (row `PF7141`).
//!
//! Where a straight stretch of an edge runs on from a curved one, the edge's curvature jumps,
//! and with it how fast each foot of a chamfer moves: each keeps its direction, but the ratio of
//! the two speeds jumps, so the normal between the feet turns, `1.1e-4` rad on a chamfer of 0.25
//! at the end of a cove of radius 10. The net's exact spans meet there in a crease, and the
//! chamfer gets an edge nobody asked for.
//!
//! So once the spans are decided, the two beside such a knot are cut near it ([`bent`]) and the
//! two short ones take one direction for each foot and one ratio of speeds, the geometric mean
//! of the two sides': one side's derivatives are the other's times one factor, and the normals
//! agree at every point of the ruling. The short spans are held to the net's allowance as every
//! span is, and nothing cuts them again, so how tight they bend is read on the very spans the
//! net stores. Whether a knot is bent is [`Turn::bends`]' to say, on a chamfer held along its
//! sections ([`Size::Chords`]) and no other blend. On any doubt the spans stay as laid, and the
//! chamfer keeps its edge.

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::Approach;

use super::super::spine::Spine;
use super::{
    Hom, How, Knot, Laid, Layout, NetError, SectionMemo, Size, SpanProof, Spend, Tight, breaks,
    knot, one_station,
};
use crate::sweep_along::SMOOTH_ANGLE;

/// The length a bent span and the one left of the span it is cut from have together, at most,
/// per `tolerance / moved`. A cubic of length `h` whose end derivative moves by `m` leaves its
/// line by at most `4 h m / 27`, and a span's estimate is twice that under [`How::Deferred`]: a
/// bent span is half of this long, so its bend takes 0.95 of the tolerance at most and leaves
/// the rest to the fit.
pub(super) const REACH: f64 = 0.95 * 27.0 / 4.0;

/// The halvings of a ruling [`above_zero`] decides its quadratics in.
const HALVINGS: u32 = 24;

/// How a ruled row (a [`Layout::Chord`]'s two feet) turns from the one side of a knot to the
/// other.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turn {
    /// The ruling's length.
    pub(super) wide: f64,
    /// The largest angle the normal turns by over the whole ruling, as computed: how far it
    /// opens. That it stays under the limit is `small`'s to say.
    pub(super) normal: f64,
    /// The normal, anywhere on the ruling, and each foot's own path are proved to turn by less
    /// than [`SMOOTH_ANGLE`].
    pub(super) small: bool,
    /// The feet's derivatives from below and from above, as they are.
    was: [[Vec3; 2]; 2],
    /// The same brought to one normal.
    pub(super) now: [[Vec3; 2]; 2],
    /// The farthest a derivative moves for that.
    pub(super) moved: f64,
    /// Along the ruling.
    along: Vec3,
}

impl Turn {
    /// The turn at the row `q` between its derivatives `below` and `above`; `None` where the
    /// feet are one point, a normal is not told, or a normal or a foot's path turns by a right
    /// angle or more.
    pub(super) fn of(q: &[Hom<f64>], below: &[Hom<f64>], above: &[Hom<f64>]) -> Option<Self> {
        let (&[p0, p1], &[b0, b1], &[a0, a1]) = (q, below, above) else {
            return None;
        };
        let v = |h: Hom<f64>| Vec3::new(h[0], h[1], h[2]);
        let (d, [b0, b1], [a0, a1]) = (v(p1) - v(p0), [v(b0), v(b1)], [v(a0), v(a1)]);
        let along = d.normalized()?.as_vec();
        let normal = most_turned([b0, b1], [a0, a1], along)?;
        if [(b0, a0), (b1, a1)]
            .into_iter()
            .any(|(x, y)| !(x.dot(y) > 0.0))
        {
            return None;
        }
        let between = |x: Vec3, y: Vec3| {
            let sum = x.normalized()?.as_vec() + y.normalized()?.as_vec();
            Some(sum.normalized()?.as_vec())
        };
        let (u0, u1) = (between(b0, a0)?, between(b1, a1)?);
        // each side's ratio of speeds goes to the two sides' geometric mean, half of the way by
        // each foot
        let by = ((a0.length() / a1.length()) / (b0.length() / b1.length())).sqrt();
        let turned = |x: Vec3, y: Vec3, k: f64| {
            let k = k.sqrt();
            [u0 * (x.length() * k), u1 * (y.length() / k)]
        };
        let was = [[b0, b1], [a0, a1]];
        let now = [turned(b0, b1, by), turned(a0, a1, 1.0 / by)];
        let moved = (was.iter().flatten().zip(now.iter().flatten()))
            .map(|(w, n)| (*n - *w).length())
            .fold(0.0, f64::max);
        Some(Self {
            wide: d.length(),
            normal,
            small: turns_little([v(p0), v(p1)], was),
            was,
            now,
            moved,
            along,
        })
    }

    /// Whether there is an edge to take away: the normal opens by more than `tolerance` across
    /// the ruling.
    fn opens(&self, tolerance: f64) -> bool {
        self.normal * self.wide > tolerance
    }

    /// The length of the bent span cut from a span of length `room` beside the knot: half of it,
    /// so a span bent at both of its ends has room for both, and no more than the tolerance
    /// takes ([`REACH`]).
    pub(super) fn length(&self, tolerance: f64, room: f64) -> f64 {
        0.5 * room.min(REACH * tolerance / self.moved)
    }

    /// The least radius the net bends to across the ruling at the knot, by its bent spans of
    /// lengths `h` below and above. A cubic whose end derivative moves by `m` gains `4 m / h` as
    /// its second derivative there. The largest its part along the normal `n = p' x d` is over the
    /// ruling, a quadratic, over the least `|n|^3` is the most curvature the bend adds to the
    /// surface's own.
    pub(super) fn radius(&self, h: [f64; 2]) -> f64 {
        let mut least = f64::INFINITY;
        for ((was, now), h) in self.was.into_iter().zip(self.now).zip(h) {
            let ([w0, w1], [k0, k1]) = (was, now);
            let [n0, n1] = now.map(|x| x.cross(self.along));
            let [m0, m1] = [k0 - w0, k1 - w1].map(|m| m * (4.0 / h));
            let most = most_of([m0.dot(n0), 0.5 * (m0.dot(n1) + m1.dot(n0)), m1.dot(n1)]);
            let n = nearest_origin([n0, n1]);
            least = least.min(n * n * n / most);
        }
        least
    }

    /// Whether the net bends over this turn at the knot `t` of `spine`, by spans of lengths `h`
    /// below and above it: the one rule of row `PF7141`. On any doubt it does not, and the
    /// chamfer keeps an edge there (row `PF6113`).
    ///
    /// - The normal opens by more than `tolerance` across the ruling: less is no edge as it is.
    /// - The normal anywhere on the ruling, and each foot's own path, is proved to turn by less
    ///   than [`SMOOTH_ANGLE`]: from there on an edge is one a user sees, and may pick.
    /// - The bend is no tighter than the ruling is wide, nor than the spine itself bends on
    ///   either side of the knot, so an offset of the face folds no sooner by more than about
    ///   its half.
    pub(super) fn bends(&self, spine: &Spine, t: f64, tolerance: f64, h: [f64; 2]) -> bool {
        if !(self.opens(tolerance) && self.small) {
            return false;
        }
        // the radius the spine itself bends to beside the knot, on the tighter side
        let own = [Approach::Below, Approach::Above].map(|side| {
            let j = spine.jet::<2>(t, side);
            let along = j.d[0].normalized().map(UnitVec3::as_vec)?;
            let bend = (j.d[1] - along * along.dot(j.d[1])).length();
            Some(j.d[0].dot(j.d[0]) / bend)
        });
        let [Some(below), Some(above)] = own else {
            return false;
        };
        self.radius(h) >= self.wide.max(below.min(above))
    }
}

/// Whether two ruled sides that share the ruling between `feet` turn into each other by less
/// than [`SMOOTH_ANGLE`]: their normals at every point of it, and the paths of its two ends,
/// which move by `was` below and above. Proved, every rounding outward; `false` on doubt.
///
/// With `d` the ruling and `b`, `a` the two sides' derivatives there, affine along it, the
/// normals are `m = d x b` and `n = d x a`, and `m x n = d (d . (b x a))`. So the angle is under
/// the limit where `tan(limit) (m . n)` is over `|d| |d . (b x a)|`: two quadratics over the
/// ruling, above zero. Read from either end of the ruling, and with the sides changed over, they
/// are the same two to the bit.
fn turns_little(feet: [Vec3; 2], was: [[Vec3; 2]; 2]) -> bool {
    let wide = |x: Vec3| x.map(Ivl::from);
    // below `tan`: the first terms of its series, all positive
    let limit = Ivl::from(SMOOTH_ANGLE);
    let s = limit.square();
    let tan = limit
        * (Ivl::from(1.0) + s / Ivl::from(3.0) + s.square() * Ivl::from(2.0) / Ivl::from(15.0));
    let tan = Ivl::from(tan.lo);
    let [below, above] = was.map(|side| side.map(wide));
    let paths = (below.into_iter().zip(above))
        .all(|(x, y)| (tan * x.dot(y) - x.cross(y).norm()).is_positive());
    let d = wide(feet[1]) - wide(feet[0]);
    let (m, n) = (below.map(|x| d.cross(x)), above.map(|x| d.cross(x)));
    // a product of two affine functions by its Bernstein coefficients
    let over = |x: [Vec3<Ivl>; 2], y: [Vec3<Ivl>; 2], f: &dyn Fn(Vec3<Ivl>, Vec3<Ivl>) -> Ivl| {
        let ([x0, x1], [y0, y1]) = (x, y);
        [
            f(x0, y0),
            (f(x0, y1) + f(x1, y0)) * Ivl::from(0.5),
            f(x1, y1),
        ]
    };
    let [e0, e1, e2] = over(m, n, &|x, y| tan * x.dot(y));
    let [c0, c1, c2] = over(below, above, &|x, y| d.norm() * d.dot(x.cross(y)));
    paths
        && above_zero([e0 + c0, e1 + c1, e2 + c2], HALVINGS)
        && above_zero([e0 - c0, e1 - c1, e2 - c2], HALVINGS)
}

/// Whether the quadratic of Bernstein coefficients `p` is above zero from end to end, by at most
/// `halvings` halvings of its run; `false` where that leaves it open.
fn above_zero(p: [Ivl; 3], halvings: u32) -> bool {
    let [a, b, c] = p;
    if !(a.is_positive() && c.is_positive()) {
        return false;
    }
    if b.is_positive() {
        return true;
    }
    if halvings == 0 {
        return false;
    }
    let mid = |x: Ivl, y: Ivl| (x + y) * Ivl::from(0.5);
    let (ab, bc) = (mid(a, b), mid(b, c));
    let m = mid(ab, bc);
    above_zero([a, ab, m], halvings - 1) && above_zero([m, bc, c], halvings - 1)
}

/// The largest angle between the normals of two ruled sides that share a ruling along the unit
/// `d`, whose points move by `below` and `above` at its two ends: the normals are `d` crossed
/// with derivatives affine along the ruling, so their dot and cross are quadratics and the
/// angle's peaks between the ends are the roots of a third. `None` where they part by a right
/// angle or more. Computed, not proved: where the normals are short beside the derivatives'
/// change the cancellation takes digits ([`turns_little`] proves the limit).
fn most_turned(below: [Vec3; 2], above: [Vec3; 2], d: Vec3) -> Option<f64> {
    let [m0, m1] = below.map(|x| d.cross(x));
    let [n0, n1] = above.map(|x| d.cross(x));
    let (dm, dn) = (m1 - m0, n1 - n0);
    let turned = |x: Vec3, y: Vec3| d.dot(x.cross(y));
    let c = [
        turned(m0, n0),
        turned(m0, dn) + turned(dm, n0),
        turned(dm, dn),
    ];
    let e = [m0.dot(n0), m0.dot(dn) + dm.dot(n0), dm.dot(dn)];
    let at = |p: [f64; 3], s: f64| p[0] + s * (p[1] + s * p[2]);
    let lowest = -0.5 * e[1] / e[2];
    if !(at(e, 0.0) > 0.0 && at(e, 1.0) > 0.0)
        || lowest > 0.0 && lowest < 1.0 && !(at(e, lowest) > 0.0)
    {
        return None;
    }
    // `c' e - c e'`, zero where the angle stands still
    let k = [
        c[1] * e[0] - c[0] * e[1],
        2.0 * (c[2] * e[0] - c[0] * e[2]),
        c[2] * e[1] - c[1] * e[2],
    ];
    let root = (k[1] * k[1] - 4.0 * k[0] * k[2]).max(0.0).sqrt();
    let w = -0.5 * (k[1] + root.copysign(k[1]));
    let most = [0.0, 1.0, w / k[2], k[0] / w]
        .into_iter()
        .filter(|s| (0.0..=1.0).contains(s))
        .map(|s| fmath::atan2(at(c, s).abs(), at(e, s)))
        .fold(0.0, f64::max);
    most.is_finite().then_some(most)
}

/// The largest size of the quadratic of Bernstein coefficients `p` between its ends.
fn most_of([a, b, c]: [f64; 3]) -> f64 {
    let v = (a - b) / (a - 2.0 * b + c);
    let peak = if v > 0.0 && v < 1.0 {
        let w = 1.0 - v;
        a * w * w + 2.0 * b * v * w + c * v * v
    } else {
        0.0
    };
    a.abs().max(c.abs()).max(peak.abs())
}

/// The least length of a point between the two ends of `x`.
fn nearest_origin([x, y]: [Vec3; 2]) -> f64 {
    let d = y - x;
    let s = (-x.dot(d) / d.dot(d)).clamp(0.0, 1.0);
    let within = if s.is_finite() {
        (x + d * s).length()
    } else {
        x.length()
    };
    within.min(x.length()).min(y.length())
}

/// What the step does at one knot, planned on the spans as decided.
struct Plan {
    /// The knot as solved, its two sides exact.
    at: Knot,
    /// The two sides' new derivatives: of one normal, or back to the exact ones.
    now: [[Vec3; 2]; 2],
    /// Where the bent spans end, below and above; `None` where that side stays the span it is.
    cut: [Option<f64>; 2],
    /// Which sides are laid anew.
    lay: [bool; 2],
}

/// The spans `done` of one run, in order, with the two beside each knot of the spine where the
/// chamfer turns a little cut near it and bent to one normal there (module docs). Where a part
/// is not within the net's allowance the spans stay as laid, and with them the edge.
///
/// How much room a bend has is read on the spans as decided, before any is cut: up to the next
/// cut of whatever kind, a knot of the spine, a held station, a halving, the run's or its
/// region's end. A net edited over a new run ([`super::BlendNet::edited`]) comes with spans a
/// bend was built on: such a side is taken as it is, and where the bend no longer stands (the
/// new run ends inside it) it goes back to its exact derivatives, so both sides say the same.
///
/// A fresh fit passes its original knots. The interior ones still have their exact
/// derivatives on both sides. A region boundary or an edit may have only the stored
/// rows, which are insufficient to recover those derivatives.
pub(super) fn bent(
    tight: &Tight<'_>,
    mut done: Vec<Laid>,
    stay: &[f64],
    original: &[Knot],
    spend: &mut Spend<'_>,
    memo: &mut SectionMemo,
) -> Result<Vec<Laid>, NetError> {
    if tight.layout != Layout::Chord
        || !matches!(tight.blend.size(), Size::Chords(_))
        || tight.blend.keeps_creases()
    {
        return Ok(done);
    }
    let plans: Vec<Plan> = done
        .windows(2)
        .filter_map(|w| match w {
            [_, b] if stay.contains(&b.t[0]) => None,
            [a, b] => plan(tight, a, b, original, memo),
            _ => None,
        })
        .collect();
    for p in plans {
        if spend.stop.is_set() {
            return Err(NetError::Stopped);
        }
        let at = done
            .windows(2)
            .position(|w| matches!(w, [_, b] if b.t[0] == p.at.t));
        let Some((i, [a, b])) = at.and_then(|i| Some((i, done.get(i..i + 2)?))) else {
            continue;
        };
        if let Some(parts) = laid_anew(tight, &p, [a, b], spend, memo) {
            done.splice(i..i + 2, parts);
        }
    }
    Ok(done)
}

/// The parameters where the stored spans `laid` meet in a crease: an edge of the body may lie
/// there, so an edit of the net leaves it.
pub(super) fn creases(
    laid: impl Iterator<Item = Laid>,
    layout: Layout,
    tolerance: f64,
) -> Vec<f64> {
    if layout != Layout::Chord {
        return Vec::new();
    }
    let laid: Vec<Laid> = laid.collect();
    let row = |v: [Vec3; 2]| v.map(|d| [d.x, d.y, d.z, 0.0]);
    let creased = |a: &Laid, b: &Laid| {
        let (below, above) = (slope(a, true)?, slope(b, false)?);
        let turn = Turn::of(b.rows.first()?, &row(below), &row(above))?;
        turn.opens(tolerance).then_some(b.t[0])
    };
    laid.windows(2)
        .filter_map(|w| match w {
            [a, b] => creased(a, b),
            _ => None,
        })
        .collect()
}

/// What to do at the knot between the neighbouring spans `a` and `b`; `None` for nothing.
fn plan(
    tight: &Tight<'_>,
    a: &Laid,
    b: &Laid,
    original: &[Knot],
    memo: &mut SectionMemo,
) -> Option<Plan> {
    let (blend, tolerance) = (tight.blend, tight.tolerance);
    let t = b.t[0];
    let closing = |s: &Laid| matches!(s.proof, SpanProof::Closing { .. });
    if !breaks::at_spine_knot(blend.spine(), t) || closing(a) || closing(b) {
        return None;
    }
    // Dropping a sliver can transfer its derivatives to an end. Use only a
    // bit-identical parameter strictly inside this run, before bending.
    let known = match original {
        [_, inner @ .., _] => inner
            .binary_search_by(|k| k.t.total_cmp(&t))
            .ok()
            .and_then(|i| inner.get(i)),
        _ => None,
    };
    let mut at = match known {
        Some(k) => k.clone(),
        None => knot(blend, tight.layout, t, memo, tight.how).ok()?,
    };
    // the row the neighbours share stays as stored
    at.q.clone_from(b.rows.first()?);
    let turn_at = |k: &Knot| Turn::of(&k.q, &k.before.as_ref()?.dq, &k.after.dq);
    let turn = turn_at(&at)?;
    // a side laid by an earlier build stands nearer its bent derivatives than its exact ones
    let bent = [slope(a, true)?, slope(b, false)?];
    let is_bent = |[x0, x1]: [Vec3; 2], now: [Vec3; 2], was: [Vec3; 2]| {
        let off = |[y0, y1]: [Vec3; 2]| (x0 - y0).length() + (x1 - y1).length();
        off(now) < off(was)
    };
    let ([below, above], [now_b, now_a], [was_b, was_a]) = (bent, turn.now, turn.was);
    let is_bent = [is_bent(below, now_b, was_b), is_bent(above, now_a, was_a)];
    if !turn.opens(tolerance) || is_bent == [true; 2] {
        return None;
    }
    let long = [a.t[1] - a.t[0], b.t[1] - b.t[0]];
    let [bent_b, bent_a] = is_bent;
    let h = |x: &Turn| {
        let one = |bent: bool, long: f64| {
            if bent {
                long
            } else {
                x.length(tolerance, long)
            }
        };
        let [b, a] = long;
        [one(bent_b, b), one(bent_a, a)]
    };
    let says = |x: &Turn| x.bends(blend.spine(), t, tolerance, h(x));
    // every mode asks the sampled station, so all bend at the same knots, and the derivatives
    // that are moved are asked themselves where they are not that station's
    let sampled = tight.how.samples()
        || knot(
            blend,
            tight.layout,
            t,
            &mut SectionMemo::new(),
            How::Sampled,
        )
        .ok()
        .and_then(|k| turn_at(&k))
        .is_some_and(|x| says(&x));
    if says(&turn) && sampled {
        let [below, above] = h(&turn);
        let apart = |c: f64, end: f64| !one_station(blend.spine(), c, end, tolerance);
        let cut =
            |bent: bool, c: f64, end: f64| (!bent && apart(c, end) && apart(c, t)).then_some(c);
        return Some(Plan {
            at,
            now: turn.now,
            cut: [
                cut(bent_b, t - below, a.t[0]),
                cut(bent_a, t + above, b.t[1]),
            ],
            lay: is_bent.map(|b| !b),
        });
    }
    (is_bent != [false; 2]).then_some(Plan {
        at,
        now: turn.was,
        cut: [None; 2],
        lay: is_bent,
    })
}

/// The spans `a` and `b` beside the knot of `p` laid anew as it says, each with its proof; `None`
/// where a part has none.
fn laid_anew(
    tight: &Tight<'_>,
    p: &Plan,
    [a, b]: [&Laid; 2],
    spend: &mut Spend<'_>,
    memo: &mut SectionMemo,
) -> Option<Vec<Laid>> {
    let row = |n: Vec3| [n.x, n.y, n.z, 0.0];
    let ([now_b, now_a], [cut_b, cut_a], [lay_b, lay_a]) = (p.now, p.cut, p.lay);
    let mut at = p.at.clone();
    at.before.as_mut()?.dq = now_b.map(row).to_vec();
    at.after.dq = now_a.map(row).to_vec();
    let mut solve = |t: f64| knot(tight.blend, tight.layout, t, memo, tight.how).ok();
    // a span's far end as it is stored: another bend may stand there
    let far = |mut k: Knot, s: &Laid, end: bool| {
        let dq = slope(s, end)?.map(row).to_vec();
        k.q.clone_from(if end { s.rows.last()? } else { s.rows.first()? });
        match k.before.as_mut() {
            Some(before) if end => before.dq = dq,
            _ => k.after.dq = dq,
        }
        Some(k)
    };
    // a cut the bend at the other end has made already is that end
    let fresh = |c: Option<f64>, end: f64| {
        c.filter(|&c| !one_station(tight.blend.spine(), c, end, tight.tolerance))
    };
    let mut knots = Vec::new();
    if lay_b {
        knots.push(far(solve(a.t[0])?, a, false)?);
        if let Some(c) = fresh(cut_b, a.t[0]) {
            knots.push(solve(c)?);
        }
    }
    knots.push(at);
    if lay_a {
        if let Some(c) = fresh(cut_a, b.t[1]) {
            knots.push(solve(c)?);
        }
        knots.push(far(solve(b.t[1])?, b, true)?);
    }
    let mut parts = Vec::new();
    if !lay_b {
        parts.push(a.clone());
    }
    for w in knots.windows(2) {
        if let [lo, hi] = w {
            parts.push(Laid::of(lo, hi, tight.within(lo, hi, spend, memo)?));
        }
    }
    if !lay_a {
        parts.push(b.clone());
    }
    Some(parts)
}

/// The derivatives of a chord's two feet at one end of the span `s`, as its rows have them.
/// `None` for a span that is not a cubic of two feet.
fn slope(s: &Laid, at_end: bool) -> Option<[Vec3; 2]> {
    let [a, b, c, d] = s.rows.as_slice() else {
        return None;
    };
    let (p, q) = if at_end { (c, d) } else { (a, b) };
    let (&[p0, p1], &[q0, q1]) = (p.as_slice(), q.as_slice()) else {
        return None;
    };
    let by = 3.0 / (s.t[1] - s.t[0]);
    let d = |p: Hom<f64>, q: Hom<f64>| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]) * by;
    Some([d(p0, q0), d(p1, q1)])
}
