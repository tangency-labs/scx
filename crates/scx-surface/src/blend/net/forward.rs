// Written for solidcorex. Apache-2.0.
//! A held chamfer's sheet kept from turning back at the row its face ends at
//! ([`BlendNet::kept_forward`], row `PF5548`).
//!
//! A chamfer as deep as its edge's radius of curvature in the section's plane has a foot that
//! stands still there: its rate is `1 - d / r` of the edge's. The net is fitted, so the rate
//! comes out its error to either side of nothing, and where it is to the wrong side the sheet
//! folds over by what the rate carries it.
//!
//! **Which row.** A chamfer deeper than its wall ends where it meets the floor, not at its foot.
//! The foot below the floor may truly go back, and the row that stands still is the one the face
//! ends at. The build does not know that row; the caller that ends the face there does, and asks
//! for it. A chord net is straight across with unit weights, so its row at the part `p` from the
//! foot's row `F` to the other rail's `H` is `(1 - p) F + p H`, and moving it by `x` with `H` held
//! moves `F` by `x / (1 - p)`.
//!
//! **What holds between the rows.** Two rows that each go forward may still cancel halfway, where
//! they go opposite ways, and a row may run along the section itself. So neither is asked: over a
//! span, `(S_u x S_v) . m` at the row `X` is `(X' x (H - R)) . m`, `R` the row the face ends at, a
//! polynomial of degree 5 in `u`, and the sheet's own is the mean of its two ends' by the part
//! across. Where both are over their rounding for one direction `m`, read from their Bernstein
//! coefficients over parts of the span halved as they need ([`regular`]), the sheet turns back
//! nowhere on the span, inside it and between its rows. A knot is written again only where that
//! then holds on the spans beside it.
//!
//! The net stays sampled: this says how it lies against itself, not against its blend.

use scx_num::vector3d::{Point3, Vec3};

use super::{BlendNet, HERMITE_DEGREE, Hom, Laid, Layout, Leader, SpanProof, build};
use crate::health::{step_has_direction, step_rounding};

/// The least part of a span written again beside a knot: `2^-10` of it, doubled up to the whole.
const FORWARD_LEAST: f64 = 1.0 / 1024.0;

/// The row of a chord net a face ends at.
#[derive(Debug, Clone, Copy)]
pub(super) struct End {
    /// The section's control the end is measured from: the foot's, 0 or 1.
    pub(super) foot: usize,
    /// The part of the way across to the other rail, in `[0, 1)`.
    pub(super) part: f64,
}

impl BlendNet {
    /// This held chamfer's sampled net ([`super::Blend::held_along`]) with the row at the part `part`
    /// from its rail `foot` (its `v`, 0 or 1) to the other kept from
    /// turning back at a span's end (module docs), the other rail as it is. The knot's rate is written again there: over
    /// the least part of the span beside it on which the row goes forward and a cubic from the
    /// part's own mean rate to its rate at the far end does not turn. The span is split there,
    /// which moves nothing, and the net stays `C1`. What a control point is moved by is added
    /// to its span's sampled distance, which it keeps within `room`; a knot that would take more,
    /// or whose rail has no direction over its rounding, stays as it is.
    ///
    /// A span whose row goes forward while its control points zigzag is split until they do not,
    /// on the same points ([`unwound`]).
    ///
    /// `None` where neither is so: the net stands.
    #[must_use]
    pub fn kept_forward(&self, foot: usize, part: f64, room: f64) -> Option<Self> {
        if !(self.blend.held_along()
            && self.how.samples()
            && self.layout == Layout::Chord
            && self.leader == Leader::Spine
            && self.degree() == HERMITE_DEGREE
            && foot < 2
            && (0.0..1.0).contains(&part))
        {
            return None;
        }
        let mut done: Vec<Laid> = self.laid().collect();
        if !keep_forward(&mut done, End { foot, part }, room) {
            return None;
        }
        let mut net = build(
            &self.blend,
            self.along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            self.joints.clone(),
            self.how,
            self.kept_sides(self.along),
        )
        .ok()?;
        net.owed = self.owed;
        Some(net)
    }
}

impl BlendNet {
    /// Whether this chord net of unit weights turns back nowhere from the row at the part `part`
    /// from its rail `foot` to the other rail ([`regular`]); `None` for a net of another make.
    #[must_use]
    pub fn turns_nowhere(&self, foot: usize, part: f64) -> Option<bool> {
        if self.layout != Layout::Chord || self.degree() != HERMITE_DEGREE || foot > 1 {
            return None;
        }
        let end = End { foot, part };
        let spans: Vec<Laid> = self.laid().collect();
        if spans.iter().any(|s| rails(s, end).is_none()) {
            return None;
        }
        Some(spans.iter().all(|s| regular(s, end)))
    }
}

/// [`BlendNet::kept_forward`] on the net's spans; whether a knot was written again.
pub(super) fn keep_forward(done: &mut Vec<Laid>, end: End, room: f64) -> bool {
    let mut wrote = false;
    for k in (0..=done.len()).rev() {
        wrote |= forward_at(done, k, end, room);
    }
    wrote | unwound(done, end)
}

/// The most times [`halves`] halves a span: the steps of a rate that is nowhere nothing close on
/// the rate by a quarter a halving.
const HALVINGS: u32 = 12;

/// Whether the row's control points over `s` step back against its way.
fn winds(s: &Laid, end: End) -> bool {
    rails(s, end).is_some_and(|[[a, b, c, d], _]| {
        let way = part(a, d);
        [(a, b), (b, c), (c, d)]
            .iter()
            .any(|&(p, q)| along(way, part(p, q)) < 0.0)
    })
}

/// Each span whose row winds while the sheet over it turns back nowhere halved until it does not
/// ([`halves`]); whether any was. Halving moves nothing.
fn unwound(done: &mut Vec<Laid>, end: End) -> bool {
    let mut any = false;
    let mut out: Vec<Laid> = Vec::with_capacity(done.len() + 4);
    for s in done.drain(..) {
        let open = (winds(&s, end) && regular(&s, end))
            .then(|| halves(&s, end))
            .flatten();
        match open {
            Some(h) => {
                any = true;
                out.extend(h);
            }
            None => out.push(s),
        }
    }
    *done = out;
    any
}

/// `s`, whose sheet turns back nowhere ([`regular`]), in halves of halves whose row's control
/// points do not step back ([`winds`]) and whose sheet is still shown to turn back nowhere: the
/// control points of a cubic that starts all but still may step back where the curve does not, and
/// the health check reads the points. `None` where [`HALVINGS`] do not come to that, or a half's
/// rise is within its rounding.
fn halves(s: &Laid, end: End) -> Option<Vec<Laid>> {
    let mut out = Vec::new();
    let mut open = vec![(split(s, 1.0)?.pop()?, 0)];
    while let Some((s, depth)) = open.pop() {
        if !winds(&s, end) {
            out.push(s);
            continue;
        }
        if depth == HALVINGS {
            return None;
        }
        let h = split(&s, 0.5)?;
        if !h.iter().all(|h| regular(h, end)) {
            return None;
        }
        // the later half waits
        open.extend(h.into_iter().rev().map(|h| (h, depth + 1)));
    }
    Some(out)
}

/// `b - a`.
fn part(a: Hom<f64>, b: Hom<f64>) -> Hom<f64> {
    mixed(a, -1.0, b, 1.0)
}

/// `s a + t b`.
fn mixed([ax, ay, az, aw]: Hom<f64>, s: f64, [bx, by, bz, bw]: Hom<f64>, t: f64) -> Hom<f64> {
    [
        s * ax + t * bx,
        s * ay + t * by,
        s * az + t * bz,
        s * aw + t * bw,
    ]
}

/// The product of two directions of space.
fn along([ax, ay, az, _]: Hom<f64>, [bx, by, bz, _]: Hom<f64>) -> f64 {
    ax * bx + ay * by + az * bz
}

fn point([x, y, z, _]: Hom<f64>) -> Point3 {
    Point3::new(x, y, z)
}

/// The control points of the row at `end` and of the other rail over `s`; `None` where the span
/// is no cubic or carries weights.
fn rails(s: &Laid, end: End) -> Option<[[Hom<f64>; 4]; 2]> {
    let [a, b, c, d] = s.rows.as_slice() else {
        return None;
    };
    let row = |j: usize| Some([*a.get(j)?, *b.get(j)?, *c.get(j)?, *d.get(j)?]);
    let (f, h) = (row(end.foot)?, row(1 - end.foot)?);
    let unit = f.iter().chain(&h).all(|&[.., w]| w == 1.0);
    let mut r = f;
    for (r, h) in r.iter_mut().zip(h) {
        *r = across(*r, h, end.part);
    }
    unit.then_some([r, h])
}

/// The place at the part `p` from `f` to `h`: `f` itself, to the bit, at 0.
fn across(f: Hom<f64>, h: Hom<f64>, p: f64) -> Hom<f64> {
    let [x, y, z, _] = mixed(f, 1.0 - p, h, p);
    [x, y, z, 1.0]
}

/// Where the cubic of control points `q` runs most against the way from its first to its last,
/// as a part of its span; `None` where it nowhere does. Its rate that way is the quadratic of
/// Bernstein coefficients the control points' steps along it.
fn turns([a, b, c, d]: [Hom<f64>; 4]) -> Option<f64> {
    let way = part(a, d);
    let [p, q, r] = [part(a, b), part(b, c), part(c, d)].map(|x| along(way, x));
    if p < 0.0 && p <= r {
        return Some(0.0);
    }
    if r < 0.0 {
        return Some(1.0);
    }
    (q < 0.0 && q * q > p * r).then(|| (p - q) / (p - 2.0 * q + r))
}

/// The part of a rail's span beside the knot that `q` (its control points from the knot, the
/// span `w` long) starts at, of least length doubling by doubling, whose mean rate `m` goes the
/// way the span does and over which a cubic of end rates `m` and the rail's own does not
/// turn: the far rate no more than four times `m` along it (Fritsch and Carlson's region at a
/// near rate of `m`). The control points' step at `m`, a third of the part's rise, is one the
/// health check reads a direction from: where the rail only stands still the rise is rounding.
/// The part, no less than `least`, and `m` away from the knot.
fn forward_part(q: [Hom<f64>; 4], w: f64, least: f64) -> Option<(f64, Hom<f64>)> {
    let [a, b, c, d] = q;
    let rise = part(a, d);
    let parts = core::iter::successors(Some(least), |&f| (f < 1.0).then_some(2.0 * f));
    parts.into_iter().find_map(|f| {
        let mid = |a, b| mixed(a, 1.0 - f, b, f);
        let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
        let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
        let end = mid(abc, bcd);
        let mean = part(a, end).map(|x| x / (f * w));
        let far = part(abc, end).map(|x| 3.0 * x / (f * w));
        let (own, ahead) = (along(mean, mean), along(mean, far));
        // what is left of the span goes on without a turn
        let on = f >= 1.0 || turns([end, bcd, cd, d]).is_none();
        let read = step_has_direction(point(a), point(mixed(a, 2.0 / 3.0, end, 1.0 / 3.0)));
        (on && read && along(mean, rise) > 0.0 && ahead > 0.0 && ahead <= 4.0 * own)
            .then_some((f, mean))
    })
}

/// A rail over a span beside a knot, read away from the knot.
#[derive(Clone, Copy)]
struct FromKnot {
    /// Its control points.
    q: [Hom<f64>; 4],
    /// The span's length.
    w: f64,
}

impl FromKnot {
    /// Whether it runs against the way it goes in the half beside the knot, or stands still at
    /// the knot, where what it does is rounding.
    fn back(&self) -> bool {
        let [a, b, ..] = self.q;
        turns(self.q).is_some_and(|t| t <= 0.5) || !step_has_direction(point(a), point(b))
    }
}

/// [`keep_forward`] at knot `k`.
fn forward_at(done: &mut Vec<Laid>, k: usize, end: End, room: f64) -> bool {
    let sides = [k.checked_sub(1).map(|i| (i, false)), Some((k, true))];
    let read = |side: Option<(usize, bool)>| -> Option<FromKnot> {
        let (i, start) = side?;
        let s = done.get(i)?;
        let [[a, b, c, d], _] = rails(s, end)?;
        let q = if start { [a, b, c, d] } else { [d, c, b, a] };
        let w = s.t[1] - s.t[0];
        (w > 0.0).then_some(FromKnot { q, w })
    };
    let [before, after] = sides.map(read);
    if ![before, after].iter().flatten().any(FromKnot::back) {
        return false;
    }
    // the least part at which the sheet beside the knot turns back nowhere, in the halves
    // [`unwound`] leaves it in too: where the rail all but
    // stands still a part's rise may have a direction and still be mostly rounding
    let mut least = FORWARD_LEAST;
    while least <= 1.0 {
        let Some((parts, first, last)) =
            rewritten(done, (k, sides), [before, after], least, end, room)
        else {
            return false;
        };
        if parts
            .iter()
            .all(|s| regular(s, end) && halves(s, end).is_some())
        {
            done.splice(first..last, parts);
            return true;
        }
        least *= 2.0;
    }
    false
}

/// The spans beside knot `k` with its rate written again over parts of them no less than `least`
/// ([`forward_part`]), and the range of spans they stand for; `None` where no part does or one
/// would leave `room`.
fn rewritten(
    done: &[Laid],
    (k, sides): (usize, [Option<(usize, bool)>; 2]),
    [before, after]: [Option<FromKnot>; 2],
    least: f64,
    end: End,
    room: f64,
) -> Option<(Vec<Laid>, usize, usize)> {
    // each side's part to write and its mean rate
    let cut = |s: &Option<FromKnot>| s.and_then(|s| forward_part(s.q, s.w, least));
    let (b, a) = (cut(&before), cut(&after));
    if b.is_some() != before.is_some() || a.is_some() != after.is_some() {
        return None;
    }
    // the knot's new rate, along the net's `u`: between two spans the harmonic mean of theirs
    let rate = match (b, a) {
        (Some((_, p)), Some((_, q))) => {
            let p = p.map(|x| -x);
            if along(p, q) <= 0.0 {
                return None;
            }
            let (x, y) = (along(p, p).sqrt(), along(q, q).sqrt());
            let sum = mixed(p, 1.0, q, 1.0);
            let l = along(sum, sum).sqrt();
            sum.map(|v| v * (2.0 * x * y / (x + y)) / l)
        }
        (Some((_, p)), None) => p.map(|x| -x),
        (None, Some((_, q))) => q,
        (None, None) => return None,
    };
    // the spans beside the knot written apart, and put in the net's place only where they hold
    let first = k.saturating_sub(1);
    let mut near: Vec<Laid> = Vec::with_capacity(4);
    for (side, f) in [(sides[0], b), (sides[1], a)] {
        let (Some((i, start)), Some((f, _))) = (side, f) else {
            continue;
        };
        let s = done.get(i)?;
        let mut parts = split(s, if start { f } else { 1.0 - f })?;
        let at = if start { 0 } else { parts.len() - 1 };
        if !parts
            .get_mut(at)
            .is_some_and(|s| rated(s, end, start, rate, room))
        {
            return None;
        }
        near.append(&mut parts);
    }
    Some((near, first, (k + 1).min(done.len())))
}

/// `s` with the row at `end` of rate `rate` at its start or its end, the foot's inner control
/// point moved for it, and what that moved added to its sampled distance; whether that stays
/// within `room`.
fn rated(s: &mut Laid, end: End, start: bool, rate: Hom<f64>, room: f64) -> bool {
    let w = s.t[1] - s.t[0];
    let Some([row, held]) = rails(s, end) else {
        return false;
    };
    let ([q, .., z], [_, h1, h2, _]) = (row, held);
    let (inner, from, h, sign) = if start {
        (1, q, h1, 1.0)
    } else {
        (2, z, h2, -1.0)
    };
    // the row's control point there, then the foot's that puts it there
    let [x, y, z, _] = mixed(
        mixed(from, 1.0, rate, sign * w / 3.0),
        1.0 / (1.0 - end.part),
        h,
        -end.part / (1.0 - end.part),
    );
    let Some(p) = s.rows.get_mut(inner).and_then(|r| r.get_mut(end.foot)) else {
        return false;
    };
    let was = core::mem::replace(p, [x, y, z, 1.0]);
    // the whole move of the stored point, over the at most 4/9 of it the sheet moves by
    let moved = (point(*p) - point(was)).length() + step_rounding(point(*p), point(was));
    match &mut s.proof {
        SpanProof::Unproven { sampled, .. } => {
            *sampled += moved;
            *sampled <= room
        }
        SpanProof::Certified { .. } | SpanProof::Closing { .. } => false,
    }
}

/// Span `s` in two at the part `f` of it, on the same points, or whole where `f` is an end of
/// it; `None` where it is no cubic or the place is not inside it.
fn split(s: &Laid, f: f64) -> Option<Vec<Laid>> {
    let [lo, hi] = s.t;
    if f <= 0.0 || f >= 1.0 {
        return Some(vec![Laid {
            t: s.t,
            rows: s.rows.clone(),
            proof: s.proof,
        }]);
    }
    let at = lo + f * (hi - lo);
    let [a, b, c, d] = s.rows.as_slice() else {
        return None;
    };
    if !(lo < at && at < hi) {
        return None;
    }
    let mid = |a: &[Hom<f64>], b: &[Hom<f64>]| -> Vec<Hom<f64>> {
        a.iter()
            .zip(b)
            .map(|(&a, &b)| mixed(a, 1.0 - f, b, f))
            .collect()
    };
    let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
    let (abc, bcd) = (mid(&ab, &bc), mid(&bc, &cd));
    let end = mid(&abc, &bcd);
    Some(vec![
        Laid {
            t: [lo, at],
            rows: vec![a.clone(), ab, abc, end.clone()],
            proof: s.proof,
        },
        Laid {
            t: [at, hi],
            rows: vec![end, bcd, cd, d.clone()],
            proof: s.proof,
        },
    ])
}

/// Whether the sheet over `s`, from the row at `end` to the other rail, turns back nowhere
/// (module docs): its normal along one direction, at both rows, is over its rounding all along. A
/// row that starts all but still and gathers speed as a square runs forward while its control
/// points step back, so the coefficients are read over halves of halves where the span's own do
/// not say.
pub(super) fn regular(s: &Laid, end: End) -> bool {
    /// The binomials of degrees 2, 3 and 5.
    const TWO: [f64; 3] = [1.0, 2.0, 1.0];
    const THREE: [f64; 4] = [1.0, 3.0, 3.0, 1.0];
    const FIVE: [f64; 6] = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    let Some([r, h]) = rails(s, end) else {
        return false;
    };
    let steps = |q: [Hom<f64>; 4]| {
        let [a, b, c, d] = q.map(point);
        [(a, b), (b, c), (c, d)].map(|(p, q)| (q - p, step_rounding(p, q)))
    };
    let mut wide = [(Vec3::splat(0.0), 0.0); 4];
    for ((x, r), h) in wide.iter_mut().zip(r).zip(h) {
        *x = (point(h) - point(r), step_rounding(point(r), point(h)));
    }
    let rows = [steps(r), steps(h)];
    // the direction: the two rows' whole steps against the sections' sum
    let whole = rows
        .iter()
        .flatten()
        .fold(Vec3::splat(0.0), |a, (x, _)| a + *x);
    let over = wide.iter().fold(Vec3::splat(0.0), |a, (x, _)| a + *x);
    let m = whole.cross(over);
    let l = m.length();
    if !(l > 0.0 && l.is_finite()) {
        return false;
    }
    let m = m * (1.0 / l);
    rows.iter().all(|steps| {
        // each coefficient of degree 5, times its binomial, and its rounding
        let mut c = [(0.0_f64, 0.0_f64); 6];
        for (i, ((x, ex), bi)) in steps.iter().zip(TWO).enumerate() {
            for (j, ((y, ey), bj)) in wide.iter().zip(THREE).enumerate() {
                if let Some((sum, off)) = c.get_mut(i + j) {
                    let (lx, ly) = (x.length(), y.length());
                    *sum += bi * bj * x.cross(*y).dot(m);
                    *off += bi * bj * (ex * (ly + ey) + lx * ey + 16.0 * f64::EPSILON * lx * ly);
                }
            }
        }
        for ((sum, off), by) in c.iter_mut().zip(FIVE) {
            *sum /= by;
            *off /= by;
        }
        let off = c.iter().fold(0.0_f64, |m, (_, off)| m.max(*off));
        over_all(c.map(|(sum, _)| sum), off, HALVINGS)
    })
}

/// Whether the polynomial of degree 5 of Bernstein coefficients `c` is over `off` all along,
/// read over halves of its span down to `depth` halvings; `false` where that does not say.
fn over_all(c: [f64; 6], off: f64, depth: u32) -> bool {
    if c.iter().all(|&x| x > off) {
        return true;
    }
    let [first, .., last] = c;
    if depth == 0 || first <= off || last <= off {
        return false;
    }
    // de Casteljau at the middle: the first half's coefficients are the rows' firsts, the second's
    // their lasts, each a mean of `c`, off by no more than its rounding
    let (mut row, mut near, mut far) = (c, c, c);
    for k in 1..6 {
        for i in 0..6 - k {
            if let Some([a, b]) = row.get_mut(i..i + 2) {
                *a = 0.5 * (*a + *b);
            }
        }
        let at = |i: usize| row.get(i).copied().unwrap_or(f64::NAN);
        let (a, b) = (at(0), at(5 - k));
        if let Some(x) = near.get_mut(k) {
            *x = a;
        }
        if let Some(x) = far.get_mut(5 - k) {
            *x = b;
        }
    }
    let most = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let off = off + 5.0 * f64::EPSILON * most;
    over_all(near, off, depth - 1) && over_all(far, off, depth - 1)
}
