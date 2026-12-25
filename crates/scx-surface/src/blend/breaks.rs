// Written for solidcorex. Apache-2.0.
//! Where a blend's data may not be proved across: one set of break points for the net, the
//! rails and the march that makes them.
//!
//! A span's certificate reads a Hermite remainder, so the functions it bounds have to be
//! smooth inside it. Three things end that:
//!
//! - **An interior knot of a NURBS spine** ([`spine_knots`]). The station's system is a
//!   function of the spine's point and tangent, so the sections and the feet have one
//!   polynomial piece's derivatives below the knot and another's above it. Every span ends
//!   there, and an end at one reads each side's own series.
//! - **A line where an analytic support's formulas change** ([`homes`]), a quarter turn's. The
//!   feet's points run on smoothly across it, and their parameters do not: the parameter is
//!   only `C1` there. The net stores points and is not concerned. A rail's proof reads the
//!   arc's formula on past the line and adds what the parameter moves by
//!   ([`HomeArc::moved`]).
//! - **An interior knot line of a NURBS support**. Past it the home piece's polynomial is
//!   another surface, so a box that leaves the piece is refused ([`leaves_piece`]) and the
//!   crossing is a joint ([`super::RailJoint`]). Along a direction the net repeats in, each copy's
//!   knots and the cut between two copies are such lines too ([`knots`]).

use scx_curve::arcs::HomeArc;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{KnotLine as KnotLineAt, NurbsSurface, ParamAxis};

use super::spine::Spine;
use super::{Blend, KnotLine, station};
use crate::Surface;
use crate::patch::Patch;
use crate::procedural::base;

/// The knot lines of `n` along `axis` strictly between `lo` and `hi`, increasing, each once: the
/// interior knots, and along a direction with a period, where the range leaves the domain, those
/// of each copy there with the cut between two copies ([`NurbsSurface::knot_lines`], row
/// `PF7502`). The cut is where one end piece's polynomial ends and the other's begins, as an
/// interior knot is: a net need not be smooth there, and its formula is another one past it.
///
/// A range that long that it holds two cuts ([`holds_cuts`]) is asked for no lines: it would
/// list every copy's. `None` where the lines cannot be told ([`NurbsSurface::knot_lines`]): not
/// the same as no line.
pub(super) fn knots(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    lo: f64,
    hi: f64,
) -> Option<impl DoubleEndedIterator<Item = f64>> {
    let kv = n.knot_vector(axis);
    let (d, knots) = (kv.domain(), kv.knots());
    let copies = n.period(axis).is_some() && (lo < d.min() || hi > d.max());
    let lines: Vec<f64> = if copies {
        n.knot_lines(axis, lo, hi)?.map(|l| l.at).collect()
    } else {
        Vec::new()
    };
    let from = knots.partition_point(|&k| k <= lo.max(d.min()));
    let to = knots.partition_point(|&k| k < hi.min(d.max())).max(from);
    let inside = knots.get(from..to).filter(|_| !copies).unwrap_or(&[]);
    Some(
        inside
            .iter()
            .enumerate()
            .filter(|&(i, k)| i == 0 || inside.get(i - 1) != Some(k))
            .map(|(_, &k)| k)
            .chain(lines),
    )
}

/// Whether the range between `a` and `b` is two periods of `n` long along `axis` or longer, or has
/// no length: it holds two cuts or more, and no piece.
pub(super) fn holds_cuts(n: &NurbsSurface<3>, axis: ParamAxis, a: f64, b: f64) -> bool {
    let long = (b - a).abs();
    n.period(axis)
        .is_some_and(|p| long.is_nan() || long >= 2.0 * p)
}

/// The knot lines of `n` along `axis` within the pin's margin of `x` ([`station::on_knot`]),
/// increasing: the interior knots', and a copy's or a cut where the direction has a period. None
/// where the lines cannot be told, which proves nothing: no span is found there either
/// ([`NurbsSurface::copy_span`]), so every enclosure of the foot is refused.
pub(super) fn lines_near(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    x: f64,
) -> impl Iterator<Item = KnotLineAt> {
    let d = n.knot_vector(axis).domain();
    let repeats = n.period(axis).is_some();
    let inner = move |k: f64| repeats || (d.min() < k && k < d.max());
    // twice the margin at `x` holds the margin of every line by it
    let by = 2.0 * station::on_knot(x);
    n.knot_lines(axis, x - by, x + by)
        .into_iter()
        .flatten()
        .filter(move |l| inner(l.at) && (x - l.at).abs() <= station::on_knot(l.at))
}

/// The knot line of `n` that stands at `k` along `axis`, `k` one of its lines; `None` where it is
/// none, or cannot be told.
pub(super) fn line_at(n: &NurbsSurface<3>, axis: ParamAxis, k: f64) -> Option<KnotLineAt> {
    n.knot_lines(axis, k.next_down(), k.next_up())?
        .find(|l| l.at == k)
}

/// The interior knots of `spine` strictly between `lo` and `hi`, increasing, each once; none
/// for a spine of one formula.
pub(super) fn spine_knots(spine: &Spine, lo: f64, hi: f64) -> impl DoubleEndedIterator<Item = f64> {
    spine.breaks(lo, hi).into_iter()
}

/// Whether the box `u x v` runs past the domain of NURBS `s` along either axis; an analytic
/// kind has no domain to run past. Past it the support is its end piece's polynomial
/// continued ([`super::station::in_piece`]).
pub(super) fn past_domain(s: &Surface, u: Ivl, v: Ivl) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    [(ParamAxis::U, u), (ParamAxis::V, v)]
        .into_iter()
        .any(|(axis, x)| {
            let d = n.knot_vector(axis).domain();
            !(x.lo >= d.min() && x.hi <= d.max())
        })
}

/// Whether `to` is past an interior knot line of `s` from the piece holding `from`, along
/// either axis. The piece is taken from above at a line, as a station's is. Past the domain's
/// end the end piece is the surface, and a kind with one parametrisation has no pieces.
pub(super) fn leaves_piece(s: &Surface, from: Point2, to: Point2) -> bool {
    leaves_piece_on(s, from, to, [false; 2])
}

/// [`leaves_piece`], except along an axis where `on_line` holds: `from` stands on a knot
/// line there and its piece is read on past that line, so crossing that one line is not
/// leaving the piece (a foot on a line, read on the side the pin's `sm_SidedSpan` takes,
/// row PF4559); any other line still is.
pub(super) fn leaves_piece_on(s: &Surface, from: Point2, to: Point2, on_line: [bool; 2]) -> bool {
    leaves_piece_but(s, from, to, on_line, None)
}

/// [`leaves_piece_on`], the box's end on the line `beside` (an axis and its place) not taken as near
/// it: for a caller that reads the pieces of both its sides over the whole box.
pub(super) fn leaves_piece_but(
    s: &Surface,
    from: Point2,
    to: Point2,
    on_line: [bool; 2],
    beside: Option<(ParamAxis, f64)>,
) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    let [on_u, on_v] = on_line;
    [
        (ParamAxis::U, from.x, to.x, on_u),
        (ParamAxis::V, from.y, to.y, on_v),
    ]
    .into_iter()
    .any(|(axis, a, b, on)| {
        let other = |k: &f64| !(on && *k == a);
        !a.is_finite()
            || b.is_nan()
            || holds_cuts(n, axis, a, b)
            || if b < a {
                knots(n, axis, b, a.next_up()).is_none_or(|mut ks| ks.any(|k| other(&k)))
            } else {
                knots(n, axis, a, b).is_none_or(|mut ks| ks.any(|k| other(&k)))
            }
            || by_a_rounded_line(n, axis, [a.min(b), a.max(b)], |k| {
                (on && k == a) || beside == Some((axis, k))
            })
    })
}

/// Whether the box `[lo, hi]` of `n` along `axis` comes nearer a line it does not cross than the line
/// is rounded by as written ([`NurbsSurface::line_off`], row `PF7502`): part of it may be the
/// surface's next piece, though it stops short of the line. The lines `but` holds of are passed over,
/// and a cut piece's two ends are none, past which it is read on. Only the copies of a net with a
/// period have such lines.
fn by_a_rounded_line(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    [lo, hi]: [f64; 2],
    but: impl Fn(f64) -> bool,
) -> bool {
    let of = n.formula();
    if of.period(axis).is_none() {
        return false;
    }
    let d = of.knot_vector(axis).domain();
    let size = d.min().abs().max(d.max().abs()) + lo.abs().max(hi.abs());
    // more than any line is off
    let by = 16.0 * f64::EPSILON * size;
    if n.period(axis).is_some() && d.min() < lo - by && hi + by < d.max() {
        return false;
    }
    [lo, hi].iter().any(|&end| {
        knots(n, axis, end - by, end + by).is_none_or(|ks| {
            ks.filter(|&k| !but(k)).any(|k| match n.line_off(axis, k) {
                Some(off) => off > 0.0 && k - off <= hi && lo <= k + off,
                None => true,
            })
        })
    })
}

/// How far the line at `k` that the unknown `q` (`u1, v1, u2, v2`) of `blend` crosses may be from
/// where it is written ([`NurbsSurface::line_off`]); without bound where that is not known.
pub(super) fn slip(blend: &Blend, q: usize, k: f64) -> f64 {
    let axis = if q.is_multiple_of(2) {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    match blend.supports().get(q / 2).map(super::Support::surface) {
        Some(Surface::Nurbs(n)) if n.formula().period(axis).is_some() => {
            n.line_off(axis, k).unwrap_or(f64::INFINITY)
        }
        _ => 0.0,
    }
}

/// How many times as far from a knot line a foot must be after a step as before it to have
/// left the line behind ([`Blend::leaves_line_behind`]). A step halved until its span's box is
/// clear of a line behind is at least half the longest that would be: where the box reaches
/// back no further than its own step, the foot goes half the distance it started at, or more.
const LEAVES: f64 = 1.5;

/// Whether from `a` to `b` the distance to a knot line of `n` along `axis` ([`knots`]) on `a`'s near side grows
/// by at least [`LEAVES`]: the knot last passed, the nearest behind the step.
fn grows_from_a_knot(n: &NurbsSurface<3>, axis: ParamAxis, a: f64, b: f64) -> bool {
    // along a direction with a period one lies within a period behind
    let far = n.period(axis).unwrap_or(f64::INFINITY);
    let behind = if b > a {
        knots(n, axis, a - far, a.next_up()).and_then(|mut ks| ks.next_back())
    } else if b < a {
        knots(n, axis, a.next_down(), a + far).and_then(|mut ks| ks.next())
    } else {
        None
    };
    behind.is_some_and(|k| (b - k).abs() >= LEAVES * (a - k).abs())
}

/// The part of the box `u x v` on the piece of `s` holding `from` ([`leaves_piece`]'s): the
/// box itself for a kind with one parametrisation. `None` where none of it is there, or the lines
/// by it cannot be told.
pub(super) fn on_piece(s: &Surface, from: Point2, u: Ivl, v: Ivl) -> Option<[Ivl; 2]> {
    let Surface::Nurbs(n) = s else {
        return Some([u, v]);
    };
    let cut = |axis: ParamAxis, a: f64, x: Ivl| {
        // the lines by `a` that the box reaches; along a direction with a period one lies within
        // a period of `a`
        let far = n.period(axis).unwrap_or(f64::INFINITY);
        let lo = knots(n, axis, x.lo.max(a - far), a.next_up())?.next_back();
        let hi = knots(n, axis, a, x.hi.min(a + far))?.next();
        // short of a line that rounds by as much ([`by_a_rounded_line`])
        let short = |k: f64| {
            let off = n.formula().period(axis).and_then(|_| n.line_off(axis, k));
            off.filter(|&off| off > 0.0 && k != a)
        };
        let lo = lo.map(|k| short(k).map_or(k, |off| (k + off).next_up().next_up()));
        let hi = hi.map(|k| short(k).map_or(k, |off| (k - off).next_down().next_down()));
        let (lo, hi) = (
            x.lo.max(lo.unwrap_or(f64::NEG_INFINITY)),
            x.hi.min(hi.unwrap_or(f64::INFINITY)),
        );
        (lo <= hi).then(|| Ivl::new(lo, hi))
    };
    Some([cut(ParamAxis::U, from.x, u)?, cut(ParamAxis::V, from.y, v)?])
}

/// Whether a knot line of `n` along `axis`, `times` its knot's multiplicity, is one where the
/// second partials may differ on the line's two sides: where it is at most `C1`,
/// its multiplicity plus two above the degree. The round's centre is `S + r n`, and the
/// normal's derivative reads `S`'s second partials, so across such a line the feet's uv
/// derivative along `t` may take two values though the rail runs on smoothly on the surface:
/// a face's rim, past which its support runs on as its ruled extension, or a simple knot of a
/// quadratic support (t2 1218zzBQ, row PF5616). The cut of a net with a period is one: nothing
/// but the points is proved to agree there.
fn creased(n: &NurbsSurface<3>, axis: ParamAxis, line: KnotLineAt) -> bool {
    line.times + 2 > n.degree(axis)
}

/// Per unknown (`u1, v1, u2, v2`), the interior knot of its NURBS support nearest the
/// foot's coordinate in `x` within the pin's margin ([`super::station::on_knot`], the pin's
/// `sm_FeetOnKnots`), and whether its line is a crease ([`creased`]: the feet's derivative
/// along `t` may take two values there, one per piece). A coordinate equal to a knot is
/// within the margin. `None` where no knot is that near (row PF5616, t2 1218zzDV).
///
/// Scope (t2 1218zzEV): ONE line per coordinate, the nearest; [`super::Blend::feet_sides`]
/// classifies the foot against it alone, and an identified contact may name another line
/// for its unknown in its place. Other knots within the margin are not classified: the
/// enclosures still refuse a box that meets one of them ([`super::station::offsets_on`]
/// reads each foot in its home span, past the classified line only), so they guard the
/// home span rather than choose a piece.
pub(super) fn knots_near(blend: &Blend, x: [f64; 4]) -> [Option<(f64, bool)>; 4] {
    let mut out = [None; 4];
    for (s, support) in blend.supports().iter().enumerate() {
        let Surface::Nurbs(n) = support.surface() else {
            continue;
        };
        for (c, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
            let i = 2 * s + c;
            let a = at(x, i);
            let nearest =
                lines_near(n, axis, a).min_by(|p, q| (a - p.at).abs().total_cmp(&(a - q.at).abs()));
            if let (Some(line), Some(slot)) = (nearest, out.get_mut(i)) {
                *slot = Some((line.at, creased(n, axis, line)));
            }
        }
    }
    out
}

/// Whether the knot line `k` of unknown `i`'s support is a crease ([`creased`]), or cannot be told
/// not to be.
pub(super) fn is_crease(blend: &Blend, i: usize, k: f64) -> bool {
    let Some(Surface::Nurbs(n)) = blend.supports().get(i / 2).map(super::Support::surface) else {
        return false;
    };
    let axis = if i.is_multiple_of(2) {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    match n.knot_lines(axis, k.next_down(), k.next_up()) {
        Some(mut lines) => lines.any(|l| l.at == k && creased(n, axis, l)),
        None => true,
    }
}

/// The knot lines of `n` along `axis` strictly between `lo` and `hi` across which the surface is at
/// most `C1` ([`creased`]), increasing, each once: inside the domain, and along a direction with a
/// period on its copies and at the cuts too, as [`knots`] lists them. Where they cannot be told none
/// is given: a caller places a cut by them, and a span over such a range is refused
/// ([`leaves_piece_on`]).
// perf: inside the domain found by halving, so a traced wall's many knots are not read for one span
fn creases_between(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let kv = n.knot_vector(axis);
    let (d, p, ks) = (kv.domain(), kv.degree(), kv.knots());
    if n.period(axis).is_some() && (lo < d.min() || hi > d.max()) {
        if holds_cuts(n, axis, lo, hi) {
            return Vec::new();
        }
        return (n.knot_lines(axis, lo, hi).into_iter().flatten())
            .filter(|&l| creased(n, axis, l))
            .map(|l| l.at)
            .collect();
    }
    let (lo, hi) = (lo.max(d.min()), hi.min(d.max()));
    ks.get(ks.partition_point(|&k| k <= lo)..ks.partition_point(|&k| k < hi))
        .unwrap_or_default()
        .chunk_by(|a, b| a == b)
        .filter(|run| run.len() + 2 > p)
        .filter_map(|run| run.first().copied())
        .collect()
}

/// The first unknown (`u1, v1, u2, v2`) that passes a crease of its NURBS support between the
/// feet `a` and `b`, clear of it at both by the pin's margin ([`super::station::on_knot`]), with
/// the crease's knot: the nearest to `a`, of those not in `known`.
pub(super) fn crease_passed(
    blend: &Blend,
    a: [f64; 4],
    b: [f64; 4],
    known: &[(usize, f64)],
) -> Option<(usize, f64)> {
    let clear = |x: f64, k: f64| (x - k).abs() > station::on_knot(k);
    (0..4).find_map(|i| {
        let Surface::Nurbs(n) = blend.supports().get(i / 2)?.surface() else {
            return None;
        };
        let axis = if i % 2 == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let (xa, xb) = (at(a, i), at(b, i));
        creases_between(n, axis, xa.min(xb), xa.max(xb))
            .into_iter()
            .filter(|&k| clear(xa, k) && clear(xb, k) && !known.contains(&(i, k)))
            .min_by(|p, q| (xa - p).abs().total_cmp(&(xa - q).abs()))
            .map(|k| (i, k))
    })
}

/// Whether a foot of `x` stands on a crease of its NURBS support, within the pin's margin
/// ([`super::station::on_knot`]).
pub(super) fn on_a_crease(blend: &Blend, x: [f64; 4]) -> bool {
    (0..4).any(|i| {
        let Some(Surface::Nurbs(n)) = blend.supports().get(i / 2).map(super::Support::surface)
        else {
            return false;
        };
        let axis = if i % 2 == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let x = at(x, i);
        // twice the margin at `x` holds every knot whose own margin holds `x`
        let near = 2.0 * station::on_knot(x);
        creases_between(n, axis, x - near, x + near)
            .iter()
            .any(|&k| (x - k).abs() <= station::on_knot(k))
    })
}

/// `x`'s `i`th value (`NaN` past its end).
fn at(x: [f64; 4], i: usize) -> f64 {
    x.get(i).copied().unwrap_or(f64::NAN)
}

/// The net's first span ends strictly between `lo` and `hi`, increasing, each once: the
/// spine's breaks ([`spine_knots`]: a NURBS spine's interior knots, and a joined spine's
/// joints whatever its pieces' kinds, row `PF2489`) and its own domain's ends where it has
/// them (row `PF1988`). The end piece's
/// polynomial is the spine past its domain, so no proof needs a domain end; the net still
/// cuts there (where the round leaves its own edge), and a rail joint met within a box
/// holding one is placed on it, so no span of the net is a sliver.
pub(super) fn net_breaks(spine: &Spine, lo: f64, hi: f64) -> Vec<f64> {
    let [start, end] = spine.ends();
    let inside = |t: f64| lo < t && t < hi;
    let mut out: Vec<f64> = start.filter(|&t| inside(t)).into_iter().collect();
    out.extend(spine_knots(spine, lo, hi));
    out.extend(end.filter(|&t| inside(t)));
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// Whether `t` is an interior knot of `spine`: the two sides' series are then of two
/// polynomials.
pub(super) fn at_spine_knot(spine: &Spine, t: f64) -> bool {
    spine_knots(spine, t.next_down(), t.next_up())
        .next()
        .is_some()
}

/// The one-sided difference at `t` of values `x` there, `near` at `t + h` and `far` at
/// `t + 2h` (`h` negative for the side below): of the second order, `(-3 x + 4 near - far) /
/// 2h`, or of the first, `(near - x) / h`, where the farther value was not found. `combine`
/// sums its rows by their weights and divides by its step. How a sampled derivative is read
/// at or by a spine knot, on one piece only, where a central difference would mix the two
/// pieces' derivatives (rows PF4398 for the net's knots, PF4411 for the trace's rail knots).
pub(super) fn one_sided<T>(
    x: &T,
    near: &T,
    far: Option<&T>,
    h: f64,
    combine: impl Fn(&[(&T, f64)], f64) -> T,
) -> T {
    match far {
        Some(f) => combine(&[(x, -3.0), (near, 4.0), (f, -1.0)], 2.0 * h),
        None => combine(&[(x, -1.0), (near, 1.0)], h),
    }
}

/// The part of the tolerance two breaks of a spine stand apart by at most to be one break: what
/// a sampled row between them would be off by is less than that times the turn there.
const ONE_BREAK: f64 = 0.01;

/// Whether the breaks of the spine at `a` and `b` are one to a sampled trace or net: the whole of
/// the spine between them is within [`ONE_BREAK`] of the tolerance long, by the largest speed it can
/// have there, so it does not go out and come back beside its start. Nor may they stand apart by a
/// part of the parameter a span could be shaped over: by `tolerance` of the spine's own domain at
/// most, wherever that domain starts (of 1 where the spine has no ends).
pub(super) fn one_break(spine: &Spine, a: f64, b: f64, tolerance: f64) -> bool {
    if a == b {
        return true;
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let domain = match spine.ends() {
        [Some(from), Some(to)] => to - from,
        _ => 1.0,
    };
    let short = ONE_BREAK * tolerance;
    // perf: the two points first, as most breaks stand clear of each other
    if hi - lo > tolerance * domain || (spine.point(a) - spine.point(b)).length() > short {
        return false;
    }
    let [d] = spine.enclose_jet_over(lo, hi).d;
    let speed = (d.x * d.x + d.y * d.y + d.z * d.z).hi.sqrt().next_up();
    let run = (Ivl::from(hi) - Ivl::from(lo)) * Ivl::from(speed);
    // the pieces a joint between them parts stand apart there
    let mut parted = Ivl::from(0.0);
    for (joint, gap) in spine.joints().into_iter().zip(spine.gaps()) {
        if lo < joint && joint < hi {
            parted = parted + Ivl::from(gap);
        }
    }
    (run + parted).hi <= short
}

/// Whether the spine's second derivative is one value at `t`: at an interior knot of degree
/// `p` and multiplicity `m` the derivatives up to the `p - m`th are. The feet are a function
/// of the spine's point and tangent, so their derivative along it is then one value too.
fn turns_smoothly(spine: &Spine, t: f64) -> bool {
    !at_spine_knot(spine, t) || spine.smooth_at(t)
}

/// Per unknown (`u1, v1, u2, v2`), the arc whose formula a box about `x` is read with; `None`
/// where the direction has one formula or is a NURBS surface's.
pub(super) fn homes(blend: &Blend, x: [f64; 4]) -> [Option<HomeArc>; 4] {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = x;
    let arc = |s: &super::Support, axis, at| base::arcs(s.surface(), axis).map(|a| a.home(at));
    [
        arc(s1, ParamAxis::U, u1),
        arc(s1, ParamAxis::V, v1),
        arc(s2, ParamAxis::U, u2),
        arc(s2, ParamAxis::V, v2),
    ]
}

/// The box `x` of feet's parameters and their rates `dx`, enclosed with the arcs `from`, with
/// the arcs `to` ([`homes`]); `None` where a direction's two arcs do not meet.
pub(super) fn carried(
    to: [Option<HomeArc>; 4],
    from: [Option<HomeArc>; 4],
    mut x: [Ivl; 4],
    mut dx: [Ivl; 4],
) -> Option<([Ivl; 4], [Ivl; 4])> {
    for (((h, o), x), dx) in to.iter().zip(&from).zip(&mut x).zip(&mut dx) {
        if let (Some(h), Some(o)) = (h, o)
            && h != o
        {
            (*x, *dx) = h.carry(*o, *x, *dx)?;
        }
    }
    Some((x, dx))
}

/// Whether the box `inner` lies in `outer`.
pub(super) fn within(inner: [Ivl; 4], outer: [Ivl; 4]) -> bool {
    inner
        .iter()
        .zip(&outer)
        .all(|(i, o)| o.lo <= i.lo && i.hi <= o.hi)
}

/// An end foot placed on the knot line its run arrives at ([`Blend::end_on_line`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndOnLine {
    /// The foot's parameters, on the line.
    pub foot: Point2,
    /// The farthest its point stands from the end's points, rounded up, in mm: what the
    /// foot's reading and its move are out by together. It is spent from the allowance the
    /// end was placed within, so the closing piece has only the rest.
    pub off: f64,
}

impl Blend {
    /// The foot `foot` of a run's end on support `support`, read by inversion, on the interior
    /// knot line the run arrives at from the foot `from`; `None` where the foot is to be kept
    /// as it was read (row PF6047).
    ///
    /// An end standing on a knot line is read on it only to the inversion's rounding, which
    /// can put it a unit in the last place past the line, off the piece the run arrives on, and
    /// the closing piece ([`Blend::tangent_close`]) is then refused for a crossing the run does
    /// not make. The pin reads such a foot on the side it moves in (`sm_FeetOnKnots`) and moves
    /// nothing; here its margin (`1e-9 (1 + |k|)`) only finds the lines the foot may stand on.
    /// It is a length of the parameter, not of space: it can hold a whole patch. So a
    /// coordinate is moved only where all of these name one line:
    ///
    /// - the run crosses that line and no other on its way to the foot (a foot short of a line
    ///   is on its piece already, and one past the domain's end is on the end piece, which runs
    ///   on there: neither is moved);
    /// - the line is within the margin;
    /// - no other line within the margin at or past the foot, a domain's end included, may be
    ///   the end's too. One is ruled out only where it is proved farther than the allowance
    ///   `within` from one of `ends` (a lower distance, [`station::clearance`]): one whose
    ///   enclosure straddles the allowance, or has no enclosure, leaves the foot as read. Where
    ///   the foot is past a line along both parameters each rival is asked with the other
    ///   parameter as read, on its line and on each of its rivals: a line too far off beside
    ///   the foot as read may be near the end once the other parameter is placed;
    /// - the foot with every such coordinate moved stands, read on the piece the run arrives
    ///   on, less than `within` from each of `ends`, the points the end is meant to be at.
    #[must_use]
    pub fn end_on_line(
        &self,
        support: usize,
        from: Point2,
        foot: Point2,
        ends: [Point3; 2],
        within: f64,
    ) -> Option<EndOnLine> {
        let s = self.supports().get(support)?.surface();
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let side = |a: f64, x: f64| {
            if x < a {
                Approach::Above
            } else {
                Approach::Below
            }
        };
        let sides = [side(from.x, foot.x), side(from.y, foot.y)];
        let point = |uv: Point2| {
            let jet = Patch::at_from(s, uv, sides)?.jet1(Ivl::from(uv.x), Ivl::from(uv.y))?;
            Some(jet.p)
        };
        // the end may stand at `uv`: not proved farther than the allowance from either point
        let may_be = |uv: Point2| {
            point(uv).is_none_or(|p| !ends.iter().any(|&e| station::clearance(p, e) > within))
        };
        let off = |uv: Point2| {
            let p = point(uv)?;
            let [a, b] = ends.map(|e| station::reach(p, e));
            (a.is_finite() && b.is_finite()).then_some(a.max(b))
        };
        // the coordinate on the one line crossed, and that line's rivals; as read, with none,
        // where no line is crossed
        let line = |axis: ParamAxis, a: f64, x: f64| {
            if holds_cuts(n, axis, a, x) {
                return None;
            }
            let mut crossed = knots(n, axis, a.min(x), a.max(x))?;
            let Some(k) = crossed.next() else {
                return Some((x, Vec::new()));
            };
            let near = |q: f64| (x - q).abs() <= station::on_knot(q);
            if crossed.next().is_some() || !near(k) {
                return None;
            }
            let past = |q: f64| if x < a { q <= x } else { q >= x };
            // twice the margin at the foot holds the margin of every line by it
            let by = 2.0 * station::on_knot(x);
            let rivals: Vec<f64> = n
                .knot_lines(axis, x - by, x + by)?
                .map(|l| l.at)
                .filter(|&q| past(q) && near(q))
                .collect();
            Some((k, rivals))
        };
        let (u, past_u) = line(ParamAxis::U, from.x, foot.x)?;
        let (v, past_v) = line(ParamAxis::V, from.y, foot.y)?;
        let rival = past_u.iter().any(|&q| {
            [foot.y, v]
                .iter()
                .chain(&past_v)
                .any(|&y| may_be(Point2::new(q, y)))
        }) || past_v
            .iter()
            .any(|&q| [foot.x, u].iter().any(|&x| may_be(Point2::new(x, q))));
        if rival {
            return None;
        }
        let on = Point2::new(u, v);
        if on == foot {
            return None;
        }
        let off = off(on)?;
        (off < within).then_some(EndOnLine { foot: on, off })
    }

    /// The one interior knot line of a NURBS support that the feet cross from `from` to `to`
    /// (each line between them, ends included); `None` for none, more than one, or where they cannot be
    /// told.
    #[must_use]
    pub fn crossed_line(&self, from: [Point2; 2], to: [Point2; 2]) -> Option<KnotLine> {
        let mut found = None;
        for (support, (s, (a, b))) in self.supports().iter().zip(from.iter().zip(&to)).enumerate() {
            let Surface::Nurbs(n) = s.surface() else {
                continue;
            };
            for (axis, p, q) in [(ParamAxis::U, a.x, b.x), (ParamAxis::V, a.y, b.y)] {
                let (lo, hi) = (p.min(q).next_down(), p.max(q).next_up());
                if holds_cuts(n, axis, lo, hi) {
                    return None;
                }
                for knot in knots(n, axis, lo, hi)? {
                    if found.is_some() {
                        return None;
                    }
                    found = Some(KnotLine {
                        support,
                        axis,
                        knot,
                    });
                }
            }
        }
        found
    }

    /// Whether the feet leave the pieces of the supports they lie on from `from` to `to`: an
    /// interior knot line of a NURBS support is between. A span is proved on one piece.
    #[must_use]
    pub fn crosses_line(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        self.supports()
            .iter()
            .zip(from.iter().zip(&to))
            .any(|(s, (a, b))| leaves_piece(s.surface(), *a, *b))
    }

    /// Whether a foot leaves an interior knot line of its NURBS support behind from `from` to
    /// `to`: along one axis its distance to the line, in the support's own parameter, grows
    /// by at least [`LEAVES`]. This does not bound how many steps in a row do: each may leave
    /// another line, along another axis or on the other support. The march's own limits do.
    #[must_use]
    pub fn leaves_line_behind(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        self.supports()
            .iter()
            .zip(from.iter().zip(&to))
            .any(|(s, (a, b))| {
                let Surface::Nurbs(n) = s.surface() else {
                    return false;
                };
                [(ParamAxis::U, a.x, b.x), (ParamAxis::V, a.y, b.y)]
                    .into_iter()
                    .any(|(axis, a, b)| grows_from_a_knot(n, axis, a, b))
            })
    }

    /// The first interior knot of the spine strictly between `from` and `to`, going from
    /// `from`: a rail span ends there ([`Blend::rail_span`]).
    #[must_use]
    pub fn spine_knot_between(&self, from: f64, to: f64) -> Option<f64> {
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to));
        if from <= to {
            inside.next()
        } else {
            inside.next_back()
        }
    }

    /// The first interior knot of the spine strictly between `from` and `to`, going from
    /// `from`, at which the feet's derivative takes two values ([`Blend::feet_turn_smoothly`]
    /// fails): where a sampled rail span ends (row PF4411), as across one a cubic Hermite
    /// span cannot follow the feet.
    #[must_use]
    pub fn turning_knot_between(&self, from: f64, to: f64) -> Option<f64> {
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to))
            .filter(|&k| !turns_smoothly(self.spine(), k));
        if from <= to {
            inside.next()
        } else {
            inside.next_back()
        }
    }

    /// [`Blend::turning_knot_between`], a knot that is one break with `from` passed over: a span
    /// from it to the knot would be a sliver, its slopes the rounding of its feet (row `PF1992`).
    #[must_use]
    pub fn turning_knot_ahead(&self, from: f64, to: f64, tolerance: f64) -> Option<f64> {
        let ahead = |k: &f64| {
            !turns_smoothly(self.spine(), *k) && !one_break(self.spine(), from, *k, tolerance)
        };
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to));
        if from <= to {
            inside.find(ahead)
        } else {
            inside.rfind(ahead)
        }
    }

    /// Whether the spine's points at `a` and `b` are one break to a sampled trace within
    /// `tolerance`.
    #[must_use]
    pub fn one_spine_break(&self, a: f64, b: f64, tolerance: f64) -> bool {
        one_break(self.spine(), a, b, tolerance)
    }

    /// Whether the feet's derivative along the spine is one value at `t`, so that a rail's
    /// knot there serves the spans on both sides ([`Blend::rail_knot_across`]).
    pub(super) fn feet_turn_smoothly(&self, t: f64) -> bool {
        turns_smoothly(self.spine(), t)
    }

    /// Whether `t` is an interior knot of the spine: a rail's knot there has two sides
    /// ([`Blend::rail_knot`]).
    #[must_use]
    pub fn at_spine_knot(&self, t: f64) -> bool {
        at_spine_knot(self.spine(), t)
    }

    /// The first line where a support's formulas change that the feet cross from `from` to
    /// `to` (`u1, v1, u2, v2`), by the share of the way along a straight run: the unknown, its
    /// value on the line and the length of the arcs there. Lines within `near` of an arc from
    /// `from` are passed over. It is where a march aims a span's end, and no proof rests on it.
    #[must_use]
    pub fn formula_line_between(
        &self,
        from: [f64; 4],
        to: [f64; 4],
        near: f64,
    ) -> Option<(usize, f64, f64)> {
        let [s1, s2] = self.supports();
        let axes = [
            (s1, ParamAxis::U),
            (s1, ParamAxis::V),
            (s2, ParamAxis::U),
            (s2, ParamAxis::V),
        ];
        let mut best: Option<(f64, (usize, f64, f64))> = None;
        for (i, (((s, axis), a), b)) in axes.into_iter().zip(from).zip(to).enumerate() {
            let Some(arcs) = base::arcs(s.surface(), axis) else {
                continue;
            };
            let l = arcs.span();
            let clear = near * l;
            let lines = if b > a {
                arcs.breaks(a + clear, b)
            } else {
                arcs.breaks(b, a - clear)
            };
            for line in lines.into_iter().flatten() {
                let share = (line - a) / (b - a);
                if share > 0.0 && share < 1.0 && best.is_none_or(|(s, _)| share < s) {
                    best = Some((share, (i, line, l)));
                }
            }
        }
        best.map(|(_, l)| l)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    use super::{grows_from_a_knot, leaves_piece, leaves_piece_on, one_break};
    use crate::Surface;
    use crate::blend::Spine;

    /// t2 1245A point 4: a line along `x` with, in a parameter span
    /// of 1e-5, a peak of height `out` that comes back beside its start. Its ends are one break only where
    /// the peak is no longer than a sliver, on a domain that starts at 0 and on one at 1000 alike.
    #[test]
    fn a_short_span_that_goes_out_and_back_is_no_sliver() {
        let one = |from: f64, out: f64| {
            let [a, b, c] = [1.0, 1.000_005, 1.000_01].map(|k| from + k);
            let kv = KnotVector::new(1, vec![from, from, a, b, c, from + 2.0, from + 2.0]).unwrap();
            let points = vec![
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0 + 5e-9, out, 0.0],
                [10.0 + 1e-8, 0.0, 0.0],
                [20.0, 0.0, 0.0],
            ];
            let curve = NurbsCurve::new(kv, points, None).unwrap();
            let spine = Spine::from(Curve::Nurbs(Arc::new(curve)));
            [one_break(&spine, a, c, 1e-5), one_break(&spine, c, a, 1e-5)]
        };
        for from in [0.0, 1000.0] {
            assert_eq!(one(from, 0.0), [true; 2], "straight, from {from}");
            assert_eq!(one(from, 1e-8), [true; 2], "a rounding out, from {from}");
            assert_eq!(one(from, 1.0), [false; 2], "a millimetre out, from {from}");
            assert_eq!(one(from, 1e-6), [false; 2], "1e-6 out, from {from}");
        }
    }

    /// t2 1261K: the knot `1/4 + e` of a net of period `3/8 + 2e` stands at `-0.875 - 5e` on turn -3
    /// and is written at `-0.875 - 8e`. A box from one float past the written line is partly before
    /// the real one, so it is no one piece's; one clear of it is, and one read on from the line.
    #[test]
    fn a_box_by_a_line_that_rounds_is_not_one_pieces() {
        let e = 0.25 * f64::EPSILON;
        let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
        let heights = [0.0, 1.0, 1.0, 0.0];
        let points = heights
            .iter()
            .flat_map(|&z| [0.0, 1.0].map(|y| [0.0, y, z]));
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, k, 0.3125, p, p]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let at = |u: f64| Point2::new(u, 0.5);
        let line = k + -3.0 * p;
        let near = line.next_up();
        assert!(leaves_piece(&s, at(near), at(near.next_up())));
        assert!(leaves_piece(&s, at(line + 0.01), at(near)));
        assert!(leaves_piece(&s, at(line - 0.01), at(line)));
        assert!(!leaves_piece(&s, at(line + 0.01), at(line + 0.02)));
        assert!(!leaves_piece_on(
            &s,
            at(line),
            at(line + 0.02),
            [true, false]
        ));
        // the net's own knots do not round
        assert!(!leaves_piece(&s, at(k), at(k.next_up())));
        assert!(!leaves_piece(&s, at(0.2), at(k)));
        // too many periods out to tell the lines: no box is known to be one piece's
        for far in [(1_u64 << 53) as f64, -((1_u64 << 53) as f64), 1e300] {
            assert!(leaves_piece(&s, at(far), at(far.next_up())), "{far}");
            assert!(leaves_piece(&s, at(far), at(far)), "{far}");
        }
    }

    /// Row PF7460: a step leaves a knot behind where it ends 1.5 times as far from it, or
    /// starts on it; one toward a knot, along one or away from the domain's own end does not.
    #[test]
    fn a_step_leaves_the_knot_behind_it() {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let rows = [0.0, 1.0, 2.0, 3.0];
        let points = rows.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let n = NurbsSurface::new(
            kv,
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        let g = |a: f64, b: f64| grows_from_a_knot(&n, ParamAxis::U, a, b);
        assert!(g(1.25, 1.375) && !g(1.25, 1.3125));
        assert!(g(0.75, 0.625) && !g(0.75, 0.6875));
        assert!(g(1.0, 1.0_f64.next_up()) && !g(1.0, 1.0));
        assert!(!g(1.5, 1.75 - 0.125) && !g(0.25, 0.75) && !g(2.75, 2.5));
        // steps away from one fixed knot reach a length of 1 in a number of them that grows with
        // the logarithm of how near it the first began: 90 from one unit in the last place
        let (mut a, mut n) = (1.0_f64.next_up(), 0);
        while a < 2.0 {
            a = 1.0 + 1.5 * (a - 1.0);
            n += 1;
        }
        assert!(n <= 90, "{n}");
    }
}
