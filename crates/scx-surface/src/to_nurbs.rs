// Written for solidcorex. Apache-2.0.
//! The exact rational image of an analytic kind over a bounded extent (research 63 §4.2,
//! §4.8; D4, D13).
//!
//! Every kind is a tensor product of its two directions: a length is degree 1 (the parameter
//! itself), an angle the rational quadratic arcs of [`Arcs::bezier`]. The control point at
//! `(i, j)` is the kind's own formula `O + f D + g Z` at the directions' control values,
//! which is exact because the formula is affine in each direction's homogeneous point, and
//! the weight is the product of the directions' weights. So the image keeps the kind's uv:
//! at the same `uv` both give the same point, within the rounding of the control data.
//!
//! The image is exact in the reals and, in doubles, off by the rounding of its control
//! data: a quarter arc in the pin's parameter has middle weight `cos(pi/4)` relative to its
//! ends, which no double holds (63 §4.8).

use std::borrow::Cow;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::norm3_upper;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::error::SurfaceError;
use scx_curve::arcs::Arcs;

/// The most, in radians, the arcs of a net run on past their breaks may be off the definition at
/// the same parameter, along one direction, both ends of it together ([`Arcs::runs_on`]). It is
/// an allowance for that angle alone, given to each direction by itself; the rounding of
/// evaluating the arc comes on top of it.
pub(crate) const SAME_UV: f64 = 4.0 * f64::EPSILON;

/// The share of [`SAME_UV`] of each of a direction's two ends, for a box that encloses a trimmed
/// region ([`crate::Surface::to_nurbs_about`]).
pub(crate) const ABOUT: f64 = 0.5 * SAME_UV;

/// What one direction's extent may be.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Reach {
    /// Any finite extent.
    Any,
    /// At least this value (the cone's apex, opening up).
    AtLeast(f64),
    /// At most this value (the cone's apex, opening down).
    AtMost(f64),
    /// The arcs: at most one period of a turn, or inside the half turn's `[0, 1]`.
    Arcs(Arcs),
    /// The arcs of a parameter that is a length, along points whose coordinates are as large
    /// as the second value: the ends may also run past by the rounding of those coordinates.
    ArcsNear(Arcs, f64),
}

/// One direction of the image: its degree, knots and control values `(c, s, w)`. A length
/// has `(t, 0, 1)`; an angle the unit circle's control point and weight.
pub(crate) struct Dir {
    degree: usize,
    knots: Vec<f64>,
    ctrl: Vec<(f64, f64, f64)>,
}

/// Whether `ext` fits `reach` along `axis`: the converter's own check, which a caller that
/// cuts the extent first ([`crate::Surface::pieces_about`]) makes on the whole extent before
/// it enumerates anything.
///
/// # Errors
///
/// [`SurfaceError::EmptyExtent`] for a single value, [`SurfaceError::OutsideDomain`] for an
/// extent that leaves `reach`.
pub(crate) fn admit(axis: ParamAxis, ext: Extent1d, reach: Reach) -> Result<(), SurfaceError> {
    let (lo, hi) = (ext.min(), ext.max());
    if lo == hi {
        return Err(SurfaceError::EmptyExtent { axis, at: lo });
    }
    let inside = match reach {
        Reach::Any => true,
        Reach::AtLeast(a) => lo >= a,
        Reach::AtMost(a) => hi <= a,
        Reach::Arcs(arcs) => arcs.fits_near(lo, hi, 0.0),
        Reach::ArcsNear(arcs, scale) => arcs.fits_near(lo, hi, scale),
    };
    if inside {
        Ok(())
    } else {
        Err(SurfaceError::OutsideDomain {
            axis,
            min: lo,
            max: hi,
        })
    }
}

impl Dir {
    /// The direction `axis` over `ext` along `arcs`, an end past a break on the arc before it
    /// where that stays within the angle `apart` ([`Arcs::bezier_past`]); and the angle it is
    /// off by at most.
    pub(crate) fn past(
        axis: ParamAxis,
        ext: Extent1d,
        arcs: Arcs,
        apart: f64,
    ) -> Result<(Self, f64), SurfaceError> {
        admit(axis, ext, Reach::Arcs(arcs))?;
        let (knots, ctrl, off) = arcs.bezier_past(ext.min(), ext.max(), apart);
        let dir = Self {
            degree: 2,
            knots,
            ctrl,
        };
        Ok((dir, off))
    }

    /// The direction `axis` over `ext`, refused where it leaves `reach` ([`admit`]).
    /// An end past a break is on
    /// the arc before it within the rounding [`Arcs::bezier_near`] allows, or where that stays
    /// within the angle `apart` of the surface ([`Arcs::bezier_same`]): 0 for a box asked for
    /// itself, whose thin last span may be what is asked about (a plane tangent to a torus's rim
    /// `2e-14` short of its quarter crosses the band between, PF2606), [`ABOUT`] for one that only
    /// encloses a region.
    pub(crate) fn new(
        axis: ParamAxis,
        ext: Extent1d,
        reach: Reach,
        apart: f64,
    ) -> Result<Self, SurfaceError> {
        admit(axis, ext, reach)?;
        let (lo, hi) = (ext.min(), ext.max());
        match reach {
            Reach::Arcs(arcs) => {
                let (knots, ctrl) = arcs.bezier_same(lo, hi, 0.0, apart);
                Ok(Self {
                    degree: 2,
                    knots,
                    ctrl,
                })
            }
            Reach::ArcsNear(arcs, near) => {
                let (knots, ctrl) = arcs.bezier_same(lo, hi, near, apart);
                Ok(Self {
                    degree: 2,
                    knots,
                    ctrl,
                })
            }
            Reach::Any | Reach::AtLeast(_) | Reach::AtMost(_) => Ok(Self {
                degree: 1,
                knots: vec![lo, lo, hi, hi],
                ctrl: vec![(lo, 0.0, 1.0), (hi, 0.0, 1.0)],
            }),
        }
    }
}

/// The surface over `u` (rows) and `v` (columns), with control point `point(cu, cv)` at the
/// directions' control values and weight `wu wv`; polynomial when `rational` is false (both
/// directions lengths, every weight 1).
pub(crate) fn build(
    u: Dir,
    v: Dir,
    rational: bool,
    point: impl Fn((f64, f64), (f64, f64)) -> Point3,
) -> Result<NurbsSurface<3>, SurfaceError> {
    let conv = SurfaceError::Nurbs;
    let (rows, cols) = (u.ctrl.len(), v.ctrl.len());
    let mut points = Vec::with_capacity(rows * cols);
    let mut weights = Vec::with_capacity(if rational { rows * cols } else { 0 });
    for &(cu, su, wu) in &u.ctrl {
        for &(cv, sv, wv) in &v.ctrl {
            points.push(point((cu, su), (cv, sv)).to_array());
            if rational {
                weights.push(wu * wv);
            }
        }
    }
    let knots = |axis, d: Dir| {
        KnotVector::new(d.degree, d.knots)
            .map_err(|cause| conv(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let ku = knots(ParamAxis::U, u)?;
    let kv = knots(ParamAxis::V, v)?;
    let net = Net::new(rows, cols, points).map_err(conv)?;
    let weights = if rational {
        Some(Net::new(rows, cols, weights).map_err(conv)?)
    } else {
        None
    };
    NurbsSurface::new(ku, kv, net, weights).map_err(conv)
}

/// How the box a net is cut out over stands to the trimmed region it was made for.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Enclosed {
    /// The box the region itself reaches (`FaceRecord::uv_extent`), inside the box asked for.
    /// It picks the ends that may be moved and no more: it may fall short of the region, so the
    /// bound of the move is over the whole box asked for and does not read it.
    pub(crate) held: Extent2d,
    /// The most, as a length, a point may be off [`restrict`]'s at the same uv.
    pub(crate) within: f64,
}

/// [`restrict`] to `over`, a box known to enclose a trimmed region that itself reaches only
/// `trim.held`. A face's uv box is an enclosure of its loops, so a face that begins at a joint
/// of its surface has a box from a hair before it (`-2e-300` for a joint at 0). Cut there, the
/// net keeps a span as long as that hair, on which no Newton step or box test can place a point
/// (PF7771). Such an end is cut at the joint, and the span beside it runs on to the box.
///
/// Only an end that passes a knot by a rounding of the parameter, where the region stops at or
/// before that knot, and that is no end of the net's own domain; and only while all the ends
/// changed move no point of the box, from where [`restrict`] has it, past what `trim.within` and
/// the rounding of its coordinates allow together ([`cost`]). Any other end is cut where it is, as
/// [`restrict`] cuts it, and so is every end of a piece whose knots are not clamped.
///
/// The second cut is of the piece [`restrict`] gave, whose rows the move is priced on, and not of
/// `n`: over a box across `n`'s period that piece has the two end rows averaged into one
/// ([`across`]), which a cut of `n` at the seam would not. A direction neither of whose ends is
/// moved is the piece's own, its period with it ([`NurbsSurface::with_ends`]).
///
/// Upstream: `srf_tool::p1::extract_patch`, whose `snap` moves any corner within a fixed `1e-8`
/// of a knot, whatever the span and whatever the patch is for.
// perf: one pass over each direction's knots; the control rows and a second cut only where an
// end is that near a knot.
pub(crate) fn restrict_about(
    n: &NurbsSurface<3>,
    over: &Extent2d,
    trim: &Enclosed,
) -> Result<NurbsSurface<3>, SurfaceError> {
    let piece = restrict(n, over)?;
    if ![ParamAxis::U, ParamAxis::V]
        .into_iter()
        .all(|axis| piece.knot_vector(axis).is_clamped())
    {
        return Ok(piece);
    }
    match past_a_knot(&piece, n.domain(), over, trim) {
        // the end spans run on to the box, as upstream maps its patch back to the rectangle
        Some(at) => restrict(&piece, &at)?
            .with_ends(*over)
            .map_err(SurfaceError::Nurbs),
        None => Ok(piece),
    }
}

/// The rounding of a box's end and of a coordinate, in ulps: what an arc's break is given
/// ([`Arcs::runs_on`]).
const ROUNDING_ULPS: f64 = 64.0;

/// `over`, the box of `piece`, with each end [`restrict_about`] moves back taken to its knot;
/// `None` where no end is. `whole` is the domain of the net the piece was cut from.
fn past_a_knot(
    piece: &NurbsSurface<3>,
    whole: Extent2d,
    over: &Extent2d,
    trim: &Enclosed,
) -> Option<Extent2d> {
    // what is spent of the points' allowance, 1 the whole, over every end changed
    let mut spent = 0.0_f64;
    let mut back = |axis: ParamAxis, want: Extent1d, have: Extent1d, held: Extent1d| {
        let (lo, hi) = (want.min(), want.max());
        let near = ROUNDING_ULPS * f64::EPSILON * lo.abs().max(hi.abs());
        let breaks: Vec<f64> = piece
            .knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .collect();
        let mut affords = |end: f64, k: f64, next: f64| {
            let total = cost(piece, axis, [end, k, next], trim.within)
                .map_or(f64::INFINITY, |c| sum_up(spent, c));
            let fits = total <= 1.0;
            if fits {
                spent = total;
            }
            fits
        };
        // each end's knot, and the far end of the span that would run on from it
        let mut at = [lo, hi];
        if lo != have.min()
            && let Some(i) = breaks
                .iter()
                .rposition(|&k| k - lo <= near && k <= held.min())
            && let (true, Some(&k), Some(&next)) = (i > 0, breaks.get(i), breaks.get(i + 1))
            && affords(lo, k, next)
        {
            at[0] = k;
        }
        if hi != have.max()
            && let Some(i) = breaks
                .iter()
                .position(|&k| hi - k <= near && k >= held.max())
            && let (true, Some(&k)) = (i + 1 < breaks.len(), breaks.get(i))
            && let Some(&next) = i.checked_sub(1).and_then(|j| breaks.get(j))
            && k > at[0]
            && affords(hi, k, next)
        {
            at[1] = k;
        }
        Extent1d::new(at[0], at[1])
    };
    let (u, v) = (over.x_interval(), over.y_interval());
    let at = [
        back(ParamAxis::U, u, whole.x_interval(), trim.held.x_interval())?,
        back(ParamAxis::V, v, whole.y_interval(), trim.held.y_interval())?,
    ];
    (at != [u, v]).then(|| Extent2d::from_intervals(at[0], at[1]))
}

/// The part of what a point of `piece` may move that is spent where the spans from `end` to the
/// knot `k` go and the span from `k` to `next` runs on to `end`: 1 is the whole. `None` where
/// no bound is found. The parts of several ends add up, their moves being added below.
///
/// **The move.** In homogeneous coordinates, let `g` be the most two control rows acting on the
/// spans that go differ by, one place across at a time, and `h` the same for the rows acting on
/// the span that runs on. Its rows once cut at `k` are averages of those, so `h` holds them too.
/// - A point on a span that goes is within `g` of the point at `k` across from it: both average
///   the same places across, and a net is in one piece there (`NurbsSurface` takes no inner
///   knot of more than its degree).
/// - The derivative of a net by one of its knots is an average of its rows' differences, each
///   over knots no nearer than `|next - k|`. The first knot of the `p + 1` acts on nothing, so
///   moving them all by `d = |k - end|` moves a point by at most `r = p d h / |next - k|`.
/// - Along the span that has run on, `d` past `k` is again at most `r`.
///
/// So a homogeneous point moves by at most `g + 2 r`, each coordinate and the weight by itself.
/// With `N` the numerator, `N'/w' - P = ((N' - N) - P (w' - w)) / w'`, so a coordinate moves by
/// at most `(dN + |P| dw) / min w`, the weights being positive.
///
/// **What it may be.** Each coordinate the rounding of that coordinate's own size, so that a
/// large one does not pay for a move along another; and the move as a length `within`.
///
/// This is the move from `piece`, the ordinary restriction, that the snap adds, over the whole box:
/// the rounding of the cuts themselves is not in it. The knots of `piece` are clamped. Read from the
/// stored numerators, every operation rounded up.
fn cost(
    piece: &NurbsSurface<3>,
    axis: ParamAxis,
    [end, k, next]: [f64; 3],
    within: f64,
) -> Option<f64> {
    let gone = rows(piece, axis, end, k)?;
    let on = rows(piece, axis, k, next)?;
    #[expect(clippy::cast_precision_loss, reason = "a degree is small")]
    let degree = piece.degree(axis) as f64;
    let ratio = over_up((k - end).abs().next_up(), (next - k).abs().next_down());
    let twice = times_up(2.0 * degree, ratio);
    let least = gone.least.min(on.least);
    let moved = |c: usize| {
        let of = |r: &Rows| r.apart.get(c).copied();
        Some(sum_up(of(&gone)?, times_up(twice, of(&on)?)))
    };
    let weight = moved(3)?;
    let mut by = [0.0_f64; 3];
    let mut part = 0.0_f64;
    for (c, by) in by.iter_mut().enumerate() {
        let size = gone.size.get(c)?.max(*on.size.get(c)?);
        *by = over_up(sum_up(moved(c)?, times_up(size, weight)), least);
        part = part.max(over_up(*by, ROUNDING_ULPS * f64::EPSILON * size));
    }
    let part = part.max(over_up(norm3_upper(by), within));
    part.is_finite().then_some(part)
}

/// `a + b`, `a b` and `a / b` of numbers not below 0, rounded up; a 0 stays a 0.
fn sum_up(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 {
        a.max(b)
    } else {
        (a + b).next_up()
    }
}

fn times_up(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 {
        0.0
    } else {
        (a * b).next_up()
    }
}

fn over_up(a: f64, b: f64) -> f64 {
    if a == 0.0 { 0.0 } else { (a / b).next_up() }
}

/// The control rows acting between two parameters ([`rows`]).
struct Rows {
    /// The most any two of them differ by at one place across: the numerators, then the weight.
    apart: [f64; 4],
    /// The largest magnitude of each coordinate of their points.
    size: [f64; 3],
    /// The least weight.
    least: f64,
}

/// The control rows across `axis` that act between the parameters `a` and `b`. `None` for a net
/// with no such row.
fn rows(n: &NurbsSurface<3>, axis: ParamAxis, a: f64, b: f64) -> Option<Rows> {
    let (lo, hi) = (a.min(b), a.max(b));
    let (knots, degree) = (n.knots(axis), n.degree(axis));
    let (count, across) = match axis {
        ParamAxis::U => (n.points().nrows(), n.points().ncols()),
        ParamAxis::V => (n.points().ncols(), n.points().nrows()),
    };
    let numerators = n.weighted_points().unwrap_or_else(|| n.points());
    let acting: Vec<usize> = (0..count)
        .filter(|&i| {
            knots.get(i).is_some_and(|t| *t < hi)
                && knots.get(i + degree + 1).is_some_and(|t| *t > lo)
        })
        .collect();
    acting.first()?;
    let mut out = Rows {
        apart: [0.0; 4],
        size: [0.0; 3],
        least: f64::INFINITY,
    };
    for j in 0..across {
        let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 4];
        for &i in &acting {
            let (r, c) = match axis {
                ParamAxis::U => (i, j),
                ParamAxis::V => (j, i),
            };
            let &[x, y, z] = numerators.get(r, c)?;
            let w = match n.weights() {
                Some(w) => *w.get(r, c)?,
                None => 1.0,
            };
            out.least = out.least.min(w);
            for (size, x) in out.size.iter_mut().zip([x, y, z]) {
                *size = size.max(if w == 1.0 {
                    x.abs()
                } else {
                    over_up(x.abs(), w)
                });
            }
            for ([min, max], x) in range.iter_mut().zip([x, y, z, w]) {
                *min = min.min(x);
                *max = max.max(x);
            }
        }
        for (apart, [min, max]) in out.apart.iter_mut().zip(range) {
            if max > min {
                *apart = apart.max((max - min).next_up());
            }
        }
    }
    Some(out)
}

/// The restriction of a NURBS surface to `over`, which must lie in its domain: split at
/// each end of `over` strictly inside the domain (`NurbsSurface::split`), the surface
/// itself where `over` is its domain.
pub(crate) fn restrict(
    n: &NurbsSurface<3>,
    over: &Extent2d,
) -> Result<NurbsSurface<3>, SurfaceError> {
    // the poles are written once, on the finished piece
    Ok(restrict_rounded(n, over)?.with_poles_of(n))
}

/// [`restrict`] with a side of one point left as the cuts' rounding has it, a rounding or so apart.
fn restrict_rounded(n: &NurbsSurface<3>, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
    if let Some(piece) = across(n, over) {
        return Ok(piece);
    }
    if let Some(piece) = turned(n, over)? {
        return Ok(piece);
    }
    let have = n.domain();
    let axes = [
        (ParamAxis::U, over.x_interval(), have.x_interval()),
        (ParamAxis::V, over.y_interval(), have.y_interval()),
    ];
    // The spans `over` meets each way first, so the splits edit only their lines, each
    // across only the spans `over` meets the other way (bit for bit the lines a split of the
    // whole surface gives them: a line's split reads only that line and the knots). Both
    // ways are cut in one copy of the net (`spans_both`, row PF3327).
    let mut cut = [None, None];
    for ((axis, want, have), slot) in axes.into_iter().zip(&mut cut) {
        let (lo, hi) = (want.min(), want.max());
        if lo == hi {
            return Err(SurfaceError::EmptyExtent { axis, at: lo });
        }
        if lo < have.min() || hi > have.max() {
            return Err(SurfaceError::OutsideDomain {
                axis,
                min: lo,
                max: hi,
            });
        }
        if lo > have.min() || hi < have.max() {
            *slot = Some((lo, hi));
        }
    }
    let mut s = match n.spans_both(cut).map_err(SurfaceError::Nurbs)? {
        Some(piece) => Cow::Owned(piece),
        None => Cow::Borrowed(n),
    };
    for (axis, want, have) in axes {
        let (lo, hi) = (want.min(), want.max());
        if lo > have.min() {
            s = Cow::Owned(s.split_rounded(axis, lo).map_err(SurfaceError::Nurbs)?.1);
        }
        if hi < have.max() {
            s = Cow::Owned(s.split_rounded(axis, hi).map_err(SurfaceError::Nurbs)?.0);
        }
    }
    Ok(s.into_owned())
}

/// The most turns of a net [`across`] joins a piece over: a face's box runs little past one, and
/// the net laid out grows with each.
const TURNS: f64 = 16.0;

/// The restriction of a net with a period to `over` where `over` reaches across a copy's end
/// (row PF1267): a face whose pcurves run on across the seam has its box about it. The two
/// restrictions each side of the first such end, `u`'s before `v`'s, are joined along the
/// direction (`NurbsSurface::joined`, no knot removed), the end a knot of multiplicity the
/// degree, the two boundary lines there averaged into one. The side past the end may cross
/// further ends, and either side ends of the other direction, each joined alike: a ring's face
/// that runs round past both its seams has its box across both (row PF5973).
///
/// Each join is taken only where its average moves each piece by no more than the pin's G0
/// closure gap, `EFF_ZERO (1 + |P|max)` (`closure::join`: the gap within which a net's two ends
/// are one line, so that it is periodic at all): the piece is then the net at every uv within that
/// gap for each end crossed, certified by the joins' bounds. `None` where `over` reaches across no copy's end, over more
/// than [`TURNS`] turns, or where the lines lie further apart (the other restrictions then answer
/// or refuse as before).
fn across(n: &NurbsSurface<3>, over: &Extent2d) -> Option<NurbsSurface<3>> {
    let have = n.domain();
    let end = |axis: ParamAxis, want: Extent1d, have: Extent1d| -> Option<f64> {
        let p = n.period(axis).filter(|p| *p > 0.0)?;
        let a = have.min();
        // The first copy end `a + k p` inside the window.
        let e = a + (((want.min() - a) / p).floor() + 1.0) * p;
        (want.min() < e && e < want.max() && want.length() <= TURNS * p).then_some(e)
    };
    let (wu, wv) = (over.x_interval(), over.y_interval());
    let (axis, e) = if let Some(e) = end(ParamAxis::U, wu, have.x_interval()) {
        (ParamAxis::U, e)
    } else {
        (ParamAxis::V, end(ParamAxis::V, wv, have.y_interval())?)
    };
    let side = |lo: f64, hi: f64| -> Option<Extent2d> {
        let i = Extent1d::new(lo, hi)?;
        Some(match axis {
            ParamAxis::U => Extent2d::from_intervals(i, wv),
            ParamAxis::V => Extent2d::from_intervals(wu, i),
        })
    };
    let want = if axis == ParamAxis::U { wu } else { wv };
    let (Some(lo), Some(hi)) = (side(want.min(), e), side(e, want.max())) else {
        return None;
    };
    let (Ok(first), Ok(second)) = (restrict_rounded(n, &lo), restrict_rounded(n, &hi)) else {
        return None;
    };
    // The pin's G0 closure (`closure::join`, `EFF_ZERO (1 + |P|max)`): the gap within which
    // the net's two ends are one line, so that it carries a period at all.
    let reach = n
        .points()
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let closure = EFF_ZERO * (1.0 + reach);
    match first.joined(&second, axis, 0.0) {
        Ok(j) if j.bound <= closure => Some(j.surface),
        _ => None,
    }
}

/// `want` taken back into the domain `have` of `n` along `axis`, a direction with a period, by whole
/// periods: that shift, and the window of the domain a piece over `want` is cut from. `None` for a
/// window within the domain. An end on a copy's knot line goes back to the knot itself, so the
/// window's ends are `want`'s less the shift but for a rounding ([`restricted_from`]).
///
/// # Errors
///
/// [`SurfaceError::OutsideDomain`] past a direction with no period, or across a copy's end.
fn back(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    want: Extent1d,
    have: Extent1d,
) -> Result<Option<(f64, Extent1d)>, SurfaceError> {
    let (a, b) = (have.min(), have.max());
    if a <= want.min() && want.max() <= b {
        return Ok(None);
    }
    let Some(p) = n.period(axis).filter(|p| *p > 0.0) else {
        return Err(SurfaceError::OutsideDomain {
            axis,
            min: want.min(),
            max: want.max(),
        });
    };
    let m = ((want.min() - a) / p).floor();
    // A copy's knot line is `own + m p`: such an end goes back to `own` itself.
    let own = |x: f64| {
        n.knot_vector(axis)
            .breakpoints()
            .map(|(own, _)| own)
            .find(|&own| own + m * p == x)
            .unwrap_or(x - m * p)
    };
    // An end the shift rounds a few ulps past the domain is the domain's end.
    let slack = 4.0 * f64::EPSILON * (a.abs() + b.abs() + p);
    let lo = match own(want.min()) {
        lo if lo < a && a - lo <= slack => a,
        lo => lo,
    };
    let hi = match own(want.max()) {
        hi if hi > b && hi - b <= slack => b,
        hi => hi,
    };
    let refused = SurfaceError::OutsideDomain {
        axis,
        min: want.min(),
        max: want.max(),
    };
    if lo < a || hi > b {
        return Err(refused);
    }
    Ok(Some((m * p, Extent1d::new(lo, hi).ok_or(refused)?)))
}

/// The window of `n`'s own domain that its restriction to `over` ([`Surface::to_nurbs`]) is cut
/// from: `over` where it lies in the domain, and past it, on another copy of a closed net, the
/// window its ends are taken back to. The piece bears `over`'s own ends, and the two windows are a
/// whole number of periods apart but for a rounding of each end, so the piece's parameters lie off
/// the surface's by that much: a proof made on the piece has to count it (row PF7345). `None` where
/// `over` reaches across a copy's end, or past a direction with no period.
///
/// [`Surface::to_nurbs`]: crate::Surface::to_nurbs
#[must_use]
pub fn restricted_from(n: &NurbsSurface<3>, over: &Extent2d) -> Option<Extent2d> {
    let have = n.domain();
    let (wu, wv) = (over.x_interval(), over.y_interval());
    let u = back(n, ParamAxis::U, wu, have.x_interval()).ok()?;
    let v = back(n, ParamAxis::V, wv, have.y_interval()).ok()?;
    let own = |at: Option<(f64, Extent1d)>, want| at.map_or(want, |(_, window)| window);
    Some(Extent2d::from_intervals(own(u, wu), own(v, wv)))
}

/// The restriction of a net with a period to `over` where `over` lies past the domain in a
/// periodic direction, within one copy of it (row PF935): a face whose pcurves run on across
/// the seam has its box there, and its Bézier pieces are cut at the copies' knot lines
/// ([`NurbsSurface::knot_lines`]: `own + m p`). The piece is the restriction over `over`
/// moved back by the `m` whole periods, on knots moved forward again by the same rule, its
/// ends `over`'s own: the same net, the same point at every uv to the rounding of the shift,
/// which moves the parameter and is no bound of the point ([`restricted_from`]).
/// `None` where `over` is in the domain, or a direction past it has no period or reaches
/// across a copy's end (the plain restriction then refuses it as outside the domain).
fn turned(n: &NurbsSurface<3>, over: &Extent2d) -> Result<Option<NurbsSurface<3>>, SurfaceError> {
    let have = n.domain();
    let (wu, wv) = (over.x_interval(), over.y_interval());
    let (hu, hv) = (have.x_interval(), have.y_interval());
    // A direction past the domain with no period, or past a copy's end: the plain
    // restriction refuses it.
    let (Ok(su), Ok(sv)) = (back(n, ParamAxis::U, wu, hu), back(n, ParamAxis::V, wv, hv)) else {
        return Ok(None);
    };
    if su.is_none() && sv.is_none() {
        return Ok(None);
    }
    let (bu, iu) = su.unwrap_or((0.0, wu));
    let (bv, iv) = sv.unwrap_or((0.0, wv));
    let piece = restrict_rounded(n, &Extent2d::from_intervals(iu, iv))?;
    let moved = |axis: ParamAxis, by: f64, want: Extent1d, got: Extent1d| {
        let kv = piece.knot_vector(axis);
        let knots = kv
            .knots()
            .iter()
            .map(|&x| {
                if x == got.min() {
                    want.min()
                } else if x == got.max() {
                    want.max()
                } else {
                    x + by
                }
            })
            .collect();
        KnotVector::new(kv.degree(), knots)
            .map_err(|cause| SurfaceError::Nurbs(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let u = moved(ParamAxis::U, bu, wu, iu)?;
    let v = moved(ParamAxis::V, bv, wv, iv)?;
    let (weights, sides) = (piece.weights().cloned(), *piece.side_origins());
    NurbsSurface::remade(u, v, piece.points().clone(), weights, sides)
        .map(Some)
        .map_err(SurfaceError::Nurbs)
}

#[cfg(test)]
mod tests {
    use scx_num::vector2d::Point2;

    use super::*;
    use crate::surface::Surface;

    /// 2^36, where 64 ulps are about a thousandth.
    const FAR: f64 = 68_719_476_736.0;
    /// 2^-12: a step that is exact beside [`FAR`].
    const STEP: f64 = 1.0 / 4096.0;

    /// A region that reaches `u` along u and everything along v, whose points may move `within`.
    fn region(u: [f64; 2], within: f64) -> Enclosed {
        Enclosed {
            held: Extent2d::from_bounds(u[0], 0.0, u[1], 1.0).unwrap(),
            within,
        }
    }

    /// The distinct knots along u.
    fn breaks(n: &NurbsSurface<3>) -> Vec<f64> {
        n.knot_vector(ParamAxis::U)
            .breakpoints()
            .map(|(k, _)| k)
            .collect()
    }

    /// Two cubic spans along u, `[-1, 0]` and `[0, 1]`, that meet at 0 without a common
    /// tangent, by one straight span along v.
    fn bent(rational: bool) -> NurbsSurface<3> {
        let u = KnotVector::new(3, [[-1.0; 4].as_slice(), &[0.0; 3], &[1.0; 4]].concat()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let along = [
            [0.0, 0.0],
            [1.0, 2.0],
            [2.0, 2.0],
            [3.0, 1.0],
            [4.0, 3.0],
            [5.0, 3.0],
            [6.0, 0.0],
        ];
        let points = along
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
            .collect();
        let weights = (0..14).map(|i| 1.0 + 0.1 * f64::from(i % 5)).collect();
        let weights = rational.then(|| Net::new(7, 2, weights).unwrap());
        NurbsSurface::new(u, v, Net::new(7, 2, points).unwrap(), weights).unwrap()
    }

    /// PF7771: a box from a hair before the joint (a face's box is an enclosure) or to a hair
    /// past it gives a net of whole spans over that box, the surface at the same uv.
    #[test]
    fn a_box_a_rounding_past_a_joint_leaves_no_hair_of_a_span() {
        for rational in [false, true] {
            let n = bent(rational);
            for (lo, hi) in [
                (-2e-300, 1.0),
                (-1e-16, 0.75),
                (-1.0, 2e-300),
                (-0.5, 1e-16),
            ] {
                let over = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
                let held = [
                    if lo > -1e-15 { 0.0 } else { lo },
                    if hi < 1e-15 { 0.0 } else { hi },
                ];
                let got = restrict_about(&n, &over, &region(held, 1e-6)).unwrap();
                assert_eq!(got.domain(), over);
                assert_eq!(breaks(&got), [lo, hi], "one span");
                let (n, got) = (Surface::from(n.clone()), Surface::from(got));
                for i in 0..=8 {
                    let uv = Point2::new(lo + (hi - lo) * f64::from(i) / 8.0, 0.5);
                    assert!(n.point(uv).distance(got.point(uv)) <= 1e-13, "{uv:?}");
                }
            }
        }
    }

    /// Two ulps past the joint on a span that goes 6 mm in four of them: that part of the face
    /// is no rounding, and the net keeps it.
    #[test]
    fn a_steep_span_past_a_joint_is_kept() {
        let first = 0.5 - 4.0 * f64::EPSILON;
        let u = KnotVector::new(1, vec![first, first, 0.5, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [-6.0, 0.0, 6.0]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 0.0, 5.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let lo = 0.5 - 2.0 * f64::EPSILON;
        let over = Extent2d::from_bounds(lo, 0.0, 1.0, 1.0).unwrap();
        // allowed even a move of 10 mm: the coordinates' rounding holds it
        let got = restrict_about(&n, &over, &region([0.5, 1.0], 10.0)).unwrap();
        let got = Surface::from(got);
        assert_eq!(got.point(Point2::new(lo, 0.0)), Point3::new(-3.0, 0.0, 0.0));
    }

    /// An end farther from the joint than a rounding is a real part of the span before it.
    #[test]
    fn a_box_past_a_joint_by_more_keeps_both_spans() {
        let over = Extent2d::from_bounds(-1e-12, 0.0, 1.0, 1.0).unwrap();
        let got = restrict_about(&bent(false), &over, &region([0.0, 1.0], 1e-6)).unwrap();
        assert_eq!(breaks(&got), [-1e-12, 0.0, 1.0]);
    }

    /// The same box asked for as itself, or for a region that reaches past the joint too, is
    /// cut where it is: nothing says its end is an enclosure's.
    #[test]
    fn a_box_that_is_no_enclosure_past_the_joint_is_cut_where_it_is() {
        let n = bent(false);
        let over = Extent2d::from_bounds(-1e-16, 0.0, 1.0, 1.0).unwrap();
        let kept = [-1e-16, 0.0, 1.0];
        assert_eq!(breaks(&restrict(&n, &over).unwrap()), kept);
        let reaching = region([-1e-16, 1.0], 1e-6);
        assert_eq!(breaks(&restrict_about(&n, &over, &reaching).unwrap()), kept);
    }

    /// A right-angled strip: from `(y, z) = (0, rise)` down to the origin over the parameters
    /// 0 to 1e-15, then out to `(1, 0)`, straight along x from `x`. With `before`, a span from
    /// -1 at `(0, 1)` comes first.
    fn strip(x: f64, rise: f64, before: bool) -> NurbsSurface<3> {
        let mut knots = vec![0.0, 0.0, 1e-15, 1.0, 1.0];
        let mut profile = vec![[0.0, rise], [0.0, 0.0], [1.0, 0.0]];
        if before {
            knots.splice(0..1, [-1.0, -1.0]);
            profile.insert(0, [0.0, 1.0]);
        }
        let u = KnotVector::new(1, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = profile.len();
        let points = profile
            .iter()
            .flat_map(|&[y, z]| [[x, y, z], [x + 1.0, y, z]])
            .collect();
        NurbsSurface::new(u, v, Net::new(rows, 2, points).unwrap(), None).unwrap()
    }

    /// A net asked for over its whole domain is that net, whoever asks: its ends are its own.
    /// Far out along x, where 64 ulps are a millimetre, as at the origin.
    #[test]
    fn a_net_over_its_whole_domain_is_itself() {
        for x in [0.0, FAR] {
            let n = strip(x, 3e-4, false);
            assert_eq!(restrict(&n, &n.domain()).unwrap(), n);
            let after = region([1e-15, 1.0], 1e-6);
            assert_eq!(restrict_about(&n, &n.domain(), &after).unwrap(), n);
        }
    }

    /// The strip as an inner part of a net, its box from the strip's start: the coordinate
    /// along x, however large, does not pay for the 0.3 um the strip is high.
    #[test]
    fn a_large_coordinate_does_not_pay_for_a_move_across_it() {
        for x in [0.0, FAR] {
            let n = strip(x, 3e-4, true);
            let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            // allowed even 1 mm: the rounding of z holds it
            let got = restrict_about(&n, &over, &region([1e-15, 1.0], 1.0)).unwrap();
            assert_eq!(breaks(&got), [0.0, 1e-15, 1.0]);
            let start = Surface::from(got).point(Point2::new(0.0, 0.0));
            assert_eq!(start, Point3::new(x, 0.0, 3e-4));
        }
    }

    /// Far out, the rounding of a coordinate is longer than the accuracy asked for, which then
    /// holds the move along that coordinate too: a step of 3e-4 along x at 2^36.
    #[test]
    fn a_move_along_a_large_coordinate_is_held_by_the_accuracy() {
        let u = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1e-15, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[FAR, 1.0], [FAR + STEP, 0.0], [FAR, 0.0], [FAR, 1.0]]
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let cut =
            |within| breaks(&restrict_about(&n, &over, &region([1e-15, 1.0], within)).unwrap());
        assert_eq!(cut(1e-6), [0.0, 1e-15, 1.0]);
        assert_eq!(cut(1e-3), [0.0, 1.0]);
    }

    /// Two ends that each fit the accuracy but not together: one is moved.
    #[test]
    fn the_ends_moved_share_one_allowance() {
        let u = [-1.0, -1.0, 0.0, 1e-15, 1.0 - 1e-15, 1.0, 2.0, 2.0];
        let u = KnotVector::new(1, u.to_vec()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let along = [
            [FAR, 1.0],
            [FAR + STEP, 0.0],
            [FAR, 0.0],
            [FAR, 0.0],
            [FAR + STEP, 0.0],
            [FAR, 1.0],
        ];
        let points = along
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(6, 2, points).unwrap(), None).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let held = [1e-15, 1.0 - 1e-15];
        let cut = |within| breaks(&restrict_about(&n, &over, &region(held, within)).unwrap());
        assert_eq!(cut(1.5 * STEP), [0.0, 1.0 - 1e-15, 1.0]);
        assert_eq!(cut(2.5 * STEP), [0.0, 1.0]);
    }
    /// `n` with its two directions exchanged.
    fn exchanged(n: &NurbsSurface<3>) -> NurbsSurface<3> {
        let (rows, cols) = (n.points().nrows(), n.points().ncols());
        let points = (0..cols)
            .flat_map(|j| (0..rows).map(move |i| *n.points().get(i, j).unwrap()))
            .collect();
        let (u, v) = (n.knot_vector(ParamAxis::V), n.knot_vector(ParamAxis::U));
        let points = Net::new(cols, rows, points).unwrap();
        NurbsSurface::new(u.clone(), v.clone(), points, None).unwrap()
    }

    /// `e` with its two directions exchanged.
    fn turned_box(e: Extent2d) -> Extent2d {
        Extent2d::from_intervals(e.y_interval(), e.x_interval())
    }

    /// A side that is not clamped keeps its knots, its rows being no points of the surface: an
    /// end that could move in one direction moves nothing in the other (0.5 along y, once).
    #[test]
    fn a_net_with_an_unclamped_side_is_the_ordinary_restriction() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]).unwrap();
        let points = [1.0, 1.5, 2.0]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0], [x, 2.0, 0.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap();
        let over = Extent2d::from_bounds(0.5 - f64::EPSILON, 2.0, 1.0, 3.0).unwrap();
        let held = Extent2d::from_bounds(0.5, 2.0, 1.0, 3.0).unwrap();
        for (n, over, held) in [
            (n.clone(), over, held),
            (exchanged(&n), turned_box(over), turned_box(held)),
        ] {
            let got = restrict_about(&n, &over, &Enclosed { held, within: 1e-6 }).unwrap();
            assert_eq!(got, restrict(&n, &over).unwrap());
            assert_eq!(Surface::from(got).point(over.min()).y, 0.5);
        }
    }

    /// A box from a hair before the seam of a net whose two end rows are 2^-41 apart: the image
    /// has them averaged at the seam, with the hair or without it.
    #[test]
    fn a_box_a_hair_before_a_seam_keeps_the_average_there() {
        let hair = 4.0 * f64::EPSILON;
        let d = STEP / 1_073_741_824.0;
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0 - hair, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [1.0 + d, 2.0, 1.0, 1.0 - d]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 5.0, 0.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        let over = Extent2d::from_bounds(1.0 - hair, 0.0, 1.5, 1.0).unwrap();
        let held = Extent2d::from_bounds(1.0, 0.0, 1.5, 1.0).unwrap();
        for (n, over, held, axis) in [
            (n.clone(), over, held, ParamAxis::U),
            (
                exchanged(&n),
                turned_box(over),
                turned_box(held),
                ParamAxis::V,
            ),
        ] {
            let n = n.with_period(axis).unwrap();
            let plain = restrict(&n, &over).unwrap();
            let got = restrict_about(&n, &over, &Enclosed { held, within: 1e-6 }).unwrap();
            assert_eq!(plain.knot_vector(axis).breakpoints().count(), 3);
            assert_eq!(got.knot_vector(axis).breakpoints().count(), 2, "snapped");
            assert_eq!(got.domain(), over);
            assert_eq!(got.period(axis), None);
            let (plain, got) = (Surface::from(plain), Surface::from(got));
            let size = over.max() - over.min();
            for (i, j) in (0..=8).flat_map(|i| (0..=8).map(move |j| (i, j))) {
                let at = |lo: f64, size: f64, i: i32| lo + size * f64::from(i) / 8.0;
                let uv = Point2::new(at(over.min().x, size.x, i), at(over.min().y, size.y, j));
                // 64 ulps of 2; the rows are 2^-42 = 2.3e-13 off the average
                assert!(plain.point(uv).distance(got.point(uv)) <= 2.9e-14, "{uv:?}");
            }
        }
    }

    /// A square tube whose rail has a joint at 0: snapped along the rail, it still closes round,
    /// also where the cut leaves a whole span of the rail out.
    #[test]
    fn the_other_direction_keeps_its_period() {
        let rail = [[-2.0, 1.0], [-1.0, 1.0], [0.0, 0.0], [1.0, 0.0]];
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        for rail in [&rail[1..], &rail] {
            let first = rail[0][0];
            let mut u = vec![first];
            u.extend(rail.iter().map(|r| r[0]));
            u.push(1.0);
            let u = KnotVector::new(1, u).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let points = rail
                .iter()
                .flat_map(|&[z, lean]| ring.map(|[x, y]| [x + lean, y, z]))
                .collect();
            let net = Net::new(rail.len(), 5, points).unwrap();
            let n = NurbsSurface::new(u, v, net, None).unwrap();
            let n = n.with_period(ParamAxis::V).unwrap();
            let over = Extent2d::from_bounds(-1e-16, 0.0, 1.0, 4.0).unwrap();
            let held = Extent2d::from_bounds(0.0, 0.0, 1.0, 4.0).unwrap();
            let plain = restrict(&n, &over).unwrap();
            assert_eq!(plain.period(ParamAxis::V), Some(4.0));
            let got = restrict_about(&n, &over, &Enclosed { held, within: 1e-6 }).unwrap();
            assert_eq!(breaks(&got), [-1e-16, 1.0]);
            assert_eq!(got.period(ParamAxis::V), Some(4.0));
            assert_eq!(got.period(ParamAxis::U), None);
        }
    }
}
