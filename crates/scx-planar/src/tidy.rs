// Written for solidcorex. Apache-2.0.
//! Tidying the pieces of a planar outline (DC-27): a body's outline on a plane comes from many
//! sources (each edge's projected stretch, each curved face's silhouette, a caller's own fitted
//! pieces), and where they meet it is drawn in its plainest exact form.
//!
//! - [`round_conics`]: an ellipse arc that is a circle's arc is that arc, arcs of one circle
//!   that follow each other are joined, and a whole turn is the circle.
//! - [`meet_at_shared_ends`]: ends within a gap of an end met before move onto it.
//! - [`near`]: whether a point lies within a distance of a piece.
//! - [`flat_conic`]: a conic seen edge-on is the line it covers.
//! - [`tidy_stretch`], [`tidy_silhouette`]: the pin's ops-level tidies of one edge stretch's or
//!   one silhouette's pieces ([`Curve2`] as given, [`Segment`]s back), so a caller computes
//!   no geometry of its own.
//! - [`interior_line_indexes`]: the lines that run across the inside of an outline.
//! - [`near_curve`], [`meet_curves_at_shared_ends`]: [`near`] and [`meet_at_shared_ends`] on
//!   [`Curve2`] pieces as they are given.
//!
//! Lines on one line and pieces given twice are drawn once by `scx_hlr::outline::drop_coincident`.
//!
//! SolidCraft's whole-body projection (`crates/doc/src/project.rs`, `closed_by_silhouettes` and
//! the outline of a body seen along a sketch normal) calls these on its mix of kernel images and
//! its own fitted pieces, through the pin's `solidcore_ops::outline::{tidy_stretch,
//! tidy_silhouette, near, meet_at_shared_ends}` (solidcore-kernel `eval/outline/pieces.rs`).
//!
//! | the pin | here |
//! |---|---|
//! | `conic_spans` (a rational spline with double knots as its conic spans) | [`conic_spans`]: an edge's stretch read in the plane ([`crate::read_in_plane`]) of a circle at a slant is such a spline |
//! | `flat_conic` (a conic seen edge-on as its line, its reach along it at 65 samples) | [`flat_conic`], the reach in closed form (the hodograph's zeros) |
//! | `open_ends`, `interior_line_indexes` | [`interior_line_indexes`], typed refusals for a bad tolerance or more pieces than the pin's cap of 512 |
//! | ops `tidy_stretch`, `tidy_silhouette` | [`tidy_stretch`], [`tidy_silhouette`] (a slanted circle's spline is cut by [`conic_spans`] first) |
//! | `round_conics`, its circle test within a fixed `1e-9` | [`round_conics`] over [`Segment`]s: a held conic by the pin's test, an ellipse arc and the shared ends within the caller's `coincide` |
//! | `meet_at_shared_ends(&mut [Piece], gap)` | [`meet_at_shared_ends`] returning the pieces |
//! | `near`: a conic within the sag of 256 chords, an ellipse of 1024, a spline never | [`near`]: decided on every kind, by bisecting the parameter under a speed bound or halving a hyperbola inside its control triangle, charged to a budget |

use core::fmt;
use std::f64::consts::{PI, TAU};

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::line::triangle_point_distance_2d;
use scx_num::vector2d::{Point2, Vec2};

use crate::{Curve2, Segment, SegmentKind, Sense};
use scx_nurbs::NurbsCurve;

/// The angle of `v` from the x axis, in `(-π, π]`.
fn angle(v: Vec2) -> f64 {
    fmath::atan2(v.y, v.x)
}

/// The angle an arc about `centre` sweeps from `start` to `end` the way `sense` runs, in
/// `[0, 2π)`.
pub(crate) fn sweep_of(centre: Point2, start: Point2, end: Point2, sense: Sense) -> f64 {
    let turn = angle(end - centre) - angle(start - centre);
    match sense {
        Sense::Forward => turn.rem_euclid(TAU),
        Sense::Reversed => (-turn).rem_euclid(TAU),
    }
}

/// The conic spans of a rational quadratic `spline` whose inner knots are all double (each
/// knot after the three clamped ones at the start given twice, then three clamped at the end),
/// as an edge's stretch of a circle at a slant is read in a plane ([`crate::read_in_plane`]):
/// one [`Segment::conic`] per span, the same curve, each span's middle weight over the
/// geometric mean of its end weights (a conic's end weights are 1). `None` for any other
/// spline: another degree, a single inner knot, a weight not positive and finite, or a middle
/// weight at which the span is no conic arc a sketch holds (`rho = w / (1 + w)` not below
/// `1 - 1e-6`, the pin's cap, or a weight [`Segment::conic`] refuses); the caller keeps the
/// spline then.
///
/// The pin's `conic_spans` (solidcore-kernel `eval/outline/pieces.rs`), which SolidCraft's
/// whole-body projection runs on each stretch of an edge on the outline (`tidy_stretch`).
#[must_use]
pub fn conic_spans(spline: &NurbsCurve<2>) -> Option<Vec<Segment>> {
    if spline.degree() != 2 {
        return None;
    }
    let pts = spline.points();
    let k = spline.knots();
    let spans = pts.len().saturating_sub(1) / 2;
    if spans == 0 || pts.len() != 2 * spans + 1 || k.len() != pts.len() + 3 {
        return None;
    }
    let ones;
    let w = if let Some(w) = spline.weights() {
        w
    } else {
        ones = vec![1.0; pts.len()];
        &ones
    };
    if w.len() != pts.len() {
        return None;
    }
    // Knots t t t, then each inner knot twice, then u u u.
    let double = (0..spans - 1).all(|i| k.get(3 + 2 * i) == k.get(4 + 2 * i));
    let last = k.len() - 1;
    let ends = k.first() == k.get(1)
        && k.get(1) == k.get(2)
        && k.get(last) == k.get(last - 1)
        && k.get(last - 1) == k.get(last - 2);
    if !(double && ends) {
        return None;
    }
    let point = |i: usize| pts.get(i).map(|p| Point2::new(p[0], p[1]));
    (0..spans)
        .map(|i| {
            let (a, apex, b) = (point(2 * i)?, point(2 * i + 1)?, point(2 * i + 2)?);
            let (w0, w1, w2) = (*w.get(2 * i)?, *w.get(2 * i + 1)?, *w.get(2 * i + 2)?);
            if !(w0 > 0.0 && w2 > 0.0) {
                return None;
            }
            let wm = w1 / (w0 * w2).sqrt();
            if !(wm.is_finite() && wm > 0.0) {
                return None;
            }
            // Past this a conic's middle weight no longer survives its shape (the pin's cap
            // in `conic_point`): the spline stays as it is.
            // `wm` is finite and positive here, so the ratio is a number.
            if wm / (1.0 + wm) >= 1.0 - 1e-6 {
                return None;
            }
            Segment::conic(a, apex, b, wm)
        })
        .collect()
}

/// `pieces` with every ellipse arc whose semi-axes differ by at most `coincide` as the arc of
/// its circle ([`Segment::exact_form`]), and arcs of one circle that follow each other (their
/// centres within `coincide`, the same sense, the end of one within `coincide` of the start of
/// the other, either way round) joined into one; a joined run that turns more than half a turn
/// and whose ends meet within `coincide` is the whole circle, its seam at the run's start. Lines
/// and other pieces are kept as they are, in order.
///
/// The pin's `round_conics` (solidcore-kernel `eval/outline/pieces.rs`), which decides the
/// circle and the shared ends within a fixed `1e-9`; here the caller's coincidence decides.
#[must_use]
pub fn round_conics(pieces: Vec<Segment>, coincide: f64) -> Vec<Segment> {
    let mut out: Vec<(Segment, f64)> = Vec::new();
    for piece in pieces {
        let piece = match piece {
            Segment::Ellipse { .. } => piece.exact_form(coincide),
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => held_conic_arc([start, apex, end], weight).unwrap_or(piece),
            _ => piece,
        };
        let Segment::Arc {
            centre: c2,
            start: s2,
            end: e2,
            sense: sense2,
        } = piece
        else {
            out.push((piece, 0.0));
            continue;
        };
        let turn = sweep_of(c2, s2, e2, sense2);
        if let Some((
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            },
            swept,
        )) = out.last_mut()
            && *sense == sense2
            && centre.distance(c2) <= coincide
        {
            if end.distance(s2) <= coincide {
                *end = e2;
                *swept += turn;
                continue;
            }
            if start.distance(e2) <= coincide {
                *start = s2;
                *swept += turn;
                continue;
            }
        }
        out.push((piece, turn));
    }
    out.into_iter()
        .map(|(piece, swept)| match piece {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } if swept > PI && start.distance(end) <= coincide => {
                (start - centre).normalized().map_or(piece, |seam| {
                    Segment::circle_from(centre, centre.distance(start), seam, sense)
                })
            }
            piece => piece,
        })
        .collect()
}

/// The arc of a circle that the held conic of controls `[a, apex, b]` and middle weight `w`
/// is, run from `a` to `b`: its control as far from both ends and `w` the cosine of the angle
/// between its chord and its tangents, each within the pin's `1e-9` (relative to the controls'
/// size for the legs); `None` for any other conic.
///
/// The pin's `round_conics` reads every conic so (`as_arc`). A loose conic below weight 1
/// reaches [`round_conics`] as a certified [`Segment::Ellipse`] already; this reads one a
/// caller holds as its rational form ([`Segment::rational`]), as [`tidy_silhouette`] does to
/// keep a conic that is no circle's arc a conic.
fn held_conic_arc([a, apex, b]: [Point2; 3], w: f64) -> Option<Segment> {
    let (ta, tb, chord) = (apex - a, apex - b, b - a);
    let (la, lb, lc) = (ta.length(), tb.length(), chord.length());
    let scale = la.max(lb).max(lc);
    let circular = w > 0.0
        && w < 1.0
        && lc > 0.0
        && la > 0.0
        && (la - lb).abs() <= 1e-9 * scale
        && (ta.dot(chord) / (la * lc) - w).abs() <= 1e-9;
    if !circular {
        return None;
    }
    let m = Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
    let centre = m + (m - apex) * (w * w / (1.0 - w * w));
    let sense = if ta.x * chord.y - ta.y * chord.x > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Some(Segment::arc(centre, a, b, sense))
}

/// `pieces` with each end that lies within `gap` of an end met before (in order: each piece's
/// start, then its end) moved onto that end; a whole circle has no ends and is kept.
///
/// SolidCraft's outline meets a silhouette with the edge it ends on, within the trim chords:
/// edges come first, so their exact ends are the ones kept. The pin's `meet_at_shared_ends`
/// (solidcore-kernel `eval/outline/pieces.rs`).
///
/// An ellipse arc that has to be split to end there gives its pieces, in its place and the way it
/// runs ([`Segment::moved_to`]): [`meet_at_shared_ends_from`] names the piece each came from.
#[must_use]
pub fn meet_at_shared_ends(pieces: Vec<Segment>, gap: f64) -> Vec<Segment> {
    let met = meet_at_shared_ends_from(pieces, gap);
    met.into_iter().map(|(s, _)| s).collect()
}

/// [`meet_at_shared_ends`], each segment with the index of the piece given that it is or is part of.
#[must_use]
pub fn meet_at_shared_ends_from(pieces: Vec<Segment>, gap: f64) -> Vec<(Segment, usize)> {
    let mut snap = snapper(gap);
    let mut met = Vec::with_capacity(pieces.len());
    for (i, piece) in pieces.into_iter().enumerate() {
        if piece.kind() == SegmentKind::Circle {
            met.push((piece, i));
            continue;
        }
        let start = snap(piece.start());
        let end = snap(piece.end());
        met.extend(
            piece
                .moved_to([start, end])
                .segments()
                .iter()
                .map(|&s| (s, i)),
        );
    }
    met
}

/// The rule [`meet_at_shared_ends`] and [`meet_curves_at_shared_ends`] share: each point
/// given, in order, moved onto the first point met before within `gap`, or kept and met.
fn snapper(gap: f64) -> impl FnMut(Point2) -> Point2 {
    let mut seen: Vec<Point2> = Vec::new();
    move |p: Point2| {
        if let Some(&q) = seen.iter().find(|q| q.distance(p) <= gap) {
            q
        } else {
            seen.push(p);
            p
        }
    }
}

/// [`meet_at_shared_ends`] on outline pieces as they are given ([`Curve2`]): a line takes its
/// new ends, a conic keeps its apex and weight, a Bézier its inner control points.
#[must_use]
pub fn meet_curves_at_shared_ends(pieces: Vec<Curve2>, gap: f64) -> Vec<Curve2> {
    let mut snap = snapper(gap);
    pieces
        .into_iter()
        .map(|piece| match piece {
            Curve2::Line { start, end } => {
                let start = snap(start);
                Curve2::Line {
                    start,
                    end: snap(end),
                }
            }
            Curve2::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let start = snap(start);
                Curve2::Conic {
                    start,
                    apex,
                    end: snap(end),
                    weight,
                }
            }
            Curve2::Bezier {
                mut points,
                weights,
            } => {
                if let Some(first) = points.first_mut() {
                    *first = snap(*first);
                }
                if let Some(last) = points.last_mut() {
                    *last = snap(*last);
                }
                Curve2::Bezier { points, weights }
            }
        })
        .collect()
}

/// [`near`] for the rational quadratic of controls `q` and middle weight `w` (end weights 1):
/// halved at its middle (the halves' middle weight `sqrt((1 + w) / 2)`) until decided.
fn near_conic(
    p: Point2,
    q: [Point2; 3],
    w: f64,
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let mut halves = vec![(q, w)];
    while let Some(([a, m, b], w)) = halves.pop() {
        budget.charge(1)?;
        if a.distance(p) <= tol || b.distance(p) <= tol {
            return Ok(true);
        }
        if triangle_point_distance_2d(p, [a, m, b]) > tol {
            continue;
        }
        let k = 1.0 + w;
        let left = Point2::new((a.x + w * m.x) / k, (a.y + w * m.y) / k);
        let right = Point2::new((w * m.x + b.x) / k, (w * m.y + b.y) / k);
        let mid = Point2::new(0.5 * (left.x + right.x), 0.5 * (left.y + right.y));
        if mid == a || mid == b {
            continue;
        }
        let half = (0.5 * k).sqrt();
        halves.push(([mid, right, b], half));
        halves.push(([a, left, mid], half));
    }
    Ok(false)
}

/// A bound on how fast [`Segment::point_at`] moves per unit of its parameter: an ellipse arc's
/// larger semi-axis times its sweep; a polynomial Bézier's degree times its longest control
/// leg (its derivative is the degree times a Bézier over the legs, inside their hull).
fn speed_bound(piece: &Segment) -> Option<f64> {
    let legs = |controls: &[Point2]| {
        controls
            .windows(2)
            .map(|w| match w {
                [a, b] => a.distance(*b),
                _ => 0.0,
            })
            .fold(0.0, f64::max)
    };
    match *piece {
        Segment::Ellipse { major, ratio, .. } => {
            let (_, sweep) = piece.ellipse_angles()?;
            Some(major.length() * ratio.max(1.0) * sweep.abs())
        }
        Segment::Cubic { start, c1, c2, end } => Some(3.0 * legs(&[start, c1, c2, end])),
        #[allow(clippy::cast_precision_loss)]
        Segment::Bezier(b) => Some(b.degree() as f64 * legs(b.controls())),
        _ => None,
    }
}

/// Why [`near`] gave no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NearError {
    /// The point has an infinite or NaN coordinate: it is near nothing, and not known to be
    /// far from anything.
    PointNotFinite,
    /// The tolerance is infinite or NaN.
    ToleranceNotFinite,
    /// The budget ran out before the answer was decided.
    Exhausted(Exhausted),
}

impl NearError {
    /// The cause's kind: the caller's input is at fault, or the budget was short.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::PointNotFinite | Self::ToleranceNotFinite => ErrorKind::Refused,
            Self::Exhausted(e) => e.kind(),
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::PointNotFinite => "PointNotFinite",
            Self::ToleranceNotFinite => "ToleranceNotFinite",
            Self::Exhausted(_) => "Exhausted",
        }
    }
}

impl fmt::Display for NearError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PointNotFinite => f.write_str("the point has a non-finite coordinate"),
            Self::ToleranceNotFinite => f.write_str("the tolerance is not finite"),
            Self::Exhausted(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for NearError {}

impl From<Exhausted> for NearError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

/// Whether `p` lies within `tol` of `piece`.
///
/// A line, an arc and a circle are decided exactly ([`Segment::distance_to`], the radial
/// distance for a circle). An ellipse arc, a cubic and a Bézier are decided by bisecting the
/// parameter of [`Segment::point_at`]: a span whose middle lies within `tol` holds `p`, and a
/// span whose middle lies farther than `tol` plus its half-length times the piece's speed bound
/// cannot; one unit of `budget` per point evaluated. A hyperbola's arc (a rational quadratic,
/// weights positive, so inside the triangle of its controls) is halved until a half's triangle
/// lies farther than `tol` or one of its ends lies within it; one unit per half. The pin's `near` (solidcore-kernel
/// `eval/outline/pieces.rs`) samples 256 chords of a conic and 1024 of an ellipse and never
/// holds a point on a spline; SolidCraft asks it whether a traced silhouette lies along an
/// edge already in the outline.
///
/// # Errors
///
/// [`NearError::PointNotFinite`] for a point with an infinite or NaN coordinate,
/// [`NearError::ToleranceNotFinite`] for an infinite or NaN tolerance (checked at entry, before
/// any work is charged); [`NearError::Exhausted`] when the budget runs out before it decides.
pub fn near(piece: &Segment, p: Point2, tol: f64, budget: &mut Budget) -> Result<bool, NearError> {
    if !(p.x.is_finite() && p.y.is_finite()) {
        return Err(NearError::PointNotFinite);
    }
    if !tol.is_finite() {
        return Err(NearError::ToleranceNotFinite);
    }
    match *piece {
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => return Ok(near_conic(p, [start, apex, end], weight, tol, budget)?),
        Segment::Circle { centre, radius, .. } => {
            return Ok((p.distance(centre) - radius).abs() <= tol);
        }
        Segment::Line { .. } | Segment::Arc { .. } => {
            return Ok(piece.distance_to(p).is_some_and(|d| d <= tol));
        }
        _ => {}
    }
    let Some(speed) = speed_bound(piece).filter(|s| s.is_finite()) else {
        return Ok(false);
    };
    let mut spans = vec![(0.0_f64, 1.0_f64)];
    while let Some((lo, hi)) = spans.pop() {
        budget.charge(1)?;
        let mid = 0.5 * (lo + hi);
        let d = p.distance(piece.point_at(mid));
        if d <= tol {
            return Ok(true);
        }
        if d - speed * 0.5 * (hi - lo) > tol || hi - lo <= f64::EPSILON * 4.0 {
            continue;
        }
        spans.push((mid, hi));
        spans.push((lo, mid));
    }
    Ok(false)
}

/// The conic `[a, apex, b]` of middle weight `w` a [`Curve2`] is: a conic, or a rational
/// quadratic Bézier (its middle weight over its end weights' geometric mean).
fn conic_of(piece: &Curve2) -> Option<([Point2; 3], f64)> {
    match piece {
        Curve2::Conic {
            start,
            apex,
            end,
            weight,
        } => Some(([*start, *apex, *end], *weight)),
        Curve2::Bezier { points, weights } => match (points.as_slice(), weights.as_slice()) {
            ([a, apex, b], [w0, w1, w2]) if *w0 > 0.0 && *w2 > 0.0 => {
                Some(([*a, *apex, *b], w1 / (w0 * w2).sqrt()))
            }
            _ => None,
        },
        Curve2::Line { .. } => None,
    }
}

/// The outline piece as a [`Segment`], as it is: a line; a conic of weight 1 (a parabola) as
/// its cubic, of any other weight held as its rational form ([`Segment::rational`]), so a
/// conic stays a conic; a polynomial Bézier as its line, cubic or Bézier; a rational
/// quadratic Bézier as its conic. `None` for a rational Bézier of a higher degree, or a
/// piece a segment does not hold (a weight not positive and finite, a degree past
/// [`crate::MAX_BEZIER_DEGREE`]).
#[must_use]
pub fn segment_of_curve(piece: &Curve2) -> Option<Segment> {
    if let Some(([a, apex, b], w)) = conic_of(piece) {
        return if w == 1.0 {
            let finite = [a, apex, b].iter().all(|p| p.is_finite());
            finite.then(|| Segment::parabola(a, apex, b))
        } else {
            Segment::rational(a, apex, b, w)
        };
    }
    match piece {
        Curve2::Line { start, end } => Some(Segment::line(*start, *end)),
        Curve2::Bezier { points, weights } if weights.iter().all(|w| *w == 1.0) => {
            match points.as_slice() {
                [a, b] => Some(Segment::line(*a, *b)),
                [a, c1, c2, b] => Some(Segment::cubic(*a, *c1, *c2, *b)),
                more => Segment::bezier(more),
            }
        }
        _ => None,
    }
}

/// `piece` as the line it covers when it is a conic whose control lies on its chord's line
/// (an arc seen edge-on): within `1e-7` of its size (`1 + ` the longer of its chord and its
/// first leg), the pin's bound. The line runs along the chord from the conic's least to its
/// greatest reach along it, which passes an end when the arc runs out past it and back. Any
/// other piece as it is.
///
/// The pin's `flat_conic` (solidcore-kernel `eval/outline/pieces.rs`) finds the reach at 65
/// even samples of the parameter, short of the true reach by up to the sag between two
/// samples; here it is exact: the conic's speed along the chord is a quadratic in Bernstein
/// form (the rational quadratic's hodograph numerator), whose zeros in the span are the
/// turning points.
#[must_use]
pub fn flat_conic(piece: Curve2) -> Curve2 {
    let Some(([a, apex, b], w)) = conic_of(&piece) else {
        return piece;
    };
    let Some(u) = (b - a).normalized() else {
        return piece;
    };
    let along = |p: Point2| (p - a).dot(*u);
    let off = |p: Point2| {
        let r = p - a;
        (r.x * u.y - r.y * u.x).abs()
    };
    let size = 1.0 + a.distance(b).max(a.distance(apex));
    if !(off(apex) <= 1e-7 * size && w.is_finite() && w > 0.0) {
        return piece;
    }
    let (s1, s2) = (along(apex), along(b));
    // Along the chord: x(t) = (2 w t (1 - t) s1 + t^2 s2) / (b0 + b1 + b2); x'(t) has the
    // sign of c0 (1 - t)^2 + 2 c1 t (1 - t) + c2 t^2.
    let (c0, c1, c2) = (w * s1, 0.5 * s2, w * (s2 - s1));
    let big = c0.abs().max(c1.abs()).max(c2.abs());
    let x = |t: f64| {
        let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t);
        (b1 * s1 + b2 * s2) / (b0 + b1 + b2)
    };
    let (mut lo, mut hi) = (0.0_f64.min(s2), 0.0_f64.max(s2));
    if big > 0.0 && big.is_finite() {
        let (c0, c1, c2) = (c0 / big, c1 / big, c2 / big);
        let roots = scx_algo::polynomial::solve_quadratic(
            &[c0, 2.0 * (c1 - c0), c0 - 2.0 * c1 + c2],
            1e-14,
        );
        for &t in roots.iter().filter(|t| **t > 0.0 && **t < 1.0) {
            let at = x(t);
            lo = lo.min(at);
            hi = hi.max(at);
        }
    }
    Curve2::Line {
        start: a + *u * lo,
        end: a + *u * hi,
    }
}

/// Why [`tidy_stretch`] or [`tidy_silhouette`] gave no pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TidyError {
    /// The piece at this index (in the pieces given) is one a segment does not hold
    /// ([`segment_of_curve`]): a rational Bézier past degree 2, or a weight not positive.
    Unread(usize),
}

impl TidyError {
    /// The cause's kind: the caller's piece is one the tidy does not read.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }
}

impl fmt::Display for TidyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unread(i) => write!(f, "outline piece {i} is one the tidy does not read"),
        }
    }
}

impl core::error::Error for TidyError {}

/// One silhouette's exact pieces tidied, as segments: a conic seen edge-on as the line it
/// covers ([`flat_conic`]), a conic that is a circle's arc as that arc and arcs of one circle
/// that follow each other joined, a run that closes as the whole circle ([`round_conics`],
/// within `coincide`). Every other piece comes back as it was given ([`segment_of_curve`]).
///
/// The pin's `tidy_silhouette` (solidcore-ops `outline.rs`), its circle and shared-end tests
/// within the pin's fixed `1e-9` where the caller passes `coincide = 1e-9`.
///
/// # Errors
///
/// [`TidyError::Unread`] for a piece a segment does not hold.
pub fn tidy_silhouette(pieces: Vec<Curve2>, coincide: f64) -> Result<Vec<Segment>, TidyError> {
    let segments = pieces
        .into_iter()
        .enumerate()
        .map(|(i, piece)| segment_of_curve(&flat_conic(piece)).ok_or(TidyError::Unread(i)))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(round_conics(segments, coincide))
}

/// The projected pieces of one stretch of an edge tidied: a piece that is a point (an edge
/// seen end-on: every control point within `coincide` of its start) dropped, then as
/// [`tidy_silhouette`]. A stretch of a circle at a slant read as a rational quadratic spline
/// with double inner knots is cut into its conic spans first by the caller ([`conic_spans`]).
///
/// The pin's `tidy_stretch` (solidcore-ops `outline.rs`).
///
/// # Errors
///
/// [`TidyError::Unread`] for a piece a segment does not hold, indexed among the pieces given.
pub fn tidy_stretch(pieces: Vec<Curve2>, coincide: f64) -> Result<Vec<Segment>, TidyError> {
    let is_point = |piece: &Curve2| {
        let all_at = |ps: &[Point2]| {
            ps.first()
                .is_none_or(|&a| ps.iter().all(|p| p.distance(a) <= coincide))
        };
        match piece {
            Curve2::Line { start, end } => all_at(&[*start, *end]),
            Curve2::Conic {
                start, apex, end, ..
            } => all_at(&[*start, *apex, *end]),
            Curve2::Bezier { points, .. } => all_at(points),
        }
    };
    let mut out = Vec::with_capacity(pieces.len());
    for (i, piece) in pieces.into_iter().enumerate() {
        if is_point(&piece) {
            continue;
        }
        out.push(segment_of_curve(&flat_conic(piece)).ok_or(TidyError::Unread(i))?);
    }
    Ok(round_conics(out, coincide))
}

/// [`near`] on an outline piece as it is given ([`segment_of_curve`]); `Ok(false)` for a
/// piece no segment holds (a rational Bézier past degree 2), which the pin's `near` never
/// holds a point on either (a spline).
///
/// # Errors
///
/// As [`near`].
pub fn near_curve(
    piece: &Curve2,
    p: Point2,
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, NearError> {
    match segment_of_curve(piece) {
        Some(segment) => near(&segment, p, tol, budget),
        None if !(p.x.is_finite() && p.y.is_finite()) => Err(NearError::PointNotFinite),
        None if !tol.is_finite() => Err(NearError::ToleranceNotFinite),
        None => Ok(false),
    }
}

/// The most pieces [`interior_line_indexes`] looks across: the pin's cap (each line asks every
/// pair of other pieces).
pub const INTERIOR_MAX_PIECES: usize = 512;

/// Why [`interior_line_indexes`] gave no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum InteriorError {
    /// The tolerance is negative, infinite or NaN.
    Tolerance,
    /// More pieces than [`INTERIOR_MAX_PIECES`]: the pin leaves such an outline as it is.
    TooManyPieces(usize),
    /// A point test gave no answer.
    Near(NearError),
}

impl InteriorError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Tolerance | Self::TooManyPieces(_) => ErrorKind::Refused,
            Self::Near(e) => e.kind(),
        }
    }
}

impl fmt::Display for InteriorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Tolerance => f.write_str("the tolerance is not a finite length of zero or more"),
            Self::TooManyPieces(n) => write!(
                f,
                "{n} pieces, more than the {INTERIOR_MAX_PIECES} an interior line is looked for across"
            ),
            Self::Near(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for InteriorError {}

impl From<NearError> for InteriorError {
    fn from(e: NearError) -> Self {
        Self::Near(e)
    }
}

/// The ends of an outline piece: its first and last control points.
fn curve_ends(piece: &Curve2) -> Option<[Point2; 2]> {
    match piece {
        Curve2::Line { start, end } | Curve2::Conic { start, end, .. } => Some([*start, *end]),
        Curve2::Bezier { points, .. } => Some([*points.first()?, *points.last()?]),
    }
}

/// Indexes, in order, of the straight pieces of `pieces` whose two ends lie strictly inside
/// two different other pieces: on the piece ([`near_curve`] within `tol`) and farther than
/// `tol` from both of its ends. A line that only lies along one other piece, or meets
/// another at an end, stays. Empty when there is no such line or fewer than 3 pieces.
///
/// A partial cylinder seen edge-on projects each rim as the line between its true extremes,
/// so one real end of the wall sits across the inside of that outline; the caller drops it.
/// The pin's `interior_line_indexes` (solidcore-kernel `eval/outline/pieces.rs`), whose
/// `near` never holds a point on a spline; here a polynomial Bézier is decided as any piece.
///
/// # Errors
///
/// [`InteriorError::Tolerance`] for a negative or non-finite `tol`,
/// [`InteriorError::TooManyPieces`] past [`INTERIOR_MAX_PIECES`] (the pin's cap; it then
/// leaves the outline as it is), [`InteriorError::Near`] when a point test has no answer.
pub fn interior_line_indexes(
    pieces: &[Curve2],
    tol: f64,
    budget: &mut Budget,
) -> Result<Vec<usize>, InteriorError> {
    if !(tol.is_finite() && tol >= 0.0) {
        return Err(InteriorError::Tolerance);
    }
    if pieces.len() > INTERIOR_MAX_PIECES {
        return Err(InteriorError::TooManyPieces(pieces.len()));
    }
    if pieces.len() < 3 {
        return Ok(Vec::new());
    }
    let mut strictly_inside = |host: &Curve2, p: Point2| -> Result<bool, NearError> {
        let Some([a, b]) = curve_ends(host) else {
            return Ok(false);
        };
        if a.distance(p) <= tol || b.distance(p) <= tol {
            return Ok(false);
        }
        near_curve(host, p, tol, budget)
    };
    let mut out = Vec::new();
    for (index, piece) in pieces.iter().enumerate() {
        let Curve2::Line { start, end } = *piece else {
            continue;
        };
        let mut crosses = false;
        'hosts: for (i, host) in pieces.iter().enumerate() {
            if i == index || !strictly_inside(host, start)? {
                continue;
            }
            for (j, other) in pieces.iter().enumerate() {
                if j != i && j != index && strictly_inside(other, end)? {
                    crosses = true;
                    break 'hosts;
                }
            }
        }
        if crosses {
            out.push(index);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
    use super::*;

    fn v(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn at(t: f64) -> Point2 {
        v(fmath::cos(t), fmath::sin(t))
    }

    /// A unit circle's quarter from angle `a` as the conic the pin's tests make: control at the
    /// corner of the tangents, weight cos 45 degrees.
    fn quarter(a: f64) -> Segment {
        let h = std::f64::consts::FRAC_PI_4;
        let w = fmath::cos(h);
        let apex = at(a + h);
        Segment::conic(at(a), v(apex.x / w, apex.y / w), at(a + 2.0 * h), w).unwrap()
    }

    const COINCIDE: f64 = 1e-9;

    /// The pin's `a_rational_spline_with_double_knots_is_its_conic_spans`: two quarter conics
    /// of the unit circle as one rational quadratic with a double knot between them come back
    /// as the two conics; a spline with a single inner knot is no conic spans.
    #[test]
    fn a_rational_spline_with_double_knots_is_its_conic_spans() {
        let h = std::f64::consts::FRAC_PI_4;
        let w = fmath::cos(h);
        let corner = |a: f64| {
            let p = at(a + h);
            [p.x / w, p.y / w]
        };
        let pt = |p: Point2| [p.x, p.y];
        let spline = NurbsCurve::new(
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                pt(at(0.0)),
                corner(0.0),
                pt(at(2.0 * h)),
                corner(2.0 * h),
                pt(at(4.0 * h)),
            ],
            Some(vec![1.0, w, 1.0, w, 1.0]),
        )
        .unwrap();
        let spans = conic_spans(&spline).unwrap();
        assert_eq!(spans, vec![quarter(0.0), quarter(2.0 * h)]);
        // The same curve with its weights all scaled: the middle weight over the ends' mean.
        let scaled = NurbsCurve::new(
            spline.knot_vector().clone(),
            spline.points().to_vec(),
            Some(vec![3.0, 3.0 * w, 3.0, 3.0 * w, 3.0]),
        )
        .unwrap();
        assert_eq!(conic_spans(&scaled).unwrap(), spans);
        // Single inner knots are not spans of conics.
        let smooth = NurbsCurve::new(
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0], [3.0, 1.0]],
            None,
        )
        .unwrap();
        assert_eq!(conic_spans(&smooth), None);
    }

    /// The pin's `four_quarter_conics_of_a_circle_are_the_circle`.
    #[test]
    fn four_quarter_conics_of_a_circle_are_the_circle() {
        let h = std::f64::consts::FRAC_PI_2;
        let out = round_conics(
            (0..4).map(|k| quarter(f64::from(k) * h)).collect(),
            COINCIDE,
        );
        let [
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            },
        ] = out.as_slice()
        else {
            panic!("{out:?}")
        };
        assert!(
            centre.distance(v(0.0, 0.0)) < 1e-12 && (radius - 1.0).abs() < 1e-12,
            "{out:?}"
        );
        assert_eq!(*sense, Sense::Forward);
    }

    /// The pin's `a_tiny_arc_whose_ends_meet_stays_an_arc`.
    #[test]
    fn a_tiny_arc_whose_ends_meet_stays_an_arc() {
        let tiny = Segment::arc(v(0.0, 0.0), at(0.0), at(1e-10), Sense::Forward);
        assert_eq!(round_conics(vec![tiny], COINCIDE), vec![tiny]);
    }

    /// The pin's `a_quarter_conic_is_a_counter_clockwise_arc_and_lies_on_it`.
    #[test]
    fn a_quarter_conic_is_a_counter_clockwise_arc_and_lies_on_it() {
        let out = round_conics(vec![quarter(0.0)], COINCIDE);
        let [
            arc @ Segment::Arc {
                centre,
                start,
                end,
                sense,
            },
        ] = out.as_slice()
        else {
            panic!("{out:?}")
        };
        assert!(centre.distance(v(0.0, 0.0)) < 1e-12);
        assert!(start.distance(v(1.0, 0.0)) < 1e-12 && end.distance(v(0.0, 1.0)) < 1e-12);
        assert_eq!(*sense, Sense::Forward);
        let mut budget = Budget::unlimited();
        let m = std::f64::consts::FRAC_PI_4;
        assert!(near(arc, at(m), 1e-12, &mut budget).unwrap());
        assert!(
            !near(arc, v(-1.0, 0.0), 1e-6, &mut budget).unwrap(),
            "the other side"
        );
    }

    /// Arcs of one circle join either way round, and two arcs of different circles or senses
    /// stay apart; a line between them stays.
    #[test]
    fn arcs_join_only_on_one_circle_one_way() {
        let o = v(0.0, 0.0);
        let a = Segment::arc(o, at(0.0), at(1.0), Sense::Forward);
        let b = Segment::arc(o, at(1.0), at(2.0), Sense::Forward);
        assert_eq!(
            round_conics(vec![b, a], COINCIDE),
            vec![Segment::arc(o, at(0.0), at(2.0), Sense::Forward)]
        );
        let back = Segment::arc(o, at(2.0), at(1.0), Sense::Reversed);
        assert_eq!(round_conics(vec![a, back], COINCIDE).len(), 2);
        let other = Segment::arc(v(0.0, 1e-6), at(1.0), at(2.0), Sense::Forward);
        assert_eq!(round_conics(vec![a, other], COINCIDE).len(), 2);
        let line = Segment::line(at(1.0), v(5.0, 5.0));
        assert_eq!(round_conics(vec![a, line], COINCIDE), vec![a, line]);
    }

    /// The pin's `ends_within_the_gap_meet_at_the_first`, with a circle kept as it is.
    #[test]
    fn ends_within_the_gap_meet_at_the_first() {
        let circle = Segment::circle(v(5.0, 5.0), 1.0, Sense::Forward);
        let g = vec![
            Segment::line(v(0.0, 0.0), v(1.0, 0.0)),
            Segment::line(v(1.0 + 1e-6, 0.0), v(1.0, 1.0)),
            circle,
        ];
        let out = meet_at_shared_ends(g, 1e-5);
        assert_eq!(out[1], Segment::line(v(1.0, 0.0), v(1.0, 1.0)));
        assert_eq!(out[2], circle);
        let arc = Segment::arc(v(0.0, 0.0), v(1.0, 1e-7), v(0.0, 1.0), Sense::Forward);
        let out = meet_at_shared_ends(vec![Segment::line(v(2.0, 0.0), v(1.0, 0.0)), arc], 1e-5);
        assert_eq!(out[1].start(), v(1.0, 0.0));
    }

    /// An ellipse arc and a cubic hold the points on them and not those a little off; a
    /// hyperbola too; a spent budget refuses.
    #[test]
    fn near_decides_ellipses_and_cubics() {
        let e = Segment::ellipse(
            v(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            0.5,
            [v(2.0, 0.0), v(0.0, 1.0)],
            Sense::Forward,
        );
        let mut budget = Budget::unlimited();
        let t = 0.3_f64;
        let on = v(2.0 * fmath::cos(t), fmath::sin(t));
        assert!(near(&e, on, 1e-9, &mut budget).unwrap());
        assert!(!near(&e, v(on.x * 1.001, on.y * 1.001), 1e-6, &mut budget).unwrap());
        assert!(
            !near(&e, v(-2.0, 0.0), 1e-6, &mut budget).unwrap(),
            "past its end"
        );
        let c = Segment::cubic(v(0.0, 0.0), v(1.0, 1.0), v(2.0, 1.0), v(3.0, 0.0));
        assert!(near(&c, c.point_at(0.37), 1e-9, &mut budget).unwrap());
        assert!(!near(&c, v(1.5, 2.0), 1e-3, &mut budget).unwrap());
        let h = Segment::rational(v(0.0, 0.0), v(1.0, 1.0), v(2.0, 0.0), 2.0).unwrap();
        assert!(near(&h, h.point_at(0.3), 1e-9, &mut budget).unwrap());
        assert!(
            !near(&h, v(1.0, 1.0), 1e-3, &mut budget).unwrap(),
            "its apex is off it"
        );
        assert!(!near(&h, v(1.0, -1.0), 1e-3, &mut budget).unwrap());
        let mut none = Budget::new(0);
        assert!(matches!(
            near(&e, v(9.0, 9.0), 1e-6, &mut none),
            Err(NearError::Exhausted(_))
        ));
    }

    /// A point or a tolerance that is infinite or NaN is refused by name, on every kind of
    /// piece and before any work is charged (a spent budget still names the input).
    #[test]
    fn near_refuses_a_point_or_tolerance_that_is_not_finite() {
        let h = Segment::rational(v(0.0, 0.0), v(1.0, 1.0), v(2.0, 0.0), 2.0).unwrap();
        let pieces = [
            Segment::line(v(0.0, 0.0), v(1.0, 0.0)),
            Segment::circle(v(0.0, 0.0), 1.0, Sense::Forward),
            Segment::arc(v(0.0, 0.0), at(0.0), at(1.0), Sense::Forward),
            Segment::cubic(v(0.0, 0.0), v(1.0, 1.0), v(2.0, 1.0), v(3.0, 0.0)),
            quarter(0.0),
            h,
        ];
        let mut spent = Budget::new(0);
        for piece in &pieces {
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                for p in [v(bad, 0.0), v(0.0, bad)] {
                    assert_eq!(
                        near(piece, p, 1e-6, &mut spent),
                        Err(NearError::PointNotFinite),
                        "{piece:?} {p:?}"
                    );
                }
                assert_eq!(
                    near(piece, v(0.5, 0.0), bad, &mut spent),
                    Err(NearError::ToleranceNotFinite),
                    "{piece:?} {bad}"
                );
            }
            assert_eq!(NearError::PointNotFinite.kind(), ErrorKind::Refused);
        }
        // a finite point and tolerance still decide
        let mut budget = Budget::unlimited();
        assert_eq!(near(&pieces[0], v(0.5, 0.0), 1e-9, &mut budget), Ok(true));
    }

    fn conic(a: Point2, apex: Point2, b: Point2, weight: f64) -> Curve2 {
        Curve2::Conic {
            start: a,
            apex,
            end: b,
            weight,
        }
    }

    fn line(a: Point2, b: Point2) -> Curve2 {
        Curve2::Line { start: a, end: b }
    }

    /// The pin's `a_conic_seen_edge_on_is_the_line_it_covers`: its control past its end, the
    /// curve runs out beyond `b` and back, and the line reaches the true turning point
    /// (closed form: `t = (sqrt 41 - 5) / 2`), not only the pin's sampled one.
    #[test]
    fn a_conic_seen_edge_on_is_the_line_it_covers() {
        let w = 0.4 / 0.6;
        let g = flat_conic(conic(v(0.0, 0.0), v(4.0, 0.0), v(2.0, 0.0), w));
        let Curve2::Line { start, end } = g else {
            panic!("{g:?}")
        };
        let t = (41.0_f64.sqrt() - 5.0) / 2.0;
        let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t);
        let reach = (4.0 * b1 + 2.0 * b2) / (b0 + b1 + b2);
        assert!(start.distance(v(0.0, 0.0)) < 1e-12, "{start:?}");
        assert!(
            (end.x - reach).abs() < 1e-12 && end.y.abs() < 1e-12,
            "{end:?} {reach}"
        );
        // No sample of the conic reaches past it.
        let h = Segment::rational(v(0.0, 0.0), v(4.0, 0.0), v(2.0, 0.0), w).unwrap();
        for k in 0..=1000 {
            assert!(h.point_at(f64::from(k) / 1000.0).x <= end.x + 1e-12);
        }
        // A conic whose control is off its chord, or a line, stays as it is.
        let bent = conic(v(0.0, 0.0), v(1.0, 1.0), v(2.0, 0.0), 0.5);
        assert_eq!(flat_conic(bent.clone()), bent);
        let l = line(v(0.0, 0.0), v(1.0, 0.0));
        assert_eq!(flat_conic(l.clone()), l);
    }

    /// An arc of 120 degrees about its far side seen edge-on, as a rim of a partial cylinder is
    /// (its ends a hair apart along the line): the line runs from its ends to the circle's
    /// extreme, 0.5 past them, where the chord alone would give a line 0.001 long.
    #[test]
    fn an_arc_seen_edge_on_past_its_extreme_reaches_it() {
        // The unit circle's arc from -60 to 60 degrees, seen along y: x from 0.5 to 1 and back.
        let w = fmath::cos(PI / 3.0);
        let flat = flat_conic(conic(v(0.5, 0.0), v(2.0, 0.0), v(0.5 + 1e-3, 0.0), w));
        let Curve2::Line { start, end } = flat else {
            panic!("{flat:?}")
        };
        let (lo, hi) = (start.x.min(end.x), start.x.max(end.x));
        assert!((lo - 0.5).abs() < 1e-12 && hi > 1.0 - 1e-4, "{flat:?}");
    }

    /// The pin's `a_line_across_the_inside_of_two_pieces_is_named`.
    #[test]
    fn a_line_across_the_inside_of_two_pieces_is_named() {
        let mut budget = Budget::unlimited();
        let across = vec![
            line(v(0.0, 0.0), v(10.0, 0.0)),
            line(v(0.0, 5.0), v(10.0, 5.0)),
            line(v(2.0, 0.0), v(2.0, 5.0)),
        ];
        assert_eq!(
            interior_line_indexes(&across, 1e-6, &mut budget),
            Ok(vec![2])
        );
        let at_the_end = vec![
            line(v(0.0, 0.0), v(10.0, 0.0)),
            line(v(0.0, 5.0), v(10.0, 5.0)),
            line(v(0.0, 0.0), v(0.0, 5.0)),
        ];
        assert_eq!(
            interior_line_indexes(&at_the_end, 1e-6, &mut budget),
            Ok(vec![])
        );
        let one_host = vec![
            line(v(0.0, 0.0), v(10.0, 0.0)),
            line(v(0.0, 5.0), v(10.0, 5.0)),
            line(v(2.0, 0.0), v(2.0, 1.0)),
        ];
        assert_eq!(
            interior_line_indexes(&one_host, 1e-6, &mut budget),
            Ok(vec![])
        );
        assert_eq!(
            interior_line_indexes(&across[..2], 1e-6, &mut budget),
            Ok(vec![])
        );
        assert_eq!(
            interior_line_indexes(&across, f64::NAN, &mut budget),
            Err(InteriorError::Tolerance)
        );
        let many = vec![line(v(0.0, 0.0), v(1.0, 0.0)); INTERIOR_MAX_PIECES + 1];
        assert_eq!(
            interior_line_indexes(&many, 1e-6, &mut budget),
            Err(InteriorError::TooManyPieces(INTERIOR_MAX_PIECES + 1))
        );
        // A line across a conic host is found too.
        let arched = vec![
            conic(v(0.0, 0.0), v(5.0, 5.0), v(10.0, 0.0), 0.5),
            line(v(0.0, -3.0), v(10.0, -3.0)),
            // The conic's top: its middle at weight 0.5 is 5/3 high.
            line(v(5.0, -3.0), v(5.0, 5.0 / 3.0)),
        ];
        assert_eq!(
            interior_line_indexes(&arched, 1e-6, &mut budget),
            Ok(vec![2])
        );
    }

    /// A held quarter conic of the unit circle reads as its arc; one that is no circle's arc
    /// stays the conic it was given; a point piece of a stretch is dropped.
    #[test]
    fn tidy_reads_held_circular_conics_as_arcs_and_keeps_the_rest() {
        let h = std::f64::consts::FRAC_PI_4;
        let w = fmath::cos(h);
        let apex = at(h);
        let quarter = conic(at(0.0), v(apex.x / w, apex.y / w), at(2.0 * h), w);
        let out = tidy_silhouette(vec![quarter], COINCIDE).unwrap();
        let [Segment::Arc { centre, sense, .. }] = out.as_slice() else {
            panic!("{out:?}")
        };
        assert!(centre.distance(v(0.0, 0.0)) < 1e-12);
        assert_eq!(*sense, Sense::Forward);
        let squat = conic(v(0.0, 0.0), v(1.0, 0.5), v(2.0, 0.0), 0.6);
        assert_eq!(
            tidy_silhouette(vec![squat], COINCIDE).unwrap(),
            vec![Segment::rational(v(0.0, 0.0), v(1.0, 0.5), v(2.0, 0.0), 0.6).unwrap()]
        );
        let dot = line(v(1.0, 1.0), v(1.0, 1.0));
        let l = line(v(0.0, 0.0), v(1.0, 0.0));
        assert_eq!(
            tidy_stretch(vec![dot, l.clone()], COINCIDE).unwrap(),
            vec![Segment::line(v(0.0, 0.0), v(1.0, 0.0))]
        );
        let rational = Curve2::Bezier {
            points: vec![v(0.0, 0.0), v(1.0, 1.0), v(2.0, 1.0), v(3.0, 0.0)],
            weights: vec![1.0, 2.0, 2.0, 1.0],
        };
        assert_eq!(
            tidy_silhouette(vec![l.clone(), rational.clone()], COINCIDE),
            Err(TidyError::Unread(1))
        );
        let mut budget = Budget::unlimited();
        assert_eq!(
            near_curve(&rational, v(0.0, 0.0), 1e-6, &mut budget),
            Ok(false)
        );
        assert_eq!(near_curve(&l, v(0.5, 0.0), 1e-9, &mut budget), Ok(true));
    }

    /// [`meet_curves_at_shared_ends`]: a conic keeps its apex and weight.
    #[test]
    fn curves_meet_at_shared_ends() {
        let out = meet_curves_at_shared_ends(
            vec![
                line(v(0.0, 0.0), v(1.0, 0.0)),
                conic(v(1.0 + 1e-6, 0.0), v(2.0, 1.0), v(3.0, 0.0), 0.5),
            ],
            1e-5,
        );
        assert_eq!(out[1], conic(v(1.0, 0.0), v(2.0, 1.0), v(3.0, 0.0), 0.5));
    }

    /// A piece taken as it was given keeps its parameter: a conic of weight 1 with its control at
    /// its end is three quarters along halfway, though it is the straight run between its ends.
    #[test]
    fn a_straight_conic_taken_as_given_keeps_its_parameter() {
        let (a, b) = (v(0.0, 0.0), v(1.0, 0.0));
        for w in [0.5, 1.0, 2.0] {
            let s = segment_of_curve(&conic(a, b, b, w)).unwrap();
            let want = (0.5 * w + 0.25) / (0.5 * w + 0.5);
            assert!((s.point_at(0.5).x - want).abs() < 1e-15, "{w}");
            assert_eq!(Segment::conic(a, b, b, w), Some(Segment::line(a, b)));
        }
        assert_eq!(segment_of_curve(&conic(a, v(f64::NAN, 0.0), b, 1.0)), None);
    }
}
