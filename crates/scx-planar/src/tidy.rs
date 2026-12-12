// Written for solidcorex. Apache-2.0.
//! Tidying the pieces of a planar outline (DC-27): a body's outline on a plane comes from many
//! sources (each edge's projected stretch, each curved face's silhouette, a caller's own fitted
//! pieces), and where they meet it is drawn in its plainest exact form.
//!
//! - [`round_conics`]: an ellipse arc that is a circle's arc is that arc, arcs of one circle
//!   that follow each other are joined, and a whole turn is the circle.
//! - [`meet_at_shared_ends`]: ends within a gap of an end met before move onto it.
//! - [`near`]: whether a point lies within a distance of a piece.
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
//! | `conic_spans` (a rational spline with double knots as its conic spans) | not needed: scx's images are conic arcs, never splines |
//! | `flat_conic` (a conic seen edge-on as its line) | not needed: scx images an edge-on conic as its line |
//! | `round_conics`, its circle test within a fixed `1e-9` | [`round_conics`] over [`Segment`]s, the circle and the shared ends decided within the caller's `coincide` |
//! | `meet_at_shared_ends(&mut [Piece], gap)` | [`meet_at_shared_ends`] returning the pieces |
//! | `near`: a conic within the sag of 256 chords, an ellipse of 1024, a spline never | [`near`]: decided on every kind, by bisecting the parameter under a speed bound or halving a hyperbola inside its control triangle, charged to a budget |

use core::fmt;
use std::f64::consts::{PI, TAU};

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::{Segment, SegmentKind, Sense};
use scx_profile::Bezier;

/// The angle of `v` from the x axis, in `(-π, π]`.
fn angle(v: Vec2) -> f64 {
    fmath::atan2(v.y, v.x)
}

/// The angle an arc about `centre` sweeps from `start` to `end` the way `sense` runs, in
/// `[0, 2π)`.
fn sweep_of(centre: Point2, start: Point2, end: Point2, sense: Sense) -> f64 {
    let turn = angle(end - centre) - angle(start - centre);
    match sense {
        Sense::Forward => turn.rem_euclid(TAU),
        Sense::Reversed => (-turn).rem_euclid(TAU),
    }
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
        let piece = if piece.kind() == SegmentKind::Ellipse {
            piece.exact_form(coincide)
        } else {
            piece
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

/// `piece` with its ends at `[start, end]`; a circle, which has none, as it is.
fn with_ends(piece: Segment, [start, end]: [Point2; 2]) -> Segment {
    match piece {
        Segment::Line { .. } => Segment::line(start, end),
        Segment::Arc { centre, sense, .. } => Segment::arc(centre, start, end, sense),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            sense,
            ..
        } => Segment::ellipse(centre, major, ratio, [start, end], sense),
        Segment::Cubic { c1, c2, .. } => Segment::cubic(start, c1, c2, end),
        Segment::Conic { apex, weight, .. } => Segment::Conic {
            start,
            apex,
            end,
            weight,
        },
        Segment::Bezier(b) => {
            let mut controls = b.controls().to_vec();
            if let Some(first) = controls.first_mut() {
                *first = start;
            }
            if let Some(last) = controls.last_mut() {
                *last = end;
            }
            Bezier::new(&controls).map_or(piece, Segment::Bezier)
        }
        Segment::Circle { .. } => piece,
    }
}

/// `pieces` with each end that lies within `gap` of an end met before (in order: each piece's
/// start, then its end) moved onto that end; a whole circle has no ends and is kept.
///
/// SolidCraft's outline meets a silhouette with the edge it ends on, within the trim chords:
/// edges come first, so their exact ends are the ones kept. The pin's `meet_at_shared_ends`
/// (solidcore-kernel `eval/outline/pieces.rs`).
#[must_use]
pub fn meet_at_shared_ends(pieces: Vec<Segment>, gap: f64) -> Vec<Segment> {
    let mut seen: Vec<Point2> = Vec::new();
    let mut snap = |p: Point2| {
        if let Some(&q) = seen.iter().find(|q| q.distance(p) <= gap) {
            q
        } else {
            seen.push(p);
            p
        }
    };
    pieces
        .into_iter()
        .map(|piece| {
            if piece.kind() == SegmentKind::Circle {
                return piece;
            }
            let start = snap(piece.start());
            let end = snap(piece.end());
            with_ends(piece, [start, end])
        })
        .collect()
}

/// How far `p` is from the triangle `t` (0 inside it).
fn to_triangle(p: Point2, [a, b, c]: [Point2; 3]) -> f64 {
    let side = |u: Point2, v: Point2| {
        let (e, w) = (v - u, p - u);
        e.x * w.y - e.y * w.x
    };
    let (s1, s2, s3) = (side(a, b), side(b, c), side(c, a));
    let inside = (s1 >= 0.0 && s2 >= 0.0 && s3 >= 0.0) || (s1 <= 0.0 && s2 <= 0.0 && s3 <= 0.0);
    if inside {
        return 0.0;
    }
    [(a, b), (b, c), (c, a)]
        .into_iter()
        .map(|(u, v)| Segment::line(u, v).distance_to(p).unwrap_or(f64::INFINITY))
        .fold(f64::INFINITY, f64::min)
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
        if to_triangle(p, [a, m, b]) > tol {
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
}
