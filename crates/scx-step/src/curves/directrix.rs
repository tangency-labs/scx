// Written for solidcorex. Apache-2.0.
//! The part of a curve between two of its parameters, as a `SWEPT_DISK_SOLID` names the part of its
//! directrix that the disc is swept along.
//!
//! ISO 10303-42 says how each curve counts its parameter. A line counts along its vector, a circle
//! by the angle in the unit of the file, a polyline by its points, a trimmed curve from its first
//! trim on, a spline by its knots and a replica as its parent. A composite curve counts along its segments, each as long as
//! the parameter of its curve runs, or as a `REPARAMETRISED_COMPOSITE_CURVE_SEGMENT` says.

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Curve as FileCurve, Trim, TrimPreference};
use scx_p21::{Exchange, P21Error, Param};

use super::{
    COMPOSITE, DEEP, Fault, MAX_DEPTH, Made, Pieces, Source, Work, between_knots, near, parent_of,
    weight,
};
use crate::BuildError;
use crate::geom::NotMade;
use crate::geom::bounded::{self, CurvePiece, Feet};
use crate::import::{DirectrixFault, GeomCause};
use crate::skeleton::{fail, get, wrong};
use crate::units::Resolved;

/// A piece of a curve, between two corners of it where that is made of lines.
pub(crate) struct Stretch {
    /// The curve it is a piece of, one that is made of no other (entity id).
    pub entity: u64,
    /// The piece, run as the whole curve is.
    pub piece: CurvePiece,
    /// How much of the parameter of the whole it takes.
    params: f64,
    /// Whether it runs evenly along that.
    even: bool,
}

impl Stretch {
    /// How far (mm) any point of the disc of `radius` that faces along it is at most from where it is
    /// at its first point, or at its `last`, over so much (`off`) of its parameter next to that. `None`
    /// where that is not known.
    ///
    /// On a circle the disc turns about the centre, so its rim goes farther than the curve. A spline is
    /// one where a disc is swept along it, and else is refused for what it is: there it is the curve
    /// alone that is asked.
    fn reaches(&self, off: f64, last: bool, [radius, zone]: [f64; 2]) -> Option<f64> {
        let CurvePiece { curve, range: r } = &self.piece;
        let of = r.length() * (off / self.params);
        if let Some(pace) = pace(&self.piece, radius).filter(|_| self.even) {
            return Some(of * pace);
        }
        let (a, b) = if last {
            (r.max() - of, r.max())
        } else {
            (r.min(), r.min() + of)
        };
        if a >= b {
            return Some(0.0);
        }
        let [first, end] = self.piece.ends();
        let from = if last { end } else { first };
        let far = curve.farthest_from_segment(a, b, from, from)?;
        let Some((circle, _)) = curve.as_arc(*r, zone) else {
            return Some(far);
        };
        let arc = circle.radius().mm();
        // The turn of the chord that is so long.
        let turn = 2.0 * fmath::asin((far / (2.0 * arc)).min(1.0));
        Some(turn * (arc + radius))
    }
}

/// The pieces of the curve `#id` between its parameters `span`, the first below the other, one after
/// another, read in the units of `context` on what is left of `budget`. And how far (mm) any point of
/// the disc of `radius` that is swept along it was moved for its ends: one past the end of the curve is
/// that end where this is no more than the file's points may be from one another, and so is one as
/// near before it where the curve closes, or is not cut there; two so near a whole turn of a circle are
/// one. Any other on the curve is taken as it is.
///
/// # Errors
///
/// The fault of a curve that is not made, or [`BuildError::Directrix`].
pub(crate) fn part(
    ex: &Exchange,
    context: &Resolved,
    id: u64,
    span: [f64; 2],
    radius: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let mut of = Directrix {
        work: Work::on(ex, *budget),
        source: Source::of_space(ex, context),
        made: Pieces::new(),
        near: near(context),
        radius,
        angle: context.units.ang,
    };
    let part = of.part(id, span, cx);
    // What was done is done, whether it is all made or not.
    *budget = of.work.budget.unwrap_or(*budget);
    part.map_err(|fault| of.work.ended(id, fault))
}

/// What the curves of a directrix are made with.
struct Directrix<'a> {
    work: Work<'a>,
    source: Source<'a>,
    made: Pieces,
    /// How far (mm) a point may be from where it is said to be.
    near: f64,
    /// The radius (mm) of the disc.
    radius: f64,
    /// The unit of the file's angles, in radians.
    angle: f64,
}

/// The curve under every trim and replica of `c`, and whether there is a trim.
fn under(mut c: &FileCurve) -> (&FileCurve, bool) {
    let mut trimmed = false;
    loop {
        c = match c {
            FileCurve::SurfaceCurve { curve_3d, .. } => curve_3d,
            FileCurve::Replica { parent, .. } => parent,
            FileCurve::Trimmed { basis, .. } => {
                trimmed = true;
                basis
            }
            _ => return (c, trimmed),
        };
    }
}

impl Directrix<'_> {
    fn part(&mut self, id: u64, span: [f64; 2], cx: &mut Cx<'_>) -> Made<(Vec<Stretch>, f64)> {
        let e = get(self.work.ex, id)?;
        // Whether it counts from its first knot. All that is made of others counts from zero.
        let mut by_knots = false;
        if !COMPOSITE.into_iter().any(|n| e.has(n)) {
            let curve = self.source.curve(id)?;
            let (under, trimmed) = under(&curve);
            // Those have no ends of their own.
            let ends = trimmed || matches!(under, FileCurve::BSpline(_) | FileCurve::Polyline(_));
            if !ends {
                let round = matches!(under, FileCurve::Circle { .. } | FileCurve::Ellipse { .. });
                return self.endless(id, &curve, round, span, cx);
            }
            by_knots = !trimmed && matches!(under, FileCurve::BSpline(_));
        }
        let mut all = Vec::new();
        let length = self.stretches(id, true, 0, cx, &mut all)?;
        let first = all.first().filter(|_| by_knots);
        let first = first.map_or(0.0, |s| s.piece.range.min());
        let span = span.map(|t| t - first);
        let zone = cx.doc.resolution().zone().mm();
        cut(id, all, length, span, [zone, self.near], self.radius).map_err(Fault::Of)
    }

    /// The part of a curve with no ends, `round` one that closes.
    fn endless(
        &mut self,
        id: u64,
        curve: &Arc<FileCurve>,
        round: bool,
        span: [f64; 2],
        cx: &Cx<'_>,
    ) -> Made<(Vec<Stretch>, f64)> {
        let [from, to] = span.map(|t| if round { t * self.angle } else { t });
        let mut between = |to: f64| -> Made<Vec<CurvePiece>> {
            let part = FileCurve::Trimmed {
                basis: Arc::clone(curve),
                trim_1: vec![Trim::Parameter(from)],
                trim_2: vec![Trim::Parameter(to)],
                sense: true,
                preference: TrimPreference::Parameter,
            };
            let mut left = self.work.budget.unwrap_or_else(|| *cx.budget());
            let mut feet = Feet {
                near: self.near,
                budget: &mut left,
                stop: cx.stop,
            };
            let pieces = bounded::pieces(&part, &mut feet);
            self.work.budget = Some(left);
            pieces.map_err(|why| {
                Fault::Of(if bounded::stopped(&why) {
                    BuildError::Cancelled
                } else {
                    why.at(id)
                })
            })
        };
        let (mut pieces, mut moved) = (between(to)?, 0.0);
        if round {
            let off = (to - from - TAU).abs();
            let pace = pieces.first().and_then(|p| pace(p, self.radius));
            let by = off * pace.unwrap_or(f64::INFINITY);
            if by <= self.near {
                moved = by;
                pieces = between(from + TAU)?;
            } else if to - from > TAU {
                let cause = DirectrixFault::Outside;
                return Err(BuildError::Directrix { entity: id, cause }.into());
            }
        }
        let stretch = |piece: CurvePiece| Stretch {
            entity: id,
            params: piece.range.length(),
            piece,
            even: true,
        };
        Ok((pieces.into_iter().map(stretch).collect(), moved))
    }

    /// Adds the stretches of all of the curve `#id` to `out`, run as it is or, not `up`, the other
    /// way: how much of its parameter they take.
    fn stretches(
        &mut self,
        id: u64,
        up: bool,
        depth: usize,
        cx: &mut Cx<'_>,
        out: &mut Vec<Stretch>,
    ) -> Made<f64> {
        let ex = self.work.ex;
        let e = get(ex, id)?;
        if let Some(name) = COMPOSITE.into_iter().find(|n| e.has(n)) {
            if depth >= MAX_DEPTH {
                let why = wrong(e, id, DEEP);
                return Err(Fault::Deep(BuildError::Malformed(Box::new(why))));
            }
            let mut segments = self.work.list(id, name, 1)?;
            if !up {
                segments.reverse();
            }
            let mut length = 0.0;
            for segment in segments {
                let (same, parent) = parent_of(ex, segment)?;
                let first = out.len();
                let own = self.stretches(parent, same == up, depth + 1, cx, out)?;
                length += match length_of(ex, segment)? {
                    None => own,
                    Some(said) => {
                        for s in out.iter_mut().skip(first) {
                            s.params *= said / own;
                        }
                        said
                    }
                };
            }
            return Ok(length);
        }
        let curve = self.source.curve(id)?;
        let pieces =
            self.work
                .pieces(id, &mut self.source, &mut self.made, self.near, depth, cx)?;
        let mut run = Vec::new();
        self.work.run(&pieces, up, &mut run)?;
        let (under, _) = under(&curve);
        // The parameter of the file for one of the piece.
        let rate = match under {
            FileCurve::Circle { .. } | FileCurve::Ellipse { .. } => 1.0 / self.angle,
            FileCurve::Line { vector, .. } => {
                let bad = NotMade::Bad(GeomCause::Placement);
                bounded::along_line(vector).ok_or_else(|| bad.at(id))?
            }
            _ => 1.0,
        };
        // A rational spline runs at a pace of its own.
        let even = !matches!(under, FileCurve::BSpline(b) if b.weights.is_some());
        let mut length = 0.0;
        for piece in run {
            self.work.follow(weight(bounded::made_of(&piece)))?;
            for range in straight(&piece) {
                self.work.follow(1)?;
                let params = range.length() * rate;
                length += params;
                let piece = CurvePiece {
                    curve: piece.curve.clone(),
                    range,
                };
                out.push(Stretch {
                    entity: id,
                    piece,
                    params,
                    even,
                });
            }
        }
        Ok(length)
    }
}

/// How much of the parameter a segment of a composite curve takes, where the file says so of it.
fn length_of(ex: &Exchange, segment: u64) -> Result<Option<f64>, P21Error> {
    let e = get(ex, segment)?;
    let Some(p) = e.record("REPARAMETRISED_COMPOSITE_CURVE_SEGMENT") else {
        return Ok(None);
    };
    // Its own attribute, after those of the segment where it has them too.
    match p.last().and_then(Param::as_f64) {
        Some(length) if length > 0.0 && length.is_finite() => Ok(Some(length)),
        _ => {
            let why = EntityCause::Invalid(InvalidValue::SegmentLength);
            Err(fail(segment, why))
        }
    }
}

/// The ranges of `piece` that no knot of it is in, where it is made of lines; else all of it.
fn straight(piece: &CurvePiece) -> impl Iterator<Item = Extent1d> + '_ {
    let lines = matches!(&piece.curve, Curve::Nurbs(n) if n.degree() == 1);
    let all = (!lines).then_some(piece.range);
    let of = lines.then(|| between_knots(piece));
    all.into_iter().chain(of.into_iter().flatten())
}

/// How many millimetres any point of the disc of `radius` that faces along `piece` goes at most for one
/// of its own parameter, where it is of a circle or straight, and somewhere at all.
fn pace(piece: &CurvePiece, radius: f64) -> Option<f64> {
    let pace = match &piece.curve {
        Curve::Circle(c) => c.radius().mm() + radius,
        Curve::Nurbs(n) if n.degree() != 1 => return None,
        Curve::Line(_) | Curve::Nurbs(_) => {
            let [a, b] = piece.ends();
            a.distance(b) / piece.range.length()
        }
        _ => return None,
    };
    (pace > 0.0).then_some(pace)
}

/// The parts of `all`, the stretches of the curve `#id` whose parameter runs from 0 to `length`,
/// between its parameters `span`; and how far the disc of `radius` was moved for its ends, by no more
/// than `near`, and no more than `zone` either where the curve can be cut there ([`part`]).
fn cut(
    id: u64,
    all: Vec<Stretch>,
    length: f64,
    [mut from, mut to]: [f64; 2],
    [zone, near]: [f64; 2],
    radius: f64,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let fault = |entity, cause| Err(BuildError::Directrix { entity, cause });
    // How far (mm) the disc is at a parameter `off` from that of an end from where it is there; any
    // distance where that is farther than the stretch there is long.
    let apart = |s: Option<&Stretch>, off: f64, last: bool| {
        let s = s.filter(|s| off <= s.params);
        s.and_then(|s| s.reaches(off, last, [radius, zone]))
            .unwrap_or(f64::INFINITY)
    };
    let (start, end) = (all.first(), all.last());
    let closes = start.zip(end).is_some_and(|(start, end)| {
        let ([start, _], [_, end]) = (start.piece.ends(), end.piece.ends());
        start.distance(end) <= near
    });
    let moved = [
        apart(start, from.abs(), false),
        apart(end, (to - length).abs(), true),
    ];
    // Whether an end is so near that of the curve that it is that; `on` the curve, it can be cut there.
    let is_end = |by: f64, on: bool, s: Option<&Stretch>| {
        let cut = on && !closes && s.is_some_and(|s| s.even);
        by <= if cut { zone.min(near) } else { near }
    };
    let ends = [
        is_end(moved[0], from > 0.0, start),
        is_end(moved[1], to < length, end),
    ];
    if ends[0] {
        from = 0.0;
    }
    if ends[1] {
        to = length;
    }
    // `NaN` is on no curve.
    if !(from >= 0.0 && from < to && to <= length) {
        return fault(id, DirectrixFault::Outside);
    }
    let (mut out, mut hi) = (Vec::new(), 0.0);
    for mut s in all {
        let lo = hi;
        hi += s.params;
        let (a, b) = (from.max(lo), to.min(hi));
        if a >= b {
            continue;
        }
        if a > lo || b < hi {
            if !s.even {
                return fault(s.entity, DirectrixFault::Kind);
            }
            let r = s.piece.range;
            let at = |t: f64| r.min() + r.length() * ((t - lo) / s.params);
            let start = if a > lo { at(a) } else { r.min() };
            let end = if b < hi { at(b) } else { r.max() };
            let Some(range) = Extent1d::new(start, end) else {
                continue;
            };
            s.piece.range = range;
        }
        out.push(s);
    }
    let by = moved.into_iter().zip(ends).filter(|(_, end)| *end);
    Ok((out, by.map(|(by, _)| by).fold(0.0, f64::max)))
}
