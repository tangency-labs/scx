// Written for solidcorex. Apache-2.0.
//! The part of a curve between two of its parameters, as a `SWEPT_DISK_SOLID` names the part of its
//! directrix that the disc is swept along.
//!
//! ISO 10303-42 says how each curve counts its parameter. A line counts along its vector, a circle
//! by the angle in the unit of the file, a polyline by its points, a trimmed curve from its first
//! trim on, a spline by its knots and a replica as its parent. A composite curve counts along its
//! segments, each as long as the parameter of its curve runs, or as a
//! `REPARAMETRISED_COMPOSITE_CURVE_SEGMENT` says.

mod at;

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Curve as FileCurve, Trim, TrimPreference};
use scx_p21::part42::read::MAX_GEOM_DEPTH;
use scx_p21::{Exchange, P21Error, Param};

use super::{
    COMPOSITE, DEEP, Fault, MAX_DEPTH, Made, Pieces, Source, Work, between_knots, go_on, near,
    parent_of, weight,
};
use crate::BuildError;
use crate::geom::NotMade;
use crate::geom::bounded::{self, CurvePiece, Drawn, Feet};
use crate::import::{DirectrixFault, GeomCause};
use crate::skeleton::{fail, get, wrong};
use crate::units::Resolved;
use at::At;

/// A piece of a curve, between two corners of it where that is made of lines.
pub(crate) struct Stretch {
    /// The curve it is a piece of, one that is made of no other (entity id).
    pub entity: u64,
    /// The piece, run as the whole curve is.
    pub piece: CurvePiece,
    /// The parameters of the whole that it is between.
    over: [At; 2],
    /// Whether it runs evenly along that.
    even: bool,
}

impl Stretch {
    /// How much of the parameter of the whole it takes.
    fn params(&self) -> f64 {
        let [lo, hi] = self.over;
        hi.minus(lo).value()
    }

    /// How far (mm) any point of the disc of `radius` that faces along it is at most from where it is
    /// at its first point, or at its `last`, over so much (`part`, 1 for all) of it next to that. `None`
    /// where that is not known.
    ///
    /// On a circle the disc turns about the centre, so its rim goes farther than the curve. A spline is
    /// one where a disc is swept along it, and else is refused for what it is: there it is the curve
    /// alone that is asked.
    fn reaches(&self, part: f64, last: bool, [radius, zone]: [f64; 2]) -> Option<f64> {
        let CurvePiece { curve, range: r } = &self.piece;
        let of = r.length() * part;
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
        // A weighted spline of two points is made a line, which does not run at its parameter
        // (`geom::segment`): how far that is on the spline is not known from it.
        if matches!(curve, Curve::Line(_)) {
            return None;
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
/// that end where this is no more than `allowed` (mm), and so is one as near before it where the curve
/// closes, or is not cut there; two so near a whole turn of a circle are one. Any other on the curve is
/// taken as it is, and refused where the numbers do not tell where that is
/// ([`DirectrixFault::Unsure`]).
///
/// # Errors
///
/// The fault of a curve that is not made, or [`BuildError::Directrix`]; [`BuildError::Exhausted`] past
/// the budget, and [`BuildError::Cancelled`] once the caller's stop is set.
pub(crate) fn part(
    ex: &Exchange,
    context: &Resolved,
    id: u64,
    span: [f64; 2],
    [radius, allowed]: [f64; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let mut of = Directrix {
        work: Work::on(ex, *budget),
        source: Source::of_space(ex, context),
        made: Pieces::new(),
        near: near(context),
        allowed,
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
    /// How far (mm) a point may be from the curve that it is said to be on.
    near: f64,
    /// How far (mm) a point of the solid may be moved.
    allowed: f64,
    /// The radius (mm) of the disc.
    radius: f64,
    /// The unit of the file's angles, in radians.
    angle: f64,
}

/// The curve under every trim and replica of `c`, and the largest number that trims it, 0 for points:
/// none where there is no trim.
fn under(mut c: &FileCurve) -> (&FileCurve, Option<f64>) {
    let mut trimmed = None;
    loop {
        c = match c {
            FileCurve::SurfaceCurve { curve_3d, .. } => curve_3d,
            FileCurve::Replica { parent, .. } => parent,
            FileCurve::Trimmed {
                basis,
                trim_1,
                trim_2,
                ..
            } => {
                for t in trim_1.iter().chain(trim_2) {
                    let t = if let Trim::Parameter(t) = t {
                        t.abs()
                    } else {
                        0.0
                    };
                    trimmed = Some(trimmed.map_or(t, |most: f64| most.max(t)));
                }
                basis
            }
            _ => return (c, trimmed),
        };
    }
}

impl Directrix<'_> {
    /// Charges `n` more things that are gone through, before they are.
    fn step(&mut self, n: usize, cx: &Cx<'_>) -> Made<()> {
        go_on(cx.stop)?;
        let Some(budget) = &mut self.work.budget else {
            return Ok(());
        };
        let n = u64::try_from(n).unwrap_or(u64::MAX);
        budget
            .charge(n)
            .map_err(|e| BuildError::Exhausted(e).into())
    }

    fn part(&mut self, id: u64, span: [f64; 2], cx: &mut Cx<'_>) -> Made<(Vec<Stretch>, f64)> {
        let e = get(self.work.ex, id)?;
        // Whether it counts from its first knot. All that is made of others counts from zero.
        let mut by_knots = false;
        if !COMPOSITE.into_iter().any(|n| e.has(n)) {
            let curve = self.curve(id, cx)?;
            let (under, trimmed) = under(&curve);
            let trimmed = trimmed.is_some();
            // Those have no ends of their own.
            let ends = trimmed || matches!(under, FileCurve::BSpline(_) | FileCurve::Polyline(_));
            if !ends {
                let round = matches!(under, FileCurve::Circle { .. } | FileCurve::Ellipse { .. });
                return self.endless(id, &curve, round, span, cx);
            }
            by_knots = !trimmed && matches!(under, FileCurve::BSpline(_));
        }
        let mut all = Vec::new();
        self.stretches(id, true, 0, cx, At::ZERO, &mut all)?;
        let first = all.first().filter(|_| by_knots);
        let first = At::of(first.map_or(0.0, |s| s.piece.range.min()));
        let span = span.map(|t| At::of(t).minus(first));
        let zone = cx.doc.resolution().zone().mm();
        cut(id, all, span, [zone, self.allowed, self.near], self.radius).map_err(Fault::Of)
    }

    /// The curve `#id`, which is not one of others after one another, read once what it lists is
    /// charged: a long polyline has very many points.
    fn curve(&mut self, id: u64, cx: &Cx<'_>) -> Made<Arc<FileCurve>> {
        let ex = self.work.ex;
        let mut of = id;
        // One of curves deeper in one another is refused by the read.
        for _ in 0..=MAX_GEOM_DEPTH {
            self.step(1, cx)?;
            let Some(e) = ex.get(of) else { break };
            let on = ON_ANOTHER.into_iter().find_map(|n| e.record(n));
            if let Some(next) = on.and_then(|p| p.get(1)?.as_ref_id()) {
                of = next;
                continue;
            }
            let lists = LISTING.into_iter().filter_map(|n| e.record(n)).flatten();
            let listed = lists.filter_map(Param::as_list).map(<[_]>::len).sum();
            self.step(listed, cx)?;
            break;
        }
        Ok(self.source.curve(id)?)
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
            let pieces = pieces.map(|of| of.into_iter().map(|d| d.piece).collect());
            pieces.map_err(|why| {
                Fault::Of(if bounded::stopped(&why) {
                    BuildError::Cancelled
                } else {
                    why.at(id)
                })
            })
        };
        let (mut pieces, mut moved) = (between(to)?, 0.0);
        // An angle is rounded with all its turns, and a point far away as far as it is.
        let zone = cx.doc.resolution().zone().mm();
        let unsure = |p: &CurvePiece| {
            let far = p.ends().map(|p| p.x.abs() + p.y.abs() + p.z.abs());
            let turned = pace(p, self.radius).filter(|_| round).unwrap_or(0.0);
            let size = far[0] + far[1] + turned * (from.abs() + to.abs());
            let by = size * 4.0 * f64::EPSILON;
            by.is_nan() || by > zone
        };
        if pieces.iter().any(unsure) {
            let cause = DirectrixFault::Unsure;
            return Err(BuildError::Directrix { entity: id, cause }.into());
        }
        if round {
            let off = (to - from - TAU).abs();
            let pace = pieces.first().and_then(|p| pace(p, self.radius));
            let by = off * pace.unwrap_or(f64::INFINITY);
            if by <= self.allowed {
                moved = by;
                pieces = between(from + TAU)?;
            } else if to - from > TAU {
                let cause = DirectrixFault::Outside;
                return Err(BuildError::Directrix { entity: id, cause }.into());
            }
        }
        let stretch = |piece: CurvePiece| Stretch {
            entity: id,
            over: [piece.range.min(), piece.range.max()].map(At::of),
            piece,
            even: true,
        };
        Ok((pieces.into_iter().map(stretch).collect(), moved))
    }

    /// Adds the stretches of all of the curve `#id` to `out`, run as it is or, not `up`, the other
    /// way, its parameter counted from `start` on: where that ends.
    fn stretches(
        &mut self,
        id: u64,
        up: bool,
        depth: usize,
        cx: &mut Cx<'_>,
        start: At,
        out: &mut Vec<Stretch>,
    ) -> Made<At> {
        let ex = self.work.ex;
        let e = get(ex, id)?;
        self.step(1, cx)?;
        if let Some(name) = COMPOSITE.into_iter().find(|n| e.has(n)) {
            if depth >= MAX_DEPTH {
                let why = wrong(e, id, DEEP);
                return Err(Fault::Deep(BuildError::Malformed(Box::new(why))));
            }
            let listed = e.record(name).and_then(|p| p.get(1)?.as_list());
            self.step(listed.map_or(0, <[_]>::len), cx)?;
            let mut segments = self.work.list_while(id, name, 1, || go_on(cx.stop))?;
            if !up {
                segments.reverse();
            }
            let mut end = start;
            for segment in segments {
                let (same, parent) = parent_of(ex, segment)?;
                let (first, start) = (out.len(), end);
                end = self.stretches(parent, same == up, depth + 1, cx, start, out)?;
                if let Some(said) = length_of(ex, segment)? {
                    let (own, said) = (end.minus(start), At::of(said));
                    let place = |t: At| start.plus(t.minus(start).times_over(said, own));
                    end = start.plus(said);
                    let of = out.get_mut(first..).unwrap_or_default();
                    for s in &mut *of {
                        s.over = s.over.map(place);
                    }
                    if let Some(last) = of.last_mut() {
                        last.over[1] = end;
                    }
                }
            }
            return Ok(end);
        }
        let curve = self.curve(id, cx)?;
        let pieces =
            self.work
                .pieces(id, &mut self.source, &mut self.made, self.near, depth, cx)?;
        let mut run = Vec::new();
        self.work.run(&pieces, up, &mut run)?;
        let (under, trims) = under(&curve);
        // How much of the parameter of the piece is one of the file, where the numbers of the piece are
        // not the file's own: then each is rounded as the largest it was made of is.
        let rate = match under {
            FileCurve::Circle { .. } | FileCurve::Ellipse { .. } => Some(At::of(self.angle)),
            FileCurve::Line { vector, .. } => {
                let bad = NotMade::Bad(GeomCause::Placement);
                let rate = bounded::along_line(vector).ok_or_else(|| bad.at(id))?;
                let rate = At::of(rate).within(rate.abs() * 8.0 * f64::EPSILON);
                Some(At::of(1.0).over(rate))
            }
            _ => None,
        };
        let params = |r: Extent1d| {
            let whole = At::of(r.max()).minus(At::of(r.min()));
            let Some(rate) = rate else { return whole };
            let most = trims.unwrap_or(0.0) + TAU + r.max().abs() + r.min().abs();
            whole.within(most * 4.0 * f64::EPSILON).over(rate)
        };
        // A rational spline runs at a pace of its own, but for one whose weights are all the same.
        let weighted = |w: &[f64]| {
            w.windows(2)
                .any(|w| matches!(w, [a, b] if a.total_cmp(b).is_ne()))
        };
        let even =
            !matches!(under, FileCurve::BSpline(b) if b.weights.as_deref().is_some_and(weighted));
        let mut end = start;
        for Drawn { piece, .. } in run {
            self.work.follow(weight(bounded::made_of(&piece)))?;
            for range in straight(&piece) {
                self.step(1, cx)?;
                self.work.follow(1)?;
                let from = end;
                end = from.plus(params(range));
                let piece = CurvePiece {
                    curve: piece.curve.clone(),
                    range,
                };
                out.push(Stretch {
                    entity: id,
                    piece,
                    over: [from, end],
                    even,
                });
            }
        }
        Ok(end)
    }
}

/// The curves made of the one that is their second attribute.
const ON_ANOTHER: [&str; 6] = [
    "TRIMMED_CURVE",
    "CURVE_REPLICA",
    "SURFACE_CURVE",
    "SEAM_CURVE",
    "INTERSECTION_CURVE",
    "BOUNDED_SURFACE_CURVE",
];

/// The records that list points, knots or weights of a curve.
const LISTING: [&str; 7] = [
    "POLYLINE",
    "B_SPLINE_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "RATIONAL_B_SPLINE_CURVE",
    "BEZIER_CURVE",
    "UNIFORM_CURVE",
    "QUASI_UNIFORM_CURVE",
];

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

/// Where a disc is swept from or to on the stretches of a curve.
#[derive(Clone, Copy)]
enum End {
    /// Where the curve starts or ends.
    Curve,
    At(At),
}

/// Where a parameter is from a stretch.
#[derive(Clone, Copy)]
enum Place {
    Before,
    /// So much of it from its start: 0 there, and 1 at its end.
    On(f64),
    After,
}

/// Where the parameter `t` is from the stretch `s`, and how far (mm) the disc of `radius` may be from
/// there at most. The same as an end where the numbers do not tell them apart; where they do not tell
/// the ends apart either, all that the stretch is long is in doubt.
///
/// None where they leave more than `zone` in doubt, or it is not known how much.
fn on(s: &Stretch, t: At, [radius, zone]: [f64; 2]) -> Option<(Place, f64)> {
    let [lo, hi] = s.over;
    let (after, before) = (t.minus(lo), hi.minus(t));
    let doubt = after.off().max(before.off());
    if !doubt.is_finite() {
        return None;
    }
    if after.value() < -after.off() {
        return Some((Place::Before, 0.0));
    }
    if before.value() < -before.off() {
        return Some((Place::After, 0.0));
    }
    let edge = if after.value() <= after.off() {
        Some(0.0)
    } else {
        (before.value() <= before.off()).then_some(1.0)
    };
    let params = s.params();
    let part = |of: f64| {
        if of < params { of / params } else { 1.0 }
    };
    // And what the parameter of the piece itself is rounded by there.
    let r = s.piece.range;
    let own = if edge.is_some() {
        0.0
    } else {
        2.0 * f64::EPSILON * r.min().abs().max(r.max().abs()) / r.length()
    };
    let at = Place::On(edge.unwrap_or_else(|| part(after.value())));
    // Nothing is in doubt where the file's own numbers meet at an end.
    if doubt == 0.0 && own == 0.0 {
        return Some((at, 0.0));
    }
    let by = (part(2.0 * doubt) + own).min(1.0);
    let of = |last| s.reaches(by, last, [radius, zone]);
    let most = of(false).zip(of(true)).map(|(a, b)| a.max(b))?;
    (most <= zone).then_some((at, most))
}

/// The parts of `all`, the stretches of the curve `#id`, between its parameters `span`, which count
/// from the first of them; and how far the disc of `radius` was moved for its ends, by no more than is
/// `allowed`, and where the curve can be cut there by no more than `zone` or than `near`, how far a
/// point may be from the curve that it is on ([`part`]).
fn cut(
    id: u64,
    all: Vec<Stretch>,
    [from, to]: [At; 2],
    [zone, allowed, near]: [f64; 3],
    radius: f64,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let fault = |entity, cause| Err(BuildError::Directrix { entity, cause });
    let (Some(start), Some(end)) = (all.first(), all.last()) else {
        return fault(id, DirectrixFault::Outside);
    };
    let past = [At::ZERO.minus(from), to.minus(end.over[1])];
    // How far (mm) the disc is at most at an end that is so far from that of the curve from where it is
    // there; any distance where that is farther than the stretch there is long.
    let apart = |s: &Stretch, past: At, last: bool| {
        let off = past.value().abs() + past.off();
        let params = s.params();
        let part = if off == 0.0 { 0.0 } else { off / params };
        let near = (off <= params).then(|| s.reaches(part, last, [radius, zone]));
        near.flatten().unwrap_or(f64::INFINITY)
    };
    let closes = start.piece.ends()[0].distance(end.piece.ends()[1]) <= allowed;
    let moved = [apart(start, past[0], false), apart(end, past[1], true)];
    // Whether an end is so near that of the curve that it is that; `on` the curve, it can be cut there.
    let is_end = |by: f64, past: At, s: &Stretch| {
        let cut = past.value() < 0.0 && !closes && s.even;
        by <= if cut { zone.min(near) } else { allowed }
    };
    let is_ends = [
        is_end(moved[0], past[0], start),
        is_end(moved[1], past[1], end),
    ];
    for (past, is_end) in past.into_iter().zip(is_ends) {
        if !is_end && !past.off().is_finite() {
            return fault(id, DirectrixFault::Unsure);
        }
        // `NaN` is on no curve.
        let on = past.value() <= past.off();
        if !is_end && !on {
            return fault(id, DirectrixFault::Outside);
        }
    }
    let [from, to] = [(from, is_ends[0]), (to, is_ends[1])]
        .map(|(t, is_end)| if is_end { End::Curve } else { End::At(t) });
    let mut out = Vec::new();
    // How far (mm) the disc may be from each end in all: stretches one after another whose ends the
    // numbers do not tell apart may each be short, and are not together.
    let mut doubt = [0.0; 2];
    for mut s in all {
        let place = |end: End, whole: Place| match end {
            End::Curve => Some((whole, 0.0)),
            End::At(t) => on(&s, t, [radius, zone]),
        };
        let ends = place(from, Place::Before).zip(place(to, Place::After));
        let Some([(from, a), (to, b)]) = ends.map(<[_; 2]>::from) else {
            // How far a disc is on a spline that does not run evenly is not known.
            let cause = if s.even {
                DirectrixFault::Unsure
            } else {
                DirectrixFault::Kind
            };
            return fault(s.entity, cause);
        };
        doubt = [doubt[0] + a, doubt[1] + b];
        if doubt.iter().any(|by| *by > zone) {
            return fault(s.entity, DirectrixFault::Unsure);
        }
        let from = match from {
            Place::Before => 0.0,
            Place::On(at) => at,
            Place::After => continue,
        };
        let to = match to {
            Place::Before => continue,
            Place::On(at) => at,
            Place::After => 1.0,
        };
        if from >= 1.0 || to <= 0.0 {
            continue;
        }
        if from > 0.0 || to < 1.0 {
            if !s.even {
                return fault(s.entity, DirectrixFault::Kind);
            }
            let r = s.piece.range;
            let at = |part: f64| r.min() + r.length() * part;
            let start = if from > 0.0 { at(from) } else { r.min() };
            let end = if to < 1.0 { at(to) } else { r.max() };
            let Some(range) = Extent1d::new(start, end) else {
                continue;
            };
            s.piece.range = range;
        }
        out.push(s);
    }
    if out.is_empty() {
        return fault(id, DirectrixFault::Outside);
    }
    let by = moved.into_iter().zip(is_ends).filter(|(_, end)| *end);
    Ok((out, by.map(|(by, _)| by).fold(0.0, f64::max)))
}
