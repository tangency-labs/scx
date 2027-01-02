// Written for solidcorex. Apache-2.0.
//! The disc of a `SWEPT_DISK_SOLID` and what it is swept along: a region, and the path of lines and
//! circular arcs that `scx-make` sweeps it on; a full ellipse ([`ellipse`]), an open quadratic
//! ([`quadratic`]) or an open cubic of one span that turns by less than half a turn ([`cubic`]). A ring
//! along one of those three, and a disc or a ring along any other path that is not all of lines and arcs,
//! is swept by [`free`]: parts of an ellipse or a parabola and splines of degree 2 or 3, alone or one
//! after another, and the lines and arcs between them.
//!
//! The curve may be of any kind that is made of such ([`directrix`]). It has no corner: what rounded
//! numbers leave of one is taken out of it, where no point of the solid is moved for that by more than
//! two points of the file may be apart ([`aligned`]).

mod closed;
mod cubic;
mod ellipse;
mod free;
mod quadratic;

use std::f64::consts::{PI, TAU};

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve};
use scx_make::{
    FrameError, MakeError, Path, PathFrame, Piece, Rotation, Shape, is_smooth_joint, sweep,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_p21::{Exchange, P21Error};
use scx_planar::{Region, Segment};

use crate::curves::directrix::way::{self, Way};
use crate::curves::directrix::{self, Stretch};
use crate::curves::{self, allowed};
use crate::geom::bounded::{CurvePiece, Rounded};
use crate::import::{BuildError, DirectrixFault, Note};
use crate::units::Resolved;

use super::tree::Count;

/// A disc or a ring, and what it is swept along.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Disc {
    /// The curve (entity id).
    directrix: u64,
    /// The parameters of it that the disc is swept between.
    span: [f64; 2],
    /// Its radius, and that of the hole in a ring (mm).
    radii: (f64, Option<f64>),
}

/// The disc of `radii` that is swept along the curve `#directrix` between its parameters `span`.
///
/// # Errors
///
/// What the data has wrong, at the entity that has it: a composite curve made of itself, or of what
/// is not in the file; and that of `count`.
pub(super) fn read(
    ex: &Exchange,
    directrix: u64,
    span: [f64; 2],
    radii: (f64, Option<f64>),
    count: &mut Count<'_>,
) -> Result<Disc, P21Error> {
    curves::check(ex, &[directrix], &mut |id, segments| match segments {
        Some(segments) => count.list(id, segments),
        None => count.go_on(),
    })?;
    Ok(Disc {
        directrix,
        span,
        radii,
    })
}

impl Disc {
    /// Sweep the disc of `#node` on what is left of `work`, reporting how far
    /// (mm) any point of the solid was moved for it at most: with the ends ([`directrix::part`]),
    /// the fit of a wall or what follows a joint ([`aligned`]). That is no more than is [`allowed`], all taken
    /// together.
    ///
    /// # Errors
    ///
    /// The fault of a curve; [`BuildError::Exhausted`] past `work` and [`BuildError::Cancelled`] once
    /// the caller's stop is set; [`BuildError::Directrix`] at the curve that a disc is not swept along,
    /// that starts at a corner, or that the disc reaches the centre of; and [`BuildError::Solid`]
    /// where the curves are apart, or too many, or come back so near that the solid would meet
    /// itself.
    pub(super) fn build(
        &self,
        ex: &Exchange,
        node: u64,
        context: &Resolved,
        cx: &mut Cx<'_>,
        work: &mut Budget,
    ) -> Result<(Brep, Vec<Note>), BuildError> {
        let res = cx.doc.resolution();
        let zone = res.zone().mm();
        let near = allowed(context, zone);
        let fault = |entity, cause| BuildError::Directrix { entity, cause };
        let (radius, _) = self.radii;
        let (mut stretches, ends) = directrix::part(
            ex,
            context,
            self.directrix,
            self.span,
            [radius, near],
            cx,
            work,
        )?;
        // Each is gone through a few times more, and then no more than a path has.
        charge(stretches.len(), cx.stop, work)?;
        for s in &mut stretches {
            if let Some(circle) = as_circle(&s.piece.curve) {
                s.piece.curve = circle;
            }
        }
        if let [s] = stretches.as_slice()
            && self.radii.1.is_none()
            && let Curve::Ellipse(e) = &s.piece.curve
            && (s.piece.range.length() - TAU).abs() <= 4.0 * f64::EPSILON * TAU
        {
            let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
            // The least radius of curvature is at the ends of the major axis.
            let bend = a.min(b) * a.min(b) / a.max(b);
            // Told as for an arc ([`tight`]).
            if radius >= bend - zone {
                return Err(fault(s.entity, DirectrixFault::Tight(bend)));
            }
            // Stay inside the file allowance and clear of both the spine and the first pinch.
            let tolerance = (near - ends)
                .min(zone)
                .min(0.25 * radius.min(bend - radius));
            let (body, by) = ellipse::tube(
                e,
                s.piece.range.min(),
                radius,
                tolerance,
                cx,
                work,
                node,
                s.entity,
            )?;
            let by = (ends + by).next_up();
            if by > near {
                return Err(fault(s.entity, DirectrixFault::Wall));
            }
            return Ok((body, vec![Note::DirectrixMoved { solid: node, by }]));
        }
        if let [s] = stretches.as_slice()
            && self.radii.1.is_none()
            && let Some(path) = s.quadratic(zone)
        {
            // The slowest it runs in its own parameter.
            let speed = path.speed.lo / s.piece.range.length();
            let lean = match &s.piece.curve {
                Curve::Nurbs(n) => sway(n, s.piece.range.min(), speed, s.rounded) * radius,
                _ => 0.0,
            };
            let ends = ends + lean + s.rounded.by.length();
            if ends.is_nan() || ends > near {
                return Err(fault(s.entity, DirectrixFault::Unsure));
            }
            return quadratic::tube(&path, radius, [ends, near], cx, work, node, s.entity);
        }
        if let [s] = stretches.as_slice()
            && self.radii.1.is_none()
            && let Some(path) = s.cubic()
            && let Curve::Nurbs(n) = &s.piece.curve
        {
            // By how far it turns: one that does by half a turn or more is for [`free`].
            let little =
                cubic::turns_little(&path, radius, zone, s.entity, |n| charge(n, cx.stop, work))?;
            if little {
                // As for a parabola: its caps lean for what its points are rounded by. It is one span.
                let lean = sway(n, s.piece.range.min(), path.slowest(), s.rounded) * radius;
                let ends = ends + lean + s.rounded.by.length();
                if ends.is_nan() || ends > near {
                    return Err(fault(s.entity, DirectrixFault::Unsure));
                }
                return cubic::tube(&path, radius, [ends, near], cx, work, node, s.entity);
            }
        }
        // Two points of a polyline that are one, or what a rounded parameter leaves of a curve: as
        // many as take the disc no farther than the zone, one after another.
        let (mut passed, mut before) = (0.0, None);
        stretches.retain(|s| {
            let long = length(&s.piece, radius).unwrap_or(f64::INFINITY);
            let stays = passed + long > zone;
            if stays {
                before.get_or_insert(passed);
                passed = 0.0;
            } else {
                passed += long;
            }
            stays
        });
        if stretches.iter().any(|s| s.is_free(zone)) {
            // A cap is where the path goes on without those before it or after it. Those between two that
            // stay leave a gap, which is told where it is closed.
            let ends = ends + before.unwrap_or(0.0).max(passed);
            return self.along(&stretches, [ends, near], cx, work, node);
        }
        let of = |at: usize| {
            let s: Option<&Stretch> = stretches.get(at);
            s.map_or(self.directrix, |s| s.entity)
        };
        let (mut pieces, mut moved) = (Vec::with_capacity(stretches.len()), ends);
        // Each spline leans from its own arc alone.
        let mut lean = 0.0_f64;
        // Every knot that is gone by.
        let mut spend = |n| charge(n, cx.stop, work);
        for s in &stretches {
            let kind = || fault(s.entity, DirectrixFault::Kind);
            let made = piece(&s.piece, radius, zone, near - moved, &mut spend)?;
            let (piece, by, off) = made.ok_or_else(kind)?;
            pieces.push(piece);
            moved += by;
            lean = lean.max(off);
            if lean > near - moved {
                return Err(kind());
            }
            // So does one from the way of the file's own points, where those it is made of are rounded.
            let tilt = tilt(&s.piece, s.rounded, &mut spend)?;
            lean = lean.max(off + tilt * radius + s.rounded.by.length());
            if lean.is_nan() || lean > near - moved {
                return Err(fault(s.entity, DirectrixFault::Unsure));
            }
        }
        moved += lean;
        if let Some((at, arc)) = tight(&pieces, radius, zone, curves::near(context)) {
            return Err(fault(of(at), DirectrixFault::Tight(arc)));
        }
        let gap = |pieces: &[Piece]| Some(pieces.first()?.start().distance(pieces.last()?.end()));
        let closes = gap(&pieces).is_some_and(|gap| gap <= near);
        if let Some((straight, by)) = aligned(&pieces, radius, near - moved)
            && (!closes || gap(&straight).is_some_and(|gap| gap <= zone))
        {
            pieces = straight;
            moved += by;
        }
        let solid = |cause: MakeError| BuildError::Solid {
            entity: node,
            cause: Box::new(cause),
        };
        let path = Path::reaching(&pieces, res, radius).map_err(|why| match why {
            FrameError::DoublesBack { index } => fault(of(index), DirectrixFault::Corner(PI)),
            why => solid(why.into()),
        })?;
        for (at, (_, _, corner)) in path.joints().enumerate() {
            if let Some(corner) = corner {
                return Err(fault(of(at), DirectrixFault::Corner(corner.angle)));
            }
        }
        if closes {
            // Round it the end meets the start.
            if let Some(gap) = gap(&pieces).filter(|&gap| gap > zone) {
                return Err(solid(FrameError::Gap { index: 0, gap }.into()));
            }
            let ends = pieces.first().and_then(Piece::tangents);
            let ends = ends.zip(pieces.last().and_then(Piece::tangents));
            if let Some(((to, _), (_, from))) = ends
                && !is_smooth_joint(from, to, radius, res)
            {
                let corner = DirectrixFault::Corner(angle(from, to));
                return Err(fault(of(0), corner));
            }
            if pieces.len() > 1 {
                let mut spend = |n| charge(n, cx.stop, work);
                let clear = closed::keeps_clear(&pieces, radius, zone, &mut spend)?;
                clear.map_err(|why| solid(MakeError::Refused(why)))?;
            }
        }
        let body = cx
            .metered(work, |cx| self.swept(&path, cx))
            .map_err(|cause| super::solid_error(node, cause))?;
        let notes = (moved > zone).then_some(Note::DirectrixMoved {
            solid: node,
            by: moved,
        });
        Ok((body, notes.into_iter().collect()))
    }

    /// The solid of the node `#node` along `stretches` that no path of lines and arcs is: up to `ends`
    /// (mm) off at an end already, and to be off by no more than `near`.
    fn along(
        &self,
        stretches: &[Stretch],
        [ends, near]: [f64; 2],
        cx: &mut Cx<'_>,
        work: &mut Budget,
        node: u64,
    ) -> Result<(Brep, Vec<Note>), BuildError> {
        let fault = |entity, cause| BuildError::Directrix { entity, cause };
        let (radius, _) = self.radii;
        // Each span of a spline is made a piece of.
        for s in stretches {
            charge(curves::between_knots(&s.piece).count(), cx.stop, work)?;
        }
        let zone = cx.doc.resolution().zone().mm();
        let mut spend = |n| charge(n, cx.stop, work);
        let mut parts = Vec::with_capacity(stretches.len());
        let mut off = 0.0_f64;
        for (at, s) in stretches.iter().enumerate() {
            for piece in way::smooth_parts(&s.piece) {
                let arc = match &piece.curve {
                    // One that is an arc is that, where next to nothing is lost.
                    Curve::Nurbs(n) if n.degree() != 1 => {
                        let mut pay = |n| spend(usize::try_from(n).unwrap_or(usize::MAX));
                        let arc = piece.curve.as_arc_by(piece.range, 0.01 * zone, &mut pay)?;
                        arc.map(|(circle, range, _)| (circle, range))
                    }
                    _ => None,
                };
                let lean = match &arc {
                    Some((circle, _)) => leaning(&piece, circle, &mut spend)?,
                    None => None,
                };
                let Some(((circle, range), lean)) = arc.zip(lean) else {
                    parts.push((piece, s.entity, at));
                    continue;
                };
                let tilt = tilt(&piece, s.rounded, &mut spend)?;
                off = off.max(0.01 * zone + (lean + tilt) * radius + s.rounded.by.length());
                let curve = Curve::Circle(circle);
                parts.push((CurvePiece { curve, range }, s.entity, at));
            }
        }
        let made = Way::along(parts.iter().map(|(p, id, at)| (p, *id, *at)), radius);
        let (way, lost) = made.map_err(|entity| fault(entity, DirectrixFault::Kind))?;
        let mut ends = ends + lost;
        for s in stretches {
            // A spline leans on each of its own pieces, below.
            let tilt = match &s.piece.curve {
                Curve::Nurbs(n) if n.degree() != 1 => 0.0,
                _ => tilt(&s.piece, s.rounded, &mut spend)?,
            };
            off = off.max(s.rounded.by.length() + tilt * radius);
        }
        for run in &way.runs {
            if let Some(s) = stretches.get(run.part) {
                off = off.max(s.rounded.by.length() + leans(s, run, &mut spend)? * radius);
            }
        }
        ends += off;
        if ends.is_nan() || ends > near {
            let entity = stretches.first().map_or(node, |s| s.entity);
            return Err(fault(entity, DirectrixFault::Unsure));
        }
        free::tube(way, self.radii, [ends, near], cx, work, node)
    }

    /// The disc swept along `path`.
    fn swept(&self, path: &Path, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
        let circle = |radius: f64| Segment::Circle {
            centre: Point2::new(0.0, 0.0),
            radius,
            seam: UnitVec2::X,
            sense: Sense::Forward,
        };
        let (radius, inner) = self.radii;
        let hole = inner.map(|inner| vec![circle(inner)]);
        let holes = hole.into_iter().collect();
        let region = Region::new(vec![circle(radius)], holes, cx.doc.resolution())?;
        let start = path.joints().next().and_then(|(piece, _, _)| {
            let at = piece.start();
            let along = piece.tangents()?.0;
            Frame::new(at, along.as_vec(), along.as_vec().any_perp().as_vec())
        });
        let start = start.ok_or_else(|| MakeError::from(FrameError::Pieces(0)))?;
        let plain = PathFrame::Shaped(Shape::PLAIN);
        Ok(sweep(&region, &start, path, &plain, cx)?.body)
    }
}

/// The circle that an ellipse of equal axes is, with the same parameter.
fn as_circle(curve: &Curve) -> Option<Curve> {
    let Curve::Ellipse(e) = curve else {
        return None;
    };
    let radius = e.semi_x();
    if radius != e.semi_y() {
        return None;
    }
    Circle::new(*e.frame(), radius, e.sense())
        .ok()
        .map(Curve::Circle)
}

/// Charges `n` things to `work` before they are gone through, unless the caller has set `stop`.
fn charge(n: usize, stop: &Stop, work: &mut Budget) -> Result<(), BuildError> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    let n = u64::try_from(n).unwrap_or(u64::MAX);
    work.charge(n).map_err(BuildError::Exhausted)
}

/// How far any point of a disc of `radius` goes along `piece` at most (mm), where that is straight or
/// of a circle.
fn length(piece: &CurvePiece, radius: f64) -> Option<f64> {
    match &piece.curve {
        Curve::Circle(c) => Some((c.radius().mm() + radius) * piece.range.length()),
        Curve::Line(_) => Some(chord(piece)),
        Curve::Nurbs(n) if n.degree() == 1 => Some(chord(piece)),
        _ => None,
    }
}

fn chord(piece: &CurvePiece) -> f64 {
    let [from, to] = piece.ends();
    from.distance(to)
}

/// `piece` as a piece of a path: it is straight, or an arc of a circle within the document's `zone`.
/// One is all of the circle where no point of a disc of `radius` goes farther than `near` from one of
/// its ends to the other round it. And how far (mm) one goes, where it is made so; and how far one is
/// from its place for the arc that a spline is taken for ([`leaning`]).
///
/// # Errors
///
/// That of `spend`, which pays for each knot before it is gone by.
fn piece(
    piece: &CurvePiece,
    radius: f64,
    zone: f64,
    near: f64,
    spend: &mut Spend<'_>,
) -> Result<Option<(Piece, f64, f64)>, BuildError> {
    let arc = |c: &Circle, over: Extent1d| {
        let turn = over.length();
        let open = (turn - TAU).abs() * (c.radius().mm() + radius);
        let whole = open <= near;
        let axis = c.frame().z();
        let arc = Piece::Arc {
            centre: c.frame().origin(),
            axis: match c.sense() {
                Sense::Forward => axis,
                Sense::Reversed => -axis,
            },
            start: c.point(over.min()),
            angle: if whole { TAU } else { turn },
        };
        (arc, if whole { open } else { 0.0 })
    };
    Ok(match &piece.curve {
        Curve::Circle(c) => {
            let (arc, open) = arc(c, piece.range);
            Some((arc, open, 0.0))
        }
        Curve::Nurbs(n) if n.degree() != 1 => {
            let Some((circle, over)) = piece.curve.as_arc(piece.range, zone) else {
                return Ok(None);
            };
            let (arc, open) = arc(&circle, over);
            leaning(piece, &circle, spend)?.map(|lean| (arc, open, lean * radius))
        }
        Curve::Line(_) | Curve::Nurbs(_) => {
            let [from, to] = piece.ends();
            Some((Piece::Line { from, to }, 0.0, 0.0))
        }
        _ => None,
    })
}

/// What pays for so many things before they are gone through, and ends that with its error.
type Spend<'a> = dyn FnMut(usize) -> Result<(), BuildError> + 'a;

/// The greatest angle between the spline `piece` and `circle`, which goes along it, where a disc swept
/// along it has an end or a corner: at the ends of the piece and at its knots. Between those the discs
/// before and after are where it is off. A short spline is within the zone of a circle that its ends
/// lean from by more than that, at the rim.
///
/// # Errors
///
/// That of `spend`, for each range between knots.
fn leaning(
    piece: &CurvePiece,
    circle: &Circle,
    spend: &mut Spend<'_>,
) -> Result<Option<f64>, BuildError> {
    let mut most = 0.0_f64;
    for range in curves::between_knots(piece) {
        spend(1)?;
        for (t, side) in [
            (range.min(), Approach::Above),
            (range.max(), Approach::Below),
        ] {
            let at = piece.curve.jet::<1>(t, side);
            let [along] = at.d;
            let out = at.point - circle.frame().origin();
            let round = circle.frame().z().as_vec().cross(out);
            let Some((along, round)) = along.normalized().zip(round.normalized()) else {
                return Ok(None);
            };
            most = most.max(angle(along, round));
        }
    }
    Ok(Some(most))
}

/// The greatest angle that `piece` may lean by, at an end or a knot of it, for what the points that it is
/// made of are `rounded` by, and where it is straight for what its own ends are: the shorter it is, the
/// more. Any angle where they do not tell its way at all.
///
/// # Errors
///
/// That of `spend`, for each range between knots.
fn tilt(piece: &CurvePiece, rounded: Rounded, spend: &mut Spend<'_>) -> Result<f64, BuildError> {
    let [from, to] = piece.ends();
    let long = from.distance(to);
    let range = piece.range;
    // The largest numbers that each coordinate of its two ends was made of, and how far the points that
    // say its way are apart.
    let (ends, leg) = match &piece.curve {
        Curve::Line(line) => {
            let reach = range.min().abs() + range.max().abs();
            let ends = size(line.origin().to_vec()) * 2.0 + size(line.direction()) * reach;
            (ends, long)
        }
        Curve::Nurbs(n) if n.degree() == 1 => {
            let knots = n.knots();
            let after = |t: f64| knots.partition_point(|k| *k <= t);
            // The leg that sets out from its first end: a middle may be rounded onto the next.
            let end = after(range.min()).min(n.points().len()).max(2);
            let Some([p, q]) = n.points().get(end - 2..end) else {
                return Ok(f64::INFINITY);
            };
            let [p, q] = [p, q].map(|p| Point3::from_array(*p));
            let made_of = |t: f64| {
                // One of the points that it is made of.
                let on = after(t).checked_sub(1).and_then(|k| knots.get(k)) == Some(&t);
                if on && n.weights().is_none() {
                    Vec3::ZERO
                } else {
                    size(p.to_vec()) + size(q.to_vec())
                }
            };
            (made_of(range.min()) + made_of(range.max()), p.distance(q))
        }
        Curve::Nurbs(n) => {
            let mut most = 0.0_f64;
            for part in curves::between_knots(piece) {
                spend(1)?;
                for (t, side) in [(part.min(), Approach::Above), (part.max(), Approach::Below)] {
                    let [along] = piece.curve.jet::<1>(t, side).d;
                    most = most.max(sway(n, part.min(), along.length(), rounded));
                }
            }
            return Ok(most);
        }
        _ => return Ok(0.0),
    };
    let own = across(ends, from, to) * 4.0 * f64::EPSILON / long;
    Ok(sine(own + across(rounded.by, from, to) * 2.0 / leg))
}

/// The size of each coordinate of `v`.
fn size(v: Vec3) -> Vec3 {
    v.map(f64::abs)
}

/// The angle whose sine is `part`: any where that is no sine.
fn sine(part: f64) -> f64 {
    if part < 1.0 {
        fmath::asin(part)
    } else {
        f64::INFINITY
    }
}

/// How far across the way between two points one of them may be, where each coordinate is off by as much
/// as `off` has. Each is rounded by itself, so one that is the same all along leans nothing.
fn across(off: Vec3, from: Point3, to: Point3) -> f64 {
    let Some(way) = (to - from).normalized() else {
        return f64::INFINITY;
    };
    let way = way.as_vec();
    [
        (off.x, fmath::hypot(way.y, way.z)),
        (off.y, fmath::hypot(way.z, way.x)),
        (off.z, fmath::hypot(way.x, way.y)),
    ]
    .into_iter()
    .filter(|(_, across)| *across > 0.0)
    .map(|(off, across)| off * across)
    .sum()
}

/// The greatest angle that the way of `run`, a part of `s`, is off by for what the points of that are
/// rounded by, where it is a spline: 0 where it is none.
///
/// # Errors
///
/// That of `spend`, which pays for each part of the run before it is gone by.
fn leans(s: &Stretch, run: &way::Run, spend: &mut Spend<'_>) -> Result<f64, BuildError> {
    let mut most = 0.0_f64;
    let Curve::Nurbs(n) = &s.piece.curve else {
        return Ok(most);
    };
    if n.degree() == 1 || s.rounded.by == Vec3::ZERO {
        return Ok(most);
    }
    for piece in run.pieces.iter().filter(|piece| piece.is_polynomial()) {
        spend(way::Piece::PARTS.into())?;
        most = most.max(sway(n, piece.span[0], piece.slowest(), s.rounded));
    }
    Ok(most)
}

/// The greatest angle that the way of `n` is off by on the span that `t` starts or is in, where it runs
/// no slower than `speed` and its points are `rounded`. Its velocity is a sum of the points whose
/// factors, all their signs left out, come to no more than twice the degree over the span; with
/// weights, to as many times that as twice the greatest of them has the least.
///
/// `t` is no middle of a span: two knots may have no number between them, and it is then rounded onto
/// the next.
fn sway(n: &NurbsCurve<3>, t: f64, speed: f64, rounded: Rounded) -> f64 {
    let off = rounded.by.length();
    if off == 0.0 {
        return 0.0;
    }
    let knots = n.knots();
    let next = knots.partition_point(|k| *k <= t);
    let span = next.checked_sub(1).and_then(|k| knots.get(k));
    let Some((from, to)) = span.zip(knots.get(next)) else {
        return f64::INFINITY;
    };
    let degree = u32::try_from(n.degree()).map_or(f64::INFINITY, f64::from);
    let weights = match (n.weights(), rounded.uneven) {
        (None, _) => 1.0,
        (Some(_), Some(times)) => 2.0 * times,
        (Some(_), None) => f64::INFINITY,
    };
    sine(off * weights * 2.0 * degree / (to - from) / speed)
}

/// The angle between two directions, in radians.
fn angle(a: UnitVec3, b: UnitVec3) -> f64 {
    let (a, b) = (a.as_vec(), b.as_vec());
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The first arc of `pieces`, and its radius (mm), that a disc of `radius` reaches past the centre
/// of; or up to it in half a turn, where the solid would touch itself. Arcs of one circle that follow
/// one another turn together, their centres no more than `near` apart; those that bend another way
/// touch at no centre of one another.
fn tight(pieces: &[Piece], radius: f64, zone: f64, near: f64) -> Option<(usize, f64)> {
    // The centre and the axis of the arc before, and how far it is turned about them.
    let mut bend: Option<(Point3, UnitVec3, f64)> = None;
    for (at, piece) in pieces.iter().enumerate() {
        let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *piece
        else {
            bend = None;
            continue;
        };
        let arc = start.distance(centre);
        let before = bend.filter(|(of, about, _)| {
            of.distance(centre) <= near && about.as_vec().dot(axis.as_vec()) > 0.0
        });
        let turned = before.map_or(0.0, |(_, _, turned)| turned) + angle;
        // Two quarters are a half, whatever their last digits.
        if radius > arc + zone || (radius >= arc - zone && turned >= PI - 1e-9) {
            return Some((at, arc));
        }
        bend = Some((centre, axis, turned));
    }
    None
}

/// `pieces` each moved to start where the one before it ends, and turned to go on the way that one
/// goes: rounded numbers leave them a little apart, and the solid then has a wall for each with none
/// between. And how far (mm) any point of a solid of `radius` about them is moved at most.
///
/// `None` where that is more than `near`.
fn aligned(pieces: &[Piece], radius: f64, near: f64) -> Option<(Vec<Piece>, f64)> {
    let mut out: Vec<Piece> = Vec::with_capacity(pieces.len());
    let mut most = 0.0_f64;
    for piece in pieces {
        let (at, along) = (piece.start(), piece.tangents()?.0);
        let (to, way) = match out.last() {
            Some(before) => (before.end(), before.tangents()?.1),
            None => (at, along),
        };
        // One that is there already is not rounded again.
        if to == at && way == along {
            out.push(*piece);
            continue;
        }
        let by = angle(along, way);
        // A half turn has no axis, nor has none.
        let axis = along.as_vec().cross(way.as_vec()).normalized();
        let turn = axis.map_or(Rotation::IDENTITY, |axis| Rotation::about(axis, by));
        let place = |p: Point3| to + turn.apply(p - at);
        let (moved, wide, lean) = match *piece {
            Piece::Line { to: end, .. } => {
                let long = at.distance(end);
                let end = to + way.as_vec() * long;
                // Its way is that between two points that are rounded where they are now.
                let made_of = size(to.to_vec()) + size(end.to_vec());
                let lean = sine(across(made_of, to, end) * 4.0 * f64::EPSILON / long);
                (Piece::Line { from: to, to: end }, long, lean)
            }
            Piece::Arc {
                centre,
                axis,
                angle,
                ..
            } => {
                let moved = Piece::Arc {
                    centre: place(centre),
                    axis: turn.apply(axis.as_vec()).normalized()?,
                    start: to,
                    angle,
                };
                (moved, 2.0 * at.distance(centre), 0.0)
            }
            Piece::Helix { .. } => return None,
        };
        most = most.max(at.distance(to) + by * (wide + radius) + lean * radius);
        if most > near {
            return None;
        }
        out.push(moved);
    }
    Some((out, most))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;

    use super::*;

    /// What `tilt` says, with nothing that ends it.
    fn free(piece: &CurvePiece, rounded: Rounded) -> f64 {
        tilt(piece, rounded, &mut |_| Ok(())).unwrap()
    }

    /// An arc of a quarter in `count` pieces, each a rational quadratic between double knots, moved so
    /// that its points are rounded; and how many weights were looked at to make it.
    fn long_arc(count: usize) -> (CurvePiece, Rounded, usize) {
        use scx_p21::part42::geom::{
            BSplineCurve, Curve as FileCurve, CurveForm, KnotSpec, Logical,
        };
        use scx_p21::product::Operator;

        use crate::geom::bounded::{Feet, pieces};

        let step = std::f64::consts::FRAC_PI_4 / count as f64;
        let of = |i: usize| {
            let (cos, sin) = (fmath::cos(step * i as f64), fmath::sin(step * i as f64));
            let far = if i % 2 == 1 {
                10.0 / fmath::cos(step)
            } else {
                10.0
            };
            let weight = if i % 2 == 1 { fmath::cos(step) } else { 1.0 };
            ([far * cos, far * sin, 0.0], weight)
        };
        let (points, weights) = (0..=2 * count).map(of).unzip();
        let mut multiplicities = vec![2; count + 1];
        multiplicities[0] = 3;
        multiplicities[count] = 3;
        let spline = FileCurve::BSpline(Box::new(BSplineCurve {
            degree: 2,
            points,
            weights: Some(weights),
            knots: (0..=count).map(|k| k as f64).collect(),
            multiplicities,
            form: CurveForm::Unspecified,
            closed: Logical::False,
            self_intersect: Logical::False,
            knot_spec: KnotSpec::Unspecified,
        }));
        let moved = FileCurve::Replica {
            parent: spline.into(),
            transformation: Operator {
                axis1: None,
                axis2: None,
                axis3: None,
                origin: [0.1, 0.3, 0.0],
                scale: None,
                scale2: None,
                scale3: None,
            },
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut feet = Feet {
            near: 1e-3,
            scaled: false,
            budget: &mut budget,
            stop: &stop,
            looked_at: 0,
        };
        let made = pieces(&moved, &mut feet).unwrap();
        let [drawn] = &made[..] else {
            panic!("{made:?}")
        };
        (drawn.piece.clone(), drawn.written.rounded, feet.looked_at)
    }

    /// The weights are looked at once, where the curve is made, and each range between knots is paid
    /// for each time it is gone by: twice as many take twice as much and no more.
    #[test]
    fn a_long_arc_is_gone_through_as_often_as_it_is_long() {
        for count in [64, 128] {
            let (long, rounded, looked) = long_arc(count);
            assert_eq!(looked, 2 * count + 1);
            assert!(rounded.by.length() > 0.0);
            let mut spent = 0;
            let mut spend = |n| {
                spent += n;
                Ok(())
            };
            let made = piece(&long, 1.0, 1e-5, 1e-3, &mut spend).unwrap();
            assert!(matches!(made, Some((Piece::Arc { .. }, _, _))));
            let lean = tilt(&long, rounded, &mut spend).unwrap();
            assert!(lean > 0.0 && lean < 1e-6, "{lean}");
            assert_eq!(spent, 2 * count);
        }
    }

    /// A stop that is set late on the way along the knots ends it there, and so does a budget.
    #[test]
    fn a_long_arc_is_left_where_it_is_told_to() {
        let count = 64;
        let (long, rounded, _) = long_arc(count);
        let (circle, _) = long.curve.as_arc(long.range, 1e-5).unwrap();
        for leans in [false, true] {
            let go = |spend: &mut Spend<'_>| {
                if leans {
                    leaning(&long, &circle, spend).map(drop)
                } else {
                    tilt(&long, rounded, spend).map(drop)
                }
            };
            let (stop, mut budget, mut calls) = (Stop::new(), Budget::unlimited(), 0);
            let ended = go(&mut |n| {
                calls += 1;
                if calls == count - 1 {
                    stop.set();
                }
                charge(n, &stop, &mut budget)
            });
            assert!(matches!(ended, Err(BuildError::Cancelled)), "{ended:?}");
            assert_eq!(calls, count - 1);
            let (stop, mut budget) = (Stop::new(), Budget::new(63));
            let ended = go(&mut |n| charge(n, &stop, &mut budget));
            assert!(matches!(ended, Err(BuildError::Exhausted(_))), "{ended:?}");
        }
    }

    /// A degree, the knots, and the weights where there are any.
    type Case<'a> = (usize, &'a [f64], Option<&'a [f64]>);

    /// Whichever way each coordinate of each point is off, a spline leans by no more than is said at
    /// its ends and its knot, of degree one, two and three, with weights and without, and not by much
    /// less than the bound where it is straight.
    #[test]
    fn a_piece_leans_by_no_more_than_its_points_are_off() {
        let off = Vec3::new(1e-6, 3e-6, 2e-6);
        let points = [
            [0.0, 0.0, 0.0],
            [0.01, 0.002, 0.0],
            [0.02, 0.005, 0.001],
            [0.03, 0.009, 0.003],
        ];
        let cases: [Case<'_>; 5] = [
            (1, &[0.0, 0.0, 1.0, 1.0], None),
            (2, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0], None),
            (2, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0], Some(&[1.0, 0.6, 1.0])),
            (2, &[0.0, 0.0, 0.0, 1.0, 3.0, 3.0, 3.0], None),
            (
                3,
                &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                Some(&[1.0, 2.0, 0.5, 1.0]),
            ),
        ];
        for (degree, knots, weights) in cases {
            let count = knots.len() - degree - 1;
            let made = |signs: usize| {
                let mut signs = signs;
                let mut moved = |at: f64, by: f64| {
                    let by = if signs % 2 == 1 { by } else { -by };
                    signs /= 2;
                    at + by
                };
                let by = off.to_array();
                let of = points.iter().take(count);
                let of = of.map(|p| [0, 1, 2].map(|k| moved(p[k], by[k]))).collect();
                let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
                let made = NurbsCurve::new(knots, of, weights.map(<[f64]>::to_vec)).unwrap();
                let range = Extent1d::new(made.domain().min(), made.domain().max()).unwrap();
                CurvePiece {
                    curve: Curve::Nurbs(Arc::new(made)),
                    range,
                }
            };
            // The points between, which none of these is.
            let ways = |piece: &CurvePiece| -> Vec<UnitVec3> {
                let parts = curves::between_knots(piece);
                let ends =
                    parts.flat_map(|r| [(r.min(), Approach::Above), (r.max(), Approach::Below)]);
                let way = |(t, side)| piece.curve.jet::<1>(t, side).d[0].normalized().unwrap();
                ends.map(way).collect()
            };
            // Two that are off to opposite sides are twice as far from one another.
            let all = 1_usize << (3 * count);
            let mut most = 0.0_f64;
            let mut least = f64::INFINITY;
            for signs in 0..all / 2 {
                let [one, other] = [made(signs), made(all - 1 - signs)];
                let [one_leans, other_leans] = [&one, &other].map(|piece| {
                    let Curve::Nurbs(n) = &piece.curve else {
                        panic!("{piece:?}")
                    };
                    let uneven = n.weights().map(|w| {
                        let most = w.iter().copied().fold(0.0, f64::max);
                        most / w.iter().copied().fold(f64::INFINITY, f64::min)
                    });
                    free(piece, Rounded { by: off, uneven })
                });
                least = least.min(one_leans).min(other_leans);
                let apart = ways(&one).into_iter().zip(ways(&other));
                most = apart.fold(most, |most, (a, b)| most.max(angle(a, b)));
            }
            assert!(most / 2.0 <= least * 1.001, "{degree}: {most} {least}");
            assert!(least < 40.0 * most, "{degree}: {most} {least}");
            assert!(degree > 1 || least < most, "{most} {least}");
        }
    }
}
