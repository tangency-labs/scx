// Written for solidcorex. Apache-2.0.
//! The disc of a `SWEPT_DISK_SOLID` and what it is swept along: a region, and the path of lines and
//! circular arcs that `scx-make` sweeps it on.
//!
//! The curve may be of any kind that is made of such ([`directrix`]). It has no corner: what rounded
//! numbers leave of one is taken out of it, where no point of the solid is moved for that by more than
//! two points of the file may be apart ([`aligned`]).

mod closed;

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
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;
use scx_p21::{Exchange, P21Error};
use scx_planar::{Region, Segment};

use crate::curves::directrix::{self, Stretch};
use crate::curves::{self, allowed};
use crate::geom::bounded::CurvePiece;
use crate::import::{BuildError, DirectrixFault};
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
    /// The path the disc of the solid `#node` is swept along, on what is left of `work`, and how far
    /// (mm) any point of the solid was moved for it at most: with the ends ([`directrix::part`]),
    /// or with what follows a joint ([`aligned`]). That is no more than is [`allowed`], all taken
    /// together.
    ///
    /// # Errors
    ///
    /// The fault of a curve; [`BuildError::Exhausted`] past `work` and [`BuildError::Cancelled`] once
    /// the caller's stop is set; [`BuildError::Directrix`] at the curve that a disc is not swept along,
    /// that starts at a corner, or that the disc reaches the centre of; and [`BuildError::Solid`]
    /// where the curves are apart, or too many, or come back so near that the solid would meet
    /// itself.
    pub(super) fn path(
        &self,
        ex: &Exchange,
        node: u64,
        context: &Resolved,
        cx: &mut Cx<'_>,
        work: &mut Budget,
    ) -> Result<(Path, f64), BuildError> {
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
        // Two points of a polyline that are one, or what a rounded parameter leaves of a curve: as
        // many as take the disc no farther than the zone, one after another.
        let mut passed = 0.0;
        stretches.retain(|s| {
            passed += length(&s.piece, radius).unwrap_or(f64::INFINITY);
            let stays = passed > zone;
            if stays {
                passed = 0.0;
            }
            stays
        });
        let of = |at: usize| {
            let s: Option<&Stretch> = stretches.get(at);
            s.map_or(self.directrix, |s| s.entity)
        };
        let (mut pieces, mut moved) = (Vec::with_capacity(stretches.len()), ends);
        // Each spline leans from its own arc alone.
        let mut lean = 0.0_f64;
        for s in &stretches {
            let kind = || fault(s.entity, DirectrixFault::Kind);
            let (piece, by, off) = piece(&s.piece, radius, zone, near - moved).ok_or_else(kind)?;
            pieces.push(piece);
            moved += by;
            lean = lean.max(off);
            if lean > near - moved {
                return Err(kind());
            }
        }
        moved += lean;
        if let Some((at, arc)) = tight(&pieces, radius, zone, curves::near(context)) {
            return Err(fault(of(at), DirectrixFault::Tight(arc)));
        }
        let gap = |pieces: &[Piece]| Some(start(pieces.first()?).distance(end(pieces.last()?)));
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
        Ok((path, moved))
    }

    /// The disc swept along `path`.
    pub(super) fn swept(&self, path: &Path, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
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
            let at = start(piece);
            let along = piece.tangents()?.0;
            Frame::new(at, along.as_vec(), along.as_vec().any_perp().as_vec())
        });
        let start = start.ok_or_else(|| MakeError::from(FrameError::Pieces(0)))?;
        let plain = PathFrame::Shaped(Shape::PLAIN);
        Ok(sweep(&region, &start, path, &plain, cx)?.body)
    }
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
fn piece(piece: &CurvePiece, radius: f64, zone: f64, near: f64) -> Option<(Piece, f64, f64)> {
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
    match &piece.curve {
        Curve::Circle(c) => {
            let (arc, open) = arc(c, piece.range);
            Some((arc, open, 0.0))
        }
        Curve::Nurbs(n) if n.degree() != 1 => {
            let (circle, over) = piece.curve.as_arc(piece.range, zone)?;
            let (arc, open) = arc(&circle, over);
            Some((arc, open, leaning(piece, &circle)? * radius))
        }
        Curve::Line(_) | Curve::Nurbs(_) => {
            let [from, to] = piece.ends();
            Some((Piece::Line { from, to }, 0.0, 0.0))
        }
        _ => None,
    }
}

/// The greatest angle between the spline `piece` and `circle`, which goes along it, where a disc swept
/// along it has an end or a corner: at the ends of the piece and at its knots. Between those the discs
/// before and after are where it is off. A short spline is within the zone of a circle that its ends
/// lean from by more than that, at the rim.
fn leaning(piece: &CurvePiece, circle: &Circle) -> Option<f64> {
    let mut most = 0.0_f64;
    for range in curves::between_knots(piece) {
        for (t, side) in [
            (range.min(), Approach::Above),
            (range.max(), Approach::Below),
        ] {
            let at = piece.curve.jet::<1>(t, side);
            let [along] = at.d;
            let out = at.point - circle.frame().origin();
            let round = circle.frame().z().as_vec().cross(out);
            most = most.max(angle(along.normalized()?, round.normalized()?));
        }
    }
    Some(most)
}

/// Where `piece` starts.
const fn start(piece: &Piece) -> Point3 {
    match *piece {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
    }
}

/// Where `piece`, a line or an arc, ends.
fn end(piece: &Piece) -> Point3 {
    match *piece {
        Piece::Line { to, .. } => to,
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => centre + Rotation::about(axis, angle).apply(start - centre),
    }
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
        let (at, along) = (start(piece), piece.tangents()?.0);
        let (to, way) = match out.last() {
            Some(before) => (end(before), before.tangents()?.1),
            None => (at, along),
        };
        let by = angle(along, way);
        // A half turn has no axis, nor has none.
        let axis = along.as_vec().cross(way.as_vec()).normalized();
        let turn = axis.map_or(Rotation::IDENTITY, |axis| Rotation::about(axis, by));
        let place = |p: Point3| to + turn.apply(p - at);
        let (moved, across) = match *piece {
            Piece::Line { to: end, .. } => {
                let long = at.distance(end);
                let end = to + way.as_vec() * long;
                (Piece::Line { from: to, to: end }, long)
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
                (moved, 2.0 * at.distance(centre))
            }
            Piece::Helix { .. } => return None,
        };
        most = most.max(at.distance(to) + by * (across + radius));
        if most > near {
            return None;
        }
        out.push(moved);
    }
    Some((out, most))
}
