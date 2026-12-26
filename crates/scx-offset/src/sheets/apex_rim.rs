// Written for solidcorex. Apache-2.0.
//! The rim an apex leaves on a sheet moved away from its axis (row PF7215), and the ball that
//! closes it.
//!
//! A turned face with an end on the axis not square to it (a cone's tip, a spline's sharp pole)
//! has one normal for each meridian there. Moved by `d` away from the axis its end is the circle
//! those normals sweep, [`Rim`], in place of the point: the source's collapsed edge becomes an
//! edge on that circle.
//!
//! A face turned the whole way round closes its rim, and the offset of the point is the ball of
//! radius `|d|` about it: the part from the rim to the axis is a face of its own, tangent to the
//! moved face along the rim ([`Rim::cap`]). A face turned part of the way has its rim open: its
//! two meridians there end apart, and no face is added. Both as the pin's `offset_faces`, whose
//! `build_offset_of_vertex` caps a point where one edge closes on itself.

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, ShellId, UseGeom,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Sphere, Surface, net_revolution, revolution_axis};

use super::{EdgeImage, OffsetSheetsError, absent};
use crate::faces::FaceOffset;
use crate::surface::Route;

/// The circle an apex's normals sweep on the moved face, from the image of the start of the
/// source's collapsed edge to that of its end.
#[derive(Debug, Clone, Copy)]
pub(super) struct Rim {
    centre: Point3,
    /// The axis, the rim turning right-handed about it from `start` to `end`.
    axis: Vec3,
    radius: f64,
    start: Point3,
    end: Point3,
    /// The source surface's tip, where the rim is proved the circle its normals sweep: `start`
    /// stands off it by the distance moved along the normal. Never the body's vertex, which may
    /// stand off the surface by its reach, and through whose ball the same rim may run on the
    /// other side. `None` where the source's edge is not at the tip.
    tip: Option<Point3>,
}

impl Rim {
    /// The rim of the collapsed edge `u` uses on the face on `source`, moved as `made`; `None`
    /// where the moved edge is still a point: within `zone` of the axis, on any surface but a
    /// revolution, and where the offset goes towards the axis, whose surface is cut there or
    /// crosses it.
    ///
    /// # Errors
    ///
    /// [`EdgeImage::NoPcurve`] where the edge leaves a rim and its use has no pcurve to say how
    /// far round it runs.
    pub(super) fn of(
        source: &Surface,
        made: &FaceOffset,
        u: &EdgeUse,
        zone: f64,
    ) -> Result<Option<Self>, EdgeImage> {
        let (from, to) = match &u.geom {
            UseGeom::Pcurve { curve, interval } => (
                curve.point(interval.min()),
                Some(curve.point(interval.max())),
            ),
            UseGeom::Point(p) => (*p, None),
        };
        let (moved, map) = (&made.offset.surface, &made.offset.map);
        let at = map.apply(from);
        let axis = match (made.offset.route, source, moved) {
            // the nappe the face is on: past the moved apex the radius is negative
            (Route::Closed, Surface::Cone(k), Surface::Cone(m)) => {
                (m.radius().mm() + m.slope() * at.y > 0.0)
                    .then(|| (k.frame().origin(), *k.frame().z()))
            }
            // perf: one more reading of the net a pole's edge, on a revolution's net alone
            (Route::Revolved, Surface::Nurbs(n), _) => {
                net_revolution(n).map(|r| (r.centre, r.axis))
            }
            (Route::Revolved, s, _) => revolution_axis(s),
            _ => None,
        };
        let Some((o, z)) = axis else {
            return Ok(None);
        };
        // An offset cut where it crosses the axis no longer holds the apex's parameter.
        let domain = moved.domain();
        if !(domain.u.holds(at.x) && domain.v.holds(at.y)) {
            return Ok(None);
        }
        let start = moved.point(at);
        let centre = o + z * (start - o).dot(z);
        let out = start - centre;
        let radius = out.length();
        if radius <= zone {
            return Ok(None);
        }
        let to = map.apply(to.ok_or(EdgeImage::NoPcurve)?);
        let jet = moved.jet::<1>(at, [Approach::Above; 2]);
        let [su, sv] = [jet.get(1, 0), jet.get(0, 1)].map(|d| d.unwrap_or(Vec3::ZERO));
        let along = su * (to.x - at.x) + sv * (to.y - at.y);
        let turn = z.dot(out.cross(along));
        if turn == 0.0 {
            return Err(EdgeImage::NoPcurve);
        }
        let foot = o + z * (source.point(from) - o).dot(z);
        let tip = moved
            .normal(at, [Approach::Above; 2])
            .filter(|&n| (foot + Vec3::from(n) * made.along.mm() - start).length() <= zone)
            .map(|_| foot);
        Ok(Some(Self {
            centre,
            axis: z * turn.signum(),
            radius,
            start,
            end: moved.point(to),
            tip,
        }))
    }

    /// The rim's curve and range: the whole circle where `closed`, else from its start to its
    /// end.
    pub(super) fn shape(&self, closed: bool) -> Option<EdgeShape> {
        let out = self.start - self.centre;
        let frame = Frame::new(self.centre, self.axis, out)?;
        let circle = Circle::new(frame, Length::from_mm(self.radius), Sense::Forward).ok()?;
        let turn = if closed {
            core::f64::consts::TAU
        } else {
            let to = self.end - self.centre;
            let a = atan2(self.axis.dot(out.cross(to)), out.dot(to));
            if a > 0.0 {
                a
            } else {
                a + core::f64::consts::TAU
            }
        };
        Some(EdgeShape::Curve {
            curve: Curve::Circle(circle),
            interval: Extent1d::new(0.0, turn)?,
        })
    }

    /// The rim's start and end.
    pub(super) const fn ends(&self) -> [Point3; 2] {
        [self.start, self.end]
    }
}

/// One edge on a rim, as the moved face uses it.
#[derive(Debug, Clone, Copy)]
pub(super) struct RimEdge {
    pub(super) rim: Rim,
    /// The source's collapsed edge.
    pub(super) source: EdgeId,
    /// The edge on the circle, and the face's sense along it.
    pub(super) edge: EdgeId,
    pub(super) sense: Sense,
    /// The edge's own start and end.
    pub(super) ends: [VertexId; 2],
}

impl RimEdge {
    /// Where the face's loop comes onto the edge and where it leaves it.
    const fn walked(&self) -> [VertexId; 2] {
        let [a, b] = self.ends;
        match self.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        }
    }
}

/// The runs of `arcs`, a face's rims in loop order, that come back to the vertex they start at, each
/// in the order the face walks it. A pole's collapsed edge may be stored as several, so its whole
/// circle is as many edges, end to end; what comes to an end is the open rim of a part turn.
pub(super) fn closed_runs(mut arcs: Vec<RimEdge>) -> Vec<Vec<RimEdge>> {
    let mut closed = Vec::new();
    while !arcs.is_empty() {
        let first = arcs.remove(0);
        let [from, mut at] = first.walked();
        let mut run = vec![first];
        while at != from {
            let Some(next) = arcs.iter().position(|a| a.walked()[0] == at) else {
                break;
            };
            let arc = arcs.remove(next);
            [_, at] = arc.walked();
            run.push(arc);
        }
        if at == from {
            closed.push(run);
        }
    }
    closed
}

/// The surface's tip, the one point a ball closing the whole `run` is about.
///
/// # Errors
///
/// The source's edge that is not at it, to `zone`, and [`EdgeImage::OffTip`].
pub(super) fn tip(
    first: &RimEdge,
    run: &[RimEdge],
    zone: f64,
) -> Result<Point3, (EdgeId, EdgeImage)> {
    let of = |a: &RimEdge| a.rim.tip.ok_or((a.source, EdgeImage::OffTip));
    let tip = of(first)?;
    for arc in run {
        if (of(arc)? - tip).length() > zone {
            return Err((arc.source, EdgeImage::OffTip));
        }
    }
    Ok(tip)
}

/// The ball's face closing `run`, a whole rim the moved face walks in this order: about the
/// surface's tip `old` ([`tip`]), its natural normal the moved face's along the rim, with a seam to
/// its pole from the vertex the run starts at.
///
/// # Errors
///
/// [`OffsetSheetsError::Pcurves`] where the rim stands off the ball, and the draft's own
/// faults.
pub(super) fn cap(
    run: &[RimEdge],
    draft: &mut Draft,
    old: Point3,
    made: &FaceOffset,
    shell: ShellId,
    doc: Document,
) -> Result<FaceId, OffsetSheetsError> {
    let first = run.first().ok_or_else(absent)?;
    let (rim, sense, [vertex, _]) = (first.rim, first.sense, first.walked());
    let start = match sense {
        Sense::Forward => rim.start,
        Sense::Reversed => rim.end,
    };
    // The moved face's natural normal at the rim is the way it moved, the face lies to the
    // left of its loop about it, and the ball runs on from the rim the other way.
    let along = made.along.mm();
    let x = start - old;
    let walk = rim.axis.cross(start - rim.centre) * sense.sign();
    let into = x.cross(walk) * along.signum();
    let up = rim.axis * -into.dot(rim.axis).signum();
    let radius = Length::from_mm(along.abs());
    let ball = Frame::new(old, up, x).ok_or_else(absent)?;
    let faces_out = if along > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let ball = Surface::Sphere(Sphere::new(ball, radius, faces_out).map_err(|_| absent())?);
    let side = x.cross(up);
    let seam = Frame::new(old, side, x).ok_or_else(absent)?;
    let seam = Circle::new(seam, radius, Sense::Forward).map_err(|_| absent())?;
    let quarter = Extent1d::new(0.0, atan2(side.length(), x.dot(up))).ok_or_else(absent)?;
    let pole = draft.add_vertex(VertexRecord::new(old + up * along.abs()))?;
    let seam = draft.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: Curve::Circle(seam),
            interval: quarter,
        },
        [vertex, pole],
    ))?;
    let tip = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole, pole]))?;
    let mut around: Vec<_> = (run.iter().rev())
        .map(|a| (a.edge, a.sense.reversed()))
        .collect();
    around.extend([
        (seam, Sense::Forward),
        (tip, Sense::Forward),
        (seam, Sense::Reversed),
    ]);
    let records =
        draft
            .exact_loops(&ball, &[around], &doc)
            .map_err(|cause| OffsetSheetsError::Pcurves {
                face: made.face,
                cause,
            })?;
    Ok(draft.add_face(FaceRecord::new(ball, [shell, shell], records))?)
}
