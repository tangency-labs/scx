// Written for solidcorex. Apache-2.0.
//! The cap: its meridian, its rational surface per smooth run of the outline, and its faces
//! written into the body's own Draft, on the body's own edges.

use std::sync::Arc;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin, UseGeom,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::outline::{Outline, Piece};
use super::spline::{self, JoinFault};
use super::star::dot;
use super::{DomeDefect, DomeRefusal, DomeUnsupported, Profile};
use crate::error::{LocalDefect, LocalError};
use crate::runs_on::Meter;

/// One or two quadratic spans. Each point holds the outline's scale about the centre,
/// the height along the normal and the weight.
pub(super) enum Meridian {
    One([[f64; 3]; 3]),
    Two([[f64; 3]; 4]),
}

impl Meridian {
    /// The meridian mirrored in the face: the hollow's, whose heights go the other way.
    pub(super) fn mirrored(mut self) -> Self {
        let points: &mut [[f64; 3]] = match &mut self {
            Self::One(p) => p,
            Self::Two(p) => p,
        };
        for [_, height, _] in points {
            *height = -*height;
        }
        self
    }

    /// The seam and the surface use the same points and knots on [0, 1].
    fn parts(&self) -> (&[[f64; 3]], &'static [f64]) {
        match self {
            Self::One(p) => (p, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            Self::Two(p) => (p, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
        }
    }
}

/// The meridian of the elliptical dome: the quarter ellipse from the rim to the apex.
pub(super) fn elliptical_meridian(height: f64) -> Meridian {
    Meridian::One([
        [1.0, 0.0, 1.0],
        [1.0, height, core::f64::consts::FRAC_1_SQRT_2],
        [0.0, height, 1.0],
    ])
}

/// The meridian of the spherical dome on a circle of radius `radius`: the arc of the sphere
/// through the rim and the apex, as a rational quadratic whose middle weight is `cos(alpha/2)`
/// for the arc's span `alpha`.
pub(super) fn spherical_meridian(radius: f64, height: f64) -> Meridian {
    let rim = [1.0, 0.0, 1.0];
    let apex = [0.0, height, 1.0];
    // tan(alpha/2) = height / radius. The end tangents meet at the apex height
    // and at radius (radius² + height²) / (2 radius), i.e. scale 1/(2 w²).
    let w = radius / fmath::hypot(radius, height);
    if height <= radius {
        return Meridian::One([rim, [0.5 / (w * w), height, w], apex]);
    }

    // Beyond a quarter turn that intersection can be far outside the ball and
    // make the net turn back (#744). Insert the single knot 1/2: average the
    // homogeneous middle point (1/(2 w), w h, w) with each end, then divide.
    // This halves the angle without changing the parameter or making a crease.
    let x = 0.5 / w;
    let sum = 1.0 + w;
    Meridian::Two([
        rim,
        [(1.0 + x) / sum, w * height / sum, 0.5 * sum],
        [x / sum, height, 0.5 * sum],
        apex,
    ])
}

/// The meridian for `profile`, or why the outline cannot take it.
pub(super) fn meridian(
    profile: Profile,
    outline: &Outline,
    height: f64,
) -> Result<Meridian, DomeRefusal> {
    match profile {
        Profile::Elliptical => Ok(elliptical_meridian(height)),
        Profile::Spherical => outline
            .circle_radius
            .map(|r| spherical_meridian(r, height))
            .ok_or(DomeRefusal::SphericalNeedsCircle),
    }
}

/// The cap's control point and weight on meridian point `[x, y, mw]` over the outline's
/// Cartesian control point `p` of weight `w`: `C + x (p - C) + y n`, weight `mw w`.
/// The point is not made by way of its weighted coordinates: divided again, those of the apex
/// differ in a last bit from row to row, and a side that is one point only to rounding is
/// refused by an offset (`ProceduralError::PoleUnstated`).
fn cap_point(
    p: [f64; 3],
    w: f64,
    centre: [f64; 3],
    normal: [f64; 3],
    [x, y, mw]: [f64; 3],
) -> ([f64; 3], f64) {
    let lane = |p: f64, c: f64, n: f64| c + x * (p - c) + y * n;
    let q = [
        lane(p[0], centre[0], normal[0]),
        lane(p[1], centre[1], normal[1]),
        lane(p[2], centre[2], normal[2]),
    ];
    (q, mw * w)
}

/// The pieces' runs: a run ends where the outline turns a corner, a joint whose tangents are
/// more than the parallel angle apart (or vanish, or oppose). An outline with corners starts
/// its first run just after the last; one without any is one run.
pub(super) fn smooth_runs(pieces: &[Piece]) -> Vec<Vec<usize>> {
    let n = pieces.len();
    let corner: Vec<bool> = (0..n)
        .map(|i| {
            let end = pieces
                .get(i)
                .and_then(|p| spline::end_tangent(&p.run, true));
            let start = pieces
                .get((i + 1) % n)
                .and_then(|p| spline::end_tangent(&p.run, false));
            match (end, start) {
                (Some(a), Some(b)) => fmath::acos(dot(a, b).clamp(-1.0, 1.0)) > PARALLEL_ANGLE_RAD,
                _ => true,
            }
        })
        .collect();
    let start = corner.iter().rposition(|&c| c).map_or(0, |i| (i + 1) % n);
    let mut runs = Vec::new();
    let mut run = Vec::new();
    for k in 0..n {
        let i = (start + k) % n;
        run.push(i);
        if corner.get(i).copied().unwrap_or(true) {
            runs.push(std::mem::take(&mut run));
        }
    }
    if !run.is_empty() {
        runs.push(run);
    }
    runs
}

/// What of the outline one face of the cap takes.
#[derive(Clone, Copy, Debug)]
pub(super) enum Runs {
    /// Each smooth run of edges.
    Smooth,
    /// Each edge.
    PerEdge,
}

/// Replaces `face` of `draft` by the cap, `height` along the outward normal (below zero for a
/// hollow) and with a face per run of `outline` as `runs` says, joined on the outline's own
/// edges and vertices. Answers the cap's faces. Each is paid for by its control points before it
/// is made, and each face beside them by its uses before its pcurves are written again.
pub(super) fn build(
    draft: &mut Draft,
    face: FaceId,
    outline: &Outline,
    meridian: &Meridian,
    (height, runs): (f64, Runs),
    doc: scx_brep::Document,
    meter: &mut Meter<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let (centre, normal) = (outline.centre, outline.normal);
    meter.spend(outline.pieces.len())?;
    let runs = match runs {
        Runs::Smooth => smooth_runs(&outline.pieces),
        Runs::PerEdge => (0..outline.pieces.len()).map(|i| vec![i]).collect(),
    };
    let [cx, cy, cz] = centre;
    let apex_at = Point3::new(
        cx + height * normal[0],
        cy + height * normal[1],
        cz + height * normal[2],
    );
    draft.remove_face(face);
    // the circle and ellipse edges take the NURBS form the cap's rows are in, and the faces
    // beside them get their pcurves again on it
    let mut beside: Vec<FaceId> = Vec::new();
    for piece in outline.pieces.iter().filter(|p| p.replace) {
        let Some(edge) = draft.edge_mut(piece.edge) else {
            return Err(DomeDefect::Absent.into());
        };
        edge.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(piece.form.clone())),
            interval: piece.interval,
        };
        if let Some(e) = draft.edge(piece.edge) {
            beside.extend(e.fins().map(|f| f.face));
        }
    }
    beside.sort_unstable();
    beside.dedup();
    for f in beside {
        let uses = draft
            .face(f)
            .map_or(0, |f| f.loops().map(scx_brep::Loop::len).sum());
        meter.spend(1 + uses)?;
        draft.write_pcurves(f, &doc).map_err(LocalDefect::Pcurves)?;
    }
    let apex = draft.add_vertex(VertexRecord::new(apex_at))?;
    // one meridian per corner, shared by the run that ends there and the one that starts
    let mut meridians: Vec<EdgeId> = Vec::with_capacity(runs.len());
    for run in &runs {
        meter.spend(1)?;
        let first = run.first().and_then(|&i| outline.pieces.get(i));
        let (Some(first), Some(&start)) = (first, first.and_then(|p| p.run.points().first()))
        else {
            return Err(DomeDefect::Absent.into());
        };
        let curve = meridian_curve(start, centre, normal, meridian)?;
        let edge = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(curve)),
                interval: unit()?,
            },
            [first.from, apex],
        ))?;
        meridians.push(edge);
    }
    let across = meridian.parts().0.len();
    let mut faces = Vec::with_capacity(runs.len());
    for (r, run) in runs.iter().enumerate() {
        let pieces: Vec<&Piece> = run.iter().filter_map(|&i| outline.pieces.get(i)).collect();
        for piece in &pieces {
            meter.spend(piece.run.points().len() * across)?;
        }
        let (curve, uses) = run_curve_and_uses(&pieces)?;
        let top = curve.domain().max();
        let surface = cap_surface(&curve, centre, normal, meridian)?;
        let down = meridians.get(r).copied().ok_or(DomeDefect::Absent)?;
        let up = meridians
            .get((r + 1) % runs.len())
            .copied()
            .ok_or(DomeDefect::Absent)?;
        let pole = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [apex, apex]))?;
        let mut loop_uses = uses;
        loop_uses.push(EdgeUse::new(
            up,
            Sense::Forward,
            line(Point2::new(top, 0.0), Vec2::new(0.0, 1.0), unit()?)?,
        ));
        loop_uses.push(EdgeUse::new(
            pole,
            Sense::Forward,
            line(Point2::new(top, 1.0), Vec2::new(-top, 0.0), unit()?)?,
        ));
        loop_uses.push(EdgeUse::new(
            down,
            Sense::Reversed,
            line(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0), unit()?)?,
        ));
        let record = FaceRecord::new(
            Surface::Nurbs(Arc::new(surface).with_smooth_periods()),
            outline.sides,
            vec![LoopRecord::new(loop_uses)],
        );
        let id = draft.add_face(record)?;
        faces.push(id);
        draft
            .derive(id, Origin::Face(face))
            .map_err(DomeDefect::Lineage)?;
    }
    Ok(faces)
}

fn unit() -> Result<Extent1d, DomeDefect> {
    Extent1d::new(0.0, 1.0).ok_or(DomeDefect::Absent)
}

fn line(origin: Point2, velocity: Vec2, interval: Extent1d) -> Result<UseGeom, LocalError> {
    let line = Line2::new(origin, velocity)?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// A run's pieces joined into one curve over `[0, m]`, and the run's edge uses along `v = 0`.
/// Each piece is moved so that it starts where the one before ended, and the edge's own
/// parameter maps to the cap's `u` by a shift (and a sign, against the edge), which is what
/// makes the use's pcurve a line.
fn run_curve_and_uses(pieces: &[&Piece]) -> Result<(NurbsCurve<3>, Vec<EdgeUse>), LocalError> {
    let mut moved = Vec::with_capacity(pieces.len());
    let mut uses = Vec::with_capacity(pieces.len() + 3);
    let mut at = 0.0;
    for piece in pieces {
        // the cap's `u` runs at the outline's own speed: the edge's parameter, scaled
        let scale = piece.length / piece.interval.length();
        moved.push(spline::affine(&piece.run, scale, at).map_err(DomeDefect::Nurbs)?);
        let (t0, t1) = (piece.interval.min(), piece.interval.max());
        let (origin, velocity, sense) = if piece.forward {
            (
                Point2::new(at - scale * t0, 0.0),
                Vec2::new(scale, 0.0),
                Sense::Forward,
            )
        } else {
            (
                Point2::new(at + scale * t1, 0.0),
                Vec2::new(-scale, 0.0),
                Sense::Reversed,
            )
        };
        uses.push(EdgeUse::new(
            piece.edge,
            sense,
            line(origin, velocity, piece.interval)?,
        ));
        at += piece.length;
    }
    let curve = spline::join(&moved).map_err(|fault| match fault {
        JoinFault::Nurbs(e) => LocalError::from(DomeDefect::Nurbs(e)),
        JoinFault::Range { piece } => pieces.get(piece).map_or_else(
            || DomeDefect::Absent.into(),
            |p| DomeUnsupported::WeightRange { edge: p.edge }.into(),
        ),
    })?;
    Ok((curve, uses))
}

/// The cap surface: the rational tensor product of the run's outline with the meridian.
fn cap_surface(
    outline: &NurbsCurve<3>,
    centre: [f64; 3],
    normal: [f64; 3],
    meridian: &Meridian,
) -> Result<NurbsSurface<3>, DomeDefect> {
    let rows = outline.points().len();
    let (points, knots) = meridian.parts();
    let cols = points.len();
    let mut net = Vec::with_capacity(rows * cols);
    let mut weights = Vec::with_capacity(rows * cols);
    for (p, w) in spline::cartesian(outline) {
        for &m in points {
            let (point, weight) = cap_point(p, w, centre, normal, m);
            net.push(point);
            weights.push(weight);
        }
    }
    let u =
        KnotVector::new(outline.degree(), outline.knots().to_vec()).map_err(DomeDefect::Nurbs)?;
    let v = KnotVector::new(2, knots.to_vec()).map_err(DomeDefect::Nurbs)?;
    NurbsSurface::new(
        u,
        v,
        Net::new(rows, cols, net).map_err(DomeDefect::Surface)?,
        Some(Net::new(rows, cols, weights).map_err(DomeDefect::Surface)?),
    )
    .map_err(DomeDefect::Surface)
}

/// The cap's meridian through the Cartesian outline point `p`: an iso curve of the cap at a
/// run's end, the same for the run that ends there and the one that starts.
fn meridian_curve(
    p: [f64; 3],
    centre: [f64; 3],
    normal: [f64; 3],
    meridian: &Meridian,
) -> Result<NurbsCurve<3>, DomeDefect> {
    let (controls, knots) = meridian.parts();
    let (points, weights) = controls
        .iter()
        .map(|&m| cap_point(p, 1.0, centre, normal, m))
        .unzip();
    let knots = KnotVector::new(2, knots.to_vec()).map_err(DomeDefect::Nurbs)?;
    NurbsCurve::new(knots, points, Some(weights)).map_err(DomeDefect::Nurbs)
}
