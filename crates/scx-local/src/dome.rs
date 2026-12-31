// Written for solidcorex. Apache-2.0.
//! A dome on a planar face of a body (the pin's #19532, research 78 LO9): the face raised along
//! its outward normal into a cap of height `h` whose outline is the face's own edges, or sunk
//! into the body as a hollow of that depth.
//!
//! The cap is exact and rational, one face per smooth run of the outline, each on the full box
//! of its own surface. With `C` the face's centroid, `n` its outward unit normal, `B(t)` the
//! outline (the face's edges chained end to end) and a quadratic meridian of weighted points
//! `(x_j, y_j, w_j)`, the cap is
//!
//! ```text
//! S(t, s) = C + x(s) (B(t) - C) + y(s) n
//! ```
//!
//! so at `s = 0` it is the outline itself and at `s = 1` every row meets the apex `C + h n`,
//! the degenerate pole the sphere convention drops: the top side of each cap face is one
//! collapsed edge at the apex. The meridian is the quarter ellipse `(1, 0) (1, h) (0, h)`
//! for [`Profile::Elliptical`] (on a circle, the half ellipsoid), and the arc from the rim
//! to the apex of the sphere through them for [`Profile::Spherical`] (on a circle, a spherical
//! cap, in two spans when taller than a hemisphere).
//!
//! The star proof ([`star`]) is the pin's: the outline must be star-shaped about `C`, decided
//! by the sign of `((B - C) x B') . n` along every edge, in closed form per Bezier span. Its
//! subdivision limit is fixed ([`MAX_SUBDIVISIONS`]); a span still undecided is
//! [`DomeUnsupported::Unproven`], not "not star-shaped" as the pin said. The elliptical dome's
//! volume is `(2/3) A h` for any star-shaped outline. The spherical cap on a circle of radius
//! `r` has volume `π h (3 r² + h²) / 6`.
//!
//! The result is one new body made in one [`Draft`] of the input: the face goes, the cap's
//! faces take the outline's edges and vertices (no stitch). A circle's or ellipse's edge, whose
//! parameter is an angle, takes its exact rational form so that the cap's pcurve on it is a
//! line, and the face beside it is given its pcurve again on that form; every other edge
//! keeps its curve. The new edges are the cap's meridians (one per corner of the outline, or
//! one seam), and the new vertex the apex.
//!
//! **Inward** (scx issue 3411). The hollow is the same cap mirrored in the face, `y(s)` for
//! `-y(s)`: its volume is the outward one's, taken off. Its cap has a face per edge of the outline,
//! also where the outline is smooth; the outward dome's has one per smooth run of it. Inward the
//! cap leaves the face square to it, so along an upright wall the two are tangent, and a cap face
//! that runs on past a wall's end was left undecided against that wall by the full check. The
//! hollow must stay in the material: a face of the body in it, crossing it or nearer to it than
//! the resolution refuses by name ([`DomeRefusal::HollowReaches`]; the proof is [`clear`]'s). Under
//! a wall that leans in below the face an elliptical hollow, square to the face at its rim, is
//! outside the material from the start, so it is refused at every depth.

use core::fmt;

mod cap;
mod clear;
mod outline;
mod spline;
mod star;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, FinishCause, LineageError, OrientationCause, VertexId};
use scx_num::units::Length;
use scx_nurbs::NurbsError;
use scx_nurbs_surface::NurbsSurfaceError;

pub use star::MAX_SUBDIVISIONS;

use crate::error::{LocalDefect, LocalError};
use crate::runs_on::Meter;
use crate::touch_edges::whole;

/// The meridian of the cap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    /// The quarter-ellipse meridian: on a circle, the half ellipsoid of revolution.
    Elliptical,
    /// The sphere through the rim and the apex, on a circle: a spherical cap.
    Spherical,
}

/// A dome's shape: the way it goes from the face and its meridian. This takes the place of
/// the pin's `reverse` flag.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DomeShape {
    /// Out of the body, along the face's outward normal.
    Outward(Profile),
    /// Into the body, against the face's outward normal: a hollow.
    Inward(Profile),
}

/// Nothing is skipped by a dome: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Domed {}

/// Why a dome is refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DomeRefusal {
    /// The face is not planar.
    NotPlanar,
    /// The face has holes; a dome takes one outline.
    Holes,
    /// The face does not separate a solid from a void.
    NotOnSolid,
    /// The outline does not close, or an edge has no curve.
    OpenOutline,
    /// The outline is not star-shaped about its centroid, proved: the cap would fold.
    NotStar,
    /// The height is zero or negative.
    NonPositiveHeight,
    /// The height is not a finite number.
    NonFiniteHeight,
    /// A spherical dome needs a circular face.
    SphericalNeedsCircle,
    /// An inward dome's hollow holds another face of the body, crosses it or comes nearer to it
    /// than the resolution. A face at the outline starts at the cap: it is asked how near it comes
    /// below a thin strip along the outline ([`clear`]'s notes), and in the strip only whether the
    /// two cross.
    HollowReaches {
        /// The face.
        face: FaceId,
    },
    /// An inward dome's hollow holds a loose edge in the material, one no face uses, or comes nearer
    /// to it than the resolution.
    HollowReachesEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// As [`DomeRefusal::HollowReachesEdge`], for a loose vertex.
    HollowReachesVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// An elliptical inward dome so shallow, or so deep and narrow, that its cap bends tighter than
    /// the resolution: `h^2 / a` at the outline or `a^2 / h` at the apex, `a` the outline's distance
    /// from its centroid. A screen, not a proof that every other cap bends less: `a` is read at each
    /// corner and at the middle of each edge's parameter, and a spline edge may come nearer to the
    /// centroid, or go further from it, in between. An outward dome is not asked (scx issue 3835).
    HollowTooTight,
    /// An inward dome's hollow is larger than the material it would be cut from, so it leaves it.
    HollowLeaves,
}

/// What a dome does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DomeUnsupported {
    /// An edge whose curve has no exact NURBS form here (a parabola, a hyperbola, an
    /// unclamped B-spline).
    EdgeCurve {
        /// The edge.
        edge: EdgeId,
    },
    /// The star proof ran out of subdivisions on `edge` before it decided the sign.
    Unproven {
        /// The first edge, in the cap's order, with a span still undecided.
        edge: EdgeId,
        /// The subdivisions each span was allowed ([`MAX_SUBDIVISIONS`]).
        limit: usize,
    },
    /// The outline's pieces need weights in one curve further apart than doubles hold: scaled
    /// to agree with the piece before, a weight or a weighted coordinate of `edge` is out of
    /// the normal range.
    WeightRange {
        /// The edge.
        edge: EdgeId,
    },
}

/// A stage's own exact postcondition failing, or a part refusing what the dome gave it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DomeDefect {
    /// An entity the dome just read or made is not in the draft.
    Absent,
    /// A NURBS curve was refused.
    Nurbs(NurbsError),
    /// A NURBS surface was refused.
    Surface(NurbsSurfaceError),
    /// The lineage was refused.
    Lineage(LineageError),
    /// The star proof found the outline clockwise about the outward normal.
    Orientation,
}

impl fmt::Display for DomeRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::HollowReaches { face } => {
                return write!(f, "the hollow would reach face {face} of the body");
            }
            Self::HollowReachesEdge { edge } => {
                return write!(f, "the hollow would reach the loose edge {edge} of the body");
            }
            Self::HollowReachesVertex { vertex } => {
                return write!(f, "the hollow would reach the loose vertex {vertex} of the body");
            }
            Self::HollowTooTight => "the hollow would bend tighter than the resolution",
            Self::HollowLeaves => "the hollow would leave the body",
            Self::NotPlanar => "the face is not planar",
            Self::Holes => "the face has holes, and a dome takes one outline",
            Self::NotOnSolid => "the face does not separate a solid from a void",
            Self::OpenOutline => "the face's outline does not close, or an edge has no curve",
            Self::NotStar => {
                "the face's outline is not star-shaped about its centre, so the dome would fold over"
            }
            Self::NonPositiveHeight => "the height must be positive",
            Self::NonFiniteHeight => "the height is not a finite number",
            Self::SphericalNeedsCircle => "a spherical dome needs a circular face",
        })
    }
}

impl std::error::Error for DomeRefusal {}

/// The dome of height `height` on `face` of `body`: `shape` is the cap's direction and
/// meridian. An inward dome whose clearance from another face is not decided is made and owes
/// [`Owed::EditPairs`](scx_num::cert::Owed), on the body and in the report.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`](crate::LocalRefusal::NoFace) for a face the body does not
/// hold, and [`LocalRefusal::Dome`](crate::LocalRefusal::Dome) for a face or height the
/// dome cannot take, or a hollow that reaches another face (see [`DomeRefusal`]);
/// [`LocalCause::Dome`](crate::LocalCause::Dome) for an edge with no exact form or a star proof
/// that ran out of subdivisions ([`DomeUnsupported::Unproven`]);
/// a [`LocalDefect`] when a stage's own postcondition failed;
/// [`LocalError::Stopped`] when the stop flag was set, and the exhaustion of the settings' budget.
/// All the work is on that one budget, each step paid for before it is made, and the report's work
/// is the least budget the same dome is made on.
pub fn dome(
    body: &Brep,
    face: FaceId,
    height: Length,
    shape: DomeShape,
    cx: &mut Cx<'_>,
) -> Result<Done<Domed>, LocalError> {
    let stop = cx.stop;
    cx.own_budget(|budget, cx| made(body, face, height, shape, &mut Meter::new(budget, stop), cx))
}

/// [`dome`] on `meter`.
fn made(
    body: &Brep,
    face: FaceId,
    height: Length,
    shape: DomeShape,
    meter: &mut Meter<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<Domed>, LocalError> {
    let (profile, inward) = match shape {
        DomeShape::Outward(p) => (p, false),
        DomeShape::Inward(p) => (p, true),
    };
    let h = height.mm();
    if !h.is_finite() {
        return Err(DomeRefusal::NonFiniteHeight.into());
    }
    if h <= 0.0 {
        return Err(DomeRefusal::NonPositiveHeight.into());
    }
    meter.spend(1)?;
    let outline = outline::read(body, face, meter)?;
    prove_star(&outline, meter)?;
    let meridian = cap::meridian(profile, &outline, h)?;
    let hollow = clear::Hollow {
        face,
        outline: &outline,
        profile,
        depth: h,
    };
    let (meridian, h, runs) = if inward {
        (meridian.mirrored(), -h, cap::Runs::PerEdge)
    } else {
        (meridian, h, cap::Runs::Smooth)
    };
    let rim = if inward {
        if hollow.is_too_tight(body.resolution().zone().mm(), meter)? {
            return Err(DomeRefusal::HollowTooTight.into());
        }
        hollow.read_face(body, meter)?;
        Some(clear::Rim::of(&hollow, meter)?)
    } else {
        None
    };
    let told = match &rim {
        Some(rim) => clear::swallowed(body, rim, meter)?,
        None => true,
    };
    // what the edit and its finish read
    let size = whole(body, &mut |n| meter.spend(n))?;
    meter.spend(size)?;
    let mut draft = body.edit();
    let caps = cap::build(
        &mut draft,
        face,
        &outline,
        &meridian,
        (h, runs),
        *cx.doc,
        meter,
    )?;
    let (made, changes) = draft.finish(cx.doc).map_err(|un| match un.cause {
        // more is taken away than was there
        FinishCause::Orientation(OrientationCause::Inward { .. }) if inward => {
            LocalError::from(DomeRefusal::HollowLeaves)
        }
        cause => LocalDefect::Finish(cause).into(),
    })?;
    let clear = match &rim {
        Some(rim) => clear::reached([body, &made], &caps, rim, meter, cx)?,
        None => true,
    };
    // what a search or a check spent past the limit is asked here at the latest
    meter.spend(0)?;
    let done = Done::new(made, changes, Report::empty(meter.used()));
    Ok(if told && clear {
        done
    } else {
        crate::engulfed::owed(done, cx)
    })
}

/// Proves the outline star-shaped about its centroid, or says why not.
fn prove_star(outline: &outline::Outline, meter: &mut Meter<'_>) -> Result<(), LocalError> {
    let mut all: Option<star::Verdict> = None;
    let mut unproven: Option<EdgeId> = None;
    for piece in &outline.pieces {
        meter.spend(piece.run.points().len())?;
        let spans = scx_nurbs::bezier::bezier_spans(&piece.run)
            .ok_or(DomeUnsupported::EdgeCurve { edge: piece.edge })?;
        let v = star::verdict(&spans, outline.centre, outline.normal, &mut |n| {
            meter.pay(n)
        })?;
        if v == star::Verdict::Unproven && unproven.is_none() {
            unproven = Some(piece.edge);
        }
        all = Some(all.map_or(v, |a| a.and(v)));
    }
    match all {
        Some(star::Verdict::Sign(star::Turn::Positive)) => Ok(()),
        Some(star::Verdict::Sign(star::Turn::Negative)) => Err(DomeDefect::Orientation.into()),
        Some(star::Verdict::Mixed) => Err(DomeRefusal::NotStar.into()),
        Some(star::Verdict::Unproven) | None => match unproven {
            Some(edge) => Err(DomeUnsupported::Unproven {
                edge,
                limit: MAX_SUBDIVISIONS,
            }
            .into()),
            None => Err(DomeRefusal::OpenOutline.into()),
        },
    }
}

impl scx_brep::Located for DomeDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Lineage(c0) => c0.loci(),
            Self::Absent | Self::Nurbs(..) | Self::Surface(..) | Self::Orientation => Vec::new(),
        }
    }
}

impl scx_brep::Located for DomeRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::HollowReaches { face } => face.loci(),
            Self::HollowReachesEdge { edge } => edge.loci(),
            Self::HollowReachesVertex { vertex } => vertex.loci(),
            Self::NotPlanar
            | Self::Holes
            | Self::NotOnSolid
            | Self::OpenOutline
            | Self::NotStar
            | Self::NonPositiveHeight
            | Self::NonFiniteHeight
            | Self::SphericalNeedsCircle
            | Self::HollowTooTight
            | Self::HollowLeaves => Vec::new(),
        }
    }
}

impl scx_brep::Located for DomeUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::EdgeCurve { edge } | Self::Unproven { edge, .. } | Self::WeightRange { edge } => {
                edge.loci()
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeGeom, EdgeShape, EntityKind, ShellRecord, VertexRecord};
    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    /// What a dome on `grant` paid, and its answer; the stop is set after the work `stop_after`.
    fn on(
        (body, face): (&Brep, FaceId),
        height: f64,
        shape: DomeShape,
        grant: u64,
        stop_after: Option<u64>,
    ) -> (u64, Result<Done<Domed>, LocalError>) {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut budget = Budget::new(grant);
        let mut meter = Meter::new(&mut budget, &stop);
        meter.stop_after = stop_after;
        let got = made(
            body,
            face,
            Length::from_mm(height),
            shape,
            &mut meter,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        );
        (budget.used(), got)
    }

    /// A cylinder of radius 10 and height 20 with a loose edge and a loose vertex under the hollow,
    /// and `holes` empty slots of each kind.
    fn body(holes: u32) -> (Brep, FaceId) {
        let doc = Document::default();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let mut own = scx_brep::op::PlainCx::new();
        let [r, h] = [10.0, 20.0].map(Length::from_mm);
        let c = scx_make::cylinder(&frame, r, h, &mut own.cx(&doc)).unwrap();
        let mut d = c.body.edit();
        let region = c.body.regions().find(|r| r.is_solid()).unwrap().id();
        let mut shell = ShellRecord::new(region);
        let ends = [1.0, 2.0].map(|z| Point3::new(0.0, 0.0, z));
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::through(ends[0], ends[1]).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let ends = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        (shell.wires).push(d.add_edge(EdgeGeom::new(shape, ends)).unwrap());
        d.add_shell(shell).unwrap();
        let mut shell = ShellRecord::new(region);
        let alone = VertexRecord::new(Point3::new(3.0, 0.0, 1.0));
        shell.lone_vertices.push(d.add_vertex(alone).unwrap());
        d.add_shell(shell).unwrap();
        for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
            d.skip(kind, holes).unwrap();
        }
        let body = d.finish(&doc).unwrap().0;
        (body, c.faces.top)
    }

    /// The work a dome reports is a budget it is made on, and one unit less is not. A stop at any point of it
    /// ends it as a stop, a shorter grant as an exhaustion, and neither gives a body that owes something.
    #[test]
    fn a_dome_is_made_on_the_work_it_reports_and_on_no_less() {
        for shape in [
            DomeShape::Inward(Profile::Elliptical),
            DomeShape::Inward(Profile::Spherical),
            DomeShape::Outward(Profile::Elliptical),
        ] {
            let (body, top) = body(0);
            let ask = |grant, stop_after| on((&body, top), 5.0, shape, grant, stop_after);
            let (all, made) = ask(u64::MAX, None);
            let made = made.unwrap();
            assert_eq!(made.report.work, all);
            assert!(made.report.warnings.is_empty());
            let exact = ask(all, None).1.unwrap();
            assert_eq!(exact.report, made.report);
            for k in (0..all).step_by((all / 300 + 1) as usize).chain([all - 1]) {
                let short = ask(k, None).1.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{k} of {all}");
            }
            for k in (0..=all).step_by((all / 300 + 1) as usize).chain([all]) {
                let got = ask(u64::MAX, Some(k)).1;
                assert!(matches!(got, Err(LocalError::Stopped)), "{k} of {all}");
            }
        }
    }

    /// The slots left empty are read as any other, so they are paid for, and a stop among them ends the dome.
    #[test]
    fn a_dome_pays_for_the_empty_slots_it_reads() {
        let shape = DomeShape::Inward(Profile::Elliptical);
        let work = [0, 5_000, 20_000].map(|holes| {
            let (body, top) = body(holes);
            let (all, made) = on((&body, top), 5.0, shape, u64::MAX, None);
            assert!(made.unwrap().report.warnings.is_empty());
            for k in [all / 4, all / 2, all - 1] {
                let short = on((&body, top), 5.0, shape, k, None).1.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{k} of {all}");
                let got = on((&body, top), 5.0, shape, u64::MAX, Some(k)).1;
                assert!(matches!(got, Err(LocalError::Stopped)), "{k} of {all}");
            }
            all
        });
        // the faces of the body as it was, for its size and for the hollow, and of the one made
        assert_eq!(work[1] - work[0], 3 * 5_000);
        assert_eq!(work[2] - work[0], 3 * 20_000);
    }
}
