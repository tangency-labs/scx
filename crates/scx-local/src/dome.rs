// Written for solidcorex. Apache-2.0.
//! A dome on a planar face of a body (the pin's #19532, research 78 LO9): the face raised along
//! its outward normal into a cap of height `h` whose outline is the face's own edges.
//!
//! The cap is exact and rational, one face per smooth run of the outline, each on the full box
//! of its own surface. With `C` the face's centroid, `n` its outward unit normal, `B(t)` the
//! outline (the face's edges chained end to end) and a meridian of three weighted points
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
//! cap).
//!
//! The star proof ([`star`]) is the pin's: the outline must be star-shaped about `C`, decided
//! by the sign of `((B - C) x B') . n` along every edge, in closed form per Bezier span. Its
//! subdivision limit is fixed ([`MAX_SUBDIVISIONS`]); a span still undecided is
//! [`DomeUnsupported::Unproven`], not "not star-shaped" as the pin said. The volume of a dome is
//! `(2/3) A h` for any star-shaped outline.
//!
//! The result is one new body made in one [`Draft`] of the input: the face goes, the cap's
//! faces take the outline's edges and vertices (no stitch). A circle's or ellipse's edge, whose
//! parameter is an angle, takes its exact rational form so that the cap's pcurve on it is a
//! line, and the face beside it is given its pcurve again on that form; every other edge
//! keeps its curve. The new edges are the cap's meridians (one per corner of the outline, or
//! one seam), and the new vertex the apex.

use core::fmt;

mod cap;
mod outline;
mod spline;
mod star;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, LineageError};
use scx_num::units::Length;
use scx_nurbs::NurbsError;
use scx_nurbs_surface::NurbsSurfaceError;

pub use star::MAX_SUBDIVISIONS;

use crate::error::{LocalDefect, LocalError};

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
    /// Into the body: not built yet, [`DomeUnsupported::Inward`].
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
}

/// What a dome does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DomeUnsupported {
    /// A dome cut into the body.
    Inward,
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
/// meridian.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`](crate::LocalRefusal::NoFace) for a face the body does not
/// hold, and [`LocalRefusal::Dome`](crate::LocalRefusal::Dome) for a face or height the
/// dome cannot take (see [`DomeRefusal`]);
/// [`LocalCause::Dome`](crate::LocalCause::Dome) for an inward dome, an edge with no exact
/// form, or a star proof that ran out of subdivisions ([`DomeUnsupported::Unproven`]);
/// a [`LocalDefect`] when a stage's own postcondition failed;
/// [`LocalError::Stopped`] when the stop flag was set.
pub fn dome(
    body: &Brep,
    face: FaceId,
    height: Length,
    shape: DomeShape,
    cx: &mut Cx<'_>,
) -> Result<Done<Domed>, LocalError> {
    let profile = match shape {
        DomeShape::Outward(p) => p,
        DomeShape::Inward(_) => return Err(DomeUnsupported::Inward.into()),
    };
    let h = height.mm();
    if !h.is_finite() {
        return Err(DomeRefusal::NonFiniteHeight.into());
    }
    if h <= 0.0 {
        return Err(DomeRefusal::NonPositiveHeight.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let outline = outline::read(body, face)?;
    let mut steps = 0_u64;
    prove_star(&outline, &mut steps)?;
    let meridian = cap::meridian(profile, &outline, h)?;
    let mut draft = body.edit();
    let built = cap::build(&mut draft, face, &outline, &meridian, h, *cx.doc)?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause))?;
    let work = steps + built.control_points as u64;
    Ok(Done::new(made, changes, Report::empty(work)))
}

/// Proves the outline star-shaped about its centroid, or says why not.
fn prove_star(outline: &outline::Outline, steps: &mut u64) -> Result<(), LocalError> {
    let mut all: Option<star::Verdict> = None;
    let mut unproven: Option<EdgeId> = None;
    for piece in &outline.pieces {
        let spans = scx_nurbs::bezier::bezier_spans(&piece.run)
            .ok_or(DomeUnsupported::EdgeCurve { edge: piece.edge })?;
        let v = star::verdict(&spans, outline.centre, outline.normal, steps);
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

impl scx_brep::Located for DomeUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::EdgeCurve { edge } | Self::Unproven { edge, .. } | Self::WeightRange { edge } => {
                edge.loci()
            }
            Self::Inward => Vec::new(),
        }
    }
}
