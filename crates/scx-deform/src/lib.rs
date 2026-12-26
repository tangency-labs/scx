// Written for solidcorex. Apache-2.0.
//! Deformations of bodies by closed-form maps (research 75 §5.5, 77 §5.1-§5.2): [`deform`]
//! moves a whole body by a [`VolumeMap`] (a bend, twist, unbend or a chain of them) where
//! every face and edge has an exact image by rule, and refuses by name where one has not.
//!
//! The topology is unchanged: the same ids, loops, uses, senses and shells, and nothing is
//! stitched. Each record is mapped by its kind's rule:
//!
//! - **Faces.** The surface by [`VolumeMap::image`], `near` the middle of the first edge of
//!   the face's outer loop that has a curve (a point of the face, fixed by the face alone).
//!   A finished body has one on every face: `finish` refuses a face with no loop, and a
//!   loop of pole uses alone is open in uv.
//! - **Edges.** The curve by [`VolumeMap::image_curve`]: VM2's exact rule where one
//!   names the image, its interval by the image's [`CurveParam`](scx_surface::CurveParam);
//!   else VM2's certified fit (FT3) to the resolution's approximation, at the same
//!   parameter, whose bound is added to the edge's recorded accuracy (a helix from the twist
//!   of a seam, research 75 §13.76). A rule checks the edge against the map's domain (the
//!   bend's `u > 0`, `|v| <= pi d`; the unbend's axis and cut).
//! - **Vertices.** By [`VolumeMap::map`].
//! - **Pcurves.** Kept where the face's image keeps its uv ([`Uv::Same`]) and every edge of
//!   it keeps its parameter: then `S'(p(t)) = M(S(p(t))) = M(C(t)) = C'(t)`. Otherwise
//!   written again from the new edges by [`Draft::write_pcurves`](scx_brep::Draft), and on a
//!   face with a fitted edge by the fitted writer (`fitted_pcurves`): FT5's B-spline for each
//!   use of a fitted edge, within the edge's reach of the image surface, its certified gap
//!   recorded.
//! - **Sides and fins.** Kept: every map keeps orientation (the Jacobian's determinant is
//!   `u / d`, `d / r` or one, all positive on the domain), so each face's front and each
//!   edge's radial order stay.
//! - **Accuracy.** A recorded bound grows by at most [`VolumeMap::stretch`] over the
//!   entity's box, as [`Draft::transform`](scx_brep::Draft) scales it: a bound within the
//!   resolution is kept as `None` unless the map stretches, a certificate becomes
//!   `Unproven`.
//!
//! Where a face or an edge leaves the domain the map is one to one on, the result would
//! fold or tear: [`DeformRefusal`] names the face (and the edge) and the cause. Checking the
//! boundary is enough: each domain is convex in the coordinates its rules read (`u > 0`,
//! `|v| <= pi d` is a half slab), and a loop winding round the unbend's axis crosses its
//! cut. Where no rule names an exact image of a face, or an edge has neither a rule nor a
//! fit proved within the aim, [`DeformUnsupported`] names it: the in-volume procedural kind
//! (PK4) is its answer, not built here.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod morph;

pub use morph::{
    Carry, Faces, MorphDefect, MorphError, MorphRefusal, Projection, Reference, SurfaceMorph,
    UvMatch, morph,
};

use core::fmt;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FinishCause, Finished, Loop,
    PcurveWriteError, UseGeom,
};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::fit::FitError;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    ApproximateError, Bend, CurveImage, CurveNot, CurveParam, Image, NotExact, PcurveAim,
    ProceduralError, Surface, Uv, VolumeMap, spline_pcurve,
};

/// A deformation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// Why [`deform`] did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformError {
    /// The body leaves the domain the map is one to one on.
    Refused(DeformRefusal),
    /// The map is valid on the body and this method has no exact image for a part of it.
    Unsupported(DeformUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on a valid body: a bug.
    Defect(DeformDefect),
}

/// Where the body leaves the map's domain. `edge` is the edge that does, `None` when the
/// face's surface alone shows it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeformRefusal {
    /// The face reaches the bend's or the unbend's axis.
    MeetsAxis {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
    /// The face lies on or across the unbend's cut, where its image splits in two.
    OnCut {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
    /// The face reaches past the bend's angular range `|v| <= pi d`.
    OutsideDomain {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
}

/// What has no exact image here.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformUnsupported {
    /// No rule names the face's surface's image: the in-volume kind (PK4) or a fit (VM2).
    Surface {
        /// The face.
        face: FaceId,
    },
    /// No rule names the edge's curve's image (a line the twist takes to a helix, say).
    Curve {
        /// The face whose loop met the edge first.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// An edge on no face (a wire) whose curve has no exact image, or leaves the domain.
    Wire {
        /// The edge.
        edge: EdgeId,
    },
    /// A face whose image is the in-volume kind keeps its uv, so its pcurves carry over at
    /// their edges' new parameters; this use's pcurve is of a kind not carried to another
    /// parameter (only lines and B-splines are, and any kind at the same parameter).
    Carry {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// The moved face needs a pcurve the exact writer has no form for (a fitted one).
    Pcurve {
        /// The face.
        face: FaceId,
        /// The writer's cause, of kind `Unsupported`.
        cause: PcurveWriteError,
    },
}

/// The method's own failure on a valid body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformDefect {
    /// The exact pcurve writer refused a moved face whose edges are exact images.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// A face whose outer loop has no edge with a curve, which a finished body has not.
    NoPoint {
        /// The face.
        face: FaceId,
    },
    /// A point, interval or bound of the entity is not finite after the map.
    Overflow {
        /// The entity.
        entity: Entity,
    },
    /// The deformed draft did not finish.
    Finish(Box<FinishCause>),
}

impl DeformError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(DeformRefusal::MeetsAxis { .. }) => "meets_axis",
            Self::Refused(DeformRefusal::OnCut { .. }) => "on_cut",
            Self::Refused(DeformRefusal::OutsideDomain { .. }) => "outside_domain",
            Self::Unsupported(DeformUnsupported::Surface { .. }) => "surface_image_pending",
            Self::Unsupported(DeformUnsupported::Curve { .. }) => "curve_image_pending",
            Self::Unsupported(DeformUnsupported::Wire { .. }) => "wire_image_pending",
            Self::Unsupported(DeformUnsupported::Carry { .. }) => "carry_pending",
            Self::Unsupported(DeformUnsupported::Pcurve { .. }) => "pcurve_pending",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(DeformDefect::Pcurve { .. }) => "pcurve",
            Self::Defect(DeformDefect::NoPoint { .. }) => "no_point",
            Self::Defect(DeformDefect::Overflow { .. }) => "overflow",
            Self::Defect(DeformDefect::Finish(_)) => "finish",
        }
    }

    /// The face and edge a domain cause names, or the face alone.
    fn not_exact(why: Why, face: FaceId, edge: Option<EdgeId>) -> Self {
        match why {
            Why::MeetsAxis => Self::Refused(DeformRefusal::MeetsAxis { face, edge }),
            Why::OnCut => Self::Refused(DeformRefusal::OnCut { face, edge }),
            Why::OutsideDomain => Self::Refused(DeformRefusal::OutsideDomain { face, edge }),
            Why::NoRule => match edge {
                Some(edge) => Self::Unsupported(DeformUnsupported::Curve { face, edge }),
                None => Self::Unsupported(DeformUnsupported::Surface { face }),
            },
        }
    }
}

/// Why a face's or an edge's image is not taken: VM1's and VM2's causes, as [`deform`] reads
/// them.
#[derive(Clone, Copy, Debug)]
enum Why {
    MeetsAxis,
    OnCut,
    OutsideDomain,
    /// No rule names an exact image (or the span is not finite, which no finished edge has).
    NoRule,
}

impl From<NotExact> for Why {
    fn from(why: NotExact) -> Self {
        match why {
            NotExact::MeetsAxis => Self::MeetsAxis,
            NotExact::OnCut => Self::OnCut,
            NotExact::OutsideDomain => Self::OutsideDomain,
            // `NoRule`, and any cause VM1 adds later, is an image not built yet.
            _ => Self::NoRule,
        }
    }
}

impl From<CurveNot> for Why {
    fn from(why: CurveNot) -> Self {
        match why {
            CurveNot::MeetsAxis => Self::MeetsAxis,
            CurveNot::OnCut => Self::OnCut,
            CurveNot::OutsideDomain => Self::OutsideDomain,
            _ => Self::NoRule,
        }
    }
}

impl From<Exhausted> for DeformError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Stopped> for DeformError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for DeformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let at = |f: &mut fmt::Formatter<'_>, face: &FaceId, edge: &Option<EdgeId>| match edge {
            Some(e) => write!(f, "deform: {face}, {e}: "),
            None => write!(f, "deform: {face}: "),
        };
        match self {
            Self::Refused(DeformRefusal::MeetsAxis { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("reaches the map's axis")
            }
            Self::Refused(DeformRefusal::OnCut { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("lies on or across the unbend's cut")
            }
            Self::Refused(DeformRefusal::OutsideDomain { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("reaches past the bend's angular range")
            }
            Self::Unsupported(DeformUnsupported::Surface { face }) => {
                write!(f, "deform: {face}: no exact image of its surface")
            }
            Self::Unsupported(DeformUnsupported::Curve { face, edge }) => {
                write!(f, "deform: {face}, {edge}: no exact image of its curve")
            }
            Self::Unsupported(DeformUnsupported::Wire { edge }) => {
                write!(f, "deform: wire {edge}: no exact image in the map's domain")
            }
            Self::Unsupported(DeformUnsupported::Carry { face, edge }) => {
                write!(
                    f,
                    "deform: {face}, {edge}: its pcurve is not carried to the new parameter"
                )
            }
            Self::Unsupported(DeformUnsupported::Pcurve { face, cause }) => {
                write!(f, "deform: {face}: {cause}")
            }
            Self::Exhausted { limit } => write!(f, "deform: the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("deform: stopped"),
            Self::Defect(DeformDefect::Pcurve { face, cause }) => {
                write!(f, "deform: {face}: the pcurve writer refused it: {cause}")
            }
            Self::Defect(DeformDefect::NoPoint { face }) => {
                write!(f, "deform: {face}: no edge with a curve on its outer loop")
            }
            Self::Defect(DeformDefect::Overflow { entity }) => {
                write!(f, "deform: {entity} overflows")
            }
            Self::Defect(DeformDefect::Finish(cause)) => {
                write!(f, "deform: the body did not finish: {cause}")
            }
        }
    }
}

impl std::error::Error for DeformError {}

type Result<T> = core::result::Result<T, DeformError>;

/// A recorded bound after a map that stretches distances by at most `grow` (the rule of
/// `Draft::transform`): `None` (within the resolution `zone`) stays so unless the map
/// stretches; a bound scales, `None` again at or under the zone; a certificate read the old
/// geometry, so it is kept `Unproven`, scaled. `Err` where the scaled bound is not finite.
/// For an edge or a vertex: a use's bound is kept at any size ([`scaled_use`]).
fn scaled(
    rec: Option<&Arc<Recorded>>,
    grow: f64,
    zone: Length,
) -> core::result::Result<Option<Arc<Recorded>>, ()> {
    let changed = rec.is_some_and(|r| grow > 1.0 || matches!(r.basis, Basis::Certified(_)));
    // a Sampled or Deferred record stays at any size: dropping it would read as a bound
    Ok(scaled_use(rec, grow, zone)?
        .filter(|r| !changed || r.acc.length() > zone || r.basis.owes().is_some()))
}

/// [`scaled`] for a use's bound, kept inside the zone too: a use's `None` says its pcurve is
/// exact (01 §2.1).
fn scaled_use(
    rec: Option<&Arc<Recorded>>,
    grow: f64,
    zone: Length,
) -> core::result::Result<Option<Arc<Recorded>>, ()> {
    let Some(rec) = rec else {
        if grow <= 1.0 {
            return Ok(None);
        }
        let acc = Accuracy::new(zone * grow).ok_or(())?;
        return Ok(Some(Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })));
    };
    let certified = matches!(rec.basis, Basis::Certified(_));
    if grow <= 1.0 && !certified {
        return Ok(Some(Arc::clone(rec)));
    }
    let k = grow.max(1.0);
    let acc = rec.acc.length() * k;
    let up = |mut c: Cert| {
        c.bound = c.bound * k;
        c
    };
    let basis = match rec.basis {
        Basis::Certified(c) | Basis::Unproven(c) => Basis::Unproven(up(c)),
        b @ (Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_)) => b,
    };
    let acc = Accuracy::new(acc).ok_or(())?;
    Ok(Some(Arc::new(Recorded { acc, basis })))
}

/// A recorded bound widened by a fit's certified `bound` on top of the map's stretch: the
/// image curve stands within the scaled reach (the record's, or the zone's for `None`) of
/// the image faces, and the fit within `bound` of the image curve, so within their sum.
/// The sum is not one certificate: a certificate becomes `Unproven` with the sum, a
/// `Sampled` basis stays `Sampled` (04 §1, 12-01), any other basis `Measured`.
fn widened(
    rec: Option<&Arc<Recorded>>,
    grow: f64,
    zone: Length,
    bound: f64,
) -> core::result::Result<Option<Arc<Recorded>>, ()> {
    let scaled = scaled_use(rec, grow, zone)?;
    let base = scaled
        .as_ref()
        .map_or_else(|| zone * grow.max(1.0), |r| r.acc.length().max(zone));
    let total = base + Length::from_mm(bound);
    let acc = Accuracy::new(total).ok_or(())?;
    let basis = match scaled.map(|r| r.basis) {
        Some(Basis::Certified(c) | Basis::Unproven(c)) => {
            Basis::Unproven(Cert { bound: total, ..c })
        }
        Some(b) if b.owes().is_some() => b,
        _ => Basis::Measured,
    };
    Ok(Some(Arc::new(Recorded { acc, basis })))
}

/// An edge's new geometry.
struct EdgeImage {
    shape: EdgeShape,
    accuracy: Option<Arc<Recorded>>,
    /// Its parameter is kept and the curve is the exact image.
    same: bool,
    /// The fit's span count and certified bound, for an edge whose image is VM2's fit.
    fitted: Option<(usize, f64)>,
    /// The new parameter against the source's, `(k, c)` with `k > 0`: the image at
    /// `k t + c` is the map of the source at `t`, to the fit's bound where it is fitted.
    param: (f64, f64),
    /// The source of a bend's helix, whose fit runs at the helix's angle (task `FE5b`).
    helix: Option<Helix>,
}

/// A slanted line in a plane `u = u0` of a bend's frame, whose image is a helix
/// ([`Bend::helix_image`]): the edge is fitted at `tau = |k| s + sigma c`, the helix's angle
/// `t = k s + c` run the edge's way (`sigma` the sign of `k`), so the exact pcurve on the
/// cylinder is an [`AngleLine2`] at the edge's own parameter.
#[derive(Clone, Copy)]
struct Helix {
    /// The source line.
    line: Line,
    /// Its span, in its own parameter.
    over: Extent1d,
    /// The sign of the helix's angle against the edge's parameter.
    sigma: f64,
}

/// The positive-scale parameter relation of an exact image as [`forward`] writes it.
fn forward_param(param: CurveParam) -> (f64, f64) {
    match param {
        CurveParam::Affine { scale, shift } if scale < 0.0 => (-scale, -shift),
        CurveParam::Affine { scale, shift } => (scale, shift),
        CurveParam::Same => (1.0, 0.0),
    }
}

/// A face's new surface, and how its pcurves are made again.
struct FaceImage {
    id: FaceId,
    surface: Surface,
    rewrite: Rewrite,
}

/// How a face's pcurves are made again.
enum Rewrite {
    /// Not: the face keeps its uv and every edge keeps its parameter.
    Kept,
    /// By the exact writer.
    Exact,
    /// Carried over: the face's image is the in-volume kind in the source's uv, so each
    /// pcurve carries over at its edge's new parameter ([`carried`]).
    Carried,
    /// By the fitted writer, within the largest reach (mm) of the face's fitted edges.
    Fitted {
        /// The largest reach.
        within: f64,
        /// The fitted edges.
        edges: Vec<EdgeId>,
    },
}

/// The images of `body`'s edges, by slot, with each one's stretch bound.
struct Edges<'m> {
    map: &'m VolumeMap,
    zone: Length,
    /// The fit's aim, mm: the resolution's approximation tolerance.
    aim: f64,
    images: Vec<Option<EdgeImage>>,
    grows: Vec<f64>,
    /// The edges whose stretch bound fell back to their world box ([`Edges::image`]), each
    /// owing [`Owed::ScxRetry`].
    owed: Vec<(Owed, EdgeId)>,
}

impl Edges<'_> {
    /// Images `edge` if it is not yet; `refuse` names a cause. Gives whether the edge
    /// keeps its parameter and exact image, and its new reach (mm) when it is fitted.
    fn image(
        &mut self,
        edge: Edge<'_, Finished>,
        budget: &mut Budget,
        stop: &Stop,
        refuse: impl Fn(Why) -> DeformError,
    ) -> Result<(bool, Option<f64>)> {
        let id = edge.id();
        let at = id.index();
        if let Some(Some(done)) = self.images.get(at) {
            let reach = done.fitted.map(|_| self.reach(done));
            return Ok((done.same, reach));
        }
        budget.charge(1)?;
        let g = edge.geometry();
        let mut param = (1.0, 0.0);
        let mut helix = None;
        let (shape, same, fitted) = match &g.shape {
            EdgeShape::Curve { curve, interval } => {
                let at_angle = match self.helix(curve, *interval) {
                    Ok(h) => h,
                    Err(why) => return Err(refuse(why.into())),
                };
                let (source, over) = match &at_angle {
                    Some((h, line, over, p)) => {
                        helix = Some(*h);
                        param = *p;
                        (Curve::Line(*line), *over)
                    }
                    None => (curve.clone(), *interval),
                };
                match self.map.image_curve(&source, over, self.aim, budget, stop) {
                    Ok(CurveImage::Exact {
                        curve,
                        over,
                        param: p,
                    }) if helix.is_none() => {
                        param = forward_param(p);
                        let (shape, same) = forward(curve, over, p);
                        (shape, same, None)
                    }
                    // No rule: VM2's certified fit, on the source's span and parameter (a
                    // helix's: at its angle).
                    Ok(CurveImage::Fitted(fit)) => (
                        EdgeShape::Curve {
                            curve: fit.curve,
                            interval: fit.over,
                        },
                        false,
                        Some((fit.spans.len(), fit.bound)),
                    ),
                    // A kind of image VM2 adds later.
                    Ok(_) => return Err(refuse(Why::NoRule)),
                    Err(CurveNot::Fit(FitError::Exhausted(e))) => return Err(e.into()),
                    Err(CurveNot::Fit(FitError::Stopped(e))) => return Err(e.into()),
                    Err(why) => return Err(refuse(why.into())),
                }
            }
            EdgeShape::Collapsed => (EdgeShape::Collapsed, true, None),
        };
        // A box the unbend has no bound on reaches its axis.
        // The edge's own enclosure in the map's frame first, since a world box of a small
        // edge turned back into a skew frame can reach an axis the edge does not; the world
        // box is the fallback.
        let own = match &g.shape {
            EdgeShape::Curve { curve, interval } => {
                let pad = g.accuracy.as_ref().map_or(0.0, |r| r.acc.length().mm()) + self.zone.mm();
                self.map
                    .stretch_curve(curve, *interval, pad * (1.0 + 4.0 * f64::EPSILON))
            }
            EdgeShape::Collapsed => None,
        };
        let grow = if let Some(own) = own {
            own
        } else {
            let world = edge
                .bounding_box()
                .and_then(|b| self.map.stretch(&b))
                .ok_or_else(|| refuse(Why::MeetsAxis))?;
            // Owed::ScxRetry (PF1227, G10): scx's own fallback, which the pin does not have:
            // the curve's enclosure in the map's frame was refused, and the looser world box's
            // stretch bounds it instead. (A collapsed edge has no curve: its world box is its
            // route, chosen up front.)
            if matches!(g.shape, EdgeShape::Curve { .. }) {
                self.owed.push((Owed::ScxRetry, id));
            }
            world
        };
        let accuracy = match fitted {
            Some((_, bound)) => widened(g.accuracy.as_ref(), grow, self.zone, bound),
            None => scaled(g.accuracy.as_ref(), grow, self.zone),
        }
        .map_err(|()| overflow(id.into()))?;
        let image = EdgeImage {
            shape,
            accuracy,
            same,
            fitted,
            param,
            helix,
        };
        let reach = fitted.map(|_| self.reach(&image));
        let (Some(slot), Some(g)) = (self.images.get_mut(at), self.grows.get_mut(at)) else {
            return Err(overflow(id.into()));
        };
        *slot = Some(image);
        *g = grow;
        Ok((same, reach))
    }

    /// The helix a bend makes of `curve` over `over`, when it is a slanted line in a plane
    /// `u = u0` of the bend's frame: its [`Helix`], the line and span re-parametrised at the
    /// helix's angle run the edge's way, and that parameter against the source's. `None`
    /// for any other curve or map.
    #[allow(clippy::type_complexity)]
    fn helix(
        &self,
        curve: &Curve,
        over: Extent1d,
    ) -> core::result::Result<Option<(Helix, Line, Extent1d, (f64, f64))>, CurveNot> {
        let (VolumeMap::Bend(b), Curve::Line(line)) = (self.map, curve) else {
            return Ok(None);
        };
        let Some(h) = b.helix_image(line, over, Sense::Forward)? else {
            return Ok(None);
        };
        let CurveParam::Affine { scale, shift } = h.param else {
            return Ok(None);
        };
        // tau = |k| s + sigma c, so s = (tau - sigma c) / |k|.
        let (k, sigma) = (scale.abs(), scale.signum());
        let c = sigma * shift;
        let (o, d) = (line.origin(), line.direction());
        let Ok(at_angle) = Line::new(o - d * (c / k), d * (1.0 / k)) else {
            return Ok(None);
        };
        let Some(span) = Extent1d::spanning(k * over.min() + c, k * over.max() + c) else {
            return Err(CurveNot::BadSpan);
        };
        let h = Helix {
            line: *line,
            over,
            sigma,
        };
        Ok(Some((h, at_angle, span, (k, c))))
    }

    /// An image's reach, mm: its accuracy, at least the zone.
    fn reach(&self, image: &EdgeImage) -> f64 {
        let zone = self.zone.mm();
        image
            .accuracy
            .as_ref()
            .map_or(zone, |r| r.acc.length().mm().max(zone))
    }

    fn grow(&self, id: EdgeId) -> f64 {
        self.grows.get(id.index()).copied().unwrap_or(1.0)
    }
}

/// The edge's image running the edge's way: an image whose parameter runs against the
/// source's (`CurveParam::Affine` with a negative scale) is reversed, `C'(s) = C(-s)` over
/// the negated span, so the edge's vertices, senses and fins stay. The `bool` is whether
/// the parameter is the source's.
fn forward(curve: Curve, over: Extent1d, param: CurveParam) -> (EdgeShape, bool) {
    match param {
        CurveParam::Same => (
            EdgeShape::Curve {
                curve,
                interval: over,
            },
            true,
        ),
        CurveParam::Affine { scale, .. } if scale < 0.0 => (
            EdgeShape::Curve {
                curve: curve.reversed(),
                interval: over.negated(),
            },
            false,
        ),
        CurveParam::Affine { .. } => (
            EdgeShape::Curve {
                curve,
                interval: over,
            },
            false,
        ),
    }
}

/// The in-volume image of `face`'s surface (PK4, [`VolumeMap::image_over`]) over the face's
/// uv box, its net within `aim`: exact by definition in the source's uv, so the face's
/// pcurves carry over. A slanted wall of a wrapped prism is a helicoid, a wall of an arc a
/// free surface (research 86, task `FE5a`'s table).
fn in_volume(
    map: &VolumeMap,
    face: Face<'_, Finished>,
    near: scx_num::vector3d::Point3,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Surface> {
    let id = face.id();
    let unsupported = DeformError::Unsupported(DeformUnsupported::Surface { face: id });
    let Some(over) = face.uv_box() else {
        return Err(unsupported);
    };
    match map.image_over(face.surface(), near, over, aim, budget, stop) {
        Ok(Image::Exact { surface, .. }) => Ok(surface),
        Ok(Image::NotExact(why)) => Err(DeformError::not_exact(why.into(), id, None)),
        Err(ProceduralError::Fit(ApproximateError::Exhausted(e))) => Err(e.into()),
        Err(ProceduralError::Fit(ApproximateError::Stopped(e))) => Err(e.into()),
        Err(_) => Err(unsupported),
    }
}

/// `curve` over `over` carried to the parameter `tau = k t + c` (`k > 0`):
/// `p'(tau) = p((tau - c) / k)` over the image of `over`, exactly. Any kind at the same
/// parameter; a line or a B-spline at another (a line's origin and direction, a B-spline's
/// knots); `None` for another kind there.
fn carried(curve: &Curve2, over: Extent1d, k: f64, c: f64) -> Option<UseGeom> {
    let interval = Extent1d::spanning(k * over.min() + c, k * over.max() + c)?;
    let curve = if k == 1.0 && c == 0.0 {
        curve.clone()
    } else {
        match curve {
            Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                Curve2::Line(Line2::new(o - d * (c / k), d * (1.0 / k)).ok()?)
            }
            Curve2::Nurbs(n) => {
                let knots = n.knots().iter().map(|t| k * t + c).collect();
                let moved = KnotVector::new(n.degree(), knots)
                    .and_then(|kv| {
                        NurbsCurve::new(kv, n.points().to_vec(), n.weights().map(<[f64]>::to_vec))
                    })
                    .ok()?;
                Curve2::Nurbs(Arc::new(moved))
            }
            _ => return None,
        }
    };
    Some(UseGeom::Pcurve { curve, interval })
}

/// What the fitted writer reads of a bend's helices: the bend, and every edge's image.
struct Helices<'a> {
    bend: Option<&'a Bend>,
    edges: &'a [Option<EdgeImage>],
}

impl Helices<'_> {
    /// The exact pcurve of `edge`'s helix on `surface` at the edge's parameter, and the
    /// edge's fit bound: where `edge` is a bend's helix and `surface` is the cylinder the
    /// bend gives the helix's plane ([`Bend::helix_image`]'s, compared whole).
    fn pcurve(&self, edge: EdgeId, surface: &Surface) -> Option<(Curve2, Extent1d, f64)> {
        let (Some(bend), Surface::Cylinder(cyl)) = (self.bend, surface) else {
            return None;
        };
        let image = self.edges.get(edge.index())?.as_ref()?;
        let (h, (_, bound)) = (image.helix?, image.fitted?);
        let exact = bend.helix_image(&h.line, h.over, cyl.sense()).ok()??;
        // The face's cylinder is the image of its plane, the helix's of the line's: the
        // same frame and sense, the radii the same plane's u0 found from two origins. The
        // gap between the two radii is the whole gap of the pcurve, added to the bound.
        let (r0, r1) = (cyl.radius().mm(), exact.cylinder.radius().mm());
        let apart = (r1 - r0).abs();
        if exact.cylinder.frame() != cyl.frame() || apart > SAME_RADIUS * r0.max(1.0) {
            return None;
        }
        // The angle t = sigma tau: the same uv line, run at the edge's parameter.
        let (sense, sigma) = if h.sigma < 0.0 {
            (Sense::Reversed, -1.0)
        } else {
            (Sense::Forward, 1.0)
        };
        let uv = &exact.uv;
        let line = AngleLine2::new(
            Arcs::turn(2.0 * core::f64::consts::PI * r0),
            AngleAxis::U,
            uv.start(),
            sense,
            uv.other(),
            sigma * uv.rate(),
        )
        .ok()?;
        let (k, c) = image.param;
        let over = Extent1d::spanning(k * h.over.min() + c, k * h.over.max() + c)?;
        Some((Curve2::AngleLine(line), over, bound + apart))
    }
}

/// The relative gap below which a helix's cylinder and its face's are one radius (a few
/// roundings of the two origins' `u0`).
const SAME_RADIUS: f64 = 1e-12;

/// Writes every use of `face`, whose loops hold the edges `fitted` by VM2, each standing within
/// `within` mm of the face's image surface: the one place a fitted edge's pcurve is made.
///
/// [`Draft::write_pcurves_projecting`](scx_brep::Draft) writes each use first, as the pcurve
/// of its curve's closest point on the surface (exact where `pcurve_of` has a closed form,
/// else the chart lift [`Curve2::OnChart`]), places the loop (a seam's two uses a whole period
/// apart), and records the certified gap `|S(p(t)) - C(t)|`. Each chart lift of a fitted edge
/// is then replaced by FT5's B-spline ([`spline_pcurve`], [`fitted`]), moved by whole periods
/// onto the lift's place: a spline's control hull encloses it, where a lift's enclosure goes
/// through the 3-D fit's spans and is too wide for the face's region sign to decide. A use
/// FT5 does not fit within `within` keeps its lift. A bend's helix on the cylinder of its
/// plane takes its exact pcurve instead ([`Helices::pcurve`]), moved the same way, its gap
/// the edge's certified fit bound.
#[allow(clippy::too_many_arguments)]
fn fitted_pcurves(
    draft: &mut scx_brep::Draft,
    face: FaceId,
    fitted_edges: &[EdgeId],
    helices: &Helices<'_>,
    doc: scx_brep::Document,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<(), PcurveWriteError> {
    draft.write_pcurves_projecting(face, &doc, Length::from_mm(within), budget, stop)?;
    let Some(view) = draft.face(face) else {
        return Ok(());
    };
    let surface = view.surface().clone();
    let mut swaps = Vec::new();
    for (l, lp) in view.record().loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let UseGeom::Pcurve {
                curve: lift @ Curve2::OnChart(_),
                interval,
            } = &u.geom
            else {
                continue;
            };
            if !fitted_edges.contains(&u.edge) {
                continue;
            }
            let Some(EdgeShape::Curve { curve, .. }) = draft.edge(u.edge).and_then(Edge::shape)
            else {
                continue;
            };
            if let Some((exact, over, bound)) = helices.pcurve(u.edge, &surface)
                && let Some(w) = placed(&surface, lift, &exact, over, bound)
            {
                swaps.push((l, i, w));
                continue;
            }
            let res = doc.resolution();
            if let Some(w) = fitted(&surface, lift, curve, *interval, within, res, budget, stop) {
                swaps.push((l, i, w));
            }
        }
    }
    if swaps.is_empty() {
        return Ok(());
    }
    draft.edit_face(face, |rec| {
        for (l, i, (geom, bound)) in swaps {
            if let Some(u) = rec.loops.get_mut(l).and_then(|lp| lp.uses.get_mut(i)) {
                u.geom = geom;
                u.bound = Some(bound);
            }
        }
    });
    Ok(())
}

/// FT5's B-spline pcurve of `curve` over `over` on `surface` within `within` mm
/// ([`spline_pcurve`] at [`PcurveAim::within`]), moved by whole periods so that it starts
/// where `lift`, the use's placed pcurve, starts; and its certified bound as the use's record.
/// A whole period moves the surface's point by nothing, as the writer's own moves take it.
/// `None` where FT5 gives no fit (refused, missed, out of budget or stopped): the caller
/// keeps `lift`, whose own gap is certified.
#[allow(clippy::too_many_arguments)]
fn fitted(
    surface: &Surface,
    lift: &Curve2,
    curve: &Curve,
    over: Extent1d,
    within: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(UseGeom, Arc<Recorded>)> {
    let fit = spline_pcurve(
        curve,
        surface,
        over,
        PcurveAim::within(within),
        res,
        budget,
        stop,
    )
    .ok()?;
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let (want, got) = (lift.point(over.min()), fit.curve().point(over.min()));
    let shift = |gap: f64, period: Option<f64>| period.map_or(0.0, |p| (gap / p).round() * p);
    let d = [
        shift(want.x - got.x, periods[0]),
        shift(want.y - got.y, periods[1]),
    ];
    let pcurve = if d == [0.0, 0.0] {
        fit.curve()
    } else {
        let n = &fit.pcurve;
        let points = n
            .points()
            .iter()
            .map(|p| [p[0] + d[0], p[1] + d[1]])
            .collect();
        let moved = KnotVector::new(n.degree(), n.knots().to_vec())
            .and_then(|k| NurbsCurve::new(k, points, n.weights().map(<[f64]>::to_vec)))
            .ok()?;
        Curve2::Nurbs(Arc::new(moved))
    };
    let bound = Length::from_mm(fit.bound);
    let recorded = Recorded {
        acc: Accuracy::new(bound)?,
        basis: Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    Some((
        UseGeom::Pcurve {
            curve: pcurve,
            interval: over,
        },
        Arc::new(recorded),
    ))
}

/// The exact pcurve `exact` over `over`, moved by whole periods to start where `lift` starts
/// (as [`fitted`] moves its spline), with the certified gap `bound` as the use's record.
fn placed(
    surface: &Surface,
    lift: &Curve2,
    exact: &Curve2,
    over: Extent1d,
    bound: f64,
) -> Option<(UseGeom, Arc<Recorded>)> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let (want, got) = (lift.point(over.min()), exact.point(over.min()));
    let shift = |gap: f64, period: Option<f64>| period.map_or(0.0, |p| (gap / p).round() * p);
    let d = [
        shift(want.x - got.x, periods[0]),
        shift(want.y - got.y, periods[1]),
    ];
    let curve = match exact {
        _ if d == [0.0, 0.0] => exact.clone(),
        // A whole period of the cylinder's angle parameter is a whole turn of the line's
        // start angle.
        Curve2::AngleLine(a) if d[1] == 0.0 => {
            let turns = (d[0] / periods[0]?).round();
            Curve2::AngleLine(
                AngleLine2::new(
                    a.arcs(),
                    a.axis(),
                    a.start() + turns * core::f64::consts::TAU,
                    a.sense(),
                    a.other(),
                    a.rate(),
                )
                .ok()?,
            )
        }
        _ => return None,
    };
    let bound = Length::from_mm(bound);
    let recorded = Recorded {
        acc: Accuracy::new(bound)?,
        basis: Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    Some((
        UseGeom::Pcurve {
            curve,
            interval: over,
        },
        Arc::new(recorded),
    ))
}

fn overflow(entity: Entity) -> DeformError {
    DeformError::Defect(DeformDefect::Overflow { entity })
}

/// `body` moved by `map`, every face, edge and vertex by its exact image (module docs), in
/// `body.edit()`; the topology and ids are kept.
///
/// One unit of `cx`'s budget per face, edge and vertex, and one per use whose pcurve is
/// made again; the stop flag is polled per face.
///
/// # Errors
///
/// - [`DeformError::Refused`] where a face or edge leaves the map's domain (the axis, the
///   unbend's cut, past `pi d`), naming the face and the edge;
/// - [`DeformError::Unsupported`] where no rule names an exact image, or the moved face
///   needs a fitted pcurve;
/// - [`DeformError::Exhausted`], [`DeformError::Cancelled`];
/// - [`DeformError::Defect`] for an overflow, a face with no point to read (which a finished
///   body has not), or a draft that does not finish.
pub fn deform(body: &Brep, map: &VolumeMap, cx: &mut Cx<'_>) -> Result<Done<NoItems>> {
    let mut budget = cx.budget();
    let res = cx.doc.resolution();
    let zone = res.zone();

    // Every image first, faces in id order and each face's edges in loop order: the first
    // face whose loop meets an edge is the one a refusal names.
    let mut edges = Edges {
        map,
        zone,
        aim: res.approx().mm(),
        images: Vec::new(),
        grows: vec![1.0; body.edge_slots()],
        owed: Vec::new(),
    };
    edges.images.resize_with(body.edge_slots(), || None);
    let mut faces = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        cx.stop.check()?;
        budget.charge(1)?;
        let id = face.id();
        let near = face
            .loops()
            .next()
            .into_iter()
            .flat_map(Loop::uses)
            .find_map(|u| match &u.edge().geometry().shape {
                EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                EdgeShape::Collapsed => None,
            })
            .ok_or(DeformError::Defect(DeformDefect::NoPoint { face: id }))?;
        // No rule: the in-volume kind (PK4), once the edges have shown the face inside the
        // domain (the boundary is enough, module docs).
        let (surface, uv) = match map.image(face.surface(), near) {
            Image::Exact { surface, uv } => (Some(surface), uv),
            Image::NotExact(NotExact::NoRule) => (None, Uv::Same),
            Image::NotExact(why) => return Err(DeformError::not_exact(why.into(), id, None)),
        };
        let mut same = uv == Uv::Same;
        let mut within: Option<(f64, Vec<EdgeId>)> = None;
        for u in face.uses() {
            let edge = u.edge();
            let eid = edge.id();
            let (kept, reach) = edges.image(edge, &mut budget, cx.stop, |why| {
                DeformError::not_exact(why, id, Some(eid))
            })?;
            same &= kept;
            if let Some(r) = reach {
                let (w, fitted) = within.get_or_insert((r, Vec::new()));
                *w = w.max(r);
                fitted.push(eid);
            }
        }
        let (surface, rewrite) = match surface {
            Some(surface) => (
                surface,
                match within {
                    _ if same => Rewrite::Kept,
                    None => Rewrite::Exact,
                    Some((within, edges)) => Rewrite::Fitted { within, edges },
                },
            ),
            None => (
                in_volume(map, face, near, edges.aim, &mut budget, cx.stop)?,
                Rewrite::Carried,
            ),
        };
        faces.push(FaceImage {
            id,
            surface,
            rewrite,
        });
    }
    // Wire edges, on no face.
    for edge in body.edges() {
        let eid = edge.id();
        edges.image(edge, &mut budget, cx.stop, |_| {
            DeformError::Unsupported(DeformUnsupported::Wire { edge: eid })
        })?;
    }
    let mut vertices = Vec::with_capacity(body.vertices().len());
    for v in body.vertices() {
        budget.charge(1)?;
        let id = v.id();
        let point = map.map(v.point());
        if !point.is_finite() {
            return Err(overflow(id.into()));
        }
        let reach = v.accuracy().map_or(zone, |r| r.acc.length().max(zone));
        let grow = Extent3d::from_point(v.point())
            .and_then(|b| b.expanded(reach.mm() + zone.mm()))
            .and_then(|b| map.stretch(&b))
            .ok_or_else(|| overflow(id.into()))?;
        let accuracy =
            scaled(v.record().accuracy.as_ref(), grow, zone).map_err(|()| overflow(id.into()))?;
        vertices.push((id, point, accuracy));
    }
    // The kept uses' bounds, scaled by their edges' stretch; a carried use's pcurve at its
    // edge's new parameter, its bound widened by the edge's fit.
    let mut bounds = Vec::new();
    let mut carries = Vec::new();
    for f in &faces {
        let carry = match f.rewrite {
            Rewrite::Kept => false,
            Rewrite::Carried => true,
            _ => continue,
        };
        let mut b = Vec::new();
        let mut c = Vec::new();
        for u in body.face(f.id).into_iter().flat_map(Face::uses) {
            let edge = u.edge().id();
            let grow = edges.grow(edge);
            let image = edges.images.get(edge.index()).and_then(Option::as_ref);
            let fit = image.and_then(|i| i.fitted).map(|(_, bound)| bound);
            let old = u.record().bound.as_ref();
            b.push(
                match fit {
                    Some(bound) if carry => widened(old, grow, zone, bound),
                    _ => scaled_use(old, grow, zone),
                }
                .map_err(|()| overflow(edge.into()))?,
            );
            if carry {
                let (k, s) = image.map_or((1.0, 0.0), |i| i.param);
                let geom = match &u.record().geom {
                    UseGeom::Pcurve { curve, interval } => carried(curve, *interval, k, s).ok_or(
                        DeformError::Unsupported(DeformUnsupported::Carry { face: f.id, edge }),
                    )?,
                    point @ UseGeom::Point(_) => point.clone(),
                };
                c.push(geom);
            }
        }
        bounds.push((f.id, b));
        if carry {
            carries.push((f.id, c));
        }
    }

    // Write them: vertices, edges, each face's surface (and its uses' bounds where its
    // pcurves are kept), then the pcurves made again from the new edges.
    let mut draft = body.edit();
    for (id, point, accuracy) in vertices {
        if let Some(v) = draft.vertex_mut(id) {
            v.point = point;
            v.accuracy = accuracy;
        }
    }
    for edge in body.edges() {
        let id = edge.id();
        let Some(Some(image)) = edges.images.get_mut(id.index()) else {
            continue;
        };
        if let Some(g) = draft.edge_mut(id) {
            g.shape = core::mem::replace(&mut image.shape, EdgeShape::Collapsed);
            g.accuracy = image.accuracy.take();
        }
    }
    for f in &faces {
        if let Some(rec) = draft.face_mut(f.id) {
            rec.surface = f.surface.clone();
        }
    }
    for (id, b) in bounds {
        if let Some(rec) = draft.face_mut(id) {
            let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            for (u, b) in uses.zip(b) {
                u.bound = b;
            }
        }
    }
    for (id, c) in carries {
        if let Some(rec) = draft.face_mut(id) {
            let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            for (u, geom) in uses.zip(c) {
                u.geom = geom;
            }
        }
    }
    let helices = Helices {
        bend: match map {
            VolumeMap::Bend(b) => Some(b),
            _ => None,
        },
        edges: &edges.images,
    };
    for f in &faces {
        if matches!(f.rewrite, Rewrite::Kept | Rewrite::Carried) {
            continue;
        }
        let uses = body.face(f.id).map_or(0, |v| v.uses().count());
        budget.charge(uses as u64)?;
        match &f.rewrite {
            Rewrite::Kept | Rewrite::Carried => continue,
            Rewrite::Exact => draft.write_pcurves(f.id, cx.doc),
            Rewrite::Fitted { within, edges } => fitted_pcurves(
                &mut draft,
                f.id,
                edges,
                &helices,
                *cx.doc,
                *within,
                &mut budget,
                cx.stop,
            ),
        }
        .map_err(|cause| {
            if cause.kind() == ErrorKind::Unsupported {
                DeformError::Unsupported(DeformUnsupported::Pcurve { face: f.id, cause })
            } else {
                DeformError::Defect(DeformDefect::Pcurve { face: f.id, cause })
            }
        })?;
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| DeformError::Defect(DeformDefect::Finish(Box::new(u.cause))))?;
    for (owed, edge) in edges.owed {
        cx.scratch.owe(owed, Some(Entity::Edge(edge)));
    }
    Ok(Done::new(out, changes, Report::empty(budget.used())))
}

impl scx_brep::Located for DeformDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Pcurve { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::NoPoint { face } => face.loci(),
            Self::Overflow { entity } => entity.loci(),
            Self::Finish(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for DeformError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for DeformRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::MeetsAxis { face, edge }
            | Self::OnCut { face, edge }
            | Self::OutsideDomain { face, edge } => [face.loci(), edge.loci()].concat(),
        }
    }
}

impl scx_brep::Located for DeformUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Surface { face } => face.loci(),
            Self::Curve { face, edge } | Self::Carry { face, edge } => {
                [face.loci(), edge.loci()].concat()
            }
            Self::Wire { edge } => edge.loci(),
            Self::Pcurve { face, cause } => [face.loci(), cause.loci()].concat(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record inside the zone: a use keeps it through a map (its `None` would say the pcurve
    /// is exact), widened by the stretch; an edge's or a vertex's is dropped where the map
    /// changed it. A fit's carry starts from the zone, not from the smaller record.
    #[test]
    fn a_use_keeps_a_record_inside_the_zone_through_a_map() {
        let zone = Length::from_mm(1e-5);
        let small = Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(2e-6)).unwrap(),
            basis: Basis::Measured,
        });
        let mm = |r: Option<Arc<Recorded>>| r.map(|r| r.acc.length().mm());
        for (grow, want) in [(0.5, 2e-6), (1.0, 2e-6), (2.0, 4e-6)] {
            assert_eq!(
                mm(scaled_use(Some(&small), grow, zone).unwrap()),
                Some(want)
            );
            assert_eq!(scaled_use(None, 0.5, zone).unwrap(), None);
        }
        assert_eq!(mm(scaled(Some(&small), 2.0, zone).unwrap()), None);
        let carried = mm(widened(Some(&small), 1.0, zone, 1e-6).unwrap()).unwrap();
        assert!(carried >= 1.1e-5 - 1e-18, "{carried}");
    }
}
