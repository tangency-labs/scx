// Written for solidcorex. Apache-2.0.
//! A body's silhouettes under a view, face by face, in closed form.
//!
//! **The curves.** On a face whose (recognised) surface is analytic, the silhouette
//! `n · d = 0` is exact:
//!
//! - a plane has none;
//! - a cylinder or cone of axis `a`, radius `r` at `v = 0` and slope `k` (`0` for a
//!   cylinder): with `d = da a + dρ`, the generators at `ρ̂ = c û ± √(1−c²) ŵ`, where
//!   `c = k da / |dρ|`, `û = unit(dρ)` and `ŵ = a × û`; none when `|c| > 1` or the view is
//!   along the axis ([`crate::PARALLEL`]);
//! - a sphere: the great circle normal to `d`;
//! - a torus: [`crate::TorusContour`]'s two branches, or four circles (viewed across its
//!   axis) or its two equators (viewed along it).
//!
//! **The face's part of each curve** is found without sampling. The curve can enter or
//! leave the face only where it crosses one of the face's boundary edges, so each crossing
//! is found in closed form (the boundary edge against a plane that cuts the surface in the
//! silhouette, or, on a torus, the meridian or parallel the edge is), the curve is split
//! there, and one point inside each span is classified against the face. A seam (an edge the
//! face uses twice) is not a boundary of the face's region and is not a split. An extra split
//! changes nothing; only a missed crossing could, and none is missed: every crossing is a
//! root of a closed form or of `scx_surface::intersect_curve`, which is complete.

use core::f64::consts::TAU;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Event, Trace};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_curve::{Circle, Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve, read_as, recognize,
};

use crate::contour::{self, TorusContour};
use crate::error::HlrError;
use crate::freeform::{Refusal, TracedSilhouette};
use crate::outline::{FaceState, Faces, net_owed};
use crate::tolerance::{PARALLEL, ROUNDING, Tolerances};
use crate::view::{View, place_point, place_vec};

/// A body's silhouettes, and the faces whose silhouettes are not found yet.
#[derive(Debug, Clone, PartialEq)]
pub struct Silhouettes {
    /// The silhouette curves, face by face in id order.
    pub curves: Vec<Silhouette>,
    /// The faces left out, each with the reason. What they might hide is not known.
    pub unsupported: Vec<Unsupported>,
}

/// A face whose silhouette is not computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Unsupported {
    /// The face.
    pub face: FaceId,
    /// Why.
    pub why: Why,
}

/// Why a face's silhouette is not computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Why {
    /// A NURBS surface that is no analytic surface within the recognition accuracy: its
    /// silhouette is a traced curve. [`silhouettes`](crate::silhouettes) traces it instead
    /// (research 74 HL4); the outline samples its edges (`outline::sampled`).
    Freeform,
    /// The face reaches infinity or has no box, so its curves have no finite extent.
    Unbounded,
    /// A freeform face's silhouette was traced and the trace refused (research 74 HL4).
    Refused(Refusal),
}

/// One silhouette curve of one face.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Silhouette {
    /// The face.
    pub face: FaceId,
    /// The whole curve on the face's surface: an infinite line is the generator, a closed
    /// curve is parametrised over `[0, 2π]`.
    pub curve: SilhouetteCurve,
    /// Whether the curve is the face's own surface's silhouette or a recognised surface's.
    pub accuracy: Exactness,
    /// The part of the curve on the face.
    pub on_face: OnFace,
    /// Where the curve meets the face's boundary edges, found while it was trimmed: in
    /// closed form against a plane or a torus's angles, or refined along the edge for a
    /// traced curve (research 74 §55d). The curve's image only touches such an edge's image there (the
    /// edge lies on the surface), and a touch at a curve's end is not certain to survive
    /// the rounding of the two images, so the drawing cuts the edge here itself (research
    /// 74 §55b).
    pub meets: Vec<EdgeMeet>,
}

/// A point where a silhouette meets a boundary edge of its face: the edge and its own
/// parameter there (within the edge's interval).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct EdgeMeet {
    /// The edge.
    pub edge: EdgeId,
    /// The edge's parameter.
    pub t: f64,
}

/// The splits on a silhouette curve and the edge meets found with them.
type Splits = (Vec<f64>, Vec<EdgeMeet>);

/// A silhouette curve, in closed form.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SilhouetteCurve {
    /// A cylinder's or cone's generator, `t` the axial distance from the surface's origin.
    Line(Line),
    /// A sphere's great circle, or a torus's equator, top or bottom circle or meridian.
    Circle(Circle),
    /// One branch of a torus's contour.
    Torus(TorusContour),
    /// A freeform face's silhouette, traced within its deviation; `t` the chord length.
    Traced(TracedSilhouette),
    /// A revolution's meridian turned onto its outline, seen square to its axis: exactly
    /// the spline it is, `t` its own parameter.
    Spline(Arc<NurbsCurve<3>>),
}

impl SilhouetteCurve {
    /// The point at `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Line(l) => l.point(t),
            Self::Circle(c) => c.point(t),
            Self::Torus(c) => c.point(t),
            Self::Traced(c) => c.point(t),
            Self::Spline(c) => spline_point(c, t),
        }
    }
}

/// How exact a silhouette is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Exactness {
    /// The face's own analytic surface's silhouette, exact up to rounding.
    Exact,
    /// The silhouette of the analytic surface a NURBS face was recognised as, within
    /// `deviation` of the face's surface.
    Recognized {
        /// How far the recognised surface may stand from the face's.
        deviation: Length,
    },
    /// A freeform face's traced silhouette, within `deviation` of the face's surface's
    /// silhouette both ways.
    Traced {
        /// How far the traced curve may stand from the silhouette.
        deviation: Length,
    },
}

/// The part of a silhouette curve that lies on its face.
#[derive(Debug, Clone, PartialEq)]
pub enum OnFace {
    /// The pieces, as parameter intervals in increasing order, proved. A piece of a closed
    /// curve that wraps past `2π` runs past it (`[5.9, 6.5]`); the whole curve is
    /// `[0, 2π]`. Never empty: a candidate wholly off the face is not listed.
    Proved(Vec<Extent1d>),
    /// The pieces are not decided; the curve over `over` holds them.
    Undecided {
        /// The parameters that hold the face's part of the curve.
        over: Extent1d,
        /// Why.
        why: Undecided,
    },
}

/// Why a silhouette's pieces on its face are not decided.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Undecided {
    /// A boundary edge is a NURBS curve, whose crossings with the silhouette need step 5's
    /// NURBS curve-surface intersection.
    NurbsEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A torus face's boundary edge is neither a meridian nor a parallel, whose crossings
    /// with the contour need a general curve-surface intersection.
    TorusEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A point on the curve could not be placed inside or outside the face
    /// (`Face::contains_uv` could not tell).
    Classification,
    /// A freeform face's curved boundary pcurve has no finite enclosure, or a stretch of it
    /// lies along the traced silhouette in uv, so their crossings are not found.
    TrimCurve {
        /// The edge.
        edge: EdgeId,
    },
}

/// The silhouettes of `body`, in its own coordinates, under `view`.
///
/// Emits the phase `"hlr.silhouettes"` and one progress event per face. Charges one unit of
/// the budget per face and one per span classified, besides what a NURBS face's recognition
/// and inversion charge.
///
/// # Errors
///
/// [`HlrError::Exhausted`] and [`HlrError::Stopped`]; [`HlrError::Surface`] when a surface
/// refuses a query; [`HlrError::Curve`] when a curve's coordinates overflow.
pub fn silhouettes(body: &Brep, view: &View, cx: &mut Cx<'_>) -> Result<Silhouettes, HlrError> {
    let mut budget = cx.budget();
    let mut faces = Faces::new(body, cx.settings.proofs);
    let found = of_body(&mut faces, view, &mut budget, cx.stop, cx.trace)?;
    // a `Silhouettes` has no list of its own: the note on `cx` says it
    net_owed(body, cx);
    Ok(found)
}

/// [`silhouettes`] on a budget shared with other bodies.
pub(crate) fn of_body(
    faces: &mut Faces<'_>,
    view: &View,
    budget: &mut Budget,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Silhouettes, HlrError> {
    of_body_omitting(faces, view, &|_| false, budget, stop, trace)
}

/// [`of_body`] for a drawing that leaves the edges `omitted` names out: a freeform face's
/// silhouette along such an edge is its own curve, not the edge (the pin: an omitted edge
/// does not cover a coincident line, solidcore hlr `Prepared::omit_edges`).
pub(crate) fn of_body_omitting(
    faces: &mut Faces<'_>,
    view: &View,
    omitted: &dyn Fn(EdgeId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Silhouettes, HlrError> {
    trace.event(Event::Phase("hlr.silhouettes"));
    let (body, proofs) = (faces.body(), faces.proofs());
    let total = body.faces().len() as u64;
    let mut out = Silhouettes {
        curves: Vec::new(),
        unsupported: Vec::new(),
    };
    for (done, face) in (1u64..).zip(body.faces()) {
        stop.check()?;
        budget.charge(1)?;
        // A plane has none: its closed forms are not asked for here.
        if !matches!(face.surface(), Surface::Plane(_)) {
            let found = match faces.state(face, budget, stop)? {
                // A NURBS face that is no quadric: its silhouette is traced.
                Err(Why::Freeform) => Run {
                    face,
                    res: body.resolution(),
                    omitted,
                    proofs,
                    budget,
                    stop,
                }
                .freeform(view)?,
                Err(why) => Err(*why),
                Ok(state) => Run {
                    face,
                    res: body.resolution(),
                    omitted,
                    proofs,
                    budget,
                    stop,
                }
                .face(state, view)?,
            };
            match found {
                Ok(mut curves) => out.curves.append(&mut curves),
                Err(why) => out.unsupported.push(Unsupported {
                    face: face.id(),
                    why,
                }),
            }
        }
        trace.event(Event::Progress { done, total });
    }
    Ok(out)
}

impl Silhouette {
    /// The same silhouette on the body placed by `frame`.
    pub(crate) fn placed(self, frame: &Frame) -> Result<Self, HlrError> {
        let face = self.face;
        let curve = match self.curve {
            SilhouetteCurve::Line(l) => SilhouetteCurve::Line(
                Line::new(
                    place_point(frame, l.origin()),
                    place_vec(frame, l.direction()),
                )
                .map_err(|error| HlrError::Curve { face, error })?,
            ),
            SilhouetteCurve::Circle(c) => {
                let f = c.frame();
                let placed = Frame::from_axes(
                    place_point(frame, f.origin()),
                    place_vec(frame, *f.x()),
                    place_vec(frame, *f.z()),
                )
                .map_err(|_| HlrError::Defect {
                    reason: "a placed circle's axes give no frame",
                })?;
                SilhouetteCurve::Circle(
                    Circle::new(placed, c.radius(), c.sense())
                        .map_err(|error| HlrError::Curve { face, error })?,
                )
            }
            SilhouetteCurve::Torus(t) => {
                SilhouetteCurve::Torus(t.placed(frame).ok_or(HlrError::Defect {
                    reason: "a placed torus's axes give no frame",
                })?)
            }
            SilhouetteCurve::Traced(t) => {
                SilhouetteCurve::Traced(t.placed(frame).ok_or(HlrError::Defect {
                    reason: "a placed traced silhouette's points give no curve",
                })?)
            }
            SilhouetteCurve::Spline(c) => {
                SilhouetteCurve::Spline(Arc::new(placed_spline(&c, frame)?))
            }
        };
        Ok(Self { curve, ..self })
    }
}

/// A spline silhouette on the body placed by `frame`: its control points placed, its
/// weights and knots kept.
fn placed_spline(c: &NurbsCurve<3>, frame: &Frame) -> Result<NurbsCurve<3>, HlrError> {
    let pts = c
        .points()
        .iter()
        .map(|&p| place_point(frame, Point3::from_array(p)).to_array())
        .collect();
    let defect = |_| HlrError::Defect {
        reason: "a placed spline silhouette's points give no curve",
    };
    let kv = KnotVector::new(c.degree(), c.knots().to_vec()).map_err(defect)?;
    NurbsCurve::new(kv, pts, c.weights().map(<[f64]>::to_vec)).map_err(defect)
}

/// A spline silhouette's point at `t`, clamped to its domain; not finite where the curve
/// cannot be evaluated.
fn spline_point(c: &NurbsCurve<3>, t: f64) -> Point3 {
    let dom = c.domain();
    c.point(t.clamp(dom.min(), dom.max()), Approach::Above)
        .map_or(
            Point3::new(f64::NAN, f64::NAN, f64::NAN),
            Point3::from_array,
        )
}

/// A spline silhouette's nearest parameter to `p` and its distance: the nearest of even
/// samples, narrowed by golden sections between its neighbours.
fn spline_locate(c: &NurbsCurve<3>, p: Point3) -> (f64, f64) {
    const SAMPLES: usize = 256;
    let dom = c.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let step = (hi - lo) / SAMPLES as f64;
    let dist = |t: f64| p.distance(spline_point(c, t));
    let mut best = (lo, dist(lo));
    for i in 1..=SAMPLES {
        let t = lo + step * i as f64;
        let d = dist(t);
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut a, mut b) = ((best.0 - step).max(lo), (best.0 + step).min(hi));
    let k = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (x, y) = (b - k * (b - a), a + k * (b - a));
        if dist(x) <= dist(y) {
            b = y;
        } else {
            a = x;
        }
    }
    let t = 0.5 * (a + b);
    let d = dist(t);
    if d < best.1 { (t, d) } else { best }
}

/// One face's work.
pub(crate) struct Run<'a, 'b> {
    pub(crate) face: Face<'a>,
    pub(crate) res: Resolution,
    /// The edges the drawing leaves out ([`of_body_omitting`]).
    pub(crate) omitted: &'b dyn Fn(EdgeId) -> bool,
    /// How the face's net is read where it states an estimate ([`read_as`]).
    pub(crate) proofs: Proofs,
    pub(crate) budget: &'b mut Budget,
    pub(crate) stop: &'b Stop,
}

/// A boundary edge of a face (used once by it) with a curve.
pub(crate) struct Rim<'a> {
    pub(crate) edge: EdgeId,
    pub(crate) curve: &'a Curve,
    pub(crate) interval: Extent1d,
    pub(crate) near: f64,
}

/// A silhouette before it is trimmed to its face: the curve, the parameters to trim over,
/// and how its boundary crossings are found.
pub(crate) struct Candidate {
    pub(crate) curve: SilhouetteCurve,
    pub(crate) range: Extent1d,
    pub(crate) closed: bool,
    pub(crate) splitter: Splitter,
}

/// How a candidate's crossings with the boundary edges are found.
pub(crate) enum Splitter {
    /// A plane cuts the surface in the candidate (and perhaps other curves, told apart by
    /// distance): each boundary edge's crossings with it near the candidate.
    Plane(Frame),
    /// The crossings are closed forms (a torus's), already found, or an edge that has none.
    Found(Result<Vec<f64>, Undecided>),
}

/// A silhouette's parameter at a point, and the point's distance from it.
pub(crate) fn locate(curve: &SilhouetteCurve, p: Point3) -> (f64, f64) {
    match curve {
        SilhouetteCurve::Line(l) => {
            let dir = l.direction();
            let t = (p - l.origin()).dot(dir) / dir.length_squared();
            (t, p.distance(l.point(t)))
        }
        SilhouetteCurve::Circle(c) => {
            let f = c.frame();
            let r = p - f.origin();
            let (x, y, z) = (r.dot(*f.x()), r.dot(*f.y()), r.dot(*f.z()));
            let t = fmath::atan2(y * c.sense().sign(), x).rem_euclid(TAU);
            (t, fmath::hypot(z, fmath::hypot(x, y) - c.radius().mm()))
        }
        // A torus contour is never split by a plane.
        SilhouetteCurve::Torus(c) => {
            let t = c.angle_of(p);
            (t, p.distance(c.point(t)))
        }
        SilhouetteCurve::Traced(c) => c.locate(p),
        SilhouetteCurve::Spline(c) => spline_locate(c, p),
    }
}

/// The box on the knots of `n` that holds every point of it over `uv`: `uv` cut to them, and all of
/// them in a direction `n` repeats in where `uv` passes its seam. `None` where the box misses them.
fn on_knots(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<Extent2d> {
    let own = |axis: ParamAxis, e: Extent1d| {
        let (a, b) = n.knot_vector(axis).ends();
        if n.read_in_place(axis, e.min(), e.max()) {
            Extent1d::new(e.min().max(a), e.max().min(b))
        } else {
            Extent1d::new(a, b)
        }
    };
    let u = own(ParamAxis::U, uv.x_interval())?;
    let v = own(ParamAxis::V, uv.y_interval())?;
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
}

impl Run<'_, '_> {
    /// The face's quadric (recognised, for a NURBS face), or why it has none.
    pub(crate) fn quadric(&mut self) -> Result<Result<Quadric, Why>, HlrError> {
        let face = self.face;
        let id = face.id();
        let (Some(uv), Some(fbox)) = (face.uv_box(), face.bounding_box()) else {
            return Ok(Err(Why::Unbounded));
        };
        let tol = Tolerances::of(&fbox, self.res).ok_or(HlrError::Defect {
            reason: "a resolution's approximation accuracy is not an accuracy",
        })?;
        // A procedural face is read through its net, as the Boolean reads it
        // (`scx_surface::read_as`): recognised as a quadric within the net's gap, or freeform.
        let zone = self.res.zone().mm();
        let (read, gap) = read_as(
            face.surface(),
            &uv,
            zone,
            self.proofs,
            self.budget,
            self.stop,
        )
        .map_err(|e| HlrError::surface(id, e))?;
        let (surface, accuracy) = match read.as_ref() {
            Surface::Procedural(_) => return Ok(Err(Why::Freeform)),
            Surface::Nurbs(n) => {
                // The face's uv box is padded by its pcurves' rounding; recognition is
                // asked only over the surface's own domain: all of it in a direction the box
                // leaves it across the net's seam (row PF11101).
                let Some(over) = on_knots(n, &uv) else {
                    return Ok(Err(Why::Freeform));
                };
                let found = recognize(
                    read.as_ref(),
                    &over,
                    tol.recognition(),
                    self.budget,
                    self.stop,
                )
                .map_err(|e| HlrError::surface(id, e))?;
                match found {
                    Some(r) => (
                        r.surface,
                        Exactness::Recognized {
                            deviation: Length::from_mm(r.deviation.mm() + gap),
                        },
                    ),
                    None => return Ok(Err(Why::Freeform)),
                }
            }
            s => (s.clone(), Exactness::Exact),
        };
        let tol = match accuracy {
            Exactness::Recognized { deviation } => tol.with_deviation(deviation.mm()),
            Exactness::Exact | Exactness::Traced { .. } => tol,
        };
        Ok(Ok(Quadric {
            surface,
            accuracy,
            tol,
            fbox,
            uv,
        }))
    }

    /// The silhouettes of the face whose closed forms are `state`.
    fn face(
        &mut self,
        state: &FaceState<'_>,
        view: &View,
    ) -> Result<Result<Vec<Silhouette>, Why>, HlrError> {
        let id = self.face.id();
        let Quadric {
            surface,
            accuracy,
            tol,
            fbox,
            uv,
        } = &state.quadric;
        let (accuracy, rims) = (*accuracy, &state.rims);
        let candidates = match surface {
            Surface::Plane(_) => Vec::new(),
            Surface::Torus(t) => {
                let mut crossed = contour::Crossed::new();
                for rim in rims.iter().filter(|r| {
                    matches!(r.curve, Curve::Nurbs(_)) && !contour::nurbs_on_circle(r, t)
                }) {
                    let c = contour::nurbs_edge::crossings(rim, t, view, self.budget, self.stop)?;
                    crossed.insert(rim.edge, c);
                }
                contour::candidates(id, t, view, rims, &crossed)?
            }
            s => match ruled_or_round(id, s, view, fbox)? {
                Some(c) => c,
                // A NURBS surface `recognize` left as one, or a kind added later.
                None => return self.freeform(view),
            },
        };
        let mut out = Vec::with_capacity(candidates.len());
        for cand in candidates {
            let (on_face, meets) = self.trim(&cand, rims, uv, fbox, tol.near(None))?;
            // A candidate wholly off the face is not one of its silhouettes.
            if matches!(&on_face, OnFace::Proved(p) if p.is_empty()) {
                continue;
            }
            out.push(Silhouette {
                face: id,
                curve: cand.curve,
                accuracy,
                on_face,
                meets,
            });
        }
        Ok(Ok(out))
    }

    /// The part of `cand` on the face. A point of `cand` on the face lies within `near` of
    /// the face's surface; one farther off is off the face, even where the surface's foot
    /// lies in its domain (a NURBS patch's foot is clamped to its edge).
    fn trim(
        &mut self,
        cand: &Candidate,
        rims: &[Rim<'_>],
        uv: &Extent2d,
        fbox: &Extent3d,
        near: f64,
    ) -> Result<(OnFace, Vec<EdgeMeet>), HlrError> {
        let found = match &cand.splitter {
            Splitter::Found(Ok(splits)) => {
                let meets = self.found_meets(&cand.curve, splits, rims)?;
                Ok((splits.clone(), meets))
            }
            Splitter::Found(Err(why)) => Err(*why),
            Splitter::Plane(frame) => self.plane_splits(&cand.curve, frame, rims, fbox)?,
        };
        let (splits, meets) = match found {
            Ok(s) => s,
            Err(why) => {
                return Ok((
                    OnFace::Undecided {
                        over: cand.range,
                        why,
                    },
                    Vec::new(),
                ));
            }
        };
        let face = self.face;
        let id = face.id();
        let mut keep = |t: f64| -> Result<Option<bool>, HlrError> {
            self.budget.charge(1)?;
            let p = cand.curve.point(t);
            let inv = face
                .surface()
                .invert(p, None, Some(uv), self.budget, self.stop)
                .map_err(|e| HlrError::surface(id, e))?;
            Ok(match inv {
                Inversion::Outside(_) => Some(false),
                Inversion::Inside(foot) if foot.distance.is_nan() => None,
                Inversion::Inside(foot) if foot.distance > near => Some(false),
                Inversion::Inside(foot) if past_an_end(face.surface(), foot.at, foot.point, p) => {
                    Some(false)
                }
                Inversion::Inside(foot) => match face.contains_uv(foot.at) {
                    Some(UvSide::Inside | UvSide::Near) => Some(true),
                    Some(UvSide::Outside) => Some(false),
                    None => None,
                },
            })
        };
        let pieces = if cand.closed {
            closed_pieces(splits, &mut keep)?
        } else {
            open_pieces(cand.range, splits, &mut keep)?
        };
        let on_face = match pieces {
            Some(p) => OnFace::Proved(p),
            None => OnFace::Undecided {
                over: cand.range,
                why: Undecided::Classification,
            },
        };
        Ok((on_face, meets))
    }

    /// The edge meets at closed-form splits (a torus's): each split's point, inverted onto
    /// every boundary edge, meets the edges it lies on within their own interval and `near`
    /// (a split comes from one edge, but the point may be a vertex shared with another; a
    /// split of the contour's other branch lies off the edge and meets none).
    fn found_meets(
        &mut self,
        curve: &SilhouetteCurve,
        splits: &[f64],
        rims: &[Rim<'_>],
    ) -> Result<Vec<EdgeMeet>, HlrError> {
        let face = self.face.id();
        let mut meets = Vec::new();
        for &t in splits {
            let p = curve.point(t);
            for rim in rims {
                self.budget.charge(1)?;
                let inv = rim
                    .curve
                    .invert_within(p, Some(&rim.interval), self.budget, self.stop)
                    .map_err(|error| HlrError::Curve { face, error })?;
                if let Inversion::Inside(foot) = inv
                    && foot.distance <= rim.near
                {
                    meets.push(EdgeMeet {
                        edge: rim.edge,
                        t: foot.at,
                    });
                }
            }
        }
        Ok(meets)
    }

    /// The parameters on `curve` where the boundary edges cross the plane of `frame` near
    /// it, and the edges' own parameters there (in the edge's interval: an overlap on a
    /// closed edge may run past the end of its turn).
    fn plane_splits(
        &mut self,
        curve: &SilhouetteCurve,
        frame: &Frame,
        rims: &[Rim<'_>],
        fbox: &Extent3d,
    ) -> Result<Result<Splits, Undecided>, HlrError> {
        let mut splits = Vec::new();
        let mut meets = Vec::new();
        for rim in rims {
            let hits = match plane_hits(
                self.face.id(),
                rim,
                frame,
                fbox,
                self.res,
                self.budget,
                self.stop,
            )? {
                Ok(h) => h,
                Err(why) => return Ok(Err(why)),
            };
            let mut at = |p: Point3, on_edge: f64| {
                let (t, dist) = locate(curve, p);
                if dist <= rim.near {
                    splits.push(t);
                    meets.push(EdgeMeet {
                        edge: rim.edge,
                        t: into_interval(rim, on_edge),
                    });
                }
            };
            for hit in hits {
                match hit {
                    CurveSurfaceHit::Point { point, t, .. } => at(point, t),
                    CurveSurfaceHit::Overlap { t } => {
                        at(rim.curve.point(t.min()), t.min());
                        at(rim.curve.point(t.max()), t.max());
                    }
                }
            }
        }
        Ok(Ok((splits, meets)))
    }
}

/// `t` on `rim`'s curve brought into the edge's own interval: a closed edge's parameter a
/// whole number of periods outside it (an overlap piece across the start of the turn runs
/// past its end) is moved back by those periods; any other is left as it is.
fn into_interval(rim: &Rim<'_>, t: f64) -> f64 {
    let (lo, hi) = (rim.interval.min(), rim.interval.max());
    match rim.curve.domain() {
        ParamDomain::Periodic { period, .. } if t < lo || t > hi => {
            let w = lo + (t - lo).rem_euclid(period);
            if w <= hi { w } else { t }
        }
        _ => t,
    }
}

/// A face's surface as the closed forms see it: recognised if it was a NURBS surface, with
/// how exactly, the tolerances, and the face's boxes.
pub(crate) struct Quadric {
    pub(crate) surface: Surface,
    pub(crate) accuracy: Exactness,
    pub(crate) tol: Tolerances,
    pub(crate) fbox: Extent3d,
    pub(crate) uv: Extent2d,
}

/// The silhouette candidates of a cylinder, cone or sphere; `None` for any other surface.
pub(crate) fn ruled_or_round(
    id: FaceId,
    surface: &Surface,
    view: &View,
    fbox: &Extent3d,
) -> Result<Option<Vec<Candidate>>, HlrError> {
    Ok(Some(match surface {
        Surface::Cylinder(c) => {
            let f = c.frame();
            ruled(id, f.origin(), f.z(), c.radius().mm(), 0.0, view, fbox)?
        }
        Surface::Cone(c) => {
            let f = c.frame();
            let a = f.z() * c.sense().sign();
            let axis = a.normalized().ok_or(HlrError::Defect {
                reason: "a cone's axis has no direction",
            })?;
            let k = fmath::tan(c.half_angle());
            ruled(id, f.origin(), axis, c.radius().mm(), k, view, fbox)?
        }
        Surface::Sphere(s) => sphere(id, s.frame().origin(), s.radius().mm(), view)?,
        _ => return Ok(None),
    }))
}

/// Every place where `rim` meets the plane of `frame`: the crossings of a boundary edge
/// with a plane that cuts the face's surface in the curve of interest. `Undecided` for an
/// edge `intersect_curve` cannot take or decide (a NURBS root it cannot certify).
pub(crate) fn plane_hits(
    id: FaceId,
    rim: &Rim<'_>,
    frame: &Frame,
    fbox: &Extent3d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<CurveSurfaceHit>, Undecided>, HlrError> {
    let plane = Surface::Plane(Plane::new(*frame));
    // The plane's uv box: wide enough to hold every point of the face, whose boundary
    // edges lie in its box.
    let half = 2.0 * fbox.max_distance_to_point(frame.origin()) + res.zone().mm();
    let se = Extent2d::from_bounds(-half, -half, half, half).ok_or(HlrError::Defect {
        reason: "a face box's span is not finite",
    })?;
    match intersect_curve(rim.curve, &rim.interval, &plane, &se, res, budget, stop) {
        Ok(h) => Ok(Ok(h)),
        Err(SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. }) => {
            Ok(Err(Undecided::NurbsEdge { edge: rim.edge }))
        }
        Err(e) => Err(HlrError::surface(id, e)),
    }
}

/// The face's boundary edges with curves: those it uses once, in id order.
pub(crate) fn rims<'a>(face: Face<'a>, tol: &Tolerances) -> Vec<Rim<'a>> {
    let mut count: BTreeMap<EdgeId, (usize, scx_brep::Edge<'a>)> = BTreeMap::new();
    for u in face.uses() {
        let e = u.edge();
        count.entry(e.id()).or_insert((0, e)).0 += 1;
    }
    count
        .into_values()
        .filter(|(n, _)| *n == 1)
        .filter_map(|(_, e)| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(Rim {
                edge: e.id(),
                curve,
                interval: *interval,
                near: tol.near(e.accuracy().map(|r| r.acc)),
            }),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The silhouette generators of a cylinder or cone of origin `o`, axis `a`, radius `r` at
/// `v = 0` and slope `k`, over the axial span of `fbox`.
fn ruled(
    face: FaceId,
    o: Point3,
    a: UnitVec3,
    r: f64,
    k: f64,
    view: &View,
    fbox: &Extent3d,
) -> Result<Vec<Candidate>, HlrError> {
    let d = *view.d();
    let da = d.dot(*a);
    let d_rho = d - *a * da;
    let Some((m, u)) = d_rho.length_and_unit() else {
        return Ok(Vec::new());
    };
    if m <= PARALLEL {
        return Ok(Vec::new());
    }
    let c = k * da / m;
    // A NaN `c` (no finite slope) has no silhouette either.
    if c.is_nan() || c.abs() > 1.0 {
        return Ok(Vec::new());
    }
    let w = a.cross(*u);
    let s = (1.0 - c * c).sqrt();
    let dirs: Vec<Vec3> = if s == 0.0 {
        vec![*u * c]
    } else {
        vec![*u * c + w * s, *u * c - w * s]
    };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in fbox.corners() {
        let v = (p - o).dot(*a);
        lo = lo.min(v);
        hi = hi.max(v);
    }
    // A cone's surface is the one nappe where the radius `r + k v` is not negative: the
    // generator ends at the apex `v = -r / k`, never runs on through it.
    if k > 0.0 {
        lo = lo.max(-r / k);
    } else if k < 0.0 {
        hi = hi.min(-r / k);
    }
    let Some(range) = Extent1d::new(lo, hi) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::with_capacity(dirs.len());
    for rho in dirs {
        let rho = rho.normalized().ok_or(HlrError::Defect {
            reason: "a generator's radial direction has no direction",
        })?;
        let line = Line::new(o + *rho * r, *a + *rho * k)
            .map_err(|error| HlrError::Curve { face, error })?;
        let normal = a.cross(*rho);
        let frame = Frame::new(o, normal, *rho).ok_or(HlrError::Defect {
            reason: "a generator's splitting plane has no frame",
        })?;
        out.push(Candidate {
            curve: SilhouetteCurve::Line(line),
            range,
            closed: false,
            splitter: Splitter::Plane(frame),
        });
    }
    Ok(out)
}

/// A sphere's silhouette: its great circle normal to the view, split by that circle's plane.
fn sphere(face: FaceId, centre: Point3, r: f64, view: &View) -> Result<Vec<Candidate>, HlrError> {
    let frame = Frame::new(centre, *view.d(), *view.x()).ok_or(HlrError::Defect {
        reason: "a view's axes give no frame",
    })?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward)
        .map_err(|error| HlrError::Curve { face, error })?;
    Ok(vec![Candidate {
        curve: SilhouetteCurve::Circle(circle),
        range: whole_turn()?,
        closed: true,
        splitter: Splitter::Plane(frame),
    }])
}

/// `[0, 2π]`.
pub(crate) fn whole_turn() -> Result<Extent1d, HlrError> {
    span(0.0, TAU)
}

/// `[a, b]`, for `a <= b` finite.
pub(crate) fn span(a: f64, b: f64) -> Result<Extent1d, HlrError> {
    Extent1d::new(a, b).ok_or(HlrError::Defect {
        reason: "a silhouette's span is not ordered and finite",
    })
}

/// Whether `p`, whose foot on `surface` is `foot` at `uv`, lies past an end of the
/// surface's domain rather than off its face: the foot sits on a bounded direction's end
/// (the inversion holds it there) and `p` is off it more along the surface than across it.
/// Its perpendicular foot then lies past the end, outside every face on the surface, however
/// near (FIX-main, 11-30: once the face's uv box stopped at the domain's end, a point a
/// rounding past a rim had its foot held on the rim and was kept).
fn past_an_end(surface: &Surface, uv: scx_num::vector2d::Point2, foot: Point3, p: Point3) -> bool {
    let d = surface.domain();
    let on_end = |dir: ParamDomain, x: f64| match dir {
        ParamDomain::Bounded(e) => x <= e.min() || x >= e.max(),
        _ => false,
    };
    if !(on_end(d.u, uv.x) || on_end(d.v, uv.y)) {
        return false;
    }
    let off = p - foot;
    let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
        return false;
    };
    let across = off.dot(n.as_vec());
    2.0 * across * across < off.dot(off)
}

/// The kept spans of an open curve over `range`, cut at `splits`; `None` when one cannot be
/// classified.
fn open_pieces(
    range: Extent1d,
    mut splits: Vec<f64>,
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<Vec<Extent1d>>, HlrError> {
    let (lo, hi) = (range.min(), range.max());
    let eps = ROUNDING * lo.abs().max(hi.abs());
    splits.retain(|&s| lo + eps < s && s < hi - eps);
    let mut cuts = Vec::with_capacity(splits.len() + 2);
    cuts.push(lo);
    cuts.extend(settled(splits, eps));
    cuts.push(hi);
    kept(&cuts, keep)
}

/// `cuts` in increasing order, each within `eps` of the one before dropped: they are the
/// same crossing rounded twice (every ruling of a cone meets the splitting plane at the
/// apex, which also ends the generator), and the sliver between them is no piece.
fn settled(mut cuts: Vec<f64>, eps: f64) -> Vec<f64> {
    cuts.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::with_capacity(cuts.len());
    for c in cuts {
        if out.last().is_none_or(|&l| c > l + eps) {
            out.push(c);
        }
    }
    out
}

/// The kept spans of a closed curve of period `2π`, cut at `splits`; `None` when one cannot
/// be classified.
fn closed_pieces(
    splits: Vec<f64>,
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<Vec<Extent1d>>, HlrError> {
    let mut cuts = settled(
        splits.into_iter().map(|s| s.rem_euclid(TAU)).collect(),
        ROUNDING * TAU,
    );
    // The last and the first may be one crossing either side of `2π`.
    if let (Some(&first), Some(&last)) = (cuts.first(), cuts.last())
        && cuts.len() > 1
        && first + TAU <= last + ROUNDING * TAU
    {
        cuts.pop();
    }
    let Some(&first) = cuts.first() else {
        return Ok(match probe(0.0, TAU, keep)? {
            None => None,
            Some(true) => Some(vec![whole_turn()?]),
            Some(false) => Some(Vec::new()),
        });
    };
    cuts.push(first + TAU);
    let Some(mut pieces) = kept(&cuts, keep)? else {
        return Ok(None);
    };
    let end = first + TAU;
    if let [only] = pieces.as_slice()
        && only.min() == first
        && only.max() == end
    {
        return Ok(Some(vec![whole_turn()?]));
    }
    if pieces.len() > 1
        && pieces.first().is_some_and(|p| p.min() == first)
        && pieces.last().is_some_and(|p| p.max() == end)
    {
        let head = pieces.remove(0);
        if let Some(last) = pieces.last_mut() {
            *last = span(last.min(), head.max() + TAU)?;
        }
    }
    Ok(Some(pieces))
}

/// Whether the span `[a, b]`, which no cut divides, is kept: `keep` at its midpoint, and where
/// that cannot tell (a point level with a vertex of the face's boundary in uv), at its quarter
/// points, then its eighths, to six levels as for a ray's probes (63 points). `None` when none
/// can be told. The first probe is the midpoint, so what was decided there is unchanged.
fn probe(
    a: f64,
    b: f64,
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<bool>, HlrError> {
    for level in 1..=6u32 {
        let n = 1u32 << level;
        for k in (1..n).step_by(2) {
            let at = if n == 2 {
                0.5 * (a + b)
            } else {
                a + (b - a) * f64::from(k) / f64::from(n)
            };
            if let Some(verdict) = keep(at)? {
                return Ok(Some(verdict));
            }
        }
    }
    Ok(None)
}

/// The spans between consecutive `cuts` whose midpoints `keep` keeps, adjacent ones merged.
fn kept(
    cuts: &[f64],
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<Vec<Extent1d>>, HlrError> {
    let mut out: Vec<Extent1d> = Vec::new();
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        if b <= a {
            continue;
        }
        match probe(a, b, keep)? {
            None => return Ok(None),
            Some(false) => {}
            Some(true) => match out.last_mut() {
                Some(last) if last.max() == a => *last = span(last.min(), b)?,
                _ => out.push(span(a, b)?),
            },
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// An overlap's parameter on a closed edge is brought into the edge's interval by whole
    /// periods; one inside it, or on an edge that is not closed, is left as it is.
    #[test]
    fn a_closed_edges_parameter_is_brought_into_its_interval() {
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap());
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let rim = |curve| Rim {
            edge: EdgeId::from_raw(0),
            curve,
            interval: Extent1d::new(1.0, 1.0 + TAU).unwrap(),
            near: 1e-9,
        };
        let (c, l) = (rim(&circle), rim(&line));
        assert_eq!(into_interval(&c, 2.0), 2.0);
        assert!((into_interval(&c, 2.0 + TAU) - 2.0).abs() < 1e-15);
        assert!((into_interval(&c, 0.5) - (0.5 + TAU)).abs() < 1e-15);
        assert_eq!(into_interval(&l, 0.5), 0.5);
        assert_eq!(into_interval(&l, 2.0 + TAU), 2.0 + TAU);
    }
}
