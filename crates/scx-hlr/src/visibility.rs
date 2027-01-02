// Written for solidcorex. Apache-2.0.
//! Which parts of a scene's edges and silhouettes are seen (research 74 §5.3, task HL2,
//! §37).
//!
//! The method, in three steps:
//!
//! 1. **Every place a curve's visibility can change is a cut.** A curve's visibility changes
//!    only where its image crosses the image of an outline (a drawn edge or a silhouette:
//!    an occluder's outline is made of these) or where it passes through a face of another
//!    body. The first are found by [`scx_planar::crossings`] on the exact images (lines and
//!    conic arcs), certified complete; the second by `scx_surface::intersect_curve`, which is
//!    complete for analytic curves and surfaces. An extra cut changes nothing; only a missed
//!    one could, and none is missed.
//! 2. **One classification per span.** Between cuts the visibility is constant, so any
//!    point inside a span decides it: a ray from the point towards the eye, against every
//!    face whose image box holds the point and that lies nearer the eye. The faces are taken
//!    in turn, each against the spans whose points its box holds (a 2-D tree over the
//!    points), so one face's set-up serves every span behind it. A face hides the point when
//!    the ray meets its closure beyond the coincidence distance; the nearest such face is
//!    named.
//! 3. **What cannot be decided is named.** A span is [`Visibility::Uncertain`] only when the
//!    budget ran out before it was classified. A span whose cuts or rays wait on step 5
//!    (a NURBS face, an outline not found) is [`Visibility::Pending`] with
//!    the reason.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_algo::box_tree::BoxTree;
use scx_brep::op::{Cx, Event};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::invert::Inversion;
use scx_num::line::distance_to_segment_2d;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{CrossError, Curve2, crossings};
use scx_surface::{
    Contact, CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve, read_as,
};

mod cover;
mod edge_on;

use crate::clip::Omissions;
use crate::error::HlrError;
use crate::outline::{Faces, net_owed};
use crate::project::{Drawn, Lens, NoImage, Piece, chorded, finer, flush, hull, meet, segment_gap};
use crate::scene::Scene;
use crate::silhouette::{OnFace, SilhouetteCurve, Undecided, Unsupported, of_body_omitting, rims};
use crate::tolerance::{ROUNDING, Tolerances};
use crate::view::View;

/// A scene's hidden-line drawing under a view.
#[derive(Debug, Clone, PartialEq)]
pub struct Drawing {
    /// Every drawn curve, body by body in the scene's order, each body's edges in id order
    /// and then its silhouettes in face order.
    pub lines: Vec<DrawnLine>,
    /// The faces whose silhouettes are not found, by body: what they hide is not known, and
    /// the spans they may hide are [`Pending::Outline`].
    pub unsupported: Vec<(usize, Unsupported)>,
    /// The budget's exhaustion, when it ran out while spans were classified (the spans not
    /// yet classified are [`Visibility::Uncertain`]) or covered (the spans not yet covered
    /// are [`Cover::Drawn`]).
    pub exhausted: Option<Exhausted>,
    /// The proofs the drawing owes: [`Owed::SplineChords`] when a spline was drawn as chords,
    /// [`Owed::TorusChords`] when a torus's contour was, [`Owed::OffsetFit`] when a face was read
    /// through a net that states an estimate.
    pub owed: Vec<Owed>,
}

/// One drawn curve, cut into spans.
#[derive(Debug, Clone, PartialEq)]
pub struct DrawnLine {
    /// The body's position in the scene.
    pub body: usize,
    /// What the curve is.
    pub source: Source,
    /// The spans in increasing parameter order, adjacent spans of one visibility and one
    /// [`Cover`] merged.
    pub spans: Vec<Span>,
}

/// What a drawn curve is.
#[derive(Debug, Clone, PartialEq)]
pub enum Source {
    /// An edge of the body (its own curve and parameter).
    Edge(EdgeId),
    /// A silhouette of a face, in the body's coordinates (a silhouette held by several faces
    /// of one surface is drawn once, under the first).
    Silhouette {
        /// The face.
        face: FaceId,
        /// The curve.
        curve: SilhouetteCurve,
    },
}

/// A stretch of a drawn curve with one visibility.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Span {
    /// The curve's parameters.
    pub t: Extent1d,
    /// Whether it is seen.
    pub visibility: Visibility,
    /// Whether it is drawn, or lies on another span that is ([`Cover`]).
    pub cover: Cover,
}

/// Whether a span is drawn, or lies on another curve's (or its own curve's) span that draws
/// the same place: a renderer draws [`Cover::Drawn`] spans only. The pin's `Piece::covered`
/// (#27342 for a circle seen edge-on, which folds onto itself).
///
/// A span is covered only as a whole, and only when every point of its image is proved
/// within the drawing's coincidence of the images of spans that cover it (the scene's
/// finest zone: the distance at which two images' crossings are one meet, as the cuts take
/// it). Which spans cover which is the pin's `cover`: a seen span covers a hidden, uncertain
/// or waiting one; a seen span covers a seen one of a later curve; a hidden span covers a
/// hidden one of a later curve, or a later hidden span of its own curve (the way back of a
/// circle seen edge-on). Uncertain and waiting spans cover nothing. A span partly covered,
/// or left when the budget ran out, is drawn: it may be drawn twice, never left out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Cover {
    /// Drawn.
    Drawn,
    /// Not drawn: it lies on spans that are, the first of them on this line of the
    /// drawing ([`Drawing::lines`]).
    Under {
        /// The line, by its place in [`Drawing::lines`].
        line: usize,
    },
}

/// Whether a span is seen.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Visibility {
    /// No face lies between the span and the eye.
    Visible,
    /// This face (of the body at this position in the scene) lies between the span and the
    /// eye, the nearest such face found.
    Hidden {
        /// The occluder's body.
        body: usize,
        /// The occluder.
        face: FaceId,
    },
    /// The span could not be classified: the budget ran out first, or the ray from its point
    /// toward the eye only grazes a face (the pin's grazing root: a plane or spline square
    /// to the sight, a quadric's double root, a torus touched without a crossing), which
    /// decides nothing, and no face hides it for certain.
    Uncertain,
    /// The span's visibility waits on what is named.
    Pending(Pending),
}

/// What a span's visibility waits on.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Pending {
    /// The curve itself has no exact image here: a NURBS curve, or a parabola or hyperbola
    /// seen edge-on (step 5's planar widening).
    Curve,
    /// The silhouette's part on its face is not decided (research 74 HL1).
    Silhouette(Undecided),
    /// The crossings of the span's image with another curve's could not be settled.
    Crossing(CrossError),
    /// Whether the curve passes through this face waits on step 5 (a NURBS face or a NURBS
    /// boundary edge).
    Piercing {
        /// The face's body.
        body: usize,
        /// The face.
        face: FaceId,
    },
    /// Whether this face hides the span waits on step 5: a ray against a NURBS face.
    Occluder {
        /// The face's body.
        body: usize,
        /// The face.
        face: FaceId,
    },
    /// This face's outline is not known exactly (a freeform face, a
    /// silhouette not decided, a NURBS or other pending edge), and its image may cross the
    /// span's: the span may not be one visibility.
    Outline {
        /// The face's body (or the edge's).
        body: usize,
        /// The face (or a face of the edge).
        face: FaceId,
    },
    /// No point of the span tried could be placed inside or outside this face
    /// (`Face::contains_uv` could not tell, or the face has no normal there).
    Unplaced {
        /// The face's body.
        body: usize,
        /// The face.
        face: FaceId,
    },
}

/// How many points of a span are tried before it is [`Pending::Unplaced`]: the midpoint,
/// then the quarter points, then the eighths, to six levels. Each point decides the whole
/// span, so a second point is only ever needed when `Face::contains_uv` cannot tell, which
/// happens within a few roundings of a boundary; a span on which 63 points spread over it
/// all fall there lies along that boundary.
const PROBES: u32 = 63;

/// The point of a crossing inside a meet's brackets `a` (on the image `ca`) and `b` (on
/// `cb`): the pin's Newton refinement of a crossing on the exact projected curves (solidcore
/// hlr `refine`), started from the brackets' middles. The meet's certificate already holds
/// the crossing inside both brackets (each up to the scene's resolution wide); the
/// refinement only places it inside them, as the pin places its cuts, rather than at their
/// middles. Kept when it converges inside both brackets; else the middles, as before (the
/// pin keeps its linear estimate when the curves are tangent or the iteration leaves them).
/// An image that is no line or conic arc, or a bracket that is one parameter, is not
/// refined.
fn refined_meet(ca: &Curve2, a: [f64; 2], cb: &Curve2, b: [f64; 2]) -> (f64, f64) {
    let middle = (0.5 * (a[0] + a[1]), 0.5 * (b[0] + b[1]));
    if a[0] >= a[1] && b[0] >= b[1] {
        return middle;
    }
    let (mut s, mut t) = middle;
    // the pin's iteration count and its stopping and singular tests
    for _ in 0..30 {
        let (Some((p, dp)), Some((q, dq))) = (image_jet(ca, s), image_jet(cb, t)) else {
            return middle;
        };
        let f = [p[0] - q[0], p[1] - q[1]];
        // [dp, -dq] [ds, dt]^T = -f
        let det = dp[0] * (-dq[1]) - (-dq[0]) * dp[1];
        if det.abs()
            <= 1e-14 * (1.0 + dp[0].abs() + dp[1].abs()) * (1.0 + dq[0].abs() + dq[1].abs())
        {
            return middle;
        }
        let ds = (-f[0] * (-dq[1]) - (-dq[0]) * (-f[1])) / det;
        let dt = (dp[0] * (-f[1]) - (-f[0]) * dp[1]) / det;
        s += ds;
        t += dt;
        if ds.abs() + dt.abs() <= 1e-15 * (1.0 + s.abs() + t.abs()) {
            break;
        }
    }
    let inside = |x: f64, r: [f64; 2]| x.is_finite() && x >= r[0] && x <= r[1];
    if inside(s, a) && inside(t, b) {
        (s, t)
    } else {
        middle
    }
}

/// The point at `s` of an image that is a line or a conic arc (a rational quadratic
/// Bézier), and its derivative there, as `[x, y]`; `None` for any other image.
fn image_jet(c: &Curve2, s: f64) -> Option<([f64; 2], [f64; 2])> {
    match *c {
        Curve2::Line { start, end } => Some((
            [
                start.x + s * (end.x - start.x),
                start.y + s * (end.y - start.y),
            ],
            [end.x - start.x, end.y - start.y],
        )),
        Curve2::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let r = 1.0 - s;
            let (b0, b1, b2) = (r * r, 2.0 * s * r * weight, s * s);
            let (d0, d1, d2) = (-2.0 * r, 2.0 * weight * (1.0 - 2.0 * s), 2.0 * s);
            let w = b0 + b1 + b2;
            let dw = d0 + d1 + d2;
            if w.is_nan() || w <= 0.0 {
                return None;
            }
            let n = [
                b0 * start.x + b1 * apex.x + b2 * end.x,
                b0 * start.y + b1 * apex.y + b2 * end.y,
            ];
            let dn = [
                d0 * start.x + d1 * apex.x + d2 * end.x,
                d0 * start.y + d1 * apex.y + d2 * end.y,
            ];
            let p = [n[0] / w, n[1] / w];
            Some((p, [(dn[0] - p[0] * dw) / w, (dn[1] - p[1] * dw) / w]))
        }
        _ => None,
    }
}

/// Whether an edge with a curve between the faces `around` (one per use) is drawn: all but
/// the edges between faces of one surface (seams among them). Faces of one plane are the
/// exception: an edge between them (an authored split of a flat face) is drawn, as the pin
/// draws it (solidcore hlr's edge kinds: two planes are never one analytic surface there, so
/// the edge is a tangent edge, not a seam; the caller's tangent-edge rule decides whether it
/// shows).
pub(crate) fn drawn_between(around: &[Face<'_>]) -> bool {
    match around {
        [first, rest @ ..]
            if !rest.is_empty() && rest.iter().all(|f| f.surface() == first.surface()) =>
        {
            matches!(first.surface(), Surface::Plane(_))
                && rest.iter().any(|f| f.id() != first.id())
        }
        _ => true,
    }
}

/// Whether `edge` is a face's own seam (both its uses on one face) along which the face
/// meets itself at an angle, as a closed spline wall whose profile starts at a corner: the
/// pin's `seam_is_a_crease` (`hlr.rs`, #31051). Such a seam is drawn as the same corner
/// between two faces would be. At a quarter, the middle and three quarters of the edge, the
/// two uses' points and the surface's normals there, one-sided into the domain at its ends: a
/// crease when at one of them they are 1e-4 rad or more apart (the pin's constant; one-sided
/// normals on a curved wall tilt by about 2e-6 rad, and no drawing shows 0.006 degrees as a
/// corner) or opposed. Anything that does not evaluate says it is not.
pub(crate) fn seam_is_a_crease(edge: scx_brep::Edge<'_>) -> bool {
    let mut uses = edge.uses();
    let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
        return false;
    };
    let face = a.face();
    if face.id() != b.face().id() {
        return false;
    }
    let (
        scx_brep::UseGeom::Pcurve {
            curve: ca,
            interval,
        },
        scx_brep::UseGeom::Pcurve { curve: cb, .. },
    ) = (a.geom(), b.geom())
    else {
        return false;
    };
    let surface = face.surface();
    // the one-sided normals' sides: the two uses lie a period (or the domain's length) apart
    // across the seam, so each takes the side toward the other, into the face: the higher
    // coordinate from below, the lower from above (a periodic domain says nothing about which
    // end a use is at, so the side is read from the uses, not the domain)
    let sides = |pa: Point2, pb: Point2| {
        // along a coordinate the uses share, either side (from above)
        let one = |a: f64, b: f64| {
            use scx_nurbs::Approach::{Above, Below};
            if (a - b).abs() <= 1e-9 * (1.0 + a.abs() + b.abs()) {
                (Above, Above)
            } else if a > b {
                (Below, Above)
            } else {
                (Above, Below)
            }
        };
        let (ua, ub) = one(pa.x, pb.x);
        let (va, vb) = one(pa.y, pb.y);
        ([ua, va], [ub, vb])
    };
    [0.25, 0.5, 0.75].into_iter().any(|k| {
        let t = interval.min() + interval.length() * k;
        let (pa, pb) = (ca.point(t), cb.point(t));
        let (sa, sb) = sides(pa, pb);
        match (surface.normal(pa, sa), surface.normal(pb, sb)) {
            (Some(x), Some(y)) => {
                let (x, y) = (x.as_vec(), y.as_vec());
                x.cross(y).length() >= 1e-4 || x.dot(y) < 0.0
            }
            _ => false,
        }
    })
}

impl Scene<'_> {
    /// The scene's hidden-line drawing under `view`: every edge (but seams and the edges
    /// between faces of one surface) and every silhouette, cut where its visibility can
    /// change, each span classified once.
    ///
    /// Emits the phases `"hlr.silhouettes"`, `"hlr.cuts"` and `"hlr.visibility"`. Charges
    /// the budget for the silhouettes (as [`crate::silhouettes`]), for each crossing and
    /// piercing search, and one unit for each ray besides what its intersection charges.
    ///
    /// # Errors
    ///
    /// [`HlrError::Stopped`]; [`HlrError::Exhausted`] when the budget runs out before the
    /// first span is classified (finding the cuts: nothing is decided yet); a surface or
    /// curve's refusal as [`crate::silhouettes`]; [`HlrError::BadPlacement`] when the view
    /// cannot be carried into a body's frame.
    pub fn hidden_lines(&self, view: &View, cx: &mut Cx<'_>) -> Result<Drawing, HlrError> {
        self.hidden_lines_without(view, &Omissions::default(), cx)
    }

    /// [`Scene::hidden_lines`] with `omissions` left out of the drawing: whole edges, parts of
    /// straight edges, and parts of straight silhouettes ([`Omissions`]).
    ///
    /// # Errors
    ///
    /// Those of [`Scene::hidden_lines`]; [`HlrError::NotALineEdge`] for a restricted edge that
    /// is no line.
    pub fn hidden_lines_without(
        &self,
        view: &View,
        omissions: &Omissions,
        cx: &mut Cx<'_>,
    ) -> Result<Drawing, HlrError> {
        let mut budget = cx.budget();
        let stop = cx.stop;
        let origin = self.centre().unwrap_or(Point3::new(0.0, 0.0, 0.0));
        let mut lenses = Vec::with_capacity(self.bodies().len());
        for (i, (_, frame)) in self.bodies().iter().enumerate() {
            lenses.push(Lens::new(view, *frame, origin).ok_or(HlrError::BadPlacement { body: i })?);
        }
        let reach = self
            .bounds()
            .map_or(0.0, |b| b.max_distance_to_point(Point3::new(0.0, 0.0, 0.0)));
        let mut work = Work {
            bodies: self.bodies().iter().map(|(b, _)| *b).collect(),
            lenses,
            reach,
            chord: CHORD
                * self
                    .bounds()
                    .map_or(1.0, |b| b.size().length().max(1e-6))
                    .max(1.0),
            res: finest(self.bodies()),
            items: Vec::new(),
            outlines: Vec::new(),
            unsupported: Vec::new(),
            omissions,
            proofs: cx.settings.proofs,
            budget: &mut budget,
            stop,
        };
        cx.trace.event(Event::Phase("hlr.silhouettes"));
        work.gather()?;
        cx.trace.event(Event::Phase("hlr.cuts"));
        work.image_cuts()?;
        work.shadow_cuts()?;
        work.piercings()?;
        cx.trace.event(Event::Phase("hlr.visibility"));
        let (spans, mut exhausted) = work.classify(cx)?;
        cx.trace.event(Event::Phase("hlr.cover"));
        let spans = work.fold_cuts(spans);
        let (covers, ran_out) = work.cover(&spans)?;
        if exhausted.is_none() {
            exhausted = ran_out;
        }
        // what the chords drawn owe: a spline's (or an edge-on conic's) and a torus contour's
        let chorded = |torus: bool| {
            work.items.iter().any(|i| {
                matches!(i.curve, Some(Drawn::Torus(_))) == torus
                    && i.pieces.iter().any(|p| p.sag > 0.0)
            })
        };
        let owed: Vec<Owed> = [(false, Owed::SplineChords), (true, Owed::TorusChords)]
            .into_iter()
            .filter(|&(torus, _)| chorded(torus))
            .map(|(_, o)| o)
            .collect();
        for &o in &owed {
            cx.scratch.owe(o, None);
        }
        let net = work.bodies.iter().find_map(|b| net_owed(b, cx));
        let mut drawing = work.drawing(spans, &covers, exhausted);
        drawing.owed.extend(owed);
        drawing.owed.extend(net);
        Ok(drawing)
    }
}

/// A spline's chord target as a fraction of the scene's size (the pin's `screen_samples`,
/// `1e-7 * scale`).
const CHORD: f64 = 1e-7;

/// The finer chords a chord is cut into where it misses another but the curves may not (the
/// pin's `sub(track, i, 16)`).
const SUB_CHORDS: usize = 16;

/// A curve's pieces by their control points and weights ([`groups`]).
type Ends = Vec<([Point2; 3], f64)>;

/// A group bucket: the piece count and three ends rounded ([`groups`]).
type Bucket = (usize, [[i64; 2]; 3]);

/// Each curve's group, for curves whose images are `pieces`: the first curve whose image it
/// lies on end to end, piece for piece (PF1857, the pin's grouping in `hlr.rs`
/// `crossings_past`, #26050). Curves that lie on each other (one turn of a thread and the
/// next seen along the axis, aligned holes seen along theirs, a plate's top and bottom
/// outlines from above) cross nowhere in particular: their pieces lie on each other, which
/// is no crossing, or touch where both go on together, which is none either, and a curve is
/// cut at its own ends anyway. So the curves of one group are never crossed with each other,
/// only with the other curves, each for itself: K curves on each other cost K times one
/// curve's searches, not K^2.
///
/// The test is on the images themselves, not on samples of them. A group's curves have the
/// same number of pieces, each a chord of a curve with a sag, a single straight piece, or a
/// conic arc (straight pieces of an exact curve that touch are crossings, as the pin keeps
/// them), and each piece's control points lie within half the zone `pad` of the first
/// curve's, its weight the same: every point of one is then a combination of its control
/// points with the same coefficients as the other's, so within `pad / 2` of it, and any two
/// curves of a group are within `pad`, the distance at which crossings are one meet.
/// `scale` is the scene's size, for the buckets only.
fn groups(pieces: &[&[Piece]], pad: f64, scale: f64) -> Vec<usize> {
    let near = 0.5 * pad;
    let ends = |ps: &[Piece]| -> Option<Ends> {
        let single = ps.len() == 1;
        ps.iter()
            .map(|p| match &p.image {
                Curve2::Line { start, end } if single || p.sag > 0.0 => {
                    Some(([*start, *start, *end], 1.0))
                }
                Curve2::Conic {
                    start,
                    apex,
                    end,
                    weight,
                } => Some(([*start, *apex, *end], *weight)),
                _ => None,
            })
            .collect()
    };
    #[allow(clippy::float_cmp)]
    // the same weight, bit for bit: the bound needs the same coefficients
    let on = |a: &Ends, b: &Ends| {
        a.len() == b.len()
            && a.iter().zip(b).all(|((p, w), (q, v))| {
                w == v && p.iter().zip(q).all(|(x, y)| x.distance(*y) <= near)
            })
    };
    // Buckets by the piece count and three ends rounded to the pin's quantum (1e-6 of the
    // scene's size): curves on each other fall in one bucket but for the few astride a
    // bucket's edge, which are then crossed as before. Only an index: `on` decides.
    let quantum = 1e-6 * scale.max(f64::MIN_POSITIVE);
    let cell = |p: Point2| {
        #[allow(clippy::cast_possible_truncation)] // a bucket index: any rounding will do
        let q = |v: f64| (v / quantum).round() as i64;
        [q(p.x), q(p.y)]
    };
    let mut firsts: BTreeMap<Bucket, Vec<(usize, Ends)>> = BTreeMap::new();
    let mut group: Vec<usize> = (0..pieces.len()).collect();
    for (n, ps) in pieces.iter().enumerate() {
        let Some(e) = ends(ps) else { continue };
        let (Some(first), Some(mid), Some(last)) = (e.first(), e.get(e.len() / 2), e.last()) else {
            continue;
        };
        let key = (e.len(), [cell(first.0[0]), cell(mid.0[0]), cell(last.0[2])]);
        let list = firsts.entry(key).or_default();
        match list.iter().find(|(_, r)| on(r, &e)) {
            Some((r, _)) => {
                if let Some(g) = group.get_mut(n) {
                    *g = *r;
                }
            }
            None => list.push((n, e)),
        }
    }
    group
}

/// Whether two straight pieces lie on each other end to end, within `pad` (the pin's
/// `coincide` in `crossings_past`): chords of two curves on each other cross only within that,
/// everywhere and nowhere in particular; visibility changes where such a run starts or ends,
/// which pieces that only partly overlap find. Chords merely within each other's sag are not
/// skipped: the curves between them can still cross.
fn coincide(a: &Piece, b: &Piece, pad: f64) -> bool {
    let (&Curve2::Line { start: a0, end: a1 }, &Curve2::Line { start: b0, end: b1 }) =
        (&a.image, &b.image)
    else {
        return false;
    };
    distance_to_segment_2d(a0, b0, b1) <= pad
        && distance_to_segment_2d(a1, b0, b1) <= pad
        && distance_to_segment_2d(b0, a0, a1) <= pad
        && distance_to_segment_2d(b1, a0, a1) <= pad
}

/// More crossings than this between two curves are collapsed to the outermost when the
/// curves stay together (the pin's 8, `crossings_past`).
const OUTERMOST: usize = 8;

/// A crossing of two curves `i` and `j` found by [`Work::image_cuts`], before
/// [`Work::outermost`] keeps it or not.
#[derive(Debug, Clone, Copy)]
struct Crossed {
    /// `i`'s parameter there, which orders the crossings.
    ti: f64,
    /// The pieces of `i` and `j` it lies on.
    ki: usize,
    kj: usize,
    /// Where on the screen (a point of `i`'s piece), when it is known.
    at: Option<Point2>,
    /// Its parameter on `i`'s piece, when that is known.
    si: Option<f64>,
    /// The cuts of `i` and `j`, when they are not cut there already.
    ca: Option<f64>,
    cb: Option<f64>,
}

/// The crossings of curves `ia` and `ib` where the meets and overlaps `found` of their pieces
/// `pa` and `pb` say. The pieces are those at `place` in their curves, whole ones or finer
/// chords of them (`whole`). A meet of whole pieces at ends both share is left out when the
/// curves lie on each other on both sides of it (the pin's `shared_point`): two curves on each
/// other touch at every chord end they share, and only where such a run starts or ends does one
/// side differ.
fn crossed_at(
    (ia, ib): (&Item, &Item),
    (pa, pb): (&Piece, &Piece),
    place: (usize, usize),
    whole: bool,
    found: &scx_planar::Crossings,
    pad: f64,
) -> Vec<Crossed> {
    let (ma, mb) = (pa.map, pb.map);
    let (ki, kj) = place;
    let mut out = Vec::new();
    for m in &found.meets {
        if whole && pa.sag + pb.sag > 0.0 && shared_point(&ia.pieces, ki, &ib.pieces, kj, m, pad) {
            continue;
        }
        // a chord stands for its spline only within its sag: refined on exact images only
        let (sa, sb) = if pa.sag + pb.sag > 0.0 {
            (0.5 * (m.a[0] + m.a[1]), 0.5 * (m.b[0] + m.b[1]))
        } else {
            refined_meet(&pa.image, m.a, &pb.image, m.b)
        };
        let ta = ma.t(sa);
        out.push(Crossed {
            ti: ta,
            ki,
            kj,
            at: Some(m.at),
            si: whole.then(|| 0.5 * (m.a[0] + m.a[1])),
            ca: (!ia.holds_exact(ma.t(m.a[0]), ma.t(m.a[1]), pad)).then_some(ta),
            cb: (!ib.holds_exact(mb.t(m.b[0]), mb.t(m.b[1]), pad)).then(|| mb.t(sb)),
        });
    }
    for o in &found.overlaps {
        for e in 0..2 {
            let (Some(&sa), Some(&sb)) = (o.a.get(e), o.b.get(e)) else {
                continue;
            };
            out.push(Crossed {
                ti: ma.t(sa),
                ki,
                kj,
                at: match pa.image {
                    Curve2::Line { start, end } => Some(start.lerp(end, sa)),
                    _ => None,
                },
                si: whole.then_some(sa),
                ca: Some(ma.t(sa)),
                cb: Some(mb.t(sb)),
            });
        }
    }
    out
}

/// Whether curves `a` and `b` (by their pieces) stay within `reach` of each other between
/// each two crossings of `list` in turn, `list` in `a`'s order ([`Work::outermost`]): every
/// point of `a` from one to the next within `reach` of `b`'s pieces between the two
/// crossings' own and one either side. A conic arc is taken as its chords, each with how far
/// the arc may lie from it ([`sub_chords`]); a piece that is neither a chord nor a conic arc,
/// or a crossing whose place is not known, is not together.
fn together(list: &[Crossed], a: &[Piece], b: &[Piece], reach: f64) -> bool {
    for w in list.windows(2) {
        let (Some(x), Some(y)) = (w.first(), w.get(1)) else {
            return false;
        };
        // `a` from `x` to `y`, which lie on its pieces `x.ki` and `y.ki`: segments, each
        // with how far `a` may lie from it. The pieces run with the parameter or against
        // it, as the curve's pieces were made.
        let (k0, k1) = (x.ki, y.ki);
        let up = k0 <= k1;
        let mut path: Vec<(Point2, Point2, f64)> = Vec::new();
        let mut k = k0;
        loop {
            match a.get(k).map(|p| &p.image) {
                Some(&Curve2::Line { start, end }) => {
                    let (first, last) = if up { (start, end) } else { (end, start) };
                    let from = if k == k0 { x.at } else { Some(first) };
                    let to = if k == k1 { y.at } else { Some(last) };
                    let (Some(from), Some(to)) = (from, to) else {
                        return false;
                    };
                    path.push((from, to, 0.0));
                }
                Some(&Curve2::Conic {
                    start,
                    apex,
                    end,
                    weight,
                }) => {
                    let (first, last) = if up { (0.0, 1.0) } else { (1.0, 0.0) };
                    let s0 = if k == k0 { x.si } else { Some(first) };
                    let s1 = if k == k1 { y.si } else { Some(last) };
                    let (Some(s0), Some(s1)) = (s0, s1) else {
                        return false;
                    };
                    let Some((p0, p1, p2, w)) =
                        conic_part([start, apex, end], weight, s0.min(s1), s0.max(s1))
                    else {
                        return false;
                    };
                    let mut parts = Vec::new();
                    sub_chords(p0, p1, p2, w, reach, &EVERYWHERE, 0, &mut parts);
                    if parts.is_empty() {
                        return false;
                    }
                    path.extend(parts.into_iter().map(|(p, q, r)| (p, q, reach - r)));
                }
                _ => return false,
            }
            if k == k1 {
                break;
            }
            k = if up { k + 1 } else { k - 1 };
        }
        let (l0, l1) = (
            x.kj.min(y.kj).saturating_sub(1),
            x.kj.max(y.kj).saturating_add(2),
        );
        let mut others = Vec::new();
        for l in l0..l1.min(b.len()) {
            match b.get(l).map(|p| &p.image) {
                Some(&Curve2::Line { start, end }) => others.push((start, end, reach)),
                Some(&Curve2::Conic {
                    start,
                    apex,
                    end,
                    weight,
                }) => sub_chords(start, apex, end, weight, reach, &EVERYWHERE, 0, &mut others),
                _ => {}
            }
        }
        let held = path.iter().all(|&(p, q, off)| covered(p, q, &others, off));
        if !held {
            return false;
        }
    }
    true
}

/// A box holding every point.
const EVERYWHERE: [f64; 4] = [
    f64::NEG_INFINITY,
    f64::NEG_INFINITY,
    f64::INFINITY,
    f64::INFINITY,
];

/// Whether the chord `a` (a piece of a curve drawn as chords) lies wholly within `pad` of the
/// exact conic arc `b`: such a pair is not crossed, as two chords that lie on each other
/// are not ([`coincide`]), for the same reason: the curves cross only within the zone,
/// everywhere and nowhere in particular, and visibility changes where such a run starts or
/// ends, which chords that only partly lie on the arc find. Decided exactly: the arc's
/// chords near `a`, each with how far the arc may lie from it ([`sub_chords`]), must hold
/// every point of `a` ([`covered`]).
fn chord_on_conic(a: &Piece, b: &Piece, pad: f64) -> bool {
    let (
        &Curve2::Line { start: a0, end: a1 },
        &Curve2::Conic {
            start,
            apex,
            end,
            weight,
        },
    ) = (&a.image, &b.image)
    else {
        return false;
    };
    if a.sag <= 0.0 {
        return false;
    }
    let around = |p: Point2, q: Point2| {
        [
            p.x.min(q.x) - pad,
            p.y.min(q.y) - pad,
            p.x.max(q.x) + pad,
            p.y.max(q.y) + pad,
        ]
    };
    // the arc lies in its control triangle (weight above zero): an end farther than the
    // zone outside one of the triangle's sides is off the arc, at no halving at all
    if weight > 0.0
        && !(near_triangle(a0, [start, apex, end], pad)
            && near_triangle(a1, [start, apex, end], pad))
    {
        return false;
    }
    let mut parts = Vec::new();
    // each end first, on the arc's chords near it alone: most chords that cross an arc
    // are turned away here at the cost of a few halvings
    for p in [a0, a1] {
        parts.clear();
        sub_chords(start, apex, end, weight, pad, &around(p, p), 0, &mut parts);
        if !covered(p, p, &parts, 0.0) {
            return false;
        }
    }
    parts.clear();
    sub_chords(
        start,
        apex,
        end,
        weight,
        pad,
        &around(a0, a1),
        0,
        &mut parts,
    );
    covered(a0, a1, &parts, 0.0)
}

/// A piece's curve and its place in it.
type Place = (usize, usize);

/// The pairs of pieces of two curves whose boxes meet within `pad`, each pair and the list
/// ascending; not two curves of one group ([`groups`], with its `scale`).
///
/// A box tree over the pieces, joined with itself. It splits where the boxes spread, so the
/// steps follow the pieces and the pairs found however the curves lie on the screen: a curve
/// seen edge on, whose thousands of chords share one x (or one y, or lie along a slope), costs
/// about what it costs in any other view. Two nodes that hold pieces of one group alone are
/// not descended: a curve's own chords, which meet each other at every joint, are left out
/// before the search. Charges one unit a piece for the boxes and the tree, before they are
/// made, and one for each step of the join and each pair.
fn meeting(
    pieces: &[&[Piece]],
    pad: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Place, Place)>, HlrError> {
    stop.check()?;
    let total: usize = pieces.iter().map(|p| p.len()).sum();
    budget.charge(total as u64)?;
    let group = groups(pieces, pad, scale);
    let mut places = Vec::with_capacity(total);
    let mut boxes = Vec::with_capacity(total);
    let mut of = Vec::with_capacity(total);
    for (i, (ps, &g)) in pieces.iter().zip(&group).enumerate() {
        for (k, piece) in ps.iter().enumerate() {
            if let Some(b) = extent(piece.bounds) {
                places.push(((i, k), piece.bounds));
                boxes.push(b);
                of.push(g);
            }
        }
    }
    // twice the zone: the tree's test and `meet`'s round differently, and `meet` decides
    let near = BoxTree::new(&boxes).self_pairs_across_until(&of, 2.0 * pad, || {
        stop.check()?;
        budget.charge(1)?;
        Ok::<(), HlrError>(())
    })?;
    // the pieces are listed in order, so the tree's pairs are in order too
    let mut pairs = Vec::with_capacity(near.len());
    for (a, b) in near {
        let (&(x, a), &(y, b)) = (at(&places, a)?, at(&places, b)?);
        if meet(&a, &b, pad) {
            pairs.push((x, y));
        }
    }
    Ok(pairs)
}

/// The box `b` for a tree of boxes. A side with no bound reaches past every other; one that is
/// no number leaves no box, and meets none ([`meet`]).
fn extent(b: [f64; 4]) -> Option<Extent2d> {
    let [x0, y0, x1, y1] = b.map(|v| v.clamp(-f64::MAX, f64::MAX));
    Extent2d::from_bounds(x0, y0, x1, y1)
}

/// The most times an arc is halved to tell it from a chord ([`chord_near_arc`]).
const ARC_HALVINGS: u32 = 10;

/// Whether the exact conic arc `arc` may come within reach of the chord `chord`: whether a
/// part of it, halved while its box is larger than the chord's, has a control triangle whose
/// box meets the chord's within twice `pad` and the chord's sag. The arc lies in its
/// parts' triangles and the chord's curve in the chord's box, so where none does the two are
/// farther apart than any crossing search looks, and their exact crossing would find nothing.
/// The box of a whole quarter circle holds all of a curve that runs through the inside of
/// the circle. True for any other two pieces. Charges one unit for each halving.
fn chord_near_arc(
    chord: &Piece,
    arc: &Piece,
    pad: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, HlrError> {
    let (
        Curve2::Line { .. },
        &Curve2::Conic {
            start,
            apex,
            end,
            weight,
        },
    ) = (&chord.image, &arc.image)
    else {
        return Ok(true);
    };
    if chord.sag <= 0.0 || weight.is_nan() || weight <= 0.0 {
        return Ok(true);
    }
    let size = |b: &[f64; 4]| (b[2] - b[0]).max(b[3] - b[1]);
    let near = 2.0 * pad + chord.sag;
    let small = size(&chord.bounds) + near;
    let mut parts = vec![([start, apex, end], weight, 0)];
    while let Some(([start, apex, end], w, depth)) = parts.pop() {
        let own = hull([start, apex, end]);
        if !meet(&own, &chord.bounds, near) {
            continue;
        }
        if depth >= ARC_HALVINGS || size(&own) <= small {
            return Ok(true);
        }
        stop.check()?;
        budget.charge(1)?;
        let (mid, left, right, half) = halve(start, apex, end, w);
        parts.push(([mid, right, end], half, depth + 1));
        parts.push(([start, left, mid], half, depth + 1));
    }
    Ok(false)
}

/// The chord of `pieces` across chord `k`'s high or low end, when the two abut.
#[allow(clippy::float_cmp)] // abutting chords share their end parameter exactly
fn across(pieces: &[Piece], k: usize, high: bool) -> Option<&Piece> {
    let p = pieces.get(k)?;
    let n = if high {
        k.checked_add(1)?
    } else {
        k.checked_sub(1)?
    };
    let q = pieces.get(n)?;
    let abut = if high {
        p.t[1] == q.t[0]
    } else {
        q.t[1] == p.t[0]
    };
    abut.then_some(q)
}

/// Whether the meet `m` of chord `k` of `a` and chord `l` of `b` is at an end both chords
/// share, with each chord lying on the other curve's chord across that end (the pin's
/// `shared_point`, its `coincide` within `pad` as [`coincide`] has it).
fn shared_point(
    a: &[Piece],
    k: usize,
    b: &[Piece],
    l: usize,
    m: &scx_planar::Meet,
    pad: f64,
) -> bool {
    // the end (0 or 1) of a chord a bracket lies at, within `pad`
    let end_at = |pieces: &[Piece], k: usize, br: [f64; 2]| -> Option<bool> {
        let p = pieces.get(k)?;
        let Curve2::Line { start, end } = p.image else {
            return None;
        };
        let len = start.distance(end);
        if br[1] * len <= pad {
            Some(false)
        } else if (1.0 - br[0]) * len <= pad {
            Some(true)
        } else {
            None
        }
    };
    let (Some(fa), Some(fb)) = (end_at(a, k, m.a), end_at(b, l, m.b)) else {
        return false;
    };
    let (Some(s), Some(t)) = (a.get(k), b.get(l)) else {
        return false;
    };
    match (across(a, k, fa), across(b, l, fb)) {
        (Some(s2), Some(t2)) => coincide(s, t2, pad) && coincide(s2, t, pad),
        _ => false,
    }
}

/// Chords of the conic arc `start, apex, end` of apex weight `w` (a rational quadratic
/// Bézier), each with the distance `r` less how far its arc may lie from it, added to
/// `out`. An arc lies within `w / (1 + w)` of its apex's height of its chord (the most, at
/// its middle), and every point of the chord within that of the arc (the arc runs from one
/// end of the chord to the other, so it crosses the chord's normal at every point of it):
/// a point within `r` less that of the chord is within `r` of the arc. Halved at its
/// middle until that is at most `r / 8`. Only the parts whose control triangle (which holds
/// the arc, its weights being positive) meets the box `near` are kept.
#[allow(clippy::too_many_arguments)]
fn sub_chords(
    start: Point2,
    apex: Point2,
    end: Point2,
    w: f64,
    r: f64,
    near: &[f64; 4],
    depth: u32,
    out: &mut Vec<(Point2, Point2, f64)>,
) {
    if !meet(&hull([start, apex, end]), near, 0.0) {
        return;
    }
    let height = point_line(apex, start, end);
    let off = w / (1.0 + w) * height;
    if off <= 0.125 * r || depth >= 24 {
        if off < r {
            out.push((start, end, r - off));
        }
        return;
    }
    let (mid, left, right, half) = halve(start, apex, end, w);
    sub_chords(start, left, mid, half, r, near, depth + 1, out);
    sub_chords(mid, right, end, half, r, near, depth + 1, out);
}

/// The conic arc `start, apex, end` of apex weight `w` cut at its middle: that point, the
/// apexes of the first and the second half, and the weight both have.
fn halve(start: Point2, apex: Point2, end: Point2, w: f64) -> (Point2, Point2, Point2, f64) {
    let [start, apex, end] = [start, apex, end].map(Point2::to_vec);
    let mid = (start + apex * (2.0 * w) + end) / (2.0 + 2.0 * w);
    let left = (start + apex * w) / (1.0 + w);
    let right = (apex * w + end) / (1.0 + w);
    let half = (0.5 * (1.0 + w)).sqrt();
    (mid.to_point(), left.to_point(), right.to_point(), half)
}

/// The part `[s0, s1]` of the conic arc `p` (start, apex, end) of apex weight `w`, as one
/// with end weights 1: its blossom at `(s0, s0)`, `(s0, s1)` and `(s1, s1)` in homogeneous
/// form, the new apex's weight `W1 / sqrt(W0 W2)`. `None` if `s0 > s1` or a weight is not
/// positive.
fn conic_part(p: [Point2; 3], w: f64, s0: f64, s1: f64) -> Option<(Point2, Point2, Point2, f64)> {
    if !(0.0..=s1).contains(&s0) || s1 > 1.0 {
        return None;
    }
    let [a, b, c] = p;
    // homogeneous control points
    let h = [(a.to_vec(), 1.0), (b.to_vec() * w, w), (c.to_vec(), 1.0)];
    let blossom = |u: f64, v: f64| {
        let k = [(1.0 - u) * (1.0 - v), (1.0 - u) * v + u * (1.0 - v), u * v];
        h.iter()
            .zip(k)
            .fold((Vec2::new(0.0, 0.0), 0.0), |(q, m), ((x, wx), kk)| {
                (q + *x * kk, m + wx * kk)
            })
    };
    let (q0, w0) = blossom(s0, s0);
    let (q1, w1) = blossom(s0, s1);
    let (q2, w2) = blossom(s1, s1);
    if !(w0 > 0.0 && w1 > 0.0 && w2 > 0.0) {
        return None;
    }
    Some((
        (q0 / w0).to_point(),
        (q1 / w1).to_point(),
        (q2 / w2).to_point(),
        w1 / (w0 * w2).sqrt(),
    ))
}

/// Whether `p` lies within `pad` inside each side of the triangle `t` (so within `pad` of
/// it, or nearer): each side's line moved out by `pad`, with a rounding margin. A triangle
/// with no area keeps every point.
fn near_triangle(p: Point2, t: [Point2; 3], pad: f64) -> bool {
    let [a, b, c] = t;
    let turn = (b - a).cross(c - a);
    if turn == 0.0 {
        return true;
    }
    let scale = [p, a, b, c]
        .iter()
        .fold(0.0_f64, |m, q| m.max(q.x.abs()).max(q.y.abs()));
    let margin = pad + 1e-9 * scale;
    [(a, b), (b, c), (c, a)].iter().all(|&(u, v)| {
        let side = v - u;
        let len = side.dot(side).sqrt();
        // outward distance of `p` past the side (the triangle's inside has the turn's sign)
        len == 0.0 || -turn.signum() * side.cross(p - u) / len <= margin
    })
}

/// The distance of `p` from the line through `a` and `b` (from `a` if they are one point).
fn point_line(p: Point2, a: Point2, b: Point2) -> f64 {
    let (u, v) = (b - a, p - a);
    let len = u.dot(u).sqrt();
    if len > 0.0 {
        (u.x * v.y - u.y * v.x).abs() / len
    } else {
        v.dot(v).sqrt()
    }
}

/// Whether every point of the segment `p q` lies within its distance, less `less`, of one
/// of the segments `others` (each with its own): each one's distance along `p q` is convex, so the
/// points within it are one interval, found in closed form, and the intervals must cover the
/// segment.
fn covered(p: Point2, q: Point2, others: &[(Point2, Point2, f64)], less: f64) -> bool {
    let d = q - p;
    let mut spans: Vec<[f64; 2]> = Vec::new();
    for &(c, e, r) in others {
        let r = r - less;
        if r <= 0.0 {
            continue;
        }
        if let Some(s) = within(p, d, c, e, r) {
            spans.push(s);
        }
    }
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut reached = 0.0_f64;
    for s in spans {
        if s[0] > reached {
            break;
        }
        reached = reached.max(s[1]);
    }
    reached >= 1.0
}

/// The parameters `s` in `[0, 1]` at which `p + s d` lies within `r` of the segment `c e`,
/// an interval (the distance is convex in `s`), or `None` if none do.
fn within(p: Point2, d: Vec2, c: Point2, e: Point2, r: f64) -> Option<[f64; 2]> {
    let f = e - c;
    let ff = f.dot(f);
    let r2 = r * r;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut take = |a: f64, b: f64| {
        let (a, b) = (a.max(0.0), b.min(1.0));
        if a <= b {
            lo = lo.min(a);
            hi = hi.max(b);
        }
    };
    // within `r` of an end point `o`: |p - o + s d|^2 <= r^2, a quadratic in `s`
    let mut disc = |o: Point2| {
        let w = p - o;
        let (qa, qb, qc) = (d.dot(d), w.dot(d), w.dot(w) - r2);
        if qa <= 0.0 {
            if qc <= 0.0 {
                take(0.0, 1.0);
            }
            return;
        }
        let disc = qb * qb - qa * qc;
        if disc >= 0.0 {
            let h = disc.sqrt();
            take((-qb - h) / qa, (-qb + h) / qa);
        }
    };
    disc(c);
    disc(e);
    // within `r` of the inside: the foot falls in the segment, `0 <= u(s) <= 1`, and the
    // signed distance `g(s)` across it is at most `r`; both are linear in `s`
    if ff > 0.0 {
        let w = p - c;
        let (u0, u1) = (w.dot(f) / ff, d.dot(f) / ff);
        let len = ff.sqrt();
        let (g0, g1) = ((w.x * f.y - w.y * f.x) / len, (d.x * f.y - d.y * f.x) / len);
        let mut a = 0.0_f64;
        let mut b = 1.0_f64;
        let mut clip = |v0: f64, v1: f64, lo: f64, hi: f64| {
            // lo <= v0 + s v1 <= hi
            if v1 == 0.0 {
                if v0 < lo || v0 > hi {
                    a = 1.0;
                    b = 0.0;
                }
            } else {
                let (s0, s1) = ((lo - v0) / v1, (hi - v0) / v1);
                a = a.max(s0.min(s1));
                b = b.min(s0.max(s1));
            }
        };
        clip(u0, u1, 0.0, 1.0);
        clip(g0, g1, -r, r);
        take(a, b);
    }
    (lo <= hi).then_some([lo, hi])
}

/// The finest resolution of the scene's bodies: crossings closer than it are one meet.
/// Element `i` of `v`: the indices are the work's own, so a miss is a defect.
fn at<T>(v: &[T], i: usize) -> Result<&T, HlrError> {
    v.get(i).ok_or(HlrError::Defect {
        reason: "an index of the drawing's work is out of range",
    })
}

/// [`at`], mutable.
fn at_mut<T>(v: &mut [T], i: usize) -> Result<&mut T, HlrError> {
    v.get_mut(i).ok_or(HlrError::Defect {
        reason: "an index of the drawing's work is out of range",
    })
}

fn finest(bodies: &[(&Brep, Frame)]) -> Resolution {
    bodies
        .iter()
        .map(|(b, _)| b.resolution())
        .min_by(|a, b| a.zone().mm().total_cmp(&b.zone().mm()))
        .unwrap_or_default()
}

/// A drawn curve while it is cut.
struct Item {
    body: usize,
    source: Source,
    /// The curve in its body's coordinates, when it has an image (exact, or chords).
    curve: Option<Drawn>,
    /// The parameter ranges drawn.
    ranges: Vec<[f64; 2]>,
    pieces: Vec<Piece>,
    cuts: Vec<f64>,
    /// The cuts found in closed form where a silhouette meets this edge (also in `cuts`):
    /// a meet of the images whose bracket holds one of them is that meet, already cut.
    exact: Vec<f64>,
    /// Parameter ranges whose visibility waits, with the reason.
    pending: Vec<([f64; 2], Pending)>,
    /// How far the curve may lie from where it is drawn: its edge's recorded accuracy.
    accuracy: f64,
}

impl Item {
    /// Whether a meet whose bracket runs from `a` to `b` on this curve is one of its exact
    /// cuts: one lies in the bracket, or within `pad` of its ends.
    fn holds_exact(&self, a: f64, b: f64, pad: f64) -> bool {
        let (lo, hi) = (a.min(b), a.max(b));
        self.exact.iter().any(|&e| {
            (lo..=hi).contains(&e)
                || self.curve.as_ref().is_some_and(|c| {
                    let p = c.point(e);
                    p.distance(c.point(lo)) <= pad || p.distance(c.point(hi)) <= pad
                })
        })
    }
}

/// An outline whose image is not known: every span behind its box waits on it.
struct Outline {
    body: usize,
    face: FaceId,
    bounds: [f64; 4],
    near: f64,
}

/// A face as an occluder.
struct Occluder<'a> {
    /// Its place in the scene's face order, which breaks ties between faces equally near.
    k: usize,
    body: usize,
    face: Face<'a>,
    bounds: [f64; 4],
    near: f64,
    /// The depth of its box's far side.
    far: f64,
}

struct Work<'a, 'b> {
    bodies: Vec<&'a Brep>,
    lenses: Vec<Lens>,
    /// The scene's largest distance from the world's origin: the size of its coordinates.
    reach: f64,
    /// How far a spline's chords may lie from it on the screen: 1e-7 of the scene's size,
    /// at least 1e-7 mm (the pin's `screen_samples` target).
    chord: f64,
    res: Resolution,
    items: Vec<Item>,
    outlines: Vec<Outline>,
    unsupported: Vec<(usize, Unsupported)>,
    omissions: &'b Omissions,
    /// How a face's net is read where it states an estimate ([`read_as`]).
    proofs: Proofs,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

/// What a ray met on one face.
enum Ray {
    Miss,
    Hit(f64),
    Pending,
    Unplaced,
    /// The ray only grazes the face inside it (the pin's grazing root, [`grazes`]): it
    /// decides nothing, and leaves the point uncertain unless another face hides it.
    Grazes,
}

/// A span while it is classified.
#[derive(Clone, Copy)]
struct Open {
    item: usize,
    t: [f64; 2],
    /// Points tried so far.
    probes: u32,
    /// The nearest hit so far: its distance, the face's place in the scene's order, the body
    /// and the face.
    best: Option<(f64, usize, usize, FaceId)>,
    pending: Option<Pending>,
    unplaced: Option<(usize, FaceId)>,
    /// Whether the point's ray only grazes some face ([`Ray::Grazes`]).
    grazed: bool,
    /// The outline not known exactly whose box the span lies in, behind its nearest depth: a
    /// span left visible by the faces known is [`Pending::Outline`] (a hidden one stays
    /// hidden, since an outline can only hide more).
    shadow: Option<Pending>,
    done: Option<Visibility>,
}

impl<'a> Work<'a, '_> {
    /// The drawn curves of every body and the outlines that are not known.
    fn gather(&mut self) -> Result<(), HlrError> {
        for (i, body) in self.bodies.clone().into_iter().enumerate() {
            let lens = *at(&self.lenses, i)?;
            let first_edge = self.items.len();
            self.edges(i, body, &lens)?;
            let drawn: BTreeMap<EdgeId, usize> = self
                .items
                .iter()
                .enumerate()
                .skip(first_edge)
                .filter_map(|(n, item)| match item.source {
                    Source::Edge(e) => Some((e, n)),
                    Source::Silhouette { .. } => None,
                })
                .collect();
            let omissions = self.omissions;
            let found = of_body_omitting(
                &mut Faces::new(body, self.proofs),
                &lens.local,
                &|e| omissions.omits(i, e),
                self.budget,
                self.stop,
                &scx_brep::op::NoTrace,
            )?;
            let mut held: Vec<(SilhouetteCurve, FaceId, Vec<[f64; 2]>)> = Vec::new();
            for s in found.curves {
                // Where a silhouette meets a drawn edge of its face, the edge is cut: its
                // image only touches the silhouette's there (research 74 §55b).
                for m in &s.meets {
                    if let Some(&n) = drawn.get(&m.edge) {
                        let item = at_mut(&mut self.items, n)?;
                        item.cuts.push(m.t);
                        item.exact.push(m.t);
                    }
                }
                let face = s.face;
                match s.on_face {
                    OnFace::Proved(ps) => {
                        let ranges = ps.iter().map(|p| [p.min(), p.max()]);
                        if let Some(h) = held.iter_mut().find(|h| h.0 == s.curve) {
                            h.2.extend(ranges);
                        } else {
                            held.push((s.curve, face, ranges.collect()));
                        }
                    }
                    OnFace::Undecided { over, why } => {
                        self.outline_of_face(i, &lens, body, face);
                        let range = [over.min(), over.max()];
                        self.items.push(Item {
                            body: i,
                            source: Source::Silhouette {
                                face,
                                curve: s.curve,
                            },
                            curve: None,
                            ranges: vec![range],
                            pieces: Vec::new(),
                            cuts: Vec::new(),
                            exact: Vec::new(),
                            pending: vec![(range, Pending::Silhouette(why))],
                            accuracy: 0.0,
                        });
                    }
                }
            }
            for (curve, face, ranges) in held {
                let mut ranges = union(ranges);
                // the straight silhouette less the strips (`Omissions::clip_silhouettes`)
                if let SilhouetteCurve::Line(l) = &curve
                    && let (Some(first), Some(last)) = (ranges.first(), ranges.last())
                {
                    let (t0, t1) = (first[0], last[1]);
                    ranges = self.omissions.clipped(
                        i,
                        (l.point(t0), t0),
                        (l.point(t1), t1),
                        core::mem::take(&mut ranges),
                    );
                }
                let drawn = match &curve {
                    SilhouetteCurve::Line(l) => Drawn::Curve(Curve::Line(*l)),
                    SilhouetteCurve::Circle(c) => Drawn::Curve(Curve::Circle(*c)),
                    // the pin's `Rev::silhouette` polylines: chords of the exact contour
                    SilhouetteCurve::Torus(t) => Drawn::Torus(t.clone()),
                    SilhouetteCurve::Traced(t) => Drawn::Curve(Curve::Nurbs(t.curve().clone())),
                    SilhouetteCurve::Spline(c) => Drawn::Curve(Curve::Nurbs(Arc::clone(c))),
                };
                let mut item = Item {
                    body: i,
                    source: Source::Silhouette { face, curve },
                    curve: None,
                    ranges,
                    pieces: Vec::new(),
                    cuts: Vec::new(),
                    exact: Vec::new(),
                    pending: Vec::new(),
                    accuracy: 0.0,
                };
                image(&mut item, drawn, &lens, self.chord);
                if !item.pieces.is_empty() || !item.pending.is_empty() {
                    self.items.push(item);
                }
            }
            for u in found.unsupported {
                self.outline_of_face(i, &lens, body, u.face);
                self.unsupported.push((i, u));
            }
        }
        Ok(())
    }

    /// The body's drawn edges: all but seams and edges between faces of one surface.
    fn edges(&mut self, i: usize, body: &'a Brep, lens: &Lens) -> Result<(), HlrError> {
        let mut faces: BTreeMap<EdgeId, Vec<Face<'a>>> = BTreeMap::new();
        for f in body.faces() {
            for u in f.uses() {
                faces.entry(u.edge().id()).or_default().push(f);
            }
        }
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let around = faces.get(&e.id()).map_or(&[][..], Vec::as_slice);
            if !drawn_between(around) && !seam_is_a_crease(e) {
                continue;
            }
            let mut item = Item {
                body: i,
                source: Source::Edge(e.id()),
                curve: None,
                ranges: self.edge_ranges(i, e.id(), curve, [interval.min(), interval.max()])?,
                pieces: Vec::new(),
                cuts: Vec::new(),
                exact: Vec::new(),
                pending: Vec::new(),
                accuracy: e.accuracy().map_or(0.0, |r| r.acc.length().mm()),
            };
            let drawn = image(&mut item, Drawn::Curve(curve.clone()), lens, self.chord);
            if drawn {
                let ends = [e.start().point(), e.end().point()];
                joined(&mut item, [interval.min(), interval.max()], ends, lens);
            } else {
                // An edge with no exact image is an outline not known for its faces.
                if let Some(f) = around.first()
                    && let Some(b) = e.bounding_box()
                {
                    let (bounds, near, _) = box_image(lens, &b);
                    self.outlines.push(Outline {
                        body: i,
                        face: f.id(),
                        bounds,
                        near,
                    });
                }
            }
            if !item.pieces.is_empty() || !item.pending.is_empty() {
                self.items.push(item);
            }
        }
        Ok(())
    }

    /// The parameter ranges of edge `edge` of body `body` that are drawn, its `whole` interval
    /// less what the omissions leave out: none for an omitted edge; a restricted line's
    /// fractions of its interval, from its start (the interval's least) to its end.
    fn edge_ranges(
        &self,
        body: usize,
        edge: EdgeId,
        curve: &Curve,
        whole: [f64; 2],
    ) -> Result<Vec<[f64; 2]>, HlrError> {
        if self.omissions.omits(body, edge) {
            return Ok(Vec::new());
        }
        let Some(fractions) = self.omissions.restriction(body, edge) else {
            return Ok(vec![whole]);
        };
        if !matches!(curve, Curve::Line(_)) {
            return Err(HlrError::NotALineEdge { body, edge });
        }
        let span = whole[1] - whole[0];
        Ok(fractions
            .iter()
            .map(|f| [whole[0] + f[0] * span, whole[0] + f[1] * span])
            .collect())
    }

    fn outline_of_face(&mut self, i: usize, lens: &Lens, body: &Brep, face: FaceId) {
        let Some(b) = body.face(face).and_then(Face::bounding_box) else {
            // A face with no box reaches everywhere.
            self.outlines.push(Outline {
                body: i,
                face,
                bounds: [
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
                near: f64::NEG_INFINITY,
            });
            return;
        };
        let (bounds, near, _) = box_image(lens, &b);
        self.outlines.push(Outline {
            body: i,
            face,
            bounds,
            near,
        });
    }

    /// The coincidence distance between a point of a curve of accuracy `acc` and a face
    /// of body `body`: within it the ray's start is the point itself (its own faces meet
    /// it there). Twice the finest zone, plus the curve's and the face's recorded
    /// accuracies, plus the rounding of the scene's coordinates.
    fn coincidence(&self, acc: f64, face: Face<'_>) -> f64 {
        let face_acc = face.accuracy().map_or(0.0, |a| a.length().mm());
        let zone = self.res.zone().mm();
        2.0 * zone + (acc + face_acc) + 8.0 * ROUNDING * self.reach
    }

    /// Cuts every curve where its image meets another curve's image.
    ///
    /// Two curves of one group ([`groups`]) are not crossed with each other, nor are
    /// two chords that lie on each other ([`coincide`]): see there.
    fn image_cuts(&mut self) -> Result<(), HlrError> {
        let pad = self.res.zone().mm();
        let pieces: Vec<&[Piece]> = self.items.iter().map(|i| i.pieces.as_slice()).collect();
        let scale = self.chord / CHORD;
        let pairs = meeting(&pieces, pad, scale, self.budget, self.stop)?;
        let mut events: BTreeMap<(usize, usize), Vec<Crossed>> = BTreeMap::new();
        for ((i, k), (j, l)) in pairs {
            self.stop.check()?;
            let pa = at(&at(&self.items, i)?.pieces, k)?;
            let pb = at(&at(&self.items, j)?.pieces, l)?;
            if !(chord_near_arc(pa, pb, pad, self.budget, self.stop)?
                && chord_near_arc(pb, pa, pad, self.budget, self.stop)?)
            {
                continue;
            }
            let (pa, pb) = (pa.clone(), pb.clone());
            if pa.sag + pb.sag > 0.0
                && (coincide(&pa, &pb, pad)
                    || chord_on_conic(&pa, &pb, pad)
                    || chord_on_conic(&pb, &pa, pad))
            {
                continue;
            }
            let first = crossings(&pa.image, &pb.image, self.res, self.budget, self.stop);
            let whole = (pa.t, pb.t);
            for (sa, sb, got) in self.refined(i, pa, j, pb, first, pad)? {
                // the pin's shared ends are looked for on whole chords only, as it does
                let whole = (sa.t, sb.t) == whole;
                let list = events.entry((i, j)).or_default();
                self.take_crossings(i, &sa, j, &sb, (k, l), whole, got, pad, list)?;
            }
        }
        for ((i, j), list) in events {
            for e in self.outermost(i, j, list, pad)? {
                if let Some(t) = e.ca {
                    at_mut(&mut self.items, i)?.cuts.push(t);
                }
                if let Some(t) = e.cb {
                    at_mut(&mut self.items, j)?.cuts.push(t);
                }
            }
        }
        Ok(())
    }

    /// The pin's outermost crossings (`crossings_past`): two curves whose images lie on each
    /// other cross again and again within their chords' sags, nowhere in particular;
    /// visibility changes only where they come together or part. A pair with more than 8
    /// crossings that stays together between every two in turn keeps its first and last.
    ///
    /// Together is decided exactly, not at a midpoint as the pin does: every point of `i`'s
    /// image from one crossing to the next lies within `4 (sag_i + sag_j)` and the zone of
    /// `j`'s pieces between the two crossings' own (and one either side, as the pin takes
    /// them) ([`together`]). Chords lie within their sag of their curves, so the curves are
    /// then within the pin's reach of each other there.
    fn outermost(
        &self,
        i: usize,
        j: usize,
        mut list: Vec<Crossed>,
        pad: f64,
    ) -> Result<Vec<Crossed>, HlrError> {
        if list.len() <= OUTERMOST {
            return Ok(list);
        }
        list.sort_by(|a, b| a.ti.total_cmp(&b.ti));
        let (a, b) = (at(&self.items, i)?, at(&self.items, j)?);
        let sag = |item: &Item| item.pieces.iter().fold(0.0_f64, |m, p| m.max(p.sag));
        let reach = 4.0 * (sag(a) + sag(b)) + pad;
        // the distances below are of points of size `self.reach`, each to rounding
        let reach = reach - 16.0 * ROUNDING * self.reach;
        if reach <= 0.0 {
            return Ok(list);
        }
        if !together(&list, &a.pieces, &b.pieces, reach) {
            return Ok(list);
        }
        let (Some(first), Some(last)) = (list.first().copied(), list.last().copied()) else {
            return Ok(list);
        };
        Ok(vec![first, last])
    }

    /// The pin's sub-chord refinement (`hlr.rs` crossing search, [`Owed::SplineChords`]):
    /// where a chord misses the other piece but the curves lie within their sags of each
    /// other, the two curves' crossings may lie between the chords; each chorded piece is
    /// cut into 16 finer chords of its exact curve and those are crossed instead.
    #[allow(clippy::type_complexity)]
    fn refined(
        &mut self,
        i: usize,
        pa: Piece,
        j: usize,
        pb: Piece,
        first: Result<scx_planar::Crossings, CrossError>,
        pad: f64,
    ) -> Result<Vec<(Piece, Piece, Result<scx_planar::Crossings, CrossError>)>, HlrError> {
        let missed = matches!(&first, Ok(f) if f.meets.is_empty() && f.overlaps.is_empty());
        let reach = pa.sag + pb.sag;
        let ends = |p: &Piece| match p.image {
            Curve2::Line { start, end } => Some((start, end)),
            _ => None,
        };
        let near = match (ends(&pa), ends(&pb)) {
            (Some((a0, a1)), Some((b0, b1))) => segment_gap(a0, a1, b0, b1) <= reach + pad,
            // an exact conic beside a chord: its box decides
            _ => meet(&pa.bounds, &pb.bounds, reach + pad),
        };
        if !(missed && reach > 0.0 && near) {
            return Ok(vec![(pa, pb, first)]);
        }
        let fine = |n: usize, p: &Piece, w: &Self| -> Result<Vec<Piece>, HlrError> {
            let item = at(&w.items, n)?;
            Ok(match &item.curve {
                Some(c) => finer(c, p, at(&w.lenses, item.body)?, SUB_CHORDS),
                None => vec![p.clone()],
            })
        };
        let (fa, fb) = (fine(i, &pa, self)?, fine(j, &pb, self)?);
        let mut out = Vec::new();
        for x in &fa {
            for y in &fb {
                if !meet(&x.bounds, &y.bounds, pad) {
                    continue;
                }
                self.stop.check()?;
                let got = crossings(&x.image, &y.image, self.res, self.budget, self.stop);
                out.push((x.clone(), y.clone(), got));
            }
        }
        Ok(out)
    }

    /// The cuts of curves `i` and `j` where the meets and overlaps of their pieces `pa` and
    /// `pb` say ([`crossed_at`]), added to `list`, or the pieces marked pending on the
    /// crossing's failure.
    #[allow(clippy::too_many_arguments)]
    fn take_crossings(
        &mut self,
        i: usize,
        pa: &Piece,
        j: usize,
        pb: &Piece,
        place: (usize, usize),
        whole: bool,
        got: Result<scx_planar::Crossings, CrossError>,
        pad: f64,
        list: &mut Vec<Crossed>,
    ) -> Result<(), HlrError> {
        {
            match got {
                Ok(found) => {
                    let curves = (at(&self.items, i)?, at(&self.items, j)?);
                    list.extend(crossed_at(curves, (pa, pb), place, whole, &found, pad));
                }
                Err(CrossError::Exhausted(e)) => return Err(HlrError::Exhausted(e)),
                Err(CrossError::Stopped(_)) => return Err(HlrError::Stopped),
                Err(e) => {
                    let (ta, tb) = (pa.t, pb.t);
                    at_mut(&mut self.items, i)?
                        .pending
                        .push((ta, Pending::Crossing(e)));
                    at_mut(&mut self.items, j)?
                        .pending
                        .push((tb, Pending::Crossing(e)));
                }
            }
        }
        Ok(())
    }

    /// Cuts every curve where its image crosses a side of an unknown outline's box (the
    /// pin's `shadow_cuts`): a span between cuts then lies wholly in the box or wholly out of
    /// it, and only the spans in it wait on the outline. The pin finds each crossing by
    /// bisecting the curve against a chord's side; the images here are exact, so the crossings
    /// are [`crossings`] of each piece with the box's four sides.
    fn shadow_cuts(&mut self) -> Result<(), HlrError> {
        let pad = self.res.zone().mm();
        let sides: Vec<(usize, [[Point2; 2]; 4])> = self
            .outlines
            .iter()
            .enumerate()
            .filter(|(_, o)| o.bounds.iter().all(|x| x.is_finite()))
            .map(|(n, o)| {
                let [x0, y0, x1, y1] = o.bounds;
                let (a, b, c, d) = (
                    Point2::new(x0, y0),
                    Point2::new(x1, y0),
                    Point2::new(x1, y1),
                    Point2::new(x0, y1),
                );
                (n, [[a, b], [b, c], [c, d], [d, a]])
            })
            .collect();
        for i in 0..self.items.len() {
            let own = {
                let item = at(&self.items, i)?;
                match item.source {
                    Source::Silhouette { face, .. } => Some((item.body, face)),
                    Source::Edge(_) => None,
                }
            };
            let mut cuts = Vec::new();
            let mut waits = Vec::new();
            let item = at(&self.items, i)?;
            for piece in &item.pieces {
                for (n, c) in &sides {
                    let o = at(&self.outlines, *n)?;
                    if own == Some((o.body, o.face)) || !meet(&o.bounds, &piece.bounds, pad) {
                        continue;
                    }
                    for &[start, end] in c {
                        self.stop.check()?;
                        let side = Curve2::Line { start, end };
                        match crossings(&piece.image, &side, self.res, self.budget, self.stop) {
                            Ok(found) => {
                                for m in &found.meets {
                                    cuts.push(piece.map.t(0.5 * (m.a[0] + m.a[1])));
                                }
                                for ov in &found.overlaps {
                                    cuts.extend([piece.map.t(ov.a[0]), piece.map.t(ov.a[1])]);
                                }
                            }
                            Err(CrossError::Exhausted(e)) => return Err(HlrError::Exhausted(e)),
                            Err(CrossError::Stopped(_)) => return Err(HlrError::Stopped),
                            Err(e) => waits.push((piece.t, Pending::Crossing(e))),
                        }
                    }
                }
            }
            let item = at_mut(&mut self.items, i)?;
            item.cuts.append(&mut cuts);
            item.pending.append(&mut waits);
        }
        Ok(())
    }

    /// Cuts every curve where it passes through a face of another body.
    fn piercings(&mut self) -> Result<(), HlrError> {
        for n in 0..self.items.len() {
            let (curve, a, ranges) = {
                let item = at(&self.items, n)?;
                let ranges: Vec<[f64; 2]> = item.pieces.iter().map(|p| p.t).collect();
                (item.curve.clone(), item.body, ranges)
            };
            let Some(drawn) = curve else {
                continue;
            };
            let from = *at(&self.lenses, a)?;
            let mut cuts = Vec::new();
            let mut waits = Vec::new();
            for (b, body) in self.bodies.clone().into_iter().enumerate() {
                if b == a {
                    continue;
                }
                let to = *at(&self.lenses, b)?;
                let moved = match &drawn {
                    Drawn::Curve(c) => {
                        Some(transfer(c, &from, &to).ok_or(HlrError::BadPlacement { body: a })?)
                    }
                    Drawn::Torus(c) => {
                        // a body whose faces all miss the torus's box misses every chord
                        let (f, out) = (c.frame(), c.major().mm() + c.minor().mm());
                        let (x, y, z) = (*f.x() * out, *f.y() * out, *f.z() * c.minor().mm());
                        let corners = [-1.0, 1.0].into_iter().flat_map(|i| {
                            [-1.0, 1.0].into_iter().flat_map(move |j| {
                                [-1.0, 1.0]
                                    .into_iter()
                                    .map(move |k| f.origin() + x * i + y * j + z * k)
                            })
                        });
                        let near = scx_num::extent3d::Extent3d::hull(
                            corners.map(|p| to.body(from.world(p))),
                        );
                        if near.is_none_or(|b| body.faces_meeting(b).len() == 0) {
                            continue;
                        }
                        None
                    }
                };
                for &t in &ranges {
                    // A torus contour is pierced along its chords (the pieces' ranges), as the
                    // pin's polylines are ([`Owed::TorusChords`]): the chord of `t` runs from
                    // 0 to 1, and a cut at `s` on it is the contour's `t0 + s (t1 - t0)`.
                    let chord;
                    let (path, over) = if let Some(m) = &moved {
                        (m, t)
                    } else {
                        let ends = (
                            to.body(from.world(drawn.point(t[0]))),
                            to.body(from.world(drawn.point(t[1]))),
                        );
                        // a chord whose ends coincide passes through nothing
                        let Ok(l) = Line::through(ends.0, ends.1) else {
                            continue;
                        };
                        chord = Curve::Line(l);
                        (&chord, [0.0, 1.0])
                    };
                    let back = |s: f64| {
                        if moved.is_some() {
                            s
                        } else {
                            t[0] + s * (t[1] - t[0])
                        }
                    };
                    let Some(ext) = Extent1d::new(over[0], over[1]) else {
                        continue;
                    };
                    let Some(cbox) = curve_box(path, over) else {
                        continue;
                    };
                    for face in body.faces_meeting(cbox) {
                        self.stop.check()?;
                        let Some(uv) = face.uv_box() else {
                            continue;
                        };
                        // a procedural face is read through its net, as the Boolean reads it
                        // (`scx_surface::read_as`); an extra cut within its gap changes nothing
                        let zone = body.resolution().zone().mm();
                        let (surface, _) = read_as(
                            face.surface(),
                            &uv,
                            zone,
                            self.proofs,
                            self.budget,
                            self.stop,
                        )
                        .map_err(|e| HlrError::surface(face.id(), e))?;
                        match intersect_curve(
                            path,
                            &ext,
                            &surface,
                            &uv,
                            body.resolution(),
                            self.budget,
                            self.stop,
                        ) {
                            Ok(hits) => {
                                for h in hits {
                                    match h {
                                        CurveSurfaceHit::Point { t, .. } => {
                                            cuts.push(back(t));
                                        }
                                        CurveSurfaceHit::Overlap { t } => {
                                            cuts.extend([back(t.min()), back(t.max())]);
                                        }
                                    }
                                }
                            }
                            Err(
                                SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. },
                            ) => {
                                waits.push((
                                    t,
                                    Pending::Piercing {
                                        body: b,
                                        face: face.id(),
                                    },
                                ));
                            }
                            Err(e) => return Err(HlrError::surface(face.id(), e)),
                        }
                    }
                }
            }
            let item = at_mut(&mut self.items, n)?;
            item.cuts.append(&mut cuts);
            item.pending.append(&mut waits);
        }
        Ok(())
    }

    /// The spans of every curve, each classified (or waiting, or uncertain), and the
    /// budget's exhaustion if it ran out.
    fn classify(&mut self, cx: &Cx<'_>) -> Result<(Vec<Open>, Option<Exhausted>), HlrError> {
        let mut spans = self.spans();
        let occluders = self.occluders();
        let mut exhausted = None;
        let total = spans.len() as u64;
        loop {
            let open: Vec<usize> = spans
                .iter()
                .enumerate()
                .filter(|(_, s)| s.done.is_none())
                .map(|(s, _)| s)
                .collect();
            if open.is_empty() {
                break;
            }
            match self.round(&mut spans, &open, &occluders) {
                Ok(()) => {}
                Err(HlrError::Exhausted(e)) => {
                    exhausted = Some(e);
                    for &s in &open {
                        let sp = at_mut(&mut spans, s)?;
                        sp.done = Some(match sp.best {
                            Some((_, _, body, face)) => Visibility::Hidden { body, face },
                            None => Visibility::Uncertain,
                        });
                    }
                    break;
                }
                Err(e) => return Err(e),
            }
            let done = spans.iter().filter(|s| s.done.is_some()).count() as u64;
            cx.trace.event(Event::Progress { done, total });
        }
        Ok((spans, exhausted))
    }

    /// One point of each open span against every face in front of it.
    fn round(
        &mut self,
        spans: &mut [Open],
        open: &[usize],
        occluders: &[Occluder<'a>],
    ) -> Result<(), HlrError> {
        // Each open span's next point, world and screen.
        let mut points: Vec<(usize, Point3, Point2, f64)> = Vec::with_capacity(open.len());
        for &s in open {
            let sp = at_mut(spans, s)?;
            sp.probes += 1;
            let f = probe(sp.probes);
            let t = sp.t[0] + f * (sp.t[1] - sp.t[0]);
            let item = at(&self.items, sp.item)?;
            let Some(curve) = &item.curve else {
                return Err(HlrError::Defect {
                    reason: "a span to classify has no curve",
                });
            };
            let lens = at(&self.lenses, item.body)?;
            let p = curve.point(t);
            let (q, depth) = lens.image(p);
            points.push((s, lens.world(p), q, depth));
            sp.best = None;
            sp.pending = None;
            sp.unplaced = None;
            sp.grazed = false;
        }
        let tree = Tree::new(points.iter().enumerate().map(|(n, a)| (a.2, n)).collect());
        // The scene-order place of the face that named each point's pending or unplaced, so the
        // first in scene order names it whatever order the faces are searched in.
        let mut first = vec![[usize::MAX; 2]; points.len()];
        let mut found = Vec::new();
        for occ in occluders {
            found.clear();
            tree.query(&occ.bounds, &mut found);
            found.sort_unstable();
            for &n in &found {
                let (s, world, _, depth) = *at(&points, n)?;
                let acc = at(&self.items, at(spans, s)?.item)?.accuracy;
                let c = self.coincidence(acc, occ.face);
                let reach = depth - occ.near + 2.0 * c;
                if reach <= c {
                    continue;
                }
                // A face whose box lies wholly beyond the nearest hit found cannot be nearer:
                // its hits are at least `depth - far` away, less the coincidence distance the
                // reach above allows. The faces come farthest first, so this skips most faces
                // in front of a hidden point.
                if at(spans, s)?
                    .best
                    .is_some_and(|b| depth - occ.far - 2.0 * c > b.0)
                {
                    continue;
                }
                self.stop.check()?;
                self.budget.charge(1)?;
                let on = self.lies_on(at(spans, s)?.item, occ)?;
                match self.ray(world, reach, c, occ, on)? {
                    Ray::Miss => {}
                    Ray::Hit(t) => {
                        let sp = at_mut(spans, s)?;
                        if sp.best.is_none_or(|b| (t, occ.k) < (b.0, b.1)) {
                            sp.best = Some((t, occ.k, occ.body, occ.face.id()));
                        }
                    }
                    Ray::Pending => {
                        let k = &mut at_mut(&mut first, n)?[0];
                        if occ.k < *k {
                            *k = occ.k;
                            at_mut(spans, s)?.pending = Some(Pending::Occluder {
                                body: occ.body,
                                face: occ.face.id(),
                            });
                        }
                    }
                    Ray::Grazes => at_mut(spans, s)?.grazed = true,
                    Ray::Unplaced => {
                        let k = &mut at_mut(&mut first, n)?[1];
                        if occ.k < *k {
                            *k = occ.k;
                            at_mut(spans, s)?.unplaced = Some((occ.body, occ.face.id()));
                        }
                    }
                }
            }
        }
        for &(s, world, ..) in &points {
            // The pin's rescue of an uncertain point (solidcore hlr `classify_point_counted`):
            // a point a ray only grazes is still hidden where its ray runs inside its own body.
            let inside = {
                let sp = at(spans, s)?;
                if sp.grazed && sp.best.is_none() && sp.pending.is_none() && sp.unplaced.is_none() {
                    self.runs_inside(sp.item, world)?
                } else {
                    None
                }
            };
            let sp = at_mut(spans, s)?;
            sp.done = if let Some((_, _, body, face)) = sp.best {
                Some(Visibility::Hidden { body, face })
            } else if let Some(p) = sp.pending {
                Some(Visibility::Pending(p))
            } else if let Some((body, face)) = sp.unplaced {
                (sp.probes >= PROBES)
                    .then_some(Visibility::Pending(Pending::Unplaced { body, face }))
            } else if let Some(p) = sp.shadow {
                Some(Visibility::Pending(p))
            } else if let Some((body, face)) = inside {
                Some(Visibility::Hidden { body, face })
            } else if sp.grazed {
                Some(Visibility::Uncertain)
            } else {
                Some(Visibility::Visible)
            };
        }
        Ok(())
    }

    /// Whether item `n` lies on `occ`'s face: an edge of it, or one of its silhouettes.
    fn lies_on(&self, n: usize, occ: &Occluder<'_>) -> Result<bool, HlrError> {
        let item = at(&self.items, n)?;
        if item.body != occ.body {
            return Ok(false);
        }
        let id = occ.face.id();
        Ok(match item.source {
            Source::Edge(e) => at(&self.bodies, item.body)?
                .edge(e)
                .is_some_and(|edge| edge.fins().any(|f| f.face == id)),
            Source::Silhouette { face, .. } => face == id,
        })
    }

    /// Whether the ray toward the eye from `world`, a point of item `n`, certainly runs
    /// inside the item's own body for a while, and if so the face of that body it leaves
    /// through first: the pin's `runs_inside_its_body` (#31049), asked only of a point whose
    /// rays only grazed faces. A point a short step toward the eye is inside the body by the
    /// parity of the body's faces a ray from it crosses. The body must be closed (every
    /// edge between two faces) and every face a plane, quadric or torus (crossed in closed
    /// form, with all its roots); each of three fixed directions is tried, and the first in
    /// which no crossing grazes, lies within half the step of the point, lies near a face's
    /// boundary or cannot be placed answers. `None` wherever anything is unsure.
    ///
    /// The step is the pin's `(1e3 eps).min(1e-3 size).max(10 eps)`, with the point's
    /// coincidence distance as `eps` (stated coverage, research 74, for the pin's 1e-6 of
    /// the scene).
    fn runs_inside(
        &mut self,
        n: usize,
        world: Point3,
    ) -> Result<Option<(usize, FaceId)>, HlrError> {
        let item = at(&self.items, n)?;
        let (b, acc) = (item.body, item.accuracy);
        let body: &'a Brep = at(&self.bodies, b)?;
        let closed = body.edges().len() > 0 && body.edges().all(|e| e.fins().count() == 2);
        let exact = body.faces().all(|f| f.surface().is_analytic());
        if !closed || !exact {
            return Ok(None);
        }
        let mut eps = 0.0_f64;
        let mut boxes = Vec::new();
        let mut whole: Option<scx_num::extent3d::Extent3d> = None;
        for f in body.faces() {
            eps = eps.max(self.coincidence(acc, f));
            let Some(fb) = f.bounding_box() else {
                return Ok(None);
            };
            whole = Some(whole.map_or(fb, |w| w.union(fb)));
            boxes.push((f, fb));
        }
        let Some(whole) = whole else {
            return Ok(None);
        };
        let size = whole.size().length();
        let step = (1e3 * eps).min(1e-3 * size).max(10.0 * eps);
        let lens = at(&self.lenses, b)?;
        let toward = -*lens.local.d();
        let inside = lens.body(world) + toward * step;
        let res = body.resolution();
        let reach = 2.0 * whole.max_distance_to_point(inside) + 2.0 * step;
        // Directions no face of a modelled body is likely to run along (the pin's).
        let directions = [
            Vec3::new(0.537_7, 0.329_1, 0.776_1),
            Vec3::new(-0.612_3, 0.701_9, -0.363_8),
            Vec3::new(0.243_6, -0.857_2, 0.453_9),
        ];
        let mut parity = None;
        'dirs: for d in directions {
            let Some(d) = d.normalized() else {
                continue;
            };
            let Ok(line) = Line::new(inside, *d) else {
                continue;
            };
            let ext = span(-step, reach)?;
            let mut crossings = 0usize;
            for (f, _) in &boxes {
                let Some(uv) = f.uv_box() else {
                    continue 'dirs;
                };
                self.stop.check()?;
                self.budget.charge(1)?;
                let Ok(hits) = intersect_curve(
                    &Curve::Line(line),
                    &ext,
                    f.surface(),
                    &uv,
                    res,
                    self.budget,
                    self.stop,
                ) else {
                    continue 'dirs;
                };
                for h in hits {
                    let CurveSurfaceHit::Point { t, uv, contact, .. } = h else {
                        continue 'dirs;
                    };
                    // Nearer than half the step, the point may be on either side.
                    if contact != Contact::Crossing
                        || grazes(f.surface(), *d, uv)
                        || t.abs() <= 0.5 * step
                    {
                        continue 'dirs;
                    }
                    if t < 0.0 {
                        continue;
                    }
                    match f.contains_uv(uv) {
                        Some(UvSide::Inside) => crossings += 1,
                        Some(UvSide::Outside) => {}
                        Some(UvSide::Near) | None => continue 'dirs,
                    }
                }
            }
            parity = Some(crossings % 2 == 1);
            break;
        }
        if parity != Some(true) {
            return Ok(None);
        }
        // The face the ray toward the eye leaves the body through: the nearest crossing
        // inside a face past the step's point.
        let Ok(line) = Line::new(inside, toward) else {
            return Ok(None);
        };
        let ext = span(0.0, reach)?;
        let mut best: Option<(f64, FaceId)> = None;
        for (f, _) in &boxes {
            let Some(uv) = f.uv_box() else {
                continue;
            };
            self.stop.check()?;
            self.budget.charge(1)?;
            let Ok(hits) = intersect_curve(
                &Curve::Line(line),
                &ext,
                f.surface(),
                &uv,
                res,
                self.budget,
                self.stop,
            ) else {
                continue;
            };
            for h in hits {
                if let CurveSurfaceHit::Point { t, uv, .. } = h
                    && matches!(f.contains_uv(uv), Some(UvSide::Inside | UvSide::Near))
                    && best.is_none_or(|(bt, _)| t < bt)
                {
                    best = Some((t, f.id()));
                }
            }
        }
        Ok(best.map(|(_, face)| (b, face)))
    }

    /// The ray from the world point `world` towards the eye, over `(c, reach]`, against
    /// `occ`; `on` when the point lies on the face (an edge or silhouette of it).
    fn ray(
        &mut self,
        world: Point3,
        reach: f64,
        c: f64,
        occ: &Occluder<'_>,
        on: bool,
    ) -> Result<Ray, HlrError> {
        let lens = at(&self.lenses, occ.body)?;
        let face = occ.face;
        let q = lens.body(world);
        let dir = -*lens.local.d();
        let Ok(line) = Line::new(q, dir) else {
            return Err(HlrError::Defect {
                reason: "a ray has no direction",
            });
        };
        let Some(uv) = face.uv_box() else {
            return Ok(Ray::Miss);
        };
        let ext = span(0.0, reach)?;
        let res = at(&self.bodies, occ.body)?.resolution();
        // a procedural face is read through its net (`scx_surface::read_as`); a hit within the
        // net's gap of the point is the point's own
        let (surface, gap) = read_as(
            face.surface(),
            &uv,
            res.zone().mm(),
            self.proofs,
            self.budget,
            self.stop,
        )
        .map_err(|e| HlrError::surface(face.id(), e))?;
        let c = c + gap;
        // A point on a face that is an extrusion along the sight: the ray lies in the surface
        // (the pin's curves lying on an edge-on face), so it is judged along the face at once
        // rather than searched for as an overlap of a line and a net.
        if on && let Some(e) = extruded_along(&surface, dir) {
            let c = c + e;
            if reach <= c {
                return Ok(Ray::Miss);
            }
            return self.along(face, res, q, dir, [c, reach], c, &uv);
        }
        let hits = match intersect_curve(
            &Curve::Line(line),
            &ext,
            &surface,
            &uv,
            res,
            self.budget,
            self.stop,
        ) {
            Ok(h) => h,
            Err(SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. }) => {
                return Ok(Ray::Pending);
            }
            Err(e) => return Err(HlrError::surface(face.id(), e)),
        };
        let mut answer = Ray::Miss;
        let mut unplaced = false;
        let mut grazed = false;
        for h in hits {
            let got = match h {
                CurveSurfaceHit::Point { t, uv, contact, .. } => {
                    if t <= c {
                        continue;
                    }
                    // A touch the ray passes off the surface at is no hit (the pin finds no
                    // root there): the uprights of a stadium of cubics, beside their own walls
                    // (PF4651).
                    if !pin_root(&surface, uv, line.point(t), contact, &face) {
                        continue;
                    }
                    match face.contains_uv(uv) {
                        Some(UvSide::Inside | UvSide::Near) if grazes(&surface, dir, uv) => {
                            Ray::Grazes
                        }
                        Some(UvSide::Inside | UvSide::Near) => Ray::Hit(t),
                        Some(UvSide::Outside) => Ray::Miss,
                        None => Ray::Unplaced,
                    }
                }
                CurveSurfaceHit::Overlap { t } => {
                    let lo = t.min().max(c);
                    if t.max() <= lo {
                        continue;
                    }
                    self.along(face, res, q, dir, [lo, t.max()], c, &uv)?
                }
            };
            match got {
                Ray::Hit(t) => {
                    if let Ray::Hit(b) = answer {
                        answer = Ray::Hit(b.min(t));
                    } else {
                        answer = Ray::Hit(t);
                    }
                }
                Ray::Pending => {
                    if !matches!(answer, Ray::Hit(_)) {
                        answer = Ray::Pending;
                    }
                }
                Ray::Unplaced => unplaced = true,
                Ray::Grazes => grazed = true,
                Ray::Miss => {}
            }
        }
        if unplaced && matches!(answer, Ray::Miss) {
            answer = Ray::Unplaced;
        }
        if grazed && matches!(answer, Ray::Miss) {
            answer = Ray::Grazes;
        }
        Ok(answer)
    }

    /// A ray lying in the face's surface over `range` (a face seen edge on, or a ruling
    /// along the sight): it meets the closed face where a boundary edge crosses it, or, if
    /// none does, where its middle lies inside the face.
    #[allow(clippy::too_many_arguments)]
    fn along(
        &mut self,
        face: Face<'_>,
        res: Resolution,
        q: Point3,
        dir: Vec3,
        range: [f64; 2],
        c: f64,
        uv: &Extent2d,
    ) -> Result<Ray, HlrError> {
        let id = face.id();
        let Some(fbox) = face.bounding_box() else {
            return Ok(Ray::Unplaced);
        };
        let Some(tol) = Tolerances::of(&fbox, res) else {
            return Err(HlrError::Defect {
                reason: "a resolution's approximation accuracy is not an accuracy",
            });
        };
        let surface = face.surface();
        let inv = surface
            .invert(q, None, Some(uv), self.budget, self.stop)
            .map_err(|e| HlrError::surface(id, e))?;
        let Some(n) = surface.normal(inv.foot().at, [scx_nurbs::Approach::Above; 2]) else {
            return Ok(Ray::Unplaced);
        };
        // The plane through the ray square to the surface's tangent plane along it (for a
        // plane face, square to the face; for a ruling, the tangent plane, constant along
        // it): it meets the face's boundary edges where they cross the ray.
        let Some(frame) = Frame::new(q, n.cross(dir), dir) else {
            return Ok(Ray::Unplaced);
        };
        let cut = Surface::Plane(Plane::new(frame));
        let half = 2.0 * fbox.max_distance_to_point(q) + res.zone().mm();
        let Some(se) = Extent2d::from_bounds(-half, -half, half, half) else {
            return Err(HlrError::Defect {
                reason: "a face box's span is not finite",
            });
        };
        let mut first: Option<f64> = None;
        for rim in rims(face, &tol) {
            let hits = match intersect_curve(
                rim.curve,
                &rim.interval,
                &cut,
                &se,
                res,
                self.budget,
                self.stop,
            ) {
                Ok(h) => h,
                Err(SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. }) => {
                    return Ok(Ray::Pending);
                }
                Err(e) => return Err(HlrError::surface(id, e)),
            };
            let mut at = |p: Point3| {
                let r = p - q;
                let t = r.dot(dir);
                let off = (r - dir * t).length();
                if off <= rim.near + c && t > range[0] {
                    first = Some(first.map_or(t, |f: f64| f.min(t)));
                }
            };
            for h in hits {
                match h {
                    CurveSurfaceHit::Point { point, .. } => at(point),
                    CurveSurfaceHit::Overlap { t } => {
                        at(rim.curve.point(t.min()));
                        at(rim.curve.point(t.max()));
                    }
                }
            }
        }
        if let Some(t) = first
            && t <= range[1] + c
        {
            return Ok(Ray::Hit(t));
        }
        // No boundary crosses the ray between its start and `next`: all of that stretch is
        // inside the face or all outside. It is judged at a point well away from the start
        // (which may lie on the face's boundary, where `contains_uv` says `Near`), up to a
        // face's size along.
        let next = first.unwrap_or(f64::INFINITY);
        let size = 2.0 * fbox.max_distance_to_point(fbox.mid());
        let mid = 0.5 * (range[0] + next.min(range[0] + (range[1] - range[0]).max(size)));
        let p = q + dir * mid;
        let inv = surface
            .invert(p, None, Some(uv), self.budget, self.stop)
            .map_err(|e| HlrError::surface(id, e))?;
        // Only a point on the surface is in the face. A bounded surface (a NURBS or procedural
        // wall) stops at its rim, and a point past it has its foot on that end, in the domain
        // but not at the point: the ray has left the surface. `c` is how far a ray lying in the
        // surface may be from it: the coincidence distance of the curve and the face (their
        // recorded accuracies and the resolution, [`Self::coincidence`]) and the gap of the net
        // read. An analytic surface goes on along the ray, so its foot is always the point.
        Ok(match inv {
            Inversion::Outside(_) => Ray::Miss,
            Inversion::Inside(foot) if foot.distance > c => Ray::Miss,
            Inversion::Inside(foot) => match face.contains_uv(foot.at) {
                Some(UvSide::Inside | UvSide::Near) => Ray::Hit(range[0]),
                Some(UvSide::Outside) => Ray::Miss,
                None => Ray::Unplaced,
            },
        })
    }

    /// Every face of every body as an occluder, with its image box and nearest depth.
    fn occluders(&self) -> Vec<Occluder<'a>> {
        let mut out = Vec::new();
        for (i, (body, lens)) in self.bodies.iter().zip(&self.lenses).enumerate() {
            for face in body.faces() {
                let Some(b) = face.bounding_box() else {
                    continue;
                };
                let (bounds, near, far) = box_image(lens, &b);
                let pad = self.coincidence(0.0, face);
                out.push(Occluder {
                    k: out.len(),
                    body: i,
                    face,
                    bounds: [
                        bounds[0] - pad,
                        bounds[1] - pad,
                        bounds[2] + pad,
                        bounds[3] + pad,
                    ],
                    near,
                    far,
                });
            }
        }
        // Farthest first: the faces nearest a point behind them come first, so the nearest
        // hit is found early and faces wholly beyond it are not searched (`round`).
        out.sort_by(|a, b| b.far.total_cmp(&a.far).then(a.k.cmp(&b.k)));
        out
    }

    /// Every curve's spans between its cuts, those that wait decided at once.
    fn spans(&self) -> Vec<Open> {
        let mut out = Vec::new();
        for (n, item) in self.items.iter().enumerate() {
            for r in &item.ranges {
                let eps = ROUNDING * r[0].abs().max(r[1].abs()).max(1.0);
                let mut cuts: Vec<f64> = item
                    .cuts
                    .iter()
                    .copied()
                    .filter(|&c| r[0] + eps < c && c < r[1] - eps)
                    .collect();
                cuts.sort_by(f64::total_cmp);
                // Cuts closer together than the zone, or to an end, are one place: a span
                // shorter than the resolution is not drawn apart from its neighbour.
                let zone = self.res.zone().mm();
                let apart = |a: f64, b: f64| match &item.curve {
                    Some(c) => c.point(a).distance(c.point(b)) > zone,
                    None => b > a + eps,
                };
                let mut stops = vec![r[0]];
                for c in cuts {
                    if stops.last().is_some_and(|&l| c > l + eps && apart(l, c)) && apart(c, r[1]) {
                        stops.push(c);
                    }
                }
                stops.push(r[1]);
                for w in stops.windows(2) {
                    if let &[a, b] = w {
                        out.push(self.open(n, item, [a, b]));
                    }
                }
            }
        }
        out
    }

    fn open(&self, n: usize, item: &Item, t: [f64; 2]) -> Open {
        let mut bounds = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        let mut far = f64::NEG_INFINITY;
        for p in &item.pieces {
            if p.t[0] <= t[1] && t[0] <= p.t[1] {
                bounds[0] = bounds[0].min(p.bounds[0]);
                bounds[1] = bounds[1].min(p.bounds[1]);
                bounds[2] = bounds[2].max(p.bounds[2]);
                bounds[3] = bounds[3].max(p.bounds[3]);
                far = far.max(p.depth[1]);
            }
        }
        let waits = item
            .pending
            .iter()
            .find(|(r, _)| r[0] <= t[1] && t[0] <= r[1])
            .map(|(_, p)| *p);
        // The pin's `in_shadow`: the span's box meets an unknown outline's, the outline can
        // lie in front of it, and its middle lies in the box (the cuts at the box's sides
        // ([`Work::shadow_cuts`]) leave each span wholly in or out of it).
        let shadow = if waits.is_none()
            && let Some(curve) = &item.curve
        {
            let lens = self.lenses.get(item.body);
            self.outlines
                .iter()
                .find(|o| {
                    !(o.body == item.body
                        && matches!(item.source, Source::Silhouette { face, .. } if face == o.face))
                        && o.near < far
                        && meet(&o.bounds, &bounds, self.res.zone().mm())
                        && lens.is_some_and(|l| {
                            let (m, _) = l.image(curve.point(0.5 * (t[0] + t[1])));
                            let pad = self.res.zone().mm();
                            m.x >= o.bounds[0] - pad
                                && m.x <= o.bounds[2] + pad
                                && m.y >= o.bounds[1] - pad
                                && m.y <= o.bounds[3] + pad
                        })
                })
                .map(|o| Pending::Outline {
                    body: o.body,
                    face: o.face,
                })
        } else {
            None
        };
        let done = match waits {
            Some(p) => Some(Visibility::Pending(p)),
            None if item.curve.is_none() => Some(Visibility::Pending(Pending::Curve)),
            None => None,
        };
        Open {
            item: n,
            t,
            probes: 0,
            best: None,
            pending: None,
            unplaced: None,
            grazed: false,
            shadow,
            done,
        }
    }

    /// The drawing: each curve's spans with their covers, adjacent spans of one visibility
    /// and one cover merged.
    fn drawing(self, spans: Vec<Open>, covers: &[Cover], exhausted: Option<Exhausted>) -> Drawing {
        let mut lines: Vec<DrawnLine> = self
            .items
            .iter()
            .map(|item| DrawnLine {
                body: item.body,
                source: item.source.clone(),
                spans: Vec::new(),
            })
            .collect();
        for (k, sp) in spans.into_iter().enumerate() {
            let Some(t) = Extent1d::new(sp.t[0], sp.t[1]) else {
                continue;
            };
            let visibility = sp.done.unwrap_or(Visibility::Uncertain);
            let cover = covers.get(k).copied().unwrap_or(Cover::Drawn);
            let Some(line) = lines.get_mut(sp.item) else {
                continue;
            };
            match line.spans.last_mut() {
                Some(last)
                    if last.visibility == visibility
                        && last.cover == cover
                        && last.t.max() == t.min() =>
                {
                    if let Some(m) = Extent1d::new(last.t.min(), t.max()) {
                        last.t = m;
                    }
                }
                _ => line.spans.push(Span {
                    t,
                    visibility,
                    cover,
                }),
            }
        }
        // an edge-on circle or ellipse is one line on paper (the pin's `join_edge_on`)
        for (n, line) in lines.iter_mut().enumerate() {
            self.join_edge_on(n, &mut line.spans);
        }
        Drawing {
            lines,
            unsupported: self.unsupported,
            exhausted,
            owed: Vec::new(),
        }
    }
}

/// The `k`-th point of a span, as a fraction of it: 1/2, 1/4, 3/4, 1/8, 3/8, … (the van der
/// Corput sequence), so the points spread evenly and none repeats.
/// Sets `item`'s curve and image pieces; false (and the ranges pending) when it has no
/// exact image. A curve seen end on is a point and has neither.
fn image(item: &mut Item, curve: Drawn, lens: &Lens, chord: f64) -> bool {
    for r in &item.ranges {
        match chorded(&curve, r[0], r[1], lens, chord) {
            Ok(mut p) => item.pieces.append(&mut p),
            Err(NoImage::Point) => {}
            Err(NoImage::Pending) => {
                item.pending = item.ranges.iter().map(|r| (*r, Pending::Curve)).collect();
                item.pieces.clear();
                return false;
            }
        }
    }
    item.curve = Some(curve);
    true
}

/// Puts the image ends of an edge's pieces at its vertices' images, so that edges meeting
/// at a vertex meet exactly on the screen and their crossing there is an exact zero (not a
/// near touch of two tangent arcs, rounding apart, which the crossing search cannot settle).
/// A valid body holds each vertex within the resolution of its edges' ends, so the move is
/// within it; each piece's box takes the new point in.
fn joined(item: &mut Item, at: [f64; 2], ends: [Point3; 2], lens: &Lens) {
    for p in &mut item.pieces {
        let here = p.t;
        for (k, ((&t, &v), &h)) in at.iter().zip(&ends).zip(&here).enumerate() {
            if h != t {
                continue;
            }
            let q = flush(lens.image(v).0);
            let moved = match &mut p.image {
                Curve2::Line { start, end } | Curve2::Conic { start, end, .. } => {
                    Some(if k == 0 { start } else { end })
                }
                Curve2::Bezier { points, .. } => {
                    if k == 0 {
                        points.first_mut()
                    } else {
                        points.last_mut()
                    }
                }
                _ => None,
            };
            if let Some(m) = moved {
                *m = q;
                p.bounds = [
                    p.bounds[0].min(q.x),
                    p.bounds[1].min(q.y),
                    p.bounds[2].max(q.x),
                    p.bounds[3].max(q.y),
                ];
            }
        }
    }
}

/// The image box of a box under `lens`, and its nearest depth.
fn box_image(lens: &Lens, b: &scx_num::extent3d::Extent3d) -> ([f64; 4], f64, f64) {
    let seen = b.corners().map(|c| lens.image(c));
    let (near, far) = (seen.iter()).fold((f64::INFINITY, f64::NEG_INFINITY), |(near, far), s| {
        (near.min(s.1), far.max(s.1))
    });
    (hull(seen.map(|(p, _)| p)), near, far)
}

/// How far a NURBS surface lies from an extrusion along `dir`, when its net is one: in one
/// parametric direction every column of control points is the first column moved by the same
/// amounts along `dir`, with the same weights (then the surface is `P(u) + dir A(v)`, and a
/// net off it by `e` puts the surface within `e` of it, the net's points being weighted
/// averages). `None` when it is not one to within its own size's rounding.
fn extruded_along(surface: &Surface, dir: Vec3) -> Option<f64> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let d = dir.normalized()?.as_vec();
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let weights = n.weights();
    if weights.is_some_and(|w| w.points().iter().any(|&w| w <= 0.0)) {
        return None;
    }
    let size = net
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()))
        .max(1.0);
    let most = 1e-9 * size;
    let p = |i: usize, j: usize| net.get(i, j).map(|q| Vec3::new(q[0], q[1], q[2]));
    let w = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
    // `along_cols`: the moved copies are the columns (index j); else the rows.
    let gap = |along_cols: bool| -> Option<f64> {
        let (outer, inner) = if along_cols {
            (rows, cols)
        } else {
            (cols, rows)
        };
        let at = |k: usize, m: usize| if along_cols { (k, m) } else { (m, k) };
        let mut worst = 0.0_f64;
        for m in 1..inner {
            let (i0, j0) = at(0, 0);
            let (i1, j1) = at(0, m);
            let a = (p(i1, j1)? - p(i0, j0)?).dot(d);
            for k in 0..outer {
                let (ia, ja) = at(k, 0);
                let (ib, jb) = at(k, m);
                if w(ia, ja)? != w(ib, jb)? {
                    return None;
                }
                let r = p(ib, jb)? - p(ia, ja)? - d * a;
                worst = worst.max(r.length());
            }
        }
        (inner > 1 && worst <= most).then_some(worst)
    };
    gap(true).or_else(|| gap(false))
}

fn probe(k: u32) -> f64 {
    let mut f = 0.0;
    let mut scale = 0.5;
    let mut k = k;
    while k > 0 {
        if k & 1 == 1 {
            f += scale;
        }
        scale *= 0.5;
        k >>= 1;
    }
    f
}

/// Whether a meeting of a ray with `surface`, at `at` on the ray and `uv` on the surface,
/// is a root in the pin's ray test (solidcore hlr `surface.rs` `Nurbs::ray`: a spline
/// patch's Newton root is kept only within `1e-9 * (1 + size)` of the surface, `size` its
/// grid's diagonal; the face's box here). A crossing is one; a tangent contact (the
/// intersector's touch within its tolerance) is one only within that distance: past it the
/// ray passes off the surface, and the pin finds no hit there. The 1e-9 is the pin's
/// constant.
///
/// Whether a root kept here grazes the surface is [`grazes`].
fn pin_root(surface: &Surface, uv: Point2, at: Point3, contact: Contact, face: &Face<'_>) -> bool {
    if contact == Contact::Crossing {
        return true;
    }
    // the face's size, as the pin's `size_hint` (its patch grid's diagonal) scales a root
    let size = face.bounding_box().map_or(0.0, |b| b.size().length());
    surface.point(uv).distance(at) <= 1e-9 * (1.0 + size)
}

/// Whether the root at `t` of the ray `q + t dir` (`dir` a unit vector, body coordinates)
/// with `surface`, at `uv` on it, grazes the surface: the pin's grazing flag for a plane
/// and a spline (solidcore hlr `surface.rs`, `S3::ray` and `Nurbs::ray`: the normal square
/// to the ray within 1e-6 at the root, the pin's constant). A grazing root decides nothing
/// (`classify_point_counted`). A procedural face is read through its net, a spline.
///
/// The pin's flags for quadrics (a double root, `quadratic`) and tori (a dip without a sign
/// change, `torus_roots`) are not taken: re-derived on scx's exact roots they leave
/// spans uncertain that scx decides against closed-form truth (a torus seen along its
/// equator plane, whose back contour lies exactly behind its front one; a thin tube on a
/// 1e6 ring), so a quadric's or torus's root decides as before (route trade-off, PF4721).
fn grazes(surface: &Surface, dir: Vec3, uv: Point2) -> bool {
    match surface {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => false,
        _ => surface
            .normal(uv, [scx_nurbs::Approach::Above; 2])
            .is_none_or(|n| n.dot(dir).abs() < 1e-6),
    }
}

/// An analytic surface's normal at `uv` (a NURBS face never reaches here: its ray is
/// pending first).
pub(crate) fn analytic_normal(
    surface: &Surface,
    uv: Point2,
) -> Option<scx_num::vector3d::UnitVec3> {
    match surface {
        Surface::Plane(k) => Some(k.normal(uv)),
        Surface::Cylinder(k) => Some(k.normal(uv)),
        Surface::Cone(k) => k.normal(uv),
        Surface::Sphere(k) => Some(k.normal(uv)),
        Surface::Torus(k) => Some(k.normal(uv)),
        _ => None,
    }
}

/// `[a, b]`.
fn span(a: f64, b: f64) -> Result<Extent1d, HlrError> {
    Extent1d::new(a, b).ok_or(HlrError::Defect {
        reason: "a span is not ordered and finite",
    })
}

/// Overlapping or touching ranges joined, in increasing order.
fn union(mut ranges: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    ranges.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(ranges.len());
    for r in ranges {
        match out.last_mut() {
            Some(l) if r[0] <= l[1] => l[1] = l[1].max(r[1]),
            _ => out.push(r),
        }
    }
    out
}

/// `curve` of the body seen through `from` in the coordinates of the body seen through
/// `to`, with the same parameter (both maps are rigid).
fn transfer(curve: &Curve, from: &Lens, to: &Lens) -> Option<Curve> {
    let point = |p: Point3| to.body(from.world(p));
    let vec = |v: Vec3| to.body_vec(crate::view::place_vec(&from.frame, v));
    let frame = |f: &Frame| Frame::from_axes(point(f.origin()), vec(*f.x()), vec(*f.z())).ok();
    Some(match curve {
        Curve::Line(l) => Curve::Line(Line::new(point(l.origin()), vec(l.direction())).ok()?),
        Curve::Circle(c) => {
            Curve::Circle(scx_curve::Circle::new(frame(c.frame())?, c.radius(), c.sense()).ok()?)
        }
        Curve::Ellipse(e) => Curve::Ellipse(
            scx_curve::Ellipse::new(frame(e.frame())?, e.semi_x(), e.semi_y(), e.sense()).ok()?,
        ),
        // a NURBS curve's control points move with it, its parameter unchanged
        Curve::Nurbs(_) => {
            let o = point(Point3::new(0.0, 0.0, 0.0));
            let axis = |v: Vec3| vec(v);
            let map = scx_num::math::Affine::from_axes(
                axis(Vec3::new(1.0, 0.0, 0.0)),
                axis(Vec3::new(0.0, 1.0, 0.0)),
                axis(Vec3::new(0.0, 0.0, 1.0)),
                o,
            );
            curve.transformed(&map).ok()?.0
        }
        _ => return None,
    })
}

/// A box holding `curve` over `t`: a line's ends, a conic's whole frame square, or a NURBS
/// curve's control points (its hull holds it).
fn curve_box(curve: &Curve, t: [f64; 2]) -> Option<scx_num::extent3d::Extent3d> {
    match curve {
        Curve::Line(l) => scx_num::extent3d::Extent3d::hull([l.point(t[0]), l.point(t[1])]),
        Curve::Circle(c) => square(c.frame(), c.radius().mm(), c.radius().mm()),
        Curve::Ellipse(e) => square(e.frame(), e.semi_x().mm(), e.semi_y().mm()),
        Curve::Nurbs(n) => scx_num::extent3d::Extent3d::hull(
            n.points().iter().map(|p| Point3::new(p[0], p[1], p[2])),
        ),
        _ => None,
    }
}

fn square(f: &Frame, a: f64, b: f64) -> Option<scx_num::extent3d::Extent3d> {
    let (x, y) = (*f.x() * a, *f.y() * b);
    let o = f.origin();
    scx_num::extent3d::Extent3d::hull([o + x + y, o + x - y, o - x + y, o - x - y])
}

/// A 2-D tree over points: the spans' points, queried by each occluder's image box.
struct Tree {
    points: Vec<(Point2, usize)>,
}

/// A leaf holds at most this many points.
const LEAF: usize = 8;

impl Tree {
    fn new(mut points: Vec<(Point2, usize)>) -> Self {
        build(&mut points, 0);
        Self { points }
    }

    /// The tags of the points inside `b`.
    fn query(&self, b: &[f64; 4], out: &mut Vec<usize>) {
        query(&self.points, 0, b, out);
    }
}

fn coord(p: Point2, axis: usize) -> f64 {
    if axis == 0 { p.x } else { p.y }
}

fn build(points: &mut [(Point2, usize)], axis: usize) {
    if points.len() <= LEAF {
        return;
    }
    // The median stays at the middle; the halves either side of it are built on the other
    // axis (so the median is never moved again).
    let mid = points.len() / 2;
    points.select_nth_unstable_by(mid, |a, b| {
        coord(a.0, axis)
            .total_cmp(&coord(b.0, axis))
            .then(a.1.cmp(&b.1))
    });
    let (lo, rest) = points.split_at_mut(mid);
    build(lo, 1 - axis);
    if let Some((_, hi)) = rest.split_first_mut() {
        build(hi, 1 - axis);
    }
}

fn inside(b: &[f64; 4], p: Point2) -> bool {
    b[0] <= p.x && p.x <= b[2] && b[1] <= p.y && p.y <= b[3]
}

fn query(points: &[(Point2, usize)], axis: usize, b: &[f64; 4], out: &mut Vec<usize>) {
    if points.len() <= LEAF {
        out.extend(
            points
                .iter()
                .filter(|(p, _)| inside(b, *p))
                .map(|(_, tag)| *tag),
        );
        return;
    }
    let mid = points.len() / 2;
    let (lo, rest) = points.split_at(mid);
    let Some(((median, tag), hi)) = rest.split_first() else {
        return;
    };
    if inside(b, *median) {
        out.push(*tag);
    }
    let split = coord(*median, axis);
    let (low, high) = if axis == 0 {
        (b[0], b[2])
    } else {
        (b[1], b[3])
    };
    if low <= split {
        query(lo, 1 - axis, b, out);
    }
    if split <= high {
        query(hi, 1 - axis, b, out);
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    // ---- the pin's grazing roots (solidcore hlr `surface.rs` `S3::ray`) ----

    /// A plane nearly along the sight (normal within 1e-6 of square to the ray) grazes; one
    /// a little steeper, or square to the sight, does not; a quadric's root never does here.
    #[test]
    fn a_plane_along_the_sight_grazes_and_a_quadric_root_does_not() {
        let any = Point2::new(0.0, 0.0);
        let plane = |n: Vec3| {
            let f = Frame::new(Point3::new(0.0, 0.0, 0.0), n, Vec3::new(0.0, 1.0, 0.0)).unwrap();
            Surface::Plane(Plane::new(f))
        };
        let d = Vec3::new(1.0, 0.0, 0.0);
        assert!(grazes(&plane(Vec3::new(5e-7, 0.0, 1.0)), d, any));
        assert!(!grazes(&plane(Vec3::new(2e-6, 0.0, 1.0)), d, any));
        assert!(!grazes(&plane(Vec3::new(1.0, 0.0, 0.0)), d, any));
        let r = scx_num::units::Length::from_mm(5.0);
        let sense = scx_num::frame::Sense::Forward;
        let sphere = Surface::Sphere(scx_surface::Sphere::new(Frame::WORLD, r, sense).unwrap());
        assert!(!grazes(
            &sphere,
            Vec3::new(0.0, 1.0, 0.0),
            Point2::new(0.0, 0.0)
        ));
    }

    /// A piece of image `image`, sag `sag` (box and depth are not read by the grouping).
    fn piece(image: Curve2, sag: f64) -> Piece {
        Piece {
            image,
            map: crate::project::Map::Linear { t0: 0.0, t1: 1.0 },
            t: [0.0, 1.0],
            bounds: [0.0; 4],
            depth: [0.0; 2],
            sag,
        }
    }

    fn chord(a: [f64; 2], b: [f64; 2], sag: f64) -> Piece {
        let (start, end) = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
        let [x0, y0, x1, y1] = hull([start, end]);
        Piece {
            bounds: [x0 - sag, y0 - sag, x1 + sag, y1 + sag],
            ..piece(Curve2::Line { start, end }, sag)
        }
    }

    /// Chords of a circle of radius 5, `n` of them, moved by `dx` and turned by `turn`.
    fn ring(n: usize, dx: f64, turn: f64) -> Vec<Piece> {
        let at = |k: usize| {
            let a = core::f64::consts::TAU * k as f64 / n as f64 + turn;
            let (s, c) = scx_num::fmath::sin_cos(a);
            [5.0 * c + dx, 5.0 * s]
        };
        (0..n).map(|k| chord(at(k), at(k + 1), 1e-3)).collect()
    }

    /// PF1857 (the pin's grouping, #26050): curves whose images lie on each other piece for
    /// piece, within half the zone, are one group; one moved by more, turned, or with
    /// another piece count, is not.
    #[test]
    fn curves_lying_on_each_other_are_one_group() {
        let pad = 1e-5;
        let base = ring(64, 0.0, 0.0);
        let same = ring(64, 0.4 * pad, 0.0);
        let off = ring(64, 0.6 * pad, 0.0);
        let turned = ring(64, 0.0, 0.01);
        let fewer = ring(63, 0.0, 0.0);
        let again = ring(64, -0.3 * pad, 0.0);
        let curves: Vec<&[Piece]> = vec![&base, &same, &off, &turned, &fewer, &again];
        assert_eq!(groups(&curves, pad, 1e4), vec![0, 0, 2, 3, 4, 0]);
    }

    /// Straight pieces of an exact curve (no sag) that touch are crossings, as the pin keeps
    /// them: a curve of several such pieces has no group. A single straight piece, and
    /// conic arcs of the same weight, do.
    #[test]
    fn exact_straight_runs_are_not_grouped_but_lines_and_conics_are() {
        let pad = 1e-5;
        let run = vec![
            chord([0.0, 0.0], [1.0, 0.0], 0.0),
            chord([1.0, 0.0], [2.0, 0.0], 0.0),
        ];
        let line = vec![chord([0.0, 1.0], [2.0, 1.0], 0.0)];
        let arc = |w: f64| {
            vec![piece(
                Curve2::Conic {
                    start: Point2::new(1.0, 0.0),
                    apex: Point2::new(1.0, 1.0),
                    end: Point2::new(0.0, 1.0),
                    weight: w,
                },
                0.0,
            )]
        };
        let (a, b, c) = (
            arc(core::f64::consts::FRAC_1_SQRT_2),
            arc(core::f64::consts::FRAC_1_SQRT_2),
            arc(0.7),
        );
        let curves: Vec<&[Piece]> = vec![&run, &run, &line, &line, &a, &b, &c];
        assert_eq!(groups(&curves, pad, 1e4), vec![0, 1, 2, 2, 4, 4, 6]);
    }

    /// Two chords lie on each other when each end of one is within the zone of the other;
    /// one that only overlaps part of the other, or lies farther off, does not.
    #[test]
    fn chords_coincide_only_end_to_end_within_the_zone() {
        let pad = 1e-5;
        let a = chord([0.0, 0.0], [1.0, 0.0], 1e-3);
        assert!(coincide(
            &a,
            &chord([1.0, 0.5 * pad], [0.0, -0.5 * pad], 1e-3),
            pad
        ));
        assert!(!coincide(
            &a,
            &chord([0.0, 2.0 * pad], [1.0, 2.0 * pad], 1e-3),
            pad
        ));
        assert!(!coincide(&a, &chord([0.5, 0.0], [1.5, 0.0], 1e-3), pad));
    }

    #[test]
    fn the_tree_finds_exactly_the_points_in_a_box() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let pts: Vec<(Point2, usize)> = (0..2000)
            .map(|n| (Point2::new(next(), next()), n))
            .collect();
        let tree = Tree::new(pts.clone());
        for _ in 0..300 {
            let (x0, y0) = (next(), next());
            let b = [x0, y0, x0 + 0.3 * next(), y0 + 0.3 * next()];
            let mut got = Vec::new();
            tree.query(&b, &mut got);
            got.sort_unstable();
            let want: Vec<usize> = pts
                .iter()
                .filter(|(p, _)| inside(&b, *p))
                .map(|(_, n)| *n)
                .collect();
            assert_eq!(got, want);
        }
    }

    /// Two arcs tangent at their shared vertex, in a tilted frame
    /// and an oblique view: their images end exactly at the vertex's image, so their
    /// crossing there is settled (rounding apart, a near touch of tangent arcs need not be).
    #[test]
    fn edges_tangent_at_a_vertex_meet_exactly_on_the_screen() {
        use core::f64::consts::{FRAC_PI_2, TAU};
        use scx_curve::Circle;
        use scx_num::budget::Stop;
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        let tilt =
            |o: Point3| Frame::new(o, Vec3::new(0.3, -0.7, 1.1), Vec3::new(0.9, 0.2, 0.1)).unwrap();
        let f = tilt(Point3::new(0.1, 0.2, 0.3));
        let a = Circle::new(f, Length::from_mm(1.7), Sense::Forward).unwrap();
        // the second circle's centre across the joint at angle pi / 2: tangent there
        let joint = a.point(FRAC_PI_2);
        let b_centre = f.origin() + (joint - f.origin()) * 2.0;
        let b = Circle::new(tilt(b_centre), Length::from_mm(1.7), Sense::Forward).unwrap();
        let view = View::new(Vec3::new(1.0, -2.0, 0.5), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let lens = Lens::new(&view, Frame::WORLD, Point3::new(0.0, 0.0, 0.0)).unwrap();
        // b's parameter at the joint: the angle of `joint - b_centre` in b's frame
        let r = joint - b_centre;
        let tb = scx_num::fmath::atan2(r.dot(*f.y()), r.dot(*f.x())).rem_euclid(TAU);
        let item = |c: Circle, at: [f64; 2]| {
            let mut it = Item {
                body: 0,
                source: Source::Edge(EdgeId::from_raw(0)),
                curve: None,
                ranges: vec![at],
                pieces: Vec::new(),
                cuts: Vec::new(),
                exact: Vec::new(),
                pending: Vec::new(),
                accuracy: 0.0,
            };
            assert!(image(&mut it, Drawn::Curve(Curve::Circle(c)), &lens, 1e-3));
            it
        };
        let mut ia = item(a, [0.4, FRAC_PI_2]);
        let mut ib = item(b, [tb, tb + 1.1]);
        joined(&mut ia, [0.4, FRAC_PI_2], [a.point(0.4), joint], &lens);
        joined(&mut ib, [tb, tb + 1.1], [joint, b.point(tb + 1.1)], &lens);
        let end = |p: &Piece, last: bool| match &p.image {
            Curve2::Conic { start, end, .. } => {
                if last {
                    *end
                } else {
                    *start
                }
            }
            other => panic!("{other:?}"),
        };
        let (pa, pb) = (ia.pieces.last().unwrap(), &ib.pieces[0]);
        assert_eq!(end(pa, true), end(pb, false));
        assert_eq!(end(pa, true), flush(lens.image(joint).0));
        let got = crossings(
            &pa.image,
            &pb.image,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // the joint is an exact meet (the two arcs fold back there, so a touch beside it
        // may be reported too, as one cluster)
        assert!(
            got.meets
                .iter()
                .any(|m| m.a == [1.0, 1.0] && m.b == [0.0, 0.0] && m.exact),
            "{got:?}"
        );
    }

    #[test]
    fn probes_spread_and_never_repeat() {
        let ps: Vec<f64> = (1..=PROBES).map(probe).collect();
        assert_eq!(&ps[..3], &[0.5, 0.25, 0.75]);
        let mut sorted = ps.clone();
        sorted.sort_by(f64::total_cmp);
        sorted.dedup();
        assert_eq!(sorted.len(), ps.len());
        assert!(ps.iter().all(|&p| p > 0.0 && p < 1.0));
    }

    /// Chords of the circle of radius `r` about the origin, `n` to the turn, `[k, k + 1]`
    /// their parameters (abutting), their sag the chords'.
    fn circle(n: usize, r: f64, from: usize, to: usize) -> Vec<Piece> {
        let at = |k: usize| {
            let a = core::f64::consts::TAU * k as f64 / n as f64;
            let (s, c) = scx_num::fmath::sin_cos(a);
            [r * c, r * s]
        };
        let sag = r * (1.0 - scx_num::fmath::cos(core::f64::consts::PI / n as f64));
        (from..to)
            .map(|k| {
                let mut p = chord(at(k), at(k + 1), sag);
                p.t = [k as f64, (k + 1) as f64];
                p
            })
            .collect()
    }

    /// PF1870: the points of a segment within a distance of others, in closed form: covered
    /// where the others' bands meet end to end, not where a gap or a bump leaves a point out.
    #[test]
    fn a_segment_is_covered_only_by_bands_that_hold_every_point() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let r = 0.1;
        // two halves of the line, apart by less than twice the band: covered
        let halves = [
            (p(0.0, 0.05), p(0.5, 0.05), r),
            (p(0.6, -0.05), p(1.0, -0.05), r),
        ];
        assert!(covered(p(0.0, 0.0), p(1.0, 0.0), &halves, 0.0));
        // apart by more: the middle is farther than `r` from both ends
        let apart = [
            (p(0.0, 0.0), p(0.4, 0.0), r),
            (p(0.65, 0.0), p(1.0, 0.0), r),
        ];
        assert!(!covered(p(0.0, 0.0), p(1.0, 0.0), &apart, 0.0));
        // a segment beside, just within and just beyond the band
        assert!(covered(
            p(0.0, 0.0),
            p(1.0, 0.0),
            &[(p(-0.05, 0.099), p(1.05, 0.099), r)],
            0.0
        ));
        assert!(!covered(
            p(0.0, 0.0),
            p(1.0, 0.0),
            &[(p(-0.05, 0.101), p(1.05, 0.101), r)],
            0.0
        ));
        // a short segment: its end discs hold the end of the line, not beyond
        let w = within(
            p(0.0, 0.0),
            p(1.0, 0.0) - p(0.0, 0.0),
            p(1.0, 0.0),
            p(2.0, 0.0),
            r,
        )
        .unwrap();
        assert!((w[0] - 0.9).abs() < 1e-12 && (w[1] - 1.0).abs() < 1e-12);
        // tilted: the band of the inside alone
        let w = within(
            p(0.0, 0.0),
            p(1.0, 0.0) - p(0.0, 0.0),
            p(0.0, 0.2),
            p(1.0, -0.2),
            r,
        )
        .unwrap();
        let half = 0.1 * (1.0f64 + 0.16).sqrt() / 0.4;
        assert!((w[0] - (0.5 - half)).abs() < 1e-12 && (w[1] - (0.5 + half)).abs() < 1e-12);
        assert_eq!(
            within(
                p(0.0, 0.0),
                p(1.0, 0.0) - p(0.0, 0.0),
                p(0.0, 1.0),
                p(1.0, 1.0),
                r
            ),
            None
        );
    }

    /// PF1870, the pin's `shared_point`: two curves on each other meet at every chord end
    /// they share; such a meet is no crossing where they go on together on both sides, and
    /// is one where they part.
    #[test]
    fn a_shared_chord_end_is_a_crossing_only_where_the_curves_part() {
        let pad = 1e-5;
        let a = circle(64, 5.0, 0, 8);
        // `b` lies on `a` from its chord 0 to 4 (its own 0 to 4), then turns off
        let mut b = circle(64, 5.0, 0, 5);
        let mut off = chord([5.0, 0.0], [5.0, 0.0], 0.0);
        let end = |p: &Piece| match p.image {
            Curve2::Line { end, .. } => end,
            _ => unreachable!(),
        };
        off.image = Curve2::Line {
            start: end(&b[4]),
            end: end(&b[4]) + Vec2::new(0.0, 1.0),
        };
        off.t = [5.0, 6.0];
        b.push(off);
        let meet = |at: f64, bt: f64| scx_planar::Meet {
            a: [at, at],
            b: [bt, bt],
            at: Point2::new(0.0, 0.0),
            multiplicity: 1,
            exact: true,
        };
        // a's chord 1 ends where b's chord 2 starts: together on both sides
        assert!(shared_point(&a, 1, &b, 2, &meet(1.0, 0.0), pad));
        // a's chord 2 starts where b's chord 1 ends
        assert!(shared_point(&a, 2, &b, 1, &meet(0.0, 1.0), pad));
        // where b turns off (its chord 4 ends, 5 starts): a crossing
        assert!(!shared_point(&a, 4, &b, 5, &meet(1.0, 0.0), pad));
        // a meet inside a chord is not at a shared end
        assert!(!shared_point(&a, 1, &b, 1, &meet(0.5, 0.5), pad));
        // at b's first chord's start there is no chord across: kept
        assert!(!shared_point(&a, 0, &b, 0, &meet(0.0, 0.0), pad));
    }

    /// PF1870, the pin's outermost crossings: chords of one circle chorded twice, 64 and 60
    /// to the turn, stay within four times their sags of each other between their crossings;
    /// a circle half a sag larger crossed by a wavy one does not.
    #[test]
    fn curves_on_each_other_are_together_and_weaving_ones_are_not() {
        let pad = 1e-5;
        let a = circle(64, 5.0, 0, 16);
        let b = circle(60, 5.0, 0, 15);
        let reach = 4.0 * (a[0].sag + b[0].sag) + pad;
        // a's vertices k = 1..15 and b's chord holding each
        let list: Vec<Crossed> = (1..15)
            .map(|k| {
                let ang = core::f64::consts::TAU * k as f64 / 64.0;
                let (s, c) = scx_num::fmath::sin_cos(ang);
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let kj = (ang / core::f64::consts::TAU * 60.0).floor() as usize;
                Crossed {
                    ti: k as f64,
                    ki: k,
                    kj,
                    at: Some(Point2::new(5.0 * c, 5.0 * s)),
                    si: Some(0.0),
                    ca: Some(k as f64),
                    cb: None,
                }
            })
            .collect();
        assert!(together(&list, &a, &b, reach));
        // the same crossings met down `a`'s piece order (its pieces made against the
        // order the crossings are taken in): together as well
        let back: Vec<Crossed> = list.iter().rev().copied().collect();
        assert!(together(&back, &a, &b, reach));
        // the other curve far beyond the reach: not together, either way
        let far = circle(60, 5.0 + 10.0 * reach, 0, 15);
        assert!(!together(&list, &a, &far, reach));
        assert!(!together(&back, &a, &far, reach));
        // a crossing whose other curve's chords are not near it (a gap in `b`): not together
        let mut gap = b.clone();
        gap[6].image = Curve2::Conic {
            start: Point2::new(0.0, 0.0),
            apex: Point2::new(0.0, 1.0),
            end: Point2::new(1.0, 1.0),
            weight: 1.0,
        };
        assert!(!together(&list, &a, &gap, reach));
        // the same circle as exact quarter arcs: together, through their chords
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let quarter = |k: usize| {
            let (s, c) = scx_num::fmath::sin_cos(core::f64::consts::FRAC_PI_2 * k as f64);
            let (s1, c1) = scx_num::fmath::sin_cos(core::f64::consts::FRAC_PI_2 * (k + 1) as f64);
            piece(
                Curve2::Conic {
                    start: Point2::new(5.0 * c, 5.0 * s),
                    apex: Point2::new(5.0 * (c + c1), 5.0 * (s + s1)),
                    end: Point2::new(5.0 * c1, 5.0 * s1),
                    weight: h,
                },
                0.0,
            )
        };
        let arcs = vec![quarter(0), quarter(1)];
        let on: Vec<Crossed> = list.iter().map(|c| Crossed { kj: 0, ..*c }).collect();
        let reach = 4.0 * a[0].sag + pad;
        assert!(together(&on, &a, &arcs, reach));
        // a circle larger by twice the reach: not
        let big: Vec<Piece> = arcs
            .iter()
            .map(|p| match p.image {
                Curve2::Conic {
                    start,
                    apex,
                    end,
                    weight,
                } => {
                    let g = |q: Point2| (q.to_vec() * (1.0 + 2.0 * reach / 5.0)).to_point();
                    piece(
                        Curve2::Conic {
                            start: g(start),
                            apex: g(apex),
                            end: g(end),
                            weight,
                        },
                        0.0,
                    )
                }
                _ => unreachable!(),
            })
            .collect();
        assert!(!together(&on, &a, &big, reach));
        // the arcs as the first curve, the chords as the other, a quarter apart in the middle
        let along: Vec<Crossed> = [0.2, 0.9]
            .iter()
            .enumerate()
            .map(|(n, &f)| Crossed {
                ti: f,
                ki: n,
                kj: if n == 0 { 3 } else { 30 },
                at: None,
                si: Some(f),
                ca: None,
                cb: None,
            })
            .collect();
        let chords = circle(64, 5.0, 0, 32);
        assert!(together(&along, &arcs, &chords, reach));
        assert!(!together(&along, &big, &chords, reach));
        // the part of a conic is the arc itself: its middle is on the circle
        let Curve2::Conic {
            start,
            apex,
            end,
            weight,
        } = arcs[0].image
        else {
            unreachable!()
        };
        let (p0, p1, p2, w) = conic_part([start, apex, end], weight, 0.25, 0.75).unwrap();
        let mid = (p0.to_vec() + p1.to_vec() * (2.0 * w) + p2.to_vec()) / (2.0 + 2.0 * w);
        assert!((mid.dot(mid).sqrt() - 5.0).abs() < 1e-12);
        assert!((p0.to_vec().dot(p0.to_vec()).sqrt() - 5.0).abs() < 1e-12);
    }

    /// The halves of a conic's arc are its parts up to the middle parameter and from it on.
    /// `n` chords of a straight run of length 60 from (`off`, 0) along the direction at `turn`.
    fn run(n: usize, off: f64, turn: f64) -> Vec<Piece> {
        let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
        let p = |k: usize| {
            let l = 60.0 * k as f64 / n as f64;
            [off + l * c, l * s]
        };
        (0..n).map(|k| chord(p(k), p(k + 1), 1e-9)).collect()
    }

    /// Two curves of `n` and `n + 1` chords on one straight line of the sheet, at any slope:
    /// every pair whose boxes meet is found, as by looking at all of them, a curve's own
    /// chords are never paired, and the work grows with the chords, not with their square.
    #[test]
    fn curves_seen_edge_on_are_paired_in_step_with_their_chords_at_any_slope() {
        use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        let pad = 1e-5;
        let work = |curves: &[&[Piece]]| {
            let mut budget = Budget::unlimited();
            let pairs = meeting(curves, pad, 60.0, &mut budget, &Stop::new()).unwrap();
            (pairs, budget.used())
        };
        for turn in [FRAC_PI_2, 0.0, FRAC_PI_4, 0.3, 2.0] {
            let (a, b) = (run(300, 0.0, turn), run(301, 0.0, turn));
            let (found, small) = work(&[&a, &b]);
            let mut all = Vec::new();
            for (k, p) in a.iter().enumerate() {
                for (l, q) in b.iter().enumerate() {
                    if meet(&p.bounds, &q.bounds, pad) {
                        all.push(((0, k), (1, l)));
                    }
                }
            }
            assert_eq!(found, all, "{turn}");
            assert!(small < 20 * 601, "{turn}: {small}");
            let (a, b) = (run(4800, 0.0, turn), run(4801, 0.0, turn));
            let large = work(&[&a, &b]).1;
            assert!(large < 20 * small, "{turn}: {small}, {large}");
            // one curve alone: its own chords cost the boxes and one look at the tree
            assert_eq!(work(&[&a]), (Vec::new(), 4801), "{turn}");
        }
    }

    /// The search takes exactly what it charges: one unit less runs out, and a stop is a stop.
    #[test]
    fn the_pairing_of_pieces_is_paid_before_it_is_done() {
        let (a, b) = (run(40, 0.0, 0.7), run(41, 0.0, 0.7));
        let ask =
            |limit: u64, stop: &Stop| meeting(&[&a, &b], 1e-5, 60.0, &mut Budget::new(limit), stop);
        let mut budget = Budget::unlimited();
        let pairs = meeting(&[&a, &b], 1e-5, 60.0, &mut budget, &Stop::new()).unwrap();
        let whole = budget.used();
        assert_eq!(ask(whole, &Stop::new()), Ok(pairs));
        for short in [0, 80, 81, whole / 2, whole - 1] {
            assert!(
                matches!(ask(short, &Stop::new()), Err(HlrError::Exhausted(_))),
                "{short}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(whole, &stop), Err(HlrError::Stopped));
    }

    /// A quarter circle's box holds every chord inside the circle; only those by the arc itself
    /// are crossed with it, and none that comes within the zone is left out.
    #[test]
    fn a_chord_is_near_an_arc_only_where_it_comes_near_the_arc_itself() {
        let arc = piece(
            Curve2::Conic {
                start: Point2::new(10.0, 0.0),
                apex: Point2::new(10.0, 10.0),
                end: Point2::new(0.0, 10.0),
                weight: 0.5_f64.sqrt(),
            },
            0.0,
        );
        let near = |c: &Piece| {
            let mut budget = Budget::unlimited();
            let n = chord_near_arc(c, &arc, 1e-5, &mut budget, &Stop::new()).unwrap();
            assert!(budget.used() <= 60, "{}", budget.used());
            n
        };
        let (mut kept, mut left) = (0, 0);
        for turn in [0.0, 0.2, 0.7, 1.1, core::f64::consts::FRAC_PI_2] {
            for r in 0..2000 {
                let r = 0.0055 * f64::from(r);
                let p = [r * scx_num::fmath::cos(turn), r * scx_num::fmath::sin(turn)];
                let c = chord(p, [p[0] + 0.001, p[1] + 0.001], 1e-9);
                let gap = [p, [p[0] + 0.001, p[1] + 0.001]]
                    .map(|q| (scx_num::fmath::hypot(q[0], q[1]) - 10.0).abs())
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                let n = near(&c);
                assert!(n || gap > 1e-5, "{turn} {r}");
                if n {
                    kept += 1;
                    assert!(gap < 0.05, "{turn} {r}: {gap}");
                } else {
                    left += 1;
                }
            }
        }
        assert!(kept >= 5 && left > 9000, "{kept} {left}");
        // the two pieces the other way round, and an exact line, are left to the crossing
        let c = chord([1.0, 1.0], [1.1, 1.1], 1e-9);
        let line = chord([1.0, 1.0], [1.1, 1.1], 0.0);
        let mut b = Budget::new(0);
        assert_eq!(
            chord_near_arc(&arc, &c, 1e-5, &mut b, &Stop::new()),
            Ok(true)
        );
        assert_eq!(
            chord_near_arc(&line, &arc, 1e-5, &mut b, &Stop::new()),
            Ok(true)
        );
        assert!(matches!(
            chord_near_arc(&c, &arc, 1e-5, &mut b, &Stop::new()),
            Err(HlrError::Exhausted(_))
        ));
    }

    #[test]
    fn a_conic_is_halved_at_its_middle_parameter() {
        let [start, apex, end] = [[1.0, 2.0], [7.0, 5.0], [4.0, -3.0]].map(Point2::from_array);
        for w in [0.2, 1.0, 3.0] {
            let (mid, left, right, half) = halve(start, apex, end, w);
            let part = |s0, s1| conic_part([start, apex, end], w, s0, s1).unwrap();
            for (got, want) in [
                ((start, left, mid, half), part(0.0, 0.5)),
                ((mid, right, end, half), part(0.5, 1.0)),
            ] {
                for (p, q) in [(got.0, want.0), (got.1, want.1), (got.2, want.2)] {
                    assert!(p.distance(q) < 1e-14 * 32.0, "{w}: {got:?} {want:?}");
                }
                assert!(
                    (got.3 - want.3).abs() < 1e-15 * 32.0,
                    "{w}: {got:?} {want:?}"
                );
            }
        }
    }

    /// A finer chord's crossing lies on the piece the chord was cut from, also where that
    /// piece is so short in the parameter that the chord's middle rounds onto the joint with
    /// the piece before.
    #[test]
    fn a_finer_chord_s_crossing_is_on_the_piece_it_was_cut_from() {
        let eps = f64::EPSILON;
        for sign in [1.0, -1.0] {
            let piece = |t: [f64; 2], a: [f64; 2], b: [f64; 2]| Piece {
                t: t.map(|t| sign * t),
                map: crate::project::Map::Linear {
                    t0: sign * t[0],
                    t1: sign * t[1],
                },
                ..chord(a, b, 1e-3)
            };
            let item = |pieces: Vec<Piece>| Item {
                body: 0,
                source: Source::Edge(EdgeId::from_raw(0)),
                curve: None,
                ranges: Vec::new(),
                pieces,
                cuts: Vec::new(),
                exact: Vec::new(),
                pending: Vec::new(),
                accuracy: 0.0,
            };
            let a = item(vec![
                piece([0.0, 1.0], [0.0, 0.0], [1.0, 0.0]),
                piece([1.0, 1.0 + 16.0 * eps], [1.0, 0.0], [2.0, 0.0]),
            ]);
            let b = item(vec![piece([0.0, 1.0], [1.03, -1.0], [1.03, 1.0])]);
            // the first of 16 finer chords of the second piece
            let fine = piece([1.0, 1.0 + eps], [1.0, 0.0], [1.0625, 0.0]);
            let mut budget = Budget::unlimited();
            let res = Resolution::default();
            let mut look = |p: &Piece, q: &Piece| {
                crossings(&p.image, &q.image, res, &mut budget, &Stop::new()).unwrap()
            };
            let (ab, ba) = (look(&fine, &b.pieces[0]), look(&b.pieces[0], &fine));
            let on = crossed_at((&a, &b), (&fine, &b.pieces[0]), (1, 0), false, &ab, 1e-5);
            assert_eq!(on.len(), 1);
            assert_eq!((on[0].ki, on[0].kj), (1, 0), "{sign}");
            // a finer chord is no whole one: where on the whole piece is not known
            assert_eq!(on[0].si, None);
            let on = crossed_at((&b, &a), (&b.pieces[0], &fine), (0, 1), false, &ba, 1e-5);
            assert_eq!((on[0].ki, on[0].kj), (0, 1), "{sign}");
        }
    }

    /// PF1870: a chord of a curve lying on an exact circle's arc, within the zone, is not
    /// crossed with it; one off by more, or running past the arc's end, is.
    #[test]
    fn a_chord_lies_on_a_conic_only_within_the_zone_and_the_arc() {
        let pad = 1e-5;
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let arc = piece(
            Curve2::Conic {
                start: Point2::new(5.0, 0.0),
                apex: Point2::new(5.0, 5.0),
                end: Point2::new(0.0, 5.0),
                weight: h,
            },
            0.0,
        );
        // the control triangle's quick test: within the zone past a side, or inside; not beyond
        let t = [
            Point2::new(5.0, 0.0),
            Point2::new(5.0, 5.0),
            Point2::new(0.0, 5.0),
        ];
        assert!(near_triangle(Point2::new(4.0, 4.0), t, pad));
        assert!(near_triangle(Point2::new(5.0 + 0.5 * pad, 2.0), t, pad));
        assert!(!near_triangle(Point2::new(5.0 + 2.0 * pad, 2.0), t, pad));
        assert!(!near_triangle(Point2::new(2.0, 2.0), t, pad));
        // chords of the circle 2048 to the turn: sag 5 (1 - cos(pi / 2048)) = 5.9e-6
        let fine = circle(2048, 5.0, 0, 600);
        assert!(fine[0].sag < pad);
        assert!(fine[..512].iter().all(|c| chord_on_conic(c, &arc, pad)));
        // past the quarter's end
        assert!(!chord_on_conic(&fine[520], &arc, pad));
        // a coarser chord, its sag past the zone
        let coarse = circle(256, 5.0, 0, 8);
        assert!(coarse[0].sag > pad);
        assert!(!chord_on_conic(&coarse[3], &arc, pad));
        // the fine chords of a circle larger by twice the zone
        let wide = circle(2048, 5.0 + 2.0 * pad, 0, 8);
        assert!(!chord_on_conic(&wide[3], &arc, pad));
        // an exact straight piece (no sag) is crossed as before
        let mut exact = fine[3].clone();
        exact.sag = 0.0;
        assert!(!chord_on_conic(&exact, &arc, pad));
    }
}
