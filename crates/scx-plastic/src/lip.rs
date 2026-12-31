// Written for solidcorex. Apache-2.0.
//! [`raise_band`] and [`rim_band`]: a band of a planar rim face raised along its normal (a
//! plastic part's lip), and the exact profile of such a band (research 88 PT27; the pin's
//! `app/lip.rs`, `raise_band` and `rim_band`).
//!
//! The rim is a planar face with an outer loop and one inner loop, of lines and circular
//! arcs. The band runs `width` into the face along one of the two loops. [`raise_band`]
//! pushes it out by `height` along the face's outward normal, so the band's outer wall
//! continues the wall below. That wall cannot be joined by a Boolean union (the two walls'
//! faces would coincide), so the body is written directly: the rim face is replaced by the
//! rest of the face beside the band, the band's two walls (one per piece of the loop and one
//! per piece of the band's far edge) and the band's top.
//!
//! - **The band's far edge** is the loop moved `width` into the face (to its left, the face
//!   being on the left of its boundary), each line and arc moved and the corners of lines
//!   extended or cut back to their crossing (a mitre). An arc moves along its radius; an arc
//!   meeting another edge at a corner, and an arc or a line that the offset closes, are refused,
//!   and so is a far edge that crosses itself.
//! - **Where the far edge lies** against the face's other loop is decided by
//!   [`scx_planar::placement`]: clear of it on the face's side (the rest of the face is the
//!   strip between), or past it (the band overhangs and the rest is the underside of the
//!   overhang, facing the other way). A far edge along the other loop everywhere
//!   ([`LipCause::BandFillsRim`]) or meeting it in places only
//!   ([`LipCause::BandCrossesRim`]) leaves no sound face beside the band: refused.
//! - **The result** is a proved body: the contract runs on it, on what the check of the far
//!   edge left of the budget, so a wrong placement is a refused body, never an unproved one. Nothing is owed.
//!
//! [`rim_band`] gives the same band's footprint as a planar region (the band's loop and its
//! far edge `free` beyond the loop's outside, so a groove cutter crosses the wall): lines and
//! arcs stay analytic, never the display tessellation.
//!
//! | pin | here |
//! |---|---|
//! | `lip::raise_band` | [`raise_band`] |
//! | `lip::rim_band` | [`rim_band`] |
//! | `lip::face_at` (the mesh nearest the point) | `face_at`: the planar face whose region holds the point's foot |
//! | `Piece`, `Arc`, `offset_loop`, `pieces`, `turn`, `profile` | the same, over `Vec3` |
//! | `rim_loops`, `piece_edge`, `wall` | `rim_loops`, `edge_of`, `wall` |
//! | `LipRefusal`, `fail(..)` strings | [`LipCause`] |
//! | the pin's history entries | the draft's lineage (`derive`) |

use core::f64::consts::TAU;

use scx_boolean::NoItems;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeShape, FaceId, FaceRecord, FaceSide, FinishCause, Origin, ShellId,
    VertexId, VertexRecord,
};
use scx_check::Contacts;
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{LoopPlacement, PlacementError, Region, Segment, placement};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::Feature;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_spending};

/// Which of the rim face's two loops the band runs along.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Rim {
    /// The face's outer loop (the pin's `outside`).
    Outer,
    /// The face's inner loop.
    Inner,
}

/// A lip: the band of the planar face at `at`, `width` wide along one of its loops, raised
/// `height` along the face's outward normal.
#[derive(Debug, Clone, Copy)]
pub struct Lip {
    /// A point on the rim face.
    pub at: Point3,
    /// How far the band reaches into the face, in mm.
    pub width: f64,
    /// How far it is raised, in mm.
    pub height: f64,
    /// The loop it follows.
    pub rim: Rim,
}

/// The footprint of a band ([`rim_band`]): the plane of the rim, its normal the face's
/// outward normal, and the band as a region in that plane's x, y coordinates.
#[derive(Debug, Clone)]
pub struct RimBand {
    /// The rim's plane, through the point given.
    pub plane: Frame,
    /// The band: its far edge and the loop it follows, the one as the outer loop and the
    /// other as the hole.
    pub region: Region,
}

/// Why a lip or a rim band was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LipCause {
    /// The width or height is not finite and above its floor.
    Size,
    /// The body is not in one piece (one shell).
    NotOneShell,
    /// No planar face of the body holds the point.
    NoFace,
    /// The face has no outer and one inner loop.
    NotARim,
    /// An edge of the loop has no length (or no direction).
    ZeroEdge,
    /// The offset closes an arc of the loop: the band is wider than its radius.
    OffsetClosesArc,
    /// The offset closes an edge of the loop: the corners at its ends take its length, or leave
    /// less of it than the resolution.
    OffsetClosesEdge,
    /// Two edges at a corner are parallel, so their offsets have no crossing.
    ParallelEdges,
    /// An arc meets another edge at a corner that is not tangent (pin: unsupported).
    ArcAtCorner,
    /// An arc not in the face's plane.
    ArcOffPlane,
    /// A rim edge of a curve the band cannot follow.
    RimCurve(&'static str),
    /// The band is as wide as the rim: no face would be left.
    BandFillsRim,
    /// The band's far edge crosses the rim's other edge in some places only.
    BandCrossesRim,
    /// Where the band's far edge lies was not decided.
    Placement(PlacementError),
    /// A profile of the band is not a region (it crosses itself).
    Profile,
    /// The step's budget ran out while the band's far edge was checked against itself.
    Exhausted(Exhausted),
    /// The caller stopped the operation.
    Cancelled,
    /// Writing the band's faces failed (the draft refused).
    Build,
    /// The edited body did not finish.
    Finish(FinishCause),
}

impl From<Exhausted> for LipCause {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for LipCause {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl Caused for LipCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Size
            | Self::NotOneShell
            | Self::NoFace
            | Self::NotARim
            | Self::ZeroEdge
            | Self::OffsetClosesArc
            | Self::OffsetClosesEdge
            | Self::ParallelEdges
            | Self::ArcOffPlane
            | Self::BandFillsRim
            | Self::BandCrossesRim
            | Self::Profile => ErrorKind::Refused,
            Self::ArcAtCorner | Self::RimCurve(_) | Self::Placement(_) => ErrorKind::Unsupported,
            Self::Exhausted(e) => e.kind(),
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Build | Self::Finish(_) => ErrorKind::Defect,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Size => "size",
            Self::NotOneShell => "not_one_shell",
            Self::NoFace => "no_face",
            Self::NotARim => "not_a_rim",
            Self::ZeroEdge => "zero_edge",
            Self::OffsetClosesArc => "offset_closes_arc",
            Self::OffsetClosesEdge => "offset_closes_edge",
            Self::ParallelEdges => "parallel_edges",
            Self::ArcAtCorner => "arc_at_corner",
            Self::ArcOffPlane => "arc_off_plane",
            Self::RimCurve(_) => "rim_curve",
            Self::BandFillsRim => "band_fills_rim",
            Self::BandCrossesRim => "band_crosses_rim",
            Self::Placement(_) => "placement",
            Self::Profile => "profile",
            Self::Exhausted(e) => e.name(),
            Self::Cancelled => "cancelled",
            Self::Build => "build",
            Self::Finish(_) => "finish",
        }
    }
}

type Failure = FeatureError<LipCause>;

fn fail(stage: Stage, cause: LipCause) -> Failure {
    FeatureError::Op {
        step: StepName::new(Feature::Lip, stage),
        cause,
    }
}

/// A boundary edge of the face: its ends and, for an arc, its circle (the centre and the
/// angle it turns through about the face's normal from `a` to `b`: positive counter-clockwise,
/// `+-2 pi` for a whole circle, whose ends are one point).
#[derive(Clone, Copy, Debug)]
struct Piece {
    a: Vec3,
    b: Vec3,
    arc: Option<Arc>,
}

#[derive(Clone, Copy, Debug)]
struct Arc {
    centre: Vec3,
    sweep: f64,
}

impl Piece {
    /// The point a fraction `f` of the way along the piece (an arc turning about `n`).
    fn at(&self, n: Vec3, f: f64) -> Vec3 {
        match self.arc {
            None => self.a + (self.b - self.a) * f,
            Some(Arc { centre, sweep }) => {
                let x = self.a - centre;
                let (s, c) = scx_num::fmath::sin_cos(f * sweep);
                centre + x * c + n.cross(x) * s
            }
        }
    }

    /// The piece moved by `d`.
    fn moved(&self, d: Vec3) -> Piece {
        Piece {
            a: self.a + d,
            b: self.b + d,
            arc: self.arc.map(|x| Arc {
                centre: x.centre + d,
                ..x
            }),
        }
    }
}

/// The face's loop moved `w` into the face (to the left of its edges, as a face's boundary has
/// its inside on the left), corners mitred where the offsets don't already meet.
///
/// Lines meet at the crossing of their offsets, unless they run on into each other; an end beside
/// an arc meets one within `tol` of it. A line is closed where nothing is left of it, or less than
/// `least`, the resolution: a side of just the resolution stays. What is left is the sum of moves
/// along the line, each rounded at the coordinates' size and, at a corner, over the sine of its
/// angle, so a side short of `least` by no more than that rounding is not less.
fn offset_loop(
    pieces: &[Piece],
    n: Vec3,
    w: f64,
    tol: f64,
    least: f64,
) -> Result<Vec<Piece>, LipCause> {
    let size = pieces
        .iter()
        .flat_map(|p| [p.a.length(), p.b.length()])
        .fold(w.abs(), f64::max);
    let grain = 16.0 * f64::EPSILON * size;
    let mut unsure = vec![2.0 * grain; pieces.len()];
    let left = |a: Vec3, b: Vec3| n.cross(b - a).normalized();
    let mut out: Vec<Piece> = Vec::new();
    for p in pieces {
        out.push(match p.arc {
            None => {
                let l = left(p.a, p.b).ok_or(LipCause::ZeroEdge)?;
                p.moved(l.as_vec() * w)
            }
            Some(arc) => {
                // Each point moves along its radius, to the left: towards the centre of an arc
                // turning counter-clockwise, away from that of one turning clockwise.
                let r = (p.a - arc.centre).length();
                let shift = if arc.sweep > 0.0 { -w } else { w };
                if r + shift <= tol {
                    return Err(LipCause::OffsetClosesArc);
                }
                let moved = |q: Vec3| arc.centre + (q - arc.centre) * ((r + shift) / r);
                Piece {
                    a: moved(p.a),
                    b: moved(p.b),
                    arc: Some(arc),
                }
            }
        });
    }
    // Joints: where the offsets don't meet (sharp corners of lines), the lines are extended or
    // cut back to their crossing.
    let k = out.len();
    for i in 0..k {
        let j = (i + 1) % k;
        let (Some(pi), Some(pj)) = (out.get(i).copied(), out.get(j).copied()) else {
            continue;
        };
        let (Some(wi), Some(wj)) = (pieces.get(i), pieces.get(j)) else {
            continue;
        };
        let meet = (pi.b - pj.a).length() < tol;
        // The ways the edges ran: a moved line keeps its own, but may have been cut to nothing at
        // its other end.
        let (d1, d2) = (wi.b - wi.a, wj.b - wj.a);
        let cr = d1.cross(d2);
        let sine = cr.length() / (d1.length() * d2.length());
        match (pi.arc, pj.arc) {
            // A crossing the numbers place to within the resolution.
            (None, None) if sine * least > grain => {
                let t = (pj.a - pi.a).cross(d2).dot(cr) / cr.length_squared();
                let x = pi.a + d1 * t;
                if let Some(e) = out.get_mut(i) {
                    e.b = x;
                }
                if let Some(e) = out.get_mut(j) {
                    e.a = x;
                }
                for k in [i, j] {
                    if let Some(u) = unsure.get_mut(k) {
                        *u += grain / sine;
                    }
                }
            }
            // One line in two pieces, or a line and an arc along each other.
            (None, None) if !meet || d1.dot(d2) <= 0.0 => return Err(LipCause::ParallelEdges),
            _ if !meet => return Err(LipCause::ArcAtCorner),
            _ => {
                if let Some(x) = out.get_mut(j) {
                    x.a = pi.b;
                }
            }
        }
    }
    let closed = |((was, is), unsure): ((&Piece, &Piece), &f64)| {
        let d = was.b - was.a;
        let left = (is.b - is.a).dot(d) / d.length();
        was.arc.is_none() && (left <= 0.0 || left < least - unsure)
    };
    if pieces.iter().zip(&out).zip(&unsure).any(closed) {
        return Err(LipCause::OffsetClosesEdge);
    }
    Ok(out)
}

/// Twice the signed area a loop turns about `n` (through points along the arcs: a whole
/// circle has one vertex, two semicircles two, whose polygon has no area).
fn turn(pieces: &[Piece], n: Vec3, about: Vec3) -> f64 {
    let ring: Vec<Vec3> = pieces
        .iter()
        .flat_map(|p| {
            if p.arc.is_some() {
                vec![p.a, p.at(n, 1.0 / 3.0), p.at(n, 2.0 / 3.0)]
            } else {
                vec![p.a]
            }
        })
        .collect();
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for (i, p) in ring.iter().enumerate() {
        if let Some(q) = ring.get((i + 1) % ring.len()) {
            sum += p.cross(*q);
        }
    }
    sum.dot(about)
}

/// A use of a face's loop: the edge, which way it is walked, and the vertex it starts at.
#[derive(Clone, Copy, Debug)]
struct Walk {
    edge: scx_brep::EdgeId,
    sense: Sense,
    from: VertexId,
}

/// The rim face read from the body: its loops as pieces and as walks, outer then inner.
struct Rim2 {
    face: FaceId,
    /// The face's outward normal.
    n: Vec3,
    outer: (Vec<Piece>, Vec<Walk>),
    inner: (Vec<Piece>, Vec<Walk>),
    /// The shells on the outward and the material side.
    sides: [ShellId; 2],
    /// The plane's x axis, for the frames made on it.
    x: Vec3,
    origin: Vec3,
}

fn vec3(p: Point3) -> Vec3 {
    p.to_vec()
}

fn extent(body: &Brep) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in body.vertices() {
        let p = v.point().to_array();
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let d = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    if d.is_finite() { d.length() } else { 0.0 }
}

/// The planar face of `body` at `at`, read as a rim.
fn read_rim(body: &Brep, at: Vec3) -> Result<Rim2, LipCause> {
    let size = extent(body);
    let near = size * 1e-3;
    let mut best: Option<(f64, scx_brep::Face<'_>)> = None;
    for f in body.faces() {
        let Surface::Plane(p) = f.surface() else {
            continue;
        };
        let fr = p.frame();
        let (o, z) = (vec3(fr.origin()), fr.z().as_vec());
        let d = (at - o).dot(z);
        if d.abs() > near {
            continue;
        }
        let uv = Point2::new((at - o).dot(fr.x().as_vec()), (at - o).dot(fr.y().as_vec()));
        if f.contains_uv(uv) != Some(scx_brep::UvSide::Inside) {
            continue;
        }
        if best.is_none_or(|(bd, _)| d.abs() < bd) {
            best = Some((d.abs(), f));
        }
    }
    let (_, face) = best.ok_or(LipCause::NoFace)?;
    let Surface::Plane(plane) = face.surface() else {
        return Err(LipCause::NoFace);
    };
    let fr = plane.frame();
    // The material is behind the face (a solid's face whose front is outside).
    let back_solid = face.shell(FaceSide::Back).region().is_solid();
    let z = fr.z().as_vec();
    let n = if back_solid { z } else { z * -1.0 };
    let sides = {
        let r = face.record();
        if back_solid {
            r.sides
        } else {
            [r.sides[1], r.sides[0]]
        }
    };
    let mut loops = face.loops();
    let (Some(l0), Some(l1), None) = (loops.next(), loops.next(), loops.next()) else {
        return Err(LipCause::NotARim);
    };
    let read = |lp: scx_brep::Loop<'_>| -> Result<(Vec<Piece>, Vec<Walk>), LipCause> {
        let mut pieces = Vec::new();
        let mut walks = Vec::new();
        for u in lp.uses() {
            let (a, b) = (vec3(u.start().point()), vec3(u.end().point()));
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(LipCause::RimCurve("a collapsed edge"));
            };
            let piece = match curve {
                Curve::Line(_) => Piece { a, b, arc: None },
                Curve::Circle(c) => {
                    // The parameter is the angle about the circle's axis, `sense` times the
                    // frame's z; it must lie along +-n.
                    let axis = c.frame().z().as_vec() * c.sense().sign();
                    if axis.cross(n).length() > 1e-9 {
                        return Err(LipCause::ArcOffPlane);
                    }
                    let along = if u.sense() == Sense::Forward {
                        1.0
                    } else {
                        -1.0
                    };
                    let sweep = (interval.max() - interval.min()) * along * axis.dot(n).signum();
                    Piece {
                        a,
                        b,
                        arc: Some(Arc {
                            centre: vec3(c.frame().origin()),
                            sweep,
                        }),
                    }
                }
                Curve::Ellipse(_) => return Err(LipCause::RimCurve("an ellipse")),
                Curve::Nurbs(_) => return Err(LipCause::RimCurve("a spline")),
                Curve::Parabola(_) | Curve::Hyperbola(_) => {
                    return Err(LipCause::RimCurve("a conic"));
                }
                _ => return Err(LipCause::RimCurve("a curve of another kind")),
            };
            pieces.push(piece);
            walks.push(Walk {
                edge: edge.id(),
                sense: u.sense(),
                from: u.start().id(),
            });
        }
        Ok((pieces, walks))
    };
    let (la, lb) = (read(l0)?, read(l1)?);
    let (outer, inner) = if turn(&la.0, n, n) >= turn(&lb.0, n, n) {
        (la, lb)
    } else {
        (lb, la)
    };
    Ok(Rim2 {
        face: face.id(),
        n,
        outer,
        inner,
        sides,
        x: fr.x().as_vec(),
        origin: vec3(fr.origin()),
    })
}

/// A piece as a segment of the plane `frame` (its z the face's normal, so an arc that turns
/// counter-clockwise about the normal turns forward).
fn segment(frame: &Frame, p: &Piece) -> Segment {
    let (o, x, y) = (vec3(frame.origin()), frame.x().as_vec(), frame.y().as_vec());
    let flat = |q: Vec3| Point2::new((q - o).dot(x), (q - o).dot(y));
    match p.arc {
        None => Segment::line(flat(p.a), flat(p.b)),
        Some(Arc { centre, sweep }) => {
            let sense = if sweep > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            if sweep.abs() >= TAU - 1e-9 {
                Segment::circle(flat(centre), (p.a - centre).length(), sense)
            } else {
                Segment::arc(flat(centre), flat(p.a), flat(p.b), sense)
            }
        }
    }
}

/// The loop's pieces as a profile: a source edge's vertex may be within its own tolerance of
/// its circle rather than on it, so the piece after an arc starts at the circle's evaluated end.
fn profile(frame: &Frame, pieces: &[Piece]) -> Vec<Segment> {
    let n = frame.z().as_vec();
    let mut pieces = pieces.to_vec();
    for i in 0..pieces.len() {
        let j = (i + 1) % pieces.len();
        let Some(piece) = pieces.get(i).copied() else {
            continue;
        };
        if piece.arc.is_some() {
            let end = piece.at(n, 1.0);
            if let Some(current) = pieces.get_mut(i) {
                current.b = end;
            }
            if i != j
                && let Some(next) = pieces.get_mut(j)
            {
                next.a = end;
            }
        }
    }
    pieces.iter().map(|p| segment(frame, p)).collect()
}

/// The exact footprint of a band along the planar rim of `body` at `at`: the loop chosen by
/// `rim` moved `width` into the face and `free` out of it (so a groove cutter crosses the
/// wall). Lines and circular arcs stay analytic, independent of any tessellation.
///
/// # Errors
///
/// [`LipCause`]: sizes that are not finite and positive ([`Size`](LipCause::Size)), a body
/// that is not one shell, no planar face at `at`, a face that is no rim, a rim edge that is
/// not a line or a circular arc, an offset the loop cannot take, and a footprint that is
/// not a region.
pub fn rim_band(
    body: &Brep,
    at: Point3,
    width: f64,
    free: f64,
    rim: Rim,
    doc: &scx_brep::Document,
) -> Result<RimBand, LipCause> {
    if !(width.is_finite() && width > 0.0 && free.is_finite() && free >= 0.0) {
        return Err(LipCause::Size);
    }
    let r = read_rim(body, vec3(at))?;
    let tol = (extent(body) * 1e-5).max(1e-7);
    let least = doc.resolution().zone().mm();
    let along = match rim {
        Rim::Outer => &r.outer.0,
        Rim::Inner => &r.inner.0,
    };
    let plane = Frame::new(at, r.n, r.x).ok_or(LipCause::NoFace)?;
    let into = profile(&plane, &offset_loop(along, r.n, width, tol, least)?);
    let away = profile(&plane, &offset_loop(along, r.n, -free, tol, least)?);
    let (outer, inner) = match rim {
        Rim::Outer => (away, into),
        Rim::Inner => (into, away),
    };
    let region =
        Region::new(outer, vec![inner], doc.resolution()).map_err(|_| LipCause::Profile)?;
    Ok(RimBand { plane, region })
}

/// The unit direction of `v`, or the zero vector.
fn unit(v: Vec3) -> Vec3 {
    v.normalized()
        .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec)
}

/// What the writer needs: the draft, the document and the edges made.
struct Writer<'d> {
    draft: Draft,
    doc: scx_brep::Document,
    sides: [ShellId; 2],
    _p: core::marker::PhantomData<&'d ()>,
}

type Use = (scx_brep::EdgeId, Sense);

impl Writer<'_> {
    fn vertex(&mut self, p: Vec3) -> Result<VertexId, LipCause> {
        self.draft
            .add_vertex(VertexRecord::new(p.to_point()))
            .map_err(|_| LipCause::Build)
    }

    /// The edge `a` to `b` (a line from point `pa` to `pb`), as the use that runs from `a`.
    fn line(&mut self, a: VertexId, pa: Vec3, b: VertexId, pb: Vec3) -> Result<Use, LipCause> {
        let line = Line::through(pa.to_point(), pb.to_point()).map_err(|_| LipCause::ZeroEdge)?;
        let one = Extent1d::new(0.0, 1.0).ok_or(LipCause::Build)?;
        let e = self
            .draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: one,
                },
                [a, b],
            ))
            .map_err(|_| LipCause::Build)?;
        Ok((e, Sense::Forward))
    }

    /// The edge along piece `p` from vertex `a` to `b` (a line, or an arc of its circle about
    /// `n`), as the use that runs from `a` to `b`.
    fn edge_of(&mut self, a: VertexId, b: VertexId, p: &Piece, n: Vec3) -> Result<Use, LipCause> {
        let Some(arc) = p.arc else {
            return self.line(a, p.a, b, p.b);
        };
        let r = (p.a - arc.centre).length();
        // The circle runs counter-clockwise about n from its x axis: from `a` when the piece
        // turns that way, else from `b` (the use then walks it backwards).
        let (first, ends, sense) = if arc.sweep > 0.0 {
            (p.a, [a, b], Sense::Forward)
        } else {
            (p.b, [b, a], Sense::Reversed)
        };
        let frame =
            Frame::new(arc.centre.to_point(), n, first - arc.centre).ok_or(LipCause::ZeroEdge)?;
        let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward)
            .map_err(|_| LipCause::ZeroEdge)?;
        let turn = Extent1d::new(0.0, arc.sweep.abs()).ok_or(LipCause::Build)?;
        let e = self
            .draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Circle(circle),
                    interval: turn,
                },
                ends,
            ))
            .map_err(|_| LipCause::Build)?;
        Ok((e, sense))
    }

    /// Adds the face on `surface` whose front is outside, with `loops` as given.
    fn face(&mut self, surface: Surface, loops: &[Vec<Use>]) -> Result<FaceId, LipCause> {
        let records = self
            .draft
            .exact_loops(&surface, loops, &self.doc)
            .map_err(|_| LipCause::Build)?;
        self.draft
            .add_face(FaceRecord::new(surface, self.sides, records))
            .map_err(|_| LipCause::Build)
    }
}

fn reversed(l: &[Use]) -> Vec<Use> {
    l.iter().rev().map(|(e, s)| (*e, s.reversed())).collect()
}

/// The wall raised along `p` (from `bottom` to `top`, joined by `up_a` and `up_b` from its
/// ends), its outside on the right of `p` seen from `n` (`right`) or on its left, as the
/// surface and the loop that runs counter-clockwise seen from outside.
fn wall(
    p: &Piece,
    n: Vec3,
    [bottom, top]: [Use; 2],
    [up_a, up_b]: [scx_brep::EdgeId; 2],
    right: bool,
) -> Result<(Surface, Vec<Use>), LipCause> {
    let mut lp = vec![
        bottom,
        (up_b, Sense::Forward),
        (top.0, top.1.reversed()),
        (up_a, Sense::Reversed),
    ];
    let surface = match p.arc {
        None => {
            let d = unit(p.b - p.a);
            if d == Vec3::new(0.0, 0.0, 0.0) {
                return Err(LipCause::ZeroEdge);
            }
            // The plane's normal d x n is the right of the piece.
            let z = if right { d.cross(n) } else { n.cross(d) };
            let frame = Frame::new(p.a.to_point(), z, d).ok_or(LipCause::ZeroEdge)?;
            Surface::Plane(Plane::new(frame))
        }
        Some(arc) => {
            let x = p.a - arc.centre;
            let frame = Frame::new(arc.centre.to_point(), n, x).ok_or(LipCause::ZeroEdge)?;
            // The right of an arc turning counter-clockwise about n is away from its axis.
            let away = (arc.sweep > 0.0) == right;
            let sense = if away {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Surface::Cylinder(
                Cylinder::new(frame, Length::from_mm(x.length()), sense)
                    .map_err(|_| LipCause::ZeroEdge)?,
            )
        }
    };
    // The loop runs up the piece's right: the outside there. On its left it runs the other way.
    if !right {
        lp = reversed(&lp);
    }
    Ok((surface, lp))
}

/// The two loops of a planar face with the front toward `out`: the larger as the outer loop
/// turning counter-clockwise about `out`, the other as the hole turning clockwise.
fn plane_loops(
    n: Vec3,
    out: Vec3,
    mut a: (Vec<Piece>, Vec<Use>),
    mut b: (Vec<Piece>, Vec<Use>),
) -> Vec<Vec<Use>> {
    let (ta, tb) = (turn(&a.0, n, out), turn(&b.0, n, out));
    let (outer, hole) = if ta.abs() >= tb.abs() {
        ((&mut a, ta), (&mut b, tb))
    } else {
        ((&mut b, tb), (&mut a, ta))
    };
    if outer.1 < 0.0 {
        outer.0.1 = reversed(&outer.0.1);
    }
    if hole.1 > 0.0 {
        hole.0.1 = reversed(&hole.0.1);
    }
    vec![outer.0.1.clone(), hole.0.1.clone()]
}

/// The body with the band of the rim face at `lip.at` raised.
///
/// The face is replaced by what is left of it beside the band; each piece of the loop gets a
/// wall rising to the band's top and each piece of the band's far edge a wall down to the
/// face; the band's top is the face offset. See the [module](self) for the choices.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`LipCause`]: a width or height that is not above `1e-6` mm and
/// finite at [`Stage::Params`]; a body that is not one shell, no planar face at the point, a
/// face that is no rim, or a rim or offset the band cannot follow at [`Stage::Select`]; a band
/// whose far edge crosses itself, as wide as the rim or crossing its other loop in part at
/// [`Stage::Select`]; the draft's
/// refusals at [`Stage::Make`]. [`FeatureError::Contract`] when the result fails the contract.
///
/// The check of the far edge and the contract spend one budget, which the report states and a
/// caller that meters its own ([`Cx::metered`]) is charged, also where the band is refused.
pub fn raise_band(body: &Brep, lip: &Lip, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, Failure> {
    let mut budget = cx.budget();
    let made = band_on(body, lip, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`raise_band`] on `budget`.
fn band_on(
    body: &Brep,
    lip: &Lip,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, Failure> {
    let (width, height) = (lip.width, lip.height);
    if !(width > 1e-6 && height > 1e-6 && width.is_finite() && height.is_finite()) {
        return Err(fail(Stage::Params, LipCause::Size));
    }
    cx.stop
        .check()
        .map_err(|why| fail(Stage::Select, why.into()))?;
    if body.shells().filter(|s| s.region().is_solid()).count() != 1 {
        return Err(fail(Stage::Select, LipCause::NotOneShell));
    }
    let size = extent(body);
    let tol = (size * 1e-7).max(1e-9) * 100.0;
    let sel = |c| fail(Stage::Select, c);
    let make = |c| fail(Stage::Make, c);
    let r = read_rim(body, vec3(lip.at)).map_err(sel)?;
    let outside = lip.rim == Rim::Outer;
    let n = r.n;
    let ((below, along), (other_pieces, other)) = if outside {
        (r.outer.clone(), r.inner.clone())
    } else {
        (r.inner.clone(), r.outer.clone())
    };
    // A unit for each edge before it is moved and copied, then as the check below goes.
    let mut go_on = || -> Result<(), LipCause> {
        cx.stop.check()?;
        Ok(budget.charge(1)?)
    };
    for _ in &below {
        go_on().map_err(sel)?;
    }
    let least = cx.doc.resolution().zone().mm();
    let moved = offset_loop(&below, n, width, tol, least).map_err(sel)?;
    // Where the band's far edge lies against the face's other loop, from the two loops' exact
    // lines and arcs, loops within `tol` (from the body's size) meeting.
    let plane = Frame::new(lip.at, n, r.x).ok_or_else(|| sel(LipCause::NoFace))?;
    let (far, other_loop) = (profile(&plane, &moved), profile(&plane, &other_pieces));
    // A far edge that crosses or touches itself bounds no band (across a neck, say). A side of just
    // the resolution stays (PF11884). A region allows for the rounding of the side's own place, but
    // the corners here are moved ones: it is asked for less by what those round to, and no more.
    let reach = moved.iter().map(|p| p.a.length()).fold(size, f64::max);
    let grain = (64.0 * f64::EPSILON * reach).min(1e-6 * least);
    let hair =
        Resolution::new(Length::from_mm(least - grain)).ok_or_else(|| sel(LipCause::Profile))?;
    Region::new_until(far.clone(), Vec::new(), hair, go_on)
        .map_err(sel)?
        .map_err(|_| sel(LipCause::Profile))?;
    let placed = placement(&far, &other_loop, tol).map_err(|e| sel(LipCause::Placement(e)))?;
    // The band's edge follows the outer loop (the other is the hole) or the hole (the other is
    // the outer loop): it clears the other loop on the face's side, or reaches past it.
    let past = match placed {
        LoopPlacement::Coincident => return Err(sel(LipCause::BandFillsRim)),
        LoopPlacement::Crossing => return Err(sel(LipCause::BandCrossesRim)),
        LoopPlacement::Inside => outside,
        LoopPlacement::Outside => !outside,
    };
    let k = moved.len();
    let up = n * height;
    let mut w = Writer {
        draft: body.edit(),
        doc: *cx.doc,
        sides: r.sides,
        _p: core::marker::PhantomData,
    };
    // The band's other edge, on the face, and the band's top edges above both.
    let averts: Vec<VertexId> = along.iter().map(|u| u.from).collect();
    let mut cverts = Vec::with_capacity(k);
    let (mut atop, mut ctop) = (Vec::with_capacity(k), Vec::with_capacity(k));
    for (b, m) in below.iter().zip(&moved) {
        cverts.push(w.vertex(m.a).map_err(make)?);
        atop.push(w.vertex(b.a + up).map_err(make)?);
        ctop.push(w.vertex(m.a + up).map_err(make)?);
    }
    let (mut cedges, mut atops, mut ctops) = (Vec::new(), Vec::new(), Vec::new());
    let (mut aup, mut cup) = (Vec::new(), Vec::new());
    for i in 0..k {
        let j = (i + 1) % k;
        let (Some(&ca), Some(&cb), Some(&ta), Some(&tb), Some(&da), Some(&db), Some(&va)) = (
            cverts.get(i),
            cverts.get(j),
            atop.get(i),
            atop.get(j),
            ctop.get(i),
            ctop.get(j),
            averts.get(i),
        ) else {
            return Err(make(LipCause::Build));
        };
        let (Some(pb), Some(pc)) = (below.get(i), moved.get(i)) else {
            return Err(make(LipCause::Build));
        };
        cedges.push(w.edge_of(ca, cb, pc, n).map_err(make)?);
        atops.push(w.edge_of(ta, tb, &pb.moved(up), n).map_err(make)?);
        ctops.push(w.edge_of(da, db, &pc.moved(up), n).map_err(make)?);
        aup.push(w.line(va, pb.a, ta, pb.a + up).map_err(make)?.0);
        cup.push(w.line(ca, pc.a, da, pc.a + up).map_err(make)?.0);
    }
    // The old face goes; the rest of it is its other loop and the band's edge as a loop of its
    // own (a band that reaches past the other loop leaves the underside of its overhang,
    // facing the other way).
    w.draft.remove_face(r.face);
    let out_rest = if past { n * -1.0 } else { n };
    let rest_plane =
        Frame::new(r.origin.to_point(), out_rest, r.x).ok_or_else(|| make(LipCause::Build))?;
    let other_uses: Vec<Use> = other.iter().map(|u| (u.edge, u.sense)).collect();
    let rest_loops = plane_loops(
        n,
        out_rest,
        (moved.clone(), cedges.clone()),
        (other_pieces, other_uses),
    );
    let rest = w
        .face(Surface::Plane(Plane::new(rest_plane)), &rest_loops)
        .map_err(make)?;
    // Walls: along the face's loop (the band's outside continues the walls below, on the
    // loop's right) and along the band's edge (its outside on that edge's left).
    let mut walls = Vec::with_capacity(2 * k);
    let below_uses: Vec<Use> = along.iter().map(|u| (u.edge, u.sense)).collect();
    for (right, pieces, bottoms, tops, ups) in [
        (true, &below, &below_uses, &atops, &aup),
        (false, &moved, &cedges, &ctops, &cup),
    ] {
        for i in 0..k {
            let j = (i + 1) % k;
            let (Some(p), Some(&bottom), Some(&top), Some(&ua), Some(&ub)) = (
                pieces.get(i),
                bottoms.get(i),
                tops.get(i),
                ups.get(i),
                ups.get(j),
            ) else {
                return Err(make(LipCause::Build));
            };
            let (surface, lp) = wall(p, n, [bottom, top], [ua, ub], right).map_err(make)?;
            let f = w.face(surface, &[lp]).map_err(make)?;
            walls.push((f, i, right));
        }
    }
    // The band's top: above the face's loop as it runs, above the band's edge the other way.
    let top_plane = {
        let o = below
            .first()
            .map(|p| p.a + up)
            .ok_or_else(|| make(LipCause::Build))?;
        Frame::new(o.to_point(), n, r.x).ok_or_else(|| make(LipCause::Build))?
    };
    let lifted = |ps: &[Piece]| -> Vec<Piece> { ps.iter().map(|p| p.moved(up)).collect() };
    let top_loops = plane_loops(
        n,
        n,
        (lifted(&below), atops.clone()),
        (lifted(&moved), ctops.clone()),
    );
    let top = w
        .face(Surface::Plane(Plane::new(top_plane)), &top_loops)
        .map_err(make)?;
    // Lineage: the rest of the face is the face trimmed, each wall is made along the loop edge
    // it rises from (the band's inner wall along the edge it runs beside), the top is an
    // offset of the face.
    let derive = |w: &mut Writer<'_>, f: FaceId, o: Origin| {
        w.draft.derive(f, o).map_err(|_| make(LipCause::Build))
    };
    derive(&mut w, rest, Origin::Face(r.face))?;
    for (f, i, _) in &walls {
        let e = along
            .get(*i)
            .map(|u| u.edge)
            .ok_or_else(|| make(LipCause::Build))?;
        derive(&mut w, *f, Origin::Edge(e))?;
    }
    derive(&mut w, top, Origin::Offset(scx_brep::Entity::Face(r.face)))?;
    let (brep, changes) = w
        .draft
        .finish(&cx.doc.clone())
        .map_err(|un| make(LipCause::Finish(un.cause)))?;
    let done = Done::new(brep, changes, Report::empty(0));
    exit_spending(Feature::Lip, body, done, cx, Contacts::Refused, budget)
}
