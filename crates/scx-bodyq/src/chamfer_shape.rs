// Written for solidcorex. Apache-2.0.
//! [`chamfer_shape`]: whether a face has the shape of a chamfer, read from the body as it stands
//! (row `PF13486`, rulings D214 and D216). Who made the face, and how, is not asked.
//!
//! **The shape.** One strip between two faces that would meet in a sharp edge if carried on. In sections
//! square to that virtual edge the strip's setback on each of the two is positive and the same all
//! along the run, its section is straight, and both setbacks are small beside their faces. The two setbacks need not
//! be equal (1 x 2), and each stays with its own face.
//!
//! **How it is read.**
//! 1. Faces split without need are joined first ([`faces_on_one_surface`]): the pieces of the strip, and
//!    those of each face beside it. Two pieces beside the strip that share no edge are one face too where
//!    they lie on one surface.
//! 2. Every two faces beside the strip are a candidate pair. At places along the edge each shares with
//!    the strip, the point of the virtual edge is found whose section holds that place, on the two surfaces
//!    carried on ([`Work::corner`]). Its distance is the setback there. At the strip's ends the distances
//!    run from nothing to the strip's length, so an end is no side of it. A hole or a slot only
//!    takes away places.
//! 3. The pair must be the only one.
//! 4. Each setback is compared with the full width of its face, counted along the section between its
//!    virtual edges: the setback, the face to where it first ends, and there the setback of a strip or a round
//!    that takes off its far edge ([`Work::cut_back`]), a strip's up to [`NARROW`] of the whole and a round's up
//!    to [`WIDE`]. So a cut on the far edge changes nothing. Up to
//!    [`NARROW`] of it the strip is a chamfer, up to [`WIDE`] it is unclear, above it is none. That is asked on
//!    every section, and the greater part of the run decides: a hole or a slot across less than half of it does
//!    not count, one that runs all along does. Where the parts are so near to half each that the places
//!    read could turn the answer, [`DENSE`] places are read, and if that settles nothing it is unclear.
//! 5. Where one of the two faces is itself cut off a corner together with the strip, the two are side by
//!    side ([`Unclear::SideBySide`]), whichever of them is asked. So they are where that face is a chamfer by
//!    1 to 4 too, with the strip as one of its faces, and the strip is not the narrower of the two. So on a regular
//!    hexagonal or octagonal bar every face is unclear. On a square bar 10 wide with its four edges cut by `c` the
//!    shape alone decides which faces are the chamfers, the narrower ones: to `c = 2.929` the cuts,
//!    above that the lands left between them, `10 - 2 c` wide. There, and to `c = 3.333`, a cut is a chamfer
//!    where it is the only one and unclear where all four edges are cut.
//!
//! Analytic faces and their spline copies are read alike: a net that is proved to be an analytic surface
//! is read as that one ([`FaceSurface::recognized`](crate::FaceSurface::recognized)), any other is carried
//! on by its own continuation, and a procedural surface is read on its net.
//!
//! **What is proved.** Between planes along straight edges a setback is linear along the edge, and both
//! ends are read. Everything else is read at places ([`ChamferShape::sampled`]).
//!
//! The work is a unit for every edge, place and foot read, paid before it is read. It grows with the
//! edges of the faces beside the strip, and with the square of the number of those faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, extend_by_margin};

use crate::error::BodyqError;
use crate::face_surface::face_surface;
use crate::geom::ABOVE;
use crate::one_surface::{face_covers, faces_on_one_surface};

/// A strip is a chamfer where each setback is at most this part of its face's full width (ruling D216), within
/// [`SAME`] of it.
pub const NARROW: f64 = 1.0 / 3.0;
/// Above this part, within [`SAME`] of it, it is none.
pub const WIDE: f64 = 0.5;
/// Two faces run smoothly into each other where the sine of the angle between their normals is at most this.
const SMOOTH: f64 = 1e-3;
/// Places read along a run where fewer could turn the answer.
const DENSE: usize = 2048;
/// A strip's section may bow by this part of its width and still be straight.
const BOW: f64 = 1e-3;
/// Two setbacks along the run are the same within this part of them ([`SAME_SIZE`](crate::SAME_SIZE), as
/// a radius is). A chamfer that runs on past the end of a face it was made on, into the next one's, leaves the
/// exact setback by some 1e-5 of it there.
const SAME: f64 = crate::SAME_SIZE;
/// A setback is known where its error bound is at most this part of it.
const KNOWN: f64 = 0.02;
/// Steps to the virtual edge. Planes take one, and the steps converge quadratically.
const STEPS: usize = 24;
/// Places read inside a straight edge; four times as many on any other, and on each span of a spline at
/// least two.
const PLACES: usize = 16;
/// The chord from a strip's edge to where its face ends runs along the face where the face is no
/// farther from the chord's middle than this part of it. Across a bore it is half.
const ALONG: f64 = 0.3;

/// A face beside a chamfer.
#[derive(Debug, Clone, PartialEq)]
pub struct ChamferSide {
    /// Its pieces on one surface, the first one beside the strip.
    pub faces: Vec<FaceId>,
    /// How far the strip's edge on it stands from the virtual sharp edge.
    pub setback: Length,
    /// Its full width, between its virtual edges (module docs, 4): the median over the run.
    pub width: Length,
}

/// A strip and the two faces it runs between.
#[derive(Debug, Clone, PartialEq)]
pub struct ChamferShape {
    /// The pieces of the strip, the asked one first.
    pub strip: Vec<FaceId>,
    /// The two faces, the one with the smaller face id first.
    pub sides: [ChamferSide; 2],
    /// The strip's width across the run.
    pub width: Length,
    /// Whether the setbacks are read at places alone (module docs).
    pub sampled: bool,
}

/// Why a strip that could be a chamfer is not read as one.
#[derive(Debug, Clone, PartialEq)]
pub enum Unclear {
    /// More than one pair of faces beside it would do.
    Pairs,
    /// It and this face beside it cut off one corner together.
    SideBySide(FaceId),
    /// Its setback on this face is between [`NARROW`] and [`WIDE`] of the face's full width, or too near to
    /// either to tell.
    Wide(FaceId),
}

/// What a face is, by its shape ([`chamfer_shape`]).
#[derive(Debug, Clone, PartialEq)]
pub enum StripShape {
    /// A chamfer.
    Chamfer(ChamferShape),
    /// It could be one, and why it is not taken for one.
    Unclear {
        /// The reason.
        why: Unclear,
        /// The two faces it would run between, each with its pieces; more than one such pair with
        /// [`Unclear::Pairs`] alone.
        between: Vec<[Vec<FaceId>; 2]>,
    },
    /// Not a chamfer.
    Other,
}

/// A curve edge, and points along it dense enough to bracket where a plane cuts it.
struct Rim<'b> {
    edge: EdgeId,
    /// The face behind it, or beside the strip.
    face: FaceId,
    curve: &'b Curve,
    points: Vec<(f64, Point3)>,
}

/// A place on an edge between the strip and a face beside it.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    /// The unit direction into the face, square to the edge.
    into: Vec3,
    /// The length of edge it stands for; 0 at an edge's ends.
    weight: f64,
}

/// A place, and the normal of the section through it.
type Section = (Place, Vec3);

/// A face beside the strip, its pieces joined.
struct Side<'b> {
    /// The least id of its faces: the name that no order of reading changes.
    name: FaceId,
    faces: Vec<FaceId>,
    surface: Surface,
    over: Extent2d,
    rails: Vec<Rim<'b>>,
    places: Vec<Place>,
}

/// Where a pair's sections lie, and what they read.
struct Fit {
    setbacks: [f64; 2],
    width: f64,
    /// For each side and each of its places with a weight: the place, and the section's normal.
    sections: [Vec<Section>; 2],
    /// The two surfaces carried on.
    on: [Surface; 2],
}

/// A setback beside its face's full width.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Room {
    Narrow,
    Unclear,
    Wide,
}

/// What lies behind a far edge of a face: how far it has cut the face back, and whether it is a round.
#[derive(Clone, Copy)]
struct Cut {
    back: f64,
    smooth: bool,
}

impl Cut {
    const NONE: Self = Self {
        back: 0.0,
        smooth: false,
    };

    /// What of it counts to the full width of a face that is `whole` wide without it. A round does up to
    /// [`WIDE`]. A strip does where it could be a chamfer itself: any more is a face of its own, as
    /// the side of a square bar is behind a cut edge.
    fn counted(self, whole: f64) -> f64 {
        let most = if self.smooth { WIDE } else { NARROW };
        if self.back <= most * (1.0 + SAME) * (whole + self.back) {
            self.back
        } else {
            0.0
        }
    }
}

/// A face's full width, and the room a setback has on it.
#[derive(Clone, Copy)]
struct Span {
    width: f64,
    room: Room,
}

struct Work<'a> {
    body: &'a Brep,
    approx: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// Whether face `face` of `body` has the shape of a chamfer (module docs), and between which faces.
///
/// Each setback is measured against its own face's full width, between that face's virtual edges. Up to
/// [`NARROW`] of it is a chamfer, up to [`WIDE`] is unclear, more is none. What cuts off the face's far edge is
/// added back to the full width, a strip where it is at most [`NARROW`] of that width and a round where it
/// is at most [`WIDE`] (ruling of 01-01 on D216); anything larger is a face of its own, and the width ends at it.
///
/// # Errors
///
/// Refused for a face the body does not have; [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`].
pub fn chamfer_shape(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<StripShape, BodyqError> {
    let approx = body.resolution().approx().mm();
    let mut w = Work {
        body,
        approx,
        budget,
        stop,
    };
    let strip = w.joined(face)?;
    let sides = w.beside(&strip, &BTreeSet::new())?;
    let mut fits: Vec<(usize, usize, Fit)> = Vec::new();
    for (i, a) in sides.iter().enumerate() {
        for (j, b) in sides.iter().enumerate().skip(i + 1) {
            if let Some(fit) = w.corner(a, b)?
                && w.straight(face, a, b, &fit)?
            {
                fits.push((i, j, fit));
            }
        }
    }
    let mut read = Vec::new();
    for (i, j, fit) in fits {
        let (Some(a), Some(b)) = (sides.get(i), sides.get(j)) else {
            continue;
        };
        let spans = w.spans(a, b, &fit, &strip)?;
        read.push((a, b, fit, spans));
    }
    if read.len() > 1 {
        let close = read
            .iter()
            .any(|(.., spans)| spans.iter().all(|x| x.room < Room::Wide));
        return Ok(if close {
            StripShape::Unclear {
                why: Unclear::Pairs,
                between: read.iter().map(|(a, b, ..)| between(a, b)).collect(),
            }
        } else {
            StripShape::Other
        });
    }
    let Some((a, b, fit, spans)) = read.pop() else {
        return Ok(StripShape::Other);
    };
    let unclear = |why| StripShape::Unclear {
        why,
        between: vec![between(a, b)],
    };
    let shares = [0, 1].map(|k| part(&fit, &spans, k));
    let room = spans[0].room.max(spans[1].room);
    for (near, far) in [(a, b), (b, a)] {
        if w.side_by_side(&strip, (room, shares), near, far)? {
            return Ok(unclear(Unclear::SideBySide(near.name)));
        }
    }
    match room {
        Room::Narrow => {}
        Room::Unclear => {
            let on = if shares[0] >= shares[1] { a } else { b };
            return Ok(unclear(Unclear::Wide(on.name)));
        }
        Room::Wide => return Ok(StripShape::Other),
    }
    let sampled = !(flat(a) && flat(b));
    let side = |s: &Side<'_>, k: usize| ChamferSide {
        faces: s.faces.clone(),
        setback: Length::from_mm(fit.setbacks.get(k).copied().unwrap_or(0.0)),
        width: Length::from_mm(spans.get(k).map_or(0.0, |x| x.width)),
    };
    let mut sides = [side(a, 0), side(b, 1)];
    if b.name < a.name {
        sides.reverse();
    }
    Ok(StripShape::Chamfer(ChamferShape {
        strip,
        sides,
        width: Length::from_mm(fit.width),
        sampled,
    }))
}

/// The pieces of two faces, the one with the smaller name first.
fn between(a: &Side<'_>, b: &Side<'_>) -> [Vec<FaceId>; 2] {
    let (a, b) = if b.name < a.name { (b, a) } else { (a, b) };
    [a.faces.clone(), b.faces.clone()]
}

/// The part of its face's full width that setback `k` takes.
fn part(fit: &Fit, spans: &[Span; 2], k: usize) -> f64 {
    match (fit.setbacks.get(k), spans.get(k)) {
        (Some(d), Some(span)) => d / span.width,
        _ => f64::INFINITY,
    }
}

/// Whether the strip with the shares `a` is narrower than the one with `b`: by its greater share, and
/// where those are the same by the other.
fn narrower(a: [f64; 2], b: [f64; 2]) -> bool {
    let order = |[x, y]: [f64; 2]| [x.max(y), x.min(y)];
    for (x, y) in order(a).into_iter().zip(order(b)) {
        if (x - y).abs() > SAME * x.max(y) {
            return x < y;
        }
    }
    false
}

/// Whether `setback` is within the part `limit` of the full width on the greater part of the run; `None` where
/// the places read, as far apart as they are, could say either.
fn within_part(widths: &[(f64, f64)], setback: f64, limit: f64) -> Option<bool> {
    let fits = |w: f64| setback <= limit * (1.0 + SAME) * w;
    let all: f64 = widths.iter().map(|x| x.1).sum();
    let good: f64 = widths.iter().filter(|x| fits(x.0)).map(|x| x.1).sum();
    let most = widths.iter().map(|x| x.1).fold(0.0, f64::max);
    let next = widths.iter().skip(1).chain(widths.first());
    let turns = widths
        .iter()
        .zip(next)
        .filter(|(x, y)| fits(x.0) != fits(y.0))
        .count();
    // each turn lies somewhere between two places
    let doubt = if turns == 0 {
        0.0
    } else {
        (turns + 1) as f64 * most
    };
    ((good - 0.5 * all).abs() > doubt || turns == 0).then_some(good >= 0.5 * all)
}

fn room(widths: &[(f64, f64)], setback: f64) -> Option<Room> {
    match (
        within_part(widths, setback, NARROW),
        within_part(widths, setback, WIDE),
    ) {
        (Some(true), _) => Some(Room::Narrow),
        (Some(false), Some(true)) => Some(Room::Unclear),
        (_, Some(false)) => Some(Room::Wide),
        _ => None,
    }
}

/// A plane met by the strip along lines alone.
fn flat(s: &Side<'_>) -> bool {
    matches!(s.surface, Surface::Plane(_))
        && s.rails.iter().all(|r| matches!(r.curve, Curve::Line(_)))
}

impl<'a> Work<'a> {
    fn pay(&mut self, units: usize) -> Result<(), BodyqError> {
        self.stop.check()?;
        Ok(self.budget.charge(units as u64)?)
    }

    /// `face` and the faces it is split from.
    fn joined(&mut self, face: FaceId) -> Result<Vec<FaceId>, BodyqError> {
        self.pay(1)?;
        Ok(faces_on_one_surface(self.body, &[face], &[], self.budget, self.stop)?.faces)
    }

    /// The edges of the faces `of` that lead out of them: the edge, and the face behind it.
    fn outline(&mut self, of: &[FaceId]) -> Result<Vec<(EdgeId, FaceId, FaceId)>, BodyqError> {
        let all: BTreeSet<FaceId> = of.iter().copied().collect();
        let mut out = Vec::new();
        for &f in of {
            let Some(face) = self.body.face(f) else {
                continue;
            };
            for u in face.uses() {
                self.pay(1)?;
                let mut fins = u.edge().fins();
                if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) {
                    let other = if a.face == f { b.face } else { a.face };
                    if !all.contains(&other) {
                        out.push((u.edge().id(), f, other));
                    }
                }
            }
        }
        Ok(out)
    }

    /// The faces beside `strip`, each joined with its pieces, without those of `but`.
    fn beside(
        &mut self,
        strip: &[FaceId],
        but: &BTreeSet<FaceId>,
    ) -> Result<Vec<Side<'a>>, BodyqError> {
        let mut sides: Vec<Side<'a>> = Vec::new();
        let mut known: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (edge, _, other) in self.outline(strip)? {
            if but.contains(&other) {
                continue;
            }
            let Some((rail, places)) = self.rail(edge, other, 0)? else {
                continue;
            };
            let mut at = known.get(&other).copied();
            if at.is_none() {
                for (i, s) in sides.iter().enumerate() {
                    if self.same(s, other, &rail)? {
                        at = Some(i);
                        break;
                    }
                }
                // a piece of a face already met that shares no edge with it
                if let Some(i) = at
                    && let Some(s) = sides.get_mut(i)
                {
                    let more = self.joined(other)?;
                    known.extend(more.iter().map(|&f| (f, i)));
                    s.name = more.iter().copied().fold(s.name, FaceId::min);
                    s.faces.extend(more);
                }
            }
            if let Some(s) = at.and_then(|i| sides.get_mut(i)) {
                s.rails.push(rail);
                s.places.extend(places);
                continue;
            }
            let (surface, over) = self.surface(other)?;
            let faces = self.joined(other)?;
            known.extend(faces.iter().map(|&f| (f, sides.len())));
            sides.push(Side {
                name: faces.iter().copied().fold(other, FaceId::min),
                faces,
                surface,
                over,
                rails: vec![rail],
                places,
            });
        }
        Ok(sides)
    }

    /// Whether `other`, met along `rail`, lies on the surface of `side`.
    fn same(&mut self, side: &Side<'a>, other: FaceId, rail: &Rim<'_>) -> Result<bool, BodyqError> {
        for &(_, p) in &rail.points {
            let Some((q, _)) = self.foot(&side.surface, None, p)? else {
                return Ok(false);
            };
            if q.distance(p) > self.approx {
                return Ok(false);
            }
        }
        let Some(&one) = side.faces.first() else {
            return Ok(false);
        };
        let (Some(a), Some(b)) = (self.body.face(one), self.body.face(other)) else {
            return Ok(false);
        };
        if a.surface() == b.surface() {
            return Ok(true);
        }
        let onto = |w: &mut Self, f, s| face_covers(w.body, f, s, w.approx, w.budget, w.stop);
        Ok(onto(self, other, a.surface())?.is_ok() && onto(self, one, b.surface())?.is_ok())
    }

    /// The surface `face` is read on: the analytic one it is proved to be, else its own.
    fn surface(&mut self, face: FaceId) -> Result<(Surface, Extent2d), BodyqError> {
        let read = face_surface(self.body, face)?;
        let own = read.surface();
        if matches!(own, Surface::Nurbs(_) | Surface::Procedural(_)) {
            self.pay(1)?;
            let within = Accuracy::new(Length::from_mm(self.approx));
            if let Some(within) = within
                && let Some(found) = read.recognized(within, self.budget, self.stop)?
            {
                return Ok((found.surface, read.domain()));
            }
        }
        Ok((drawn(own), read.domain()))
    }

    /// The edge as a [`Rim`]; `None` for one collapsed to a point.
    fn rim(&mut self, edge: EdgeId, face: FaceId) -> Result<Option<Rim<'a>>, BodyqError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.body.edge(edge).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let n = steps(curve, interval);
        self.pay(n + 1)?;
        let points = (0..=n)
            .map(|k| {
                let t = within(interval, k as f64 / n as f64);
                (t, curve.point(t))
            })
            .collect();
        Ok(Some(Rim {
            edge,
            face,
            curve,
            points,
        }))
    }

    /// An edge between the strip and `face`, with the places read on it: `least` or more.
    fn rail(
        &mut self,
        edge: EdgeId,
        face: FaceId,
        least: usize,
    ) -> Result<Option<(Rim<'a>, Vec<Place>)>, BodyqError> {
        let Some(rim) = self.rim(edge, face)? else {
            return Ok(None);
        };
        let (Some(e), Some(f)) = (self.body.edge(edge), self.body.face(face)) else {
            return Ok(None);
        };
        let Some(fin) = e.fins().find(|n| n.face == face) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        let inner = match curve {
            Curve::Line(_) => PLACES.max(least),
            _ => (4 * PLACES).max(least).max(steps(curve, interval) / 2),
        };
        let length: f64 = rim
            .points
            .windows(2)
            .map(|p| match p {
                [(_, a), (_, b)] => a.distance(*b),
                _ => 0.0,
            })
            .sum();
        let weight = length / inner as f64;
        let spots = core::iter::once((0.0, 0.0))
            .chain((0..inner).map(|k| ((k as f64 + 0.5) / inner as f64, weight)))
            .chain(core::iter::once((1.0, 0.0)));
        let mut places = Vec::new();
        let mut near = None;
        for (s, weight) in spots {
            let jet = curve.jet::<1>(within(interval, s), Approach::Above);
            let Some((_, uv)) = self.foot(f.surface(), near, jet.point)? else {
                continue;
            };
            near = Some(uv);
            let run = if fin.sense == Sense::Forward {
                jet.d[0]
            } else {
                -jet.d[0]
            };
            let Some(n) = f.surface().normal(uv, ABOVE) else {
                continue;
            };
            if let Some((_, into)) = n.as_vec().cross(run).length_and_unit() {
                places.push(Place {
                    at: jet.point,
                    into: into.as_vec(),
                    weight,
                });
            }
        }
        Ok(Some((rim, places)))
    }

    /// The point of `s` nearest `p` and its uv, carried on past a face where `s` is.
    fn foot(
        &mut self,
        s: &Surface,
        near: Option<Point2>,
        p: Point3,
    ) -> Result<Option<(Point3, Point2)>, BodyqError> {
        self.pay(1)?;
        match s.invert(p, near, None, self.budget, self.stop) {
            Ok(i) => {
                let foot = i.into_foot();
                Ok(Some((foot.point, foot.at)))
            }
            Err(scx_surface::SurfaceError::Exhausted(e)) => Err(e.into()),
            Err(scx_surface::SurfaceError::Stopped) => Err(BodyqError::Cancelled),
            // no foot is found there: no corner is read from it
            Err(_) => Ok(None),
        }
    }

    /// The point where `a` and `b` meet whose section, square to both, holds `p`; the section's
    /// normal there; and the sine of the angle the two meet at.
    fn meet(
        &mut self,
        a: &Surface,
        b: &Surface,
        p: Point3,
    ) -> Result<Option<(Point3, Vec3, f64)>, BodyqError> {
        let (mut at, mut near) = (p, [None, None]);
        let scale = 1.0 + p.to_vec().length();
        for _ in 0..STEPS {
            let (Some((qa, ua)), Some((qb, ub))) =
                (self.foot(a, near[0], at)?, self.foot(b, near[1], at)?)
            else {
                return Ok(None);
            };
            near = [Some(ua), Some(ub)];
            let (Some(na), Some(nb)) = (a.normal(ua, ABOVE), b.normal(ub, ABOVE)) else {
                return Ok(None);
            };
            let (na, nb) = (na.as_vec(), nb.as_vec());
            let Some((sin, along)) = na.cross(nb).length_and_unit() else {
                return Ok(None);
            };
            // the point p + x na + y nb on both tangent planes
            let (c, da, db) = (na.dot(nb), na.dot(qa - p), nb.dot(qb - p));
            let det = sin * sin;
            let next = p + na * ((da - c * db) / det) + nb * ((db - c * da) / det);
            let moved = next.distance(at);
            if !moved.is_finite() {
                return Ok(None);
            }
            at = next;
            if moved <= 1e-13 * scale + 1e-4 * self.approx {
                // a net that ends short of the corner has its foot on its end
                let short = qa.distance(at).max(qb.distance(at)) > self.approx;
                return Ok((!short).then_some((at, along.as_vec(), sin)));
            }
        }
        Ok(None)
    }

    /// `a` and `b` as the two sides of a strip (module docs, 2): `None` where they meet in no sharp edge, or a
    /// setback is not positive and constant.
    fn corner(&mut self, a: &Side<'_>, b: &Side<'_>) -> Result<Option<Fit>, BodyqError> {
        let (on_a, on_b) = (self.carried(a, b)?, self.carried(b, a)?);
        let Some((sa, first)) = self.setback(&a.places, &on_a, &on_b)? else {
            return Ok(None);
        };
        let Some((sb, second)) = self.setback(&b.places, &on_b, &on_a)? else {
            return Ok(None);
        };
        let mut widths = Vec::new();
        for &(place, along) in &first {
            self.pay(count(&b.rails))?;
            let over = nearest(b, place.at, along);
            widths.extend(over.map(|q| (place.at.distance(q), place.weight)));
        }
        // no section meets both edges: they do not run beside each other
        let Some(width) = median(widths) else {
            return Ok(None);
        };
        Ok(Some(Fit {
            setbacks: [sa, sb],
            width,
            sections: [first, second],
            on: [on_a, on_b],
        }))
    }

    /// The surface of `a`, carried on far enough to meet `b`'s where it is a net.
    fn carried(&mut self, a: &Side<'_>, b: &Side<'_>) -> Result<Surface, BodyqError> {
        let Surface::Nurbs(net) = &a.surface else {
            return Ok(a.surface.clone());
        };
        let Some(from) = a.places.iter().find(|p| p.weight > 0.0) else {
            return Ok(a.surface.clone());
        };
        let points = || b.rails.iter().flat_map(|r| &r.points);
        self.pay(points().count())?;
        let gap = points()
            .map(|(_, q)| q.distance(from.at))
            .fold(f64::INFINITY, f64::min);
        // the continuation writes the net's points again, at most twice for each of the four sides
        self.pay(8 * net.points().points().len())?;
        Ok(if gap.is_finite() {
            extend_by_margin(&a.surface, a.over, 4.0 * gap).0
        } else {
            a.surface.clone()
        })
    }

    /// The one setback of `places` on `own` from where it meets `other`, and the sections.
    fn setback(
        &mut self,
        places: &[Place],
        own: &Surface,
        other: &Surface,
    ) -> Result<Option<(f64, Vec<Section>)>, BodyqError> {
        let (mut least, mut most, mut error) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        let (mut sections, mut all) = (Vec::new(), Vec::new());
        for &place in places {
            let Some((v, along, sin)) = self.meet(own, other, place.at)? else {
                return Ok(None);
            };
            let back = place.at - v;
            let d = back.length();
            // the face lies on the far side of its edge from the corner
            if back.dot(place.into) <= 0.5 * d {
                return Ok(None);
            }
            (least, most) = (least.min(d), most.max(d));
            error = error.max(2.0 * self.approx * (1.0 + 1.0 / sin));
            if most - least > (2.0 * error).max(SAME * least) || error > KNOWN * least {
                return Ok(None);
            }
            if place.weight > 0.0 {
                sections.push((place, along));
                all.push((d, place.weight));
            }
        }
        Ok(median(all).map(|d| (d, sections)))
    }

    /// Whether the strip's section is a straight line: the middle between its two edges is on it.
    fn straight(
        &mut self,
        face: FaceId,
        a: &Side<'_>,
        b: &Side<'_>,
        fit: &Fit,
    ) -> Result<bool, BodyqError> {
        let Some(strip) = self.body.face(face).map(|f| drawn(f.surface())) else {
            return Ok(false);
        };
        for (to, sections) in [(b, &fit.sections[0]), (a, &fit.sections[1])] {
            for &(place, along) in sections {
                self.pay(count(&to.rails))?;
                let Some(q) = nearest(to, place.at, along) else {
                    continue;
                };
                let mid = place.at + (q - place.at) * 0.5;
                let Some((on, _)) = self.foot(&strip, None, mid)? else {
                    return Ok(false);
                };
                if on.distance(mid) > (BOW * fit.width).max(2.0 * self.approx) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The full widths of a pair's faces beside `strip`, and the room its setbacks have there.
    fn spans(
        &mut self,
        a: &Side<'_>,
        b: &Side<'_>,
        fit: &Fit,
        strip: &[FaceId],
    ) -> Result<[Span; 2], BodyqError> {
        let [da, db] = fit.setbacks;
        let [on_a, on_b] = &fit.on;
        Ok([
            self.span(a, (da, &fit.sections[0]), [on_a, on_b], strip)?,
            self.span(b, (db, &fit.sections[1]), [on_b, on_a], strip)?,
        ])
    }

    /// The full width of `side` beside `strip` (module docs, 4). `on` is its surface carried on, and the
    /// other face's.
    fn span(
        &mut self,
        side: &Side<'_>,
        (setback, sections): (f64, &[Section]),
        on: [&Surface; 2],
        strip: &[FaceId],
    ) -> Result<Span, BodyqError> {
        let mut rims = Vec::new();
        for (edge, _, behind) in self.outline(&side.faces)? {
            rims.extend(self.rim(edge, behind)?);
        }
        // a strip that ends the face on its far side too, as across a rod, is this one
        let this = Cut {
            back: setback,
            smooth: false,
        };
        let mut cuts: BTreeMap<FaceId, Cut> = strip.iter().map(|&f| (f, this)).collect();
        let mut widths = self.widths(side, &rims, sections, setback, &mut cuts)?;
        let mut found = room(&widths, setback);
        if found.is_none() {
            let least = DENSE.div_ceil(side.rails.len().max(1));
            let mut places = Vec::new();
            for rail in &side.rails {
                let more = self.rail(rail.edge, rail.face, least)?;
                places.extend(more.into_iter().flat_map(|(_, p)| p));
            }
            if let Some((_, sections)) = self.setback(&places, on[0], on[1])? {
                widths = self.widths(side, &rims, &sections, setback, &mut cuts)?;
                found = room(&widths, setback);
            }
        }
        Ok(Span {
            width: median(widths).unwrap_or(0.0),
            room: found.unwrap_or(Room::Unclear),
        })
    }

    /// The full width of `side` on each of `sections`, with its weight. `cuts` holds the setbacks of what lies
    /// behind its edges `rims`, as far as they are read.
    fn widths(
        &mut self,
        side: &Side<'_>,
        rims: &[Rim<'_>],
        sections: &[Section],
        setback: f64,
        cuts: &mut BTreeMap<FaceId, Cut>,
    ) -> Result<Vec<(f64, f64)>, BodyqError> {
        let mut widths = Vec::new();
        for &(place, along) in sections {
            self.pay(count(rims))?;
            let mut found: Vec<(f64, Point3, FaceId)> = rims
                .iter()
                .flat_map(|r| r.cuts(place.at, along).into_iter().map(|q| (q, r.face)))
                .filter(|&(q, _)| (q - place.at).dot(place.into) > self.approx)
                .map(|(q, f)| (place.at.distance(q), q, f))
                .collect();
            found.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.2.cmp(&q.2)));
            let mut wide = None;
            for (d, q, behind) in found {
                let mid = place.at + (q - place.at) * 0.5;
                if let Some((on, _)) = self.foot(&side.surface, None, mid)?
                    && on.distance(mid) <= ALONG * d
                {
                    let back = if let Some(&back) = cuts.get(&behind) {
                        back
                    } else {
                        let back = self.cut_back(side, behind)?;
                        cuts.insert(behind, back);
                        back
                    };
                    let whole = setback + d;
                    wide = Some(whole + back.counted(whole));
                    break;
                }
            }
            // a face that closes on itself ends nowhere: as far as its edges reach
            let all = || rims.iter().flat_map(|r| &r.points);
            let wide = if let Some(d) = wide {
                d
            } else {
                self.pay(all().count())?;
                setback + all().map(|(_, q)| q.distance(place.at)).fold(0.0, f64::max)
            };
            widths.push((wide, place.weight));
        }
        Ok(widths)
    }

    /// How far `behind`, a strip or a round on an edge of `side`, has cut it back from its virtual edge with
    /// the face beyond: 0 where there is no such edge, or more than one.
    fn cut_back(&mut self, side: &Side<'_>, behind: FaceId) -> Result<Cut, BodyqError> {
        let faces = self.joined(behind)?;
        let beside = self.beside(&faces, &BTreeSet::new())?;
        self.pay(beside.len())?;
        let Some(own) = beside.iter().position(|s| side.faces.contains(&s.name)) else {
            return Ok(Cut::NONE);
        };
        let mut found: Option<f64> = None;
        for (i, beyond) in beside.iter().enumerate() {
            let Some(own) = beside.get(own).filter(|_| i != own) else {
                continue;
            };
            let Some(fit) = self.corner(own, beyond)? else {
                continue;
            };
            let d = fit.setbacks[0];
            if found.is_some_and(|x| (x - d).abs() > SAME * x.max(d)) {
                return Ok(Cut::NONE);
            }
            found = Some(found.map_or(d, |x| x.min(d)));
        }
        let (Some(back), Some(own)) = (found, beside.get(own)) else {
            return Ok(Cut::NONE);
        };
        let smooth = self.smooth(own, behind)?;
        Ok(Cut { back, smooth })
    }

    /// Whether `face` runs smoothly into `side`, which it meets along that side's rails: read at one place.
    fn smooth(&mut self, side: &Side<'_>, face: FaceId) -> Result<bool, BodyqError> {
        let (Some(at), Some(face)) = (
            side.places.iter().find(|p| p.weight > 0.0),
            self.body.face(face).map(|f| drawn(f.surface())),
        ) else {
            return Ok(false);
        };
        let (Some((_, a)), Some((_, b))) = (
            self.foot(&side.surface, None, at.at)?,
            self.foot(&face, None, at.at)?,
        ) else {
            return Ok(false);
        };
        Ok(
            match (side.surface.normal(a, ABOVE), face.normal(b, ABOVE)) {
                (Some(a), Some(b)) => a.as_vec().cross(b.as_vec()).length() <= SMOOTH,
                _ => false,
            },
        )
    }

    /// Whether the strip and `near`, a face beside it, are two strips side by side (module docs, 5): cut off the
    /// corner of `far` and a face behind `near`, or `near` as much a chamfer as the strip, whose room and
    /// shares are `own`.
    fn side_by_side(
        &mut self,
        strip: &[FaceId],
        own: (Room, [f64; 2]),
        near: &Side<'_>,
        far: &Side<'_>,
    ) -> Result<bool, BodyqError> {
        let Some(&face) = near.faces.first() else {
            return Ok(false);
        };
        let beside = self.beside(&near.faces, &BTreeSet::new())?;
        self.pay(beside.len() * strip.len())?;
        let at = beside.iter().position(|s| strip.contains(&s.name));
        for (i, behind) in beside.iter().enumerate() {
            if at == Some(i) || far.faces.contains(&behind.name) {
                continue;
            }
            if let Some(fit) = self.corner(far, behind)? {
                let spans = self.spans(far, behind, &fit, strip)?;
                if spans.iter().all(|x| x.room == Room::Narrow) {
                    return Ok(true);
                }
            }
            if own.0 == Room::Narrow
                && let Some(it) = at.and_then(|i| beside.get(i))
                && let Some(fit) = self.corner(it, behind)?
                && self.straight(face, it, behind, &fit)?
            {
                let spans = self.spans(it, behind, &fit, &near.faces)?;
                let shares = [0, 1].map(|k| part(&fit, &spans, k));
                if spans.iter().all(|x| x.room == Room::Narrow) && !narrower(own.1, shares) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl Rim<'_> {
    /// Where the plane through `p` square to `along` cuts the edge.
    fn cuts(&self, p: Point3, along: Vec3) -> Vec<Point3> {
        let height = |q: Point3| along.dot(q - p);
        let mut out = Vec::new();
        for pair in self.points.windows(2) {
            let [(t0, a), (t1, b)] = pair else { continue };
            let (ha, hb) = (height(*a), height(*b));
            if (ha > 0.0) == (hb > 0.0) {
                continue;
            }
            if matches!(self.curve, Curve::Line(_)) {
                out.push(*a + (*b - *a) * (ha / (ha - hb)));
                continue;
            }
            let (mut lo, mut hi) = (*t0, *t1);
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                if (height(self.curve.point(mid)) > 0.0) == (ha > 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(self.curve.point(0.5 * (lo + hi)));
        }
        out
    }
}

/// The points of `rims`, each read once for every section.
fn count(rims: &[Rim<'_>]) -> usize {
    rims.iter().map(|r| r.points.len()).sum()
}

/// The point of `side`'s edges with the strip nearest `p` in its section.
fn nearest(side: &Side<'_>, p: Point3, along: Vec3) -> Option<Point3> {
    side.rails
        .iter()
        .flat_map(|r| r.cuts(p, along))
        .min_by(|a, b| a.distance(p).total_cmp(&b.distance(p)))
}

/// The value that half of the weight lies below. Between two values it is read on the line between
/// them, so that it moves little where the places are others along the same run (a seam elsewhere).
fn median(mut of: Vec<(f64, f64)>) -> Option<f64> {
    of.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = 0.5 * of.iter().map(|x| x.1).sum::<f64>();
    let (mut sum, mut before) = (0.0, None);
    for &(x, weight) in &of {
        let at = sum + 0.5 * weight;
        if at >= half {
            return Some(match before {
                Some((y, from)) if at > from => y + (x - y) * ((half - from) / (at - from)),
                _ => x,
            });
        }
        (sum, before) = (sum + weight, Some((x, at)));
    }
    before.map(|(x, _)| x)
}

/// `s`, a procedural surface as the net it is drawn by: a definition is carried on and dropped to by
/// work of its own that no caller here could bound.
fn drawn(s: &Surface) -> Surface {
    match s {
        Surface::Procedural(p) => Surface::Nurbs(std::sync::Arc::clone(p.shared_net())),
        _ => s.clone(),
    }
}

/// Into how many pieces a curve is read.
fn steps(curve: &Curve, interval: &Extent1d) -> usize {
    match curve {
        Curve::Line(_) => 1,
        Curve::Nurbs(n) => {
            let spans = n.knots().windows(2).filter(
                |k| matches!(k, [a, b] if a < b && *b > interval.min() && *a < interval.max()),
            );
            (4 * spans.count()).max(PLACES)
        }
        _ => PLACES,
    }
}

/// The parameter `s` (0 to 1) of the way along `interval`.
fn within(interval: &Extent1d, s: f64) -> f64 {
    interval.min() * (1.0 - s) + interval.max() * s
}
