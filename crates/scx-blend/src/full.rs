// Written for solidcorex. Apache-2.0.
//! The round between three faces that replaces the middle one (issue 669), also called a full
//! round: the top of a rib or the bottom of a groove becomes the round of the one ball that
//! touches both walls and the face between them.
//!
//! [`blend`] takes edges and a size. Here the faces are named and nobody types a size: a
//! [`FullAsk`] names side A, side B and the middle face, and the ball follows from the three.
//!
//! **What is built.** Three flat faces, the middle one's edges with the two walls parallel.
//! Square to the edges the middle face is a segment of width `w`, and each wall turns away from
//! it by an angle `t`, the angle between the two faces' normals. A ball of radius `r` that
//! touches both faces of a corner touches the middle face `r tan(t / 2)` from the edge, so the
//! ball that touches all three has
//!
//! `r = w / (tan(t_a / 2) + tan(t_b / 2))`,
//!
//! half the width where both walls stand square to the middle. Its two contacts on the middle
//! face are one line, and nothing of that face is left. The radius and the middle face's edges
//! go to [`blend`] in one call, so a full round is the body two edge rounds of that size give,
//! with its two faces on one cylinder, and there is one way to build it. What happens at the
//! ends, and to what stands on the middle face or opens in it, is [`blend`]'s to decide.
//!
//! **Both ways round.** Where the walls fall away from the middle face (a rib) the ball lies in
//! the material and the round takes some off; where they rise from it (a groove) the ball lies
//! in the open and the round adds some. One wall of each kind is a step, and no ball touches
//! its three faces ([`FullError::Step`]).
//!
//! **How far down.** The ball touches a wall `r tan(t / 2)` from the edge, too. A wall whose far
//! side comes nearer than that, over the length of the edge, is refused with both lengths
//! ([`FullError::TooShort`]): the ball leaves it before it touches the middle.
//!
//! **Several asks** are blended together. A wall may serve two of them (the ribs and grooves of
//! a comb); a face that one ask replaces can be in no other ([`FullError::AskedTwice`]).
//!
//! **Not built yet**, each refused by its own name: walls that run together along the round
//! ([`FullError::Wedge`], a cone), the walls of a ring ([`FullError::Ring`], a torus), any
//! other curved face ([`FullError::NotFlat`]) and several faces to a side
//! ([`FullError::SeveralFaces`]).

use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Warning};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::between::material;
use crate::insert::NoItems;
use crate::{BlendAsk, Blended, MadeBlend, Size, blend, radius_supported};

mod error;

pub use error::FullError;

/// The share of the resolution the middle face's width may change over its length for its edges
/// to be parallel: the two rounds then meet on it as [`blend`]'s full round of a hair more or
/// less than half the width does.
const STRAY: f64 = 0.1;

/// The share of the resolution within which a curved edge of a wall is read where it comes in under
/// the middle face's edge ([`Under::least`]).
const NEAR: f64 = 0.01;

/// The sine of the angle up to which a wall runs on smoothly from the middle face: half a
/// degree, the blend's tangency angle.
const SMOOTH: f64 = 0.008_726_535_498_373_935;

/// Three faces to round between (module docs).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullAsk {
    /// The faces of side A and of side B: the walls the round runs on into.
    pub sides: [Vec<FaceId>; 2],
    /// The face between them. All of it goes.
    pub middle: Vec<FaceId>,
}

/// The body with the middle faces replaced, and the rounds made.
#[derive(Debug, Clone)]
pub struct BlendedFull {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The faces made, ask by ask in the order asked, side A's before side B's: a list, not two
    /// faces for each ask. Where the middle face's edge with a wall is in pieces, each may give
    /// a face; read each by [`MadeFull::ask`] and [`MadeFull::between`], not by its place.
    pub made: Vec<MadeFull>,
    /// For each ask, the smallest and the largest radius of its ball. They are equal for
    /// three flat faces with parallel edges, all that is built today.
    pub radii: Vec<[Length; 2]>,
}

impl Outcome for BlendedFull {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// One face of a round between three faces: the record that names it, as [`crate::MadeFace`]
/// names a round along an edge. The round is a face on each side of the line where the ball
/// touches the middle face, both on one surface.
#[derive(Debug, Clone, PartialEq)]
pub struct MadeFull {
    face: FaceId,
    between: [FaceId; 2],
    ask: usize,
    blend: MadeBlend,
}

impl MadeFull {
    /// The face, in the blended body.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The wall it runs on into and the middle face it replaces its share of, in the body asked.
    #[must_use]
    pub const fn between(&self) -> [FaceId; 2] {
        self.between
    }

    /// The ask it was made for.
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// The blend definition: the ball between the wall and the middle face.
    #[must_use]
    pub const fn blend(&self) -> &MadeBlend {
        &self.blend
    }
}

/// `body` with the middle face of each of `asks` replaced by the round of the ball that touches
/// it and both its walls (the module docs), within `cx.doc`'s resolution.
///
/// # Errors
///
/// A [`FullError`], `body` as it was:
///
/// - refused, for the caller to change the ask: a face that is none, is named twice or is in
///   two asks one of which replaces it, faces of two solids, another face between the middle
///   and a wall, a wall that does not border the middle or runs on smoothly from it, walls the
///   middle does not lie between, a step, a middle too narrow to round, a wall too short for
///   the ball;
/// - unsupported: walls that run together along the round, the walls of a ring, another face
///   that is not flat, several faces to a side;
/// - what [`blend`] answers for the two edge rounds ([`FullError::Blend`]);
/// - a spent budget, a stop, or a defect.
pub fn blend_full(
    body: &Brep,
    asks: &[FullAsk],
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(FullError::OtherDocument);
    }
    let named = named(body, asks)?;
    cx.own_budget(|budget, cx| rounded(body, &named, budget, cx))
}

/// The faces of one ask.
#[derive(Debug, Clone, Copy)]
struct Named {
    sides: [FaceId; 2],
    middle: FaceId,
}

/// The faces each ask names: one to a side and one in the middle, all in `body`, none twice.
fn named(body: &Brep, asks: &[FullAsk]) -> Result<Vec<Named>, FullError> {
    if asks.is_empty() {
        return Err(FullError::NoAsks);
    }
    let one = |faces: &[FaceId]| {
        let &face = faces.first().ok_or(FullError::NoFaces)?;
        match faces.iter().find(|&&f| body.face(f).is_none()) {
            Some(&face) => Err(FullError::NoFace { face }),
            None => Ok(face),
        }
    };
    let mut out: Vec<Named> = Vec::with_capacity(asks.len());
    for (i, ask) in asks.iter().enumerate() {
        let [a, b] = &ask.sides;
        let lists = [a, b, &ask.middle];
        let (first, second, middle) = (one(a)?, one(b)?, one(&ask.middle)?);
        for (k, faces) in lists.iter().enumerate() {
            let again = |f: &FaceId| lists.iter().skip(k + 1).any(|l| l.contains(f));
            if let Some(&face) = faces.iter().find(|f| again(f)) {
                return Err(FullError::Twice { face });
            }
        }
        for (faces, one) in lists.into_iter().zip([first, second, middle]) {
            if let Some(&face) = faces.iter().find(|&&f| f != one) {
                return Err(FullError::SeveralFaces { face });
            }
        }
        let this = Named {
            sides: [first, second],
            middle,
        };
        // a face one ask replaces is not there for another
        for (j, before) in out.iter().enumerate() {
            let has = |n: &Named, f: FaceId| n.middle == f || n.sides.contains(&f);
            let replaced = [(before, middle), (&this, before.middle)];
            if let Some(&(_, face)) = replaced.iter().find(|(n, f)| has(n, *f)) {
                return Err(FullError::AskedTwice { face, asks: [j, i] });
            }
        }
        out.push(this);
    }
    Ok(out)
}

/// The rounds of `named` read and blended in one call ([`blend_full`]), on one budget.
fn rounded(
    body: &Brep,
    named: &[Named],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let mut rounds = Vec::with_capacity(named.len());
    for faces in named {
        cx.stop.check()?;
        rounds.push(Full::read(body, *faces, budget, cx.stop)?);
    }
    let read = budget.used();
    cx.scratch.note_charged(read);
    let edges: Vec<BlendAsk> = rounds.iter().map(Full::ask).collect();
    let blended = cx
        .metered(budget, |cx| blend(body, &edges, cx))
        .map_err(FullError::blend)?;
    if let Some(left) = rounds.iter().find(|r| stays(&blended, r.faces.middle)) {
        return Err(FullError::MiddleStays {
            face: left.faces.middle,
        });
    }
    let Blended { mut done, made, .. } = blended;
    done.report.work += read;
    let mut by_side = Vec::with_capacity(made.len());
    for m in made {
        let round = rounds.get(m.ask).ok_or(FullError::NotPlaced)?;
        // always an edge asked: the arc a convex round takes along the end of a concave one
        // (row `BL32`) needs two asks that share a middle face, which [`named`] refuses
        let (side, wall) = round
            .edges
            .iter()
            .zip(round.faces.sides)
            .enumerate()
            .find_map(|(k, (edges, wall))| edges.contains(&m.edge).then_some((k, wall)))
            .ok_or(FullError::NotPlaced)?;
        by_side.push((
            side,
            MadeFull {
                face: m.face,
                between: [wall, round.faces.middle],
                ask: m.ask,
                blend: m.blend,
            },
        ));
    }
    by_side.sort_by_key(|(side, m)| (m.ask, *side));
    Ok(BlendedFull {
        done,
        made: by_side.into_iter().map(|(_, m)| m).collect(),
        radii: rounds
            .iter()
            .map(|r| [Length::from_mm(r.radius); 2])
            .collect(),
    })
}

/// Whether a part of the flat face `middle` of the body asked is left in the blended one: a flat
/// face that comes from it and is none the blend made.
fn stays(blended: &Blended, middle: FaceId) -> bool {
    let flat = |f: FaceId| {
        let left = blended.done.body.face(f);
        left.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let made = |f: FaceId| blended.made.iter().any(|m| m.face == f);
    let kept = blended.done.changes.faces.kept(middle);
    kept.into_iter().any(|f| !made(f) && flat(f))
}

/// A round between three faces as it is asked of [`blend`]: the edges the middle face has with
/// each wall, and the radius of the ball that touches all three.
#[derive(Debug)]
struct Full {
    faces: Named,
    edges: [Vec<EdgeId>; 2],
    radius: f64,
}

impl Full {
    /// The round between `faces`, or why there is none (module docs).
    fn read(
        body: &Brep,
        faces: Named,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let Named { sides, middle } = faces;
        let zone = body.resolution().zone().mm();
        one_solid(body, [sides[0], sides[1], middle])?;
        if ring(body, faces, zone) {
            return Err(FullError::Ring);
        }
        let top = Flat::read(body, middle)?;
        let walls = [Flat::read(body, sides[0])?, Flat::read(body, sides[1])?];
        let [a, b] = [
            Corner::read(body, &top, &walls[0], &walls[1])?,
            Corner::read(body, &top, &walls[1], &walls[0])?,
        ];
        // along the round, and across it from side A's edge to side B's
        let along = a.along;
        let angle = fmath::atan2(along.cross(b.along).length(), along.dot(b.along).abs());
        let [from, to] = extent(body, middle, |p| (p - a.at).dot(along));
        if fmath::sin(angle) * (to - from) > STRAY * zone {
            return Err(FullError::Wedge { angle });
        }
        let gap = b.at - a.at;
        let square = top.out.cross(along);
        let across = if gap.dot(square) < 0.0 {
            square * -1.0
        } else {
            square
        };
        let width = gap.dot(across);
        let place = |p: Point3| (p - a.at).dot(across);
        let [near, far] = extent(body, middle, place);
        if near < -zone || far > width + zone || width <= zone {
            return Err(FullError::NotBetween { face: middle });
        }
        if let Some(face) = beside(body, middle, [&a, &b], (along, across), zone) {
            return Err(FullError::Between { face });
        }
        let falls = [
            walls[0].out.dot(across) < 0.0,
            walls[1].out.dot(across) > 0.0,
        ];
        if falls[0] != falls[1] {
            return Err(FullError::Step);
        }
        let radius = width / (a.lean + b.lean);
        if !radius_supported(radius, zone) {
            return Err(FullError::TooNarrow {
                radius: Length::from_mm(radius),
            });
        }
        for (corner, wall) in [&a, &b].into_iter().zip(&walls) {
            let needed = radius * corner.lean;
            let reaches = corner.reach(body, (&top, wall), falls[0], zone, budget, stop)?;
            if reaches < needed - zone {
                return Err(FullError::TooShort {
                    face: wall.face,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(needed),
                    radius: Length::from_mm(radius),
                });
            }
        }
        Ok(Self {
            faces,
            edges: [a.edges, b.edges],
            radius,
        })
    }

    /// The two edge rounds that are this one.
    fn ask(&self) -> BlendAsk {
        BlendAsk {
            edges: self.edges.concat(),
            size: Size::Radius(Length::from_mm(self.radius)),
            section: Section::Circle,
        }
    }
}

/// `faces` bound one solid, each with the material on exactly one side.
fn one_solid(body: &Brep, faces: [FaceId; 3]) -> Result<(), FullError> {
    let mut first = None;
    for face in faces {
        let (_, solid) = material(body, face).ok_or(FullError::NotSolid { face })?;
        if *first.get_or_insert(solid) != solid {
            return Err(FullError::TwoSolids);
        }
    }
    Ok(())
}

/// Whether the walls are the inner and the outer wall of a ring with a flat top: two cylinders
/// that meet a flat middle face in circles about one centre, within `zone`.
fn ring(body: &Brep, faces: Named, zone: f64) -> bool {
    let on = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let centre = |wall: FaceId| {
        if !matches!(on(wall), Some(Surface::Cylinder(_))) {
            return None;
        }
        let edge = shared(body, faces.middle, wall).first().copied()?;
        match body.edge(edge)?.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => Some(c.frame().origin()),
            _ => None,
        }
    };
    let [a, b] = faces.sides.map(centre);
    matches!(on(faces.middle), Some(Surface::Plane(_)))
        && a.zip(b).is_some_and(|(a, b)| (b - a).length() <= zone)
}

/// The edges the two faces share, ascending.
fn shared(body: &Brep, face: FaceId, other: FaceId) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = body
        .face(face)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| across(e, face) == Some(other))
        .map(Edge::id)
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The face on the other side of `edge` from `face`, where it has one there and no more.
fn across(edge: &Edge<'_>, face: FaceId) -> Option<FaceId> {
    let two = edge.fins().len() == 2;
    edge.fins()
        .map(|x| x.face)
        .find(|f| *f != face)
        .filter(|_| two)
}

/// The least and the greatest of `measure` over the vertices of `face`.
fn extent(body: &Brep, face: FaceId, measure: impl Fn(Point3) -> f64) -> [f64; 2] {
    body.face(face)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| [u.edge().start().point(), u.edge().end().point()])
        .map(measure)
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
            [lo.min(x), hi.max(x)]
        })
}

/// A face across an edge of `middle` that runs along the round and is none of the two walls':
/// there the middle face ends on another face than the wall. `along` and `across` are the
/// round's directions. A hole in the middle is no such place.
fn beside(
    body: &Brep,
    middle: FaceId,
    walls: [&Corner; 2],
    (along, square): (Vec3, Vec3),
    zone: f64,
) -> Option<FaceId> {
    let outer = body.face(middle)?.loops().next()?;
    outer
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| !walls.iter().any(|w| w.edges.contains(&e.id())))
        .filter(|e| {
            let run = e.end().point() - e.start().point();
            run.dot(square).abs() <= zone && run.dot(along).abs() > zone
        })
        .find_map(|e| across(&e, middle))
}

/// A flat face of the ask.
#[derive(Debug, Clone, Copy)]
struct Flat {
    face: FaceId,
    /// The unit normal out of the material.
    out: Vec3,
}

impl Flat {
    fn read(body: &Brep, face: FaceId) -> Result<Self, FullError> {
        let (front, _) = material(body, face).ok_or(FullError::NotSolid { face })?;
        let Some(Surface::Plane(plane)) = body.face(face).map(scx_brep::Face::surface) else {
            return Err(FullError::NotFlat { face });
        };
        let normal = Vec3::from(plane.normal(Point2::new(0.0, 0.0)));
        let out = if front { normal * -1.0 } else { normal };
        Ok(Self { face, out })
    }
}

/// Where the middle face meets a wall.
#[derive(Debug, Clone)]
struct Corner {
    /// The edges they share, ascending, all on the line of the two planes.
    edges: Vec<EdgeId>,
    /// A point of the line.
    at: Point3,
    /// Its direction, of length one.
    along: Vec3,
    /// How far from the edge a ball of radius one touches either face: `tan(t / 2)`, with `t`
    /// the angle between the two normals.
    lean: f64,
}

impl Corner {
    /// The corner between the middle face `top` and `wall`; `other` is the wall across.
    fn read(body: &Brep, top: &Flat, wall: &Flat, other: &Flat) -> Result<Self, FullError> {
        let face = wall.face;
        let edges = shared(body, top.face, face);
        let turn = top.out.cross(wall.out);
        let Some(first) = edges.first().and_then(|&e| body.edge(e)) else {
            return Err(match turn.normalized() {
                Some(along) => between(body, top, wall, other, along.into()),
                None => FullError::Apart { face },
            });
        };
        let (sine, cosine) = (turn.length(), top.out.dot(wall.out));
        let along = match turn.normalized() {
            Some(along) if sine > SMOOTH || cosine < 0.0 => along.into(),
            _ => return Err(FullError::Smooth { face }),
        };
        Ok(Self {
            at: first.start().point(),
            along,
            lean: sine / (1.0 + cosine),
            edges,
        })
    }

    /// How far down `wall` goes on from the middle face `top` over the length of the corner's
    /// edges, across them: to the first edge of its outline that crosses there, at most to its
    /// farthest point. An edge that starts where they end is the wall's own end, which cuts the
    /// round as [`blend`] says. `falls`: whether the walls fall away from the middle face.
    fn reach(
        &self,
        body: &Brep,
        (top, wall): (&Flat, &Flat),
        falls: bool,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, FullError> {
        let up = top.out - wall.out * top.out.dot(wall.out);
        let down = match up.normalized() {
            Some(up) if falls => Vec3::from(up) * -1.0,
            Some(up) => up.into(),
            None => return Ok(0.0),
        };
        let depth = |p: Point3| (p - self.at).dot(down);
        let place = |p: Point3| (p - self.at).dot(self.along);
        let ours = |e: &Edge<'_>| self.edges.contains(&e.id());
        let corners: Vec<_> = self
            .edges
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(|e| [e.start(), e.end()])
            .collect();
        let (from, to) = corners
            .iter()
            .map(|v| place(v.point()))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
                (lo.min(s), hi.max(s))
            });
        let (mut deepest, mut first) = (0.0_f64, f64::INFINITY);
        let outlines = body
            .face(wall.face)
            .into_iter()
            .flat_map(scx_brep::Face::loops)
            .filter(|l| l.uses().any(|u| ours(&u.edge())));
        for e in outlines
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
        {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if ours(&e) {
                continue;
            }
            let ends = curve
                .ends_along_within(interval.min(), interval.max(), down, budget, stop)
                .map_err(FullError::curve)?
                .unwrap_or_else(|| [e.start().point(), e.end().point()]);
            for p in ends {
                deepest = deepest.max(depth(p));
            }
            if [e.start().id(), e.end().id()]
                .iter()
                .any(|v| corners.iter().any(|c| c.id() == *v))
            {
                continue;
            }
            if curve.as_line().is_some() {
                let ends = [e.start(), e.end()].map(|v| [place(v.point()), depth(v.point())]);
                if let Some(at) = least_over(ends, [from + zone, to - zone]) {
                    first = first.min(at);
                }
            } else {
                let under = Under {
                    at: self.at,
                    along: self.along,
                    down,
                    stretch: [from + zone, to - zone],
                    near: NEAR * zone,
                };
                first = under.least(curve, interval, first, budget, stop)?;
            }
        }
        Ok(deepest.min(first))
    }
}

/// The part of a wall under the corner's edges: the points whose place along the corner's line lies
/// in `stretch`.
#[derive(Debug, Clone, Copy)]
struct Under {
    /// A point of the corner's line.
    at: Point3,
    /// The line's direction, along which a place is read.
    along: Vec3,
    /// The direction down the wall, along which a depth is read.
    down: Vec3,
    stretch: [f64; 2],
    /// How near two places, or two depths, count as one.
    near: f64,
}

impl Under {
    /// The least depth of `curve` over `interval` where it comes under the corner's edges, or
    /// `least` where that is less.
    ///
    /// The highest point of the whole curve does not tell it: that can lie past the edges' ends, and
    /// the curve still pass under them. So a piece of the curve that is not all under them is halved,
    /// until its half is, is clear of them, lies no higher than `least`, or is one point (`near`),
    /// which is where the curve comes in under an end.
    // perf: for a curved edge of the wall alone, two reads of a piece's outermost points, some twenty
    // halvings at each place where the curve passes an end; closed forms on circles and ellipses
    fn least(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        mut least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, FullError> {
        let [from, to] = self.stretch;
        let mut pieces = vec![[interval.min(), interval.max()]];
        while let Some([lo, hi]) = pieces.pop() {
            let mut span = |d: Vec3| {
                let ends = curve
                    .ends_along_within(lo, hi, d, budget, stop)
                    .map_err(FullError::curve)?
                    .unwrap_or_else(|| [curve.point(lo), curve.point(hi)]);
                let [x, y] = ends.map(|p| (p - self.at).dot(d));
                Ok::<_, FullError>([x.min(y), x.max(y)])
            };
            let [left, right] = span(self.along)?;
            if right < from || left > to {
                continue;
            }
            let [high, low] = span(self.down)?;
            if high >= least {
                continue;
            }
            let inside = left >= from && right <= to;
            let point = right - left <= self.near && low - high <= self.near;
            let half = 0.5 * (lo + hi);
            if inside || point || half <= lo || half >= hi {
                least = high;
            } else {
                pieces.extend([[lo, half], [half, hi]]);
            }
        }
        Ok(least)
    }
}

/// The least second coordinate of the segment between two points over the stretch `[from, to]`
/// of the first, or `None` where it does not come there.
fn least_over([[s, y], [t, z]]: [[f64; 2]; 2], [from, to]: [f64; 2]) -> Option<f64> {
    let (lo, hi) = (s.min(t).max(from), s.max(t).min(to));
    if lo > hi {
        return None;
    }
    if s.total_cmp(&t).is_eq() {
        return Some(y.min(z));
    }
    let at = |x: f64| y + (z - y) * ((x - s) / (t - s));
    Some(at(lo).min(at(hi)))
}

/// Why the middle face `top` and `wall` share no edge: a face between the two, such as a
/// chamfer or a round, that borders the middle along the line of their planes (`along`) and the
/// wall too, or nothing that joins them. `other` is the wall across.
fn between(body: &Brep, top: &Flat, wall: &Flat, other: &Flat, along: Vec3) -> FullError {
    let zone = body.resolution().zone().mm();
    body.face(top.face)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| {
            let run = e.end().point() - e.start().point();
            run.length() > zone && run.cross(along).length() <= zone
        })
        .filter_map(|e| across(&e, top.face))
        .filter(|&f| f != other.face && !shared(body, f, wall.face).is_empty())
        .min()
        .map_or(FullError::Apart { face: wall.face }, |face| {
            FullError::Between { face }
        })
}
