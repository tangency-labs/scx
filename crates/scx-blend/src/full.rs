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
//! usually with two faces on one cylinder (see [`BlendedFull::made`]). What happens at the
//! ends, and to what stands on the middle face or opens in it, is [`blend`]'s to decide.
//!
//! **Both ways round.** Where the walls fall away from the middle face (a rib) the ball lies in
//! the material and the round takes some off; where they rise from it (a groove) the ball lies
//! in the open and the round adds some. One wall of each kind is a step, and no ball touches
//! its three faces ([`FullError::Step`]).
//!
//! **How far down.** The ball touches a wall `r tan(t / 2)` from the edge, too. Each run of
//! the edge must have that much wall under it. A sloping end can trim the round, but a ledge
//! nearer than the contact cuts it off ([`FullError::TooShort`]). An opening in the wall does not
//! count against the contact: the round is made as though it were filled, and the opening cuts
//! it, as [`blend`] does. A notch that is open to the wall's outer edge is no opening but part
//! of that edge.
//!
//! **Several asks** are blended together. A wall may serve two of them (the ribs and grooves of
//! a comb). Each ball takes the strip of the wall from its edge to its line of contact, and
//! what one takes is not there for another. Two ribs' rounds, or two grooves', may cut each other
//! short, as they do at a corner between two middle faces, but each must keep a piece of its
//! line, on the wall with its openings filled. The piece may lie past the end of its edge: where
//! the wall widens there, the ball rolls on along the same line. It counts only inside the wall's
//! outer edge, and no farther out than the line is deep. The least piece is half the resolution
//! long, with the other strips measured one resolution short: by that convention two lines that
//! only touch at a point still build. A rib's round and a groove's lie on two sides of the wall and meet in no edge:
//! neither may take any of the other's line. The order of the asks does not matter. A face that
//! one ask replaces can be in no other ([`FullError::AskedTwice`]).
//!
//! **Not built yet**, each refused by its own name: walls that run together along the round
//! ([`FullError::Wedge`], a cone), the walls of a ring ([`FullError::Ring`], a torus), any
//! other curved face ([`FullError::NotFlat`]) and several faces to a side
//! ([`FullError::SeveralFaces`]).

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_brep::op::{Cx, Done, Outcome, Warning};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, UvSide, Vertex};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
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
/// the middle face's edge ([`Under::curve_depths`]).
const NEAR: f64 = 0.01;

/// The share of the resolution that must be left, in one piece, of the line where a ball touches a
/// wall it shares. The other balls' strips are measured one resolution short, so that lines that
/// meet are not in each other's way. What a strip takes up to the very end of a line then
/// leaves one resolution of it: half of that tells a line that is just reached, which builds, from
/// one that is passed, wherever the part stands and whichever ask is read first.
const KEEP: f64 = 0.5;

/// The share of a curved edge below which a stretch whose extent is not read is not halved again.
const SHORTEST: f64 = 1.0 / 1024.0;
/// The part of [`Under::near`] to which a place and a depth are followed where a curve passes an
/// end of the run, as the wall's reach is compared strictly.
const SETTLED: f64 = 1e-5;
/// The most pieces of a curve that are read for its depths under a run: one that runs along the
/// end of the run has no end of pieces that may be on either side.
const MOST: usize = 4096;

/// The sine of the angle within which two walls are parallel but for their numbers' rounding.
const PARALLEL: f64 = 1e-12;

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
    /// At a chamfered end [`blend`] can make one face across both walls. Its single entry
    /// names the wall of the edge [`blend`] reports. The ask still names both walls.
    pub made: Vec<MadeFull>,
    /// For each ask, the smallest and the largest radius of its ball. They are equal for
    /// three flat faces with parallel edges, all that is built today. Between walls that lean to
    /// each other it is less than the width gives by what rounding can make of that width.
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
/// names a round along an edge. Usually the round has one face on each side of the line
/// where the ball touches the middle face (see [`BlendedFull::made`]).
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
    cx.own_budget(|budget, cx| {
        let named = named(body, asks, budget, cx.stop)?;
        rounded(body, &named, budget, cx)
    })
}

/// The faces of one ask.
#[derive(Debug, Clone, Copy)]
struct Named {
    sides: [FaceId; 2],
    middle: FaceId,
}

/// The faces each ask names: one to a side and one in the middle, all in `body`, none twice.
fn named(
    body: &Brep,
    asks: &[FullAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Named>, FullError> {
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
    // the first ask before this one that replaces a face, and the first that has it as a side
    let mut replaced: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut sides_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (i, ask) in asks.iter().enumerate() {
        let [a, b] = &ask.sides;
        let lists = [a, b, &ask.middle];
        pay(
            1 + lists.iter().map(|l| l.len()).sum::<usize>(),
            budget,
            stop,
        )?;
        let (first, second, middle) = (one(a)?, one(b)?, one(&ask.middle)?);
        // the last of the three places each face is named for
        let last: BTreeMap<FaceId, usize> = (0_usize..)
            .zip(lists)
            .flat_map(|(k, l)| l.iter().map(move |&f| (f, k)))
            .collect();
        for (k, faces) in lists.iter().enumerate() {
            let again = |f: &&FaceId| last.get(f).is_some_and(|&l| l > k);
            if let Some(&face) = faces.iter().find(again) {
                return Err(FullError::Twice { face });
            }
        }
        for (faces, one) in lists.into_iter().zip([first, second, middle]) {
            if let Some(&face) = faces.iter().find(|&&f| f != one) {
                return Err(FullError::SeveralFaces { face });
            }
        }
        // a face one ask replaces is not there for another
        let before = [
            (middle, replaced.get(&middle)),
            (middle, sides_of.get(&middle)),
            (first, replaced.get(&first)),
            (second, replaced.get(&second)),
        ];
        if let Some((face, &j)) = before
            .into_iter()
            .filter_map(|(face, j)| Some((face, j?)))
            .min_by_key(|&(_, j)| j)
        {
            return Err(FullError::AskedTwice { face, asks: [j, i] });
        }
        let sides = [first, second];
        replaced.insert(middle, i);
        for side in sides {
            sides_of.entry(side).or_insert(i);
        }
        out.push(Named { sides, middle });
    }
    Ok(out)
}

/// Charges for `steps` places looked at, and looks whether to stop.
fn pay(steps: usize, budget: &mut Budget, stop: &Stop) -> Result<(), FullError> {
    let steps = u64::try_from(steps).unwrap_or(u64::MAX);
    budget.charge(steps).map_err(FullError::Exhausted)?;
    Ok(stop.check()?)
}

/// The outlines of `face`, its outer one first, each paid for.
fn outlines<'a>(
    body: &'a Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<Edge<'a>>>, FullError> {
    let mut out = Vec::new();
    for l in body.face(face).into_iter().flat_map(Face::loops) {
        pay(1 + l.uses().len(), budget, stop)?;
        out.push(l.uses().map(scx_brep::Use::edge).collect());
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
    shared_walls(body, &rounds, budget, cx.stop)?;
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
    /// Where the ball touches each wall.
    contacts: [Vec<Contact>; 2],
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
        // the middle face's outlines are read for each question below, some ten times
        // perf: they are paid for once
        outlines(body, middle, budget, stop)?;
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
        // Between leaning walls [`blend`] makes two rounds where the ball's two strips of the middle
        // face fit side by side, and one round over the corner where they overlap. Here they fill
        // it exactly, and the last bit of the part's place is not to choose: they fit.
        let slack = if walls[0].out.cross(walls[1].out).length() > PARALLEL {
            rounding(body, [&a, &b], width, to - from)
        } else {
            0.0
        };
        // more of the middle face than `blend` may be left to close
        if slack.is_nan() || slack > STRAY * zone {
            return Err(FullError::TooFar {
                rounding: Length::from_mm(slack),
            });
        }
        let radius = (width - slack) / (a.lean + b.lean);
        if !radius_supported(radius, zone) {
            return Err(FullError::TooNarrow {
                radius: Length::from_mm(radius),
            });
        }
        let mut contacts = [Vec::new(), Vec::new()];
        for ((corner, wall), contacts) in [&a, &b].into_iter().zip(&walls).zip(&mut contacts) {
            let needed = radius * corner.lean;
            let reaches;
            (reaches, *contacts) =
                corner.reach(body, (&top, wall), falls[0], needed, budget, stop)?;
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
            contacts,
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

/// What rounding can make of the width of the middle face, or of the strips a ball that fills it
/// takes at the two corners, over `long` along the round: that of the corners' points, carried
/// along the edges to where another reading takes them, and that of the walls' turns. An estimate
/// with room to spare, sixteen units in the last place, and no enclosure. It grows with the
/// distance from the origin: [`Full::read`] refuses more than [`STRAY`] of the resolution.
fn rounding(body: &Brep, corners: [&Corner; 2], width: f64, long: f64) -> f64 {
    let edges = corners.iter().flat_map(|c| &c.edges);
    let shortest = edges
        .filter_map(|&e| body.edge(e))
        .map(|e| (e.end().point() - e.start().point()).length())
        .fold(long, f64::min);
    let far: f64 = corners
        .iter()
        .map(|c| (c.at - Point3::ORIGIN).length())
        .sum();
    let turns: f64 = corners.iter().map(|c| 1.0 + c.lean * c.lean).sum();
    16.0 * f64::EPSILON * (far * (1.0 + long / shortest) + width * turns)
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
    let on = |f: FaceId| body.face(f).map(Face::surface);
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
        .flat_map(Face::uses)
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
        .flat_map(Face::uses)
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
        let Some(Surface::Plane(plane)) = body.face(face).map(Face::surface) else {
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

    /// Join pieces of a straight run at their common vertices, without borrowing wall
    /// depth across a gap between runs.
    fn runs<'a>(&self, body: &'a Brep) -> Vec<[Vertex<'a>; 2]> {
        let place = |v: Vertex<'_>| (v.point() - self.at).dot(self.along);
        let mut spans: Vec<_> = self
            .edges
            .iter()
            .filter_map(|&id| body.edge(id))
            .map(|e| {
                let (a, b) = (e.start(), e.end());
                if place(a) < place(b) { [a, b] } else { [b, a] }
            })
            .collect();
        spans.sort_by(|[a, _], [b, _]| place(*a).total_cmp(&place(*b)));
        let mut runs: Vec<[Vertex<'_>; 2]> = Vec::new();
        for [start, end] in spans {
            if let Some([_, last]) = runs.last_mut()
                && last.id() == start.id()
            {
                *last = end;
            } else {
                runs.push([start, end]);
            }
        }
        runs
    }

    /// How far down the wall goes on under each run of the corner, at its shortest, and where
    /// the ball touches it there, `needed` down. A sloping end cuts the round short, but need
    /// not leave room for the ball at the very end. Even then the wall must reach the ball
    /// somewhere under the run. `falls`: whether the walls fall away from the middle face.
    // perf: every edge of the wall is read for every run on it
    fn reach(
        &self,
        body: &Brep,
        (top, wall): (&Flat, &Flat),
        falls: bool,
        needed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Vec<Contact>), FullError> {
        let zone = body.resolution().zone().mm();
        let up = top.out - wall.out * top.out.dot(wall.out);
        let down = match up.normalized() {
            Some(up) if falls => Vec3::from(up) * -1.0,
            Some(up) => up.into(),
            None => return Ok((0.0, Vec::new())),
        };
        let wall_outlines = outlines(body, wall.face, budget, stop)?;
        let mut reaches = f64::INFINITY;
        let mut contacts = Vec::new();
        for run in self.runs(body) {
            let [from, to] = run.map(|v| (v.point() - self.at).dot(self.along));
            let ends_of_run = run.map(Vertex::id);
            let inset = zone.min((to - from) / 2.0);
            let under = Under {
                at: self.at,
                along: self.along,
                down,
                stretch: [from + inset, to - inset],
                near: NEAR * zone,
            };
            // The outline this run is on. Where that is a hole, the wall goes on from it to the
            // outer one.
            // perf: a hole is looked through for every run, and paid for each time
            pay(wall_outlines.iter().map(Vec::len).sum(), budget, stop)?;
            let own = wall_outlines
                .iter()
                .position(|l| l.iter().any(|e| e.ends().contains(&ends_of_run[0])))
                .unwrap_or(0);
            let outline = wall_outlines.get(own).map_or(&[][..], Vec::as_slice);
            let sides = [
                self.side(outline, &under, run[0], needed, budget, stop)?,
                self.side(outline, &under, run[1], needed, budget, stop)?,
            ];
            // the wall must come this far down
            let limit = needed - zone;
            let mut deepest = Ivl::from(0.0);
            let mut first = Ivl::from(f64::INFINITY);
            // an edge whose depth is not known well enough to tell
            let mut unsure = None;
            let bounds = wall_outlines
                .iter()
                .enumerate()
                .filter(|&(i, _)| i == 0 || i == own);
            for e in bounds.flat_map(|(_, l)| l) {
                pay(1, budget, stop)?;
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                if self.edges.binary_search(&e.id()).is_ok() {
                    continue;
                }
                let ends = [e.start().point(), e.end().point()];
                let [shallow, deep] = if curve.as_line().is_some() {
                    under.depths(ends.map(|p| under.place(p))).map(Ivl::from)
                } else {
                    under
                        .curve_depths(curve, interval, budget, stop)?
                        .ok_or(FullError::Unread { edge: e.id() })?
                };
                // clear of the run, or on the side of it where the middle face is
                if deep.lo <= 0.0 {
                    if deep.hi > under.near {
                        return Err(FullError::Unread { edge: e.id() });
                    }
                    continue;
                }
                if deep.lo < limit && limit <= deep.hi {
                    unsure = Some(e.id());
                }
                deepest = pointwise_max(deepest, deep);
                // The edges leaving the ends of the run trim the round. They count for
                // the greatest depth above, but their zero depth at the corner is no limit.
                if e.ends().iter().any(|v| ends_of_run.contains(v)) {
                    continue;
                }
                if shallow.lo < limit && limit <= shallow.hi {
                    unsure = Some(e.id());
                }
                first = first.pointwise_min(shallow);
            }
            let [short, long] = [deepest.lo.min(first.lo), deepest.hi.min(first.hi)];
            if let Some(edge) = unsure
                && short < limit
                && limit <= long
            {
                return Err(FullError::Unread { edge });
            }
            // both on one side of the limit, so the middle is too
            reaches = reaches.min(Ivl::new(short, long).mid());
            contacts.push(Contact {
                under,
                own,
                line: [from.min(sides[0][0]), to.max(sides[1][0])],
                width: [from.min(sides[0][1]), to.max(sides[1][1])],
                needed,
                falls,
            });
        }
        Ok((reaches, contacts))
    }

    /// The side of the wall from `end` of a run on, down to the ball's line of contact, `needed`
    /// below the run: the place where it passes the line, and the place farthest out on the way.
    /// Neither is farther out from the run's end than `needed`.
    /// The line is followed no farther than below the run's end where the side does not come so
    /// far down or has a curved edge, which is not followed.
    fn side(
        &self,
        outline: &[Edge<'_>],
        under: &Under,
        end: Vertex<'_>,
        needed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[f64; 2], FullError> {
        let here = under.place(end.point())[0];
        // out from the middle of the run
        let out = here - 0.5 * (under.stretch[0] + under.stretch[1]);
        let farther = |a: f64, b: f64| if out < 0.0 { a.min(b) } else { a.max(b) };
        let ours = |e: &Edge<'_>| self.edges.binary_search(&e.id()).is_ok();
        // a side that goes on flatter than half a right angle is the wall's next stretch, not the
        // end of this one: the strip goes no farther out than it is deep
        let within = |place: f64| {
            if out < 0.0 {
                place.max(here - needed)
            } else {
                place.min(here + needed)
            }
        };
        let mut far = here;
        let (mut at, mut last) = (end.id(), None);
        for _ in 0..outline.len() {
            pay(outline.len(), budget, stop)?;
            let next = outline
                .iter()
                .find(|e| !ours(e) && Some(e.id()) != last && e.ends().contains(&at));
            let Some(e) = next else { break };
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                break;
            };
            if curve.as_line().is_none() {
                break;
            }
            let (a, b) = if e.start().id() == at {
                (e.start(), e.end())
            } else {
                (e.end(), e.start())
            };
            let ([s, y], [t, z]) = (under.place(a.point()), under.place(b.point()));
            if z >= needed && y < needed {
                let place = s + (t - s) * ((needed - y) / (z - y));
                return Ok([within(place), within(farther(far, place))]);
            }
            far = farther(far, t);
            (at, last) = (b.id(), Some(e.id()));
        }
        Ok([here, within(far)])
    }
}

/// The line along which a ball touches a wall under one run of its corner, and so the strip of
/// the wall it takes: from the run to that line.
#[derive(Debug, Clone, Copy)]
struct Contact {
    under: Under,
    /// The outline of the wall the run is on: 0 for the outer one, else a hole.
    own: usize,
    /// The places between which the line is looked for: those of the run, and past its ends as
    /// far as the wall's sides are followed. Where it is on the wall, [`Contact::on_wall`] says.
    line: [f64; 2],
    /// The places between which the strip lies, as far out as the wall's sides go.
    width: [f64; 2],
    /// How far down the line is.
    needed: f64,
    /// Whether the walls fall away from the middle face: a rib's round, not a groove's.
    falls: bool,
}

impl Contact {
    /// The place and the depth under `other`'s run of the point at `place` on this line. No point
    /// in space is made on the way: far out it would be rounded by more than is asked here.
    fn seen(&self, place: f64, other: &Under) -> [f64; 2] {
        let own = self.under.along * place + self.under.down * self.needed;
        other.off((self.under.at - other.at) + own)
    }

    /// How far inside this strip a point at `place`, `depth` is, against each of its four sides.
    /// Two lines of contact within `zone` of each other are one, and neither strip takes the
    /// other's.
    fn inside(&self, [place, depth]: [f64; 2], zone: f64) -> [f64; 4] {
        let [from, to] = self.width;
        [
            depth + zone,
            self.needed - zone - depth,
            place - from + NEAR * zone,
            to - place + NEAR * zone,
        ]
    }

    /// The places of this line that `other`'s strip takes, or `None` where it takes none.
    fn taken(&self, other: &Self, zone: f64) -> Option<[f64; 2]> {
        let [s, t] = self.line;
        let (mut from, mut to) = (s, t);
        let [at_s, at_t] = [s, t].map(|x| other.inside(self.seen(x, &other.under), zone));
        for (g, h) in at_s.into_iter().zip(at_t) {
            if g < 0.0 && h < 0.0 {
                return None;
            }
            if (g < 0.0) != (h < 0.0) {
                let at = s + (t - s) * (g / (g - h));
                if g < 0.0 {
                    from = from.max(at);
                } else {
                    to = to.min(at);
                }
            }
        }
        (from < to).then_some([from, to])
    }

    /// Whether `taken` leaves a piece at least `least` long of one of the pieces of the line that
    /// are `on_wall`, which are apart and in order.
    fn keeps(on_wall: &[[f64; 2]], taken: Vec<[f64; 2]>, least: f64) -> bool {
        let taken = joined(taken);
        let mut next = taken.iter().peekable();
        on_wall.iter().any(|&[start, to]| {
            let mut clear = start;
            while let Some(&&[from, until]) = next.peek() {
                if from >= to {
                    break;
                }
                if from - clear >= least {
                    return true;
                }
                clear = clear.max(until);
                // one that goes on past this piece may take some of the next
                if until > to {
                    break;
                }
                next.next();
            }
            to - clear >= least
        })
    }

    /// The pieces of the line on the wall `face`, with its openings filled: inside its outer
    /// outline, and outside the hole the run is on, if it is on one. `filled` is the wall so.
    /// A line within `zone` of the wall is on it: the line itself and those `zone` above and below
    /// it are each cut and judged alone, and what any of the three finds counts.
    fn on_wall(
        &self,
        (face, filled): (Face<'_>, &FaceRecord),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, FullError> {
        let mut pieces = Vec::new();
        for depth in [self.needed - zone, self.needed, self.needed + zone] {
            pieces.extend(self.at_depth((face, filled), depth, budget, stop)?);
        }
        Ok(joined(pieces))
    }

    /// The pieces of the line `depth` down that are on the wall ([`Contact::on_wall`]). Where the
    /// wall's edge is within `near` of the line, that line is no evidence.
    fn at_depth(
        &self,
        (face, filled): (Face<'_>, &FaceRecord),
        depth: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, FullError> {
        let [from, to] = self.line;
        // where the wall's edge meets the line
        let mut met = Vec::new();
        let bounds = face
            .loops()
            .enumerate()
            .filter(|&(i, _)| i == 0 || i == self.own);
        for e in bounds.flat_map(|(_, l)| l.uses()).map(scx_brep::Use::edge) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if curve.as_line().is_some() {
                met.extend(
                    self.under
                        .level([e.start().point(), e.end().point()], depth),
                );
            } else {
                let Some(at) = self
                    .under
                    .curve_level(curve, interval, depth, budget, stop)?
                else {
                    // an edge that is not read shows no wall anywhere on the line
                    return Ok(Vec::new());
                };
                met.extend(at);
            }
        }
        let Surface::Plane(plane) = face.surface() else {
            return Ok(Vec::new());
        };
        let frame = plane.frame();
        let is_wall = |place: f64| {
            let own = self.under.along * place + self.under.down * depth;
            let p = (self.under.at - frame.origin()) + own;
            let uv = Point2::new(p.dot(*frame.x()), p.dot(*frame.y()));
            matches!(filled.contains_uv(uv), Some(UvSide::Inside | UvSide::Near))
        };
        // between two of them the line is on the wall all the way or not at all
        let mut pieces = Vec::new();
        let mut clear = from;
        for [start, end] in joined(met).into_iter().chain([[to, to]]) {
            pay(1, budget, stop)?;
            let start = start.min(to);
            if clear < start && is_wall(0.5 * (clear + start)) {
                pieces.push([clear, start]);
            }
            clear = clear.max(end);
        }
        Ok(pieces)
    }

    /// How much of the wall `other` leaves this ball: down to the other's line, at its nearest.
    fn left(&self, other: &Self) -> f64 {
        let ends = other.line.map(|s| other.seen(s, &self.under));
        let [left, _] = self.under.depths(ends);
        if left.is_finite() {
            left.clamp(0.0, self.needed)
        } else {
            0.0
        }
    }
}

/// `pieces` in order, those that touch or overlap made one.
fn joined(mut pieces: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    pieces.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(pieces.len());
    for [from, to] in pieces {
        match out.last_mut() {
            Some(last) if from <= last[1] => last[1] = last[1].max(to),
            _ => out.push([from, to]),
        }
    }
    out
}

/// Whether each of `rounds` still finds the walls it shares with others ([`FullError::TooShort`]):
/// the module docs' several asks.
fn shared_walls(
    body: &Brep,
    rounds: &[Full],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FullError> {
    let zone = body.resolution().zone().mm();
    let mut on: Vec<(FaceId, usize, &Contact)> = Vec::new();
    for (i, r) in rounds.iter().enumerate() {
        for (wall, contacts) in r.faces.sides.iter().zip(&r.contacts) {
            on.extend(contacts.iter().map(|c| (*wall, i, c)));
        }
    }
    on.sort_by_key(|&(wall, i, _)| (wall, i));
    for wall in on.chunk_by(|a, b| a.0 == b.0) {
        // a wall of one ask is its own; [`Corner::reach`] has judged it
        let alone = wall
            .iter()
            .all(|x| wall.first().is_some_and(|y| x.1 == y.1));
        let Some(face) = wall.first().and_then(|x| body.face(x.0)).filter(|_| !alone) else {
            continue;
        };
        // the wall with its openings filled, by the outline the run is on
        let mut filled: BTreeMap<usize, FaceRecord> = BTreeMap::new();
        for &(wall_id, i, c) in wall {
            if let Entry::Vacant(e) = filled.entry(c.own) {
                pay(face.uses().count(), budget, stop)?;
                let bounds = face
                    .loops()
                    .filter(|l| l.index() == 0 || l.index() == c.own);
                let rec = face.record();
                e.insert(FaceRecord::new(
                    rec.surface.clone(),
                    rec.sides,
                    bounds.map(|l| l.record().clone()).collect(),
                ));
            }
            let Some(filled) = filled.get(&c.own) else {
                continue;
            };
            let on_wall = c.on_wall((face, filled), zone, budget, stop)?;
            let short = |reaches: f64| {
                Err(FullError::TooShort {
                    face: wall_id,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(c.needed),
                    radius: Length::from_mm(rounds.get(i).map_or(0.0, |r| r.radius)),
                })
            };
            let mut taken = Vec::new();
            let mut least = c.needed;
            for &(_, j, other) in wall {
                budget.charge(1).map_err(FullError::Exhausted)?;
                stop.check()?;
                if i == j {
                    continue;
                }
                let Some(part) = c.taken(other, zone) else {
                    continue;
                };
                least = least.min(c.left(other));
                if other.falls != c.falls {
                    return short(least);
                }
                taken.push(part);
            }
            if !Contact::keeps(&on_wall, taken, KEEP * zone) {
                return short(least);
            }
        }
    }
    Ok(())
}

/// The part of a wall under a run of the corner: the points whose place along the corner's
/// line lies in `stretch`.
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

/// No part of the edge lies under the run.
const NO_DEPTHS: [f64; 2] = [f64::INFINITY, f64::NEG_INFINITY];

impl Under {
    /// Least and greatest depth under the run of the straight segment between two places and
    /// depths.
    fn depths(&self, [[s, y], [t, z]]: [[f64; 2]; 2]) -> [f64; 2] {
        let [from, to] = self.stretch;
        let (lo, hi) = (s.min(t).max(from), s.max(t).min(to));
        if lo > hi {
            return NO_DEPTHS;
        }
        if s == t {
            return [y.min(z), y.max(z)];
        }
        let at = |x: f64| y + (z - y) * ((x - s) / (t - s));
        let (a, b) = (at(lo), at(hi));
        [a.min(b), a.max(b)]
    }

    /// The place and the depth of a point.
    fn place(&self, p: Point3) -> [f64; 2] {
        self.off(p - self.at)
    }

    /// The place and the depth of a point `v` from [`Under::at`].
    fn off(&self, v: Vec3) -> [f64; 2] {
        [v.dot(self.along), v.dot(self.down)]
    }

    /// The places where the straight segment is within `near` of `depth`, or `None`.
    fn level(&self, ends: [Point3; 2], depth: f64) -> Option<[f64; 2]> {
        let [[s, y], [t, z]] = ends.map(|p| self.place(p));
        let (y, z) = (y - depth, z - depth);
        if y.min(z) > self.near || y.max(z) < -self.near {
            return None;
        }
        // the share of the segment gone when it is `off` from the depth
        let share = |off: f64| ((off - y) / (z - y)).clamp(0.0, 1.0);
        let [a, b] = if y == z {
            [0.0, 1.0]
        } else {
            [share(-self.near), share(self.near)]
        };
        let [a, b] = [a, b].map(|x| s + (t - s) * x);
        Some([a.min(b), a.max(b)])
    }

    /// The places where the curve may pass `depth`: halved until a piece is clear of it, or as
    /// level with it as `near`, for all that is known of its depths. The places enclose it.
    /// `None` where a piece's extent is not read.
    // perf: some twenty halvings for each crossing
    fn curve_level(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        depth: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<[f64; 2]>>, FullError> {
        let mut out = Vec::new();
        let least = interval.length() * SHORTEST;
        let mut pieces = vec![[interval.min(), interval.max()]];
        while let Some([lo, hi]) = pieces.pop() {
            pay(1, budget, stop)?;
            let spans = [self.down, self.along];
            let [Some([high, low]), Some([left, right])] =
                self.spans(curve, [lo, hi], spans, budget, stop)?
            else {
                let Some(two) = halves(lo, hi).filter(|_| hi - lo > least) else {
                    return Ok(None);
                };
                pieces.extend(two);
                continue;
            };
            if low.hi < depth - self.near || high.lo > depth + self.near {
                continue;
            }
            match halves(lo, hi).filter(|_| low.lo - high.hi > self.near) {
                Some(two) => pieces.extend(two),
                None => out.push([left.lo, right.hi]),
            }
        }
        Ok(Some(out))
    }

    /// The least and the greatest of a piece of a curve along each of `ways`: place (`along`) or
    /// depth (`down`), each enclosed, read from [`Under::at`] and not from points in space.
    /// `None` where they are not found: its ends alone do not enclose the piece.
    fn spans(
        &self,
        curve: &Curve,
        [lo, hi]: [f64; 2],
        ways: [Vec3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Option<[Ivl; 2]>; 2], FullError> {
        let mut out = [None; 2];
        for (d, out) in ways.into_iter().zip(&mut out) {
            *out = curve
                .reach_along_within((lo, hi), d, self.at, budget, stop)
                .map_err(FullError::curve)?;
        }
        Ok(out)
    }

    /// The least and the greatest depth of the curve under the run, each enclosed: a point under
    /// the run attains the inner side, and nothing there is past the outer one. Both extrema of a
    /// curve can lie past the ends, so a piece that crosses an end is halved until it is inside,
    /// outside, cannot be past what is attained, or is [`SETTLED`]. What is left of it widens the
    /// outer sides by all of its depths, and only its points that are surely under the run count
    /// as attained: with none, the inner sides stay infinite. `None` where a piece's extent is
    /// not read, or past [`MOST`] pieces.
    // perf: two reads of a piece's outermost points, some forty halvings at each place
    // where the curve passes an end, with closed forms on circles and ellipses
    fn curve_depths(
        &self,
        curve: &Curve,
        interval: &Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Ivl; 2]>, FullError> {
        let [from, to] = self.stretch;
        let [mut least, mut greatest] = NO_DEPTHS.map(Ivl::from);
        let shortest = interval.length() * SHORTEST;
        let spans = [self.along, self.down];
        let inside = |[left, right]: [Ivl; 2]| left.lo >= from && right.hi <= to;
        let mut pieces = vec![[interval.min(), interval.max()]];
        let mut read = 0_usize;
        while let Some([lo, hi]) = pieces.pop() {
            pay(1, budget, stop)?;
            read += 1;
            if read > MOST {
                return Ok(None);
            }
            let [Some(places), Some([high, low])] =
                self.spans(curve, [lo, hi], spans, budget, stop)?
            else {
                let Some(two) = halves(lo, hi).filter(|_| hi - lo > shortest) else {
                    return Ok(None);
                };
                pieces.extend(two);
                continue;
            };
            let [left, right] = places;
            if right.hi < from || left.lo > to {
                continue;
            }
            if high.lo >= least.hi && low.hi <= greatest.lo {
                continue;
            }
            if inside(places) {
                least = least.pointwise_min(high);
                greatest = pointwise_max(greatest, low);
                continue;
            }
            let settled = SETTLED * self.near;
            let small = right.hi - left.lo <= settled && low.hi - high.lo <= settled;
            if let Some(two) = halves(lo, hi).filter(|_| !small) {
                pieces.extend(two);
                continue;
            }
            least.lo = least.lo.min(high.lo);
            greatest.hi = greatest.hi.max(low.hi);
            for t in [lo, hi] {
                pay(1, budget, stop)?;
                if let [Some(places), Some([high, low])] =
                    self.spans(curve, [t, t], spans, budget, stop)?
                    && inside(places)
                {
                    least = least.pointwise_min(high);
                    greatest = pointwise_max(greatest, low);
                }
            }
        }
        Ok(Some([least, greatest]))
    }
}

/// The greater of the two numbers `a` and `b` enclose.
fn pointwise_max(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(a.lo.max(b.lo), a.hi.max(b.hi))
}

/// The two halves of a stretch of a curve. `None` where no number lies between its ends: one of
/// the halves would be the stretch again.
fn halves(lo: f64, hi: f64) -> Option<[[f64; 2]; 2]> {
    let half = 0.5 * (lo + hi);
    (lo < half && half < hi).then_some([[lo, half], [half, hi]])
}

/// Why the middle face `top` and `wall` share no edge: a face between the two, such as a
/// chamfer or a round, that borders the middle along the line of their planes (`along`) and the
/// wall too, or nothing that joins them. `other` is the wall across.
fn between(body: &Brep, top: &Flat, wall: &Flat, other: &Flat, along: Vec3) -> FullError {
    let zone = body.resolution().zone().mm();
    body.face(top.face)
        .into_iter()
        .flat_map(Face::uses)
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment, Sense};
    use scx_testkit::bodies::made;

    /// The resolution, mm.
    const ZONE: f64 = 1e-5;

    /// The pieces of a line of contact 20 down, looked for over 0 to 10 along, on a wall that is
    /// 20 deep up to 0 and ends in `side` from (0, 20) to the place 10. `along` is x, `down` is y.
    fn pieces(side: Segment, low: f64) -> Vec<[f64; 2]> {
        let doc = Document::default();
        assert!((doc.resolution().zone().mm() - ZONE).abs() < 1e-20);
        let corners = [
            [0.0, 20.0],
            [-30.0, 20.0],
            [-30.0, 0.0],
            [10.0, 0.0],
            [10.0, low],
        ];
        let at = |i: usize| Point2::new(corners[i][0], corners[i][1]);
        let mut sides: Vec<Segment> = (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect();
        sides.push(side);
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let wall = |f: &Face<'_>| f.uses().all(|u| u.edge().start().point().z == 0.0);
        let face = body.faces().find(wall).unwrap();
        let contact = Contact {
            under: Under {
                at: Point3::ORIGIN,
                along: Vec3::new(1.0, 0.0, 0.0),
                down: Vec3::new(0.0, 1.0, 0.0),
                stretch: [0.0, 10.0],
                near: NEAR * ZONE,
            },
            own: 0,
            line: [0.0, 10.0],
            width: [0.0, 10.0],
            needed: 20.0,
            falls: true,
        };
        let rec = face.record();
        let filled = FaceRecord::new(rec.surface.clone(), rec.sides, rec.loops.clone());
        let mut budget = Budget::unlimited();
        contact
            .on_wall((face, &filled), ZONE, &mut budget, &Stop::new())
            .unwrap()
    }

    /// Whether anything is left of `pieces` where the other balls take the line up to `until`.
    fn left(pieces: &[[f64; 2]], until: f64) -> bool {
        Contact::keeps(pieces, vec![[-1.0, until]], KEEP * ZONE)
    }

    /// The wall comes up from the line by 1.8 zones over 10: it is within a zone of it as far as
    /// 5.6, though the middle, at 5, is too. By 10 zones over 10 it is there as far as 1, though
    /// the middle is not.
    #[test]
    fn a_side_that_leaves_the_line_slowly_is_wall_as_far_as_the_resolution() {
        for (rise, far) in [(1.8, 10.0 / 1.8), (10.0, 1.0)] {
            let low = 20.0 - rise * ZONE;
            let side = Segment::line(Point2::new(10.0, low), Point2::new(0.0, 20.0));
            let found = pieces(side, low);
            assert_eq!(found.len(), 1, "{found:?}");
            assert!(
                found[0][0] < 0.2 && (found[0][1] - far).abs() < 0.2,
                "{found:?}"
            );
            assert!(left(&found, far - 0.5), "a tail is left");
            assert!(!left(&found, 8.0), "the tail is taken");
        }
    }

    /// The same with an arc that leaves the line along it: five zones up by 10, one by 4.47.
    #[test]
    fn an_arc_that_leaves_the_line_slowly_is_wall_as_far_as_the_resolution() {
        let radius = 1e6_f64;
        let low = 20.0 - radius + (radius * radius - 100.0).sqrt();
        let at = |x, y| Point2::new(x, y);
        let side = Segment::arc(
            at(0.0, 20.0 - radius),
            at(10.0, low),
            at(0.0, 20.0),
            Sense::Forward,
        );
        let found = pieces(side, low);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!((found[0][1] - 20.0_f64.sqrt()).abs() < 0.05, "{found:?}");
        assert!(left(&found, 4.0), "a tail is left");
        assert!(!left(&found, 5.0), "the tail is taken");
    }

    /// The edge `y = 19.9 + 10 (u - 1/6)^2` over `x = 10 u`, read over three knot vectors: it
    /// passes 20 down at the places 2/3 and 8/3. Three ulps of knots hold no parameter near its
    /// least depth, so it is not read there, and the search for a piece that is ends.
    #[test]
    fn a_curved_edge_of_a_few_ulps_is_not_read() {
        let under = Under {
            at: Point3::ORIGIN,
            along: Vec3::new(1.0, 0.0, 0.0),
            down: Vec3::new(0.0, 1.0, 0.0),
            stretch: [0.0, 10.0],
            near: NEAR * ZONE,
        };
        let far = 34_359_738_368.0; // 2^35
        for (a, b, is_read) in [
            (0.0, 1.0, true),
            (1.0, 1.0 + 3.0 * f64::EPSILON, false),
            (far, far + 3.0 / 131_072.0, false),
        ] {
            let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
            let points = [(0.0, 10.0), (5.0, -50.0), (10.0, 250.0)]
                .map(|(x, over)| [x, 19.9 + over / 36.0, 0.0]);
            let curve = Curve::from(NurbsCurve::<3>::new(knots, points.to_vec(), None).unwrap());
            let over = Extent1d::new(a, b).unwrap();
            let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
            let depths = under.curve_depths(&curve, &over, &mut budget, &stop);
            let level = under.curve_level(&curve, &over, 20.0, &mut budget, &stop);
            let (depths, level) = (depths.unwrap(), level.unwrap());
            if !is_read {
                assert_eq!((depths, level), (None, None), "[{a}, {b}]");
                continue;
            }
            let [least, greatest] = depths.unwrap().map(Ivl::mid);
            assert!((least - 19.9).abs() < 1e-9, "{least}");
            assert!((greatest - 19.9 - 250.0 / 36.0).abs() < 1e-9, "{greatest}");
            let met = joined(level.unwrap());
            assert_eq!(met.len(), 2, "{met:?}");
            for (got, place) in met.iter().zip([2.0 / 3.0, 8.0 / 3.0]) {
                assert!(got.iter().all(|x| (x - place).abs() < 1e-6), "{met:?}");
            }
        }
    }

    /// An edge that dips to `2^-16` short of 20 and crosses the three lines of contact twice,
    /// near the origin and `2^35` from it: its least depth is never taken from the parameters
    /// beside it, which are all deeper than the lines.
    #[test]
    fn a_small_dip_far_from_the_origin_is_not_passed_over() {
        let h = 1.0 / 65_536.0;
        let far = 34_359_738_368.0; // 2^35
        let tight = 1.0 + 3.0 * f64::EPSILON;
        for (out, a, b, is_read) in [
            (0.0, 1.0, tight, false),
            (far, 0.0, 1.0, true),
            (far, 1.0, tight, false),
        ] {
            let under = Under {
                at: Point3::new(0.0, out, 0.0),
                along: Vec3::new(1.0, 0.0, 0.0),
                down: Vec3::new(0.0, 1.0, 0.0),
                stretch: [0.0, 10.0],
                near: NEAR * ZONE,
            };
            let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
            let points = [(0.0, 1.0), (5.0, -11.0), (10.0, 49.0)]
                .map(|(x, over)| [x, out + 20.0 + over * h, 0.0]);
            let curve = Curve::from(NurbsCurve::<3>::new(knots, points.to_vec(), None).unwrap());
            let over = Extent1d::new(a, b).unwrap();
            let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
            let depths = under.curve_depths(&curve, &over, &mut budget, &stop);
            let depths = depths.unwrap();
            assert_eq!(depths.is_some(), is_read, "{out} [{a}, {b}]");
            if let Some([least, _]) = depths {
                assert!(least.lo <= 20.0 - h && 20.0 - h <= least.hi, "{least:?}");
                assert!(least.hi - least.lo < 1e-12, "{least:?}");
            }
            for depth in [20.0 - ZONE, 20.0, 20.0 + ZONE] {
                let level = under.curve_level(&curve, &over, depth, &mut budget, &stop);
                let met = level.unwrap().map(|met| !met.is_empty());
                assert_eq!(met, is_read.then_some(true), "{out} [{a}, {b}] at {depth}");
            }
        }
    }

    /// An edge that leaves the run at the place 5.99999, `10 u + 10 u^2` deep at `10 u`, or as it
    /// is with weights: its deepest point under the run is there, though the edge goes on down to
    /// 20. Where the knots leave no parameter near that place, only what is under the run counts
    /// as reached, and the rest as possible. The same run backwards and upside down, where it is
    /// the least depth, and wholly under the run, where every knot vector gives 0 and 20.
    #[test]
    fn a_curve_is_no_deeper_under_the_run_than_its_part_there() {
        let as_down = |depths: [Ivl; 2], down: bool| {
            let [least, greatest] = depths;
            // upside down, as depths below 20
            let turned = |x: Ivl| Ivl::from(20.0) - x;
            if down {
                [least, greatest]
            } else {
                [turned(greatest), turned(least)]
            }
        };
        let step = f64::EPSILON;
        for (weights, want) in [
            (None, 9.599_978_000_01),
            (Some(vec![1.0, 2.0, 1.0]), 8.860_977_968_46),
        ] {
            for (a, b, attained) in [
                (0.0, 1.0, None),
                (1.0, 1.0 + 3.0 * step, Some(true)),
                (1.0, 1.0 + step, Some(false)),
            ] {
                for (backwards, down) in
                    [(false, true), (true, true), (false, false), (true, false)]
                {
                    let mut points = [(0.0, 0.0), (5.0, 5.0), (10.0, 20.0)]
                        .map(|(x, y)| [x, if down { y } else { 20.0 - y }, 0.0]);
                    if backwards {
                        points.reverse();
                    }
                    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
                    let n = NurbsCurve::<3>::new(knots, points.to_vec(), weights.clone());
                    let curve = Curve::from(n.unwrap());
                    let over = Extent1d::new(a, b).unwrap();
                    let read = |stretch: [f64; 2]| {
                        let under = Under {
                            at: Point3::ORIGIN,
                            along: Vec3::new(1.0, 0.0, 0.0),
                            down: Vec3::new(0.0, 1.0, 0.0),
                            stretch,
                            near: NEAR * ZONE,
                        };
                        let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                        let got = under.curve_depths(&curve, &over, &mut budget, &stop);
                        got.unwrap().map(|got| as_down(got, down))
                    };
                    let what = format!("{weights:?} [{a}, {b}] {backwards} {down}");
                    let clipped = read([ZONE, 6.0 - ZONE]);
                    // the slope of a weighted piece that no parameter parts is not known to
                    // keep its sign, but for the three steps read forwards
                    let is_read = weights.is_none() || a == 0.0 || (b - a > step && !backwards);
                    assert_eq!(clipped.is_some(), is_read, "{what}");
                    let Some([least, greatest]) = clipped else {
                        continue;
                    };
                    assert!(greatest.lo <= want + 1e-9, "{what}: {greatest:?}");
                    assert!(want - 1e-9 <= greatest.hi, "{what}: {greatest:?}");
                    assert!(
                        least.lo <= 2.1e-5 && 0.9e-5 <= least.hi,
                        "{what}: {least:?}"
                    );
                    match attained {
                        None => assert!(greatest.hi - greatest.lo < 1e-10, "{what}: {greatest:?}"),
                        // the parameter at a third is under the run, the next is not
                        Some(true) => {
                            assert!(
                                greatest.lo > 3.0 && greatest.hi > 9.0,
                                "{what}: {greatest:?}"
                            );
                        }
                        Some(false) => {
                            assert_eq!(greatest.lo, f64::NEG_INFINITY, "{what}: {greatest:?}");
                            assert!(greatest.hi >= 20.0, "{what}: {greatest:?}");
                        }
                    }
                    let [least, greatest] = read([-1.0, 11.0]).unwrap();
                    for (got, want) in [(least, 0.0), (greatest, 20.0)] {
                        assert!(got.lo <= want && want <= got.hi, "{what}: {got:?}");
                        assert!(got.hi - got.lo < 1e-12, "{what}: {got:?}");
                    }
                }
            }
        }
    }

    /// An edge that runs along the end of the run, straight down from 0 to 2: no piece of it is
    /// surely on either side, so the read gives up at [`MOST`] pieces, or when the budget is out.
    /// A little inside the run it is read at once, a little outside nothing of it counts.
    #[test]
    fn a_curve_along_the_end_of_the_run_is_given_up() {
        let depths = |x: f64, work: u64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = [0.0, 1.0, 2.0].map(|y| [x, y, 0.0]);
            let n = NurbsCurve::<3>::new(knots, points.to_vec(), None).unwrap();
            let under = Under {
                at: Point3::ORIGIN,
                along: Vec3::new(1.0, 0.0, 0.0),
                down: Vec3::new(0.0, 1.0, 0.0),
                stretch: [0.0, 1.0],
                near: NEAR * ZONE,
            };
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let (mut budget, stop) = (Budget::new(work), Stop::new());
            under.curve_depths(&Curve::from(n), &over, &mut budget, &stop)
        };
        assert!(depths(1.0, 1_000_000).unwrap().is_none());
        assert!(matches!(depths(1.0, 50), Err(FullError::Exhausted(_))));
        let within = depths(1.0 - 1e-10, 50).unwrap().unwrap();
        for (got, want) in within.into_iter().zip([0.0, 2.0]) {
            assert!(got.lo <= want && want <= got.hi, "{got:?}");
            assert!(got.hi - got.lo < 1e-12, "{got:?}");
        }
        let past = depths(1.0 + 1e-10, 50).unwrap().unwrap();
        assert_eq!(past.map(|d| [d.lo, d.hi]), NO_DEPTHS.map(|d| [d, d]));
    }

    /// An edge whose depth `20 + h (2 - 8u + 7u^2)` over the place `10 u` changes by less than
    /// the coordinates' step `h = 2^-17` at `2^35`. Its least is `20 - 2h/7`, and it passes the
    /// first of the three lines at two places wherever the wall is. Weighed, it dips deeper.
    #[test]
    fn a_dip_below_the_step_of_the_coordinates_is_read() {
        let h = 1.0 / 131_072.0;
        for (weights, least) in [
            (None, Some(20.0 - 2.0 * h / 7.0)),
            (Some(vec![1.0, 2.0, 1.0]), None),
        ] {
            let mut seen: Vec<[Vec<[f64; 2]>; 3]> = Vec::new();
            for out in [0.0, 1e6, 34_359_738_368.0] {
                for stretch in [[0.0, 10.0], [ZONE, 10.0 - ZONE]] {
                    let under = Under {
                        at: Point3::new(0.0, out, 0.0),
                        along: Vec3::new(1.0, 0.0, 0.0),
                        down: Vec3::new(0.0, 1.0, 0.0),
                        stretch,
                        near: NEAR * ZONE,
                    };
                    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                    let points = [(0.0, 2.0), (5.0, -2.0), (10.0, 1.0)]
                        .map(|(x, over)| [x, out + 20.0 + over * h, 0.0]);
                    let n = NurbsCurve::<3>::new(knots, points.to_vec(), weights.clone());
                    let curve = Curve::from(n.unwrap());
                    let over = Extent1d::new(0.0, 1.0).unwrap();
                    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
                    let depths = under.curve_depths(&curve, &over, &mut budget, &stop);
                    let [got, _] = depths.unwrap().unwrap();
                    assert!(got.hi - got.lo < 1e-12 && got.hi < 20.0, "{out} {got:?}");
                    if let Some(want) = least {
                        assert!(got.lo <= want && want <= got.hi, "{out} {got:?}");
                    }
                    let needed = 20.000_009;
                    let level = [needed - ZONE, needed, needed + ZONE].map(|depth| {
                        let met = under.curve_level(&curve, &over, depth, &mut budget, &stop);
                        met.unwrap().unwrap()
                    });
                    seen.push(level);
                }
            }
            let first = &seen[0];
            if least.is_some() {
                assert_eq!(first[0].len(), 8, "{:?}", first[0]);
                for place in [4.227_956_17, 7.200_615_26] {
                    let holds = |x: &[f64; 2]| x[0] <= place + 1e-8 && place - 1e-8 <= x[1];
                    assert!(first[0].iter().any(holds), "{place}: {:?}", first[0]);
                }
            }
            assert!(first.iter().take(2).all(|met| !met.is_empty()), "{first:?}");
            for level in &seen {
                for (met, want) in level.iter().zip(first) {
                    assert_eq!(met.len(), want.len(), "{met:?} for {want:?}");
                    for (a, b) in met.iter().zip(want) {
                        let same = (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9;
                        assert!(same, "{a:?} for {b:?}");
                    }
                }
            }
        }
    }

    /// Strips that overlap, lie in each other, or go on over several pieces.
    #[test]
    fn what_the_strips_leave_is_read_over_all_pieces() {
        let wall = [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0]];
        let keeps = |taken: &[[f64; 2]]| Contact::keeps(&wall, taken.to_vec(), 0.25);
        assert!(keeps(&[]));
        assert!(!keeps(&[[-1.0, 6.0]]));
        assert!(!keeps(&[[0.1, 2.5], [2.4, 2.9], [3.5, 4.8]]));
        assert!(keeps(&[[0.1, 2.5], [2.9, 6.0]]));
        assert!(keeps(&[[3.9, 4.75], [-1.0, 3.0], [0.5, 0.6]]));
        assert!(!Contact::keeps(&[], Vec::new(), 0.25));
    }
}
