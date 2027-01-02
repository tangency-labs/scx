// Written for solidcorex. Apache-2.0.
//! The round between three faces that replaces the middle one (issue 669), also called a full
//! round: the top of a rib or the bottom of a groove becomes the round of the one ball that
//! touches both walls and the face between them.
//!
//! [`blend`] takes edges and a size. Here the faces are named and nobody types a size: a
//! [`FullAsk`] names side A, side B and the middle face, and the ball follows from the three.
//!
//! **Parallel edges.** Three flat faces, the middle one's edges with the two walls parallel.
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
//! **Wedges and rings.** Two straight walls square to the middle, with square-cut ends,
//! give a cone. The ball rolls far enough to reach both ends of each wall. The end planes
//! trim the cone, and only centres projected inside those planes count towards the design
//! radii. Two complete coaxial cylindrical walls about a flat annulus give a torus of
//! constant section.
//!
//! **Split middle.** In a call with a single ask and one face per wall the middle may be split
//! into patches of one plane. Only the named patches are joined. They must make one
//! face, and all of it must go. The history starts at the original patches and each
//! round names the patch at its original wall edge.
//!
//! **Split walls.** On a straight strip with a single flat middle,
//! square walls on either side may each be split into faces of the same plane.
//! The joins and the ends are read as [`crate::full_trace::trace`] reads them, and the
//! width determines the radius. Where a straight split ends a panel at or above the
//! contact, name the continuation in the same side. Only panels joined across their
//! shared edges count: every split the ball reaches is taken out for the round, however
//! the wall is cut up, and what of it lies below the contact is put back. A panel that
//! begins below the contact may be named too. The whole outer edge must leave room for the
//! contact, as on the unsplit wall. A ledge under just part of the run still cuts the
//! round short.
//!
//! Several asks of a call may have such walls, and share them. Each is first held to what it would
//! have to meet alone, over the panels it names itself. Then the splits that any of the balls
//! reaches are taken out together, the lines of contact are held against each other on the walls
//! so joined, and all rounds are built at once: the solid is the one of the unsplit walls, and
//! the one the rounds give in turn wherever each of them is built.
//!
//! **Open curved strips.** An ask in a call of its own can also replace a straight extrusion
//! with cylindrical supports, or follow circular rims between plane cuts.
//! [`BlendedFull::contact_bounds`] reports the error on each support.
//!
//! Other wedges and rings ([`FullError::Wedge`], [`FullError::Ring`]), other curved faces
//! ([`FullError::NotFlat`]) and several faces outside those cases
//! ([`FullError::SeveralFaces`]) are unsupported.

use std::borrow::Cow;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Outcome, Warning};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, KeptIndex, UvSide, Vertex,
};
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
use crate::full_exact::{self, Plan, Refusal};
use crate::insert::NoItems;
use crate::{
    BlendAsk, BlendOptions, Blended, EdgeOverflow, MadeBlend, Size, blend_with, radius_supported,
};

mod envelope;
mod error;
mod middle;
mod split;

pub use error::FullError;

/// The share of the resolution the middle face's width may change over its length for its edges
/// to be parallel: the two rounds then meet on it as [`blend`]'s full round of a hair more or
/// less than half the width does.
pub(crate) const STRAY: f64 = 0.1;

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
    /// The face between them, or the patches of a split middle. All of them go.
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
    /// For each ask, the smallest and largest ball radii for centres projected onto the
    /// original middle face. Equal for parallel edges and for a ring.
    pub radii: Vec<[Length; 2]>,
    /// The range including the extra travel to reach the wall contacts at a wedge's ends.
    /// In the other cases this is the same as [`Self::radii`].
    pub construction_radii: Vec<[Length; 2]>,
    /// For a single round built from a curved trace: the maximum radial
    /// contact error on side A, side B and middle, respectively. Bounds
    /// both the interpolated trace and all built centre lines or circles,
    /// including end extensions on the underlying supports. Other paths
    /// return `None`.
    pub contact_bounds: Option<[Length; 3]>,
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

impl BlendedFull {
    /// Books `units` paid after the rounds were built, which [`build_on`] has not.
    fn book(&mut self, units: u64, cx: &mut Cx<'_>) {
        cx.scratch.note_charged(units);
        self.done.report.work += units;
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
/// - unsupported: wedges and rings outside the cases above, other curved faces, several
///   faces outside the split cases above;
/// - a failed trace of a split wall ([`FullError::Trace`]);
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
        let faces = named(body, asks, budget, cx.stop)?;
        let several = faces.iter().find_map(|f| f.more);
        match (asks, several.map(|face| FullError::SeveralFaces { face })) {
            (_, None) => rounded(body, &faces, budget, cx),
            ([ask], Some(e)) if ask.middle.len() > 1 => middle::round(body, ask, e, budget, cx),
            ([ask], Some(e)) => {
                let (round, walls) = split::read(body, ask, e, budget, cx)?;
                build(body, vec![round], walls, budget, cx)
            }
            (_, Some(_)) => split::together(body, asks, &faces, budget, cx),
        }
    })
}

/// The faces of one ask.
#[derive(Debug, Clone, Copy)]
struct Named {
    sides: [FaceId; 2],
    middle: FaceId,
}

/// The faces an ask names, the first of each of its three places.
#[derive(Debug, Clone, Copy)]
struct Asked {
    first: Named,
    /// A face named past the first of a side, or else of the middle.
    more: Option<FaceId>,
}

/// The faces each ask names, all in `body`, none for two places of an ask, and none that one ask
/// replaces in another.
fn named(
    body: &Brep,
    asks: &[FullAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Asked>, FullError> {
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
    let mut out = Vec::with_capacity(asks.len());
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
        let more = lists
            .into_iter()
            .zip([first, second, middle])
            .find_map(|(faces, one)| faces.iter().copied().find(|&f| f != one));
        // a face one ask replaces is not there for another
        let gone = ask.middle.iter().map(|&f| (f, replaced.get(&f)));
        let kept = ask.middle.iter().map(|&f| (f, sides_of.get(&f)));
        let sides = a.iter().chain(b).map(|&f| (f, replaced.get(&f)));
        if let Some((face, &j)) = gone
            .chain(kept)
            .chain(sides)
            .filter_map(|(face, j)| Some((face, j?)))
            .min_by_key(|&(_, j)| j)
        {
            return Err(FullError::AskedTwice { face, asks: [j, i] });
        }
        replaced.extend(ask.middle.iter().map(|&f| (f, i)));
        for &side in a.iter().chain(b) {
            sides_of.entry(side).or_insert(i);
        }
        let sides = [first, second];
        out.push(Asked {
            first: Named { sides, middle },
            more,
        });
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

/// The rounds of `named`, each with one face to a place, read and blended in one call
/// ([`blend_full`]), on one budget.
fn rounded(
    body: &Brep,
    named: &[Asked],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let mut rounds = Vec::with_capacity(named.len());
    for &Asked { first: faces, .. } in named {
        cx.stop.check()?;
        match Full::read(body, faces, None, budget, cx.stop) {
            Err(e @ (FullError::NotFlat { .. } | FullError::Ring)) if named.len() == 1 => {
                return envelope::curved(body, faces, e, budget, cx);
            }
            other => rounds.push(other?),
        }
    }
    shared_walls(body, &rounds, |_, wall, _| wall, budget, cx.stop)?;
    build(body, rounds, None, budget, cx)
}

/// Build the edge rounds once, after all wall checks.
fn build(
    body: &Brep,
    rounds: Vec<Full>,
    walls: Option<split::Walls>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    build_on(body, rounds, walls, None, budget, cx)
}

/// When the middle was joined, keep the input faces for the records and refusals.
fn build_on(
    body: &Brep,
    mut rounds: Vec<Full>,
    walls: Option<split::Walls>,
    panels: Option<&middle::Panels<'_>>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let read = budget.used();
    cx.scratch.note_charged(read);
    // A wedge has one law per wall. The edge builder numbers those separately, while
    // both faces belong to the same full round, even among other asks.
    let mut owners = Vec::new();
    let mut edges = Vec::new();
    for (i, round) in rounds.iter_mut().enumerate() {
        owners.extend(std::iter::repeat_n(i, round.plan.rounds.len()));
        edges.append(&mut round.plan.rounds);
    }
    // its rounds take the middle face whole: none of them keeps a far edge and leaves some of it (row
    // PF7336)
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::NoFarEdge,
        ..BlendOptions::default()
    };
    let blended = cx
        .metered(budget, |cx| match walls {
            Some(walls) => walls.blend(&edges, &past, cx),
            None => blend_with(body, &edges, &past, cx),
        })
        .map_err(FullError::blend)?;
    for round in &rounds {
        if let Some(left) = remainder(&blended, round.faces.middle) {
            let face = match panels {
                Some(parts) => parts.owner(&blended.done.body, left, budget, cx.stop)?,
                None => round.faces.middle,
            };
            return Err(FullError::MiddleStays { face });
        }
    }
    let Blended { mut done, made, .. } = blended;
    done.report.work += read;
    let mut by_side = Vec::with_capacity(made.len());
    for m in made {
        let &ask = owners.get(m.ask).ok_or(FullError::NotPlaced)?;
        let round = rounds.get(ask).ok_or(FullError::NotPlaced)?;
        // always an edge asked: the arc a convex round takes along the end of a concave one
        // (row `BL32`) needs two asks that share a middle face, which [`named`] refuses
        let side = round
            .edges
            .iter()
            .position(|edges| edges.binary_search(&m.edge).is_ok())
            .ok_or(FullError::NotPlaced)?;
        // A split side has several original faces. Name the one at this edge.
        let wall = body
            .edge(m.edge)
            .and_then(|e| across(&e, round.faces.middle))
            .ok_or(FullError::NotPlaced)?;
        let middle = match panels {
            Some(parts) => parts.at(wall, m.edge)?,
            None => round.faces.middle,
        };
        by_side.push((
            side,
            MadeFull {
                face: m.face,
                between: [wall, middle],
                ask,
                blend: m.blend,
            },
        ));
    }
    by_side.sort_by_key(|(side, m)| (m.ask, *side));
    Ok(BlendedFull {
        done,
        made: by_side.into_iter().map(|(_, m)| m).collect(),
        radii: rounds.iter().map(|r| r.plan.design).collect(),
        contact_bounds: None,
        construction_radii: rounds.iter().map(|r| r.plan.construction).collect(),
    })
}

/// A part of the flat face `middle` of the body asked left in the blended one: a flat
/// face that comes from it and is none the blend made.
fn remainder(blended: &Blended, middle: FaceId) -> Option<FaceId> {
    let flat = |f: FaceId| {
        let left = blended.done.body.face(f);
        left.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let made = |f: FaceId| blended.made.iter().any(|m| m.face == f);
    let kept = blended.done.changes.faces.kept(middle);
    kept.into_iter().find(|&f| !made(f) && flat(f))
}

/// A round between three faces as it is asked of [`blend`]: the edges the middle face has with
/// each wall, and the radius of the ball that touches all three.
#[derive(Debug)]
struct Full {
    faces: Named,
    edges: [Vec<EdgeId>; 2],
    plan: Plan,
    contacts: Contacts,
}

/// Where the ball touches the walls. On a cylinder the strip runs all the way around,
/// so only the station of the rim along the axis matters.
#[derive(Debug)]
enum Contacts {
    /// On the walls of side A and of side B.
    Flat([Vec<Taken>; 2]),
    Ring(Point3),
}

/// What a ball takes of one wall under one run.
#[derive(Debug, Clone, Copy)]
struct Taken {
    wall: FaceId,
    /// Which run of the middle's edge with this side it is under. Where a wall is split into
    /// panels, their runs that go on from each other are one, and so is the ball's line.
    run: usize,
    contact: Contact,
}

impl Full {
    /// The round between `faces`, or why there is none (module docs).
    fn read(
        body: &Brep,
        faces: Named,
        panels: Option<&middle::Panels<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let Named { sides, middle } = faces;
        let zone = body.resolution().zone().mm();
        // the middle face's outlines are read for each question below, some ten times
        // perf: they are paid for once
        outlines(body, middle, budget, stop)?;
        one_solid(body, [sides[0], sides[1], middle])?;
        if let Some(centre) = ring(body, faces, zone) {
            return Ok(Self {
                faces,
                edges: sides.map(|wall| shared(body, middle, wall)),
                plan: exact_plan(body, faces, FullError::Ring, budget, stop)?,
                contacts: Contacts::Ring(centre),
            });
        }
        let top = Flat::read(body, middle)?;
        let walls = [Flat::read(body, sides[0])?, Flat::read(body, sides[1])?];
        let [a, b] = [
            Corner::read(body, &top, &walls[0], &walls[1], budget, stop)?,
            Corner::read(body, &top, &walls[1], &walls[0], budget, stop)?,
        ];
        let turn = a.along.cross(b.along);
        let angle = fmath::atan2(turn.length(), a.along.dot(b.along).abs());
        if full_exact::drift(body, middle, [a.along, b.along]) > STRAY * zone {
            let plan = exact_plan(body, faces, FullError::Wedge { angle }, budget, stop)?;
            let [first, second] = plan.rounds.as_slice() else {
                return Err(FullError::NotPlaced);
            };
            let falls = (b.at - a.at).dot(walls[0].out) < 0.0;
            let down = if falls { -top.out } else { top.out };
            let contacts = [
                Contact::wedge(body, first, down, falls)?,
                Contact::wedge(body, second, down, falls)?,
            ];
            let [wall_a, wall_b] = sides;
            let contacts = [(wall_a, contacts[0]), (wall_b, contacts[1])];
            let contacts = contacts.map(|(wall, contact)| {
                let run = 0;
                vec![Taken { wall, run, contact }]
            });
            return Ok(Self {
                faces,
                edges: [a.edges, b.edges],
                plan,
                contacts: Contacts::Flat(contacts),
            });
        }
        // along the round, midway between the two edges so that the walls' order does not
        // matter, and across it from side A's edge to side B's
        let along = if turn == Vec3::ZERO {
            a.along
        } else {
            let other = if a.along.dot(b.along) < 0.0 {
                -b.along
            } else {
                b.along
            };
            (a.along + other).normalized().map_or(a.along, Vec3::from)
        };
        let [from, to] = extent(body, middle, |p| (p - a.at).dot(along));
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
            if let Some(parts) = panels
                && let Some(face) = parts.outside(place, width)
            {
                return Err(FullError::MiddleStays { face });
            }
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
            let (reaches, on) = corner.reach(body, (&top, wall), falls[0], needed, budget, stop)?;
            if reaches < needed - zone {
                return Err(FullError::TooShort {
                    face: wall.face,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(needed),
                    radius: Length::from_mm(radius),
                });
            }
            let wall = wall.face;
            let taken = |(run, contact)| Taken { wall, run, contact };
            contacts.extend(on.into_iter().enumerate().map(taken));
        }
        let edges = [a.edges, b.edges];
        let radius = Length::from_mm(radius);
        let ask = BlendAsk {
            edges: edges.concat(),
            size: Size::Radius(radius),
            section: Section::Circle,
        };
        Ok(Self {
            faces,
            edges,
            plan: Plan {
                rounds: vec![ask],
                design: [radius; 2],
                construction: [radius; 2],
            },
            contacts: Contacts::Flat(contacts),
        })
    }

    /// The same round on `whole`, the part with edges taken out that divide faces on one plane.
    /// `now` says what became of an edge. The ball was judged on the part. Its edges and its
    /// strips of the walls are read again.
    fn on(
        mut self,
        whole: &Brep,
        now: &KeptIndex<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let mut moved = |edges: &mut Vec<EdgeId>| {
            pay(edges.len(), budget, stop)?;
            let mut seen = BTreeSet::new();
            let all = edges.iter().flat_map(|&e| now.of(e));
            *edges = all.filter(|&e| seen.insert(e)).collect();
            Ok::<_, FullError>(())
        };
        for edges in &mut self.edges {
            moved(edges)?;
            edges.sort_unstable();
        }
        for round in &mut self.plan.rounds {
            moved(&mut round.edges)?;
        }
        let Contacts::Flat(strips) = &mut self.contacts else {
            return Ok(self);
        };
        let middle = self.faces.middle;
        let top = Flat::read(whole, middle)?;
        // by the walls they border, a wall read once however many edges it has there
        let walls = self.edges.each_ref().map(|edges| {
            let mut walls: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
            for e in edges.iter().filter_map(|&e| whole.edge(e)) {
                if let Some(wall) = across(&e, middle) {
                    walls.entry(wall).or_default().push(e.id());
                }
            }
            walls
        });
        let sides = strips.iter_mut().zip(&self.edges).zip(&walls).enumerate();
        for (k, ((strips, edges), here)) in sides {
            let &Taken { contact, .. } = strips.first().ok_or(FullError::NotPlaced)?;
            if let Some(ask) = self.plan.rounds.get(k)
                && matches!(ask.size, Size::Law(_))
            {
                let contact = Contact::wedge(whole, ask, contact.under.down, contact.falls)?;
                let &wall = here.keys().next().ok_or(FullError::NotPlaced)?;
                *strips = vec![Taken {
                    wall,
                    run: 0,
                    contact,
                }];
                continue;
            }
            let other = walls.get(1 - k).and_then(|w| w.keys().next());
            let other = Flat::read(whole, *other.ok_or(FullError::NotPlaced)?)?;
            let mut on = Vec::new();
            let mut side = None;
            for (&face, edges) in here {
                let wall = Flat::read(whole, face)?;
                let corner = Corner::on(whole, [&top, &wall, &other], edges.clone(), budget, stop)?;
                let Contact { falls, needed, .. } = contact;
                let (_, met) = corner.reach(whole, (&top, &wall), falls, needed, budget, stop)?;
                on.extend(met.into_iter().map(|c| (face, c)));
                side = Some(corner);
            }
            let side = side.ok_or(FullError::NotPlaced)?;
            *strips = side.strips(whole, edges, on, budget, stop)?;
        }
        Ok(self)
    }
}

/// The middle and the common solid were checked on entry. Pay for both walls before
/// the planner walks them. A shape outside its domain keeps its named refusal.
fn exact_plan(
    body: &Brep,
    faces: Named,
    unsupported: FullError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, FullError> {
    for wall in faces.sides {
        let face = body.face(wall).ok_or(FullError::NoFace { face: wall })?;
        for outline in face.loops() {
            pay(1 + outline.uses().len(), budget, stop)?;
        }
    }
    full_exact::read(body, faces.sides, faces.middle, Some(true)).map_err(|why| match why {
        Refusal::Face(face) => FullError::Apart { face },
        Refusal::Step => FullError::Step,
        Refusal::TooShort {
            face,
            reaches,
            needed,
        } => FullError::TooShort {
            face,
            reaches,
            needed,
            radius: needed,
        },
        Refusal::TooNarrow(radius) => FullError::TooNarrow { radius },
        Refusal::Other => unsupported,
    })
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

/// The centre of a ring with a flat top: two cylinders
/// that meet a flat middle face in circles about one centre, within `zone`.
fn ring(body: &Brep, faces: Named, zone: f64) -> Option<Point3> {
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
    let (a, b) = a.zip(b)?;
    (matches!(on(faces.middle), Some(Surface::Plane(_))) && (b - a).length() <= zone).then_some(a)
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
pub(crate) fn extent(body: &Brep, face: FaceId, measure: impl Fn(Point3) -> f64) -> [f64; 2] {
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
    fn read(
        body: &Brep,
        top: &Flat,
        wall: &Flat,
        other: &Flat,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let edges = shared(body, top.face, wall.face);
        Self::on(body, [top, wall, other], edges, budget, stop)
    }

    /// [`Corner::read`] with the `edges` the two faces share, ascending, known already.
    fn on(
        body: &Brep,
        [top, wall, other]: [&Flat; 3],
        edges: Vec<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, FullError> {
        let face = wall.face;
        let turn = top.out.cross(wall.out);
        let Some(first) = edges.first().and_then(|&e| body.edge(e)) else {
            return Err(match turn.normalized() {
                Some(along) => between(body, [top, wall, other], along.into(), budget, stop)?,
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

    /// The strips of the panels of this corner's side from their contacts `on`, where `edges` are
    /// all the edges the middle face has with that side.
    fn strips(
        &self,
        body: &Brep,
        edges: &[EdgeId],
        on: Vec<(FaceId, Contact)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Taken>, FullError> {
        pay(edges.len() + on.len(), budget, stop)?;
        let place = |p: Point3| (p - self.at).dot(self.along);
        let side = Self {
            edges: edges.to_vec(),
            ..self.clone()
        };
        // where each begins, in order
        let runs = side.runs(body).into_iter();
        let runs: Vec<f64> = runs.map(|[from, _]| place(from.point())).collect();
        let strips = on.into_iter().map(|(wall, contact)| {
            let Under { at, along, .. } = contact.under;
            let [from, to] = contact.under.stretch;
            let mid = place(at + along * (0.5 * (from + to)));
            let run = runs.partition_point(|&begins| begins <= mid);
            Taken { wall, run, contact }
        });
        Ok(strips.collect())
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
                if self.edges.binary_search(&e.id()).is_ok() {
                    continue;
                }
                let Some([shallow, deep]) = under.edge_depths(e, budget, stop)? else {
                    continue;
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
                slope: 0.0,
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
    /// Greatest depth of contact. A wedge is measured from the deeper end.
    needed: f64,
    /// Change in depth per unit of run. Zero for parallel edges.
    slope: f64,
    /// Whether the walls fall away from the middle face: a rib's round, not a groove's.
    falls: bool,
}

impl Contact {
    /// The planner proved the entire line on the wall for a wedge with vertical ends.
    /// The contact depth is affine, so clipping against another strip still takes
    /// just the two ends of the line.
    fn wedge(body: &Brep, ask: &BlendAsk, down: Vec3, falls: bool) -> Result<Self, FullError> {
        let ([id], Size::Law(law)) = (ask.edges.as_slice(), &ask.size) else {
            return Err(FullError::NotPlaced);
        };
        let [a, b] = *law.values(0) else {
            return Err(FullError::NotPlaced);
        };
        let edge = body.edge(*id).ok_or(FullError::NotPlaced)?;
        let (p, q) = (edge.start().point(), edge.end().point());
        let (at, to) = if a >= b { (p, q) } else { (q, p) };
        let run = to - at;
        let length = run.length();
        let along = run.normalized().ok_or(FullError::NotPlaced)?.into();
        let line = [0.0, length];
        Ok(Self {
            under: Under {
                at,
                along,
                down,
                stretch: line,
                near: NEAR * body.resolution().zone().mm(),
            },
            own: 0,
            line,
            width: line,
            needed: a.max(b),
            slope: -(a - b).abs() / length,
            falls,
        })
    }

    fn depth(&self, place: f64) -> f64 {
        self.needed + self.slope * place
    }

    /// The point at `place` on this line.
    fn point(&self, place: f64) -> Point3 {
        self.under.at + (self.under.along * place + self.under.down * self.depth(place))
    }

    /// The place and the depth under `other`'s run of the point at `place` on this line. No point
    /// in space is made on the way: far out it would be rounded by more than is asked here.
    fn seen(&self, place: f64, other: &Under) -> [f64; 2] {
        let own = self.under.along * place + self.under.down * self.depth(place);
        other.off((self.under.at - other.at) + own)
    }

    /// How far inside this strip a point at `place`, `depth` is, against each of its four sides.
    /// Two lines of contact within `zone` of each other are one, and neither strip takes the
    /// other's.
    fn inside(&self, [place, depth]: [f64; 2], zone: f64) -> [f64; 4] {
        let [from, to] = self.width;
        [
            depth + zone,
            self.depth(place) - zone - depth,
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
        if self.slope != 0.0 {
            return Ok(vec![self.line]);
        }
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
/// the module docs' several asks. `told` gives the wall to name for a round, by its place, and the
/// wall and the contact it loses.
fn shared_walls(
    body: &Brep,
    rounds: &[Full],
    told: impl Fn(usize, FaceId, &Contact) -> FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FullError> {
    let zone = body.resolution().zone().mm();
    // each with the ask, the side and the run whose line it is a part of
    let mut on: Vec<(FaceId, [usize; 3], &Contact)> = Vec::new();
    let mut rims = BTreeMap::new();
    for (i, r) in rounds.iter().enumerate() {
        match &r.contacts {
            Contacts::Flat(contacts) => {
                for (k, side) in contacts.iter().enumerate() {
                    on.extend(side.iter().map(|s| (s.wall, [i, k, s.run], &s.contact)));
                }
            }
            Contacts::Ring(centre) => {
                // Both circular strips on a common cylinder must fit between its rims.
                let [radius, _] = r.plan.design;
                for face in r.faces.sides {
                    pay(1, budget, stop)?;
                    if let Some((other, depth)) = rims.insert(face, (*centre, radius.mm())) {
                        let reaches = (*centre - other).length() - depth;
                        if reaches < radius.mm() - zone {
                            return Err(FullError::TooShort {
                                face,
                                reaches: Length::from_mm(reaches.max(0.0)),
                                needed: radius,
                                radius,
                            });
                        }
                    }
                }
            }
        }
    }
    // On a wall split into panels a line lies on several of them, and must keep a piece on one.
    let mut parts: BTreeMap<[usize; 3], usize> = BTreeMap::new();
    for &(_, line, _) in &on {
        *parts.entry(line).or_default() += 1;
    }
    let mut lost: BTreeMap<[usize; 3], FullError> = BTreeMap::new();
    let mut kept: BTreeSet<[usize; 3]> = BTreeSet::new();
    on.sort_by_key(|&(wall, [i, ..], _)| (wall, i));
    for wall in on.chunk_by(|a, b| a.0 == b.0) {
        // a wall of one ask is its own; [`Corner::reach`] has judged it
        let alone = wall
            .iter()
            .all(|x| wall.first().is_some_and(|y| x.1[0] == y.1[0]));
        let Some(face) = wall.first().and_then(|x| body.face(x.0)).filter(|_| !alone) else {
            kept.extend(wall.iter().map(|&(_, line, _)| line));
            continue;
        };
        // the wall with its openings filled, by the outline the run is on
        let mut filled: BTreeMap<usize, FaceRecord> = BTreeMap::new();
        for &(wall_id, line, c) in wall {
            let [i, ..] = line;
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
            // The longest contact on one wedge wall can be short of the other
            // wall's maximum when an end cuts the wedge obliquely.
            let radius = if c.slope == 0.0 {
                rounds.get(i).ok_or(FullError::NotPlaced)?.plan.design[0]
            } else {
                Length::from_mm(c.needed)
            };
            let short = |reaches: f64| FullError::TooShort {
                face: told(i, wall_id, c),
                reaches: Length::from_mm(reaches),
                needed: Length::from_mm(c.needed),
                radius,
            };
            let mut taken = Vec::new();
            let mut least = c.needed;
            for &(_, [j, ..], other) in wall {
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
                    return Err(short(least));
                }
                taken.push(part);
            }
            if Contact::keeps(&on_wall, taken, KEEP * zone) {
                kept.insert(line);
            } else if parts.get(&line) == Some(&1) {
                return Err(short(least));
            } else {
                lost.entry(line).or_insert_with(|| short(least));
            }
        }
    }
    let gone = lost.into_iter().find(|(line, _)| !kept.contains(line));
    gone.map_or(Ok(()), |(_, e)| Err(e))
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

    /// The least and the greatest depth of the edge under the run, each enclosed. `None` for an
    /// edge without a curve.
    fn edge_depths(
        &self,
        edge: &Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Ivl; 2]>, FullError> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        if curve.as_line().is_some() {
            let ends = [edge.start().point(), edge.end().point()];
            let depths = self.depths(ends.map(|p| self.place(p)));
            return Ok(Some(depths.map(Ivl::from)));
        }
        let depths = self.curve_depths(curve, interval, budget, stop)?;
        depths
            .map(Some)
            .ok_or(FullError::Unread { edge: edge.id() })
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
///
/// Both outlines are paid for before they are read, a stretch at a time.
fn between(
    body: &Brep,
    [top, wall, other]: [&Flat; 3],
    along: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FullError, FullError> {
    let zone = body.resolution().zone().mm();
    let mut next = BTreeSet::new();
    for edge in outlines(body, wall.face, budget, stop)?.iter().flatten() {
        next.extend(across(edge, wall.face));
    }
    let found = outlines(body, top.face, budget, stop)?
        .into_iter()
        .flatten()
        .filter(|e| {
            let run = e.end().point() - e.start().point();
            run.length() > zone && run.cross(along).length() <= zone
        })
        .filter_map(|e| across(&e, top.face))
        .filter(|&f| f != other.face && next.contains(&f))
        .min()
        .map_or(FullError::Apart { face: wall.face }, |face| {
            FullError::Between { face }
        });
    Ok(found)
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
            slope: 0.0,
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
                    // A single clamped span has a control hull even when no float lies
                    // inside it. The reversed weighted three-step span still needs a split.
                    let is_read = weights.is_none() || a == 0.0 || b - a == step || !backwards;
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
