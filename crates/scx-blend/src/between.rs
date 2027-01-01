// Written for solidcorex. Apache-2.0.
//! The round between two faces that share no edge (issue 610): the walls of two bosses on a
//! plate, joined by a filling whose free sides are the rounds of a ball that rolls between them.
//!
//! [`blend`](crate::blend) starts at an edge; here there is none. A [`BetweenAsk`] names the
//! faces of side A and of side B, the size and the section, and may name a point near the
//! round it is for. The ball that touches both sides stands in front of the gap or behind it,
//! so a gap has two rounds, and the filling is what they and the two sides close between them.
//!
//! **What is built.** Straight boss walls: each side is faces of one cylinder with the
//! material inside, and the two axes are parallel. Square to the axes the walls are two
//! circles of radii `R1` and `R2`, `D` apart, and a ball of radius `r` that touches both has its
//! centre `R1 + r` from one and `R2 + r` from the other. At constant radius its path is a line, so
//! each round is an exact cylinder, tangent to each wall along a line. Nothing is sampled or
//! fitted.
//!
//! One of the two sides may be flat: faces of one plane along the other side's axis, facing it.
//! The ball's centre is then `r` from the plane and `R + r` from the axis, its path a line as
//! before. A plane that leans to the axis is one of the tapered walls below.
//!
//! **Two flat walls.** Both may be flat where their planes cross and something narrow lies between
//! them: a groove's floor, a chamfer, a strip that stops part way ([`flats`]). The ball touches
//! both in one place across, not in front and behind, so there is one round. It takes the faces
//! between, fills a groove and takes material off a corner. Two flat walls side by side
//! leave no line that closes the gap and are refused as the walls they are
//! ([`BetweenError::Wall`]). A flat wall, floor or end may be stored as a net that lies in a plane:
//! the round is the one between the planes, and the walls keep their nets; an end may come out as
//! its plane.
//!
//! **Sides of several faces.** A straight side may turn corners: flat faces and faces of
//! cylinders along one axis, each running smoothly into the next, such as the wall of a boss with
//! a slot's outline, one with rounded corners, or a rib and the fillets it leaves a boss in. Square
//! to the axis such a side is a chain of lines and arcs. The ball touches one of them, not
//! always the same in front as behind, and the filling runs along all that lie between the two
//! contacts. Name every face the filling touches: where a side goes on smoothly past the
//! faces named and the filling would lie on the next, the refusal names it
//! ([`BetweenError::RunsOn`]). Faces of a side that do not run smoothly into each other are
//! refused ([`BetweenError::SeveralWalls`]).
//!
//! **Other sections.** Between two straight bosses, or one and a flat wall along its axis, the
//! free side may be another section between the same two contacts ([`BetweenAsk::section`],
//! [`profile`]): the chord, a chamfer between walls that share no edge, a conic tangent to both
//! walls, or a smooth section that takes their curvature too. Along straight walls every one is
//! the same at every height, so the face is exact: a plane for a chord, the curve extruded
//! otherwise. The ball decides where the contacts are, by its radius or, where the size is a
//! chord's width, by how far apart they come to lie.
//! Whether material stays between the two free sides is judged on the sections themselves: two
//! chords stand clear of each other where the balls' own arcs would cross. The rounds of a gap
//! may differ in section as they may in size.
//!
//! **Variable radius.** One rolling radius law can supply both rounds between separate
//! cylinders with square ends ([`BetweenAsk::size`]). For centre `C(h)` and radius `r(h)`
//! at axial height `h`, a point `P` of the envelope satisfies both `|P - C|² = r²` and
//! `(P - C) dot C' = -r r'`. The wall contacts lie at height `h`. The intervening arc
//! can leave that plane. Its centre is `C - C' r r' / |C'|²`. The end planes trim this
//! envelope, using the same polynomial past the ends where necessary. Where the rounds in
//! front and behind leave less than the required material between them, the refusal names
//! the height from the chosen end ([`BetweenError::RollsThroughAt`]).
//!
//! **Spline walls.** A NURBS copy of a boss's wall, straight or tapered, or of a flat wall is read
//! as what it copies, whatever the other side is stored as ([`spline`]).
//! Two convex spline profiles extruded from the same floor to separate coplanar caps
//! also admit a pair of rounds at one radius, asked without a near point. Their
//! contact bounds cover the whole height ([`MadeBetween::contact_bound`]).
//!
//! **Tapered walls.** A side may be faces of one cone about such an axis instead ([`taper`]),
//! beside a boss or a flat wall, and a flat wall beside either may lean to the axis.
//! The ball then climbs along the walls, and where they draw apart upwards it can cross over
//! the gap from in front to behind: the two rounds are one face with a saddle. Such a round is a
//! [`Blend`] with its certified net. Where the two cross below that saddle they are cut off along
//! the plane through both axes, in a sharp ridge that runs out in a point on each wall. Walls with
//! no taper are the straight ones above.
//!
//! **Which rounds.** An ask without a point is for every round of its gap that no other ask
//! names. An ask with a point is for the round on the point's side of the plane through both
//! axes, or through the one axis and square to the flat wall, so the two rounds of a gap can
//! differ in size. One round alone closes no filling and is refused
//! ([`BetweenError::OtherSideOpen`]).
//!
//! **Which sizes.** The ball reaches from wall to wall for `r > (D - R1 - R2) / 2`. That is
//! not enough: up to a larger radius the round in front and the one behind cross, no material
//! stays between them and the ball rolls through the gap ([`section::waist`]; for equal walls
//! and equal balls up to `((D/2)^2 - R^2) / (2 R)`, beside a flat wall `D` from the axis up to
//! `(D - R) / (1 + sqrt(2 R / (R + D)))`). Two balls of different size are judged
//! together: a ball that would cross one of its own size can stand beside a larger one. Both
//! refusals name a radius only where the gap was filled with it, in this body, after the gaps
//! asked before it and against the other ball as asked ([`fill`]). It speaks for that gap: one
//! asked after it was not tried.
//!
//! **Walls that touch.** At `D = R1 + R2` the walls meet in a line, and the rounds are what they
//! are beside it: the same section, whose two halves now meet in a point. Beside the line the
//! space between the walls narrows to nothing at no angle, and what edges a union left there is
//! chance: one that four faces share, two a hair either side of the line, or none. So the
//! filling leaves each wall before the line and runs straight through the material behind it
//! ([`wall::through_touch`]). The line and its edges lie inside the filling and go, two solids
//! that met only there become one, and what is added is still the section alone. The filling
//! aims to run no deeper than half the proved way to the nearest other face behind the wall, a
//! tube's bore say ([`Place::kept_clear`]), but always as deep as it takes to bury the touch. Where
//! that least depth is the greater, what the union did and [`placed`] decide whether a face is in
//! its way. Walls within [`LEAST_ZONES`] of touching, apart or
//! crossing, are filled this way, so nothing jumps at the line. Walls that cross by more share an edge, which
//! [`blend`](crate::blend) rounds.
//!
//! **Where it ends.** Along the axes the filling runs as far as both walls stand across the
//! gap ([`wall::reach`]): to the face they stand on, or to the nearer of their own ends, whose
//! surface it carries on. That is a plane, square to the axes or slanting, a ball, a cone or a
//! cylinder across ([`lid`]). A boss whose rim is rounded, chamfered or domed ends at that rim,
//! and the filling ends flat there. Each end of the filling is one surface. Two tops within the
//! document's resolution of each other, flat or slanting, are one there: the union may put them,
//! and the filling's end, on one surface, which moves a top by no more than the resolution and
//! gives no warning. Tops farther apart keep their own places, and the higher boss stands on
//! above the filling.
//!
//! **What is in the way.** The filling is united with the body, and what the union did decides:
//! it may touch the two sides and the flat faces at its two ends. Any other face it swallows,
//! cuts or lies flush with is a refusal naming the face ([`BetweenError::InTheWay`]), and so is a filling that
//! stands past the end of the face under it ([`BetweenError::NoFloor`]). A hole under the filling
//! or a pin inside it is found this way though the union closes the one and swallows the other
//! and is a sound body. As in
//! [`blend`](crate::blend), only the space the round fills is asked to be free, not the space
//! the ball rolls in.

use std::borrow::Cow;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::{ContactError, PointClass, classify_point_under, faces_contact};
use scx_boolean::{BooleanError, BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, Done, Outcome, Warning, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Origin, VertexId};
use scx_curve::{Curve, Line};
use scx_make::{ExtrudeFaces, Made, Span, extrude};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Side, Support};
use scx_surface::{Aim, Cylinder, Short, Surface, pcurve_of};

use crate::insert::{NoItems, reported};
use crate::{MadeBlend, Size};

mod apart;
mod blocks;
mod chain;
mod chord;
mod crest;
mod error;
mod flats;
mod height;
mod lid;
mod profile;
mod ridge;
mod section;
mod sheet;
mod spline;
mod taper;
mod track;
mod wall;

pub use error::BetweenError;
use lid::{Ground, Lid, Work};
use profile::Free;
use section::{Ball, Pair, Shape};
pub(crate) use wall::material;
use wall::{End, Floors, Level, Reach, Seat, Strip, Wall};

/// The least size built, in zones, of a radius, of the material between two rounds and of
/// the height they run over: [`crate::radius_supported`]'s.
const LEAST_ZONES: f64 = 8.0;

/// The one of `pair` for side A, in front or below (0), or for side B, behind or above.
fn one<T>(pair: &[T; 2], i: usize) -> &T {
    let [a, b] = pair;
    if i == 0 { a } else { b }
}

/// Faces to round between, with one size and section (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BetweenAsk {
    /// The faces of side A and of side B, each in any order.
    pub sides: [Vec<FaceId>; 2],
    /// A ball's radius, or between two straight bosses or one and a flat wall the distance of its
    /// two contacts ([`Size::ChordWidth`]); a refusal that names a size that `fits` gives the
    /// radius of the ball there too, not a width. For two separate cylindrical bosses with square ends, a
    /// single ask for both rounds also takes a one-piece rolling radius [law](crate::EdgeLaw).
    /// Its first value is at the end of the common height containing the vertex
    /// [from](crate::EdgeLaw::from), its last at the other end. The parameter between
    /// them is the height of the ball's centre as a fraction of that overlap.
    pub size: Size,
    /// The cross-section between the ball's two contacts. Every one between two straight bosses or
    /// one and a flat wall; a conic and a smooth one where the filling's ends are square to the
    /// walls. A circle between all other sides and for a radius law.
    pub section: Section,
    /// A point near the wanted round. Without one the ask is for every round of the gap
    /// between the sides that no other ask names by a point. The side it is on does not
    /// depend on which wall is named first, nor on the faces a wall is divided into. It must
    /// lie farther than the document's resolution from the plane through both axes, at every
    /// height of the walls where the axes lean by the little that passes for parallel
    /// ([`BetweenError::NearBoth`]).
    pub near: Option<Point3>,
}

/// The body with the gaps filled, and the rounds made.
#[derive(Debug, Clone)]
pub struct BlendedBetween {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The rounds made, gap by gap in the order asked: a list, not two faces for each gap.
    ///
    /// Where a gap has two separate rounds, the one in front comes before the one behind
    /// (in front is the side of `z x (B - A)`, with `z` side A's axis, or side B's where A is
    /// flat). Where the sides leave room for one round that runs all the way about, as between
    /// tapered bosses high enough for the ball to cross over the gap, there is no front and no
    /// behind: a point has nothing to choose, and two sizes are refused
    /// ([`BetweenError::AskedTwice`]). That holds too where the round is cut off along a ridge
    /// over the gap, which leaves it in several faces, each with the round's ask and names. Two
    /// straight boss walls, or one and a flat wall along its axis, always have two separate rounds,
    /// and so have sides of several faces: there `B - A` is the way across the gap where it is
    /// narrowest, and `z` the axis of the first round face of side A, or of side B where A has
    /// none. Two flat walls have one for each stretch they stand across from each other, and no
    /// front and behind. Read each round by [`MadeBetween::ask`] and [`MadeBetween::between`], not
    /// by its place.
    pub made: Vec<MadeBetween>,
}

impl Outcome for BlendedBetween {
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

/// One round made between two faces: the record that names it, as [`crate::MadeFace`] names a
/// round along an edge.
#[derive(Debug, Clone, PartialEq)]
pub struct MadeBetween {
    face: FaceId,
    between: [FaceId; 2],
    ask: usize,
    blend: MadeBlend,
    contact: Option<[Length; 2]>,
}

impl MadeBetween {
    /// The face, in the blended body.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The face of side A and the one of side B, as its ask names them, the round starts on at its
    /// lower end, in the body asked.
    #[must_use]
    pub const fn between(&self) -> [FaceId; 2] {
        self.between
    }

    /// The ask it was made for.
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// For an extruded spline profile, upper bounds on the separation of the round
    /// and each supporting wall along the complete contact lines, in [`Self::between`]
    /// order. Other constructions, including recognized cylinders, return `None`.
    #[must_use]
    pub const fn contact_bound(&self) -> Option<[Length; 2]> {
        self.contact
    }

    /// The blend definition.
    #[must_use]
    pub const fn blend(&self) -> &MadeBlend {
        &self.blend
    }
}

/// The asks of one gap.
struct Gap {
    /// The two sides' faces in the body asked, ascending, as the first ask names them.
    sides: [Vec<FaceId>; 2],
    /// The asks.
    asks: Vec<Asked>,
}

/// One ask of a gap.
#[derive(Debug, Clone, Copy)]
struct Asked {
    ask: usize,
    /// The law's start in the original body, before earlier fillings can renumber vertices.
    from: Option<Point3>,
    /// Its point.
    near: Option<Point3>,
    /// Whether it names the gap's two sides the other way round.
    turned: bool,
}

/// `body` with the gaps between the faces `asks` name filled between rounds (the module docs),
/// within `cx.doc`'s resolution. Asks that name the same two sides, in either order, are for one
/// gap; gaps are filled one after another in the order they are first asked.
///
/// "Between" is the gap between two walls that stand apart. For spline walls use
/// two cylindrical copies or two convex extrusions as described in the module docs. Two flat
/// walls whose planes cross take one round, which swallows the floor or the strip between them.
/// For the round along a shared edge use [`blend`](crate::blend). Sides that cross
/// at an edge are refused here ([`BetweenError::SharedEdge`]).
///
/// The filling ends at the lower of two tops. Tops within the document's resolution of each
/// other may come out as one face on one plane (the module docs, "Where it ends").
///
/// # Errors
///
/// A [`BetweenError`], `body` as it was:
///
/// - refused, for the caller to change the ask: a face or size that is none, sides that share
///   an edge they do not merely touch in, one round alone, a ball that does not reach or rolls
///   through (naming a radius that fills the gap, where one was found), walls no ball touches
///   or that stand over no common height, another face in the way, no floor under the filling;
/// - [`BetweenError::Contact`] when refinement cannot prove both contacts of a spline round,
/// - unsupported: a wall outside the spline, boss and flat pairs above, a flat wall square to the
///   boss's axis or one a law's radius goes with that leans, two flat sides that do not cross, axes
///   that lean to each other, an end on a face that is
///   none of those the module docs name or on two that cross in the gap, an end between tapered
///   walls that is not square to them, another size or section, an edge that parts a wall in the
///   gap, such as a groove's, which leaves two stretches of height to choose from, a ridge
///   over the gap that is not built ([`BetweenError::Ridge`]);
/// - a spent budget, a stop, or a defect where the filling is not made or united.
pub fn blend_between(
    body: &Brep,
    asks: &[BetweenAsk],
    cx: &mut Cx<'_>,
) -> Result<BlendedBetween, BetweenError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(BetweenError::OtherDocument);
    }
    let gaps = gaps(body, asks, cx.stop)?;
    cx.own_budget(|budget, cx| filled_all(body, &gaps, asks, budget, cx))
}

/// The gaps filled one after another ([`blend_between`]), on one budget.
fn filled_all(
    body: &Brep,
    gaps: &[Gap],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedBetween, BetweenError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let mut made: Vec<MadeBetween> = Vec::new();
    let mut warnings: Vec<Warning> = Vec::new();
    for gap in gaps {
        cx.stop.check()?;
        // the sides as the gaps filled before left them
        let mut here = gap.sides.clone();
        if let Some(c) = &changes {
            let mut work = Work {
                budget: &mut *budget,
                stop: cx.stop,
            };
            let index = c.faces.kept_index(|n| work.pay(n as u64))?;
            for side in &mut here {
                work.pay(side.len() as u64)?;
                let kept: BTreeSet<FaceId> = side.iter().flat_map(|&f| index.of(f)).collect();
                *side = kept.into_iter().collect();
            }
        }
        let mark = cx.scratch.owed_mark();
        let mut filled =
            fill(&at, &here, &gap.asks, asks, budget, cx).map_err(|e| match &changes {
                None => e,
                Some(c) => {
                    let mut work = Work {
                        budget: &mut *budget,
                        stop: cx.stop,
                    };
                    in_asked(e, body, c, (&made, gap), &mut work).unwrap_or_else(|e| e)
                }
            })?;
        // on this gap's own body, whose faces the notes name: the next gap may number them anew
        warnings.extend(settle(&mut filled.body, cx.scratch, mark));
        let mut work = Work {
            budget: &mut *budget,
            stop: cx.stop,
        };
        for mut m in filled.made {
            if let Some(c) = &changes {
                for f in &mut m.between {
                    *f = asked_face(body, c, *f, &mut work)?.unwrap_or(*f);
                }
            }
            made.push(m);
        }
        changes = Some(match changes {
            None => filled.changes,
            Some(before) => then(before, filled.changes, &filled.body, &mut work)?,
        });
        at = filled.body;
        warnings.extend(filled.warnings);
    }
    let mut report = reported(&at, budget.used());
    report.warnings.append(&mut warnings);
    report.warnings.sort();
    report.warnings.dedup();
    Ok(BlendedBetween {
        done: Done::new(at, changes.unwrap_or_default(), report),
        made,
    })
}

/// The face of the asked `body` that `f` is, or is a piece of, after `changes`.
fn asked_face(
    body: &Brep,
    changes: &Changes,
    f: FaceId,
    work: &mut Work<'_>,
) -> Result<Option<FaceId>, BetweenError> {
    let Some(origins) = changes.faces.origins(f) else {
        return Ok(body.face(f).map(scx_brep::Face::id));
    };
    let origins = origins.as_slice();
    work.pay(1 + origins.len() as u64)?;
    Ok(origins.iter().find_map(|o| match o {
        Origin::Face(f) => Some(*f),
        _ => None,
    }))
}

/// A refusal met after gaps were filled (`changes`), in the entities of the asked body.
///
/// # Errors
///
/// A stop or a spent budget met in reading them.
fn in_asked(
    e: BetweenError,
    body: &Brep,
    changes: &Changes,
    (made, gap): (&[MadeBetween], &Gap),
    work: &mut Work<'_>,
) -> Result<BetweenError, BetweenError> {
    let ask = gap.asks.first().map_or(0, |a| a.ask);
    Ok(match e {
        BetweenError::InTheWay { face } | BetweenError::NoFloor { face }
            if made.iter().any(|m| m.face == face) =>
        {
            BetweenError::FillsMeet { ask }
        }
        BetweenError::InTheWay { face } => asked_face(body, changes, face, work)?
            .map_or(BetweenError::FillsMeet { ask }, |face| {
                BetweenError::InTheWay { face }
            }),
        BetweenError::NoFloor { face } => asked_face(body, changes, face, work)?
            .map_or(BetweenError::FillsMeet { ask }, |face| {
                BetweenError::NoFloor { face }
            }),
        // an edge an earlier filling left on the wall
        BetweenError::WallCut { edge } if body.edge(edge).is_none() => {
            BetweenError::FillsMeet { ask }
        }
        e => e,
    })
}

/// The asks read and grouped by the two sides they name, in the order the gaps are first asked.
fn gaps<'a>(
    body: &Brep,
    asks: impl IntoIterator<Item = &'a BetweenAsk>,
    stop: &Stop,
) -> Result<Vec<Gap>, BetweenError> {
    stop.check()?;
    let zone = body.resolution().zone().mm();
    let mut out: Vec<Gap> = Vec::new();
    // the place in `out` of the gap between two sides, the lesser side first
    let mut places: BTreeMap<[Vec<FaceId>; 2], usize> = BTreeMap::new();
    for (i, ask) in asks.into_iter().enumerate() {
        stop.check()?;
        let (size, from) = height::read(body, ask, i)?;
        if !(size.mm().is_finite() && crate::radius_supported(size.mm(), zone)) {
            return Err(BetweenError::Size { size });
        }
        if ask.near.is_some_and(|p| !p.is_finite()) {
            return Err(BetweenError::Near);
        }
        let sides = ask.sides.clone().map(|mut side| {
            side.sort_unstable();
            side.dedup();
            side
        });
        for side in &sides {
            if side.is_empty() {
                return Err(BetweenError::NoFaces);
            }
            if let Some(&face) = side.iter().find(|&&f| body.face(f).is_none()) {
                return Err(BetweenError::NoFace { face });
            }
        }
        let [a, b] = &sides;
        if let Some(&face) = a.iter().find(|f| b.binary_search(f).is_ok()) {
            return Err(BetweenError::BothSides { face });
        }
        let turned = a > b;
        let asked = Asked {
            ask: i,
            from,
            near: ask.near,
            turned,
        };
        let pair = if turned { [b, a] } else { [a, b] }.map(Clone::clone);
        match places.entry(pair) {
            Entry::Occupied(place) => {
                if let Some(gap) = out.get_mut(*place.get()) {
                    // against the sides as the first ask names them
                    let turned = gap.sides.first() != sides.first();
                    gap.asks.push(Asked { turned, ..asked });
                }
            }
            Entry::Vacant(place) => {
                place.insert(out.len());
                out.push(Gap {
                    sides,
                    asks: vec![Asked {
                        turned: false,
                        ..asked
                    }],
                });
            }
        }
    }
    if out.is_empty() {
        return Err(BetweenError::NoAsks);
    }
    Ok(out)
}

/// The radius of ask `i`: read by [`gaps`].
fn radius(asks: &[BetweenAsk], i: usize) -> f64 {
    match asks.get(i).map(|a| &a.size) {
        Some(Size::Radius(r)) => r.mm(),
        // The largest control bounds the wall strip read before the overlap is known.
        Some(Size::Law(law)) => law.largest(),
        _ => f64::NAN,
    }
}

/// What tells ask `i` from another for the same round: its size, whether that is a chord's width,
/// and its section.
fn wanted(asks: &[BetweenAsk], i: usize) -> (u64, bool, Section) {
    let (size, wide) = match asks.get(i).map(|a| &a.size) {
        Some(Size::ChordWidth(w)) => (w.mm(), true),
        _ => (radius(asks, i), false),
    };
    (size.to_bits(), wide, section(asks, i))
}

/// The section of ask `i`.
fn section(asks: &[BetweenAsk], i: usize) -> Section {
    asks.get(i).map_or(Section::Circle, |a| a.section)
}

/// `asks` with each chord's width of `gap` as the radius of the ball it is the chord of: as they are,
/// for nothing, where the gap has none.
fn by_radius<'a>(
    pair: &Pair,
    gap: &[Asked],
    asks: &'a [BetweenAsk],
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Cow<'a, [BetweenAsk]>, BetweenError> {
    /// The most steps of the search for one radius, to its last bit.
    const STEPS: u64 = 256;
    let wide = |a: &Asked| matches!(asks.get(a.ask).map(|a| &a.size), Some(Size::ChordWidth(_)));
    if !gap.iter().any(wide) {
        return Ok(Cow::Borrowed(asks));
    }
    work.pay(asks.len() as u64)?;
    let mut out = asks.to_vec();
    for &Asked { ask, .. } in gap {
        let Some(asked) = out.get_mut(ask) else {
            continue;
        };
        let Size::ChordWidth(wide) = asked.size else {
            continue;
        };
        let wide = wide.mm();
        work.pay(STEPS)?;
        let r = if wide > pair.gap() {
            // the feet are placed within a few roundings of the radius
            profile::radius_of_width(pair, wide, zone / (64.0 * f64::EPSILON))
                .ok_or(BetweenError::TooLarge { ask })?
        } else {
            // the ball that wide does not reach across either
            wide / 2.0
        };
        asked.size = Size::Radius(Length::from_mm(r));
    }
    Ok(Cow::Owned(out))
}

/// Refuses the first ask of `gap` that is for more than a ball's own round of a radius.
fn rolled_only(gap: &[Asked], asks: &[BetweenAsk]) -> Result<(), BetweenError> {
    for &Asked { ask, .. } in gap {
        if section(asks, ask) != Section::Circle {
            return Err(BetweenError::Section { ask });
        }
        if matches!(asks.get(ask).map(|a| &a.size), Some(Size::ChordWidth(_))) {
            return Err(BetweenError::SizeKind { ask });
        }
    }
    Ok(())
}

/// The ask of the round in front and of the one behind. `stands` tells how each side stands.
fn rounds_asked(
    zone: f64,
    stands: impl Fn(usize, &mut Budget) -> Result<wall::Stands, BetweenError>,
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[usize; 2], BetweenError> {
    // read once, and only where a point asks for a side
    let stood = if gap.iter().any(|a| a.near.is_some()) {
        [stands(0, budget)?, stands(1, budget)?]
    } else {
        [
            wall::Stands::Along(Vec::new()),
            wall::Stands::Along(Vec::new()),
        ]
    };
    let in_front =
        |at: Point3, budget: &mut Budget| wall::is_in_front(&stood, at, zone, budget, stop);
    named_rounds(in_front, gap, asks, budget)
}

/// The ask of the round in front and of the one behind. `in_front` tells which a point is near,
/// `None` where it does not.
fn named_rounds(
    in_front: impl Fn(Point3, &mut Budget) -> Result<Option<bool>, BetweenError>,
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
) -> Result<[usize; 2], BetweenError> {
    let same = |a: usize, b: usize| {
        if wanted(asks, a) == wanted(asks, b) {
            Ok(())
        } else {
            Err(BetweenError::AskedTwice { asks: [a, b] })
        }
    };
    let (mut front, mut behind) = (None, None);
    let mut both = Vec::new();
    for &Asked { ask, near, .. } in gap {
        let Some(at) = near else {
            both.push(ask);
            continue;
        };
        let first = in_front(at, budget)?.ok_or(BetweenError::NearBoth { at })?;
        let slot = if first { &mut front } else { &mut behind };
        match *slot {
            None => *slot = Some(ask),
            Some(before) => same(before, ask)?,
        }
    }
    // the asks that name no round are for the rounds no other names
    let first = both.first().copied();
    if let (Some(first), false) = (first, front.is_some() && behind.is_some()) {
        both.iter().try_for_each(|&ask| same(first, ask))?;
    }
    match (front.or(first), behind.or(first)) {
        (Some(front), Some(behind)) => Ok([front, behind]),
        (front, behind) => Err(BetweenError::OtherSideOpen {
            ask: front.or(behind).unwrap_or(0),
        }),
    }
}

/// A gap filled.
struct Filled {
    body: Brep,
    changes: Changes,
    made: Vec<MadeBetween>,
    /// What the union warned of: a feature it left out, a touch it did not join.
    warnings: Vec<Warning>,
}

/// The gap between `sides` (of `body`, ascending) filled between the rounds `gap` asks.
///
/// A refusal of a ball that is too small names a radius only where that radius fills the gap
/// here: it is tried, in place of the ask's and with everything else as asked. A larger ball
/// fills more, so the least radius the section allows is the one with the best chance; it is
/// tried first rounded up to a short number. The trials only word the refusal: where the
/// budget runs out in one, no other is made and the refusal names no radius.
fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let refusal = match fill_as_asked(body, sides, gap, asks, budget, cx) {
        Err(e) => e,
        filled => return filled,
    };
    let (BetweenError::TooSmall {
        ask,
        fits: Some(least),
        ..
    }
    | BetweenError::RollsThrough {
        ask,
        fits: Some(least),
        ..
    }
    | BetweenError::Ridge {
        ask,
        fits: Some(least),
        ..
    }) = refusal
    else {
        return Err(refusal);
    };
    let mut tried = asks.to_vec();
    for size in [section::short_above(least.mm()), least.mm()].map(Length::from_mm) {
        if let Some(ask) = tried.get_mut(ask) {
            ask.size = Size::Radius(size);
        }
        match fill_as_asked(body, sides, gap, &tried, budget, cx) {
            Ok(_) => return Err(refusal.with_fit(Some(size))),
            Err(e) => match e.kind() {
                ErrorKind::Cancelled => return Err(BetweenError::Stopped),
                ErrorKind::Exhausted => break,
                _ => {}
            },
        }
    }
    Err(refusal.with_fit(None))
}

/// [`fill`] at the sizes asked. A ball that is too small is refused with the least radius the
/// section allows in its place, which nothing has tried yet.
fn fill_as_asked(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let nets = !sides.iter().any(Vec::is_empty)
        && sides.iter().flatten().any(|&id| spline::is_net(body, id));
    if let Some(a) = gap.iter().find(|a| a.from.is_some()) {
        rolled_only(gap, asks)?;
        if gap.len() != 1 || taper::is_tapered(body, sides) {
            return Err(BetweenError::SizeKind { ask: a.ask });
        }
        if nets && let Some(done) = spline::fill(body, sides, gap, asks, budget, cx)? {
            return Ok(done);
        }
        return taper::fill(body, sides, gap, asks, budget, cx);
    }
    if sides.iter().any(Vec::is_empty) {
        return Err(BetweenError::NoFaces);
    }
    let [a, b] = sides;
    if let Some(flat) = Wall::read_flat(body, sides, cx.settings.promotes(), budget, cx.stop)? {
        let [wall_a, wall_b] = &flat;
        if wall_a.solid != wall_b.solid {
            return Err(BetweenError::TwoSolids);
        }
        let shared = shared_edges(body, a, b).first().copied();
        let walls = ([wall_a, wall_b], shared);
        rolled_only(gap, asks)?;
        return flats::fill(body, sides, walls, gap, asks, budget, cx);
    }
    if nets && let Some(done) = spline::fill(body, sides, gap, asks, budget, cx)? {
        return Ok(done);
    }
    if taper::is_tapered(body, sides) {
        rolled_only(gap, asks)?;
        return taper::fill(body, sides, gap, asks, budget, cx);
    }
    let zone = body.resolution().zone().mm();
    let (wall_a, wall_b) = match (Wall::read(body, a), Wall::read(body, b)) {
        (Ok(a), Ok(b)) => (a, b),
        (
            Err(e @ (BetweenError::SeveralWalls { .. } | BetweenError::Wall { .. })),
            Ok(_) | Err(BetweenError::SeveralWalls { .. } | BetweenError::Wall { .. }),
        )
        | (Ok(_), Err(e @ (BetweenError::SeveralWalls { .. } | BetweenError::Wall { .. })))
            if a.len().max(b.len()) > 1 =>
        {
            rolled_only(gap, asks)?;
            return chain::fill(body, sides, e, gap, asks, budget, cx);
        }
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    let shapes = [&wall_a, &wall_b].map(Wall::shape);
    let drift = match wall::faces_an_axis(body, [&wall_a, &wall_b]) {
        // beside a flat wall that leans to the boss's axis the ball climbs as beside a cone
        Err(BetweenError::Wall { .. }) if shapes != [Shape::Flat; 2] => {
            rolled_only(gap, asks)?;
            return taper::fill(body, sides, gap, asks, budget, cx);
        }
        drift => drift?,
    };
    let seat = wall::seat(body, [&wall_a, &wall_b]);
    let touch = seat
        .as_ref()
        .is_ok_and(|&(_, apart)| Pair { shapes, apart }.touch(LEAST_ZONES * zone));
    // where the walls touch, the edges they share go into the filling
    let shared = shared_edges(body, a, b);
    if let Some(&edge) = shared.first()
        && !touch
    {
        return Err(BetweenError::SharedEdge { edge });
    }
    if wall_a.solid != wall_b.solid && shared.is_empty() {
        return Err(BetweenError::TwoSolids);
    }
    let (seat, apart) = seat?;
    let before = budget.used();
    let stands = |i: usize, budget: &mut Budget| {
        let wall = if i == 0 { &wall_a } else { &wall_b };
        wall.stands(body, budget, cx.stop)
    };
    let asked = rounds_asked(zone, stands, gap, asks, budget, cx.stop)?;
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let pair = Pair { shapes, apart };
    let before = budget.used();
    let mut work = Work {
        budget: &mut *budget,
        stop: cx.stop,
    };
    let told = by_radius(&pair, gap, asks, zone, &mut work).and_then(|asks| {
        Ok((
            balls((&pair, drift), asked, &asks, zone, &mut work, cx)?,
            asks,
        ))
    });
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let ((balls, frees), asks) = told?;
    let asks = &asks;
    let whole = strips(shapes, apart, &balls);
    let turned = asked.map(|ask| gap.iter().any(|g| g.ask == ask && g.turned));
    let place = Place {
        walls: [wall_a, wall_b],
        sides,
        seat,
        balls,
        frees,
        sections: asked.map(|ask| section(asks, ask)),
        asked,
        turned,
    };
    let strips = if touch {
        wall::through_touch(body, &place.seat, whole, (pair.gap(), &shared), zone)?
    } else {
        whole
    };
    place.filled(body, strips, budget, cx)
}

/// Two walls with the balls between them, read and ready to be filled.
struct Place<'a> {
    walls: [Wall<'a>; 2],
    sides: &'a [Vec<FaceId>; 2],
    seat: Seat,
    /// The balls in front and behind, the free side beside each, and the ask it is for.
    balls: [Ball; 2],
    frees: [Free; 2],
    sections: [Section; 2],
    asked: [usize; 2],
    /// Whether the ask of each names the two sides the other way round.
    turned: [bool; 2],
}

impl Place<'_> {
    /// `body` with the filling along `strips` of the walls.
    fn filled(
        &self,
        body: &Brep,
        strips: [Strip; 2],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Filled, BetweenError> {
        let zone = body.resolution().zone().mm();
        let Self {
            walls: [wall_a, wall_b],
            seat,
            balls,
            frees,
            sections,
            asked,
            turned,
            ..
        } = self;
        let [strip_a, strip_b] = &strips;
        let ground = Ground::new(&strips, balls, frees).ok_or(BetweenError::Definition)?;
        let before = budget.used();
        let (on_a, on_b) = ((strip_a, wall_b.faces), (strip_b, wall_a.faces));
        let mut floors = Floors::new(body, seat);
        let read_a = wall_a.over(&mut floors, on_a, &ground, budget, cx.stop)?;
        let read_b = wall_b.over(&mut floors, on_b, &ground, budget, cx.stop)?;
        let mut work = Work {
            budget,
            stop: cx.stop,
        };
        let [read_a, read_b] = wall::together(body, seat, &ground, [read_a, read_b]);
        let reads = [&read_a, &read_b];
        let reach = wall::reach(&mut floors, reads, (&strips, &ground), zone, &mut work)?;
        // the faces each round starts on
        let mut starts = |ball: &Ball| {
            let [foot_a, foot_b] = ball.feet.map(|foot| (foot, &reach.lower));
            Ok::<_, BetweenError>([
                wall_a.face_at(body, seat, foot_a, budget, cx.stop)?,
                wall_b.face_at(body, seat, foot_b, budget, cx.stop)?,
            ])
        };
        let [front, behind] = balls;
        let on = [starts(front)?, starts(behind)?];
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        let clear = self.kept_clear(&mut floors, strips, &reach, budget, cx)?;
        // a curve is united on its chord where nothing but the filling is between the two, and as it
        // is where something is: told by the shape, before either is made
        let on_chord = self.on_chords(&mut floors, &reach, budget, cx)?;
        let mut sides = frees.clone();
        for (side, &chord) in sides.iter_mut().zip(&on_chord) {
            if chord {
                *side = Free::Chord;
            }
        }
        let made = self.united(body, (&clear, &sides), (&reach, &ground), budget, cx)?;
        let (united, faces) = self.bent(made, on_chord, &reach, budget, cx)?;
        let mut made = Vec::with_capacity(2);
        let rounds = balls
            .iter()
            .zip(on)
            .zip(asked.iter().zip(turned))
            .zip(faces);
        let rounds = rounds.zip(sections.iter().zip([false, true]));
        for ((((ball, [on_a, on_b]), (&ask, &turned)), face), (&section, behind)) in rounds {
            let [foot_a, foot_b] = ball.feet;
            let mut feet = [(on_a, foot_a), (on_b, foot_b)];
            // the ask's own side A first
            if turned {
                feet.reverse();
            }
            // from the round's lowest point to its highest
            let [[from, _], [_, to]] = [&reach.lower, &reach.upper].map(|l| l.along_round(behind));
            let blend = definition(body, seat, (ball, section), feet, [from, to], true, cx)
                .ok_or(BetweenError::Definition)?;
            made.push(MadeBetween {
                face,
                between: feet.map(|(on, _)| on),
                ask,
                blend: MadeBlend::Rolled(blend),
                contact: None,
            });
        }
        let mut work = Work {
            budget,
            stop: cx.stop,
        };
        let changes = of_the_body(united.changes, [body, &united.body], &mut work)?;
        Ok(Filled {
            body: united.body,
            changes,
            made,
            warnings: united.report.warnings,
        })
    }

    /// `body` united with the filling between `strips` and the free sides `frees`, and its rounds in
    /// front and behind, where nothing but the two sides and the ends met it.
    fn united(
        &self,
        body: &Brep,
        (strips, frees): (&[Strip; 2], &[Free; 2]),
        (reach, ground): (&Reach, &Ground),
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Done<scx_boolean::NoItems>, Vec<FaceId>), BetweenError> {
        let seat = &self.seat;
        let filling = filling(
            seat,
            strips,
            (&self.balls, frees),
            (reach, ground),
            budget,
            cx,
        )?;
        let united = united(body, &filling.body, budget, cx)?;
        let lies_at = |f: FaceId, level: &Level| {
            let end = (level.height, level.faces_up());
            level.on.contains(&f)
                || match &level.lid {
                    Some(lid) => {
                        lid.faces_up == level.faces_up() && lid.holds(body, f, (seat, ground))
                    }
                    None => lid::on_level(body, f, end, (seat, ground.feet())),
                }
        };
        let [start, end] = filling.ends;
        let faces = placed(
            [body, &united.body],
            &united.changes,
            &Placing {
                start,
                ends: &[end],
                walls: &filling.walls,
                rounds: &filling.rounds,
            },
            self.sides,
            (seat, lies_at),
            reach,
            &mut Work {
                budget,
                stop: cx.stop,
            },
        )?;
        Ok((united, faces))
    }

    /// The body united with the filling, with the sections' own curves in the places of those free
    /// sides that are `on_chord`. A curve runs on the filling's side of its chord and nothing but
    /// the filling was there ([`Self::on_chords`]), so the faces around only give way. Refused
    /// where a face is parted.
    fn bent(
        &self,
        (mut united, faces): (Done<scx_boolean::NoItems>, Vec<FaceId>),
        on_chord: [bool; 2],
        reach: &Reach,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Done<scx_boolean::NoItems>, Vec<FaceId>), BetweenError> {
        let heights = [reach.lower.height, reach.upper.height];
        for ((&face, free), chord) in faces.iter().zip(&self.frees).zip(on_chord) {
            if let (Free::Curve(bow), true) = (free, chord) {
                let on = (&self.seat, heights);
                united.body = profile::bent(united.body, (face, bow), on, budget, cx)?;
            }
        }
        Ok((united, faces))
    }

    /// `strips` with the filling, behind a touch, no deeper than half the way from the wall to
    /// the nearest other face of the body, as far as the least depth allows: so it stays within the
    /// material of a tube's wall, whatever is on the wall's other side. The way is a proved lower bound, read once over the
    /// deepest the filling may run. Where it is too short for the least depth the filling keeps
    /// that, and what the union did says whether a face is in its way.
    fn kept_clear(
        &self,
        floors: &mut Floors<'_>,
        strips: [Strip; 2],
        reach: &Reach,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<[Strip; 2], BetweenError> {
        let body = floors.body();
        let [Some(behind_a), Some(behind_b)] = strips.each_ref().map(Strip::behind) else {
            return Ok(strips);
        };
        let zone = body.resolution().zone().mm();
        // as high and as low as the filling reaches, and the faces that end it: it runs up to
        // those and never into them, and a rim's rounding stands past it
        let heights = [reach.lower.over()[0], reach.upper.over()[1]];
        let ends = |f: FaceId| {
            [&reach.lower, &reach.upper]
                .iter()
                .any(|l| l.on.contains(&f) || l.drawn_in.contains(&f))
        };
        // the filling ends on a level plane at or past its ends, it never runs into one
        let before = budget.used();
        let mut others: Vec<FaceId> = Vec::new();
        let faces = Work {
            budget: &mut *budget,
            stop: cx.stop,
        }
        .faces(body)?;
        for f in faces.into_iter().filter_map(|f| body.face(f)) {
            if self.sides.iter().any(|s| s.binary_search(&f.id()).is_ok()) || ends(f.id()) {
                continue;
            }
            let start = f.uses().next().map(|u| u.edge().start().point());
            let past = start.is_some_and(|p| {
                let h = self.seat.height(p);
                h <= heights[0] + zone || h >= heights[1] - zone
            });
            let mut work = Work {
                budget: &mut *budget,
                stop: cx.stop,
            };
            if !(past && floors.level(f.id(), &mut work)?.is_some()) {
                others.push(f.id());
            }
        }
        cx.scratch
            .note_charged(budget.used().saturating_sub(before));
        if others.is_empty() {
            return Ok(strips);
        }
        let [strip_a, strip_b] = strips;
        let mut kept = |strip: Strip, behind: wall::Behind, face: FaceId| {
            let made = prism(&self.seat, behind.outline, heights, budget, cx)?;
            let of_wall = made.faces.walls.first().and_then(|w| w.first());
            let of_wall = *of_wall.ok_or(BetweenError::Definition)?;
            let aim = Aim::Bound {
                allowance: 2.0 * behind.depth,
                width: LEAST_ZONES * zone,
            };
            let before = budget.used();
            let near = faces_contact(&made.body, &[of_wall], body, &others, aim, budget, cx.stop);
            cx.scratch
                .note_charged(budget.used().saturating_sub(before));
            let gap = match near {
                Ok(near) => near.gap,
                // as near as the numbers tell: the bracket stands
                Err(ContactError::Short {
                    reached,
                    why: Short::Precision,
                }) => reached.gap,
                Err(e) => return Err(BetweenError::clearance(&e, face)),
            };
            Ok(strip.no_deeper(gap.lower() / 2.0))
        };
        let [face_a, face_b] = self.walls.each_ref().map(Wall::first);
        Ok([
            kept(strip_a, behind_a, face_a)?,
            kept(strip_b, behind_b, face_b)?,
        ])
    }
}

/// The part of each wall between its contacts with the balls in front and behind, for walls
/// that stand apart.
fn strips([a, b]: [Shape; 2], apart: f64, balls: &[Ball; 2]) -> [Strip; 2] {
    let [[front_a, front_b], [behind_a, behind_b]] = balls.map(|ball| ball.feet);
    [
        Strip {
            centre: Point2::new(0.0, 0.0),
            shape: a,
            contacts: [front_a, behind_a],
            toward: 1.0,
            through: None,
        },
        Strip {
            centre: Point2::new(apart, 0.0),
            shape: b,
            contacts: [front_b, behind_b],
            toward: -1.0,
            through: None,
        },
    ]
}

/// `body` united with `filling`.
fn united(
    body: &Brep,
    filling: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, BetweenError> {
    metered(
        budget,
        cx,
        |cx| boolean(body, filling, BooleanOp::Union, cx),
        |d| d.report.work,
    )
}

/// The edges a face of `a` and one of `b` share, ascending.
fn shared_edges(body: &Brep, a: &[FaceId], b: &[FaceId]) -> Vec<EdgeId> {
    let shared: BTreeSet<EdgeId> = a
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|x| b.binary_search(&x.face).is_ok()))
        .map(scx_brep::Edge::id)
        .collect();
    shared.into_iter().collect()
}

/// The balls in front and behind, or why they close no filling: where one is too small, with
/// the least radius in its place that leaves material between the two. Along the axes the walls
/// may stand nearer than in the section by `drift`.
fn balls(
    (pair, drift): (&Pair, f64),
    [front, behind]: [usize; 2],
    asks: &[BetweenAsk],
    zone: f64,
    work: &mut Work<'_>,
    cx: &Cx<'_>,
) -> Result<([Ball; 2], [Free; 2]), BetweenError> {
    if pair.nested() {
        return Err(BetweenError::NoBall);
    }
    let gap = pair.gap();
    // a flat wall that touches is none of what passes a touch ([`wall::through_touch`])
    let least = if pair.round() {
        -LEAST_ZONES
    } else {
        LEAST_ZONES
    };
    if gap < least * zone + drift {
        return Err(BetweenError::WallsCross);
    }
    let free = |ask: usize, ball: &Ball| Free::of(pair, ball, section(asks, ask), ask, cx);
    let apart = |f: (&Ball, &Free), b: (&Ball, &Free)| profile::apart(f, b) > LEAST_ZONES * zone;
    // what drawing the two free sides and telling them apart costs: two balls' arcs are told apart in
    // closed form, so a size refused for them is refused as that on any budget
    let once = if [front, behind]
        .iter()
        .all(|&i| section(asks, i) == Section::Circle)
    {
        0
    } else {
        profile::APART
    };
    work.pay(once)?;
    // the least radius for `ask`, the other round as asked; none where the budget ends before the
    // search does, which leaves the refusal as it is
    let mut fits = |ask: usize| -> Result<Option<Length>, BetweenError> {
        let mut spent = None;
        let at = |of: usize, r: f64| if of == ask { r } else { radius(asks, of) };
        let least = pair.least(zone / (64.0 * f64::EPSILON), |r| {
            if spent.is_some() {
                return true;
            }
            if let Err(e) = work.pay(once) {
                spent = Some(e);
                return true;
            }
            let (f, b) = (
                pair.ball(at(front, r), false),
                pair.ball(at(behind, r), true),
            );
            f.zip(b).is_some_and(|(f, b)| {
                let free = |ask: usize, ball: &Ball| free(ask, ball).ok();
                let frees = free(front, &f).zip(free(behind, &b));
                frees.is_some_and(|(on_f, on_b)| apart((&f, &on_f), (&b, &on_b)))
            })
        });
        match spent {
            None => Ok(least.map(Length::from_mm)),
            Some(BetweenError::Exhausted(_)) => Ok(None),
            Some(e) => Err(e),
        }
    };
    let mut ball = |ask: usize, behind: bool| {
        let r = radius(asks, ask);
        // the feet are placed within a few roundings of the radius
        if r * f64::EPSILON * 64.0 > zone {
            return Err(BetweenError::TooLarge { ask });
        }
        let Some(ball) = pair.ball(r, behind) else {
            return Err(BetweenError::TooSmall {
                ask,
                gap: Length::from_mm(gap),
                fits: fits(ask)?,
            });
        };
        let free = free(ask, &ball)?;
        // a round that bows less than the zone between its feet is no cylinder there, and a
        // curve that does is not told from its chord
        if !free.bends(&ball, zone) {
            return Err(match free {
                Free::Curve(_) if ball.bow() > zone => BetweenError::Section { ask },
                _ => BetweenError::TooLarge { ask },
            });
        }
        Ok((ball, free))
    };
    let ((f, on_f), (b, on_b)) = (ball(front, false)?, ball(behind, true)?);
    if !apart((&f, &on_f), (&b, &on_b)) {
        let ask = if b.radius < f.radius { behind } else { front };
        return Err(BetweenError::RollsThrough {
            asks: [front, behind],
            ask,
            fits: fits(ask)?,
        });
    }
    // two large balls meet again beyond the smaller wall, whatever the sections between
    let mut feet = f.feet.iter().zip(&b.feet);
    if feet.any(|(p, q)| (*p - *q).length() <= LEAST_ZONES * zone) {
        let ask = if b.radius > f.radius { behind } else { front };
        return Err(BetweenError::TooLarge { ask });
    }
    Ok(([f, b], [on_f, on_b]))
}

/// The filling as a body of its own.
struct Filling {
    body: Brep,
    /// The rounds in front and behind.
    rounds: [FaceId; 2],
    /// Its other walls: along the two walls it fills between, and where it passes a touch.
    walls: Vec<FaceId>,
    /// Its lower end and its upper one.
    ends: [FaceId; 2],
}

/// The place of the round behind in the order of a filling's outline.
const BEHIND: usize = 0;

/// The region `outline` closes in the seat's plane, extruded over `heights`.
fn prism(
    seat: &Seat,
    outline: Vec<Segment>,
    heights: [f64; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made<ExtrudeFaces>, BetweenError> {
    let region = Region::new(outline, Vec::new(), cx.doc.resolution())
        .map_err(|e| BetweenError::make(e.into()))?;
    let frame = Frame::new(seat.origin, seat.z, seat.x).ok_or(BetweenError::Definition)?;
    let span = Span::new(Length::from_mm(heights[0]), Length::from_mm(heights[1]));
    cx.metered(budget, |cx| extrude(&region, &frame, span, cx))
        .map_err(BetweenError::make)
}

/// The filling: its section between the two rounds and the two walls, extruded over `reach`,
/// past an end that is not square to the axes and cut there.
fn filling(
    seat: &Seat,
    strips: &[Strip; 2],
    (balls, frees): (&[Ball; 2], &[Free; 2]),
    (reach, ground): (&Reach, &Ground),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filling, BetweenError> {
    let ([front, back], [front_free, back_free]) = (balls, frees);
    let [fa, fb] = front.feet;
    // an end that is not square is judged along lines and arcs alone
    let curved = frees.iter().any(|f| matches!(f, Free::Curve(_)));
    let mut lids = [&reach.lower, &reach.upper]
        .into_iter()
        .filter_map(|l| l.lid.as_ref());
    if let Some(lid) = lids.next().filter(|_| curved) {
        return Err(lid.refused());
    }
    // counter-clockwise: behind from A to B, up B's wall, in front back to A, down A's wall
    let [strip_a, strip_b] = strips;
    let mut outline = vec![back_free.segment(back, back.feet)];
    outline.extend(strip_b.outline());
    let in_front = outline.len();
    outline.push(front_free.segment(front, [fb, fa]));
    outline.extend(strip_a.outline());
    let past = |level: &Level| match &level.lid {
        None => Ok::<_, BetweenError>((level.height, None)),
        Some(lid) => {
            let past = lid.past(ground, level.upper).ok_or_else(|| lid.refused())?;
            Ok((past.to, past.other))
        }
    };
    let ((from, under), (to, over)) = (past(&reach.lower)?, past(&reach.upper)?);
    let made = prism(seat, outline, [from, to], budget, cx)?;
    let mut walls = made.faces.walls.first().cloned().unwrap_or_default();
    if walls.len() <= in_front {
        return Err(BetweenError::Definition);
    }
    // the later one first, so the other keeps its place
    let in_front = walls.remove(in_front);
    let behind = walls.remove(BEHIND);
    let rounds = [(in_front, front, front_free), (behind, back, back_free)];
    let arcs = rounds.iter().filter(|r| matches!(r.2, Free::Arc));
    let arcs: Vec<(FaceId, f64)> = arcs.map(|(f, ball, _)| (*f, ball.radius)).collect();
    let mut body = made.body;
    if !arcs.is_empty() {
        body = restated(body, &arcs, cx)?;
    }
    for (f, _, free) in rounds {
        if let Free::Curve(bow) = free {
            body = profile::bent(body, (f, bow), (seat, [from, to]), budget, cx)?;
        }
    }
    let mut made = Filling {
        body,
        rounds: [in_front, behind],
        walls,
        ends: [made.faces.start, made.faces.end],
    };
    let [lower, upper] = [&reach.lower, &reach.upper].map(|l| l.height);
    let inside = seat.at(ground.middle, (lower + upper) / 2.0);
    for (level, other, far) in [(&reach.lower, under, to), (&reach.upper, over, from)] {
        if let Some(lid) = &level.lid {
            // a quadric's other root cuts the filling too where it comes past its far end
            let parted = other.filter(|(h, _)| if level.upper { *h > far } else { *h < far });
            let cut = Cut {
                lid,
                upper: level.upper,
                to: if level.upper { to } else { from },
                parted: match parted {
                    None => None,
                    Some((_, at)) => Some(at.ok_or_else(|| lid.refused())?),
                },
            };
            made = cut.made(&made, seat, ground, inside, budget, cx)?;
        }
    }
    Ok(made)
}

/// `body` with each of `rounds` on a cylinder of the radius named with it: an arc's is read back
/// from its ends, and each round takes the ball's own.
fn restated(body: Brep, rounds: &[(FaceId, f64)], cx: &Cx<'_>) -> Result<Brep, BetweenError> {
    let mut draft = body.into_draft();
    for &(f, radius) in rounds {
        let restated = draft.edit_face(f, |rec| {
            let Surface::Cylinder(c) = &rec.surface else {
                return None;
            };
            let radius = Length::from_mm(radius);
            rec.surface = Surface::Cylinder(Cylinder::new(*c.frame(), radius, c.sense()).ok()?);
            Some(())
        });
        restated.flatten().ok_or(BetweenError::Definition)?;
    }
    let (body, _) = draft.finish(cx.doc).map_err(|_| BetweenError::Definition)?;
    Ok(body)
}

/// A filling's end cut by a lid.
struct Cut<'a> {
    lid: &'a Lid,
    upper: bool,
    /// The height the filling is made to, past the lid.
    to: f64,
    /// Where the surface crosses the filling again farther in: a height between, past which
    /// alone it cuts.
    parted: Option<f64>,
}

impl Cut<'_> {
    /// `filling` cut, keeping what `inside` lies in.
    fn made(
        &self,
        filling: &Filling,
        seat: &Seat,
        ground: &Ground,
        inside: Point3,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Filling, BetweenError> {
        let by = Tool::Surface(&self.lid.by);
        let union = |e| BetweenError::Union(Box::new(e));
        let front = self.lid.filling_in_front(self.upper);
        let body = match self.parted {
            None => {
                let sides = metered(
                    budget,
                    cx,
                    |cx| split(&filling.body, &by, cx),
                    |s| s.done.report.work,
                )?;
                sides.all_on_a_side().map_err(union)?;
                let kept = if front { &sides.front } else { &sides.back };
                let lump = match kept.as_slice() {
                    [one] => *one,
                    several => {
                        let proofs = cx.settings.proofs;
                        let body = &sides.done.body;
                        match classify_point_under(body, inside, proofs, budget, cx.stop) {
                            Ok(PointClass::In(lump)) if several.contains(&lump) => lump,
                            Err(e) if e.kind() == ErrorKind::Cancelled => {
                                return Err(BetweenError::Stopped);
                            }
                            Err(e) if e.kind() == ErrorKind::Exhausted => {
                                return Err(BetweenError::Exhausted(Exhausted {
                                    limit: budget.limit(),
                                }));
                            }
                            _ => return Err(self.lid.refused()),
                        }
                    }
                };
                let part = sides.done.body.part(&[lump], cx.doc);
                part.map_err(|_| self.lid.refused())?.0
            }
            Some(at) => {
                // what lies past the surface, in a block that starts between its two roots
                let slab = ground.slab(seat, [at, self.to], cx)?;
                let sides = metered(
                    budget,
                    cx,
                    |cx| split(&slab, &by, cx),
                    |s| s.done.report.work,
                )?;
                sides.all_on_a_side().map_err(union)?;
                let past = if front { &sides.back } else { &sides.front };
                let part = sides.done.body.part(past, cx.doc);
                let (past, _) = part.map_err(|_| self.lid.refused())?;
                let cut = |cx: &mut Cx<'_>| boolean(&filling.body, &past, BooleanOp::Subtract, cx);
                metered(budget, cx, cut, |d| d.report.work)?.body
            }
        };
        filling.cut(body, seat).ok_or_else(|| self.lid.refused())
    }
}

impl Filling {
    /// `body`, cut from this filling, with its faces named: its walls, the end cut and the other
    /// one. `None` where that is not what it has.
    fn cut(&self, body: Brep, seat: &Seat) -> Option<Self> {
        let of = |f: FaceId| self.body.face(f).map(scx_brep::Face::surface);
        let on = |f: FaceId| {
            let own = of(f)?;
            let mut all = body.faces().filter(|g| g.surface() == own);
            let one = all.next()?.id();
            all.next().is_none().then_some(one)
        };
        let [in_front, behind] = self.rounds;
        let rounds = [on(in_front)?, on(behind)?];
        let [in_front, _] = rounds;
        // two of them are on one surface, either side of a touch
        let along = |f: &scx_brep::Face<'_>| self.walls.iter().any(|&w| of(w) == Some(f.surface()));
        let walls: Vec<FaceId> = body.faces().filter(along).map(scx_brep::Face::id).collect();
        if walls.len() != self.walls.len() {
            return None;
        }
        let rest = |f: &FaceId| !walls.contains(f) && !rounds.contains(f);
        let ends: Vec<FaceId> = body.faces().map(scx_brep::Face::id).filter(rest).collect();
        let &[one, two] = ends.as_slice() else {
            return None;
        };
        // the two ends keep apart along each side of the filling, but one of them may be higher at
        // the one wall than the other is at the other wall: they are compared where the round in
        // front meets the second wall, its farthest point along x
        let height = |f: FaceId| {
            let edges = body.face(f)?.uses().map(scx_brep::Use::edge);
            let shared = edges.filter(|e| e.fins().any(|x| x.face == in_front));
            shared
                .flat_map(|e| [e.start().point(), e.end().point()])
                .max_by(|p, q| (*p - *q).dot(seat.x).total_cmp(&0.0))
                .map(|p| seat.height(p))
        };
        let ends = if height(one)? < height(two)? {
            [one, two]
        } else {
            [two, one]
        };
        Some(Self {
            body,
            rounds,
            walls,
            ends,
        })
    }
}

/// `f`, a Boolean, on what `budget` has left, charging it the `work` it reports: that is on a
/// budget of its own, which the scratch does not carry.
fn metered<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, BooleanError>,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, BetweenError> {
    let before = budget.used();
    let done = cx.metered(budget, f).map_err(|e| match e {
        BooleanError::Exhausted { limit } => BetweenError::Exhausted(Exhausted { limit }),
        BooleanError::Cancelled => BetweenError::Stopped,
        e => BetweenError::Union(Box::new(e)),
    })?;
    let noted = budget.used().saturating_sub(before);
    let extra = work(&done).saturating_sub(noted);
    cx.scratch.note_charged(extra);
    budget.record(extra);
    if budget.used() > budget.limit() {
        return Err(BetweenError::Exhausted(Exhausted {
            limit: budget.limit(),
        }));
    }
    Ok(done)
}

/// The faces of a filling, as they are looked for in the united body ([`placed`]).
struct Placing<'a> {
    /// Its face on the lower plane, and those on the upper one.
    start: FaceId,
    ends: &'a [FaceId],
    /// Its faces on the two sides' walls.
    walls: &'a [FaceId],
    /// Its rounds.
    rounds: &'a [FaceId],
}

/// The faces of the result that faces of the filling are, or are part of: all of them, and those of
/// each face of the filling.
struct OfFilling {
    all: BTreeSet<FaceId>,
    of: BTreeMap<FaceId, BTreeSet<FaceId>>,
}

impl OfFilling {
    /// Read once from `changes`, a unit for each entry and each origin of it, before they are read.
    fn read(changes: &Changes, work: &mut Work<'_>) -> Result<Self, BetweenError> {
        let faces = &changes.faces;
        let mut out = Self {
            all: BTreeSet::new(),
            of: BTreeMap::new(),
        };
        let mut from = |f: FaceId, origins: &[Origin]| {
            for o in origins {
                let Origin::Operand(op, of) = *o else {
                    continue;
                };
                if op.raw() != 1 {
                    continue;
                }
                out.all.insert(f);
                if let Entity::Face(g) = of {
                    out.of.entry(g).or_default().insert(f);
                }
            }
        };
        for (f, origins) in &faces.created {
            let origins = origins.as_slice();
            work.pay(1 + origins.len() as u64)?;
            from(*f, origins);
        }
        for m in &faces.merged {
            work.pay(1 + m.taken.len() as u64)?;
            from(m.survivor, &m.taken);
        }
        Ok(out)
    }

    /// The faces the face `f` of the filling is, or is part of.
    fn of(&self, f: FaceId) -> impl ExactSizeIterator<Item = FaceId> + '_ {
        static NONE: BTreeSet<FaceId> = BTreeSet::new();
        self.of.get(&f).unwrap_or(&NONE).iter().copied()
    }

    /// The one face the face `f` of the filling is.
    fn only(&self, f: FaceId) -> Result<FaceId, BetweenError> {
        let mut of = self.of(f);
        match (of.next(), of.next()) {
            (Some(face), None) => Ok(face),
            _ => Err(BetweenError::NotPlaced),
        }
    }
}

/// What a body holds that bounds none of its faces.
struct Loose {
    wires: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
}

impl Loose {
    fn of(body: &Brep, work: &mut Work<'_>) -> Result<Self, BetweenError> {
        let mut out = Self {
            wires: BTreeSet::new(),
            vertices: BTreeSet::new(),
        };
        work.pay(body.shell_slots() as u64)?;
        for shell in body.shells() {
            let (wires, lone) = (shell.wires(), shell.lone_vertices());
            work.pay((wires.len() + lone.len()) as u64)?;
            out.wires.extend(wires.map(scx_brep::Edge::id));
            out.vertices.extend(lone.map(scx_brep::Vertex::id));
        }
        Ok(out)
    }
}

/// `changes` of the union of `body` with a filling, which made `after`: the filling's faces, edges
/// and corners stand for nothing of the body. A union writes the wires and lone vertices it leaves
/// anew, so each names the one it was, and that one is gone.
fn of_the_body(
    changes: Changes,
    [body, after]: [&Brep; 2],
    work: &mut Work<'_>,
) -> Result<Changes, BetweenError> {
    let loose = Loose::of(body, work)?;
    let mut out = changes.map_operand_origins_by(
        |op, entity, pay| {
            let was = match entity {
                _ if op.raw() == 1 => Origin::Free,
                Entity::Edge(e) if loose.wires.contains(&e) => Origin::Edge(e),
                Entity::Vertex(v) if loose.vertices.contains(&v) => Origin::Vertex(v),
                _ => return Ok(Vec::new()),
            };
            pay(1)?;
            Ok(vec![was])
        },
        |n| work.pay(n as u64),
    )?;
    if loose.wires.is_empty() && loose.vertices.is_empty() {
        return Ok(out);
    }
    let gone = out.edges.removed.len() + out.vertices.removed.len();
    work.pay((gone + 3 * loose.wires.len() + loose.vertices.len()) as u64)?;
    // a wire's end that is on a face too is still there
    let ends = loose.wires.iter().filter_map(|&e| body.edge(e));
    let ends = ends.flat_map(|e| [e.start().id(), e.end().id()]);
    let vertices = loose.vertices.iter().copied().chain(ends);
    let removed = &mut out.vertices.removed;
    removed.extend(vertices.filter(|&v| after.vertex(v).is_none()));
    removed.sort_unstable();
    removed.dedup();
    let removed = &mut out.edges.removed;
    let wires = loose.wires.iter().copied();
    removed.extend(wires.filter(|&e| after.edge(e).is_none()));
    removed.sort_unstable();
    removed.dedup();
    Ok(out)
}

/// `first` and then `next`, which made `after`, as one edit.
fn then(
    first: Changes,
    next: Changes,
    after: &Brep,
    work: &mut Work<'_>,
) -> Result<Changes, BetweenError> {
    first.then_by(next, after, |o| o, |n| work.pay(n as u64))
}

/// The faces of `body` the filling reached ([`is_touched`]), each with what is kept of it `after` it.
fn touched(
    [body, after]: [&Brep; 2],
    changes: &Changes,
    filling: &BTreeSet<FaceId>,
    work: &mut Work<'_>,
) -> Result<BTreeMap<FaceId, Vec<FaceId>>, BetweenError> {
    let kept = changes.faces.kept_index(|n| work.pay(n as u64))?;
    let faces = &changes.faces;
    let changed = (faces.replaced.iter())
        .map(|(f, _)| *f)
        .chain(faces.removed.iter().copied())
        .chain(faces.split.iter().map(|s| s.from))
        .chain(faces.merged.iter().flat_map(|m| m.absorbed.iter().copied()))
        .chain(faces.merged.iter().map(|m| m.survivor))
        .chain(faces.coincident.iter().map(|c| c.onto));
    let changed: BTreeSet<FaceId> = changed.collect();
    let mut out = BTreeMap::new();
    for f in changed {
        work.pay(1)?;
        let kept: Vec<FaceId> = kept.of(f).collect();
        if body.face(f).is_some() && is_touched(&kept, after, changes, filling, work)? {
            out.insert(f, kept);
        }
    }
    Ok(out)
}

/// The rounds' faces in the united body, in the filling's order, once the union is seen to have
/// put the filling in the gap and nothing else (module docs, "What is in the way"). `lies_at`
/// tells whether a face lies at an end of the filling, facing as that end's surface does.
fn placed(
    [body, after]: [&Brep; 2],
    changes: &Changes,
    filling: &Placing<'_>,
    sides: &[Vec<FaceId>; 2],
    (seat, lies_at): (&Seat, impl Fn(FaceId, &Level) -> bool),
    reach: &Reach,
    work: &mut Work<'_>,
) -> Result<Vec<FaceId>, BetweenError> {
    let from = OfFilling::read(changes, work)?;
    let filling_faces = &from.all;
    let touched = touched([body, after], changes, filling_faces, work)?;
    let zone = body.resolution().zone().mm();
    let ends = filling.ends.iter().map(|&end| (&reach.upper, end));
    for (level, end) in std::iter::once((&reach.lower, filling.start)).chain(ends) {
        if level.end == End::Floor && from.of(end).len() > 0 {
            let face = touched.keys().copied().find(|&f| lies_at(f, level));
            return Err(
                face.map_or(BetweenError::NotPlaced, |face| BetweenError::NoFloor {
                    face,
                }),
            );
        }
    }
    for (&face, kept) in &touched {
        if sides.iter().any(|s| s.binary_search(&face).is_ok()) {
            continue;
        }
        // on a ball, a cone or a cylinder that is one surface at both ends, or at an end and
        // elsewhere: where the filling meets the face tells which
        let mut lids = [&reach.lower, &reach.upper]
            .into_iter()
            .filter(|l| l.lid.is_some() && lies_at(face, l))
            .filter_map(|l| l.lid.as_ref())
            .peekable();
        let mut at_end = lids.peek().is_some() && {
            let lids: Vec<&Lid> = lids.collect();
            let met = met_points([body, after], face, kept, filling_faces, work)?;
            met.into_iter()
                .all(|p| lids.iter().any(|l| l.has(seat, &[p])))
        };
        for level in [&reach.lower, &reach.upper] {
            // a face that draws in from a wall's rim is met along that rim alone
            at_end = at_end
                || level.lid.is_none() && lies_at(face, level)
                || level.drawn_in.contains(&face)
                    && met_at(after, kept, filling_faces, (seat, level.height, zone), work)?;
        }
        if !at_end {
            return Err(BetweenError::InTheWay { face });
        }
    }
    if filling.walls.iter().any(|&wall| from.of(wall).len() > 0) {
        return Err(BetweenError::NotPlaced);
    }
    filling.rounds.iter().map(|&f| from.only(f)).collect()
}

/// Whether the filling reached a face of the body asked, by what is `kept` of it in `after` and the
/// union's `changes` to that: it swallowed the face, lies flush with it, or cut it along a new edge. A face the
/// union changed otherwise is one it only tidied: a wall that is no longer a whole ring loses
/// its seam, and the edges on either side of the seam become one; and where one solid is made
/// of two, their faces and edges are made anew, each naming the one it was.
fn is_touched(
    kept: &[FaceId],
    after: &Brep,
    changes: &Changes,
    filling: &BTreeSet<FaceId>,
    work: &mut Work<'_>,
) -> Result<bool, BetweenError> {
    if kept.is_empty() || kept.iter().any(|f| filling.contains(f)) {
        return Ok(true);
    }
    // an edge that is no piece of one the body had
    let new = |e: &scx_brep::Edge<'_>| {
        let part = |o: &Origin| matches!(o, Origin::Edge(_));
        let origins = changes.edges.origins(e.id());
        origins.is_some_and(|os| !os.iter().any(part))
    };
    for f in kept.iter().filter_map(|&f| after.face(f)) {
        for e in f.uses().map(scx_brep::Use::edge) {
            work.pay(1)?;
            if new(&e) && e.fins().any(|x| filling.contains(&x.face)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Points where the filling met the face `was` of `body`, each with how near it is known: on every
/// edge that what is `kept` of it in `after` shares with a face of the filling, or of the face
/// itself where nothing is kept. None where the two are one face, which lies along the end that
/// made it so.
fn met_points(
    [body, after]: [&Brep; 2],
    was: FaceId,
    kept: &[FaceId],
    filling: &BTreeSet<FaceId>,
    work: &mut Work<'_>,
) -> Result<Vec<(Point3, f64)>, BetweenError> {
    let point = |of: &Brep, e: scx_brep::Edge<'_>| {
        let known = scx_brep::need::reach(e.accuracy(), of.resolution());
        let at = match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => e.start().point(),
        };
        (at, known)
    };
    if kept.is_empty() {
        wall::outlines_paid(body, &[was], work.budget, work.stop)?;
        let uses = body.face(was).into_iter().flat_map(scx_brep::Face::uses);
        return Ok(uses.map(|u| point(body, u.edge())).collect());
    }
    wall::outlines_paid(after, kept, work.budget, work.stop)?;
    let kept = kept.iter().filter(|f| !filling.contains(f));
    Ok(kept
        .filter_map(|&f| after.face(f))
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().any(|x| filling.contains(&x.face)))
        .map(|e| point(after, e))
        .collect())
}

/// Whether every edge the faces `kept` of `after` share with a face of the filling lies within
/// `zone` of `height`, from end to end; and there is no face both are.
fn met_at(
    after: &Brep,
    kept: &[FaceId],
    filling: &BTreeSet<FaceId>,
    (seat, height, zone): (&Seat, f64, f64),
    work: &mut Work<'_>,
) -> Result<bool, BetweenError> {
    let near = |p: &Point3| (seat.height(*p) - height).abs() <= zone;
    for f in kept.iter().filter_map(|&f| after.face(f)) {
        if filling.contains(&f.id()) {
            return Ok(false);
        }
        for e in f.uses().map(scx_brep::Use::edge) {
            work.pay(1)?;
            if !e.fins().any(|x| filling.contains(&x.face)) {
                continue;
            }
            let on = match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let over = [interval.min(), interval.max()];
                    blocks::ends_along(curve, over, seat.z, work.budget, work.stop)?
                        .is_some_and(|ends| ends.iter().all(near))
                }
                EdgeShape::Collapsed => near(&e.start().point()),
            };
            if !on {
                return Ok(false);
            }
        }
    }
    Ok(!kept.is_empty())
}

/// The definition of `ball`'s round of a `section` between the faces of `a` and `b`, each with the
/// ball's contact on it: its spine the line of the ball's centre over `heights`, its rails the
/// contact lines. `open`: the ball is out of the material, as beside every boss wall.
fn definition(
    body: &Brep,
    seat: &Seat,
    (ball, section): (&Ball, Section),
    [a, b]: [(FaceId, Point2); 2],
    heights: [f64; 2],
    open: bool,
    cx: &Cx<'_>,
) -> Option<Blend> {
    let over = Extent1d::new(0.0, heights[1] - heights[0])?;
    let line = |p: Point2| {
        Line::new(seat.at(p, heights[0]), seat.z)
            .ok()
            .map(Curve::Line)
    };
    let support = |(face, foot): (FaceId, Point2)| {
        let surface = body.face(face)?.surface();
        let (front, _) = material(body, face)?;
        let side = if front == open {
            Side::Back
        } else {
            Side::Front
        };
        let rail = pcurve_of(&line(foot)?, surface, over, cx.doc.resolution()).ok()?;
        Some(Support::new(Arc::new(surface.clone()), side, rail))
    };
    Blend::new(
        [support(a)?, support(b)?],
        line(ball.centre)?,
        scx_surface::blend::Size::Constant(Length::from_mm(ball.radius)),
        section,
    )
    .ok()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::made;

    /// A prism of `n` sides.
    fn prism(n: u32) -> Brep {
        let doc = Document::default();
        let at = |i: u32| {
            let turn = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(
                50.0 * scx_num::fmath::cos(turn),
                50.0 * scx_num::fmath::sin(turn),
            )
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// Every pair of the faces of an 80-sided prism, 3321 gaps, each asked a second time with
    /// its sides changed about.
    fn many(body: &Brep) -> (usize, Vec<BetweenAsk>) {
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let pairs: Vec<[FaceId; 2]> = faces
            .iter()
            .enumerate()
            .flat_map(|(i, &a)| faces[i + 1..].iter().map(move |&b| [b, a]))
            .collect();
        let ask = |[a, b]: [FaceId; 2]| BetweenAsk {
            sides: [vec![a], vec![b]],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
            near: None,
        };
        let again = pairs.iter().map(|&[a, b]| ask([b, a]));
        let asks = pairs.iter().map(|&p| ask(p)).chain(again).collect();
        (pairs.len(), asks)
    }

    /// Asks for one gap are found together in either order of its sides; gaps stay in the order
    /// they are first asked, with their sides as first named.
    #[test]
    fn thousands_of_gaps_keep_the_order_they_are_asked_in() {
        let body = prism(80);
        let (n, asks) = many(&body);
        assert_eq!(n, 82 * 81 / 2);
        let gaps = gaps(&body, &asks, &Stop::new()).unwrap();
        assert_eq!(gaps.len(), n);
        for (i, gap) in gaps.iter().enumerate() {
            assert_eq!(gap.sides, asks[i].sides, "{i}");
            let asked = gap.asks.iter().map(|a| (a.ask, a.near, a.turned));
            let want = [(i, None, false), (n + i, None, true)];
            assert!(asked.eq(want), "{i}: {:?}", gap.asks);
        }
    }

    /// A stop set before the asks are read ends it before the first, one set while they are read
    /// before the next.
    #[test]
    fn a_stop_ends_the_reading_of_the_asks() {
        let body = prism(80);
        let (_, asks) = many(&body);
        for stop_at in [0, 1, 1000] {
            let (stop, mut read) = (Stop::new(), 0);
            if stop_at == 0 {
                stop.set();
            }
            let asked = asks.iter().inspect(|_| {
                read += 1;
                if read == stop_at {
                    stop.set();
                }
            });
            let e = gaps(&body, asked, &stop).err();
            assert_eq!(e, Some(BetweenError::Stopped));
            assert_eq!(read, stop_at);
        }
    }
}
