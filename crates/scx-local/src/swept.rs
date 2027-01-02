// Written for solidcorex. Apache-2.0.
//! Flat faces moved through, or onto, other faces of their body (SolidCraft's
//! `kernel-solidcore/src/swept_face.rs`, #36456).
//!
//! The replacement moves a face and extends or trims the faces beside it to meet it. It looks at
//! no other face: a pocket's floor moved out through the underside would leave a pocket that
//! hangs below the block, and a floor moved past a bore the whole bore inside the pocket. What
//! such a move means is the body less the space the face sweeps where it moves into the
//! material, or with that space where it moves out, and a Boolean with the swept space trims
//! it against every face.
//!
//! **The space.** The face's own region extruded along its normal, each side then put on the
//! surface of the face beside it there and the far cap on the moved plane
//! ([`replace_step`]): the floor between drafted walls, or one that turns, sweeps no straight
//! prism. A side beside a face that holds the normal is that face already. A side beside a
//! round the plane was tangent to stays straight: the moved plane steps clear of the round
//! ([`beside_round`]).
//!
//! **Several faces.** Each moved face sweeps its own space, and a point of the result is in the
//! material where the body's own material (1 or 0), plus the added spaces that hold the point,
//! less the cut ones, is at least one: every moved face then stands at its target, whatever the
//! order of the picks. An added and a cut space that overlap outside the body leave air there
//! (a slab grown under a pocket whose floor goes down through it), so the slab is added first;
//! one that overlaps inside the body leaves material (a boss's top raised to where a plate's
//! underside was, the underside raised farther), so the cut is made first ([`order`]). An
//! overlap partly in the body, or a third space on it, is refused
//! ([`MoveRefusal::SweepsOverlap`]). A moved plane passes another only where it ends on the other
//! side of it somewhere over the face; two that have no height over each other, only where
//! their spaces share a solid ([`passes`]).
//!
//! **The end of a hole.** The space has a gap where the face has a hole, or a boss stands on it.
//! Past the hole's floor the gap goes on, and the material under the floor would stand in it as a
//! step over the moved face; past a boss's top it would be a pit. A move that leaves either is
//! refused ([`MoveRefusal::PassesEnd`], row PF8465): the space made without the gap is the cure.
//! So is one past the foot of a wall at the face's outer outline, a shelf or a notch in the part's
//! side, whose foot would stand the same way. Not so a boss sunk into what it stands on, or on
//! through it: where one face has the foot of all the walls as a hole in it ([`stands_in`]), the
//! pocket the space cuts is the move, as long as no other space of the move comes to that foot.
//! Nor what stands on such a wall, its foot all round it a hole in the wall ([`stands_on`]): the wall
//! goes on past it, so the space ends there on the boss's own foot, which stays whole over the
//! moved face. A bevel runs in under a post so (row PF8580). That holds only while the wall is as it
//! was: where the space of another face moved with it comes to the wall, such a foot is refused too
//! ([`keeps_clear`]). So is a foot that is a round's where the moved plane crosses the round's rail,
//! or is not proved to miss it ([`crosses`], [`is_rail`]): the round is tangent to the wall, and left
//! whole it would thin to nothing along that rail (the pin's `RoundPastEdge`, solidcore #38892). The
//! moved plane would have to cut the round, which is not built.
//! An added space is not asked at the outline: its side stands there by right where it closes the
//! mouth of a bore in the wall beside it, or rises past the wall as a step the other way about.
//!
//! **A wall passed whole.** A flat wall beside the face may end before the face does: a block's
//! underside goes in past the underside of a rib along its side, or the rib's goes out past the
//! block's. The replacement would turn the wall between them inside out, so where every far edge of
//! such a wall lies on the way, and the face behind it is level with the moved one
//! ([`walls_passed`]), the space is the move (row PF11257). Where that face crosses the way, as at the
//! side a front wall goes past, the moved face would end on it instead: that is no swept space. What stands
//! past the wall's end is a face nobody picked, and stays (ruling D129): the side of a cut that
//! uncovers it may stand where it is bounded by the wall's own far edge ([`far_edges`]), as over the
//! foot of a boss. Not over the roof of a notch that ends on a bevel along the moved face
//! ([`ends_beside`]): what stands there is the tip of the part the face cuts back, and the move is refused.
//! Nor along the roof or the floor of a pocket that folds beside the wall ([`folds_on`]).
//!
//! **An edge in line with a wall's.** Where the face has come to an edge along which something goes out through a
//! wall, it borders on that along the wall's own line. A block's underside does so that has come to where a leaning bar
//! goes out through the block's side: moved on, it would run out along the bar and take a wedge of it (row PF11966).
//! A bevel along the moved face borders on it along the line of a notch's floor just so, and is a face beside it like
//! any other, to be trimmed (row PF12230). Where nothing overhangs the wall beyond that edge, it is that one: the
//! floor ends at the notch's own walls, or runs on behind the bevel in a slot with upright walls. Where something does,
//! a bar's far side and the undercut wall of such a slot leave the same faces, and the move is refused by name
//! ([`runs_out`]).
//!
//! **A mouth in a wall beside the face.** A bore through a pocket's wall changes nothing of its own
//! where the floor is raised past it: the space ends on the wall, and closes the bore there. But the
//! wall is then two faces, what is left of it over the floor and the bore's end, which looks the
//! other way, and the replacement keeps one with the mouth outside its outline (row PF8491). So
//! where a wall beside the face has a loop on the way ([`passes_mouth`]) and a side of the space
//! stands in the Boolean's body, the sweep is the move. Where a boss with a pin through it is cut
//! below the pin, what stands is the pin's two ends, and the move is refused.
//!
//! **Landing.** A parallel face less than the zone past the new plane is landed on: the web
//! between is no wall at the resolution. The two heights are compared as they are, their
//! rounding enclosed: only a gap surely above nothing and under the zone over all of the space
//! is a web, and a space with any other ends where it was asked. Whether a gap may stand at all is
//! read at the reach at which the Boolean and the full check call two faces one place, the zone and
//! the rounding of the coordinates (PF7544, [`least_gap`]): the Boolean closes and names one within
//! it, and one past it is a wall. A step between two faces that face one way is no gap, and stands
//! from the zone on. One that the Boolean's reach takes all the same is not given away: the move is refused by name
//! ([`MoveRefusal::StepLost`], [`steps`]). The web is a
//! [`WarningKind::FeatureRemoved`] and on the body's record with its area and thickness.
//!
//! **When.** A face not beside a moved one must reach into the slab between the plane and where
//! it goes, past the zone or as a parallel face landed on, and into the space's box; without
//! one the replacement is all that is made. With one, the Boolean decides: where it changes none of those faces
//! and takes no other away, nothing was passed, and the replacement makes the move as ever. A wall taken away of
//! which less than the resolution is left counts, the faces passed changed or not: a top tilted until the far
//! wall of its boss has no height left ends on that wall's foot, and the plate keeps its outline (row PF13027).
//! One that keeps the resolution stays, and is the replacement's. SolidCraft compares the two bodies' volumes
//! instead, and refuses the moves whose space is no straight prism; the truth of those is
//! the same Boolean, so they build here.
//!
//! A closed shell apart from the moved faces (a hollow, a loose lump) counts as any other face
//! ([`moved_through`]), so a move past one is the Boolean's. The moves of this crate do not count
//! it ([`Apart::Left`]): they end by taking out and putting back what they passed of it
//! ([`crate::engulfed`]). Where another face is passed too, the Boolean with the swept space cuts
//! a hollow, and what lies in it, with the rest.
//!
//! A lump loose in the air outside, with no moved face on it or in it, shares nothing with a face
//! that takes material away: a boss pushed back through its block and on into a box standing over it
//! leaves the box whole. So a cut space is taken without such lumps, for every caller
//! ([`off_loose_lumps`]). One that an added space reaches is joined.
//!
//! perf: a move past a face whose box only comes near pays the space and one Boolean before the
//! replacement.
//!
//! **Faces beside one another.** Each sweeps its space on the body the faces before it moved in
//! ([`turns`]), so two of them make the corner between them once, and the spaces count as those of
//! any others do. Whether they pass a third face is read from the spaces, before the move is made
//! ([`in_turn`]).
//!
//! The move is not taken here where the space is not made: a curved face, a moved plane that is
//! not wholly to one side of where it was, an outline or side of a kind the makers do not take.
//! The replacement then makes it and is asked whether its faces cross; one whose faces do is
//! refused ([`crate::motion`]).
//!
//! perf: flat faces moved together that are beside one another pay their spaces, and one
//! replacement less than there are faces, before the move itself.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, Convexity, Tangency, convex_mid, proof_reads, tangent_all_along, tangent_sampled,
};
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Removal, Removed, StepBudget, Warning, WarningKind};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, EntityChanges, Face, FaceId, Loop, Origin, Use, Vertex,
    VertexId,
};
use scx_curve::{CurveError, HeightReach};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::tol::{coincidence_reach_3d, rounding_along};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Region;
use scx_surface::{Plane, Surface};

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::plane_loops;
use crate::motion::{Beside, MoveRefusal, beside_round};
use crate::replace::{loops_hold, replace_step};
use crate::runs_on::Meter;
use crate::wedge::tool_faces_as;
pub use steps::{Steps, least_step};

/// The least cosine between a plane and where it moves for heights over it to be read.
const SQUARE: f64 = 1e-9;

/// The least cosine between two moved planes for one to be read as a height over the other.
const STEEP: f64 = 1e-3;

/// The angle, rad, under which two faces read as tangent have no inside corner between them.
const SMOOTH: f64 = 1e-3;

/// How finely an edge's heights over a plane are read, as a part of the zone they are held to.
const READ: f64 = 1e-3;

/// How finely the heights of a wall's outline are read, as a part of the zone, to tell whether less than
/// that is left of it.
const FINE: f64 = 1e-6;

/// More than the rounding of a sine read from two unit normals.
const ROUNDED: f64 = 1e-14;

/// The space a face sweeps.
struct Space {
    body: Brep,
    /// The face of the part each of the space's faces lies on or stands for.
    lies: BTreeMap<FaceId, FaceId>,
    /// Whether the face moves out of the material: the space is added.
    add: bool,
    /// Where it ends on a face less than the zone past the new plane: how it closes the web
    /// between, its area at most, and its thickness at most (mm² and mm).
    web: Option<(Removal, f64, f64)>,
    /// Its sides on faces that run the way it goes: the walls of a hole in the face or of a boss on
    /// it, and where it cuts those its outline ends on. Such a face is all the wall there is, so
    /// nothing of these sides may stand in the result (module docs), but for `foot`.
    gaps: BTreeSet<FaceId>,
    /// Where it adds, its other sides on walls that run the way it goes, those the moved face's
    /// outline ends on. One stands where the wall is open: over the mouth of a bore in it.
    fills: BTreeSet<FaceId>,
    /// For each of `gaps` at its outline, the edges of the inner loops of the face it lies on: the
    /// feet of what stands on that face, and the mouths of what goes into it.
    feet: BTreeMap<FaceId, BTreeSet<EdgeId>>,
    /// Where it cuts and the moved face is a boss's end, the box of the boss's foot ([`stands_in`]).
    /// The sides at its outline may stand then, where no other space comes to the foot.
    foot: Option<Extent3d>,
}

impl Space {
    /// Lets its sides on the faces `ends` stand in the result: the move stops there, as asked.
    fn may_stand(&mut self, ends: &BTreeSet<FaceId>) {
        let lies = &self.lies;
        self.gaps
            .retain(|side| lies.get(side).is_none_or(|on| !ends.contains(on)));
    }
}

/// What the sides of a moved face's space may do beside [`PastEnd::Stop`](crate::PastEnd::Stop).
#[derive(Clone, Copy)]
struct Sides<'a> {
    /// The faces whose planes run on past their ends ([`Search::ends`]).
    ends: &'a BTreeSet<FaceId>,
    /// The other pieces of the moved face, across lines drawn on it, that go where it goes.
    level: &'a BTreeSet<FaceId>,
}

/// A face the way ends less than the zone short of, over all of the way: its plane and the most
/// that is left, mm.
type Landing = (Surface, f64);

/// What [`read_through`] makes of a move.
pub(crate) enum Swept<K> {
    /// The body with the swept spaces added and cut: a face was passed or landed on.
    Made(Box<Done<K>>),
    /// No face not beside the moved ones is passed: the replacement is the move.
    Clear,
    /// Not told: a face or side that is not taken, or moved faces beside one another whose spaces
    /// change no face they are not beside.
    Unread,
}

/// Whether two planes are one direction to rounding: over any body their tilt is no length.
fn same_way(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= 4.0 * f64::EPSILON
}

fn dot(a: Vec3, b: Vec3) -> Ivl {
    let i = |x: f64| Ivl::new(x, x);
    i(a.x) * i(b.x) + i(a.y) * i(b.y) + i(a.z) * i(b.z)
}

/// The signed height of `at` over `from` along `z`, its rounding enclosed.
fn height(at: Point3, from: Point3, z: Vec3) -> Ivl {
    let i = |x: f64| Ivl::new(x, x);
    (i(at.x) - i(from.x)) * i(z.x) + (i(at.y) - i(from.y)) * i(z.y) + (i(at.z) - i(from.z)) * i(z.z)
}

/// The rectangle of the plane `on` that holds `b` seen along its normal, as ranges of its x and y.
fn rectangle(b: Extent3d, on: &Frame) -> [Ivl; 2] {
    let o = on.origin();
    [on.x(), on.y()].map(|d| {
        let d = d.as_vec();
        scx_bodyq::box_along(b, d) - dot(Vec3::new(o.x, o.y, o.z), d)
    })
}

/// How far the plane `past` lies from the plane `on` along `way`, over each corner of the
/// [`rectangle`] of `b`. The height is linear over the plane, so the corners speak for all of
/// it, wherever the two frames' origins lie. At `on`'s point `p` it is `m.(at - p) / m.n`, `m`
/// the normal of `past`, `at` a point of it and `n` the normal of `on` the way goes.
fn gaps(b: Extent3d, on: &Frame, past: &Frame, way: Vec3) -> [Ivl; 4] {
    let n = on.z().as_vec();
    let n = if n.dot(way) < 0.0 { -n } else { n };
    let m = past.z().as_vec();
    let up = dot(m, n);
    let base = height(past.origin(), on.origin(), m);
    // The axes of a frame are square to its normal to rounding only.
    let slope = |d: Vec3| dot(m, d) - up * dot(n, d);
    let (sx, sy) = (slope(on.x().as_vec()), slope(on.y().as_vec()));
    let [x, y] = rectangle(b, on);
    [(x.lo, y.lo), (x.lo, y.hi), (x.hi, y.lo), (x.hi, y.hi)]
        .map(|(x, y)| (base - Ivl::from(x) * sx - Ivl::from(y) * sy) / up)
}

/// Whether a gap is surely a web over each corner: above nothing and under the zone. One that
/// rounding leaves open is no web: the space then ends where it was asked.
fn is_web(gaps: &[Ivl; 4], zone: f64) -> bool {
    gaps.iter().all(|g| g.lo > 0.0 && g.hi < zone)
}

/// The height under which the moved face `f` may not stand off `g` (PF7544). Two flat faces whose
/// outward sides face each other have a gap or a web between them, and the Boolean and the full
/// check call them one place up to their coincidence reach, the zone and the rounding of coordinates
/// up to `size`: one within it may not stand, so the Boolean is asked and closes it. Two that face
/// one way have no more than a step between them, beside each other, which stands from the zone on,
/// as do any others.
///
/// The Boolean reads its reach at its operands' largest coordinate, and walls that lean may carry
/// the faces a little past the boxes `size` is read from, so it is taken twice as large: where the
/// Boolean then finds two places, the replacement is made.
fn least_gap(body: &Brep, f: FaceId, g: FaceId, size: f64) -> f64 {
    let out = |f: FaceId| {
        let Some(Surface::Plane(p)) = body.face(f).map(Face::surface) else {
            return None;
        };
        let side = out_side(body, f).ok()??;
        Some(p.frame().z().as_vec() * side)
    };
    let facing = matches!((out(f), out(g)), (Some(m), Some(n)) if m.dot(n) < 0.0);
    if !facing {
        return body.resolution().zone().mm();
    }
    let acc = |f| {
        body.face(f)
            .and_then(Face::rim_accuracy)
            .unwrap_or(Accuracy::ZERO)
    };
    coincidence_reach_3d(body.resolution(), acc(f), acc(g), 2.0 * size).mm()
}

/// The largest coordinate any of `boxes` reaches.
fn largest_coordinate(boxes: impl IntoIterator<Item = Extent3d>) -> f64 {
    boxes
        .into_iter()
        .flat_map(|b| [b.min(), b.max()])
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The faces that share an edge with `f`.
fn beside(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    body.face(f)
        .into_iter()
        .flat_map(|x| x.uses().collect::<Vec<_>>())
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
        .filter(|&n| n != f)
        .collect()
}

/// [`beside`], a unit for the face, for each of its loops and for each face at each edge, paid as it is come to.
fn beside_paid(
    body: &Brep,
    f: FaceId,
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    meter.spend(1)?;
    let mut near = BTreeSet::new();
    for l in body.face(f).into_iter().flat_map(Face::loops) {
        meter.spend(1)?;
        for u in l.uses() {
            let fins = u.edge().fins();
            meter.spend(fins.len())?;
            near.extend(fins.map(|x| x.face).filter(|&n| n != f));
        }
    }
    Ok(near)
}

/// How far the plane face `f` on `from` rises along its own normal to the plane `to`, over its
/// uv box: `[least, most]`.
pub(crate) fn rises(f: Face<'_>, from: &Plane, to: &Plane) -> Option<[f64; 2]> {
    let fr = from.frame();
    let (n, o) = (to.frame().z().as_vec(), to.frame().origin());
    let up = fr.z().as_vec().dot(n);
    let uv = f.uv_box()?;
    if up.abs() < SQUARE {
        return None;
    }
    let (lo, hi) = (uv.min(), uv.max());
    let mut out = [f64::INFINITY, f64::NEG_INFINITY];
    for q in [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)] {
        let h = (o - from.point(q)).dot(n) / up;
        out = [out[0].min(h), out[1].max(h)];
    }
    Some(out)
}

/// The area and the thickness, both at most, of the web between the plane `at` and the plane
/// `past` the space `s` ends on, `way` it goes; `None` where that is not surely a web over all
/// of it ([`is_web`]). The space runs past the plane asked for to that face, so the web lies in it,
/// wherever its sides lean, and in its box along the plane.
fn web_bound(s: &Brep, at: &Frame, past: &Frame, way: Vec3, zone: f64) -> Option<(f64, f64)> {
    let b = s.bounding_box()?;
    let gaps = gaps(b, at, past, way);
    if !is_web(&gaps, zone) {
        return None;
    }
    let [x, y] = rectangle(b, at).map(|i| Ivl::from(i.hi) - Ivl::from(i.lo));
    Some(((x * y).hi, gaps.iter().fold(0.0_f64, |a, g| a.max(g.hi))))
}

/// The space `f` sweeps on its way to the plane `to` (module docs).
fn space(
    body: &Brep,
    f: FaceId,
    to: &Surface,
    (land, may): (Option<&Landing>, Sides<'_>),
    walls: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Space>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (from @ Surface::Plane(p), Surface::Plane(q)) = (face.surface(), to) else {
        return Ok(None);
    };
    let Some(out) = out_side(body, f)? else {
        return Ok(None);
    };
    let Some(outline) = plane_loops(face) else {
        return Ok(None);
    };
    let Some([least, most]) = rises(face, p, q) else {
        return Ok(None);
    };
    if least * most <= 0.0 || least.abs().min(most.abs()) <= zone {
        return Ok(None);
    }
    // Its side beside the wall at a corner would run that wall on past the part (row PF9536).
    // Where the move stops at the end of that wall this is what is asked.
    let runs_on = |g: FaceId| may.ends.contains(&g) || may.level.contains(&g);
    if crate::corner_stop::uncovers_the_next(body, face, to, runs_on, zone) {
        return Ok(None);
    }
    // The cap goes on the plane asked for (or landed on); only a plane that is the extrusion's
    // own end to rounding is left as made.
    let level = same_way(p.frame().z().as_vec(), q.frame().z().as_vec())
        || same_way(p.frame().z().as_vec(), -q.frame().z().as_vec());
    let far = 0.5 * (least + most);
    let mut loops = outline.into_iter();
    let Some(outer) = loops.next() else {
        return Ok(None);
    };
    let Ok(region) = Region::new(outer, loops.collect(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(far.min(0.0)), Length::from_mm(far.max(0.0)));
    let made = crate::plug::made(cx, |cx| scx_make::extrude(&region, p.frame(), span, cx));
    let Some(made) = made? else {
        return Ok(None);
    };
    let cap = if far > 0.0 {
        made.faces.end
    } else {
        made.faces.start
    };
    let part = body;
    let mut lies = BTreeMap::from([(made.faces.start, f), (made.faces.end, f)]);
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    if let Some((onto, _)) = land {
        with.push((cap, onto.clone()));
    } else if !level {
        with.push((cap, to.clone()));
    }
    let z = p.frame().z().as_vec();
    let add = (far > 0.0) == (out > 0.0);
    let foot = if add { None } else { stands_in(body, face) };
    let (mut gaps, mut fills) = (BTreeSet::new(), BTreeSet::new());
    let mut feet = BTreeMap::new();
    let mut pick = None;
    for (i, (lp, sides)) in face.loops().zip(&made.faces.walls).enumerate() {
        for (u, &side) in lp.uses().zip(sides) {
            let edge = u.edge();
            let mut across = edge.fins().map(|x| x.face).filter(|&n| n != f);
            let (Some(n), None) = (across.next(), across.next()) else {
                return Ok(None);
            };
            let Some(next) = body.face(n).map(Face::surface) else {
                return Ok(None);
            };
            // Along a line drawn on the moved face its pieces' spaces meet, square to it.
            if may.level.contains(&n) {
                continue;
            }
            let ends = [u.start().point(), u.end().point()];
            if beside_round(from, to, next, ends, zone) == Some(Beside::Step) {
                continue;
            }
            lies.insert(side, n);
            if runs_along(part, edge.id(), add) {
                if i > 0 || !add {
                    gaps.insert(side);
                    if i == 0 {
                        let mut stand = inner_edges(part, n, q, walls, cx)?;
                        if pick.is_none() {
                            pick = Pick::read(part, f, &mut Meter::new(walls, cx.stop))?;
                        }
                        if let Some(pick) = &pick {
                            stand.extend(far_edges(part, pick, n, q, walls, cx)?);
                        }
                        feet.insert(side, stand);
                    }
                } else {
                    fills.insert(side);
                }
            }
            // The straight side is the neighbour's own surface, to rounding.
            let straight = match next {
                Surface::Plane(s) => s.frame().z().as_vec().dot(z).abs() <= 4.0 * f64::EPSILON,
                Surface::Cylinder(c) => {
                    let a = c.frame().z().as_vec();
                    same_way(a, z) || same_way(a, -z)
                }
                _ => false,
            };
            if !straight {
                with.push((side, next.clone()));
            }
        }
    }
    let body = if with.is_empty() {
        made.body
    } else {
        match replace_step(&made.body, &with, cx) {
            Ok((done, _)) => {
                cx.scratch.note_unreported(done.report.work);
                done.body
            }
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(None),
        }
    };
    let way = if far > 0.0 { z } else { -z };
    let web = match land {
        Some((Surface::Plane(past), _)) => {
            let Some((area, thick)) = web_bound(&body, q.frame(), past.frame(), way, zone) else {
                // The walls carry the way to where the web may be none, or a whole zone: it ends
                // where it was asked.
                return space(part, f, to, (None, may), walls, cx);
            };
            let how = if add {
                Removal::Closed
            } else {
                Removal::Opened
            };
            Some((how, area, thick))
        }
        _ => None,
    };
    Ok(Some(Space {
        body,
        lies,
        add,
        web,
        gaps,
        fills,
        feet,
        foot,
    }))
}

/// Whether a wall beside `f` has a mouth on the way of `f` from height `lo` to `hi` along the unit
/// `z` over `from`: a loop inside it that `f` is not on, as a bore leaves in a pocket's wall. The
/// replacement keeps such a loop where it is, and past it the wall no longer lies round it.
fn passes_mouth(
    body: &Brep,
    f: FaceId,
    from: Point3,
    z: Vec3,
    [lo, hi]: [f64; 2],
    zone: f64,
) -> bool {
    let comes = |e: Edge<'_>| {
        e.bounding_box().is_none_or(|b| {
            let [a, b] = b.span_along(from, z);
            b.min(hi) - a.max(lo) > zone
        })
    };
    beside(body, f)
        .into_iter()
        .filter_map(|g| body.face(g))
        .any(|g| {
            g.loops().zip(&g.record().loops).any(|(lp, rec)| {
                !lp.uses().any(|u| u.edge().fins().any(|x| x.face == f))
                    && lp.uses().any(|u| comes(u.edge()))
                    && rec.is_outer(g.surface()) != Some(true)
            })
        })
}

/// The edges of the inner loops of face `f`, without a loop where the plane `at` crosses a rail
/// ([`crosses`], [`is_rail`]).
fn inner_edges(
    body: &Brep,
    f: FaceId,
    at: &Plane,
    walls: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<EdgeId>, LocalError> {
    let mut inner = BTreeSet::new();
    let loops = body.face(f).into_iter().flat_map(Face::loops);
    for l in loops.filter(|l| l.record().is_outer(l.face().surface()) == Some(false)) {
        let edges: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
        let mut cut = false;
        for &e in &edges {
            if crosses(body, e, at, walls, cx.stop)? && is_rail(body, e, walls, cx)? {
                cut = true;
                break;
            }
        }
        if !cut {
            inner.extend(edges);
        }
    }
    Ok(inner)
}

/// A flat moved face as the search round it reads it, once.
struct Pick<'a> {
    from: &'a Plane,
    /// Its plane's normal, out of the material.
    out: Option<Vec3>,
    own: BTreeSet<EdgeId>,
    beside: BTreeSet<FaceId>,
    /// Every face beside it is flat.
    flats: bool,
}

impl<'a> Pick<'a> {
    /// `None` where `f` is not flat.
    fn read(body: &'a Brep, f: FaceId, meter: &mut Meter<'_>) -> Result<Option<Self>, LocalError> {
        meter.spend(1)?;
        let (Some(face), Some(from)) = (body.face(f), flat(body, f)) else {
            return Ok(None);
        };
        let (mut own, mut beside) = (BTreeSet::new(), BTreeSet::new());
        for u in face.uses() {
            meter.spend(looks(u.edge()))?;
            own.insert(u.edge().id());
            for x in u.edge().fins() {
                if x.face != f {
                    beside.insert(x.face);
                }
            }
        }
        Ok(Some(Self {
            from,
            out: outward(body, f)?,
            own,
            flats: beside.iter().all(|&w| flat(body, w).is_some()),
            beside,
        }))
    }

    /// The edges of `wall` that are none of the face's.
    fn beyond(
        &self,
        wall: Face<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<BTreeSet<EdgeId>, LocalError> {
        let mut far = BTreeSet::new();
        for u in wall.uses() {
            meter.spend(1)?;
            let e = u.edge().id();
            if !self.own.contains(&e) {
                far.insert(e);
            }
        }
        Ok(far)
    }

    /// Whether the face across edge `e` from `wall` is flat, parallel to this one and faces as it does.
    fn level_behind(&self, body: &Brep, wall: FaceId, e: Edge<'_>) -> Result<bool, LocalError> {
        let Some(back) = behind(e, wall) else {
            return Ok(false);
        };
        let back = outward(body, back)?;
        Ok(matches!((self.out, back), (Some(a), Some(b)) if same_way(a, b) && a.dot(b) > 0.0))
    }

    /// Whether the way `up` along the plane's normal is out of the material.
    fn goes_out(&self, up: bool) -> bool {
        let z = self.from.frame().z().as_vec();
        self.out.is_none_or(|n| (n.dot(z) > 0.0) == up)
    }
}

/// The units a look at an edge with the faces across it costs: one for each two of its fins.
pub(crate) fn looks(e: Edge<'_>) -> usize {
    e.fins().count().div_ceil(2).max(1)
}

/// The ways along the normal of `from` its parallel plane `to` may lie: both where rounding hides it, none
/// where they are one.
fn ways(from: &Plane, to: &Plane) -> Vec<bool> {
    let f = from.frame();
    let rise = height(to.frame().origin(), f.origin(), f.z().as_vec());
    [(true, rise.hi > 0.0), (false, rise.lo < 0.0)]
        .into_iter()
        .filter_map(|(up, may)| may.then_some(up))
        .collect()
}

/// The normal of the flat face `f` out of its material.
pub(crate) fn outward(body: &Brep, f: FaceId) -> Result<Option<Vec3>, LocalError> {
    let Some(p) = flat(body, f) else {
        return Ok(None);
    };
    Ok(out_side(body, f)?.map(|side| p.frame().z().as_vec() * side))
}

/// The far edges of the flat wall `wall` beside the moved face `pick` ([`Pick::beyond`]), whose own end
/// the move may pass: what stands past it keeps its own faces (module docs, "A wall passed whole").
/// None where a wall beside the face is no plane, or where the plane `at` does not surely stay short of a
/// rail among them ([`is_rail`]): a round would be left there with nothing behind it. None either where one
/// ends at `at`, to hardly more than the resolution ([`leaves_a_stub`]). A height at just the resolution, where only
/// the rounding of the body's places along the height tells on which side, counts as within it. Not so where the face
/// behind the edge runs on level with `at` ([`goes_on_level`]): a next move goes past that one.
fn far_edges(
    body: &Brep,
    pick: &Pick<'_>,
    wall: FaceId,
    at: &Plane,
    walls: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<EdgeId>, LocalError> {
    let mut far = BTreeSet::new();
    let along = same_way(pick.from.frame().z().as_vec(), at.frame().z().as_vec());
    // A curved wall beside the face may end where this one does (a bend's round, a rim's corner).
    let (true, true, Some(g)) = (along, pick.flats, body.face(wall)) else {
        return Ok(far);
    };
    let [up] = ways(pick.from, at)[..] else {
        return Ok(far);
    };
    let zone = body.resolution().zone().mm();
    // Where a height at the resolution is told by its rounding only, the edge doesn't start on the way.
    let z = pick.from.frame().z().as_vec();
    let sure = resolution_along(body, z);
    let beyond = pick.beyond(g, &mut Meter::new(walls, cx.stop))?;
    let mut before = BTreeSet::new();
    for &e in &beyond {
        let read = ahead(
            body,
            e,
            [pick.from, at],
            up,
            &mut Meter::new(walls, cx.stop),
        )?;
        let short = matches!(&read, Some([_, left]) if left.most.hi < 0.0);
        if !short && is_rail(body, e, walls, cx)? {
            return Ok(BTreeSet::new());
        }
        let level = body
            .edge(e)
            .is_some_and(|e| goes_on_level(body, e, wall, at, zone));
        let reach = if level { zone } else { sure };
        let starts = read.as_ref().is_some_and(|r| starts_on_the_way(r, reach));
        if starts && read.is_some_and(|r| leaves_a_stub([r[1].most.lo, r[1].most.hi], reach)) {
            return Ok(BTreeSet::new());
        }
        let mut meter = Meter::new(walls, cx.stop);
        if short {
            before.insert(e);
        } else if starts && !ends_beside(body, pick, (wall, e), (at, up), &mut meter)? {
            far.insert(e);
        }
    }
    // A run that folds on past the plane ends in an edge that starts on the way. Beside a wall that does not open
    // on the way the cut's side stands on the wall itself, along what goes out through it too.
    let opens = match (pick.out, outward(body, wall)?) {
        (Some(out), Some(off)) => out.dot(z) * off.dot(z) > EFF_ZERO_RAD,
        _ => true,
    };
    if opens && !far.is_empty() {
        let mut meter = Meter::new(walls, cx.stop);
        let on = folds_on(body, g, [&beyond, &before], &mut meter)?;
        far.retain(|e| !on.contains(e));
        before.retain(|e| !on.contains(e));
    }
    far.append(&mut before);
    Ok(far)
}

/// The edges of `wall`, of those `beyond` the moved face, that run on from a corner of the face to its new plane
/// or past it, hollow all along: a pocket's roof or floor that folds on its way along the wall. None is an end of
/// the wall, and the side of the cut over them would stand off the fold. `before` are those that end short of the
/// new plane; a run of these alone goes round the wall's own end. The wall's edges are paid for ([`Pick::beyond`]);
/// each on a run costs a unit more.
fn folds_on(
    body: &Brep,
    wall: Face<'_>,
    [beyond, before]: [&BTreeSet<EdgeId>; 2],
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<EdgeId>, LocalError> {
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    let mut corners = BTreeSet::new();
    for e in wall.uses().map(Use::edge) {
        if beyond.contains(&e.id()) {
            for v in e.ends() {
                at.entry(v).or_default().push(e.id());
            }
        } else {
            corners.extend(e.ends());
        }
    }
    let mut on = BTreeSet::new();
    for mut v in corners {
        let mut run = BTreeSet::new();
        while let Some(e) = at
            .get(&v)
            .and_then(|es| es.iter().find(|e| !run.contains(*e)))
        {
            meter.spend(1)?;
            let hollow = convex_mid(body, *e, SMOOTH).is_ok_and(|c| c == Convexity::Concave);
            let (true, Some(edge)) = (hollow, body.edge(*e)) else {
                break;
            };
            run.insert(*e);
            if !before.contains(e) {
                on.append(&mut run);
                break;
            }
            let [a, b] = edge.ends();
            v = if a == v { b } else { a };
        }
    }
    Ok(on)
}

/// Refuses the move of the flat face `f` where it would run out along something past a wall it ends on. The face has
/// an edge in line with one it has on the wall, and the face across that edge falls away past the wall: a block's
/// underside that has come to where a leaning bar goes out through the block's side. The plane `to`, parallel to
/// `from`, would run on along the bar, and what is there is no part of what the face sweeps (ruling D129, row
/// PF11966). A bevel beside a notch whose floor stands at its foot is no such thing (row PF12230): [`Wall::leans_over`]
/// tells the two apart where the faces do, and every wall in line with the edge is asked.
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`], where something may lean out over one of the walls; where the face stopped short of that
/// place by the resolution, so that an edge of it is left aslant; or where a corner of it has one flat face across
/// both its edges ([`turns_off`]) that is not in its own plane ([`in_one_plane`]). That last one holds whichever way
/// the face moves (row PF12118).
///
/// With `walls` false only that mark is looked for, and no wall is asked.
///
/// The outline is read and paid for in [`walls_passed`], which goes before; an edge in line with a wall's costs a
/// unit here for each of them it is asked with, the edge after it another, and where the mark is found what
/// [`in_one_plane`] asks for. Where a face falls away past a wall, the reading of that wall is paid once
/// ([`Wall::read`]).
fn runs_out(
    body: &Brep,
    f: FaceId,
    [from, to]: [&Plane; 2],
    walls: bool,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    let z = from.frame().z().as_vec();
    let ways = ways(from, to);
    let (Some(face), [up], true) = (
        body.face(f),
        &ways[..],
        same_way(z, to.frame().z().as_vec()),
    ) else {
        return Ok(());
    };
    let Some(out) = outward(body, f)? else {
        return Ok(());
    };
    let way = if *up { z } else { -z };
    let zone = body.resolution().zone().mm();
    // The end of a step this short is the place itself.
    if (to.frame().origin() - from.frame().origin()).dot(z).abs() <= 2.0 * zone {
        return Ok(());
    }
    let (corner, side) = if out.dot(way) > 0.0 {
        (Convexity::Concave, -1.0)
    } else {
        (Convexity::Convex, 1.0)
    };
    let bends = |e: Edge<'_>| convex_mid(body, e.id(), EFF_ZERO_RAD).is_ok_and(|c| c == corner);
    // The edges to be told on by the wall they are in line with, each with the way the face across it looks.
    let mut asked: BTreeMap<FaceId, BTreeMap<EdgeId, (Edge<'_>, Vec3)>> = BTreeMap::new();
    for lp in face.loops() {
        let edges: Vec<Edge<'_>> = lp.uses().map(Use::edge).collect();
        let n = edges.len();
        for (i, &e) in edges.iter().enumerate() {
            // An edge aslant to the face, within the resolution: the face stopped that short of what goes out
            // beside it, and over the whole of a side there may be no wall left to stay on. Only where one end
            // lies further behind the face than the other lies ahead, by more than the places are rounded, is the
            // face past the place already: the two heights add up to less than nothing, whichever end is first.
            let along = e.end().point() - e.start().point();
            let (o, ends) = (
                from.frame().origin(),
                [e.start(), e.end()].map(Vertex::point),
            );
            let largest =
                |of: fn(Point3) -> f64| ends.iter().fold(of(o).abs(), |m, &p| m.max(of(p).abs()));
            let rounding =
                rounding_along(way, [largest(|p| p.x), largest(|p| p.y), largest(|p| p.z)]);
            let [a, b] = ends.map(|p| height(p, o, way));
            let past = (a + b).hi < -2.0 * rounding.mm();
            if walls && along.dot(z).abs() > SMOOTH * along.length() && !past {
                for &x in [i + 1, i + n - 1].iter().filter_map(|&j| edges.get(j % n)) {
                    meter.spend(looks(x))?;
                    let Some(g) = behind(x, f) else { continue };
                    let opens = outward(body, g)?.is_some_and(|m| m.dot(out) > EFF_ZERO_RAD);
                    if opens && bends(x) {
                        return Err(MoveRefusal::PassesEnd { faces: vec![f] }.into());
                    }
                }
            }
            let Some(w) = behind(e, f) else { continue };
            let (Some(wall), Some(off)) = (flat(body, w), outward(body, w)?) else {
                continue;
            };
            let on = |p: Point3| (p - wall.frame().origin()).dot(off).abs() <= zone;
            // Along the outline both ways, for as long as it stays on the wall's plane.
            for step in [1, n - 1] {
                let mut at = i;
                for _ in 1..n {
                    at = (at + step) % n;
                    let Some(&x) = edges.get(at) else { break };
                    let line = match x.shape() {
                        EdgeShape::Curve { curve, .. } => {
                            matches!(curve, scx_curve::Curve::Line(_))
                        }
                        EdgeShape::Collapsed => false,
                    };
                    if !line || !on(x.start().point()) || !on(x.end().point()) {
                        break;
                    }
                    meter.spend(looks(x))?;
                    let Some(g) = behind(x, f).filter(|&g| g != w) else {
                        continue;
                    };
                    let Some(leans) = outward(body, g)? else {
                        continue;
                    };
                    if let Some(&next) = edges.get((at + step) % n) {
                        meter.spend(looks(next))?;
                        if behind(next, f) == Some(g)
                            && turns_off(x, next, z, zone)
                            && !in_one_plane(body, [(f, out), (g, leans)], [x, next], zone, meter)?
                        {
                            return Err(MoveRefusal::PassesEnd { faces: vec![f] }.into());
                        }
                    }
                    if !walls {
                        continue;
                    }
                    // Down the face across, from the edge on the way of the move.
                    let down = leans.cross(x.end().point() - x.start().point());
                    let down = down * down.dot(way);
                    if down.dot(off) * side > EFF_ZERO_RAD * down.length() && bends(x) && bends(e) {
                        asked.entry(w).or_default().insert(x.id(), (x, leans));
                    }
                }
            }
        }
    }
    for (&w, on) in &asked {
        let mut wall: Option<Wall> = None;
        for &(x, leans) in on.values() {
            let wall = match &wall {
                Some(read) => read,
                None => wall.insert(Wall::read(body, w, x, way, meter)?),
            };
            if wall.leans_over(body, x, leans, meter)? {
                return Err(MoveRefusal::PassesEnd { faces: vec![f] }.into());
            }
        }
    }
    Ok(())
}

/// Refuses the move of `body`'s flat faces onto the planes `with` where one of them lost a wall no higher than the
/// resolution beside it, so that a corner of it has one flat face across both its edges (module docs, "An edge in
/// line with a wall's"): a route that reads no more of the outline would move it on along that face (row PF12109).
/// Each outline is paid for here.
///
/// # Errors
///
/// [`MoveRefusal::PassesEnd`] naming the face; [`LocalError::Stopped`] and the budget's exhaustion.
pub fn none_lost_beside(
    body: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    for (f, to) in with {
        let (Some(from), Surface::Plane(to), Some(face)) = (flat(body, *f), to, body.face(*f))
        else {
            continue;
        };
        for u in face.uses() {
            meter.spend(looks(u.edge()))?;
        }
        runs_out(body, *f, [from, to], false, meter)?;
    }
    Ok(())
}

/// Whether the edge `x` of a flat face with the normal `z` surely ends further than `zone` off the line of `next`,
/// the edge after it. Two planes meet in one line, so where both edges have one flat face across them that is not in
/// the first one's plane ([`in_one_plane`]), that face stands off one of the two: a wall no higher than the
/// resolution stood there and is lost. A next move would go along the face across, and not up or down the wall.
/// Read on the corners as they are stored, their rounding enclosed.
fn turns_off(x: Edge<'_>, next: Edge<'_>, z: Vec3, zone: f64) -> bool {
    let [a, b] = [next.start().point(), next.end().point()];
    let Some(across) = z.cross(b - a).normalized().map(UnitVec3::as_vec) else {
        return false;
    };
    let off = |p: Point3| height(p, a, across);
    // How far the line itself leaves the plane it is read from, over its length, and the normal its length.
    let slack = off(b).mag() + zone;
    [x.start(), x.end()]
        .into_iter()
        .any(|v| off(v.point()).mig() > slack)
}

/// Whether the flat faces `sides`, each with its outward normal, are two parts of one plane, `shared` being edges of
/// both: over the box that holds both, the plane of the one surely stays by the other's. At the shared edges the two
/// may be as far apart as the faces' stored bounds there say, together no more than `zone`; from there on they may
/// lean apart by `zone`, over all of both faces. Such a division, as an imprint makes it, stands off neither and turns
/// where it likes. An angle alone is not asked: over a long face a small lean counts.
///
/// # Errors
///
/// As [`Meter::spend`]: a unit for each of the two, what the box of each is read from ([`paid_box`]), and one for each
/// edge of theirs where the bounds decide.
pub(crate) fn in_one_plane(
    body: &Brep,
    sides: [(FaceId, Vec3); 2],
    shared: [Edge<'_>; 2],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    meter.spend(sides.len())?;
    let [(f, n), (g, m)] = sides;
    let (Some(p), Some(q)) = (flat(body, f), flat(body, g)) else {
        return Ok(false);
    };
    let (p, q) = (p.frame().origin(), q.frame().origin());
    let (Some(a), Some(b)) = (paid_box(body, f, meter)?, paid_box(body, g, meter)?) else {
        return Ok(false);
    };
    let over = a.union(b);
    let (mid, low, high) = (over.mid(), over.min(), over.max());
    // How far they are apart at the middle, and by how much that changes from there to the box's sides.
    let i = |x: f64| Ivl::new(x, x);
    let change = |n: f64, m: f64, mid: f64, low: f64, high: f64| {
        (i(n) - i(m)) * (Ivl::new(low, high) - i(mid))
    };
    let apart = height(mid, p, n) - height(mid, q, m)
        + change(n.x, m.x, mid.x, low.x, high.x)
        + change(n.y, m.y, mid.y, low.y, high.y)
        + change(n.z, m.z, mid.z, low.z, high.z);
    let apart = apart.mag();
    if apart <= zone || apart > 2.0 * zone {
        return Ok(apart <= zone);
    }
    // What the faces' bounds at each shared edge come to. A use with none agrees with its edge up to rounding.
    let mut stored = [0.0_f64; 2];
    for face in sides.iter().filter_map(|&(id, _)| body.face(id)) {
        let mut own = [0.0_f64; 2];
        for u in face.uses() {
            meter.spend(1)?;
            for (most, e) in own.iter_mut().zip(shared) {
                if let Some(r) = u.bound().filter(|_| u.edge().id() == e.id()) {
                    *most = most.max(r.acc.length().mm());
                }
            }
        }
        for (sum, most) in stored.iter_mut().zip(own) {
            *sum += most;
        }
    }
    let stored = stored.into_iter().fold(0.0, f64::max).min(zone);
    Ok(apart <= stored + zone)
}

/// The box of the face `f` ([`Face::surface_box`]), what its trims hold paid for before it is read: 1 for each use and
/// the stored points of its pcurve, and what [`Face::uv_box_by`] tells. The same whether an earlier read has filled it.
///
/// # Errors
///
/// As [`Meter::spend`].
fn paid_box(body: &Brep, f: FaceId, meter: &mut Meter<'_>) -> Result<Option<Extent3d>, LocalError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let units = |n: u64| usize::try_from(n).unwrap_or(usize::MAX);
    for u in face.uses() {
        meter.spend(units(1 + u.geom().stored_points()))?;
    }
    face.uv_box_by(|n| meter.spend(units(n)))?;
    Ok(face.surface_box())
}

/// A wall a moved face ends on, with the faces level with it that it goes on in across an edge: what bounds it ahead
/// of the line it shares with the moved face, the way of the move.
struct Wall {
    /// A point of that line, its way, the way of the move and the wall's normal out of the material. None where the
    /// wall is not read.
    at: Option<(Point3, [UnitVec3; 2], Vec3)>,
    ahead: Vec<Bound>,
}

/// An edge of a [`Wall`] that comes ahead of its line by more than the zone.
struct Bound {
    edge: EdgeId,
    /// The face across it from the wall.
    across: Option<FaceId>,
    /// How far it reaches along the line; none where that is not read.
    reach: Option<HeightReach>,
}

impl Wall {
    /// Reads the edges of the wall `w`. `x` is an edge on its line with the moved face, and `way` where that face
    /// goes. Each edge is paid for with the faces across it, and what its heights cost.
    fn read(
        body: &Brep,
        w: FaceId,
        x: Edge<'_>,
        way: Vec3,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let zone = body.resolution().zone().mm();
        let from = x.start().point();
        let mut wall = Self {
            at: None,
            ahead: Vec::new(),
        };
        let (Some(line), Some(way), Some(plane), Some(off)) = (
            (x.end().point() - from).normalized(),
            way.normalized(),
            flat(body, w),
            outward(body, w)?,
        ) else {
            return Ok(wall);
        };
        let mut level = BTreeSet::from([w]);
        let mut left = vec![w];
        while let Some(face) = left.pop().and_then(|g| body.face(g)) {
            for e in face.uses().map(Use::edge) {
                meter.spend(looks(e))?;
                let across = behind(e, face.id());
                if let Some(g) = across.filter(|g| !level.contains(g))
                    && let (Some(p), Some(n)) = (flat(body, g), outward(body, g)?)
                    && same_way(n, off)
                    && n.dot(off) > 0.0
                    && on_level(
                        height(p.frame().origin(), plane.frame().origin(), off),
                        zone,
                    ) != Some(false)
                {
                    level.insert(g);
                    left.push(g);
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let mut over = |axis: UnitVec3| {
                    let fine = READ * zone;
                    meter.walk(|b, stop| curve.heights_over(*interval, from, axis, fine, b, stop))
                };
                let up = over(way)?;
                if up.as_ref().is_none_or(|h| h.most.hi > zone) {
                    wall.ahead.push(Bound {
                        edge: e.id(),
                        across,
                        reach: over(line)?.filter(|_| up.is_some()),
                    });
                }
            }
        }
        // An edge between two faces of the wall bounds nothing.
        wall.ahead
            .retain(|b| b.across.is_none_or(|g| !level.contains(&g)));
        wall.at = Some((from, [line, way], off));
        Ok(wall)
    }

    /// Whether what stands on the wall beside `x`, an edge on its line whose face across from the moved one looks along
    /// `leans`, may lean out over the wall as a bar does. Where the wall goes on ahead of a stretch of `x`, an edge of
    /// the wall bounds it over that stretch; one that reaches over no more of `x` than the zone counts for nothing. A
    /// bar has a far side: a face that looks back along the way and overhangs the wall. Where one bounds the wall over
    /// `x`, it may be that, or the undercut wall of a slot behind a bevel: the faces don't say which. So it is too where
    /// an edge or a normal is not read.
    ///
    /// A curved face across an edge is read by its normal at the middle of the edge alone: one that overhangs only
    /// elsewhere is not seen.
    ///
    /// Each edge kept costs a unit, and one over `x` what the normal of a curved face across it costs.
    fn leans_over(
        &self,
        body: &Brep,
        x: Edge<'_>,
        leans: Vec3,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Some((from, [line, way], off)) = self.at else {
            return Ok(true);
        };
        let zone = body.resolution().zone().mm();
        let [a, b] = [x.start(), x.end()].map(|v| height(v.point(), from, line.as_vec()));
        let (lo, hi) = (a.lo.min(b.lo), a.hi.max(b.hi));
        for bound in &self.ahead {
            meter.spend(1)?;
            let Some(along) = &bound.reach else {
                return Ok(true);
            };
            if along.most.hi.min(hi) - along.least.lo.max(lo) <= zone {
                continue;
            }
            let Some(n) = looks_along(body, bound, meter)? else {
                return Ok(true);
            };
            let back = n.dot(way.as_vec()) * leans.dot(way.as_vec()) < 0.0;
            if back && n.dot(off) < -EFF_ZERO_RAD {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The normal out of the material of the face across `bound` from its wall, at the middle of the edge.
fn looks_along(
    body: &Brep,
    bound: &Bound,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec3>, LocalError> {
    let Some(g) = bound.across else {
        return Ok(None);
    };
    if flat(body, g).is_some() {
        return outward(body, g);
    }
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(bound.edge).map(Edge::shape) else {
        return Ok(None);
    };
    let at = curve.point(0.5 * (interval.min() + interval.max()));
    meter.normal(body, g, at)
}

/// Whether the face across the edge `e` of `wall` leaves the direction of the plane `at` by no more than twice the
/// resolution over all of itself: a face moved to that plane goes on past it, and nothing leans there.
fn goes_on_level(body: &Brep, e: Edge<'_>, wall: FaceId, at: &Plane, zone: f64) -> bool {
    let Some(g) = behind(e, wall) else {
        return false;
    };
    let (Some(p), Some(b)) = (flat(body, g), body.face(g).and_then(Face::surface_box)) else {
        return false;
    };
    let lean = p.frame().z().as_vec().cross(at.frame().z().as_vec());
    lean.length() * (b.max() - b.min()).length() <= 2.0 * zone
}

/// The resolution of `body`, and what the rounding of two of its places adds to their distance along `z`.
#[must_use]
pub fn resolution_along(body: &Brep, z: Vec3) -> f64 {
    let far_out = body.bounding_box().map_or([0.0; 3], |b| {
        let (a, b) = (b.min(), b.max());
        [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| a.abs().max(b.abs()))
    });
    body.resolution().zone().mm() + 2.0 * rounding_along(z, far_out).mm()
}

/// Whether an edge that starts on the way ends on the new plane, short of it by no more than the resolution or
/// past it by no more than twice that (`left`, the least and the greatest its highest end may lie past the plane;
/// `reach`, the resolution, [`resolution_along`]): the wall it leads to beside the face is gone there, or too low to stay.
/// Nothing in the body made then says that the next move goes along that wall, and not along what stands past it
/// (row PF11966). `scx-offset` asks it too: such a move is the offset join's there (row PF11159).
#[must_use]
pub fn leaves_a_stub([lo, hi]: [f64; 2], reach: f64) -> bool {
    hi >= -reach && lo <= 2.0 * reach
}

/// Whether an edge of the heights `gone` over the face and `left` over the new plane surely starts between
/// them, off the face: the wall ends there too. One that starts on the face goes on beside it.
fn starts_on_the_way([gone, left]: &[HeightReach; 2], zone: f64) -> bool {
    gone.least.lo > zone && left.least.hi < -zone
}

/// Whether the edge `e` of `wall` ends, before the plane `at`, on another face beside the moved one, as a
/// notch's roof does on a bevel along the moved face. What stands behind such an edge is no post
/// with an end of its own but a lip of the very part the moved face cuts back, its tip left in front of the
/// new plane. An end that rounding leaves open counts.
fn ends_beside(
    body: &Brep,
    pick: &Pick<'_>,
    (wall, e): (FaceId, EdgeId),
    (at, up): (&Plane, bool),
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let z = pick.from.frame().z().as_vec();
    let way = if up { z } else { -z };
    for v in body.edge(e).into_iter().flat_map(Edge::ends) {
        let Some(v) = body.vertex(v) else { continue };
        if height(v.point(), at.frame().origin(), way).lo > 0.0 {
            continue;
        }
        for x in v.edges() {
            meter.spend(looks(x))?;
            let other = |g: FaceId| g != wall && pick.beside.contains(&g);
            if x.fins().any(|y| other(y.face)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The plane of face `f` of `body`.
fn flat(body: &Brep, f: FaceId) -> Option<&Plane> {
    match body.face(f).map(Face::surface) {
        Some(Surface::Plane(p)) => Some(p),
        _ => None,
    }
}

/// Whether the edges of `wall` that run off from the moved face, on the plane `from`, may come to different
/// flat faces, and no edge that leaves the wall there surely runs ahead: a fold beside the moved face ends
/// in the wall, and would have to run on to the new plane. In a wall with four corners both come to the one
/// face behind it; an edge that runs ahead, the way of the move (`ahead`: along the plane's normal), is only
/// cut shorter. `far` are the wall's edges that are not the face's. Heights are enclosed, and one that
/// rounding leaves open clears no fold.
///
/// Only a fold that bends towards the moved face counts, hollow for one that goes `out`, standing out for one
/// that goes in: the strip has to follow it. Past a corner bent the other way the face runs on beside
/// the body, as [`crate::runs_on`] says or refuses.
fn fold_ends_in(
    body: &Brep,
    wall: FaceId,
    far: &BTreeSet<EdgeId>,
    (from, ahead, out): (&Plane, bool, bool),
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let (o, z) = (from.frame().origin(), from.frame().z().as_vec());
    let way = if ahead { z } else { -z };
    let at = |v: VertexId| body.vertex(v).map(Vertex::point);
    // Whether the vertex is on the plane, where that is told.
    let on = |v: VertexId| at(v).and_then(|p| on_level(height(p, o, way), zone));
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for e in far.iter().filter_map(|&e| body.edge(e)) {
        meter.spend(1)?;
        let [v, w] = e.ends();
        for (v, w) in [(v, w), (w, v)] {
            if on(v) != Some(false) && on(w) != Some(true) {
                ends.insert(w);
            }
        }
    }
    let clear = if out {
        Convexity::Convex
    } else {
        Convexity::Concave
    };
    let mut follows = false;
    for &v in &ends {
        for x in body.vertex(v).into_iter().flat_map(Vertex::edges) {
            meter.spend(1)?;
            follows |= !x.fins().any(|y| y.face == wall)
                && !convex_mid(body, x.id(), EFF_ZERO_RAD).is_ok_and(|c| c == clear);
        }
    }
    if !follows {
        return Ok(false);
    }
    let runs_ahead = |e: Edge<'_>| {
        let past = |v: VertexId, w: VertexId| {
            let rise = at(v).zip(at(w)).map(|(v, w)| height(w, v, way));
            ends.contains(&v) && rise.is_some_and(|r| r.lo > zone)
        };
        let [v, w] = e.ends();
        past(v, w) || past(w, v)
    };
    let mut first: Option<Vec3> = None;
    let mut apart = false;
    for e in far.iter().filter_map(|&e| body.edge(e)) {
        meter.spend(1)?;
        let both = e.ends();
        if both.iter().any(|&v| on(v) == Some(true)) || !both.iter().any(|v| ends.contains(v)) {
            continue;
        }
        let Some(back) = behind(e, wall).and_then(|g| body.face(g)) else {
            continue;
        };
        let Surface::Plane(p) = back.surface() else {
            continue;
        };
        // Only an edge from one of the ends is asked; the rest of a large face behind is not read.
        for v in both.iter().filter(|v| ends.contains(v)) {
            for x in body.vertex(*v).into_iter().flat_map(Vertex::edges) {
                meter.spend(1)?;
                let of = |f: FaceId| x.fins().any(|y| y.face == f);
                if of(back.id()) && !of(wall) && runs_ahead(x) {
                    return Ok(false);
                }
            }
        }
        let n = p.frame().z().as_vec();
        apart |= first.is_some_and(|m| !same_way(m, n));
        first = Some(n);
    }
    Ok(apart)
}

/// Whether the height `h` is within `zone` of none; `None` where its rounding leaves that open.
fn on_level(h: Ivl, zone: f64) -> Option<bool> {
    if -zone <= h.lo && h.hi <= zone {
        Some(true)
    } else if h.lo > zone || h.hi < -zone {
        Some(false)
    } else {
        None
    }
}

/// The face across edge `e` from `wall`.
fn behind(e: Edge<'_>, wall: FaceId) -> Option<FaceId> {
    e.fins().map(|x| x.face).find(|&g| g != wall)
}

/// The search round the moved flat faces of one body, for one move: its grant, and what it found.
#[derive(Debug)]
pub(crate) struct Search {
    pub(crate) budget: StepBudget,
    /// The walls each face searched turns round ([`Passed::turned`]).
    turned: BTreeMap<FaceId, BTreeSet<FaceId>>,
    /// The faces beside the moved ones at whose end the move stops ([`crate::PastEnd::Stop`]). Where there is one the
    /// space is the move, whatever it passes, and a side of it on such a face may stand.
    ends: BTreeSet<FaceId>,
}

impl Search {
    pub(crate) const fn new(budget: StepBudget) -> Self {
        Self::stopping(budget, BTreeSet::new())
    }

    /// A search for a move that stops at the ends of the faces `ends`.
    pub(crate) const fn stopping(budget: StepBudget, ends: BTreeSet<FaceId>) -> Self {
        Self {
            budget,
            turned: BTreeMap::new(),
            ends,
        }
    }

    /// Drops what was found: the move goes on with another body.
    pub(crate) fn forget(&mut self) {
        self.turned.clear();
    }

    /// The walls the face `f` of `body` turns round on its way to `to`, searched for once.
    fn turned(
        &mut self,
        (body, f, to): (&Brep, FaceId, &Plane),
        moved: &BTreeSet<FaceId>,
        stop: &Stop,
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        if let Some(found) = self.turned.get(&f) {
            return Ok(found.clone());
        }
        let passed = walls_passed(body, f, to, moved, &mut Meter::new(&mut self.budget, stop))?;
        let walls: BTreeSet<FaceId> = passed.turned.into_keys().collect();
        self.turned.insert(f, walls.clone());
        Ok(walls)
    }

    /// [`none_left_behind`], what it finds kept.
    pub(crate) fn none_left_behind(
        &mut self,
        body: &Brep,
        with: &[(FaceId, Surface)],
        stop: &Stop,
    ) -> Result<(), LocalError> {
        left_behind(
            body,
            with,
            &mut Meter::new(&mut self.budget, stop),
            |f, passed| {
                self.turned.insert(f, passed.turned.into_keys().collect());
            },
        )
    }
}

/// Refuses the move of `body`'s flat faces onto the planes `with` where one passes a wall beside it
/// whole, or lands on its end, and a fold ends in that wall ([`Passed::used_up`]): the replacement would
/// run the moved face on to the plane of the wall, out past the part's own side (row PF11257).
/// The caller accounts for what `meter` spends.
///
/// # Errors
///
/// [`ReplaceRefusal::GapDoesNotClose`](crate::ReplaceRefusal::GapDoesNotClose) naming the wall and the
/// moved faces; [`LocalError::Stopped`] and the budget's exhaustion.
pub fn none_left_behind(
    body: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    left_behind(body, with, meter, |_, _| {})
}

/// [`none_left_behind`], what each face passes given to `found`.
fn left_behind(
    body: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
    mut found: impl FnMut(FaceId, Passed),
) -> Result<(), LocalError> {
    // With every face moved there is no wall to pass.
    if with.len() >= body.faces().len() {
        return Ok(());
    }
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    for (f, to) in with {
        let Surface::Plane(to) = to else { continue };
        let passed = walls_passed(body, *f, to, &moved, meter)?;
        if let Some(&wall) = passed.used_up.first() {
            return Err(crate::ReplaceRefusal::GapDoesNotClose {
                faces: [wall].into_iter().chain(moved).collect(),
                cause: crate::GapCause::FaceCloses { face: wall },
            }
            .into());
        }
        found(*f, passed);
    }
    Ok(())
}

/// The walls beside the flat face `f` of `body` that it passes whole, moved out by `by`, with a face level
/// with it behind them (module docs, "A wall passed whole"): the move turns them round. With each, those
/// level faces. The caller accounts for what `meter` spends.
///
/// # Errors
///
/// [`LocalError::Stopped`], the budget's exhaustion, and the defects of the body read.
pub fn walls_turned(
    body: &Brep,
    f: FaceId,
    by: Length,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<FaceId, BTreeSet<FaceId>>, LocalError> {
    let (Some(p), Some(out)) = (flat(body, f), out_side(body, f)?) else {
        return Ok(BTreeMap::new());
    };
    let by = scx_num::math::Affine::translation(p.frame().z().as_vec() * (out * by.mm()));
    let Surface::Plane(to) = Surface::Plane(*p).transformed(&by)?.0 else {
        return Ok(BTreeMap::new());
    };
    Ok(walls_passed(body, f, &to, &BTreeSet::from([f]), meter)?.turned)
}

/// The least and the most height of edge `e` over the plane a face leaves and over the one it goes to, both
/// counted the way of the move (`up`: the way the first plane's normal points), enclosed; `None` where they
/// are not read. The caller pays for the edge; a spline pays for its pieces here.
fn ahead(
    body: &Brep,
    e: EdgeId,
    [from, to]: [&Plane; 2],
    up: bool,
    meter: &mut Meter<'_>,
) -> Result<Option<[HeightReach; 2]>, LocalError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(Edge::shape) else {
        return Ok(None);
    };
    let fine = READ * body.resolution().zone().mm();
    let mut over = |p: &Plane| {
        let (o, z) = (p.frame().origin(), p.frame().z());
        let along = z.as_vec().dot(from.frame().z().as_vec()) > 0.0;
        let read = meter.walk(|b, stop| curve.heights_over(*interval, o, z, fine, b, stop))?;
        Ok::<_, LocalError>(read.map(|h| {
            if along == up {
                h
            } else {
                HeightReach {
                    least: -h.most,
                    most: -h.least,
                }
            }
        }))
    };
    let (Some(gone), Some(left)) = (over(from)?, over(to)?) else {
        return Ok(None);
    };
    Ok(Some([gone, left]))
}

/// What [`walls_passed`] finds.
#[derive(Debug, Default)]
pub(crate) struct Passed {
    /// The face behind the wall is level with the moved one ([`Pick::level_behind`]), and the new plane is
    /// surely past it: the wall turns round. Each with its level faces.
    pub(crate) turned: BTreeMap<FaceId, BTreeSet<FaceId>>,
    /// The face behind crosses the way and a fold ends in the wall ([`fold_ends_in`]): the replacement and the
    /// swept space carry one side of the fold over the other's place, or run on past the part's side.
    pub(crate) used_up: BTreeSet<FaceId>,
}

/// The flat walls beside the flat face `f` that it passes whole on its way to the plane `to`
/// (module docs, "A wall passed whole"): every edge of one but those it shares with `f` ends
/// before the new plane or on it. Not one with an edge on a face of `moved`, which goes along.
///
/// Each edge looked at costs a unit and polls the stop; a halt is an error, never a miss. A wall is read up to
/// the first edge that is not passed; a face that turns, or stays where it is, costs nothing.
pub(crate) fn walls_passed(
    body: &Brep,
    f: FaceId,
    to: &Plane,
    moved: &BTreeSet<FaceId>,
    meter: &mut Meter<'_>,
) -> Result<Passed, LocalError> {
    let mut passed = Passed::default();
    // A turned or tilted face ends on what it meets ([`crate::replace_faces_unread`]).
    let turns = |p: &Plane| !same_way(p.frame().z().as_vec(), to.frame().z().as_vec());
    let Some(from) = flat(body, f).filter(|p| !turns(p)) else {
        return Ok(passed);
    };
    let ways = ways(from, to);
    if ways.is_empty() {
        return Ok(passed);
    }
    let Some(pick) = Pick::read(body, f, meter)? else {
        return Ok(passed);
    };
    for &w in &pick.beside {
        let Some(wall) = body.face(w) else { continue };
        if moved.contains(&w) || !matches!(wall.surface(), Surface::Plane(_)) {
            continue;
        }
        for &up in &ways {
            let Some((behind, far)) = passed_whole(body, &pick, wall, (to, up), meter)? else {
                continue;
            };
            let mut goes_along = false;
            for e in far.iter().filter_map(|&e| body.edge(e)) {
                meter.spend(looks(e))?;
                goes_along |= e.fins().any(|x| moved.contains(&x.face));
            }
            if goes_along {
                break;
            }
            match behind {
                Behind::Level(levels) if ways.len() == 1 => {
                    passed.turned.insert(w, levels);
                }
                Behind::Crosses
                    if fold_ends_in(body, w, &far, (pick.from, up, pick.goes_out(up)), meter)? =>
                {
                    passed.used_up.insert(w);
                }
                Behind::Level(_) | Behind::Crosses => {}
            }
        }
    }
    Ok(passed)
}

/// What is behind a wall whose own end a moved face comes to.
enum Behind {
    /// These faces, level with the moved one and surely passed.
    Level(BTreeSet<FaceId>),
    /// A face that crosses the way.
    Crosses,
}

/// What `pick`, moved to the plane `to` along its normal (`up`) or against it, has behind the wall `wall`,
/// where its edges that are none of the face's may all end by the new plane, and those edges; `None` at the
/// first that surely does not.
fn passed_whole(
    body: &Brep,
    pick: &Pick<'_>,
    wall: Face<'_>,
    (to, up): (&Plane, bool),
    meter: &mut Meter<'_>,
) -> Result<Option<(Behind, BTreeSet<EdgeId>)>, LocalError> {
    let w = wall.id();
    let mut far = BTreeSet::new();
    let zone = body.resolution().zone().mm();
    let (mut off, mut surely_off, mut level, mut short) = (false, false, true, true);
    let mut levels = BTreeSet::new();
    for u in wall.uses() {
        meter.spend(1)?;
        let e = u.edge().id();
        if pick.own.contains(&e) || !far.insert(e) {
            continue;
        }
        let Some([gone, left]) = ahead(body, e, [pick.from, to], up, meter)? else {
            return Ok(None);
        };
        // An edge that runs up from the face starts on it.
        if left.most.lo > zone || gone.most.hi <= 0.0 {
            return Ok(None);
        }
        // Off the face altogether, it leads to the face behind the wall: one level with the moved
        // face, which the moved plane never comes to. Any other would end the face there.
        if gone.least.hi > zone {
            off = true;
            surely_off |= gone.least.lo > zone;
            match body.edge(e) {
                Some(x) if pick.level_behind(body, w, x)? => levels.extend(behind(x, w)),
                _ => level = false,
            }
        }
        short &= left.most.hi < 0.0;
    }
    Ok(match (off, level) {
        (true, false) => Some((Behind::Crosses, far)),
        (true, true) if surely_off && short => Some((Behind::Level(levels), far)),
        _ => None,
    })
}

/// Whether edge `e` of `body` may have points past the zone on both sides of the plane `at`:
/// `false` only where its heights over the plane, enclosed ([`scx_curve::Curve::heights_over`]:
/// closed forms on a line, a circle and an ellipse, hulls on every other curve), prove it has none.
/// A halt is an error, never an answer.
fn crosses(
    body: &Brep,
    e: EdgeId,
    at: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let (o, z) = (at.frame().origin(), at.frame().z());
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let fine = READ * zone;
    let read = curve.heights_over(*interval, o, z, fine, budget, stop)?;
    Ok(read.is_none_or(|h| h.most.hi > zone && h.least.lo < -zone))
}

/// Whether the two faces across edge `e` of `body` are tangent along it, as a round is to what it
/// runs into. Proved ([`tangent_all_along`]) where both faces' normals can be read so, and an
/// edge it cannot decide counts as a rail. Where they cannot (a swept or an offset face), read
/// at stations and owed ([`Owed::TangentSampled`]), whichever way it comes out. A halt is an error, never an answer.
fn is_rail(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let read = if proof_reads(body, e) {
        tangent_all_along(body, e, SMOOTH, budget, cx.stop)
            .map(|t| !matches!(t, Tangency::NotTangent { .. }))
    } else {
        cx.scratch.owe(Owed::TangentSampled, None);
        tangent_sampled(body, e, SMOOTH, budget, cx.stop).map(|t| t != Some(false))
    };
    read.map_err(|e| match e {
        BodyqError::Cancelled => LocalError::Stopped,
        e => LocalDefect::Tangency(e).into(),
    })
}

/// Whether the face `piece` of a cut's result, a piece of the space's side on a wall, is the foot of a boss
/// that stands on that wall: it is bounded by one of `feet`, the edges of the wall's inner loops.
/// The wall has material all round such a loop, so a piece past the wall's own end reaches none.
fn stands_on(made: &Brep, piece: FaceId, feet: &BTreeSet<EdgeId>) -> bool {
    made.face(piece)
        .is_some_and(|g| g.uses().any(|u| feet.contains(&u.edge().id())))
}

/// Whether every space but the one at `own` stays clear of the face `wall` of `body`. One that comes
/// to it can open a loop in it, or lead material on from there past the wall's end, and what is
/// left of the loop then says nothing of the wall.
fn keeps_clear(body: &Brep, wall: FaceId, spaces: &[Space], own: usize) -> bool {
    let zone = body.resolution().zone().mm();
    body.face(wall)
        .and_then(Face::bounding_box)
        .is_some_and(|at| clear_of(&at, spaces, own, zone))
}

/// Whether every space but the one at `own` stays clear of the box `at`.
fn clear_of(at: &Extent3d, spaces: &[Space], own: usize, zone: f64) -> bool {
    let mut others = spaces.iter().enumerate().filter(|&(i, _)| i != own);
    others.all(|(_, s)| {
        s.body
            .bounding_box()
            .is_some_and(|b| b.min_distance(at) > 2.0 * zone)
    })
}

/// The box of the foot of the boss that `end` is the end of, where that foot runs all round it in one
/// face: a hole of that face is bounded by the walls at `end`'s outline, all of them and no other face.
fn stands_in(body: &Brep, end: Face<'_>) -> Option<Extent3d> {
    let across = |l: Loop<'_>| -> BTreeSet<FaceId> {
        let own = l.face().id();
        l.uses()
            .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
            .filter(|&n| n != own)
            .collect()
    };
    let walls = end.loops().next().map(across)?;
    let &wall = walls.first()?;
    beside(body, wall)
        .into_iter()
        .filter(|g| *g != end.id() && !walls.contains(g))
        .filter_map(|g| body.face(g))
        .find_map(|g| {
            let foot = g
                .loops()
                .find(|&l| across(l) == walls && l.record().is_outer(g.surface()) == Some(false))?;
            let mut boxes = foot.uses().map(|u| u.edge().bounding_box());
            let first = boxes.next()??;
            boxes.try_fold(first, |all, b| Some(all.union(b?)))
        })
}

/// Whether the face across `edge` runs the way the moved face goes: into the material where the
/// move cuts (`add` false), out of it where it adds. One that cannot be read counts as doing so.
fn runs_along(body: &Brep, edge: EdgeId, add: bool) -> bool {
    match convex_mid(body, edge, SMOOTH) {
        Ok(Convexity::Convex) => !add,
        Ok(Convexity::Concave) => add,
        Ok(Convexity::Tangent) => false,
        _ => true,
    }
}

/// The faces of a Boolean's result that hold a piece of the tool's faces `of`: made of one, or one
/// of the body's that took such a piece in. What else such a face holds is not told apart, so while
/// it stands the piece is read as standing.
fn made_of(changes: &EntityChanges<FaceId>, of: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let tool = scx_brep::Operand::from_raw(1);
    let named = |o: &Origin| matches!(o, Origin::Operand(op, Entity::Face(f)) if *op == tool && of.contains(f));
    let created = changes.created.iter();
    let merged = changes.merged.iter();
    created
        .filter(|(_, os)| os.iter().any(named))
        .map(|c| c.0)
        .chain(
            merged
                .filter(|m| m.taken.iter().any(named))
                .map(|m| m.survivor),
        )
        .collect()
}

/// Whether `changes` touch one of `faces`.
fn touches(changes: &EntityChanges<FaceId>, faces: &BTreeSet<FaceId>) -> bool {
    let named = |o: &Origin| matches!(o, Origin::Face(f) if faces.contains(f));
    changes.replaced.iter().any(|r| faces.contains(&r.0))
        || changes.removed.iter().any(|f| faces.contains(f))
        || changes.split.iter().any(|s| faces.contains(&s.from))
        || changes.created.iter().any(|c| c.1.iter().any(named))
        || changes.merged.iter().any(|m| {
            faces.contains(&m.survivor)
                || m.absorbed.iter().any(|f| faces.contains(f))
                || m.taken.iter().any(named)
        })
}

/// Whether a sweep that made `changes` took a wall away of which the move leaves surely less than the
/// resolution ([`leaves_less`]), `with` and `spaces` in one order. The faces the sweep passed may stand as
/// they were, the foot of that wall now an edge of the moved face, and the replacement has no wall to put
/// there. One that keeps the resolution or more, or may by its rounding, is no such wall though the Boolean
/// made it one with its foot: the replacement keeps it (D190).
///
/// Read against the moved faces beside the wall: each has to shorten it ([`shortens`]), and one that is pushed
/// may not go past its foot ([`pushed_past_a_foot`], read once for each moved face, however many walls beside it
/// are gone). A unit for each moved face and for each face gone, and what finding and reading the faces beside a
/// wall gone costs.
///
/// # Errors
///
/// The stop, or the budget spent.
fn takes_away(
    body: &Brep,
    changes: &EntityChanges<FaceId>,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    meter.spend(with.len())?;
    let moves: BTreeMap<FaceId, (&Surface, bool)> = with
        .iter()
        .zip(spaces)
        .map(|((f, to), space)| (*f, (to, space.add)))
        .collect();
    any_used_up(body, &changes.removed, &moves, meter)
}

/// [`takes_away`] of the faces `gone`, for the moved faces `moves`, each with where it goes and whether it adds.
fn any_used_up(
    body: &Brep,
    gone: &[FaceId],
    moves: &BTreeMap<FaceId, (&Surface, bool)>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let (mut flat, mut pushed) = (BTreeMap::new(), BTreeMap::new());
    for &gone in gone {
        meter.spend(1)?;
        let Some(wall) = body.face(gone).filter(|_| !moves.contains_key(&gone)) else {
            continue;
        };
        // A plane runs on past its face: one of a face elsewhere says nothing of this wall.
        let mut used_up = false;
        for f in beside_paid(body, gone, meter)? {
            meter.spend(1)?;
            let Some(&(to, add)) = moves.get(&f) else {
                continue;
            };
            // Where one of them may lengthen the wall, it is not known to be gone.
            let Surface::Plane(plane) = to else {
                used_up = false;
                break;
            };
            let from = match (flat.get(&f), body.face(f)) {
                (Some(&read), _) => read,
                (None, Some(face)) => *flat.entry(f).or_insert(meter.flat(face)?),
                (None, None) => None,
            };
            let past = |meter: &mut Meter<'_>, pushed: &mut BTreeMap<FaceId, bool>| {
                if let Some(&read) = pushed.get(&f) {
                    return Ok(read);
                }
                let read = pushed_past_a_foot(body, (f, to), meter)?;
                pushed.insert(f, read);
                Ok::<_, LocalError>(read)
            };
            if !shortens(body, wall, from, add, meter)? || past(meter, &mut pushed)? {
                used_up = false;
                break;
            }
            used_up = used_up || leaves_less(body, wall, (f, plane), add, meter)?;
        }
        if used_up {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the whole of `wall` surely lies on the side of a face beside it that this face moves over: behind a
/// face that cuts, before one that adds (`add`). `from` is that face's outward plane, as [`Meter::flat`] reads it. What a move away from the wall does to it is to lengthen it,
/// as with the walls of a pocket moved together. What lies on the other side is less than the resolution, measured
/// in the wall. Where a height is not read the answer is no.
///
/// A unit for each edge of the wall, and what a spline's heights cost.
fn shortens(
    body: &Brep,
    wall: Face<'_>,
    from: Option<(Point3, Vec3, f64)>,
    add: bool,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some((from, out, _)) = from else {
        return Ok(false);
    };
    let Some((z, [steep, _])) = out
        .normalized()
        .and_then(|z| Some((z, steepness(wall, z)?)))
    else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    for u in wall.uses() {
        meter.spend(1)?;
        match over(u.edge(), (from, z), add, FINE * zone, meter)? {
            Some([[least, _], _]) if least > -zone * steep => {}
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether the face moved as `moved` says is pushed along its own normal and may go past a foot of the walls
/// beside it ([`feet`]). Only a turn may cut on into what they stand on ([`crate::AtPlate`]).
fn pushed_past_a_foot(
    body: &Brep,
    moved: (FaceId, &Surface),
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let with = [(moved.0, moved.1.clone())];
    if crate::motion::tilts(body, &with, meter)? {
        return Ok(false);
    }
    let own = with_beside(body, &with, meter)?;
    Ok(!feet(body, moved, &own, false, meter)?.kept)
}

/// Whether the use `old` runs straight and the uses `first` and then `rest` go from its start to its end
/// beside it, every point of each surely within `tol` of the straight piece between its ends: one edge at the
/// resolution, whatever curves say so and however often it is divided. That none turns back on the way is not
/// read. Takes from `rest` what it reads. Heights that are not read are a no.
///
/// A unit for each edge read, and what a spline's heights cost.
///
/// # Errors
///
/// The stop, or the budget spent.
fn runs_as<'a>(
    old: Use<'_>,
    first: Use<'a>,
    rest: &mut impl Iterator<Item = Use<'a>>,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let (from, to) = (old.start().point(), old.end().point());
    let long = from.distance(to);
    let side = (to - from)
        .normalized()
        .and_then(|way| Frame::toward_first(from, way.as_vec(), &[Vec3::X, Vec3::Y]));
    let Some(side) = side else {
        return Ok(false);
    };
    let mut beside = |u: Use<'_>| {
        meter.spend(1)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(false);
        };
        // The most it is off that piece, across it and, past an end, along it.
        let mut off = 0.0;
        for (axis, end) in [(side.x(), 0.0), (side.y(), 0.0), (side.z(), long)] {
            let read = meter
                .walk(|b, stop| curve.heights_over(*interval, from, axis, READ * tol, b, stop))?;
            let Some(h) = read else {
                return Ok(false);
            };
            off = fmath::hypot(off, (-h.least.lo).max(h.most.hi - end).max(0.0));
        }
        Ok::<_, LocalError>(off <= tol)
    };
    if !beside(old)? || first.start().point().distance(from) > tol {
        return Ok(false);
    }
    let mut now = first;
    loop {
        if !beside(now)? {
            return Ok(false);
        }
        if now.end().point().distance(to) <= tol {
            return Ok(true);
        }
        let Some(next) = rest.next() else {
            return Ok(false);
        };
        now = next;
    }
}

/// The moved face that keeps `made` from being a move that stops at the plate; None where the move took of the
/// moved faces' own walls alone and what they stand on is whole: no moved face goes past a foot ([`feet`]), and
/// every face of `body` but those of `with` and the ones beside them has in `made` the edges it had, or straight
/// ones in their places ([`runs_as`]). A record written again is no change here.
///
/// Named is one that surely went past a foot that was opened or cut short there ([`opened`]), else one whose plane passes a
/// foot, else one of which that is not read, else one whose walls stand on a face that changed, else any; of
/// several the least id, so that the order asked does not tell. The plane alone may pass a foot the face does not
/// come to, as where a wall of the block runs on as the plate's own side.
///
/// # Errors
///
/// The stop, or the budget spent.
pub(crate) fn past_the_plate(
    body: &Brep,
    made: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<Option<FaceId>, LocalError> {
    let own = with_beside(body, with, meter)?;
    let mut moved = BTreeMap::new();
    let mut cut: Option<FaceId> = None;
    for (f, to) in with {
        let feet = feet(body, (*f, to), &own, true, meter)?;
        for (&plate, on) in &feet.on {
            for &(foot, past) in on {
                if past && opened(body, made, (plate, foot), meter)? != Some(false) {
                    cut = Some(cut.map_or(*f, |g| g.min(*f)));
                }
            }
        }
        moved.insert(*f, feet);
    }
    let named = |is: &dyn Fn(&Feet) -> bool| moved.iter().find(|(_, at)| is(at)).map(|(f, _)| *f);
    let named_first = cut
        .or_else(|| named(&|at| at.on.values().flatten().any(|foot| foot.1)))
        .or_else(|| named(&|at| !at.kept));
    if named_first.is_some() {
        return Ok(named_first);
    }
    for f in body.faces_by(|n| meter.spend(n))? {
        meter.spend(1)?;
        if !own.contains(&f.id()) && !stands(f, made, meter)? {
            return Ok(named(&|at| at.on.contains_key(&f.id())).or_else(|| named(&|_| true)));
        }
    }
    Ok(None)
}

/// The faces of `with` and the ones beside them, their edges paid for.
fn with_beside(
    body: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut own = BTreeSet::new();
    for (f, _) in with {
        own.insert(*f);
        own.extend(beside_paid(body, *f, meter)?);
    }
    Ok(own)
}

/// Each moved face that surely went past a foot of its walls ([`feet`]) with the face that foot is on, where the
/// cut is inside the outline of the foot and no edge of that face tells of it: all its feet on the face are edges
/// of it in `made` from end to end as they were, and one it went past has the side of the cut across it now
/// ([`opened`]). Where a height is not read no cut is told. What the other moved faces do has no say.
///
/// A unit for each foot on such a face, and for each face at it.
///
/// # Errors
///
/// The stop, or the budget spent.
pub(crate) fn cuts_inside_feet(
    body: &Brep,
    made: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<BTreeSet<(FaceId, FaceId)>, LocalError> {
    let own = with_beside(body, with, meter)?;
    let mut cuts = BTreeSet::new();
    for (f, to) in with {
        let feet = feet(body, (*f, to), &own, true, meter)?;
        'plates: for (plate, on) in feet.on {
            if on.iter().all(|foot| !foot.1) {
                continue;
            }
            let mut cut = false;
            for (foot, past) in on {
                let Some(open) = opened(body, made, (plate, foot), meter)? else {
                    continue 'plates;
                };
                cut |= past && open;
            }
            if cut {
                cuts.insert((*f, plate));
            }
        }
    }
    Ok(cuts)
}

/// Whether the material beside the face `plate` at its edge `foot` is on the other side in `made`: what stood on
/// the edge is gone, and the side of a cut goes down from it. Read from the normals out of the faces across the
/// edge, at its middle, before and after: those of a wall and of the cut under it are opposite, whatever ids the
/// faces have. None where `made` has not that edge of `plate` between the ends it had, and no where a normal is
/// not read. A unit, one for each face at the edge before and after, and what the normals cost.
///
/// # Errors
///
/// The stop, or the budget spent.
fn opened(
    body: &Brep,
    made: &Brep,
    (plate, foot): (FaceId, EdgeId),
    meter: &mut Meter<'_>,
) -> Result<Option<bool>, LocalError> {
    meter.spend(1)?;
    let (Some(was), Some(is)) = (body.edge(foot), made.edge(foot)) else {
        return Ok(None);
    };
    if was.start().id() != is.start().id() || was.end().id() != is.end().id() {
        return Ok(None);
    }
    meter.spend(was.fins().len() + is.fins().len())?;
    if is.fins().all(|x| x.face != plate) {
        return Ok(None);
    }
    let Some(at) = was.middle() else {
        return Ok(Some(false));
    };
    let mut across = |b: &Brep, e: Edge<'_>| {
        let mut other = e.fins().map(|x| x.face).filter(|&g| g != plate);
        let (Some(g), None) = (other.next(), other.next()) else {
            return Ok(None);
        };
        meter.normal(b, g, at)
    };
    let (Some(out), Some(now)) = (across(body, was)?, across(made, is)?) else {
        return Ok(Some(false));
    };
    Ok(Some(out.dot(now) < 0.0))
}

/// Whether the face `f` has in `made` the edges it had, or straight ones in their places ([`runs_as`]). A unit
/// for each loop and each edge of it that is read.
///
/// # Errors
///
/// The stop, or the budget spent.
fn stands(f: Face<'_>, made: &Brep, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
    let Some(now) = made.face(f.id()) else {
        return Ok(false);
    };
    if f.loops().len() != now.loops().len() {
        return Ok(false);
    }
    let tol = made.resolution().zone().mm();
    for (was, is) in f.loops().zip(now.loops()) {
        meter.spend(1)?;
        let mut after = is.uses();
        for u in was.uses() {
            meter.spend(1)?;
            let stands = match after.next() {
                Some(v) if v.edge().id() == u.edge().id() => true,
                Some(v) => runs_as(u, v, &mut after, tol, meter)?,
                None => false,
            };
            if !stands {
                return Ok(false);
            }
        }
        if after.next().is_some() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The least and the greatest sine of the angle between `to`, the normal of a plane, and one of `wall`'s, over all
/// of the wall: how much of a length on the wall away from that plane is height over it. None where the wall may
/// lie level with the plane, or its normals are not read.
fn steepness(wall: Face<'_>, to: UnitVec3) -> Option<[f64; 2]> {
    let (normal, half) = wall.surface().normal_cone_over(wall.uv_box()?)?;
    let z = to.as_vec();
    let (across, level) = (normal.cross(z).length(), normal.dot(z).abs());
    let (cos, sin) = (fmath::cos(half), fmath::sin(half));
    let least = (across * cos - level * sin) / normal.length() - ROUNDED;
    // A bound only where the angle does not turn through a right one within the cone: 1 is one always.
    let most = if level * cos > across * sin {
        ((across * cos + level * sin) / normal.length() + ROUNDED).min(1.0)
    } else {
        1.0
    };
    (least > ROUNDED).then_some([least, most])
}

/// The least and the greatest height of `edge` over the plane at `o` across `z`, counted along that or, not `up`,
/// against it, each as the two ends of a range it is surely in. None where they are not read, as for an edge collapsed to a point.
fn over(
    edge: Edge<'_>,
    (o, z): (Point3, UnitVec3),
    up: bool,
    tol: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<[[f64; 2]; 2]>, LocalError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let read = meter.walk(|b, stop| curve.heights_over(*interval, o, z, tol, b, stop))?;
    Ok(read.map(|h| {
        let (least, most) = (h.least, h.most);
        if up {
            [[least.lo, least.hi], [most.lo, most.hi]]
        } else {
            [[-most.hi, -most.lo], [-least.hi, -least.lo]]
        }
    }))
}

/// Whether the moved face `f` on the plane `to` surely leaves less than the resolution of `wall`, measured in
/// the wall away from that plane: what of its outline stands on the side the face leaves (under a face that
/// cuts, over one that adds, `add`), at its highest over the plane, on the least slope the wall may have to it.
/// Both are enclosed, for every kind of surface and curve, and where one is not read the answer is no.
///
/// A unit for each edge of the wall, and what a spline's heights cost.
fn leaves_less(
    body: &Brep,
    wall: Face<'_>,
    (f, to): (FaceId, &Plane),
    add: bool,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some(out) = outward(body, f)? else {
        return Ok(false);
    };
    let along = to.frame().z().as_vec().dot(out);
    let on = (to.frame().origin(), to.frame().z());
    let Some([steep, _]) = steepness(wall, on.1).filter(|_| along.abs() > SQUARE) else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    let up = (along > 0.0) == add;
    for u in wall.uses() {
        meter.spend(1)?;
        // A height that is not a number is under nothing.
        match over(u.edge(), on, up, FINE * zone, meter)? {
            Some([_, [_, most]]) if most < zone * steep => {}
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// What is read of the feet of the walls beside a moved face, where it goes ([`feet`]).
#[derive(Default)]
struct Feet {
    /// Whether it surely goes past none of them by more than the resolution. False where one is not read.
    kept: bool,
    /// The faces they are on, each with its feet, and of each foot whether the plane it goes to surely passes some
    /// of it by more than the resolution. An edge that two of the walls share is there once for each.
    on: BTreeMap<FaceId, Vec<(EdgeId, bool)>>,
}

/// How the moved face `f` on the surface `to` ends at the feet of the walls beside it: a foot is an edge a wall
/// shares with a face not of `own`. What it goes past one by is measured in the wall. Where the face goes past
/// one it cuts a pit into what the wall stands on, inside the outline of its foot, and every edge round that
/// stays. The face, the surface and the walls may be flat nets; where one is not read the face is not said to
/// keep over its feet, nor to go past one. All feet are read where `all`, else those up to the first it is not
/// known to keep over.
///
/// A unit for each loop of the walls and each face at each of their edges, and what a spline's heights cost.
fn feet(
    body: &Brep,
    (f, to): (FaceId, &Surface),
    own: &BTreeSet<FaceId>,
    all: bool,
    meter: &mut Meter<'_>,
) -> Result<Feet, LocalError> {
    let zone = body.resolution().zone().mm();
    // How far a net may lie off the plane it is read as.
    let off = READ * zone;
    let mut feet = Feet::default();
    let Some(face) = body.face(f) else {
        return Ok(feet);
    };
    let Some((from, out, _)) = meter.flat(face)? else {
        return Ok(feet);
    };
    let mut pay = |n: u64| meter.pay(n);
    let Some((o, n)) = crate::motion::plane_by(to, off, &mut pay)? else {
        return Ok(feet);
    };
    let Some(z) = n
        .normalized()
        .filter(|z| z.as_vec().dot(out).abs() > SQUARE)
    else {
        return Ok(feet);
    };
    let along = z.as_vec().dot(out);
    feet.kept = true;
    for wall in beside_paid(body, f, meter)?
        .into_iter()
        .filter_map(|g| body.face(g))
    {
        let steep = steepness(wall, z);
        for l in wall.loops() {
            meter.spend(1)?;
            for u in l.uses() {
                meter.spend(u.edge().fins().len())?;
                let on: BTreeSet<FaceId> = u
                    .edge()
                    .fins()
                    .map(|x| x.face)
                    .filter(|g| !own.contains(g))
                    .collect();
                if on.is_empty() {
                    continue;
                }
                // The side of the face the foot is on, which it has to keep.
                let up = (along > 0.0) == ((u.start().point() - from).dot(out) > 0.0);
                let least = over(u.edge(), (o, z), up, FINE * zone, meter)?.map(|h| h[0]);
                let keeps = match (least, steep) {
                    (Some([least, _]), Some([steep, _])) => least - off >= -zone * steep,
                    _ => false,
                };
                let mut past = false;
                if !keeps {
                    feet.kept = false;
                    if !all {
                        return Ok(feet);
                    }
                    // No length in a wall is shorter than its height.
                    let steep = steep.map_or(1.0, |s| s[1]);
                    past = least.is_some_and(|[_, most]| most + off < -zone * steep);
                }
                for g in on {
                    feet.on.entry(g).or_default().push((u.edge().id(), past));
                }
            }
        }
    }
    Ok(feet)
}

/// `body` with its plane faces moved onto the planes `with`, where one of them passes through
/// or lands on a face it is not beside; `None` where none does, or the space it sweeps is not
/// made (module docs).
///
/// # Errors
///
/// [`MoveRefusal::Separates`] where the move would cut the body into more pieces than it has,
/// [`MoveRefusal::NoSolid`] where it leaves nothing,
/// [`MoveRefusal::Touches`] (or a face's loops touching, as
/// [`replace_faces`](crate::replace_faces)) where it would
/// leave the body meeting itself along a line or at a point, [`MoveRefusal::SweepsOverlap`]
/// where an added and a cut space overlap and the faces' targets do not say what is there,
/// [`MoveRefusal::PassesEnd`] where a face would go past the floor of a hole in it or the foot of a
/// wall at its outline that is no boss's, [`MoveRefusal::StepLost`] where a step of the resolution beside a
/// moved face would go unsaid,
/// [`LocalError::Stopped`] when the stop flag was set, [`LocalError::Boolean`] where a space
/// is made and its Boolean fails, and the defects of the body read.
pub fn moved_through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<K>>, LocalError> {
    let mut search = Search::new(cx.budget());
    Ok(
        match read_through(body, with, Apart::Counted, &mut search, cx)? {
            Swept::Made(done) => Some(*done),
            Swept::Clear | Swept::Unread => None,
        },
    )
}

/// What becomes of the closed shells apart from the moved faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Apart {
    /// They are passed as any other face is.
    Counted,
    /// They are left to the caller, who puts right what the move passed of them: only for one
    /// that hands the body it then makes to [`crate::without_engulfed`]. Without that a hollow
    /// the move passed whole would stay, in the air.
    Left,
    /// As [`Apart::Left`], on a body whose flat nets were read as planes. A sweep not made goes to
    /// the replacement on the nets themselves, which can't always run their walls on, so a wall
    /// near by is asked of the Boolean whether or not it is told clear.
    LeftOfNets,
}

/// [`moved_through`], saying where it makes no body whether the way is clear. The search round the moved
/// faces ([`walls_passed`]) is paid for from `search`, its cost noted here once, whichever way out.
pub(crate) fn read_through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    search: &mut Search,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let (since, before) = (cx.scratch.unreported(), search.budget.used());
    let made = through(body, with, apart, search, cx);
    cx.scratch.note_unreported(search.budget.used() - before);
    let mut done = made?;
    // What the reading cost goes with the body it made. Where the move is left to the caller it
    // stays with the scratch, for the caller's own report.
    if let Swept::Made(done) = &mut done {
        done.report.work += cx.scratch.take_unreported(since);
    }
    Ok(done)
}

/// `body` with its plane faces moved onto the planes `with`, some of them beside one another
/// (module docs, "Faces beside one another"). Decided before the move is made: a space that comes
/// on a face not beside the one that sweeps it, or on the space of a face it passes, is asked of
/// the Boolean, and where that changes such a face the spaces are the move.
fn in_turn<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    search: &mut Search,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let flat = with.iter().all(|(f, to)| {
        matches!(to, Surface::Plane(_))
            && matches!(body.face(*f).map(Face::surface), Some(Surface::Plane(_)))
    });
    // `scx-offset`'s sweep reads the crossings of such faces itself.
    if !flat || apart == Apart::Counted && search.ends.is_empty() {
        return Ok(Swept::Unread);
    }
    let zone = cx.doc.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    let loose = crate::engulfed::loose(body, &moved);
    // A face that passes a wall whole goes last: its own move turns the wall round, which no step
    // between makes.
    let (mut first, mut last) = (Vec::with_capacity(with.len()), Vec::new());
    let mut passed = BTreeSet::new();
    for (f, to) in turns(body, with)?.into_iter().filter_map(|i| with.get(i)) {
        let Surface::Plane(q) = to else {
            return Ok(Swept::Unread);
        };
        let turned = search.turned((body, *f, q), &moved, cx.stop)?;
        let at = if turned.is_empty() {
            &mut first
        } else {
            &mut last
        };
        at.push((*f, to.clone()));
        passed.extend(turned);
    }
    first.append(&mut last);
    let none = BTreeSet::new();
    let level = if search.ends.is_empty() {
        BTreeMap::new()
    } else {
        pieces_of_one(
            body,
            &mut first,
            zone,
            &mut Meter::new(&mut search.budget, cx.stop),
        )?
    };
    let with = first;
    let with = with.as_slice();
    let mut spaces: Vec<Space> = Vec::with_capacity(with.len());
    let mut rooms: Vec<Extent3d> = Vec::with_capacity(with.len());
    let mut mouth = false;
    let mut so_far: Option<Brep> = None;
    let mut size = largest_coordinate(body.bounding_box());
    // One grant for every wall read near a space and every outline still to move, over all the turns.
    let mut read = cx.budget();
    for (i, (f, to)) in with.iter().enumerate() {
        let on = so_far.as_ref().unwrap_or(body);
        let sides = Sides {
            ends: &search.ends,
            level: level.get(f).unwrap_or(&none),
        };
        let Some(mut s) = space(on, *f, to, (None, sides), &mut search.budget, cx)? else {
            return Ok(Swept::Unread);
        };
        let Some(room) = s.body.bounding_box() else {
            return Ok(Swept::Unread);
        };
        size = size.max(largest_coordinate([room]));
        mouth |= on.face(*f).is_some_and(|face| match face.surface() {
            Surface::Plane(p) => {
                let (from, z) = (p.frame().origin(), p.frame().z().as_vec());
                passes_mouth(on, *f, from, z, room.span_along(from, z), zone)
            }
            _ => false,
        });
        s.may_stand(&search.ends);
        // A step wall of a face moved before is no face of the body.
        s.lies.retain(|_, g| body.face(*g).is_some());
        let next = beside(on, *f);
        let near = |g: FaceId| !moved.contains(&g) && !next.contains(&g) && !loose.contains(&g);
        let way = (*f, to, room, size);
        passed.extend(walls_met(body, &s.body, way, near, apart, &mut read, cx)?);
        for ((g, _), other) in with.iter().zip(&rooms) {
            if !next.contains(g)
                && !other.are_disjoint(&room, least_gap(body, *f, *g, size))
                && passes(
                    body,
                    with,
                    *f,
                    *g,
                    size,
                    &mut Meter::new(&mut search.budget, cx.stop),
                )? == Some(true)
            {
                passed.extend([*f, *g]);
            }
        }
        spaces.push(s);
        rooms.push(room);
        if i + 1 == with.len() {
            break;
        }
        // The pieces of one face move as one, after the last of them.
        let one = level.get(f).unwrap_or(&none);
        if with.get(i + 1).is_some_and(|next| one.contains(&next.0)) {
            continue;
        }
        let from = i.saturating_sub(one.len());
        let step = with.get(from..=i).unwrap_or_default();
        match replace_step(on, step, cx) {
            Ok((done, least)) => {
                cx.scratch.note_unreported(done.report.work);
                // A corner the resolution off another loop's side stays two with it (D190). The
                // Boolean with the spaces, which reads such a gap at its coincidence reach, would
                // make them one, so the replacement makes the move (row PF11531).
                if !least.is_disjoint(&changed(&done)) {
                    return Ok(Swept::Unread);
                }
                let later = with.iter().skip(i + 1).map(|w| w.0);
                let before = read.used();
                let hair = left_a_hair(on, later, &done, &mut read, cx.stop);
                cx.scratch.note_unreported(read.used() - before);
                if hair? {
                    return Ok(Swept::Unread);
                }
                so_far = Some(done.body);
            }
            Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                return Err(e);
            }
            Err(_) => return Ok(Swept::Unread),
        }
    }
    let stops = !search.ends.is_empty();
    if !stops && !mouth && passed.is_empty() {
        return Ok(Swept::Unread);
    }
    off_loose_lumps(body, &moved, &mut spaces, cx)?;
    // An overlap the targets do not settle: the replacement is made, and refused if it crosses.
    let Some(order) = order(body, &spaces, cx)? else {
        return Ok(Swept::Unread);
    };
    let to = with
        .iter()
        .zip(&rooms)
        .filter_map(|((f, to), room)| match to {
            Surface::Plane(q) => Some((*f, q, *room)),
            _ => None,
        });
    let steps = Steps::near(body, to, &mut Meter::new(&mut search.budget, cx.stop))?;
    let made = summed(body, &spaces, order, cx).map_err(|e| steps.named(e))?;
    let Some((made, stands)) = made else {
        return Ok(Swept::Unread);
    };
    // The sweep runs through what is loose too: where it changes that, its body is the one.
    passed.extend(&loose);
    if !stops
        && !touches(&made.changes.faces, &passed)
        && (!mouth || stands.none())
        && !takes_away(
            body,
            &made.changes.faces,
            with,
            &spaces,
            &mut Meter::new(&mut search.budget, cx.stop),
        )
        .inspect_err(|_| cx.scratch.note_unreported(made.report.work))?
    {
        cx.scratch.note_unreported(made.report.work);
        return Ok(Swept::Unread);
    }
    let steps = (&steps, &mut *search.budget);
    sound(body, made, stands.past(), with, &spaces, steps, cx).map(|d| Swept::Made(Box::new(d)))
}

/// Puts the pieces of one plane that touch along an edge and go onto one plane next to one another in `with`: for each such
/// piece the others.
///
/// # Errors
///
/// As [`Meter::spend`]: a unit for each face asked, and for each face beside one.
fn pieces_of_one(
    body: &Brep,
    with: &mut Vec<(FaceId, Surface)>,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<FaceId, BTreeSet<FaceId>>, LocalError> {
    let targets: BTreeMap<FaceId, Surface> = with.iter().cloned().collect();
    let one = |a: Option<&Surface>, b: Option<&Surface>| match (a, b) {
        (Some(Surface::Plane(a)), Some(Surface::Plane(b))) => {
            let (m, n) = (a.frame().z().as_vec(), b.frame().z().as_vec());
            (same_way(m, n) || same_way(m, -n))
                && (b.frame().origin() - a.frame().origin()).dot(m).abs() <= zone
        }
        _ => false,
    };
    let at = |f: &FaceId| body.face(*f).map(Face::surface);
    let mut order = Vec::with_capacity(with.len());
    let mut groups = BTreeMap::new();
    let mut known: BTreeSet<FaceId> = BTreeSet::new();
    for (f, _) in with.iter() {
        meter.spend(1)?;
        if !known.insert(*f) {
            continue;
        }
        let mut group = vec![*f];
        let mut i = 0;
        while let Some(&g) = group.get(i) {
            i += 1;
            let next = beside(body, g);
            meter.spend(next.len())?;
            for h in next {
                if one(at(&g), at(&h)) && one(targets.get(&g), targets.get(&h)) && known.insert(h) {
                    group.push(h);
                }
            }
        }
        if group.len() > 1 {
            for &g in &group {
                let others = group.iter().copied().filter(|&h| h != g).collect();
                groups.insert(g, others);
            }
        }
        order.extend(group);
    }
    if !groups.is_empty() {
        *with = (order.into_iter())
            .filter_map(|f| Some((f, targets.get(&f)?.clone())))
            .collect();
    }
    Ok(groups)
}

/// Whether the step `done` leaves an edge of one of the faces `later` of `on` no longer than the section
/// tolerance: of a face still to move the step leaves a hair there, and the space swept from that is not the one
/// the two moves sweep together (row PF11477). The step's changes are read once; a unit for each entry of theirs,
/// each edge of an outline and each edge it went to, found short or not.
///
/// # Errors
///
/// The stop, or the budget spent.
fn left_a_hair<K>(
    on: &Brep,
    later: impl IntoIterator<Item = FaceId>,
    done: &Done<K>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let tol = on.resolution().xsect().mm();
    let long = |e: Edge<'_>| e.start().point().distance(e.end().point()) > tol;
    let went = (done.changes.edges).kept_index(|_| crate::seams::turn(budget, stop))?;
    for u in later
        .into_iter()
        .filter_map(|g| on.face(g))
        .flat_map(Face::uses)
    {
        crate::seams::turn(budget, stop)?;
        if !long(u.edge()) {
            continue;
        }
        for e in went.of(u.edge().id()) {
            crate::seams::turn(budget, stop)?;
            if done.body.edge(e).is_some_and(|e| !long(e)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The faces of `body` that `near` takes and that the `space` in the box `room`, swept by the face
/// `f` to its target, comes to ([`comes_in`], and where the two are flat [`clear_of_flat`]). `size`
/// is the largest coordinate so far. The reads share `budget`, and what they cost is noted in the
/// scratch.
///
/// # Errors
///
/// The stop, or the budget spent.
fn walls_met(
    body: &Brep,
    space: &Brep,
    (f, to, room, size): (FaceId, &Surface, Extent3d, f64),
    near: impl Fn(FaceId) -> bool,
    apart: Apart,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut met = Vec::new();
    for g in body.faces().filter(|g| near(g.id())) {
        let on = least_gap(body, f, g.id(), size);
        if !g.bounding_box().is_none_or(|b| comes_in(b, room, zone, on)) {
            continue;
        }
        if apart != Apart::LeftOfNets {
            let before = budget.used();
            let clear = clear_of_flat(space, to, g, on.max(zone), budget, cx.stop);
            cx.scratch.note_unreported(budget.used() - before);
            if clear? {
                continue;
            }
        }
        met.push(g.id());
    }
    Ok(met)
}

/// A box grown by the zone can reach across a short bevel even while
/// the swept space and the opposite wall are more than a zone apart.
/// Try the wall and target normals and their bisectors as separating
/// axes. Only a strict gap between the full projections counts, so a wall
/// exactly `gap` away is still asked of the Boolean. The usual check of
/// the replaced faces still runs on an unread sweep. One unit an edge read.
fn clear_of_flat(
    space: &Brep,
    target: &Surface,
    wall: Face<'_>,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let (Surface::Plane(p), Surface::Plane(q)) = (target, wall.surface()) else {
        return Ok(false);
    };
    let origin = q.frame().origin();
    let a = p.frame().z().as_vec();
    let b = q.frame().z().as_vec();
    'axes: for d in [a, b, a - b, a + b] {
        let Some(unit) = d.normalized() else {
            continue;
        };
        let axis = *unit;
        let Some(r) = span_of_flat(wall, origin, axis, budget, stop)? else {
            return Ok(false);
        };
        let margin = (Ivl::from(gap) * Ivl::from(dot(axis, axis).hi.max(1.))).hi;
        let mut above = true;
        let mut below = true;
        for face in space.faces() {
            let Some(s) = span_of_flat(face, origin, axis, budget, stop)? else {
                return Ok(false);
            };
            above &= (Ivl::from(s.lo) - Ivl::from(r.hi)).lo > margin;
            below &= (Ivl::from(r.lo) - Ivl::from(s.hi)).lo > margin;
            if !above && !below {
                continue 'axes;
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// Where the flat face `f`, bounded by lines, lies along `axis` from `origin`, its rim's
/// accuracy added; `None` for any other face.
fn span_of_flat(
    f: Face<'_>,
    origin: Point3,
    axis: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, LocalError> {
    if !matches!(f.surface(), Surface::Plane(_)) || f.record().is_bounded_region() != Some(true) {
        return Ok(None);
    }
    // A linear functional on a bounded polygon attains its extrema
    // at vertices. Enclose each line on its recorded interval too.
    let mut range = None::<Ivl>;
    for u in f.uses() {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(1).map_err(CurveError::Exhausted)?;
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Line(line),
            interval,
        } = u.edge().shape()
        else {
            return Ok(None);
        };
        let t = Ivl::new(interval.min(), interval.max());
        let h = height(line.origin(), origin, axis) + dot(line.direction(), axis) * t;
        let v = height(u.start().point(), origin, axis);
        let span = Ivl::new(h.lo.min(v.lo), h.hi.max(v.hi));
        range = Some(range.map_or(span, |r| Ivl::new(r.lo.min(span.lo), r.hi.max(span.hi))));
    }
    let acc = f.rim_accuracy().unwrap_or(Accuracy::ZERO).length().mm();
    Ok(range.map(|r| r + Ivl::new(-acc, acc) * Ivl::from(dot(axis, axis).hi.max(1.))))
}

/// Whether the box `b` of a face comes into the box `room` past the zone, or lies on it, within
/// `on`, where it is flat.
fn comes_in(b: Extent3d, room: Extent3d, zone: f64, on: f64) -> bool {
    let (l, h, lo, hi) = (b.min(), b.max(), room.min(), room.max());
    [
        (l.x, h.x, lo.x, hi.x),
        (l.y, h.y, lo.y, hi.y),
        (l.z, h.z, lo.z, hi.z),
    ]
    .iter()
    .all(|&(l, h, lo, hi)| h.min(hi) - l.max(lo) > if h - l <= zone { -on } else { zone })
}

/// The least angle between two moved faces for their edge to be a corner.
const CORNER: f64 = 1e-6;

/// The order the faces of `with` are taken in, as its indices. Of two beside one another, one
/// adding and one cutting, the one that makes the other smaller goes first: the adding one in a
/// corner of the air (a pocket's), the cutting one on a corner of the material (a boss's). Their
/// spaces then lie beside each other and not over. Of two that both add or both cut, the end of a
/// notch at a corner of the other goes first ([`crate::corner_stop`], row PF9537): the other then moves past a
/// corner of its own, not with the end left standing. Any order counts the same; where the faces
/// ask for a ring of them, the rest are taken as given.
fn turns(body: &Brep, with: &[(FaceId, Surface)]) -> Result<Vec<usize>, LocalError> {
    let mut adds = Vec::with_capacity(with.len());
    for (f, to) in with {
        let rise = match (body.face(*f), to) {
            (Some(face), Surface::Plane(q)) => match face.surface() {
                Surface::Plane(p) => rises(face, p, q).map(|[a, b]| a + b),
                _ => None,
            },
            _ => None,
        };
        let out = out_side(body, *f)?;
        adds.push(rise.zip(out).map(|(r, o)| r * o > 0.0));
    }
    let zone = body.resolution().zone().mm();
    let mut before: Vec<(usize, usize)> = Vec::new();
    for (i, (f, _)) in with.iter().enumerate() {
        for (j, (g, _)) in with.iter().enumerate() {
            let (a, c) = (adds.get(i), adds.get(j));
            if i != j && a == c && a.is_some_and(Option::is_some) {
                if crate::corner_stop::ends_at(body, *f, *g, zone) {
                    before.push((i, j));
                }
                continue;
            }
            if a != Some(&Some(true)) || c != Some(&Some(false)) {
                continue;
            }
            for u in body.face(*f).into_iter().flat_map(Face::uses) {
                let e = u.edge();
                if !e.fins().any(|x| x.face == *g) {
                    continue;
                }
                match convex_mid(body, e.id(), CORNER) {
                    Ok(Convexity::Concave) => before.push((i, j)),
                    Ok(Convexity::Convex) => before.push((j, i)),
                    _ => {}
                }
            }
        }
    }
    let mut left: Vec<usize> = (0..with.len()).collect();
    let mut out = Vec::with_capacity(left.len());
    while !left.is_empty() {
        let free = left
            .iter()
            .position(|&i| !before.iter().any(|&(a, b)| b == i && left.contains(&a)));
        out.push(left.remove(free.unwrap_or(0)));
    }
    Ok(out)
}

/// [`moved_through`], what it only read noted as unreported.
fn through<K>(
    body: &Brep,
    with: &[(FaceId, Surface)],
    apart: Apart,
    search: &mut Search,
    cx: &mut Cx<'_>,
) -> Result<Swept<K>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    // The cheap reading first: a face past the moved one's plane, before its new one.
    let mut near: Vec<BTreeSet<FaceId>> = Vec::with_capacity(with.len());
    let mut land: Vec<Option<Landing>> = Vec::with_capacity(with.len());
    let mut mouth = false;
    let mut ways: BTreeMap<FaceId, Extent3d> = BTreeMap::new();
    let mut size = largest_coordinate(body.bounding_box());
    let loose = match apart {
        Apart::Counted => BTreeSet::new(),
        Apart::Left | Apart::LeftOfNets => crate::engulfed::loose(body, &moved),
    };
    for (f, to) in with {
        let next = beside(body, *f);
        if !next.is_disjoint(&moved) {
            return in_turn(body, with, apart, search, cx);
        }
        let (Some(Surface::Plane(p)), Surface::Plane(q)) = (body.face(*f).map(Face::surface), to)
        else {
            return Ok(Swept::Unread);
        };
        let (from, z) = (p.frame().origin(), p.frame().z().as_vec());
        let Some(own) = body.face(*f).and_then(Face::bounding_box) else {
            return Ok(Swept::Unread);
        };
        let (o, n) = (q.frame().origin(), q.frame().z().as_vec());
        let up = z.dot(n);
        if up.abs() < SQUARE {
            return Ok(Swept::Unread);
        }
        let reach = own
            .corners()
            .map(|c: Point3| (o - (c - z * (c - from).dot(z))).dot(n) / up);
        let lo = reach.iter().fold(0.0_f64, |a, &h| a.min(h));
        let hi = reach.iter().fold(0.0_f64, |a, &h| a.max(h));
        let way = own
            .corners()
            .iter()
            .flat_map(|&c| [c, c + z * lo, c + z * hi])
            .filter_map(|c| Extent3d::from_corners(c, c))
            .reduce(Extent3d::union);
        let Some(way) = way else {
            return Ok(Swept::Unread);
        };
        ways.insert(*f, way);
        mouth |= passes_mouth(body, *f, from, z, [lo, hi], zone);
        size = size.max(largest_coordinate([way]));
        let parallel = same_way(z, n) || same_way(z, -n);
        let ahead = if hi > -lo { 1.0 } else { -1.0 };
        let mut onto: Option<Landing> = None;
        let mut met = BTreeSet::new();
        for g in body.faces() {
            if moved.contains(&g.id()) || next.contains(&g.id()) || loose.contains(&g.id()) {
                continue;
            }
            let Some(b) = g.surface_box() else {
                met.insert(g.id());
                continue;
            };
            let [a, b] = b.span_along(from, z);
            let over =
                |a: f64, b: f64| b.min(hi) - a.max(lo) > if b - a <= zone { -zone } else { zone };
            let level = match g.surface() {
                Surface::Plane(s) => {
                    let m = s.frame().z().as_vec();
                    (parallel && (same_way(z, m) || same_way(z, -m))).then(|| s.frame())
                }
                _ => None,
            };
            if let Some(plane) = level {
                // How far the face lies past the new plane, and past the old one, over the way.
                let left = gaps(way, q.frame(), plane, z * ahead);
                let gone = gaps(way, p.frame(), plane, z * ahead);
                // One a zone off to rounding is met: the full check takes such a pair for one that
                // meets, so it may not stand, and the Boolean closes and names it.
                if gone.iter().any(|h| h.hi > 0.0)
                    && left
                        .iter()
                        .any(|h| h.lo < least_gap(body, *f, g.id(), size))
                {
                    met.insert(g.id());
                    // Landed on only where the web is surely one all over: a plane that may come to
                    // the new one, or leave it by the zone, somewhere over the way is only passed.
                    let most = left.iter().fold(0.0_f64, |a, h| a.max(h.hi));
                    if is_web(&left, zone)
                        && g.bounding_box().is_none_or(|b| !b.are_disjoint(&way, zone))
                        && onto.as_ref().is_none_or(|l| l.1 < most)
                    {
                        onto = Some((g.surface().clone(), most));
                    }
                }
            } else if over(a, b) {
                // Any other face only where the way goes past it, not where it touches: a wall
                // of no thickness is the replacement's to name. The box of a flat one that stands
                // askew to the axes reaches past the face, so its own edges are read then.
                let own = span_of_flat(g, from, z, &mut search.budget, cx.stop)?;
                if own.is_none_or(|s| over(s.lo, s.hi)) {
                    met.insert(g.id());
                }
            }
        }
        let turned = search.turned((body, *f, q), &moved, cx.stop)?;
        met.extend(turned);
        let mut meter = Meter::new(&mut search.budget, cx.stop);
        runs_out(body, *f, [p, q], true, &mut meter)?;
        near.push(met);
        land.push(onto);
    }
    // Moved faces whose planes do not say whether they pass each other: their spaces do.
    let mut open: Vec<(usize, usize)> = Vec::new();
    for (i, (near, (f, _))) in near.iter_mut().zip(with).enumerate() {
        for (j, (g, _)) in with.iter().enumerate().filter(|&(j, _)| j != i) {
            match passes(
                body,
                with,
                *f,
                *g,
                size,
                &mut Meter::new(&mut search.budget, cx.stop),
            )? {
                Some(true) => {
                    near.insert(*g);
                }
                Some(false) => {}
                None => open.push((i.min(j), i.max(j))),
            }
        }
    }
    open.sort_unstable();
    open.dedup();
    let stops = !search.ends.is_empty();
    if !stops && open.is_empty() && !mouth && near.iter().all(BTreeSet::is_empty) {
        return Ok(Swept::Clear);
    }
    let mut spaces = Vec::with_capacity(with.len());
    let mut passed = BTreeSet::new();
    let none = BTreeSet::new();
    for (((f, to), near), land) in with.iter().zip(near).zip(&land) {
        let sides = Sides {
            ends: &search.ends,
            level: &none,
        };
        let Some(mut s) = space(body, *f, to, (land.as_ref(), sides), &mut search.budget, cx)?
        else {
            return Ok(Swept::Unread);
        };
        s.may_stand(&search.ends);
        let Some(room) = s.body.bounding_box() else {
            return Ok(Swept::Unread);
        };
        passed.extend(near.into_iter().filter(|g| {
            ways.get(g)
                .copied()
                .or_else(|| body.face(*g).and_then(Face::bounding_box))
                .is_none_or(|b| !b.are_disjoint(&room, least_gap(body, *f, *g, size)))
        }));
        spaces.push(s);
    }
    // Spaces that only meet along a line (two flats that close the arc between them) pass
    // nothing: the replacement closes or refuses what is between.
    for (i, j) in open {
        if let (Some(a), Some(b), Some(f), Some(g)) =
            (spaces.get(i), spaces.get(j), with.get(i), with.get(j))
            && share(&a.body, &b.body, cx)?
        {
            passed.extend([f.0, g.0]);
        }
    }
    if !stops && !mouth && passed.is_empty() {
        return Ok(Swept::Clear);
    }
    off_loose_lumps(body, &moved, &mut spaces, cx)?;
    let Some(order) = order(body, &spaces, cx)? else {
        // Two sweeps whose overlap the targets do not settle. Where neither passes anything the
        // plain move is the body, as ever.
        for s in &spaces {
            let alone = joined(body, &s.body, s.add, cx)?;
            cx.scratch.note_unreported(alone.report.work);
            if touches(&alone.changes.faces, &passed) {
                return Err(MoveRefusal::SweepsOverlap {
                    faces: moved.into_iter().collect(),
                }
                .into());
            }
        }
        return Ok(Swept::Clear);
    };
    let to = with.iter().filter_map(|(f, to)| match to {
        Surface::Plane(q) => Some((*f, q, *ways.get(f)?)),
        _ => None,
    });
    let steps = Steps::near(body, to, &mut Meter::new(&mut search.budget, cx.stop))?;
    let made = summed::<K>(body, &spaces, order, cx).map_err(|e| steps.named(e))?;
    let Some((made, stands)) = made else {
        return Ok(Swept::Clear);
    };
    // The sweep runs through what is loose too: where it changes that, its body is the one.
    passed.extend(&loose);
    if !stops
        && !touches(&made.changes.faces, &passed)
        && (!mouth || stands.none())
        && !takes_away(
            body,
            &made.changes.faces,
            with,
            &spaces,
            &mut Meter::new(&mut search.budget, cx.stop),
        )
        .inspect_err(|_| cx.scratch.note_unreported(made.report.work))?
    {
        cx.scratch.note_unreported(made.report.work);
        return Ok(Swept::Clear);
    }
    let steps = (&steps, &mut *search.budget);
    sound(body, made, stands.past(), with, &spaces, steps, cx).map(|d| Swept::Made(Box::new(d)))
}

/// The cut ones of `spaces` without the lumps of `body` loose in the air outside that no face of
/// `moved` is on or in (module docs). The lumps are then no operand of the cut that changes them,
/// and keep their ids.
///
/// perf: one Boolean more for each cut space whose box comes near such a lump.
fn off_loose_lumps(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    spaces: &mut [Space],
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let rooms: Vec<Extent3d> = spaces
        .iter()
        .filter(|s| !s.add)
        .filter_map(|s| s.body.bounding_box())
        .collect();
    if rooms.is_empty() {
        return Ok(());
    }
    let Some(lumps) = crate::engulfed::loose_lumps(body, moved, &rooms, zone, cx)? else {
        return Ok(());
    };
    for s in spaces.iter_mut().filter(|s| !s.add) {
        if let (Some(a), Some(b)) = (s.body.bounding_box(), lumps.bounding_box())
            && a.are_disjoint(&b, zone)
        {
            continue;
        }
        let done = both(&s.body, &lumps, BooleanOp::Subtract, cx)?;
        cx.scratch.note_unreported(done.report.work);
        // A face of the space cut in pieces stands for what it stood for.
        let faces = &done.changes.faces;
        s.lies = s
            .lies
            .iter()
            .flat_map(|(&g, &f)| faces.kept(g).into_iter().map(move |g| (g, f)))
            .collect();
        s.gaps = s.gaps.iter().flat_map(|&g| faces.kept(g)).collect();
        s.feet = std::mem::take(&mut s.feet)
            .into_iter()
            .flat_map(|(g, e)| faces.kept(g).into_iter().map(move |g| (g, e.clone())))
            .collect();
        s.body = done.body;
    }
    Ok(())
}

/// The faces of a sweep's result that hold a piece of a side its spaces have on a wall.
#[derive(Default)]
struct Stands {
    /// Of [`Space::gaps`]: past the end of a hole.
    gaps: BTreeSet<FaceId>,
    /// Of [`Space::fills`]: over an opening of the wall.
    fills: BTreeSet<FaceId>,
}

impl Stands {
    /// Whether the end of a hole is passed.
    fn past(&self) -> bool {
        !self.gaps.is_empty()
    }

    fn none(&self) -> bool {
        self.gaps.is_empty() && self.fills.is_empty()
    }
}

/// `body` with `spaces` added and cut in `order`, and what stands in it of their sides on walls;
/// `None` where there is none.
fn summed<K>(
    body: &Brep,
    spaces: &[Space],
    order: Vec<usize>,
    cx: &mut Cx<'_>,
) -> Result<Option<(Done<K>, Stands)>, LocalError> {
    let mut made: Option<Done<K>> = None;
    let mut stands = Stands::default();
    for (i, s) in order.into_iter().filter_map(|i| Some((i, spaces.get(i)?))) {
        let from = made.as_ref().map_or(body, |d| &d.body);
        // Where a later one fails, no report carries the work of those before it.
        let before = made.as_ref().map_or(0, |d| d.report.work);
        let step =
            joined(from, &s.body, s.add, cx).inspect_err(|_| cx.scratch.note_unreported(before))?;
        let mut changes = step.changes;
        for held in [&mut stands.gaps, &mut stands.fills] {
            *held = held.iter().flat_map(|&f| changes.faces.kept(f)).collect();
        }
        stands.fills.extend(made_of(&changes.faces, &s.fills));
        // The feet as `from` has them, and then as this step leaves them.
        let feet = |edges: &BTreeSet<EdgeId>| -> BTreeSet<EdgeId> {
            let now = |e: EdgeId| match &made {
                None => vec![e],
                Some(d) => d.changes.edges.kept(e),
            };
            let now = edges.iter().flat_map(|&e| now(e));
            now.flat_map(|e| changes.edges.kept(e)).collect()
        };
        let zone = body.resolution().zone().mm();
        let sunk = s.foot.is_some_and(|at| clear_of(&at, spaces, i, zone));
        for &g in &s.gaps {
            // A boss sunk past its own foot leaves its pocket.
            if sunk && s.feet.contains_key(&g) {
                continue;
            }
            let mut stand = made_of(&changes.faces, &BTreeSet::from([g]));
            if !stand.is_empty()
                && let Some(edges) = s.feet.get(&g)
                && s.lies
                    .get(&g)
                    .is_some_and(|&wall| keeps_clear(body, wall, spaces, i))
            {
                let edges = feet(edges);
                // A face of the body's own that took a piece in holds more than that piece.
                let new = |f: FaceId| changes.faces.created.iter().any(|c| c.0 == f);
                stand.retain(|&f| !(new(f) && stands_on(&step.body, f, &edges)));
            }
            stands.gaps.extend(stand);
        }
        tool_faces_as(&mut changes, |g| {
            let f = *s.lies.get(&g)?;
            match &made {
                None => Some(f),
                Some(d) => crate::plug::carried(&d.body, &d.changes, f),
            }
        });
        let next = Done::new(step.body, changes, step.report.kind());
        made = Some(match made.take() {
            None => next,
            Some(d) => d.then(next),
        });
    }
    Ok(made.map(|d| (d, stands)))
}

/// `made`, `body` with the faces of `with` moved by their `spaces`, where it is one body that
/// does not meet itself, with the webs on its record. `past` where [`summed`] found the end of a
/// hole passed. What `made` cost is noted in the scratch where it is not the answer, as no report
/// carries it.
///
/// # Errors
///
/// As [`moved_through`]'s refusals.
fn sound<K>(
    body: &Brep,
    made: Done<K>,
    past: bool,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    steps: (&Steps, &mut Budget),
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let work = made.report.work;
    held(body, made, past, with, spaces, steps, cx)
        .inspect_err(|_| cx.scratch.note_unreported(work))
}

/// [`sound`], what `made` cost left out of the scratch.
fn held<K>(
    body: &Brep,
    made: Done<K>,
    past: bool,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    (steps, budget): (&Steps, &mut Budget),
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let faces = || with.iter().map(|w| w.0).collect::<BTreeSet<_>>();
    if past {
        return Err(MoveRefusal::PassesEnd {
            faces: faces().into_iter().collect(),
        }
        .into());
    }
    if made.body.lumps().count() > body.lumps().count() {
        return Err(MoveRefusal::Separates {
            faces: faces().into_iter().collect(),
        }
        .into());
    }
    let moved: Vec<FaceId> = with.iter().map(|w| w.0).collect();
    crate::motion::something_left(&made.body, &moved)?;
    steps.kept(body, &made, with, &mut Meter::new(budget, cx.stop))?;
    // A wall of no thickness left between the space and a face it only reaches is no solid.
    loops_hold(body, &made.body, &changed(&made), cx)?;
    if touches_itself(&made.body, body) {
        return Err(MoveRefusal::Touches {
            faces: faces().into_iter().collect(),
        }
        .into());
    }
    webs_gone(made, with, spaces, cx)
}

/// `a` with the space `s` added or cut.
fn joined(
    a: &Brep,
    s: &Brep,
    add: bool,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, LocalError> {
    let op = if add {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    both(a, s, op, cx)
}

/// The Boolean of `a` and `b`, its stop the operation's.
pub(crate) fn both(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, LocalError> {
    scx_boolean::boolean(a, b, op, cx).map_err(|e| match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    })
}

/// Whether two spaces share a solid. Not where they lie on two sides of a plane along one of
/// their flat faces to within the zone: what they share is then no solid at the resolution.
/// The Boolean decides the rest.
///
/// # Errors
///
/// The stop, the budget spent, or the Boolean's refusal.
fn share(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<bool, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    if let (Some(x), Some(y)) = (a.bounding_box(), b.bounding_box())
        && x.are_disjoint(&y, zone)
    {
        return Ok(false);
    }
    if parted(a, b, zone) {
        return Ok(false);
    }
    Ok(!is_empty(&read(a, b, BooleanOp::Intersect, cx)?))
}

/// Whether some plane along a flat face of `a` or `b` has them on its two sides, `zone` of
/// overlap allowed: by certified ranges, so `false` says nothing.
fn parted(a: &Brep, b: &Brep, zone: f64) -> bool {
    let along = |s: &Brep, d: Vec3| {
        s.faces().try_fold(None, |r: Option<Ivl>, f| {
            let x = scx_bodyq::face_range_along(f, d).ok()?;
            Some(Some(
                r.map_or(x, |r| Ivl::new(r.lo.min(x.lo), r.hi.max(x.hi))),
            ))
        })?
    };
    a.faces().chain(b.faces()).any(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let d = p.frame().z().as_vec();
        match (along(a, d), along(b, d)) {
            (Some(x), Some(y)) => {
                (Ivl::from(x.hi) - Ivl::from(y.lo)).hi < zone
                    || (Ivl::from(y.hi) - Ivl::from(x.lo)).hi < zone
            }
            _ => false,
        }
    })
}

fn is_empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// The body of a Boolean that only answers a question: its work is noted as no report's
/// ([`scx_brep::op::Scratch::note_unreported`]), and its warnings are of a body not returned.
fn read(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    let done = both(a, b, op, cx)?;
    cx.scratch.note_unreported(done.report.work);
    Ok(done.body)
}

/// Whether the moved plane face `f` passes the moved plane of `g`, or comes onto it: `g`'s plane
/// is not on one side of `f`'s over the whole of `f`, both before and after. Two that lie in one
/// plane and stay in one are two floors, and do not. `None` where `g`'s plane has no one height
/// over `f`. `size`: as [`least_gap`]'s. Read over the face's own edges ([`over_face`]), so the answer is
/// the same wherever the part lies.
fn passes(
    body: &Brep,
    with: &[(FaceId, Surface)],
    f: FaceId,
    g: FaceId,
    size: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<bool>, LocalError> {
    let of = |f: FaceId| {
        let Surface::Plane(to) = &with.iter().find(|w| w.0 == f)?.1 else {
            return None;
        };
        Some([flat(body, f)?.frame(), to.frame()])
    };
    let (Some([f0, f1]), Some([g0, g1])) = (of(f), of(g)) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let apart = least_gap(body, f, g, size);
    // The heights of `g`'s plane over `f`'s, before and after.
    let Some(was) = over_face(body, (f, f0), [f0, g0], meter)? else {
        return Ok(None);
    };
    let Some(is) = over_face(body, (f, f0), [f1, g1], meter)? else {
        return Ok(None);
    };
    let level = |h: Ivl| h.lo > -zone && h.hi < zone;
    Ok(Some(
        !(was.lo > 0.0 && is.lo >= apart
            || was.hi < 0.0 && is.hi <= -apart
            || level(was) && level(is)),
    ))
}

/// How far the plane `past` lies over the plane `on` along the normal of `f0`, the plane of the flat face
/// `f`, over the whole of the face: enclosed. The height is linear over the plane, so it is least and most on
/// the face's edges ([`scx_curve::Curve::heights_over`], closed on lines and circles). The slope between the planes is
/// enclosed too, and what its rounding comes to over the whole face is in the answer: far out on a long face
/// between steep planes that is more than a zone. `None` where a plane is too steep to have one height there,
/// or an edge is not read.
fn over_face(
    body: &Brep,
    (f, f0): (FaceId, &Frame),
    [on, past]: [&Frame; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<Ivl>, LocalError> {
    let zone = body.resolution().zone().mm();
    let z = f0.z().as_vec();
    let up = |n: Vec3| dot(z, n);
    let (m, n) = (past.z().as_vec(), on.z().as_vec());
    let steep = |u: Ivl| u.lo.max(-u.hi) < STEEP;
    if steep(up(m)) || steep(up(n)) {
        return Ok(None);
    }
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Some(first) = face.uses().next() else {
        return Ok(None);
    };
    // Between two planes of one normal it is one height, read between their own points: a step of a whole
    // zone is told.
    let between = height(past.origin(), on.origin(), m) / up(m);
    if m == n || m == -n {
        return Ok(Some(between));
    }
    // The height at a point `q` of the face; from there it falls by `slope . (p - q)`, the slope enclosed.
    // The height at `q` is read twice, from each plane to `q` and from plane to plane and then to `q`: the
    // second is the closer one where the planes are nearly parallel.
    let q = first.start().point();
    let slope = scaled(m, up(m), n, up(n));
    let o = on.origin();
    let to_q = [(q.x, o.x), (q.y, o.y), (q.z, o.z)].map(|(q, o)| Ivl::difference(q, o));
    let turned = slope[0] * to_q[0] + slope[1] * to_q[1] + slope[2] * to_q[2];
    let (a, b) = (
        height(past.origin(), q, m) / up(m) - height(o, q, n) / up(n),
        between - turned,
    );
    let at = Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
    // The fall is read along the rounded slope `long` times `way`. What the true slope differs from it by,
    // `rest`, moves the height at `p` by no more than its length times the distance of `p` from `q`.
    let mid = Vec3::new(slope[0].mid(), slope[1].mid(), slope[2].mid());
    let (way, long) = mid
        .normalized()
        .map_or_else(|| (f0.x(), 0.0), |way| (way, mid.length()));
    let rest = {
        let (w, long) = (way.as_vec(), Ivl::from(long));
        let off = |s: Ivl, w: f64| Ivl::from((s - long * Ivl::from(w)).mag());
        (off(slope[0], w.x) + off(slope[1], w.y) + off(slope[2], w.z)).hi
    };
    let mut over: Option<(Ivl, f64)> = None;
    for u in face.uses() {
        meter.spend(1)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(None);
        };
        let read = meter
            .walk(|b, stop| curve.heights_and_far_over(*interval, q, way, READ * zone, b, stop))?;
        let Some((h, far)) = read else {
            return Ok(None);
        };
        let h = Ivl::new(h.least.lo, h.most.hi);
        over = Some(over.map_or((h, far), |(o, most)| {
            (Ivl::new(o.lo.min(h.lo), o.hi.max(h.hi)), most.max(far))
        }));
    }
    let Some((fall, far)) = over else {
        return Ok(None);
    };
    let moved = (Ivl::from(rest) * Ivl::from(far)).hi;
    let held = at - fall * Ivl::from(long) + Ivl::new(-moved, moved);
    Ok((held.lo.is_finite() && held.hi.is_finite()).then_some(held))
}

/// `m / up_m - n / up_n`, each part enclosed.
fn scaled(m: Vec3, up_m: Ivl, n: Vec3, up_n: Ivl) -> [Ivl; 3] {
    let part = |m: f64, n: f64| Ivl::from(m) / up_m - Ivl::from(n) / up_n;
    [part(m.x, n.x), part(m.y, n.y), part(m.z, n.z)]
}

/// The order the spaces are added and cut in so that each point ends as the count of them says
/// (module docs), as indices of `spaces`; `None` where an added and a cut one overlap partly in
/// the body, a third space lies on an overlap, or no order serves all of them.
fn order(body: &Brep, spaces: &[Space], cx: &mut Cx<'_>) -> Result<Option<Vec<usize>>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut before: Vec<(usize, usize)> = Vec::new();
    let mut shared: Vec<(usize, usize, Brep)> = Vec::new();
    for (i, a) in spaces.iter().enumerate().filter(|s| s.1.add) {
        for (j, c) in spaces.iter().enumerate().filter(|s| !s.1.add) {
            let (Some(x), Some(y)) = (a.body.bounding_box(), c.body.bounding_box()) else {
                return Ok(None);
            };
            if x.are_disjoint(&y, zone) {
                continue;
            }
            let over = read(&a.body, &c.body, BooleanOp::Intersect, cx)?;
            if is_empty(&over) {
                continue;
            }
            if is_empty(&read(&over, body, BooleanOp::Intersect, cx)?) {
                before.push((i, j));
            } else if is_empty(&read(&over, body, BooleanOp::Subtract, cx)?) {
                before.push((j, i));
            } else {
                return Ok(None);
            }
            for (k, l, other) in &shared {
                if (*k == i || *l == j) && !is_empty(&read(&over, other, BooleanOp::Intersect, cx)?)
                {
                    return Ok(None);
                }
            }
            shared.push((i, j, over));
        }
    }
    let mut left: Vec<usize> = (0..spaces.len()).collect();
    let mut out = Vec::with_capacity(left.len());
    while !left.is_empty() {
        let free = left
            .iter()
            .position(|&i| !before.iter().any(|&(a, b)| b == i && left.contains(&a)));
        let Some(at) = free else {
            return Ok(None);
        };
        out.push(left.remove(at));
    }
    Ok(Some(out))
}

/// `made` with the webs its spaces closed on its record and in its report, each on the moved
/// face it lay against.
fn webs_gone<K>(
    mut made: Done<K>,
    with: &[(FaceId, Surface)],
    spaces: &[Space],
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let webs: Vec<(FaceId, Removed)> = with
        .iter()
        .zip(spaces)
        .filter_map(|(w, s)| {
            let (how, area, left) = s.web?;
            Some((
                w.0,
                Removed {
                    how,
                    area,
                    bound: (Ivl::from(area) * Ivl::from(left)).hi,
                    owed: None,
                },
            ))
        })
        .collect();
    if webs.is_empty() {
        return Ok(made);
    }
    let mut draft = made.body.edit();
    for (face, removed) in webs {
        draft.note_removed(removed);
        made.report.warnings.push(Warning {
            entity: Entity::Face(face),
            kind: WarningKind::FeatureRemoved { how: removed.how },
        });
    }
    // Only the records change: the changes stand as they are.
    made.body = draft
        .finish(cx.doc)
        .map_err(|un| LocalError::from(LocalDefect::Finish(un.cause)))?
        .0;
    made.report.warnings.sort();
    made.report.warnings.dedup();
    Ok(made)
}

/// The faces of the result that `done` changed or made.
fn changed<K>(done: &Done<K>) -> BTreeSet<FaceId> {
    let c = &done.changes.faces;
    let mut out: BTreeSet<FaceId> = c.replaced.iter().map(|r| r.0).collect();
    out.extend(c.created.iter().map(|x| x.0));
    out.extend(c.merged.iter().map(|m| m.survivor));
    out.extend(c.split.iter().flat_map(|s| s.pieces.iter().copied()));
    out.retain(|&f| done.body.face(f).is_some());
    out
}

/// Whether `made` meets itself along an edge or at a vertex where `body` did not.
fn touches_itself(made: &Brep, body: &Brep) -> bool {
    let edges = |b: &Brep| -> BTreeSet<EdgeId> {
        b.edges()
            .filter(|e| e.fins().count() > 2)
            .map(Edge::id)
            .collect()
    };
    let corners = |b: &Brep| -> BTreeSet<VertexId> {
        scx_check::pinched(b).iter().map(|p| p.vertex).collect()
    };
    !edges(made).is_subset(&edges(body)) || !corners(made).is_subset(&corners(body))
}

mod steps;
#[cfg(test)]
mod tests;
