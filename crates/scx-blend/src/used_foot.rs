// Written for solidcorex. Apache-2.0.
//! Equal chamfers round the whole mouth of a slot or a step, as wide as it is deep or wider (row
//! `PF12247`).
//!
//! A slot in a post, 6 deep, its mouth chamfered 7: the chamfers of the edges over the walls want
//! 7 of walls that are 6 high, and reach past the walls' feet, the concave edges where the walls
//! stand on the floor, which nobody picked. As elsewhere a face used up is rolled past, with a
//! warning (Brett D134 to D136): the walls keep the slope they have at the floor, nothing jumps at 6, and the
//! floor grows by what the walls gave way. So the space the mouth takes is that of the same
//! slot sunk deeper, its mouth chamfered (the walls moved back at every height), as far down as
//! the chamfered floor. In a pocket whose floor's edges are not picked the ordinary blend builds
//! the same.
//!
//! [`read`] tells such a mouth: one flat floor, every edge of it either picked (its rim) or the
//! foot of a flat wall square to it, the walls round one convex floor, a rim's end where the wall's
//! own rim is picked, no pick but those of the mouth; and a chamfer as wide as a wall is high, or one whose contact lines meet off
//! the face over the wall, which the corners of the one blend are not built with. [`blend`] then:
//!
//! 1. sinks the floor by [`SINK`] sizes and blends the picks but the floor's rim on that part;
//! 2. takes all of the part under the floor, down to its end and out past all the chamfers of step 1 take
//!    there ([`Mouth::behind`]), and blends the floor's rim on it, along the faces it is on;
//! 3. joins the two and their histories: outside the mouth each has what the part has, whatever else
//!    stands or is cut there.
//!
//! So over the floor the part loses what step 1 takes, and under it only what both steps take. Step 1 is
//! free to take more there than the mouth's own: the sunk slot may meet another one from below, and an
//! upright then be one edge with that slot's, which nobody picked. And neither takes less, for the route is
//! left to the ordinary blend where anything else of the part is in the chamfers' way under the floor
//! ([`Mouth::about`]).
//!
//! Where anything else of the part stands near the mouth, the body is then compared with what the same mouth's
//! chamfers take of a part that has nothing else in it ([`compare`]), within the cut and beside it.
//!
//! Where a step gives nothing, or the comparison does not hold, the ordinary blend answers, on what is left of
//! the one allowance, and its refusal names the size.
//!
//! The pin refuses such a chamfer (docs/12 `mouth-chamfer-past-the-slot-s-depth-refused`).

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, Event, Report, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, Face, FaceId, Operand, Origin, Origins, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Surface, same_surface};

use crate::balance::{noted, on_balance};
use crate::carry_on::{concave_edge, failed, own_by};
use crate::flat::Halt;
use crate::insert::{Blended, InsertError, MadeFace};
use crate::opposite::pay;
use crate::past_opening::{
    Beside, Gone, Meter, caps_merged, edge_middle, edge_middle_along, edges_beside, edges_through,
};
use crate::{BlendAsk, BlendOptions, Chamfer, CornerChoice, EdgeOverflow, Size};

/// How far the floor is sunk, in sizes: a chamfer reaches one size down the walls, with one to spare.
const SINK: f64 = 2.0;

/// How far the part under the floor is taken behind the walls, in how far their chamfers reach there
/// ([`Mouth::behind`]): a tenth to spare. A choice, no bound: more of the rim is chamfered than is
/// needed, and the less of it the less of what else stands beside the mouth it meets.
const SPARE: f64 = 1.1;

/// How far from a round rim's axis a cut across its chamfer may lie, in radii of the chamfer's inner
/// contact circle: past this it meets that circle at under 37 degrees, from 1 on not at all. A choice
/// between two ways of building one body ([`Mouth::behind`]), no bound.
const STEEP: f64 = 0.8;

/// The directions' cosine off square, or off one line, that still counts as it, where it leaves the
/// line by no more than the resolution over the length it is used on ([`mouth`]).
const SQUARE: f64 = 1.0e-9;

/// How far a point of a face may stand off a plane it is taken to be on, in resolutions: the rounding of
/// positions, and no step anyone could have drawn ([`Mouth::about`]).
const ROUNDING: f64 = 1.0e-3;

mod compare;

/// A wall's plane in the floor's coordinates: a point on its foot and its unit normal out of the
/// part.
type Side = ([f64; 2], [f64; 2]);

/// An edge of a body in between and the pick it is a piece of.
type Piece = (EdgeId, EdgeId);

/// A mouth the chamfers use a wall of up ([`read`]).
pub(crate) struct Mouth {
    /// The chamfer's size.
    size: f64,
    /// The floor, its plane's normal out of the part along `z`.
    floor: Frame,
    /// The walls' planes in `floor`'s coordinates.
    walls: Vec<Side>,
    /// The floor's picked edges, each with its other face.
    rim: Vec<(EdgeId, FaceId)>,
    /// The pick a defect of a step names: the first over a wall.
    named: EdgeId,
    /// The other picks: the uprights at the floor's corners and the edges over the walls.
    others: Vec<EdgeId>,
    /// The floor's own edges and vertices.
    bounds: Gone,
    /// The floor and its walls.
    own: BTreeSet<FaceId>,
    /// The picked edges over the walls, each with the face over the wall.
    tops: Vec<(EdgeId, FaceId)>,
    /// Of all picks, the ones over a wall lower than the chamfer is wide.
    past: Vec<EdgeId>,
    /// The least height of a picked edge over the floor.
    height: f64,
    /// How far behind the walls the chamfers over them may reach under the floor, in sizes
    /// ([`beside_upright`]); `None` where no bound is read.
    reach: Option<f64>,
}

/// The picks of a request, each once, and those that end at each vertex.
struct Picks {
    /// Every picked edge.
    all: BTreeSet<EdgeId>,
    /// The picked edges ending at a vertex.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
    /// The box round their ends.
    within: Hull3d,
}

/// The two faces beside edge `e`, where it has two uses, of one face each. No edge of more is a mouth's, so
/// it is told by their number and its uses are never walked, however many they are.
fn beside(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let mut fins = body.edge(e)?.fins();
    if fins.len() != 2 {
        return None;
    }
    let (a, b) = (fins.next()?.face, fins.next()?.face);
    (a != b).then_some([a, b])
}

/// The face beside edge `e` other than `f`, where [`beside`] tells of one.
fn across(body: &Brep, e: EdgeId, f: FaceId) -> Option<FaceId> {
    match beside(body, e)? {
        [a, b] if a == f => Some(b),
        [a, b] if b == f => Some(a),
        _ => None,
    }
}

/// The unit normal of `f` out of the part at `at`, where `f` is a plane.
fn flat_out(body: &Brep, f: FaceId, at: Point3) -> Option<Vec3> {
    matches!(body.face(f)?.surface(), Surface::Plane(_))
        .then(|| crate::cliff::outward_at(body, f, at))
        .flatten()
}

/// The one mouth of `asks` whose floor's walls the chamfers use up, or whose corners over them they
/// pass (module docs); `None` for any other request.
///
/// A step read from its floor and from its wall is the same mouth and the same body: the lower wall
/// decides, and the edges passed over are named from both.
///
/// Every step is paid before it is taken, and the stop asked.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Mouth>, InsertError> {
    let plain = opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner == CornerChoice::Auto
        && opts.corner_at.is_empty()
        && opts.end_at.is_empty()
        && opts.edge_extensions.is_empty();
    // a mouth has a rim, an upright and an edge over a wall: a request of fewer costs nothing
    if !plain || (asks.len() < 3 && asks.iter().map(|a| a.edges.len()).sum::<usize>() < 3) {
        return Ok(None);
    }
    let mut size = None;
    let mut all = BTreeSet::new();
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    let mut within = Hull3d::EMPTY;
    for a in asks {
        pay(budget, cx.stop, 1)?;
        let (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) = (&a.size, a.section) else {
            return Ok(None);
        };
        if *size.get_or_insert_with(|| d.mm()) != d.mm() {
            return Ok(None);
        }
        for &e in &a.edges {
            pay(budget, cx.stop, 1)?;
            if all.insert(e) {
                for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
                    at.entry(v).or_default().push(e);
                    if let Some(v) = body.vertex(v) {
                        within.add(v.point());
                    }
                }
            }
        }
    }
    let Some(size) = size else { return Ok(None) };
    let picks = Picks { all, at, within };
    let mut floors: BTreeSet<FaceId> = BTreeSet::new();
    let mut best: Option<Mouth> = None;
    let mut past = Vec::new();
    for &e in &picks.all {
        pay(budget, cx.stop, 2)?;
        for f in beside(body, e).into_iter().flatten() {
            if !floors.insert(f) {
                continue;
            }
            let Some(mut m) = mouth(body, f, size, &picks, budget, cx)? else {
                continue;
            };
            past.append(&mut m.past);
            if best.as_ref().is_none_or(|b| m.height < b.height) {
                best = Some(m);
            }
        }
    }
    past.sort_unstable();
    past.dedup();
    Ok(best.map(|m| Mouth { past, ..m }))
}

/// The edges of a floor's loop, and its corners ([`outline`]).
type Outline = (Vec<EdgeId>, BTreeSet<VertexId>);

/// The edges of `f`'s one loop, and the vertices where a picked one meets another that is not, at
/// one of which a pick off the face ends; `None` where `f` is no flat floor with such a corner.
fn outline(
    body: &Brep,
    f: FaceId,
    picks: &Picks,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Outline>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let mut loops = face.loops();
    let (Some(outer), None) = (loops.next(), loops.next()) else {
        return Ok(None);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(None);
    }
    let mut edges = Vec::new();
    let mut corners = BTreeSet::new();
    for u in outer.uses() {
        pay(budget, stop, 1)?;
        let (e, next) = (u.edge().id(), u.next().edge().id());
        if picks.all.contains(&e) != picks.all.contains(&next) {
            corners.insert(u.end().id());
        }
        edges.push(e);
    }
    // one pick there lies on the floor
    let upright = |v: &VertexId| picks.at.get(v).is_some_and(|here| here.len() == 2);
    Ok(corners.iter().any(upright).then_some((edges, corners)))
}

/// [`read`] of the floor `f`.
#[allow(clippy::too_many_lines)]
fn mouth(
    body: &Brep,
    f: FaceId,
    size: f64,
    picks: &Picks,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Mouth>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some((edges, corners)) = outline(body, f, picks, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(at) = edges.first().and_then(|e| edge_middle(body, *e)) else {
        return Ok(None);
    };
    let Some(up) = flat_out(body, f, at) else {
        return Ok(None);
    };
    let Some(floor) = Frame::toward_first(at, up, &[Vec3::X, Vec3::Y]) else {
        return Ok(None);
    };
    let flat = |p: Point3| {
        let q = floor.to_local(p);
        [q.x, q.y]
    };
    // how far from the floor's frame the reading looks: over the picks and the floor
    let on_floor: BTreeSet<EdgeId> = edges.iter().copied().collect();
    let mut within = picks.within;
    let mut ends = BTreeSet::new();
    for edge in edges.iter().filter_map(|e| body.edge(*e)) {
        pay(budget, cx.stop, 1)?;
        ends.extend(edge.ends());
        within.add(edge.start().point());
        within.add(edge.end().point());
    }
    let Some(within) = within.finish() else {
        return Ok(None);
    };
    let span = (within.max() - within.min()).length();
    // no line or plane taken as square to the floor, or along it, leaves it by the resolution there
    let square = SQUARE.min(tol / (2.0 * span + 2.0 * SINK * size));
    let mut walls: BTreeMap<FaceId, Side> = BTreeMap::new();
    let mut rim = Vec::new();
    for &e in &edges {
        pay(budget, cx.stop, 1)?;
        let (Some(other), Some(mid)) = (across(body, e, f), edge_middle(body, e)) else {
            return Ok(None);
        };
        let concave = concave_edge(body, e, size, budget, cx)?;
        if picks.all.contains(&e) {
            if concave != Some(false) {
                return Ok(None);
            }
            rim.push((e, other));
            continue;
        }
        let Some(n) = flat_out(body, other, mid) else {
            return Ok(None);
        };
        if concave != Some(true) || n.dot(up).abs() > square {
            return Ok(None);
        }
        let n = floor.dir_to_local(n);
        walls.insert(other, (flat(mid), [n.x, n.y]));
    }
    // one convex floor: every corner of it on the open side of every wall
    for &e in &edges {
        pay(budget, cx.stop, walls.len())?;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let p = flat(edge.start().point());
        let q = flat(edge.end().point());
        let open = |p: [f64; 2], (o, n): &Side| (p[0] - o[0]) * n[0] + (p[1] - o[1]) * n[1] >= -tol;
        if !walls.values().all(|w| open(p, w) && open(q, w)) {
            return Ok(None);
        }
    }
    let corners: Vec<[f64; 2]> = (corners.iter())
        .filter_map(|v| Some(flat(body.vertex(*v)?.point())))
        .collect();
    // read one by one up to the first that is not the mouth's: most floors are turned down by it
    let others = (picks.all.iter().copied()).filter(|e| !on_floor.contains(e));
    let Some(over) = over_walls(body, &floor, others, &walls, &corners, square, budget, cx)? else {
        return Ok(None);
    };
    let Over {
        lines,
        reach,
        picks: others,
    } = over;
    let height = lines.iter().map(|o| o.height).fold(f64::INFINITY, f64::min);
    let used = size > height - tol || off_top(body, &lines, size, tol, budget, cx)?;
    let past = lines.iter().filter(|o| size > o.height + tol);
    let Some(named) = lines.first().map(|o| o.edge) else {
        return Ok(None);
    };
    Ok(used.then(|| Mouth {
        size,
        named,
        floor,
        own: walls.keys().copied().chain([f]).collect(),
        tops: lines.iter().map(|o| (o.edge, o.top)).collect(),
        walls: walls.into_values().collect(),
        rim,
        past: past.map(|o| o.edge).collect(),
        others,
        bounds: (on_floor, ends),
        height,
        reach,
    }))
}

/// A picked edge over a wall: straight and along the floor, the face over it flat.
struct Line {
    edge: EdgeId,
    /// The face over it.
    top: FaceId,
    /// Its middle.
    mid: Point3,
    /// How high it stands over the floor.
    height: f64,
    /// The unit direction square to it on `top`, away from it.
    into: Vec3,
}

/// The picks of a mouth off its floor.
struct Over {
    /// The edges over the walls.
    lines: Vec<Line>,
    /// [`Mouth::reach`].
    reach: Option<f64>,
    /// All of them.
    picks: Vec<EdgeId>,
}

/// The picks `others` as the edges over the walls and the uprights at the floor's `corners`; `None`
/// where one is neither: the part under the floor would give back what its chamfer takes there.
#[allow(clippy::too_many_arguments)]
fn over_walls(
    body: &Brep,
    floor: &Frame,
    others: impl Iterator<Item = EdgeId>,
    walls: &BTreeMap<FaceId, Side>,
    corners: &[[f64; 2]],
    square: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Over>, InsertError> {
    let (up, tol) = (floor.z().as_vec(), cx.doc.resolution().approx().mm());
    let mut over = Over {
        lines: Vec::new(),
        reach: Some(0.0),
        picks: Vec::new(),
    };
    for e in others {
        pay(budget, cx.stop, 1)?;
        over.picks.push(e);
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        let Some((mid, along)) = edge_middle_along(body, e) else {
            return Ok(None);
        };
        let Some(wall) = beside(body, e)
            .into_iter()
            .flatten()
            .find(|f| walls.contains_key(f))
        else {
            return Ok(None);
        };
        let (Some(top), Some(n)) = (across(body, e, wall), flat_out(body, wall, mid)) else {
            return Ok(None);
        };
        if along.cross(up).length() <= square {
            // one piece of an upright, or all of it: it stands over a corner of the floor
            pay(budget, cx.stop, corners.len())?;
            let foot = floor.to_local(mid);
            let over_it = |p: &[f64; 2]| fmath::hypot(p[0] - foot.x, p[1] - foot.y) <= tol;
            if foot.z <= 0.0 || !corners.iter().any(over_it) {
                return Ok(None);
            }
            let past = beside_upright(body, top, n, mid);
            over.reach = over.reach.zip(past).map(|(a, b)| a.max(b));
            continue;
        }
        let Some(t) = flat_out(body, top, mid) else {
            return Ok(None);
        };
        let into = t * n.dot(t) - n;
        let height = floor.to_local(mid).z;
        if along.dot(up).abs() > square || into.length() <= SQUARE || height <= 0.0 {
            return Ok(None);
        }
        over.lines.push(Line {
            edge: e,
            top,
            mid,
            height,
            into: into * (1.0 / into.length()),
        });
    }
    Ok((!over.lines.is_empty()).then_some(over))
}

/// How far from an upright, in sizes, the chamfer over the wall beside it runs on in the part past
/// it: the wall's normal out of the part is `n`, the upright's other face `g`, a plane or a cylinder
/// round the part. The stock beside the upright lies behind that face's tangent plane, and the chamfer
/// takes a strip one size wide behind the wall, so it is out of that stock no further along than the
/// plane's slope lets it. `None` for another face.
fn beside_upright(body: &Brep, g: FaceId, n: Vec3, at: Point3) -> Option<f64> {
    let out = crate::cliff::outward_at(body, g, at)?;
    let round = match body.face(g)?.surface() {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => {
            let (z, r) = (c.frame().z().as_vec(), at - c.frame().origin());
            out.dot(r - z * r.dot(z)) > 0.0
        }
        _ => false,
    };
    let (cos, sin) = (out.dot(n), out.cross(n).length());
    (round && sin > SQUARE).then(|| cos.abs() / sin)
}

/// Whether a contact line `size` from the edges `lines` leaves the face over the wall: at an edge's
/// middle, or where the lines of two edges that meet do.
fn off_top(
    body: &Brep,
    lines: &[Line],
    size: f64,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut at: BTreeMap<(VertexId, FaceId), Vec<&Line>> = BTreeMap::new();
    let mut points = Vec::new();
    for l in lines {
        pay(budget, cx.stop, 1)?;
        points.push((l.top, l.mid + l.into * size));
        for v in body.edge(l.edge).into_iter().flat_map(scx_brep::Edge::ends) {
            at.entry((v, l.top)).or_default().push(l);
        }
    }
    for ((v, top), here) in at {
        pay(budget, cx.stop, 1)?;
        let ([a, b], Some(v)) = (here.as_slice(), body.vertex(v)) else {
            continue;
        };
        let cos = a.into.dot(b.into);
        if cos > -1.0 + SQUARE {
            points.push((top, v.point() + (a.into + b.into) * (size / (1.0 + cos))));
        }
    }
    for (top, p) in points {
        cx.stop.check()?;
        let on = crate::tight::on_face_within(body, top, p, tol, false, budget, cx.stop).map_err(
            |h| match h {
                Halt::Exhausted(x) => InsertError::Exhausted(x),
                Halt::Stopped => InsertError::Stopped,
            },
        )?;
        if on == Some(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Mouth {
    /// How far behind the walls the part under the floor is taken: past all the chamfers over them
    /// take under it, or to `far`, all round.
    ///
    /// The chamfer over a wall is one size wide from its edge and one behind the wall, and two walls
    /// that meet at any angle bound each other's, so under the floor it stays one size behind both.
    /// An upright's stands at a corner of the floor, on a line square to it, and past the wall's end
    /// the part goes on for [`Self::reach`] sizes at most: so no more than `1 + reach` from that
    /// corner, which lies before every wall.
    ///
    /// Where the floor's rim is round and a cut that far behind a wall would meet its chamfer's inner
    /// contact circle at a flat angle, or miss it, the chamfer has no clean end there, and the part is
    /// not cut behind that wall. Either way gives the same body: [`STEEP`] chooses the one that
    /// is easier to build and says nothing of what else stands there.
    ///
    /// One for each of the walls, in their order.
    fn behind(&self, body: &Brep, far: f64) -> Vec<f64> {
        let round: Vec<(Point3, f64)> = (self.rim.iter())
            .filter_map(|(e, _)| match body.edge(*e)?.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some((
                    self.floor.to_local(c.frame().origin()),
                    c.radius().mm() - self.size,
                )),
                _ => None,
            })
            .collect();
        let behind = |(o, n): &Side| {
            let behind = SPARE * (1.0 + self.reach?) * self.size;
            let grazes = round.iter().any(|(q, inner)| {
                let off = (q.x - o[0]) * n[0] + (q.y - o[1]) * n[1] + behind;
                off.abs() > STEEP * inner
            });
            (!grazes).then_some(behind)
        };
        (self.walls.iter())
            .map(|w| behind(w).unwrap_or(far))
            .collect()
    }

    /// What else of the part stands about the mouth. Nothing may be where its chamfers run under the floor: then the
    /// uprights and the floor's rim run on there whole, and what both steps of [`steps`] take is what the mouth's
    /// chamfers take. A hole or a groove across either would leave stock standing past it that no edge there is
    /// chamfered for, millimetres of it however little the groove goes in.
    ///
    /// That place is a slab one size deep under the floor, as far behind the walls as [`Self::behind`] says and
    /// one size in from a flat side of the rim, and its bounds are in it. Known faces are let into it by what they are, not
    /// by how far they reach in: the floor and its walls, those on the surface of a side of the rim, and a plane
    /// that has the whole part behind it, which ends the chamfers and parts nothing. Any other is told by its
    /// ends or its box, so one close to the place may be taken for one in it, and the ordinary blend answers.
    /// Only rounding is allowed for ([`ROUNDING`]): a face that ends on the floor's level is over the place, one
    /// that goes under it by any more is in it.
    ///
    /// A face is near the mouth within one size more to the sides, from the sunk floor up, but for the floor, the walls and the faces beside the picks themselves and a plane with the
    /// whole part behind it: a line drawn on such a face makes another face of it, which counts.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn about(
        &self,
        body: &Brep,
        over: &Extent3d,
        left: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<About, InsertError> {
        let near = ROUNDING * cx.doc.resolution().zone().mm();
        let behind = self.reach.map(|r| SPARE * (1.0 + r) * self.size);
        // a flat side by a point of it and its normal out of the part
        let mut sides: BTreeMap<FaceId, Option<(Point3, Vec3)>> = BTreeMap::new();
        for &(e, side) in &self.rim {
            pay(left, cx.stop, 1)?;
            sides.entry(side).or_insert_with(|| {
                let mid = edge_middle(body, e)?;
                Some((mid, flat_out(body, side, mid)?))
            });
        }
        let mut beside: BTreeSet<FaceId> = sides.keys().copied().collect();
        pay(left, cx.stop, self.tops.len())?;
        beside.extend(self.tops.iter().map(|t| t.1));
        let res = body.resolution();
        let mut about = About::Bare;
        for f in body.faces() {
            pay(left, cx.stop, 1)?;
            if self.own.contains(&f.id()) {
                continue;
            }
            let Some(at) = held_by(f, left, cx)? else {
                return Ok(About::InTheWay);
            };
            pay(
                left,
                cx.stop,
                at.len() * (2 + self.walls.len() + sides.len()),
            )?;
            let local: Vec<Point3> = at.iter().map(|p| self.floor.to_local(*p)).collect();
            let least = |of: &dyn Fn(&Point3) -> f64, at: &[Point3]| {
                at.iter().map(of).fold(f64::INFINITY, f64::min)
            };
            let low = least(&|p| p.z, &local);
            let deep = least(&|p| -p.z, &local);
            let back = self.walls.iter().map(|(o, n)| {
                let before = |p: &Point3| (p.x - o[0]) * n[0] + (p.y - o[1]) * n[1];
                least(&|p| -before(p), &local)
            });
            let back = back.fold(f64::NEG_INFINITY, f64::max);
            let inward = sides
                .values()
                .map(|s| s.map_or(f64::NEG_INFINITY, |(o, n)| least(&|p| (o - *p).dot(n), &at)));
            let inward = inward.fold(f64::INFINITY, f64::min);
            // within `more` of the place to the sides
            let within =
                |more: f64| behind.is_none_or(|b| back <= b + more) && inward <= self.size + more;
            let in_place = low < -near && deep <= self.size + near && within(near);
            let is_near = about == About::Bare
                && !beside.contains(&f.id())
                && deep <= SINK * self.size + near
                && within(self.size);
            if !in_place && !is_near {
                continue;
            }
            pay(left, cx.stop, sides.len())?;
            let on_side = sides.keys().any(|side| {
                let side = body.face(*side);
                side.is_some_and(|s| same_surface(s.surface(), f.surface(), over, res))
            });
            if (!on_side || is_near) && !bounds_all(body, f.id(), near, left, cx)? {
                if in_place && !on_side {
                    return Ok(About::InTheWay);
                }
                if is_near {
                    about = About::Near;
                }
            }
        }
        Ok(about)
    }

    /// The pieces `picks` of the uprights on `sunk`, the part with its floor sunk, with what runs on down from each:
    /// where a line drawn on the part ends at the upright, or at the floor's corner under it, the upright is
    /// more than one edge there, and its chamfer takes them all. Gives each such piece with the pick's own.
    ///
    /// How far down that goes, and whether what is met there is the upright's or an edge of something else on
    /// one line with it, does not matter: under the floor only what the rim's chamfer takes too is gone
    /// ([`steps`]).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn run_down(
        &self,
        (sunk, edges): (&Brep, &Beside),
        picks: &mut Vec<Piece>,
        zone: f64,
        left: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<RunOn, InsertError> {
        let local = |v: VertexId| Some(self.floor.to_local(sunk.vertex(v)?.point()));
        // an upright edge's ends, the lower first
        let ends = |x: EdgeId| {
            let edge = sunk.edge(x)?;
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = edge.shape()
            else {
                return None;
            };
            let [a, b] = edge.ends();
            let (p, q) = (local(a)?, local(b)?);
            let upright = fmath::hypot(p.x - q.x, p.y - q.y) <= zone;
            upright.then_some(if p.z < q.z { [a, b] } else { [b, a] })
        };
        let mut under: BTreeMap<VertexId, Vec<(EdgeId, VertexId)>> = BTreeMap::new();
        for y in edges.edges() {
            pay(left, cx.stop, 1)?;
            if let Some([low, high]) = ends(y) {
                under.entry(high).or_default().push((y, low));
            }
        }
        let mut held: BTreeSet<EdgeId> = picks.iter().map(|p| p.0).collect();
        let mut run = RunOn::new();
        for at in 0..picks.len() {
            let Some(&(own, pick)) = picks.get(at) else {
                continue;
            };
            let mut next = ends(own).map(|[low, _]| low);
            while let Some(v) = next.take() {
                pay(left, cx.stop, 1)?;
                for (y, low) in under.remove(&v).into_iter().flatten() {
                    pay(left, cx.stop, 1)?;
                    if held.insert(y) {
                        picks.push((y, pick));
                        run.insert(y, own);
                        next = Some(low);
                    }
                }
            }
        }
        Ok(run)
    }

    /// The prism on the space between the walls, each moved back by its own of `behind`, out to `far` from the
    /// floor's frame, over the heights `span` from the floor; `None` where it is not made.
    fn under(
        &self,
        behind: &[f64],
        span: [f64; 2],
        far: f64,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let mut at = vec![[-far, -far], [far, -far], [far, far], [-far, far]];
        for ((o, n), behind) in self.walls.iter().zip(behind) {
            noted(left, cx, |left, cx| pay(left, cx.stop, at.len()))?;
            let h = |p: &[f64; 2]| (p[0] - o[0]) * n[0] + (p[1] - o[1]) * n[1] + behind;
            let mut kept = Vec::with_capacity(at.len() + 1);
            for (i, p) in at.iter().enumerate() {
                let Some(q) = at.get((i + 1) % at.len()) else {
                    continue;
                };
                let (hp, hq) = (h(p), h(q));
                if hp >= 0.0 {
                    kept.push(*p);
                }
                if (hp > 0.0 && hq < 0.0) || (hp < 0.0 && hq > 0.0) {
                    let t = hp / (hp - hq);
                    kept.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
                }
            }
            at = kept;
        }
        self.prism(&self.floor, &at, span, left, cx)
    }

    /// `a` with `b` by `how` on what is `left`; `None` where it is refused.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop, or a defect.
    fn booled(
        &self,
        a: &Brep,
        b: &Brep,
        how: BooleanOp,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<NoItems>>, InsertError> {
        let work = |r: &Result<Done<NoItems>, _>| r.as_ref().map_or(0, |d| d.report.work);
        match on_balance(left, cx, |cx| boolean(a, b, how, cx), work)? {
            Ok(done) => Ok(Some(done)),
            Err(e) => failed(e, self.named, cx).map(|()| None),
        }
    }
}

/// What of the part stands about its mouth ([`Mouth::about`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum About {
    /// Nothing near it.
    Bare,
    /// Something near it and nothing where its chamfers run under the floor.
    Near,
    /// Something where they run.
    InTheWay,
}

/// Edges chamfered only because a pick runs on along them, each with that pick's own.
type RunOn = BTreeMap<EdgeId, EdgeId>;

/// Points whose convex hull holds face `f`: its corners where it is flat between straight edges, else those of
/// its box; `None` where it has none.
///
/// # Errors
///
/// A spent budget or a stop.
fn held_by(
    f: Face<'_>,
    left: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Point3>>, InsertError> {
    if matches!(f.surface(), Surface::Plane(_)) {
        let mut at = Vec::new();
        let mut straight = true;
        for u in f.uses() {
            pay(left, cx.stop, 1)?;
            straight &= matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            at.push(u.start().point());
        }
        if straight && !at.is_empty() {
            return Ok(Some(at));
        }
    }
    Ok(f.surface_box().map(|b| b.corners().to_vec()))
}

/// Whether face `f` is flat and the whole of `body` lies behind its plane, by the points that hold each face
/// ([`held_by`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn bounds_all(
    body: &Brep,
    f: FaceId,
    near: f64,
    left: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let at = body.face(f).and_then(|f| f.uses().next());
    let Some(at) = at.map(|u| u.start().point()) else {
        return Ok(false);
    };
    let Some(out) = flat_out(body, f, at) else {
        return Ok(false);
    };
    for g in body.faces() {
        pay(left, cx.stop, 1)?;
        // its own points are on it, but for rounding
        if g.id() == f {
            continue;
        }
        let Some(held) = held_by(g, left, cx)? else {
            return Ok(false);
        };
        pay(left, cx.stop, held.len())?;
        if held.iter().any(|p| (*p - at).dot(out) > near) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The edges of `body`, `edges` with their faces, through the middle of the pick `e` of `from`
/// ([`edges_through`]), on what is `left`; `None` where the pick has no middle.
fn through(
    (body, edges): (&Brep, &Beside),
    from: &Brep,
    e: EdgeId,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let Some(mid) = edge_middle_along(from, e) else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx().mm();
    let read = |cx: &mut Cx<'_>| edges_through(body, edges, mid, tol, None, cx);
    on_balance(left, cx, read, |_| 0)?
}

/// `blend`'s answer within the route of the pick `at` on what is `left`: `None` where it is refused.
///
/// # Errors
///
/// A spent budget, a stop, a defect, or an end whose place was not told.
fn step(
    body: &Brep,
    at: EdgeId,
    ask: &BlendAsk,
    opts: &BlendOptions,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let asks = core::slice::from_ref(ask);
    let earlier = crate::plan::Earlier::default();
    let build = |cx: &mut Cx<'_>| crate::insert::blend_seams(body, asks, opts, earlier, cx);
    let work = |r: &Result<Blended, InsertError>| r.as_ref().map_or(0, |m| m.done.report.work);
    match on_balance(left, cx, build, work)? {
        Ok(made) => Ok(Some(made)),
        Err(e) if e.end_unread() => Err(e.end_on_part(at)),
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The mouth of `asks`, where it is one ([`read`]), built as the module says; `None` for any other
/// request and where a step gives nothing, with nothing noted but the work.
///
/// The reading and every step are on what is `left`, charged once and noted in the scratch, whether
/// or not the mouth is built.
///
/// # Errors
///
/// A spent budget, a stop, or a defect of a step.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(m) = noted(left, cx, |left, cx| read(body, asks, opts, left, cx))? else {
        return Ok(None);
    };
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    let mark = cx.scratch.owed_mark();
    let Some((mut out, changes, faces, about)) = steps(body, asks, opts, &m, left, cx)? else {
        drop(cx.scratch.take_owed(mark));
        return Ok(None);
    };
    // what stands near the mouth may be in the chamfers' way unseen: then the ordinary blend answers
    if about != About::Bare {
        let told = cx.scratch.owed_mark();
        let ask = BlendAsk {
            edges: asks.iter().flat_map(|a| a.edges.iter().copied()).collect(),
            ..first.clone()
        };
        let right = m.is_what_the_cut_leaves(body, &out, &ask, opts, left, cx)?;
        drop(cx.scratch.take_owed(told));
        if !right {
            drop(cx.scratch.take_owed(mark));
            return Ok(None);
        }
    }
    let mut warnings = settle(&mut out, cx.scratch, mark);
    if opts.edge_overflow != EdgeOverflow::RollPast {
        warnings.extend(m.past.iter().map(|&e| crate::insert::rolled_past(e)));
    }
    let report = Report::new(warnings, Vec::new(), Vec::new(), left.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        faces,
        Vec::new(),
    )))
}

/// The faces `made` on the pieces `by`, each named by the picks it runs on, their chains counted
/// from `chains`. Each piece, face and name is paid for before it is read.
///
/// # Errors
///
/// The one `pay` gives.
fn named<E>(
    made: &[MadeFace],
    by: &[Piece],
    ask_of: &BTreeMap<EdgeId, usize>,
    chains: usize,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let mut picks: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for &(now, pick) in by {
        pay(1)?;
        picks.entry(now).or_default().push(pick);
    }
    let mut out = Vec::new();
    for f in made {
        pay(1)?;
        for &edge in picks.get(&f.edge).into_iter().flatten() {
            pay(1)?;
            if let Some(&ask) = ask_of.get(&edge) {
                out.push(MadeFace {
                    edge,
                    chain: f.chain + chains,
                    ask,
                    ..f.clone()
                });
            }
        }
    }
    Ok(out)
}

/// The part's own edges that the chamfered pieces `by` take in, by `c` from the part to the body those are of, and
/// that are no pick of `asked`: lines drawn on the part where a pick runs on, each with that pick. Each entry
/// and each origin is paid for before it is read.
///
/// # Errors
///
/// The one `pay` gives.
fn drawn_on<E>(
    c: &Changes,
    by: &[Piece],
    asked: &BTreeMap<EdgeId, usize>,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<RunOn, E> {
    let mut pick_of = RunOn::new();
    for &(now, pick) in by {
        pay(1)?;
        pick_of.entry(now).or_insert(pick);
    }
    let mut out = RunOn::new();
    let mut made: BTreeSet<EdgeId> = BTreeSet::new();
    let mut add = |e: EdgeId, pick: EdgeId| {
        if !asked.contains_key(&e) {
            out.entry(e).or_insert(pick);
        }
    };
    for (now, from) in &c.edges.created {
        pay(1 + from.as_slice().len())?;
        let Some(&pick) = pick_of.get(now) else {
            continue;
        };
        made.insert(*now);
        for o in from {
            if let Origin::Edge(e) = *o {
                add(e, pick);
            }
        }
    }
    for m in &c.edges.merged {
        pay(1 + m.absorbed.len() + m.taken.len())?;
        let Some(&pick) = pick_of.get(&m.survivor) else {
            continue;
        };
        for &e in &m.absorbed {
            add(e, pick);
        }
        for o in &m.taken {
            if let Origin::Edge(e) = *o {
                add(e, pick);
            }
        }
    }
    // one that no edit made is the part's own
    for (&now, &pick) in &pick_of {
        if !made.contains(&now) {
            add(now, pick);
        }
    }
    Ok(out)
}

/// The history `c` of a chamfer with the edges `run`, that no pick named, read as the one each runs on from: what
/// the chamfer made on them comes from the pick, and not from a line of the part that happens to lie there. Each entry and each origin is paid for before it is read.
///
/// # Errors
///
/// The one `pay` gives.
fn of_picks<E>(
    mut c: Changes,
    run: &RunOn,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Changes, E> {
    if run.is_empty() {
        return Ok(c);
    }
    let of = |o: &Origin| match o {
        Origin::Edge(e) => run.get(e).map_or(*o, |x| Origin::Edge(*x)),
        _ => *o,
    };
    // the faces too: an edge the join makes between two is named after what they come from
    let faces = c.faces.created.iter_mut().map(|(_, os)| os);
    let edges = c.edges.created.iter_mut().map(|(_, os)| os);
    let vertices = c.vertices.created.iter_mut().map(|(_, os)| os);
    for os in faces.chain(edges).chain(vertices) {
        pay(1 + os.as_slice().len())?;
        *os = Origins::new(os.iter().map(of).collect());
    }
    Ok(c)
}

/// The made faces of both operands of the join as they are in its result `body` after `changes`: those of the
/// first, `walls`, and of the second, `under`, each face with each pick once. The records are read once, each
/// entry and each origin of it paid for before.
///
/// # Errors
///
/// The one `pay` gives.
fn joined<E>(
    [walls, under]: [&[MadeFace]; 2],
    changes: &Changes,
    body: &Brep,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let kept = changes.faces.kept_index(&mut pay)?;
    let mut of_tool: BTreeMap<Entity, Vec<FaceId>> = BTreeMap::new();
    let tool = Operand::from_raw(1);
    let created = (changes.faces.created.iter()).map(|(f, os)| (*f, os.as_slice()));
    let merged = (changes.faces.merged.iter()).map(|m| (m.survivor, m.taken.as_slice()));
    for (f, from) in created.chain(merged) {
        pay(1)?;
        for o in from {
            pay(1)?;
            if let Origin::Operand(k, e @ Entity::Face(_)) = *o
                && k == tool
            {
                of_tool.entry(e).or_default().push(f);
            }
        }
    }
    let (mut out, mut known) = (Vec::new(), BTreeSet::new());
    let mut add = |m: &MadeFace, face: FaceId| {
        if body.face(face).is_some() && known.insert((face, m.edge)) {
            out.push(MadeFace { face, ..m.clone() });
        }
    };
    for m in walls {
        pay(1)?;
        for face in kept.of(m.face) {
            pay(1)?;
            add(m, face);
        }
    }
    for m in under {
        pay(1)?;
        for &face in of_tool.get(&Entity::Face(m.face)).into_iter().flatten() {
            pay(1)?;
            add(m, face);
        }
    }
    Ok(out)
}

/// The steps of [`blend`]: the body, its changes, the faces made and what stands about the mouth.
#[allow(clippy::type_complexity, clippy::too_many_lines)]
fn steps(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    m: &Mouth,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, Vec<MadeFace>, About)>, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let paid = |n: usize, left: &mut Budget, cx: &mut Cx<'_>| {
        noted(left, cx, |left, cx| pay(left, cx.stop, n))
    };
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    // the boxes of a body never asked for one are all read at once
    paid(body.face_slots() + body.edge_slots(), left, cx)?;
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let sink = SINK * m.size;
    let corners = bb.corners();
    let reach = corners.iter().map(|p| (*p - m.floor.origin()).length());
    let far = 2.0 * reach.fold(sink, f64::max) + sink;
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: first.size.clone(),
        section: first.section,
    };
    let about = noted(left, cx, |left, cx| m.about(body, &bb, left, cx))?;
    if about == About::InTheWay {
        return Ok(None);
    }
    // the floor sunk, the walls and their upright rims run on down in one piece
    cx.trace.event(Event::Phase("mouth.sink"));
    let Some(slot) = m.under(&vec![0.0; m.walls.len()], [-sink, 0.0], far, left, cx)? else {
        return Ok(None);
    };
    let Some(sunk) = m.booled(body, &slot, BooleanOp::Subtract, left, cx)? else {
        return Ok(None);
    };
    // the walls' feet and what else bounded the floor there go with it; a line drawn beside the slot stays
    let level = [(m.floor.origin(), m.floor.z().as_vec())];
    let merge = |cx: &mut Cx<'_>| {
        let mut meter = Meter::new(cx, 0, false, None)?;
        let within = [(&level[..], &slot)];
        caps_merged(
            &sunk.body,
            &within,
            &sunk.changes,
            &m.bounds,
            zone,
            &mut meter,
            cx,
        )
    };
    let merged = on_balance(left, cx, merge, |_| 0)??;
    let (sunk, changes) = match merged {
        Some((merged, c)) => {
            let c = noted(left, cx, |left, cx| {
                (sunk.changes).then_by(c, &merged, |o| o, |n| pay(left, cx.stop, n))
            })?;
            (merged, c)
        }
        None => (sunk.body, sunk.changes),
    };
    cx.trace.event(Event::Phase("mouth.walls"));
    let mut picks: Vec<Piece> = Vec::with_capacity(m.others.len());
    let beside = on_balance(left, cx, |cx| edges_beside(&sunk, cx), |_| 0)??;
    for &e in &m.others {
        let Some(through) = through((&sunk, &beside), body, e, left, cx)?.filter(|t| !t.is_empty())
        else {
            return Ok(None);
        };
        picks.extend(through.into_iter().map(|now| (now, e)));
    }
    let down = noted(left, cx, |left, cx| {
        m.run_down((&sunk, &beside), &mut picks, zone, left, cx)
    })?;
    let edges: BTreeSet<EdgeId> = picks.iter().map(|p| p.0).collect();
    let edges = edges.into_iter().collect();
    let Some(walls) = step(&sunk, m.named, &ask(edges), opts, left, cx)? else {
        return Ok(None);
    };
    // the part under the floor all the way down, the floor's rim run on behind the walls: whatever the sinking
    // and the chamfers of the step before took under the floor comes back with it, but for what the rim's
    // chamfers take of it as well
    cx.trace.event(Event::Phase("mouth.under"));
    paid(m.rim.len() * m.walls.len(), left, cx)?;
    let behind = m.behind(body, far);
    let Some(slab) = m.under(&behind, [-far, 0.0], far, left, cx)? else {
        return Ok(None);
    };
    let Some(slab) = m.booled(body, &slab, BooleanOp::Intersect, left, cx)? else {
        return Ok(None);
    };
    let kept = noted(left, cx, |left, cx| {
        slab.changes.faces.kept_index(|n| pay(left, cx.stop, n))
    })?;
    let at_level = |p: Point3| m.floor.to_local(p).z.abs() <= zone;
    // the faces the rim runs on along, with a pick on the side each is on: what is left of the side, and
    // the others on its surface, for a line drawn on the part may divide it
    let mut along: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    let mut sides: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    for &(e, side) in &m.rim {
        if sides.contains_key(&side) {
            continue;
        }
        sides.insert(side, e);
        for f in kept.of(side) {
            paid(1, left, cx)?;
            along.entry(f).or_insert(e);
        }
    }
    let res = body.resolution();
    for f in slab.body.faces() {
        paid(sides.len(), left, cx)?;
        let one = |side: &FaceId| {
            let side = body.face(*side);
            side.is_some_and(|s| same_surface(s.surface(), f.surface(), &bb, res))
        };
        if !along.contains_key(&f.id())
            && let Some((_, &e)) = sides.iter().find(|(side, _)| one(side))
        {
            along.insert(f.id(), e);
        }
    }
    // each edge of the rim run on
    let mut rims: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for (&f, &e) in &along {
        for x in (slab.body.face(f).into_iter()).flat_map(|f| f.uses().map(scx_brep::Use::edge)) {
            paid(1, left, cx)?;
            if at_level(x.start().point())
                && at_level(x.end().point())
                && edge_middle(&slab.body, x.id()).is_some_and(at_level)
            {
                rims.entry(x.id()).or_insert(e);
            }
        }
    }
    cx.trace.event(Event::Phase("mouth.rim"));
    // each piece named by the picks that lie in it: the wall's seam may part the picks' rim and not
    // this one, or this one and not the picks'
    // (every pick has one on the side it is on: one with none is not all chamfered here)
    let mut by: Vec<Piece> = Vec::new();
    let beside = on_balance(left, cx, |cx| edges_beside(&slab.body, cx), |_| 0)??;
    for &(e, _) in &m.rim {
        let through = through((&slab.body, &beside), body, e, left, cx)?;
        let mut on_rim = (through.into_iter().flatten())
            .filter(|now| rims.contains_key(now))
            .peekable();
        if on_rim.peek().is_none() {
            return Ok(None);
        }
        by.extend(on_rim.map(|now| (now, e)));
    }
    // and what they run on into behind the walls: a piece of the rim that something else parts from
    // them is not the mouth's
    let mut on: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &x in rims.keys() {
        for v in slab.body.edge(x).into_iter().flat_map(scx_brep::Edge::ends) {
            on.entry(v).or_default().push(x);
        }
    }
    let mut next: Vec<EdgeId> = Vec::new();
    for &(now, _) in &by {
        if rims.remove(&now).is_some() {
            next.push(now);
        }
    }
    let mut edges = next.clone();
    let mut run = RunOn::new();
    while let Some(x) = next.pop() {
        for v in slab.body.edge(x).into_iter().flat_map(scx_brep::Edge::ends) {
            for y in on.remove(&v).into_iter().flatten() {
                paid(1, left, cx)?;
                if let Some(e) = rims.remove(&y) {
                    by.push((y, e));
                    run.insert(y, run.get(&x).copied().unwrap_or(x));
                    edges.push(y);
                    next.push(y);
                }
            }
        }
    }
    edges.sort_unstable();
    let Some(under) = step(&slab.body, m.named, &ask(edges), opts, left, cx)? else {
        return Ok(None);
    };
    cx.trace.event(Event::Phase("mouth.join"));
    let (a, b) = (&walls.done.body, &under.done.body);
    let Some(joined) = m.booled(a, b, BooleanOp::Union, left, cx)? else {
        return Ok(None);
    };
    // the faces made, each named by the picks it runs on
    let mut ask_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, a) in asks.iter().enumerate() {
        paid(a.edges.len(), left, cx)?;
        for &e in &a.edges {
            ask_of.entry(e).or_insert(i);
        }
    }
    // both parts are the one body's, so what either kept of it is its own: a hole that lies in the
    // sunk space comes back with the part under the floor
    let (out, joined) = (joined.body, joined.changes);
    let (faces, changes) = noted(left, cx, |left, cx| {
        let mut pay = |n: usize| pay(left, cx.stop, n);
        let walls_made = named(&walls.made, &picks, &ask_of, 0, &mut pay)?;
        let chains = walls_made.iter().map(|f| f.chain + 1).max().unwrap_or(0);
        let under_made = named(&under.made, &by, &ask_of, chains, &mut pay)?;
        let faces = self::joined([&walls_made, &under_made], &joined, &out, &mut pay)?;
        let (above, below) = (walls.done, under.done);
        let lines = drawn_on(&changes, &picks, &ask_of, &mut pay)?;
        let step = of_picks(above.changes, &down, &mut pay)?;
        let above = changes.then_by(step, &above.body, |o| o, &mut pay)?;
        let above = of_picks(above, &lines, &mut pay)?;
        let lines = drawn_on(&slab.changes, &by, &ask_of, &mut pay)?;
        let step = of_picks(below.changes, &run, &mut pay)?;
        let below = (slab.changes).then_by(step, &below.body, |o| o, &mut pay)?;
        let below = of_picks(below, &lines, &mut pay)?;
        let changes = above.reunite_by(&below, joined, &out, &mut pay)?;
        let changes = own_by(changes, &faces, &mut pay)?;
        Ok::<_, InsertError>((faces, changes))
    })?;
    Ok(Some((out, changes, faces, about)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, UseGeom, VertexRecord};
    use scx_curve::Line;
    use scx_make::Span;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The reading of `ask` on `grant` units, stopped beforehand where `halt`: whether it found a mouth, and
    /// what it charged.
    fn reading(b: &Brep, ask: &BlendAsk, grant: u64, halt: bool) -> (Result<bool, ErrorKind>, u64) {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if halt {
            stop.set();
        }
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut left = Budget::new(grant);
        let asks = core::slice::from_ref(ask);
        let read = read(b, asks, &BlendOptions::default(), &mut left, cx);
        (read.map(|m| m.is_some()).map_err(|e| e.kind()), left.used())
    }

    /// The reading of the top of a plate of `n` sides, all of its rim picked but `open` edges side by
    /// side, on `grant` units: whether it answered, and what it charged.
    fn plate(n: u32, open: usize, grant: u64) -> (Result<bool, ErrorKind>, u64) {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let at = |i: u32| {
            let a = f64::from(i) * core::f64::consts::TAU / f64::from(n);
            Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at((i + 1) % n)));
        let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        let top = (body.faces())
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.5))
            .unwrap();
        let ask = BlendAsk {
            edges: top.uses().map(|u| u.edge().id()).skip(open).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
            section: Section::Chord,
        };
        reading(&body, &ask, grant, false)
    }

    /// A floor that is none is paid for by its edges, once each and not pair by pair, the picks before
    /// they are sorted; the reading ends on its last unit and not on one less.
    #[test]
    fn a_large_floor_turned_down_is_paid_for_edge_by_edge() {
        for open in [0, 1, 30] {
            let (small, few) = plate(60, open, u64::MAX);
            let (large, many) = plate(600, open, u64::MAX);
            assert_eq!((small, large), (Ok(false), Ok(false)), "{open}");
            assert!(
                few <= 20 * 60 && many <= 20 * 600,
                "{open}: {few} and {many}"
            );
            assert_eq!(plate(600, open, many).0, Ok(false), "{open}");
            for grant in [0, 100, many - 1] {
                let (got, used) = plate(600, open, grant);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{open}: {grant}");
                assert!(used <= grant + 1, "{open}: {used} of {grant}");
            }
        }
    }

    /// The block 40 x 40 x 20 with a slot 6 x 6 out of its side, and the six edges of the slot's mouth.
    fn slotted() -> (Brep, BlendAsk) {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut made = |at: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let whole = made([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
        let slot = made([0.0, -3.0, 14.0], [40.0, 6.0, 20.0]);
        let body = boolean(&whole, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let edges = [
            [20.0, 0.0, 14.0],
            [20.0, 3.0, 17.0],
            [20.0, -3.0, 17.0],
            [10.0, 3.0, 20.0],
            [10.0, -3.0, 20.0],
            [0.0, 0.0, 20.0],
        ];
        let ask = BlendAsk {
            edges: edges.iter().map(|p| edge_at(&body, *p)).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(7.0))),
            section: Section::Chord,
        };
        (body, ask)
    }

    /// The comparison with the cut tells the route's body from one with stock left within the cut, from one that lost
    /// stock beside it, and from one with as much of either, a box of 0.5 each time.
    #[test]
    fn the_comparison_tells_stock_left_from_stock_lost() {
        let (body, ask) = slotted();
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (opts, asks) = (BlendOptions::default(), core::slice::from_ref(&ask));
        let mut left = Budget::unlimited();
        let m = read(&body, asks, &opts, &mut left, cx).unwrap().unwrap();
        let made = steps(&body, asks, &opts, &m, &mut left, cx).unwrap();
        let (made, .., about) = made.unwrap();
        assert_eq!(about, About::Bare);
        let mut small = |at: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [Length::from_mm(0.5); 3], cx)
                .unwrap()
                .body
        };
        // the chamfers' foot over the side is at z 7, the wall's edge on the top 7 behind the slot
        let (within, beside) = (small([19.4, 0.0, 9.0]), small([-19.0, 0.0, 3.0]));
        let mut op = |a: &Brep, b: &Brep, how| boolean(a, b, how, cx).unwrap().body;
        let stands = op(&made, &within, BooleanOp::Union);
        let lost = op(&made, &beside, BooleanOp::Subtract);
        let both = op(&lost, &within, BooleanOp::Union);
        for (b, right) in [
            (&made, true),
            (&stands, false),
            (&lost, false),
            (&both, false),
        ] {
            let told = m.is_what_the_cut_leaves(&body, b, &ask, &opts, &mut left, cx);
            assert_eq!(told.unwrap(), right);
        }
    }

    fn edge_at(b: &Brep, [x, y, z]: [f64; 3]) -> EdgeId {
        let p = Point3::new(x, y, z);
        let mut ids = b.edges().map(scx_brep::Edge::id);
        ids.find(|&e| edge_middle(b, e).is_some_and(|m| (m - p).length() < 1e-6))
            .unwrap()
    }

    /// `b` with `n` sheets standing out of its edge `e` into the open, a triangle each.
    fn with_sheets(b: &Brep, e: EdgeId, n: u32) -> Brep {
        let doc = Document::default();
        let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape().clone() else {
            panic!("a line");
        };
        let ends = b.edge(e).unwrap().ends();
        let [p, q] = ends.map(|v| b.vertex(v).unwrap().point());
        let mid = p + (q - p) * 0.5;
        let along = (q - p) * (1.0 / (q - p).length());
        let [f, g] = beside(b, e).unwrap();
        let out = flat_out(b, f, mid).unwrap() + flat_out(b, g, mid).unwrap();
        let out = out * (1.0 / out.length());
        let mut draft = b.edit();
        let sides = {
            let face = draft.face_mut(f).unwrap();
            let front = b.face(f).unwrap().outward_flat().unwrap().1;
            let Surface::Plane(plane) = &face.surface else {
                panic!("a plane");
            };
            let natural = plane.frame().z().as_vec().dot(front) > 0.0;
            [face.sides[usize::from(!natural)]; 2]
        };
        for i in 0..n {
            let a = f64::from(i + 1) / f64::from(n + 1) - 0.5;
            let d = out * fmath::cos(a) + along.cross(out) * fmath::sin(a);
            let tip = mid + d;
            let top = draft.add_vertex(VertexRecord::new(tip)).unwrap();
            let plane = Frame::new(mid, along.cross(d), along).unwrap();
            let plane = Surface::Plane(scx_surface::Plane::new(plane));
            let used = |id: EdgeId, c: &Curve, over: Extent1d| {
                let image = scx_surface::pcurve_of(c, &plane, over, doc.resolution()).unwrap();
                let geom = UseGeom::Pcurve {
                    curve: image,
                    interval: over,
                };
                EdgeUse::new(id, Sense::Forward, geom)
            };
            let mut uses = vec![used(e, &curve, interval)];
            for (from, to, at) in [(q, tip, [ends[1], top]), (tip, p, [top, ends[0]])] {
                let line = Curve::Line(Line::new(from, to - from).unwrap());
                let over = Extent1d::new(0.0, 1.0).unwrap();
                let shape = EdgeShape::Curve {
                    curve: line.clone(),
                    interval: over,
                };
                let id = draft.add_edge(EdgeGeom::new(shape, at)).unwrap();
                uses.push(used(id, &line, over));
            }
            let face = FaceRecord::new(plane.clone(), sides, vec![LoopRecord::new(uses)]);
            draft.add_face(face).unwrap();
        }
        draft.order_fins(e, 1e-6).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// An edge that many faces share is no mouth's, whether it is picked or only bounds the floor: the reading
    /// passes it by its number of uses, so 600 sheets on it cost what one does, and a short grant and a stop
    /// are heard.
    #[test]
    fn an_edge_of_many_faces_is_not_walked() {
        let (body, ask) = slotted();
        assert_eq!(reading(&body, &ask, u64::MAX, false).0, Ok(true));
        let picked = [
            [20.0, 0.0, 14.0],
            [20.0, 3.0, 17.0],
            [10.0, 3.0, 20.0],
            [0.0, 0.0, 20.0],
        ];
        let feet = [[10.0, 3.0, 14.0], [0.0, 0.0, 14.0]];
        for at in picked.into_iter().chain(feet) {
            let e = edge_at(&body, at);
            assert_eq!(ask.edges.contains(&e), picked.contains(&at), "{at:?}");
            let [one, many] = [1, 600].map(|n| {
                let b = with_sheets(&body, e, n);
                assert_eq!(b.edge(e).unwrap().fins().len(), n as usize + 2, "{at:?}");
                b
            });
            let (got, units) = reading(&one, &ask, u64::MAX, false);
            assert_eq!(got, Ok(false), "{at:?}");
            assert!(units < 600, "{at:?}: {units}");
            assert_eq!(reading(&many, &ask, units, false), (got, units), "{at:?}");
            for grant in [0, units / 2, units - 1] {
                let (got, used) = reading(&many, &ask, grant, false);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{at:?}: {grant}");
                assert!(used <= units, "{at:?}: {used} of {grant}");
            }
            let halted = reading(&many, &ask, u64::MAX, true);
            assert_eq!(halted, (Err(ErrorKind::Cancelled), 0), "{at:?}");
        }
    }

    /// A block with `n` blocks beside it that were appended and taken away again: their slots stay.
    fn with_empty_slots(n: u32) -> Brep {
        let doc = Document::default();
        let made = |x: f64| {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [Length::from_mm(1.0); 3], cx)
                .unwrap()
                .body
        };
        let one = made(0.0);
        let mut draft = one.edit();
        for i in 0..n {
            draft.append(&made(f64::from(i + 1) * 3.0)).unwrap();
        }
        let faces: Vec<_> = draft.faces().map(Face::id).collect();
        for f in faces.into_iter().filter(|&f| one.face(f).is_none()) {
            draft.remove_face(f).unwrap();
        }
        let edges: Vec<_> = draft.edges().map(scx_brep::Edge::id).collect();
        for e in edges.into_iter().filter(|&e| one.edge(e).is_none()) {
            draft.remove_edge(e).unwrap();
        }
        let vertices: Vec<_> = draft.vertices().map(scx_brep::Vertex::id).collect();
        for v in vertices.into_iter().filter(|&v| one.vertex(v).is_none()) {
            draft.remove_vertex(v).unwrap();
        }
        let shells: Vec<_> = draft.shells().map(scx_brep::Shell::id).collect();
        for s in shells.into_iter().filter(|&s| one.shell(s).is_none()) {
            draft.remove_shell(s).unwrap();
        }
        let regions: Vec<_> = draft.regions().map(scx_brep::Region::id).collect();
        for r in regions.into_iter().filter(|&r| one.region(r).is_none()) {
            draft.remove_region(r).unwrap();
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The edges of a body are gathered once for all its picks, every slot paid for, an empty one too; each
    /// pick then pays for each edge it is told against, one it misses too. A short grant and a stop end
    /// either before it reads on.
    #[test]
    fn the_walks_for_the_picks_are_paid_for() {
        let doc = Document::default();
        // the pieces found by `picks` reads, the units of the gathering and of all
        let run = |b: &Brep, picks: usize, grant: u64, halt: bool| {
            let settings = Settings::new().with_budget(grant);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if halt {
                stop.set();
            }
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut left = cx.budget();
            let read = (|| {
                let beside = on_balance(&mut left, cx, |cx| edges_beside(b, cx), |_| 0)??;
                let gathered = left.used();
                let e = b.edges().next().unwrap().id();
                let mut found = 0;
                for _ in 0..picks {
                    let got = through((b, &beside), b, e, &mut left, cx)?;
                    found += got.unwrap().len();
                }
                Ok::<_, InsertError>((found, gathered))
            })();
            (read.map_err(|e| e.kind()), left.used())
        };
        let free = u64::MAX;
        let [none, some, many] = [0, 40, 400].map(with_empty_slots);
        let (few, bare) = run(&none, 3, free, false);
        let (found, first) = few.unwrap();
        assert_eq!(found, 3);
        for b in [&some, &many] {
            assert_eq!(b.edges().len(), 12);
            let empty = (b.edge_slots() - none.edge_slots()) as u64;
            assert!(empty >= 480, "{empty}");
            let (got, all) = run(b, 3, free, false);
            // once for the body, whatever the picks
            assert_eq!(got, Ok((3, first + empty)));
            assert_eq!(all, bare + empty);
            assert!(run(b, 3, all, false).0.is_ok());
            for grant in [0, first, empty / 2, all - 1] {
                let (got, used) = run(b, 3, grant, false);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{grant} of {all}");
                assert!(used <= grant + 256, "{used} of {grant}");
            }
            assert_eq!(run(b, 3, free, true), (Err(ErrorKind::Cancelled), 0));
        }
        let (_, twice) = run(&none, 6, free, false);
        assert_eq!(twice - first, 2 * (bare - first));
        assert!(bare - first >= 3 * 12, "each edge, met or missed");
    }
}
