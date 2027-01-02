// Written for solidcorex. Apache-2.0.
//! A picked edge that ends on a step's face which another blend has cut back within this one's section
//! (row `PF12383`): a stepped inside corner whose upper piece was rounded first, and whose lower piece is
//! then chamfered. The end face is what the step leaves about the corner, so the line the blend ends in
//! there runs out of it over the earlier blend's edge and back in. The ordinary end trims that face by
//! the whole line, and the face's boundary crosses itself.
//!
//! **The end** is the end face's plane, as at any end on a step: where the part goes on past the plane the
//! blend stops against it, and beside that the blend's own end is bare. So each piece is blended as it is
//! alone.
//!
//! **Where it applies** is read before any blend: a straight concave edge between flat faces or cylinders
//! along it, asked one constant size, ends alone on one plane the part's pocket goes on past, and an edge of
//! that face where it goes on, not one at the vertex, crosses the section strictly between its feet; or a
//! foot passes the end of the end face along its side and the side goes on: there the other piece was
//! blended first and wider, and the ordinary end has no face to stop that foot on. The face past that edge
//! then runs along the pick over its whole surface, as the other piece's blend does ([`Onto::read`]). One on
//! the end's own plane is more of the end, and its edges are asked in turn. One that stands across, or is no
//! plane or cylinder, may be the end wall going on past a bend, on which the blend ends too, and not on the
//! plane carried on: such an end is the ordinary blend's (row `PF12871`). A convex edge's end is the ordinary
//! blend's, which runs past such a face by the end's plane.
//!
//! **How it is built** ([`super::beside_openings`]): a block standing on the plane is joined to the part,
//! which makes the end face whole about the section; the blend ends on it; what the block gave is cut away.
//!
//! **What is looked at after.** Every other end is left to the ordinary blend. Of those, an end that lies
//! on one plane, near an edge of its end face with another bend than its own, and is not told to be crossed
//! or cannot be told (a convex edge, a law, two lengths, a conic, sides that are no planes or cylinders
//! along the edge, an edge of the end face that runs along the section) is [`Unread`]: once the blend is
//! made, its end face is asked whether its loops cross themselves, and only where the end lies on several
//! faces of that plane also whether the faces about it cross ([`held`]). A proved crossing refuses the call. Else
//! a pair the budget ran out on ends it as a spent budget, and one no budget settles leaves the body, whose
//! two faces owe the proof ([`Owed::CrossPairs`]).
//!
//! **What is not.** An end where several picks meet, one at an opening another rule ends, and one read as no
//! end on a step at all: a pick whose curve is no straight line, an end face that is no plane (as beside an
//! earlier blend that rolled on spline faces) or runs along the edge, faces on two planes, no edge of the end
//! face near the section, or only edges with the pick's own bend. Nor a curved edge at the pick's own vertex
//! that comes back across the section: the edges there give the feet and are not asked. And a wall whose
//! loops crossed already in the part given is excused, whatever crosses on it after: what is said of an end
//! face holds for one that came clean.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, KeptIndex, Vertex, VertexId};
use scx_check::Undecided;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{CurveSurfaceHit, Cylinder, Plane, Surface, intersect_curve};

use super::super::{FIND, Quadric, constant, end_onward, pay};
use super::{Feet, Forms, LoneEnd, Side, about, allowance, resolved, stands_off};
use crate::carry_on::{stopped, stops};
use crate::insert::{Blended, InsertError};
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, NoItems, Size};

/// An end on one plane near an edge of its end face, not told to be crossed: the blend is made there as it
/// is, and the end face looked at after ([`held`]; the [module docs](self) say which ends are none of these).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Unread {
    edge: EdgeId,
    wall: FaceId,
    /// Whether the end lies on more faces of one plane than one: a blend made before ends there too.
    parted: bool,
}

/// What [`end`] reads.
enum Read {
    /// Nothing near the section crosses it, or the end is not one on a step's plane: not looked at after.
    Whole,
    /// An edge of the end face crosses it.
    Crossed(Box<LoneEnd>),
    /// On a plane with an edge near the section, and not told to be crossed.
    Unread,
}

/// How many edges, poles or slots of a table a unit pays for where they are only passed over.
const PASSED: usize = 16;

/// How many pairs of faces are listed on one payment.
const PAIRS: usize = 1024;

/// What a read has passed over, [`PASSED`] items a unit.
#[derive(Default)]
struct Passed(usize);

impl Passed {
    /// Pays for `n` items more, before they are read: a unit and a poll of the stop as each block of
    /// [`PASSED`] begins.
    fn by(&mut self, n: usize, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
        let paid = self.0.div_ceil(PASSED);
        self.0 += n;
        match self.0.div_ceil(PASSED) - paid {
            0 => Ok(()),
            due => pay(due as u64, budget, cx),
        }
    }
}

/// What a box of the edge's curve reads: a spline's poles.
fn box_reads(x: Edge<'_>) -> usize {
    match x.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len(),
        _ => 1,
    }
}

/// The faces around `v` but `sides`, in the order of its edges and their fins, each once, each edge
/// and each fin paid for before it is read.
fn walls_at(
    body: &Brep,
    v: VertexId,
    sides: [FaceId; 2],
    passed: &mut Passed,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, InsertError> {
    let (mut out, mut seen) = (Vec::new(), BTreeSet::from(sides));
    for x in body.vertex(v).into_iter().flat_map(Vertex::edges) {
        passed.by(1, budget, cx)?;
        for fin in x.fins() {
            passed.by(1, budget, cx)?;
            if seen.insert(fin.face) {
                out.push(fin.face);
            }
        }
    }
    Ok(out)
}

/// The two faces of `x`, in the order of its fins; `None` where it has more or fewer.
fn sides_of(
    x: Edge<'_>,
    passed: &mut Passed,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<[FaceId; 2]>, InsertError> {
    let mut out: [Option<FaceId>; 2] = [None; 2];
    for fin in x.fins() {
        passed.by(1, budget, cx)?;
        match out {
            [None, _] => out[0] = Some(fin.face),
            [Some(a), None] if a != fin.face => out[1] = Some(fin.face),
            [Some(a), Some(b)] if a != fin.face && b != fin.face => return Ok(None),
            _ => {}
        }
    }
    Ok(match out {
        [Some(a), Some(b)] => Some([a, b]),
        _ => None,
    })
}

/// The start and direction of the line an edge's curve lies on, each pole paid for before it is read.
fn line_of(
    curve: &Curve,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Point3, Vec3)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    curve.line_within_paid(interval, tol, || pay(1, budget, cx))
}

/// The ends of the picked edges of `asks` whose end face an edge crosses within the section
/// ([module docs](self)), and those not read. `known` are the ends at openings, read before, and `before`
/// the scratch's count from which this call is charged.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12383: the picks and, where one ends alone, the tables its faces are found from; at each such end
// the edges and faces about it, 16 of all of these a unit, the forms of three faces and the boxes of its end
// face's edges held against the section's; past that only where one comes as near: the edge's bend and that of
// each such edge, and an intersection with it
pub(crate) fn level_ends(
    body: &Brep,
    asks: &[BlendAsk],
    known: &[LoneEnd],
    before: u64,
    forms: &mut Forms,
    cx: &mut Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Unread>), InsertError> {
    let mut budget = cx.budget();
    budget.charge(cx.scratch.charged().saturating_sub(before))?;
    let start = budget.uncounted();
    let found = read(body, asks, known, forms, &mut budget, cx);
    cx.scratch
        .note_charged(budget.uncounted().saturating_sub(start));
    found
}

/// [`level_ends`] on `budget`.
fn read(
    body: &Brep,
    asks: &[BlendAsk],
    known: &[LoneEnd],
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Unread>), InsertError> {
    let mut passed = Passed::default();
    let mut ask_of: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for ask in asks {
        for &e in &ask.edges {
            passed.by(1, budget, cx)?;
            ask_of.insert(e, ask);
        }
    }
    // the vertices more than one pick ends at: two blends meet at a corner there
    let (mut once, mut met) = (BTreeSet::new(), BTreeSet::new());
    for &e in ask_of.keys() {
        passed.by(1, budget, cx)?;
        for v in body.edge(e).into_iter().flat_map(Edge::ends) {
            if !once.insert(v) {
                met.insert(v);
            }
        }
    }
    let mut taken = BTreeSet::new();
    for l in known {
        passed.by(1, budget, cx)?;
        taken.insert((l.edge, l.v));
    }
    let mut stars = false;
    let (mut out, mut unread) = (Vec::new(), Vec::new());
    for (&e, ask) in &ask_of {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let alone = |v: &VertexId| !met.contains(v) && !taken.contains(&(e, *v));
        let mut ends = edge.ends().into_iter().filter(alone).peekable();
        if ends.peek().is_none() {
            continue;
        }
        let Some(sides) = sides_of(edge, &mut passed, budget, cx)? else {
            continue;
        };
        if !stars {
            body.read_stars_by(|n| passed.by(n, budget, cx))?;
            stars = true;
        }
        for v in ends {
            pay(1, budget, cx)?;
            let walls = walls_at(body, v, sides, &mut passed, budget, cx)?;
            let at = (e, v, sides, &walls[..]);
            match end(body, ask, at, (forms, &mut passed), budget, cx)? {
                Read::Whole => {}
                Read::Crossed(l) => out.push(*l),
                Read::Unread => {
                    let parted = walls.len() > 1;
                    let at = |&wall| Unread {
                        edge: e,
                        wall,
                        parted,
                    };
                    unread.extend(walls.iter().map(at));
                }
            }
        }
    }
    Ok((out, unread))
}

/// The outward normal of the face at `at`, on its boundary.
fn outward(
    body: &Brep,
    f: FaceId,
    at: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    if let Some(n) = crate::cliff::outward_at(body, f, at) {
        return Ok(Some(n));
    }
    match scx_bodyq::outward_normal_near(body, f, at, budget, cx.stop) {
        Ok(n) => Ok(n),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The end `v` of the pick `e` of `ask` between `faces`, on the end face `walls`: more than one face
/// where a blend made before left its own end beside the step's face, on its plane.
fn end(
    body: &Brep,
    ask: &BlendAsk,
    (e, v, faces, walls): (EdgeId, VertexId, [FaceId; 2], &[FaceId]),
    (forms, passed): (&mut Forms, &mut Passed),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Read, InsertError> {
    let (Some(edge), Some((at, chord, _)), Some(&wall)) =
        (body.edge(e), end_onward(body, e, v), walls.first())
    else {
        return Ok(Read::Whole);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Read::Whole);
    };
    let Some((_, line)) = line_of(curve, *interval, budget, cx)? else {
        return Ok(Read::Whole);
    };
    let onward = if line.dot(chord) < 0.0 { -line } else { line };
    // every edge of the end face but those at the vertex, whose crossings are the feet
    let mut rim = Vec::new();
    for (i, u) in walls
        .iter()
        .filter_map(|f| body.face(*f))
        .flat_map(Face::loops)
        .flat_map(scx_brep::Loop::uses)
        .enumerate()
    {
        if i.is_multiple_of(PASSED) {
            pay(1, budget, cx)?;
        }
        if !u.edge().ends().contains(&v) {
            rim.push(u.edge());
        }
    }
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    let Some(Quadric::Plane { normal, .. }) = forms.quadric(body, wall, budget, cx)? else {
        return Ok(Read::Whole);
    };
    let across = normal.dot(onward);
    if across.abs() <= FIND {
        return Ok(Read::Whole);
    }
    let zone = body.resolution().zone().mm();
    for f in walls.iter().skip(1) {
        pay(1, budget, cx)?;
        let on = matches!(forms.quadric(body, *f, budget, cx)?, Some(Quadric::Plane { origin, normal: n })
            if n.cross(normal).length() <= FIND && (origin - at).dot(n).abs() <= zone);
        // two end faces on two planes
        if !on {
            return Ok(Read::Whole);
        }
    }
    let mut sides = Vec::with_capacity(2);
    for f in faces {
        if let (Some(q), Some(out)) = (
            forms.quadric(body, f, budget, cx)?,
            outward(body, f, at, budget, cx)?,
        ) {
            sides.extend(Side::of(&q, onward, at, out));
        }
    }
    let Ok(sides) = <[Side; 2]>::try_from(sides) else {
        return Ok(Read::Unread);
    };
    let size = constant(&ask.size).and_then(|_| Feet::of(ask, e, faces, &sides));
    let Some(size) = size else {
        return Ok(Read::Unread);
    };
    // the section on the plane, whichever way the edge bends
    let onto = |c: Vec3| at + c - onward * (c.dot(normal) / across);
    let both: Vec<Vec3> = [Bend::Convex, Bend::Concave]
        .into_iter()
        .filter_map(|b| about(&sides, onward, size, b))
        .flatten()
        .collect();
    let Some(hull) = Extent3d::hull(both.iter().map(|c| onto(*c))) else {
        return Ok(Read::Unread);
    };
    let reach = both.iter().map(|c| c.length()).fold(0.0, f64::max);
    let fine = resolved(body, at, reach, cx);
    let mut near = Vec::new();
    for x in rim {
        passed.by(box_reads(x), budget, cx)?;
        let bx = x.curve_box();
        if bx.is_none_or(|b| b.min_distance_squared(&hull) <= fine * fine) {
            near.push(x);
        }
    }
    let rim = near;
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    let bend = match character(body, e, size.1, budget, cx.stop) {
        Ok(Character::Sharp(Bend::Concave)) => Bend::Concave,
        Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
        Ok(_) | Err(_) => return Ok(Read::Unread),
    };
    // where the pocket goes on past the end face, the edge there is convex. A concave one stands under a wall
    // that runs back along the pick, over whose end the blend runs: the ordinary blend's
    let mut past = Vec::with_capacity(rim.len());
    for x in rim {
        if goes_on(body, x, (size.1, bend), budget, cx)? {
            past.push(x);
        }
    }
    let mut rim = past;
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    // the end face looks back along the edge
    let Some(looks) = outward(body, wall, at, budget, cx)?.map(|n| n.dot(onward)) else {
        return Ok(Read::Unread);
    };
    if looks > 0.0 {
        return Ok(Read::Unread);
    }
    let Some(corners) = about(&sides, onward, size, bend) else {
        return Ok(Read::Unread);
    };
    let Some(cut) = Cut::of(ask, &sides, &corners, (at, onward), size.1, bend) else {
        return Ok(Read::Unread);
    };
    let mut crossed = false;
    let on_past = Onto {
        onward,
        normal,
        reach,
        fine,
    };
    // the end face and the pieces found to carry its plane on, whose own edges are then asked too
    let (mut level, mut asked) = (BTreeSet::new(), BTreeSet::new());
    for f in walls {
        pay(1, budget, cx)?;
        level.insert(*f);
    }
    let mut next = 0;
    while let Some(&x) = rim.get(next) {
        next += 1;
        pay(1, budget, cx)?;
        if !asked.insert(x.id()) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        pay(1, budget, cx)?;
        let (on, over, res) = (&cut.surface, &cut.over, body.resolution());
        let hits = match intersect_curve(curve, interval, on, over, res, budget, cx.stop) {
            Ok(hits) => hits,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Err(_) => return Ok(Read::Unread),
        };
        let within = hits.iter().find_map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => {
                cut.between_feet(*point, fine).then_some(*point)
            }
            CurveSurfaceHit::Overlap { .. } => None,
        });
        let Some(within) = within else {
            continue;
        };
        for f in x.fins().map(|u| u.face) {
            pay(1, budget, cx)?;
            if level.contains(&f) {
                continue;
            }
            match on_past.read(body, f, within, forms, budget, cx)? {
                Past::Along => crossed = true,
                Past::Across => return Ok(Read::Unread),
                Past::Level => {
                    level.insert(f);
                    let uses = body.face(f).into_iter().flat_map(Face::loops);
                    for x in uses.flat_map(scx_brep::Loop::uses).map(scx_brep::Use::edge) {
                        passed.by(1 + box_reads(x), budget, cx)?;
                        let bx = x.curve_box();
                        if !x.ends().contains(&v)
                            && bx.is_none_or(|b| b.min_distance_squared(&hull) <= fine * fine)
                            && goes_on(body, x, (size.1, bend), budget, cx)?
                        {
                            rim.push(x);
                        }
                    }
                }
            }
        }
    }
    if !crossed {
        crossed = passes(body, (v, faces, level), &cut, &on_past, forms, budget, cx)?;
    }
    if !crossed {
        return Ok(Read::Unread);
    }
    Ok(Read::Crossed(Box::new(LoneEnd {
        edge: e,
        next: None,
        v,
        wall,
        // the block is a quarter of this thick, half the section
        gap: 2.0 * reach,
        at,
        onward,
        plane: (at, normal * across.signum()),
        about: corners,
        ball: match cut.surface {
            Surface::Cylinder(_) => {
                stands_off(&sides, onward, [size.1; 2], bend).map(|c| (c, size.1))
            }
            _ => None,
        },
        far: f64::INFINITY,
        sides,
        bend,
        size,
        fill: false,
        level: true,
        near: allowance(body, at, reach, cx),
        fine,
    })))
}

/// Whether the pocket may go on past the edge `x` of an end face: not where the edge bends as the pick
/// does, under a wall that runs back along it.
fn goes_on(
    body: &Brep,
    x: Edge<'_>,
    (size, bend): (f64, Bend),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match character(body, x.id(), size, budget, cx.stop) {
        Ok(Character::Sharp(b)) if b == bend => Ok(false),
        Err(e) if stops(e.kind()) => Err(InsertError::Plan(e)),
        Ok(_) | Err(_) => Ok(true),
    }
}

/// How a face past an edge of the end face lies to the end.
enum Past {
    /// Along the pick, as the blend of the other piece of a stepped corner: the end is a step's.
    Along,
    /// On the end's own plane: a further piece of the end, which says nothing of what lies past it.
    Level,
    /// Neither, or not read: a wall that goes on past a bend.
    Across,
}

/// The end a face past it is held against: the picked edge's direction, the plane's normal, the section's
/// reach, and the length within which two places are one.
struct Onto {
    onward: Vec3,
    normal: Vec3,
    reach: f64,
    fine: f64,
}

impl Onto {
    /// How the face `f` lies, which leaves the end at `at`. Read from the kind of its whole surface, never
    /// from its normal at one point: a cylinder tangent to the end's plane has that plane's normal at the
    /// edge and leaves it further on. So a plane that holds the pick's direction, or a cylinder about it,
    /// is along; a plane that is the end's is level; each to within `fine` over the reach.
    fn read(
        &self,
        body: &Brep,
        f: FaceId,
        at: Point3,
        forms: &mut Forms,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Past, InsertError> {
        pay(1, budget, cx)?;
        let held = |off: f64| off * self.reach <= self.fine;
        Ok(match forms.quadric(body, f, budget, cx)? {
            Some(Quadric::Plane { origin, normal }) => {
                if held(normal.dot(self.onward).abs()) {
                    Past::Along
                } else if held(normal.cross(self.normal).length())
                    && (at - origin).dot(normal).abs() <= self.fine
                {
                    Past::Level
                } else {
                    Past::Across
                }
            }
            Some(Quadric::Cone { axis, tan, .. })
                if held(axis.cross(self.onward).length() + tan.abs()) =>
            {
                Past::Along
            }
            _ => Past::Across,
        })
    }
}

/// Whether a foot of the section on the end face's plane lies past the end of the end face's own straight
/// edge along that side, and on the side still: it goes on past the plane there, where the piece of the
/// corner over the step was blended wider than this one is. At least one face past that end runs along the
/// pick, and none stands across ([`Onto::read`]). Where a further piece of the end's plane begins there, its
/// own edge along the side is asked next. `level` is the end face and such pieces found before.
fn passes(
    body: &Brep,
    (v, faces, mut level): (VertexId, [FaceId; 2], BTreeSet<FaceId>),
    cut: &Cut,
    past: &Onto,
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let across = past.normal.dot(past.onward);
    for (side, foot) in faces.into_iter().zip(cut.feet) {
        let on = cut.at + foot - cut.onward * (foot.dot(past.normal) / across);
        let (mut from, mut seen) = (v, BTreeSet::from([v]));
        while let Some(far) = beyond(
            body,
            (from, side),
            &level,
            (cut.at, on, past.fine),
            budget,
            cx,
        )? {
            // the side ends before the foot, or its edges come round
            if !seen.insert(far.id()) || !holds(body, side, on, budget, cx)? {
                break;
            }
            let (mut along, mut more) = (false, false);
            for f in far.edges().flat_map(Edge::fins).map(|u| u.face) {
                pay(1, budget, cx)?;
                if f == side || level.contains(&f) {
                    continue;
                }
                match past.read(body, f, far.point(), forms, budget, cx)? {
                    Past::Along => along = true,
                    Past::Level => more = level.insert(f) || more,
                    Past::Across => return Ok(false),
                }
            }
            if along {
                return Ok(true);
            }
            if !more {
                break;
            }
            from = far.id();
        }
    }
    Ok(false)
}

/// The far end of the straight edge at `from` between the face `side` and one of `level`, where the point
/// `on` lies past it, farther from `at`.
fn beyond<'b>(
    body: &'b Brep,
    (from, side): (VertexId, FaceId),
    level: &BTreeSet<FaceId>,
    (at, on, fine): (Point3, Point3, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vertex<'b>>, InsertError> {
    let here = body.vertex(from).map(|w| w.point().distance(at));
    for x in body.vertex(from).into_iter().flat_map(Vertex::edges) {
        pay(1 + x.fins().len() as u64, budget, cx)?;
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        if !x.fins().any(|u| u.face == side)
            || !x.fins().any(|u| level.contains(&u.face))
            || line_of(curve, *interval, budget, cx)?.is_none()
        {
            continue;
        }
        let far = x.ends().into_iter().find(|w| *w != from);
        let Some(far) = far.and_then(|w| body.vertex(w)) else {
            continue;
        };
        let out = far.point().distance(at);
        if here.is_some_and(|h| out > h) && on.distance(at) > out + fine {
            return Ok(Some(far));
        }
    }
    Ok(None)
}

/// Whether the face `side` holds the point `on`; a point not told is not held.
fn holds(
    body: &Brep,
    side: FaceId,
    on: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match scx_bodyq::face_contains_paid(body, side, on, budget, cx.stop) {
        Ok(held) => Ok(held),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(false),
    }
}

/// The blend's face carried on, and where on it the blend lies.
struct Cut {
    surface: Surface,
    over: Extent2d,
    at: Point3,
    onward: Vec3,
    feet: [Vec3; 2],
}

impl Cut {
    /// The flat of a chamfer, or the cylinder of a round; `None` for another section.
    fn of(
        ask: &BlendAsk,
        sides: &[Side; 2],
        corners: &[Vec3],
        (at, onward): (Point3, Vec3),
        reach: f64,
        bend: Bend,
    ) -> Option<Self> {
        // each side's last corner
        let first = if matches!(sides[0], Side::Arc(..)) {
            2
        } else {
            1
        };
        let feet = [*corners.get(first)?, *corners.last()?];
        let wide = 4.0 * corners.iter().map(|c| c.length()).fold(reach, f64::max);
        let (surface, over) = match (&ask.size, ask.section) {
            (Size::Chamfer(_), Section::Chord) => {
                let normal = onward.cross(feet[1] - feet[0]);
                let frame = Frame::new(at + feet[0], normal, onward)?;
                let over = Extent2d::from_bounds(-wide, -wide, wide, wide)?;
                (Surface::Plane(Plane::new(frame)), over)
            }
            (Size::Radius(_), Section::Circle) => {
                let c = stands_off(sides, onward, [reach; 2], bend)?;
                let frame = Frame::new(at + c, onward, c)?;
                let round = Cylinder::new(frame, Length::from_mm(reach), Sense::Forward).ok()?;
                // round it by arc length
                let turn = round.domain().u.period()?;
                let over = Extent2d::from_bounds(0.0, -wide, turn, wide)?;
                (Surface::Cylinder(round), over)
            }
            _ => return None,
        };
        Some(Self {
            surface,
            over,
            at,
            onward,
            feet,
        })
    }

    /// Whether `p`, a point of the surface, lies on the blend's own section and off its feet by more than
    /// `fine`: between them, and on the edge's side of the line through them or on it.
    fn between_feet(&self, p: Point3, fine: f64) -> bool {
        let c = p - self.at;
        let c = c - self.onward * c.dot(self.onward);
        let [f0, f1] = self.feet;
        let run = f1 - f0;
        let long = run.dot(run);
        let along = (c - f0).dot(run) / long;
        // off the line through the feet
        let off = |q: Vec3| q - f0 - run * ((q - f0).dot(run) / long);
        let edge = off(Vec3::ZERO);
        along > 0.0
            && along < 1.0
            && off(c).dot(edge) >= -fine * edge.length()
            && (c - f0).length() > fine
            && (c - f1).length() > fine
    }
}

/// `made`, the blend of `body`, refused where the end face of an end of `unread` crosses itself, or, where
/// that end lies on several faces of one plane, two faces about it cross. A wall whose loops crossed in `body`
/// already is excused, whatever crosses on it now. A pair of faces no budget tells apart is owed on both. `before` is the scratch's count from which this call is charged.
///
/// # Errors
///
/// [`InsertError::EndFaceCrossed`]; a spent budget and a stop.
pub(crate) fn held(
    mut made: Blended,
    body: &Brep,
    unread: &[Unread],
    before: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if unread.is_empty() {
        return Ok(made);
    }
    // the blend's report may count more than the scratch
    let spent = cx.scratch.charged().saturating_sub(before);
    let spent = spent.max(made.done.report.work);
    let mut budget = cx.budget();
    budget.charge(spent)?;
    let mut pairs = Pairs::default();
    let crossed = first_crossed(&made, body, unread, &mut pairs, &mut budget, cx);
    let looked = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(looked);
    made.done.report.work += looked;
    match crossed? {
        None => {
            owe_open(&mut made.done, &pairs.open, cx);
            Ok(made)
        }
        Some(Unread { edge, wall, .. }) => Err(InsertError::EndFaceCrossed { edge, wall }),
    }
}

/// Notes on the finished result that whether the faces `open` cross others is not proved: on an edge or a
/// vertex of each, or in a warning where every one of them owes a proof already.
fn owe_open(done: &mut Done<NoItems>, open: &BTreeSet<FaceId>, cx: &mut Cx<'_>) {
    if open.is_empty() {
        return;
    }
    let mark = cx.scratch.owed_mark();
    for &f in open {
        cx.defer_at(Owed::CrossPairs, Some(Entity::Face(f)));
    }
    done.settle(cx.scratch, mark);
}

/// The pairs of faces asked whether they cross, and what was left open of them.
#[derive(Debug, Default)]
struct Pairs {
    asked: BTreeSet<(FaceId, FaceId)>,
    /// Whether the caller's budget ran out on one: a larger one asks it again.
    short: bool,
    /// The faces of each no budget settles: the test's own limit, or a contact it cannot tell.
    open: BTreeSet<FaceId>,
}

impl Pairs {
    fn left(&mut self, undecided: &[Undecided]) {
        for ((a, b), lost) in undecided.iter().filter_map(crate::room::left_open) {
            if lost {
                self.short = true;
            } else {
                self.open.extend([a, b]);
            }
        }
    }
}

/// The first end of `unread` whose end face, as `made` left it, is proved to cross itself, or, where a
/// blend made before ends there too, about whose blend two faces are proved to cross.
///
/// The history and the faces made are read once, each end face once, and each pair of faces asked once.
///
/// # Errors
///
/// A stop, and a spent budget: also where none is proved to cross and the budget ran out on a pair.
fn first_crossed(
    made: &Blended,
    body: &Brep,
    unread: &[Unread],
    pairs: &mut Pairs,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Unread>, InsertError> {
    let kept = made
        .done
        .changes
        .faces
        .kept_index(|n| pay(n as u64, budget, cx))?;
    // the faces made for each edge, read at the first end that asks for them
    let mut made_for: Option<BTreeMap<EdgeId, Vec<FaceId>>> = None;
    // the end faces found whole
    let mut whole = BTreeSet::new();
    for end in unread {
        pay(1, budget, cx)?;
        if !whole.contains(&end.wall) {
            if wall_crossed(&made.done.body, body, (end.wall, &kept), budget, cx)? {
                return Ok(Some(*end));
            }
            whole.insert(end.wall);
        }
        if !end.parted {
            continue;
        }
        if made_for.is_none() {
            let mut by_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
            for m in &made.made {
                pay(1, budget, cx)?;
                by_edge.entry(m.edge).or_default().push(m.face);
            }
            made_for = Some(by_edge);
        }
        let of_edge = made_for.as_ref().and_then(|m| m.get(&end.edge));
        // the faces made for the edge and those beside them, the new ends on the plane among them, and
        // what is left of the end face, which may lie over a new end without an edge of the blend
        let mut near: BTreeSet<FaceId> = BTreeSet::new();
        for f in kept.of(end.wall) {
            pay(1, budget, cx)?;
            near.insert(f);
        }
        for &f in of_edge.into_iter().flatten() {
            pay(1, budget, cx)?;
            near.insert(f);
            for u in made.done.body.face(f).into_iter().flat_map(Face::uses) {
                let fins = u.edge().fins();
                pay(1 + fins.len() as u64, budget, cx)?;
                near.extend(fins.map(|x| x.face));
            }
        }
        if faces_crossed(&made.done.body, &near, pairs, budget, cx)? {
            return Ok(Some(*end));
        }
    }
    if pairs.short {
        return Err(stopped(ErrorKind::Exhausted, cx));
    }
    Ok(None)
}

/// Whether the loops of a face `wall` of `body` went to in `now` cross, and `wall`'s own did not: a face that
/// came crossed is not the blend's doing.
pub(crate) fn wall_crossed(
    now: &Brep,
    body: &Brep,
    (wall, kept): (FaceId, &KeptIndex<FaceId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut crossed = |of: &Brep, f: FaceId| {
        pay(1, budget, cx)?;
        of.face(f).map_or(Ok(false), |face| {
            scx_check::loops_crossed(of, face, budget, cx.stop)
                .map(|found| found.is_some())
                .map_err(|e| stopped(e.kind(), cx))
        })
    };
    for f in kept.of(wall) {
        if crossed(now, f)? {
            return Ok(!crossed(body, wall)?);
        }
    }
    Ok(false)
}

/// Whether two of the faces `near` of `body` are proved to cross, but for those of `pairs` asked before; what is
/// left open is noted there. The pairs are paid for before they are listed, [`PAIRS`] at a time.
fn faces_crossed(
    body: &Brep,
    near: &BTreeSet<FaceId>,
    pairs: &mut Pairs,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut listed = near
        .iter()
        .flat_map(|a| near.range(a..).skip(1).map(move |b| (*a, *b)));
    let mut left = near.len() * near.len().saturating_sub(1) / 2;
    while left > 0 {
        let n = left.min(PAIRS);
        left -= n;
        pay(n as u64, budget, cx)?;
        let block: Vec<_> = listed
            .by_ref()
            .take(n)
            .filter(|p| pairs.asked.insert(*p))
            .collect();
        if block.is_empty() {
            continue;
        }
        match scx_check::faces_cross_pairs(body, &block, budget, cx.stop) {
            Ok((found, undecided)) if found.is_empty() => pairs.left(&undecided),
            Ok(_) => return Ok(true),
            Err(e) => return Err(stopped(e.kind(), cx)),
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests;
