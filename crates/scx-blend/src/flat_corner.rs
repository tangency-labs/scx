// Written for solidcorex. Apache-2.0.
//! Two picked edges of a narrow flat that are one corner (row `PF3962`, ruled by the owner
//! 12-14).
//!
//! **The case.** A vertical edge of a block broken by a narrow flat at 45 degrees (a hair-thin
//! chamfer nobody sees), and both edges of the flat rounded at `r` in one ask: the user means
//! "round this corner at `r`", one round tangent to the two side faces across the corner,
//! which takes the flat with it. Two rounds cut one by one do not build that: each is wider
//! than the flat ([`crate::Overflow::Off`]) and the crease trim refuses them as changing the same
//! faces ([`crate::RollWhy::Interacts`]); the pin fails to sew them (pin 1dd23931a8, probe in
//! research 88 `PF3962`). Rule B's `A ∩ B` (two crossing bands tied) is no answer either: it
//! holds only where the two bands' other faces are parallel (the owner's 12-14 Q1 (a)).
//!
//! **Read** ([`find`]), from closed forms before anything is built: a plane face `F` with one
//! loop of four line edges, two opposite of which, `e1` and `e2`, are asked as circular rounds
//! (radii `r1`, `r2`, one ask or two) or as equal chord chamfers (setback `d`), `F` meeting a
//! plane `A` at `e1` and a plane `B` at `e2`, both edges convex and parallel; the two picks'
//! bands on `F` overlap, so they cannot be cut side by side: `w < r1 tan(α1/2) + r2
//! tan(α2/2)` (`α` the turn between `F`'s and the side's outward normals), or `w < 2d`. Where
//! the bands fit, the picks are two blends, answered as before. `A` and `B` meet at an angle
//! (parallel planes hold no corner: rule B's case), along a line parallel to the edges, the
//! virtual corner `K`.
//!
//! - **Rounds** (rows `PF3962`, `PF4027`, `PF4029`): one round across the corner at the
//!   larger radius `r` (the owner's 12-14 ruling: the smaller pick is named,
//!   [`NotHonoured::CornerAtLarger`]). Where the bands overlap, its axis lies at least `r`
//!   inside `F`'s plane, so the round lies wholly behind `F` and takes it whole: at equal radii
//!   the two conditions are one (the two rounds' centres and the corner round's meet at the
//!   width where the bands just meet, `2 r tan(α/2)` at a symmetric flat, `0.83 r` at a 45
//!   degree flat on a square corner), so the corner round runs up to the width where the two
//!   rounds meet as one round, and the result goes on smoothly into two rounds past it, with
//!   no refused width between. The round's feet, `r cot(θ/2)` from `K` (`θ` the angle between
//!   `A` and `B`), lie on `A` and `B` themselves: the strip of each between its picked edge
//!   and the foot line holds no other edge of the face (each a line), so the round runs on the
//!   two side faces and nowhere else. A rib whose top is the flat and whose drafted walls meet
//!   far past the body (1 degree: the feet 57 mm down, past the walls) answers as before; one
//!   whose walls meet within reach (10 or 30 degrees) is rounded as its pointed twin is.
//! - **Chamfers**, only where one plane is asked for ([`ChamfersMeet::OnePlane`], row `PF8849`: else
//!   each stands alone, [`crate::swallowed`]; row `PF4028`, reading A of the owner's 12-14 ruling): one chamfer across
//!   the corner, set back `d` from the flat's own edges along `A` and `B` (measured from what
//!   is there, not from the cut-off corner `K`): the two-distance chamfer of `K`, its setbacks
//!   `d` plus each edge's distance from `K`. Its feet lie on `A` and `B` (the same strip test).
//!   The chamfer's plane cuts off the triangle (`K`, feet), which holds the sliver (`K`,
//!   `e1`, `e2`), so it takes the flat whole at any width where the bands overlap. Past
//!   `w = 2d` the two chamfers fit and are cut as asked; the two results differ there (one
//!   plane against two), as the reading asks.
//!
//! `A` and `B` share no edge before the flat goes, so its deletion leaves them one, the
//! corner.
//!
//! **Built.** The flat is deleted, `A` and `B` closing to their sharp corner
//! (`scx_local::delete_faces`, the four-neighbour collapse), and that corner's edge is blended
//! in the asks' place. Because the flat separates the corner from what the blend leaves (the
//! round's axis behind `F`, its feet on `A` and `B` past `e1` and `e2`; the chamfer's feet past
//! them), the material the deletion adds (the sliver between `F` and the corner) lies inside
//! what the blend takes: the result is the body less the corner's region, no point outside the
//! body. The asked edges' intent carries to the blend in their place (07 §12 rule 2), the
//! larger round's pick answering. The flat is reported gone:
//! [`scx_brep::op::WarningKind::FeatureRemoved`] on `F` with [`Removal::Rounded`] and a
//! record: its area, and bound 0, since the result is exact (the sliver the deletion adds is
//! taken whole by the blend, so nothing moves the volume from the exact one).
//!
//! **A run of flats** (row `PF7483`). Where the bands overlap on several flats in a row, each
//! beside the next across a picked edge ([`Run`]), the picks are one corner only where the
//! faces either side of the whole run make one that a ball of the round's radius fits, clear
//! of every flat ([`Run::one_corner`]); the flats then go one at a time. A pentagon's uprights
//! rounded past its inner circle have no such corner (the run closes on itself, or turns too
//! far): no ball rests on two of its sides clear of the rest, each round stands on its own and
//! neighbours are trimmed by each other where they cross, `A ∩ B` ([`each_alone`], built by the
//! insert's tie of crossing bands). The pin (`run_out::plan_past_swallowed_edges`) cuts every
//! run of more than one strip so.
//!
//! **Ends picked too** (row `PF7484`, the pin's `blend::consume`). An end edge of the flat may
//! be asked as well (a cube's corner over a small cut of its upright: the top's front, cut and
//! right edges and the cut's two uprights), at the rounds' own radius, where the end face's
//! edges either side of it are asked at that radius too: the corner's round then runs into
//! theirs as the uncut corner's does. The rounds of those edges only take more away, so the
//! sliver still lies in what is taken, and the end edge's own round would take nothing the
//! corner's leaves: its axis too lies `r` behind the flat, in front of the corner's. That pick
//! goes with the flat, answered by the corner as the flat's other picks are.
//!
//! **A flat of an earlier chamfer between two picks** (row `PF8950`, the pin's
//! `blend::fill_past_flat`, #38369). At a step's foot one inside edge and two outside ones meet.
//! With one outside edge chamfered before, its flat `F` stands between the other two, which then
//! share no vertex: chamfered now, each ended on `F`'s plane, and the fill stopped there with a
//! small tetrahedron of the floor left open beside it, unsaid. [`earlier`] reads such a corner,
//! where the three chamfers' flats meet on the fill's own flat, strictly between its two edges
//! (an earlier flat wider than that ends both picks, as before). `F` then goes as a flat corner's
//! does, and its edge is chamfered again at the setbacks `F` stood at, beside the picks: the
//! mitre the three make in one call. `F` keeps its name in the changes and is not reported made.
//! The pin joins the tetrahedron on after its chamfers instead; the bodies are the same, but
//! where an equal pick's rail runs through `F`'s own corner the picks alone do not trim here.
//! Read from planes and lines, so a flat drawn in a sketch is read as a chamfer's. Where a pick is
//! an edge of `F` itself, on the side or at its top, it would go with `F`, and without the cure the
//! notch stays open: refused by name ([`InsertError::FlatPicked`]), as is any other pick the
//! deletion does not leave the edge it was. A pick on `F`'s floor or wall edge is answered as before.
//!
//! **Not taken** (the blend answers as before): a round on one edge and a chamfer on the other,
//! unequal chamfers, conic chamfers, concave flats, curved faces, a flat with an end
//! edge asked but as above, turn rules or setbacks on the picks, or a corner whose sliver
//! another face reaches into deeper than the deletion's section tolerance, twice the resolution
//! (row `PF4058`; shallower, the deletion closes the corner over it). An end face the flat
//! stands on (a concave end, as a column on a base) is taken, square to the edges or not: the
//! deletion closes the corner on it, or refuses by name where its patches run into the base
//! (as on main from about 0.1 rad of slope), never the silent normal path. A curved end face
//! the flat stands in (a trough bending up toward it, or a curved face not read in closed
//! form) is not taken: the deletion's patches run into the base it rises to. A flat whose end
//! edge is a curve (its end face curved across the flat: a column on a hump not running along
//! the flat, or under a dome, row `PF4148`) is taken as one with straight ends: the sliver's
//! end there reaches the edge's farthest point along the edges, and the record's area is
//! enclosed by the flat's width times its reach. Declined, the hump corner went down the
//! normal path to a Full-clean wrong body with no warning (`th 45`, R1/1.5, rel 1.9e-3 to
//! 3.2e-3). A curved end edge whose enclosure reaches across the edges past the strip between
//! them (a coin standing proud of the flat, row `PF4237`) is not taken: the flat is no longer
//! in the strip that bound and the sliver assume. An end face that collapses to a point over
//! the corner (a sphere's pole, a cone's apex, a horn torus's or a procedural revolution's
//! pole, [`Surface::pole_lines`]) is not taken: the deletion cannot carry a face through it.
use scx_brep::op::{Cx, Mm, NotHonoured, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::corner::{BlendOptions, ChamfersMeet};
use crate::edge_reach::{Found, Framed};
use crate::flat::line_of;
use crate::plan::Character;
use crate::runout::outward;
use crate::{Bend, BlendAsk, Chamfer, InsertError, Size};

/// A narrow flat whose two asked edges are one corner ([`find`]).
#[derive(Debug, Clone)]
pub(crate) struct FlatCorner {
    /// The flat.
    pub flat: FaceId,
    /// Its two asked edges: the one whose pick the corner's blend answers for (the larger
    /// round's, row `PF4027`), and the other.
    pub edges: [EdgeId; 2],
    /// The two faces either side, `sides[i]` across the flat's edge `edges[i]`.
    pub sides: [FaceId; 2],
    /// The corner's blend: its size (a chamfer's setbacks measured from the flat's edges,
    /// `PF4028`) and section.
    pub size: Size,
    /// The corner blend's section.
    pub section: Section,
    /// The smaller round's pick, rounded at the larger radius (`PF4027`): its edge and the
    /// radius asked on it.
    pub smaller: Option<(EdgeId, f64)>,
    /// The flat's end edges asked too, which go with it (row `PF7484`).
    pub ends: Vec<EdgeId>,
    /// The record of the flat's removal: its area, bound 0 (the result is exact).
    pub removed: Removed,
}

/// What an asked edge of a flat is asked as, where [`find`] reads it.
#[derive(Debug, Clone, Copy)]
enum Pick {
    /// A circular round of this radius.
    Round(f64),
    /// A chord chamfer set back this far along both faces.
    Chamfer(f64),
}

/// A line edge's point and unit direction, within `tol`.
pub(crate) fn line(body: &Brep, e: EdgeId, tol: f64) -> Option<(Point3, Vec3, f64)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (p, d) = line_of(curve, *interval, tol)?;
    let len = (edge.end().point() - edge.start().point()).length();
    let n = d.length();
    (n > 0.0).then(|| (p, d / n, len))
}

/// The two faces of `e`, `None` unless it has exactly two distinct ones.
pub(crate) fn two_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let fins: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    match fins.as_slice() {
        [a, b] if a != b => Some([*a, *b]),
        _ => None,
    }
}

/// What `e` is asked as, where its ask is a circular round of one radius or a chord chamfer
/// of one setback.
fn pick_of(asks: &[BlendAsk], e: EdgeId) -> Option<Pick> {
    let ask = asks.iter().find(|a| a.edges.contains(&e))?;
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(Pick::Round(r.mm())),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(Pick::Chamfer(d.mm())),
        _ => None,
    }
}

/// `tan(α/2)` for the turn `α` between unit normals `a` and `b`: a round of radius `r` on
/// their edge reaches `r tan(α/2)` across either face.
fn half_turn_tan(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length() / (1.0 + a.dot(b))
}

/// The first narrow flat of `body` whose two asked edges are one corner (module docs), or
/// `None`.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    resolution: Resolution,
) -> Option<FlatCorner> {
    let tol = resolution.approx().mm();
    if !opts.setbacks.is_empty() {
        return None;
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let turned = |e: EdgeId| opts.edge_turns.iter().any(|t| t.edge == e);
    for &e1 in &asked {
        if pick_of(asks, e1).is_none() {
            continue;
        }
        let Some(faces) = two_faces(body, e1) else {
            continue;
        };
        for flat in faces {
            if let Some(found) = flat_at(
                body,
                asks,
                &asked,
                flat,
                e1,
                opts.chamfers_meet,
                (tol, resolution.zone().mm(), resolution.xsect().mm()),
            ) && !found.edges.iter().chain(&found.ends).any(|&e| turned(e))
            {
                return Some(found);
            }
        }
    }
    None
}

/// A flat between a picked inside edge and a picked outside one (module docs).
#[derive(Debug, Clone)]
pub(crate) struct EarlierFlat {
    /// The flat.
    pub(crate) flat: FaceId,
    /// The faces it was cut from: the inside edge's wall, then the outside edge's side.
    pub(crate) sides: [FaceId; 2],
    /// The chamfer it is of their corner, its first distance along the wall.
    pub(crate) size: Size,
    /// A picked edge of the flat itself, on the side or at its top, that would go with it.
    pub(crate) picked: Option<EdgeId>,
}

/// A plane by a point on it and its normal.
type At = (Point3, Vec3);

/// The point three planes meet in, solved about `near`; `None` where they meet in none.
fn meet([p, q, r]: [At; 3], near: Point3) -> Option<Point3> {
    let (qr, rp, pq) = (q.1.cross(r.1), r.1.cross(p.1), p.1.cross(q.1));
    let det = p.1.dot(qr);
    // unit normals: a corner flatter than this holds no point worth the name (the pin's CORNER)
    if det.is_nan() || det.abs() <= 1e-9 {
        return None;
    }
    let off = |s: At| (s.0 - near).dot(s.1);
    Some(near + (qr * off(p) + rp * off(q) + pq * off(r)) / det)
}

/// The part of `to` square to the unit `n`, of length 1.
fn square(to: Vec3, n: Vec3) -> Option<Vec3> {
    (to - n * to.dot(n)).normalized().map(Vec3::from)
}

/// The first flat of an earlier chamfer that stands between two picks whose chamfers meet past it
/// (module docs), or `None`.
pub(crate) fn earlier(
    body: &Brep,
    asks: &[BlendAsk],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EarlierFlat>, crate::PlanError> {
    let mut bend = |e: EdgeId, d: f64| match crate::plan::character(body, e, d, budget, stop) {
        Ok(Character::Sharp(b)) => Ok(Some(b)),
        Err(x @ (crate::PlanError::Exhausted(_) | crate::PlanError::Stopped)) => Err(x),
        Ok(_) | Err(_) => Ok(None),
    };
    let mut chamfers: Vec<(EdgeId, f64)> = Vec::new();
    // (any other pick is blended beside them)
    let picks: Vec<EdgeId> = asks.iter().flat_map(|a| &a.edges).copied().collect();
    for &e in &picks {
        if let Some(Pick::Chamfer(d)) = pick_of(asks, e) {
            chamfers.push((e, d));
        }
    }
    if chamfers.len() < 2 {
        return Ok(None);
    }
    for &(e, d) in &chamfers {
        for at_end in [false, true] {
            for swapped in [false, true] {
                // the shape first, from planes and lines alone; how its edges bend after
                let read = earlier_at(
                    body,
                    (&picks, &chamfers),
                    (e, d),
                    [at_end, swapped],
                    resolution,
                );
                let Some((found, [low, wall_side, flat_side, convex])) = read else {
                    continue;
                };
                let (inside, outside) = (Some(Bend::Concave), Some(Bend::Convex));
                if bend(e, d)? == inside
                    && bend(low, d)? == inside
                    && bend(wall_side, d)? == outside
                    && bend(flat_side, d)? == outside
                    && bend(convex, d)? == outside
                {
                    return Ok(Some(found));
                }
            }
        }
    }
    Ok(None)
}

/// [`earlier`] past one end of the pick `e` chamfered `d`, its first face the floor or, `swapped`,
/// its second; with the flat's edges on the floor, on the wall and on the side, and the other
/// pick.
fn earlier_at(
    body: &Brep,
    (picks, chamfers): (&[EdgeId], &[(EdgeId, f64)]),
    (e, d): (EdgeId, f64),
    [at_end, swapped]: [bool; 2],
    resolution: Resolution,
) -> Option<(EarlierFlat, [EdgeId; 4])> {
    let tol = resolution.approx().mm();
    let asked = |e: EdgeId| chamfers.iter().find(|c| c.0 == e).map(|c| c.1);
    let ([f0, f1], edge) = (two_faces(body, e)?, body.edge(e)?);
    let (floor, wall) = if swapped { (f1, f0) } else { (f0, f1) };
    let (v, back) = if at_end {
        (edge.end(), edge.start())
    } else {
        (edge.start(), edge.end())
    };
    // the two edges beside `x` at `v`, the one on `f` first
    let others = |v: scx_brep::Vertex<'_>, x: EdgeId, f: FaceId| -> Option<[EdgeId; 2]> {
        let all: Vec<EdgeId> = v
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&o| o != x)
            .collect();
        let [a, b] = *all.as_slice() else {
            return None;
        };
        let on = |o| two_faces(body, o).map(|fs| fs.contains(&f));
        match (on(a)?, on(b)?) {
            (true, false) => Some([a, b]),
            (false, true) => Some([b, a]),
            _ => None,
        }
    };
    let [low, wall_side] = others(v, e, floor)?;
    let flat = side(body, floor, low)?;
    if flat == wall
        || !two_faces(body, wall_side)?.contains(&wall)
        || side(body, wall, wall_side)? != flat
    {
        return None;
    }
    let along_low = body.edge(low)?;
    let far = if along_low.start().id() == v.id() {
        along_low.end()
    } else {
        along_low.start()
    };
    let [convex, flat_side] = others(far, low, floor)?;
    let beside = side(body, floor, convex)?;
    if [floor, wall, flat].contains(&beside)
        || !two_faces(body, flat_side)?.contains(&flat)
        || side(body, flat, flat_side)? != beside
        // a pick on the flat's floor or wall edge has the flat between two picks of its own: as before
        || picks.contains(&low)
        || picks.contains(&wall_side)
    {
        return None;
    }
    let dc = asked(convex)?;
    // the flat is one loop of four lines
    let ring: Vec<EdgeId> = match body.face(flat)?.loops().collect::<Vec<_>>().as_slice() {
        [l] => l.uses().map(|u| u.edge().id()).collect(),
        _ => return None,
    };
    let [high] = *(ring.iter().copied())
        .filter(|x| ![low, wall_side, flat_side].contains(x))
        .collect::<Vec<_>>()
        .as_slice()
    else {
        return None;
    };
    if ring.len() != 4 {
        return None;
    }
    for x in [e, low, wall_side, flat_side, convex, high] {
        line(body, x, tol)?;
    }
    let normal = |f: FaceId| outward(body, f);
    let (up, n_w, n_f, n_s) = (
        normal(floor)?,
        normal(wall)?,
        normal(flat)?,
        normal(beside)?,
    );
    let (at, far_at) = (v.point(), far.point());
    let out: Vec3 = (at - back.point()).normalized()?.into();
    // the fill's flat (its floor runs out before the wall, its wall up from the floor) and the
    // cut's (each face runs back from the edge)
    let plane = |p: Point3, a: Vec3, b: Vec3, t: Vec3, d: f64| -> Option<At> {
        Some((p + a * d, t.cross(b - a).normalized()?.into()))
    };
    let along_cut = line(body, convex, tol)?.1;
    let fill = plane(at, square(n_w, up)?, square(up, n_w)?, out, d)?;
    let cut = plane(far_at, -square(n_s, up)?, -square(up, n_s)?, along_cut, dc)?;
    let (ground, level) = ((at, up), (at, n_f));
    let on_flat = meet([fill, level, ground], at)?;
    let on_cut = meet([fill, cut, ground], at)?;
    let meets = meet([cut, level, ground], at)?;
    let top = meet([fill, cut, level], at)?;
    // the three flats meet above the floor and before the wall, inside the side; the fill's rail
    // runs from the flat's plane to the other pick's rail, both within their edges; and that rail
    // leaves the floor short of the flat's far end. The pin also asks that it leave the floor no
    // further back than the inside edge's end (picks no larger than the earlier chamfer), which
    // its tetrahedron needs and the mitre does not
    let low_line = (far_at - at).normalized().map(Vec3::from)?;
    let on_low = |p: Point3| (p - at).dot(low_line);
    let length = |a: Point3, b: Point3| (a - b).length();
    let cut_edge = body.edge(convex)?;
    let holds = (top - at).dot(up) > tol
        && (top - at).dot(n_w) > tol
        && (top - far_at).dot(n_s) < -tol
        && (on_cut - on_flat).dot(out) > tol
        && (on_cut - at).dot(n_f) > tol
        && (at - on_flat).dot(out) < length(at, back.point()) - tol
        && length(on_cut, far_at) < length(cut_edge.start().point(), cut_edge.end().point()) - tol
        && on_low(on_flat) < -tol
        && on_low(meets) < length(far_at, at) - tol;
    if !holds {
        return None;
    }
    // the corner the flat was cut from, and how far each of its edges stands from it
    let k = meet([(at, n_w), (far_at, n_s), ground], at)?;
    let t: Vec3 = n_w.cross(n_s).normalized()?.into();
    let legs = [at, far_at].map(|p| {
        let off = p - k;
        (off - t * off.dot(t)).length()
    });
    // the sliver the flat's deletion fills is clear of the rest of the body
    let cap = side(body, flat, high)?;
    let sliver = Sliver::new(
        body,
        (flat, n_f),
        [(at, n_w), (far_at, n_s)],
        (k, t),
        [low, high],
        (tol, resolution.zone().mm(), resolution.xsect().mm()),
    )?;
    if sliver.met(body, &[flat, wall, beside, floor, cap])? {
        return None;
    }
    let [first, second] = legs.map(Length::from_mm);
    let size = Size::Chamfer(if (legs[0] - legs[1]).abs() <= tol {
        Chamfer::Equal(first)
    } else {
        Chamfer::Distances {
            first,
            second,
            along: wall,
        }
    });
    let sides = [wall, beside];
    Some((
        EarlierFlat {
            flat,
            sides,
            size,
            picked: [flat_side, high].into_iter().find(|x| picks.contains(x)),
        },
        [low, wall_side, flat_side, convex],
    ))
}

/// The side face across `e` from `flat`.
fn side(body: &Brep, flat: FaceId, e: EdgeId) -> Option<FaceId> {
    let [x, y] = two_faces(body, e)?;
    Some(if x == flat { y } else { x })
}

/// [`find`] at one flat `flat` of asked edge `e1`.
fn flat_at(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &[EdgeId],
    flat: FaceId,
    e1: EdgeId,
    meet: ChamfersMeet,
    (tol, zone, reach): (f64, f64, f64),
) -> Option<FlatCorner> {
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let ring: Vec<EdgeId> = face.loops().next()?.uses().map(|u| u.edge().id()).collect();
    let [a, b, c, d] = ring.as_slice() else {
        return None;
    };
    let ring = [*a, *b, *c, *d];
    let i = ring.iter().position(|&x| x == e1)?;
    let e2 = *ring.get((i + 2) % 4)?;
    let ends = [*ring.get((i + 1) % 4)?, *ring.get((i + 3) % 4)?];
    if e2 == e1 {
        return None;
    }
    // the opposite edge is asked, as the same kind
    let (p1, p2) = (pick_of(asks, e1)?, pick_of(asks, e2)?);
    let (sa, sb) = (side(body, flat, e1)?, side(body, flat, e2)?);
    // the flat's other edges are not asked, or run into the corner as its rounds do
    let gone: Vec<EdgeId> = ends.into_iter().filter(|e| asked.contains(e)).collect();
    if !gone
        .iter()
        .all(|&e| end_rolls(body, asks, flat, e, ([sa, sb], [p1, p2]), tol) == Some(true))
    {
        return None;
    }
    // the end faces, across the flat's two other edges: the corner's blend runs out through
    // them, as the pointed twin's does, square to the edges or not (row PF4057)
    let caps = [side(body, flat, ends[0])?, side(body, flat, ends[1])?];
    if caps.iter().any(|c| [flat, sa, sb].contains(c)) {
        return None;
    }
    if sa == sb || sa == flat || sb == flat || share_edge(body, sa, sb)? {
        return None;
    }
    // several flats in a row are one corner, or each pick stands alone (row PF7483)
    let run = Run::of(body, asks, flat, [e1, e2], tol)?;
    if run.flats.len() > 1 && !run.one_corner(body, asks, tol)? {
        return None;
    }
    let (n_f, n_a, n_b) = (outward(body, flat)?, outward(body, sa)?, outward(body, sb)?);
    let (q1, t1, len1) = line(body, e1, tol)?;
    let (q2, t2, len2) = line(body, e2, tol)?;
    // parallel edges: the far one's direction off the near one's within tol over its length
    if t1.cross(t2).length() * len1.max(len2) > tol {
        return None;
    }
    // each edge convex: the flat runs from it behind the other face's plane
    let across = q2 - q1;
    let off = across - t1 * across.dot(t1);
    let w = off.length();
    if n_a.dot(off) >= -tol || n_b.dot(-off) >= -tol {
        return None;
    }
    // the corner line, where A and B meet, and the line r inside both, each where it crosses
    // the plane square to the edges at q1 (one 3 x 3 solve by Cramer's rule); A and B
    // parallel hold no corner
    let den = n_a.dot(n_b.cross(t1));
    // (parallel too where they part by no more than the tolerance over the flat, as two nets put
    // on their planes do by their roundings: the corner would be as far off as those say)
    if den.abs() * len1.max(len2).max(w) <= tol {
        return None;
    }
    let at = |ha: f64, hb: f64| -> Point3 {
        let ht = t1.dot(q1 - Point3::ORIGIN);
        Point3::ORIGIN + (n_b.cross(t1) * ha + t1.cross(n_a) * hb + n_a.cross(n_b) * ht) / den
    };
    let (ha, hb) = (n_a.dot(q1 - Point3::ORIGIN), n_b.dot(q2 - Point3::ORIGIN));
    let k = at(ha, hb);
    let blend = match (p1, p2) {
        (Pick::Round(r1), Pick::Round(r2)) => {
            // the two rounds' bands on the flat overlap: they cannot be cut side by side
            // (where they fit, they are two rounds, answered as before). Where they overlap
            // the corner's round at the larger radius lies wholly behind the flat (its axis
            // r inside the flat's plane: both hold, or neither, where the bands just meet),
            // so it takes the flat whole, up to the width where the two rounds meet as one
            // (rows PF3962, PF4029)
            if w >= r1 * half_turn_tan(n_a, n_f) + r2 * half_turn_tan(n_b, n_f) {
                return None;
            }
            let r = r1.max(r2);
            let x = at(ha - r, hb - r);
            // the axis behind the flat, which the overlap gives; read within tol, which
            // only rounding moves it by
            if n_f.dot(x - q1) > -r + tol {
                return None;
            }
            // the round's feet, at r from its axis on A and on B (r cot(θ/2) from the
            // virtual corner k), on the two side faces themselves (row PF3962, ruled 12-14)
            for (side, e, foot) in [(sa, e1, x + n_a * r), (sb, e2, x + n_b * r)] {
                // a side that is itself a flat of the run goes next (row PF7483): the run's
                // corner has its feet on the faces past them all
                if !run.flats.contains(&side)
                    && !feet_on(body, side, e, &caps, (t1, foot - k), foot, tol)?
                {
                    return None;
                }
            }
            Corner::Round { r1, r2 }
        }
        // each stands alone unless one plane is asked for (row PF8849, Brett D159)
        (Pick::Chamfer(_), Pick::Chamfer(_)) if meet.is_ridge() => return None,
        (Pick::Chamfer(d1), Pick::Chamfer(d2)) => {
            // equal chamfers whose bands on the flat overlap (each sets back d along it):
            // one chamfer across the corner, set back d from the flat's own edges on A and B
            // (reading A, the owner's 12-14 ruling, row PF4028)
            if (d1 - d2).abs() > tol || w >= d1 + d2 {
                return None;
            }
            let mut setbacks = [0.0; 2];
            for (s, (side, e, q)) in setbacks.iter_mut().zip([(sa, e1, q1), (sb, e2, q2)]) {
                // the edge's distance from the corner, along its side square to the edges
                let to = q - k;
                let out = to - t1 * to.dot(t1);
                let at_edge = out.length();
                if at_edge <= 0.0 {
                    return None;
                }
                let foot = k + out * ((at_edge + d1) / at_edge);
                if !feet_on(body, side, e, &caps, (t1, foot - k), foot, tol)? {
                    return None;
                }
                *s = at_edge + d1;
            }
            Corner::Chamfer {
                first: setbacks[0],
                second: setbacks[1],
            }
        }
        _ => return None,
    };
    // the sliver between the flat and the corner, which the flat's deletion fills, is clear
    // of the rest of the body: a corner pointing into another arm of the part is no corner
    // the deletion can close, and the picks are answered as before (row PF4058)
    let sliver = Sliver::new(
        body,
        (flat, n_f),
        [(q1, n_a), (q2, n_b)],
        (k, t1),
        ends,
        (tol, zone, reach),
    )?;
    if sliver.met(body, &[flat, sa, sb, caps[0], caps[1]])? {
        return None;
    }
    // a curved end face that collapses to a point over the corner (a sphere's pole or a
    // cone's apex above `K`, a procedural revolution's generator end on its axis: every pole
    // `Surface::pole_lines` lists, row PF4237): the deletion's face carried over the sliver
    // would run through that point, which it cannot bound (`PoleNeedsEdge`, a defect), so the
    // read declines and the picks are answered as on main (row PF4148)
    for cap in caps {
        if body
            .face(cap)?
            .surface()
            .pole_lines()
            .into_iter()
            .flatten()
            .any(|p| sliver.over(p.point))
        {
            return None;
        }
    }
    let straight = ends.iter().all(|&e| line(body, e, tol).is_some());
    let removed = Removed {
        how: Removal::Rounded,
        // a trapezoid (its two asked edges parallel, its ends lines), its ends square to
        // them or not; with a curved end (on a hump or under a dome, row PF4148) at most
        // its width times its reach along the edges, which encloses it
        area: if straight {
            w * (len1 + len2) / 2.0
        } else {
            w * (sliver.span.1 - sliver.span.0)
        },
        // exact: the sliver between the flat and the corner is inside what the blend
        // takes, so the volume stands nowhere off the exact one
        bound: 0.0,
        owed: None,
    };
    let (edges, sides, size, section, smaller) = match blend {
        Corner::Round { r1, r2 } if r2 > r1 + tol => (
            [e2, e1],
            [sb, sa],
            Size::Radius(Length::from_mm(r2)),
            Section::Circle,
            Some((e1, r1)),
        ),
        Corner::Round { r1, r2 } => (
            [e1, e2],
            [sa, sb],
            Size::Radius(Length::from_mm(r1)),
            Section::Circle,
            (r1 > r2 + tol).then_some((e2, r2)),
        ),
        Corner::Chamfer { first, second } => (
            [e1, e2],
            [sa, sb],
            Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(first),
                second: Length::from_mm(second),
                along: sa,
            }),
            Section::Chord,
            None,
        ),
    };
    Some(FlatCorner {
        flat,
        edges,
        sides,
        size,
        section,
        smaller,
        ends: gone,
        removed,
    })
}

/// Whether the end edge `e` of `flat`, asked beside its two picks (`picks`, whose other faces
/// are `sides`), runs into their corner as the uncut corner's rounds do (row `PF7484`): all
/// rounds of one radius, `e` convex on a plane end face, and that face's edges with both
/// sides, at the ends of `e`, asked at the same radius.
fn end_rolls(
    body: &Brep,
    asks: &[BlendAsk],
    flat: FaceId,
    e: EdgeId,
    (sides, picks): ([FaceId; 2], [Pick; 2]),
    tol: f64,
) -> Option<bool> {
    let Some(Pick::Round(r)) = pick_of(asks, e) else {
        return Some(false);
    };
    let same = |p: Pick| matches!(p, Pick::Round(x) if (x - r).abs() <= tol);
    if !picks.into_iter().all(same) {
        return Some(false);
    }
    let cap = side(body, flat, e)?;
    let n = outward(body, cap)?;
    let (at, _, _) = line(body, e, tol)?;
    // the flat runs from `e` behind the end face's plane
    let deepest = body
        .face(flat)?
        .loops()
        .flat_map(|l| l.uses().map(|u| n.dot(u.start().point() - at)))
        .fold(0.0, f64::min);
    if deepest >= -tol {
        return Some(false);
    }
    let edge = body.edge(e)?;
    let corners = [edge.start().id(), edge.end().id()];
    Some(sides.into_iter().all(|s| {
        body.edges().any(|g| {
            let of: Vec<FaceId> = g.fins().map(|f| f.face).collect();
            of.len() == 2
                && of.contains(&s)
                && of.contains(&cap)
                && (corners.contains(&g.start().id()) || corners.contains(&g.end().id()))
                && pick_of(asks, g.id()).is_some_and(same)
        })
    }))
}

/// Whether the bands of asked edges `e` and `g` on the plane face `f` overlap: both rounds or
/// both chord chamfers, on parallel convex lines, `f` narrower between them than the two
/// bands together ([`flat_at`]'s read).
fn overlap(
    body: &Brep,
    asks: &[BlendAsk],
    f: FaceId,
    [e, g]: [EdgeId; 2],
    tol: f64,
) -> Option<bool> {
    let n = outward(body, f)?;
    let n_e = outward(body, side(body, f, e)?)?;
    let n_g = outward(body, side(body, f, g)?)?;
    overlap_on(body, asks, [e, g], [n, n_e, n_g], tol, 0.0)
}

/// [`overlap`] with the outward normals of the shared face and of the face past each edge, each
/// size read `more` larger than asked.
fn overlap_on(
    body: &Brep,
    asks: &[BlendAsk],
    [e, g]: [EdgeId; 2],
    [n, n_e, n_g]: [Vec3; 3],
    tol: f64,
    more: f64,
) -> Option<bool> {
    let (p, q) = (pick_of(asks, e)?, pick_of(asks, g)?);
    let (at_e, t, len_e) = line(body, e, tol)?;
    let (at_g, u, len_g) = line(body, g, tol)?;
    if t.cross(u).length() * len_e.max(len_g) > tol {
        return Some(false);
    }
    let across = at_g - at_e;
    let off = across - t * across.dot(t);
    if n_e.dot(off) >= -tol || n_g.dot(-off) >= -tol {
        return Some(false);
    }
    let bands = match (p, q) {
        (Pick::Round(r), Pick::Round(s)) => {
            (r + more) * half_turn_tan(n_e, n) + (s + more) * half_turn_tan(n_g, n)
        }
        (Pick::Chamfer(d), Pick::Chamfer(c)) => d + c + 2.0 * more,
        _ => return Some(false),
    };
    Some(off.length() < bands)
}

/// The nets to put on the planes they are before `asks` are read (row `PF7483`): where the
/// bands of two asked edges overlap, or meet within the edges' accuracy, on a face they share and one of the faces read there is a
/// NURBS face proved a plane, every such face round the asked edges. Everything that reads
/// overlapping bands ([`find`], [`each_alone`], the insert's tie of crossing bands) reads
/// planes, so a body on nets answers as the body does. So too where one band is as wide as its face
/// beside an end face that runs on ([`as_wide_as_its_face`], row `PF8754`), and where a boss, a hole or a
/// pocket on one of an asked edge's two faces comes into its band ([`feature_in_band`], row `PF8697`): what
/// keeps it ([`crate::keep_features`]) reads planes. Empty elsewhere, and with promotion disabled
/// ([`crate::flat::Flats::plane`] reads no net then): the nets then stay.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: the lines of the asked edges beside a net; its recognition only where two of them on
// one face are parallel, or where a face beside a net has an inner loop, whose edges are read
// against the band: their boxes, and the curves of those whose boxes come over it
pub(crate) fn nets(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<OnNets, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let picks: Vec<(EdgeId, [FaceId; 2], Vec3, f64)> = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| {
            pick_of(asks, e)?;
            let faces = two_faces(body, e)?;
            let (_, t, long) = line(body, e, tol)?;
            Some((e, faces, t, long))
        })
        .collect();
    let mut flats = crate::flat::Flats::default();
    let all = || asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    for (k, &(e, on_e, t, long)) in picks.iter().enumerate() {
        for &(g, on_g, u, other) in picks.iter().skip(k + 1) {
            if !on_e.iter().chain(&on_g).any(|&f| net(f))
                || t.cross(u).length() * long.max(other) > tol
            {
                continue;
            }
            let Some(&f) = on_e.iter().find(|f| on_g.contains(f)) else {
                continue;
            };
            let past = |on: [FaceId; 2]| on.into_iter().find(|&x| x != f);
            let (Some(a), Some(b)) = (past(on_e), past(on_g)) else {
                continue;
            };
            let mut normal = |x: FaceId| flats.outward(body, x, budget, cx);
            let (Some(n), Some(n_e), Some(n_g)) = (normal(f)?, normal(a)?, normal(b)?) else {
                continue;
            };
            // bands that meet within the edges' accuracy too: the face between is taken at its
            // limit ([`crate::taken_whole`], row `PF7618`). Its own test allows some roundings
            // more than that accuracy; read twice as wide this one always holds first
            let more = [e, g]
                .iter()
                .filter_map(|&x| body.edge(x))
                .map(|x| 2.0 * crate::chain::accuracy(body, x))
                .fold(0.0, f64::max);
            if overlap_on(body, asks, [e, g], [n, n_e, n_g], tol, more) == Some(true) {
                return Ok(OnNets {
                    planes: flats.round_edges(body, &all(), budget, cx)?,
                    else_refused: None,
                });
            }
        }
    }
    for &(e, on_e, t, _) in &picks {
        if !on_e.into_iter().any(net) {
            continue;
        }
        let wide = as_wide_as_its_face(body, asks, (e, on_e, t), &mut flats, budget, cx)?;
        let Some(wide) = wide else { continue };
        let else_refused = wide.untold.then_some(wide.undecided);
        let edges_of = |f: FaceId| {
            body.face(f)
                .into_iter()
                .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        };
        // where both faces are used up, the faces past the far edges the rails come to rest on, too
        let far = on_e.into_iter().filter(|_| wide.both).flat_map(edges_of);
        let all = asks
            .iter()
            .flat_map(|a| a.edges.iter().copied())
            .chain(far)
            .collect();
        let mut planes = flats.round_edges(body, &all, budget, cx)?;
        if wide.loose {
            planes = Vec::new();
        }
        let mut unset = Vec::new();
        for (f, s) in &mut planes {
            let (Surface::Plane(p), Some(n)) = (&*s, flats.outward(body, *f, budget, cx)?) else {
                continue;
            };
            match through_its_vertices(body, *f, n, p, budget, cx)? {
                Some(set) => *s = Surface::Plane(set),
                None => unset.push(*f),
            }
        }
        // one that cannot be set there leaves the closed form nothing to read a width by that is not told
        // from the face's. A width that is told is read off the edge's own two faces alone (row
        // PF9280): with those set, any other that cannot be stays the net it is, one past the far edges of
        // a blend as wide as both (row PF9125) among them
        let own = on_e.iter().any(|f| unset.contains(f));
        if own || (else_refused.is_some() && !unset.is_empty()) {
            planes.clear();
        } else {
            planes.retain(|(f, _)| !unset.contains(f));
        }
        if planes.is_empty() && else_refused.is_none() {
            // a width that is told, and no planes to read it by: a feature in the band asks for them
            break;
        }
        return Ok(OnNets {
            planes,
            else_refused,
        });
    }
    // after the width: a blend as wide as its face with a feature in its band is held to both rules
    for &(e, on, ..) in &picks {
        if !on.iter().any(|&f| net(f))
            || !on
                .iter()
                .any(|&f| inner_loops(body, asks, f).next().is_some())
        {
            continue;
        }
        let [Some(a), Some(b)] = [
            flats.outward(body, on[0], budget, cx)?,
            flats.outward(body, on[1], budget, cx)?,
        ] else {
            continue;
        };
        if feature_in_band(body, asks, e, (on, [a, b]), tol, budget, cx.stop)? {
            return Ok(OnNets {
                planes: flats.round_edges(body, &all(), budget, cx)?,
                else_refused: None,
            });
        }
    }
    Ok(OnNets::default())
}

/// The inner loops of `f` with no asked edge: a boss's foot or the mouth of a hole or pocket. The
/// outer loop, a record's first, is none of these: an edge asked round a boss's foot or a basin's
/// rim has it all round.
fn inner_loops<'a>(
    body: &'a Brep,
    asks: &'a [BlendAsk],
    f: FaceId,
) -> impl Iterator<Item = scx_brep::Loop<'a>> {
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    body.face(f)
        .into_iter()
        .flat_map(|f| f.loops().skip(1))
        .filter(move |l| l.uses().all(|u| !asked(u.edge().id())))
}

/// Whether the band of the asked line edge `e` reaches a loop inside one of its two faces `on`,
/// planes facing out along the normals given: an edge of the loop comes over the rectangle
/// between the edge's ends and as wide as the band ([`overlap_on`]'s), or within `tol` of it. A
/// box in the world's axes grows as the body turns, so an edge's box only shows that it does not.
///
/// # Errors
///
/// A spent budget or a stop.
fn feature_in_band(
    body: &Brep,
    asks: &[BlendAsk],
    e: EdgeId,
    (on, [a, b]): ([FaceId; 2], [Vec3; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (Some((at, along, len)), Some(edge), Some(pick)) =
        (line(body, e, tol), body.edge(e), pick_of(asks, e))
    else {
        return Ok(false);
    };
    let width = match pick {
        Pick::Round(r) => r * half_turn_tan(a, b),
        Pick::Chamfer(d) => d,
    };
    for (f, out) in on.into_iter().zip([a, b]) {
        // the band's frame: along the edge's chord, into the face, off the face. A fitted edge is a
        // line within `tol`, but its tangent at an end may point well off the chord. The face lies
        // to its loop's left about its own normal, which runs into a solid in front of it
        let frame = body.face(f).and_then(|face| {
            let u = face.uses().find(|u| u.edge().id() == e)?;
            let solid = face.shell(FaceSide::Front).region().is_solid();
            let with = u.start().id() == edge.start().id();
            let off = if solid == with { -out } else { out };
            Frame::new(at, off, along)
        });
        let Some(frame) = frame else {
            continue;
        };
        for u in inner_loops(body, asks, f).flat_map(scx_brep::Loop::uses) {
            if edge_over(&u.edge(), &frame, [len, width], tol, budget, stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether edge `x` comes over the rectangle from `frame`'s origin to `size` in its plane, or
/// within `tol` of it: a straight one clipped by the four sides, any other by enclosures of its
/// pieces ([`Framed::least`]). An edge that is not read does.
///
/// # Errors
///
/// A spent budget or a stop.
fn edge_over(
    x: &scx_brep::Edge<'_>,
    frame: &Frame,
    size: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    budget.charge(1)?;
    let clear = |lo: f64, hi: f64, size: f64| hi < -tol || lo > size + tol;
    if let Some(over) = x.bounding_box() {
        let at = over.corners().map(|p| frame.to_local(p));
        let span = |of: fn(&Point3) -> f64| {
            let of = at.iter().map(of);
            (
                of.clone().fold(f64::INFINITY, f64::min),
                of.fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let ((x0, x1), (y0, y1)) = (span(|p| p.x), span(|p| p.y));
        if clear(x0, x1, size[0]) || clear(y0, y1, size[1]) {
            return Ok(false);
        }
    }
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return Ok(true);
    };
    curve_over(curve, *interval, frame, size, tol, budget, stop)
}

/// [`edge_over`] of the edge's curve.
///
/// # Errors
///
/// A spent budget or a stop.
fn curve_over(
    curve: &Curve,
    interval: Extent1d,
    frame: &Frame,
    size: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    // one that is a line only within `tol` is read by its own pieces: its chord may miss by less
    // than the curve stands off it
    let clear = |lo: f64, hi: f64, size: f64| hi < -tol || lo > size + tol;
    if matches!(curve, Curve::Line(_)) {
        let [p, q] = [interval.min(), interval.max()].map(|t| frame.to_local(curve.point(t)));
        // the part of the segment, 0 to 1, between each pair of sides
        let (mut from, mut to) = (0.0_f64, 1.0_f64);
        for (p, q, size) in [(p.x, q.x, size[0]), (p.y, q.y, size[1])] {
            if clear(p.min(q), p.max(q), size) {
                return Ok(false);
            }
            if p != q {
                let [s, t] = [-tol, size + tol].map(|side| (side - p) / (q - p));
                from = from.max(s.min(t));
                to = to.min(s.max(t));
            }
        }
        return Ok(from <= to);
    }
    let Some(seen) = Framed::of(curve, interval, frame) else {
        return Ok(true);
    };
    let found = seen.least(tol, budget, stop, |_, _, piece| {
        let [[x0, x1], [y0, y1], _] = piece.spans;
        let mid = piece.mid;
        if clear(x0, x1, size[0]) || clear(y0, y1, size[1]) {
            Found::Clear
        } else if clear(mid.x, mid.x, size[0]) || clear(mid.y, mid.y, size[1]) {
            Found::Above(0.0)
        } else {
            Found::At(0.0)
        }
    })?;
    Ok(found.is_some())
}

/// What [`nets`] reads of the asked edges beside nets.
#[derive(Default)]
pub(crate) struct OnNets {
    /// The faces to put on planes first, each with its plane.
    pub(crate) planes: crate::flat::OnPlanes,
    /// The refusal where they are not put there: a blend the stored numbers do not tell from one as
    /// wide as its face. The trace reads that width off the net along the edge, and one that leans
    /// there within the tolerance reads it some 1e-5 off, on neither side by name.
    pub(crate) else_refused: Option<InsertError>,
}

/// A blend as wide as its face, near enough ([`as_wide_as_its_face`]).
#[allow(clippy::struct_excessive_bools)] // independent readings of one blend
struct Wide {
    /// The stored numbers do not tell its width from the face's.
    untold: bool,
    /// It is as wide as both its faces at once (row `PF9125`).
    both: bool,
    /// One face's end is near its foot where its end face runs on ([`crate::runout::far_ends`]).
    short: bool,
    /// An edge made there could be loose by the whole zone (row `PF9207`): no planes then, so the blend is
    /// refused.
    loose: bool,
    /// The refusal of a blend whose rail is not told from the face's far end.
    undecided: InsertError,
}

/// Row `PF8754`: the plane `p` proved for the net of face `f`, of outward normal `n`, set on the face's own
/// vertices where they all lie on one plane to the rounding of the coordinates, through the outermost of
/// them. A plane read from a net is good to the approximation tolerance, not to the last place: it stands a
/// place or two off the vertices, or leans by some 1e-12. The face beside it, still as deep, is then
/// narrower than the band by that much, and the closed form on planes, strict to the last place, left a
/// shelf.
///
/// The vertices say nothing of the net between them: the plane is taken only where the whole face's net
/// is proved within the tolerance of it, and on its side ([`crate::flat::holds_net`]). `None` where it is
/// not, and where the vertices give no plane.
fn through_its_vertices(
    body: &Brep,
    f: FaceId,
    n: Vec3,
    p: &Plane,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Plane>, InsertError> {
    let Some((at, out)) = plane_of_vertices(body, f, n) else {
        return Ok(None);
    };
    let z = if p.frame().z().as_vec().dot(out) < 0.0 {
        -out
    } else {
        out
    };
    let Some(on) = Frame::new(at, z, p.frame().x().as_vec()).map(Plane::new) else {
        return Ok(None);
    };
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    let holds = crate::flat::holds_net(body, f, &on, acc, budget, cx.stop)?;
    Ok(holds.then_some(on))
}

/// The plane of face `f`'s vertices where they all lie on one to the rounding of the coordinates: the
/// outermost of them, and its unit normal out of the solid, on the side of `n`, one of the face's own.
/// It says nothing of the surface between them.
fn plane_of_vertices(body: &Brep, f: FaceId, n: Vec3) -> Option<(Point3, Vec3)> {
    let points: Vec<Point3> = body.face(f)?.uses().map(|u| u.start().point()).collect();
    let farthest = |from: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|a, b| from(*a).total_cmp(&from(*b)))
    };
    // three vertices far apart
    let &o = points.first()?;
    let a = farthest(&|q| (q - o).length())?;
    let b = farthest(&|q| (q - a).length())?;
    let c = farthest(&|q| (b - a).cross(q - a).length())?;
    let z = (b - a).cross(c - a).normalized()?.as_vec();
    let out = if z.dot(n) < 0.0 { -z } else { z };
    let size = points
        .iter()
        .fold(0.0_f64, |m, q| m.max(q.to_vec().length()));
    let rounding = crate::runout::depth_rounding(size);
    let off = |q: &Point3| (*q - a).dot(out);
    if !points.iter().all(|q| off(q).abs() <= rounding) {
        return None;
    }
    let &at = points.iter().max_by(|a, b| off(a).total_cmp(&off(b)))?;
    Some((at, out))
}

/// Row `PF8754`: whether the band of the asked edge `e`, along `t` between its faces `on`, is as wide
/// as one of them, near enough, where its end face runs on ([`crate::runout::far_ends`]). Whether such a
/// blend takes the face whole and goes on down past it, or stops, is told in closed form on planes.
/// `None` where it is not; else whether the stored numbers tell its width from the face's, and the refusal
/// where they do not ([`OnNets::else_refused`]).
///
/// The width is read twice, by the faces' normals at the edge and by the planes of their vertices: a net
/// within the tolerance of its plane may lean along the edge by some 1e-6, and a round reads its width by
/// that angle, though both faces are proved planes and the round is exactly as wide as one.
///
/// So too where the band is as wide as both its faces at once, by either reading (row `PF9125`: a chamfer or
/// round of 10 on a part 10 high and 10 wide); the flag says so. Traced on nets each rail lies on its face's
/// far edge, and rounding alone said at which boundary it left: the blend was refused, kept strips the check
/// does not settle or ended on a shelf. The planes' rule takes both whole ([`crate::trace`]'s `rests`). A
/// foot past the end by more than rounding is refused too where the nets cannot be put on planes.
// perf: the faces' normals at the edge's middle and their vertices; they are proved flat only where the
// band is that wide
fn as_wide_as_its_face(
    body: &Brep,
    asks: &[BlendAsk],
    (e, on, t): (EdgeId, [FaceId; 2], Vec3),
    flats: &mut crate::flat::Flats,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Wide>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let (Some(pick), Some(edge)) = (pick_of(asks, e), body.edge(e)) else {
        return Ok(None);
    };
    if !crate::runout::proved_convex(body, e, edge.start().id()) {
        return Ok(None);
    }
    let at = edge.start().point().midpoint(edge.end().point());
    let normal = |f: FaceId, budget: &mut Budget| match scx_bodyq::outward_normal_near(
        body, f, at, budget, cx.stop,
    ) {
        Ok(n) => Ok(n),
        Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(InsertError::Exhausted(Exhausted { limit }))
        }
        Err(_) => Ok(None),
    };
    let [a, b] = on;
    let (Some(n), Some(m)) = (normal(a, budget)?, normal(b, budget)?) else {
        return Ok(None);
    };
    let by_vertices = |f, n| plane_of_vertices(body, f, n).map_or(n, |(_, z)| z);
    let feet = |n: Vec3, m: Vec3| {
        let width = match pick {
            Pick::Round(r) => r * half_turn_tan(n, m),
            Pick::Chamfer(d) => d,
        };
        // into each face from the edge, away from the other's outside
        let foot = |own: Vec3, other: Vec3| {
            let x = own.cross(t);
            let into = if x.dot(other) > 0.0 { -x } else { x };
            at + into * (width / into.length())
        };
        [foot(n, m), foot(m, n)]
    };
    // row PF9125: a foot short of the end by up to twice what the planes' rule takes for the far end, so
    // this holds wherever that does. A foot past the end counts as far as a trace takes it for one on the
    // edge there: up to its tolerance, that itself included ([`crate::trace`]'s `foot_on_boundary`), and by
    // the rounding of the depth more, read here and there from other numbers. A round of 10 + 4.996e-6 on
    // a column's nets, left to the trace, ended on the shelf with nothing said
    let zone = cx.doc.resolution().zone().mm();
    let size = [a, b]
        .into_iter()
        .filter_map(|f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.start().point()).collect::<Vec<_>>())
        .fold(0.0_f64, |m, q| m.max(q.to_vec().length()));
    let rounding = crate::runout::depth_rounding(size);
    let reach = [2.0 * tol.max(zone), tol + rounding];
    let (mut near, mut both, mut untold, mut owed) = (None, None, None, None);
    let mut loose = false;
    let on_vertices = feet(by_vertices(a, n), by_vertices(b, m));
    // a net 7e-6 off that leans at the edge reads a foot up to 3e-5 short: one its face's vertices show
    // past all a trace takes is past it, and the blend is the trace's
    let past = on
        .into_iter()
        .zip(on_vertices)
        .any(|(f, foot)| ends_at(body, f, at, foot, [f64::INFINITY, reach[1]]).is_none());
    for feet in [feet(n, m), on_vertices] {
        let ends =
            crate::runout::far_ends(body, &e.into(), on, (at, feet), true, tol, budget, cx.stop)
                .map_err(|x| match x {
                    crate::TraceError::Exhausted(x) => InsertError::Exhausted(x),
                    _ => InsertError::Stopped,
                })?;
        let ended = on
            .into_iter()
            .zip(feet)
            .map(|(f, foot)| ends_at(body, f, at, foot, reach))
            .collect::<Option<Vec<_>>>();
        for (short, far) in ended.into_iter().flatten().filter(|_| !past) {
            both = both.or(Some(far));
            // past the end on nets that cannot be set on planes, the blend could end on a shelf there.
            // How far past an edge may be made is another matter: on planes too it is loose by as much
            // as the foot is past, and the check holds an edge to the zone. The two part only where the
            // rounding is a good part of the zone, some 1e8 out
            let too_loose = loose_by_the_zone(short, rounding, zone);
            if too_loose || short < -rounding {
                untold = untold.or(Some(far));
            }
            loose |= too_loose;
        }
        for far in ends.owing(&mut owed) {
            near = near.or(Some(far.side));
            if feet.get(far.rail).is_none_or(|&p| far.untold(p)) {
                untold = untold.or(Some(far.side));
            }
        }
    }
    // Retry, declared (RD18): a normal refused on the way, read as the pin reads it, decides here whether
    // the nets are put on planes
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    let flat = (near.is_some() || both.is_some())
        && flats.outward(body, a, budget, cx)?.is_some()
        && flats.outward(body, b, budget, cx)?.is_some();
    let ask = asks.iter().position(|a| a.edges.contains(&e));
    let side = near.or(both);
    Ok(side.zip(ask).filter(|_| flat).map(|(side, ask)| Wide {
        untold: untold.is_some(),
        both: both.is_some(),
        short: near.is_some(),
        loose,
        undecided: InsertError::Plan(crate::PlanError::Trace {
            ask,
            cause: crate::TraceError::Undecided {
                edge: e,
                boundary: untold.unwrap_or(side),
            },
        }),
    }))
}

/// Row `PF9280`: the refusal of a plan that has a chain off its face from the start ([`Overflow::Off`]),
/// where the width of that chain's blend is told from its face's and short of it
/// ([`as_wide_as_its_face`]), or not told at all. `None` for any other plan.
///
/// The width is read by the faces' normals at the edge. The ball touches the net at its foot, by the
/// face's far end: a net raised at its middle leans there the other way, and carries the foot past the
/// end by up to some 1e-5, within the tolerance the net is a plane by. The two readings contradict each
/// other, so neither says on which side of the end the rail runs. A route for a blend wider than its
/// face then caps it where the end face ends and leaves a shelf there.
///
/// Such nets are put on their planes first ([`nets`]); this is for those that are not there.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: only for a plan with such a chain beside a net: the reads of `as_wide_as_its_face` again
pub(crate) fn off_untold(
    body: &Brep,
    plan: &crate::Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let mut flats = crate::flat::Flats::default();
    for o in plan.overflows() {
        let crate::Overflow::Off { edge, .. } = *o else {
            continue;
        };
        let (Some(on), Some((_, t, _))) = (two_faces(body, edge), line(body, edge, tol)) else {
            continue;
        };
        if !on.into_iter().any(net) {
            continue;
        }
        let at = (edge, on, t);
        // a band as wide as both its faces, its width told, is the trace's: nothing contradicts it
        let wide = as_wide_as_its_face(body, asks, at, &mut flats, budget, cx)?;
        if let Some(wide) = wide.filter(|w| w.short || w.untold) {
            return Ok(Some(wide.undecided));
        }
    }
    Ok(None)
}

/// Whether an edge made at a foot `short` of the far end (negative past it), read to `rounding`, could be
/// loose by the whole `zone` (row `PF9207`).
fn loose_by_the_zone(short: f64, rounding: f64, zone: f64) -> bool {
    rounding - short >= zone
}

/// Where `foot`, the place of a band's foot straight across `face` from `at` on the edge, lies at the
/// face's far end, short of it by at most `short` or past it by at most `past` (row `PF9125`): how far it
/// is short, and the edge there. Read at the face's vertices.
/// Only which faces are looked at rests on it: the planes' own rules decide the body.
fn ends_at(
    body: &Brep,
    face: FaceId,
    at: Point3,
    foot: Point3,
    [short, past]: [f64; 2],
) -> Option<(f64, EdgeId)> {
    let over = foot - at;
    let width = over.length();
    let depth = |p: Point3| (p - at).dot(over) / width;
    let (mut most, mut far) = (0.0_f64, None);
    for u in body.face(face)?.uses() {
        let [a, b] = [u.start().point(), u.end().point()].map(depth);
        most = most.max(a).max(b);
        if far.is_none_or(|(d, _)| a.min(b) > d) {
            far = Some((a.min(b), u.edge().id()));
        }
    }
    let left = most - width;
    let (_, far) = far?;
    (-past..=short).contains(&left).then_some((left, far))
}

/// The flats in a row on each of which the bands of two asked edges overlap, each flat beside
/// the next across one of those edges (row `PF7483`).
struct Run {
    /// The flats.
    flats: Vec<FaceId>,
    /// The asked edges the run ends on, each with the face past it; `None` where the run
    /// closes on itself.
    past: Option<[(EdgeId, FaceId); 2]>,
}

impl Run {
    /// The run through `flat`, on which the bands of its asked edges `edges` overlap.
    fn of(
        body: &Brep,
        asks: &[BlendAsk],
        flat: FaceId,
        edges: [EdgeId; 2],
        tol: f64,
    ) -> Option<Self> {
        let mut flats = vec![flat];
        let mut past = Vec::with_capacity(2);
        for mut e in edges {
            let mut at = side(body, flat, e)?;
            while let Some(g) = Self::next(body, asks, at, e, tol) {
                if flats.contains(&at) {
                    return Some(Self { flats, past: None });
                }
                flats.push(at);
                e = g;
                at = side(body, at, e)?;
            }
            past.push((e, at));
        }
        let [a, b] = past.as_slice() else {
            return None;
        };
        Some(Self {
            flats,
            past: Some([*a, *b]),
        })
    }

    /// The other asked edge of `f` whose band overlaps that of `e` on it.
    fn next(body: &Brep, asks: &[BlendAsk], f: FaceId, e: EdgeId, tol: f64) -> Option<EdgeId> {
        body.face(f)?
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .find(|&g| g != e && overlap(body, asks, f, [e, g], tol) == Some(true))
    }

    /// Whether the run is one corner: the faces past it meet in a convex corner, and the ball
    /// of the largest radius asked, resting on both, lies behind every flat with its feet on
    /// those two faces. Closed form. Chamfers of more than one flat are no such corner: their
    /// setbacks from the flat's own edges ([`Corner::Chamfer`]) name one flat.
    fn one_corner(&self, body: &Brep, asks: &[BlendAsk], tol: f64) -> Option<bool> {
        let Some([(e, a), (g, b)]) = self.past else {
            return Some(false);
        };
        if a == b || share_edge(body, a, b)? {
            return Some(false);
        }
        // the largest radius asked on the run's edges, and the faces at its ends
        let (mut r, mut caps) = (0.0_f64, Vec::new());
        for &f in &self.flats {
            for u in body
                .face(f)?
                .loops()
                .flat_map(|l| l.uses().collect::<Vec<_>>())
            {
                let id = u.edge().id();
                let across = side(body, f, id)?;
                if across == a || across == b || self.flats.contains(&across) {
                    match pick_of(asks, id)? {
                        Pick::Round(x) => r = r.max(x),
                        Pick::Chamfer(_) => return Some(false),
                    }
                } else {
                    caps.push(across);
                }
            }
        }
        let (n_a, n_b) = (outward(body, a)?, outward(body, b)?);
        let (at_a, t, _) = line(body, e, tol)?;
        let (at_b, _, _) = line(body, g, tol)?;
        // each face runs from the run behind the other's plane
        let away = |n: Vec3, m: Vec3| {
            let d = n.cross(t);
            if d.dot(m) > 0.0 { -d } else { d }
        };
        let first = |x: EdgeId| {
            self.flats
                .iter()
                .find(|&&f| side(body, f, x).is_some())
                .and_then(|&f| outward(body, f))
        };
        if away(n_a, first(e)?).dot(n_b) >= 0.0 || away(n_b, first(g)?).dot(n_a) >= 0.0 {
            return Some(false);
        }
        let den = n_a.dot(n_b.cross(t));
        if den.abs() <= f64::EPSILON {
            return Some(false);
        }
        let of = |p: Point3| p - Point3::ORIGIN;
        let meet = |inside: f64| {
            let (ha, hb) = (n_a.dot(of(at_a)) - inside, n_b.dot(of(at_b)) - inside);
            let along = n_a.cross(n_b) * t.dot(of(at_a));
            Point3::ORIGIN + (n_b.cross(t) * ha + t.cross(n_a) * hb + along) / den
        };
        let (k, axis) = (meet(0.0), meet(r));
        for &f in &self.flats {
            let on = body.face(f)?.loops().next()?.uses().next()?.start().point();
            if outward(body, f)?.dot(axis - on) > -r + tol {
                return Some(false);
            }
        }
        for (face, edge, n) in [(a, e, n_a), (b, g, n_b)] {
            let foot = axis + n * r;
            if !feet_on(body, face, edge, &caps, (t, foot - k), foot, tol)? {
                return Some(false);
            }
        }
        Some(true)
    }
}

/// Row `PF7483`: whether the bands of asked edges `edges`, overlapping on the plane face
/// `flat`, are of a run of flats that is no one corner ([`Run::one_corner`]), so that each
/// round (or chamfer) stands alone and neighbours are trimmed where they cross, `A ∩ B`. As
/// the pin's plan asks (`run_out::plan_past_swallowed_edges`): the faces past `flat` make a
/// convex corner (past parallel or closing ones the size is refused as too large), and no
/// other asked edge ends where these do (a ball corner is no crossing of two rounds).
///
/// Two chamfers that are to meet in a ridge (`meet`, row `PF8849`) stand alone on one flat too, and
/// whatever the faces past it do.
pub(crate) fn each_alone(
    body: &Brep,
    asks: &[BlendAsk],
    flat: FaceId,
    edges: [EdgeId; 2],
    meet: ChamfersMeet,
    tol: f64,
) -> bool {
    let read = || -> Option<bool> {
        let [e, g] = edges;
        if !overlap(body, asks, flat, edges, tol)? {
            return Some(false);
        }
        let ridge = meet.is_ridge() && matches!(pick_of(asks, e)?, Pick::Chamfer(_));
        let n = outward(body, flat)?;
        let n_e = outward(body, side(body, flat, e)?)?;
        let n_g = outward(body, side(body, flat, g)?)?;
        let (_, t, _) = line(body, e, tol)?;
        let away = |m: Vec3| {
            let d = m.cross(t);
            if d.dot(n) > 0.0 { -d } else { d }
        };
        if !ridge && (away(n_e).dot(n_g) >= -f64::EPSILON || away(n_g).dot(n_e) >= -f64::EPSILON) {
            return Some(false);
        }
        for x in edges {
            let edge = body.edge(x)?;
            let ends = [edge.start().id(), edge.end().id()];
            let met = asks.iter().flat_map(|a| &a.edges).any(|&o| {
                o != x
                    && body.edge(o).is_some_and(|o| {
                        ends.contains(&o.start().id()) || ends.contains(&o.end().id())
                    })
            });
            if met {
                return Some(false);
            }
        }
        if ridge {
            return Some(true);
        }
        let run = Run::of(body, asks, flat, edges, tol)?;
        Some(run.flats.len() > 1 && run.one_corner(body, asks, tol) != Some(true))
    };
    read() == Some(true)
}

/// The blend [`flat_at`] reads across a corner.
#[derive(Debug, Clone, Copy)]
enum Corner {
    /// Rounds of radius `r1` on the first edge and `r2` on the second.
    Round { r1: f64, r2: f64 },
    /// A chamfer set back `first` along the first side, `second` along the second, from the
    /// corner.
    Chamfer { first: f64, second: f64 },
}

/// The sliver between a narrow flat and its virtual corner (row `PF4058`): the prism over the
/// triangle of the flat's two asked edges' lines and the corner line, between the end planes
/// (each an end face's plane, or the plane square to the edges through the flat's farthest
/// point that way where the end face is curved), as half-spaces `n . x <= h`. Also the space
/// between a corner face and the sharp corner of its three sides (row `PF8547`,
/// [`crate::corner_face`]).
pub(crate) struct Sliver {
    /// The half-spaces: `A`'s and `B`'s planes, the flat's (outside it), the two ends'; a
    /// corner's three sides and the plane of the face's vertices (outside it).
    sides: Vec<(Vec3, f64)>,
    /// Its corners: the asked edges' and the corner's lines at each end plane; a corner's
    /// vertex and its face's.
    corners: Vec<Point3>,
    /// Its own frame, from the body alone: the corner `K`, `z` along the edges, `x` the
    /// flat's outward normal. A face read by its box is boxed in it, so the read does not
    /// depend on where the part stands in the world.
    frame: Frame,
    /// The map from world coordinates to [`Self::frame`]'s.
    local: Affine,
    /// The resolution (the zone): what a face's box is grown by, and the side of the least
    /// area a face's piece inside the sliver keeps to meet it (thinner than the resolution is
    /// gone, the owner's 12-12 ruling).
    zone: f64,
    /// The resolution's rounding share (half the zone), within which an edge is read as a
    /// line.
    tol: f64,
    /// The deletion's section tolerance (twice the zone): a face reaching into the sliver no
    /// deeper lies on the planes the deletion extends to `K` within the tolerance it reads
    /// them to, so it closes the corner over it (main builds those exactly, and refuses by
    /// name deeper); only a face reaching in deeper meets the sliver (fix round 4 of row
    /// PF4057).
    reach: f64,
    /// The flat's reach along the edges from `K`, least and most (`t . (x - K)` over its
    /// boundary): its vertices', and a curved end edge's enclosure (row `PF4148`).
    span: (f64, f64),
}

impl Sliver {
    /// The sliver of the flat `(flat, n_f)` whose asked edges' lines are `(q, n)` (a point and
    /// their side face's outward normal) and whose virtual corner is `(k, t)`, its end edges
    /// `ends` (lines, or curves on a curved end face); `None` where an end face is parallel
    /// to the edges or a curved end edge cannot be enclosed.
    fn new(
        body: &Brep,
        (flat, n_f): (FaceId, Vec3),
        lines: [(Point3, Vec3); 2],
        (k, t): (Point3, Vec3),
        ends: [EdgeId; 2],
        (tol, zone, reach): (f64, f64, f64),
    ) -> Option<Self> {
        let [(q1, n_a), (q2, n_b)] = lines;
        let along = |p: Point3| t.dot(p - Point3::ORIGIN);
        let verts: Vec<Point3> = body
            .face(flat)?
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
            .collect();
        // the flat's middle, inside the sliver's end planes
        let mid = verts
            .iter()
            .fold(Vec3::ZERO, |a, p| a + (*p - Point3::ORIGIN))
            / 4.0;
        let mid = Point3::ORIGIN + mid;
        let frame = Frame::new(k, t, n_f)?;
        let local = frame.to_affine().inverse()?;
        // the strip between the asked edges' lines, across them (`y` in the sliver's frame)
        let (y1, y2) = (local.apply(q1).y, local.apply(q2).y);
        let span = span(body, flat, &local, (y1.min(y2), y1.max(y2)), tol)?;
        let mut planes = [(Vec3::ZERO, 0.0); 2];
        for (plane, end) in planes.iter_mut().zip(ends) {
            let cap = side(body, flat, end)?;
            let q = body.edge(end)?.start().point();
            *plane = if let Some(n) = outward(body, cap) {
                (n, n.dot(q - Point3::ORIGIN))
            } else {
                // a curved end face the flat stands on that bends up toward it (a trough the
                // column stands in): the deletion's patches of A and B run into the base it
                // rises to (`PatchIntersectsFace`, R 8 to 25 under a 0.6 flat), so the read
                // declines and the picks are answered as on main (fix round 4 of PF4057)
                if trough(body, cap, end, mid, n_f)? {
                    return None;
                }
                // the end face curved: the plane square to the edges through the flat's
                // farthest point on this end's side, its vertices or a curved end edge's
                // (on a hump, or under a dome whose edge bulges past its vertices: row
                // PF4148)
                let at_k = along(k);
                if along(q) >= along(mid) {
                    (t, at_k + span.1)
                } else {
                    (-t, -(at_k + span.0))
                }
            };
            // a concave end (the flat stands on the end face, as a column on a base): the
            // face's outward normal points into the sliver, so the sliver keeps the other
            // side of its plane, square to the edges or not (the deletion closes the corner
            // on it, or refuses by name: row PF4057's fix round)
            if plane.0.dot(mid - Point3::ORIGIN) > plane.1 {
                *plane = (-plane.0, -plane.1);
            }
            if plane.0.dot(t).abs() <= f64::EPSILON {
                return None;
            }
        }
        let mut corners = [[Point3::ORIGIN; 3]; 2];
        for (row, (n, h)) in corners.iter_mut().zip(planes) {
            for (c, p) in row.iter_mut().zip([q1, q2, k]) {
                *c = p + t * ((h - n.dot(p - Point3::ORIGIN)) / n.dot(t));
            }
        }
        let face = |n: Vec3, p: Point3| (n, n.dot(p - Point3::ORIGIN));
        Some(Self {
            sides: vec![
                face(n_a, q1),
                face(n_b, q2),
                face(-n_f, q1),
                planes[0],
                planes[1],
            ],
            corners: corners.into_iter().flatten().collect(),
            frame,
            local,
            zone,
            tol,
            reach,
            span,
        })
    }

    /// The space between the sharp corner `k` of three planes of outward normals `n` and the
    /// plane through `at`, a point on each of its edges (row `PF8547`); `None` where the three
    /// points lie on one line.
    pub(crate) fn of_corner(
        k: Point3,
        n: [Vec3; 3],
        at: [Point3; 3],
        (tol, zone, reach): (f64, f64, f64),
    ) -> Option<Self> {
        let [p, q, r] = at;
        let up = (q - p).cross(r - p);
        let size = up.length();
        (size > 0.0).then_some(())?;
        // out of the space is away from the corner
        let up = if up.dot(k - p) > 0.0 { -up } else { up } / size;
        let frame = Frame::new(k, up, q - p)?;
        let face = |n: Vec3, p: Point3| (n, n.dot(p - Point3::ORIGIN));
        Some(Self {
            sides: vec![face(n[0], k), face(n[1], k), face(n[2], k), face(up, p)],
            corners: vec![k, p, q, r],
            frame,
            local: frame.to_affine().inverse()?,
            zone,
            tol,
            reach,
            span: (0.0, 0.0),
        })
    }

    /// Whether `p` lies over the sliver's triangle, at any height along the edges: inside
    /// `A`'s, `B`'s and the flat's planes, grown by the zone.
    fn over(&self, p: Point3) -> bool {
        self.sides
            .iter()
            .take(3)
            .all(|&(n, h)| n.dot(p - Point3::ORIGIN) <= h + self.zone)
    }

    /// The signed area, about `n`, of the polygon `pts` clipped to the sliver shrunk by
    /// [`Self::reach`] (Sutherland-Hodgman: one half-space at a time keeps a polygon's sense).
    fn clipped_area(&self, pts: &[Point3], n: Vec3) -> f64 {
        let mut poly = pts.to_vec();
        for &(m, h) in &self.sides {
            let d = |p: Point3| m.dot(p - Point3::ORIGIN) - (h - self.reach);
            let mut next = Vec::with_capacity(poly.len() + 1);
            for (i, &p) in poly.iter().enumerate() {
                let Some(&q) = poly.get((i + 1) % poly.len()) else {
                    break;
                };
                let (dp, dq) = (d(p), d(q));
                if dp <= 0.0 {
                    next.push(p);
                }
                if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
                    next.push(p + (q - p) * (dp / (dp - dq)));
                }
            }
            poly = next;
            if poly.len() < 3 {
                return 0.0;
            }
        }
        let o = poly.first().copied().unwrap_or(Point3::ORIGIN);
        poly.iter()
            .zip(poly.iter().skip(1))
            .map(|(a, b)| n.dot((*a - o).cross(*b - o)))
            .sum::<f64>()
            / 2.0
    }

    /// Whether a face of `body` but `skip` runs into the sliver; `None` where a face cannot
    /// be read. A plane face of line edges is read exactly: the face less its holes, clipped
    /// to the sliver shrunk by [`Self::reach`], keeps more than the zone squared of area.
    /// Any other face is read by its box in the sliver's own frame (its surface carried there
    /// and enclosed over the face's uv, grown by the zone): one whose box overlaps the
    /// sliver's by more than four zones along every axis (the deletion's own box gate), and
    /// that no side of the sliver shrunk by the reach and the zone keeps out, is taken as
    /// meeting it. Neither read depends on the world frame.
    pub(crate) fn met(&self, body: &Brep, skip: &[FaceId]) -> Option<bool> {
        let (tol, zone) = (self.tol, self.zone);
        let world = Extent3d::hull(self.corners.iter().copied())?;
        let own = Extent3d::hull(self.corners.iter().map(|p| self.frame.to_local(*p)))?;
        // the sides in the sliver's frame: n . x <= h is n' . x' <= h - n . o
        let o = self.frame.origin() - Point3::ORIGIN;
        let sides: Vec<(Vec3, f64)> = self
            .sides
            .iter()
            .map(|&(n, h)| (self.frame.dir_to_local(n), h - n.dot(o)))
            .collect();
        for face in body.faces() {
            if skip.contains(&face.id()) {
                continue;
            }
            let exact = matches!(face.surface(), Surface::Plane(_))
                && face
                    .loops()
                    .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                    .all(|e| line(body, e, tol).is_some());
            if exact {
                // a face whose box keeps clear of the sliver's box is not read further (a
                // sound skip: the exact read below finds no area there either)
                if apart(face.bounding_box()?, world, zone) {
                    continue;
                }
                let Surface::Plane(plane) = face.surface() else {
                    return None;
                };
                // the face less its holes, clipped to the sliver: area left means it runs in
                let n = Vec3::from(plane.frame().z());
                let area: f64 = face
                    .loops()
                    .map(|l| {
                        let pts: Vec<Point3> = l.uses().map(|u| u.start().point()).collect();
                        self.clipped_area(&pts, n)
                    })
                    .sum();
                if area.abs() > zone * zone {
                    return Some(true);
                }
            } else {
                // a plane face with curved edges keeps out where the sliver's corners all lie
                // strictly on one side of its plane (the sliver is their hull), however its box
                // falls: a slab's side wall 20 mm off, turned 45 degrees to the sliver's frame,
                // has a box over the whole sliver (row PF4148, a column on an R60 hump)
                if let Surface::Plane(plane) = face.surface() {
                    let n = Vec3::from(plane.frame().z());
                    let h = n.dot(plane.frame().origin() - Point3::ORIGIN);
                    let d = self.corners.iter().map(|c| n.dot(*c - Point3::ORIGIN) - h);
                    let (lo, hi) = d.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x), hi.max(x))
                    });
                    if lo > 0.0 || hi < 0.0 {
                        continue;
                    }
                }
                // perf: one surface carried into the sliver's frame and enclosed per face read
                // by its box (row PF4058 fix), only on the flat-corner read
                // a box overlap under four zones is below the resolution, as the deletion's
                // own box gate reads it (boxes grown by the zone overlap by twice it where
                // two faces only touch): the deletion closes the corner over such a face
                let bx = self.own_box(face)?;
                if apart(bx, own, 4.0 * zone) {
                    continue;
                }
                let kept_out = sides.iter().any(|&(n, h)| {
                    bx.corners()
                        .iter()
                        .all(|c| n.dot(*c - Point3::ORIGIN) >= h - zone - self.reach)
                });
                if !kept_out {
                    return Some(true);
                }
            }
        }
        Some(false)
    }

    /// A box holding `face` in the sliver's frame: its surface carried there by
    /// [`Self::local`] (an exact image, `Surface::transformed`), enclosed over the face's uv
    /// enclosure mapped along, grown by its rim's records and the resolution as
    /// `Face::bounding_box` grows its world box. `None` where it cannot be enclosed.
    fn own_box(&self, face: scx_brep::Face<'_>) -> Option<Extent3d> {
        let (surface, map) = face.surface().transformed(&self.local).ok()?;
        let uv = face.uv_enclosure()?;
        let (lo, hi) = (uv.min(), uv.max());
        let uv = Extent2d::hull(
            [
                Point2::new(lo.x, lo.y),
                Point2::new(hi.x, lo.y),
                Point2::new(lo.x, hi.y),
                Point2::new(hi.x, hi.y),
            ]
            .map(|p| map.apply(p)),
        )?;
        let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
        surface.box_over(uv)?.expanded(rim + self.zone)
    }
}

/// Whether the curved end face `cap`, met by the flat along its end edge `end` (a line), is a
/// trough the flat stands in: an end face the flat stands on (its outward normal at the end
/// edge's middle points over the flat, toward `mid`) that bends toward that normal across the
/// edge (along the flat's outward normal `n_f`, carried into its tangent plane). Read in
/// closed form on a cylinder, cone, sphere or torus (the foot of the edge's middle is the
/// kind's own closed form); any other curved face is taken as one (`true`), so the read
/// declines where it cannot tell. `None` where a face, edge or normal is missing.
fn trough(body: &Brep, cap: FaceId, end: EdgeId, mid: Point3, n_f: Vec3) -> Option<bool> {
    const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
    let face = body.face(cap)?;
    let s = face.surface();
    if !matches!(
        s,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return Some(true);
    }
    let edge = body.edge(end)?;
    let (a, b) = (edge.start().point(), edge.end().point());
    let m = a + (b - a) * 0.5;
    // the analytic kinds' foot is their closed form: no budget is read
    let at = s
        .invert(m, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?
        .foot()
        .at;
    let n = s.normal(at, ABOVE)?.as_vec();
    // the face's outward normal is the surface's where the solid lies behind it
    let sign = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    if (n * sign).dot(mid - m) <= 0.0 {
        return Some(false);
    }
    let bend = s.normal_curvature(at, ABOVE, n_f - n * n_f.dot(n))?;
    Some(bend.along * sign > 0.0)
}

/// The least and most `z` over the boundary of `flat` in the frame `local` maps into (`z` along
/// the flat's edges): a line edge's ends, a curved edge's enclosure carried there exactly
/// ([`scx_curve::Curve::transformed`], [`scx_curve::Curve::enclose_over`]). `None` where an
/// edge or its image is missing, or where the boundary's enclosure reaches across the edges
/// (along `y`) past the strip `strip` between the asked edges' lines by more than `tol`.
///
/// The second is the read's own limit (row `PF4237`): the record's area with a curved end, the
/// width times this reach, holds the flat only while it stays in the strip, and the sliver's
/// prism is the strip's. A curved end bulging out past an asked edge's line (a coin standing
/// proud of the flat's plane, its disk merged with the flat) holds area outside both: true
/// area 6.11 against a width times reach of about 3.8. Taken, the deletion refused it by name
/// or failed on it (`Pcurves(Winds)`); declined, the picks are answered as before.
fn span(
    body: &Brep,
    flat: FaceId,
    local: &Affine,
    strip: (f64, f64),
    tol: f64,
) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut across_lo, mut across_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for l in body.face(flat)?.loops() {
        for u in l.uses() {
            let edge = u.edge();
            let ((a, b), (c, d)) = if line(body, edge.id(), tol).is_some() {
                let (p, q) = (
                    local.apply(edge.start().point()),
                    local.apply(edge.end().point()),
                );
                ((p.z.min(q.z), p.z.max(q.z)), (p.y.min(q.y), p.y.max(q.y)))
            } else {
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return None;
                };
                let (image, shift) = curve.transformed(local).ok()?;
                let over = shift.extent(*interval)?;
                let p = image.enclose_over(over.min(), over.max());
                ((p.z.lo, p.z.hi), (p.y.lo, p.y.hi))
            };
            lo = lo.min(a);
            hi = hi.max(b);
            across_lo = across_lo.min(c);
            across_hi = across_hi.max(d);
        }
    }
    (lo <= hi && across_lo >= strip.0 - tol && across_hi <= strip.1 + tol).then_some((lo, hi))
}

/// Whether boxes `a` and `b` keep apart, or overlap by no more than `zone`, along some axis.
fn apart(a: Extent3d, b: Extent3d, zone: f64) -> bool {
    let (al, ah, bl, bh) = (a.min(), a.max(), b.min(), b.max());
    [
        (al.x, ah.x, bl.x, bh.x),
        (al.y, ah.y, bl.y, bh.y),
        (al.z, ah.z, bl.z, bh.z),
    ]
    .into_iter()
    .any(|(al, ah, bl, bh)| ah < bl + zone || al > bh - zone)
}

/// Whether faces `a` and `b` already share an edge, `None` where a face is missing.
fn share_edge(body: &Brep, a: FaceId, b: FaceId) -> Option<bool> {
    let face = body.face(a)?;
    Some(
        face.loops()
            .any(|l| l.uses().any(|u| u.edge().fins().any(|f| f.face == b))),
    )
}

/// Whether the round's foot line through `foot` (parallel to `t`) lies on the side face
/// `side`, which `e` bounds: the strip of `side` from `e` out to the foot line, over `e`'s
/// length, holds no other edge of the face but its edges with the end faces `caps`. `out`
/// points from the virtual corner to the foot (the foot's way in from `e`, in the side's
/// plane, square to `t`). An edge with an end face is where the blend runs out, as the pointed
/// twin's does: one not square to the edges (a top sloping from the flat) runs into the strip
/// and is no wall the feet stop at (row `PF4057`). Closed form: each other edge of `side` is a
/// line (`None`, no route, otherwise) clipped against the strip shrunk by `tol`. A foot on the
/// corner's side of `e` is off the face.
fn feet_on(
    body: &Brep,
    side: FaceId,
    e: EdgeId,
    caps: &[FaceId],
    (t, out): (Vec3, Vec3),
    foot: Point3,
    tol: f64,
) -> Option<bool> {
    let n = out.length();
    if n <= 0.0 {
        return None;
    }
    let out = out / n;
    let edge = body.edge(e)?;
    let q0 = edge.start().point();
    let uv = |p: Point3| (t.dot(p - q0), out.dot(p - q0));
    let s = out.dot(foot - q0);
    if s < -tol {
        return Some(false);
    }
    let ue = t.dot(edge.end().point() - q0);
    let lo = (ue.min(0.0) + tol, tol);
    let hi = (ue.max(0.0) - tol, s - tol);
    if lo.0 >= hi.0 || lo.1 >= hi.1 {
        return Some(true);
    }
    for l in body.face(side)?.loops() {
        for u in l.uses() {
            let other = u.edge();
            if other.id() == e || other.fins().any(|f| caps.contains(&f.face)) {
                continue;
            }
            line(body, other.id(), tol)?;
            let (p, q) = (uv(other.start().point()), uv(other.end().point()));
            if crosses(p, q, lo, hi) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Whether the segment `p` to `q` meets the open box `lo` to `hi` (Liang-Barsky clipping).
fn crosses(p: (f64, f64), q: (f64, f64), lo: (f64, f64), hi: (f64, f64)) -> bool {
    let d = (q.0 - p.0, q.1 - p.1);
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (dk, room) in [
        (-d.0, p.0 - lo.0),
        (d.0, hi.0 - p.0),
        (-d.1, p.1 - lo.1),
        (d.1, hi.1 - p.1),
    ] {
        if dk.abs() < f64::MIN_POSITIVE {
            // parallel to this side: inside its half-plane or not at all
            if room <= 0.0 {
                return false;
            }
        } else {
            let at = room / dk;
            if dk < 0.0 {
                t0 = t0.max(at);
            } else {
                t1 = t1.min(at);
            }
        }
    }
    t0 < t1
}

/// The asks with `corner` asked in place of the flat's two edges, and each such ask's place
/// among `asks` (the flat's asked end edges, `found.ends`, go with it): the ask of `found.edges[0]` takes `corner` (as its own ask, in front of the
/// rest of its edges, where the corner's size is not the ask's: a chamfer's setbacks from
/// the corner), `found.edges[1]` goes from its ask, and an ask left with no edge goes.
pub(crate) fn asks_on(
    asks: &[BlendAsk],
    found: &FlatCorner,
    corner: EdgeId,
) -> (Vec<BlendAsk>, Vec<usize>) {
    let edges = found.edges;
    let mut out = Vec::with_capacity(asks.len() + 1);
    let mut places = Vec::with_capacity(asks.len() + 1);
    for (k, a) in asks.iter().enumerate() {
        let same = a.size == found.size && a.section == found.section;
        if !same && a.edges.contains(&edges[0]) {
            out.push(BlendAsk {
                edges: vec![corner],
                size: found.size.clone(),
                section: found.section,
            });
            places.push(k);
        }
        let picks: Vec<EdgeId> = a
            .edges
            .iter()
            .filter_map(|&e| {
                if e == edges[0] {
                    same.then_some(corner)
                } else if e == edges[1] || found.ends.contains(&e) {
                    None
                } else {
                    Some(e)
                }
            })
            .collect();
        if picks.is_empty() {
            continue;
        }
        out.push(BlendAsk {
            edges: picks,
            size: a.size.clone(),
            section: a.section,
        });
        places.push(k);
    }
    (out, places)
}

/// The edge of `body` between `sides`, the corner the flat's deletion closed.
pub(crate) fn corner_edge(body: &Brep, sides: [FaceId; 2]) -> Option<EdgeId> {
    let mut found = body.edges().filter(|e| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.len() == 2 && fs.contains(&sides[0]) && fs.contains(&sides[1])
    });
    let e = found.next()?;
    found.next().is_none().then_some(e.id())
}

/// The warnings of `found`: the flat gone with the corner's blend
/// ([`WarningKind::FeatureRemoved`]), and the smaller round's pick rounded at the larger
/// radius ([`NotHonoured::CornerAtLarger`], row `PF4027`).
pub(crate) fn warnings(found: &FlatCorner) -> Vec<Warning> {
    let mut out = vec![Warning {
        entity: Entity::Face(found.flat),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Rounded,
        },
    }];
    if let (Some((edge, asked)), Size::Radius(built)) = (found.smaller, &found.size) {
        out.push(Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger {
                    by: found.edges[0],
                    asked: Mm::new(asked),
                    built: Mm::new(built.mm()),
                },
            },
        });
    }
    out
}

/// [`InsertError::FlatCorner`] for the flat's deletion refused.
pub(crate) fn deleted(flat: FaceId, cause: scx_local::LocalError) -> InsertError {
    InsertError::FlatCorner { face: flat, cause }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::UseGeom;
    use scx_brep::op::PlainCx;
    use scx_curve::{Curve2, Line2};
    use scx_make::Span;
    use scx_num::frame::Sense;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};

    /// Some 5e8 out the rounding of a depth is a good part of the zone: a foot 6.5e-6 past the end is in the
    /// window and could be loose by the zone, one 6e-6 past is in it and could not; at equality it could.
    #[test]
    fn a_foot_far_out_is_loose_by_the_zone_before_it_leaves_the_window() {
        let (tol, zone) = (5e-6, 1e-5);
        let rounding = crate::runout::depth_rounding(f64::from(1 << 29));
        assert!((rounding - 3.815e-6).abs() < 1e-9, "{rounding}");
        for (past, loose) in [(6.5e-6, true), (6e-6, false)] {
            assert!(past <= tol + rounding);
            assert_eq!(loose_by_the_zone(-past, rounding, zone), loose, "{past}");
        }
        let equal = rounding + 6.5e-6;
        assert!(loose_by_the_zone(-6.5e-6, rounding, equal));
        assert!(!loose_by_the_zone(-6.5e-6, rounding, equal.next_up()));
        assert!(loose_by_the_zone(-6.5e-6, rounding, equal.next_down()));
    }

    /// A 30 x 12 x 5 plate on nets with `hole` right through it, turned by `turn` about z, the
    /// top's edge along y = 0 asked round 1: how many faces go to their planes.
    fn on_planes(hole: Vec<Segment>, turn: f64) -> usize {
        flattened(hole, turn, 5.0, None)
    }

    /// The quadratic with these poles over 0 to 1.
    fn quadratic(poles: [Point3; 3]) -> Curve {
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = poles.map(Point3::to_array).to_vec();
        let curve = scx_nurbs::NurbsCurve::<3>::new(knots, poles, None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(curve))
    }

    /// [`on_planes`] with the edge along y = 0 at height `z` asked, written, where `hook` is given,
    /// as a quadratic whose middle pole stands `4 t` from its end `hook` along it and `t / 2` into
    /// the plate, `t` the approximation: a line within `t` whose tangent there turns by an eighth.
    fn flattened(hole: Vec<Segment>, turn: f64, z: f64, hook: Option<usize>) -> usize {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let corners = [[0.0, 0.0], [30.0, 0.0], [30.0, 12.0], [0.0, 12.0]];
        let region = Region::new(outline(&corners), vec![hole], doc.resolution()).unwrap();
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let plate = scx_make::extrude(&region, &frame, span, &mut cx)
            .unwrap()
            .body;
        let mut body = scx_bodyq::nurbs_twin(&plate, &[]).unwrap().body;
        let picked: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = frame.to_local(v.point());
                    p.y.abs() < 1e-9 && (p.z - z).abs() < 1e-9
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(picked.len(), 1);
        if let Some(hook) = hook {
            let edge = body.edge(picked[0]).unwrap();
            let ends = [edge.start(), edge.end()].map(scx_brep::Vertex::point);
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let t = doc.resolution().approx().mm();
            let along = (ends[1 - hook] - ends[hook]) / 30.0;
            let into = Vec3::new(-s, c, 0.0);
            let middle = ends[hook] + along * (4.0 * t) + into * (0.5 * t);
            let curve = quadratic([ends[0], middle, ends[1]]);
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            assert!(line_of(&curve, interval, t).is_some());
            let mut d = body.edit();
            d.edge_mut(picked[0]).unwrap().shape = EdgeShape::Curve { curve, interval };
            for f in faces {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let proofs = scx_brep::op::Proofs::Prove;
                d.write_pcurves_fitting(f, &doc, proofs, &mut budget, &stop)
                    .unwrap();
            }
            body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        }
        let asks = [BlendAsk {
            edges: picked,
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        nets(&body, &asks, &mut Budget::unlimited(), &mut cx)
            .unwrap()
            .planes
            .len()
    }

    fn outline(corners: &[[f64; 2]]) -> Vec<Segment> {
        let p = |i: usize| {
            let [x, y] = corners[i % corners.len()];
            Point2::new(x, y)
        };
        (0..corners.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect()
    }

    /// Row `PF8697`: only a hole the round's band reaches sends the nets to their planes, however
    /// the body is turned. The band is 1 wide. Turned by 45 degrees, the boxes in the world's axes
    /// of the holes that miss it come over it: the rectangle 2 past it, the circle 1.5 past it, and
    /// the two that miss it by less than a slanted side's or an arc's box shows.
    #[test]
    fn a_hole_counts_as_in_the_band_only_where_it_is() {
        let square = |y: f64| outline(&[[10.0, y], [20.0, y], [20.0, y + 1.0], [10.0, y + 1.0]]);
        let round = |y: f64| vec![Segment::circle(Point2::new(15.0, y), 2.0, Sense::Forward)];
        let slanted = |y: f64| outline(&[[10.0, y + 4.0], [15.0, y], [20.0, y + 4.0]]);
        for turn in [0.0, 0.3, core::f64::consts::FRAC_PI_4, 2.0] {
            for (what, hole, hit) in [
                ("a rectangle 2 past it", square(3.0), false),
                ("a rectangle across its edge", square(0.5), true),
                ("a circle 1.5 past it", round(4.5), false),
                ("a circle 0.01 past it", round(3.01), false),
                ("a circle 0.01 in it", round(2.99), true),
                ("a corner 0.01 past it", slanted(1.01), false),
                ("a corner 0.01 in it", slanted(0.99), true),
            ] {
                assert_eq!(on_planes(hole, turn) > 0, hit, "{what}, turned {turn}");
            }
        }
    }

    /// Row `PF8697`: the band runs along the picked edge's chord. A fitted edge's tangent at an end
    /// may turn off it by an eighth, and the band read along that misses a hole it holds or takes one
    /// beside it. The top's loop runs with the edge and the bottom's against it.
    #[test]
    fn a_band_runs_along_a_fitted_edge_s_chord() {
        let hole = |y: f64| outline(&[[15.0, y], [18.0, y], [18.0, y + 0.5], [15.0, y + 0.5]]);
        for z in [0.0, 5.0] {
            for hook in [None, Some(0), Some(1)] {
                for turn in [0.0, 0.3] {
                    for (y, hit) in [(0.25, true), (1.5, false)] {
                        let got = flattened(hole(y), turn, z, hook) > 0;
                        assert_eq!(got, hit, "hole at {y}, z {z}, hook {hook:?}, turn {turn}");
                    }
                }
            }
        }
    }

    /// Row `PF8697`: a loop's edge that is a line only within the tolerance counts by where it runs,
    /// not by its chord: the chord here misses the band by more than the tolerance either way.
    #[test]
    fn a_fitted_edge_beside_the_band_counts_by_its_curve() {
        let t = Document::default().resolution().approx().mm();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        for (off, hit) in [(1.3, true), (1.7, false)] {
            let y = 1.0 + off * t;
            for flip in [false, true] {
                let mut poles = [[10.0, y], [15.0, y - 0.99 * t], [20.0, y]]
                    .map(|[x, y]| Point3::new(x, y, 0.0));
                if flip {
                    poles.reverse();
                }
                let curve = quadratic(poles);
                assert!(line_of(&curve, interval, t).is_some());
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let size = [30.0, 1.0];
                let got = curve_over(&curve, interval, &Frame::WORLD, size, t, &mut budget, &stop);
                assert_eq!(got.unwrap(), hit, "{off}, flipped {flip}");
            }
        }
    }

    /// Row `PF8754`, t2's 1295Y: a 10 x 10 face on a biquadratic net flat but for its middle control, 4
    /// times as high as the net gets. Its vertices lie on one plane exactly; the plane is taken where the
    /// net is within the tolerance of 5e-6 of it, not where it is only within that of the plane read.
    #[test]
    fn a_plane_through_the_vertices_is_taken_only_where_the_net_keeps_to_it() {
        let doc = Document::default();
        let at = Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::block(
            &at,
            [10.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        );
        let b = made.unwrap().body;
        let top = |b: &Brep| {
            let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z.abs() < 1e-9);
            b.faces().find(on).unwrap().id()
        };
        for (control, taken) in [(0.0, true), (1e-5, true), (2.8e-5, false), (-2.8e-5, false)] {
            let points = (0..9)
                .map(|k| {
                    let (i, j) = (f64::from(k / 3), f64::from(k % 3));
                    [5.0 * i, 5.0 * j, if k == 4 { control } else { 0.0 }]
                })
                .collect();
            let knots =
                || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let net = Net::new(3, 3, points).unwrap();
            let s = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            let f = top(&b);
            let mut d = b.edit();
            d.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(s));
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            d.write_pcurves_fitting(f, &doc, scx_num::cert::Proofs::Prove, budget, &stop)
                .unwrap();
            let net = d.finish(&doc).unwrap().0;
            let mut plain = PlainCx::new();
            let cx = plain.cx(&doc);
            let mut flats = crate::flat::Flats::default();
            let read = flats.plane(&net, f, 0, budget, &cx).unwrap();
            let read = read.expect("the net is within the tolerance of the plane read");
            let n = flats.outward(&net, f, budget, &cx).unwrap().unwrap();
            let (by_vertices, _) = plane_of_vertices(&net, f, n).unwrap();
            assert_eq!(by_vertices.z, 0.0, "{control}");
            let set = through_its_vertices(&net, f, n, &read, budget, &cx).unwrap();
            assert_eq!(set.is_some(), taken, "{control}");
        }
    }

    /// Row `PF8754`, t2's 1296N: a face that runs on past the end of its net, by 15 of 2^-26 of the net's
    /// width, lies on the end span continued. The plane of the vertices is taken where the net keeps to it
    /// there too, along either parameter: not where that span rises 7e-6 off it and is back on it at the
    /// face's edge, though the net itself keeps within 3.3e-6, nor where it turns back on itself in the plane.
    #[test]
    fn a_plane_through_the_vertices_is_taken_only_where_the_net_continued_keeps_to_it() {
        let d = scx_num::fmath::powi(2.0, -26);
        // 8 mm a side; the last span, 2^-26 long, runs from 8 (1 - d)
        let a = 8.0 * (1.0 - d);
        let straight = [0.0, a / 2.0, a, a + 4.0 * d, 8.0];
        // as far as 8 (1 + d) and back again
        let folded = [0.0, a / 2.0, a, a + 4.0 * d, a + 7.0 * d];
        let flat = [0.0; 5];
        let risen = [0.0, 0.0, 0.0, 1.75e-6, 3.281_25e-6];
        let past = 1.0 + 15.0 * d;
        for (what, long, rise, (end, size), taken) in [
            ("ends with the net", straight, risen, (1.0, 8.0), true),
            ("flat past it", straight, flat, (past, 8.0 * past), true),
            ("rises past it", straight, risen, (past, 8.0 * past), false),
            (
                "turns back past it",
                folded,
                flat,
                (past, a - 128.0 * d),
                false,
            ),
        ] {
            for swapped in [false, true] {
                let set = put_through_its_vertices((long, rise), (end, size), swapped);
                assert_eq!(set.is_some(), taken, "{what}, swapped {swapped}");
            }
        }
    }

    /// [`through_its_vertices`] for the top of a block, `size` by 8 and at z = 0, on a biquadratic net whose
    /// rows along its longer side stand at `long`, the middle one raised by `rise`, and whose last span is
    /// 2^-26 long; the face runs to the parameter `end` of it. That side is `v` where `swapped`.
    fn put_through_its_vertices(
        (long, rise): ([f64; 5], [f64; 5]),
        (end, size): (f64, f64),
        swapped: bool,
    ) -> Option<Plane> {
        let doc = Document::default();
        let d = scx_num::fmath::powi(2.0, -26);
        let kv = |k: Vec<f64>| scx_nurbs::KnotVector::new(2, k).unwrap();
        let longer = kv(vec![0.0, 0.0, 0.0, 1.0 - d, 1.0 - d, 1.0, 1.0, 1.0]);
        let short = kv(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let across = [0.0, 4.0, 8.0];
        let up = |i: usize, j: usize| if j == 1 { rise[i] } else { 0.0 };
        let s = if swapped {
            let at = |k: usize| [across[k / 5], long[k % 5], up(k % 5, k / 5)];
            let net = Net::new(3, 5, (0..15).map(at).collect()).unwrap();
            NurbsSurface::new(short, longer, net, None)
        } else {
            let at = |k: usize| [long[k / 3], across[k % 3], up(k / 3, k % 3)];
            let net = Net::new(5, 3, (0..15).map(at).collect()).unwrap();
            NurbsSurface::new(longer, short, net, None)
        };
        let (sizes, ends) = if swapped {
            ([8.0, size, 8.0], [1.0, end])
        } else {
            ([size, 8.0, 8.0], [end, 1.0])
        };
        let at = Frame::new(Point3::new(0.0, 0.0, -8.0), Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::block(
            &at,
            sizes.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        );
        let b = made.unwrap().body;
        let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 0.0);
        let f = b.faces().find(on).unwrap().id();
        let Surface::Plane(top) = *b.face(f).unwrap().surface() else {
            panic!("a block's top is a plane");
        };
        // `finish` takes a use past the end only within its own accuracy, and the span that rises is steep
        let bound = std::sync::Arc::new(scx_num::cert::Recorded {
            acc: Accuracy::new(Length::from_mm(1e-4)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        });
        let mut draft = b.edit();
        let r = draft.face_mut(f).unwrap();
        for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                panic!("a block's use has a pcurve");
            };
            // each corner at its own corner of the parameters
            let corner = |t: f64| {
                let q = top.point(curve.point(t));
                let on = |x: f64, end: f64| if x < 4.0 { 0.0 } else { end };
                Point2::new(on(q.x, ends[0]), on(q.y, ends[1]))
            };
            let (from, to) = (corner(interval.min()), corner(interval.max()));
            let speed = (to - from) / (interval.max() - interval.min());
            let line = Line2::new(from - speed * interval.min(), speed).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: *interval,
            };
            u.bound = Some(std::sync::Arc::clone(&bound));
        }
        r.surface = Surface::Nurbs(std::sync::Arc::new(s.unwrap()));
        let net = draft.finish(&doc).unwrap().0;
        let budget = &mut Budget::unlimited();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let mut flats = crate::flat::Flats::default();
        let read = flats.plane(&net, f, 0, budget, &cx).unwrap();
        let read = read.expect("the net is within the tolerance of a plane");
        let n = flats.outward(&net, f, budget, &cx).unwrap().unwrap();
        assert!(plane_of_vertices(&net, f, n).is_some());
        through_its_vertices(&net, f, n, &read, budget, &cx).unwrap()
    }
}
