// Written for solidcorex. Apache-2.0.
//! The foot round of a boss of any outline, wider than the flat floor the boss stands on (row
//! `PF10786`): an oval boss on a block, its round's contact past the block's edges.
//!
//! **The pin's method** (`rails_fit::concave_blend_walls_past`, then
//! `FilletSession::trim_at_creases`): the rounds are traced on the floor carried on past its rims,
//! and their sheet is cut by the walls that stand under the rims and sewn in.
//!
//! **Here** the same in Booleans, on a body whose floor has room:
//! 1. the foot is traced on the floor carried on, which says how far the contact runs;
//! 2. a slab under the floor's plane, as wide as that and a little more, is joined to the body, so
//!    the floor runs on past its rims;
//! 3. the foot is rounded there as any other;
//! 4. what lies outside the floor's outline, from under the slab to over the round, is cut off
//!    again, so the walls under the rims run up to the round.
//!
//! No Boolean meets a round where it is tangent to a face: the round is written on the floor and
//! on the boss's walls by the insert, and only cut across after.
//!
//! **What it takes** ([`read`]) is read from the body and the plan before anything is made: one
//! closed concave chain of rounds of one radius, running on smoothly all the way round, one flat
//! face on its one side and the boss's walls on the other; every overflow off that floor; a foot
//! that is not all lines and circles, which the crease trim does exactly.
//!
//! **Why the outline is right.** Every rim of the floor the slab can reach belongs to one loop
//! round the foot, its wall stands square to the floor, and from every point of the foot every point
//! of the rim lies on the wall's outer side ([`faces_away`]). So a ray leaving the foot crosses the
//! rims once at the most, and what is past them is what lies outside the outline. A wall may lean by
//! the bound of a square one ([`crate::fill_past_rim::SQUARE`]); over the height it is carried that
//! is held to half the resolution ([`leans`]). A rim that is not so refuses the size, as before.
//!
//! **What is checked after.** The steps together may change the floor, the boss's walls and the
//! walls under the rims reached, and nothing else, no face of the cut may stand alone,
//! and the cut may meet no wall of the boss ([`RollWhy::Blocked`]): a part of the body beside or over
//! the floor that the slab or the cut met is told so. Widening and cutting back change no edge or
//! vertex but the rims reached and what ends on them or on the foot ([`nothing_lost`]), so a line drawn on
//! the floor or on a wall stays drawn as far as the round leaves it, and every solid and void of the body
//! keeps its own faces ([`regions_kept`]). What the round itself covers is the round's, as at any foot: a
//! line on the floor it shortens or takes whole is not told of. Only one it cuts in two is
//! ([`crate::cut_edges`]).
//!
//! **Work.** The foot is enclosed once ([`Boxes`]), each curve paid for by its spans; every walk is paid
//! for before it is made and polls the stop, one over a body's table by its slots, those left empty too
//! ([`blocks`]). What the steps note in the scratch is told to the blend this is a part of ([`fill`]).

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Became, Cx, Done, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, EntityChanges, FaceId, FaceSide, KeptIndex, Origin, RegionId,
    VertexId,
};
use scx_curve::{AxialRange, Curve};
use scx_make::{MakeError, Span, extrude};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, Segment};
use scx_surface::blend::Section;

use super::sides::pay;
use super::{Continued, CreaseError, Creased, own_region, without_rewritten};
use crate::fill_past_rim::seen;
use crate::{
    Bend, BlendAsk, BlendOptions, CornerKind, InsertError, JoinKind, MadeFace, NamedFit, Overflow,
    Plan, RollWhy, Size, TraceError,
};

/// The pieces an edge is enclosed in where the rims the slab can reach are told.
const PIECES: usize = 16;

/// How far the slab runs past the contact and the cut past the slab, in radii: any length clear of
/// the resolution does, and neither shows in the result.
const PAST: f64 = 0.25;

/// A foot this module takes, read from the body.
pub(crate) struct Foot {
    /// The flat face the boss stands on.
    floor: FaceId,
    /// Its way out of the body.
    up: Vec3,
    /// Per link of the chain, in order: its edge and the boss's wall there.
    links: Vec<(EdgeId, FaceId)>,
    /// The radius.
    radius: f64,
    /// The overflow a refusal names.
    overflow: Overflow,
}

/// The foot `plan` rounds, where it is this module's (module docs, "What it takes"); `None` for
/// any other plan.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, InsertError> {
    let Some((common, links, radius)) = round_a_boss(body, plan, asks, tol, budget, stop)? else {
        return Ok(None);
    };
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(None);
    };
    let mut floors = Vec::new();
    for f in common {
        if let Some(up) = out_of(body, f, acc, budget, stop)? {
            floors.push((f, up));
        }
    }
    let [(floor, up)] = floors[..] else {
        return Ok(None);
    };
    let on_floor = |o: &Overflow| match *o {
        Overflow::Leaves {
            chain, run, leave, ..
        } => plan
            .chains()
            .get(chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().get(run))
            .and_then(|r| r.faces().get(leave.rail).copied())
            .is_some_and(|f| f == floor),
        // off it, or a contact that touches a rim and does not cross it: read again with the floor
        // carried on
        Overflow::Off { face, .. }
        | Overflow::Unsettled {
            cause: TraceError::NoCrossing { face, .. },
            ..
        } => face == floor,
        _ => false,
    };
    let Some(&overflow) = plan.overflows().first() else {
        return Ok(None);
    };
    if !plan.overflows().iter().all(on_floor) {
        return Ok(None);
    }
    let links = links
        .into_iter()
        .map(|(e, on)| Some((e, on.into_iter().find(|f| *f != floor)?)))
        .collect::<Option<Vec<_>>>();
    let Some(links) = links else {
        return Ok(None);
    };
    Ok(Some(Foot {
        floor,
        up,
        links,
        radius,
        overflow,
    }))
}

/// The unit way out of the body across `f`, a plane or a net proved within `acc` of one with its side
/// known; `None` for any other face. The net is only read: it stays the surface it is.
fn out_of(
    body: &Brep,
    f: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let read = crate::flat::flat_normal(body, f, acc, budget, stop)?;
    let (Some((n, true)), Some(face)) = (read, body.face(f)) else {
        return Ok(None);
    };
    let solid = face.shell(FaceSide::Front).region().is_solid();
    Ok(Some(if solid { -n } else { n }))
}

/// The faces every edge of `plan`'s one chain has in common, its edges each with its two faces, and
/// the radius, where it is a chain this module takes.
///
/// # Errors
///
/// A spent budget and a stop.
#[allow(clippy::type_complexity)]
fn round_a_boss(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(BTreeSet<FaceId>, Vec<(EdgeId, BTreeSet<FaceId>)>, f64)>, InsertError> {
    let [one] = plan.chains() else {
        return Ok(None);
    };
    let Some(ask) = asks.get(one.ask()) else {
        return Ok(None);
    };
    pay(plan.corners().len(), budget, stop)?;
    let Size::Radius(radius) = ask.size else {
        return Ok(None);
    };
    if one.bend() != Bend::Concave
        || !one.chain().is_closed()
        || ask.section != Section::Circle
        || !plan
            .corners()
            .iter()
            .all(|c| c.kind() == CornerKind::Join(JoinKind::Plain))
    {
        return Ok(None);
    }
    let mut pairs = Vec::new();
    let mut plain = true;
    for l in one.chain().links() {
        pay(1, budget, stop)?;
        let found = l.pieces().single().and_then(|e| Some((e, body.edge(e)?)));
        let Some((edge, e)) = found else {
            return Ok(None);
        };
        let on: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if on.len() != 2 {
            return Ok(None);
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(None);
        };
        pay(price(curve), budget, stop)?;
        plain &= matches!(curve, Curve::Line(_) | Curve::Circle(_))
            || crate::flat::line_of(curve, *interval, tol).is_some();
        pairs.push((edge, on));
    }
    // lines and circles are the crease trim's
    if plain {
        return Ok(None);
    }
    let Some((_, first)) = pairs.first() else {
        return Ok(None);
    };
    let common = pairs.iter().fold(first.clone(), |a, (_, b)| &a & b);
    Ok(Some((common, pairs, radius.mm())))
}

/// The work of enclosing `c` over all of its [`PIECES`] parts: a unit each, and one a knot.
fn price(c: &Curve) -> usize {
    match c {
        Curve::Nurbs(n) => PIECES + n.knots().len(),
        _ => PIECES,
    }
}

/// The box of an enclosure.
fn boxed(e: Point3<Ivl>) -> Option<Extent3d> {
    Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
}

/// The foot's edges enclosed in pieces, and those in pairs, and so on up to one: whatever holds of a
/// box holds of all below it, so a test asked of the foot reads few of them.
struct Boxes {
    /// The pieces, in the chain's order, then each level's boxes of two of the one before; the last is
    /// one box.
    levels: Vec<Vec<Point3<Ivl>>>,
}

impl Boxes {
    /// The edges of `foot`; `None` where one has no curve.
    fn of(
        body: &Brep,
        foot: &Foot,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let mut pieces = Vec::new();
        for (e, _) in &foot.links {
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(*e).map(scx_brep::Edge::shape)
            else {
                return Ok(None);
            };
            pay(price(curve), budget, stop)?;
            pieces.extend((0..PIECES).map(|k| {
                let (a, b) = part(*interval, k);
                curve.enclose_over(a, b)
            }));
        }
        Self::over(pieces, budget, stop).map(Some)
    }

    fn over(
        pieces: Vec<Point3<Ivl>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut levels = Vec::new();
        let mut last = pieces;
        while last.len() > 1 {
            pay(last.len(), budget, stop)?;
            let up = last
                .chunks(2)
                .filter_map(|two| {
                    two.iter()
                        .copied()
                        .reduce(|a, b| Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z)))
                })
                .collect();
            levels.push(core::mem::replace(&mut last, up));
        }
        levels.push(last);
        Ok(Self { levels })
    }

    /// The pieces.
    fn pieces(&self) -> &[Point3<Ivl>] {
        self.levels.first().map_or(&[], Vec::as_slice)
    }

    /// Whether `below` gives every point of the foot a value under zero: asked of the box of all, and
    /// of the halves of a box only where it is not shown there. A unit is paid for each box asked.
    fn all_below(
        &self,
        below: impl Fn(Point3<Ivl>) -> Ivl,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Told, InsertError> {
        let mut left = vec![(self.levels.len().saturating_sub(1), 0)];
        let mut open = false;
        while let Some((level, i)) = left.pop() {
            let Some(b) = self.levels.get(level).and_then(|l| l.get(i)) else {
                continue;
            };
            pay(1, budget, stop)?;
            let at = below(*b);
            if at.hi < 0.0 {
                continue;
            }
            if at.lo >= 0.0 {
                return Ok(Told::No);
            }
            match level.checked_sub(1) {
                Some(down) => left.extend([(down, 2 * i + 1), (down, 2 * i)]),
                None => open = true,
            }
        }
        Ok(if open { Told::Open } else { Told::Yes })
    }
}

/// What boxes tell of a question asked of every point in them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Told {
    Yes,
    No,
    /// A piece's box is too wide to say.
    Open,
}

/// The `k`th of [`PIECES`] equal parts of `o`.
fn part(o: Extent1d, k: usize) -> (f64, f64) {
    let at = |k: usize| {
        if k == PIECES {
            o.max()
        } else {
            o.min() + o.length() * k as f64 / PIECES as f64
        }
    };
    (at(k), at(k + 1))
}

/// How far a wall square to `up` within [`crate::fill_past_rim::SQUARE`] moves sideways, at the most, over the
/// height `tall`: its lean, enclosed, times that.
fn leans(wall: &Continued, up: Vec3, tall: f64) -> f64 {
    let up = up.map(Ivl::from);
    let lean = match *wall {
        Continued::Plane { normal, .. } => normal.map(Ivl::from).dot(up).mag(),
        Continued::Cone { axis, .. } => {
            let across = axis.map(Ivl::from).cross(up);
            across.dot(across).sqrt().hi
        }
    };
    (Ivl::from(lean) * Ivl::from(tall)).hi
}

/// Under zero where every point of the box `p` lies behind the wall about the line through `origin`
/// along `axis` at every point of its box `q`: `(p - q) . out(q)`, the material `inside` the wall or
/// outside. A length along the axis says nothing of either, so it is taken off both differences first,
/// by crossing them with the axis: the sign is the same wherever on the line `origin` is, and however
/// far the axis leans off the floor's normal. `slack` is how far `p` and `q` may stand apart
/// sideways from where they are.
fn past(
    (origin, axis, inside): (Point3, Vec3, bool),
    q: Point3<Ivl>,
    p: Point3<Ivl>,
    slack: f64,
) -> Ivl {
    let axis = axis.map(Ivl::from);
    let sign = Ivl::from(if inside { 1.0 } else { -1.0 });
    let slack = Ivl::new(-slack, slack);
    let apart = (p - q).cross(axis).map(|x| x + slack);
    let out = (q - origin.map(Ivl::from)).cross(axis);
    apart.dot(out) * sign
}

/// The wall across the rim `rim` of the floor, where a round that leaves the foot runs past that
/// rim outwards wherever it reaches it: the wall stands square to the floor, so near that carried
/// over the height `tall` it moves by no more than half of `tol`, and every point of
/// the rim lies on the wall's outer side of every point of the foot (`boxes`). `None` where that is not
/// shown.
#[allow(clippy::too_many_arguments)]
fn faces_away(
    body: &Brep,
    foot: &Foot,
    boxes: &Boxes,
    rim: EdgeId,
    tall: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    pay(1, budget, stop)?;
    let Some(edge) = body.edge(rim) else {
        return Ok(None);
    };
    let mut across = edge.fins().map(|x| x.face).filter(|f| *f != foot.floor);
    let (Some(g), None) = (across.next(), across.next()) else {
        return Ok(None);
    };
    let mut wall = Continued::of(body, g, foot.up);
    if wall.is_none()
        && let Some(acc) = Accuracy::new(Length::from_mm(tol))
        && let Some(normal) = out_of(body, g, acc, budget, stop)?
    {
        let at = edge.start().point();
        wall = Some(Continued::Plane { at, normal });
    }
    let Some(wall) = wall.filter(|w| w.ruled() && w.square(foot.up)) else {
        return Ok(None);
    };
    let slack = leans(&wall, foot.up, tall);
    if slack.is_nan() || slack > 0.5 * tol {
        return Ok(None);
    }
    let away = match wall {
        // the whole foot behind the plane
        Continued::Plane { at, normal } => {
            let (o, n) = (at.map(Ivl::from), normal.map(Ivl::from));
            let height = |p: Point3<Ivl>| (p - o).dot(n) + Ivl::from(slack);
            match boxes.all_below(height, budget, stop)? {
                Told::Yes => true,
                Told::No => false,
                Told::Open => behind_plane(body, foot, (at, normal), slack, tol, budget, stop)?,
            }
        }
        // on a cylinder the way out turns along the rim
        Continued::Cone {
            origin,
            axis,
            inside,
            ..
        } => {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            pay(price(curve), budget, stop)?;
            let mut all = true;
            for k in 0..PIECES {
                let (a, b) = part(*interval, k);
                let q = curve.enclose_over(a, b);
                let side = |p| past((origin, axis, inside), q, p, slack);
                if boxes.all_below(side, budget, stop)? != Told::Yes {
                    all = false;
                    break;
                }
            }
            all
        }
    };
    Ok(away.then_some(g))
}

/// Whether the whole foot lies more than `slack` behind the plane through `at` of the normal
/// `normal`, by its curves' own extremes: for a foot too near it for [`Boxes`].
fn behind_plane(
    body: &Brep,
    foot: &Foot,
    (at, normal): (Point3, Vec3),
    slack: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(mut range) = normal
        .normalized()
        .and_then(|n| AxialRange::new(at, n, tol))
    else {
        return Ok(false);
    };
    for (e, _) in &foot.links {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(*e).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        pay(price(curve), budget, stop)?;
        if range.add(curve, *interval).is_none() {
            return Ok(false);
        }
    }
    match range.outward(budget, stop) {
        Ok(h) => Ok(h.is_some_and(|h| h[1] < -slack)),
        Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Where the round is made and cut: seen along `frame`'s z axis, the floor's way out.
struct Kept {
    frame: Frame,
    /// The floor's outline.
    region: Region,
    /// The foot, the contact and a margin.
    strip: Extent2d,
    /// The rims the slab can reach.
    rims: BTreeSet<EdgeId>,
    /// The walls under them.
    walls: BTreeSet<FaceId>,
    /// How deep the slab lies: the cut runs twice as deep, still beside the walls alone.
    depth: f64,
}

/// How high over the floor the cut runs: the ball stands on the floor, and is over it by no more
/// than its width.
fn tall(radius: f64) -> f64 {
    2.0 * radius + PAST * radius
}

/// `b` seen along `frame`'s z axis.
fn seen_box(frame: &Frame, b: Extent3d) -> Option<Extent2d> {
    let (lo, hi) = (b.min(), b.max());
    (0..8)
        .map(|i| {
            let of = |k: u32, a: f64, b: f64| if i >> k & 1 == 0 { a } else { b };
            let p = Point3::new(of(0, lo.x, hi.x), of(1, lo.y, hi.y), of(2, lo.z, hi.z));
            Extent2d::from_point(seen(frame, p))
        })
        .reduce(|a, b| Some(a?.union(b?)))?
}

/// The foot (`boxes`) and the contact on the floor of `plan`, traced with the floor carried on, seen along
/// `frame`'s z axis. A run in closed form (a line, a circle) has no spans to read: its contact is
/// taken within two radii of the foot. Where it runs further (a wall that leans far over the floor)
/// the round on the wide floor still leaves it, and that is refused.
fn strip(
    body: &Brep,
    foot: &Foot,
    boxes: &Boxes,
    plan: &Plan,
    frame: &Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, InsertError> {
    pay(boxes.pieces().len(), budget, stop)?;
    let seen_foot = boxes
        .pieces()
        .iter()
        .map(|b| boxed(*b).and_then(|b| seen_box(frame, b)))
        .reduce(|a, b| Some(a?.union(b?)))
        .flatten();
    let trace = plan.chains().first().and_then(crate::Planned::trace);
    let (Some(own), Some(trace), Some(floor)) = (seen_foot, trace, body.face(foot.floor)) else {
        return Ok(None);
    };
    let floor = floor.surface();
    let mut out = own;
    let mut closed_form = false;
    for run in trace.runs() {
        pay(1 + run.spans().len(), budget, stop)?;
        let Some(rail) = run.faces().iter().position(|f| *f == foot.floor) else {
            return Ok(None);
        };
        for s in run.spans() {
            let b = s
                .cells()
                .get(rail)
                .and_then(|c| floor.box_over(*c))
                .and_then(|b| seen_box(frame, b));
            let Some(b) = b else {
                return Ok(None);
            };
            out = out.union(b);
        }
        closed_form |= run.spans().is_empty();
    }
    if closed_form {
        let Some(b) = own.expanded(2.0 * foot.radius) else {
            return Ok(None);
        };
        out = out.union(b);
    }
    Ok(out.expanded(PAST * foot.radius))
}

/// What [`fill`] cuts by, where every rim of the floor the slab can reach is a side of its outline
/// that faces away from the foot ([`faces_away`]) and its wall is deep enough to hold the slab and
/// the cut; `None` otherwise. What this misses (the rims are read in boxes, the walls' depth at the
/// vertices) is still refused after, by the faces changed.
fn kept(
    body: &Brep,
    foot: &Foot,
    plan: &Plan,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Kept>, InsertError> {
    let start = foot.links.first().and_then(|(e, _)| body.edge(*e));
    let Some(frame) =
        start.and_then(|e| crate::fill_past_rim::frame_square_to(e.start().point(), foot.up))
    else {
        return Ok(None);
    };
    let Some(boxes) = Boxes::of(body, foot, budget, stop)? else {
        return Ok(None);
    };
    let strip = strip(body, foot, &boxes, plan, &frame, budget, stop)?;
    let (Some(strip), Some(floor)) = (strip, body.face(foot.floor)) else {
        return Ok(None);
    };
    pay(foot.links.len(), budget, stop)?;
    let own: BTreeSet<EdgeId> = foot.links.iter().map(|(e, _)| *e).collect();
    let mut rims = BTreeSet::new();
    let mut first = None;
    for u in floor.uses() {
        pay(1, budget, stop)?;
        let e = u.record().edge;
        if own.contains(&e) || rims.contains(&e) {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        pay(price(curve), budget, stop)?;
        for k in 0..PIECES {
            let (a, b) = part(*interval, k);
            let Some(x) = boxed(curve.enclose_over(a, b)).and_then(|x| seen_box(&frame, x)) else {
                return Ok(None);
            };
            if x.intersect(strip).is_some() {
                rims.insert(e);
                first = first.or(Some(e));
                break;
            }
        }
    }
    // none: the slab makes no room, and a foot that leaves the wide floor again ends here
    let Some(rim) = first else {
        return Ok(None);
    };
    // a rim read, one walked and the region's side made of it
    let mut halted = None;
    let none = BTreeSet::new();
    let outline = {
        let mut step = || pay(2, budget, stop).map_err(|e| halted = Some(e)).ok();
        let floors = [foot.floor];
        crate::fill_past_rim::outline_at(body, &floors, rim, &frame, (&none, 0.0), &mut step)
    };
    if let Some(e) = halted {
        return Err(e);
    }
    let Some((region, along, _)) = outline else {
        return Ok(None);
    };
    // round the foot, not a hole beside it
    pay(along.len(), budget, stop)?;
    if !matches!(region.classify(Point2::new(0.0, 0.0)), Ok(Place::Inside)) {
        return Ok(None);
    }
    let along: BTreeSet<EdgeId> = along.into_iter().collect();
    let mut walls = BTreeSet::new();
    for e in &rims {
        if !along.contains(e) {
            return Ok(None);
        }
        let tall = tall(foot.radius);
        let Some(g) = faces_away(body, foot, &boxes, *e, tall, tol, budget, stop)? else {
            return Ok(None);
        };
        walls.insert(g);
    }
    // the least depth of a vertex under the floor, of the walls reached and of what lies under the
    // slab
    let mut depth = foot.radius;
    let mut under = BTreeSet::new();
    for u in walls
        .iter()
        .filter_map(|g| body.face(*g))
        .flat_map(scx_brep::Face::uses)
    {
        pay(1, budget, stop)?;
        under.insert(u.start().id());
    }
    for block in blocks(body.vertex_slots()) {
        pay(block.len(), budget, stop)?;
        for v in block.filter_map(|i| body.vertex(VertexId::from_raw(i))) {
            let p = v.point();
            let below = -(p - frame.origin()).dot(foot.up);
            let on = Extent2d::from_point(seen(&frame, p)).and_then(|p| p.intersect(strip));
            if below > tol && (on.is_some() || under.contains(&v.id())) {
                depth = depth.min(below);
            }
        }
    }
    let depth = PAST * depth;
    // a slab the resolution would take for a face
    Ok((depth > 8.0 * tol).then_some(Kept {
        frame,
        region,
        strip,
        rims,
        walls,
        depth,
    }))
}

/// The slots of a body's table a walk reads from one payment, and poll of the stop, to the next.
pub(crate) const BLOCK: usize = 256;

/// The slots of a table in blocks of [`BLOCK`], each to be paid for before it is read: one left empty is
/// read as any other, and a body may have many more of them than entities.
pub(crate) fn blocks(slots: usize) -> impl Iterator<Item = Range<u32>> {
    let end = u32::try_from(slots).unwrap_or(u32::MAX);
    let block = move |from: u32| from..end.min(from.saturating_add(BLOCK as u32));
    (0..end).step_by(BLOCK).map(block)
}

/// `f` run on what `budget` has left and charged to it, built or not, once: what the scratch notes
/// inside, and what only its report (`work`) or its failure carries. The scratch keeps the first and is
/// not told of the rest: the blend `budget` is of notes that, less what [`fill`] says is there already.
///
/// # Errors
///
/// A spent budget.
fn on_rest<T, E>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    work: impl FnOnce(&T) -> u64,
) -> Result<Result<T, E>, Exhausted> {
    let (before, since) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, f);
    let inside = budget.used().saturating_sub(before);
    let lost = cx.scratch.take_unreported(since);
    let said = made.as_ref().map_or(0, work).saturating_sub(inside);
    budget.charge(said.saturating_add(lost))?;
    Ok(made)
}

/// The prism over `region`, seen in `frame`, from `span[0]` to `span[1]` along its z axis, its work
/// `budget`'s.
fn prism(
    region: &Region,
    frame: &Frame,
    span: [f64; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    // an extrusion states no work: its faces are paid for here, before it
    let sides = region.outer().segments().len() as u64;
    budget
        .charge(sides.saturating_add(2))
        .map_err(CreaseError::Exhausted)?;
    cx.stop.check().map_err(|_| CreaseError::Stopped)?;
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    let made = on_rest(budget, cx, |cx| extrude(region, frame, span, cx), |_| 0)
        .map_err(CreaseError::Exhausted)?;
    match made {
        Ok(made) => Ok(made.body),
        Err(MakeError::Stopped(_)) => Err(CreaseError::Stopped),
        Err(e) => Err(CreaseError::Make(e)),
    }
}

/// The history of a step, indexed, its reading paid for.
fn index<I: scx_brep::Tracked>(
    c: &EntityChanges<I>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<KeptIndex<I>, InsertError> {
    c.kept_index(|n| pay(n, budget, stop))
}

/// Whether widening the floor (`wide`) and cutting it back (`cut`) lost or changed no edge and no vertex
/// they have no business with. The steps have the rims the slab reaches: those go into the wide floor
/// and are made anew. What ends on such a rim or on the foot may be shortened, and must be there
/// after; every other is the one it was: the same curve between the same ends, the same point (`same`:
/// from the body to the wide one, and from the round's result to the cut one). The history alone does not
/// say it: a Boolean lists an edge as changed too where it only states its bound anew. What the round between the two steps
/// did is its own to answer for: the cut is held to what that left, to each piece of it, for no piece of
/// the body lies outside the floor's outline, where the cut is made. `was` gives what
/// is in each of the `slots` of the body's table, with what it costs to compare.
#[allow(clippy::too_many_arguments)]
fn nothing_lost<I: scx_brep::Tracked>(
    slots: usize,
    was: impl Fn(u32) -> Option<(I, Near, usize)>,
    [wide, blended, cut]: [&EntityChanges<I>; 3],
    [in_wide, in_blended, in_cut]: [&dyn Fn(I) -> bool; 3],
    same: [&dyn Fn(I) -> bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let to_wide = index(wide, budget, stop)?;
    let to_blended = index(blended, budget, stop)?;
    let to_cut = index(cut, budget, stop)?;
    for block in blocks(slots) {
        pay(block.len(), budget, stop)?;
        for (id, near, work) in block.filter_map(&was) {
            if near == Near::Taken {
                continue;
            }
            let ends = near == Near::Ends;
            if !ends {
                pay(2 * work, budget, stop)?;
                if !same[0](id) {
                    return Ok(false);
                }
            }
            let mut on = false;
            for w in to_wide.of(id) {
                pay(1, budget, stop)?;
                if !in_wide(w) {
                    continue;
                }
                on = true;
                for b in to_blended.of(w) {
                    pay(1, budget, stop)?;
                    if !in_blended(b) {
                        continue;
                    }
                    let mut stays = false;
                    if !ends && b == id {
                        stays = same[1](b);
                    } else {
                        for c in to_cut.of(b) {
                            pay(1, budget, stop)?;
                            stays |= in_cut(c);
                        }
                    }
                    if !stays {
                        return Ok(false);
                    }
                }
            }
            if !on {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// What the steps have to do with an edge or a vertex of the body ([`nothing_lost`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Near {
    /// A rim reached or an edge of the foot, or an end of one.
    Taken,
    /// It ends on one.
    Ends,
    Clear,
}

/// Whether the faces of `body` still in `out` bound its regions apart as they did: each region of the
/// one is one of the other, solid as it was, and none is missing or new.
fn regions_kept(
    body: &Brep,
    out: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut to: BTreeMap<RegionId, RegionId> = BTreeMap::new();
    let mut from: BTreeMap<RegionId, RegionId> = BTreeMap::new();
    let sides = |f: scx_brep::Face<'_>| {
        let of = |s| {
            let r = f.shell(s).region();
            (r.id(), r.is_solid())
        };
        // the solid side first: a net written as its plane may face the other way
        let (a, b) = (of(FaceSide::Front), of(FaceSide::Back));
        if b.1 && !a.1 { [b, a] } else { [a, b] }
    };
    for block in blocks(body.face_slots()) {
        pay(block.len(), budget, stop)?;
        for f in block.filter_map(|i| body.face(FaceId::from_raw(i))) {
            let Some(g) = out.face(f.id()) else {
                continue;
            };
            for ((a, was), (b, is)) in sides(f).into_iter().zip(sides(g)) {
                if was != is || *to.entry(a).or_insert(b) != b || *from.entry(b).or_insert(a) != a {
                    return Ok(false);
                }
            }
        }
    }
    for (b, met) in [(body, &to), (out, &from)] {
        for block in blocks(b.region_slots()) {
            pay(block.len(), budget, stop)?;
            let mut there = block.map(RegionId::from_raw);
            if there.any(|r| b.region(r).is_some() && !met.contains_key(&r)) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The separate solids of `body`.
fn solids(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<usize, InsertError> {
    let mut n = 0;
    for block in blocks(body.region_slots()) {
        pay(block.len(), budget, stop)?;
        let there = block.filter_map(|i| body.region(RegionId::from_raw(i)));
        n += there.filter(|r| r.is_solid()).count();
    }
    Ok(n)
}

/// `first` and then `next`, an edit of its result that made `body`, as one edit, all it reads paid for
/// ([`Changes::then_by`]).
fn then(
    first: Changes,
    next: Changes,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Changes, InsertError> {
    first.then_by(next, body, |o| o, |n| pay(n, budget, stop))
}

/// The warnings of the round built on another body than `body`, of the whole blend: what it said in its
/// report (`said`) and noted in the scratch (`noted`). One names what it says of the body given it by
/// `body`'s own ([`crate::insert::as_asked`]: `before` made that body, `picks` gives the pick each of its
/// asked edges is), and a raised accuracy by what `after` made of its entity in the result `out`. The
/// result's own records give the Sampled and Decided ones.
///
/// `after` is read once for all the raises, and `before` is paid for whole for each of the two names a
/// warning may hold, as each may be searched for in it.
fn warnings(
    (said, noted): (&[Warning], Vec<Warning>),
    body: &Brep,
    (before, picks): (&Changes, &BTreeMap<EdgeId, EdgeId>),
    (after, out): (&Changes, &Brep),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Warning>, InsertError> {
    pay(said.len() + noted.len(), budget, stop)?;
    let mut all = Vec::new();
    let (mut went, mut whole) = (None, None);
    for mut w in said.iter().copied().chain(noted) {
        match w.kind {
            WarningKind::Sampled { .. } | WarningKind::Decided { .. } => {}
            WarningKind::AccuracyRaised => {
                let read = match went.take() {
                    Some(read) => read,
                    None => Became::read(None, after, out, |n| pay(n, budget, stop))?,
                };
                let to = read.of(w.entity, |n| pay(n, budget, stop))?;
                all.extend(to.into_iter().map(|entity| Warning { entity, ..w }));
                went = Some(read);
            }
            _ => {
                let search = if let Some(search) = whole {
                    search
                } else {
                    let since = budget.used();
                    crate::crease_trim::corners::pay_changes(before, budget, stop)?;
                    budget.used().saturating_sub(since)
                };
                whole = Some(search);
                budget.charge(search.saturating_mul(2))?;
                stop.check()?;
                crate::insert::as_asked(&mut w, body, before, picks);
                all.push(w);
            }
        }
    }
    all.sort();
    all.dedup();
    Ok(all)
}

/// The rectangle `b`.
fn rectangle(b: Extent2d, cx: &Cx<'_>) -> Option<Region> {
    let (lo, hi) = (b.min(), b.max());
    let (right, left) = (Point2::new(hi.x, lo.y), Point2::new(lo.x, hi.y));
    let sides = [(lo, right), (right, hi), (hi, left), (left, lo)];
    let sides = sides.into_iter().map(|(a, b)| Segment::line(a, b));
    Region::new(sides.collect(), Vec::new(), cx.doc.resolution()).ok()
}

/// The body with the foot `foot` of `plan` rounded past the floor's rims (module docs). `in_scratch`
/// grows by what of `budget` the steps have noted in the scratch themselves, built or not: the blend
/// notes the rest.
///
/// # Errors
///
/// [`InsertError::Unrolled`] where a rim the slab reaches is not one the outline ends the round at,
/// or the steps change another face; [`InsertError::Crease`] with the cause of a step that did not
/// finish; the round's own on the wide floor; a spent budget or a stop.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    foot: &Foot,
    opts: &BlendOptions,
    (budget, in_scratch): (&mut Budget, &mut u64),
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let noted = cx.scratch.charged();
    let made = filled(body, plan, asks, foot, opts, budget, cx);
    *in_scratch += cx.scratch.charged().saturating_sub(noted);
    made
}

/// [`fill`], what its steps note in the scratch left there.
#[allow(clippy::too_many_arguments)]
fn filled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    foot: &Foot,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    // a floor and walls that are nets proved planes put on their planes first: that body's foot is
    // read afresh
    let edges = foot.links.iter().map(|(e, _)| *e);
    let with = crate::flat::wall_flats(body, edges, budget, cx)?;
    if !with.is_empty() {
        let flat = |cx: &mut Cx<'_>| crate::flat::flatten_beside_procedural(body, &with, tol, cx);
        let (flat, first) = on_rest(budget, cx, flat, |_| 0)?.map_err(|e| InsertError::Crease {
            chain: 0,
            cause: CreaseError::Flatten(e),
        })?;
        let mark = cx.scratch.owed_mark();
        let made = on_rest(
            budget,
            cx,
            |cx| {
                let earlier = crate::plan::Earlier::default();
                crate::insert::blend_placed(&flat, asks, opts, earlier, cx)
            },
            |b| b.done.report.work,
        )??;
        let corners = crate::made_corner::traced(made.corners, &first);
        let done = made.done;
        let said = (&done.report.warnings[..], cx.scratch.take_warnings(mark));
        let none = (Changes::default(), BTreeMap::new());
        let (before, after) = ((&first, &none.1), (&none.0, &done.body));
        for w in warnings(said, body, before, after, budget, cx.stop)? {
            cx.scratch.note_warning(w);
        }
        let changes = then(first, done.changes, &done.body, budget, cx.stop)?;
        return Ok((done.body, changes, made.made, corners));
    }
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(foot.overflow),
        why,
    };
    let blocked = || refuse(RollWhy::Blocked { face: foot.floor });
    let failed = |cause: CreaseError| cause.or(|cause| InsertError::Crease { chain: 0, cause });
    let ask = plan.chains().first().map_or(0, crate::Planned::ask);
    // perf: PF10786: the foot is traced twice more, here with the floor alone carried on past its
    // rims (the plan's own trace ends, or never starts, where a contact is off the floor) and on
    // the wide floor; and five Booleans of a few faces each
    let wide_plan = crate::plan::plan_continuing(
        body,
        asks,
        [foot.floor; 2],
        [None; 2],
        tolerance,
        budget,
        cx.stop,
        opts.reads(cx.settings.proofs),
        cx.promotes(),
    )
    .map_err(InsertError::Plan)?;
    let Some(kept) = kept(body, foot, &wide_plan, tol, budget, cx.stop)? else {
        return Err(blocked());
    };
    let past = PAST * foot.radius;
    let slab = rectangle(kept.strip, cx).ok_or_else(blocked)?;
    let around = kept.strip.expanded(past).and_then(|b| rectangle(b, cx));
    let around = around.ok_or_else(blocked)?;
    let (deep, tall) = (-2.0 * kept.depth, tall(foot.radius));

    // the floor made wide
    let slab = prism(&slab, &kept.frame, [-kept.depth, 0.0], budget, cx).map_err(failed)?;
    let wide = joined(body, &slab, BooleanOp::Union, budget, cx).map_err(failed)?;
    // the slab's top goes into the floor: a floor kept a net (geometry promotion off) does not take it,
    // and the rims would still stand in the round's way
    let top = |f: FaceId| {
        let out = crate::runout::outward(&wide.body, f);
        out.is_some_and(|n| n.dot(foot.up) > 0.5)
    };
    let of_slab = |o: &Origin| matches!(o, Origin::Operand(..));
    pay(wide.changes.faces.created.len(), budget, cx.stop)?;
    let mut new = wide.changes.faces.created.iter();
    if new.any(|(f, origins)| origins.iter().all(of_slab) && top(*f)) {
        return Err(blocked());
    }
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut on_wide = Vec::new();
    let to_wide = index(&wide.changes.edges, budget, cx.stop)?;
    for (e, _) in &foot.links {
        pay(1, budget, cx.stop)?;
        let mut now = to_wide.of(*e);
        let (Some(now), None) = (now.next(), now.next()) else {
            return Err(blocked());
        };
        edges.insert(now, *e);
        on_wide.push(now);
    }
    let asked = asks.get(ask).ok_or_else(blocked)?;
    let on_wide = BlendAsk {
        edges: on_wide,
        ..asked.clone()
    };

    // the foot rounded there; the size that fits, if it does not, is the caller's to look for
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..opts.clone()
    };
    let mark = cx.scratch.owed_mark();
    let rounded = on_rest(
        budget,
        cx,
        |cx| {
            let earlier = crate::plan::Earlier::default();
            crate::insert::blend_placed(&wide.body, &[on_wide], &opts, earlier, cx)
        },
        |b| b.done.report.work,
    )??;
    if !rounded.corners.is_empty() {
        return Err(blocked());
    }

    // and what is past the outline cut off again
    let around = prism(&around, &kept.frame, [deep, tall], budget, cx).map_err(failed)?;
    let within = prism(
        &kept.region,
        &kept.frame,
        [deep - past, tall + past],
        budget,
        cx,
    )
    .map_err(failed)?;
    let ring = joined(&around, &within, BooleanOp::Subtract, budget, cx).map_err(failed)?;
    let blended = rounded.done;
    let cut = joined(&blended.body, &ring.body, BooleanOp::Subtract, budget, cx).map_err(failed)?;
    if solids(&cut.body, budget, cx.stop)? != solids(body, budget, cx.stop)? {
        return Err(blocked());
    }
    // a new face of the cut alone, none of it the body's: it stands free
    pay(cut.changes.faces.created.len(), budget, cx.stop)?;
    let lip = cut.changes.faces.created.iter().any(|(f, origins)| {
        cut.body.face(*f).is_some() && origins.iter().all(|o| matches!(o, Origin::Operand(..)))
    });
    if lip {
        return Err(blocked());
    }
    // nor may the cut meet a wall of the boss, one that runs out over the floor's outline higher up:
    // the boss stands whole
    let faces = [
        &wide.changes.faces,
        &blended.changes.faces,
        &cut.changes.faces,
    ];
    let [wide_faces, blended_faces, cut_faces] = [
        index(faces[0], budget, cx.stop)?,
        index(faces[1], budget, cx.stop)?,
        index(faces[2], budget, cx.stop)?,
    ];
    let mut boss = BTreeSet::new();
    let walls: BTreeSet<FaceId> = foot.links.iter().map(|(_, w)| *w).collect();
    for w in &walls {
        for w in wide_faces.of(*w) {
            for w in blended_faces.of(w) {
                for w in cut_faces.of(w) {
                    pay(1, budget, cx.stop)?;
                    boss.insert(w);
                }
            }
        }
    }
    let of_boss = |e: EdgeId| {
        let edge = cut.body.edge(e);
        edge.is_some_and(|e| e.fins().any(|f| boss.contains(&f.face)))
    };
    pay(cut.changes.edges.created.len(), budget, cx.stop)?;
    if cut.changes.edges.created.iter().any(|(e, _)| of_boss(*e)) {
        return Err(blocked());
    }
    let mut made = Vec::new();
    for m in rounded.made {
        let edge = *edges.get(&m.edge).ok_or_else(blocked)?;
        for face in cut_faces.of(m.face) {
            budget.charge(1)?;
            if cut.body.face(face).is_some() {
                made.push(MadeFace {
                    wedge: None,
                    face,
                    edge,
                    chain: 0,
                    ask,
                    blend: m.blend.clone(),
                });
            }
        }
    }
    if made.is_empty() {
        return Err(failed(CreaseError::NoRound));
    }
    let steps = [
        (&wide.body, &wide.changes),
        (&blended.body, &blended.changes),
        (&cut.body, &cut.changes),
    ];
    if !unharmed(body, foot, &kept, steps, budget, cx.stop)? {
        return Err(blocked());
    }
    let said = (&blended.report.warnings[..], cx.scratch.take_warnings(mark));
    let (before, after) = ((&wide.changes, &edges), (&cut.changes, &cut.body));
    for w in warnings(said, body, before, after, budget, cx.stop)? {
        cx.scratch.note_warning(w);
    }
    let changes = then(
        wide.changes,
        blended.changes,
        &blended.body,
        budget,
        cx.stop,
    )?;
    let changes = then(changes, cut.changes, &cut.body, budget, cx.stop)?;
    // the slab and the cut are no operands of the blend's
    crate::crease_trim::corners::pay_changes(&changes, budget, cx.stop)?;
    let (changes, _) = own_region(changes, Vec::new(), BTreeMap::new());
    let mut ok = &walls | &kept.walls;
    ok.insert(foot.floor);
    let changed = without_rewritten(body, &cut.body, &changes, &mut || {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)
    })?;
    for face in crate::room::touched(&changed) {
        pay(1, budget, cx.stop)?;
        if !ok.contains(&face) && body.face(face).is_some() {
            return Err(refuse(RollWhy::Blocked { face }));
        }
    }
    Ok((cut.body, changes, made, Vec::new()))
}

/// Whether the three `steps`, each its result and its history, left everything of `body` that is not theirs: its edges and vertices
/// ([`nothing_lost`]) and its solids and voids ([`regions_kept`]).
fn unharmed(
    body: &Brep,
    foot: &Foot,
    kept: &Kept,
    steps: [(&Brep, &Changes); 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    // the set made, and the ends of each read
    pay(2 * (kept.rims.len() + foot.links.len()), budget, stop)?;
    let mut ours = kept.rims.clone();
    ours.extend(foot.links.iter().map(|(e, _)| *e));
    let ends: BTreeSet<VertexId> = ours
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    let edges = |i: u32| {
        let e = body.edge(EdgeId::from_raw(i))?;
        let near = if ours.contains(&e.id()) {
            Near::Taken
        } else if e.ends().iter().any(|v| ends.contains(v)) {
            Near::Ends
        } else {
            Near::Clear
        };
        let work = match e.shape() {
            EdgeShape::Curve { curve, .. } => price(curve),
            EdgeShape::Collapsed => 1,
        };
        Some((e.id(), near, work))
    };
    let vertices = |i: u32| {
        let v = body.vertex(VertexId::from_raw(i))?;
        let near = if ends.contains(&v.id()) {
            Near::Taken
        } else {
            Near::Clear
        };
        Some((v.id(), near, 1))
    };
    let in_edges = steps.map(|(b, _)| move |e: EdgeId| b.edge(e).is_some());
    let in_vertices = steps.map(|(b, _)| move |v: VertexId| b.vertex(v).is_some());
    let ([a, b, c], [x, y, z]) = (&in_edges, &in_vertices);
    let [(wide, _), (blended, _), (cut, _)] = steps;
    let edge = |a: &Brep, b: &Brep, e: EdgeId| {
        let two = a.edge(e).zip(b.edge(e));
        two.is_some_and(|(a, b)| a.ends() == b.ends() && a.shape() == b.shape())
    };
    let vertex = |a: &Brep, b: &Brep, v: VertexId| {
        let two = a.vertex(v).zip(b.vertex(v));
        two.is_some_and(|(a, b)| a.point() == b.point())
    };
    let same_edges: [&dyn Fn(EdgeId) -> bool; 2] =
        [&|e| edge(body, wide, e), &|e| edge(blended, cut, e)];
    let same_vertices: [&dyn Fn(VertexId) -> bool; 2] =
        [&|v| vertex(body, wide, v), &|v| vertex(blended, cut, v)];
    let (of_edges, of_vertices) = (
        steps.map(|(_, c)| &c.edges),
        steps.map(|(_, c)| &c.vertices),
    );
    Ok(nothing_lost(
        body.edge_slots(),
        edges,
        of_edges,
        [a, b, c],
        same_edges,
        budget,
        stop,
    )? && nothing_lost(
        body.vertex_slots(),
        vertices,
        of_vertices,
        [x, y, z],
        same_vertices,
        budget,
        stop,
    )? && regions_kept(body, cut, budget, stop)?)
}

/// `a` and `b` under `op`, its work `budget`'s.
fn joined(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, CreaseError> {
    cx.stop.check().map_err(|_| CreaseError::Stopped)?;
    let made = on_rest(budget, cx, |cx| boolean(a, b, op, cx), |d| d.report.work)
        .map_err(CreaseError::Exhausted)?;
    made.map_err(|e| match e {
        BooleanError::Exhausted { limit } => CreaseError::Exhausted(Exhausted { limit }),
        e if e.kind() == ErrorKind::Cancelled => CreaseError::Stopped,
        e => CreaseError::Boolean(e),
    })
}

#[cfg(test)]
mod tests;
