// Written for solidcorex. Apache-2.0.
//! What closes a blend at an end where a wall stands in the part as drawn (row `PF12843`).
//!
//! [`super::blend_into_walls`] blends the part without what stands above a face. A wall that goes on
//! below that face is left level with it, and at such a made level end
//! [`SurfaceExtension::Tangent`] would close a round flat, as at a wall drawn so. But the wall stands
//! there, and its own surface carried on is where the blend ends.
//!
//! The wall is met twice at the pick's end `v`: `W`, with a foot of the column there on one of the pick's
//! faces, and `F`, which meets the pick's other face there and is what the blend on the cut part ends
//! on. They are one face where the wall is whole, and several where it is divided at `v`. So `F` is
//! looked for from `W` across the edges the wall's faces share at `v` ([`joined`]). Where their crease runs up
//! from `v` in the plane of the pick's other face, `W` alone ends the blend and nothing here is asked
//! ([`super::run_into`], row `PF13029`). Elsewhere:
//!
//! - no way there but over a crease: `F` is another wall, which does stop. The caller's choice stands;
//! - one surface, a net read as the plane, cylinder or cone it is: the blend follows it;
//! - tangent, and two surfaces: what is outside `W` carried on is not given back by the column, so the end
//!   may only lie within it. That is told by how the two bend beside their common line, a plane or a
//!   cylinder each: `F`'s end has to turn into the wall no less than `W` does. Where the asked
//!   end does, it stands; where only `F` itself does, the blend follows `F`. But where `W`'s foot runs
//!   along the common line, what lies past that line is `F`'s: there the blend ends on `F`, and `W`,
//!   which the column carries on past the line, has to turn no less than `F` ([`past_line`]). That is
//!   asked too where `F` is cut away with `W` and the pick runs on past `v`;
//! - anything else is not told, and the route is not taken: its flat end would be made, not drawn. Which route
//!   answers then, or whether one does, is the blend's.
//!
//! **Tangent** is by what the end needs: the bends alone tell two surfaces apart only where their
//! tilt at the common line comes to no more than the body's zone over the reach of the blend's cut. More is a
//! crease. The recorded accuracy of the edge and the faces is asked only of a tilt that is neither an
//! ordinary crease nor within that zone: where it could hide such a tilt, the join is not told. An
//! ordinary crease stays one whatever accuracy is recorded. Faces read from nets as one surface are one,
//! whatever their nets' tilt. How far two bends part over the reach is estimated to second order, which
//! doesn't enclose the surfaces carried on.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Convexity};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Pick, WallColumn, ends};
use crate::insert::InsertError;
use crate::opening::pay;
use crate::past_opening::faces_of;
use crate::turned_back::RUN_ON_SIN;
use crate::{BlendOptions, EdgeExtension, SurfaceExtension};

/// What a blend ends on at a pick's end where a wall stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Stands {
    /// What the caller asks: no wall stands there, or the asked end is right beside it.
    Asked,
    /// The wall, carried on.
    Wall,
    /// Not told: neither may be built in silence.
    Untold,
}

/// What the blend on the part `without` the walls carries on at the ends of its edges.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Ends {
    /// What `opts` say.
    AsAsked,
    /// These, at every end of every edge.
    These(Vec<EdgeExtension>),
    /// An end is not told ([`Stands::Untold`]).
    Untold,
}

/// How two faces of a wall join at an edge, the surest first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Join {
    /// Tangent, or one surface.
    Tangent,
    /// Not told tangent or creased.
    Untold,
    /// A crease within the kernel's angle for an edge that runs on ([`RUN_ON_SIN`]).
    Slight,
}

/// What the blend on the part without the walls comes to at a pick's end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ending {
    /// Its end is there too, with this asked of it.
    Here(Option<SurfaceExtension>),
    /// It runs on past there, and the columns alone bound what is given back.
    Past,
}

impl Ending {
    fn follows(self) -> bool {
        self == Self::Here(Some(SurfaceExtension::Follow))
    }
}

/// An end read: the vertex, the pick and its faces, and what the blend comes to there.
#[derive(Clone, Copy)]
struct At<'a> {
    vertex: VertexId,
    pick: EdgeId,
    sides: &'a [FaceId],
    ending: Ending,
    /// How far from the pick its cut reaches.
    reach: f64,
}

/// The ends of the blend of `found`, the images on `without` of the picks `each` of `body`, but those at
/// `into`, where it runs on into the wall ([`super::run_into`]).
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn ends_on_walls(
    (body, without): (&Brep, &Brep),
    columns: &[WallColumn],
    (each, found, reaches): (&[Pick], &[Vec<EdgeId>], &[f64]),
    (opts, into): (&BlendOptions, &BTreeSet<VertexId>),
    tolerance: f64,
    (budget, cx): (&mut Budget, &Cx<'_>),
) -> Result<Ends, InsertError> {
    let mut walls: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
    for c in columns {
        for &g in &c.feet {
            pay(budget, cx.stop)?;
            let wall = faces_of(body, g).into_iter().find(|w| *w != c.face);
            walls.extend(wall.map(|w| (g, w)));
        }
    }
    let mut any = false;
    let mut out = Vec::new();
    for ((p, pieces), &reach) in each.iter().zip(found).zip(reaches) {
        let sides: Vec<FaceId> = faces_of(body, p.edge).into_iter().collect();
        // the ends of the pick's images, with what is asked there
        let mut images = Vec::new();
        for &e in pieces {
            for w in ends(without, e).into_iter().flatten() {
                pay(budget, cx.stop)?;
                let asked = crate::corner::extension_at(
                    opts.surface_extension,
                    &opts.edge_extensions,
                    e,
                    w,
                );
                let place = without.vertex(w).map(scx_brep::Vertex::point);
                images.push((e, w, place, asked));
            }
        }
        for v in ends(body, p.edge).into_iter().flatten() {
            // (there the blend runs on into the wall)
            if into.contains(&v) {
                continue;
            }
            let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            let mut end = At {
                vertex: v,
                pick: p.edge,
                sides: &sides,
                ending: Ending::Past,
                reach,
            };
            let mut past = true;
            for (_, _, place, asked) in &mut images {
                if place.is_none_or(|q| (q - at).length() > tolerance) {
                    continue;
                }
                past = false;
                end.ending = Ending::Here(*asked);
                match stands(body, &walls, end, budget, cx)? {
                    Stands::Asked => {}
                    Stands::Wall => {
                        any = true;
                        *asked = Some(SurfaceExtension::Follow);
                    }
                    Stands::Untold => return Ok(Ends::Untold),
                }
            }
            if past && stands(body, &walls, end, budget, cx)? == Stands::Untold {
                return Ok(Ends::Untold);
            }
        }
        out.extend(images.into_iter().filter_map(|(edge, w, _, asked)| {
            asked.map(|extension| EdgeExtension {
                edge,
                extension,
                vertex: Some(w),
            })
        }));
    }
    Ok(if any { Ends::These(out) } else { Ends::AsAsked })
}

/// What the end `at` ends on, `walls` the walls of the columns by their feet (module docs).
fn stands(
    body: &Brep,
    walls: &BTreeMap<EdgeId, FaceId>,
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stands, InsertError> {
    let Some(vertex) = body.vertex(at.vertex) else {
        return Ok(Stands::Asked);
    };
    // the walls with a foot here on one side of the pick, and the faces that meet either side here
    let mut feet = BTreeSet::new();
    let mut met: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for e in vertex.edges().filter(|e| e.id() != at.pick) {
        pay(budget, cx.stop)?;
        let on = faces_of(body, e.id());
        for &side in on.iter().filter(|f| at.sides.contains(f)) {
            let wall = walls.get(&e.id()).filter(|w| **w != side);
            feet.extend(wall.map(|&w| (w, side, e.id())));
            for &f in on.iter().filter(|f| **f != side) {
                met.entry(f).or_default().insert(side);
            }
        }
    }
    let mut told = Stands::Asked;
    for &(w, side, foot) in &feet {
        // whether `f` meets the pick's other side here (an edge has two)
        let across = |f: FaceId| met.get(&f).is_some_and(|s| s.iter().any(|x| *x != side));
        if across(w) {
            told = Stands::Wall;
            continue;
        }
        let joined = joined(body, w, at, budget, cx)?;
        for (f, join) in joined {
            pay(budget, cx.stop)?;
            if f == w || !across(f) {
                continue;
            }
            match beside(body, (w, f, side), (foot, join), at, budget, cx)? {
                Stands::Asked => {}
                Stands::Wall => told = Stands::Wall,
                Stands::Untold => return Ok(Stands::Untold),
            }
        }
    }
    Ok(told)
}

/// The faces of the wall of `w` about the vertex of `at`, across the edges they share there, each with the
/// least sure join on its surest way: none of the pick's own, and over no crease but a slight one.
fn joined(
    body: &Brep,
    w: FaceId,
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Join>, InsertError> {
    let mut links: Vec<([FaceId; 2], Join)> = Vec::new();
    for e in body
        .vertex(at.vertex)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
    {
        pay(budget, cx.stop)?;
        let on: Vec<FaceId> = faces_of(body, e.id()).into_iter().collect();
        let &[a, b] = on.as_slice() else { continue };
        if at.sides.contains(&a) || at.sides.contains(&b) {
            continue;
        }
        links.extend(join(body, e, [a, b], at, budget, cx)?.map(|j| ([a, b], j)));
    }
    let mut out = BTreeMap::from([(w, Join::Tangent)]);
    for most in [Join::Tangent, Join::Untold, Join::Slight] {
        loop {
            let mut more = Vec::new();
            for &([a, b], join) in &links {
                pay(budget, cx.stop)?;
                if join <= most && out.contains_key(&a) != out.contains_key(&b) {
                    more.push(if out.contains_key(&a) { b } else { a });
                }
            }
            if more.is_empty() {
                break;
            }
            out.extend(more.into_iter().map(|f| (f, most)));
        }
    }
    Ok(out)
}

/// How the faces `on` of the edge `e` join at the vertex of `at`, for an end that reaches as far as `at` does
/// (module docs); `None` at a crease past [`RUN_ON_SIN`].
fn join(
    body: &Brep,
    e: scx_brep::Edge<'_>,
    on: [FaceId; 2],
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Join>, InsertError> {
    // whether the two part by more than `angle`; `None` where that is not told
    let parted = |angle: f64, budget: &mut Budget| match scx_bodyq::convex_at_metered(
        body,
        e.id(),
        at.vertex,
        angle,
        budget,
        cx.stop,
    ) {
        Ok(Convexity::Convex | Convexity::Concave) => Ok(Some(true)),
        Ok(Convexity::Tangent) => Ok(Some(false)),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    };
    match parted(RUN_ON_SIN, budget)? {
        Some(true) => return Ok(None),
        Some(false) => {}
        None => return Ok(Some(Join::Untold)),
    }
    let zone = body.resolution().zone().mm();
    let least = (zone / at.reach).min(RUN_ON_SIN);
    if parted(least, budget)? == Some(false) {
        return Ok(Some(Join::Tangent));
    }
    let read = crate::keep_features::read_walls(body, &BTreeSet::from(on), budget, cx)?;
    if let [a, b] = read.as_slice()
        && crate::keep_features::one_wall(body, a, b)
    {
        return Ok(Some(Join::Tangent));
    }
    // what the edge and its faces are off by can tilt them as much
    let own = e.accuracy().map_or(0.0, |x| x.acc.length().mm());
    let of = |f| body.face(f).and_then(scx_brep::Face::accuracy);
    let off = on.into_iter().filter_map(of).map(|x| x.length().mm());
    let most = (zone + own + off.sum::<f64>()) / at.reach;
    Ok(Some(
        if most < RUN_ON_SIN && parted(most, budget)? == Some(true) {
            Join::Slight
        } else {
            Join::Untold
        },
    ))
}

/// What a blend ends on where the wall `w` over `foot`, on the pick's face `side`, runs on into the face `f`
/// by `join`.
fn beside(
    body: &Brep,
    (w, f, side): (FaceId, FaceId, FaceId),
    (foot, join): (EdgeId, Join),
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stands, InsertError> {
    // another wall: only a wall carried on past the line is asked where it comes to lie
    if join == Join::Slight && at.ending != Ending::Past {
        return Ok(Stands::Asked);
    }
    let read = crate::keep_features::read_walls(body, &BTreeSet::from([w, f]), budget, cx)?;
    let of = |x: FaceId| read.iter().find(|(g, _)| *g == x);
    let follows = at.ending.follows();
    // what is asked to follow has no made flat end to be spared; nor has a crease
    let untold = if follows || join == Join::Slight {
        Stands::Asked
    } else {
        Stands::Untold
    };
    let (Some(wall), Some(end)) = (of(w), of(f)) else {
        return Ok(untold);
    };
    if crate::keep_features::one_wall(body, wall, end) {
        // a plane carried on is one plane under every choice
        let flat = matches!(wall.1, Surface::Plane(_));
        return Ok(if flat { Stands::Asked } else { Stands::Wall });
    }
    let p = body.vertex(at.vertex).map(scx_brep::Vertex::point);
    let bends = |p| Some((bend(body, wall, p)?, bend(body, end, p)?));
    let read = p.filter(|_| join != Join::Untold).and_then(bends);
    let Some((over, under)) = read else {
        return Ok(untold);
    };
    let (kw, kf) = (over.turn, under.turn);
    let zone = body.resolution().zone().mm();
    let apart = |a: Vec3, b: Vec3, by: f64| a.cross(b).length() > by;
    // two cylinders bend beside one line only where their axes run along it
    let axes = over.axis.zip(under.axis);
    if axes.is_some_and(|(a, b)| apart(a, b, zone / at.reach)) {
        return Ok(untold);
    }
    // where the end bends less than the wall it lies out of it by half the difference times the square
    // of how far it reaches: an estimate to second order, no enclosure of the surfaces carried on
    let lies = |end: f64, wall: f64| 0.5 * (wall - end) * at.reach * at.reach;
    let within = |end: f64, wall: f64| lies(end, wall) <= zone;
    let foot = super::leaving(body, foot, at.vertex).and_then(Vec3::normalized);
    let line = over.axis.or(under.axis);
    let along = (line.zip(foot)).is_some_and(|(l, g)| !apart(l, g.into(), RUN_ON_SIN));
    if join == Join::Slight {
        // the wall carried on starts out of the other by the crease's tilt, or into it
        let inward = p.and_then(|p| crate::cliff::outward_at(body, side, p));
        let Some((inward, line)) = inward.map(|n| n * -1.0).zip(line).filter(|_| along) else {
            return Ok(Stands::Asked);
        };
        let way = over.outward.cross(line);
        let way = if way.dot(inward) < 0.0 {
            way * -1.0
        } else {
            way
        };
        let tilt = way.dot(under.outward);
        let out = |x: f64| tilt * x + 0.5 * (kf - kw) * x * x;
        let turns = tilt / (kw - kf);
        let most = out(turns.clamp(0.0, at.reach)).max(out(at.reach));
        return Ok(if most <= zone {
            Stands::Asked
        } else {
            Stands::Untold
        });
    }
    if along {
        return Ok(past_line((kw, kf), at.ending, within));
    }
    let asked = if follows { kf } else { kf.min(0.0) };
    Ok(if at.ending == Ending::Past || within(asked, kw) {
        Stands::Asked
    } else if within(kf, kw) {
        Stands::Wall
    } else {
        // every end there is stands out of the wall
        Stands::Untold
    })
}

/// [`beside`] where the foot of the wall that bends by `kw` runs along the line it shares with the one that
/// bends by `kf`: the material past that line is the other's.
fn past_line((kw, kf): (f64, f64), ending: Ending, within: impl Fn(f64, f64) -> bool) -> Stands {
    if !within(kw, kf) {
        // the column gives back more than stands there
        Stands::Untold
    } else if ending == Ending::Past || ending.follows() || within(0.0, kf) && within(kf, 0.0) {
        Stands::Asked
    } else {
        Stands::Wall
    }
}

/// A plane or a cylinder beside a point of it.
struct Bend {
    /// How fast it turns into its material, negative where it turns out of it.
    turn: f64,
    /// The cylinder's axis.
    axis: Option<Vec3>,
    /// Its unit normal out of the material.
    outward: Vec3,
}

/// The [`Bend`] of a face read as a plane or a cylinder at `p`.
fn bend(body: &Brep, (f, surface): &(FaceId, Surface), p: Point3) -> Option<Bend> {
    let outward = crate::cliff::outward_on(body, *f, surface, p)?;
    let (turn, axis) = match surface {
        Surface::Plane(_) => (0.0, None),
        Surface::Cylinder(c) => {
            let axis = Vec3::from(c.frame().z());
            let from = p - c.frame().origin();
            let out = from - axis * from.dot(axis);
            let turn = 1.0 / c.radius().mm();
            (
                if outward.dot(out) > 0.0 { turn } else { -turn },
                Some(axis),
            )
        }
        _ => return None,
    };
    turn.is_finite().then_some(Bend {
        turn,
        axis,
        outward,
    })
}
