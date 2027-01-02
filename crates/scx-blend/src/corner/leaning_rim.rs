// Written for solidcorex. Apache-2.0.
//! A smaller round on a leaning edge between two flat walls, in two passes (row `PF8003`; the
//! pin's #36890, `blend::blend_corner::mixed_saddle::leaning_rim_plan`): the two equal rounds
//! of the rim it runs into first, then the smaller one along the wall edge and on along their
//! mitre.
//!
//! **The corners.** A vertex of exactly three edges, all asked, each a circle round of one
//! radius along a line between two planes, all of one convexity. Two of them (the pair) share
//! the plane `A` and one radius `R`; the third, of the smaller radius `r`, lies between the
//! pair's other faces and leans on `A`. The pair's rounds meet in their mitre, which carries
//! the wall edge on to where their rails cross on `A`; there the two rounds' normals agree, so
//! a ball of `r < R` rolled along the mitre closes up at that point. The ball reaches every
//! point it can, so the corner is the exact one, where a setback's fill takes off more. Where
//! the walls lean by different angles the pair's rails cross the wall edge at two heights, and
//! a short edge between one wall and the other wall's round joins the wall edge to the mitre,
//! tangent to both ([`run_on`]). Square to `A`, the corner is [`super::saddle`]'s tight one.
//!
//! **Which picks go first**: the pairs, and every pick joined to them at a vertex that is not
//! one of these corners. **Room** (the pin's): along each wall edge the farther of the pair's
//! two crossings, along each pair edge the crossing of the rails on `A`, summed over the
//! corners on the edge, leave ten approximation tolerances of it. A corner without that room,
//! or whose wall edge the picks join to its pair by another way too, so that no order of the
//! two exists, keeps its setback.
//!
//! **Nets** (row `PF8694`): beside nets the corner is the same one, told by the edges' own
//! directions at the vertex, as [`super::saddle`]'s is: no net is read as a plane. The mitre is
//! read off the body the first pass built, and a corner it left without one is refused by name.
//!
//! Decided from the plan and the body before anything is built.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use super::saddle::{
    Along, SQUARE, Saddle, SaddleCorner, across, leaning_setbacks, roomy, shared_face,
};
use super::used_up_edge::{Rim, UsedUp};
use super::{away, ball_round, bend_of, plane_round, same_radius, size_of};
use crate::insert::MadeFace;
use crate::plan::{Bend, Plan};
use crate::{BlendAsk, BlendOptions, CornerChoice, CornerKind, InsertError};

/// One corner of [`leaning_rim`], with what the pair's rounds use of its edges.
struct RimCorner {
    corner: SaddleCorner,
    wall: EdgeId,
    pair: [EdgeId; 2],
    /// How far the pair's rounds reach along the wall edge from the vertex.
    reach_wall: f64,
    /// How far along each pair edge the pair's rails on the shared face cross.
    reach_pair: [f64; 2],
    /// How far along the wall edge each of the two rounds reaches; `reach_wall` is the larger.
    setbacks: [f64; 2],
    /// That crossing in the pair edges' directions.
    crossing: [f64; 2],
    /// The radius of the pair, and the edges' directions from the vertex: the wall edge's and the pair's.
    big_r: f64,
    up: Vec3,
    along: [Vec3; 2],
    /// The pair's shared face.
    plane: FaceId,
    /// Whether the rounds take material off.
    convex: bool,
}

impl RimCorner {
    /// The corner as [`UsedUp::read`] reads it.
    fn rim(&self) -> Rim {
        Rim {
            vertex: self.corner.vertex,
            wall: self.wall,
            plane: self.plane,
            up: self.up,
            along: self.along,
            pair: self.pair,
            radii: [self.big_r, self.corner.radius],
            setbacks: self.setbacks,
            crossing: self.crossing,
        }
    }
}

/// The passes of `asks` planned as `plan` on `body` (module docs); `None` where no corner is
/// one, or a swept turn is asked (the pin's). A corner styled as a setback, or with a setback
/// asked at it, is none.
///
/// Work: three directions a corner, and a walk over the asked edges' ends for each round of
/// corners dropped for want of room; of a corner whose wall edge is used up, its end face's edges.
///
/// # Errors
///
/// A spent budget or a stop, from the reading of a used up wall edge.
pub(crate) fn leaning_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    if opts.any_swept() {
        return Ok(None);
    }
    let mut corners: Vec<RimCorner> = plan
        .corners()
        .iter()
        .filter(|c| {
            matches!(c.kind(), CornerKind::Meet { .. })
                && c.others().is_empty()
                && opts.corner_style(c.vertex()) != CornerChoice::Setback
                && !opts.setbacks.iter().any(|s| {
                    c.blended().contains(&s.edge) && s.vertex.is_none_or(|v| v == c.vertex())
                })
        })
        .filter_map(|c| rim_corner(body, plan, asks, c.vertex(), c.blended()))
        .collect();
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.clone()).collect();
    let tol = body.resolution().approx().mm();
    // a wall edge too short for its one corner's rounds, whatever else that corner lacks
    let mut used_up: Vec<UsedUp> = Vec::new();
    let mut at_wall: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for c in &corners {
        *at_wall.entry(c.wall).or_default() += 1;
    }
    let mut short = Vec::new();
    for c in corners
        .iter()
        .filter(|c| c.convex && at_wall.get(&c.wall) == Some(&1))
    {
        if length(body, c.wall).is_some_and(|len| !roomy(c.reach_wall, len, tol)) {
            short.push(c.rim());
        }
    }
    if !short.is_empty() {
        budget.charge(picked.len() as u64)?;
        stop.check()?;
        let asked: BTreeSet<EdgeId> = picked.iter().copied().collect();
        for rim in &short {
            used_up.extend(UsedUp::read(body, rim, &asked, budget, stop)?);
        }
    }
    let gone: BTreeSet<EdgeId> = used_up.iter().map(UsedUp::wall).collect();
    // each round of the loop drops a corner or is the last
    let first = loop {
        if corners.is_empty() {
            return Ok(None);
        }
        let whole = |e: EdgeId| {
            if gone.contains(&e) {
                return false;
            }
            let need: f64 = corners
                .iter()
                .flat_map(|c| {
                    [
                        (c.wall, c.reach_wall),
                        (c.pair[0], c.reach_pair[0]),
                        (c.pair[1], c.reach_pair[1]),
                    ]
                })
                .filter(|&(x, _)| x == e)
                .map(|(_, reach)| reach)
                .sum();
            !length(body, e).is_some_and(|len| roomy(need, len, tol))
        };
        let joined = joined_to_pairs(body, &picked, &corners);
        let keep: Vec<bool> = corners
            .iter()
            .map(|c| {
                !joined.contains(&c.wall) && ![c.wall, c.pair[0], c.pair[1]].into_iter().any(whole)
            })
            .collect();
        if keep.iter().all(|&k| k) {
            break joined;
        }
        let mut keep = keep.into_iter();
        corners.retain(|_| keep.next().unwrap_or(false));
    };
    let kept: BTreeSet<EdgeId> = corners.iter().map(|c| c.wall).collect();
    used_up.retain(|u| kept.contains(&u.wall()));
    Ok(Some(Saddle {
        first,
        corners: corners.into_iter().map(|c| c.corner).collect(),
        rolled: false,
        owed: Vec::new(),
        doubt: None,
        in_turn: false,
        used_up,
        limits: Vec::new(),
    }))
}

/// The corner at `v` of the three asked edges `blended`, where it is one (module docs).
fn rim_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
) -> Option<RimCorner> {
    let &[e0, e1, e2] = blended else {
        return None;
    };
    if e0 == e1 || e1 == e2 || e0 == e2 {
        return None;
    }
    let stored = blended.iter().all(|&e| plane_round(body, e));
    let read = |e: EdgeId| -> Option<(EdgeId, f64, Vec3, [FaceId; 2])> {
        if !ball_round(plan, asks, e) {
            return None;
        }
        let r = size_of(plan, asks, e)?.mm();
        let (dir, faces) = if stored {
            away(body, e, v).ok()?
        } else {
            across(body, e, v)?
        };
        (r.is_finite() && r > 0.0).then_some((e, r, dir, faces))
    };
    let (x, y, z) = (read(e0)?, read(e1)?, read(e2)?);
    let bend = bend_of(plan, e0)?;
    if bend_of(plan, e1) != Some(bend) || bend_of(plan, e2) != Some(bend) {
        return None;
    }
    let (wall, a, b) = if same_radius(x.1, y.1) {
        (z, x, y)
    } else if same_radius(x.1, z.1) {
        (y, x, z)
    } else if same_radius(y.1, z.1) {
        (x, y, z)
    } else {
        return None;
    };
    let ((wall, r, up, sides), (ea, big_r, da, fa), (eb, _, db, fb)) = (wall, a, b);
    if same_radius(r, big_r) || r > big_r {
        return None;
    }
    let (plane, wall_a, wall_b) = shared_face(fa, fb)?;
    if !(sides == [wall_a, wall_b] || sides == [wall_b, wall_a]) {
        return None;
    }
    // square to the shared face: the tight corner of the saddle passes
    if up.dot(da).abs() <= SQUARE && up.dot(db).abs() <= SQUARE {
        return None;
    }
    // where the round of each pair edge has its rails: how far along the other pair edge its
    // rail on the shared face crosses it, and how far up the wall edge its rail on the wall
    let [a_on_b, a_up] = leaning_setbacks(big_r, da, [db, up])?;
    let [b_on_a, b_up] = leaning_setbacks(big_r, db, [da, up])?;
    // the rails on the shared face cross at `b_on_a da + a_on_b db` from the vertex, whose foot
    // on each pair edge is as far along it as the rounds use
    let cos = da.dot(db);
    Some(RimCorner {
        corner: SaddleCorner {
            vertex: v,
            odd: ea,
            pair: [wall, wall],
            runs: [vec![wall], Vec::new()],
            radius: r,
            along: Along::Mitre {
                plane,
                rim: [ea, eb],
            },
            nets: !stored,
            beside: false,
        },
        wall,
        pair: [ea, eb],
        big_r,
        up,
        along: [da, db],
        plane,
        convex: bend == Bend::Convex,
        reach_wall: a_up.max(b_up),
        setbacks: [a_up, b_up],
        crossing: [b_on_a, a_on_b],
        reach_pair: [
            (b_on_a + a_on_b * cos).max(0.0),
            (a_on_b + b_on_a * cos).max(0.0),
        ],
    })
}

/// The distance between the ends of `e`, a line.
fn length(body: &Brep, e: EdgeId) -> Option<f64> {
    let [a, b] = body.edge(e)?.ends();
    Some((body.vertex(a)?.point() - body.vertex(b)?.point()).length())
}

/// The pairs of `corners`, and every edge of `picked` joined to them at a vertex that is not
/// one of `corners`' own (the pin's `picks_joined_to_pairs`), each once.
fn joined_to_pairs(body: &Brep, picked: &[EdgeId], corners: &[RimCorner]) -> Vec<EdgeId> {
    let mut joined: Vec<EdgeId> = Vec::new();
    let mut next: Vec<EdgeId> = corners.iter().flat_map(|c| c.pair).collect();
    while let Some(e) = next.pop() {
        if joined.contains(&e) {
            continue;
        }
        joined.push(e);
        let ends = body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
        for v in ends {
            if corners.iter().any(|c| c.corner.vertex == v) {
                continue;
            }
            if let Some(x) = body.vertex(v) {
                next.extend(
                    x.edges()
                        .map(scx_brep::Edge::id)
                        .filter(|o| picked.contains(o)),
                );
            }
        }
    }
    joined
}

/// The edges that carry a wall edge on to the rails' crossing after the first pass, on its
/// body `at` (the pin's `wall_mitre` since #36890): the mitre of the rounds of the edges `rim`
/// (faces of `made`) from the wall edge's end `top`; or, where one of them reaches farther
/// along the wall edge than the other, the edge where it cuts the other's wall and then the
/// mitre. That round is tangent to its own wall along its rail, and the other round to the wall
/// cut, so the three run on into each other without a corner. `pieces` are what is left of the
/// wall edge, `planes` of the rim's plane. Empty where there is no such mitre, or more than one.
pub(crate) fn run_on(
    at: &Brep,
    made: &[MadeFace],
    rim: [EdgeId; 2],
    pieces: &[EdgeId],
    top: VertexId,
    planes: &[FaceId],
) -> Vec<EdgeId> {
    if let Some(mitre) = super::curved_rim::wall_mitre(at, made, rim, top, planes) {
        return vec![mitre];
    }
    let of_rim = |f: FaceId| {
        made.iter()
            .any(|m| m.face() == f && rim.contains(&m.edge()))
    };
    let Some(end) = at.vertex(top) else {
        return Vec::new();
    };
    let around: Vec<EdgeId> = end.edges().map(scx_brep::Edge::id).collect();
    let back = around
        .iter()
        .find(|e| pieces.contains(e))
        .and_then(|&own| crate::runout::leaving(at, own, top));
    let Some(back) = back else {
        return Vec::new();
    };
    // of the edges the farther round makes with the two walls here, its rail turns off along
    // its wall and the cut runs straight on
    let cut = around
        .iter()
        .filter(|e| !pieces.contains(e))
        .filter(|&&e| {
            matches!(crate::on_edge::faces_of(at, e).as_slice(),
                &[f, g] if of_rim(f) != of_rim(g))
        })
        .filter_map(|&e| Some((e, crate::runout::leaving(at, e, top)?.dot(back))))
        .min_by(|x, y| x.1.total_cmp(&y.1).then(x.0.cmp(&y.0)));
    let mitre = cut.and_then(|(cut, _)| {
        let [u, w] = at.edge(cut)?.ends();
        let far = if u == top { w } else { u };
        super::curved_rim::wall_mitre(at, made, rim, far, planes).map(|mitre| vec![cut, mitre])
    });
    mitre.unwrap_or_default()
}
