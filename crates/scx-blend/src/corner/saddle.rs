// Written for solidcorex. Apache-2.0.
//! The saddle passes (row `PF2160`; the pin's #26824 and its two follow-ups,
//! `blend::blend_corner::mixed_saddle::mixed_saddle_plan`): which corners of three plane
//! rounds are built in two passes, the corner's odd round first and the other two, with the
//! tangent arc the first pass leaves between them, second.
//!
//! **The corners.** A vertex of exactly three edges, all asked, each a circle round of one
//! radius along a line between two planes. Two of them (the pair) share the plane `A` and
//! one radius `r`; the third (`odd`, radius `R`) lies between the pair's other faces and stands
//! square to `A`, or leans on it where `R > r` in one convexity. `2 theta` is the angle between
//! the pair's edges at the vertex.
//!
//! - **Both convexities**: the odd round bends the other way from the pair. Rounding `odd`
//!   first leaves on `A` an arc of radius `R` tangent to both pair edges; rounding the pair
//!   and that arc at `r` rolls the ball around `odd`'s cylinder: the ring saddle torus of major
//!   radius `R + r` and minor `r`. Taken only at or past the fold, `R >= R_fold = r sin(theta)
//!   / (1 - sin(theta))` (less a part in 10^6, the pin's margin): below it the one pass already
//!   builds that torus inside `A` (BL11 and BL32's passes, or the concave N x N corner, row
//!   `PF1712`).
//! - **One convexity, unequal radii** (`R != r`): rounding `odd` first leaves the arc of
//!   radius `R` on `A`; rounding the pair and the arc at `r` builds the torus of major radius
//!   `R - r` and minor `r` where `R > r`, or the tight corner (row `PF102`, [`crate::tight`])
//!   where `R < r`. Where `R > r` the odd edge may lean (row `PF4949`, the pin's #31628: the
//!   upright edge between two drafted walls of a pocket): its cylinder meets `A` in an arc of
//!   an ellipse, still tangent to both pair edges, and the second pass rolls `r` round that
//!   foot as along any other edge, in place of the torus. A leaning odd edge with `R < r`
//!   goes second, beside nets too ([`super::leaning_rim`]). Three distinct radii stay the setback; three equal ones the ball, except
//!   (row `PF5591`, the pin's #34256 `overflowing_equal_odd_slot`) a convex corner whose one
//!   edge square to the other two is no longer than the radius and ends on a cliff (its far
//!   vertex meets other edges, none concave): that edge goes first and the second pass rolls
//!   the ball of the same radius round its arc, so the sphere is clipped at the cliff (a
//!   plate's corner rounded at or past its thickness).
//!
//! **Room** (the pin's): each pair edge must run on past the odd round's setback `R cot(theta)`
//! by ten of the body's approximation tolerances, summed over every saddle corner on it; each
//! odd edge past the pair radii of its saddle corners, so the second pass does not take the
//! first pass's round whole (a plate rounded all round, `r_top + r_bot > H`), except an odd
//! edge of one overflowing corner (above), whose round the second pass takes whole, and one used up
//! exactly (below). An odd edge's
//! other end must be a saddle corner of the same edge or carry no other asked edge, and no odd
//! edge may be a pair edge elsewhere; but at a corner of one convexity and unequal radii the odd
//! edge may end on any other asked edges (row `PF10347`, below). Where one end is a saddle corner of one convexity, or a
//! mixed one past the fold, the other may be a mixed corner below the fold or under a curved face (row `PF7198`; the
//! pin leaves the first to its setback, which is not the torus): the passes roll the ball round
//! the odd round there at any `R`, and only the one pass has a fold. A corner that fails any of
//! these is not a saddle corner and keeps its route.
//!
//! **An odd edge used up exactly** (row `PF14138`): a plate's upright rounded `R` and the top edges
//! that meet there rounded by the plate's thickness, or top and bottom edges by half of it. Read as
//! past the thickness, the pair ran straight on and was cut off by the odd round, without the turn
//! between them, and nothing said so. It is the limit of the corner below it ([`left_of`]): where the
//! pair's rounds leave less than the resolution of a square odd edge, over it or under, the passes are
//! taken at the radius that leaves nothing, and the turn ends on the far face. That holds below the
//! fold of a mixed corner too, as the one pass has no wall there to end its turn on. Up to the ten
//! tolerances above, the second pass builds on the strip that is left. Two are refused, naming a
//! size that builds: a strip of one resolution to [`crate::insert::vertex_reach`], which may not go
//! and which no pass builds, and an odd round of one convexity that is tighter than the pair's, as
//! its patch ([`crate::tight`]) has no wall to end on. So is a reach that the coordinates' rounding
//! leaves on either side of one resolution. Past the thickness by a resolution or more, the rounding
//! taken off, the corner is dropped as before. Not covered: an odd edge that leans (scx#4966), and a
//! plate turned out of the axes and metres off, which is refused at some angles (scx#4967).
//!
//! **Nets** (rows `PF7351`, `PF7566`, `PF7638`). A corner of one convexity and unequal radii is
//! taken beside nets too, flat or curved, with geometry promotion on or off: no net is read as
//! a plane, or asked how near one it is, on its face or off it (an edge's curve is asked whether it is a
//! line before its faces are looked at, which qualifies no net). The ball rolled round the odd round needs neither:
//! that round is tangent to both walls, so it leaves on the shared face, whatever its shape, a
//! curve tangent to both pair edges. The directions here are the edges' own at the vertex. They
//! say which corner this is and whether it may have room; the room and the arc are read off the
//! body the first pass built (`crate::insert`). The setback fill in its place is another solid (a cube's
//! corner of 2, 2 and 3 mm, with a top bowed 1.5e-5 mm, was filled 10 mm3 off).
//!
//! Where the odd round is the smaller, the pair goes first beside nets and the odd edge second
//! ([`larger_first`]): the pair's rounds cross in a crease that leaves along the odd edge and closes
//! where their rails cross on the shared face, and the small ball rolls on along it to that point.
//! That is the solid the tight corner's closed form states between planes ([`crate::tight`]). Where the
//! corners of one blend ask an edge both first and second, it is refused by name. The equal corner
//! at a cliff is taken between stored planes only.
//!
//! **Beside another corner** (row `PF8191`). The corner of both convexities is taken for itself
//! between stored planes and square alone. Under a curved shared face, one stored as a net or one that
//! leans on the odd edge, or with a seam ending at its vertex, it is taken as a corner below the fold
//! is: with another saddle corner on its odd edge, whose setback fill is not the torus. Its pair's
//! ball rolls round the odd round there in either order of the passes, so this chooses no other solid
//! at the corner itself. Its room and arc are read off the body the first pass built. Where the odd
//! edge's whole group of rounds can go first ([`rolled`]), it does, and the other corner is found
//! again in the pass that holds the group ([`Saddle::held`]).
//!
//! **Rounds that hang together** (row `PF10347`). Where the odd edge of a corner of one convexity
//! and unequal radii ends on other asked edges, at the corner of three equal radii say, their
//! rounds close on the odd one there and go in its pass (`super::hang`). The setback fill took
//! another solid without a word: a prism's 70 degree upright rounded 1.5 between a top rim of 3
//! and a bottom rim of 1.5 lost 23.63 mm3 for 19.40. Where they reach the pair of another
//! saddle corner, that corner's odd edge goes first and this one is found again in the second
//! pass; where every odd edge waits so for another, the blend is refused by name. Where they
//! reach a round of the other bend the corner keeps the setback fill, still another solid.
//!
//! Decided from the plan and the body before anything is built. Work: one pass over the plan's
//! corners, three directions and two lengths each. Where rounds hang together, each asked edge and
//! the edges at its vertices once more, charged and polled, and again after odd edges are left to
//! the setback fill for rounds of both bends.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::hang::{Group, Kind, Picks, ends};
use super::{away, ball_round, plane_round, same_radius, size_of};
use crate::insert::RollRefusedWhy;
use crate::plan::{Bend, Plan};
use crate::{BlendAsk, CornerEvent, CornerKind, InsertError, SetbackWhy, Size};

/// How near square (a cosine) to both pair edges the odd edge stands square to `A` (the pin's
/// `1e-6`): the first pass's cylinder then meets `A` on an exact circle square to the odd edge.
pub(super) const SQUARE: f64 = 1e-6;

/// The least sine and cosine of the half wedge taken (the pin's `1e-4`).
const HALF_WEDGE: f64 = 1e-4;

/// How many times nearer square than the ring torus's own test the stored planes stand where
/// the one pass is taken for it ([`one_pass_rolls`]).
const RING_MARGIN: f64 = 4.0;

/// The pin's margin below the fold radius (`1 - 1e-6`).
const FOLD_MARGIN: f64 = 1e-6;

/// The room each pass leaves, in approximation tolerances (the pin's `10 * tol`).
pub(crate) const ROOM: f64 = 10.0;

/// One saddle corner (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SaddleCorner {
    /// The corner's vertex.
    pub(crate) vertex: VertexId,
    /// The odd round's edge, built in the first pass.
    pub(crate) odd: EdgeId,
    /// The pair's edges, built with the first pass's arc in the second.
    pub(crate) pair: [EdgeId; 2],
    /// Each pair edge run on through the vertices where only a seam parts its smooth curve
    /// ([`pair_run`], row `PF6274`), itself first: what the first pass leaves of the run is the
    /// pair's piece. A pair edge alone where no seam parts it.
    pub(crate) runs: [Vec<EdgeId>; 2],
    /// The pair's radius `r`.
    pub(crate) radius: f64,
    /// What the first pass leaves at the corner for the second to round with the pair.
    pub(crate) along: Along,
    /// Whether [`saddle`] takes the corner with a net among its walls: what the first pass
    /// leaves there is then read off its body. `false` in the other passes.
    pub(crate) nets: bool,
    /// Whether it is a corner of both bends that [`saddle`] takes for the other corner of its odd
    /// edge alone, under a curved or leaning shared face (row `PF8191`, module docs).
    pub(crate) beside: bool,
}

/// What a first pass leaves at a corner for the second pass to round with the corner's
/// remaining edges (the pin's `Along`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Along {
    /// The tangent arc the odd round leaves on the pair's shared face.
    Arc,
    /// The mitre of two rounds of the rim of `plane` over a wall edge, which is both edges of
    /// the corner's pair (row `PF6517`, [`super::curved_rim`]).
    Mitre {
        /// The rim's plane face, on the body asked.
        plane: FaceId,
        /// The two edges of the rim at the corner, whose rounds the mitre is between.
        rim: [EdgeId; 2],
    },
}

/// The saddle passes of a blend (module docs): the odd edges, first, and their corners.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Saddle {
    /// The odd edges, built in the first pass, in the order the corners were found.
    pub(crate) first: Vec<EdgeId>,
    /// Every saddle corner.
    pub(crate) corners: Vec<SaddleCorner>,
    /// Whether the corners are [`rolled`]'s, whose room is read off the first pass's body, or
    /// [`saddle`]'s, whose room is proved before it.
    pub(crate) rolled: bool,
    /// What the traces the choice was read off owe, for the result to record: the passes trace
    /// again, so their faces' own marks do not speak of the choice (row `PF7282`).
    pub(crate) owed: Vec<Owed>,
    /// A corner of a concave odd edge not known to be rolled, and why (row `PF7282`): nothing is
    /// built. The odd rounds are asked alone first, whose own refusal names a size that fits;
    /// where they build, this is the refusal.
    pub(crate) doubt: Option<(VertexId, RollRefusedWhy)>,
    /// Whether the second pass is the blend its asks alone are on the first pass's body, with
    /// all such a blend does where its one pass is refused (rows `PF8759`, `PF8825`: rounds
    /// whose bands cross past their ends go in turns, a round too large names the size that
    /// fits). Else it is one pass.
    pub(crate) in_turn: bool,
    /// The corners whose wall edge the first pass uses up (row `PF10876`).
    pub(crate) used_up: Vec<super::used_up_edge::UsedUp>,
    /// Where the pair's rounds use up an odd edge exactly (row `PF14138`, module docs): each radius
    /// asked, in mm, and the one it is built at, less than a resolution from it.
    pub(crate) limits: Vec<[f64; 2]>,
}

impl Saddle {
    /// `ask` at the radius it is built at ([`Saddle::limits`]).
    pub(crate) fn sized(&self, ask: &BlendAsk) -> Size {
        if let (Size::Radius(r), Section::Circle) = (&ask.size, ask.section)
            && let Some([_, to]) = self.limits.iter().find(|l| same_radius(l[0], r.mm()))
        {
            return Size::Radius(Length::from_mm(*to));
        }
        ask.size.clone()
    }

    /// The vertices [`rolled`] leaves to these passes: every corner but those of an odd edge
    /// taken with a corner of both bends under a curved or leaning face ([`SaddleCorner::beside`]).
    /// Where that edge's whole group of rounds can go first it does, and the edge's other corner
    /// is found again in the pass that holds the group (row `PF8191`).
    pub(crate) fn held(&self) -> Vec<VertexId> {
        let free = |c: &SaddleCorner| self.corners.iter().any(|x| x.beside && x.odd == c.odd);
        let held = self.corners.iter().filter(|c| !free(c));
        held.map(|c| c.vertex).collect()
    }
}

/// A corner of one round and two of one radius that bend the other way, read for [`rolled`].
struct RolledCorner {
    corner: SaddleCorner,
    /// Whether the one pass builds something else than the rolled ball here.
    needs: bool,
    /// Of a corner whose odd edge is concave ([`run_ends`]): where the odd round leaves each
    /// pair run, or why that is not known. `None` where it is convex.
    ends: Option<Result<[RunEnd; 2], RollRefusedWhy>>,
}

/// Where an odd round leaves a pair run: the crossing of its rail with an edge of the run, as
/// the plan's trace holds it ([`crate::Leave`]).
#[derive(Debug, Clone, Copy)]
struct RunEnd {
    /// The edge of the run crossed, and its curve's parameter there.
    edge: EdgeId,
    at: f64,
    /// The rail's point there.
    point: Point3,
    /// How far the crossing may stand from the edge's point at `at`.
    within: f64,
}

/// What [`rolled`] reads of one corner of the plan.
enum Read {
    /// Not one round between two of one radius that bend the other way: it keeps its own route.
    Other,
    /// Such a corner.
    Corner(Box<RolledCorner>),
    /// Such a corner, which cannot be rolled; whether the one pass builds something else there.
    Refused(RollRefusedWhy, bool),
}

/// The odd rounds first where a round ends on a chain of two that bend the other way (rows
/// `PF6218` and `PF6158`): a corner of three asked edges, each a ball's circular round, one of
/// one bend (`odd`) and two of the other of one radius (the pair; the odd radius may differ),
/// its other edges at the vertex only seams (both sides one face), each side of the odd edge
/// holding one pair edge, the pair sharing one face (the floor).
/// Either bend may be the odd one: the body and its complement round alike, a convex round of
/// the one the concave round of the other. A post on a sphere has the convex edge odd (row
/// `PF6218`), a torus cut by a box the concave one (row `PF6158`: the box's upright edge filled
/// first, then the ball inside the torus rolls along the cut curves and round the upright
/// round's cylinder, its contact there no curve of constant height).
/// The odd round runs between the sides, so once it is built the floor meets it along an
/// arc tangent to both pair edges' pieces, and the pair's ball rolls on along that arc round
/// the odd round: every edge rounded at its asked radius, on a sphere under a box the closing of
/// the opened body
/// (a box's edges rounded, then its junction with a sphere, at any turn of the sphere's seam).
/// The pin's concave N x N patch there (`SmFilletCorner::Create`'s `ConcaveNByN`) is no round
/// of the asked radius on a sphere and leaves the corner a sharp notch where a seam runs
/// through it (bug:pin-sphere-box-mixed-corner-not-rolled).
///
/// **Which corners** (row `PF6656`), the convex edge odd. Each corner decides for itself. The one pass's patch is the
/// ball's own sweep only where it is written as the ring torus ([`one_pass_rolls`]: three
/// planes, the odd edge square to the floor, below the fold); everywhere else it is a
/// patch fitted between the rounds, tangent to them and of another radius inside, also on a flat
/// floor stored as a net. So a corner needs the two passes unless the one pass is known to give
/// the same solid; the floor's kind is not asked, and nothing is recognized as a plane that is
/// not stored as one. A corner of the pair's radii unequal has no ball of one radius and keeps
/// its patch beside the rolled ones.
///
/// **What goes first**: every run of asked edges of one bend joined at their vertices
/// ([`groups`]) that holds the odd edge of a corner that needs it, whole (a post's uprights with
/// its top edges, whose corners close in one pass), and the runs of that bend with no mixed
/// corner. A run that also ends on a corner of another kind, or holds a rolled corner's pair
/// edge (a corner whose odd edge bends the other way), can go neither first nor second: refused
/// ([`RollRefusedWhy::Shared`]). A corner the one pass would build right is rolled with its
/// run.
///
/// Room is not foretold: each pair edge must keep ten tolerances after the first pass, read off
/// the body it built (`crate::insert`'s `room_left`), and a corner without it is refused there
/// ([`RollRefusedWhy::NoRoom`]). The one pass is never taken in its stead, so nothing here
/// chooses between two solids, and a face and its NURBS image answer alike (row `PF6609`).
///
/// A pair edge is read with the edges it runs on into through vertices where only a seam
/// parts its smooth curve ([`pair_run`]: never across a turn or the plan's chain break; row
/// `PF6274`: the sphere's seam ending on the junction a hair off the seam corner's turn leaves
/// a short link inside the setback, which is no feature of the solid), its span to the run's
/// far end; the second pass rounds what the first left of the whole run.
///
/// **A concave odd edge** (rows `PF6158`, `PF7279`, `PF7525`) needs the two passes where a convex
/// one does, whatever its floor: elsewhere than on the ring torus its one-pass patch is another
/// solid, up to 0.13 mm3 out a corner on a block of 10 with a clean check. Its group goes first
/// where it can: where no other corner takes one of its rounds in the one pass, and no saddle pass
/// does. Where it cannot, its corners keep the route
/// they had, whatever the plan's other groups do. Where it goes first, each rail of the odd round
/// must leave its side over the pair run beside it ([`run_ends`]), with room left on every run
/// ([`run_left`]) and an arc between; where that is not established, the blend is refused, for
/// the one pass is no ball's round there (row `PF7282`).
///
/// `held` are the vertices the saddle passes ([`saddle`]) take: they need nothing here. `None`
/// where no corner needs the two passes. Work: topology, three directions a corner; for a concave
/// odd edge that goes first eight chords an edge of its pair runs.
///
/// # Errors
///
/// [`InsertError::RollRefused`] where a corner needs the two passes and cannot take them;
/// [`InsertError::Full`] as [`pair_run`].
pub(crate) fn rolled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    held: &[VertexId],
) -> Result<Option<Saddle>, InsertError> {
    let mut found: Vec<RolledCorner> = Vec::new();
    // the asked edges ending on a corner that is not rolled, and the refusals of corners the
    // one pass builds right
    let mut elsewhere: Vec<EdgeId> = Vec::new();
    let mut refused: Vec<(VertexId, RollRefusedWhy, Vec<EdgeId>)> = Vec::new();
    for c in plan.corners() {
        if !matches!(
            c.kind(),
            CornerKind::Mixed | CornerKind::Meet { bend: None }
        ) {
            continue;
        }
        let v = c.vertex();
        let read = rolled_corner(body, plan, asks, opts, c, held.contains(&v))?;
        match read {
            Read::Other => elsewhere.extend(c.blended()),
            Read::Corner(corner) => found.push(*corner),
            Read::Refused(why, true) => {
                return Err(InsertError::RollRefused { vertex: v, why });
            }
            // right in one pass, but not to be rolled with its group
            Read::Refused(why, false) => refused.push((v, why, c.blended().to_vec())),
        }
    }
    // a concave odd edge's corner is rolled where its whole group can go first; else every corner
    // of that group keeps the route it had
    let concave = groups(body, plan, Bend::Concave);
    let at_held = |e: &EdgeId| {
        body.edge(*e)
            .is_some_and(|x| x.ends().iter().any(|v| held.contains(v)))
    };
    // a corner left out leaves its edges to the one pass, which may hold another group back
    while let Some(i) = found.iter().position(|c| {
        c.ends.is_some()
            && concave
                .iter()
                .find(|g| g.contains(&c.corner.odd))
                .is_none_or(|group| {
                    elsewhere
                        .iter()
                        .chain(found.iter().flat_map(|c| &c.corner.pair))
                        .chain(refused.iter().flat_map(|(_, _, es)| es))
                        .any(|e| group.contains(e))
                        || group.iter().any(at_held)
                })
    }) {
        let c = found.remove(i);
        elsewhere.push(c.corner.odd);
        elsewhere.extend(c.corner.pair);
    }
    // the bends of the rounds that go first: both only where corners of either kind need it
    let firsts: Vec<Bend> = [Bend::Convex, Bend::Concave]
        .into_iter()
        .filter(|&bend| {
            found
                .iter()
                .any(|c| c.needs && super::bend_of(plan, c.corner.odd) == Some(bend))
        })
        .collect();
    if firsts.is_empty() {
        return Ok(None);
    }
    let mut first: Vec<EdgeId> = Vec::new();
    for group in firsts.into_iter().flat_map(|bend| groups(body, plan, bend)) {
        let on = |c: &RolledCorner| group.contains(&c.corner.odd);
        // a corner that takes these rounds in one pass with others, or after its own odd one
        let other = elsewhere
            .iter()
            .chain(found.iter().flat_map(|c| &c.corner.pair))
            .any(|e| group.contains(e));
        if let Some(needs) = found.iter().find(|c| c.needs && on(c)) {
            if other {
                return Err(InsertError::RollRefused {
                    vertex: needs.corner.vertex,
                    why: RollRefusedWhy::Shared,
                });
            }
            if let Some(&(vertex, why, _)) = refused
                .iter()
                .find(|(_, _, es)| es.iter().any(|e| group.contains(e)))
            {
                return Err(InsertError::RollRefused { vertex, why });
            }
        } else if other
            || found.iter().any(on)
            || refused
                .iter()
                .any(|(_, _, es)| es.iter().any(|e| group.contains(e)))
        {
            continue;
        }
        first.extend(group);
    }
    found.retain(|c| first.contains(&c.corner.odd));
    // of the concave odd edges that go first, the first corner not known to be rolled
    let room = ROOM * body.resolution().approx().mm();
    let doubt = found.iter().find_map(|c| {
        let why = match c.ends.as_ref()? {
            Err(why) => *why,
            Ok(_) if (0..2).any(|j| run_left(body, &found, c, j) <= room) => RollRefusedWhy::NoRoom,
            Ok(_) => return None,
        };
        Some((c.corner.vertex, why))
    });
    let mut owed: Vec<Owed> = Vec::new();
    for c in found.iter().filter(|c| c.ends.is_some()) {
        let Some((run, leaves)) = crate::runout::run_at(plan, c.corner.odd, c.corner.vertex) else {
            continue;
        };
        let marks = [run.sampled(), run.exits(), run.exit_past_end(), run.rim()];
        for o in marks
            .into_iter()
            .chain(leaves.iter().map(crate::Leave::owed))
            .flatten()
        {
            if !owed.contains(&o) {
                owed.push(o);
            }
        }
    }
    Ok(Some(Saddle {
        first,
        doubt,
        owed,
        corners: found.into_iter().map(|c| c.corner).collect(),
        rolled: true,
        in_turn: false,
        used_up: Vec::new(),
        limits: Vec::new(),
    }))
}

/// The odd edge, the pair and the pair's radius of a corner of three asked edges, each a ball's
/// circular round, one of one bend and two of the other of one radius, the pair sharing one face
/// and each holding one side of the odd edge, its other edges at the vertex only seams
/// ([`rolled`]); `None` where `c` is not one.
fn mixed_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::Corner,
) -> Option<(EdgeId, [EdgeId; 2], f64)> {
    let seam = |e: EdgeId| {
        body.edge(e).is_some_and(|edge| {
            let mut faces = edge.fins().map(|f| f.face);
            matches!((faces.next(), faces.next(), faces.next()), (Some(a), Some(b), None) if a == b)
        })
    };
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let blended = c.blended();
    let of = |bend: Bend| -> Vec<EdgeId> {
        blended
            .iter()
            .copied()
            .filter(|&e| super::bend_of(plan, e) == Some(bend))
            .collect()
    };
    let (convex, concave) = (of(Bend::Convex), of(Bend::Concave));
    let ((&[odd], &[a, b]) | (&[a, b], &[odd])) = (convex.as_slice(), concave.as_slice()) else {
        return None;
    };
    if blended.len() != 3
        || !c.others().iter().all(|&e| seam(e))
        || !blended.iter().all(|&e| ball_round(plan, asks, e))
    {
        return None;
    }
    let size = |e: EdgeId| size_of(plan, asks, e).map(Length::mm);
    let (Some(_), Some(r), Some(r_b)) = (size(odd), size(a), size(b)) else {
        return None;
    };
    // one radius along the pair, so the second pass rolls one ball along the arc
    if !same_radius(r, r_b) {
        return None;
    }
    let (fa, fb, fo) = (faces_of(a), faces_of(b), faces_of(odd));
    let mut floors = fa.iter().filter(|f| fb.contains(f) && !fo.contains(f));
    let (Some(_), None) = (floors.next(), floors.next()) else {
        return None;
    };
    // each pair edge's side of the odd edge
    let side = |fs: &[FaceId]| -> Option<FaceId> {
        let mut on = fs.iter().copied().filter(|f| fo.contains(f));
        let first = on.next()?;
        on.next().is_none().then_some(first)
    };
    let (Some(sa), Some(sb)) = (side(&fa), side(&fb)) else {
        return None;
    };
    if sa == sb {
        return None;
    }
    Some((odd, [a, b], r))
}

/// Corner `c` as [`rolled`] reads it; `held` where the saddle passes take it.
#[allow(clippy::too_many_arguments)]
fn rolled_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    c: &crate::Corner,
    held: bool,
) -> Result<Read, InsertError> {
    let v = c.vertex();
    if opts.corner_style(v) == crate::CornerChoice::Setback {
        return Ok(Read::Other);
    }
    let Some((odd, [a, b], r)) = mixed_corner(body, plan, asks, c) else {
        return Ok(Read::Other);
    };
    let convex_odd = super::bend_of(plan, odd) == Some(Bend::Convex);
    let needs = !held && !ring_corner(body, plan, asks, c, odd, [a, b]);
    // each pair edge run on through the vertices where only a seam parts it, to the
    // run's far end (row PF6274)
    let (Some(run_a), Some(run_b)) = (
        pair_run(body, plan, asks, v, a, r)?,
        pair_run(body, plan, asks, v, b, r)?,
    ) else {
        return Ok(if convex_odd {
            Read::Refused(RollRefusedWhy::Closed, needs)
        } else {
            Read::Other
        });
    };
    let ends = if convex_odd {
        None
    } else {
        // its rails' crossings with the pair runs, as the plan traced them
        let end = crate::runout::end_at(body, odd, v);
        let leaves = crate::runout::run_at(plan, odd, v).map_or(&[][..], |(_, l)| l);
        Some(run_ends(body, leaves, end, [&run_a, &run_b]))
    };
    Ok(Read::Corner(Box::new(RolledCorner {
        corner: SaddleCorner {
            vertex: v,
            odd,
            pair: [a, b],
            runs: [run_a, run_b],
            radius: r,
            along: Along::Arc,
            nets: false,
            beside: false,
        },
        needs,
        ends,
    })))
}

/// Where the rails of an odd round whose crossings are `leaves` leave the pair `runs` at its end
/// `end` (rows `PF6158`, a torus cut by a box, and `PF7282`).
///
/// It is a test on offsets, not on the wedge of the sides: each rail of the odd round as the
/// plan traced it must leave its side over an edge of the pair run there, found as a crossing
/// ([`crate::Leave`], its own bound at that station; the fit's error elsewhere on the run counts
/// for nothing), and the two crossings must stand more than ten tolerances apart, bounds taken
/// off, for the arc between them on the floor. How much of each run is left is [`run_left`]'s.
/// It reads the crossings alone, so nothing the trace holds between the round's ends can change
/// it. No side is asked to be a plane and the edge is not asked to be a line, so nothing is
/// recognized (row `PF6194`) and a face and its NURBS image are one answer.
///
/// # Errors
///
/// Why the corner is not known to be rolled: a rail that ends elsewhere, on another trim or
/// inside its side, or no such arc ([`RollRefusedWhy::NoArc`]).
fn run_ends(
    body: &Brep,
    leaves: &[crate::Leave],
    end: Option<usize>,
    runs: [&[EdgeId]; 2],
) -> Result<[RunEnd; 2], RollRefusedWhy> {
    // the one rail that leaves over the run; a contact is no crossing
    let over = |run: &[EdgeId]| -> Option<(usize, RunEnd)> {
        let mut on = leaves
            .iter()
            .filter(|l| Some(l.end()) == end && run.contains(&l.edge()) && l.contact().is_none());
        let (Some(l), None) = (on.next(), on.next()) else {
            return None;
        };
        let accuracy = crate::chain::accuracy(body, body.edge(l.edge())?);
        Some((
            l.rail(),
            RunEnd {
                edge: l.edge(),
                at: l.at(),
                point: l.point(),
                within: l.bound() + l.gap() + accuracy,
            },
        ))
    };
    let [Some((i, a)), Some((j, b))] = runs.map(over) else {
        return Err(RollRefusedWhy::NoArc);
    };
    let apart = (a.point - b.point).length() - a.within - b.within;
    if i != j && apart > ROOM * body.resolution().approx().mm() {
        Ok([a, b])
    } else {
        Err(RollRefusedWhy::NoArc)
    }
}

/// A length pair run `j` of the corner `c` is established to keep between where `c`'s odd
/// round leaves it and its far end, or where the odd round of another corner of `found` leaves
/// the same run: chords along the run itself, however it turns, less how far each end and each
/// edge may stand off. `0` where the two rounds take it all.
fn run_left(body: &Brep, found: &[RolledCorner], c: &RolledCorner, j: usize) -> f64 {
    let (Some(run), Some(Ok(ends))) = (c.corner.runs.get(j), &c.ends) else {
        return 0.0;
    };
    let Some(from) = ends.get(j) else {
        return 0.0;
    };
    let place = |e: EdgeId| run.iter().position(|&x| x == e);
    let others: Vec<(usize, &RunEnd)> = found
        .iter()
        .filter(|o| o.corner.vertex != c.corner.vertex)
        .filter_map(|o| o.ends.as_ref()?.as_ref().ok())
        .flatten()
        .filter_map(|end| Some((place(end.edge)?, end)))
        .collect();
    let Some(start) = place(from.edge) else {
        return 0.0;
    };
    // another round takes the run up to before this one leaves it
    if others.iter().any(|&(k, _)| k < start) {
        return 0.0;
    }
    let mut left = -from.within;
    let mut near = c.corner.vertex;
    for (i, &e) in run.iter().enumerate() {
        let Some((edge, scx_brep::EdgeShape::Curve { curve, interval })) =
            body.edge(e).map(|x| (x, x.shape()))
        else {
            return 0.0;
        };
        let [s, t] = edge.ends();
        let (mut lo, mut hi, sense) = if s == near {
            (interval.min(), interval.max(), 1.0)
        } else {
            (interval.max(), interval.min(), -1.0)
        };
        near = if s == near { t } else { s };
        if i < start {
            continue;
        }
        if i == start {
            lo = from.at;
        }
        let mut last = false;
        for (_, end) in others.iter().filter(|(k, _)| *k == i) {
            last = true;
            left -= end.within;
            if (end.at - hi) * sense < 0.0 {
                hi = end.at;
            }
        }
        if (hi - lo) * sense <= 0.0 {
            return 0.0;
        }
        left += chords(curve, [lo, hi]) - 2.0 * crate::chain::accuracy(body, edge);
        if last {
            break;
        }
    }
    left.max(0.0)
}

/// The length of eight chords of `curve` over `[lo, hi]`, in either order: no more than its own.
pub(crate) fn chords(curve: &scx_curve::Curve, [lo, hi]: [f64; 2]) -> f64 {
    let at = |i: u8| curve.point(lo + (hi - lo) * (f64::from(i) / 8.0));
    (0..8).map(|i| (at(i + 1) - at(i)).length()).sum()
}

/// Whether the one pass builds the ball's own sweep at the corner `c`, a convex round `odd` of radius
/// `R` between two concave ones of one radius `r`: the ring torus of
/// [`crate::mixed::concave_nxn`] (rows `PF2253`, `PF2308`). The two passes would give the same
/// solid. `false` where it is not certain, and the two passes are taken.
///
/// That builder makes the torus only where the odd round stands square to the floor within the
/// tolerance over the corner's size, its coordinates included (`ring_torus`), so this asks the
/// same of the stored planes, with [`RING_MARGIN`] to spare over the largest size the corner's
/// points can give:
///
/// - the edges are straight between stored planes, and the odd round's axis, both as its edge
///   runs and as its two sides cross (a shallow wedge turns a small lean of a side into a large
///   one of the axis), is the floor's normal;
/// - each pair edge lies along the floor and its side;
/// - the foot circle passes the vertex ([`ROOM`] tolerances), so the patch's side on the floor
///   is its arc: `R` below the fold `r sin(theta) / (1 - sin(theta))` (module docs);
/// - no rail leaves its face past the vertex, where the builder takes the pin's fill.
///
/// The builder is held to it: [`crate::insert`] asks this again for the corner it builds and
/// passes the answer on, and a ring that is not built there is refused at the vertex
/// ([`RollRefusedWhy::NoRing`]), with no other fill and no second try. Work: three directions,
/// three normals and one pass over the plan's overflows.
// perf: these corners keep the one pass, half the work of the two for the same solid
pub(crate) fn one_pass_rolls(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::Corner,
) -> bool {
    let of = |bend: Bend| -> Vec<EdgeId> {
        c.blended()
            .iter()
            .copied()
            .filter(|&e| super::bend_of(plan, e) == Some(bend))
            .collect()
    };
    let (convex, concave) = (of(Bend::Convex), of(Bend::Concave));
    let (&[odd], &[a, b]) = (convex.as_slice(), concave.as_slice()) else {
        return false;
    };
    ring_corner(body, plan, asks, c, odd, [a, b])
}

/// The tests of [`one_pass_rolls`] at the corner `c` of the round of `odd` between those of the pair
/// `[a, b]`, whichever of the two bends `odd` has: a convex round of the body is a concave one
/// of its complement, and the ring torus is the same.
fn ring_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::Corner,
    odd: EdgeId,
    [a, b]: [EdgeId; 2],
) -> bool {
    let v = c.vertex();
    if c.blended().len() != 3
        || !c.others().is_empty()
        || !c
            .blended()
            .iter()
            .all(|&e| ball_round(plan, asks, e) && plane_round(body, e))
        || !super::equal_sizes(plan, asks, &[a, b])
        || crate::overflow::leaves_past(body, plan, v)
    {
        return false;
    }
    let size = |e: EdgeId| size_of(plan, asks, e).map(Length::mm);
    let (Some(big_r), Some(r), Some(at)) = (size(odd), size(a), body.vertex(v)) else {
        return false;
    };
    let (Ok((d_o, sides)), Ok((d_a, fa)), Ok((d_b, fb))) =
        (away(body, odd, v), away(body, a, v), away(body, b, v))
    else {
        return false;
    };
    let normal = |f: FaceId| match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p.frame().z().as_vec()),
        _ => None,
    };
    let floor = fa.iter().find(|f| fb.contains(f) && !sides.contains(f));
    let (Some(n), Some(n0), Some(n1)) = (
        floor.and_then(|&f| normal(f)),
        normal(sides[0]),
        normal(sides[1]),
    ) else {
        return false;
    };
    let Some(axis) = n0.cross(n1).normalized() else {
        return false;
    };
    let sin_t = ((1.0 - d_a.dot(d_b).clamp(-1.0, 1.0)) / 2.0).sqrt();
    if sin_t < HALF_WEDGE {
        return false;
    }
    let tol = body.resolution().approx().mm();
    // the corner's points lie on the pair's sides and rails, no farther from the vertex than
    // the odd round's setback and the pair's radius
    let reach = big_r * (1.0 - sin_t * sin_t).max(0.0).sqrt() / sin_t + r;
    let p = at.point();
    // the builder's size: 1, the largest coordinate and two distances between the points
    let size = 1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()) + 5.0 * reach;
    let lean = tol / (RING_MARGIN * size);
    d_o.cross(n).length() <= lean
        && axis.as_vec().cross(n).length() <= lean
        && d_a.dot(n).abs() <= lean
        && d_b.dot(n).abs() <= lean
        && big_r > ROOM * tol
        && r * sin_t - big_r * (1.0 - sin_t) > (ROOM * tol * sin_t).max(FOLD_MARGIN * r * sin_t)
}

/// The asked edges of `plan` that bend `bend`, grouped by the vertices they share: each group's rounds
/// close on each other, so it is built in one pass.
fn groups(body: &Brep, plan: &Plan, bend: Bend) -> Vec<Vec<EdgeId>> {
    let mut groups: Vec<(Vec<EdgeId>, Vec<VertexId>)> = Vec::new();
    let edges = plan
        .chains()
        .iter()
        .filter(|c| c.bend() == bend)
        .flat_map(|c| c.chain().links().iter().flat_map(|l| l.pieces().iter()));
    for e in edges {
        let mut ends: Vec<VertexId> = body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
        let mut group = vec![e];
        // the groups this edge joins, in order, then itself
        let mut at = None;
        let mut i = 0;
        while i < groups.len() {
            if groups
                .get(i)
                .is_some_and(|(_, vs)| vs.iter().any(|v| ends.contains(v)))
            {
                let (mut es, vs) = groups.remove(i);
                es.append(&mut group);
                group = es;
                ends.extend(vs);
                at.get_or_insert(i);
            } else {
                i += 1;
            }
        }
        groups.insert(at.unwrap_or(groups.len()), (group, ends));
    }
    groups.into_iter().map(|(es, _)| es).collect()
}

/// Pair edge `first` of the corner at `v` run on from its far end through every vertex where
/// only a seam parts its smooth curve (row `PF6274`): the step the blend's own side chains take
/// ([`crate::chain::seam_continuation`]: a seam's vertex, or a bare vertex a turned seam left,
/// the next edge between the same two faces running on without a turn), into an edge the
/// plan holds in the same chain (never across the plan's chain break), asked as a ball's
/// circular round of the pair radius `r`. The run, `first` first; `None` where the run comes back to
/// `v` or onto itself (a closed curve: no far end).
///
/// # Errors
///
/// [`InsertError::Full`] where the run-on test fails inside on edges the plan already chained
/// by that test (scx's own defect).
fn pair_run(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    first: EdgeId,
    r: f64,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let chain_of = |e: EdgeId| {
        plan.chains()
            .iter()
            .position(|c| c.chain().links().iter().any(|l| l.covers(e)))
    };
    let mut run = vec![first];
    let (mut from, mut cur) = (v, first);
    loop {
        let Some(edge) = body.edge(cur) else {
            return Ok(None);
        };
        let [s, t] = edge.ends();
        let o = if s == from { t } else { s };
        if o == from || o == v {
            return Ok(None);
        }
        let next = crate::chain::seam_continuation(body, cur, o).map_err(|_| InsertError::Full)?;
        let on = next.filter(|&n| {
            !run.contains(&n)
                && chain_of(n).is_some()
                && chain_of(n) == chain_of(cur)
                && ball_round(plan, asks, n)
                && size_of(plan, asks, n).is_some_and(|x| same_radius(x.mm(), r))
        });
        match on {
            Some(n) => {
                run.push(n);
                (from, cur) = (o, n);
            }
            None => return Ok(Some(run)),
        }
    }
}

/// A corner read as a saddle before the room checks across corners.
struct Candidate {
    corner: SaddleCorner,
    /// How far the odd round reaches along each of the corner's pair edges from the vertex.
    setback: [f64; 2],
    /// An equal-radius convex corner whose ball reaches the odd edge's far cliff end (the
    /// pin's `overflows_odd`): the second pass takes the odd round whole on purpose.
    overflows: bool,
    /// A corner of one convexity and unequal radii: its odd edge may end on other asked edges, whose
    /// rounds then go with the odd one (`super::hang`, row `PF10347`).
    unlike: bool,
    /// A mixed corner that needs no passes of its own: below the fold, which the one pass builds
    /// too (row `PF7198`), or under a curved or leaning face, which [`rolled`] or the one pass's
    /// wrapped round takes (row `PF8191`). Taken only with another saddle corner on its odd edge.
    companion: bool,
    /// The odd round where its edge stands square to the pair's (row `PF14138`).
    upright: Option<Upright>,
}

/// An odd round whose edge stands square to its pair's.
#[derive(Debug, Clone, Copy)]
enum Upright {
    /// It bends as the pair does, at this radius.
    OneBend(f64),
    /// It bends the other way.
    BothBends,
}

/// What the pair's rounds leave of an odd edge (row `PF14138`, module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
enum LeftOf {
    /// More than a pass needs, or less than nothing: what is there is the room's to say.
    Roomy,
    Past,
    /// A strip that the second pass builds, though the one pass has no room for its patch.
    Narrow,
    /// A strip that stays and that no pass builds ([`crate::insert::vertex_reach`]), or so nearly one
    /// resolution, over the edge or under, that the coordinates' rounding hides which it is.
    Thin(f64),
    /// Nothing, to within the resolution: the rounds are built to reach this far in all.
    Nothing(f64),
}

/// What rounds that reach `reach` in all along the odd edge `e` leave of it. Each answer but
/// [`LeftOf::Thin`], which is refused, holds over all of the reading's rounding.
fn left_of(body: &Brep, e: EdgeId, reach: f64, tol: f64) -> LeftOf {
    let ends = || {
        let [s, t] = body.edge(e)?.ends();
        Some([body.vertex(s)?.point(), body.vertex(t)?.point()])
    };
    let Some([p, q]) = ends() else {
        return LeftOf::Past;
    };
    let len = (q - p).length();
    if len <= 0.0 {
        return LeftOf::Past;
    }
    // A coordinate's own rounding moves the length by as much of it as the edge runs along that
    // axis: nothing where both ends have it alike, however far off the body stands along it.
    let along: f64 = [(p.x, q.x), (p.y, q.y), (p.z, q.z)]
        .iter()
        .map(|(a, b)| (b - a).abs() / len * a.abs().max(b.abs()))
        .sum();
    let rounding = gamma(8) * (along + len + reach);
    let left = len - reach;
    let zone = body.resolution().zone().mm();
    if left.abs() + rounding < zone {
        LeftOf::Nothing(len)
    } else if left + rounding <= -zone {
        LeftOf::Past
    } else if left <= crate::insert::vertex_reach(tol, rounding) {
        LeftOf::Thin(left)
    } else if left <= ROOM * tol {
        LeftOf::Narrow
    } else {
        LeftOf::Roomy
    }
}

/// The saddle passes of `asks` planned as `plan` on `body` (module docs); `None` where no
/// corner is one. A corner whose style is the setback's ([`crate::CornerChoice::Setback`],
/// row `PF5508`) is none: it is set back and filled in the one pass. One whose style is the
/// rolling ball's reaches here only where the ball rolls there, the suitcase
/// (`crate::insert`'s `corner_styles_checked` refuses the others first).
///
/// # Errors
///
/// A spent budget or a stop, or an edge at an overflowing corner's cliff whose convexity
/// cannot be read ([`crate::rollover::cusp::is_concave`]; the pin's `is_concave_edge`);
/// [`InsertError::MixedOrder`] where every odd edge hangs together with the pair of a corner that
/// needs it first (row `PF10347`); [`InsertError::TooLarge`] where the pair's rounds leave of an odd
/// edge what no pass builds (row `PF14138`).
pub(crate) fn saddle(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let mut candidates: Vec<Candidate> = Vec::new();
    for c in plan.corners() {
        if !matches!(c.kind(), CornerKind::Meet { .. } | CornerKind::Mixed)
            || opts.corner_style(c.vertex()) == crate::CornerChoice::Setback
        {
            continue;
        }
        let found = if c.others().is_empty() {
            let overflow =
                overflowing_odd(body, plan, asks, c.vertex(), c.blended(), tol, budget, stop)?;
            candidate(body, plan, asks, c.vertex(), c.blended(), tol, overflow)
        } else {
            None
        };
        let found = match found {
            Some(found) => found,
            None => match companion(body, plan, asks, c, tol)? {
                Some(found) => found,
                None => continue,
            },
        };
        if found.corner.nets {
            // a setback asked there by its distance is the corner asked for (row `PF7379`)
            if c.blended()
                .iter()
                .any(|&e| opts.asked(e, c.vertex()).is_some())
            {
                continue;
            }
        }
        candidates.push(found);
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    // what the pairs leave of each odd edge that stands square to them (row PF14138)
    let mut spent: BTreeMap<EdgeId, (f64, bool)> = BTreeMap::new();
    for c in &candidates {
        let (reach, square) = spent.entry(c.corner.odd).or_insert((0.0, true));
        *reach += c.corner.radius;
        *square &= c.upright.is_some();
    }
    let spent: BTreeMap<EdgeId, LeftOf> = spent
        .into_iter()
        .filter(|&(_, (_, square))| square)
        .map(|(e, (reach, _))| (e, left_of(body, e, reach, tol)))
        .collect();
    let left = |c: &Candidate| spent.get(&c.corner.odd).copied().unwrap_or(LeftOf::Past);
    // there the one pass has no wall left to end its turn on, below the fold either
    for c in candidates.iter_mut().filter(|c| !c.corner.nets) {
        c.companion &= matches!(left(c), LeftOf::Roomy | LeftOf::Past);
    }
    // a companion needs no passes of its own (rows PF7198, PF8191)
    let needed: BTreeSet<EdgeId> = candidates
        .iter()
        .filter(|c| !c.companion)
        .map(|c| c.corner.odd)
        .collect();
    candidates.retain(|c| needed.contains(&c.corner.odd));
    let picked: BTreeSet<EdgeId> = plan
        .chains()
        .iter()
        .flat_map(|c| c.chain().links().iter().flat_map(|l| l.pieces().iter()))
        .collect();
    // an odd edge's other end is a saddle corner of the same edge or has no other asked edge;
    // of unlike radii in one convexity it may end on any (row PF10347)
    let at: BTreeSet<(EdgeId, VertexId)> = candidates
        .iter()
        .map(|c| (c.corner.odd, c.corner.vertex))
        .collect();
    let odds: BTreeSet<EdgeId> = at.iter().map(|&(e, _)| e).collect();
    let (odd, mut hung): (BTreeSet<EdgeId>, BTreeSet<EdgeId>) = odds.into_iter().partition(|&e| {
        body.edge(e).is_some_and(|edge| {
            edge.ends().into_iter().all(|v| {
                at.contains(&(e, v))
                    || body.vertex(v).is_some_and(|x| {
                        x.edges().all(|o| o.id() == e || !picked.contains(&o.id()))
                    })
            })
        })
    });
    for c in candidates.iter().filter(|c| !c.unlike) {
        hung.remove(&c.corner.odd);
    }
    // nor a pair edge of another corner, whose pair is not itself first
    let crossed = |c: &Candidate| c.corner.pair.iter().any(|p| odd.contains(p));
    // an edge taken with a companion keeps both its corners or neither
    let odds_of = |which: &dyn Fn(&Candidate) -> bool| -> BTreeSet<EdgeId> {
        let on = candidates.iter().filter(|c| which(c));
        on.map(|c| c.corner.odd).collect()
    };
    let (companions, cut) = (odds_of(&|c| c.companion), odds_of(&crossed));
    let stays = |c: &Candidate| {
        let o = &c.corner.odd;
        (odd.contains(o) || hung.contains(o))
            && !crossed(c)
            && !(companions.contains(o) && cut.contains(o))
    };
    candidates.retain(stays);
    // room along each edge for every corner on it, summed
    let fits =
        |run: &[EdgeId], need: f64| length_of(body, run).is_some_and(|len| roomy(need, len, tol));
    // by odd edge the pair radii of its corners and their number, by pair edge the setbacks on it
    let mut reaches: BTreeMap<EdgeId, (f64, usize)> = BTreeMap::new();
    let mut backs: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for c in &candidates {
        let (reach, corners) = reaches.entry(c.corner.odd).or_default();
        *reach += c.corner.radius;
        *corners += 1;
        for (e, back) in c.corner.pair.into_iter().zip(c.setback) {
            *backs.entry(e).or_default() += back;
        }
    }
    let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
    // the corners of odd edges used up exactly, with the radius each is built at, and those that
    // leave a strip no pass builds: the odd edge, a pair edge and the radius that fits
    let mut at_limit: BTreeMap<VertexId, f64> = BTreeMap::new();
    let mut too_large: Vec<(EdgeId, EdgeId, f64)> = Vec::new();
    for c in &candidates {
        let o = c.corner.odd;
        let (reach, corners) = reaches.get(&o).copied().unwrap_or_default();
        let crowded = c.corner.runs.iter().any(|run| {
            let back: f64 = run.iter().filter_map(|e| backs.get(e)).sum();
            !fits(run, back)
        });
        // one overflowing corner on the odd edge: the second pass takes its round whole
        let single_overflow = c.overflows && corners == 1;
        if crowded {
            dropped.insert(o);
        } else if !single_overflow && !fits(&[o], reach) {
            // a corner's share of `len`: all of it for one, half for each of two equal ones
            let share = |len: f64| len * (c.corner.radius / reach);
            // the pair's ball turns about the odd round only where that is no tighter
            let turns = |r: f64| match c.upright {
                Some(Upright::OneBend(odd)) => odd > r - body.resolution().zone().mm(),
                Some(Upright::BothBends) => true,
                None => false,
            };
            let refused = match left(c) {
                LeftOf::Nothing(len) if turns(share(len)) => {
                    at_limit.insert(c.corner.vertex, share(len));
                    None
                }
                LeftOf::Narrow => None,
                LeftOf::Nothing(len) => Some(share(len) - reach_spare(tol, corners)),
                LeftOf::Thin(strip) => {
                    #[allow(clippy::cast_precision_loss)] // one corner or two
                    let each = strip / corners as f64;
                    Some(c.corner.radius + each - reach_spare(tol, corners))
                }
                LeftOf::Roomy | LeftOf::Past => {
                    dropped.insert(o);
                    None
                }
            };
            if let Some(fits) = refused {
                too_large.push((o, c.corner.pair[0], fits.max(0.0)));
            }
        }
    }
    if let Some(&(_, edge, fits)) = too_large.iter().find(|(o, ..)| !dropped.contains(o)) {
        return Err(InsertError::too_large(edge, fits));
    }
    candidates.retain(|c| !dropped.contains(&c.corner.odd));
    if candidates.is_empty() {
        return Ok(None);
    }
    // the odd edges, each hung one with the rounds that hang together with it; one that hangs
    // together with a corner's pair waits, and its corner is found again in the second pass (row
    // PF10347)
    // perf: the edges are read again after odd edges are given up below, at most once for each
    let mut groups: Vec<Group> = Vec::new();
    if candidates.iter().any(|c| hung.contains(&c.corner.odd)) {
        let picks = Picks::read(body, plan, budget, stop)?;
        loop {
            let (mut apart, mut waits) = (BTreeSet::new(), BTreeSet::new());
            for c in &candidates {
                stop.check()?;
                budget.charge(1)?;
                apart.insert(c.corner.vertex);
                waits.extend(c.corner.runs.iter().flatten().copied());
            }
            let from = candidates.iter().map(|c| c.corner.odd);
            let from = from.filter(|e| hung.contains(e));
            groups = picks.groups(body, from, &apart, &waits, budget, stop)?;
            // one whose rounds hang together with some of the other bend keeps its route: their
            // corner is built by passes of its own (`crate::mixed`), in another order (row
            // PF10414). Its corner is one of the others' then, so they are read again
            let mixed: BTreeSet<EdgeId> = groups
                .iter()
                .filter(|g| g.kind == Kind::BothBends)
                .flat_map(|g| g.edges.iter().copied())
                .filter(|e| hung.contains(e) && !waits.contains(e))
                .collect();
            if mixed.is_empty() {
                break;
            }
            candidates.retain(|c| !mixed.contains(&c.corner.odd));
        }
        if candidates.is_empty() {
            return Ok(None);
        }
    }
    let group_of: BTreeMap<EdgeId, &Group> = groups
        .iter()
        .filter_map(|g| g.edges.first().map(|&e| (e, g)))
        .collect();
    let mut first: Vec<EdgeId> = Vec::new();
    let mut leads: BTreeSet<EdgeId> = BTreeSet::new();
    for c in &candidates {
        let o = c.corner.odd;
        let with = match group_of.get(&o) {
            Some(g) if g.kind == Kind::Together => g.edges.as_slice(),
            // in the group of an odd edge before it, or one that waits
            _ if hung.contains(&o) => &[],
            _ => &[o],
        };
        first.extend(with.iter().filter(|&&e| leads.insert(e)));
    }
    if first.is_empty() {
        let vertex = candidates.first().map(|c| c.corner.vertex);
        return Err(
            vertex.map_or(InsertError::Full, |vertex| InsertError::MixedOrder {
                vertex,
            }),
        );
    }
    candidates.retain(|c| leads.contains(&c.corner.odd));
    // every other asked edge goes second: none left means one pass
    if !plan.chains().iter().any(|c| {
        c.chain()
            .links()
            .iter()
            .any(|l| l.pieces().iter().any(|e| !leads.contains(&e)))
    }) {
        return Ok(None);
    }
    let limits = if at_limit.is_empty() {
        Vec::new()
    } else {
        // each corner is read against the radii found before it, at most one a corner
        stop.check()?;
        let corners = candidates.len() as u64;
        budget.charge(corners.saturating_mul(corners))?;
        limits(&candidates, &at_limit, body.resolution().zone().mm())
    };
    Ok(Some(Saddle {
        first,
        corners: candidates.into_iter().map(|c| c.corner).collect(),
        limits,
        rolled: false,
        owed: Vec::new(),
        doubt: None,
        in_turn: false,
        used_up: Vec::new(),
    }))
}

/// How much less than what uses an odd edge up each of its `corners` leaves, for the size a refusal
/// names: twice the room a pass needs, shared among them.
#[allow(clippy::cast_precision_loss)] // one corner or two
fn reach_spare(tol: f64, corners: usize) -> f64 {
    2.0 * ROOM * tol / corners.max(1) as f64
}

/// Each pair radius of `candidates` whose odd edge is used up, and the one it is built at (`at`, by
/// corner): the least, where one pair stands beside odd edges that differ by less than the
/// resolution. An odd round as large as its pair's to within that is
/// built at the pair's radius.
fn limits(candidates: &[Candidate], at: &BTreeMap<VertexId, f64>, zone: f64) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    for c in candidates {
        let Some(&built) = at.get(&c.corner.vertex) else {
            continue;
        };
        let r = c.corner.radius;
        match out.iter_mut().find(|l| same_radius(l[0], r)) {
            Some(l) => l[1] = l[1].min(built),
            None => out.push([r, built]),
        }
    }
    let odd: Vec<[f64; 2]> = candidates
        .iter()
        .filter_map(|c| {
            let Some(Upright::OneBend(odd)) = c.upright else {
                return None;
            };
            let [_, built] = *out.iter().find(|l| same_radius(l[0], c.corner.radius))?;
            ((odd - built).abs() < zone).then_some([odd, built])
        })
        .collect();
    for l in odd {
        if !out.iter().any(|x| same_radius(x[0], l[0])) {
            out.push(l);
        }
    }
    out
}

/// Of a convex corner at `v` of three asked plane rounds of one radius `r`, the slot in
/// `blended` of its one edge that is no longer than `r` (ten tolerances over, the pin's), square
/// to the other two (the pin's `1e-6`), and whose far vertex meets other edges, none of them
/// concave (a cliff): the pin's `overflowing_equal_odd_slot` (#34256). `None` where the corner
/// is not such, or two edges are.
///
/// # Errors
///
/// As [`saddle`].
#[allow(clippy::too_many_arguments)]
fn overflowing_odd(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let &[e0, e1, e2] = blended else {
        return Ok(None);
    };
    let edges = [e0, e1, e2];
    let mut radius: Option<f64> = None;
    let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
    for (slot, &e) in edges.iter().enumerate() {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return Ok(None);
        }
        if super::bend_of(plan, e) != Some(Bend::Convex) {
            return Ok(None);
        }
        let Some(r) = size_of(plan, asks, e).map(Length::mm) else {
            return Ok(None);
        };
        let one = radius.is_none_or(|r0| same_radius(r, r0));
        if !(r.is_finite() && r > 0.0 && one) {
            return Ok(None);
        }
        radius.get_or_insert(r);
        let Ok((dir, _)) = away(body, e, v) else {
            return Ok(None);
        };
        if let Some(d) = dirs.get_mut(slot) {
            *d = dir;
        }
    }
    let Some(radius) = radius else {
        return Ok(None);
    };
    let mut found = None;
    for (slot, &e) in edges.iter().enumerate() {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let [s, t] = edge.ends();
        let (Some(ps), Some(pt)) = (body.vertex(s), body.vertex(t)) else {
            continue;
        };
        let len = (ps.point() - pt.point()).length();
        if !(s != t && len.is_finite() && len <= radius + ROOM * tol) {
            continue;
        }
        let d = dirs.get(slot).copied().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let square = dirs
            .iter()
            .enumerate()
            .all(|(i, other)| i == slot || d.dot(*other).abs() <= SQUARE);
        if !square {
            continue;
        }
        let far = if s == v { t } else { s };
        let Some(far) = body.vertex(far) else {
            continue;
        };
        let mut other = false;
        let mut concave = false;
        for o in far.edges().map(scx_brep::Edge::id).filter(|&o| o != e) {
            if crate::rollover::cusp::is_concave(body, o, radius, budget, stop)? {
                concave = true;
                break;
            }
            other = true;
        }
        if !other || concave {
            continue;
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some(slot);
    }
    Ok(found)
}

/// The corner at `v` of the three asked edges `blended` read as a saddle corner, with its odd
/// round's setback along each of the pair (`R cot(theta)`, or [`leaning_setbacks`]); `None` where it is not one (module docs).
/// `overflow` is the corner's [`overflowing_odd`] slot.
fn candidate(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    overflow: Option<usize>,
) -> Option<Candidate> {
    let &[e0, e1, e2] = blended else {
        return None;
    };
    if e0 == e1 || e1 == e2 || e0 == e2 {
        return None;
    }
    let edges = [e0, e1, e2];
    let stored = edges.iter().all(|&e| plane_round(body, e));
    let mut read: Vec<(f64, Vec3, [FaceId; 2], bool)> = Vec::with_capacity(3);
    for &e in &edges {
        if !ball_round(plan, asks, e) {
            return None;
        }
        let r = size_of(plan, asks, e).map(Length::mm)?;
        if !(r.is_finite() && r > 0.0) {
            return None;
        }
        let (dir, fs) = if stored {
            away(body, e, v).ok()?
        } else {
            across(body, e, v)?
        };
        if fs[0] == fs[1] {
            return None;
        }
        read.push((r, dir, fs, super::bend_of(plan, e)? == Bend::Concave));
    }
    let [(r0, _, _, c0), (r1, _, _, c1), (r2, _, _, c2)] = *read.as_slice() else {
        return None;
    };
    let radii = [r0, r1, r2];
    let concave = [c0, c1, c2];
    let concaves = concave.iter().filter(|&&c| c).count();
    let mixed = concaves == 1 || concaves == 2;
    // beside nets one convexity and unequal radii alone (module docs)
    if !stored && (mixed || overflow.is_some()) {
        return None;
    }
    let (odd, overflows) = if mixed {
        let odd_concave = concaves == 1;
        (concave.iter().position(|&c| c == odd_concave)?, false)
    } else {
        // one convexity: a unique radius beside an equal pair, or an equal convex corner whose
        // one short square edge ends on a cliff (row PF5591)
        if same_radius(r0, r1) && !same_radius(r2, r0) {
            (2, false)
        } else if same_radius(r0, r2) && !same_radius(r1, r0) {
            (1, false)
        } else if same_radius(r1, r2) && !same_radius(r0, r1) {
            (0, false)
        } else if concaves == 0 && same_radius(r0, r1) && same_radius(r0, r2) {
            (overflow?, true)
        } else {
            return None;
        }
    };
    let (a, b) = match odd {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let (big_r, r, r_b) = (*radii.get(odd)?, *radii.get(a)?, *radii.get(b)?);
    // one radius along the pair, so the second pass rolls one ball along the arc
    if !same_radius(r, r_b) {
        return None;
    }
    let (fa, fb, fo) = (read.get(a)?.2, read.get(b)?.2, read.get(odd)?.2);
    let (_, wall_a, wall_b) = shared_face(fa, fb)?;
    if !(fo == [wall_a, wall_b] || fo == [wall_b, wall_a]) {
        return None;
    }
    let (d_odd, d_a, d_b) = (read.get(odd)?.1, read.get(a)?.1, read.get(b)?.1);
    let lean = [d_odd.dot(d_a), d_odd.dot(d_b)];
    let square = lean.iter().all(|c| c.abs() <= SQUARE);
    // an equal overflowing corner has R = r, so it stays square
    if !square && (mixed || big_r <= r) {
        return None;
    }
    // the half wedge from the pair's angle: cos 2θ = d_a · d_b
    let cos_2t = d_a.dot(d_b).clamp(-1.0, 1.0);
    let sin_t = ((1.0 - cos_2t) / 2.0).sqrt();
    let cos_t = ((1.0 + cos_2t) / 2.0).sqrt();
    if !(sin_t > HALF_WEDGE && cos_t > HALF_WEDGE) {
        return None;
    }
    // both convexities: at or past the fold, or with the odd edge's other corner
    let companion = mixed && {
        let fold = r * sin_t / (1.0 - sin_t);
        !(big_r >= fold * (1.0 - FOLD_MARGIN))
    };
    let setback = if square {
        [big_r * cos_t / sin_t; 2]
    } else {
        leaning_setbacks(big_r, d_odd, [d_a, d_b])?
    };
    let (ea, eb) = (*edges.get(a)?, *edges.get(b)?);
    let [back_a, back_b] = setback;
    if !(roomy(back_a, length_of(body, &[ea])?, tol) && roomy(back_b, length_of(body, &[eb])?, tol))
    {
        return None;
    }
    Some(Candidate {
        corner: SaddleCorner {
            vertex: v,
            odd: *edges.get(odd)?,
            pair: [ea, eb],
            runs: [vec![ea], vec![eb]],
            radius: r,
            along: Along::Arc,
            nets: !stored,
            beside: false,
        },
        setback,
        overflows,
        unlike: !mixed && !overflows,
        companion,
        upright: square.then_some(if mixed {
            Upright::BothBends
        } else {
            Upright::OneBend(big_r)
        }),
    })
}

/// The corner `c` of both bends whose shared face is curved, stored as a net or leans on the odd
/// edge, or whose vertex holds seams besides, read as the companion of the odd edge's other
/// corner (row `PF8191`, module docs); `None` where it is not one or its odd round leaves no room
/// on a pair run. The setbacks are the tangent directions' own at the vertex and decide
/// room alone; what the first pass leaves is read off its body.
///
/// # Errors
///
/// As [`pair_run`].
fn companion(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::Corner,
    tol: f64,
) -> Result<Option<Candidate>, InsertError> {
    let v = c.vertex();
    let Some((odd, [a, b], radius)) = mixed_corner(body, plan, asks, c) else {
        return Ok(None);
    };
    let read = || {
        let big_r = size_of(plan, asks, odd).map(Length::mm)?;
        let [d_odd, d_a, d_b] = [odd, a, b].map(|e| away_at(body, e, v));
        leaning_setbacks(big_r, d_odd?, [d_a?, d_b?])
    };
    let Some(setback) = read() else {
        return Ok(None);
    };
    let (Some(run_a), Some(run_b)) = (
        pair_run(body, plan, asks, v, a, radius)?,
        pair_run(body, plan, asks, v, b, radius)?,
    ) else {
        return Ok(None);
    };
    let runs = [run_a, run_b];
    let fits = |(run, back): (&Vec<EdgeId>, f64)| {
        length_of(body, run).is_some_and(|len| roomy(back, len, tol))
    };
    if !runs.iter().zip(setback).all(fits) {
        return Ok(None);
    }
    Ok(Some(Candidate {
        corner: SaddleCorner {
            vertex: v,
            odd,
            pair: [a, b],
            runs,
            radius,
            along: Along::Arc,
            nets: true,
            beside: true,
        },
        setback,
        overflows: false,
        unlike: false,
        companion: true,
        upright: None,
    }))
}

/// The length of a run of edges, each at least its chord; `None` where one is closed or gone.
fn length_of(body: &Brep, run: &[EdgeId]) -> Option<f64> {
    run.iter().try_fold(0.0, |sum, &e| {
        let [s, t] = body.edge(e)?.ends();
        (s != t).then_some(())?;
        Some(sum + (body.vertex(s)?.point() - body.vertex(t)?.point()).length())
    })
}

/// The unit direction of `e` at its end `v`, along the edge; `None` where it has none.
fn away_at(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let edge = body.edge(e)?;
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let dir = if edge.start().id() == v {
        curve.jet::<1>(interval.min(), Approach::Above).d[0]
    } else {
        -curve.jet::<1>(interval.max(), Approach::Below).d[0]
    };
    dir.normalized().map(UnitVec3::as_vec)
}

/// The unit direction of `e` at its end `v`, along the edge, and its two faces, each stored as
/// a plane or a net: `None` for any other edge, and for one with no direction there.
pub(crate) fn across(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Vec3, [FaceId; 2])> {
    let dir = away_at(body, e, v)?;
    let edge = body.edge(e)?;
    let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let &[f0, f1] = fins.as_slice() else {
        return None;
    };
    let wall = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
    };
    (wall(f0) && wall(f1)).then_some((dir, [f0, f1]))
}

/// `saddle` with each of its corners beside nets whose odd round is the smaller turned about
/// (row `PF7351`): the pair goes first, and the odd edge second, with the crease the pair's
/// rounds leave over it ([`Along::Mitre`], as a rim's over a wall edge, the pin's
/// `curved_rim_plan`). Every other corner keeps its order, and a saddle of none but those is
/// returned as it is.
///
/// # Errors
///
/// [`InsertError::ViaSetback`] at the vertex where the orders do not agree: such a corner at the
/// end of an edge that would go first for one corner and second for another, or a vertex where the
/// rounds that hang together with those going first bend both ways. The fill in its place is
/// another solid. A spent budget or a stop.
pub(crate) fn larger_first(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    saddle: Saddle,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Saddle, InsertError> {
    let disputed = |vertex: VertexId| InsertError::ViaSetback {
        vertex,
        event: CornerEvent::Ball,
        why: SetbackWhy::UnequalSizes,
    };
    let small = |c: &SaddleCorner| {
        (c.nets && !c.beside)
            .then(|| size_of(plan, asks, c.odd))
            .flatten()
            .map(Length::mm)
            .filter(|&r| r < c.radius)
    };
    if !saddle.corners.iter().any(|c| small(c).is_some()) {
        return Ok(saddle);
    }
    let mut turned: Vec<VertexId> = Vec::new();
    let (mut first, mut second): (Vec<EdgeId>, BTreeSet<EdgeId>) = (Vec::new(), BTreeSet::new());
    let mut led: BTreeSet<EdgeId> = BTreeSet::new();
    let mut corners = Vec::with_capacity(saddle.corners.len());
    for c in saddle.corners {
        let (leads, follows) = if let Some(radius) = small(&c) {
            let ([a, b], at) = (c.pair, c.vertex);
            turned.push(at);
            let (fa, fb) = (
                crate::flat_corner::two_faces(body, a).ok_or_else(|| disputed(at))?,
                crate::flat_corner::two_faces(body, b).ok_or_else(|| disputed(at))?,
            );
            let (plane, _, _) = shared_face(fa, fb).ok_or_else(|| disputed(at))?;
            corners.push(SaddleCorner {
                vertex: c.vertex,
                odd: a,
                pair: [c.odd; 2],
                runs: [vec![c.odd], Vec::new()],
                radius,
                along: Along::Mitre { plane, rim: c.pair },
                nets: true,
                beside: false,
            });
            (c.pair.to_vec(), vec![c.odd])
        } else {
            let order = (vec![c.odd], c.pair.to_vec());
            corners.push(c);
            order
        };
        first.extend(leads.into_iter().filter(|&e| led.insert(e)));
        second.extend(follows);
    }
    // the rounds that hang together with those going first go with them (row PF10347), so where one
    // of those ends, any other asked edge goes first too or is a corner's
    let apart: BTreeSet<VertexId> = corners.iter().map(|c| c.vertex).collect();
    let picks = Picks::read(body, plan, budget, stop)?;
    let first = picks
        .with_hung(body, first, &apart, budget, stop)?
        .map_err(disputed)?;
    // an edge first and second is so for the corners at its two ends, one of them turned about
    // (the saddle's own orders agree)
    if let Some(&e) = first.iter().find(|e| second.contains(e))
        && let Some(at) = ends(body, e)
            .find(|v| turned.contains(v))
            .or_else(|| turned.first().copied())
    {
        return Err(disputed(at));
    }
    Ok(Saddle {
        first,
        corners,
        ..saddle
    })
}

/// Whether an edge of length `len` runs on past `need` by the room a pass leaves ([`ROOM`]).
pub(super) fn roomy(need: f64, len: f64, tol: f64) -> bool {
    need + ROOM * tol < len
}

/// How far a leaning odd round of radius `big_r` reaches along each pair edge from the vertex:
/// its rail on a wall runs along the odd edge at `R cot(alpha / 2)` from it, `alpha` the walls'
/// angle measured square to the odd edge, and crosses the pair edge on that wall, which stands
/// at the sine of its own angle with the odd edge to it. `d_odd` and `pair` are the edges' unit
/// directions from the vertex. Square, both are `R cot(theta)`. `None` where an angle is too
/// thin to read ([`HALF_WEDGE`]).
///
/// The sines are lengths, never `1 - cos^2`: `|Z x A|` and `|Z x B|` for the pair edges' angles
/// with the odd edge `Z`, and half the length of the difference and of the sum of those two
/// crosses, made unit, for the sine and cosine of `alpha / 2`. Read from cosines, a thin angle
/// keeps only the square root of the rounding: at sine 1.01e-4 and `alpha` 2.4e-4 the reach came
/// out 3.6 per cent short (the pin's reading, bug:pin-saddle-room-from-cosines). Each reach is
/// given at the most its rounding leaves it, so a pair edge whose room that rounding does not
/// settle has none.
pub(super) fn leaning_setbacks(big_r: f64, d_odd: Vec3, pair: [Vec3; 2]) -> Option<[f64; 2]> {
    let [cross_a, cross_b] = pair.map(|d| d_odd.cross(d));
    let [sin_a, sin_b] = [cross_a.length(), cross_b.length()];
    if !(sin_a > HALF_WEDGE && sin_b > HALF_WEDGE) {
        return None;
    }
    let (square_a, square_b) = (cross_a * (1.0 / sin_a), cross_b * (1.0 / sin_b));
    let sin_half = (square_a - square_b).length() / 2.0;
    let cos_half = (square_a + square_b).length() / 2.0;
    if !(sin_half > HALF_WEDGE && cos_half > HALF_WEDGE) {
        return None;
    }
    // the unit directions (four roundings each, one division more) and their cross (three) put
    // it within a few units of rounding of true, absolutely, so its length and direction within
    // that over the sine; the halves take the mean of the two directions'. Every guard above
    // passed, so `off` is under 1e-6
    let unit = gamma(16);
    let (off_a, off_b) = (unit / sin_a, unit / sin_b);
    let off_half = f64::midpoint(off_a, off_b) + unit;
    let off_rail = off_half / sin_half + off_half / cos_half + unit;
    let rail = big_r * cos_half / sin_half;
    Some([(sin_a, off_a), (sin_b, off_b)].map(|(sin, off)| rail / sin / (1.0 - (off + off_rail))))
}

/// The face two edges' face pairs share, and each one's other face; `None` where they share
/// none or both.
pub(super) fn shared_face(f1: [FaceId; 2], f2: [FaceId; 2]) -> Option<(FaceId, FaceId, FaceId)> {
    let [a0, a1] = f1;
    let [b0, b1] = f2;
    if a0 == b0 && a1 != b1 {
        Some((a0, a1, b1))
    } else if a0 == b1 && a1 != b0 {
        Some((a0, a1, b0))
    } else if a1 == b0 && a0 != b1 {
        Some((a1, a0, b1))
    } else if a1 == b1 && a0 != b0 {
        Some((a1, a0, b0))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    //! The pin's unit tests of `mixed_saddle_plan` (#26824 and its follow-ups), on a block.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_brep::{Brep, Document, EdgeShape};
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Accuracy;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::Approach;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::Size;
    use crate::flat::Halt;

    fn block(x: f64, y: f64, z: f64) -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        made::block(&frame, [x, y, z].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    fn asks(edges: &[EdgeId], radii: &[f64]) -> Vec<BlendAsk> {
        edges
            .iter()
            .zip(radii)
            .map(|(&e, &r)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect()
    }

    fn planned(body: &Brep, asks: &[BlendAsk]) -> Option<Saddle> {
        read(body, asks).unwrap()
    }

    fn read(body: &Brep, asks: &[BlendAsk]) -> Result<Option<Saddle>, InsertError> {
        let plan = crate::plan::plan(
            body,
            asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        saddle(
            body,
            &plan,
            asks,
            &crate::BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// What is left of an upright 2 long (row `PF14138`), read on its own ends: the same with the
    /// plate 10 m and 1 km off beside it, and 1 km off along the upright too, but for a reach whose
    /// distance from one resolution the coordinates' rounding hides, which is refused.
    #[test]
    fn what_is_left_of_an_upright_is_read_on_its_own_ends() {
        let tol = block(26.0, 18.0, 2.0).resolution().approx().mm();
        let hair = 1e-12;
        for (x, z) in [(0.0, 0.0), (1e4, 0.0), (1e6, 0.0), (0.0, 1e6)] {
            let at = Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
            let size = [26.0, 18.0, 2.0].map(Length::from_mm);
            let b = made::block(&at, size, &Document::default()).unwrap().body;
            let upright = b
                .edges()
                .find(|e| {
                    let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point());
                    (p.z - q.z).abs() > 1.0
                })
                .unwrap()
                .id();
            for (reach, near) in [
                (2.0 - 1e-5 + hair, LeftOf::Nothing(2.0)),
                (2.0, LeftOf::Nothing(2.0)),
                (2.0 + 1e-5 - hair, LeftOf::Nothing(2.0)),
                (2.0 + 1e-5 + hair, LeftOf::Past),
                (2.0 + 1.1e-5, LeftOf::Past),
            ] {
                let got = left_of(&b, upright, reach, tol);
                let hidden = z > 0.0 && ((reach - 2.0).abs() - 1e-5).abs() < 2.0 * hair;
                if hidden {
                    assert!(matches!(got, LeftOf::Thin(_)), "{x} {z} {reach}: {got:?}");
                } else {
                    assert_eq!(got, near, "{x} {z} {reach}");
                }
            }
            for reach in [2.0 - 1e-5 - hair, 2.0 - 1.5e-5] {
                let got = left_of(&b, upright, reach, tol);
                assert!(matches!(got, LeftOf::Thin(_)), "{x} {z} {reach}: {got:?}");
            }
        }
    }

    /// Beside nets the corner is told without recognizing one as a plane, with promotion on or
    /// off (the selector is not told which): on a budget of nothing it answers, where one
    /// recognition of a net is charged and runs out, and a stop set is not met. The corner is
    /// the one stored planes give.
    #[test]
    fn a_corner_beside_nets_is_told_with_no_recognition() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let tol = Accuracy::new(twin.resolution().approx()).unwrap();
        let stop = Stop::new();
        // the witness: every wall's recognition costs
        for f in twin.faces().map(scx_brep::Face::id) {
            let mut none = Budget::new(0);
            let read = crate::flat::proved_plane(&twin, f, tol, &mut none, &stop);
            assert!(matches!(read, Err(Halt::Exhausted(_))), "{read:?}");
        }
        for radii in [[2.0, 2.0, 3.0], [2.0, 2.0, 1.0]] {
            let asks = asks(&e, &radii);
            let plan = crate::plan::plan(
                &twin,
                &asks,
                twin.resolution().approx(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let opts = crate::BlendOptions::default();
            let mut none = Budget::new(0);
            let mut on = saddle(&twin, &plan, &asks, &opts, &mut none, &stop)
                .unwrap()
                .unwrap_or_else(|| panic!("{radii:?}"));
            assert!(on.corners[0].nets, "{radii:?}");
            let order = {
                let mut all = Budget::unlimited();
                larger_first(&twin, &plan, &asks, on.clone(), &mut all, &stop).unwrap()
            };
            let led = if radii[2] < 2.0 { &e[..2] } else { &e[2..] };
            assert_eq!(order.first.len(), led.len(), "{radii:?}");
            assert!(led.iter().all(|x| order.first.contains(x)), "{radii:?}");
            on.corners[0].nets = false;
            assert_eq!(Some(on), planned(&b, &asks), "{radii:?}");
        }
    }

    /// A regular prism of `n` sides of 40 and height 20, its top edges asked at 3 and every other
    /// edge at 1.5: each top corner's upright is an odd edge, and all of them hang together
    /// over the bottom edges.
    fn ring(n: u32) -> (Brep, Vec<BlendAsk>, Plan) {
        let half = core::f64::consts::PI / f64::from(n);
        let big = 20.0 / fmath::sin(half);
        let points: Vec<Point3> = [0.0, 20.0]
            .into_iter()
            .flat_map(|z| {
                (0..n).map(move |i| {
                    let (s, c) = fmath::sin_cos(2.0 * half * f64::from(i));
                    Point3::new(big * c, big * s, z)
                })
            })
            .collect();
        let n = n as usize;
        let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
        rings.extend((0..n).map(|i| {
            let j = (i + 1) % n;
            vec![i, j, j + n, i + n]
        }));
        let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
        let mut own = scx_brep::op::PlainCx::new();
        let body = scx_make::polyhedron(&points, &rings, &mut own.cx(&Document::default()))
            .unwrap()
            .body;
        let top = |e: &scx_brep::Edge<'_>| {
            let [a, b] = [e.start(), e.end()].map(|v| v.point().z);
            a > 10.0 && b > 10.0
        };
        let (big, small): (Vec<_>, Vec<_>) = body.edges().partition(top);
        let edges: Vec<EdgeId> = big.iter().chain(&small).map(|e| e.id()).collect();
        let radii: Vec<f64> = big
            .iter()
            .map(|_| 3.0)
            .chain(small.iter().map(|_| 1.5))
            .collect();
        let asks = asks(&edges, &radii);
        let plan = crate::plan::plan(
            &body,
            &asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        (body, asks, plan)
    }

    /// Row `PF10347` (t2's review 1342T): the uprights of a regular prism all hang together, and
    /// their group is walked once, not once from each: 19 units a side, whatever the sides.
    /// (Each of 3 edges read once, each of 2 vertices' 3 edges once; a corner and an odd edge
    /// each once; the group's 2 edges once, their 3 ends below once, and a bottom vertex's 3 edges.)
    #[test]
    fn a_ring_of_uprights_that_hang_together_is_walked_once() {
        for n in [4, 16, 64] {
            let (body, asks, plan) = ring(n);
            let mut budget = Budget::unlimited();
            let opts = crate::BlendOptions::default();
            let found = saddle(&body, &plan, &asks, &opts, &mut budget, &Stop::new())
                .unwrap()
                .unwrap();
            assert_eq!(found.corners.len(), n as usize);
            assert_eq!(found.first.len(), 2 * n as usize);
            assert_eq!(budget.used(), 19 * u64::from(n), "{n} sides");
        }
    }

    /// Every budget short of the walk's work is said to be spent, and a stop ends each part of it.
    #[test]
    fn a_walk_cut_short_says_so() {
        let (body, asks, plan) = ring(4);
        let (opts, stop) = (crate::BlendOptions::default(), Stop::new());
        for limit in 0..19 * 4 {
            let mut short = Budget::new(limit);
            let got = saddle(&body, &plan, &asks, &opts, &mut short, &stop);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
        let mut all = Budget::unlimited();
        let picks = Picks::read(&body, &plan, &mut all, &stop).unwrap();
        let set = Stop::new();
        set.set();
        let read = Picks::read(&body, &plan, &mut all, &set).map(|_| ());
        assert!(matches!(read, Err(InsertError::Stopped)), "{read:?}");
        let from = body.edges().map(scx_brep::Edge::id);
        let (apart, waits) = (BTreeSet::new(), BTreeSet::new());
        let grouped = picks.groups(&body, from, &apart, &waits, &mut all, &set);
        assert!(matches!(grouped, Err(InsertError::Stopped)), "{grouped:?}");
        let got = saddle(&body, &plan, &asks, &opts, &mut all, &set);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// The same of the larger pair's walk beside nets.
    #[test]
    fn the_larger_pair_s_walk_cut_short_says_so() {
        let b = scx_bodyq::nurbs_twin(&block(20.0, 20.0, 20.0), &[])
            .unwrap()
            .body;
        let asks = asks(&corner(&b), &[2.0, 2.0, 1.0]);
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let tol = b.resolution().approx();
        let plan = crate::plan::plan(&b, &asks, tol, &mut all, &stop).unwrap();
        let opts = crate::BlendOptions::default();
        let on = saddle(&b, &plan, &asks, &opts, &mut all, &stop)
            .unwrap()
            .unwrap();
        let mut work = Budget::unlimited();
        larger_first(&b, &plan, &asks, on.clone(), &mut work, &stop).unwrap();
        assert!(work.used() > 0);
        for limit in 0..work.used() {
            let mut short = Budget::new(limit);
            let got = larger_first(&b, &plan, &asks, on.clone(), &mut short, &stop);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{limit}: {got:?}"
            );
        }
        let set = Stop::new();
        set.set();
        let got = larger_first(&b, &plan, &asks, on, &mut all, &set);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// The equal corner whose short edge ends at a cliff (row `PF5591`) is taken between stored
    /// planes only, as before the nets were: on the plate's twin the plan has no saddle corner.
    #[test]
    fn an_equal_corner_at_a_cliff_is_not_taken_beside_nets() {
        let b = block(20.0, 20.0, 1.5);
        let asks = asks(&corner(&b), &[2.0, 2.0, 2.0]);
        assert!(planned(&b, &asks).is_some());
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        assert_eq!(planned(&twin, &asks), None);
    }

    /// The three edges at the block's corner at the origin.
    fn corner(body: &Brep) -> [EdgeId; 3] {
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9)
            .unwrap();
        let edges: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
        [edges[0], edges[1], edges[2]]
    }

    /// The odd edge along z, the pair edges' sines with it `s`, their walls `alpha` apart square
    /// to it.
    fn leaning(s: [f64; 2], alpha: f64) -> [Vec3; 2] {
        let [sa, sb] = s;
        [
            Vec3::new(sa, 0.0, (1.0 - sa * sa).sqrt()),
            Vec3::new(
                sb * fmath::cos(alpha),
                sb * fmath::sin(alpha),
                (1.0 - sb * sb).sqrt(),
            ),
        ]
    }

    /// The reach along each pair edge is `R cot(alpha / 2) / s`, `s` its sine with the odd edge,
    /// whatever the angles: here a pair edge 1.01e-4 from the odd edge and one square to it,
    /// their walls 2.4e-4 apart. Both sines read from cosines gave 79,539.90 along the first,
    /// 3.6 per cent short of 82,508.25: an edge of 81,000 passed for long enough.
    #[test]
    fn a_thin_leaning_corner_s_reach_leaves_a_short_edge_no_room() {
        let (s, alpha, r) = (0.000_101, 0.000_24_f64, 0.001);
        let truth = r / fmath::tan(alpha / 2.0);
        let [along, square] = leaning_setbacks(r, Vec3::Z, leaning([s, 1.0], alpha)).unwrap();
        assert!((truth / s - 82_508.25).abs() < 0.01, "{}", truth / s);
        // never under the truth, and over it by the rounding alone
        for (got, want) in [(along, truth / s), (square, truth)] {
            assert!(got >= want && got < want * (1.0 + 1e-6), "{got} of {want}");
        }
        let tol = 1e-6;
        assert!(!roomy(along, 81_000.0, tol));
        assert!(roomy(along, 82_600.0, tol));
        // room by less than the reach's own rounding is none
        assert!(!roomy(along, truth / s + 11.0 * tol, tol));
    }

    /// An everyday lean (a pocket's walls drafted a degree, square to each other): the reach is
    /// the closed form's, and an edge with ample room has it.
    #[test]
    fn a_drafted_corner_s_reach_is_its_closed_form() {
        let (s, alpha, r) = (
            fmath::cos(1.0_f64.to_radians()),
            core::f64::consts::FRAC_PI_2,
            2.0,
        );
        let truth = r / fmath::tan(alpha / 2.0) / s;
        for got in leaning_setbacks(r, Vec3::Z, leaning([s, s], alpha)).unwrap() {
            assert!((got - truth).abs() < 1e-13 * truth, "{got} of {truth}");
            assert!(roomy(got, 20.0, 1e-6) && !roomy(got, truth, 1e-6));
        }
    }

    #[test]
    fn three_equal_radii_at_a_block_corner_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 2.0])), None);
    }

    #[test]
    fn three_distinct_radii_are_not_a_saddle() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 3.0, 4.0])), None);
    }

    #[test]
    fn an_equal_pair_with_a_distinct_third_puts_the_third_first() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        for radii in [[2.0, 2.0, 3.0], [2.0, 2.0, 1.0]] {
            let s = planned(&b, &asks(&e, &radii)).unwrap_or_else(|| panic!("{radii:?}"));
            assert_eq!(s.first, vec![e[2]], "{radii:?}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, 2.0);
        }
    }

    #[test]
    fn a_plate_rounded_all_round_that_takes_its_uprights_whole_is_not_a_saddle() {
        let b = block(40.0, 30.0, 6.0);
        let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 12);
        let radii: Vec<f64> = b
            .edges()
            .map(|e| {
                let [s, t] = e.ends();
                let (ps, pt) = (b.vertex(s).unwrap().point(), b.vertex(t).unwrap().point());
                if (ps.z - pt.z).abs() > 1.0 { 2.0 } else { 3.0 }
            })
            .collect();
        assert!(
            b.edges()
                .all(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        );
        // the uprights' rounds are tighter than the pairs', so no ball turns about them: refused
        // at a radius that leaves the passes their room (row PF14138)
        let refused = read(&b, &asks(&edges, &radii));
        assert!(
            matches!(refused, Err(InsertError::TooLarge { fits, .. }) if (2.999..3.0).contains(&fits)),
            "{refused:?}"
        );
    }

    /// The pin's `equal_radius_convex_corner_overflowing_short_upright_plans_two_passes`
    /// (#34256, row PF5591): a `10 x 10 x 3` block's corner rounded `r` at all three edges keeps
    /// the ball below the thickness; at and past it the upright goes first. With both ends of
    /// the upright asked the second pass would take it from both corners: no saddle.
    #[test]
    fn an_equal_corner_past_a_short_upright_puts_the_upright_first() {
        let b = block(10.0, 10.0, 3.0);
        let at = |q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
        };
        let top = at(Point3::new(0.0, 0.0, 3.0));
        let e: Vec<EdgeId> = top.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(e.len(), 3);
        let upright = *e
            .iter()
            .find(|&&x| {
                let [s, t] = b.edge(x).unwrap().ends();
                (b.vertex(s).unwrap().point().z - b.vertex(t).unwrap().point().z).abs() > 1.0
            })
            .unwrap();
        assert_eq!(planned(&b, &asks(&e, &[2.9; 3])), None);
        for r in [3.0, 3.5, 5.0] {
            let s = planned(&b, &asks(&e, &[r; 3])).unwrap_or_else(|| panic!("r {r}"));
            assert_eq!(s.first, vec![upright], "r {r}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, r);
        }
        let mut both = e.clone();
        for x in at(Point3::new(0.0, 0.0, 0.0))
            .edges()
            .map(scx_brep::Edge::id)
        {
            if !both.contains(&x) {
                both.push(x);
            }
        }
        assert_eq!(planned(&b, &asks(&both, &vec![3.5; both.len()])), None);
    }

    #[test]
    fn fewer_than_three_asked_edges_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e[..2], &[1.0, 1.0])), None);
    }

    /// A V-notch block of the pin's test: a 45-degree notch of legs 30 cut into a block 10 high.
    fn notch_45() -> Brep {
        use scx_testkit::bodies::made::{Region, Segment, Span};
        let doc = Document::default();
        let t = 22.5_f64.to_radians();
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        let (l, w) = (30.0, 12.0);
        let p1 = [-l * ct, l * st];
        let p2 = [-l * ct, -l * st];
        let q1 = [p1[0] + w * st, p1[1] + w * ct];
        let q2 = [p2[0] + w * st, p2[1] - w * ct];
        let pts = [p1, [0.0, 0.0], p2, q2, [25.0, q2[1]], [25.0, q1[1]], q1];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The pin's fold test: at 45 degrees with r = 2 the fold is at R = 1.2398; below it
    /// (R = 1) the mixed corner keeps one pass, past it (R = 1.5) it takes the two.
    #[test]
    fn a_mixed_corner_takes_the_passes_only_past_the_fold() {
        let b = notch_45();
        let t = 22.5_f64.to_radians();
        let near = |q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let e = [
            near(Point3::new(
                -15.0 * fmath::cos(t),
                15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(
                -15.0 * fmath::cos(t),
                -15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(0.0, 0.0, 5.0)),
        ];
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 1.0])), None);
        let s = planned(&b, &asks(&e, &[2.0, 2.0, 1.5])).unwrap();
        assert_eq!(s.first, vec![e[2]]);
    }

    /// A slab whose front is one face bent along a vertical knot line at x = 10: the outline
    /// (0, 0), (10, 0), (20, `d`), (20, 10), (0, 10) extruded 5 up, the two front planes
    /// replaced by the one degree-1 NURBS through both (a C0 knot at the bend) and merged
    /// across the vertical edge between them. The top's front edge is then two edges between
    /// the same two faces (the top and the bent front), parted at a bare vertex (10, 0, 5): a
    /// turn of atan(d / 10), or none at `d` 0. Returns the slab, the two front top edges
    /// (from x = 0, then on from x = 10), the vertex at (0, 0, 5) and the one at the bend.
    fn bent_front(d: f64) -> (Brep, [EdgeId; 2], VertexId, VertexId) {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        use std::sync::Arc;
        let doc = Document::default();
        let pts = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, d],
            [20.0, 10.0],
            [0.0, 10.0],
        ];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let near_edge = |b: &Brep, q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let near_vertex = |b: &Brep, q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
                .id()
        };
        let upright = near_edge(&body, Point3::new(10.0, 0.0, 2.5));
        let fronts: Vec<FaceId> = body.edge(upright).unwrap().fins().map(|f| f.face).collect();
        // the one surface through both fronts: u along the outline 0 to 2, v up 0 to 5
        let knots_u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let knots_v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let mut points = Vec::new();
        for [x, y] in [[0.0, 0.0], [10.0, 0.0], [20.0, d]] {
            for z in [0.0, 5.0] {
                points.push([x, y, z]);
            }
        }
        let net =
            NurbsSurface::new(knots_u, knots_v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let bent = Surface::Nurbs(Arc::new(net));
        let above = [Approach::Above, Approach::Above];
        let out = bent.normal(Point2::new(0.5, 2.5), above).unwrap().as_vec();
        let mut draft = body.edit();
        for f in fronts {
            let rec = draft.face_mut(f).unwrap();
            let was = rec
                .surface
                .normal(Point2::new(0.0, 0.0), above)
                .unwrap()
                .as_vec();
            // the face's sides kept against the net's normal (both fronts face near -y)
            if was.dot(out) < 0.0 {
                rec.sides.swap(0, 1);
            }
            rec.surface = bent.clone();
        }
        draft
            .merge_faces_across(upright, &BTreeSet::new(), &doc)
            .unwrap();
        let slab = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let e = [
            near_edge(&slab, Point3::new(5.0, 0.0, 5.0)),
            near_edge(&slab, Point3::new(15.0, d / 2.0, 5.0)),
        ];
        let (start, bend) = (
            near_vertex(&slab, Point3::new(0.0, 0.0, 5.0)),
            near_vertex(&slab, Point3::new(10.0, 0.0, 5.0)),
        );
        (slab, e, start, bend)
    }

    /// Row `PF6274` (t2 1221zzRX): a pair edge's run goes on only where a seam parts its
    /// smooth curve. On the bent front's top edge, the same two faces and one asked radius
    /// either side of the bare vertex: at a turn (`d` 3, 16.7 degrees) the run stops there and
    /// the step finds no continuation; with no turn (`d` 0) it runs on into the next edge.
    #[test]
    fn a_pair_run_stops_at_a_turn_between_the_same_two_faces() {
        for (d, on) in [(3.0, false), (0.0, true)] {
            let (slab, [e1, e2], start, bend) = bent_front(d);
            let faces = |e: EdgeId| {
                let mut f: Vec<FaceId> = slab.edge(e).unwrap().fins().map(|f| f.face).collect();
                f.sort_unstable();
                f
            };
            assert_eq!(faces(e1), faces(e2), "d {d}");
            assert_eq!(slab.vertex(bend).unwrap().edges().count(), 2, "d {d}");
            assert_eq!(
                crate::chain::seam_continuation(&slab, e1, bend),
                Ok(on.then_some(e2)),
                "d {d}"
            );
            let asked = [BlendAsk {
                edges: vec![e1, e2],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }];
            let plan = crate::plan::plan(
                &slab,
                &asked,
                slab.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let run = pair_run(&slab, &plan, &asked, start, e1, 1.0)
                .unwrap()
                .unwrap();
            let (want, far) = if on {
                (vec![e1, e2], Point3::new(20.0, 0.0, 5.0))
            } else {
                (vec![e1], Point3::new(10.0, 0.0, 5.0))
            };
            assert_eq!(run, want, "d {d}");
            // the run's last edge ends at the run's far end
            let last = slab.edge(*run.last().unwrap()).unwrap();
            let gap = last
                .ends()
                .map(|v| (slab.vertex(v).unwrap().point() - far).length());
            assert!(gap[0].min(gap[1]) < 1e-9, "d {d}: {gap:?}");
        }
    }

    /// The edge of `body` between the points `a` and `b`.
    fn between(body: &Brep, a: [f64; 3], b: [f64; 3]) -> EdgeId {
        let is = |v: VertexId, p: [f64; 3]| {
            (body.vertex(v).unwrap().point() - Point3::new(p[0], p[1], p[2])).length() < 1e-9
        };
        body.edges()
            .find(|e| {
                let [s, t] = e.ends();
                (is(s, a) && is(t, b)) || (is(s, b) && is(t, a))
            })
            .unwrap()
            .id()
    }

    /// A rail's crossing of the straight edge `e`, `d` from its end at `v`, known to `bound`.
    fn crossing(
        body: &Brep,
        rail: usize,
        e: EdgeId,
        v: VertexId,
        d: f64,
        bound: f64,
    ) -> crate::Leave {
        let edge = body.edge(e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("an edge with a curve");
        };
        let long = (curve.point(interval.max()) - curve.point(interval.min())).length();
        let share = if edge.start().id() == v {
            d / long
        } else {
            1.0 - d / long
        };
        let at = interval.evaluate(share);
        crate::Leave {
            rail,
            end: 0,
            t: [0.0; 2],
            point: curve.point(at),
            bound,
            edge: e,
            at,
            on_edge: curve.point(at),
            gap: 0.0,
            onto: edge.fins().next().unwrap().face,
            vertex: None,
            smooth: false,
            slight: false,
            owed: None,
            contact: None,
            beside: None,
        }
    }

    /// A corner at `vertex` whose odd round leaves `runs` at `ends`.
    fn rolled_at(
        vertex: VertexId,
        odd: EdgeId,
        runs: [Vec<EdgeId>; 2],
        ends: [RunEnd; 2],
    ) -> RolledCorner {
        RolledCorner {
            corner: SaddleCorner {
                vertex,
                odd,
                pair: [runs[0][0], runs[1][0]],
                runs,
                radius: 1.0,
                along: Along::Arc,
                nets: false,
                beside: false,
            },
            needs: true,
            ends: Some(Ok(ends)),
        }
    }

    /// Row `PF7282`: the test on the odd round's two crossings takes every uncertainty off, so a
    /// worse bound never admits a corner; it asks for a crossing of each pair run by a rail of
    /// its own, at whatever stations the two stand; and one on another trim, at the round's
    /// other end or that is a contact alone is no crossing of the run.
    #[test]
    fn a_worse_bound_never_admits_a_corner() {
        let b = block(10.0, 8.0, 5.0);
        let o = [0.0; 3];
        let [x, y] = [[10.0, 0.0, 0.0], [0.0, 8.0, 0.0]].map(|p| between(&b, o, p));
        let far = between(&b, [10.0, 0.0, 0.0], [10.0, 8.0, 0.0]);
        let v = b
            .edge(x)
            .unwrap()
            .ends()
            .into_iter()
            .find(|v| b.edge(y).unwrap().ends().contains(v))
            .unwrap();
        let read =
            |l: [crate::Leave; 2]| run_ends(&b, &l, Some(0), [&[x], &[y]]).map(|e| e.map(|e| e.at));
        let two = |d: [f64; 2], bound: f64| {
            [
                crossing(&b, 0, x, v, d[0], bound),
                crossing(&b, 1, y, v, d[1], bound),
            ]
        };
        // the arc between them just over ten tolerances and just under
        let room = ROOM * b.resolution().approx().mm();
        // each crossing may stand off by its edge's own accuracy too
        let own = [x, y].map(|e| crate::chain::accuracy(&b, b.edge(e).unwrap()));
        let leg = (room + own[0] + own[1]) / core::f64::consts::SQRT_2;
        assert!(read(two([1.01 * leg; 2], 0.0)).is_ok());
        assert_eq!(read(two([0.99 * leg; 2], 0.0)), Err(RollRefusedWhy::NoArc));
        // under it, no bound admits; over it, one that reaches the cut refuses
        for bound in [1e-9, 1e-6, 1e-4, 1e-2, 1.0] {
            assert_eq!(
                read(two([0.99 * leg; 2], bound)),
                Err(RollRefusedWhy::NoArc),
                "{bound}"
            );
        }
        assert_eq!(
            read(two([1.01 * leg; 2], 0.01 * room)),
            Err(RollRefusedWhy::NoArc)
        );
        // unlike setbacks at unlike stations
        let mut apart = two([1.0, 2.5], 1e-9);
        apart[1].t = [0.3; 2];
        let ats = read(apart).unwrap();
        assert!((ats[0] - apart[0].at).abs() < 1e-12 && (ats[1] - apart[1].at).abs() < 1e-12);
        // another trim, one rail twice, the other end, a contact
        let mut bad = [two([1.0; 2], 1e-9); 4];
        bad[0][1] = crossing(&b, 1, far, b.edge(far).unwrap().ends()[0], 1.0, 1e-9);
        bad[1][1].rail = 0;
        bad[2][1].end = 1;
        bad[3][1].contact = Some([0.0; 2]);
        for l in bad {
            assert_eq!(read(l), Err(RollRefusedWhy::NoArc), "{l:?}");
        }
    }

    /// Row `PF7282`: the room on a run is its own length between the crossings, bounds off: on
    /// a short run where the smaller of two setbacks alone fits, where another corner's round
    /// takes the other end, and on a run that comes back beside the corner, whose far end
    /// stands 0.2 from the odd edge's line with 20 of run between.
    #[test]
    fn a_run_s_room_is_its_own_length() {
        let b = block(10.0, 0.2, 5.0);
        let at = [
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [10.0, 0.2, 0.0],
            [0.0, 0.2, 0.0],
        ];
        let [e0, e1, e2, e3] = [0, 1, 2, 3].map(|i| between(&b, at[i], at[(i + 1) % 4]));
        let shared = |a: EdgeId, c: EdgeId| {
            let ends = b.edge(c).unwrap().ends();
            b.edge(a)
                .unwrap()
                .ends()
                .into_iter()
                .find(|v| ends.contains(v))
                .unwrap()
        };
        let (v, w) = (shared(e0, e3), shared(e2, e3));
        let odd = between(&b, at[0], [0.0, 0.0, 5.0]);
        let end = |e: EdgeId, from: VertexId, d: f64, within: f64| {
            let l = crossing(&b, 0, e, from, d, within);
            RunEnd {
                edge: e,
                at: l.at,
                point: l.point,
                within,
            }
        };
        let zone = 2.0 * crate::chain::accuracy(&b, b.edge(e0).unwrap());
        // round the block and back: 9 + 0.2 + 10, and the short side
        let one = |d: [f64; 2], within: f64| {
            rolled_at(
                v,
                odd,
                [vec![e0, e1, e2], vec![e3]],
                [end(e0, v, d[0], within), end(e3, v, d[1], within)],
            )
        };
        let c = one([1.0, 0.15], 0.0);
        let left = |found: &[RolledCorner], j: usize| run_left(&b, found, &found[0], j);
        let found = [c];
        assert!((left(&found, 0) - (19.2 - 3.0 * zone)).abs() < 1e-9);
        assert!((left(&found, 1) - (0.05 - zone)).abs() < 1e-9);
        // the larger setback takes the short run whole
        assert_eq!(left(&[one([1.0, 0.25], 0.0)], 1), 0.0);
        // a worse bound leaves less, never more
        assert!(left(&[one([1.0, 0.15], 0.01)], 1) < 0.05 - 0.009);
        assert_eq!(left(&[one([1.0, 0.15], 0.1)], 1), 0.0);
        // another corner's round takes the far end: both off, and nothing where they cross
        let other = |d: [f64; 2]| {
            rolled_at(
                w,
                odd,
                [vec![e2, e1, e0], vec![e3]],
                [end(e2, w, d[0], 0.0), end(e3, w, d[1], 0.0)],
            )
        };
        let both = [one([1.0, 0.05], 0.0), other([2.0, 0.1])];
        assert!((left(&both, 0) - (17.2 - 3.0 * zone)).abs() < 1e-9);
        assert!((left(&both, 1) - (0.05 - zone)).abs() < 1e-9);
        let crossed = [one([1.0, 0.15], 0.0), other([2.0, 0.1])];
        assert_eq!(left(&crossed, 1), 0.0);
        // past each other on another edge of the run
        let past = [
            rolled_at(
                v,
                odd,
                [vec![e0, e1, e2], vec![e3]],
                [end(e2, w, 3.0, 0.0), end(e3, v, 0.05, 0.0)],
            ),
            rolled_at(
                w,
                odd,
                [vec![e2, e1, e0], vec![e3]],
                [end(e0, v, 3.0, 0.0), end(e3, w, 0.05, 0.0)],
            ),
        ];
        assert_eq!(left(&past, 0), 0.0);
    }
}
