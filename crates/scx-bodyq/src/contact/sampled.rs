// Written for solidcorex. Apache-2.0. Ported from SolidCraft's
// `crates/kernel-solidcore/src/distance.rs` (`body_distance_from_mesh`, `settle`,
// `DistanceShape::features`, `project`, `on_face`; the cores' search is in `facing`).
//! The sampled arm of `DecisionSite::SeededNearest` (row PF4730, `Owed::SeededNearest`): the
//! nearest points of two bodies' faces found as SolidCraft's distance finds them with the pin,
//! from the caller's seeds (the nearest triangles of the display meshes) by alternating
//! projections, not by [`super::faces_contact`]'s certified search.
//!
//! For each of the nearest [`MAX_FACE_PAIRS`] seeded face pairs (one seed a pair, its nearest),
//! each side offers its face and the face's edges that pass within twice its chord of the
//! seed's point ([`features`]). Each pair of features not tried before is settled: from the
//! second side's seed point, the points are moved in turn to the nearest point of one feature
//! from the other ([`settle`]), up to [`MAX_ROUNDS`] rounds or until a round moves them less
//! than `1e-12` of the scale. Where the two run nearly side by side a small gap apart (a rod on
//! a plate, a shaft in its bore) those rounds hardly turn towards the nearest pair, so the pairs
//! of points at which the two features face each other are taken too, from their axes and
//! centres ([`facing`]; the pin's #33138, row PF6542). Which of those searches runs is read
//! from the two features' stored kinds, never from how the rounds ended: both kinds of pair
//! stand beside each other and the nearest on both faces wins. A pair with a free-form face or a
//! cone has neither: the rounds end too far near a contact and nothing gives it an axis to start
//! from, so both its points are moved at once, from the seed and from the faces' spans that lie
//! near each other ([`joint`], row PF6726). A face's nearest point is its surface's: a closed form on an
//! analytic surface ([`surface_foot`]), Newton from the last round's uv on a NURBS or procedural
//! one ([`Surface::point_near`], the first round from the certified foot, as the pin's first
//! projection has no hint); an edge's is [`super::onto_edge_at`]'s (its curve's foot inside its
//! interval, else the nearer end). A face point that settles off its face (its uv outside the
//! face's loops) is dropped: the least distance is then on a rim. So every edge of either face,
//! near the seed or not, is walked against the other face, and two edges near a seed along each
//! other, to where the distance is least ([`rims`], row PF7091): where the gap changes slowly
//! the rounds stay where they started, and the seeds, a chord off the faces, do not tell one
//! end of such a rim from the other. The nearest kept pair is the witness; one within `1e-12` of the scale ends the search (a contact).
//!
//! Nothing is proved: a minimum no seed leads to is missed, and a search may stop at a pair that
//! is only locally nearest. The witness points are points of the boundaries, so
//! their distance bounds the gap above; the bracket's lower end is 0. Owed: a certified lower
//! bound to the witness's distance (the Prove arm's search; since PF6170 it closes on a
//! continuum of equal distances too, a cope face coaxial with a tube, at some 200 times this
//! arm's time there).

use core::ops::ControlFlow;

use scx_brep::{Brep, Edge, Entity, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Bracket, Short, Surface};

use super::{
    BoundaryGap, ContactError, Ends, Foot, NearSeed, ROUND, Seeds, Witness, box_gap, onto_edge_at,
};
use crate::error::{BodyqDefect, BodyqError};
use crate::geom::surface_foot;

mod facing;
mod joint;
mod rims;

/// Most face pairs near the nearest seeds whose points are settled (the pin adapter's
/// `MAX_FACE_PAIRS`).
const MAX_FACE_PAIRS: usize = 128;

/// Most projection rounds for one pair of features (the pin adapter's `MAX_ROUNDS`).
const MAX_ROUNDS: usize = 400;

/// A round that moves both points less than this fraction of the scale has settled, and a
/// pair this near (as a fraction of the scale) is a contact that ends the search (the pin
/// adapter's `1e-12`).
const SETTLED: f64 = 1e-12;

/// A face or edge offered beside a seed.
#[derive(Clone, Copy)]
enum Feature<'a> {
    Face(Face<'a>),
    Edge(Edge<'a>),
}

/// The feature's entity, for the witness and the tried set.
fn entity(_: &Licence<'_>, f: Feature<'_>) -> Entity {
    match f {
        Feature::Face(face) => Entity::Face(face.id()),
        Feature::Edge(edge) => Entity::Edge(edge.id()),
    }
}

/// Where the last projection onto a feature landed: the start of the next.
#[derive(Clone, Copy, Default)]
struct Hint {
    uv: Option<Point2>,
    t: Option<f64>,
}

/// A point of a feature and the entity it lies on. With a uv it is a free foot on a face's
/// surface, which may lie outside the face's loops ([`on`]); without, it is known to be on its
/// entity: an edge's own point, or a rim's image on a face's boundary ([`rims`]).
#[derive(Clone, Copy)]
struct Near {
    point: Point3,
    entity: Entity,
    uv: Option<Point2>,
}

/// Which pairs of points the sampled arm takes.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Search {
    /// The settled pairs and those the features face each other at.
    Whole,
    /// The settled pairs alone: a test's control ([`super::faces_nearest_by_rounds`]), as the
    /// pin's `Search::RoundsOnly`.
    RoundsOnly,
}

/// The sampled arm (see the module note): the nearest pair the seeds settle to, between the
/// faces `fa` of `a` and `fb` of `b` (seeds on other faces are not read).
pub(super) fn nearest(
    licence: &Licence<'_>,
    (a, fa, b, fb, seeds): (&Brep, &[FaceId], &Brep, &[FaceId], &Seeds<'_>),
    how: Search,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<BoundaryGap>, ContactError> {
    let mut best: Option<(f64, Witness)> = None;
    let run = search(
        licence,
        (a, fa),
        (b, fb),
        seeds,
        how,
        &mut best,
        budget,
        stop,
    );
    let reached = found(licence, best)?;
    match run {
        Ok(()) => Ok(licence.unproved(reached)),
        Err(BodyqError::Exhausted { limit }) => Err(ContactError::Short {
            reached,
            why: Short::Exhausted(Exhausted { limit }),
        }),
        Err(BodyqError::Cancelled) => Err(ContactError::Short {
            reached,
            why: Short::Stopped,
        }),
        Err(e) => Err(ContactError::Query(e)),
    }
}

/// The gap the best pair gives: `[0, d]` with `d` its distance rounded up, or `[0, inf]`.
fn found(_: &Licence<'_>, best: Option<(f64, Witness)>) -> Result<BoundaryGap, ContactError> {
    let upper = best.map_or(f64::INFINITY, |(d, _)| d);
    let gap = Bracket::new(0.0, upper).ok_or(ContactError::Query(BodyqError::Defect(
        BodyqDefect::NoBoundary,
    )))?;
    Ok(BoundaryGap {
        gap,
        witness: best.map(|(_, w)| w),
    })
}

/// The search over the seeds, keeping the nearest pair in `best`.
#[allow(clippy::too_many_arguments)]
fn search(
    licence: &Licence<'_>,
    (a, fa): (&Brep, &[FaceId]),
    (b, fb): (&Brep, &[FaceId]),
    seeds: &Seeds<'_>,
    how: Search,
    best: &mut Option<(f64, Witness)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    let size = |r: &Brep| {
        r.bounding_box()
            .map_or(0.0, |x| (x.max() - x.min()).length())
    };
    let (size_a, size_b) = (size(a), size(b));
    let body_scale = size_a.max(size_b).max(1.0);
    // the nearest seed of each face pair, nearest first (then by face ids)
    let mut pairs: Vec<(f64, NearSeed)> = Vec::new();
    for s in seeds.pairs {
        if !fa.contains(&s.a.0) || !fb.contains(&s.b.0) {
            continue;
        }
        let d = s.a.1.distance(s.b.1);
        match pairs
            .iter_mut()
            .find(|(_, t)| t.a.0 == s.a.0 && t.b.0 == s.b.0)
        {
            Some(e) if d < e.0 => *e = (d, *s),
            Some(_) => {}
            None => pairs.push((d, *s)),
        }
    }
    pairs.sort_by(|x, y| {
        x.0.total_cmp(&y.0)
            .then(x.1.a.0.cmp(&y.1.a.0))
            .then(x.1.b.0.cmp(&y.1.b.0))
    });
    pairs.truncate(MAX_FACE_PAIRS);
    let contact = SETTLED * body_scale;
    let reach = |chord: f64, size: f64| 2.0 * chord + 1e-9 * size.max(1.0);
    let (reach_a, reach_b) = (reach(seeds.chord[0], size_a), reach(seeds.chord[1], size_b));
    let mut tried = std::collections::BTreeSet::new();
    let mut walked = std::collections::BTreeSet::new();
    for (far, s) in pairs {
        let (Some(face_a), Some(face_b)) = (a.face(s.a.0), b.face(s.b.0)) else {
            continue;
        };
        let xa = features(licence, face_a, s.a.1, reach_a, budget, stop)?;
        let xb = features(licence, face_b, s.b.1, reach_b, budget, stop)?;
        for &ka in &xa {
            for &kb in &xb {
                stop.check()?;
                if !tried.insert((entity(licence, ka), entity(licence, kb))) {
                    continue;
                }
                // perf: two stored cones a hair apart cost 3.1 times the rounds they replace
                // (29.0M instructions against 9.4M), which read 1.7e-3 too far there; splines cost
                // a third to a tenth.
                if how == Search::Whole && joint::takes(licence, ka, kb) {
                    let Some(pair) = joint::Joint::new(licence, ka, kb, body_scale, contact) else {
                        continue;
                    };
                    // The meshes' points are within their chords of the faces.
                    let [chord_a, chord_b] = seeds.chord;
                    let seeded = far + chord_a + chord_b;
                    let least = best.map_or(seeded, |(d, _)| d.min(seeded));
                    let mut take = |p, q| match keep(licence, (ka, p), (kb, q), contact, best) {
                        ControlFlow::Break(()) => ControlFlow::Break(()),
                        ControlFlow::Continue(()) => {
                            ControlFlow::Continue(best.map_or(seeded, |(d, _)| d))
                        }
                    };
                    let done =
                        joint::nearest(licence, &pair, s.b.1, least, &mut take, budget, stop)?;
                    if done.is_break() {
                        return Ok(());
                    }
                    continue;
                }
                let scale = body_scale.max(s.b.1.to_vec().length());
                let Some((p, q)) = settle(licence, ka, kb, s.b.1, scale, budget, stop)? else {
                    continue;
                };
                // The settled pair is kept before anything is spent on facing: a budget that
                // ends there still has it, and a contact needs no more.
                let mut take = |p, q| keep(licence, (ka, p), (kb, q), contact, best);
                if take(p, q).is_break() {
                    return Ok(());
                }
                if how == Search::RoundsOnly {
                    continue;
                }
                let faced =
                    facing::facing(licence, ka, kb, (p, q), body_scale, &mut take, budget, stop)?;
                if faced.is_break() {
                    return Ok(());
                }
                // Two edges near the seed that run side by side: the first walked along the second.
                if let (Feature::Edge(edge), Feature::Edge(_)) = (ka, kb) {
                    let wanted = best.map_or(f64::INFINITY, |(d, _)| d - contact);
                    let mut take =
                        |(p, q): rims::Pair| keep(licence, (ka, p), (kb, q), contact, best);
                    let end = rims::walk(
                        licence,
                        (edge, fa),
                        kb,
                        s.a.1,
                        (body_scale, wanted),
                        &mut take,
                        budget,
                        stop,
                    )?;
                    if end.is_break() {
                        return Ok(());
                    }
                }
            }
        }
        if how == Search::RoundsOnly {
            continue;
        }
        // Each face's whole rim against the other face, near the seed or not.
        let sides = [
            (face_a, s.a.1, face_b, true),
            (face_b, s.b.1, face_a, false),
        ];
        for (face, seed, other, first) in sides {
            let to = Feature::Face(other);
            let over = other.bounding_box();
            for u in face.uses() {
                let edge = u.edge();
                // an edge whose box is no nearer the other face's than the best pair, to the
                // settled width, holds no nearer one
                let apart = edge.bounding_box().zip(over).map(|(x, y)| box_gap(&x, &y));
                if best.is_some_and(|(d, _)| apart.is_some_and(|g| g >= d - contact))
                    || !walked.insert((first, edge.id(), other.id()))
                {
                    continue;
                }
                let wanted = best.map_or(f64::INFINITY, |(d, _)| d - contact);
                let rim = Feature::Edge(edge);
                let mut take = |(p, q): rims::Pair| {
                    if first {
                        keep(licence, (rim, p), (to, q), contact, best)
                    } else {
                        keep(licence, (to, q), (rim, p), contact, best)
                    }
                };
                let end = rims::walk(
                    licence,
                    (edge, if first { fa } else { fb }),
                    to,
                    seed,
                    (body_scale, wanted),
                    &mut take,
                    budget,
                    stop,
                )?;
                if end.is_break() {
                    return Ok(());
                }
            }
        }
    }
    Ok(())
}

/// Makes the pair `p` on `fa`, `q` on `fb` the best if it is nearer than the best and both lie
/// on their features; breaks off at one within `contact`.
fn keep(
    licence: &Licence<'_>,
    (fa, p): (Feature<'_>, Near),
    (fb, q): (Feature<'_>, Near),
    contact: f64,
    best: &mut Option<(f64, Witness)>,
) -> ControlFlow<()> {
    let d = up(licence, p.point, q.point);
    // Whether a point is on its face is the dear part: asked only of a nearer pair, as the pin
    // does.
    if best.is_some_and(|(e, _)| d >= e) || !on(licence, fa, p) || !on(licence, fb, q) {
        return ControlFlow::Continue(());
    }
    let foot = |n: Near| Foot {
        entity: n.entity,
        point: n.point,
    };
    *best = Some((
        d,
        Witness {
            a: foot(p),
            b: foot(q),
        },
    ));
    if p.point.distance(q.point) <= contact {
        ControlFlow::Break(())
    } else {
        ControlFlow::Continue(())
    }
}

/// The distance between two points rounded up, as the certified search's witnesses are.
fn up(_: &Licence<'_>, p: Point3, q: Point3) -> f64 {
    p.distance(q) * (1.0 + ROUND)
        + ROUND * (p.to_vec().max_dimension() + q.to_vec().max_dimension())
}

/// The features near seed point `p` of `face`: the face, and its edges that pass within
/// `reach` of `p` (the pin adapter reads the mesh's edge polylines; scx reads the edges' own
/// nearest points), each once.
fn features<'a>(
    _: &Licence<'_>,
    face: Face<'a>,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Feature<'a>>, BodyqError> {
    let mut out = vec![Feature::Face(face)];
    let mut seen = std::collections::BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        let Some((near, _)) = onto_edge_at(edge, p, None, &mut Ends::default(), budget, stop)?
        else {
            continue;
        };
        if near.point.distance(p) <= reach {
            out.push(Feature::Edge(edge));
        }
    }
    Ok(out)
}

/// Whether `n`, a point of `f`'s surface or edge, is on `f`: a face point inside or near the
/// face's loops, any point without a uv ([`Near`]).
fn on(_: &Licence<'_>, f: Feature<'_>, n: Near) -> bool {
    match (f, n.uv) {
        (Feature::Face(face), Some(uv)) => {
            matches!(face.contains_uv(uv), Some(UvSide::Inside | UvSide::Near))
        }
        _ => true,
    }
}

/// The nearest point of feature `f` to `p`, from the hint, which it moves on.
fn project(
    licence: &Licence<'_>,
    f: Feature<'_>,
    p: Point3,
    hint: &mut Hint,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near>, BodyqError> {
    match f {
        Feature::Face(face) => {
            let entity = entity(licence, f);
            let newton = matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_));
            let uv = match hint.uv {
                Some(start) if newton => {
                    budget.charge(1)?;
                    let Some(uv) = face
                        .surface()
                        .point_near(p, start, budget, stop)
                        .map_err(|e| BodyqError::of_surface(e, face.id()))?
                    else {
                        return Ok(None);
                    };
                    uv
                }
                _ => surface_foot(face, p, budget, stop)?.0,
            };
            hint.uv = Some(uv);
            let point = face.surface().point(uv);
            Ok(point.is_finite().then_some(Near {
                point,
                entity,
                uv: Some(uv),
            }))
        }
        Feature::Edge(edge) => {
            let Some((spot, t)) =
                onto_edge_at(edge, p, hint.t, &mut Ends::default(), budget, stop)?
            else {
                return Ok(None);
            };
            hint.t = t.or(hint.t);
            let super::On::Body(entity) = spot.on else {
                return Ok(None);
            };
            Ok(spot.point.is_finite().then_some(Near {
                point: spot.point,
                entity,
                uv: None,
            }))
        }
    }
}

/// Settles a pair of points on features `fa` (of the first body) and `fb` (of the second),
/// starting from `pb` near the second: the pin adapter's `settle`.
fn settle(
    licence: &Licence<'_>,
    fa: Feature<'_>,
    fb: Feature<'_>,
    pb: Point3,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Near, Near)>, BodyqError> {
    let (mut ha, mut hb) = (Hint::default(), Hint::default());
    let Some(mut q) = project(licence, fb, pb, &mut hb, budget, stop)? else {
        return Ok(None);
    };
    let Some(mut p) = project(licence, fa, q.point, &mut ha, budget, stop)? else {
        return Ok(None);
    };
    for _ in 0..MAX_ROUNDS {
        stop.check()?;
        let Some(q2) = project(licence, fb, p.point, &mut hb, budget, stop)? else {
            return Ok(None);
        };
        let Some(p2) = project(licence, fa, q2.point, &mut ha, budget, stop)? else {
            return Ok(None);
        };
        let moved = p2.point.distance(p.point).max(q2.point.distance(q.point));
        (p, q) = (p2, q2);
        if moved <= SETTLED * scale {
            break;
        }
    }
    Ok(p.point.distance(q.point).is_finite().then_some((p, q)))
}
