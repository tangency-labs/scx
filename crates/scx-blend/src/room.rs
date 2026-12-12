// Written for solidcorex. Apache-2.0.
//! Row `BL40`, the room check: a round or chamfer whose face reaches past a thin wall into
//! the cavity behind it is refused by name ([`BreaksThrough`]), not built.
//!
//! **What breaks through.** A convex round removes the region between its face and the edge
//! it rounds; a concave one adds the region between its face and its edge. Where that region
//! holds part of the body's boundary other than the supports (the corner of a hollow behind a
//! 2 mm wall), the new face runs through the cavity: the face, as built on its rails and ribs,
//! passes through the faces that bound the cavity, and the "body" crosses itself. No valid
//! body is the blend the caller asked for there: the round would have to open the cavity (a
//! slot along the edge), a change of topology no round makes. So the test is the truth
//! criterion itself, on the blended body: **a new face (a blend face or a setback fill face)
//! that crosses a face it shares no vertex with is a break-through.** Rounds of one pass that
//! fill each other's way are judged together for free: a concave round of the same pass that
//! fills the hollow's corner is a face of the body checked, so the outer round's arc lies in
//! material and nothing crosses (#1668's R7 pair builds; with R8 outside and R1 inside, the
//! outer arc dips into the inside round's ball and crosses its face, and is refused).
//!
//! **Neighbours** (row `BL28`). A blend face's section could also cut the interior of a face
//! it shares a vertex with and that is not one of its supports (an end face, a face across a
//! rail's end), while both rails stay on their supports: a self-crossing body. The draft
//! rules this out before the room check: a round's end is the traced intersection of the
//! round with its end face (rows `BL14h`, `BL7p`), certified on both surfaces, and an end
//! face the trace cannot follow as one graph over the rib is refused
//! ([`crate::GeomError::RibNeedsGeneral`]). That rib may still cross the end face's other
//! edges: those blends are cut at the creases instead ([`crate::end_fits`], row `PF819`). No case
//! reached such a cut (80 `BL28` as built: slots, holes, steps and corners made by one pass
//! or two each built or were refused earlier by name). So it is an invariant, not a
//! refusal: debug builds ask each neighbour pair the certified crossing test (at most
//! `NEIGHBOUR_WORK` units each) and assert that none crosses; release builds do not ask.
//! The supports (the faces across the blend face's edges whose surface is a support's) are
//! not asked: the blend face is tangent to them along its rails by construction. Nor are
//! the faces the same pass made (a neighbouring round, a corner's fill): they are built to
//! meet the blend face along what they share, and their tangent contact is what the
//! crossing test leaves undecided at the most work. A fill face keeps the vertex rule above.
//!
//! **Loops left outside** (row `PF677`). A hole's mouth that lies whole in the strip a blend
//! takes off a face is met by no rail, so the trimmed face would keep its loop outside its
//! own boundary. The crossing test above does not see it where the hole's wall and the blend
//! are a pair it leaves undecided. So each face across a new face's edges is asked directly
//! ([`swallowed`]): a loop the blend does not bound must start in the region the loops it
//! bounds enclose ([`FaceRecord::contains_uv`], certified); one proved outside is refused
//! as [`InsertError::Consumed`]. A loop a rail crosses is found so too where its first vertex
//! is past the rail (a chamfer that reaches under a lip's corner: the rim face was left with
//! two loops that cross, its volume right by their signs). A face with one loop, or none but the blend's, is not read.
//!
//! **Cost.** Each new face's box against the body's box tree ([`Brep::faces_meeting`]); a face
//! that shares no vertex with the new face goes to `scx_check`'s certified crossing test
//! ([`scx_check::faces_cross_pairs`], `CF3`/`CF4`). In debug builds a neighbour of a blend
//! face goes there only when the half-space test does not part them first ([`apart`]): where
//! either face is a plane and the other's box lies within the pair's coincidence of one
//! closed side of it (an end face square to a straight round, the usual case), no crossing
//! past the coincidence is possible and the pair is not asked. A neighbour pair that is
//! asked gets at most `NEIGHBOUR_WORK` (2048 units): a round that ends on a curved end face
//! (a blend net, a NURBS face) can take the crossing test far longer than the round itself.
//!
//! **The fit.** For a circular round of constant radius between two planes along a line (the
//! cylinder face), the section is the same at every station, and each part of the boundary
//! it meets that is parallel to the spine is a point or a circle in the section: a line edge
//! (a point `q`) of a crossed face is uncovered once the arc passes it, `|C(r) - q| = r`, and a
//! cylinder face of the same axis direction with the cavity inside it (a concave round's ball)
//! is cut once the arc reaches inside it, `|C(r) - c| = r - rho`. The ball's centre runs
//! straight out of the edge, `C(r) = E + r d` with `d = (m0 + m1) / (1 + m0.m1)` from the two
//! planes' normals toward the ball, so each is a quadratic in `r` and its larger root is the
//! size at which the arc reaches that obstacle. [`BreaksThrough::fit`] is the least such
//! root under the asked radius when every crossed face is a plane parallel or square to the
//! spine or such a cylinder: every size below it keeps clear of every obstacle found. Any
//! other crossed face, size or section gives no fit (`None`), not a guess.
//!
//! **Pairs across a partner round** (row `NP1`): a new face and a face it shares no vertex
//! with, where a face of the same pass shares an edge with each (a turn's round, the other
//! round of the turn, and that round's side face). They are built to meet within a round's
//! width of each other, so they share at most `NEIGHBOUR_WORK` (2048 units) each on average,
//! as neighbour pairs do. On 851 `arc-and-upright` the turn's torus ends 0.003 mm
//! off the upright's plane, and the test took 15 million units (28 s) to settle that the two
//! do not cross. Every other far pair is asked as before, from the pass's whole budget.
//!
//! **Not decided here.** A pair the crossing test leaves undecided is not a refusal (the
//! blend is built, as before the check); a cavity wholly inside the region a round takes, with
//! no face crossing the new face, is not seen (a void shell left outside the body).

use core::fmt;
use std::collections::BTreeSet;

use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Face, FaceId, FaceRecord, FaceSide, LoopRecord, UseGeom,
    UvSide, VertexId,
};
use scx_check::{CheckError, Finding};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Section, Size};

use crate::{InsertError, MadeBlend, MadeFace, MadeFill};

/// The new face that breaks through.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Breaker {
    /// A blend face: the input body's edge it rounds and the ask it answers.
    Round {
        /// The edge (as [`MadeFace::edge`]).
        edge: EdgeId,
        /// The ask (an index into the asks given).
        ask: usize,
    },
    /// A face of a setback corner's fill.
    Fill {
        /// The corner's vertex (as [`MadeFill::vertex`]).
        vertex: VertexId,
    },
}

impl fmt::Display for Breaker {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Round { .. } => "the blend face of an edge",
            Self::Fill { .. } => "a face of a setback corner's fill",
        })
    }
}

/// A round, chamfer or fill whose new face runs through the cavity behind a wall (module
/// docs): the blended body would cross itself.
#[derive(Debug, Clone, PartialEq)]
pub struct BreaksThrough {
    by: Breaker,
    at: Point3,
    depth: Length,
    fit: Option<Length>,
}

impl BreaksThrough {
    /// This crossing with its round's ask read by `given` (an ask index of the asks given
    /// where the blend ran on fewer, [`crate::blend_with`]).
    pub(crate) fn ask_as(&mut self, given: impl FnOnce(usize) -> usize) {
        if let Breaker::Round { ask, .. } = &mut self.by {
            *ask = given(*ask);
        }
    }

    /// The new face that breaks through.
    #[must_use]
    pub const fn by(&self) -> Breaker {
        self.by
    }

    /// A point of the crossing.
    #[must_use]
    pub const fn at(&self) -> Point3 {
        self.at
    }

    /// How far the crossing runs into both faces (the certified lower bound).
    #[must_use]
    pub const fn depth(&self) -> Length {
        self.depth
    }

    /// The radius at which the round reaches the cavity, where it has a closed form (module
    /// docs): every smaller radius keeps clear of what it crosses. `None` where no closed
    /// form is claimed.
    #[must_use]
    pub const fn fit(&self) -> Option<Length> {
        self.fit
    }
}

/// The most work the crossing test spends on one neighbour pair (row `BL28`, module docs).
const NEIGHBOUR_WORK: u64 = 2048;

/// Whether the faces `a` and `b` are proved not to cross past their coincidence by a plane
/// between them (module docs): one of them is a plane, and the other's box, shrunk by the
/// margin it was grown by, lies within the pair's coincidence `allowed` of one closed side of
/// it. The face then reaches no further than `allowed` past the plane, so whatever it meets
/// of the plane's face is a contact within the tolerance every operation intersects them to
/// (the crossing test's strip rule), never a crossing.
fn apart(body: &Brep, a: Face<'_>, b: Face<'_>) -> bool {
    let res = body.resolution();
    let acc = |f: Face<'_>| f.accuracy().unwrap_or(Accuracy::ZERO);
    let allowed = coincident(res, acc(a), acc(b)).mm();
    let side = |p: Face<'_>, q: Face<'_>| {
        let Surface::Plane(plane) = p.surface() else {
            return false;
        };
        let o = plane.point(Point2::new(0.0, 0.0));
        let Some([lo, hi]) = shrunk_span(body, q, o, plane.normal(Point2::new(0.0, 0.0)).as_vec())
        else {
            return false;
        };
        lo >= -allowed || hi <= allowed
    };
    side(a, b) || side(b, a)
}

/// How far face `q` reaches from `o` along `normal`, `[low, high]` (as many lengths as
/// `normal` is long): its box's span ([`Extent3d::span_along`]) shrunk by the margin
/// [`Face::bounding_box`] grew it by (the face's rim records and the body's resolution), less
/// a rounding of the projection's arithmetic. The face lies between the two; `None` where it
/// has no box.
///
/// [`Extent3d::span_along`]: scx_num::extent3d::Extent3d::span_along
pub(crate) fn shrunk_span(body: &Brep, q: Face<'_>, o: Point3, normal: Vec3) -> Option<[f64; 2]> {
    let bx = q.bounding_box()?;
    let [lo, hi] = bx.span_along(o, normal);
    let reach = [bx.min(), bx.max(), o]
        .iter()
        .flat_map(|p| p.to_array().map(f64::abs))
        .fold(1.0, f64::max);
    // `Face::bounding_box` grows by the face's rim (its accuracy, its edges' and their end
    // vertices' records), not by the face's accuracy alone: taking back only the latter left
    // a recorded rim edge's growth in the box (PF2329, research 98).
    let rim = q.rim_accuracy().unwrap_or(Accuracy::ZERO);
    let grown = rim.length().mm() + body.resolution().zone().mm() - 64.0 * f64::EPSILON * reach;
    Some([lo + grown, hi - grown])
}

/// The faces across a blend face's edges that lie on one of its supports' surfaces: the two
/// a rolled ball rests on, or the edge roll's one ([`MadeBlend::OnEdge`]; its rim edge is no
/// support's surface).
fn supports(face: Face<'_>, m: &MadeFace) -> BTreeSet<FaceId> {
    let on: &[scx_surface::blend::Support] = match m.blend() {
        MadeBlend::Rolled(b) => b.supports(),
        MadeBlend::OnEdge(e) => core::slice::from_ref(e.support()),
    };
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .flat_map(|u| u.edge().uses())
        .map(scx_brep::Use::face)
        .filter(|f| f.id() != face.id() && on.iter().any(|s| s.surface() == f.surface()))
        .map(Face::id)
        .collect()
}

/// The faces across an edge of `face`.
fn across(face: Face<'_>) -> BTreeSet<FaceId> {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .flat_map(|u| u.edge().uses())
        .map(scx_brep::Use::face)
        .map(Face::id)
        .filter(|&f| f != face.id())
        .collect()
}

/// The vertices of a face's loops.
fn vertices(face: Face<'_>) -> BTreeSet<VertexId> {
    face.loops()
        .flat_map(|l| l.uses().map(|u| u.start().id()))
        .collect()
}

/// Whether `face` has a loop outside the region its other loops bound, where `new` holds the
/// faces a blend made across it (module docs, **Loops left outside**). A loop whose place the
/// enclosures do not decide is taken to be inside.
fn swallowed(face: Face<'_>, new: &BTreeSet<FaceId>) -> bool {
    if face.loops().len() < 2 {
        return false;
    }
    let (blended, rest): (Vec<_>, Vec<_>) = face.loops().partition(|l| {
        l.uses()
            .any(|u| u.edge().fins().any(|f| new.contains(&f.face)))
    });
    if blended.is_empty() || rest.is_empty() {
        return false;
    }
    let bounded = |loops: Vec<LoopRecord>| {
        let rec = face.record();
        FaceRecord::new(rec.surface.clone(), rec.sides, loops)
    };
    let by_blend = bounded(blended.iter().map(|l| l.record().clone()).collect());
    rest.iter().any(|l| {
        let Some(u) = l.uses().next() else {
            return false;
        };
        let at = match &u.record().geom {
            UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
            UseGeom::Point(p) => *p,
        };
        // loops that bound a region only with another (two rings of a tube with no seam) are
        // asked with every loop but this one
        let side = by_blend.contains_uv(at).or_else(|| {
            let others = face.loops().filter(|o| o.index() != l.index());
            bounded(others.map(|o| o.record().clone()).collect()).contains_uv(at)
        });
        side == Some(UvSide::Outside)
    })
}

/// The room check of one pass (module docs) on its blended body `out`, whose new faces are
/// `made` and `fills`', with `changes` from the pass's body to `out`.
///
/// # Errors
///
/// [`InsertError::Consumed`] for a loop left outside its face, and [`breaks`]' errors.
pub(crate) fn room(
    out: &Brep,
    changes: &Changes,
    made: &[MadeFace],
    fills: &[MadeFill],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let made_ids: BTreeSet<FaceId> = made
        .iter()
        .map(MadeFace::face)
        .chain(fills.iter().flat_map(|f| f.faces().iter().copied()))
        .collect();
    let beside: BTreeSet<FaceId> = made_ids
        .iter()
        .filter_map(|&id| out.face(id))
        .flat_map(across)
        .filter(|f| !made_ids.contains(f))
        .collect();
    for face in beside.into_iter().filter_map(|f| out.face(f)) {
        if swallowed(face, &made_ids) {
            return Err(InsertError::Consumed {
                face: face.id(),
                loops: face.loops().len(),
            });
        }
    }
    breaks(out, changes, made, fills, budget, stop)
}

/// The crossing half of [`room`]: whether a new face of `out` breaks through a wall. Asked
/// alone of a trim that is not the result (`insert`'s `no_room`), where a loop left outside
/// its face is what the crease trim is for.
///
/// # Errors
///
/// [`InsertError::BreaksThrough`] for a proved crossing (the lowest pair in `scx_check`'s
/// order), [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn breaks(
    out: &Brep,
    changes: &Changes,
    made: &[MadeFace],
    fills: &[MadeFill],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut new: Vec<(FaceId, Breaker)> = made
        .iter()
        .map(|m| {
            (
                m.face(),
                Breaker::Round {
                    edge: m.edge(),
                    ask: m.ask(),
                },
            )
        })
        .collect();
    for f in fills {
        new.extend(
            f.faces()
                .iter()
                .map(|&id| (id, Breaker::Fill { vertex: f.vertex() })),
        );
    }
    let made_ids: BTreeSet<FaceId> = new.iter().map(|&(id, _)| id).collect();
    let mut pairs = BTreeSet::new();
    // (new face, neighbour) pairs asked under row BL28, in debug builds only: everything of
    // that row sits behind `cfg!(debug_assertions)`, so a release build runs BL40's check alone
    let mut neighbours = BTreeSet::new();
    // the faces this pass made, which BL28 does not ask of each other: its rounds and fills,
    // and the faces it created otherwise (a corner's faces, row PT67g'c), less the pieces of
    // a face it cut
    let fresh: BTreeSet<FaceId> = if cfg!(debug_assertions) {
        let pieces: BTreeSet<FaceId> = changes
            .faces
            .split
            .iter()
            .flat_map(|s| s.pieces.iter().copied())
            .collect();
        new.iter()
            .map(|&(id, _)| id)
            .chain(
                changes
                    .faces
                    .created
                    .iter()
                    .map(|&(id, _)| id)
                    .filter(|id| !pieces.contains(id)),
            )
            .collect()
    } else {
        BTreeSet::new()
    };
    for &(id, by) in &new {
        let Some(face) = out.face(id) else {
            continue;
        };
        let Some(bx) = face.bounding_box() else {
            continue;
        };
        let near = vertices(face);
        let on = match by {
            Breaker::Round { .. } if cfg!(debug_assertions) => made
                .iter()
                .find(|m| m.face() == id)
                .map(|m| supports(face, m)),
            Breaker::Round { .. } | Breaker::Fill { .. } => None,
        };
        for other in out.faces_meeting(bx) {
            let o = other.id();
            if o == id || other.bounding_box().is_none() {
                continue;
            }
            if other
                .loops()
                .any(|l| l.uses().any(|u| near.contains(&u.start().id())))
            {
                let Some(on) = &on else {
                    continue;
                };
                if on.contains(&o) || fresh.contains(&o) || apart(out, face, other) {
                    continue;
                }
                neighbours.insert((id, o));
            }
            pairs.insert((id.min(o), id.max(o)));
        }
    }
    if pairs.is_empty() {
        return Ok(());
    }
    let lift = |e| match e {
        CheckError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
        _ => InsertError::Stopped,
    };
    let (near, far): (Vec<_>, Vec<_>) = if cfg!(debug_assertions) {
        pairs
            .into_iter()
            .partition(|&(a, b)| neighbours.contains(&(a, b)) || neighbours.contains(&(b, a)))
    } else {
        (Vec::new(), pairs.into_iter().collect())
    };
    // a pair across a partner round shares at most `NEIGHBOUR_WORK` on average (module docs,
    // row NP1); every other far pair is asked as before
    let partnered = |a: FaceId, b: FaceId| {
        out.face(a).is_some_and(|fa| {
            across(fa)
                .intersection(&made_ids)
                .any(|&y| out.face(y).is_some_and(|fy| across(fy).contains(&b)))
        })
    };
    let (partners, far): (Vec<_>, Vec<_>) = far.into_iter().partition(|&(a, b)| {
        (made_ids.contains(&a) && partnered(a, b)) || (made_ids.contains(&b) && partnered(b, a))
    });
    let (mut found, _undecided) =
        scx_check::faces_cross_pairs(out, &far, budget, stop).map_err(lift)?;
    if !partners.is_empty() {
        let cap = NEIGHBOUR_WORK
            .saturating_mul(partners.len() as u64)
            .min(budget.remaining());
        let mut share = Budget::new(cap);
        let (more, _undecided) =
            scx_check::faces_cross_pairs(out, &partners, &mut share, stop).map_err(lift)?;
        // the share is at most what was left, so this charge fits
        let _ = budget.charge(share.used());
        found.extend(more);
    }
    if !near.is_empty() {
        // row BL28's pairs share at most `NEIGHBOUR_WORK` each (module docs)
        let cap = NEIGHBOUR_WORK
            .saturating_mul(near.len() as u64)
            .min(budget.remaining());
        let mut share = Budget::new(cap);
        let (more, _undecided) =
            scx_check::faces_cross_pairs(out, &near, &mut share, stop).map_err(lift)?;
        // the share is at most what was left, so this charge fits
        let _ = budget.charge(share.used());
        debug_assert!(
            !more.iter().any(|f| matches!(f, Finding::FacesCross { .. })),
            "row BL28: a blend face cuts a neighbour that is not its support: {more:?}"
        );
    }
    // the partner pairs' findings come after the others': back into pair order, as
    // `scx_check` lists one call's
    found.sort_by_key(|f| match f {
        Finding::FacesCross { a, b, .. } => Some((*a, *b)),
        _ => None,
    });
    let crossed: Vec<(FaceId, FaceId, Point3, f64)> = found
        .iter()
        .filter_map(|f| match f {
            Finding::FacesCross {
                a,
                b,
                witness,
                depth,
                ..
            } => Some((*a, *b, *witness, depth.lower())),
            _ => None,
        })
        .collect();
    let breaker = |id: FaceId| new.iter().find(|(f, _)| *f == id).map(|&(_, b)| b);
    let Some((face, by, at, depth)) = crossed.iter().find_map(|&(a, b, at, depth)| {
        breaker(a)
            .map(|by| (a, by, at, depth))
            .or_else(|| breaker(b).map(|by| (b, by, at, depth)))
    }) else {
        return Ok(());
    };
    let across: Vec<FaceId> = crossed
        .iter()
        .filter_map(|&(a, b, _, _)| {
            if a == face {
                Some(b)
            } else if b == face {
                Some(a)
            } else {
                None
            }
        })
        .collect();
    let fit = made
        .iter()
        .find(|m| m.face() == face)
        .and_then(|m| fit(out, m, &across));
    Err(InsertError::BreaksThrough(Box::new(BreaksThrough {
        by,
        at,
        depth: Length::from_mm(depth),
        fit: fit.map(Length::from_mm),
    })))
}

/// A unit normal of an analytic face's surface at its uv origin.
fn normal_at_origin(s: &Surface) -> Option<Vec3> {
    match s {
        Surface::Plane(p) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
        Surface::Cylinder(c) => Some(c.normal(Point2::new(0.0, 0.0)).as_vec()),
        _ => None,
    }
}

/// The section's closed-form fit of a circular round between planes (module docs), against
/// the faces it crosses.
fn fit(out: &Brep, m: &MadeFace, across: &[FaceId]) -> Option<f64> {
    const SQUARE: f64 = 1e-9;
    // a round between two planes only: the edge roll's ball rests on one face and an edge
    // ([`MadeBlend::OnEdge`]), which this closed form does not read
    let MadeBlend::Rolled(blend) = m.blend() else {
        return None;
    };
    let (Size::Constant(r), Section::Circle) = (blend.size(), blend.section()) else {
        return None;
    };
    let r = r.mm();
    let face = out.face(m.face())?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return None;
    };
    let t = cyl.frame().z().as_vec();
    let o = cyl.frame().origin();
    let mut ms = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (m, s) in ms.iter_mut().zip(blend.supports().iter()) {
        let Surface::Plane(_) = s.surface() else {
            return None;
        };
        *m = normal_at_origin(s.surface())? * s.side().sign();
    }
    let [m0, m1] = ms;
    let c = m0.dot(m1);
    if !c.is_finite() || 1.0 + c <= SQUARE {
        return None;
    }
    let d = (m0 + m1) * (1.0 / (1.0 + c));
    let a = d.dot(d) - 1.0;
    if !a.is_finite() || a <= SQUARE {
        return None;
    }
    let e = o - d * r;
    // the face's run along the spine
    let along: Vec<f64> = vertices(face)
        .into_iter()
        .filter_map(|v| out.vertex(v).map(|v| (v.point() - o).dot(t)))
        .collect();
    let lo = along.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = along.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let flat = |v: Vec3| v - t * v.dot(t);
    // the larger root of `a x^2 + 2 b x + k = 0`
    let root = |b: f64, k: f64| {
        let disc = b * b - a * k;
        (disc >= 0.0).then(|| (-b + disc.sqrt()) / a)
    };
    let inside = |q: Point3| ms.iter().all(|m| (q - e).dot(*m) > 0.0);
    let mut best: Option<f64> = None;
    let mut take = |x: Option<f64>| {
        if let Some(x) = x
            && x < r
            && x > 0.0
        {
            best = Some(best.map_or(x, |b: f64| b.min(x)));
        }
    };
    for &id in across {
        let f = out.face(id)?;
        let n = normal_at_origin(f.surface())?;
        match f.surface() {
            Surface::Plane(_) if n.dot(t).abs() > 1.0 - SQUARE => continue,
            Surface::Plane(_) if n.dot(t).abs() < SQUARE => {}
            Surface::Cylinder(k) if k.frame().z().as_vec().dot(t).abs() > 1.0 - SQUARE => {
                // the cavity inside it: the material lies away from the axis
                let p = k.point(Point2::new(0.0, 0.0));
                let solid_front = f.shell(FaceSide::Front).region().is_solid();
                let into = if solid_front { n } else { n * -1.0 };
                let centre = k.frame().origin();
                if into.dot(flat(centre - p)) >= 0.0 || !inside(centre) {
                    return None;
                }
                let rho = k.radius().mm();
                let w = flat(e - centre);
                take(root(w.dot(d) + rho, w.dot(w) - rho * rho));
            }
            _ => return None,
        }
        // its line edges along the spine, within the face's run: points of the section
        for l in f.loops() {
            for u in l.uses() {
                let edge = u.edge();
                let EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval,
                } = edge.shape()
                else {
                    continue;
                };
                let dir = line.direction();
                if flat(dir).length() > SQUARE * dir.length() {
                    continue;
                }
                let ends = [interval.min(), interval.max()].map(|s| (line.point(s) - o).dot(t));
                if ends[0].max(ends[1]) <= lo || ends[0].min(ends[1]) >= hi {
                    continue;
                }
                let q = line.point(interval.mid());
                if !inside(q) {
                    continue;
                }
                let w = flat(e - q);
                take(root(w.dot(d), w.dot(w)));
            }
        }
    }
    best
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made;
    use std::sync::Arc;

    /// A 10 mm block with its least corner at `at`.
    fn block(at: f64) -> Brep {
        let frame = Frame::new(Point3::new(at, at, at), Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, [10.0; 3].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    /// The face of `body` whose box is flat at `at` along `axis` (0, 1, 2 for x, y, z).
    fn flat_at(body: &Brep, axis: usize, at: f64) -> Face<'_> {
        let near = |v: f64| (v - at).abs() < 1e-2;
        body.faces()
            .find(|f| {
                f.bounding_box().is_some_and(|b| {
                    near(b.min().to_array()[axis]) && near(b.max().to_array()[axis])
                })
            })
            .unwrap_or_else(|| panic!("face at {at} along {axis}"))
    }

    /// PF2329 (research 98): a face's box is grown by its rim's records, so the box taken
    /// back to the face is less that growth, not less the face's own accuracy alone. The
    /// top and the side y = 0 of a 10 mm block, their shared edge recorded 1e-3: each lies
    /// on one side of the other's plane, as with no record; the side y = 5 of a block at
    /// (5, 5, 5) crosses the top's plane and the top crosses its plane: not apart.
    #[test]
    fn a_rim_record_is_taken_back_off_the_face_box() {
        let plain = block(0.0);
        let (top, side) = (flat_at(&plain, 2, 10.0), flat_at(&plain, 1, 0.0));
        assert!(apart(&plain, top, side), "no record");
        let shared = top
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.uses().any(|u| u.face().id() == side.id()))
            .unwrap();
        let mut d = plain.edit();
        d.edge_mut(shared.id()).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let (body, _) = d.finish(&Document::default()).unwrap();
        let (top, side) = (flat_at(&body, 2, 10.0), flat_at(&body, 1, 0.0));
        assert!(
            side.rim_accuracy().is_some_and(|a| a.length().mm() >= 1e-3),
            "the side's rim holds the record"
        );
        assert!(apart(&body, top, side), "the shared edge recorded 1e-3");
        let moved = block(5.0);
        assert!(
            !apart(&body, top, flat_at(&moved, 1, 5.0)),
            "faces across each other's planes"
        );
    }
}
