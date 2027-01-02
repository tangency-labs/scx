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
//! edges: those blends are cut at the creases instead ([`crate::end_fits`], row `PF819`). So
//! these pairs are not asked here, in any build. Debug builds asked them until row `PF13345`,
//! and none ever crossed; it made a blend cost more work there than in a release build, so a
//! limit that was enough in one was not in the other. `tests/neighbour.rs` asks them of what is
//! built ([`scx_check::faces_cross`]).
//!
//! **Loops left outside** (row `PF677`). A hole's mouth that lies whole in the strip a blend
//! takes off a face is met by no rail, so the trimmed face would keep its loop outside its
//! own boundary. The crossing test above does not see it where the hole's wall and the blend
//! are a pair it leaves undecided. So each face across a new face's edges is asked directly
//! ([`swallowed`]): a loop the blend does not bound must lie in the region the loops it
//! bounds enclose ([`FaceRecord::contains_uv`], certified); one with its first vertex or an edge's middle
//! proved outside, past the zone from the rails, is refused
//! as [`InsertError::Consumed`]. A loop a rail crosses is found so too where such a point
//! is past the rail (a chamfer that reaches under a lip's corner: the rim face was left with
//! two loops that cross, its volume right by their signs). A mouth that touches a rail from the
//! strip is refused before it is joined to the rail's loop (row `PF7372`, the insert's
//! `beyond_rail`): here it would be one loop, and not seen. A face with one loop, or none but the blend's, is not read.
//!
//! **Cost.** Each new face's box against the body's box tree ([`Brep::faces_meeting`]); a face
//! that shares no vertex with the new face goes to `scx_check`'s certified crossing test
//! ([`scx_check::faces_cross_pairs`], `CF3`/`CF4`).
//!
//! **The fit.** For a circular round of constant radius between two planes along a line (the
//! cylinder face), the section is the same at every station, and each part of the boundary
//! it meets that is parallel to the spine is a point or a circle in the section: a line edge
//! (a point `q`) of a crossed face is uncovered once the arc passes it, `|C(r) - q| = r`, and a
//! cylinder face of the same axis direction with the cavity inside it (a concave round's ball)
//! is cut once the arc reaches inside it, `|C(r) - c| = r - rho`. The ball's centre runs
//! straight out of the edge, `C(r) = E + r d` with `d = (m0 + m1) / (1 + m0.m1)` from the two
//! planes' normals toward the ball, so each is a quadratic in `r` and its larger root is the
//! size at which the arc reaches that obstacle. [`BreaksThrough::opens`] is the least such
//! root under the asked radius when every crossed face is a plane parallel or square to the
//! spine or such a cylinder: every size below it keeps clear of every obstacle found. Any
//! other crossed face, size or section gives no fit (`None`), not a guess. The bound is open
//! (at it the arc touches the obstacle), so the size named, [`BreaksThrough::fit`], is that
//! root less the pin's fit margin ([`crate::plan::FIT_MARGIN`] accuracies of the round's
//! rails; the pin's `refuse_blends_breaking_through`, which notes the size its
//! `creation_band_breaks_through` finds less `fit_margin`, row PF4725).
//!
//! **Walls a round grows** (row `PF7422`). A round run on past its edge's end into a bore grows
//! the bore's wall into the strip it fills. What lies in that strip (a solid loose in the bore,
//! or an arm of the part itself that reaches into it) crosses that wall and not the round. So
//! the faces across a round's edges are asked too, against every face in their own boxes that
//! shares no vertex with them ([`grown_pairs`]). The round's box does not say where they grew:
//! what is filled reaches the sharp edge, which the round's face leaves, by `(sqrt 2 - 1) r`
//! for a square corner seen along its bisector. A pair a plane parts ([`apart`]) crosses
//! nowhere and is not asked. A crossing is the round's, named only where no new face crosses
//! anything itself. A pair the test leaves undecided is not proved clear: the blend is built
//! and owes [`Owed::CrossPairs`] on the wall.
//!
//! **Pairs across a partner round** (row `NP1`): a new face and a face it shares no vertex
//! with, where a face of the same pass shares an edge with each (a turn's round, the other
//! round of the turn, and that round's side face). They are built to meet within a round's
//! width of each other, so they share at most `PARTNER_WORK` (2048 units) each on average,
//! so that their cost is bounded. On 851 `arc-and-upright` the turn's torus ends 0.003 mm
//! off the upright's plane, and the test took 15 million units (28 s) to settle that the two
//! do not cross. Every other far pair is asked as before, from the pass's whole budget.
//!
//! **Not decided here.** A pair the crossing test leaves undecided is not a refusal (the
//! blend is built, as before the check; a grown wall's pair is owed). What a pair may take does not
//! depend on what is left of the caller's budget: one that does not pay for it all has run out
//! ([`InsertError::Exhausted`], row `PF13345`). A cavity or a loose solid wholly inside the region a
//! round takes crosses no face: its place is asked of the finished blend ([`crate::nested`],
//! row PF7378).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, Face, FaceId, FaceRecord, FaceSide, LoopRecord,
    Region, RegionId, UseGeom, UvSide, VertexId,
};
use scx_check::{CheckError, Finding, Undecided, Why};
use scx_curve::{Curve, CurveError, Inversion};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{DecisionSite, Owed};
use scx_num::domain::ParamDomain;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::March;
use scx_surface::blend::{RailError, Section, Size};
use scx_surface::{Flaw, Surface};

use crate::{InsertError, MadeBlend, MadeCorner, MadeFace, PlanError, TraceError};

mod rings;
mod wall;
pub(crate) use rings::Meter;
use rings::{Passed, inside_out};
use wall::Wall;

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
        /// The corner's vertex (as [`MadeCorner::vertex`]).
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
    opens: Option<Length>,
    fit: Option<Length>,
}

impl BreaksThrough {
    /// One of the round of `edge`, for a test of what it names.
    #[cfg(test)]
    pub(crate) const fn of_round(edge: EdgeId, ask: usize) -> Self {
        Self {
            by: Breaker::Round { edge, ask },
            at: Point3::ORIGIN,
            depth: Length::ZERO,
            opens: None,
            fit: None,
        }
    }

    /// This crossing with its round's ask read by `given` (an ask index of the asks given
    /// where the blend ran on fewer, [`crate::blend_with`]).
    pub(crate) fn ask_as(&mut self, given: impl FnOnce(usize) -> usize) {
        if let Breaker::Round { ask, .. } = &mut self.by {
            *ask = given(*ask);
        }
    }

    /// This crossing with its round's edge read by `to` (the pick an edge of a cut body is a piece of); a
    /// fill names a vertex, which no cut changes.
    pub(crate) fn edge_as(&mut self, to: impl FnOnce(EdgeId) -> EdgeId) {
        match &mut self.by {
            Breaker::Round { edge, .. } => *edge = to(*edge),
            Breaker::Fill { .. } => {}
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

    /// How far the crossing runs into both faces (the certified lower bound); zero where a
    /// round built whole by a Boolean opened the hollow ([`opened`], row PF5554), which
    /// measures no depth.
    #[must_use]
    pub const fn depth(&self) -> Length {
        self.depth
    }

    /// The radius at which the round reaches the cavity, where it has a closed form (module
    /// docs): every smaller radius keeps clear of what it crosses. `None` where no closed
    /// form is claimed.
    #[must_use]
    pub const fn opens(&self) -> Option<Length> {
        self.opens
    }

    /// The largest radius named as fitting: [`Self::opens`] less the pin's fit margin
    /// ([`crate::plan::FIT_MARGIN`] accuracies of the round's rails, module docs), since the
    /// bound is open. `None` where no closed form is claimed.
    #[must_use]
    pub const fn fit(&self) -> Option<Length> {
        self.fit
    }
}

/// Row PF5554: the break-through of a convex round built whole by a Boolean (`B \\ W`: the
/// crease trim, [`crate::crease`], and the kept outline, [`crate::outline`]) into air that
/// material kept apart from the round's own. The Boolean takes everything in the region `W`,
/// so where `W` reaches past a wall into another void (a hollow sealed inside the part, or,
/// for an edge inside a sealed cavity, the outside or a second cavity) the result is built
/// with the two joined, and the crossing test above finds nothing to cross (the region's
/// faces are new). A round asked on faces that fit is refused there ([`room`]: its new face
/// crosses the wall); one wider than a face beside it is refused alike here, as the pin
/// refuses both (`section_breaks_through`).
///
/// The round's own air is the non-solid region on the far side of the picked edge's faces
/// (the outside for an outer edge, the cavity for an edge inside one): the air `W` is added
/// to. The faces opened are read off the Boolean: a face of `at` that `changes` changed
/// ([`touched`]: replaced, split, removed or merged into a survivor) and that bounds a
/// non-solid region other than the round's
/// own. Faces of the round's own air change as rounding needs (the support and end faces, a
/// lip's wall inside its own cavity) and open nothing. `None` where no other region is
/// reached.
///
/// `at` is the body the Boolean was applied to (`changes` is its edit to `out`), and both the
/// walls and the round's own air are read on it: after earlier steps (the crease's earlier
/// rounds, its flattened faces) its faces are not `body`'s, and a wall made by an earlier step
/// is a wall all the same (review 1218zz33). `edge` is the picked edge of `body`, the body the
/// round was asked on, and the refusal names it; `so_far` is the edit from `body` to `at`
/// (`None`: `at` is `body`). The round's own air is read off what the picked edge and its two
/// faces went to in `at` ([`scx_brep::EntityChanges::kept`]: a piece held only by a later
/// merge's survivor among them, row PF5617). Where none of them is left (the lineage does not resolve), it is read
/// off what the faces around the picked edge's air in `body` went to (that air is the
/// outside, or a cavity no earlier step joined to other air, since such a step is refused
/// here); where nothing at all is left, the outside.
///
/// The refusal names the round of `edge` (ask `ask`) and a point of the opening (the vertex of
/// an opened face's piece in `out` nearest the edge). For a circular round of constant radius
/// `radius` along a line edge between two planes, the size at which the plain round's section
/// reaches the faces opened ([`section_fit`]) is named where its feet at that size still lie
/// on their faces (below it the round is the plain one, which keeps clear of them), less the
/// pin's fit margin; otherwise (or where the picked edge went to other than one edge of `at`)
/// no size is claimed. The Boolean proves the opening but measures no depth into the faces:
/// none is claimed (zero).
pub(crate) fn opened(
    body: &Brep,
    (at, so_far): (&Brep, Option<&Changes>),
    (edge, ask): (EdgeId, usize),
    radius: Option<f64>,
    out: &Brep,
    changes: &Changes,
) -> Option<InsertError> {
    // the asks are checked against `body` before any step: its picked edge is there
    let picked = body.edge(edge)?;
    // what an entity of `body` went to in `at`
    let faces_now = |f: FaceId| -> Vec<FaceId> {
        so_far
            .map_or_else(|| vec![f], |c| c.faces.kept(f))
            .into_iter()
            .filter(|g| at.face(*g).is_some())
            .collect()
    };
    let edges_now: Vec<EdgeId> = so_far
        .map_or_else(|| vec![edge], |c| c.edges.kept(edge))
        .into_iter()
        .filter(|e| at.edge(*e).is_some())
        .collect();
    // the non-solid regions of `at` on either side of `faces`
    let airs = |faces: &mut dyn Iterator<Item = FaceId>| -> BTreeSet<RegionId> {
        faces
            .filter_map(|id| at.face(id))
            .flat_map(|f| {
                FaceSide::BOTH
                    .into_iter()
                    .map(move |side| f.shell(side).region())
            })
            .filter(|r| !r.is_solid())
            .map(Region::id)
            .collect()
    };
    let supports: Vec<FaceId> = picked.uses().map(|u| u.face().id()).collect();
    let mut witnesses: BTreeSet<FaceId> = supports.iter().flat_map(|f| faces_now(*f)).collect();
    witnesses.extend(
        edges_now
            .iter()
            .filter_map(|e| at.edge(*e))
            .flat_map(|e| e.uses().map(|u| u.face().id()).collect::<Vec<_>>()),
    );
    // the round's own air: the non-solid side of the picked edge's faces (the outside when
    // the edge has none, as for an edge on a sheet)
    let mut air = if witnesses.is_empty() {
        // unresolved lineage: the air around the picked edge in `body`, through its faces
        let first: BTreeSet<RegionId> = supports
            .iter()
            .filter_map(|f| body.face(*f))
            .flat_map(|f| FaceSide::BOTH.map(|side| f.shell(side).region()))
            .filter(|r| !r.is_solid())
            .map(Region::id)
            .collect();
        let mut air: BTreeSet<RegionId> = first
            .iter()
            .copied()
            .filter(|r| *r == RegionId::OUTSIDE)
            .collect();
        let around: Vec<FaceId> = body
            .faces()
            .filter(|f| {
                FaceSide::BOTH.into_iter().any(|side| {
                    let r = f.shell(side).region().id();
                    r != RegionId::OUTSIDE && first.contains(&r)
                })
            })
            .map(Face::id)
            .collect();
        air.extend(airs(&mut around.iter().flat_map(|f| faces_now(*f))));
        air
    } else {
        airs(&mut witnesses.iter().copied())
    };
    if air.is_empty() {
        air.insert(RegionId::OUTSIDE);
    }
    // a wall of other air: one side bounds a non-solid region other than the round's own
    let walls_a_hollow = |id: FaceId| {
        at.face(id).is_some_and(|f| {
            FaceSide::BOTH.into_iter().any(|side| {
                let r = f.shell(side).region();
                !r.is_solid() && !air.contains(&r.id())
            })
        })
    };
    let mut opened: Vec<FaceId> = touched(changes).filter(|id| walls_a_hollow(*id)).collect();
    opened.sort_unstable();
    opened.dedup();
    if opened.is_empty() {
        return None;
    }
    // a point of the opening: the vertex of an opened face's piece nearest the picked edge
    // (its line; a collapsed edge, its point)
    let (line, mid) = match picked.shape() {
        EdgeShape::Curve { curve, interval } => (Some(curve), curve.point(interval.mid())),
        EdgeShape::Collapsed => (None, picked.start().point()),
    };
    let pieces = out.faces().filter(|g| {
        opened.contains(&g.id())
            || changes.faces.origins(g.id()).is_some_and(|from| {
                from.iter()
                    .any(|o| matches!(o, scx_brep::Origin::Face(x) if opened.contains(x)))
            })
    });
    let near_edge = |p: Point3| match line {
        Some(Curve::Line(l)) => {
            let d = l.direction();
            let w = p - mid;
            let n = d.length();
            if n > 0.0 {
                (w - d * (w.dot(d) / (n * n))).length()
            } else {
                w.length()
            }
        }
        _ => (p - mid).length(),
    };
    let point = pieces
        .flat_map(|g| g.uses().map(|u| u.start().point()).collect::<Vec<_>>())
        .min_by(|a, b| near_edge(*a).total_cmp(&near_edge(*b)))
        .unwrap_or(mid);
    // read on `at`, where the opened faces are, along what the picked edge went to there
    let now = match edges_now.as_slice() {
        [one] => Some(*one),
        _ => None,
    };
    let fit = radius
        .zip(now)
        .and_then(|(r, e)| Some((straight(at, e, r)?, e)))
        .and_then(|(s, e)| {
            let x = section_fit(at, &s, &opened)?;
            feet_on(at, e, &s, x).then_some(x)
        });
    // the pin's `fit_margin`: a thousand of the rounded edge's tolerances
    let margin = crate::chain::accuracy(body, picked).max(body.resolution().zone().mm())
        * crate::plan::FIT_MARGIN;
    Some(InsertError::BreaksThrough(Box::new(BreaksThrough {
        by: Breaker::Round { edge, ask },
        at: point,
        depth: Length::ZERO,
        opens: fit.map(Length::from_mm),
        fit: fit.map(|o| Length::from_mm((o - margin).max(0.0))),
    })))
}

/// The faces of an edit's input that it replaced, split, removed or merged into a survivor
/// (`absorbed`, not listed as removed: losing a face to a merge changes it, review 1218zz82):
/// the faces a step changed, as [`opened`] and the crease's checks read them.
pub(crate) fn touched(changes: &Changes) -> impl Iterator<Item = FaceId> + '_ {
    let f = &changes.faces;
    f.replaced
        .iter()
        .map(|(id, _)| *id)
        .chain(f.split.iter().map(|s| s.from))
        .chain(f.removed.iter().copied())
        .chain(f.merged.iter().flat_map(|m| m.absorbed.iter().copied()))
}

/// The plain round of radius `r` on the line edge `edge` of `body` between two planes, as
/// [`section_fit`] reads it; `None` for any other edge.
fn straight(body: &Brep, edge: EdgeId, r: f64) -> Option<Straight> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = e.shape()
    else {
        return None;
    };
    let len = l.direction().length();
    if len.is_nan() || len <= 0.0 {
        return None;
    }
    let t = l.direction() * (1.0 / len);
    let start = l.point(interval.min());
    let mut into = Vec::with_capacity(2);
    for fin in e.fins() {
        let face = body.face(fin.face)?;
        let Surface::Plane(p) = face.surface() else {
            return None;
        };
        let n = p.normal(Point2::new(0.0, 0.0)).as_vec();
        // toward the ball: into the material
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        into.push(if solid_front { n } else { n * -1.0 });
    }
    let [m0, m1] = <[Vec3; 2]>::try_from(into).ok()?;
    let far = (l.point(interval.max()) - start).dot(t);
    Some(Straight {
        edge: start,
        along: t,
        into: [m0, m1],
        radius: r,
        run: [far.min(0.0), far.max(0.0)],
    })
}

/// Whether the plain round of `s`'s section at size `x` has both feet on their faces of
/// `edge` (proved inside each face's region), at the middle of the edge.
fn feet_on(body: &Brep, edge: EdgeId, s: &Straight, x: f64) -> bool {
    let Some(d) = toward_ball(s.into) else {
        return false;
    };
    let Some(e) = body.edge(edge) else {
        return false;
    };
    let mid = s.edge + s.along * (0.5 * (s.run[0] + s.run[1]));
    let centre = mid + d * x;
    e.fins().all(|fin| {
        let Some(face) = body.face(fin.face) else {
            return false;
        };
        let Surface::Plane(p) = face.surface() else {
            return false;
        };
        let n = p.normal(Point2::new(0.0, 0.0)).as_vec();
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        let m = if solid_front { n } else { n * -1.0 };
        let foot = centre - m * x;
        let o = p.frame().origin();
        let w = foot - o;
        let uv = Point2::new(w.dot(p.frame().x().as_vec()), w.dot(p.frame().y().as_vec()));
        face.contains_uv(uv) == Some(UvSide::Inside)
    })
}

/// The most work, on average, the crossing test spends on a pair across a partner round (row
/// `NP1`, module docs).
const PARTNER_WORK: u64 = 2048;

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
/// faces a blend made across it and `zone` is the body's (module docs, **Loops left outside**).
/// A seam's edges bound nothing: the seam wraps the wall, so no blend takes it whole, and where a
/// rail crosses it the cut that follows ([`scx_brep::seam::cut_across_holes`]) leaves out its
/// pieces in the strip, a torus's corner too (row `PF7087`). A slit is asked as any loop.
/// Asked are the start of the loop's first edge that is no seam and the middle of each of its edges: one proved outside,
/// and further than the zone from every edge the blend bounds the face by, puts the loop
/// outside (row `PF7372`: a mouth touching the contact line may have any of its points there,
/// its first vertex too, which says nothing of its side). A middle is asked of a curve the face
/// uses once alone; a pole has no place in the chart. A point is asked in the wall's domain
/// where that moves it by no more than `zone` ([`held`]): a mouth that starts on the wall's seam,
/// `-2e-14` where the net begins at 0, was outside every region of it (row `PF9237`). A loop
/// whose place the enclosures do not decide is taken to be inside.
///
/// # Errors
///
/// A spent budget and a stop, from the distances.
fn swallowed(
    face: Face<'_>,
    new: &BTreeSet<FaceId>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if face.loops().len() < 2 {
        return Ok(false);
    }
    let (blended, rest): (Vec<_>, Vec<_>) = face.loops().partition(|l| {
        l.uses()
            .any(|u| u.edge().fins().any(|f| new.contains(&f.face)))
    });
    if blended.is_empty() || rest.is_empty() {
        return Ok(false);
    }
    let bounded = |loops: Vec<LoopRecord>| {
        let rec = face.record();
        FaceRecord::new(rec.surface.clone(), rec.sides, loops)
    };
    let by_blend = bounded(blended.iter().map(|l| l.record().clone()).collect());
    let rec = face.record();
    // Count once, including all uses of slit and seam edges. Reading every
    // loop again for each probe makes a partially selected plate quadratic.
    let mut counts = BTreeMap::<EdgeId, usize>::new();
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        *counts.entry(u.edge).or_default() += 1;
    }
    let uses_of = |e: EdgeId| counts.get(&e).copied().unwrap_or_default();
    let seam = |e: EdgeId| uses_of(e) == 2 && !scx_brep::seam::is_slit(&rec.surface, &rec.loops, e);
    for l in &rest {
        // loops that bound a region only with another (two rings of a tube with no seam) are
        // asked with every loop but this one
        let mut with_others = None;
        for (i, u) in l.uses().filter(|u| !seam(u.edge().id())).enumerate() {
            let once = uses_of(u.edge().id()) == 1;
            let told = once && matches!(u.edge().shape(), EdgeShape::Curve { .. });
            let (start, middle) = match &u.record().geom {
                UseGeom::Pcurve { curve, interval } => (
                    curve.point(interval.min()),
                    told.then(|| curve.point(interval.mid())),
                ),
                UseGeom::Point(p) => (*p, None),
            };
            let ats = (i == 0).then_some(start).into_iter().chain(middle);
            for at in ats {
                let at = held(face.surface(), at, zone);
                let side = by_blend.contains_uv(at).or_else(|| {
                    // Only an undecided place needs the remaining loops.
                    // Keep the original loop order for the winding test.
                    let all = with_others.get_or_insert_with(|| {
                        let others = face.loops().filter(|o| o.index() != l.index());
                        bounded(others.map(|o| o.record().clone()).collect())
                    });
                    all.contains_uv(at)
                });
                if side == Some(UvSide::Outside)
                    && !beside(face.surface().point(at), &blended, new, zone, budget, stop)?
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// `at`, a point of a face's own loop, held in the bounded ends of its surface's domain where
/// that is proved to move it by no more than `zone` in space: a loop along a net's side may stand
/// past it by a rounding, where every point reads as outside. A point further past, or whose move
/// has no enclosure, is on the surface's continuation and stays.
// perf: PF9223: one jet's enclosure over a box of a rounding's width, only for a point past the domain
fn held(surface: &Surface, at: Point2, zone: f64) -> Point2 {
    let domain = surface.domain();
    let hold = |d: &ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        _ => x,
    };
    let to = Point2::new(hold(&domain.u, at.x), hold(&domain.v, at.y));
    if to != at && surface.displacement(at, to).is_some_and(|d| d <= zone) {
        to
    } else {
        at
    }
}

/// Whether `p` lies within `zone` of an edge between one of `loops` and a face of `new`.
fn beside(
    p: Point3,
    loops: &[scx_brep::Loop<'_>],
    new: &BTreeSet<FaceId>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for u in loops.iter().flat_map(|l| l.uses()) {
        let edge = u.edge();
        if !edge.fins().any(|f| new.contains(&f.face)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let foot = match curve.invert_within(p, Some(interval), budget, stop) {
            Ok(Inversion::Inside(f) | Inversion::Outside(f)) => f.point,
            Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => continue,
        };
        if (p - foot).length() <= zone {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The room check of one pass (module docs) on its blended body `out`, whose new faces are
/// `made` and the fills of `corners`.
///
/// # Errors
///
/// [`InsertError::Consumed`] for a loop left outside its face, and [`breaks`]' errors.
pub(crate) fn room(
    out: &Brep,
    made: &[MadeFace],
    corners: &[MadeCorner],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), InsertError> {
    let made_ids: BTreeSet<FaceId> = made
        .iter()
        .map(MadeFace::face)
        .chain(crate::made_corner::fill_faces(corners))
        .collect();
    let beside: BTreeSet<FaceId> = made_ids
        .iter()
        .filter_map(|&id| out.face(id))
        .flat_map(across)
        .filter(|f| !made_ids.contains(f))
        .collect();
    let zone = out.resolution().zone().mm();
    for face in beside.into_iter().filter_map(|f| out.face(f)) {
        if swallowed(face, &made_ids, zone, budget, cx.stop)? {
            return Err(InsertError::Consumed {
                face: face.id(),
                loops: face.loops().len(),
            });
        }
        match inside_out(
            face,
            made,
            &made_ids,
            zone,
            &mut Meter::new(budget, cx.stop),
        )? {
            Passed::None => {}
            Passed::Refused(e) => return Err(e),
            Passed::Doubt => {
                cx.scratch
                    .rest_on_at(Owed::RimsApart, Some(Entity::Face(face.id())));
            }
        }
    }
    let mut flats = wall::Flats::default();
    for m in made.iter().filter(|m| chord(m).is_some()) {
        crate::insert::spend(budget, cx.stop)?;
        let Some(face) = out.face(m.face()) else {
            continue;
        };
        if let Some(t) = creased(m, face, budget)? {
            let cause = TraceError::Rail {
                edge: m.edge(),
                cause: RailError::KnotLine { t: [t, t] },
            };
            let ask = m.ask();
            return Err(InsertError::Plan(PlanError::Trace { ask, cause }));
        }
        match wall::wall(
            out,
            face,
            zone,
            &mut flats,
            &mut Meter::new(budget, cx.stop),
        )? {
            Wall::Stands => {}
            Wall::Gone => return Err(InsertError::too_large(m.edge(), 0.0)),
            Wall::Doubt => {
                cx.scratch
                    .rest_on_at(Owed::ChamferWall, Some(Entity::Face(face.id())));
            }
        }
    }
    breaks(out, made, corners, budget, cx)
}

/// The most work the crossing test spends on one pair of a chamfer and a wall it was held at (row
/// PF11295): these are few, and a pair left open is a debt on the result. Two that touch
/// at a point take the most. The check counts the boxes its bands only look at too (row PF9430), on
/// average about 2 % more units for the same work: a chamfer's pair that took 64,951 takes 66,298.
const WALL_WORK: u64 = (1 << 16) + (1 << 12);

/// What [`cross_beside`] found.
#[derive(Debug, Default)]
pub(crate) struct Beside {
    /// The first pair proved to cross: its made face, and where.
    pub(crate) crossed: Option<(FaceId, Point3)>,
    /// The made face of each pair the test left open at its own cap, each once.
    pub(crate) open: Vec<FaceId>,
}

/// Whether a pair of `pairs`, a made face and a face beside it, is proved to cross. The pairs share
/// at most [`WALL_WORK`] each on average; one that this leaves open is listed, one that
/// what is left of `budget` cuts short is the budget's end.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]. What was asked before either is paid.
pub(crate) fn cross_beside(
    out: &Brep,
    pairs: &[(FaceId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside, InsertError> {
    let mut beside = Beside::default();
    let mut own = WALL_WORK.saturating_mul(pairs.len() as u64);
    for &(made, wall) in pairs {
        crate::insert::spend(budget, stop)?;
        // the share is the same whatever is left, so a pair ends at its own cap or at the budget's end
        let mut share = budget.part(own);
        let asked = scx_check::faces_cross_pairs(out, &[(made, wall)], &mut share, stop);
        // a charge that fails is recorded, so it leaves more charged than the share holds
        let used = share.charged().min(own);
        own -= used;
        let Some((found, undecided)) = settled(asked, used, budget)? else {
            beside.open.push(made);
            continue;
        };
        if let Some(at) = found.iter().find_map(|f| match f {
            Finding::FacesCross { witness, .. } => Some(*witness),
            _ => None,
        }) {
            beside.crossed = Some((made, at));
            return Ok(beside);
        }
        if undecided.iter().any(|u| left_open(u).is_some()) {
            beside.open.push(made);
        }
    }
    beside.open.sort_unstable();
    beside.open.dedup();
    Ok(beside)
}

/// The size of the chamfer `m` is the face of; `None` for any other section.
fn chord(m: &MadeFace) -> Option<&Size> {
    match m.blend() {
        MadeBlend::Rolled(b) if b.section() == Section::Chord => Some(b.size()),
        _ => None,
    }
}

/// The knot at which the face of a chamfer by a radius creases (row `PF11724`): the ball's foot
/// turns where a wall's curvature jumps, and the chord with it, inside one face. An arc, tangent to
/// the wall at its foot, does not.
// perf: PF11724: for a chamfer by a radius alone, a read of its net's knots; iso lines only at a
// knot repeated its degree
fn creased(m: &MadeFace, face: Face<'_>, budget: &mut Budget) -> Result<Option<f64>, InsertError> {
    if !matches!(chord(m), Some(Size::Constant(_))) {
        return Ok(None);
    }
    let Some(net) = face.surface().net() else {
        return Ok(None);
    };
    // its knots are no more than its poles and its degrees
    budget.charge(1 + net.points().points().len() as u64)?;
    Ok(match scx_surface::crease(net) {
        Some(Flaw::Crease { knot, .. }) => Some(knot),
        _ => None,
    })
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
    made: &[MadeFace],
    corners: &[MadeCorner],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), InsertError> {
    let stop = cx.stop;
    let new = new_faces(made, corners);
    let made_ids: BTreeSet<FaceId> = new.iter().map(|&(id, _)| id).collect();
    let mut pairs = BTreeSet::new();
    for &(id, _) in &new {
        let Some(face) = out.face(id) else {
            continue;
        };
        let Some(bx) = face.bounding_box() else {
            continue;
        };
        let near = vertices(face);
        for other in out.faces_meeting(bx) {
            let o = other.id();
            if o == id || other.bounding_box().is_none() {
                continue;
            }
            if other
                .loops()
                .any(|l| l.uses().any(|u| near.contains(&u.start().id())))
            {
                continue;
            }
            pairs.insert((id.min(o), id.max(o)));
        }
    }
    let grown = grown_pairs(out, &new, &made_ids);
    pairs.extend(grown.keys());
    if pairs.is_empty() {
        return Ok(());
    }
    // a pair across a partner round shares at most `PARTNER_WORK` on average (module docs,
    // row NP1); every other far pair is asked as before
    let partnered = |a: FaceId, b: FaceId| {
        out.face(a).is_some_and(|fa| {
            across(fa)
                .intersection(&made_ids)
                .any(|&y| out.face(y).is_some_and(|fy| across(fy).contains(&b)))
        })
    };
    let (partners, far): (Vec<_>, Vec<_>) = pairs.into_iter().partition(|&(a, b)| {
        (made_ids.contains(&a) && partnered(a, b)) || (made_ids.contains(&b) && partnered(b, a))
    });
    // the decision site RoomCross (row PF3871): under `Proofs::Sample` the far and partner
    // pairs are asked with the general intersector's sampled march (the pin's span test, no
    // span proved), and whatever is decided from them is marked; the pin has no room check
    // at all, so its marcher is the nearest pin method. Prove and Defer ask them proved.
    let (mut found, open) = if far.is_empty() && partners.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        let asked = cx.fork_decision(
            DecisionSite::RoomCross,
            &mut *budget,
            |_, budget| far_crossings(out, &far, &partners, March::PROVED, budget, stop),
            |_, lic, budget| sampled::far_crossings(lic, out, &far, &partners, budget, stop),
        )?;
        cx.settle(asked, None)
    };
    // a wall a round grew is clear of what lies beside it only where that is proved
    for pair in &open {
        if let Some(&(wall, _)) = grown.get(pair) {
            cx.defer_at(Owed::CrossPairs, Some(Entity::Face(wall)));
        }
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
    // a new face's own crossing is named first: it says the size it opens at, a grown wall's
    // does not
    let own = crossed.iter().find_map(|&(a, b, at, depth)| {
        breaker(a)
            .map(|by| (a, by, at, depth))
            .or_else(|| breaker(b).map(|by| (b, by, at, depth)))
    });
    let walls = || {
        crossed
            .iter()
            .find_map(|&(a, b, at, depth)| grown.get(&(a, b)).map(|&(_, by)| (a, by, at, depth)))
    };
    let Some((face, by, at, depth)) = own.or_else(walls) else {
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
    let opens = opens_at(out, made, face, &across);
    Err(refusal(out, (face, by), at, depth, opens))
}

/// The refusal of the blend of `edge` (ask `ask`) that would take some of a wall of other air, met at `at`,
/// told before anything is cut ([`crate::straight_on`]): no depth is measured and no size named.
pub(crate) fn reached(edge: EdgeId, ask: usize, at: Point3) -> InsertError {
    InsertError::BreaksThrough(Box::new(BreaksThrough {
        by: Breaker::Round { edge, ask },
        at,
        depth: Length::ZERO,
        opens: None,
        fit: None,
    }))
}

/// The faces a blend made, its rounds' and its fills', each with what it is the face of.
pub(crate) fn new_faces(made: &[MadeFace], corners: &[MadeCorner]) -> Vec<(FaceId, Breaker)> {
    let rounds = made.iter().map(|m| {
        let by = Breaker::Round {
            edge: m.edge(),
            ask: m.ask(),
        };
        (m.face(), by)
    });
    let filled = corners.iter().filter(|c| c.is_filled()).flat_map(|f| {
        let by = Breaker::Fill { vertex: f.vertex() };
        f.faces().iter().map(move |&id| (id, by))
    });
    rounds.chain(filled).collect()
}

/// The size at which the round of the new face `face` reaches the faces `across` ([`fit`]).
fn opens_at(out: &Brep, made: &[MadeFace], face: FaceId, across: &[FaceId]) -> Option<f64> {
    let m = made.iter().find(|m| m.face() == face)?;
    fit(out, m, across)
}

/// The refusal of the new face `face`, met at `at` to a depth of `depth`, the wall reached from
/// the size `opens`.
fn refusal(
    out: &Brep,
    (face, by): (FaceId, Breaker),
    at: Point3,
    depth: f64,
    opens: Option<f64>,
) -> InsertError {
    // the pin's `fit_margin`: a thousand of the rounded edge's tolerances, here its rails'
    let margin = || {
        out.face(face).map_or(0.0, |f| {
            f.uses()
                .map(|u| crate::chain::accuracy(out, u.edge()))
                .fold(out.resolution().zone().mm(), f64::max)
        }) * crate::plan::FIT_MARGIN
    };
    InsertError::BreaksThrough(Box::new(BreaksThrough {
        by,
        at,
        depth: Length::from_mm(depth),
        opens: opens.map(Length::from_mm),
        fit: opens.map(|o| Length::from_mm((o - margin()).max(0.0))),
    }))
}

/// The refusal of a blend that has a cavity or a loose solid wholly in what it takes or fills
/// ([`crate::nested`]): `first` and `rest` the blended skin's new faces, `at` a point of what was
/// reached and `reached` its walls. It names the round that reaches them first by the closed
/// form ([`fit`]); where none has one, the new face whose box is nearest `at`, with no size.
pub(crate) fn swallows(
    out: &Brep,
    made: &[MadeFace],
    (first, rest): ((FaceId, Breaker), &[(FaceId, Breaker)]),
    at: Point3,
    reached: &[FaceId],
) -> InsertError {
    let key = |new: (FaceId, Breaker)| {
        let opens = opens_at(out, made, new.0, reached);
        let far = out
            .face(new.0)
            .and_then(Face::bounding_box)
            .map_or(f64::INFINITY, |b| b.min_distance_to_point(at));
        (new, opens, far)
    };
    let (new, opens, _) = rest.iter().fold(key(first), |best, &new| {
        let this = key(new);
        let nearer = match (this.1, best.1) {
            (Some(a), Some(b)) => a < b,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (None, None) => this.2 < best.2,
        };
        if nearer { this } else { best }
    });
    refusal(out, new, at, 0.0, opens)
}

/// The pairs of a face across an edge of a round of `new` and a face the pass did not make that
/// may cross it: in its box (every face, where it has none) and with no vertex of it, unless
/// they are proved apart (module docs, **Walls a round grows**). Lower face first, each with the
/// face the round grew and the round.
fn grown_pairs(
    out: &Brep,
    new: &[(FaceId, Breaker)],
    made: &BTreeSet<FaceId>,
) -> BTreeMap<(FaceId, FaceId), (FaceId, Breaker)> {
    let mut pairs = BTreeMap::new();
    let mut seen = BTreeSet::new();
    // perf: PF7422: once for each face beside a round, a box query over that face, and the
    // crossing test for each face there that is apart from it and not parted by a plane
    for &(id, by) in new {
        let Some(face) = out.face(id).filter(|_| matches!(by, Breaker::Round { .. })) else {
            continue;
        };
        for wall in across(face).into_iter().filter(|f| !made.contains(f)) {
            let Some(beside) = out.face(wall).filter(|_| seen.insert(wall)) else {
                continue;
            };
            let near = vertices(beside);
            let mut ask = |other: Face<'_>| {
                let b = other.id();
                if wall != b
                    && !made.contains(&b)
                    && vertices(other).is_disjoint(&near)
                    && !apart(out, beside, other)
                {
                    pairs
                        .entry((wall.min(b), wall.max(b)))
                        .or_insert((wall, by));
                }
            };
            match beside.bounding_box() {
                Some(bx) => out.faces_meeting(bx).for_each(&mut ask),
                None => out.faces().for_each(&mut ask),
            }
        }
    }
    pairs
}

/// What [`far_crossings`] found, and the far pairs it left undecided.
type Crossings = (Vec<Finding>, Vec<(FaceId, FaceId)>);

/// The pair `u` leaves undecided, and whether for the budget it was asked with
/// ([`Why::Exhausted`]: a larger one grants it more).
pub(crate) fn left_open(u: &Undecided) -> Option<((FaceId, FaceId), bool)> {
    match *u {
        Undecided::FacesCross { a, b, why, .. } | Undecided::ShellsTouch { a, b, why, .. } => {
            Some(((a, b), why == Why::Exhausted))
        }
        Undecided::SsiRefused { a, b, .. } | Undecided::FacesTangent { a, b, .. } => {
            Some(((a, b), false))
        }
        _ => None,
    }
}

/// The crossings of the far pairs `far` and the partner pairs `partners` (at most
/// `PARTNER_WORK` each on average, module docs, row NP1) of `out`, asked with the general
/// intersector's march `march`: the far pairs' findings, then the partner pairs'; and the pairs
/// of `far` left undecided.
///
/// What a pair may take does not depend on what is left of `budget`, so the answer is the same on
/// every budget that pays for it; one that does not is the budget's end, whatever was found before.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
fn far_crossings(
    out: &Brep,
    far: &[(FaceId, FaceId)],
    partners: &[(FaceId, FaceId)],
    march: March,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossings, InsertError> {
    let mut ask = |pairs: &[(FaceId, FaceId)], most: u64| {
        let mut share = budget.part(most);
        let asked = scx_check::faces_cross_pairs_marched(out, pairs, march, &mut share, stop);
        settled(asked, share.charged(), budget)?
            .ok_or(InsertError::Exhausted(Exhausted { limit: most }))
    };
    let (mut found, undecided) = ask(far, u64::MAX)?;
    let open = undecided
        .iter()
        .filter_map(left_open)
        .map(|(pair, _)| pair)
        .collect();
    if !partners.is_empty() {
        let most = PARTNER_WORK.saturating_mul(partners.len() as u64);
        found.extend(ask(partners, most)?.0);
    }
    Ok((found, open))
}

/// What a search `asked` on a share of `budget` found, the `used` units of the share charged to `budget`
/// whatever became of it. `None` where the share ended and `budget` pays for it.
///
/// # Errors
///
/// A stop, before a budget that ran out beside it; then the budget's end.
fn settled<T>(
    asked: Result<T, CheckError>,
    used: u64,
    budget: &mut Budget,
) -> Result<Option<T>, InsertError> {
    let paid = budget.charge(used);
    match asked {
        Ok(found) => {
            paid?;
            Ok(Some(found))
        }
        Err(CheckError::Exhausted { .. }) => {
            paid?;
            Ok(None)
        }
        Err(e) => Err(lift(e)),
    }
}

/// The crossing test's refusal as the room check's.
pub(crate) fn lift(e: CheckError) -> InsertError {
    match e {
        CheckError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
        _ => InsertError::Stopped,
    }
}

/// The sampled arm of the decision site `RoomCross` (row PF3871): the only way the room check
/// asks its pairs with the sampled march.
mod sampled {
    use scx_brep::{Brep, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};
    use scx_ssi::general::March;

    use crate::InsertError;

    /// [`super::far_crossings`] with the general intersector's sampled march: each traced
    /// branch taken by the pin's span test (`SurfaceIntersector::trace_curve`), none proved.
    pub(super) fn far_crossings(
        lic: &Licence<'_>,
        out: &Brep,
        far: &[(FaceId, FaceId)],
        partners: &[(FaceId, FaceId)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unproved<super::Crossings>, InsertError> {
        super::far_crossings(out, far, partners, March::sampled(lic), budget, stop)
            .map(|f| lic.unproved(f))
    }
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
    let d = toward_ball(ms)?;
    let e = o - d * r;
    // the face's run along the spine
    let along: Vec<f64> = vertices(face)
        .into_iter()
        .filter_map(|v| out.vertex(v).map(|v| (v.point() - e).dot(t)))
        .collect();
    let lo = along.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = along.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    section_fit(
        out,
        &Straight {
            edge: e,
            along: t,
            into: ms,
            radius: r,
            run: [lo, hi],
        },
        across,
    )
}

/// The section of a circular round of constant radius between two planes along a line, as
/// [`section_fit`] reads it.
pub(crate) struct Straight {
    /// A point of the edge the round rounds (the planes' line).
    pub(crate) edge: Point3,
    /// The edge's unit direction.
    pub(crate) along: Vec3,
    /// Each plane's unit normal toward the ball.
    pub(crate) into: [Vec3; 2],
    /// The round's radius.
    pub(crate) radius: f64,
    /// The round's run along the edge, `[low, high]` from `edge` along `along`.
    pub(crate) run: [f64; 2],
}

/// The largest square to `t` of the planes' normals `ms` toward the ball (module docs):
/// `d = (m0 + m1) / (1 + m0.m1)`, the ball's centre `E + r d`; `None` where the planes are
/// nearly opposite or nearly one (no wedge to round).
fn toward_ball(ms: [Vec3; 2]) -> Option<Vec3> {
    const SQUARE: f64 = 1e-9;
    let [m0, m1] = ms;
    let c = m0.dot(m1);
    if !c.is_finite() || 1.0 + c <= SQUARE {
        return None;
    }
    let d = (m0 + m1) * (1.0 / (1.0 + c));
    let a = d.dot(d) - 1.0;
    (a.is_finite() && a > SQUARE).then_some(d)
}

/// The closed-form fit of the round `s` (module docs) against the faces `across` of `body`:
/// the least size under its radius at which its section reaches an obstacle of theirs, `None`
/// where none is reached or a face is not one the closed form reads. The faces may be those
/// of the blended body (the room check) or of the body before a region was taken away (the
/// crease trim's break-through, row PF5554), whose obstacles are the same.
pub(crate) fn section_fit(body: &Brep, s: &Straight, across: &[FaceId]) -> Option<f64> {
    const SQUARE: f64 = 1e-9;
    let (t, ms, r, e) = (s.along, s.into, s.radius, s.edge);
    let [lo, hi] = s.run;
    let d = toward_ball(ms)?;
    let a = d.dot(d) - 1.0;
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
        let f = body.face(id)?;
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
                let ends = [interval.min(), interval.max()].map(|s| (line.point(s) - e).dot(t));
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

    /// Row PF13345: what a search on a share spent is the caller's, also where it was stopped or ran out, and
    /// a stop is told before a budget that ran out beside it.
    #[test]
    fn a_share_is_paid_for_whatever_became_of_its_search() {
        let ask = |answer: Result<u8, CheckError>, had: u64| {
            let mut budget = Budget::new(had);
            (settled(answer, 5, &mut budget), budget.charged())
        };
        for had in [3, 5, 9] {
            let (got, paid) = ask(Err(CheckError::Cancelled), had);
            assert!(matches!(got, Err(InsertError::Stopped)), "{had}: {got:?}");
            assert_eq!(paid, 5, "{had}");
        }
        for answer in [Ok(1), Err(CheckError::Exhausted { limit: 4 })] {
            let found = answer.ok();
            let (got, paid) = ask(answer, 5);
            assert_eq!((got.unwrap(), paid), (found, 5));
            let (got, paid) = ask(answer, 3);
            let end = matches!(got, Err(InsertError::Exhausted(Exhausted { limit: 3 })));
            assert!(end && paid == 5, "{got:?}");
        }
    }

    /// Row PF11295: a pair is paid for as it is asked, and one the caller's budget cuts short is the
    /// budget's end at every size, never a pair with no crossing.
    #[test]
    fn a_pair_beside_cut_short_by_the_caller_is_the_budgets_end() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(1.0, 2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = made::cylinder(&frame, Length::from_mm(2.0), Length::from_mm(3.0), &doc)
            .unwrap()
            .body;
        let side = (body.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let caps = body.faces().map(Face::id).filter(|&f| f != side);
        let pairs: Vec<_> = caps.map(|f| (side, f)).collect();
        let stop = Stop::new();
        let mut whole = Budget::new(1 << 40);
        let found = cross_beside(&body, &pairs, &mut whole, &stop).unwrap();
        assert!(
            found.crossed.is_none() && found.open.is_empty(),
            "{found:?}"
        );
        assert!(whole.used() >= pairs.len() as u64);
        for limit in 0..whole.used() {
            let mut short = Budget::new(limit);
            let e = cross_beside(&body, &pairs, &mut short, &stop);
            assert!(
                matches!(e, Err(InsertError::Exhausted(_))),
                "{limit}: {e:?}"
            );
            assert!(short.used() > 0, "{limit}");
        }
        stop.set();
        let e = cross_beside(&body, &pairs, &mut Budget::unlimited(), &stop);
        assert!(matches!(e, Err(InsertError::Stopped)), "{e:?}");
    }

    /// Row PF9223: a net 51 long, all but 1 of it over its first 1e-9 of `u`. 6e-15 past its slow
    /// end is 6e-15 in space and is held; past its fast end it is 3e-4, and stays; as does a
    /// point well past the slow end.
    #[test]
    fn a_point_is_held_in_the_domain_only_where_that_moves_it_by_nothing() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::NurbsSurface;
        let u = KnotVector::new(1, vec![0.0, 0.0, 1e-9, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = [0.0, 50.0, 51.0].map(|x| [[x, 0.0, 0.0], [x, 10.0, 0.0]]);
        let points = scx_nurbs_surface::Net::new(3, 2, rows.concat()).unwrap();
        let net = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, points, None).unwrap()));
        let at = |u: f64| held(&net, Point2::new(u, 0.5), 1e-6).x;
        let slow = 1.0 + 6e-15;
        assert!(slow > 1.0 && at(slow) == 1.0);
        assert_eq!(at(-6e-15), -6e-15);
        assert_eq!(at(1.01), 1.01);
        assert_eq!(at(0.5), 0.5);
        // both ways at once: neither coordinate is moved alone
        let both = Point2::new(-6e-15, slow);
        assert_eq!(held(&net, both, 1e-6), both);
    }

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

    /// A block of `size` with its least corner at `lo`.
    fn cuboid(lo: [f64; 3], size: [f64; 3]) -> Brep {
        let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, size.map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    /// `a` with `b` taken away, and the edit.
    fn boolean(a: &Brep, b: &Brep, op: scx_boolean::BooleanOp) -> (Brep, Changes) {
        let doc = Document::default();
        let done =
            scx_boolean::boolean(a, b, op, &mut scx_brep::op::PlainCx::new().cx(&doc)).unwrap();
        (done.body, done.changes)
    }

    fn minus(a: &Brep, b: &Brep) -> (Brep, Changes) {
        boolean(a, b, scx_boolean::BooleanOp::Subtract)
    }

    /// The edge of `body` whose middle is nearest `p`.
    fn edge_near(body: &Brep, p: [f64; 3]) -> EdgeId {
        let p = Point3::new(p[0], p[1], p[2]);
        body.edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    Some(((curve.point(interval.mid()) - p).length(), e.id()))
                }
                EdgeShape::Collapsed => None,
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap()
            .1
    }

    /// The faces an edit changed: replaced, split or removed.
    fn changed(c: &Changes) -> Vec<FaceId> {
        let f = &c.faces;
        f.replaced
            .iter()
            .map(|(id, _)| *id)
            .chain(f.split.iter().map(|s| s.from))
            .chain(f.removed.iter().copied())
            .collect()
    }

    /// The point named by a round's break-through refusal, and its claimed size.
    fn refusal(e: Option<InsertError>, edge: EdgeId) -> (Point3, Option<f64>) {
        let Some(InsertError::BreaksThrough(t)) = e else {
            panic!("{e:?}")
        };
        assert!(matches!(t.by(), Breaker::Round { edge: g, ask: 0 } if g == edge));
        (t.at(), t.opens().map(Length::mm))
    }

    /// Row PF7422, review 1236A: a round run on into a bore grows the bore's wall, and that wall
    /// is asked against what lies beside it wherever that is in the wall's own box. A shelf at
    /// z = 12 meets a wall at x = 25; a bore of radius 3 cuts the foot at y = 17.62; an arm 0.01
    /// thick stands in the bore along the foot, from y = 18.5, clear of the wall the round 1.5
    /// grows and out of the round's box. The part is turned 45 degrees about y too.
    #[test]
    fn a_grown_wall_is_asked_against_an_arm_out_of_the_rounds_box() {
        use scx_boolean::BooleanOp;
        let doc = Document::default();
        let step = minus(
            &cuboid([0.0; 3], [60.0, 40.0, 30.0]),
            &cuboid([25.0, -1.0, 12.0], [36.0, 42.0, 19.0]),
        )
        .0;
        let (s, c) = (0.5, 0.75_f64.sqrt());
        let x = 25.0 - (3.0 / c - 1.35) - 24.0 * s / c;
        let axis = Frame::new(
            Point3::new(x, 20.0, 36.0),
            Vec3::new(s, 0.0, -c),
            Vec3::new(-c, 0.0, -s),
        )
        .unwrap();
        let (r, h) = (Length::from_mm(3.0), Length::from_mm(75.0));
        let bore = made::cylinder(&axis, r, h, &doc).unwrap().body;
        let arm = boolean(
            &cuboid([25.0, 19.5, 12.0], [0.3, 1.0, 0.3]),
            &cuboid([25.015, 18.5, 12.015], [0.01, 1.5, 0.01]),
            BooleanOp::Union,
        )
        .0;
        let flat = boolean(&minus(&step, &bore).0, &arm, BooleanOp::Union).0;
        for turn in [0.0, 45.0_f64] {
            let to = scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::Y, turn.to_radians())
                .unwrap();
            let mut d = flat.edit();
            d.transform(&to, &doc).unwrap();
            let part = d.finish(&doc).unwrap().0;
            let foot = to.apply(Point3::new(25.0, 8.8, 12.0));
            let ask = crate::BlendAsk {
                edges: vec![edge_near(&part, [foot.x, foot.y, foot.z])],
                size: crate::Size::Radius(Length::from_mm(1.5)),
                section: Section::Circle,
            };
            let mut plain = scx_brep::op::PlainCx::new();
            let opts = crate::BlendOptions::default();
            let done = crate::blend_with(&part, &[ask], &opts, &mut plain.cx(&doc)).unwrap();
            let out = &done.done.body;
            let new = new_faces(&done.made, &done.corners);
            let ids = new.iter().map(|&(id, _)| id).collect();
            let pairs = grown_pairs(out, &new, &ids);
            let end = flat_at(out, 1, 18.5).id();
            let bored = |f: FaceId| {
                out.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
            };
            assert!(
                pairs
                    .iter()
                    .any(|(&(a, b), &(wall, _))| (a == end || b == end) && bored(wall)),
                "turn {turn}: {pairs:?}"
            );
            // asked, every pair is decided and nothing is owed; with no work to ask them that is said
            let owed = |mut budget: Budget| -> (Result<(), InsertError>, BTreeSet<FaceId>) {
                let mut plain = scx_brep::op::PlainCx::new();
                let mut cx = plain.cx(&doc);
                let mark = cx.scratch.owed_mark();
                let said = breaks(out, &done.made, &done.corners, &mut budget, &mut cx);
                let notes = cx.scratch.take_owed(mark);
                let walls = notes
                    .iter()
                    .map(|n| match (n.owed, n.at) {
                        (Owed::CrossPairs, Some(Entity::Face(f))) => f,
                        _ => panic!("turn {turn}: {n:?}"),
                    })
                    .collect();
                (said, walls)
            };
            let walls: BTreeSet<FaceId> = pairs.values().map(|&(wall, _)| wall).collect();
            let (said, owing) = owed(Budget::unlimited());
            said.unwrap();
            assert_eq!(owing, BTreeSet::new(), "turn {turn}");
            let (said, owing) = owed(Budget::new(0));
            assert!(
                matches!(said, Err(InsertError::Exhausted(_))),
                "turn {turn}: {said:?}"
            );
            assert_eq!(owing, BTreeSet::new(), "turn {turn}");
            // whatever the grant, it is the answer of an unlimited one or the budget's end (review
            // 1384V, row PF13345), among the far pairs and the partners alike
            let all: Vec<_> = pairs.keys().copied().collect();
            for (far, partners) in [(&all[..], &[][..]), (&[][..], &all[..])] {
                let ask = |grant: u64| {
                    let (mut budget, go) = (Budget::new(grant), Stop::new());
                    let got = far_crossings(out, far, partners, March::PROVED, &mut budget, &go);
                    (got, budget.used())
                };
                let (got, whole) = ask(u64::MAX);
                let got = got.unwrap();
                assert!(got.0.is_empty() && got.1.is_empty(), "turn {turn}: {got:?}");
                let (exact, used) = ask(whole);
                let exact = exact.unwrap();
                assert!(
                    exact.0.is_empty() && exact.1.is_empty(),
                    "turn {turn}: {exact:?}"
                );
                assert_eq!(used, whole, "turn {turn}");
                let step = usize::try_from(whole / 24 + 1).unwrap();
                for grant in (0..whole).step_by(step).chain([whole - 1]) {
                    let (said, _) = ask(grant);
                    let ended = matches!(said, Err(InsertError::Exhausted(_)));
                    assert!(ended, "turn {turn}, {grant}: {said:?}");
                }
                // and the check of the whole blend: the budget's end, or its answer at any grant
                for grant in (0..4 * whole).step_by(4 * step) {
                    let (said, owing) = owed(Budget::new(grant));
                    let known = matches!(said, Ok(()) | Err(InsertError::Exhausted(_)));
                    assert!(known, "turn {turn}, {grant}: {said:?}");
                    assert!(owing.is_subset(&walls), "turn {turn}, {grant}: {owing:?}");
                }
            }
        }
    }

    /// Row PF5554, review 1218zz33: a step after an earlier one. The block `40 x 30 x 15`;
    /// the earlier step cuts a closed hollow `5 <= x <= 35`, `1 <= y <= 2.5`, `10 <= z <=
    /// 14.5` behind the front `y = 0` under the top `z = 15` (all its walls new faces); this
    /// step takes the box `10 <= x <= 30`, `y <= 2`, `z >= 14` off the top front edge, through
    /// the hollow's roof. The faces it changed are faces of its input `at`, the hollow's walls
    /// not faces of `body`: read on `at` the hollow is opened, only its new walls witnessing
    /// it (read on `body` it was missed). The plain round of R4 reaches the hollow's corner at
    /// R2.5 (the room check's closed form, `r^2 - 3 r + 1.25 = 0`), read on `at`.
    #[test]
    fn an_opening_only_an_earlier_steps_walls_witness_is_refused() {
        let body = cuboid([0.0; 3], [40.0, 30.0, 15.0]);
        let edge = edge_near(&body, [20.0, 0.0, 15.0]);
        let (at, so_far) = minus(&body, &cuboid([5.0, 1.0, 10.0], [30.0, 1.5, 4.5]));
        let reach = cuboid([10.0, -1.0, 14.0], [20.0, 3.0, 2.0]);
        let (out, step) = minus(&at, &reach);
        let sources = changed(&step);
        assert!(sources.iter().all(|f| at.face(*f).is_some()), "{sources:?}");
        let new: Vec<&FaceId> = sources
            .iter()
            .filter(|f| so_far.faces.origins(**f).is_some())
            .collect();
        // the hollow's walls (its shell joins the outside's): none of them a face of `body`
        assert!(!new.is_empty(), "{sources:?}");
        assert!(new.iter().all(|f| body.face(**f).is_none()), "{sources:?}");
        let (p, opens) = refusal(
            opened(
                &body,
                (&at, Some(&so_far)),
                (edge, 0),
                Some(4.0),
                &out,
                &step,
            ),
            edge,
        );
        assert!(p.y <= 2.0 + 1e-9 && p.z >= 14.0 - 1e-9, "{p:?}");
        let opens = opens.unwrap();
        assert!((opens - 2.5).abs() < 1e-12, "{opens}");
        // read on `body`, as before the review: the opening was missed
        assert!(opened(&body, (&body, None), (edge, 0), Some(4.0), &out, &step).is_none());
        // with no hollow the same box opens nothing
        let (out, step) = minus(&body, &reach);
        assert!(opened(&body, (&body, None), (edge, 0), Some(4.0), &out, &step).is_none());
    }

    /// The same inside a sealed cavity (review 1218zz33's lip): a lip `0 <= x <= 40` under
    /// `z = 15` in front of `y = 0`, in a cavity sealed in a stock block. The earlier step runs
    /// a hollow behind the lip's roof out through the stock's side (to the outside); this step
    /// takes the box off the lip's edge through the hollow's roof. The round's own air is the
    /// cavity, resolved on `at`; the hollow is the outside, walled by the earlier step's faces
    /// alone: refused. Without the earlier step the box changes only the cavity's own faces.
    #[test]
    fn an_opening_from_a_sealed_cavity_only_new_walls_witness_is_refused() {
        let stock = cuboid([-10.0, -20.0, -10.0], [60.0, 60.0, 50.0]);
        let blank = cuboid([0.0, -10.0, 0.0], [40.0, 35.0, 30.0]);
        let ledge = cuboid([-1.0, 0.0, -1.0], [42.0, 30.0, 16.0]);
        let (cavity, _) = minus(&blank, &ledge);
        let (body, _) = minus(&stock, &cavity);
        let edge = edge_near(&body, [20.0, 0.0, 15.0]);
        let (at, so_far) = minus(&body, &cuboid([5.0, 1.0, 10.0], [60.0, 1.5, 4.5]));
        let reach = cuboid([10.0, -1.0, 14.0], [20.0, 3.0, 2.0]);
        let (out, step) = minus(&at, &reach);
        assert!(changed(&step).iter().all(|f| at.face(*f).is_some()));
        refusal(
            opened(&body, (&at, Some(&so_far)), (edge, 0), None, &out, &step),
            edge,
        );
        let (out, step) = minus(&body, &reach);
        assert!(opened(&body, (&body, None), (edge, 0), None, &out, &step).is_none());
    }

    /// Unresolved lineage: the earlier step takes the picked edge and both its faces away
    /// whole (`y <= 0.5` and `z >= 14.8` off the block with the hollow of
    /// [`an_opening_only_an_earlier_steps_walls_witness_is_refused`]), so nothing in `at`
    /// descends from them. The round's own air is then read off the picked edge's air in
    /// `body`, the outside: the box through the hollow's roof opens the hollow, refused; on
    /// the block with no hollow it opens nothing.
    #[test]
    fn an_opening_past_a_picked_edge_an_earlier_step_took_away_is_refused() {
        let off = boolean(
            &cuboid([-1.0, -1.0, -1.0], [42.0, 1.5, 17.0]),
            &cuboid([-1.0, -1.0, 14.8], [42.0, 32.0, 2.0]),
            scx_boolean::BooleanOp::Union,
        )
        .0;
        let reach = cuboid([10.0, -1.0, 14.0], [20.0, 3.0, 2.0]);
        for hollow in [true, false] {
            let mut body = cuboid([0.0; 3], [40.0, 30.0, 15.0]);
            if hollow {
                body = minus(&body, &cuboid([5.0, 1.0, 10.0], [30.0, 1.5, 4.5])).0;
            }
            let edge = edge_near(&body, [20.0, 0.0, 15.0]);
            let (at, so_far) = minus(&body, &off);
            assert!(so_far.edges.kept(edge).is_empty());
            let supports: Vec<FaceId> = body
                .edge(edge)
                .unwrap()
                .uses()
                .map(|u| u.face().id())
                .collect();
            assert!(supports.iter().all(|f| so_far.faces.kept(*f).is_empty()));
            let (out, step) = minus(&at, &reach);
            let got = opened(&body, (&at, Some(&so_far)), (edge, 0), None, &out, &step);
            if hollow {
                refusal(got, edge);
            } else {
                assert!(got.is_none(), "{got:?}");
            }
        }
    }

    /// Row PF5617 (review 1218zz88, on review 1218zz82's four steps): the block `30 x 30 x 15`
    /// (top `z = 0`, front `y = 0`) rebated `1` deep and `3` down along its front top edge
    /// over `x <= 10` and `x >= 20`, with a closed hollow `5 <= x <= 25`, `2 <= y <= 3.5`,
    /// `-4 <= z <= -0.5` behind the rebates' walls `y = 1`; alone (the round's air the
    /// outside) and as the ledge of a cavity sealed in a stock block (the round's air the
    /// cavity). The picked edge is the right rebate's top edge (`y = 1`, `z = 0`). The steps
    /// so far: a slot at `26 <= x <= 27` splits it and its wall (their ids stay on the
    /// pieces past the slot), the middle rebate joins the pieces `20 <= x <= 26` into the left
    /// rebate's edge and wall, and a box over `x >= 26.5` takes the remnants away: neither the
    /// picked edge nor its wall has an id left in `at`,
    /// only the joined edge's and wall's merges name them (`taken`). The box `12 <= x <= 18`,
    /// `y <= 2.5`, `z >= -1` then opens the hollow: refused, at a corner `y = 2`, `z = -0.5` of
    /// the hollow's roof nearest the edge, and the plain round of R4 reaches that corner at
    /// R2.5 (the closed form of [`an_opening_only_an_earlier_steps_walls_witness_is_refused`],
    /// the same corner offsets), read on the joined edge the picked one went to. Read without
    /// `taken` (main before the row) the refusal and its point were the same, from the
    /// top face's witness, but no size was claimed.
    #[test]
    fn an_opening_past_a_picked_edge_taken_into_a_joined_edge_is_refused() {
        let mut ledge = cuboid([0.0, 0.0, -15.0], [30.0, 30.0, 15.0]);
        for cut in [
            cuboid([-1.0, -1.0, -3.0], [11.0, 2.0, 4.0]),
            cuboid([20.0, -1.0, -3.0], [11.0, 2.0, 4.0]),
            cuboid([5.0, 2.0, -4.0], [20.0, 1.5, 3.5]),
        ] {
            ledge = minus(&ledge, &cut).0;
        }
        let stock = cuboid([-10.0, -10.0, -25.0], [50.0, 50.0, 35.0]);
        let blank = cuboid([-5.0, -5.0, -20.0], [40.0, 30.0, 25.0]);
        let sealed = minus(&stock, &minus(&blank, &ledge).0).0;
        for body in [ledge, sealed] {
            let edge = edge_near(&body, [25.0, 1.0, 0.0]);
            let wall = body
                .edge(edge)
                .unwrap()
                .uses()
                .map(|u| u.face().id())
                .find(|f| {
                    body.face(*f).unwrap().bounding_box().is_some_and(|b| {
                        (b.min().y - 1.0).abs() < 1e-2 && (b.max().y - 1.0).abs() < 1e-2
                    })
                })
                .unwrap();
            let (b1, c1) = minus(&body, &cuboid([26.0, -1.0, -4.0], [1.0, 3.0, 5.0]));
            let (b2, c2) = minus(&b1, &cuboid([10.0, -1.0, -3.0], [10.0, 2.0, 4.0]));
            let (at, c3) = minus(&b2, &cuboid([26.5, -1.0, -4.0], [4.5, 3.0, 5.0]));
            let so_far = c1.then(c2, &b2, |o| o).then(c3, &at, |o| o);
            // gone with no id left: only a merge's `taken` names them
            assert!(so_far.edges.removed.contains(&edge) && at.edge(edge).is_none());
            assert!(so_far.faces.removed.contains(&wall) && at.face(wall).is_none());
            let [joined] = so_far.edges.kept(edge)[..] else {
                panic!("{:?}", so_far.edges.merged)
            };
            assert!(at.edge(joined).is_some());
            assert!(
                so_far
                    .faces
                    .kept(wall)
                    .iter()
                    .any(|f| at.face(*f).is_some())
            );
            let (out, step) = minus(&at, &cuboid([12.0, -1.0, -1.0], [6.0, 3.5, 2.0]));
            let (p, opens) = refusal(
                opened(
                    &body,
                    (&at, Some(&so_far)),
                    (edge, 0),
                    Some(4.0),
                    &out,
                    &step,
                ),
                edge,
            );
            assert!(
                (p.y - 2.0).abs() < 1e-9 && (p.z + 0.5).abs() < 1e-9,
                "{p:?}"
            );
            let opens = opens.unwrap();
            assert!((opens - 2.5).abs() < 1e-12, "{opens}");
        }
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
