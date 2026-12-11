// Written for solidcorex. Apache-2.0.
//! Stage 6, first half: classify (BO4, 72 §5.4 step 5, §14.29).
//!
//! Each face of the imprint's draft is a piece of one operand's face, and lies in the
//! other operand, out of it, or on it (on a face of it, within coincidence). The answer is
//! one per *component*: the pieces of one operand joined across edges where the operands do
//! not meet. Where they meet an edge has fins of both operands (a section, a lying piece,
//! an edge one shares along the other's), so the components stop there. A collapsed edge
//! (a pole) joins nothing: it is one point, and a section ending there parts the pieces
//! that share it.
//!
//! - **Coincident pieces first.** A piece of a face stage 4 found coincident with a face of
//!   the other operand is classified by a point inside it: on that face (or another
//!   coincident with it), it is [`Class::On`], with whether the two materials lie on one
//!   side of it.
//!   Two pieces of crossing walls that share all their edges and lie within coincidence of
//!   each other are one such place too ([`strips`]).
//! - **Seeds.** Each section's edge runs along its curve, so a piece using it in its own
//!   sense lies on the curve's left (as BQ2's [`Sides`](scx_bodyq::Sides) read it) and one
//!   using it against on the right: [`sides_along`] on the operand's face against the
//!   other's answers both, for each operand. A component two seeds answer differently is
//!   [`BooleanDefect::Seeds`].
//! - **The fallback.** A component no seed reached (no section bounds it, or every
//!   section's sides were [`NoClearSide`](scx_bodyq::BodyqUnsupported::NoClearSide)) is
//!   classified by [`classify_point`] at the middle of its first edge where the operands do
//!   not meet, or else at a point inside its first face.
//! - **The seeds' check.** Each seeded component is checked by a [`classify_point`] at one
//!   such edge middle, and one on the other side from its seed is
//!   [`BooleanDefect::Seeds`] (§14.35). A component with no free curve edge (a disk the
//!   sections alone bound) is not checked: a lone wrong piece leaves a section edge with
//!   one or three kept fins, which the build refuses, and a section whose sides are
//!   swapped flips its partner piece too, which has such an edge.
//!
//! A lying piece carries no contact, so it seeds nothing: the components on either side of
//! it are classified by a point (BQ2's first question, §14.29).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Along, BodyqError, BodyqUnsupported, PointClass, classify_point, sides_along};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Plane, Surface};

use crate::contact::{Parts, pair_accuracy};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, accuracy_near, face_foot, recorded};
use crate::imprint::Imprint;

#[cfg(test)]
mod tests;

/// Where a piece of one operand lies against the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Class {
    /// In the other's material: in this solid region of it.
    In(RegionId),
    /// Out of it: in this void region of it (its outside or a cavity).
    Out(RegionId),
    /// On a face of it, within coincidence.
    On {
        /// Whether the two operands' materials lie on one side of the face.
        same: bool,
    },
}

/// What the classification found.
#[derive(Debug, Clone)]
pub(crate) struct Classes {
    /// Each draft face's operand face, by side.
    pub(crate) owner: BTreeMap<FaceId, (Side, FaceId)>,
    /// Each draft face's class.
    pub(crate) class: BTreeMap<FaceId, Class>,
    /// Each lone piece [`lies_on`] found [`Class::On`] a face of the other operand (no
    /// section bounds it, so the imprint drew no copy of it in that face): that face.
    pub(crate) lying: BTreeMap<FaceId, FaceId>,
    /// The indices in [`FaceFace::lying`] of the lying pieces that bound a strip
    /// ([`strips`]): the wall between such an edge and the face it lies in is one place with
    /// the face, dropped, not a wall of the result (`PF2751`).
    pub(crate) strip_edges: BTreeSet<usize>,
    /// The pieces [`strips`] read as one place, `a`'s then `b`'s: each pair a strip's
    /// faces, [`Class::On`] each other (PF2783 asks whether the selection drops them).
    pub(crate) strips: Vec<[FaceId; 2]>,
}

/// How many edges' middles the fallback tries before a point inside the face.
const MIDDLES: usize = 4;

/// Classifies every face of `m`'s draft against the other operand.
pub(crate) fn classify(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Classes, BooleanError> {
    let mut owner = BTreeMap::new();
    for (&(side, of), pieces) in &m.pieces {
        for &p in pieces {
            owner.insert(p, (side, of));
        }
    }
    let side_of = |f: FaceId| owner.get(&f).map(|o| o.0);
    let cuts: BTreeSet<EdgeId> = m.cuts.iter().copied().collect();
    // Coincident pieces.
    let mut coincident: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    for c in &ff.coincident {
        coincident.insert((c.faces[0], c.faces[1]));
    }
    let mut on: BTreeMap<FaceId, Class> = BTreeMap::new();
    for c in &ff.coincident {
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (c.faces[0], c.faces[1]),
                Side::B => (c.faces[1], c.faces[0]),
            };
            let Some(pieces) = m.pieces.get(&(side, mine)) else {
                continue;
            };
            for &p in pieces {
                if on.contains_key(&p) {
                    continue;
                }
                stop.check()?;
                let q = inside(ops, m, side, p)?;
                let other = ops.of(side.other());
                let ot = on_theirs(ops, side, mine, theirs, q, budget, stop)?;
                let g = match ot {
                    Some(true) => theirs,
                    Some(false) => continue,
                    None => {
                        let PointClass::On(Entity::Face(g)) =
                            classify_point(other, q, budget, stop)
                                .map_err(|e| bodyq(e, side, p))?
                        else {
                            continue;
                        };
                        g
                    }
                };
                let pair = match side {
                    Side::A => (mine, g),
                    Side::B => (g, mine),
                };
                if g != theirs && !coincident.contains(&pair) {
                    continue;
                }
                let normals = if g == theirs {
                    c.same
                } else {
                    ff.coincident
                        .iter()
                        .find(|k| (k.faces[0], k.faces[1]) == pair)
                        .is_some_and(|k| k.same)
                };
                let backs = [material_back(ops.of(side), mine)?, material_back(other, g)?];
                let same = normals == (backs[0] == backs[1]);
                on.insert(p, Class::On { same });
            }
        }
    }
    let (strip_pairs, strip_edges) = strips(ops, ff, m, &owner)?;
    let strip_faces = strip_pairs.iter().map(|&(pa, pb, _)| [pa, pb]).collect();
    for (pa, pb, same) in strip_pairs {
        on.entry(pa).or_insert(Class::On { same });
        on.entry(pb).or_insert(Class::On { same });
    }
    // Where the operands meet: an edge with fins of both, a cut, or an edge
    // of a piece on the other operand (it lies on the other operand too: the max rule's one
    // place, even where stage 4 left it no cut, as for a lying curve dropped as a touch).
    let mut met = BTreeSet::new();
    let mut set = Joins::new(owner.keys().copied());
    for e in m.draft.edges() {
        // A collapsed edge (a pole) is one point: faces using it meet there and nowhere
        // else along it, so it joins nothing. A section ending at the pole (a plane through
        // a sphere's axis, a box's edge through its pole) leaves a piece on each side using
        // the pole's edge, and joining them there would make one component of both.
        if matches!(e.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let mut sides = e.fins().map(|f| side_of(f.face));
        let first = sides.next().flatten();
        let mut ons = e.fins().map(|f| on.contains_key(&f.face));
        let on_first = ons.next();
        let mixed =
            cuts.contains(&e.id()) || sides.any(|s| s != first) || ons.any(|o| Some(o) != on_first);
        if mixed {
            met.insert(e.id());
            continue;
        }
        // A collapsed edge (a sphere's pole) is a point: the pieces round it meet there
        // alone, and a cut through the pole leaves pieces of either class round it.
        if matches!(e.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let mut fins = e.fins();
        if let Some(f0) = fins.next() {
            for f in fins {
                set.join(f0.face, f.face);
            }
        }
    }
    // Each component's faces, by its root, ascending.
    let mut comps: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &f in owner.keys() {
        comps.entry(set.root(f)).or_default().push(f);
    }
    let mut answer: BTreeMap<FaceId, Class> = BTreeMap::new();
    let mut lying: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (&p, &c) in &on {
        put(&mut answer, &owner, &mut set, p, c)?;
    }
    // A component holding a coincident piece is that piece alone, or coincident pieces all
    // facing the same way: one region cut where a piece crossed a face's seam (`reading`).
    for faces in comps.values() {
        let lone = faces.first().and_then(|f| on.get(f));
        if let [first, _, ..] = faces.as_slice()
            && faces.iter().any(|f| on.contains_key(f))
            && !(lone.is_some() && faces.iter().all(|f| on.get(f) == lone))
        {
            return Err(seeds(&owner, *first));
        }
    }
    // PF2785: each weld's pieces on the touch's side of its curve are in the other operand,
    // marked (their points lie within the zone of the other's surface, where no point test
    // is sure of a side), and its curve seeds nothing.
    let welded = welded(ops, ff, m, &owner, &on, &mut set)?;
    for &(root, c) in &welded {
        put(&mut answer, &owner, &mut set, root, c)?;
    }
    // Seeds.
    let mut parts: [BTreeMap<FaceId, Parts>; 2] = Default::default();
    for (s, &edge) in ff.sections.iter().zip(&m.sections) {
        // A section folded into the lying piece it doubled (`PF2794`) is that piece's edge
        // now, which seeds nothing (below); so is a weld's curve (PF2785).
        if m.folded.binary_search(&edge).is_ok() || ff.welds.iter().any(|w| w.faces == s.faces) {
            continue;
        }
        let Some(view) = m.draft.edge(edge) else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        let fins: Vec<_> = view.fins().collect();
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (s.faces[0], s.faces[1]),
                Side::B => (s.faces[1], s.faces[0]),
            };
            let mine_fins: Vec<_> = fins
                .iter()
                .filter(|f| side_of(f.face) == Some(side) && !on.contains_key(&f.face))
                .collect();
            if mine_fins.is_empty() {
                continue;
            }
            let (Some(fm), Some(ft)) = (ops.of(side).face(mine), ops.of(side.other()).face(theirs))
            else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            stop.check()?;
            // The faces' accuracies as stage 4 read them where they meet (PF1745), each
            // face's parts read once across its sections.
            let [parts_a, parts_b] = &mut parts;
            let (parts_m, parts_t) = match side {
                Side::A => (parts_a, parts_b),
                Side::B => (parts_b, parts_a),
            };
            let pm = parts_m.entry(mine).or_insert_with(|| Parts::of(fm));
            let pt = parts_t.entry(theirs).or_insert_with(|| Parts::of(ft));
            let [acc_a, acc_b] = match side {
                Side::A => pair_accuracy(ops, [(fm, pm), (ft, pt)], budget, stop)?,
                Side::B => pair_accuracy(ops, [(ft, pt), (fm, pm)], budget, stop)?,
            };
            let coincidence = ops.coincidence(acc_a, acc_b);
            let along = Along {
                curve: &s.curve,
                span: s.t,
                contact: s.contact,
                coincidence: Length::from_mm(coincidence),
            };
            let sides = match sides_along(fm, ft, &along, budget, stop) {
                Ok(x) => x,
                Err(BodyqError::Unsupported(BodyqUnsupported::NoClearSide { .. })) => continue,
                Err(e) => return Err(bodyq(e, side, mine)),
            };
            let other = ops.of(side.other());
            for f in mine_fins {
                let r = match f.sense {
                    Sense::Forward => sides.left,
                    Sense::Reversed => sides.right,
                };
                put(&mut answer, &owner, &mut set, f.face, class_of(other, r))?;
            }
        }
    }
    // Each seeded component checked by one point (§14.35): a seed that reads the wrong
    // side would otherwise spread over its whole component unseen.
    for (&root, faces) in &comps {
        let Some(&seed) = answer.get(&set.root(root)) else {
            continue;
        };
        // A band's pieces lie within the zone of the other surface, where no point test is
        // sure of a side: their class is the weld's, put before every seed, so a section's
        // seed that disagrees is already a defect of the seeds ([`put`]).
        if welded.iter().any(|&(w, _)| set.root(w) == set.root(root)) {
            continue;
        }
        if matches!(seed, Class::On { .. }) {
            continue;
        }
        let Some(&(side, _)) = owner.get(&root) else {
            continue;
        };
        stop.check()?;
        check_seed(ops, m, side, faces, &met, seed, budget, stop)?;
    }
    // The fallback.
    for (&root, faces) in &comps {
        if answer.contains_key(&set.root(root)) {
            continue;
        }
        let Some(&(side, _)) = owner.get(&root) else {
            continue;
        };
        stop.check()?;
        let (c, on) = by_point(ops, m, side, faces, &met, budget, stop)?;
        if let Some(g) = on {
            lying.insert(root, g);
        }
        put(&mut answer, &owner, &mut set, root, c)?;
    }
    let mut class = BTreeMap::new();
    for &f in owner.keys() {
        let c = answer
            .get(&set.root(f))
            .copied()
            .ok_or_else(|| seeds(&owner, f))?;
        class.insert(f, c);
    }
    Ok(Classes {
        owner,
        class,
        lying,
        strip_edges,
        strips: strip_faces,
    })
}

/// The pieces each weld of `ff` leaves in the other operand (PF2785, [`crate::weld`]), each
/// with its class: in the other operand's solid beside its welded face.
///
/// On each side the band is flooded from the pieces of the welded face beside the weld's
/// curve whose edges all lie within the band's box (the curve's, wider by the zone and the
/// overlap: the lens and the crevice about the touch), across every edge but the weld's own:
/// a seam, a pole, a stretch of the other operand's face read along it. Every piece reached
/// must be the welded face's, every edge crossed within the box, and every piece its pieces
/// are joined with in the band: a flood that reaches another face, a coincident piece or an
/// edge out of the box is the band past the face's boundary, refused.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the weld's faces as above, or where no piece
/// about the touch is found.
fn welded(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    owner: &BTreeMap<FaceId, (Side, FaceId)>,
    on: &BTreeMap<FaceId, Class>,
    set: &mut Joins,
) -> Result<Vec<(FaceId, Class)>, BooleanError> {
    let mut out = Vec::new();
    for w in &ff.welds {
        let refused =
            || BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: w.faces });
        let edges: BTreeSet<EdgeId> = ff
            .sections
            .iter()
            .zip(&m.sections)
            .filter(|(s, _)| s.faces == w.faces)
            .map(|(_, &e)| e)
            .collect();
        let zone = ops.a.resolution().zone().mm();
        // An edge's certified box (`Curve::enclose_tight_over`: a circle's arc to rounding,
        // any other curve's enclosure); `None` for a pole, which lies within any box its
        // edges' do. Nothing is sampled: the band's box holds every point of the weld's
        // curve, and an edge is within it only where its whole enclosure is.
        let boxed = |e: EdgeId| -> Result<Option<Extent3d>, BooleanError> {
            match m.draft.edge(e).and_then(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, interval }) => {
                    let p = curve.enclose_tight_over(interval.min(), interval.max());
                    Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
                        .map(Some)
                        .ok_or_else(refused)
                }
                _ => Ok(None),
            }
        };
        let mut hull: Option<Extent3d> = None;
        for &e in &edges {
            if let Some(b) = boxed(e)? {
                hull = Some(hull.map_or(b, |h| h.union(b)));
            }
        }
        let reach = hull
            .and_then(|r| r.expanded(zone + w.depth.abs()))
            .ok_or_else(refused)?;
        let within = |e: EdgeId| {
            boxed(e).is_ok_and(|b| {
                b.is_none_or(|b| {
                    reach.contains_point(b.min(), 0.0) && reach.contains_point(b.max(), 0.0)
                })
            })
        };
        let uses = |f: FaceId| -> Vec<EdgeId> {
            m.draft.face(f).map_or_else(Vec::new, |v| {
                v.loops()
                    .flat_map(|l| l.uses().map(|u| u.record().edge).collect::<Vec<_>>())
                    .collect()
            })
        };
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (w.faces[0], w.faces[1]),
                Side::B => (w.faces[1], w.faces[0]),
            };
            let ours = |f: FaceId| owner.get(&f) == Some(&(side, mine));
            let mut band = BTreeSet::new();
            for &e in &edges {
                for f in m.draft.edge(e).ok_or_else(refused)?.fins() {
                    if ours(f.face) && uses(f.face).into_iter().all(within) {
                        band.insert(f.face);
                    }
                }
            }
            if band.is_empty() {
                return Err(refused());
            }
            let mut todo: Vec<FaceId> = band.iter().copied().collect();
            while let Some(f) = todo.pop() {
                if on.contains_key(&f) {
                    return Err(refused());
                }
                for e in uses(f) {
                    if edges.contains(&e) {
                        continue;
                    }
                    if !within(e) {
                        return Err(refused());
                    }
                    for x in m.draft.edge(e).ok_or_else(refused)?.fins() {
                        match owner.get(&x.face) {
                            // A stretch of the other operand's welded face read along
                            // this face: its pieces are the other side's band. Any other
                            // face of the other operand is past the band.
                            Some(&(s, f)) if s != side && f == theirs => {}
                            _ if ours(x.face) => {
                                if band.insert(x.face) {
                                    todo.push(x.face);
                                }
                            }
                            _ => return Err(refused()),
                        }
                    }
                }
            }
            let roots: BTreeSet<FaceId> = band.iter().map(|&f| set.root(f)).collect();
            if owner
                .keys()
                .any(|&f| !band.contains(&f) && roots.contains(&set.root(f)))
            {
                return Err(refused());
            }
            let other = ops.of(side.other());
            let face = other.face(theirs).ok_or_else(refused)?;
            let region = [FaceSide::Front, FaceSide::Back]
                .into_iter()
                .map(|s| face.shell(s).region())
                .find(|r| r.is_solid())
                .ok_or_else(refused)?;
            out.extend(band.into_iter().map(|f| (f, Class::In(region.id()))));
        }
    }
    Ok(out)
}

/// Gives the component of `f` the class `c`: [`BooleanDefect::Seeds`] if it has another.
fn put(
    answer: &mut BTreeMap<FaceId, Class>,
    owner: &BTreeMap<FaceId, (Side, FaceId)>,
    set: &mut Joins,
    f: FaceId,
    c: Class,
) -> Result<(), BooleanError> {
    let root = set.root(f);
    match answer.get(&root) {
        Some(&was) if was != c => Err(seeds(owner, root)),
        _ => {
            answer.insert(root, c);
            Ok(())
        }
    }
}

/// The class of a component of `side` with `faces`, by [`classify_point`] against the
/// other operand, with the face of the other it lies on where [`lies_on`] placed it.
fn by_point(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Class, Option<FaceId>), BooleanError> {
    let first = *faces
        .first()
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    point_class(ops, m, side, faces, met, budget, stop)?.ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::Classify {
            operand: side.operand(),
            face: first,
        })
    })
}

/// Checks a seeded component of `side` with `faces` by [`classify_point`] at the middle of
/// one of its first [`MIDDLES`] curve edges where the operands do not meet:
/// [`BooleanDefect::Seeds`] if that point lies on the other side from the seed's. A
/// component with no such edge, whose middles all fall on the other operand, or whose
/// point the query cannot place, is not checked: a point inside its face costs about ten
/// times as much (§14.35).
pub(crate) fn check_seed(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &BTreeSet<EdgeId>,
    seed: Class,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(&first) = faces.first() else {
        return Ok(());
    };
    match by_middles(ops, m, side, faces, met, budget, stop) {
        Ok(Some(c)) if c != seed => Err(BooleanError::Defect(BooleanDefect::Seeds {
            operand: side.operand(),
            face: first,
        })),
        // A point the query cannot place leaves the seed unchecked, as before the check.
        Ok(_) | Err(BooleanError::Defect(BooleanDefect::Classify { .. })) => Ok(()),
        Err(e) => Err(e),
    }
}

/// The class of a component of `side` with `faces` by one point in a region of the other
/// operand: by [`by_middles`], else a point inside its first face, with the face of the
/// other it lies on where [`lies_on`] placed it (a face the point lies on, or one at the edge
/// it lies on when every inside point does, [`on_edge_face`]). `None` when every point tried
/// is on the other operand and no face places it.
fn point_class(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Class, Option<FaceId>)>, BooleanError> {
    if let Some(c) = by_middles(ops, m, side, faces, met, budget, stop)? {
        return Ok(Some((c, None)));
    }
    let first = *faces
        .first()
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    let other = ops.of(side.other());
    let q = inside(ops, m, side, first)?;
    let pc = classify_point(other, q, budget, stop).map_err(|x| bodyq(x, side, first))?;
    let g = match pc {
        PointClass::In(r) => return Ok(Some((class_of(other, r), None))),
        PointClass::On(Entity::Face(g)) => g,
        // On a seam, an edge with one face on both sides, of a face whose pair stage 4 opened
        // at a pinch: on that face (PF2786: a mouth's piece on a plane within the zone of a
        // ball, its inside point on the ball's seam).
        PointClass::On(Entity::Edge(e))
            if let Some(g) = seam_face(other, e)
                && opened_with(m, side, first, g) =>
        {
            g
        }
        // On an edge or vertex of the other, a point says nothing of the side the piece lies
        // on (the pin's classify_remaining takes its next point, #6472): the piece's other
        // inside points place it, as after a face below (PF902: a chamfer plane touched along
        // a pocket's upright edge, whose first inside point fell on that edge).
        PointClass::On(w) => {
            if let Some(c) = across(ops, m, side, first, budget, stop)? {
                return Ok(Some((c, None)));
            }
            // Every inside point lies on the other's boundary, the first on its edge: a lone
            // piece narrower than the resolution's reach of that edge (PF612: a boss's foot
            // over a block's side by just past the resolution, its lens face against the
            // same lens of a coincident copy). It is on the edge's face whose surface the
            // whole piece lies within coincidence of, as for a face below; faces at the
            // edge that place it differently leave it unplaced.
            return match w {
                Entity::Edge(e) if faces.len() == 1 => {
                    on_edge_face(ops, m, side, first, e, budget, stop)
                }
                _ => Ok(None),
            };
        }
        _ => return Ok(None),
    };
    let Some(&(_, mine)) = m
        .pieces
        .iter()
        .find_map(|(k, ps)| ps.contains(&first).then_some(k))
    else {
        return Ok(None);
    };
    // A lone piece no section bounds, found on a face of the other: on it when the whole
    // piece is (the max rule's one place). So is a piece inside a mouth stage 4 opened
    // (PF2787), of more than one face where the quadric's seam runs across it.
    if (faces.len() == 1 || opened_with(m, side, first, g))
        && let Some(c) = lies_on(ops, m, side, mine, first, g, budget, stop)?
    {
        return Ok(Some((c, Some(g))));
    }
    match across(ops, m, side, first, budget, stop)? {
        Some(c) => Ok(Some((c, None))),
        None => Err(BooleanError::Refused(BooleanRefusal::ThinWall {
            operand: side.operand(),
            face: mine,
            against: g,
        })),
    }
}

/// Whether the draft face `f` of `side` is a piece of a face stage 4 opened at a pinch with
/// the other side's face `g` ([`crate::imprint::Imprint::opened`]).
fn opened_with(m: &Imprint, side: Side, f: FaceId, g: FaceId) -> bool {
    m.pieces.iter().any(|(&(s, of), ps)| {
        s == side
            && ps.contains(&f)
            && m.opened.contains(&match side {
                Side::A => [of, g],
                Side::B => [g, of],
            })
    })
}

/// The one face on both sides of the edge `e` of `body`, a seam: `None` for an edge between
/// two faces or one missing.
fn seam_face(body: &Brep, e: EdgeId) -> Option<FaceId> {
    let mut faces = body.edge(e)?.fins().map(|f| f.face);
    let first = faces.next()?;
    faces.all(|f| f == first).then_some(first)
}

/// [`Class::On`] for the lone plane draft face `f` of `side` by [`lies_on`] against the plane
/// faces of the other operand at its edge `e`, with the face that places it: `None` when none
/// does, when two place it differently, or for a face or neighbour of another kind. Planes
/// only: a curved sliver within the reach of a plane across an edge (a ball's zone under a
/// bore's cap, `ops_cases`' clipped sphere at z -8) is no coincident face, and stays
/// unplaced.
fn on_edge_face(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Class, Option<FaceId>)>, BooleanError> {
    let Some(&(_, mine)) = m
        .pieces
        .iter()
        .find_map(|(k, ps)| ps.contains(&f).then_some(k))
    else {
        return Ok(None);
    };
    let plane = |s: &Surface| matches!(s, Surface::Plane(_));
    if !m.draft.face(f).is_some_and(|v| plane(v.surface())) {
        return Ok(None);
    }
    let other = ops.of(side.other());
    let Some(edge) = other.edge(e) else {
        return Ok(None);
    };
    let mut placed: Option<(Class, FaceId)> = None;
    for g in edge.fins().map(|fin| fin.face) {
        if !other.face(g).is_some_and(|gf| plane(gf.surface())) {
            continue;
        }
        let Some(c) = lies_on(ops, m, side, mine, f, g, budget, stop)? else {
            continue;
        };
        match placed {
            None => placed = Some((c, g)),
            Some((d, _)) if d == c => {}
            Some(_) => return Ok(None),
        }
    }
    Ok(placed.map(|(c, g)| (c, Some(g))))
}

/// The class of the draft face `f` of `side` by the first of the points
/// [`inner_uvs`](scx_brep::record::FaceRecord::inner_uvs) gives across it, after the first,
/// that lies in a region of the other operand. `None` when every one lies on the other's
/// boundary (on a face: a wall thinner than the resolution over the piece,
/// [`BooleanRefusal::ThinWall`] for the caller).
///
/// The points are asked in turn as the pin's `classify_remaining` asks a face's edges: a
/// point on the other's boundary says nothing of the side, so the next one is asked (#6472).
/// Reached when the first inside point lies on an edge or vertex of the other (PF902), or on
/// a face of the other operand that is not one place with the piece: a wall whose middle is within the resolution of the other
/// operand while its thicker part is not (a cone hollowed to a wall of 2e-5 at its base,
/// thinning to its apex, CO7). One point in a region places the whole piece, since no
/// section of the other operand crosses it.
fn across(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let fail = BooleanError::Defect(BooleanDefect::Classify {
        operand: side.operand(),
        face: f,
    });
    let view = m.draft.face(f).ok_or(fail)?;
    let other = ops.of(side.other());
    // Not a retry (ruled 12-06): a point on the other's boundary is no answer of in or out,
    // each candidate is decided exactly, and the pin asks its next edge the same way; the
    // footing `by_middles` stands on.
    for uv in view.record().inner_uvs().into_iter().skip(1) {
        stop.check()?;
        let q = view.surface().point(uv);
        match classify_point(other, q, budget, stop).map_err(|x| bodyq(x, side, f))? {
            PointClass::In(r) => return Ok(Some(class_of(other, r))),
            // On the other's face, edge or vertex: says nothing of the side.
            PointClass::On(_) => {}
            _ => return Err(fail),
        }
    }
    Ok(None)
}

/// [`Class::On`] for the draft face `f`, a piece of `side`'s face `mine`, when the whole
/// piece is one place with the other side's face `g`: the certified box of `f`'s surface
/// over its uv box lies within coincidence of `g`'s surface ([`far_from`], [`turned_far`], or
/// [`slice_far`] for a piece of a net that is a slice of `g`'s or the other way), widened by the
/// gap its boundary's merged points record; its materials
/// on one side or not as for a coincident piece, by the normals at `f`'s inside point and
/// its foot on `g`. `None` otherwise (and for a kind [`far_from`] does not bound).
///
/// Such a piece is one no section bounds: a surface grazing `g` within coincidence along
/// it (a fillet's run-out a hair off the other's flat side, 3012), which stage 4 cut as two
/// places and the point test finds one. The max rule (`EC1b`) decides: one place. The piece's
/// inside point lies on `g`, and a piece within coincidence of `g`'s surface that left
/// `g`'s region would cross the other operand's boundary, which would have cut it.
#[expect(clippy::too_many_arguments, reason = "the piece's read-only context")]
fn lies_on(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    mine: FaceId,
    f: FaceId,
    g: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let (Some(view), Some(fa), Some(gb)) = (
        m.draft.face(f),
        ops.of(side).face(mine),
        ops.of(side.other()).face(g),
    ) else {
        return Ok(None);
    };
    // Within the coincidence and the gap its boundary's merged points record, as stage 4
    // read the piece's edges onto `g` (`imprint::ends_gap`).
    let ends = crate::imprint::ends_gap(&m.draft, view.uses().map(|u| u.record().edge));
    let Some(uv_box) = view.uv_box() else {
        return Ok(None);
    };
    let Some(piece) = view.surface().box_over(uv_box) else {
        return Ok(None);
    };
    let reach = piece_reach(ops, fa, gb, &piece) + ends;
    let corners = piece.corners();
    let near = |d: Option<f64>| d.is_some_and(|d| d <= reach);
    // A piece of a pair opened at a pinch (PF2786, [`crate::mouth`]) whose inside point lies
    // on the other's face: the piece between the mouth's edges, which stand where the
    // surfaces part by the zone, so within it they part by less (the mouth's own bound, which
    // a box over a disc's corners does not see).
    let pair = match side {
        Side::A => [mine, g],
        Side::B => [g, mine],
    };
    if !m.opened.contains(&pair)
        && !near(far_from(gb.surface(), &corners))
        && !near(turned_far(m, f, gb.surface()))
        && !near(slice_far(view.surface(), uv_box, gb.surface()))
    {
        return Ok(None);
    }
    let Some(uv) = view.inner_uv() else {
        return Ok(None);
    };
    let Some(nf) = view.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let foot = face_foot(gb, side.other(), view.surface().point(uv), budget, stop)?;
    let Some(ng) = gb.surface().normal(foot.uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let normals = nf.dot(ng.as_vec()) > 0.0;
    let backs = [
        material_back(ops.of(side), mine)?,
        material_back(ops.of(side.other()), g)?,
    ];
    Ok(Some(Class::On {
        same: normals == (backs[0] == backs[1]),
    }))
}

/// The coincidence of the faces `fa` and `gb` over a piece whose box is `piece`: each face's
/// own accuracy joined with the records of its rim edges and vertices whose boxes meet the
/// piece's ([`accuracy_near`]). The piece's box corners sit near its rim, where those
/// records do count, so the rim's are taken there, not over the whole face: a record on a
/// far part of either rim does not reach a piece away from it (research 98, PF2329 S3).
fn piece_reach(ops: Operands<'_>, fa: Face<'_>, gb: Face<'_>, piece: &Extent3d) -> f64 {
    ops.coincidence(accuracy_near(fa, piece), accuracy_near(gb, piece))
}

/// The class of a component of `side` with `faces` at the middle of one of its first
/// [`MIDDLES`] curve edges where the operands do not meet: the first in a region of the
/// other operand answers. `None` when there is no such edge or every middle tried is on
/// the other operand.
fn by_middles(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let other = ops.of(side.other());
    let mut tried = 0;
    for &f in faces {
        let Some(view) = m.draft.face(f) else {
            continue;
        };
        for u in view.uses() {
            if tried >= MIDDLES {
                return Ok(None);
            }
            let e = u.record().edge;
            if met.contains(&e) {
                continue;
            }
            let Some(edge) = m.draft.edge(e) else {
                continue;
            };
            let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
                continue;
            };
            tried += 1;
            let p = curve.point(interval.mid());
            if let PointClass::In(r) =
                classify_point(other, p, budget, stop).map_err(|x| bodyq(x, side, f))?
            {
                return Ok(Some(class_of(other, r)));
            }
        }
    }
    Ok(None)
}

/// The farthest any point of `s` over `uv` can lie from `g`, certified, where one of the two
/// NURBS nets is the other cut back to its domain ([`scx_nurbs_surface::NurbsSurface::slice_gap`],
/// row `PF2462`: a traced wall continued past its patch keeps the patch's points), over which
/// both have the same parameters; `None` otherwise. No point of `g` is sampled: the bound is
/// the nets' own. A box reaching past the shared domain by rounding (a piece of the continued
/// wall read back onto the patch) is clamped into it: a point moves by at most its overshoot
/// times the speed `s`'s first partials are enclosed to over `uv` (mean value theorem along the
/// clamp, which stays in `uv`), added to the gap. `uv` must meet the shared domain.
fn slice_far(s: &Surface, uv: Extent2d, g: &Surface) -> Option<f64> {
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (s, g) else {
        return None;
    };
    let (span, gap) = a.slice_gap(b)?;
    if uv.x_max() < span.x_min()
        || span.x_max() < uv.x_min()
        || uv.y_max() < span.y_min()
        || span.y_max() < uv.y_min()
    {
        return None;
    }
    let over_u = (span.x_min() - uv.x_min())
        .max(uv.x_max() - span.x_max())
        .max(0.0);
    let over_v = (span.y_min() - uv.y_min())
        .max(uv.y_max() - span.y_max())
        .max(0.0);
    if over_u == 0.0 && over_v == 0.0 {
        return Some(gap);
    }
    let j = s.jet1_over(uv)?;
    let speed = |w: Vec3<Ivl>| {
        (w.x.mag() * w.x.mag() + w.y.mag() * w.y.mag() + w.z.mag() * w.z.mag()).sqrt()
    };
    let far = (gap + speed(j.su) * over_u + speed(j.sv) * over_v) * (1.0 + gamma(8));
    far.is_finite().then_some(far)
}

/// The farthest any point of the box with `corners` can lie from `s`, certified: the box
/// is bounded in `s`'s own frame, where a plane's distance is the height and a cylinder's
/// or sphere's the radial distance's range less the radius, with the rounding of the
/// change of frame added. `None` for the other kinds.
fn far_from(s: &Surface, corners: &[Point3; 8]) -> Option<f64> {
    let (frame, radius, dims) = match s {
        Surface::Plane(p) => (p.frame(), None, 0),
        Surface::Cylinder(c) => (c.frame(), Some(c.radius().mm()), 2),
        Surface::Sphere(k) => (k.frame(), Some(k.radius().mm()), 3),
        _ => return None,
    };
    let o = frame.origin();
    let axes = [*frame.x(), *frame.y(), *frame.z()];
    let mut ranges = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    let mut scale: f64 = 0.0;
    for &c in corners {
        let d = c - o;
        scale = scale.max(d.length());
        for (range, a) in ranges.iter_mut().zip(axes) {
            let t = d.dot(a);
            *range = (range.0.min(t), range.1.max(t));
        }
    }
    let slack = 16.0 * f64::EPSILON * scale;
    let Some(r) = radius else {
        let (lo, hi) = ranges[2];
        return Some(lo.abs().max(hi.abs()) + slack);
    };
    // The radial distance's range over the box in the first `dims` axes.
    let (mut near, mut far) = (0.0_f64, 0.0_f64);
    for &(lo, hi) in ranges.iter().take(dims) {
        let n = if lo <= 0.0 && 0.0 <= hi {
            0.0
        } else {
            lo.abs().min(hi.abs())
        };
        let f = lo.abs().max(hi.abs());
        near += n * n;
        far += f * f;
    }
    let (near, far) = (near.sqrt(), far.sqrt());
    Some((far - r).max(r - near) + slack)
}

/// The farthest any point of the draft face `f` on a cylinder or cone can lie from the
/// plane `s`, certified ([`turned_box_far`] over its boundary's hull), for a face with one
/// loop; `None` for other kinds or where the bound does not apply. Sharper than
/// [`far_from`]'s box where the face hugs the plane along a line on a slant (a groove's
/// sliver tangent to a wedge's side: the box spans the slant, the face does not).
///
/// The hull is each edge's [`Curve::hull_points`], whose own error widens it with the
/// widest edge accuracy (an edge lies within it of the surface). A face with one loop
/// lies in the box of its boundary, which [`turned_box_far`] checks does not wind round
/// the axis. The pin's `cone_face_gap_to_plane` (#17118), with the curve's hull in place
/// of its B-spline segments' control points.
fn turned_far(m: &Imprint, f: FaceId, s: &Surface) -> Option<f64> {
    let Surface::Plane(plane) = s else {
        return None;
    };
    let view = m.draft.face(f)?;
    let turned = match view.surface() {
        Surface::Cylinder(c) => Turned {
            frame: *c.frame(),
            axis: *c.frame().z() * c.sense().sign(),
            radius: c.radius().mm(),
            slope: 0.0,
        },
        Surface::Cone(c) => Turned {
            frame: *c.frame(),
            axis: *c.frame().z() * c.sense().sign(),
            radius: c.radius().mm(),
            slope: c.slope(),
        },
        _ => return None,
    };
    if view.loops().len() != 1 {
        return None;
    }
    let mut points = Vec::new();
    let mut widen = 0.0_f64;
    for u in view.uses() {
        let edge = m.draft.edge(u.record().edge)?;
        let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
            return None;
        };
        let (hull, err) = curve.hull_points(interval.min(), interval.max())?;
        let acc = recorded(edge.accuracy()).map_or(0.0, |a| a.length().mm());
        widen = widen.max(err * 3.0_f64.sqrt() + acc);
        points.extend(hull);
    }
    turned_box_far(&turned, plane, &points, widen)
}

/// A cylinder (`slope` 0) or cone: `O + h A + (r + k h) (cos t E1 + sin t E2)` about
/// `frame`'s origin `O`, `A` its axis in its sense.
struct Turned {
    frame: scx_num::frame::Frame,
    axis: Vec3,
    radius: f64,
    slope: f64,
}

/// The farthest any point of the turned surface `c` whose points lie within `widen` of the
/// hull of `points` can lie from `plane`, certified; `None` where the bound does not apply.
/// The pin's `cone_box_gap`.
///
/// The plane's signed distance at a point of `c` is `C + D h + R(h) S(t)`, `S` a sinusoid:
/// linear in `h` for each `t` while `R` is positive, so over a box `[t0, t1] x [h0, h1]` it
/// is extreme at `h0` or `h1` and at `S`'s extremes over `[t0, t1]` (the ends, or a crest or
/// trough inside). Heights are linear, so the hull's lie between the points'. Angles are
/// measured from the points' mean direction about the axis and must all lie within a
/// quarter turn of it, so the hull lies on one side of a plane through the axis and its
/// angles lie between the points'.
///
/// Rounding, with `g(m)` the bound on `m` roundings and `s = |O| + |P| + max |X|`: each
/// height and radial vector is within `g(8) s`; the frame `E1` (the normalised mean),
/// `E2 = A x E1` within `g(8)` of orthonormal, turning each angle by at most `g(16) s / rho`
/// (`rho` the least radial distance) plus two units in the last place of `atan2`; the box is
/// widened by those margins and by `widen` (a point `widen` off the surface where its
/// radius is `R` turns by at most `asin(widen / (R - widen))`). Each distance takes at most
/// 32 roundings of terms below `|O| + |P| + max |h| + max R`, added to the bound. A crest
/// within `1e-9` of the box counts, which only raises the bound.
fn turned_box_far(c: &Turned, plane: &Plane, points: &[Point3], widen: f64) -> Option<f64> {
    use core::f64::consts::PI;
    let origin = c.frame.origin();
    let (po, n) = (plane.frame().origin(), *plane.frame().z());
    let about = |x: Point3| {
        let v = x - origin;
        let h = v.dot(c.axis);
        (h, v - c.axis * h)
    };
    let mean = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |m, &x| m + about(x).1);
    let ml = mean.length();
    if points.is_empty() || ml.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let s = origin.to_vec().length()
        + po.to_vec().length()
        + points
            .iter()
            .map(|x| x.to_vec().length())
            .fold(0.0_f64, f64::max);
    let e1 = mean * (1.0 / ml);
    let e2 = c.axis.cross(e1);
    let (mut h0, mut h1, mut t0, mut t1) = (f64::MAX, f64::MIN, 0.0_f64, 0.0_f64);
    let mut rho = f64::MAX;
    for &x in points {
        let (h, v) = about(x);
        let t = fmath::atan2(v.dot(e2), v.dot(e1));
        if t.abs().partial_cmp(&(0.5 * PI)) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        (h0, h1, t0, t1) = (h0.min(h), h1.max(h), t0.min(t), t1.max(t));
        rho = rho.min(v.length());
    }
    let r_at = |h: f64| c.radius + c.slope * h;
    let r_min = r_at(h0).min(r_at(h1));
    if !(r_min > widen && rho > gamma(16) * s) {
        return None;
    }
    let spread = fmath::asin((widen / (r_min - widen)).min(1.0));
    let margin_h = widen + gamma(8) * s;
    let margin_t = spread + gamma(16) * s / rho + 4.0 * f64::EPSILON;
    let (h0, h1, t0, t1) = (h0 - margin_h, h1 + margin_h, t0 - margin_t, t1 + margin_t);
    let (r0, r1) = (r_at(h0), r_at(h1));
    if !(r0 > 0.0 && r1 > 0.0 && t1 - t0 < PI) {
        return None;
    }
    let k = n.dot(origin - po);
    let d = n.dot(c.axis);
    let (alpha, beta) = (n.dot(e1), n.dot(e2));
    let sine = |t: f64| alpha * fmath::cos(t) + beta * fmath::sin(t);
    let crest = fmath::atan2(beta, alpha);
    let (mut s_min, mut s_max) = (sine(t0).min(sine(t1)), sine(t0).max(sine(t1)));
    let amplitude = fmath::hypot(alpha, beta);
    for (peak, value) in [(crest, amplitude), (crest + PI, -amplitude)] {
        let at = peak + 2.0 * PI * ((0.5 * (t0 + t1) - peak) / (2.0 * PI)).round();
        if t0 - 1e-9 <= at && at <= t1 + 1e-9 {
            s_min = s_min.min(value);
            s_max = s_max.max(value);
        }
    }
    let mut far = 0.0_f64;
    for (h, r) in [(h0, r0), (h1, r1)] {
        far = far
            .max((k + d * h + r * s_max).abs())
            .max((k + d * h + r * s_min).abs());
    }
    let size =
        origin.to_vec().length() + po.to_vec().length() + h0.abs().max(h1.abs()) + r0.max(r1);
    Some(far + gamma(32) * size)
}

/// In or out, by the other operand's region `r`.
pub(crate) fn class_of(other: &Brep, r: RegionId) -> Class {
    if other.region(r).is_some_and(scx_brep::Region::is_solid) {
        Class::In(r)
    } else {
        Class::Out(r)
    }
}

/// The pieces of `a` and of `b` that are one strip, each pair with whether the operands'
/// materials lie on one side of it: both bounded by the same edges, and every point of one
/// within coincidence of the other's surface ([`strip_gap`]); and the indices in
/// [`FaceFace::lying`] of the lying pieces that bound one.
///
/// Two walls crossing at a small angle stay within coincidence of each other for a while on
/// either side of the crossing. Where an edge of an operand lies in that while, it and the
/// crossing bound a strip of each wall, and the two strips are one place: read as two, they
/// hold a cell thinner than coincidence (a screw 4e-4 off its hole: #24064).
fn strips(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    owner: &BTreeMap<FaceId, (Side, FaceId)>,
) -> Result<(StripPairs, BTreeSet<usize>), BooleanError> {
    let mut out = BTreeSet::new();
    let mut bounding = BTreeSet::new();
    let edges = |f: FaceId| {
        m.draft.face(f).map(|f| {
            f.uses()
                .filter_map(|u| Some(u.edge()?.id()))
                .collect::<BTreeSet<_>>()
        })
    };
    for (i, (l, &e)) in ff.lying.iter().zip(&m.lying).enumerate() {
        let (fa, fb) = match l.side {
            Side::A => (None, Some(l.face)),
            Side::B => (Some(l.face), None),
        };
        let Some(view) = e.and_then(|e| m.draft.edge(e)) else {
            continue;
        };
        let of = |side: Side, only: Option<FaceId>| {
            view.fins()
                .filter_map(move |f| {
                    let &(s, face) = owner.get(&f.face)?;
                    (s == side && only.is_none_or(|o| o == face)).then_some((f.face, face))
                })
                .collect::<Vec<_>>()
        };
        for (pa, ga) in of(Side::A, fa) {
            for (pb, gb) in of(Side::B, fb) {
                let (Some(sa), Some(sb)) = (ops.a.face(ga), ops.b.face(gb)) else {
                    continue;
                };
                // One of the two a cylinder, or both planes, read before the edges: no other
                // pair is a strip.
                let read = match (sa.surface(), sb.surface()) {
                    (Surface::Cylinder(c), s @ (Surface::Cylinder(_) | Surface::Plane(_))) => {
                        Read::Wall(c, pa, s)
                    }
                    (s @ Surface::Plane(_), Surface::Cylinder(c)) => Read::Wall(c, pb, s),
                    // A pair stage 4 found coincident (one plane) is read as coincident
                    // pieces, above: only planes crossing within coincidence are strips.
                    (Surface::Plane(_), Surface::Plane(_))
                        if ff.coincident.iter().any(|c| c.faces == [ga, gb]) =>
                    {
                        continue;
                    }
                    (Surface::Plane(p), Surface::Plane(q)) => Read::Flat(pa, p, q),
                    _ => continue,
                };
                if edges(pa) != edges(pb) {
                    continue;
                }
                // Over the piece's own uv enclosure, not its pcurves' box: a rim charted on
                // the cylinder through turned frames boxes 16 times wider than the 4e-3 strip
                // it bounds, a gap of 3e-4 for 3.8e-6 (`PF2716`, SolidCraft's fuzz seed 185).
                let gap = match read {
                    Read::Wall(walk, piece, to) => m
                        .draft
                        .face(piece)
                        .and_then(|f| strip_gap(walk, &f.uv_enclosure()?, to)),
                    Read::Flat(piece, own, to) => flat_gap(&m.draft, piece, own, to),
                };
                let Some((gap, with)) = gap else {
                    continue;
                };
                if gap <= ops.coincidence(sa.accuracy(), sb.accuracy()) {
                    let backs = [material_back(ops.a, ga)?, material_back(ops.b, gb)?];
                    out.insert((pa, pb, with == (backs[0] == backs[1])));
                    bounding.insert(i);
                }
            }
        }
    }
    Ok((out, bounding))
}

/// Pieces of `a` and of `b` that are one strip, each with whether the operands' materials lie
/// on one side of it.
type StripPairs = BTreeSet<(FaceId, FaceId, bool)>;

/// How a pair of pieces is read as a strip: a cylinder's piece against a plane or a
/// cylinder, or a plane's piece against a plane.
enum Read<'a> {
    Wall(&'a Cylinder, FaceId, &'a Surface),
    Flat(FaceId, &'a Plane, &'a Plane),
}

/// The farthest any point of the piece `piece` of the plane `own` lies from the plane `to`,
/// and whether their normals agree. `None` where an edge of the piece is not a line.
///
/// Bounded by lines, the piece is a polygon of its plane, and the distance from `to` is
/// affine along it: its largest size is at a corner. Each corner's distance carries its
/// rounding (the pin's `PlanePos::signed_distance` bound).
fn flat_gap(draft: &Draft, piece: FaceId, own: &Plane, to: &Plane) -> Option<(f64, bool)> {
    let face = draft.face(piece)?;
    let origin = to.frame().origin();
    let normal = to.frame().z().as_vec();
    let mut gap: f64 = 0.0;
    for u in face.uses() {
        let edge = u.edge()?;
        if !matches!(
            edge.shape()?,
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let x = u.start()?.point();
        let rounding = gamma(16) * (x.to_vec().length() + origin.to_vec().length());
        gap = gap.max((x - origin).dot(normal).abs() + rounding);
    }
    Some((gap, own.frame().z().dot(*to.frame().z()) > 0.0))
}

/// The farthest any point of the cylinder `c` over `uv` lies from `s`, a plane or a cylinder
/// along `c`'s axis, and whether their normals agree at the middle. `None` where the strip
/// reaches a radius or more from its middle, or `s` is of another kind.
///
/// In a section square to the axis, the distance from `s` is monotone in the angle from one
/// direction to its opposite (the plane's normal, or away from the other axis), so the
/// farthest point of the strip's arc is an end of it or where it meets that line. An axis
/// off `s` by an angle adds at most the angle's sine over the strip's length.
fn strip_gap(c: &Cylinder, uv: &Extent2d, s: &Surface) -> Option<(f64, bool)> {
    let r = c.radius().mm();
    let mid = uv.mid();
    let [p, q, at] = [uv.x_min(), uv.x_max(), mid.x].map(|u| c.point(Point2::new(u, mid.y)));
    let half = p.distance(at).max(q.distance(at));
    if half >= r {
        return None;
    }
    let axis = c.frame().z().as_vec();
    let square = |d: Vec3, z: Vec3| d - z * d.dot(z);
    let foot = at - square(at - c.frame().origin(), axis);
    let (from, lean, normal) = match s {
        Surface::Plane(k) => {
            let n = k.frame().z().as_vec();
            (n, n.dot(axis).abs(), k.normal(mid).as_vec())
        }
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let n = square(at - k.frame().origin(), z) * k.sense().sign();
            (foot - k.frame().origin(), z.cross(axis).length(), n)
        }
        _ => return None,
    };
    let far = |x: Point3| match s {
        Surface::Plane(k) => (x - k.frame().origin()).dot(k.frame().z().as_vec()).abs(),
        Surface::Cylinder(k) => {
            let d = square(x - k.frame().origin(), k.frame().z().as_vec());
            (d.length() - k.radius().mm()).abs()
        }
        _ => f64::INFINITY,
    };
    let from = square(from, axis);
    let along = from * (r / from.length());
    let gap = [foot + along, foot - along]
        .into_iter()
        .filter(|x| x.distance(at) <= half)
        .chain([p, q])
        .map(far)
        .fold(0.0, f64::max);
    let long = 0.5 * uv.y_length() + r;
    Some((gap + lean * long, normal.dot(c.normal(mid).as_vec()) > 0.0))
}

/// Whether the operand's face `f` has its material behind it (on its back).
pub(crate) fn material_back(body: &Brep, f: FaceId) -> Result<bool, BooleanError> {
    let face = body
        .face(f)
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    Ok(face.shell(FaceSide::Back).region().is_solid())
}

/// The seeds' defect at the component of `f`.
fn seeds(owner: &BTreeMap<FaceId, (Side, FaceId)>, f: FaceId) -> BooleanError {
    let operand = owner.get(&f).map_or(Side::A, |o| o.0).operand();
    BooleanError::Defect(BooleanDefect::Seeds { operand, face: f })
}

/// A query's error at `side`'s draft face `f`.
fn bodyq(e: BodyqError, side: Side, f: FaceId) -> BooleanError {
    let operand = side.operand();
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        BodyqError::Unsupported(BodyqUnsupported::Nurbs { at }) => {
            BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                operand: side.other().operand(),
                at,
                site: crate::error::NurbsSite::Classify,
            })
        }
        BodyqError::Unsupported(BodyqUnsupported::NonManifold { at }) => {
            BooleanError::Unsupported(BooleanUnsupported::NonManifold { at })
        }
        _ => BooleanError::Defect(BooleanDefect::Classify { operand, face: f }),
    }
}

/// Whether the point `q` of a piece of `mine` (of `side`) lies on the coincident face
/// `theirs` of the other side: its foot on `theirs` within coincidence, and inside or
/// outside the face's region as the face's own test proves. `None` when the test cannot
/// tell (the foot lies near the region's boundary, or farther than coincidence).
///
/// The pieces are cut along `theirs`'s imprinted boundary, so a piece lies wholly in its
/// region or wholly out of it, and one point proves which: a sliver narrower than twice
/// the coincidence has every point within coincidence of that boundary, where a point
/// classification answers the boundary edge, not the face.
fn on_theirs(
    ops: Operands<'_>,
    side: Side,
    mine: FaceId,
    theirs: FaceId,
    q: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let (Some(fm), Some(ft)) = (ops.of(side).face(mine), ops.of(side.other()).face(theirs)) else {
        return Err(BooleanError::Defect(BooleanDefect::Draft));
    };
    let foot = face_foot(ft, side.other(), q, budget, stop)?;
    if foot.distance > ops.coincidence(fm.accuracy(), ft.accuracy()) {
        return Ok(None);
    }
    Ok(match foot.side {
        Some(UvSide::Inside) => Some(true),
        Some(UvSide::Outside) => Some(false),
        Some(UvSide::Near) | None => None,
    })
}

/// A point inside the draft face `f` of `side`, away from its boundary.
fn inside(ops: Operands<'_>, m: &Imprint, side: Side, f: FaceId) -> Result<Point3, BooleanError> {
    let _ = ops;
    let fail = BooleanError::Defect(BooleanDefect::Classify {
        operand: side.operand(),
        face: f,
    });
    let view = m.draft.face(f).ok_or(fail)?;
    let uv = view.inner_uv().ok_or(fail)?;
    Ok(view.surface().point(uv))
}

/// A union-find over faces.
pub(crate) struct Joins {
    up: BTreeMap<FaceId, FaceId>,
}

impl Joins {
    pub(crate) fn new(faces: impl Iterator<Item = FaceId>) -> Self {
        Self {
            up: faces.map(|f| (f, f)).collect(),
        }
    }

    /// The component's root: its lowest face.
    pub(crate) fn root(&mut self, f: FaceId) -> FaceId {
        let mut r = f;
        while let Some(&u) = self.up.get(&r) {
            if u == r {
                break;
            }
            r = u;
        }
        let mut x = f;
        while let Some(&u) = self.up.get(&x) {
            if u == x {
                break;
            }
            self.up.insert(x, r);
            x = u;
        }
        r
    }

    /// Joins the components of `f` and `g`; the lower root stays.
    pub(crate) fn join(&mut self, f: FaceId, g: FaceId) {
        let (rf, rg) = (self.root(f), self.root(g));
        if rf == rg || !self.up.contains_key(&rf) || !self.up.contains_key(&rg) {
            return;
        }
        let (lo, hi) = if rf < rg { (rf, rg) } else { (rg, rf) };
        self.up.insert(hi, lo);
    }
}
