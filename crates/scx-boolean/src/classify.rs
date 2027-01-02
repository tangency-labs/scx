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
//!   classified by [`classify_point_under`] at the middle of its first edge where the operands do
//!   not meet, or else at a point inside its first face.
//! - **The seeds' check.** Each seeded component is checked by a [`classify_point_under`] at one
//!   such edge middle, and one on the other side from its seed is
//!   [`BooleanDefect::Seeds`] (§14.35). A component with no free curve edge (a disk the
//!   sections alone bound) is not checked: a lone wrong piece leaves a section edge with
//!   one or three kept fins, which the build refuses, and a section whose sides are
//!   swapped flips its partner piece too, which has such an edge.
//!
//! A lying piece carries no contact, so it seeds nothing: the components on either side of
//! it are classified by a point (BQ2's first question, §14.29).

use std::borrow::Cow;
use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    Along, BodyqError, BodyqUnsupported, PointClass, classify_witness_sampled,
    classify_witness_under, sides_along,
};
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId, UvSide, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Proofs};
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use crate::band::band_class;
use crate::contact::{Parts, pair_accuracy};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{Coincidence, FaceFace};
use crate::geom::{Operands, Side, accuracy_near, face_foot, recorded};
use crate::guard::height_over;
use crate::imprint::Imprint;
use crate::plane_strip::{Between, plane_strip_class};
use crate::seam_strip::BLOCK;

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
    /// The face of the other operand each piece read [`Class::On`] was found on: the proof's
    /// own, [`Classes::lying`]'s among them. Edges alone name none: two pieces of one operand
    /// may have the same (a flat wall and the dome over it, one circle: PF6526). A piece has
    /// none where a point on an edge placed it and the faces there have different regions
    /// beside them ([`Placed::alone`]), and where only its component's first piece was placed.
    pub(crate) hosts: BTreeMap<FaceId, FaceId>,
    /// The other operand's face each piece of a coincident pair was read [`Class::On`] at its
    /// inside point (one point, which names a candidate: [`crate::film`] proves the piece).
    pub(crate) read_on: BTreeMap<FaceId, FaceId>,
    /// The indices in [`FaceFace::lying`] of the lying pieces that bound a strip
    /// ([`strips`]): the wall between such an edge and the face it lies in is one place with
    /// the face, dropped, not a wall of the result (`PF2751`).
    pub(crate) strip_edges: BTreeSet<usize>,
    /// The pieces [`strips`] read as one place, `a`'s then `b`'s: each pair a strip's
    /// faces, [`Class::On`] each other (PF2783 asks whether the selection drops them).
    pub(crate) strips: Vec<[FaceId; 2]>,
    /// The farthest the two pieces of each pair [`strips`] read stand apart, in mm, as it proved
    /// (PF6749): within the operands' coincidence, so past the zone where a face's own accuracy
    /// widens that. What a strip left out moves the result by is stated with it.
    pub(crate) strip_gaps: BTreeMap<[FaceId; 2], f64>,
    /// The pairs of [`Classes::strips`] whose planes cross inside the strip, each plane before
    /// the other on a part of it (PF9846).
    pub(crate) crossed: BTreeSet<[FaceId; 2]>,
    /// The same-side plane strip pairs [`strips`] set apart, each piece classified by itself
    /// (PF5222). Where the selection keeps both and they bound a film between them, that is
    /// gone as a one-place strip's is ([`crate::build`]), as thick as
    /// [`Classes::strip_gaps`] says: past the zone where a face's own accuracy widens the
    /// coincidence the strip was read in.
    pub(crate) apart: Vec<Apart>,
}

/// A same-side plane strip pair of two places ([`Classes::apart`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Apart {
    /// `a`'s piece, then `b`'s.
    pub(crate) pieces: [FaceId; 2],
    /// Every index in [`FaceFace::lying`] that bounds the strip.
    pub(crate) lying: BTreeSet<usize>,
    /// How a part of the strip stands the other way round ([`Contrary`]), where one does.
    pub(crate) contrary: Option<Contrary>,
}

/// The part of a strip of two places where its planes stand in the order that is not the one its
/// pieces are classified by ([`FlatGap::contrary`]). It is thinner than the resolution and goes with
/// the rest, with a record of its own ([`crate::removed::contrary_parts`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Contrary {
    /// How far apart the planes stand there at most, in mm.
    pub(crate) gap: f64,
    /// Whether `a`'s plane is the farther out of the materials there.
    pub(crate) a_out: bool,
}

/// The face of the other operand a piece was placed on by a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Placed {
    /// The face.
    on: FaceId,
    /// Whether it stands for every face the piece may lie on: `false` where the point lies on
    /// an edge and another face there places the piece as well, with other regions beside it
    /// ([`alike`]). The piece's class is the same on either; what lies beside it is not told.
    alone: bool,
}

/// Whether `faces` of `body` all have the same two regions beside them, whichever way each
/// faces: two pieces of one top do, the tops of two cells do not, nor a top and the wall between
/// the cells that ends on it. A selection that asks which regions lie beside a piece may then
/// read any of them.
pub(crate) fn alike(body: &Brep, faces: impl IntoIterator<Item = FaceId>) -> bool {
    let beside = |f: FaceId| {
        body.face(f).map(|f| {
            let [p, q] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().id());
            (p.min(q), p.max(q))
        })
    };
    let mut all = faces.into_iter().map(beside);
    let first = all.next().flatten();
    first.is_some() && all.all(|b| b == first)
}

/// How many edges' middles the fallback tries before a point inside the face.
const MIDDLES: usize = 4;

/// How the classification reads where a point lies against the other operand (row PF3304):
/// by the certified [`classify_point_under`], or, under the licence of the sampled arm of the
/// decision site [`DecisionSite::SampledRoots`](scx_num::cert::DecisionSite::SampledRoots), by
/// the pin's ray fire ([`classify_point_sampled`]), as the pin's Boolean reads its rays'
/// crossings with "Certify geometry" off (#25788). The licence is only the sampled arm's, so a
/// Prove arm cannot reach the sampled reading.
#[derive(Clone, Copy)]
pub(crate) struct Reading<'l, 'f>(Rays<'l, 'f>);

/// The two arms of [`Reading`].
#[derive(Clone, Copy)]
enum Rays<'l, 'f> {
    Certified(Proofs),
    Sampled(&'l Licence<'f>),
}

impl<'l, 'f> Reading<'l, 'f> {
    /// The certified reading, the Prove arm's. A net that states an estimate is read as
    /// `proofs` has it, as the face pairs read it ([`classify_point_under`], row PF7071): proved
    /// first under Prove, on its word under Defer, where the result owes its proof.
    pub(crate) const fn certified(proofs: Proofs) -> Self {
        Self(Rays::Certified(proofs))
    }

    /// The sampled arm's reading, under its `licence`.
    pub(crate) const fn sampled(licence: &'l Licence<'f>) -> Self {
        Self(Rays::Sampled(licence))
    }

    /// Where the open piece or stretch `p` was taken from lies against `body`, read this way: on an
    /// edge or a face, or in a region, never on a vertex.
    pub(crate) fn class(
        self,
        body: &Brep,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<PointClass, BodyqError> {
        match self.0 {
            Rays::Sampled(licence) => classify_witness_sampled(licence, body, p, budget, stop),
            Rays::Certified(proofs) => classify_witness_under(body, p, proofs, budget, stop),
        }
    }
}

/// Classifies every face of `m`'s draft against the other operand. A defect at a piece
/// ([`BooleanDefect::Seeds`], [`BooleanDefect::Classify`]) names the operand's face the piece
/// was cut from, in the caller's numbering (`PF3597`): the draft's own numbering runs past
/// the operands' (SolidCraft read "operand 1: f286" of a tool of 3 faces).
pub(crate) fn classify(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Classes, BooleanError> {
    classify_pieces(ops, ff, m, read, budget, stop).map_err(|e| in_operand(e, m))
}

/// `e` with a piece it names ([`BooleanDefect::Seeds`], [`BooleanDefect::Classify`]) named by
/// the operand and face of the operand the imprint cut it from. Every draft face is a piece
/// of one operand face (`Imprint::pieces`); one that is not is named as the draft has it.
pub(crate) fn in_operand(e: BooleanError, m: &Imprint) -> BooleanError {
    let of = |piece: FaceId| {
        m.pieces
            .iter()
            .find(|(_, pieces)| pieces.contains(&piece))
            .map(|(&(side, face), _)| (side.operand(), face))
    };
    match e {
        BooleanError::Defect(BooleanDefect::Seeds { face, .. })
            if let Some((operand, face)) = of(face) =>
        {
            BooleanError::Defect(BooleanDefect::Seeds { operand, face })
        }
        BooleanError::Defect(BooleanDefect::Classify { face, .. })
            if let Some((operand, face)) = of(face) =>
        {
            BooleanError::Defect(BooleanDefect::Classify { operand, face })
        }
        e => e,
    }
}

/// [`classify`], its defects naming the draft's pieces.
fn classify_pieces(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    read: Reading<'_, '_>,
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
    let mut read_on: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // A broad face can meet many coplanar caps. Its draft pieces stay fixed
    // through the walk. Scan each piece once, keeping the plane coordinates
    // of the very point used to ask the other operand.
    let mut samples = BTreeMap::new();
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
                let (q, uv) = match samples.entry(p) {
                    std::collections::btree_map::Entry::Occupied(e) => *e.get(),
                    std::collections::btree_map::Entry::Vacant(e) => *e.insert(sample(m, side, p)?),
                };
                if !in_band(ops, side, (q, uv), (mine, theirs), c) {
                    continue;
                }
                let other = ops.of(side.other());
                let ot = on_theirs(ops, side, mine, theirs, q, budget, stop)?;
                let g = match ot {
                    Some(true) => theirs,
                    Some(false) => continue,
                    None => {
                        match read
                            .class(other, q, budget, stop)
                            .map_err(|e| bodyq(e, side, p))?
                        {
                            PointClass::On(Entity::Face(g)) => g,
                            // On a seam of theirs, which has their region on both its sides: a
                            // seam's place is the surface's, not the piece's (PF9820: the half
                            // of a ball less the same ball cut a hair farther out, its middle on
                            // the other's seam).
                            PointClass::On(Entity::Edge(e))
                                if seam_face(other, e) == Some(theirs) =>
                            {
                                theirs
                            }
                            _ => continue,
                        }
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
                read_on.insert(p, g);
            }
        }
    }
    let mut hosts = read_on.clone();
    let mut beside = BTreeMap::new();
    let Strips {
        pairs: strip_pairs,
        bounding: strip_edges,
        apart,
        gaps: strip_gaps,
        crossed,
    } = strips(
        ops,
        ff,
        m,
        (&owner, &read_on, &coincident),
        &mut beside,
        budget,
        stop,
    )?;
    let strip_faces = strip_pairs.iter().map(|&(pa, pb, _)| [pa, pb]).collect();
    for (pa, pb, same) in strip_pairs {
        for [p, q] in [[pa, pb], [pb, pa]] {
            on.entry(p).or_insert(Class::On { same });
            if let Some(&(_, g)) = owner.get(&q) {
                hosts.entry(p).or_insert(g);
            }
        }
    }
    mouth_walls(ops, ff, m, &mut on, &mut hosts, read, budget, stop)?;
    // Where the operands meet: an edge with fins of both, a cut, or an edge
    // of a piece on the other operand (it lies on the other operand too: the max rule's one
    // place, even where stage 4 left it no cut, as for a lying curve dropped as a touch).
    let mut met = Met::new(&m.points);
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
            met.edges.insert(e.id());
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
    // PF5222: each piece of a same-side plane pair `strips` set apart is in the region the other
    // operand has on its side of the other piece's face ([`crate::plane_strip`]). The sections'
    // sides beside it read past the strip, within the tolerance of both planes, and seed nothing.
    let mut proved = BTreeSet::new();
    let mut apart_pairs = Vec::new();
    let mut between = Between::new(ops);
    for (pieces, (a_out, lying, contrary)) in apart {
        let [Some(&(_, ga)), Some(&(_, gb))] = pieces.map(|p| owner.get(&p)) else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        for (side, p) in Side::BOTH.into_iter().zip(pieces) {
            let farther = a_out == (side == Side::A);
            let c = plane_strip_class(&mut between, m, (side, p), [ga, gb], farther, budget, stop)?;
            put(&mut answer, &owner, &mut set, p, c)?;
            proved.insert(set.root(p));
        }
        apart_pairs.push(Apart {
            pieces,
            lying,
            contrary: contrary.map(|gap| Contrary { gap, a_out: !a_out }),
        });
    }
    // Seeds.
    let mut parts: [BTreeMap<FaceId, Parts>; 2] = Default::default();
    let mut unclear: Vec<(FaceId, Class)> = Vec::new();
    for (s, &edge) in ff.sections.iter().zip(&m.sections) {
        // A section folded into the lying piece it doubled (`PF2794`) is that piece's edge
        // now, which seeds nothing (below); so is a weld's curve (PF2785).
        if m.folded.binary_search(&edge).is_ok()
            || ff.welds.iter().any(|w| w.pairs().any(|p| p == s.faces))
        {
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
                .filter(|f| {
                    side_of(f.face) == Some(side)
                        && !on.contains_key(&f.face)
                        && !proved.contains(&set.root(f.face))
                })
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
            // PF12536: a line of a wall that runs along a plane is where the two cross, though the wall comes
            // back through the plane before it is their coincidence off it: read as near as the line is known.
            let coincidence =
                match crate::flat_dip::is_ruling(ops, (side, fm, ft), s, budget, stop)? {
                    Some(near) => near,
                    None => ops.coincidence(acc_a, acc_b),
                };
            let along = Along {
                curve: &s.curve,
                span: s.t,
                contact: s.contact,
                coincidence: Length::from_mm(coincidence),
            };
            // PF6889: two balls that cross in a circle part along it in closed form, chosen by the
            // pair before any side is read. perf: one closed form in place of the samples.
            let zone = ops.a.resolution().zone().mm();
            let sides = if let Some(x) = crate::ball_ring::sides(fm, ft, &along, zone) {
                x
            } else {
                match sides_along(fm, ft, &along, budget, stop) {
                    Ok(x) => x,
                    Err(BodyqError::Unsupported(BodyqUnsupported::NoClearSide { .. })) => continue,
                    Err(e) => return Err(bodyq(e, side, mine)),
                }
            };
            let other = ops.of(side.other());
            for f in mine_fins {
                let [left, right] = sides.clear;
                let (r, clear) = match f.sense {
                    Sense::Forward => (sides.left, left),
                    Sense::Reversed => (sides.right, right),
                };
                let class = class_of(other, r);
                if clear {
                    put(&mut answer, &owner, &mut set, f.face, class)?;
                } else {
                    unclear.push((f.face, class));
                }
            }
        }
    }
    // PF7411: a side the faces end on before they part there seeds only a component that no clear
    // side does (two walls whose own seams are their touch), and only where no edge's middle is placed
    // in a region: a point is sure where such a side is a guess of what lies past the face's end. At the
    // end of a strip two faces share, the wall already a hair off the plane and turning back to
    // it behind the block, the side read was the one past the block (#1980).
    let seeded: BTreeSet<FaceId> = unclear
        .iter()
        .map(|&(f, _)| set.root(f))
        .filter(|r| answer.contains_key(r))
        .collect();
    let mut placed = BTreeSet::new();
    for (f, class) in unclear {
        let root = set.root(f);
        if seeded.contains(&root) || placed.contains(&root) {
            continue;
        }
        stop.check()?;
        // perf: the points the check below asks, asked here instead
        let own = [f];
        let faces = comps.get(&root).map_or(&own[..], Vec::as_slice);
        let side = owner.get(&f).map(|&(side, _)| side);
        let point = side.map(|side| by_middles(ops, m, side, faces, &met, read, budget, stop));
        match point {
            Some(Ok(Some(Middle { class, sure: true }))) => {
                put(&mut answer, &owner, &mut set, root, class)?;
                placed.insert(root);
            }
            // a point the query cannot place says nothing, as in the check below
            None | Some(Ok(_) | Err(BooleanError::Defect(BooleanDefect::Classify { .. }))) => {
                put(&mut answer, &owner, &mut set, f, class)?;
            }
            Some(Err(e)) => return Err(e),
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
        if placed.contains(&set.root(root)) {
            continue;
        }
        // A strip's class is proved by the pair: the strip lies within the tolerance of the other
        // operand's plane, where a point on its edges is sure of no side (PF5222).
        if proved.contains(&set.root(root)) {
            continue;
        }
        if matches!(seed, Class::On { .. }) {
            continue;
        }
        let Some(&(side, _)) = owner.get(&root) else {
            continue;
        };
        stop.check()?;
        check_seed(ops, m, side, faces, &met, seed, read, budget, stop)?;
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
        // PF4383: a band between the circles a cone or a cylinder and a ball centred on its axis cross in
        // takes the class of the material just past it (`crate::band`, the pin's
        // `band_witness`, which `classify_remaining` reads before any point).
        let mut banded = None;
        for (i, &f) in faces.iter().enumerate() {
            if i.is_multiple_of(BLOCK) {
                stop.check()?;
            }
            banded = band_class(&mut between, m, &owner, side, f, budget, stop)?;
            if banded.is_some() {
                break;
            }
        }
        if let Some(c) = banded {
            put(&mut answer, &owner, &mut set, root, c)?;
            continue;
        }
        // PF9323: a lone piece across a slit from a face of the other operand, all of it within the
        // coincidence of that face: its side of the face where its height past rounding proves it.
        if let &[f] = faces.as_slice()
            && let Some(&g) = beside.get(&f)
            && let Some(&(_, mine)) = owner.get(&f)
        {
            let q = inside(ops, m, side, f)?;
            if let Some(c) = exact_side(ops, side, q, mine, g, budget, stop)? {
                put(&mut answer, &owner, &mut set, root, c)?;
                continue;
            }
        }
        let (c, on) = by_point(ops, m, side, faces, &met, read, budget, stop)?;
        if let Some(Placed { on: g, alone }) = on {
            lying.insert(root, g);
            if alone {
                hosts.insert(root, g);
            }
        }
        put(&mut answer, &owner, &mut set, root, c)?;
    }
    let copies = copies(ops, m, &owner, &comps, &lying, &answer, &mut set);
    let mut class = BTreeMap::new();
    for &f in owner.keys() {
        let c = answer
            .get(&set.root(f))
            .copied()
            .ok_or_else(|| seeds(&owner, f))?;
        class.insert(f, c);
    }
    for (p, g, c) in copies {
        class.insert(p, c);
        lying.insert(p, g);
        hosts.insert(p, g);
    }
    Ok(Classes {
        owner,
        class,
        lying,
        hosts,
        read_on,
        strip_edges,
        strips: strip_faces,
        strip_gaps,
        crossed,
        apart: apart_pairs,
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
            .filter(|(s, _)| w.pairs().any(|p| p == s.faces))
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
        // Across a block's edge (PF4075): the edge's stretch within the band's box, between
        // the plane's face and its neighbour, bounds the band as the weld's curves do. Where
        // the neighbour's arc lies within the reach of that edge (its band thinner than the
        // reach), the arc was read along the edge and the stretch is where the ball's band
        // ends on that side.
        let pick = |[a, b]: [FaceId; 2], side: Side| match side {
            Side::A => a,
            Side::B => b,
        };
        let mut bounds = edges.clone();
        // A stretch of either face's own edge (a ball's seam beside its pole) that the weld's
        // curve runs along within the reach stands for that piece of the curve (stage 4 reads
        // the piece along the edge and writes the edge's stretch as lying on the other face,
        // PF3419): it bounds the band as the curve does (PF4085: a circle round a pole that
        // leaves along the seam's meridian, its piece from the seam's crossing to the pole
        // read along the seam). Only a lying piece of the weld's pair that meets one of the
        // weld's edges at a vertex and lies within the band's box.
        let ends_of = |e: EdgeId| m.draft.edge(e).map(scx_brep::Edge::ends);
        let weld_ends: BTreeSet<_> = edges.iter().filter_map(|&e| ends_of(e)).flatten().collect();
        for (l, piece) in ff.lying.iter().zip(&m.lying) {
            let Some(e) = *piece else { continue };
            let other = match l.side {
                Side::A => 1,
                Side::B => 0,
            };
            let pair = w.pairs().any(|p| p.get(other) == Some(&l.face));
            if pair
                && ends_of(e).is_some_and(|v| v.iter().any(|x| weld_ends.contains(x)))
                && within(e)
            {
                bounds.insert(e);
            }
        }
        if let Some(b) = &w.beside {
            // The plane's side: the one whose face differs between the two pairs.
            let side = if b.faces[0] == w.faces[0] {
                Side::B
            } else {
                Side::A
            };
            let (plane, nb) = (pick(w.faces, side), pick(b.faces, side));
            for (&f, &(s, of)) in owner {
                if (s, of) != (side, plane) {
                    continue;
                }
                for e in uses(f) {
                    let next = m
                        .draft
                        .edge(e)
                        .is_some_and(|v| v.fins().any(|x| owner.get(&x.face) == Some(&(side, nb))));
                    if next && within(e) {
                        bounds.insert(e);
                    }
                }
            }
        }
        for side in Side::BOTH {
            // The weld's faces on this side and the other's: one each, or across a block's
            // edge (PF4075) the ball's one and the block's two.
            let mine: BTreeSet<FaceId> = w.pairs().map(|p| pick(p, side)).collect();
            let theirs: BTreeSet<FaceId> = w.pairs().map(|p| pick(p, side.other())).collect();
            // The band is seeded on any of this side's weld faces, beside a weld's curve, and
            // flooded on the weld's own face alone: a neighbour's piece across the edge's
            // stretch is its face's, not the band's (the stretch bounds the band).
            let seeds = |f: FaceId| {
                owner
                    .get(&f)
                    .is_some_and(|&(s, of)| s == side && mine.contains(&of))
            };
            let ours = |f: FaceId| owner.get(&f) == Some(&(side, pick(w.faces, side)));
            let mut band = BTreeSet::new();
            for &e in &edges {
                for f in m.draft.edge(e).ok_or_else(refused)?.fins() {
                    if seeds(f.face) && uses(f.face).into_iter().all(within) {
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
                    // A pole's collapsed edge is a point: pieces meeting there only touch
                    // (the weld's circle cut at the pole, PF3997), and are not flooded
                    // across it.
                    let collapsed = matches!(
                        m.draft.edge(e).and_then(scx_brep::Edge::shape),
                        Some(EdgeShape::Collapsed)
                    );
                    if bounds.contains(&e) || collapsed {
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
                            Some(&(s, f)) if s != side && theirs.contains(&f) => {}
                            _ if ours(x.face) || band.contains(&x.face) => {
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
            let face = theirs
                .first()
                .and_then(|&t| other.face(t))
                .ok_or_else(refused)?;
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

/// Marks [`Class::On`] each piece of a pair whose mouth closes a union's crevice
/// ([`FaceFace::crevices`], [`crate::mouth`]) that one of the pair's own sections (a mouth
/// line) bounds and whose inside point lies on the pair's other face: a wall of the crevice,
/// between its lines, where the two faces lie within the zone of each other and are one place
/// ([`lies_on`], as the fallback reads such a piece, PF2787). Decided before the seeds: within
/// the zone of the other's boundary, a section of a third face that bounds the wall reads a
/// side of it no point test is sure of. A wall's mouth (a subtraction's) is not read here:
/// its pieces between the lines are the wall the selection leaves out, by their seeds.
///
/// The walls are mostly one strip already ([`strips`]: both bounded by the same edges).
/// Where a third face cuts them, their ends differ: two pins tilted across their touch through
/// a block's bottom (PF2995, tilt -0.7 to -0.86), whose crevice walls end at the first pin's
/// rim on one and at the second pin's own section of the bottom on the other, 1.3 zones
/// apart. There the second pin's section seeded its wall out of the first operand and the
/// mouth line seeded it in (`Defect(Seeds)`).
///
/// A wall runs on over an edge inside the crevice into the next piece of its face, which no mouth
/// line need bound: where the plane ends in a corner inside the mouth, the corner's edge closes
/// the crevice on that side, and the cylinder's seam on the touch line parts the wall there from
/// the one the mouth's one line bounds (PF8417: read as a lone piece beside the plane's part
/// outside the crevice, it was kept, `Defect(Build)`). Such a piece is read the same way. The walk
/// crosses the operand's own edges alone: a section or a lying edge of any pair ends it, and so
/// does a piece another face hosts.
// perf: one inside point and one point query per piece of a crevice's pair a mouth line
// bounds or that such a wall runs on into, only in a union that closed a crevice.
fn mouth_walls(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    on: &mut BTreeMap<FaceId, Class>,
    hosts: &mut BTreeMap<FaceId, FaceId>,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for &pair in &ff.crevices {
        let mouth: BTreeSet<EdgeId> = ff
            .sections
            .iter()
            .zip(&m.sections)
            .filter(|(s, _)| s.faces == pair)
            .map(|(_, &e)| e)
            .collect();
        if mouth.is_empty() {
            continue;
        }
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (pair[0], pair[1]),
                Side::B => (pair[1], pair[0]),
            };
            let Some(pieces) = m.pieces.get(&(side, mine)) else {
                continue;
            };
            let edges = |p: FaceId| -> Vec<EdgeId> {
                m.draft
                    .face(p)
                    .map_or_default(|f| f.uses().map(|u| u.record().edge).collect())
            };
            let mut todo: Vec<FaceId> = pieces
                .iter()
                .copied()
                .filter(|&p| edges(p).iter().any(|e| mouth.contains(e)))
                .collect();
            let mut read_of: BTreeSet<FaceId> = todo.iter().copied().collect();
            let mut next = 0;
            while let Some(&p) = todo.get(next) {
                next += 1;
                // The pieces across an edge of the operand's own from a wall. A section or an
                // edge of the other operand (`m.cuts`) ends the wall: what lies past it is
                // another face's to say.
                let beyond = |read_of: &mut BTreeSet<FaceId>, todo: &mut Vec<FaceId>| {
                    for e in edges(p)
                        .into_iter()
                        .filter(|e| m.cuts.binary_search(e).is_err())
                    {
                        for f in m.draft.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                            if pieces.contains(&f.face) && read_of.insert(f.face) {
                                todo.push(f.face);
                            }
                        }
                    }
                };
                // A wall read before runs on too, where it is this pair's.
                let known = on.contains_key(&p);
                if known && hosts.get(&p).is_some_and(|h| *h != theirs) {
                    continue;
                }
                stop.check()?;
                let q = inside(ops, m, side, p)?;
                let other = ops.of(side.other());
                let pc = read
                    .class(other, q, budget, stop)
                    .map_err(|e| bodyq(e, side, p))?;
                // On the other face, or on its seam or an edge that only splits its surface
                // (a cylinder's seam on the touch line, PF3562: a plane split across the line
                // lets a third face's section seed the wall before the fallback reads it).
                let one = Placed {
                    on: theirs,
                    alone: true,
                };
                let on_theirs = match pc {
                    PointClass::On(Entity::Face(g)) => (g == theirs).then_some(one),
                    PointClass::On(Entity::Edge(e)) if seam_face(other, e) == Some(theirs) => {
                        Some(one)
                    }
                    PointClass::On(Entity::Edge(e)) => split_face(other, e, |g| g == theirs)?,
                    _ => None,
                };
                let Some(at) = on_theirs else {
                    continue;
                };
                if known {
                    beyond(&mut read_of, &mut todo);
                } else if let Some(c) = lies_on(ops, m, side, mine, p, theirs, false, budget, stop)?
                {
                    on.insert(p, c);
                    if at.alone {
                        hosts.insert(p, theirs);
                    }
                    beyond(&mut read_of, &mut todo);
                }
            }
        }
    }
    Ok(())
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

/// The pieces of the other side that are copies of a piece found lying on a plane face of
/// theirs by its point ([`by_point`], [`lies_on`]): a piece of that plane face, a component
/// of its own, bounded by exactly the same edges. Each comes with the lying piece's own face
/// and its class.
///
/// The two bound one closed region: the lying piece within its reach of the plane (what
/// [`lies_on`] proved of its box), the copy on the plane, so the region, whose boundary lies
/// in the slab of that reach on the plane's side, lies in the slab too (a bounded region lies
/// in the convex hull of its boundary). No solid thicker than the reach is between them: they
/// are one place, as two pieces each found on the other's face are, and each goes by the
/// coincident pair's rule. A face of another kind gives no slab, so no copy.
///
/// Where a lens under the resolution is cut from both operands, one side's piece can find
/// no clear side along its section and be placed by its point, while the other's is seeded
/// across the same section by a crossing a hair deep (PF3434: a weld tack's tip 1e-9 past a
/// stem's end face; the dome's quarter-lens is read on the end face, the end face's
/// quarter-lens, 2.2e-9 at its deepest, was seeded inside the dome, and the selection kept
/// it alone, its rim with one face).
// perf: one edge-set comparison per piece of the plane face, for each piece placed lying by
// its point on a plane face (rare).
fn copies(
    ops: Operands<'_>,
    m: &Imprint,
    owner: &BTreeMap<FaceId, (Side, FaceId)>,
    comps: &BTreeMap<FaceId, Vec<FaceId>>,
    lying: &BTreeMap<FaceId, FaceId>,
    answer: &BTreeMap<FaceId, Class>,
    set: &mut Joins,
) -> Vec<(FaceId, FaceId, Class)> {
    let edges = |f: FaceId| -> BTreeSet<EdgeId> {
        m.draft
            .face(f)
            .map_or_default(|v| v.uses().map(|u| u.record().edge).collect())
    };
    let mut out = Vec::new();
    for (&f, &g) in lying {
        let Some(&(side, mine)) = owner.get(&f) else {
            continue;
        };
        let other = side.other();
        let plane = ops
            .of(other)
            .face(g)
            .is_some_and(|face| matches!(face.surface(), Surface::Plane(_)));
        let Some(&c @ Class::On { .. }) = answer.get(&set.root(f)) else {
            continue;
        };
        if !plane {
            continue;
        }
        let bounds = edges(f);
        for &p in m.pieces.get(&(other, g)).into_iter().flatten() {
            let alone = comps.values().any(|v| v.as_slice() == [p]);
            if alone && !lying.contains_key(&p) && edges(p) == bounds {
                out.push((p, mine, c));
            }
        }
    }
    out
}

/// Where the operands meet, for the edge-middle tests of every component.
/// One vertex may stand for several merged points. Keep the point order in
/// the imprint, borrowing it here when the ids are already in order.
pub(crate) struct Met<'a> {
    edges: BTreeSet<EdgeId>,
    points: &'a [VertexId],
    ordered: OnceCell<Cow<'a, [VertexId]>>,
}

impl<'a> Met<'a> {
    pub(crate) fn new(points: &'a [VertexId]) -> Self {
        Self {
            edges: BTreeSet::new(),
            points,
            ordered: OnceCell::new(),
        }
    }

    fn merged(&self, v: VertexId) -> bool {
        // Only a component that tries an edge middle needs the index.
        // Leave short lists in place, even when they are not ordered.
        if self.points.len() <= 16 {
            return self.points.contains(&v);
        }
        let vertices = self.ordered.get_or_init(|| {
            let mut ids = Cow::Borrowed(self.points);
            if !self.points.is_sorted() {
                ids.to_mut().sort_unstable();
            }
            ids
        });
        vertices.binary_search(&v).is_ok()
    }
}

/// The class of a component of `side` with `faces`, by [`classify_point_under`] against the
/// other operand, with the face of the other it lies on where [`lies_on`] placed it.
fn by_point(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &Met<'_>,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Class, Option<Placed>), BooleanError> {
    let first = *faces
        .first()
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    point_class(ops, m, side, faces, met, read, budget, stop)?.ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::Classify {
            operand: side.operand(),
            face: first,
        })
    })
}

/// Checks a seeded component of `side` with `faces` by [`classify_point_under`] at the middle of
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
    met: &Met<'_>,
    seed: Class,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(&first) = faces.first() else {
        return Ok(());
    };
    match by_middles(ops, m, side, faces, met, read, budget, stop) {
        Ok(Some(c)) if c.class != seed => Err(BooleanError::Defect(BooleanDefect::Seeds {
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
    met: &Met<'_>,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Class, Option<Placed>)>, BooleanError> {
    if let Some(c) = by_middles(ops, m, side, faces, met, read, budget, stop)? {
        return Ok(Some((c.class, None)));
    }
    let first = *faces
        .first()
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    let other = ops.of(side.other());
    let q = inside(ops, m, side, first)?;
    let pc = read
        .class(other, q, budget, stop)
        .map_err(|x| bodyq(x, side, first))?;
    let one = |on| Placed { on, alone: true };
    let at = match pc {
        PointClass::In(r) => return Ok(Some((class_of(other, r), None))),
        PointClass::On(Entity::Face(g)) => one(g),
        // On a seam, an edge with one face on both sides, of a face whose pair stage 4 opened
        // at a pinch: on that face (PF2786: a mouth's piece on a plane within the zone of a
        // ball, its inside point on the ball's seam).
        PointClass::On(Entity::Edge(e))
            if let Some(g) = seam_face(other, e)
                && opened_with(m, side, first, g) =>
        {
            one(g)
        }
        // On a seam of the other, for a lone piece: on the seam's face where the whole piece
        // is, as for a point on that face below (PF4183: a union of two cylinders leaning a
        // hair, the lens strip of one between the crossing curves, its middle on the other's
        // seam lying along the touch line).
        PointClass::On(Entity::Edge(e))
            if faces.len() == 1
                && let Some(g) = seam_face(other, e)
                && let Some(&(_, mine)) = m
                    .pieces
                    .iter()
                    .find_map(|(k, ps)| ps.contains(&first).then_some(k))
                && let Some(c) = lies_on(ops, m, side, mine, first, g, true, budget, stop)? =>
        {
            return Ok(Some((c, Some(one(g)))));
        }
        // On an edge that only splits the other's surface (a user's split along a crevice's
        // line, PF3561), of a face whose pair stage 4 opened at a pinch: on that face, as on
        // a seam (the middle of a crevice's strip on the cylinder lies on the split).
        PointClass::On(Entity::Edge(e))
            if let Some(at) = split_face(other, e, |g| opened_with(m, side, first, g))? =>
        {
            at
        }
        // On an edge or vertex of the other, a point says nothing of the side the piece lies
        // on (the pin's classify_remaining takes its next point, #6472): the piece's other
        // inside points place it, as after a face below (PF902: a chamfer plane touched along
        // a pocket's upright edge, whose first inside point fell on that edge).
        PointClass::On(w) => {
            if let Some(c) = across(ops, m, side, first, read, budget, stop)? {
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
    let g = at.on;
    if (faces.len() == 1 || opened_with(m, side, first, g))
        && let Some(c) = lies_on(ops, m, side, mine, first, g, false, budget, stop)?
    {
        return Ok(Some((c, Some(at))));
    }
    match across(ops, m, side, first, read, budget, stop)? {
        Some(c) => Ok(Some((c, None))),
        None => match exact_side(ops, side, q, mine, g, budget, stop)? {
            Some(c) => Ok(Some((c, None))),
            None => Err(BooleanError::Refused(BooleanRefusal::ThinWall {
                operand: side.operand(),
                face: mine,
                against: g,
            })),
        },
    }
}

/// PF3434 (ruling 12-12, Q2): the side of the other operand's face `g` that `q` (an
/// inside point of a piece every inside point of which `classify_point` read On `g`) stands
/// on, where its height off `g`'s surface passes what the inputs cannot tell apart: the two
/// faces' recorded accuracies, the rounding of copies at the operands' size, and the gap
/// the foot's search certified ([`scx_surface::Surface::invert_gapped`], `GAP_REL` of the
/// net's diagonal plus the distance). `On` is `classify_point`'s reading within the
/// coincidence; a height past that sum is a proved side, not a tolerance (a weld tack's
/// end face piece, its pole 1e-8..1e-5 past the face, 5.5e-9..7e-6 off the dome, the sum
/// 5e-11..7e-11). An analytic face's foot is its closed form, with no search gap (PF3843:
/// a cone hollowed to a wall just over the resolution at its base, thinning to the apex both
/// share, every inside point within the coincidence of the outer cone and 3e-6..6e-6 inside
/// it). `None` where `g` is of another kind (a swept or offset surface) or the height is
/// within the sum: the piece stays unplaced ([`BooleanRefusal::ThinWall`]).
// perf: one certified foot and one normal per piece left unplaced by every other reading.
pub(crate) fn exact_side(
    ops: Operands<'_>,
    side: Side,
    q: Point3,
    mine: FaceId,
    g: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let other = ops.of(side.other());
    let (Some(gf), Some(mf)) = (other.face(g), ops.of(side).face(mine)) else {
        return Ok(None);
    };
    let s = gf.surface();
    let surface_err = |e| {
        BooleanError::of_surface(
            e,
            side.other().operand(),
            g,
            crate::error::NurbsSite::SurfaceFoot,
        )
    };
    let closed = s.is_analytic();
    // An analytic kind's foot is its closed form, within the rounding of copies the bound
    // already holds (PF3843: a cone's wall just above the resolution at its base, thinning
    // to the apex it shares with the other's, every inside point within the coincidence).
    let found = if closed {
        Some((
            s.invert(q, None, None, budget, stop).map_err(surface_err)?,
            0.0,
        ))
    } else {
        s.invert_gapped(q, None, None, budget, stop)
            .map_err(surface_err)?
    };
    let Some((foot, gap)) = found else {
        return Ok(None);
    };
    let foot = foot.into_foot();
    let Some(n) = s.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let h = (q - foot.point).dot(n.as_vec());
    let acc = |r: Option<scx_num::units::Accuracy>| r.map_or(0.0, |a| a.length().mm());
    let bound = acc(gf.accuracy())
        + acc(mf.accuracy())
        + scx_num::tol::rounding_of_copies(ops.size()).mm()
        + gap;
    // within the sum, or not a number: no proved side
    if h.is_nan() || h.abs() <= bound {
        return Ok(None);
    }
    let region = gf
        .shell(if h > 0.0 {
            FaceSide::Front
        } else {
            FaceSide::Back
        })
        .region();
    Ok(Some(if region.is_solid() {
        Class::In(region.id())
    } else {
        Class::Out(region.id())
    }))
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

/// A face of the edge `e` of `body` that `pick` takes, where `e` only splits one surface
/// ([`crate::mouth::split_of`]): `None` for any other edge, or where `pick` takes none.
///
/// # Errors
///
/// As [`crate::mouth::split_of`].
fn split_face(
    body: &Brep,
    e: EdgeId,
    pick: impl Fn(FaceId) -> bool,
) -> Result<Option<Placed>, BooleanError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let Some(face) = edge.fins().next().and_then(|f| body.face(f.face)) else {
        return Ok(None);
    };
    if !crate::mouth::split_of(body, edge, face)? {
        return Ok(None);
    }
    let on = edge.fins().map(|f| f.face).find(|&g| pick(g));
    let alone = alike(body, edge.fins().map(|f| f.face));
    Ok(on.map(|on| Placed { on, alone }))
}

/// [`Class::On`] for the lone plane draft face `f` of `side` by [`lies_on`] against the plane
/// faces of the other operand at its edge `e`, with the first face that places it, and whether
/// the others that do have the same regions beside them: `None` when none
/// does, when two place it differently, or for a face or neighbour of another kind. Planes
/// only: a curved sliver within the reach of a plane across an edge (a ball's zone under a
/// bore's cap, `ops_cases`' clipped sphere at z -8) is no coincident face, and stays
/// unplaced.
///
/// A procedural face on either side is read too, against a face it runs along (the
/// normals within 45 degrees at the piece's inside point and its foot, [`runs_along`]),
/// whose bound [`sheet_far`] gives (PF3987: a thread turned 1e-9 into a rod leaves the lens
/// strip between the rod's wall and the thread's flank alone, every inside point on the
/// flank's edge with the thread's cap; the cap stands square to the strip, near it only at
/// the corner, and places nothing).
fn on_edge_face(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Class, Option<Placed>)>, BooleanError> {
    let Some(&(_, mine)) = m
        .pieces
        .iter()
        .find_map(|(k, ps)| ps.contains(&f).then_some(k))
    else {
        return Ok(None);
    };
    let plane = |s: &Surface| matches!(s, Surface::Plane(_));
    let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
    let Some(own) = m.draft.face(f).map(Face::surface) else {
        return Ok(None);
    };
    let other = ops.of(side.other());
    let Some(edge) = other.edge(e) else {
        return Ok(None);
    };
    let mut placed: Option<(Class, FaceId)> = None;
    let mut by = Vec::new();
    for g in edge.fins().map(|fin| fin.face) {
        let Some(gs) = other.face(g).map(Face::surface) else {
            continue;
        };
        let read = if plane(own) && plane(gs) {
            true
        } else if procedural(own) || procedural(gs) {
            runs_along(ops, m, side, f, g, budget, stop)?
        } else {
            false
        };
        if !read {
            continue;
        }
        let Some(c) = lies_on(ops, m, side, mine, f, g, false, budget, stop)? else {
            continue;
        };
        match placed {
            None => placed = Some((c, g)),
            Some((d, _)) if d == c => {}
            Some(_) => return Ok(None),
        }
        by.push(g);
    }
    let alone = alike(other, by);
    Ok(placed.map(|(c, on)| (c, Some(Placed { on, alone }))))
}

/// Whether the draft face `f` of `side` runs along the other operand's face `g`: their
/// normals at `f`'s inside point and its foot on `g` within 45 degrees, either way. A face
/// near a piece only across a corner stands square to it.
// perf: one foot, for a lone piece on an edge with a procedural face only.
fn runs_along(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
    g: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(view), Some(gb)) = (m.draft.face(f), ops.of(side.other()).face(g)) else {
        return Ok(false);
    };
    let Some(uv) = view.inner_uv() else {
        return Ok(false);
    };
    let Some(nf) = view.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(false);
    };
    let foot = face_foot(gb, side.other(), view.surface().point(uv), budget, stop)?;
    let Some(ng) = gb.surface().normal(foot.uv, [Approach::Above; 2]) else {
        return Ok(false);
    };
    Ok(nf.dot(ng.as_vec()).abs() >= core::f64::consts::FRAC_1_SQRT_2)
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
    read: Reading<'_, '_>,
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
        match read
            .class(other, q, budget, stop)
            .map_err(|x| bodyq(x, side, f))?
        {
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
///
/// `strip`: `f` is a lone piece whose inside point lies on a seam of `g` (PF4183), and a
/// cylinder's piece is also bounded over its uv enclosure ([`wall_far`]). Only there: read
/// for every piece, it put a crossed pair's lens strip on the other wall in both differences
/// (r 50/3 crossed 1e-4 over 60, 0.95 of the coincidence deep), and both refused.
#[expect(clippy::too_many_arguments, reason = "the piece's read-only context")]
fn lies_on(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    mine: FaceId,
    f: FaceId,
    g: FaceId,
    strip: bool,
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
        && !near(plane_far(view.surface(), uv_box, gb.surface()))
        && (!strip || !near(wall_far(view.surface(), view.uv_enclosure(), gb.surface())))
        && !near(sheet_far(view, gb, side.other(), reach, budget, stop)?)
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

/// The farthest a cylinder's piece over `uv` lies from `g`, a plane or a cylinder, by
/// [`strip_gap`] over its uv enclosure (the bound [`strips`] reads): a strip of a wall
/// leaning a hair off another's, which a box over its corners stands off by its sagitta
/// (PF4183: the lens strip of two cylinders leaning 1e-6, 2.2e-2 wide, boxed 1.7e-5 off the
/// other wall for a strip within 9.5e-6 of it). `None` for a piece of another kind.
// perf: one `strip_gap` per `lies_on` asked for a lone piece on a seam of the other.
fn wall_far(s: &Surface, uv: Option<Extent2d>, g: &Surface) -> Option<f64> {
    let Surface::Cylinder(c) = s else {
        return None;
    };
    strip_gap(c, &uv?, g).map(|(gap, _)| gap)
}

/// The farthest the piece of `s` over `uv` lies from the face `g` of `side`'s surface
/// ([`scx_surface::sheet_reach`] from the foot of the piece's middle, cut to `aim`), where
/// either surface is procedural: no kind's closed form bounds one (PF3987, a thread turned
/// 1e-9 into a rod, the lens strip between the rod's wall and the thread's flank within
/// 1e-5 of each other), so neither [`far_from`] nor the other bounds above read the pair.
/// `None` for any other pair, and where the bound is not had.
// perf: one foot and up to `sheet_reach`'s pieces of jets, for a procedural pair only and
// only where no bound above placed the piece.
pub(crate) fn sheet_far(
    piece: Face<'_, scx_brep::Drafting<'_>>,
    g: Face<'_>,
    side: Side,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let s = piece.surface();
    let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
    if !procedural(s) && !procedural(g.surface()) {
        return Ok(None);
    }
    let Some(uv) = piece.uv_enclosure().or_else(|| piece.uv_box()) else {
        return Ok(None);
    };
    let (near, _, _) = crate::geom::surface_foot(g, side, s.point(uv.mid()), budget, stop)?;
    let mut cells = piece.cell_sides();
    let r = scx_surface::sheet_reach(s, uv, g.surface(), near, aim, |b| {
        match cells.side_of(*b)? {
            UvSide::Outside => Some(false),
            UvSide::Inside => Some(true),
            UvSide::Near => None,
        }
    });
    Ok(r)
}

/// The coincidence of the faces `fa` and `gb` over a piece whose box is `piece`: each face's
/// own accuracy joined with the records of its rim edges and vertices whose boxes meet the
/// piece's ([`accuracy_near`]). The piece's box corners sit near its rim, where those
/// records do count, so the rim's are taken there, not over the whole face: a record on a
/// far part of either rim does not reach a piece away from it (research 98, PF2329 S3).
fn piece_reach(ops: Operands<'_>, fa: Face<'_>, gb: Face<'_>, piece: &Extent3d) -> f64 {
    ops.coincidence(accuracy_near(fa, piece), accuracy_near(gb, piece))
}

/// A component's class read at an edge's middle ([`by_middles`]).
#[derive(Debug, Clone, Copy)]
struct Middle {
    class: Class,
    /// Whether the edge is no one between two merged points, whose middle may read a hair's side.
    sure: bool,
}

/// The class of a component of `side` with `faces` at the middle of one of its first
/// [`MIDDLES`] curve edges where the operands do not meet: the first in a region of the
/// other operand answers. `None` when there is no such edge or every middle tried is on
/// the other operand.
///
/// An edge running between two merged points (both its ends are where the operands meet)
/// answers last: it may run along the other operand from one meeting to the next, within a
/// hair of its boundary all the way, and its middle then reads the side of that hair, not
/// the component's. Its reading is kept and given only where no other middle tried answers (PF4244: a block's corner merged with a loose corner recording `1e-4`,
/// the block's edge from it leaning `0.007` rad out of the other's two faces and meeting the
/// other's edge `2.9e-3` along; its middle stands the zone inside both faces, read `In` or
/// `On` by the last bit, while the rest of the block is well outside).
fn by_middles(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    faces: &[FaceId],
    met: &Met<'_>,
    read: Reading<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Middle>, BooleanError> {
    let other = ops.of(side.other());
    let mut tried = 0;
    // The first answer of an edge between two merged points, given if no other answers.
    let mut between_merged = None;
    for &f in faces {
        let Some(view) = m.draft.face(f) else {
            continue;
        };
        for u in view.uses() {
            if tried >= MIDDLES {
                return Ok(between_merged);
            }
            let e = u.record().edge;
            if met.edges.contains(&e) {
                continue;
            }
            let Some(edge) = m.draft.edge(e) else {
                continue;
            };
            let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
                continue;
            };
            // perf: a binary search per end, sharing the vertex order across components.
            let between = edge.ends().iter().all(|&v| met.merged(v));
            if between && between_merged.is_some() {
                continue;
            }
            tried += 1;
            let p = curve.point(interval.mid());
            if let PointClass::In(r) = read
                .class(other, p, budget, stop)
                .map_err(|x| bodyq(x, side, f))?
            {
                let c = Middle {
                    class: class_of(other, r),
                    sure: !between,
                };
                if !between {
                    return Ok(Some(c));
                }
                between_merged = Some(c);
            }
        }
    }
    Ok(between_merged)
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

/// The farthest any point of `s` over `uv` can lie from the plane `g`, certified, by the
/// mean value over the box: the height off `g` at the box's middle, plus the most the height
/// can change along `u` and `v` (`g`'s normal against the partials over the box) times the
/// box's half widths. `None` where `g` is no plane or `s` gives no partials over `uv`.
///
/// Unlike [`far_from`], which bounds the box over the piece in the world's axes, it does not
/// depend on how the plane is turned in the world: a sliver lying on a turned plane within
/// the resolution is near it in any frame (PF3434: a weld tack's quarter-lens on a stem's end
/// face, 1e-9 off it, read 8.4e-5 off by its world box once the parts were turned).
// perf: one partials box and one point box over the piece, where the readings before it
// did not place it.
fn plane_far(s: &Surface, uv: Extent2d, g: &Surface) -> Option<f64> {
    let Surface::Plane(plane) = g else {
        return None;
    };
    let frame = plane.frame();
    let n = frame.z();
    let along = |w: Vec3<Ivl>| w.x.times_point(n.x) + w.y.times_point(n.y) + w.z.times_point(n.z);
    let mid = uv.mid();
    let at = s.jet1_over(Extent2d::from_point(mid)?)?.p;
    let o = frame.origin();
    let d = Vec3::new(
        at.x - Ivl::from(o.x),
        at.y - Ivl::from(o.y),
        at.z - Ivl::from(o.z),
    );
    let j = s.jet1_over(uv)?;
    let half_u = scx_num::interval::round_up((mid.x - uv.x_min()).max(uv.x_max() - mid.x));
    let half_v = scx_num::interval::round_up((mid.y - uv.y_min()).max(uv.y_max() - mid.y));
    let scale = (d.x.mag() * d.x.mag() + d.y.mag() * d.y.mag() + d.z.mag() * d.z.mag()).sqrt();
    let slack = 16.0 * f64::EPSILON * scale;
    let far = (along(d).mag() + along(j.su).mag() * half_u + along(j.sv).mag() * half_v + slack)
        * (1.0 + gamma(8));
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
/// [`FaceFace::lying`] of the lying pieces that bound one; and the plane pieces of pairs
/// whose bodies run on into each other past them (outward normals agreeing), which are two
/// places, each classified by its side of the other ([`crate::plane_strip`], PF5222); and how far each
/// pair of either sort stands apart at most.
///
/// Two walls crossing at a small angle stay within coincidence of each other for a while on
/// either side of the crossing. Where an edge of an operand lies in that while, it and the
/// crossing bound a strip of each wall, and the two strips are one place: read as two, they
/// hold a cell thinner than coincidence (a screw 4e-4 off its hole: #24064). So with a ball
/// (PF7302, [`ball_gap`]): kept as two, the tip of a slab and the ball's piece over it met along an edge
/// of four faces, and in a section across that edge each passes through the other, so no order of the
/// four about it is right (`Defect(Build)`).
///
/// A piece `read_on` holds is one place with the face it names, and is no strip with another face of
/// that operand (PF9323). A round's edge under a boss that hangs over it by a hair, the slit between
/// them filled by a column: the column's end lies on the boss's underside, and over the slit's tip the
/// round is within coincidence of it too. Read as one place with the round, the round's piece took the
/// end's class and stood for a boundary, where it is inside the column. Such a piece goes to `beside`
/// with the face it is across from, whose side of it is read exactly ([`exact_side`]).
///
/// A pair's reading is kept for every lying piece the two share, a pair that is no strip too: a
/// rim in `n` pieces reads its two outlines once, not `n` times (PF9846). Each fin, pair and use
/// is charged, and the stop asked, before it is read.
pub(crate) fn strips(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    known: Known<'_>,
    beside: &mut BTreeMap<FaceId, FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Strips, BooleanError> {
    let mut out = Strips::default();
    let mut outlines: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    let mut found: BTreeMap<[FaceId; 2], Found> = BTreeMap::new();
    for (i, (l, &e)) in ff.lying.iter().zip(&m.lying).enumerate() {
        step(budget, stop)?;
        let Some(view) = e.and_then(|e| m.draft.edge(e)) else {
            continue;
        };
        let mut of: [Vec<FaceId>; 2] = Default::default();
        for f in view.fins() {
            step(budget, stop)?;
            let Some(&(side, face)) = known.0.get(&f.face) else {
                continue;
            };
            let [on_a, on_b] = &mut of;
            // The lying edge is `l.side`'s, on the one face `l.face` of the other operand.
            if side == l.side || face == l.face {
                match side {
                    Side::A => on_a.push(f.face),
                    Side::B => on_b.push(f.face),
                }
            }
        }
        let [on_a, on_b] = of;
        for &pa in &on_a {
            for &pb in &on_b {
                step(budget, stop)?;
                let pair = [pa, pb];
                let read = if let Some(&read) = found.get(&pair) {
                    read
                } else {
                    let read = read_pair(ops, m, known, pair, &mut outlines, budget, stop)?;
                    found.insert(pair, read);
                    read
                };
                match read {
                    Found::Nothing | Found::Elsewhere(None) => {}
                    Found::Elsewhere(Some((piece, across))) => {
                        beside.insert(piece, across);
                    }
                    Found::Apart {
                        gap,
                        a_out,
                        contrary,
                    } => {
                        out.gaps.insert(pair, gap);
                        let (_, lying, _) = out
                            .apart
                            .entry(pair)
                            .or_insert_with(|| (a_out, BTreeSet::new(), contrary));
                        lying.insert(i);
                    }
                    Found::OnePlace { gap, same, crosses } => {
                        out.gaps.insert(pair, gap);
                        if crosses {
                            out.crossed.insert(pair);
                        }
                        out.pairs.insert((pa, pb, same));
                        out.bounding.insert(i);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// One unit of a walk, before its work: charged, and the stop asked.
pub(crate) fn step(budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(1)?;
    Ok(())
}

/// What the pieces are known to be before the strips are read: each one's operand face, by side;
/// the face of the other operand it was read on; and the face pairs stage 4 found coincident.
pub(crate) type Known<'k> = (
    &'k BTreeMap<FaceId, (Side, FaceId)>,
    &'k BTreeMap<FaceId, FaceId>,
    &'k BTreeSet<(FaceId, FaceId)>,
);

/// What one pair of pieces was read as ([`strips`]).
#[derive(Debug, Clone, Copy)]
enum Found {
    /// No strip.
    Nothing,
    /// A strip of a piece already read on another face (PF9323): that piece's partner and the
    /// face it is across from, where one of the two alone was.
    Elsewhere(Option<(FaceId, FaceId)>),
    /// One place, the most the two stand apart, whether the materials lie on one side, and
    /// whether two planes cross inside it.
    OnePlace { gap: f64, same: bool, crosses: bool },
    /// Two places ([`Apart`]).
    Apart {
        gap: f64,
        a_out: bool,
        contrary: Option<f64>,
    },
}

/// [`strips`]'s reading of the pieces `[pa, pb]`.
fn read_pair(
    ops: Operands<'_>,
    m: &Imprint,
    (owner, read_on, coincident): Known<'_>,
    [pa, pb]: [FaceId; 2],
    outlines: &mut BTreeMap<FaceId, BTreeSet<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, BooleanError> {
    let (Some(&(_, ga)), Some(&(_, gb))) = (owner.get(&pa), owner.get(&pb)) else {
        return Ok(Found::Nothing);
    };
    let (Some(sa), Some(sb)) = (ops.a.face(ga), ops.b.face(gb)) else {
        return Ok(Found::Nothing);
    };
    // One of the two a cylinder, or one a plane, read before the edges: no other
    // pair is a strip.
    let read = match (sa.surface(), sb.surface()) {
        (Surface::Cylinder(c), s @ (Surface::Cylinder(_) | Surface::Plane(_))) => {
            Read::Wall(c, pa, s)
        }
        (s @ Surface::Plane(_), Surface::Cylinder(c)) => Read::Wall(c, pb, s),
        (Surface::Plane(p), Surface::Sphere(k)) => Read::Ball([pa, pb], p, k),
        (Surface::Sphere(k), Surface::Plane(p)) => Read::Ball([pb, pa], p, k),
        // A pair stage 4 found coincident (one plane) is read as coincident
        // pieces, above: only planes crossing within coincidence are strips.
        (Surface::Plane(_), Surface::Plane(_)) if coincident.contains(&(ga, gb)) => {
            return Ok(Found::Nothing);
        }
        (Surface::Plane(p), Surface::Plane(q)) => Read::Flat(pa, p, q),
        (s, Surface::Plane(p)) => Read::Bent(s, pa, p),
        (Surface::Plane(p), s) => Read::Bent(s, pb, p),
        _ => return Ok(Found::Nothing),
    };
    for p in [pa, pb] {
        if outlines.contains_key(&p) {
            continue;
        }
        let Some(face) = m.draft.face(p) else {
            return Ok(Found::Nothing);
        };
        let mut edges = BTreeSet::new();
        for u in face.uses() {
            step(budget, stop)?;
            edges.extend(u.edge().map(scx_brep::Edge::id));
        }
        outlines.insert(p, edges);
    }
    let outline = outlines.get(&pa);
    if outline != outlines.get(&pb) {
        return Ok(Found::Nothing);
    }
    // Over the piece's own uv enclosure, not its pcurves' box: a rim charted on
    // the cylinder through turned frames boxes 16 times wider than the 4e-3 strip
    // it bounds, a gap of 3e-4 for 3.8e-6 (`PF2716`, SolidCraft's fuzz seed 185).
    // A bent piece's strip is read at the reach its crossings were: the records of the
    // rims beside the piece count too, as stage 4 counted them ([`piece_reach`]).
    // Read at the faces' own, a dip past the zone under a rim recorded wider was
    // no strip, and went with no record (PF6749).
    let mut reach = ops.coincidence(sa.accuracy(), sb.accuracy());
    let mut planes = None;
    if !matches!(read, Read::Flat(..)) {
        // The enclosures and the ball's radii walk the outline once more.
        stop.check()?;
        budget.charge(outline.map_or(0, BTreeSet::len) as u64)?;
    }
    let gap = match read {
        Read::Wall(walk, piece, to) => m
            .draft
            .face(piece)
            .and_then(|f| strip_gap(walk, &f.uv_enclosure()?, to)),
        Read::Flat(piece, own, to) => {
            planes = flat_gap(&m.draft, piece, own, to, budget, stop)?;
            planes.map(|p| (p.gap, p.with))
        }
        Read::Ball(pieces, plane, ball) => ball_gap(&m.draft, pieces, plane, ball),
        Read::Bent(s, piece, to) => m.draft.face(piece).and_then(|f| {
            let uv = f.uv_enclosure()?;
            reach = piece_reach(ops, sa, sb, &s.box_over(uv)?);
            bent_gap(s, uv, to, reach)
        }),
    };
    let Some((gap, with)) = gap else {
        return Ok(Found::Nothing);
    };
    let backs = [material_back(ops.a, ga)?, material_back(ops.b, gb)?];
    let same = with == (backs[0] == backs[1]);
    // Two planes bounding their bodies on one side are read at the feet of their
    // corners, and past the reach only beyond rounding: stage 4 found both rims
    // lying so, and far from the origin the rounding alone passes it (PF9846).
    // The stated gap keeps the rounding.
    let (gap, within) = match planes.filter(|_| same) {
        Some(p) => (p.gap.max(p.apart), p.least <= reach),
        None => (gap, gap <= reach),
    };
    if !within {
        return Ok(Found::Nothing);
    }
    // PF9323: a piece found lying on another face of the other operand is one place
    // with that face already, and the two faces of that operand bound a slit or a
    // film of its own: the piece on the slit's far side has a side of its own.
    let elsewhere = |p, g| read_on.get(&p).is_some_and(|&at| at != g);
    match [elsewhere(pa, gb), elsewhere(pb, ga)] {
        [false, false] => {}
        [false, true] => return Ok(Found::Elsewhere(Some((pa, gb)))),
        [true, false] => return Ok(Found::Elsewhere(Some((pb, ga)))),
        [true, true] => return Ok(Found::Elsewhere(None)),
    }
    // PF5222: two planes bounding their bodies on one side (outward normals
    // agreeing) cross with each body running on into the other past the
    // strip; the wedge between the two strips is one operand's material, so
    // they are not one place: each takes the class of its side of the other
    // ([`crate::plane_strip`], the pin's `plane_strip_witness`).
    // If the planes exchange sides *inside* the strip, no
    // one class holds for either whole piece (#640).
    // The shared outline and gap prove one place instead. So do planes
    // no corner tells apart beyond rounding (PF9846).
    if let Some(p) = planes.filter(|p| same && p.one_sided(ops.a.resolution().zone().mm())) {
        // `sides` is told along `b`'s normal, which runs out of the materials where they are
        // behind it.
        let a_out = p.sides[0] == backs[1];
        return Ok(Found::Apart {
            gap,
            a_out,
            contrary: p.contrary(),
        });
    }
    Ok(Found::OnePlace {
        gap,
        same,
        crosses: planes.is_some_and(|p| p.crosses()),
    })
}

/// What [`strips`] found.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Strips {
    /// Pieces of `a` and of `b` that are one strip, each with whether the operands' materials
    /// lie on one side of it.
    pub(crate) pairs: BTreeSet<(FaceId, FaceId, bool)>,
    /// The lying pieces that bound one ([`Classes::strip_edges`]).
    pub(crate) bounding: BTreeSet<usize>,
    /// Same-side plane strip pairs that are two places, each with whether `a`'s plane stands
    /// farther out of the materials than `b`'s at the corners that tell the two apart,
    /// [`Apart::lying`], and how far a part of it stands the other way at most, where one does.
    pub(crate) apart: BTreeMap<[FaceId; 2], (bool, BTreeSet<usize>, Option<f64>)>,
    /// How far each pair of either sort stands apart at most ([`Classes::strip_gaps`]).
    pub(crate) gaps: BTreeMap<[FaceId; 2], f64>,
    /// [`Classes::crossed`].
    pub(crate) crossed: BTreeSet<[FaceId; 2]>,
}

/// How a pair of pieces is read as a strip: a cylinder's piece against a plane or a
/// cylinder, a plane's piece against a plane, a plane's piece and a ball's, or a piece of any other
/// surface against a plane.
enum Read<'a> {
    Wall(&'a Cylinder, FaceId, &'a Surface),
    Flat(FaceId, &'a Plane, &'a Plane),
    Ball([FaceId; 2], &'a Plane, &'a Sphere),
    Bent(&'a Surface, FaceId, &'a Plane),
}

/// The farthest any point of the plane's piece lies from the ball `ball`, and whether the two
/// normals agree there, `pieces` the plane's and the ball's, bounded by the same edges (PF7302: a slab's
/// tip `2e-5` past the line where its top crosses a ball, the two pieces beside the line up to
/// `2e-6` apart). `None` where an edge of the piece is neither a line nor a circle, or the ball's
/// piece is not proved to lie on the plane's side of the ball's middle: the same edges bound the rest
/// of the ball as well.
///
/// A point of the plane at `s` from the foot of the ball's centre stands `sqrt(H^2 + s^2) - r` off
/// the ball, `H` the centre's height: it grows with `s`, so the least and the largest `s` over the
/// piece bound it. Both are read on the edges ([`radii`]), but for the foot itself inside the piece
/// (`s = 0`): taken so unless the foot stands outside a disc that holds every edge, and so the piece.
fn ball_gap(
    draft: &Draft,
    pieces: [FaceId; 2],
    plane: &Plane,
    ball: &Sphere,
) -> Option<(f64, bool)> {
    let [flat, cap] = pieces.map(|f| draft.face(f));
    let (flat, cap) = (flat?, cap?);
    let (centre, r) = (ball.frame().origin(), ball.radius().mm());
    let normal = plane.frame().z().as_vec();
    let height = (plane.frame().origin() - centre).dot(normal);
    let foot = centre + normal * height;
    let size = centre.to_vec().length() + plane.frame().origin().to_vec().length() + r;
    // The ball's piece on the foot's side of the centre.
    let along = Surface::Sphere(*ball).range_along(normal, cap.uv_enclosure()?)?;
    let middle = centre.to_vec().dot(normal);
    let slack = gamma(32) * size;
    let near = if height > 0.0 {
        along.lo - middle > slack
    } else {
        middle - along.hi > slack
    };
    if !near {
        return None;
    }
    let first = flat.uses().next()?.start()?.point();
    let (mut least, mut most, mut disc) = (f64::INFINITY, 0.0_f64, 0.0_f64);
    for u in flat.uses() {
        let edge = u.edge()?;
        let EdgeShape::Curve { curve, interval } = edge.shape()? else {
            return None;
        };
        let [lo, hi] = radii(curve, interval, foot)?;
        (least, most) = (least.min(lo), most.max(hi));
        disc = disc.max(match curve {
            Curve::Circle(c) => {
                first.distance(u.start()?.point()) + c.radius().mm() * interval.length()
            }
            _ => radii(curve, interval, first)?[1],
        });
    }
    let size = size + first.to_vec().length() + most;
    let slack = gamma(32) * size;
    if first.distance(foot) <= disc + slack {
        least = 0.0;
    }
    let off = |s: f64| fmath::hypot(height, s) - r;
    let gap = off((least - slack).max(0.0))
        .abs()
        .max(off(most + slack).abs())
        + slack;
    let out = (first - centre).dot(normal) * ball.sense().sign();
    Some((gap, out > 0.0))
}

/// The least and the largest distance of `curve` over `interval` from `p`, a point of its plane, the
/// first never too large and the second never too small: a line's proved, whatever its parameter
/// starts from ([`from_point`]); a circle's those of the whole circle, but for rounding of its own
/// size. `None` for any other curve.
fn radii(curve: &Curve, interval: &Extent1d, p: Point3) -> Option<[f64; 2]> {
    match curve {
        Curve::Line(l) => {
            let square = |v: [Ivl; 3]| {
                let [x, y, z] = v.map(|c| Ivl::from(c.mag()) * Ivl::from(c.mag()));
                (x + y + z).sqrt().hi
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| from_point(l, t, p));
            // No point of the line is nearer than the line: its distance is that of either end's
            // step from `p` crossed with the direction. Past an end the nearest point is the end.
            let d = l.direction();
            let [x, y, z] = [d.x, d.y, d.z].map(Ivl::from);
            let along = |v: [Ivl; 3]| v[0] * x + v[1] * y + v[2] * z;
            let least = |v: [Ivl; 3]| {
                let [x, y, z] = v.map(|c| Ivl::from(c.mig()) * Ivl::from(c.mig()));
                (x + y + z).sqrt().lo
            };
            let near = if along(a).lo >= 0.0 {
                least(a)
            } else if along(b).hi <= 0.0 {
                least(b)
            } else {
                let across = [
                    a[1] * z - a[2] * y,
                    a[2] * x - a[0] * z,
                    a[0] * y - a[1] * x,
                ];
                (Ivl::from(least(across)) / Ivl::from(square([x, y, z]))).lo
            };
            let far = square(a).max(square(b));
            far.is_finite().then_some([near.max(0.0), far])
        }
        Curve::Circle(c) => {
            let (r, d) = (c.radius().mm(), p.distance(c.frame().origin()));
            Some([(d - r).abs(), d + r])
        }
        _ => None,
    }
}

/// The step from `p` to the line's point at `t`, enclosed: summed exactly from the stored numbers
/// before it is rounded outward. A line's parameter may start far from its edge, and a double of
/// `o + t d` is then off by a rounding of `o`, not of the point it comes to (review of PF7302).
fn from_point(l: &Line, t: f64, p: Point3) -> [Ivl; 3] {
    let (o, d) = (l.origin(), l.direction());
    [(o.x, d.x, p.x), (o.y, d.y, p.y), (o.z, d.z, p.z)].map(|(o, d, p)| {
        Expansion::difference(o, p)
            .add(&Expansion::of(t).mul(&Expansion::of(d)))
            .enclosure()
    })
}

/// The cells a bent piece is read over at most ([`bent_gap`]).
pub(crate) const BENT_CELLS: usize = 256;

/// `(su x sv) . n` of `s` over `uv`, enclosed: of one sign where `s` faces one way along `n` there.
fn facing_over(s: &Surface, uv: Extent2d, n: Vec3) -> Option<Ivl> {
    let j = s.jet1_over(uv)?;
    let minus = |a: Ivl, b: Ivl, c: Ivl, d: Ivl| a * b - c * d;
    let x = minus(j.su.y, j.sv.z, j.su.z, j.sv.y);
    let y = minus(j.su.z, j.sv.x, j.su.x, j.sv.z);
    let z = minus(j.su.x, j.sv.y, j.su.y, j.sv.x);
    Some(x * Ivl::from(n.x) + y * Ivl::from(n.y) + z * Ivl::from(n.z))
}

/// The farthest any point of `s` over `uv` lies from the plane `to`, and whether their normals
/// agree; `None` where that is not proved within `reach`, or `s` is not proved to face one way
/// along the plane's normal all over `uv`. For every surface but a plane, a cylinder and a ball,
/// which have readings of their own: a net, a cone, a torus, a blend. The pin's `face_gap_to_plane`
/// (#17118, and #25632 for a spline patch and a revolution) bounds the net cut to the face's extent
/// and asks nothing of its folds.
///
/// A wall that dips into a plane by less than the coincidence and leaves it again crosses it in
/// two lines, and between them the wall's strip and the plane's are one place, as a cylinder's
/// are ([`strip_gap`]; PF6749: a cylinder on nets 5e-6 into a block's top). So are they between a
/// spline wall's rim in the plane and its crossing beside it (PF7411). The bound is
/// [`plane_far`]'s over each cell of `uv`, a cell halved across the direction it changes its
/// height more along until it is within `reach`: over one box it is up to three times a dip's
/// depth, over cells the depth itself but for the last cell's width.
///
/// It bounds the plane's strip from the wall's too, the two having the same edges. Facing one way
/// everywhere (`su x sv` against the normal, enclosed over each cell), the wall set straight down
/// on the plane folds nowhere, so each point of the plane has as many of the wall's over it as its
/// boundary turns round it: none outside the plane's strip, one in it, and none or two in each of
/// its holes. Counted by Euler's characteristic, `1 - k` for a piece with `k` holes, a hole with two
/// over it leaves the wall more than a piece with those edges can have. So the wall covers the strip
/// once, no farther off than the bound (but for the edges' own recorded gaps). A disc within the
/// reach that folds over covers part of the plane three times, and the way it faces at one point says
/// nothing of the rest (PF6749).
// perf: one partials box a cell, for a bent piece and a plane's bounded by the same edges.
pub(crate) fn bent_gap(s: &Surface, uv: Extent2d, to: &Plane, reach: f64) -> Option<(f64, bool)> {
    let plane = Surface::Plane(*to);
    let normal = to.frame().z();
    let mut cells = vec![uv];
    let (mut gap, mut read) = (0.0_f64, 0);
    let mut facing = None;
    let along = |w: Vec3<Ivl>| {
        w.x.times_point(normal.x) + w.y.times_point(normal.y) + w.z.times_point(normal.z)
    };
    while let Some(cell) = cells.pop() {
        read += 1;
        if read > BENT_CELLS {
            return None;
        }
        let (far, j) = (plane_far(s, cell, &plane)?, s.jet1_over(cell)?);
        let faces = facing_over(s, cell, normal.as_vec())?;
        let side = if faces.lo > 0.0 {
            Some(true)
        } else if faces.hi < 0.0 {
            Some(false)
        } else {
            None
        };
        if far <= reach && side.is_some() {
            if facing.is_some_and(|f| Some(f) != side) {
                return None;
            }
            (gap, facing) = (gap.max(far), side);
            continue;
        }
        let (mid, [lo, hi]) = (cell.mid(), [cell.min(), cell.max()]);
        let across_u = [
            Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y)?,
            Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y)?,
        ];
        let across_v = [
            Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y)?,
            Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y)?,
        ];
        // Past the reach, across the way the height changes more; within it the way it faces is not
        // told, and the halves that tell it more closely.
        let open = |halves: &[Extent2d; 2]| {
            halves.iter().try_fold(0.0, |sum, &c| {
                let faces = facing_over(s, c, normal.as_vec())?;
                Some(sum + (faces.hi - faces.lo))
            })
        };
        let by_u = if far <= reach {
            open(&across_u)? <= open(&across_v)?
        } else {
            along(j.su).mag() * cell.x_length() >= along(j.sv).mag() * cell.y_length()
        };
        cells.extend(if by_u { across_u } else { across_v });
    }
    Some((gap, facing?))
}

/// Two plane pieces with the same outline ([`flat_gap`]). A crossing at a boundary alone
/// leaves the strip on one side (PF5222).
#[derive(Debug, Clone, Copy)]
pub(crate) struct FlatGap {
    /// The farthest a corner, where the draft keeps it, lies from the other plane.
    gap: f64,
    /// Whether the planes' normals agree.
    with: bool,
    /// The farthest a corner's foot on either plane lies from the other plane, its rounding
    /// added, and with the rounding taken off.
    apart: f64,
    least: f64,
    /// Whether a corner puts the one plane before the other beyond rounding, and behind it.
    sides: [bool; 2],
    /// The farthest a corner that tells no order can stand from the other plane, rounding added.
    unsure: f64,
    /// The farthest a corner stands before the other plane, and behind it, by its height enclosed from
    /// the numbers stored: 0 where it is not past what a corner on both planes may be stored off them.
    seen: [f64; 2],
}

impl FlatGap {
    /// Whether the planes cross inside the strip, each before the other on a part of it.
    pub(crate) fn crosses(&self) -> bool {
        self.seen.iter().all(|&s| s > 0.0)
    }

    /// How far the planes stand the other way at most, in a strip [`FlatGap::one_sided`].
    pub(crate) fn contrary(&self) -> Option<f64> {
        let [before, behind] = self.seen;
        let other = if self.sides[0] { behind } else { before };
        (other > 0.0).then_some(other)
    }

    /// Whether the corners prove one order of the two planes beyond the coarse rounding of any reading
    /// of them, and none the other. A part of the strip may stand the other way ([`FlatGap::contrary`]),
    /// under the resolution `zone`, or the pair is not read this way. Each piece takes the side of the
    /// order proved, that part with it, and the part has its own record. Read as a crossing instead the
    /// whole strip would be one place, and lose the wedge that is proved for one that is not.
    pub(crate) fn one_sided(&self, zone: f64) -> bool {
        self.sides[0] != self.sides[1] && self.unsure < zone
    }
}

/// The signed heights of `x`'s feet, on the plane `own` over `to` and on `to` over `own` (the second
/// taken along `to`'s normal), enclosed from the numbers stored: a coordinate far out that both a
/// place and an origin have, or that the normal does not see, adds no error. And how far off both a
/// place that is meant on them may be stored: each coordinate and origin's rounding, as far as the
/// normals see it.
fn heights(own: &Plane, to: &Plane, x: Point3) -> ([Ivl; 2], f64) {
    let normal = |p: &Plane| {
        let f = p.frame();
        let n = f
            .x()
            .as_vec()
            .map(Ivl::from)
            .cross(f.y().as_vec().map(Ivl::from));
        (n, n.norm())
    };
    let ((n, long), (m, own_long)) = (normal(to), normal(own));
    let c = n.dot(m) / (long * own_long);
    let b = height_over(to.frame(), x) / long;
    let a = height_over(own.frame(), x) / own_long;
    let v = c * b - a;
    let v = if c.mid() < 0.0 { -v } else { v };
    let size = |p: &Plane| {
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        n.x.abs() * (x.x.abs() + o.x.abs())
            + n.y.abs() * (x.y.abs() + o.y.abs())
            + n.z.abs() * (x.z.abs() + o.z.abs())
    };
    ([b - c * a, v], gamma(8) * (size(own) + size(to)))
}

/// The farthest any point of the piece `piece` of the plane `own` lies from the plane `to`.
/// `None` where an edge of the piece is not a line.
///
/// Bounded by lines, the piece is a polygon of its plane, and the distance from `to` is
/// affine along it: its largest size is at a corner. Each corner's distance carries its
/// rounding (the pin's `PlanePos::signed_distance` bound).
pub(crate) fn flat_gap(
    draft: &Draft,
    piece: FaceId,
    own: &Plane,
    to: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FlatGap>, BooleanError> {
    let Some(face) = draft.face(piece) else {
        return Ok(None);
    };
    let origin = to.frame().origin();
    let normal = to.frame().z().as_vec();
    let c = own.frame().z().dot(normal);
    let base = own.frame().origin();
    let (mut positive, mut negative) = (false, false);
    let (mut apart, mut least, mut unsure) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut gap: f64 = 0.0;
    let mut seen = [0.0_f64; 2];
    for u in face.uses() {
        step(budget, stop)?;
        let (Some(edge), Some(start)) = (u.edge(), u.start()) else {
            return Ok(None);
        };
        if !matches!(
            edge.shape(),
            Some(EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            })
        ) {
            return Ok(None);
        }
        let x = start.point();
        let rounding = gamma(16) * (x.to_vec().length() + origin.to_vec().length());
        let b = (x - origin).dot(normal);
        gap = gap.max(b.abs() + rounding);
        // A shared vertex can be stored on either rim. At the feet on
        // the two planes the signed offsets are b - c a and a - c b.
        // Require the same strict order at both feet, beyond the rounding
        // of both distances and their combination. Reversing a normal
        // changes the comparison's sense, never whether it crosses.
        let a = (x - base).dot(*own.frame().z());
        let u = b - c * a;
        let v = (c * b - a) * c.signum();
        let size = 2.0 * x.to_vec().length() + origin.to_vec().length() + base.to_vec().length();
        let err = gamma(32) * size;
        let (before, behind) = (u > err && v > err, u < -err && v < -err);
        positive |= before;
        negative |= behind;
        let foot = u.abs().max(v.abs());
        if !before && !behind {
            unsure = unsure.max(foot + err);
        }
        apart = apart.max(foot + err);
        least = least.max(foot - err);
        let ([u, v], stored) = heights(own, to, x);
        if u.lo > stored && v.lo > stored {
            seen[0] = seen[0].max(u.hi).max(v.hi);
        }
        if u.hi < -stored && v.hi < -stored {
            seen[1] = seen[1].max(-u.lo).max(-v.lo);
        }
    }
    Ok(Some(FlatGap {
        gap,
        with: c > 0.0,
        apart,
        least,
        sides: [positive, negative],
        unsure,
        seen,
    }))
}

/// The farthest any point of the cylinder `c` over `uv` lies from `s`, a plane or a cylinder
/// along `c`'s axis, and whether their normals agree at the middle. `None` where the strip
/// reaches a radius or more from its middle, or `s` is of another kind.
///
/// In a section square to the axis, the distance from `s` is monotone in the angle from one
/// direction to its opposite (the plane's normal, or away from the other axis), so the
/// farthest point of the strip's arc is an end of it or where it meets that line. An axis
/// off a plane by an angle adds at most the angle's sine over the strip's length.
///
/// Off a cylinder's axis by the angle `t` (PF4035: two cylinders leaning `1e-6`, their
/// lens's strip 6 long, where the sine over the length, `1.55e-5`, passed the zone the
/// strip lies well within), the arc is read at both ends of the strip instead: along each
/// ruling the distance from the other axis is the root of a quadratic, convex, so between
/// the ends it lies under their chord and over it by no more than `L^2 sin^2 t / (8 d)`
/// (`L` the length, `d` the least distance from that axis); the section of the other wall
/// by the arc's plane is an ellipse off its circle by up to `r_k (sec t - 1)`, and the arc's
/// own extreme moves by as little, each within `2 (r + r_k) sin^2 t` here.
pub(crate) fn strip_gap(c: &Cylinder, uv: &Extent2d, s: &Surface) -> Option<(f64, bool)> {
    let r = c.radius().mm();
    let mid = uv.mid();
    let axis = c.frame().z().as_vec();
    let square = |d: Vec3, z: Vec3| d - z * d.dot(z);
    let far = |x: Point3| match s {
        Surface::Plane(k) => (x - k.frame().origin()).dot(k.frame().z().as_vec()).abs(),
        Surface::Cylinder(k) => {
            let d = square(x - k.frame().origin(), k.frame().z().as_vec());
            (d.length() - k.radius().mm()).abs()
        }
        _ => f64::INFINITY,
    };
    // The farthest point of the strip's arc at height `y`: its ends, and where the line
    // from the other surface through the axis crosses it.
    let arc = |y: f64| -> Option<(f64, Point3)> {
        let [p, q, at] = [uv.x_min(), uv.x_max(), mid.x].map(|u| c.point(Point2::new(u, y)));
        let half = p.distance(at).max(q.distance(at));
        if half >= r {
            return None;
        }
        let foot = at - square(at - c.frame().origin(), axis);
        let from = match s {
            Surface::Plane(k) => k.frame().z().as_vec(),
            // From the point of `k`'s axis nearest the foot, not `k`'s origin: with the
            // axes skew and that origin far along its own axis, the origin's direction is off
            // the nearest approach by about `s sin t / d` (PF4035 review: `s` 8000).
            Surface::Cylinder(k) => square(foot - k.frame().origin(), k.frame().z().as_vec()),
            _ => return None,
        };
        let from = square(from, axis);
        let along = from * (r / from.length());
        let gap = [foot + along, foot - along]
            .into_iter()
            .filter(|x| x.distance(at) <= half)
            .chain([p, q])
            .map(far)
            .fold(0.0, f64::max);
        Some((gap, at))
    };
    let (gap, at) = arc(mid.y)?;
    let (lean, normal) = match s {
        Surface::Plane(k) => {
            let n = k.frame().z().as_vec();
            (n.dot(axis).abs(), k.normal(mid).as_vec())
        }
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let n = square(at - k.frame().origin(), z) * k.sense().sign();
            (z.cross(axis).length(), n)
        }
        _ => return None,
    };
    let with = normal.dot(c.normal(mid).as_vec()) > 0.0;
    let long = 0.5 * uv.y_length() + r;
    if let Surface::Cylinder(k) = s
        && lean > 0.0
    {
        let rk = k.radius().mm();
        let len = uv.y_length();
        let ends = arc(uv.y_min())?.0.max(arc(uv.y_max())?.0);
        // perf: two more arcs, only for a cylinder off the axis (PF4035: a leaned B ∩ A with
        // the seams in the lens, 1.97M -> 2.25M instructions with the line read there).
        // The least distance from the other axis over the strip, from the ends' gaps.
        let least = rk - ends - lean * len;
        if least > 0.5 * rk {
            let sin2 = lean * lean;
            let bow = len * len * sin2 / (8.0 * least) + 2.0 * (r + rk) * sin2;
            return Some(((ends + bow).min(gap + lean * long), with));
        }
    }
    Some((gap + lean * long, with))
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
pub(crate) fn bodyq(e: BodyqError, side: Side, f: FaceId) -> BooleanError {
    let operand = side.operand();
    match e {
        BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
        BodyqError::Cancelled => BooleanError::Cancelled,
        // an open conic with no foot found is a gap too, not a defect
        BodyqError::Unsupported(
            BodyqUnsupported::Nurbs { at } | BodyqUnsupported::EdgeFoot { at },
        ) => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.other().operand(),
            at,
            site: crate::error::NurbsSite::Classify,
        }),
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

/// Whether the draft piece `p` of `side` lies in the shared region of the plane pair `c`
/// (PF3832): its inner point inside one of the pair's polygons, or within the resolution of
/// one's rim. Two planes crossing at a small angle share only their band about the crossing
/// ([`scx_ssi::analytic`]'s plane band), which ends at the exact crossing on a side where the
/// operands' material between them reaches past the resolution: a piece on that side, a
/// lump's face, stands within the coincidence of the other plane near the crossing yet is
/// no part of the band, so it is classed by where it lies, not read as one place with the
/// other face. So for the piece of a net beside a plane, by its point `q` on the plane: the strip a
/// wall shares with the plane ends at a knot, past which the wall may stay within the coincidence for a
/// while. Read by the distance alone the wall's piece there was one place with the plane and the plane's
/// piece over it was not, for the plane's was asked and the wall's was not (#1980). Any other
/// pair (a surface not a plane, a region given by points) is read as before: `true`.
fn in_band(
    ops: Operands<'_>,
    side: Side,
    (q, uv): (Point3, Option<Point2>),
    (mine, theirs): (FaceId, FaceId),
    c: &Coincidence,
) -> bool {
    // the plane's side and its coordinates of the point
    let (side, uv) = if let Some(uv) = uv {
        (side, uv)
    } else {
        let on = |side: Side, f: FaceId| ops.of(side).face(f).map(Face::surface);
        let (Some(Surface::Nurbs(_)), Some(Surface::Plane(p))) =
            (on(side, mine), on(side.other(), theirs))
        else {
            return true;
        };
        let (f, d) = (p.frame(), q - p.frame().origin());
        (side.other(), Point2::new(d.dot(*f.x()), d.dot(*f.y())))
    };
    let reach = ops.a.resolution().zone().mm();
    let mut polygons = Vec::with_capacity(c.shared.len());
    for r in &c.shared {
        match r {
            SharedRegion::Polygon(o) => polygons.push(match side {
                Side::A => &o.on_a,
                Side::B => &o.on_b,
            }),
            SharedRegion::InBothFaces(_) => return true,
        }
    }
    polygons
        .into_iter()
        .any(|poly| within_convex(poly, uv, reach))
}

/// Whether `q` lies inside the convex polygon `poly`, or within `reach` of its rim (a plane's
/// uv is in mm).
fn within_convex(poly: &[Point2], q: Point2, reach: f64) -> bool {
    let turn: f64 = poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(a, b)| a.x * b.y - a.y * b.x)
        .sum::<f64>()
        .signum();
    poly.iter()
        .zip(poly.iter().cycle().skip(1))
        .all(|(&a, &b)| {
            let e = b - a;
            let len = e.length();
            len == 0.0 || turn * (e.x * (q.y - a.y) - e.y * (q.x - a.x)) / len >= -reach
        })
}

/// A point inside the draft face `f` of `side`, away from its boundary.
pub(crate) fn inside(
    ops: Operands<'_>,
    m: &Imprint,
    side: Side,
    f: FaceId,
) -> Result<Point3, BooleanError> {
    let _ = ops;
    sample(m, side, f).map(|(q, _)| q)
}

/// The interior point of a draft piece and, on a plane, its coordinates for
/// the shared band.
fn sample(m: &Imprint, side: Side, f: FaceId) -> Result<(Point3, Option<Point2>), BooleanError> {
    let fail = BooleanError::Defect(BooleanDefect::Classify {
        operand: side.operand(),
        face: f,
    });
    let view = m.draft.face(f).ok_or(fail)?;
    let uv = view.inner_uv().ok_or(fail)?;
    let surface = view.surface();
    Ok((
        surface.point(uv),
        matches!(surface, Surface::Plane(_)).then_some(uv),
    ))
}

/// A union-find over faces. Keep the faces in id order so that the lower
/// slot names the lower face, even when only a sparse subset survives.
pub(crate) struct Joins {
    faces: Vec<FaceId>,
    up: Vec<usize>,
}

impl Joins {
    pub(crate) fn new(faces: impl Iterator<Item = FaceId>) -> Self {
        let mut faces: Vec<_> = faces.collect();
        faces.sort_unstable();
        faces.dedup();
        let up = (0..faces.len()).collect();
        Self { faces, up }
    }

    /// Find a face once, then halve the path to its root using only slots.
    fn find(&mut self, f: FaceId) -> Option<usize> {
        let i = self.faces.binary_search(&f).ok()?;
        Some(scx_base::union_find::root(&mut self.up, i))
    }

    /// The component's lowest face. A face outside this set stands alone.
    pub(crate) fn root(&mut self, f: FaceId) -> FaceId {
        self.find(f)
            .and_then(|i| self.faces.get(i))
            .copied()
            .unwrap_or(f)
    }

    /// The components by their lowest face, the faces of each in id order.
    pub(crate) fn groups(&mut self) -> Vec<Vec<FaceId>> {
        scx_base::union_find::groups(&mut self.up, self.faces.iter().copied().enumerate())
    }

    /// Joins the components of two members, keeping the lower root.
    pub(crate) fn join(&mut self, f: FaceId, g: FaceId) {
        if let (Ok(a), Ok(b)) = (self.faces.binary_search(&f), self.faces.binary_search(&g)) {
            scx_base::union_find::join(&mut self.up, a, b);
        }
    }
}
