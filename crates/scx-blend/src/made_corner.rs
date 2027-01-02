// Written for solidcorex. Apache-2.0.
//! The shape each corner of a blend got (row `PF8615`, Brett D152): a record made where the
//! corner's faces are, after every fallback, never read back from the route
//! ([`crate::CornerRoute`] is chosen before the passes) or from the faces' kinds.
//!
//! **Two passes at one corner.** A corner built in passes has a record of each pass that built
//! faces there, joined by the corner's vertex ([`joined`]): a vertex an earlier pass made of the
//! corner's is traced back through that pass's changes. Two shapes at one corner are
//! [`CornerShape::Other`] unless the passes know their joint shape ([`named`]), as the mixed
//! passes and the saddle passes do.

use core::convert::Infallible;
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, FaceId, KeptIndex, Origin, VertexId};
use scx_num::vector3d::Point3;
use scx_surface::certificate::SpanBound;

use crate::corner::{ball_round, bend_of, equal_sizes, size_of};
use crate::plan::{Corner, Plan};
use crate::{BlendAsk, InsertError, MadeFace, TraceError};

/// The shape a corner of a blend was built in ([`MadeCorner::shape`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CornerShape {
    /// The blends run on until they meet, in a crease: no face of its own.
    Mitre,
    /// The turn about a sharp edge the ball swings round: a horn torus.
    Swept,
    /// The face one ball leaves that touches every support: the sphere of equal rounds, or the
    /// torus of two equal rounds about a third.
    RollingBall,
    /// Every round stopped short of the vertex and one smooth patch between them.
    Setback,
    /// Each blend ends on a flat end of its own; they do not join.
    SeparateEnds,
    /// Inward and outward rounds no one ball touches, built one after the other.
    MixedInPasses,
    /// Inward and outward blends joined by one smooth patch no ball rolls, whether every edge
    /// there is blended or one stays sharp beside them.
    MixedPatch,
    /// An inward and an outward chamfer beside a sharp edge, closed by one flat face.
    MixedFlatEnd,
    /// Rounds of one bend whose radii differ, joined by one smooth patch.
    UnequalPatch,
    /// Rounds of one bend, two of one radius and a third no one ball touches with them, built
    /// one after the other.
    UnequalInPasses,
    /// A smaller upright round run on into the larger rounds of a curved rim, the rim first.
    CurvedRimInPasses,
    /// Chamfers cut off by one flat facet.
    ChamferFacet,
    /// Chamfers run on until their faces meet in a point.
    ChamferApex,
    /// A round run into a tighter arc, one patch across the arc.
    Bridge,
    /// None of the others. This is no fault: the corner is built and checked as any other. Of a
    /// rim built by cutting with whole solids no step makes the corner, so it has no faces of its
    /// own to name ([`MadeCorner::faces`] is empty); a corner whose passes gave it two shapes
    /// keeps the faces of both.
    Other,
}

impl CornerShape {
    /// The stable name of the shape.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Mitre => "mitre",
            Self::Swept => "swept",
            Self::RollingBall => "rolling_ball",
            Self::Setback => "setback",
            Self::SeparateEnds => "separate_ends",
            Self::MixedInPasses => "mixed_in_passes",
            Self::MixedPatch => "mixed_patch",
            Self::MixedFlatEnd => "mixed_flat_end",
            Self::UnequalPatch => "unequal_patch",
            Self::UnequalInPasses => "unequal_in_passes",
            Self::CurvedRimInPasses => "curved_rim_in_passes",
            Self::ChamferFacet => "chamfer_facet",
            Self::ChamferApex => "chamfer_apex",
            Self::Bridge => "bridge",
            Self::Other => "other",
        }
    }
}

impl fmt::Display for CornerShape {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mitre => "a mitre",
            Self::Swept => "a swept turn",
            Self::RollingBall => "a rolling ball's corner",
            Self::Setback => "a setback patch",
            Self::SeparateEnds => "separate ends",
            Self::MixedInPasses => "inward and outward rounds in passes",
            Self::MixedPatch => "a patch of inward and outward blends",
            Self::MixedFlatEnd => "an inward and an outward chamfer closed by a flat face",
            Self::UnequalPatch => "a patch of rounds of unequal radii",
            Self::UnequalInPasses => "rounds of unequal radii in passes",
            Self::CurvedRimInPasses => "a smaller round at a curved rim in passes",
            Self::ChamferFacet => "a facet of chamfers",
            Self::ChamferApex => "chamfers meeting in a point",
            Self::Bridge => "a bridge over a tighter arc",
            Self::Other => "another corner",
        })
    }
}

/// A corner of the blended body, where two or more blends meet at an angle, as it was built
/// (row `PF8615`). Blends that run on into each other smoothly leave none.
#[derive(Debug, Clone, PartialEq)]
pub struct MadeCorner {
    pub(crate) vertex: VertexId,
    pub(crate) at: Point3,
    pub(crate) shape: CornerShape,
    pub(crate) faces: Vec<FaceId>,
    /// A fill's sides ([`MadeCorner::sides`]); `None` where the corner is not filled.
    pub(crate) fill: Option<Vec<SpanBound>>,
}

impl MadeCorner {
    /// The corner at `vertex` of `body`, built as `shape` with `faces`.
    pub(crate) fn new(
        body: &Brep,
        vertex: VertexId,
        shape: CornerShape,
        faces: Vec<FaceId>,
    ) -> Option<Self> {
        Some(Self {
            vertex,
            at: body.vertex(vertex)?.point(),
            shape,
            faces,
            fill: None,
        })
    }

    /// The corner's vertex in the body the caller gave (gone from the blended body), also
    /// where the corner was built in passes.
    #[must_use]
    pub const fn vertex(&self) -> VertexId {
        self.vertex
    }

    /// Where the vertex stood.
    #[must_use]
    pub const fn at(&self) -> Point3 {
        self.at
    }

    /// The shape built.
    #[must_use]
    pub const fn shape(&self) -> CornerShape {
        self.shape
    }

    /// The faces of the blended body made for the corner, beside those of the blends
    /// themselves; none at a mitre. Of a fill, face `i` from side `i`'s middle to side
    /// `i + 1`'s; of the graph fill or an order-2 fill, the patch at each section, then the
    /// part at each face.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Whether the corner is an N-sided fill (row `BL14d`). It has no exact surface to be
    /// measured against, so its accuracy is `Unproven` and no bound is claimed for it but its
    /// sides' (research 80 R16).
    #[must_use]
    pub const fn is_filled(&self) -> bool {
        self.fill.is_some()
    }

    /// Of a fill, for each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`),
    /// the proved bound of the distance between its curve and the fill's two edges along it.
    /// None for the graph fill or an order-2 fill, whose sections are the rounds' own and whose
    /// springs are its own curves on the faces, and at a corner not filled.
    #[must_use]
    pub fn sides(&self) -> &[SpanBound] {
        self.fill.as_deref().unwrap_or_default()
    }

    /// The corner carried across an edit `c` that made `out`: each face gone, the pieces cut
    /// from it.
    pub(crate) fn carried(&mut self, c: &Changes, out: &Brep) {
        let mut free = |_: usize| Ok::<_, Infallible>(());
        let done = Pieces::of(self.faces.iter().copied(), c, &mut free)
            .and_then(|pieces| self.carried_by(&pieces, out, &mut free));
        let Ok(()) = done;
    }

    /// [`MadeCorner::carried`] by the `pieces` of the edit, among them those of this corner's faces; `pay` is
    /// told of each before it is read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives, the corner as it was.
    pub(crate) fn carried_by<E>(
        &mut self,
        pieces: &Pieces,
        out: &Brep,
        pay: &mut dyn FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let mut faces = Vec::with_capacity(self.faces.len());
        for &f in &self.faces {
            pay(1)?;
            if out.face(f).is_some() {
                faces.push(f);
            }
            for &p in pieces.from(f) {
                pay(1)?;
                if out.face(p).is_some() {
                    faces.push(p);
                }
            }
        }
        self.faces = faces;
        Ok(())
    }

    /// This corner's faces on `out` by what an edit kept of each (`kept`), a face another took in included; `pay`
    /// is told of each before it is read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives, the corner as it was.
    pub(crate) fn followed<E>(
        &mut self,
        kept: &KeptIndex<FaceId>,
        out: &Brep,
        pay: &mut dyn FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let (mut faces, mut listed) = (Vec::with_capacity(self.faces.len()), BTreeSet::new());
        for &f in &self.faces {
            pay(1)?;
            for to in kept.of(f) {
                pay(1)?;
                if out.face(to).is_some() && listed.insert(to) {
                    faces.push(to);
                }
            }
        }
        self.faces = faces;
        Ok(())
    }
}

/// Where an edit left some faces of the body it edited: found in one pass over its lists, however many the
/// faces are.
pub(crate) struct Pieces {
    /// For each of the faces, the new faces with it among their origins, in the order of the edit's list.
    from: BTreeMap<FaceId, Vec<FaceId>>,
    /// Those of the faces the edit removed.
    gone: BTreeSet<FaceId>,
}

impl Pieces {
    /// Of `faces`, across the edit `c`; `pay` is told of each entry before it is read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives.
    pub(crate) fn of<E>(
        faces: impl Iterator<Item = FaceId>,
        c: &Changes,
        pay: &mut dyn FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut from: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for f in faces {
            pay(1)?;
            from.entry(f).or_default();
        }
        for (piece, origins) in &c.faces.created {
            pay(1)?;
            for o in origins {
                pay(1)?;
                if let Origin::Face(f) = o
                    && let Some(to) = from.get_mut(f)
                {
                    to.push(*piece);
                }
            }
        }
        let mut gone = BTreeSet::new();
        for f in &c.faces.removed {
            pay(1)?;
            if from.contains_key(f) {
                gone.insert(*f);
            }
        }
        Ok(Self { from, gone })
    }

    /// The new faces that come from `f`.
    pub(crate) fn from(&self, f: FaceId) -> &[FaceId] {
        self.from.get(&f).map_or(&[], Vec::as_slice)
    }

    /// Whether the edit removed `f`.
    pub(crate) fn is_gone(&self, f: FaceId) -> bool {
        self.gone.contains(&f)
    }
}

/// The faces of the corners filled ([`MadeCorner::is_filled`]).
pub(crate) fn fill_faces(corners: &[MadeCorner]) -> impl Iterator<Item = FaceId> + '_ {
    corners
        .iter()
        .filter(|c| c.is_filled())
        .flat_map(|c| c.faces.iter().copied())
}

/// The shape of a fill at `corner` ([`crate::fill`]): what its rounds are, as no ball rolls it.
pub(crate) fn filled(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> CornerShape {
    let blended = corner.blended();
    let mut bends = blended.iter().map(|&e| bend_of(plan, e));
    let first = bends.next();
    if bends.any(|b| Some(b) != first) {
        CornerShape::MixedPatch
    } else if blended.iter().all(|&e| ball_round(plan, asks, e))
        && !equal_sizes(plan, asks, blended)
    {
        CornerShape::UnequalPatch
    } else {
        CornerShape::Setback
    }
}

/// The shape of a corner of rounds of both bends built in passes: the ball's, where it is three
/// rounds and the two of one bend have one radius (it rolls round the third: what
/// [`crate::CornerChoice::RollingBall`] takes), else [`CornerShape::MixedInPasses`].
pub(crate) fn mixed_in_passes(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> CornerShape {
    let blended = corner.blended();
    let ball = blended.len() == 3
        && corner.others().is_empty()
        && blended.iter().all(|&e| ball_round(plan, asks, e))
        && blended.iter().enumerate().any(|(i, &a)| {
            blended
                .iter()
                .skip(i + 1)
                .any(|&b| bend_of(plan, a) == bend_of(plan, b) && equal_sizes(plan, asks, &[a, b]))
        });
    if ball {
        CornerShape::RollingBall
    } else {
        CornerShape::MixedInPasses
    }
}

/// The shape of a corner whose `pair` of equal rounds was rolled round the round of `odd`, built
/// first ([`crate::corner::saddle`]): the ball's where the odd round is of the other bend, of
/// the pair's radius, or at least twice it and `square` to both, else
/// [`CornerShape::UnequalInPasses`].
pub(crate) fn round_the_odd(
    plan: &Plan,
    asks: &[BlendAsk],
    odd: EdgeId,
    pair: EdgeId,
    square: bool,
) -> CornerShape {
    let ball = bend_of(plan, odd) != bend_of(plan, pair)
        || equal_sizes(plan, asks, &[odd, pair])
        || (square
            && size_of(plan, asks, odd)
                .zip(size_of(plan, asks, pair))
                .is_some_and(|(big, r)| big.mm() >= 2.0 * r.mm() * (1.0 - 1e-12)));
    if ball {
        CornerShape::RollingBall
    } else {
        CornerShape::UnequalInPasses
    }
}

/// The vertex the edit `c` made `v` of, or `v` where it made none.
pub(crate) fn source(c: &Changes, v: VertexId) -> VertexId {
    c.vertices
        .origins(v)
        .and_then(|os| {
            os.iter().find_map(|o| match *o {
                Origin::Vertex(from) => Some(from),
                _ => None,
            })
        })
        .unwrap_or(v)
}

/// `corners` of a blend of the body the edit `before` made, at the vertices that edit made them of:
/// what every step that edits the body ahead of the blend gives back.
pub(crate) fn traced(corners: Vec<MadeCorner>, before: &Changes) -> Vec<MadeCorner> {
    let mut out = Vec::with_capacity(corners.len());
    for mut c in corners {
        c.vertex = source(before, c.vertex);
        put(&mut out, c);
    }
    out
}

/// The corners of a pass, `first`, and of one after it, `then`, as one blend's: `before` is what
/// changed up to the later pass's body, `during` what that pass changed to make `out`, the body
/// that pass made and no later one ([`Passes::end`]). One
/// record a corner (module docs).
pub(crate) fn joined(
    mut first: Vec<MadeCorner>,
    then: Vec<MadeCorner>,
    before: &Changes,
    during: &Changes,
    out: &Brep,
) -> Vec<MadeCorner> {
    for c in &mut first {
        c.carried(during, out);
    }
    for mut c in then {
        c.vertex = source(before, c.vertex);
        put(&mut first, c);
    }
    first
}

/// What the passes of one blend made, one after another.
#[derive(Debug, Default)]
pub(crate) struct Passes {
    changes: Option<Changes>,
    made: Vec<MadeFace>,
    corners: Vec<MadeCorner>,
}

impl Passes {
    /// What the passes so far changed of the body the first was given; `None` before the first.
    pub(crate) const fn changes(&self) -> Option<&Changes> {
        self.changes.as_ref()
    }

    /// Takes in a pass that ended at `out`: what it changed, its faces, its `corners` by the
    /// vertices of the body it was given, and `rounds`, faces of `out` it made at corners told by
    /// the first pass's body. Done as each pass ends: a corner's face that a pass replaces is
    /// followed there and nowhere later, since the last body may hold neither it nor what first
    /// replaced it.
    pub(crate) fn end(
        &mut self,
        during: Changes,
        made: Vec<MadeFace>,
        corners: Vec<MadeCorner>,
        rounds: Vec<MadeCorner>,
        out: &Brep,
    ) {
        self.made.extend(made);
        self.changes = Some(match self.changes.take() {
            None => {
                self.corners = corners;
                during
            }
            Some(before) => {
                let first = core::mem::take(&mut self.corners);
                self.corners = joined(first, corners, &before, &during, out);
                before.then(during, out, |o| o)
            }
        });
        for c in rounds {
            put(&mut self.corners, c);
        }
    }

    /// Follows the faces made so far through a step, `during`, that cut the body and made `out`: one
    /// parted is its pieces, one gone is none.
    pub(crate) fn cut(&mut self, during: &Changes, out: &Brep) {
        let mut now = Vec::with_capacity(self.made.len());
        for m in self.made.drain(..) {
            let pieces = during
                .faces
                .split_of(m.face)
                .map_or_else(|| vec![m.face], |s| s.pieces.clone());
            for face in pieces {
                if out.face(face).is_some() {
                    now.push(MadeFace { face, ..m.clone() });
                }
            }
        }
        self.made = now;
    }

    /// The changes of all the passes, their faces and the corners by the first body's vertices.
    pub(crate) fn into_parts(self) -> (Option<Changes>, Vec<MadeFace>, Vec<MadeCorner>) {
        (self.changes, self.made, self.corners)
    }
}

/// `c` among `corners`, one with the record of its vertex where there is one.
pub(crate) fn put(corners: &mut Vec<MadeCorner>, c: MadeCorner) {
    let Some(at) = corners.iter_mut().find(|x| x.vertex == c.vertex) else {
        corners.push(c);
        return;
    };
    if at.shape != c.shape {
        at.shape = CornerShape::Other;
    }
    for f in c.faces {
        if !at.faces.contains(&f) {
            at.faces.push(f);
        }
    }
    if let Some(sides) = c.fill {
        at.fill.get_or_insert_default().extend(sides);
    }
}

/// `corners` with the corner at `vertex` of `body` stated as `shape`, and `faces` among its own:
/// what the passes that built it know of the two together.
pub(crate) fn named(
    corners: &mut Vec<MadeCorner>,
    body: &Brep,
    vertex: VertexId,
    shape: CornerShape,
    faces: Vec<FaceId>,
) {
    if let Some(c) = MadeCorner::new(body, vertex, shape, faces) {
        put(corners, c);
    }
    for c in corners.iter_mut().filter(|c| c.vertex == vertex) {
        c.shape = shape;
    }
}

/// `made`, the corners of the blend of `asks` on `body`, as the caller reads them: each at its
/// place on `body`, in the order made, then each corner no pass recorded as
/// [`CornerShape::Other`]. A record at a vertex `body` does not have (one an edit ahead of the
/// blend made, no corner of the caller's) goes, but a fill's: its faces are the blend's to name.
///
/// # Errors
///
/// A stop or a spent budget.
// perf: at a vertex of two asked edges with no record, whether they run on into each other
pub(crate) fn as_asked(
    body: &Brep,
    asks: &[BlendAsk],
    mut made: Vec<MadeCorner>,
    cx: &Cx<'_>,
) -> Result<Vec<MadeCorner>, InsertError> {
    made.retain_mut(|c| match body.vertex(c.vertex) {
        Some(v) => {
            c.at = v.point();
            true
        }
        None => c.is_filled(),
    });
    let mut edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    edges.sort_unstable();
    edges.dedup();
    let mut ends: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in &edges {
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            ends.entry(v).or_default().push(e);
        }
    }
    for c in &made {
        ends.remove(&c.vertex);
    }
    for (v, at) in ends {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let corner = match at.as_slice() {
            [] | [_] => false,
            &[a, b] => match crate::chain::runs_on(body, a, b, v) {
                Ok(on) => !on,
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                // not told to run on: a corner, of no shape said
                Err(_) => true,
            },
            _ => true,
        };
        if corner {
            made.extend(MadeCorner::new(body, v, CornerShape::Other, Vec::new()));
        }
    }
    Ok(made)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityChanges, Origins, Tracked};
    use scx_num::fmath::{cos, sin};

    use super::*;

    /// A prism on `n` sides: `n + 2` faces and `2 n` vertices, each numbered from 0.
    fn prism(n: usize) -> Brep {
        let turn = |i: usize| core::f64::consts::TAU * i as f64 / n as f64;
        let points: Vec<Point3> = (0..2 * n)
            .map(|i| Point3::new(cos(turn(i % n)), sin(turn(i % n)), (i / n) as f64))
            .collect();
        let mut rings = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
        let doc = Document::default();
        scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// `to` made of `from`, which is gone.
    fn replaced<I: Tracked>(from: I, to: I) -> EntityChanges<I> {
        let mut c = EntityChanges::default();
        c.created.push((to, Origins::new(vec![from.origin()])));
        c.removed.push(from);
        c
    }

    /// Three passes at one corner, whose vertex each of the first two replaces and whose face the
    /// first makes as `F`. The third replaces it by `G`, or the second by `H` and the third that by
    /// `G`: the last body holds neither `F` nor `H`, and the corner has exactly `G`. The corner the
    /// third pass names by the vertex it was given is the first body's corner, not a second one.
    #[test]
    fn a_corner_s_face_and_vertex_are_followed_through_three_passes() {
        let (given, ended) = (prism(8), [prism(8), prism(7), prism(6)]);
        let last = |b: &Brep| b.faces().map(scx_brep::Face::id).max().unwrap();
        let [f, h, g] = [&ended[0], &ended[1], &ended[2]].map(last);
        let v = [0, 1, 2].map(VertexId::from_raw);
        for through in [false, true] {
            // where the second pass leaves `F`, it ends on a body that has it
            let second = if through { &ended[1] } else { &ended[0] };
            let from = if through { h } else { f };
            assert!(second.face(from).is_some());
            assert!(ended[2].face(f).is_none() && ended[2].face(h).is_none());
            let corner = |b: &Brep, v, faces| {
                MadeCorner::new(b, v, CornerShape::MixedInPasses, faces).unwrap()
            };
            let mut passes = Passes::default();
            let mut first = Changes::default();
            first.vertices = replaced(v[0], v[1]);
            passes.end(
                first,
                vec![],
                vec![corner(&given, v[0], vec![f])],
                vec![],
                &ended[0],
            );
            let mut then = Changes::default();
            then.vertices = replaced(v[1], v[2]);
            if through {
                then.faces = replaced(f, h);
            }
            passes.end(then, vec![], vec![], vec![], second);
            let mut end = Changes::default();
            end.faces = replaced(from, g);
            passes.end(
                end,
                vec![],
                vec![corner(second, v[2], vec![])],
                vec![],
                &ended[2],
            );
            let (_, _, corners) = passes.into_parts();
            let told: Vec<_> = corners.iter().map(|c| (c.vertex(), c.faces())).collect();
            assert_eq!(told, [(v[0], &[g][..])], "through another face: {through}");
        }
    }

    /// What one pass over an edit's lists finds of many faces is what a look through them for each face does,
    /// in the same order, a face asked twice and one with no piece too; and it reads each entry once.
    #[test]
    fn the_pieces_of_many_faces_are_found_in_one_pass() {
        let id = |i: usize| FaceId::from_raw(u32::try_from(i).unwrap());
        let n = 200;
        let mut c = Changes::default();
        c.faces.created = (0..n)
            .map(|k| {
                let of = [k * 7 % n, k * 3 % 11, n + k].map(|f| Origin::Face(id(f)));
                (id(1000 + k), Origins::new(of.to_vec()))
            })
            .collect();
        c.faces.removed = (0..n).step_by(3).map(id).collect();
        let asked = || (0..n).chain([5, 5 * n]).map(id);
        let mut paid = 0;
        let mut pay = |units: usize| {
            paid += units;
            Ok::<_, Infallible>(())
        };
        let pieces = Pieces::of(asked(), &c, &mut pay).unwrap();
        for f in asked() {
            let each: Vec<FaceId> = (c.faces.created.iter())
                .filter(|(_, os)| os.contains(Origin::Face(f)))
                .map(|(p, _)| *p)
                .collect();
            assert_eq!(pieces.from(f), each, "{f:?}");
            assert_eq!(pieces.is_gone(f), c.faces.removed.contains(&f), "{f:?}");
        }
        let named: usize = c
            .faces
            .created
            .iter()
            .map(|(_, os)| os.iter().count())
            .sum();
        let entries = c.faces.created.len() + c.faces.removed.len();
        assert_eq!(paid, asked().count() + named + entries);
    }
}
