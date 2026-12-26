// Written for solidcorex. Apache-2.0.
//! Where the shells a blend left alone lie once it is made (rows `PF7378`, `PF7217`).
//!
//! The room check ([`crate::room`]) finds a new face that crosses a wall. A cavity, or a loose
//! solid, wholly inside what a blend takes or fills crosses nothing: its shell is kept as it
//! was and stands on the wrong side of the blended skin, a negative shell in the air or a solid
//! in the material. So each connected piece of the result's boundary (a *skin*: shells joined
//! by their faces) is asked for its side of every skin the blend made a face of.
//!
//! **The proof.** A closed skin parts space in two, and a second one that does not cross it lies
//! whole on one side: one point of it, certified off the first skin, says which. The body's
//! regions say which side it is recorded on (the regions joined by every other skin); the
//! point's class ([`classify_point`]) against the blended skin alone, the others taken away,
//! says where it is. The two must agree. That the skins do not cross is the room check's
//! premise, not proved here. A skin of which no point is certified off the blended one touches
//! it, or cannot be told from it, and is refused by its place too: undecided never passes.
//!
//! **Which skins are asked.** What a blend takes or fills is a bounded region, and its boundary
//! is on faces the blend changed: on the old ones it took or trimmed and on the new ones it left.
//! The boxes of those, whole ([`changed`]), so hold the region, and a skin whose box is off theirs is
//! outside it and on the side it was on: it is not asked. Every other skin is. Where one box is
//! missing, of a changed entity or of a skin's face, nothing is left out on its account.
//!
//! What this settles is whether a skin stands *whole* on the wrong side. One that a new face
//! crosses is the room check's to refuse, and a crossing left undecided there stays undecided here.
//!
//! Asked of the finished blend, whichever route built it, so of a cavity passed over, of one that
//! holds a loose solid, and of a loose solid that a fill takes in, alike.
//!
//! perf: PF7378: a result of one skin (two shells) is counted and no more. One of several has its
//! skins joined and their boxes read; where one is met by the changed box, each blended skin is
//! copied once as a body and one point of each skin met is classified against it.
//! Instructions of one round, before and after, Sample: a plain box 3.02M and 3.02M; 64 cavities
//! out of reach 10.86M and 15.37M; one near cavity missed 2.89M and 3.24M, eight 4.76M and 5.58M.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, EntityChanges, Face, FaceId, FaceSide, RegionId, Shell,
    ShellId, Vertex, VertexId,
};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::pole_fault::unfinished;
use crate::room::Breaker;
use crate::{Blended, InsertError};

/// The sets of `0..n` joined so far.
struct Joined(Vec<usize>);

impl Joined {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn of(&self, mut i: usize) -> usize {
        while let Some(&up) = self.0.get(i)
            && up != i
        {
            i = up;
        }
        i
    }

    /// The least of the two sets' names is their one name.
    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.of(a), self.of(b));
        if let Some(up) = self.0.get_mut(a.max(b)) {
            *up = a.min(b);
        }
    }
}

/// A connected piece of a body's boundary.
struct Skin {
    shells: Vec<ShellId>,
    faces: BTreeSet<FaceId>,
}

/// `body`'s skins, in the order of their first shells; a shell with no face is on none.
fn skins(body: &Brep) -> Vec<Skin> {
    let ids: Vec<ShellId> = body.shells().map(Shell::id).collect();
    let at = |s: ShellId| ids.binary_search(&s).unwrap_or(0);
    let mut joined = Joined::new(ids.len());
    for f in body.faces() {
        let [a, b] = FaceSide::BOTH.map(|side| at(f.shell(side).id()));
        joined.join(a, b);
    }
    let mut all: Vec<Skin> = ids
        .iter()
        .map(|_| Skin {
            shells: Vec::new(),
            faces: BTreeSet::new(),
        })
        .collect();
    for (i, &s) in ids.iter().enumerate() {
        if let Some(skin) = all.get_mut(joined.of(i)) {
            skin.shells.push(s);
        }
    }
    for f in body.faces() {
        if let Some(skin) = all.get_mut(joined.of(at(f.shell(FaceSide::Front).id()))) {
            skin.faces.insert(f.id());
        }
    }
    all.retain(|s| !s.faces.is_empty());
    all
}

/// The region each of `body`'s regions is once every skin but `but` is taken away: the
/// outside for those joined to it, else the first of those joined.
struct Without {
    ids: Vec<RegionId>,
    joined: Joined,
}

impl Without {
    fn new(body: &Brep, skins: &[Skin], but: usize) -> Self {
        // the outside first, so that it names the set it is in
        let mut ids = vec![RegionId::OUTSIDE];
        ids.extend(
            body.regions()
                .map(scx_brep::Region::id)
                .filter(|&r| r != RegionId::OUTSIDE),
        );
        let mut it = Self {
            joined: Joined::new(ids.len()),
            ids,
        };
        for (_, skin) in skins.iter().enumerate().filter(|&(i, _)| i != but) {
            let mut on = skin
                .shells
                .iter()
                .filter_map(|&s| body.shell(s))
                .map(|s| it.at(s.region().id()))
                .collect::<Vec<_>>()
                .into_iter();
            if let Some(first) = on.next() {
                for r in on {
                    it.joined.join(first, r);
                }
            }
        }
        it
    }

    fn at(&self, r: RegionId) -> usize {
        self.ids.iter().position(|&x| x == r).unwrap_or(0)
    }

    fn name(&self, r: RegionId) -> RegionId {
        self.ids
            .get(self.joined.of(self.at(r)))
            .copied()
            .unwrap_or(RegionId::OUTSIDE)
    }
}

/// `skin` of `body` as a body of its own, the space on its bounded sides made solid, its
/// regions named by `regions`.
fn alone(body: &Brep, skin: &Skin, regions: &Without, cx: &Cx<'_>) -> Result<Brep, InsertError> {
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for u in skin
        .faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        edges.insert(u.edge().id());
        vertices.extend(u.edge().ends());
    }
    let mut d = body.edit();
    for f in body.faces().filter(|f| !skin.faces.contains(&f.id())) {
        d.remove_face(f.id());
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        d.remove_edge(e.id());
    }
    for v in body.vertices().filter(|v| !vertices.contains(&v.id())) {
        d.remove_vertex(v.id());
    }
    let mut used = BTreeSet::new();
    for s in body.shells() {
        if !skin.shells.contains(&s.id()) {
            d.remove_shell(s.id());
            continue;
        }
        let name = regions.name(s.region().id());
        used.insert(name);
        if let Some(rec) = d.shell_mut(s.id()) {
            rec.region = name;
            rec.wires.clear();
            rec.lone_vertices.clear();
        }
    }
    for r in body
        .regions()
        .map(scx_brep::Region::id)
        .filter(|&r| r != RegionId::OUTSIDE)
    {
        if !used.contains(&r) {
            d.remove_region(r);
        } else if let Some(rec) = d.region_mut(r) {
            rec.solid = true;
        }
    }
    d.finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(unfinished(cx.doc.resolution()))
}

/// `None` where `skin` of `body` is proved to lie in the region `on` of `against`; else the point
/// that says it does not or, where none is certified off `against`, a point of it.
fn stray(
    body: &Brep,
    skin: &Skin,
    (against, on): (&Brep, RegionId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point3>, InsertError> {
    let faces = || skin.faces.iter().filter_map(|&f| body.face(f));
    let ends = faces().flat_map(Face::uses).map(|u| u.start().point());
    let middles = faces()
        .flat_map(Face::uses)
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        });
    // a whole closed surface has no edge: any of its points is the face's
    let whole = faces()
        .filter(|f| f.loops().len() == 0)
        .map(|f| f.surface().point(Point2::new(0.0, 0.0)));
    let mut first = None;
    for p in ends.chain(middles).chain(whole) {
        first.get_or_insert(p);
        match classify_point(against, p, budget, cx.stop) {
            Ok(PointClass::In(r)) => return Ok((r != on).then_some(p)),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(InsertError::Exhausted(Exhausted { limit }));
            }
            Err(BodyqError::Cancelled) => return Err(InsertError::Stopped),
            // on the blended skin, or not decided against it: the next point's
            Ok(_) | Err(_) => {}
        }
    }
    Ok(Some(first.unwrap_or_else(|| Point3::new(0.0, 0.0, 0.0))))
}

/// The ids `c` names in the body before (`old`) or after the edit.
fn touched<I: Copy>(c: &EntityChanges<I>, old: bool) -> Vec<I> {
    let mut ids: Vec<I> = c.replaced.iter().map(|r| r.0).collect();
    ids.extend(c.merged.iter().map(|m| m.survivor));
    if old {
        ids.extend(&c.removed);
        ids.extend(c.split.iter().map(|s| s.from));
        ids.extend(c.merged.iter().flat_map(|m| &m.absorbed));
    } else {
        ids.extend(c.created.iter().map(|r| r.0));
        ids.extend(c.split.iter().flat_map(|s| &s.pieces));
    }
    ids
}

/// A box that holds all that lies between `before` and `after`, `c` the edit from one to the
/// other (module docs, **Which skins are asked**): the whole boxes of the faces, edges and
/// vertices it names, planes and lines as any other, and of the faces on an edge it names, whose own
/// record may stand while their rim moves. `None` where one of them is not found or has no box.
fn changed(before: &Brep, after: &Brep, c: &Changes) -> Option<Extent3d> {
    let mut boxes: Vec<Option<Extent3d>> = Vec::new();
    // a survivor the edit made is in the body after only
    let made_edges: BTreeSet<EdgeId> = c.edges.created.iter().map(|r| r.0).collect();
    let made_faces: BTreeSet<FaceId> = c.faces.created.iter().map(|r| r.0).collect();
    let made_vertices: BTreeSet<VertexId> = c.vertices.created.iter().map(|r| r.0).collect();
    for (body, old) in [(before, true), (after, false)] {
        let mut faces: BTreeSet<FaceId> = touched(&c.faces, old).into_iter().collect();
        for id in touched(&c.edges, old) {
            if old && made_edges.contains(&id) {
                continue;
            }
            let e = body.edge(id);
            boxes.push(e.and_then(Edge::bounding_box));
            faces.extend(e.into_iter().flat_map(Edge::uses).map(|u| u.face().id()));
        }
        for id in faces {
            if !(old && made_faces.contains(&id)) {
                boxes.push(body.face(id).and_then(Face::bounding_box));
            }
        }
        for id in touched(&c.vertices, old) {
            if !(old && made_vertices.contains(&id)) {
                boxes.push(body.vertex(id).and_then(Vertex::bounding_box));
            }
        }
    }
    all(boxes)
}

/// The box round all of `boxes`; `None` where there is none, or one is missing.
fn all(boxes: impl IntoIterator<Item = Option<Extent3d>>) -> Option<Extent3d> {
    let mut boxes = boxes.into_iter();
    let first = boxes.next()??;
    boxes.try_fold(first, |w, b| b.map(|b| w.union(b)))
}

/// Whether the box round `skin` of `body` meets `within`, or a face of it has none.
fn meets(body: &Brep, skin: &Skin, within: Extent3d) -> bool {
    let tol = body.resolution().zone().mm();
    all(skin
        .faces
        .iter()
        .map(|&f| body.face(f).and_then(Face::bounding_box)))
    .is_none_or(|b| !b.are_disjoint(&within, tol))
}

/// Refuses `done`, the blend of `before`, where a skin of its body lies whole on the other side of
/// a blended one than the body records (module docs). The work done.
///
/// # Errors
///
/// [`InsertError::BreaksThrough`] for such a skin, naming the size at which the round reaches
/// it where that has a closed form; a spent budget, a stop, and [`InsertError::Finish`] where
/// a skin alone is no body.
pub(crate) fn placed(before: &Brep, done: &Blended, cx: &Cx<'_>) -> Result<u64, InsertError> {
    if done.done.body.shells().len() <= 2 {
        return Ok(0);
    }
    placed_among(
        done,
        changed(before, &done.done.body, &done.done.changes),
        cx,
    )
}

/// [`placed`], of the skins that meet `within`, or of every one.
fn placed_among(done: &Blended, within: Option<Extent3d>, cx: &Cx<'_>) -> Result<u64, InsertError> {
    let body = &done.done.body;
    let skins = skins(body);
    if skins.len() < 2 {
        return Ok(0);
    }
    let asked: Vec<bool> = skins
        .iter()
        .map(|s| within.is_none_or(|w| meets(body, s, w)))
        .collect();
    let new: Vec<(FaceId, Breaker)> = crate::room::new_faces(&done.made, &done.corners);
    let mut budget = cx.budget();
    for (i, blended) in skins.iter().enumerate() {
        let by: Vec<(FaceId, Breaker)> = new
            .iter()
            .copied()
            .filter(|(f, _)| blended.faces.contains(f))
            .collect();
        let Some((&first, rest)) = by.split_first() else {
            continue;
        };
        let others = || {
            skins
                .iter()
                .zip(&asked)
                .enumerate()
                .filter(move |&(j, (_, &asked))| j != i && asked)
                .map(|(_, (skin, _))| skin)
        };
        if others().next().is_none() {
            continue;
        }
        let regions = Without::new(body, &skins, i);
        // an open sheet parts nothing
        let sides: BTreeSet<RegionId> = blended
            .shells
            .iter()
            .filter_map(|&s| body.shell(s))
            .map(|s| regions.name(s.region().id()))
            .collect();
        if sides.len() < 2 {
            continue;
        }
        let against = alone(body, blended, &regions, cx)?;
        let beside: BTreeSet<RegionId> = blended
            .shells
            .iter()
            .filter_map(|&s| body.shell(s))
            .map(|s| s.region().id())
            .collect();
        let mut at = None;
        let mut reached = Vec::new();
        for skin in others() {
            let mut on = skin
                .shells
                .iter()
                .filter_map(|&s| body.shell(s))
                .map(|s| s.region().id());
            let Some(side) = on.clone().next() else {
                continue;
            };
            if let Some(p) = stray(body, skin, (&against, regions.name(side)), &mut budget, cx)? {
                at.get_or_insert(p);
                // what stands in it is reached after it is
                if on.any(|r| beside.contains(&r)) {
                    reached.extend(skin.faces.iter().copied());
                }
            }
        }
        if let Some(at) = at {
            return Err(crate::room::swallows(
                body,
                &done.made,
                (first, rest),
                at,
                &reached,
            ));
        }
    }
    Ok(budget.used())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::{BlendAsk, Chamfer, Size};

    fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    fn block(o: [f64; 3], d: [f64; 3]) -> Brep {
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        let d = d.map(Length::from_mm);
        made::block(&f, d, &Document::default()).unwrap().body
    }

    fn of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        with(|cx| boolean(a, b, op, cx).unwrap().body)
    }

    /// The L of `consumed.rs`, 10 x 10 x 10 less x, z > 3, and a loose cube of side 0.5 at `at` in
    /// its corner; and it with that corner chamfered 7, which fills x, z >= 3, x + z <= 13 and ends
    /// on the L's far edges x = 10 and z = 10. Before its shells are asked for their place.
    fn filled(at: [f64; 3]) -> (Brep, Blended) {
        let l = of(
            &block([0.0; 3], [10.0; 3]),
            &block([3.0, -1.0, 3.0], [8.0, 12.0, 8.0]),
            BooleanOp::Subtract,
        );
        let b = of(&l, &block(at, [0.5; 3]), BooleanOp::Union);
        let mid = Point3::new(3.0, 5.0, 3.0);
        let edge = b
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    curve.point(interval.mid()).distance(mid) < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(7.0))),
            section: Section::Chord,
        };
        let opts = crate::BlendOptions::default();
        let done = with(|cx| crate::insert::blend_unplaced(&b, &[ask], &opts, cx)).unwrap();
        (b, done)
    }

    /// The box of the change holds the whole fill where the fill's far corners are named by no
    /// record: of the vertices, only the corner's own two are left on the list.
    #[test]
    fn far_vertices_that_keep_their_records_are_in_the_box_of_the_change() {
        let (b, done) = filled([5.0, 4.0, 5.0]);
        let mut c = done.done.changes.clone();
        let near = |body: &Brep, v: VertexId| {
            body.vertex(v).is_some_and(|v| {
                (v.point().x - 3.0).abs() < 1e-9 && (v.point().z - 3.0).abs() < 1e-9
            })
        };
        let v = &mut c.vertices;
        v.removed.retain(|&v| near(&b, v));
        v.replaced.clear();
        v.created.clear();
        v.merged.clear();
        v.split.clear();
        assert_eq!(v.removed.len(), 2);
        let within = changed(&b, &done.done.body, &c).unwrap();
        for p in [[3.0, 0.0, 3.0], [10.0, 0.0, 3.0], [3.0, 10.0, 10.0]] {
            let p = Point3::new(p[0], p[1], p[2]);
            assert!(within.min_distance_to_point(p) <= 0.0, "{p:?}: {within:?}");
        }
        let refused = with(|cx| placed_among(&done, Some(within), cx));
        assert!(
            matches!(refused, Err(InsertError::BreaksThrough(_))),
            "{refused:?}"
        );
    }

    /// An entity that is not found, or has no box, leaves no box for the change: every skin is asked.
    #[test]
    fn a_missing_box_leaves_no_box_of_the_change() {
        let (b, done) = filled([5.0, 4.0, 5.0]);
        let mut c = done.done.changes.clone();
        assert!(changed(&b, &done.done.body, &c).is_some());
        c.faces.removed.push(FaceId::from_raw(u32::MAX));
        assert!(changed(&b, &done.done.body, &c).is_none());
        let bx = b.bounding_box();
        assert!(all([bx, None, bx]).is_none());
        assert!(all([bx, bx]).is_some());
    }

    /// The same answers whether skins off the change are left out or not: the cube in the fill
    /// refused, one past the diagonal and one far off kept.
    #[test]
    fn leaving_skins_out_changes_no_answer() {
        for (at, kept) in [
            ([5.0, 4.0, 5.0], false),
            ([8.0, 4.0, 8.0], true),
            ([50.0, 4.0, 5.0], true),
        ] {
            let (b, done) = filled(at);
            let within = changed(&b, &done.done.body, &done.done.changes);
            assert!(within.is_some());
            let [some, every] = [within, None].map(|w| with(|cx| placed_among(&done, w, cx)));
            assert_eq!([some.is_ok(), every.is_ok()], [kept; 2], "{at:?}");
            // the far one is left out
            let body = &done.done.body;
            let met = skins(body)
                .iter()
                .filter(|s| meets(body, s, within.unwrap()))
                .count();
            assert_eq!(met, if at[0] > 40.0 { 1 } else { 2 }, "{at:?}");
        }
    }

    /// A skin every point of which lies on the other has no side certified, and is told as strayed
    /// whichever side is recorded: undecided never passes.
    #[test]
    fn a_skin_with_no_point_certified_is_not_passed() {
        let b = block([0.0; 3], [10.0; 3]);
        let all = skins(&b);
        let [skin] = &all[..] else { panic!("one skin") };
        let solid = b.regions().find(|r| r.is_solid()).unwrap().id();
        for on in [solid, RegionId::OUTSIDE] {
            let at = with(|cx| stray(&b, skin, (&b, on), &mut cx.budget(), cx)).unwrap();
            assert!(at.is_some(), "{on:?}");
        }
        // off it, a point says which
        let inner = block([4.0; 3], [1.0; 3]);
        let one = skins(&inner);
        let side = |on| with(|cx| stray(&inner, &one[0], (&b, on), &mut cx.budget(), cx)).unwrap();
        assert!(side(solid).is_none());
        assert!(side(RegionId::OUTSIDE).is_some());
    }
}
