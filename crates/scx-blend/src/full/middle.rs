// Written for solidcorex. Apache-2.0.
//! One full round over the patches of a split plane (issue 669).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EntityChanges, FaceId, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_stitch::StitchError;
use scx_surface::Surface;

use super::{
    BlendedFull, Flat, Full, FullAsk, FullError, Named, SMOOTH, across, build_on, extent,
    one_solid, outlines, pay, shared,
};

/// The body the caller picked on. A wall edge can outlive the patch that bounded it.
pub(super) struct Panels<'a> {
    body: &'a Brep,
    faces: BTreeSet<FaceId>,
}

/// Only a split of the middle is undone. In particular a coplanar neighbour that
/// was not picked cannot be swallowed by the merge.
pub(super) fn round(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let [a, b] = &ask.sides;
    let (&first, &second) = a.first().zip(b.first()).ok_or(FullError::NoFaces)?;
    if a.iter().any(|&f| f != first) || b.iter().any(|&f| f != second) {
        return Err(unsupported);
    }
    let sides = [first, second];
    let panels = Panels {
        body,
        faces: ask.middle.iter().copied().collect(),
    };
    for &face in &panels.faces {
        one_solid(body, [first, second, face])?;
        Flat::read(body, face)?;
        outlines(body, face, budget, cx.stop)?;
    }

    // The stitcher proves that the planes agree, even with different frames.
    // It protects every edge with a fin outside the selection.
    let merged = cx
        .metered(budget, |cx| scx_stitch::merge_faces(body, &ask.middle, cx))
        .map_err(|why| match why {
            StitchError::Exhausted { limit } => FullError::Exhausted(Exhausted { limit }),
            StitchError::Cancelled => FullError::Stopped,
            _ => FullError::NotPlaced,
        })?
        .done;
    budget
        .charge(merged.report.work)
        .map_err(FullError::Exhausted)?;
    let middle = panels.single(&merged.body, sides, &merged.changes)?;
    // A cut may reach a wall or an end, or end inside the middle at another cut.
    // Restore only the vertices the removed dividers left on the rim. A true
    // corner or a branch still there must stay. A joined edge keeps an input id.
    let mut ends = BTreeSet::new();
    for &e in &merged.changes.edges.removed {
        pay(1, budget, cx.stop)?;
        ends.extend(body.edge(e).into_iter().flat_map(scx_brep::Edge::ends));
    }
    let mut draft = merged.body.edit();
    let _joined = draft.join_edges_among_anew(&ends, cx.doc, |n| pay(n, budget, cx.stop))?;
    pay(merged.body.edges().len(), budget, cx.stop)?;
    let (whole, joins) = draft.finish(cx.doc).map_err(|_| FullError::NotPlaced)?;
    let changes = merged.changes.then(joins, &whole, |o| o);
    let faces = Named { sides, middle };
    let round = Full::read(&whole, faces, Some(&panels), budget, cx.stop)?;
    let beside = left_out(&whole, faces, budget, cx.stop)?;
    // one with the middle all round it is inside the strip whatever the size: it is told before the edge
    // builder, which meets it as an opening its rails cross and calls the round too large (PF11161)
    if let Some(face) = enclosed(&whole, middle, &beside, budget, cx.stop)? {
        return Err(FullError::MiddleStays { face });
    }
    let mut result = build_on(&whole, vec![round], None, Some(&panels), budget, cx)?;
    // One left out inside the strip is no opening: the round would take it unasked.
    if !beside.is_empty() {
        let before = budget.used();
        all_stay(&result.done.changes.faces, beside, budget, cx.stop)?;
        result.book(budget.used() - before, cx);
    }
    result.done.changes = changes.then(result.done.changes, &result.done.body, |o| o);
    Ok(result)
}

/// That each of `beside` is still there after `changes`.
fn all_stay(
    changes: &EntityChanges<FaceId>,
    beside: BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), FullError> {
    let kept = changes.kept_index(|n| pay(n, budget, stop))?;
    for face in beside {
        pay(1, budget, stop)?;
        if kept.of(face).next().is_none() {
            return Err(FullError::MiddleStays { face });
        }
    }
    Ok(())
}

/// The first of `beside` that no way leads out of but through `middle`: each of its neighbours is the
/// middle, or another of `beside` that is so too.
fn enclosed(
    whole: &Brep,
    middle: FaceId,
    beside: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, FullError> {
    let mut within: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut open = Vec::new();
    for &face in beside {
        let edges = outlines(whole, face, budget, stop)?;
        let next = edges.iter().flatten().map(|e| across(e, face));
        // an edge with no other face, or more than one, is no way through the middle
        match next.collect::<Option<BTreeSet<_>>>() {
            Some(next) if next.iter().all(|f| *f == middle || beside.contains(f)) => {
                within.insert(face, next);
            }
            _ => open.push(face),
        }
    }
    // what touches one with a way out has one too
    while let Some(out) = open.pop() {
        pay(within.len(), budget, stop)?;
        let touching = within.iter().filter(|(_, next)| next.contains(&out));
        let touching: Vec<_> = touching.map(|(&f, _)| f).collect();
        for face in touching {
            within.remove(&face);
            open.push(face);
        }
    }
    Ok(within.into_keys().next())
}

/// The faces beside the joined middle that run on in its plane and were not named.
fn left_out(
    whole: &Brep,
    faces: Named,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, FullError> {
    let zone = whole.resolution().zone().mm();
    let top = Flat::read(whole, faces.middle)?;
    let mut seen = BTreeSet::new();
    let mut out = BTreeSet::new();
    for edge in outlines(whole, faces.middle, budget, stop)?
        .into_iter()
        .flatten()
    {
        // a neighbour is read once, however many edges it has along the middle
        let Some(next) = across(&edge, faces.middle).filter(|&f| seen.insert(f)) else {
            continue;
        };
        if faces.sides.contains(&next)
            || !Flat::read(whole, next)
                .is_ok_and(|f| f.out.dot(top.out) > 0.0 && f.out.cross(top.out).length() <= SMOOTH)
        {
            continue;
        }
        let at = edge.start().point();
        let level = |p: Point3| (p - at).dot(top.out).abs() <= zone;
        if outlines(whole, next, budget, stop)?
            .into_iter()
            .flatten()
            .all(|e| level(e.start().point()) && level(e.end().point()))
        {
            out.insert(next);
        }
    }
    Ok(out)
}

impl Panels<'_> {
    /// A disconnected patch, or one across a crease, would remain. Prefer
    /// the component spanning both walls, then the one with more patches.
    /// Break ties by id so reversing the picks cannot change the refusal.
    fn single(
        &self,
        joined: &Brep,
        sides: [FaceId; 2],
        changes: &scx_brep::Changes,
    ) -> Result<FaceId, FullError> {
        let merges = &changes.faces.merged;
        if let [group] = merges.as_slice()
            && self.faces.contains(&group.survivor)
            && group.absorbed.len() + 1 == self.faces.len()
            && group.absorbed.iter().all(|f| self.faces.contains(f))
        {
            return Ok(group.survivor);
        }
        let rank = |&f: &FaceId| {
            let spans = sides.iter().all(|&s| !shared(joined, f, s).is_empty());
            let took = merges
                .binary_search_by_key(&f, |m| m.survivor)
                .ok()
                .and_then(|i| merges.get(i))
                .map_or(0, |m| m.absorbed.len());
            (spans, took, std::cmp::Reverse(f))
        };
        let face = self
            .faces
            .iter()
            .copied()
            .filter(|&f| joined.face(f).is_some())
            .min_by_key(rank)
            .ok_or(FullError::NotPlaced)?;
        Err(FullError::MiddleStays { face })
    }

    /// The original middle at the rim edge reported by the edge builder.
    pub(super) fn at(&self, wall: FaceId, edge: EdgeId) -> Result<FaceId, FullError> {
        self.body
            .edge(edge)
            .and_then(|e| across(&e, wall))
            .filter(|f| self.faces.contains(f))
            .ok_or(FullError::NotPlaced)
    }

    /// The single-face width check found a corner beyond a wall. Locate it
    /// on the original patches, including one absorbed by an earlier patch.
    pub(super) fn outside(&self, place: impl Fn(Point3) -> f64, width: f64) -> Option<FaceId> {
        let zone = self.body.resolution().zone().mm();
        self.faces.iter().copied().find(|&face| {
            let [near, far] = extent(self.body, face, &place);
            near < -zone || far > width + zone
        })
    }

    /// The edge builder left a planar piece. Its interior identifies an
    /// original patch even if the piece was cut off from the joined face.
    /// A point is used only to name a refusal, never to accept the round.
    pub(super) fn owner(
        &self,
        result: &Brep,
        left: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FaceId, FullError> {
        let piece = result.face(left).ok_or(FullError::NotPlaced)?;
        outlines(result, left, budget, stop)?;
        let mut boundary = None;
        for uv in piece.record().inner_uvs() {
            let point = piece.surface().point(uv);
            for &face in &self.faces {
                pay(1, budget, stop)?;
                let original = self.body.face(face).ok_or(FullError::NotPlaced)?;
                let Surface::Plane(plane) = original.surface() else {
                    return Err(FullError::NotFlat { face });
                };
                let p = plane.frame().to_local(point);
                match original.record().contains_uv(Point2::new(p.x, p.y)) {
                    Some(UvSide::Inside) => return Ok(face),
                    // Inside the remnant but on a divider, either patch has material left.
                    Some(UvSide::Near) => boundary = Some(face),
                    Some(UvSide::Outside) | None => {}
                }
            }
        }
        boundary.ok_or(FullError::NotPlaced)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod tests {
    use super::*;
    use scx_boolean::{Tool, split_faces};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};
    use scx_surface::Plane;
    use scx_testkit::bodies::{Kind, generate, made};

    /// A bar 20 long, 10 wide and 10 high, its top cut across at each of `cuts`.
    fn bar(cuts: &[f64]) -> Brep {
        let doc = Document::default();
        let corners =
            [[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
        let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let block = made::extrude(&region, &Frame::WORLD, span, &doc);
        let block = block.unwrap().body;
        let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.edge().start().point().z > 9.0);
        let top = block.faces().find(top).unwrap().id();
        let plane = |&x: &f64| {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y);
            Surface::Plane(Plane::new(frame.unwrap()))
        };
        let cuts: Vec<Surface> = cuts.iter().map(plane).collect();
        let tools: Vec<Tool<'_>> = cuts.iter().map(Tool::Surface).collect();
        let mut plain = PlainCx::new();
        let cut = split_faces(&block, &[top], &tools, &mut plain.cx(&doc));
        cut.unwrap().body
    }

    /// The side face of the bar at `y`.
    fn side(body: &Brep, y: f64) -> FaceId {
        let on = |f: &scx_brep::Face<'_>| {
            f.uses()
                .all(|u| (u.edge().start().point().y - y).abs() < 1e-9)
        };
        body.faces().find(on).unwrap().id()
    }

    /// All that is paid for a round beside a panel left out is noted as charged, the last look
    /// after it is built too.
    #[test]
    fn what_a_split_middle_pays_is_noted() {
        let doc = Document::default();
        let body = bar(&[4.0, 8.0]);
        let named = |f: &scx_brep::Face<'_>| {
            let mut ends = f.uses().map(|u| u.edge().start().point());
            ends.all(|p| p.z > 9.0 && p.x < 8.0 + 1e-9)
        };
        let middle: Vec<FaceId> = body.faces().filter(named).map(scx_brep::Face::id).collect();
        assert_eq!(middle.len(), 2);
        let ask = FullAsk {
            sides: [0.0, 10.0].map(|y| vec![side(&body, y)]),
            middle,
        };
        let (mut plain, mut budget) = (PlainCx::new(), Budget::unlimited());
        let done = round(
            &body,
            &ask,
            FullError::NotPlaced,
            &mut budget,
            &mut plain.cx(&doc),
        );
        assert_eq!(done.unwrap().made.len(), 2);
        assert_eq!(plain.charged(), budget.used());
    }

    /// A panel left out that has `pieces` edges along the middle is read once, not for each.
    #[test]
    fn a_neighbour_of_many_edges_is_read_once() {
        let doc = Document::default();
        let read = |pieces: u32| {
            let mut body = bar(&[8.0]);
            let across = |b: &Brep, y: f64| {
                let on = |e: &scx_brep::Edge<'_>| {
                    let ends = [e.start().point(), e.end().point()];
                    ends.iter().all(|p| (p.x - 8.0).abs() < 1e-9 && p.z > 9.0)
                        && (ends[0].y - y) * (ends[1].y - y) < 0.0
                };
                b.edges().find(on).unwrap().id()
            };
            for i in 1..pieces {
                let y = 10.0 * f64::from(i) / f64::from(pieces);
                let id = across(&body, y);
                let e = body.edge(id).unwrap();
                let EdgeShape::Curve { interval, .. } = e.shape() else {
                    panic!("a curve")
                };
                let [from, to] = [e.start(), e.end()].map(|v| v.point().y);
                let t = interval.min() + interval.length() * (y - from) / (to - from);
                let mut draft = body.edit();
                draft.split_edge(id, t).unwrap();
                body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            }
            let ends = body.edge(across(&body, 0.1)).unwrap();
            let [middle, beside] = ends.fins().map(|f| f.face).collect::<Vec<_>>()[..] else {
                panic!("two faces")
            };
            let faces = Named {
                sides: [0.0, 10.0].map(|y| side(&body, y)),
                middle,
            };
            let mut budget = Budget::unlimited();
            let found = left_out(&body, faces, &mut budget, &Stop::new()).unwrap();
            assert_eq!(found, BTreeSet::from([beside]));
            let used = budget.used();
            for limit in 0..used {
                let short = left_out(&body, faces, &mut Budget::new(limit), &Stop::new());
                assert!(matches!(short, Err(FullError::Exhausted(_))), "{limit}");
            }
            used
        };
        // an outline and four uses each, and the pieces: twice, for the two sides of them
        assert_eq!([1, 16, 32].map(read), [10, 40, 72]);
    }

    /// The last look, after the round is built: a face gone is told, and a short grant and a stop
    /// that come only then are too.
    #[test]
    fn a_grant_or_a_stop_that_ends_after_the_round_is_told() {
        let body = generate(Kind::Block, 1, 1).unwrap().draft;
        let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let mut changes = EntityChanges::default();
        changes.removed.push(ids[0]);
        let look = |faces: &[FaceId], limit, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let beside = faces.iter().copied().collect();
            all_stay(&changes, beside, &mut budget, stop).map(|()| budget.used())
        };
        let free = Stop::new();
        let used = look(&ids[1..], u64::MAX, &free).unwrap();
        assert_eq!(used, ids.len() as u64);
        assert_eq!(look(&ids[1..], used, &free), Ok(used));
        for limit in 0..used {
            let e = look(&ids[1..], limit, &free).unwrap_err();
            assert!(matches!(e, FullError::Exhausted(_)), "{limit}: {e:?}");
        }
        let gone = FullError::MiddleStays { face: ids[0] };
        assert_eq!(look(&ids, u64::MAX, &free), Err(gone));
        let stop = Stop::new();
        stop.set();
        assert_eq!(look(&ids, u64::MAX, &stop), Err(FullError::Stopped));
    }
}
