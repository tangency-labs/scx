// Written for solidcorex. Apache-2.0.
//! Re-edit an oblique, through-going bore after it has opened a side
//! or broken into pieces across another opening. Its rims need no
//! longer be whole loops on the end faces.
use super::{
    Affine, Brep, Cx, Done, FaceId, FaceSide, Frame, Length, Moved, OffsetError, Origin, Report,
    Surface,
};
use crate::thin::outward_plane;

use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_num::{budget::Budget, frame::Sense, vector2d::Point2};
use scx_planar::{Region, Segment};
use std::collections::{BTreeMap, BTreeSet};

type Tick<'a> = dyn FnMut() -> Option<()> + 'a;

struct Stock {
    frame: Frame,
    h: f64,
    caps: [FaceId; 2],
    section: Region,
    sources: Vec<Vec<FaceId>>,
    links: Pieces,
}

/// A cut across a corner may separate a wall into disconnected pieces.
/// Only pieces on the same oriented, stored plane bordering this bore
/// participate. The reciprocal joint graph must still have degree two,
/// and the original drill must recover *all* the pieces.
#[derive(Clone, Default)]
struct Pieces(BTreeMap<FaceId, FaceId>);

impl Pieces {
    fn read(body: &Brep, rims: &BTreeSet<FaceId>, tick: &mut Tick<'_>) -> Option<Self> {
        let mut links = Self::default();
        for &id in rims {
            let f = body.face(id)?;
            let Some(plane) = outward_plane(f) else {
                continue;
            };
            for &prior in rims.range(..id) {
                tick()?;
                if outward_plane(body.face(prior)?) == Some(plane)
                    && f.surface() == body.face(prior)?.surface()
                {
                    links.0.insert(id, prior);
                    break;
                }
            }
        }
        Some(links)
    }

    fn source(&self, id: FaceId) -> FaceId {
        self.0.get(&id).copied().unwrap_or(id)
    }

    fn all(&self, id: FaceId) -> impl Iterator<Item = FaceId> + '_ {
        std::iter::once(id).chain(
            self.0
                .iter()
                .filter_map(move |(&i, &source)| (source == id).then_some(i)),
        )
    }
}

struct Side {
    prev: FaceId,
    start: Point2,
    next: FaceId,
}

const EPS: f64 = 64. * f64::EPSILON;

/// Use only surviving longitudinal joints. No extension through an
/// unknown corner: each side must name both neighbours unambiguously.
fn side(
    body: &Brep,
    wall: scx_brep::Face<'_>,
    links: &Pieces,
    frame: &Frame,
    caps: [FaceId; 2],
    cut: &BTreeSet<FaceId>,
    round: f64,
    tick: &mut Tick<'_>,
) -> Option<Side> {
    let (_, normal) = outward_plane(wall)?;
    let axis = frame.z().as_vec();
    if normal.dot(axis).abs() > EPS {
        return None;
    }
    let mut ends = BTreeMap::new();
    for part in links.all(wall.id()) {
        for u in body.face(part)?.uses() {
            tick()?;
            let e = u.edge();
            let other = links.source(e.fins().find(|f| f.face != part)?.face);
            if other == wall.id() {
                return None;
            }
            if cut.contains(&other) || caps.contains(&other) {
                continue;
            }
            if !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) {
                return None;
            }
            let p = e.start().point();
            if (p - e.end().point()).cross(axis).length() > round {
                return None;
            }
            if let Some(old) = ends.insert(other, p)
                && (p - old).cross(axis).length() > round
            {
                return None;
            }
        }
    }
    let mut joints = ends.into_iter();
    let mut a = joints.next()?;
    let mut b = joints.next()?;
    if joints.next().is_some() {
        return None;
    }
    let d = (b.1 - a.1).dot(axis.cross(normal));
    if d.abs() <= round {
        return None;
    }
    if d < 0. {
        std::mem::swap(&mut a, &mut b);
    }
    let offset = a.1 - frame.origin();
    Some(Side {
        prev: a.0,
        next: b.0,
        start: Point2::new(
            offset.dot(frame.x().as_vec()),
            offset.dot(frame.y().as_vec()),
        ),
    })
}

type Ring = (Vec<Segment>, Vec<FaceId>);
fn ring(sides: &mut BTreeMap<FaceId, Side>, first: FaceId, tick: &mut Tick<'_>) -> Option<Ring> {
    let mut ids = Vec::new();
    let mut segments = Vec::new();
    let mut id = first;
    loop {
        tick()?;
        let a = sides.get(&id)?;
        let b = sides.get(&a.next)?;
        if b.prev != id {
            return None;
        }
        segments.push(Segment::line(a.start, b.start));
        ids.push(id);
        id = a.next;
        if id == first {
            break;
        }
        if ids.len() >= sides.len() {
            return None;
        }
    }
    for i in &ids {
        sides.remove(i)?;
    }
    Some((segments, ids))
}

/// The caps and the ordered, outward-facing side graph determine a
/// candidate section, including the *other* through openings. Its
/// material must still pass the replay proof before it can be used.
fn read(
    body: &Brep,
    cap: FaceId,
    opposite: FaceId,
    links: &Pieces,
    cut: &BTreeSet<FaceId>,
    tick: &mut Tick<'_>,
) -> Option<Stock> {
    let Surface::Plane(p) = body.face(cap)?.surface() else {
        return None;
    };
    let frame = *p.frame();
    let n = frame.z().as_vec();
    let o = frame.origin();
    let (_, out) = outward_plane(body.face(cap)?)?;
    let (end, back) = outward_plane(body.face(opposite)?)?;
    let h = (end - o).dot(n);
    let zone = body.resolution().zone().mm();
    let round = EPS * body.bounding_box()?.max_dimension().max(o.max_dimension());
    if h.abs() <= zone
        || round > zone
        || n.cross(back).length() > EPS
        || n.dot(out) * h >= 0.
        || n.dot(back) * h <= 0.
    {
        return None;
    }
    let caps = if h > 0. {
        [cap, opposite]
    } else {
        [opposite, cap]
    };
    let mut sides = BTreeMap::new();
    let mut holes = Vec::new();
    for f in body.faces() {
        tick()?;
        if caps.contains(&f.id()) || cut.contains(&f.id()) || links.source(f.id()) != f.id() {
            continue;
        }
        if let Some((_, c)) = super::bore(body, f.id()) {
            if c.frame().z().as_vec().cross(n).length() > EPS
                || !f.uses().all(|u| {
                    u.edge()
                        .fins()
                        .all(|j| j.face == f.id() || caps.contains(&j.face))
                })
            {
                return None;
            }
            let delta = c.frame().origin() - o;
            let centre = Point2::new(delta.dot(frame.x().as_vec()), delta.dot(frame.y().as_vec()));
            holes.push((
                vec![Segment::circle(centre, c.radius().mm(), Sense::Reversed)],
                vec![f.id()],
            ));
        } else {
            sides.insert(
                f.id(),
                side(body, f, links, &frame, caps, cut, round, tick)?,
            );
        }
    }
    let mut outer = None;
    while let Some(&first) = sides.keys().next() {
        let contour = ring(&mut sides, first, tick)?;
        if scx_planar::loop_orientation(&contour.0)? {
            if outer.replace(contour).is_some() {
                return None;
            }
        } else {
            holes.push(contour);
        }
    }
    let (outline, ids) = outer?;
    let (inner, labels): (Vec<_>, Vec<_>) = holes.into_iter().unzip();
    let section = Region::new(outline, inner, body.resolution()).ok()?;
    if !section.pinches().is_empty() {
        return None;
    }
    Some(Stock {
        frame,
        h,
        caps,
        section,
        sources: std::iter::once(ids).chain(labels).collect(),
        links: links.clone(),
    })
}

/// Members of a split wall have the very same stored cylinder, including
/// its chart. Sharing just an approximate axis and radius is not enough.
fn recognize(
    body: &Brep,
    ids: &[FaceId],
    allow_straight: bool,
    tick: &mut Tick<'_>,
) -> Option<(Stock, Vec<FaceId>)> {
    let (wall, c) = super::bore(body, *ids.first()?)?;
    if !ids
        .iter()
        .all(|&id| body.face(id).is_some_and(|f| f.surface() == wall.surface()))
    {
        return None;
    }
    if !allow_straight
        && !wall.uses().any(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Ellipse(_),
                    ..
                }
            )
        })
    {
        return None;
    }
    if body.lumps().count() != 1 || body.vertices().any(|v| v.edges().next().is_none()) {
        return None;
    }
    let mut cut = BTreeSet::new();
    let mut rims = BTreeSet::new();
    for f in body.faces() {
        tick()?;
        if f.shell(FaceSide::Front).region().is_solid()
            == f.shell(FaceSide::Back).region().is_solid()
        {
            return None;
        }
        if f.surface() == wall.surface() {
            super::bore(body, f.id())?;
            cut.insert(f.id());
            rims.extend(super::side_rims(f).into_iter().map(|(i, _)| i));
        }
    }
    for edge in body.edges() {
        tick()?;
        if edge.fins().len() != 2 {
            return None;
        }
    }
    let links = Pieces::read(body, &rims, tick)?;
    rims.retain(|&id| links.source(id) == id);
    for &cap in &rims {
        let Some((_, n)) = outward_plane(body.face(cap)?) else {
            continue;
        };
        let axis = c.frame().z().as_vec();
        if n.dot(axis).abs() <= EPS || (!allow_straight && n.cross(axis).length() <= EPS) {
            continue;
        }
        for &other in rims.range((std::ops::Bound::Excluded(cap), std::ops::Bound::Unbounded)) {
            tick()?;
            if let Some(stock) = read(body, cap, other, &links, &cut, tick) {
                return Some((stock, cut.into_iter().collect()));
            }
        }
    }
    None
}

impl Stock {
    fn make(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        let span = scx_make::Span::new(
            Length::from_mm(self.h.min(0.)),
            Length::from_mm(self.h.max(0.)),
        );
        let (mut draft, faces) =
            scx_make::extrude_in(body.edit_empty(), &self.section, &self.frame, span, cx)
                .map_err(|e| super::construction(&e))?;
        let labels = [(faces.start, self.caps[0]), (faces.end, self.caps[1])]
            .into_iter()
            .chain(
                faces
                    .walls
                    .iter()
                    .flatten()
                    .copied()
                    .zip(self.sources.iter().flatten().copied()),
            );
        let labels: BTreeMap<_, _> = labels.collect();
        if labels.len() != draft.faces().len() {
            return Err(super::super::topology(&self.caps));
        }
        for (&new, &old) in &labels {
            for piece in self.links.all(old) {
                draft
                    .derive(new, Origin::Face(piece))
                    .map_err(|e| OffsetError::Defect(crate::OffsetDefect::Lineage(e)))?;
            }
        }
        let mut budget = cx.budget();
        lineage(
            body,
            &mut draft,
            &labels,
            |f| self.links.source(f),
            cx,
            &mut budget,
        )?;
        let (mut shape, changes) = draft
            .finish(cx.doc)
            .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
        crate::join::gate_moved(&mut shape, cx)?;
        Ok(Done::new(shape, changes, Report::empty(0)))
    }
}

/// An extrusion of a polygon (possibly with polygonal and circular
/// holes) has one rim edge per pair of supports. A corner has three.
/// Derive each such edge from all surviving portions before the new
/// subtraction clips it. The cut may have removed a corner completely.
pub(super) fn lineage(
    body: &Brep,
    draft: &mut scx_brep::Draft,
    labels: &BTreeMap<FaceId, FaceId>,
    source: impl Fn(FaceId) -> FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    let mut on_edge: BTreeMap<_, BTreeSet<_>> = BTreeMap::new();
    let mut at_vertex: BTreeMap<_, BTreeSet<_>> = BTreeMap::new();
    for f in draft.faces() {
        let old = *labels
            .get(&f.id())
            .ok_or_else(|| super::super::topology(&[]))?;
        for u in f.uses() {
            super::super::tick(cx, budget)?;
            let e = u.edge().ok_or_else(|| super::super::topology(&[]))?;
            on_edge.entry(e.id()).or_default().insert(old);
            for v in e.ends() {
                at_vertex.entry(v).or_default().insert(old);
            }
        }
    }
    // Two pieces of a periodic wall may share the same supports.
    // In that case incidence alone cannot identify the descendant.
    fn unique<T: Ord>(
        rows: BTreeMap<T, BTreeSet<FaceId>>,
        size: usize,
    ) -> BTreeMap<BTreeSet<FaceId>, Option<T>> {
        let mut map = BTreeMap::new();
        for (id, key) in rows {
            if key.len() == size {
                map.entry(key).and_modify(|v| *v = None).or_insert(Some(id));
            }
        }
        map
    }
    let edges = unique(on_edge, 2);
    let corners = unique(at_vertex, 3);
    let defect = |e| OffsetError::Defect(crate::OffsetDefect::Lineage(e));
    for e in body.edges() {
        super::super::tick(cx, budget)?;
        let key: BTreeSet<_> = e.fins().map(|n| source(n.face)).collect();
        if let Some(&Some(next)) = edges.get(&key) {
            draft.derive(next, Origin::Edge(e.id())).map_err(defect)?;
        }
    }
    for v in body.vertices() {
        super::super::tick(cx, budget)?;
        let key: BTreeSet<_> = v
            .edges()
            .flat_map(|e| e.fins().map(|n| source(n.face)))
            .collect();
        if let Some(&Some(next)) = corners.get(&key) {
            draft.derive(next, Origin::Vertex(v.id())).map_err(defect)?;
        }
    }
    Ok(())
}

struct Recovered {
    base: Done<Moved>,
    picked: Vec<FaceId>,
}

/// The stock is only a hypothesis. Confirm that drilling it along
/// the current axis recreates the complete solid, including material
/// on the far side of every crossed opening.
fn recover(
    body: &Brep,
    ids: &[FaceId],
    allow_straight: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Recovered>, OffsetError> {
    let Some((stock, picked)) = super::super::end::scan(cx, budget, |tick| {
        recognize(body, ids, allow_straight, tick)
    })?
    else {
        return Ok(None);
    };
    let Some((_, c)) = ids.first().and_then(|&id| super::bore(body, id)) else {
        return Ok(None);
    };
    let base = cx.metered(budget, |cx| stock.make(body, cx))?;
    let again = super::drill(
        &base.body,
        &picked,
        c,
        &Affine::IDENTITY,
        (None, None),
        cx,
        budget,
    )?;
    if !again.report.is_clean() || !super::equivalent::same(body, &again.body, cx, budget)? {
        return Ok(None);
    }
    Ok(Some(Recovered { base, picked }))
}

pub(super) fn turn(
    body: &Brep,
    ids: &[FaceId],
    map: &Affine,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((_, c)) = ids.first().and_then(|&id| super::bore(body, id)) else {
        return Ok(None);
    };
    let Some(Recovered { base, picked }) = recover(body, ids, false, cx, budget)? else {
        return Ok(None);
    };
    let result = super::drill(&base.body, &picked, c, map, (None, None), cx, budget)?;
    cx.metered(budget, |cx| {
        super::finish(body, &picked, map, base.then(result), cx)
    })
}

/// Replacing a support can change both axis and radius. Use the actual
/// target cylinder, without trying to recover a rigid motion from it.
pub(in crate::direct) fn replace(
    body: &Brep,
    ids: &[FaceId],
    targets: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some((id, target @ Surface::Cylinder(new))) = targets.first() else {
        return Ok(None);
    };
    let Some((_, old)) = super::bore(body, *id) else {
        return Ok(None);
    };
    if old
        .frame()
        .z()
        .as_vec()
        .cross(new.frame().z().as_vec())
        .length()
        <= EPS
        || !targets.iter().all(|(_, s)| s == target)
    {
        return Ok(None);
    }
    let Some(Recovered { base, picked }) = recover(body, ids, true, cx, budget)? else {
        return Ok(None);
    };
    let cut = super::drill(
        &base.body,
        &picked,
        new,
        &Affine::IDENTITY,
        (None, None),
        cx,
        budget,
    )?;
    let moved: Vec<_> = picked.iter().map(|&i| (i, target.clone())).collect();
    cx.metered(budget, |cx| super::finish_on(&moved, base.then(cut), cx))
}
