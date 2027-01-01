// Written for solidcorex. Apache-2.0.
//! A ring held as pieces of one net (row `PF9081`): a ring's face cut in two and then written on
//! nets has a net a piece, none of which closes, so option F did not see a ring and the chamfer
//! went to the blend, which builds another body (docs/12
//! `pin-groove-rim-chamfer-short-of-option-f`).
//!
//! The cut line is an edge between two faces of one surface, so the pieces are put back on that
//! surface before the plan is read ([`whole`]), as a cut torus's faces are on their torus, and
//! each face of the result is put on its own piece again ([`Whole::back`]).
//!
//! Two nets are pieces of one where the one is proved to run on from the other by their control
//! points and knots ([`NurbsSurface::run_on`]), and they are a ring where the net they make closes
//! both ways ([`rings`]); never because both look like one torus. A face goes from one net to
//! another only where the two are proved to be one at the same parameters over all of it, within a
//! length and not a scale of rounding, and what its uses and edges state grows by the bound
//! ([`OneNet::on`]). Any others stay as they are, and a ring of them is refused ([`parted`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_bodyq::{BodyqError, JoinTolerances, join};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::host::{rings, wall_planes};
use super::{faces_of, groove_on};
use crate::insert::{Blended, InsertError};
use crate::made_merge::{OneNet, one_net};
use crate::touching_faces::TANGENT;

/// A body whose ring is on one net, and what that net was put together from.
pub(super) struct Whole {
    pub(super) body: Brep,
    net: Surface,
    pieces: Vec<Arc<NurbsSurface<3>>>,
}

/// The faces reached from a first one over their edges, and those edges.
struct Reach<'a> {
    body: &'a Brep,
    faces: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    /// Those of the edges not asked for yet ([`parted`]).
    todo: Vec<EdgeId>,
}

impl<'a> Reach<'a> {
    fn new(body: &'a Brep) -> Self {
        Self {
            body,
            faces: BTreeSet::new(),
            edges: BTreeSet::new(),
            todo: Vec::new(),
        }
    }

    /// Takes `f` in, its edges' reading charged.
    fn take(&mut self, f: FaceId, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
        if self.faces.insert(f) {
            step(budget, 1, cx)?;
            for l in self
                .body
                .face(f)
                .into_iter()
                .flat_map(scx_brep::Face::loops)
            {
                for e in l.uses().map(|u| u.edge().id()) {
                    step(budget, 1, cx)?;
                    if self.edges.insert(e) {
                        self.todo.push(e);
                    }
                }
            }
        }
        Ok(())
    }

    /// The faces across `e` not taken in.
    fn across(&self, e: EdgeId) -> Vec<FaceId> {
        let mut on = faces_of(self.body, e);
        on.retain(|f| !self.faces.contains(f));
        on
    }
}

/// Charges `work` and polls the stop.
fn step(budget: &mut Budget, work: usize, cx: &Cx<'_>) -> Result<(), InsertError> {
    let work = u64::try_from(work).unwrap_or(u64::MAX);
    budget.charge(work).map_err(InsertError::Exhausted)?;
    cx.stop.check().map_err(|_| InsertError::Stopped)
}

/// `body` with the pieces of the ring `edges` lie on all on the net they are pieces of; `None`
/// where a face there is a ring as it is, or its net and those of the faces around it do not
/// make one.
///
/// # Errors
///
/// The budget's or a stop's.
// perf: a walk over the faces beside the asked edges; a net joined a piece where they are nets
// that do not close
pub(super) fn whole(
    body: &Brep,
    edges: &[EdgeId],
    cx: &Cx<'_>,
) -> Result<Option<Whole>, InsertError> {
    let mut budget = cx.budget();
    let beside: BTreeSet<FaceId> = edges.iter().flat_map(|&e| faces_of(body, e)).collect();
    for seed in beside {
        if let Some(whole) = whole_from(body, seed, &mut budget, cx)? {
            return Ok(Some(whole));
        }
    }
    Ok(None)
}

/// [`whole`] of the ring that `seed` is a piece of.
fn whole_from(
    body: &Brep,
    seed: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Whole>, InsertError> {
    let net_of = |f: FaceId| match body.face(f)?.surface() {
        Surface::Nurbs(n) => Some(Arc::clone(n)),
        _ => None,
    };
    let Some(first) = net_of(seed).filter(|n| !rings(&Surface::Nurbs(Arc::clone(n)))) else {
        return Ok(None);
    };
    let within = one_net(body.resolution().zone().mm());
    let mut net = NurbsSurface::clone(&first);
    let mut pieces = vec![first];
    let mut reach = Reach::new(body);
    reach.take(seed, budget, cx)?;
    // the faces round those taken, each once a net that runs on from what is joined so far
    'more: loop {
        let around: BTreeSet<FaceId> = (reach.edges.iter())
            .flat_map(|&e| reach.across(e))
            .collect();
        step(budget, reach.edges.len(), cx)?;
        for f in around {
            let Some(next) = net_of(f) else { continue };
            if !pieces.contains(&next) {
                step(budget, next.points().points().len(), cx)?;
                let Some(joined) = run_on(&net, &next, within) else {
                    continue;
                };
                net = joined;
                pieces.push(next);
            }
            reach.take(f, budget, cx)?;
            continue 'more;
        }
        break;
    }
    if pieces.len() < 2 {
        return Ok(None);
    }
    let net = Arc::new(net).with_smooth_periods();
    // a ring whose ends meet within a length, as its pieces do
    let meets = |a| net.cut_gap(a).is_some_and(|gap| gap <= within);
    if !rings(&Surface::Nurbs(Arc::clone(&net)))
        || ![ParamAxis::U, ParamAxis::V].map(meets).iter().all(|m| *m)
    {
        return Ok(None);
    }
    let put = || {
        let one = OneNet::on(body, &net, reach.faces.iter().copied())?;
        let mut draft = body.edit();
        one.put(&mut draft)?;
        Some(draft.finish(cx.doc).ok()?.0)
    };
    Ok(put().map(|body| Whole {
        body,
        net: Surface::Nurbs(Arc::clone(&net)),
        pieces,
    }))
}

/// Where a closing groove is cut in a ring whose faces run on smoothly into one another, one of
/// them at least on a net and not all on one surface ([`whole`] is asked first): the groove's first
/// tip. `None` for any other edges.
///
/// The ring is told by its faces together, not by any one of them, which may close one way or not
/// at all: all that the first asked edge's faces run on into smoothly, whatever else bounds them,
/// have a handle ([`handled`]), as a ring has and a ball does not. The same faces are found from
/// every asked edge.
///
/// # Errors
///
/// The budget's or a stop's, from the reading of an edge.
// perf: a look at each face's kind; where one is a net, the edges of the host's faces are read for
// a crease each
pub(super) fn parted(
    body: &Brep,
    edges: &[EdgeId],
    cx: &Cx<'_>,
) -> Result<Option<VertexId>, InsertError> {
    let on = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let net = |f: FaceId| matches!(on(f), Some(Surface::Nurbs(_)));
    let Some(&first) = edges.first() else {
        return Ok(None);
    };
    if !body.faces().any(|f| net(f.id())) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    for seed in faces_of(body, first) {
        let mut reach = Reach::new(body);
        reach.take(seed, &mut budget, cx)?;
        while let Some(e) = reach.todo.pop() {
            let next = reach.across(e);
            if !next.is_empty() && !edges.contains(&e) && smooth(body, e, &mut budget, cx)? {
                for f in next {
                    reach.take(f, &mut budget, cx)?;
                }
            }
        }
        let faces = &reach.faces;
        if !faces.iter().any(|&f| net(f)) || faces.iter().all(|&f| on(f) == on(seed)) {
            continue;
        }
        let groove = groove_on(body, edges, seed, &|f| faces.contains(&f));
        let zone = body.resolution().zone().mm();
        if let Some(g) = groove.filter(|g| handled(&reach) && wall_planes(body, g, zone).is_some())
        {
            return Ok(Some(g.tips[0]));
        }
    }
    Ok(None)
}

/// Whether the faces of `reach` have a handle: Euler's number `V - E + F` of a surface with `g`
/// handles and `b` closed boundary lines is `2 - 2 g - b`, each face counted `2 - loops` (a face
/// with more than one loop is no disc). The lines are counted, not taken to be the groove's one: a
/// ball with a groove and two holes has the number of a ring with a groove, and three lines.
///
/// Told by the corners of the faces, one at each use's start: those met over an edge that two of
/// the faces share are one corner of the whole, so two boundary lines through one vertex stay two
/// corners. An edge collapsed to a point is a corner. `false` where three of the faces' uses are on
/// one edge, which is no surface.
fn handled(reach: &Reach<'_>) -> bool {
    // each edge's uses there: the corners at its start and at its end
    let mut uses: BTreeMap<EdgeId, Vec<[usize; 2]>> = BTreeMap::new();
    let (mut corners, mut loops, mut faces) = (0, 0, 0);
    for f in reach.faces.iter().filter_map(|&f| reach.body.face(f)) {
        faces += 1;
        for l in f.loops() {
            loops += 1;
            for (i, u) in l.uses().enumerate() {
                let next = if i + 1 == l.len() { 0 } else { i + 1 };
                let (from, to) = (corners + i, corners + next);
                uses.entry(u.edge().id())
                    .or_default()
                    .push(match u.sense() {
                        Sense::Forward => [from, to],
                        Sense::Reversed => [to, from],
                    });
            }
            corners += l.len();
        }
    }
    let mut met: Sets<usize> = (0..corners).collect();
    let (mut lines, mut open) = (0, Vec::new());
    for (&e, at) in &uses {
        let shape = reach.body.edge(e).map(scx_brep::Edge::shape);
        if matches!(shape, Some(EdgeShape::Collapsed)) {
            for &[a, b] in at {
                met.join(a, b);
            }
            continue;
        }
        lines += 1;
        match at.as_slice() {
            [one] => open.push(*one),
            [[a, b], [c, d]] => {
                met.join(*a, *c);
                met.join(*b, *d);
            }
            _ => return false,
        }
    }
    let count = |met: &Sets<usize>, of: &mut dyn Iterator<Item = usize>| {
        of.map(|c| met.root(c)).collect::<BTreeSet<_>>().len()
    };
    let points = count(&met, &mut (0..corners));
    // (a corner on the boundary has one boundary edge in and one out, so they close up in lines)
    for &[a, b] in &open {
        met.join(a, b);
    }
    let bounds = count(&met, &mut open.iter().map(|&[a, _]| a));
    points + 2 * faces + bounds < lines + loops + 2
}

/// Whether the faces across `e` are not shown to make a crease there.
fn smooth(body: &Brep, e: EdgeId, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, InsertError> {
    let within = JoinTolerances {
        gap: body.resolution().zone(),
        angle: TANGENT,
        // no bound on the curvature is asked
        curvature: 1.0 / body.resolution().zone().mm(),
    };
    match join(body, e, &within, budget, cx.stop) {
        Ok(j) => Ok(!j.crease(TANGENT)),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        // (an edge that is not read is no proof of a crease)
        Err(_) => Ok(true),
    }
}

/// The net `a` and `b` are the two pieces of; `None` where neither runs on from the other.
fn run_on(a: &NurbsSurface<3>, b: &NurbsSurface<3>, within: f64) -> Option<NurbsSurface<3>> {
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        a.run_on(b, axis, within)
            .or_else(|| b.run_on(a, axis, within))
    })
}

impl Whole {
    /// `blended`, made on the whole ring, with each face on it back on the piece whose domain holds
    /// it, where the two are one over the whole face ([`OneNet::on`]). One that is not, as one that
    /// runs over more than one piece, stays on the whole net, which its curves were made on. Ids,
    /// edges and warnings are as they were.
    pub(super) fn back(self, mut blended: Blended, cx: &Cx<'_>) -> Blended {
        let on_piece = |f: scx_brep::Face<'_>| {
            let over = f.uv_box().filter(|_| *f.surface() == self.net)?;
            let holds = |n: &NurbsSurface<3>| {
                // (a piece that repeats one way has the face wherever it runs that way)
                let (d, a, b) = (n.domain(), over.min(), over.max());
                let (lo, hi) = (d.min(), d.max());
                // (the join moves a piece's parameters by the rounding it allows between two)
                let within = |lo: f64, hi: f64, a: f64, b: f64| {
                    let hair = EFF_ZERO * lo.abs().max(hi.abs());
                    lo - hair <= a && b <= hi + hair
                };
                (n.period(ParamAxis::U).is_some() || within(lo.x, hi.x, a.x, b.x))
                    && (n.period(ParamAxis::V).is_some() || within(lo.y, hi.y, a.y, b.y))
            };
            // the piece as it is, or saying that it repeats where the face now runs past its cut
            let piece = self.pieces.iter().find(|n| holds(n)).cloned().or_else(|| {
                let round = |n: &Arc<NurbsSurface<3>>| Arc::clone(n).with_smooth_periods();
                self.pieces.iter().map(round).find(|n| holds(n))
            })?;
            OneNet::on(&blended.done.body, &piece, [f.id()])
        };
        let swaps: Vec<_> = blended.done.body.faces().filter_map(on_piece).collect();
        let mut draft = blended.done.body.edit();
        for on in swaps {
            // (a face that does not go back is on the whole net)
            let _put = on.put(&mut draft).is_some();
        }
        // (a body whose faces do not go back is still the chamfer, on the whole net)
        let Ok((body, changes)) = draft.finish_sides_carried(cx.doc, &[&blended.done.body]) else {
            return blended;
        };
        let warnings = core::mem::take(&mut blended.done.report.warnings);
        let report = Report::new(warnings, Vec::new(), Vec::new(), 0);
        blended.done = blended.done.then(Done::new(body, changes, report));
        blended
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made;

    use super::*;

    fn frame(o: [f64; 3], z: Vec3) -> Frame {
        Frame::new(Point3::new(o[0], o[1], o[2]), z, Vec3::X).unwrap()
    }

    /// `body` with bores of radius `r` down z through these places of the plane `z = 0`.
    fn bored(body: Brep, at: &[[f64; 2]], r: f64) -> Brep {
        let (doc, mm) = (Document::default(), Length::from_mm);
        at.iter().fold(body, |body, &[x, y]| {
            let f = frame([x, y, 0.0], Vec3::Z);
            let bore = made::cylinder(&f, mm(r), mm(50.0), &doc).unwrap().body;
            let op = scx_boolean::BooleanOp::Subtract;
            scx_boolean::boolean(&body, &bore, op, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
    }

    /// Whether the faces of `body` on its sphere or torus have a handle, whole and cut by the
    /// plane `y = 0` in more faces.
    fn handle(body: &Brep) -> [bool; 2] {
        let doc = Document::default();
        let on = |b: &Brep| -> Vec<FaceId> {
            let round = |s: &Surface| matches!(s, Surface::Sphere(_) | Surface::Torus(_));
            (b.faces())
                .filter(|f| round(f.surface()))
                .map(scx_brep::Face::id)
                .collect()
        };
        let plane = Surface::Plane(scx_surface::Plane::new(frame([0.0; 3], Vec3::Y)));
        let tool = scx_boolean::Tool::Surface(&plane);
        let mut plain = PlainCx::new();
        let cut = scx_boolean::split_faces(body, &on(body), &[tool], &mut plain.cx(&doc))
            .unwrap()
            .body;
        assert!(on(&cut).len() > on(body).len());
        [body, &cut].map(|b| {
            let (mut reach, mut budget) = (Reach::new(b), Budget::unlimited());
            for f in on(b) {
                reach
                    .take(f, &mut budget, &PlainCx::new().cx(&doc))
                    .unwrap();
            }
            handled(&reach)
        })
    }

    /// A ball has no handle however many holes are in it, and a ring has one, in one face or cut
    /// in more: with three holes the ball's Euler number is that of a ring with one.
    #[test]
    fn a_handle_is_told_with_any_number_of_holes() {
        let (doc, mm) = (Document::default(), Length::from_mm);
        let at = frame([0.0; 3], Vec3::Z);
        let ball = made::sphere(&at, mm(10.0), &doc).unwrap().body;
        let ring = made::torus(&at, mm(20.0), mm(8.0), &doc).unwrap().body;
        for n in 0..=3 {
            let on_ball = &[[5.0, 0.0], [-3.0, 4.0], [-3.0, -4.0]][..n];
            let on_ring = &[[20.0, 0.0], [-12.0, 16.0], [-12.0, -16.0]][..n];
            assert_eq!(
                handle(&bored(ball.clone(), on_ball, 1.5)),
                [false; 2],
                "{n}"
            );
            assert_eq!(handle(&bored(ring.clone(), on_ring, 1.5)), [true; 2], "{n}");
        }
    }

    /// Two holes whose rims meet in one point are two holes.
    #[test]
    fn a_vertex_two_holes_share_is_a_corner_of_each() {
        let (doc, mm) = (Document::default(), Length::from_mm);
        let block = |o: [f64; 3]| {
            made::block(&frame(o, Vec3::Z), [mm(3.0), mm(3.0), mm(50.0)], &doc)
                .unwrap()
                .body
        };
        let sub = |a: &Brep, b: &Brep| {
            let op = scx_boolean::BooleanOp::Subtract;
            scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        };
        let at = frame([0.0; 3], Vec3::Z);
        let ball = made::sphere(&at, mm(10.0), &doc).unwrap().body;
        let one = sub(&ball, &block([1.0, 1.0, 0.0])).unwrap().body;
        let two = sub(&one, &block([-2.0, -2.0, 0.0])).unwrap().body;
        assert_eq!(handle(&two), [false; 2]);
    }
}
