// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one straight edge that end on different walls with nothing of the edge between
//! them (row PF14060): two bores into one slot, two bores that meet, a bore beside a slot.
//!
//! [`super::parted_picks`] pairs two ends on one wall. Here each piece ends on a wall of its own, and an
//! ordinary blend stops each there; what stands lower down between the openings, under a slot's floor or in
//! the corner two bores leave, keeps its edge, which nobody could pick. The blend of the two is that of the
//! whole edge with the openings cut after it, so where that would take material between them
//! ([`Lens::any_in`]) the round openings are filled ([`super::round_over_opening`]), and what is then left
//! between the picks is a slot's ([`super::slot`]) or nothing.
//!
//! Chosen from the geometry, before an end on a slot's far wall is taken for one over a ledge. Not filled
//! are openings whose round wall goes on into the other pick's, a slot's round end and its side ([`runs_on`]),
//! those on spline walls that are not proved to keep their edges on a cylinder
//! ([`crate::flat::ends_on_openings`]) and those that come out at a slot with an outside corner
//! ([`mouth_folds`]), a bevelled one: there the ordinary blend answers.
//!
//! Whoever answers, nothing of what the whole edge's blend takes may be seen left between any two such picks
//! ([`Pairs::held`]); where something is, the blend is refused by name. Two picks on one spline wall, which
//! [`super::parted_picks`] doesn't read, are held against it too.
//!
//! Read at a convex edge between two flat faces, and for a round of a given radius at one between cylinders
//! along it ([`Lens::of`]). Beside other faces the picks are taken as one blend, and where the openings are
//! not filled the blend is refused.

use super::lens::{Lens, Pick, bend_of};
use super::lone_piece::Forms;
use super::{FIND, Meter, Quadric, end_onward, faces_at, faces_of, one_size};
use crate::insert::{Blended, InsertError};
use crate::{Bend, BlendAsk, BlendOptions};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Vertex};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use std::collections::BTreeSet;

/// An end of a picked straight edge.
struct Tip {
    edge: EdgeId,
    faces: [FaceId; 2],
    /// What the two faces are.
    forms: [Quadric; 2],
    /// Their normals out of the part at the end, where both are read.
    out: Option<[Vec3; 2]>,
    /// The faces it ends on.
    walls: Vec<FaceId>,
    /// The axis and radius of the one wall it ends on, where that is a round opening's.
    round: Option<(Point3, Vec3, f64)>,
    at: Point3,
    onward: Vec3,
}

/// What the blend of the whole edge takes between two picks.
struct Between {
    /// The pick and the round wall it ends on, for [`super::round_over_opening`].
    at: (EdgeId, FaceId),
    /// Whether the round openings are ones that route fills; `None` where the two are on one wall.
    fills: Option<bool>,
    /// What it takes, where the edge's two faces are ones [`Lens::of`] reads.
    lens: Option<Lens>,
}

/// The pairs of picks a call has ([`between`]).
#[derive(Default)]
pub(crate) struct Pairs(Vec<Between>);

/// Each two picks of `asks` that are pieces of one straight convex edge between the same two surfaces, one
/// ending on a round opening's wall, with no edge on their line between them: those on walls of their own,
/// where the blend of the whole edge takes material there, and those on one spline wall, which
/// [`super::parted_picks`] doesn't read. In the order of the edges, whatever the order of the picks.
///
/// # Errors
///
/// A spent budget or a stop, and a step's defect.
pub(crate) fn between(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    forms: &mut Forms,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Pairs, InsertError> {
    let picks: usize = asks.iter().map(|a| a.edges.len()).sum();
    if picks < 2 {
        return Ok(Pairs::default());
    }
    let Some((size, section, reach)) = one_size(asks, opts) else {
        return Ok(Pairs::default());
    };
    let tips = tips(body, asks, forms, m, cx)?;
    let mut found: Vec<((EdgeId, EdgeId), Between)> = Vec::new();
    for a in &tips {
        let (Some(axis), [wall]) = (a.round, &a.walls[..]) else {
            continue;
        };
        m.pay(tips.len() as u64, cx)?;
        for b in &tips {
            let one = b.walls.contains(wall);
            // one exact wall's two ends are `parted_picks`' own; two round walls are met from either side
            if (one && Quadric::of(body, *wall).is_some())
                || (b.round.is_some() && b.edge < a.edge)
                || !a.goes_on_at(b, axis.2, reach)
                || edge_between(body, a, b.at, axis.2, m, cx)?
                || bend_of(body, a.edge, reach, m, cx)? != Some(Bend::Convex)
            {
                continue;
            }
            let middle = |t: &Tip| {
                let half = super::edge_middle(body, t.edge)?.distance(t.at);
                Some(Pick { edge: t.edge, half })
            };
            let lens = a
                .out
                .zip(middle(a).zip(middle(b)))
                .and_then(|(n, (pa, pb))| {
                    let to = (a.at, a.onward, b.at);
                    Lens::of((n, a.forms), to, [pa, pb], (&size, section, reach))
                });
            let mut fills = None;
            if !one {
                // perf: PF14060: a prism and one Boolean for each such pair
                let takes = match &lens {
                    Some(l) => l.any_in(body, m, cx)?.unwrap_or(true),
                    None => true,
                };
                if !takes {
                    continue;
                }
                fills = Some(
                    !(runs_on(body, a, b, reach, m, cx)?
                        || mouth_folds(body, a, reach, forms, m, cx)?
                        || (b.round.is_some() && mouth_folds(body, b, reach, forms, m, cx)?)),
                );
            }
            let at = (a.edge, *wall);
            found.push(((a.edge, b.edge), Between { at, fills, lens }));
        }
    }
    found.sort_by_key(|f| f.0);
    Ok(Pairs(found.into_iter().map(|f| f.1).collect()))
}

impl Between {
    /// The refusal of a blend that leaves something between the picks.
    const fn refused(&self) -> InsertError {
        InsertError::PastPartedEdge {
            edge: self.at.0,
            wall: self.at.1,
        }
    }
}

impl Pairs {
    /// The pick and wall for [`super::round_over_opening`], where the pairs are one blend whose round
    /// openings that route fills.
    pub(crate) fn fills(&self) -> Option<(EdgeId, FaceId)> {
        let mut apart = self.0.iter().filter(|p| p.fills.is_some()).peekable();
        let first = apart.peek()?.at;
        apart.all(|p| p.fills == Some(true)).then_some(first)
    }

    /// `made`, held against what the whole edge's blend takes between each two picks ([`Lens::left_in`]), its
    /// work counted in the report. Where that is not read, a blend on the openings `filled` passes, and
    /// another is taken to leave something between two walls. The work of a blend refused is noted as lost, by what
    /// the scratch was charged `since`.
    ///
    /// # Errors
    ///
    /// [`InsertError::PastPartedEdge`], a spent budget or a stop, and a step's defect.
    pub(crate) fn held(
        &self,
        filled: bool,
        body: &Brep,
        mut made: Blended,
        since: u64,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        let Some(first) = self.0.first() else {
            return Ok(made);
        };
        let mut m = Meter::new(cx, made.done.report.work, false, Some(first.at.1))?;
        for pair in &self.0 {
            // perf: PF14060: a prism and one Boolean on the result for each pair
            let left = match &pair.lens {
                Some(lens) => lens
                    .left_in(body, &made.done.body, &mut m, cx)?
                    .unwrap_or(true),
                None => !filled && pair.fills.is_some(),
            };
            if left {
                crate::insert::note_lost(m.used(), since, cx);
                return Err(pair.refused());
            }
        }
        made.done.report.work = m.used();
        Ok(made)
    }
}

/// What `f` is ([`Forms::quadric`]), on the meter.
fn form(
    body: &Brep,
    f: FaceId,
    forms: &mut Forms,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Quadric>, InsertError> {
    m.pay(1, cx)?;
    let before = m.budget.used();
    let read = forms.quadric(body, f, &mut m.budget, cx);
    cx.scratch
        .note_charged(m.budget.used().saturating_sub(before));
    read
}

/// The normal of `f` out of the part at `at`, a spline face's read on the form it is proved to be.
fn outward(
    body: &Brep,
    f: FaceId,
    at: Point3,
    forms: &mut Forms,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    let before = m.budget.used();
    let net = forms.net(body, f, &mut m.budget, cx);
    cx.scratch
        .note_charged(m.budget.used().saturating_sub(before));
    Ok(match net? {
        Some(s) => crate::cliff::outward_on(body, f, &s, at),
        None => crate::cliff::outward_at(body, f, at),
    })
}

/// The ends of the straight picked edges between two faces that are planes, cylinders or cones; none where no
/// pick ends on a round opening's wall.
fn tips(
    body: &Brep,
    asks: &[BlendAsk],
    forms: &mut Forms,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<Tip>, InsertError> {
    let mut out: Vec<Tip> = Vec::new();
    // perf: PF14060: on two or more picked edges, the faces at their ends and what those are
    for e in asks.iter().flat_map(|a| a.edges.iter().copied()) {
        m.pay(1, cx)?;
        let (Some(edge), [s0, s1]) = (body.edge(e), &faces_of(body, e)[..]) else {
            continue;
        };
        let (Some(q0), Some(q1)) = (
            form(body, *s0, forms, m, cx)?,
            form(body, *s1, forms, m, cx)?,
        ) else {
            continue;
        };
        let line = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        // two planes meet in a line, whatever curve it is written as
        let flat = |q: &Quadric| matches!(q, Quadric::Plane { .. });
        if !(line || (flat(&q0) && flat(&q1))) {
            continue;
        }
        for v in edge.ends() {
            let mut walls = faces_at(body, v);
            m.pay(walls.len() as u64, cx)?;
            walls.retain(|f| f != s0 && f != s1);
            let Some((at, onward, _)) = end_onward(body, e, v) else {
                continue;
            };
            let mut round = None;
            if let [wall] = walls[..]
                && let Some(Quadric::Cone {
                    origin,
                    axis,
                    radius,
                    tan: 0.0,
                }) = form(body, wall, forms, m, cx)?
            {
                // the wall of an opening, not of a post: its axis lies ahead
                let to = origin - at;
                let ahead = (to - axis * to.dot(axis)).dot(onward);
                round = (ahead > 0.0).then_some((origin, axis, radius));
            }
            if !walls.is_empty() {
                let n0 = outward(body, *s0, at, forms, m, cx)?;
                let n1 = outward(body, *s1, at, forms, m, cx)?;
                out.push(Tip {
                    edge: e,
                    faces: [*s0, *s1],
                    out: n0.zip(n1).map(|(n0, n1)| [n0, n1]),
                    forms: [q0, q1],
                    walls,
                    round,
                    at,
                    onward,
                });
            }
        }
    }
    if out.iter().all(|t| t.round.is_none()) {
        out.clear();
    }
    Ok(out)
}

/// Whether the wall at `a` goes on into one at `b` without an edge that turns: the two picks then end on one
/// opening, a slot's round end and its side, and each blend ends where that does.
fn runs_on(
    body: &Brep,
    a: &Tip,
    b: &Tip,
    reach: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let mut seen: BTreeSet<FaceId> = a.faces.into_iter().chain(b.faces).collect();
    let mut open = a.walls.clone();
    seen.extend(&a.walls);
    while let Some(f) = open.pop() {
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::loops) {
            for u in u.uses() {
                m.pay(1, cx)?;
                let e = u.edge().id();
                for g in faces_of(body, e) {
                    if seen.contains(&g) || bend_of(body, e, reach, m, cx)?.is_some() {
                        continue;
                    }
                    if b.walls.contains(&g) {
                        return Ok(true);
                    }
                    seen.insert(g);
                    open.push(g);
                }
            }
        }
    }
    Ok(false)
}

/// Whether the faces that the round opening at `a` comes out through, besides the edge's two, meet each other
/// both at inside corners and otherwise: a slot's walls and floor under a bevel. What the part was there is
/// then behind neither all of them nor any one.
fn mouth_folds(
    body: &Brep,
    a: &Tip,
    reach: f64,
    forms: &mut Forms,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let edges = |f: FaceId| {
        let uses = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
        uses.flat_map(scx_brep::Loop::uses).map(|u| u.edge().id())
    };
    let mut lids = BTreeSet::new();
    for e in a.walls.iter().flat_map(|w| edges(*w)) {
        m.pay(1, cx)?;
        lids.extend(faces_of(body, e));
    }
    lids.retain(|f| !a.faces.contains(f) && !a.walls.contains(f));
    // other pieces of the edge's own two surfaces bound the filling as those do
    let (near, size) = a
        .round
        .map_or((FIND, reach), |r| (FIND * r.2, 2.0 * r.2 + reach));
    let mut own = Vec::new();
    for &f in &lids {
        if let Some(q) = form(body, f, forms, m, cx)?
            && a.forms.iter().any(|o| o.same(&q, near, size))
        {
            own.push(f);
        }
    }
    lids.retain(|f| !own.contains(f));
    let (mut inside, mut other) = (false, false);
    let mut seen = BTreeSet::new();
    for &f in &lids {
        for e in edges(f) {
            m.pay(1, cx)?;
            let met = faces_of(body, e);
            if !met.iter().all(|g| lids.contains(g)) || met.len() < 2 || !seen.insert(e) {
                continue;
            }
            match bend_of(body, e, reach, m, cx)? {
                Some(Bend::Concave) => inside = true,
                _ => other = true,
            }
        }
    }
    Ok(inside && other)
}

/// Whether an edge of `body` lies on the line from `a`'s end to `to`, between the two.
fn edge_between(
    body: &Brep,
    a: &Tip,
    to: Point3,
    radius: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let near = FIND * radius;
    let gap = (to - a.at).dot(a.onward);
    let on = |p: Point3| {
        let along = (p - a.at).dot(a.onward);
        (-near..=gap + near).contains(&along) && (p - a.at).cross(a.onward).length() <= near
    };
    for e in body.edges() {
        m.pay(1, cx)?;
        let ends = e.ends().into_iter();
        if ends
            .filter_map(|v| body.vertex(v).map(Vertex::point))
            .all(on)
            && super::edge_middle(body, e.id()).is_some_and(on)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Tip {
    /// Whether `b` is the facing end of another piece of the same straight edge, between the same two
    /// surfaces, whatever wall it ends on. How near is by this end's opening, of `radius`, as
    /// [`Parted::faces_across`].
    fn goes_on_at(&self, b: &Self, radius: f64, reach: f64) -> bool {
        let near = FIND * radius;
        let gap = b.at - self.at;
        let size = gap.length() + 2.0 * radius + reach;
        let ([f0, f1], [g0, g1]) = (self.forms, b.forms);
        let same = |f: Quadric, g: Quadric| f.same(&g, near, size);
        self.edge != b.edge
            && gap.dot(self.onward) > 0.0
            && gap.cross(self.onward).length() <= near
            && self.onward.dot(b.onward) < 0.0
            && self.onward.cross(b.onward).length() <= FIND
            && ((same(f0, g0) && same(f1, g1)) || (same(f0, g1) && same(f1, g0)))
    }
}
