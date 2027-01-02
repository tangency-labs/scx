// Written for solidcorex. Apache-2.0.
//! A blend by the rule before the styles ([`crate::EndStyle::AsBefore`]) that is capped square to its edge at the
//! bend of an end wall (#3610).
//!
//! The wall leans out from the edge's end and, above a bend, leans out further. Where its lower part is lower than
//! the blend, [`crate::narrow_end`] caps the blend at the bend, square to the edge (its rule 2). That is neither the
//! lower part's plane, on which [`crate::EndStyle::Square`] stops, nor the wall, up which
//! [`crate::EndStyle::RunOn`] goes, and nothing says so. So from the cap on the blend is taken on up the wall, to
//! where a run-on ends ([`Rise::begun_at_cap`]). Every other end of the blend is left alone.
//!
//! **Only at such a cap.** Where the end may have one is read from its corner ([`bends`]), and the cap is then
//! looked for in the finished blend ([`capped`]). An end of the rule before on the first wall's plane, or one that
//! went up the wall already, is as it was. So is one whose wall bends along the edge (a step, row `PF8133`).

use std::collections::BTreeSet;

use super::super::end_reads::three_edges;
use super::{ALONG, CreaseError, Lie, Rise, Run, Top, piece, unit};
use crate::{Blended, InsertError};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, Face, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A bend of an end wall on a face beside the edge, and the edge's direction out past its end, a unit.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bend {
    at: Point3,
    out: Vec3,
    /// The lower part of the wall, which ends there.
    pub(crate) wall: FaceId,
}

/// The edges at the vertex `v` with their faces, where the edges are three. Not paid: four edges at most are read.
fn corner(body: &Brep, v: VertexId) -> Option<Vec<(EdgeId, Vec<FaceId>)>> {
    let three = three_edges(body, v, &mut |_| Ok(())).ok()??;
    let faces = |e| Some((e, body.edge(e)?.fins().map(|f| f.face).collect()));
    three.into_iter().map(faces).collect()
}

/// Where the face `edge` ends on at `v` goes on past `v` along a face beside the edge, as a wall that leans out
/// does, and comes to an end before a face that may stand across the edge. None at every other end, nor at an edge that a
/// blend fills.
// perf: #3610: three edges at each of up to three corners, and the normals of plane faces
pub(crate) fn bends(body: &Brep, edge: EdgeId, v: VertexId, tol: f64) -> Vec<Bend> {
    let read = || {
        let (at, here) = (body.vertex(v)?.point(), corner(body, v)?);
        let out = -unit(crate::runout::leaving(body, edge, v)?)?;
        let own = &here.iter().find(|(e, _)| *e == edge)?.1;
        let past = |(e, sides): &(EdgeId, Vec<FaceId>)| {
            let wall = *sides.iter().find(|f| !own.contains(f))?;
            let far = (body.edge(*e)?.ends()).into_iter().find(|w| *w != v)?;
            let to = body.vertex(far)?.point();
            if *e == edge || !sides.iter().any(|f| own.contains(f)) || (to - at).dot(out) <= tol {
                return None;
            }
            // the edge is convex where a face beside it lies behind the other
            let convex = (own.iter().filter(|f| !sides.contains(f)))
                .all(|f| crate::runout::outward(body, *f).is_none_or(|n| (to - at).dot(n) < 0.0));
            if !convex {
                return None;
            }
            let across =
                |f: &FaceId| crate::runout::outward(body, *f).is_none_or(|n| n.dot(out) > ALONG);
            let there = corner(body, far)?;
            let mut beyond = (there.iter().flat_map(|(_, f)| f)).filter(|f| !sides.contains(f));
            beyond.any(across).then_some(Bend { at: to, out, wall })
        };
        Some(here.iter().filter_map(past).collect())
    };
    read().unwrap_or_default()
}

/// The first of `bends` at which the blend whose own faces in `made` are `own` is capped: a flat face there, square to
/// the edge, meets one of `own` along an edge. Such a face may reach past the blend's section, where a wall of the part
/// lies in its plane, and may be that wall's own face, grown: what of it is the cap [`Rise::cap_left`] tells. Another blend's cap in
/// the same plane, however near, meets none of them, and one that another blend took away is not there. `pay` is asked
/// before each edge of `own` is read, and for each face met at it.
///
/// # Errors
///
/// `pay`'s.
pub(crate) fn capped<E>(
    bends: &[Bend],
    own: &[FaceId],
    made: &Brep,
    tol: f64,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<Bend>, E> {
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for f in own.iter().filter_map(|f| made.face(*f)) {
        for u in f.uses() {
            pay()?;
            let Some(e) = made.edge(u.record().edge) else {
                continue;
            };
            for fin in e.fins().filter(|o| o.face != f.id()) {
                pay()?;
                beside.insert(fin.face);
            }
        }
    }
    for b in bends {
        let cap = |f: &FaceId| {
            let Some(Surface::Plane(p)) = made.face(*f).map(Face::surface) else {
                return false;
            };
            Vec3::from(p.frame().z()).cross(b.out).length() <= ALONG
                && (p.frame().origin() - b.at).dot(b.out).abs() <= tol
        };
        for f in &beside {
            pay()?;
            if cap(f) {
                return Ok(Some(*b));
            }
        }
    }
    Ok(None)
}

/// Whether a face of `body` lies in the plane through `at` square to `out`, as far as its corners tell: each is within
/// `tol` of it. A face that lies there has them there, a plane or a net. `pay` is asked before each face and corner.
///
/// # Errors
///
/// `pay`'s.
fn any_in_plane<E>(
    body: &Brep,
    (at, out): (Point3, Vec3),
    tol: f64,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    for f in body.faces() {
        pay()?;
        let mut in_it = false;
        for u in f.uses() {
            pay()?;
            in_it = (u.end().point() - at).dot(out).abs() <= tol;
            if !in_it {
                break;
            }
        }
        if in_it {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Rise {
    /// Whether `made`, with this end's pieces joined, still has some of the cap they begin at ([`Self::begun_at_cap`]):
    /// material past it under the blend's own section. A wall of the part in the cap's plane beside the section, or
    /// another blend's cap, is none of it, in one face with the cap or not; nor is what meets the section along a line
    /// or in a point. So it is asked of the material, by the section carried on past the cap, and not of the faces.
    /// What that Boolean only samples is noted on `made`.
    ///
    /// # Errors
    ///
    /// [`InsertError::RunOn`] where that is not told; a spent budget, a stop, a defect.
    // perf: #3610: each face's corners up to the first off the plane; a region and a Boolean only where a face lies in it
    pub(crate) fn cap_left(
        &self,
        body: &Brep,
        made: &mut Blended,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let follow = self.follow.as_ref().ok_or_else(|| self.refused())?;
        let (Some(v), Some(from)) = (body.vertex(self.v), follow.from) else {
            return Err(self.refused());
        };
        let plane = (v.point() + follow.out * from, follow.out);
        // (the cap is found within `tol` of its bend, and its corners within `tol` of it)
        let tol = 2.0 * cx.doc.resolution().approx().mm();
        let stop = cx.stop;
        if !any_in_plane(&made.done.body, plane, tol, || {
            crate::opening::pay(budget, stop)
        })? {
            return Ok(false);
        }
        let all = Run {
            tops: Vec::new(),
            low: false,
        };
        let (section, _) = piece((self, follow), &all, body, budget, cx)?;
        let under = crate::balance::nested(budget, cx, |cx| {
            boolean(&made.done.body, &section, BooleanOp::Intersect, cx)
                .map_err(CreaseError::Boolean)
        })
        .map_err(|e| self.of(e))?;
        made.done.note_all(&under.body);
        let left = any_in_plane(&under.body, plane, tol, || {
            crate::opening::pay(budget, stop)
        })?;
        Ok(left)
    }

    /// This end, its pieces begun at the cap the rule before set at `bend`; `None` where they can't be followed.
    ///
    /// Where the wall above the bend stands out past the lower part's plane its pieces hold all there is past the cap.
    /// Where the lower part's plane is the farther one somewhere past the cap, what the blend has under it is a piece
    /// of its own: a lower part turned across the edge, one in two faces, capped at their line, or an upper part that
    /// turns back in again.
    ///
    /// # Errors
    ///
    /// `pay`'s, which is asked before the tops are read, and for each place they are all held against.
    pub(crate) fn begun_at_cap<E>(
        mut self,
        body: &Brep,
        bend: Bend,
        tol: f64,
        mut pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let feet = self.feet;
        let (Some(v), Some(follow)) = (body.vertex(self.v), self.follow.as_mut()) else {
            return Ok(None);
        };
        let v = v.point();
        pay(follow.runs.len() as u64)?;
        let held = follow
            .runs
            .iter()
            .map(|r| 1 + r.tops.len() as u64)
            .sum::<u64>();
        pay(4 * held)?;
        let from = (bend.at - v).dot(follow.out);
        let (level, out) = (follow.level, follow.out);
        let past = |w: Vec3| level.over(v, w, out) - from;
        // over each side of the section's triangle: where the lower part's plane crosses the cap or a top, and between
        let [p, q] = feet;
        let o = Vec3::new(0.0, 0.0, 0.0);
        let tops: Vec<Top> = (follow.runs.iter().flat_map(|r| &r.tops).copied())
            .filter(|t| t.lie == Lie::Over)
            .collect();
        let mut places = Vec::new();
        for (a, b) in [(o, p), (p, q), (q, o)] {
            let mut at = vec![0.0, 1.0];
            let mut crossed = |height: &dyn Fn(Vec3) -> f64| {
                let (ha, hb) = (height(a), height(b));
                if ha * hb < 0.0 {
                    at.push(ha / (ha - hb));
                }
            };
            crossed(&past);
            for t in &tops {
                crossed(&|w| level.over(v, w, out) - t.over(v, w, out));
            }
            at.sort_by(f64::total_cmp);
            let between = (at.iter().zip(at.iter().skip(1))).map(|(a, b)| a.midpoint(*b));
            places.extend(at.iter().copied().chain(between).map(|t| a + (b - a) * t));
        }
        let above = |w: Vec3| {
            let run = |r: &Run| {
                let tops = r.tops.iter().filter(|t| t.lie == Lie::Over);
                tops.map(|t| t.over(v, w, out))
                    .fold(f64::INFINITY, f64::min)
            };
            follow.runs.iter().map(run).fold(from, f64::max)
        };
        let mut lower = false;
        for w in places {
            pay(held)?;
            lower = level.over(v, w, out) > above(w) + tol;
            if lower {
                break;
            }
        }
        if lower {
            follow.runs.push(Run {
                tops: vec![level],
                low: false,
            });
        }
        follow.from = Some(from);
        Ok(Some(self))
    }
}
