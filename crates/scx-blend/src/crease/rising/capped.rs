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

/// Whether a wall that runs along a face from `v` to `far`, and from there to `end`, leans out further past `far`,
/// along the edge's direction `out`. Read by the three corners; where they don't tell, it is taken to.
fn leans_out(body: &Brep, [v, far, end]: [VertexId; 3], out: Vec3) -> bool {
    let place = |w: VertexId| body.vertex(w).map(scx_brep::Vertex::point);
    let (Some(a), Some(b), Some(c)) = (place(v), place(far), place(end)) else {
        return true;
    };
    let (Some(below), Some(above)) = (unit(b - a), unit(c - b)) else {
        return true;
    };
    // square to the lower part, on its outer side
    unit(out - below * out.dot(below)).is_none_or(|m| above.dot(m) > 0.0)
}

/// A bend of an end wall on a face beside the edge, and the edge's direction out past its end, a unit.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bend {
    at: Point3,
    out: Vec3,
    /// A face of the lower part of the wall, which ends there.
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
///
/// A wall that turns back past its lower part has no cap there ([`crate::narrow_end`], rule 3), and none is told: a
/// part of it that stands square to the edge is no cap of the blend's.
///
/// A flat wall ends where the last of its faces in one plane does (#4597): one [`Bend`] there for each of them. A
/// net is not read as a plane here, so there is one at the end of each net in line as well, which is no cap's.
/// `pay` is asked before each edge is read at those further corners.
///
/// # Errors
///
/// `pay`'s.
// perf: #3610: three edges at each of up to three corners, and the normals of plane faces; three more for each face more
pub(crate) fn bends<E>(
    body: &Brep,
    edge: EdgeId,
    v: VertexId,
    tol: f64,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Bend>, E> {
    let read = || {
        let (at, here) = (body.vertex(v)?.point(), corner(body, v)?);
        let out = -unit(crate::runout::leaving(body, edge, v)?)?;
        Some((at, out, here))
    };
    let Some((at, out, here)) = read() else {
        return Ok(Vec::new());
    };
    let Some((_, own)) = here.iter().find(|(e, _)| *e == edge) else {
        return Ok(Vec::new());
    };
    // the wall's edge on a face beside the edge: the wall, that face, and where the wall's edge ends
    let past = |(e, sides): &(EdgeId, Vec<FaceId>)| {
        let wall = *sides.iter().find(|f| !own.contains(f))?;
        let side = *sides.iter().find(|f| own.contains(f))?;
        let far = (body.edge(*e)?.ends()).into_iter().find(|w| *w != v)?;
        let to = body.vertex(far)?.point();
        if *e == edge || (to - at).dot(out) <= tol {
            return None;
        }
        // the edge is convex where a face beside it lies behind the other
        let convex = (own.iter().filter(|f| !sides.contains(f)))
            .all(|f| crate::runout::outward(body, *f).is_none_or(|n| (to - at).dot(n) < 0.0));
        convex.then_some((wall, side, far))
    };
    let mut found = Vec::new();
    for (wall, side, far) in here.iter().filter_map(past) {
        let (mut walls, mut far) = (vec![wall], far);
        let mut last = wall;
        loop {
            let surface = |f: FaceId| body.face(f).map(Face::surface);
            let flat = |f: FaceId| matches!(surface(f), Some(Surface::Plane(_)));
            let net = |f: FaceId| matches!(surface(f), Some(Surface::Nurbs(_)));
            let next = if flat(last) || net(last) {
                crate::narrow_end::straight_on(body, (last, side), far, &mut pay)?
            } else {
                None
            };
            let turns_back =
                next.is_some_and(|o| !o.straight && !leans_out(body, [v, far, o.end], out));
            let on = next.filter(|o| o.straight && o.end != v && (flat(o.face) || net(o.face)));
            let one_plane = on.is_some_and(|o| flat(last) && flat(o.face));
            let across =
                |f: &FaceId| crate::runout::outward(body, *f).is_none_or(|n| n.dot(out) > ALONG);
            if !one_plane
                && !turns_back
                && let (Some(to), Some(there)) = (body.vertex(far), corner(body, far))
            {
                let mut beyond =
                    (there.iter().flat_map(|(_, f)| f)).filter(|f| **f != last && **f != side);
                if beyond.any(across) {
                    let at = to.point();
                    for &wall in &walls {
                        pay(1)?;
                        found.push(Bend { at, out, wall });
                    }
                }
            }
            let Some(on) = on else {
                break;
            };
            walls.push(on.face);
            (last, far) = (on.face, on.end);
        }
    }
    Ok(found)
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::flat::{Halt, pay};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// The one bend of a wall whose lower plane `lines` lines part is found past them all, for each of its faces.
    /// The work grows with the faces, a smaller grant ends it as spent wherever it runs out, and a stop there.
    #[test]
    fn a_bend_is_found_past_every_line_of_the_lower_plane() {
        let doc = Document::default();
        for lines in [0_u32, 1, 8, 32] {
            let n = f64::from(lines) + 1.0;
            let low = (0..=lines + 1).map(|k| f64::from(k) / n);
            let mut ring: Vec<[f64; 2]> = low.map(|t| [8.0 + 0.3 * t, 1.5 * t]).collect();
            ring.extend([[10.3, 6.0], [-8.0, 6.0], [-8.0, 0.0]]);
            let at = |k: usize| {
                let [x, y] = ring[k % ring.len()];
                Point2::new(x, y)
            };
            let outer = (0..ring.len()).map(|k| Segment::line(at(k), at(k + 1)));
            let region = Region::new(outer.collect(), Vec::new(), doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
            let mut own = PlainCx::new();
            let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut own.cx(&doc))
                .unwrap()
                .body;
            let near = |p: Point3, to: [f64; 3]| (p - Point3::from(to)).length() < 1e-9;
            let v = body
                .vertices()
                .find(|v| near(v.point(), [8.0, 0.0, 0.0]))
                .unwrap()
                .id();
            let edge = (body.vertex(v).unwrap().edges())
                .find(|e| {
                    e.ends()
                        .iter()
                        .any(|w| near(body.vertex(*w).unwrap().point(), [-8.0, 0.0, 0.0]))
                })
                .unwrap()
                .id();
            let read = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = bends(&body, edge, v, 1e-5, |n| {
                    crate::trace::sets_the_stop(stop, budget.used());
                    pay(n, &mut budget, stop)
                });
                (got, budget.used())
            };
            let (got, work) = read(u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert!(got.iter().all(|b| near(b.at, [8.3, 1.5, 0.0])), "{got:?}");
            let walls: BTreeSet<FaceId> = got.iter().map(|b| b.wall).collect();
            assert_eq!(
                (walls.len(), got.len()),
                (lines as usize + 1, lines as usize + 1)
            );
            // three edges at the end of each face, and a unit for each bend told
            assert_eq!(work, 4 * (u64::from(lines) + 1));
            assert!(read(work, &Stop::new()).0.is_ok());
            for units in 0..work {
                let (short, _) = read(units, &Stop::new());
                assert!(matches!(short, Err(Halt::Exhausted(_))), "{units}");
                let (got, used) = crate::trace::stops_after(units, |stop| read(u64::MAX, stop));
                assert!(matches!(got, Err(Halt::Stopped)), "{units}");
                assert_eq!(used, units);
            }
        }
    }
}
