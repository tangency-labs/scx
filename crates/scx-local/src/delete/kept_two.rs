// Written for solidcorex. Apache-2.0.
//! Three runs closing at one point `T` with two junctions kept (row `PF11985`): one corner of a
//! bolt's head chamfered by a cone. The cone's circle on the top touches each side in one point,
//! where the next corner's chamfer starts, so the junctions there have two edges off the gap; the
//! third one's is the upright edge between the two sides.
//!
//! The spoke runs on to `T` on the third face, the flat top, which every run's surface holds, and
//! each kept junction takes a new edge to `T` on the section of its own two runs' surfaces: the
//! kept corner ([`super::kept_corner`]) at both. The top so gets its corner back whether or not the
//! other corners stay chamfered.

use super::{
    Candidate, Curve, Cut, EdgeId, LocalDefect, LocalError, NewEdge, Placed, Point3, Run, Work,
    extend, kept_edge, nth,
};
use std::collections::BTreeMap;

/// The closure of `runs` on their one spoke, at the junction of the run `spoke_at` names; `None`
/// where no such `T` or no arc to it is found.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    spoke_at: &[usize],
    corners: &[Point3; 8],
    prior: &dyn Placed,
) -> Result<Option<Candidate>, LocalError> {
    let (&[at], [spoke]) = (spoke_at, spokes) else {
        return Err(LocalDefect::Boundary.into());
    };
    let [q, far] = [(at + 1) % 3, (at + 2) % 3];
    let keep = nth(runs, at)?.junction;
    let jn = work.body.vertex(keep).ok_or(LocalDefect::Boundary)?.point();
    let across = work.surface_of(nth(runs, far)?.face)?.clone();
    let Some(t) = work.hit(&spoke.1, &across, jn, corners)? else {
        return Ok(None);
    };
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, t)?.1 > work.tol {
            return Ok(None);
        }
    }
    // The run between the kept junctions takes the edge from the first to `T`, then the other
    // one's back from it, so they are in that order.
    let mut edges = Vec::with_capacity(2);
    for i in [q, far] {
        let (ra, rb) = (nth(runs, i)?, nth(runs, (i + 1) % 3)?);
        let Some((curve, ivl)) = kept_edge(work, ra, rb, t, corners)? else {
            return Ok(None);
        };
        let last = ra
            .bounds
            .len()
            .checked_sub(1)
            .ok_or(LocalDefect::Boundary)?;
        edges.push(NewEdge {
            curve,
            cuts: vec![Cut {
                ivl,
                ends: [ra.junction, keep],
                at: [0, last],
            }],
            runs: [(i + 1) % 3, i],
        });
    }
    let moved = BTreeMap::from([(keep, t)]);
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    Ok(Some(Candidate {
        survivor: BTreeMap::from([(keep, keep)]),
        places: moved,
        spokes,
        edges,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::indexing_slicing,
        clippy::disallowed_methods
    )]

    use std::collections::BTreeMap;
    use std::f64::consts::PI;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document, FaceId, VertexId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    use scx_surface::Surface;

    use super::super::slide::tests::{Step, with_errors};
    use super::super::{Plan, placed};
    use crate::error::LocalError;
    use crate::places::{Over, Placed};

    /// A head of `n` sides, a cone cut into its top from the circle that touches them, and every
    /// other corner's chamfer.
    fn head(n: usize) -> (Brep, Vec<FaceId>) {
        let (doc, mut cx) = (Document::default(), PlainCx::new());
        let (r, h, half) = (13.0, 9.5, PI / n as f64);
        let outline = |pts: Vec<Point2>| {
            let k = pts.len();
            let sides = (0..k)
                .map(|i| Segment::line(pts[i], pts[(i + 1) % k]))
                .collect();
            Region::new(sides, vec![], doc.resolution()).unwrap()
        };
        let at = |i: usize| {
            let a = 2.0 * half * i as f64;
            Point2::new(r * a.cos(), r * a.sin())
        };
        let span = scx_make::Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(h),
        };
        let base = outline((0..n).map(at).collect());
        let bar = scx_make::prism(&[base], &Frame::WORLD, span, &mut cx.cx(&doc)).unwrap();
        let (side, out) = (r * half.cos(), 1.02 * r);
        let turned = outline(
            [
                [0.0, -1.0],
                [out, -1.0],
                [out, h - 0.3 * (out - side)],
                [side, h],
                [0.0, h],
            ]
            .map(|[x, z]| Point2::new(x, z))
            .to_vec(),
        );
        // Heights along the outline's second axis.
        let up = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        let turn = scx_make::Turn::Full;
        let cone = scx_make::revolve(&turned, &up, turn, &mut cx.cx(&doc)).unwrap();
        let op = BooleanOp::Intersect;
        let body = boolean(&bar.body, &cone.body, op, &mut cx.cx(&doc))
            .unwrap()
            .body;
        // The seam stands in corner 0, which stays.
        let odd = |f: &scx_brep::Face<'_>| {
            f.uses().any(|u| {
                let p = u.start().point();
                let k = (p.y.atan2(p.x) / (2.0 * half)).rem_euclid(n as f64);
                p.x.hypot(p.y) > r - 1e-3 && k.round() as usize % 2 == 1
            })
        };
        let gone = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)) && odd(f))
            .map(scx_brep::Face::id)
            .collect();
        (body, gone)
    }

    /// Every other corner of a head of 24 sides: the edges and fins round each kept junction are
    /// paid for one by one, and a stop at any of them, the last corner's too, ends the deletion there.
    #[test]
    fn a_stop_at_any_corner_ends_the_deletion() {
        let doc = Document::default();
        let (body, gone) = head(24);
        assert_eq!(gone.len(), 12);
        let run = |at: Option<u64>| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut budget = Budget::unlimited();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                cx.metered(&mut budget, |cx| crate::delete_faces(&body, &gone, cx))
            });
            (out.map(|_| ()), budget.used())
        };
        let (out, total) = run(None);
        out.unwrap();
        let mut heard = Vec::new();
        for k in 0..total {
            match run(Some(k)) {
                (Ok(()), _) => {}
                (Err(LocalError::Stopped), used) => heard.push((k, used - k)),
                (e, _) => assert!(e.is_ok(), "{k}: {e:?}"),
            }
        }
        // Two kept junctions a corner, four edges at each and two fins an edge; and its spoke.
        assert_eq!(heard.len(), 12 * (2 * 4 * 3 + 1), "of {total}: {heard:?}");
        // Nothing is charged past the stop, however late.
        assert!(heard.iter().all(|h| h.1 == heard[0].1), "{heard:?}");
    }

    /// A place looked up in a plan is the one in its whole list, and one moved now goes before it.
    #[test]
    fn a_place_looked_up_is_the_lists() {
        let v = VertexId::from_raw;
        let p = |x: f64| Point3::new(x, 0.0, 0.0);
        // 1 goes into 2; 3 into 4, which stays where it is; 5 into 6, both given a place.
        let plan = Plan {
            merges: BTreeMap::from([(v(1), v(2)), (v(3), v(4)), (v(5), v(6))]),
            points: BTreeMap::from([
                (v(2), p(2.0)),
                (v(5), p(5.0)),
                (v(6), p(6.0)),
                (v(7), p(7.0)),
            ]),
            ..Plan::default()
        };
        let list = placed(&plan);
        let now = BTreeMap::from([(v(4), p(-4.0)), (v(7), p(-7.0))]);
        for k in 0..9 {
            let was = list.get(&v(k)).copied();
            assert_eq!(plan.place(v(k)), was, "{k}");
            let over = Over(&now, &plan).place(v(k));
            assert_eq!(over, now.get(&v(k)).copied().or(was), "{k}");
        }
        assert_eq!(plan.place(v(5)), Some(p(6.0)));
    }
}
