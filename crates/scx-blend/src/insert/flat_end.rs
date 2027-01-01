// Written for solidcorex. Apache-2.0.
//! The searches a blend's flat end makes before it looks at one edge or face (row `PF13504`): the
//! outline of the step face beside it, and the body's faces near it. Both pay for what they read
//! before they read it, what turns out not to count too.

use super::{EdgeId, FaceId, VertexId};
use scx_brep::{Brep, Draft, FaceRecord};
use scx_num::extent3d::Extent3d;

/// The uses of a face's loops with their vertices, `None` for one whose edge is gone, and those
/// that start a walk along the face.
pub(super) struct Outline {
    /// Per loop and use, the use's start and end.
    pub(super) ends: Vec<Vec<Option<[VertexId; 2]>>>,
    /// Each use at the walk's vertex: its loop, its place in it, and whether the walk goes its way.
    pub(super) starts: Vec<(usize, usize, bool)>,
}

/// The outline of `rec` for a walk from its vertex `from`, along none of the edges `aside`. A unit
/// for each loop and each use.
///
/// # Errors
///
/// The one `pay` gives, which ends the reading.
pub(super) fn outline<E>(
    draft: &Draft,
    rec: &FaceRecord,
    from: VertexId,
    aside: [Option<EdgeId>; 2],
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Outline, E> {
    let (mut all, mut starts) = (Vec::new(), Vec::new());
    for (li, l) in rec.loops.iter().enumerate() {
        pay(1)?;
        let mut ends = Vec::new();
        for (k, u) in l.uses.iter().enumerate() {
            pay(1)?;
            let of = draft.edge(u.edge).map(|e| {
                let g = e.geometry();
                [g.start(u.sense), g.end(u.sense)]
            });
            if let Some([a, b]) = of
                && (a == from || b == from)
                && !aside.contains(&Some(u.edge))
            {
                starts.push((li, k, a == from));
            }
            ends.push(of);
        }
        all.push(ends);
    }
    Ok(Outline { ends: all, starts })
}

/// The faces of `body` whose box meets `b`, and those with no box, in id order. A unit for each box
/// and face looked at, those that do not meet `b` too; the boxes themselves are the caller's to pay
/// for ([`Brep::read_boxes_by`]).
///
/// # Errors
///
/// The one `pay` gives, which ends the search.
// perf: the sort is of no more faces than were paid for
pub(super) fn faces_near<E>(
    body: &Brep,
    b: Extent3d,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<FaceId>, E> {
    let mut near = Vec::new();
    body.walk_faces_meeting(b, |n| pay(n as u64), |f| near.push(f.id()))?;
    near.sort_unstable();
    Ok(near)
}

/// The other face of an edge between `host` and one more; `None` for any other edge. Three reads at
/// most, however many faces meet there.
pub(super) fn across(mut fins: impl Iterator<Item = FaceId>, host: FaceId) -> Option<FaceId> {
    match (fins.next(), fins.next(), fins.next()) {
        (Some(a), Some(b), None) if a == host && b != host => Some(b),
        (Some(a), Some(b), None) if b == host && a != host => Some(a),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "a failed fixture fails the test")]

    use super::super::InsertError;
    use super::super::old_ends::paying;
    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made::{self, Span};

    fn prism(pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
        let doc = Document::default();
        let at = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
        let sides = (0..pts.len()).map(|k| Segment::line(at(k), at(k + 1)));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The block of `step_face_in_cap` with a notch from z 7 to 8.5 whose back is a row of `n` steps.
    fn toothed(n: u32) -> Brep {
        let mut p = vec![[14.0, -1.0], [18.0, -1.0], [18.0, 0.2]];
        for k in 0..n {
            let x = 18.0 - 0.8 * f64::from(k) / f64::from(n);
            let half = 0.4 / f64::from(n);
            p.extend([[x - half, 0.2], [x - half, 0.3], [x - 2.0 * half, 0.3]]);
            p.push([x - 2.0 * half, 0.2]);
        }
        p.push([14.0, 0.2]);
        let block = prism(
            &[[0.0, 0.0], [18.0, 0.0], [23.0, 10.0], [0.0, 10.0]],
            [0.0, 10.0],
        );
        let doc = Document::default();
        let mut plain = PlainCx::new();
        boolean(
            &block,
            &prism(&p, [7.0, 8.5]),
            BooleanOp::Subtract,
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body
    }

    /// `read` is given out on `full` units, refused on one fewer, and ends at the stop set before
    /// any of its payments, that one the last.
    fn paid_for<T>(
        full: u64,
        mut read: impl FnMut(&mut dyn FnMut(u64) -> Result<(), InsertError>) -> Result<T, InsertError>,
    ) {
        let mut ask = |limit: u64, stop_at: Option<u64>| {
            let (mut budget, stop, mut asked) = (Budget::new(limit), Stop::new(), 0);
            let done = read(&mut |n| {
                if stop_at == Some(asked) {
                    stop.set();
                }
                asked += 1;
                paying(&mut budget, &stop)(n)
            });
            (done.map(|_| ()), budget.used(), asked)
        };
        let (done, used, times) = ask(full, None);
        assert!(done.is_ok() && used == full, "{done:?}: {used} of {full}");
        let short = ask(full - 1, None).0;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        for k in [0, 1, times / 2, times - 1] {
            let (done, _, asked) = ask(u64::MAX, Some(k));
            assert!(matches!(done, Err(InsertError::Stopped)), "{k}: {done:?}");
            assert_eq!(asked, k + 1);
        }
    }

    /// The reads of both searches beside a chamfer of 2, at a notch of 10, 40 and 160 steps.
    #[test]
    fn the_searches_pay_for_what_they_read() {
        let l = 5.0_f64.sqrt();
        let at = |x: f64, y: f64| Point3::new(x, y, 8.5);
        let cap =
            Extent3d::hull([at(18.0, 0.0), at(16.0, 0.0), at(18.0 + 2.0 / l, 4.0 / l)]).unwrap();
        for (n, found, uses) in [(10, 45, 44), (40, 165, 164), (160, 645, 644)] {
            let b = toothed(n);
            let mut reads = 0;
            let near = faces_near(&b, cap, |n| {
                reads += n;
                Ok::<(), InsertError>(())
            })
            .unwrap();
            // those found, and the nodes and faces passed over on the way to them
            assert!((found as u64..2 * found as u64).contains(&reads), "{reads}");
            let same: Vec<FaceId> = b.faces_meeting(cap).map(scx_brep::Face::id).collect();
            assert_eq!(near, same);
            assert_eq!(near.len(), found, "{n} steps");
            paid_for(reads, |pay| faces_near(&b, cap, pay));

            let ceiling = b.faces().max_by_key(|f| f.uses().count()).unwrap();
            let from = ceiling.uses().next().unwrap().start().id();
            let draft = b.edit();
            let rec = draft.face(ceiling.id()).unwrap().record().clone();
            let read =
                outline(&draft, &rec, from, [None; 2], |_| Ok::<(), InsertError>(())).unwrap();
            assert_eq!(read.ends.iter().flatten().flatten().count(), uses);
            assert_eq!(read.starts.len(), 2);
            paid_for(uses as u64 + 1, |pay| {
                outline(&draft, &rec, from, [None; 2], pay)
            });
        }
    }

    #[test]
    fn an_edge_of_three_faces_has_no_other_face_and_three_are_read() {
        let b = prism(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], [0.0, 1.0]);
        let f: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        assert_eq!(across([f[0], f[1]].into_iter(), f[0]), Some(f[1]));
        assert_eq!(across([f[1], f[0]].into_iter(), f[0]), Some(f[1]));
        assert_eq!(across([f[0], f[0]].into_iter(), f[0]), None);
        assert_eq!(across([f[0]].into_iter(), f[0]), None);
        let mut read = 0;
        let many = f.iter().cycle().take(100).copied().inspect(|_| read += 1);
        assert_eq!(across(many, f[0]), None);
        assert_eq!(read, 3);
    }
}
