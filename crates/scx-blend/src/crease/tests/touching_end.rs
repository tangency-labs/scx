// Written for solidcorex. Apache-2.0.
//! The two guards on a turned round's end plane that touches its edge (row `PF11417`, t2 1373J): which face
//! the end is read on, and what the look at the faces beside it costs.

#![allow(clippy::panic, clippy::indexing_slicing)]

use scx_brep::{Split, Touch};
use scx_num::budget::Budget;

use super::*;
use crate::crease::past_touch::Reach;

/// A pyramid of four planes at 45 degrees, its apex at (0, 0, 10): the ridge between the planes that face +x
/// and +y is the edge rounded, the ones that face -x and -y are the two end faces, each across a convex edge
/// from one of the round's. The plane of the cut holds the ridge's normal square: its normal has the one end
/// face look into the side kept and the other out of it. Only the face the end was taken on is asked.
#[test]
fn the_end_is_read_on_the_face_it_was_taken_on() {
    let prism = |turned: bool| {
        let doc = Document::default();
        let p = Point2::new;
        let sides = vec![
            Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(-10.0, 0.0)),
        ];
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let (z, x) = if turned {
            (Vec3::X, Vec3::Y)
        } else {
            (-Vec3::Y, Vec3::X)
        };
        let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let mm = Length::from_mm;
        let mut own = scx_brep::op::PlainCx::new();
        extrude(
            &region,
            &frame,
            Span::new(mm(-20.0), mm(20.0)),
            &mut own.cx(&doc),
        )
        .unwrap()
        .body
    };
    let doc = Document::default();
    let mut own = scx_brep::op::PlainCx::new();
    let mut cx = own.cx(&doc);
    let body = boolean(&prism(false), &prism(true), BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let facing = |n: Vec3| {
        body.faces()
            .map(scx_brep::Face::id)
            .find(|f| crate::runout::outward(&body, *f).unwrap().dot(n) > 0.6)
            .unwrap()
    };
    let (r, _) = round_through(&body, Point3::new(5.0, 5.0, 5.0), [Vec3::X; 2]);
    let apex = body
        .vertices()
        .find(|v| v.point().z > 9.0)
        .map(|v| (v.id(), v.point()))
        .unwrap();
    assert_eq!(body.vertex(apex.0).unwrap().edges().count(), 4);
    let (left, front) = (facing(-Vec3::X), facing(-Vec3::Y));
    let flats = Flats::default();
    for n in [Vec3::new(-1.0, 1.0, 0.0), Vec3::new(1.0, -1.0, 0.0)] {
        for g in [left, front] {
            let cut = Cut {
                normal: n,
                against: Some(g),
                ..section_cut(&r, apex.0, apex.1)
            };
            let into = crate::runout::outward(&body, g).unwrap().dot(n) > 0.0;
            let parts = parts_body(
                (&body, &flats),
                &r,
                apex.0,
                &cut,
                &mut Budget::unlimited(),
                &cx,
            );
            assert_eq!(parts.unwrap(), into, "{n:?} {g:?}");
        }
    }
}

/// One face changed now, after steps that cut a neighbour of the end face into 5,000 pieces, none of them
/// that one: the pieces and the records before are each paid for, though nothing is found, and a grant short of
/// it or a stop ends the look.
#[test]
fn a_late_miss_past_a_large_split_is_paid_for() {
    const PIECES: u32 = 5_000;
    let body = cuboid([0.0; 3], [30.0, 20.0, 10.0]);
    let (r, _) = round_through(&body, Point3::new(15.0, 0.0, 10.0), [Vec3::ZERO; 2]);
    let (g, below) = (flat_at(&body, 0, 30.0), flat_at(&body, 2, 0.0));
    let far = |k: u32| FaceId::from_raw(1_000 + k);
    let mut so_far = Changes::default();
    so_far.faces.split.push(Split {
        from: below,
        pieces: (0..PIECES).map(far).collect(),
    });
    so_far.faces.removed = (0..PIECES).map(|k| far(2 * PIECES + k)).collect();
    let mut step = Changes::default();
    step.faces.replaced = vec![(far(PIECES + 1), Touch::Boundary)];
    let look = |step: &Changes, budget: &mut Budget, stop: &Stop| {
        Reach::of(Some(&so_far), step, budget, stop)?.past(&body, &r, g, budget, stop)
    };
    let mut budget = Budget::unlimited();
    let found = look(&step, &mut budget, &Stop::new());
    assert!(matches!(found, Ok(None)), "{found:?}");
    let whole = budget.used();
    // each record and each piece once, and a few for the end face's own four edges
    let least = 3 * u64::from(PIECES);
    assert!((least..least + 40).contains(&whole), "{whole}");
    for grant in [0, 1, least / 3, least / 2, least, whole - 1] {
        let mut budget = Budget::new(grant);
        let short = look(&step, &mut budget, &Stop::new());
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{grant}: {short:?}"
        );
    }
    assert!(matches!(
        look(&step, &mut Budget::new(whole), &Stop::new()),
        Ok(None)
    ));
    let stop = Stop::new();
    stop.set();
    let stopped = look(&step, &mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    // the last piece changed is found
    step.faces.replaced = vec![(far(PIECES - 1), Touch::Boundary)];
    let found = look(&step, &mut Budget::unlimited(), &Stop::new());
    assert!(matches!(found, Ok(Some(f)) if f == below), "{found:?}");
}
