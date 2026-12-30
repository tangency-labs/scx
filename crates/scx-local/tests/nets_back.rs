// Written for solidcorex. Apache-2.0.
//! The reading of a body's nets for one edit and the way back ([`NetsRead`], issue #1252) by themselves: which
//! net a new face goes on, and what both readings cost.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{LocalError, NetsRead};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let [a, b, c] = hi;
    let size = [a - x, b - y, c - z].map(Length::from_mm);
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn united(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
}

/// The flat face at the height `z` whose box is centred at `x`.
fn top(b: &Brep, x: f64, z: f64) -> FaceId {
    let here = |f: &scx_brep::Face<'_>| {
        let over = f.bounding_box().unwrap();
        let mid = over.mid();
        (mid.x - x).abs() < 1e-3 && (over.min().z - z).abs().max((over.max().z - z).abs()) < 1e-3
    };
    b.faces().find(here).unwrap().id()
}

/// `b` with `f` on a net with `knots` inner knots each way.
fn dense(b: &Brep, f: FaceId, knots: u32) -> Brep {
    let mut draft = scx_bodyq::nurbs_twin_of(b, &[f]).unwrap().body.edit();
    let face = draft.face_mut(f).unwrap();
    let Surface::Nurbs(net) = &face.surface else {
        panic!("no net");
    };
    let mut net = (**net).clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let over = net.knot_vector(axis).domain();
        for k in 1..=knots {
            let at = over.min() + over.length() * f64::from(k) / f64::from(knots + 1);
            net = net.insert_knot(axis, at, 1).unwrap();
        }
    }
    face.surface = Surface::Nurbs(Arc::new(net));
    draft.finish(&Document::default()).unwrap().0
}

fn points(b: &Brep, f: FaceId) -> usize {
    match b.face(f).unwrap().surface() {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    }
}

/// Two posts of one height, their tops nets of 9 and of 16 points, and a third made half way between them: its
/// top is a new face as near the one net as the other, and goes on the net of the post that lies first, in
/// whichever order the posts were made.
#[test]
fn a_new_face_as_near_two_nets_goes_on_the_first_by_place() {
    let plate = block([-20., -5., 0.], [20., 5., 4.]);
    let (left, right) = (
        block([-15., -2., 4.], [-11., 2., 9.]),
        block([11., -2., 4.], [15., 2., 9.]),
    );
    let between = block([-2., -2., 3.], [2., 2., 9.]);
    for (first, second) in [(&left, &right), (&right, &left)] {
        let b = united(&united(&plate, first), second);
        let b = dense(&b, top(&b, -13., 9.), 1);
        let b = dense(&b, top(&b, 13., 9.), 2);
        run(|cx| {
            let mut budget = cx.budget();
            let nets = NetsRead::of(&b, &mut budget, cx).unwrap().unwrap();
            let made = boolean(&nets.body, &between, BooleanOp::Union, cx).unwrap();
            let made = nets.back(made, &mut budget, cx).unwrap().unwrap().body;
            let of = [-13., 0., 13.].map(|x| points(&made, top(&made, x, 9.)));
            // The first net, continued across to the new top by one row of 3.
            assert_eq!(of, [9, 12, 16]);
        });
    }
}

/// A post whose square top is parted along its diagonal, the two halves nets of 9 and of 64 points with one box
/// between them, and a new top of its height beside it: it goes on the net of the half with the lesser corners,
/// whichever of the two came first.
#[test]
fn a_new_face_beside_the_halves_of_a_square_takes_the_same_one_in_either_order() {
    let plate = block([-10., -10., 0.], [10., 10., 4.]);
    let post = united(&plate, &block([-2., -2., 4.], [2., 2., 9.]));
    let across = |way: f64| {
        let n = Vec3::new(way, -way, 0.0);
        let cut = Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap()));
        run(|cx| split_faces(&post, &[top(&post, 0., 9.)], &[Tool::Surface(&cut)], cx))
            .unwrap()
            .body
    };
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, core::f64::consts::PI).unwrap();
    let turned = |b: &Brep| {
        let mut draft = b.edit();
        draft.transform(&turn, &Document::default()).unwrap();
        draft.finish(&Document::default()).unwrap().0
    };
    let beside = block([5., -2., 3.], [7., 2., 9.]);
    let mut orders = BTreeSet::new();
    let halves = [across(1.0), across(-1.0)];
    for b in halves.iter().cloned().chain(halves.iter().map(turned)) {
        // The half toward +x and the half toward +y.
        let half = |b: &Brep, way: f64| {
            let on = |f: &scx_brep::Face<'_>| {
                let far = |p: Point3| (p.x - p.y) * way;
                f.uses().all(|u| (u.start().point().z - 9.).abs() < 1e-9)
                    && f.uses().all(|u| far(u.start().point()) > -1e-9)
            };
            b.faces().find(on).unwrap().id()
        };
        let (right, left) = (half(&b, 1.0), half(&b, -1.0));
        orders.insert(right < left);
        for of_left in [1, 6] {
            let b = dense(&dense(&b, left, of_left), right, 7 - of_left);
            run(|cx| {
                let mut budget = cx.budget();
                let nets = NetsRead::of(&b, &mut budget, cx).unwrap().unwrap();
                let made = boolean(&nets.body, &beside, BooleanOp::Union, cx).unwrap();
                let made = nets.back(made, &mut budget, cx).unwrap().unwrap().body;
                // The one net of 9 points, the other of 64, and up to a row more at each side.
                let few = points(&made, top(&made, 6., 9.)) < 64;
                assert_eq!(few, of_left == 1);
            });
        }
    }
    assert_eq!(orders.len(), 2, "both orders are read");
}

/// Three posts in a row along y, each 0.75e-5 further along x than the next, their tops nets of 9, 64 and 225 points,
/// and a frame of their height round all three: its top is a new face as near one net as the others. The third post is
/// more than the resolution past the first along x, and of the two left the second lies first along y, in whichever
/// of the six orders the posts were made.
#[test]
fn a_new_face_round_three_nets_goes_on_the_same_one_in_every_order() {
    let plate = block([-10., -10., 0.], [14., 38., 4.]);
    let post = |i: usize| {
        let (x, y) = ([0., 0.75e-5, 1.5e-5][i], [20., 10., 0.][i]);
        block([x, y, 4.], [x + 4., y + 8., 9.])
    };
    let hole = block([-2., -2., 2.], [6., 30., 10.]);
    let frame = block([-3., -3., 3.], [7., 31., 9.]);
    let frame = run(|cx| boolean(&frame, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top_at = |b: &Brep, y: f64| {
        let on = |f: &scx_brep::Face<'_>| {
            let over = f.bounding_box().unwrap();
            (over.min().z - 9.).abs() < 1e-3
                && (over.min().y - y).abs() < 1e-3
                && over.max().y < y + 9.
        };
        b.faces().find(on).unwrap().id()
    };
    let mut orders = BTreeSet::new();
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut b = plate.clone();
        for i in order {
            b = united(&b, &post(i));
        }
        let tops = [20., 10., 0.].map(|y| top_at(&b, y));
        let mut by_id = [0, 1, 2];
        by_id.sort_unstable_by_key(|&i: &usize| tops[i]);
        orders.insert(by_id);
        for (f, knots) in tops.into_iter().zip([1, 6, 13]) {
            b = dense(&b, f, knots);
        }
        run(|cx| {
            let mut budget = cx.budget();
            let nets = NetsRead::of(&b, &mut budget, cx).unwrap().unwrap();
            let made = boolean(&nets.body, &frame, BooleanOp::Union, cx).unwrap();
            let made = nets.back(made, &mut budget, cx).unwrap().unwrap().body;
            let round = |f: &scx_brep::Face<'_>| {
                let over = f.bounding_box().unwrap();
                (over.min().z - 9.).abs() < 1e-3 && over.max().y - over.min().y > 30.
            };
            let round = made.faces().find(round).unwrap().id();
            // The net of 64 points, and up to a row more at each side.
            let of = points(&made, round);
            assert!((64..=100).contains(&of), "{order:?}: {of}");
        });
    }
    assert_eq!(orders.len(), 6, "every order is read");
}

/// The way back reads the box of each face it weighs once, and pays for it before: `n` new tops beside a post
/// come to one box each, not to one for each pair, and an outline of many points costs them.
#[test]
fn the_way_back_pays_for_each_box_once() {
    let work = |posts: u32, knots: u32| {
        let b = united(
            &block([-20., -10., 0.], [20., 10., 4.]),
            &block([-15., -2., 4.], [-11., 2., 9.]),
        );
        let b = long_edge(&b, top(&b, -13., 9.), knots);
        let b = dense(&b, top(&b, -13., 9.), 1);
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let nets = NetsRead::of(&b, &mut Budget::unlimited(), cx)
            .unwrap()
            .unwrap();
        let mut made = None;
        for i in 0..posts {
            let x = -5. + 3. * f64::from(i);
            let post = block([x, -2., 3.], [x + 2., 2., 9.]);
            made = Some(match made {
                None => boolean(&nets.body, &post, BooleanOp::Union, cx).unwrap(),
                Some(done) => {
                    let done: Done<_> = done;
                    let next = boolean(&done.body, &post, BooleanOp::Union, cx).unwrap();
                    done.then(next)
                }
            });
        }
        let made = made.unwrap();
        let mut all = Budget::unlimited();
        assert!(nets.back(made.clone(), &mut all, cx).unwrap().is_some());
        let used = all.used();
        assert!(nets.back(made.clone(), &mut Budget::new(used), cx).is_ok());
        for short in [used - 1, used / 2, 1] {
            let short = nets.back(made.clone(), &mut Budget::new(short), cx);
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        }
        used
    };
    let few = work(2, 0);
    let [more, most] = [work(4, 0), work(6, 0)];
    assert_eq!(most - more, more - few, "{few} {more} {most}");
    let long = work(2, 1000);
    assert!(long >= few + 1000, "{few} {long}");
}

/// `b` with the first edge of `f` on a curve with `knots` inner knots.
fn long_edge(b: &Brep, f: FaceId, knots: u32) -> Brep {
    let e = b.face(f).unwrap().uses().next().unwrap().edge().id();
    let mut draft = b.edit();
    let edge = draft.edge_mut(e).unwrap();
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        panic!("no curve");
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t).to_array());
    let at = [interval.min(), interval.max()];
    let ends_knots = KnotVector::new(1, vec![at[0], at[0], at[1], at[1]]).unwrap();
    let mut line = NurbsCurve::new(ends_knots, ends.to_vec(), None).unwrap();
    for k in 1..=knots {
        let t = at[0] + (at[1] - at[0]) * f64::from(k) / f64::from(knots + 1);
        line = line.insert_knot(t, 1).unwrap();
    }
    let interval = *interval;
    edge.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(line)),
        interval,
    };
    draft.finish(&Document::default()).unwrap().0
}

/// The reading of a net, and the way back to it, are paid for by its points, asked for before they are read: the
/// grant that suffices is the work counted, one unit less is spent, and a stop ends both.
#[test]
fn nets_are_paid_for_by_their_points() {
    let b = block([0., 0., 0.], [10., 10., 10.]);
    let f = top(&b, 5., 10.);
    let work = |knots: u32| {
        let b = dense(&b, f, knots);
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut all = Budget::unlimited();
        let nets = NetsRead::of(&b, &mut all, cx).unwrap().unwrap();
        let read = all.used();
        assert!(NetsRead::of(&b, &mut Budget::new(read), cx).is_ok());
        let short = NetsRead::of(&b, &mut Budget::new(read - 1), cx).unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted);

        let tool = block([-1., -1., 9.], [3., 3., 11.]);
        let made = boolean(&nets.body, &tool, BooleanOp::Subtract, cx).unwrap();
        let mut all = Budget::unlimited();
        assert!(nets.back(made.clone(), &mut all, cx).unwrap().is_some());
        let back = all.used();
        assert!(nets.back(made.clone(), &mut Budget::new(back), cx).is_ok());
        let short = nets.back(made.clone(), &mut Budget::new(back - 1), cx);
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);

        stop.set();
        let stopped = NetsRead::of(&b, &mut Budget::unlimited(), cx);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        let stopped = nets.back(made, &mut Budget::unlimited(), cx);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
        (read, back)
    };
    // 9 points and 1,024.
    let (few, many) = (work(1), work(30));
    assert!(many.0 - few.0 >= 1015, "read: {few:?} {many:?}");
    assert!(many.1 - few.1 >= 1015, "back: {few:?} {many:?}");
}
