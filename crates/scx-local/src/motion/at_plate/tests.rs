// Written for solidcorex. Apache-2.0.
//! What reading a block's top on a plate is charged: every use looked at, once, however the read ends.

use super::*;
use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Document, Use};
use scx_num::{units::Length, vector2d::Point2};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

type P2 = [f64; 2];

fn prism(at: &[P2], z: P2, cx: &mut Cx<'_>) -> Brep {
    let p = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    let sides = (0..at.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

fn rectangle(x: P2, y: P2) -> [P2; 4] {
    [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]
}

/// A block 10 high over the outline `at` on a plate 4 thick over `plate`, with `holes` square holes
/// through the plate beside it.
fn on_plate(at: &[P2], plate: &[P2], holes: usize, cx: &mut Cx<'_>) -> Brep {
    let mut body = prism(plate, [-4., 0.], cx);
    for i in 0..holes {
        let x = -190. + 3. * i as f64;
        let hole = prism(&rectangle([x, x + 1.], [30., 31.]), [-9., 9.], cx);
        body = crate::swept::both(&body, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    let block = prism(at, [0., 10.], cx);
    crate::swept::both(&body, &block, BooleanOp::Union, cx)
        .unwrap()
        .body
}

const WIDE: [P2; 4] = [[-200., -40.], [200., -40.], [200., 40.], [-200., 40.]];

fn polygon(n: usize) -> Vec<P2> {
    let turn = |i: usize| core::f64::consts::TAU * i as f64 / n as f64;
    let at = |i| fmath::sin_cos(turn(i));
    (0..n).map(at).map(|(s, c)| [10. * c, 10. * s]).collect()
}

fn lid(b: &Brep) -> Face<'_> {
    let high = |u: Use<'_>| u.start().point().z > 9.;
    b.faces().find(|f| f.uses().all(high)).unwrap()
}

/// What [`read`] tells of the top against the plane through (0, 0, `z`) that falls by `slope` along
/// x, and the units it asked for, on a budget of `limit`.
fn told(b: &Brep, z: f64, slope: f64, limit: u64) -> (Result<Option<Read>, LocalError>, u64) {
    let top = lid(b);
    let n = Vec3::new(slope, 0., 1.).normalized().unwrap().as_vec();
    let mut budget = Budget::new(limit);
    let mut pay = |n: u64| {
        budget
            .charge(n)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: top.id() }))
    };
    let (at, up) = (Point3::new(0., 0., 10.), Vec3::Z);
    let read = read(b, top, (at, up), (Point3::new(0., 0., z), n), &mut pay);
    (read, budget.used())
}

/// The cost of a read that ends, and that it ends by name on every smaller budget.
fn cost(b: &Brep, z: f64, slope: f64) -> u64 {
    let (read, all) = told(b, z, slope, u64::MAX);
    read.unwrap();
    assert!(told(b, z, slope, all).0.is_ok());
    for limit in 0..all {
        let (read, used) = told(b, z, slope, limit);
        assert!(read.is_err_and(|e| e.spent()), "{limit} of {all}");
        assert!(used > limit);
    }
    all
}

/// A plane clear of the plate, one through the foot, and one with the whole block under it.
const PLANES: [(f64, f64); 3] = [(10., 0.1), (10., 2.), (-30., 0.5)];

/// Here only the origin is below the plane. Leave the two missing walls
/// to the caller, without committing the ordinary move to a particular result.
#[test]
fn the_oblique_clip_does_not_take_a_second_wall() {
    let doc = Document::default();
    let mut plain = PlainCx::default();
    let cx = &mut plain.cx(&doc);
    let b = on_plate(&rectangle([0., 10.], [0., 10.]), &WIDE, 0, cx);
    let cap = lid(&b).id();
    let normal = Vec3::new(2.2, 1.1, 1.);
    let frame = Frame::new(Point3::new(0., 0., 10.), normal, Vec3::Z).unwrap();
    let target = Surface::Plane(Plane::new(frame));
    let result = tilted(
        &b,
        &[(cap, target)],
        (Tilt::Turn, AtPlate::Stop),
        cx,
        &mut Budget::unlimited(),
    )
    .unwrap();
    assert!(matches!(result, Tilted::Stopping(face) if face == cap));
}

/// Twice the sides cost twice as much: no wall reads the whole outline.
#[test]
fn a_read_goes_with_the_number_of_sides() {
    let doc = Document::default();
    let mut plain = PlainCx::default();
    for (z, slope) in PLANES {
        let [small, large] = [24, 48].map(|n| {
            let b = on_plate(&polygon(n), &WIDE, 0, &mut plain.cx(&doc));
            let paid = cost(&b, z, slope);
            // Two fins to each edge of the outline and twice to the four of each wall.
            assert!(paid >= 18 * n as u64, "{n}: {paid}");
            paid
        });
        assert!(large <= 2 * small, "{small} {large}");
    }
}

/// Each hole of the plate is looked at once, and only where the plate's loops are asked for.
#[test]
fn a_read_goes_with_the_number_of_holes() {
    let doc = Document::default();
    let mut plain = PlainCx::default();
    let bodies = [0, 8, 16].map(|h| on_plate(&polygon(4), &WIDE, h, &mut plain.cx(&doc)));
    for (i, (z, slope)) in PLANES.into_iter().enumerate() {
        let [none, some, twice] = [0, 1, 2].map(|k| cost(&bodies[k], z, slope));
        assert_eq!(twice - some, some - none);
        assert_eq!(some - none, if i == 0 { 0 } else { 8 * 2 });
    }
}

/// A block flush with the plate's side: the top's edge and the foot's there, each in `n` pieces,
/// lie on one wall, and each piece of the foot is held against every one of the top.
#[test]
fn pieces_of_a_shared_wall_are_paid_for_in_pairs() {
    let doc = Document::default();
    let mut plain = PlainCx::default();
    let plate = rectangle([0., 40.], [-20., 20.]);
    let whole = on_plate(
        &rectangle([0., 10.], [0., 10.]),
        &plate,
        0,
        &mut plain.cx(&doc),
    );
    // The wall x = 0 is the plate's too. It ends on the deck beside the block.
    let split = |n: usize| {
        let mut d = whole.edit();
        for e in whole
            .edges()
            .filter(|e| ends_of(*e).iter().all(|p| p.x == 0.))
        {
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                continue;
            };
            let long = interval.max() - interval.min();
            let at: Vec<f64> = (1..n)
                .map(|i| interval.min() + long * i as f64 / n as f64)
                .collect();
            d.split_edge_at(e.id(), &at).unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let paid = |n: usize| cost(&split(n), 10., 0.1);
    let [a, b, c] = [4, 8, 16].map(paid);
    // A square in `n`: the second difference is that of the pairs, two edges of the deck by `n` tops.
    let pairs = |n: u64| 2 * n * n;
    assert!(c - b >= pairs(16) - pairs(8), "{a} {b} {c}");
    assert!(b - a >= pairs(8) - pairs(4), "{a} {b} {c}");
}

/// A deck held as a net is read by its points, once, though every wall ends on it. One with a point off
/// the plane, met late, is paid for as far as it was read.
#[test]
fn a_deck_that_is_a_net_is_paid_for_by_its_points() {
    const SIDE: usize = 9;
    let doc = Document::default();
    let mut plain = PlainCx::default();
    let b = on_plate(&polygon(12), &WIDE, 0, &mut plain.cx(&doc));
    let deck = b.faces().find(|f| f.loops().len() == 2).unwrap();
    let Surface::Plane(plane) = deck.surface() else {
        panic!("a plane deck")
    };
    let uv = deck.uv_box().unwrap();
    let knots = |a: f64, b: f64| {
        let at = |i: usize| a + (b - a) * i as f64 / (SIDE - 1) as f64;
        let mut all = vec![a];
        all.extend((0..SIDE).map(at));
        all.push(b);
        KnotVector::new(1, all).unwrap()
    };
    let (u, v) = (knots(uv.x_min(), uv.x_max()), knots(uv.y_min(), uv.y_max()));
    let mut points = Vec::with_capacity(SIDE * SIDE);
    for i in 0..SIDE {
        for j in 0..SIDE {
            let p = plane.point(Point2::new(u.knots()[i + 1], v.knots()[j + 1]));
            points.push([p.x, p.y, p.z]);
        }
    }
    let plain = cost(&b, 10., 0.1);
    for off in [0., 1.] {
        // Well inside the plate, far from every edge, near the end of the net.
        points[SIDE * (SIDE - 2) + SIDE - 2][2] += off;
        let net = Net::new(SIDE, SIDE, points.clone()).unwrap();
        let net = NurbsSurface::new(u.clone(), v.clone(), net, None).unwrap();
        let mut d = b.edit();
        d.face_mut(deck.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        let made = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let paid = cost(&made, 10., 0.1);
        assert_eq!(
            told(&made, 10., 0.1, u64::MAX).0.unwrap().is_some(),
            off == 0.
        );
        let most = plain + 3 * (SIDE * SIDE) as u64;
        assert!(paid > plain.min((SIDE * SIDE) as u64), "{off}: {paid}");
        assert!(paid <= most, "{off}: {paid} {most}");
    }
}
