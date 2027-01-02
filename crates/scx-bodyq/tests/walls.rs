// Written for solidcorex. Apache-2.0.
//! [`walls_draft`] against bodies whose walls' leans are known in closed form: the pin's
//! `query::walls_square` tests (`square_walls_and_the_rest`, `walls_drafted_at_one_angle`,
//! #27653 and #27691), rebuilt on bodies where the pin built its walls as record data.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use crate::continuity::refined;
use crate::{along_common, common};

use scx_bodyq::{BodyqError, BodyqRefusal, Draft, MOST_DRAFT, outward_plane, walls_draft};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::bowed_prism;
use scx_testkit::bodies::made::{block, cone, cut_sphere, cylinder};

fn draft(body: &Brep, face: FaceId) -> Result<Draft, BodyqError> {
    walls_draft(body, face, &mut Budget::unlimited(), &Stop::new())
}

fn along(body: &Brep, face: FaceId) -> f64 {
    match draft(body, face).unwrap() {
        Draft::Along { angle } => angle,
        Draft::Other => panic!("drafted at one angle"),
    }
}

/// A lean of 0 up to the rounding of reading a normal in a turned frame.
fn square(body: &Brep, face: FaceId) {
    let a = along(body, face);
    assert!(a.abs() <= 1e-15, "{a}");
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn turned() -> Frame {
    Frame::new(
        Point3::new(3.1, -2.7, 1.9),
        Vec3::new(0.3, -0.5, 0.81),
        Vec3::new(1.0, 0.2, 0.0),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plane face of `body` whose outward normal is `n`.
fn facing(body: &Brep, n: Vec3) -> FaceId {
    body.faces()
        .map(scx_brep::Face::id)
        .find(|f| outward_plane(body, *f).is_ok_and(|p| (p.outward - n).length() < 1e-12))
        .expect("a face facing that way")
}

/// The frustum of a square pyramid from `bottom` (the corners `(+-1, +-1)` scaled by it in x
/// and y, at z = 0) to `top` at z = 2, each a rectangle's half-sides and its centre's x.
fn frustum(bottom: [f64; 3], top: [f64; 3]) -> Brep {
    let ring = |[hx, hy, cx]: [f64; 3], z: f64| {
        [
            [cx - hx, -hy, z],
            [cx + hx, -hy, z],
            [cx + hx, hy, z],
            [cx - hx, hy, z],
        ]
    };
    let v: Vec<[f64; 3]> = ring(bottom, 0.0)
        .into_iter()
        .chain(ring(top, 2.0))
        .collect();
    common::polyhedron(
        &v,
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    )
}

// The pin's `square_walls_and_the_rest`: a block's walls (planes square to each face), a
// cylinder's (along its caps' normal), and the same walls written as NURBS nets (a rational
// one for the cylinder) are square to every face: drafted by 0 (in a turned frame, to the
// rounding of its normals, as the pin's reading would be). In any frame.
#[test]
fn square_walls_are_drafted_by_zero() {
    let d = Document::default();
    for f in [world(), turned()] {
        let b = block(&f, [mm(3.0), mm(2.0), mm(1.5)], &d).unwrap();
        for face in [b.faces.bottom, b.faces.top]
            .into_iter()
            .chain(b.faces.sides)
        {
            square(&b.body, face);
        }
        let c = cylinder(&f, mm(1.2), mm(2.5), &d).unwrap();
        for face in [c.faces.bottom, c.faces.top] {
            square(&c.body, face);
        }
        // the walls as nets (the caps kept planes)
        let walls = common::nurbs_twin_but(&b.body, &[b.faces.top, b.faces.bottom]);
        square(&walls, b.faces.top);
        let tube = common::nurbs_twin_but(&c.body, &[c.faces.top, c.faces.bottom]);
        square(&tube, c.faces.bottom);
    }
}

// The pin's `walls_drafted_at_one_angle`: a cone frustum (radius 1.5 at the bottom, 0.6 two
// up) leans in over its top by atan(0.45) and out past its bottom by as much; a square pyramid
// frustum (half-sides 2 below, 1 two up) by atan(0.5). Square walls and drafted ones together,
// or walls drafted by two angles, are `Other`.
#[test]
fn walls_drafted_at_one_angle() {
    let d = Document::default();
    let slope = fmath::atan(0.45);
    for f in [world(), turned()] {
        let c = cone(&f, [mm(1.5), mm(0.6)], mm(2.0), &d).unwrap();
        let (top, bottom) = (c.faces.top.unwrap(), c.faces.bottom.unwrap());
        assert!((along(&c.body, top) + slope).abs() < 1e-12);
        assert!((along(&c.body, bottom) - slope).abs() < 1e-12);
        // the wider end up: out past the top
        let up = cone(&f, [mm(0.6), mm(1.5)], mm(2.0), &d).unwrap();
        assert!((along(&up.body, up.faces.top.unwrap()) - slope).abs() < 1e-12);
    }
    let z = Vec3::new(0.0, 0.0, 1.0);
    let pyramid = frustum([2.0, 2.0, 0.0], [1.0, 1.0, 0.0]);
    let half = fmath::atan(0.5);
    assert!((along(&pyramid, facing(&pyramid, z)) + half).abs() < 1e-12);
    assert!((along(&pyramid, facing(&pyramid, -z)) - half).abs() < 1e-12);
    // two walls square, two drafted; the top moved over in x: two angles; and two walls leaning in, two out by as much
    for other in [
        frustum([2.0, 2.0, 0.0], [2.0, 1.0, 0.0]),
        frustum([2.0, 2.0, 0.0], [1.0, 1.0, 0.5]),
        frustum([2.0, 2.0, 0.0], [1.0, 3.0, 0.0]),
    ] {
        assert_eq!(draft(&other, facing(&other, z)).unwrap(), Draft::Other);
    }
    // a wall leaning past 85 degrees nearly lies in the face
    let flat = frustum([2.0, 2.0, 0.0], [1.0e3, 1.0e3, 0.0]);
    assert!(fmath::atan(999.0 / 2.0) > MOST_DRAFT);
    for n in [z, -z] {
        assert_eq!(draft(&flat, facing(&flat, n)).unwrap(), Draft::Other);
    }
    for (off, drafted) in [(-1e-6, true), (1e-6, false)] {
        let wide = 2.0 + 2.0 * fmath::tan(MOST_DRAFT + off);
        let steep = frustum([2.0, 2.0, 0.0], [wide, wide, 0.0]);
        for n in [z, -z] {
            let read = draft(&steep, facing(&steep, n)).unwrap();
            assert_eq!(
                read != Draft::Other,
                drafted,
                "{off:e} from the most: {read:?}"
            );
        }
    }
}

// Any other wall (a sphere beside the disc of a cut sphere) is `Other`; a face that is not a
// plane is refused by name (the pin's `None`).
#[test]
fn other_walls_and_faces_that_are_not_planes() {
    let d = Document::default();
    let s = cut_sphere(&world(), mm(2.0), mm(1.0), &d).unwrap();
    assert_eq!(draft(&s.body, s.faces.disc).unwrap(), Draft::Other);
    let c = cylinder(&world(), mm(1.2), mm(2.5), &d).unwrap();
    assert_eq!(
        draft(&c.body, c.faces.wall),
        Err(BodyqError::Refused(BodyqRefusal::WrongSurface {
            face: c.faces.wall
        }))
    );
}

// A wall's normal at the face's edge does not tell how it goes on: these stand square to the ends
// there and bow between them.
#[test]
fn a_wall_that_bows_is_not_square_though_it_meets_the_face_squarely() {
    let d = Document::default();
    let outline = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]];
    for by in [0.0, 1e-3, 0.4] {
        let prism = bowed_prism(&outline, 5.0, (by, [0.0, 5.0]), &d).unwrap();
        let prism = prism.finish(&d).unwrap().0;
        for z in [1.0, -1.0] {
            let end = facing(&prism, Vec3::new(0.0, 0.0, z));
            if by == 0.0 {
                square(&prism, end);
            } else {
                assert_eq!(draft(&prism, end).unwrap(), Draft::Other, "bowed by {by}");
            }
        }
    }
}

// The same body far from the origin has the same walls.
#[test]
fn a_wall_that_bows_is_not_square_wherever_the_body_lies() {
    let d = Document::default();
    for far in [0.0, 1e2, 1e4, 1e6, 1e8] {
        for [x, y] in [[far, 0.0], [0.0, -far], [far, far]] {
            let outline = [[x, y], [x + 4.0, y], [x + 4.0, y + 3.0], [x, y + 3.0]];
            let bows = [0.0, 1e-6, 1e-4];
            for by in if far < 1e7 { &bows[..] } else { &bows[..1] } {
                let prism = bowed_prism(&outline, 5.0, (*by, [0.0, 5.0]), &d).unwrap();
                let prism = prism.finish(&d).unwrap().0;
                for z in [1.0, -1.0] {
                    let read = draft(&prism, facing(&prism, Vec3::new(0.0, 0.0, z))).unwrap();
                    let straight = read != Draft::Other;
                    assert_eq!(straight, *by == 0.0, "bowed by {by:e} at {x:e}, {y:e}");
                }
            }
        }
    }
}

// How far a wall may bow doesn't go by its height or its place: 2e-6, what a file with six decimals
// may be off by, also 1000 high.
#[test]
fn a_tall_wall_may_bow_no_further_than_a_low_one() {
    let d = Document::default();
    for high in [10.0, 1000.0] {
        for at in [0.0, -5.0, 1e4] {
            let to = at + 10.0;
            let outline = [[at, at], [to, at], [to, to], [at, to]];
            for (off, straight) in [(1.9e-6, true), (2.1e-6, false)] {
                // the middle one of the five control points stands off by 8/3 of the bow
                let bow = (off * 3.0 / 8.0, [0.0, high]);
                let prism = bowed_prism(&outline, high, bow, &d).unwrap();
                let prism = prism.finish(&d).unwrap().0;
                for z in [1.0, -1.0] {
                    let read = draft(&prism, facing(&prism, Vec3::new(0.0, 0.0, z))).unwrap();
                    let told = read != Draft::Other;
                    assert_eq!(told, straight, "{high} high at {at:e}, off by {off:e}");
                }
            }
        }
    }
}

// Far out the nets' points carry the rounding of their coordinates, and are straight walls still.
#[test]
fn straight_walls_held_as_nets_are_square_far_from_the_origin() {
    let d = Document::default();
    for far in [1e4, 1e6, 1e8] {
        for f in [world(), turned()] {
            let origin = f.origin() + Vec3::new(-0.6, 0.48, 0.64) * far;
            let f = Frame::new(origin, f.z().as_vec(), f.x().as_vec()).unwrap();
            let b = block(&f, [mm(3.0), mm(2.0), mm(1.5)], &d).unwrap();
            let walls = common::nurbs_twin_but(&b.body, &[b.faces.top, b.faces.bottom]);
            square(&walls, b.faces.top);
            square(&walls, b.faces.bottom);
            let c = cylinder(&f, mm(1.2), mm(2.5), &d).unwrap();
            let tube = common::nurbs_twin_but(&c.body, &[c.faces.top, c.faces.bottom]);
            square(&tube, c.faces.top);
            square(&tube, c.faces.bottom);
        }
    }
}

// A wall's net is paid for before it is read, a unit for each point, and a budget that is short or
// a stop comes out as itself.
#[test]
fn a_walls_net_is_paid_for_before_it_is_read() {
    let d = Document::default();
    let b = block(&world(), [mm(3.0), mm(2.0), mm(1.5)], &d).unwrap();
    let (top, bottom) = (b.faces.top, b.faces.bottom);
    let nets = common::nurbs_twin_but(&b.body, &[top, bottom]);
    let wall = nets.faces().find(|f| ![top, bottom].contains(&f.id()));
    let wall = wall.unwrap().id();
    let points = |body: &Brep| match body.face(wall).unwrap().surface() {
        Surface::Nurbs(net) => net.points().points().len() as u64,
        _ => panic!("a net"),
    };
    let ask = |body: &Brep, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let read = walls_draft(body, top, &mut budget, stop);
        (read, budget.used())
    };
    let go = Stop::new();
    let Surface::Nurbs(net) = nets.face(wall).unwrap().surface() else {
        panic!("a net")
    };
    let over = net.domain().x_interval();
    let cuts = |n: u32| -> Vec<f64> {
        let step = 1.0 / f64::from(n + 1);
        (1..=n)
            .map(|k| over.evaluate(f64::from(k) * step))
            .collect()
    };
    let paid = [50, 200].map(|n| {
        let long = refined(&nets, wall, &cuts(n));
        let (read, used) = ask(&long, u64::MAX, &go);
        assert!(matches!(read, Ok(Draft::Along { .. })), "{read:?}");
        assert!(used >= points(&long), "{used} for {}", points(&long));
        assert_eq!(ask(&long, used, &go), (read, used));
        for limit in 0..used {
            let (short, _) = ask(&long, limit, &go);
            assert_eq!(short, Err(BodyqError::Exhausted { limit }));
        }
        let stopped = Stop::new();
        stopped.set();
        let (read, used) = ask(&long, u64::MAX, &stopped);
        assert_eq!(read, Err(BodyqError::Cancelled));
        assert!(used < points(&long), "{used}");
        (points(&long), ask(&long, u64::MAX, &go).1)
    });
    // the feet cost what they cost, whatever the net's length: the rest is its points
    assert!(paid[1].1 - paid[0].1 >= paid[1].0 - paid[0].0, "{paid:?}");
}

/// A box 4 x 3 and `high`, its wall at x = 4 leaning out by `off` at the top, all four walls with `all`.
fn leaning_box(high: f64, off: f64, all: bool) -> Brep {
    let o = if all { off } else { 0.0 };
    let v = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [4.0, 3.0, 0.0],
        [0.0, 3.0, 0.0],
        [-o, -o, high],
        [4.0 + off, -o, high],
        [4.0 + off, 3.0 + o, high],
        [-o, 3.0 + o, high],
    ];
    common::polyhedron(
        &v,
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    )
}

// A wall that really leans, just under and just over what a file's six decimals may be off by. As nets
// one such wall is let through as square under it and is no straight wall over it.
#[test]
fn a_net_that_leans_is_square_up_to_the_rounding_of_a_file() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    for high in [0.01, 0.1, 1.0] {
        for all in [false, true] {
            for (off, straight) in [(1.9e-6, true), (2.1e-6, false)] {
                let planes = leaning_box(high, off, all);
                let ends = [facing(&planes, z), facing(&planes, -z)];
                let nets = common::nurbs_twin_but(&planes, &ends);
                for end in ends {
                    let read = draft(&nets, end).unwrap();
                    let square = Draft::Along { angle: 0.0 };
                    let want = if straight { square } else { Draft::Other };
                    assert_eq!(read, want, "{high} high, {off:e}, all {all}");
                }
            }
        }
    }
}

// The same walls as planes and as nets. Square, both say 0. A plane gives its own angle, so one wall
// leaning alone is `Other` as a plane, and four alike give that angle: a net let through is read as 0,
// less than the 2e-6 over its height from it.
#[test]
fn a_plane_wall_and_its_net_differ_by_less_than_the_rounding_of_a_file() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    for high in [0.01, 0.1, 1.0] {
        for (off, straight) in [(0.0, true), (1.9e-6, true), (2.1e-6, false)] {
            let [one, four] = [false, true].map(|all| leaning_box(high, off, all));
            let end = facing(&four, z);
            let angle = along(&four, end);
            assert!((angle - off / high).abs() < 1e-9, "{high} high: {angle:e}");
            let nets = common::nurbs_twin_but(&four, &[end, facing(&four, -z)]);
            if straight {
                let apart = (angle - along(&nets, end)).abs();
                assert!(apart < 2e-6 / high, "{high} high: {apart:e}");
            } else {
                assert_eq!(draft(&nets, end).unwrap(), Draft::Other);
            }
            let alone = draft(&one, facing(&one, z)).unwrap();
            assert_eq!(alone == Draft::Other, off > 0.0, "{high} high, {off:e}");
        }
    }
}

// A post of radius 4 whose wall is a net with a third row halfway up, higher in every other column.
// With the weights of a circle in it the wall is the cylinder. With twice the weight in those columns
// it bulges to 4.284 there, though each column of points stands upright. A factor all weights share
// changes neither.
#[test]
fn a_wall_that_bulges_by_its_weights_is_other_whatever_factor_they_share() {
    let d = Document::default();
    let post = cylinder(&world(), mm(4.0), mm(1.0), &d).unwrap();
    let ends = [post.faces.top, post.faces.bottom];
    let twin = common::nurbs_twin_but(&post.body, &ends);
    let wall = twin.faces().find(|f| !ends.contains(&f.id())).unwrap();
    let Surface::Nurbs(net) = wall.surface() else {
        panic!("a net")
    };
    let up = net.elevate(ParamAxis::V, 1).unwrap();
    let (m, k) = (up.points().nrows(), up.points().ncols());
    assert_eq!(k, 3, "three rows up the wall");
    let weights = up.weights().unwrap();
    for factor in [1.0, 2.0] {
        for common in [1.0, 1e-14, 1.0 / 1024.0] {
            let (mut points, mut weighed) = (Vec::new(), Vec::new());
            for i in 0..m {
                for j in 0..k {
                    let mut p = *up.points().get(i, j).unwrap();
                    let mut w = *weights.get(i, j).unwrap() * common;
                    if j == 1 && i % 2 == 1 {
                        p[2] += 0.1;
                        w *= factor;
                    }
                    points.push(p);
                    weighed.push(w);
                }
            }
            let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| up.knot_vector(a).clone());
            let points = Net::new(m, k, points).unwrap();
            let weighed = Net::new(m, k, weighed).unwrap();
            let bent = NurbsSurface::new(u, v, points, Some(weighed)).unwrap();
            let [over, high] = [bent.domain().x_interval(), bent.domain().y_interval()];
            let half = [over.evaluate(0.125), high.evaluate(0.5)];
            let [x, y, _] = bent.point(half, [Approach::Above; 2]).unwrap();
            let wide = (x * x + y * y).sqrt();
            let want = if factor == 1.0 { 4.0 } else { 4.284_271_247_46 };
            assert!((wide - want).abs() < 1e-9, "{factor} {common:e}: {wide}");
            let mut draft_of = twin.clone().into_draft();
            draft_of.face_mut(wall.id()).unwrap().surface = Surface::Nurbs(Arc::new(bent));
            let body = draft_of.finish(&d).map_err(|u| u.cause).unwrap().0;
            for end in ends {
                let read = draft(&body, end).unwrap();
                let square = Draft::Along { angle: 0.0 };
                let want = if factor == 1.0 { square } else { Draft::Other };
                assert_eq!(read, want, "{factor} {common:e}");
            }
        }
    }
}

// Only planes and cones are read as drafted walls: the same walls as nets are not.
#[test]
fn drafted_walls_held_as_nets_are_other() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let pyramid = frustum([2.0, 2.0, 0.0], [1.0, 1.0, 0.0]);
    let ends = [facing(&pyramid, z), facing(&pyramid, -z)];
    let nets = common::nurbs_twin_but(&pyramid, &ends);
    let c = cone(&world(), [mm(1.5), mm(0.6)], mm(2.0), &Document::default()).unwrap();
    let rims = [c.faces.top.unwrap(), c.faces.bottom.unwrap()];
    let net = common::nurbs_twin_but(&c.body, &rims);
    for (body, faces) in [(&nets, ends), (&net, rims)] {
        for face in faces {
            assert_eq!(draft(body, face).unwrap(), Draft::Other);
        }
    }
}

// A stadium's flat sides run on into its round ends, which stand square to the caps and curl away
// from the sides.
#[test]
fn a_cylinder_across_the_face_is_other() {
    let (body, faces) = along_common::stadium();
    let caps = [faces.start, faces.end];
    let nets = common::nurbs_twin_but(&body, &[&caps[..], &faces.walls[0][..1]].concat());
    for body in [&body, &nets] {
        for cap in caps {
            square(body, cap);
        }
        let side = faces.walls[0][0];
        assert_eq!(draft(body, side).unwrap(), Draft::Other);
    }
}

#[test]
fn a_face_without_a_material_side_and_one_that_is_not_there_are_refused() {
    let (sheet, face, _) = common::square_sheet();
    let refused = |cause| Err(BodyqError::Refused(cause));
    assert_eq!(
        draft(&sheet, face),
        refused(BodyqRefusal::NoMaterialSide { face })
    );
    let b = block(&world(), [mm(1.0); 3], &Document::default()).unwrap();
    let other = b.body.faces().map(scx_brep::Face::id).next_back().unwrap();
    assert_eq!(
        draft(&sheet, other),
        refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Face(other)
        })
    );
}
