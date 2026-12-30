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

use crate::{along_common, common};

use scx_bodyq::{BodyqError, BodyqRefusal, Draft, MOST_DRAFT, outward_plane, walls_draft};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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
