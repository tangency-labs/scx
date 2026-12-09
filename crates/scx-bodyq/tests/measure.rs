// Written for solidcorex. Apache-2.0.
//! The ops measures of [`scx_bodyq::material_sides_at`], [`scx_bodyq::classify_with_normals`],
//! [`scx_bodyq::face_plane_normal`], [`scx_bodyq::face_square_level`],
//! [`scx_bodyq::levels_along`] and
//! [`scx_bodyq::edge_points`] on bodies whose answers are known in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_bodyq::{
    AxisSpan, BodyqError, BodyqRefusal, ClassifiedPoint, MaterialSides, NormalFace,
    SquareFaceLevel, classify_with_normals, coaxial_overlap, distance_across_surface, edge_points,
    face_normal_at, face_plane_normal, face_square_level, levels_along, material_sides_at,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn cube() -> scx_testkit::bodies::made::Made<scx_testkit::bodies::made::BlockFaces> {
    let mm = Length::from_mm(10.0);
    block(&Frame::WORLD, [mm, mm, mm], &Document::default()).unwrap()
}

fn sides(b: &Brep, at: Point3, n: Vec3) -> MaterialSides {
    material_sides_at(b, at, n, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn both(negative: bool, positive: bool) -> MaterialSides {
    MaterialSides { negative, positive }
}

#[test]
fn material_sides_of_a_cube_inside_outside_on_a_face_and_on_a_wall_square_to_the_plane() {
    let c = cube();
    let b = &c.body;
    assert_eq!(
        sides(b, p(5.0, 5.0, 5.0), v(0.0, 0.0, 1.0)),
        both(true, true)
    );
    assert_eq!(
        sides(b, p(15.0, 5.0, 5.0), v(0.0, 0.0, 1.0)),
        both(false, false)
    );
    // On the top face: its outward normal runs along +z, so the material is below.
    assert_eq!(
        sides(b, p(5.0, 5.0, 10.0), v(0.0, 0.0, 1.0)),
        both(true, false)
    );
    assert_eq!(
        sides(b, p(5.0, 5.0, 10.0), v(0.0, 0.0, -2.0)),
        both(false, true)
    );
    // On a side wall, a plane square to it: the wall's normal is square, so both sides are
    // probed, and each probe is on the wall again, which counts.
    assert_eq!(
        sides(b, p(0.0, 5.0, 5.0), v(0.0, 0.0, 1.0)),
        both(true, true)
    );
    // On the top's rim edge, the plane leaning: the top says below, the side says nothing.
    assert_eq!(
        sides(b, p(0.0, 5.0, 10.0), v(0.0, 0.0, 1.0)),
        both(true, false)
    );
    // At a top corner along +x: the side x = 0 says +x, the top and the y = 0 side are
    // square: the material is on +x.
    assert_eq!(
        sides(b, p(0.0, 0.0, 10.0), v(1.0, 0.0, 0.0)),
        both(false, true)
    );
    assert_eq!(
        material_sides_at(
            b,
            p(5.0, 5.0, 5.0),
            Vec3::ZERO,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

#[test]
fn points_classified_with_the_face_and_normal_of_those_on_the_boundary() {
    let c = cube();
    let b = &c.body;
    let pts = [
        p(5.0, 5.0, 5.0),
        p(-1.0, 5.0, 5.0),
        p(5.0, 5.0, 10.0),
        p(5.0, 0.0, 5.0),
    ];
    let got = classify_with_normals(b, &pts, None, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(got[0], ClassifiedPoint::Inside);
    assert_eq!(got[1], ClassifiedPoint::Outside);
    let ClassifiedPoint::On { face, normal } = got[2] else {
        panic!("{:?}", got[2]);
    };
    assert_eq!(face, c.faces.top);
    assert!((normal - v(0.0, 0.0, 1.0)).length() < 1e-12, "{normal:?}");
    let ClassifiedPoint::On { face, normal } = got[3] else {
        panic!("{:?}", got[3]);
    };
    assert_eq!(face, c.faces.sides[0]);
    assert!((normal - v(0.0, -1.0, 0.0)).length() < 1e-12, "{normal:?}");
    // On the rim edge between the top and the y = 0 side: the lower face, either way, or the
    // one asked for by a point on it.
    let rim = [p(5.0, 0.0, 10.0)];
    let low = c.faces.top.min(c.faces.sides[0]);
    let got = classify_with_normals(b, &rim, None, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(
        matches!(got[0], ClassifiedPoint::On { face, .. } if face == low),
        "{got:?}"
    );
    let at = Some(NormalFace::At(p(5.0, 5.0, 10.0)));
    let got = classify_with_normals(b, &rim, at, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(
        matches!(got[0], ClassifiedPoint::On { face, .. } if face == c.faces.top),
        "{got:?}"
    );
    // A boundary point the given face does not hold is refused, naming the face.
    let bottom = Some(NormalFace::Face(c.faces.bottom));
    assert!(matches!(
        classify_with_normals(b, &rim, bottom, &mut Budget::unlimited(), &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}

#[test]
fn a_plane_face_has_its_outward_normal_and_a_round_wall_none() {
    let c = cube();
    let n = |f| face_plane_normal(&c.body, f, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!((n(c.faces.top).unwrap() - v(0.0, 0.0, 1.0)).length() < 1e-12);
    assert!((n(c.faces.bottom).unwrap() - v(0.0, 0.0, -1.0)).length() < 1e-12);
    assert!((n(c.faces.sides[1]).unwrap() - v(1.0, 0.0, 0.0)).length() < 1e-12);
    let cy = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &Document::default(),
    )
    .unwrap();
    let wall = face_plane_normal(
        &cy.body,
        cy.faces.wall,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(wall.unwrap(), None);
}

/// After the pin's kernel `a_plane_square_to_the_direction_is_found_at_its_signed_level`: the
/// 10 mm cube's top, z = 10, seen from an origin at z = 0.5 along +z (any length of direction)
/// is at 9.5 and along -z at -9.5; a direction tilted past the model tolerance, a side, and a
/// round wall have none; a direction of no length is refused.
#[test]
fn a_plane_square_to_the_direction_is_found_at_its_signed_level() {
    let c = cube();
    let o = p(5.0, 5.0, 0.5);
    let level = |body: &Brep, f, d: Vec3| {
        face_square_level(body, f, d, o, &mut Budget::unlimited(), &Stop::new())
    };
    let at = |d: Vec3| level(&c.body, c.faces.top, d).unwrap().map(|l| l.level);
    assert_eq!(at(v(0.0, 0.0, 3.0)), Some(9.5));
    assert_eq!(at(v(0.0, 0.0, -1.0)), Some(-9.5));
    assert_eq!(at(v(1e-6, 0.0, 1.0)), None);
    assert_eq!(at(v(1.0, 0.0, 0.0)), None);
    let side = level(&c.body, c.faces.sides[1], v(0.0, 0.0, 1.0)).unwrap();
    assert_eq!(side, None);
    let top = level(&c.body, c.faces.top, v(0.0, 0.0, 1.0))
        .unwrap()
        .unwrap();
    assert!(top.tolerance > 0.0 && top.tolerance < 1e-3, "{top:?}");
    assert!(matches!(top, SquareFaceLevel { level, .. } if level == 9.5));
    assert_eq!(
        level(&c.body, c.faces.top, v(0.0, 0.0, 0.0)),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    let cy = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &Document::default(),
    )
    .unwrap();
    assert_eq!(level(&cy.body, cy.faces.wall, v(0.0, 0.0, 1.0)), Ok(None));
}

/// Whether the levels `got` hold `want` and lie within twice the document's resolution of it:
/// the tight box encloses the body, grown by its coincidence.
fn encloses(got: [f64; 2], want: [f64; 2]) -> bool {
    let slack = 2.0 * Document::default().resolution().zone().mm();
    got[0] <= want[0] && got[1] >= want[1] && want[0] - got[0] <= slack && got[1] - want[1] <= slack
}

#[test]
fn a_body_s_levels_along_a_plane_s_normal_are_its_own() {
    let c = cube();
    let (d, settings, mut scratch, stop) = (
        Document::default(),
        Settings::default(),
        Scratch::default(),
        Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let flat = levels_along(
        &c.body,
        p(0.0, 0.0, 2.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        &mut cx,
    )
    .unwrap();
    assert!(encloses(flat, [-2.0, 8.0]), "{flat:?}");
    // The normal (0, -1, 1) / sqrt 2: the corners reach -10 / sqrt 2 and +10 / sqrt 2, where
    // the world box's shadow would give the same here but the cylinder below does not.
    let leaning = levels_along(
        &c.body,
        Point3::ORIGIN,
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 1.0),
        &mut cx,
    )
    .unwrap();
    let h = 10.0 / 2.0_f64.sqrt();
    assert!(encloses(leaning, [-h, h]), "{leaning:?}");
    // A cylinder of radius 5 and height 10 about z, along (1, 0, 1) / sqrt 2: its own reach is
    // 5 / sqrt 2 out each side of its axis's span [0, 10 / sqrt 2]; its world box's corners
    // would reach a further (sqrt 2 - 1) 5 / sqrt 2 past each end.
    let cy = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &Document::default(),
    )
    .unwrap();
    let r = 5.0 / 2.0_f64.sqrt();
    let got = levels_along(
        &cy.body,
        Point3::ORIGIN,
        v(1.0, 0.0, -1.0),
        v(0.0, 1.0, 0.0),
        &mut cx,
    )
    .unwrap();
    assert!(encloses(got, [-r, h + r]), "{got:?}");
    assert_eq!(
        levels_along(
            &c.body,
            Point3::ORIGIN,
            v(1.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            &mut cx
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

#[test]
fn points_inside_an_edge_are_even_in_its_parameter_and_never_its_ends() {
    let c = cube();
    let b = &c.body;
    let e = b.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a collapsed edge");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let got = edge_points(b, e.id(), 3).unwrap();
    assert_eq!(got.len(), 3);
    for (k, q) in got.iter().enumerate() {
        let want = curve.point(lo + (hi - lo) * ((k + 1) as f64 / 4.0));
        assert!((*q - want).length() < 1e-12, "{q:?} {want:?}");
    }
    assert_eq!(
        edge_points(b, e.id(), 1).unwrap(),
        vec![scx_bodyq::edge_middle(b, e.id()).unwrap()]
    );
    for n in [0, 65] {
        assert_eq!(
            edge_points(b, e.id(), n),
            Err(BodyqError::Refused(BodyqRefusal::Items { given: n }))
        );
    }
}

#[test]
fn a_face_s_normal_at_a_point_on_it_and_none_off_it() {
    let c = cube();
    let at = |f, q| face_normal_at(&c.body, f, q, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let n = at(c.faces.top, p(3.0, 4.0, 10.0)).unwrap();
    assert!((n - v(0.0, 0.0, 1.0)).length() < 1e-12, "{n:?}");
    // On the top's plane but past its edge, and off its plane: not on the face's surface
    // within coincidence is None; past the edge on the plane the surface's foot is there.
    assert_eq!(at(c.faces.top, p(5.0, 5.0, 11.0)), None);
    let n = at(c.faces.sides[1], p(10.0, 5.0, 5.0)).unwrap();
    assert!((n - v(1.0, 0.0, 0.0)).length() < 1e-12, "{n:?}");
}

/// The pin's `line_meeting` test of `distance_across_surface`.
#[test]
fn a_distance_across_a_surface_is_along_the_point_s_offset_or_plain_on_it() {
    let across = distance_across_surface(p(0.0, 0.0, 1.0), Point3::ORIGIN, p(3.0, 0.0, 3.0));
    assert!((across - 2.0).abs() < 1e-12, "{across}");
    let o = Point3::ORIGIN;
    let plain = distance_across_surface(o, o, p(3.0, 4.0, 0.0));
    assert!((plain - 5.0).abs() < 1e-12, "{plain}");
}

fn axis(origin: [f64; 3], dir: [f64; 3], span: (f64, f64)) -> AxisSpan {
    AxisSpan {
        origin: Point3::new(origin[0], origin[1], origin[2]),
        dir: Vec3::new(dir[0], dir[1], dir[2]),
        span,
    }
}

/// The pin's `stretches_of_one_line_overlap_whatever_the_direction_sign`.
#[test]
fn stretches_of_one_line_overlap_whatever_the_direction_sign() {
    let a = axis([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], (-10.0, 0.0));
    // Reversed axis from z = 5: its 2..12 is z in -7..3.
    let b = axis([0.0, 0.0, 5.0], [0.0, 0.0, -1.0], (2.0, 12.0));
    let got = coaxial_overlap(&a, &b, 1e-6, 1e-9).unwrap();
    assert!((got - 7.0).abs() < 1e-9, "{got}");
    let got = coaxial_overlap(&b, &a, 1e-6, 1e-9).unwrap();
    assert!((got - 7.0).abs() < 1e-9, "{got}");
}

/// The pin's `apart_off_axis_or_tilted_is_nothing`; a direction that is none is refused here.
#[test]
fn apart_off_axis_or_tilted_is_nothing() {
    let a = axis([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], (-10.0, 0.0));
    let apart = axis([0.0, 0.0, 5.0], [0.0, 0.0, -1.0], (2.0, 4.0));
    let off = axis([1.0, 0.0, 5.0], [0.0, 0.0, -1.0], (2.0, 12.0));
    let tilted = axis([0.0, 0.0, 5.0], [0.01, 0.0, -1.0], (2.0, 12.0));
    for b in [apart, off, tilted] {
        assert_eq!(coaxial_overlap(&a, &b, 1e-6, 1e-9), Ok(0.0));
    }
    let none = axis([0.0, 0.0, 5.0], [0.0, 0.0, 0.0], (2.0, 12.0));
    assert_eq!(
        coaxial_overlap(&a, &none, 1e-6, 1e-9),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    let nan = axis([f64::NAN, 0.0, 5.0], [0.0, 0.0, 1.0], (2.0, 12.0));
    assert_eq!(
        coaxial_overlap(&a, &nan, 1e-6, 1e-9),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        coaxial_overlap(&a, &a, -1.0, 1e-9),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    );
}

/// Research 98 (PF2329 S3, `normal_on` and `face_square_level`): a face's normal is read
/// within the face's own accuracy over its middle and within an edge's own record only about
/// that edge, and a square face's level carries the face's own coincidence. The cube's top
/// edge along y = 0 records 1e-3: 5e-4 above the top's middle has no normal (the whole rim's
/// reach gave one), 5e-4 above that edge's middle has the top's, and the top's level
/// tolerance stays the plane's (it was the edge's 1e-3).
#[test]
fn a_face_s_normal_and_level_read_its_own_accuracy_not_its_edges_record() {
    let c = cube();
    let close = |a: f64, b: f64| (a - b).abs() < 1e-2;
    let edge = c
        .body
        .edges()
        .find(|e| {
            e.bounding_box()
                .is_some_and(|b| close(b.mid().y, 0.0) && close(b.mid().z, 10.0))
        })
        .expect("the top edge along y = 0");
    let mut d = c.body.edit();
    d.edge_mut(edge.id()).expect("edge").accuracy =
        Some(std::sync::Arc::new(scx_num::cert::Recorded {
            acc: scx_num::units::Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        }));
    let (body, _) = d.finish(&Document::default()).unwrap();
    assert!(
        body.face(c.faces.top)
            .and_then(scx_brep::Face::rim_accuracy)
            .is_some_and(|a| a.length().mm() >= 1e-3),
        "the top's rim holds the edge's record"
    );
    let at = |q| {
        face_normal_at(
            &body,
            c.faces.top,
            q,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert_eq!(at(p(5.0, 5.0, 10.0 + 5e-4)), None);
    let n = at(p(5.0, 0.0, 10.0 + 5e-4)).unwrap();
    assert!((n - v(0.0, 0.0, 1.0)).length() < 1e-12, "{n:?}");
    let level = face_square_level(
        &body,
        c.faces.top,
        v(0.0, 0.0, 1.0),
        p(5.0, 5.0, 0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(level.tolerance < 1e-4, "{level:?}");
}
