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
    face_normal_at, face_plane_normal, face_plane_within, face_square_level, levels_along,
    material_sides_at,
};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_testkit::bodies::made::{block, cone, cylinder};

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
    assert!(
        (normal.unwrap() - v(0.0, 0.0, 1.0)).length() < 1e-12,
        "{normal:?}"
    );
    let ClassifiedPoint::On { face, normal } = got[3] else {
        panic!("{:?}", got[3]);
    };
    assert_eq!(face, c.faces.sides[0]);
    assert!(
        (normal.unwrap() - v(0.0, -1.0, 0.0)).length() < 1e-12,
        "{normal:?}"
    );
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

/// A cone's apex is on its wall with no normal there; the points beside it keep their answers.
#[test]
fn a_point_at_a_cones_apex_is_on_its_wall_with_no_normal() {
    let mm = Length::from_mm;
    let c = cone(
        &Frame::WORLD,
        [mm(3.0), mm(0.0)],
        mm(5.0),
        &Document::default(),
    )
    .unwrap();
    let pts = [p(0.0, 0.0, 2.0), p(0.0, 0.0, 5.0), p(0.0, 0.0, 6.0)];
    for face in [None, Some(NormalFace::Face(c.faces.wall))] {
        let got =
            classify_with_normals(&c.body, &pts, face, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
        assert_eq!(got[0], ClassifiedPoint::Inside, "{face:?}");
        assert_eq!(
            got[1],
            ClassifiedPoint::On {
                face: c.faces.wall,
                normal: None
            },
            "{face:?}"
        );
        assert_eq!(got[2], ClassifiedPoint::Outside, "{face:?}");
    }
}

/// A point off a block's corner along (-1, -1, 0), square to the bottom: within the corner's
/// box band (0.9 of the zone along each axis) but 1.27 zones off the bottom's plane. It is on the
/// corner, and on a side face with that face's normal; the bottom, asked for, does not hold it,
/// which is refused and is not a bottom with no normal there.
#[test]
fn a_face_at_the_points_vertex_that_misses_the_point_is_refused() {
    let mm = Length::from_mm(10.0);
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(1.0, 1.0, 0.0), v(0.0, 0.0, 1.0)).unwrap();
    let c = block(&frame, [mm, mm, mm], &Document::default()).unwrap();
    let off = 0.9 * c.body.resolution().zone().mm();
    let at = [p(-off, -off, 0.0)];
    let classify =
        |face| classify_with_normals(&c.body, &at, face, &mut Budget::unlimited(), &Stop::new());
    let ClassifiedPoint::On {
        face,
        normal: Some(n),
    } = classify(None).unwrap()[0]
    else {
        panic!("not on a side");
    };
    assert!(face != c.faces.bottom && n.dot(v(1.0, 1.0, 0.0)).abs() < 1e-12);
    assert_eq!(
        classify(Some(NormalFace::Face(c.faces.bottom))),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Face(c.faces.bottom)
        }))
    );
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

/// A net 0.1 wide that waves 4e-6 off z = 3, within the resolution, so that its normal turns by 8e-5 at
/// its sides. Every point of it is within the resolution of the plane it is read as, which is
/// level to that over its width; one that waves by 1e-3 lies in none.
#[test]
fn a_net_that_waves_within_the_resolution_lies_in_the_plane_it_is_read_as() {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let on = |off: f64| {
        let points = (0..9_i32)
            .map(|k| {
                let (i, j) = (k / 3, k % 3);
                let lift = if i == 1 || j == 1 { off } else { 0.0 };
                [0.05 * f64::from(i), 0.05 * f64::from(j), 3.0 + lift]
            })
            .collect();
        let net = Net::new(3, 3, points).unwrap();
        let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let surface = scx_surface::Surface::Nurbs(std::sync::Arc::new(net.clone()));
        let loops = box_loops(&net.domain()).unwrap();
        let mut budget = Budget::unlimited();
        let body = iso_sheet(
            &surface,
            &net,
            loops,
            true,
            &mut budget,
            Document::default(),
        )
        .unwrap()
        .0;
        let face = body.faces().next().unwrap().id();
        let plane = face_plane_within(&body, face, &mut budget, &Stop::new()).unwrap();
        (surface, plane)
    };
    let (surface, plane) = on(4e-6);
    let plane = plane.unwrap();
    let z = Vec3::from(plane.z());
    assert!(z.cross(v(0.0, 0.0, 1.0)).length() * 0.1 < 1e-5, "{z:?}");
    for k in 0..121 {
        let uv = Point2::new(0.1 * f64::from(k / 11), 0.1 * f64::from(k % 11));
        let off = (surface.point(uv) - plane.origin()).dot(z);
        assert!(off.abs() <= 1e-5, "{uv:?}: {off}");
    }
    assert!(on(1e-3).1.is_none());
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

/// The plane may be given by two directions nearly along one line: the body is moved by a rigid
/// map all the same, so a cylinder stays one and its levels are as tight as in any other plane.
#[test]
fn a_cylinder_s_levels_are_as_tight_in_a_plane_of_two_near_directions() {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let cy = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &d).unwrap();
    // A normal beside no axis, and two square directions in its plane: the cylinder reaches
    // 5 sin out each side of its axis's span [0, 10 cos], for the angle from z to the normal.
    let n = v(0.48, 0.6, 0.64).normalized().unwrap().as_vec();
    let e = n.cross(v(0.0, 1.0, 0.0)).normalized().unwrap().as_vec();
    let f = n.cross(e);
    let (top, out) = (10.0 * n.z, 5.0 * (1.0 - n.z * n.z).sqrt());
    for turn in [0.3, 0.7, 1.1, 2.0] {
        let (sin, cos) = scx_num::fmath::sin_cos(turn);
        let (x, side) = (e * cos + f * sin, f * cos - e * sin);
        for lean in [1.0, 1e-2, 1e-4, 1e-6, 1e-8] {
            let got = levels_along(&cy.body, Point3::ORIGIN, x, x + side * lean, &mut cx).unwrap();
            assert!(encloses(got, [-out, top + out]), "{turn} {lean}: {got:?}");
        }
    }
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

/// SolidCraft's hole at a cone's apex (`a_hole_at_a_cone_apex_beside_another_bodys_face_is_accepted`):
/// the apex has no normal, nor has a point a rounding off it, whose foot's evaluated normal
/// points along the wall but whose exact one is not proved anywhere near it (the pin's
/// `query::normal::certify`, refusing a bound not below 1). Partway up the wall the normal
/// is the wall's.
#[test]
fn a_cone_s_apex_and_a_rounding_off_it_have_no_normal() {
    let mm = Length::from_mm;
    let c = cone(
        &Frame::WORLD,
        [mm(5.0), mm(0.0)],
        mm(10.0),
        &Document::default(),
    )
    .unwrap();
    let at = |q| {
        face_normal_at(
            &c.body,
            c.faces.wall,
            q,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert_eq!(at(p(0.0, 0.0, 10.0)), None);
    assert_eq!(at(p(8.881_784_197_001_252e-16, 0.0, 10.0)), None);
    let n = at(p(2.5, 0.0, 5.0)).unwrap();
    let s = 5.0_f64.sqrt();
    assert!((n - v(2.0 / s, 0.0, 1.0 / s)).length() < 1e-12, "{n:?}");
}

/// A ball's poles have its normal, the axis out of the material, as the pin's exact sphere
/// normal (radius out to the point) proves it, though `S_u x S_v` vanishes there (PF4735,
/// SolidCraft's thicken of a cap to its centre: "no normal on the sheet's first face"); so
/// has a point a rounding off a pole, and one on the equator is radial.
#[test]
fn a_ball_s_poles_have_the_axis_as_their_normal() {
    let c = scx_testkit::bodies::made::sphere(
        &Frame::WORLD,
        Length::from_mm(5.0),
        &Document::default(),
    )
    .unwrap();
    let at = |q| {
        face_normal_at(
            &c.body,
            c.faces.face,
            q,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap_or_else(|| panic!("no normal at {q:?}"))
    };
    for (q, want) in [
        (p(0.0, 0.0, 5.0), v(0.0, 0.0, 1.0)),
        (p(0.0, 0.0, -5.0), v(0.0, 0.0, -1.0)),
        (p(8.881_784_197_001_252e-16, 0.0, 5.0), v(0.0, 0.0, 1.0)),
        (p(0.0, 5.0, 0.0), v(0.0, 1.0, 0.0)),
    ] {
        let n = at(q);
        assert!((n - want).length() < 1e-12, "{q:?}: {n:?}");
    }
}
