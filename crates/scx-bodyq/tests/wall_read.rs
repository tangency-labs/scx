// Written for solidcorex. Apache-2.0.
//! Walls between two faces of a body (pin row PF4587, slice 2): the pin's
//! `surface::offset_wall_tests` cases for `medial_ball` and `analytic_thickness`, and its
//! `query::offset_wall_tests` for `read_wall`, `wall_candidates`, `wall_holds` and
//! `ball_clear_of`, on bodies made here: a plate, a wedge, a hemispherical bowl, a tube, a
//! block with a void, a plate with a hole. Every expected value is the body's own size or a
//! closed form; none is read from a run.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_bodyq::{
    BodyqError, MAX_FIELD, Relation, Side, WallLimits, analytic_thickness, ball_clear_of,
    medial_ball, offset_relation, offset_wall_holds, offset_walls, read_wall, wall_candidates,
    wall_side,
};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Draft, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::bodies::made::{Hole, Span, bowl, extrude, plate};
use scx_testkit::bodies::{Kind, generate};

const LIMITS: WallLimits = WallLimits {
    min_thickness: 0.1,
    max_thickness: 10.0,
    max_draft_degrees: 10.0,
    slack: 1e-6,
    tolerance: 0.05,
    tolerance_share: 0.01,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// [`offset_relation`] with work to spare and no stop.
fn relate(
    a: &Side<'_>,
    b: &Side<'_>,
    thickness: f64,
    budget: f64,
    coincidence: f64,
) -> Result<Relation, BodyqError> {
    offset_relation(
        a,
        b,
        thickness,
        budget,
        coincidence,
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
}

fn frame_at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn budget() -> Budget {
    Budget::new(u64::MAX)
}

fn res() -> Resolution {
    Document::default().resolution()
}

/// A `size` plate `thickness` thick on z = 0, with `holes`: (the plate, its top, its bottom).
fn slab(size: [f64; 2], thickness: f64, holes: &[Hole]) -> (Brep, FaceId, FaceId) {
    let doc = Document::default();
    let m = plate(&frame_at(Point3::ORIGIN), size, mm(thickness), holes, &doc).unwrap();
    (m.body, m.faces.end, m.faces.start)
}

fn side(b: &Brep, f: FaceId) -> Side<'_> {
    wall_side(b, f).unwrap().unwrap()
}

/// The uv of `p` on `s`'s surface.
fn uv_of(s: &Side<'_>, p: Point3) -> Point2 {
    s.surface
        .invert(p, None, None, &mut budget(), &Stop::new())
        .unwrap()
        .into_foot()
        .at
}

fn read(b: &Brep, fa: FaceId, fb: FaceId, limits: &WallLimits) -> scx_bodyq::WallReading {
    read_wall(b, fa, fb, limits, &mut budget(), &Stop::new())
        .unwrap()
        .unwrap()
}

/// A 10 × 10 plate 3 thick: the ball at any point of its bottom is 1.5, straight across.
#[test]
fn two_planes_straight_apart_give_a_ball_of_half_the_gap() {
    let (b, top, bottom) = slab([10.0, 10.0], 3.0, &[]);
    let (st, sb) = (side(&b, top), side(&b, bottom));
    let uv = uv_of(&sb, Point3::new(2.5, 7.5, 0.0));
    let stop = Stop::new();
    let ball = medial_ball(
        &sb,
        uv,
        &st,
        st.domain.mid(),
        10.0,
        1e-9,
        &mut budget(),
        &stop,
    )
    .unwrap()
    .unwrap();
    assert!((ball.radius - 1.5).abs() <= 1e-12, "{ball:?}");
    assert!((ball.centre - Point3::new(2.5, 7.5, 1.5)).length() <= 1e-12);
    assert!((ball.opposed + 1.0).abs() <= 1e-12);
    assert!(ball.square);
    // too short a reach finds no face across
    let short = medial_ball(
        &sb,
        uv,
        &st,
        st.domain.mid(),
        1.0,
        1e-9,
        &mut budget(),
        &stop,
    );
    assert!(short.unwrap().is_none());
}

/// A wedge: its floor at z = 0 and its roof rising with slope 0.2 from z = 3. At a point of
/// the floor whose chord up to the roof is `L`, the ball tangent to both has
/// `r = L cos θ / (1 + cos θ)`.
#[test]
fn a_tilted_plane_gives_the_bisectors_ball() {
    let doc = Document::default();
    // the profile in world (x, z), extruded along -y
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at = |x: f64, y: f64| Point2::new(x, y);
    let corners = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 5.0), at(0.0, 3.0)];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let m = extrude(&region, &frame, Span::new(mm(0.0), mm(10.0)), &doc).unwrap();
    let (floor, roof) = (m.faces.walls[0][0], m.faces.walls[0][2]);
    let (sf, sr) = (side(&m.body, floor), side(&m.body, roof));
    let uv = uv_of(&sf, Point3::new(5.0, -5.0, 0.0));
    let ball = medial_ball(
        &sf,
        uv,
        &sr,
        sr.domain.mid(),
        10.0,
        1e-9,
        &mut budget(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let l = 3.0 + 0.2 * 5.0;
    let cos = 1.0 / (1.0_f64 + 0.04).sqrt();
    assert!(
        (ball.radius - l * cos / (1.0 + cos)).abs() <= 1e-10,
        "{ball:?}"
    );
    assert!((ball.opposed + cos).abs() <= 1e-12);
}

/// A hemispherical bowl, outside radius 20 and inside 18 about (1, 2, 3): every ball is 1, its
/// centre on the sphere of radius 19; the closed form names the wall 2 thick, exactly.
#[test]
fn concentric_spheres_give_balls_on_the_mean_sphere() {
    let doc = Document::default();
    let centre = Point3::new(1.0, 2.0, 3.0);
    let m = bowl(&frame_at(centre), mm(18.0), mm(20.0), &doc).unwrap();
    let (so, si) = (side(&m.body, m.faces.outside), side(&m.body, m.faces.seat));
    let d = so.domain;
    for (s, t) in [(0.3, 0.5), (0.9, 0.2), (0.6, 0.8)] {
        let uv = Point2::new(d.x_min() + s * d.x_length(), d.y_min() + t * d.y_length());
        // the search on the seat is local (the pin's): seeded, as the pin's test seeds it, at
        // the seat's point across from uv
        let across = uv_of(&si, so.surface.point(uv));
        let ball = medial_ball(&so, uv, &si, across, 5.0, 1e-9, &mut budget(), &Stop::new())
            .unwrap()
            .unwrap();
        assert!((ball.radius - 1.0).abs() <= 1e-10, "{ball:?}");
        assert!(((ball.centre - centre).length() - 19.0).abs() <= 1e-10);
    }
    let zone = res().zone().mm();
    let near = scx_bodyq::Near::new(mm(zone), mm(40.0)).unwrap();
    assert_eq!(analytic_thickness(so.surface, si.surface, &near), Some(2.0));
    assert_eq!(
        relate(&so, &si, 2.0, 0.1, zone).unwrap(),
        Relation::Exact {
            thickness: 2.0,
            bound: 0.0
        }
    );
    // off centre: not an offset of the other
    let sphere =
        |c: Point3| Surface::Sphere(Sphere::new(frame_at(c), mm(18.0), Sense::Reversed).unwrap());
    let moved = sphere(Point3::new(1.5, 2.0, 3.0));
    assert_eq!(analytic_thickness(so.surface, &moved, &near), None);
    // 5e-6 off centre, within the coincidence: still the closed form, its bound the centres'
    // distance
    let nudged = sphere(Point3::new(1.0 + 5e-6, 2.0, 3.0));
    let sn = Side {
        surface: &nudged,
        ..si
    };
    match relate(&so, &sn, 2.0, 0.1, zone).unwrap() {
        Relation::Exact { thickness, bound } => {
            assert!((thickness - 2.0).abs() < 1e-12);
            assert!((bound - 5e-6).abs() < 1e-9, "{bound}");
        }
        other => panic!("{other:?}"),
    }
}

/// Coaxial cones of one half-angle α, radii 10 and 12 at the origin, are `2 cos α` apart;
/// another half-angle is not an offset. Tori of one centre, axis and major radius are
/// `|r_a - r_b|` apart; another major radius is not.
#[test]
fn coaxial_cones_and_tori_of_one_ring_are_offsets_in_closed_form() {
    let near = scx_bodyq::Near::new(mm(res().zone().mm()), mm(100.0)).unwrap();
    let alpha = PI / 6.0;
    let cone = |r: f64, half: f64| {
        Surface::Cone(Cone::new(frame_at(Point3::ORIGIN), mm(r), half, Sense::Forward).unwrap())
    };
    let t = analytic_thickness(&cone(10.0, alpha), &cone(12.0, alpha), &near).unwrap();
    assert!((t - 2.0 * alpha.cos()).abs() <= 1e-12, "{t}");
    assert_eq!(
        analytic_thickness(&cone(10.0, alpha), &cone(12.0, alpha + 0.1), &near),
        None
    );
    let torus = |major: f64, minor: f64| {
        Surface::Torus(
            Torus::new(
                frame_at(Point3::ORIGIN),
                mm(major),
                mm(minor),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    assert_eq!(
        analytic_thickness(&torus(30.0, 8.0), &torus(30.0, 6.0), &near),
        Some(2.0)
    );
    assert_eq!(
        analytic_thickness(&torus(30.0, 8.0), &torus(31.0, 6.0), &near),
        None
    );
}

/// A 20 × 20 plate 2 thick is one wall, 2 thick everywhere, its balls' centres on z = 1, an
/// offset wall in closed form.
#[test]
fn a_plate_is_one_wall_its_thickness_exact() {
    let (b, top, bottom) = slab([20.0, 20.0], 2.0, &[]);
    let r = read(&b, top, bottom, &LIMITS);
    assert!(r.whole(), "{r:?}");
    for t in r.thickness.unwrap() {
        assert!((t - 2.0).abs() < 1e-9, "{t}");
    }
    assert_eq!(r.blocked, None);
    assert_eq!(r.holes, [0, 0]);
    assert!(!r.field.is_empty() && r.field.len() <= MAX_FIELD);
    assert!(
        r.field
            .iter()
            .all(|(c, t)| (c.z - 1.0).abs() < 1e-9 && (t - 2.0).abs() < 1e-9)
    );
    // the share: 1% of 2 is below the 0.05 cap
    assert!((r.tolerance - 0.02).abs() < 1e-12, "{}", r.tolerance);
    match r.relation {
        Relation::Exact { thickness, bound } => {
            assert!((thickness - 2.0).abs() < 1e-9 && bound <= 0.0);
        }
        other => panic!("{other:?}"),
    }
    let [a, c] = r.sides;
    assert!(
        a.interior > 0 && a.edges > 0 && c.interior > 0 && c.edges > 0,
        "{r:?}"
    );
    assert_eq!(r.unproved_balls, 0);
    assert!(matches!(
        r.basis,
        scx_num::cert::Basis::Sampled {
            owed: scx_num::cert::Owed::WallReading
        }
    ));
}

/// A plate's top and one of its sides are square to each other: no wall.
#[test]
fn two_faces_square_to_each_other_are_no_wall() {
    let doc = Document::default();
    let m = plate(&frame_at(Point3::ORIGIN), [20.0, 20.0], mm(2.0), &[], &doc).unwrap();
    let r = read(&m.body, m.faces.end, m.faces.walls[0][0], &LIMITS);
    assert!(!r.whole());
    assert_eq!(r.thickness, None);
    assert_eq!(r.relation, Relation::Unproved);
    assert_eq!(r.sides[0].met + r.sides[1].met, 0, "{r:?}");
}

/// A tube, outside radius 10 and bore 8, 20 long: one wall 2 thick between its cylinders,
/// the balls' centres on the cylinder of radius 9.
#[test]
fn a_tube_is_one_wall_between_its_cylinders() {
    let doc = Document::default();
    let o = Point2::new(0.0, 0.0);
    let region = Region::new(
        vec![Segment::circle(o, 10.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 8.0, Sense::Reversed)]],
        doc.resolution(),
    )
    .unwrap();
    let m = extrude(
        &region,
        &frame_at(Point3::ORIGIN),
        Span::new(mm(0.0), mm(20.0)),
        &doc,
    )
    .unwrap();
    let (outer, bore) = (m.faces.walls[0][0], m.faces.walls[1][0]);
    let r = read(&m.body, outer, bore, &LIMITS);
    let [mean, least, most] = r.thickness.unwrap();
    for t in [mean, least, most] {
        assert!((t - 2.0).abs() < 1e-6, "{r:?}");
    }
    assert_eq!(r.blocked, None);
    assert!(
        r.field
            .iter()
            .all(|(c, _)| ((c.x * c.x + c.y * c.y).sqrt() - 9.0).abs() < 1e-6)
    );
    assert!(r.whole(), "{r:?}");
    assert!(
        matches!(r.relation, Relation::Exact { thickness, .. } if (thickness - 2.0).abs() < 1e-9),
        "{r:?}"
    );
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A block `[0, 3]^3` round a void `[1, 2]^3`: the void's faces lie between its top and its
/// bottom, so their wall is blocked.
#[test]
fn a_void_inside_a_block_blocks_its_wall() {
    let b = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let flat = |z: f64| {
        b.faces()
            .find(|f| {
                let e = f.bounding_box().unwrap();
                (e.z_min() - z).abs() < 1e-4 && (e.z_max() - z).abs() < 1e-4
            })
            .unwrap()
            .id()
    };
    let (top, bottom) = (flat(3.0), flat(0.0));
    let r = read(&b, top, bottom, &LIMITS);
    let (_, at) = r.blocked.unwrap();
    assert!(
        (1.0..=2.0).contains(&at.x) && (1.0..=2.0).contains(&at.y),
        "{at:?}"
    );
    assert!(!r.whole());
    assert_eq!(r.relation, Relation::Unproved);
}

/// A plate's top and bottom are candidates within a reach of 3; its sides, 20 apart, are not.
#[test]
fn a_plates_top_and_bottom_are_candidates_and_far_faces_are_not() {
    let doc = Document::default();
    let m = plate(&frame_at(Point3::ORIGIN), [20.0, 20.0], mm(2.0), &[], &doc).unwrap();
    let faces: Vec<FaceId> = m.body.faces().map(|f| f.id()).collect();
    let at = |f: FaceId| faces.iter().position(|g| *g == f).unwrap();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let pairs = wall_candidates(&m.body, &faces, 3.0, &mut cx).unwrap();
    let (i, j) = (at(m.faces.end), at(m.faces.start));
    assert!(pairs.contains(&[i.min(j), i.max(j)]), "{pairs:?}");
    assert!(pairs.iter().all(|[p, q]| p < q));
    let x_side = |x: f64| {
        faces
            .iter()
            .position(|f| {
                let e = m.body.face(*f).unwrap().bounding_box().unwrap();
                (e.x_min() - x).abs() < 1e-4 && (e.x_max() - x).abs() < 1e-4
            })
            .unwrap()
    };
    let (l, r) = (x_side(0.0), x_side(20.0));
    assert!(!pairs.contains(&[l.min(r), l.max(r)]), "{pairs:?}");
    assert!(wall_candidates(&m.body, &faces, f64::NAN, &mut cx).is_err());
    assert!(wall_candidates(&m.body, &faces, -1.0, &mut cx).is_err());
}

#[test]
fn points_inside_a_plate_lie_in_its_wall_and_points_outside_do_not() {
    let (b, top, bottom) = slab([20.0, 20.0], 2.0, &[]);
    let faces = [top, bottom];
    let holds = |t: f64, points: &[Point3], s: f64| {
        offset_wall_holds(&b, faces, t, points, s, &mut budget(), &Stop::new())
    };
    let inside = [Point3::new(10.0, 10.0, 1.0), Point3::new(3.0, 17.0, 0.5)];
    assert!(holds(2.0, &inside, 1e-6).unwrap());
    let above = [Point3::new(10.0, 10.0, 1.0), Point3::new(10.0, 10.0, 5.0)];
    assert!(!holds(2.0, &above, 1e-6).unwrap());
    // beside the plate, between its planes: 5 past its side, more than a wall's thickness
    assert!(!holds(2.0, &[Point3::new(25.0, 10.0, 1.0)], 1e-6).unwrap());
    // on its side face, at the rim: in the wall
    assert!(holds(2.0, &[Point3::new(20.0, 10.0, 1.0)], 1e-6).unwrap());
    assert!(holds(2.0, &[], 1e-6).unwrap());
    for (t, s) in [
        (0.0, 1e-6),
        (f64::NAN, 1e-6),
        (2.0, 0.0),
        (2.0, f64::INFINITY),
    ] {
        assert!(holds(t, &inside, s).is_err(), "{t} {s}");
    }
}

/// A plate 2 thick with a hole 8 across: the hole's centre, halfway up, lies over the
/// opening, 4 from the material, so not in the wall; the wall is whole, each face's hole
/// across from the other's.
#[test]
fn a_point_over_an_opening_wider_than_the_wall_is_not_in_it() {
    let hole = Hole {
        centre: [10.0, 10.0],
        radius: 4.0,
    };
    let (b, top, bottom) = slab([20.0, 20.0], 2.0, &[hole]);
    let holds = |p: Point3| {
        offset_wall_holds(
            &b,
            [top, bottom],
            2.0,
            &[p],
            1e-6,
            &mut budget(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(!holds(Point3::new(10.0, 10.0, 1.0)));
    assert!(holds(Point3::new(2.0, 2.0, 1.0)));
    let r = read(&b, top, bottom, &LIMITS);
    assert_eq!(r.holes, [1, 1]);
    assert!(r.whole(), "{r:?}");
}

#[test]
fn hostile_limits_and_one_face_twice_are_refused() {
    let (b, top, bottom) = slab([20.0, 20.0], 2.0, &[]);
    let run = |fa: FaceId, fb: FaceId, l: &WallLimits| {
        read_wall(&b, fa, fb, l, &mut budget(), &Stop::new())
    };
    assert!(matches!(
        run(top, top, &LIMITS),
        Err(BodyqError::Refused(_))
    ));
    let bad = [
        WallLimits {
            min_thickness: -1.0,
            ..LIMITS
        },
        WallLimits {
            max_thickness: 0.0,
            ..LIMITS
        },
        WallLimits {
            min_thickness: 20.0,
            ..LIMITS
        },
        WallLimits {
            max_draft_degrees: 90.0,
            ..LIMITS
        },
        WallLimits {
            slack: 0.0,
            ..LIMITS
        },
        WallLimits {
            tolerance: f64::NAN,
            ..LIMITS
        },
        WallLimits {
            tolerance_share: -0.1,
            ..LIMITS
        },
    ];
    for limits in bad {
        assert!(run(top, bottom, &limits).is_err(), "{limits:?}");
    }
}

/// The ball halfway through a plate is proved clear of the face across; the same centre with
/// a radius past the gap is not.
#[test]
fn a_ball_in_a_plate_is_proved_clear_of_the_face_across() {
    let (b, top, bottom) = slab([20.0, 20.0], 2.0, &[]);
    let (st, sb) = (side(&b, top), side(&b, bottom));
    let ball = medial_ball(
        &st,
        st.domain.mid(),
        &sb,
        sb.domain.min(),
        10.0,
        1e-9,
        &mut budget(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!((ball.radius - 1.0).abs() < 1e-9 && ball.square, "{ball:?}");
    assert!(ball_clear_of(&ball, &sb, 1e-6));
    let too_big = scx_bodyq::Ball {
        radius: 1.5,
        ..ball
    };
    assert!(!ball_clear_of(&too_big, &sb, 1e-6));
}

/// The walls of a plate: its top and bottom read whole, every pair once with the lower index
/// first; a face listed twice is refused.
#[test]
fn a_plates_walls_hold_its_top_and_bottom() {
    let doc = Document::default();
    let m = plate(&frame_at(Point3::ORIGIN), [20.0, 20.0], mm(2.0), &[], &doc).unwrap();
    let faces: Vec<FaceId> = m.body.faces().map(|f| f.id()).collect();
    let at = |f: FaceId| faces.iter().position(|g| *g == f).unwrap();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let walls = offset_walls(&m.body, &faces, &[m.faces.end], &LIMITS, &mut cx).unwrap();
    let (i, j) = (at(m.faces.end), at(m.faces.start));
    let pair = walls
        .iter()
        .find(|w| w.pair == [i.min(j), i.max(j)])
        .unwrap();
    let r = pair.reading.as_ref().unwrap();
    assert!(r.whole(), "{r:?}");
    // every pair holds the top
    assert!(walls.iter().all(|w| w.pair.contains(&i)));
    // the top's sides are square to it: none whole
    assert_eq!(
        walls
            .iter()
            .filter(|w| w.reading.as_ref().is_ok_and(scx_bodyq::WallReading::whole))
            .count(),
        1
    );
    let twice = [faces[0], faces[0]];
    assert!(offset_walls(&m.body, &twice, &[], &LIMITS, &mut cx).is_err());
}

/// t2's wedge (review 1218zz10): the profile (0, 0), (11, 0), (10, 3), (0, 2) in (x, z),
/// extruded 10 along -y, read floor against roof with the largest thickness 3. The floor's
/// last grid column (x = 10.676...) lies past the roof's end (x = 10): its ball, searched
/// within the roof's uv box, is held at the roof's edge, not square, and meets as a rim
/// crossed at a slant (no thickness). The whole-surface foot touched the roof's plane square
/// past its end with a ball 3.06 across and counted those 17 points too thick.
#[test]
fn a_floor_running_past_the_roofs_end_meets_it_at_the_rim() {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at = |x: f64, y: f64| Point2::new(x, y);
    let corners = [at(0.0, 0.0), at(11.0, 0.0), at(10.0, 3.0), at(0.0, 2.0)];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let m = extrude(&region, &frame, Span::new(mm(0.0), mm(10.0)), &doc).unwrap();
    let (floor, roof) = (m.faces.walls[0][0], m.faces.walls[0][2]);
    let limits = WallLimits {
        max_thickness: 3.0,
        ..LIMITS
    };
    let r = read(&m.body, floor, roof, &limits);
    let f = r.sides[0];
    assert_eq!((f.interior, f.met, f.too_thick), (289, 289, 0), "{f:?}");
    assert!(r.whole(), "{r:?}");
    // the held balls were searched again (the pin's retry), and say so
    assert!(f.reseeded > 0);
    assert_eq!(r.retried(), Some(scx_num::cert::Owed::PinRetry));
}

/// Two planes whose patches lie far from their frames' origins (t2's probe, review
/// 1218zz10): the floor z = 0 and a roof through (0, 0, 2) leaning 1e-7 along x, both read
/// over u in [100000, 100010]. The gap there is 2.0100005, not the 2 at the origin; the
/// closed form is read over the patches, and every point of either lies within its bound of
/// its thickness from the other. The same patches with their frames moved to them read alike.
#[test]
fn an_offset_bound_is_read_over_the_patches_not_at_the_origins() {
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let lean = Vec3::new(-1e-7, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let floor_at = |o: Point3| Surface::Plane(Plane::new(Frame::new(o, Vec3::Z, x).unwrap()));
    let roof_at = |o: Point3| Surface::Plane(Plane::new(Frame::new(o, lean, x).unwrap()));
    let roof_z = |x: f64| 2.0 + 1e-7 * x;
    let box_of = |u0: f64| {
        scx_num::extent2d::Extent2d::from_corners(
            Point2::new(u0, 0.0),
            Point2::new(u0 + 10.0, 10.0),
        )
        .unwrap()
    };
    let check = |floor: &Surface, roof: &Surface, u0: f64| {
        let (sf, sr) = (
            Side {
                face: bottom,
                surface: floor,
                domain: box_of(u0),
                outward: -1.0,
            },
            Side {
                face: top,
                surface: roof,
                domain: box_of(u0),
                outward: 1.0,
            },
        );
        let Relation::Exact { thickness, bound } =
            relate(&sf, &sr, 2.0100004999999896, 0.04, 1e-5).unwrap()
        else {
            panic!("not exact");
        };
        assert!(bound < 1e-5, "{bound}");
        // every corner of either patch: its distance from the other plane
        let n = lean * (1.0 / lean.length());
        for s in [0.0, 10.0] {
            for t in [0.0, 10.0] {
                let p = floor.point(Point2::new(u0 + s, t));
                let q = roof.point(Point2::new(u0 + s, t));
                let from_floor = (p - Point3::new(0.0, 0.0, 2.0)).dot(n).abs();
                let from_roof = q.z;
                for d in [from_floor, from_roof] {
                    assert!((d - thickness).abs() <= bound, "{d} {thickness} {bound}");
                }
            }
        }
        thickness
    };
    let far = check(
        &floor_at(Point3::ORIGIN),
        &roof_at(Point3::new(0.0, 0.0, 2.0)),
        100_000.0,
    );
    assert!((far - roof_z(100_005.0)).abs() <= 1e-6, "{far}");
    // the same patches, their frames moved onto them
    let moved = check(
        &floor_at(Point3::new(100_000.0, 0.0, 0.0)),
        &roof_at(Point3::new(100_000.0, 0.0, roof_z(100_000.0))),
        0.0,
    );
    assert!((moved - far).abs() <= 1e-9, "{moved} {far}");
}

/// Two cylinders, radii 10 and 12, whose axes part by 1e-7 rad at the origin, read over
/// heights [100000, 100010]: there the axes lie 0.01 apart, and the wall runs from 1.99 to
/// 2.01 thick round the tube. No bound below that departure is claimed.
#[test]
fn a_leaning_tube_far_up_its_axis_claims_no_tighter_bound_than_its_lean() {
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let cyl = |axis: Vec3, r: f64, sense: Sense| {
        Surface::Cylinder(
            Cylinder::new(Frame::new(Point3::ORIGIN, axis, x).unwrap(), mm(r), sense).unwrap(),
        )
    };
    let (inner, outer) = (
        cyl(Vec3::Z, 10.0, Sense::Reversed),
        cyl(Vec3::new(1e-7, 0.0, 1.0), 12.0, Sense::Forward),
    );
    let domain = scx_num::extent2d::Extent2d::from_corners(
        Point2::new(0.0, 100_000.0),
        Point2::new(2.0 * PI, 100_010.0),
    )
    .unwrap();
    let (si, so) = (
        Side {
            face: bottom,
            surface: &inner,
            domain,
            outward: 1.0,
        },
        Side {
            face: top,
            surface: &outer,
            domain,
            outward: 1.0,
        },
    );
    match relate(&si, &so, 2.0, 0.04, 1e-5).unwrap() {
        Relation::Unproved => {}
        Relation::Exact { bound, .. } => assert!(bound >= 0.0099, "{bound}"),
        other => panic!("{other:?}"),
    }
}

/// Two whole turns of cone, `outer` and `inner`, read over `v` spans, as the two sides of a
/// wall (outward +1 and -1): the relation [`offset_relation`] gives at `thickness`.
fn cone_relation(
    outer: (&Surface, [f64; 2]),
    inner: (&Surface, [f64; 2]),
    thickness: f64,
) -> Relation {
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let span = |v: [f64; 2]| {
        scx_num::extent2d::Extent2d::from_corners(Point2::new(0.0, v[0]), Point2::new(1.0, v[1]))
            .unwrap()
    };
    let (so, si) = (
        Side {
            face: top,
            surface: outer.0,
            domain: span(outer.1),
            outward: 1.0,
        },
        Side {
            face: bottom,
            surface: inner.0,
            domain: span(inner.1),
            outward: -1.0,
        },
    );
    relate(&so, &si, thickness, 0.04, 1e-5).unwrap()
}

fn cone_on(frame_z: Vec3, r: f64, half: f64, sense: Sense) -> Surface {
    let f = Frame::new(Point3::ORIGIN, frame_z, Vec3::X).unwrap();
    Surface::Cone(Cone::new(f, mm(r), half, sense).unwrap())
}

/// t2's reversed cone (review 1218zz18): the outer cone 12 at z = 0 widening by `k` per mm
/// up, the inner 10 there on a frame z up, reversed, its stored slope `k` too: physically it
/// narrows going up, and the wall thickens by `2 k` per mm. Read along the frames' z the two
/// looked parallel and gave Exact 2 with bound 0; along the physical axes they are not.
/// The same inner cone on a frame z down is parallel to the outer, and is an offset wall.
#[test]
fn a_reversed_cone_is_read_along_its_physical_axis() {
    let up = Vec3::Z;
    for k in [0.001_f64, 0.002, 0.003] {
        let outer = cone_on(up, 12.0, k.atan(), Sense::Forward);
        let inner = cone_on(up, 10.0, k.atan(), Sense::Reversed);
        assert_eq!(
            cone_relation((&outer, [0.0, 10.0]), (&inner, [-10.0, 0.0]), 2.0),
            Relation::Unproved,
            "{k}"
        );
    }
    // the parallel pair: the inner's frame z down, so its physical axis is up
    let k: f64 = 0.1;
    let outer = cone_on(up, 12.0, k.atan(), Sense::Forward);
    let inner = cone_on(-up, 10.0, k.atan(), Sense::Reversed);
    let truth = 2.0 / (1.0 + k * k).sqrt();
    let Relation::Exact { thickness, bound } =
        cone_relation((&outer, [0.0, 10.0]), (&inner, [0.0, 10.0]), truth)
    else {
        panic!("not exact");
    };
    assert!((thickness - truth).abs() <= 1e-12, "{thickness}");
    assert!(bound <= 1e-12, "{bound}");
}

/// t2's apex control (review 1218zz18): two cones at 45° about z, 3 and 1 at z = 0, the wall
/// between them √2 thick. Read with the outer from z = -2.5, below the inner's apex at
/// z = -1: at (0.5, 0, -2.5) the outer's nearest point on the inner cone is the apex, √2.5
/// away, so the relation is not Exact. From z = -1.5 every point of the outer has its foot
/// on the inner's nappe (at z = -1.5 on radius 0.5, the foot is at radius 0.5 on the inner)
/// and the wall is √2 throughout: Exact.
#[test]
fn a_cone_read_past_the_others_apex_is_not_an_offset_wall() {
    let quarter = core::f64::consts::FRAC_PI_4;
    let outer = cone_on(Vec3::Z, 3.0, quarter, Sense::Forward);
    let inner = cone_on(Vec3::Z, 1.0, quarter, Sense::Forward);
    let root2 = 2f64.sqrt();
    assert_eq!(
        cone_relation((&outer, [-2.5, 3.0]), (&inner, [-0.99, 3.0]), root2),
        Relation::Unproved
    );
    let Relation::Exact { thickness, bound } =
        cone_relation((&outer, [-1.5, 3.0]), (&inner, [-0.99, 3.0]), root2)
    else {
        panic!("not exact");
    };
    assert!((thickness - root2).abs() <= 1e-12, "{thickness}");
    assert!(bound <= 1e-12, "{bound}");
}

/// The 18/20 bowl about the origin (t2's pole controls, review 1218zz10): a point of the
/// wall under the pole lies in it; a point over the missing upper hemisphere does not, and
/// asking is no error though the sphere faces' edges include a collapsed one at the pole.
#[test]
fn a_point_over_a_bowls_missing_half_is_not_in_its_wall() {
    let doc = Document::default();
    let m = bowl(&frame_at(Point3::ORIGIN), mm(18.0), mm(20.0), &doc).unwrap();
    let faces = [m.faces.outside, m.faces.seat];
    let holds =
        |p: Point3| offset_wall_holds(&m.body, faces, 2.0, &[p], 1e-6, &mut budget(), &Stop::new());
    assert_eq!(holds(Point3::new(0.0, 0.0, -19.0)), Ok(true));
    assert_eq!(holds(Point3::new(0.0, 0.0, 19.0)), Ok(false));
}

/// A search that does not settle is its point's typed reason, never the budget's: it is
/// Unsupported (`not_settled`), which [`offset_walls`] lists against its pair, not Exhausted,
/// which stops the whole reading.
#[test]
fn a_search_that_does_not_settle_is_unsupported_not_exhausted() {
    let (_, top, _) = slab([10.0, 10.0], 2.0, &[]);
    let e = BodyqError::Unsupported(scx_bodyq::BodyqUnsupported::NotSettled { face: top });
    assert_eq!(e.name(), "not_settled");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
}

// ---- PF4587 slice 3: the relation by definition (the pin's `defined_thickness`) ----

/// The aim the sheets below are fitted within, mm.
const AIM: f64 = 1e-6;

/// The unit parameter box.
fn unit() -> scx_num::extent2d::Extent2d {
    scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// The bicubic Bézier patch over `[0, 1]²` whose control points are `f` at the thirds (the
/// pin's `bezier`).
fn bezier(f: impl Fn(f64, f64) -> [f64; 3]) -> scx_nurbs_surface::NurbsSurface<3> {
    let k = || scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            points.push(f(f64::from(i) / 3.0, f64::from(j) / 3.0));
        }
    }
    let net = scx_nurbs_surface::Net::new(4, 4, points).unwrap();
    scx_nurbs_surface::NurbsSurface::new(k(), k(), net, None).unwrap()
}

/// The pin's wavy patch lifted by `dz`: `(40 u, 30 v, 6 u (1 - u) + 4 v² + dz)` at the thirds.
fn wavy(dz: f64) -> scx_nurbs_surface::NurbsSurface<3> {
    bezier(|u, v| [40.0 * u, 30.0 * v, 6.0 * u * (1.0 - u) + 4.0 * v * v + dz])
}

fn nurbs(n: scx_nurbs_surface::NurbsSurface<3>) -> Surface {
    Surface::Nurbs(std::sync::Arc::new(n))
}

/// The uv box of `s`: an offset sheet's own box, else the unit box.
fn box_of(s: &Surface) -> scx_num::extent2d::Extent2d {
    match s {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Offset(o) => o.over(),
            _ => unit(),
        },
        _ => unit(),
    }
}

/// The patch reversed in `u` (its knots negated: the box `[-1, 0] x [0, 1]`), its normal
/// turned.
fn reversed_in_u(n: scx_nurbs_surface::NurbsSurface<3>) -> (Surface, scx_num::extent2d::Extent2d) {
    let turned = n.reversed(scx_nurbs_surface::ParamAxis::U);
    let over = scx_num::extent2d::Extent2d::from_bounds(-1.0, 0.0, 0.0, 1.0).unwrap();
    (nurbs(turned), over)
}

/// The offset sheet `base + d N` over the unit box, its net fitted within `aim` under
/// `proofs`.
fn sheet_of(base: &Surface, d: f64, aim: f64, proofs: scx_num::Proofs) -> Surface {
    sheet_over(base, unit(), d, aim, proofs)
}

/// The offset sheet `base + d N` over `over`, its net fitted within `aim` under `proofs`.
fn sheet_over(
    base: &Surface,
    over: scx_num::extent2d::Extent2d,
    d: f64,
    aim: f64,
    proofs: scx_num::Proofs,
) -> Surface {
    let mut budget = Budget::new(200_000_000);
    let o = scx_surface::Offset::regular_on(
        base.clone(),
        mm(d),
        over,
        (over, &scx_surface::WholeBox),
        (aim, proofs),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    scx_surface::Procedural::new(o).unwrap().into()
}

/// `upper` (outward +1) and `lower` (outward -1) over their own boxes ([`box_of`]) as the two
/// sides of a wall: the relation [`offset_relation`] gives at `estimate` within `budget`.
fn defined_relation(upper: &Surface, lower: &Surface, estimate: f64, budget: f64) -> Relation {
    relation_over(
        [(upper, box_of(upper)), (lower, box_of(lower))],
        estimate,
        budget,
    )[0]
}

/// `upper` (outward +1) over its box and `lower` (outward -1) over its box as the two sides
/// of a wall: the relations [`offset_relation`] gives at `estimate` within `budget`, upper
/// first and lower first.
fn relation_over(
    [(upper, upper_box), (lower, lower_box)]: [(&Surface, scx_num::extent2d::Extent2d); 2],
    estimate: f64,
    budget: f64,
) -> [Relation; 2] {
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let (su, sl) = (
        Side {
            face: top,
            surface: upper,
            domain: upper_box,
            outward: 1.0,
        },
        Side {
            face: bottom,
            surface: lower,
            domain: lower_box,
            outward: -1.0,
        },
    );
    [
        relate(&su, &sl, estimate, budget, 1e-5).unwrap(),
        relate(&sl, &su, estimate, budget, 1e-5).unwrap(),
    ]
}

/// The thickness of an exact relation, its bound within both sheets' aims.
fn exact(r: Relation) -> Option<f64> {
    match r {
        Relation::Exact { thickness, bound } => {
            assert!(bound <= 2.0 * AIM, "{bound}");
            Some(thickness)
        }
        _ => None,
    }
}

/// Two sheets defined on one base, `B + 2 N` and `B + 0.01 N` (the pin's
/// `two_sheets_on_one_base_take_their_sense_from_the_bases_proof_not_from_the_reading`,
/// #32295's review): the wall between them is 1.99, from the definitions alone. A reading of
/// 2.01 within a budget of 0.005 does not turn it into 2.01, the sum: it disagrees with the
/// definitions, and the pair is `Unproved`. The base given the other way round (reversed in
/// `u`, its knots negated, its normal turned, `B'` with `N' = -N`) is read by its proved sense: `B' + 0.01 N'`
/// lies on the base's far side, 2.01 away; `B' - 0.01 N'` is the first sheet again, 1.99. A
/// base not proved the same surface (moved 1e-6) gives no sense, so no exact thickness.
/// Truth: the sheets are `B + d N` by construction.
#[test]
fn two_sheets_on_one_base_take_their_sense_from_the_bases_proof_not_from_the_reading() {
    let prove = scx_num::Proofs::Prove;
    let base = nurbs(wavy(0.0));
    let (turned, turned_box) = reversed_in_u(wavy(0.0));
    let nudged = nurbs(wavy(1e-6));
    let far = sheet_of(&base, 2.0, AIM, prove);
    let relation = |near: &Surface, estimate: f64| defined_relation(&far, near, estimate, 0.005);
    let same = sheet_of(&base, 0.01, AIM, prove);
    let t = exact(relation(&same, 1.99)).unwrap();
    assert!((t - 1.99).abs() <= 1e-12, "{t}");
    assert_eq!(exact(relation(&same, 2.01)), None);
    let below = sheet_over(&turned, turned_box, 0.01, AIM, prove);
    let t = exact(relation(&below, 2.01)).unwrap();
    assert!((t - 2.01).abs() <= 1e-12, "{t}");
    assert_eq!(exact(relation(&below, 1.99)), None);
    let again = sheet_over(&turned, turned_box, -0.01, AIM, prove);
    let t = exact(relation(&again, 1.99)).unwrap();
    assert!((t - 1.99).abs() <= 1e-12, "{t}");
    let unproved = sheet_of(&nudged, 0.01, AIM, prove);
    assert_eq!(exact(relation(&unproved, 1.99)), None);
}

/// A sheet defined on the other face's own surface is `|d|` from it, whichever face is read
/// first: the wavy base and its sheet 2 above (and the sheet 2 below, read the other way
/// round) are Exact 2. Truth: the sheet is `B + d N` by construction.
#[test]
fn a_sheet_on_the_other_faces_surface_is_its_distance_from_it() {
    let prove = scx_num::Proofs::Prove;
    let base = nurbs(wavy(0.0));
    let up = sheet_of(&base, 2.0, AIM, prove);
    let t = exact(defined_relation(&up, &base, 2.0, 0.04)).unwrap();
    assert!((t - 2.0).abs() <= 1e-12, "{t}");
    let down = sheet_of(&base, -2.0, AIM, prove);
    let t = exact(defined_relation(&base, &down, 2.0, 0.04)).unwrap();
    assert!((t - 2.0).abs() <= 1e-12, "{t}");
    // the reading must find this wall: one 2.1 thick is another
    assert_eq!(exact(defined_relation(&up, &base, 2.1, 0.04)), None);
}

/// A kept bound only stated, not proved (a sheet fitted under `Proofs::Defer`, the pin's
/// "Certify geometry" off), never enters a wall's bound as proved: the wall between a flat
/// patch and its sheet 2 above is `Unproved`, and Exact 2 for the same sheet fitted under
/// `Prove` (the pin's
/// `a_sheet_whose_kept_bound_is_only_stated_is_proved_before_its_wall_is_related`, whose
/// in-place proof, `prove_kept_bound`, is not ported: Defer is being removed).
#[test]
fn a_sheet_whose_kept_bound_is_only_stated_is_not_an_offset_wall() {
    let base = nurbs(bezier(|u, v| [40.0 * u, 20.0 * v, 0.0]));
    let stated = sheet_of(&base, 2.0, AIM, scx_num::Proofs::Defer);
    assert!(!scx_bodyq::kept_bound_proved(&stated));
    assert_eq!(
        defined_relation(&stated, &base, 2.0, 0.04),
        Relation::Unproved
    );
    let proved = sheet_of(&base, 2.0, AIM, scx_num::Proofs::Prove);
    assert!(scx_bodyq::kept_bound_proved(&proved));
    let t = exact(defined_relation(&proved, &base, 2.0, 0.04)).unwrap();
    assert!((t - 2.0).abs() <= 1e-12, "{t}");
}

/// A wall known by definition is exact only within the budget: the sheet net's bound is the
/// relation's, so a budget under it proves nothing and one over it the exact wall with that
/// bound (the pin's `a_definition_whose_bound_passes_the_budget_proves_nothing`; there the
/// bound is stated, here it is the coarse fit's certified bound).
#[test]
fn a_definition_whose_bound_passes_the_budget_proves_nothing() {
    let base = nurbs(wavy(0.0));
    let top = sheet_of(&base, 2.0, 1e-3, scx_num::Proofs::Prove);
    let Surface::Procedural(p) = &top else {
        panic!("an offset sheet is procedural");
    };
    let scx_surface::NetProof::Certified { bound } = p.proof() else {
        panic!("{:?}", p.proof());
    };
    assert!(bound > 0.0 && bound <= 1e-3, "{bound}");
    assert_eq!(
        defined_relation(&top, &base, 2.0, 0.5 * bound),
        Relation::Unproved
    );
    assert_eq!(
        defined_relation(&top, &base, 2.0, 2.0 * bound),
        Relation::Exact {
            thickness: 2.0,
            bound
        }
    );
}

/// A box `[u0, u1] x [v0, v1]`.
fn uv_box(u0: f64, u1: f64, v0: f64, v1: f64) -> scx_num::extent2d::Extent2d {
    scx_num::extent2d::Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The degree (1, 1) or (2, 1) surface whose `u` columns are `xz` (`(x, z)` each), extruded
/// along `y` from 0 to 1, on `u` knots `knots`.
fn extruded(degree: usize, knots: Vec<f64>, xz: &[[f64; 2]]) -> Surface {
    let points: Vec<[f64; 3]> = xz
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let net = scx_nurbs_surface::Net::new(xz.len(), 2, points).unwrap();
    let u = scx_nurbs::KnotVector::new(degree, knots).unwrap();
    let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    nurbs(scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap())
}

/// A sheet over a part of its base that is not the other face's surface is no offset of that
/// face (review 1218zzCJ, its first hold). `B` runs flat from `x` = 0 to 1, as `A` does, then
/// on to (1.15, 0.015): the two are proved one surface only where they overlap (`u` in
/// [0, 1]). The sheet 2 above `B` over `u` in [1.1, 1.9] is the offset of the tilted part
/// alone; over the `x` span it projects to, `A` lies 1.99382 below its point at `u` = 1.25 and
/// 2.00132 below its point at 1.75 (closed form: the sheet's points are `B + 2 N`, `N` the
/// tilted segment's unit normal), so no exact wall 2 is proved, in either order. The proof
/// route ([`offset_relation`]'s last, PF5726) offsets the first face and only that one
/// (review 1218zzDH):
/// - `A` first: `A`'s patch moved 2 up is the flat `z` = 2 over the sheet's own `x` span, and
///   the sheet lies 1.991574 above `A` at `u` = 1.1 and 2.003574 at 1.9 (`gap`), so its
///   farthest point from that flat lies at least `spread` = 0.0084256 from it (a point's
///   distance from the flat patch is at least its height off `z` = 2). Certified, its bound
///   at least `spread` and within the budget.
/// - the sheet first: the sheet moved 2 down along its own normal is `B`'s tilted part again,
///   `x` in [1.015, 1.135], while `A`'s patch ends at `x` = 1.135 - 0.2 / sqrt(1.01) = 0.936:
///   its right edge alone lies 0.199 from it, past the budget. Unproved.
///
/// Control: `B` run on flat to (2, 0), the sheet over the unit box above `A`'s own part:
/// Exact 2 both ways.
#[test]
fn a_sheet_over_its_bases_part_past_the_other_face_is_not_its_exact_offset() {
    let prove = scx_num::Proofs::Prove;
    let a = extruded(1, vec![0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [1.0, 0.0]]);
    let knots = || vec![0.0, 0.0, 1.0, 2.0, 2.0];
    let b = extruded(1, knots(), &[[0.0, 0.0], [1.0, 0.0], [1.15, 0.015]]);
    let over = uv_box(1.1, 1.9, 0.0, 1.0);
    let upper = sheet_over(&b, over, 2.0, AIM, prove);
    // the tilted segment's unit normal (-0.015, 0.15) / |.|, the sheet's x span over [1.1, 1.9]
    let n = [-0.1, 1.0].map(|c| c / 1.01_f64.sqrt());
    let x = |u: f64| 1.0 + 0.15 * (u - 1.0) + 2.0 * n[0];
    let gap = |u: f64| 0.015 * (u - 1.0) + 2.0 * n[1];
    assert!(
        (gap(1.25) - 1.993_824_380_42).abs() < 1e-10,
        "{}",
        gap(1.25)
    );
    assert!(
        (gap(1.75) - 2.001_324_380_42).abs() < 1e-10,
        "{}",
        gap(1.75)
    );
    let below = uv_box(x(1.1), x(1.9), 0.0, 1.0);
    let spread = (2.0 - gap(1.1)).max(gap(1.9) - 2.0);
    assert!((spread - 0.008_425_619_58).abs() < 1e-9, "{spread}");
    let [sheet_first, flat_first] = relation_over([(&upper, over), (&a, below)], 2.0, 0.04);
    assert_eq!(sheet_first, Relation::Unproved);
    let Relation::Certified { thickness, bound } = flat_first else {
        panic!("{flat_first:?}");
    };
    assert_eq!(thickness, 2.0);
    // `spread` is a few roundings of numbers under 3 away from its exact value (each under
    // 3 * 2^-53 = 3.3e-16): 1e-12 covers them with room; the bound is an upper one, never
    // under the exact spread.
    assert!((spread - 1e-12..=0.04).contains(&bound), "{bound} {spread}");
    let flat = extruded(1, knots(), &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]);
    let upper = sheet_over(&flat, unit(), 2.0, AIM, prove);
    for r in relation_over([(&upper, unit()), (&a, unit())], 2.0, 0.04) {
        let t = exact(r).unwrap();
        assert!((t - 2.0).abs() <= 1e-12, "{t}");
    }
}

/// A sheet's box ending at the overlap's end rounded outward is past the proved overlap
/// (review 1218zzCQ, its permanent regression through the public relation). `A` is the plane
/// `x = u`, `B` the long plane `x = 10 u`, both over the unit square in `u` and `y = v`: they
/// are one surface where `B`'s `u` lies in [0, 1/10], whose upper end is no double; rounded
/// inward it is `0.1.next_down()` (the double 0.1 lies above 1/10). The sheet 2 above `B`
/// over `[0, next_down(0.1)] x [0, 1]` lies 2 above `A` (Exact 2, both orders); over
/// `[0, 0.1] x [0, 1]` it reaches past the proved overlap by a part of an ulp, and nothing
/// is proved by definition (not Exact, both orders); the proof route proves it 2 thick
/// within the fits (Certified, PF5726): the sheet is the plane 2 above `A`.
#[test]
fn a_sheet_ending_at_the_double_past_an_overlaps_exact_end_is_not_exact() {
    let prove = scx_num::Proofs::Prove;
    let a = extruded(1, vec![0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [1.0, 0.0]]);
    let long = extruded(1, vec![0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [10.0, 0.0]]);
    let inward = 0.1_f64.next_down();
    let inside = uv_box(0.0, inward, 0.0, 1.0);
    let upper = sheet_over(&long, inside, 2.0, AIM, prove);
    for r in relation_over([(&upper, inside), (&a, unit())], 2.0, 0.04) {
        let t = exact(r).unwrap();
        assert!((t - 2.0).abs() <= 1e-12, "{t}");
    }
    let past = uv_box(0.0, 0.1, 0.0, 1.0);
    let upper = sheet_over(&long, past, 2.0, AIM, prove);
    for r in relation_over([(&upper, past), (&a, unit())], 2.0, 0.04) {
        certified_within(r, 2.0, 1e-4);
    }
}

/// A sheet proved free of folds over part of its box only is no offset wall over the rest
/// (review 1218zzCJ, its second hold). The parabolic cylinder `(x, v, x^2)`, `x = 2u - 1`,
/// moved 1 along its normal (into its hollow, where the radius of curvature at the bottom is
/// 1/2), its net certified over the unit square but its fold check run over `u` in [0, 0.15]
/// only: at `(1/2, 1/2)` the sheet's point is (0, 1/2, 1), only `sqrt(3)/2` = 0.866 from the
/// base's point at `x = 1/sqrt(2)` (closed form), and the sheet folds there
/// (`Offset::fold_on`: `SelfIntersecting`). Read over the unit square it is `Unproved`; read
/// over the part checked, `[0, 0.15] x [0, 1]`, Exact 1 (the curvature there is under 0.4, so
/// every point lies 1 from its foot). The same flat-base sheet checked over its whole box,
/// but marked as checked on a face's part only ([`scx_surface::FaceRegion`] not whole), is
/// not Exact: nothing says which part. The proof route then proves the flat wall 2 thick
/// within the fits (Certified, PF5726); the folding sheet's wall it leaves `Unproved` (the
/// base's offset by 1 into its hollow folds).
#[test]
fn a_sheet_proved_free_of_folds_over_part_of_its_box_is_no_wall_past_it() {
    let base = extruded(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]],
    );
    let regular = uv_box(0.0, 0.15, 0.0, 1.0);
    let mut budget = Budget::new(200_000_000);
    let o = scx_surface::Offset::regular_on(
        base.clone(),
        mm(1.0),
        unit(),
        (regular, &scx_surface::WholeBox),
        (1e-3, scx_num::Proofs::Prove),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let folds = scx_surface::Offset::fold_on(
        &base,
        mm(1.0),
        (unit(), &scx_surface::WholeBox),
        &mut Budget::new(200_000_000),
        &Stop::new(),
    );
    assert!(folds.is_err(), "{folds:?}");
    let sheet: Surface = scx_surface::Procedural::new(o).unwrap().into();
    let x = 0.5_f64.sqrt();
    let rise = 1.0 - x * x;
    let near = (x * x + rise * rise).sqrt();
    assert!((near - 0.75_f64.sqrt()).abs() < 1e-12, "{near}");
    for r in relation_over([(&sheet, unit()), (&base, unit())], 1.0, 0.01) {
        assert_eq!(r, Relation::Unproved);
    }
    for r in relation_over([(&sheet, regular), (&base, regular)], 1.0, 0.01) {
        assert!(
            matches!(r, Relation::Exact { thickness, .. } if (thickness - 1.0).abs() <= 1e-12),
            "{r:?}"
        );
    }

    /// A face's region that proves no piece on or off it: the fold check leaves nothing out,
    /// but the offset is marked as checked on a face's part only.
    struct Unsaid;
    impl scx_surface::FaceRegion for Unsaid {
        fn place(&self, _: scx_num::extent2d::Extent2d) -> scx_surface::Place {
            scx_surface::Place::Unknown
        }
        fn contains(&self, _: Point2) -> bool {
            false
        }
    }
    let flat = nurbs(bezier(|u, v| [40.0 * u, 20.0 * v, 0.0]));
    let o = scx_surface::Offset::regular_on(
        flat.clone(),
        mm(2.0),
        unit(),
        (unit(), &Unsaid),
        (AIM, scx_num::Proofs::Prove),
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(o.on_region());
    let sheet: Surface = scx_surface::Procedural::new(o).unwrap().into();
    // sheet first: the sheet moved 2 back is its base exactly (review 1218zzEF, the move
    // composed on the base; no swap to the flat face); flat first: the plane moved 2 up is
    // exact: both bounds rounding only
    let [sheet_first, flat_first] = relation_over([(&sheet, unit()), (&flat, unit())], 2.0, 0.04);
    certified_within(sheet_first, 2.0, 1e-4);
    certified_within(flat_first, 2.0, 1e-4);
    let whole = sheet_of(&flat, 2.0, AIM, scx_num::Proofs::Prove);
    assert!(exact(defined_relation(&whole, &flat, 2.0, 0.04)).is_some());
    // The folding sheet checked over its whole box but on the face's part `u <= 0.15` only
    // (review 1218zzDY, its second point): its saved check is `Clear` and region-only, yet it
    // folds at (1/2, 1/2) (the whole-box check above), so read first it is checked again over
    // the read box on the base, which folds: `Unproved`, both orders.
    struct Masked;
    impl scx_surface::FaceRegion for Masked {
        fn place(&self, b: scx_num::extent2d::Extent2d) -> scx_surface::Place {
            if b.min().x > 0.15 {
                scx_surface::Place::Outside
            } else if b.max().x <= 0.15 {
                scx_surface::Place::Inside
            } else {
                scx_surface::Place::Unknown
            }
        }
        fn contains(&self, p: Point2) -> bool {
            p.x <= 0.15
        }
    }
    let o = scx_surface::Offset::regular_on(
        base.clone(),
        mm(1.0),
        unit(),
        (unit(), &Masked),
        (1e-3, scx_num::Proofs::Prove),
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(o.on_region() && o.proof().is_certified(), "{:?}", o.proof());
    let masked: Surface = scx_surface::Procedural::new(o).unwrap().into();
    for r in relation_over([(&masked, unit()), (&base, unit())], 1.0, 0.01) {
        assert_eq!(r, Relation::Unproved);
    }
    // that check spends the caller's work and keeps its error typed: one unit runs out there
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let (a, b) = (
        Side {
            face: top,
            surface: &masked,
            domain: unit(),
            outward: 1.0,
        },
        Side {
            face: bottom,
            surface: &base,
            domain: unit(),
            outward: -1.0,
        },
    );
    let r = offset_relation(&a, &b, 1.0, 0.01, 1e-5, &mut Budget::new(1), &Stop::new());
    assert_eq!(r, Err(BodyqError::Exhausted { limit: 1 }));
}

/// A reversed sheet is read in its own coordinates (review 1218zzDY, its first point): the
/// flat patch `(40 u, 20 v, 0)` moved 2 up (a sheet proved over the unit box), read first
/// against the plane `z = 0` over `[0, 40] x [0, 20]` (analytic, so the proof route), depth 2
/// within 0.04: Certified, the move composed on the base (the base itself, review 1218zzEF),
/// its bound rounding only. Reversed in `u` (over `[-1, 0] x [0, 1]`) or in `v`
/// (`[0, 1] x [-1, 0]`), its normal turned (outward -1), it is the same sheet: Certified
/// alike. A sheet proved regular over `u`
/// in `[0, 1/2]` only, reversed in `u` (that box now `[-1/2, 0]`), is Certified read over
/// `[-1/2, 0]` against the plane's `[0, 20] x [0, 20]` (the same points) and `Unproved` read
/// over `[-1, -1/2]` (base `u` in `[1/2, 1]`, past the proved box).
#[test]
fn a_reversed_sheet_is_read_in_its_own_coordinates() {
    use scx_nurbs_surface::ParamAxis::{U, V};
    let flat = nurbs(bezier(|u, v| [40.0 * u, 20.0 * v, 0.0]));
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let read = |sheet: &Surface, over, outward, plane_over| {
        let a = Side {
            face: top,
            surface: sheet,
            domain: over,
            outward,
        };
        let b = Side {
            face: bottom,
            surface: &plane,
            domain: plane_over,
            outward: -1.0,
        };
        relate(&a, &b, 2.0, 0.04, 1e-5).unwrap()
    };
    let whole_plane = uv_box(0.0, 40.0, 0.0, 20.0);
    let sheet = sheet_of(&flat, 2.0, AIM, scx_num::Proofs::Prove);
    // the sheet moved 2 back down its own normal is its base exactly (review 1218zzEF: the
    // move composed on the base, `2 - 2 = 0`), read as its own net: rounding only (t2's
    // reading 1.368e-11, the original and both reversals alike)
    let most = 1e-10;
    certified_within(read(&sheet, unit(), 1.0, whole_plane), 2.0, most);
    let (in_u, _) = sheet.reversed(U);
    let r = read(&in_u, uv_box(-1.0, 0.0, 0.0, 1.0), -1.0, whole_plane);
    certified_within(r, 2.0, most);
    let (in_v, _) = sheet.reversed(V);
    let r = read(&in_v, uv_box(0.0, 1.0, -1.0, 0.0), -1.0, whole_plane);
    certified_within(r, 2.0, most);
    let o = scx_surface::Offset::regular_on(
        flat.clone(),
        mm(2.0),
        unit(),
        (uv_box(0.0, 0.5, 0.0, 1.0), &scx_surface::WholeBox),
        (AIM, scx_num::Proofs::Prove),
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
    .unwrap();
    let half: Surface = scx_surface::Procedural::new(o).unwrap().into();
    let (half_in_u, _) = half.reversed(U);
    let half_plane = uv_box(0.0, 20.0, 0.0, 20.0);
    let proved = read(&half_in_u, uv_box(-0.5, 0.0, 0.0, 1.0), -1.0, half_plane);
    certified_within(proved, 2.0, 0.04);
    let past = read(
        &half_in_u,
        uv_box(-1.0, -0.5, 0.0, 1.0),
        -1.0,
        uv_box(20.0, 40.0, 0.0, 20.0),
    );
    assert_eq!(past, Relation::Unproved);
}

/// A side's sign is `1` or `-1` (review 1218zzDY, its third point): the bilinear unit square
/// at `z = 0` (material above, outward -1) against the plane `z = 2` is Certified at depth 2
/// and `Unproved` at depth 1 (within `1e-5`); a sign of -2 at depth 1 or -1/2 at depth 4
/// would move it 2 all the same and certify a wall it does not have: refused.
#[test]
fn a_side_whose_sign_is_not_one_is_refused() {
    let square = extruded(1, vec![0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [1.0, 0.0]]);
    let o = Point3::new(0.0, 0.0, 2.0);
    let plane = Surface::Plane(Plane::new(Frame::new(o, Vec3::Z, Vec3::X).unwrap()));
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let read = |outward: f64, depth: f64| {
        let a = Side {
            face: bottom,
            surface: &square,
            domain: unit(),
            outward,
        };
        let b = Side {
            face: top,
            surface: &plane,
            domain: unit(),
            outward: 1.0,
        };
        relate(&a, &b, depth, 1e-5, 1e-5)
    };
    certified_within(read(-1.0, 2.0).unwrap(), 2.0, 1e-5);
    assert_eq!(read(-1.0, 1.0).unwrap(), Relation::Unproved);
    for (outward, depth) in [(-2.0, 1.0), (-0.5, 4.0)] {
        let r = read(outward, depth);
        assert!(matches!(r, Err(BodyqError::Refused(_))), "{r:?}");
    }
}

/// An offset whose fold the check leaves undecided proves no wall, though its fit comes
/// within the aim (review 1218zzDH, its first point). `A` is the parabolic cylinder
/// `(u, v, u^2)` over the unit square (the quadratic extrusion with `xz` controls (0, 0),
/// (1/2, 0), (1, 1)), its material above (outward -1); `B` is `A` moved `d` = 1/2 + 2^-32 up
/// along its normal, fitted within 0.0025 and written as a plain net (outward +1). `A`'s
/// curvature is `2 / (1 + 4 u^2)^(3/2)`, so `1 - k d` is `-2^-31` at `u` = 0 and positive at
/// `u` = 1: the offset folds inside the box (closed form), and the fold check stops with it
/// undecided ([`scx_surface::Fold::Undecided`]). Read `A` first within 0.01, the proof route
/// takes no such offset: `Unproved`. Beside the obvious folding parabola above.
#[test]
fn an_offset_whose_fold_is_left_undecided_proves_no_wall() {
    let a = extruded(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]],
    );
    let d = 0.5 + 2.0_f64.powi(-32);
    let fold_factor = |u: f64| 1.0 - 2.0 * d / (1.0 + 4.0 * u * u).powf(1.5);
    assert!(fold_factor(0.0) < 0.0 && fold_factor(1.0) > 0.0);
    let g = scx_surface::Offset::new(
        a.clone(),
        mm(d),
        unit(),
        0.0025,
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(!g.proof().is_certified(), "{:?}", g.proof());
    assert!(
        matches!(g.proof().fold(), scx_surface::Fold::Undecided { .. }),
        "{:?}",
        g.proof()
    );
    let b = nurbs(g.net().clone());
    let [_, a_first] = relation_over([(&b, box_of(&b)), (&a, unit())], d, 0.01);
    assert_eq!(a_first, Relation::Unproved);
}

/// A sheet moved again is the base moved by the sum, and that move's own fold is proved
/// (review 1218zzEF, t2's control): `S` = `A + 1/4 N` over the unit square (`A` = `(u, v,
/// u^2)`, its curvature at most 2, so `1 - k/4 > 0`: `S` regular), read first, moved on by
/// `t - 1/4` along its own normal (read run as it is, reversed in `u`, in `v` and in both, each
/// with the outward that moves it that way), against the net of `A + t N` fitted within
/// `1e-4`. At `t = 3/8`, `1 - 3k/8 >= 1/4`: Certified within 0.01. At `t = 1/2 + 2^-32`, `1 - k t`
/// is negative at `u = 0` (closed form): the second move folds though the first does not, so
/// `Unproved`.
#[test]
fn a_sheet_moved_again_proves_the_summed_moves_fold() {
    use scx_nurbs_surface::ParamAxis::{U, V};
    let a = extruded(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]],
    );
    let sheet = sheet_of(&a, 0.25, AIM, scx_num::Proofs::Prove);
    let (in_u, _) = sheet.reversed(U);
    let (in_v, _) = sheet.reversed(V);
    let (in_both, _) = in_u.reversed(V);
    // each reading: the sheet, its box and the outward whose move is `+(t - 1/4)` along `A`'s
    // normal (one reversal turns the sheet's normal)
    let readings = [
        (&sheet, unit(), -1.0),
        (&in_u, uv_box(-1.0, 0.0, 0.0, 1.0), 1.0),
        (&in_v, uv_box(0.0, 1.0, -1.0, 0.0), 1.0),
        (&in_both, uv_box(-1.0, 0.0, -1.0, 0.0), -1.0),
    ];
    let (_, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    for (t, proves) in [(0.375, true), (0.5 + 2.0_f64.powi(-32), false)] {
        let g = scx_surface::Offset::new(
            a.clone(),
            mm(t),
            unit(),
            1e-4,
            &mut Budget::new(200_000_000),
            &Stop::new(),
        )
        .unwrap();
        let target = nurbs(g.net().clone());
        for (s, over, outward) in &readings {
            let first = Side {
                face: top,
                surface: s,
                domain: *over,
                outward: *outward,
            };
            let second = Side {
                face: bottom,
                surface: &target,
                domain: unit(),
                outward: -*outward,
            };
            let r = relate(&first, &second, t - 0.25, 0.01, 1e-5).unwrap();
            if proves {
                certified_within(r, t - 0.25, 0.01);
            } else {
                assert_eq!(r, Relation::Unproved, "{t} {over:?}");
            }
        }
    }
}

/// A target read over part of its net is read as it is, its restriction's rounding never
/// left out of the bound (review 1218zzDH, its second point). Two degree (1, 1) extrusions
/// along `y`, clamped unit knots: the lower `x` from 0.46875 to 1.4687805185099023 at `z` = 0
/// (outward -1, read first, over the unit box), the upper from `-B` to `B + 67110913` at
/// `z` = 2, `B` = 2^40 (outward +1), over `u` in `[s, t]`, `s` = 1/2 - 2^-16, `t` = s + 2^-41.
/// The upper patch's left edge is at `x = -B + (2B + 67110913) s`: with
/// 67110913 = 2^26 + 2^11 + 1 that is `2^40 + 2^-1 - 2^-5 - 2^-16 - 2^40` = 0.46875 - 2^-16 =
/// 0.4687347412109375 exactly (in doubles the product rounds to the ulp of 2^40, 2^-12, and
/// lands on 0.46875), 2^-16 = 0.0000153 left of the lower's moved 2 up, which ends at 0.46875:
/// no bound under 2^-16 is true. A restricted copy of the upper net rounds that control to
/// 0.46875.
/// Within 1e-5 and 1e-7: `Unproved`; within 1e-4 any bound proved is at least 2^-16.
#[test]
fn a_target_read_over_part_of_its_net_spends_nothing_unbounded() {
    let big = 2.0_f64.powi(40);
    let s = 0.5 - 2.0_f64.powi(-16);
    let t = s + 2.0_f64.powi(-41);
    let unit_knots = || vec![0.0, 0.0, 1.0, 1.0];
    let lower = extruded(
        1,
        unit_knots(),
        &[[0.46875, 0.0], [1.468_780_518_509_902_3, 0.0]],
    );
    let upper = extruded(1, unit_knots(), &[[-big, 2.0], [big + 67_110_913.0, 2.0]]);
    assert_eq!(67_110_913.0, 2.0_f64.powi(26) + 2.0_f64.powi(11) + 1.0);
    // the exact edge; the same sum in doubles rounds onto the lower's edge
    let edge = 0.46875 - 2.0_f64.powi(-16);
    assert_eq!(edge, 0.468_734_741_210_937_5);
    assert_eq!(-big + (2.0 * big + 67_110_913.0) * s, 0.46875);
    let gap = 0.46875 - edge;
    let over = uv_box(s, t, 0.0, 1.0);
    for budget in [1e-5, 1e-7] {
        let [_, lower_first] = relation_over([(&upper, over), (&lower, unit())], 2.0, budget);
        assert_eq!(lower_first, Relation::Unproved, "{budget}");
    }
    match relation_over([(&upper, over), (&lower, unit())], 2.0, 1e-4)[1] {
        Relation::Unproved => {}
        Relation::Certified { bound, .. } => assert!(bound >= gap, "{bound}"),
        other => panic!("{other:?}"),
    }
}

/// `r` is the proof route's, at `thickness`, its bound at most `most`.
fn certified_within(r: Relation, thickness: f64, most: f64) {
    match r {
        Relation::Certified {
            thickness: t,
            bound,
        } => {
            assert_eq!(t, thickness);
            assert!((0.0..=most).contains(&bound), "{bound}");
        }
        other => panic!("{other:?}"),
    }
}

/// `n` with every control point moved by `dz` along z (a re-fitted or exchanged face's
/// drift).
fn lifted(n: &scx_nurbs_surface::NurbsSurface<3>, dz: f64) -> scx_nurbs_surface::NurbsSurface<3> {
    let net = n.points();
    let points = net
        .points()
        .iter()
        .map(|&[x, y, z]| [x, y, z + dz])
        .collect();
    n.with_points(scx_nurbs_surface::Net::new(net.nrows(), net.ncols(), points).unwrap())
        .unwrap()
}

/// A wavy bicubic sheet over 60 × 40 and its certified offset by 2 into the material,
/// written as a plain net (no definition, as an import would bring it): the wall is proved
/// an offset wall 2 thick within the budget, read from either face (the pin's
/// `a_b_spline_and_its_offset_written_as_a_plain_net_are_a_certified_wall`, PF5726). The
/// same net lifted along z, as a re-fitted face drifts: 3 micrometres is proved within a
/// budget of 0.04, its bound at least the drift less its slant (the net's normals lean at
/// most a few degrees from z: 0.0029); 0.06 is not within 0.04, and is within 0.1, its bound
/// at least 0.059. Truth: the net is the base's offset within 1e-4 by its certified fit.
#[test]
fn a_b_spline_and_its_offset_written_as_a_plain_net_are_a_certified_wall() {
    let bump = bezier(|u, v| {
        let mid = (1.0 / 3.0..=2.0 / 3.0).contains(&u) && (1.0 / 3.0..=2.0 / 3.0).contains(&v);
        [60.0 * u, 40.0 * v, if mid { 4.0 } else { 0.0 }]
    });
    let a = nurbs(bump.clone());
    // material on the +z side of the patch: its normal (u along x, v along y) runs into it
    let o = scx_surface::Offset::new(
        a.clone(),
        mm(2.0),
        unit(),
        1e-4,
        &mut Budget::new(200_000_000),
        &Stop::new(),
    )
    .unwrap();
    let net = o.net().clone();
    let b = nurbs(net.clone());
    for r in relation_over([(&b, box_of(&b)), (&a, unit())], 2.0, 0.1) {
        certified_within(r, 2.0, 0.1);
    }
    let drift = nurbs(lifted(&net, 0.003));
    for r in relation_over([(&drift, unit()), (&a, unit())], 2.0, 0.04) {
        let Relation::Certified { bound, .. } = r else {
            panic!("{r:?}");
        };
        assert!((0.0029..=0.04).contains(&bound), "{bound}");
    }
    let far = nurbs(lifted(&net, 0.06));
    for r in relation_over([(&far, unit()), (&a, unit())], 2.0, 0.04) {
        assert_eq!(r, Relation::Unproved);
    }
    for r in relation_over([(&far, unit()), (&a, unit())], 2.0, 0.1) {
        let Relation::Certified { bound, .. } = r else {
            panic!("{r:?}");
        };
        assert!((0.059..=0.1).contains(&bound), "{bound}");
    }
}

/// A wall 100 long whose thickness runs from 2.00 to 2.10 along it (the far face the plane
/// `z = 2 + 0.1 u`, tilted by 0.001): read at its mean, 2.05, it is proved within 0.05 of
/// that (the face lies ±0.05 off the offset at its two ends, along z; its distance from the
/// offset is that times `cos(atan 0.001)`, 0.04999998), so a budget of 0.1 proves it and one
/// of 0.02 does not (the pin's
/// `a_wall_from_2_00_to_2_10_is_proved_at_a_loose_tolerance_and_not_a_tight_one`, PF5726).
/// The proof is of the two patches (uv boxes) as point sets: offsetting the flat face (the
/// pin's order) gives 0.05; offsetting the tilted one moves its far corner `2.05 sin` past
/// the flat face's end, `(100.00205, 0.050001)` against the flat end at `x` = 100, so its
/// bound is that corner's distance, `sqrt(0.00205² + 0.050001²)` = 0.0500430 (closed form).
#[test]
fn a_wall_from_2_00_to_2_10_is_proved_at_a_loose_tolerance_and_not_a_tight_one() {
    let a = nurbs(bezier(|u, v| [100.0 * u, 20.0 * v, 0.0]));
    let b = nurbs(bezier(|u, v| [100.0 * u, 20.0 * v, 2.0 + 0.1 * u]));
    let unit_normal = 1.0 / (1.0 + 1e-6_f64).sqrt();
    let corner = (2.05 * 1e-3 * unit_normal).hypot(2.1 - 2.05 * unit_normal);
    assert!((corner - 0.050_043_03).abs() < 1e-8, "{corner}");
    let [tilted_first, flat_first] = relation_over([(&b, unit()), (&a, unit())], 2.05, 0.1);
    for (r, least) in [(tilted_first, corner), (flat_first, 0.05)] {
        let Relation::Certified { thickness, bound } = r else {
            panic!("{r:?}");
        };
        assert_eq!(thickness, 2.05);
        assert!(
            (least - 1e-7..=least + 1e-6).contains(&bound),
            "{bound} {least}"
        );
    }
    for r in relation_over([(&b, unit()), (&a, unit())], 2.05, 0.02) {
        assert_eq!(r, Relation::Unproved);
    }
}

/// A sheet's distance from the offset it stands for (the pin's `sheet_offset_bound`, ops
/// `offset_sheet_bound`, PF5726), read on a plate 2 thick: the bottom is the top's offset by
/// 2 into the material, and the top the bottom's, each within the fit (bound under 1e-6,
/// within a budget of 0.01); by 1.9 the bottom lies 0.1 off, past the budget, and nothing is
/// proved. Through the caller's `Cx` the same. Hostile depths and budgets are refused.
#[test]
fn a_plates_bottom_is_its_tops_offset_by_its_thickness() {
    let (body, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let bound = |f: FaceId, fs: FaceId, depth: f64, budget: f64| {
        scx_bodyq::sheet_offset_bound(
            &body,
            f,
            &body,
            fs,
            depth,
            budget,
            &mut Budget::new(200_000_000),
            &Stop::new(),
        )
    };
    for (f, fs) in [(top, bottom), (bottom, top)] {
        let b = bound(f, fs, 2.0, 0.01).unwrap().unwrap();
        assert!((0.0..=1e-6).contains(&b), "{b}");
        assert_eq!(bound(f, fs, 1.9, 0.01).unwrap(), None);
    }
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let b =
        scx_bodyq::offset_sheet_bound(&body, top, (&body, bottom), 2.0, 0.01, &mut plain.cx(&doc))
            .unwrap()
            .unwrap();
    assert!((0.0..=1e-6).contains(&b), "{b}");
    for (depth, budget) in [
        (f64::NAN, 0.01),
        (0.0, 0.01),
        (2.0, -1.0),
        (2.0, f64::INFINITY),
    ] {
        assert!(
            bound(top, bottom, depth, budget).is_err(),
            "{depth} {budget}"
        );
    }
}

/// `on_face_within` refuses non-finite or negative tolerances (never silently returning
/// `Some` for a far point when `tolerance` is `NaN`), and `ball_clear_of` returns `false`
/// for non-finite radii or non-finite/negative margins.
#[test]
fn on_face_within_and_ball_clear_of_reject_hostile_tolerances() {
    let (body, top, bottom) = slab([10.0, 10.0], 2.0, &[]);
    let far = Point3::new(5.0, 5.0, 100.0);
    let on_top = Point3::new(5.0, 5.0, 2.0);
    let mut budget = Budget::new(200_000_000);
    let stop = Stop::new();

    for bad in [f64::NAN, -1e-6, f64::INFINITY, f64::NEG_INFINITY] {
        let err = scx_bodyq::on_face_within(&body, top, far, bad, &mut budget, &stop)
            .expect_err("hostile tolerance must be refused");
        assert!(
            matches!(
                err,
                BodyqError::Refused(scx_bodyq::BodyqRefusal::BadOption { name: "tolerance" })
            ),
            "{bad}: {err:?}"
        );
    }
    assert!(
        scx_bodyq::on_face_within(&body, top, far, 0.0, &mut budget, &stop)
            .unwrap()
            .is_none()
    );
    assert!(
        scx_bodyq::on_face_within(&body, top, on_top, 0.0, &mut budget, &stop)
            .unwrap()
            .is_some()
    );

    let sa = wall_side(&body, top).unwrap().unwrap();
    let sb = wall_side(&body, bottom).unwrap().unwrap();
    let ball = medial_ball(
        &sa,
        sa.domain.mid(),
        &sb,
        sb.domain.min(),
        10.0,
        1e-9,
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap();
    let overlapping = scx_bodyq::Ball {
        radius: 5.0,
        ..ball
    };
    for bad_margin in [f64::NAN, -1.0, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(
            !ball_clear_of(&overlapping, &sb, bad_margin),
            "margin {bad_margin} must not prove clearance"
        );
    }
    let nan_ball = scx_bodyq::Ball {
        radius: f64::NAN,
        ..ball
    };
    assert!(!ball_clear_of(&nan_ball, &sb, 1e-6));
}

/// `sheet_offset_bound` validates `depth` and `budget` before returning `Ok(None)` when the
/// source face has no material side (a sheet face where `wall_side` is `None`).
#[test]
fn sheet_offset_bound_validates_options_before_wall_side_early_return() {
    let sheet = finish(generate(Kind::QuadSheet, 0, 1).unwrap().draft);
    let f = sheet.faces().next().unwrap().id();
    assert!(wall_side(&sheet, f).unwrap().is_none());

    let mut work = Budget::new(200_000_000);
    let stop = Stop::new();

    for bad_depth in [f64::NAN, 0.0, -1.0, f64::INFINITY] {
        let err =
            scx_bodyq::sheet_offset_bound(&sheet, f, &sheet, f, bad_depth, 0.01, &mut work, &stop)
                .expect_err("invalid depth must be refused even when wall_side is None");
        assert!(
            matches!(
                err,
                BodyqError::Refused(scx_bodyq::BodyqRefusal::BadOption { name: "depth" })
            ),
            "{bad_depth}: {err:?}"
        );
    }

    for bad_budget in [f64::NAN, 0.0, -0.01, f64::INFINITY] {
        let err =
            scx_bodyq::sheet_offset_bound(&sheet, f, &sheet, f, 2.0, bad_budget, &mut work, &stop)
                .expect_err("invalid budget must be refused even when wall_side is None");
        assert!(
            matches!(
                err,
                BodyqError::Refused(scx_bodyq::BodyqRefusal::BadOption { name: "budget" })
            ),
            "{bad_budget}: {err:?}"
        );
    }

    assert_eq!(
        scx_bodyq::sheet_offset_bound(&sheet, f, &sheet, f, 2.0, 0.01, &mut work, &stop).unwrap(),
        None
    );
}
