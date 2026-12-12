// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-adapter boolean cases (PF3018 batch B8): issues #674, #1038, #1510,
//! #13455, #15570 and #16870, the body tests `body_lump_tests.rs`, `coplanar_tests.rs` and
//! `display_plan_tests.rs`, each restated as the scx boolean, split or imprint it calls and
//! judged against a closed form and a Full check.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, Tool, split, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

use super::{
    boxed, clean_solid, cylinder, frame, mm, plane_face, run, solid_shells, solids, sphere, volume,
};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn circle(c: Point2, r: f64) -> Segment {
    Segment::circle(c, r, Sense::Forward)
}

/// `region` (outer loop, holes) extruded along `frame`'s z from `z0` to `z1`.
fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, f: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    extrude(&region, f, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep, p: [f64; 3]) -> PointClass {
    classify_point(b, Point3::from(p), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn inside(b: &Brep, p: [f64; 3]) -> bool {
    matches!(class(b, p), PointClass::In(r) if b.region(r).unwrap().is_solid())
}

/// `body_lump_tests.rs::sphere_cut_far_from_a_void_keeps_the_void` (SolidCraft robustness
/// seed 15, shrunk): a ball cut at a corner of a block with a sealed box cavity far from it.
/// The block less the cavity less the eighth of the ball in the corner, the cavity still a
/// sealed second shell; inside the cavity and in the bite is not material, the middle is.
#[test]
fn sphere_cut_far_from_a_void_keeps_the_void() {
    let block = boxed([0.0; 3], [40.0; 3]);
    let cavity = boxed([25.0; 3], [30.0; 3]);
    let hollow = run(&block, &cavity, BooleanOp::Subtract).body;
    assert_eq!(solid_shells(&hollow), 2, "the cavity is a second shell");
    let ball = sphere([0.0, 0.0, 40.0], 8.0);
    let cut = run(&hollow, &ball, BooleanOp::Subtract).body;
    let want = 64_000.0 - 125.0 - PI * 512.0 / 6.0;
    let got = volume(&cut);
    assert!(
        (got - want).abs() < want * 1e-9,
        "volume {got}, want {want}"
    );
    assert_eq!(
        solid_shells(&cut),
        2,
        "the cavity stays a sealed second shell"
    );
    clean_solid(&cut, "voided block less ball");
    for (p, material) in [
        ([27.5; 3], false),
        ([1.0, 1.0, 39.0], false),
        ([20.0; 3], true),
    ] {
        assert_eq!(inside(&cut, p), material, "material at {p:?}");
    }
}

/// `coplanar_tests.rs::a_cylinder_whose_rim_is_a_great_circle_through_a_sphere_s_poles_joins_it`
/// (#16870): a cylinder of radius 2 and height 16, with a ball of the same radius centred on
/// its base cap, joins into a cylinder with a hemispherical end, `pi 2^2 16 + 2/3 pi 2^3`,
/// along each of four axes (along -y the cap's rim runs through the ball's poles, along its
/// seam meridian).
#[test]
fn a_cylinder_whose_rim_is_a_great_circle_through_a_sphere_s_poles_joins_it() {
    let want = PI * 4.0 * 16.0 + 2.0 / 3.0 * PI * 8.0;
    for axis in [
        [0.0, -1.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, -1.0],
    ] {
        let c = cylinder([0.0; 3], axis, 2.0, 16.0);
        let s = sphere([0.0; 3], 2.0);
        let joined = super::try_run(&c, &s, BooleanOp::Union)
            .unwrap_or_else(|e| panic!("axis {axis:?}: {e}"))
            .body;
        let v = volume(&joined);
        assert!(
            (v - want).abs() < 1e-9 * want,
            "axis {axis:?}: {v} vs {want}"
        );
        clean_solid(&joined, &format!("axis {axis:?}"));
    }
}

/// `coplanar_tests.rs::a_disc_joined_into_the_hole_it_fills`: a disc joined into a round
/// through hole it fills, at the bottom, inside and at the top. Its wall lies on the hole's
/// and, at an end, its face in the block's bottom or top: it adds its own volume, the block
/// stays one solid, Full-clean.
#[test]
fn a_disc_joined_into_the_hole_it_fills() {
    let hole = cylinder([150.0, 50.0, -1.0], [0.0, 0.0, 1.0], 20.0, 22.0);
    let drilled = run(
        &boxed([0.0; 3], [200.0, 100.0, 20.0]),
        &hole,
        BooleanOp::Subtract,
    )
    .body;
    let v0 = volume(&drilled);
    for (z0, z1) in [(0.0, 1.0), (5.0, 8.0), (19.0, 20.0)] {
        let disc = cylinder([150.0, 50.0, z0], [0.0, 0.0, 1.0], 20.0, z1 - z0);
        let want = PI * 400.0 * (z1 - z0);
        let r = run(&drilled, &disc, BooleanOp::Union).body;
        let added = volume(&r) - v0;
        assert!(
            (added - want).abs() < want * 1e-9,
            "{z0}..{z1}: {added} vs {want}"
        );
        assert_eq!(solids(&r), 1, "{z0}..{z1}");
        clean_solid(&r, &format!("{z0}..{z1}"));
    }
}

/// #13455's bodies (`issue_13455_tests.rs`): a tube round (-87.5, 0), a ring round the origin,
/// and a plate and a web between the outer tangent lines of the ring's outer circle (52.5) and
/// the tube's (23.665), their arcs lying on those walls.
mod tangent_sides {
    use super::*;

    const BOSS: [f64; 2] = [-87.5, 0.0];
    const R_BIG: f64 = 52.5;
    const R_BOSS: f64 = 23.665;

    fn at(c: [f64; 2], r: f64, a: f64) -> Point2 {
        let (s, co) = fmath::sin_cos(a);
        p2(c[0] + r * co, c[1] + r * s)
    }

    /// The tube: radii 11.665 to 23.665 round (-87.5, 0), 25 tall.
    pub fn tube() -> Brep {
        let c = p2(BOSS[0], BOSS[1]);
        prism(
            vec![circle(c, R_BOSS)],
            vec![vec![circle(c, 11.665)]],
            &Frame::WORLD,
            0.0,
            25.0,
        )
    }

    /// The ring: radii 40.5 to 52.5 round the origin, 57 tall.
    pub fn ring() -> Brep {
        let o = p2(0.0, 0.0);
        prism(
            vec![circle(o, R_BIG)],
            vec![vec![circle(o, 40.5)]],
            &Frame::WORLD,
            0.0,
            57.0,
        )
    }

    /// The tangent line p2 p3, an arc of the big circle from p3 the short way (`near`) or the
    /// long way round to p6, the tangent line p6 p5 and the tube circle's near arc back to p2.
    fn tangent_outline(near: bool) -> Vec<Segment> {
        let theta = fmath::acos(-(R_BIG - R_BOSS) / BOSS[0].abs());
        let (pp2, pp3) = (at(BOSS, R_BOSS, theta), at([0.0; 2], R_BIG, theta));
        let (pp5, pp6) = (at(BOSS, R_BOSS, -theta), at([0.0; 2], R_BIG, -theta));
        let big = if near {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        vec![
            Segment::line(pp2, pp3),
            Segment::arc(p2(0.0, 0.0), pp3, pp6, big),
            Segment::line(pp6, pp5),
            Segment::arc(p2(BOSS[0], BOSS[1]), pp5, pp2, Sense::Forward),
        ]
    }

    /// The plate, 12 thick: the outline closed by the big circle's near arc, less a 40.5 hole
    /// round the origin.
    pub fn plate() -> Brep {
        let hole = vec![circle(p2(0.0, 0.0), 40.5)];
        prism(tangent_outline(true), vec![hole], &Frame::WORLD, 0.0, 12.0)
    }

    /// The web, 12 thick, as the reporter drew it: bounded by the ring circle's near arc (the
    /// long way round the outline) and the tube circle's.
    pub fn web() -> Brep {
        prism(tangent_outline(false), vec![], &Frame::WORLD, 0.0, 12.0)
    }

    fn joins(parts: &[&Brep], what: &str) {
        let want: f64 = parts.iter().map(|b| volume(b)).sum();
        let mut joined = parts[0].clone();
        for (k, b) in parts.iter().enumerate().skip(1) {
            joined = super::super::try_run(&joined, b, BooleanOp::Union)
                .unwrap_or_else(|e| panic!("{what}: join {k}: {e}"))
                .body;
        }
        clean_solid(&joined, what);
        assert_eq!(solids(&joined), 1, "{what}");
        let v = volume(&joined);
        assert!((v - want).abs() < want * 1e-9, "{what}: {v} vs {want}");
    }

    /// `a_plate_on_a_tubes_wall_with_tangent_sides_joins`.
    #[test]
    fn a_plate_on_a_tubes_wall_with_tangent_sides_joins() {
        joins(&[&tube(), &plate()], "tube + plate");
    }

    /// `a_web_between_two_walls_with_tangent_sides_joins_both`: the reporter's join, the web
    /// to the tube, then to the ring.
    #[test]
    fn a_web_between_two_walls_with_tangent_sides_joins_both() {
        joins(&[&web(), &tube(), &ring()], "web + tube + ring");
    }

    /// `a_web_joined_to_the_ring_first_joins`: the web's arc on the ring's wall has the
    /// outside on one side and the web on the other, with the ring just across it.
    #[test]
    fn a_web_joined_to_the_ring_first_joins() {
        joins(&[&web(), &ring()], "web + ring");
    }
}

/// `issue_1510_tests.rs::a_split_in_the_plane_of_a_face_keeps_all_of_the_body` (#1510): a
/// 2.5 mm plate with a through hole of radius 2.5 and a groove `width` wide and 1.5 deep from
/// the bottom, running from the hole's centre to the edge, split by the plane of the groove's
/// ceiling (z = 1.5). Above: the plate from 1.5 to 2.5 less the hole; below: less the hole and
/// the groove (the strip less its part in the hole).
#[test]
fn a_split_in_the_plane_of_a_face_keeps_all_of_the_body() {
    for width in [4.0f64, 5.0] {
        let plate = boxed([0.0; 3], [40.0, 20.0, 2.5]);
        let plate = run(
            &plate,
            &cylinder([20.0, 10.0, -1.0], [0.0, 0.0, 1.0], 2.5, 5.0),
            BooleanOp::Subtract,
        )
        .body;
        let b = run(
            &plate,
            &boxed(
                [20.0, 10.0 - width / 2.0, -1.0],
                [41.0, 10.0 + width / 2.0, 1.5],
            ),
            BooleanOp::Subtract,
        )
        .body;
        let v = volume(&b);
        let plane = Surface::Plane(Plane::new(frame(
            [0.0, 0.0, 1.5],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        )));
        let doc = Document::default();
        let sides = split(&b, &Tool::Surface(&plane), &mut PlainCx::new().cx(&doc)).unwrap();
        assert_eq!((sides.front.len(), sides.back.len()), (1, 1), "{width}");
        let body = &sides.done.body;
        let region_volume = |r| {
            body.region(r)
                .unwrap()
                .shells()
                .map(|s| {
                    let e = scx_mass::enclose_shell(
                        body,
                        s.id(),
                        1e-6,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    0.5 * (e.lo + e.hi)
                })
                .sum::<f64>()
        };
        let (above, below) = (region_volume(sides.front[0]), region_volume(sides.back[0]));
        assert!(
            (above + below - v).abs() < 1e-6 * v,
            "{width}: {above} + {below} vs {v}"
        );
        let (r, h) = (2.5f64, width / 2.0);
        let hole = PI * r * r;
        let groove = width * 20.0 - (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r));
        for (got, want) in [
            (above, 800.0 - hole),
            (below, 1.5 * (800.0 - hole - groove)),
        ] {
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{width}: {got} against {want}"
            );
        }
    }
}

/// The face of `b` on the plane `x = x0`.
fn x_face(b: &Brep, x0: f64) -> scx_brep::FaceId {
    plane_face(b, [1.0, 0.0, 0.0], [x0, 0.0, 0.0])
}

/// `issue_674_tests.rs::split_contact_arc_crossing_one_edge_twice_preserves_the_body` (#674):
/// the box's face `x = 0` split by the wall of a cylinder standing on it (radius 5 round
/// `y = 7.5` on the box's bottom edge), whose circle crosses that edge twice: one face more,
/// and the same volume and area, Full-clean.
#[test]
fn split_contact_arc_crossing_one_edge_twice_preserves_the_body() {
    let a = boxed([0.0; 3], [25.0, 47.5, 37.5]);
    let b = cylinder([0.0, 7.5, 0.0], [-1.0, 0.0, 0.0], 5.0, 2.5);
    let side = b
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap();
    let doc = Document::default();
    let r = split_faces(
        &a,
        &[x_face(&a, 0.0)],
        &[Tool::Surface(side.surface())],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert_eq!(r.faces().count(), a.faces().count() + 1);
    clean_solid(&r, "split by the arc");
    assert!((volume(&a) - volume(&r)).abs() < 1e-9 * volume(&a));
    assert!((area(&a) - area(&r)).abs() < 1e-9 * area(&a));
}

/// `issue_674_tests.rs::partial_contact_retains_an_authored_split_away_from_the_contact`
/// (#674): the box's far face `x = 25` split by the plane `z = 15`, then joined with a
/// cylinder touching its face `x = 0` in part (the cylinder's cap overhangs the bottom edge):
/// the split far from the contact stays, two faces on `x = 25`; the volume is the box's and
/// the cylinder's (it lies outside the box), Full-clean.
#[test]
fn partial_contact_retains_an_authored_split_away_from_the_contact() {
    let a = boxed([0.0; 3], [25.0, 47.5, 37.5]);
    let cut = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 15.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let doc = Document::default();
    let a = split_faces(
        &a,
        &[x_face(&a, 25.0)],
        &[Tool::Surface(&cut)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = cylinder([0.0, 7.5, 0.0], [-1.0, 0.0, 0.0], 5.0, 2.5);
    let r = run(&a, &b, BooleanOp::Union).body;
    clean_solid(&r, "partial contact");
    let far = r
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let (z, o) = (*p.frame().z(), p.frame().origin());
                z.x.abs() > 0.99 && (o.x - 25.0).abs() < 1e-9
            }
            _ => false,
        })
        .count();
    assert_eq!(far, 2, "the split away from the contact stays");
    let want = 25.0 * 47.5 * 37.5 + PI * 25.0 * 2.5;
    assert!((volume(&r) - want).abs() < 1e-9 * want);
}

/// `face_source_tests.rs::union_with_a_surface_crossing_a_certified_face_keeps_the_circle_it_meets_it_along`
/// (#15570, its geometry; the block's certificate is SolidCraft's own): a 40 by 40 by 10 block
/// joined with an open cone surface (radius 6 at z 0, 10 at z 100) standing on its bottom and
/// crossing its top. The block's top is split along the circle of radius 6.4 the cone crosses
/// it in, and the cone's piece above the top is kept, reaching z = 100.
#[test]
fn union_with_a_surface_crossing_a_certified_face_keeps_the_circle_it_meets_it_along() {
    let doc = Document::default();
    let block = boxed([-20.0, -20.0, 0.0], [20.0, 20.0, 10.0]);
    let cone = made::cone(&Frame::WORLD, [mm(6.0), mm(10.0)], mm(100.0), &doc).unwrap();
    let caps: Vec<_> = [cone.faces.bottom, cone.faces.top]
        .into_iter()
        .flatten()
        .collect();
    let sheet = cone.body.without_faces(&caps, &doc).unwrap();
    let r = run(&block, &sheet, BooleanOp::Union).body;
    let top = |b: &Brep| {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => {
                    let (z, o) = (*p.frame().z(), p.frame().origin());
                    z.z.abs() > 0.99 && (o.z - 10.0).abs() < 1e-9
                }
                _ => false,
            })
            .count()
    };
    assert_eq!(
        top(&r),
        2,
        "the block's top, split along the circle the cone crosses it in"
    );
    let bx = r.bounding_box().unwrap();
    assert!((bx.max().z - 100.0).abs() < 1e-4, "{bx:?}");
    let on = |z: f64, radius: f64| {
        r.vertices()
            .filter(|v| {
                let p = v.point();
                (p.z - z).abs() < 1e-6 && (fmath::hypot(p.x, p.y) - radius).abs() < 1e-6
            })
            .count()
    };
    assert!(
        on(10.0, 6.4) >= 1 && on(100.0, 10.0) == 1,
        "{} {}",
        on(10.0, 6.4),
        on(100.0, 10.0)
    );
    assert!(
        on(0.0, 6.0) == 0,
        "the cone's piece inside the block is gone"
    );
    assert!((volume_of_solid(&r) - 16_000.0).abs() < 1e-9 * 16_000.0);
}

fn volume_of_solid(b: &Brep) -> f64 {
    b.regions()
        .filter(|g| g.is_solid())
        .flat_map(|g| g.shells().map(scx_brep::Shell::id).collect::<Vec<_>>())
        .map(|s| {
            let e = scx_mass::enclose_shell(b, s, 1e-6, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

/// `display_plan_tests.rs::matched_face_join_accepts_separated_curved_and_concave_supports`
/// (its geometry: SolidCraft's `replace_matched_face` is a fast path that puts a skin in place
/// of a face it covers): an L-shaped prism and a round one, each joined on its top by the
/// same section standing on it, give the two stacked: `3 * 3` and `pi * 3`.
#[test]
fn matched_face_join_accepts_separated_curved_and_concave_supports() {
    let outline =
        [(0., 0.), (2., 0.), (2., 1.), (1., 1.), (1., 2.), (0., 2.)].map(|(x, y)| p2(x, y));
    let l = |z0: f64, z1: f64| {
        let segs = (0..6)
            .map(|i| Segment::line(outline[i], outline[(i + 1) % 6]))
            .collect();
        prism(segs, vec![], &Frame::WORLD, z0, z1)
    };
    let round = |z: f64, h: f64| cylinder([0.0, 0.0, z], [0.0, 0.0, 1.0], 1.0, h);
    for (what, base, upper, want) in [
        ("L", l(-2.0, 0.0), l(0.0, 1.0), 9.0),
        ("round", round(-2.0, 2.0), round(0.0, 1.0), 3.0 * PI),
    ] {
        let joined = run(&base, &upper, BooleanOp::Union).body;
        clean_solid(&joined, what);
        assert_eq!(solids(&joined), 1, "{what}");
        let v = volume(&joined);
        assert!((v - want).abs() < 1e-9 * want, "{what}: {v} vs {want}");
    }
}

/// `body_lump_tests.rs::points_classify_exactly_against_the_body`: a box's inside, outside,
/// faces, edges and corners; a cylinder's curved wall within half the coincidence zone either
/// side (on it), 5 µm inside it (inside) and 0.1 µm beyond it (outside); a cavity is outside,
/// its wall on the boundary.
#[test]
fn points_classify_exactly_against_the_body() {
    let on = |c: PointClass| matches!(c, PointClass::On(_));
    let b = boxed([0.0; 3], [10.0, 20.0, 30.0]);
    for (p, want) in [
        ([5.0, 10.0, 15.0], Some(true)),
        ([5.0, 10.0, 31.0], Some(false)),
        ([5.0, 10.0, 30.0 + 1e-4], Some(false)),
        ([5.0, 10.0, 30.0 - 1e-4], Some(true)),
        ([5.0, 10.0, 30.0], None),
        ([10.0, 10.0, 30.0], None),
        ([10.0, 20.0, 30.0], None),
        ([0.0; 3], None),
    ] {
        match want {
            Some(material) => assert_eq!(inside(&b, p), material, "{p:?}: {:?}", class(&b, p)),
            None => assert!(on(class(&b, p)), "{p:?}: {:?}", class(&b, p)),
        }
    }
    assert!(
        classify_point(
            &b,
            Point3::new(f64::NAN, 0.0, 0.0),
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .is_err()
    );

    let c = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let zone = Document::default().resolution().zone().mm();
    let at = |r: f64| {
        [
            r * core::f64::consts::FRAC_1_SQRT_2,
            r * core::f64::consts::FRAC_1_SQRT_2,
            5.0,
        ]
    };
    assert!(on(class(&c, at(5.0 + 0.5 * zone))));
    assert!(on(class(&c, at(5.0 - 0.5 * zone))));
    assert!(inside(&c, at(5.0 - 5e-3)));
    assert!(!inside(&c, at(5.0 + 1e-4)) && !on(class(&c, at(5.0 + 1e-4))));
    assert!(on(class(&c, [0.0, 0.0, 10.0])));

    let hollow = run(
        &boxed([-50.0; 3], [50.0; 3]),
        &boxed([-40.0; 3], [40.0; 3]),
        BooleanOp::Subtract,
    )
    .body;
    assert!(!inside(&hollow, [0.0; 3]), "the cavity");
    assert!(inside(&hollow, [45.0, 0.0, 0.0]));
    assert!(on(class(&hollow, [40.0, 0.0, 0.0])), "the cavity's wall");
}

/// `display_plan_tests.rs::a_half_sphere_from_smlib_is_closed_along_its_seam` (its scx form:
/// the half sphere a boolean gives, not SMLib's): a ball of radius 12 cut through its centre,
/// its spherical face bounded by the rim and the seam from the pole up to it. The mesh at a
/// chord of 0.1 and 0.01 is closed with no fold or other violation (the seam's two uses share
/// their nodes, nothing degenerate at the pole), and no triangle's corners or middle are
/// further than the chord (with 5% for rounding, as SolidCraft allows) from the exact half
/// ball.
#[test]
fn a_half_sphere_from_smlib_is_closed_along_its_seam() {
    use scx_tess::{TessSpec, tessellate};
    use scx_testkit::mesh as oracle;
    let ball = sphere([0.0; 3], 12.0);
    let lid = boxed([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0]);
    let half = run(&ball, &lid, BooleanOp::Subtract).body;
    clean_solid(&half, "half ball");
    let doc = Document::default();
    for tol in [0.1, 0.01] {
        let spec = TessSpec::new(mm(tol), doc.resolution()).unwrap();
        let m = tessellate(&half, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let o = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles.clone(),
        };
        let bad = oracle::violations(&o, oracle::Limits::default());
        assert!(bad.is_empty(), "{tol}: {bad:?}");
        // The distance of a point to the half ball's boundary: the disc z = 0 or the sphere.
        let off = |p: Point3| {
            let r = (p.x * p.x + p.y * p.y + p.z * p.z).sqrt();
            if p.z.abs() < 1e-9 {
                0.0f64.max(r - 12.0)
            } else {
                (r - 12.0).abs()
            }
        };
        let mut chord = 0.0f64;
        for t in &m.triangles {
            let [a, b, c] = t.map(|i| m.positions[i as usize]);
            let mid = Point3::new(
                (a.x + b.x + c.x) / 3.0,
                (a.y + b.y + c.y) / 3.0,
                (a.z + b.z + c.z) / 3.0,
            );
            for p in [a, b, c, mid] {
                chord = chord.max(off(p));
            }
        }
        assert!(chord <= tol * 1.05, "half sphere at {tol}: chord {chord}");
    }
}
