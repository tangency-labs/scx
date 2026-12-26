// Written for solidcorex. Apache-2.0.
//! SolidCraft's blend tests of rounds and chamfers ending on faces, at corners and on other
//! rounds (row `PF3018`, batch B3), restated on scx's blend: SolidCraft's kernel adapter
//! (`crates/kernel-solidcore/src/blend.rs` and `blend_corner.rs` at SolidCraft 3ca17ff6e4)
//! called solidcore for each. Each test keeps the SolidCraft name; its truth is the closed
//! form, the face count or the check at full scope, as SolidCraft's test states it (the
//! volume here is scx's exact one where SolidCraft meshed, under the same bounds).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};

use crate::sc::b3::{
    block, chain, chamfer, close, cut, cylinder, edges_at, extrude_on, faces, fillet, frame,
    full_clean, has_vertex, mm, p2, p3, plane_xy, polygon, round_or_chamfer, shells, union, vol,
    with_cx,
};
use scx_blend::{BlendOptions, MadeFace, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_ssi::SsiError;

fn blend_edges(b: &Brep, edges: Vec<EdgeId>, size: f64, round: bool) -> Brep {
    let ask = if round {
        crate::sc::b3::round_ask(edges, size)
    } else {
        crate::sc::b3::chamfer_ask(edges, size)
    };
    crate::sc::b3::blend(b, &[ask]).unwrap()
}

/// SolidCraft `blend.rs::a_blend_ends_on_a_hole_wall`: a plate with a hole cutting through the
/// middle of its top front edge, so each piece of that edge ends on the hole's wall; the piece
/// from x 0 to 15 rounded or chamfered 1 takes the section (`1 - pi/4` or `1/2`) along about
/// its 15.
#[test]
fn a_blend_ends_on_a_hole_wall() {
    let plate = block([0.0, 0.0, 0.0], [40.0, 20.0, 10.0]);
    let hole = cylinder([20.0, 0.0, -1.0], [0.0, 0.0, 1.0], 5.0, 12.0);
    let body = cut(&plate, &hole);
    let v0 = vol(&body);
    for (round, area) in [(true, 1.0 - FRAC_PI_4), (false, 0.5)] {
        let out = round_or_chamfer(&body, &[p3(5.0, 0.0, 10.0)], 1.0, round).unwrap();
        full_clean(&out, &format!("round {round}"));
        let removed = v0 - vol(&out);
        assert!(
            removed > area * 14.0 && removed < area * 15.2,
            "round {round}: {removed}"
        );
    }
}

/// A box with a cylinder joined across one side (SolidCraft #556): the bottom edge of that
/// side runs into the cylinder, which is curved where the edge ends.
fn box_and_boss() -> Brep {
    let b = block([0.0, 0.0, 0.0], [40.0, 40.0, 20.0]);
    let c = cylinder([40.0, 20.0, 0.0], [0.0, 0.0, 1.0], 12.0, 40.0);
    union(&b, &c)
}

/// SolidCraft `blend.rs::a_blend_runs_into_a_cylinder_at_its_end`: the edge (40, 0..8, 0)
/// ends where the boss's cylinder meets the side x = 40, at y = 8. There the cylinder is
/// tangent to the plane y = 8 all along the sharp vertical junction, and lies past it, so the
/// round or chamfer of 0.5 ends square on that plane (row PF6133, t2 1221zzNC option a): a
/// cap face, the section times the 8 exactly, two faces more. SolidCraft's test, and the pin,
/// run it on under the wall to the cylinder continued inside the box (a little more removed,
/// one face more): an intended difference, `pin-round-end-follows-nose-cylinder` in docs/12.
/// Just past the cap the box is kept; just short of it the round took the corner.
#[test]
fn a_blend_runs_into_a_cylinder_at_its_end() {
    let body = box_and_boss();
    let v0 = vol(&body);
    let len = 20.0 - 12.0;
    for (round, area) in [(true, (1.0 - FRAC_PI_4) * 0.25), (false, 0.125)] {
        let out = round_or_chamfer(&body, &[p3(40.0, 4.0, 0.0)], 0.5, round).unwrap();
        full_clean(&out, &format!("round {round}"));
        let removed = v0 - vol(&out);
        // the run on under the wall would add 4.754e-5 (round) or 2.1705e-4 (chamfer)
        assert!(
            (removed - area * len).abs() < 1e-7,
            "round {round}: {removed} against {}",
            area * len
        );
        assert_eq!(faces(&out), faces(&body) + 2, "round {round}");
        let solid = |y: f64| {
            matches!(
                scx_bodyq::classify_point(
                    &out,
                    p3(39.75, y, 0.03),
                    &mut scx_num::budget::Budget::unlimited(),
                    &Stop::new()
                )
                .unwrap(),
                scx_bodyq::PointClass::In(r) if r != scx_brep::RegionId::OUTSIDE
            )
        };
        assert!(solid(8.001), "round {round}: past the cap");
        assert!(!solid(7.999), "round {round}: short of the cap");
    }
}

/// The same edge under each choice (row PF9502): `Tangent` ends square on the plane across the edge,
/// `r² (1 - π/4)` along the 8 mm; so does `FollowUnlessLevel`, the end every round had before the
/// choice; `Follow` runs on to the boss's cylinder under the wall, `y = 20 - √(144 - u²)` at `u`
/// behind the side, over the corner's section.
#[test]
fn a_round_into_a_cylinder_ends_as_picked() {
    use scx_blend::SurfaceExtension::{Follow, FollowUnlessLevel, Tangent};
    let body = box_and_boss();
    let edges = edges_at(&body, &[p3(40.0, 4.0, 0.0)]);
    let v0 = vol(&body);
    for r in [0.5_f64, 2.0, 4.0] {
        let flat = r * r * (1.0 - FRAC_PI_4) * 8.0;
        let n = 4000;
        // over the section's angle `a`: `u = r (1 - cos a)`, `r (1 - sin a)` high
        let followed: f64 = (0..n)
            .map(|i| {
                let h = FRAC_PI_2 / f64::from(n);
                let (s, c) = fmath::sin_cos(h * (f64::from(i) + 0.5));
                let u = r * (1.0 - c);
                r * (1.0 - s) * (20.0 - (144.0 - u * u).sqrt()) * r * s * h
            })
            .sum();
        for (law, want) in [
            (Tangent, flat),
            (FollowUnlessLevel, flat),
            (Follow, followed),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let opts = BlendOptions {
                    surface_extension: law,
                    ..BlendOptions::default()
                };
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = crate::sc::b3::round_ask(edges.clone(), r);
                let out = blend_with(&body, &[ask], &opts, &mut cx).unwrap().done.body;
                let what = format!("r {r} {law:?} {proofs:?}");
                full_clean(&out, &what);
                let took = v0 - vol(&out);
                assert!((took - want).abs() < 1e-6, "{what}: {took}, not {want}");
            }
        }
    }
}

/// [`with_cx`] with geometry promotion on (the default) or, `promotes` false, disabled.
fn with_cx_on<T>(promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The same end (solidcraft#556 as recorded): the boss's seam turned to 35 degrees off the
/// side, as the recorded body has it, and a boss of radius 60. The boss's face is a whole turn
/// above the box, large beside a round of 0.5, and its tangency to `y = 8` is read over the
/// round's reach whatever the turn's size and wherever its seam lies: the same cap, the
/// section times the 8 exactly.
#[test]
fn a_blend_ends_on_a_boss_of_any_seam_and_radius() {
    // the seam's direction and the radius; the box's side is long enough to hold the boss
    for (seam, r) in [
        ([0.817_868_193_157_977, 0.575_405_612_260_174_4], 12.0),
        ([0.817_868_193_157_977, 0.575_405_612_260_174_4], 60.0),
        ([1.0, 0.0], 60.0),
    ] {
        let plate = block([0.0, 0.0, 0.0], [40.0, 16.0 + 2.0 * r, 20.0]);
        let axis = frame(
            p3(40.0, 8.0 + r, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(seam[0], seam[1], 0.0),
        );
        let boss = with_cx(|cx| scx_make::cylinder(&axis, mm(r), mm(40.0), cx))
            .unwrap()
            .body;
        let body = union(&plate, &boss);
        let v0 = vol(&body);
        // its NURBS twin ends the same (row PF6773)
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let (arc, bevel) = ((1.0 - FRAC_PI_4) * 0.25, 0.125);
        // and so with geometry promotion disabled, where no net is read as its closed form
        for (body, nurbs, promotes, round, area) in [
            (&body, false, true, true, arc),
            (&body, false, true, false, bevel),
            (&twin, true, true, true, arc),
            (&twin, true, true, false, bevel),
            (&twin, true, false, true, arc),
            (&twin, true, false, false, bevel),
        ] {
            let what =
                format!("seam {seam:?} radius {r} round {round} nurbs {nurbs} promotes {promotes}");
            let edges = edges_at(body, &[p3(40.0, 4.0, 0.0)]);
            let ask = if round {
                crate::sc::b3::round_ask(edges, 0.5)
            } else {
                crate::sc::b3::chamfer_ask(edges, 0.5)
            };
            let out = with_cx_on(promotes, |cx| {
                blend_with(body, &[ask], &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
            // the radius 12 twin's plate top against its wall was left undecided, before the blend
            // and after it, by an ask a rounding wide across the wall's foot (row PF7012)
            for (b, when) in [(body, "before"), (&out, "after")] {
                let found =
                    with_cx_on(promotes, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{what} {when}: {found:?}"
                );
                assert_eq!(found.class, Class::Solid, "{what} {when}");
            }
            let removed = v0 - vol(&out);
            // the run on under the wall would add at least 9e-6 (the round, radius 60)
            assert!(
                (removed - area * 8.0).abs() < 1e-6,
                "{what}: {removed} against {}",
                area * 8.0
            );
            assert_eq!(faces(&out), faces(body) + 2, "{what}");
        }
    }
}

/// SolidCraft `blend.rs::a_curved_edge_blend_ends_in_a_face_at_an_angle`: a groove of radius
/// 8 along y, its axis 4 below the top: the arc where it meets the front face ends in the top
/// face at 60 degrees to it; rounded or chamfered 0.5, about the section along the arc's 240
/// degrees at the section's distance from the axis.
#[test]
fn a_curved_edge_blend_ends_in_a_face_at_an_angle() {
    let b = block([0.0, 0.0, 0.0], [40.0, 20.0, 20.0]);
    let c = cylinder([20.0, -1.0, 16.0], [0.0, 1.0, 0.0], 8.0, 22.0);
    let body = cut(&b, &c);
    let v0 = vol(&body);
    for round in [true, false] {
        let out = round_or_chamfer(&body, &[p3(20.0, 0.0, 8.0)], 0.5, round).unwrap();
        full_clean(&out, &format!("round {round}"));
        let area = if round {
            (1.0 - FRAC_PI_4) * 0.25
        } else {
            0.125
        };
        let along = 8.2 * 240_f64.to_radians();
        let removed = v0 - vol(&out);
        assert!(
            removed > area * along * 0.9 && removed < area * along * 1.1,
            "round {round}: {removed} against {}",
            area * along
        );
    }
}

/// SolidCraft `blend.rs::a_chamfer_of_a_hole_corner_is_one_bevel`: a square through-pocket's
/// upright corner edge (10 long) chamfered 2 adds the right triangle of legs 2 along it,
/// exactly 20, as one bevel face; all four corners add 80, a face each.
#[test]
fn a_chamfer_of_a_hole_corner_is_one_bevel() {
    let plate = block([0.0, 0.0, 0.0], [40.0, 40.0, 10.0]);
    let pocket = block([10.0, 10.0, -1.0], [30.0, 30.0, 12.0]);
    let body = cut(&plate, &pocket);
    let v0 = vol(&body);
    let one = chamfer(&body, &[p3(10.0, 10.0, 5.0)], 2.0).unwrap();
    full_clean(&one, "one");
    close(vol(&one) - v0, 20.0, 1e-9, "one corner");
    assert_eq!(faces(&one), faces(&body) + 1, "one bevel face");
    let corners = [
        p3(10.0, 10.0, 5.0),
        p3(30.0, 10.0, 5.0),
        p3(30.0, 30.0, 5.0),
        p3(10.0, 30.0, 5.0),
    ];
    let all = chamfer(&body, &corners, 2.0).unwrap();
    full_clean(&all, "all");
    close(vol(&all) - v0, 80.0, 1e-9, "four corners");
    assert_eq!(faces(&all), faces(&body) + 4, "one bevel face per corner");
}

/// SolidCraft `blend.rs::a_chamfer_ends_across_two_faces`: a plate's top outline chamfered 5,
/// then the mitre at a corner chamfered 1: its low end meets both side faces, and the chamfer
/// plane cuts back the upright edge between them. One lump, one face more, and about the
/// triangle (sides 1 and 1 at 120 degrees) along the mitre.
#[test]
fn a_chamfer_ends_across_two_faces() {
    let k = 5.0;
    let b = block([0.0, 0.0, 0.0], [100.0, 50.0, 20.0]);
    let outline = [
        p3(50.0, 0.0, 20.0),
        p3(100.0, 25.0, 20.0),
        p3(50.0, 50.0, 20.0),
        p3(0.0, 25.0, 20.0),
    ];
    let c = chamfer(&b, &outline, k).unwrap();
    let out = chamfer(&c, &[p3(k / 2.0, k / 2.0, 20.0 - k / 2.0)], 1.0).unwrap();
    full_clean(&out, "mitre chamfered");
    assert_eq!(shells(&out), 1);
    assert_eq!(faces(&out), faces(&c) + 1);
    let removed = vol(&c) - vol(&out);
    let along = 0.5 * fmath::sin(120_f64.to_radians()) * k * 3_f64.sqrt();
    assert!(
        removed > along * 0.8 && removed < along * 1.2,
        "{removed} against {along}"
    );
}

/// SolidCraft `blend.rs::a_chamfer_meets_sloped_end_planes` (closed forms): a trapezoid prism
/// whose ends slope `slope` out or in; its top front edge chamfered 2 removes the triangle
/// along `40 - 2 slope 2/3` (its centroid's length), its new corners on both end planes;
/// chamfered 25, past both faces' far edges, `11500 - 4625 slope`; rounded 2, the round's
/// section along its centroid's length (Pappus).
#[test]
fn a_chamfer_meets_sloped_end_planes() {
    for slope in [-0.5, 0.5] {
        let outline = polygon(&[
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0 - slope * 20.0, 20.0],
            [slope * 20.0, 20.0],
        ]);
        let body = extrude_on(&plane_xy(), outline, vec![], 0.0, 20.0);
        let pick = [p3(20.0, 0.0, 20.0)];
        let before = vol(&body);
        let result = chamfer(&body, &pick, 2.0).unwrap();
        let removed = 2.0 * (40.0 - 2.0 * slope * 2.0 / 3.0);
        let actual = before - vol(&result);
        assert!(
            (actual - removed).abs() < 1e-6,
            "{slope}: {actual} against {removed}"
        );
        full_clean(&result, &format!("{slope}"));
        for point in [
            p3(slope * 2.0, 2.0, 20.0),
            p3(40.0 - slope * 2.0, 2.0, 20.0),
        ] {
            assert!(
                has_vertex(&result, point, 1e-8),
                "{slope}: no vertex at {point:?}"
            );
        }
        let past = chamfer(&body, &pick, 25.0).unwrap();
        let removed = 11500.0 - 4625.0 * slope;
        let actual = before - vol(&past);
        assert!(
            (actual - removed).abs() < 1e-6 * removed,
            "{slope} past: {actual} against {removed}"
        );
        full_clean(&past, &format!("{slope} past"));
        let rounded = fillet(&body, &pick, 2.0).unwrap();
        let (area, c) = (
            (1.0 - FRAC_PI_4) * 4.0,
            2.0 * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
        );
        let removed = area * (40.0 - 2.0 * slope * c);
        let actual = before - vol(&rounded);
        assert!(
            (actual - removed).abs() < 1e-3 * removed,
            "{slope} round: {actual} against {removed}"
        );
        full_clean(&rounded, &format!("{slope} round"));
    }
}

/// SolidCraft `blend.rs::a_chamfer_as_large_as_a_cylinder_top_makes_a_cone_to_its_centre`
/// (#17198): a cylinder r 10, h 50 whose top rim is chamfered 10 is a cone with its apex on
/// the axis, removing two thirds of the r 10, h 10 cylinder; three faces.
#[test]
fn a_chamfer_as_large_as_a_cylinder_top_makes_a_cone_to_its_centre() {
    let can = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 50.0);
    let rim = can
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - 50.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let out = crate::sc::b3::blend(&can, &[crate::sc::b3::chamfer_ask(vec![rim], 10.0)]).unwrap();
    let want = PI * 100.0 * 50.0 - 2.0 / 3.0 * PI * 100.0 * 10.0;
    close(vol(&out), want, 1e-6, "cone");
    assert_eq!(faces(&out), 3);
    full_clean(&out, "cone");
}

/// SolidCraft `blend.rs::chamfering_a_pin_in_a_socket_leaves_the_socket_walls`: a pin standing
/// in a socket, 3.5 from two of its walls, in a large block; its tip's four edges chamfered
/// 0.5 take four wedges less the four corner pyramids each pair shares, and nothing of the
/// walls; a face per edge.
#[test]
fn chamfering_a_pin_in_a_socket_leaves_the_socket_walls() {
    let blk = block([0.0, 0.0, -135.0], [82.0, 41.0, 19.0]);
    let socket = block([6.0, 11.5, 0.0], [21.0, 35.5, 25.0]);
    let pin = block([9.5, 30.5, -1.0], [12.5, 32.0, 10.0]);
    let body = union(&cut(&blk, &socket), &pin);
    let tip = [
        p3(11.0, 30.5, 10.0),
        p3(9.5, 31.25, 10.0),
        p3(11.0, 32.0, 10.0),
        p3(12.5, 31.25, 10.0),
    ];
    let d = 0.5;
    let out = chamfer(&body, &tip, d).unwrap();
    let removed = 0.5 * d * d * 2.0 * (3.0 + 1.5) - 4.0 * d * d * d / 3.0;
    let actual = vol(&body) - vol(&out);
    assert!(
        (actual - removed).abs() < 1e-3,
        "{actual} against {removed}"
    );
    assert_eq!(faces(&out), faces(&body) + 4);
    full_clean(&out, "pin tip");
}

/// SolidCraft `blend.rs::a_blend_of_an_edge_running_into_a_rounded_corner_follows_it`: a box
/// with one upright edge rounded 5; a top edge meeting that round smoothly chains on into the
/// round's top arc and the next top edge (three edges), and their round or chamfer of 1 is a
/// face each.
#[test]
fn a_blend_of_an_edge_running_into_a_rounded_corner_follows_it() {
    let b = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let rounded = fillet(&b, &[p3(40.0, 30.0, 10.0)], 5.0).unwrap();
    let edges = chain(&rounded, &[p3(20.0, 30.0, 20.0)]);
    assert_eq!(
        edges.len(),
        3,
        "the top edge, the round's top arc and the next top edge"
    );
    for round in [true, false] {
        let out = blend_edges(&rounded, edges.clone(), 1.0, round);
        full_clean(&out, &format!("round {round}"));
        assert_eq!(faces(&out), faces(&rounded) + 3, "round {round}");
    }
}

/// SolidCraft `blend.rs::every_edge_of_a_tetrahedron_rounds_with_a_ball_at_each_corner`
/// (#19583): the tetrahedron on a triangle of circumradius 16.3 with its apex 16.33 above the
/// middle (sharp corners: 116.5, 116.5 and 101.6 degrees between the normals at a base
/// corner). The reporter's five edges round 2 into one solid between the sharp and the
/// all-over volumes; all six give the tetrahedron drawn in about its incentre with the ball
/// rolled over it (Steiner): `V k^3 + S k^2 r + M k r^2 + 4 pi r^3 / 3`, 1615.6336937306553,
/// in 20 faces (4 faces, 6 rounds, one patch at the apex, three at each base corner).
#[test]
fn every_edge_of_a_tetrahedron_rounds_with_a_ball_at_each_corner() {
    let (radius, height, r) = (16.3_f64, 16.33_f64, 2.0_f64);
    let apex = p3(0.0, 0.0, height);
    let base = [-30.0_f64, 90.0, 210.0].map(|a| {
        let (s, c) = fmath::sin_cos(a.to_radians());
        p3(radius * c, radius * s, 0.0)
    });
    let corners = [base[0], base[1], base[2], apex];
    let rings: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]];
    let body = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    assert_eq!(
        (faces(&body), body.edges().count(), body.vertices().count()),
        (4, 6, 4)
    );
    let (sharp, all_over) = (1878.7198740245956_f64, 1615.6336937306553_f64);
    close(vol(&body), sharp, 1e-9, "sharp");
    let mid = |a: Point3, b: Point3| a + (b - a) * 0.5;
    let middles: Vec<Point3> = [(0, 1), (1, 2), (2, 0)]
        .map(|(i, j)| mid(base[i], base[j]))
        .into_iter()
        .chain(base.map(|b| mid(b, apex)))
        .collect();
    let five = fillet(&body, &middles[..5], r).unwrap();
    full_clean(&five, "five");
    let v = vol(&five);
    assert!(v < sharp && v > all_over, "{v}");
    let all = fillet(&body, &middles, r).unwrap();
    full_clean(&all, "six");
    close(vol(&all), all_over, 1e-9, "six");
    // the 4 faces, the 6 rounds and one ball patch at each corner (the pin splits each base
    // corner's ball in three: 20)
    assert_eq!(faces(&all), 14);
}

/// The 20 mm box less the material outside each round (the strips between the faces and the
/// cylinders), rounds `ra`, `rb`, `rc` on the edges at the corner (20, 0, 20) along y, x and
/// z: the strips exactly and their overlap at the corner on an 800 x 800 grid (SolidCraft
/// `blend_corner.rs`'s reference).
fn strips(ra: f64, rb: f64, rc: f64) -> f64 {
    let len = |d: f64, r: f64| {
        if d < r {
            r - (r * r - (r - d) * (r - d)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    let (n, l) = (800, 5.0);
    let hh = l / f64::from(n);
    let (mut union, mut sum) = (0.0, 0.0);
    for i in 0..n {
        let dx = (f64::from(i) + 0.5) * hh;
        for j in 0..n {
            let dy = (f64::from(j) + 0.5) * hh;
            let tc = rc > 0.0
                && dx < rc
                && dy < rc
                && (rc - dx) * (rc - dx) + (rc - dy) * (rc - dy) > rc * rc;
            let (a, b) = (len(dx, ra).min(l), len(dy, rb).min(l));
            union += if tc { l } else { a.max(b) };
            sum += a + b + if tc { l } else { 0.0 };
        }
    }
    let full = (1.0 - FRAC_PI_4) * (ra * ra + rb * rb + rc * rc) * 20.0;
    8000.0 - full + (sum - union) * hh * hh
}

/// SolidCraft `blend_corner.rs::analytic_volumes_of_the_reference`: one round of 2 is the
/// closed form; rounds 2 and 3 on two edges at the corner overlap by
/// `∫ (2 - √(4 - (z - 18)²))(3 - √(9 - (z - 17)²)) dz` over z 18 to 20 (Simpson, 200000
/// steps): 7945.579002.
#[test]
fn analytic_volumes_of_the_reference() {
    let one = 8000.0 - (1.0 - FRAC_PI_4) * 4.0 * 20.0;
    assert!((strips(2.0, 0.0, 0.0) - one).abs() < 1e-6);
    assert!((strips(2.0, 3.0, 0.0) - 7945.579002).abs() < 1e-3);
}

/// SolidCraft `blend_corner.rs::a_round_next_to_a_round_of_another_radius`: the 20 mm box's
/// edge `a` rounded 2, then `b` rounded 3: the round of `b` ends on the round of `a`, their
/// cylinders trimming each other, 8 faces, the reference's volume; the same in one go with a
/// radius per edge either way round; 3 and 2 the other way; equal radii mitre.
#[test]
fn a_round_next_to_a_round_of_another_radius() {
    let bx = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let (a, b) = (p3(20.0, 10.0, 20.0), p3(10.0, 0.0, 20.0));
    let ra = fillet(&bx, &[a], 2.0).unwrap();
    let r = fillet(&ra, &[b], 3.0).unwrap();
    assert_eq!(faces(&r), 8);
    full_clean(&r, "2 then 3");
    let want = strips(2.0, 3.0, 0.0);
    assert!((vol(&r) - want).abs() < 0.05, "{} against {want}", vol(&r));
    let radii = |sel: [(Point3, f64); 2]| {
        let asks: Vec<_> = sel
            .iter()
            .map(|(p, s)| crate::sc::b3::round_ask(edges_at(&bx, &[*p]), *s))
            .collect();
        crate::sc::b3::blend(&bx, &asks).unwrap()
    };
    for sel in [[(a, 2.0), (b, 3.0)], [(b, 3.0), (a, 2.0)]] {
        let s = radii(sel);
        assert!(
            (vol(&s) - vol(&r)).abs() < 1e-3,
            "{} against {}",
            vol(&s),
            vol(&r)
        );
    }
    let s = radii([(a, 3.0), (b, 2.0)]);
    let want = strips(3.0, 2.0, 0.0);
    assert!((vol(&s) - want).abs() < 0.05, "{} against {want}", vol(&s));
    let e = fillet(&ra, &[b], 2.0).unwrap();
    let want = strips(2.0, 2.0, 0.0);
    assert!((vol(&e) - want).abs() < 0.05, "{} against {want}", vol(&e));
}

/// SolidCraft `blend_corner.rs::a_rim_loop_chamfer_running_off_its_rim_builds` (its owner's
/// ruling of 2026-10-30, d7: a chamfer that reaches or runs past a rim builds): a basin, its
/// walls all sloping 10 over 20, the front rim 1 wide, its rim loop chamfered 2; the front
/// leg runs off the rim over the slab's front edge and is cut by the front face. Sliced at
/// depth t, the section removed is the pocket's rectangle grown by `w(t) = d (1 - t/δ)` and
/// clipped to `y >= 0`, less the rectangle (Simpson exact on each quadratic piece):
/// 375.673069 from the prismatoid's 140333.333333. SolidCraft lofted the pocket between the
/// two rectangles; the loft of two straight-sided sections is this polyhedron.
#[test]
fn a_rim_loop_chamfer_running_off_its_rim_builds() {
    let slab = block([0.0, 0.0, 0.0], [100.0, 60.0, 30.0]);
    let top = [[20.0, 1.0], [80.0, 1.0], [80.0, 50.0], [20.0, 50.0]];
    let low = [[30.0, 11.0], [70.0, 11.0], [70.0, 40.0], [30.0, 40.0]];
    let corners: Vec<Point3> = top
        .iter()
        .map(|q| p3(q[0], q[1], 30.0))
        .chain(low.iter().map(|q| p3(q[0], q[1], 10.0)))
        .collect();
    // 0-3 the top (z 30), 4-7 the bottom (z 10), each counter-clockwise from above
    let rings: [&[usize]; 6] = [
        &[0, 1, 2, 3],
        &[4, 7, 6, 5],
        &[0, 4, 5, 1],
        &[1, 5, 6, 2],
        &[2, 6, 7, 3],
        &[3, 7, 4, 0],
    ];
    let pocket = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let basin = cut(&slab, &pocket);
    let picks = [
        p3(50.0, 1.0, 30.0),
        p3(80.0, 27.0, 30.0),
        p3(50.0, 50.0, 30.0),
        p3(20.0, 27.0, 30.0),
    ];
    let (d, k) = (2.0_f64, 0.5_f64);
    let delta = d / (1.0 + k * k).sqrt();
    let area = |t: f64| {
        let w = d * (1.0 - t / delta);
        let (x0, x1, y0, y1) = (20.0 + k * t, 80.0 - k * t, 1.0 + k * t, 50.0 - k * t);
        (x1 - x0 + 2.0 * w) * (y1 + w - (y0 - w).max(0.0)) - (x1 - x0) * (y1 - y0)
    };
    let crossing = (d - 1.0) / (k + d / delta);
    let removed: f64 = [(0.0, crossing), (crossing, delta)]
        .iter()
        .map(|&(a, b)| (b - a) / 6.0 * (area(a) + 4.0 * area(0.5 * (a + b)) + area(b)))
        .sum();
    assert!((removed - 375.673069).abs() < 1e-6, "{removed}");
    let before = vol(&basin);
    assert!((before - 140333.333333).abs() < 1e-5, "{before}");
    let result = chamfer(&basin, &picks, d).unwrap();
    full_clean(&result, "rim loop");
    let v = vol(&result);
    assert!(
        (v - (before - removed)).abs() < 1e-6 * before,
        "{v} against {}",
        before - removed
    );
}

/// The arc about `c` of radius `r` from angle `a0` turning `sweep` (SolidCraft's
/// `Seg2::Arc { center, radius, start, sweep }`).
fn arc(c: [f64; 2], r: f64, a0: f64, sweep: f64) -> Segment {
    let at = |a: f64| {
        let (s, co) = fmath::sin_cos(a);
        p2(c[0] + r * co, c[1] + r * s)
    };
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(p2(c[0], c[1]), at(a0), at(a0 + sweep), sense)
}

/// SolidCraft's stepped 3 mm plate (z 63.5 to 66.5): a closed profile of 8 lines and 6 R3
/// arcs, main body x from `x_step` to 1027, y from -48 to 48 (right corners R3), neck x from
/// 955 to `x_step`, |y| <= 32 (sharp corners at x 955), each step going between |y| 32 and 48
/// by a concave and a convex R3 arc, and two M4 clearance holes at (964.5, ±20)
/// countersunk 1.95 on the top. With `kink > 0` the +y step's concave arc keeps its ends
/// with a slightly larger radius, so both its joints are concave kinks of `kink` radians. The
/// body, a pick on each of the 14 outline edges top then bottom, and the outline's length.
fn stepped_plate(x_top: f64, x_bot: f64, kink: f64) -> (Brep, Vec<Point3>, f64) {
    let r = 3.0;
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let (top_concave, top_concave_len, top_concave_mid) = if kink > 0.0 {
        let half_chord = 1.5 * SQRT_2;
        let alpha = FRAC_PI_4 - kink;
        let rk = half_chord / fmath::sin(alpha);
        let dist = (rk * rk - half_chord * half_chord).sqrt();
        let centre = [
            x_top - 1.5 - dist * FRAC_1_SQRT_2,
            33.5 + dist * FRAC_1_SQRT_2,
        ];
        let (start, sweep) = (-kink, -2.0 * alpha);
        let (s, c) = fmath::sin_cos(start + 0.5 * sweep);
        let mid = [centre[0] + rk * c, centre[1] + rk * s];
        // the arc's own ends, exactly the step's points
        let seg = Segment::arc(
            p2(centre[0], centre[1]),
            p2(x_top, 35.0),
            p2(x_top - r, 32.0),
            Sense::Reversed,
        );
        (seg, rk * 2.0 * alpha, mid)
    } else {
        let centre = [x_top - r, 35.0];
        let (s, c) = fmath::sin_cos(-FRAC_PI_4);
        (
            arc(centre, r, 0.0, -FRAC_PI_2),
            r * FRAC_PI_2,
            [centre[0] + r * c, centre[1] + r * s],
        )
    };
    let segs = vec![
        line([955.0, 32.0], [955.0, -32.0]),
        line([955.0, -32.0], [x_bot - r, -32.0]),
        arc([x_bot - r, -35.0], r, FRAC_PI_2, -FRAC_PI_2),
        line([x_bot, -35.0], [x_bot, -45.0]),
        arc([x_bot + r, -45.0], r, PI, FRAC_PI_2),
        line([x_bot + r, -48.0], [1024.0, -48.0]),
        arc([1024.0, -45.0], r, -FRAC_PI_2, FRAC_PI_2),
        line([1027.0, -45.0], [1027.0, 45.0]),
        arc([1024.0, 45.0], r, 0.0, FRAC_PI_2),
        line([1024.0, 48.0], [x_top + r, 48.0]),
        arc([x_top + r, 45.0], r, FRAC_PI_2, FRAC_PI_2),
        line([x_top, 45.0], [x_top, 35.0]),
        top_concave,
        line([x_top - r, 32.0], [955.0, 32.0]),
    ];
    let bore = 2.25;
    let holes = [20.0, -20.0]
        .map(|y| vec![Segment::circle(p2(964.5, y), bore, Sense::Reversed)])
        .to_vec();
    let plate = extrude_on(&plane_xy(), segs, holes, 63.5, 66.5);
    let rims = [p3(964.5 + bore, 20.0, 66.5), p3(964.5 + bore, -20.0, 66.5)];
    let body = chamfer(&plate, &rims, 1.95).unwrap();
    let s45 = FRAC_1_SQRT_2;
    let outline = [
        [955.0, 0.0],
        [0.5 * (955.0 + x_bot - r), -32.0],
        [x_bot - r + r * s45, -35.0 + r * s45],
        [x_bot, -40.0],
        [x_bot + r - r * s45, -45.0 - r * s45],
        [0.5 * (x_bot + r + 1024.0), -48.0],
        [1024.0 + r * s45, -45.0 - r * s45],
        [1027.0, 0.0],
        [1024.0 + r * s45, 45.0 + r * s45],
        [0.5 * (1024.0 + x_top + r), 48.0],
        [x_top + r - r * s45, 45.0 + r * s45],
        [x_top, 40.0],
        top_concave_mid,
        [0.5 * (x_top - r + 955.0), 32.0],
    ];
    let picks = [66.5, 63.5]
        .iter()
        .flat_map(|&z| outline.iter().map(move |q| p3(q[0], q[1], z)))
        .collect();
    let perim = 64.0
        + (x_bot - 958.0)
        + 10.0
        + (1021.0 - x_bot)
        + 90.0
        + (1021.0 - x_top)
        + 10.0
        + (x_top - 958.0)
        + 5.0 * (r * FRAC_PI_2)
        + top_concave_len;
    (body, picks, perim)
}

/// What [`stepped_plate_outline_chamfers_after_step_moves_and_near_tangent_turns`] checks of
/// one plate: from one pick on each outline the chain is its 13 tangent edges (stopping at the
/// sharp neck corners), and takes the outline's wedge less the neck corners' share less the
/// arcs' cones, `2 (d²/2 (perim - 64) - pi/6 d³)`; all 14 edges picked take
/// `2 (d²/2 perim - (pi/6 + 2/3) d³)`.
fn stepped_run(body: &Brep, all: &[Point3], perim: f64, what: &str, tol: f64) {
    let d = 0.5;
    let picks = [p3(996.0, 48.0, 66.5), p3(996.0, 48.0, 63.5)];
    let before = vol(body);
    let edges = chain(body, &picks);
    assert_eq!(edges.len(), 26, "{what}");
    let chained = blend_edges(body, edges, d, false);
    full_clean(&chained, &format!("{what} chained"));
    let want = 2.0 * (0.5 * d * d * (perim - 64.0) - (PI / 6.0) * d * d * d);
    let got = before - vol(&chained);
    assert!(
        (got - want).abs() < tol,
        "{what} chained: {got} against {want}"
    );
    let explicit = chamfer(body, all, d).unwrap();
    full_clean(&explicit, &format!("{what} explicit"));
    let want = 2.0 * (0.5 * d * d * perim - (PI / 6.0 + 2.0 / 3.0) * d * d * d);
    let got = before - vol(&explicit);
    assert!(
        (got - want).abs() < tol,
        "{what} explicit: {got} against {want}"
    );
}

/// SolidCraft `blend.rs::stepped_plate_outline_chamfers_after_step_moves_and_near_tangent_turns`:
/// the stepped plate as drawn, its steps moved together, apart and back, its outline
/// chamfered 0.5 top and bottom ([`stepped_run`]).
#[test]
fn stepped_plate_outline_chamfers_after_step_moves_and_near_tangent_turns() {
    for (x_top, x_bot) in [
        (965.0, 965.0),
        (978.0, 978.0),
        (978.0, 965.0),
        (965.0, 978.0),
        (964.0, 964.0),
    ] {
        let (body, all, perim) = stepped_plate(x_top, x_bot, 0.0);
        stepped_run(&body, &all, perim, &format!("({x_top}, {x_bot})"), 1e-3);
    }
}

/// SolidCraft `blend.rs::stepped_plate_outline_chamfers_after_step_moves_and_near_tangent_turns`
/// (its last plate): with a concave kink of 1e-4 radian at the +y step's joints, which forces
/// a mitred turn between plane and curved chamfers, the same ([`stepped_run`]).
#[test]
fn stepped_plate_outline_chamfers_through_a_near_tangent_kink() {
    let (kinked, all, perim) = stepped_plate(978.0, 978.0, 1.0e-4);
    stepped_run(&kinked, &all, perim, "kinked", 2e-3);
    // each mitre on a cone chamfer's generator (row PF3039) stands off the plane by about
    // r k^2, so both its uses record the bound, within the resolution's approximation
    let approx = Document::default().resolution().approx().mm();
    let explicit = chamfer(&kinked, &all, 0.5).unwrap();
    let mut found = 0;
    for f in explicit.faces() {
        if !matches!(f.surface(), scx_surface::Surface::Cone(_)) {
            continue;
        }
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let e = explicit.edge(u.record().edge).unwrap();
            let EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            } = e.shape()
            else {
                continue;
            };
            // a tangent end's rib is a generator too, exact
            let Some(bound) = u.bound() else {
                continue;
            };
            let b = bound.acc.length().mm();
            assert!(b > 0.0 && b <= approx, "{b}");
            // the plane's use too
            let uses: Vec<_> = explicit
                .faces()
                .flat_map(|g| g.loops().flat_map(scx_brep::Loop::uses).collect::<Vec<_>>())
                .filter(|v| v.record().edge == u.record().edge)
                .collect();
            assert_eq!(uses.len(), 2);
            assert!(uses.iter().all(|v| v.bound() == Some(bound)), "{uses:?}");
            found += 1;
        }
    }
    assert_eq!(found, 4, "the generator mitres' cone uses");
}

/// Whether `u` is the one pair left open on the boss's image (row PF6562): its wall against the
/// round at its foot, refused [`SsiError::Unresolved`]. No other pair and no other cause is.
fn wall_against_round(u: &Undecided, wall: FaceId, round: FaceId) -> bool {
    matches!(u, Undecided::SsiRefused { a, b, cause: SsiError::Unresolved { .. } }
        if [*a, *b] == [wall, round] || [*a, *b] == [round, wall])
}

/// The boss's wall in `out`: the face of the asked edge `foot` of `body` that the blend keeps
/// and that touches the made face `round` along the arc of radius `big` about the z axis at
/// height `z`, half a turn of it.
fn wall_along(body: &Brep, foot: EdgeId, out: &Brep, round: FaceId, big: f64, z: f64) -> FaceId {
    let old: Vec<FaceId> = faces_of(body, foot);
    let mut found = Vec::new();
    for e in out.edges() {
        let on = faces_of(out, e.id());
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |k: u32| {
            let s = f64::from(k) / 16.0;
            curve.point(interval.min() * (1.0 - s) + interval.max() * s)
        };
        let on_arc = (0..=16).map(at).all(|p| {
            let rho = (p.x * p.x + p.y * p.y).sqrt();
            (rho - big).abs() < 1e-5 && (p.z - z).abs() < 1e-5
        });
        let half = (at(0) - at(16)).length() > 2.0 * big - 1e-4;
        if on.contains(&round) && on_arc && half {
            found.extend(on.into_iter().filter(|f| *f != round && old.contains(f)));
        }
    }
    let [wall] = found[..] else {
        panic!("the round touches the boss's wall along one arc: {found:?}");
    };
    wall
}

fn faces_of(b: &Brep, e: EdgeId) -> Vec<FaceId> {
    b.edge(e).unwrap().fins().map(|f| f.face).collect()
}

/// [`wall_against_round`] takes the boss's wall against its round, in either order, refused
/// `Unresolved`; not the round against the block's top, which it touches along an edge just
/// as well, nor the wall and the round refused for another cause.
#[test]
fn only_the_boss_s_wall_against_its_round_unresolved_is_the_known_pair() {
    let b = block([-20.0, 0.0, 0.0], [20.0, 30.0, 5.0]);
    let body = union(&b, &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 10.5, 30.0));
    let foot = edges_at(&body, &[p3(0.0, 10.5, 5.0)])[0];
    let m = with_cx(|cx| scx_blend::blend(&body, &[crate::sc::b3::round_ask(vec![foot], 2.0)], cx))
        .unwrap();
    let (out, round) = (&m.done.body, m.made[0].face());
    let wall = wall_along(&body, foot, out, round, 10.5, 7.0);
    let top = faces_of(&body, foot)
        .into_iter()
        .find(|&f| f != wall)
        .unwrap();
    assert!(
        out.edges().any(|e| {
            let on = faces_of(out, e.id());
            on.contains(&top) && on.contains(&round)
        }),
        "the round touches the top too"
    );
    let at = p3(0.0, 10.5, 7.0);
    let unresolved = SsiError::Unresolved {
        at,
        size: scx_num::units::Length::from_mm(1e-3),
    };
    let refused = |a, b, cause: &SsiError| Undecided::SsiRefused {
        a,
        b,
        cause: *cause,
    };
    let known = |u: &Undecided| wall_against_round(u, wall, round);
    assert!(known(&refused(wall, round, &unresolved)));
    assert!(known(&refused(round, wall, &unresolved)));
    assert!(!known(&refused(top, round, &unresolved)));
    assert!(!known(&refused(wall, top, &unresolved)));
    assert!(!known(&refused(wall, round, &SsiError::Uncertified { at })));
}

/// Row PF6562: the foot of a boss of radius 10.5 standing over a block's front edge, rounded 2
/// along its half turn on the block's top. The boss's seam ends where the round does, and the
/// round's contact on the top there is on the top's front edge, so it has no whole section and
/// the seam is turned off the end. The body and its exact NURBS image, read as stored and with
/// geometry promotion, are the same solid and take the same round: the block, the boss and half
/// a turn of the foot's section, `pi` times its first moment about the axis,
/// `r^2 (R + r/2) - (pi r^2 / 4 (R + r) - r^3 / 3)`, one face more. The image's round is fitted
/// within the resolution, so its volume is within that times the round's area,
/// `pi (pi r / 2) (R + r - 2 r / pi)`, of the closed form.
///
/// Full, asked in a context of its own with the default settings whatever the blend ran under,
/// is clean but for at most one pair on the image rounded under `Prove`: the boss's wall
/// against the round, `SsiRefused` with [`SsiError::Unresolved`] along the arc they touch on
/// ([`wall_against_round`], the kind row PF6580 names). It is the check's, not the turn's: a
/// boss made with its seam clear of the round, which nothing turns, has it at the same place.
#[test]
fn a_boss_over_a_block_s_edge_is_rounded_at_its_foot_as_its_nurbs_image() {
    use scx_brep::op::Proofs;
    let (big, r) = (10.5, 2.0);
    let b = block([-20.0, 0.0, 0.0], [20.0, 30.0, 5.0]);
    let axis = frame(
        p3(0.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let boss = with_cx(|cx| scx_make::cylinder(&axis, mm(big), mm(30.0), cx))
        .unwrap()
        .body;
    let body = union(&b, &boss);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let moment = r * r * (big + r / 2.0) - (FRAC_PI_4 * r * r * (big + r) - r * r * r / 3.0);
    let want = 6000.0 + PI * big * big * 30.0 + PI * moment;
    let area = PI * (FRAC_PI_2 * r) * (big + r - 2.0 * r / PI);
    let mut off = Vec::new();
    for (name, b, stored) in [
        ("analytic", &body, false),
        ("twin", &twin, false),
        ("twin as stored", &twin, true),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{name} {proofs:?}");
            let settings = Settings::new()
                .with_geometry_promotion_disabled(stored)
                .with_proofs(proofs);
            let doc = Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = crate::sc::b3::round_ask(edges_at(b, &[p3(0.0, big, 5.0)]), r);
            let foot = ask.edges[0];
            match scx_blend::blend(b, &[ask], &mut cx) {
                Ok(m) => {
                    let [round] = m.made.iter().map(MadeFace::face).collect::<Vec<_>>()[..] else {
                        panic!("{what}: {} faces made", m.made.len());
                    };
                    let out = m.done.body;
                    let wall = wall_along(b, foot, &out, round, big, 5.0 + r);
                    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                    let known = |u: &Undecided| wall_against_round(u, wall, round);
                    let decided = if name != "analytic" && proofs == Proofs::Prove {
                        found.undecided.len() <= 1 && found.undecided.iter().all(known)
                    } else {
                        found.is_clean()
                    };
                    if !(decided && found.list.is_empty() && found.class == Class::Solid) {
                        off.push(format!("{what}: {found:?}"));
                    }
                    let v = vol(&out);
                    let within = if name == "analytic" {
                        1e-9 * want
                    } else {
                        area * out.resolution().approx().mm()
                    };
                    if !v.is_finite() || (v - want).abs() > within || faces(&out) != 10 {
                        off.push(format!("{what}: {v} against {want}, {} faces", faces(&out)));
                    }
                }
                Err(e) => off.push(format!("{what}: refused {e:?}")),
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
