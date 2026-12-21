// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of chamfers by two distances or a distance and an angle, by a wall,
//! on a slot's floor, in a bracket's bend, at a recess and beside a tube (row `PF3018`, batch
//! B3; SolidCraft `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4), restated on scx's
//! blend.
//!
//! What SolidCraft builds past a refusal by carrying a face on (its `chamfer_sides_carrying_face`,
//! a composition of slab, Boolean and blend that stays SolidCraft's until scx answers it up
//! front, rows `PF1520` and `PF1521`) is not restated: the plain chamfer's refusal is, and so
//! is every plain build those tests make. SolidCraft's `flip` picked the face that takes the
//! first distance by its own rule; scx names the face ([`scx_blend::Chamfer`]'s `along`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{
    angle_ask, blend, block, chamfer_ask, cut, cylinder, edge_at, extrude_on, faces, full_clean,
    has_vertex, p2, p3, plane_xy, polygon, round_ask, sides_ask, union, vol, with_cx,
};
use scx_blend::InsertError;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::Scope;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_planar::Segment;
use scx_surface::Surface;

/// The face of `e` whose plane's normal is `n`.
fn plane_face(b: &Brep, e: EdgeId, n: Vec3) -> FaceId {
    crate::sc::b3::face_of(b, e, |s| match s {
        Surface::Plane(p) => (Vec3::from(p.frame().z()) - n).length() < 1e-9,
        _ => false,
    })
}

/// The plain chamfer is refused where the pin's is (SolidCraft asserts only the refusal):
/// as too large, or as an overflow past the face's end that scx does not build yet (row
/// `BL16`).
fn refused(r: Result<Brep, InsertError>, what: &str) {
    match r {
        Err(InsertError::TooLarge { .. } | InsertError::Unrolled { .. }) => {}
        Err(other) => panic!("{what}: refused, but not as too large or past the face: {other}"),
        Ok(b) => panic!("{what}: built ({} mm³)", vol(&b)),
    }
}

fn too_large(r: Result<Brep, InsertError>, what: &str) -> f64 {
    match r {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        Err(other) => panic!("{what}: not refused as too large: {other}"),
        Ok(b) => panic!("{what}: built ({} mm³)", vol(&b)),
    }
}

/// SolidCraft `blend.rs::two_distance_chamfer_on_symmetric_upright_edges_is_symmetric`
/// (#25844): two upright edges sharing a box's front face, chamfered 3 along the front and
/// 1 along the sides, remove the prisms `2 (1/2 d1 d2 h)` (1970 left) and keep the body
/// symmetric across x = 0.
#[test]
fn two_distance_chamfer_on_symmetric_upright_edges_is_symmetric() {
    let body = block([-10.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let es = [p3(-10.0, 0.0, 5.0), p3(10.0, 0.0, 5.0)].map(|p| edge_at(&body, p));
    let front = plane_face(&body, es[0], Vec3::new(0.0, -1.0, 0.0));
    let out = blend(&body, &[sides_ask(es.to_vec(), 3.0, 1.0, front)]).unwrap();
    full_clean(&out, "symmetric");
    assert!((vol(&out) - 1970.0).abs() < 1e-6, "{}", vol(&out));
    // symmetric: the two corners cut alike, 3 in along the front, 1 back along each side
    for x in [-1.0, 1.0] {
        for z in [0.0, 10.0] {
            for v in [p3(x * 7.0, 0.0, z), p3(x * 10.0, 1.0, z)] {
                assert!(has_vertex(&out, v, 1e-9), "no vertex at {v:?}");
            }
        }
    }
}

/// SolidCraft's `walled_plate`: a plate 30 long and 10 thick, 20 deep, with a wall on its
/// left whose side rises from the plate's top (y = 10, x 20 to 30) at (20, 10), `wedge`
/// degrees from the top and 20 long, meeting the top in an inside edge along z.
fn walled_plate(wedge: f64) -> Brep {
    let (sin, cos) = fmath::sin_cos(wedge.to_radians());
    let far = [20.0 + 20.0 * cos, 10.0 + 20.0 * sin];
    extrude_on(
        &plane_xy(),
        polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [20.0, 10.0],
            far,
            [0.0, far[1]],
        ]),
        vec![],
        0.0,
        20.0,
    )
}

/// The wall's inside edge, the wall's side and the plate's top.
fn wall_edge(body: &Brep, wedge: f64) -> (EdgeId, FaceId, FaceId) {
    let e = edge_at(body, p3(20.0, 10.0, 10.0));
    let (sin, cos) = fmath::sin_cos(wedge.to_radians());
    let wall = plane_face(body, e, Vec3::new(sin, -cos, 0.0));
    let top = plane_face(body, e, Vec3::new(0.0, 1.0, 0.0));
    (e, wall, top)
}

/// SolidCraft `blend.rs::a_two_distance_chamfer_by_a_wall_runs_on_past_the_tops_end` (the
/// plain chamfer): 5 along the wall's side and 15 along the plate's top runs 5 past the top's
/// end at x 30, by an upright wall and one leaning back (a wedge of 120 degrees). Row
/// `PF4458`: the pin builds it (SolidCraft's test at the pin 22ba5d37ce; before, both
/// refused): the fill runs up to the top's end face continued (x 30), so it is the triangle of
/// its two sides less its tip past x 30, 5 long and as high as its line stands off the top
/// there, `5 * 5 sin(wedge) / (15 - 5 cos(wedge))`. Worked out from the two sides alone: 666.67
/// and 587.66 added, the pin's volumes. One face, one solid.
#[test]
fn a_two_distance_chamfer_by_a_wall_runs_on_past_the_tops_end() {
    for wedge in [90.0_f64, 120.0] {
        let what = format!("{wedge}");
        let body = walled_plate(wedge);
        let (e, wall, _) = wall_edge(&body, wedge);
        let (sin, cos) = fmath::sin_cos(wedge.to_radians());
        let tip = 5.0 * 5.0 * sin / (15.0 - 5.0 * cos);
        let full = 20.0 * 0.5 * (5.0 * 15.0 * sin - 5.0 * tip);
        let out = blend(&body, &[sides_ask(vec![e], 5.0, 15.0, wall)])
            .unwrap_or_else(|x| panic!("{what}: {x}"));
        full_clean(&out, &what);
        let added = vol(&out) - vol(&body);
        assert!(
            (added - full).abs() < 1e-6,
            "{what}: added {added} of {full}"
        );
        // the chamfer's face replaces the top, wholly under it; the top's end face runs on up
        // to it (the pin's counts: 8 faces before and after)
        assert_eq!(faces(&out), faces(&body), "{what}");
        for z in [0.0, 20.0] {
            assert!(
                has_vertex(&out, p3(30.0, 10.0 + tip, z), 1e-6),
                "{what}: {z}"
            );
        }
    }
}

/// SolidCraft `blend.rs::a_distance_and_angle_chamfer_by_a_wall_runs_on_past_the_tops_end`
/// (the plain chamfers): `d` along the wall's side at `angle` from it reaches
/// `d sin(angle) / sin(wedge + angle)` along the top: 8 at 60 and 5 at 80 degrees by an
/// upright wall (13.86 and 28.36), and 8 at 45 by a wall leaning back 30 (21.86), each past
/// the top's end at 10. Row `PF4458`: the pin builds each (SolidCraft's test at the pin
/// 22ba5d37ce), the fill run up to the top's end face continued: the triangle of its two
/// sides less its tip past x 30, its line meeting the plane x 30 as high as the tip is. Taken
/// along the top instead (SolidCraft's `flip`), the same distance and angle reach that far up
/// the wall, which is 20 long: where that fits, the chamfer builds, its vertices `d` along the
/// top and that far up the wall at both ends.
#[test]
fn a_distance_and_angle_chamfer_by_a_wall_runs_on_past_the_tops_end() {
    for (wedge, d, degrees) in [
        (90.0_f64, 8.0, 60.0_f64),
        (90.0, 5.0, 80.0),
        (120.0, 8.0, 45.0),
    ] {
        let what = format!("{wedge} degrees, {d} at {degrees}");
        let body = walled_plate(wedge);
        let (e, wall, top) = wall_edge(&body, wedge);
        let (sin, cos) = fmath::sin_cos(wedge.to_radians());
        let angle = degrees.to_radians();
        let reach = d * fmath::sin(angle) / fmath::sin(wedge.to_radians() + angle);
        assert!(reach > 10.0, "{what}: {reach}");
        let tip = (reach - 10.0) * d * sin / (reach - d * cos);
        let full = 20.0 * 0.5 * (d * reach * sin - (reach - 10.0) * tip);
        let out = blend(&body, &[angle_ask(vec![e], d, angle, wall)])
            .unwrap_or_else(|x| panic!("{what}: {x}"));
        full_clean(&out, &what);
        let added = vol(&out) - vol(&body);
        assert!(
            (added - full).abs() < 1e-6,
            "{what}: added {added} of {full}"
        );
        assert_eq!(faces(&out), faces(&body), "{what}");
        for z in [0.0, 20.0] {
            for v in [
                p3(20.0 + d * cos, 10.0 + d * sin, z),
                p3(30.0, 10.0 + tip, z),
            ] {
                assert!(has_vertex(&out, v, 1e-6), "{what}: no vertex at {v:?}");
            }
        }
        if reach < 20.0 {
            let out = blend(&body, &[angle_ask(vec![e], d, angle, top)])
                .unwrap_or_else(|x| panic!("{what} along the top: {x}"));
            full_clean(&out, &what);
            for z in [0.0, 20.0] {
                for v in [
                    p3(20.0 + d, 10.0, z),
                    p3(20.0 + reach * cos, 10.0 + reach * sin, z),
                ] {
                    assert!(has_vertex(&out, v, 1e-6), "{what}: no vertex at {v:?}");
                }
            }
        }
    }
}

/// SolidCraft `blend.rs::a_distance_and_angle_chamfer_reaching_past_the_carried_on_slab_is_smlibs`
/// (the plain chamfer; `..._keeps_smlibs_refusal` before the pin 22ba5d37ce): 5 along an
/// upright wall at 88.6 and 88.7 degrees reaches 204.59 and 220.33 along the top. Row
/// `PF4458`: the pin builds both, each filled up to the top's end continued (x 30): the
/// triangle of its two sides less its tip past x 30, `(reach - 10)^2 * 5 / reach` across. One
/// solid, the top replaced.
#[test]
fn a_distance_and_angle_chamfer_reaching_past_the_carried_on_slab_is_smlibs() {
    let body = walled_plate(90.0);
    let (e, wall, _) = wall_edge(&body, 90.0);
    for degrees in [88.6_f64, 88.7] {
        let what = format!("{degrees}");
        let angle = degrees.to_radians();
        let reach = 5.0 * fmath::tan(angle);
        let full = 20.0 * 0.5 * (5.0 * reach - (reach - 10.0) * (reach - 10.0) * 5.0 / reach);
        let out = blend(&body, &[angle_ask(vec![e], 5.0, angle, wall)])
            .unwrap_or_else(|x| panic!("{what}: {x}"));
        full_clean(&out, &what);
        let added = vol(&out) - vol(&body);
        assert!(
            (added - full).abs() < 1e-6,
            "{what}: added {added} of {full}"
        );
        assert_eq!(faces(&out), faces(&body), "{what}");
    }
}

/// SolidCraft `blend.rs::a_two_distance_chamfer_of_a_slots_floor_keeps_its_tied_face_past_the_rim_and_flip_swaps_it`
/// (the plain chamfers): a slot 4 wide cut along a rod r 10, 20 long, its flat floor 9.5 out,
/// on either side of the rod; each floor edge, alone and both together, chamfered 0.1 and
/// 0.2 fits, and the first distance is along the face named: the chamfer's ends on the rod's
/// end faces are the first distance along that face and the second along the other. Which
/// face SolidCraft gives the first distance where the faces tie, and the chamfers past the
/// rims it carries on, are SolidCraft's.
#[test]
fn a_two_distance_chamfer_of_a_slots_floor_keeps_its_tied_face_past_the_rim_and_flip_swaps_it() {
    let (big, w, h, length) = (10.0_f64, 2.0_f64, 9.5_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    for sx in [1.0, -1.0] {
        let (x0, x1) = if sx > 0.0 {
            (h, big + 1.0)
        } else {
            (-big - 1.0, -h)
        };
        let slot = block([x0, -w, -1.0], [x1, w, length + 1.0]);
        let body = cut(&rod, &slot);
        let es = [-1.0, 1.0].map(|sy| edge_at(&body, p3(sx * h, sy * w, length / 2.0)));
        let floor = plane_face(&body, es[0], Vec3::new(-sx, 0.0, 0.0));
        for (picked, sides) in [
            (&es[..1], &[-1.0][..]),
            (&es[1..], &[1.0][..]),
            (&es[..], &[-1.0, 1.0][..]),
        ] {
            for (d1, d2) in [(0.1, 0.2), (0.2, 0.1)] {
                for on_floor in [true, false] {
                    let what = format!(
                        "slot facing {sx}, {d1} and {d2}, floor first {on_floor}, {sides:?}"
                    );
                    let asks: Vec<_> = picked
                        .iter()
                        .map(|&e| {
                            let along = if on_floor {
                                floor
                            } else {
                                crate::sc::b3::face_of(&body, e, |s| {
                                    matches!(s, Surface::Plane(p) if Vec3::from(p.frame().z()).x.abs() < 1e-9)
                                })
                            };
                            sides_ask(vec![e], d1, d2, along)
                        })
                        .collect();
                    let out = blend(&body, &asks).unwrap_or_else(|x| panic!("{what}: {x}"));
                    full_clean(&out, &what);
                    let (on_f, on_w) = if on_floor { (d1, d2) } else { (d2, d1) };
                    for &sy in sides {
                        for z in [0.0, length] {
                            for v in [
                                p3(sx * h, sy * (w - on_f), z),
                                p3(sx * (h + on_w), sy * w, z),
                            ] {
                                assert!(has_vertex(&out, v, 1e-6), "{what}: no vertex at {v:?}");
                            }
                        }
                    }
                }
            }
        }
    }
}

fn l_bracket() -> (Brep, EdgeId) {
    let foot = block([0.0, 0.0, 0.0], [40.0, 20.0, 5.0]);
    let wall = block([0.0, 0.0, 0.0], [5.0, 20.0, 40.0]);
    let bracket = union(&foot, &wall);
    let e = edge_at(&bracket, p3(5.0, 10.0, 5.0));
    (bracket, e)
}

/// SolidCraft `blend.rs::an_l_bracket_inside_bend_past_both_faces_is_refused`: an L bracket
/// with 35 mm inside legs, its bend rounded 35, fits both faces exactly and adds the round's
/// section along the 20; at 36, past both faces, it is refused ([`refused`]).
#[test]
fn an_l_bracket_inside_bend_past_both_faces_is_refused() {
    let (bracket, e) = l_bracket();
    let fit = blend(&bracket, &[round_ask(vec![e], 35.0)]).unwrap();
    full_clean(&fit, "35");
    let want = 7500.0 + 20.0 * (1.0 - FRAC_PI_4) * 35.0 * 35.0;
    assert!(
        (vol(&fit) - want).abs() < 1e-6,
        "{} against {want}",
        vol(&fit)
    );
    refused(blend(&bracket, &[round_ask(vec![e], 36.0)]), "36");
}

/// SolidCraft `blend.rs::an_l_bracket_inside_bend_past_both_faces_is_refused` (the size
/// named): the refusal at 36 names a radius from 34.9 (the pin's, SMLib's step; it names
/// 34.99) to 35 (the faces' 35, the truth): here the faces' fit (no edge rolls over, the
/// pin's `RailLeavesFace`, PF3037): 35, both faces used up exactly (row PF6138: the pin's
/// fit margin, giving its 34.99, comes off an open bound only), and a round of it builds.
#[test]
fn an_l_bracket_inside_bend_past_both_faces_names_the_radius_that_fits() {
    let (bracket, e) = l_bracket();
    let fits = too_large(blend(&bracket, &[round_ask(vec![e], 36.0)]), "36");
    assert!((fits - 35.0).abs() < 1e-9, "{fits}");
    let at = blend(&bracket, &[round_ask(vec![e], fits)]).unwrap();
    full_clean(&at, "at the fit");
}

/// SolidCraft `blend.rs::chamfer_1_5_by_45_on_an_edge_meeting_a_widened_recess_floor_builds`
/// (#22188): an upright edge chamfered 1.5 at 45 degrees where it meets a widened recess's
/// floor whose side edge stops short of 1.5 (1 and 0.2) while the wall goes on: the chamfer's
/// triangle along the edge's 10, removed.
#[test]
fn chamfer_1_5_by_45_on_an_edge_meeting_a_widened_recess_floor_builds() {
    for side_edge_len in [1.0, 0.2] {
        let slab = block([0.0, 0.0, 0.0], [20.0, 20.0, 5.0]);
        let wall = block([10.0, 10.0, 5.0], [20.0, 20.0, 15.0]);
        let step = union(&slab, &wall);
        let deeper = block([0.0, 10.0 + side_edge_len, 2.0], [10.0, 20.0, 5.0]);
        let body = cut(&step, &deeper);
        let e = edge_at(&body, p3(10.0, 10.0, 10.0));
        let along = plane_face(&body, e, Vec3::new(-1.0, 0.0, 0.0));
        let out = blend(&body, &[angle_ask(vec![e], 1.5, FRAC_PI_4, along)])
            .unwrap_or_else(|x| panic!("{side_edge_len}: {x}"));
        full_clean(&out, &format!("{side_edge_len}"));
        let removed = 10.0 * 0.5 * 1.5 * 1.5;
        let got = vol(&body) - vol(&out);
        assert!(
            (got - removed).abs() < 1e-5,
            "{side_edge_len}: {got} against {removed}"
        );
    }
}

/// SolidCraft's `square_and_circular_tubes` (core#3429): an open square tube sharing its
/// sheet body with a separate circular tube.
fn square_and_circular_tubes() -> Brep {
    let res = scx_brep::Document::default().resolution();
    let square = polygon(&[[0.0, 0.0], [80.0, 0.0], [80.0, 80.0], [0.0, 80.0]]);
    let circle = vec![Segment::circle(p2(35.0, 35.0), 15.0, Sense::Forward)];
    let tube = |segs: Vec<Segment>| {
        let profile = scx_planar::Polycurve::new(segs, res).unwrap();
        with_cx(|cx| {
            scx_make::extrude_sheet(
                &profile,
                &plane_xy(),
                scx_make::Span::new(crate::sc::b3::mm(0.0), crate::sc::b3::mm(10.0)),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let (a, b) = (tube(square), tube(circle));
    with_cx(|cx| scx_stitch::gather(&[&a, &b], cx))
        .unwrap()
        .body
}

/// SolidCraft `blend.rs::a_corner_chamfer_beside_a_separate_circular_tube_builds`: the
/// square tube's corner edge chamfered 2, 5, 9 and 20, equal and by two distances (and
/// carried on, which here is the plain chamfer), builds with one face more and the check
/// finding what it found before (the sheet is open); 85 is refused as too large.
#[test]
fn a_corner_chamfer_beside_a_separate_circular_tube_builds() {
    let body = square_and_circular_tubes();
    let e = edge_at(&body, p3(0.0, 0.0, 5.0));
    let along = crate::sc::b3::face_of(&body, e, |_| true);
    let class = |b: &Brep| {
        with_cx(|cx| scx_check::check(b, cx, Scope::Full))
            .unwrap()
            .class
    };
    let open = class(&body);
    for d in [2.0, 5.0, 9.0, 20.0] {
        for (how, ask) in [
            ("equal", chamfer_ask(vec![e], d)),
            ("two distances", sides_ask(vec![e], d, d, along)),
        ] {
            let made = blend(&body, &[ask]).unwrap_or_else(|x| panic!("{how} {d}: {x}"));
            assert_eq!(class(&made), open, "{how} {d}");
            assert_eq!(faces(&made), faces(&body) + 1, "{how} {d}");
        }
    }
    let refused = blend(&body, &[chamfer_ask(vec![e], 85.0)]);
    assert!(
        matches!(refused, Err(InsertError::TooLarge { .. })),
        "85: {refused:?}"
    );
}

/// SolidCraft `blend.rs::a_corner_chamfer_beside_a_separate_circular_tube_builds` (the size
/// named, row `PF3038`): 85 is refused as too large, its fit (79.99, the rails leaving the
/// walls) built once as the pin does (#27797) and refused, so no size is named. The
/// chamfer's plane `x + y = d` meets the circular tube (centre (35, 35), r 15) from
/// `d = 70 - 15√2` (48.79): 79.99 breaks through it, and 48 builds. The pin builds 79.99
/// and names it (its check misses the crossing between the two shells, docs/12
/// `cross-shell-crossing-unchecked`).
#[test]
fn a_corner_chamfer_beside_a_separate_circular_tube_names_no_size_that_breaks_through() {
    let body = square_and_circular_tubes();
    let e = edge_at(&body, p3(0.0, 0.0, 5.0));
    let fits = too_large(blend(&body, &[chamfer_ask(vec![e], 85.0)]), "85");
    assert!(fits == 0.0, "{fits}");
    let through = blend(&body, &[chamfer_ask(vec![e], 79.99)]);
    assert!(
        matches!(through, Err(InsertError::BreaksThrough(_))),
        "79.99: {through:?}"
    );
    blend(&body, &[chamfer_ask(vec![e], 48.0)]).unwrap_or_else(|x| panic!("48: {x}"));
}
