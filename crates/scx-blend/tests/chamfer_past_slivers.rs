// Written for solidcorex. Apache-2.0.
//! Blends past the end of a face, against closed forms.
//!
//! - A window's edge chamfered past a sliver of wall across the window's inner corners, up to
//!   the wall's thickness (row `PF4948`, the pin's `tests/tangent_rollover.rs`, #30062, from
//!   SolidCraft #27668), on a flat wall and on a tube. The window's sides are walls the edge
//!   runs into: the blend is cut on their planes carried on up, whatever the size, never run on
//!   past them (row `PF6539`, `narrow_end.rs`).
//! - An edge ending on a flat face shorter than the chamfer, which turns tangentially into a
//!   curved wall: the chamfer runs on into that wall (row `PF4912`, the pin's `tests/blend.rs`,
//!   #29664; `carry_on.rs`).
//!
//! The third of the family, the concave chamfer as wide as its floor (#31660), is
//! `sc_d4_blend.rs`'s `a_concave_chamfer_as_wide_as_its_floor_ends_flush_with_the_outer_wall`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, NamedFit, PlanError, RollWhy, Size, WallFoot,
    blend_with,
};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{
    block, chamfer, chamfer_cut_under, common, cut, cylinder, edge_at, extrude_in, extrude_xy,
    frame, mm, p3, polygon, refused, round, sound, union, vol, with_cx,
};

/// The wall's thickness, the depth at which the window's sides turn into the cuts across its
/// inner corners, and the window's ceiling in [`wall_with_window`].
const WALL: f64 = 3.0;
const CORNER_CUT_AT: f64 = 2.6;
const CEILING: f64 = 45.0;

/// A wall 3 thick (x from 0 to 3, 60 along y, 60 tall) with a window through it from z = 15 to
/// z = 45. In plan the window's sides are `|y| = 15 + m x` from the outer face in to x =
/// `cut_at`, and from there it narrows by 1.05 per unit of x: with `cut_at` under the wall's
/// thickness its inner corners stay filled, and the ceiling is bounded there by the top edge of
/// a small wall that hangs from it. `cut_at` at the thickness is a window with whole corners.
fn wall_with_window(m: f64, cut_at: f64) -> Brep {
    let side = |x: f64| 15.0 + m * x;
    let mut half = vec![[-1.0, side(-1.0)]];
    if cut_at < WALL {
        half.push([cut_at, side(cut_at)]);
        half.push([3.5, side(cut_at) - 1.05 * (3.5 - cut_at)]);
    } else {
        half.push([3.5, side(3.5)]);
    }
    let mut pts: Vec<[f64; 2]> = half.iter().map(|p| [p[0], -p[1]]).collect();
    pts.extend(half.iter().rev().copied());
    let window = extrude_xy(polygon(&pts), Vec::new(), 15.0, CEILING);
    cut(&block([0.0, -30.0, 0.0], [WALL, 60.0, 60.0]), &window)
}

/// What an equal chamfer `d` of the window's outer top edge (x = 0, z = 45) takes: the wedge
/// `x + (z - 45) < d` between the planes of the window's sides continued upwards,
/// `|y| < 15 + m x`. Its section at x is `d - x` tall and `2 (15 + m x)` long, so it is
/// `15 d^2 + m d^3 / 3`, whatever the window's inner corners are.
fn window_chamfer_removed(m: f64, d: f64) -> f64 {
    15.0 * d * d + m * d * d * d / 3.0
}

/// The chamfer `d` of the window's outer top edge builds: sound, the closed form's volume, and
/// `faces` faces.
fn assert_window_chamfer_builds(m: f64, cut_at: f64, d: f64, faces: usize) {
    let what = format!("m {m} cut_at {cut_at} d {d}");
    let b = wall_with_window(m, cut_at);
    let done = chamfer_cut_under(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(&what, &done);
    let (v, want) = (vol(&done), vol(&b) - window_chamfer_removed(m, d));
    assert!(
        (v - want).abs() < 1e-6,
        "{what}: volume {v}, expected {want}"
    );
    assert_eq!(done.faces().len(), faces, "{what}: faces");
}

/// Past the wall's thickness, cut under sides that narrow with depth, the chamfer `d` ends on them
/// through the whole wall (row `PF6587`): the wedge under `z - 45 < d - x` between
/// `|y| < 15 + m x` over the thickness, `int_0^3 2 (15 + m x)(d - x) dx`.
fn assert_narrowing_window_builds(m: f64, d: f64) {
    let what = format!("m {m} d {d}");
    let b = wall_with_window(m, CORNER_CUT_AT);
    let done = chamfer_cut_under(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(&what, &done);
    let took = 30.0 * (WALL * d - WALL * WALL / 2.0)
        + 2.0 * m * (d * WALL * WALL / 2.0 - WALL * WALL * WALL / 3.0);
    let v = vol(&b) - vol(&done);
    assert!((v - took).abs() < 1e-6, "{what}: took {v}, expected {took}");
}

/// A chamfer past the filled corners that stops on the corners' walls carried up through the
/// ceiling (the default [`scx_blend::WallFoot::Stop`]) leaves the material over them: between
/// the window's side and the corner's cut, `(m + 1.05)(x - 2.6)` wide on each side and `d - x`
/// tall, `(m + 1.05)(d - 2.6)^3 / 3` in all.
#[test]
fn a_window_chamfer_that_stops_on_its_filled_corners_leaves_the_material_over_them() {
    // square sides (m 0) are not built so yet: row PF6617
    for m in [0.2, -0.2] {
        for d in [2.61, 2.8, 2.95] {
            let what = format!("m {m} d {d}");
            let b = wall_with_window(m, CORNER_CUT_AT);
            let done = chamfer(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &done);
            let t = d - CORNER_CUT_AT;
            let want = vol(&b) - window_chamfer_removed(m, d) + (m + 1.05) * t * t * t / 3.0;
            let v = vol(&done);
            assert!((v - want).abs() < 1e-6, "{what}: {v} against {want}");
            assert_eq!(done.faces().len(), 13, "{what}: faces");
        }
    }
}

/// The size a refusal names, which must be the pin's to 1e-6.
fn assert_names(what: &str, e: &InsertError, want: f64) {
    match e {
        InsertError::TooLarge { fits, .. } => {
            assert!((fits - want).abs() < 1e-6, "{what}: {fits} against {want}");
        }
        e => panic!("{what}: {e:?}"),
    }
}

/// The pin's `a_window_chamfer_that_stays_on_the_ceiling_builds`: up to the depth of the corner
/// cuts, and with whole corners up to the wall's thickness, where the ceiling is gone.
#[test]
fn a_window_chamfer_that_stays_on_the_ceiling_builds() {
    // the window in plan: 2 (15 + 0.2 x) over the thickness, less the two filled corners
    let area = 91.8 - 2.0 * 0.5 * 0.4 * (1.25 * 0.4);
    let v = vol(&wall_with_window(0.2, CORNER_CUT_AT));
    assert!((v - (10800.0 - 30.0 * area)).abs() < 1e-8, "{v}");
    for d in [2.0, 2.59, 2.600_01] {
        assert_window_chamfer_builds(0.2, CORNER_CUT_AT, d, 13);
    }
    for d in [2.8, 2.95] {
        assert_window_chamfer_builds(0.2, WALL, d, 11);
    }
    assert_window_chamfer_builds(0.2, WALL, WALL, 10);
}

/// The pin's `a_window_chamfer_past_its_filled_corners_builds_as_if_the_ceiling_went_on`: the
/// rail reaches the small wall's top edge past the chamfered edge's end; the top of each filled
/// corner is left as a flat shelf at the ceiling's height, two faces more.
#[test]
fn a_window_chamfer_past_its_filled_corners_builds_as_if_the_ceiling_went_on() {
    for d in [2.61, 2.8, 2.95] {
        assert_window_chamfer_builds(0.2, CORNER_CUT_AT, d, 15);
    }
}

/// The pin's `a_window_chamfer_past_filled_corners_between_the_edge_s_ends_builds`: square
/// sides, and sides that narrow with depth.
#[test]
fn a_window_chamfer_past_filled_corners_between_the_edge_s_ends_builds() {
    for m in [0.0, -0.2] {
        for d in [2.61, 2.8] {
            assert_window_chamfer_builds(m, CORNER_CUT_AT, d, 15);
        }
    }
}

/// The hair cases of the pin's
/// `a_window_chamfer_a_hair_past_its_filled_corners_names_the_size_that_fits`: past the corners
/// by 1e-4 to 1e-3 the closed form holds and the check is clean. The pin names 2.59 at 2.6001
/// and 2.6003, and builds 2.601, at each slope.
#[test]
fn a_window_chamfer_a_hair_past_its_filled_corners_builds() {
    for m in [0.2, 0.0, -0.2] {
        for d in [2.6001, 2.6003, 2.601] {
            assert_window_chamfer_builds(m, CORNER_CUT_AT, d, 15);
        }
    }
}

/// The pin's `a_window_round_past_its_filled_corners_names_the_radius_that_fits`: the round
/// would meet the shelf tangentially, so it is refused, naming the corner cuts' depth less the
/// fit margin.
#[test]
fn a_window_round_past_its_filled_corners_names_the_radius_that_fits() {
    for m in [0.2, 0.0] {
        for r in [2.61, 2.8, 2.95] {
            let b = wall_with_window(m, CORNER_CUT_AT);
            let e = refused(round(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], r));
            assert_names(&format!("m {m} r {r}"), &e, CORNER_CUT_AT - 0.01);
        }
    }
}

/// The wall's thickness itself, past the filled corners: the ceiling is gone but for a shelf
/// over each corner, and stopping on the corners' walls all of it. The pin refuses it, naming
/// the thickness less the fit margin.
#[test]
fn a_window_chamfer_of_the_wall_s_thickness_builds_past_its_filled_corners() {
    for m in [0.2, 0.0, -0.2] {
        assert_window_chamfer_builds(m, CORNER_CUT_AT, WALL, 14);
    }
    for m in [0.2, -0.2] {
        let b = wall_with_window(m, CORNER_CUT_AT);
        let done = chamfer(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], WALL)
            .unwrap_or_else(|e| panic!("m {m}: {e:?}"));
        sound("stopped", &done);
        let t = WALL - CORNER_CUT_AT;
        let want = vol(&b) - window_chamfer_removed(m, WALL) + (m + 1.05) * t * t * t / 3.0;
        assert!((vol(&done) - want).abs() < 1e-6, "m {m}: {}", vol(&done));
        assert_eq!(done.faces().len(), 12, "m {m}: faces");
    }
}

/// The pin's `a_window_chamfer_of_the_wall_s_thickness_or_more_names_a_size_that_fits`, past the
/// thickness: the rail leaves the ceiling across the wall's far face. The size named builds. With
/// square or narrowing sides the pin names the filled corners' depth, 2.59, where 2.99 builds;
/// with narrowing sides the size asked builds too.
#[test]
fn a_window_chamfer_of_the_wall_s_thickness_or_more_names_a_size_that_fits() {
    for (m, cut_at, sizes, fits, faces) in [
        (0.2, CORNER_CUT_AT, &[3.2, 5.0][..], WALL - 0.01, 15),
        (0.2, WALL, &[3.2, 5.0][..], WALL - 0.01, 11),
        (0.0, CORNER_CUT_AT, &[3.2][..], WALL - 0.01, 15),
        (-0.2, CORNER_CUT_AT, &[][..], WALL - 0.01, 15),
    ] {
        for &d in sizes {
            let b = wall_with_window(m, cut_at);
            let e = refused(chamfer_cut_under(
                &b,
                &[edge_at(&b, [0.0, 0.0, CEILING])],
                d,
            ));
            assert_names(&format!("m {m} cut_at {cut_at} d {d}"), &e, fits);
        }
        assert_window_chamfer_builds(m, cut_at, fits, faces);
    }
    assert_narrowing_window_builds(-0.2, 3.2);
}

/// Past the wall's thickness by less than the edge's accuracy, the chamfer is refused for its rail
/// off the ceiling, and names the thickness less the fit margin as it does further past. The
/// pin names 2.99 at slope 0.2 and the filled corners' depth, 2.59, at slopes 0 and -0.2. With
/// narrowing sides it builds, as further past.
#[test]
fn a_window_chamfer_a_hair_past_the_wall_s_thickness_names_a_size_that_fits() {
    for d in [3.000_001, 3.000_01, 3.000_1] {
        assert_narrowing_window_builds(-0.2, d);
        for m in [0.2, 0.0] {
            let b = wall_with_window(m, CORNER_CUT_AT);
            let e = refused(chamfer_cut_under(
                &b,
                &[edge_at(&b, [0.0, 0.0, CEILING])],
                d,
            ));
            assert_names(&format!("m {m} d {d}"), &e, WALL - 0.01);
        }
    }
}

/// Row `PF6539`, cut under the walls, and with whole corners stopping on them too (with filled
/// corners it stops on those and builds, row `PF6617`, `window_blend_ends.rs`): the chamfer's rail
/// leaves the ceiling across the wall's far face, so it is refused, naming the thickness less the fit
/// margin; before, it was run on past the window's sides and capped square where they end
/// (159.12 taken at 3.2, where the wedge between the sides' planes holds 155.16). At the
/// thickness, with whole corners, it still builds [`window_chamfer_removed`].
#[test]
fn a_window_chamfer_deeper_than_the_wall_is_not_run_on_past_the_sides() {
    let m = 0.2;
    for cut_at in [CORNER_CUT_AT, WALL] {
        let b = wall_with_window(m, cut_at);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for d in [3.2, 5.0] {
            let stopped = (cut_at >= WALL).then(|| chamfer(&b, &e, d));
            for got in stopped.into_iter().chain([chamfer_cut_under(&b, &e, d)]) {
                match refused(got) {
                    InsertError::TooLarge { fits, .. } => {
                        assert!((fits - (WALL - 0.01)).abs() < 1e-6, "{cut_at} {d}: {fits}");
                    }
                    e => panic!("{cut_at} {d}: {e:?}"),
                }
            }
        }
    }
    let b = wall_with_window(m, WALL);
    for d in [WALL - 0.01, WALL] {
        let done = chamfer(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], d).unwrap();
        sound("whole corners", &done);
        let want = vol(&b) - window_chamfer_removed(m, d);
        assert!(
            (vol(&done) - want).abs() < 1e-6,
            "{d}: {} against {want}",
            vol(&done)
        );
    }
}

/// Row `PF6539`'s control: deep enough to pass over the wall's top, 15 above the window, the
/// chamfer 16 builds with whole corners. What it takes is the wedge between the sides' planes
/// under the top, `2 (15 + m x) min(15, 16 - x)` over the thickness: `1290 + 377 m / 3`.
#[test]
fn a_window_chamfer_over_the_wall_s_top_takes_the_wedge_between_the_sides() {
    for m in [0.2, 0.5] {
        let b = wall_with_window(m, WALL);
        let e = [edge_at(&b, [0.0, 0.0, CEILING])];
        for blend in [chamfer, chamfer_cut_under] {
            let done = blend(&b, &e, 16.0).unwrap_or_else(|e| panic!("m {m}: {e:?}"));
            sound(&format!("m {m}"), &done);
            let (took, want) = (vol(&b) - vol(&done), 1290.0 + 377.0 * m / 3.0);
            assert!((took - want).abs() < 1e-6, "m {m}: {took} against {want}");
            assert_eq!(done.faces().len(), 10, "m {m}: faces");
        }
    }
}

/// What an equal chamfer `d` of the edge at `at` answers: under [`scx_blend::WallFoot::Stop`],
/// then cut under.
fn both_ways(b: &Brep, at: [f64; 3], d: f64) -> [Result<Brep, InsertError>; 2] {
    [chamfer, chamfer_cut_under].map(|blend| blend(b, &[edge_at(b, at)], d))
}

/// A bore up into the window's ceiling, its mouth across the chamfer's rail (t2 1222eN),
/// answered alike wherever the bore's seam is. Cut under, it is refused as any feature the chamfer
/// opens is; stopped on the corners' walls it builds (row `PF6617`). It takes what it takes of the
/// window without the bore, `15 d^2 + m d^3 / 3 - (m + 1.05)(d - 2.6)^3 / 3`, less the bore's part
/// of it: over the half of the bore's disc before the rail, `d - x` tall, `2 r^3 / 3`. With the
/// seam at the rail, the mouth's one edge has its ends and its middle on the rail.
#[test]
fn a_window_chamfer_whose_rail_crosses_a_bore_answers_alike_wherever_the_bores_seam_is() {
    let (m, d, r) = (0.2, 2.8, 0.05);
    let plain = wall_with_window(m, CORNER_CUT_AT);
    let t: f64 = d - CORNER_CUT_AT;
    let took = window_chamfer_removed(m, d) - (m + 1.05) * t * t * t / 3.0 - 2.0 * r * r * r / 3.0;
    let mut under = Vec::new();
    for x in [
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ] {
        let f = frame([d, 0.0, CEILING - 1.0], [0.0, 0.0, 1.0], x);
        let bore = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(4.0), cx).unwrap().body);
        let b = cut(&plain, &bore);
        let [stop, cut_under] = both_ways(&b, [0.0, 0.0, CEILING], d);
        let done = stop.unwrap_or_else(|e| panic!("seam {x:?}: {e:?}"));
        sound(&format!("seam {x:?}"), &done);
        let v = vol(&b) - vol(&done);
        assert!((v - took).abs() < 1e-6, "seam {x:?}: {v} against {took}");
        match cut_under {
            Err(e) => under.push(core::mem::discriminant(&e)),
            Ok(_) => panic!("seam {x:?}: built cut under"),
        }
    }
    assert!(under.windows(2).all(|w| w[0] == w[1]), "{under:?}");
}

/// One inner corner filled, the other whole: each end of the chamfer is read on its own.
#[test]
fn a_window_chamfer_past_one_filled_corner_builds() {
    let m = 0.2;
    let filled = wall_with_window(m, CORNER_CUT_AT);
    // the corner at y < 0 cut away again
    let side = |x: f64| -(15.0 + m * x);
    let open = extrude_xy(
        polygon(&[
            [-1.0, side(-1.0)],
            [4.0, side(4.0)],
            [4.0, 0.0],
            [-1.0, 0.0],
        ]),
        Vec::new(),
        15.0,
        CEILING,
    );
    let b = cut(&filled, &open);
    let done = chamfer_cut_under(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], 2.8).unwrap();
    sound("one corner", &done);
    let (took, want) = (vol(&b) - vol(&done), window_chamfer_removed(m, 2.8));
    assert!((took - want).abs() < 1e-6, "{took} against {want}");
    assert_eq!(done.faces().len(), 13);
}

/// A pocket cut into the window's side at y = 15, under the ceiling, a triangle in x and z
/// whose apex touches the side's top edge at (`x`, `z`) and splits it.
fn touch_side_edge(b: &Brep, x: f64, z: f64) -> Brep {
    let f = frame([0.0, 15.5, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let apex = polygon(&[[x, z], [x - 0.3, z - 5.0], [x + 0.3, z - 5.0]]);
    cut(b, &extrude_in(&f, apex, Vec::new(), 0.0, 1.5))
}

/// A side edge split at a vertex is one side: the chamfer past its far end takes what it takes
/// of the window without the pocket, on the wall and on the tube.
#[test]
fn a_window_chamfer_past_a_split_side_edge_builds_as_past_a_whole_one() {
    let b = touch_side_edge(&wall_with_window(0.0, CORNER_CUT_AT), 1.5, CEILING);
    let done = chamfer_cut_under(&b, &[edge_at(&b, [0.0, 0.0, CEILING])], 2.8).unwrap();
    sound("wall", &done);
    let (took, want) = (vol(&b) - vol(&done), window_chamfer_removed(0.0, 2.8));
    assert!((took - want).abs() < 1e-6, "{took} against {want}");

    let b = touch_side_edge(&tube_with_window(10.0), -42.0, 165.0);
    let done = chamfer_cut_under(&b, &[edge_at(&b, [-TUBE, 0.0, 165.0])], 2.9).unwrap();
    sound("tube", &done);
    let (took, want) = (vol(&b) - vol(&done), tube_chamfer_removed(2.9));
    assert!((took - want).abs() < 1e-5, "{took} against {want}");
}

/// The tube window's sliver at y > 0 bevelled from the ceiling's corner down: a fourth face at
/// the side edge's far end, beside the one wall there the chamfer may cut.
fn tube_with_bevelled_sliver() -> Brep {
    let f = frame([-45.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let bevel = polygon(&[[15.0, 165.0], [14.5, 150.0], [15.0, 150.0]]);
    cut(
        &tube_with_window(10.0),
        &extrude_in(&f, bevel, Vec::new(), 0.0, 10.0),
    )
}

/// Cut under, the chamfer opens the side's plane over the bevel's top edge, `y = 15` at the
/// ceiling's height, and leaves the bevelled sliver touching the part along it: refused, naming
/// a face it has no business with, the wall past the same vertex being no licence for the
/// bevel (t2 1222eN).
#[test]
fn a_tube_window_chamfer_that_reaches_a_bevel_at_its_side_edges_far_end_is_refused() {
    let b = tube_with_bevelled_sliver();
    let e = refused(chamfer_cut_under(
        &b,
        &[edge_at(&b, [-TUBE, 0.0, 165.0])],
        2.9,
    ));
    let InsertError::Unrolled {
        why: RollWhy::Blocked { face },
        ..
    } = e
    else {
        panic!("{e:?}");
    };
    // the bevel: the one face from the ceiling's corner down to (14.5, 150)
    let on = |p: [f64; 3]| {
        let near = |v: scx_brep::Vertex<'_>| (v.point() - p3(p)).length() < 1e-6;
        let f = b.face(face).unwrap();
        f.uses()
            .any(|u| near(u.edge().start()) || near(u.edge().end()))
    };
    assert!(
        on([-40.0, 15.0, 165.0]) && on([-40.0, 14.5, 150.0]),
        "{face:?}"
    );
}

/// A groove in the tube window's ceiling that narrows to a point at the side edge's far end:
/// its walls stand at that vertex, the chamfer cuts them, and it is refused as any opened
/// feature is, though the wall past the same vertex is one it may cut.
#[test]
fn a_tube_window_chamfer_that_cuts_a_groove_from_its_side_edges_far_end_is_refused() {
    let groove = extrude_xy(
        polygon(&[[-40.0, 15.0], [-42.0, 14.0], [-42.0, 13.0]]),
        Vec::new(),
        164.0,
        166.0,
    );
    let b = cut(&tube_with_window(10.0), &groove);
    for r in both_ways(&b, [-TUBE, 0.0, 165.0], 2.9) {
        let kind = refused(r).kind();
        assert!(
            matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
            "{kind:?}"
        );
    }
}

/// A second window under the first, its top edge at z = 9: a round there past its filled
/// corners has no builder, so the two asked together are refused, whichever is asked first,
/// and never built with that end left to the chamfer's route.
#[test]
fn a_window_chamfer_asked_with_an_end_that_is_not_built_is_refused() {
    let m = 0.2;
    let low = {
        let half = [[-1.0, 14.8], [2.6, 15.52], [3.5, 14.575]];
        let mut pts: Vec<[f64; 2]> = half.iter().map(|p| [p[0], -p[1]]).collect();
        pts.extend(half.iter().rev().copied());
        extrude_xy(polygon(&pts), Vec::new(), 3.0, 9.0)
    };
    let b = cut(&wall_with_window(m, CORNER_CUT_AT), &low);
    let ask = |z: f64, size: Size, section: Section| BlendAsk {
        edges: vec![edge_at(&b, [0.0, 0.0, z])],
        size,
        section,
    };
    let flat = |z: f64| ask(z, Size::Chamfer(Chamfer::Equal(mm(2.8))), Section::Chord);
    let ball = ask(9.0, Size::Radius(mm(2.8)), Section::Circle);
    let opts = BlendOptions {
        wall_foot: WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    let both = |asks: &[BlendAsk]| {
        with_cx(|cx| blend_with(&b, asks, &opts, cx).map(|made| made.done.body))
    };
    for asks in [[flat(CEILING), ball.clone()], [ball.clone(), flat(CEILING)]] {
        let e = refused(both(&asks));
        assert!(
            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
            "{e:?}"
        );
    }
    let done = both(&[flat(CEILING), flat(9.0)]).unwrap();
    sound("two chamfers", &done);
    let (took, want) = (vol(&b) - vol(&done), 2.0 * window_chamfer_removed(m, 2.8));
    assert!((took - want).abs() < 1e-6, "{took} against {want}");
}

/// The size a refusal names is part of the operation: on a budget that holds the blend and its
/// advice the refusal names it; on one unit less, and on what the blend alone used, the
/// operation answers that its budget is spent, naming the limit it was given.
#[test]
fn a_window_chamfer_s_size_advice_stays_on_the_operation_s_budget() {
    let b = wall_with_window(0.2, CORNER_CUT_AT);
    let e = edge_at(&b, [0.0, 0.0, CEILING]);
    let doc = Document::default();
    for (size, section) in [
        (Size::Radius(mm(2.8)), Section::Circle),
        (Size::Chamfer(Chamfer::Equal(mm(3.2))), Section::Chord),
    ] {
        let ask = [BlendAsk {
            edges: vec![e],
            size,
            section,
        }];
        let at = |limit: u64| {
            let opts = BlendOptions {
                wall_foot: WallFoot::CutUnder,
                named_fit: NamedFit::Estimated,
                ..BlendOptions::default()
            };
            let mut own = PlainCx::with_budget(limit);
            let e = blend_with(&b, &ask, &opts, &mut own.cx(&doc)).unwrap_err();
            (e, own.charged())
        };
        let (named, used) = at(u64::MAX);
        assert!(matches!(named, InsertError::TooLarge { .. }), "{named:?}");
        assert!(matches!(at(used).0, InsertError::TooLarge { .. }));
        for limit in [used - 1, used / 2, 1] {
            match at(limit).0 {
                InsertError::Exhausted(x) | InsertError::Plan(PlanError::Exhausted(x)) => {
                    assert_eq!(x.limit, limit);
                }
                e => panic!("{limit} of {used}: {e:?}"),
            }
        }
    }
}

/// The build that shows the named size is on the same budget: on any limit between what the
/// refusal took and what its check took, the answer is the size or a spent budget, never a
/// refusal that has lost its size because the check could not end.
#[test]
fn a_window_chamfer_s_size_check_that_runs_out_is_no_answer_about_the_size() {
    let b = wall_with_window(0.2, CORNER_CUT_AT);
    let e = edge_at(&b, [0.0, 0.0, CEILING]);
    let doc = Document::default();
    for (size, section) in [
        (Size::Radius(mm(2.8)), Section::Circle),
        (Size::Chamfer(Chamfer::Equal(mm(3.2))), Section::Chord),
    ] {
        let ask = [BlendAsk {
            edges: vec![e],
            size,
            section,
        }];
        let at = |limit: u64, named_fit: NamedFit| {
            let opts = BlendOptions {
                wall_foot: WallFoot::CutUnder,
                named_fit,
                ..BlendOptions::default()
            };
            let mut own = PlainCx::with_budget(limit);
            let e = blend_with(&b, &ask, &opts, &mut own.cx(&doc)).unwrap_err();
            (e, own.charged())
        };
        let (_, refusal) = at(u64::MAX, NamedFit::Estimated);
        let (named, whole) = at(u64::MAX, NamedFit::Built);
        assert!(matches!(named, InsertError::TooLarge { .. }), "{named:?}");
        assert!(whole > refusal, "{whole} {refusal}");
        let mut spent = 0;
        for k in 0..=32 {
            let limit = refusal + (whole - refusal) * k / 32;
            match at(limit, NamedFit::Built).0 {
                InsertError::Exhausted(x) => {
                    assert_eq!(x.limit, limit);
                    spent += 1;
                }
                e => assert_eq!(e, named, "{limit} of {whole}"),
            }
        }
        assert!(spent > 0, "no limit ran out");
    }
}

/// The tube's outer radius in [`tube_with_window`].
const TUBE: f64 = 45.5;

/// A tube (outer radius 45.5, wall 3, 180 tall) with a window cut by a box 30 wide and 150 tall
/// from x = -50, `depth` long. At depth 10 the box's inner corners (-40, +-15) lie inside the
/// wall, and the ceiling ends there at a sliver of the box's end plane 0.64 wide; at 11 the box
/// passes through the wall.
fn tube_with_window(depth: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let tube = cut(
        &cylinder([0.0; 3], up, TUBE, 180.0),
        &cylinder([0.0; 3], up, TUBE - WALL, 180.0),
    );
    cut(&tube, &block([-50.0, -15.0, 15.0], [depth, 30.0, 150.0]))
}

/// The size at which a blend of the tube window's outer top edge reaches the box's inner
/// corners at depth 10: 2.77998.
fn reaches_the_slivers() -> f64 {
    TUBE - 1825.0_f64.sqrt()
}

/// What an equal chamfer `d` of the tube window's outer top edge takes: the wedge
/// `rho > 45.5 - d + (z - 165)` between `|y| < 15`. At radius `rho` it is `rho - (45.5 - d)`
/// tall over an arc `2 rho asin(15 / rho)` long; Simpson's rule over `rho`.
fn tube_chamfer_removed(d: f64) -> f64 {
    let lo = TUBE - d;
    let f = |rho: f64| 2.0 * rho * fmath::asin(15.0 / rho) * (rho - lo);
    let n = 2000_u32;
    let h = d / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(lo + f64::from(i) * h))
        .sum();
    (f(lo) + inner + f(TUBE)) * h / 3.0
}

/// The pin's `a_tube_window_chamfer_past_its_slivers_builds_as_if_the_ceiling_went_on`.
#[test]
fn a_tube_window_chamfer_past_its_slivers_builds_as_if_the_ceiling_went_on() {
    for (depth, d, faces) in [
        (10.0, 2.5, 11),
        (10.0, 2.7775, 11),
        (10.0, 2.7805, 13),
        (10.0, 2.8, 13),
        (10.0, 2.9, 13),
        (10.0, 2.99, 13),
        (11.0, 2.9, 9),
        (11.0, 2.99, 9),
    ] {
        let what = format!("depth {depth} d {d}");
        let b = tube_with_window(depth);
        let done = chamfer_cut_under(&b, &[edge_at(&b, [-TUBE, 0.0, 165.0])], d)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &done);
        let (took, want) = (vol(&b) - vol(&done), tube_chamfer_removed(d));
        assert!((took - want).abs() < 1e-5, "{what}: {took} against {want}");
        assert_eq!(done.faces().len(), faces, "{what}: faces");
    }
}

/// The tube window's chamfer stopping on the slivers' plane x = -40 carried up leaves the
/// material over them: between the sides and that plane, past `rho = lo` (`lo = 45.5 - d`),
/// `rho - lo` tall; Simpson's rule over `|y|` from `sqrt(lo^2 - 40^2)` to 15, and over x.
#[test]
fn a_tube_window_chamfer_that_stops_on_its_slivers_leaves_the_material_over_them() {
    let simpson = |lo: f64, hi: f64, f: &dyn Fn(f64) -> f64| {
        let n = 200_u32;
        let h = (hi - lo) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(lo + f64::from(i) * h))
            .sum();
        (f(lo) + inner + f(hi)) * h / 3.0
    };
    for d in [2.8, 2.9, 2.99] {
        let lo = TUBE - d;
        let kept = 2.0
            * simpson((lo * lo - 1600.0).sqrt(), 15.0, &|y| {
                simpson((lo * lo - y * y).sqrt(), 40.0, &|x| fmath::hypot(x, y) - lo)
            });
        let b = tube_with_window(10.0);
        let done = chamfer(&b, &[edge_at(&b, [-TUBE, 0.0, 165.0])], d)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&format!("d {d}"), &done);
        let (took, want) = (vol(&b) - vol(&done), tube_chamfer_removed(d) - kept);
        assert!((took - want).abs() < 1e-5, "{d}: {took} against {want}");
        assert_eq!(done.faces().len(), 11, "{d}: faces");
    }
}

/// The pin's `a_tube_window_blend_that_is_not_built_names_a_size_that_fits`.
#[test]
fn a_tube_window_blend_that_is_not_built_names_a_size_that_fits() {
    let b = tube_with_window(10.0);
    let e = [edge_at(&b, [-TUBE, 0.0, 165.0])];
    let slivers = reaches_the_slivers() - 0.01;
    assert_names("round 2.9", &refused(round(&b, &e, 2.9)), slivers);
    assert_names(
        "chamfer 3.2",
        &refused(chamfer_cut_under(&b, &e, 3.2)),
        WALL - 0.01,
    );
}

/// Half a ring (radii 6 and 11, 12 high, x <= 0) with a 3 x 5 tab on its end (x 0..3, y 6..11),
/// the tab's end face turned `skew` about its corner on the inner wall.
fn half_ring_with_tab(skew: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let ring = cut(
        &cylinder([0.0; 3], up, 11.0, 12.0),
        &cylinder([0.0; 3], up, 6.0, 12.0),
    );
    let half = cut(&ring, &block([0.0, -12.0, 0.0], [12.0, 24.0, 12.0]));
    let (s, c) = (fmath::sin(skew), fmath::cos(skew));
    let end = [[-20.0, -20.0], [3.0, -20.0], [3.0, 30.0], [-20.0, 30.0]].map(|[x, y]| {
        let (u, w) = (x - 3.0, y - 6.0);
        [3.0 + c * u - s * w, 6.0 + s * u + c * w]
    });
    let tab = common(
        &block([0.0, 6.0, 0.0], [4.0, 5.0, 12.0]),
        &extrude_xy(polygon(&end), Vec::new(), -1.0, 13.0),
    );
    union(&half, &tab)
}

/// `int_-1^0 (1 + x)(r - sqrt(r^2 - x^2)) dx`.
fn lune(r: f64) -> f64 {
    let q = r * r - 1.0;
    r / 2.0
        - (q.sqrt() / 2.0 + r * r / 2.0 * fmath::asin(1.0 / r))
        - (q * q.sqrt() - r * r * r) / 3.0
}

/// The pin's `a_chamfer_deeper_than_the_face_its_edge_ends_on_runs_on_into_the_wall_past_it`:
/// the tab's top outer edge at x = 3 chamfered 4. The tab's face y = 6 is tangent to the inner
/// wall at (0, 6). The chamfer takes the 4 x 4 triangle along the tab's 5 (40) less what of it
/// is air past the outer wall, and of the inner wall's rim past y = 6 the sliver
/// `int_-1^0 (1 + x)(6 - sqrt(36 - x^2)) dx`.
#[test]
fn a_chamfer_deeper_than_the_face_its_edge_ends_on_runs_on_into_the_wall_past_it() {
    for skew in [0.0, 7.6e-6] {
        let b = half_ring_with_tab(skew);
        let before = PI * 85.0 / 2.0 * 12.0 + 180.0 - 150.0 * fmath::tan(skew);
        assert!((vol(&b) - before).abs() < 1e-6, "{}", vol(&b));
        let want = before - 40.0 + lune(11.0) - lune(6.0);
        let done = chamfer(&b, &[edge_at(&b, [3.0, 8.5, 12.0])], 4.0)
            .unwrap_or_else(|e| panic!("skew {skew}: {e:?}"));
        sound(&format!("skew {skew}"), &done);
        // turned, the chamfer's own volume moves by far less than the 0.007 of the sliver
        let near = if skew == 0.0 { 1e-6 } else { 5e-4 };
        let v = vol(&done);
        assert!((v - want).abs() < near, "skew {skew}: {v} against {want}");
    }
}

/// The tab's chamfer 4 where a hole drilled down through the tab (radius 0.5, at x 1, y 8.5)
/// takes the middle of the chamfer's face: the same cut, less the `x + 1` of it over the hole,
/// `2 pi r^2`. A hole of 1.5 takes the run-out's inside point too, which it cannot build: the
/// blend answers, and refuses the tab's top, which it would take whole with the hole's mouth in it.
#[test]
fn a_chamfer_past_a_narrow_face_runs_on_beside_a_hole_through_its_middle() {
    let drilled = |r: f64| {
        let up = [0.0, 0.0, 1.0];
        cut(
            &half_ring_with_tab(0.0),
            &cylinder([1.0, 8.5, -1.0], up, r, 20.0),
        )
    };
    let blend = |b: &Brep| chamfer(b, &[edge_at(b, [3.0, 8.5, 12.0])], 4.0);
    let (b, r) = (drilled(0.5), 0.5);
    let done = blend(&b).unwrap();
    sound("hole", &done);
    let want = 40.0 - lune(11.0) + lune(6.0) - 2.0 * PI * r * r;
    let took = vol(&b) - vol(&done);
    assert!((took - want).abs() < 1e-6, "{took} against {want}");
    let refused = blend(&drilled(1.5));
    assert!(
        matches!(refused, Err(InsertError::Consumed { loops: 2, .. })),
        "{refused:?}"
    );
}
