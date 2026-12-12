// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel rounds of outlines of arcs and lines (`crates/kernel-solidcore/src/tests.rs`,
//! row PF3018) as scx library tests: a D, a stadium, a lens, a rounded rectangle with tiny
//! straight ends and a plate with a half-round bump, their top edges rounded, each against its
//! closed form or an exact quadrature of its slices. Each test names its SolidCraft test.
//! SolidCraft's checks of its meshes' volumes (the removal read from two meshes converging on
//! the exact one) are its mesher's; here the exact volumes are read, and the mesh points are
//! checked inside the source outline.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{
    arc, chain, edges_at, extrude_xy, line, mesh_points, refused, rel, round, sound, vol,
};

/// A section's area and its centroid's distance from the edge: a round of radius `r` on a
/// right-angled convex edge takes `r² (1 - π/4)`, centred `r (10 - 3π) / (3 (4 - π))` in.
fn corner(r: f64) -> (f64, f64) {
    (
        r * r * (1.0 - PI / 4.0),
        r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
    )
}

/// The D: the half disc of radius 10 above the x axis, 15 high.
fn d_prism() -> Brep {
    extrude_xy(
        vec![
            arc([0.0, 0.0], 10.0, 0.0, PI),
            line([-10.0, 0.0], [10.0, 0.0]),
        ],
        vec![],
        0.0,
        15.0,
    )
}

/// `tests.rs::fillet_an_open_curved_edge`: the D's round top edge alone at R2, ending at the
/// flat wall's sharp corners: by Pappus, the section `r² (1 - π/4)` half a turn round the
/// circle through its centroid, `10 - c`.
#[test]
fn fillet_an_open_curved_edge() {
    let b = d_prism();
    let f = round(&b, &edges_at(&b, &[[0.0, 10.0, 15.0]]), 2.0).unwrap();
    sound("D arc", &f);
    let (a, c) = corner(2.0);
    let want = a * (10.0 - c) * PI;
    let removed = vol(&b) - vol(&f);
    assert!(rel(removed, want) < 1e-9, "{removed} vs {want}");
}

/// `tests.rs::fillet_smooth_arc_and_line_loop_keeps_exact_removal`: a stadium (two 20 mm
/// lines and two half circles of radius 10, four tangent joints) rounded R0.5 all round: the
/// section along the lines and, by Pappus, a whole turn round the circle through its
/// centroid; no joint takes a sharp corner's mitre.
#[test]
fn fillet_smooth_arc_and_line_loop_keeps_exact_removal() {
    let body = extrude_xy(
        vec![
            line([-10.0, -10.0], [10.0, -10.0]),
            arc([10.0, 0.0], 10.0, -PI / 2.0, PI),
            line([10.0, 10.0], [-10.0, 10.0]),
            arc([-10.0, 0.0], 10.0, PI / 2.0, PI),
        ],
        vec![],
        0.0,
        15.0,
    );
    let edges = edges_at(
        &body,
        &[
            [0.0, -10.0, 15.0],
            [20.0, 0.0, 15.0],
            [0.0, 10.0, 15.0],
            [-20.0, 0.0, 15.0],
        ],
    );
    let f = round(&body, &edges, 0.5).unwrap();
    sound("stadium", &f);
    let (a, c) = corner(0.5);
    let want = a * (40.0 + 2.0 * PI * (10.0 - c));
    let removed = vol(&body) - vol(&f);
    assert!(rel(removed, want) < 1e-9, "{removed} vs {want}");
}

/// `tests.rs::fillet_rounded_rectangle_with_tiny_end_edges` (#2498): a 26.4 x 8.6 rectangle
/// with R4.29 corners leaves 0.02 mm straight ends; its top outline rounded R2, as all eight
/// picks, the tiny end alone or the picks the other way round (each with its tangent chain):
/// 18 faces, 40 edges, 24 vertices, the section along the straight sides and four quarter
/// turns by Pappus. R9 is refused.
#[test]
fn fillet_rounded_rectangle_with_tiny_end_edges() {
    let (w, h, r, height) = (26.4, 8.6, 4.29, 8.4);
    let p = |x: f64, y: f64| [10.0 + x, 10.0 + y];
    let body = extrude_xy(
        vec![
            line(p(r, 0.0), p(w - r, 0.0)),
            arc(p(w - r, r), r, -PI / 2.0, PI / 2.0),
            line(p(w, r), p(w, h - r)),
            arc(p(w - r, h - r), r, 0.0, PI / 2.0),
            line(p(w - r, h), p(r, h)),
            arc(p(r, h - r), r, PI / 2.0, PI / 2.0),
            line(p(0.0, h - r), p(0.0, r)),
            arc(p(r, r), r, PI, PI / 2.0),
        ],
        vec![],
        0.0,
        height,
    );
    let picks = [
        [23.2, 10.0, 8.4],
        [35.143_488_091_290_28, 11.256_511_908_709_71, 8.4],
        [11.256_511_908_709_715, 11.256_511_908_709_712, 8.4],
        [10.0, 14.3, 8.4],
        [11.256_511_908_709_713, 17.343_488_091_290_293, 8.4],
        [23.2, 18.6, 8.4],
        [35.143_488_091_290_28, 17.343_488_091_290_29, 8.4],
        [36.4, 14.3, 8.4],
    ];
    let radius = 2.0;
    let (a, c) = corner(radius);
    let removed = a * (2.0 * (w + h - 4.0 * r) + 2.0 * PI * (r - c));
    let whole = vol(&body);
    for selection in [
        picks.to_vec(),
        vec![picks[3]],
        picks.iter().rev().copied().collect(),
    ] {
        let edges = chain(&body, &edges_at(&body, &selection));
        let f = round(&body, &edges, radius).unwrap();
        sound("rounded rectangle", &f);
        assert_eq!(
            (f.faces().count(), f.edges().count(), f.vertices().count()),
            (18, 40, 24)
        );
        let actual = whole - vol(&f);
        assert!(rel(actual, removed) < 1e-9, "{actual} vs {removed}");
    }
    let all = edges_at(&body, &picks);
    let _ = refused(round(&body, &all, 9.0));
}

/// `tests.rs::fillet_sharp_arc_and_arc_loop`: the lens where two discs of radius 10 with
/// centres 10 apart overlap, 15 high, its two top arcs rounded R0.5. Each slice at the round's
/// angle θ is the lens of the discs shrunk by `0.5 (1 - cos θ)`, so the removal is the
/// quadrature of the lens areas lost over the round's height. The mesh's points stay in the
/// lens.
#[test]
fn fillet_sharp_arc_and_arc_loop() {
    let body = extrude_xy(
        vec![
            arc([-5.0, 0.0], 10.0, -PI / 3.0, 2.0 * PI / 3.0),
            arc([5.0, 0.0], 10.0, 2.0 * PI / 3.0, 2.0 * PI / 3.0),
        ],
        vec![],
        0.0,
        15.0,
    );
    let f = round(
        &body,
        &edges_at(&body, &[[5.0, 0.0, 15.0], [-5.0, 0.0, 15.0]]),
        0.5,
    )
    .unwrap();
    sound("lens", &f);
    for p in mesh_points(&f, 0.01) {
        assert!(
            fmath::hypot(p.x - 5.0, p.y) <= 10.0 + 1e-9
                && fmath::hypot(p.x + 5.0, p.y) <= 10.0 + 1e-9,
            "outside the lens: {p:?}"
        );
    }
    let lens =
        |rho: f64| 2.0 * rho * rho * fmath::acos(5.0 / rho) - 10.0 * (rho * rho - 25.0).sqrt();
    let quad = |n: u32| -> f64 {
        let dt = (PI / 2.0) / f64::from(n);
        (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) * dt;
                (lens(10.0) - lens(10.0 - 0.5 * (1.0 - fmath::cos(t)))) * 0.5 * fmath::cos(t) * dt
            })
            .sum()
    };
    let want = quad(1 << 16);
    assert!(rel(want, quad(1 << 15)) < 1e-8, "the quadrature converges");
    let removed = vol(&body) - vol(&f);
    assert!(rel(removed, want) < 1e-6, "{removed} vs {want}");
}

/// The removal of the D's top outline (arc and line) rounded `r`, by its exact slices: at the
/// round's angle θ the inset is `d = r (1 - cos θ)` and the slice left is the segment of the
/// disc of radius `10 - d` above `y = d`. No kernel geometry is used.
fn d_fillet_removed_reference(r: f64, steps: u32) -> f64 {
    let dt = (PI / 2.0) / f64::from(steps);
    (0..steps)
        .map(|i| {
            let theta = (f64::from(i) + 0.5) * dt;
            let d = r * (1.0 - fmath::cos(theta));
            let rho = 10.0 - d;
            let remaining = rho * rho * fmath::acos(d / rho) - d * (rho * rho - d * d).sqrt();
            (PI * 50.0 - remaining) * r * fmath::cos(theta) * dt
        })
        .sum()
}

/// `tests.rs::fillet_mixed_arc_and_line_perimeter_edges`: the D's arc and line top edges
/// rounded R0.5 together: the mesh's points stay inside the source half disc.
#[test]
fn fillet_mixed_arc_and_line_perimeter_edges() {
    let body = d_prism();
    let f = round(
        &body,
        &edges_at(&body, &[[0.0, 10.0, 15.0], [5.0, 0.0, 15.0]]),
        0.5,
    )
    .unwrap();
    sound("D outline", &f);
    for p in mesh_points(&f, 0.01) {
        let inside = (-1e-9..=15.0 + 1e-9).contains(&p.z)
            && p.y >= -1e-9
            && fmath::hypot(p.x, p.y) <= 10.0 + 1e-9;
        assert!(inside, "outside the source half disc: {p:?}");
    }
}

/// `tests.rs::fillet_mixed_arc_and_line_removed_volume_converges`: the D's arc and line top
/// edges rounded R0.5 and R0.25 remove what [`d_fillet_removed_reference`] integrates
/// (2.715578447526581 at 0.5).
#[test]
fn fillet_mixed_arc_and_line_removed_volume_converges() {
    let body = d_prism();
    let whole = vol(&body);
    for r in [0.5, 0.25] {
        let want = d_fillet_removed_reference(r, 8192);
        assert!(
            (want - d_fillet_removed_reference(r, 4096)).abs() < 1e-7,
            "the reference quadrature converges"
        );
        if r == 0.5 {
            assert!((want - 2.715_578_447_526_581).abs() < 1e-7, "{want}");
        }
        let f = round(
            &body,
            &edges_at(&body, &[[0.0, 10.0, 15.0], [5.0, 0.0, 15.0]]),
            r,
        )
        .unwrap();
        sound("D outline", &f);
        let removed = whole - vol(&f);
        assert!(
            rel(removed, want) < 1e-6,
            "r={r}: removed {removed}, expected {want}"
        );
    }
}

/// `tests.rs::fillet_partial_mixed_arc_and_line_perimeter_run`: a 40 x 20 plate 15 thick with
/// a half disc of radius 10 on its top side; the run of the two top lines beside the bump and
/// the bump's arc rounded R0.5: the mesh's points stay inside the source outline.
#[test]
fn fillet_partial_mixed_arc_and_line_perimeter_run() {
    let body = extrude_xy(
        vec![
            line([0.0, 0.0], [40.0, 0.0]),
            line([40.0, 0.0], [40.0, 20.0]),
            line([40.0, 20.0], [30.0, 20.0]),
            arc([20.0, 20.0], 10.0, 0.0, PI),
            line([10.0, 20.0], [0.0, 20.0]),
            line([0.0, 20.0], [0.0, 0.0]),
        ],
        vec![],
        0.0,
        15.0,
    );
    let edges = edges_at(
        &body,
        &[[35.0, 20.0, 15.0], [20.0, 30.0, 15.0], [5.0, 20.0, 15.0]],
    );
    let f = round(&body, &edges, 0.5).unwrap();
    sound("bump run", &f);
    assert!(vol(&f) < vol(&body));
    for p in mesh_points(&f, 0.01) {
        let inside = (-1e-9..=40.0 + 1e-9).contains(&p.x)
            && (-1e-9..=30.0 + 1e-9).contains(&p.y)
            && (-1e-9..=15.0 + 1e-9).contains(&p.z)
            && (p.y <= 20.0 + 1e-9 || fmath::hypot(p.x - 20.0, p.y - 20.0) <= 10.0 + 1e-9);
        assert!(inside, "outside the source outline: {p:?}");
    }
}
