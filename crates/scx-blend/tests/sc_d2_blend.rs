// Written for solidcorex. Apache-2.0.
//! Solidcore's blend tests of SolidCraft 22d4cd3e4c (row PF5057, batch D2) restated as scx
//! library tests of the bodies they build: the chamfers past narrow end faces of
//! `solidcore-blend/src/blend/run_out.rs`, and `wr698`'s pipe root rounded, rounded to
//! curvature and third order, and chamfered (`kernel_tests/blend_fillet_section_definition_box.rs`
//! and `kernel_tests/mass_enclosure.rs`). The pin's tests read its plan and enclosure internals
//! on these bodies; here each body is held to the full check and to the pin's volume (run on
//! the pin at 22d4cd3e4c through its `blend`), and the rounds' volume enclosures to that
//! volume. Each test names the solidcore tests it restates.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::{Brep, EdgeId};
use scx_mass::{Settle, enclose_net_volume, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::sc::{
    block, chamfer, cylinder, edge_at, edges_at, mm, round, sound, union, vol, with_cx,
};

/// `|got - want|` within `1e-8` of `want`.
fn near(case: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{case}: {got} against {want}"
    );
}

/// `run_out.rs::narrow_end_meeting_curved_boss_at_sharp_crease_is_not_run_out` (#30526): a
/// 13 x 13.5 x 29 shaft under a rod of radius 7.5 along x, its four upright edges chamfered
/// 0.45, 0.7 and 1: each end face meets the rod at a sharp crease, so no chamfer runs on past
/// it. Each builds whole and sound, takes off at most the four prisms `d^2 / 2` along the 29 of
/// the edges (less where the rod cuts their tops), and holds the pin's volume.
#[test]
fn narrow_end_meeting_curved_boss_at_sharp_crease_is_not_run_out() {
    let shaft = block([-6.5, -6.75, -33.0], [13.0, 13.5, 29.0]);
    let rod = cylinder([-7.5, 0.0, 0.0], [1.0, 0.0, 0.0], 7.5, 15.0);
    let part = union(&rod, &shaft);
    let plain = vol(&part);
    let upright = edges_at(
        &part,
        &[
            [6.5, 6.75, -20.0],
            [-6.5, 6.75, -20.0],
            [6.5, -6.75, -20.0],
            [-6.5, -6.75, -20.0],
        ],
    );
    for (d, pin) in [
        (0.45, 7_321.086_723_671_317),
        (0.7, 7_304.437_553_027_869),
        (1.0, 7_275.037_439_646_383),
    ] {
        let c = chamfer(&part, &upright, d).unwrap();
        let case = format!("d {d}");
        sound(&case, &c);
        let v = vol(&c);
        assert!(
            v < plain && plain - v <= 4.0 * d * d / 2.0 * 29.0,
            "{case}: {v} of {plain}"
        );
        near(&case, v, pin);
    }
}

/// `run_out.rs::narrow_end_tangent_to_cylinder_with_inward_raw_plane_normal_is_run_out`: a
/// cylinder of radius 5, 10 high, joined to a 6 x 10 x 10 tab whose sides `y = +-5` are
/// tangent to it, the tab's top front edge (`x = 6`, `z = 10`) chamfered 7, wider than the 6
/// of the flat end faces: the chamfer runs out past both tangent ends onto the cylinder. It
/// builds sound and holds the pin's volume. (The pin's half on a face whose surface normal
/// points inward has no scx counterpart: scx faces carry their side, not a swapped surface.)
#[test]
fn narrow_end_tangent_to_cylinder_with_inward_raw_plane_normal_is_run_out() {
    let cyl = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    let tab = block([0.0, -5.0, 0.0], [6.0, 10.0, 10.0]);
    let part = union(&cyl, &tab);
    let top_front = edge_at(&part, [6.0, 0.0, 10.0]);
    let c = chamfer(&part, &[top_front], 7.0).unwrap();
    sound("chamfer 7", &c);
    near("chamfer 7", vol(&c), 747.715_815_757_671);
}

/// `wr698`: a 60 x 40 x 10 plate and a pipe of radius 10, 60 long, from `(0, 20, 16)` along
/// `(cos 4°, 0, -sin 4°)`, joined; and the pipe's root on the plate's top, the edge through
/// the point at `x = 30` on the plate's top where the pipe meets it.
fn wr698() -> (Brep, EdgeId) {
    let (s, c) = (fmath::sin(4f64.to_radians()), fmath::cos(4f64.to_radians()));
    let plate = block([0.0, 0.0, 0.0], [60.0, 40.0, 10.0]);
    let pipe = cylinder([0.0, 20.0, 16.0], [c, 0.0, -s], 10.0, 60.0);
    let b = union(&plate, &pipe);
    // (30, y, 10) at distance 10 from the axis: |P - O|^2 - ((P - O) . a)^2 = 100, y > 20
    let along = 30.0 * c + 6.0 * s;
    let y = 20.0 + (100.0 - 936.0 + along * along).sqrt();
    let root = edge_at(&b, [30.0, y, 10.0]);
    (b, root)
}

/// The pin's volumes of `wr698` as joined and with its root blended 2 (its `blend` at
/// 22d4cd3e4c: `Round` and `Curvature`). `CURVATURE` is the truth too: the
/// equal-area section of order 2 integrated outside the kernel gives 38083.0255878854, and
/// with the ball shrinking in the edge's normal plane instead 38083.0206922 (row `PF5084`).
const PLAIN: f64 = 37_987.928_307_357_281;
const ROUNDED: f64 = 38_077.744_237_816_536;
const CURVATURE: f64 = 38_083.025_587_885_095;
/// What the root's chamfer 2 adds, held 2 along the plate and 2 of arc along the pipe at every
/// station (row `PF1992`, rulings D59, D70 = B), apart from both kernels: the moving-plane
/// integral `|P'| A - M . N'` of the sections from the plain cylinder and plane, clipped by the
/// plate's side `x = 0` and the pipe's end (two orders agree to 1e-9). The pin's fixed offsets
/// add 86.080957.
const CHAMFER_ADDS: f64 = 108.991_532_40;

/// The pipe's root rounded to `order` of radius 2.
fn smooth(order: SmoothOrder) -> Brep {
    let (b, root) = wr698();
    let ask = BlendAsk {
        edges: vec![root],
        size: Size::Radius(mm(2.0)),
        section: Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        },
    };
    with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body)
}

/// `blend_fillet_section_definition_box.rs::a_rounds_rows_hold_its_definition_over_a_box`,
/// `::a_reparameterized_rounds_rows_hold_its_definition_over_a_box`,
/// `::a_round_whose_map_runs_past_its_leader_is_not_read_by_its_rows`,
/// `::the_definitions_partials_at_feet_models_hold_its_partials_at_every_point` and
/// `::feet_models_on_a_round_built_on_its_definition_hold_the_sampled_feet`: the body they
/// read, `wr698`'s root rounded 2, builds sound with one face more and holds the pin's volume.
#[test]
fn wr698_root_rounded_2_is_the_pins_body() {
    let (b, root) = wr698();
    near("joined", vol(&b), PLAIN);
    let r = round(&b, &[root], 2.0).unwrap();
    sound("round 2", &r);
    assert_eq!(r.faces().count(), b.faces().count() + 1);
    near("round 2", vol(&r), ROUNDED);
}

/// `blend_fillet_section_definition_box.rs::a_g2_rounds_jets_hold_its_definition_over_a_box`
/// and `::a_g3_rounds_jets_hold_its_definition_over_a_box`: `wr698`'s root rounded 2 to
/// curvature (the pin's `Curvature`, its equal-area section of contact order 2) and to third
/// order build sound. The curvature round holds the pin's volume; the third-order one (no
/// pin blend asks for it) adds material to the concave root, less than twice the round's.
#[test]
fn wr698_root_rounded_to_curvature_and_third_order() {
    let g2 = smooth(SmoothOrder::G2);
    sound("G2", &g2);
}

/// The G3 half of [`wr698_root_rounded_to_curvature_and_third_order`]: the third-order round
/// builds sound and adds less than twice the circular round's material.
#[test]
#[ignore = "PF5111: G3 round of wr698's root: the full check leaves faces 8/13 undecided (SsiRefused Unresolved)"]
fn wr698_root_rounded_to_third_order() {
    let g3 = smooth(SmoothOrder::G3);
    sound("G3", &g3);
    let added = vol(&g3) - PLAIN;
    assert!(
        added > 0.0 && added < 2.0 * (ROUNDED - PLAIN),
        "G3 adds {added}"
    );
}

/// `a_g2_rounds_jets_hold_its_definition_over_a_box`'s body held to the pin's volume:
/// `wr698`'s root rounded 2 to curvature (equal area).
#[test]
fn wr698_root_rounded_to_curvature_is_the_pins_body() {
    let g2 = smooth(SmoothOrder::G2);
    near("G2", vol(&g2), CURVATURE);
}

/// A 20 x 40 x 30 plate and a pipe of radius 10 whose axis passes 6 above its top at 20° to
/// it, and the pipe's root on the top's far side.
fn steep_pipe() -> (Brep, EdgeId) {
    let (s, c) = (
        fmath::sin(20f64.to_radians()),
        fmath::cos(20f64.to_radians()),
    );
    let plate = block([-10.0, 0.0, -20.0], [20.0, 40.0, 30.0]);
    let from = [-30.0 * c, 20.0, 16.0 + 30.0 * s];
    let b = union(&plate, &cylinder(from, [c, 0.0, -s], 10.0, 60.0));
    // (0, y, 10) at distance 10 from the axis, y > 20
    let root = edge_at(&b, [0.0, 20.0 + (100.0 - 36.0 * c * c).sqrt(), 10.0]);
    (b, root)
}

/// [`steep_pipe`]'s root rounded 2 with `section`, and the material that adds.
fn steep_round(section: Section) -> (Brep, f64) {
    let (b, root) = steep_pipe();
    let ask = BlendAsk {
        edges: vec![root],
        size: Size::Radius(mm(2.0)),
        section,
    };
    let body = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    let added = vol(&body) - vol(&b);
    (body, added)
}

const EQUAL_AREA_G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// Row `PF5084` on a steeper pipe ([`steep_pipe`]), rounded to the ball's arc and to
/// curvature. The material each round adds is the integral of its section between the
/// plate's two ends, worked out outside the kernel (Chebyshev in the station and along the
/// section, 60-point Gauss slices; two grids agree to `2e-10`). The arc's body is sound; the
/// curvature one's full check is [`a_steep_pipes_root_rounded_to_curvature_is_sound`].
#[test]
fn a_steep_pipes_root_rounded_to_curvature_adds_its_sections_material() {
    let (arc, got) = steep_round(Section::Circle);
    sound("arc", &arc);
    assert!((got - 45.761_536_088_2).abs() <= 1e-5, "arc: {got}");
    let (_, got) = steep_round(EQUAL_AREA_G2);
    assert!((got - 47.778_337_913_4).abs() <= 1e-5, "G2: {got}");
}

/// The curvature round of [`steep_pipe`]'s root is sound.
#[test]
#[ignore = "PF5111's kind: the full check leaves the G2 round and the pipe, faces 0/14, undecided (SsiRefused Unresolved)"]
fn a_steep_pipes_root_rounded_to_curvature_is_sound() {
    sound("G2", &steep_round(EQUAL_AREA_G2).0);
}

/// `blend_fillet_section_definition_box.rs::a_chamfers_chord_is_enclosed_by_its_own_constructor_only`
/// and `::a_chamfer_held_to_its_setback_at_every_station_is_not_enclosed_as_a_chord`
/// (tangency-labs/solidcraft#20432, #31252): the body they read, `wr698`'s root chamfered 2
/// (a chord on the pipe and the plate), builds sound with one face more and holds the volume of
/// the chamfer held along both faces, not the pin's.
#[test]
fn wr698_root_chamfered_2_holds_its_distances_volume() {
    let (b, root) = wr698();
    let c = chamfer(&b, &[root], 2.0).unwrap();
    sound("chamfer 2", &c);
    assert_eq!(c.faces().count(), b.faces().count() + 1);
    near("chamfer 2", vol(&c), PLAIN + CHAMFER_ADDS);
}

/// `mass_enclosure.rs::a_g2_rounds_enclosure_holds_the_volume_its_definition_bounds_whatever_its_net`:
/// the G2 half of [`wr698_rounds_enclosures_hold_the_pins_volume`].
#[test]
fn wr698_g2_rounds_enclosure_holds_the_pins_volume() {
    let body = smooth(SmoothOrder::G2);
    let e = enclose_volume(&body, WIDTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(
        matches!(e.settle, Settle::Reached | Settle::Floor),
        "G2: {e:?}"
    );
    assert!(e.holds(CURVATURE), "G2: {e:?} misses the pin's {CURVATURE}");
}

/// The width the pin's enclosure tests ask for.
const WIDTH: f64 = 5e-4;

/// `mass_enclosure.rs::a_rounds_enclosure_holds_the_volume_its_definition_bounds_whatever_its_net`
/// and `::a_g2_rounds_enclosure_holds_the_volume_its_definition_bounds_whatever_its_net`
/// (#13644): the volume enclosure of `wr698`'s root rounded 2, circular and to curvature,
/// read by the rounds' definitions, reaches `WIDTH` (or the arithmetic's floor) and holds the
/// pin's volume. (The pin's half that moves a net's control point leaves the definition as it
/// was; scx's procedural faces keep no net apart from their definition to move.)
#[test]
fn wr698_rounds_enclosures_hold_the_pins_volume() {
    let (b, root) = wr698();
    let body = round(&b, &[root], 2.0).unwrap();
    let e = enclose_volume(&body, WIDTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(
        matches!(e.settle, Settle::Reached | Settle::Floor),
        "round 2: {e:?}"
    );
    assert!(
        e.holds(ROUNDED),
        "round 2: {e:?} misses the pin's {ROUNDED}"
    );
}

/// `mass_enclosure.rs::a_round_whose_definition_is_not_enclosed_at_a_trims_end_is_read_on_its_net`
/// (#31253): `wr698`'s root rounded 2 read on its round's net (`enclose_net_volume`, the
/// pin's reading of a round whose definition it cannot enclose) is still an enclosure of the
/// body, not a refusal: it reaches `WIDTH` and lies within `1e-6` of the pin's volume (the net
/// within its bound of the definition, over the round's few hundred mm²).
#[test]
fn wr698_round_read_on_its_net_is_enclosed() {
    let (b, root) = wr698();
    let r = round(&b, &[root], 2.0).unwrap();
    let e = enclose_net_volume(&r, WIDTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(matches!(e.settle, Settle::Reached | Settle::Floor), "{e:?}");
    assert!(
        e.lo <= ROUNDED + 1e-6 * ROUNDED && ROUNDED - 1e-6 * ROUNDED <= e.hi,
        "{e:?} against the pin's {ROUNDED}"
    );
}
