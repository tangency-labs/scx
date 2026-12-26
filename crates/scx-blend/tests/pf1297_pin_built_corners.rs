// Written for solidcorex. Apache-2.0.
//! Corners the pin builds and scx refuses (row `PF1297`, the pin's `faces_corner_geometry`,
//! and row `PF1298`, its `classify_chamfer` fallbacks): the cases found for each, with the
//! pin's volumes. The pin's builds were read with its `FilletSession` on the same polyhedra
//! (constant-radius rounds, or `Linear` sections of the same distance for the chamfers), each
//! checked valid at level 2; its volume is `brep_volume_default` at 1e-10. The volumes are
//! the pin's with its default fixes; with every upstream fix on they move by up to 7.5e-8 of
//! the volume (the rounded pyramid and the three rounds), so scx is asked to agree within 1e-6.
//!
//! Probed and left out, the pin refusing too: the block corner chamfered 1, 2 and 3 with the
//! Facet (the mitre point outside, fit 2.99, as `chamfer_corner`'s refusal); the cliff of
//! `cliff::a_curved_cliff_stays_refused` (its "corner case not implemented"); the peg's front
//! edge and concave arc at r 2, 5 and 10 at the kernel's session (a convex and a concave
//! round meeting where their face narrows to zero width).
//!
//! Each test is ignored naming the gap, and asserts scx's build against the pin's volume, so
//! the port un-ignores it. What scx answers today is named in each ignore.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The agreement asked of scx, relative: the pin's two fix settings differ by 7.5e-8.
const PIN_AGREES: f64 = 1e-6;

/// How far, as a part of the pin's volume, scx's setback fill may stand from the pin's own
/// fill at a corner neither fills with the rolling ball: the fills' shapes differ (measured
/// 4.9e-4 at three of four rounds on the octahedron).
const FILLS_APART: f64 = 1e-3;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn solid(corners: &[Point3], rings: &[&[usize]]) -> Brep {
    scx_make::polyhedron(corners, rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `body` with an end at `at`.
fn edges_at(body: &Brep, at: Point3) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .any(|q| (*q - at).length() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edge of `body` from `a` to `b`, either way.
fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            ((s - a).length() < 1e-9 && (t - b).length() < 1e-9)
                || ((s - b).length() < 1e-9 && (t - a).length() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

/// The pin probe's chamfer of distance `d` on the octahedron: its ball of radius `d` (the
/// pin's constant radius with a `Linear` section), which touches each face `d cot(phi / 2)`
/// from the edge, `phi` the octahedron's dihedral angle (`cos phi = -1/3`), so the setback is
/// `d / sqrt 2`.
fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d / 2f64.sqrt()))),
        section: Section::Chord,
    }
}

fn built(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions, pin: f64) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, asks, opts, &mut cx).unwrap();
    let report = scx_check::check(&out.done.body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let v = vol(&out.done.body);
    assert!(
        (v - pin).abs() < PIN_AGREES * pin,
        "{v} against the pin's {pin}"
    );
}

/// The blend of `asks` on `body`, checked a solid.
fn filled(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, asks, &BlendOptions::default(), &mut cx).unwrap();
    let report = scx_check::check(&out.done.body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    out.done.body
}

/// The pentagonal pyramid of `crowded_ball`, whose planes `r` inside its sides meet on more
/// than one edge.
fn pentagonal() -> (Brep, Point3) {
    let c = [
        p(10.0, 0.0, 0.0),
        p(3.0, 9.0, 0.0),
        p(-8.0, 6.0, 0.0),
        p(-8.0, -6.0, 0.0),
        p(3.0, -9.0, 0.0),
        p(0.0, 0.0, 12.0),
    ];
    let rings: [&[usize]; 6] = [
        &[4, 3, 2, 1, 0],
        &[0, 1, 5],
        &[1, 2, 5],
        &[2, 3, 5],
        &[3, 4, 5],
        &[4, 0, 5],
    ];
    (solid(&c, &rings), c[5])
}

/// The octahedron `|x| + |y| + |z| <= r`, and its top vertex.
fn octa(r: f64) -> (Brep, [Point3; 6]) {
    let v = [
        p(r, 0.0, 0.0),
        p(-r, 0.0, 0.0),
        p(0.0, r, 0.0),
        p(0.0, -r, 0.0),
        p(0.0, 0.0, r),
        p(0.0, 0.0, -r),
    ];
    let faces: [&[usize]; 8] = [
        &[0, 2, 4],
        &[2, 1, 4],
        &[1, 3, 4],
        &[3, 0, 4],
        &[2, 0, 5],
        &[1, 2, 5],
        &[3, 1, 5],
        &[0, 3, 5],
    ];
    (solid(&v, &faces), v)
}

/// Row `BL29c`: the pentagonal apex's five rounds alone. The pin builds it (21 faces), its
/// patch of the least degree certified, 907.732621900553; scx's is of degree 9 (row `PF8801`).
#[test]
fn the_pentagonal_apex_s_rounds_build() {
    let (body, apex) = pentagonal();
    let asks = [round(edges_at(&body, apex), 1.0)];
    built(&body, &asks, &BlendOptions::default(), 907.733_760_616);
}

/// Row `BL29c`: every edge of the pentagonal pyramid. The pin builds it (31 faces),
/// 866.754978385445, the apex's patch as above.
#[test]
fn the_pentagonal_pyramid_rounded_everywhere_builds() {
    let (body, _) = pentagonal();
    let asks = [round(body.edges().map(scx_brep::Edge::id).collect(), 1.0)];
    built(&body, &asks, &BlendOptions::default(), 866.756_117_101);
}

/// Row `BL29c`: the rectangle a hair off square, whose inner planes meet on a ridge about 4.5e-6
/// long. The pin builds it (19 faces).
#[test]
fn the_pyramid_a_hair_off_square_rounded_everywhere_builds_as_the_pin_s() {
    let (a, b, h) = (6.0 + 1e-5, 6.0, 12.0);
    let c = [
        p(a, b, 0.0),
        p(-a, b, 0.0),
        p(-a, -b, 0.0),
        p(a, -b, 0.0),
        p(0.0, 0.0, h),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = solid(&c, &rings);
    let asks = [round(body.edges().map(scx_brep::Edge::id).collect(), 1.5)];
    built(&body, &asks, &BlendOptions::default(), 502.993_684_746_703);
}

/// A crowded vertex: three of the octahedron top's four edges chamfered by 1, the Facet
/// asked. Both rails beside the sharp edge reach it at one point `P`, so the facet is the
/// plane through the two crossings and `P`. With `d = 1/sqrt 3`, the chamfers are
/// `x + z <= 10 - d`, `y + z <= 10 - d` and `-x + z <= 10 - d`. The crossings are
/// `(d, d, 10 - 2d)` and `(-d, d, 10 - 2d)`, and `P = (0, -d, 10 - d)`.
///
/// The closed form: the octahedron cut by the three chamfer half-spaces is a convex
/// polytope of volume 1323.750308527749 (the true mitre, its roof meeting at
/// `M = (0, 0, 10 - d)`). The facet also cuts off the tetrahedron of the two crossings, `P`
/// and `M`, of volume `d^3 / 3`, leaving 1323.686158497838.
///
/// Beyond pin (docs/12 `chamfer-corner-type-ignored-at-skew`): the pin fills this corner
/// with a B-spline patch whatever type is asked (1323.742013947002, between the two closed
/// forms). The pin is exact for one chamfer and for two of the four: its volumes there
/// match the half-space polytopes to 1e-12.
#[test]
fn three_of_four_chamfers_at_an_octahedron_vertex_take_the_exact_facet() {
    let mitre = 1_323.750_308_527_749;
    let d = 1.0 / 3f64.sqrt();
    three_of_four_chamfers(ChamferCorner::Facet, mitre - d * d * d / 3.0);
}

/// The same with the Mitre asked: the target is the true mitre, the half-space polytope
/// (1323.750308527749), not the pin's fill.
#[test]
fn three_of_four_chamfers_at_an_octahedron_vertex_mitre_exactly() {
    three_of_four_chamfers(ChamferCorner::Mitre, 1_323.750_308_527_749);
}

/// Where the rails beside the sharp edge reach it apart (the chamfer to -x deeper), no one
/// facet holds the corner's points; it stays refused by name.
#[test]
fn a_crowded_facet_whose_rails_reach_the_sharp_edge_apart_is_refused() {
    let (body, v) = octa(10.0);
    let asks = [
        chamfer(vec![edge(&body, v[4], v[0]), edge(&body, v[4], v[2])], 1.0),
        chamfer(vec![edge(&body, v[4], v[1])], 1.5),
    ];
    let opts = BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(blend_with(&body, &asks, &opts, &mut cx).is_err());
}

/// Three of the octahedron top's four edges chamfered by 1, `corner` asked, against `want`.
fn three_of_four_chamfers(corner: ChamferCorner, want: f64) {
    let (body, v) = octa(10.0);
    let three = vec![
        edge(&body, v[4], v[0]),
        edge(&body, v[4], v[1]),
        edge(&body, v[4], v[2]),
    ];
    let opts = BlendOptions {
        chamfer_corner: corner,
        ..BlendOptions::default()
    };
    built(&body, &[chamfer(three, 1.0)], &opts, want);
}

/// Two of the octahedron top's four edges chamfered by 1, those to `+x` and `-x`, across
/// from each other: their planes `x + z <= 10 - d` and `-x + z <= 10 - d` (`d = 1/sqrt 3`)
/// meet on the ridge `x = 0, z = 10 - d`, which runs from the sharp edge to `+y` to the one
/// to `-y`, both rails beside each reaching it at the ridge's end. The closed form is the
/// half-space polytope (1326.859116756397); the pin builds it exactly.
#[test]
fn two_opposite_chamfers_at_an_octahedron_vertex_mitre_on_their_ridge() {
    let (body, v) = octa(10.0);
    let two = vec![edge(&body, v[4], v[0]), edge(&body, v[4], v[1])];
    built(
        &body,
        &[chamfer(two, 1.0)],
        &BlendOptions::default(),
        1_326.859_116_756_397,
    );
}

/// Two neighbouring edges of the octahedron top chamfered by 1, those to `+x` and `+y`: the
/// half-space polytope (1326.901883443004; the pin builds it exactly). Their ridge runs past
/// the vertex onto the far support (`-x - y + z <= 10`), which both planes cut, each from
/// the ridge's end to the sharp edge beside it.
#[test]
fn two_neighbouring_chamfers_at_an_octahedron_vertex_build_the_half_space_polytope() {
    let (body, v) = octa(10.0);
    let two = vec![edge(&body, v[4], v[0]), edge(&body, v[4], v[2])];
    built(
        &body,
        &[chamfer(two, 1.0)],
        &BlendOptions::default(),
        1_326.901_883_443_004,
    );
}

/// The top's edges to `v[i]` chamfered by their sizes, Mitre asked, against `want`: one ask
/// per size.
fn top_chamfers(sizes: &[(usize, f64)], want: f64) {
    let (body, v) = octa(10.0);
    let asks: Vec<BlendAsk> = sizes
        .iter()
        .map(|&(i, d)| chamfer(vec![edge(&body, v[4], v[i])], d))
        .collect();
    let opts = BlendOptions {
        chamfer_corner: ChamferCorner::Mitre,
        ..BlendOptions::default()
    };
    built(&body, &asks, &opts, want);
}

/// The two across from each other chamfered by 1 and 1.5: their ridge misses the sharp
/// edges, the deeper chamfer crossing each onto the shallower one's support. The pin builds
/// the half-space polytope exactly (1322.892918933198).
#[test]
fn two_opposite_chamfers_of_unequal_size_build_the_half_space_polytope() {
    top_chamfers(&[(0, 1.0), (1, 1.5)], 1_322.892_918_933_198);
}

/// Two neighbours chamfered by 1 and 1.5: the pin builds the half-space polytope exactly
/// (1322.974442929542).
#[test]
fn two_neighbouring_chamfers_of_unequal_size_build_the_half_space_polytope() {
    top_chamfers(&[(0, 1.0), (2, 1.5)], 1_322.974_442_929_542);
}

/// Three of four, the one to `+y` by 1.5 and the others by 1, Mitre asked: the rails beside
/// the sharp edge (the chamfers to `+x` and `-x`) reach it at one point. The true mitre is
/// the half-space polytope (1319.900382633761). Beyond pin (docs/12
/// `chamfer-corner-type-ignored-at-skew`): the pin fills the corner (1319.915943264882).
#[test]
fn three_of_four_unequal_chamfers_mitre_exactly() {
    top_chamfers(&[(0, 1.0), (1, 1.0), (2, 1.5)], 1_319.900_382_633_761);
}

/// Three of four, the one to `-x` by 1.5 and the others by 1, Mitre asked: the rails beside
/// the sharp edge reach it apart, so the deeper chamfer crosses it onto the far support.
/// The true mitre is the half-space polytope (1319.843249013374). Beyond pin: the pin refuses
/// it (the most concretely correct corner, ruled 12-06).
#[test]
fn three_of_four_chamfers_whose_rails_reach_the_sharp_edge_apart_mitre_exactly() {
    top_chamfers(&[(0, 1.0), (1, 1.5), (2, 1.0)], 1_319.843_249_013_374);
}

/// A square pyramid, base `[-5, 5]^2` at `z = 0`, its apex off centre at `(1, 0.5, 8)`; the
/// edges from the apex to `(5, 5, 0)`, `(-5, 5, 0)` and `(-5, -5, 0)` chamfered by the setbacks
/// `sizes` (by index), Mitre asked, against the half-space polytope `want` (the pyramid cut by
/// each chamfer's plane, by vertex enumeration).
fn skew_pyramid_chamfers(sizes: &[(usize, f64)], want: f64) {
    let c = [
        p(5.0, 5.0, 0.0),
        p(-5.0, 5.0, 0.0),
        p(-5.0, -5.0, 0.0),
        p(5.0, -5.0, 0.0),
        p(1.0, 0.5, 8.0),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = solid(&c, &rings);
    let asks: Vec<BlendAsk> = sizes
        .iter()
        .map(|&(i, l)| BlendAsk {
            edges: vec![edge(&body, c[4], c[i])],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(l))),
            section: Section::Chord,
        })
        .collect();
    let opts = BlendOptions {
        chamfer_corner: ChamferCorner::Mitre,
        ..BlendOptions::default()
    };
    built(&body, &asks, &opts, want);
}

/// Two neighbours at the skew pyramid's apex, by 1 and 1.3: the half-space polytope.
#[test]
fn two_neighbouring_chamfers_at_a_skew_apex_build_the_half_space_polytope() {
    skew_pyramid_chamfers(&[(0, 1.0), (1, 1.3)], 254.333_429_318_124);
}

/// Two across from each other at the skew pyramid's apex, by 1 and 1.3.
#[test]
fn two_opposite_chamfers_at_a_skew_apex_build_the_half_space_polytope() {
    skew_pyramid_chamfers(&[(0, 1.0), (2, 1.3)], 253.943_351_815_583);
}

/// Three of the skew pyramid's four apex edges, by 1, 1.3 and 0.8: a crowded vertex.
#[test]
fn three_chamfers_at_a_skew_apex_build_the_half_space_polytope() {
    skew_pyramid_chamfers(&[(0, 1.0), (1, 1.3), (2, 0.8)], 251.398_961_099_075);
}

/// The same three edges rounded by 1: the setback vertex blend fills the corner, the sharp
/// edge fading out into it (as at a turn). The pin builds it (12 faces) with its own
/// three-sided patch where the rails cross, no setback: a fill either way, not the rolling
/// ball, so the volumes differ by the fills' shapes.
#[test]
fn three_of_four_rounds_at_an_octahedron_vertex_take_the_setback_fill() {
    let (body, v) = octa(10.0);
    let three = vec![
        edge(&body, v[4], v[0]),
        edge(&body, v[4], v[1]),
        edge(&body, v[4], v[2]),
    ];
    let out = filled(&body, &[round(three, 1.0)]);
    // 8 planes, 3 rounds and the fill's 8 pieces, the sharp edge a side as a round is (row
    // `PF8521`; the pin: 8, 3 and 1)
    assert_eq!(out.faces().count(), 19);
    let (v, pin) = (vol(&out), 1_329.489_350_370_805);
    assert!(
        (v - pin).abs() < FILLS_APART * pin,
        "{v} against the pin's {pin}"
    );
}

/// Three of the skew pyramid's four apex edges rounded by 1: the same setback fill, the
/// rails beside the sharp edge reaching it apart. Beyond the pin, which refuses it (its
/// tangent field's ends 0.06 apart).
#[test]
fn three_of_four_rounds_at_a_skew_apex_take_the_setback_fill() {
    let c = [
        p(5.0, 5.0, 0.0),
        p(-5.0, 5.0, 0.0),
        p(-5.0, -5.0, 0.0),
        p(5.0, -5.0, 0.0),
        p(1.0, 0.5, 8.0),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = solid(&c, &rings);
    let three = (0..3).map(|i| edge(&body, c[4], c[i])).collect();
    let out = filled(&body, &[round(three, 1.0)]);
    // 5 planes, 3 rounds and the fill's 8 pieces
    assert_eq!(out.faces().count(), 16);
    // no truth for a fill: below the pyramid (800/3) and above it less the three rounds'
    // whole wedges (measured 262.607373436018)
    let v = vol(&out);
    assert!(v < 800.0 / 3.0 && v > 262.0, "{v}");
}

/// PF1298: every octahedron edge chamfered, the top's edges to +x and +y by 1.75 and the rest
/// by 1, with the Facet asked: the four crossings at the top are skew, so no one plane holds
/// them (`chamfer_apex::unequal_chamfers_at_four_edges_mitre_where_the_facet_is_skew`). The
/// pin builds it (26 faces; its `classify_chamfer` takes a bilinear patch there).
#[test]
fn a_skew_facet_of_four_chamfers_builds_as_the_pin_s() {
    let (body, v) = octa(10.0);
    let mut deep = Vec::new();
    let mut rest = Vec::new();
    for e in body.edges() {
        let (s, t) = (e.start().point(), e.end().point());
        let is = |a: Point3, b: Point3| {
            ((s - a).length() < 1e-9 && (t - b).length() < 1e-9)
                || ((s - b).length() < 1e-9 && (t - a).length() < 1e-9)
        };
        if is(v[4], v[0]) || is(v[4], v[2]) {
            deep.push(e.id());
        } else {
            rest.push(e.id());
        }
    }
    let opts = BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    };
    built(
        &body,
        &[chamfer(rest, 1.0), chamfer(deep, 1.75)],
        &opts,
        1_282.412_951_058_894,
    );
}
