// Written for solidcorex. Apache-2.0.
//! SolidCraft's measure tests of PF3018 batch B25 that make bodies, restated over scx's
//! makers, `find_profiles` and the extrusion with no app session, each held to a closed form
//! (or, for the spline, an independent Cox-de Boor quadrature) and the full check:
//!
//! - `cone_and_frustum_match_the_analytic_volume_and_area`
//!   (`crates/engine/src/tests/primitive_points.rs`);
//! - `a_long_thin_cylinder_comes_out_outward` (`crates/kernel-solidcore/src/body_lump_tests.rs`);
//! - `a_closed_control_point_spline_takes_its_degree`
//!   (`crates/engine/tests/unit/cmd/sketch_spline_degree_tests.rs`);
//! - `default_extrude_profiles_preserve_two_holes`, `an_explicit_pick_of_a_drawn_hole_fills_only_that_hole`,
//!   `default_extrude_profiles_keep_even_depth_islands_and_separate_outlines` and
//!   `default_extrude_profiles_keep_a_cell_another_crossing_loop_holds` (`crates/engine/src/tests.rs`);
//! - `symmetric_extrude_thin_wall_uses_total_distance_and_to_object_remains_one_sided`
//!   (`crates/engine/src/cmd/extrude_convention_tests.rs`, its thin-wall half);
//! - `ambiguous_and_missing_curve_picks_are_errors`
//!   (`crates/engine/tests/unit/profile_curves_tests.rs`, its kernel half).
//!
//! Which profiles an extrusion takes when none is named, and how a pick by curves or by a point
//! is read and saved, are the app's; here the profiles are chosen by what they are.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, cone, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, control_beziers};
use scx_planar::{Profile, Region, RegionOp, Segment, Sense, find_profiles, offset_loop};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn xy_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(c: &[[f64; 2]]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Segment> {
    polygon(&[[a[0], a[1]], [b[0], a[1]], [b[0], b[1]], [a[0], b[1]]])
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

fn prism(r: &Region, at: &Frame, from: f64, to: f64) -> Brep {
    with_cx(|cx| extrude(r, at, Span::new(mm(from), mm(to)), cx))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn mass(b: &Brep) -> scx_mass::Mass {
    scx_mass::mass(
        b,
        &scx_mass::MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    mass(b).volume
}

fn near(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn profiles(pieces: &[Segment]) -> Vec<Profile> {
    find_profiles(
        pieces,
        Document::default().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .profiles
}

fn circle(c: [f64; 2], r: f64) -> Segment {
    Segment::circle(p2(c[0], c[1]), r, Sense::Forward)
}

/// The tight box of `b`.
fn bounds(b: &Brep) -> ([f64; 3], [f64; 3]) {
    let e = with_cx(|cx| scx_bodyq::tight_body_box(b, cx)).unwrap();
    let (lo, hi) = (e.min(), e.max());
    ([lo.x, lo.y, lo.z], [hi.x, hi.y, hi.z])
}

/// A corner of a certified box at `want`: the box is padded out by at most the document's
/// resolution (1e-5), so `got` is within twice that.
fn at(got: [f64; 3], want: [f64; 3], what: &str) {
    for k in 0..3 {
        assert!(
            (got[k] - want[k]).abs() < 2e-5,
            "{what}: {got:?} vs {want:?}"
        );
    }
}

/// SolidCraft's `cone_and_frustum_match_the_analytic_volume_and_area`: a frustum (10 to 4 over
/// 15), a cone to its apex (6 over 9, at x = 40) and a cup widening upwards (5 to 8 over 6, at
/// y = 40), each the closed-form `pi h (r^2 + r R + R^2) / 3` and its two discs and slanted
/// side (SolidCraft held 2e-3; here the measure's own accuracy); a cone has its base and side,
/// a frustum its top too; the boxes are the discs' extents.
#[test]
fn cone_and_frustum_match_the_analytic_volume_and_area() {
    let cases = [
        ("Frustum", [0.0, 0.0, 0.0], 10.0, 4.0, 15.0, 3),
        ("Cone", [40.0, 0.0, 0.0], 6.0, 0.0, 9.0, 2),
        ("Cup", [0.0, 40.0, 0.0], 5.0, 8.0, 6.0, 3),
    ];
    for (name, base, r, top, h, faces) in cases {
        let b = with_cx(|cx| cone(&xy_at(base), [mm(r), mm(top)], mm(h), cx))
            .unwrap()
            .body;
        sound(name, &b);
        let m = mass(&b);
        let volume = PI * h * (r * r + r * top + top * top) / 3.0;
        let area = PI * (r * r + top * top) + PI * (r + top) * fmath::hypot(h, r - top);
        near(name, m.volume, volume, 1e-9);
        near(name, m.area, area, 1e-9);
        assert_eq!(b.faces().len(), faces, "{name}");
        let reach = r.max(top);
        let (lo, hi) = bounds(&b);
        at(lo, [base[0] - reach, base[1] - reach, 0.0], name);
        at(hi, [base[0] + reach, base[1] + reach, h], name);
    }
}

/// SolidCraft's `a_long_thin_cylinder_comes_out_outward` (#559): a disc of radius 0.5 on the
/// plane through (0, 24, 30), its seam turned 0.613 rad or not, extruded from `lo` to 0.9 (a
/// through hole's tool, far from the origin, its vertices spanning only its length). It comes
/// out outward: its volume is the closed form `pi r^2 (0.9 - lo)`, positive (SolidCraft held
/// 2% from a coarse mesh; here the measure's accuracy).
#[test]
fn a_long_thin_cylinder_comes_out_outward() {
    let plane = xy_at([0.0, 24.0, 30.0]);
    for (lo, seam) in [
        (-181.0, 0.613),
        (-100.0, 0.613),
        (-10.0, 0.613),
        (-181.0, 0.0),
    ] {
        let at = p2(0.5 * fmath::cos(seam), 0.5 * fmath::sin(seam));
        let disc = Segment::circle_seamed_at(Point2::ORIGIN, 0.5, at, Sense::Forward).unwrap();
        let tool = prism(&region(vec![disc], Vec::new()), &plane, lo, 0.9);
        let what = format!("{lo} {seam}");
        sound(&what, &tool);
        near(&what, vol(&tool), PI * 0.25 * (0.9 - lo), 1e-9);
    }
}

/// The point at `u` of the uniform periodic B-spline of degree `d` over `points` (knots
/// `0, 1, ..., n + 2d`, the points wrapped), by the Cox-de Boor recursion: SolidCraft's own
/// independent evaluation.
fn periodic_point(points: &[[f64; 2]], d: usize, u: f64) -> Point2 {
    fn basis(i: usize, p: usize, u: f64) -> f64 {
        let k = |j: usize| j as f64;
        if p == 0 {
            return if k(i) <= u && u < k(i + 1) { 1.0 } else { 0.0 };
        }
        (u - k(i)) / (k(i + p) - k(i)) * basis(i, p - 1, u)
            + (k(i + p + 1) - u) / (k(i + p + 1) - k(i + 1)) * basis(i + 1, p - 1, u)
    }
    let n = points.len();
    let (mut x, mut y) = (0.0, 0.0);
    for i in 0..n + d {
        let w = basis(i, d, u);
        x += w * points[i % n][0];
        y += w * points[i % n][1];
    }
    p2(x, y)
}

/// SolidCraft's `a_closed_control_point_spline_takes_its_degree`: nine control points on
/// alternating radii 20 and 12, a closed spline of degree 6, extruded 5. The volume is 5 times
/// the area of the uniform periodic B-spline evaluated by Cox-de Boor (4096 chords),
/// independently of the sketch's own Bézier pieces.
#[test]
fn a_closed_control_point_spline_takes_its_degree() {
    let points: Vec<[f64; 2]> = (0..9)
        .map(|i| {
            let a = f64::from(i) * TAU / 9.0;
            let r = if i % 2 == 0 { 20.0 } else { 12.0 };
            [r * fmath::cos(a), r * fmath::sin(a)]
        })
        .collect();
    let controls: Vec<Point2> = points.iter().map(|p| p2(p[0], p[1])).collect();
    let beziers = control_beziers(&controls, 6, Closure::Closed).unwrap();
    assert_eq!(beziers.len(), 9, "one piece per span");
    let pieces: Vec<Segment> = beziers
        .iter()
        .map(|b| Segment::bezier(b.controls()).unwrap())
        .collect();
    let body = prism(&region(pieces, Vec::new()), &xy_at([0.0; 3]), 0.0, 5.0);
    sound("spline", &body);
    let samples = 4096;
    let curve: Vec<Point2> = (0..samples)
        .map(|k| periodic_point(&points, 6, 6.0 + 9.0 * f64::from(k) / f64::from(samples)))
        .collect();
    let n = curve.len();
    let area = (0..n)
        .map(|i| curve[i].x * curve[(i + 1) % n].y - curve[(i + 1) % n].x * curve[i].y)
        .sum::<f64>()
        / 2.0;
    // The chords' area is short of the curve's by their sagittas, ~1e-6 of it at 4096.
    near("spline", vol(&body), 5.0 * area.abs(), 1e-5);
}

fn by_area(found: &[Profile]) -> Vec<f64> {
    let mut a: Vec<f64> = found.iter().map(|p| p.region.area()).collect();
    a.sort_by(f64::total_cmp);
    a
}

/// SolidCraft's `default_extrude_profiles_preserve_two_holes` and
/// `an_explicit_pick_of_a_drawn_hole_fills_only_that_hole` (#5176): a 60 x 40 rectangle with
/// two circles of radius 5 gives three profiles, the plate with its two holes and the two
/// discs. The plate alone extruded 5 is `(2400 - 50 pi) 5`; with both discs, the whole block
/// 12000; one disc alone `25 pi 5`.
#[test]
fn default_extrude_profiles_preserve_two_holes() {
    let mut pieces = rect([0.0, 0.0], [60.0, 40.0]);
    pieces.extend([circle([15.0, 20.0], 5.0), circle([45.0, 20.0], 5.0)]);
    let found = profiles(&pieces);
    assert_eq!(found.len(), 3);
    let plate = found
        .iter()
        .find(|p| p.region.holes().len() == 2)
        .expect("the plate with two holes");
    near("plate", plate.region.area(), 2400.0 - 50.0 * PI, 1e-12);
    let xy = xy_at([0.0; 3]);
    let plate_body = prism(&plate.region, &xy, 0.0, 5.0);
    sound("plate", &plate_body);
    near("plate", vol(&plate_body), (2400.0 - 50.0 * PI) * 5.0, 1e-9);
    let discs: Vec<&Profile> = found
        .iter()
        .filter(|p| p.region.holes().is_empty())
        .collect();
    assert_eq!(discs.len(), 2);
    let mut all = plate_body;
    for d in discs {
        let disc = prism(&d.region, &xy, 0.0, 5.0);
        near("the hole alone", vol(&disc), 25.0 * PI * 5.0, 1e-9);
        all = union(&all, &disc);
    }
    sound("all", &all);
    assert_eq!(solids(&all), 1);
    near("all", vol(&all), 12000.0, 1e-9);
}

/// SolidCraft's `default_extrude_profiles_keep_even_depth_islands_and_separate_outlines`: three
/// nested squares (30, 20, 10) and a separate 10 square give four profiles, two rings (500 and
/// 300), the inner square and the separate one (100 each). Those at even depth, the outer ring,
/// the inner square and the separate square, extruded 5, are three bodies of
/// `(900 - 400 + 100 + 100) 5`.
#[test]
fn default_extrude_profiles_keep_even_depth_islands_and_separate_outlines() {
    let mut pieces = Vec::new();
    for (a, b) in [
        ([0.0, 0.0], [30.0, 30.0]),
        ([5.0, 5.0], [25.0, 25.0]),
        ([10.0, 10.0], [20.0, 20.0]),
        ([40.0, 0.0], [50.0, 10.0]),
    ] {
        pieces.extend(rect(a, b));
    }
    let found = profiles(&pieces);
    assert_eq!(by_area(&found), [100.0, 100.0, 300.0, 500.0]);
    let xy = xy_at([0.0; 3]);
    let kept: Vec<Brep> = found
        .iter()
        .filter(|p| p.region.area() != 300.0)
        .map(|p| prism(&p.region, &xy, 0.0, 5.0))
        .collect();
    assert_eq!(kept.len(), 3);
    let joined = kept[1..].iter().fold(kept[0].clone(), |a, b| union(&a, b));
    sound("even depth", &joined);
    assert_eq!(solids(&joined), 3, "three bodies");
    near(
        "even depth",
        vol(&joined),
        (900.0 - 400.0 + 100.0 + 100.0) * 5.0,
        1e-9,
    );
}

/// SolidCraft's `default_extrude_profiles_keep_a_cell_another_crossing_loop_holds` (#24857):
/// nine 5 x 5 squares in a 3 x 3 grid, 3 apart, overlap their neighbours and together cover
/// `[0, 11]^2`. The centre cell `[5, 6]^2` is one of the profiles; the profiles' union is the
/// square `[0, 11]^2`, extruded 1 the box of 121 with 6 faces.
#[test]
fn default_extrude_profiles_keep_a_cell_another_crossing_loop_holds() {
    let mut pieces = Vec::new();
    for x in [0.0, 3.0, 6.0] {
        for y in [0.0, 3.0, 6.0] {
            pieces.extend(rect([x, y], [x + 5.0, y + 5.0]));
        }
    }
    let found = profiles(&pieces);
    let total: f64 = found.iter().map(|p| p.region.area()).sum();
    near("cells", total, 121.0, 1e-12);
    assert!(
        found.iter().any(|p| {
            let c = p.region.area();
            c == 1.0 && p.region.holes().is_empty() && {
                let s = p.region.outer().segments();
                s.iter().all(|g| {
                    let (a, b) = (g.start(), g.end());
                    [a.x, a.y, b.x, b.y].iter().all(|v| *v == 5.0 || *v == 6.0)
                })
            }
        }),
        "the centre cell [5, 6]^2 is a profile"
    );
    let cells: Vec<&Region> = found.iter().map(|p| &p.region).collect();
    let merged = scx_planar::boolean(
        &cells,
        &[],
        RegionOp::Union,
        Document::default().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(merged.len(), 1);
    near("union", merged[0].region.area(), 121.0, 1e-12);
    let body = prism(&merged[0].region, &xy_at([0.0; 3]), 0.0, 1.0);
    sound("grid", &body);
    near("grid", vol(&body), 121.0, 1e-12);
    assert_eq!(body.faces().len(), 6);
}

/// The thin-wall half of SolidCraft's
/// `symmetric_extrude_thin_wall_uses_total_distance_and_to_object_remains_one_sided`: a 2 mm wall
/// centred on the 10 mm square (the square offset 1 each way, its corners square), extruded
/// symmetric over a total of 10: the box from z = -5 to 5 and `(12^2 - 8^2) 10 = 800`.
#[test]
fn symmetric_extrude_thin_wall_uses_total_distance() {
    let square = rect([0.0, 0.0], [10.0, 10.0]);
    let res = Document::default().resolution();
    let side = |d: f64| -> Vec<Segment> {
        offset_loop(&square, d, res, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .into_iter()
            .flatten()
            .collect()
    };
    let (a, b) = (side(1.0), side(-1.0));
    let (ra, rb) = (region(a.clone(), Vec::new()), region(b.clone(), Vec::new()));
    let (outer, inner) = if ra.area() > rb.area() {
        (a, b)
    } else {
        (b, a)
    };
    let wall = region(outer, vec![inner]);
    near("wall", wall.area(), 144.0 - 64.0, 1e-12);
    let body = prism(&wall, &xy_at([0.0; 3]), -5.0, 5.0);
    sound("thin wall", &body);
    near("thin wall", vol(&body), 800.0, 1e-12);
    let (lo, hi) = bounds(&body);
    at(lo, [-1.0, -1.0, -5.0], "thin wall");
    at(hi, [11.0, 11.0, 5.0], "thin wall");
}

/// The kernel half of SolidCraft's `ambiguous_and_missing_curve_picks_are_errors`: a circle of
/// radius 10 cut by a line across it, and a circle of radius 3 apart. The two half discs are
/// both bounded by exactly the circle and the line (so a pick by those curves names two
/// profiles: the app refuses it); no profile is bounded by the circle alone, nor by the small
/// circle with the line; the small disc alone extruded 2 is `9 pi 2`.
#[test]
fn ambiguous_and_missing_curve_picks_are_errors() {
    let pieces = [
        circle([0.0, 0.0], 10.0),
        Segment::line(p2(-20.0, 0.0), p2(20.0, 0.0)),
        circle([40.0, 0.0], 3.0),
    ];
    let found = profiles(&pieces);
    let bounded_by = |want: &[usize]| {
        found
            .iter()
            .filter(|p| p.hole_pieces.is_empty() && p.outer_pieces == want)
            .count()
    };
    assert_eq!(bounded_by(&[0, 1]), 2, "both halves: {found:?}");
    assert_eq!(bounded_by(&[0]), 0);
    assert_eq!(bounded_by(&[1, 2]), 0);
    assert_eq!(bounded_by(&[2]), 1);
    let dot = found.iter().find(|p| p.outer_pieces == [2]).unwrap();
    let body = prism(&dot.region, &xy_at([0.0; 3]), 0.0, 2.0);
    sound("dot", &body);
    near("dot", vol(&body), PI * 9.0 * 2.0, 1e-9);
}
