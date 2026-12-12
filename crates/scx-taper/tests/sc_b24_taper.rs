// Written for solidcorex. Apache-2.0.
//! SolidCraft's tapered-extrude tests of batch B24 (row PF3018, SolidCraft 3ca17ff6e4),
//! restated on [`extrude`] and [`extrude_footed`]: each held to its closed form (an integral
//! where the section has no closed-form volume), its counts or a named refusal, and every body
//! to the full check.
//!
//! SolidCraft's taper grows the profile for a positive angle; scx's narrows it, so each
//! SolidCraft angle is given here negated ([`sc`]). SolidCraft's "operation cut/join" is the
//! Boolean with the tapered body; its symmetric and two-sided extrudes are two tapered halves
//! joined. SolidCraft's `extrude_sheet_tapered` is the tapered solid's walls without its caps
//! (its own docs): restated as the walls' faces of the solid.
//!
//! Not restated: `a_tapered_cut_through_the_sheet_is_cut_as_its_shadow` (sheet metal's rule
//! that a cut goes square through as its widest section: app logic), and
//! `extrude_sheet_tapered_refuses_bad_input`'s checks of the adapter's own arguments (a corner
//! rule per profile, no profiles).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Made;
use scx_mass::{Mass, MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, PlanarError, Region, Segment};
use scx_surface::Surface;
use scx_taper::{
    FootedFaces, Span, Taper, TaperError, TaperFaces, TaperRefusal, extrude, extrude_footed,
};

const DEG: f64 = PI / 180.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `origin` with normal `z` and x axis `x`.
fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The world frame moved to `origin`.
fn at(origin: [f64; 3]) -> Frame {
    frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn circle(c: [f64; 2], r: f64, sense: Sense) -> Vec<Segment> {
    vec![Segment::circle(p(c[0], c[1]), r, sense)]
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

/// SolidCraft's tapered extrude of `r` in `f` over `span`, its taper `sc_deg` degrees as
/// SolidCraft signs it (positive grows the profile), its corners extended.
fn sc(r: &Region, f: &Frame, span: [f64; 2], sc_deg: f64) -> Result<Made<TaperFaces>, TaperError> {
    with_cx(|cx| {
        extrude(
            r,
            f,
            Span::new(mm(span[0]), mm(span[1])),
            Taper::new(-sc_deg * DEG, Corner::Extend),
            cx,
        )
    })
}

/// [`sc`], which must build a body that passes the full check.
fn built(case: &str, r: &Region, f: &Frame, span: [f64; 2], sc_deg: f64) -> Made<TaperFaces> {
    let m = sc(r, f, span, sc_deg).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &m.body);
    m
}

/// SolidCraft's `extrude_tapered_between` with a foot: [`extrude_footed`] over `span`.
fn footed(r: &Region, span: [f64; 2], foot: f64, sc_deg: f64) -> Made<FootedFaces> {
    let m = with_cx(|cx| {
        extrude_footed(
            r,
            &at([0.0; 3]),
            Span::new(mm(span[0]), mm(span[1])),
            Taper::new(-sc_deg * DEG, Corner::Extend),
            mm(foot),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("foot {foot}: {e:?}"));
    sound("footed", &m.body);
    m
}

/// The body passes the full check as a solid with nothing found.
fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

fn props(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    props(b).volume
}

/// The area of the faces `faces` of `b`, each counted once.
fn area_of(b: &Brep, faces: impl IntoIterator<Item = FaceId>) -> f64 {
    let faces: BTreeSet<FaceId> = faces.into_iter().collect();
    faces
        .into_iter()
        .map(|f| {
            face_area(
                b.face(f).unwrap(),
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn walls(f: &TaperFaces) -> Vec<FaceId> {
    f.walls.iter().flatten().copied().collect()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn near(case: &str, got: f64, want: f64, tol: f64) {
    assert!(
        rel(got, want) <= tol,
        "{case}: {got} vs {want} ({:e})",
        rel(got, want)
    );
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&at(corner), size.map(mm), cx))
        .unwrap()
        .body
}

/// Simpson's rule of `f` over `a..b` in `n` (even) pieces.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// SolidCraft's `drafted_volume(w, d, 0, h, t)`: `∫ (w + 2 z t)(d + 2 z t) dz` over `0..h`.
fn drafted_volume(w: f64, d: f64, h: f64, t: f64) -> f64 {
    h * (w * d + t * h * (w + d) + 4.0 * t * t * h * h / 3.0)
}

/// The frustum of a cone `h` high between radii `r0` and `r1`.
fn frustum(h: f64, r0: f64, r1: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// The frustum of a square pyramid `h` high between sides `a0` and `a1`.
fn square_frustum(h: f64, a0: f64, a1: f64) -> f64 {
    h / 3.0 * (a0 * a0 + a0 * a1 + a1 * a1)
}

/// `a_symmetric_taper_drafts_both_halves_from_the_start` (`engine/src/cmd/features_more_tests.rs`),
/// #22419: a 30 x 20 rectangle extruded 12 each way, both halves growing 6 degrees from the
/// profile: two frusta back to back, `2 drafted_volume(30, 20, 12, tan 6)`; the area is the two
/// far caps `(w + 24 t)(d + 24 t)` and both halves' walls `2 (w + d + 2 h t) h / cos 6`. The
/// halves meet on the profile, which is no face.
#[test]
fn a_symmetric_taper_drafts_both_halves_from_the_start() {
    let (w, d, h) = (30.0, 20.0, 12.0);
    let (a, t) = (6.0 * DEG, fmath::tan(6.0 * DEG));
    let r = region(polygon(&[[0.0, 0.0], [w, 0.0], [w, d], [0.0, d]]), vec![]);
    let up = built("up", &r, &at([0.0; 3]), [0.0, h], 6.0);
    let down = built("down", &r, &at([0.0; 3]), [0.0, -h], 6.0);
    let b = op(&up.body, &down.body, BooleanOp::Union);
    sound("symmetric", &b);
    let far = (w + 2.0 * h * t) * (d + 2.0 * h * t);
    let side = 2.0 * (w + d + 2.0 * h * t) * h / fmath::cos(a);
    let m = props(&b);
    near("volume", m.volume, 2.0 * drafted_volume(w, d, h, t), 1e-12);
    near("area", m.area, 2.0 * (far + side), 1e-12);
    assert_eq!(b.faces().len(), 10, "two caps and eight walls");
}

/// `a_two_sided_drafted_cut_removes_both_frusta` (`engine/src/cmd/features_more_tests.rs`),
/// #22419: a 30 x 20 rectangle cut 12 up growing 6 degrees and 5 down narrowing 3 degrees out
/// of a 50 x 40 x 40 block from `(-10, -10, -20)`: the block less both frusta (they stay
/// inside it).
#[test]
fn a_two_sided_drafted_cut_removes_both_frusta() {
    let (w, d) = (30.0, 20.0);
    let r = region(polygon(&[[0.0, 0.0], [w, 0.0], [w, d], [0.0, d]]), vec![]);
    let up = built("up", &r, &at([0.0; 3]), [0.0, 12.0], 6.0);
    let down = built("down", &r, &at([0.0; 3]), [0.0, -5.0], -3.0);
    let block = block([-10.0, -10.0, -20.0], [50.0, 40.0, 40.0]);
    let b = op(
        &op(&block, &up.body, BooleanOp::Subtract),
        &down.body,
        BooleanOp::Subtract,
    );
    sound("cut", &b);
    let removed = drafted_volume(w, d, 12.0, fmath::tan(6.0 * DEG))
        + drafted_volume(w, d, 5.0, fmath::tan(-3.0 * DEG));
    near("cut", vol(&b), 50.0 * 40.0 * 40.0 - removed, 1e-12);
    assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1);
}

/// `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight` (`engine/src/extent_tests.rs`),
/// #13188: a taper of 0 on a 40 x 30 rectangle with a hole r 5 is the straight extrusion,
/// `(40 30 - 25 pi) 10`, record for record.
#[test]
fn extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight() {
    let r = region(
        polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]]),
        vec![circle([20.0, 15.0], 5.0, Sense::Reversed)],
    );
    let zero = built("zero", &r, &at([0.0; 3]), [0.0, 10.0], 0.0);
    near("zero", vol(&zero.body), (1200.0 - 25.0 * PI) * 10.0, 1e-12);
    let plain =
        with_cx(|cx| scx_make::extrude(&r, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx))
            .unwrap();
    assert_eq!(
        scx_record::encode(&zero.body).unwrap(),
        scx_record::encode(&plain.body).unwrap()
    );
}

/// `a_circle_extruded_with_a_45_degree_inward_taper_closes_to_a_cone` (`engine/src/tests.rs`),
/// #15679: circles extruded 3 at 45 degrees in: radius 2 closes 2 up and radius 3 at the far
/// end, each its cone `pi r^3 / 3`; radius 10 is the frustum to 7, and radius 2 at 45 degrees
/// out the frustum to 5. The report's case: the radius 3 circle pulled 3 down from the bottom
/// of a 30 x 30 x 10 block and joined adds its cone, `9000 + 9 pi`.
#[test]
fn a_circle_extruded_with_a_45_degree_inward_taper_closes_to_a_cone() {
    for (r, taper, want) in [
        (2.0, -45.0, PI * 8.0 / 3.0),
        (3.0, -45.0, PI * 9.0),
        (10.0, -45.0, 219.0 * PI),
        (2.0, 45.0, 39.0 * PI),
    ] {
        let case = format!("r {r} taper {taper}");
        let c = region(circle([0.0, 0.0], r, Sense::Forward), vec![]);
        let m = built(&case, &c, &at([0.0; 3]), [0.0, 3.0], taper);
        near(&case, vol(&m.body), want, 1e-12);
    }
    let block = block([0.0; 3], [30.0, 30.0, 10.0]);
    let c = region(circle([15.0, 15.0], 3.0, Sense::Forward), vec![]);
    let cone = built("down", &c, &at([0.0; 3]), [0.0, -3.0], -45.0);
    let b = op(&block, &cone.body, BooleanOp::Union);
    sound("joined", &b);
    assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1);
    near("joined", vol(&b), 9000.0 + 9.0 * PI, 1e-12);
}

/// `a_tapered_cut_of_slivers_between_an_arc_and_a_chord_builds` (`engine/src/tests.rs`), #18978:
/// a knob r 15 x 8 and the ten slivers between its top's circle and the inscribed decagon (a
/// corner at 90 degrees), cut down 10.2 tapering 1 degree in: each sliver at depth `h` is the
/// segment of the circle `15 - h tan 1` cut off by the chord moved in to `15 cos 18 + h tan 1`;
/// the cut takes ten of them through the knob's 8 (Simpson's rule, 2000 pieces).
#[test]
fn a_tapered_cut_of_slivers_between_an_arc_and_a_chord_builds() {
    let knob = with_cx(|cx| scx_make::cylinder(&at([0.0; 3]), mm(15.0), mm(8.0), cx))
        .unwrap()
        .body;
    let corner = |k: usize| {
        let a = (90.0 + 36.0 * k as f64) * DEG;
        p(15.0 * fmath::cos(a), 15.0 * fmath::sin(a))
    };
    let mut b = knob.clone();
    for k in 0..10 {
        let (s, e) = (corner(k), corner(k + 1));
        let sliver = region(
            vec![
                Segment::arc(p(0.0, 0.0), s, e, Sense::Forward),
                Segment::line(e, s),
            ],
            vec![],
        );
        let tool = built(
            &format!("sliver {k}"),
            &sliver,
            &at([0.0, 0.0, 8.0]),
            [0.0, -10.2],
            -1.0,
        );
        b = op(&b, &tool.body, BooleanOp::Subtract);
    }
    sound("knob", &b);
    assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1);
    let (t, d0) = (fmath::tan(DEG), 15.0 * fmath::cos(18.0 * DEG));
    let segment = |h: f64| {
        let (r, d) = (15.0 - h * t, d0 + h * t);
        r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
    };
    let want = 10.0 * simpson(segment, 0.0, 8.0, 2000);
    near("slivers", vol(&knob) - vol(&b), want, 1e-9);
}

/// `a_tapered_extrude_on_a_tilted_plane_rises_along_its_normal` (`engine/src/tests.rs`), #29562:
/// a circle r 10 on a plane tilted `t` about x (normal `(0, -sin t, cos t)`), extruded 30
/// tapering 3 degrees in, is the frustum about the normal to `10 - 30 tan 3`: one cone face,
/// `pi h (R^2 + R r + r^2) / 3`, its centroid on the normal `h (R^2 + 2 R r + 3 r^2) /
/// (4 (R^2 + R r + r^2))` from the base.
#[test]
fn a_tapered_extrude_on_a_tilted_plane_rises_along_its_normal() {
    let (big, h) = (10.0, 30.0);
    let small = big - h * fmath::tan(3.0 * DEG);
    let sum = big * big + big * small + small * small;
    let along = h * (big * big + 2.0 * big * small + 3.0 * small * small) / (4.0 * sum);
    let c = region(circle([0.0, 0.0], big, Sense::Forward), vec![]);
    for tilt in [8.0, 3.0, 11.0, 20.0] {
        let (sin, cos) = (fmath::sin(tilt * DEG), fmath::cos(tilt * DEG));
        let f = frame([0.0; 3], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
        let m = built(&format!("{tilt}"), &c, &f, [0.0, h], -3.0);
        let cones = m
            .body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .count();
        assert_eq!(cones, 1, "{tilt} deg");
        let props = props(&m.body);
        near(&format!("{tilt}"), props.volume, PI * h * sum / 3.0, 1e-12);
        let got = props.centroid().unwrap();
        let want = Point3::new(0.0, -sin * along, cos * along);
        assert!(
            (got - want).length() < 1e-9,
            "{tilt} deg: {got:?} against {want:?}"
        );
    }
}

/// `extrude_taper_sign_sets_far_face_size` (`engine/src/tests.rs`): a 10 x 10 square up 10
/// tapered 5 degrees out (SolidCraft's +5) ends in a cap `(10 + 20 tan 5)^2` larger than the
/// profile; at -5 in, `(10 - 20 tan 5)^2` smaller.
#[test]
fn extrude_taper_sign_sets_far_face_size() {
    let sq = region(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![],
    );
    for angle in [5.0, -5.0] {
        let m = built(&format!("{angle}"), &sq, &at([0.0; 3]), [0.0, 10.0], angle);
        assert_eq!(m.faces.ends.len(), 1);
        let width = 10.0 + 20.0 * fmath::tan(angle * DEG);
        let area = area_of(&m.body, m.faces.ends.iter().copied());
        near(&format!("{angle}"), area, width * width, 1e-12);
        assert_eq!(area > 100.0, angle > 0.0);
    }
}

/// `tapered_extrude_of_a_profile_mixing_lines_and_an_arc` (`engine/src/tests.rs`), #546: the D
/// (back 9.2, sides 7.4, a half-round front R 4.6 tangent to them) grows by `d = z tan 5` with
/// mitred corners: `A(d) = A0 + P d + (2 + pi / 2) d^2`, integrated over the 10 height.
#[test]
fn tapered_extrude_of_a_profile_mixing_lines_and_an_arc() {
    let mut d = polygon(&[[0.0, 4.6], [-7.4, 4.6], [-7.4, -4.6], [0.0, -4.6]]);
    d.pop();
    d.push(Segment::arc(
        p(0.0, 0.0),
        p(0.0, -4.6),
        p(0.0, 4.6),
        Sense::Forward,
    ));
    let m = built("D", &region(d, vec![]), &at([0.0; 3]), [0.0, 10.0], 5.0);
    let (t, h) = (fmath::tan(5.0 * DEG), 10.0);
    let (a0, pr, k) = (
        7.4 * 9.2 + PI * 4.6 * 4.6 / 2.0,
        2.0 * 7.4 + 9.2 + PI * 4.6,
        2.0 + PI / 2.0,
    );
    let want = a0 * h + pr * t * h * h / 2.0 + k * t * t * h * h * h / 3.0;
    near("D", vol(&m.body), want, 1e-12);
}

/// The 20 x 10 rectangle drawn whole, and with its bottom side in two collinear pieces.
fn split_and_whole() -> (Region, Region) {
    let split = region(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
    );
    let whole = region(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]]),
        vec![],
    );
    (split, whole)
}

/// `collinear_profile_lines_taper_into_one_side_face` (`kernel-solidcore/src/history_tests.rs`),
/// #1788, its solid: a 20 x 10 rectangle whose bottom side is drawn in two collinear pieces
/// tapers 5 degrees out, with no foot and with a foot of 1 from 1 below, into the same solid as
/// the side drawn whole. Its faces are
/// [`collinear_profile_lines_taper_into_one_side_face_and_one_wall`].
#[test]
fn collinear_profile_lines_taper_into_the_same_solid() {
    let (split, whole) = split_and_whole();
    let (a, b) = (
        built("split", &split, &at([0.0; 3]), [0.0, 5.0], 5.0),
        built("whole", &whole, &at([0.0; 3]), [0.0, 5.0], 5.0),
    );
    near("plain", vol(&a.body), vol(&b.body), 1e-12);
    let (a, b) = (
        footed(&split, [-1.0, 5.0], 1.0, 5.0),
        footed(&whole, [-1.0, 5.0], 1.0, 5.0),
    );
    near("footed", vol(&a.body), vol(&b.body), 1e-12);
}

/// `collinear_profile_lines_taper_into_one_side_face`, its faces: as the straight extrusion
/// given the two pieces as one run (`scx_make::extrude_joined`) has as many faces as the whole
/// side, the tapered one does, the two pieces naming one sloped wall (with a foot, one foot and
/// one slope). The taper takes no runs yet: the row adds them, and this test then gives them.
#[test]
#[ignore = "PF3213: the taper takes no runs; collinear pieces give two coplanar walls"]
fn collinear_profile_lines_taper_into_one_side_face_and_one_wall() {
    let (split, whole) = split_and_whole();
    let straight = |r: &Region, joins: &[Vec<bool>]| {
        let span = Span::new(mm(0.0), mm(5.0));
        with_cx(|cx| scx_make::extrude_joined(r, joins, &at([0.0; 3]), span, cx))
            .unwrap()
            .body
            .faces()
            .len()
    };
    let run = [vec![false, true, false, false, false]];
    assert_eq!(straight(&split, &run), straight(&whole, &[]), "straight");
    let (a, b) = (
        built("split", &split, &at([0.0; 3]), [0.0, 5.0], 5.0),
        built("whole", &whole, &at([0.0; 3]), [0.0, 5.0], 5.0),
    );
    assert_eq!(a.body.faces().len(), b.body.faces().len(), "plain");
    assert_eq!(
        a.faces.walls[0][0], a.faces.walls[0][1],
        "one wall from both pieces"
    );
    let (a, b) = (
        footed(&split, [-1.0, 5.0], 1.0, 5.0),
        footed(&whole, [-1.0, 5.0], 1.0, 5.0),
    );
    assert_eq!(a.body.faces().len(), b.body.faces().len(), "footed");
    assert_eq!(
        a.faces.walls[0][0], a.faces.walls[0][1],
        "one foot and slope from both pieces"
    );
}

/// `extrude_sheet_tapered_walls_have_their_closed_form_areas` (`kernel-solidcore/src/surfaces.rs`):
/// the walls of tapered extrusions against their closed forms. A square of side 20 leaning out
/// 10 degrees over 10: four trapezoids, `4 (a + h tan a) h / cos a`, the solid the frustum; down
/// from 3 leaning in, `4 (a - h tan a) h / cos a`, widest at the start; a circle r 5 leaning in:
/// `pi (r + r') h / cos a`; the square with a hole r 4 leaning out 5 degrees, the hole's wall
/// leaning the other way; a circle r 5 leaning in 60 degrees closes at its centre `5 / tan 60`
/// up: the cone `pi r^2 / sin 60`.
#[test]
fn extrude_sheet_tapered_walls_have_their_closed_form_areas() {
    let sq = || polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let (h, alpha) = (10.0, 10.0 * DEG);
    let (grow, cos) = (h * fmath::tan(alpha), fmath::cos(alpha));
    let m = built("out", &region(sq(), vec![]), &at([0.0; 3]), [0.0, h], 10.0);
    assert_eq!(walls(&m.faces).len(), 4);
    near(
        "out",
        area_of(&m.body, walls(&m.faces)),
        4.0 * (20.0 + grow) * h / cos,
        1e-12,
    );
    let side = 20.0 + 2.0 * grow;
    near(
        "out volume",
        vol(&m.body),
        square_frustum(h, 20.0, side),
        1e-12,
    );
    let down = built(
        "down",
        &region(sq(), vec![]),
        &at([0.0; 3]),
        [3.0, 3.0 - h],
        -10.0,
    );
    near(
        "down",
        area_of(&down.body, walls(&down.faces)),
        4.0 * (20.0 - grow) * h / cos,
        1e-12,
    );
    let (lo, hi) = extent(&down.body, 2);
    assert!(
        (hi - 3.0).abs() < 1e-12 && (lo - 3.0 + h).abs() < 1e-12,
        "{lo} {hi}"
    );
    let (lo, hi) = extent(&down.body, 0);
    assert!(
        lo.abs() < 1e-12 && (hi - 20.0).abs() < 1e-12,
        "widest at the start: {lo} {hi}"
    );
    let disc = region(circle([0.0, 0.0], 5.0, Sense::Forward), vec![]);
    let cone = built("disc", &disc, &at([0.0; 3]), [0.0, h], -10.0);
    near(
        "disc",
        area_of(&cone.body, walls(&cone.faces)),
        PI * (10.0 - grow) * h / cos,
        1e-12,
    );
    let ring = region(sq(), vec![circle([10.0, 10.0], 4.0, Sense::Reversed)]);
    let beta = 5.0 * DEG;
    let (g, cb) = (h * fmath::tan(beta), fmath::cos(beta));
    let m = built("ring", &ring, &at([0.0; 3]), [0.0, h], 5.0);
    let want = 4.0 * (20.0 + g) * h / cb + PI * (8.0 - g) * h / cb;
    near("ring", area_of(&m.body, walls(&m.faces)), want, 1e-12);
    let steep = 60.0 * DEG;
    let m = built("steep", &disc, &at([0.0; 3]), [0.0, h], -60.0);
    near(
        "steep",
        area_of(&m.body, walls(&m.faces)),
        PI * 25.0 / fmath::sin(steep),
        1e-12,
    );
    assert!(m.faces.ends.is_empty());
    let (lo, hi) = extent(&m.body, 2);
    assert!(
        lo.abs() < 1e-12 && (hi - 5.0 / fmath::tan(steep)).abs() < 1e-12,
        "{lo} {hi}"
    );
}

/// The least and greatest `axis` coordinate of `b`'s vertices (each extent here is reached at
/// a vertex).
fn extent(b: &Brep, axis: usize) -> (f64, f64) {
    b.vertices()
        .map(|v| v.point().to_array()[axis])
        .fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)))
}

/// `extrude_sheet_tapered_refuses_bad_input` (`kernel-solidcore/src/surfaces.rs`), the kernel's
/// part: a disc r 5 tapers; a right angle and NaN are refused as out of range, heights not apart
/// or not finite as a bad span, and an open chain is no region. The square of side 20 with a
/// hole r 4 leaning in 30 degrees over 10 (the sides come in 5.77 and the hole grows as much, so
/// they meet 2.18 up): SolidCraft refuses it.
#[test]
fn extrude_sheet_tapered_refuses_bad_input() {
    let disc = region(circle([0.0, 0.0], 5.0, Sense::Forward), vec![]);
    assert!(sc(&disc, &at([0.0; 3]), [0.0, 10.0], 0.1 / DEG).is_ok());
    for a in [90.0, f64::NAN] {
        let e = sc(&disc, &at([0.0; 3]), [0.0, 10.0], a).unwrap_err();
        assert!(
            matches!(e, TaperError::Refused(TaperRefusal::AngleOutOfRange { .. })),
            "{a}: {e:?}"
        );
    }
    for span in [[2.0, 2.0], [0.0, f64::INFINITY]] {
        let e = sc(&disc, &at([0.0; 3]), span, 5.0).unwrap_err();
        assert!(
            matches!(e, TaperError::Refused(TaperRefusal::Span { .. })),
            "{span:?}: {e:?}"
        );
    }
    let open = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
    ];
    let e = Region::new(open, vec![], Document::default().resolution()).unwrap_err();
    assert!(matches!(e, PlanarError::Open { .. }), "{e:?}");
    let ring = region(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]),
        vec![circle([10.0, 10.0], 4.0, Sense::Reversed)],
    );
    // The section at z: the square of side 20 - 2 z t round the disc of radius 4 + z t; past
    // the touch at z0 the disc's segments beyond the sides are not taken twice, and at z1 the
    // disc reaches the corners, leaving nothing.
    let t = fmath::tan(30.0 * DEG);
    let area = |z: f64| {
        let (half, rho) = (10.0 - z * t, 4.0 + z * t);
        let seg = (rho * rho * fmath::acos(half / rho) - half * (rho * rho - half * half).sqrt())
            .max(0.0);
        let s = 2.0 * half;
        (s * s - PI * rho * rho + 4.0 * if rho > half { seg } else { 0.0 }).max(0.0)
    };
    let z0 = 6.0 / (2.0 * t);
    match sc(&ring, &at([0.0; 3]), [0.0, 10.0], -30.0) {
        // SolidCraft refuses it, and so does scx today, naming the event (PF3216).
        Err(e) => assert!(
            matches!(e, TaperError::Refused(_) | TaperError::Unsupported(_)),
            "{e:?}"
        ),
        Ok(m) => {
            sound("ring", &m.body);
            let zc = corner_meets(t);
            let want = simpson(area, 0.0, z0, 2000) + simpson(area, z0, zc, 2000);
            near("ring", vol(&m.body), want, 1e-9);
        }
    }
}

/// Where the disc of radius `4 + z t` about the square's centre reaches the square's corners,
/// which move in along the diagonal: `sqrt 2 (10 - z t) = 4 + z t`.
fn corner_meets(t: f64) -> f64 {
    let r2 = 2.0_f64.sqrt();
    (10.0 * r2 - 4.0) / ((r2 + 1.0) * t)
}

/// `tapered_extrude_between_with_a_foot` (`kernel-solidcore/src/tests.rs`): a square of side 40
/// at `z = 0` tapered 10 degrees out from 2 below to 10 above with a foot 0.5: the sides stand
/// straight from `-2` at `s0 = 40 - 4 tan 10` for the foot, then slope to `s1 = 40 + 20 tan 10`:
/// `0.5 s0^2 + 11.5 (s0^2 + s0 s1 + s1^2) / 3`, ten faces. A foot of 7 (over half the span,
/// which SolidCraft refuses) is the same rule: the prism 7 high and the frustum over 5.
#[test]
fn tapered_extrude_between_with_a_foot() {
    let t = fmath::tan(10.0 * DEG);
    let side = |z: f64| 40.0 + 2.0 * z * t;
    let (s0, s1) = (side(-2.0), side(10.0));
    let h = s0 / 2.0;
    let sq = region(polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]]), vec![]);
    for foot in [0.5, 7.0] {
        let m = footed(&sq, [-2.0, 10.0], foot, 10.0);
        let rise = 12.0 - foot;
        let want = foot * s0 * s0 + square_frustum(rise, s0, s1);
        near(&format!("foot {foot}"), vol(&m.body), want, 1e-12);
        let (lo, hi) = extent(&m.body, 2);
        assert!(
            (lo + 2.0).abs() < 1e-12 && (hi - 10.0).abs() < 1e-12,
            "{lo} {hi}"
        );
        assert_eq!(m.body.faces().len(), 10, "foot {foot}");
    }
}

/// `tapered_extrude_closes_a_narrow_slot_and_refuses_a_closing_hole` (`kernel-solidcore/src/tests.rs`):
/// a 10 square with a slot 0.2 wide and 8 long from its top side, up 2 tapering 10 degrees
/// out: the square grows to `10 + 2 z t`, `((10 + 4 t)^3 - 1000) / (6 t)`, and the slot narrows
/// to `0.2 - 2 z t`, closing at `0.1 / t` (0.567, below the top), taking `0.08 / t`. Its closing
/// hole is [`a_tapered_hole_that_closes_builds_its_blind_cone_or_is_refused_by_name`].
#[test]
fn tapered_extrude_closes_a_narrow_slot_and_refuses_a_closing_hole() {
    let slot = region(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [5.1, 10.0],
            [5.1, 2.0],
            [4.9, 2.0],
            [4.9, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
    );
    let t = fmath::tan(10.0 * DEG);
    let m = built("slot", &slot, &at([0.0; 3]), [0.0, 2.0], 10.0);
    let want = (fmath::powi(10.0 + 4.0 * t, 3) - 1000.0) / (6.0 * t) - 0.08 / t;
    near("slot", vol(&m.body), want, 1e-12);
}

/// `tapered_extrude_closes_a_narrow_slot_and_refuses_a_closing_hole`'s second half: a disc r 5
/// with a hole r 0.3 up 2 tapering 10 degrees out closes the hole at `0.3 / t` (1.70), leaving
/// a blind cone open at the bottom: `pi ((5 + 2 t)^3 - 125) / (3 t) - pi 0.3^3 / (3 t)`.
/// SolidCraft refuses it ("the taper closes the profile"); scx must build that solid or refuse
/// it by name, not fail as a defect.
#[test]
#[ignore = "PF3212: a closing hole's taper fails as Defect(Build(Pcurve(Winds)))"]
fn a_tapered_hole_that_closes_builds_its_blind_cone_or_is_refused_by_name() {
    let t = fmath::tan(10.0 * DEG);
    let ring = region(
        circle([0.0, 0.0], 5.0, Sense::Forward),
        vec![circle([0.0, 0.0], 0.3, Sense::Reversed)],
    );
    match sc(&ring, &at([0.0; 3]), [0.0, 2.0], 10.0) {
        Err(e) => assert!(
            matches!(e, TaperError::Refused(_) | TaperError::Unsupported(_)),
            "{e:?}"
        ),
        Ok(m) => {
            sound("closing hole", &m.body);
            let want = PI * (fmath::powi(5.0 + 2.0 * t, 3) - 125.0) / (3.0 * t)
                - PI * fmath::powi(0.3, 3) / (3.0 * t);
            near("closing hole", vol(&m.body), want, 1e-12);
        }
    }
}

/// `tapered_extrude_of_arcs_meeting_at_corners` (`kernel-solidcore/src/tests.rs`), #2810: a circle
/// r 49.2 with a lobe r 16.2 each side 41 out (four arcs of three circles meeting at corners)
/// tapered 45 degrees in down 2.5: every circle shrinks by `d = z tan 45` and each section is the
/// union of the shrunk circles, the circle plus each lobe less its lens (Simpson's rule, 2000
/// pieces). Six faces, between `z = -2.5` and 0.
#[test]
fn tapered_extrude_of_arcs_meeting_at_corners() {
    let (r0, w0, c, h): (f64, f64, f64, f64) = (49.2, 16.2, 41.0, 2.5);
    let x = (r0 * r0 - w0 * w0 + c * c) / (2.0 * c);
    let y = (r0 * r0 - x * x).sqrt();
    let o = p(0.0, 0.0);
    let lobed = vec![
        Segment::arc(o, p(x, y), p(-x, y), Sense::Forward),
        Segment::arc(p(-c, 0.0), p(-x, y), p(-x, -y), Sense::Forward),
        Segment::arc(o, p(-x, -y), p(x, -y), Sense::Forward),
        Segment::arc(p(c, 0.0), p(x, -y), p(x, y), Sense::Forward),
    ];
    let m = built(
        "lobed",
        &region(lobed, vec![]),
        &at([0.0; 3]),
        [0.0, -h],
        -45.0,
    );
    let area = |d: f64| {
        let (r, w) = (r0 - d, w0 - d);
        let lens = r * r * fmath::acos((c * c + r * r - w * w) / (2.0 * c * r))
            + w * w * fmath::acos((c * c + w * w - r * r) / (2.0 * c * w))
            - 0.5 * ((-c + r + w) * (c + r - w) * (c - r + w) * (c + r + w)).sqrt();
        PI * r * r + 2.0 * (PI * w * w - lens)
    };
    let want = simpson(area, 0.0, h, 2000);
    near("lobed", vol(&m.body), want, 1e-12);
    assert_eq!(m.body.faces().len(), 6);
    let (lo, hi) = extent(&m.body, 2);
    assert!(hi.abs() < 1e-12 && (lo + h).abs() < 1e-12, "{lo} {hi}");
}

/// `tapered_extrude_of_conics` (`kernel-solidcore/src/tests.rs`): a circle r 10 drawn as four
/// conics (weight `1 / sqrt 2`) tapered 8 degrees in over 12 is the cone frustum to
/// `10 - 12 tan 8`.
#[test]
fn tapered_extrude_of_conics() {
    let (r, h) = (10.0, 12.0);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let conic = |a: [f64; 2], apex: [f64; 2], b: [f64; 2]| {
        Segment::conic(p(a[0], a[1]), p(apex[0], apex[1]), p(b[0], b[1]), w).unwrap()
    };
    let disc = vec![
        conic([r, 0.0], [r, r], [0.0, r]),
        conic([0.0, r], [-r, r], [-r, 0.0]),
        conic([-r, 0.0], [-r, -r], [0.0, -r]),
        conic([0.0, -r], [r, -r], [r, 0.0]),
    ];
    let m = built(
        "conics",
        &region(disc, vec![]),
        &at([0.0; 3]),
        [0.0, h],
        -8.0,
    );
    let want = frustum(h, r, r - h * fmath::tan(8.0 * DEG));
    near("conics", vol(&m.body), want, 1e-9);
    let (_, hi) = extent(&m.body, 2);
    assert!((hi - h).abs() < 1e-12, "{hi}");
}

/// `tapered_extrude_swallows_a_short_tip` (`kernel-solidcore/src/tests.rs`): a wedge whose tip
/// is a flat 0.02 long tapers 5 degrees in over 2. Every wall leans in, so the tip's wall is a
/// triangle closing where the long sides meet across it (`z*`, about 0.126), and the long sides
/// meet in a ridge above. The section is the profile's lines moved in by `z tan 5`: a
/// quadrilateral below `z*`, a triangle above, each area quadratic in `z`, so Simpson's rule on
/// each piece is exact. Six faces: bottom, top, three sides and the tip's triangle.
#[test]
fn tapered_extrude_swallows_a_short_tip() {
    let (h, a) = (2.0, 5.0 * DEG);
    let pts = [p(0.0, -2.0), p(20.0, -0.01), p(20.0, 0.01), p(0.0, 2.0)];
    let wedge = region(polygon(&pts.map(|q| [q.x, q.y])), vec![]);
    let m = built("tip", &wedge, &at([0.0; 3]), [0.0, h], -5.0);
    let cross = |u: Vec2, v: Vec2| u.x * v.y - u.y * v.x;
    // Side i (from pts[i] to the next) moved in by t, to its left, as a point and direction.
    let moved = |i: usize, t: f64| {
        let (s, e) = (pts[i], pts[(i + 1) % 4]);
        let d = e - s;
        let u = d / d.length();
        (s + Vec2::new(-u.y, u.x) * t, u)
    };
    let meet = |(p0, t0): (Point2, Vec2), (p1, t1): (Point2, Vec2)| {
        p0 + t0 * (cross(p1 - p0, t1) / cross(t0, t1))
    };
    let past_tip = |t: f64| {
        let (q, u) = moved(1, t);
        cross(meet(moved(0, t), moved(2, t)) - q, u)
    };
    let tan = fmath::tan(a);
    let d = h * tan;
    let closes = d * past_tip(0.0) / (past_tip(0.0) - past_tip(d));
    let z_closes = closes / tan;
    assert!(
        z_closes > 0.0 && z_closes < h,
        "the tip's wall closes partway up, at {z_closes}"
    );
    let section = |z: f64| -> Vec<Point2> {
        let t = z * tan;
        if t <= closes {
            (0..4)
                .map(|i| meet(moved((i + 3) % 4, t), moved(i, t)))
                .collect()
        } else {
            let (low, high, left) = (moved(0, t), moved(2, t), moved(3, t));
            vec![meet(left, low), meet(low, high), meet(high, left)]
        }
    };
    let area = |z: f64| {
        let s = section(z);
        let n = s.len();
        (0..n)
            .map(|i| cross(s[i] - p(0.0, 0.0), s[(i + 1) % n] - p(0.0, 0.0)))
            .sum::<f64>()
            / 2.0
    };
    let simpson =
        |z0: f64, z1: f64| (z1 - z0) / 6.0 * (area(z0) + 4.0 * area(0.5 * (z0 + z1)) + area(z1));
    let want = simpson(0.0, z_closes) + simpson(z_closes, h);
    near("tip", vol(&m.body), want, 1e-12);
    assert_eq!(
        m.body.faces().len(),
        6,
        "bottom, top, three sides and the tip's triangle"
    );
}

/// `tapered_extrudes` (`kernel-solidcore/src/tests.rs`): a 40 square up 30 tapered 10 degrees
/// out is the square frustum, six faces; a circle r 10 down 10 tapered 20 degrees in the cone
/// frustum below the plane; 60 degrees in it closes at `10 / tan 60` (5.77) to the cone, #22149;
/// the square with a 10 x 10 square hole up 30 tapered 5 degrees in is one frustum less the
/// other, ten faces. At 30 degrees in the hole grows into the outer wall: SolidCraft refuses it.
#[test]
fn tapered_extrudes() {
    let sq = || polygon(&[[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]]);
    let m = built(
        "square",
        &region(sq(), vec![]),
        &at([0.0; 3]),
        [0.0, 30.0],
        10.0,
    );
    let top = 40.0 + 60.0 * fmath::tan(10.0 * DEG);
    near(
        "square",
        vol(&m.body),
        square_frustum(30.0, 40.0, top),
        1e-12,
    );
    assert_eq!(m.body.faces().len(), 6);
    let c = region(circle([0.0, 0.0], 10.0, Sense::Forward), vec![]);
    let m = built("down", &c, &at([0.0; 3]), [0.0, -10.0], -20.0);
    near(
        "down",
        vol(&m.body),
        frustum(10.0, 10.0, 10.0 - 10.0 * fmath::tan(20.0 * DEG)),
        1e-12,
    );
    let (lo, hi) = extent(&m.body, 2);
    assert!(hi.abs() < 1e-12 && (lo + 10.0).abs() < 1e-12, "{lo} {hi}");
    let m = built("apex", &c, &at([0.0; 3]), [0.0, 10.0], -60.0);
    let h = 10.0 / fmath::tan(60.0 * DEG);
    near("apex", vol(&m.body), PI * 100.0 * h / 3.0, 1e-12);
    let (lo, hi) = extent(&m.body, 2);
    assert!(lo.abs() < 1e-12 && (hi - h).abs() < 1e-12, "{lo} {hi}");
    let t = fmath::tan(5.0 * DEG);
    let hole = polygon(&[[-5.0, -5.0], [-5.0, 5.0], [5.0, 5.0], [5.0, -5.0]]);
    let ring = region(sq(), vec![hole]);
    let m = built("ring", &ring, &at([0.0; 3]), [0.0, 30.0], -5.0);
    let want =
        square_frustum(30.0, 40.0, 40.0 - 60.0 * t) - square_frustum(30.0, 10.0, 10.0 + 60.0 * t);
    near("ring", vol(&m.body), want, 1e-12);
    assert_eq!(m.body.faces().len(), 10);
    // At 30 degrees in the outer wall and the hole's meet all round at z* = 30 / (4 t), where
    // the section closes to the square ring they meet on: the solid ends there, its volume
    // `∫ (40 - 2 z t)^2 - (10 + 2 z t)^2 dz = 50 (30 z* - 2 t z*^2)`. SolidCraft refuses it.
    let t = fmath::tan(30.0 * DEG);
    let top = 30.0 / (4.0 * t);
    let m = built(
        "hole meets the wall",
        &ring,
        &at([0.0; 3]),
        [0.0, 30.0],
        -30.0,
    );
    near(
        "hole meets the wall",
        vol(&m.body),
        50.0 * (30.0 * top - 2.0 * t * top * top),
        1e-12,
    );
    assert!(m.faces.ends.is_empty());
}
