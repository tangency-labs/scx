// Written for solidcorex. Apache-2.0.
//! #2713: a square of 20 lofted 20 up to a circle, shelled inward. Each wall is ruled from a
//! side of the square to a quarter of the circle, and two walls touch at the circle, where the
//! crease between them ends. Past that end the offset walls still meet for a little way, and
//! the meet slides along them much faster than the crease runs on: the shell was refused from a
//! wall of 1.6 up on a circle of radius 5.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, JoinWhy, OffsetError, OffsetUnsupported, shell};
use scx_planar::Segment;
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// [`polygon_to`] the circle of radius 5, by a saved loft's rules.
fn polygon_to_circle(n: usize, r: f64, h: f64) -> Brep {
    polygon_to(5.0, n, r, h, LoftRules::as_saved())
}

/// The regular polygon of `n` sides with corners `r` from the axis on XY, a side towards -y,
/// lofted by `rules` to the circle of radius `round` on the plane `h` above, each segment a curve
/// drawn on its own ([`Section::with_joins`]).
fn polygon_to(round: f64, n: usize, r: f64, h: f64, rules: LoftRules) -> Brep {
    let corner = |i: usize| {
        let turn = std::f64::consts::TAU * (i as f64 + 0.5) / n as f64;
        Point2::new(
            r * scx_num::fmath::sin(turn),
            -r * scx_num::fmath::cos(turn),
        )
    };
    let sides = (0..n).map(|i| Segment::line(corner(i), corner((i + 1) % n)));
    let circle = Segment::circle(Point2::new(0.0, 0.0), round, Sense::Forward);
    let sections = [
        Section::new(level(0.0), sides.collect()).with_joins(vec![false; n]),
        Section::new(level(h), vec![circle]).with_joins(vec![false]),
    ];
    with_cx(|cx| loft(&sections, &Loft::new(rules), cx))
        .unwrap()
        .body
}

/// The square of 20 lofted 20 up.
fn square_to_circle() -> Brep {
    polygon_to_circle(4, 200.0_f64.sqrt(), 20.0)
}

/// `b` shelled `t` thick inward, both caps `open` or none.
fn shell_of(b: &Brep, t: f64, open: bool, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    shell_at(b, t, |_| open, cx)
}

/// `b` shelled `t` thick inward (outward below 0), open at the caps whose height `open` picks.
fn shell_at(
    b: &Brep,
    t: f64,
    open: impl Fn(f64) -> bool,
    cx: &mut Cx<'_>,
) -> Result<Brep, OffsetError> {
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(p) if open(p.frame().origin().z)))
        .map(scx_brep::Face::id)
        .collect();
    shell(b, &caps, Length::from_mm(-t), Join::Extend, cx).map(|made| made.body)
}

/// The square's loft shelled `t` thick inward, both caps `open` or none, is a solid with no
/// Full-check finding and has the volume `by_hand`.
///
/// `by_hand` is worked out from the two sections alone, with nothing of scx's. A wall is
/// `S(u, v) = (1 - v) (10, 10 u, 0) + v (c(u), 20)` with `c` the quarter circle as the rational
/// quadratic, run on past `u = 1` along its end tangent, and its offset is `S - t n`. The
/// cavity's section at a height is eight times the half wall from `u = 0` to where the offset
/// crosses the plane `x = y`, its area by the shoelace rule (400 and 800 chords, Richardson),
/// integrated over the height by Gauss's rule (40 pieces of 5 points): from 0 to 20 with both
/// caps open, from `t` to `20 - t` with none. The shell is the loft, 4385.090640, less that.
fn shelled(t: f64, open: bool, by_hand: f64) {
    let b = square_to_circle();
    assert!((vol(&b) - 4_385.090_640).abs() < 1e-5, "loft {}", vol(&b));
    solid(&b, t, open, by_hand);
}

/// `b` shelled is a solid with no Full-check finding and has the volume `by_hand`.
fn solid(b: &Brep, t: f64, open: bool, by_hand: f64) {
    solid_at(b, t, |_| open, by_hand);
}

/// [`solid`], open at the caps whose height `open` picks.
fn solid_at(b: &Brep, t: f64, open: impl Fn(f64) -> bool, by_hand: f64) {
    let made = with_cx(|cx| shell_at(b, t, open, cx)).unwrap_or_else(|e| panic!("t {t}: {e:?}"));
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty(), "t {t}: {:?}", found.list);
    let v = vol(&made);
    assert!((v - by_hand).abs() < 1e-3, "t {t}: {v} by hand {by_hand}");
}

#[test]
fn open_at_both_ends_1_thick() {
    shelled(1.0, true, 1_067.000_871);
}

#[test]
fn open_at_both_ends_2_thick() {
    shelled(2.0, true, 1_978.858_330);
}

#[test]
fn closed_1_thick() {
    shelled(1.0, false, 1_431.798_002);
}

#[test]
fn closed_2_thick() {
    shelled(2.0, false, 2_513.876_128);
}

/// The longer run-ons of two of the creases stop short once more as their stations close up: the
/// shell was refused where the end was brought in once only.
///
/// Between the height where two walls touch and the open end they are met past their own ends, and
/// there scx goes on round the arc, not along its end tangent: by hand so, 2222.311905 in place of
/// 2222.310501. The thicker the wall, the more that is.
#[test]
fn open_at_both_ends_2_3_thick() {
    shelled(2.3, true, 2_222.311_905);
}

/// The loft standing askew, closed: at 2.3 the first long steps past two creases' ends landed on
/// another meet of the walls, which one by the rounding, so that the shell built where it stands
/// on XY and was refused when turned.
#[test]
fn closed_wherever_it_stands() {
    let turned = |a: f64, c: f64| {
        let (sa, ca) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        let (sc, cc) = (scx_num::fmath::sin(c), scx_num::fmath::cos(c));
        let q = |v: Vec3| {
            let v = Vec3::new(v.x * ca - v.y * sa, v.x * sa + v.y * ca, v.z);
            Vec3::new(v.x, v.y * cc - v.z * sc, v.y * sc + v.z * cc)
        };
        let to = Point3::new(3.7, -11.3, 5.9);
        scx_num::math::Affine::from_axes(q(Vec3::X), q(Vec3::Y), q(Vec3::Z), to)
    };
    for (t, a, by_hand) in [
        (2.3, 0.0, 2_777.747_739),
        (2.3, std::f64::consts::PI, 2_777.747_739),
        (2.25, std::f64::consts::FRAC_PI_6, 2_735.588_456),
    ] {
        let doc = Document::default();
        let mut b = square_to_circle().edit();
        b.transform(&turned(a, 0.6 * a), &doc).unwrap();
        solid(&b.finish(&doc).unwrap().0, t, false, by_hand);
    }
}

/// The first fit on both walls reads 5.25e-6 off them, just over the tolerance, and closer
/// stations bring it down.
#[test]
fn closed_2_5_thick() {
    shelled(2.5, false, 2_939.310_311);
}

/// The square lofted only 8 up, closed: with walls this thick for the height, the moved creases
/// come to a moved cap before the middle of the old ones.
#[test]
fn closed_on_a_low_loft() {
    let b = polygon_to_circle(4, 200.0_f64.sqrt(), 8.0);
    solid(&b, 2.5, false, 1_524.058_062);
    solid(&b, 3.0, false, 1_639.088_004);
}

/// A hexagon with corners 12 from the axis, its volume worked out as the square's.
#[test]
fn a_hexagon_3_thick() {
    solid(&polygon_to_circle(6, 12.0, 20.0), 3.0, true, 2_564.333_421);
}

/// Where a crease's run-on doesn't come to a cap on both walls, no corner stands there, and the
/// shell is refused at the crease, not after the walls are fitted: on the loft 8 high the run
/// stops .22 under the circle's plane (a defect without the test for it).
#[test]
fn a_run_that_misses_a_cap_is_refused_at_the_crease() {
    let b = polygon_to_circle(4, 200.0_f64.sqrt(), 8.0);
    let refused = with_cx(|cx| shell_of(&b, 2.0, true, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            OffsetError::Unsupported(OffsetUnsupported::Join {
                edge: Some(_),
                why: JoinWhy::Crease,
            })
        ),
        "{refused:?}"
    );
}

/// The square of 16 lofted 8 up to the circle of radius 10 (#2713, second shape). By hand as in
/// [`shelled`], the curves integrated by Gauss's rule.
fn low_loft(rules: LoftRules) -> Brep {
    polygon_to(10.0, 4, 128.0_f64.sqrt(), 8.0, rules)
}

/// Refused from a wall of 1.2 up with both ends open or the square's alone, and from 2.2 up with
/// the circle's: three of the four walls were not continued at all.
#[test]
fn a_low_loft_open_at_both_ends_or_either() {
    let b = low_loft(LoftRules::for_new_loft());
    for (t, by_hand) in [
        (1.2, [567.043_206, 853.462_288, 793.779_086]),
        (2.0, [901.367_129, 1_289.109_597, 1_202.568_055]),
        (2.4, [1_055.405_339, 1_470.803_817, 1_375.096_699]),
    ] {
        let [both, square, circle] = by_hand;
        solid_at(&b, t, |_| true, both);
        solid_at(&b, t, |z| z < 4.0, square);
        solid_at(&b, t, |z| z > 4.0, circle);
    }
}

/// The same made by a saved loft's rules.
#[test]
fn a_saved_low_loft_open_at_both_ends() {
    solid(&low_loft(LoftRules::as_saved()), 2.0, true, 901.367_129);
}

/// On exact spline copies of all its faces, the caps with them.
#[test]
fn a_spline_copy_of_a_low_loft() {
    use scx_num::cert::Proofs;
    let body = low_loft(LoftRules::for_new_loft());
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = body.edit();
    for f in body.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    }
    for f in body.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    let copy = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let caps: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    for (open, by_hand) in [(&caps[..], 901.367_129), (&[], 1_590.310_523)] {
        let made = with_cx(|cx| shell(&copy, open, Length::from_mm(-2.0), Join::Extend, cx))
            .unwrap()
            .body;
        let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(found.list.is_empty(), "{:?}", found.list);
        assert!((vol(&made) - by_hand).abs() < 1e-3, "{}", vol(&made));
    }
}

/// Outward, open at the square's end alone: refused before. Here the walls are met where they run
/// on past their corners, which scx does along the straight lines of the net's own weighted rows;
/// the volume by hand is of walls continued so.
#[test]
fn a_low_loft_2_thick_outward() {
    let b = low_loft(LoftRules::for_new_loft());
    solid_at(&b, -2.0, |z| z < 4.0, 2_047.743_987);
}

/// Walls too thick for the first loft until its run-ons had their length (#3889). Open at both
/// ends by hand with the arc gone on with, as at 2.3; along its tangent it is 2525.361220.
#[test]
fn thicker_walls_of_the_square_of_20() {
    shelled(2.7, true, 2_525.367_146);
    shelled(2.9, false, 3_229.735_928);
}

/// A hexagon on the circle through its corners: its creases stand upright and end on the circle's
/// plane, where an open cap asks for nothing past them. By hand as in [`low_loft`].
#[test]
fn a_hexagon_on_the_circle_of_its_corners() {
    let b = polygon_to(10.0, 6, 10.0, 8.0, LoftRules::for_new_loft());
    solid(&b, 1.2, true, 552.040_667);
    solid_at(&b, 2.0, |z| z > 4.0, 1_196.328_831);
}

/// The rectangle of `w` by `d` lofted `h` up to the circle of radius `r`, by a new loft's rules.
fn rectangle_to_circle((w, d): (f64, f64), r: f64, h: f64) -> Brep {
    let (x, y) = (w / 2.0, d / 2.0);
    let c = [(-x, -y), (x, -y), (x, y), (-x, y)].map(|(x, y)| Point2::new(x, y));
    let mut next = c;
    next.rotate_left(1);
    let sides = c
        .iter()
        .zip(&next)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
    let sections = [
        Section::new(level(0.0), sides).with_joins(vec![false; 4]),
        Section::new(level(h), vec![circle]).with_joins(vec![false]),
    ];
    with_cx(|cx| loft(&sections, &Loft::new(LoftRules::for_new_loft()), cx))
        .unwrap()
        .body
}

/// 24 x 20 lofted 20 up to the circle of radius 6. Past the height where two walls touch, their
/// offsets part for good: the crease runs on only as far as the circle's plane needs. The volumes
/// are scx's own (the walls of a rectangle have no mirror plane at their corners to work one out
/// by); within .21 of solidcore's, which pairs the outlines in its own way.
#[test]
fn a_rectangle_2_7_thick() {
    let b = rectangle_to_circle((24.0, 20.0), 6.0, 20.0);
    solid(&b, 2.7, true, 2_924.216_290);
    solid_at(&b, 2.7, |z| z < 10.0, 3_033.995_824);
}

/// Inner walls whose nets turn over past the circle's end, the first in a fold, the second at a
/// knot: each is cut back to what its face reads, and nothing of it is left in the body. The first
/// volume is by hand with the arc gone on with, the second scx's own. solidcore refuses both.
#[test]
fn walls_that_turn_over_past_the_circle() {
    let square = rectangle_to_circle((16.0, 16.0), 6.0, 8.0);
    solid(&square, 2.7, true, 914.284_483);
    let wide = rectangle_to_circle((30.0, 20.0), 5.0, 20.0);
    solid(&wide, 2.5, true, 2_966.922_997);
}
