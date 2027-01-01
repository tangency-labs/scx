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

/// The regular polygon of `n` sides with corners `r` from the axis on XY, a side towards -y,
/// lofted to the circle of radius 5 on the plane `h` above, each segment a curve drawn on its own
/// ([`Section::with_joins`]).
fn polygon_to_circle(n: usize, r: f64, h: f64) -> Brep {
    let corner = |i: usize| {
        let turn = std::f64::consts::TAU * (i as f64 + 0.5) / n as f64;
        Point2::new(
            r * scx_num::fmath::sin(turn),
            -r * scx_num::fmath::cos(turn),
        )
    };
    let sides = (0..n).map(|i| Segment::line(corner(i), corner((i + 1) % n)));
    let circle = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
    let sections = [
        Section::new(level(0.0), sides.collect()).with_joins(vec![false; n]),
        Section::new(level(h), vec![circle]).with_joins(vec![false]),
    ];
    with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body
}

/// The square of 20 lofted 20 up.
fn square_to_circle() -> Brep {
    polygon_to_circle(4, 200.0_f64.sqrt(), 20.0)
}

/// `b` shelled `t` thick inward, both caps `open` or none.
fn shell_of(b: &Brep, t: f64, open: bool, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| open && matches!(f.surface(), Surface::Plane(_)))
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
    let made = with_cx(|cx| shell_of(b, t, open, cx)).unwrap_or_else(|e| panic!("t {t}: {e:?}"));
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
#[test]
fn open_at_both_ends_2_3_thick() {
    shelled(2.3, true, 2_222.310_501);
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
/// stops .22 under the circle's plane (a defect without the test for it), 2.5 in it leaves the
/// walls below it.
#[test]
fn a_run_that_misses_a_cap_is_refused_at_the_crease() {
    for (h, t) in [(8.0, 2.0), (20.0, 2.5)] {
        let b = polygon_to_circle(4, 200.0_f64.sqrt(), h);
        let refused = with_cx(|cx| shell_of(&b, t, true, cx)).unwrap_err();
        assert!(
            matches!(
                refused,
                OffsetError::Unsupported(OffsetUnsupported::Join {
                    edge: Some(_),
                    why: JoinWhy::Crease,
                })
            ),
            "{h} high, {t} in: {refused:?}"
        );
    }
}
