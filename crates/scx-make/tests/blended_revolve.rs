// Written for solidcorex. Apache-2.0.
//! The blended revolve against closed forms: the pin's `sweep::blended_revolve` tests
//! (303f928276), the profiles given in the half-plane (x the radius, y the height, the axis
//! the frame's y axis).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_make::{BlendedFault, MakeError, Refusal, blended_revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn frame() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The closed polygon through `points`, `(r, h)` each.
fn polygon(points: &[(f64, f64)]) -> Region {
    let n = points.len();
    let p = |i: usize| Point2::new(points[i % n].0, points[i % n].1);
    let segs = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn made(from: &Region, to: &Region, angle: f64) -> Result<Brep, MakeError> {
    let doc = Document::default();
    blended_revolve(from, to, &frame(), angle, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

/// Sound by the contract, and the check finds nothing. Where a wall meets the axis (a pole of
/// a B-spline wall, or two walls along the axis) the check may leave a pair undecided at its
/// precision; those are allowed here, findings are not.
fn sound(b: &Brep) {
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Pin `the_same_profile_at_both_ends_is_the_revolve`: a right triangle with a leg on the
/// axis (legs `l` out and `h` up) at both ends is the plain revolve, Pappus's
/// `angle l^2 h / 6`, at a quarter and at 150 degrees (two spans).
#[test]
fn the_same_profile_at_both_ends_is_the_revolve() {
    let (l, h) = (5.0, 3.0);
    let profile = polygon(&[(0.0, 0.0), (l, 0.0), (0.0, h)]);
    for angle in [0.5 * PI, 150.0_f64.to_radians()] {
        let b = made(&profile, &profile, angle).unwrap();
        sound(&b);
        let (got, want) = (volume(&b), angle * l * l * h / 6.0);
        assert!((got - want).abs() < 1e-8 * want, "{angle}: {got} {want}");
    }
}

/// Pin `a_height_that_blends_keeps_the_mean_height_s_volume`: a rectangle off the axis, `r`
/// from 2 to 6, whose height grows from 1 to 4 round a quarter turn: the inner and outer
/// walls are exact cylinders, and the top's height less the mean is odd about the middle
/// of the turn, so the volume is the mean height's, `angle (6^2 - 2^2) / 2 * 2.5`.
#[test]
fn a_height_that_blends_keeps_the_mean_height_s_volume() {
    let angle = FRAC_PI_2;
    let from = polygon(&[(2.0, 0.0), (6.0, 0.0), (6.0, 1.0), (2.0, 1.0)]);
    let to = polygon(&[(2.0, 0.0), (6.0, 0.0), (6.0, 4.0), (2.0, 4.0)]);
    let b = made(&from, &to, angle).unwrap();
    sound(&b);
    let (got, want) = (volume(&b), angle * (36.0 - 4.0) / 2.0 * 2.5);
    assert!((got - want).abs() < 1e-8 * want, "{got} {want}");
}

/// Pin `a_section_that_grows_lies_between_its_two_revolves`: a triangle on the axis growing
/// from legs 5 to legs 8 round a quarter turn (its leg on the axis grows too, so the stitch
/// cuts the end cap's axis edge where the hypotenuse's turn starts): a closed solid between
/// the two triangles' revolves, the same as its mirror turned from the larger to the smaller.
#[test]
fn a_section_that_grows_lies_between_its_two_revolves() {
    let angle = FRAC_PI_2;
    let small = polygon(&[(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)]);
    let large = polygon(&[(0.0, 0.0), (8.0, 0.0), (0.0, 8.0)]);
    let b = made(&small, &large, angle).unwrap();
    sound(&b);
    let got = volume(&b);
    let (low, high) = (angle * 125.0 / 6.0, angle * 512.0 / 6.0);
    assert!(got > low && got < high, "{low} {got} {high}");
    let back = made(&large, &small, angle).unwrap();
    let mirror = volume(&back);
    assert!((got - mirror).abs() < 1e-8 * got, "{got} {mirror}");
}

/// The triangle on the axis growing from legs 5 to legs 8 round one, two and three quarter
/// turns: an angle a few roundings to either side of them gives the same body, not one with an
/// arc more. Over one quarter turn the hypotenuse's foot is the rational quadratic of the
/// control points `(5, 0)`, `(6.5, 6.5)`, `(0, 8)` with the middle weight `cos 45`, its height
/// the one of 5, 6.5, 8 (the module's definition), and the body the cone from the axis over
/// that sweep, `1/6` of the integral of `height (x dy - y dx)`.
#[test]
fn a_rounding_past_a_quarter_turn_adds_no_arc() {
    let small = polygon(&[(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)]);
    let large = polygon(&[(0.0, 0.0), (8.0, 0.0), (0.0, 8.0)]);
    let at = |t: f64| -> [f64; 3] {
        let b = [
            (1.0 - t) * (1.0 - t),
            2.0 * t * (1.0 - t) * FRAC_1_SQRT_2,
            t * t,
        ];
        let w = b[0] + b[1] + b[2];
        [
            (5.0 * b[0] + 6.5 * b[1]) / w,
            (6.5 * b[1] + 8.0 * b[2]) / w,
            (5.0 * b[0] + 6.5 * b[1] + 8.0 * b[2]) / w,
        ]
    };
    let n = 200_000;
    let one: f64 = (0..n)
        .map(|i| {
            let [p, q] = [0.0, 1.0].map(|k| at((f64::from(i) + k) / f64::from(n)));
            (p[0] * q[1] - p[1] * q[0]) * 0.5 * (p[2] + q[2]) / 6.0
        })
        .sum();
    for quarters in [1.0, 2.0, 3.0] {
        let whole = quarters * FRAC_PI_2;
        let want = volume(&made(&small, &large, whole).unwrap());
        if quarters == 1.0 {
            assert!((want - one).abs() < 1e-8 * one, "{want} {one}");
        }
        let past = whole.next_up().next_up().next_up();
        for angle in [whole.next_down(), whole.next_up(), past, whole + 1e-12] {
            let b = made(&small, &large, angle).unwrap();
            sound(&b);
            let got = volume(&b);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "{quarters}, {:e} off: {got} {want}",
                angle - whole
            );
        }
    }
}

/// A quarter disc of radius 4 about `(2, 0)`: a line out along the bottom, the quarter
/// `arc` from `(6, 0)` to `(2, 4)` and a line back down to the start.
fn quarter_disc(arc: Segment) -> Region {
    let p = Point2::new;
    Region::new(
        vec![
            Segment::line(p(2.0, 0.0), p(6.0, 0.0)),
            arc,
            Segment::line(p(2.0, 4.0), p(2.0, 0.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

/// Pin `a_rational_curve_s_weights_scaled_alike_turn_the_same_body`, in scx's terms: the
/// quarter circle given as an arc at one end and as the conic of middle weight `cos 45` at
/// the other is one curve, so the body is the plain revolve, Pappus's
/// `angle 4 pi (2 + 16 / (3 pi))` (the disc's area and its centroid's distance from the axis).
#[test]
fn an_arc_and_its_conic_turn_the_plain_revolve() {
    let p = Point2::new;
    let angle = FRAC_PI_2;
    let arc = Segment::arc(p(2.0, 0.0), p(6.0, 0.0), p(2.0, 4.0), Sense::Forward);
    let conic = Segment::conic(p(6.0, 0.0), p(6.0, 4.0), p(2.0, 4.0), FRAC_1_SQRT_2).unwrap();
    let b = made(&quarter_disc(arc), &quarter_disc(conic), angle).unwrap();
    sound(&b);
    let (got, want) = (volume(&b), angle * 4.0 * PI * (2.0 + 16.0 / (3.0 * PI)));
    assert!((got - want).abs() < 1e-8 * want, "{got} {want}");
}

/// Pin `a_wall_whose_weights_change_round_the_turn_has_no_crease_at_its_spans_joint`: a
/// conic whose middle weight changes round the turn (1.1 to 2.5, both hyperbolas: scx holds
/// a conic below weight 1 as its ellipse's arc, whose form has other pieces), turned 150
/// degrees (two spans): every wall has one tangent plane either side of the spans' joint `v = 1/2`. Read
/// from points `h` either side of it, the normals agree to `1e-4`.
#[test]
fn a_wall_whose_weights_change_round_the_turn_has_no_crease_at_its_spans_joint() {
    let p = Point2::new;
    let angle = 150.0_f64.to_radians();
    let conic = |w| Segment::conic(p(6.0, 0.0), p(6.0, 4.0), p(2.0, 4.0), w).unwrap();
    let b = made(&quarter_disc(conic(1.1)), &quarter_disc(conic(2.5)), angle).unwrap();
    sound(&b);
    let h = 1e-6;
    let mut walls = 0;
    for face in b.faces() {
        let Surface::Nurbs(s) = face.surface() else {
            continue;
        };
        walls += 1;
        let at = |u: f64, v: f64| s.point([u, v], [Approach::Above; 2]).unwrap();
        let d = |a: [f64; 3], b: [f64; 3]| Vec3::new(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
        for i in 1..10_u32 {
            let u = f64::from(i) / 10.0;
            let across = d(at(u + h, 0.5), at(u - h, 0.5));
            let before = d(at(u, 0.5), at(u, 0.5 - h));
            let after = d(at(u, 0.5 + h), at(u, 0.5));
            let n0 = across.cross(before).normalized().unwrap().as_vec();
            let n1 = across.cross(after).normalized().unwrap().as_vec();
            assert!(
                n0.cross(n1).length() < 1e-4,
                "wall {walls}, u {u}: {n0:?} {n1:?}"
            );
        }
    }
    assert!(walls >= 3, "{walls} walls");
}

/// Pin `a_thin_ring_turns_about_an_axis_whose_point_lies_far_along_it`, its first half: a
/// ring from `r` 0.25 to 3 keeps its inner wall, Pappus's `angle (3^2 - 0.25^2) / 2`. (The
/// pin's second half, an axis point past its coordinate range, has no counterpart: the
/// profile is given in the half-plane, so nothing is read back from the axis point.)
#[test]
fn a_thin_ring_keeps_its_inner_wall() {
    let angle = FRAC_PI_2;
    let ring = polygon(&[(0.25, 0.0), (3.0, 0.0), (3.0, 1.0), (0.25, 1.0)]);
    let b = made(&ring, &ring, angle).unwrap();
    sound(&b);
    let (got, want) = (volume(&b), angle * (9.0 - 0.0625) / 2.0);
    assert!((got - want).abs() < 1e-8 * want, "{got} {want}");
}

/// Pin `profiles_that_do_not_pair_or_cross_the_axis_are_refused`, in scx's terms: regions of
/// different segment counts, a region across the axis, a pair of other knot layouts (a line
/// and an arc of more than a quarter turn) and a turn outside `(0, 2 pi)` are refused by name.
#[test]
fn profiles_that_do_not_pair_or_cross_the_axis_are_refused() {
    let p = Point2::new;
    let tri = polygon(&[(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)]);
    let quad = polygon(&[(1.0, 0.0), (5.0, 0.0), (5.0, 1.0), (1.0, 1.0)]);
    let across = polygon(&[(-1.0, 0.0), (5.0, 0.0), (0.0, 5.0)]);
    let half = Region::new(
        vec![
            Segment::arc(p(3.0, 0.0), p(5.0, 0.0), p(1.0, 0.0), Sense::Forward),
            Segment::line(p(1.0, 0.0), p(5.0, 0.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let dome = Region::new(
        vec![
            Segment::conic(p(5.0, 0.0), p(3.0, 4.0), p(1.0, 0.0), 1.5).unwrap(),
            Segment::line(p(1.0, 0.0), p(5.0, 0.0)),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    assert!(matches!(
        made(&tri, &quad, 1.0),
        Err(MakeError::Refused(Refusal::Blended(BlendedFault::Loops)))
    ));
    assert!(matches!(
        made(&across, &across, 1.0),
        Err(MakeError::Refused(Refusal::CrossesAxis { .. }))
    ));
    let mismatch = made(&half, &dome, 1.0).unwrap_err();
    assert!(
        matches!(
            mismatch,
            MakeError::Refused(Refusal::Blended(BlendedFault::Pair { .. }))
        ),
        "{mismatch:?}"
    );
    for angle in [0.0, -1.0, 2.0 * PI, f64::NAN] {
        assert!(matches!(
            made(&tri, &tri, angle),
            Err(MakeError::Refused(Refusal::Turn { .. }))
        ));
    }
}
