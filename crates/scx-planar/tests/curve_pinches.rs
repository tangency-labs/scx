// Written for solidcorex. Apache-2.0.
//! Loops that touch at one point (PF1656): `region_of_curves` keeps them apart as loops of a
//! region with a pinch (`Region::with_pinches`) where the pin joins them into one loop
//! (`p2::join_touching_loops`, WR-405).
//!
//! The pin's own cases (`solidcore-ops/tests/sweep.rs`, #24569 and #9216) are extrusions,
//! ported in `scx-make`'s `profile_pinches`. Truths: areas in closed form, the pinch counts,
//! and each refusal by name.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    CurveRegions, CurveRegionsError, PlanarError, Region, RegionBooleanError, RegionOp, Segment,
    boolean, region_of_curves,
};

/// A piece as given, with its closed-form share of Green's area.
#[derive(Clone)]
struct Drawn {
    piece: (Curve, Extent1d),
    green: f64,
}

fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn line(a: [f64; 3], b: [f64; 3]) -> Drawn {
    Drawn {
        piece: (
            Curve::Line(Line::through(pt(a), pt(b)).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        green: 0.5 * (a[0] * b[1] - a[1] * b[0]),
    }
}

/// The pin's `arc_about`: the arc of `radius` about `center` in the plane z = 0, turning
/// counter-clockwise about `(0, 0, turn)` from angle `start` to `end`, angle 0 along x.
fn arc_about(center: [f64; 2], turn: f64, radius: f64, start: f64, end: f64) -> Drawn {
    let frame = Frame::new(
        Point3::new(center[0], center[1], 0.0),
        Vec3::new(0.0, 0.0, turn),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at = |t: f64| {
        [
            center[0] + radius * fmath::cos(t),
            center[1] + radius * turn * fmath::sin(t),
        ]
    };
    let (p, q) = (at(start), at(end));
    // half the integral of x dy - y dx: the chord's share about the origin plus the sector
    let chord = [q[0] - p[0], q[1] - p[1]];
    let green = 0.5
        * (center[0] * chord[1] - center[1] * chord[0] + radius * radius * turn * (end - start));
    Drawn {
        piece: (
            Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()),
            Extent1d::new(start, end).unwrap(),
        ),
        green,
    }
}

fn res() -> Resolution {
    Resolution::DEFAULT
}

fn found(drawn: &[Drawn]) -> Result<CurveRegions, CurveRegionsError> {
    let pieces: Vec<_> = drawn.iter().map(|d| d.piece.clone()).collect();
    region_of_curves(&pieces, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The area the drawn profile bounds, its holes running clockwise (the pin's
/// `area_bounded`).
fn green(drawn: &[Drawn]) -> f64 {
    drawn.iter().map(|d| d.green).sum()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn seg_line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn poly(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| seg_line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// A triangle hole whose corner touches the square's side at the side's vertex: `new`
/// refuses the touch, `with_pinches` builds it with the one pinch and the area less the
/// hole; `unpinched` refuses it by name.
#[test]
fn a_hole_touching_at_a_vertex_is_a_pinch_only_when_asked() {
    let outer = poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let hole = poly(&[[10.0, 5.0], [6.0, 3.0], [6.0, 7.0]]);
    let e = Region::new(outer.clone(), vec![hole.clone()], res()).unwrap_err();
    assert!(matches!(e, PlanarError::Touching { .. }), "{e:?}");
    let r = Region::with_pinches(outer.clone(), vec![hole], res()).unwrap();
    assert_eq!(r.pinches(), &[Point2::new(10.0, 5.0)]);
    assert!(rel(r.area(), 100.0 - 8.0) < 1e-12, "{}", r.area());
    assert_eq!(
        r.unpinched().unwrap_err(),
        PlanarError::Pinched {
            at: Point2::new(10.0, 5.0)
        }
    );
    // with no pinch, with_pinches is new
    let plain = poly(&[[2.0, 2.0], [4.0, 2.0], [3.0, 4.0]]);
    assert_eq!(
        Region::with_pinches(outer.clone(), vec![plain.clone()], res()).unwrap(),
        Region::new(outer, vec![plain], res()).unwrap()
    );
}

/// Two triangle holes whose corners touch the square's left side, on x = 0: the pinches are in the
/// order of `y` and the region is equal to the one with every zero +0, whichever of them are -0.
#[test]
fn the_order_of_pinches_does_not_turn_on_the_signs_of_zeros() {
    let at = |signs: u32| {
        let z = |k: u32| if (signs >> k) & 1 == 1 { -0.0 } else { 0.0 };
        let outer = poly(&[
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 4.0],
            [0.0, 4.0],
            [z(0), 3.0],
            [z(1), 1.0],
        ]);
        let low = poly(&[[z(2), 1.0], [1.0, 0.75], [1.0, 1.25]]);
        let high = poly(&[[z(3), 3.0], [1.0, 2.75], [1.0, 3.25]]);
        Region::with_pinches(outer, vec![high, low], res()).unwrap()
    };
    let plain = at(0);
    let (low, high) = (Point2::new(0.0, 1.0), Point2::new(0.0, 3.0));
    assert_eq!(plain.pinches(), &[low, high]);
    for signs in 1..16 {
        let r = at(signs);
        assert_eq!(r.pinches(), &[low, high], "{signs:04b}");
        assert_eq!(r, plain, "{signs:04b}");
        let e = r.unpinched().unwrap_err();
        assert_eq!(e, PlanarError::Pinched { at: low }, "{signs:04b}");
    }
}

/// Two holes meeting at a vertex: a bow tie of two triangles inside a square builds with the
/// pinch; a triangle with a ray into the other's wedge is refused as crossing.
#[test]
fn holes_meeting_at_a_vertex_are_a_pinch_unless_they_cross_there() {
    let outer = poly(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let left = poly(&[[5.0, 5.0], [2.0, 3.0], [2.0, 7.0]]);
    let right = poly(&[[5.0, 5.0], [8.0, 7.0], [8.0, 3.0]]);
    let r = Region::with_pinches(outer.clone(), vec![left.clone(), right], res()).unwrap();
    assert_eq!(r.pinches().len(), 1);
    assert!(rel(r.area(), 100.0 - 12.0) < 1e-12, "{}", r.area());
    // a hole with one ray into the left triangle's wedge and one out of it
    let across = poly(&[[5.0, 5.0], [1.0, 5.0], [5.0, 9.0]]);
    let e = Region::with_pinches(outer, vec![left, across], res()).unwrap_err();
    assert!(matches!(e, PlanarError::Crossing { .. }), "{e:?}");
}

/// A circle tangent to a side at the side's vertex (its seam there) is a pinch; the same
/// circle with its seam elsewhere touches the side with no shared vertex, and is refused
/// as a touch, as the pin keeps it (it joins loops only at shared starts).
#[test]
fn a_circle_touching_a_side_is_a_pinch_only_at_its_seam() {
    let square_split = |y: f64| {
        poly(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, y],
            [10.0, 10.0],
            [0.0, 10.0],
        ])
    };
    let mut p: Vec<Drawn> = square_split(5.0)
        .iter()
        .map(|s| {
            let (a, b) = (s.start(), s.end());
            line([a.x, a.y, 0.0], [b.x, b.y, 0.0])
        })
        .collect();
    p.push(arc_about([7.0, 5.0], -1.0, 3.0, 0.0, TAU));
    let c = found(&p).unwrap();
    assert_eq!(c.regions.len(), 1);
    assert_eq!(c.regions[0].region.pinches().len(), 1);
    // the area in closed form, and by Green's theorem over the pieces as drawn
    assert!(rel(c.regions[0].region.area(), 100.0 - 9.0 * PI) < 1e-12);
    assert!(rel(green(&p), 100.0 - 9.0 * PI) < 1e-12);
    // the seam a quarter turn away
    p.pop();
    p.push(arc_about([7.0, 5.0], -1.0, 3.0, FRAC_PI_2, FRAC_PI_2 + TAU));
    let e = found(&p).unwrap_err();
    assert!(matches!(e, CurveRegionsError::Touching { .. }), "{e:?}");
}

/// The Boolean arranges an operand with a pinch (the pin's `planar_regions_boolean`, whose
/// operand is the loop `p2::join_touching_loops` makes): a triangular hole touching the
/// square's side at a vertex, united with a square inside, keeps its pinch. Truth: the
/// areas in closed form.
#[test]
fn the_boolean_keeps_a_pinched_operands_pinch() {
    let outer = poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let hole = poly(&[[10.0, 5.0], [6.0, 3.0], [6.0, 7.0]]);
    let pinched = Region::with_pinches(outer, vec![hole], res()).unwrap();
    let other = Region::new(
        poly(&[[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]]),
        vec![],
        res(),
    )
    .unwrap();
    let out = op(&pinched, &other, RegionOp::Union).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].region.pinches(), &[Point2::new(10.0, 5.0)]);
    assert!(rel(out[0].region.area(), 92.0) < 1e-14);
    // A square meeting the frame at its corner: two regions meeting there (traced apart,
    // no loop passes the corner twice), the frame's pinch kept.
    let corner = Region::new(
        poly(&[[10.0, 10.0], [12.0, 10.0], [12.0, 12.0], [10.0, 12.0]]),
        vec![],
        res(),
    )
    .unwrap();
    let out = op(&pinched, &corner, RegionOp::Union).unwrap();
    let got: Vec<(f64, usize)> = out
        .iter()
        .map(|p| (p.region.area(), p.region.pinches().len()))
        .collect();
    assert_eq!(got, [(92.0, 1), (4.0, 0)]);
}

fn op(
    a: &Region,
    b: &Region,
    op: RegionOp,
) -> Result<Vec<scx_planar::RegionPiece>, RegionBooleanError> {
    boolean(
        &[a],
        &[b],
        op,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The 4 x 3 frame less the unit disc about (2, 1), which touches its side at (2, 0): the
/// pin probe's operand (a hole seamed at the touch, the side cut there).
fn frame_less_touching_disc() -> Region {
    let outer = poly(&[[0.0, 0.0], [2.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]);
    let down = scx_num::vector2d::UnitVec2::Y.perp().perp();
    let hole = vec![Segment::circle_from(
        Point2::new(2.0, 1.0),
        1.0,
        down,
        Sense::Reversed,
    )];
    let r = Region::with_pinches(outer, vec![hole], res()).unwrap();
    assert_eq!(r.pinches(), &[Point2::new(2.0, 0.0)]);
    r
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    Region::new(
        poly(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
        vec![],
        res(),
    )
    .unwrap()
}

/// Each op's regions' areas, least first, and their pinch counts.
fn answer(a: &Region, b: &Region, o: RegionOp) -> (Vec<f64>, Vec<usize>) {
    let mut out: Vec<(f64, usize)> = op(a, b, o)
        .unwrap()
        .iter()
        .map(|p| (p.region.area(), p.region.pinches().len()))
        .collect();
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    out.into_iter().unzip()
}

fn close(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{got:?} {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(rel(*g, *w) < 1e-12, "{got:?} {want:?}");
    }
}

/// The pin's answers (`planar_regions_boolean` at 1e-6, recorded by probe at the pin) for the
/// frame with a disc hole touching its side, against a rectangle across the touch, one away
/// from it, and a disc inside the hole. Truths in closed form: the frame less the disc is
/// 12 - pi; the disc's part below y = 0.5 is a segment of pi/3 - sqrt(3)/4.
#[test]
fn the_boolean_of_a_frame_with_a_touching_hole_is_the_pins() {
    let f = frame_less_touching_disc();
    let holed = 12.0 - PI;
    let seg = PI / 3.0 - 3.0_f64.sqrt() / 4.0;
    // across the touch: rect (1, -1)-(3, 0.5)
    let across = rect(1.0, -1.0, 3.0, 0.5);
    let (u, pu) = answer(&f, &across, RegionOp::Union);
    close(&u, &[14.0 - (PI - seg)]); // pin 11.472592195715
    assert_eq!(pu, [0]);
    close(
        &answer(&f, &across, RegionOp::Subtract).0,
        &[holed - (1.0 - seg)],
    ); // pin 8.472592195715
    // the two pieces either side of the touch, apart regions meeting at it (pin: 2 x 0.192907575348)
    let (i, pi_) = answer(&f, &across, RegionOp::Intersect);
    close(&i, &[(1.0 - seg) / 2.0, (1.0 - seg) / 2.0]);
    assert_eq!(pi_, [0, 0]);
    // away from the touch: rect (3.5, 2)-(5, 4); the pinch is kept
    let away = rect(3.5, 2.0, 5.0, 4.0);
    let (u, pu) = answer(&f, &away, RegionOp::Union);
    close(&u, &[holed + 2.5]); // pin 11.358407346410
    assert_eq!(pu, [1]);
    let (s, ps) = answer(&f, &away, RegionOp::Subtract);
    close(&s, &[holed - 0.5]); // pin 8.358407346410
    assert_eq!(ps, [1]);
    close(&answer(&f, &away, RegionOp::Intersect).0, &[0.5]);
    // a disc of radius 0.5 inside the hole
    let disc = Region::new(
        vec![Segment::circle_from(
            Point2::new(2.0, 1.0),
            0.5,
            scx_num::vector2d::UnitVec2::X,
            Sense::Forward,
        )],
        vec![],
        res(),
    )
    .unwrap();
    let (u, pu) = answer(&f, &disc, RegionOp::Union);
    close(&u, &[PI / 4.0, holed]); // pin 0.785398, 8.858407
    assert_eq!(pu, [0, 1]);
    close(&answer(&f, &disc, RegionOp::Subtract).0, &[holed]);
    assert!(answer(&f, &disc, RegionOp::Intersect).0.is_empty());
}

fn p2(a: [f64; 2]) -> Point2 {
    Point2::new(a[0], a[1])
}

fn seg_cubic(p: [[f64; 2]; 4]) -> Segment {
    Segment::Cubic {
        start: p2(p[0]),
        c1: p2(p[1]),
        c2: p2(p[2]),
        end: p2(p[3]),
    }
}

/// The area a cubic's chord cuts off on its left, `1/2 \int (x dy - y dx)` less the chord's
/// share, by three-point Gauss-Legendre (exact: the integrand has degree 5).
fn cubic_green(p: [[f64; 2]; 4]) -> f64 {
    let at = |t: f64| {
        let u = 1.0 - t;
        let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let d = [
            -3.0 * u * u,
            3.0 * u * u - 6.0 * u * t,
            6.0 * u * t - 3.0 * t * t,
            3.0 * t * t,
        ];
        let f = |w: [f64; 4], i: usize| (0..4).map(|j| w[j] * p[j][i]).sum::<f64>();
        f(b, 0) * f(d, 1) - f(b, 1) * f(d, 0)
    };
    let r = 0.6f64.sqrt();
    [(-r, 5.0 / 9.0), (0.0, 8.0 / 9.0), (r, 5.0 / 9.0)]
        .iter()
        .map(|&(x, w)| 0.25 * w * at(0.5 * (x + 1.0)))
        .sum()
}

/// The ellipse arc about `(6.5, 5)`, semi-axes 1.5 along x and 1 along y, from `a` to `b`.
fn half_ellipse(a: [f64; 2], b: [f64; 2], sense: Sense) -> Segment {
    Segment::Ellipse {
        centre: p2([6.5, 5.0]),
        major: scx_num::vector2d::Vec2::new(1.5, 0.0),
        ratio: 1.0 / 1.5,
        start: p2(a),
        end: p2(b),
        sense,
    }
}

/// Two holes meeting at a vertex whose rays are cubics and ellipse arcs (the pin's
/// `join_touching_loops` joins them whatever their curves, WR-405): a leaf of two cubics
/// leaving the pinch along `(-1, ±2)` and an ellipse leaving it upright, each wedge clear of
/// the other, the rays read by bisection past the joint's reach. Built with the pinch, its
/// area the square
/// less the leaf (Green's theorem over the cubics, exact) and the ellipse `1.5 pi`. An
/// ellipse round the leaf's rays that the leaf crosses further out is refused.
#[test]
fn holes_of_cubics_and_ellipse_arcs_meeting_at_a_vertex_are_a_pinch() {
    let outer = poly(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let upper = [[5.0, 5.0], [4.0, 7.0], [2.0, 7.0], [2.0, 5.0]];
    let lower = [[2.0, 5.0], [2.0, 3.0], [4.0, 3.0], [5.0, 5.0]];
    let leaf = vec![seg_cubic(upper), seg_cubic(lower)];
    let ellipse = vec![
        half_ellipse([5.0, 5.0], [8.0, 5.0], Sense::Reversed),
        half_ellipse([8.0, 5.0], [5.0, 5.0], Sense::Reversed),
    ];
    let r = Region::with_pinches(outer.clone(), vec![leaf.clone(), ellipse], res()).unwrap();
    assert_eq!(r.pinches(), &[Point2::new(5.0, 5.0)]);
    // the leaf runs counter-clockwise, its chords' shares cancelling round the loop
    let leaf_area = cubic_green(upper) + cubic_green(lower);
    // each half: the integral of 6 t (1 - t) times 3 ((1 - t)^2 + 4 t (1 - t)), 33 / 10
    assert!(rel(leaf_area, 33.0 / 5.0) < 1e-14, "{leaf_area}");
    let want = 100.0 - leaf_area - 1.5 * PI;
    assert!(rel(r.area(), want) < 1e-12, "{} {want}", r.area());
    // an ellipse (semi-axes 0.75 along x, 1.5 along y) leaving the pinch upright to the
    // left: its wedge holds the leaf's rays, and the leaf, reaching x = 2, crosses it
    let left = |a: [f64; 2], b: [f64; 2], sense| Segment::Ellipse {
        centre: p2([4.25, 5.0]),
        major: scx_num::vector2d::Vec2::new(0.75, 0.0),
        ratio: 2.0,
        start: p2(a),
        end: p2(b),
        sense,
    };
    let across = vec![
        left([5.0, 5.0], [3.5, 5.0], Sense::Forward),
        left([3.5, 5.0], [5.0, 5.0], Sense::Forward),
    ];
    let e = Region::with_pinches(outer, vec![leaf, across], res()).unwrap_err();
    assert!(
        matches!(
            e,
            PlanarError::Touching { .. } | PlanarError::Crossing { .. }
        ),
        "{e:?}"
    );
}

/// A chorded operand with a pinch (`boolean_chorded`): the square with a hole touching its
/// side at (10, 5), the hole's far side a cubic bulging out to x = 4.5. The cubic is put
/// back exact and the pinch kept. Truth: the hole is the triangle (8) and the cubic's
/// bulge in closed form; the answers are the operand's area plus or less a square's.
#[test]
fn the_chorded_boolean_keeps_a_pinched_operands_pinch() {
    let outer = poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let bulge = [[6.0, 3.0], [4.0, 4.0], [4.0, 6.0], [6.0, 7.0]];
    let hole = vec![
        seg_line([10.0, 5.0], [6.0, 3.0]),
        seg_cubic(bulge),
        seg_line([6.0, 7.0], [10.0, 5.0]),
    ];
    let pinched = Region::with_pinches(outer, vec![hole], res()).unwrap();
    // The bulge past the chord x = 6: x = 6 - 6 t (1 - t), so it is
    // 18 \int t (1 - t) ((1 - t)^2 + 4 t (1 - t) + t^2) dt = 18 (1/20 + 2/15 + 1/20) = 21/5.
    let own = 100.0 - 8.0 - 21.0 / 5.0;
    assert!(rel(pinched.area(), own) < 1e-12, "{}", pinched.area());
    for (o, b, want) in [
        (RegionOp::Union, rect(1.0, 1.0, 3.0, 3.0), own),
        (RegionOp::Subtract, rect(8.0, 8.0, 12.0, 12.0), own - 4.0),
    ] {
        let out = scx_planar::boolean_chorded(
            &[&pinched],
            &[&b],
            o,
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(out.len(), 1);
        let r = &out[0].region;
        assert_eq!(r.pinches(), &[Point2::new(10.0, 5.0)]);
        assert!(rel(r.area(), want) < 1e-12, "{o:?} {}", r.area());
        assert!(
            r.holes()[0]
                .segments()
                .iter()
                .any(|s| matches!(s, Segment::Cubic { .. }))
        );
        assert_eq!(out[0].basis, Some(scx_planar::CHORDED));
    }
}
