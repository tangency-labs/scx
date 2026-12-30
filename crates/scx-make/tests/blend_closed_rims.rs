// Written for solidcorex. Apache-2.0.
//! `blend_edges` between two closed rims (issue 911): the band that runs all the way round from
//! one tube's rim to another's, wherever each rim starts and whichever way it runs.
//!
//! Truths: a band between coaxial circles is a surface of revolution whose profile the ends fix,
//! so its area is a closed form (a cylinder, a cone, a flat ring) or the integral of that profile,
//! taken here. Where a rim starts is no part of the shape, so every other start and way round is
//! held to the same area, and the band to no turn about the axis.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::loft::{Leave, loft_sheet};
use scx_make::{
    BlendSide, Bound, EdgeBlend, EndOrder, PatchSide, SeamGap, SectionBlendDefinition,
    SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, Turn, blend_edges, cylinder, face,
    revolve,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, fit};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

/// Stations round each rim: every 5.625 degrees, the last the first again.
const STATIONS: usize = 65;

/// How far a tube's rim is started from the x axis, in degrees: none, a few that no station of
/// the other rim meets, a quarter and half a turn.
const TURNS: [f64; 6] = [0.0, 1.3, 37.0, 90.0, 180.0, 263.5];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// Where a tube stands: its axis' foot, its axis, and the direction its turn is counted from.
#[derive(Clone, Copy)]
struct Stand {
    at: Point3,
    axis: Vec3,
    zero: Vec3,
}

const UPRIGHT: Stand = Stand {
    at: Point3::ORIGIN,
    axis: Vec3::Z,
    zero: Vec3::X,
};

/// The open tube of `radius` from `z0` to `z1` along the axis of `stand`, its rims starting `turn`
/// degrees round; with `back`, drawn from its other end down the axis, so that its rims run the
/// other way round.
fn tube(stand: Stand, radius: f64, [z0, z1]: [f64; 2], turn: f64, back: bool) -> Brep {
    let (sin, cos) = fmath::sin_cos(turn.to_radians());
    let across = stand.axis.cross(stand.zero);
    let start = stand.zero * cos + across * sin;
    let (foot, axis) = if back {
        (z1, -stand.axis)
    } else {
        (z0, stand.axis)
    };
    let frame = Frame::new(stand.at + stand.axis * foot, axis, start).unwrap();
    let wall = Surface::Cylinder(Cylinder::new(frame, mm(radius), Sense::Forward).unwrap());
    let whole = Extent2d::from_bounds(0.0, 0.0, TAU * radius, z1 - z0).unwrap();
    let doc = Document::default();
    face(&wall, &Bound::Box(whole), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The one edge of `b` that lies whole in the plane through `at` square to `axis`.
fn rim(b: &Brep, at: Point3, axis: Vec3) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|k| {
                let t = interval.evaluate(f64::from(k) / 8.0);
                (curve.point(t) - at).dot(axis).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one rim there");
    found[0]
}

fn blended(
    [a, b]: [&Brep; 2],
    [ea, eb]: [EdgeId; 2],
    order: EndOrder,
) -> Result<EdgeBlend, SheetBlendError> {
    let doc = Document::default();
    let side = |body, edge| BlendSide { body, edge, order };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    blend_edges(side(a, ea), side(b, eb), STATIONS, [0.0; 2], cx)
}

fn area_of(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    area(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The point, and the derivatives along the run and round the ring, of the band at `u`, `v`, read
/// from the side `to` round the ring.
fn jet(e: &EdgeBlend, u: f64, v: f64, to: Approach) -> [Vec3; 5] {
    let f = e.made.body.face(e.made.faces).unwrap();
    let Surface::Nurbs(n) = f.surface() else {
        panic!("a band on another surface");
    };
    let along = if u >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let j = n.jet::<2>([u, v], [along, to]).unwrap();
    [(0, 0), (1, 0), (0, 1), (1, 1), (0, 2)].map(|(a, b)| Vec3::from_array(j.get(a, b).unwrap()))
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// A band is one face, closed round itself: two rims, one seam, a vertex on each rim, nothing
/// found by the full check, and no crease at its seam, where the point, both first derivatives,
/// the twist and the second derivative round it are the same from either side.
fn holds_round(e: &EdgeBlend, what: &str) {
    let b = &e.made.body;
    let counts = [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts, [1, 3, 2], "{what}");
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{what}: {found:?}"
    );
    for k in 0..=16 {
        let u = f64::from(k) / 16.0;
        let (on, back) = (
            jet(e, u, 0.0, Approach::Above),
            jet(e, u, 1.0, Approach::Below),
        );
        for (i, (x, y)) in on.iter().zip(&back).enumerate() {
            // the derivatives round the ring are per turn, their size the ring's own
            let size = 1.0 + x.length();
            assert!(
                (*x - *y).length() < 1e-9 * size,
                "{what}: the seam's {i} at {u}: {x:?} against {y:?}"
            );
        }
    }
    let f = b.face(e.made.faces).unwrap();
    let Surface::Nurbs(n) = f.surface() else {
        panic!("{what}: a band on another surface");
    };
    assert!(e.definition.recertify(n).unwrap(), "{what}: the definition");
}

/// The most the band leaves the tubes at an angle by, and the most it turns about the axis from
/// one rim to the other, both read between the stations as well as at them. The tubes stand along
/// `axis` and leave upwards.
fn worst(e: &EdgeBlend, at: Point3, axis: Vec3) -> [f64; 2] {
    let out = |x: Vec3| {
        let r = x - Vec3::new(at.x, at.y, at.z);
        r - axis * r.dot(axis)
    };
    let (mut bent, mut turned) = (0.0_f64, 0.0_f64);
    for k in 0..389 {
        let v = f64::from(k) / 389.0;
        let ends = [0.0, 1.0].map(|u| jet(e, u, v, Approach::Above));
        for [p, du, dv, ..] in &ends {
            let normal = du.cross(*dv);
            // the tube's normal there is the way out from its axis
            let a = angle(normal, out(*p));
            bent = bent.max(a.min(PI - a));
        }
        turned = turned.max(angle(out(ends[0][0]), out(ends[1][0])));
    }
    [bent, turned]
}

/// The area of the band about the axis between circles of radii `r0` at `z0` and `r1` at `z1` that
/// leaves both along the axis: the cubic profile whose derivatives at the ends are a third of the
/// chord between the rims (`section_blend`'s speed at crown 0), so its Bezier legs a ninth, turned
/// round, by Simpson's rule on 4000 steps.
fn turned_area(r0: f64, z0: f64, r1: f64, z1: f64) -> f64 {
    let leg = fmath::hypot(r1 - r0, z1 - z0) / 9.0;
    let (r, z) = ([r0, r0, r1, r1], [z0, z0 + leg, z1 - leg, z1]);
    let at = |c: [f64; 4], t: f64| {
        let s = 1.0 - t;
        c[0] * s * s * s + 3.0 * c[1] * s * s * t + 3.0 * c[2] * s * t * t + c[3] * t * t * t
    };
    let slope = |c: [f64; 4], t: f64| {
        let s = 1.0 - t;
        3.0 * ((c[1] - c[0]) * s * s + 2.0 * (c[2] - c[1]) * s * t + (c[3] - c[2]) * t * t)
    };
    let ring = |t: f64| TAU * at(r, t) * fmath::hypot(slope(r, t), slope(z, t));
    let n = 4000;
    let sum: f64 = (0..=n)
        .map(|k| {
            let w = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * ring(f64::from(k) / f64::from(n))
        })
        .sum();
    sum / (3.0 * f64::from(n))
}

/// The issue's tubes, of `radii`, the one `moved` (0 the lower) started `turn` degrees round and
/// run the other way with `back`.
fn issue(radii: [f64; 2], moved: usize, turn: f64, back: bool) -> [(Brep, EdgeId); 2] {
    let place = |i: usize| {
        if i == moved {
            (turn, back)
        } else {
            (0.0, false)
        }
    };
    let ((t0, b0), (t1, b1)) = (place(0), place(1));
    let low = tube(UPRIGHT, radii[0], [0.0, 20.0], t0, b0);
    let high = tube(UPRIGHT, radii[1], [40.0, 60.0], t1, b1);
    let (from, to) = (
        rim(&low, p(0.0, 0.0, 20.0), Vec3::Z),
        rim(&high, p(0.0, 0.0, 40.0), Vec3::Z),
    );
    [(low, from), (high, to)]
}

/// Both of the issue's rows, each tube started at every one of [`TURNS`] and run either way: the
/// right area, always the same, tangent to both tubes, no turn about the axis, no crease.
fn both_tubes_moved(radii: [f64; 2], truth: f64) {
    let mut first = None;
    for moved in [0, 1] {
        for turn in TURNS {
            for back in [false, true] {
                let what = format!("radii {radii:?}, tube {moved} turned {turn}, back {back}");
                let [(a, ea), (b, eb)] = issue(radii, moved, turn, back);
                let e = blended([&a, &b], [ea, eb], EndOrder::G1)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let got = area_of(&e.made.body);
                // the rims' cubics through 64 points stray from the circles by up to 6e-6 mm
                assert!((got - truth).abs() < 1e-3, "{what}: {got} against {truth}");
                let one = *first.get_or_insert(got);
                assert!((got - one).abs() < 1e-7, "{what}: {got} against {one}");
                let [bent, twist] = worst(&e, Point3::ORIGIN, Vec3::Z);
                assert!(bent < 1e-5, "{what}: bent {bent}");
                assert!(twist < 1e-6, "{what}: twisted {twist}");
                holds_round(&e, &what);
                for s in &e.seams {
                    assert!(s.angle_at_stations < 1e-6, "{what}: {s:?}");
                    assert!(
                        matches!(s.gap, SeamGap::Proved(l) if l.mm() < 1e-4),
                        "{what}: {s:?}"
                    );
                }
            }
        }
    }
}

/// Of one radius the band is the straight tube between them: 2 pi 20 20 = 2513.27.
#[test]
fn tubes_of_one_radius_are_joined_by_the_tube_between_them() {
    both_tubes_moved([20.0, 20.0], TAU * 20.0 * 20.0);
}

#[test]
fn tubes_of_two_radii_are_joined_by_one_smooth_band() {
    both_tubes_moved([15.0, 22.0], turned_area(15.0, 20.0, 22.0, 40.0));
}

/// Both tubes turned, by different angles, and run either way.
#[test]
fn both_rims_may_start_anywhere() {
    let truth = turned_area(15.0, 20.0, 22.0, 40.0);
    for (t0, t1) in [(37.0, 217.0), (263.5, 83.4), (180.0, 0.5)] {
        for (b0, b1) in [(true, false), (true, true)] {
            let what = format!("turned {t0} and {t1}, back {b0} and {b1}");
            let low = tube(UPRIGHT, 15.0, [0.0, 20.0], t0, b0);
            let high = tube(UPRIGHT, 22.0, [40.0, 60.0], t1, b1);
            let rims = [
                rim(&low, p(0.0, 0.0, 20.0), Vec3::Z),
                rim(&high, p(0.0, 0.0, 40.0), Vec3::Z),
            ];
            let e = blended([&low, &high], rims, EndOrder::G1).unwrap();
            let got = area_of(&e.made.body);
            assert!((got - truth).abs() < 1e-3, "{what}: {got} against {truth}");
            let [bent, twist] = worst(&e, Point3::ORIGIN, Vec3::Z);
            assert!(bent < 1e-5 && twist < 1e-6, "{what}: {bent} {twist}");
            holds_round(&e, &what);
        }
    }
}

/// The band's boundary along each tube is that tube's, first and second as asked, also asked from
/// the upper tube down.
#[test]
fn the_seams_lie_on_the_rims_they_name() {
    let [(low, el), (high, eh)] = issue([15.0, 22.0], 1, 90.0, true);
    for (bodies, edges, heights) in [
        ([&low, &high], [el, eh], [20.0, 40.0]),
        ([&high, &low], [eh, el], [40.0, 20.0]),
    ] {
        let e = blended(bodies, edges, EndOrder::G1).unwrap();
        for (s, z) in e.seams.iter().zip(heights) {
            assert_eq!(rim(&e.made.body, p(0.0, 0.0, z), Vec3::Z), s.edge);
        }
        let truth = turned_area(15.0, 20.0, 22.0, 40.0);
        assert!((area_of(&e.made.body) - truth).abs() < 1e-3);
    }
}

/// Every order is held: by position alone the band is the cone between the rims, pi (15 + 22)
/// times its slant; curvature and its change are the straight tube's, none.
#[test]
fn every_order_runs_round() {
    let slant = fmath::hypot(7.0, 20.0);
    for order in [EndOrder::G0, EndOrder::G2, EndOrder::G3] {
        let mut first = None;
        for (turn, back) in [(0.0, false), (37.0, true)] {
            let what = format!("{order:?} turned {turn}");
            let [(a, ea), (b, eb)] = issue([15.0, 22.0], 1, turn, back);
            let e = blended([&a, &b], [ea, eb], order).unwrap();
            holds_round(&e, &what);
            let got = area_of(&e.made.body);
            let one = *first.get_or_insert(got);
            assert!((got - one).abs() < 1e-7, "{what}: {got} against {one}");
            let [bent, twist] = worst(&e, Point3::ORIGIN, Vec3::Z);
            assert!(twist < 1e-6, "{what}: {twist}");
            if order == EndOrder::G0 {
                assert!((got - PI * 37.0 * slant).abs() < 1e-3, "{what}: {got}");
                let lean = fmath::atan2(7.0, 20.0);
                assert!((bent - lean).abs() < 1e-5, "{what}: {bent}");
                assert!((e.seams[0].angle_at_stations - lean).abs() < 1e-6, "{what}");
            } else {
                assert!(bent < 1e-5, "{what}: {bent}");
            }
        }
    }
}

/// The upper tube aside and leaning: no closed form, but one area wherever the rims start.
#[test]
fn a_leaning_tube_beside_gives_one_band_from_every_start() {
    let (sin, cos) = fmath::sin_cos(30.0_f64.to_radians());
    let lean = Stand {
        at: p(6.0, -3.0, 0.0),
        axis: Vec3::new(sin, 0.0, cos),
        zero: Vec3::new(cos, 0.0, -sin),
    };
    let foot = lean.at + lean.axis * 45.0;
    let low = tube(UPRIGHT, 15.0, [0.0, 20.0], 0.0, false);
    let from = rim(&low, p(0.0, 0.0, 20.0), Vec3::Z);
    let mut first = None;
    for turn in TURNS {
        for back in [false, true] {
            let what = format!("turned {turn}, back {back}");
            let high = tube(lean, 12.0, [45.0, 60.0], turn, back);
            let to = rim(&high, foot, lean.axis);
            let e = blended([&low, &high], [from, to], EndOrder::G1).unwrap();
            holds_round(&e, &what);
            let got = area_of(&e.made.body);
            let one = *first.get_or_insert(got);
            // a start is found to within some 1e-8 of the stations' spacing
            assert!((got - one).abs() < 1e-5, "{what}: {got} against {one}");
            for s in &e.seams {
                assert!(s.angle_at_stations < 1e-6, "{what}: {s:?}");
            }
        }
    }
}

/// Round a square bend, where the rims stand at right angles and their areas do not say which way
/// round they go together: from every start and either way one band, the same on both sides of the
/// plane the bend lies in.
#[test]
fn a_square_bend_is_paired_though_the_rims_ways_round_do_not_say() {
    let aside = Stand {
        at: p(0.0, 0.0, 60.0),
        axis: Vec3::X,
        zero: Vec3::Y,
    };
    let low = tube(UPRIGHT, 10.0, [0.0, 20.0], 0.0, false);
    let from = rim(&low, p(0.0, 0.0, 20.0), Vec3::Z);
    let mut first = None;
    for turn in TURNS {
        for back in [false, true] {
            let what = format!("turned {turn}, back {back}");
            let side = tube(aside, 10.0, [40.0, 60.0], turn, back);
            let to = rim(&side, p(40.0, 0.0, 60.0), Vec3::X);
            let e = blended([&low, &side], [from, to], EndOrder::G1).unwrap();
            holds_round(&e, &what);
            for k in 0..97 {
                let v = f64::from(k) / 97.0;
                let [q0, q1] = [0.0, 1.0].map(|u| jet(&e, u, v, Approach::Above)[0]);
                // across the bend's plane alike, and the inside of the bend to its inside
                assert!((q0.y - q1.y).abs() < 1e-5, "{what}: {q0:?} to {q1:?}");
                assert!(
                    (q0.x - (60.0 - q1.z)).abs() < 1e-5,
                    "{what}: {q0:?} to {q1:?}"
                );
            }
            let got = area_of(&e.made.body);
            let one = *first.get_or_insert(got);
            assert!((got - one).abs() < 1e-5, "{what}: {got} against {one}");
        }
    }
}

/// Round bends past a right angle, up to the tube that comes back beside itself, where the rims lie
/// in one plane and run opposite ways round: the inside of the bend goes to its inside, and the
/// band doesn't cross itself.
#[test]
fn a_bend_back_is_joined_inside_to_inside() {
    for degrees in [95.0_f64, 101.6, 120.0, 150.0, 180.0] {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        // the bend's centre is at x = 20, and the far tube leaves along its end
        let far = Stand {
            at: p(20.0 - 20.0 * cos, 0.0, 20.0 * sin),
            axis: Vec3::new(sin, 0.0, cos),
            zero: Vec3::Y,
        };
        let low = tube(UPRIGHT, 5.0, [-10.0, 0.0], 0.0, false);
        let from = rim(&low, Point3::ORIGIN, Vec3::Z);
        for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
            // by straight lines, rims in one plane have only a flat band that lies on itself
            if order == EndOrder::G0 && degrees == 180.0 {
                continue;
            }
            let mut first = None;
            for (turn, back) in [(0.0, false), (37.0, true), (200.0, false)] {
                let what = format!("{degrees} degrees, {order:?}, turned {turn}, back {back}");
                let high = tube(far, 5.0, [0.0, 10.0], turn, back);
                let to = rim(&high, far.at, far.axis);
                let e = blended([&low, &high], [from, to], order).unwrap();
                holds_round(&e, &what);
                for k in 0..97 {
                    let v = f64::from(k) / 97.0;
                    let [q0, q1] = [0.0, 1.0].map(|u| jet(&e, u, v, Approach::Above)[0]);
                    // how far each stands out from the bend's centre
                    let out = 20.0 - fmath::hypot(q1.x - 20.0, q1.z);
                    assert!((q0.y - q1.y).abs() < 1e-5, "{what}: {q0:?} to {q1:?}");
                    assert!((q0.x - out).abs() < 1e-5, "{what}: {q0:?} to {q1:?}");
                }
                let got = area_of(&e.made.body);
                let one = *first.get_or_insert(got);
                assert!((got - one).abs() < 1e-5, "{what}: {got} against {one}");
            }
        }
    }
}

/// From a drum to one twice as wide, as far off as the radii differ, the wall and the flat end lead
/// equally far: the band leaves the wall, wherever the rims start and whichever is named first.
#[test]
fn where_wall_and_flat_end_lead_as_far_the_band_leaves_the_wall() {
    let doc = Document::default();
    let drum = |z: f64, r: f64, turn: f64| {
        let (sin, cos) = fmath::sin_cos(turn.to_radians());
        let at = Frame::new(p(0.0, 0.0, z), Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
        cylinder(&at, mm(r), mm(20.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    for [r0, r1] in [[20.0, 40.0], [7.3, 19.7]] {
        let foot = 20.0 + r1 - r0;
        let truth = turned_area(r0, 20.0, r1, foot);
        for (t0, t1) in [(0.0, 0.0), (1.3, 0.0), (37.0, 90.0), (71.0, 5.0)] {
            let (low, high) = (drum(0.0, r0, t0), drum(foot, r1, t1));
            let (a, b) = (
                rim(&low, p(0.0, 0.0, 20.0), Vec3::Z),
                rim(&high, p(0.0, 0.0, foot), Vec3::Z),
            );
            for (bodies, rims) in [([&low, &high], [a, b]), ([&high, &low], [b, a])] {
                let e = blended(bodies, rims, EndOrder::G1).unwrap();
                let got = area_of(&e.made.body);
                assert!((got - truth).abs() < 2e-3, "{t0} {t1}: {got} not {truth}");
            }
        }
    }
}

/// On the tubes' NURBS copies, whose walls end at their seam, the band is the same.
#[test]
fn nets_of_the_tubes_give_the_same_band() {
    let truth = turned_area(15.0, 20.0, 22.0, 40.0);
    for (turn, back) in [(0.0, false), (37.0, false), (180.0, true)] {
        let [(a, _), (b, _)] = issue([15.0, 22.0], 1, turn, back);
        let nets = [a, b].map(|x| scx_bodyq::nurbs_twin(&x, &[]).unwrap().body);
        let rims = [
            rim(&nets[0], p(0.0, 0.0, 20.0), Vec3::Z),
            rim(&nets[1], p(0.0, 0.0, 40.0), Vec3::Z),
        ];
        let what = format!("nets turned {turn}, back {back}");
        let e = blended([&nets[0], &nets[1]], rims, EndOrder::G1).unwrap();
        holds_round(&e, &what);
        let got = area_of(&e.made.body);
        assert!((got - truth).abs() < 1e-3, "{what}: {got} against {truth}");
        let [bent, twist] = worst(&e, Point3::ORIGIN, Vec3::Z);
        assert!(bent < 1e-5 && twist < 1e-6, "{what}: {bent} {twist}");
    }
}

/// Of a solid's rim the band continues the wall, not the flat end beside it, wherever the rims
/// start.
#[test]
fn a_solids_rim_is_left_along_its_wall() {
    let doc = Document::default();
    let drum = |z: f64, r: f64, turn: f64| {
        let (sin, cos) = fmath::sin_cos(turn.to_radians());
        let at = Frame::new(p(0.0, 0.0, z), Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
        cylinder(&at, mm(r), mm(20.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let truth = turned_area(15.0, 20.0, 22.0, 40.0);
    for turn in TURNS {
        let (low, high) = (drum(0.0, 15.0, 0.0), drum(40.0, 22.0, turn));
        let rims = [
            rim(&low, p(0.0, 0.0, 20.0), Vec3::Z),
            rim(&high, p(0.0, 0.0, 40.0), Vec3::Z),
        ];
        let e = blended([&low, &high], rims, EndOrder::G1).unwrap();
        let got = area_of(&e.made.body);
        assert!((got - truth).abs() < 1e-3, "turned {turn}: {got}");
    }
}

/// The flat ring of `z = 0` between the circles of radii `r0` and `r1`.
fn flat_ring(r0: f64, r1: f64) -> Brep {
    let doc = Document::default();
    let round = |r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let region = Region::new(round(r1), vec![round(r0)], doc.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    face(&plane, &Bound::Region(region), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Two rings about one point of one plane have no way from one's middle to the other's; the band
/// between them is the flat ring they leave open.
#[test]
fn rings_in_one_plane_about_one_point_are_joined_by_the_flat_ring_between() {
    let (inner, outer) = (flat_ring(4.0, 10.0), flat_ring(20.0, 30.0));
    let round = |b: &Brep, r: f64| {
        b.edges()
            .find(|e| {
                e.start().point().distance(Point3::ORIGIN) < r + 1e-9
                    && e.start().point().distance(Point3::ORIGIN) > r - 1e-9
            })
            .unwrap()
            .id()
    };
    let rims = [round(&inner, 10.0), round(&outer, 20.0)];
    let e = blended([&inner, &outer], rims, EndOrder::G1).unwrap();
    holds_round(&e, "flat");
    let got = area_of(&e.made.body);
    assert!((got - PI * 300.0).abs() < 1e-3, "{got}");
    for s in &e.seams {
        assert!(s.angle_at_stations < 1e-6, "{s:?}");
    }
}

/// The ruled wall from the closed curve through `data` (its first point not repeated) to the same
/// 10 further up, both one closed NURBS edge.
fn drawn_wall(curve: &NurbsCurve<3>) -> Brep {
    let up = |z: f64| {
        let points = (curve.points().iter())
            .map(|q| [q[0], q[1], q[2] + z])
            .collect();
        let c = NurbsCurve::new(curve.knot_vector().clone(), points, None).unwrap();
        let on = c.domain();
        vec![PatchSide::new(Curve::Nurbs(std::sync::Arc::new(c)), on)]
    };
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    loft_sheet(&[up(0.0), up(10.0)], 1, [Leave::default(); 2], cx)
        .unwrap()
        .body
}

/// Rims that are no circles, a smooth curve of three lobes started at any of its points: one area,
/// and the straight wall between two alike.
#[test]
fn lobed_rims_are_paired_wherever_they_start() {
    let lobes = |first: usize, back: bool, z: f64| {
        let at = |k: usize| {
            let k = if back { 24 - k } else { k };
            let a = TAU * ((first + k) % 24) as f64 / 24.0;
            let r = 20.0 + 2.0 * fmath::cos(3.0 * a);
            [r * fmath::cos(a), r * fmath::sin(a), z]
        };
        let data: Vec<[f64; 3]> = (0..24).map(at).collect();
        let t: Vec<f64> = (0..=24).map(|k| f64::from(k) / 24.0).collect();
        let c = fit::interpolate_periodic(&data, &t, 3).unwrap();
        drawn_wall(&c.into_curve().unwrap())
    };
    let low = lobes(0, false, 0.0);
    let from = rim(&low, p(0.0, 0.0, 10.0), Vec3::Z);
    // the wall between two alike is as high as the lobes' own wall twice over
    let truth = 2.0 * area_of(&low);
    let mut first = None;
    for (start, back) in [(0, false), (5, false), (12, true), (17, true)] {
        let what = format!("lobes from {start}, back {back}");
        let high = lobes(start, back, 30.0);
        let to = rim(&high, p(0.0, 0.0, 30.0), Vec3::Z);
        let e = blended([&low, &high], [from, to], EndOrder::G1).unwrap();
        holds_round(&e, &what);
        let got = area_of(&e.made.body);
        assert!((got - truth).abs() < 1e-2, "{what}: {got} against {truth}");
        let one = *first.get_or_insert(got);
        assert!((got - one).abs() < 1e-5, "{what}: {got} against {one}");
    }
}

/// One rim closed and the other open: no end to turn by and no ring to run round, so refused, and
/// the refusal names the closed one.
#[test]
fn a_closed_rim_and_an_open_one_are_refused_by_name() {
    let [(low, el), (high, eh)] = issue([20.0, 20.0], 1, 0.0, false);
    let half = {
        let frame = Frame::new(p(0.0, 0.0, 40.0), Vec3::Z, Vec3::X).unwrap();
        let wall = Surface::Cylinder(Cylinder::new(frame, mm(20.0), Sense::Forward).unwrap());
        let on = Extent2d::from_bounds(0.0, 0.0, PI * 20.0, 20.0).unwrap();
        let doc = Document::default();
        face(&wall, &Bound::Box(on), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let arc = rim(&half, p(0.0, 0.0, 40.0), Vec3::Z);
    for (bodies, rims, section) in [
        ([&low, &half], [el, arc], 0),
        ([&half, &high], [arc, eh], 1),
    ] {
        let e = blended(bodies, rims, EndOrder::G1).unwrap_err();
        assert_eq!(
            e,
            SheetBlendError::Unsupported(SheetBlendUnsupported::ClosedSection { section })
        );
        assert_eq!(e.name(), "sheet_blend_closed_section");
    }
}

/// A rim that is closed but turns a corner where it ends has no smooth band in one face: refused
/// by name, never rounded off.
#[test]
fn a_closed_rim_with_a_corner_at_its_end_is_refused_by_name() {
    // a drop: a cubic loop that leaves its one point and comes back to it at right angles
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0; 3], [30.0, 30.0, 0.0], [-30.0, 30.0, 0.0], [0.0; 3]];
    let drop = drawn_wall(&NurbsCurve::new(knots, points, None).unwrap());
    let round = tube(UPRIGHT, 10.0, [30.0, 40.0], 0.0, false);
    let (ed, er) = (
        rim(&drop, p(0.0, 0.0, 10.0), Vec3::Z),
        rim(&round, p(0.0, 0.0, 30.0), Vec3::Z),
    );
    for (bodies, rims, section) in [
        ([&drop, &round], [ed, er], 0),
        ([&round, &drop], [er, ed], 1),
    ] {
        let e = blended(bodies, rims, EndOrder::G1).unwrap_err();
        assert_eq!(
            e,
            SheetBlendError::Unsupported(SheetBlendUnsupported::ClosedCorner { section })
        );
        assert_eq!(e.name(), "sheet_blend_closed_corner");
    }
}

/// Each end holds its own order, whichever of the two rims starts elsewhere.
#[test]
fn the_ends_may_hold_different_orders() {
    let mut first = None;
    for (turn, back) in [(0.0, false), (37.0, true)] {
        let [(a, ea), (b, eb)] = issue([15.0, 22.0], 1, turn, back);
        let doc = Document::default();
        let side = |body, edge, order| BlendSide { body, edge, order };
        let e = blend_edges(
            side(&a, ea, EndOrder::G2),
            side(&b, eb, EndOrder::G0),
            STATIONS,
            [0.5, 0.0],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        holds_round(&e, "mixed");
        assert!(e.seams[0].angle_at_stations < 1e-6, "{:?}", e.seams);
        assert!(e.seams[1].angle_at_stations > 0.1, "{:?}", e.seams);
        let got = area_of(&e.made.body);
        let one = *first.get_or_insert(got);
        assert!((got - one).abs() < 1e-7, "{got} against {one}");
    }
}

/// How far each boundary of a band between circles of `radii` about the z axis strays from its
/// circle, read at 501 places, is no more than its seam's gap. The gaps.
fn told_by_the_gaps(e: &EdgeBlend, radii: [f64; 2], what: &str) -> [f64; 2] {
    [0, 1].map(|i| {
        let SeamGap::Proved(gap) = e.seams[i].gap else {
            panic!("{what}: {:?}", e.seams);
        };
        let strays = (0..=500).map(|k| {
            let q = jet(e, i as f64, f64::from(k) / 500.0, Approach::Above)[0];
            (fmath::hypot(q.x, q.y) - radii[i]).abs()
        });
        let most = strays.fold(0.0, f64::max);
        assert!(most <= gap.mm(), "{what}, seam {i}: {most} beyond {gap:?}");
        gap.mm()
    })
}

/// The flat sector of `z = 0` between the circles of radii `r0` and `r1`, over the angle
/// `turn`.
fn sector(r0: f64, r1: f64, turn: f64) -> Brep {
    let doc = Document::default();
    let (o, on) = (Point2::new(0.0, 0.0), Point2::new);
    let (sin, cos) = fmath::sin_cos(turn);
    let sides = vec![
        Segment::line(on(r0, 0.0), on(r1, 0.0)),
        Segment::arc(o, on(r1, 0.0), on(r1 * cos, r1 * sin), Sense::Forward),
        Segment::line(on(r1 * cos, r1 * sin), on(r0 * cos, r0 * sin)),
        Segment::arc(o, on(r0 * cos, r0 * sin), on(r0, 0.0), Sense::Reversed),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    face(&plane, &Bound::Region(region), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Between two rings of one plane, and between two open arcs of it, a boundary read at a few
/// stations strays from its rim along the band: where it leaves the rim on the band's inside, the
/// rim lies on the band. The gap is the boundary's distance all the same, at either seam.
#[test]
fn a_flat_bands_gaps_are_its_boundaries() {
    let rings = [flat_ring(4.0, 10.0), flat_ring(20.0, 30.0)];
    let arcs = [sector(4.0, 10.0, 1.5 * PI), sector(20.0, 30.0, 1.5 * PI)];
    let circle = |b: &Brep, r: f64| {
        let on = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.radius().mm() - r).abs() < 1e-9,
            _ => false,
        };
        b.edges().find(on).unwrap().id()
    };
    for (what, [inner, outer]) in [("rings", &rings), ("arcs", &arcs)] {
        let rims = [(inner, 10.0), (outer, 20.0)];
        for [a, b] in [rims, [rims[1], rims[0]]] {
            let doc = Document::default();
            let side = |(body, r)| BlendSide {
                body,
                edge: circle(body, r),
                order: EndOrder::G1,
            };
            for n in [4, 5, 9, 17] {
                let what = format!("{what} from {} at {n} stations", a.1);
                let cx = &mut PlainCx::new();
                let e = blend_edges(side(a), side(b), n, [0.0; 2], &mut cx.cx(&doc));
                let e = e.unwrap_or_else(|e| panic!("{what}: {e}"));
                let gaps = told_by_the_gaps(&e, [a.1, b.1], &what);
                // four stations round a ring of radius 10 leave it by more than a quarter
                assert!(n > 5 || gaps.iter().all(|&g| g > 1e-3), "{what}: {gaps:?}");
            }
        }
    }
}

/// An open arc read at its two ends alone: the boundary is its chord, which leaves the arc of the
/// inner sheet by the whole rise, 10 (1 - cos 0.4) mm, on the band's far side, where the arc lies on
/// the band. The gap is that rise and not nothing.
#[test]
fn an_open_arcs_chord_is_told_by_the_gap() {
    let (inner, outer) = (sector(4.0, 10.0, 0.8), sector(20.0, 30.0, 0.8));
    let doc = Document::default();
    let side = |body, r: f64| {
        let on = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.radius().mm() - r).abs() < 1e-9,
            _ => false,
        };
        let edge = Brep::edges(body).find(on).unwrap().id();
        BlendSide {
            body,
            edge,
            order: EndOrder::G1,
        }
    };
    let cx = &mut PlainCx::new();
    let (a, b) = (side(&inner, 10.0), side(&outer, 20.0));
    let e = blend_edges(a, b, 2, [0.0; 2], &mut cx.cx(&doc)).unwrap();
    let gaps = told_by_the_gaps(&e, [10.0, 20.0], "two ends");
    for (gap, r) in gaps.iter().zip([10.0, 20.0]) {
        let rise = r * (1.0 - fmath::cos(0.4));
        assert!(*gap >= rise - 1e-9 && *gap < 2.0 * rise, "{gap} for {rise}");
    }
}

/// The surface a closed definition is made with is the one it rebuilds and the face's: with the
/// period round the rims, so that the definition is told to be its own.
#[test]
fn a_closed_definitions_surface_is_the_one_it_rebuilds() {
    let [(a, ea), (b, eb)] = issue([15.0, 22.0], 1, 37.0, true);
    let e = blended([&a, &b], [ea, eb], EndOrder::G1).unwrap();
    let d = &e.definition;
    let (again, made) =
        SectionBlendDefinition::new_closed(d.sections().to_vec(), d.orders(), d.crown()).unwrap();
    assert_eq!(&again, d);
    assert_eq!(made.surface.period(ParamAxis::V), Some(1.0));
    assert_eq!(made.surface.period(ParamAxis::U), None);
    assert_eq!(again.rebuild().unwrap(), made.surface);
    assert!(again.recertify(&made.surface).unwrap());
    let face = e.made.body.face(e.made.faces).unwrap();
    let Surface::Nurbs(on) = face.surface() else {
        panic!("a band on another surface");
    };
    assert_eq!(**on, made.surface);
    // moved, the period goes along
    let by = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
    let moved = made.surface.transformed(&by).unwrap();
    assert!(again.transformed(by).recertify(&moved).unwrap());
    assert!(!again.recertify(&moved).unwrap());
}

/// A rim read at a few stations: never a wrong band given as a right one. What is built says how
/// far it is from the rims, and what cannot be is refused.
#[test]
fn few_stations_are_told_by_the_gap_or_refused() {
    let [(a, ea), (b, eb)] = issue([15.0, 22.0], 1, 37.0, true);
    let doc = Document::default();
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G1,
    };
    let mut gaps = Vec::new();
    for n in [0, 1, 2, 3, 4, 5, 9, 17, 33] {
        let cx = &mut PlainCx::new();
        match blend_edges(side(&a, ea), side(&b, eb), n, [0.0; 2], &mut cx.cx(&doc)) {
            Ok(e) => {
                gaps.push(told_by_the_gaps(&e, [15.0, 22.0], &format!("{n} stations")));
            }
            // three stations, the last the first again, are two points: a line there and back
            Err(e) => {
                assert!(n < 4, "{n} stations: {e}");
                let count = SheetBlendRefusal::RingStations { count: n };
                assert_eq!(e, SheetBlendError::Refused(count));
            }
        }
    }
    assert_eq!(gaps.len(), 5);
    for i in 0..2 {
        assert!(gaps.windows(2).all(|w| w[1][i] < w[0][i]), "{gaps:?}");
    }
}

/// A rim blended to itself, and one beside an edge its body does not have: refused, as what they
/// are.
#[test]
fn a_rim_with_itself_or_with_no_edge_is_refused() {
    let [(a, ea), (b, _)] = issue([20.0, 20.0], 1, 0.0, false);
    assert!(blended([&a, &a], [ea, ea], EndOrder::G1).is_err());
    let none = (0..)
        .map(EdgeId::from_raw)
        .find(|&e| b.edge(e).is_none())
        .unwrap();
    for (bodies, rims) in [([&a, &b], [ea, none]), ([&b, &a], [none, ea])] {
        assert_eq!(
            blended(bodies, rims, EndOrder::G1).unwrap_err(),
            SheetBlendError::Refused(SheetBlendRefusal::NotEdge(none))
        );
    }
}

/// Two tubes side by side, their rims in one plane and all but touching at one point, joined by a
/// band that turns back: the far side of one goes to the far side of the other and the near side to
/// the near side, whichever way the second was drawn and wherever it starts. The one station where
/// the rims are closer than, or nearly as close as, the resolution does not decide it.
#[test]
fn rims_that_all_but_touch_go_outside_to_outside_however_drawn() {
    let low = tube(UPRIGHT, 5.0, [-10.0, 0.0], 180.0, false);
    let from = rim(&low, Point3::ORIGIN, Vec3::Z);
    let down = |x: f64| Stand {
        at: p(x, 0.0, 0.0),
        axis: -Vec3::Z,
        zero: Vec3::X,
    };
    for (r, gap, stations) in [
        (4.5, 1.01e-5, 33),
        (4.9, 1.01e-5, 33),
        (5.0, 9e-6, 65),
        (5.0, 1.1e-5, 65),
        (5.0, 1e-9, 65),
        (4.5, 0.3, 33),
    ] {
        let x = 5.0 + r + gap;
        for back in [false, true] {
            for turn in TURNS {
                let what = format!("radius {r}, gap {gap}, back {back}, turned {turn}");
                let high = tube(down(x), r, [0.0, 10.0], turn, back);
                let to = rim(&high, p(x, 0.0, 0.0), Vec3::Z);
                let doc = Document::default();
                let side = |body, edge| BlendSide {
                    body,
                    edge,
                    order: EndOrder::G1,
                };
                let e = blend_edges(
                    side(&low, from),
                    side(&high, to),
                    stations,
                    [0.0; 2],
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap_or_else(|e| panic!("{what}: {e}"));
                for k in 0..97 {
                    let v = f64::from(k) / 97.0;
                    let [a, b] = [0.0, 1.0].map(|u| jet(&e, u, v, Approach::Above)[0]);
                    // the second rim is the first turned over in the plane midway between them
                    let across = Vec3::new(x - a.x * r / 5.0, a.y * r / 5.0, 0.0);
                    assert!(
                        (b - across).length() < 1e-3,
                        "{what}: {a:?} to {b:?}, not {across:?}"
                    );
                }
            }
        }
    }
}

/// The flat ring between the circles of radii `r0` and `r1` about `at` in the plane square to
/// `axis`.
fn ring_about(at: Point3, axis: Vec3, zero: Vec3, [r0, r1]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let round = |r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let region = Region::new(round(r1), vec![round(r0)], doc.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(Frame::new(at, axis, zero).unwrap()));
    face(&plane, &Bound::Region(region), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge of `b` on the circle of radius `r` about `at`.
fn circle_about(b: &Brep, at: Point3, r: f64) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>| {
        let [s, t] = e.ends();
        s == t && (e.start().point().distance(at) - r).abs() < 1e-9
    };
    let found: Vec<EdgeId> = b.edges().filter(on).map(scx_brep::Edge::id).collect();
    assert_eq!(found.len(), 1, "one circle there");
    found[0]
}

/// A hole in an upright plate over the middle of a tube: turned over in the plate's own plane the
/// two are as they were, but for the tube's rim that then runs the other way round. Neither way is
/// the right one, so neither is taken, wherever the rims start and however they are drawn.
#[test]
fn rims_that_go_together_either_way_round_are_refused_by_name() {
    let at = p(0.0, 0.0, 20.0);
    let (sin, cos) = fmath::sin_cos(37.0_f64.to_radians());
    for zero in [Vec3::X, Vec3::new(cos, 0.0, sin)] {
        for axis in [Vec3::Y, -Vec3::Y] {
            let plate = ring_about(at, axis, zero, [5.0, 12.0]);
            let hole = circle_about(&plate, at, 5.0);
            for (turn, back) in [(0.0, false), (1.3, true), (90.0, false), (263.5, true)] {
                let low = tube(UPRIGHT, 5.0, [-10.0, 0.0], turn, back);
                let from = rim(&low, Point3::ORIGIN, Vec3::Z);
                for order in [EndOrder::G0, EndOrder::G1, EndOrder::G2] {
                    for (bodies, rims) in [
                        ([&low, &plate], [from, hole]),
                        ([&plate, &low], [hole, from]),
                    ] {
                        let e = blended(bodies, rims, order).unwrap_err();
                        assert_eq!(e, SheetBlendError::Refused(SheetBlendRefusal::BothWays));
                        assert_eq!(e.name(), "sheet_blend_both_ways");
                    }
                }
            }
        }
    }
}

/// A ring whose inner edge is a ridge, alike above and below, about a flat disc's rim at the same
/// height: the band could as well leave by the ridge's upper face as by its lower. Refused by name,
/// the side that is open told, but for a band held in position alone, which is the flat ring
/// between by either.
#[test]
fn a_ridge_whose_two_faces_lead_as_far_is_refused_by_name() {
    let doc = Document::default();
    let (o, on) = (Point2::new(10.0, 0.0), Point2::new);
    let ridge = Region::new(
        vec![
            Segment::line(o, on(15.0, -5.0)),
            Segment::line(on(15.0, -5.0), on(20.0, 0.0)),
            Segment::line(on(20.0, 0.0), on(15.0, 5.0)),
            Segment::line(on(15.0, 5.0), o),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // turned about the frame's y axis, here z
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let ridge = revolve(&ridge, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let disc = flat_ring(1.0, 4.0);
    let (inner, outer) = (
        circle_about(&disc, Point3::ORIGIN, 4.0),
        circle_about(&ridge, Point3::ORIGIN, 10.0),
    );
    for (bodies, rims, section) in [
        ([&ridge, &disc], [outer, inner], 0),
        ([&disc, &ridge], [inner, outer], 1),
    ] {
        let e = blended(bodies, rims, EndOrder::G1).unwrap_err();
        assert_eq!(
            e,
            SheetBlendError::Refused(SheetBlendRefusal::BothFaces { section })
        );
        assert_eq!(e.name(), "sheet_blend_both_faces");
        let flat = blended(bodies, rims, EndOrder::G0).unwrap();
        let got = area_of(&flat.made.body);
        assert!((got - PI * 84.0).abs() < 1e-3, "{got}");
    }
}

/// One grant pays for the whole band: what it charged is enough to make it again and a unit less is
/// not, at few stations and at many, and any smaller grant ends it soon after it is used up.
#[test]
fn one_grant_pays_for_the_whole_band() {
    let low = tube(UPRIGHT, 5.0, [-10.0, 0.0], 0.0, false);
    let high = tube(UPRIGHT, 5.0, [5.0, 15.0], 37.0, false);
    let rims = [
        rim(&low, Point3::ORIGIN, Vec3::Z),
        rim(&high, p(0.0, 0.0, 5.0), Vec3::Z),
    ];
    let doc = Document::default();
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G1,
    };
    for stations in [33, 401] {
        let within = |grant: u64| {
            let mut plain = PlainCx::with_budget(grant);
            let (a, b) = (side(&low, rims[0]), side(&high, rims[1]));
            let made = blend_edges(a, b, stations, [0.0; 2], &mut plain.cx(&doc));
            (made, plain.charged())
        };
        let (made, all) = within(1 << 40);
        made.unwrap();
        // both ways round, each start against each station, 64 distances a unit
        let n = (stations - 1) as u64;
        assert!(all > 2 * n * n.div_ceil(64), "{stations}: {all}");
        assert!(within(all).0.is_ok(), "{stations}: {all}");
        for share in 0..=40 {
            let grant = (all - 1) * share / 40;
            let (made, used) = within(grant);
            let e = made.unwrap_err();
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e}");
            // the largest charge is the making of the surface, a unit a station of both rims
            assert!(
                used > grant && used <= grant + 2 * stations as u64,
                "{stations}: {used} of {grant}"
            );
        }
    }
}

/// Rims drawn with 64 spans and with 10,000, at 33 stations: the same band, and what the longer one
/// is charged more follows its spans, not its spans times the stations. A grant used up on the way
/// ends it there.
#[test]
fn a_rim_of_many_spans_is_paid_by_its_spans() {
    let at = |k: u32| {
        let a = TAU * f64::from(k) / 64.0;
        [20.0 * fmath::cos(a), 20.0 * fmath::sin(a), 0.0]
    };
    let data: Vec<[f64; 3]> = (0..64).map(at).collect();
    let t: Vec<f64> = (0..=64).map(|k| f64::from(k) / 64.0).collect();
    let few = fit::interpolate_periodic(&data, &t, 3).unwrap();
    let few = few.into_curve().unwrap();
    // the same curve on more knots
    let many = (0..10_000 - 64).fold(few.clone(), |c, k| {
        let u = (f64::from(k) + 0.5) / f64::from(10_000 - 64);
        c.insert_knot(u, 1).unwrap()
    });
    let doc = Document::default();
    let raised = |c: &NurbsCurve<3>, z: f64| {
        let up = |q: &[f64; 3]| [[q[0], q[1], z], [q[0], q[1], z + 10.0]];
        let net = c.points().iter().flat_map(up).collect();
        let net = Net::new(c.points().len(), 2, net).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let wall = NurbsSurface::new(c.knot_vector().clone(), across, net, None).unwrap();
        let whole = Bound::Box(wall.domain());
        let wall = Surface::Nurbs(std::sync::Arc::new(wall));
        let mut plain = PlainCx::new();
        face(&wall, &whole, &mut plain.cx(&doc)).unwrap().body
    };
    let mut paid = Vec::new();
    for (spans, c) in [(64, &few), (10_000, &many)] {
        let (low, high) = (raised(c, 0.0), raised(c, 30.0));
        let rims = [
            rim(&low, p(0.0, 0.0, 10.0), Vec3::Z),
            rim(&high, p(0.0, 0.0, 30.0), Vec3::Z),
        ];
        let within = |grant: u64| {
            let mut plain = PlainCx::with_budget(grant);
            let side = |body, edge| BlendSide {
                body,
                edge,
                order: EndOrder::G1,
            };
            let (a, b) = (side(&low, rims[0]), side(&high, rims[1]));
            let made = blend_edges(a, b, 33, [0.0; 2], &mut plain.cx(&doc));
            (made, plain.charged())
        };
        let (made, all) = within(1 << 40);
        let made = made.unwrap();
        holds_round(&made, &format!("{spans} spans"));
        let got = area_of(&made.made.body);
        assert!((got - TAU * 20.0 * 20.0).abs() < 0.1, "{spans}: {got}");
        for share in 0..8 {
            let grant = all * share / 8;
            let (made, used) = within(grant);
            let e = made.unwrap_err();
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e}");
            assert!(used <= grant + 66, "{spans}: {used} of {grant}");
        }
        paid.push(all);
    }
    let more = paid[1] - paid[0];
    assert!((20_000..3 * 20_000).contains(&more), "{paid:?}");
}
