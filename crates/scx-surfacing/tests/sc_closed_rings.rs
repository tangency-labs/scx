// Written for solidcorex. Apache-2.0.
//! Closed curves in one direction of a boundary surface: rings round a tube (solidcraft#34061,
//! the pin's #35147: `nurbs::network` and SolidCraft's `boundary_network.rs` tests), on
//! [`boundary_surface`]. The truths are the cylinder's `2 pi r h`, the frustum's
//! `pi (r0 + r1) sqrt((r0 - r1)^2 + h^2)`, and every point's distance from the axis.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::{EndOrder, PatchSide, Span, chain_side, extrude_sheet};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Segment};
use scx_surfacing::bridge::{
    BoundaryCurve, BridgeError, CurveSource, boundary_join, boundary_surface,
};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn zone() -> f64 {
    Document::default().resolution().zone().mm()
}

fn g0(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn side(s: PatchSide) -> BoundaryCurve {
    g0(CurveSource::Side(s))
}

/// The circle of radius `r` about the z-axis at height `z`, once round from the angle `from`
/// degrees, `turn` 1 counter-clockwise and -1 clockwise.
fn circle(r: f64, z: f64, from: f64, turn: f64) -> PatchSide {
    let a = from.to_radians();
    let f = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, turn),
        Vec3::new(cos(a), sin(a), 0.0),
    )
    .unwrap();
    let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    PatchSide::new(Curve::Circle(c), Extent1d::new(0.0, 2.0 * PI).unwrap())
}

fn ring(r: f64, z: f64, from: f64, turn: f64) -> BoundaryCurve {
    side(circle(r, z, from, turn))
}

/// [`ring`] in its NURBS form.
fn twin(r: f64, z: f64, from: f64, turn: f64) -> BoundaryCurve {
    side(chain_side(&[circle(r, z, from, turn)], &Document::default()).unwrap())
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    side(PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    ))
}

/// The straight lines from the circle of `r0` at 0 to the one of `r1` at `h`, at the angles
/// `degrees`.
fn lines(r0: f64, r1: f64, h: f64, degrees: &[f64]) -> Vec<BoundaryCurve> {
    degrees
        .iter()
        .map(|d| {
            let (c, s) = (cos(d.to_radians()), sin(d.to_radians()));
            line(
                Point3::new(r0 * c, r0 * s, 0.0),
                Point3::new(r1 * c, r1 * s, h),
            )
        })
        .collect()
}

fn made(u: &[BoundaryCurve], v: &[BoundaryCurve]) -> Result<Brep, BridgeError> {
    with_cx(|cx| boundary_surface(u, v, cx)).map(|m| m.body)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is the frustum's wall between the circle of `r0` at 0 and `r1` at `h`, closed round: one
/// face on a seam and its rims (`edges`, `vertices`), every one of 33 by 33 points on it, its
/// two partials the same either side of the seam, its area, and a clean Full check. A point's
/// distance from the wall is at most its radial miss. The rings are within the zone of it and
/// the skin between them no further, so the area is within `2 pi zone h` of the wall's for the
/// radius, and that again for a ripple's slope, which counts squared.
fn is_frustum(case: &str, b: &Brep, r0: f64, r1: f64, h: f64, [edges, vertices]: [usize; 2]) {
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        [1, edges, vertices],
        "{case}"
    );
    let f = b.faces().next().unwrap();
    let (over, s) = (f.uv_box().unwrap(), f.surface());
    let mut worst = 0.0_f64;
    for i in 0..=32 {
        for j in 0..=32 {
            let q = s.point(over.evaluate(f64::from(i) / 32.0, f64::from(j) / 32.0));
            let want = r0 + (r1 - r0) * q.z / h;
            worst = worst
                .max(((q.x * q.x + q.y * q.y).sqrt() - want).abs())
                .max(-q.z)
                .max(q.z - h);
        }
    }
    assert!(worst <= 2.0 * zone(), "{case}: {worst:e} off");
    for j in 1..=7 {
        let [a, z] = [(0.0, Approach::Above), (1.0, Approach::Below)].map(|(u, side)| {
            s.normal(over.evaluate(u, f64::from(j) / 8.0), [side; 2])
                .unwrap()
                .as_vec()
        });
        let turn = (a - z).length();
        assert!(turn < 1e-6, "{case}: a crease of {turn:e} at the seam");
    }
    let want = PI * (r0 + r1) * ((r0 - r1) * (r0 - r1) + h * h).sqrt();
    let got = area_of(b);
    assert!(
        (got - want).abs() <= 4.0 * PI * zone() * h + 1e-8 * want,
        "{case}: area {got}, not {want}"
    );
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{case}: {report:?}");
}

/// The issue's tube: two circles and the four lines between them at 0, 90, 180 and 270
/// degrees; the circles from other starts and one clockwise, their seam the first line's; the
/// same with the NURBS twins.
#[test]
fn rings_and_lines_on_a_cylinder_are_the_cylinder() {
    let four = lines(10.0, 10.0, 20.0, &[0.0, 90.0, 180.0, 270.0]);
    let turned = lines(10.0, 10.0, 20.0, &[90.0, 0.0, 180.0, 270.0]);
    for (case, u, v) in [
        (
            "aligned",
            [ring(10.0, 0.0, 0.0, 1.0), ring(10.0, 20.0, 0.0, 1.0)],
            &four,
        ),
        (
            "turned",
            [ring(10.0, 0.0, 45.0, 1.0), ring(10.0, 20.0, -100.0, -1.0)],
            &turned,
        ),
        (
            "aligned twins",
            [twin(10.0, 0.0, 0.0, 1.0), twin(10.0, 20.0, 0.0, 1.0)],
            &four,
        ),
        (
            "turned twins",
            [twin(10.0, 0.0, 45.0, 1.0), twin(10.0, 20.0, -100.0, -1.0)],
            &turned,
        ),
    ] {
        let b = made(&u, v).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is_frustum(case, &b, 10.0, 10.0, 20.0, [3, 2]);
    }
}

/// Rings given out of order (z = 0, 20, 10): the tube runs from z = 0 to 20, the third inside
/// it; the lines through the rings' starts, and at 45 degrees and on, off them.
#[test]
fn rings_given_out_of_order_are_the_cylinder() {
    for from in [0.0, 45.0] {
        let u = [0.0, 20.0, 10.0].map(|z| ring(10.0, z, 0.0, 1.0));
        let v = lines(
            10.0,
            10.0,
            20.0,
            &[from, from + 90.0, from + 180.0, from + 270.0],
        );
        let b = made(&u, &v).unwrap_or_else(|e| panic!("{from}: {e:?}"));
        is_frustum(&format!("from {from}"), &b, 10.0, 10.0, 20.0, [3, 2]);
    }
}

/// Lines from a circle of radius 10 to one of 5, given as the u-curves with the circles
/// across, are the frustum.
#[test]
fn rings_given_across_lines_on_a_cone_are_the_frustum() {
    let u = lines(10.0, 5.0, 20.0, &[0.0, 120.0, 240.0]);
    let b = made(&u, &[ring(10.0, 0.0, 0.0, 1.0), ring(5.0, 20.0, 0.0, 1.0)]).unwrap();
    is_frustum("frustum", &b, 10.0, 5.0, 20.0, [3, 2]);
}

/// Two circles with no lines, the second from 1 radian round and clockwise, and with one line,
/// at 30 degrees; as circles and as their NURBS twins.
#[test]
fn a_loft_of_rings_is_the_cylinder() {
    let start = 1.0_f64.to_degrees();
    for (case, of) in [
        ("circles", ring as fn(f64, f64, f64, f64) -> _),
        ("twins", twin),
    ] {
        let u = [of(10.0, 0.0, 0.0, 1.0), of(10.0, 20.0, start, -1.0)];
        let b = made(&u, &[]).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is_frustum(case, &b, 10.0, 10.0, 20.0, [3, 2]);
        let b = made(&u, &lines(10.0, 10.0, 20.0, &[30.0]))
            .unwrap_or_else(|e| panic!("{case}, one line: {e:?}"));
        is_frustum(&format!("{case}, one line"), &b, 10.0, 10.0, 20.0, [3, 2]);
    }
}

/// Large rings, 20 and twice the radius apart.
#[test]
fn lofts_of_large_rings_are_the_cylinder() {
    for r in [900.0, 2000.0, 5000.0] {
        for h in [20.0, 2.0 * r] {
            let u = [ring(r, 0.0, 0.0, 1.0), ring(r, h, 0.0, 1.0)];
            let b = made(&u, &[]).unwrap_or_else(|e| panic!("{r}, {h}: {e:?}"));
            is_frustum(&format!("{r}, {h}"), &b, r, r, h, [3, 2]);
        }
    }
}

/// The second circle's start a hair round from the first's: the line at 0 crosses it once,
/// though both its ends may be within the zone of the line.
#[test]
fn a_line_crossing_a_ring_a_hair_from_its_start_crosses_it_once() {
    for across in [&[][..], &[0.0], &[0.0, 90.0, 180.0, 270.0]] {
        for d in [1e-9_f64, 1e-7, 3e-6, 1e-5, 3e-5, 6e-4, 1e-2] {
            for d in [d, -d] {
                let u = [
                    ring(10.0, 0.0, 0.0, 1.0),
                    ring(10.0, 20.0, (d / 10.0).to_degrees(), 1.0),
                ];
                let case = format!("{} across, {d:e}", across.len());
                let b = made(&u, &lines(10.0, 10.0, 20.0, across))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                is_frustum(&case, &b, 10.0, 10.0, 20.0, [3, 2]);
            }
        }
    }
}

/// A circle and its apex with four lines: a cone, its rim, a seam to the apex and the apex's
/// collapsed edge.
#[test]
fn a_ring_and_its_apex_are_a_cone() {
    let u = [
        ring(10.0, 0.0, 0.0, 1.0),
        g0(CurveSource::Point(Point3::new(0.0, 0.0, 10.0))),
    ];
    let b = made(&u, &lines(10.0, 0.0, 10.0, &[0.0, 90.0, 180.0, 270.0])).unwrap();
    is_frustum("cone", &b, 10.0, 0.0, 10.0, [3, 2]);
}

/// A 30 by 20 rectangle with corners of radius `r`, at height `z`, from the middle of a side.
fn rounded(r: f64, z: f64) -> BoundaryCurve {
    let (x, y) = (15.0 - r, 10.0 - r);
    let p = |x: f64, y: f64| Point3::new(x, y, z);
    let l = |a: Point3, b: Point3| {
        PatchSide::new(
            Curve::Line(Line::new(a, b - a).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
    };
    let arc = |cx: f64, cy: f64, from: f64| {
        let f = Frame::new(p(cx, cy), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(from, from + 0.5 * PI).unwrap(),
        )
    };
    let sides = [
        l(p(0.0, -10.0), p(x, -10.0)),
        arc(x, -y, -0.5 * PI),
        l(p(15.0, -y), p(15.0, y)),
        arc(x, y, 0.0),
        l(p(x, 10.0), p(-x, 10.0)),
        arc(-x, y, 0.5 * PI),
        l(p(-15.0, y), p(-15.0, -y)),
        arc(-x, -y, PI),
        l(p(-x, -10.0), p(0.0, -10.0)),
    ];
    side(chain_side(&sides, &Document::default()).unwrap())
}

/// The upper rounded rectangle drawn from halfway along its other long side: its nearest point
/// to the lower one's start is its seam, and the two are the prism's wall again.
#[test]
fn a_rounded_rectangle_from_another_start_is_the_prisms_wall() {
    let CurveSource::Side(s) = rounded(5.0, 20.0).source else {
        panic!("a side")
    };
    let Curve::Nurbs(c) = &s.curve else {
        panic!("a chain")
    };
    let d = c.domain();
    // the loop is even about its middle, half its length from its start
    let mid = 0.5 * (d.min() + d.max());
    assert!((s.curve.point(mid) - Point3::new(0.0, 10.0, 20.0)).length() < 1e-9);
    let part = |a, b| PatchSide::new(s.curve.clone(), Extent1d::new(a, b).unwrap());
    let parts = [part(mid, d.max()), part(d.min(), mid)];
    let other = side(chain_side(&parts, &Document::default()).unwrap());
    let b = made(&[rounded(5.0, 0.0), other], &[]).unwrap();
    let got = area_of(&b);
    assert!((got - 20.0 * (60.0 + 10.0 * PI)).abs() < 1e-3, "{got}");
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.is_clean(), "{report:?}");
}

/// Two rounded rectangles 20 apart, with no lines and with one halfway along each long side:
/// 20 times the perimeter `100 - 8 r + 2 pi r`. The pin refuses the corners of 3 with the
/// lines and those of 0.5; the shape is as plain there.
#[test]
fn rounded_rectangles_are_their_prisms_wall() {
    let two = [-10.0, 10.0].map(|y| line(Point3::new(0.0, y, 0.0), Point3::new(0.0, y, 20.0)));
    for r in [5.0, 3.0, 0.5] {
        for across in [&[][..], &two] {
            let case = format!("{r}, {} across", across.len());
            let b = made(&[rounded(r, 0.0), rounded(r, 20.0)], across)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let want = 20.0 * (100.0 - 8.0 * r + 2.0 * PI * r);
            let got = area_of(&b);
            assert!((got - want).abs() < 1e-3, "{case}: {got}, not {want}");
            assert_eq!([b.edges().len(), b.vertices().len()], [3, 2], "{case}");
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{case}: {report:?}");
        }
    }
}

/// The wall of the circle of radius 10 over z in [`from`, `to`], its rims starting at 0 degrees.
fn pipe(from: f64, to: f64) -> Brep {
    let d = Document::default();
    let c = Segment::Circle {
        centre: Point2::ORIGIN,
        radius: 10.0,
        seam: UnitVec2::X,
        sense: Sense::Forward,
    };
    let c = Polycurve::new(vec![c], d.resolution()).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    with_cx(|cx| extrude_sheet(&c, &Frame::WORLD, span, cx))
        .unwrap()
        .body
}

fn rim(b: &Brep, z: f64) -> BoundaryCurve {
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
                (curve.point(t).z - z).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty(), "a rim at {z}");
    g0(CurveSource::Chain {
        body: b.clone(),
        edges,
    })
}

/// The tube between two pipes' rims is the cylinder between them.
#[test]
fn a_tube_between_two_pipe_rims_is_the_cylinder() {
    let (low, high) = (pipe(-10.0, 0.0), pipe(20.0, 30.0));
    let b = made(&[rim(&low, 0.0), rim(&high, 20.0)], &[]).unwrap();
    is_frustum("rims", &b, 10.0, 10.0, 20.0, [3, 2]);
}

/// A tube on a pipe's rim, its seam the line at `at` degrees: joined, two faces over the
/// cylinder from -10 to 20, open at its two ends only.
#[test]
fn a_tube_on_a_pipe_rim_joins_the_pipe() {
    let low = pipe(-10.0, 0.0);
    for at in [0.0, 90.0, 0.7, -0.35, 37.0] {
        let tube = made(
            &[rim(&low, 0.0), ring(10.0, 20.0, 0.0, 1.0)],
            &lines(10.0, 10.0, 20.0, &[at]),
        )
        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
        let b =
            with_cx(|cx| boundary_join(&low, &tube, cx)).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        assert_eq!(b.faces().len(), 2, "{at}");
        let (got, want) = (area_of(&b), 600.0 * PI);
        assert!((got - want).abs() < 2e-3, "{at}: {got}, not {want}");
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{at}: {report:?}");
    }
}

/// SolidCraft's `half_rings`: half circles at z = 0, 20 and 10, given in and out of order, with
/// the two lines across their ends, are the half cylinder `pi r h`.
#[test]
fn half_rings_given_out_of_order_are_the_half_cylinder() {
    let half = |z: f64| {
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
        side(PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(0.0, PI).unwrap(),
        ))
    };
    let across = [10.0, -10.0].map(|x| line(Point3::new(x, 0.0, 0.0), Point3::new(x, 0.0, 20.0)));
    for order in [[0.0, 10.0, 20.0], [0.0, 20.0, 10.0]] {
        let b = made(&order.map(half), &across).unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        let got = area_of(&b);
        assert!((got - 200.0 * PI).abs() < 1e-3, "{order:?}: {got}");
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{order:?}: {report:?}");
    }
}

/// What no tube is made of is refused naming its curves, the u-curves counted first: closed
/// curves both ways (a torus's network), a closed curve beside an open one, and a closed curve
/// or a curve across a tube held to the face beside it.
#[test]
fn closed_networks_that_are_not_built_are_refused_by_name() {
    let two = || [ring(10.0, 0.0, 0.0, 1.0), ring(12.0, 0.0, 0.0, 1.0)];
    let f = Frame::new(Point3::new(11.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let meridian = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
    let meridian = side(PatchSide::new(
        Curve::Circle(meridian),
        Extent1d::new(0.0, 2.0 * PI).unwrap(),
    ));
    let e = made(&two(), &[meridian]).unwrap_err();
    assert!(
        matches!(e, BridgeError::ClosedBothWays { u: 0, v: 2 }),
        "{e:?}"
    );
    let open = line(Point3::new(10.0, 0.0, 20.0), Point3::new(0.0, 10.0, 20.0));
    let e = made(&[ring(10.0, 0.0, 0.0, 1.0), open], &[]).unwrap_err();
    assert!(
        matches!(e, BridgeError::ClosedAndOpen { closed: 0, open: 1 }),
        "{e:?}"
    );
    let low = pipe(-10.0, 0.0);
    let mut held = rim(&low, 0.0);
    held.order = EndOrder::G1;
    let e = made(&[held, ring(10.0, 20.0, 0.0, 1.0)], &[]).unwrap_err();
    assert!(matches!(e, BridgeError::ClosedHeld { curve: 0 }), "{e:?}");
    let mut across = lines(10.0, 10.0, 20.0, &[0.0, 180.0]);
    across[1].order = EndOrder::G1;
    let e = made(
        &[ring(10.0, 0.0, 0.0, 1.0), ring(10.0, 20.0, 0.0, 1.0)],
        &across,
    )
    .unwrap_err();
    assert!(matches!(e, BridgeError::InnerHeld { curve: 3 }), "{e:?}");
}

/// A ring's distance from the tube through it is bounded within the zone wherever it starts,
/// on the seam or a hair either side of it (the pin's `curve_closed_face_gap_bound`: read at
/// both ends of the closed parameter, a piece across the seam was bounded by the tube's width).
#[test]
fn a_rings_gap_is_bounded_across_the_seam() {
    let u = [ring(10.0, 0.0, 0.0, 1.0), ring(10.0, 20.0, 0.0, 1.0)];
    let b = made(&u, &[]).unwrap();
    let f = b.faces().next().unwrap();
    for d in [0.0, 1e-9, -1e-9, 1e-5, -1e-5, 0.7, -0.7, 45.0] {
        for (form, r) in [
            ("circle", ring(10.0, 0.0, d, 1.0)),
            ("twin", twin(10.0, 0.0, d, 1.0)),
        ] {
            let CurveSource::Side(s) = r.source else {
                panic!("a side")
            };
            let gap = scx_surface::curve_surface_gap(
                &s.curve,
                &s.interval,
                f.surface(),
                scx_surface::Aim::near(zone()),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{form} at {d}: {e:?}"));
            assert!(gap.upper() <= 2.0 * zone(), "{form} at {d}: {gap:?}");
        }
    }
}
