// Written for solidcorex. Apache-2.0.
//! Boundary surfaces through two curves each way that run on past the corners
//! (`scx_surfacing::bridge::boundary_surface`, scx#4094). The surface is the one between the
//! crossings, whatever lies outside them, as the pin's `nurbs::network` has it.
//!
//! The areas are integrals written out here: over `z = xy/8` on a square of 8 the area is that of
//! `sqrt(1 + (x² + y²)/64)`, which the lines along its sides bound; the flat ones are elementary.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::{Bound, EndOrder, PatchError, PatchRefusal, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Flaw, Plane, Surface};
use scx_surfacing::bridge::{
    BoundaryCurve, BoundaryFace, BridgeError, CurveSource, boundary_surface,
};

/// The corners of `z = xy/8` over the square of 8.
const SADDLE: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [8.0, 0.0, 0.0],
    [8.0, 8.0, 8.0],
    [0.0, 8.0, 0.0],
];

/// A curve over its interval.
type Run = (Curve, Extent1d);

/// The line from `a` to `b`, `before` longer at its start and `after` at its end.
fn line(a: [f64; 3], b: [f64; 3], [before, after]: [f64; 2]) -> Run {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    let d = (b - a) * (1.0 / a.distance(b));
    let over = Extent1d::new(-before, a.distance(b) + after).unwrap();
    (Curve::Line(Line::new(a, d).unwrap()), over)
}

/// The arc in the plane z = 0 about `c` between two angles.
fn arc(c: [f64; 2], r: f64, from: f64, to: f64) -> Run {
    let f = Frame::new(Point3::new(c[0], c[1], 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    (Curve::Circle(c), Extent1d::new(from, to).unwrap())
}

/// The same curve run the other way.
fn back((c, over): &Run) -> Run {
    let over = Extent1d::new(-over.max(), -over.min()).unwrap();
    (c.clone().reversed(), over)
}

/// The same curve as a spline.
fn spline((c, over): &Run) -> Run {
    let n = c.nurbs_over(*over).unwrap();
    let over = n.domain();
    (Curve::Nurbs(Arc::new(n)), over)
}

fn given(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn side((c, over): &Run) -> BoundaryCurve {
    given(CurveSource::Side(PatchSide::new(c.clone(), *over)))
}

type Got = Result<(Brep, BoundaryFace), BridgeError>;

fn surface(us: &[BoundaryCurve], vs: &[BoundaryCurve], settings: &Settings) -> Got {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    boundary_surface(us, vs, &mut cx).map(|m| (m.body, m.faces))
}

fn through(us: [&Run; 2], vs: [&Run; 2]) -> Got {
    surface(&us.map(side), &vs.map(side), &Settings::new())
}

fn area_of(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let got = area(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop);
    got.unwrap().value
}

/// Clean by the full check, one edge a curve.
fn is_clean(what: &str, b: &Brep, edges: usize) {
    let real = |e: &scx_brep::Edge<'_>| !matches!(e.shape(), EdgeShape::Collapsed);
    assert_eq!(b.edges().filter(real).count(), edges, "{what}");
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean(), "{what}: {r:?}");
}

/// One face of the area `want`, clean by the full check, one edge a curve.
fn is_face(what: &str, got: Got, want: f64, edges: usize) -> BoundaryFace {
    let (b, made) = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = area_of(&b);
    assert!((found - want).abs() < 1e-6, "{what}: {found} vs {want}");
    is_clean(what, &b, edges);
    made
}

/// Every order and sense in which the two sides each way can be given.
fn every_way(us: &[Run; 2], vs: &[Run; 2]) -> Vec<(String, [Run; 2], [Run; 2])> {
    let mut out = Vec::new();
    for bits in 0..128_u32 {
        let on = |k: u32| bits >> k & 1 == 1;
        let turned = |r: &Run, k: u32| if on(k) { back(r) } else { r.clone() };
        let mut u = [turned(&us[0], 0), turned(&us[1], 1)];
        let mut v = [turned(&vs[0], 2), turned(&vs[1], 3)];
        if on(4) {
            u.reverse();
        }
        if on(5) {
            v.reverse();
        }
        if on(6) {
            core::mem::swap(&mut u, &mut v);
        }
        out.push((format!("way {bits:07b}"), u, v));
    }
    out
}

/// The four lines round `z = xy/8`, each longer by `past` of its own at its start and end.
fn saddle(past: [[f64; 2]; 4]) -> ([Run; 2], [Run; 2]) {
    let [a, b, c, d] = SADDLE;
    let [p, q, r, s] = past;
    (
        [line(a, b, p), line(d, c, q)],
        [line(a, d, r), line(b, c, s)],
    )
}

/// The area of `z = xy/8` over the square, by Simpson's rule.
fn saddle_area() -> f64 {
    let n = 200;
    let h = 8.0 / f64::from(n);
    let weight = |k: i32| match k {
        0 => 1.0,
        k if k == n => 1.0,
        k if k % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut sum = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            let (x, y) = (h * f64::from(i), h * f64::from(j));
            sum += weight(i) * weight(j) * (1.0 + (x * x + y * y) / 64.0).sqrt();
        }
    }
    sum * h * h / 9.0
}

/// Four lines drawn on past the corners by anything from just over the resolution to more than
/// twice their length, all of them or one, at both ends or one: the surface between the crossings.
#[test]
fn lines_drawn_past_the_corners_bound_the_surface_between_the_crossings() {
    let want = saddle_area();
    assert!((want - 81.9705).abs() < 1e-4, "{want}");
    for e in [0.0, 1.5e-5, 0.001, 0.6, 2.0, 18.0] {
        for k in 0..5 {
            for ends in [[e, e], [0.0, e], [e, 0.0]] {
                let past = core::array::from_fn(|i| if k == 4 || i == k { ends } else { [0.0; 2] });
                let (us, vs) = saddle(past);
                let what = format!("on by {ends:?}, side {k}");
                let made = is_face(&what, through(us.each_ref(), vs.each_ref()), want, 4);
                assert_eq!(made.basis, None, "{what}");
            }
        }
    }
}

/// The sides in any order and sense, each on by another length, as lines and as splines.
#[test]
fn sides_drawn_past_are_taken_in_any_order_and_sense() {
    let want = saddle_area();
    let (us, vs) = saddle([[0.6, 3.0], [0.0, 1.0], [2.0, 0.0], [0.25, 18.0]]);
    let splines = (us.each_ref().map(spline), vs.each_ref().map(spline));
    for (kind, (us, vs)) in [("lines", (us, vs)), ("splines", splines)] {
        for (way, u, v) in every_way(&us, &vs) {
            let got = through(u.each_ref(), v.each_ref());
            is_face(&format!("{kind}, {way}"), got, want, 4);
        }
    }
}

/// The square of 8 whose first side is the arc of radius 5 through its two corners, bulging out:
/// 64 and the segment under the chord of 8. Then a quarter turn that leaves one side along it, at
/// (10, 0): 50 and a quarter of the disc of 5. The two that touch there have no crossing that is
/// proved the only one.
#[test]
fn curved_sides_drawn_past_the_corners_bound_the_flat_face_between() {
    let low = fmath::atan2(-3.0, 4.0);
    let segment = 25.0 * fmath::asin(0.8) - 12.0;
    let z = |x: f64, y: f64| [x, y, 0.0];
    for e in [0.0, 0.1, 0.5, 1.0] {
        let us = [
            arc([4.0, 3.0], 5.0, -core::f64::consts::PI - low - e, low + e),
            line(z(0.0, 8.0), z(8.0, 8.0), [e, 0.0]),
        ];
        let vs = [
            line(z(0.0, 0.0), z(0.0, 8.0), [e, e]),
            line(z(8.0, 0.0), z(8.0, 8.0), [0.0, e]),
        ];
        for (kind, us) in [("arc", us.clone()), ("spline", us.each_ref().map(spline))] {
            let what = format!("{kind} on by {e}");
            let got = through(us.each_ref(), vs.each_ref());
            is_face(&what, got, 64.0 + segment, 4);
        }
    }
    for e in [0.0, 0.3, 2.0] {
        let us = [
            line(z(0.0, 0.0), z(10.0, 0.0), [e, e]),
            line(z(15.0, 5.0), z(0.0, 5.0), [e, e]),
        ];
        let vs = [
            arc([10.0, 5.0], 5.0, -FRAC_PI_2 - e / 5.0, e / 5.0),
            line(z(0.0, 5.0), z(0.0, 0.0), [e, e]),
        ];
        let got = through(us.each_ref(), vs.each_ref());
        is_face(
            &format!("touching, on by {e}"),
            got,
            50.0 + 25.0 * FRAC_PI_4,
            4,
        );
    }
}

/// Three sides and an apex, the two through it drawn on past it: the triangle.
#[test]
fn sides_drawn_past_an_apex_end_there() {
    let (top, a, b) = ([0.0, 0.0, 3.0], [8.0, 0.0, 0.0], [8.0, 8.0, 0.0]);
    let want = 0.5 * 8.0 * 73.0_f64.sqrt();
    for e in [0.0, 0.6, 3.0] {
        let us = [
            given(CurveSource::Point(Point3::from_array(top))),
            side(&line(a, b, [e, e])),
        ];
        let vs = [line(top, a, [e, e]), line(top, b, [e, e])];
        let got = surface(&us, &vs.each_ref().map(side), &Settings::new());
        is_face(&format!("apex, on by {e}"), got, want, 3);
    }
}

/// The first side held tangent to a flat sheet at the far side of it, the others drawn on.
#[test]
fn sides_drawn_past_a_held_one_end_there() {
    let doc = Document::default();
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let bounds = Bound::Box(Extent2d::from_bounds(0.0, -8.0, 8.0, 0.0).unwrap());
    let sheet = scx_make::face(
        &Surface::Plane(Plane::new(f)),
        &bounds,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let on_x = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        curve
            .point(interval.mid())
            .distance(Point3::new(4.0, 0.0, 0.0))
            < 1e-9
    };
    let edge = sheet.edges().find(on_x).unwrap().id();
    let held = BoundaryCurve {
        source: CurveSource::Edge { body: sheet, edge },
        order: EndOrder::G1,
        strength: None,
    };
    // the arcs leave the sheet along it, about a centre 10 above
    let (sin, cos) = (fmath::sin(0.8), fmath::cos(0.8));
    let arc_at = |x: f64, e: f64| {
        let f = Frame::new(Point3::new(x, 0.0, 10.0), Vec3::X, -Vec3::Z).unwrap();
        let c = Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
        let over = Extent1d::new(-e / 10.0, 0.8 + e / 10.0).unwrap();
        side(&(Curve::Circle(c), over))
    };
    let area_at = |e: f64| {
        let far = |x: f64| [x, 10.0 * sin, 10.0 - 10.0 * cos];
        let far = side(&line(far(0.0), far(8.0), [e, e]));
        let across = [arc_at(0.0, e), arc_at(8.0, e)];
        let got = surface(&[held.clone(), far], &across, &Settings::new());
        area_of(&got.unwrap_or_else(|x| panic!("on by {e}: {x:?}")).0)
    };
    let want = area_at(0.0);
    assert!((want - 64.0).abs() < 1e-3, "{want}");
    for e in [0.001, 0.6, 5.0] {
        let got = area_at(e);
        assert!((got - want).abs() < 1e-6, "on by {e}: {got} vs {want}");
    }
}

/// A side above the others: built up to the resolution, refused past it with how far apart the
/// two are, however far they run on.
#[test]
fn sides_that_pass_each_other_are_refused_with_their_gap() {
    let z = |x: f64, y: f64, z: f64| [x, y, z];
    for e in [1.0, 18.0] {
        for (up, builds) in [
            (9.9e-6, true),
            (1.01e-5, false),
            (0.001, false),
            (0.5, false),
        ] {
            let us = [
                line(z(0.0, 0.0, 0.0), z(8.0, 0.0, 0.0), [e, e]),
                line(z(0.0, 8.0, 0.0), z(8.0, 8.0, 0.0), [e, e]),
            ];
            let vs = [
                line(z(0.0, 0.0, 0.0), z(0.0, 8.0, 0.0), [e, e]),
                line(z(8.0, 0.0, up), z(8.0, 8.0, up), [e, e]),
            ];
            let got = through(us.each_ref(), vs.each_ref());
            if builds {
                is_face(&format!("{up} above"), got, 64.0, 4);
                continue;
            }
            let Err(BridgeError::Miss { a, b: 3, gap }) = got else {
                panic!("{up} above: {got:?}");
            };
            assert!(a < 2, "{up} above: {a}");
            assert!((gap.mm() - up).abs() < 1e-9, "{up} above: {gap:?}");
        }
    }
}

/// Two sides without one crossing are refused by name: an arc that crosses a side twice, the ends
/// of both far from either crossing; two sides along one line; three through one point.
#[test]
fn sides_without_one_crossing_are_refused_by_name() {
    let z = |x: f64, y: f64| [x, y, 0.0];
    let on = [1.0, 1.0];
    let twice = (
        [
            arc([4.0, 0.0], 5.0, 0.1, 3.0),
            line(z(3.0, 0.0), z(10.0, 3.5), on),
        ],
        [
            line(z(4.0, -1.0), z(4.0, 7.0), on),
            line(z(-3.0, 2.0), z(12.0, 2.0), on),
        ],
    );
    let together = (
        [
            line(z(0.0, 0.0), z(8.0, 0.0), on),
            line(z(0.0, 0.0), z(8.0, 8.0), on),
        ],
        [
            line(z(0.0, 0.0), z(9.0, 0.0), on),
            line(z(8.0, 0.0), z(8.0, 8.0), on),
        ],
    );
    let at_one = (
        [
            line(z(0.0, 0.0), z(8.0, 0.0), on),
            line(z(0.0, 0.0), z(8.0, 8.0), on),
        ],
        [
            line(z(0.0, 0.0), z(0.0, 8.0), on),
            line(z(8.0, 0.0), z(8.0, 8.0), on),
        ],
    );
    let refusal = |(us, vs): &([Run; 2], [Run; 2])| match through(us.each_ref(), vs.each_ref()) {
        Err(BridgeError::Patch(PatchError::Refused(why))) => why,
        other => panic!("{other:?}"),
    };
    let found = refusal(&twice);
    assert!(
        matches!(
            found,
            PatchRefusal::Crossings {
                u: 0,
                v: 1,
                count: 2
            }
        ),
        "{found:?}"
    );
    let found = refusal(&together);
    assert!(
        matches!(found, PatchRefusal::Touching { u: 0, v: 0 }),
        "{found:?}"
    );
    let found = refusal(&at_one);
    assert!(matches!(found, PatchRefusal::Order(2)), "{found:?}");
}

/// The search for the crossings is paid for: what it was charged is enough, one unit less is not,
/// and a stop ends it. A gap that is told is paid for too.
#[test]
fn looking_for_the_crossings_is_charged_and_can_be_stopped() {
    let run = |sides: &([Run; 2], [Run; 2]), grant: u64, stopped: bool| {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(grant);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (us, vs) = (sides.0.each_ref().map(side), sides.1.each_ref().map(side));
        let got = boundary_surface(&us, &vs, &mut cx).map(|m| area_of(&m.body));
        (got, scratch.charged())
    };
    let crossing = saddle([[1.0; 2]; 4]);
    let mut missing = saddle([[1.0; 2]; 4]);
    missing.1[1] = line([8.0, 0.0, 0.5], [8.0, 8.0, 8.5], [1.0; 2]);
    for (what, sides, builds) in [("crossing", crossing, true), ("missing", missing, false)] {
        let (got, used) = run(&sides, u64::MAX, false);
        assert_eq!(got.is_ok(), builds, "{what}: {got:?}");
        assert!(used > 0, "{what}");
        let (got, again) = run(&sides, used, false);
        assert_eq!((got.is_ok(), again), (builds, used), "{what}: {got:?}");
        for grant in [0, used / 2, used - 1] {
            let (got, _) = run(&sides, grant, false);
            let kind = got.as_ref().err().map(BridgeError::kind);
            assert_eq!(kind, Some(ErrorKind::Exhausted), "{what}, {grant}: {got:?}");
        }
        let (got, _) = run(&sides, u64::MAX, true);
        assert!(
            matches!(got, Err(BridgeError::Stopped(_))),
            "{what}: {got:?}"
        );
    }
}

/// A spline through an apex is not proved to come back to it nowhere: that is on record.
#[test]
fn a_crossing_that_is_not_proved_the_only_one_is_on_record() {
    let (top, a, b) = ([0.0, 0.0, 3.0], [8.0, 0.0, 0.0], [8.0, 8.0, 0.0]);
    let us = [
        given(CurveSource::Point(Point3::from_array(top))),
        side(&line(a, b, [1.0; 2])),
    ];
    let vs = [a, b].map(|to| side(&spline(&line(top, to, [1.0; 2]))));
    let got = surface(&us, &vs, &Settings::new());
    let made = is_face("splines through an apex", got, 4.0 * 73.0_f64.sqrt(), 3);
    let owed = Some(Basis::Sampled {
        owed: Owed::InnerMeetings,
    });
    assert_eq!(made.basis, owed);
}

/// The sides of the parallelogram on `a` and `b` from the origin, the two at the origin on past it
/// by `d` and every other end by 0.1; as lines and as splines.
fn sheared(a: [f64; 2], b: [f64; 2], d: f64) -> [(&'static str, [Run; 2], [Run; 2]); 2] {
    let at = |i: f64, j: f64| [i * a[0] + j * b[0], i * a[1] + j * b[1], 0.0];
    let us = [
        line(at(0.0, 0.0), at(1.0, 0.0), [d, 0.1]),
        line(at(0.0, 1.0), at(1.0, 1.0), [0.1; 2]),
    ];
    let vs = [
        line(at(0.0, 0.0), at(0.0, 1.0), [d, 0.1]),
        line(at(1.0, 0.0), at(1.0, 1.0), [0.1; 2]),
    ];
    let splines = (us.each_ref().map(spline), vs.each_ref().map(spline));
    [("lines", us, vs), ("splines", splines.0, splines.1)]
}

/// Two sides that both start within the resolution of their crossing. Where the two starts are
/// within it of each other they stay, and else both sides are cut at the crossing. Either way the
/// area is one in all 128 orders and senses, the families exchanged among them. At right angles
/// the starts part at `d` = 7.07e-6; at 30 degrees never below the resolution; where the sides
/// open by 150 degrees, at 5.18e-6.
#[test]
fn near_ends_that_disagree_are_cut_at_the_crossing_in_every_order() {
    let half = 3.0_f64.sqrt() / 2.0;
    let long = |[x, y]: [f64; 2]| fmath::hypot(x, y);
    for (what, a, b, parts) in [
        ("square on", [8.0, 0.0], [0.0, 80.0], 7.071e-6),
        ("30 degrees", [8.0, 0.0], [8.0 * half, 4.0], 1e-5),
        ("150 degrees", [8.0, 0.0], [-8.0 * half, 4.0], 5.176e-6),
    ] {
        let exact = a[0] * b[1];
        for d in [
            0.0, 4e-6, 5.1e-6, 5.2e-6, 7e-6, 7.1e-6, 8e-6, 9.9e-6, 1.01e-5, 0.1,
        ] {
            for (kind, us, vs) in sheared(a, b, d) {
                // the corner lies half way between the two starts
                let want = if d < parts {
                    exact + 0.25 * d * (long(a) + long(b)) * b[1] / long(b)
                } else {
                    exact
                };
                for (way, u, v) in every_way(&us, &vs) {
                    let what = format!("{what}, {kind}, on by {d:e}, {way}");
                    let (body, _) = through(u.each_ref(), v.each_ref())
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let found = area_of(&body);
                    assert!((found - want).abs() < 1e-8, "{what}: {found} vs {want}");
                    is_clean(&what, &body, 4);
                }
            }
        }
    }
}

/// A strip 8 long is refused by name in every order and sense where the health check finds its two
/// sides to overlap, at the widths here between one resolution and two. Above two it builds and
/// passes. One narrower than the resolution is refused too, by whatever name.
#[test]
fn a_strip_whose_sides_the_check_finds_to_overlap_is_refused_by_name() {
    for (width, narrow) in [
        (0.99e-5, None),
        (1.01e-5, Some(true)),
        (1.3e-5, Some(true)),
        (1.5e-5, Some(true)),
        (1.99e-5, Some(true)),
        (2.01e-5, Some(false)),
        (3e-5, Some(false)),
    ] {
        for d in [0.0, 7.1e-6, 9.9e-6, 1.01e-5, 0.1] {
            for (kind, us, vs) in sheared([width, 0.0], [0.0, 8.0], d) {
                for (way, u, v) in every_way(&us, &vs) {
                    let what = format!("{width:e} wide, {kind}, on by {d:e}, {way}");
                    let got = through(u.each_ref(), v.each_ref());
                    match narrow {
                        None => assert!(got.is_err(), "{what}"),
                        Some(false) => {
                            let found = area_of(&got.as_ref().unwrap().0);
                            assert!((found - 8.0 * width).abs() < 1e-11, "{what}: {found}");
                            is_face(&what, got, 8.0 * width, 4);
                        }
                        Some(true) => {
                            let Err(e @ BridgeError::Unfit { flaw }) = got else {
                                panic!("{what}: {got:?}");
                            };
                            assert!(matches!(flaw, Flaw::SidesOverlap { .. }), "{what}");
                            assert_eq!(e.kind(), ErrorKind::Refused);
                            assert!(e.to_string().contains("two sides"), "{e}");
                        }
                    }
                }
            }
        }
    }
}

/// A line through the foot of an arc by less than the resolution crosses it twice, and between
/// the two roots the curves stay within it: one run, so one corner, the same in every order. Past
/// the resolution they are two and refused.
#[test]
fn two_roots_in_one_run_within_the_resolution_are_one_corner() {
    let z = |x: f64, y: f64| [x, y, 0.0];
    for (h, one) in [(0.0, true), (9.9e-6, true), (1.01e-5, false)] {
        let us = [
            line(z(0.0, h), z(10.0, h), [0.2; 2]),
            line(z(15.0, 5.0), z(0.0, 5.0), [0.2; 2]),
        ];
        let vs = [
            arc([10.0, 5.0], 5.0, -FRAC_PI_2 - 0.2, 0.2),
            line(z(0.0, 5.0), z(0.0, 0.0), [0.2; 2]),
        ];
        let splines = (us.each_ref().map(spline), vs.each_ref().map(spline));
        for (kind, us, vs) in [("arc", us, vs), ("splines", splines.0, splines.1)] {
            for (way, u, v) in every_way(&us, &vs) {
                let what = format!("{kind} {h:e} up, {way}");
                let got = through(u.each_ref(), v.each_ref());
                if one {
                    // the line higher by `h` over the 10 of its length
                    is_face(&what, got, 50.0 + 25.0 * FRAC_PI_4 - 10.0 * h, 4);
                    continue;
                }
                assert!(
                    matches!(
                        got,
                        Err(BridgeError::Patch(PatchError::Refused(
                            PatchRefusal::Crossings { count: 2, .. }
                        )))
                    ),
                    "{what}: {got:?}"
                );
            }
        }
    }
}
