// Written for solidcorex. Apache-2.0.
//! A bore off a disc's centre, both upper rims rounded, the two rounds crossing at the thin wall in a
//! ridge (#3604). The bore's seam runs down its round. Where it starts a little past the place the two
//! rails cross at, its end stands on the top, outside the disc's rail by a hair `e` and only `e^2` over
//! the disc's round, within the coincidence; the seam goes through that round about `e / 2` on, in the
//! ridge. The crossing was read as the seam's end, the ridge was not parted there, and the bore's round
//! was a loop that does not close (`pcurve_loop_winds`). The blend then named 0.3, the size at which the
//! two rounds no longer cross, as the one that fits.
//!
//! The volumes are integrated here, over the depth: the disc's circle less what the bore's takes of it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, CreaseError, InsertError, Size, blend};
use scx_boolean::{
    BooleanDefect, BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, boolean,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, LoopRecord,
    Shell, ShellId, UseGeom, VertexId, VertexRecord, Voids,
};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::Turn;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{mm, vol, with_cx};

/// The disc's radius and height, and the bore's radius.
const DISC: f64 = 15.0;
const HIGH: f64 = 5.0;
const BORE: f64 = 5.0;

/// The disc's radius and height, and the bore's radius: the part most tests here ask about.
const PART: [f64; 3] = [DISC, HIGH, BORE];

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The direction at `degrees` from +x toward +y of `place`.
fn way(place: &Frame, degrees: f64) -> Vec3 {
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    Vec3::from(place.x()) * c + Vec3::from(place.y()) * s
}

/// The point `x` along the frame's x axis and `z` over it.
fn at(place: &Frame, x: f64, z: f64) -> Point3 {
    place.origin() + Vec3::from(place.x()) * x + Vec3::from(place.z()) * z
}

/// The disc on `place` with the bore through it `d` off its axis, the seams at the angles `seams` about
/// their own axes.
fn bored(place: &Frame, d: f64, seams: [f64; 2]) -> Brep {
    bored_of(PART, place, d, seams)
}

/// [`bored`] for a part of other sizes.
fn bored_of([disc, high, bore]: [f64; 3], place: &Frame, d: f64, seams: [f64; 2]) -> Brep {
    let post = |x: f64, [low, top]: [f64; 2], r: f64, seam: f64| {
        let f = Frame::new(at(place, x, low), Vec3::from(place.z()), way(place, seam)).unwrap();
        with_cx(|cx| {
            scx_make::cylinder(&f, mm(r), mm(top - low), cx)
                .unwrap()
                .body
        })
    };
    let disc = post(0.0, [0.0, high], disc, seams[0]);
    let hole = post(d, [-1.0, high + 1.0], bore, seams[1]);
    crate::sc::cut(&disc, &hole)
}

/// The angles about the disc's and the bore's axis, in degrees, at which the rails of the rounds `r` cross.
fn crossing(d: f64, r: [f64; 2]) -> [f64; 2] {
    crossing_of(PART, d, r)
}

/// [`crossing`] for a part of other sizes.
fn crossing_of([disc, _, bore]: [f64; 3], d: f64, r: [f64; 2]) -> [f64; 2] {
    let (a, b) = (disc - r[0], bore + r[1]);
    let x = (d * d + a * a - b * b) / (2.0 * d);
    let y = (a * a - x * x).sqrt();
    [
        fmath::atan2(y, x).to_degrees(),
        fmath::atan2(y, x - d).to_degrees(),
    ]
}

/// The area two circles of radii `a` and `b`, `d` apart, have in common.
fn shared(a: f64, b: f64, d: f64) -> f64 {
    if d <= a - b {
        return PI * b * b;
    }
    let cap = |r: f64, x: f64| {
        let c = (x / r).clamp(-1.0, 1.0);
        r * r * (fmath::acos(c) - c * (1.0 - c * c).sqrt())
    };
    let x = (d * d + a * a - b * b) / (2.0 * d);
    cap(a, x) + cap(b, d - x)
}

/// How far a round of radius `r` stands inside its rim at the depth `h`.
fn inset(r: f64, h: f64) -> f64 {
    if h >= r {
        0.0
    } else {
        r - (h * (2.0 * r - h)).sqrt()
    }
}

/// The volume of the bored disc under the rounds `r`, by Simpson's rule over the depth. The insets
/// begin as the root of the depth, so the first piece runs over its square; the pieces end where a
/// round does and where the bore's circle comes free of the disc's.
fn volume(d: f64, r: [f64; 2]) -> f64 {
    volume_of(PART, d, r)
}

/// [`volume`] for a part of other sizes.
fn volume_of([wide, tall, hole]: [f64; 3], d: f64, r: [f64; 2]) -> f64 {
    let [a, b] = [0, 1].map(|i| move |h: f64| inset(r[i], h));
    let area = |h: f64| {
        let (disc, bore) = (wide - a(h), hole + b(h));
        PI * disc * disc - shared(disc, bore, d)
    };
    let most = r[0].max(r[1]);
    let free = |h: f64| a(h) + b(h) <= wide - hole - d;
    let (mut low, mut high) = (0.0, most);
    for _ in 0..200 {
        let mid = 0.5 * (low + high);
        if free(mid) { high = mid } else { low = mid }
    }
    let mut ends = [0.0, high, r[0], r[1], most];
    ends.sort_by(f64::total_cmp);
    let simpson = |f: &dyn Fn(f64) -> f64, low: f64, high: f64| {
        let n = 4000;
        let step = (high - low) / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * f(low + step * f64::from(i))
            })
            .sum::<f64>()
            * step
            / 3.0
    };
    let top: f64 = ends
        .windows(2)
        .map(|e| simpson(&|x| area(x * x) * 2.0 * x, e[0].sqrt(), e[1].sqrt()))
        .sum();
    top + area(most) * (tall - most)
}

/// [`rims_of`] for the part most tests ask about.
fn rims(b: &Brep, place: &Frame, d: f64) -> [EdgeId; 2] {
    rims_of(PART, b, place, d)
}

/// The rims in the plane of the top: the disc's, then the bore's.
fn rims_of([disc, high, bore]: [f64; 3], b: &Brep, place: &Frame, d: f64) -> [EdgeId; 2] {
    [(0.0, disc), (d, bore)].map(|(x, r)| {
        let centre = at(place, x, high);
        let on = |p: Point3| (p.distance(centre) - r).abs() < 1e-7;
        b.edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                [0.0, 0.2, 0.55, 0.9]
                    .iter()
                    .all(|k| on(curve.point(interval.min() + k * interval.length())))
            })
            .unwrap()
            .id()
    })
}

/// A solid the full check finds nothing on, of the volume `want`. The two rounds' own pair may be left
/// undecided beside the crossing: that is the check's, whatever built the body (#649).
fn holds(case: &str, b: &Brep, want: f64) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    let got = vol(b);
    assert!((got - want).abs() < 1e-5, "{case}: {got}, not {want}");
}

/// Both rims rounded in one call, the seams at `seams`.
fn check_rounds(place: &Frame, d: f64, r: [f64; 2], seams: [f64; 2], want: f64) {
    check_rounds_of(PART, place, d, r, seams, want);
}

/// [`check_rounds`] for a part of other sizes.
fn check_rounds_of(part: [f64; 3], place: &Frame, d: f64, r: [f64; 2], seams: [f64; 2], want: f64) {
    let body = bored_of(part, place, d, seams);
    let asks: Vec<BlendAsk> = rims_of(part, &body, place, d)
        .into_iter()
        .zip(r)
        .map(|(rim, r)| BlendAsk {
            edges: vec![rim],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    for proofs in BOTH {
        let case = format!("{d}, rounds {r:?}, seams {seams:?}, {proofs:?}");
        let out = in_mode(proofs, |cx| blend(&body, &asks, cx))
            .unwrap_or_else(|e| panic!("{case}: {e}"))
            .done
            .body;
        holds(&case, &out, want);
    }
}

/// The volume above is the one the issue gives for the seam at 180 degrees, and at no round it is the
/// plain one.
#[test]
fn the_volumes_asked_for() {
    let plain = PI * (DISC * DISC - BORE * BORE) * HIGH;
    assert!((volume(9.4, [0.0; 2]) - plain).abs() < 1e-9);
    assert!((volume(9.4, [0.5; 2]) - 3_134.863_600).abs() < 1e-6);
}

/// The bore's seam from 0.1 degrees short of the crossing, 0.01 mm along the rail, to 0.1 past it, on
/// either side of the disc.
#[test]
fn the_bores_seam_starts_just_past_the_crossing() {
    let (d, r) = (9.4, [0.5; 2]);
    let ([_, v], want) = (crossing(d, r), volume(d, r));
    for off in [-0.112, -0.1, -0.05, -0.01, -0.003, 0.0, 0.01, 0.1] {
        for side in [1.0, -1.0] {
            check_rounds(&place(), d, r, [180.0, side * (v + off)], want);
        }
    }
}

/// A solid is always welcome. Only the exact refusal at this seam, if any, may stand instead.
#[derive(Clone, Copy)]
enum Expected {
    Solid,
    Section,
    Short,
    Winding,
    /// Whatever the cause, told at both seams.
    Seams,
}

/// Both orders. Check the original rim and the start of its seam on the input as well
/// as the Boolean's typed cause. A refusal by size would lose all three. Returns how many of the four
/// calls built the solid.
fn near_crossing(frame: &Frame, seams: [f64; 2], nearest: usize, expected: [Expected; 2]) -> usize {
    let mut built = 0;
    let d = 9.4;
    let want = volume(d, [0.5; 2]);
    let body = bored(frame, d, seams);
    let edges = rims(&body, frame, d);
    for order in [[0, 1], [1, 0]] {
        let asks = order.map(|i| BlendAsk {
            edges: vec![edges[i]],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        });
        for (proofs, expect) in BOTH.into_iter().zip(expected) {
            let case = format!("{:?}, {seams:?}, {order:?}, {proofs:?}", frame.origin());
            match in_mode(proofs, |cx| blend(&body, &asks, cx)) {
                Ok(out) => {
                    let b = &out.done.body;
                    holds(&case, b, want);
                    built += 1;
                    // The cuts can be in a different order from the asks. Check which
                    // torus each picked edge made as well as which ask owns it.
                    for (ask, i) in order.into_iter().enumerate() {
                        let major = [DISC - 0.5, BORE + 0.5][i];
                        assert!(
                            out.made.iter().any(|m| {
                                m.ask() == ask
                                    && m.edge() == edges[i]
                                    && matches!(b.face(m.face()).unwrap().surface(),
                                    Surface::Torus(t) if (t.major().mm() - major).abs() < 1e-8)
                            }),
                            "{case}: missing round on {}",
                            edges[i]
                        );
                    }
                }
                Err(
                    ref e @ InsertError::Crease {
                        cause:
                            CreaseError::RidgeSeam {
                                edge,
                                vertex,
                                other,
                                ref cause,
                            },
                        ..
                    },
                ) => {
                    assert_eq!(edge, edges[nearest], "{case}: {e}");
                    assert_eq!(body.edge(edge).unwrap().ends(), [vertex; 2], "{case}");
                    assert_eq!(e.kind(), cause.kind(), "{case}");
                    assert!(
                        matches!(
                            (expect, &**cause),
                            (
                                Expected::Section,
                                BooleanError::Unsupported(BooleanUnsupported::SsiPair { .. })
                            ) | (
                                Expected::Short,
                                BooleanError::Refused(BooleanRefusal::ShorterThanResolution)
                            ) | (
                                Expected::Winding,
                                BooleanError::Defect(BooleanDefect::Loops {
                                    cause: "pcurve_loop_winds",
                                    ..
                                })
                            ) | (Expected::Seams, _)
                        ),
                        "{case}: {e}"
                    );
                    let message = e.to_string();
                    if matches!(expect, Expected::Short | Expected::Seams) {
                        let (rim, start) = other.unwrap();
                        assert_eq!(rim, edges[1 - nearest], "{case}: {e}");
                        assert_eq!(body.edge(rim).unwrap().ends(), [start; 2], "{case}");
                        assert!(
                            message.contains(&rim.to_string())
                                && message.contains(&start.to_string()),
                            "{case}: {e}"
                        );
                    }
                    assert!(
                        message.contains("seam") && message.contains(&edge.to_string()),
                        "{case}: {e}"
                    );
                }
                Err(e) => panic!("{case}: {e}"),
            }
        }
    }
    built
}

fn placements() -> [Frame; 2] {
    [
        place(),
        Frame::new(
            Point3::new(4000.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(1.0, 0.2, 0.1),
        )
        .unwrap(),
    ]
}

/// #4243: the intersection can be uncertified at the end of the seam. A sampled
/// intersection that built there must still build.
#[test]
fn one_seam_just_short_of_the_crossing() {
    let [u, v] = crossing(9.4, [0.5; 2]);
    for frame in placements() {
        for delta in [1e-7_f64, 3e-7] {
            let a = delta.to_degrees();
            near_crossing(
                &frame,
                [u - a, 180.0],
                0,
                [Expected::Solid, Expected::Section],
            );
            near_crossing(
                &frame,
                [180.0, v - a],
                1,
                [Expected::Solid, Expected::Section],
            );
        }
    }
}

/// #3604: with the disc's seam alone 3e-6 rad short, the disc first was refused in both modes. The bore
/// goes first there. At 2e-6 the order asked is kept, and the bore first is refused in Prove.
#[test]
fn either_rim_first_beside_the_crossing() {
    let [u, v] = crossing(9.4, [0.5; 2]);
    let a = 3e-6_f64.to_degrees();
    for frame in placements() {
        near_crossing(&frame, [u - a, 180.0], 0, [Expected::Solid; 2]);
        near_crossing(&frame, [180.0, v - a], 1, [Expected::Solid; 2]);
        // both near: the order asked is kept, and the bore first builds
        let built = near_crossing(&frame, [u - a, v - 3.0 * a], 0, [Expected::Seams; 2]);
        assert!(built >= 2, "{built}");
        near_crossing(&frame, [u - a, -v + a], 1, [Expected::Solid; 2]);
    }
    for (delta, prove) in [(2e-6_f64, Expected::Section), (5e-6, Expected::Solid)] {
        let seams = [u - delta.to_degrees(), 180.0];
        near_crossing(&place(), seams, 0, [Expected::Solid, prove]);
    }
}

/// Both seams beside the same crossing and beside opposite crossings. The bore's rail
/// is shorter, so the same angle leaves its seam nearer.
#[test]
fn two_seams_within_a_thousandth_of_a_degree() {
    let [u, v] = crossing(9.4, [0.5; 2]);
    for frame in placements() {
        let a = 1e-7_f64.to_degrees();
        near_crossing(
            &frame,
            [u - a, v - a],
            1,
            [Expected::Solid, Expected::Section],
        );
        let a = 3e-7_f64.to_degrees();
        near_crossing(
            &frame,
            [u - a, -v + a],
            1,
            [Expected::Solid, Expected::Section],
        );
        let a = 3e-6_f64.to_degrees();
        near_crossing(&frame, [u - a, v - a], 1, [Expected::Section; 2]);
    }
    let a = 1e-5_f64.to_degrees();
    let [here, far] = placements();
    near_crossing(&here, [u - a, v - a], 1, [Expected::Solid; 2]);
    near_crossing(&far, [u - a, v - a], 1, [Expected::Section; 2]);
    near_crossing(&far, [u - a, -v + a], 1, [Expected::Section; 2]);
}

/// The same side of both rails, turned and four metres away (#4243). In Sample
/// the cut still named 0.3 here even when Prove named the seam.
#[test]
fn two_seams_just_short_on_a_turned_disc() {
    let [u, v] = crossing(9.4, [0.5; 2]);
    let a = 9e-6_f64.to_degrees();
    let [_, far] = placements();
    near_crossing(
        &far,
        [u - a, v - a],
        1,
        [Expected::Short, Expected::Section],
    );
}

/// Both seams beside one crossing. A loop on the first round that winds round its seam, or a span no
/// sample decides, is told at the two seams with its own kind, and no size is named. The order asked is
/// kept, and the least number of the four calls that build is held.
#[test]
fn the_winding_loop_is_not_a_size_limit() {
    let [u, v] = crossing(9.4, [0.5; 2]);
    for (delta, expected, least) in [
        (2.5e-6_f64, [Expected::Section, Expected::Seams], 1),
        (4.5e-6, [Expected::Seams; 2], 2),
        (4.8e-6, [Expected::Seams; 2], 0),
        (1.5e-5, [Expected::Winding; 2], 2),
    ] {
        let a = delta.to_degrees();
        let built = near_crossing(&place(), [u - a, v - a], 1, expected);
        assert!(built >= least, "{delta:e}: {built}");
    }
}

/// The order asked is kept where it is not known to be the worse one (#4589). Each of these is built as it is
/// asked, and refused with the other rim cut first.
#[test]
fn an_order_that_builds_is_not_changed() {
    let [home, far] = placements();
    for (frame, d, r, [s, t], order) in [
        (&home, 9.4, 0.9, [2.2387e-6, f64::NAN], [1, 0]),
        (&far, 9.4, 0.5, [4.8e-6, 4.8e-6], [1, 0]),
        (&home, 9.0, 0.7, [3e-6, 9e-6], [0, 1]),
    ] {
        let [u, v] = crossing(d, [r; 2]);
        let bore = if t.is_nan() {
            180.0
        } else {
            v - t.to_degrees()
        };
        let body = bored(frame, d, [u - s.to_degrees(), bore]);
        let edges = rims(&body, frame, d);
        let asks = order.map(|i| BlendAsk {
            edges: vec![edges[i]],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        for proofs in BOTH {
            let case = format!("{d}, {r}, {s:e}, {t:e}, {order:?}, {proofs:?}");
            let out = in_mode(proofs, |cx| blend(&body, &asks, cx))
                .unwrap_or_else(|e| panic!("{case}: {e}"));
            holds(&case, &out.done.body, volume(d, [r; 2]));
        }
    }
}

/// A budget that ends in either cut, and a stop, come out as what they are beside the crossing too: never as
/// a refusal at the seam or a size that fits. With the whole of the work granted the solid is built.
#[test]
fn a_spent_budget_beside_the_crossing_is_no_refusal_at_the_seam() {
    let [u, _] = crossing(9.4, [0.5; 2]);
    let body = bored(&place(), 9.4, [u - 3e-6_f64.to_degrees(), 180.0]);
    let asks = rims(&body, &place(), 9.4).map(|rim| BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    });
    let doc = Document::default();
    for proofs in BOTH {
        let run = |settings: Settings, stop: &Stop| {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            blend(&body, &asks, &mut cx).map(|out| out.done.report.work)
        };
        let free = Settings::new().with_proofs(proofs);
        let whole = run(free, &Stop::new()).unwrap();
        for k in 0..16 {
            let short = run(free.with_budget(whole * k / 16), &Stop::new());
            let kind = short.as_ref().map_err(InsertError::kind);
            assert_eq!(
                kind,
                Err(ErrorKind::Exhausted),
                "{k} of 16, {proofs:?}: {short:?}"
            );
        }
        let halt = Stop::new();
        halt.set();
        assert_eq!(run(free, &halt).unwrap_err().kind(), ErrorKind::Cancelled);
    }
}

fn place() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The part of a rim's round that is taken away, as a ring about the axis at `x`: outside the rim's
/// round where `inside` the rim, or beside a bore.
fn ring(x: f64, rim: f64, r: f64, inside: bool, seam: f64) -> Brep {
    ring_over(HIGH, [x, rim, r], inside, seam, Turn::Full)
}

/// [`ring`] over a `turn` from its seam, the rim at the height `high`.
fn ring_over(high: f64, sizes: [f64; 3], inside: bool, seam: f64, turn: Turn) -> Brep {
    ring_at(&place(), high, sizes, inside, seam, turn)
}

/// [`ring_over`] for a part that stands at `place`.
fn ring_at(
    place: &Frame,
    high: f64,
    [x, rim, r]: [f64; 3],
    inside: bool,
    seam: f64,
    turn: Turn,
) -> Brep {
    let out = way(place, seam);
    let frame = Frame::new(at(place, x, high), out.cross(Vec3::from(place.z())), out).unwrap();
    let to = if inside { -r } else { r };
    let corner = Point2::new(rim, 0.0);
    let (top, side) = (Point2::new(rim + to, 0.0), Point2::new(rim, -r));
    let centre = Point2::new(rim + to, -r);
    let sense = if inside {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let section = vec![
        Segment::line(corner, top),
        Segment::arc(centre, top, side, sense),
        Segment::line(side, corner),
    ];
    let section = Region::new(section, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| scx_make::revolve(&section, &frame, turn, cx).unwrap().body)
}

/// The volume of a ring by Pappus's theorem: the centre of the corner is 0.2234 r
/// from either side, towards the axis for the disc and away from it for the bore.
fn taken(rim: f64, r: f64, to: f64) -> f64 {
    let middle = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    r * r * (1.0 - PI / 4.0) * 2.0 * PI * (rim + to * middle)
}

/// The part of the second ring outside the disc after the first cut (#3935). Its
/// complement in that ring is what the second cut takes from the disc, integrated
/// independently over the depth. The bore and its ring turn their seams together.
#[test]
fn a_ring_less_the_disc_with_the_other_rim_rounded() {
    let d = 9.9;
    for r in [[0.8, 0.2], [0.5; 2]] {
        let both = volume(d, r);
        let bore_out = taken(BORE, r[1], 1.0) - (volume(d, [r[0], 0.0]) - both);
        let disc_out = taken(DISC, r[0], -1.0) - (volume(d, [0.0, r[1]]) - both);
        let disc = ring(0.0, DISC, r[0], true, 180.0);
        for seam in [
            0.0, 15.0, 30.0, 41.9, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0,
        ] {
            let body = bored(&place(), d, [180.0, seam]);
            let bore = ring(d, BORE, r[1], false, seam);
            for proofs in BOTH {
                for (first, second, want, rim) in [
                    (&disc, &bore, bore_out, "bore"),
                    (&bore, &disc, disc_out, "disc"),
                ] {
                    let case = format!("{rim} ring, {r:?}, seam {seam}, {proofs:?}");
                    let cut = |a: &Brep, b: &Brep| {
                        in_mode(proofs, |cx| boolean(a, b, BooleanOp::Subtract, cx))
                            .unwrap_or_else(|e| panic!("{case}: {e}"))
                            .body
                    };
                    let rounded = cut(&body, first);
                    let outside = cut(second, &rounded);
                    // Unlike the whole rounded disc in `holds`, the sliver has no
                    // undecided pair at the crossing. Check it in the mode that cut it.
                    let report = in_mode(proofs, |cx| {
                        scx_check::check(&outside, cx, Scope::Full).unwrap()
                    });
                    assert!(
                        report.is_clean() && report.class == Class::Solid,
                        "{case}: {report:?}"
                    );
                    let got = vol(&outside);
                    assert!((got - want).abs() < 1e-8, "{case}: {got}, not {want}");
                }
            }
        }
    }
}

/// The two rings the rounds take, as Booleans of their own, whichever is cut first: the second is taken
/// away, met and united.
fn check_rings(d: f64, r: [f64; 2], seams: [f64; 2]) {
    check_rings_by(
        d,
        r,
        seams,
        &[BooleanOp::Subtract, BooleanOp::Intersect, BooleanOp::Union],
    );
}

/// [`check_rings`] for the operations `ops` alone.
fn check_rings_by(d: f64, r: [f64; 2], seams: [f64; 2], ops: &[BooleanOp]) {
    check_rings_of(PART, d, r, seams, [true; 2], ops, false);
}

/// [`check_rings_by`] for a part of other sizes, where the disc's ring is cut first and where the bore's is, as
/// `firsts` says; a union and a common part the other way about too where `turned`.
fn check_rings_of(
    part: [f64; 3],
    d: f64,
    r: [f64; 2],
    seams: [f64; 2],
    firsts: [bool; 2],
    ops: &[BooleanOp],
    turned: bool,
) {
    check_rings_in(&BOTH, part, d, r, seams, firsts, ops, turned);
}

/// [`check_rings_of`] in the modes `modes` alone.
#[allow(clippy::too_many_arguments)]
fn check_rings_in(
    modes: &[Proofs],
    part @ [wide, high, hole]: [f64; 3],
    d: f64,
    r: [f64; 2],
    seams: [f64; 2],
    firsts: [bool; 2],
    ops: &[BooleanOp],
    turned: bool,
) {
    let want = volume_of(part, d, r);
    let body = bored_of(part, &place(), d, seams);
    let disc = ring_over(high, [0.0, wide, r[0]], true, seams[0], Turn::Full);
    let bore = ring_over(high, [d, hole, r[1]], false, seams[1], Turn::Full);
    let disc = (disc, taken(wide, r[0], -1.0), [r[0], 0.0]);
    let bore = (bore, taken(hole, r[1], 1.0), [0.0, r[1]]);
    for &proofs in modes {
        for ((first, second), asked) in [(&disc, &bore), (&bore, &disc)].into_iter().zip(firsts) {
            if !asked {
                continue;
            }
            let case = format!("{d}, seams {seams:?}, {:?} first, {proofs:?}", first.2);
            let of = |a: &Brep, b: &Brep, op| {
                in_mode(proofs, |cx| boolean(a, b, op, cx))
                    .unwrap_or_else(|e| panic!("{case}, {op:?}: {e}"))
                    .body
            };
            let one = of(&body, &first.0, BooleanOp::Subtract);
            for &op in ops {
                let want = match op {
                    BooleanOp::Subtract => want,
                    BooleanOp::Intersect => volume_of(part, d, first.2) - want,
                    BooleanOp::Union => want + second.1,
                };
                holds(&format!("{case}, {op:?}"), &of(&one, &second.0, op), want);
                if turned && op != BooleanOp::Subtract {
                    let other = of(&second.0, &one, op);
                    holds(&format!("{case}, {op:?} turned"), &other, want);
                }
            }
        }
    }
}

/// A union held the seam's piece from its end to the crossing as an edge of four faces, and so did the
/// common part where the seam is the first body's.
#[test]
fn a_ring_whose_seam_starts_just_past_the_crossing_is_cut_met_and_united() {
    let (d, r) = (9.4, [0.5; 2]);
    let [_, v] = crossing(d, r);
    for off in [-0.1, -0.03, -0.003] {
        check_rings(d, r, [180.0, v + off]);
    }
}

/// The disc's round is the wider, so its seam curves less than the bore's round: past the crossing it
/// is over that round's rail, never the coincidence deep, and comes back through the rest of the ring. The
/// reader gave one touch there, off the round, or nothing, for the crossing on it. With the rounds
/// 0.8 and 0.5 the seam's end is nearer the ring than that touch. The two were also refused with both seams
/// in the ridge, on a disc that leans and stands far off.
#[test]
fn the_seam_of_the_wider_round_starts_just_past_the_crossing() {
    let place = Frame::new(
        Point3::new(120.0, -45.0, 33.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap();
    for (d, r) in [(9.9, [0.8, 0.2]), (9.9, [0.8, 0.5]), (9.4, [0.5, 0.5])] {
        let ([u, _], want) = (crossing(d, r), volume(d, r));
        for off in [-0.02, -0.01] {
            check_rounds(&place, d, r, [u + off, 180.0], want);
        }
    }
    for (d, r) in [(9.9, [0.8, 0.2]), (9.4, [0.5, 0.5])] {
        let ([u, v], want) = (crossing(d, r), volume(d, r));
        for seams in [[-u + 0.01, v - 0.01], [u + 0.01, v - 0.01]] {
            check_rounds(&place, d, r, seams, want);
        }
    }
}

/// The same as Booleans, the narrower ring first and last. At 0.02 degrees the seam's end is off the ring
/// by more than the coincidence and the touch past the rail is not.
#[test]
fn a_wider_ring_whose_seam_starts_just_past_the_crossing_is_cut_met_and_united() {
    for r in [[0.8, 0.2], [0.8, 0.5]] {
        let [u, _] = crossing(9.9, r);
        for off in [-0.02, -0.01] {
            check_rings(9.9, r, [u + off, 180.0]);
        }
    }
}

/// The rings as Booleans on spline copies of the walls, of the first body and of both. With the seam's wall and
/// the round it dips through read as rings from their nets, the crossing past the rail is given there too: with
/// the rounds 0.8 and 0.2, both bodies copies, all of these were refused.
#[test]
fn spline_copies_of_the_rings_are_cut_met_and_united() {
    for (d, r, off, both) in [
        (9.9, [0.8, 0.2], [-0.003, 1e-4], true),
        (9.4, [0.2, 0.9], [-0.1, 0.003], false),
        (9.9, [0.8, 0.5], [-0.02, 0.05], false),
    ] {
        let (at, want) = (crossing(d, r), volume(d, r));
        let seams = [at[0] + off[0], at[1] + off[1]];
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let bore = ring(d, BORE, r[1], false, seams[1]);
        let body = twin(&crate::sc::cut(&bored(&place(), d, seams), &bore));
        let disc = ring(0.0, DISC, r[0], true, seams[0]);
        let (whole, taken) = (volume(d, [0.0, r[1]]), vol(&disc));
        let disc = if both { twin(&disc) } else { disc };
        for proofs in BOTH {
            for (a, b, op, want) in [
                (&body, &disc, BooleanOp::Subtract, want),
                (&disc, &body, BooleanOp::Subtract, taken - whole + want),
                (&body, &disc, BooleanOp::Intersect, whole - want),
                (&disc, &body, BooleanOp::Intersect, whole - want),
                (&body, &disc, BooleanOp::Union, want + taken),
                (&disc, &body, BooleanOp::Union, want + taken),
            ] {
                let first = core::ptr::eq(a, &raw const disc);
                let case = format!("{d}, {r:?}, {op:?}, ring first {first}, {proofs:?}");
                let out = in_mode(proofs, |cx| boolean(a, b, op, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e}"))
                    .body;
                if first && op == BooleanOp::Union && !both {
                    // The full check names a crossing of the top and the bore's round here and none on the
                    // same faces in the other order: the top comes first in this body.
                    let got = vol(&out);
                    assert!((got - want).abs() < 1e-5, "{case}: {got}, not {want}");
                } else {
                    holds(&case, &out, want);
                }
            }
        }
    }
}

/// Both seams start 1.3e-4 mm from the crossing or nearer, each inside the other round. The bore's seam then
/// starts within the resolution of the disc's own, less than 2e-5 short of where it goes through the disc's round. That
/// corner was taken for one of the section, as if the disc's seam ended its round there, and the seam's
/// crossing for a touch of it: the two rounds' section went by the corner and met the disc's seam twice.
#[test]
fn both_seams_start_just_past_the_crossing() {
    let (d, r) = (9.4, [0.5; 2]);
    let ([u, v], want) = (crossing(d, r), volume(d, r));
    let far = Frame::new(
        Point3::new(120.0, -45.0, 33.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap();
    for place in [place(), far] {
        check_rounds(&place, d, r, [u - 0.0005, v - 0.0012], want);
    }
}

/// The rings' own Booleans with both seams 5e-4 mm from the crossing. The rim of one round runs over the other
/// round there, by up to 6e-5 mm and less than 3e-8 mm over it. That is a wedge whose edge the two rounds share, and
/// the full check named a crossing of the two faces.
#[test]
fn both_rings_seams_start_just_past_the_crossing() {
    let (d, r) = (9.4, [0.5; 2]);
    let [u, v] = crossing(d, r);
    check_rings(d, r, [u - 0.002, v - 0.005]);
}

/// #4242: a disc of 6 with a bore of 2 at 3.8, its rounds 0.3 and 0.2, the disc's seam starting 4.97e-5 mm short of the
/// crossing and the bore's 3.84e-5. The disc's seam starts 1.14e-5 from the curve the two rounds share, and 7e-6
/// from the bore's seam, so it was taken for an end of that curve: the union's edge went along the bore's seam there,
/// 1.28e-5 beside the curve, and the full check named a crossing. The cut beside it is asked too, and the union the
/// other way about.
#[test]
fn a_seam_that_starts_off_the_shared_curve_does_not_end_it() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let [u, v] = crossing_of(part, d, r);
    let seams = [u - 0.0005, v - 0.001];
    let ops = [BooleanOp::Subtract, BooleanOp::Union];
    check_rings_of(part, d, r, seams, [true, true], &ops, true);
}

/// Where the disc's seam passes within the resolution of the corner the bore's rail has at its own seam, the two
/// rounds are a few 1e-9 mm apart there and open from the rails' crossing on. The disc's seam was held to that
/// corner, and the united body joined its faces there at one point.
#[test]
fn a_seam_that_passes_under_a_corner_of_the_other_rail_is_not_held_to_it() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let [u, v] = crossing_of(part, d, r);
    let ops = [BooleanOp::Union];
    check_rings_of(
        part,
        d,
        r,
        [u - 0.0007, v - 0.002],
        [true, false],
        &ops,
        true,
    );
    let (d, r) = (9.4, [0.5; 2]);
    let [u, v] = crossing(d, r);
    let seams = [u - 0.000_711_5, v - 0.001_802_3];
    check_rings_of(PART, d, r, seams, [false, true], &ops, true);
}

/// On the disc of 6, the bore's seam crosses the curve the two rounds share 1.6e-5 mm from where the disc's does, and
/// then passes 7.4e-6 from the corner the disc's rail has at its own seam. The piece of the disc's round between
/// the two seams and that curve is all over within 1e-9 of the bore's round: cut off, it was on no side of it.
#[test]
fn a_seam_that_crosses_beside_a_corner_cuts_nothing_off_there() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let [u, v] = crossing_of(part, d, r);
    let seams = [u - 0.000_859_6, v - 0.001_839];
    let ops = [BooleanOp::Subtract, BooleanOp::Intersect, BooleanOp::Union];
    check_rings_of(part, d, r, seams, [true, true], &ops, true);
}

/// A disc of 10 with a bore of 3 at 6.5, its rounds 0.4 and 0.6: the bore's seam starts 4.4e-5 mm short of the
/// crossing, 1.03e-5 from the curve the two rounds share, and crosses that curve 1.8e-5 on. The disc's ring less the
/// body whose bore is rounded is what the disc's round takes beyond the bore's. The piece of the disc's rail between
/// the crossing and the bore's seam stands 1e-10 over the bore's round: a wall thinner than the resolution.
#[test]
fn a_ring_less_the_body_whose_seam_crosses_beside_its_rail_is_built() {
    let (part, d, r) = ([10.0, 4.0, 3.0], 6.5, [0.4, 0.6]);
    let [u, v] = crossing_of(part, d, r);
    for seams in [[u + 90.0, v - 0.0007], [u + 0.000_685_2, v - 0.000_755_9]] {
        let body = bored_of(part, &place(), d, seams);
        let disc = ring_over(part[1], [0.0, part[0], r[0]], true, seams[0], Turn::Full);
        let bore = ring_over(part[1], [d, part[2], r[1]], false, seams[1], Turn::Full);
        let middle = r[0] * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        let whole = r[0] * r[0] * (1.0 - PI / 4.0) * 2.0 * PI * (part[0] - middle);
        // the ring less what of it the body holds
        let want = whole - volume_of(part, d, [0.0, r[1]]) + volume_of(part, d, r);
        for proofs in BOTH {
            let of = |a: &Brep, b: &Brep| {
                in_mode(proofs, |cx| boolean(a, b, BooleanOp::Subtract, cx))
                    .unwrap_or_else(|e| panic!("seams {seams:?}, {proofs:?}: {e}"))
                    .body
            };
            let cut = of(&body, &bore);
            holds(
                &format!("seams {seams:?}, {proofs:?}"),
                &of(&disc, &cut),
                want,
            );
        }
    }
}

/// The disc of 15 with the rounds 0.5: the two seams cross the curve the rounds share 4.9e-5 mm apart, 2.6e-5 from
/// the rails' crossing. The curve's trim on the bore's round ran once round the ring in its last span there, so
/// the curve kept its first record, 2.5e-4, and the edge between the two seams was refused as shorter than that.
#[test]
fn a_short_edge_between_two_seams_beside_the_corner_is_built() {
    let (d, r) = (9.4, [0.5; 2]);
    let [u, v] = crossing(d, r);
    for (off, firsts, ops) in [
        (
            [-0.000_100_9, -0.000_768_3],
            [true, false],
            &[BooleanOp::Subtract, BooleanOp::Intersect][..],
        ),
        (
            [-0.000_656_4, -0.000_781_7],
            [true, false],
            &[BooleanOp::Intersect][..],
        ),
    ] {
        let seams = [u + off[0], v + off[1]];
        check_rings_in(&[Proofs::Sample], PART, d, r, seams, firsts, ops, true);
    }
}

/// The places above, both rims rounded in one call.
#[test]
fn rounds_whose_seams_start_beside_the_shared_curve_are_built() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let ([u, v], want) = (crossing_of(part, d, r), volume_of(part, d, r));
    for off in BESIDE {
        check_rounds_of(part, &place(), d, r, [u + off[0], v + off[1]], want);
    }
}

/// A disc of 6 that leans, 510 from the origin. The disc's seam starts 2.8e-4 mm short of the crossing and the bore's
/// 5.1e-5 past it, so that the curve the two rounds share comes to the touch of the two over both seams, by places the
/// other arm of it has used. Sampled: proved, it says that it cannot tell.
#[test]
fn a_curve_comes_to_the_touch_over_both_seams() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let z = Vec3::new(0.48, 0.6, 0.64);
    let side = (Vec3::X - z * z.x).normalized().map(Vec3::from).unwrap();
    let (sin, cos) = fmath::sin_cos(0.4);
    let x = side * cos + z.cross(side) * sin;
    let place = Frame::new(Point3::new(400.0, -300.0, 100.0), z, x).unwrap();
    let ([u, v], want) = (crossing_of(part, d, r), volume_of(part, d, r));
    let seams = [u - 0.002_814_1, v + 0.001_324];
    let body = bored_of(part, &place, d, seams);
    let [disc, bore] = [
        ([0.0, part[0], r[0]], true, seams[0]),
        ([d, part[2], r[1]], false, seams[1]),
    ]
    .map(|(sizes, inside, seam)| ring_at(&place, part[1], sizes, inside, seam, Turn::Full));
    let of = |a: &Brep, b: &Brep, op| {
        in_mode(Proofs::Sample, |cx| boolean(a, b, op, cx))
            .unwrap_or_else(|e| panic!("{op:?}: {e}"))
            .body
    };
    let one = of(&body, &disc, BooleanOp::Subtract);
    holds("cut", &of(&one, &bore, BooleanOp::Subtract), want);
    let common = volume_of(part, d, [r[0], 0.0]) - want;
    holds("met", &of(&one, &bore, BooleanOp::Intersect), common);
    holds(
        "met, turned",
        &of(&bore, &one, BooleanOp::Intersect),
        common,
    );
}

/// On the disc of 6, how far short of the crossing the two seams start, in degrees: #4242's place and those of
/// the two tests after it, then #4185's.
const BESIDE: [[f64; 2]; 4] = [
    [-0.0005, -0.001],
    [-0.0007, -0.002],
    [-0.000_859_6, -0.001_839],
    [-0.001, -0.003],
];

/// #4185: the full check named a crossing of the top and the disc's round in the union, and in the part common with
/// the disc's ring where the bore's was cut first.
#[test]
fn rings_whose_seams_start_a_little_farther_short_are_met_and_united() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let [u, v] = crossing_of(part, d, r);
    let seams = [u + BESIDE[3][0], v + BESIDE[3][1]];
    let ops = [BooleanOp::Intersect, BooleanOp::Union];
    check_rings_of(part, d, r, seams, [true, true], &ops, true);
}

/// At each of those places the work of the whole is enough, and one unit less or any part of it is said to be spent; a
/// stop set before the start or on the way is heard as one, or comes too late and the body is as it was.
#[test]
fn a_spent_budget_and_a_stop_beside_the_seams_are_said() {
    let (part, d, r) = ([6.0, 3.0, 2.0], 3.8, [0.3, 0.2]);
    let small = crossing_of(part, d, r);
    let wide = crossing(9.4, [0.5; 2]);
    let asks = (BESIDE.iter().take(3))
        .map(|off| (part, d, r, [small[0] + off[0], small[1] + off[1]]))
        .chain([(
            PART,
            9.4,
            [0.5; 2],
            [wide[0] - 0.000_100_9, wide[1] - 0.000_768_3],
        )]);
    for (part, d, r, seams) in asks {
        let disc = ring_over(part[1], [0.0, part[0], r[0]], true, seams[0], Turn::Full);
        let bore = ring_over(part[1], [d, part[2], r[1]], false, seams[1], Turn::Full);
        let one = crate::sc::cut(&bored_of(part, &place(), d, seams), &disc);
        let op = if part == PART {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        let run = |limit: u64, stop: &Stop| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            boolean(&one, &bore, op, &mut cx).map(|done| done.report.work)
        };
        let used = run(u64::MAX, &Stop::new()).unwrap();
        assert_eq!(run(used, &Stop::new()), Ok(used));
        for limit in (0..12).map(|i| used / 12 * i).chain([used - 1]) {
            let got = run(limit, &Stop::new());
            assert!(
                matches!(got, Err(BooleanError::Exhausted { .. })),
                "seams {seams:?}, {limit} of {used}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(run(u64::MAX, &stop), Err(BooleanError::Cancelled));
        // from 1 to 128 ms on the way
        for part in 0..8 {
            let stop = Stop::new();
            let got = std::thread::scope(|all| {
                all.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_millis(1 << part));
                    stop.set();
                });
                run(u64::MAX, &stop)
            });
            assert!(
                got == Err(BooleanError::Cancelled) || got == Ok(used),
                "seams {seams:?}, {part}: {got:?}"
            );
        }
    }
}

/// How deep the curve two such rounds share runs into both, the first ending `past` mm (along its rail) beyond the
/// crossing of the rails: the most, over the curve, of the least of its distances from the two rails and
/// from that end.
fn deep(d: f64, r: [f64; 2], past: f64) -> f64 {
    let rails = [DISC - r[0], BORE + r[1]];
    let start = crossing(d, r)[0].to_radians() - past / rails[0];
    let wide = |r: f64, h: f64| (h * (2.0 * r - h)).sqrt();
    (1..20_000)
        .map(|n| {
            // the drops at which the rounds are as wide as `past`, and all below
            let s = f64::from(n) / 20_000.0 * past;
            let h = s * s / (2.0 * r[0]);
            let (u, v) = (wide(r[0], h), wide(r[1], h));
            let (a, b) = (rails[0] + u, rails[1] - v);
            let x = (d * d + a * a - b * b) / (2.0 * d);
            let y = (a * a - x * x).sqrt();
            u.min(v).min((fmath::atan2(y, x) - start) * rails[0])
        })
        .fold(0.0, f64::max)
}

/// The two rounds as rings that do run through each other, the disc's ending a little past the crossing of
/// the rails: they share no edge, and the curve they cross in is inside both faces as deep as that end lets it.
/// No such pair is called clean, in either order, with the bore's seam near, on the rings and on their spline
/// copies: 1e-3 mm deep it is found, less deep it is found or left undecided, and no crossing is named where
/// it is within the resolution.
#[test]
fn rounds_that_cross_beside_their_rails_are_found() {
    let (d, r) = (9.4, [0.5; 2]);
    let [u, v] = crossing(d, r);
    let slope = deep(d, r, 1e-3) / 1e-3;
    let doc = Document::default();
    for want in [1e-6, 5e-6, 1.1e-5, 2e-5, 5e-5, 1e-4, 3e-4, 1e-3] {
        let past = want / slope;
        let truth = deep(d, r, past);
        assert!((truth - want).abs() < 0.01 * want, "{want}: {truth}");
        let from = u - (past / (DISC - r[0])).to_degrees();
        let part = Turn::Partial { from: 0.0, to: 0.4 };
        let disc = ring_over(HIGH, [0.0, DISC, r[0]], true, from, part);
        for seam in [v + 90.0, v - 0.005, v + 0.001] {
            let bore = ring(d, BORE, r[1], false, seam);
            for net in [false, true] {
                let copy = |b: &Brep| {
                    if net {
                        scx_bodyq::nurbs_twin(b, &[]).unwrap().body
                    } else {
                        b.clone()
                    }
                };
                let parts = [&disc, &bore].map(|b| (round(b), copy(b)));
                for order in [[0, 1], [1, 0]] {
                    let mut both = Draft::new();
                    let pair = order.map(|k| {
                        let (face, part) = &parts[k];
                        both.append(part).unwrap().face(*face).unwrap()
                    });
                    let body = both.finish(&doc).map_err(|e| e.cause).unwrap().0;
                    let case = format!("{want:e} deep, seam {seam}, net {net}, {order:?}");
                    let (list, open) = scx_check::faces_cross_pairs(
                        &body,
                        &[(pair[0], pair[1])],
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    assert!(!(list.is_empty() && open.is_empty()), "{case}: clean");
                    assert!(want > 1e-5 || list.is_empty(), "{case}: {list:?}");
                    assert!(want < 1e-3 || !list.is_empty(), "{case}: {open:?}");
                }
            }
        }
    }
}

/// The point the two rounds of [`deep`] share where the first is `s` wide, and the ways from the rails into
/// the two rounds there, in plan.
fn met(d: f64, r: [f64; 2], s: f64) -> (Point3, [Vec3; 2]) {
    let h = r[0] - (r[0] * r[0] - s * s).sqrt();
    let wide = |r: f64| (h * (2.0 * r - h)).sqrt();
    let (a, b) = (DISC - r[0] + wide(r[0]), BORE + r[1] - wide(r[1]));
    let x = (d * d + a * a - b * b) / (2.0 * d);
    let y = (a * a - x * x).sqrt();
    let ways = [
        Vec3::new(x / a, y / a, 0.0),
        Vec3::new((d - x) / b, -y / b, 0.0),
    ];
    (Point3::new(x, y, HIGH - h), ways)
}

/// The point of the round `k` over or under `p`.
fn onto(d: f64, r: [f64; 2], k: usize, p: Point3) -> Point3 {
    let x = [0.0, d][k];
    let out = Point2::new(p.x - x, p.y).distance(Point2::ORIGIN);
    let wide = [out - (DISC - r[0]), BORE + r[1] - out][k];
    Point3::new(p.x, p.y, HIGH - r[k] + (r[k] * r[k] - wide * wide).sqrt())
}

/// The round faces alone of `parts`, in `order`, with a three-sided window cut in each. One side of both
/// windows is one edge, along the curve the rounds cross in from the width `from` to `to`; each window
/// lies on its own round's far side of that curve.
fn windowed(
    parts: &[(FaceId, Brep); 2],
    order: [usize; 2],
    d: f64,
    r: [f64; 2],
    [from, to]: [f64; 2],
) -> (Brep, [FaceId; 2]) {
    let doc = Document::default();
    let mut both = Draft::new();
    let pair = order.map(|k| {
        let (face, part) = &parts[k];
        both.append(part).unwrap().face(*face).unwrap()
    });
    let rest: BTreeSet<FaceId> = (both.faces().map(Face::id))
        .filter(|f| !pair.contains(f))
        .collect();
    let none = BTreeSet::new();
    both.remove_faces(&rest, &none, &BTreeSet::new(), Voids::Joined)
        .unwrap();
    let ([p, q], ways) = (
        [from, to].map(|s| met(d, r, s).0),
        met(d, r, 0.5 * (from + to)).1,
    );
    let point = |both: &mut Draft, p: Point3| both.add_vertex(VertexRecord::new(p)).unwrap();
    let side = |both: &mut Draft, [(a, p), (b, q)]: [(VertexId, Point3); 2]| {
        let curve = Curve::Line(Line::new(p, q - p).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        both.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, [a, b]))
            .unwrap()
    };
    let ends = [p, q].map(|p| (point(&mut both, p), p));
    let shared = side(&mut both, ends);
    let along = Vec3::new(q.x - p.x, q.y - p.y, 0.0);
    let across = along.cross(Vec3::Z) * 0.5;
    for (face, k) in pair.into_iter().zip(order) {
        let across = across * across.dot(ways[k]).signum();
        let tip = onto(d, r, k, p + along * 0.5 + across);
        let tip = (point(&mut both, tip), tip);
        let sides = [
            (shared, ends[0].1, ends[1].1),
            (side(&mut both, [ends[1], tip]), ends[1].1, tip.1),
            (side(&mut both, [tip, ends[0]]), tip.1, ends[0].1),
        ];
        both.edit_face(face, |face| {
            // The outline's box and which way it runs in the parameters.
            let mut outline = Vec::new();
            for u in &face.loops[0].uses {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    panic!("a ring's round has no point for a side");
                };
                let mut run = [0.0, 0.25, 0.5, 0.75]
                    .map(|t| curve.point(interval.min() + t * (interval.max() - interval.min())));
                if u.sense == Sense::Reversed {
                    run = [1.0, 0.75, 0.5, 0.25].map(|t| {
                        curve.point(interval.min() + t * (interval.max() - interval.min()))
                    });
                }
                outline.extend(run);
            }
            let turn = |p: &[Point2]| -> f64 {
                (0..p.len())
                    .map(|n| {
                        let (a, b) = (p[n], p[(n + 1) % p.len()]);
                        a.x * b.y - a.y * b.x
                    })
                    .sum()
            };
            let ends_of = |of: fn(&Point2) -> f64| {
                (outline.iter().map(of))
                    .fold([f64::MAX, f64::MIN], |[l, h], c| [l.min(c), h.max(c)])
            };
            let (us, vs) = (ends_of(|p| p.x), ends_of(|p| p.y));
            let surface = face.surface.clone();
            let at = |p: Point3| {
                let Surface::Torus(t) = &surface else {
                    panic!("a round");
                };
                let q = t.invert(p, None).foot().at;
                let into = |c: f64, [lo, hi]: [f64; 2]| {
                    [c, c - 2.0 * PI, c + 2.0 * PI]
                        .into_iter()
                        .find(|c| lo <= *c && *c <= hi)
                        .unwrap()
                };
                Point2::new(into(q.x, us), into(q.y, vs))
            };
            let corners = sides.map(|(_, a, _)| at(a));
            let mut uses: Vec<EdgeUse> = sides
                .iter()
                .map(|&(edge, a, b)| {
                    let (a, b) = (at(a), at(b));
                    let geom = UseGeom::Pcurve {
                        curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    };
                    EdgeUse::new(edge, Sense::Forward, geom)
                })
                .collect();
            if (turn(&corners) > 0.0) == (turn(&outline) > 0.0) {
                uses.reverse();
                for u in &mut uses {
                    u.sense = Sense::Reversed;
                }
            }
            face.loops.push(LoopRecord::new(uses));
        })
        .unwrap();
    }
    // One edge holds the two sheets together, so they are one shell with nothing but the outside about it.
    let one = both.face_mut(pair[0]).unwrap().sides[0];
    for face in pair {
        both.edit_face(face, |face| face.sides = [one; 2]).unwrap();
    }
    let others: Vec<ShellId> = (both.shells().map(Shell::id))
        .filter(|&s| s != one)
        .collect();
    for shell in others {
        both.remove_shell(shell);
    }
    let (body, _) = both.finish(&doc).map_err(|e| e.cause).unwrap();
    (body, pair)
}

/// The same rounds with an edge they share: a window in each has one side on the curve they cross in, from
/// half way to nine tenths of the way to the disc's end. From the crossing of the rails to that edge they
/// run through each other as before, so the edge excuses nothing: no such pair is clean, in either order, the
/// bore's seam near and far, and 1e-4 and 3e-4 mm deep each is found. One of the eight 1e-3 mm deep is left
/// undecided, a place near the rails' crossing the intersector doesn't settle.
#[test]
fn rounds_that_cross_beside_an_edge_they_share_are_found() {
    let (d, r) = (9.4, [0.5; 2]);
    let [u, v] = crossing(d, r);
    // How wide the first round is where the disc's end, `past` along its rail, cuts the curve.
    let end = |past: f64| {
        let start = crossing(d, r)[0].to_radians() - past / (DISC - r[0]);
        let (mut lo, mut hi) = (0.0, 4.0 * past);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let (p, _) = met(d, r, mid);
            if fmath::atan2(p.y, p.x) > start {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };
    // The most, over the curve before the edge, of the least of the distances from the rails and the edge.
    let truth = |past: f64| {
        let from = 0.5 * end(past);
        let (p, _) = met(d, r, from);
        (1..2000)
            .map(|n| {
                let (q, _) = met(d, r, from * f64::from(n) / 2000.0);
                let far = |x: f64, y: f64| Point2::new(x, y).distance(Point2::ORIGIN);
                let wide = far(q.x, q.y) - (DISC - r[0]);
                wide.min(BORE + r[1] - far(q.x - d, q.y)).min(q.distance(p))
            })
            .fold(0.0, f64::max)
    };
    let slope = truth(1e-3) / 1e-3;
    for want in [1.1e-5, 2e-5, 5e-5, 1e-4, 3e-4, 1e-3] {
        let past = want / slope;
        let deep = truth(past);
        assert!((deep - want).abs() < 0.01 * want, "{want}: {deep}");
        let turn = Turn::Partial { from: 0.0, to: 0.4 };
        let from = u - (past / (DISC - r[0])).to_degrees();
        let disc = ring_over(HIGH, [0.0, DISC, r[0]], true, from, turn);
        let along = [0.5, 0.9].map(|t| t * end(past));
        // The shared edge is on both rounds within the resolution.
        let ([p, q], (m, _)) = (
            along.map(|s| met(d, r, s).0),
            met(d, r, 0.5 * (along[0] + along[1])),
        );
        assert!((p + (q - p) * 0.5).distance(m) < 8e-6);
        for seam in [v + 90.0, v - 90.0, v - 0.05, v + 0.05] {
            let bore = ring(d, BORE, r[1], false, seam);
            let parts = [disc.clone(), bore].map(|b| (round(&b), b));
            for order in [[0, 1], [1, 0]] {
                let (body, pair) = windowed(&parts, order, d, r, along);
                let case = format!("{want:e} deep, seam {seam}, {order:?}");
                let has = |e: &Edge<'_>, f: FaceId| e.fins().any(|fin| fin.face == f);
                let both = body.edges().filter(|e| pair.iter().all(|&f| has(e, f)));
                assert_eq!(both.count(), 1, "{case}: the edge they share");
                let (list, open) = scx_check::faces_cross_pairs(
                    &body,
                    &[(pair[0], pair[1])],
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!(!(list.is_empty() && open.is_empty()), "{case}: clean");
                let sure = (1e-4..1e-3).contains(&want);
                assert!(!sure || !list.is_empty(), "{case}: {open:?}");
            }
        }
    }
}

/// The face of a ring that is the round.
fn round(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id()
}
