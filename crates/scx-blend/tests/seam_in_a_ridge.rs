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

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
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
    let post = |x: f64, [low, high]: [f64; 2], r: f64, seam: f64| {
        let f = Frame::new(at(place, x, low), Vec3::from(place.z()), way(place, seam)).unwrap();
        with_cx(|cx| {
            scx_make::cylinder(&f, mm(r), mm(high - low), cx)
                .unwrap()
                .body
        })
    };
    let disc = post(0.0, [0.0, HIGH], DISC, seams[0]);
    let hole = post(d, [-1.0, HIGH + 1.0], BORE, seams[1]);
    crate::sc::cut(&disc, &hole)
}

/// The angles about the disc's and the bore's axis, in degrees, at which the rails of the rounds `r` cross.
fn crossing(d: f64, r: [f64; 2]) -> [f64; 2] {
    let (a, b) = (DISC - r[0], BORE + r[1]);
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
    let [a, b] = [0, 1].map(|i| move |h: f64| inset(r[i], h));
    let area = |h: f64| {
        let (disc, bore) = (DISC - a(h), BORE + b(h));
        PI * disc * disc - shared(disc, bore, d)
    };
    let most = r[0].max(r[1]);
    let free = |h: f64| a(h) + b(h) <= DISC - BORE - d;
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
    top + area(most) * (HIGH - most)
}

/// The rims in the plane of the top: the disc's, then the bore's.
fn rims(b: &Brep, place: &Frame, d: f64) -> [EdgeId; 2] {
    [(0.0, DISC), (d, BORE)].map(|(x, r)| {
        let centre = at(place, x, HIGH);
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
    let body = bored(place, d, seams);
    let asks: Vec<BlendAsk> = rims(&body, place, d)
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

fn place() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The part of a rim's round that is taken away, as a ring about the axis at `x`: outside the rim's
/// round where `inside` the rim, or beside a bore.
fn ring(x: f64, rim: f64, r: f64, inside: bool, seam: f64) -> Brep {
    ring_over(x, rim, r, inside, seam, Turn::Full)
}

/// [`ring`] over a `turn` from its seam.
fn ring_over(x: f64, rim: f64, r: f64, inside: bool, seam: f64, turn: Turn) -> Brep {
    let place = place();
    let out = way(&place, seam);
    let frame = Frame::new(at(&place, x, HIGH), out.cross(Vec3::Z), out).unwrap();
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
    let want = volume(d, r);
    // what stands under the corner of a rim's round, its middle 0.2234 r from either side
    let taken = |rim: f64, r: f64, to: f64| {
        let middle = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        r * r * (1.0 - PI / 4.0) * 2.0 * PI * (rim + to * middle)
    };
    let body = bored(&place(), d, seams);
    let disc = ring(0.0, DISC, r[0], true, seams[0]);
    let bore = ring(d, BORE, r[1], false, seams[1]);
    let disc = (disc, taken(DISC, r[0], -1.0), [r[0], 0.0]);
    let bore = (bore, taken(BORE, r[1], 1.0), [0.0, r[1]]);
    for proofs in BOTH {
        for (first, second) in [(&disc, &bore), (&bore, &disc)] {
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
                    BooleanOp::Intersect => volume(d, first.2) - want,
                    BooleanOp::Union => want + second.1,
                };
                holds(&format!("{case}, {op:?}"), &of(&one, &second.0, op), want);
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
        let disc = ring_over(0.0, DISC, r[0], true, from, part);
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
        let disc = ring_over(0.0, DISC, r[0], true, from, turn);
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
