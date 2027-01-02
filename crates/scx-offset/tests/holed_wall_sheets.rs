// Written for solidcorex. Apache-2.0.
//! A turned wall with holes through it moved as a sheet and thickened (#3276), and a turned spline
//! wall moved twice (row `PF14321`).
//!
//! The right volumes are integrals of the turned profile `(r, z)(t)`. Its normal away from the axis
//! is `n = (z', -r') / s`, and the two curvatures there, above zero where the layer grows, are
//! `z' / (s r)` along the parallel and `(z'' r' - r'' z') / s^3` along the profile. A unit of area
//! sweeps `(1 + k w)(1 + m w)` at the distance `w`. Each hole takes an angle out of every parallel
//! it meets, in closed form.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_check::{Class, Scope, Undecided, check};
use scx_make::Turn;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, asin, cos, hypot, sin};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_offset::{
    Join, OffsetSheets, OffsetSheetsError, Thicken, offset_faces, offset_sheets, thicken,
};
use scx_planar::{Region, Segment, Sense, nurbs_segments};

use crate::sc_b11::{
    at, block, circle, cut, cylinder, face_at, frame, mm, p2, polygon, vol, with_cx,
};

/// `(r, z)` and its first two derivatives.
type Jet = [[f64; 2]; 3];

/// A hole's half angle in the parallel of radius `r` at the height `z`.
type Hole = Box<dyn Fn(f64, f64) -> f64>;

/// A wall to move: the body, a point of the wall away from any hole, what it is turned from over
/// `[0, 1]`, its holes, and whether the body's outside is the side away from the axis.
struct Wall {
    name: &'static str,
    body: Brep,
    pick: [f64; 3],
    profile: Box<dyn Fn(f64) -> Jet>,
    holes: Vec<Hole>,
    out: bool,
    /// How near the volume is held, as a part of it.
    within: f64,
    /// How many pairs of its walls the Full check leaves undecided, thickened out and in.
    unsure: [usize; 2],
}

/// A hole of radius `a` from the axis outward along x at the height `h`.
fn across(a: f64, h: f64) -> (Brep, Hole) {
    across_at(a, h, 0.0)
}

/// [`across`], turned about the axis: another place of the wall's seam beside the hole.
fn across_at(a: f64, h: f64, turn: f64) -> (Brep, Hole) {
    let tool = cylinder([0.0, 0.0, h], [cos(turn), sin(turn), 0.0], a, 60.0);
    let half = move |r: f64, z: f64| {
        let up = a * a - (z - h) * (z - h);
        if up > 0.0 { asin(up.sqrt() / r) } else { 0.0 }
    };
    (tool, Box::new(half))
}

/// An upright hole of radius `a` about `(c, 0)`, through everything.
fn upright(a: f64, c: f64) -> (Brep, Hole) {
    let tool = cylinder([c, 0.0, -5.0], [0.0, 0.0, 1.0], a, 60.0);
    let half = move |r: f64, _| {
        let k = (r * r + c * c - a * a) / (2.0 * r * c);
        if k < 1.0 { acos(k.max(-1.0)) } else { 0.0 }
    };
    (tool, Box::new(half))
}

/// Everything above the plane `z = h + k x`.
fn above(h: f64, k: f64) -> (Brep, Hole) {
    let n = hypot(k, 1.0);
    let tool = cylinder([0.0, 0.0, h], [-k / n, 0.0, 1.0 / n], 90.0, 90.0);
    let half = move |r: f64, z: f64| acos((-(z - h) / (k * r)).clamp(-1.0, 1.0));
    (tool, Box::new(half))
}

/// `profile`, `(r, z)`, turned once about the z axis; `joined` its segments that run on.
fn turned(profile: Vec<Segment>, joined: Vec<bool>) -> Brep {
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        scx_make::revolve_arcs_joined(&region, &[joined], &up, Turn::Full, cx)
            .unwrap()
            .body
    })
}

fn straight(a: [f64; 2], b: [f64; 2]) -> Box<dyn Fn(f64) -> Jet> {
    let d = [b[0] - a[0], b[1] - a[1]];
    Box::new(move |t| [[a[0] + d[0] * t, a[1] + d[1] * t], d, [0.0; 2]])
}

/// The arc about `c` of radius `r` from the angle `a` to `b`.
fn round(c: [f64; 2], r: f64, a: f64, b: f64) -> Box<dyn Fn(f64) -> Jet> {
    Box::new(move |t| {
        let w = b - a;
        let (x, y) = (r * cos(a + w * t), r * sin(a + w * t));
        [
            [c[0] + x, c[1] + y],
            [-y * w, x * w],
            [-x * w * w, -y * w * w],
        ]
    })
}

/// The natural splines, by chord length, through the four points of each of #5032's walls, and their
/// control points between the ends. Its volumes by hand are from these.
type Through = ([[f64; 2]; 4], [[f64; 2]; 4]);
const FIRST: Through = (
    [[20.0, 0.0], [26.0, 10.0], [18.0, 20.0], [24.0, 30.0]],
    [
        [23.429_372_717_393_78, 3.429_475_631_009_33],
        [30.624_631_341_914_84, 10.624_950_181_339_84],
        [13.375_368_658_085_16, 19.375_049_818_660_16],
        [20.570_627_282_606_22, 26.570_524_368_990_67],
    ],
);
const SECOND: Through = (
    [[16.0, 0.0], [20.0, 8.0], [15.0, 16.0], [19.0, 24.0]],
    [
        [18.287_088_558_828_71, 2.711_981_060_390_09],
        [22.986_486_417_781_85, 8.284_427_277_883_99],
        [12.013_513_582_218_15, 15.715_572_722_116_01],
        [16.712_911_441_171_28, 21.288_018_939_609_91],
    ],
);

fn spline((pts, between): Through) -> NurbsCurve<2> {
    let [a, b, c, d] = pts;
    let long = |p: [f64; 2], q: [f64; 2]| hypot(q[0] - p[0], q[1] - p[1]);
    let s = long(a, b);
    let t = s + long(b, c);
    let e = t + long(c, d);
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, s, t, e, e, e, e]).unwrap();
    let [p, q, u, v] = between;
    let curve = NurbsCurve::new(knots, vec![a, p, q, u, v, d], None).unwrap();
    for (at, through) in [(s, b), (t, c)] {
        let (on, _) = curve.jet::<1>(at, Approach::Above).unwrap();
        assert!(long(on, through) < 1e-12, "{on:?}");
    }
    curve
}

const LOW: [f64; 2] = [18.0, 0.0];
const HIGH: [f64; 2] = [9.0, 36.0];

fn around(r: f64, a: f64, z: f64) -> [f64; 3] {
    [r * cos(a), r * sin(a), z]
}

/// The body of `name`, less the tools of `holes`.
fn wall(name: &'static str, holes: Vec<(Brep, Hole)>) -> Wall {
    let (mut body, pick, profile, out) = match name {
        "cone" => (
            turned(polygon(&[[0.0, 0.0], LOW, HIGH, [0.0, 36.0]]), vec![]),
            around(13.5, 2.0, 18.0),
            straight(LOW, HIGH),
            true,
        ),
        "groove" => {
            let wheel = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 20.0);
            let v = [
                [12.0, 10.0],
                [20.0, 4.0],
                [24.0, 1.0],
                [24.0, 19.0],
                [20.0, 16.0],
            ];
            (
                cut(&wheel, &turned(polygon(&v), vec![])),
                around(16.0, 2.0, 13.0),
                straight([12.0, 10.0], [20.0, 16.0]),
                true,
            )
        }
        "hollow" => {
            let plug = with_cx(|cx| {
                let s = [(0.0, 10.0), (40.0, 20.0)]
                    .map(|(z, r)| Section::new(at([0.0, 0.0, z]), circle([0.0; 2], r)));
                let how = Loft::new(LoftRules::for_new_loft());
                loft(&s, &how, cx).unwrap().body
            });
            (
                cut(&block([-40.0, -40.0, 0.0], [80.0, 80.0, 40.0]), &plug),
                around(15.0, 2.0, 20.0),
                straight([10.0, 0.0], [20.0, 40.0]),
                false,
            )
        }
        // an arc of 30 about (44, 18), bent towards the axis
        "waist" => {
            let end = [44.0 - 24.0, 0.0];
            let arc = Segment::arc(
                p2(44.0, 18.0),
                p2(end[0], 0.0),
                p2(end[0], 36.0),
                Sense::Reversed,
            );
            let mut p = polygon(&[[0.0, 36.0], [0.0, 0.0], end]);
            p.pop();
            p.push(arc);
            p.push(Segment::line(p2(end[0], 36.0), p2(0.0, 36.0)));
            let a = asin(0.6);
            let pi = 2.0 * FRAC_PI_2;
            (
                turned(p, vec![]),
                around(14.0, 2.0, 18.0),
                round([44.0, 18.0], 30.0, pi + a, pi - a),
                true,
            )
        }
        // the outer half of a ring's tube
        "ring" => {
            let arc = Segment::arc(
                p2(20.0, 14.0),
                p2(20.0, 4.0),
                p2(20.0, 24.0),
                Sense::Forward,
            );
            let p = vec![
                arc,
                Segment::line(p2(20.0, 24.0), p2(0.0, 24.0)),
                Segment::line(p2(0.0, 24.0), p2(0.0, 4.0)),
                Segment::line(p2(0.0, 4.0), p2(20.0, 4.0)),
            ];
            (
                turned(p, vec![]),
                around(30.0, 2.0, 14.0),
                round([20.0, 14.0], 10.0, -FRAC_PI_2, FRAC_PI_2),
                true,
            )
        }
        "spline" | "spline hollow" | "spline, second" => {
            let through = if name == "spline, second" {
                SECOND
            } else {
                FIRST
            };
            let c = spline(through);
            let [[low, _], [mid, high], .., [end, top]] = through.0;
            let mut segs = nurbs_segments(&c).unwrap();
            let n = segs.len();
            segs.push(Segment::line(p2(end, top), p2(0.0, top)));
            segs.push(Segment::line(p2(0.0, top), p2(0.0, 0.0)));
            segs.push(Segment::line(p2(0.0, 0.0), p2(low, 0.0)));
            let joined = (0..segs.len()).map(|i| i > 0 && i < n).collect();
            let body = turned(segs, joined);
            let over = c.domain();
            let jet = move |t: f64| {
                let w = over.length();
                let (p, [d, e]) = c.jet::<2>(over.min() + w * t, Approach::Above).unwrap();
                [p, d.map(|x| x * w), e.map(|x| x * w * w)]
            };
            let hollow = name == "spline hollow";
            let body = if hollow {
                cut(&block([-40.0, -40.0, 0.0], [80.0, 80.0, 30.0]), &body)
            } else {
                body
            };
            (
                body,
                around(mid, 2.0, high),
                Box::new(jet) as Box<_>,
                !hollow,
            )
        }
        _ => panic!("{name}"),
    };
    let mut angles = Vec::new();
    for (tool, half) in holes {
        body = cut(&body, &tool);
        angles.push(half);
    }
    Wall {
        name,
        body,
        pick,
        profile,
        holes: angles,
        out,
        // two walls 0.6 apart, a spline's each within a tenth of the resolution
        unsure: [0, 0],
        within: if name.starts_with("spline") {
            3e-6
        } else {
            1e-7
        },
    }
}

impl Wall {
    /// The area of the wall and the integrals over it of the curvatures' sum and product.
    fn integrals(&self) -> [f64; 3] {
        const LOOKS: usize = 2000;
        let open = |half: &Hole, t: f64| {
            let [p, ..] = (self.profile)(t);
            half(p[0], p[1]) > 0.0
        };
        let mut total = [0.0; 3];
        let mut add = |a: f64, b: f64, turn: &dyn Fn(f64, f64) -> f64| {
            // in the angle that is square to both ends, where a hole's own angle goes as a root
            let n = 4000_u32;
            let h = TAU / 2.0 / f64::from(n);
            for i in 0..=n {
                let x = -FRAC_PI_2 + h * f64::from(i);
                let w = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                } * h
                    / 3.0
                    * 0.5
                    * (b - a)
                    * cos(x);
                let t = a + (b - a) * 0.5 * (1.0 + sin(x));
                let [[r, z], [dr, dz], [ddr, ddz]] = (self.profile)(t);
                let s = hypot(dr, dz);
                let (k, m) = (dz / (s * r), (ddz * dr - ddr * dz) / (s * s * s));
                let area = w * s * r * turn(r, z);
                for (sum, by) in total.iter_mut().zip([1.0, k + m, k * m]) {
                    *sum += area * by;
                }
            }
        };
        // (a spline's spans are met by the steps alone: it has two inner knots)
        for i in 0..8 {
            add(f64::from(i) / 8.0, f64::from(i + 1) / 8.0, &|_, _| TAU);
        }
        for half in &self.holes {
            let step = |i: usize| i as f64 / LOOKS as f64;
            let edge = |mut shut: f64, mut inside: f64| {
                for _ in 0..80 {
                    let m = 0.5 * (shut + inside);
                    if open(half, m) { inside = m } else { shut = m }
                }
                inside
            };
            // every stretch of the profile the hole is open over (an upright one meets a ring's twice)
            let mut stretches = Vec::new();
            let mut from = open(half, 0.0).then_some(0.0);
            for i in 1..=LOOKS {
                let (was, is) = (step(i - 1), step(i));
                match (from, open(half, is)) {
                    (None, true) => from = Some(edge(was, is)),
                    (Some(a), false) => {
                        stretches.push((a, edge(is, was)));
                        from = None;
                    }
                    _ => {}
                }
            }
            stretches.extend(from.map(|a| (a, 1.0)));
            assert!(
                !stretches.is_empty(),
                "{}: a hole beside the wall",
                self.name
            );
            for (a, b) in stretches {
                // a cut that takes whole parallels from some place on goes as a root there too
                let all = |t: f64| {
                    let [p, ..] = (self.profile)(t);
                    half(p[0], p[1]) >= 2.0 * FRAC_PI_2
                };
                let whole = if all(b) {
                    let (mut part, mut full) = (a, b);
                    for _ in 0..80 {
                        let m = 0.5 * (part + full);
                        if all(m) { full = m } else { part = m }
                    }
                    full
                } else {
                    b
                };
                add(a, whole, &|r, z| -2.0 * half(r, z));
                if whole < b {
                    add(whole, b, &|_, _| -TAU);
                }
            }
        }
        total
    }

    /// The volume between the wall moved by `a` and by `b`, along the body's outside.
    fn between(&self, a: f64, b: f64) -> f64 {
        let way = if self.out { 1.0 } else { -1.0 };
        let [area, sum, product] = self.integrals();
        let to = |w: f64| w * (area + w * (sum / 2.0 + w * product / 3.0));
        ((to(way * b) - to(way * a)) * way).abs()
    }

    fn face(&self) -> FaceId {
        face_at(&self.body, self.pick)
    }

    fn moved(&self, d: f64) -> Result<OffsetSheets, OffsetSheetsError> {
        with_cx(|cx| offset_sheets(&self.body, &[(self.face(), mm(d))], 0.01, cx))
    }
}

const THICK: f64 = 0.6;

/// The wall of `w` moved by `d` and thickened after to either side, each against its integral.
fn holds(w: &Wall, d: f64) -> Vec<String> {
    let mut wrong = Vec::new();
    let name = format!("{}, {} holes, {d}", w.name, w.holes.len());
    let sheet = match w.moved(d) {
        Ok(s) => s.done.body,
        Err(e) => return vec![format!("{name}: {e}: {e:?}")],
    };
    let clean = |b: &Brep, class, left: usize| {
        let found = with_cx(|cx| check(b, cx, Scope::Full).unwrap());
        if !found.is_clean() {
            println!("{name}: {found:?}");
        }
        // the check leaves the meeting of two walls at a hole's rim undecided, no defect found: the
        // pairs are counted, so that one more is seen
        let unsure = |u: &Undecided| matches!(u, Undecided::SsiRefused { .. });
        let sure = found.list.is_empty() && found.carried.is_empty();
        let counted = found.undecided.len() == left && found.undecided.iter().all(unsure);
        sure && counted && found.class == class
    };
    if !clean(&sheet, Class::Sheet, 0) {
        wrong.push(format!("{name}: the sheet is not clean"));
    }
    // `Out` is the surface's own normal's side, which is the body's inside where the face is turned over
    let front = w.body.face(w.face()).unwrap().shell(FaceSide::Front);
    let turned = !front.region().is_outside();
    let way = if turned { -THICK } else { THICK };
    for (how, to, left) in [
        (Thicken::Out(mm(THICK)), d + way, w.unsure[0]),
        (Thicken::In(mm(THICK)), d - way, w.unsure[1]),
    ] {
        let right = w.between(d.min(to), d.max(to));
        match with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)) {
            Err(e) => wrong.push(format!("{name} {how:?}: {e}: {e:?}")),
            Ok(t) => {
                let (got, whole) = (vol(&t.body), clean(&t.body, Class::Solid, left));
                println!("{name} {how:?}: {got:.6}, right {right:.6}, clean {whole}");
                if (got - right).abs() > right * w.within || !whole {
                    wrong.push(format!("{name} {how:?}: {got} for {right}, clean {whole}"));
                }
            }
        }
    }
    wrong
}

#[track_caller]
fn all_right(walls: &[Wall], by: &[f64]) {
    let wrong: Vec<String> = walls
        .iter()
        .flat_map(|w| by.iter().flat_map(|&d| holds(w, d)))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_cones_wall_with_holes_is_moved_and_thickened() {
    let walls = [
        wall("cone", vec![]),
        wall("cone", vec![across(4.0, 14.0)]),
        wall("cone", vec![across(4.0, 10.0), across(2.5, 24.0)]),
    ];
    all_right(&walls, &[1.0, -1.0]);
    let walls = walls.map(|w| Wall {
        unsure: if w.holes.len() == 2 { [1, 0] } else { [0, 0] },
        ..w
    });
    all_right(&walls, &[0.0]);
}

#[test]
fn a_grooves_wall_with_a_hole_is_moved_and_thickened() {
    all_right(&[wall("groove", vec![upright(4.0, 9.0)])], &[1.0, -0.6]);
}

#[test]
fn a_hollow_cut_with_a_loft_has_its_wall_moved_and_thickened() {
    let walls = [
        wall("hollow", vec![]),
        wall("hollow", vec![across(4.0, 20.0)]),
    ];
    all_right(&walls, &[1.0, -1.0]);
}

#[test]
fn a_waists_and_a_rings_wall_with_holes_is_moved_and_thickened() {
    let walls = [
        wall("waist", vec![]),
        wall("waist", vec![across(4.0, 14.0)]),
        wall("ring", vec![]),
        wall("ring", vec![across(4.0, 14.0)]),
        wall("ring", vec![upright(2.0, 25.0)]),
    ];
    all_right(&walls, &[1.0, -1.0]);
}

#[test]
fn a_turned_splines_wall_is_moved_and_thickened() {
    all_right(&[wall("spline", vec![across(4.0, 14.0)])], &[1.0]);
    all_right(&[wall("spline hollow", vec![])], &[1.0]);
    all_right(&[wall("spline, second", vec![])], &[1.0]);
    // #5032's volumes by hand
    for (name, by_hand) in [
        ("spline", [3_288.905_670, 3_196.791_534]),
        ("spline, second", [1_993.430_091, 1_926.338_075]),
    ] {
        let w = wall(name, vec![]);
        for (right, (a, b)) in by_hand.into_iter().zip([(1.0, 1.6), (0.4, 1.0)]) {
            let got = w.between(a, b);
            assert!((got - right).abs() < 1e-5, "{name}: {got} {right}");
        }
    }
}

/// A rim that is no circle of the wall (#3297), and a hole at other places beside the seam.
#[test]
fn a_wall_cut_at_a_slant_or_holed_beside_its_seam_is_moved_and_thickened() {
    let walls = [
        wall("cone", vec![above(24.0, 0.2)]),
        wall("cone", vec![above(24.0, 1.745e-4)]),
        wall("ring", vec![above(18.0, 0.2)]),
        wall("waist", vec![above(24.0, 0.2), across(3.0, 10.0)]),
    ];
    all_right(&walls, &[1.0, 0.0]);
    let beside =
        [0.6131, 1.226, 1.9 + 2.0 * FRAC_PI_2].map(|a| wall("cone", vec![across_at(4.0, 14.0, a)]));
    all_right(&beside, &[1.0]);
    let beside =
        [0.6131, 1.9 + 2.0 * FRAC_PI_2].map(|a| wall("waist", vec![across_at(4.0, 14.0, a)]));
    all_right(&beside, &[-1.0]);
}

/// Up to where the moved wall would reach the axis, and refused past it.
#[test]
fn a_holed_wall_is_moved_up_to_where_it_folds() {
    // the cone's top is 9 from the axis, 9.277 along its normal; the waist 14
    let cone = || wall("cone", vec![across(4.0, 14.0)]);
    let waist = || wall("waist", vec![across(4.0, 14.0)]);
    for (w, d) in [(cone(), -8.5), (waist(), -13.0)] {
        let sheet = w.moved(d).unwrap().done.body;
        let found = with_cx(|cx| check(&sheet, cx, Scope::Full).unwrap());
        assert!(found.is_clean(), "{} {d}: {found:?}", w.name);
    }
    for (w, d) in [(cone(), -9.5), (waist(), -14.5)] {
        let e = w.moved(d).unwrap_err();
        println!("{} {d}: {e}: {e:?}", w.name);
        assert_eq!(e.kind(), ErrorKind::Refused, "{} {d}: {e:?}", w.name);
    }
}

/// A moved sheet turned over builds the same two bodies, each on the other side's name.
#[test]
fn a_moved_sheet_turned_over_is_thickened_as_before() {
    for w in [
        wall("cone", vec![across(4.0, 14.0)]),
        wall("spline", vec![]),
    ] {
        let sheet = w.moved(1.0).unwrap().done.body;
        let over = with_cx(|cx| {
            let mut d = sheet.edit();
            d.reverse_sheet(cx.doc).unwrap();
            d.finish(cx.doc).unwrap().0
        });
        let made = |b: &Brep, how| {
            let t = with_cx(|cx| thicken(b, how, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{} {how:?}: {e}: {e:?}", w.name));
            let found = with_cx(|cx| check(&t.body, cx, Scope::Full).unwrap());
            assert!(found.is_clean(), "{} {how:?}: {found:?}", w.name);
            vol(&t.body)
        };
        let (out, into) = (Thicken::Out(mm(THICK)), Thicken::In(mm(THICK)));
        for (a, b) in [(out, into), (into, out)] {
            let (one, other) = (made(&sheet, a), made(&over, b));
            assert!(
                (one - other).abs() < one * w.within,
                "{}: {one} {other}",
                w.name
            );
        }
    }
}

/// The wall moved as a sheet and on its body: both hold the points its profile's normal gives.
#[test]
fn a_wall_moved_as_a_sheet_and_on_its_body_agree() {
    for w in [
        wall("cone", vec![across(4.0, 14.0)]),
        wall("groove", vec![upright(4.0, 9.0)]),
        wall("hollow", vec![across(4.0, 20.0)]),
        wall("waist", vec![across(4.0, 14.0)]),
    ] {
        for d in [0.5, -0.5] {
            let sheet = w.moved(d).unwrap().done.body;
            let done = with_cx(|cx| offset_faces(&w.body, &[(w.face(), mm(d))], Join::Extend, cx));
            let body = done
                .unwrap_or_else(|e| panic!("{} {d}: {e}: {e:?}", w.name))
                .body;
            let along = if w.out { d } else { -d };
            for t in [0.3, 0.5, 0.7] {
                let [[r, z], [dr, dz], _] = (w.profile)(t);
                let s = hypot(dr, dz);
                for turn in [2.0, 3.0, 4.0] {
                    let q = around(r + along * dz / s, turn, z - along * dr / s);
                    // (each panics where no face is there)
                    face_at(&sheet, q);
                    face_at(&body, q);
                }
            }
        }
    }
}

/// Every budget short of enough says that it ran out, and a stop that it was stopped.
#[test]
fn a_holed_wall_short_of_budget_or_stopped_says_so() {
    let w = wall("cone", vec![across(4.0, 14.0)]);
    let (face, doc) = (w.face(), Document::default());
    let sheet = w.moved(1.0).unwrap().done.body;
    let run = |limit: u64, stop: &Stop, moved: bool| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        if moved {
            let done = offset_sheets(&w.body, &[(face, mm(1.0))], 0.01, &mut cx);
            done.map(|_| ()).map_err(|e| (e.kind(), format!("{e:?}")))
        } else {
            let done = thicken(&sheet, Thicken::Out(mm(THICK)), Join::Extend, &mut cx);
            done.map(|_| ()).map_err(|e| (e.kind(), format!("{e:?}")))
        }
    };
    for moved in [true, false] {
        // the least budget that is enough, by halving, and a ladder below it
        let clear = Stop::new();
        let (mut short, mut enough) = (0, 1 << 30);
        assert!(run(enough, &clear, moved).is_ok());
        while enough - short > 1 {
            let m = short + (enough - short) / 2;
            match run(m, &clear, moved) {
                Ok(()) => enough = m,
                Err((kind, e)) => {
                    assert_eq!(kind, ErrorKind::Exhausted, "{moved} {m}: {e}");
                    short = m;
                }
            }
        }
        println!("moved {moved}: {enough}");
        for k in 0..8 {
            let (kind, e) = run(short * k / 8, &clear, moved).unwrap_err();
            assert_eq!(kind, ErrorKind::Exhausted, "{moved} {k}: {e}");
        }
        let set = Stop::new();
        set.set();
        let (kind, e) = run(u64::MAX, &set, moved).unwrap_err();
        assert_eq!(kind, ErrorKind::Cancelled, "{moved}: {e}");
    }
}

/// The same walls with every face a spline: an option decides the shape, never the method.
#[test]
fn a_spline_copy_of_each_wall_is_moved_and_thickened_as_the_wall_is() {
    let walls = [
        wall("cone", vec![across(4.0, 14.0)]),
        wall("hollow", vec![]),
        wall("waist", vec![across(4.0, 14.0)]),
        wall("spline", vec![]),
    ]
    .map(|w| Wall {
        body: scx_bodyq::nurbs_twin(&w.body, &[]).unwrap().body,
        unsure: match (w.name, w.holes.len()) {
            ("cone", 1) => [5, 4],
            ("waist", 1) => [2, 2],
            _ => [0, 0],
        },
        ..w
    });
    all_right(&walls, &[1.0]);
}
