// Written for solidcorex. Apache-2.0.
//! Row PF10771: a boss with sharp uprights and walls that lean in, on a cube, its foot blended so
//! wide that the corner where two walls' bands meet runs out over the cube's edge. The bands meet on
//! their mitre, as they do on the top; the body is the whole blend's, kept within the cube's sides
//! carried on up.
//!
//! At each height the foot's outline is moved out by what the blend has there, its corners kept, and
//! cut to the cube's square, so the volume is one integral over the section.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::blend::Section;
use scx_taper::{Corner, Span, Taper};
use scx_testkit::bodies::made;

use crate::sc::polygon;

const SIDE: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The axes the body stands along: the world's, or turned in space, where a wall square to an edge is so
/// but for rounding.
fn axes(spun: bool) -> [Vec3; 3] {
    let (x, z) = if spun {
        (
            Vec3::new(6.0, 2.0, -3.0) * (1.0 / 7.0),
            Vec3::new(2.0, 3.0, 6.0) * (1.0 / 7.0),
        )
    } else {
        (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
    };
    [x, z.cross(x), z]
}

/// A foot of `sides` equal sides, each `inner` off its centre `at`, the first one's normal at `turn`.
#[derive(Clone, Copy, Debug)]
struct Foot {
    sides: u32,
    inner: f64,
    at: [f64; 2],
    turn: f64,
}

/// In the circle of 6, a corner towards +y.
const TRIANGLE: Foot = Foot {
    sides: 3,
    inner: 3.0,
    at: [0.0, 0.0],
    turn: -FRAC_PI_2,
};
const SQUARE: Foot = Foot {
    sides: 4,
    inner: 6.0,
    at: [0.0, 0.0],
    turn: 0.0,
};

impl Foot {
    /// The outline moved out by `off`, its corners kept.
    fn outline(&self, off: f64) -> Vec<[f64; 2]> {
        let half = PI / f64::from(self.sides);
        let far = (self.inner + off) / fmath::cos(half);
        (0..self.sides)
            .map(|k| {
                let a = self.turn + half * f64::from(2 * k + 1);
                [
                    self.at[0] + far * fmath::cos(a),
                    self.at[1] + far * fmath::sin(a),
                ]
            })
            .collect()
    }

    /// The cube of 20 with its top at `z = 0`, and the boss on it, 10 high.
    fn body(&self, lean: f64, spun: bool) -> Brep {
        let doc = Document::default();
        let frame = |o: [f64; 3]| {
            let [x, y, z] = axes(spun);
            Frame::new(Point3::ORIGIN + x * o[0] + y * o[1] + z * o[2], z, x).unwrap()
        };
        let block = made::block(&frame([-SIDE, -SIDE, -20.0]), [20.0; 3].map(mm), &doc).unwrap();
        with_cx(Proofs::Prove, |cx| {
            let segments = polygon(&self.outline(0.0));
            let region = Region::new(segments, Vec::new(), cx.doc.resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(10.0));
            let taper = Taper::new(lean, Corner::Extend);
            let boss = scx_taper::extrude(&region, &frame([0.0; 3]), span, taper, cx).unwrap();
            boolean(&block.body, &boss.body, BooleanOp::Union, cx)
        })
        .unwrap()
        .body
    }
}

fn foot(body: &Brep, spun: bool) -> Vec<EdgeId> {
    let on = |p: Point3| {
        let [x, y, z] = axes(spun).map(|a| (p - Point3::ORIGIN).dot(a).abs());
        z < 1e-9 && x.max(y) < SIDE - 1e-6
    };
    body.edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect()
}

fn area(p: &[[f64; 2]]) -> f64 {
    let next = p.iter().cycle().skip(1);
    0.5 * p
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
}

/// The part of the convex outline `p` within the cube's square.
fn within_the_square(mut p: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    for (axis, sign) in [(0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0)] {
        let past = |q: [f64; 2]| sign * q[axis] - SIDE;
        let mut kept = Vec::new();
        for (i, &a) in p.iter().enumerate() {
            let b = p[(i + 1) % p.len()];
            let (u, w) = (past(a), past(b));
            if u <= 0.0 {
                kept.push(a);
            }
            if u * w < 0.0 {
                let t = u / (u - w);
                kept.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        }
        p = kept;
    }
    p
}

/// The cube, the boss, and what the blend adds: `at` gives the section's height and how far off the
/// foot it stands there, over 0 to 1. Halves 40 times about each place where a corner or a side
/// passes the square's, so no kink of the integrand stands inside a step.
fn want(foot: &Foot, lean: f64, at: impl Fn(f64) -> [f64; 2]) -> f64 {
    let slope = fmath::tan(lean);
    let square = [[SIDE, SIDE], [-SIDE, SIDE], [-SIDE, -SIDE], [SIDE, -SIDE]];
    let key = |u: f64| {
        let off = at(u)[1];
        let half = PI / f64::from(foot.sides);
        let corners = foot
            .outline(off)
            .into_iter()
            .flatten()
            .map(|x| x.abs() > SIDE);
        let sides = (0..foot.sides).flat_map(|k| {
            let a = foot.turn + 2.0 * half * f64::from(k);
            square.map(|q| {
                let [x, y] = [q[0] - foot.at[0], q[1] - foot.at[1]];
                x * fmath::cos(a) + y * fmath::sin(a) > foot.inner + off
            })
        });
        corners.chain(sides).collect::<Vec<bool>>()
    };
    let mut ends = vec![0.0];
    for k in 0..200 {
        let (mut lo, hi) = (f64::from(k) / 200.0, f64::from(k + 1) / 200.0);
        while key(lo) != key(hi) {
            let (mut a, mut b) = (lo, hi);
            for _ in 0..50 {
                let mid = 0.5 * (a + b);
                if key(mid) == key(lo) {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            ends.push(b);
            lo = b;
        }
        ends.push(hi);
    }
    let node = 0.6_f64.sqrt();
    let mut added = 0.0;
    for w in ends.windows(2) {
        let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        for (x, weight) in [(-node, 5.0 / 9.0), (0.0, 8.0 / 9.0), (node, 5.0 / 9.0)] {
            let u = mid + half * x;
            let [z, off] = at(u);
            let rise = (at(u + 1e-6)[0] - at(u - 1e-6)[0]) / 2e-6;
            let ring =
                area(&within_the_square(foot.outline(off))) - area(&foot.outline(-z * slope));
            added += weight * half * rise * ring;
        }
    }
    let boss = [0.0, 5.0, 10.0].map(|z| area(&foot.outline(-z * slope)));
    8000.0 + 10.0 / 6.0 * (boss[0] + 4.0 * boss[1] + boss[2]) + added
}

fn blended(
    (body, spun): (&Brep, bool),
    size: f64,
    section: Section,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let size = match section {
        Section::Circle => Size::Radius(mm(size)),
        _ => Size::Chamfer(Chamfer::Equal(mm(size))),
    };
    let ask = BlendAsk {
        edges: foot(body, spun),
        size,
        section,
    };
    with_cx(proofs, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .map(|b| b.done.body)
}

/// The user's triangle: at 2.4 the tip alone is past the cube's edge (2.182 is where it meets it), at 3
/// not yet the other two corners, at 5 those too, at 8 the whole side opposite the tip. Turned, moved
/// off centre, leaning 10; a square past two sides at every corner; chamfers. Each again turned in space.
#[test]
fn a_sharp_foot_blended_past_the_sides_is_cut_by_them_carried_on() {
    let turned = Foot {
        at: [1.5, -1.0],
        turn: TRIANGLE.turn + 0.35,
        ..TRIANGLE
    };
    // here the band of one side is past the cube's all along
    let beside = Foot {
        at: [-3.0, -2.0],
        turn: TRIANGLE.turn + PI / 9.0,
        ..TRIANGLE
    };
    let mut failed = Vec::new();
    for (foot, lean, size, section) in [
        (TRIANGLE, 5.0, 2.4, Section::Circle),
        (TRIANGLE, 5.0, 3.0, Section::Circle),
        (TRIANGLE, 5.0, 5.0, Section::Circle),
        (TRIANGLE, 5.0, 8.0, Section::Circle),
        (TRIANGLE, 10.0, 5.0, Section::Circle),
        (turned, 5.0, 4.0, Section::Circle),
        (beside, 5.0, 5.0, Section::Circle),
        (SQUARE, 5.0, 5.0, Section::Circle),
        (TRIANGLE, 5.0, 3.0, Section::Chord),
    ] {
        let lean: f64 = lean / 360.0 * TAU;
        // half the opening between wall and floor, and how far off the foot the blend stands
        let half = PI / 4.0 - lean / 2.0;
        let want = if section == Section::Circle {
            let out = size * fmath::tan(half);
            want(&foot, lean, |u| {
                let w = 2.0 * half * u;
                [size * (1.0 - fmath::cos(w)), out - size * fmath::sin(w)]
            })
        } else {
            let (up, back) = (size * fmath::cos(lean), size * fmath::sin(lean));
            want(&foot, lean, |u| [up * u, size - (size + back) * u])
        };
        for (proofs, spun) in [
            (Proofs::Prove, false),
            (Proofs::Sample, false),
            (Proofs::Prove, true),
        ] {
            let what = format!("{proofs:?} {foot:?} spun {spun} lean {lean} {section:?} {size}");
            let body = foot.body(lean, spun);
            let made = match blended((&body, spun), size, section, proofs) {
                Ok(b) => b,
                Err(e) => {
                    failed.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&made, cx, Scope::Full).unwrap().class
            });
            let v = vol(&made);
            if class != Class::Solid || (v - want).abs() > 1e-6 {
                failed.push(format!("{what}: {class:?}, {v} for {want}"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Walls that stand square to the floor: the ball swings round the upright edge, and what it leaves
/// there is no mitre. Past the cube's edge that corner is not built, and the mitre must not stand in
/// for it.
#[test]
fn an_upright_foot_past_the_sides_is_no_mitre() {
    let body = SQUARE.body(0.0, false);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(blended((&body, false), 5.0, Section::Circle, proofs).is_err());
    }
}
