// Written for solidcorex. Apache-2.0.
//! Issue 4374: a part with a bore, both rims of the bore rounded or chamfered, cut by a flat side
//! that all but touches the bore. The bore is the waist of its rounds, so a flat a hair inside it
//! meets each round in the two branches of a hyperbola, which leave the rim along each other. The
//! walk round the round's face took the rim for the next edge and the cut was refused
//! (`imprint_trace`).
//!
//! Expected volumes: the area of a disc's segment beyond the flat, less the bore's own segment at
//! each height, integrated over the height by the midpoint rule.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::b3::{chamfer_ask, edges_at, frame, mm, p3, round_ask, vol, with_cx};
use core::f64::consts::{FRAC_PI_2, PI};
use scx_blend::{BlendOptions, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

/// Where the part stands: its origin, and how far it is turned about its axis.
type Place = ([f64; 3], f64);
const ORIGIN: Place = ([0.0; 3], 0.0);
const FAR: Place = ([300.3, -170.7, 55.1], 0.0);
const TURNED: Place = ([12.3, 4.5, -6.7], 0.7);

/// A cylinder of radius `outer`, `high`, with a bore of radius `bore`, its rims taken by `size`.
#[derive(Debug, Clone, Copy)]
struct Part {
    outer: f64,
    bore: f64,
    high: f64,
    size: f64,
    round: bool,
}

const LARGE: Part = Part {
    outer: 10.0,
    bore: 5.0,
    high: 14.0,
    size: 1.0,
    round: true,
};
const SMALL: Part = Part {
    outer: 8.0,
    bore: 4.5,
    high: 9.0,
    size: 0.6,
    round: true,
};

const CHAMFERED: Part = Part {
    round: false,
    ..LARGE
};

/// The area of a disc of radius `r` past a line `c` from its centre.
fn segment(r: f64, c: f64) -> f64 {
    if c >= r {
        return 0.0;
    }
    r * r * fmath::acos(c / r) - c * (r * r - c * c).sqrt()
}

impl Part {
    /// The volume past the flat at `c`, and of the whole part.
    fn volumes(self, c: f64) -> [f64; 2] {
        let at = |r: f64| {
            [
                segment(self.outer, c) - segment(r, c),
                PI * (self.outer * self.outer - r * r),
            ]
        };
        let straight = at(self.bore).map(|a| a * (self.high - 2.0 * self.size));
        let n = 20_000;
        let mut sum = straight;
        for i in 0..n {
            let t = (f64::from(i) + 0.5) / f64::from(n);
            // the rim's radius over the bore's, and the step of the height
            let (out, dz) = if self.round {
                let a = t * FRAC_PI_2;
                (1.0 - fmath::sin(a), fmath::sin(a) * FRAC_PI_2)
            } else {
                (t, 1.0)
            };
            let area = at(self.bore + self.size * out);
            for (s, a) in sum.iter_mut().zip(area) {
                *s += 2.0 * a * dz * self.size / f64::from(n);
            }
        }
        sum
    }

    /// The part and the block whose flat side is `gap` inside the bore, its seams at `seam`.
    fn bodies(self, (o, turn): Place, seam: f64, gap: f64, spline: bool) -> [Brep; 2] {
        let at = |x: f64, y: f64, z: f64| {
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            let [a, b, h] = o;
            p3(a + x * c - y * s, b + x * s + y * c, h + z)
        };
        let way = |a: f64| Vec3::new(fmath::cos(a + turn), fmath::sin(a + turn), 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let rod = |z: f64, r: f64, h: f64| {
            let f = frame(at(0.0, 0.0, z), up, way(seam));
            with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
                .unwrap()
                .body
        };
        let (solid, bore) = (
            rod(0.0, self.outer, self.high),
            rod(-1.0, self.bore, self.high + 2.0),
        );
        let b = with_cx(|cx| boolean(&solid, &bore, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let (s, c) = (fmath::sin(1.0), fmath::cos(1.0));
        let rim = |z: f64| at(self.bore * c, self.bore * s, z);
        let picks = edges_at(&b, &[rim(0.0), rim(self.high)]);
        let ask = if self.round {
            round_ask(picks, self.size)
        } else {
            chamfer_ask(picks, self.size)
        };
        let b = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body;
        let f = frame(at(self.bore - gap, -20.0, -5.0), up, way(0.0));
        let block =
            with_cx(|cx| scx_make::block(&f, [mm(20.0), mm(40.0), mm(self.high + 10.0)], cx))
                .unwrap()
                .body;
        if spline {
            [b, block].map(|x| scx_bodyq::nurbs_twin(&x, &[]).unwrap().body)
        } else {
            [b, block]
        }
    }
}

/// What is wrong with the cut and the common part of `part`, in both orders of the operands.
fn wrong(part: Part, place: Place, seam: f64, gap: f64, spline: bool) -> Vec<String> {
    let [b, block] = part.bodies(place, seam, gap, spline);
    let [past, whole] = part.volumes(part.bore - gap);
    let mut list = Vec::new();
    for (x, y, op, want) in [
        (&b, &block, BooleanOp::Subtract, whole - past),
        (&b, &block, BooleanOp::Intersect, past),
        (&block, &b, BooleanOp::Intersect, past),
    ] {
        let first = if core::ptr::eq(x, &raw const b) {
            "part"
        } else {
            "block"
        };
        let says = match with_cx(|cx| boolean(x, y, op, cx)) {
            Err(e) => format!("refused: {e}"),
            Ok(made) => {
                let found =
                    with_cx(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full)).unwrap();
                let off = vol(&made.body) - want;
                // the wedges under the resolution that go hold less than this
                if off.abs() > 2e-3 {
                    format!("volume off by {off:e}")
                } else if !found.is_clean() || found.class != scx_check::Class::Solid {
                    format!("{found:?}")
                } else {
                    continue;
                }
            }
        };
        list.push(format!(
            "{part:?} at {place:?} seam {seam} gap {gap:e} spline {spline} {op:?} {first} first: {says}"
        ));
    }
    list
}

/// The cases that are wrong, each `(part, place, seam, gap, spline)`.
fn assert_right(cases: &[(Part, Place, f64, f64, bool)]) {
    let list: Vec<String> = cases
        .iter()
        .flat_map(|&(part, place, seam, gap, spline)| wrong(part, place, seam, gap, spline))
        .collect();
    assert!(
        list.is_empty(),
        "{} wrong:\n{}",
        list.len(),
        list.join("\n")
    );
}

/// The flat a hair inside the bore, up to the resolution: the walk round the round's face at the
/// corner its two section curves share.
#[test]
fn a_flat_inside_a_rounded_bore_cuts() {
    assert_right(&[
        (LARGE, ORIGIN, 0.6131, 1e-6, false),
        (LARGE, ORIGIN, 2.0, 1e-7, false),
        (LARGE, FAR, 0.6131, 5e-6, false),
        (LARGE, TURNED, 0.6131, 1e-5, false),
        (SMALL, TURNED, 0.6131, 5e-6, false),
    ]);
}

/// The same with both bodies on splines.
#[test]
fn a_flat_inside_a_rounded_bore_cuts_on_splines() {
    assert_right(&[
        (LARGE, ORIGIN, 0.6131, 1e-6, true),
        (SMALL, ORIGIN, 2.0, 5e-6, true),
    ]);
}

/// The flat a hair past the bore, the round's seam ending at the touch: the wall between goes where
/// it is thinner than the resolution, and the seam joins nothing across what is left.
#[test]
fn a_flat_past_a_rounded_bore_checks_clean() {
    assert_right(&[
        (LARGE, ORIGIN, 0.0, -1e-6, false),
        (LARGE, TURNED, 0.0, -1e-7, false),
        (SMALL, ORIGIN, 0.0, -5e-6, false),
    ]);
}

/// A wall the resolution thick but for a rounding, or for a strip no wider than the resolution's
/// own reach, stays.
#[test]
fn a_wall_the_resolution_thick_stays() {
    assert_right(&[
        (CHAMFERED, FAR, 0.6131, -1e-5, false),
        (LARGE, FAR, 0.6131, -1e-5, false),
        (LARGE, FAR, 0.0, -1e-5, false),
        (LARGE, ORIGIN, 0.6131, -9.999_99e-6, false),
    ]);
}
