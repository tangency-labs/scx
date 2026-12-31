// Written for solidcorex. Apache-2.0.
//! A round along a block's top edge where a rib with leaning sides ends just below it, the rib's
//! own top edges rounded first (<https://github.com/tangency-labs/scx/issues/3436>). The round is
//! the block's own, cut off by the rib carried on into the block. An earlier round parts the feet
//! of the rib's top and side by its arc: each of the two walls alone, carried on, holds all that
//! lies past the other, and gave back what the round takes there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use std::sync::Arc;

use scx_blend::{Chamfer, Size};
use scx_brep::op::Proofs;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chamfer_under_overhang::half_space;
use crate::plan::as_nurbs;
use crate::sc::b3::{blend, g2_ask, polygon};
use crate::sc::b5::moved;
use crate::sc::{
    arc, blended, block, common, edge_at, extrude_in, extrude_xy, frame, line, round, sound, union,
    vol,
};

/// A rib under the edge y = 0, z = 30 of the block x -50..50, y 0..40, z 0..30: it stands 10 out of
/// the block's front, its top `below` under the edge, and reaches `half` to either side at its foot.
/// Its two sides (at -x and +x) lean so that it would be wider by `lean` for each mm into the
/// block, and the top edge of each is rounded by `rounds` first (0 for a sharp one).
#[derive(Clone, Copy)]
struct Rib {
    half: f64,
    below: f64,
    lean: [f64; 2],
    rounds: [f64; 2],
}

/// The block's front edge's length, and its height.
const LONG: f64 = 100.0;
const HIGH: f64 = 30.0;

impl Rib {
    /// The rib alone, to 1 into the block: the common part of two, each with one of the sides, so
    /// that two rounds can meet with nothing left of the top between them.
    fn alone(&self) -> Brep {
        self.reaching(1.0)
    }

    /// The same, to `into` into the block.
    fn reaching(&self, into: f64) -> Brep {
        let top = HIGH - self.below;
        let side = |i: usize| {
            let way = if i == 0 { -1.0 } else { 1.0 };
            let at = |y: f64| [way * (self.half + self.lean[i] * y), y];
            let (a, b) = (at(into), at(-10.0));
            let mut outline = vec![a, b, [-way * 30.0, -10.0], [-way * 30.0, into]];
            if i == 0 {
                outline.reverse();
            }
            let sharp = extrude_xy(polygon(&outline), Vec::new(), 0.0, top);
            if self.rounds[i] == 0.0 {
                return sharp;
            }
            let [x, y] = at(-5.0);
            round(&sharp, &[edge_at(&sharp, [x, y, top])], self.rounds[i]).unwrap()
        };
        common(&side(0), &side(1))
    }

    fn part(&self) -> Brep {
        union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &self.alone())
    }

    /// What a round of radius `r` along the edge takes off. At the depth `y = r (1 - cos u)` it takes
    /// all above `z = 30 - r + r sin u` but what the rib carried on holds. The rib's half-width there,
    /// `h` below its top, is `half + lean y`, less `c (s - sqrt(s^2 - (s - h)^2))` within the round `s`
    /// of that side, `c = sqrt(1 + lean^2)` its measure along x. The integral in `h` is in closed form
    /// from the height where the two sides meet; the one in `u` is the midpoint rule.
    fn taken(&self, r: f64) -> f64 {
        // the integral over h of a side's lack, from the top down
        let lack = |s: f64, h: f64| {
            if s == 0.0 {
                return 0.0;
            }
            let h = h.clamp(0.0, s);
            let g =
                |p: f64| 0.5 * (p * (s * s - p * p).max(0.0).sqrt() + s * s * fmath::asin(p / s));
            s * h - (g(s) - g(s - h))
        };
        let n = 400_000_u32;
        let mut held = 0.0;
        for i in 0..n {
            let u = (f64::from(i) + 0.5) / f64::from(n) * FRAC_PI_2;
            let y = r * (1.0 - fmath::cos(u));
            let deep = r - r * fmath::sin(u) - self.below;
            if deep <= 0.0 {
                break;
            }
            let c = self.lean.map(|l| (1.0 + l * l).sqrt());
            let wide = 2.0 * self.half + (self.lean[0] + self.lean[1]) * y;
            // where the two sides meet: only for sides alike
            let mut from = 0.0;
            let s = self.rounds[0];
            if s > 0.0 && self.rounds[1] == s && self.lean[0] == self.lean[1] {
                let e = 0.5 * wide / c[0];
                if e < s {
                    from = s - (s * s - (s - e) * (s - e)).sqrt();
                }
            }
            if deep <= from {
                continue;
            }
            let mut across = wide * (deep - from);
            for (c, s) in c.into_iter().zip(self.rounds) {
                across -= c * (lack(s, deep) - lack(s, from));
            }
            held += across * r * fmath::sin(u);
        }
        (1.0 - FRAC_PI_4) * r * r * LONG - held * FRAC_PI_2 / f64::from(n)
    }

    /// Rounds the block's edge by `r`: a sound solid, less [`Rib::taken`].
    fn round_takes(&self, what: &str, r: f64) -> f64 {
        let part = self.part();
        sound(what, &part);
        let want = self.taken(r);
        let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], r)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(what, &out);
        let got = vol(&part) - vol(&out);
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, not {want}"
        );
        got
    }
}

/// The issue's rib: 1 below the edge, wider into the block by 0.2.
const RIB: Rib = Rib {
    half: 10.0,
    below: 1.0,
    lean: [0.2, 0.2],
    rounds: [0.0, 0.5],
};

#[test]
fn a_round_over_a_leaning_rib_with_one_rounded_edge_stops_on_the_rib() {
    // the issue's numbers, worked out there apart from this file's
    let sharp = Rib {
        rounds: [0.0; 2],
        ..RIB
    };
    assert!((sharp.round_takes("sharp", 3.2) - 207.637).abs() < 1e-3);
    assert!((RIB.round_takes("one round", 3.2) - 207.680).abs() < 1e-3);
    let other = Rib {
        rounds: [0.5, 0.0],
        ..RIB
    };
    other.round_takes("the other side", 3.2);
}

#[test]
fn a_round_over_a_leaning_rib_with_both_edges_rounded_stops_on_the_rib() {
    let both = Rib {
        rounds: [0.5; 2],
        ..RIB
    };
    assert!((both.round_takes("both", 3.2) - 207.723).abs() < 1e-3);
    let unlike = Rib {
        rounds: [0.4, 1.3],
        lean: [0.05, 0.5],
        ..RIB
    };
    unlike.round_takes("unlike", 4.1);
}

#[test]
fn a_round_over_a_rib_narrower_at_the_block_stops_on_the_rib() {
    let rib = Rib {
        half: 10.0,
        below: 4.88,
        lean: [-0.2; 2],
        rounds: [1.83, 0.0],
    };
    assert!((rib.round_takes("one round", 6.74) - 971.793).abs() < 1e-3);
    let both = Rib {
        rounds: [1.83; 2],
        ..rib
    };
    both.round_takes("both", 6.74);
}

/// One side square to the block's front, its round's axis too.
#[test]
fn a_round_over_a_rib_with_one_leaning_side_stops_on_the_rib() {
    for rounds in [[0.0, 0.8], [0.8, 0.0], [0.8, 0.8]] {
        let rib = Rib {
            lean: [0.2, 0.0],
            rounds,
            ..RIB
        };
        rib.round_takes(&format!("rounds {rounds:?}"), 3.2);
    }
}

/// The rib's rounds are exactly as wide as the strip of the block left above its top.
#[test]
fn a_rib_round_as_wide_as_the_strip_above_it_stops_the_round() {
    for rounds in [[0.0, 1.0], [1.0, 1.0]] {
        let rib = Rib { rounds, ..RIB };
        rib.round_takes(&format!("rounds {rounds:?}"), 3.2);
    }
}

/// Moved and turned, so that no two coordinates of the shape are equal.
#[test]
fn a_round_over_a_rounded_rib_takes_the_same_wherever_the_part_lies() {
    let rib = Rib {
        rounds: [0.5, 0.8],
        ..RIB
    };
    let unit = |v: Vec3| v * (1.0 / v.length());
    let z = unit(Vec3::new(0.3, -0.5, 0.7));
    let x = unit(Vec3::new(0.9, 0.4, -0.1).cross(z));
    let to = Frame::new(Point3::new(12.3, -45.6, 7.89), z, x)
        .unwrap()
        .to_affine();
    let part = moved(&rib.part(), &to);
    sound("turned", &part);
    let at = to.apply(Point3::new(-49.0, 0.0, HIGH));
    let out = round(&part, &[edge_at(&part, [at.x, at.y, at.z])], 3.2).unwrap();
    sound("turned", &out);
    let (got, want) = (vol(&part) - vol(&out), rib.taken(3.2));
    assert!((got - want).abs() < 1e-5 * want, "{got}, not {want}");
}

/// The two rounds meet in a ridge that rises, or falls, into the block.
#[test]
fn a_round_over_a_rib_whose_two_rounds_meet_stops_on_the_rib() {
    for (lean, below, s, r, half, want) in [
        (0.1, 1.73, 2.07, 3.75, 1.181, 301.476),
        (0.1, 2.9, 2.25, 4.59, 1.692, 451.895),
    ] {
        let rib = Rib {
            half,
            below,
            lean: [lean; 2],
            rounds: [s; 2],
        };
        assert!((rib.round_takes("meeting", r) - want).abs() < 1e-3);
    }
    let falls = Rib {
        half: 1.6,
        below: 1.5,
        lean: [-0.1; 2],
        rounds: [2.0; 2],
    };
    falls.round_takes("falling", 3.6);
}

/// The round stays above the rib: nothing between the rib's walls is asked, whatever it is.
#[test]
fn a_round_that_stays_above_a_rounded_rib_is_the_whole_round() {
    let whole = |r: f64| (1.0 - FRAC_PI_4) * r * r * LONG;
    let got = RIB.round_takes("above", 0.8);
    assert!((got - whole(0.8)).abs() < 1e-9);
    let part = curvature_rib();
    let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 0.8).unwrap();
    sound("above a curvature round", &out);
    assert!((vol(&part) - vol(&out) - whole(0.8)).abs() < 1e-7);
}

/// The issue's rib with a round of its +x top edge that is no cylinder.
fn curvature_rib() -> Brep {
    let sharp = Rib {
        rounds: [0.0; 2],
        ..RIB
    }
    .part();
    let e = edge_at(&sharp, [9.0, -5.0, HIGH - 1.0]);
    blend(&sharp, &[g2_ask(vec![e], 0.5)]).unwrap()
}

/// Such a round is not carried on, and the rib's walls are not without it: a wall alone gives back
/// what the round takes past the other.
#[test]
fn a_round_over_a_rib_whose_edge_is_no_cylinder_is_refused() {
    let part = curvature_rib();
    let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 3.2);
    if let Ok(out) = out {
        panic!("built, less {}", vol(&part) - vol(&out));
    }
}

/// A rib whose top falls away from the edge, 0.5 below it at one side and 6 at the other, that lower
/// corner rounded by a round that is no cylinder. The blend does not come to that corner, so its
/// round is no reason to refuse. At the depth `y` the rib carried on holds, above the round's arc,
/// the triangle between the leaning side and the top: `h^2 / (2 t)`, `h` the top's height over the
/// arc at that side and `t` the top's slope.
#[test]
fn a_round_that_does_not_reach_the_corner_of_a_rib_builds_whatever_the_corner_is() {
    let (r, lean, t) = (3.2, 0.2, 0.275);
    let upright = Rib {
        below: 0.5,
        rounds: [0.0; 2],
        ..RIB
    };
    let rib = common(
        &upright.alone(),
        &half_space([-10.0, 0.0, 29.5], [t, 0.0, 1.0]),
    );
    let sharp = union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &rib);
    // the lower corner at the depth 5 of the rib: x = 9
    let corner = edge_at(&sharp, [9.0, -5.0, 29.5 - t * 19.0]);
    let part = blend(&sharp, &[g2_ask(vec![corner], 0.5)]).unwrap();
    let n = 400_000_u32;
    let mut held = 0.0;
    for i in 0..n {
        let u = (f64::from(i) + 0.5) / f64::from(n) * FRAC_PI_2;
        let y = r * (1.0 - fmath::cos(u));
        let h = 29.5 + t * lean * y - (HIGH - r + r * fmath::sin(u));
        if h > 0.0 {
            held += h * h / (2.0 * t) * r * fmath::sin(u);
        }
    }
    let want = (1.0 - FRAC_PI_4) * r * r * LONG - held * FRAC_PI_2 / f64::from(n);
    for (what, body) in [("sharp", &sharp), ("rounded", &part)] {
        let out = round(body, &[edge_at(body, [-49.0, 0.0, HIGH])], r)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(what, &out);
        let got = vol(body) - vol(&out);
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, not {want}"
        );
    }
}

/// The integral of `f(y, h)`, `y` in from the block's front and `h` down from its top, over what a
/// round of radius `r` takes off its section: the midpoint rule on 2000 points each way.
fn over_the_section(r: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let n = 2000_u32;
    let at = |i: u32| (f64::from(i) + 0.5) / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let u = at(i) * FRAC_PI_2;
        let y = r * (1.0 - fmath::cos(u));
        let deep = r - r * fmath::sin(u);
        let mut across = 0.0;
        for j in 0..n {
            across += f(y, at(j) * deep);
        }
        sum += across * deep * r * fmath::sin(u);
    }
    sum * FRAC_PI_2 / (f64::from(n) * f64::from(n))
}

/// How far a round of radius `s` on a corner stands back from the corner's side at `h` below its top.
fn back(s: f64, h: f64) -> f64 {
    if h < s {
        s - (s * s - (s - h) * (s - h)).sqrt()
    } else {
        0.0
    }
}

/// The rib's side cut after its top edge was rounded, where the round has turned by 60 degrees at
/// the block's front: the side leans in or out from there, the round no longer tangent to it.
#[test]
fn a_rib_cut_through_its_round_stops_the_round_at_the_cut() {
    let c = (1.0_f64 + 0.04).sqrt();
    let uncut = Rib {
        half: 10.0 + c * 0.5 * (1.0 - 0.75_f64.sqrt()),
        ..RIB
    };
    // with the top planed down after it too, the round is tangent to no wall
    for (lean, planed) in [
        (0.2, 0.0),
        (-0.2, 0.0),
        (0.6, 0.0),
        (0.2, 0.05),
        (-0.2, 0.05),
    ] {
        let uncut = Rib {
            below: 1.0 - planed,
            ..uncut
        };
        let mut rib = common(
            &uncut.alone(),
            &half_space([10.0, 0.0, 0.0], [1.0, -lean, 0.0]),
        );
        if planed > 0.0 {
            rib = common(&rib, &block([-60.0; 3], [120.0, 120.0, 59.0 + HIGH]));
        }
        let part = union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &rib);
        sound("cut", &part);
        let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 3.2).unwrap();
        sound("cut, rounded", &out);
        let got = vol(&part) - vol(&out);
        let want = over_the_section(3.2, |y, h| {
            if h < 1.0 {
                return LONG;
            }
            let right = uncut.half + 0.2 * y - c * back(0.5, h - uncut.below);
            LONG - (uncut.half + 0.2 * y) - right.min(10.0 + lean * y)
        });
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{lean} {planed}: {got}, not {want}"
        );
    }
}

/// At an edge of 60 degrees the round comes 1.73 radii in along the face. A rib's round that is no
/// cylinder 1.2 radii in is within its reach.
#[test]
fn a_round_that_can_not_be_carried_on_is_seen_at_a_sharp_edge() {
    let front = [0.0, -(0.75_f64.sqrt()), -0.5];
    let sloped = common(
        &block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]),
        &half_space([0.0, 0.0, HIGH], front),
    );
    let top = HIGH - 1.2 * 2.0 * 0.75_f64.sqrt();
    let outline = [[-8.0, -10.0], [8.0, -10.0], [14.0, 20.0], [-14.0, 20.0]];
    let rib = extrude_xy(polygon(&outline), Vec::new(), 10.0, top);
    let sharp = union(&sloped, &rib);
    let edge = edge_at(&sharp, [9.0, -5.0, top]);
    let part = blend(&sharp, &[g2_ask(vec![edge], 0.5)]).unwrap();
    sound("sloped", &part);
    let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 2.0);
    if let Ok(out) = out {
        panic!("built, less {}", vol(&part) - vol(&out));
    }
}

/// A rib with a falling top, its lower corner rounded, and a ledge standing at its side under that:
/// the walls do not all bound one convex piece, but the blend comes to none but the top.
#[test]
fn a_ledge_beside_a_rib_out_of_reach_changes_nothing() {
    let t = 0.275;
    let upright = Rib {
        below: 0.5,
        rounds: [0.0; 2],
        ..RIB
    };
    let rib = common(
        &upright.alone(),
        &half_space([-10.0, 0.0, 29.5], [t, 0.0, 1.0]),
    );
    let sharp = union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &rib);
    let corner = [9.0, -5.0, 29.5 - t * 19.0];
    let at = |b: &Brep| vec![edge_at(b, corner)];
    let mut wrong = Vec::new();
    for (what, rounded) in [
        ("cylinder", round(&sharp, &at(&sharp), 0.5).unwrap()),
        (
            "no cylinder",
            blend(&sharp, &[g2_ask(at(&sharp), 0.5)]).unwrap(),
        ),
    ] {
        let part = union(&rounded, &block([5.0, -6.0, 0.0], [11.0, 7.0, 15.0]));
        for r in [1.5, 3.2] {
            let want = over_the_section(r, |y, h| LONG - ((h - 0.5 + t * 0.2 * y) / t).max(0.0));
            let got = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], r)
                .map(|out| vol(&part) - vol(&out));
            if !got.is_ok_and(|got| (got - want).abs() < 1e-4 * want) {
                wrong.push((what, r));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The rib as high as the block: the picked edge ends on the arc of the rib's round.
#[test]
fn a_round_that_ends_on_a_ribs_round() {
    let rib = Rib { below: 0.0, ..RIB };
    let part = rib.part();
    let c = (1.0_f64 + 0.04).sqrt();
    let want = over_the_section(3.2, |y, h| 40.0 - 0.2 * y + c * back(0.5, h));
    let got = round(&part, &[edge_at(&part, [49.0, 0.0, HIGH])], 3.2).map(|out| {
        sound("flush", &out);
        vol(&part) - vol(&out)
    });
    assert!(got.is_ok_and(|got| (got - want).abs() < 1e-5 * want));
}

/// The way round for a rib whose round is not carried on: the block's edge first, then the rib.
#[test]
fn rounding_the_edge_before_the_rib_is_joined_gives_the_same_solid() {
    let plain = block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]);
    let rounded = round(&plain, &[edge_at(&plain, [-49.0, 0.0, HIGH])], 3.2).unwrap();
    let after = union(&rounded, &RIB.reaching(6.0));
    sound("rib joined after", &after);
    let want = vol(&RIB.part()) - RIB.taken(3.2);
    assert!((vol(&after) - want).abs() < 1e-7 * want);
    let sharp = Rib {
        rounds: [0.0; 2],
        ..RIB
    }
    .reaching(6.0);
    let edge = edge_at(&sharp, [9.0, -5.0, HIGH - 1.0]);
    let rib = blend(&sharp, &[g2_ask(vec![edge], 0.5)]).unwrap();
    sound("curvature rib joined after", &union(&rounded, &rib));
}

/// A pad on the block's front with one leaning flat side towards the block's edge, `gap` under it at
/// the front, the rest of its outline two arcs that end on that flat: of one circle, or of two.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pad {
    One,
    Two,
}

impl Pad {
    /// The two arcs' centres and radii, first the right one: along x from the pad's middle.
    const fn circles(self) -> [(f64, f64); 2] {
        match self {
            Self::One => [(0.0, 6.0), (0.0, 6.0)],
            Self::Two => [(-2.0, 6.0), (2.0, 5.0)],
        }
    }

    /// How high the flat stands over the arcs' centres at the front.
    fn over(self) -> f64 {
        match self {
            Self::One => 6.0 * 0.75_f64.sqrt(),
            Self::Two => 2.0,
        }
    }

    fn alone(self, x: f64, gap: f64, lean: f64) -> Brep {
        let [(a, r), (b, s)] = self.circles();
        let z = HIGH - gap - self.over();
        // where the two circles cross, seen from their middle
        let (cross, high) = if self == Self::One {
            (0.0, r)
        } else {
            let at = (r * r - s * s - a * a + b * b) / (2.0 * (b - a));
            (at, (r * r - (at - a) * (at - a)).sqrt())
        };
        let turn = |c: f64| fmath::atan2(high, cross - c);
        let (t, w) = (turn(a), turn(b));
        let outline = vec![
            arc([x + a, z], r, -t, 2.0 * t),
            arc([x + b, z], s, w, 2.0 * (core::f64::consts::PI - w)),
        ];
        let f = frame([0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        common(
            &extrude_in(&f, outline, Vec::new(), 0.0, 11.0),
            &half_space([x, 0.0, HIGH - gap], [0.0, -lean, 1.0]),
        )
    }

    /// Its width carried on into the block, `y` in and `h` below the block's top.
    fn wide(self, gap: f64, lean: f64, y: f64, h: f64) -> f64 {
        if h < gap - lean * y {
            return 0.0;
        }
        let up = gap + self.over() - h;
        let [(a, r), (b, s)] = self.circles();
        let half = |r: f64| (r * r - up * up).max(0.0).sqrt();
        ((a + half(r)) - (b - half(s))).max(0.0)
    }
}

/// A flat side that cuts the round outline of a pad is not a wall whose edge was rounded: the outline
/// comes back to it. The blend clear of the pad with a rib beside it, just at its flat, and past it.
#[test]
fn a_pad_cut_flat_across_its_round_outline_stops_the_round() {
    let mut wrong = Vec::new();
    for pad in [Pad::One, Pad::Two] {
        for lean in [0.2, -0.2] {
            for (gap, rib) in [(5.0, true), (3.0, false), (1.0, false)] {
                let (beside, whole) = if rib {
                    (RIB.part(), RIB.taken(3.2))
                } else {
                    let block = block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]);
                    (block, (1.0 - FRAC_PI_4) * 3.2 * 3.2 * LONG)
                };
                let part = union(&beside, &pad.alone(-30.0, gap, lean));
                sound("pad", &part);
                let want = whole - over_the_section(3.2, |y, h| pad.wide(gap, lean, y, h));
                let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 3.2);
                let got = out.map(|out| vol(&part) - vol(&out));
                if !got
                    .as_ref()
                    .is_ok_and(|got| (got - want).abs() < 1e-6 * want)
                {
                    wrong.push(format!("{pad:?} {lean} {gap}: {got:?}, not {want}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// What a round of radius `r` along the block's top edge takes off beside `pad`, a part that is
/// carried on into the block with nothing changed but `into`: the block rounded without it, less
/// what the longer pad holds of the block.
fn less_the_pad(pad: &Brep, r: f64) -> f64 {
    let plain = block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]);
    let rounded = round(&plain, &[edge_at(&plain, [-49.0, 0.0, HIGH])], r).unwrap();
    vol(&plain) - vol(&union(&rounded, &common(pad, &plain)))
}

/// A pad with a leaning top and a round lower end, its sides tangent to the arc: they never meet, so
/// there is no corner to ask of. The end lies far under the blend, and the walls stop the round as
/// they do without it.
#[test]
fn a_pad_with_a_round_end_out_of_reach_stops_the_round() {
    for (centre, t) in [(20.0, 0.1), (12.0, -0.1)] {
        // seen from the front: x along the edge, the second coordinate up
        let outline = vec![
            arc(
                [0.0, centre],
                6.0,
                -core::f64::consts::PI,
                core::f64::consts::PI,
            ),
            line([6.0, centre], [6.0, 40.0]),
            line([6.0, 40.0], [-6.0, 40.0]),
            line([-6.0, 40.0], [-6.0, centre]),
        ];
        let f = frame([0.0, 10.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let long = common(
            &extrude_in(&f, outline, Vec::new(), 0.0, 20.0),
            &half_space([0.0, 0.0, HIGH - 1.0], [0.0, t, 1.0]),
        );
        let short = common(&long, &block([-20.0, -20.0, 0.0], [40.0, 20.5, HIGH]));
        let part = union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &short);
        let want = less_the_pad(&long, 3.2);
        let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 3.2)
            .unwrap_or_else(|e| panic!("{centre} {t}: {e:?}"));
        sound("round end", &out);
        let got = vol(&part) - vol(&out);
        assert!(
            (got - want).abs() < 1e-7 * want,
            "{centre} {t}: {got}, not {want}"
        );
    }
}

/// The rib's rounds written as splines are the cylinders they stand for.
#[test]
fn a_rib_s_rounds_written_as_splines_stop_the_round_too() {
    let rib = Rib {
        rounds: [0.5, 0.8],
        ..RIB
    };
    let mut part = rib.part();
    let rounds: Vec<_> = part
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(rounds.len(), 2);
    for f in rounds {
        part = as_nurbs(&part, f);
    }
    let out = round(&part, &[edge_at(&part, [-49.0, 0.0, HIGH])], 3.2).unwrap();
    sound("spline rounds", &out);
    let (got, want) = (vol(&part) - vol(&out), rib.taken(3.2));
    assert!((got - want).abs() < 1e-5 * want, "{got}, not {want}");
}

/// `edge` of `body`, an arc, written as a rational curve of two parts, the one that holds its farthest place
/// along x in the first `b` of its parameter: the same points, read at another pace.
fn paced(body: &Brep, edge: EdgeId, b: f64) -> Brep {
    let mut draft = body.edit();
    let geom = draft.edge_mut(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = &geom.shape else {
        panic!("no curve");
    };
    let arc = curve.nurbs_over(*interval).unwrap();
    let curve = Curve::Nurbs(Arc::new(arc.clone()));
    let ends = arc.domain();
    let at = |i: i32| ends.evaluate(f64::from(i) / 1000.0);
    let x = |i: i32| curve.point(at(i)).x;
    let far = (0..=1000).max_by(|&i, &j| x(i).total_cmp(&x(j))).unwrap();
    assert!(0 < far && far < 1000, "the farthest place is an end: {far}");
    let cut = at(far + (1000 - far) * 4 / 5);
    let two = arc.insert_knot(cut, 2).unwrap();
    // (the cut's knot is as often there as the degree, so each part has a pace of its own)
    let knots = two.knots().iter().map(|&t| {
        if t <= cut {
            b * (t - ends.min()) / (cut - ends.min())
        } else {
            b + (1.0 - b) * (t - cut) / (ends.max() - cut)
        }
    });
    let knots = KnotVector::new(2, knots.collect()).unwrap();
    let weights = two.weights().map(<[f64]>::to_vec);
    let again = NurbsCurve::<3>::new(knots, two.points().to_vec(), weights).unwrap();
    let interval = again.domain();
    geom.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(again)),
        interval,
    };
    let doc = Document::default();
    for f in body.faces().map(scx_brep::Face::id) {
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f, &doc, Proofs::Prove, budget, &stop)
            .unwrap();
    }
    draft.finish(&doc).map_err(|unfit| unfit.cause).unwrap().0
}

/// A pad as high as the block, its side leaning out over the block's front from the end of the picked edge
/// to a corner 4 along it and 4 down, back under that, the corner rounded by 2 first. The arc of that round
/// on the block's front reaches farthest along the edge between its ends. The walls and the round hold the
/// blend, the same however the arc is written.
#[test]
fn a_rib_s_round_holds_the_blend_however_its_arc_is_written() {
    // seen from the front: x along the edge, the second coordinate up
    let outline = polygon(&[[-20.0, 15.0], [15.0, 15.0], [0.0, HIGH], [-20.0, HIGH]]);
    let f = frame([0.0, 10.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sharp = common(
        &extrude_in(&f, outline, Vec::new(), 0.0, 20.0),
        &half_space([4.0, 0.0, HIGH - 4.0], [1.0, 0.1, -0.6]),
    );
    let long = round(&sharp, &[edge_at(&sharp, [4.0, 0.0, HIGH - 4.0])], 2.0).unwrap();
    let short = common(&long, &block([-30.0, -20.0, 0.0], [60.0, 20.5, HIGH]));
    let part = union(&block([-50.0, 0.0, 0.0], [LONG, 40.0, HIGH]), &short);
    // the arc's middle on the block's front
    let arc = part
        .edges()
        .find(|e| {
            let mid = match e.shape() {
                EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
                EdgeShape::Collapsed => return false,
            };
            let near = (mid.x - 3.4).abs() < 0.6 && (mid.z - 26.0).abs() < 1.0;
            mid.y.abs() < 1e-9 && near
        })
        .unwrap()
        .id();
    // the block from x = -10 on, blended along all its edge, and the pad carried on into it. The round
    // comes past the arc, the chamfer ends on the side above it
    let beside = block([-10.0, 0.0, 0.0], [60.0, 40.0, HIGH]);
    let chamfered = |b: &Brep, edge: EdgeId| {
        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5)));
        blended(b, &[edge], size, Section::Chord)
    };
    let paces = [0.5, 1e-5, 1e-8, 1e-9].map(Some);
    for (what, chamfer) in [("round", false), ("chamfer", true)] {
        let made = |b: &Brep| {
            let edge = edge_at(b, [40.0, 0.0, HIGH]);
            if chamfer {
                chamfered(b, edge)
            } else {
                round(b, &[edge], 8.0)
            }
        };
        let plain = made(&beside).unwrap();
        let want = vol(&beside) - vol(&union(&plain, &common(&long, &beside)));
        for pace in [None].into_iter().chain(paces) {
            let part = pace.map_or_else(|| part.clone(), |b| paced(&part, arc, b));
            sound("the part", &part);
            let out = match made(&part) {
                Ok(out) => out,
                // (an arc most of which lies in a billionth of its parameter may be refused)
                Err(_) if pace == Some(1e-9) => continue,
                Err(e) => panic!("{what} {pace:?}: {e:?}"),
            };
            sound("held by the rib", &out);
            let got = vol(&part) - vol(&out);
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{what} {pace:?}: {got}, not {want}"
            );
        }
    }
}
