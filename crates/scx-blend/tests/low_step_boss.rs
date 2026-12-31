// Written for solidcorex. Apache-2.0.
//! A boss on the wall of a step, both long edges of that wall rounded in one blend: what the boss
//! stands on goes with the rounds, and it stands on what they leave, as if it had been joined to the
//! rounded step. On a wall lower than the two rounds together the foot's round rolls on the top's
//! ([`low_step_pairs`](crate::low_step_pairs)), and the boss may stand on both.
//!
//! The step is 30 long, its wall at y = 10 between the floor z = 0 and the top z = `h`. Volumes are
//! summed from the section, the pins from their chords over it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_in, frame, mm, polygon, sound, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LONG: f64 = 30.0;
const WALL: f64 = 10.0;
const DEEP: f64 = 20.0;
const UNDER: f64 = 10.0;

/// A round pin of radius `b` along y, its axis at `x` and `z`, standing `out` out of the wall.
#[derive(Clone, Copy, Debug)]
struct Pin {
    x: f64,
    z: f64,
    b: f64,
    out: f64,
}

impl Pin {
    /// From its end to 6 behind the wall.
    fn body(self) -> Brep {
        let at = frame(
            [self.x, WALL - self.out, self.z],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        );
        with_cx(|cx| {
            scx_make::cylinder(&at, mm(self.b), mm(self.out + 6.0), cx)
                .unwrap()
                .body
        })
    }
}

fn step(h: f64) -> Brep {
    union(
        &block([0.0, 0.0, -UNDER], [LONG, DEEP, UNDER]),
        &block([0.0, WALL, -UNDER], [LONG, DEEP - WALL, UNDER + h]),
    )
}

/// The step with its top edge rounded `t` and its foot `f`, and `pins` joined to that.
fn truth(h: f64, [t, f]: [f64; 2], pins: &[Pin]) -> f64 {
    // the two circles in the section, (y, z): the top's touches the wall, the foot's the wall or the top's
    let apart = (h - t - f).min(0.0);
    let top = (WALL + t, h - t);
    let foot = (top.0 - ((t + f) * (t + f) - apart * apart).sqrt(), f);
    let lean = fmath::asin(apart / (t + f));
    // `y` of the rounded wall at a height, in three runs of heights
    let mut sum = DEEP * UNDER * LONG;
    let mut run = |n: u32, at: &dyn Fn(f64) -> (f64, f64)| {
        for i in 0..n {
            let [(y0, z0), (y1, z1)] = [0.0, 1.0].map(|d| at((f64::from(i) + d) / f64::from(n)));
            let (y, z) = (0.5 * (y0 + y1), 0.5 * (z0 + z1));
            let mut across = LONG * (DEEP - y);
            for p in pins {
                let c = (p.b * p.b - (z - p.z) * (z - p.z)).max(0.0).sqrt();
                across += 2.0 * c * (y - (WALL - p.out)).max(0.0);
            }
            sum += across * (z1 - z0);
        }
    };
    // up the foot's circle to where it leaves for the wall or the top's
    run(20_000, &|s| {
        let a = -FRAC_PI_2 + s * (FRAC_PI_2 + lean);
        (foot.0 + f * fmath::cos(a), foot.1 + f * fmath::sin(a))
    });
    let (from, to) = (f, h - t);
    if from < to {
        run(20_000, &|s| (WALL, from + s * (to - from)));
    }
    run(20_000, &|s| {
        let a = s * (FRAC_PI_2 + lean) - lean;
        (top.0 - t * fmath::cos(a), top.1 + t * fmath::sin(a))
    });
    sum
}

/// `b` with the edges at the points of each ask rounded, in one blend.
fn rounded(b: &Brep, asks: &[([f64; 3], f64)], proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(p, r)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    blend_with(b, &asks, &BlendOptions::default(), cx)
        .map(|m| m.done.body)
        .map_err(|e| format!("{e} | {e:?}"))
}

/// The step with `pins` first, then the two rounds, whichever edge is named first: the section's volume.
#[track_caller]
fn stands(h: f64, [t, f]: [f64; 2], pins: &[Pin]) {
    let part = pins.iter().fold(step(h), |b, p| union(&b, &p.body()));
    let want = truth(h, [t, f], pins);
    let (top, foot) = (([1.0, WALL, h], t), ([1.0, WALL, 0.0], f));
    for proofs in MODES {
        for asks in [[top, foot], [foot, top]] {
            let what = format!(
                "h {h} top {t} foot {f} {pins:?} {proofs:?}, {:?} first",
                asks[0].0
            );
            let made = rounded(&part, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            sound(&what, &made);
            let got = vol(&made);
            assert!((got - want).abs() < 1e-4, "{what}: {got} for {want}");
        }
    }
}

const MIDDLE: Pin = Pin {
    x: 15.0,
    z: 1.5,
    b: 0.25,
    out: 2.0,
};
const LOW: Pin = Pin { z: 0.5, ..MIDDLE };
const HIGH: Pin = Pin { z: 2.4, ..MIDDLE };

/// Above 1.5 the two rounds are wider than the wall together.
#[test]
fn a_pin_in_the_middle_of_a_low_wall_stands_on_both_rounds() {
    for r in [1.0, 1.5, 1.6, 2.0, 2.5, 3.0] {
        stands(3.0, [r, r], &[MIDDLE]);
    }
}

/// From 2.25 the top's round reaches the pin; from 2.75 it takes all the pin stood on.
#[test]
fn a_pin_low_on_a_low_wall_stands_on_the_foot_round() {
    for r in [2.0, 2.24, 2.25, 2.5, 2.75, 2.8, 3.0] {
        stands(3.0, [r, r], &[LOW]);
    }
}

#[test]
fn a_pin_high_on_a_low_wall_stands_on_the_top_round() {
    for r in [1.4, 2.0, 2.75, 3.0] {
        stands(3.0, [r, r], &[HIGH]);
    }
}

#[test]
fn a_pin_stands_on_two_rounds_of_unequal_size() {
    for sizes in [[1.0, 2.5], [2.5, 1.0], [2.9, 2.0], [2.0, 4.0]] {
        for pin in [LOW, MIDDLE, HIGH] {
            stands(3.0, sizes, &[pin]);
        }
    }
}

/// Bosses the top's round reaches and one it does not, side by side.
#[test]
fn every_pin_of_several_on_a_low_wall_stays() {
    let at = |x: f64, p: Pin| Pin { x, ..p };
    for r in [1.6, 2.0, 2.5, 3.0] {
        stands(3.0, [r, r], &[at(6.0, MIDDLE), at(20.0, MIDDLE)]);
        stands(
            3.0,
            [r, r],
            &[at(6.0, LOW), at(12.0, MIDDLE), at(20.0, HIGH)],
        );
        stands(3.0, [r, r], &[at(15.0, LOW), at(15.0, HIGH)]);
    }
}

/// `part` with `boss` first and then the rounds at `top` and `foot`, against the rounds first.
#[track_caller]
fn as_joined_after(part: &Brep, boss: &Brep, [top, foot]: [[f64; 3]; 2], r: f64) {
    let first = rounded(part, &[(top, r), (foot, r)], Proofs::Prove).unwrap();
    let want = vol(&union(&first, boss));
    let with = union(part, boss);
    for proofs in MODES {
        for asks in [[(top, r), (foot, r)], [(foot, r), (top, r)]] {
            let what = format!("r {r} {proofs:?} {:?} first", asks[0].0);
            let made = rounded(&with, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            sound(&what, &made);
            let got = vol(&made);
            assert!((got - want).abs() < 1e-4, "{what}: {got} for {want}");
        }
    }
}

const TOP: [f64; 3] = [1.0, WALL, 3.0];
const FOOT: [f64; 3] = [1.0, WALL, 0.0];

#[test]
fn a_square_boss_and_a_bored_one_stand_on_both_rounds() {
    let square = block([14.0, 7.0, 1.0], [2.0, 9.0, 1.0]);
    let pin = Pin {
        x: 15.0,
        z: 1.5,
        b: 0.8,
        out: 4.0,
    };
    let bore = Pin { b: 0.4, ..pin }.body();
    // the bore ends before the wall
    let bored = cut(
        &pin.body(),
        &cut(&bore, &block([0.0, 8.0, -5.0], [LONG, 20.0, 20.0])),
    );
    for r in [1.6, 2.0, 2.5, 3.0] {
        as_joined_after(&step(3.0), &square, [TOP, FOOT], r);
        as_joined_after(&step(3.0), &bored, [TOP, FOOT], r);
    }
}

/// A wall that leans back, and a pin: the foot's round and the top's meet along a line as before.
#[test]
fn a_pin_on_a_leaning_low_wall_stands() {
    let along_x = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let wall = [
        [0.0, 0.0],
        [24.0, 0.0],
        [24.0, 14.3585],
        [10.7032, 14.3585],
        [9.5353, 10.0],
        [0.0, 10.0],
    ];
    let part = extrude_in(&along_x, polygon(&wall), Vec::new(), 0.0, LONG);
    let at = frame([15.83, 5.784, 12.83], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let pin = with_cx(|cx| {
        scx_make::cylinder(&at, mm(1.2247), mm(12.5), cx)
            .unwrap()
            .body
    });
    let edges = [[1.0, 10.7032, 14.3585], [1.0, 9.5353, 10.0]];
    for r in [3.0, 4.0, 5.001] {
        as_joined_after(&part, &pin, edges, r);
    }
}

/// A boss that widens towards the wall goes on widening below it.
#[test]
fn a_tapered_boss_on_a_low_wall_goes_down_on_its_own_side() {
    let at = frame([15.0, 6.0, 1.4], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let boss = with_cx(|cx| {
        scx_make::cone(&at, [mm(0.3), mm(0.8)], mm(10.0), cx)
            .unwrap()
            .body
    });
    for r in [1.6, 2.0, 2.5, 3.0] {
        as_joined_after(&step(3.0), &boss, [TOP, FOOT], r);
    }
}

/// Short bosses with a bore in the top, which the lower round's fill covers whole or in part: put back
/// by their column the bore would be filled up to the round. They are refused until it goes on up through.
#[test]
fn a_bore_the_fill_covers_is_never_filled() {
    for (z, out, deep) in [
        (0.75, 0.1, 0.05),
        (0.75, 0.3, 0.2),
        (0.9, 0.15, 0.1),
        (0.9, 0.3, 0.2),
    ] {
        let (x, b) = (15.0, 0.3);
        let pin = Pin { x, z, b, out }.body();
        let long = 5.0;
        let bore = Pin {
            x,
            z,
            b: 0.12,
            out: long,
        }
        .body();
        let behind = block([0.0, WALL - out + deep, -UNDER], [LONG, DEEP, DEEP]);
        let bore = cut(&bore, &behind);
        let part = cut(&union(&step(3.0), &pin), &bore);
        let bare = rounded(&step(3.0), &[(TOP, 2.0), (FOOT, 2.0)], Proofs::Prove).unwrap();
        let want = vol(&cut(&union(&bare, &pin), &bore));
        for proofs in MODES {
            for asks in [[TOP, FOOT], [FOOT, TOP]] {
                if let Ok(made) = rounded(&part, &asks.map(|p| (p, 2.0)), proofs) {
                    let (got, what) = (vol(&made), format!("z {z} out {out} {proofs:?} {asks:?}"));
                    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// The way out of a bore is in the pin's side (over its seam or away from it), in a dome, or a funnel as
/// wide as the pin: refused, or open through the fill.
#[test]
fn a_mouth_in_a_side_a_dome_or_a_funnel_is_never_filled() {
    let (x, z, b, out) = (15.0, 0.75, 0.3, 0.3);
    let near = WALL - out;
    let along = [0.0, 1.0, 0.0];
    let side = [1.0, 0.0, 0.0];
    let pin = |seam| {
        let at = frame([x, near, z], along, seam);
        with_cx(|cx| {
            scx_make::cylinder(&at, mm(b), mm(out + 1.0), cx)
                .unwrap()
                .body
        })
    };
    let round_bore = |at: [f64; 3], way, r: f64, long: f64| {
        let square = if way == along { side } else { along };
        let at = frame(at, way, square);
        with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(long), cx).unwrap().body)
    };
    let from_side = round_bore([x, WALL - 0.5 * out, z], side, 0.09, 2.0 * b);
    let ball = {
        let at = frame([x, near + 0.6, z], [0.0, -1.0, 0.0], side);
        with_cx(|cx| scx_make::sphere(&at, mm(0.6), cx).unwrap().body)
    };
    let past = cut(
        &block([x - 2.0, WALL - 3.0, z - 2.0], [4.0, 3.0, 4.0]),
        &ball,
    );
    let funnel = {
        let at = frame([x, near - 0.02, z], along, side);
        with_cx(|cx| {
            scx_make::cone(&at, [mm(1.1 * b), mm(0.3 * b)], mm(0.7 * out), cx)
                .unwrap()
                .body
        })
    };
    let bare = rounded(&step(3.0), &[(TOP, 2.0), (FOOT, 2.0)], Proofs::Prove).unwrap();
    for (name, boss, bore) in [
        ("over the seam", pin(side), from_side.clone()),
        ("beside the seam", pin([0.0, 0.0, 1.0]), from_side),
        (
            "dome",
            cut(&pin(side), &past),
            round_bore([x, 5.0, z], along, 0.12, 4.88),
        ),
        ("funnel", pin(side), funnel),
    ] {
        let part = cut(&union(&step(3.0), &boss), &bore);
        let want = vol(&cut(&union(&bare, &boss), &bore));
        for proofs in MODES {
            for asks in [[TOP, FOOT], [FOOT, TOP]] {
                if let Ok(made) = rounded(&part, &asks.map(|p| (p, 2.0)), proofs) {
                    let (got, what) = (vol(&made), format!("{name} {proofs:?} {asks:?}"));
                    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// A head on a neck, higher than the fill reaches, whose skirt hangs back to 0.05 off the wall; a bore
/// through the skirt lies under the fill. No edge of it is on the neck or the head's flat side.
#[test]
fn a_bore_in_a_skirt_that_hangs_back_under_the_fill_is_never_filled() {
    let (x, z, along) = (15.0, 0.9, [0.0, 1.0, 0.0]);
    let rod = |from: f64, b: f64, to: f64| {
        let at = frame([x, from, z], along, [1.0, 0.0, 0.0]);
        with_cx(|cx| {
            scx_make::cylinder(&at, mm(b), mm(to - from), cx)
                .unwrap()
                .body
        })
    };
    let head = WALL - 2.8;
    let skirt = cut(
        &rod(head - 0.1, 0.6, WALL - 0.05),
        &rod(head - 0.2, 0.48, WALL),
    );
    let neck = rod(head - 0.5, 0.2, WALL + 3.0);
    let boss = union(&union(&neck, &rod(head - 0.7, 0.6, head)), &skirt);
    let bore = {
        let at = frame([x + 0.3, WALL - 0.17, z], [1.0, 0.0, 0.0], along);
        with_cx(|cx| scx_make::cylinder(&at, mm(0.06), mm(1.0), cx).unwrap().body)
    };
    let part = cut(&union(&step(3.0), &boss), &bore);
    let bare = rounded(&step(3.0), &[(TOP, 2.0), (FOOT, 2.0)], Proofs::Prove).unwrap();
    let want = vol(&cut(&union(&bare, &boss), &bore));
    for proofs in MODES {
        for asks in [[TOP, FOOT], [FOOT, TOP]] {
            if let Ok(made) = rounded(&part, &asks.map(|p| (p, 2.0)), proofs) {
                let (got, what) = (vol(&made), format!("{proofs:?} {asks:?}"));
                assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
            }
        }
    }
}
