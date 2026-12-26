// Written for solidcorex. Apache-2.0.
//! Blend ends and corners the pin changed between 6fc7c8262c and 0711cd35e3 (row `PF7217`): its
//! tests of #36807 (chord and G2 rounds over a pin or a hole), #30275 (two windows chamfered in
//! one call) and #32980 (rounds beside holes). Volumes are held to closed forms or an integral of
//! the overlap; G2 over the tall boss and #32980 compare the orders of the operations. Those of
//! #34329, #34776, #35872 and #36355 come with rows `PF7421` to `PF7424`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::{Brep, EdgeId};
use scx_num::fmath;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::sc::{
    blended, block, cut, cylinder, edge_at, extrude_xy, mm, polygon, round, sound, union, vol,
    with_cx,
};

/// The curvature section of a circle's area.
const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// Every case of a test that went wrong, said together.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn say(&mut self, what: String) {
        self.0.push(what);
    }

    /// `r` built, sound, `want` of volume more than `b`, to `by`.
    fn built(&mut self, what: &str, b: &Brep, r: Result<Brep, InsertError>, want: f64, by: f64) {
        match r {
            Err(e) => self.say(format!("{what}: refused: {e:.300}")),
            Ok(o) => {
                let got = vol(&o) - vol(b);
                let off = (got - want).abs();
                if !off.is_finite() || off > by {
                    self.say(format!("{what}: gained {got}, not {want}"));
                }
                sound(what, &o);
            }
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// Each edge at its own size, in one call.
fn blend_each(
    b: &Brep,
    each: &[(EdgeId, f64)],
    chamfer: bool,
    options: &BlendOptions,
) -> Result<Brep, InsertError> {
    let ask = |&(e, d): &(EdgeId, f64)| BlendAsk {
        edges: vec![e],
        size: if chamfer {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        } else {
            Size::Radius(mm(d))
        },
        section: if chamfer {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let asks: Vec<BlendAsk> = each.iter().map(ask).collect();
    with_cx(|cx| blend_with(b, &asks, options, cx).map(|d| d.done.body))
}

// ---- #36807 -------------------------------------------------------------------------------

/// A block 40 x 30 x 20 with a step 40 x 10 x 10 on it (its foot is y = 10, z = 20), and a
/// cylinder of radius 0.5 at (20, `y`) from z = `from`, `height` tall, joined on or cut out.
fn stepped_block(y: f64, from: f64, height: f64, boss: bool) -> Brep {
    let step = union(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
    );
    let tool = cylinder([20.0, y, from], [0.0, 0.0, 1.0], 0.5, height);
    if boss {
        union(&step, &tool)
    } else {
        cut(&step, &tool)
    }
}

/// The foot's blends as wide as the round of 3: that round, the chord `3 sqrt 2`, and G2.
fn foot_kinds() -> [(&'static str, Size, Section); 3] {
    let r = || Size::Radius(mm(3.0));
    [
        ("round", r(), Section::Circle),
        (
            "chord",
            Size::ChordWidth(mm(3.0 * 2.0_f64.sqrt())),
            Section::Circle,
        ),
        ("g2", r(), G2),
    ]
}

/// How much of the boss of radius 0.5 at y = 12 stands under a round of 3 of the foot: the round
/// is `3 - sqrt(9 - (3 - u)^2)` high at `u` from the foot, over the disc's chord there, by
/// Simpson's rule in the angle.
fn boss_under_the_round() -> f64 {
    let n = 2_000;
    let h = PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let t = h * f64::from(i);
            let u = 1.0 + 0.5 * fmath::cos(t);
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * (3.0 - (9.0 - u * u).sqrt()) * 0.5 * fmath::sin(t) * fmath::sin(t)
        })
        .sum();
    sum * h / 3.0
}

/// The pin's `chord_and_curvature_rounds_that_would_lose_a_boss_or_a_hole_are_refused`: the
/// pin refuses both, here both are kept. The boss, 2 tall where the fill is 0.17 high, stands out of
/// it, the same body as the boss put on the step already blended. The hole, blind under the fill,
/// goes straight up through it (row PF7800), the same body as the hole drilled in the step already
/// blended.
#[test]
fn foot_blends_keep_a_boss_and_a_blind_hole_in_their_band() {
    let plain = stepped_block(12.0, 0.0, 1.0, true);
    let boss = cylinder([20.0, 12.0, 20.0], [0.0, 0.0, 1.0], 0.5, 2.0);
    let mut wrong = Wrong::default();
    for (what, size, section) in foot_kinds() {
        let foot = |b: &Brep| edge_at(b, [5.0, 10.0, 20.0]);
        let first = blended(&plain, &[foot(&plain)], size.clone(), section).unwrap();
        let b = stepped_block(12.0, 20.0, 2.0, true);
        let want = vol(&union(&first, &boss)) - vol(&b);
        if section == Section::Circle {
            let form = (1.0 - PI / 4.0) * 9.0 * 40.0 - boss_under_the_round();
            assert!((want - form).abs() < 1e-6, "{what}: {want}, not {form}");
        }
        let r = blended(&b, &[foot(&b)], size.clone(), section);
        wrong.built(&format!("{what} boss"), &b, r, want, 1e-6);
        let hole = cylinder([20.0, 12.0, 18.0], [0.0, 0.0, 1.0], 0.5, 5.0);
        let b = stepped_block(12.0, 18.0, 5.0, false);
        let want = vol(&cut(&first, &hole)) - vol(&b);
        if section == Section::Circle {
            let form = (1.0 - PI / 4.0) * 9.0 * 40.0 - boss_under_the_round();
            assert!((want - form).abs() < 1e-6, "{what}: {want}, not {form}");
        }
        let r = blended(&b, &[foot(&b)], size, section);
        wrong.built(&format!("{what} hole"), &b, r, want, 1e-6);
    }
    wrong.done();
}

/// The pin's `chord_and_curvature_rounds_keep_what_they_do_not_lose`: a boss and a hole clear of
/// the band, and a boss lower than the round all over it, which is inside the fill.
#[test]
fn foot_blends_keep_what_they_do_not_lose() {
    let fill = (1.0 - PI / 4.0) * 9.0 * 40.0;
    let mut wrong = Wrong::default();
    for (what, size, section) in foot_kinds() {
        for (y, from, height, boss, inside) in [
            (13.6, 20.0, 2.0, true, 0.0),
            (13.6, 18.0, 5.0, false, 0.0),
            (11.0, 20.0, 0.25, true, PI * 0.25 * 0.25),
        ] {
            let b = stepped_block(y, from, height, boss);
            let foot = edge_at(&b, [5.0, 10.0, 20.0]);
            let r = blended(&b, &[foot], size.clone(), section);
            wrong.built(
                &format!("{what} y {y} from {from}"),
                &b,
                r,
                fill - inside,
                1e-6,
            );
        }
    }
    wrong.done();
}

// ---- #30275 -------------------------------------------------------------------------------

/// A wall 3 thick with a window for each of `cuts`, the i-th's middle at y = 60 i: the pin's
/// `wall_with_windows(0.2, ..)`, the wall of `chamfer_past_slivers.rs`.
fn wall_with_windows(cuts: [f64; 2]) -> Brep {
    let mut wall = block([0.0, -30.0, 0.0], [3.0, 120.0, 60.0]);
    for (c, y) in cuts.into_iter().zip([0.0, 60.0]) {
        let side = |x: f64| 15.0 + 0.2 * x;
        let mut half = vec![[-1.0, side(-1.0)]];
        if c < 3.0 {
            half.push([c, side(c)]);
            half.push([3.5, side(c) - 1.05 * (3.5 - c)]);
        } else {
            half.push([3.5, side(3.5)]);
        }
        let mut pts: Vec<[f64; 2]> = half.iter().map(|p| [p[0], y - p[1]]).collect();
        pts.extend(half.iter().rev().map(|p| [p[0], y + p[1]]));
        wall = cut(&wall, &extrude_xy(polygon(&pts), Vec::new(), 15.0, 45.0));
    }
    wall
}

/// The pin's `of_two_window_chamfers_the_one_a_hair_past_its_corners_is_named` and
/// `of_two_window_chamfers_the_one_past_the_wall_is_named`. A hair past its corners the second
/// chamfer builds here to its closed form, where the pin refuses it with 2.59. Past the wall, 3
/// thick, it is refused by its own edge with the wall less the margin, at which both build.
#[test]
fn of_two_window_chamfers_the_one_that_does_not_fit_is_named() {
    let options = BlendOptions {
        wall_foot: scx_blend::WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    let taken = |d: f64| 15.0 * d * d + 0.2 * d * d * d / 3.0;
    let mut wrong = Wrong::default();
    for (cuts, second) in [([2.4, 2.6], 2.6001), ([2.4, 3.0], 2.99), ([2.4, 3.0], 3.2)] {
        let b = wall_with_windows(cuts);
        let e = [0.0, 60.0].map(|y| edge_at(&b, [0.0, y, 45.0]));
        let r = blend_each(&b, &[(e[0], 2.8), (e[1], second)], true, &options);
        if second < 3.0 {
            let want = -taken(2.8) - taken(second);
            wrong.built(&format!("{cuts:?} {second}"), &b, r, want, 1e-6);
            continue;
        }
        let Err(InsertError::TooLarge { edge, fits, .. }) = r else {
            panic!("{:?}", r.map(|o| vol(&o)))
        };
        assert_eq!(edge, e[1]);
        assert!((fits - 2.99).abs() < 1e-9, "{fits}");
    }
    wrong.done();
}

/// The pin's `a_trim_failure_on_no_edge_names_no_window_chamfer`: a window's chamfer past its
/// filled corners in one call with another solid's. The pin's second solid is a recorded block whose
/// own trim fails there; here a block with an edge as long, 25.8, and both build, in either order,
/// each taking what it takes alone.
#[test]
fn a_window_chamfer_builds_beside_a_block_s() {
    let options = BlendOptions {
        wall_foot: scx_blend::WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    let b = union(
        &wall_with_windows([2.4, 3.0]),
        &block([-40.0, 0.0, 0.0], [20.0, 25.8, 29.0]),
    );
    let window = (edge_at(&b, [0.0, 0.0, 45.0]), 2.8);
    let other = (edge_at(&b, [-20.0, 12.9, 29.0]), 1.9);
    let want = -(15.0 * 2.8 * 2.8 + 0.2 * 2.8 * 2.8 * 2.8 / 3.0) - 25.8 * 1.9 * 1.9 / 2.0;
    let mut wrong = Wrong::default();
    for each in [[window, other], [other, window]] {
        let r = blend_each(&b, &each, true, &options);
        wrong.built("beside a block", &b, r, want, 1e-6);
    }
    wrong.done();
}

// ---- #32980 -------------------------------------------------------------------------------

/// SolidCraft's `narrow_shoulder_round_commutes_with_through_holes` (solidcraft#22150): a rail
/// 120 x 14 x 16 on a sleeve 40 / 32, its long edges rounded 4, and four holes of radius 4 through
/// it, 1 inside the rounds' feet. The holes cut before the rounds or after leave one body.
#[test]
fn a_narrow_shoulder_s_rounds_commute_with_through_holes() {
    let along = [1.0, 0.0, 0.0];
    let rail = union(
        &block([0.0, 38.0, -8.0], [120.0, 14.0, 16.0]),
        &cylinder([60.0, 0.0, 0.0], along, 40.0, 18.0),
    );
    let rail = cut(&rail, &cylinder([58.0, 0.0, 0.0], along, 32.0, 22.0));
    let drilled = |b: &Brep| {
        [8.0, 28.0, 96.0, 112.0].iter().fold(b.clone(), |b, &x| {
            cut(&b, &cylinder([x, 45.0, -10.0], [0.0, 0.0, 1.0], 4.0, 20.0))
        })
    };
    let picks = [
        [60.0, 52.0, -8.0],
        [60.0, 52.0, 8.0],
        [30.0, 38.0, -8.0],
        [99.0, 38.0, -8.0],
        [30.0, 38.0, 8.0],
    ];
    let rounded = |b: &Brep| {
        let edges: Vec<EdgeId> = picks.iter().map(|&p| edge_at(b, p)).collect();
        round(b, &edges, 4.0)
    };
    let mut wrong = Wrong::default();
    match rounded(&rail) {
        Err(e) => wrong.say(format!("before the holes: {e:.300}")),
        Ok(first) => {
            let want = drilled(&first);
            sound("holes last", &want);
            let b = drilled(&rail);
            let r = rounded(&b);
            if let Ok(o) = &r
                && o.faces().len() != want.faces().len()
            {
                wrong.say(format!(
                    "{} faces, not {}",
                    o.faces().len(),
                    want.faces().len()
                ));
            }
            wrong.built("holes first", &b, r, vol(&want) - vol(&b), 1e-6);
        }
    }
    wrong.done();
}
