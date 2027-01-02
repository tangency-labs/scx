// Written for solidcorex. Apache-2.0.
//! A blend of a hole's or a boss's rim that leaves the body through a side beside a rounded edge,
//! wide enough that its foot goes over the round, and is back on the flat top before that side
//! (#3416): from `a - r`, where the foot only touches the round's edge, to `hypot(a, h) - r`, where
//! it crosses that edge on the side and #2724 begins ([`crate::rim_foot_past_corner`], whose block,
//! hole and boss these are).
//!
//! The volumes are integrated without a kernel, the chamfer in the planes through the axis and the
//! round as the balls that roll between the wall and the top, each cut at the side `y = 0`.
//!
//! A ball that rolls round a face and does not come back is not followed for long: the two top edges
//! beside a block's rounded upright, whose balls go on round it, are rounded within a count of work.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::rim_foot_past_corner::{
    Of, Rim, SECTIONS, Splines, TOP, as_splines, blended, bored, edges, moved, part, ring,
    spline_corner, under,
};

/// The shape of the issue.
const HOLE: Rim = Rim {
    of: Of::Hole,
    big: 10.0,
    r: 2.5,
    a: 4.5,
    h: 2.4,
};

/// A hole of ten beside the same round.
const LARGE: Rim = Rim {
    of: Of::Hole,
    big: 10.0,
    r: 10.0,
    a: 10.3,
    h: 9.0,
};

/// How far a face of the blend may be fitted from what it stands for: half the zone.
const FITTED: f64 = 5e-6;

/// Asserts that `rim`, its seam turned `seam` degrees, takes `truths` (the chamfer's, the round's)
/// at `size`, within what faces fitted that close may be off: the blend goes round more than half
/// of the rim, so its area is more than `size * r`.
fn takes(rim: Rim, seam: f64, size: f64, truths: [f64; 2]) {
    let (body, ring) = part(rim, seam);
    for (section, truth) in SECTIONS.into_iter().zip(truths) {
        let out = blended(&body, ring.clone(), (size, section), Proofs::Prove)
            .unwrap_or_else(|e| panic!("{rim:?} {section:?} {size}, seam at {seam}: {e:?}"));
        let got = moved(rim.of, &body, &out);
        assert!(
            (got - truth).abs() < FITTED * size * rim.r,
            "{rim:?} {section:?} {size}, seam at {seam}: {got}, not {truth}"
        );
    }
}

/// The sizes of the issue, and one near either end of the range they are in; other corners, and a
/// hole of ten.
#[test]
fn a_rims_foot_is_back_on_the_top_before_the_side() {
    type Case = ((f64, f64, f64, f64), f64, [f64; 4]);
    let own = (10.0, 2.5, 4.5, 2.4);
    let wide = (15.0, 2.5, 4.5, 2.4);
    let large = (10.0, 10.0, 12.0, 9.0);
    let small = (20.0, 2.0, 3.0, 1.7);
    // by corner and shape, and size: the hole's chamfer and round, the boss's chamfer and round
    let cases: [Case; 9] = [
        (own, 2.05, [32.708_766, 13.549_858, 32.708_612, 13.549_562]),
        (own, 2.1, [34.421_294, 14.245_493, 34.420_412, 14.243_786]),
        (own, 2.3, [41.767_944, 17.230_145, 41.753_556, 17.201_351]),
        (own, 2.5, [49.931_540, 20.557_636, 49.877_657, 20.446_170]),
        (own, 2.59, [53.879_518, 22.174_066, 53.796_460, 21.999_665]),
        (wide, 2.5, [49.922_805, 20.529_199, 49.886_881, 20.457_834]),
        (
            large,
            2.3,
            [146.100_775, 62.142_469, 146.074_861, 62.087_126],
        ),
        (
            large,
            3.5,
            [344.867_465, 148.706_473, 343.066_531, 143.920_143],
        ),
        (small, 1.4, [11.311_688, 4.684_672, 11.304_745, 4.670_470]),
    ];
    for ((big, r, a, h), size, [hole, hole_round, boss, boss_round]) in cases {
        for (of, truths) in [
            (Of::Hole, [hole, hole_round]),
            (Of::Boss, [boss, boss_round]),
        ] {
            takes(Rim { of, big, r, a, h }, 90.0, size, truths);
        }
    }
}

/// The round's edge comes near a large hole or boss far from the side: the foot is over the round for a
/// short way there, or, at the largest size, for most of the rim up to the side. The ball run on over
/// the round's surface past the edge would leave the wall over the rim itself, or have no section.
#[test]
fn a_large_rims_foot_is_back_far_from_the_side() {
    type Case = ((f64, f64), f64, [f64; 4]);
    // by the corner, and size: the hole's chamfer and round, the boss's chamfer and round
    let cases: [Case; 7] = [
        (
            (10.3, 9.0),
            0.31,
            [2.592_464, 1.111_689, 2.592_463, 1.111_687],
        ),
        (
            (10.3, 9.0),
            0.38,
            [3.898_057, 1.671_289, 3.897_912, 1.670_981],
        ),
        (
            (10.3, 9.0),
            0.4,
            [4.320_048, 1.852_186, 4.319_788, 1.851_625],
        ),
        (
            (10.3, 9.0),
            0.6,
            [9.741_570, 4.178_526, 9.736_507, 4.166_407],
        ),
        (
            (10.3, 9.0),
            1.3,
            [46.160_912, 19.970_137, 45.986_823, 19.476_742],
        ),
        (
            (10.3, 9.0),
            3.5,
            [346.918_152, 166.532_838, 339.670_011, 137.795_974],
        ),
        (
            (10.2, 7.0),
            0.25,
            [1.473_530, 0.631_457, 1.473_501, 0.631_394],
        ),
    ];
    for ((a, h), size, [hole, hole_round, boss, boss_round]) in cases {
        // the seam within the stretch over the round, and either side of it, at one size
        let seams: &[f64] = if size == 0.6 {
            &[0.0, 90.0, 165.0, 180.0, 195.0]
        } else {
            &[90.0]
        };
        for (of, truths) in [
            (Of::Hole, [hole, hole_round]),
            (Of::Boss, [boss, boss_round]),
        ] {
            for &seam in seams {
                takes(Rim { of, a, h, ..LARGE }, seam, size, truths);
            }
        }
    }
}

/// Just past the touch the foot is over the round for a tenth of a millimetre of the rim and less,
/// between two of the evenly spaced sections the rim is read on.
#[test]
fn a_rims_foot_just_over_the_rounds_edge_is_seen() {
    for (size, chamfer, round) in [
        (2.0001, 31.048_180, 12.874_901),
        (2.001, 31.077_705, 12.886_907),
        (2.005, 31.209_114, 12.940_342),
        (2.01, 31.373_808, 13.007_304),
    ] {
        for of in [Of::Hole, Of::Boss] {
            takes(Rim { of, ..HOLE }, 90.0, size, [chamfer, round]);
        }
    }
}

/// Up to the size at which the foot crosses the round's edge on the side, on it and past it. A
/// hundred thousandth short of it the blend's edge from there to the side is no longer than a
/// vertex: right, or refused by name.
#[test]
fn a_rims_foot_comes_back_up_to_the_side() {
    let on = fmath::hypot(HOLE.a, HOLE.h) - HOLE.r;
    for (size, truth, hair) in [
        (on - 1e-3, 54.283_844, false),
        (on - 1e-4, 54.324_373, false),
        (on - 1e-5, 54.328_426, true),
        (on, 54.328_877, false),
        (on + 1e-4, 54.333_381, false),
    ] {
        let (body, ring) = part(HOLE, 90.0);
        match blended(&body, ring, (size, Section::Chord), Proofs::Prove) {
            Err(InsertError::Unrolled {
                why: RollWhy::PartedEnd { .. },
                ..
            }) if hair => {}
            Err(e) => panic!("{size}: {e:?}"),
            Ok(out) => {
                let got = moved(HOLE.of, &body, &out);
                assert!((got - truth).abs() < 3e-5, "{size}: {got}, not {truth}");
            }
        }
    }
}

/// The hole's or boss's seam off the body, near an end of the rim, and before, within and after the
/// stretch its foot is over the round.
#[test]
fn a_rims_foot_is_back_wherever_the_seam_is() {
    for (of, truths) in [
        (Of::Hole, [41.767_944, 17.230_145]),
        (Of::Boss, [41.753_556, 17.201_351]),
    ] {
        for seam in [0.0, 130.0, 160.0, 180.0, 195.0, 250.0, 270.0] {
            takes(Rim { of, ..HOLE }, seam, 2.3, truths);
        }
    }
}

/// The rim asked with the far top edge, 50 long, before it and after it: each takes what it takes
/// alone.
#[test]
fn a_rims_foot_is_back_with_another_edge_asked() {
    let corner = 1.0 - core::f64::consts::FRAC_PI_4;
    for (rim, size, truths) in [
        (HOLE, 2.3, [41.767_944, 17.230_145]),
        (LARGE, 0.6, [9.741_570, 4.178_526]),
    ] {
        let (body, ring) = part(rim, 90.0);
        let far = edges(&body, |q| {
            (q.x - 60.0).abs() < 1e-9 && (q.z - TOP).abs() < 1e-9
        });
        assert_eq!(far.len(), 1);
        for ((section, alone), along) in SECTIONS.into_iter().zip(truths).zip([0.5, corner]) {
            for asked in [[ring.clone(), far.clone()], [far.clone(), ring.clone()]] {
                let out = blended(&body, asked.concat(), (size, section), Proofs::Prove)
                    .unwrap_or_else(|e| panic!("{rim:?} {section:?}: {e:?}"));
                let got = moved(rim.of, &body, &out);
                let truth = alone + 50.0 * along * size * size;
                assert!(
                    (got - truth).abs() < FITTED * size * rim.r,
                    "{rim:?} {section:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// `edges` of `body` rounded `r` in at most `work` units, and the volume.
fn rounded_within(body: &Brep, edges: Vec<EdgeId>, r: f64, work: u64) -> (Brep, f64) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(work);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, &[ask], cx)
        .unwrap_or_else(|e| panic!("{r} in {work}: {e:?}"))
        .done
        .body;
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let whole = &mut Budget::unlimited();
    let v = volume(&out, accuracy, &mut scratch, whole, &stop).unwrap();
    (out, v.value)
}

/// The volume of a cube of 20 whose upright is rounded `big` and the two top edges beside it `r`: each
/// level is the upright's section, set in from both sides by what the rounds take there.
fn beside_an_upright(big: f64, r: f64) -> f64 {
    // what the upright's round takes of a level set in by `s`: the square at the corner less its part of
    // the circle
    let corner = |s: f64| {
        let w = big - s;
        let c = (big * big - w * w).max(0.0).sqrt();
        if w <= c {
            return 0.0;
        }
        w * w - w * c - 0.5 * big * big * (fmath::asin(w / big) - fmath::asin(c / big))
    };
    let level = |s: f64| (20.0 - s) * (20.0 - s) - corner(s);
    let n = 2000;
    let step = core::f64::consts::FRAC_PI_2 / f64::from(n);
    let rim: f64 = (0..=n)
        .map(|i| {
            let sin = fmath::sin(f64::from(i) * step);
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * level(r - r * sin) * r * sin
        })
        .sum();
    level(0.0) * (20.0 - r) + rim * step / 3.0
}

/// The top edges beside a rounded upright: the ball's foot leaves the side for the upright's round, goes
/// on round it, and never comes back. One edge takes about 5,500 units and both about 22,000. Followed
/// to the last section a march may have, one ball alone took 262,000, and a round of one edge 8 s.
#[test]
fn a_rim_beside_a_rounded_upright_is_not_followed_round_it() {
    let doc = Document::default();
    for (big, r) in [(2.0, 1.25), (3.0, 1.25), (3.0, 2.0), (5.0, 2.0)] {
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let sizes = [Length::from_mm(20.0); 3];
        let cube = scx_make::block(&at, sizes, &mut PlainCx::new().cx(&doc)).unwrap();
        let upright = edges(&cube.body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
        let (body, _) = rounded_within(&cube.body, upright, big, 2_000);
        let along_x = edges(&body, |p| p.y.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9);
        let along_y = edges(&body, |p| p.x.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9);
        assert_eq!([along_x.len(), along_y.len()], [1, 1]);
        rounded_within(&body, along_x.clone(), r, 20_000);
        let (_, got) = rounded_within(&body, [along_x, along_y].concat(), r, 80_000);
        let truth = beside_an_upright(big, r);
        assert!((got - truth).abs() < 1e-7, "{big}, {r}: {got}, not {truth}");
    }
}

/// On less than it takes the blend ends as a spent budget, never as a refusal or another body: on a
/// few shares of the work, and one unit short of the least grant that is enough. A stop ends it as one.
#[test]
fn a_rims_foot_back_on_less_than_it_takes_ends_in_the_budget() {
    let (body, ring) = part(HOLE, 90.0);
    let doc = Document::default();
    for (section, size) in [
        (
            Section::Chord,
            Size::Chamfer(Chamfer::Equal(Length::from_mm(2.3))),
        ),
        (Section::Circle, Size::Radius(Length::from_mm(2.3))),
    ] {
        let asks = [BlendAsk {
            edges: ring.clone(),
            size,
            section,
        }];
        let within = |limit: u64, stopped: bool| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend(&body, &asks, cx).map(|b| b.done.body);
            (
                made.map(|b| moved(HOLE.of, &body, &b).to_bits()),
                scratch.charged(),
            )
        };
        let most = 1 << 32;
        let (whole, work) = within(most, false);
        let whole = whole.unwrap();
        let enough = |limit: u64| match within(limit, false).0 {
            Ok(v) => {
                assert_eq!(v, whole, "{section:?}, on {limit}");
                true
            }
            Err(e) => {
                assert_eq!(
                    e.kind(),
                    ErrorKind::Exhausted,
                    "{section:?}, on {limit}: {e:?}"
                );
                false
            }
        };
        for share in [work / 7, work / 3, work / 2, 2 * work / 3, work] {
            enough(share);
        }
        let (mut short, mut full) = (1, most);
        while full - short > 1 {
            let mid = short + (full - short) / 2;
            if enough(mid) {
                full = mid;
            } else {
                short = mid;
            }
        }
        assert!(enough(full) && !enough(full - 1), "{full} of {work}");
        let e = within(most, true).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{section:?}: {e:?}");
    }
}

/// The hole and the boss with some of their faces written as splines, and read as the planes and
/// cylinders they are or not: each blend takes what it takes on the drawn part. Over a round written as
/// a spline the way back was not looked for, and the blend was refused.
#[test]
fn a_rims_foot_is_back_beside_splines() {
    use Splines::{All, Round, Side, Top, Wall};
    for (of, truths) in [
        (Of::Hole, [41.767_944, 17.230_145]),
        (Of::Boss, [41.753_556, 17.201_351]),
    ] {
        let rim = Rim { of, ..HOLE };
        let drawn = part(rim, 90.0).0;
        for which in [Side, Top, Round, Wall, All] {
            let body = as_splines(&drawn, which);
            for off in [false, true] {
                let settings = Settings::new().with_geometry_promotion_disabled(off);
                for (section, truth) in SECTIONS.into_iter().zip(truths) {
                    let what = format!("{of:?} {which:?} {section:?}, promotion off {off}");
                    let out = under(&body, ring(&body, rim), (2.3, section), &settings)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let got = moved(of, &body, &out);
                    // the blend's face is over 20 mm² large, and fitted as close as on the drawn part
                    assert!(
                        (got - truth).abs() < 20.0 * FITTED,
                        "{what}: {got}, not {truth}"
                    );
                }
            }
        }
    }
}

/// A corner that is no circle, a true spline: the foot goes over it and is back before the side.
#[test]
fn a_rims_foot_is_back_beside_a_spline_corner() {
    for (of, truths) in [
        (Of::Hole, [41.762_349, 17.215_387]),
        (Of::Boss, [41.759_279, 17.209_576]),
    ] {
        let rim = Rim { of, ..HOLE };
        let body = bored(&spline_corner(rim.big), rim, 90.0);
        for (section, truth) in SECTIONS.into_iter().zip(truths) {
            let out = blended(&body, ring(&body, rim), (2.3, section), Proofs::Prove)
                .unwrap_or_else(|e| panic!("{of:?} {section:?}: {e:?}"));
            let got = moved(of, &body, &out);
            assert!(
                (got - truth).abs() < 3e-5,
                "{of:?} {section:?}: {got}, not {truth}"
            );
        }
    }
}
