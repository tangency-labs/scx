// Written for solidcorex. Apache-2.0.
//! A wall of an inside corner moved so far that the corner goes past a valley of the roof (issue 3636). The strip of
//! the rising roof over what the wall leaves stayed there, outside the body.
//!
//! **The part.** An L: x from 0 to 20 and y from 0 to 20, and x from 20 to 40 and y from -20 to 20. Its roof lies at
//! 60 and rises by a slope for each unit of x + y past each of its folds. The same as a pocket in a
//! block.
//!
//! **Truth.** By hand: over a rectangle the integral of what `x + y - f` is over 0 is `G(b + d) - G(a + d) - G(b + c)
//! + G(a + c)`, with `G(t) = max(t - f, 0)^3 / 6` and the rectangle from a to b and from c to d ([`Fold::over`]).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};

use crate::sc_b12::{
    block, cut, extrude_in, extrude_xy, face_at, frame, mm, polygon, rel, sound, vol,
};

/// Where a fold is, by x + y, and how much more the roof rises for each unit past it.
#[derive(Debug, Clone, Copy)]
struct Fold {
    at: f64,
    s: f64,
}

/// From x to x and from y to y.
type Rect = [[f64; 2]; 2];

fn area([[a, b], [c, d]]: Rect) -> f64 {
    (b - a) * (d - c)
}

impl Fold {
    /// What it adds over `r`.
    fn over(self, [[a, b], [c, d]]: Rect) -> f64 {
        let g = |t: f64| {
            let past = (t - self.at).max(0.0);
            past * past * past / 6.0
        };
        self.s * (g(b + d) - g(a + d) - g(b + c) + g(a + c))
    }
}

/// What lies over z = 0 and under a roof at `high` with these folds, over `r`.
fn under(high: f64, folds: &[Fold], r: Rect) -> f64 {
    high * area(r) + folds.iter().map(|f| f.over(r)).sum::<f64>()
}

/// All that lies over such a roof.
fn above(high: f64, folds: &[Fold]) -> Brep {
    let root = 2.0_f64.sqrt();
    let mut line = vec![[-200.0, high]];
    let (mut at, mut z, mut slope) = (-200.0, high, 0.0);
    for f in folds {
        z += slope * (f.at - at);
        (at, slope) = (f.at, slope + f.s);
        line.push([at / root, z]);
    }
    let end = 200.0;
    line.push([end / root, z + slope * (end - at)]);
    line.extend([[end / root, 900.0], [-200.0, 900.0]]);
    let on = frame([0.0; 3], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]);
    extrude_in(&on, polygon(&line), Vec::new(), -300.0, 300.0)
}

/// The L with its wall y = 0 in at `y` and its wall x = 20 in at `20 + x`: its two rectangles.
fn ell([x, y]: [f64; 2]) -> [Rect; 2] {
    [
        [[0.0, 20.0 + x], [y, 20.0]],
        [[20.0 + x, 40.0], [-20.0, 20.0]],
    ]
}

fn ell_volume(folds: &[Fold], by: [f64; 2]) -> f64 {
    ell(by).map(|r| under(60.0, folds, r)).iter().sum()
}

fn ell_body(folds: &[Fold]) -> Brep {
    let plan = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, -20.0],
        [40.0, -20.0],
        [40.0, 20.0],
        [0.0, 20.0],
    ];
    cut(&extrude_xy(polygon(&plan), 0.0, 300.0), &above(60.0, folds))
}

/// Moves the faces at `asks` and gives the volume, or what it is refused with. The body has to be a sound one.
fn moved(body: &Brep, asks: &[([f64; 3], f64)], proofs: Proofs) -> Result<f64, OffsetError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Default::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<_> = asks
        .iter()
        .map(|&(at, by)| (face_at(body, at), mm(by)))
        .collect();
    let made = offset_faces(body, &asks, Join::Extend, &mut cx)?;
    sound("moved", &made.body);
    Ok(vol(&made.body))
}

/// The L and the pocket with its walls moved in by each of `steps`, one wall, the other and both: what is not right.
fn wrong(folds: &[Fold], steps: &[f64]) -> Vec<String> {
    let one = ell_body(folds);
    let was = ell_volume(folds, [0.0; 2]);
    assert!(rel(vol(&one), was) < 1e-12, "{} for {was}", vol(&one));
    let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 330.0]), &one);
    let (low, side) = ([5.0, 0.0, 5.0], [20.0, -10.0, 5.0]);
    let mut wrong = Vec::new();
    for &d in steps {
        for [x, y] in [[d, 0.0], [0.0, d], [d, d], [d, 0.5 * d]] {
            let asks = [(side, x), (low, y)];
            let less = ell_volume(folds, [x, y]) - was;
            for (body, sign) in [(&one, 1.0), (&hole, -1.0)] {
                let asks: Vec<_> = (asks.iter().filter(|a| a.1 != 0.0))
                    .map(|&(at, by)| (at, -sign * by))
                    .collect();
                let want = vol(body) + sign * less;
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    match moved(body, &asks, proofs) {
                        Ok(v) if rel(v, want) < 1e-12 => {}
                        got => wrong.push(format!(
                            "{folds:?} in by {x}, {y}, {sign} {proofs:?}: {got:?} for {want}"
                        )),
                    }
                }
            }
        }
    }
    wrong
}

#[test]
fn a_wall_takes_the_rising_roof_along() {
    let mut all = Vec::new();
    // the wall stops short of the valley, goes past it, and farther
    // and the same past a ridge
    for (at, s) in [
        (21.0, 0.5),
        (21.0, 0.1),
        (20.001, 0.5),
        (23.0, 0.9),
        (21.0, -0.5),
    ] {
        all.extend(wrong(&[Fold { at, s }], &[0.7, 1.5, 3.0, 7.0]));
    }
    assert!(all.is_empty(), "{} wrong:\n{}", all.len(), all.join("\n"));
}

/// Up, up again and down: each fold is gone past in the face the one before it led to.
#[test]
fn a_corner_goes_past_more_than_one_fold() {
    let mut all = Vec::new();
    for folds in [
        [(21.0, 0.4), (22.5, 0.4), (24.0, 0.1)],
        [(21.0, 0.4), (22.5, -0.4), (24.0, 0.4)],
        [(21.0, -0.4), (22.5, 0.4), (24.0, 0.4)],
    ] {
        let folds = folds.map(|(at, s)| Fold { at, s });
        all.extend(wrong(&folds, &[1.4, 2.0, 3.0, 5.0]));
    }
    assert!(all.is_empty(), "{} wrong:\n{}", all.len(), all.join("\n"));
}

/// The plane z = 60 + p x + q y + r.
type Slope = [f64; 3];

/// The integral over `r` of the greatest of 0 and `slopes`: of each one over the part where it is the greatest.
fn most(slopes: [Slope; 2], [[a, b], [c, d]]: Rect) -> f64 {
    let all = [slopes[0], slopes[1], [0.0; 3]];
    let parts = [(0, [1, 2]), (1, [0, 2])].map(|(i, others)| {
        let mut part = vec![[a, c], [b, c], [b, d], [a, d]];
        for j in others {
            let less = [0, 1, 2].map(|k| all[i][k] - all[j][k]);
            let over = |[x, y]: [f64; 2]| less[0] * x + less[1] * y + less[2];
            let round = part.iter().zip(part.iter().cycle().skip(1));
            let cut = round.flat_map(|(&s, &e)| {
                let (h, k) = (over(s), over(e));
                let t = h / (h - k);
                let at = [s[0] + t * (e[0] - s[0]), s[1] + t * (e[1] - s[1])];
                let kept = (h >= 0.0).then_some(s);
                kept.into_iter()
                    .chain(((h > 0.0) != (k > 0.0)).then_some(at))
            });
            part = cut.collect();
        }
        let fan = part.windows(2).skip(1).map(|w| {
            let [o, s, e] = [part[0], w[0], w[1]];
            let area = (s[0] - o[0]) * (e[1] - o[1]) - (s[1] - o[1]) * (e[0] - o[0]);
            let mid = |k: usize| (o[k] + s[k] + e[k]) / 3.0;
            0.5 * area * (all[i][0] * mid(0) + all[i][1] * mid(1) + all[i][2])
        });
        fan.sum::<f64>()
    });
    parts.iter().sum()
}

/// All that lies under such a plane, far enough out.
fn below([p, q, r]: Slope) -> Brep {
    let down = Vec3::new(p, q, -1.0);
    let flat = Frame::new(Point3::new(0.0, 0.0, 60.0 + r), down, Vec3::X).unwrap();
    let corner = flat.origin() - (flat.x().as_vec() + flat.y().as_vec()) * 150.0;
    let on = Frame::new(corner, down, Vec3::X).unwrap();
    let (doc, settings) = (Default::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let size = [300.0, 300.0, 150.0].map(mm);
    scx_make::block(&on, size, &mut cx).unwrap().body
}

/// The valley ends where a second slope of the roof begins, and the corner goes out near that end, on either side, or
/// right through it. Right, or refused by name within 0.00002 of it; never silent and wrong. The wall at y = 0 in by 3
/// and 7 with the end 0.3 off, and by 1.5, 3 and 7 with it 0.01 off: an edge closes first, and the corner that comes of
/// it goes past the second fold.
#[test]
fn a_corner_goes_out_beside_a_valleys_end() {
    let mut all = Vec::new();
    let mut refused = 0;
    for e in [
        1.0, 0.3, 1e-2, 2e-5, 1e-5, 5e-6, 0.0, -5e-6, -1e-5, -2e-5, -1e-2, -0.3, -0.9,
    ] {
        // both are 0 at (20 + e, 1 - e)
        let slopes = [
            [0.5, 0.5, -10.5],
            [-0.15, 0.3, -0.3 * (1.0 - e) + 0.15 * (20.0 + e)],
        ];
        let volume = |by: [f64; 2]| -> f64 {
            ell(by)
                .map(|r| 60.0 * area(r) + most(slopes, r))
                .iter()
                .sum()
        };
        let air = block([-50.0, -50.0, 60.0], [140.0, 140.0, 100.0]);
        let air = slopes.iter().fold(air, |air, &s| cut(&air, &below(s)));
        let plan = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, -20.0],
            [40.0, -20.0],
            [40.0, 20.0],
            [0.0, 20.0],
        ];
        let one = cut(&extrude_xy(polygon(&plan), 0.0, 100.0), &air);
        assert!(rel(vol(&one), volume([0.0; 2])) < 1e-12, "{e}");
        for d in [0.5, 1.5, 3.0, 7.0] {
            for by in [[d, 0.0], [0.0, d], [d, d]] {
                let asks = [([20.0, -10.0, 5.0], -by[0]), ([5.0, 0.0, 5.0], -by[1])];
                let asks: Vec<_> = asks.into_iter().filter(|a| a.1 != 0.0).collect();
                let want = volume(by);
                let told = format!("{e} in by {by:?}");
                match moved(&one, &asks, Proofs::Prove) {
                    Ok(v) if rel(v, want) < 1e-10 => {}
                    Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                        ..
                    })) => {
                        // Only as the corner goes right through the end, or comes to where the valley starts at the wall.
                        let through = by[0] == 0.0 && by[1] > 1.0 && e.abs() <= 2e-5;
                        let along = by[1] == 0.0 && by[0] > 1.0 && e == 1.0;
                        assert!(through || along, "{told} refused");
                        refused += 1;
                    }
                    got => all.push(format!("{told}: {got:?} for {want}")),
                }
            }
        }
    }
    assert!(all.is_empty(), "{} wrong:\n{}", all.len(), all.join("\n"));
    assert!(refused <= 18, "{refused} refused");
}

/// Beside a step nothing is cut off: a notch in the riser, its floor moved down past the tread in front, is a pit
/// behind that tread. The tread goes on as it was, also where it falls away steeply.
#[test]
fn a_notch_deeper_than_the_tread_in_front_is_a_pit() {
    for s in [0.0, 0.2, 0.9, 1.1, 1.15] {
        let side = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 12.0 - s * 10.0],
            [20.0, 12.0],
            [20.0, 20.0],
            [0.0, 20.0],
        ];
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let step = extrude_in(&on, polygon(&side), Vec::new(), -20.0, 0.0);
        let one = cut(&step, &block([10.0, 5.0, 15.0], [20.0, 5.0, 30.0]));
        let was = 20.0 * (400.0 + 10.0 * (12.0 - 5.0 * s)) - 10.0 * 5.0 * 5.0;
        assert!(rel(vol(&one), was) < 1e-12, "{s}: {} for {was}", vol(&one));
        for d in [2.0, 4.0, 7.0] {
            let v = moved(&one, &[([15.0, 7.0, 15.0], -d)], Proofs::Prove).unwrap();
            assert!(rel(v, was - 50.0 * d) < 1e-12, "{s} down by {d}: {v}");
        }
    }
}

/// The same notch over a steep tread that leans sideways too, so that the two corners at its bottom go past the tread
/// one after the other. It stays a pit.
#[test]
fn a_notch_over_a_tread_that_leans_two_ways_is_a_pit() {
    for (s, t) in [
        (0.9, 0.1),
        (1.1, 0.01),
        (1.1, 0.1),
        (1.1, -0.1),
        (1.15, 0.3),
    ] {
        // the tread is 12 high at (20, 7.5) and falls by s along x and by t along y
        let slope = [-s, -t, 12.0 - 60.0 + 20.0 * s + 7.5 * t];
        let over = cut(
            &block([20.0, -10.0, -30.0], [40.0, 50.0, 80.0]),
            &below(slope),
        );
        let step = cut(&block([0.0, 0.0, -20.0], [30.0, 20.0, 40.0]), &over);
        let one = cut(&step, &block([10.0, 5.0, 15.0], [20.0, 5.0, 30.0]));
        for d in [2.0, 4.0, 7.0] {
            let v = moved(&one, &[([15.0, 7.0, 15.0], -d)], Proofs::Prove).unwrap();
            assert!(
                rel(v, vol(&one) - 50.0 * d) < 1e-12,
                "{s} {t} down by {d}: {v}"
            );
        }
    }
}

/// The valley runs along the wall that moves, `at` in from it, and past the inside corner. Right, or refused by name:
/// without a word it was up to 380.25 mm3 too little. The refusal says to cut the strip away instead, and that gives
/// the body.
#[test]
fn a_valley_along_the_wall_is_right_or_refused() {
    let plan = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, -20.0],
        [40.0, -20.0],
        [40.0, 20.0],
        [0.0, 20.0],
    ];
    for (s, at) in [(0.2, 0.5), (0.5, 1.0), (0.9, 0.5), (0.9, 1.0)] {
        let slope = [0.0, s, -s * at];
        let air = cut(
            &block([-50.0, -50.0, 60.0], [140.0, 140.0, 100.0]),
            &below(slope),
        );
        let one = cut(&extrude_xy(polygon(&plan), 0.0, 100.0), &air);
        // the other plane is far under the roof
        let volume = |by| -> f64 {
            let over = |r| 60.0 * area(r) + most([slope, [0.0, 0.0, -1e3]], r);
            ell(by).map(over).iter().sum()
        };
        assert!(rel(vol(&one), volume([0.0; 2])) < 1e-12, "{s} {at}");
        for by in [
            [3.0, 0.0],
            [0.0, 0.4],
            [0.0, 1.5],
            [0.0, 3.0],
            [0.0, 7.0],
            [3.0, 3.0],
        ] {
            let asks = [([20.0, -10.0, 5.0], -by[0]), ([5.0, 0.0, 5.0], -by[1])];
            let asks: Vec<_> = asks.into_iter().filter(|a| a.1 != 0.0).collect();
            match moved(&one, &asks, Proofs::Prove) {
                Ok(v) => assert!(rel(v, volume(by)) < 1e-10, "{s} {at} {by:?}: {v}"),
                Err(OffsetError::Unsupported(why)) => {
                    let front = face_at(&one, [5.0, 0.0, 5.0]);
                    let OffsetUnsupported::TopologyChanges { cause, .. } = &why else {
                        panic!("{s} {at} {by:?}: {why:?}");
                    };
                    let named = matches!(cause, Some(TopologyCause::FoldAlongWall { wall, roof })
                        if *wall == front && roof[0] == face_at(&one, [5.0, at / 2.0, 60.0])
                            && roof[1] == face_at(&one, [5.0, 10.0, 60.0 + s * (10.0 - at)]));
                    assert!(named && by[1] > at, "{s} {at} {by:?}: {why:?}");
                    assert!(why.to_string().contains("cut the strip away"), "{why}");
                    let strip = block([-5.0, -5.0, -5.0], [25.0 + by[0], 5.0 + by[1], 200.0]);
                    let side = block([15.0, -25.0, -5.0], [5.0 + by[0], 25.0 + by[1], 200.0]);
                    let v = vol(&cut(&cut(&one, &strip), &side));
                    assert!(rel(v, volume(by)) < 1e-10, "{s} {at} {by:?} cut away: {v}");
                }
                Err(e) => panic!("{s} {at} {by:?}: {e:?}"),
            }
        }
    }
}
