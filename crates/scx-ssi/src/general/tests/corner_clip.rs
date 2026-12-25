// Written for solidcorex. Apache-2.0.
//! Row PF7608: a wall standing across the sharp corner of a skewed planar net. Its line runs over
//! the net for a stretch far shorter than the wall, beginning over one side and ending over the
//! other.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::march::Rule;
use super::super::{crossing_by, intersect};

fn net(k: [usize; 2], points: Vec<[f64; 3]>) -> Surface {
    let kv = |n: usize| KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
    let net = Net::new(k[0], k[1], points).unwrap();
    Surface::from(NurbsSurface::new(kv(k[0]), kv(k[1]), net, None).unwrap())
}

/// The planar patch `(x0 + u + v, lean v, 0)`: its corner at `(x0 + 2, lean)` is sharp, and
/// `lean s` wide a way `s` short of it.
fn skewed(x0: f64, lean: f64) -> Surface {
    let at = |u: f64, v: f64| [x0 + u + v, lean * v, 0.0];
    net(
        [2, 2],
        vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
    )
}

/// The wall square to `z = 0` over the line `x`, from `y0` to `y1`, bowed `bow` at its middle.
fn wall(x: f64, y0: f64, y1: f64, bow: f64) -> Surface {
    let row = [[x, y0], [x + bow, 0.5 * (y0 + y1)], [x, y1]];
    net(
        [3, 2],
        row.iter()
            .flat_map(|p| [[p[0], p[1], -1.0], [p[0], p[1], 1.0]])
            .collect(),
    )
}

/// Walls `s` short of the corner cross the patch along `lean s`: a curve of that length, or one
/// touch where that is within the resolution. Walls as far past the corner meet nothing, or touch it
/// where they pass within the resolution.
#[test]
fn a_wall_across_a_sharp_corner_meets_it_however_short_the_stretch() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut wrong = Vec::new();
    for x0 in [0.0, 1000.0] {
        for lean in [0.01, 0.1, 0.5, 2.0] {
            for chord in [3e-6, 9e-6, 1.3e-4, 1e-2] {
                for [y0, y1] in [[-3.0, 4.0], [-0.7, 9.0]] {
                    for (short, swapped) in
                        [(true, false), (true, true), (false, false), (false, true)]
                    {
                        let s = chord / lean;
                        let at = x0 + 2.0 - if short { s } else { -s };
                        let (p, w) = (skewed(x0, lean), wall(at, lean + y0, lean + y1, 0.0));
                        let (a, b) = if swapped { (&w, &p) } else { (&p, &w) };
                        let (mut budget, stop) = (Budget::new(400_000), Stop::new());
                        let got = intersect(
                            a,
                            &whole,
                            b,
                            &whole,
                            [Accuracy::ZERO; 2],
                            Resolution::new(Length::from_mm(1e-5)).unwrap(),
                            Length::from_mm(1e-6),
                            &mut budget,
                            &stop,
                        );
                        let tag =
                            format!("x0 {x0} lean {lean} chord {chord:e} {y0} {short} {swapped}");
                        let t = match got {
                            Ok(t) => t,
                            Err(e) => {
                                wrong.push(format!("{tag}: {e:?}"));
                                continue;
                            }
                        };
                        let n = [t.branches.len(), t.touches.len(), t.coincident.len()];
                        let want = match (short, chord > 1e-5) {
                            // A miss within the resolution may be a touch.
                            (false, _) if s < 1e-5 && n == [0, 1, 0] => n,
                            (false, _) => [0, 0, 0],
                            (true, true) => [1, 0, 0],
                            (true, false) => [0, 1, 0],
                        };
                        let long = t.branches.first().map(|b| {
                            let d = b.curve.domain();
                            let y = |x| b.curve.point(x, scx_nurbs::Approach::Above).unwrap()[1];
                            (y(d.max()) - y(d.min())).abs()
                        });
                        if n != want || long.is_some_and(|l| (l - chord).abs() > 2e-6) {
                            wrong.push(format!("{tag}: {n:?} {long:?} used {}", budget.used()));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// What the two share: branches, touches, coincident pieces; and whether the answer owes a proof.
fn asked(a: &Surface, b: &Surface) -> ([usize; 3], bool) {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (mut budget, stop) = (Budget::new(400_000), Stop::new());
    let t = intersect(
        a,
        &whole,
        b,
        &whole,
        [Accuracy::ZERO; 2],
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
        Length::from_mm(1e-6),
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let n = [t.branches.len(), t.touches.len(), t.coincident.len()];
    (n, t.owed.is_some())
}

/// A wall through the corner itself, its place a number both hold exactly, touches the patch
/// there: one point.
#[test]
fn a_wall_through_a_sharp_corner_touches_it() {
    for x0 in [0.0, 1000.0] {
        for lean in [0.5, 2.0] {
            let p = skewed(x0, lean);
            let w = wall(x0 + 2.0, lean - 3.0, lean + 4.0, 0.0);
            assert_eq!(asked(&p, &w), ([0, 1, 0], false), "{x0} {lean}");
            assert_eq!(asked(&w, &p), ([0, 1, 0], false), "{x0} {lean} swapped");
        }
    }
}

/// A wall almost along a square patch's side, that passes its corner a little way off and stays
/// clear of the side: nothing is shared, and it is proved (no stretch of the wall's line is as
/// short as it is near, so distance alone does not show it).
#[test]
fn a_wall_that_runs_close_along_a_side_past_the_corner_is_settled() {
    let p = net(
        [2, 2],
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    for off in [1e-3, 3e-5] {
        for slope in [1e-1, 1e-3, 1e-5] {
            let at = |x: f64| [x, 1.0 + off + slope * x];
            let ([x0, y0], [x1, y1]) = (at(-4.0), at(5.0));
            let w = net(
                [2, 2],
                vec![[x0, y0, -1.0], [x0, y0, 1.0], [x1, y1, -1.0], [x1, y1, 1.0]],
            );
            // The line runs into the square's own span of x above the side: past it all along.
            assert_eq!(asked(&p, &w), ([0; 3], false), "{off} {slope}");
            assert_eq!(asked(&w, &p), ([0; 3], false), "{off} {slope} swapped");
        }
    }
}

/// Walls that cut a patch's corner off, square or skewed: the line runs from past one side to past
/// the next, not across the patch between opposite sides, and is over it for `s` of its length in
/// either parameter. However short that is, it is a curve as long as the stretch, or one touch
/// where that is within the resolution. As far past the corner there is nothing, or a touch where
/// the wall passes within the resolution.
#[test]
fn a_wall_that_cuts_a_corner_off_meets_it_however_short_the_stretch() {
    let mut wrong = Vec::new();
    for x0 in [0.0, 1000.0] {
        for (skew, high) in [(0.0, 1.0), (0.5, 1.0), (1.0, 0.5), (-0.5, 1.0)] {
            let at = |u: f64, v: f64| [x0 + u + skew * v, high * v, 0.0];
            let p = net(
                [2, 2],
                vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
            );
            for s in [2e-6, 5e-6, 9e-5, 1e-3, 1e-2] {
                for (a, b) in [(0.3, 0.55), (0.71, 0.13)] {
                    for short in [true, false] {
                        let s = if short { s } else { -s };
                        // u + v = 2 - s, over the patch from (1, 1 - s) to (1 - s, 1).
                        let ([x, y, _], [z, w, _]) =
                            (at(1.0 + a, 1.0 - s - a), at(1.0 - s - b, 1.0 + b));
                        let wall = net(
                            [2, 2],
                            vec![[x, y, -1.0], [x, y, 1.0], [z, w, -1.0], [z, w, 1.0]],
                        );
                        let chord = fmath::hypot(skew - 1.0, high) * s.abs();
                        // How far the line passes from the corner.
                        let off = high * s.abs() / fmath::hypot(skew - 1.0, high);
                        for (n, owed) in [asked(&p, &wall), asked(&wall, &p)] {
                            let ok = match (short, chord > 1e-5) {
                                (true, true) => n == [1, 0, 0],
                                (true, false) => n == [0, 1, 0],
                                (false, _) => n == [0; 3] || (n == [0, 1, 0] && off <= 1e-5),
                            };
                            if !ok || owed {
                                wrong.push(format!("{x0} {skew} {high} {s:e} {a}: {n:?} {owed}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// Walls that cross a skewed patch's corner, their search cut off before it finds the crossing: the
/// answer is empty and wrong, and every such answer owes the proof, under Prove and Sample alike.
/// With the search whole each finds its crossing and owes nothing. (A wall that misses the corner
/// is ruled out before the search.)
#[test]
fn an_empty_answer_left_unsettled_at_a_corner_owes_its_proof() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let at = |u: f64, v: f64| [u + v, 0.5 * v, 0.0];
    let p = net(
        [2, 2],
        vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
    );
    for (proofs, rule) in [
        (Proofs::Prove, Rule::CERTIFIED),
        (Proofs::Sample, Rule::SAMPLED.under(Proofs::Sample)),
    ] {
        for tries in [Some(0), None] {
            let mut empty = 0;
            for s in [2e-6, 5e-6, 9e-5, 1e-3, 1e-2] {
                for (a, b) in [(0.3, 0.55), (0.71, 0.13)] {
                    let ([x, y, _], [z, w, _]) =
                        (at(1.0 + a, 1.0 - s - a), at(1.0 - s - b, 1.0 + b));
                    let wall = net(
                        [2, 2],
                        vec![[x, y, -1.0], [x, y, 1.0], [z, w, -1.0], [z, w, 1.0]],
                    );
                    for [f, g] in [[&p, &wall], [&wall, &p]] {
                        let (t, _) = crossing_by(
                            [f, g],
                            [&whole; 2],
                            [Accuracy::ZERO; 2],
                            [Length::from_mm(0.0); 2],
                            &[],
                            (
                                Resolution::new(Length::from_mm(1e-5)).unwrap(),
                                Length::from_mm(1e-6),
                            ),
                            true,
                            None,
                            tries.map_or(rule, |n| rule.cut_off_at(n)),
                            &mut Budget::new(400_000),
                            &Stop::new(),
                        )
                        .unwrap_or_else(|e| panic!("{proofs:?} {s:e}: {e:?}"));
                        let none = t.branches.is_empty() && t.touches.is_empty();
                        let owes = t.owed == Some(Owed::CornerPass);
                        assert_eq!(owes, none, "{proofs:?} {tries:?} {s:e} {a}: {:?}", t.owed);
                        empty += usize::from(none);
                    }
                }
            }
            assert_eq!(empty > 0, tries.is_some(), "{proofs:?} {tries:?}: {empty}");
        }
    }
}
