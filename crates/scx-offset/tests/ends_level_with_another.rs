// Written for solidcorex. Apache-2.0.
//! Issues #3965 and #3966: Offset Face where a moved face ends exactly level with another one, or exactly where the
//! face beside it is used up; and where a wall and the roof move together past a fold of each other.
//!
//! The bodies lie between y = 0 and a wall in runs, and between z = 0 and a roof in runs, or are blocks with such a
//! space taken out. Right is the integral over x of the width times the height, with every face on its new plane: no face
//! stops at its neighbour's end ([`PastEnd::AsBefore`]).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, PastEnd, offset_faces_with};
use scx_planar::{Region, Segment};

/// The corners of a wall in the plan, or of a roof from the side, from the first x to the last.
type Runs<'a> = &'a [[f64; 2]];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// How a body lies: along the axes, or turned about a slanted axis; and which of its two views is extruded first.
#[derive(Debug, Clone, Copy)]
struct Lies {
    turned: bool,
    side_first: bool,
}

const LIES: [Lies; 3] = [
    Lies {
        turned: false,
        side_first: false,
    },
    Lies {
        turned: false,
        side_first: true,
    },
    Lies {
        turned: true,
        side_first: false,
    },
];

impl Lies {
    fn way(self, v: Vec3) -> Vec3 {
        if !self.turned {
            return v;
        }
        let k = Vec3::new(1.0, 2.0, 3.0) / f64::sqrt(14.0);
        let (s, c) = (0.6, 0.8);
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    }

    /// The outline swept along `way`, its first axis x.
    fn prism(self, outline: Runs<'_>, way: Vec3, span: [f64; 2]) -> Brep {
        let pt = |i: usize| Point2::new(outline[i][0], outline[i][1]);
        let sides = (0..outline.len()).map(|i| Segment::line(pt(i), pt((i + 1) % outline.len())));
        let [from, to] = span.map(Length::from_mm);
        run(Proofs::Prove, |cx| {
            let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
            let at = Frame::new(Point3::new(0., 0., 0.), self.way(way), self.way(Vec3::X)).unwrap();
            extrude(&region, &at, Span::new(from, to), cx).unwrap().body
        })
    }

    /// What lies between the wall and y = 0, the roof and z = 0. The first and the last run of the roof are level.
    fn bar(self, wall: Runs<'_>, roof: Runs<'_>) -> Brep {
        let (from, to) = (wall[0][0], wall[wall.len() - 1][0]);
        let mut plan = vec![[from, 0.0], [to, 0.0]];
        plan.extend(wall.iter().rev());
        let (first, last) = (roof[0][1], roof[roof.len() - 1][1]);
        let mut side = vec![[from - 5.0, 0.0], [to + 5.0, 0.0], [to + 5.0, last]];
        side.extend(roof[1..roof.len() - 1].iter().rev());
        side.push([from - 5.0, first]);
        let plan = self.prism(&plan, Vec3::Z, [-5.0, 60.0]);
        let side = self.prism(&side, -Vec3::Y, [-60.0, 20.0]);
        let (a, b) = if self.side_first {
            (side, plan)
        } else {
            (plan, side)
        };
        both(&a, &b, BooleanOp::Intersect)
    }

    /// The face that looks `out` at `far` along it.
    fn face(self, of: &Brep, out: Vec3, far: f64) -> FaceId {
        let out = self.way(out);
        let mut on = of.faces().filter(|f| {
            f.outward_flat().is_some_and(|(p, n)| {
                (n - out).length() < 1e-9 && (p.to_vec().dot(out) - far).abs() < 1e-9
            })
        });
        on.next().unwrap().id()
    }
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// The height of the runs at `x`.
fn at(runs: Runs<'_>, x: f64) -> f64 {
    let w = runs.windows(2).find(|w| x <= w[1][0]).unwrap();
    let ([a, low], [b, end]) = (w[0], w[1]);
    low + (end - low) * (x - a) / (b - a)
}

/// The volume between the wall and y = 0, the roof and z = 0, by Simpson's rule: exact between two corners.
fn between(wall: Runs<'_>, roof: Runs<'_>) -> f64 {
    let mut cuts: Vec<f64> = wall.iter().chain(roof).map(|p| p[0]).collect();
    cuts.sort_by(f64::total_cmp);
    let across = |x: f64| at(wall, x) * at(roof, x);
    let run = |w: &[f64]| {
        (w[1] - w[0]) / 6.0 * (across(w[0]) + 4.0 * across(0.5 * (w[0] + w[1])) + across(w[1]))
    };
    cuts.windows(2).map(run).sum()
}

/// The volume of `body` with `asks` made, clean on the full check, and what it warns of, whichever face is named first
/// and in both proof modes.
#[track_caller]
fn made(
    body: &Brep,
    asks: &[(FaceId, f64)],
    past: PastEnd,
    what: &str,
) -> (Brep, f64, Vec<String>) {
    let mut asks: Vec<_> = asks.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for _ in 0..2 {
            asks.reverse();
            let done = run(proofs, |cx| {
                offset_faces_with(body, &asks, Join::Extend, past, cx)
            });
            let done = done.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let full = |cx: &mut Cx<'_>| scx_check::check(&done.body, cx, scx_check::Scope::Full);
            assert!(run(proofs, full).unwrap().is_clean(), "{what}");
            let to = RelAccuracy::new(1e-12).unwrap();
            let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
            let is = volume(&done.body, to, scratch, budget, &Stop::new())
                .unwrap()
                .value;
            let said: Vec<String> = done
                .report
                .warnings
                .iter()
                .map(|w| match w.kind {
                    // How far the move had gone then is not said where the faces go different distances.
                    WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } => {
                        let near = |x: f64| (x * 1e9).round() / 1e9 + 0.0;
                        let (at, clear) = (at.map(|x| near(x.mm())), clear.map(|x| near(x.mm())));
                        format!("{:?} {at:?} {clear:?} {others}", w.entity)
                    }
                    _ => format!("{w:?}"),
                })
                .collect();
            all.push((done.body, is, said));
        }
    }
    let first = all.swap_remove(0);
    for (_, is, said) in &all {
        assert!(
            (is - first.1).abs() < 1e-9 && *said == first.2,
            "{what}: {is} {said:?}"
        );
    }
    first
}

#[track_caller]
fn right(body: &Brep, asks: &[(FaceId, f64)], want: f64, what: &str) -> (Brep, Vec<String>) {
    let (body, is, said) = made(body, asks, PastEnd::AsBefore, what);
    assert!((is - want).abs() < 1e-6, "{what}: {is} for {want}");
    (body, said)
}

/// Every corner of `body`, a bar, stands where the runs of the wall and the roof put one.
#[track_caller]
fn corners_stand(body: &Brep, lies: Lies, wall: Runs<'_>, roof: Runs<'_>, what: &str) {
    let end = wall[wall.len() - 1][0];
    for v in body.vertices() {
        let p = v.point().to_vec();
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|a| p.dot(lies.way(a)));
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let on = |runs, h: f64| near(h, 0.0) || near(h, at(runs, x.min(end)));
        let cut = wall.iter().chain(roof).any(|c| near(c[0], x));
        assert!(
            cut && on(wall, y) && on(roof, z),
            "{what}: a corner at {x} {y} {z}"
        );
    }
}

/// The first body of #3965: the wall y = 8 goes in as the low level run of the roof comes up to the level of the first
/// one, across a ridge that stays. The next wall leans outward, or inward.
#[test]
fn a_roof_run_comes_up_level_with_another_as_the_wall_goes_in() {
    for lies in LIES {
        for lean in [0.125, -0.125] {
            let end = 8.0 + 12.0 * lean;
            let wall = [[-12., 8.], [0., 8.], [12., end]];
            let roof = [[-12., 10.], [-4., 10.], [-2., 12.], [1., 9.], [12., 9.]];
            let given = lies.bar(&wall, &roof);
            let picks = [
                (lies.face(&given, Vec3::Y, 8.0)),
                lies.face(&given, Vec3::Z, 9.0),
            ];
            for by in [0.5, 1.0, 1.5] {
                for up in [0.99, 1.0, 1.01] {
                    // The two walls meet at x = -by / lean now, for 1.5 at one end of the bar.
                    let meet = -by / lean;
                    let wall: &[[f64; 2]] = match (by < 1.5, lean > 0.0) {
                        (true, _) => &[[-12., 8. - by], [meet, 8. - by], [12., end]],
                        (_, true) => &[[-12., 6.5], [12., end]],
                        _ => &[[-12., 6.5], [12., 6.5]],
                    };
                    let roof = [
                        [-12., 10.],
                        [-4., 10.],
                        [-2., 12.],
                        [1. - up, 9. + up],
                        [12., 9. + up],
                    ];
                    let what = format!("{lies:?} lean {lean}, in {by}, up {up}");
                    let asks = [(picks[0], -by), (picks[1], up)];
                    let (body, _) = right(&given, &asks, between(wall, &roof), &what);
                    corners_stand(&body, lies, wall, &roof, &what);
                    // No face here goes past an end at which it would stop.
                    let (_, is, _) = made(&given, &asks, PastEnd::Stop, &what);
                    assert!((is - between(wall, &roof)).abs() < 1e-6, "{what}: {is}");
                }
            }
        }
    }
}

/// The second body of #3965: a pocket's ceiling comes down level with the lower one behind the ramp between them, which
/// is used up, as the wall goes into the stock.
#[test]
fn a_ceiling_comes_down_level_with_another_as_the_wall_goes_out() {
    let wall = [[-15., 8.], [0., 8.], [10., 9.5]];
    let roof = [[-15., 10.], [-1., 10.], [1., 5.], [10., 5.]];
    for lies in LIES {
        let block = [[-15., -10.], [20., -10.], [20., 40.], [-15., 40.]];
        let block = lies.prism(&block, Vec3::Z, [-10.0, 30.0]);
        let given = both(&block, &lies.bar(&wall, &roof), BooleanOp::Subtract);
        let (side, top) = (
            lies.face(&given, -Vec3::Y, -8.0),
            lies.face(&given, -Vec3::Z, -10.0),
        );
        for out in [0.0, 0.01, 0.5] {
            let wall = [[-15., 8. + out], [out / 0.15, 8. + out], [10., 9.5]];
            for (down, roof) in [
                (
                    4.99,
                    &[[-15., 5.01], [0.996, 5.01], [1., 5.], [10., 5.]][..],
                ),
                (5.0, &[[-15., 5.], [10., 5.]]),
            ] {
                let mut asks = vec![(top, down)];
                if out > 0.0 {
                    asks.push((side, -out));
                }
                let what = format!("{lies:?} out {out}, down {down}");
                let want = 35.0 * 50.0 * 40.0 - between(&wall, roof);
                let (body, _) = right(&given, &asks, want, &what);
                let faces = if down < 5.0 { 14 } else { 12 };
                assert_eq!(body.faces().count(), faces, "{what}");
            }
        }
    }
}

/// The body of #3966: a pocket's ceiling goes up to where the ramp beside it ends, and the ramp is used up. A slab
/// elsewhere that goes up or down in the same move changes neither the pocket nor what is said of it.
#[test]
fn a_ceiling_goes_up_to_the_end_of_a_ramp_whatever_moves_elsewhere() {
    let wall = [[-12., 8.], [0., 8.], [10., 6.75]];
    let roof = [[-12., 10.], [-3., 10.], [2., 11.], [6., 9.], [10., 9.]];
    for lies in LIES {
        let block = [[-12., -10.], [18., -10.], [18., 30.], [-12., 30.]];
        let block = lies.prism(&block, Vec3::Z, [-10.0, 25.0]);
        let slab = [[-12., 15.], [18., 15.], [18., 30.], [-12., 30.]];
        let slab = lies.prism(&slab, Vec3::Z, [25.0, 26.0]);
        let block = both(&block, &slab, BooleanOp::Union);
        let given = both(&block, &lies.bar(&wall, &roof), BooleanOp::Subtract);
        let (ceiling, top) = (
            lies.face(&given, -Vec3::Z, -10.0),
            lies.face(&given, Vec3::Z, 26.0),
        );
        for up in [0.9, 0.99, 1.0] {
            let mut roof = vec![[-12., 10. + up], [-3. + 5. * up, 10. + up]];
            if up < 1.0 {
                roof.push([2., 11.]);
            }
            roof.extend([[6., 9.], [10., 9.]]);
            let want = 30.0 * 40.0 * 35.0 + 450.0 - between(&wall, &roof);
            let what = format!("{lies:?} up {up}");
            let (_, alone) = right(&given, &[(ceiling, -up)], want, &what);
            assert_eq!(alone.is_empty(), up < 1.0, "{what}: {alone:?}");
            for lift in [0.5, -0.5] {
                let what = format!("{what}, the slab {lift}");
                let asks = [(ceiling, -up), (top, lift)];
                let (_, said) = right(&given, &asks, want + 450.0 * lift, &what);
                assert_eq!(said, alone, "{what}");
            }
        }
    }
}

/// A wall comes out level with the one before it where the roof has a fold at the end of that one: four faces meet at
/// the corner between them, and when its edges close is not read. A lump of 0.4 stood there with the faces looking the
/// right way. That is refused; with the fold a tenth of a millimetre aside it is built.
#[test]
fn a_wall_that_comes_out_level_at_a_corner_of_four_faces_leaves_no_lump() {
    let wall = [[-15., 8.], [-2., 8.], [3., 6.5], [10., 6.5]];
    let level = [[-15., 8.], [10., 8.]];
    for lies in LIES {
        for fold in [-2.0, -2.1] {
            let roof = [[-15., 10.], [-4., 10.], [fold, 12.], [1., 9.], [10., 9.]];
            let given = lies.bar(&wall, &roof);
            let asks = [
                (lies.face(&given, Vec3::Y, 6.5), 1.5),
                (lies.face(&given, Vec3::Z, 9.0), 1.0),
            ];
            let end = 1.0 - (1.0 - fold) / 3.0;
            let roof = [[-15., 10.], [-4., 10.], [fold, 12.], [end, 10.], [10., 10.]];
            let what = format!("{lies:?} fold {fold}");
            if fold < -2.0 {
                let (body, _) = right(&given, &asks, between(&level, &roof), &what);
                corners_stand(&body, lies, &level, &roof, &what);
                continue;
            }
            let asks = asks.map(|(f, d)| (f, Length::from_mm(d)));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = run(proofs, |cx| {
                    offset_faces_with(&given, &asks, Join::Extend, PastEnd::AsBefore, cx)
                });
                let refused = matches!(
                    made,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { .. }
                    ))
                );
                assert!(refused, "{what}");
            }
        }
    }
}

/// The lower run of a roof comes up level with the upper one, past the corner of two walls: the ramp between them is
/// used up, and no lip is left over it. In a pocket a sliver of 0.05 stood there.
#[test]
fn a_low_run_comes_up_level_with_the_high_one_past_a_corner_of_the_walls() {
    let wall = [[-15., 8.], [0., 8.], [10., 6.8]];
    let fall = [[-15., 10.], [-1., 10.], [1., 5.], [10., 5.]];
    for lies in LIES {
        let bar = lies.bar(&wall, &fall);
        let block = [[-15., -10.], [20., -10.], [20., 40.], [-15., 40.]];
        let block = lies.prism(&block, Vec3::Z, [-10.0, 30.0]);
        let pocket = both(&block, &bar, BooleanOp::Subtract);
        for up in [4.99, 5.0] {
            let roof = [
                [-15., 10.],
                [-1., 10.],
                [1. - 0.4 * up, 5. + up],
                [10., 5. + up],
            ];
            let want = between(&wall, &roof);
            let what = format!("{lies:?} up {up}");
            let low = lies.face(&bar, Vec3::Z, 5.0);
            right(&bar, &[(low, up)], want, &what);
            let low = lies.face(&pocket, -Vec3::Z, -5.0);
            right(&pocket, &[(low, -up)], 35.0 * 50.0 * 40.0 - want, &what);
        }
    }
}

/// The wall y = 8 goes out past the end of the bar, where the slanted one is the wall all along, and the rising run of
/// the roof comes up to a little short of the end too. A wedge stood there between the slanted wall and y = 10, under
/// the level run: 0.0057 a tenth short, with the back of the rising run under it. At 0.3 and 0.5 none did.
#[test]
fn a_wall_used_up_as_the_roof_beside_it_nearly_is_leaves_no_wedge() {
    let given_wall = [[-15., 8.], [0., 8.], [10., 6.8]];
    let given_roof = [[-15., 10.], [-3., 10.], [2., 11.], [6., 9.], [10., 9.]];
    let wall = [[-15., 9.8], [10., 6.8]];
    for lies in LIES {
        let given = lies.bar(&given_wall, &given_roof);
        let lean = f64::sqrt(1.04);
        let up = Vec3::new(-0.2, 0.0, 1.0) / lean;
        let picks = [
            lies.face(&given, Vec3::Y, 8.0),
            lies.face(&given, up, 10.6 / lean),
        ];
        for short in [0.5, 0.3, 0.2, 0.1, 0.05, 0.01, 0.001] {
            let by = 2.4 / lean - short;
            let rise = by * lean;
            let top = 2.0 - rise / 0.7;
            let roof = [
                [-15., 10.],
                [-3.0 - 5.0 * rise, 10.],
                [top, 12.0 - 0.5 * top],
                [6., 9.],
                [10., 9.],
            ];
            let what = format!("{lies:?} {short} short");
            let asks = [(picks[0], 2.0), (picks[1], by)];
            let (body, said) = right(&given, &asks, between(&wall, &roof), &what);
            corners_stand(&body, lies, &wall, &roof, &what);
            assert_eq!(body.faces().count(), 9, "{what}");
            assert!(said.is_empty(), "{what}: {said:?}");
        }
    }
}

/// The bottom of a valley in the roof goes down as the wall goes in past it, until the bottom is used up between the two
/// slopes, and a hair before. What was left of the wall's corner stood there: 1936.6426 for 1940.2521 in the bar.
#[test]
fn a_valley_is_used_up_as_the_wall_goes_in_past_it() {
    let wall = [[-15., 8.], [0., 8.], [10., 9.5]];
    let roof = [
        [-15., 10.],
        [-6., 10.],
        [-4., 8.],
        [-1., 8.],
        [2., 11.],
        [10., 11.],
    ];
    for lies in LIES {
        let bar = lies.bar(&wall, &roof);
        let block = [[-15., -10.], [20., -10.], [20., 40.], [-15., 40.]];
        let block = lies.prism(&block, Vec3::Z, [-10.0, 30.0]);
        let pocket = both(&block, &bar, BooleanOp::Subtract);
        for by in [0.5, 1.0] {
            for down in [1.49, 1.5] {
                let wall = [[-15., 8. - by], [-by / 0.15, 8. - by], [10., 9.5]];
                let mut roof = vec![[-15., 10.], [-6., 10.], [-4. + down, 8. - down]];
                if down < 1.5 {
                    roof.push([-1. - down, 8. - down]);
                }
                roof.extend([[2., 11.], [10., 11.]]);
                let want = between(&wall, &roof);
                let what = format!("{lies:?} in {by}, down {down}");
                let picks = |of: &Brep, out: f64| {
                    let side = lies.face(of, Vec3::Y * out, 8.0 * out);
                    [
                        (side, -by * out),
                        (lies.face(of, Vec3::Z * out, 8.0 * out), -down * out),
                    ]
                };
                let (body, _) = right(&bar, &picks(&bar, 1.0), want, &what);
                corners_stand(&body, lies, &wall, &roof, &what);
                let want = 35.0 * 50.0 * 40.0 - want;
                right(&pocket, &picks(&pocket, -1.0), want, &what);
            }
        }
    }
}

/// The runs moved by `by`, a distance for each along its normal, those of `gone` used up: the others meet.
fn runs_moved(runs: Runs<'_>, by: &[(usize, f64)], gone: &[usize]) -> Vec<[f64; 2]> {
    let mut lines = Vec::new();
    for (i, w) in runs.windows(2).enumerate() {
        let lean = (w[1][1] - w[0][1]) / (w[1][0] - w[0][0]);
        let d: f64 = by.iter().filter(|b| b.0 == i).map(|b| b.1).sum();
        if !gone.contains(&i) {
            lines.push((lean, w[0][1] - lean * w[0][0] + d * hypot(lean, 1.0)));
        }
    }
    let on = |(lean, high): (f64, f64), x: f64| [x, lean * x + high];
    let mut out = vec![on(lines[0], runs[0][0])];
    for w in lines.windows(2) {
        out.push(on(w[0], (w[1].1 - w[0].1) / (w[0].0 - w[1].0)));
    }
    out.push(on(lines[lines.len() - 1], runs[runs.len() - 1][0]));
    assert!(out.windows(2).all(|w| w[0][0] < w[1][0]), "{out:?}");
    out
}

/// Runs by number, with how far each moves.
type By<'a> = &'a [(usize, f64)];

/// A wall with one fold beside a roof with a short run between two slopes, 2 long, as a bar and as the hollow of a block:
/// runs of both move at once, by different distances, and the short run is used up on the way or the wall's fold passes
/// those of the roof. Every face ends on the one it meets then, wherever the move has to stop past an end.
#[test]
fn a_wall_and_a_roof_that_pass_each_others_folds_end_on_one_another() {
    let wall = [[-15.0, 8.0], [0.0, 8.0], [10.0, 9.5]];
    let roof = [[-20.0, 10.0], [-1.0, 8.5], [1.0, 8.6], [15.0, 10.0]];
    let moves: [Move<'_>; 6] = [
        (&[(1, -0.3)], &[(1, -1.0)], [&[], &[1]], true),
        (&[(1, -1.0)], &[(1, -0.3), (2, -0.25)], [&[], &[1]], true),
        (
            &[(0, 1.0), (1, 0.3)],
            &[(1, 0.3), (2, 1.0)],
            [&[], &[1]],
            true,
        ),
        (&[(0, 1.0), (1, 0.3)], &[(2, 1.2)], [&[], &[1]], false),
        (&[(1, 2.5)], &[(1, -0.3), (2, 0.3)], [&[0], &[1]], false),
        (&[(1, 2.5)], &[(1, -0.3)], [&[0], &[1]], false),
    ];
    pass_folds(&wall, &roof, &moves);
}

/// The short run of a roof, level between two slopes, goes up by itself until it is used up and further: the slopes end on
/// one another. They do so on the side of the wall's fold that the run's end has gone past, and no fin is left over the
/// wall there.
#[test]
fn a_run_used_up_past_the_walls_fold_leaves_no_fin() {
    let wall = [[-15.0, 8.0], [0.0, 8.0], [10.0, 9.5]];
    let roof = [[-20.0, 7.0], [-3.0, 10.0], [1.0, 10.0], [15.0, 7.0]];
    let moves: [Move<'_>; 2] = [
        (&[], &[(1, 0.6)], [&[], &[1]], true),
        (&[], &[(1, 2.0)], [&[], &[1]], true),
    ];
    pass_folds(&wall, &roof, &moves);
}

/// The wall's last run and the first two of the roof move by one distance, past each other's folds, while the wall's
/// first run and the roof's last one stay. That is no filling grown by one wall: what meets past a face here ends on it.
/// A hair more or less for one of them makes no odds.
#[test]
fn a_fold_that_passes_where_three_go_one_distance_leaves_nothing_standing() {
    let wall = [[-15.0, 8.0], [-2.5, 7.5], [10.0, 8.5]];
    let roof = [[-20.0, 10.0], [-3.0, 8.5], [-2.0, 10.5], [15.0, 9.0]];
    for far in [1.0, 1.0 - 1e-9, 1.0 + 1e-9] {
        let moves: [Move<'_>; 1] = [(&[(1, far)], &[(0, 1.0), (1, 1.0)], [&[], &[]], true)];
        pass_folds(&wall, &roof, &moves);
    }
}

/// The run of the wall that goes up and two of the roof move by three distances, and the wall's fold passes the rising run
/// of the roof on the way: what meets there moved, all of it.
#[test]
fn a_fold_that_passes_where_all_that_meet_move_leaves_nothing_standing() {
    let wall = [[-15.0, 8.0], [-2.5, 7.5], [10.0, 8.5]];
    let roof = [[-20.0, 10.0], [-3.0, 8.5], [-2.0, 10.5], [15.0, 9.0]];
    let moves: [Move<'_>; 2] = [
        (&[(1, 1.2)], &[(0, 1.0), (1, 0.3)], [&[], &[]], true),
        (
            &[(1, 1.2)],
            &[(0, 0.3), (1, 1.0), (2, 0.25)],
            [&[], &[]],
            true,
        ),
    ];
    pass_folds(&wall, &roof, &moves);
}

/// The runs of the wall and of the roof with how far each moves, those of either that are used up, and whether it is made
/// where an end stops a move: the others are refused there, which is asked elsewhere.
type Move<'a> = (By<'a>, By<'a>, [&'a [usize]; 2], bool);

/// The bar of `wall` and `roof`, and the block with it cut out, with each of `moves` made.
#[track_caller]
fn pass_folds(wall: &[[f64; 2]; 3], roof: &[[f64; 2]; 4], moves: &[Move<'_>]) {
    for lies in LIES {
        // the roof's last corner lies where the bar's side view ends
        let plan = [[-15.0, 0.0], [10.0, 0.0], wall[2], wall[1], wall[0]];
        let side = [
            [-20.0, 0.0],
            [15.0, 0.0],
            roof[3],
            roof[2],
            roof[1],
            roof[0],
        ];
        let plan = lies.prism(&plan, Vec3::Z, [-5.0, 60.0]);
        let side = lies.prism(&side, -Vec3::Y, [-60.0, 20.0]);
        let (a, b) = if lies.side_first {
            (&side, &plan)
        } else {
            (&plan, &side)
        };
        let bar = both(a, b, BooleanOp::Intersect);
        let block = [[-20.0, -10.0], [15.0, -10.0], [15.0, 40.0], [-20.0, 40.0]];
        let block = lies.prism(&block, Vec3::Z, [-10.0, 30.0]);
        let hollow = both(&block, &bar, BooleanOp::Subtract);
        for &(w, r, gone, stops) in moves {
            let to_wall = runs_moved(wall, w, gone[0]);
            let to_roof = runs_moved(roof, r, gone[1]);
            // the roof within the bar's ends
            let (from, to) = (wall[0][0], wall[2][0]);
            let mut over = vec![[from, at(&to_roof, from)], [to, at(&to_roof, to)]];
            over.splice(
                1..1,
                to_roof.iter().copied().filter(|p| from < p[0] && p[0] < to),
            );
            let want = between(&to_wall, &over);
            for (body, out) in [(&bar, 1.0), (&hollow, -1.0)] {
                let face = |runs: Runs<'_>, i: usize, up: Vec3| {
                    let ([a, low], [b, end]) = (runs[i], runs[i + 1]);
                    let lean = (end - low) / (b - a);
                    let n = (up - Vec3::X * lean) / hypot(lean, 1.0);
                    lies.face(body, n * out, out * (low - lean * a) / hypot(lean, 1.0))
                };
                let walls = w.iter().map(|&(i, d)| (face(wall, i, Vec3::Y), d * out));
                let roofs = r.iter().map(|&(i, d)| (face(roof, i, Vec3::Z), d * out));
                let asks: Vec<_> = walls.chain(roofs).collect();
                let want = if out > 0.0 {
                    want
                } else {
                    35.0 * 50.0 * 40.0 - want
                };
                for past in [PastEnd::AsBefore, PastEnd::Stop, PastEnd::CutThrough] {
                    if past != PastEnd::AsBefore && !stops {
                        continue;
                    }
                    let what = format!("{lies:?} {w:?} {r:?} {out} {past:?}");
                    let (made, is, said) = made(body, &asks, past, &what);
                    assert!((is - want).abs() < 1e-6, "{what}: {is} for {want}");
                    // every run is there yet, so nothing is said to be gone
                    let lost = said.iter().any(|w| w.contains("FeatureRemoved"));
                    assert!(
                        !gone.iter().all(|g| g.is_empty()) || !lost,
                        "{what}: {said:?}"
                    );
                    if out > 0.0 {
                        corners_stand(&made, lies, &to_wall, &over, &what);
                    }
                }
            }
        }
    }
}
