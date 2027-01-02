// Written for solidcorex. Apache-2.0.
//! A pipe, a reducer whose ends are off-centre to each other and a second pipe, joined and shelled
//! (issue #2700, row `PF11901`). The reducer's wall is ruled between its two circles. Where it
//! leans out past the pipe on one side and in on the other, the crease between them, one closed
//! ring, turns from concave to convex at two points and is tangent there; where the offset is
//! just the radii's difference the wall runs straight on with both pipes along one line. The two
//! offsets cross each other twice over at such a point, and a traced section was refused there.
//!
//! Truth ([`hand`]): the reducer at the angle `a` has the normal `(cos a, sin a, -g)` with `g`
//! its lean there, so its wall moved in by `t` has level sections whose support function is the
//! section's less `t sqrt(1 + g^2)`. The cavity's sections are integrated over the height, each
//! bounded by a pipe or by the reducer on either side of the crease moved. Nothing of the kernel
//! is in it.

#![allow(clippy::unwrap_used, clippy::panic)] // test

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan2, hypot, sin_cos};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;

/// The pipes' radii and lengths, and the reducer between them: `long` high, its top `aside` of
/// its bottom.
#[derive(Clone, Copy, Debug)]
struct Pipes {
    radii: [f64; 2],
    lengths: [f64; 2],
    long: f64,
    aside: [f64; 2],
}

const PLAIN: Pipes = Pipes {
    radii: [5.0, 3.0],
    lengths: [10.0, 10.0],
    long: 10.0,
    aside: [2.0, 0.0],
};

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

impl Pipes {
    fn top(&self) -> f64 {
        self.lengths[0] + self.long + self.lengths[1]
    }

    /// The body, the seams of the pipes and of the reducer at the angles `seams`.
    fn body(&self, seams: [f64; 2]) -> Brep {
        let at = |x: f64, y: f64, z: f64, turn: f64| {
            let (s, c) = sin_cos(turn);
            Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
        };
        let ([r0, r1], [h0, h1], [x, y]) = (self.radii, self.lengths, self.aside);
        let mm = Length::from_mm;
        run(Proofs::Prove, |cx| {
            let pipe = |f: &Frame, r: f64, h: f64, cx: &mut Cx<'_>| {
                scx_make::cylinder(f, mm(r), mm(h), cx).unwrap().body
            };
            let low = pipe(&at(0.0, 0.0, 0.0, seams[0]), r0, h0, cx);
            let high = pipe(&at(x, y, h0 + self.long, seams[0]), r1, h1, cx);
            let ring = |r: f64| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
            let sections = [
                Section::new(at(0.0, 0.0, h0, seams[1]), ring(r0)),
                Section::new(at(x, y, h0 + self.long, seams[1]), ring(r1)),
            ];
            let reducer = loft(&sections, &Loft::new(LoftRules::for_new_loft()), cx).unwrap();
            let two = boolean(&low, &reducer.body, BooleanOp::Union, cx)
                .unwrap()
                .body;
            boolean(&two, &high, BooleanOp::Union, cx).unwrap().body
        })
    }

    /// The volume between the walls and the walls moved in by `t` (module docs); `open`: no
    /// wall at the two ends.
    fn hand(&self, t: f64, open: bool) -> f64 {
        const ROUND: usize = 1440;
        const GAUSS: [(f64, f64); 3] = [
            (0.932_469_514_203_152, 0.171_324_492_379_170),
            (0.661_209_386_466_265, 0.360_761_573_048_139),
            (0.238_619_186_083_197, 0.467_913_934_572_691),
        ];
        let ([r0, r1], [h0, h1], long) = (self.radii, self.lengths, self.long);
        let (k, [sx, sy]) = ((r1 - r0) / long, self.aside.map(|a| a / long));
        // the angle's direction, the lean, the wall's width in a level section and its slope
        let around: Vec<[f64; 5]> = (0..2 * ROUND)
            .map(|i| {
                let (s, c) = sin_cos(PI * (i as f64 + 0.37) / ROUND as f64);
                let (g, turn) = (k + sx * c + sy * s, sy * c - sx * s);
                let w = (1.0 + g * g).sqrt();
                [c, s, g, t * w, t * g * turn / w]
            })
            .collect();
        let steepest = around.iter().fold(0.0_f64, |m, a| m.max(a[2].abs()));
        // the crease moved lies within `t g / 2` of the old one
        let near = 0.75 * t.abs() * steepest + 1e-9;
        // the cavity's section at `z`
        let section = |z: f64| -> f64 {
            let low = z < h0 + 0.5 * long;
            let up = z - h0;
            let (pipe, [ax, ay]) = if low {
                (r0 - t, [0.0; 2])
            } else {
                (r1 - t, self.aside)
            };
            let free = near < up && up < long - near;
            let (dx, dy, r) = (sx * up - ax, sy * up - ay, r0 + k * up);
            let rim: Vec<(f64, f64)> = around
                .iter()
                .map(|&[c, s, g, w, slope]| {
                    let (h, turn) = (dx * c + dy * s + r - w, dy * c - dx * s - slope);
                    let (px, py) = (h * c - turn * s, h * s + turn * c);
                    let out = hypot(px, py);
                    let out = match (free, (g < 0.0) == low) {
                        (true, _) => out,
                        (_, true) => out.min(pipe),
                        (_, false) => out.max(pipe),
                    };
                    (atan2(py, px), out)
                })
                .collect();
            let last = rim.last().copied().into_iter().chain(rim.iter().copied());
            last.zip(&rim)
                .map(|((a, p), &(b, q))| {
                    let d = b - a;
                    0.5 * p * q * (d - TAU * (d / TAU).round())
                })
                .sum()
        };
        let over = |a: f64, b: f64, parts: u32| -> f64 {
            let h = (b - a) / f64::from(parts);
            (0..parts)
                .flat_map(|i| GAUSS.map(|(x, w)| (a + h * (f64::from(i) + 0.5), x, w)))
                .map(|(m, x, w)| {
                    0.5 * h * w * (section(m - 0.5 * h * x) + section(m + 0.5 * h * x))
                })
                .sum()
        };
        let (bottom, top) = if open {
            (0.0, self.top())
        } else {
            (t, self.top() - t)
        };
        let (h, l) = (h0, h0 + long);
        let hollow = PI * (r0 - t) * (r0 - t) * (h - near - bottom)
            + PI * (r1 - t) * (r1 - t) * (top - l - near)
            + over(h - near, h, 16)
            + over(h, h + near, 16)
            + over(h + near, h + 0.5 * long, 3)
            + over(h + 0.5 * long, l - near, 3)
            + over(l - near, l, 16)
            + over(l, l + near, 16);
        PI * (r0 * r0 * h0 + long * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0 + r1 * r1 * h1) - hollow
    }

    /// The two flat ends.
    fn ends(b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect()
    }
}

/// `b` shelled `t` thick inward, its faces `open` left open.
fn walled(b: &Brep, t: f64, open: &[FaceId], proofs: Proofs) -> Result<Brep, String> {
    run(proofs, |cx| {
        shell(b, open, Length::from_mm(-t), Join::Extend, cx)
    })
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}").chars().take(160).collect())
}

/// What is wrong with the wall `t` of `p`, its seams at `seams`, on nets (`twin`) or not:
/// refused, not a clean solid, or off the volume by hand by more than a 1e-6th of it.
fn wrong(
    p: &Pipes,
    seams: [f64; 2],
    (t, open): (f64, bool),
    (twin, proofs): (bool, Proofs),
) -> Option<String> {
    let mut b = p.body(seams);
    // told on the faces as made: on nets the ends are no planes
    let ends = if open { Pipes::ends(&b) } else { vec![] };
    if twin {
        b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    }
    let name = format!("{p:?} seams {seams:?} wall {t} open {open} nets {twin} {proofs:?}");
    let made = match walled(&b, t, &ends, proofs) {
        Ok(made) => made,
        Err(e) => return Some(format!("{name}: {e}")),
    };
    let found = run(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    // outward the wall is what the moved walls hold more than the body
    let hand = p.hand(t, open).abs();
    let off = vol(&made) - hand;
    let faces = made.faces().count();
    println!("{name}: {off:.3e} of {hand:.6}, {faces} faces");
    let wanted = if open { 8 } else { 10 };
    // The proving mode's nets stand up to their aim off the moved walls, the sampled ones a tenth of
    // that; on nets and in that mode the check may leave the two walls that touch undecided.
    let near = if proofs == Proofs::Prove { 2e-6 } else { 1e-6 };
    let told =
        found.list.is_empty() && (found.undecided.is_empty() || twin || proofs == Proofs::Prove);
    (found.class != Class::Solid || !told || off.abs() > near * hand || faces != wanted).then(
        || {
            format!("{name}: off {off:.3e}, {faces} faces, {found:?}")
                .chars()
                .take(900)
                .collect()
        },
    )
}

fn all_right(wrongs: impl Iterator<Item = Option<String>>) {
    let wrongs: Vec<String> = wrongs.flatten().collect();
    assert!(wrongs.is_empty(), "{}", wrongs.join("\n"));
}

/// The issue's own shape, one side straight, with its two walls, closed and with open ends, on the
/// faces as made and on their nets, and in the proving mode.
#[test]
fn a_reducer_straight_on_one_side_is_shelled() {
    let walls = [(0.2, false), (0.2, true), (1.0, false), (1.0, true)];
    let sampled = walls.into_iter().flat_map(|wall| {
        [false, true].map(|twin| wrong(&PLAIN, [0.0, 0.0], wall, (twin, Proofs::Sample)))
    });
    let proving = [(0.2, false), (1.0, true)]
        .map(|wall| wrong(&PLAIN, [0.0, 0.0], wall, (false, Proofs::Prove)));
    all_right(sampled.chain(proving));
}

/// The same reducer leaning less than the radii differ, as much, and past the pipe; to the sides
/// and across; widening and as wide at both ends.
#[test]
fn every_lean_is_shelled() {
    let plain = [
        [1.0, 0.0],
        [1.98, 0.0],
        [2.001, 0.0],
        [3.0, 0.0],
        [0.0, 3.0],
        [-2.0, 2.0],
    ];
    let wide = [[2.0, 0.0], [1.5, 2.5]];
    let even = [[3.0, 0.0], [0.5, 0.25]];
    let of = |radii: [f64; 2], aside: [f64; 2]| Pipes {
        radii,
        aside,
        ..PLAIN
    };
    let sizes: Vec<Pipes> = (plain.map(|a| of([5.0, 3.0], a)).into_iter())
        .chain(wide.map(|a| of([3.0, 5.0], a)))
        .chain(even.map(|a| of([4.0, 4.0], a)))
        .collect();
    all_right(sizes.iter().flat_map(|p| {
        [false, true].map(|twin| wrong(p, [0.6131, 0.0], (0.25, false), (twin, Proofs::Sample)))
    }));
}

/// The pipes' seams and the reducer's each on either touch, beside it and away from it: with the
/// seams together the crease is one ring, else two pieces.
#[test]
fn the_seams_lie_anywhere() {
    // the leaning reducer's touch: `cos a` is the radii's difference over the offset
    let touch = scx_num::fmath::acos(2.0 / 3.0);
    let aside = |x: f64, y: f64| Pipes {
        aside: [x, y],
        ..PLAIN
    };
    let lean = aside(3.0, 0.0);
    let even = Pipes {
        radii: [4.0, 4.0],
        ..lean
    };
    let seams = [
        (lean, [0.0, 0.0]),
        (lean, [touch, touch]),
        (lean, [touch, 0.0]),
        (lean, [1.0, -touch]),
        // a seam beside a touch, where the walls are nearly tangent
        (lean, [touch + 1e-3, 0.0]),
        (lean, [0.0, touch + 1e-3]),
        (lean, [touch - 0.01, touch - 0.01]),
        (PLAIN, [0.01, 0.01]),
        (PLAIN, [0.6131, 0.0]),
        (even, [0.6131, 0.5 * PI]),
        (PLAIN, [1.0, 2.5]),
        (PLAIN, [1e-3, 1e-3]),
        (PLAIN, [PI, PI]),
        (PLAIN, [0.6131, 1.226]),
        // no touch, but the reducer's seam leans along the crease: the two seams that end at one
        // vertex of it part there as the walls move in
        (aside(0.0, 1.0), [0.0, 0.0]),
        (aside(1.0, 1.0), [0.0, 0.0]),
        (aside(0.5, -1.0), [2.0, 2.0]),
        (aside(0.0, 3.0), [0.0, 0.0]),
        (aside(-2.0, 2.0), [0.0, 0.0]),
    ];
    all_right(seams.iter().flat_map(|(p, seams)| {
        [false, true].map(|twin| wrong(p, *seams, (0.2, false), (twin, Proofs::Sample)))
    }));
}

/// A short reducer between wide pipes that leans far to one side.
const STEEP: Pipes = Pipes {
    radii: [16.0, 11.5],
    lengths: [20.0, 6.0],
    long: 12.0,
    aside: [0.5, -12.5],
};

/// The short steep reducer, its seams together and apart; and walls put on outside.
#[test]
fn a_short_steep_reducer_and_outward_walls() {
    let steeps = [[0.0, 0.0], [0.6131, 0.0]]
        .map(|seams| wrong(&STEEP, seams, (0.2, false), (false, Proofs::Sample)));
    let lean = Pipes {
        aside: [0.0, 3.0],
        ..PLAIN
    };
    let outward =
        [-0.2, -1.0].map(|wall| wrong(&lean, [0.0, 0.0], (wall, false), (false, Proofs::Sample)));
    all_right(steeps.into_iter().chain(outward));
}

/// The two seams a hair apart, or by one touch and one of them on it: the ring's arc between them is
/// short and its walls nearly tangent. The steep reducer in the proving mode, which may not tell its
/// walls apart where they touch. What builds is right. What does not is named here with its error, and
/// whether that is a refusal or one of the known internal errors that are still to go: another error,
/// or a refusal that turns into an internal one, fails.
#[test]
fn what_is_not_built_yet_is_refused_or_right() {
    let touch = scx_num::fmath::acos(2.0 / 3.0);
    let of = |radii: [f64; 2], aside: [f64; 2]| Pipes {
        radii,
        aside,
        ..PLAIN
    };
    let lean = of([5.0, 3.0], [3.0, 0.0]);
    let even = of([4.0, 4.0], [3.0, 0.0]);
    let refusal = |name| (false, name);
    let internal = |name| (true, name);
    let rows = [
        (STEEP, [0.0, 0.0], Proofs::Prove, refusal("AtAllowance")),
        (
            lean,
            [touch + 1e-3, touch],
            Proofs::Sample,
            internal("EdgeEndOffVertex"),
        ),
        (
            lean,
            [touch, touch - 0.01],
            Proofs::Sample,
            internal("LoopOpen"),
        ),
        (PLAIN, [0.1, 0.0], Proofs::Sample, internal("LoopOpen")),
        (even, [1.01, 1.0], Proofs::Sample, refusal("EdgeVanishes")),
        (
            even,
            [0.5 * PI, 0.5 * PI],
            Proofs::Sample,
            refusal("TangentCorner"),
        ),
    ];
    let mut other = Vec::new();
    for (p, seams, mode, (fault, name)) in rows {
        let body = p.body(seams);
        let made = run(mode, |cx| {
            shell(&body, &[], Length::from_mm(-0.2), Join::Extend, cx)
        });
        match made {
            Ok(made) => {
                let made = made.body;
                let found =
                    run(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                let hand = p.hand(0.2, false);
                assert!(found.list.is_empty(), "{p:?} {seams:?}: {found:?}");
                assert!((vol(&made) - hand).abs() <= 2e-6 * hand, "{p:?} {seams:?}");
            }
            Err(e) => {
                let (is, text) = (e.kind() == ErrorKind::Defect, format!("{e:?}"));
                if is != fault || !text.contains(name) {
                    other.push(format!("{p:?} {seams:?}: internal {is}, {text}"));
                }
            }
        }
    }
    assert!(other.is_empty(), "{other:#?}");
}
