// Written for solidcorex. Apache-2.0.
//! Row PF12975: a ceiling that folds up a hair beside the inside corner of an L, moved in. The fold passes two more
//! corners of the L as near, so the ceiling has edges there of a few hundredths of a micron, which turn round when it
//! moves. A pocket kept the triangle beyond the corner over the whole way of the move, with a clean check.
//!
//! Right is the integral of the ceiling's height over the L: every face keeps its plane.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};

/// The L is `wide` by `side`, and a leg `leg` deep under it from its inside corner (`side`, 0) on. Its floor is at 0.
/// The ceiling is at `high` up to x + y = `side`, and goes up by `rise` of what x + y goes past that.
struct Ell {
    side: f64,
    wide: f64,
    leg: f64,
    high: f64,
    rise: f64,
}

const ISSUE: Ell = Ell {
    side: 20.0,
    wide: 40.0,
    leg: 20.0,
    high: 60.0,
    rise: 0.5,
};
const OWN: Ell = Ell {
    side: 14.0,
    wide: 23.0,
    leg: 9.0,
    high: 35.0,
    rise: 0.8,
};

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn prism(outline: &[[f64; 2]], way: Vec3, across: Vec3, span: [f64; 2]) -> Brep {
    let pt = |i: usize| Point2::new(outline[i][0], outline[i][1]);
    let sides = (0..outline.len()).map(|i| Segment::line(pt(i), pt((i + 1) % outline.len())));
    let [from, to] = span.map(Length::from_mm);
    run(Proofs::Prove, |cx| {
        let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
        let at = Frame::new(Point3::new(0., 0., 0.), way, across).unwrap();
        extrude(&region, &at, Span::new(from, to), cx).unwrap().body
    })
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// The outline of the block round a pocket.
const BLOCK: [[f64; 2]; 4] = [[-30., -50.], [70., -50.], [70., 50.], [-30., 50.]];

impl Ell {
    /// The L from above.
    fn plan(&self) -> [[f64; 2]; 6] {
        let Self {
            side, wide, leg, ..
        } = *self;
        [
            [0., 0.],
            [side, 0.],
            [side, -leg],
            [wide, -leg],
            [wide, side],
            [0., side],
        ]
    }

    /// The body with its fold at x + y = `fold`, the ceiling a block's top or a pocket's.
    fn body(&self, fold: f64, pocket: bool) -> Brep {
        let Self { high, rise, .. } = *self;
        // Seen along the fold, with (x + y) / sqrt 2 to the right.
        let root = f64::sqrt(2.0);
        let below = [
            [-100., -100.],
            [100., -100.],
            [100., high + rise * (100. * root - fold)],
            [fold / root, high],
            [-100., high],
        ];
        let below = prism(
            &below,
            Vec3::new(1., -1., 0.),
            Vec3::new(1., 1., 0.),
            [-100., 100.],
        );
        let ell = prism(&self.plan(), Vec3::Z, Vec3::X, [0., 200.]);
        let ell = both(&ell, &below, BooleanOp::Intersect);
        if !pocket {
            return ell;
        }
        let block = prism(&BLOCK, Vec3::Z, Vec3::X, [-30., 180.]);
        both(&block, &ell, BooleanOp::Subtract)
    }

    /// The L's volume under a ceiling at `high` that goes up from x + y = `fold` on.
    fn volume(&self, high: f64, fold: f64) -> f64 {
        // The integral of what x + y goes past the fold by.
        let past = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
            let g = |s: f64| powi((s - fold).max(0.0), 3) / 6.0;
            g(b + d) - g(a + d) - g(b + c) + g(a + c)
        };
        let Self {
            side, wide, leg, ..
        } = *self;
        let area = wide * side + (wide - side) * leg;
        area * high + self.rise * (past([0., wide], [0., side]) + past([side, wide], [-leg, 0.]))
    }
}

/// The face on the plane through `at` square to `n`.
fn on(body: &Brep, n: Vec3, at: Vec3, pocket: bool) -> FaceId {
    let out = if pocket { -n } else { n };
    let mut faces = body.faces().filter(|f| {
        f.outward_flat().is_some_and(|(p, m)| {
            (m - out).length() < 1e-9 && (p.to_vec() - at).dot(n).abs() < 1e-7
        })
    });
    let face = faces.next().unwrap().id();
    assert!(faces.next().is_none());
    face
}

fn made(body: &Brep, face: FaceId, by: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let made = run(proofs, |cx| {
        offset_faces(body, &[(face, Length::from_mm(by))], Join::Extend, cx)
    });
    made.map(|made| made.body)
}

fn moved(body: &Brep, face: FaceId, by: f64, proofs: Proofs) -> f64 {
    size(&made(body, face, by, proofs).unwrap_or_else(|e| panic!("by {by}: {e:?}")))
}

fn size(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_ceiling_goes_in_past_a_corner_a_hair_from_its_fold() {
    let block = 100.0 * 100.0 * 210.0;
    for ell in [ISSUE, OWN] {
        for off in [
            1.000001e-5,
            1.5e-5,
            2e-5,
            3e-5,
            1e-4,
            -1.000001e-5,
            -2e-5,
            -3e-5,
            -1e-4,
        ] {
            let fold = ell.side + off * f64::sqrt(2.0);
            let steep = f64::sqrt(1.0 + 2.0 * ell.rise * ell.rise);
            let rising = Vec3::new(-ell.rise, -ell.rise, 1.0) / steep;
            let at = Vec3::new(fold, 0.0, ell.high);
            for pocket in [true, false] {
                let body = ell.body(fold, pocket);
                let of = |ell: f64| if pocket { block - ell } else { ell };
                for by in [1.5, 3.0] {
                    let into = if pocket { by } else { -by };
                    let mut moves =
                        vec![(rising, ell.volume(ell.high, fold + by * steep / ell.rise))];
                    // Short of the corner the level part is two faces.
                    if off > 0.0 {
                        moves.push((Vec3::Z, ell.volume(ell.high - by, fold - by / ell.rise)));
                    }
                    for (n, want) in moves {
                        let face = on(&body, n, at, pocket);
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let got = moved(&body, face, into, proofs);
                            assert!(
                                (got - of(want)).abs() < 1e-3,
                                "side {}, fold {off} off, pocket {pocket}, {n:?} by {by}, {proofs:?}: {got} for {}",
                                ell.side,
                                of(want)
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The volumes of the issue.
#[test]
fn the_volumes_by_hand_are_the_issue_s() {
    let fold = 20.0 + 2e-5 * f64::sqrt(2.0);
    let down = 2_100_000.0 - ISSUE.volume(58.5, fold - 3.0);
    assert!((down - 2_023_181.179_550).abs() < 1e-5, "{down}");
    let down = 2_100_000.0 - ISSUE.volume(57.0, fold - 6.0);
    assert!((down - 2_023_542.680_865).abs() < 1e-5, "{down}");
}

impl Ell {
    /// The corners of the body by hand, the ceiling at `high` up to x + y = `fold`.
    fn corners(&self, high: f64, fold: f64, pocket: bool) -> Vec<Vec3> {
        let plan = self.plan();
        let mut all = Vec::new();
        for (i, &[x, y]) in plan.iter().enumerate() {
            let [u, v] = plan[(i + 1) % plan.len()];
            let top = |x: f64, y: f64| high + self.rise * (x + y - fold).max(0.0);
            all.extend([Vec3::new(x, y, 0.0), Vec3::new(x, y, top(x, y))]);
            let along = (fold - x - y) / (u + v - x - y);
            if along > 0.0 && along < 1.0 {
                all.push(Vec3::new(x + along * (u - x), y + along * (v - y), high));
            }
        }
        if pocket {
            for z in [-30.0, 180.0] {
                all.extend(BLOCK.map(|[x, y]| Vec3::new(x, y, z)));
            }
        }
        all
    }

    /// How far the corner of `made` that is farthest off its place by hand is off it, or a corner by hand off the
    /// nearest one of `made`. The volume does not tell: a corner thirty resolutions outside a wall takes 1e-11 of
    /// it. Nor does the distance to a face: a corner may lie on the right edge at a wrong height.
    fn farthest(&self, made: &Brep, high: f64, fold: f64, pocket: bool) -> f64 {
        let hand = self.corners(high, fold, pocket);
        let got: Vec<Vec3> = made.vertices().map(|v| v.point().to_vec()).collect();
        let off = |of: &[Vec3], to: &[Vec3]| {
            let near = |p: &Vec3| {
                to.iter()
                    .map(|q| (*p - *q).length())
                    .fold(f64::MAX, f64::min)
            };
            of.iter().map(near).fold(0.0, f64::max)
        };
        off(&got, &hand).max(off(&hand, &got))
    }

    /// What comes of the level part of the ceiling, `fold` past the corner, lowered by `by` (raised where it is less
    /// than 0): its volume off by hand, and its farthest corner.
    fn lowered(&self, fold: f64, by: f64, pocket: bool, proofs: Proofs) -> Option<[f64; 2]> {
        let body = self.body(fold, pocket);
        let at = Vec3::new(0.0, 0.0, self.high);
        let into = if pocket { by } else { -by };
        let made = match made(&body, on(&body, Vec3::Z, at, pocket), into, proofs) {
            Ok(made) => made,
            Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => {
                return None;
            }
            Err(e) => panic!("{e:?}"),
        };
        let (high, fold) = (self.high - by, fold - by / self.rise);
        let ell = self.volume(high, fold);
        let want = if pocket { 2_100_000.0 - ell } else { ell };
        Some([size(&made) - want, self.farthest(&made, high, fold, pocket)])
    }
}

/// The level part goes in by 16 resolutions and by a little more. The sloping part ends it, and it does not run on
/// past the walls: it did by 30 resolutions, with the right volume and a clean check.
#[test]
fn a_ceiling_goes_in_by_a_few_resolutions_and_stays_between_its_walls() {
    for rise in [0.2, 0.5, 0.93] {
        for (ell, off) in [(ISSUE, 1.6e-5), (OWN, 1.6e-5), (ISSUE, 3e-5), (OWN, 3e-5)] {
            let ell = Ell { rise, ..ell };
            for by in [1.2e-4, 1.6e-4, 1.61e-4, 5e-4] {
                for pocket in [true, false] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let it =
                            format!("rise {rise}, fold {off} by {by}, pocket {pocket}, {proofs:?}");
                        // Where the two cannot be told apart safely it is refused.
                        let Some([volume, corner]) =
                            ell.lowered(ell.side + off, by, pocket, proofs)
                        else {
                            assert!(rise > 0.9 || off > 2e-5, "{it} is refused");
                            continue;
                        };
                        assert!(volume.abs() < 1e-3, "{it}: volume off by {volume}");
                        assert!(corner <= 1.001e-5, "{it}: a corner off by {corner}");
                    }
                }
            }
        }
    }
}

/// By two to eight resolutions: right, or refused by name.
#[test]
fn a_ceiling_that_runs_on_past_a_wall_is_refused() {
    let mut refused = 0;
    for rise in [0.2, 0.5] {
        for by in [2e-5, 4e-5, 8e-5] {
            for pocket in [true, false] {
                let ell = Ell { rise, ..ISSUE };
                match ell.lowered(ell.side + 1.6e-5, by, pocket, Proofs::Prove) {
                    Some([_, corner]) => {
                        assert!(corner <= 1.001e-5, "rise {rise} by {by}: {corner}");
                    }
                    None => refused += 1,
                }
            }
        }
    }
    assert!(refused > 0);
}

/// The fold passes the L's far corner (`wide`, -20) within a resolution, before it or past it: the body has one corner
/// there for the two, off its planes, and of the turned edges the one at (0, 20) is left. The lowered part ran on past
/// the wall x = 0 there, by 3 mm for a move by 1.5, with a clean check. By 0.00016 the volume was right all the same.
#[test]
fn a_ceiling_goes_in_whatever_the_far_corner_is_off_the_fold() {
    for tail in [1.6e-5, 2e-5, 2.5e-5, 3.2e-5] {
        let ell = Ell {
            wide: ISSUE.wide + tail,
            ..ISSUE
        };
        for by in [1.6e-4, 1.5] {
            for pocket in [true, false] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let it = format!("wide by {tail}, by {by}, pocket {pocket}, {proofs:?}");
                    let Some([volume, corner]) = ell.lowered(ell.side + 1.6e-5, by, pocket, proofs)
                    else {
                        // The pocket's one corner is more than a resolution from one that the planes have.
                        assert!(tail == 2.5e-5 && pocket, "{it} is refused");
                        continue;
                    };
                    assert!(volume.abs() < 1e-3, "{it}: volume off by {volume}");
                    assert!(corner <= 1.001e-5, "{it}: a corner off by {corner}");
                }
            }
        }
    }
}

/// The ceiling falls from a fold just short of the inside corner on, and the falling part goes up: it leaves that
/// corner whole, and the level part comes over it from both sides.
#[test]
fn a_falling_ceiling_goes_up_off_an_inside_corner() {
    for tail in [0.0, 1.6e-5, -1.6e-5] {
        let ell = Ell {
            rise: -0.5,
            wide: ISSUE.wide + tail,
            ..ISSUE
        };
        let steep = f64::sqrt(1.0 + 2.0 * ell.rise * ell.rise);
        let n = Vec3::new(-ell.rise, -ell.rise, 1.0) / steep;
        for off in [-2e-5, -3e-5] {
            let fold = ell.side + off;
            for pocket in [true, false] {
                let body = ell.body(fold, pocket);
                let face = on(&body, n, Vec3::new(fold, 0.0, ell.high), pocket);
                for by in [1e-3, 1e-2, 1.5] {
                    let out = if pocket { -by } else { by };
                    let to = fold - by * steep / ell.rise;
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let it = format!("{tail}, {off}, by {by}, pocket {pocket}, {proofs:?}");
                        let made = made(&body, face, out, proofs)
                            .unwrap_or_else(|e| panic!("{it}: {e:?}"));
                        let of = ell.volume(ell.high, to);
                        let want = if pocket { 2_100_000.0 - of } else { of };
                        let volume = size(&made) - want;
                        assert!(volume.abs() < 1e-3, "{it}: volume off by {volume}");
                        let corner = ell.farthest(&made, ell.high, to, pocket);
                        assert!(corner <= 1.001e-5, "{it}: a corner off by {corner}");
                    }
                }
            }
        }
    }
}

/// Where the ceiling falls from the fold on, the level part that goes up leaves nothing to be cut off.
#[test]
fn a_ceiling_goes_up_beside_one_that_falls() {
    for ell in [ISSUE, OWN] {
        let ell = Ell { rise: -0.5, ..ell };
        for by in [4e-5, 1.6e-4, 1.61e-4, 1e-3, 1.5] {
            for pocket in [true, false] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let [volume, corner] = (ell.lowered(ell.side + 1.6e-5, -by, pocket, proofs))
                        .unwrap_or_else(|| panic!("by {by}, pocket {pocket} is refused"));
                    assert!(volume.abs() < 1e-3, "by {by}: volume off by {volume}");
                    assert!(corner <= 1.001e-5, "by {by}: a corner off by {corner}");
                }
            }
        }
    }
}
