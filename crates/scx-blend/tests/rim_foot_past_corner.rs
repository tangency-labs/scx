// Written for solidcorex. Apache-2.0.
//! A blend of a hole's or a boss's rim that leaves the body through a side beside a rounded edge,
//! wide enough that its foot is over the round there (#2724): the foot changes to the flat top at
//! the round's edge, inside the body and off it, where that edge is run on past the side.
//!
//! The block `[0, 60] x [0, 50] x [0, 30]` with its top edge at `x = 0` rounded `big`, the hole or
//! boss `r` about `(big + a, h)`, `|h| < r`: the rim is open and ends on the side `y = 0`. The
//! round's edge is the line `x = big` of the top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The block's height.
pub(crate) const TOP: f64 = 30.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Of {
    Hole,
    Boss,
}

/// A rim: the corner's round, and the hole's or boss's radius and place.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rim {
    pub(crate) of: Of,
    pub(crate) big: f64,
    pub(crate) r: f64,
    pub(crate) a: f64,
    pub(crate) h: f64,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o`, its z up and its x turned `turn` degrees from the body's.
fn up(o: [f64; 3], turn: f64) -> Frame {
    let (sin, cos) = fmath::sin_cos(turn.to_radians());
    let [x, y, z] = o;
    let axis = Vec3::new(0.0, 0.0, 1.0);
    Frame::new(Point3::new(x, y, z), axis, Vec3::new(cos, sin, 0.0)).unwrap()
}

fn bx(o: [f64; 3], sizes: [f64; 3]) -> Brep {
    let doc = Document::default();
    block(&up(o, 0.0), sizes.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edges every sample of which `on` holds for.
pub(crate) fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4)
                .all(|k| on(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

pub(crate) fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (f64, Section),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let size = match section {
        Section::Chord => Size::Chamfer(Chamfer::Equal(mm(size))),
        _ => Size::Radius(mm(size)),
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let out = blend(body, &asks, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
    Ok(out)
}

/// The body with `rim`, the seam of its hole or boss turned `seam` degrees from `+x`, and the rim's
/// edges: two where the seam is within the body.
pub(crate) fn part(rim: Rim, seam: f64) -> (Brep, Vec<EdgeId>) {
    let Rim { of, big, r, a, h } = rim;
    let raw = bx([0.0; 3], [60.0, 50.0, TOP]);
    let corner = edges(&raw, |q| q.x.abs() < 1e-9 && (q.z - TOP).abs() < 1e-9);
    let rounded = blended(&raw, corner, (big, Section::Circle), Proofs::Prove).unwrap();
    let round = |z: f64, height: f64| {
        let doc = Document::default();
        let at = up([big + a, h, z], seam);
        cylinder(&at, mm(r), mm(height), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let body = match of {
        Of::Hole => joined(&rounded, &round(-1.0, TOP + 2.0), BooleanOp::Subtract),
        Of::Boss => {
            let whole = joined(&rounded, &round(TOP - 5.0, 15.0), BooleanOp::Union);
            let past = bx([-20.0, -40.0, -10.0], [100.0, 40.0, 60.0]);
            joined(&whole, &past, BooleanOp::Subtract)
        }
    };
    let ring = edges(&body, |q| {
        (fmath::hypot(q.x - big - a, q.y - h) - r).abs() < 1e-7 && (q.z - TOP).abs() < 1e-9
    });
    (body, ring)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What `made` has less than `body` at a hole's rim, or more at a boss's.
pub(crate) fn moved(of: Of, body: &Brep, made: &Brep) -> f64 {
    match of {
        Of::Hole => vol(body) - vol(made),
        Of::Boss => vol(made) - vol(body),
    }
}

pub(crate) const SECTIONS: [Section; 2] = [Section::Chord, Section::Circle];

/// What the blend takes off a hole's rim, or fills in at a boss's, integrated without a kernel.
/// The chamfer in the planes through the axis: its foot `size` along the flat and on along the
/// round (ruling D59), and `size` along the wall. The round over the angle about the axis: its ball,
/// `size` from the wall, touches the flat, or the corner's round where its centre is over that. Each
/// section is cut at `y = 0`, and the angle is parted where the foot changes, where a section
/// meets that side with its foot or its wall, and where it only touches it.
///
/// The rim's own last section is short of the change over the first of the two shapes, the change
/// itself off the body over the others. A foot that stayed on one support was off by 0.0004 to 0.08.
#[test]
fn a_rims_foot_changes_at_the_rounds_edge() {
    type Case = (f64, (f64, f64, f64), f64, [f64; 4]);
    let near = (2.0, 3.0, -1.5);
    let past = (2.5, 3.5, 2.4);
    let far = (2.5, 4.5, 2.4);
    // by corner, shape and size: the hole's chamfer and round, the boss's chamfer and round
    let cases: [Case; 9] = [
        (
            10.0,
            near,
            2.3,
            [14.538_593, 5.313_677, 14.509_965, 5.266_733],
        ),
        (
            10.0,
            past,
            2.3,
            [41.942_992, 17.820_811, 41.556_391, 16.861_086],
        ),
        (
            10.0,
            far,
            2.6,
            [54.328_877, 22.358_412, 54.242_074, 22.175_845],
        ),
        (
            15.0,
            near,
            2.3,
            [14.534_109, 5.302_169, 14.515_019, 5.271_887],
        ),
        (
            15.0,
            past,
            2.3,
            [41.884_802, 17.573_424, 41.626_940, 16.960_566],
        ),
        (
            15.0,
            far,
            2.6,
            [54.314_896, 22.310_880, 54.257_021, 22.194_490],
        ),
        (
            20.0,
            near,
            2.3,
            [14.531_823, 5.297_193, 14.517_505, 5.274_736],
        ),
        (
            20.0,
            past,
            2.3,
            [41.854_749, 17.469_114, 41.661_320, 17.016_122],
        ),
        (
            20.0,
            far,
            2.6,
            [54.307_832, 22.290_916, 54.264_423, 22.204_938],
        ),
    ];
    for (big, (r, a, h), size, [hole, hole_round, boss, boss_round]) in cases {
        for (of, truths) in [
            (Of::Hole, [hole, hole_round]),
            (Of::Boss, [boss, boss_round]),
        ] {
            let rim = Rim { of, big, r, a, h };
            let (body, ring) = part(rim, 90.0);
            for (section, truth) in SECTIONS.into_iter().zip(truths) {
                let out = blended(&body, ring.clone(), (size, section), Proofs::Prove)
                    .unwrap_or_else(|e| panic!("{rim:?} {section:?} {size}: {e:?}"));
                let got = moved(of, &body, &out);
                assert!(
                    (got - truth).abs() < 3e-5,
                    "{rim:?} {section:?} {size}: {got}, not {truth}"
                );
            }
        }
    }
}

/// Sizes just under, on and past the one at which the change of the foot comes to the side, the
/// volumes integrated as above. At the first shape the foot leaves the body before the change up to
/// `sqrt(11.25) - 2`, and past it after the change; a little past it, as at the second shape, the
/// flat and the round are not told apart yet between the two. At the third the change itself leaves
/// the body, at `sqrt(18.01) - 2.5`. A thousandth past that the round's two corners on the side are
/// so close along a tangent that their order is not told: right, or refused by name.
#[test]
fn a_rims_blend_where_its_foot_change_comes_to_the_side() {
    // by shape and size: the hole's chamfer and round, the boss's chamfer and round, and whether
    // it may be refused
    type Case = ((f64, f64, f64), f64, [f64; 4], bool);
    let near = (2.0, 3.0, -1.5);
    let close = (2.5, 4.5, -1.5);
    let past = (2.5, 3.5, 2.4);
    let on = [11.25_f64.sqrt() - 2.0, 18.01_f64.sqrt() - 2.5];
    let same = |chamfer, round| [chamfer, round, chamfer, round];
    let cases: [Case; 8] = [
        (near, on[0] - 0.05, same(3.740_160, 1.427_922), false),
        (near, on[0], same(4.083_384, 1.554_375), false),
        (near, on[0] + 0.05, same(4.445_174, 1.687_235), false),
        (
            near,
            2.0,
            [10.331_833, 3.809_694, 10.326_679, 3.802_243],
            false,
        ),
        (close, 2.3, same(18.867_812, 7.171_836), false),
        (
            past,
            on[1],
            [23.291_763, 9.765_742, 23.237_606, 9.646_549],
            false,
        ),
        (
            past,
            on[1] + 1e-3,
            [23.319_843, 9.777_472, 23.265_486, 9.657_819],
            true,
        ),
        (
            past,
            on[1] + 0.05,
            [24.718_743, 10.361_985, 24.653_942, 10.218_316],
            false,
        ),
    ];
    let big = 15.0;
    for ((r, a, h), size, [hole, hole_round, boss, boss_round], hair) in cases {
        for (of, truths) in [
            (Of::Hole, [hole, hole_round]),
            (Of::Boss, [boss, boss_round]),
        ] {
            let rim = Rim { of, big, r, a, h };
            let (body, ring) = part(rim, 90.0);
            for (section, truth) in SECTIONS.into_iter().zip(truths) {
                match blended(&body, ring.clone(), (size, section), Proofs::Prove) {
                    Err(InsertError::Unrolled {
                        why: RollWhy::PartedEnd { .. },
                        ..
                    }) if hair => {}
                    Err(e) => panic!("{rim:?} {section:?} {size}: {e:?}"),
                    Ok(out) => {
                        let got = moved(of, &body, &out);
                        assert!(
                            (got - truth).abs() < 3e-5,
                            "{rim:?} {section:?} {size}: {got}, not {truth}"
                        );
                    }
                }
            }
        }
    }
}

/// A rim so long that the last piece, from the change to the side, holds no section of the march but
/// the one past the side: the change's own section tells the flat and the round apart there. The
/// change's section is past the side from `10.21 * 10.88 / sqrt(10.21^2 - 4.14^2) - 10.21`, 1.692.
#[test]
fn a_large_rims_foot_changes_in_a_short_last_piece() {
    let (big, r, a, h) = (10.0, 10.21, 10.88, 4.14);
    for (size, [hole, hole_round, boss, boss_round]) in [
        (1.45, [44.318_136, 18.961_944, 44.186_707, 18.636_353]),
        (1.46, [44.943_962, 19.232_541, 44.807_705, 18.894_317]),
        (1.5, [47.492_978, 20.335_861, 47.336_211, 19.943_661]),
        (1.6, [54.186_753, 23.242_362, 53.969_879, 22.689_277]),
        (1.7, [61.342_311, 26.364_467, 61.051_703, 25.609_185]),
    ] {
        for (of, truths) in [
            (Of::Hole, [hole, hole_round]),
            (Of::Boss, [boss, boss_round]),
        ] {
            let rim = Rim { of, big, r, a, h };
            for seam in [90.0, 195.0] {
                let (body, ring) = part(rim, seam);
                for (section, truth) in SECTIONS.into_iter().zip(truths) {
                    let out = blended(&body, ring.clone(), (size, section), Proofs::Prove)
                        .unwrap_or_else(|e| panic!("{rim:?} {section:?} {size}: {e:?}"));
                    let got = moved(of, &body, &out);
                    assert!(
                        (got - truth).abs() < 3e-5,
                        "{rim:?} {section:?} {size}, seam at {seam}: {got}, not {truth}"
                    );
                }
            }
        }
    }
}

/// The round's cut on the side starts at a tangent to the side's edge along the block's round and may
/// meet that edge again a hair past the corner, 1.05e-5 at these sizes. The sheet is sewn in whether it
/// does or not.
#[test]
fn a_rims_cut_on_the_side_keeps_its_own_corner() {
    let (of, big, r, a, h) = (Of::Hole, 8.0, 6.74, 7.07, -3.72);
    let rim = Rim { of, big, r, a, h };
    for seam in [60.0, 195.0] {
        let (body, ring) = part(rim, seam);
        for (size, truth) in [
            (1.2719, 4.938_183),
            (1.424, 6.238_138),
            (1.6355, 8.318_443),
            (1.647_25, 8.443_527),
        ] {
            let section = Section::Circle;
            let out = blended(&body, ring.clone(), (size, section), Proofs::Prove)
                .unwrap_or_else(|e| panic!("{size}, seam at {seam}: {e:?}"));
            let got = moved(of, &body, &out);
            assert!(
                (got - truth).abs() < 3e-6,
                "{size}, seam at {seam}: {got}, not {truth}"
            );
        }
    }
}

/// The hole's or boss's seam within the rim near either end of it, in its middle, and off the body.
#[test]
fn a_rims_foot_changes_wherever_the_seam_is() {
    for (of, r, a, h, size, truths) in [
        (Of::Hole, 2.0, 3.0, -1.5, 2.3, [14.538_593, 5.313_677]),
        (Of::Hole, 2.5, 3.5, 2.4, 2.3, [41.942_992, 17.820_811]),
        (Of::Boss, 2.5, 3.5, 2.4, 2.3, [41.556_391, 16.861_086]),
    ] {
        let big = 10.0;
        let rim = Rim { of, big, r, a, h };
        for seam in [55.0, 130.0, 180.0, 270.0] {
            let (body, ring) = part(rim, seam);
            for (section, truth) in SECTIONS.into_iter().zip(truths) {
                let out = blended(&body, ring.clone(), (size, section), Proofs::Prove)
                    .unwrap_or_else(|e| panic!("{rim:?} {section:?}, seam at {seam}: {e:?}"));
                let got = moved(of, &body, &out);
                assert!(
                    (got - truth).abs() < 3e-5,
                    "{rim:?} {section:?}, seam at {seam}: {got}, not {truth}"
                );
            }
        }
    }
}

/// The rim asked with the far top edge, 50 long, in one blend: each takes what it takes alone.
#[test]
fn a_rims_foot_changes_with_another_edge_asked() {
    let rim = Rim {
        of: Of::Hole,
        big: 10.0,
        r: 2.0,
        a: 3.0,
        h: -1.5,
    };
    let (body, mut asked) = part(rim, 90.0);
    let far = edges(&body, |q| {
        (q.x - 60.0).abs() < 1e-9 && (q.z - TOP).abs() < 1e-9
    });
    assert_eq!(far.len(), 1);
    asked.extend(far);
    let size = 2.3;
    let corner = 1.0 - core::f64::consts::FRAC_PI_4;
    for (section, alone, along) in [
        (Section::Chord, 14.538_593, 0.5),
        (Section::Circle, 5.313_677, corner),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let out = blended(&body, asked.clone(), (size, section), proofs)
                .unwrap_or_else(|e| panic!("{section:?} {proofs:?}: {e:?}"));
            let got = moved(rim.of, &body, &out);
            let truth = alone + 50.0 * along * size * size;
            assert!(
                (got - truth).abs() < 3e-4,
                "{section:?} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}
