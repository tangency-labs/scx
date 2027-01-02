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
use scx_brep::op::{Cx, Event, NoTrace, PlainCx, Scratch, Settings, Trace, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Ellipse};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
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
    under(
        body,
        edges,
        (size, section),
        &Settings::new().with_proofs(proofs),
    )
}

/// [`blended`] under `settings`.
pub(crate) fn under(
    body: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (f64, Section),
    settings: &Settings,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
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
    let big = rim.big;
    let raw = bx([0.0; 3], [60.0, 50.0, TOP]);
    let corner = edges(&raw, |q| q.x.abs() < 1e-9 && (q.z - TOP).abs() < 1e-9);
    let rounded = blended(&raw, corner, (big, Section::Circle), Proofs::Prove).unwrap();
    let body = bored(&rounded, rim, seam);
    let ring = ring(&body, rim);
    (body, ring)
}

/// The edges of `rim` on the top of `body`.
pub(crate) fn ring(body: &Brep, rim: Rim) -> Vec<EdgeId> {
    let Rim { big, r, a, h, .. } = rim;
    edges(body, |q| {
        (fmath::hypot(q.x - big - a, q.y - h) - r).abs() < 1e-6 && (q.z - TOP).abs() < 1e-7
    })
}

/// `rounded` with the hole or boss of `rim`.
pub(crate) fn bored(rounded: &Brep, rim: Rim, seam: f64) -> Brep {
    let Rim { of, big, r, a, h } = rim;
    let round = |z: f64, height: f64| {
        let doc = Document::default();
        let at = up([big + a, h, z], seam);
        cylinder(&at, mm(r), mm(height), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    match of {
        Of::Hole => joined(rounded, &round(-1.0, TOP + 2.0), BooleanOp::Subtract),
        Of::Boss => {
            let whole = joined(rounded, &round(TOP - 5.0, 15.0), BooleanOp::Union);
            let past = bx([-20.0, -40.0, -10.0], [100.0, 40.0, 60.0]);
            joined(&whole, &past, BooleanOp::Subtract)
        }
    }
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

/// Blends whose change is so close to the side that the route of one support refuses them and only the sheet
/// of both builds them, volumes integrated as above.
#[test]
fn a_rims_blend_that_only_the_sheet_builds_close_to_the_side() {
    for ((big, r, a, h), seam, size, truth) in [
        ((10.0, 6.2, 7.7, -1.24), 90.0, 1.609_205, 10.065_202),
        ((10.0, 2.5, 4.0, -1.75), 270.0, 1.876_062, 4.079_681),
        ((4.5, 2.5, 2.9, -1.75), 270.0, 0.897_108, 0.806_549),
        ((3.0, 6.2, 7.7, -4.34), 146.2, 2.648_869, 17.920_739),
    ] {
        let rim = Rim {
            of: Of::Boss,
            big,
            r,
            a,
            h,
        };
        let (body, ring) = part(rim, seam);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = blended(&body, ring.clone(), (size, Section::Circle), proofs);
            let what = format!("{rim:?} {size} {proofs:?}");
            right_or_parted(made, (rim.of, &body, truth), false, &what);
        }
    }
}

/// A grant that ends while the corners of such a blend are looked at is a spent budget, not a crossing:
/// about what the whole blend told, and a unit less, it is built or out of budget. So is a round cut with a split of
/// its supports, whose trim is on the blend's budget.
#[test]
fn a_rims_blend_on_what_it_told_is_built_or_out_of_budget() {
    for (of, (big, r, a, h), seam, size, truth) in [
        (
            Of::Boss,
            (4.5, 2.5, 2.9, -1.75),
            270.0,
            0.897_108,
            0.806_549,
        ),
        (Of::Hole, (3.0, 2.5, 4.0, -1.75), 90.0, 2.4, 7.218_775),
    ] {
        let rim = Rim { of, big, r, a, h };
        let (body, ring) = part(rim, seam);
        let asks = [BlendAsk {
            edges: ring,
            size: Size::Radius(mm(size)),
            section: Section::Circle,
        }];
        let on = |limit: Option<u64>| {
            let mut settings = Settings::new().with_proofs(Proofs::Prove);
            if let Some(limit) = limit {
                settings = settings.with_budget(limit);
            }
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend(&body, &asks, &mut cx)
        };
        let whole = on(None).unwrap_or_else(|e| panic!("{rim:?}: {e:?}"));
        let told = whole.done.report.work;
        let right = |b: &Brep| (moved(rim.of, &body, b) - truth).abs() < 3e-5;
        assert!(right(&whole.done.body));
        // the looks at the new body take a share of what is left, so the least that is enough is above it
        let near = (48..=54).map(|k| told * k / 50);
        for limit in near.chain([told - 1, told / 2]) {
            match on(Some(limit)) {
                Ok(b) => assert!(right(&b.done.body), "{rim:?} on {limit}"),
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{rim:?} on {limit}: {e:?}"),
            }
        }
        assert!(
            on(Some(told * 5 / 4)).is_ok(),
            "{rim:?} on {told} and a quarter"
        );
    }
}

/// Rounds past the size from which the piece on the corner's round has sections over 113 degrees wide before
/// the side, so that its net writes them in two halves and the piece on the flat in one arc. Both
/// pieces share the section at the change. The widest is the last size tried on this part that builds; those
/// tried above it, up to the size whose ball is stuck at the side (`45.8125 / 19`), are refused (#4170).
#[test]
fn a_rims_round_that_widens_past_its_foots_change_is_sewn() {
    let rim = Rim {
        of: Of::Hole,
        big: 3.0,
        r: 2.5,
        a: 4.0,
        h: -1.75,
    };
    for seam in [35.13, 90.0] {
        let (body, ring) = part(rim, seam);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (size, truth) in [
                (2.1, 5.269_973),
                (2.15, 5.562_581),
                (2.2, 5.866_287),
                (2.3, 6.511_293),
                (2.4, 7.218_775),
                (2.405, 7.256_244),
            ] {
                let made = blended(&body, ring.clone(), (size, Section::Circle), proofs);
                let what = format!("{size}, seam at {seam}, {proofs:?}");
                right_or_parted(made, (rim.of, &body, truth), false, &what);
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

/// The block of [`part`] with a corner that is no circle: a cubic across it, its middle poles 0.8 of
/// `big` along the flats, extruded as a spline.
pub(crate) fn spline_corner(big: f64) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    // the profile's (height, x)
    let p = Point2::new;
    let k = 0.8 * big;
    let round = Segment::cubic(
        p(TOP - big, 0.0),
        p(TOP - big + k, 0.0),
        p(TOP, big - k),
        p(TOP, big),
    );
    let sides = vec![
        Segment::line(p(0.0, 0.0), p(TOP - big, 0.0)),
        round,
        Segment::line(p(TOP, big), p(TOP, 60.0)),
        Segment::line(p(TOP, 60.0), p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(50.0));
    let (o, y, z) = (
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let at = Frame::new(o, y, z).unwrap();
    scx_make::extrude(&region, &at, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Which faces of a part are written as splines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Splines {
    /// The side the rim ends on.
    Side,
    /// The flat top.
    Top,
    /// The corner's round.
    Round,
    /// The hole's or boss's wall.
    Wall,
    All,
}

/// `body` with those of its faces as splines, the same places to the last digit but for rounding.
pub(crate) fn as_splines(body: &Brep, which: Splines) -> Brep {
    let picked = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(p) => {
            let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
            match which {
                Splines::Side => z.y.abs() > 0.9 && o.y.abs() < 1.0,
                Splines::Top => z.z.abs() > 0.9 && (o.z - TOP).abs() < 1.0,
                _ => false,
            }
        }
        Surface::Cylinder(c) => {
            let upright = c.frame().z().as_vec().z.abs() > 0.5;
            which
                == if upright {
                    Splines::Wall
                } else {
                    Splines::Round
                }
        }
        _ => false,
    };
    let faces: Vec<FaceId> = if which == Splines::All {
        Vec::new()
    } else {
        body.faces()
            .filter(picked)
            .map(scx_brep::Face::id)
            .collect()
    };
    if which == Splines::All {
        return scx_bodyq::nurbs_twin(body, &faces).unwrap().body;
    }
    assert!(!faces.is_empty(), "{which:?}");
    scx_bodyq::nurbs_twin_of(body, &faces).unwrap().body
}

/// Whether `made` is the refusal that names the end face.
fn parted(made: &Result<Brep, InsertError>) -> bool {
    matches!(
        made,
        Err(InsertError::Unrolled {
            why: RollWhy::PartedEnd { .. },
            ..
        })
    )
}

/// What a blend of `rim` made is held to: the integral's volume, or the refusal that names the end face
/// where it `may` be one. Whether it was built.
fn right_or_parted(
    made: Result<Brep, InsertError>,
    (of, body, truth): (Of, &Brep, f64),
    may: bool,
    what: &str,
) -> bool {
    if may && parted(&made) {
        return false;
    }
    let out = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = moved(of, body, &out);
    assert!((got - truth).abs() < 3e-5, "{what}: {got}, not {truth}");
    true
}

/// The rim of [`a_rims_foot_changes_at_the_rounds_edge`] whose change is off the body, some of its faces
/// written as splines, which end with their face. It builds the same body. Only the chamfer with the wall
/// a spline may be refused by name at this size, where it was wrong by up to 0.08 without a message.
#[test]
fn a_rims_foot_changes_beside_splines() {
    beside_splines(false);
}

/// [`a_rims_foot_changes_beside_splines`] with no spline read as the plane or cylinder it is.
#[test]
fn a_rims_foot_changes_beside_splines_with_promotion_off() {
    beside_splines(true);
}

fn beside_splines(off: bool) {
    use Splines::{All, Round, Side, Top, Wall};
    let settings = Settings::new().with_geometry_promotion_disabled(off);
    for (of, truths, copies) in [
        (
            Of::Hole,
            [54.328_877, 22.358_412],
            [Side, Top, Round, Wall, All].as_slice(),
        ),
        (Of::Boss, [54.242_074, 22.175_845], [Side, Wall].as_slice()),
    ] {
        let rim = Rim {
            of,
            big: 10.0,
            r: 2.5,
            a: 4.5,
            h: 2.4,
        };
        let (drawn, _) = part(rim, 90.0);
        for &which in copies {
            let body = as_splines(&drawn, which);
            let ring = ring(&body, rim);
            for (section, truth) in SECTIONS.into_iter().zip(truths) {
                let made = under(&body, ring.clone(), (2.6, section), &settings);
                let may = matches!(which, Wall | All) && section == Section::Chord;
                let what = format!("{of:?} {which:?} {section:?}, promotion off {off}");
                right_or_parted(made, (of, &body, truth), may, &what);
            }
        }
    }
}

/// Chamfers with the wall a spline, which is not run on past its face: the drawn part's volume.
#[test]
fn a_rims_foot_changes_beside_a_spline_wall() {
    for (of, sizes) in [
        (Of::Hole, [(1.743_819, 23.304_645), (1.75, 23.478_802)]),
        (Of::Boss, [(1.743_819, 23.223_424), (1.75, 23.395_709)]),
    ] {
        let rim = Rim {
            of,
            big: 10.0,
            r: 2.5,
            a: 3.5,
            h: 2.4,
        };
        let body = as_splines(&part(rim, 90.0).0, Splines::Wall);
        for (size, truth) in sizes {
            let made = blended(
                &body,
                ring(&body, rim),
                (size, Section::Chord),
                Proofs::Prove,
            );
            right_or_parted(made, (of, &body, truth), false, &format!("{of:?} {size}"));
        }
    }
}

/// A corner that is no circle, a true spline: the foot changes to the flat at its edge as at a round's.
#[test]
fn a_rims_foot_changes_beside_a_spline_corner() {
    for (of, truths) in [
        (Of::Hole, [54.295_802, 22.261_700]),
        (Of::Boss, [54.276_804, 22.224_667]),
    ] {
        let rim = Rim {
            of,
            big: 10.0,
            r: 2.5,
            a: 4.5,
            h: 2.4,
        };
        let body = bored(&spline_corner(rim.big), rim, 90.0);
        let ring = ring(&body, rim);
        for (section, truth) in SECTIONS.into_iter().zip(truths) {
            let made = blended(&body, ring.clone(), (2.6, section), Proofs::Prove);
            let what = format!("{of:?} {section:?}");
            right_or_parted(made, (of, &body, truth), false, &what);
        }
    }
}

/// The part of `rim` whose side is a cylinder of 40 hollowed out of it, touching `y = 0` at the rim's axis.
fn hollowed(rim: Rim) -> Brep {
    let raw = bx([0.0, -10.0, 0.0], [60.0, 60.0, TOP]);
    let corner = edges(&raw, |q| q.x.abs() < 1e-9 && (q.z - TOP).abs() < 1e-9);
    let rounded = blended(&raw, corner, (rim.big, Section::Circle), Proofs::Prove).unwrap();
    let doc = Document::default();
    let tool = |at: Frame, r: f64, height: f64| {
        cylinder(&at, mm(r), mm(height), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (x, z) = (
        rim.big + rim.a,
        if rim.of == Of::Hole { -1.0 } else { TOP - 5.0 },
    );
    let (op, height) = match rim.of {
        Of::Hole => (BooleanOp::Subtract, TOP + 2.0),
        Of::Boss => (BooleanOp::Union, 15.0),
    };
    let whole = joined(&rounded, &tool(up([x, rim.h, z], 90.0), rim.r, height), op);
    let side = tool(up([x, -40.0, -20.0], 90.0), 40.0, 80.0);
    joined(&whole, &side, BooleanOp::Subtract)
}

/// A side that is no plane, a cylinder of 40 hollowed out of it, touching `y = 0` at the rim's axis: no
/// sheet is cut by it. The chamfer that ran on over the round there, 0.0027 off, is refused by name.
#[test]
fn a_rims_foot_change_cut_by_a_curved_side_is_refused() {
    for (of, truth) in [(Of::Hole, 86.562_570), (Of::Boss, 86.012_440)] {
        let rim = Rim {
            of,
            big: 10.0,
            r: 2.5,
            a: 4.5,
            h: 2.4,
        };
        let body = hollowed(rim);
        let ring = ring(&body, rim);
        let made = blended(&body, ring, (3.2, Section::Chord), Proofs::Prove);
        right_or_parted(made, (of, &body, truth), true, &format!("{of:?}"));
    }
}

/// A round whose march doesn't come past the side, as no ball fits farther on: a corner of 4.5, a hole
/// of 2.5. It was wrong by 0.62 at two sizes, without a message, between sizes that are refused and
/// sizes that are right.
#[test]
fn a_rims_round_near_the_largest_that_fits_is_right_or_refused() {
    let rim = Rim {
        of: Of::Hole,
        big: 4.5,
        r: 2.5,
        a: 4.0,
        h: -1.75,
    };
    let (body, ring) = part(rim, 35.13);
    for (size, truth, may) in [
        (3.001_12, 12.438_701, true),
        (3.100_12, 13.592_132, true),
        (3.101_12, 13.604_417, true),
        (3.102_12, 13.616_717, false),
        (3.111_12, 13.728_057, false),
    ] {
        let made = blended(&body, ring.clone(), (size, Section::Circle), Proofs::Prove);
        right_or_parted(made, (rim.of, &body, truth), may, &format!("{size}"));
    }
}

/// On any grant the blend is the whole one or ends in the budget, never another body or a refusal that
/// reads as the part's: beside a round, where the sheet is built, and with a spline wall, where the
/// other route is tried and its body held against the sections. A stop that is set ends it at once.
#[test]
fn a_rims_foot_change_on_less_than_it_takes_ends_in_the_budget() {
    let rim = Rim {
        of: Of::Hole,
        big: 10.0,
        r: 2.5,
        a: 4.5,
        h: 2.4,
    };
    let (drawn, _) = part(rim, 90.0);
    let doc = Document::default();
    for which in [None, Some(Splines::Wall)] {
        let body = which.map_or_else(|| drawn.clone(), |w| as_splines(&drawn, w));
        let asks = [BlendAsk {
            edges: ring(&body, rim),
            size: Size::Chamfer(Chamfer::Equal(mm(2.6))),
            section: Section::Chord,
        }];
        let within = |limit: Option<u64>, stopped: bool| {
            let mut settings = Settings::new();
            if let Some(limit) = limit {
                settings = settings.with_budget(limit);
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let made = {
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                blend(&body, &asks, &mut cx).map(|b| vol(&b.done.body).to_bits())
            };
            (made, scratch.charged())
        };
        let (whole, work) = within(None, false);
        assert_eq!(whole.is_ok(), which.is_none(), "{whole:?}");
        // whether `limit` is enough: the whole answer, else the budget's end
        let enough = |limit: u64| match (within(Some(limit), false).0, &whole) {
            (Err(e), _) if e.kind() == ErrorKind::Exhausted => false,
            (Ok(v), Ok(w)) => {
                assert_eq!(v, *w, "{which:?}, on {limit}");
                true
            }
            (Err(e), Err(w)) => {
                assert_eq!(format!("{e:?}"), format!("{w:?}"), "{which:?}, on {limit}");
                true
            }
            (got, _) => panic!("{which:?}, on {limit} of {work}: {got:?}"),
        };
        for limit in [
            1,
            work / 7,
            work / 3,
            work / 2,
            2 * work / 3,
            work - 1,
            work,
        ] {
            enough(limit);
        }
        assert!(enough(64 * work));
        // the least that is enough, to the unit
        if which.is_none() {
            let (mut short, mut full) = (1, 64 * work);
            while full - short > 1 {
                let mid = short + (full - short) / 2;
                if enough(mid) {
                    full = mid;
                } else {
                    short = mid;
                }
            }
            assert!(enough(full) && !enough(full - 1), "{full} of {work}");
        }
        let e = within(None, true).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{which:?}: {e:?}");
    }
}

/// A little past the size at which the change comes to the side the flat and the round are not told apart
/// between the two, in samples: the body is right and says that it owes the bound, in both proof
/// modes, beside a wall written as a spline too. The boss's round there is refused by the route of one
/// support and built as the sheet of both after it, which is owed as a second try. Where the sheet of both is built, nothing is owed for it.
#[test]
fn a_change_its_supports_are_not_told_apart_at_owes_the_bound() {
    let doc = Document::default();
    let (hole, boss) = (Of::Hole, Of::Boss);
    let (chord, circle) = (Section::Chord, Section::Circle);
    for (wall, (of, big, r, a, h), section, size, [owes, again]) in [
        (
            false,
            (hole, 10.0, 6.2, 7.7, -1.24),
            circle,
            1.609_205,
            [true, false],
        ),
        (
            false,
            (boss, 10.0, 6.2, 7.7, -1.24),
            circle,
            1.609_205,
            [true, true],
        ),
        (
            false,
            (hole, 10.0, 2.5, 4.5, 2.4),
            circle,
            2.6,
            [false, false],
        ),
        (
            true,
            (boss, 15.0, 2.0, 3.0, -1.5),
            chord,
            1.75,
            [true, false],
        ),
    ] {
        let rim = Rim { of, big, r, a, h };
        let (drawn, _) = part(rim, 90.0);
        let body = if wall {
            as_splines(&drawn, Splines::Wall)
        } else {
            drawn
        };
        let size = match section {
            Section::Chord => Size::Chamfer(Chamfer::Equal(mm(size))),
            _ => Size::Radius(mm(size)),
        };
        let asks = [BlendAsk {
            edges: ring(&body, rim),
            size,
            section,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend(&body, &asks, &mut cx).unwrap();
            let warnings = &out.done.report.warnings;
            for (owed, owes) in [(Owed::SupportKept, owes), (Owed::ScxRetry, again)] {
                let kind = WarningKind::Sampled { owed };
                let said = warnings.iter().any(|w| w.kind == kind);
                assert_eq!(said, owes, "{rim:?}, {proofs:?}: {owed:?}, {warnings:?}");
            }
        }
    }
}

/// `body` with its circles written as ellipses of two equal axes.
fn as_ellipses(body: &Brep) -> Brep {
    let mut draft = body.edit();
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        {
            let same = Ellipse::new(*c.frame(), c.radius(), c.radius(), c.sense()).unwrap();
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Ellipse(same),
                interval: *interval,
            };
        }
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The rim's circles written as ellipses with two equal axes, which are not read as a rim there: the volumes of
/// the circles' part where the foot changes past the side, for a chamfer and a round,. Beside a
/// corner of 4.5 and of 3, where the change is a hair from the side, the same answer as the circles.
#[test]
fn a_rims_circles_written_as_ellipses_give_the_same_blend() {
    for ((big, r, a, h), size, truths) in [
        ((10.0, 2.5, 4.5, 2.4), 2.6, [54.328_877, 22.358_412]),
        ((15.0, 2.5, 3.5, 2.4), 2.3, [41.884_802, 17.573_424]),
    ] {
        let rim = Rim {
            of: Of::Hole,
            big,
            r,
            a,
            h,
        };
        let body = as_ellipses(&part(rim, 90.0).0);
        for (section, truth) in SECTIONS.into_iter().zip(truths) {
            let made = blended(&body, ring(&body, rim), (size, section), Proofs::Prove);
            let what = format!("{big} {section:?}");
            right_or_parted(made, (rim.of, &body, truth), false, &what);
        }
    }
    // where the circles are refused the ellipses are, and where they build the ellipses build the same
    for ((big, r, a, h), size) in [((4.5, 2.5, 2.9, -0.5), 0.46), ((3.0, 2.5, 2.9, -0.5), 0.46)] {
        let rim = Rim {
            of: Of::Hole,
            big,
            r,
            a,
            h,
        };
        let (body, drawn) = part(rim, 90.0);
        let copy = as_ellipses(&body);
        let of = |body: &Brep, ring: Vec<EdgeId>| {
            let made = blended(body, ring, (size, Section::Circle), Proofs::Prove);
            assert!(made.is_ok() || parted(&made), "{big}: {made:?}");
            made.ok().map(|made| moved(rim.of, body, &made))
        };
        let (circles, ellipses) = (of(&body, drawn), of(&copy, ring(&copy, rim)));
        match (circles, ellipses) {
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-6, "{big}: {a}, {b}"),
            (a, b) => assert_eq!(a, b, "{big}"),
        }
    }
}

/// How far a round of `rim`, a ball of `size`, is from the true one where it goes on over one support past
/// the change of its foot: over the corner's round where `round`, else over the flat. The most over sections
/// up to `reach` radians about the rim's axis past the change, and over the part of each inside the side: `y = 0`,
/// or a cylinder of 40 hollowed out of it that touches it at the rim's axis. No kernel in it.
///
/// In a section the ball touches the wall, so both balls stand on one upright line; their sections
/// differ by the height of the centre alone.
fn off_the_true_round(rim: Rim, size: f64, round: bool, hollow: bool, reach: f64) -> f64 {
    const SECTIONS: u32 = 1200;
    const PLACES: u32 = 1200;
    let Rim { of, big, r, a, h } = rim;
    let sign = if of == Of::Boss { 1.0 } else { -1.0 };
    let (axis, out) = (big + a, r + size);
    let change = fmath::acos(-a / out);
    // the end below the axis of a rim that goes round the far side of it, or the one above
    let from = if h > 0.0 {
        2.0 * core::f64::consts::PI - change
    } else {
        change
    };
    let mut most = 0.0_f64;
    for i in 0..=SECTIONS {
        let (sin, cos) = fmath::sin_cos(from + reach * f64::from(i) / f64::from(SECTIONS));
        let (x, y) = (axis + out * cos, h + out * sin);
        let over = x - big;
        let flat = TOP + sign * size;
        let rolled = big + sign * size;
        let corner = TOP - big + (rolled * rolled - over * over).sqrt();
        let (made, truth) = if round {
            (corner, flat)
        } else {
            (flat, corner)
        };
        // from the ball's centre to the wall, and to the support
        let wall = Vec3::new(-cos, -sin, 0.0);
        let foot = if round {
            Vec3::new(over, 0.0, made - (TOP - big)) * (-sign / rolled)
        } else {
            Vec3::new(0.0, 0.0, -sign)
        };
        let angle = fmath::acos(wall.dot(foot));
        for k in 0..=PLACES {
            let u = angle * f64::from(k) / f64::from(PLACES);
            let on = wall * fmath::sin(angle - u) + foot * fmath::sin(u);
            let p = Point3::new(x, y, made) + on * (size / fmath::sin(angle));
            let inside = if hollow {
                fmath::hypot(p.x - axis, p.y + 40.0) >= 40.0
            } else {
                p.y >= 0.0
            };
            if inside {
                let at = p.distance(Point3::new(x, y, truth));
                most = most.max((at - size).abs());
            }
        }
    }
    most
}

/// Rounds that 0.9.0 built right by volume and that are refused now: past the change of the foot they
/// went on over one support, and were off the true round by a little more than the tolerance of
/// 1e-5 inside the body. That is read here from the balls alone, at places of their sections: at least so
/// far. The nearest is 1.18e-5 off.
#[test]
fn a_round_refused_at_its_foots_change_was_off_by_more_than_the_tolerance() {
    let boss = Rim {
        of: Of::Boss,
        big: 10.0,
        r: 2.5,
        a: 3.5,
        h: 2.0,
    };
    let near = off_the_true_round(boss, 10.0 / 3.0, true, true, 0.12);
    assert!((1.17e-5..1.19e-5).contains(&near), "{near}");
    let body = hollowed(boss);
    let size = (10.0 / 3.0, Section::Circle);
    let made = blended(&body, ring(&body, boss), size, Proofs::Prove);
    assert!(parted(&made), "{made:?}");
    for (big, off) in [(10.0, 1.560e-5), (4.5, 3.685e-5), (3.0, 5.861e-5)] {
        let rim = Rim {
            of: Of::Hole,
            big,
            r: 2.5,
            a: 2.9,
            h: -0.5,
        };
        let size = 0.4598;
        let got = off_the_true_round(rim, size, false, false, 0.12);
        assert!(
            (0.99 * off..1.001 * off).contains(&got),
            "{big}: {got}, not {off}"
        );
        let (body, ring) = part(rim, 90.0);
        let made = blended(&body, ring, (size, Section::Circle), Proofs::Prove);
        assert!(parted(&made), "{big}: {made:?}");
    }
}

/// A trace that sets the stop at the `at`th turn it hears of.
struct StopAt<'a> {
    stop: &'a Stop,
    at: u32,
    seen: core::sync::atomic::AtomicU32,
}

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if matches!(event, Event::Progress { .. }) {
            let seen = 1 + self
                .seen
                .fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            if seen == self.at {
                self.stop.set();
            }
        }
    }
}

/// The rim with the far top edge, whose sheet is refused for the two together and whose chains are then built
/// in turns: both tries are on one grant. The least that is enough is what the whole told, within a fiftieth,
/// and one unit less is a spent budget, as is a grant that the first try leaves too little of; a stop set as either
/// turn begins ends the blend there.
#[test]
fn a_rim_built_in_turns_is_on_what_the_refused_blend_left() {
    let rim = Rim {
        of: Of::Hole,
        big: 10.0,
        r: 2.0,
        a: 3.0,
        h: -1.5,
    };
    let (body, mut asked) = part(rim, 90.0);
    asked.extend(edges(&body, |q| {
        (q.x - 60.0).abs() < 1e-9 && (q.z - TOP).abs() < 1e-9
    }));
    let asks = [BlendAsk {
        edges: asked,
        size: Size::Chamfer(Chamfer::Equal(mm(2.3))),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let run = |grant: Option<u64>, at: u32| {
        let settings = grant.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let trace = StopAt {
            stop: &stop,
            at,
            seen: 0.into(),
        };
        let made = {
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            blend(&body, &asks, &mut cx).map(|b| (b.done.report.work, vol(&b.done.body).to_bits()))
        };
        (made, scratch.charged(), trace.seen.into_inner())
    };
    let (made, all, turns) = run(None, 0);
    let (told, whole) = made.unwrap();
    assert_eq!((told, turns), (all, 2));
    // whether `grant` is enough: the whole blend, else a spent budget
    let enough = |grant: u64| match run(Some(grant), 0).0 {
        Ok((work, body)) => {
            assert!(work <= all && body == whole, "on {grant}: {work} of {all}");
            true
        }
        Err(e) => {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {all}: {e:?}");
            false
        }
    };
    let mut short = all - all / 4;
    for grant in [all / 4, all / 2, short] {
        assert!(!enough(grant), "{grant} of {all}");
    }
    let mut full = 2 * all;
    assert!(enough(full));
    while full - short > 1 {
        let mid = short + (full - short) / 2;
        if enough(mid) {
            full = mid;
        } else {
            short = mid;
        }
    }
    // the readings before a route is chosen are told, and each has the whole grant
    assert!(all.abs_diff(full) < all / 50, "{full} of {all}");
    for at in [1, 2] {
        let (made, used, turns) = run(None, at);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
        assert!(turns == at && used < all, "{used} of {all}");
    }
}
