// Written for solidcorex. Apache-2.0.
//! Two equal blocks, the second turned by about 6e-6 rad and moved by about 1e-5
//! (brep-conformance `near-coincident-boxes-c645e38a040089e1`, `PF942`). Each face of one
//! lies within the resolution of the other's over part of it and crosses it along a line:
//! a box edge meets the other's face plane at a shallow angle, 1.19 mm from its end.
//!
//! The truth is the clipped-polygon route of `scx_testkit::recipe::convex`, which shares
//! nothing with the Boolean, checked against an exact rational calculation on the same
//! twelve planes (each face polygon clipped by the other block's planes in fractions):
//! intersection 505.725990701643, union 505.731830949693 (`data/boxes_a_hair_apart.py`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the truth the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::UnitVec3;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::analytic::Frame as Given;
use scx_testkit::bodies::made::block;
use scx_testkit::recipe::convex::{Hull, overlap};

const SIZE: [f64; 3] = [7.685332536139674, 8.590271177899252, 7.66034349155276];

fn frames() -> [Frame; 2] {
    let a = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = Frame::new(
        Point3::new(
            3.953_109_549_481_581_6e-6,
            6.647_551_698_435_45e-6,
            -1.142_051_176_250_547e-5,
        ),
        Vec3::new(
            -7.315_081_581_907_896e-6,
            3.885_566_226_660_978e-6,
            0.999_999_999_965_696,
        ),
        Vec3::new(
            0.999_999_999_957_548_7,
            -5.602_838_324_909_247e-6,
            7.315_103_352_049_47e-6,
        ),
    )
    .unwrap();
    [a, b]
}

fn body(f: &Frame, doc: Document) -> Brep {
    block(f, SIZE.map(Length::from_mm), &doc).unwrap().body
}

fn hull(f: &Frame) -> Hull {
    let v = |u: UnitVec3| {
        let u = u.as_vec();
        [u.x, u.y, u.z]
    };
    let o = f.origin();
    let given = Given {
        origin: [o.x, o.y, o.z],
        x: v(f.x()),
        y: v(f.y()),
        z: v(f.z()),
    };
    Hull::block(&given, SIZE)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The union and the intersection with `a` first, each through the contract, at the truth.
/// With `b` first, and in both differences, the near-coincident top faces are still decided
/// apart in different sections (`Seeds`, `Build`): one decision per such pair is PF941's.
#[test]
fn turned_a_hair_the_union_and_the_common_are_exact() {
    let doc = Document::default();
    let [fa, fb] = frames();
    let (a, b) = (body(&fa, doc), body(&fb, doc));
    let (ha, hb) = (hull(&fa), hull(&fb));
    let o = overlap(&ha, &hb).unwrap();
    let (common, _) = o.intersection();
    let (union, _) = o.union(&ha, &hb);
    // The clipped-polygon route agrees with the exact rational one, to its rounding where
    // planes 6e-6 rad apart are clipped against each other (8.9e-9, 1.8e-11 of the volume).
    assert!(
        (common / 505.725_990_701_643 - 1.0).abs() < 1e-10,
        "{common}"
    );
    assert!((union / 505.731_830_949_693 - 1.0).abs() < 1e-10, "{union}");
    for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
        let v = volume(&done.body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{op:?}: {v} against {want}"
        );
    }
}

/// The axis-aligned box at `o` of size `s` less the one at `p` of size `t`: its volume and
/// its thickness, the most it stands past the other on any side (the difference is slabs on
/// those sides).
fn box_less(o: [f64; 3], s: [f64; 3], p: [f64; 3], t: [f64; 3]) -> (f64, f64) {
    let span = |i: usize| (s[i].min(p[i] + t[i] - o[i]) - (p[i] - o[i]).max(0.0)).max(0.0);
    let common = span(0) * span(1) * span(2);
    let thick = (0..3)
        .flat_map(|i| [p[i] - o[i], (o[i] + s[i]) - (p[i] + t[i])])
        .fold(0.0_f64, f64::max);
    (s.iter().product::<f64>() - common, thick)
}

/// `x - y` for blocks whose difference is `exact` mm³ of slabs at most `thick` thick: under
/// the resolution it is gone (Brett 12-12, PF3173): empty, named and recorded with a bound no
/// less than `exact`, as the pin answers empty but unnamed. At or past it (the 12-10 ruling's
/// (e): nothing at or above the resolution is removed) it stays refused
/// `ThinnerThanResolution`, its cells all slabs the faces' coincidence reads as one.
fn difference(x: &Brep, y: &Brep, exact: f64, thick: f64, tag: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(x, y, BooleanOp::Subtract, &mut cx);
    // At the resolution to the float (the c9bc and dbdf slabs, 1e-5 to 1e-15) is at it.
    if thick < doc.resolution().zone().mm() * (1.0 - 1e-9) {
        let done = got.unwrap_or_else(|e| panic!("{tag} ({thick}): {e:?}"));
        crate::x::gone(&done, exact, tag);
    } else {
        let e = got.map(|_| ()).unwrap_err();
        assert!(
            matches!(
                e,
                BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
            ),
            "{tag} ({thick}): {e:?}"
        );
    }
}

/// Two axis-aligned blocks whose faces lie 1e-10 to 1e-5 apart, some exactly at the
/// resolution (brep-conformance `near-coincident-boxes-c9bc03df1c67d591` and `-dbdf7af7224bb68e`,
/// `PF941`). An edge of one hits the other's near face past its corner, by just over the
/// reach: no contact, not a defect. The union and the common in either order come back as
/// one block, within the resolution over the area of the truth (the intervals' overlap).
/// Their differences, slabs no thicker than the resolution, are gone where under it
/// ([`difference`]).
#[test]
fn blocks_a_hair_apart_unite_and_meet_within_the_resolution() {
    let cases: [([f64; 3], [f64; 3], [f64; 3]); 2] = [
        (
            [
                2.068_364_799_304_868_4,
                6.271_660_551_222_19,
                5.314_753_654_122_437,
            ],
            [1e-7, 1e-7, 2e-7],
            [
                2.068_374_699_304_868_6,
                6.271_660_401_222_19,
                5.314_753_454_222_437,
            ],
        ),
        (
            [
                1.903_191_526_405_597_6,
                9.951_704_303_429_239,
                3.308_807_553_663_422_5,
            ],
            [-1e-10, 2e-7, -1e-9],
            [
                1.903_181_526_505_597_6,
                9.951_704_053_429_237,
                3.308_807_354_663_422_5,
            ],
        ),
    ];
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    for (sa, ob, sb) in cases {
        let fa = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let fb = Frame::new(Point3::new(ob[0], ob[1], ob[2]), Vec3::Z, Vec3::X).unwrap();
        let blk = |f: &Frame, s: [f64; 3]| block(f, s.map(Length::from_mm), &doc).unwrap().body;
        let (a, b) = (blk(&fa, sa), blk(&fb, sb));
        let span = |i: usize| (sa[i].min(ob[i] + sb[i]) - 0.0_f64.max(ob[i])).max(0.0);
        let common = span(0) * span(1) * span(2);
        let (va, vb) = (sa.iter().product::<f64>(), sb.iter().product::<f64>());
        let area = 2.0 * (sa[0] * sa[1] + sa[1] * sa[2] + sa[0] * sa[2]);
        let union = va + vb - common;
        for (x, y) in [(&a, &b), (&b, &a)] {
            for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(x, y, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
                scx_check::contract(&done.body, &mut cx, Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
                let v = volume(&done.body);
                assert!(
                    (v - want).abs() <= zone * area,
                    "{op:?}: {v} against {want}"
                );
            }
        }
        let o = [0.0; 3];
        let (v, t) = box_less(o, sa, ob, sb);
        difference(&a, &b, v, t, "a less b");
        let (v, t) = box_less(ob, sb, o, sa);
        difference(&b, &a, v, t, "b less a");
    }
}

/// Two axis-aligned blocks with one pair of faces apart by the resolution itself:
/// 9.9999999997612e-6 in x (`near-coincident-boxes-b2a6bedeadac7d2e`), and
/// 1.0000000000126e-5 in y (`-fc7ea200423beafb`). The other pairs are 1e-7 or less apart
/// (`PF941`).
///
/// b2a6 (`PF1019`): the pair stage takes every pair of near faces as coincident, so a corner of
/// one block 1.00025e-5 from the other's (past the reach) is the same corner: three coincident
/// plane pairs meet in one place. The merge joins the two from those decisions
/// (`points::coincident_corners`), and the union and the common in either order come back as
/// one block within the resolution over the area of the truth (common 62.70198839028115, union
/// 62.70215507700043, the intervals' overlap), as `blocks_a_hair_apart_unite_and_meet_within_
/// the_resolution` holds; the differences, slabs thinner than the resolution, are gone
/// ([`difference`], PF3173). solidcore returns the first operand for the union and the
/// common, within the same bound, and empty differences.
///
/// fc7e (`PF1574`, PF1179): its y faces, 1.0000000000126e-5 apart, are within the one
/// coincidence reach (the resolution plus the rounding of copies at the blocks' size), so the
/// pair stage reads them coincident, as b2a6's (before PF1179 they were apart, and one corner
/// of four was snapped onto its end by rounding: `Trace`). The union and the common in either
/// order come back within the resolution over the area of the truth; its differences are
/// slabs as thick as its y gap, past the resolution by rounding, so not removed: refused
/// (`ThinnerThanResolution`, [`difference`]).
#[test]
fn blocks_apart_by_the_resolution_itself() {
    let b2a6 = (
        [
            4.266_370_500_267_566,
            4.757_442_155_656_715,
            3.089_230_894_641_030_3,
        ],
        [1e-6, 5e-8, -1e-7],
        [
            4.266_359_500_267_566_5,
            4.757_442_005_656_715,
            3.089_230_944_641_03,
        ],
    );
    let fc7e = (
        [
            4.989_097_128_086_222,
            3.046_264_560_839_283_3,
            4.558_558_090_491_873,
        ],
        [-1e-8, -1e-8, 0.0],
        [
            4.989_097_148_086_222,
            3.046_254_570_839_283,
            4.558_558_090_491_873,
        ],
    );
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let blk = |o: [f64; 3], s: [f64; 3]| {
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        block(&f, s.map(Length::from_mm), &doc).unwrap().body
    };
    let run = |x: &Brep, y: &Brep, op: BooleanOp| {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(x, y, op, &mut cx)?;
        let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{op:?}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{op:?}: {:?}", found.undecided);
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
        Ok::<f64, BooleanError>(volume(&done.body))
    };
    let (sa, ob, sb) = b2a6;
    let (a, b) = (blk([0.0; 3], sa), blk(ob, sb));
    let area = 2.0 * (sa[0] * sa[1] + sa[1] * sa[2] + sa[0] * sa[2]);
    let (common, union) = (62.701_988_390_281_15, 62.702_155_077_000_43);
    for (x, y) in [(&a, &b), (&b, &a)] {
        for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
            let v = run(x, y, op).unwrap_or_else(|e| panic!("b2a6 {op:?}: {e:?}"));
            assert!(
                (v - want).abs() <= zone * area,
                "b2a6 {op:?}: {v} against {want}"
            );
        }
    }
    let (v, t) = box_less([0.0; 3], sa, ob, sb);
    difference(&a, &b, v, t, "b2a6 a less b");
    let (v, t) = box_less(ob, sb, [0.0; 3], sa);
    difference(&b, &a, v, t, "b2a6 b less a");
    let (sa, ob, sb) = fc7e;
    let (a, b) = (blk([0.0; 3], sa), blk(ob, sb));
    let area = 2.0 * (sa[0] * sa[1] + sa[1] * sa[2] + sa[0] * sa[2]);
    let common: f64 = (0..3)
        .map(|k| sa[k].min(ob[k] + sb[k]) - ob[k].max(0.0))
        .product();
    let union = sa.iter().product::<f64>() + sb.iter().product::<f64>() - common;
    for (x, y) in [(&a, &b), (&b, &a)] {
        for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
            let v = run(x, y, op).unwrap_or_else(|e| panic!("fc7e {op:?}: {e:?}"));
            assert!(
                (v - want).abs() <= zone * area,
                "fc7e {op:?}: {v} against {want}"
            );
        }
    }
    let (v, t) = box_less([0.0; 3], sa, ob, sb);
    difference(&a, &b, v, t, "fc7e a less b");
    let (v, t) = box_less(ob, sb, [0.0; 3], sa);
    difference(&b, &a, v, t, "fc7e b less a");
}

/// A block less a smaller block inside it whose top lies a hair under the block's top
/// (PF1647, the cusp test's noise slabs in their simplest form): the film between the two
/// tops, far thinner than the resolution, joins the block's wall where the tool's top ends,
/// so the cut opens a pocket as if the tops were one plane (the pin drops the film as it does
/// on the cusp's noisy seeds). The pocket's volume comes off, within the resolution over the
/// tool's top. A tool top a hair above the block's crosses it and opens the same pocket. The
/// blocks a hair apart above keep refusing their differences, whose cells are all such films.
#[test]
fn a_tool_whose_top_lies_a_hair_under_the_blocks_cuts_an_open_pocket() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let (outer, w, depth) = (10.0, 4.0, 5.0);
    for frame in [
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(
            Point3::new(3.0, -2.0, 1.5),
            Vec3::new(0.36, -0.48, 0.8),
            Vec3::new(0.8, 0.6, 0.0),
        )
        .unwrap(),
    ] {
        let at = |x: f64, y: f64, z: f64| {
            let p = frame.to_world(Point3::new(x, y, z));
            Frame::new(p, frame.z().as_vec(), frame.x().as_vec()).unwrap()
        };
        let a = block(&at(0.0, 0.0, 0.0), [outer; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        for gap in [-2e-10, -1e-9, 2e-10] {
            let (lo, hi) = (outer - depth, outer + gap);
            let b = block(
                &at(3.0, 3.0, lo),
                [w, w, hi - lo].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(&a, &b, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("gap {gap}: {e:?}"));
            scx_check::contract(&done.body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("gap {gap}: contract {e:?}"));
            let want = outer.powi(3) - w * w * depth;
            let v = volume(&done.body);
            assert!(
                (v - want).abs() <= zone * w * w,
                "gap {gap}: {v} against {want}"
            );
        }
    }
}
