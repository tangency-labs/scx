// Written for solidcorex. Apache-2.0.
//! The catalogue's grooves: the basic groove of each profile worked by hand from the standards, the modelled
//! grooves at the middle of a class, a groove's own geometry, and a tapped hole's drills and ranges.

use scx_num::fmath::tan;
use scx_num::units::Length;

use super::common::failure;
use crate::catalogue::{self, Class, Groove, Item, MeasuredLimits, TapDrillFrom, Thread};
use crate::error::{Broken, ThreadError};
use crate::types::{Inches, Side};
use crate::{metric, pipe, tap_drills, unified, unj};

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Whether two numbers agree within `tolerance`.
fn near(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}

fn why(e: Option<&ThreadError>) -> Option<Broken> {
    match e {
        Some(ThreadError::NotAThread { why }) => Some(*why),
        _ => None,
    }
}

/// A class's limits as numbers in the unit of the standard, and the millimetres in that unit: (major min, major
/// max, pitch min, pitch max, minor min, minor max, scale).
fn raw(l: &MeasuredLimits) -> ([Option<f64>; 6], f64) {
    match l {
        MeasuredLimits::Inch(i) => (
            [
                i.major_min,
                i.major_max,
                i.pitch_min,
                i.pitch_max,
                i.minor_min,
                i.minor_max,
            ]
            .map(|v| v.map(Inches::inches)),
            25.4,
        ),
        MeasuredLimits::Millimetre(m) => (
            [
                m.major_min,
                m.major_max,
                m.pitch_min,
                m.pitch_max,
                m.minor_min,
                m.minor_max,
            ]
            .map(|v| v.map(Length::mm)),
            1.0,
        ),
    }
}

/// A groove's numbers: (flank towards -z, flank towards +z, crest radius, crest flat, root radius, basic depth),
/// the angles in degrees.
fn groove_numbers(t: Thread, side: Side) -> [f64; 6] {
    let g = t.groove(side).unwrap();
    assert_eq!(g.internal, side == Side::Internal, "{t} {side}");
    [
        g.flank_lo.to_degrees(),
        g.flank_hi.to_degrees(),
        g.crest_r.mm(),
        g.crest_flat.mm(),
        g.root_r.mm(),
        g.basic_depth.mm(),
    ]
}

fn thread(d: &str) -> Thread {
    catalogue::find(d).unwrap_or_else(|e| panic!("{d}: {e}"))
}

/// The basic grooves of each kind of profile, worked by hand from the standards (millimetres; tan of the flank
/// angles; H = sqrt(3)/2 P for the 60 degree form): ISO 68-1 M10 and ASME B1.1 1/4-20 UNC (5H/8 deep), `MJ6x1`,
/// ISO 2904 Tr 40x7, DIN 513 S40x7, H28 Acme 1/2-10 and inch buttress 2.5-8, ISO 228-1 G 1/2, ISO 7-1 R 1/2,
/// H28 1/2 NPT and the square thread Sq 22x5. The knuckle thread's round form is no polygon: refused.
#[test]
fn basic_grooves_of_each_profile() {
    let t = |a: f64| tan(a.to_radians());
    let check = |d: &str, side: Side, want: [f64; 6], tolerance: f64| {
        let got = groove_numbers(thread(d), side);
        for (k, (g, w)) in got.iter().zip(want).enumerate() {
            assert!(
                near(*g, w, tolerance),
                "{d} {side} [{k}]: {got:?}, want {want:?}"
            );
        }
    };
    let h60 = |p: f64| p * 3f64.sqrt() / 2.0;
    for (d, major, p) in [("M10", 10.0, 1.5), ("1/4-20 UNC", 6.35, 1.27)] {
        let r1 = (major - 1.082532 * p) / 2.0;
        let depth = 5.0 * h60(p) / 8.0;
        check(
            d,
            Side::External,
            [30.0, 30.0, major / 2.0, p / 8.0, r1, depth],
            1e-6,
        );
        check(
            d,
            Side::Internal,
            [30.0, 30.0, r1, p / 4.0, major / 2.0, depth],
            1e-6,
        );
        assert!(near(major / 2.0 - r1, depth, 1e-6), "{d}");
    }
    let (r3, r1) = ((6.0 - 1.154701) / 2.0, (6.0 - 0.974279) / 2.0);
    let mj_depth = (6.0 - 2.0 * r1) / 2.0;
    check(
        "MJ6x1",
        Side::External,
        [30.0, 30.0, 3.0, 0.125, r3, mj_depth],
        1e-6,
    );
    check(
        "MJ6x1",
        Side::Internal,
        [30.0, 30.0, r1, 5.0 / 16.0, 3.0, mj_depth],
        1e-6,
    );
    let tr_flat = 3.5 - 3.5 * t(15.0);
    check(
        "Tr 40x7",
        Side::External,
        [15.0, 15.0, 20.0, tr_flat, 16.0, 3.5],
        1e-9,
    );
    check(
        "Tr 40x7",
        Side::Internal,
        [15.0, 15.0, 16.5, tr_flat, 20.5, 3.5],
        1e-9,
    );
    assert!(near(tr_flat, 0.366025 * 7.0, 1e-5));
    let s_flat = 3.5 - 2.625 * (t(3.0) + t(30.0));
    let s_root = (40.0 - 2.0 * 0.86777 * 7.0) / 2.0;
    check(
        "S40x7",
        Side::External,
        [3.0, 30.0, 20.0, s_flat, s_root, 5.25],
        1e-9,
    );
    check(
        "S40x7",
        Side::Internal,
        [30.0, 3.0, 14.75, s_flat, 20.0, 5.25],
        1e-9,
    );
    assert!(near(s_flat, 0.26384 * 7.0, 1e-4));
    let acme_flat = 1.27 * (1.0 - t(14.5));
    check(
        "1/2-10 ACME",
        Side::External,
        [14.5, 14.5, 6.35, acme_flat, (10.16 - 0.508) / 2.0, 1.27],
        1e-9,
    );
    check(
        "1/2-10 ACME",
        Side::Internal,
        [14.5, 14.5, 5.08, acme_flat, (12.7 + 0.508) / 2.0, 1.27],
        1e-9,
    );
    assert!(near(acme_flat, 0.3707 * 2.54, 5e-5));
    let butt_flat = 1.5875 - 0.9525 * (t(7.0) + 1.0);
    let inch = |x: f64| x * 25.4;
    check(
        "2.5-8 BUTT",
        Side::External,
        [
            7.0,
            45.0,
            inch(1.25),
            butt_flat,
            inch(2.5 - 1.32542 * 0.125) / 2.0,
            1.905,
        ],
        1e-9,
    );
    check(
        "2.5-8 BUTT",
        Side::Internal,
        [
            45.0,
            7.0,
            inch(2.35) / 2.0,
            butt_flat,
            inch(2.5 + 0.12542 * 0.125) / 2.0,
            1.905,
        ],
        1e-9,
    );
    assert!(near(butt_flat, 0.16316 * 3.175, 5e-5));
    let pipe_flat = 25.4 / 28.0 - 1.162 * t(27.5);
    for d in ["G 1/2", "R 1/2"] {
        check(
            d,
            Side::External,
            [27.5, 27.5, 10.4775, pipe_flat, 9.3155, 1.162],
            1e-9,
        );
        check(
            d,
            Side::Internal,
            [27.5, 27.5, 9.3155, pipe_flat, 10.4775, 1.162],
            1e-9,
        );
    }
    let g = thread("G 1/2").groove(Side::External).unwrap();
    assert_eq!(
        (g.taper, g.gauge_length, g.thread_length),
        (None, None, None)
    );
    let r = thread("R 1/2").groove(Side::External).unwrap();
    assert_eq!(r.taper, Some(0.0625));
    assert!(
        r.gauge_length.is_some_and(|l| near(l.mm(), 8.2, 1e-12)),
        "{r:?}"
    );
    assert!(
        r.thread_length.is_some_and(|l| near(l.mm(), 13.2, 1e-12)),
        "{r:?}"
    );
    let (e1, h) = (0.75843 + 0.320 / 16.0, 0.8 / 14.0);
    let npt_flat = 25.4 / 14.0 * (0.5 - 0.8 * t(30.0));
    check(
        "1/2 NPT",
        Side::External,
        [
            30.0,
            30.0,
            inch(e1 + h) / 2.0,
            npt_flat,
            inch(e1 - h) / 2.0,
            inch(h),
        ],
        1e-9,
    );
    let n = thread("1/2 NPT").groove(Side::Internal).unwrap();
    assert_eq!(n.taper, Some(0.0625));
    assert!(
        n.gauge_length
            .is_some_and(|l| near(l.mm(), inch(0.320), 1e-9)),
        "{n:?}"
    );
    assert!(
        n.thread_length
            .is_some_and(|l| near(l.mm(), inch(0.5337), 1e-9)),
        "{n:?}"
    );
    assert!(near(npt_flat, 0.038120 * 25.4 / 14.0, 1e-6));
    check(
        "Sq 22x5",
        Side::External,
        [0.0, 0.0, 11.0, 2.5, 8.5, 2.5],
        1e-12,
    );
    check(
        "Sq 22x5",
        Side::Internal,
        [0.0, 0.0, 8.5, 2.5, 11.0, 2.5],
        1e-12,
    );
    let knuckle = thread("Rd 40 x 1/6").groove(Side::External);
    assert_eq!(why(failure(&knuckle)), Some(Broken::RoundFormNotAPolygon));
}

/// Every thread of the catalogue but the knuckle threads has a basic groove on each side, a polygon: radii above
/// zero, the root beyond the crest away from the teeth, the crest flat above zero and not wider than a pitch, and
/// a taper exactly on the taper pipe threads.
#[test]
fn every_catalogue_thread_has_a_groove() {
    let mut refused = 0;
    for t in catalogue::all() {
        let pitch = t.dimensions_mm().unwrap().pitch.mm();
        for side in [Side::External, Side::Internal] {
            let Ok(g) = t.groove(side) else {
                assert_eq!(t.item(), Item::Knuckle, "{t} {side}");
                refused += 1;
                continue;
            };
            assert!(
                g.crest_r.mm() > 0.0 && g.root_r.mm() > 0.0 && g.basic_depth.mm() > 0.0,
                "{t} {side}: {g:?}"
            );
            let deeper = if g.internal {
                g.root_r > g.crest_r
            } else {
                g.root_r < g.crest_r
            };
            assert!(deeper, "{t} {side}: {g:?}");
            assert!(
                g.crest_flat.mm() > 0.0 && g.crest_flat.mm() < pitch,
                "{t} {side}: {g:?}"
            );
            assert_eq!(g.taper, t.form().taper, "{t}");
            assert_eq!(g.gauge_length.is_some(), g.taper.is_some(), "{t}");
        }
    }
    assert_eq!(refused, 2 * Item::Knuckle.threads().len());
}

/// The class of a thread of that name on that side.
fn class_of(t: Thread, name: &str, side: Side) -> Class {
    let named = |c: &Class| c.name() == name && c.side() == side;
    let found = t.classes().into_iter().find(named);
    found.unwrap_or_else(|| panic!("{t}: no class {name} on the {side} side"))
}

/// A groove's axial width at radius `r` in a thread of this pitch, by the definition.
fn width(g: &Groove, pitch: f64, r: f64) -> f64 {
    let into = if g.internal {
        r - g.crest_r.mm()
    } else {
        g.crest_r.mm() - r
    };
    pitch - g.crest_flat.mm() - into * (tan(g.flank_lo) + tan(g.flank_hi))
}

/// M6 6g on a shaft, worked by hand from the limits the library gives (d 5.794 to 5.974, d2 5.212 to 5.324, d1 at
/// most 4.891; P 1, flanks of 30 degrees): the shaft is set to the middle of d, 5.884; the groove is as wide at
/// the middle of d2, 5.268, as the basic groove is at the basic d2; 6g limits d1 from above only, so the root
/// keeps its place on the basic form moved with the flanks, 4.834987, below 4.891.
#[test]
fn a_modelled_6g_shaft_is_at_the_middle_of_its_class() {
    let (t, side) = (thread("M6"), Side::External);
    let six_g = class_of(t, "6g", side);
    let (l, _) = raw(&t.limits(six_g).unwrap().limits);
    assert_eq!(
        l,
        [
            Some(5.794),
            Some(5.974),
            Some(5.212),
            Some(5.324),
            None,
            Some(4.891)
        ]
    );
    let face = t.modelled_crest_diameter(side, Some(&six_g)).unwrap().mm();
    assert!(near(face, 5.884, 1e-12), "{face}");
    let basic = t.groove(side).unwrap();
    let g = t.modelled_groove(side, Some(&six_g)).unwrap();
    assert_eq!((2.0 * g.crest_r.mm(), g.internal), (face, false));
    assert_eq!((g.flank_lo, g.flank_hi), (basic.flank_lo, basic.flank_hi));
    assert!(near(basic.crest_flat.mm(), 0.125, 1e-6), "{basic:?}");
    let h = 3f64.sqrt() / 2.0;
    let (basic_d2, class_d2) = (6.0 - 0.75 * h, (5.212 + 5.324) / 2.0);
    assert!(
        near(width(&basic, 1.0, basic_d2 / 2.0), 0.5, 1e-12),
        "{basic:?}"
    );
    assert!(near(width(&g, 1.0, class_d2 / 2.0), 0.5, 1e-12), "{g:?}");
    let crest_flat = 0.5 - 2.0 * tan(30f64.to_radians()) * (2.942 - 2.634);
    assert!(near(g.crest_flat.mm(), crest_flat, 1e-12), "{g:?}");
    assert!(near(g.crest_flat.mm(), 0.144352, 1e-6), "{g:?}");
    let root = 6.0 - 1.25 * h + (class_d2 - basic_d2);
    assert!(near(root, 4.834987, 1e-6), "{root}");
    assert!(near(2.0 * g.root_r.mm(), root, 1e-12), "{g:?}");
    let root_flat = width(&basic, 1.0, basic.root_r.mm());
    assert!(
        near(width(&g, 1.0, g.root_r.mm()), root_flat, 1e-12),
        "{g:?}"
    );
    assert!(near(root_flat, 0.25, 1e-6), "{basic:?}");
    let depth = (5.884 - (6.0 - 1.25 * h)) / 2.0;
    assert!(near(g.basic_depth.mm(), depth, 1e-12), "{g:?}");
}

/// M6 6H in a hole, worked by hand alike (D1 4.917 to 5.153, D2 5.35 to 5.5, D at least 6): the hole is set to the
/// middle of D1, 5.035; the groove is half a pitch wide at the middle of D2, 5.425; 6H limits D from below only, so
/// the root is D moved with the flanks by 0.074519, to 6.074519.
#[test]
fn a_modelled_6h_hole_is_at_the_middle_of_its_class() {
    let (t, side) = (thread("M6"), Side::Internal);
    let six_h = class_of(t, "6H", side);
    let (l, _) = raw(&t.limits(six_h).unwrap().limits);
    assert_eq!(
        l,
        [
            Some(6.0),
            None,
            Some(5.35),
            Some(5.5),
            Some(4.917),
            Some(5.153)
        ]
    );
    let face = t.modelled_crest_diameter(side, Some(&six_h)).unwrap().mm();
    assert!(near(face, 5.035, 1e-12), "{face}");
    let basic = t.groove(side).unwrap();
    let g = t.modelled_groove(side, Some(&six_h)).unwrap();
    assert_eq!((2.0 * g.crest_r.mm(), g.internal), (face, true));
    assert_eq!((g.flank_lo, g.flank_hi), (basic.flank_lo, basic.flank_hi));
    let h = 3f64.sqrt() / 2.0;
    let (basic_d2, class_d2) = (6.0 - 0.75 * h, (5.35 + 5.5) / 2.0);
    assert!(
        near(width(&basic, 1.0, basic_d2 / 2.0), 0.5, 1e-12),
        "{basic:?}"
    );
    assert!(near(width(&g, 1.0, class_d2 / 2.0), 0.5, 1e-12), "{g:?}");
    let crest_flat = 0.5 - 2.0 * tan(30f64.to_radians()) * (2.7125 - 2.5175);
    assert!(near(g.crest_flat.mm(), crest_flat, 1e-12), "{g:?}");
    assert!(near(g.crest_flat.mm(), 0.274833, 1e-6), "{g:?}");
    let root = 6.0 + (class_d2 - basic_d2);
    assert!(near(root, 6.074519, 1e-6), "{root}");
    assert!(near(2.0 * g.root_r.mm(), root, 1e-12), "{g:?}");
    let root_flat = width(&basic, 1.0, basic.root_r.mm());
    assert!(
        near(width(&g, 1.0, g.root_r.mm()), root_flat, 1e-12),
        "{g:?}"
    );
    assert!(near(root_flat, 0.125, 1e-6), "{basic:?}");
    assert!(
        near(g.basic_depth.mm(), (6.0 - 5.035) / 2.0, 1e-12),
        "{g:?}"
    );
}

/// 1/4-20 UNC in 2A and 2B, worked by hand from the handbook's limits, in inches times 25.4 (not the files' rounded
/// millimetres): the 2A shaft at the middle of d, 0.24485 in, its root held at the class's largest minor diameter,
/// 0.1876 in, where the moved root would lie past it; the 2B hole at the middle of D1, 0.2015 in, its root D moved
/// with the flanks by 0.21995 - 0.21752405 in.
#[test]
fn modelled_unified_2a_and_2b_are_at_the_middle_of_their_classes() {
    let t = thread("1/4-20 UNC");
    let inch = |x: f64| x * 25.4;
    let h = 0.05 * 3f64.sqrt() / 2.0;
    let (d2, d1) = (0.25 - 0.75 * h, 0.25 - 1.25 * h);
    let two_a = class_of(t, "2A", Side::External);
    let (l, scale) = raw(&t.limits(two_a).unwrap().limits);
    assert_eq!(scale, 25.4);
    assert_eq!(
        l,
        [
            Some(0.2408),
            Some(0.2489),
            Some(0.2127),
            Some(0.2164),
            None,
            Some(0.1876)
        ]
    );
    let g = t.modelled_groove(Side::External, Some(&two_a)).unwrap();
    let face = t.modelled_crest_diameter(Side::External, Some(&two_a));
    assert_eq!(face, Ok(mm(2.0 * g.crest_r.mm())));
    assert!(near(2.0 * g.crest_r.mm(), inch(0.24485), 1e-12), "{g:?}");
    assert!(
        near(width(&g, 1.27, inch(0.21455) / 2.0), 0.635, 1e-12),
        "{g:?}"
    );
    let moved = inch(d1) + inch(0.21455) - inch(d2);
    assert!(near(moved, inch(0.19289935), 1e-6), "{moved}");
    assert!(moved > inch(0.1876), "{moved}");
    assert!(near(2.0 * g.root_r.mm(), inch(0.1876), 1e-12), "{g:?}");
    let depth = (inch(0.24485) - inch(d1)) / 2.0;
    assert!(near(g.basic_depth.mm(), depth, 1e-12), "{g:?}");
    let two_b = class_of(t, "2B", Side::Internal);
    let (l, _) = raw(&t.limits(two_b).unwrap().limits);
    assert_eq!(
        l,
        [
            Some(0.25),
            None,
            Some(0.2175),
            Some(0.2224),
            Some(0.196),
            Some(0.207)
        ]
    );
    let g = t.modelled_groove(Side::Internal, Some(&two_b)).unwrap();
    let face = t.modelled_crest_diameter(Side::Internal, Some(&two_b));
    assert_eq!(face, Ok(mm(2.0 * g.crest_r.mm())));
    assert!(near(2.0 * g.crest_r.mm(), inch(0.2015), 1e-12), "{g:?}");
    assert!(
        near(width(&g, 1.27, inch(0.21995) / 2.0), 0.635, 1e-12),
        "{g:?}"
    );
    let root = inch(0.25) + inch(0.21995) - inch(d2);
    assert!(near(root, inch(0.25242595), 1e-6), "{root}");
    assert!(near(2.0 * g.root_r.mm(), root, 1e-12), "{g:?}");
    let depth = (inch(0.25) - inch(0.2015)) / 2.0;
    assert!(near(g.basic_depth.mm(), depth, 1e-12), "{g:?}");
}

/// With no class a modelled thread is its basic groove, whatever its profile, and its face is set to the basic
/// groove's crest; the knuckle thread, whose basic groove is refused, is refused alike.
#[test]
fn a_modelled_thread_with_no_class_is_its_basic_groove() {
    let sample = [
        "M10",
        "1/4-20 UNC",
        "MJ6x1",
        "Tr 40x7",
        "S40x7",
        "1/2-10 ACME",
        "2.5-8 BUTT",
        "G 1/2",
        "R 1/2",
        "1/2 NPT",
        "Sq 22x5",
        "M7x0.9",
    ];
    for d in sample {
        let t = thread(d);
        for side in [Side::External, Side::Internal] {
            let basic = t.groove(side).unwrap();
            assert_eq!(t.modelled_groove(side, None), Ok(basic), "{d} {side}");
            let face = t.modelled_crest_diameter(side, None);
            assert_eq!(face, Ok(mm(2.0 * basic.crest_r.mm())), "{d} {side}");
        }
    }
    let m10 = thread("M10");
    let shaft = m10.modelled_crest_diameter(Side::External, None);
    assert_eq!(shaft, Ok(mm(10.0)));
    let hole = m10
        .modelled_crest_diameter(Side::Internal, None)
        .unwrap()
        .mm();
    assert!(
        near(hole, 10.0 - 5.0 * 3f64.sqrt() / 8.0 * 1.5, 1e-12),
        "{hole}"
    );
    let gauge = thread("R 1/2")
        .modelled_crest_diameter(Side::External, None)
        .unwrap()
        .mm();
    assert!(near(gauge, 20.955, 1e-12), "{gauge}");
    let knuckle = thread("Rd 40 x 1/6");
    for side in [Side::External, Side::Internal] {
        let refused = knuckle.modelled_groove(side, None);
        assert_eq!(refused, knuckle.groove(side), "{side}");
        assert!(refused.is_err(), "{side}");
        assert!(knuckle.modelled_crest_diameter(side, None).is_err());
    }
}

/// A class a modelled thread cannot take is refused: a class of the other side (6H on a shaft, 2A in a hole), a
/// class the thread does not offer (a unified class on M6), and every class of a taper thread (R, Rc, NPT, NPTF).
#[test]
fn a_modelled_thread_refuses_a_class_it_cannot_take() {
    let m6 = thread("M6");
    let unc = thread("1/4-20 UNC");
    let other_side = [
        (m6, class_of(m6, "6H", Side::Internal), Side::External),
        (unc, class_of(unc, "2A", Side::External), Side::Internal),
    ];
    for (t, c, side) in other_side {
        let refused = t.modelled_groove(side, Some(&c));
        assert_eq!(
            why(failure(&refused)),
            Some(Broken::ClassOnTheOtherSide),
            "{t} {c} {side}"
        );
        let face = t.modelled_crest_diameter(side, Some(&c));
        assert_eq!(failure(&face), failure(&refused), "{t} {c}");
    }
    let foreign = Class::Unified(unified::Class::A2);
    let refused = m6.modelled_groove(Side::External, Some(&foreign));
    assert!(
        matches!(failure(&refused), Some(ThreadError::NotFound { .. })),
        "{refused:?}"
    );
    for d in ["R 1/2", "Rc 1/2", "1/2 NPT", "1/8-27 NPTF"] {
        let t = thread(d);
        assert!(t.form().taper.is_some(), "{d}");
        for c in t.classes() {
            let refused = t.modelled_groove(c.side(), Some(&c));
            assert_eq!(
                why(failure(&refused)),
                Some(Broken::TaperTakesNoClass),
                "{d} {c}"
            );
            let face = t.modelled_crest_diameter(c.side(), Some(&c));
            assert_eq!(failure(&face), failure(&refused), "{d} {c}");
        }
    }
}

/// Every class of every catalogue thread makes a modelled groove on its side, at the middle of the class: its crest
/// and root within the class's limits of them and at their middle where both are given, half a pitch wide at the
/// middle of the class's pitch diameter as the basic groove is at the basic one, and the face set to its crest.
/// The other side refuses the class, and a taper thread every class.
#[test]
fn every_class_makes_a_modelled_groove() {
    let (mut made, mut tapers) = (0, 0);
    for t in catalogue::all() {
        let pitch = t.dimensions_mm().unwrap().pitch.mm();
        for c in t.classes() {
            let side = c.side();
            let other = match side {
                Side::External => Side::Internal,
                Side::Internal => Side::External,
            };
            assert!(t.modelled_groove(other, Some(&c)).is_err(), "{t} {c}");
            if t.form().taper.is_some() {
                assert!(t.modelled_groove(side, Some(&c)).is_err(), "{t} {c}");
                tapers += 1;
                continue;
            }
            let g = t
                .modelled_groove(side, Some(&c))
                .unwrap_or_else(|e| panic!("{t} {c}: {e}"));
            let face = t.modelled_crest_diameter(side, Some(&c));
            assert_eq!(face, Ok(mm(2.0 * g.crest_r.mm())), "{t} {c}");
            let (
                [
                    major_min,
                    major_max,
                    pitch_min,
                    pitch_max,
                    minor_min,
                    minor_max,
                ],
                scale,
            ) = raw(&t.limits(c).unwrap().limits);
            let (crest, root) = if side == Side::External {
                ((major_min, major_max), (minor_min, minor_max))
            } else {
                ((minor_min, minor_max), (major_min, major_max))
            };
            let diameters = [(2.0 * g.crest_r.mm(), crest), (2.0 * g.root_r.mm(), root)];
            for (diameter, (least, most)) in diameters {
                let (least, most) = (least.map(|x| x * scale), most.map(|x| x * scale));
                assert!(least.is_none_or(|x| diameter >= x - 1e-9), "{t} {c}");
                assert!(most.is_none_or(|x| diameter <= x + 1e-9), "{t} {c}");
                if let (Some(a), Some(b)) = (least, most) {
                    assert!(near(diameter, (a + b) / 2.0, 1e-9), "{t} {c}");
                }
            }
            if let (Some(a), Some(b)) = (pitch_min, pitch_max) {
                let at = width(&g, pitch, (a * scale + b * scale) / 4.0);
                assert!(near(at, pitch / 2.0, 1e-9), "{t} {c}: {g:?}");
            }
            made += 1;
        }
    }
    assert_eq!((made, tapers), (15_280, 87));
}

/// A tapped hole's drill comes with its table: 1/4-20 UNC the handbook's No. 7, 0.2010 in (5.1054 mm), M8 ISO
/// 2306's 6.8 mm, G 1/2 its 19 mm, R 1/2 the drill of Rp 1/2, 18.5 mm, Pg 7 the Pg rule's; from no table, M7x0.9 by
/// ISO 2306's rule (6.1 mm) and Rc 1/2 at its minor diameter where its useful thread ends. A hole accepts, with no
/// class, its basic minor diameter to its drill; in a class, the class's internal minor diameter limits; a taper
/// thread, from its drill to its minor diameter at the gauge plane. A class of the external thread is refused.
#[test]
fn a_tapped_holes_drills() {
    let drill = |d: &str| thread(d).default_drill().unwrap();
    let from = |d: &catalogue::DefaultDrill| d.drill.as_ref().map(|t| t.from);
    let table = |s: tap_drills::Series| Some(TapDrillFrom::Table(s));
    for (designation, d_mm, came) in [
        ("1/4-20 UNC", 5.1054, table(tap_drills::Series::Handbook)),
        ("M8", 6.8, table(tap_drills::Series::MetricCoarse)),
        ("G 1/2", 19.0, table(tap_drills::Series::G)),
        ("R 1/2", 18.5, table(tap_drills::Series::Rp)),
        ("M7x0.9", 6.1, None),
    ] {
        let d = drill(designation);
        assert_eq!((d.diameter.mm(), from(&d)), (d_mm, came), "{designation}");
    }
    assert_eq!(from(&drill("Pg 7")), Some(TapDrillFrom::PgRule));
    let rc = drill("Rc 1/2");
    assert!(
        near(rc.diameter.mm(), 18.631 - 13.2 / 16.0, 2e-3) && rc.drill.is_none(),
        "{rc:?}"
    );
    for t in catalogue::all() {
        if let Ok(d) = t.default_drill() {
            assert_eq!(t.default_tap_drill(), Ok(d.diameter), "{t}");
        }
    }
    let m8 = thread("M8");
    let (lo, hi) = m8.tap_drill_range(None).unwrap();
    assert!(
        near(lo.mm(), 8.0 - 1.082532 * 1.25, 1e-9) && hi.mm() == 6.8,
        "{lo:?} {hi:?}"
    );
    let six_h = class_of(m8, "6H", Side::Internal);
    assert_eq!(m8.tap_drill_range(Some(&six_h)), Ok((mm(6.647), mm(6.912))));
    let unc = thread("1/4-20 UNC");
    let two_b = class_of(unc, "2B", Side::Internal);
    assert_eq!(
        unc.tap_drill_range(Some(&two_b)),
        Ok((mm(4.9784), mm(5.2578)))
    );
    let (lo, hi) = unc.tap_drill_range(None).unwrap();
    assert!(
        near(lo.mm(), (0.25 - 1.082532 / 20.0) * 25.4, 1e-6) && hi.mm() == 5.1054,
        "{lo:?} {hi:?}"
    );
    assert_eq!(
        thread("Rp 1/2").tap_drill_range(None),
        Ok((mm(18.5), mm(18.631)))
    );
    let (lo, hi) = thread("Rc 1/2").tap_drill_range(None).unwrap();
    assert!(
        near(lo.mm(), 18.631 - 13.2 / 16.0, 2e-3) && near(hi.mm(), 18.631, 1e-9),
        "{lo:?} {hi:?}"
    );
    let (e1, h, l2) = (0.77843, 0.8 / 14.0, 0.5337);
    let (lo, hi) = thread("1/2 NPT").tap_drill_range(None).unwrap();
    assert!(
        near(lo.mm(), (e1 - h - l2 / 16.0) * 25.4, 2e-3) && near(hi.mm(), (e1 - h) * 25.4, 1e-6),
        "{lo:?} {hi:?}"
    );
    let six_g = class_of(m8, "6g", Side::External);
    let refused = m8.tap_drill_range(Some(&six_g));
    assert_eq!(
        why(failure(&refused)),
        Some(Broken::TappedHoleClassNotInternal),
        "{refused:?}"
    );
}

/// A taper thread's tapped hole is gauged, so it accepts the same drills in each internal class it has as with
/// none; a class it does not have is refused as `Thread::limits` refuses it.
#[test]
fn a_taper_tapped_hole_takes_its_own_classes_alone() {
    for text in ["1/2 NPT", "Rc 1/2"] {
        let t = thread(text);
        let internal = class_of(t, "internal", Side::Internal);
        let basic = t.tap_drill_range(None);
        assert!(basic.is_ok(), "{text}: {basic:?}");
        assert_eq!(t.tap_drill_range(Some(&internal)), basic, "{text}");
    }
    let six_h = Class::Metric(metric::Class::from_name("6H").unwrap());
    for (text, class) in [
        ("1/2 NPT", Class::Unj(unj::Class::B3)),
        ("1/2 NPT", Class::Pipe(pipe::Class::B2)),
        ("Rc 1/2", six_h),
        ("R 1/2", Class::Pipe(pipe::Class::Internal)),
    ] {
        let t = thread(text);
        let refused = t.tap_drill_range(Some(&class));
        assert!(
            matches!(failure(&refused), Some(ThreadError::NotFound { .. })),
            "{text} {class}: {refused:?}"
        );
        let limits = t.limits(class);
        assert_eq!(failure(&refused), failure(&limits), "{text} {class}");
    }
}

/// A groove's own geometry, worked by hand from ISO 68-1 for M10 (P 1.5, H = 1.299038, depth 5H/8, flanks 30
/// degrees): P/4 wide at its root, P - P/8 at its crest, half a pitch at the pitch line 3H/8 under the crest;
/// its reach 0.05 P outside, 0.1 P in a hole, the whole 0.05 P for the square thread, P/32 for a 90 degree custom
/// V; the section from a face at the crest; a taper groove (1/2 NPT) moved along its cone by `at_major`, its flats
/// kept, starting at E0 + h at the small end, its section's edge on the crest cone moved out by the reach.
#[test]
fn a_grooves_own_geometry() {
    let (p, h) = (1.5, 1.5 * 3f64.sqrt() / 2.0);
    let m10 = thread("M10");
    let g = m10.groove(Side::External).unwrap();
    assert_eq!(g.pitch, mm(p));
    let root = 5.0 - 5.0 * h / 8.0;
    assert!(near(g.width(g.root_r).mm(), p / 4.0, 1e-6), "{g:?}");
    assert!(near(g.width(mm(5.0)).mm(), p - p / 8.0, 1e-6), "{g:?}");
    assert!(
        near(g.width(mm(5.0 - 3.0 * h / 8.0)).mm(), p / 2.0, 1e-6),
        "{g:?}"
    );
    assert!(
        near(g.width(mm(5.0)).mm(), width(&g, p, 5.0), 1e-12),
        "{g:?}"
    );
    let (lo, hi) = g.extents(mm(5.0));
    let at_crest = p / 8.0 + 5.0 * h / 8.0 * tan(30f64.to_radians());
    assert!(
        near(lo.mm(), at_crest, 1e-6) && near(hi.mm(), at_crest, 1e-6),
        "{lo:?} {hi:?}"
    );
    assert!(
        near(g.root_r.mm(), root, 1e-6) && g.major_r() == g.crest_r,
        "{g:?}"
    );
    let tan30 = tan(30f64.to_radians());
    assert!(near(g.reach().mm(), 0.05 * p, 1e-12), "{:?}", g.reach());
    assert!((p / 8.0) / (4.0 * tan30) > 0.05 * p);
    let nut = m10.groove(Side::Internal).unwrap();
    assert!(near(nut.reach().mm(), 0.1 * p, 1e-12), "{:?}", nut.reach());
    assert!((p / 4.0) / (4.0 * tan30) > 0.1 * p);
    assert_eq!(nut.major_r(), nut.root_r);
    let square = Item::Square.threads()[0].groove(Side::External).unwrap();
    assert!(
        near(square.reach().mm(), 0.05 * square.pitch.mm(), 1e-12),
        "{:?}",
        square.reach()
    );
    let v90 = thread("Custom 10x1.5x90").groove(Side::External).unwrap();
    assert!(
        near(v90.reach().mm(), 1.5 / 32.0, 1e-9),
        "{:?}",
        v90.reach()
    );
    let (points, wide) = g.section(mm(5.0));
    assert!(
        near(
            wide.mm(),
            p - g.crest_flat.mm() + g.reach().mm() * 2.0 * tan30,
            1e-12
        ),
        "{wide:?}"
    );
    assert!(near(wide.mm(), 1.399103, 1e-6), "{wide:?}");
    let outer = 5.0 + g.reach().mm();
    assert_eq!(points.len(), 4);
    assert!(near(points[0][0], g.root_r.mm(), 1e-12) && near(points[1][0], outer, 1e-12));
    assert!(
        near(points[2][1] - points[1][1], wide.mm(), 1e-9),
        "{points:?}"
    );
    let (points, _) = g.section(mm(5.2));
    assert!(
        near(points[1][0], 5.2 + g.reach().mm(), 1e-12),
        "{points:?}"
    );
    let (points, wide) = nut.section(nut.crest_r);
    assert!(
        near(points[0][0], nut.crest_r.mm() - nut.reach().mm(), 1e-12)
            && near(points[1][0], nut.root_r.mm(), 1e-12)
    );
    assert!(
        near(
            wide.mm(),
            nut.width(mm(nut.crest_r.mm() - nut.reach().mm())).mm(),
            1e-12
        ),
        "{wide:?}"
    );
    let npt = thread("1/2 NPT").groove(Side::External).unwrap();
    let moved = npt.at_major(mm(2.0 * npt.crest_r.mm() + 1.0));
    assert!(
        near(moved.crest_r.mm() - npt.crest_r.mm(), 0.5, 1e-12)
            && near(moved.root_r.mm() - npt.root_r.mm(), 0.5, 1e-12)
    );
    assert_eq!(
        (moved.crest_flat, moved.basic_depth, moved.pitch),
        (npt.crest_flat, npt.basic_depth, npt.pitch)
    );
    assert!(
        near(npt.start_major().mm(), (0.75843 + 0.8 / 14.0) * 25.4, 1e-3),
        "{npt:?}"
    );
    assert_eq!(g.start_major(), mm(2.0 * g.crest_r.mm()));
    let npt_nut = thread("1/2 NPT").groove(Side::Internal).unwrap();
    assert_eq!(npt_nut.start_major(), mm(2.0 * npt_nut.root_r.mm()));
    let (points, wide) = npt.section(npt.crest_r);
    let taper = npt.taper.unwrap();
    let cone = |z: f64| npt.crest_r.mm() + npt.reach().mm() + taper / 2.0 * z;
    let half = npt.width(npt.root_r).mm() / 2.0;
    assert!(
        near(points[0][1], -half, 1e-12) && near(points[3][1], half, 1e-12),
        "{points:?}"
    );
    for edge in [points[1], points[2]] {
        assert!(near(edge[0], cone(edge[1]), 1e-9), "{edge:?} {points:?}");
    }
    assert!(
        near(wide.mm(), points[2][1] - points[1][1], 1e-12),
        "{wide:?}"
    );
}

/// A hole's section goes in past the face or the crest by the groove's reach, but no more than half the way to the
/// axis: `Custom Square1.125x1` has a minor radius of 0.0625 mm under its reach of 0.1 mm, so its section stops
/// halfway to the axis; a hole with room for the whole reach (M10, `Custom Square17x3`, and every catalogue
/// thread's) goes in by all of it.
#[test]
fn a_holes_section_stays_off_the_axis() {
    let tiny = thread("Custom Square1.125x1")
        .groove(Side::Internal)
        .unwrap();
    assert!(
        near(tiny.crest_r.mm(), 0.0625, 1e-12) && near(tiny.reach().mm(), 0.1, 1e-12),
        "{tiny:?}"
    );
    for (face, inner) in [(tiny.crest_r.mm(), 0.0625), (0.1, 0.0625), (0.01, 0.01)] {
        let (points, wide) = tiny.section(mm(face));
        let radii: Vec<f64> = points.iter().map(|p| p[0]).collect();
        let r = tiny.root_r.mm();
        let want = [inner / 2.0, r, r, inner / 2.0];
        assert_eq!(radii.len(), 4, "{face}: {points:?}");
        for (got, w) in radii.iter().zip(want) {
            assert!(near(*got, w, 1e-12), "{face}: {points:?}");
        }
        assert!(near(wide.mm(), 0.5, 1e-12), "{face}: {wide:?}");
    }
    for designation in ["M10", "Custom Square17x3"] {
        let nut = thread(designation).groove(Side::Internal).unwrap();
        let inner = nut.crest_r.mm() - nut.reach().mm();
        assert!(inner > nut.crest_r.mm() / 2.0, "{nut:?}");
        let (points, wide) = nut.section(nut.crest_r);
        assert_eq!(
            (points[0][0], points[3][0]),
            (inner, inner),
            "{designation}"
        );
        assert_eq!(wide, nut.width(mm(inner)), "{designation}");
    }
    for t in catalogue::all() {
        if let Ok(nut) = t.groove(Side::Internal) {
            let room = nut.crest_r.mm() - nut.reach().mm();
            assert!(room > nut.crest_r.mm() / 2.0, "{t}: {nut:?}");
        }
    }
}

/// The one drill a tapped hole takes (`catalogue::Thread::default_tap_drill`), millimetres:
///
/// - the handbook's table A3.1 (classes 1B and 2B) drill that leaves nearest 75 per cent of thread: 1/4-20 UNC has
///   0.1960 (83), 0.1990 (79), No. 7 0.2010 (75), 0.2031 (72), 0.2040 (71) and 0.2055 (69), so No. 7, 5.1054 mm;
///   1/4-28 UNF has No. 3 0.2130 (80) and 7/32 0.2188 (67), so No. 3, 5.4102 mm;
/// - ISO 2306's drill from its tables: M8 6.8; Rp 1/2 18.5 (table 6), which an R 1/2 takes too;
/// - ISO 2306's rule, D less the pitch rounded to 0.1 mm, for another ISO metric size: M60 (beyond table 1's 56 mm)
///   60 - 5.5 = 54.5, M7x0.9 7 - 0.9 = 6.1, M8.5x1 7.5;
/// - the Pg rule's drill for a Pg thread;
/// - else the internal thread's minor diameter to 0.001 mm: Tr 40x7 D1 = 40 - 7 = 33; `MJ6x1` 6 - 0.974279 = 5.026; a
///   taper thread's at its small end, its thread length in from the gauge plane: 1/2 NPT E1 - h - L2/16 = 0.77843 -
///   0.8/14 - 0.5337/16 in = 17.4734 mm, 17.473; Rc 1/2 d1 - 13.2/16 = 18.631 - 0.825 = 17.806 (ISO 7-1's useful
///   thread).
#[test]
fn the_default_tap_drill() {
    let drill = |d: &str| {
        let t = catalogue::find(d).unwrap_or_else(|e| panic!("{d}: {e}"));
        t.default_tap_drill().unwrap_or_else(|e| panic!("{d}: {e}"))
    };
    for (d, want) in [
        ("1/4-20 UNC", 5.1054),
        ("1/4-28 UNF", 5.4102),
        ("M8", 6.8),
        ("Rp 1/2", 18.5),
        ("R 1/2", 18.5),
        ("M60", 54.5),
        ("M7x0.9", 6.1),
        ("M8.5x1", 7.5),
        ("Tr 40x7", 33.0),
        ("MJ6x1", 5.026),
        ("1/2 NPT", 17.473),
        ("Rc 1/2", 17.806),
    ] {
        assert_eq!(drill(d), Length::from_mm(want), "{d}");
    }
    let pg = catalogue::find("PG 7").unwrap().tap_drill().unwrap();
    assert_eq!(pg.len(), 1);
    assert_eq!(drill("PG 7"), pg[0].diameter);
    // Every catalogue thread has one, above zero and below its major diameter.
    for t in catalogue::all() {
        let d = t.default_tap_drill().unwrap_or_else(|e| panic!("{t}: {e}"));
        let major = t.dimensions_mm().unwrap().major;
        assert!(d.mm() > 0.0 && d < major, "{t}: {d:?}");
    }
}
