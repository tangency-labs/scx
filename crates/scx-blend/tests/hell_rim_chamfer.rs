// Written for solidcorex. Apache-2.0.
//! Row PF3165: Brett's hell.sc F20 and F21.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn before_f20() -> Brep {
    read(include_str!("data/hell_before_f20.txt"))
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// F20's picks, SolidCraft's saved points.
const F20_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_988_800_904_52,
        -10.155_161_466_099_05,
        18.799_997_258_488_74,
    ],
    [
        -10.306_868_698_517_416,
        -21.903_173_332_160_936,
        23.471_996_479_382_955,
    ],
    [
        -10.306_868_698_517_414,
        -21.903_173_332_160_932,
        14.128_003_520_617_04,
    ],
];

/// The edge of `body` nearest `at` (sampled).
fn edge_near(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// F20: the 5 mm chamfer of the c1 rim's three edges (picks [`F20_PICKS`]).
fn f20(b: &Brep) -> Brep {
    let ask = BlendAsk {
        edges: F20_PICKS.iter().map(|p| edge_near(b, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body
}

/// The pin's F20 (solidcore at the pin, on this record read from STEP): volume
/// 106769.219587612, three faces added (40 -> 43 faces, 52 -> 55 vertices).
const PIN_F20_VOLUME: f64 = 106_769.219_587_612;

/// Row PF3165: the c1 links meet the F6 link at V78/V79, joints that turn past #16627's
/// bound, and each c1 rail crosses the seam onto F6 before the joint. The pin builds one Join
/// section of the two blends there (`join::rolled_sides`): three faces, no roll-on piece.
/// scx builds the crossing as a roll-on piece at each joint (row `BL47b`), five faces, until
/// the crossing route (rows PF1006/PF1017) holds the crossing's section past a turned joint
/// on every case the pin joins there: the peg's concave round then its front round
/// (`t_fillets.rs`) is such a case too (the pin's 10 faces), and its run on past the join
/// builds a face off its envelope today (row PF842).
#[test]
#[ignore = "PF3165: the crossing past a turned joint is not lifted (the peg's run on, PF842)"]
fn f20_chamfers_the_rim_in_three_faces_as_the_pin() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    let body = f20(&b);
    assert_eq!(counts(&body), (f0 + 3, e0 + 6, v0 + 3));
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    // the rib stands at the crossing, not the pin's plane through the vertex: the same
    // surfaces, the volume within the volume's own accuracy of the pin's
    let v = vol(&body);
    assert!((v - PIN_F20_VOLUME).abs() <= 1e-9 * PIN_F20_VOLUME, "{v}");
}

/// Row PF3165, F20 as scx builds it until the crossing past a turned joint is lifted: the
/// pin's three faces and a roll-on piece at each of V78/V79 (row `BL47b`), five faces, Full
/// clean, the volume within the volume's own accuracy of the pin's (the same surfaces, cut
/// at another place).
#[test]
fn f20_chamfers_the_rim_with_a_roll_on_piece_at_each_turned_joint() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    let body = f20(&b);
    assert_eq!(counts(&body), (f0 + 5, e0 + 12, v0 + 7));
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let v = vol(&body);
    assert!((v - PIN_F20_VOLUME).abs() <= 1e-9 * PIN_F20_VOLUME, "{v}");
}

/// F21's picks, SolidCraft's saved points.
const F21_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_959_324_235_09,
        -5.649_464_598_234_625,
        18.800_002_090_365_943,
    ],
    [
        -8.912_086_670_967_5,
        -18.548_526_073_393_578,
        23.125_955_342_692_58,
    ],
    [
        -8.912_109_396_282_572,
        -18.548_609_560_742_246,
        14.473_970_922_214_454,
    ],
];

/// The pin's F21 on its F20: the 6.1 mm round of the chamfer's inner rim removes 54.521967830
/// and adds three faces (43 -> 46).
const PIN_F21_REMOVED: f64 = 54.521_967_830;

/// Row PF3165, F21 on scx's F20. On F20 as built today (five faces) the march along edge 130
/// stalls at t 0.843. On the lifted F20 (ribs at the crossings, not the pin's vertex planes,
/// `f20_chamfers_the_rim_in_three_faces_as_the_pin`): link 130's rail on the F6 chamfer face ends 0.10 mm short of the plane of link
/// 128's Join section at the rib vertex (`JoinUncrossed`), where the pin solves that end's ball
/// on its supports extended (WR-609). Open: the follow-up of PF3165.
#[test]
#[ignore = "PF3165 follow-up: F21 stalls on edge 130 (JoinUncrossed on the lifted F20)"]
fn f21_rounds_the_chamfers_inner_rim_as_the_pin() {
    let b = f20(&before_f20());
    let before = vol(&b);
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body;
    let (f0, _, _) = counts(&b);
    assert_eq!(counts(&body).0, f0 + 3);
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let removed = before - vol(&body);
    assert!(
        (removed - PIN_F21_REMOVED).abs() <= 1e-6 * PIN_F21_REMOVED,
        "{removed}"
    );
}
