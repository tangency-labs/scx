// Written for solidcorex. Apache-2.0.
//! PF8764: a wedge along a plate's slanted wall, a hair lower, so that its long wall and the plate's
//! are one place and its top leaves the corner the two share at a shallow angle, into the plate.
//!
//! The wedge's top crosses the plate's wall the gap over the sine of the angle from the corner
//! (`5.1e-5` for `8e-6` at 9 degrees). The plate's wall is one with the wedge's own long wall, which
//! the top meets at the corner alone, so the crossing is the corner. Read as a second place it cut
//! the plate's wall and not its twin, and the cut, the common part and the join were refused ("a
//! piece the imprint needs is missing") wherever the two bodies' heights overlap.
//!
//! Every volume is a polygon's area times a height. Where the gap is within the resolution the two
//! walls are one contact, so the result may keep either wall: its volume is right to the gap times
//! the wall's area, and what is gone is warned. Past it each volume is exact.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::bowed_prism;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

/// The wedge's length along x.
const LONG: f64 = 10.0;
/// The plate's height.
const HIGH: f64 = 5.0;

fn prism(pts: &[[f64; 2]], z: [f64; 2], frame: &Frame) -> Brep {
    let doc = Document::default();
    let sides = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    extrude(&region, frame, span, &doc).unwrap().body
}

fn area(p: &[[f64; 2]]) -> f64 {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum::<f64>()
        / 2.0
}

/// The plate and the wedge, with their volumes and their common part's.
struct Pair {
    plate: Brep,
    wedge: Brep,
    volumes: [f64; 3],
}

/// The plate's wall through the origin has the slope `slope`; the wedge stands `gap` lower, over
/// the heights `z`. Where `ends`, the plate's wall ends at the wedge's corner, else it goes on.
fn pair(slope: f64, gap: f64, z: [f64; 2], ends: bool, frame: &Frame) -> Pair {
    let foot = -LONG * slope;
    let short = [
        [-LONG, foot],
        [0.0, 0.0],
        [4.0, 4.0],
        [4.0, 14.0],
        [-14.0, 14.0],
        [-14.0, foot],
    ];
    let long = [
        [-2.0 * LONG, 2.0 * foot],
        [LONG, -foot],
        [LONG, 14.0],
        [-2.0 * LONG, 14.0],
    ];
    let outline = if ends { &short[..] } else { &long[..] };
    let wedge = [[-LONG, foot - gap], [0.0, -gap], [-LONG, -gap]];
    // Above the plate's wall and below the wedge's top; a wedge that stands higher is all inside.
    let common = if gap > 0.0 {
        (LONG * slope - gap).powi(2) / (2.0 * slope)
    } else {
        area(&wedge)
    };
    let over = (z[1].min(HIGH) - z[0].max(0.0)).max(0.0);
    Pair {
        plate: prism(outline, [0.0, HIGH], frame),
        wedge: prism(&wedge, z, frame),
        volumes: [
            area(outline) * HIGH,
            area(&wedge) * (z[1] - z[0]),
            common * over,
        ],
    }
}

/// Each operation in both orders and both proof modes: it builds, the full check is clean, and the
/// volume is the closed form's to `within`; where `warned`, a volume off by more than rounding
/// comes with a removal's warning.
fn all(at: &str, p: &Pair, within: f64, warned: bool, failed: &mut Vec<String>) {
    let doc = Document::default();
    let [vp, vw, i] = p.volumes;
    let (plate, wedge) = (&p.plate, &p.wedge);
    for (name, a, b, op, want) in [
        (
            "plate less wedge",
            plate,
            wedge,
            BooleanOp::Subtract,
            vp - i,
        ),
        (
            "wedge less plate",
            wedge,
            plate,
            BooleanOp::Subtract,
            vw - i,
        ),
        ("common", plate, wedge, BooleanOp::Intersect, i),
        ("common, wedge first", wedge, plate, BooleanOp::Intersect, i),
        ("join", plate, wedge, BooleanOp::Union, vp + vw - i),
        (
            "join, wedge first",
            wedge,
            plate,
            BooleanOp::Union,
            vp + vw - i,
        ),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let at = format!("{at}, {name}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = match boolean(a, b, op, &mut cx) {
                Ok(done) => done,
                Err(e) => {
                    failed.push(format!("{at}: refused: {e}"));
                    continue;
                }
            };
            let got = if done.body.faces().len() == 0 {
                0.0
            } else {
                scx_mass::volume(
                    &done.body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap()
                .value
            };
            let off = (got - want).abs();
            if off > within {
                failed.push(format!("{at}: volume {got}, want {want}"));
            }
            let removed = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
            if warned && off > 1e-8 && !done.report.warnings.iter().any(|w| removed(&w.kind)) {
                failed.push(format!("{at}: off by {off:e} and nothing said"));
            }
            let proved = Settings::new();
            let mut cx = Cx::new(&doc, &proved, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
            if !report.is_clean() || !report.undecided.is_empty() {
                failed.push(format!("{at}: {report:?}").chars().take(500).collect());
            }
        }
    }
}

/// How far a volume may stand off its closed form: one contact is right to the gap over the wall,
/// `long` wide and as high as the higher body (a join may put both walls on one plane).
fn within(slope: f64, gap: f64, z: [f64; 2], long: f64) -> f64 {
    if gap.abs() <= 1e-5 {
        gap.abs() * long * (1.0 + slope * slope).sqrt() * HIGH.max(z[1] - z[0]) + 1e-8
    } else {
        1e-8
    }
}

/// Where the wedge stands against the plate's height 0 to 5.
const HEIGHTS: [(&str, [f64; 2]); 5] = [
    ("flush", [0.0, HIGH]),
    ("through", [-1.0, 6.0]),
    ("out of the top", [2.0, 6.0]),
    ("inside", [1.0, 4.0]),
    ("on top", [HIGH, 7.0]),
];

fn flat() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn slopes() -> [f64; 2] {
    [0.1584, 15.0_f64.to_radians().tan()]
}

#[test]
fn a_wedge_whose_long_wall_is_the_plates_is_cut_kept_and_joined() {
    let mut failed = Vec::new();
    for slope in slopes() {
        for gap in [-8e-6, 1e-7, 1e-6, 3.5e-6, 8e-6, 9.9e-6, 1.2e-5, 2e-5, 1e-4] {
            for (name, z) in HEIGHTS {
                let p = pair(slope, gap, z, true, &flat());
                let at = format!("slope {slope:.4}, gap {gap:e}, {name}");
                let warned = (3e-6..1e-5).contains(&gap);
                all(&at, &p, within(slope, gap, z, LONG), warned, &mut failed);
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_wedge_along_the_middle_of_a_longer_wall_is_cut_kept_and_joined() {
    let mut failed = Vec::new();
    for slope in slopes() {
        for gap in [-8e-6, 1e-6, 8e-6, 1.2e-5] {
            let z = [0.0, HIGH];
            let p = pair(slope, gap, z, false, &flat());
            let at = format!("slope {slope:.4}, gap {gap:e}, long wall");
            all(
                &at,
                &p,
                within(slope, gap, z, 3.0 * LONG),
                gap == 8e-6,
                &mut failed,
            );
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_shared_wall_turned_far_from_the_origin_or_a_net_answers_alike() {
    let far = Frame::new(
        Point3::new(700.0, -400.0, 300.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, 1.0, -2.0),
    )
    .unwrap();
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let mut failed = Vec::new();
    let (slope, gap) = (0.1584, 8e-6);
    for (name, z) in HEIGHTS {
        let within = within(slope, gap, z, LONG);
        let p = pair(slope, gap, z, true, &far);
        all(&format!("far, {name}"), &p, within, true, &mut failed);
        let mut p = pair(slope, gap, z, true, &flat());
        p.wedge = net(&p.wedge);
        let mut mixed = Vec::new();
        all(
            &format!("wedge a net, {name}"),
            &p,
            within,
            true,
            &mut mixed,
        );
        // The hair of the wedge outside the plate, between a net and a plane, is refused by name.
        mixed.retain(|e| !(e.contains("wedge less plate") && e.ends_with("thinner than it")));
        failed.extend(mixed);
        p.plate = net(&p.plate);
        all(&format!("both nets, {name}"), &p, within, true, &mut failed);
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// How far the bowed plate stands off its straight outline halfway up the bow.
const BOW: f64 = 0.04;

/// The plate's wall touches the wedge's at the wedge's two ends alone and bows up to [`BOW`] away
/// between them, so the wedge's top leaves the plate through a section of its own, up to a quarter
/// of a millimetre from the corner both its ends are beside. The ends' touches must not stand for
/// that section: each operation is right or refused.
#[test]
fn a_wall_that_bows_off_the_wedges_between_its_ends_is_no_shared_wall() {
    let (slope, gap) = (0.1584, 8e-6);
    let mut failed = Vec::new();
    for z in [[1.0, 4.0], [0.0, HIGH]] {
        let mut p = pair(slope, gap, z, true, &flat());
        let foot = -LONG * slope;
        let outline = [
            [-LONG, foot],
            [0.0, 0.0],
            [4.0, 4.0],
            [4.0, 14.0],
            [-14.0, 14.0],
            [-14.0, foot],
        ];
        let doc = Document::default();
        let plate = bowed_prism(&outline, HIGH, (BOW, z), &doc).unwrap();
        p.plate = plate.finish(&doc).unwrap().0;
        // over the heights, (deep - bow)^2 / (2 slope): the bow's own sums in closed form
        let (deep, tall) = (LONG * slope - gap, z[1] - z[0]);
        let (once, twice) = (BOW * 8.0 / 15.0, BOW * BOW * 128.0 / 315.0);
        p.volumes[2] = tall * (deep * deep - 2.0 * deep * once + twice) / (2.0 * slope);
        let at = format!("bowed, {z:?}");
        all(&at, &p, within(slope, gap, z, LONG), false, &mut failed);
    }
    failed.retain(|e| !e.contains(": refused: "));
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
