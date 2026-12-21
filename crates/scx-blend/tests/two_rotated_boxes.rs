// Written for solidcorex. Apache-2.0.
//! Two 20 mm cubes, the second turned about (-0.2811, 0.6786, 0.6786) through their centre,
//! joined, and the 20 edges between them rounded (rows PF5992, PF5999, Brett's
//! `two_rotated_boxes`).
//!
//! At the exact angle acos((sqrt2 - 1/2)/2) edges of one cube cross edges of the other at 10
//! points. At SolidCraft's rounded 62.7994 deg four of those crossings miss by 2.4e-6 mm, and the
//! turned cube's faces are off square to the fixed cube's by as little: a round between a top
//! face and a turned face then has a section of 90 degrees and 8e-6 of a degree. Its corner
//! fill's side, a circle's arc on the quarter grid of its frame, ran a sliver of 1.45e-7 mm past
//! the quarter joint: a span the curve check reads as an inner pole (`CurveShape:InnerPoles` on
//! four edges at u 0.9999998). The n-sided patch's circle side now takes the sliver into the
//! span beside it (`scx_make`'s `without_end_slivers`).
//!
//! **Reference.** The pin refuses every one of these rounds (a corner of a kind its blends do not
//! take), so the reference is scx's own at the exact angle, where the crossings are exact: 180
//! faces. Turning the cube by `d` (rad) about an axis through its centre moves every point of it
//! by at most `d` times its half diagonal `10 sqrt 3`; the body's area times that is the
//! continuity tolerance the volume is held to (a regression bound: the cube's move alone does not
//! prove the rounds' boundary moves no more).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{area, block, edge_at, mm, union, vol};

/// The turn's axis as SolidCraft's move saved it.
const AXIS: [f64; 3] = [
    -0.281_084_637_714_820_23,
    0.678_598_344_545_847,
    0.678_598_344_545_847,
];

/// acos((sqrt2 - 1/2)/2) in degrees: the angle at which the crossings are exact.
fn exact_deg() -> f64 {
    fmath::acos((2f64.sqrt() - 0.5) / 2.0).to_degrees()
}

/// `v` turned by `deg` about [`AXIS`] (Rodrigues).
fn turn(v: Vec3, deg: f64) -> Vec3 {
    let k = Vec3::new(AXIS[0], AXIS[1], AXIS[2]);
    let k = k * (1.0 / k.length());
    let t = deg.to_radians();
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// The join of the fixed cube and the cube turned by `deg` about (10,10,10).
fn joined(deg: f64) -> Brep {
    let centre = Vec3::new(10.0, 10.0, 10.0);
    let corner = turn(Vec3::new(-10.0, -10.0, -10.0), deg) + centre;
    let f = Frame::new(
        Point3::new(corner.x, corner.y, corner.z),
        turn(Vec3::new(0.0, 0.0, 1.0), deg),
        turn(Vec3::new(1.0, 0.0, 0.0), deg),
    )
    .unwrap();
    let turned = crate::sc::with_cx(|cx| {
        scx_make::block(&f, [mm(20.0), mm(20.0), mm(20.0)], cx)
            .unwrap()
            .body
    });
    union(&turned, &block([0.0; 3], [20.0; 3]))
}

/// The 20 inside edges' midpoints (SolidCraft's picks at 62.7994 deg).
const INSIDE: [[f64; 3]; 20] = [
    [12.928_931, 12.928_930, 20.0],
    [12.928_932, 20.0, 15.000_002],
    [20.0, 12.928_930, 15.000_002],
    [2.928_932, 17.071_070, 20.0],
    [5.857_866, 20.0, 9.999_999],
    [0.0, 14.142_138, 10.000_001],
    [2.928_934, 17.071_068, 0.0],
    [7.071_064, 7.071_069, 20.0],
    [0.0, 7.071_070, 14.999_998],
    [7.071_064, 0.0, 14.999_998],
    [17.071_064, 2.928_930, 20.0],
    [14.142_134, 0.0, 10.0],
    [20.0, 5.857_862, 10.0],
    [17.071_068, 2.928_930, 0.0],
    [12.928_935, 20.0, 5.000_001],
    [20.0, 12.928_930, 5.000_002],
    [12.928_936, 12.928_932, 0.0],
    [0.0, 7.071_068, 4.999_999],
    [7.071_068, 0.0, 4.999_998],
    [7.071_069, 7.071_069, 0.0],
];

/// The 20 inside edges of `b` rounded `r` under `proofs`.
fn round_in(b: &Brep, r: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let edges: Vec<_> = INSIDE.iter().map(|p| edge_at(b, *p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The faces of the exact angle's rounded body (r 1), the reference.
const EXACT_FACES: usize = 180;

/// A rounded body's measures and what its Full check left open.
struct Built {
    vol: f64,
    area: f64,
    faces: usize,
    /// Face pairs whose intersection the check refused (`SsiRefused`, its only undecided kind
    /// allowed): each a pair the check did not decide.
    refused: usize,
    /// Decisions the check made by sampling, not proved (a Sample build lists them).
    sampled: usize,
}

/// The rounded body at `off` degrees from the exact angle. Its full check is a solid with no
/// defect listed; what it leaves open is counted, not asserted away: undecided face pairs whose
/// intersection was refused (`SsiRefused`, left at the exact angle too; any other undecided
/// kind is new and fails here), and decisions made by sampling (none under Prove). Such a
/// report is sound as far as it decides, not a fully decided one (that has both counts 0).
fn rounded(off: f64, r: f64, proofs: Proofs) -> Built {
    let b = joined(exact_deg() + off);
    let x = round_in(&b, r, proofs).unwrap_or_else(|e| panic!("off {off:e}: {e}"));
    let report = crate::sc::with_cx(|cx| scx_check::check(&x, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "off {off:e} r {r}: {:?}",
        report.list
    );
    for u in &report.undecided {
        assert!(
            matches!(u, Undecided::SsiRefused { .. }),
            "off {off:e} r {r}: {u:?}"
        );
    }
    if proofs == Proofs::Prove {
        assert!(
            report.unchecked.is_empty(),
            "off {off:e} r {r}: unchecked {:?}",
            report.unchecked
        );
    }
    Built {
        vol: vol(&x),
        area: area(&x),
        faces: x.faces().count(),
        refused: report.undecided.len(),
        sampled: report.unchecked.len(),
    }
}

/// The volume at `off` within the continuity tolerance of the exact angle's `at0`, and the
/// reference's faces. A continuity check, not a proof: the turn moves the cube's points by at
/// most `10 sqrt 3 |off|`, and the body's area times that bounds the volume's move only if the
/// rounds' boundary moves no more, which nothing here proves.
fn continuous(off: f64, at0: &Built, at: &Built) {
    let moved = 10.0 * 3f64.sqrt() * off.abs().to_radians();
    assert!(
        (at.vol - at0.vol).abs() <= at0.area * moved,
        "off {off:e}: volume {} against {} (tolerance {})",
        at.vol,
        at0.vol,
        at0.area * moved
    );
    assert_eq!(at.faces, EXACT_FACES, "off {off:e}: faces");
}

/// Row `PF5992`: the 20 inside rounds at the exact angle (r 1: the reference's 180 faces) and at
/// SolidCraft's 62.7994 deg (2.96e-5 deg short of it; `ui_inside_fillet_0.5`, `_1`) at r 0.5 and
/// 1 under both proof modes build with no defect; at r 1 the same faces as the exact angle's and
/// a volume within the continuity tolerance of its.
#[test]
fn solidcraft_s_inside_rounds_at_its_rounded_angle_build_sound() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    assert_eq!(at0.faces, EXACT_FACES, "the exact angle's faces");
    let off = 62.7994 - exact_deg();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let _ = rounded(off, 0.5, proofs);
        continuous(off, &at0, &rounded(off, 1.0, proofs));
    }
}

/// Row `PF5992`: the rounds (r 1) at 1e-6 and 1e-5 deg either side of the exact angle build with
/// no defect, the reference's faces and a volume within the continuity tolerance of its.
#[test]
#[ignore = "about 80 s in a debug build (five blends and their Full checks): CI's slow tier"]
fn the_inside_rounds_near_the_exact_angle_build_sound_and_continuous() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    for off in [1e-6, -1e-6, 1e-5, -1e-5] {
        continuous(off, &at0, &rounded(off, 1.0, Proofs::Sample));
    }
}

/// Row `PF5999`: at 1e-4 deg either side of the exact angle the crossings miss by 8e-6 mm and the
/// join merges each pair into one vertex up to 6.9e-6 mm off the edges' lines. The setback corner
/// there took its sections' feet and its sharp edges' lines through the vertex, so a section's
/// arc left its round's cylinder by as much (refused, "a rib has no closed-form pcurve"); they now
/// stand on the edges' own lines. Each side, on its own against the exact angle's build: the
/// rounds (r 1) are a solid with no defect listed and the exact angle's 180 faces, and the volume
/// is within the continuity tolerance of the exact angle's (about 0.09 mm³ at 1e-4 deg: a
/// continuity check, not a proof). The Full report is not fully decided, here as at the exact
/// angle: refused face pairs and sampled decisions stay open, counted apart and no more than
/// there.
#[test]
fn the_inside_rounds_a_ten_thousandth_of_a_degree_off_build_sound() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    for off in [1e-4, -1e-4] {
        let at = rounded(off, 1.0, Proofs::Sample);
        continuous(off, &at0, &at);
        // what the check leaves open is no more than at the exact angle (there 13 refused
        // pairs and 3 sampled decisions; here 11 and 3): sound as far as it decides, not a
        // fully decided report
        assert!(
            at.refused <= at0.refused && at.sampled <= at0.sampled,
            "off {off:e}: open {} refused, {} sampled; the exact angle's {} and {}",
            at.refused,
            at.sampled,
            at0.refused,
            at0.sampled
        );
    }
}
