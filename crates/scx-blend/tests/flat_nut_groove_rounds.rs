// Written for solidcorex. Apache-2.0.
//! A hex nut's bottom chamfer groove with one flat (row `PF5403`, from a SolidCraft user's hex
//! nut, reduced to plain values): a cylinder of radius 10 and height 20 on the XY plane, cut
//! to `x <= 9` by a box (the one flat), less the torus of tube 5 about the Z axis at 10. Both
//! of the torus face's rims are rounded at radius `r` in one blend: the rim on the flat and
//! the rim on the cylinder, a tangent chain of three edges.
//!
//! The cylinder's round is an exact torus nearly a whole turn about the axis (from the flat's
//! one end round to its other). Each of the two corners where the rims meet the flat's edge
//! trims its rails; the second corner read the round's rail rebuilt at the first on another
//! turn of the torus, so the round's box spanned several turns and the mitre found its side
//! point on a turn past the box's edge (r 2.5 refused in both modes, r 3 under Sample).
//!
//! **Truth.** No closed form for the rounded groove: the bar is the pin's volume for the same
//! input (solidcore at the comparison pin, 8 faces each), to the rounds' fitting: the body's
//! area times the resolution's approximation tolerance. Each body is Full-check clean with 7
//! faces: the cylinder's round goes on past the torus's seam as one face (row `PF7705`), where
//! the pin splits its own (docs/12 `seam-split-blend-face`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::units::Resolution;

use crate::sc::{area, chain, common, cut, cylinder, edges_at, frame, mm, sound, vol, with_cx};

/// The nut: the cylinder cut to its one flat, less the torus groove.
fn nut() -> Brep {
    let b = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let b = common(
        &b,
        &crate::sc::block([-11.0, -11.0, 0.0], [20.0, 22.0, 20.0]),
    );
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(10.0),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    cut(&b, &torus)
}

/// The groove's two rims rounded at `r` under `proofs`.
fn rounded(r: f64, proofs: Proofs) -> Brep {
    let b = nut();
    // the flat's rim at its middle, `z = sqrt(5^2 - 1^2)`, and the cylinder's opposite it
    let picks = edges_at(&b, &[[9.0, 0.0, 24f64.sqrt()], [-10.0, 0.0, 5.0]]);
    let edges = chain(&b, &picks);
    assert_eq!(edges.len(), 3, "the torus face's rims");
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = scx_blend::BlendAsk {
        edges,
        size: scx_blend::Size::Radius(mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    match scx_blend::blend(&b, &[ask], &mut cx) {
        Ok(d) => d.done.body,
        Err(e) => panic!("r {r} {proofs:?}: refused: {e}"),
    }
}

fn check(r: f64, proofs: Proofs, pin: f64) {
    let out = rounded(r, proofs);
    let case = format!("r {r} {proofs:?}");
    sound(&case, &out);
    assert_eq!(out.faces().count(), 7, "{case}: faces");
    let tol = area(&out) * Resolution::DEFAULT.approx().mm();
    let v = vol(&out);
    assert!(
        (v - pin).abs() <= tol,
        "{case}: volume {v}, pin {pin}, tol {tol}"
    );
}

/// r 2.5: both corners' mitres traced on the round's own turn (the pin: 5179.522166803).
#[test]
fn a_flat_nut_groove_rounds_at_2_5_in_both_modes() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        check(2.5, proofs, 5_179.522_166_803);
    }
}

/// r 3, 3.5 and 4 in both modes (the pin: 5165.879343010, 5151.593097, 5136.839211; row
/// PF5486). The mitre ends on the rails' crossing X, where both rounds are tangent to the
/// flat: a tangent node by construction, which the nets' fits split (their normals 2.9e-7 to
/// 9.2e-6 rad apart there), so their cut passes X 2e-3 to 3.5e-3 mm to the side and runs on
/// along the rails' crossing branch (row PF5456).
/// - Sample: the pin's two-point trace lands on X by the 3D tests.
/// - Prove: the certified intersector's branch misses X, so the march (RD48) follows the cut
///   to within about 0.01 mm of X and closes on it (RD53), turning 0.03 to 0.08 rad there.
///   That close is the nets' split, not a kink of the mitre: the body matches the pin.
#[test]
fn a_flat_nut_groove_rounds_at_3_to_4_in_both_modes() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        check(3.0, proofs, 5_165.879_343_01);
        check(3.5, proofs, 5_151.593_097);
        check(4.0, proofs, 5_136.839_211);
    }
}

/// Row `PF6070`: under Sample no edge of the rounded groove kinks beside its ends. At X the two
/// nets touch, and their fits miss each other there by a hair, so that their crossing turns off
/// onto the rails' branch just before it. The mitre's trace followed that turn: 25 degrees at
/// r 4 and 8 at r 3.5, inside the last 0.02 mm. It keeps the branch it came in on.
#[test]
fn a_flat_nut_groove_s_mitres_run_straight_into_the_rails_crossing() {
    for r in [3.0, 3.5, 4.0] {
        let out = rounded(r, Proofs::Sample);
        for e in out.edges() {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |w: f64| curve.point(interval.min() + interval.length() * w);
            let length: f64 = (0..64)
                .map(|i| at(f64::from(i) / 64.0).distance(at(f64::from(i + 1) / 64.0)))
                .sum();
            // the last 0.03 mm at either end, in 12 chords: a rib there bends under a degree
            let share = (0.03 / length).min(0.5);
            for end in [0.0, 1.0] {
                let w = |i: u32| (end - share * f64::from(i) / 12.0).abs();
                let chords: Vec<_> = (0..12)
                    .map(|i| (at(w(i + 1)) - at(w(i))).normalized().unwrap().as_vec())
                    .collect();
                for a in &chords {
                    for b in &chords {
                        let turn = scx_num::fmath::atan2(a.cross(*b).length(), a.dot(*b));
                        assert!(
                            turn < 3.0_f64.to_radians(),
                            "r {r}, {:?}, end {end}: turns {} degrees",
                            e.id(),
                            turn.to_degrees()
                        );
                    }
                }
            }
        }
    }
}
