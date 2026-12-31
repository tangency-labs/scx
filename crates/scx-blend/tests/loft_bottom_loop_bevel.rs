// Written for solidcorex. Apache-2.0.
//! Pin #31415 (#31041, row PF4327): the two-arc bottom loop of a smooth three-section loft
//! through overlapping two-circle outlines chamfers and rounds at every size across both
//! concave corners where the arcs meet: direct mitres, narrow bevel-gap patches and wide
//! ones. The pin's `issue_31041_chamfer_loft_bottom_loop_concave_corners`, its bounds kept:
//! each result is one sound solid, its removed volume within the leading-order closed form's
//! band, and the volume falls as the size grows. Row `PF4342` builds the rounds: at every
//! size here the pin's bevel gap is thinner than the resolution and goes (option A), so the
//! rounds also check its warning and record, and their volumes against the pin's. Row
//! `PF4424`: the chamfers of 0.01 to 0.03, whose corners are direct mitres, build under Sample
//! by the pin's two-point trace (`MitreTwoPointTrace`); Prove refuses them (`Untraced`) since
//! MS1's mitre measure. The wider chamfers build, but the Full check's intersector stalls at
//! the concave corners (row `PF4467`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::op::{Removal, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_planar::Segment;
use scx_surface::blend::Section as Cross;

use crate::sc::{arc, edges_at, frame, sound, with_cx};

/// Where the two circles of the outline cross, at scale 1: x and the angles from each
/// circle's centre (the big one's about the origin, the small one's about (4, 0)).
fn crossing() -> (f64, f64, f64) {
    let x = 112.25 / 8.0;
    let y = (20.5_f64 * 20.5 - x * x).sqrt();
    (x, fmath::atan2(y, x), fmath::atan2(y, x - 4.0))
}

/// The outline at scale `s`: the big circle's arc of radius 20.5 about the origin outside
/// the small one's, and the small circle's arc of radius 18 about (4, 0) outside the big one.
fn outline(s: f64) -> Vec<Segment> {
    let (_, big, small) = crossing();
    vec![
        arc([0.0, 0.0], 20.5 * s, big, TAU - 2.0 * big),
        arc([4.0 * s, 0.0], 18.0 * s, -small, 2.0 * small),
    ]
}

/// The pin's band: the loft through the outline at scales 0.985, 1 and 0.975 at heights 0,
/// 3.2 and 7.
fn band() -> Brep {
    let s: Vec<Section> = [(0.985, 0.0), (1.0, 3.2), (0.975, 7.0)]
        .into_iter()
        .map(|(s, z)| {
            Section::new(
                frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                outline(s),
            )
        })
        .collect();
    with_cx(|cx| {
        loft(&s, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

/// A volume good to a part in 10^9 (the loft's walls are splines).
fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

const S0: f64 = 0.985;

/// The bottom loop's two arcs, picked at their far sides.
fn bottom(b: &Brep) -> Vec<EdgeId> {
    edges_at(b, &[[-20.5 * S0, 0.0, 0.0], [22.0 * S0, 0.0, 0.0]])
}

/// The bottom loop's length at z = 0.
fn perimeter() -> f64 {
    let (_, big, small) = crossing();
    20.5 * S0 * (TAU - 2.0 * big) + 18.0 * S0 * (2.0 * small)
}

/// The equal chamfer of `edges` at `d` under `proofs`.
fn chamfered(b: &Brep, edges: &[EdgeId], d: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Cross::Chord,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The pin's chamfers at every size, under Sample: each one solid, its removed volume within
/// 15% of the leading-order equal chamfer's `d²/2` along the loop (the wall meets the base at
/// about 102 degrees, sin 0.98), the volume falling as the size grows. Row `PF4424`: the
/// chamfers whose corners are direct mitres (0.01 to 0.03) build by the pin's two-point
/// trace (`MitreTwoPointTrace`) and are sound; Prove refuses them, no certified trace of the
/// mitre yet. From 0.05 the Full check finds nothing, but its faces-crossing search stalls
/// at the concave corners' face pairs (row `PF4467`, tier X: the pin's check never asks), so
/// those sizes allow undecided pairs.
#[test]
fn the_bottom_loop_of_a_two_circle_loft_chamfers_at_every_size() {
    let body = band();
    sound("band", &body);
    let base = volume(&body);
    let edges = bottom(&body);
    assert_eq!(edges.len(), 2);
    let mut last: Option<f64> = None;
    for d in [
        0.01, 0.02, 0.03, 0.05, 0.08, 0.09, 0.1, 0.12, 0.15, 0.17, 0.18, 0.2, 0.25, 0.35,
    ] {
        let c = chamfered(&body, &edges, d, Proofs::Sample)
            .unwrap_or_else(|e| panic!("chamfer {d}: {e:?}"));
        if d <= 0.03 {
            sound(&format!("chamfer {d}"), &c);
        } else {
            // PF4467: undecided pairs allowed, no findings
            let report = with_cx(|cx| scx_check::check(&c, cx, Scope::Full).unwrap());
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "chamfer {d}: {report:?}"
            );
        }
        let v = volume(&c);
        let removed = base - v;
        let approx = 0.5 * d * d * perimeter();
        assert!(
            removed > 0.85 * approx && removed < 1.15 * approx,
            "chamfer {d}: removed {removed} against {approx}"
        );
        if let Some(prev) = last {
            assert!(v < prev, "chamfer {d}: {v} not below {prev}");
        }
        last = Some(v);
    }
    let err = chamfered(&body, &edges, 0.01, Proofs::Prove).unwrap_err();
    assert!(
        matches!(err, InsertError::Mitre { .. }),
        "Prove waits on Owed::MitreTwoPointTrace (238), the mitre certified: {err:?}"
    );
}

/// The pin's volumes of the rounds (its `issue_31041_chamfer_loft_bottom_loop_concave_corners`
/// rounds, all fixes on, `volume(1e-9)`), read off a probe of pin 22ba5d37ce; its band's
/// volume is 9349.92187797994, as scx's.
const PIN_ROUNDS: [(f64, f64); 4] = [
    (0.05, 9_349.879_197_967_039),
    (0.1, 9_349.750_484_039_396),
    (0.2, 9_349.230_834_784_49),
    (0.35, 9_347.779_840_942_721),
];

/// The pin's rounds: the removed volume within 20% of the leading-order round's
/// `r² (cot(α/2) - (π - α)/2)` along the loop, `α` the wall's angle to the base,
/// `π/2 + atan 0.192` (the wall's flare at z = 0).
#[test]
fn the_bottom_loop_of_a_two_circle_loft_rounds_at_every_size() {
    let body = band();
    let base = volume(&body);
    let edges = bottom(&body);
    let alpha = FRAC_PI_2 + fmath::atan(0.192);
    let per = 1.0 / fmath::tan(0.5 * alpha) - 0.5 * (PI - alpha);
    let mut last: Option<f64> = None;
    for r in [0.05, 0.1, 0.2, 0.35] {
        let done = with_cx(|cx| {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(Length::from_mm(r)),
                section: Cross::Circle,
            };
            blend(&body, &[ask], cx)
        })
        .unwrap_or_else(|e| panic!("round {r}: {e:?}"));
        let c = done.done.body;
        sound(&format!("round {r}"), &c);
        // row `PF4342` option A: at these sizes the pin's bevel gap is thinner than the
        // resolution (its run-on past the sharp edge 1e-6 to 4e-6 mm); it goes, named on the
        // wall it would have split, and its record bounds the volume it moved by its area
        // times the resolution, far under the volume's accuracy here
        let gone: Vec<_> = done
            .done
            .report
            .warnings
            .iter()
            .filter(|w| {
                w.kind
                    == WarningKind::FeatureRemoved {
                        how: Removal::Collapsed,
                    }
            })
            .collect();
        let records: Vec<_> = c
            .removed()
            .iter()
            .filter(|x| x.how == Removal::Collapsed)
            .collect();
        assert!(!gone.is_empty(), "round {r}: the gap gone is named");
        assert!(gone.iter().all(|w| matches!(w.entity, Entity::Face(_))));
        assert_eq!(
            gone.is_empty(),
            records.is_empty(),
            "round {r}: one record per gap gone"
        );
        let bound: f64 = records.iter().map(|x| x.bound).sum();
        assert!(bound < 1e-12, "round {r}: the gaps' volume bound {bound}");
        let v = volume(&c);
        let removed = base - v;
        // the pin's volume, which builds the gap (a sliver): within the zone's volume effect
        // over the round's faces (their area, under the loop's length times the quarter
        // circle's, times the zone)
        let pin = PIN_ROUNDS
            .iter()
            .find(|(size, _)| *size == r)
            .map(|(_, v)| *v)
            .unwrap();
        let effect = perimeter() * FRAC_PI_2 * r * 1e-5;
        assert!(
            (v - pin).abs() < effect,
            "round {r}: volume {v} against the pin's {pin} (within {effect})"
        );
        let approx = r * r * per * perimeter();
        assert!(
            removed > 0.8 * approx && removed < 1.2 * approx,
            "round {r}: removed {removed} against {approx}"
        );
        if let Some(prev) = last {
            assert!(v < prev, "round {r}: {v} not below {prev}");
        }
        last = Some(v);
    }
}
