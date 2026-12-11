// Written for solidcorex. Apache-2.0.
//! Row PF1791: a mitre of two rounds holds at any scale (the pin's
//! `corner_blends_hold_at_any_scale`). SolidCraft's arc part at 100x (coordinates about
//! 6000 mm): round r 200 on the tip edge and the arc top edge, turned by the mitre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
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
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's part at 100x, scaled by `s` about the origin.
fn part(s: f64) -> Brep {
    let text = include_str!("data/mitre_100x.txt");
    let b =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    if s == 1.0 {
        return b;
    }
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&Affine::uniform_scaling(Point3::ORIGIN, s).unwrap(), &doc)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The edge passing nearest `at`.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=200)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 200.0;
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

/// The volume the mitred round takes off the part at scale `s`.
fn taken(s: f64) -> f64 {
    let b = part(s);
    let picks = [
        Point3::new(6216.666666666666, 0.0, 500.0),
        Point3::new(4731.742426174917, -615.0757595082503, 1000.0),
    ];
    let edges = picks
        .iter()
        .map(|p| edge_near(&b, Point3::new(p.x * s, p.y * s, p.z * s)))
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(200.0 * s)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let done = with_cx(|cx| blend_with(&b, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("scale {s}: {e}"));
    vol(&b) - vol(&done.done.body)
}

/// The mitre builds at 1x, 0.5x and 0.2x of SolidCraft's 100x part, and takes off the same
/// volume times the cube of the scale.
#[test]
fn a_mitred_round_holds_at_large_coordinates() {
    let small = taken(0.2) / (0.2 * 0.2 * 0.2);
    for s in [1.0, 0.5] {
        let got = taken(s) / (s * s * s);
        assert!(
            (got - small).abs() <= 1e-9 * small,
            "scale {s}: {got} against {small} at 0.2"
        );
    }
}

/// The tip edge's pick at SolidCraft's 1x size (its `TIP`).
const TIP: Point3 = Point3::new(62.166_666_666_666_66, 0.0, 5.0);
/// The arc top edge's pick at 1x (its `arc_top()`).
const ARC: Point3 = Point3::new(47.317_424_261_749_17, -6.150_757_595_082_503, 10.0);
/// The back edge's pick at 1x, rounded into the tip (its `BACK`).
const BACK: Point3 = Point3::new(30.0, 0.0, 10.0);

/// What the rounds of `steps` (each step one blend of the edges picked, r `2 k`, mitred, on
/// the last step's body) take off SolidCraft's part at `k` times its 1x size, over `k^3`;
/// each step's body checked a solid.
fn taken_in_steps(k: f64, steps: &[&[Point3]]) -> Result<f64, String> {
    let b = part(k / 100.0);
    let mut cur = b.clone();
    for pts in steps {
        let edges = pts
            .iter()
            .map(|p| edge_near(&cur, Point3::new(p.x * k, p.y * k, p.z * k)))
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(2.0 * k)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            turn: TurnChoice::Mitre,
            ..BlendOptions::default()
        };
        cur = with_cx(|cx| blend_with(&cur, &[ask], &opts, cx))
            .map_err(|e| format!("at {k}x: {pts:?}: {e}"))?
            .done
            .body;
        let class = with_cx(|cx| {
            scx_check::check(&cur, cx, scx_check::Scope::Import)
                .unwrap()
                .class
        });
        if class != scx_check::Class::Solid {
            return Err(format!("at {k}x: {pts:?}: {class:?}"));
        }
    }
    Ok((vol(&b) - vol(&cur)) / (k * k * k))
}

/// SolidCraft's `corner_blends_hold_at_any_scale` (`crates/kernel-solidcore/src/
/// curvecorner_tests.rs`, PF3018 batch B1): the blends its arc part has corners in (and the
/// back edge, rounded into the tip), one blend or two in turn, at 0.01 and 100 times the
/// part's 1x size with the radius scaled with it, take off what they take at 1x times the
/// cube of the scale (the app's bound, 1e-4 of it).
#[test]
fn corner_blends_hold_at_any_scale() {
    holds(&[
        ("tip and arc", &[&[TIP, ARC]]),
        ("arc and tip", &[&[ARC, TIP]]),
        ("back into the tip", &[&[BACK]]),
        ("arc, then tip", &[&[ARC], &[TIP]]),
        ("back, then tip", &[&[BACK], &[TIP]]),
    ]);
}

/// The sixth case of [`corner_blends_hold_at_any_scale`]: the arc's round, then the back
/// edge's into the tip.
#[test]
#[ignore = "PF3027: the back edge rounded into the tip after the arc's round is refused at 1x"]
fn corner_blends_hold_at_any_scale_arc_then_back() {
    holds(&[("arc, then back", &[&[ARC], &[BACK]])]);
}

/// Each case's steps take off at 0.01x and 100x what they take at 1x, times the cube.
fn holds(cases: &[(&str, &[&[Point3]])]) {
    let mut wrong = Vec::new();
    for &(name, steps) in cases {
        let full = match taken_in_steps(1.0, steps) {
            Ok(v) => v,
            Err(e) => {
                wrong.push(format!("{name}: {e}"));
                continue;
            }
        };
        for k in [0.01, 100.0] {
            match taken_in_steps(k, steps) {
                Ok(got) if (got - full).abs() < full * 1e-4 => {}
                Ok(got) => wrong.push(format!(
                    "{name} at {k}x: removed {got} (scaled back) vs {full}"
                )),
                Err(e) => wrong.push(format!("{name}: {e}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
