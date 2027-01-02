// Written for solidcorex. Apache-2.0.
//! Row `PF1971` (from PR #1 by `@AlexMitchellMus`): a mitre asked of two smooth-section
//! rounds at a turn is built as a mitre, the two nets' rib, not a setback fill.
//!
//! The block `[-20, 20]^3`, its top edges along x at `y = 20` and along y at `x = 20`
//! rounded `r = 2` with `TurnChoice::Mitre`, the upright edge at `(20, 20)` left sharp. The
//! mitre is the block less both rounds' regions, each cut on the plane `x = y` bisecting the
//! turn. A region whose section has area `A` and first moment `A s` about its wall
//! (`s`, its centroid's distance from the wall) runs `40 - s` on average from the far face
//! to the bisector, so the mitre removes, in closed form, `2 A (40 - s)`.
//!
//! - Circle: `A = (1 - pi/4) r^2`, `s = r (10 - 3 pi) / (12 - 3 pi)`.
//! - G2, `Fullness::EqualArea`: the same `A` (the fullness's definition); `s` is the
//!   section's own, read from the one round alone (its removed volume `40 A` and the
//!   centroid of what it removes).
//!
//! The pin refuses the G2 turn (`Blend::Curvature`, `Turn::Mitre` or `Auto`: `NotSolid`,
//! probe at 303f928276) and builds the circle's at the closed form, 67.905624994.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, InsertError, Order2Fill, SetBack, Size, TurnChoice, blend_with,
};
use scx_bodyq::{ContinuityTolerances, Order, continuity};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_taper::{Span, Taper, extrude};
use scx_testkit::bodies::made;

const R: f64 = 2.0;

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

fn block() -> Brep {
    let frame = Frame::new(
        Point3::new(-20.0, -20.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [Length::from_mm(40.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

/// Rounds `section` of radius `R` on the top edges through `mids`, a sound solid.
fn run(body: &Brep, mids: &[Point3], section: Section, turn: TurnChoice) -> Blended {
    let asks: Vec<BlendAsk> = mids
        .iter()
        .map(|&q| BlendAsk {
            edges: vec![edge_at(body, q)],
            size: Size::Radius(Length::from_mm(R)),
            section,
        })
        .collect();
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(body, &asks, &opts, &mut cx).unwrap();
    let report = scx_check::check(&got.done.body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    got
}

/// The volume and the first moment's y about the origin.
fn moments(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.first.y)
}

const ALONG_X: Point3 = Point3::new(0.0, 20.0, 20.0);
const ALONG_Y: Point3 = Point3::new(20.0, 0.0, 20.0);

/// `(A, s)` of `section`'s region, from the round along x alone.
fn section_of(section: Section) -> (f64, f64) {
    let b = block();
    let (v0, y0) = moments(&b);
    let (v1, y1) = moments(&run(&b, &[ALONG_X], section, TurnChoice::Mitre).done.body);
    let removed = v0 - v1;
    (removed / 40.0, 20.0 - (y0 - y1) / removed)
}

fn mitre_removes(section: Section) -> (f64, Blended) {
    let b = block();
    let (v0, _) = moments(&b);
    let got = run(&b, &[ALONG_X, ALONG_Y], section, TurnChoice::Mitre);
    (v0 - moments(&got.done.body).0, got)
}

#[test]
fn a_circle_mitre_is_the_closed_form() {
    let a = (1.0 - PI / 4.0) * R * R;
    let s = R * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let (a1, s1) = section_of(Section::Circle);
    assert!((a1 - a).abs() < 1e-9 && (s1 - s).abs() < 1e-9, "{a1} {s1}");
    let (removed, got) = mitre_removes(Section::Circle);
    assert!((removed - 2.0 * a * (40.0 - s)).abs() < 1e-8, "{removed}");
    assert!((removed - 67.905_624_994).abs() < 1e-8, "the pin's");
    assert!(got.fills().is_empty());
}

/// The mitre asked is built: no fill, the two rounds and the block's six faces, at the
/// closed form; every rail of the two rounds is G2 (a micron, a micro-radian, a curvature
/// jump of 1e-6 per mm).
#[test]
fn a_g2_mitre_asked_is_the_closed_form_and_g2_on_its_rails() {
    let (a, s) = section_of(G2);
    assert!(
        (a - (1.0 - PI / 4.0) * R * R).abs() < 1e-9,
        "equal area: {a}"
    );
    let (removed, got) = mitre_removes(G2);
    assert!(
        (removed - 2.0 * a * (40.0 - s)).abs() < 1e-8,
        "{removed} {a} {s}"
    );
    assert!(got.fills().is_empty());
    let b = &got.done.body;
    assert_eq!(b.faces().count(), 8);
    let tol = ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let made: Vec<_> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut rails = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) || !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(b, e.id(), &tol, &mut Budget::new(10_000_000), &Stop::new()).unwrap();
        // the mitre rib and the far ends are creases
        if c.measured[1].bracket.lo > 1e-3 {
            continue;
        }
        assert!(c.proved >= Some(Order::G2), "{}: {c:?}", e.id());
        rails += 1;
    }
    assert_eq!(rails, 4);
}

/// `TurnChoice::Auto` at a turn of G2 rounds is the mitre too (PF1969): the swept turn takes
/// no smooth section and the setback fill there is tangent only, so Auto builds the same
/// mitre, no fill, to the bit. It was the n-sided setback fill (removing 72.610346321 with 4
/// fill faces), G1 at a seam with a curvature jump of 3.35/mm under a G2 ask.
#[test]
fn a_g2_turn_left_to_auto_is_the_mitre() {
    let (asked, _) = mitre_removes(G2);
    let b = block();
    let (v0, _) = moments(&b);
    let got = run(&b, &[ALONG_X, ALONG_Y], G2, TurnChoice::Auto);
    assert!(got.fills().is_empty());
    assert_eq!(got.done.body.faces().count(), 8);
    let removed = v0 - moments(&got.done.body).0;
    assert!((removed - asked).abs() < 1e-12, "{removed} {asked}");
}

/// A setback asked at a turn of G2 rounds has no route that keeps their order (the mitre
/// sets nothing back, and the fill is tangent only): refused, naming the setback corner, as
/// the pin refuses it (`CornerRefused`, probe at 303f928276), never filled G1 (PF1969).
#[test]
fn a_setback_asked_at_a_g2_turn_is_refused() {
    let b = block();
    let x = edge_at(&b, ALONG_X);
    let y = edge_at(&b, ALONG_Y);
    let asks: Vec<BlendAsk> = [x, y]
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(R)),
            section: G2,
        })
        .to_vec();
    for turn in [TurnChoice::Mitre, TurnChoice::Auto] {
        let opts = BlendOptions {
            turn,
            setbacks: vec![SetBack {
                edge: x,
                vertex: None,
                distance: Length::from_mm(3.0),
            }],
            ..BlendOptions::default()
        };
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let err = blend_with(&b, &asks, &opts, &mut cx).unwrap_err();
        assert!(
            matches!(err, InsertError::ViaSetback { .. }),
            "{turn:?}: {err:?}"
        );
    }
}

/// The pin's `curvature_rounds_of_drafted_walls_that_turn_mitre_section_by_section` (#36224):
/// a block 40 wide whose front turns by `turn` degrees at `x = 0`, its walls square or drafted
/// 5 degrees either way, the two edges of its foot along the front rounded in one call. The
/// walls lean on the foot's face by one angle, so the mitre is built section by section (row
/// `PF8641`). The block is its own mirror image in `x = 0`, so what is taken off has its
/// centroid there; each G2 section takes off the circle's area, so the volume taken off is the
/// circle rounds' within their sections' centroids' shift.
#[test]
fn g2_rounds_of_walls_that_turn_and_lean_alike_mitre() {
    for turn in [1.0_f64, 10.0, 45.0, 90.0] {
        for draft in [-5.0_f64, 0.0, 5.0] {
            let h = 20.0 * scx_num::fmath::tan(0.5 * turn.to_radians());
            let at = [
                [0.0, 0.0],
                [20.0, h],
                [20.0, 40.0],
                [-20.0, 40.0],
                [-20.0, h],
            ]
            .map(|[x, y]| Point2::new(x, y));
            let sides = (0..5).map(|i| Segment::line(at[i], at[(i + 1) % 5]));
            let doc = Document::default();
            let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
            let body = extrude(
                &region,
                &Frame::WORLD,
                Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
                Taper::new(draft.to_radians(), Corner::Extend),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let mids = [10.0, -10.0].map(|x| Point3::new(x, 0.5 * h, 0.0));
            let before = moment_x(&body);
            let taken = |section, mids: &[Point3]| {
                let what = format!("turn {turn} draft {draft} {section}");
                let got = run(&body, mids, section, TurnChoice::Auto).done.body;
                assert_eq!(got.faces().count(), 9, "{what}");
                let after = moment_x(&got);
                assert!((before.1 - after.1).abs() < 1e-5, "{what}: {after:?}");
                before.0 - after.0
            };
            let round = taken(Section::Circle, &mids);
            for mids in [mids, [mids[1], mids[0]]] {
                let g2 = taken(G2, &mids);
                assert!(
                    (g2 - round).abs() <= 5e-3 * round,
                    "turn {turn} draft {draft}: {g2} against {round}"
                );
            }
        }
    }
}

/// The volume and the first moment's x about the origin.
fn moment_x(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.first.x)
}

const G2_UNIMODAL: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

const G3: Section = Section::Smooth {
    order: SmoothOrder::G3,
    fullness: Fullness::EqualArea,
};

fn run_spec(body: &Brep, specs: &[(Point3, f64, Section)], opts: &BlendOptions) -> Blended {
    let asks: Vec<BlendAsk> = specs
        .iter()
        .map(|&(q, r, section)| BlendAsk {
            edges: vec![edge_at(body, q)],
            size: Size::Radius(Length::from_mm(r)),
            section,
        })
        .collect();
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(body, &asks, opts, &mut cx).unwrap();
    let report = scx_check::check(&got.done.body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
    got
}

fn assert_rails_proved_g2(got: &Blended, expected_rails: usize) {
    let tol = ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let b = &got.done.body;
    let made: Vec<_> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut rails = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) || !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(b, e.id(), &tol, &mut Budget::new(10_000_000), &Stop::new()).unwrap();
        // Mitre rib, side cut, and far ends are creases.
        if c.measured[1].bracket.lo > 1e-3 {
            continue;
        }
        assert!(c.proved >= Some(Order::G2), "{}: {c:?}", e.id());
        rails += 1;
    }
    assert_eq!(rails, expected_rails);
}

fn user_tower() -> Brep {
    let doc = Document::default();
    let base_frame = Frame::new(
        Point3::new(-20.0, -20.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let base = made::block(&base_frame, [Length::from_mm(40.0); 3], &doc)
        .unwrap()
        .body;
    let tower_frame = Frame::new(
        Point3::new(-10.0, -10.0, -3.4),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let top = made::block(
        &tower_frame,
        [
            Length::from_mm(20.0),
            Length::from_mm(20.0),
            Length::from_mm(40.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

#[test]
fn unequal_radius_g2_convex_turns_are_clean_and_g2_on_all_rails() {
    let b = block();
    let opts = BlendOptions::default();
    for (rx, ry) in [(1.0, 2.0), (2.0, 1.0), (4.5, 2.0), (1.0, 4.0), (2.0, 3.0)] {
        let got = run_spec(&b, &[(ALONG_X, rx, G2), (ALONG_Y, ry, G2)], &opts);
        assert!(got.fills().is_empty(), "({rx}, {ry}): unexpected fills");
        assert_eq!(got.done.body.faces().count(), 8, "({rx}, {ry})");
        assert_rails_proved_g2(&got, 4);
    }
}

#[test]
fn unequal_radius_g2_concave_turn_on_stepped_tower_is_clean() {
    let b = user_tower();
    let opts = BlendOptions::default();
    let got = run_spec(
        &b,
        &[
            (Point3::new(0.0, -10.0, 20.0), 1.0, G2),
            (Point3::new(10.0, 0.0, 20.0), 2.0, G2),
        ],
        &opts,
    );
    assert!(got.fills().is_empty());
}

#[test]
fn mixed_order_g2_and_g3_unequal_turn_is_clean() {
    let b = block();
    let opts = BlendOptions::default();
    let got = run_spec(&b, &[(ALONG_X, 1.0, G2), (ALONG_Y, 2.0, G3)], &opts);
    assert!(got.fills().is_empty());
    assert_eq!(got.done.body.faces().count(), 8);
    // All 4 support rails must achieve at least G2, and the 2 rails of the G3 round
    // must achieve G3 (the mitre rib and far ends are creases and are skipped).
    let tol = ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-5,
        curvature_accel: 1e-5,
    };
    let body = &got.done.body;
    let made: Vec<_> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut g2_rails = 0;
    let mut g3_rails = 0;
    for e in body.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) || !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(
            body,
            e.id(),
            &tol,
            &mut Budget::new(10_000_000),
            &Stop::new(),
        )
        .unwrap();
        if c.measured[1].bracket.lo > 1e-3 {
            continue;
        }
        assert!(c.proved >= Some(Order::G2), "{}: {c:?}", e.id());
        g2_rails += 1;
        if c.proved >= Some(Order::G3) {
            g3_rails += 1;
        }
    }
    assert_eq!(g2_rails, 4, "expected 4 G2+ support rails");
    assert!(
        g3_rails >= 2,
        "expected at least 2 G3 support rails on the G3 round, got {g3_rails}"
    );
}

#[test]
fn user_seven_edge_tower_unimodal_g2_is_clean() {
    let b = user_tower();
    let opts = BlendOptions {
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let specs = [
        (Point3::new(0.0, -20.0, 20.0), 4.5, G2_UNIMODAL),
        (Point3::new(0.0, -10.0, 20.0), 1.0, G2_UNIMODAL),
        (Point3::new(10.0, 0.0, 20.0), 2.0, G2_UNIMODAL),
        (Point3::new(10.0, -10.0, 28.3), 1.0, G2_UNIMODAL),
        (Point3::new(20.0, 0.0, 20.0), 2.0, G2_UNIMODAL),
        (Point3::new(20.0, -20.0, 0.0), 2.0, G2_UNIMODAL),
        (Point3::new(10.0, 0.0, 36.6), 2.0, G2_UNIMODAL),
    ];
    let _got = run_spec(&b, &specs, &opts);
}
