// Written for solidcorex. Apache-2.0.
//! The concave rounds of the pin's mirrored ring (`a_round_along_a_whole_circle_builds_alike_on_both_ends_of_a_mirrored_ring`,
//! solidcraft#12175) on the pin's own input body, as its test captured it: a ring (radii 17.5
//! and 7.5, z -10 to 10) joined by a tab (x 10 to 60, y -10 to 10, z -5 to 5). The tab's two
//! upright edges at the ring and its four arcs there are rounded at 2. At each of the tab's
//! four corners on the ring an upright round (a cylinder) and an arc round (a torus) turn
//! across the tab's long edge, which is convex: their side rails reach it apart, so the
//! torus is the deeper round, and the cylinder's side rail meets it only past its own end,
//! below the tab, where the rails on the ring cross past their runs too (row PF1602,
//! blend-pt4 slice 1). Before, that turn refused (`blend_corner_solve`, rounds apart).
//!
//! With the tab's four long edges too, the pin's test rounds all ten in one call: the
//! tab's corners on the ring are the pin's concave N x N corners (row PF1712), and the
//! pin test's whole-circle rounds and chamfers then run on that body.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The pin test's input body.
fn ring_and_tab() -> Brep {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join("fillets/bodies/e1a985df38299a25.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

#[test]
fn the_concave_rounds_of_the_mirrored_ring_turn_across_the_tabs_long_edges() {
    let body = ring_and_tab();
    // the tab's edges on the ring's outer cylinder: two upright lines at y = -10 and 10, and
    // the arcs at z = -5 and 5
    let on_ring: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let p = curve.point(interval.evaluate(f64::from(i) / 8.0));
                (scx_num::fmath::hypot(p.x, p.y) - 17.5).abs() < 1e-6
                    && p.x > 0.0
                    && ((p.z.abs() - 5.0).abs() < 1e-6 || (p.y.abs() - 10.0).abs() < 1e-6)
            }),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    assert_eq!(on_ring.len(), 6, "{on_ring:?}");
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: on_ring,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let made = blend(&body, &[ask], &mut cx).unwrap().done.body;
    let report = scx_check::check(&made, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&made, &mut cx, Contacts::Refused).unwrap();
    let v = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the pin's body for the same six rounds (its `blend_ordered`, read by a pin probe)
    assert!((v - 24449.122658698).abs() < 1e-6, "{v}");
}

/// The edges of `body` whose curve lies where `on` says, at nine points along it.
fn edges_where(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (0..=8).all(|i| on(curve.point(interval.evaluate(f64::from(i) / 8.0))))
            }
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect()
}

/// `body` blended at `edges` by `size` and `section`: a valid solid, contract-clean, and its
/// volume.
fn blended(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> (Brep, f64) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let made = blend(body, &[ask], &mut cx).unwrap().done.body;
    let report = scx_check::check(&made, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&made, &mut cx, Contacts::Refused).unwrap();
    let v = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (made, v)
}

/// The pin test's first call (row PF1712): the six edges at the ring and the tab's four long
/// edges rounded at 2 in one call. At each of the tab's four corners on the ring the long
/// edge's convex round meets the two concave rounds there, and every edge at the vertex is
/// rounded: the pin's concave N x N corner (`SmFilletCorner::Create`'s `ConcaveNByN`), which
/// the pin fills with its patch. Here the long edges are rounded first and the concave ball rolls
/// on round them (row PF6656).
fn ring_rounded() -> (Brep, f64) {
    let body = ring_and_tab();
    let mut edges = edges_where(&body, |p| {
        (scx_num::fmath::hypot(p.x, p.y) - 17.5).abs() < 1e-6
            && p.x > 0.0
            && ((p.z.abs() - 5.0).abs() < 1e-6 || (p.y.abs() - 10.0).abs() < 1e-6)
    });
    edges.extend(edges_where(&body, |p| {
        (p.y.abs() - 10.0).abs() < 1e-6 && (p.z.abs() - 5.0).abs() < 1e-6
    }));
    assert_eq!(edges.len(), 10, "{edges:?}");
    blended(
        &body,
        edges,
        Size::Radius(Length::from_mm(2.0)),
        Section::Circle,
    )
}

#[test]
fn the_mirrored_ring_rounds_its_tab_in_one_call() {
    let (made, v) = ring_rounded();
    // the pin's 23 faces, four corner patches among them, less one on each side of the ring: the
    // round there is one face across the ring's seam (row PF7072)
    assert_eq!(made.faces().count(), 21);
    // The rolled ball's volume (rows PF6243, PF6656): the tab's outline with its long edges
    // rounded, over the ring's outer cylinder, and the canal of the ball 2 off both, as a line
    // and a surface integral (Gauss-Legendre, 16 to 40 points agreeing to 1e-13 of it). The
    // pin's body (`blend_ordered`) is 24291.623298279, its corner patches too full
    // (docs/12 `pin-sphere-box-mixed-corner-not-rolled`); scx's patch in one pass was
    // 24290.584859027.
    assert!((v - 24_288.819_661_858_6).abs() < 1e-8, "{v}");
}

/// The pin's `a_round_along_a_whole_circle_builds_alike_on_both_ends_of_a_mirrored_ring`
/// (solidcraft#12175), its second part: on the rounded ring, the ring's outer circle at
/// z = 10 or -10 rounded at r takes off the ring's corner (Pappus: the section
/// `r^2 (1 - pi/4)`, its centroid at `R - r + r / (6 (1 - pi/4))` from the axis), one face
/// more; chamfered at d, the triangle `d^2 / 2` turned at `R - d / 3`.
#[test]
fn a_round_along_a_whole_circle_builds_alike_on_both_ends_of_a_mirrored_ring() {
    let (base, before) = ring_rounded();
    let outer = 17.5;
    let faces = base.faces().count();
    let circle = |z: f64| {
        let e = edges_where(&base, |p| {
            (scx_num::fmath::hypot(p.x, p.y) - outer).abs() < 1e-6 && (p.z - z).abs() < 1e-6
        });
        assert_eq!(e.len(), 1, "{e:?}");
        e
    };
    let rel = |a: f64, b: f64| ((a - b) / b).abs();
    for r in [0.14, 2.0] {
        let corner = 2.0
            * std::f64::consts::PI
            * r
            * r
            * ((outer - r) * (1.0 - std::f64::consts::PI / 4.0) + r / 6.0);
        for z in [10.0, -10.0] {
            let (made, v) = blended(
                &base,
                circle(z),
                Size::Radius(Length::from_mm(r)),
                Section::Circle,
            );
            assert_eq!(made.faces().count(), faces + 1, "r {r} at z {z}");
            assert!(
                rel(v, before - corner) < 1e-9,
                "r {r} at z {z}: {v}, want {}",
                before - corner
            );
        }
    }
    let d = 2.0;
    for z in [10.0, -10.0] {
        let (made, v) = blended(
            &base,
            circle(z),
            Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            Section::Chord,
        );
        assert_eq!(made.faces().count(), faces + 1, "chamfer at z {z}");
        let want = before - std::f64::consts::PI * d * d * (outer - d / 3.0);
        assert!(rel(v, want) < 1e-9, "chamfer at z {z}: {v}, want {want}");
    }
}
