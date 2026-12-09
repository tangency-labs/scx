// Written for solidcorex. Apache-2.0.
//! A 60 x 40 x 20 box rounded r = 4 at x = 2000 builds as at x = 0: sound, the same counts,
//! the same volume and edge accuracies no worse than twice in place (the pin's
//! `far_origin_fillet_auto_box_matches_origin_geometry` and
//! `far_origin_fillet_session_auto_matches_origin_geometry`, #23575 / #22467). The pin centres
//! its rational enclosures far from the origin there; scx encloses about the piece middle
//! always, so these hold with no change.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The 60 x 40 x 20 box with its corner at `(x0, 0, 0)`.
fn block(x0: f64) -> Brep {
    let frame = Frame::new(
        p(x0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [60.0, 40.0, 20.0].map(Length::from_mm);
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval }
                if (curve.point(interval.mid()) - q).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// 11 of the 12 edge middles of the box at `x0`: the upright edge at `(x0, 0)` is left sharp,
/// so two corners have two rounds (a turn) and six have three (a ball).
fn eleven(x0: f64) -> Vec<Point3> {
    [
        [30.0, 0.0, 20.0],
        [60.0, 20.0, 20.0],
        [30.0, 40.0, 20.0],
        [0.0, 20.0, 20.0],
        [30.0, 0.0, 0.0],
        [60.0, 20.0, 0.0],
        [30.0, 40.0, 0.0],
        [0.0, 20.0, 0.0],
        [60.0, 0.0, 10.0],
        [60.0, 40.0, 10.0],
        [0.0, 40.0, 10.0],
    ]
    .iter()
    .map(|q| p(x0 + q[0], q[1], q[2]))
    .collect()
}

/// The two edges at the top of the box's front right corner.
fn two(x0: f64) -> Vec<Point3> {
    vec![p(x0 + 30.0, 0.0, 20.0), p(x0 + 60.0, 20.0, 20.0)]
}

/// The box at `x0` with the edges `at` (all 12 for `None`) rounded r = 4, the default
/// (automatic) turns.
fn rounded(x0: f64, at: Option<Vec<Point3>>) -> Brep {
    let body = block(x0);
    let edges = match at {
        Some(at) => at.into_iter().map(|q| edge_at(&body, q)).collect(),
        None => body.edges().map(scx_brep::Edge::id).collect(),
    };
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    cx_run(|cx| blend_with(&body, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, acc, &mut s, &mut u, &stop).unwrap().value
}

/// The largest accuracy any edge records (none: exact).
fn worst_edge(b: &Brep) -> f64 {
    b.edges()
        .filter_map(|e| e.accuracy().map(|a| a.acc.length().mm()))
        .fold(0.0, f64::max)
}

/// In place and at x = 2000: both sound, the same counts, volumes within `vol_tol` of each
/// other, the far edges no less accurate than twice in place.
fn alike(label: &str, build: impl Fn(f64) -> Brep, vol_tol: f64) -> f64 {
    let (near, far) = (build(0.0), build(2000.0));
    for b in [&near, &far] {
        cx_run(|cx| {
            let report = scx_check::check(b, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
        });
    }
    assert_eq!(counts(&far), counts(&near), "{label}");
    let (vn, vf) = (vol(&near), vol(&far));
    assert!(
        (vf - vn).abs() < vol_tol,
        "{label}: far volume {vf} drifted from {vn}"
    );
    let (tn, tf) = (worst_edge(&near), worst_edge(&far));
    assert!(
        tf <= 2.0 * tn + 1e-6,
        "{label}: far edge accuracy {tf:e} against {tn:e} in place"
    );
    vn
}

/// All 12 edges: the Steiner volume of the box rounded r = 4, in place and far.
#[test]
fn a_box_rounded_on_every_edge_far_from_the_origin_is_as_in_place() {
    let (x, y, z, r) = (52.0, 32.0, 12.0, 4.0);
    let steiner = x * y * z
        + 2.0 * r * (x * y + y * z + z * x)
        + PI * r * r * (x + y + z)
        + (4.0 / 3.0) * PI * r * r * r;
    let v = alike("12 edges", |x0| rounded(x0, None), 1e-5);
    assert!((v - steiner).abs() < 1e-4, "{v} against {steiner}");
}

/// 11 edges (six balls and two turns) and two adjacent edges (one turn), in place and far.
#[test]
fn a_box_rounded_with_turns_far_from_the_origin_is_as_in_place() {
    alike("11 edges", |x0| rounded(x0, Some(eleven(x0))), 1e-4);
    alike("2 edges", |x0| rounded(x0, Some(two(x0))), 1e-4);
}
