// Written for solidcorex. Apache-2.0.
//! [`narrowed`] (row PF2284, the pin's `operand_tolerances::tightened_to_finer`, #3292): a
//! body whose accuracies were taken from a file ([`Basis::Stated`]) narrowed to what its
//! stored geometry needs before a Boolean.
//!
//! The pin's test `a_short_edge_joined_onto_a_body_read_coarser_is_kept`: the plate
//! 20 x 20 x 5 read at a file's 0.01 mm, and on it, from z = 5 to 10, the letter over
//! (5, 5), (15, 5), (15, 12), (10.0015, 15), (9.9985, 15), (5, 12), read at a quarter of its
//! 3 um top edge. Kept at 0.005 (half the file's tolerance), the plate's top face reaches
//! both ends of that edge and the Boolean refuses the chain (`ChainCutTwice`). Narrowed
//! against the letter, the plate's geometry is exact, so every accuracy comes down to what
//! the letter needs, an eighth of its 3 um edge (a quarter of the edge as an intersection
//! tolerance, the pin's `FEATURE_MARGIN`), its own 0.000375, and the union keeps the short
//! edge. The letter, finer than the plate needs, is left as it is. Volume 2000 + 5 (70 + 3 (10 + 0.003) / 2) = 2425.0225.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::Span;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_repair::{narrowed, squeezed_into};

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn stated(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Stated,
    })
}

/// `b` as a file read at `tolerance` gives it: every vertex, edge and use bound stated at
/// half of it (the zone a file's tolerance is the diameter of), as the pin's `read_at`.
fn read_at(b: &Brep, tolerance: f64) -> Brep {
    let half = 0.5 * tolerance;
    let mut d = b.edit();
    let vs: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
    for v in vs {
        d.vertex_mut(v).unwrap().accuracy = Some(stated(half));
    }
    let es: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
    for e in es {
        d.edge_mut(e).unwrap().accuracy = Some(stated(half));
    }
    let fs: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    for f in fs {
        d.edit_face(f, |r| {
            for u in r.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                u.bound = Some(stated(half));
            }
        })
        .unwrap();
    }
    d.finish(&doc()).unwrap().0
}

fn prism(corners: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let segments = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(Point2::from(a), Point2::from(b)))
        .collect();
    let region = Region::new(segments, Vec::new(), doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(z[0]), Length::from_mm(z[1])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn plate(tolerance: f64) -> Brep {
    read_at(
        &prism(
            &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]],
            [0.0, 5.0],
        ),
        tolerance,
    )
}

fn letter() -> Brep {
    read_at(
        &prism(
            &[
                [5.0, 5.0],
                [15.0, 5.0],
                [15.0, 12.0],
                [10.0015, 15.0],
                [9.9985, 15.0],
                [5.0, 12.0],
            ],
            [5.0, 10.0],
        ),
        0.25 * 0.003,
    )
}

/// Every recorded accuracy of `b`: vertices, edges and use bounds.
fn accuracies(b: &Brep) -> Vec<Recorded> {
    let mut out: Vec<Recorded> = b.vertices().filter_map(|v| v.accuracy().copied()).collect();
    out.extend(b.edges().filter_map(|e| e.accuracy().copied()));
    for f in b.faces() {
        for u in f.record().loops.iter().flat_map(|l| &l.uses) {
            out.extend(u.bound.as_deref().copied());
        }
    }
    out
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The rig's Boolean: each operand narrowed, then squeezed into the other, then the union.
fn union(a: &Brep, b: &Brep, narrow: bool) -> Result<Brep, BooleanError> {
    run(|cx| {
        let (a, b) = if narrow {
            (
                narrowed(a, b, cx).unwrap().body,
                narrowed(b, a, cx).unwrap().body,
            )
        } else {
            (a.clone(), b.clone())
        };
        let b = squeezed_into(&b, &a, cx).unwrap().body;
        let a = squeezed_into(&a, &b, cx).unwrap().body;
        boolean(&a, &b, BooleanOp::Union, cx).map(|d| d.body)
    })
}

/// Exact geometry stated coarse is narrowed to what the finer operand needs: every one of
/// the plate's 44 stated accuracies comes down from 0.005 to the letter's 0.000375, and the
/// letter, already that fine, is left as it is.
#[test]
fn a_plate_read_at_a_files_tolerance_is_narrowed_to_what_the_letter_needs() {
    let (read, letter) = (plate(0.01), letter());
    assert_eq!(accuracies(&read).len(), 8 + 12 + 24);
    let done = run(|cx| narrowed(&read, &letter, cx)).unwrap();
    let got = accuracies(&done.body);
    assert_eq!(got.len(), 44);
    for r in got {
        assert_eq!(r.basis, Basis::Measured);
        assert!((r.acc.length().mm() - 0.000375).abs() <= 1e-12, "{r:?}");
    }
    let found = run(|cx| scx_check::check(&done.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let kept = run(|cx| narrowed(&letter, &read, cx)).unwrap();
    assert!(kept.changes.is_empty());
    assert_eq!(accuracies(&kept.body), accuracies(&letter));
}

/// An operand no coarser than the other needs comes back as it is: the plate once narrowed
/// (nothing stated is left), a body with no stated accuracy, and the plate against a body
/// whose features are coarser than its 0.005 (a 0.1 block: an eighth of its edge is 0.0125).
#[test]
fn an_operand_no_coarser_than_the_other_needs_comes_back_as_it_is() {
    let letter = letter();
    let once = run(|cx| narrowed(&plate(0.01), &letter, cx)).unwrap().body;
    let block = prism(
        &[[0.0, 0.0], [0.1, 0.0], [0.1, 0.1], [0.0, 0.1]],
        [0.0, 0.1],
    );
    for (b, other) in [
        (once, letter.clone()),
        (block.clone(), letter),
        (plate(0.01), block),
    ] {
        let again = run(|cx| narrowed(&b, &other, cx)).unwrap();
        assert!(again.changes.is_empty());
        assert_eq!(accuracies(&again.body), accuracies(&b));
    }
}

/// A vertex whose stated accuracy covers a real gap keeps what the gap needs: the plate's
/// corner moved 1e-3 off its edges' ends, against a prism over a triangle of 1e-3 legs
/// (need an eighth of that, 1.25e-4), is narrowed to what that gap leaves past its edges'
/// reach (the need), not past it, and the body still finishes (which checks every end
/// against it).
#[test]
fn a_stated_accuracy_over_a_real_gap_keeps_the_gap() {
    let read = plate(0.01);
    let corner = read
        .vertices()
        .find(|v| v.point() == Point3::new(0.0, 0.0, 0.0))
        .unwrap()
        .id();
    let gap = 1e-3;
    let mut d = read.edit();
    d.vertex_mut(corner).unwrap().point = Point3::new(gap, 0.0, 0.0);
    let moved = d.finish(&doc()).unwrap().0;
    let tiny = prism(&[[0.0, 0.0], [1e-3, 0.0], [0.0, 1e-3]], [0.0, 1e-3]);
    let done = run(|cx| narrowed(&moved, &tiny, cx)).unwrap();
    let acc = done.body.vertex(corner).unwrap().accuracy().unwrap();
    let zone = doc().resolution().zone().mm();
    let got = acc.acc.length().mm();
    // the ends' gap is held by the two reaches added: the edges' (the need) and the vertex's
    let need = 1e-3 / 8.0;
    assert!((got + need - gap).abs() <= zone, "{got}");
    assert_eq!(acc.basis, Basis::Measured);
}

/// The pin's test, both ways round and at both plate tolerances: narrowed, the union is
/// valid, keeps the 3 um edge at the top and at the foot, and has the closed form's volume.
#[test]
fn a_short_edge_joined_onto_a_body_read_coarser_is_kept() {
    let letter = letter();
    let want = 2000.0 + 5.0 * 85.0045;
    for tolerance in [0.01, 0.0001] {
        let plate = plate(tolerance);
        for (a, b) in [(&letter, &plate), (&plate, &letter)] {
            let r = union(a, b, true).unwrap();
            let found = run(|cx| scx_check::check(&r, cx, scx_check::Scope::Full)).unwrap();
            assert!(found.is_clean(), "{tolerance}: {found:?}");
            let at = |p: Point3, x: f64| (p.x - x).abs() < 1e-9 && (p.y - 15.0).abs() < 1e-9;
            let short = r
                .edges()
                .filter(|e| {
                    let [s, t] = [e.start().point(), e.end().point()];
                    matches!(e.shape(), EdgeShape::Curve { .. })
                        && ((at(s, 9.9985) && at(t, 10.0015)) || (at(s, 10.0015) && at(t, 9.9985)))
                })
                .count();
            assert_eq!(short, 2, "{tolerance}");
            let v = volume(&r);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{tolerance}: {v} vs {want}"
            );
        }
    }
}

/// Without the narrowing, the plate's stated 0.005 on its edges and vertices no longer
/// reaches the short edge through the plate's face: the face reads only the use bounds its
/// edges' records do not hold (research 98 (a1e)), so the Boolean no longer refuses the
/// chain as cut twice (`ChainCutTwice`, the pin's refusal this row removed by narrowing).
/// The union is valid, keeps the short edge at the top and at the foot, and has the closed
/// form's volume, as narrowed.
#[test]
fn kept_as_stated_the_plates_face_no_longer_cuts_the_short_edge_twice() {
    let want = 2000.0 + 5.0 * 85.0045;
    let r = union(&letter(), &plate(0.01), false).unwrap();
    let found = run(|cx| scx_check::check(&r, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let at = |p: Point3, x: f64| (p.x - x).abs() < 1e-9 && (p.y - 15.0).abs() < 1e-9;
    let short = r
        .edges()
        .filter(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            matches!(e.shape(), EdgeShape::Curve { .. })
                && ((at(s, 9.9985) && at(t, 10.0015)) || (at(s, 10.0015) && at(t, 9.9985)))
        })
        .count();
    assert_eq!(short, 2);
    let v = volume(&r);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}
