// Written for solidcorex. Apache-2.0.
//! The edge-to-face gap's question at the zone (row PF2027).

use std::sync::Arc;

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::{Assembler, Reach};

/// The zone of the default resolution, in mm.
const ZONE: f64 = 1e-5;

/// The plane z = 0 over [0, 10]², as a bilinear spline.
fn flat() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// The straight spline from (1, 2, z) to (8, 9, z): `z` from the plane everywhere.
fn above(z: f64) -> Curve {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(kv, vec![[1.0, 2.0, z], [8.0, 9.0, z]], None).unwrap(),
    ))
}

fn gap_of(z: f64, budget: &mut Budget) -> Option<f64> {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let (g, _) = Assembler::edge_gap(
        Reach::document(ZONE),
        1,
        (EdgeId::from_raw(0), &above(z), over),
        &flat(),
        budget,
        &Stop::new(),
    )
    .unwrap();
    g
}

/// A gap equal to the zone is never decided against it: the search ends where the bracket
/// straddling it is as narrow as the record the gap keeps, and the edge keeps its upper
/// bound, on a few thousand units (it ran on to the build's whole budget before).
#[test]
fn a_gap_at_the_zone_ends_at_the_width_it_is_recorded_to() {
    let mut budget = Budget::new(1 << 20);
    let g = gap_of(ZONE, &mut budget).expect("recorded");
    assert!((ZONE..=1.5 * ZONE).contains(&g), "{g}");
    assert!(budget.used() < 1 << 16, "{}", budget.used());
}

/// Gaps clear of the zone are decided as before: within it, nothing kept; past it, the
/// upper bound to within half the zone.
#[test]
fn gaps_clear_of_the_zone_are_decided() {
    assert_eq!(gap_of(0.25 * ZONE, &mut Budget::new(1 << 20)), None);
    let g = gap_of(4.0 * ZONE, &mut Budget::new(1 << 20)).expect("past");
    assert!((4.0 * ZONE..=4.5 * ZONE).contains(&g), "{g}");
}

/// The spline from (1, 2, z) through a crest of `z + h` at its middle to (8, 9, z): its gap to
/// the plane is `z + h` at most, at its middle.
fn crested(z: f64, h: f64) -> Curve {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            kv,
            vec![[1.0, 2.0, z], [4.5, 5.5, z + 2.0 * h], [8.0, 9.0, z]],
            None,
        )
        .unwrap(),
    ))
}

fn gap_to(reach: Reach, curve: &Curve, surface: &Surface, budget: &mut Budget) -> Option<f64> {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let (g, _) = Assembler::edge_gap(
        reach,
        1,
        (EdgeId::from_raw(0), curve, over),
        surface,
        budget,
        &Stop::new(),
    )
    .unwrap();
    g
}

/// The saddle z = `TWIST` u v over [0, 10]² (u = x / 10, v = y / 10), as a bilinear spline.
const TWIST: f64 = 2.0;

fn saddle() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, TWIST],
    ];
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// The saddle's diagonal raised by `d`: (10 s, 10 s, `TWIST` s² + d). Its gap is at most `d`
/// (straight down) and at least `d` times the cosine of the saddle's steepest slope (at most
/// `TWIST` √2 / 10 = 0.283, a cosine above 0.96).
fn over_saddle(d: f64) -> Curve {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            kv,
            vec![[0.0, 0.0, d], [5.0, 5.0, d], [10.0, 10.0, TWIST + d]],
            None,
        )
        .unwrap(),
    ))
}

/// PF2387: an edge 1.1 times the zone off its face. Proved to the document, its gap is
/// recorded to within half the zone; proved to a source stating 1e-3 mm, it is decided
/// against that allowance, and records the upper bound the decision reached: past the zone
/// (never the zone, never none), at most the allowance, and never tighter than the
/// document's. A bracket's upper end is the nearest point found, which here is the first
/// piece's, so the two bounds agree (on the slow STEP extracts the document's is tighter by up
/// to 1e-2 mm, 88 step-accuracy-1); the source's search is the shorter (40 to 52 units
/// against 52 to 269). Both hold the true gap.
#[test]
fn an_edge_just_past_the_zone_records_a_true_bound_either_way() {
    const ALLOWANCE: f64 = 1e-3;
    let d = 1.1 * ZONE;
    let cases = [
        (above(d), flat(), d),
        (crested(0.6 * ZONE, 0.5 * ZONE), flat(), d),
        (over_saddle(d), saddle(), 0.96 * d),
    ];
    for (curve, surface, truth) in cases {
        let mut doc_budget = Budget::new(1 << 24);
        let document =
            gap_to(Reach::document(ZONE), &curve, &surface, &mut doc_budget).expect("past");
        let mut src_budget = Budget::new(1 << 24);
        let source = gap_to(
            Reach {
                zone: ZONE,
                to: ALLOWANCE,
            },
            &curve,
            &surface,
            &mut src_budget,
        )
        .expect("past the zone: recorded");
        eprintln!(
            "document {document:e} ({} units), source {source:e} ({} units)",
            doc_budget.used(),
            src_budget.used()
        );
        assert!(
            document >= truth && document <= d + 0.5 * ZONE,
            "{document}"
        );
        assert!(
            source >= truth && source > ZONE && source <= ALLOWANCE,
            "{source}"
        );
        assert!(document <= source, "{document} {source}");
        assert!(src_budget.used() <= doc_budget.used());
    }
}

/// An assembly in a file stating `stated` mm, proved to `proved_to`, with one line edge of
/// `length` mm.
fn one_edge(
    doc: &scx_brep::Document,
    stated: f64,
    proved_to: crate::ProvedTo,
    length: f64,
) -> Assembler<'_> {
    use scx_num::vector3d::{Point3, Vec3};
    let shell = super::ShellSpec {
        entity: 1,
        role: crate::ShellRole::Outer,
        reversed: false,
    };
    let mut asm = Assembler::new(
        doc,
        crate::SolidOrSheet::Solid,
        crate::Uncertainty::Stated(stated),
        proved_to,
        vec![shell],
        None,
    );
    let (a, b) = (
        Point3::new(1.0, 2.0, 3.0),
        Point3::new(1.0 + length, 2.0, 3.0),
    );
    let start = asm.add_vertex(10, a).unwrap();
    let end = asm.add_vertex(11, b).unwrap();
    let spec = super::EdgeSpec {
        entity: 12,
        curve_entity: 13,
        curve: Curve::Line(scx_curve::Line::new(a, Vec3::new(length, 0.0, 0.0)).unwrap()),
        start,
        end,
        same_sense: true,
    };
    asm.add_edge(spec, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap();
    asm
}

/// The pin's `feature_tolerance` (PF2387): proved to a source stating 0.01 mm, a body with
/// an edge of 4 um (shorter than the stated tolerance) is proved to a quarter of that edge,
/// 1 um, which tells the edge apart; one whose shortest edge is twice the stated or longer is
/// proved to the stated; proved to the document, the zone either way.
#[test]
fn an_edge_shorter_than_the_stated_tolerance_lowers_the_source_reach() {
    use crate::ProvedTo;
    let doc = scx_brep::Document::default();
    let (r, finer) = one_edge(&doc, 0.01, ProvedTo::Source, 4e-3).reach();
    assert!(finer.is_some_and(|s| (s - 4e-3).abs() < 1e-12), "{finer:?}");
    assert!((r.to - 1e-3).abs() < 1e-12, "{r:?}");
    let (r, finer) = one_edge(&doc, 0.01, ProvedTo::Source, 0.02).reach();
    assert_eq!((r.to, finer), (0.01, None));
    let (r, finer) = one_edge(&doc, 0.01, ProvedTo::Document, 4e-3).reach();
    assert_eq!((r, finer), (Reach::document(ZONE), None));
}
