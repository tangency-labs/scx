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

use super::{Assembler, FaceSpec, Reach};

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

/// A clamped spline of `degree` through control points in the plane `z = 0`, its knots evenly apart
/// over `[0, end]`.
fn clamped(degree: usize, end: f64, points: &[[f64; 2]]) -> Curve {
    let spans = points.len() - degree;
    let mut knots = vec![0.0; degree];
    knots.extend((0..=spans).map(|i| end * i as f64 / spans as f64));
    knots.extend(vec![end; degree]);
    let points = points.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    let knots = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The curve and interval of an edge as a file stating `stated` mm is read; `None` for one that is
/// refused.
fn read_at(
    stated: f64,
    curve: &Curve,
    ends: [scx_num::vector3d::Point3; 2],
    closed: bool,
) -> Option<(Curve, Extent1d)> {
    let shell = super::ShellSpec {
        entity: 1,
        role: crate::ShellRole::Outer,
        reversed: false,
    };
    let doc = scx_brep::Document::default();
    let mut asm = Assembler::new(
        &doc,
        crate::SolidOrSheet::Solid,
        crate::Uncertainty::Stated(stated),
        crate::ProvedTo::Document,
        vec![shell],
        None,
    );
    let start = asm.add_vertex(10, ends[0]).unwrap();
    let end = if closed {
        start
    } else {
        asm.add_vertex(11, ends[1]).unwrap()
    };
    let spec = super::EdgeSpec {
        entity: 12,
        curve_entity: 13,
        curve: curve.clone(),
        start,
        end,
        same_sense: true,
    };
    asm.add_edge(spec, &mut Budget::new(1 << 20), &Stop::new())
        .ok()?;
    let edge = asm.edges.first().unwrap();
    Some((edge.curve.clone(), edge.interval))
}

/// The writer's reading of an edge ([`super::edge_as_read`]) is every reader's from the file's
/// uncertainty to a hundred times it, or none: each edge that two of them read as two different
/// curves or intervals has none (t2, 1308E), and so has any other of its kind.
#[test]
fn an_edge_as_read_is_the_same_for_every_reader() {
    let p = |x: f64, y: f64| scx_num::vector3d::Point3::new(x, y, 0.0);
    let origin = [p(0.0, 0.0); 2];
    // The corner loop whose ends are each `d` from its vertex and `d * sqrt(2)` apart.
    let corner = |d: f64| clamped(1, 1.0, &[[-d, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, -d]]);
    // A spline 1e6 mm long, straight but for a middle point `h` off the line.
    let long = |h: f64| clamped(2, 1e6, &[[0.0, 0.0], [5e5, h], [1e6, 0.0]]);
    let to = |x: f64| [p(0.0, 0.0), p(x, 0.0)];
    // An arch whose polygon steps back by `b` near its middle.
    let arch = |b: f64| {
        let points = [
            [0.0, 0.0],
            [1.0, 1.0],
            [2.0, 1.0],
            [2.0 - b, 1.0],
            [3.0, 1.0],
            [4.0, 0.0],
        ];
        clamped(2, 1.0, &points)
    };
    let four = [p(0.0, 0.0), p(4.0, 0.0)];
    let bent = clamped(2, 1.0, &[[0.0, 0.0], [2.0, 5e-5], [4.0, 0.0]]);
    let off = [p(0.0, 2.0), p(4.0, 2.0)];
    // Each edge, whether it closes on one vertex, whether the writer has it, whether readers differ.
    let rows = [
        ("ends that meet", corner(7e-6), origin, true, true, false),
        ("ends apart", corner(7.5e-6), origin, true, false, true),
        ("a piece", long(5e-5), to(2e-3), false, true, false),
        ("a short piece", long(0.0), to(5e-4), false, false, false),
        (
            "a short piece of a bow",
            long(5e-5),
            to(5e-4),
            false,
            false,
            true,
        ),
        ("an arch", arch(-0.5), four, false, true, false),
        ("a wiggle", arch(5e-5), four, false, false, true),
        ("a bow", bent.clone(), four, false, true, false),
        ("a bow far off", bent, off, false, false, true),
    ];
    for (what, curve, ends, closed, has, differ) in rows {
        let file = crate::write::geometry::curve(&curve).unwrap();
        let mut budget = Budget::unlimited();
        let ours = super::edge_as_read(&file, ends, closed, 0.999e-5, &mut budget, &Stop::new());
        assert_eq!(ours.is_some(), has, "{what}: {ours:?}");
        let read = [1e-5, 2e-5, 1e-4, 1e-3].map(|u| read_at(u, &curve, ends, closed));
        assert_eq!(
            read.iter().any(|r| *r != read[0]),
            differ,
            "{what}: {read:?}"
        );
        if has {
            assert_eq!(ours, read[0], "{what}");
        }
    }
}

/// The shells taken back leave each face in the shell it was given, whichever go and however many;
/// the shells and the faces are charged before any is looked at, once each.
#[test]
fn the_faces_keep_their_shells_where_others_are_taken_back() {
    use super::ShellSpec;
    use crate::import::BuildError;
    use crate::{ProvedTo, ShellRole, SolidOrSheet, Uncertainty};
    use std::collections::BTreeSet;
    // Of `n` shells those of `gone` are empty, and each other has one face, by the shell's number.
    let after = |n: usize, gone: &BTreeSet<usize>, limit: u64, stopped: bool| {
        let shells = (0..n)
            .map(|k| ShellSpec {
                entity: k as u64,
                role: ShellRole::Sheet,
                reversed: false,
            })
            .collect();
        let doc = scx_brep::Document::default();
        let mut asm = Assembler::new(
            &doc,
            SolidOrSheet::Sheet,
            Uncertainty::Absent,
            ProvedTo::Document,
            shells,
            None,
        );
        for k in (0..n).filter(|k| !gone.contains(k)) {
            asm.add_face(FaceSpec {
                entity: k as u64,
                shell: k,
                surface: flat(),
                natural: true,
                bounds: Vec::new(),
                points: Vec::new(),
            });
        }
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        if stopped {
            stop.set();
        }
        let made = asm.leave_out_shells(gone, &mut budget, &stop);
        let right =
            (asm.faces.iter()).all(|f| asm.shells.get(f.shell).map(|s| s.entity) == Some(f.entity));
        (made, right, asm.shells.len(), budget.used())
    };
    for n in [2_000, 8_000] {
        let half = n / 2;
        let before: BTreeSet<usize> = (0..half).collect();
        let last: BTreeSet<usize> = (half..n).collect();
        let every_other: BTreeSet<usize> = (0..n).step_by(2).collect();
        for gone in [&before, &last, &every_other] {
            let took = (n + half) as u64;
            let (made, right, left, used) = after(n, gone, took, false);
            assert!(made.is_ok() && right, "{n}: {made:?}");
            assert_eq!((left, used), (half, took));
            let (made, ..) = after(n, gone, took - 1, false);
            assert!(matches!(made, Err(BuildError::Exhausted(_))), "{made:?}");
            let (made, _, left, used) = after(n, gone, took, true);
            assert!(matches!(made, Err(BuildError::Cancelled)), "{made:?}");
            assert_eq!((left, used), (n, 0));
        }
        assert_eq!(after(n, &BTreeSet::new(), 0, false).3, 0);
    }
}

/// Whether an edge is kept with a wide gap is paid for before it is read, each edge of its faces and
/// each face at each point, and hears the stop: neither ends as "not kept", which would refuse the
/// body for its gap.
#[test]
fn a_wide_gap_is_paid_for_and_hears_the_stop() {
    use scx_num::error::ErrorKind;
    use scx_num::vector3d::{Point3, Vec3};
    let doc = scx_brep::Document::default();
    // Two faces on one edge `length` long, a flat spline 10 wide and a plane across it, each edge used
    // `uses` times.
    let on = |length: f64, uses: usize, budget: &mut Budget, stop: &Stop| {
        let mut asm = one_edge(&doc, 1e-5, crate::ProvedTo::Document, length);
        let (id, curve, over) = {
            let e = asm.edges.first().unwrap();
            (e.id, e.curve.clone(), e.interval)
        };
        let across = scx_surface::Plane::new(
            scx_num::frame::Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Y, Vec3::X).unwrap(),
        );
        for (entity, surface) in [(20, flat()), (21, Surface::Plane(across))] {
            asm.add_face(FaceSpec {
                entity,
                shell: 0,
                surface,
                natural: true,
                bounds: vec![super::BoundSpec {
                    uses: vec![(id, scx_num::frame::Sense::Forward); uses],
                    outer: true,
                    pcurves: Vec::new(),
                }],
                points: Vec::new(),
            });
        }
        let faces = [(0, Some(1.0)), (1, None)];
        let mut shortest = std::collections::BTreeMap::new();
        asm.keeps_wide(
            &faces,
            (&curve, over),
            [1.0, 500.0],
            &mut shortest,
            (budget, stop),
        )
    };
    let ask = |uses, budget: &mut Budget, stop: &Stop| on(8.0, uses, budget, stop);
    // An edge that runs on past the spline has no joint there: refused, and that is no error.
    assert!(!on(100.0, 4, &mut Budget::new(1 << 24), &Stop::new()).unwrap());
    let used = |uses| {
        let mut budget = Budget::new(1 << 24);
        assert!(ask(uses, &mut budget, &Stop::new()).unwrap());
        budget.used()
    };
    let (few, many) = (used(4), used(4096));
    assert!(many >= few + 2 * 4092, "{few} {many}");
    let kind = |units| ask(4096, &mut Budget::new(units), &Stop::new()).map_err(|e| e.kind());
    assert!(kind(many).is_ok());
    assert_eq!(kind(many - 1), Err(ErrorKind::Exhausted));
    assert_eq!(kind(100), Err(ErrorKind::Exhausted));
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(1 << 24);
    let stopped = ask(4096, &mut budget, &stop).map_err(|e| e.kind());
    assert_eq!((stopped, budget.used()), (Err(ErrorKind::Cancelled), 0));
}
