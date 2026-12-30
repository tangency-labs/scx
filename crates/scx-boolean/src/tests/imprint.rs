// Written for solidcorex. Apache-2.0.
//! Stage 5 on blocks, cylinders and spheres: the pieces each face is cut into worked by
//! hand from the geometry; each operand's part of the draft finished, its volume the
//! operand's, and every pcurve on its edge.

use std::collections::BTreeSet;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, ShellId,
    UseGeom, VertexId,
};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_surface::Surface;

use super::face_face::{X, Z, ball, cyl};
use super::{cuboid, run, unit};
use crate::BooleanError;
use crate::faceface::face_face;
use crate::geom::{Operands, Side};
use crate::imprint::{Dangling, Imprint, imprint};

fn imp(a: &Brep, b: &Brep) -> Result<(Imprint, u64), BooleanError> {
    let doc = Document::default();
    let ops = Operands { a, b };
    let mut budget = Budget::unlimited();
    let mut i = run(a, b)?;
    let f = face_face(ops, &mut i, &mut budget, &Stop::new())?;
    let before = budget.used();
    let m = imprint(
        ops,
        &i,
        &f,
        doc,
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &Stop::new(),
    )?;
    Ok((m, budget.used() - before))
}

/// The faces of `side` in the draft.
fn faces(m: &Imprint, side: Side) -> BTreeSet<FaceId> {
    m.pieces
        .iter()
        .filter(|((s, _), _)| *s == side)
        .flat_map(|(_, p)| p.iter().copied())
        .collect()
}

/// How many pieces each of `side`'s faces is in, sorted.
fn counts(m: &Imprint, side: Side) -> Vec<usize> {
    let mut v: Vec<usize> = m
        .pieces
        .iter()
        .filter(|((s, _), _)| *s == side)
        .map(|(_, p)| p.len())
        .collect();
    v.sort_unstable();
    v
}

/// `side`'s part of the draft: the other side's faces removed, then whatever bounds
/// nothing left.
fn only(m: &Imprint, side: Side) -> Draft {
    let mut d = m.draft.clone();
    for f in faces(m, side.other()) {
        d.remove_face(f).unwrap();
    }
    let loose: Vec<EdgeId> = d
        .edges()
        .filter(|e| e.fins().len() == 0)
        .map(scx_brep::Edge::id)
        .collect();
    for e in loose {
        d.remove_edge(e).unwrap();
    }
    let ends: BTreeSet<VertexId> = d.edges().flat_map(|e| e.geometry().ends).collect();
    let loose: Vec<VertexId> = d
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !ends.contains(v))
        .collect();
    for v in loose {
        d.remove_vertex(v).unwrap();
    }
    let used: BTreeSet<ShellId> = d.faces().flat_map(|f| f.record().sides).collect();
    let empty: Vec<ShellId> = d
        .shells()
        .map(scx_brep::Shell::id)
        .filter(|s| !used.contains(s))
        .collect();
    for s in empty {
        d.remove_shell(s).unwrap();
    }
    let used: BTreeSet<RegionId> = d.shells().map(|s| s.record().region).collect();
    let empty: Vec<RegionId> = d
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in empty {
        d.remove_region(r).unwrap();
    }
    d
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every pcurve of `body` on its edge, and every pole point on its vertex, within the
/// edge's or vertex's reach (its accuracy or the zone) plus rounding: the largest miss.
fn pcurves_on_edges(body: &Brep) -> f64 {
    let zone = Document::default().resolution().zone().mm();
    let mut worst: f64 = 0.0;
    for f in body.faces() {
        let s = f.surface();
        for l in &f.record().loops {
            for u in &l.uses {
                let e = body.edge(u.edge).unwrap();
                let reach = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
                match (&u.geom, e.shape()) {
                    (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c, .. }) => {
                        for k in 0..=64 {
                            let t = interval.min() + interval.length() * f64::from(k) / 64.0;
                            let miss = s.point(curve.point(t)).distance(c.point(t));
                            assert!(miss <= reach + 1e-9, "{:?} {miss}", u.edge);
                            worst = worst.max(miss);
                        }
                    }
                    // A pole's use: a point, or the segment along the pole's line in uv.
                    (UseGeom::Point(p), EdgeShape::Collapsed) => {
                        let v = body.vertex(e.ends()[0]).unwrap();
                        let miss = s.point(*p).distance(v.point());
                        assert!(miss <= reach + 1e-9, "{:?} {miss}", u.edge);
                        worst = worst.max(miss);
                    }
                    (UseGeom::Pcurve { curve, interval }, EdgeShape::Collapsed) => {
                        let v = body.vertex(e.ends()[0]).unwrap();
                        for k in 0..=64 {
                            let t = interval.min() + interval.length() * f64::from(k) / 64.0;
                            let miss = s.point(curve.point(t)).distance(v.point());
                            assert!(miss <= reach + 1e-9, "{:?} {miss}", u.edge);
                            worst = worst.max(miss);
                        }
                    }
                    (g, sh) => panic!("{:?}: {g:?} on {sh:?}", u.edge),
                }
            }
        }
    }
    worst
}

/// Both operands' parts of `m` finish; each has the operand's volume, the given face
/// count, and its pcurves on its edges.
fn check(m: &Imprint, a: &Brep, b: &Brep, faces: [usize; 2]) {
    let doc = Document::default();
    for (side, op, n) in [(Side::A, a, faces[0]), (Side::B, b, faces[1])] {
        let (body, _) = only(m, side)
            .finish(&doc)
            .unwrap_or_else(|e| panic!("{side:?}: {e:?}"));
        assert_eq!(body.faces().len(), n, "{side:?}");
        let (v, w) = (volume(&body), volume(op));
        assert!((v - w).abs() <= 1e-8 * w.abs(), "{side:?}: {v} against {w}");
        let worst = pcurves_on_edges(&body);
        assert!(worst < 1e-9, "{side:?}: {worst}");
    }
}

fn sections(m: &Imprint) -> usize {
    m.cuts.len()
}

#[test]
fn overlapping_cubes_cut_three_faces_each_into_a_square_and_an_l() {
    // b = a + (0.5, 0.5, 0.5). Each face of a's corner (1, 1, 1) holds two of the six
    // sections, an L from the edge it shares with b's face to the next: they cut off the
    // quarter [0.5, 1]^2 of it. So 3 of a's faces in 2, and the same of b's.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 1, 2, 2, 2]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 1, 2, 2, 2]);
    assert_eq!(sections(&m), 6);
    check(&m, &a, &b, [9, 9]);
    // Each of a's three corner edges is cut once, where it crosses b's face: 12 + 3 of
    // a's, the same of b's, and the six sections.
    assert_eq!(m.draft.edges().len(), 15 + 15 + 6);
}

#[test]
fn a_block_through_a_side_cuts_the_front_top_and_four_of_its_faces() {
    // b = [0.25, 0.75] x [-0.5, 0.5] x [0.5, 1]. a's front y = 0 loses the rectangle the
    // three sections bound; a's top, the rectangle [0.25, 0.75] x [0, 0.5] that b's three
    // top edges (lying pieces) cut off. b's sides x = 0.25 and x = 0.75 and its bottom are
    // each cut in two at y = 0 by a section, and its top by a's front top edge.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.25, -0.5, 0.5], [0.75, 0.5, 1.0], doc));
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 1, 1, 2, 2]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 2, 2, 2, 2]);
    // 3 sections, a's front top piece on b's top, and b's three top pieces on a's top.
    assert_eq!(sections(&m), 7);
    check(&m, &a, &b, [8, 10]);
}

#[test]
fn blocks_sharing_a_face_share_its_edges_and_cut_nothing() {
    // b = a + (1, 0, 0): b's copy of the shared square's four edges is a's edges, so b
    // adds the other 8 edges and the 4 vertices off the square.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc));
    let (m, _) = imp(&a, &b).unwrap();
    assert!(m.cuts.is_empty());
    assert_eq!(counts(&m, Side::A), vec![1; 6]);
    assert_eq!(counts(&m, Side::B), vec![1; 6]);
    assert_eq!(m.draft.edges().len(), 12 + 8);
    assert_eq!(m.draft.vertices().len(), 8 + 4);
    check(&m, &a, &b, [6, 6]);
    let (_, changes) = only(&m, Side::B).finish(&doc).unwrap();
    let c = &changes.edges.coincident;
    assert_eq!(c.len(), 4, "{c:?}");
    assert!(c.iter().all(|x| x.operand == Operand::from_raw(1)));
    assert_eq!(changes.vertices.coincident.len(), 4);
}

#[test]
fn a_cylinder_through_a_block_cuts_a_disk_from_the_top_and_bottom_and_the_wall_in_three() {
    // The unit cylinder from z = -1 to 2 through [-2, 2]^2 x [0, 1]: a's top and bottom
    // are each a disk and a square with a hole; the wall is three bands (z < 0, the
    // middle, z > 1), the caps whole.
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 1, 1, 2, 2]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 3]);
    assert_eq!(sections(&m), 2);
    check(&m, &a, &b, [8, 5]);
    // a's top and bottom: the piece holding the square keeps the id, with the circle as
    // a hole; the disk is new, from it. Each circle is from a's face and the wall.
    let (body, changes) = only(&m, Side::A).finish(&doc).unwrap();
    for ((_, f), p) in m
        .pieces
        .iter()
        .filter(|((s, _), p)| *s == Side::A && p.len() == 2)
    {
        let split = changes.faces.split_of(*f).unwrap();
        assert_eq!(&split.pieces, p);
        assert_eq!(body.face(*f).unwrap().loops().len(), 2);
        let disk = p.iter().find(|x| *x != f).unwrap();
        assert_eq!(body.face(*disk).unwrap().loops().len(), 1);
    }
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for &e in &m.cuts {
        let o = changes.edges.origins(e).unwrap();
        assert!(
            o.contains(Origin::Operand(Operand::from_raw(1), Entity::Face(wall))),
            "{o:?}"
        );
        assert!(o.iter().any(|x| matches!(x, Origin::Face(_))), "{o:?}");
    }
}

#[test]
fn a_cylinder_on_a_blocks_side_cuts_off_half_disks_and_the_wall_at_two_rulings() {
    // The unit cylinder about x = 2, y = 0, z from -1 to 2, against [-2, 2]^2 x [0, 1]:
    // a's top and bottom each lose a half disk; a's side x = 2 is cut by the rulings
    // y = +-1 into three strips. The half circles and the rulings close one loop on the
    // wall: the patch inside the block, and the rest of the wall around it (the patch its
    // hole).
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([2.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 1, 2, 2, 3]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 2]);
    check(&m, &a, &b, [10, 4]);
}

#[test]
fn a_plane_through_a_spheres_centre_cuts_it_into_three_lunes() {
    // The unit sphere against [0, 2] x [-2, 2]^2: the two half great circles at x = 0
    // run pole to pole. With the seam meridian at +x they bound three pieces: the half
    // x < 0, and the quarters either side of the seam (BO3 does not join across a seam:
    // BO4's merge does). b's face x = 0 loses the unit disk.
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![3]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 1, 1, 1, 2]);
    check(&m, &a, &b, [3, 7]);
}

#[test]
fn two_spheres_cut_each_other_along_a_circle_through_the_chart() {
    // The circle x = 1/2 is no line in either sphere's (u, v): its pcurves map it through
    // each sphere's chart inverse (OnChart). It crosses a's seam meridian (at +x) twice, so
    // a's cap is two pieces and the rest one; b's seam is on its far side, so b's cap and
    // rest are one piece each.
    let doc = Document::default();
    let (a, b) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![3]);
    assert_eq!(counts(&m, Side::B), vec![2]);
    check(&m, &a, &b, [3, 2]);
}

#[test]
fn a_plane_tangent_to_a_cylinder_cuts_the_wall_and_the_face_along_the_ruling() {
    // The unit cylinder z in [0, 1], seam at -x, against [1, 2] x [-1, 1] x [0, 1]: the
    // tangent ruling at x = 1 cuts the wall (rim to rim) and b's face x = 1 (bottom edge
    // to top edge) in two each; the rims are cut there, the caps not.
    let doc = Document::default();
    let a = cyl([0.0; 3], Z, [-1.0, 0.0, 0.0], 1.0, 1.0, doc);
    let b = cuboid([1.0, -1.0, 0.0], [2.0, 1.0, 1.0], doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 2]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 1, 1, 1, 2]);
    check(&m, &a, &b, [4, 7]);
}

#[test]
fn a_plane_tangent_to_a_sphere_cuts_nothing() {
    // The touch at (0, 1, 0) is inside both faces: nothing to cut (BO4 reads it).
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([-2.0, 1.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert!(m.cuts.is_empty());
    assert_eq!(counts(&m, Side::A), vec![1]);
    check(&m, &a, &b, [1, 6]);
}

#[test]
fn the_imprint_is_deterministic() {
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (m1, w1) = imp(&a, &b).unwrap();
    let (m2, w2) = imp(&a, &b).unwrap();
    assert_eq!(w1, w2);
    assert_eq!(m1.pieces, m2.pieces);
    assert_eq!(m1.cuts, m2.cuts);
    assert_eq!(format!("{:?}", m1.draft), format!("{:?}", m2.draft));
    let _ = doc;
}

#[test]
fn swapped_operands_cut_the_same_faces() {
    // The cylinder through the block with the operands swapped: the wall is now a's, in
    // three bands, and the block's top and bottom b's, each in two; b's copies record
    // where they came from.
    let doc = Document::default();
    let a = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let b = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let (m, _) = imp(&a, &b).unwrap();
    assert_eq!(counts(&m, Side::A), vec![1, 1, 3]);
    assert_eq!(counts(&m, Side::B), vec![1, 1, 1, 1, 2, 2]);
    check(&m, &a, &b, [5, 8]);
    let (_, changes) = only(&m, Side::B).finish(&doc).unwrap();
    for ((_, f), p) in m.pieces.iter().filter(|((s, _), _)| *s == Side::B) {
        for x in p {
            let o = changes.faces.origins(*x).unwrap();
            assert!(
                o.contains(Origin::Operand(Operand::from_raw(1), Entity::Face(*f))),
                "{o:?}"
            );
        }
    }
}

/// A NURBS curve's direction is as good at a trim a rounding past a knot as at the knot: the
/// sliver kept of the last span says nothing about the polynomial it is cut from. A traced
/// thread flank trimmed so met a bolt's rim at 0.0085 rad, and the slack read off the sliver
/// made that a tie.
#[test]
fn a_direction_trimmed_a_hair_past_a_knot_is_as_good_as_its_span() {
    // The line x = 10 t as a cubic of two spans, knot at 0.5: each chord is 5.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let points = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0].map(|g| [10.0 * g, 0.0, 0.0]);
    let net = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(3, knots).unwrap(),
        points.to_vec(),
        None,
    )
    .unwrap();
    let curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(net));
    let zone = 1e-6;
    let want = 3.0 * zone / 5.0;
    let hair = 5e-14;
    for (t, toward) in [
        (0.0, 1.0),
        (1.0, 0.0),
        (0.5, 0.0),
        (0.5, 1.0),
        (0.5 + hair, 0.0),
        (0.5 - hair, 1.0),
        (0.5 + hair, 1.0),
        (0.5 - hair, 0.0),
    ] {
        let got = curve.direction_slack(t, toward, zone);
        assert!((got - want).abs() <= 1e-9 * want, "{t} {toward}: {got}");
    }
}

/// A span that closes on itself has no chord; the part the interval keeps measures it.
#[test]
fn a_direction_on_a_closed_span_is_measured_by_the_part_kept() {
    let net = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0; 3], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0; 3]],
        None,
    )
    .unwrap();
    let curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(net));
    let kept = (curve.point(0.5) - curve.point(0.0)).length();
    let got = curve.direction_slack(0.0, 0.5, 1e-6);
    assert!((got - 3e-6 / kept).abs() <= 1e-18, "{got}");
}

/// An edge whose small-angle window was left undecided ([`crate::faceface::FaceFace`]'s
/// `undecided`, scx's own fallback PF1223) has the result owe `ScxRetry` on one of its
/// pieces, once; with none noted, nothing owes it.
#[test]
fn an_undecided_window_is_recorded_owing_the_scx_retry() {
    use scx_num::cert::Owed;
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    let ops = Operands { a: &a, b: &b };
    let owing = |noted: bool| {
        let mut budget = Budget::unlimited();
        let mut i = run(&a, &b).unwrap();
        let mut f = face_face(ops, &mut i, &mut budget, &Stop::new()).unwrap();
        let e = a.edges().next().unwrap().id();
        if noted {
            f.undecided.insert((Side::A, e));
        }
        let mut m = imprint(
            ops,
            &i,
            &f,
            doc,
            Proofs::Prove,
            Dangling::Dropped,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        m.record_sampled(&BTreeSet::new());
        m.draft
            .edges()
            .filter(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::ScxRetry))
            .count()
    };
    assert_eq!(owing(false), 0);
    assert_eq!(owing(true), 1);
}

/// Debts named on a solid that takes no part (row `PF9998`): each kind is still said of the result,
/// though two of them meet on one edge, which keeps the first, and though no edge may take any.
#[test]
fn debts_moved_off_a_solid_are_all_said() {
    use scx_brep::EdgeId;
    use scx_brep::op::{WarningKind, marked};
    use scx_num::cert::{Basis, Owed};
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([5.0; 3], [6.0; 3], doc));
    let ops = Operands { a: &a, b: &b };
    let mut budget = Budget::unlimited();
    let mut i = run(&a, &b).unwrap();
    let f = face_face(ops, &mut i, &mut budget, &Stop::new()).unwrap();
    let made = imprint(
        ops,
        &i,
        &f,
        doc,
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let all: BTreeSet<EdgeId> = made.draft.edges().map(scx_brep::Edge::id).collect();
    let far: BTreeSet<EdgeId> = a.edges().map(scx_brep::Edge::id).collect();
    let near: Vec<EdgeId> = all.difference(&far).copied().collect();
    let (first, last) = (*far.first().unwrap(), near[0]);
    assert_eq!((all.len(), near.len()), (24, 12));
    let decided = Basis::Decided {
        owed: Owed::MarchCert,
    };
    for apart in [&far, &all] {
        for retried in [first, last] {
            let mut m = made.clone();
            m.pairs = vec![(Owed::ScxRetry, vec![first])];
            m.decided = vec![(decided, vec![first])];
            m.runs = vec![first];
            m.retried = vec![retried];
            m.record_sampled(apart);
            let marked_off = (m.draft.edges())
                .filter(|e| apart.contains(&e.id()) && e.accuracy().is_some())
                .count();
            assert_eq!(marked_off, 0);
            let body = m.draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let said = marked(Vec::new(), &body);
            for kind in [
                WarningKind::Sampled {
                    owed: Owed::ScxRetry,
                },
                WarningKind::Sampled {
                    owed: Owed::PinRetry,
                },
                WarningKind::Sampled {
                    owed: Owed::RunAlongSampled,
                },
                WarningKind::Decided {
                    owed: Owed::MarchCert,
                },
            ] {
                assert!(said.iter().any(|w| w.kind == kind), "{kind:?}: {said:?}");
            }
        }
    }
}

/// The face of the block `[lo, hi]` square to x (`axis` 0) or z (2) at `at`, alone.
fn sheet_of(lo: [f64; 3], hi: [f64; 3], axis: usize, at: f64) -> Brep {
    let doc = Document::default();
    let b = cuboid(lo, hi, doc);
    let keep = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
                [o.x, o.y, o.z][axis] == at && [n.x, n.y, n.z][axis].abs() == 1.0
            }
            _ => false,
        })
        .unwrap()
        .id();
    let gone: Vec<_> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != keep)
        .collect();
    b.without_faces(&gone, &doc).unwrap()
}

/// PF5179 (the pin's imprint, solidcore#3563's `imprint_edges`): a wall that ends inside the
/// square 0..10 x 0..10 at z = 0 leaves a slit there, not a cut. The wall x = 5, y -1..4
/// crosses the square's edge y = 0 and ends inside at (5, 4): one face still (area 100), its
/// loop out along the slit and back (the edge y = 0 split at x = 5, the slit of length 4 used
/// both ways: 7 uses), 6 vertices, 6 edges. The wall x = 5, y 2..6 lies wholly inside: the slit
/// (5, 2)..(5, 6) is a loop of 2 uses of its own, 6 vertices, 5 edges. The full check finds the
/// slit and nothing else (`PF3668`: no valid body holds one; this imprint is only read).
#[test]
fn a_wall_ending_inside_a_face_imprints_a_slit() {
    let square = sheet_of([0.0, 0.0, -1.0], [10.0, 10.0, 0.0], 2, 0.0);
    let doc = Document::default();
    let settings = scx_brep::op::Settings::new();
    let stop = Stop::new();
    for (wall, counts, mut loops) in [
        (
            sheet_of([5.0, -1.0, -1.0], [6.0, 4.0, 1.0], 0, 5.0),
            (6, 6),
            vec![7],
        ),
        (
            sheet_of([5.0, 2.0, -1.0], [6.0, 6.0, 1.0], 0, 5.0),
            (6, 5),
            vec![2, 4],
        ),
    ] {
        let mut scratch = Scratch::new();
        let mut cx =
            scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let done = crate::imprint_op::imprint_with_slits(
            &square,
            &wall,
            &mut Budget::unlimited(),
            &mut cx,
        )
        .unwrap();
        let b = &done.body;
        assert!(!done.changes.is_empty());
        assert_eq!(
            (b.vertices().len(), b.edges().len(), b.faces().len()),
            (counts.0, counts.1, 1)
        );
        let face = b.faces().next().unwrap();
        let mut uses: Vec<usize> = face.loops().map(|l| l.uses().count()).collect();
        uses.sort_unstable();
        loops.sort_unstable();
        assert_eq!(uses, loops);
        let area = scx_mass::face_area(
            face,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((area - 100.0).abs() < 1e-7, "{area}");
        let twice: Vec<_> = b
            .edges()
            .filter(|e| {
                let f: Vec<_> = e.uses().map(|u| u.face().id()).collect();
                f.len() == 2 && f[0] == f[1]
            })
            .collect();
        assert_eq!(twice.len(), 1);
        let (p, q) = (twice[0].start().point(), twice[0].end().point());
        assert!(((q - p).length() - 4.0).abs() < 1e-12, "{p:?} {q:?}");
        assert!(
            [p, q]
                .iter()
                .all(|v| (v.x - 5.0).abs() < 1e-12 && v.z.abs() < 1e-12)
        );
        let r = scx_check::check(
            b,
            &mut scx_brep::op::PlainCx::new().cx(&doc),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(r.undecided.is_empty(), "{r:?}");
        assert!(
            matches!(r.list.as_slice(), [scx_check::Finding::Slit { edge, .. }] if *edge == twice[0].id()),
            "{r:?}"
        );
    }
}

/// A crossing of two solids that neither face can be split along is refused where the caller says
/// so (PF8419): here all but one of a corner's six sections are taken away. Dropped, it left both
/// blocks whole. With one alone taken away, the two beside it are each kept on one of their faces,
/// and nothing is refused here. A sheet that ends inside the block's faces has its sections end
/// there too, truly: they are dropped and nothing is refused.
#[test]
fn a_crossing_lost_from_both_solids_is_refused() {
    use crate::error::BooleanUnsupported;
    let doc = Document::default();
    let a = unit(doc);
    let imprinted = |b: &Brep, keep: usize, dangling: Dangling| {
        let ops = Operands { a: &a, b };
        let mut budget = Budget::unlimited();
        let mut i = run(&a, b).unwrap();
        let mut f = face_face(ops, &mut i, &mut budget, &Stop::new()).unwrap();
        f.sections.truncate(keep);
        let proofs = Proofs::Prove;
        imprint(
            ops,
            &i,
            &f,
            doc,
            proofs,
            dangling,
            &mut budget,
            &Stop::new(),
        )
    };
    let corner = cuboid([0.5; 3], [1.5; 3], doc);
    for (keep, pieces) in [(6, [1, 1, 1, 2, 2, 2]), (5, [1, 1, 1, 1, 2, 2])] {
        let m = imprinted(&corner, keep, Dangling::Refused).unwrap();
        assert_eq!(counts(&m, Side::A), pieces);
    }
    let lost = imprinted(&corner, 1, Dangling::Dropped).unwrap();
    assert_eq!(counts(&lost, Side::A), [1; 6]);
    assert_eq!(counts(&lost, Side::B), [1; 6]);
    assert!(matches!(
        imprinted(&corner, 1, Dangling::Refused),
        Err(BooleanError::Unsupported(
            BooleanUnsupported::OpenSection { .. }
        ))
    ));
    let sheet = sheet_of([0.5, 0.25, 0.5], [1.5, 0.75, 1.5], 2, 0.5);
    let ended = imprinted(&sheet, 6, Dangling::Refused).unwrap();
    assert_eq!(counts(&ended, Side::A), [1; 6]);
}

/// A plate `n` holes by `n`, 5 apart, and one more hole between four of them (#2478): the holes it
/// does not reach keep their records as they are, pcurves and what those owe, and are not walked,
/// so the imprint's work is the same beside 4 holes and beside 16. What finds them walks every use
/// twice, one unit for each 64.
#[test]
fn the_work_of_a_hole_does_not_grow_with_the_holes_beside_it() {
    let doc = Document::default();
    let mut works = Vec::new();
    for n in [2_u32, 4, 8] {
        let wide = 5.0 * f64::from(n);
        let mut plate = cuboid([0.0; 3], [wide, wide, 5.0], doc);
        let (settings, stop) = (scx_brep::op::Settings::new(), Stop::new());
        for k in 0..n * n {
            let [x, y] = [k % n, k / n].map(|i| 2.5 + 5.0 * f64::from(i));
            let mut own = Scratch::new();
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut own, &stop, &trace);
            let hole = cyl([x, y, -1.0], Z, X, 1.0, 7.0, doc);
            plate = crate::boolean(&plate, &hole, crate::BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
        }
        let (m, work) = imp(&plate, &cyl([5.0, 5.0, -1.0], Z, X, 1.0, 7.0, doc)).unwrap();
        works.push(work);
        for f in plate.faces().filter(|f| f.loops().len() > 1) {
            if !matches!(f.surface(), Surface::Plane(_)) {
                continue;
            }
            let was = &f.record().loops;
            assert_eq!(was.len() as u32, 1 + n * n);
            let pieces = &m.pieces[&(Side::A, f.id())];
            assert_eq!(pieces.len(), 2, "the face less the hole, and the disc");
            // the holes, and the new one last
            let now = &m.draft.face(f.id()).unwrap().record().loops;
            assert_eq!(now.len(), was.len() + 1);
            assert_eq!(now[1..was.len()], was[1..]);
        }
    }
    assert_eq!(works[0], works[1], "{works:?}");
    // 68 uses round the top and as many round the bottom, less the outline's 4 the second time:
    // two units for the walks over each
    assert_eq!(works[2], works[0] + 4, "{works:?}");
}

/// The same of curved walls: a hole beside `n` others round a cylinder, a cone, a ball or a ring
/// costs the imprint the same beside 3 and beside 9, and so does the extent of the wall. The holes
/// keep their records, which no whole turn moves here.
#[test]
fn the_work_of_a_hole_in_a_curved_wall_does_not_grow_with_the_holes_beside_it() {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made;
    let doc = Document::default();
    let mm = Length::from_mm;
    let world = Frame::WORLD;
    let (settings, stop) = (scx_brep::op::Settings::new(), Stop::new());
    let walls = [
        made::cylinder(&world, mm(20.0), mm(40.0), &doc)
            .unwrap()
            .body,
        made::cone(&world, [mm(24.0), mm(12.0)], mm(40.0), &doc)
            .unwrap()
            .body,
        made::sphere(&world, mm(20.0), &doc).unwrap().body,
        made::torus(&world, mm(20.0), mm(8.0), &doc).unwrap().body,
    ];
    // a rod out through the wall, `degrees` round from its seam
    let rod = |degrees: f64| {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        cyl([16.0 * c, 16.0 * s, 5.0], [c, s, 0.0], Z, 1.0, 30.0, doc)
    };
    for wall in walls {
        let mut works = Vec::new();
        for n in [3_u32, 9] {
            let mut body = wall.clone();
            for k in 0..n {
                let mut own = Scratch::new();
                let trace = scx_brep::op::NoTrace;
                let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut own, &stop, &trace);
                let hole = rod(100.0 + 20.0 * f64::from(k));
                body = crate::boolean(&body, &hole, crate::BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
            }
            let (m, work) = imp(&body, &rod(50.0)).unwrap();
            let f = (body.faces())
                .find(|f| f.loops().len() as u32 == 1 + n)
                .unwrap();
            let was = &f.record().loops;
            let now = &m.draft.face(f.id()).unwrap().record().loops;
            assert_eq!(now.len(), was.len() + 1);
            assert_eq!(now[1..was.len()], was[1..]);
            let mut extent = Budget::unlimited();
            f.uv_enclosure_within(&mut extent, &stop).unwrap().unwrap();
            works.push((work, extent.used()));
        }
        assert_eq!(works[0], works[1], "{works:?}");
    }
}
