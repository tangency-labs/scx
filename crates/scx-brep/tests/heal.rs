// Written for solidcorex. Apache-2.0.
//! `Draft::heal` and its parts (research 75 BR11): faces on one surface merged across an
//! edge, and edges on one curve joined at a free vertex, with a protected-edge set. Ported
//! from the pin's merge tests (`merge_tests.rs`: a split cube merges to six faces, two
//! unioned boxes to one block, a box is left alone, a picked edge keeps the faces apart,
//! more kept edges than a point list takes, an unknown kept edge refused), judged against
//! closed forms: the face, edge and vertex counts of a box and of a cylinder, a box's
//! area and volume unchanged and equal to `2(ab+bc+ca)` and `abc`, and the check passing
//! (`finish` and the oracle).
//!
//! The bodies are built the way a cut leaves them: one plane value for every quad of a
//! box face, one line value for every piece of a grid line, one circle value for every arc.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::sync::Arc;

use scx_brep::op::owing;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, Refusal,
    RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord, Why,
};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Debts, Method, Owed, Proofs, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface, pcurve_of};
use scx_testkit::bodies::check::{Tolerance, violations};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn none() -> BTreeSet<EdgeId> {
    BTreeSet::new()
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(2e-9)).unwrap()
}

fn shells(d: &mut Draft) -> (ShellId, ShellId) {
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    (outer, inner)
}

fn pcurve(edge: &Curve, interval: Extent1d, surface: &Surface) -> UseGeom {
    UseGeom::Pcurve {
        curve: pcurve_of(edge, surface, interval, res()).unwrap(),
        interval,
    }
}

/// A box of side lengths `len`, cut by grid planes into `n[axis]` cells along each axis: a
/// quad for each cell of each side, one plane per side, one line per grid line.
struct Lattice {
    draft: Draft,
    /// The edge along `axis` from lattice point `p`.
    edges: BTreeMap<(usize, [usize; 3]), EdgeId>,
}

fn lattice(len: [f64; 3], n: [usize; 3]) -> Lattice {
    let mut d = Draft::new();
    let (outer, inner) = shells(&mut d);
    let at = |axis: usize, i: usize| len[axis] * i as f64 / n[axis] as f64;
    let point = |p: [usize; 3]| Point3::new(at(0, p[0]), at(1, p[1]), at(2, p[2]));
    let boundary = |p: [usize; 3]| (0..3).any(|a| p[a] == 0 || p[a] == n[a]);
    let mut verts: BTreeMap<[usize; 3], VertexId> = BTreeMap::new();
    for i in 0..=n[0] {
        for j in 0..=n[1] {
            for k in 0..=n[2] {
                if boundary([i, j, k]) {
                    let v = d.add_vertex(VertexRecord::new(point([i, j, k]))).unwrap();
                    verts.insert([i, j, k], v);
                }
            }
        }
    }
    let mut edges: BTreeMap<(usize, [usize; 3]), EdgeId> = BTreeMap::new();
    let mut curves: BTreeMap<(usize, [usize; 3]), (Curve, Extent1d)> = BTreeMap::new();
    for axis in 0..3 {
        for i in 0..=n[0] {
            for j in 0..=n[1] {
                for k in 0..=n[2] {
                    let p = [i, j, k];
                    if p[axis] == n[axis] {
                        continue;
                    }
                    let mut q = p;
                    q[axis] += 1;
                    // On the surface when another coordinate is on a side.
                    if !(0..3).any(|b| b != axis && (p[b] == 0 || p[b] == n[b])) {
                        continue;
                    }
                    let mut o = p;
                    o[axis] = 0;
                    let mut dir = [0.0; 3];
                    dir[axis] = 1.0;
                    let line = Line::new(point(o), Vec3::new(dir[0], dir[1], dir[2])).unwrap();
                    let curve = Curve::Line(line);
                    let interval = Extent1d::new(at(axis, p[axis]), at(axis, q[axis])).unwrap();
                    let shape = EdgeShape::Curve {
                        curve: curve.clone(),
                        interval,
                    };
                    let e = d
                        .add_edge(EdgeGeom::new(shape, [verts[&p], verts[&q]]))
                        .unwrap();
                    edges.insert((axis, p), e);
                    curves.insert((axis, p), (curve, interval));
                }
            }
        }
    }
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for side in 0..2 {
            let mut o = [0.0; 3];
            o[axis] = side as f64 * len[axis];
            let mut z = [0.0; 3];
            z[axis] = if side == 1 { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[u] = 1.0;
            let frame = Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap();
            let surface = Surface::Plane(Plane::new(frame));
            for p in 0..n[u] {
                for q in 0..n[v] {
                    let mut ring: Vec<[usize; 3]> = [(0, 0), (1, 0), (1, 1), (0, 1)]
                        .iter()
                        .map(|&(du, dv)| {
                            let mut c = [0; 3];
                            c[axis] = side * n[axis];
                            c[u] = p + du;
                            c[v] = q + dv;
                            c
                        })
                        .collect();
                    if side == 0 {
                        ring.reverse();
                    }
                    let uses: Vec<EdgeUse> = (0..4)
                        .map(|m| {
                            let (a, b) = (ring[m], ring[(m + 1) % 4]);
                            let along = (0..3).find(|&c| a[c] != b[c]).unwrap();
                            let (lo, sense) = if a[along] < b[along] {
                                (a, Sense::Forward)
                            } else {
                                (b, Sense::Reversed)
                            };
                            let key = (along, lo);
                            let (curve, interval) = &curves[&key];
                            EdgeUse::new(edges[&key], sense, pcurve(curve, *interval, &surface))
                        })
                        .collect();
                    d.add_face(FaceRecord::new(
                        surface.clone(),
                        [outer, inner],
                        vec![LoopRecord::new(uses)],
                    ))
                    .unwrap();
                }
            }
        }
    }
    Lattice { draft: d, edges }
}

/// What a planar body holds, found from its vertices and loops alone.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Totals {
    faces: usize,
    edges: usize,
    vertices: usize,
    area: f64,
    volume: f64,
}

fn point(d: &Draft, v: VertexId) -> Point3 {
    d.vertex(v).unwrap().point()
}

/// The area of each face from the area vector of its loops' vertices (half the sum of the
/// cross products of the points), and from them, by the divergence theorem with the front
/// outward, the volume. Exact for planar faces with straight edges.
fn totals(d: &Draft) -> Totals {
    let (mut area, mut volume) = (0.0, 0.0);
    for f in d.faces() {
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        let mut any: Option<Point3> = None;
        for lp in f.loops() {
            for u in lp.uses() {
                let [a, b] = d.edge(u.record().edge).unwrap().ends();
                let (s, t) = match u.sense() {
                    Sense::Forward => (a, b),
                    Sense::Reversed => (b, a),
                };
                let (p, q) = (point(d, s), point(d, t));
                any.get_or_insert(p);
                let (p, q) = (Vec3::new(p.x, p.y, p.z), Vec3::new(q.x, q.y, q.z));
                sum += p.cross(q);
            }
        }
        let a = sum * 0.5;
        area += a.length();
        if let Some(p0) = any {
            volume += Vec3::new(p0.x, p0.y, p0.z).dot(a) / 3.0;
        }
    }
    Totals {
        faces: d.faces().count(),
        edges: d.edges().count(),
        vertices: d.vertices().count(),
        area,
        volume,
    }
}

fn counts(d: &Draft) -> (usize, usize, usize) {
    (d.faces().count(), d.edges().count(), d.vertices().count())
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * (1.0 + b.abs()), "{a} against {b}");
}

/// The body passes the oracle and `finish`, by the touched check and by the whole one.
fn checked(d: &Draft) {
    let bad = violations(d, Tolerance::default());
    assert!(bad.is_empty(), "the oracle finds {bad:?}");
    if let Err(u) = d.clone().finish(&doc()) {
        panic!("finish refuses: {}", u.cause);
    }
    if let Err(u) = d.clone().finish_checking_all(&doc()) {
        panic!("finish (all) refuses: {}", u.cause);
    }
}

fn cells(n: [usize; 3]) -> usize {
    2 * (n[0] * n[1] + n[1] * n[2] + n[2] * n[0])
}

#[test]
fn a_lattice_box_heals_to_the_box() {
    // A split cube (the pin's `merge_a_split_cube_into_one`) and two unioned boxes
    // (`merge_two_boxes_into_one_block`, here a 2 x 1 x 1 lattice), and bigger cuts: six
    // faces, twelve edges, eight vertices, and the area and volume of the box.
    for (len, n) in [
        ([10.0, 10.0, 10.0], [1, 1, 1]),
        ([10.0, 10.0, 10.0], [2, 1, 1]),
        ([20.0, 10.0, 10.0], [2, 1, 1]),
        ([1.5, 2.0, 3.25], [3, 2, 4]),
        ([4.0, 4.5, 5.0], [5, 5, 5]),
        ([2.0, 3.0, 1.0], [8, 1, 3]),
    ] {
        let mut d = lattice(len, n).draft;
        let before = totals(&d);
        assert_eq!(before.faces, cells(n), "{n:?}");
        let (a, b, c) = (len[0], len[1], len[2]);
        near(before.volume, a * b * c);
        near(before.area, 2.0 * (a * b + b * c + c * a));
        let report = d.heal(&none(), &doc()).unwrap();
        let after = totals(&d);
        assert_eq!(
            (after.faces, after.edges, after.vertices),
            (6, 12, 8),
            "{n:?}"
        );
        near(after.volume, a * b * c);
        near(after.area, 2.0 * (a * b + b * c + c * a));
        assert_eq!(report.faces.len(), cells(n) - 6, "{n:?}");
        assert!(report.left.is_empty(), "{n:?}: {:?}", report.left);
        checked(&d);
        // Healed once, there is nothing left to do.
        let again = d.heal(&none(), &doc()).unwrap();
        assert!(again.faces.is_empty() && again.edges.is_empty() && again.left.is_empty());
    }
}

#[test]
fn a_body_with_nothing_to_merge_is_left_as_it_is() {
    // The pin's `merge_a_box_changes_nothing`: a box of one face a side, and every
    // generated planar kind, whose faces and edges are on surfaces and curves of their own
    // (equal in shape, not in value).
    let mut d = lattice([1.0, 2.0, 3.0], [1, 1, 1]).draft;
    let before = totals(&d);
    let report = d.heal(&none(), &doc()).unwrap();
    assert!(report.faces.is_empty() && report.edges.is_empty() && report.left.is_empty());
    assert_eq!(before, totals(&d));
    for kind in [
        Kind::Block,
        Kind::Prism,
        Kind::QuadSheet,
        Kind::TriSheet,
        Kind::Holed,
        Kind::Cavity,
        Kind::Stack,
        Kind::Checker,
        Kind::Touching,
    ] {
        let mut d = generate(kind, 5, 3).unwrap().draft;
        let before = totals(&d);
        let report = d.heal(&none(), &doc()).unwrap();
        assert!(
            report.faces.is_empty() && report.edges.is_empty(),
            "{kind:?}"
        );
        assert_eq!(before, totals(&d), "{kind:?}");
        checked(&d);
    }
}

#[test]
fn generated_bodies_with_equal_surfaces_stay_valid() {
    // The curved kinds cut their walls into lunes of one surface, the seam lune across a
    // period: whatever merges, the result is a body that passes the check.
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        for n in [1, 2, 3, 5] {
            let mut d = generate(kind, 1, n).unwrap().draft;
            let before = d.faces().count();
            let report = d.heal(&none(), &doc()).unwrap();
            assert!(d.faces().count() <= before, "{kind:?} {n}");
            assert_eq!(
                d.faces().count() + report.faces.len(),
                before,
                "{kind:?} {n}"
            );
            checked(&d);
        }
    }
}

#[test]
fn a_cylinder_cut_into_lunes_merges_its_wall() {
    // The generated cylinder's wall is `n` lunes (one across the seam) and each circle `n`
    // arcs. Healed, the wall is one face with its seam (the other lunes' shared edges go,
    // the seam stays), and the arcs join where their uses' pcurves are equal. The arcs
    // either side of the seam lune's window differ by a whole period in the wall's uv
    // (`start` a turn apart), which is left and listed (`Why::Uses`), not guessed: open.
    for n in [1, 2, 3, 5, 12] {
        let mut d = generate(Kind::Cylinder, 3, n).unwrap().draft;
        let before = d.faces().count();
        let report = d.heal(&none(), &doc()).unwrap();
        assert_eq!(d.faces().count(), 3, "n {n}: {report:?}");
        assert_eq!(report.faces.len(), before - 3, "n {n}");
        assert!(
            report.left.iter().all(|l| l.why == Why::Uses),
            "n {n}: {:?}",
            report.left
        );
        assert!(d.edges().count() <= 5 && d.vertices().count() <= 4, "n {n}");
        checked(&d);
    }
}

#[test]
fn the_asked_edge_goes_and_the_far_twin_stays_as_the_seam() {
    // The generated cylinder's wall in two lunes: they share two lines, one in step in the
    // wall's uv and one a whole turn apart. Whichever of the two is asked goes, and the other
    // stays as the merged wall's seam, as the pin takes one edge out and keeps the other edge
    // between the two faces as the seam.
    let shared = |d: &Draft| -> Vec<EdgeId> {
        d.edges()
            .filter(|e| {
                let faces: BTreeSet<_> = e.fins().map(|f| f.face).collect();
                faces.len() == 2
                    && faces
                        .iter()
                        .all(|&f| !matches!(d.face(f).unwrap().surface(), Surface::Plane(_)))
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let lines = shared(&generate(Kind::Cylinder, 3, 2).unwrap().draft);
    assert_eq!(lines.len(), 2);
    for (asked, far) in [(lines[0], lines[1]), (lines[1], lines[0])] {
        let mut d = generate(Kind::Cylinder, 3, 2).unwrap().draft;
        let m = d.merge_faces_across(asked, &none(), &doc()).unwrap();
        assert_eq!(m.removed, vec![asked]);
        assert!(d.edge(asked).is_none() && d.edge(far).is_some());
        assert_eq!(d.edge(far).unwrap().fins().len(), 2);
        assert!(d.edge(far).unwrap().fins().all(|f| f.face == m.survivor));
        checked(&d);
    }
}

/// Gives all the faces at a pole one collapsed edge, as a face split at its pole has: each
/// generated lune has its own.
fn share_poles(d: &mut Draft) {
    let poles: Vec<(EdgeId, VertexId)> = d
        .edges()
        .filter(|e| e.shape() == Some(&EdgeShape::Collapsed))
        .map(|e| (e.id(), e.start().unwrap().id()))
        .collect();
    let mut first: BTreeMap<VertexId, EdgeId> = BTreeMap::new();
    for (e, v) in poles {
        let keep = *first.entry(v).or_insert(e);
        if keep == e {
            continue;
        }
        let (_, adj) = d.remove_edge(e).unwrap();
        for fin in adj.fins {
            d.edit_face(fin.face, |r| {
                for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == e {
                        u.edge = keep;
                    }
                }
            });
        }
    }
}

#[test]
fn lunes_that_share_their_poles_merge_to_one_face() {
    // Merged, the face passes each pole once, with one use of the pole's edge over the whole
    // turn, and keeps one meridian as its seam.
    for n in [2, 3, 5, 12] {
        let mut d = generate(Kind::Sphere, 3, n).unwrap().draft;
        share_poles(&mut d);
        checked(&d);
        let report = d.heal(&none(), &doc()).unwrap();
        let counts = (d.faces().count(), d.edges().count(), d.vertices().count());
        assert_eq!(counts, (1, 3, 2), "n {n}: {report:?}");
        assert_eq!(d.faces().next().unwrap().uses().count(), 4, "n {n}");
        checked(&d);
    }
}

#[test]
fn a_bar_of_a_thousand_pieces_with_one_kept_cut() {
    // The pin's 4,100-edge bar (`heal_and_offset_face_handle_more_than_max_points`): a
    // 1,025-cell bar, one cut across its top kept: seven faces, 15 edges, ten vertices.
    let n = [1025, 1, 1];
    let l = lattice([1025.0, 10.0, 10.0], n);
    let kept: BTreeSet<EdgeId> = [l.edges[&(1, [500, 0, 1])]].into();
    let mut d = l.draft;
    assert!(d.edges().count() > 4096);
    let report = d.heal(&kept, &doc()).unwrap();
    assert_eq!(counts(&d), (7, 15, 10));
    assert_eq!(report.faces.len(), cells(n) - 7);
    near(totals(&d).volume, 1025.0 * 100.0);
    checked(&d);
}

/// The pieces of the line across the top at `x = x_1`, in a lattice.
fn top_line(l: &Lattice, n: [usize; 3]) -> BTreeSet<EdgeId> {
    (0..n[1]).map(|j| l.edges[&(1, [1, j, n[2]])]).collect()
}

#[test]
fn a_protected_line_keeps_the_faces_apart() {
    // The pin's `merge_keeps_a_picked_edge` (a cube with one face's cut kept: seven faces,
    // fifteen edges, ten vertices): the line crosses the top, which stays two faces; the
    // two cube edges it ends on are split in two; its own pieces are joined, all being
    // protected.
    for (len, n) in [
        ([10.0, 10.0, 10.0], [2, 1, 1]),
        ([10.0, 10.0, 10.0], [2, 2, 2]),
        ([6.0, 5.0, 4.0], [3, 4, 2]),
    ] {
        let l = lattice(len, n);
        let kept = top_line(&l, n);
        let mut d = l.draft;
        let before = totals(&d);
        let report = d.heal(&kept, &doc()).unwrap();
        let after = totals(&d);
        assert_eq!(
            (after.faces, after.edges, after.vertices),
            (7, 15, 10),
            "{n:?}"
        );
        near(after.area, before.area);
        near(after.volume, before.volume);
        // The protected edges survive: one is left, the others absorbed into it.
        let left: Vec<EdgeId> = kept
            .iter()
            .copied()
            .filter(|e| d.edge(*e).is_some())
            .collect();
        assert_eq!(left.len(), 1, "{n:?}");
        let absorbed: BTreeSet<EdgeId> = report
            .edges
            .iter()
            .filter(|j| kept.contains(&j.absorbed))
            .map(|j| j.absorbed)
            .collect();
        assert_eq!(absorbed.len(), kept.len() - 1, "{n:?}");
        for j in &report.edges {
            assert_eq!(
                kept.contains(&j.absorbed),
                kept.contains(&j.survivor),
                "{n:?}"
            );
        }
        assert!(report.left.iter().any(|l| l.why == Why::Protected), "{n:?}");
        checked(&d);
    }
}

#[test]
fn a_protected_id_that_is_not_an_edge_is_refused_before_any_write() {
    // The pin refuses an out-of-range kept index (`Error::Argument`); a typed id says which.
    let mut d = lattice([1.0; 3], [2, 2, 2]).draft;
    let before = totals(&d);
    let ghost = EdgeId::from_raw(99_999);
    let kept: BTreeSet<EdgeId> = [ghost].into();
    let e = d.heal(&kept, &doc()).unwrap_err();
    assert_eq!(e.entity, ghost.into());
    assert!(d.merge_faces(&kept, &doc()).is_err());
    assert!(d.join_edges(&kept, &doc()).is_err());
    assert_eq!(totals(&d), before);
    // A removed edge is as absent as one never made.
    let first = d.edges().next().unwrap().id();
    d.remove_edge(first).unwrap();
    assert!(d.heal(&[first].into(), &doc()).is_err());
}

#[test]
fn a_great_many_protected_edges_are_no_limit() {
    // The pin's point list takes 4,096 kept edges at most; here every edge of a 12-cell and
    // of a 24-cell lattice (1,728 and 6,912 edges) is kept, and nothing merges or joins.
    for k in [12, 24] {
        let mut d = lattice([1.0; 3], [k, k, k]).draft;
        let all: BTreeSet<EdgeId> = d.edges().map(scx_brep::Edge::id).collect();
        let before = totals(&d);
        let report = d.heal(&all, &doc()).unwrap();
        assert!(report.faces.is_empty() && report.edges.is_empty(), "k {k}");
        assert_eq!(totals(&d), before);
    }
}

#[test]
fn a_big_lattice_heals_and_the_parts_agree_with_the_whole() {
    // Faces first and then edges is `heal`'s first round; a second `heal` finds nothing.
    let n = [20, 20, 20];
    let mut d = lattice([1.0, 2.0, 3.0], n).draft;
    let mut parts = d.clone();
    let whole = d.heal(&none(), &doc()).unwrap();
    let faces = parts.merge_faces(&none(), &doc()).unwrap();
    assert_eq!(faces.faces.len(), cells(n) - 6);
    let joined = parts.join_edges(&none(), &doc()).unwrap();
    // Each cube edge of 20 pieces takes 19 joins.
    assert_eq!(joined.edges.len(), 12 * 19);
    assert_eq!(counts(&parts), counts(&d));
    assert_eq!(counts(&d), (6, 12, 8));
    assert_eq!(whole.faces.len(), faces.faces.len());
    near(totals(&d).volume, 6.0);
    near(totals(&d).area, 2.0 * (2.0 + 6.0 + 3.0));
    let again = d.heal(&none(), &doc()).unwrap();
    assert!(again.faces.is_empty() && again.edges.is_empty());
    checked(&d);
}

#[test]
fn named_entities_that_are_not_candidates_are_refused() {
    let l = lattice([1.0; 3], [2, 2, 2]);
    let mut d = l.draft;
    let before = totals(&d);
    // An edge along a cube edge: its two faces are on different planes.
    let corner = l.edges[&(0, [0, 0, 0])];
    assert_eq!(
        d.merge_faces_across(corner, &none(), &doc()),
        Err(Refusal::NotACandidate)
    );
    assert!(matches!(
        d.merge_faces_across(EdgeId::from_raw(99_999), &none(), &doc()),
        Err(Refusal::Absent(_))
    ));
    assert!(matches!(
        d.join_edges_at(VertexId::from_raw(99_999), &none(), &doc()),
        Err(Refusal::Absent(_))
    ));
    // A corner vertex has three edges, not the free vertex of two.
    let v = d.vertices().find(|v| v.edges().count() == 3).unwrap().id();
    assert_eq!(
        d.join_edges_at(v, &none(), &doc()),
        Err(Refusal::NotACandidate)
    );
    // Faces first: a protected edge between two faces on one plane is named and left.
    let mid = l.edges[&(1, [1, 0, 2])];
    let kept: BTreeSet<EdgeId> = [mid].into();
    assert_eq!(
        d.merge_faces_across(mid, &kept, &doc()),
        Err(Refusal::Left(Why::Protected))
    );
    assert_eq!(totals(&d), before);
}

#[test]
fn one_merge_by_name_then_the_rest() {
    let l = lattice([1.0, 2.0, 3.0], [2, 2, 2]);
    let mut d = l.draft;
    let before = totals(&d);
    let e = l.edges[&(1, [1, 0, 2])];
    let m = d.merge_faces_across(e, &none(), &doc()).unwrap();
    assert!(m.survivor < m.absorbed);
    assert_eq!(m.removed, vec![e]);
    assert!(d.face(m.absorbed).is_none() && d.edge(e).is_none());
    let mid = totals(&d);
    assert_eq!(mid.faces, before.faces - 1);
    assert_eq!(mid.edges, before.edges - 1);
    near(mid.area, before.area);
    near(mid.volume, before.volume);
    checked(&d);
    // The same edge now is gone.
    assert!(matches!(
        d.merge_faces_across(e, &none(), &doc()),
        Err(Refusal::Absent(_))
    ));
    d.heal(&none(), &doc()).unwrap();
    assert_eq!(counts(&d), (6, 12, 8));
    checked(&d);
}

#[test]
fn one_join_by_name() {
    // The middle vertex of a cube edge cut in two, once the faces round it are merged.
    let l = lattice([1.0; 3], [2, 1, 1]);
    let mut d = l.draft;
    d.merge_faces(&none(), &doc()).unwrap();
    let a = l.edges[&(0, [0, 0, 0])];
    let b = l.edges[&(0, [1, 0, 0])];
    let v = d.edge(a).unwrap().ends()[1];
    assert_eq!(d.edge(b).unwrap().ends()[0], v);
    let j = d.join_edges_at(v, &none(), &doc()).unwrap();
    assert_eq!((j.survivor, j.absorbed, j.vertex), (a, b, v));
    assert!(d.edge(b).is_none() && d.vertex(v).is_none());
    let EdgeShape::Curve { interval, .. } = d.edge(a).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    assert_eq!((interval.min(), interval.max()), (0.0, 1.0));
    checked(&d);
}

#[test]
fn repeated_splits_keep_the_other_rims_and_both_uses_of_a_seam() {
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Hole, plate};

    let holes = [2., 4., 6., 8.].map(|x| Hole {
        centre: [x, 2.],
        radius: 0.5,
    });
    let made = plate(
        &Frame::WORLD,
        [10., 4.],
        Length::from_mm(2.),
        &holes,
        &doc(),
    )
    .unwrap();
    let body = made.body;
    let top = body.face(made.faces.end).unwrap();
    let rims: Vec<_> = top
        .loops()
        .map(|l| l.uses().next().unwrap().edge().id())
        .collect();
    let seam = body
        .edges()
        .find(|e| {
            let mut fins = e.fins();
            matches!((fins.next(), fins.next()), (Some(a), Some(b)) if a.face == b.face)
        })
        .unwrap()
        .id();
    // Read the cap before editing. The first cut can keep its other loops;
    // a later cut changes one of those, with no read between the cuts.
    let before = top.surface_box().unwrap();
    let mut d = body.edit();
    for edge in [rims[0], rims[1], rims[3], seam] {
        let old = body.edge(edge).unwrap();
        let EdgeShape::Curve { interval, .. } = old.shape() else {
            panic!("a curve")
        };
        let (_, new) = d.split_edge(edge, interval.mid()).unwrap();
        let fins = old.fins().collect::<Vec<_>>();
        for id in [edge, new] {
            assert_eq!(d.edge(id).unwrap().fins().collect::<Vec<_>>(), fins);
        }
    }
    checked(&d);
    let mut cold = d.clone();
    for f in body.faces() {
        cold.face_mut(f.id()).unwrap();
    }
    let (fresh, _) = cold.finish_checking_all(&doc()).unwrap();
    let (got, _) = d.finish(&doc()).unwrap();
    for f in got.faces() {
        let other = fresh.face(f.id()).unwrap();
        assert_eq!(f.uv_box(), other.uv_box());
        assert_eq!(f.surface_box(), other.surface_box());
    }
    let cap = got.face(top.id()).unwrap();
    for i in 1..10 {
        let p = Point2::new(f64::from(i), 2.);
        assert_eq!(cap.contains_uv(p), top.contains_uv(p));
    }
    assert_eq!(top.surface_box(), Some(before));
    assert_eq!(
        cap.loops().map(|l| l.uses().len()).collect::<Vec<_>>(),
        [5, 2, 1, 2, 1]
    );
}

#[test]
fn a_split_edge_is_two_edges_and_joins_back() {
    // A cube edge cut at a quarter (`Draft::split_edge`, row PT200): one more edge and
    // vertex, the faces' area and volume unchanged, and the cut joined back is the edge.
    let l = lattice([1.0; 3], [1, 1, 1]);
    let mut d = l.draft;
    let a = l.edges[&(0, [0, 0, 0])];
    let before = (counts(&d), totals(&d));
    let EdgeShape::Curve { curve, interval } = d.edge(a).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let t = interval.min() + 0.25 * (interval.max() - interval.min());
    let [start, end] = d.edge(a).unwrap().ends();
    let (v, b) = d.split_edge(a, t).unwrap();
    assert_eq!(d.edge(a).unwrap().ends(), [start, v]);
    assert_eq!(d.edge(b).unwrap().ends(), [v, end]);
    assert!((d.vertex(v).unwrap().point() - curve.point(t)).length() < 1e-15);
    let (f, e, n) = before.0;
    assert_eq!(counts(&d), (f, e + 1, n + 1));
    near(totals(&d).area, before.1.area);
    near(totals(&d).volume, before.1.volume);
    checked(&d);
    // a parameter not inside the edge is refused, the draft unchanged
    for t in [interval.min(), t, f64::NAN] {
        let err = d.split_edge(a, t).unwrap_err();
        assert_eq!(err.name(), "split_edge_not_inside");
    }
    assert_eq!(
        d.split_edge(EdgeId::from_raw(99_999), t)
            .unwrap_err()
            .name(),
        "split_edge_absent"
    );
    let j = d.join_edges_at(v, &none(), &doc()).unwrap();
    assert_eq!((j.survivor, j.absorbed), (a, b));
    assert_eq!(counts(&d), before.0);
    checked(&d);
}

/// Several cuts in one pass (`Draft::split_edge_at`, row PF11236) are the cuts made one after the
/// other, in the loops that run along the edge and against it; out of order they change nothing.
#[test]
fn an_edge_cut_at_several_places_is_the_same_as_cut_at_each() {
    let l = lattice([1.0; 3], [1, 1, 1]);
    let a = l.edges[&(0, [0, 0, 0])];
    let mut all = l.draft;
    let mut each = all.clone();
    let before = (counts(&all), totals(&all));
    let EdgeShape::Curve { interval, .. } = all.edge(a).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let at = [0.2, 0.5, 0.7].map(|k| interval.min() + k * interval.length());
    for bad in [[at[1], at[0]], [at[0], at[0]], [at[0], interval.max()]] {
        let err = all.split_edge_at(a, &bad).unwrap_err();
        assert_eq!(err.name(), "split_edge_not_inside");
    }
    assert!(all.split_edge_at(a, &[]).unwrap().is_empty());
    assert_eq!(counts(&all), before.0);

    let cuts = all.split_edge_at(a, &at).unwrap();
    // one after the other, from the start: each cuts the piece the last one made
    let mut last = a;
    let mut one = Vec::new();
    for t in at {
        let (v, new) = each.split_edge(last, t).unwrap();
        one.push((v, new));
        last = new;
    }
    let (f, e, n) = before.0;
    assert_eq!(counts(&all), (f, e + 3, n + 3));
    near(totals(&all).area, before.1.area);
    near(totals(&all).volume, before.1.volume);
    checked(&all);
    let place = |d: &Draft, pieces: &[(VertexId, EdgeId)]| -> Vec<_> {
        core::iter::once(a)
            .chain(pieces.iter().map(|x| x.1))
            .map(|x| {
                let ends = d.edge(x).unwrap().ends();
                ends.map(|v| d.vertex(v).unwrap().point())
            })
            .collect()
    };
    assert_eq!(place(&all, &cuts), place(&each, &one));
    let runs = |d: &Draft, pieces: &[(VertexId, EdgeId)]| -> Vec<Vec<Option<usize>>> {
        let known: Vec<EdgeId> = core::iter::once(a)
            .chain(pieces.iter().map(|x| x.1))
            .collect();
        d.faces()
            .flat_map(|f| f.record().loops.clone())
            .map(|l| {
                (l.uses.iter())
                    .map(|u| known.iter().position(|x| *x == u.edge))
                    .collect()
            })
            .collect()
    };
    assert_eq!(runs(&all, &cuts), runs(&each, &one));
}

#[test]
fn faces_on_other_shells_are_left_and_listed() {
    // Two faces on one surface whose sides are not the same shells are not one face.
    let mut d = lattice([2.0, 1.0, 1.0], [2, 1, 1]).draft;
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    // One quad of a side cut in two, its back side on a shell of its own.
    let faces: Vec<_> = d.faces().map(|f| (f.id(), f.surface().clone())).collect();
    let f = faces
        .iter()
        .find(|(id, s)| faces.iter().any(|(o, t)| o != id && t == s))
        .unwrap()
        .0;
    let [front, _] = d.face(f).unwrap().record().sides;
    d.face_mut(f).unwrap().sides = [front, shell];
    let report = d.merge_faces(&none(), &doc()).unwrap();
    assert!(
        report.left.iter().any(|l| l.why == Why::Sides),
        "{report:?}"
    );
}

#[test]
fn a_disc_in_a_plate_merges_across_its_circle() {
    // A plate cut by a circle: the disc and the annulus share one closed edge, and merging
    // them leaves the plate with no edge inside (the pin's circular split lines). The
    // annulus's inner loop and the disc's only loop are twins and both go.
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let corners = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)];
    let vs: Vec<VertexId> = corners
        .iter()
        .map(|&(x, y)| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                .unwrap()
        })
        .collect();
    let rim = d
        .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
        .unwrap();
    let circle =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
    let round = Extent1d::new(0.0, TAU).unwrap();
    let ring = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: circle.clone(),
                interval: round,
            },
            [rim, rim],
        ))
        .unwrap();
    let mut sides = Vec::new();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    for i in 0..4 {
        let (p, q) = (corners[i], corners[(i + 1) % 4]);
        let line = Line::new(
            Point3::new(p.0, p.1, 0.0),
            Vec3::new(q.0 - p.0, q.1 - p.1, 0.0),
        )
        .unwrap();
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: unit,
                },
                [vs[i], vs[(i + 1) % 4]],
            ))
            .unwrap();
        sides.push((e, Curve::Line(line)));
    }
    let outer_loop: Vec<EdgeUse> = sides
        .iter()
        .map(|(e, c)| EdgeUse::new(*e, Sense::Forward, pcurve(c, unit, &plate)))
        .collect();
    // The hole runs clockwise in the annulus, the disc counter-clockwise.
    let hole = vec![EdgeUse::new(
        ring,
        Sense::Reversed,
        pcurve(&circle, round, &plate),
    )];
    let disc = vec![EdgeUse::new(
        ring,
        Sense::Forward,
        pcurve(&circle, round, &plate),
    )];
    d.add_face(FaceRecord::new(
        plate.clone(),
        [outer, outer],
        vec![LoopRecord::new(outer_loop), LoopRecord::new(hole)],
    ))
    .unwrap();
    d.add_face(FaceRecord::new(
        plate,
        [outer, outer],
        vec![LoopRecord::new(disc)],
    ))
    .unwrap();
    assert_eq!(counts(&d), (2, 5, 5));
    checked(&d);
    let report = d.heal(&none(), &doc()).unwrap();
    assert_eq!(report.faces.len(), 1);
    assert_eq!(counts(&d), (1, 4, 4));
    assert!(d.vertex(rim).is_none() && d.edge(ring).is_none());
    checked(&d);
}

/// Every record of the draft, in id order, as text: two drafts with equal dumps are equal.
fn dump(d: &Draft) -> String {
    let mut s = String::new();
    for f in d.faces() {
        writeln!(s, "{:?} {:?}", f.id(), f.record()).unwrap();
    }
    for e in d.edges() {
        writeln!(s, "{:?} {:?} {:?}", e.id(), e.geometry(), e.adjacency()).unwrap();
    }
    for v in d.vertices() {
        writeln!(s, "{:?}", v.id()).unwrap();
    }
    s
}

/// The vertex ids of a draft, in order.
fn vertex_ids(d: &Draft) -> Vec<VertexId> {
    d.vertices().map(scx_brep::Vertex::id).collect()
}

#[test]
fn joining_a_chain_at_once_equals_the_single_joins() {
    // `join_edges` takes a chain of edges on one curve through free vertices as one join;
    // `join_edges_at` is the single join. Every pair joined by hand, in the order of the
    // vertices, leaves the same body (same records, same ids).
    let cases = [
        ([10.0, 10.0, 10.0], [2, 1, 1]),
        ([6.0, 5.0, 4.0], [3, 4, 2]),
        ([30.0, 5.0, 4.0], [30, 1, 2]),
        ([6.0, 5.0, 4.0], [6, 5, 4]),
    ];
    for (len, n) in cases {
        let l = lattice(len, n);
        let kept = top_line(&l, n);
        for protected in [none(), kept] {
            let mut a = l.draft.clone();
            a.merge_faces(&protected, &doc()).unwrap();
            let mut b = a.clone();
            let joined = a.join_edges(&protected, &doc()).unwrap();
            let mut count = 0;
            let mut still = protected.clone();
            for v in vertex_ids(&b) {
                if let Ok(j) = b.join_edges_at(v, &still, &doc()) {
                    still.remove(&j.absorbed);
                    count += 1;
                }
            }
            assert_eq!(joined.edges.len(), count, "{n:?}");
            assert_eq!(dump(&a), dump(&b), "{n:?} {}", protected.len());
            checked(&a);
        }
    }
    for k in [1, 2, 3, 5, 12] {
        let mut a = generate(Kind::Cylinder, 3, k).unwrap().draft;
        a.merge_faces(&none(), &doc()).unwrap();
        let mut b = a.clone();
        a.join_edges(&none(), &doc()).unwrap();
        for v in vertex_ids(&b) {
            let _ = b.join_edges_at(v, &none(), &doc());
        }
        assert_eq!(dump(&a), dump(&b), "cylinder {k}");
    }
}

#[test]
fn joins_among_some_vertices_leave_every_other() {
    // `join_edges_among` equals the single joins at its vertices, a run of them cut short at
    // one that is not among them, and nothing else goes: every vertex, all but each third,
    // each third, none
    for (len, n) in [([30.0, 5.0, 4.0], [30, 1, 2]), ([6.0, 5.0, 4.0], [6, 5, 4])] {
        let mut start = lattice(len, n).draft;
        start.merge_faces(&none(), &doc()).unwrap();
        let ids = vertex_ids(&start);
        for some in [
            |_: usize| true,
            |i: usize| !i.is_multiple_of(3),
            |i: usize| i.is_multiple_of(3),
            |_: usize| false,
        ] {
            let pick = ids.iter().enumerate().filter(|(i, _)| some(*i));
            let at: BTreeSet<VertexId> = pick.map(|(_, v)| *v).collect();
            let (mut a, mut b) = (start.clone(), start.clone());
            let joined = a.join_edges_among(&at, &doc());
            let mut gone = BTreeSet::new();
            for &v in &at {
                if b.join_edges_at(v, &none(), &doc()).is_ok() {
                    gone.insert(v);
                }
            }
            assert_eq!(joined.edges.len(), gone.len(), "{n:?}");
            assert_eq!(dump(&a), dump(&b), "{n:?} {}", at.len());
            let left: BTreeSet<_> = vertex_ids(&a).into_iter().collect();
            let stay = ids.iter().filter(|v| !gone.contains(v)).copied();
            assert_eq!(left, stay.collect(), "{n:?}");
            checked(&a);
        }
    }
}

#[test]
fn joins_through_one_kept_equal_the_joins_written_anew() {
    // `join_curves_at_kept` with one `kept` over a run of joins (row PF3842: a merged face's
    // uses resolved once, not again at each join) leaves the same body as each join written
    // anew by `join_curves_at`: the same joins, records and ids.
    let lattices = [([30.0, 5.0, 4.0], [30, 1, 2]), ([6.0, 5.0, 4.0], [3, 4, 2])]
        .map(|(len, n)| lattice(len, n).draft);
    let cylinders = [1, 3, 5].map(|k| generate(Kind::Cylinder, 3, k).unwrap().draft);
    for (i, start) in lattices.into_iter().chain(cylinders).enumerate() {
        let mut a = start;
        a.merge_faces(&none(), &doc()).unwrap();
        let mut b = a.clone();
        let mut kept = BTreeMap::new();
        let mut joins = 0;
        for v in vertex_ids(&a) {
            let one = a.join_curves_at(v, &doc());
            let two = b.join_curves_at_kept(
                v,
                &doc(),
                Proofs::Prove,
                &mut kept,
                &mut Budget::unlimited(),
            );
            assert_eq!(one, two, "draft {i}");
            joins += usize::from(one.is_ok());
        }
        // the lattices' long faces join many times; a cylinder of few pieces may join none
        assert!(i >= 2 || joins > 1, "draft {i}: {joins} joins");
        assert_eq!(dump(&a), dump(&b), "draft {i}");
        checked(&b);
    }
}

#[test]
fn a_split_edge_on_another_line_record_joins_back_as_a_line() {
    // `Draft::join_curves_at` on two lines (row PF1025, the pin's `DeleteTopologicalVertex`
    // for curves that are not the same value): a cube edge cut at a quarter, its second
    // piece put on another record of the same line (another origin and speed), which
    // `join_edges_at` leaves. The two join back into one edge whose curve is a line again
    // (the pin's `create_analytic_curve` after its B-spline join), running through the
    // edge's ends, with the cube's counts and `check` clean.
    let l = lattice([1.0; 3], [1, 1, 1]);
    let mut d = l.draft;
    let a = l.edges[&(0, [0, 0, 0])];
    let before = counts(&d);
    let EdgeShape::Curve { curve, interval } = d.edge(a).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let Curve::Line(line) = curve else {
        panic!("a line")
    };
    let [start, end] = d.edge(a).unwrap().ends();
    let t = interval.min() + 0.25 * interval.length();
    let (v, b) = d.split_edge(a, t).unwrap();
    let g = d.edge_mut(b).unwrap();
    let EdgeShape::Curve { interval: iv, .. } = g.shape.clone() else {
        panic!("a curve")
    };
    // the same points: t' = (t - 0.1) / 2 on the new record is t on the old one
    let other = Line::new(line.point(0.1), line.direction() * 2.0).unwrap();
    let iv2 = Extent1d::new((iv.min() - 0.1) / 2.0, (iv.max() - 0.1) / 2.0).unwrap();
    g.shape = EdgeShape::Curve {
        curve: Curve::Line(other),
        interval: iv2,
    };
    for u in [iv2.min(), iv2.max()] {
        assert!((other.point(u) - line.point(2.0 * u + 0.1)).length() <= 1e-15);
    }
    assert!(d.join_edges_at(v, &none(), &doc()).is_err());
    let j = d.join_curves_at(v, &doc()).unwrap();
    assert_eq!((j.survivor, j.absorbed, j.vertex), (a, b, v));
    assert_eq!(counts(&d), before);
    let EdgeShape::Curve {
        curve: joined,
        interval: over,
    } = d.edge(a).unwrap().shape().unwrap().clone()
    else {
        panic!("a curve");
    };
    assert!(matches!(joined, Curve::Line(_)), "{joined:?}");
    assert_eq!(d.edge(a).unwrap().ends(), [start, end]);
    assert!((joined.point(over.min()) - point(&d, start)).length() <= 1e-15);
    assert!((joined.point(over.max()) - point(&d, end)).length() <= 1e-15);
    checked(&d);
}

/// A plate bounded by a line from (0, 0) to (1, 0), a quarter arc of the unit circle about
/// (1, 1) it runs on into, as `arc` (a circle, or its NURBS form), and two more lines; its
/// vertex ids in loop order and its edge ids.
fn line_and_arc_plate(as_nurbs: bool) -> (Draft, Vec<VertexId>, Vec<EdgeId>) {
    plate_with_one_backward(as_nurbs, None)
}

/// [`line_and_arc_plate`] with edge `backward` (by its place in the loop) running the other
/// way: its curve run back over the negated interval, its ends swapped, used reversed.
fn plate_with_one_backward(
    as_nurbs: bool,
    backward: Option<usize>,
) -> (Draft, Vec<VertexId>, Vec<EdgeId>) {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let pts = [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0), (0.0, 1.0)];
    let vs: Vec<VertexId> = pts
        .iter()
        .map(|&(x, y)| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                .unwrap()
        })
        .collect();
    let line = |p: (f64, f64), q: (f64, f64)| {
        Curve::Line(
            Line::new(
                Point3::new(p.0, p.1, 0.0),
                Vec3::new(q.0 - p.0, q.1 - p.1, 0.0),
            )
            .unwrap(),
        )
    };
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let frame = Frame::new(
        Point3::new(1.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
    let quarter = Extent1d::new(-0.5 * PI, 0.0).unwrap();
    let arc = if as_nurbs {
        Curve::Nurbs(Arc::new(circle.nurbs_over(quarter).unwrap()))
    } else {
        circle
    };
    let curves = [
        (line(pts[0], pts[1]), unit),
        (arc, quarter),
        (line(pts[2], pts[3]), unit),
        (line(pts[3], pts[0]), unit),
    ];
    let mut uses = Vec::new();
    let mut ids = Vec::new();
    for (i, (c, iv)) in curves.iter().enumerate() {
        let (c, iv, ends, sense) = if backward == Some(i) {
            (
                c.reversed(),
                iv.negated(),
                [vs[(i + 1) % 4], vs[i]],
                Sense::Reversed,
            )
        } else {
            (c.clone(), *iv, [vs[i], vs[(i + 1) % 4]], Sense::Forward)
        };
        let geom = pcurve(&c, iv, &plate);
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: c,
                    interval: iv,
                },
                ends,
            ))
            .unwrap();
        ids.push(e);
        uses.push(EdgeUse::new(e, sense, geom));
    }
    d.add_face(FaceRecord::new(
        plate,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    checked(&d);
    (d, vs, ids)
}

#[test]
fn a_line_running_on_into_a_longer_spline_joins_into_one_edge() {
    // The vertex between a line and the longer NURBS arc it runs on into joins them (row
    // PF1025; the pin keeps the longer edge and, for a B-spline, joins the B-spline forms
    // of both): one NURBS edge from (0, 0) to (2, 1). Every point of it lies on the line
    // `y = 0` for `x <= 1` or on the unit circle about (1, 1) beyond, and the plate passes
    // the check.
    let (mut d, vs, ids) = line_and_arc_plate(true);
    // the pair are on different curves: `join_edges_at` leaves them
    assert!(d.join_edges_at(vs[1], &none(), &doc()).is_err());
    let j = d.join_curves_at(vs[1], &doc()).unwrap();
    assert_eq!((j.survivor, j.absorbed, j.vertex), (ids[0], ids[1], vs[1]));
    assert_eq!(counts(&d), (1, 3, 3));
    let EdgeShape::Curve { curve, interval } = d.edge(ids[0]).unwrap().shape().unwrap().clone()
    else {
        panic!("a curve");
    };
    assert!(matches!(curve, Curve::Nurbs(_)), "{curve:?}");
    assert_eq!(d.edge(ids[0]).unwrap().ends(), [vs[0], vs[2]]);
    for i in 0..=64 {
        let t = interval.min() + interval.length() * f64::from(i) / 64.0;
        let p = curve.point(t);
        let off = if p.x <= 1.0 {
            p.y.abs()
        } else {
            Vec3::new(p.x - 1.0, p.y - 1.0, 0.0).length() - 1.0
        };
        assert!(off.abs() <= 1e-14 && p.z.abs() <= 1e-15, "{t}: {p:?}");
    }
    checked(&d);
}

#[test]
fn a_line_and_a_spline_that_run_against_each_other_join_into_one_edge() {
    // As the line and the arc above, with one of the two run the other way, so both run out
    // of the vertex or both into it (row PF1819; the pin joins its copies by the ends at the
    // vertex whichever way each runs, `join_copied_curves`): the arc (the higher id) is
    // turned and the two join as before. The line keeps its direction, so the joined edge
    // is the forward join's points, run back where the line was.
    let (mut fwd, _, ids) = line_and_arc_plate(true);
    fwd.join_curves_at(fwd.edge(ids[0]).unwrap().ends()[1], &doc())
        .unwrap();
    let EdgeShape::Curve {
        curve: want,
        interval: want_iv,
    } = fwd.edge(ids[0]).unwrap().shape().unwrap().clone()
    else {
        panic!("a curve");
    };
    for backward in [0, 1] {
        let (mut d, vs, ids) = plate_with_one_backward(true, Some(backward));
        assert!(d.join_edges_at(vs[1], &none(), &doc()).is_err());
        let j = d.join_curves_at(vs[1], &doc()).unwrap();
        assert_eq!((j.survivor, j.absorbed, j.vertex), (ids[0], ids[1], vs[1]));
        assert_eq!(counts(&d), (1, 3, 3));
        let g = d.edge(ids[0]).unwrap();
        let EdgeShape::Curve { curve, interval } = g.shape().unwrap().clone() else {
            panic!("a curve");
        };
        assert!(matches!(curve, Curve::Nurbs(_)), "{curve:?}");
        let ends = if backward == 0 {
            [vs[2], vs[0]]
        } else {
            [vs[0], vs[2]]
        };
        assert_eq!(g.ends(), ends);
        for i in 0..=64 {
            let s = f64::from(i) / 64.0;
            let p = curve.point(interval.min() + interval.length() * s);
            let s = if backward == 0 { 1.0 - s } else { s };
            let q = want.point(want_iv.min() + want_iv.length() * s);
            assert!((p - q).length() <= 1e-14, "{backward} {s}: {p:?} {q:?}");
        }
        checked(&d);
    }
}

#[test]
fn a_join_refused_after_a_turn_leaves_the_draft_as_it_was() {
    // The plate's corner at (0, 0) with its left side run the other way: both edges run
    // out of the corner, so the higher id is turned, and the two lines are not collinear, so
    // the join is refused. The turn is put back with the refusal (row PF1819): the draft is
    // as it was.
    let (mut d, vs, _) = plate_with_one_backward(true, Some(3));
    let before = dump(&d);
    let got = d.join_curves_at(vs[0], &doc());
    assert!(got.is_err(), "{got:?}");
    assert_eq!(dump(&d), before);
    checked(&d);
}

/// A join asked by name at every vertex of a cut box and of the plate, one side of it run either
/// way, by each of the five that join at one vertex: refused, the draft is as it was, its
/// records to the last one; done, the vertex and one edge are gone.
#[test]
fn every_refused_join_leaves_the_draft_as_it_was() {
    let mut drafts = vec![lattice([4.0, 2.0, 1.0], [2, 2, 1]).draft];
    let mut merged = lattice([4.0, 2.0, 1.0], [2, 2, 1]).draft;
    merged.merge_faces(&none(), &doc()).unwrap();
    drafts.push(merged);
    for backward in [None, Some(0), Some(1), Some(2), Some(3)] {
        drafts.push(plate_with_one_backward(true, backward).0);
        drafts.push(plate_with_one_backward(false, backward).0);
    }
    let whole = |d: &Draft| {
        let points: Vec<_> = d.vertices().map(|v| v.record().clone()).collect();
        format!("{}{points:?}", dump(d))
    };
    let (mut refused, mut done) = ([0; 5], [0; 5]);
    for d in &drafts {
        let before = whole(d);
        for v in vertex_ids(d) {
            for way in 0..5 {
                let mut d = d.clone();
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let got = match way {
                    0 => d.join_edges_at(v, &none(), &doc()),
                    1 => d.join_edges_at_anew(v, &doc()),
                    2 => d.join_edges_at_fitting(v, &doc(), budget, stop),
                    3 => d.join_curves_at(v, &doc()),
                    _ => d.join_curves_at_fitting(v, &doc(), Proofs::Prove, budget, stop),
                };
                match got {
                    Ok(j) => {
                        done[way] += 1;
                        assert_eq!(j.vertex, v);
                        assert!(d.vertex(v).is_none() && d.edge(j.absorbed).is_none());
                    }
                    Err(e) => {
                        refused[way] += 1;
                        assert_eq!(whole(&d), before, "{way} {v:?} {e:?}");
                    }
                }
            }
        }
    }
    assert!(refused.iter().all(|&n| n >= 20), "{refused:?}");
    assert!(done.iter().all(|&n| n >= 4), "{done:?}");
}

/// The pin's `a_corner_where_the_edges_turn_is_not_joined` and `a_point_on_the_face_is_no_join`
/// (#31294) on a sheet: the plate's corner at (0, 0), where its two edges turn, is the
/// vertex of exactly two edges but no join; a lone vertex inside the plate (a point marked on
/// the face) has no two edges to join. Each is refused and the draft is as it was.
#[test]
fn a_turning_corner_and_a_point_on_the_face_are_no_joins() {
    let (mut d, vs, _) = plate_with_one_backward(false, None);
    let face = d.faces().next().unwrap().id();
    let point = d
        .add_vertex(VertexRecord::new(Point3::new(0.5, 0.5, 0.0)))
        .unwrap();
    let lone = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [point, point]))
        .unwrap();
    let mark = EdgeUse::new(
        lone,
        Sense::Forward,
        UseGeom::Point(scx_num::vector2d::Point2::new(0.5, 0.5)),
    );
    d.face_mut(face)
        .unwrap()
        .loops
        .push(LoopRecord::new(vec![mark]));
    // (the testkit's oracle reads no lone vertex: the draft is compared as it was instead)
    let before = dump(&d);
    for v in [vs[0], point] {
        assert!(d.join_edges_at(v, &none(), &doc()).is_err(), "{v:?}");
        assert_eq!(dump(&d), before, "{v:?}");
    }
}

#[test]
fn an_edge_split_into_pieces_on_their_own_parameters() {
    // `Draft::split_edge_into` (row PF4052): the plate's NURBS quarter arc cut into three
    // pieces, the first and the rest on the arc's parameter, the last moved onto [0, 1].
    // Two more edges and vertices; each piece holds its own curve over its own interval and
    // its pcurve over the same, at the arc's points; the plate passes the check. Pieces
    // that do not cover the edge are refused, the draft unchanged.
    let (mut d, _, ids) = line_and_arc_plate(true);
    let arc = ids[1];
    let EdgeShape::Curve { curve, interval } = d.edge(arc).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let (a, b) = (lo + 0.25 * (hi - lo), lo + 0.75 * (hi - lo));
    let before = (counts(&d), dump(&d));
    let last = Extent1d::new(b, hi).unwrap();
    let onto = scx_curve::ParamShift::try_affine(-b, hi - b).unwrap();
    let none = scx_curve::ParamShift::NONE;
    for bad in [
        vec![(Extent1d::new(lo, a).unwrap(), none), (last, onto)],
        vec![(Extent1d::new(lo, b).unwrap(), none)],
    ] {
        let err = d.split_edge_into(arc, &bad).unwrap_err();
        assert_eq!(err.name(), "split_edge_not_inside");
        assert_eq!(dump(&d), before.1);
    }
    let pieces = [
        (Extent1d::new(lo, a).unwrap(), none),
        (Extent1d::new(a, b).unwrap(), none),
        (last, onto),
    ];
    let got = d.split_edge_into(arc, &pieces).unwrap();
    assert_eq!(got.len(), 3);
    assert_eq!(got[0], arc);
    let (f, e, n) = before.0;
    assert_eq!(counts(&d), (f, e + 2, n + 2));
    for (&id, &(over, shift)) in got.iter().zip(&pieces) {
        let edge = d.edge(id).unwrap();
        let EdgeShape::Curve {
            curve: c,
            interval: on,
        } = edge.shape().unwrap().clone()
        else {
            panic!("a curve");
        };
        assert_eq!(on, shift.extent(over).unwrap());
        let Curve::Nurbs(n) = &c else { panic!("{c:?}") };
        assert_eq!(n.domain(), on);
        for u in edge.uses().flatten() {
            let UseGeom::Pcurve {
                curve: pc,
                interval: pon,
            } = u.geom()
            else {
                panic!("a pcurve");
            };
            assert_eq!(*pon, on);
            for k in 0..=4 {
                let s = on.min() + on.length() * f64::from(k) / 4.0;
                let t = shift.unapply(s);
                let q = curve.point(t);
                assert!(c.point(s).distance(q) < 1e-12, "{id:?} {s}");
                let uv = pc.point(s);
                assert!((uv.x - q.x).abs() < 1e-12 && (uv.y - q.y).abs() < 1e-12);
            }
        }
    }
    checked(&d);
}

#[test]
fn split_edge_into_with_zero_length_piece_leaves_draft_unchanged() {
    let (mut d, _, ids) = line_and_arc_plate(true);
    let line = ids[0];
    let EdgeShape::Curve { interval, .. } = d.edge(line).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let mid = 0.5 * (lo + hi);
    let before = (counts(&d), dump(&d));
    let none = scx_curve::ParamShift::NONE;
    let bad = [
        (Extent1d::new(lo, mid).unwrap(), none),
        (Extent1d::point(mid).unwrap(), none),
        (Extent1d::new(mid, hi).unwrap(), none),
    ];
    let err = d.split_edge_into(line, &bad).unwrap_err();
    assert_eq!(err.name(), "split_edge_not_inside");
    assert_eq!(counts(&d), before.0);
    assert_eq!(dump(&d), before.1);
}

#[test]
fn split_edge_into_refuses_pending_edge_for_one_piece() {
    use scx_brep::{Draft, VertexRecord};
    use scx_curve::Line;
    let mut d = Draft::new();
    let v0 = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let v1 = d
        .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v0, v1]).unwrap();
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: line,
        interval,
    };
    let err = d
        .split_edge_into(e, &[(interval, scx_curve::ParamShift::NONE)])
        .unwrap_err();
    assert_eq!(err.name(), "split_edge_no_curve");
}

#[test]
fn split_edge_on_wire_keeps_both_pieces_in_shell() {
    use scx_brep::{Draft, RegionId, ShellRecord, VertexRecord};
    use scx_curve::Line;
    let doc = Document::default();
    let mut d = Draft::new();
    let v0 = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let v1 = d
        .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
        .unwrap();
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let wire = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line,
                interval: Extent1d::new(0.0, 2.0).unwrap(),
            },
            [v0, v1],
        ))
        .unwrap();
    let mut shell_rec = ShellRecord::new(RegionId::OUTSIDE);
    shell_rec.wires.push(wire);
    let shell = d.add_shell(shell_rec).unwrap();
    let (_, new_wire) = d.split_edge(wire, 1.0).unwrap();
    let (body, _) = d.finish(&doc).expect("split wire body finishes cleanly");
    let wires: Vec<_> = body
        .shell(shell)
        .unwrap()
        .wires()
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(wires, vec![wire, new_wire]);
}

/// A draft of wires: a straight one from x = 0 to 4 between two others that run on from its ends,
/// all in one shell, and a second shell of a closed circle and a straight one from its vertex. The
/// first edge is the one between the others, then the circle, then the one beside it.
fn wires_in_two_shells() -> (Draft, [ShellId; 2], [EdgeId; 3], [EdgeId; 2]) {
    let mut d = Draft::new();
    let at = |x: f64| VertexRecord::new(Point3::new(x, 0.0, 0.0));
    let vs = [-4.0, 0.0, 4.0, 8.0, 22.0, 26.0].map(|x| d.add_vertex(at(x)).unwrap());
    // the edge from `vs[i]` to the next vertex, on the x axis from there
    let mut line = |i: usize| {
        let from = d.vertex(vs[i]).unwrap().point();
        let shape = EdgeShape::Curve {
            curve: Line::new(from, Vec3::X).unwrap().into(),
            interval: Extent1d::new(0.0, 4.0).unwrap(),
        };
        d.add_edge(EdgeGeom::new(shape, [vs[i], vs[i + 1]]))
            .unwrap()
    };
    let [first, cut, last, other] = [0, 1, 2, 4].map(&mut line);
    let frame = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Circle::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
    let shape = EdgeShape::Curve {
        curve: circle.into(),
        interval: Extent1d::new(0.0, TAU).unwrap(),
    };
    let ring = d.add_edge(EdgeGeom::new(shape, [vs[4], vs[4]])).unwrap();
    let mut shell = |wires: Vec<EdgeId>| {
        let mut rec = ShellRecord::new(RegionId::OUTSIDE);
        rec.wires = wires;
        d.add_shell(rec).unwrap()
    };
    let shells = [shell(vec![first, cut, last]), shell(vec![other, ring])];
    (d, shells, [cut, ring, other], [first, last])
}

/// Wires cut more than once, by `split_edge` and by `split_edge_into`, a closed one among them:
/// each piece follows the one before it in its own shell's list, the others stay where they
/// are, and the body finishes.
#[test]
fn wires_cut_again_stay_in_order_in_their_own_shells() {
    let none = scx_curve::ParamShift::NONE;
    let over = |a: f64, b: f64| (Extent1d::new(a, b).unwrap(), none);
    let (mut d, shells, [cut, ring, other], [first, last]) = wires_in_two_shells();
    let list = |d: &Draft, i: usize| d.shell(shells[i]).unwrap().record().wires.clone();
    // the wire at 2, then its first half at 1 and its second at 3
    let (_, far) = d.split_edge(cut, 2.0).unwrap();
    let (_, near) = d.split_edge(cut, 1.0).unwrap();
    let (_, end) = d.split_edge(far, 3.0).unwrap();
    assert_eq!(list(&d, 0), [first, cut, near, far, end, last]);
    assert_eq!(list(&d, 1), [other, ring]);
    let arcs = d
        .split_edge_into(ring, &[over(0.0, 1.0), over(1.0, 5.0), over(5.0, TAU)])
        .unwrap();
    assert_eq!((arcs.len(), arcs[0]), (3, ring));
    assert_eq!(list(&d, 1), [other, arcs[0], arcs[1], arcs[2]]);
    assert_eq!(list(&d, 0).len(), 6);
    let (body, _) = d.finish(&doc()).map_err(|u| u.cause).unwrap();
    // the pieces of each wire run end to end, the ring's back to its start
    let ends = |e: EdgeId| body.edge(e).unwrap().ends();
    for run in [&[cut, near, far, end][..], &arcs] {
        for w in run.windows(2) {
            assert_eq!(ends(w[0])[1], ends(w[1])[0]);
        }
    }
    assert_eq!(ends(arcs[2])[1], ends(arcs[0])[0]);
}

/// Every refusal of `split_edge_into` that comes after its pieces are read leaves the wires and
/// the plate's records as they were: an empty piece first, in the middle and last, pieces that
/// part, overlap, run backwards or fall short, none at all, and a curve that takes no shift.
#[test]
fn a_refused_split_into_pieces_changes_nothing() {
    let none = scx_curve::ParamShift::NONE;
    let by = scx_curve::ParamShift::try_affine(1.0, 1.0).unwrap();
    let over = |a: f64, b: f64| (Extent1d::new(a, b).unwrap(), none);
    let whole = |d: &Draft| {
        let shells: Vec<_> = d.shells().map(|s| s.record().clone()).collect();
        let points: Vec<_> = d.vertices().map(scx_brep::Vertex::point).collect();
        format!("{} {shells:?} {points:?}", dump(d))
    };
    let try_all = |d: &mut Draft, edge: EdgeId, lo: f64, hi: f64| {
        let mid = 0.5 * (lo + hi);
        let shifted = (Extent1d::new(mid, hi).unwrap(), by);
        let bad = [
            (vec![over(lo, lo), over(lo, hi)], Some(lo)),
            (
                vec![over(lo, mid), over(mid, mid), over(mid, hi)],
                Some(mid),
            ),
            (vec![over(lo, mid), over(mid, hi), over(hi, hi)], Some(hi)),
            (vec![over(lo, mid), over(0.5 * (mid + hi), hi)], Some(lo)),
            (vec![over(lo, mid), over(0.5 * (lo + mid), hi)], Some(lo)),
            (vec![over(mid, hi), over(lo, mid)], Some(lo)),
            (vec![over(lo, mid)], Some(lo)),
            (vec![], Some(lo)),
            (vec![over(lo, mid), shifted], None),
        ];
        for (pieces, at) in bad {
            let before = whole(d);
            let err = d.split_edge_into(edge, &pieces).unwrap_err();
            match at {
                Some(t) => assert_eq!(err, scx_brep::SplitError::NotInside { edge, t }),
                None => assert_eq!(err, scx_brep::SplitError::Piece { edge }),
            }
            assert_eq!(whole(d), before, "{pieces:?}");
        }
    };
    let (mut d, _, [cut, ring, _], _) = wires_in_two_shells();
    try_all(&mut d, cut, 0.0, 4.0);
    try_all(&mut d, ring, 0.0, TAU);
    let (mut d, _, ids) = line_and_arc_plate(true);
    let EdgeShape::Curve { interval, .. } = d.edge(ids[0]).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    try_all(&mut d, ids[0], interval.min(), interval.max());
}

#[test]
fn a_split_spline_arc_joins_back_as_a_circle() {
    // The plate's NURBS quarter arc split in two, its second piece on its own record, and
    // joined back (row PF1025): both pieces are B-splines, so the pin joins their B-spline
    // forms and reads the joined curve back as the circle it is (`create_analytic_curve`,
    // row PT902): with recorded edges, one circle edge on the unit circle about (1, 1), a
    // quarter turn, through the arc's ends.
    let (mut d, _, ids) = line_and_arc_plate(true);
    let ends = d.edge(ids[1]).unwrap().ends();
    let EdgeShape::Curve { interval, .. } = d.edge(ids[1]).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let (v, b) = d.split_edge(ids[1], interval.mid()).unwrap();
    // the second piece on its own record, so that `join_edges_at`'s run-on does not apply
    let g = d.edge_mut(b).unwrap();
    let EdgeShape::Curve {
        curve,
        interval: iv,
    } = g.shape.clone()
    else {
        panic!("a curve")
    };
    let own = curve.nurbs_over(iv).unwrap();
    g.shape = EdgeShape::Curve {
        interval: own.domain(),
        curve: Curve::Nurbs(Arc::new(own)),
    };
    assert!(d.join_edges_at(v, &none(), &doc()).is_err());
    // an exact pair keeps the joined B-spline: the arc is within a scaled zero of it, and an
    // exact edge has no accuracy to grow
    let mut exact = d.clone();
    let kept = exact.join_curves_at(v, &doc()).unwrap().survivor;
    let EdgeShape::Curve { curve, .. } = exact.edge(kept).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    assert!(matches!(curve, Curve::Nurbs(_)), "{curve:?}");
    for e in [ids[1], b] {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    let survivor = d.join_curves_at(v, &doc()).unwrap().survivor;
    assert_eq!(d.edge(survivor).unwrap().ends(), ends);
    let EdgeShape::Curve { curve, interval } = d.edge(survivor).unwrap().shape().unwrap().clone()
    else {
        panic!("a curve");
    };
    let Curve::Circle(c) = &curve else {
        panic!("{curve:?}")
    };
    assert!((c.radius().mm() - 1.0).abs() <= 1e-12);
    assert!(c.frame().origin().distance(Point3::new(1.0, 1.0, 0.0)) <= 1e-12);
    assert!((interval.length() - 0.5 * PI).abs() <= 1e-12);
    checked(&d);
}

/// The plate's spline arc split in two at its middle, a control point of the second piece moved
/// 1e-13 in the plate's plane: the draft, the vertex between the pieces, the arc's ends and the
/// pieces.
fn nudged_pair() -> (Draft, VertexId, [VertexId; 2], [EdgeId; 2]) {
    let (mut d, _, ids) = line_and_arc_plate(true);
    let ends = d.edge(ids[1]).unwrap().ends();
    let EdgeShape::Curve { interval, .. } = d.edge(ids[1]).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    let (v, b) = d.split_edge(ids[1], interval.mid()).unwrap();
    let g = d.edge_mut(b).unwrap();
    let EdgeShape::Curve {
        curve,
        interval: iv,
    } = g.shape.clone()
    else {
        panic!("a curve")
    };
    let own = curve.nurbs_over(iv).unwrap();
    let mut points = own.points().to_vec();
    let mid = points.len() / 2;
    points[mid][0] += 1e-13;
    let nudged = NurbsCurve::new(
        own.knot_vector().clone(),
        points,
        own.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    g.shape = EdgeShape::Curve {
        interval: nudged.domain(),
        curve: Curve::Nurbs(Arc::new(nudged)),
    };
    (d, v, ends, [ids[1], b])
}

/// Row PF11522: a join of two splines pays for its ends' enclosures at their knots before it, one
/// unit an end at degree 2, and one the budget does not cover leaves the draft as it was.
#[test]
fn a_join_of_two_splines_pays_for_its_ends_first() {
    let (mut d, v, _, pieces) = nudged_pair();
    let mut join = |units: u64| {
        let (mut budget, mut kept) = (Budget::new(units), BTreeMap::new());
        let got = d.join_curves_at_kept(v, &doc(), Proofs::Prove, &mut kept, &mut budget);
        let live = pieces.iter().filter(|&&e| d.edge(e).is_some()).count();
        (got, budget.used(), live)
    };
    let (got, _, live) = join(3);
    assert!(
        matches!(got, Err(Refusal::Exhausted(x)) if x.limit == 3),
        "{got:?}"
    );
    assert_eq!(live, 2);
    let (got, used, live) = join(4);
    assert!(got.is_ok(), "{got:?}");
    assert_eq!((used, live), (4, 1));
}

#[test]
fn an_exact_pair_whose_joint_knot_moves_a_hair_records_the_move() {
    // PF2139 (ruled 12-06): the joint knot of two exact pieces whose removal moves the curve a
    // hair (rounding, here a control point of the second piece moved 1e-13 in the plate's
    // plane) comes out, and its certified removal bound is the joined edge's record. Before,
    // an exact pair kept a joint that moved anything, and that span failed Full's InnerPoles.
    let (mut d, v, ends, _) = nudged_pair();
    let kept = d.join_curves_at(v, &doc()).unwrap().survivor;
    assert_eq!(d.edge(kept).unwrap().ends(), ends);
    let EdgeShape::Curve { curve, interval } = d.edge(kept).unwrap().shape().unwrap().clone()
    else {
        panic!("a curve");
    };
    let Curve::Nurbs(n) = &curve else {
        panic!("{curve:?}")
    };
    // the joint is gone: the quarter arc's one span, no interior knot
    let (lo, hi) = (n.domain().min(), n.domain().max());
    assert!(
        n.knots().iter().all(|&k| k == lo || k == hi),
        "{:?}",
        n.knots()
    );
    let rec = *d.edge(kept).unwrap().accuracy().unwrap();
    let Basis::Certified(c) = rec.basis else {
        panic!("{rec:?}")
    };
    assert_eq!(c.bound, rec.acc.length());
    let bound = rec.acc.length().mm();
    assert!(
        bound > 0.0 && bound <= 1e-3 * doc().resolution().zone().mm(),
        "{bound}"
    );
    // the joined curve lies within its record of the arc it was split from
    for i in 0..=64 {
        let p = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
        let off = (p.distance(Point3::new(1.0, 1.0, 0.0)) - 1.0).abs();
        assert!(off <= bound + 1e-15, "{off} past {bound}");
    }
    checked(&d);
}

#[test]
fn a_joint_knot_s_removal_counts_what_the_pieces_already_stood_off() {
    // PF7592: the pieces have no accuracy of their own, but one's uses say it stands 3e-9 off its
    // faces. Taking the joint knot out moves the curve by some 1e-13 more: the joined edge stated
    // that move alone.
    let (mut d, v, _, [_, second]) = nudged_pair();
    let stood = Accuracy::new(Length::from_mm(3e-9)).unwrap();
    let faces: Vec<_> = d.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        d.edit_face(f, |r| {
            for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                if u.edge == second {
                    u.bound = Some(Arc::new(Recorded {
                        acc: stood,
                        basis: Basis::Measured,
                    }));
                }
            }
        })
        .unwrap();
    }
    let kept = d.join_curves_at(v, &doc()).unwrap().survivor;
    let rec = *d.edge(kept).unwrap().accuracy().unwrap();
    assert!(rec.acc.length().mm() > 3e-9, "{rec:?}");
    // a measured input makes no certificate
    assert_eq!(rec.basis, Basis::Measured);
}

/// Row PF8014: neither piece states an accuracy, and both stand `low` over the plate. The edge
/// they join into with their joint knot out states that, whether no use has a bound, or the first
/// piece's or the second's has a finer one: a use with none is within the resolution, not exact.
/// Under `Proofs::Sample` twice what is seen is stated and owed, or the same proof as under
/// `Proofs::Prove` where that twice is past the resolution.
#[test]
fn a_joint_knot_s_removal_counts_how_far_pieces_that_state_nothing_stand_off() {
    let deferred = Basis::Deferred {
        owed: Owed::PcurveEdgeGap,
    };
    let cases = [
        (2e-6, Proofs::Prove, false),
        (2e-6, Proofs::Sample, true),
        (6e-6, Proofs::Sample, false),
    ];
    for (low, proofs, seen) in cases {
        for bounded in [None, Some(0), Some(1)] {
            let what = format!("{low} under {proofs:?}, {bounded:?} has a bound");
            let (mut d, v, _, pieces) = nudged_pair();
            let f = d.faces().next().unwrap().id();
            let under = Frame::new(Point3::new(0.0, 0.0, -low), Vec3::Z, Vec3::X).unwrap();
            d.edit_face(f, |r| {
                r.surface = Surface::Plane(Plane::new(under));
                for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                    if bounded.is_some_and(|i: usize| u.edge == pieces[i]) {
                        u.bound = Some(stands_off(3e-9));
                    }
                }
            })
            .unwrap();
            // the exact writer takes no curve past half the resolution off its face
            let joined = if low > 5e-6 {
                let mut budget = Budget::new(1 << 20);
                d.join_curves_at_fitting(v, &doc(), proofs, &mut budget, &Stop::new())
            } else {
                d.join_curves_at_kept(
                    v,
                    &doc(),
                    proofs,
                    &mut BTreeMap::new(),
                    &mut Budget::unlimited(),
                )
            };
            let kept = joined.unwrap().survivor;
            let rec = *d.edge(kept).unwrap().accuracy().unwrap();
            let told = rec.acc.length().mm();
            let least = if seen { 2.0 * low } else { low };
            assert!((least..least + 1e-7).contains(&told), "{what}: {told}");
            if seen {
                assert_eq!(rec.basis, deferred, "{what}");
            } else {
                assert!(
                    matches!(rec.basis, Basis::Certified(c) if c.claim == Claim::CurveOnSurfaces),
                    "{what}: {rec:?}"
                );
            }
        }
    }
}

#[test]
fn a_longer_circle_does_not_take_a_line() {
    // The same plate with the arc a circle: the pin keeps the longer edge, the arc, and an
    // ellipse joins only an arc of itself (`Ellipse::join_with`), so the pair is left, the
    // draft unchanged.
    let (mut d, vs, _) = line_and_arc_plate(false);
    let before = dump(&d);
    assert_eq!(
        d.join_curves_at(vs[1], &doc()),
        Err(Refusal::Left(Why::Curves))
    );
    assert_eq!(dump(&d), before);
}

/// A disc of radius 1 whose rim is two arcs, the first on another record of the same circle and
/// ending `short_by` before the second starts, each recorded `record`; the vertex between them
/// there, the two edges and the second's circle.
fn disc_of_two_arcs(
    short_by: f64,
    record: Option<Recorded>,
) -> (Draft, VertexId, [EdgeId; 2], Curve) {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let circle =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
    let turned = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let other = Curve::Circle(Circle::new(turned, Length::from_mm(1.0), Sense::Forward).unwrap());
    let half = std::f64::consts::FRAC_PI_2;
    let (a, b) = (0.0, 2.0);
    let p = |t: f64| circle.point(t);
    let va = d.add_vertex(VertexRecord::new(p(a))).unwrap();
    let vb = d.add_vertex(VertexRecord::new(p(b))).unwrap();
    // the long arc [2, 2 pi] on `circle`, the short one [0, 2] on `other` as [-pi/2, 2 - pi/2]
    let long = Extent1d::new(b, TAU).unwrap();
    let short = Extent1d::new(a - half, b - half - short_by).unwrap();
    assert!((other.point(short.min()) - p(a)).length() <= 1e-15);
    assert!((other.point(short.max()) - p(b)).length() <= short_by + 1e-15);
    // each recorded to a micron's thousandth: the move onto the kept circle is recorded
    let recorded = |curve: &Curve, interval, ends| {
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        );
        g.accuracy = record.map(Arc::new);
        g
    };
    let e0 = d.add_edge(recorded(&other, short, [va, vb])).unwrap();
    let e1 = d.add_edge(recorded(&circle, long, [vb, va])).unwrap();
    let uses = vec![
        EdgeUse::new(e0, Sense::Forward, pcurve(&other, short, &plate)),
        EdgeUse::new(e1, Sense::Forward, pcurve(&circle, long, &plate)),
    ];
    d.add_face(FaceRecord::new(
        plate,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    (d, vb, [e0, e1], circle)
}

#[test]
fn an_arc_split_onto_another_circle_record_joins_back_as_the_circle() {
    // A disc's rim cut in two arcs, the second on another record of the same circle (its
    // frame turned a quarter about the axis, the parameters moved to match): the longer
    // arc's circle is kept and run on over the other (`Ellipse::join_with`), one circle
    // edge again.
    let (mut d, vb, [e0, e1], circle) = disc_of_two_arcs(
        0.0,
        Some(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            basis: Basis::Measured,
        }),
    );
    checked(&d);
    let va = d.edge(e0).unwrap().ends()[0];
    let j = d.join_curves_at(vb, &doc()).unwrap();
    assert_eq!((j.survivor, j.absorbed), (e0, e1));
    assert_eq!(counts(&d), (1, 1, 1));
    let EdgeShape::Curve { curve, interval } = d.edge(e0).unwrap().shape().unwrap().clone() else {
        panic!("a curve");
    };
    assert_eq!(curve, circle);
    assert!((interval.length() - TAU).abs() <= 1e-15);
    assert_eq!(d.edge(e0).unwrap().ends(), [va, va]);
    // grown by no more than rounding
    let acc = d
        .edge_mut(e0)
        .unwrap()
        .accuracy
        .clone()
        .unwrap()
        .acc
        .length()
        .mm();
    assert!((1e-9..=1.0001e-9).contains(&acc), "{acc}");
    checked(&d);
}

#[test]
fn a_certificate_does_not_follow_a_curve_that_moved() {
    // The same disc, the arcs 3e-6 apart at the vertex, on two equal certified records: equal
    // records are kept as they are where nothing moves, but the joined circle covers the gap,
    // which no certificate of either arc speaks of.
    let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    let certified = Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: acc.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    let (mut d, v, _, _) = disc_of_two_arcs(3e-6, Some(certified));
    let kept = d.join_curves_at(v, &doc()).unwrap().survivor;
    let rec = *d.edge(kept).unwrap().accuracy().unwrap();
    let Basis::Unproven(c) = rec.basis else {
        panic!("{rec:?}")
    };
    assert_eq!(c.bound, rec.acc.length());
    assert!(rec.acc.length().mm() >= 3e-6, "{rec:?}");
}

#[test]
fn a_gap_along_a_line_is_stated_wherever_the_line_stands() {
    // An edge of a block along x cut at 7, the second piece on another line record starting at 7,
    // on [h, 2]: every coordinate a double. At h = 0 the two meet in one point and keep
    // their certificate. At h = 2^-18 the joined edge covers a gap of 3.8e-6 neither had, which
    // two edges with no record do not take. The edge's y, 0 or 2^32, has no say in it.
    let zero = Length::from_mm(0.0);
    let exact = Recorded {
        acc: Accuracy::new(zero).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: zero,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    let far = 4_294_967_296.0;
    let step = 1.0 / 262_144.0;
    let places = [(0.0, 0.0), (far, 0.0), (0.0, step), (far, step)];
    for (y, h, record) in places
        .iter()
        .flat_map(|&(y, h)| [(y, h, Some(exact)), (y, h, None)])
    {
        let l = lattice([9.0, far, 1.0], [1, 1, 1]);
        let mut d = l.draft;
        let a = l.edges[&(0, [0, usize::from(y != 0.0), 0])];
        let (v, b) = d.split_edge(a, 7.0).unwrap();
        let other = Line::new(Point3::new(7.0, y, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        d.edge_mut(b).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Line(other),
            interval: Extent1d::new(h, 2.0).unwrap(),
        };
        for e in [a, b] {
            d.edge_mut(e).unwrap().accuracy = record.map(Arc::new);
        }
        let faces: Vec<_> = d.faces().map(scx_brep::Face::id).collect();
        for f in faces {
            d.write_pcurves(f, &doc()).unwrap();
        }
        let joined = d.join_curves_at(v, &doc());
        if h > 0.0 && record.is_none() {
            assert_eq!(joined, Err(Refusal::Left(Why::Interval)), "y {y}");
            continue;
        }
        let rec = d
            .edge(joined.unwrap().survivor)
            .unwrap()
            .accuracy()
            .copied();
        if h == 0.0 {
            assert_eq!(rec, record, "y {y}");
            continue;
        }
        let rec = rec.unwrap();
        let Basis::Unproven(c) = rec.basis else {
            panic!("y {y}: {rec:?}")
        };
        assert_eq!(c.bound, rec.acc.length());
        let acc = c.bound.mm();
        assert!(acc >= h && acc <= h * (1.0 + 1e-12), "y {y}: {acc}");
    }
}

#[test]
fn a_short_chord_over_a_long_arc_is_not_joined() {
    // Two arcs of the ellipse (5 cos t, 0.0001 sin t), up to t = -0.04 and on from 0.04, closed
    // by a line: their ends stand 8e-6 apart across the ellipse's tip, which runs 0.004 past
    // both. The joined arc would hold the tip.
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let (a, b) = (Length::from_mm(5.0), Length::from_mm(1e-4));
    let c = Curve::Ellipse(Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap());
    let (p, q) = (c.point(-2.0), c.point(1.0));
    let joint = Point3::new(c.point(0.04).x, 0.0, 0.0);
    let vs = [p, joint, q].map(|x| d.add_vertex(VertexRecord::new(x)).unwrap());
    let parts = [
        (c.clone(), -2.0, -0.04),
        (c, 0.04, 1.0),
        (Curve::Line(Line::new(q, p - q).unwrap()), 0.0, 1.0),
    ];
    let mut uses = Vec::new();
    for (i, (curve, lo, hi)) in parts.into_iter().enumerate() {
        let interval = Extent1d::new(lo, hi).unwrap();
        let on = pcurve(&curve, interval, &plate);
        let mut g = EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            [vs[i], vs[(i + 1) % 3]],
        );
        g.accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-8)).unwrap(),
            basis: Basis::Measured,
        }));
        uses.push(EdgeUse::new(d.add_edge(g).unwrap(), Sense::Forward, on));
    }
    d.add_face(FaceRecord::new(
        plate,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    let before = dump(&d);
    assert_eq!(
        d.join_curves_at(vs[1], &doc()),
        Err(Refusal::Left(Why::Interval))
    );
    assert_eq!(dump(&d), before);
}

#[test]
fn exact_arcs_a_hair_apart_join_with_the_gap_as_their_record() {
    // Two arcs of the unit circle with no record, 4e-9 apart: under a thousandth of the zone, so
    // they join and the joined edge says so. At 3e-6 they are left.
    let (mut d, v, _, _) = disc_of_two_arcs(4e-9, None);
    let kept = d.join_curves_at(v, &doc()).unwrap().survivor;
    let rec = *d.edge(kept).unwrap().accuracy().unwrap();
    assert!(matches!(rec.basis, Basis::Certified(c) if c.bound == rec.acc.length()));
    let acc = rec.acc.length().mm();
    assert!((4e-9..4.001e-9).contains(&acc), "{acc}");
    let (mut d, v, _, _) = disc_of_two_arcs(3e-6, None);
    let left = Err(Refusal::Left(Why::Interval));
    assert_eq!(d.join_curves_at(v, &doc()), left);
}

/// A disc of radius 50 whose rim is exact arcs of one circle, each on a record of its own: each
/// arc's angles about the centre, end to end, and its frame's turn. Its vertices, the first arc's
/// start first, and its edges.
fn rim_of_arcs(arcs: &[(f64, f64, f64)]) -> (Draft, Vec<VertexId>, Vec<EdgeId>) {
    rim_at(Point3::new(0.0, 0.0, 0.0), 50.0, arcs, None)
}

/// [`rim_of_arcs`] about `centre` at radius `r`, each arc's use on the disc with the record `bound`.
fn rim_at(
    centre: Point3,
    r: f64,
    arcs: &[(f64, f64, f64)],
    bound: Option<&Arc<Recorded>>,
) -> (Draft, Vec<VertexId>, Vec<EdgeId>) {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let vs: Vec<VertexId> = arcs
        .iter()
        .map(|&(a, _, _)| {
            let (s, c) = scx_num::fmath::sin_cos(a);
            d.add_vertex(VertexRecord::new(centre + Vec3::new(r * c, r * s, 0.0)))
                .unwrap()
        })
        .collect();
    let mut es = Vec::new();
    let mut uses = Vec::new();
    for (i, &(a, b, turn)) in arcs.iter().enumerate() {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let frame = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(c, s, 0.0)).unwrap();
        let curve = Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
        let interval = Extent1d::new(a - turn, b - turn).unwrap();
        let g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            [vs[i], vs[(i + 1) % vs.len()]],
        );
        let e = d.add_edge(g).unwrap();
        es.push(e);
        let mut u = EdgeUse::new(e, Sense::Forward, pcurve(&curve, interval, &plate));
        u.bound = bound.cloned();
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        plate,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    (d, vs, es)
}

/// The one edge of `d` after its join: its curve's run, its certified record's bound (0 where
/// it has none), and its face's use of it, which runs over the edge's own interval and lifts
/// onto the edge.
fn joined_rim(d: &Draft, e: EdgeId) -> (Extent1d, f64) {
    let edge = d.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape().unwrap().clone() else {
        panic!("a curve");
    };
    let bound = edge.accuracy().map_or(0.0, |r| {
        let Basis::Certified(c) = r.basis else {
            panic!("{r:?}")
        };
        // the pieces were read off each face alone (row PF8176)
        assert_eq!(c.claim, Claim::CurveOnSurfaces);
        assert_eq!(c.bound, r.acc.length());
        c.bound.mm()
    });
    let mut uses = 0;
    for f in d.faces() {
        for u in f.record().loops.iter().flat_map(|l| &l.uses) {
            if u.edge != e {
                continue;
            }
            uses += 1;
            let UseGeom::Pcurve {
                curve: pc,
                interval: over,
            } = &u.geom
            else {
                panic!("a pcurve")
            };
            assert_eq!(*over, interval);
            // two points read from one circle, to the coordinates' rounding
            let read = 4.0 * f64::EPSILON * (curve.point(0.0).to_vec().length() + 100.0);
            let allowed = read + u.bound.as_ref().map_or(0.0, |r| r.acc.length().mm());
            for i in 0..=64 {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                let p = pc.point(t);
                let off = curve.point(t).distance(Point3::new(p.x, p.y, 0.0));
                assert!(off <= allowed, "{off} past {allowed}");
            }
        }
    }
    assert_eq!(uses, 1);
    (interval, bound)
}

#[test]
fn two_exact_arcs_on_two_records_join_with_the_whole_move_recorded() {
    // Row PF7072 (review 1222xO): the ring's two arcs stop 4e-12 of a turn short of each other
    // at their one vertex. The joined edge closes there, and its certified record is no less
    // than the 2e-10 that takes; the kept arc first and the kept arc second.
    let short = 4e-12;
    let joints = [
        [(0.0, 4.0, 0.0), (4.0, TAU - short, 0.5)],
        [(short, 2.0, 0.5), (2.0, TAU, 0.0)],
    ];
    for arcs in joints {
        let (mut d, vs, es) = rim_of_arcs(&arcs);
        checked(&d);
        let j = d.join_curves_at(vs[1], &doc()).unwrap();
        assert_eq!((j.survivor, j.absorbed), (es[0], es[1]));
        assert_eq!(counts(&d), (1, 1, 1));
        assert_eq!(d.edge(es[0]).unwrap().ends(), [vs[0], vs[0]]);
        let (interval, bound) = joined_rim(&d, es[0]);
        assert!((interval.length() - TAU).abs() <= 1e-15);
        let gap = 50.0 * short;
        assert!((0.99 * gap..=1.02 * gap).contains(&bound), "{bound}");
        checked(&d);
    }
}

#[test]
fn an_exact_arc_pair_moved_past_the_joints_share_keeps_its_vertex() {
    // The ends at the vertex 5e-6 apart, within the resolution, on an arc of three so that no
    // ring closes: the bridge is past a thousandth of the gap, so the split stays as it is.
    let gap = 1e-7;
    for (at, arcs) in [
        (1, [(0.0, 4.0, 0.0), (4.0 + gap, 5.0, 0.5), (5.0, TAU, 0.0)]),
        (2, [(5.0, TAU, 0.0), (0.0, 1.0, 0.5), (1.0 + gap, 5.0, 0.0)]),
    ] {
        let (mut d, vs, _) = rim_of_arcs(&arcs);
        let before = dump(&d);
        assert_eq!(
            d.join_curves_at(vs[at], &doc()),
            Err(Refusal::Left(Why::Interval))
        );
        assert_eq!(dump(&d), before);
    }
    // the same arcs met to rounding join, with a record of rounding alone
    let (mut d, vs, es) = rim_of_arcs(&[(0.0, 4.0, 0.0), (4.0, 5.0, 0.5), (5.0, TAU, 0.0)]);
    d.join_curves_at(vs[1], &doc()).unwrap();
    let (interval, bound) = joined_rim(&d, es[0]);
    assert!((interval.length() - 5.0).abs() <= 1e-14);
    assert!(bound < 2e-12, "{bound}");
    checked(&d);
}

/// A certified record of a use standing `mm` off its face.
fn stands_off(mm: f64) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound: acc.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

#[test]
fn a_gap_two_equal_far_points_hide_is_in_the_joined_edges_record() {
    // Review 1227G: one circle about (2^31, 2^31, 0), its second arc 1e-10 rad past the first's
    // end. The two ends there round to one point; the arc run over the gap is 5e-9 long.
    let far = 2_147_483_648.0;
    let centre = Point3::new(far, far, 0.0);
    let arcs = [(0.0, 4.0, 0.0), (4.0 + 1e-10, TAU, 0.0)];
    let gap = 50.0 * 1e-10;
    for off in [0.0, 1e-9] {
        let bound = (off > 0.0).then(|| stands_off(off));
        let (mut d, vs, es) = rim_at(centre, 50.0, &arcs, bound.as_ref());
        let shapes: Vec<_> = es
            .iter()
            .map(|&e| d.edge(e).unwrap().shape().unwrap().clone())
            .collect();
        let [
            EdgeShape::Curve {
                curve: c0,
                interval: i0,
            },
            EdgeShape::Curve {
                curve: c1,
                interval: i1,
            },
        ] = &shapes[..]
        else {
            panic!("two curves")
        };
        assert_eq!(c0.point(i0.max()), c1.point(i1.min()));
        d.join_curves_at(vs[1], &doc()).unwrap();
        assert_eq!(counts(&d), (1, 1, 1));
        let (interval, bound) = joined_rim(&d, es[0]);
        assert!((interval.length() - TAU).abs() <= 1e-15);
        assert!(
            (0.999 * gap + off..=1.01 * gap + off).contains(&bound),
            "{off}: {bound}"
        );
    }
}

#[test]
fn a_run_on_over_one_circle_records_the_gap_its_parameter_slack_takes_in() {
    // Review 1227G: arcs of one circle 4e-12 rad apart, inside the parameter's slack: 4e-9 mm at
    // a radius of 1000, which the joined edge records, and 4e-6 at a million, which it may not
    // move by. The second arc on the first's own turn, or the one before.
    let origin = Point3::new(0.0, 0.0, 0.0);
    let apart = 4e-12;
    let arcs = |turn: f64, apart: f64| {
        [
            (0.0, 4.0, 0.0),
            (4.0 + apart - turn, 5.0 - turn, 0.0),
            (5.0 - turn, TAU - turn, 0.0),
        ]
    };
    for turn in [0.0, TAU] {
        for whole in [false, true] {
            let join = |d: &mut Draft, v: VertexId| {
                if whole {
                    d.join_curves_at(v, &doc())
                } else {
                    d.join_edges_at(v, &none(), &doc())
                }
            };
            let (mut d, vs, es) = rim_at(origin, 1e3, &arcs(turn, apart), None);
            join(&mut d, vs[1]).unwrap();
            let (interval, bound) = joined_rim(&d, es[0]);
            assert!((interval.length() - 5.0).abs() < 1e-11);
            let gap = 1e3 * apart;
            assert!(
                (0.999 * gap..1.01 * gap).contains(&bound),
                "{turn}: {bound}"
            );

            let off = stands_off(1e-9);
            let (mut d, vs, es) = rim_at(origin, 1e3, &arcs(turn, apart), Some(&off));
            join(&mut d, vs[1]).unwrap();
            let (_, bound) = joined_rim(&d, es[0]);
            assert!(bound >= 0.999 * gap + 1e-9, "{turn}: {bound}");

            let (mut d, vs, _) = rim_at(origin, 1e6, &arcs(turn, apart), None);
            let before = dump(&d);
            assert_eq!(join(&mut d, vs[1]), Err(Refusal::Left(Why::Interval)));
            assert_eq!(dump(&d), before);

            // one parameter leaves nothing between them and the edge stays exact; a turn on, the
            // turn's own rounding is recorded
            let (mut d, vs, es) = rim_at(origin, 50.0, &arcs(turn, 0.0), None);
            join(&mut d, vs[1]).unwrap();
            let (_, bound) = joined_rim(&d, es[0]);
            assert!(
                bound < 1e-12 && (bound == 0.0) == (turn == 0.0),
                "{turn}: {bound}"
            );
        }
        // the whole chain at once
        let (mut d, vs, es) = rim_at(origin, 1e3, &arcs(turn, apart), None);
        let healed = d.join_edges(&BTreeSet::new(), &doc()).unwrap();
        assert_eq!(healed.edges.len(), 2, "{turn}");
        let e = d.edges().next().unwrap();
        assert!(es.contains(&e.id()) && vs.len() == 3);
        let bound = e.accuracy().unwrap().acc.length().mm();
        assert!(bound >= 0.999e3 * apart && bound < 1e-8, "{turn}: {bound}");
        // a chain whose last arc alone stands off its face, by more than the first two's record
        let off = stands_off(1e-6);
        let four = [
            (0.0, 3.5, 0.0),
            (3.5 + apart, 4.0, 0.0),
            (4.0 + apart - turn, 5.0 - turn, 0.0),
            (5.0 - turn, TAU - turn, 0.0),
        ];
        let (mut d, _, es) = rim_at(origin, 1e3, &four, None);
        let f = d.faces().next().unwrap().id();
        d.edit_face(f, |r| {
            for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if u.edge == es[2] {
                    u.bound = Some(off.clone());
                }
            }
        })
        .unwrap();
        let healed = d.join_edges(&BTreeSet::from([es[3]]), &doc()).unwrap();
        assert_eq!(healed.edges.len(), 2, "{turn}");
        let bound = d.edge(es[0]).unwrap().accuracy().unwrap().acc.length().mm();
        assert!(bound >= 1e-6 + 0.999e3 * apart, "{turn}: {bound}");
    }
}

/// Row PF7512: a plate's rim of a line, on the record `line`, and a longer cubic, on the
/// record `cubic`, whose middle stands `off` from the plate's plane (its two inner poles
/// `off / 0.75` up: `3 s (1 - s)` of that, a quarter less halfway), joined into one edge. Its
/// record, and the face's use's bound; or why the joint is left.
/// `fitting` lets the face's writer fit an image where it has no exact one.
fn rim_joined(
    off: f64,
    line: Option<Arc<Recorded>>,
    cubic: Option<Arc<Recorded>>,
    fitting: bool,
) -> Result<(Option<Recorded>, Option<Recorded>), Refusal> {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let plate = Surface::Plane(Plane::new(Frame::WORLD));
    let (a, b) = (Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0));
    let straight = Curve::Line(Line::through(a, b).unwrap());
    let up = off / 0.75;
    let poles = [[3.0, 0.0, 0.0], [4.0, 5.0, up], [-1.0, 5.0, up], [0.0; 3]];
    let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let bent = NurbsCurve::new(knots(), poles.to_vec(), None).unwrap();
    let flat = NurbsCurve::new(knots(), poles.map(|[x, y, _]| [x, y]).to_vec(), None).unwrap();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let va = d.add_vertex(VertexRecord::new(a)).unwrap();
    let vb = d.add_vertex(VertexRecord::new(b)).unwrap();
    let edge = |curve: Curve, ends, accuracy| {
        let interval = whole;
        let mut g = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
        g.accuracy = accuracy;
        g
    };
    let e0 = d.add_edge(edge(straight.clone(), [va, vb], line)).unwrap();
    let e1 = d
        .add_edge(edge(Curve::Nurbs(Arc::new(bent)), [vb, va], cubic))
        .unwrap();
    let flat = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(flat)),
        interval: whole,
    };
    let uses = vec![
        EdgeUse::new(e0, Sense::Forward, pcurve(&straight, whole, &plate)),
        EdgeUse::new(e1, Sense::Forward, flat),
    ];
    let loops = vec![LoopRecord::new(uses)];
    let f = d
        .add_face(FaceRecord::new(plate, [outer, outer], loops))
        .unwrap();
    if fitting {
        let mut budget = Budget::unlimited();
        d.join_curves_at_fitting(vb, &doc(), Proofs::Prove, &mut budget, &Stop::new())?;
    } else {
        d.join_curves_at(vb, &doc())?;
    }
    assert_eq!(counts(&d), (1, 1, 1));
    let bound = d.face(f).unwrap().record().loops[0].uses[0].bound.clone();
    let edge = d.edge(e0).unwrap().accuracy().copied();
    Ok((edge, bound.as_deref().copied()))
}

fn stated(r: Option<&Recorded>) -> Option<f64> {
    r.and_then(Recorded::stated).map(|a| a.length().mm())
}

const TRACED: Basis = Basis::Sampled {
    owed: Owed::RibTrace,
};

/// Row PF7512: the line recorded within `1e-9`, the cubic stating no accuracy: with no record,
/// or with a mark alone ([`owing`]). Stating none says within the resolution, not exact, so the
/// edge they join into records the cubic's distance from the plane, and its use too; not the
/// line's `1e-9`. A cubic in the plane leaves the line's figure as it is. The mark stays. A
/// cubic farther from the plane than the resolution has no exact image there, so the joint is left;
/// with a fitted one it joins, and the edge records the whole distance, not the resolution.
#[test]
fn a_join_with_an_unrecorded_edge_records_how_far_that_one_stands_off_its_face() {
    let line = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
        basis: Basis::Measured,
    });
    for off in [2e-6, 0.0] {
        for cubic in [None, Some(owing(TRACED, None))] {
            let mark = cubic.as_ref().and_then(|r| r.basis.owed());
            let (edge, used) = rim_joined(off, Some(line.clone()), cubic, false)
                .unwrap_or_else(|e| panic!("{off} off, {mark:?}: {e:?}"));
            let says = stated(edge.as_ref()).unwrap();
            assert!(
                (off.max(1e-9)..=off + 1e-7).contains(&says),
                "{off} off, {mark:?}: {says} recorded"
            );
            let used = stated(used.as_ref()).unwrap_or(1e-5);
            assert!(used >= off, "{off} off, {mark:?}: the use records {used}");
            assert_eq!(edge.unwrap().basis.owed(), mark, "{off} off");
        }
    }
    for cubic in [None, Some(owing(TRACED, None))] {
        let left = rim_joined(3e-5, Some(line.clone()), cubic.clone(), false);
        assert!(
            matches!(left, Err(Refusal::Left(Why::Uses))),
            "3e-5 off: {left:?}"
        );
        let mark = cubic.as_ref().and_then(|r| r.basis.owed());
        let (edge, used) = rim_joined(3e-5, Some(line.clone()), cubic, true).unwrap();
        for says in [stated(edge.as_ref()), stated(used.as_ref())] {
            assert!(says.is_some_and(|a| a >= 3e-5), "{mark:?}: {says:?}");
        }
        assert!(stated(edge.as_ref()).is_some_and(|a| a <= 3.01e-5));
        assert_eq!(edge.unwrap().basis.owed(), mark);
    }
}

/// Row PF7512: a mark alone on the one edge and nothing on the other: the joined edge keeps the
/// mark, and still states no accuracy (within the resolution) or one the cubic is within.
#[test]
fn a_join_of_a_marked_edge_and_an_unrecorded_one_states_no_less_than_either_stands_off() {
    let mark = || Some(owing(TRACED, None));
    for (line, cubic) in [(mark(), None), (None, mark()), (mark(), mark())] {
        let (edge, _) = rim_joined(2e-6, line, cubic, false).unwrap();
        assert_eq!(edge.unwrap().basis, TRACED);
        let says = stated(edge.as_ref());
        assert!(says.is_none_or(|a| a >= 2e-6), "{says:?}");
    }
    // Two arcs 3e-6 apart at their vertex, both 5e-6 off the disc's plane: the join moves one,
    // so it states a figure, which is the move and the distance both had before it.
    let (mut d, v, [_, e1], _) = disc_of_two_arcs(3e-6, None);
    let f = d.faces().next().unwrap().id();
    let low = Frame::new(Point3::new(0.0, 0.0, -5e-6), Vec3::Z, Vec3::X).unwrap();
    d.face_mut(f).unwrap().surface = Surface::Plane(Plane::new(low));
    d.edge_mut(e1).unwrap().accuracy = mark();
    let kept = d.join_curves_at(v, &doc()).unwrap().survivor;
    let rec = *d.edge(kept).unwrap().accuracy().unwrap();
    assert_eq!(rec.basis, TRACED);
    let says = rec.acc.length().mm();
    assert!((8e-6..8.1e-6).contains(&says), "{says}");
}

/// Row PF7873: edge `at` of [`line_and_arc_plate`], in the plane `z = 0`, put on `curve` and
/// split at its parameter `cut`. One piece states `1e-9`, the other (`silent`: the first or
/// the second) as `says`, its use bound by `used`.
fn split_rim(
    at: usize,
    curve: &Curve,
    cut: f64,
    silent: usize,
    says: Option<&Arc<Recorded>>,
    used: Option<&Arc<Recorded>>,
) -> (Draft, VertexId, [EdgeId; 2]) {
    let (mut d, _, ids) = line_and_arc_plate(false);
    let first = ids[at];
    let (v, second) = d.split_edge(first, cut).unwrap();
    let pieces = [first, second];
    for (i, e) in pieces.into_iter().enumerate() {
        let g = d.edge_mut(e).unwrap();
        let EdgeShape::Curve { interval, .. } = g.shape else {
            panic!("a curve")
        };
        g.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval,
        };
        g.accuracy = if i == silent {
            says.cloned()
        } else {
            Some(stands_off(1e-9))
        };
    }
    let f = d.faces().next().unwrap().id();
    d.edit_face(f, |r| {
        for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == pieces[silent] {
                u.bound = used.cloned();
            }
        }
    })
    .unwrap();
    (d, v, pieces)
}

/// Row PF7873: two pieces of one curve, one recorded within `1e-9` of the plate and truly so, the
/// other stating nothing, or a mark alone, and up to `h` off it. A record is of its own piece, so
/// the edge they join into states the other's distance, whichever comes first, whether its use
/// says so or not, joined as they stand, with new pcurves or as a chain of three. Where the
/// other lies in the plate the figure stays fine.
#[test]
fn two_pieces_of_one_curve_join_with_what_the_unrecorded_one_stands_off() {
    let unit = |from: Point3, to: Point3| Curve::Line(Line::through(from, to).unwrap());
    for h in [4e-6, 0.0] {
        for silent in [0, 1] {
            // each curve rises from the recorded piece's far end, a 1/5000th of it recorded, but
            // for the spline, whose recorded half lies in the plate
            let (za, zb) = if silent == 1 { (0.0, h) } else { (h, 0.0) };
            let line = unit(Point3::new(0.0, 0.0, za), Point3::new(1.0, 0.0, zb));
            let near = if silent == 1 { 2e-4 } else { 1.0 - 2e-4 };
            let tilt = if silent == 1 {
                Vec3::new(-h, 0.0, 1.0)
            } else {
                Vec3::new(0.0, h, 1.0)
            };
            let frame = Frame::new(Point3::new(1.0, 1.0, 0.0), tilt, Vec3::X).unwrap();
            let arc =
                Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
            let quarter = 0.5 * PI;
            let poles = [
                [0.0, 0.0, 0.0],
                [0.25, 0.0, 2.0 * za],
                [0.5, 0.0, 0.0],
                [0.75, 0.0, 2.0 * zb],
                [1.0, 0.0, 0.0],
            ];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
            let spline = Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, poles.to_vec(), None).unwrap(),
            ));
            let cases = [
                ("line", 0, line, near),
                ("arc", 1, arc, (near - 1.0) * quarter),
                ("spline", 0, spline, 0.5),
            ];
            for (name, at, curve, cut) in &cases {
                for says in [None, Some(owing(TRACED, None))] {
                    for used in [None, Some(stands_off(4.1e-6))] {
                        for way in ["as they stand", "anew", "chain"] {
                            let what = format!(
                                "{name}, {h} off, piece {silent} silent ({}), use {}, {way}",
                                says.is_some(),
                                used.is_some()
                            );
                            let (mut d, v, pieces) =
                                split_rim(*at, curve, *cut, silent, says.as_ref(), used.as_ref());
                            let e = match way {
                                "as they stand" => {
                                    d.join_edges_at(v, &none(), &doc()).unwrap().survivor
                                }
                                "anew" => d.join_edges_at_anew(v, &doc()).unwrap().survivor,
                                _ => {
                                    let e = pieces[silent];
                                    let EdgeShape::Curve { interval, .. } =
                                        d.edge(e).unwrap().shape().unwrap().clone()
                                    else {
                                        panic!("a curve")
                                    };
                                    d.split_edge(e, interval.mid()).unwrap();
                                    let healed = d.join_edges(&none(), &doc()).unwrap();
                                    assert_eq!(healed.edges.len(), 2, "{what}");
                                    healed.edges[0].survivor
                                }
                            };
                            let rec = *d.edge(e).unwrap().accuracy().unwrap();
                            let told = stated(Some(&rec)).unwrap();
                            assert!(
                                (h.max(1e-9) * (1.0 - 1e-9)..=h + 1e-7).contains(&told),
                                "{what}: {told}"
                            );
                            let mark = says.as_ref().and_then(|r| r.basis.owed());
                            assert_eq!(rec.basis.owed(), mark, "{what}");
                            assert!(!matches!(rec.basis, Basis::Certified(_)), "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// Row PF8402: the record [`Draft::joined_record`] gives an edge made of two, one recorded within
/// `1e-9` of the plate and truly so, the other stating nothing, or a mark alone, and `4e-6` off it
/// at its far end. It is no less than that distance, whichever piece is silent, in either order
/// and under either proof mode, keeps the mark, and grows by a move of the curve.
#[test]
fn a_joined_record_is_true_of_the_piece_that_states_nothing() {
    let h = 4e-6;
    let zone = doc().resolution().zone();
    for silent in [0, 1] {
        let (za, zb) = if silent == 1 { (0.0, h) } else { (h, 0.0) };
        let (near, tilt) = if silent == 1 {
            (2e-4, Vec3::new(-h, 0.0, 1.0))
        } else {
            (1.0 - 2e-4, Vec3::new(0.0, h, 1.0))
        };
        let ends = [Point3::new(0.0, 0.0, za), Point3::new(1.0, 0.0, zb)];
        let line = Curve::Line(Line::through(ends[0], ends[1]).unwrap());
        let frame = Frame::new(Point3::new(1.0, 1.0, 0.0), tilt, Vec3::X).unwrap();
        let arc = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        for (at, curve, cut) in [
            (0, line, near),
            (1, Curve::Circle(arc), (near - 1.0) * 0.5 * PI),
        ] {
            for says in [None, Some(owing(TRACED, None))] {
                let (d, _, pieces) = split_rim(at, &curve, cut, silent, says.as_ref(), None);
                let face = d.faces().next().unwrap().id();
                let mut larger = *stands_off(1e-9);
                if let Some(mark) = &says {
                    larger.basis = larger.basis.join(mark.basis);
                }
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for order in [pieces, [pieces[1], pieces[0]]] {
                        let what = format!("{at}, piece {silent} silent, {says:?}, {proofs:?}");
                        let told = |by: f64| {
                            let by = Length::from_mm(by);
                            let r = d
                                .joined_record(Arc::new(larger), order, &[face], by, (zone, proofs))
                                .unwrap();
                            assert!(!matches!(r.basis, Basis::Certified(_)), "{what}");
                            if let Some(mark) = &says {
                                let owed = mark.basis.owed();
                                let kept: Vec<_> = r.basis.debts().sampled().collect();
                                assert!(owed.is_some_and(|o| kept.contains(&o)), "{what}: {r:?}");
                            }
                            stated(Some(&r)).unwrap()
                        };
                        let still = told(0.0);
                        assert!(
                            (h * (1.0 - 1e-9)..=zone.mm()).contains(&still),
                            "{what}: {still}"
                        );
                        let moved = told(3e-6);
                        assert!(
                            (moved - still - 3e-6).abs() <= 1e-15 && moved >= still + 3e-6,
                            "{what}: {moved} after {still}"
                        );
                    }
                }
            }
        }
    }
}

/// Row PF7873: arcs of one circle that state nothing, the first two `4e-9` apart. The edge they
/// join into states that gap and how far they stand from their plane, certified: nothing, or
/// `5e-6`. `2e-5` is past the resolution, and is stated without a certificate. With no gap the
/// edge goes on stating nothing.
#[test]
fn unrecorded_pieces_of_one_curve_join_with_their_gap_and_their_distance() {
    for apart in [0.0, 4e-12] {
        for low in [0.0, 5e-6, 2e-5] {
            for chain in [false, true] {
                let arcs = [
                    (0.0, 4.0, 0.0),
                    (4.0 + apart, 5.0, 0.0),
                    (5.0, 6.0, 0.0),
                    (6.0, TAU, 0.0),
                ];
                let origin = Point3::new(0.0, 0.0, 0.0);
                let (mut d, vs, es) = rim_at(origin, 1e3, &arcs, None);
                let f = d.faces().next().unwrap().id();
                let under = Frame::new(Point3::new(0.0, 0.0, -low), Vec3::Z, Vec3::X).unwrap();
                d.face_mut(f).unwrap().surface = Surface::Plane(Plane::new(under));
                if chain {
                    let healed = d.join_edges(&BTreeSet::from([es[3]]), &doc()).unwrap();
                    assert_eq!(healed.edges.len(), 2);
                } else {
                    d.join_edges_at(vs[1], &none(), &doc()).unwrap();
                }
                let rec = d.edge(es[0]).unwrap().accuracy().copied();
                let what = format!("{apart} apart, {low} over, chain {chain}");
                if apart == 0.0 {
                    assert_eq!(rec, None, "{what}");
                    continue;
                }
                let rec = rec.unwrap();
                let told = rec.acc.length().mm();
                let least = low + 0.999e3 * apart;
                assert!((least..least + 1e-7).contains(&told), "{what}: {told}");
                let proved =
                    matches!(rec.basis, Basis::Certified(c) if c.claim == Claim::CurveOnSurfaces);
                assert_eq!(proved, low < 1e-5, "{what}");
            }
        }
    }
}

/// How far the pieces of [`corner_line`] stand from each of its planes.
const OFF_CORNER: f64 = 4e-6;

/// Two pieces of one line along `z`, both [`OFF_CORNER`] off the planes `x = 0` and `y = 0`, one
/// rounding between them, and the vertex they meet at. The pieces are made in `order`; the planes'
/// faces in `sides`' order (0 for `x`, 1 for `y`), each closed by a half circle of its own from
/// the line's far end back to its first. `bound` gives the use of a piece on a side its record.
fn corner_line(
    order: [usize; 2],
    sides: [usize; 2],
    bound: impl Fn(usize, usize) -> Option<Arc<Recorded>>,
) -> (Draft, VertexId, [EdgeId; 2]) {
    let off = OFF_CORNER;
    let along = |x: f64, y: f64| Curve::Line(Line::new(Point3::new(x, y, 0.0), Vec3::Z).unwrap());
    let pieces = [(0.0, 1.0), (1.0 + f64::EPSILON, 2.0)].map(|(a, b)| Extent1d::new(a, b).unwrap());
    let turn = Extent1d::new(0.0, PI).unwrap();
    let back = |x: f64, y: f64, normal: Vec3| {
        let frame = Frame::new(Point3::new(x, y, 1.0), normal, Vec3::Z).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap())
    };
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let v = [0.0, 1.0, 2.0].map(|z| {
        d.add_vertex(VertexRecord::new(Point3::new(off, off, z)))
            .unwrap()
    });
    let mut ids = [None; 2];
    for i in order {
        let (curve, interval) = (along(off, off), pieces[i]);
        let shape = EdgeShape::Curve { curve, interval };
        ids[i] = Some(d.add_edge(EdgeGeom::new(shape, [v[i], v[i + 1]])).unwrap());
    }
    let ids = ids.map(Option::unwrap);
    for side in sides {
        let (normal, x, y) = [(Vec3::X, 0.0, off), (Vec3::Y, off, 0.0)][side];
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), normal, Vec3::Z).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let mut uses = [0, 1]
            .map(|i| {
                let image = pcurve(&along(x, y), pieces[i], &plane);
                let mut u = EdgeUse::new(ids[i], Sense::Forward, image);
                u.bound = bound(side, i);
                u
            })
            .to_vec();
        let shape = EdgeShape::Curve {
            curve: back(off, off, normal),
            interval: turn,
        };
        let closing = d.add_edge(EdgeGeom::new(shape, [v[2], v[0]])).unwrap();
        let image = pcurve(&back(x, y, normal), turn, &plane);
        uses.push(EdgeUse::new(closing, Sense::Forward, image));
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(plane, [outer, outer], loops))
            .unwrap();
    }
    (d, v[1], ids)
}

/// Rows PF7873 and PF8176, review 1253A: the two pieces of [`corner_line`] state nothing, and
/// stand `4e-6 sqrt 2` off the line the planes meet in. The edge they join into states what is
/// proved, the distance from each plane alone, whichever piece was made first and whichever join
/// takes them; and proves nothing where a use's own bound is owed.
#[test]
fn a_certificate_of_two_faces_one_by_one_does_not_speak_of_where_they_meet() {
    let off = OFF_CORNER;
    for order in [[0, 1], [1, 0]] {
        for (owed, whole) in [(false, false), (true, false), (false, true), (true, true)] {
            let bound = |_, i| (owed && i == 1).then(|| says(1e-9, TRACED));
            let (mut d, v, _) = corner_line(order, [0, 1], bound);
            let joined = if whole {
                d.join_curves_at(v, &doc())
            } else {
                d.join_edges_at(v, &none(), &doc())
            };
            let e = joined.unwrap().survivor;
            let rec = *d.edge(e).unwrap().accuracy().unwrap();
            let told = rec.acc.length().mm();
            assert!(
                (off..off + 1e-7).contains(&told),
                "{order:?} {whole}: {told}"
            );
            // less than the distance from where the planes meet, so not to be claimed of it
            assert!(told < off * 2.0_f64.sqrt());
            if owed {
                assert_eq!(rec.basis, TRACED, "{order:?}");
            } else {
                assert!(
                    matches!(rec.basis, Basis::Certified(c)
                        if c.claim == Claim::CurveOnSurfaces && c.bound == rec.acc.length()),
                    "{order:?}: {rec:?}"
                );
            }
        }
    }
}

/// `mm` on `basis`.
fn says(mm: f64, basis: Basis) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    Arc::new(Recorded { acc, basis })
}

/// Row PF8014, review 1259L: the pieces of [`corner_line`], the first one's use on one plane on
/// one basis, and on the other plane on another and larger than any distance measured. The edge
/// they join into owes what both uses owe, and what the first piece's own record owes where it has
/// one, whichever plane's face was made first and whichever join takes them. A distance seen at
/// samples adds its own debt to an older one. No basis short of a proof gives a certificate.
#[test]
fn a_joined_edge_owes_what_every_use_of_its_pieces_owes() {
    let seen = Basis::Deferred {
        owed: Owed::PcurveEdgeGap,
    };
    let span = Basis::Sampled {
        owed: Owed::TracedSpan,
    };
    let proved = stands_off(1e-9).basis;
    let most = 6e-6;
    // the bases of the uses on `x` and `y`, and what they owe
    let uses = [
        ([Basis::Measured, seen], vec![seen]),
        ([TRACED, seen], vec![TRACED, seen]),
        ([TRACED, span], vec![TRACED, span]),
        ([proved, seen], vec![seen]),
        ([Basis::Measured, proved], vec![]),
        ([proved, Basis::Measured], vec![]),
    ];
    // the first piece's own record, and what it owes
    let records = [
        (None, vec![]),
        (Some(proved), vec![]),
        (Some(Basis::Measured), vec![]),
        (Some(span), vec![span]),
    ];
    let joins = [None, Some(Proofs::Prove), Some(Proofs::Sample)];
    for (bases, by_uses) in &uses {
        for (record, by_record) in &records {
            for sides in [[0, 1], [1, 0]] {
                for join in joins {
                    let what = format!("{bases:?}, {record:?}, {sides:?}, {join:?}");
                    let bound = |side: usize, i: usize| {
                        (i == 0).then(|| says([1e-9, most][side], bases[side]))
                    };
                    let (mut d, v, ids) = corner_line([0, 1], sides, bound);
                    d.edge_mut(ids[0]).unwrap().accuracy = record.map(|b| says(1e-9, b));
                    let joined = match join {
                        None => d.join_edges_at(v, &none(), &doc()),
                        Some(p) => d.join_curves_at_kept(
                            v,
                            &doc(),
                            p,
                            &mut BTreeMap::new(),
                            &mut Budget::unlimited(),
                        ),
                    };
                    let e = joined.unwrap().survivor;
                    let rec = *d.edge(e).unwrap().accuracy().unwrap();
                    let sampled = join == Some(Proofs::Sample);
                    let mut owes: Vec<Basis> = by_uses.iter().chain(by_record).copied().collect();
                    if sampled {
                        owes.push(seen);
                    }
                    let owes = owes
                        .iter()
                        .fold(Debts::default(), |all, &b| all.with(Debts::of(b)));
                    assert_eq!(rec.basis.debts(), owes, "{what}");
                    assert_eq!(rec.basis.proof(), None, "{what}");
                    // twice what is seen is more than the largest use's
                    let least = if sampled { 2.0 * OFF_CORNER } else { most };
                    let told = rec.acc.length().mm();
                    assert!((least..least + 1e-7).contains(&told), "{what}: {told}");
                }
            }
        }
    }
}

mod freeform;

mod dissolve {
    use super::*;
    use scx_brep::{Brep, Dissolve, DissolveScope, DissolveSkip, FaceId};

    fn run(b: &Brep, ask: &Dissolve<'_>) -> Brep {
        let done = b.dissolve(ask, &doc()).unwrap();
        let (result, changes) = done
            .result
            .unwrap_or_else(|| panic!("no merge: {:?}", done.skipped));
        checked(&result.edit());
        for merge in done.healed.faces {
            for id in [merge.absorbed, merge.survivor] {
                assert!(
                    changes
                        .faces
                        .kept(id)
                        .into_iter()
                        .any(|f| result.face(f).is_some())
                );
            }
            for e in merge.removed {
                assert!(result.edge(e).is_none());
            }
        }
        for join in done.healed.edges {
            assert!(
                changes
                    .edges
                    .kept(join.absorbed)
                    .into_iter()
                    .any(|e| result.edge(e).is_some())
            );
            assert!(result.vertex(join.vertex).is_none());
        }
        result
    }

    fn reframe(d: &mut Draft, id: FaceId, to: Surface, flip: bool) {
        let f = d.face(id).unwrap();
        let seq = f
            .record()
            .loops
            .iter()
            .map(|l| {
                let mut uses = l
                    .uses
                    .iter()
                    .map(|u| (u.edge, if flip { u.sense.reversed() } else { u.sense }))
                    .collect::<Vec<_>>();
                if flip {
                    uses.reverse();
                }
                uses
            })
            .collect::<Vec<_>>();
        let loops = d.exact_loops(&to, &seq, &doc()).unwrap();
        d.edit_face(id, |r| {
            r.surface = to;
            r.loops = loops;
            if flip {
                r.sides.reverse();
            }
        })
        .unwrap();
    }

    #[test]
    fn reoriented_grids_keep_history_and_respect_selection() {
        for n in [2, 3, 4, 8, 16, 100] {
            let mut d = lattice([20., 10., 5.], [n, 1, 1]).draft;
            let patches = d
                .faces()
                .filter_map(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return None;
                    };
                    let h = p.frame();
                    (h.z().z > 0.9).then_some((f.id(), *h))
                })
                .collect::<Vec<_>>();
            assert_eq!(patches.len(), n);
            for (i, &(id, frame)) in patches.iter().enumerate().skip(1) {
                let flip = i % 2 == 1;
                let h = frame.turned(i as f64 * 0.413).unwrap();
                let o = h.origin() + *h.x() * 2.75;
                let h = Frame::new(o, if flip { -*h.z() } else { *h.z() }, *h.x()).unwrap();
                reframe(&mut d, id, Surface::Plane(Plane::new(h)), flip);
            }
            let b = d.finish(&doc()).unwrap().0;
            let pair = [patches[0].0, patches[1].0];
            let subset = BTreeSet::from(pair);
            let mut ask = Dissolve {
                scope: DissolveScope::Faces(&subset),
                curves: false,
                ..Default::default()
            };
            let one = run(&b, &ask);
            assert_eq!(one.faces().len() + 1, b.faces().len());
            assert_eq!(one.vertices().len(), b.vertices().len());
            ask.separate.insert((pair[1], pair[0]));
            assert!(b.dissolve(&ask, &doc()).unwrap().result.is_none());
            let all = run(&b, &Dissolve::default());
            assert_eq!(counts(&all.edit()), (6, 12, 8));
            assert!(
                all.dissolve(&Dissolve::default(), &doc())
                    .unwrap()
                    .result
                    .is_none()
            );
        }
    }

    #[test]
    fn either_generator_may_be_the_kept_seam() {
        let b = generate(Kind::Cylinder, 3, 2)
            .unwrap()
            .draft
            .finish(&doc())
            .unwrap()
            .0;
        let lines = b.splits().into_iter().collect::<Vec<_>>();
        assert_eq!(lines.len(), 2);
        for (gone, kept) in [(lines[0], lines[1]), (lines[1], lines[0])] {
            let selection = BTreeSet::from([gone]);
            let ask = Dissolve {
                scope: DissolveScope::Edges(&selection),
                protected: BTreeSet::from([kept]),
                ..Default::default()
            };
            let c = run(&b, &ask);
            assert!(c.edge(gone).is_none());
            let [f, g] = c.edge_face_pair(kept).unwrap();
            assert_eq!(f, g);
            assert_eq!(c.faces().len(), 3);
        }
    }

    #[test]
    fn displaced_and_reversed_cylinder_frames() {
        for flip in [false, true] {
            let mut d = generate(Kind::Cylinder, 3, 2).unwrap().draft;
            let (id, c) = d
                .faces()
                .find_map(|f| match f.surface() {
                    Surface::Cylinder(c) => Some((f.id(), *c)),
                    _ => None,
                })
                .unwrap();
            let h = c.frame().offset(5.).unwrap().turned(0.7).unwrap();
            let h = if flip { h.half_turn_about_x() } else { h };
            let s = scx_surface::Cylinder::new(h, c.radius(), c.sense()).unwrap();
            reframe(&mut d, id, Surface::Cylinder(s), false);
            let b = d.finish(&doc()).unwrap().0;
            let c = run(&b, &Dissolve::default());
            assert_eq!(counts(&c.edit()), (3, 3, 2));
        }
    }

    #[test]
    fn guards_and_vertex_requests_are_local() {
        let l = lattice([10.; 3], [2, 1, 1]);
        let divider = l.edges[&(1, [1, 0, 1])];
        let b = l.draft.finish(&doc()).unwrap().0;
        let sel = BTreeSet::from([divider]);
        let ask = Dissolve {
            scope: DissolveScope::Edges(&sel),
            protected: sel.clone(),
            ..Default::default()
        };
        let noop = b.dissolve(&ask, &doc()).unwrap();
        assert!(noop.result.is_none());
        assert_eq!(
            noop.skipped.get(&divider.into()),
            Some(&DissolveSkip::Protected)
        );
        let ends = b.edge(divider).unwrap().ends();
        let c = run(
            &b,
            &Dissolve {
                curves: false,
                ..Default::default()
            },
        );
        let chosen = BTreeSet::from([ends[0]]);
        let d = run(
            &c,
            &Dissolve {
                scope: DissolveScope::Vertices(&chosen),
                ..Default::default()
            },
        );
        assert!(d.vertex(ends[0]).is_none() && d.vertex(ends[1]).is_some());
        assert_eq!(d.edges().len() + 1, c.edges().len());
    }

    #[test]
    fn cleanup_preserves_open_shells_cavities_and_periodic_bodies() {
        for kind in [
            Kind::QuadSheet,
            Kind::TriSheet,
            Kind::Holed,
            Kind::Cavity,
            Kind::Cylinder,
            Kind::Sphere,
            Kind::Cone,
            Kind::Torus,
        ] {
            for n in [2, 3, 4, 8] {
                let mut d = generate(kind, 0, n).unwrap().draft;
                if matches!(kind, Kind::Sphere) {
                    share_poles(&mut d);
                }
                let b = d.finish(&doc()).unwrap().0;
                let out = b.dissolve(&Dissolve::default(), &doc()).unwrap();
                let Some((c, _)) = out.result else {
                    assert!(matches!(kind, Kind::Cavity | Kind::Holed));
                    continue;
                };
                checked(&c.edit());
                assert_eq!(c.lumps().count(), b.lumps().count());
                assert_eq!(c.shells().len(), b.shells().len());
                assert!(
                    c.dissolve(&Dissolve::default(), &doc())
                        .unwrap()
                        .result
                        .is_none(),
                    "{kind:?} {n}"
                );
            }
        }
    }
    #[test]
    fn different_nets_and_analytic_plane() {
        use scx_num::extent2d::Extent2d;
        use scx_nurbs_surface::ParamAxis::{U, V};
        for mixed in [true, false] {
            let mut d = lattice([8.; 3], [2, 1, 1]).draft;
            let patches = d
                .faces()
                .filter_map(|f| match f.surface() {
                    Surface::Plane(p) if p.frame().z().z > 0.9 => Some((f.id(), *p)),
                    _ => None,
                })
                .collect::<Vec<_>>();
            for (i, (id, p)) in patches.into_iter().enumerate() {
                if mixed && i == 0 {
                    continue;
                }
                let net = p
                    .to_nurbs(&Extent2d::from_bounds(-16., -16., 16., 16.).unwrap())
                    .unwrap();
                let net = if i == 0 {
                    net
                } else {
                    net.elevate(U, 1).unwrap().insert_knot(V, -8., 1).unwrap()
                };
                d.edit_face(id, |r| r.surface = Surface::Nurbs(net.into()))
                    .unwrap();
            }
            let b = d.finish(&doc()).unwrap().0;
            let c = run(&b, &Dissolve::default());
            assert_eq!(c.faces().len(), 6, "mixed={mixed}");
        }
    }

    #[test]
    fn tiny_offsets_and_turns_are_not_redundant() {
        let gap = doc().resolution().zone().mm() / 128.;
        for tilt in [true, false] {
            let mut d = lattice([8.; 3], [2, 1, 1]).draft;
            let patches = d
                .faces()
                .filter_map(|f| match f.surface() {
                    Surface::Plane(p) if p.frame().z().z > 0.9 => Some((f.id(), *p.frame())),
                    _ => None,
                })
                .collect::<Vec<_>>();
            let (id, h) = patches[0];
            let h = if tilt {
                Frame::new(h.origin(), *h.z() + *h.x() * (gap / 16.), *h.x()).unwrap()
            } else {
                h.offset(gap).unwrap()
            };
            d.edit_face(id, |r| r.surface = Surface::Plane(Plane::new(h)))
                .unwrap();
            let b = d.finish(&doc()).unwrap().0;
            let set = patches.iter().map(|p| p.0).collect();
            let q = Dissolve {
                scope: DissolveScope::Faces(&set),
                curves: false,
                ..Default::default()
            };
            assert!(b.dissolve(&q, &doc()).unwrap().result.is_none());
        }
        for radial in [true, false] {
            let mut d = generate(Kind::Cylinder, 3, 2).unwrap().draft;
            let (id, c) = d
                .faces()
                .find_map(|f| match f.surface() {
                    Surface::Cylinder(c) => Some((f.id(), *c)),
                    _ => None,
                })
                .unwrap();
            let h = c.frame();
            let h = if radial {
                *h
            } else {
                Frame::new(h.origin() + *h.x() * gap, *h.z(), *h.x()).unwrap()
            };
            let r = if radial {
                Length::from_mm(c.radius().mm() + gap)
            } else {
                c.radius()
            };
            let changed = scx_surface::Cylinder::new(h, r, c.sense()).unwrap();
            d.edit_face(id, |r| r.surface = Surface::Cylinder(changed))
                .unwrap();
            let b = d.finish(&doc()).unwrap().0;
            assert!(
                b.dissolve(&Dissolve::default(), &doc())
                    .unwrap()
                    .result
                    .is_none()
            );
        }
    }

    #[test]
    fn rotated_periodic_frames() {
        for kind in [Kind::Cone, Kind::Torus, Kind::Sphere] {
            let mut d = generate(kind, 3, 4).unwrap().draft;
            if matches!(kind, Kind::Sphere) {
                share_poles(&mut d);
            }
            let (id, s) = d
                .faces()
                .find_map(|f| {
                    Some((
                        f.id(),
                        match f.surface() {
                            Surface::Sphere(s) => Surface::Sphere(
                                scx_surface::Sphere::new(
                                    s.frame().turned(0.325).unwrap(),
                                    s.radius(),
                                    s.sense(),
                                )
                                .unwrap(),
                            ),
                            Surface::Torus(t) => Surface::Torus(
                                scx_surface::Torus::new(
                                    t.frame().turned(0.325).unwrap(),
                                    t.major(),
                                    t.minor(),
                                    t.sense(),
                                )
                                .unwrap(),
                            ),
                            Surface::Cone(c) => Surface::Cone(
                                scx_surface::Cone::new(
                                    c.frame().turned(0.325).unwrap(),
                                    c.radius(),
                                    c.half_angle(),
                                    c.sense(),
                                )
                                .unwrap(),
                            ),
                            _ => return None,
                        },
                    ))
                })
                .unwrap();
            reframe(&mut d, id, s, false);
            let b = d.finish(&doc()).unwrap().0;
            let c = run(&b, &Dissolve::default());
            assert_eq!(
                c.faces().len(),
                if matches!(kind, Kind::Cone) { 2 } else { 1 },
                "{kind:?}"
            );
        }
    }
    #[test]
    fn individual_pole_runs_keep_their_vertices_and_ancestry() {
        for kind in [Kind::Sphere, Kind::Cone] {
            for scaled in [true, false] {
                let mut d = generate(kind, if scaled { 3 } else { 0 }, 100)
                    .unwrap()
                    .draft;
                if scaled {
                    stretch(&mut d);
                }
                let b = d.finish(&doc()).unwrap().0;
                let poles = b
                    .edges()
                    .filter(|e| e.shape() == &EdgeShape::Collapsed)
                    .map(|e| (e.id(), e.start().id()))
                    .collect::<Vec<_>>();
                let (c, history) = b
                    .dissolve(&Dissolve::default(), &doc())
                    .unwrap()
                    .result
                    .unwrap();
                checked(&c.edit());
                assert_eq!((c.edges().len(), c.vertices().len()), (3, 2));
                for &(id, v) in &poles {
                    let ids = history.edges.kept(id);
                    assert_eq!(ids.len(), 1);
                    let e = c.edge(ids[0]).unwrap();
                    assert_eq!(e.shape(), &EdgeShape::Collapsed);
                    assert_eq!((e.start().id(), e.end().id()), (v, v));
                }
                assert!(
                    c.dissolve(&Dissolve::default(), &doc())
                        .unwrap()
                        .result
                        .is_none()
                );
                let (id, vertex) = poles[10];
                let ask = Dissolve {
                    protected: BTreeSet::from([id]),
                    ..Default::default()
                };
                let c = run(&b, &ask);
                assert_eq!(c.edge(id).unwrap().start().id(), vertex);
                assert!(c.dissolve(&ask, &doc()).unwrap().result.is_none());
            }
        }
    }

    #[test]
    fn sphere_lunes_with_independent_polar_axes() {
        // A new pole must not fall on an unsplit meridian or inside
        // the recharted patch. Use unequal lunes for the two-face case.
        for n in [2, 3, 4] {
            let mut d = generate(Kind::Sphere, 0, n.max(3)).unwrap().draft;
            if n == 2 {
                let b = d.finish(&doc()).unwrap().0;
                let ids = b.faces().take(2).map(scx_brep::Face::id).collect();
                d = run(
                    &b,
                    &Dissolve {
                        scope: DissolveScope::Faces(&ids),
                        ..Default::default()
                    },
                )
                .edit();
            }
            let f = d.faces().nth(1).unwrap();
            let id = f.id();
            let Surface::Sphere(s) = f.surface() else {
                panic!()
            };
            let h = s.frame();
            let angle = if n == 3 { PI / 2. } else { PI / 4. };
            let frame = Frame::new(h.origin(), *h.turned(angle).unwrap().x(), *h.z()).unwrap();
            let sphere = scx_surface::Sphere::new(frame, s.radius(), s.sense()).unwrap();
            reframe(&mut d, id, Surface::Sphere(sphere), false);
            let b = d.finish_checking_all(&doc()).unwrap().0;
            assert_eq!(b.faces().len(), n);
            let c = run(&b, &Dissolve::default());
            assert_eq!(
                (c.faces().len(), c.edges().len(), c.vertices().len()),
                (1, 3, 2)
            );
        }
    }
    fn stretch(d: &mut Draft) {
        let map =
            scx_num::math::Affine::from_axes(Vec3::X * 2., Vec3::Y * 3., Vec3::Z, Point3::ORIGIN);
        d.transform(&map, &doc()).unwrap();
    }

    #[test]
    fn only_a_cut_of_the_whole_circular_net_can_rechart_the_rim() {
        use scx_num::extent2d::Extent2d;
        let old = generate(Kind::Cylinder, 0, 4)
            .unwrap()
            .draft
            .finish(&doc())
            .unwrap()
            .0;
        let mut d = old.edit();
        let uv = Extent2d::from_bounds(0., 0., 2. * PI, 2.).unwrap();
        for f in old.faces() {
            if let Surface::Cylinder(c) = f.surface() {
                let n = c.to_nurbs(&uv).unwrap();
                d.edit_face(f.id(), |s| s.surface = Surface::Nurbs(n.into()))
                    .unwrap();
            }
        }
        let b = d.finish(&doc()).unwrap().0;
        checked(&b.edit());
        let seams: Vec<_> = b
            .splits()
            .into_iter()
            .filter(|&e| b.is_nurbs_cut(e))
            .collect();
        assert_eq!(seams.len(), 1);
        let edge = seams[0];
        let [a, z] = b.edge_face_pair(edge).unwrap();
        let chosen = BTreeSet::from([edge]);
        let mut ask = Dissolve {
            scope: DissolveScope::Edges(&chosen),
            ..Default::default()
        };
        let joined = run(&b, &ask);
        assert!(joined.edge(edge).is_none());
        assert!(matches!(
            joined.face(a.min(z)).unwrap().surface(),
            Surface::Cylinder(_)
        ));
        assert_eq!(joined.faces().len(), b.faces().len() - 1);
        ask.protected.insert(edge);
        assert!(b.dissolve(&ask, &doc()).unwrap().result.is_none());
    }

    #[test]
    fn affine_cylinder_across_the_unmarked_cut() {
        use scx_nurbs_surface::ParamAxis::U;
        // The two end strips share the very same closed rational net.
        // Select each ruling in turn, including the one crossing the cut.
        for n in [3, 4, 8] {
            let mut d = generate(Kind::Cylinder, 0, n).unwrap().draft;
            stretch(&mut d);
            let b = d.finish(&doc()).unwrap().0;
            let dividers = b.splits();
            assert_eq!(dividers.len(), n);
            for e in dividers {
                let [a, z] = b.edge_face_pair(e).unwrap();
                let wall = b.face(a).unwrap().surface();
                assert_eq!(wall, b.face(z).unwrap().surface());
                assert_eq!(wall.exact_net().unwrap().period(U), None);
                let selection = BTreeSet::from([e]);
                let ask = Dissolve {
                    scope: DissolveScope::Edges(&selection),
                    ..Default::default()
                };
                let c = run(&b, &ask);
                assert_eq!(counts(&c.edit()), (n + 1, 3 * (n - 1), 2 * (n - 1)));
                assert!(c.edge(e).is_none());
                // Across the cut only the period flag may change. In
                // particular the joint must not be hidden by moving
                // the seam or inserting knots in the returned net.
                let net = wall.exact_net().unwrap();
                let result = c.face(a.min(z)).unwrap().surface().exact_net().unwrap();
                let [left, right] =
                    [a, z].map(|id| b.face(id).unwrap().uv_box().unwrap().x_interval().mid());
                if (left - right).abs() > PI {
                    assert_eq!(&net.clone().with_period(U).unwrap(), result);
                } else {
                    assert_eq!(net, result);
                }
                let full = run(&c, &Dissolve::default());
                assert_eq!(counts(&full.edit()), (3, 3, 2));
                assert!(
                    full.dissolve(&Dissolve::default(), &doc())
                        .unwrap()
                        .result
                        .is_none()
                );
                for blocked in [
                    Dissolve {
                        protected: selection.clone(),
                        ..ask.clone()
                    },
                    Dissolve {
                        separate: BTreeSet::from([(z, a)]),
                        ..ask.clone()
                    },
                ] {
                    let result = b.dissolve(&blocked, &doc()).unwrap();
                    assert!(result.result.is_none());
                    assert_eq!(
                        result.skipped.get(&e.into()),
                        Some(&DissolveSkip::Protected)
                    );
                }
            }
        }
    }

    #[test]
    fn translating_a_rational_wall_keeps_its_interior_joins() {
        for (segments, sx, sy, sz) in [(8, 8., 12., 10.), (4, 2., 3., 1.), (10, 2., 3., 1.)] {
            for origin in [
                Point3::ORIGIN,
                Point3::new(100., 300., -20.),
                Point3::new(1e6, 3e6, -2e5),
                Point3::new(-1e5, -3e5, 2e4),
            ] {
                let mut d = generate(Kind::Cylinder, 0, segments).unwrap().draft;
                let map = scx_num::math::Affine::from_axes(
                    Vec3::X * sx,
                    Vec3::Y * sy,
                    Vec3::Z * sz,
                    origin,
                );
                d.transform(&map, &doc()).unwrap();
                let b = d.finish(&doc()).unwrap().0;
                let c = run(&b, &Dissolve::default());
                assert_eq!(counts(&c.edit()), (3, 3, 2));
            }
        }
    }

    #[test]
    fn a_smooth_cut_alone_does_not_prove_continuation() {
        use scx_nurbs_surface::ParamAxis::U;
        let mut d = generate(Kind::Cylinder, 0, 4).unwrap().draft;
        stretch(&mut d);
        for t in [0., 1e6] {
            let mut d = d.clone();
            d.transform(
                &scx_num::math::Affine::translation(Vec3::new(t, 3. * t, -t * 0.2)),
                &doc(),
            )
            .unwrap();
            let b = d.finish(&doc()).unwrap().0;
            let e = b
                .splits()
                .into_iter()
                .find(|&e| {
                    let [a, z] = b
                        .edge_face_pair(e)
                        .unwrap()
                        .map(|id| b.face(id).unwrap().uv_box().unwrap().x_interval().mid());
                    (a - z).abs() > PI
                })
                .unwrap();
            let mut changed = b.edit();
            for id in b.edge_face_pair(e).unwrap() {
                let net = b.face(id).unwrap().surface().exact_net().unwrap();
                let mut points = net.points().clone();
                // The first derivative is unchanged. The second row
                // beyond the cut makes the continuation a different conic.
                points.row_mut(2).unwrap()[0][0] += doc().resolution().zone().mm() / 128.;
                let modified = net.with_points(points).unwrap();
                assert!(modified.closes_smoothly(U));
                changed
                    .edit_face(id, |r| r.surface = Surface::Nurbs(modified.into()))
                    .unwrap();
            }
            let c = changed.finish(&doc()).unwrap().0;
            let selection = BTreeSet::from([e]);
            let ask = Dissolve {
                scope: DissolveScope::Edges(&selection),
                ..Default::default()
            };
            assert!(c.dissolve(&ask, &doc()).unwrap().result.is_none());
        }
    }

    #[test]
    fn affine_trims_share_a_carrier_without_moving_the_seam() {
        for (kind, faces) in [
            (Kind::Sphere, 1),
            (Kind::Cylinder, 3),
            (Kind::Cone, 2),
            (Kind::Torus, 1),
        ] {
            for n in [2, 3, 4, 16] {
                let mut d = generate(kind, 0, n).unwrap().draft;
                if matches!(kind, Kind::Sphere) {
                    share_poles(&mut d);
                }
                stretch(&mut d);
                let b = d.finish(&doc()).unwrap().0;
                let c = run(&b, &Dissolve::default());
                assert_eq!(c.faces().len(), faces, "{kind:?} n={n}");
                assert!(
                    c.dissolve(&Dissolve::default(), &doc())
                        .unwrap()
                        .result
                        .is_none()
                );
            }
        }
    }

    #[test]
    fn independent_ellipsoid_strips_and_curvature_break() {
        use scx_nurbs_surface::ParamAxis::U;
        for split in [true, false] {
            for change in [None, Some(1), Some(2)] {
                let mut d = generate(Kind::Sphere, 0, 2).unwrap().draft;
                share_poles(&mut d);
                stretch(&mut d);
                let pieces = d
                    .faces()
                    .map(|f| {
                        (
                            f.id(),
                            f.surface().exact_net().unwrap().clone(),
                            f.uv_box().unwrap().x_interval().mid(),
                        )
                    })
                    .collect::<Vec<_>>();
                for (id, mut n, mid) in pieces {
                    if let Some(step) = change {
                        // Move one control point on just one row; a
                        // second-row change preserves the first jet.
                        let i = n.knots(U).partition_point(|&x| x < 0.) - 1;
                        let mut points = n.points().clone();
                        points.row_mut(i + step).unwrap()[2][2] +=
                            doc().resolution().zone().mm() / 128.;
                        n = n.with_points(points).unwrap();
                    }
                    if split {
                        let (lo, hi) = n.split(U, 0.).unwrap();
                        n = if mid < 0. { lo } else { hi };
                    }
                    d.edit_face(id, |r| r.surface = Surface::Nurbs(n.into()))
                        .unwrap();
                }
                let b = d.finish(&doc()).unwrap().0;
                if change.is_some() {
                    let result = b.dissolve(&Dissolve::default(), &doc()).unwrap();
                    assert!(result.result.is_none(), "split={split} change={change:?}");
                } else {
                    let c = run(&b, &Dissolve::default());
                    assert_eq!(
                        (c.faces().len(), c.edges().len(), c.vertices().len()),
                        (1, 3, 2)
                    );
                }
            }
        }
    }

    #[test]
    fn uncertain_joint_does_not_block_a_separate_exact_cut() {
        let mut d = lattice([12., 8., 8.], [3, 1, 1]).draft;
        let mut patches = d
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Plane(p) if p.frame().z().z > 0.9 => {
                    Some((f.id(), *p.frame(), f.uv_box()?.min().x))
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        patches.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (id, h, _) = patches[0];
        let h = h.turned(0.31).unwrap();
        reframe(&mut d, id, Surface::Plane(Plane::new(h)), false);
        let (last, h, _) = patches[2];
        let h = h.offset(doc().resolution().zone().mm() / 128.).unwrap();
        d.edit_face(last, |r| r.surface = Surface::Plane(Plane::new(h)))
            .unwrap();
        let b = d.finish(&doc()).unwrap().0;
        let set = patches.iter().map(|t| t.0).collect();
        let ask = Dissolve {
            scope: DissolveScope::Faces(&set),
            curves: false,
            ..Default::default()
        };
        let result = b.dissolve(&ask, &doc()).unwrap();
        assert_eq!(result.healed.faces.len(), 1);
        let c = result.result.unwrap().0;
        assert_eq!(
            c.face(last).unwrap().surface(),
            b.face(last).unwrap().surface()
        );
    }

    #[test]
    fn ambiguous_plane_groups_do_not_depend_on_face_numbers() {
        for kind in [Kind::TriSheet, Kind::QuadSheet] {
            let mut reference = None;
            for mode in 0..3 {
                let mut d = generate(kind, 1, 8).unwrap().draft;
                let original = d
                    .faces()
                    .map(|f| (f.id(), f.record().clone()))
                    .collect::<Vec<_>>();
                let mut ids = original.iter().map(|(id, _)| *id).collect::<Vec<_>>();
                match mode {
                    1 => ids.reverse(),
                    2 => ids.rotate_left(original.len() / 3),
                    _ => (),
                }
                for (&id, (_, record)) in ids.iter().zip(original) {
                    d.edit_face(id, |r| *r = record).unwrap();
                }
                let b = d.finish_checking_all(&doc()).unwrap().0;
                let done = b.dissolve(&Dissolve::default(), &doc()).unwrap();
                let mut groups = BTreeMap::new();
                for (i, &id) in ids.iter().enumerate() {
                    let kept = done
                        .result
                        .as_ref()
                        .map_or(id, |(_, changes)| changes.faces.kept(id)[0]);
                    groups.entry(kept).or_insert_with(Vec::new).push(i);
                }
                let mut partition = groups.into_values().collect::<Vec<_>>();
                partition.sort();
                if let Some(expected) = &reference {
                    assert_eq!(expected, &partition);
                } else {
                    reference = Some(partition);
                }
                if let Some((c, _)) = done.result {
                    c.edit().finish_checking_all(&doc()).unwrap();
                    assert!(
                        c.dissolve(&Dissolve::default(), &doc())
                            .unwrap()
                            .result
                            .is_none()
                    );
                }
            }
        }
    }
    #[test]
    fn noisy_grids_do_not_walk_between_almost_parallel_planes() {
        for kind in [Kind::QuadSheet, Kind::TriSheet, Kind::Cavity] {
            for n in [4, 8, 16] {
                let b = generate(kind, 3, n)
                    .unwrap()
                    .draft
                    .finish(&doc())
                    .unwrap()
                    .0;
                let first = b.dissolve(&Dissolve::default(), &doc()).unwrap();
                if let Some((c, _)) = first.result {
                    checked(&c.edit());
                    assert_eq!(b.shells().len(), c.shells().len());
                    assert!(
                        c.dissolve(&Dissolve::default(), &doc())
                            .unwrap()
                            .result
                            .is_none()
                    );
                } else {
                    assert!(
                        first
                            .skipped
                            .values()
                            .any(|&why| why == DissolveSkip::Ambiguous)
                    );
                }
            }
        }
    }
    #[test]
    fn round_and_spline_rims_keep_their_support() {
        let (d, _, _, _) = disc_of_two_arcs(0., None);
        let b = d.finish(&doc()).unwrap().0;
        let c = run(&b, &Dissolve::default());
        assert_eq!(c.edges().len(), 1);
        for separate in [false, true] {
            let (mut d, _, ids) = line_and_arc_plate(true);
            let EdgeShape::Curve { interval, .. } =
                d.edge(ids[1]).unwrap().shape().unwrap().clone()
            else {
                panic!("missing curve");
            };
            let (v, b) = d.split_edge(ids[1], interval.mid()).unwrap();
            if separate {
                let g = d.edge_mut(b).unwrap();
                let EdgeShape::Curve { curve, interval } = &mut g.shape else {
                    panic!("missing arc");
                };
                *curve = Curve::Nurbs(curve.nurbs_over(*interval).unwrap().into());
            }
            let b = d.finish(&doc()).unwrap().0;
            let chosen = BTreeSet::from([v]);
            let c = run(
                &b,
                &Dissolve {
                    scope: DissolveScope::Vertices(&chosen),
                    ..Default::default()
                },
            );
            assert_eq!(c.edges().len() + 1, b.edges().len());
        }
    }
    #[test]
    fn profiles_and_their_analytic_neighbours() {
        use scx_num::extent2d::Extent2d;
        use scx_surface::{Extrusion, Procedural, Revolution};
        let range = Extent1d::new(-16., 16.).unwrap();
        for offset in [false, true] {
            let mut d = lattice([8.; 3], [2, 1, 1]).draft;
            let (id, mut h) = d
                .faces()
                .find_map(|f| match f.surface() {
                    Surface::Plane(p) if p.frame().z().z > 0.9 => Some((f.id(), *p.frame())),
                    _ => None,
                })
                .unwrap();
            if offset {
                h = h.offset(-0.25).unwrap();
            }
            let g = Curve::Line(Line::new(h.origin(), *h.x()).unwrap());
            let strip = Extrusion::new(&g, range, *h.y(), range).unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(strip).unwrap()));
            let s = if offset {
                s.offset(
                    Length::from_mm(0.25),
                    Extent2d::from_intervals(range, range),
                    1e-8,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .0
            } else {
                s
            };
            d.edit_face(id, |r| r.surface = s).unwrap();
            let b = d.finish(&doc()).unwrap().0;
            assert_eq!(run(&b, &Dissolve::default()).faces().len(), 6);
        }
        let mut d = generate(Kind::Cylinder, 0, 4).unwrap().draft;
        let (id, h) = d
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some((f.id(), *c.frame())),
                _ => None,
            })
            .unwrap();
        let g = Curve::Line(Line::new(h.origin() + *h.x(), *h.z()).unwrap());
        let wall = Revolution::new(&g, Extent1d::new(0., 2.).unwrap(), h.origin(), *h.z()).unwrap();
        let s = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
        reframe(&mut d, id, s, false);
        let b = d.finish(&doc()).unwrap().0;
        assert_eq!(run(&b, &Dissolve::default()).faces().len(), 3);
    }
    #[test]
    fn reversed_segments_of_an_ellipse() {
        use scx_num::math::Affine;
        let (mut d, _, edges) = line_and_arc_plate(false);
        let EdgeShape::Curve { interval, .. } = d.edge(edges[1]).unwrap().shape().unwrap().clone()
        else {
            panic!("missing curve");
        };
        let (v, b) = d.split_edge(edges[1], interval.mid()).unwrap();
        let t = Affine::from_axes(Vec3::X * 2., Vec3::Y * 3., Vec3::Z, Point3::ORIGIN);
        d.transform(&t, &doc()).unwrap();
        d.turn_edge(b);
        let b = d.finish(&doc()).unwrap().0;
        let chosen = BTreeSet::from([v]);
        let c = run(
            &b,
            &Dissolve {
                scope: DissolveScope::Vertices(&chosen),
                ..Default::default()
            },
        );
        assert_eq!(c.edges().len(), 4);
        assert!(c.edges().any(|e| matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Ellipse(_),
                ..
            }
        )));
    }
}
