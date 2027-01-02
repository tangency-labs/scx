// Written for solidcorex. Apache-2.0.
//! The gaps of an edit, scoped (row `PF2822`): `check_since` under `Scope::Feature` asks an
//! edge's gaps only where `Brep::edges_since` lists it (the edge's own record, its ends,
//! its faces' surfaces or its own uses differ from the base's), and finds what plain
//! `Scope::Feature` finds on every body edited from a clean base, a gap planted inside the
//! edit's region or away from it. Each body is a testkit cavity with every face rewritten
//! as the NURBS image of its surface (degree raised once), so every use is searched on a
//! NURBS face as SolidCraft's large lofted bodies are. `check_edit` (the same gaps, no face
//! pair asked) finds what plain `Scope::Feature` finds, at less work.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, FaceId, UseGeom, VertexId};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_curve::Curve2;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};

pub(crate) fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// The cavity with every face the NURBS image of its surface over its uv box, degree
/// raised once each way.
pub(crate) fn nurbs_cavity() -> Brep {
    let body = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().unwrap();
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .unwrap();
            let image = f
                .surface()
                .to_nurbs(&over)
                .unwrap()
                .elevate(ParamAxis::U, 1)
                .and_then(|s| s.elevate(ParamAxis::V, 1))
                .unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut d = body.into_draft();
    for (id, s) in swaps {
        d.face_mut(id).unwrap().surface = s;
    }
    finish(d)
}

fn zone(b: &Brep) -> f64 {
    b.resolution().zone().mm()
}

fn cx_run<T>(b: &Brep, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn feature(b: &Brep) -> Findings {
    cx_run(b, |cx| scx_check::check(b, cx, Scope::Feature).unwrap())
}

fn since(b: &Brep, base: &Brep) -> Findings {
    cx_run(b, |cx| {
        scx_check::check_since(b, base, None, &[], cx, Scope::Feature).unwrap()
    })
}

fn edit(b: &Brep, base: &Brep) -> Findings {
    edit_at(b, base, Scope::Feature)
}

fn edit_at(b: &Brep, base: &Brep, scope: Scope) -> Findings {
    cx_run(b, |cx| {
        scx_check::check_edit(b, base, None, cx, scope).unwrap()
    })
}

/// The gap findings (an edge against its ends, its uses and its faces).
fn gap_list(f: &Findings) -> Vec<Finding> {
    f.list
        .iter()
        .filter(|x| {
            matches!(
                x,
                Finding::EdgeOffFace { .. }
                    | Finding::PcurveOffEdge { .. }
                    | Finding::VertexOffEdge { .. }
            )
        })
        .copied()
        .collect()
}

fn gap_undecided(f: &Findings) -> Vec<Undecided> {
    f.undecided
        .iter()
        .filter(|x| {
            matches!(
                x,
                Undecided::EdgeOffFace { .. }
                    | Undecided::PcurveOffEdge { .. }
                    | Undecided::VertexOffEdge { .. }
                    | Undecided::Procedural { .. }
                    | Undecided::NotFinite { .. }
            )
        })
        .copied()
        .collect()
}

/// The edges `b`'s edit of `base` lists for its gaps.
fn listed(b: &Brep, base: &Brep) -> BTreeSet<EdgeId> {
    let s = b.changed_since(base).unwrap();
    b.edges_since(base, &s).into_iter().collect()
}

/// The empty body: a base every record of a body is new against, so `check_since` of it
/// asks every edge's gaps and every face pair.
fn nothing() -> Brep {
    finish(Draft::new())
}

/// The edit `b` of `base` asks the gaps of `want` alone, and finds what plain `Feature`
/// finds (a gap where `planted`); it costs less than the same check asking every edge.
fn same_as_feature(b: &Brep, base: &Brep, want: &BTreeSet<EdgeId>, planted: bool) -> Findings {
    assert_eq!(&listed(b, base), want);
    let (plain, scoped) = (feature(b), since(b, base));
    assert_eq!(!gap_list(&plain).is_empty(), planted, "{:?}", plain.list);
    assert_eq!(gap_list(&scoped), gap_list(&plain));
    assert_eq!(gap_undecided(&scoped), gap_undecided(&plain));
    let every = since(b, &nothing());
    assert_eq!(gap_list(&every), gap_list(&plain));
    assert!(
        scoped.spent.work < every.spent.work,
        "{} vs {}",
        scoped.spent.work,
        every.spent.work
    );
    // `check_edit`: every finding plain `Feature` makes (the base is clean), no pair asked,
    // less work than plain `Feature`; against the empty body it is plain `Feature`.
    let edited = edit(b, base);
    assert_eq!(edited.list, plain.list);
    assert_eq!(edited.undecided, plain.undecided);
    assert!(
        edited.spent.work < plain.spent.work,
        "{} vs {}",
        edited.spent.work,
        plain.spent.work
    );
    assert!(edited.spent.work <= scoped.spent.work);
    let whole = edit(b, &nothing());
    // and a look over the edges, to tell what is left of the base, 64 to a unit
    let looks = b.edges().len().div_ceil(64) as u64;
    assert_eq!(
        (&whole.list, &whole.undecided, whole.spent.work),
        (&plain.list, &plain.undecided, plain.spent.work + looks)
    );
    scoped
}

/// The face's first use's pcurve bumped `off` across itself, inward, at one knot; its edge.
pub(crate) fn bump_use(d: &mut Draft, f: FaceId, off: f64) -> EdgeId {
    let rec = d.face_mut(f).unwrap();
    let Surface::Nurbs(n) = &rec.surface else {
        panic!("a NURBS face")
    };
    let domain = n.domain();
    let u = &mut rec.loops[0].uses[0];
    let UseGeom::Pcurve {
        curve: Curve2::Line(l),
        interval,
    } = &u.geom
    else {
        panic!("a cavity's use is a line")
    };
    let (a, b) = (interval.min(), interval.max());
    // A narrow spike near the start, between the points `finish` samples (as `gaps.rs`'s
    // `a_pcurve_the_writer_did_not_prove_is_still_refused`).
    let h = (b - a) / 256.0;
    let dir = l.direction();
    let mut side = Vec2::new(-dir.y, dir.x) * (off / scx_num::fmath::hypot(dir.x, dir.y));
    let mid = l.point(a + 2.0 * h);
    if !domain.contains_point(mid + side, 0.0) {
        side = Vec2::new(-side.x, -side.y);
    }
    let at = [a, a + h, a + 2.0 * h, a + 3.0 * h, b];
    let pts = at
        .iter()
        .enumerate()
        .map(|(i, &t)| l.point(t) + if i == 2 { side } else { Vec2::new(0.0, 0.0) })
        .map(|p| [p.x, p.y])
        .collect();
    let mut knots = vec![a];
    knots.extend(at);
    knots.push(b);
    let bumped = NurbsCurve::<2>::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap();
    u.geom = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(bumped)),
        interval: *interval,
    };
    u.edge
}

/// The face's surface bulged `off` along its normal at its middle control point: the
/// surface differs inside, its boundary curves stay.
fn bulge(d: &mut Draft, f: FaceId, off: f64) {
    let rec = d.face_mut(f).unwrap();
    let Surface::Nurbs(n) = &rec.surface else {
        panic!("a NURBS face")
    };
    let net = n.points();
    let cols = net.rows().next().unwrap().len();
    let rows = net.points().len() / cols;
    assert!(cols >= 3 && rows >= 3);
    let p = |i: usize, j: usize| {
        let q = net.points()[i * cols + j];
        Vec3::new(q[0], q[1], q[2])
    };
    let normal = (p(0, cols - 1) - p(0, 0)).cross(p(rows - 1, 0) - p(0, 0));
    let shift = normal * (off / normal.length());
    let mut pts = net.points().to_vec();
    let m = &mut pts[(rows / 2) * cols + cols / 2];
    *m = [m[0] + shift.x, m[1] + shift.y, m[2] + shift.z];
    let moved = n
        .with_points(scx_nurbs_surface::Net::new(rows, cols, pts).unwrap())
        .unwrap();
    rec.surface = Surface::Nurbs(Arc::new(moved));
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(|f| f.id()).collect()
}

fn edges_of_face(b: &Brep, f: FaceId) -> BTreeSet<EdgeId> {
    b.face(f).unwrap().uses().map(|u| u.edge().id()).collect()
}

fn edges_of_vertex(b: &Brep, v: VertexId) -> BTreeSet<EdgeId> {
    b.vertex(v).unwrap().edges().map(|e| e.id()).collect()
}

#[test]
fn the_base_is_clean_and_its_own_edit_asks_no_gap() {
    let base = nurbs_cavity();
    let plain = feature(&base);
    assert!(gap_list(&plain).is_empty(), "{:?}", plain.list);
    assert!(gap_undecided(&plain).is_empty(), "{:?}", plain.undecided);
    assert!(listed(&base, &base).is_empty());
    let same = since(&base, &base);
    assert_eq!(same.list, plain.list);
    assert!(same.spent.work < plain.spent.work);
}

/// One use's pcurve bumped 50 zones: its face differs, on the same surface, so only the
/// bumped use's edge is asked; the face's other edges are the base's.
#[test]
fn a_bumped_use_asks_its_edge_alone() {
    let base = nurbs_cavity();
    let f = faces(&base)[0];
    let mut d = base.clone().into_draft();
    let e = bump_use(&mut d, f, 50.0 * zone(&base));
    let b = finish(d);
    let found = same_as_feature(&b, &base, &BTreeSet::from([e]), true);
    assert!(
        found
            .list
            .iter()
            .any(|x| matches!(x, Finding::PcurveOffEdge { edge, .. } if *edge == e)),
        "{:?}",
        found.list
    );
}

/// A vertex given a wider recorded accuracy: its edges are asked (their ends' allowance
/// reads it), nothing else; nothing is found, as plain `Feature` finds nothing.
#[test]
fn a_vertex_record_asks_its_edges() {
    let base = nurbs_cavity();
    let v = base.vertices().next().unwrap().id();
    let mut d = base.clone().into_draft();
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(3.0 * zone(&base))).unwrap(),
        basis: Basis::Measured,
    }));
    let b = finish(d);
    let want = edges_of_vertex(&b, v);
    assert_eq!(want.len(), 3);
    same_as_feature(&b, &base, &want, false);
}

/// A face's surface bulged 20 zones inside: every edge of the face is asked (each reads
/// the surface), and no other; nothing is found, as plain `Feature` finds nothing.
#[test]
fn a_changed_surface_asks_every_edge_of_its_face() {
    let base = nurbs_cavity();
    let f = faces(&base)[1];
    let mut d = base.clone().into_draft();
    bulge(&mut d, f, 20.0 * zone(&base));
    let b = finish(d);
    let want = edges_of_face(&b, f);
    assert_eq!(want.len(), 4);
    same_as_feature(&b, &base, &want, false);
}

/// One edit in two places: a face's surface changed and one of its uses bumped (the edit's
/// region), and a use bumped on a face away from it (a gap planted outside the region the
/// feature is about). Both gaps are found, as plain `Feature` finds them, and only the
/// edges of the changed face and the far use are asked.
#[test]
fn gaps_in_and_away_from_the_edit_are_both_found() {
    let base = nurbs_cavity();
    let near_face = faces(&base)[1];
    let near = edges_of_face(&base, near_face);
    let far = faces(&base)
        .into_iter()
        .find(|&f| edges_of_face(&base, f).is_disjoint(&near))
        .expect("a face away from the bulged one");
    let mut d = base.clone().into_draft();
    bulge(&mut d, near_face, 20.0 * zone(&base));
    let inside = bump_use(&mut d, near_face, 50.0 * zone(&base));
    let away = bump_use(&mut d, far, 50.0 * zone(&base));
    let b = finish(d);
    let mut want = near.clone();
    want.insert(away);
    let found = same_as_feature(&b, &base, &want, true);
    let at: BTreeSet<EdgeId> = gap_list(&found)
        .iter()
        .filter_map(|x| match x {
            Finding::PcurveOffEdge { edge, .. } => Some(*edge),
            _ => None,
        })
        .collect();
    assert_eq!(at, BTreeSet::from([inside, away]));
}

/// What `check_since` takes on trust: a gap the base already had, on an edge the edit left
/// as it was, is the base's and is not asked again (the base's own check found it), though
/// plain `Feature` finds it. The gap the edit made is found.
#[test]
fn a_gap_the_base_had_is_taken_as_the_base_passed_it() {
    let clean = nurbs_cavity();
    let fs = faces(&clean);
    let mut d = clean.clone().into_draft();
    let old = bump_use(&mut d, fs[0], 50.0 * zone(&clean));
    let base = finish(d);
    let mut d = base.clone().into_draft();
    let new = bump_use(&mut d, fs[5], 50.0 * zone(&base));
    assert_ne!(old, new);
    let b = finish(d);
    assert_eq!(listed(&b, &base), BTreeSet::from([new]));
    let edges = |f: &Findings| -> BTreeSet<EdgeId> {
        gap_list(f)
            .iter()
            .filter_map(|x| match x {
                Finding::PcurveOffEdge { edge, .. } => Some(*edge),
                _ => None,
            })
            .collect()
    };
    assert_eq!(edges(&feature(&b)), BTreeSet::from([old, new]));
    assert_eq!(edges(&since(&b, &base)), BTreeSet::from([new]));
    assert_eq!(edges(&edit(&b, &base)), BTreeSet::from([new]));
}

/// `check_edit` scopes the gaps under `Feature` alone: under every other scope it is
/// `check`, findings and work, though the edit's base would scope them.
#[test]
fn check_edit_is_check_under_every_other_scope() {
    let clean = nurbs_cavity();
    let fs = faces(&clean);
    let mut d = clean.clone().into_draft();
    bump_use(&mut d, fs[0], 50.0 * zone(&clean));
    let base = finish(d);
    let mut d = base.clone().into_draft();
    bump_use(&mut d, fs[5], 50.0 * zone(&base));
    let b = finish(d);
    for scope in [Scope::Import, Scope::Stitched, Scope::Full] {
        let plain = cx_run(&b, |cx| scx_check::check(&b, cx, scope).unwrap());
        let edited = edit_at(&b, &base, scope);
        assert_eq!(edited.list, plain.list, "{scope:?}");
        assert_eq!(edited.undecided, plain.undecided, "{scope:?}");
        assert_eq!(edited.spent.work, plain.spent.work, "{scope:?}");
    }
}
