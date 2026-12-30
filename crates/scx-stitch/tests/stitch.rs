// Written for solidcorex. Apache-2.0.
//! `stitch` on sheets of known placement (74 §4.3, ST1 and ST2; ST3's solids are in
//! `orient.rs`): vertices identified within
//! coincidence and not beyond, lineage per operand, the accuracy raise, the refusals, edges
//! joined within coincidence and not beyond, cut at another sheet's vertex, left open when
//! ambiguous or undecided, and determinism under re-run and permutation.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, EntityKind, FaceRecord,
    LoopRecord, Operand, Origin, RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{
    Left, Seam, SolidFault, StitchError, StitchRefusal, Stitched, Want, stitch, stitch_along,
    stitch_within,
};
use scx_surface::{Aim, Plane, Surface, curve_curve_gap, point_curve_gap};
use scx_testkit::bodies::{Kind, generate};

const ZONE: f64 = 1.0e-5;

/// The unit quad sheet `[0,1]² × {0}`, moved by `d`.
fn sheet_draft(d: Vec3) -> Draft {
    let mut draft = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    draft
        .transform(&Affine::translation(d), &Document::default())
        .unwrap();
    draft
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn sheet(d: Vec3) -> Brep {
    finish(sheet_draft(d))
}

/// `sheet(d)` with the vertex at `p` given accuracy `acc`.
fn sheet_with(d: Vec3, p: Point3, acc: f64) -> Brep {
    let mut draft = sheet_draft(d);
    let v = draft
        .vertices()
        .find(|v| v.point().distance(p) < 1e-12)
        .map(scx_brep::Vertex::id)
        .unwrap();
    draft.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
        basis: Basis::Measured,
    }));
    finish(draft)
}

fn run(sheets: &[&Brep]) -> Result<Stitched, StitchError> {
    run_in(Document::default(), sheets)
}

fn run_limited(sheets: &[&Brep], limit: u64) -> Result<Stitched, StitchError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(limit);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(sheets, Want::Sheets, &mut cx)
}

/// A planar sheet in `z = 0` of one face: `points`, `edges` as (curve, interval, ends),
/// and the loop as (edge, sense), its pcurves written exact.
fn face_sheet(
    points: &[Point3],
    edges: Vec<(Curve, [f64; 2], [usize; 2])>,
    lp: &[(usize, Sense)],
) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = points
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let es: Vec<_> = edges
        .into_iter()
        .map(|(curve, [lo, hi], [a, b])| {
            let interval = Extent1d::new(lo, hi).unwrap();
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                [vs[a], vs[b]],
            ))
            .unwrap()
        })
        .collect();
    let uses = lp
        .iter()
        .map(|&(e, sense)| EdgeUse::new(es[e], sense, UseGeom::Point(Point2::ORIGIN)))
        .collect();
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let f = d
        .add_face(FaceRecord::new(
            plane,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    finish(d)
}

fn line(p: Point3, q: Point3) -> Curve {
    Curve::Line(Line::new(p, q - p).unwrap())
}

/// The upper half of the unit disc, and the region over the arc of radius `1 + delta` up
/// to `y = 2` between `x = -(1 + delta)` and `1 + delta`: their arcs run opposite ways.
fn discs(delta: f64) -> (Brep, Brep) {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let up = Circle::new(
        Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let (pa, pb) = (Point3::new(1.0, 0.0, 0.0), Point3::new(-1.0, 0.0, 0.0));
    let half = face_sheet(
        &[pa, pb],
        vec![
            (Curve::Circle(up), [0.0, std::f64::consts::PI], [0, 1]),
            (line(pb, pa), [0.0, 1.0], [1, 0]),
        ],
        &[(0, Sense::Forward), (1, Sense::Forward)],
    );
    let r = 1.0 + delta;
    // About -z from -x: from (-r, 0) over the top to (r, 0).
    let down = Circle::new(
        Frame::new(Point3::ORIGIN, -z, Vec3::new(-1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let (qa, qb) = (Point3::new(r, 0.0, 0.0), Point3::new(-r, 0.0, 0.0));
    let (qc, qd) = (Point3::new(-r, 2.0, 0.0), Point3::new(r, 2.0, 0.0));
    let over = face_sheet(
        &[qa, qd, qc, qb],
        vec![
            (line(qa, qd), [0.0, 1.0], [0, 1]),
            (line(qd, qc), [0.0, 1.0], [1, 2]),
            (line(qc, qb), [0.0, 1.0], [2, 3]),
            (Curve::Circle(down), [0.0, std::f64::consts::PI], [3, 0]),
        ],
        &[
            (0, Sense::Forward),
            (1, Sense::Forward),
            (2, Sense::Forward),
            (3, Sense::Forward),
        ],
    );
    (half, over)
}

fn run_in(doc: Document, sheets: &[&Brep]) -> Result<Stitched, StitchError> {
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(sheets, Want::Sheets, &mut cx)
}

fn points(b: &Brep) -> Vec<[u64; 3]> {
    let mut v: Vec<[u64; 3]> = b
        .vertices()
        .map(|v| {
            let p = v.point();
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
        })
        .collect();
    v.sort_unstable();
    v
}

fn vertex_at(b: &Brep, p: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(p) < 1e-9)
        .map(scx_brep::Vertex::id)
        .unwrap()
}

#[test]
fn sheets_touching_at_a_corner_share_one_vertex() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0, 1.0, 0.0));
    let out = run(&[&a, &b]).unwrap();
    let body = &out.done.body;
    assert_eq!(body.vertices().count(), 7);
    assert_eq!(body.edges().count(), 8);
    assert_eq!(body.faces().count(), 2);
    let corner = vertex_at(&a, Point3::new(1.0, 1.0, 0.0));
    assert_eq!(out.report.identified.len(), 1);
    let id = &out.report.identified[0];
    assert_eq!(id.vertex, corner, "sheet 0's vertex keeps its id");
    assert_eq!(id.members.len(), 2);
    assert_eq!(id.members[0], (Operand::from_raw(0), corner));
    assert_eq!(id.members[1].0, Operand::from_raw(1));
    assert_eq!(id.spread.mm(), 0.0);
    let c = &out.done.changes.vertices.coincident;
    assert_eq!(c.len(), 1);
    assert_eq!(
        (c[0].operand, c[0].entity, c[0].onto),
        (Operand::from_raw(1), id.members[1].1, corner)
    );
    let w = &out.done.report.warnings;
    assert!(
        w.iter()
            .any(|w| w.kind == WarningKind::Coincident && w.entity == Entity::Vertex(corner))
    );
    assert!(out.done.report.raised.is_empty());
    // Every other vertex of sheet 1 is new, derived from its operand vertex.
    let created = &out.done.changes.vertices.created;
    assert_eq!(created.len(), 3);
    for (_, o) in created {
        assert!(
            matches!(o.as_slice(), [Origin::Operand(op, Entity::Vertex(_))] if *op == Operand::from_raw(1))
        );
    }
    assert_eq!(out.done.changes.edges.created.len(), 4);
    assert_eq!(out.done.changes.faces.created.len(), 1);
}

#[test]
fn identification_stops_at_coincidence() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let near = sheet(Vec3::new(1.0 + 0.5 * ZONE, 1.0, 0.0));
    let far = sheet(Vec3::new(1.0 + 2.0 * ZONE, 1.0, 0.0));
    let joined = run(&[&a, &near]).unwrap();
    assert_eq!(joined.done.body.vertices().count(), 7);
    // The merged point is the lower of the two (equal reach): sheet 0's.
    assert_eq!(joined.report.identified[0].kept.0, Operand::from_raw(0));
    let apart = run(&[&a, &far]).unwrap();
    assert_eq!(apart.done.body.vertices().count(), 8);
    assert!(apart.report.identified.is_empty());
    assert!(apart.done.changes.vertices.coincident.is_empty());
}

#[test]
fn a_far_merge_raises_the_kept_accuracy_measured() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let d = Vec3::new(1.005, 1.0, 0.0);
    let b = sheet_with(d, Point3::new(1.005, 1.0, 0.0), 0.01);
    let out = run(&[&a, &b]).unwrap();
    let corner = vertex_at(&a, Point3::new(1.0, 1.0, 0.0));
    let id = &out.report.identified[0];
    assert_eq!(id.vertex, corner);
    assert_eq!(id.kept.0, Operand::from_raw(0), "the smaller reach is kept");
    assert!((id.spread.mm() - 0.005).abs() < 1e-12);
    let raise = &out.done.report.raised;
    assert_eq!(raise.len(), 1);
    assert_eq!(raise[0].entity, Entity::Vertex(corner));
    assert!((raise[0].after.length().mm() - 0.005).abs() < 1e-12);
    let v = out.done.body.vertex(corner).unwrap();
    let rec = v.accuracy().unwrap();
    assert_eq!(rec.basis, Basis::Measured);
    assert!(
        out.done
            .report
            .warnings
            .iter()
            .any(|w| w.kind == WarningKind::AccuracyRaised)
    );
}

#[test]
fn a_shared_edge_is_joined() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0, 0.0, 0.0));
    let out = run(&[&a, &b]).unwrap();
    let body = &out.done.body;
    assert_eq!(body.vertices().count(), 6);
    assert_eq!(body.edges().count(), 7);
    assert_eq!(body.faces().count(), 2);
    assert_eq!(out.report.joined.len(), 1);
    assert!(out.report.left.is_empty() && out.report.split.is_empty());
    let j = &out.report.joined[0];
    assert!(j.gap.mm() <= 1e-12, "{:?}", j.gap);
    // The kept edge is sheet 0's (equal reach, equal midpoint, the lower sheet).
    let seam = a
        .edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| a.vertex(v).unwrap().point().x == 1.0)
        })
        .unwrap()
        .id();
    assert_eq!(j.edge, seam);
    assert_eq!(body.edge(seam).unwrap().fins().len(), 2);
    let merged = &out.done.changes.edges.merged;
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].survivor, seam);
    assert!(
        out.done
            .report
            .warnings
            .iter()
            .any(|w| w.kind == WarningKind::Coincident && w.entity == Entity::Edge(seam))
    );
}

#[test]
fn edges_are_joined_within_coincidence_and_not_beyond() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let near = sheet(Vec3::new(1.0 + 0.5 * ZONE, 0.0, 0.0));
    let far = sheet(Vec3::new(1.0 + 2.0 * ZONE, 0.0, 0.0));
    let joined = run(&[&a, &near]).unwrap();
    assert_eq!(joined.done.body.edges().count(), 7);
    let gap = joined.report.joined[0].gap.mm();
    assert!(
        (0.5 * ZONE..=0.5 * ZONE * (1.0 + 1e-9)).contains(&gap),
        "{gap}"
    );
    let apart = run(&[&a, &far]).unwrap();
    assert_eq!(apart.done.body.edges().count(), 8);
    assert!(apart.report.joined.is_empty() && apart.report.left.is_empty());
}

/// [`stitch_along`] within 0.01: the shells holding faces, the edges and the vertices, with how
/// many edges were joined; and the body with what was left.
type Sewn = (([usize; 3], usize), Brep, Vec<Left>);

fn sewn_along(sheets: &[&Brep], seams: &[Seam]) -> Sewn {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let gap = Length::from_mm(0.01);
    let out = stitch_along(sheets, seams, gap, Want::Sheets, &mut cx).unwrap();
    let body = out.done.body;
    let shells = body.shells().filter(|s| s.faces().next().is_some());
    let counts = [
        shells.count(),
        body.edges().count(),
        body.vertices().count(),
    ];
    ((counts, out.report.joined.len()), body, out.report.left)
}

/// The edge of the unit square `s` whose two ends have `on`.
fn side(s: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let whole = |e: &scx_brep::Edge<'_>| e.ends().iter().all(|&v| on(s.vertex(v).unwrap().point()));
    s.edges().find(whole).unwrap().id()
}

/// The three pairings of edge `e` of sheets 0, 1 and 2.
fn three_ways(e: EdgeId) -> [Seam; 3] {
    [[0, 1], [1, 2], [0, 2]].map(|sheets| Seam {
        sheets,
        edges: [e, e],
    })
}

/// A seam is decided before a vertex is merged: edges that do not become one keep their own
/// ends. Three squares 0.009 apart within a gap of 0.01: the outer two are 0.018 apart, so the
/// middle one has two partners and the three are no one edge. Three in one place are within,
/// every pair, but their faces have no order round the edge.
#[test]
fn a_group_of_seams_that_is_no_one_edge_merges_no_vertex() {
    let at = |z: f64| sheet(Vec3::new(0.0, 0.0, z));
    let (a, b, c) = (at(0.0), at(0.009), at(0.018));
    let right = side(&a, |p| p.x == 1.0);
    let (counts, _, left) = sewn_along(&[&a, &b, &c], &three_ways(right));
    assert_eq!(counts, ([3, 12, 12], 0));
    assert!(
        matches!(left.as_slice(), [Left::Ambiguous { partners, .. }] if partners.len() == 2),
        "{left:?}"
    );
    let (counts, _, left) = sewn_along(&[&a, &at(0.0), &at(0.0)], &three_ways(right));
    assert_eq!(counts, ([3, 12, 12], 0));
    assert_eq!(left.len(), 3, "{left:?}");

    // the first two also share their edge along y = 0: it joins, and takes the end it has in
    // common with the group's edge with it, and no more
    let low = side(&a, |p| p.y == 0.0);
    let mut seams = three_ways(right).to_vec();
    seams.push(Seam {
        sheets: [0, 1],
        edges: [low, low],
    });
    let (counts, _, _) = sewn_along(&[&a, &b, &c], &seams);
    assert_eq!(counts, ([2, 11, 10], 1));
}

/// One seam given twice, and once more the other way round, is one seam.
#[test]
fn a_seam_given_twice_is_one_seam() {
    let (a, b) = (
        sheet(Vec3::new(0.0, 0.0, 0.0)),
        sheet(Vec3::new(0.0, 0.0, 0.009)),
    );
    let right = side(&a, |p| p.x == 1.0);
    let [seam, ..] = three_ways(right);
    let back = Seam {
        sheets: [1, 0],
        edges: [right, right],
    };
    for seams in [vec![seam], vec![seam, seam], vec![seam, back, seam]] {
        let (counts, _, left) = sewn_along(&[&a, &b], &seams);
        assert_eq!(counts, ([1, 7, 6], 1), "{seams:?}");
        assert!(left.is_empty(), "{left:?}");
    }
}

/// Three squares round one edge, turned a third of a turn from each other: one edge of three
/// faces, two edges and four vertices fewer.
#[test]
fn three_sheets_round_one_seam_share_its_edge() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let right = side(&a, |p| p.x == 1.0);
    let turned = |s: f64| {
        let mut d = sheet_draft(Vec3::new(-1.0, 0.0, 0.0));
        let half_root_3 = 0.75f64.sqrt();
        let about = Affine::from_axes(
            Vec3::new(-0.5, 0.0, s * half_root_3),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-s * half_root_3, 0.0, -0.5),
            Point3::new(1.0, 0.0, 0.0),
        );
        d.transform(&about, &Document::default()).unwrap();
        finish(d)
    };
    let (b, c) = (turned(1.0), turned(-1.0));
    let (counts, body, left) = sewn_along(&[&a, &b, &c], &three_ways(right));
    assert_eq!(counts, ([1, 10, 8], 1));
    assert!(left.is_empty(), "{left:?}");
    let mut fins: Vec<usize> = body.edges().map(|e| e.fins().len()).collect();
    fins.sort_unstable();
    assert_eq!(fins, [1, 1, 1, 1, 1, 1, 1, 1, 1, 3]);
}

/// [`stitch_along`]: only the edges named are joined, whatever else lies in one place, and
/// two sheets share no vertex but at the end of a joined edge.
#[test]
fn sheets_are_joined_along_the_seams_given_alone() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let right = a
        .edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| a.vertex(v).unwrap().point().x == 1.0)
        })
        .unwrap()
        .id();
    let along = |b: &Brep, seams: &[Seam]| sewn_along(&[&a, b], seams).0;
    let seam = [Seam {
        sheets: [0, 1],
        edges: [right, right],
    }];
    // the same square twice, every edge on its twin
    let twin = sheet(Vec3::new(0.0, 0.0, 0.0));
    assert_eq!(along(&twin, &[]), ([2, 8, 8], 0));
    assert_eq!(along(&twin, &seam), ([1, 7, 6], 1));
    // moved by less than the gap, and by more
    let near = sheet(Vec3::new(0.0, 0.0, 0.009));
    assert_eq!(along(&near, &seam), ([1, 7, 6], 1));
    let far = sheet(Vec3::new(0.0, 0.0, 0.011));
    assert_eq!(along(&far, &seam), ([2, 8, 8], 0));
    // turned about the corner (1, 0): one end of the seam in place, the other 0.6 off
    let mut turned = sheet_draft(Vec3::new(-1.0, 0.0, 0.0));
    let about = Affine::from_axes(
        Vec3::new(0.8, 0.6, 0.0),
        Vec3::new(-0.6, 0.8, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, 0.0),
    );
    turned.transform(&about, &Document::default()).unwrap();
    assert_eq!(along(&finish(turned), &seam), ([2, 8, 8], 0));
}

#[test]
fn a_vertex_on_another_sheets_edge_cuts_it_and_the_overlap_is_joined() {
    // b's corner (0.5, 1) is inside a's top edge, a's corner (1, 1) inside b's bottom one:
    // each is cut there, and the two pieces over [0.5, 1] are one edge.
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(0.5, 1.0, 0.0));
    let out = run(&[&a, &b]).unwrap();
    let body = &out.done.body;
    assert_eq!(body.vertices().count(), 8);
    assert_eq!(body.edges().count(), 9);
    assert_eq!(out.report.split.len(), 2);
    assert_eq!(out.report.joined.len(), 1);
    let j = body.edge(out.report.joined[0].edge).unwrap();
    let mut xs = j.ends().map(|v| body.vertex(v).unwrap().point().x);
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs, [0.5, 1.0]);
    assert_eq!(j.fins().len(), 2);
    // Both joined pieces are made by the cuts, so the change log holds no merge of an
    // input edge: the absorbed piece is simply never created.
    // Each cut's new piece is derived from the edge it cuts (an operand edge's origin, for
    // a copied one): sheet 0's four edges and five created, each with an origin.
    let created = &out.done.changes.edges.created;
    assert_eq!(created.len(), 5, "{created:?}");
    assert!(created.iter().all(|(_, o)| !o.as_slice().is_empty()));
    assert!(out.done.report.raised.is_empty(), "the cuts are exact");
}

/// A cubic Bezier `C` from `(2, 0)` over `(2, 1)` and `(0, 1)` to `(0, 0)`, in `z = 0`.
fn cubic(p: [(f64, f64); 4]) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = p.iter().map(|&(x, y)| [x, y, 0.0]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

#[test]
fn a_vertex_inside_a_cubic_nurbs_edge_cuts_it_at_its_foot() {
    // Sheet a: the line (0,0)-(2,0) and the cubic C back over it. Sheet b, above C: C's two
    // halves (de Casteljau at 1/2, meeting at C(1/2) = (1, 0.75)) and two lines to (1, 2).
    // b's corner (1, 0.75) lies inside a's cubic edge: the stitch finds its foot on the
    // NURBS curve (t = 1/2) and cuts a's edge there, and each half is joined. The pin's split
    // pass inverts any curve kind; on main this refused as waiting on the NURBS foot.
    let mid = Point3::new(1.0, 0.75, 0.0);
    let a = face_sheet(
        &[Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)],
        vec![
            (
                line(Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)),
                [0.0, 1.0],
                [0, 1],
            ),
            (
                cubic([(2.0, 0.0), (2.0, 1.0), (0.0, 1.0), (0.0, 0.0)]),
                [0.0, 1.0],
                [1, 0],
            ),
        ],
        &[(0, Sense::Forward), (1, Sense::Forward)],
    );
    let top = Point3::new(1.0, 2.0, 0.0);
    let b = face_sheet(
        &[Point3::ORIGIN, mid, Point3::new(2.0, 0.0, 0.0), top],
        vec![
            (
                cubic([(1.0, 0.75), (0.5, 0.75), (0.0, 0.5), (0.0, 0.0)]),
                [0.0, 1.0],
                [1, 0],
            ),
            (
                cubic([(2.0, 0.0), (2.0, 0.5), (1.5, 0.75), (1.0, 0.75)]),
                [0.0, 1.0],
                [2, 1],
            ),
            (line(Point3::new(2.0, 0.0, 0.0), top), [0.0, 1.0], [2, 3]),
            (line(top, Point3::ORIGIN), [0.0, 1.0], [3, 0]),
        ],
        &[
            (0, Sense::Reversed),
            (1, Sense::Reversed),
            (2, Sense::Forward),
            (3, Sense::Forward),
        ],
    );
    let out = run(&[&a, &b]).unwrap();
    assert_eq!(out.report.split.len(), 1, "{:?}", out.report.split);
    assert_eq!(out.report.joined.len(), 2, "{:?}", out.report.joined);
    let body = &out.done.body;
    assert_eq!(body.vertices().count(), 4);
    assert_eq!(body.edges().count(), 5);
    let shared = body.edges().filter(|e| e.fins().len() == 2).count();
    assert_eq!(shared, 2);
    // The cut is at C(1/2): a vertex there within the coincidence.
    let at = body
        .vertices()
        .map(|v| (v.point() - mid).length())
        .fold(f64::INFINITY, f64::min);
    assert!(at < 1e-12, "{at}");
    // The same in the other order.
    let other = run(&[&b, &a]).unwrap();
    assert_eq!(other.report.split.len(), 1);
    assert_eq!(other.report.joined.len(), 2);
}

#[test]
fn an_edge_with_two_possible_partners_is_left_open() {
    // b and c lie on each other, both against a: a's right edge and b's and c's left
    // edges are each within coincidence of two others, so none is joined.
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0, 0.0, 0.0));
    let c = sheet(Vec3::new(1.0, 0.0, 0.0));
    let out = run(&[&a, &b, &c]).unwrap();
    let open: Vec<_> = out
        .report
        .left
        .iter()
        .filter_map(|l| match l {
            Left::Ambiguous { edge, partners } => Some((*edge, partners.len())),
            _ => None,
        })
        .collect();
    assert_eq!(open.len(), 3, "{:?}", out.report.left);
    assert!(open.iter().all(|&(_, n)| n == 2));
    for (e, _) in &open {
        assert!(out.report.joined.iter().all(|j| j.edge != *e));
    }
    // b's other three edges have only c's to join.
    assert_eq!(out.report.joined.len(), 3);
}

#[test]
fn a_join_no_share_decides_is_left_undecided() {
    // An arc against a coaxial arc 0.9 coincidence out is a plateau of equal distances: a
    // small budget leaves it open, a large one joins it, and no budget guesses.
    let (a, b) = discs(0.9 * ZONE);
    let mut open = 0;
    let mut decided = 0;
    for limit in [40, 60, 80, 120, 200, 400, 1_000, 4_000, 20_000, 200_000] {
        match run_limited(&[&a, &b], limit) {
            Ok(out) => {
                if out.report.undecided() > 0 {
                    assert!(out.report.joined.is_empty());
                    assert!(out.report.spent().is_some(), "{limit}");
                    assert!(matches!(
                        out.report.left[0],
                        Left::Undecided {
                            with: Entity::Edge(_),
                            ..
                        }
                    ));
                    open += 1;
                } else {
                    assert_eq!(out.report.joined.len(), 1, "{limit}");
                    decided += 1;
                }
            }
            Err(StitchError::Exhausted { .. }) => {}
            Err(e) => panic!("{e:?}"),
        }
    }
    assert!(open > 0 && decided > 0, "{open} {decided}");
}

/// The same two sheets asked to close: with too little to tell whether the arcs join, the stitch
/// is out of budget, and never says that an edge is open or undecided, which more may change.
#[test]
fn a_solid_no_share_decides_is_out_of_budget() {
    let (a, b) = discs(0.9 * ZONE);
    let solid = |limit: u64| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        stitch(&[&a, &b], Want::Solid, &mut cx).unwrap_err()
    };
    let mut on_a_share = 0;
    for limit in [40, 60, 80, 120, 200, 400, 1_000, 4_000, 20_000, 200_000] {
        let sheets = run_limited(&[&a, &b], limit);
        let told = matches!(solid(limit), StitchError::Exhausted { .. });
        if let Ok(out) = &sheets {
            assert_eq!(told, out.report.spent().is_some(), "{limit}");
            on_a_share += u32::from(told);
        }
    }
    assert!(on_a_share > 0);
    // with enough of it they are one sheet, which closes nothing
    let e = solid(200_000);
    assert!(
        matches!(e, StitchError::Refused(StitchRefusal::NotSolid { .. })),
        "{e:?}"
    );
}

/// Along seams given each seam is told by itself. Two half discs over one line, the arc of the
/// second bulged by the gap: with both edges named the arcs alone may close them, and a share that
/// ran out there ends the call as spent. With a square beside them that no seam names, no budget
/// closes the sheets: its edges are open, whatever is told of the arcs.
#[test]
fn a_free_edge_beside_the_seams_is_open_whatever_a_share_left() {
    let gap = 0.01;
    let half = |bulge: f64| {
        let top = 1.0 + bulge;
        let r = (1.0 + top * top) / (2.0 * top);
        let at = Point3::new(0.0, top - r, 0.0);
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let arc = Circle::new(
            Frame::new(at, z, x).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let from = scx_num::fmath::atan2(-at.y, 1.0);
        let (pa, pb) = (Point3::new(1.0, 0.0, 0.0), Point3::new(-1.0, 0.0, 0.0));
        face_sheet(
            &[pa, pb],
            vec![
                (
                    Curve::Circle(arc),
                    [from, std::f64::consts::PI - from],
                    [0, 1],
                ),
                (line(pb, pa), [0.0, 1.0], [1, 0]),
            ],
            &[(0, Sense::Forward), (1, Sense::Forward)],
        )
    };
    let (a, b) = (half(0.0), half(gap));
    let beside = sheet(Vec3::new(5.0, 0.0, 0.0));
    let [arcs, lines] = [0, 1].map(|k| {
        let edge = |s: &Brep| s.edges().nth(k).unwrap().id();
        Seam {
            sheets: [0, 1],
            edges: [edge(&a), edge(&b)],
        }
    });
    let run = |sheets: &[&Brep], want: Want, limit: u64| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        stitch_along(sheets, &[arcs, lines], Length::from_mm(gap), want, &mut cx)
    };
    let mut on_a_share = 0;
    // the sheets are told from a grant of 72 on, the solid's fault from 81: 60 and 69 before the merging of
    // two vertices was paid for (#959)
    for limit in [81, 100, 120, 160, 200, 300, 400, 600, 1_000, 4_000] {
        let Ok(out) = run(&[&a, &b, &beside], Want::Sheets, limit) else {
            continue;
        };
        let e = run(&[&a, &b, &beside], Want::Solid, limit).unwrap_err();
        assert!(
            matches!(
                e,
                StitchError::Refused(StitchRefusal::NotSolid {
                    why: SolidFault::Open,
                    ..
                })
            ),
            "{limit}: {e:?}"
        );
        assert_eq!(out.report.joined.len(), 1, "{limit}: the lines");
        let Ok(two) = run(&[&a, &b], Want::Sheets, limit) else {
            continue;
        };
        if two.report.spent().is_some() {
            on_a_share += 1;
            let e = run(&[&a, &b], Want::Solid, limit).unwrap_err();
            assert!(matches!(e, StitchError::Exhausted { .. }), "{limit}: {e:?}");
        }
    }
    assert!(on_a_share > 0);
    // empty slots of deleted edges before the square: neither walked nor paid for, so each grant
    // has the answer it has without them, and a grant that ends is told as that
    let holed = |n: u32| {
        let mut d = Draft::new();
        d.append(&a).unwrap();
        d.skip(EntityKind::Edge, n).unwrap();
        d.finish(&Document::default()).unwrap().0
    };
    let told = |a: &Brep, limit: u64| match run(&[a, &b, &beside], Want::Solid, limit) {
        Err(StitchError::Exhausted { .. }) => false,
        Err(StitchError::Refused(StitchRefusal::NotSolid {
            operand,
            why: SolidFault::Open,
            ..
        })) => {
            assert_eq!(operand.index(), 2, "{limit}");
            true
        }
        other => panic!("{limit}: {other:?}"),
    };
    let plain: Vec<bool> = (1..=200).map(|limit| told(&a, limit)).collect();
    // spent below one grant, open from there on
    let first = plain.iter().position(|open| *open).unwrap();
    assert!((1..=80).contains(&first), "{first}");
    assert!(plain.iter().skip(first).all(|open| *open), "{plain:?}");
    for n in [8_192, 65_536] {
        let a = holed(n);
        let got: Vec<bool> = (1..=200).map(|limit| told(&a, limit)).collect();
        assert_eq!(got, plain, "{n}");
    }
}

#[test]
fn arcs_run_opposite_ways_are_joined_within_coincidence() {
    let (a, b) = discs(0.5 * ZONE);
    let out = run(&[&a, &b]).unwrap();
    assert_eq!(out.report.joined.len(), 1);
    // The recorded gap is the certified upper bound, which need only fall within
    // coincidence: at least the true 0.5 coincidence, at most coincidence.
    let gap = out.report.joined[0].gap.mm();
    assert!((0.5 * ZONE..=ZONE).contains(&gap), "{gap}");
    assert_eq!(out.done.body.edges().count(), 5);
    let (a, b) = discs(2.0 * ZONE);
    let out = run(&[&a, &b]).unwrap();
    assert!(out.report.joined.is_empty());
    assert_eq!(out.done.body.edges().count(), 6);
}

#[test]
fn one_sheets_vertices_within_coincidence_are_refused() {
    let a = sheet_with(Vec3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0), 1.0);
    let b = sheet(Vec3::new(5.0, 0.0, 0.0));
    let e = run(&[&b, &a]).unwrap_err();
    match e {
        StitchError::Refused(StitchRefusal::VerticesWithinCoincidence { operand, vertices }) => {
            assert_eq!(operand, Operand::from_raw(1));
            assert!(vertices[0] < vertices[1]);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn another_documents_sheet_is_refused() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let e = run_in(doc, &[&a]).unwrap_err();
    assert_eq!(
        e,
        StitchError::Refused(StitchRefusal::OtherDocument {
            operand: Operand::from_raw(0)
        })
    );
}

#[test]
fn no_sheets_give_an_empty_body_and_one_gives_itself() {
    let out = run(&[]).unwrap();
    assert_eq!(out.done.body.vertices().count(), 0);
    assert!(out.done.changes.is_empty());
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let one = run(&[&a]).unwrap();
    assert_eq!(points(&one.done.body), points(&a));
    assert!(one.done.changes.is_empty());
    assert!(one.done.report.is_clean());
}

#[test]
fn a_stitch_is_deterministic_and_its_points_do_not_follow_the_order() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0 + 0.5 * ZONE, 1.0, 0.0));
    let c = sheet(Vec3::new(-1.0, -1.0 - 0.3 * ZONE, 0.0));
    let one = run(&[&a, &b, &c]).unwrap();
    let again = run(&[&a, &b, &c]).unwrap();
    assert_eq!(one.report, again.report);
    assert_eq!(one.done.changes, again.done.changes);
    assert_eq!(points(&one.done.body), points(&again.done.body));
    for order in [[&b, &a, &c], [&c, &b, &a], [&a, &c, &b]] {
        let other = run(&order).unwrap();
        assert_eq!(points(&other.done.body), points(&one.done.body));
        assert_eq!(other.report.identified.len(), 2);
    }
}

fn midpoints(b: &Brep) -> Vec<[u64; 3]> {
    let mut v: Vec<[u64; 3]> = b
        .edges()
        .filter_map(|e| match &e.geometry().shape {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                Some([p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    v.sort_unstable();
    v
}

#[test]
fn joins_and_cuts_do_not_follow_the_order() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0 + 0.3 * ZONE, 0.0, 0.0));
    let c = sheet(Vec3::new(0.5, 1.0 - 0.2 * ZONE, 0.0));
    let d = sheet(Vec3::new(1.0, -1.0, 0.0));
    let one = run(&[&a, &b, &c, &d]).unwrap();
    let again = run(&[&a, &b, &c, &d]).unwrap();
    assert_eq!(one.report, again.report);
    assert_eq!(one.done.changes, again.done.changes);
    let (p, m) = (points(&one.done.body), midpoints(&one.done.body));
    for order in [[&d, &c, &b, &a], [&b, &a, &d, &c], [&c, &d, &a, &b]] {
        let other = run(&order).unwrap();
        assert_eq!(points(&other.done.body), p);
        assert_eq!(midpoints(&other.done.body), m);
        assert_eq!(other.report.joined.len(), one.report.joined.len());
        assert_eq!(other.report.split.len(), one.report.split.len());
    }
}

/// The pin's stitch bounds (`heal/stitch/bounds.rs`) against their closed forms, through
/// the gaps the stitch measures with: a degree-one hat of height 1 between samples, a
/// rational arc of height 2/3, and a reversed sub-range.
#[test]
fn the_gaps_hold_the_pins_bound_truths() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc as A;
    let nurbs = |deg: usize, knots: Vec<f64>, pts: &[(f64, f64)], w: Option<Vec<f64>>| {
        Curve::Nurbs(A::new(
            NurbsCurve::new(
                KnotVector::new(deg, knots).unwrap(),
                pts.iter().map(|&(x, y)| [x, y, 0.0]).collect(),
                w,
            )
            .unwrap(),
        ))
    };
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let gap = |a: &Curve, ao: &Extent1d, b: &Curve, bo: &Extent1d| {
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        // A bracket the precision limit stops is still a bracket.
        let held = |r: Result<scx_surface::Bracket, scx_surface::GapError>| match r {
            Ok(b) => b,
            Err(scx_surface::GapError::Undecided { reached, .. }) => reached,
            Err(e) => panic!("{e:?}"),
        };
        let x = held(curve_curve_gap(
            a,
            ao,
            b,
            bo,
            Aim::Width(1e-12),
            &mut budget,
            &stop,
        ));
        let y = held(curve_curve_gap(
            b,
            bo,
            a,
            ao,
            Aim::Width(1e-12),
            &mut budget,
            &stop,
        ));
        (x.lower().max(y.lower()), x.upper().max(y.upper()))
    };
    let knots = vec![0.0, 0.0, 0.0625, 0.125, 0.1875, 1.0, 1.0];
    let flat = nurbs(
        1,
        knots.clone(),
        &[
            (0.0, 0.0),
            (0.0625, 0.0),
            (0.125, 0.0),
            (0.1875, 0.0),
            (1.0, 0.0),
        ],
        None,
    );
    let bump = nurbs(
        1,
        knots,
        &[
            (0.0, 0.0),
            (0.0625, 0.0),
            (0.125, 1.0),
            (0.1875, 0.0),
            (1.0, 0.0),
        ],
        None,
    );
    // The pin bounds the correspondence t -> t, which is 1 here; the symmetric Hausdorff
    // distance is the hat's peak to the flat curve, also 1.
    let (lo, hi) = gap(&flat, &unit, &bump, &unit);
    assert!(lo <= 1.0 && (1.0..1.0 + 1e-9).contains(&hi), "{lo} {hi}");
    let mut budget = Budget::new(1_000_000);
    let to_origin = point_curve_gap(
        Point3::ORIGIN,
        &bump,
        &unit,
        Aim::Width(1e-12),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(to_origin.upper() <= 1e-12);
    // Y(t) = 4t(1-t)/(1+2t(1-t)), maximum 2/3 at 1/2, against the x axis from 0 to 1.
    let rational = nurbs(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)],
        Some(vec![1.0, 2.0, 1.0]),
    );
    let axis = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let (lo, hi) = gap(&rational, &unit, &axis, &unit);
    assert!(
        lo <= 2.0 / 3.0 && 2.0 / 3.0 <= hi && hi - lo <= 1e-9,
        "{lo} {hi}"
    );
    // A forward segment's middle half against the reversed segment's: no gap.
    let fwd = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let rev = line(Point3::new(1.0, 0.0, 0.0), Point3::ORIGIN);
    let half = Extent1d::new(0.25, 0.75).unwrap();
    assert!(gap(&fwd, &half, &rev, &half).1 <= 1e-12);
    // Two skew segments: the symmetric gap is the largest of the four end-to-segment
    // gaps (a point's distance is convex along a segment), the stitch's shortcut.
    let skew = line(Point3::new(0.0, 0.1, 0.2), Point3::new(1.0, 0.3, 0.0));
    let (lo, hi) = gap(&fwd, &unit, &skew, &unit);
    let mut ends: f64 = 0.0;
    for (from, c) in [(&fwd, &skew), (&skew, &fwd)] {
        for t in [0.0, 1.0] {
            let mut budget = Budget::new(1_000_000);
            let b = point_curve_gap(
                from.point(t),
                c,
                &unit,
                Aim::Width(1e-12),
                &mut budget,
                &Stop::new(),
            );
            ends = ends.max(b.unwrap().upper());
        }
    }
    assert!(lo <= ends + 1e-9 && ends <= hi + 1e-9, "{lo} {hi} {ends}");
}

#[test]
fn a_stopped_stitch_is_cancelled() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0, 1.0, 0.0));
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    stop.set();
    let doc = Document::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        stitch(&[&a, &b], Want::Sheets, &mut cx).unwrap_err(),
        StitchError::Cancelled
    );
}

/// The pin's #22996 (per-entity candidate split): two unit squares side by side and below
/// both a 2 x 1 sheet whose top edge has no vertex where the squares meet. The long edge is
/// cut at (1, 0) by the squares' shared corner and each half joined to a square's bottom; the
/// squares' shared side is joined too: 8 vertices, 10 edges, every inner edge on two faces.
#[test]
fn a_long_edge_under_two_sheets_is_cut_at_their_corner_and_joined_to_both() {
    let a = sheet(Vec3::new(0.0, 0.0, 0.0));
    let b = sheet(Vec3::new(1.0, 0.0, 0.0));
    let p = [
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(2.0, -1.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
    ];
    let edges = (0..4)
        .map(|i| (line(p[i], p[(i + 1) % 4]), [0.0, 1.0], [i, (i + 1) % 4]))
        .collect();
    let c = face_sheet(
        &p,
        edges,
        &[
            (0, Sense::Forward),
            (1, Sense::Forward),
            (2, Sense::Forward),
            (3, Sense::Forward),
        ],
    );
    let out = run(&[&a, &b, &c]).unwrap();
    let body = &out.done.body;
    assert!(out.report.left.is_empty(), "{:?}", out.report.left);
    assert_eq!((body.vertices().count(), body.edges().count()), (8, 10));
    assert_eq!(out.report.joined.len(), 3);
    let at = vertex_at(body, Point3::new(1.0, 0.0, 0.0));
    let through: Vec<_> = body.edges().filter(|e| e.ends().contains(&at)).collect();
    assert_eq!(through.len(), 3);
    assert!(through.iter().all(|e| e.fins().len() == 2));
}

/// An edge of [`faces_sheet`]: its curve, interval, ends and recorded accuracy (mm).
type EdgeSpec = (Curve, [f64; 2], [usize; 2], Option<f64>);

/// A planar sheet in `z = 0`: `points`, `edges` as (curve, interval, ends, accuracy), and
/// each face's loop as (edge, sense), all faces in one shell, their pcurves written exact.
fn faces_sheet(points: &[Point3], edges: Vec<EdgeSpec>, loops: &[&[(usize, Sense)]]) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = points
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let es: Vec<_> = edges
        .into_iter()
        .map(|(curve, [lo, hi], [a, b], acc)| {
            let interval = Extent1d::new(lo, hi).unwrap();
            let mut g = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [vs[a], vs[b]]);
            g.accuracy = acc.map(|mm| {
                Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                    basis: Basis::Measured,
                })
            });
            d.add_edge(g).unwrap()
        })
        .collect();
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    for lp in loops {
        let uses = lp
            .iter()
            .map(|&(e, sense)| EdgeUse::new(es[e], sense, UseGeom::Point(Point2::ORIGIN)))
            .collect();
        let f = d
            .add_face(FaceRecord::new(
                plane.clone(),
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        d.write_pcurves(f, &doc).unwrap();
    }
    finish(d)
}

/// The arc from `(x, 0)` to `(x, 1)` in `z = 0` bowing `s` towards `+x`: its curve and
/// interval.
fn bow(x: f64, s: f64) -> (Curve, [f64; 2]) {
    let r = (0.25 + s * s) / (2.0 * s);
    let centre = Point3::new(x + s - r, 0.5, 0.0);
    let frame = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    let a = scx_num::fmath::atan2(0.5, r - s);
    (Curve::Circle(circle), [-a, a])
}

/// The unit square `[0,1]² × {0}` and, when `bowed` is given as (sagitta, accuracy), the
/// lamina sliver between its right edge's line and an arc over it bowing out by the
/// sagitta, the arc's accuracy recorded: one sheet, the sliver sharing the square's two
/// right corners. The square is face 0, the sliver face 1.
fn square_with_sliver(bowed: Option<(f64, f64)>) -> Brep {
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let mut edges = vec![
        (line(pts[0], pts[1]), [0.0, 1.0], [0, 1], None),
        (line(pts[1], pts[2]), [0.0, 1.0], [1, 2], None),
        (line(pts[2], pts[3]), [0.0, 1.0], [2, 3], None),
        (line(pts[3], pts[0]), [0.0, 1.0], [3, 0], None),
    ];
    let square: &[(usize, Sense)] = &[
        (0, Sense::Forward),
        (1, Sense::Forward),
        (2, Sense::Forward),
        (3, Sense::Forward),
    ];
    let Some((s, acc)) = bowed else {
        return faces_sheet(&pts, edges, &[square]);
    };
    let (arc, over) = bow(1.0, s);
    edges.push((line(pts[1], pts[2]), [0.0, 1.0], [1, 2], None));
    edges.push((arc, over, [1, 2], Some(acc)));
    faces_sheet(
        &pts,
        edges,
        &[square, &[(5, Sense::Forward), (4, Sense::Reversed)]],
    )
}

/// The pin's `remove_laminar_slivers` (its public `stitch_faces` sets it): a sliver lying
/// along the line two squares meet on would give the other square's edge three partners
/// (its own square's edge, the sliver's chord and its arc), each within coincidence, and
/// leave it open. The sliver, its arc within its accuracy of the chord, is taken out of
/// sheet 0 first, named in the report and removed in the lineage, and the squares join.
#[test]
fn a_lamina_sliver_is_removed_before_the_stitch() {
    let a = square_with_sliver(Some((1e-4, 2e-4)));
    let b = sheet(Vec3::new(1.0, 0.0, 0.0));
    let sliver = a.faces().nth(1).unwrap().id();
    let out = run(&[&a, &b]).unwrap();
    assert_eq!(out.report.removed, vec![(Operand::from_raw(0), sliver)]);
    let body = &out.done.body;
    assert!(body.face(sliver).is_none());
    assert_eq!(body.faces().count(), 2);
    assert_eq!(body.edges().count(), 7);
    assert_eq!(body.vertices().count(), 6);
    assert_eq!(out.report.joined.len(), 1, "{:?}", out.report.left);
    assert!(out.report.left.is_empty(), "{:?}", out.report.left);
    assert!(out.done.changes.faces.removed.contains(&sliver));
    // The sliver's own edges are gone with it.
    assert_eq!(out.done.changes.edges.removed.len(), 2);
}

/// A bow wider than its arc's accuracy is a face: not proved a sliver, it is kept, and the
/// other square's edge, with the square's edge and the chord both on it, is left open.
#[test]
fn a_bow_beyond_its_accuracy_is_kept() {
    let a = square_with_sliver(Some((1e-3, 2e-4)));
    let b = sheet(Vec3::new(1.0, 0.0, 0.0));
    let kept = a.faces().nth(1).unwrap().id();
    let out = run(&[&a, &b]).unwrap();
    assert!(out.report.removed.is_empty());
    assert!(out.done.body.face(kept).is_some());
    assert!(
        out.report
            .left
            .iter()
            .any(|l| matches!(l, Left::Ambiguous { .. })),
        "{:?}",
        out.report.left
    );
}

/// The pin's degenerate test covers an edge by several others: a sliver of two lines meeting
/// at the middle `m` of the right side and the arc back over them. The arc is cut at `m`
/// (within its accuracy of the arc's inside) and each half lies on one line; the sliver,
/// a sheet of its own (operand 1), is taken out whole with its edges and vertices.
#[test]
fn a_sliver_covered_by_two_edges_is_cut_at_their_corner_and_removed() {
    let a = sheet(Vec3::new(-2.0, 0.0, 0.0));
    let pts = [
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 0.5, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    let (arc, over) = bow(1.0, 1e-4);
    let c = faces_sheet(
        &pts,
        vec![
            (line(pts[0], pts[1]), [0.0, 1.0], [0, 1], None),
            (line(pts[1], pts[2]), [0.0, 1.0], [1, 2], None),
            (arc, over, [0, 2], Some(2e-4)),
        ],
        &[&[
            (2, Sense::Forward),
            (1, Sense::Reversed),
            (0, Sense::Reversed),
        ]],
    );
    let sliver = c.faces().next().unwrap().id();
    let out = run(&[&a, &c]).unwrap();
    assert_eq!(out.report.removed, vec![(Operand::from_raw(1), sliver)]);
    let body = &out.done.body;
    assert_eq!(
        [
            body.faces().count(),
            body.edges().count(),
            body.vertices().count()
        ],
        [1, 4, 4]
    );
}

/// A face with area is no sliver: the square's edges are open, but none lies along another.
#[test]
fn faces_with_area_are_not_slivers() {
    let a = square_with_sliver(None);
    let out = run(&[&a]).unwrap();
    assert!(out.report.removed.is_empty());
    assert_eq!(out.done.body.faces().count(), 1);
}

/// #2386: facing sides of two edges each, 2^-13 apart at the middle and the top and half that at
/// the bottom. The upper edges are out of line by 2^-40, so they are farther apart than 2^-13 by
/// less than a distance can say. The lower edges join with both their ends; the top stays open.
/// Mirrored, the vertices come in the other order.
#[test]
fn an_edge_that_fits_the_gap_joins_whole_beside_one_that_does_not() {
    let (g, over) = (1.0 / 8192.0, 1.0 / 1_099_511_627_776.0);
    let chain = |p: [[f64; 2]; 5], reversed: bool| {
        let mut p = p.map(|[x, y]| Point3::new(x, if reversed { -y } else { y }, 0.0));
        if reversed {
            p.reverse();
        }
        let edges = (0..5)
            .map(|i| (line(p[i], p[(i + 1) % 5]), [0.0, 1.0], [i, (i + 1) % 5]))
            .collect();
        face_sheet(&p, edges, &[0, 1, 2, 3, 4].map(|i| (i, Sense::Forward)))
    };
    for reversed in [false, true] {
        let left = [
            [0.0, -1.0],
            [0.0, 0.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
        ];
        let right = [
            [1.0, -1.0],
            [1.0, 1.0],
            [g, 1.0 + over],
            [g, 0.0],
            [g / 2.0, -1.0],
        ];
        let (a, b) = (chain(left, reversed), chain(right, reversed));
        for sheets in [[&a, &b], [&b, &a]] {
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = stitch_within(&sheets, Length::from_mm(g), Want::Sheets, &mut cx).unwrap();
            let body = &out.done.body;
            assert_eq!(out.report.joined.len(), 1, "reversed {reversed}");
            assert_eq!(out.report.identified.len(), 2, "reversed {reversed}");
            assert_eq!((body.vertices().len(), body.edges().len()), (8, 9));
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_proved(), "reversed {reversed}: {found:?}");
        }
    }
}
