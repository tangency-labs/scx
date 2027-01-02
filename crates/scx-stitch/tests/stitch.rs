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
    Located as _, Locus, LoopRecord, Operand, Origin, RegionId, ShellRecord, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{
    Left, NestingPending, Seam, SolidFault, StitchDefect, StitchError, StitchRefusal,
    StitchUnsupported, Stitched, Want, stitch, stitch_along, stitch_within,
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
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    face_sheet_on(Plane::new(frame.unwrap()), points, edges, lp)
}

/// [`face_sheet`] on the plane given.
fn face_sheet_on(
    plane: Plane,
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
    let plane = Surface::Plane(plane);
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

/// Two unit squares side by side but for `g` = 2^-8, some 390 zones, the upper one half a side
/// further along. The gap asked for decides alone: at twice `g` each square's corner cuts the
/// other's edge, and the halves that face each other are one edge, so of 4 + 4 edges and 2 more by
/// the cuts 9 are left. At half of `g` both squares stay whole. What was closed is told with its gap,
/// whichever square comes first.
#[test]
fn a_corner_across_a_wide_gap_cuts_the_edge_it_faces() {
    let g = 1.0 / 256.0;
    let (low, up) = (sheet(Vec3::ZERO), sheet(Vec3::new(0.5, 1.0 + g, 0.0)));
    for sheets in [[&low, &up], [&up, &low]] {
        for (within, closed) in [(2.0 * g, true), (g / 2.0, false)] {
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asked = Length::from_mm(within);
            let out = stitch_within(&sheets, asked, Want::Sheets, &mut cx).unwrap();
            let (body, report) = (&out.done.body, &out.report);
            let counts = [report.split.len(), report.joined.len(), body.edges().len()];
            assert_eq!(counts, if closed { [2, 1, 9] } else { [0, 0, 8] });
            assert_eq!((body.vertices().len(), report.left.len()), (8, 0));
            let (cut, met) = (&report.split, &report.joined);
            for gap in cut.iter().map(|c| c.gap).chain(met.iter().map(|j| j.gap)) {
                assert!((gap.mm() / g - 1.0).abs() < 1e-6, "{gap:?}");
            }
            for j in met {
                // over [0.5, 1], a face on each side
                let e = body.edge(j.edge).unwrap();
                let mut xs = e.ends().map(|v| body.vertex(v).unwrap().point().x);
                xs.sort_by(f64::total_cmp);
                assert_eq!((xs, e.fins().len()), ([0.5, 1.0], 2));
            }
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_proved(), "{within}: {found:?}");
        }
    }
}

/// The gap is `g` = 2^-8 and what is asked for `2 g`. A corner whose foot is within that of an end of
/// the edge it faces cuts nothing, for the piece left over would be shorter than the gap. One body's
/// pieces are sewn as the sheets are.
#[test]
fn a_cut_across_a_gap_leaves_no_piece_shorter_than_it() {
    let g = 1.0 / 256.0;
    let doc = Document::default();
    for (off, cuts) in [(1.9, 0), (3.0, 2), (128.0, 2)] {
        // the corners' feet are `off` gaps from the ends, the corners farther apart than asked
        let (low, up) = (
            sheet(Vec3::ZERO),
            sheet(Vec3::new(1.0 - off * g, 1.0 + g, 0.0)),
        );
        for sheets in [[&low, &up], [&up, &low]] {
            for sewn in [false, true] {
                let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let asked = Length::from_mm(2.0 * g);
                let (body, report) = if sewn {
                    let all = scx_stitch::gather(&sheets, &mut cx).unwrap().body;
                    let s = scx_stitch::sew_within(&all, asked, Want::Sheets, &mut cx).unwrap();
                    (s.done.body, s.report)
                } else {
                    let s = stitch_within(&sheets, asked, Want::Sheets, &mut cx).unwrap();
                    (s.done.body, s.report)
                };
                assert_eq!(report.split.len(), cuts, "{off} {sewn}");
                assert_eq!(report.joined.len(), cuts / 2, "{off} {sewn}");
                assert_eq!(body.edges().len(), 8 + cuts / 2, "{off} {sewn}");
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.is_proved(), "{off} {sewn}: {found:?}");
            }
        }
    }
}

/// A flat four-sided sheet.
fn quad(c: [Point3; 4]) -> Brep {
    let edges = (0..4).map(|i| {
        let (a, b) = (c[i], c[(i + 1) % 4]);
        let side = Curve::Line(Line::new(a, b - a).unwrap());
        (side, [0.0, 1.0], [i, (i + 1) % 4])
    });
    let normal = (c[1] - c[0]).cross(c[3] - c[0]);
    let plane = Plane::new(Frame::new(c[0], normal, c[1] - c[0]).unwrap());
    let lp: Vec<_> = (0..4).map(|i| (i, Sense::Forward)).collect();
    face_sheet_on(plane, &c, edges.collect(), &lp)
}

/// The sheets stitched within `asked` mm on `limit`, or gathered into one body and sewn within it.
fn within(
    sheets: &[&Brep],
    asked: f64,
    sewn: bool,
    limit: u64,
) -> Result<(Brep, scx_stitch::StitchReport), StitchError> {
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let (settings, doc) = (settings.with_budget(limit), Document::default());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asked = Length::from_mm(asked);
    if sewn {
        let all = scx_stitch::gather(sheets, &mut cx)?.body;
        let s = scx_stitch::sew_within(&all, asked, Want::Sheets, &mut cx)?;
        return Ok((s.done.body, s.report));
    }
    let s = stitch_within(sheets, asked, Want::Sheets, &mut cx)?;
    Ok((s.done.body, s.report))
}

/// Four squares round the origin whose corners there lie farther apart than what is asked for, each
/// within it of another: the squares put together have a side of next to no length, and are refused.
/// The caller never sees that body, so the error names a square by its place among those given, or
/// among the pieces of the one body given, and a face, edge or vertex of it that the caller finds
/// under that id in what it gave.
#[test]
fn a_result_that_fails_is_named_by_an_entity_the_caller_has() {
    let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let squares = [
        quad([at(-0.003, -0.004), at(10., 0.), at(10., 10.), at(0., 10.)]),
        quad([at(0.003, 0.001), at(0., 10.), at(-10., 10.), at(-10., 0.)]),
        quad([
            at(-0.001, 0.004),
            at(-10., 0.),
            at(-10., -10.),
            at(0., -10.),
        ]),
        quad([at(-0.003, 0.002), at(0., -10.), at(10., -10.), at(10., 0.)]),
    ];
    for sewn in [false, true] {
        let mut operands = std::collections::BTreeSet::new();
        for turn in 0..4 {
            let sheets: Vec<&Brep> = (0..4).map(|k| &squares[(k + turn) % 4]).collect();
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let all = scx_stitch::gather(&sheets, &mut cx).unwrap().body;
            let refused = within(&sheets, 0.005, sewn, u64::MAX).unwrap_err();
            let StitchError::Defect(StitchDefect::Joined { operand, at, cause }) = &refused else {
                panic!("turn {turn}, sewn {sewn}: {refused:?}")
            };
            assert!(matches!(**cause, StitchDefect::Finish(_)), "{cause:?}");
            // The look for the name is paid: on the least budget that gives it, and not on one less.
            let on = |limit: u64| within(&sheets, 0.005, sewn, limit).unwrap_err();
            let (mut short, mut enough) = (0, 1_u64 << 40);
            while enough - short > 1 {
                let mid = short + (enough - short) / 2;
                if on(mid) == refused {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            assert_eq!(on(enough), refused);
            let spent = on(short);
            assert!(matches!(spent, StitchError::Exhausted { .. }), "{spent:?}");
            assert!(refused.loci().contains(&Locus::Entity(*at)));
            let k = operand.index();
            operands.insert(k);

            // The square named: a sheet given, or a piece of the one body given, which is a face.
            let (body, square) = if sewn {
                (&all, all.faces().nth(k).unwrap())
            } else {
                (sheets[k], sheets[k].faces().next().unwrap())
            };
            // What is named is found there by its id, and is the square's, at the common corner.
            let sides = || square.uses().map(scx_brep::Use::edge);
            let points: Vec<Point3> = match *at {
                Entity::Face(f) => {
                    assert_eq!(body.face(f).unwrap().id(), square.id());
                    sides().map(|e| e.start().point()).collect()
                }
                Entity::Edge(e) => {
                    assert!(sides().any(|s| s.id() == e));
                    let e = body.edge(e).unwrap();
                    vec![e.start().point(), e.end().point()]
                }
                Entity::Vertex(v) => {
                    assert!(sides().any(|s| s.ends().contains(&v)));
                    vec![body.vertex(v).unwrap().point()]
                }
                _ => panic!("{at:?}"),
            };
            let near = |p: &Point3| p.distance(Point3::new(0., 0., 0.)) < 0.006;
            assert!(points.iter().any(near), "turn {turn}, sewn {sewn}: {at:?}");
        }
        assert!(operands.len() > 1, "sewn {sewn}: {operands:?}");
    }
}

/// Two squares stand below and above a third's plane, each before the outer half of one side of it,
/// `3 g` apart, and `2 g` is asked for. As near as each other, whatever their feet, neither is sewn
/// and the side is told with both their edges; nearer by a tenth of `g`, that one is sewn. So in
/// every order, by both calls, with the squares exchanged and with the whole turned.
#[test]
fn of_two_sheets_as_near_neither_is_sewn_and_of_two_the_nearer() {
    let g = 1.0 / 256.0;
    let turn = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(3.0, 0.0, -1.0),
    )
    .unwrap();
    let placed = |p: Point3, turned: bool| if turned { turn.to_world(p) } else { p };
    // the squares' heights and how far each is moved along the side, in `g`; the one sewn
    for (z, along, sewn_to) in [
        ([-1.5, 1.5], [0.0, 0.0], None),
        ([-1.5, 1.5], [0.0, 0.1], None),
        ([-1.5, 1.5], [0.1, 0.0], None),
        ([-1.4, 1.6], [0.0, 0.0], Some(0)),
        ([-1.6, 1.4], [0.0, 0.0], Some(1)),
        ([-1.4, 1.6], [0.1, 0.0], Some(0)),
        ([-1.6, 1.4], [0.1, 0.0], Some(1)),
    ] {
        for turned in [false, true] {
            let square = |x: f64, y: f64, z: f64| {
                let c = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
                quad(c.map(|[u, v]| placed(Point3::new(x + u, y + v, z), turned)))
            };
            let flat = square(0.0, 0.0, 0.0);
            let near = [0, 1].map(|i| square(0.5 + along[i] * g, 1.0, z[i] * g));
            let corner = |i: usize| placed(Point3::new(0.5 + along[i] * g, 1.0, z[i] * g), turned);
            let (m, p) = (&near[0], &near[1]);
            for sheets in [[&flat, m, p], [&flat, p, m], [m, p, &flat], [p, m, &flat]] {
                for sewn in [false, true] {
                    let case = format!("{z:?} {along:?} turned {turned} sewn {sewn}");
                    let (body, report) = within(&sheets, 2.0 * g, sewn, u64::MAX).unwrap();
                    let ends = |e: EdgeId, q: Point3| {
                        let mut at = body.edge(e).unwrap().ends().into_iter();
                        at.any(|v| body.vertex(v).unwrap().point().distance(q) < 1e-9)
                    };
                    let shared: Vec<EdgeId> = body
                        .edges()
                        .filter(|e| e.fins().len() == 2)
                        .map(scx_brep::Edge::id)
                        .collect();
                    if let Some(i) = sewn_to {
                        assert_eq!((report.split.len(), shared.len()), (2, 1), "{case}");
                        assert!(ends(shared[0], corner(i)), "{case}");
                        assert!(report.left.is_empty(), "{case}: {:?}", report.left);
                        continue;
                    }
                    assert_eq!((report.split.len(), shared.len()), (0, 0), "{case}");
                    let [Left::Ambiguous { edge, partners }] = &report.left[..] else {
                        panic!("{case}: {:?}", report.left)
                    };
                    let far = placed(Point3::new(0.0, 1.0, 0.0), turned);
                    assert!(ends(*edge, far) && partners.len() == 2, "{case}");
                    for i in [0, 1] {
                        let told = partners.iter().filter(|&&e| ends(e, corner(i))).count();
                        assert_eq!(told, 1, "{case}");
                    }
                }
            }
        }
    }
}

/// Budgets from a few units to millions, each a third more than the last.
fn limits() -> impl Iterator<Item = u64> {
    std::iter::successors(Some(3_u64), |n| Some(n + n.div_ceil(3))).take_while(|&n| n < 8_000_000)
}

/// Two sheets meet along arcs all but the gap asked for apart, which takes work to decide, and a
/// third's corner is as near the first arc's middle: cut there, the first two could not be joined
/// whole. On enough work they are joined and the corner cuts nothing. On less the stitch runs out,
/// or tells what it left open; it never cuts, with a row of other cuts taking shares or without.
#[test]
fn an_open_whole_partner_is_no_leave_to_cut() {
    let g = 1.0 / 256.0;
    let (half, over) = discs(0.9 * g);
    // from the arc's top to its end at -1, both `g / 2` below
    let (top, end) = (
        Point3::new(0.0, 1.0, -g / 2.0),
        Point3::new(-1.0, 0.0, -g / 2.0),
    );
    let down = Vec3::new(0.0, 0.0, -1.0);
    let hung = quad([top, end, end + down, top + down]);
    let row: Vec<Brep> = (0..8)
        .flat_map(|i| {
            let at = Vec3::new(5.0 + 3.0 * f64::from(i), 0.0, 0.0);
            [sheet(at), sheet(at + Vec3::new(0.5, 1.0 + g / 2.0, 0.0))]
        })
        .collect();
    for others in [0, row.len()] {
        let (mut open, mut decided) = (0, 0);
        let sheets: Vec<&Brep> = [&half, &over, &hung]
            .into_iter()
            .chain(&row[..others])
            .collect();
        for limit in limits() {
            match within(&sheets, g, false, limit) {
                Ok((_, report)) => {
                    let arcs = report.split.iter().filter(|s| s.from.0.raw() < 3).count();
                    assert_eq!(arcs, 0, "{others} {limit}");
                    if report.undecided() > 0 {
                        open += 1;
                    } else {
                        assert_eq!(report.joined.len(), 1 + others / 2, "{others} {limit}");
                        decided += 1;
                    }
                }
                Err(StitchError::Exhausted { .. }) => {}
                Err(e) => panic!("{e:?}"),
            }
        }
        assert!(open > 0 && decided > 0, "{others}: {open} {decided}");
    }
}

/// An edge on a trimmed rational cubic with uneven weights, and a sheet beyond it on the same curve
/// `g` further, from a corner inside the edge to its end: `2 g` asked for, the corner cuts the edge
/// and the rest is joined. A corner within `2 g` of the edge's start cuts nothing. On less work the
/// stitch runs out or tells what is open, and never refuses the foot.
#[test]
fn a_corner_across_a_gap_cuts_a_trimmed_rational_spline() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let g = 1.0 / 256.0;
    let spline = |up: f64| {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
        let points = [[0.0, 0.0], [1.0, 1.0], [2.0, 1.5], [3.0, 0.8], [4.0, 1.0]];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(3, knots).unwrap(),
                points.map(|[x, y]| [x, y + up, 0.0]).to_vec(),
                Some(vec![1.0, 3.0, 0.5, 2.0, 1.0]),
            )
            .unwrap(),
        ))
    };
    let (low, high) = (spline(0.0), spline(g));
    let [t0, t1] = [0.1, 0.9];
    // closed by lines at the height `y`
    let along = |c: &Curve, t: f64, y: f64| {
        let (p, q) = (c.point(t), c.point(t1));
        let (a, b) = (Point3::new(q.x, y, 0.0), Point3::new(p.x, y, 0.0));
        let edges = vec![
            (c.clone(), [t, t1], [0, 1]),
            (line(q, a), [0.0, 1.0], [1, 2]),
            (line(a, b), [0.0, 1.0], [2, 3]),
            (line(b, p), [0.0, 1.0], [3, 0]),
        ];
        let lp: Vec<_> = (0..4).map(|i| (i, Sense::Forward)).collect();
        face_sheet(&[p, q, a, b], edges, &lp)
    };
    let under = along(&low, t0, -1.0);
    // where the corner's foot is some 1.9 g along from the start, the corner itself over 2 g off
    let speed = (low.point(t0 + 1e-6) - low.point(t0)) * 1e6;
    let foot = 1.9 * g - g * speed.y / speed.length();
    for (t, cuts) in [(0.5, 1), (t0 + foot / speed.length(), 0)] {
        let beyond = along(&high, t, 3.0);
        for sheets in [[&under, &beyond], [&beyond, &under]] {
            for sewn in [false, true] {
                let (body, report) = within(&sheets, 2.0 * g, sewn, u64::MAX).unwrap();
                let got = (report.split.len(), report.joined.len(), body.edges().len());
                assert_eq!(got, (cuts, cuts, 8), "{t} {sewn}");
                for s in &report.split {
                    let p = body.vertex(s.vertex).unwrap().point();
                    assert!(p.distance(high.point(t)) < 1e-9, "{p:?}");
                }
            }
            let (mut short, mut whole) = (0, 0);
            for limit in limits() {
                match within(&sheets, 2.0 * g, false, limit) {
                    Ok((_, r)) if r.undecided() == 0 => {
                        assert_eq!(r.split.len(), cuts, "{limit}");
                        whole += 1;
                    }
                    Ok(_) | Err(StitchError::Exhausted { .. }) => short += 1,
                    Err(e) => panic!("{e:?}"),
                }
            }
            assert!(short > 0 && whole > 0, "{short} {whole}");
        }
    }
}

/// Within `2 g` a cut is made only for a piece to join. Two unit cubes of six sheets each stand
/// `g` apart, one moved along by a quarter, so that the edges of each lie beside the other's: all are
/// joined within their own cube, and none is cut. Nor is a side where one corner of a square turned
/// by 45 degrees stands before it.
#[test]
fn a_gap_wide_enough_ties_no_bodies_together() {
    let g = 1.0 / 256.0;
    let cube = |o: Vec3| {
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];
        let side = |i: usize, far: f64| {
            let (u, v) = (axes[(i + 1) % 3], axes[(i + 2) % 3]);
            let c = Point3::ORIGIN + o + axes[i] * far;
            quad([c, c + u, c + u + v, c + v])
        };
        (0..3)
            .flat_map(|i| [side(i, 0.0), side(i, 1.0)])
            .collect::<Vec<_>>()
    };
    let (a, b) = (cube(Vec3::ZERO), cube(Vec3::new(1.0 + g, 0.25, 0.0)));
    let tip = Point3::new(0.5, 1.0 + g, 0.0);
    let (l, r) = (Vec3::new(-0.5, 0.5, 0.0), Vec3::new(0.5, 0.5, 0.0));
    let (flat, turned) = (
        sheet(Vec3::ZERO),
        quad([tip, tip + r, tip + l + r, tip + l]),
    );
    let boxes: Vec<&Brep> = a.iter().chain(&b).collect();
    for (mut sheets, want, joined, solids) in [
        (boxes, Want::Solid, 24, 2),
        (vec![&flat, &turned], Want::Sheets, 0, 0),
    ] {
        for _ in 0..2 {
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asked = Length::from_mm(2.0 * g);
            let out = stitch_within(&sheets, asked, want, &mut cx).unwrap();
            assert_eq!(
                (out.report.split.len(), out.report.joined.len()),
                (0, joined)
            );
            let body = &out.done.body;
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), solids);
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_proved(), "{found:?}");
            sheets.reverse();
        }
    }
}

/// Within `2 g` a corner is near both long sides of a spike, `5 g` from its tip: it cuts the nearer
/// one alone, for a cut in each would pinch the spike there. And of two corners `1.3 g` and `1.6 g`
/// from one edge, too far from each other to be one, whose feet are `g / 10` apart, the nearer cuts it, for the piece
/// between them would be shorter than the gap.
#[test]
fn a_corner_across_a_gap_cuts_one_edge_of_a_sheet_and_not_beside_another_cut() {
    let g = 1.0 / 256.0;
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.1]].map(|[x, y]| Point3::new(x, y, 0.0));
    let side = |i: usize| {
        let (a, b) = (corners[i], corners[(i + 1) % 3]);
        let line = Curve::Line(Line::new(a, b - a).unwrap());
        (line, [0.0, 1.0], [i, (i + 1) % 3])
    };
    let lp: Vec<_> = (0..3).map(|i| (i, Sense::Forward)).collect();
    let spike = face_sheet(&corners, (0..3).map(side).collect(), &lp);
    let below = sheet(Vec3::new(5.0 * g - 1.0, -1.0 - g / 2.0, 0.0));
    let flat = sheet(Vec3::ZERO);
    let ahead = sheet(Vec3::new(0.5, 1.0 + 1.3 * g, 0.0));
    let above = sheet(Vec3::new(0.5 + 0.1 * g, 1.0, 1.6 * g));
    for (mut sheets, want) in [
        (vec![&spike, &below], [2, 1, 8]),
        (vec![&flat, &ahead, &above], [2, 1, 13]),
    ] {
        for _ in 0..2 {
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asked = Length::from_mm(2.0 * g);
            let out = stitch_within(&sheets, asked, Want::Sheets, &mut cx).unwrap();
            let (split, joined) = (out.report.split.len(), out.report.joined.len());
            assert_eq!([split, joined, out.done.body.edges().len()], want);
            sheets.reverse();
        }
    }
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

/// The sides of the box from `low`, `size` wide: the first `n` of them, each a sheet.
fn sides(low: [f64; 3], size: f64, n: usize) -> Vec<Brep> {
    let corner = |k: usize| {
        let at = |i: usize| low[i] + if k >> i & 1 == 1 { size } else { 0.0 };
        Point3::new(at(0), at(1), at(2))
    };
    let of = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    of[..n].iter().map(|c| quad(c.map(corner))).collect()
}

/// Of pieces read as one body, each set that closes is a solid, whatever is beside it: where
/// [`Want::Closed`] makes one only if every sheet closes and [`Want::Sheets`] none.
#[test]
fn each_set_of_sheets_that_closes_is_a_solid() {
    let cube = || sides([0.0; 3], 1.0, 6);
    let apart = |n| sides([3.0, 0.0, 0.0], 1.0, n);
    let inner = || sides([0.25; 3], 0.5, 6);
    // The sheets, the solids wanted, the volume they hold and the edges left open.
    let cases = [
        (vec![cube()], 1, 1.0, 0),
        (vec![cube(), apart(1)], 1, 1.0, 4),
        (vec![cube(), apart(5)], 1, 1.0, 4),
        (vec![cube(), apart(6)], 2, 2.0, 0),
        (
            vec![cube(), apart(6), sides([6.0, 0.0, 0.0], 1.0, 3)],
            2,
            2.0,
            8,
        ),
        (vec![cube(), inner()], 1, 0.875, 0),
        (vec![cube(), inner(), apart(2)], 1, 0.875, 8),
        // Within a set that stays open.
        (vec![sides([0.0; 3], 1.0, 5), inner()], 1, 0.125, 4),
        (vec![inner(), sides([0.0; 3], 1.0, 2)], 1, 0.125, 8),
        (vec![sides([0.0; 3], 1.0, 5)], 0, 0.0, 4),
        (vec![apart(1)], 0, 0.0, 4),
    ];
    for (k, (sets, solids, holds, open)) in cases.into_iter().enumerate() {
        let sheets: Vec<Brep> = sets.into_iter().flatten().collect();
        let n = sheets.len();
        for turn in 0..n {
            let refs: Vec<&Brep> = (0..n).map(|i| &sheets[(i + turn) % n]).collect();
            let made = |want: Want| {
                let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
                let doc = Document::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let b = stitch(&refs, want, &mut cx).unwrap().done.body;
                let (rel, mut all) = (RelAccuracy::new(1e-9).unwrap(), Budget::unlimited());
                let v = volume(&b, rel, &mut Scratch::new(), &mut all, &stop).unwrap();
                let solid = b.regions().filter(|r| r.is_solid()).count();
                (
                    solid,
                    v.value,
                    scx_stitch::open_edges(&b).len(),
                    b.faces().len(),
                )
            };
            let what = format!("case {k}, turn {turn}");
            let (got, v, left, faces) = made(Want::EachClosed);
            assert_eq!((got, left, faces), (solids, open, n), "{what}");
            assert!((v - holds).abs() < 1e-9, "{what}: {v}");
            let all = if open == 0 { solids } else { 0 };
            assert_eq!(made(Want::Closed).0, all, "{what}");
            assert_eq!(made(Want::Sheets).0, 0, "{what}");
        }
    }
}

/// A sheet that stays open within a set that closes would lie in the material: refused, where
/// [`Want::Closed`] leaves both the sheets they are.
#[test]
fn a_sheet_within_a_set_that_closes_is_refused_as_a_solid() {
    let mut sheets = sides([0.0; 3], 1.0, 6);
    sheets.extend(sides([0.25; 3], 0.5, 1));
    let refs: Vec<&Brep> = sheets.iter().collect();
    let made = |want: Want| {
        let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
        let doc = Document::default();
        stitch(
            &refs,
            want,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        )
    };
    let why = made(Want::EachClosed).unwrap_err();
    assert!(
        matches!(
            why,
            StitchError::Unsupported(StitchUnsupported::Nesting { .. })
        ),
        "{why:?}"
    );
    let b = made(Want::Closed).unwrap().done.body;
    assert!(!b.regions().any(scx_brep::Region::is_solid));
}

/// Of two sets that close, one on the wall of the other from within, neither is made a solid, with
/// an open sheet beside them or not. Standing on it from outside they are two solids.
#[test]
fn a_set_on_the_wall_of_another_from_within_is_refused() {
    for beside in [0, 1] {
        for within in [true, false] {
            let mut sheets = sides([0.0; 3], 1.0, 6);
            let low = [0.25, 0.25, if within { 0.5 } else { 1.0 }];
            sheets.extend(sides(low, 0.5, 6));
            sheets.extend(sides([3.0, 0.0, 0.0], 1.0, beside));
            let refs: Vec<&Brep> = sheets.iter().collect();
            let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
            let doc = Document::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = stitch(&refs, Want::EachClosed, &mut cx);
            if within {
                let why = made.unwrap_err();
                assert!(
                    matches!(
                        why,
                        StitchError::Unsupported(StitchUnsupported::Nesting {
                            why: NestingPending::Touching,
                            ..
                        })
                    ),
                    "{beside}: {why:?}"
                );
            } else {
                let b = made.unwrap().done.body;
                assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 2, "{beside}");
            }
        }
    }
}
