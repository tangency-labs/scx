// Written for solidcorex. Apache-2.0.
//! [`boolean_given`] (BO21): a true fact gives [`boolean`]'s body and changes to the bit in
//! less work; a false one is `Refused(FalseFact)`, never a different result (75 §8.2).
//!
//! The bodies are compared by their record encoding (`scx_record::encode`), so equality is
//! of every table and every coordinate's bits. Each case's result is also judged against
//! its closed-form volume, so the shared answer is the true one, not only the same one.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::NoItems;
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Fact, Incidences, boolean, boolean_given,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, RegionId, ShellRecord,
    VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, BlockFaces, CylinderFaces};

const A: Operand = Operand::from_raw(0);
const B: Operand = Operand::from_raw(1);

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> (Brep, BlockFaces) {
    let m = made::block(&at(o[0], o[1], o[2]), size.map(mm), &Document::default()).unwrap();
    (m.body, m.faces)
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> (Brep, CylinderFaces) {
    let m = made::cylinder(&at(o[0], o[1], o[2]), mm(r), mm(h), &Document::default()).unwrap();
    (m.body, m.faces)
}

/// The edges of `face`, each once.
fn edges(body: &Brep, face: FaceId) -> Vec<EdgeId> {
    let mut e: Vec<EdgeId> = body
        .face(face)
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .collect();
    e.sort_unstable();
    e.dedup();
    e
}

fn on(operand: Operand, edge: EdgeId, face: FaceId) -> Fact {
    Fact::EdgeOnFace {
        operand,
        edge,
        face,
    }
}

fn plain(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

fn given(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    facts: &Incidences,
) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean_given(a, b, op, facts, &mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `facts` are true for `a op b`: the same body (to the bit) and changes as without them,
/// in no more work, with the closed-form `truth` volume (plus at most the bound of what a
/// closed crevice recorded, PF2957). Returns the work without and with.
fn same(a: &Brep, b: &Brep, op: BooleanOp, facts: &Incidences, truth: f64) -> (u64, u64) {
    let want = plain(a, b, op).unwrap();
    let got = given(a, b, op, facts).unwrap();
    assert_eq!(
        scx_record::encode(&got.body).unwrap(),
        scx_record::encode(&want.body).unwrap(),
        "the body differs"
    );
    assert_eq!(got.changes, want.changes, "the changes differ");
    let v = volume(&got.body);
    let bound: f64 = got.body.removed().iter().map(|r| r.bound).sum();
    assert!(
        v >= truth - 1e-9 * truth && v <= truth + bound + 1e-9 * truth,
        "volume {v}, truth {truth}, bound {bound}"
    );
    let (w0, w1) = (want.report.work, got.report.work);
    assert!(w1 <= w0, "work {w1} with the facts, {w0} without");
    (w0, w1)
}

/// Without and with the facts: the same body (to the bit) and changes, or the same error.
fn alike(want: Result<Done<NoItems>, BooleanError>, got: Result<Done<NoItems>, BooleanError>) {
    match (want, got) {
        (Ok(w), Ok(g)) => {
            assert_eq!(
                scx_record::encode(&g.body).unwrap(),
                scx_record::encode(&w.body).unwrap(),
                "the body differs"
            );
            assert_eq!(g.changes, w.changes, "the changes differ");
        }
        (Err(w), Err(g)) => assert_eq!(w, g),
        (w, g) => panic!("without the facts {w:?}, with them {g:?}"),
    }
}

fn refused(r: &Result<Done<NoItems>, BooleanError>) -> Fact {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::FalseFact { fact })) => *fact,
        Err(e) => panic!("refused otherwise: {e}"),
        Ok(_) => panic!("a false fact was taken"),
    }
}

/// A 10 mm cube and a 10 x 6 x 4 block on its top, flush on three sides: the top and
/// bottom faces coincide, and four of the upper block's bottom edges lie on the cube's top
/// (one inside it, three on its rim) while all four of the cube's top edges lie on the
/// upper block's bottom plane.
fn stacked() -> (Brep, BlockFaces, Brep, BlockFaces) {
    let (a, fa) = block([0.0; 3], [10.0; 3]);
    let (b, fb) = block([0.0, 0.0, 10.0], [10.0, 6.0, 4.0]);
    (a, fa, b, fb)
}

#[test]
fn a_stated_face_pair_gives_the_same_union_in_less_work() {
    let (a, fa, b, fb) = stacked();
    let facts: Incidences = [Fact::FaceOnFace {
        a: fa.top,
        b: fb.bottom,
    }]
    .into_iter()
    .collect();
    let (w0, w1) = same(&a, &b, BooleanOp::Union, &facts, 1000.0 + 240.0);
    assert!(w1 < w0, "work {w1} with the face pair, {w0} without");
}

#[test]
fn stated_edges_give_the_same_union_subtraction_and_intersection() {
    let (a, fa, b, fb) = stacked();
    let facts: Incidences = edges(&b, fb.bottom)
        .into_iter()
        .map(|e| on(B, e, fa.top))
        .chain(edges(&a, fa.top).into_iter().map(|e| on(A, e, fb.bottom)))
        .collect();
    for (op, truth) in [(BooleanOp::Union, 1240.0), (BooleanOp::Subtract, 1000.0)] {
        let (w0, w1) = same(&a, &b, op, &facts, truth);
        assert!(w1 < w0, "{op:?}: work {w1} with the edges, {w0} without");
    }
    // Faces that only touch meet in no volume: both refuse it alike or both build the same
    // nothing.
    let op = BooleanOp::Intersect;
    alike(plain(&a, &b, op), given(&a, &b, op, &facts));
}

#[test]
fn a_boss_on_a_plate_gives_the_same_union() {
    // A rim circle on a plane: the bound proves it, and the cylinder's bottom disc lies in
    // the plate's top.
    let (a, fa) = block([0.0; 3], [20.0, 20.0, 5.0]);
    let (b, fb) = cylinder([10.0, 10.0, 5.0], 4.0, 6.0);
    let pi = core::f64::consts::PI;
    let truth = 2000.0 + pi * 16.0 * 6.0;
    let rim: Incidences = edges(&b, fb.bottom)
        .into_iter()
        .map(|e| on(B, e, fa.top))
        .collect();
    let (w0, w1) = same(&a, &b, BooleanOp::Union, &rim, truth);
    assert!(w1 < w0, "work {w1} with the rim, {w0} without");
    let disc: Incidences = [Fact::FaceOnFace {
        a: fa.top,
        b: fb.bottom,
    }]
    .into_iter()
    .collect();
    same(&a, &b, BooleanOp::Union, &disc, truth);
    // A hole through the plate: the rim on the bottom as well.
    let (t, ft) = cylinder([10.0, 10.0, 0.0], 4.0, 5.0);
    let through: Incidences = edges(&t, ft.bottom)
        .into_iter()
        .map(|e| on(B, e, fa.bottom))
        .chain(edges(&t, ft.top).into_iter().map(|e| on(B, e, fa.top)))
        .collect();
    same(
        &a,
        &t,
        BooleanOp::Subtract,
        &through,
        2000.0 - pi * 16.0 * 5.0,
    );
}

#[test]
fn coaxial_walls_give_the_same_answer() {
    // Two cylinders on one axis and radius: the walls coincide, each rim lies on the other's
    // wall. Built or not, the answer with the facts is the answer without.
    let (a, fa) = cylinder([0.0; 3], 5.0, 10.0);
    let (b, fb) = cylinder([0.0, 0.0, 4.0], 5.0, 10.0);
    let facts: Incidences = [Fact::FaceOnFace {
        a: fa.wall,
        b: fb.wall,
    }]
    .into_iter()
    .chain(edges(&b, fb.bottom).into_iter().map(|e| on(B, e, fa.wall)))
    .chain(edges(&a, fa.top).into_iter().map(|e| on(A, e, fb.wall)))
    .collect();
    let truth = core::f64::consts::PI * 25.0 * 14.0;
    match plain(&a, &b, BooleanOp::Union) {
        Ok(_) => {
            same(&a, &b, BooleanOp::Union, &facts, truth);
        }
        Err(e) => assert_eq!(given(&a, &b, BooleanOp::Union, &facts).unwrap_err(), e),
    }
}

#[test]
fn an_edge_on_a_tangent_wall_gives_the_same_answer() {
    // BO22: two level r=2 cylinders 4 apart touch along a whole ruling, which is the left
    // one's seam edge (the union closes the crevice beside it, PF2995). Stated on the right one's wall, the fact is judged where the line
    // meets that wall in a double root (tangent, not crossing); true, it gives the plain
    // union, true to the closed form. Moved off by 1e-3 the line misses the wall and the
    // same fact is refused.
    let (a, fa) = cylinder([0.0; 3], 2.0, 10.0);
    let (b, fb) = cylinder([4.0, 0.0, 0.0], 2.0, 10.0);
    let rims: Vec<EdgeId> = [fa.top, fa.bottom]
        .into_iter()
        .flat_map(|f| edges(&a, f))
        .collect();
    let seam = edges(&a, fa.wall)
        .into_iter()
        .find(|e| !rims.contains(e))
        .unwrap();
    let fact = on(A, seam, fb.wall);
    let facts: Incidences = [fact].into_iter().collect();
    let truth = 2.0 * core::f64::consts::PI * 4.0 * 10.0;
    same(&a, &b, BooleanOp::Union, &facts, truth);
    let (off, fo) = cylinder([4.001, 0.0, 0.0], 2.0, 10.0);
    let lie = on(A, seam, fo.wall);
    let facts: Incidences = [lie].into_iter().collect();
    assert_eq!(refused(&given(&a, &off, BooleanOp::Union, &facts)), lie);
}

#[test]
fn a_false_edge_fact_is_refused() {
    let (a, fa, b, fb) = stacked();
    // The upper block's top edges are 4 mm above the cube's top: their boxes are apart, so
    // stage 2 never pairs them and each is checked on its own.
    let top = edges(&b, fb.top)[0];
    let lie = on(B, top, fa.top);
    let facts: Incidences = [lie].into_iter().collect();
    assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    // A side edge of the upper block crosses the cube's top plane at one end: tested in
    // stage 2, where the roots find it leaving.
    let side = edges(&b, fb.sides[0])
        .into_iter()
        .find(|e| !edges(&b, fb.bottom).contains(e) && !edges(&b, fb.top).contains(e))
        .unwrap();
    let lie = on(B, side, fa.top);
    let facts: Incidences = [lie].into_iter().collect();
    assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    // True facts beside it do not hide it.
    let facts: Incidences = edges(&b, fb.bottom)
        .into_iter()
        .map(|e| on(B, e, fa.top))
        .chain([lie])
        .collect();
    assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
}

#[test]
fn a_false_face_fact_is_refused() {
    let (a, fa, b, fb) = stacked();
    for lie in [
        // Parallel planes 10 mm apart.
        Fact::FaceOnFace {
            a: fa.bottom,
            b: fb.bottom,
        },
        // Perpendicular planes that meet along a line.
        Fact::FaceOnFace {
            a: fa.sides[0],
            b: fb.bottom,
        },
    ] {
        let facts: Incidences = [lie].into_iter().collect();
        assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    }
}

#[test]
fn a_fact_naming_what_is_not_there_is_refused() {
    let (a, fa, b, fb) = stacked();
    let e = edges(&b, fb.bottom)[0];
    for lie in [
        on(Operand::from_raw(2), e, fa.top),
        on(B, EdgeId::from_raw(999), fa.top),
        on(B, e, FaceId::from_raw(999)),
        Fact::FaceOnFace {
            a: FaceId::from_raw(999),
            b: fb.bottom,
        },
    ] {
        let facts: Incidences = [lie].into_iter().collect();
        assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    }
}

#[test]
fn near_the_coincidence_a_fact_is_judged_as_the_test_judges_it() {
    // The upper block raised by a fraction of the coincidence distance: still on the cube's
    // top as the Boolean reads it, so the fact holds and the answer is the same; raised by
    // many, the fact is false.
    let zone = Document::default().resolution().zone().mm();
    let (a, fa) = block([0.0; 3], [10.0; 3]);
    for (lift, holds) in [(0.25, true), (0.9, true), (50.0, false)] {
        let (b, fb) = block([0.0, 0.0, 10.0 + lift * zone], [10.0, 6.0, 4.0]);
        let facts: Incidences = edges(&b, fb.bottom)
            .into_iter()
            .map(|e| on(B, e, fa.top))
            .collect();
        let r = given(&a, &b, BooleanOp::Union, &facts);
        if holds {
            alike(plain(&a, &b, BooleanOp::Union), r);
        } else {
            let fact = refused(&r);
            assert!(facts.facts().contains(&fact));
        }
    }
}

#[test]
fn no_facts_is_the_boolean() {
    let (a, _, b, _) = stacked();
    let want = plain(&a, &b, BooleanOp::Union).unwrap();
    let got = given(&a, &b, BooleanOp::Union, &Incidences::NONE).unwrap();
    assert_eq!(
        scx_record::encode(&got.body).unwrap(),
        scx_record::encode(&want.body).unwrap()
    );
    assert_eq!(got.report.work, want.report.work);
}

#[test]
fn incidences_are_sorted_and_each_once() {
    let (_, fa, b, fb) = stacked();
    let e = edges(&b, fb.bottom);
    let f: Incidences = [
        on(B, e[1], fa.top),
        on(B, e[0], fa.top),
        on(B, e[1], fa.top),
    ]
    .into_iter()
    .collect();
    assert_eq!(f.facts(), &[on(B, e[0], fa.top), on(B, e[1], fa.top)]);
}

fn tangent(operand: Operand, edge: EdgeId, own: FaceId, face: FaceId) -> Fact {
    Fact::TangentAlong {
        operand,
        edge,
        own,
        face,
        order: 1,
    }
}

/// A stated tangent contact whose edge does not lie on the face (a rail not on its support)
/// is refused as false by stage 2's test of the edge, never traced.
#[test]
fn a_tangent_fact_on_an_edge_off_the_face_is_refused() {
    let (a, fa, b, fb) = stacked();
    let side = edges(&b, fb.sides[0])
        .into_iter()
        .find(|e| !edges(&b, fb.bottom).contains(e) && !edges(&b, fb.top).contains(e))
        .unwrap();
    let top = edges(&b, fb.top)[0];
    for lie in [
        tangent(B, side, fb.sides[0], fa.top),
        tangent(B, top, fb.top, fa.top),
        // `own` not bounded by the edge.
        tangent(B, edges(&b, fb.bottom)[0], fb.top, fa.top),
    ] {
        let facts: Incidences = [lie].into_iter().collect();
        assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    }
}

/// A tangent contact between two planes has no proof in stage 4 (it asks a plane and a
/// NURBS net): refused as unsupported, typed, never traced in its place.
#[test]
fn a_tangent_fact_between_planes_is_unsupported() {
    let (a, fa, b, fb) = stacked();
    let e = edges(&b, fb.bottom)[0];
    let fact = tangent(B, e, fb.bottom, fa.top);
    let facts: Incidences = [fact].into_iter().collect();
    match given(&a, &b, BooleanOp::Union, &facts) {
        Err(BooleanError::Unsupported(scx_boolean::BooleanUnsupported::TangentFact {
            fact: f,
        })) => {
            assert_eq!(f, fact);
        }
        other => panic!("not refused as unsupported: {other:?}"),
    }
}

/// A stated crossing contact (SD7) is checked as a tangent one: an edge off the face, or
/// `own` not bounded by the edge, is refused as false by stage 2; two planes crossing along
/// the edge have no proof in stage 4 (it asks a plane and a NURBS net), refused as
/// unsupported. Neither is traced in its place.
#[test]
fn a_crossing_fact_off_the_face_is_refused_and_between_planes_is_unsupported() {
    let (a, fa, b, fb) = stacked();
    let crossing = |edge, own, face| Fact::CrossesAlong {
        operand: B,
        edge,
        own,
        face,
    };
    let top = edges(&b, fb.top)[0];
    for lie in [
        crossing(top, fb.top, fa.top),
        crossing(edges(&b, fb.bottom)[0], fb.top, fa.top),
    ] {
        let facts: Incidences = [lie].into_iter().collect();
        assert_eq!(refused(&given(&a, &b, BooleanOp::Union, &facts)), lie);
    }
    // b's bottom edge on a's top, b's side face square to it there.
    let e = edges(&b, fb.bottom)
        .into_iter()
        .find(|e| edges(&b, fb.sides[0]).contains(e))
        .unwrap();
    let fact = crossing(e, fb.sides[0], fa.top);
    let facts: Incidences = [fact].into_iter().collect();
    match given(&a, &b, BooleanOp::Union, &facts) {
        Err(BooleanError::Unsupported(scx_boolean::BooleanUnsupported::TangentFact {
            fact: f,
        })) => assert_eq!(f, fact),
        other => panic!("not refused as unsupported: {other:?}"),
    }
}

/// The lengths of `body`'s wire edges.
fn wires(body: &Brep) -> Vec<f64> {
    body.shells()
        .flat_map(|s| s.record().wires.clone())
        .map(|e| match body.edge(e).unwrap().shape() {
            EdgeShape::Curve { interval, .. } => interval.length(),
            EdgeShape::Collapsed => panic!("a wire with no curve"),
        })
        .collect()
}

/// A corner of 2 cut off a cube of 10 leaves 1000 - 8, and a wire far from both stays, with facts
/// stated or none.
#[test]
fn a_wire_beside_the_solid_stays_where_facts_are_stated() {
    let (cube, fa) = block([0.0; 3], [10.0; 3]);
    let (corner, fb) = block([8.0; 3], [2.0; 3]);
    let line = Line::new(Point3::new(50.0, 50.0, 50.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let doc = Document::default();
    let wire = made::wire(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), &doc).unwrap();
    let with_wire = scx_brep::compound(&[&cube, &wire], &doc).unwrap().0;
    let tops: Incidences = [Fact::FaceOnFace {
        a: fa.top,
        b: fb.top,
    }]
    .into_iter()
    .collect();
    let cut = |facts: &Incidences| given(&with_wire, &corner, BooleanOp::Subtract, facts);
    for made in [
        plain(&with_wire, &corner, BooleanOp::Subtract),
        cut(&Incidences::NONE),
        cut(&tops),
    ] {
        let body = made.unwrap().body;
        assert!((volume(&body) - 992.0).abs() < 1e-6, "{}", volume(&body));
        assert_eq!(wires(&body), [1.0]);
    }
}

/// `body` with a lone vertex at `at` in its region `region`.
fn with_point(body: &Brep, at: [f64; 3], region: RegionId) -> Brep {
    let mut d = body.edit();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(at[0], at[1], at[2])))
        .unwrap();
    let mut shell = ShellRecord::new(region);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// Where the lone vertices of `body` are, and whether each is in a hollow.
fn points(body: &Brep) -> Vec<(Point3, bool)> {
    let space = body.shells().filter(|s| !s.region().is_solid());
    space
        .flat_map(|s| {
            let hollow = !s.region().is_outside();
            s.lone_vertices().map(move |v| (v.point(), hollow))
        })
        .collect()
}

/// A cut that leaves a wall 5e-6 thick takes the wall and says so; a wire far off, which is written
/// back into the result, changes nothing of what is said.
#[test]
fn what_a_cut_says_is_said_with_a_wire_beside_the_solid_too() {
    let (cube, _) = block([0.0; 3], [10.0; 3]);
    let (tool, _) = block([2.0, -1.0, -1.0], [8.0 - 5e-6, 12.0, 12.0]);
    let line = Line::new(Point3::new(50.0, 50.0, 50.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let doc = Document::default();
    let wire = made::wire(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), &doc).unwrap();
    let with_wire = scx_brep::compound(&[&cube, &wire], &doc).unwrap().0;
    let kinds =
        |d: &Done<NoItems>| -> Vec<_> { d.report.warnings.iter().map(|w| w.kind).collect() };
    let want = kinds(&plain(&cube, &tool, BooleanOp::Subtract).unwrap());
    assert!(!want.is_empty());
    for made in [
        plain(&with_wire, &tool, BooleanOp::Subtract).unwrap(),
        given(&with_wire, &tool, BooleanOp::Subtract, &Incidences::NONE).unwrap(),
    ] {
        assert_eq!(kinds(&made), want);
        assert_eq!(wires(&made.body), [1.0]);
        assert!((volume(&made.body) - 200.0).abs() < 1e-6);
    }
}

/// A lone vertex beside the solid or in its hollow stays by both calls, with its hollow; one in the
/// space the tool takes goes.
#[test]
fn a_lone_vertex_is_kept_or_taken_alike_by_both_calls() {
    let (cube, _) = block([0.0; 3], [10.0; 3]);
    let (inner, _) = block([2.0; 3], [3.0; 3]);
    let hollow = plain(&cube, &inner, BooleanOp::Subtract).unwrap().body;
    let void = hollow
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside())
        .unwrap()
        .id();
    let (corner, _) = block([8.0; 3], [4.0; 3]);
    for (at, region, stays) in [
        ([50.0; 3], RegionId::OUTSIDE, true),
        ([3.0; 3], void, true),
        ([11.0; 3], RegionId::OUTSIDE, false),
    ] {
        let body = with_point(&hollow, at, region);
        let was = points(&body);
        assert_eq!(was.len(), 1);
        let id = body
            .shells()
            .flat_map(scx_brep::Shell::lone_vertices)
            .next()
            .unwrap()
            .id();
        let cut = plain(&body, &corner, BooleanOp::Subtract).unwrap();
        let stated = given(&body, &corner, BooleanOp::Subtract, &Incidences::NONE).unwrap();
        assert_eq!(cut.changes, stated.changes);
        for made in [cut, stated] {
            assert_eq!(points(&made.body), if stays { was.clone() } else { vec![] });
            assert!((volume(&made.body) - 965.0).abs() < 1e-6);
            let from = Origin::Operand(A, Entity::Vertex(id));
            let created = &made.changes.vertices.created;
            let told = created.iter().filter(|(_, o)| o.contains(from)).count();
            assert_eq!(told, usize::from(stays), "{at:?}: {created:?}");
        }
    }
}

/// Lone vertices that all go into the tool are paid for by both calls: the work said buys the answer
/// again, one unit less does not.
#[test]
fn lone_vertices_that_all_go_are_in_the_work() {
    let (cube, _) = block([0.0; 3], [10.0; 3]);
    let (corner, _) = block([8.0; 3], [4.0; 3]);
    let with = |n: u32| {
        let mut d = cube.edit();
        for i in 0..n {
            let at = Point3::new(11.0, 10.5 + 0.001 * f64::from(i), 11.0);
            let mut shell = ShellRecord::new(RegionId::OUTSIDE);
            let v = d.add_vertex(VertexRecord::new(at)).unwrap();
            shell.lone_vertices.push(v);
            d.add_shell(shell).unwrap();
        }
        d.finish(&Document::default()).unwrap().0
    };
    for stated in [false, true] {
        let cut = |body: &Brep, limit: Option<u64>| {
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
            let mut settings = Settings::new();
            if let Some(limit) = limit {
                settings = settings.with_budget(limit);
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let op = BooleanOp::Subtract;
            if stated {
                boolean_given(body, &corner, op, &Incidences::NONE, &mut cx)
            } else {
                boolean(body, &corner, op, &mut cx)
            }
        };
        let mut took = Vec::new();
        for n in [0, 16, 128] {
            let body = with(n);
            let work = cut(&body, None).unwrap().report.work;
            let made = cut(&body, Some(work)).unwrap();
            assert_eq!((made.report.work, points(&made.body)), (work, vec![]));
            let short = cut(&body, Some(work - 1));
            assert!(
                matches!(short, Err(BooleanError::Exhausted { limit }) if limit == work - 1),
                "{stated}, {n}: {short:?}"
            );
            took.push(work);
        }
        assert!(took[0] < took[1] && took[1] < took[2], "{took:?}");
    }
}
