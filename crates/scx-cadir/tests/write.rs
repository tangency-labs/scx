// Written for solidcorex. Apache-2.0.
//! The writer (86 CD3) against closed forms and round trips: a body written to the model and
//! read back (read, write, read) keeps its topology counts and its volume (a box's 24, a
//! cylinder's pi r^2 h, a sphere's 4/3 pi r^3, a cone frustum's closed form); a body with a
//! cavity is two shells; a screw's procedural walls are written as nets whose certified bound is
//! recorded and is within the document's resolution; every model written reads with no face
//! refused, and comes back unchanged through its JSON form (PF4968).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_cadir::{
    BodyKind, Gaps, Loaded, Model, Read, SurfaceCarrier, WriteError, Written, read, write,
};
use scx_make::{LawPoint, Screw};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
        mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
            .unwrap()
            .volume
    })
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The model of `w` (its provenance is read by the tests that ask for it).
fn model(w: &Written) -> Model {
    w.clone().into_parts().0
}

fn written(b: &Brep) -> Written {
    run(|cx| write(b, cx)).unwrap()
}

fn read_model(m: &Model) -> Read {
    run(|cx| read(m, Gaps::AsWritten, cx)).unwrap()
}

/// Every region of every body of `r`, with no face refused.
fn loaded(r: &Read) -> Vec<&Loaded> {
    r.bodies
        .iter()
        .flat_map(|b| &b.outcome.as_ref().unwrap().regions)
        .map(|g| {
            assert!(g.refused.is_empty(), "{:?}", g.refused);
            g.outcome.as_ref().unwrap()
        })
        .collect()
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().count(), b.edges().count(), b.faces().len())
}

/// `m` through its JSON form (PF4968) comes back the same model, and writes the same text again
/// (so every number keeps its bits, `-0.0` included).
fn json_round_trip(m: &Model) {
    let text = scx_cadir_model::json::write(m).unwrap();
    let back = scx_cadir_model::json::read(&text).unwrap();
    assert_eq!(&back, m);
    assert_eq!(scx_cadir_model::json::write(&back).unwrap(), text);
}

/// Writes `b`, reads it, writes that, reads again: the counts and volume agree each time. The
/// model written also goes through its JSON form unchanged.
fn round_trip(b: &Brep, want_volume: f64, rel: f64) -> Written {
    let w1 = written(b);
    json_round_trip(&model(&w1));
    let r1 = read_model(&model(&w1));
    let l1 = loaded(&r1);
    assert_eq!(l1.len(), 1);
    assert_eq!(counts(&l1[0].body), counts(b));
    let v1 = volume(&l1[0].body);
    assert!(
        (v1 - want_volume).abs() <= rel * want_volume,
        "{v1} vs {want_volume}"
    );
    let w2 = written(&l1[0].body);
    let r2 = read_model(&model(&w2));
    let l2 = loaded(&r2);
    assert_eq!(counts(&l2[0].body), counts(b));
    let v2 = volume(&l2[0].body);
    assert!((v2 - v1).abs() <= 1e-9 * v1, "{v2} vs {v1}");
    w1
}

#[test]
fn a_box_is_a_solid_body_of_its_closed_form_volume() {
    let b = scx_make::block(
        &at([1.0, 2.0, 3.0]),
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let w = round_trip(&b, 24.0, 1e-9);
    assert_eq!(model(&w).bodies.len(), 1);
    assert_eq!(model(&w).bodies[0].kind, BodyKind::Solid);
    assert_eq!(
        (
            model(&w).vertices.len(),
            model(&w).edges.len(),
            model(&w).faces.len()
        ),
        (8, 12, 6)
    );
    assert!(w.approximations.is_empty());
}

#[test]
fn a_cylinder_a_sphere_and_a_cone_are_written_as_their_kinds() {
    let doc = Document::default();
    let cyl = scx_make::cylinder(&plain(), mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let w = round_trip(&cyl, PI * 4.0 * 5.0, 1e-9);
    assert!(
        model(&w)
            .surfaces
            .iter()
            .any(|s| matches!(s.carrier, SurfaceCarrier::Cylinder { .. }))
    );

    let sph = scx_make::sphere(&plain(), mm(3.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let w = round_trip(&sph, 4.0 / 3.0 * PI * 27.0, 1e-9);
    assert!(
        model(&w)
            .surfaces
            .iter()
            .any(|s| matches!(s.carrier, SurfaceCarrier::Sphere { .. }))
    );

    let cone = scx_make::cone(
        &plain(),
        [mm(3.0), mm(1.0)],
        mm(4.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let frustum = PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0);
    let w = round_trip(&cone, frustum, 1e-9);
    assert!(
        model(&w)
            .surfaces
            .iter()
            .any(|s| matches!(s.carrier, SurfaceCarrier::Cone { .. }))
    );
}

#[test]
fn a_cavity_is_a_second_shell_of_the_one_region() {
    let doc = Document::default();
    let outer = scx_make::block(&at([0.0; 3]), [mm(6.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let inner = scx_make::block(&at([2.0; 3]), [mm(2.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = run(|cx| boolean(&outer, &inner, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let w = written(&b);
    assert_eq!(model(&w).regions.len(), 1);
    assert_eq!(model(&w).regions[0].shells.len(), 2);
    let r = read_model(&model(&w));
    let l = loaded(&r);
    assert!((volume(&l[0].body) - (216.0 - 8.0)).abs() < 1e-8);
}

fn segs(p: &[[f64; 2]]) -> Vec<Segment> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

#[test]
fn a_screws_procedural_walls_are_nets_with_a_certified_bound() {
    let doc = Document::default();
    let region = Region::new(
        segs(&[[5.0, 0.0], [6.0, 0.0], [6.0, 1.0], [5.0, 1.0]]),
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let m = Screw {
        pitch: 2.0,
        turns: 2.0,
        law: vec![LawPoint {
            turn: 0.0,
            offset: 0.0,
        }],
    };
    let b = scx_make::screw(
        &region,
        &plain(),
        scx_make::ScrewAxis::of(&plain()),
        &m,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let w = written(&b);
    assert!(!w.approximations.is_empty());
    assert!(w.largest_bound().is_finite());
    assert!(w.largest_bound() <= doc.resolution().zone().mm());
    // Every net is a NURBS carrier, and each face on one carries at least the bound.
    let r = read_model(&model(&w));
    let l = loaded(&r);
    assert_eq!(l[0].body.faces().len(), b.faces().len());
    let (v0, v1) = (volume(&b), volume(&l[0].body));
    assert!((v0 - v1).abs() <= 1e-6 * v0, "{v0} vs {v1}");
}

/// PF1646: each face, edge and vertex written has one key, naming the model entity of the id
/// it was written with; reading the model back maps each key to one entity of the read body,
/// so a body entity follows its key through the round trip (the vertices land where they were).
#[test]
fn every_entity_follows_its_key_through_a_round_trip() {
    let b = scx_make::block(
        &at([1.0, 2.0, 3.0]),
        [mm(2.0), mm(3.0), mm(4.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let w = written(&b);
    let wk = w.key_map();
    let ids = (w.faces.iter().map(|(f, i)| (Entity::from(*f), i)))
        .chain(w.edges.iter().map(|(e, i)| (Entity::from(*e), i)))
        .chain(w.vertices.iter().map(|(v, i)| (Entity::from(*v), i)));
    for (at, id) in ids {
        let &[k] = wk.key_of(at) else {
            panic!("{at:?}: {:?}", wk.key_of(at))
        };
        assert_eq!(model(&w).id_of(k), Some(id.as_str()));
        assert_eq!(wk.id_of(k), [at]);
    }
    assert_eq!(wk.pairs().count(), 6 + 12 + 8);
    let r = read_model(&model(&w));
    let l = loaded(&r);
    let lk = l[0].key_map();
    let mut seen = Vec::new();
    for (at, k) in wk.pairs() {
        let &[got] = lk.id_of(k) else {
            panic!("{k}: {:?}", lk.id_of(k))
        };
        assert_eq!(lk.key_of(got), [k]);
        if let (Entity::Vertex(a), Entity::Vertex(z)) = (at, got) {
            assert_eq!(
                b.vertex(a).unwrap().point(),
                l[0].body.vertex(z).unwrap().point()
            );
        }
        seen.push(got);
    }
    seen.sort_unstable();
    seen.dedup();
    assert_eq!(seen.len(), 6 + 12 + 8);
    assert!(
        wk.key_of(Entity::from(FaceId::from_raw(u32::MAX)))
            .is_empty()
    );
}

/// PF7473: a closed surface's faces lie between two regions without material, which the model
/// has no form for; the write once gave a model without them. It is refused by the first face.
#[test]
fn a_closed_surface_is_refused_not_left_out() {
    let doc = Document::default();
    let solid = scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let material = solid.regions().find(|r| r.is_solid()).unwrap().id();
    let mut draft = solid.edit();
    draft.region_mut(material).unwrap().solid = false;
    let body = draft.finish(&doc).unwrap().0;
    let first = body.faces().next().unwrap().id();
    let refused = run(|cx| write(&body, cx)).unwrap_err();
    assert_eq!(
        refused,
        WriteError::FaceLeftOut {
            at: Entity::Face(first)
        }
    );
}

/// #652: how far a crossing runs beside a vertex is no tolerance of the vertex: a file states none
/// there, and the vertex reads back with none.
#[test]
fn a_crossings_run_is_no_tolerance_of_its_vertex() {
    let doc = Document::default();
    let made = scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc));
    let base = made.unwrap().body;
    let mut d = base.into_draft();
    let (v, at) = d.vertices().map(|v| (v.id(), v.point())).next().unwrap();
    let wall = |r| {
        let c = scx_surface::Cylinder::new(plain(), mm(r), scx_num::frame::Sense::Forward);
        c.unwrap()
    };
    let noted = scx_brep::CrossingRun::new(at, [wall(15.0), wall(5.0)], mm(1.5e-4)).unwrap();
    d.vertex_mut(v).unwrap().note_crossing_run(noted);
    let b = d.finish(&doc).unwrap().0;
    assert_eq!(b.vertex(v).unwrap().crossing_runs(), [noted]);
    let m = model(&written(&b));
    assert!(!m.vertices.is_empty());
    assert!(m.vertices.iter().all(|v| v.tolerance.is_none()));
    let back = read_model(&m);
    for l in loaded(&back) {
        assert!(l.body.vertices().all(|v| v.accuracy().is_none()));
    }
}

/// A model that states a coarse accuracy says nothing of the kind of its surfaces (#4145): a pin
/// that narrows by less than that, its faces written as splines, reads back a cone.
///
/// The cut tip is what stays limited here: a face's edges are not read before its surface, so a
/// rim smaller than the accuracy round a spline's end is taken for a point (`Recognize::rims`).
/// It keeps its flat where the model states an accuracy finer than the rim.
#[test]
fn a_coarse_model_keeps_a_shallow_cone() {
    let frustum = |foot: f64, top: f64, high: f64| {
        let doc = Document::default();
        let outline = segs(&[[0.0, 0.0], [foot, 0.0], [top, high], [0.0, high]]);
        let outline = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let yz = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let cx = &mut PlainCx::new();
        let made = scx_make::revolve(&outline, &yz, scx_make::Turn::Full, &mut cx.cx(&doc));
        let twin = scx_bodyq::nurbs_twin(&made.unwrap().body, &[]).unwrap();
        let hand = PI * high / 3.0 * (foot * foot + foot * top + top * top);
        (model(&written(&twin.body)), hand)
    };
    let holds = |m: &Model, hand: f64, stated: f64| {
        let mut m = m.clone();
        m.tolerance = Some(stated);
        let r = read_model(&m);
        let v = volume(&loaded(&r)[0].body);
        assert!((v - hand).abs() < 1e-6, "stated {stated}: {v} not {hand}");
    };
    let (pin, hand) = frustum(4.5, 4.506, 18.0);
    for stated in [1e-5, 1e-3, 0.01, 0.1] {
        holds(&pin, hand, stated);
    }
    let (tip, hand) = frustum(5.0, 0.004, 10.0);
    for stated in [1e-5, 1e-4, 1e-3] {
        holds(&tip, hand, stated);
    }
}
