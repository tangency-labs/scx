// Written for solidcorex. Apache-2.0.
//! An asked setback past its edge's room is refused, naming the largest that fits (the
//! pin's `overlap_largest`, `overlap_refusal` and `overlap_or_past_rails`, #13649): the
//! edge's length less the far end's claim and a thousand edge tolerances. The far end claims
//! the setback asked there, or, unasked, where the far corner's rails cut the round: that
//! corner's least setback, here a radius where the rounds meet square.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, FillError, HoleError, InsertError, SetBack, SetbackError,
    Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const R: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block(size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .unwrap()
        .id()
}

/// The edges' rounds of radius [`R`] with `setbacks`.
fn run(body: &Brep, edges: &[EdgeId], setbacks: Vec<SetBack>) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        setbacks,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &opts, &mut cx)
}

/// `d` asked along each of `edges` at `v`.
fn at(edges: &[EdgeId], v: VertexId, d: f64) -> Vec<SetBack> {
    edges
        .iter()
        .map(|&edge| SetBack {
            edge,
            vertex: Some(v),
            distance: mm(d),
        })
        .collect()
}

fn setback_error(r: Result<Blended, InsertError>) -> SetbackError {
    match r {
        Err(InsertError::Fill {
            cause: FillError::Hole(HoleError::Setback(e)),
            ..
        }) => e,
        other => panic!(
            "not a setback refusal: {:?}",
            other.map(|b| b.done.body.faces().count())
        ),
    }
}

/// The largest a refusal names, on `edge`.
fn largest(r: Result<Blended, InsertError>, edge: EdgeId) -> f64 {
    match setback_error(r) {
        SetbackError::TooLong { edge: e, largest } => {
            assert_eq!(e, edge);
            largest.mm()
        }
        other => panic!("not too long: {other:?}"),
    }
}

/// A 60 x 40 x 20 box's three edges at its corner (60, 40, 20); the vertical edge is the
/// shortest, 20, its far end unblended.
fn three() -> (Brep, Vec<EdgeId>, VertexId) {
    let body = block([60.0, 40.0, 20.0]);
    let edges = [
        p(30.0, 40.0, 20.0),
        p(60.0, 20.0, 20.0),
        p(60.0, 40.0, 10.0),
    ]
    .map(|q| edge_at(&body, q))
    .to_vec();
    let v = vertex_at(&body, p(60.0, 40.0, 20.0));
    (body, edges, v)
}

/// The pin's `a_setback_asked_that_does_not_fit_or_stops_short_is_refused`: 20
/// along the 20-long edge is refused naming 20 less the margin; the named size builds and a
/// hair past it is refused.
#[test]
fn a_setback_past_its_edge_is_refused_naming_the_largest_that_fits() {
    let (body, edges, v) = three();
    let short = edges[2];
    let named = largest(run(&body, &edges, at(&edges, v, 20.0)), short);
    // a thousand of the box's edge tolerances, a resolution zone where none is recorded
    let margin = 20.0 - named;
    let want = 1000.0 * body.resolution().zone().mm();
    assert!((margin - want).abs() < 1e-12, "margin {margin} vs {want}");
    let built = run(&body, &edges, at(&edges, v, named)).unwrap();
    assert_eq!(built.done.body.faces().count(), 15);
    let past = largest(run(&body, &edges, at(&edges, v, named + 1e-9)), short);
    assert_eq!(past, named);
}

/// The same pin test's short half: 0 is under the least (a radius where the rounds meet square), 8
/// fits.
#[test]
fn a_setback_under_the_least_is_still_refused_and_one_between_builds() {
    let (body, edges, v) = three();
    match setback_error(run(&body, &edges, at(&edges, v, 0.0))) {
        SetbackError::TooShort { least, .. } => assert!((least.mm() - R).abs() < 1e-12),
        other => panic!("not too short: {other:?}"),
    }
    run(&body, &edges, at(&edges, v, 8.0)).unwrap();
}

/// The pin's `a_setback_asked_past_its_room_names_a_far_cut_short_of_it` (#13649, #23581): a 60 x 40 x 50
/// box with a fourth round at the far end of the 40-long edge; that corner's rails cut the
/// round a radius in, so the room is 40 - 5 less the margin, at every asked size past it.
#[test]
fn a_setback_past_the_far_corner_s_rail_cut_is_refused() {
    let body = block([60.0, 40.0, 50.0]);
    let edges = [
        p(30.0, 40.0, 50.0),
        p(60.0, 20.0, 50.0),
        p(60.0, 40.0, 25.0),
        p(30.0, 0.0, 50.0),
    ]
    .map(|q| edge_at(&body, q))
    .to_vec();
    let v = vertex_at(&body, p(60.0, 40.0, 50.0));
    let margin = 1000.0 * body.resolution().zone().mm();
    let want = 40.0 - R - margin;
    for d in [37.0, 40.0, 45.0] {
        let named = largest(run(&body, &edges, at(&edges[..3], v, d)), edges[1]);
        assert!((named - want).abs() < 1e-12, "{d}: {named} vs {want}");
    }
    run(&body, &edges, at(&edges[..3], v, want)).unwrap();
}

/// The pin's `two_setbacks_that_overlap_on_their_edge_are_refused_before_the_trace` (#13649): setbacks asked at both ends of the 60-long top edge of a
/// 60 x 40 x 40 box; the second end's ask is the far claim, so 35 at one end leaves room for
/// 25 less the margin at the other.
#[test]
fn setbacks_asked_at_both_ends_that_overlap_are_refused() {
    let body = block([60.0, 40.0, 40.0]);
    let edges = [
        p(30.0, 40.0, 40.0),
        p(60.0, 20.0, 40.0),
        p(60.0, 40.0, 20.0),
        p(0.0, 20.0, 40.0),
        p(0.0, 40.0, 20.0),
    ]
    .map(|q| edge_at(&body, q))
    .to_vec();
    let (near, far) = (
        vertex_at(&body, p(60.0, 40.0, 40.0)),
        vertex_at(&body, p(0.0, 40.0, 40.0)),
    );
    let top = edges[0];
    let margin = 1000.0 * body.resolution().zone().mm();
    let asks = |a: f64, b: f64| {
        vec![
            SetBack {
                edge: top,
                vertex: Some(near),
                distance: mm(a),
            },
            SetBack {
                edge: top,
                vertex: Some(far),
                distance: mm(b),
            },
        ]
    };
    let named = largest(run(&body, &edges, asks(35.0, 30.0)), top);
    assert!(
        (named - (60.0 - 30.0 - margin)).abs() < 1e-12
            || (named - (60.0 - 35.0 - margin)).abs() < 1e-12,
        "{named}"
    );
    run(&body, &edges, asks(30.0, 30.0 - 2.0 * margin)).unwrap();
}

/// A 10 x 10 x `h` box's three edges at the origin rounded unequally (`radii` along x, y and
/// up the short edge) with no setback asked: the corner is set back by the rule.
fn unequal(h: f64, radii: [f64; 3]) -> (Brep, EdgeId, Result<Blended, InsertError>) {
    let body = block([10.0, 10.0, h]);
    let short = edge_at(&body, p(0.0, 0.0, 0.5 * h));
    let [rx, ry, rz] = radii;
    let asks = [
        (p(5.0, 0.0, 0.0), rx),
        (p(0.0, 5.0, 0.0), ry),
        (p(0.0, 0.0, 0.5 * h), rz),
    ]
    .map(|(q, r)| BlendAsk {
        edges: vec![edge_at(&body, q)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    });
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = blend_with(&body, &asks, &BlendOptions::default(), &mut cx);
    (body, short, r)
}

/// Row `PF1286` (the pin's `set_backs` with no setback asked): the rule's default up the
/// short edge (radius 1, so 1.5) is held to the edge's room less a quarter of its radius, as
/// the pin holds it, and the corner builds; past the room it was refused naming the room.
/// The pin builds `h` 1.5 and 1.3 (volumes 147.599793019505 and 127.653846211108, its fill of
/// the least degree certified; scx's is of degree 9, row `PF8801`) and refuses 1.2 (no convex
/// fill), as scx does.
#[test]
fn a_default_setback_longer_than_its_room_is_held_to_it() {
    for (h, want) in [(1.5, 147.604_077_677), (1.3, 127.653_175_603)] {
        let (_, _, r) = unequal(h, [0.6, 0.8, 1.0]);
        let body = r.unwrap().done.body;
        assert_eq!(body.faces().count(), 15);
        let v = vol(&body);
        assert!((v - want).abs() < 1e-8, "{h}: {v} vs {want}");
    }
    assert!(unequal(1.2, [0.6, 0.8, 1.0]).2.is_err());
}

/// The same corner with the short edge's radius the least (0.6): the rounds beside it
/// (1 and 0.8) cross past its room at `h` 1.1, and the corner is refused naming the room (the
/// edge's length less the margin, its far end unblended), never built past the edge's end.
/// The pin refuses it the same way ("the rounds beside an edge at a setback corner cross past
/// the room on that edge") and builds 3. At `h` 1.0 the x round (1) is as wide as the front
/// face: its rail rests on the face's top edge beside the asked upright, and it is read off
/// the face (row `PF2782`), as below 1, where the three rounds build their single rounds'
/// intersection. The pin refuses 1.0 as it does 1.1; scx builds it, 96.520221550, Full-clean,
/// continuous with 0.99 (95.520995684) and 1 less 1e-6 (96.520121627).
#[test]
fn a_default_setback_past_its_room_is_refused_naming_the_room() {
    let (_, _, r) = unequal(1.0, [1.0, 0.8, 0.6]);
    let v = vol(&r.unwrap().done.body);
    assert!((v - 96.520_221_550).abs() < 1e-8, "1.0: {v}");
    let h = 1.1;
    let (body, short, r) = unequal(h, [1.0, 0.8, 0.6]);
    let margin = 1000.0 * body.resolution().zone().mm();
    let room = largest(r, short);
    assert!((room - (h - margin)).abs() < 1e-12, "{h}: {room}");
    let (_, _, r) = unequal(3.0, [1.0, 0.8, 0.6]);
    assert_eq!(r.unwrap().done.body.faces().count(), 15);
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
