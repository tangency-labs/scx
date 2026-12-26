// Written for solidcorex. Apache-2.0.
//! [`scx_blend::blend_open`] (the pin's `Corners::Open`): the block `[0, 10]³` rounded at the
//! corner `(10, 10, 10)` with radii 1, 2 and 3 is filled there ([`blend_with`]); opened, the
//! fill's six faces are gone, the result is a sheet whose only free edges are the hole's,
//! and the hole's edges close one loop, each run as its outside face runs it counter-clockwise
//! about its outward normal (the face lies to the left of the edge, seen from outside).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Hole, OpenBlended, OpenError, Size, blend_open, blend_with,
};
use scx_bodyq::face_contains;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceSide};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [Length::from_mm(10.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn ask(edge: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

/// The corner's three edges rounded 1, 2 and 3, or only the first `n` of them.
fn asks(body: &Brep, n: usize) -> Vec<BlendAsk> {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)]
        .into_iter()
        .zip([1.0, 2.0, 3.0])
        .take(n)
        .map(|(q, r)| ask(edge_at(body, q), r))
        .collect()
}

fn open(body: &Brep, asks: &[BlendAsk]) -> Result<OpenBlended, OpenError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_open(body, asks, &BlendOptions::default(), &mut cx)
}

/// Whether the face `hole` names beside edge `i` lies to the left of the edge as the hole runs
/// it, seen from outside: a step from the edge's middle along `n × d` lands on the face, `n`
/// its outward normal there and `d` the edge's direction as run. Read on `solid`, the filled
/// body, where the outward side is known.
fn face_left_of(solid: &Brep, hole: &Hole, i: usize) -> bool {
    let h = hole.edges[i];
    let e = solid.edge(h.edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("collapsed");
    };
    let t = interval.mid();
    let step = 1e-4 * (interval.max() - interval.min());
    let mut d = curve.point(t + step) - curve.point(t - step);
    if !h.forward {
        d = -d;
    }
    let m = curve.point(t);
    let face = solid.face(h.face).unwrap();
    let uv = scx_bodyq::face_uv(solid, h.face, m, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .uv;
    let natural = face
        .surface()
        .normal(uv, [scx_nurbs::Approach::Above; 2])
        .unwrap()
        .as_vec();
    let n = if face.shell(FaceSide::Front).region().is_solid() {
        -natural
    } else {
        natural
    };
    let side: Vec3 = n.cross(d).normalized().unwrap().as_vec();
    let q = m + side * 1e-3;
    face_contains(solid, h.face, q, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_filled_corner_opened_leaves_a_sheet_with_its_hole() {
    let body = block();
    let asks = asks(&body, 3);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let filled = blend_with(&body, &asks, &BlendOptions::default(), &mut cx).unwrap();
    let fills = filled.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", filled.fills());
    };
    let got = open(&body, &asks).unwrap();
    let out = &got.done.body;
    // the block's six faces and the three rounds; the fill's six are gone
    assert_eq!(out.faces().len(), 9);
    for f in fill.faces() {
        assert!(out.face(*f).is_none());
    }
    assert_eq!(got.made.len(), 3);
    let report = scx_check::check(out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Sheet, "{report:?}");
    let [hole] = got.holes.as_slice() else {
        panic!("{:?}", got.holes);
    };
    assert_eq!(hole.vertex, fill.vertex());
    // the graph fill's edges: one per section (its setback patch's) and two per spring (the
    // setback patches' beside it)
    assert_eq!(hole.edges.len(), 9);
    // the free edges are exactly the hole's, each now on its outside face alone
    let free: Vec<EdgeId> = out
        .edges()
        .filter(|e| e.fins().len() == 1)
        .map(scx_brep::Edge::id)
        .collect();
    let mut want: Vec<EdgeId> = hole.edges.iter().map(|h| h.edge).collect();
    want.sort();
    assert_eq!(free, want);
    for (i, h) in hole.edges.iter().enumerate() {
        let fins: Vec<_> = out.edge(h.edge).unwrap().fins().collect();
        assert_eq!(fins[0].face, h.face);
        // each starts where the one before ends
        let ends = |k: usize| {
            let x = hole.edges[k];
            let [s, t] = out.edge(x.edge).unwrap().ends();
            if x.forward { [s, t] } else { [t, s] }
        };
        assert_eq!(
            ends(i)[0],
            ends((i + hole.edges.len() - 1) % hole.edges.len())[1]
        );
        assert!(face_left_of(&filled.done.body, hole, i), "{h:?}");
    }
}

#[test]
fn a_blend_with_no_filled_corner_is_the_solid_with_no_holes() {
    let body = block();
    let got = open(&body, &asks(&body, 1)).unwrap();
    assert!(got.holes.is_empty());
    assert_eq!(got.done.body.faces().len(), 7);
}
