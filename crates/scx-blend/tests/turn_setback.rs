// Written for solidcorex. Apache-2.0.
//! A turn of two rounds set back across its sharp edge (row `BL14f`'s truth). On the block
//! `[0, 10]³` at the corner `(10, 10, 10)`, rounds `r_x` along x and `r_y` along y turn on
//! the top face and the edge along z stays sharp. A setback asked there goes to the vertex
//! blend (unequal rounds with none asked are mitred, as the pin mitres them: row `PF933`,
//! `unequal_turn.rs`): each round stops at its setback `s_x`, `s_y`, the sharp edge at its own
//! `s_z`, and the hole (two sections, the parabola on the top, the creased spring across the
//! sharp edge) is filled, the sharp edge a side as a round of radius 0 is (row `PF8521`).
//!
//! The setbacks are read off by hand. Round x's least is round y's radius (its rail on the
//! top), and its rail on the face `y = 10` meets the sharp edge at `r_x` from the vertex; so
//! for round x the least is `r_y`, round y's is `r_x`, and the sharp edge's is
//! `max(r_x, r_y)`, each default `max(1.5 r, least + r/4)` with `r` the round's radius (the
//! larger for the sharp edge).
//!
//! The volume is bounded as at a meeting (`setback_insert.rs`): each round takes
//! `r² (1 − π/4)` off its straight run `10 − s`, outside the box `Π [10 − sᵢ, 10]`, and the
//! fill takes some of the box's block and leaves some, so
//! `U − s_x s_y s_z < V < U`, `U = 1000 − Σ r² (1 − π/4)(10 − s)` over the two rounds.
//! The creased spring's geometry is checked in closed form: each half on its face, tangent
//! to its rail at the rail end, through the sharp edge's setback point at its middle, and
//! tangent to the sharp edge there from both sides, a cusp (row `PF5177`, Brett D61 12-17:
//! the sharp edge fades out into the fill, no crease).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Corner, CornerKind, FillError, HoleError, InsertError,
    SetBack, SetbackError, Size, SpringForm, blend_with, plan, setback_hole,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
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

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn asks_of(body: &Brep, r: [f64; 2]) -> Vec<BlendAsk> {
    let [x, y, _] = corner_edges(body);
    if r[0] == r[1] {
        vec![ask(vec![x, y], r[0])]
    } else {
        vec![ask(vec![x], r[0]), ask(vec![y], r[1])]
    }
}

fn asked(edge: EdgeId, d: f64) -> SetBack {
    SetBack {
        edge,
        vertex: None,
        distance: mm(d),
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> scx_blend::Plan {
    let doc = Document::default();
    plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn turn(plan: &scx_blend::Plan) -> &Corner {
    plan.corners()
        .iter()
        .find(|c| c.kind() == CornerKind::Turn)
        .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// Blends the turn with radii `r` along x and y under `opts`, and checks it against the
/// bounds above for setbacks `s` (x, y, then the sharp edge z); twice, bit equal.
fn filled(r: [f64; 2], s: [f64; 3], opts: &BlendOptions) {
    let body = block();
    let asks = asks_of(&body, r);
    let a = run(&body, &asks, opts).unwrap();
    let out = &a.done.body;
    sound(out);
    // the block's six faces, the two rounds and the fill's six faces (the two rounds, the sharp
    // edge as a round of radius 0, and a part a face: row `PF8521`)
    assert_eq!(out.faces().len(), 14, "{r:?}");
    assert_eq!(a.made.len(), 2);
    let fills = a.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", a.fills());
    };
    assert_eq!(fill.faces().len(), 6);
    // its own springs, no bound of a distance from the hole's
    assert!(fill.sides().is_empty());
    // the sharp edge now ends at its setback
    let [_, _, z] = corner_edges(&body);
    let e = out.edge(z).unwrap();
    let ends = e.ends().map(|v| out.vertex(v).unwrap().point());
    let top = ends.iter().map(|q| q.z).fold(f64::MIN, f64::max);
    assert!((top - (10.0 - s[2])).abs() < 1e-9, "{r:?}: {ends:?}");
    let straight: f64 = r
        .iter()
        .zip(s)
        .map(|(r, s)| r * r * (1.0 - FRAC_PI_4) * (10.0 - s))
        .sum();
    let upper = 1000.0 - straight;
    let lower = upper - s[0] * s[1] * s[2];
    let v = vol(out);
    assert!(lower < v && v < upper, "{r:?}: {lower} < {v} < {upper}");
    let b = run(&body, &asks, opts).unwrap();
    assert_eq!(
        scx_record::encode(out).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
    assert_eq!(a.fills(), b.fills());
}

#[test]
fn an_asked_setback_on_a_turn_is_filled() {
    let body = block();
    let [x, _, z] = corner_edges(&body);
    // equal rounds with one setback asked: x at 2, y at max(1.5, 1.25), z at its default
    let opts = BlendOptions {
        setbacks: vec![asked(x, 2.0)],
        ..BlendOptions::default()
    };
    filled([1.0, 1.0], [2.0, 1.5, 1.5], &opts);
    // the sharp edge's own setback asked
    let opts = BlendOptions {
        setbacks: vec![asked(z, 4.0)],
        ..BlendOptions::default()
    };
    filled([1.0, 2.0], [2.25, 3.0, 4.0], &opts);
}

#[test]
fn the_creased_spring_is_on_its_faces_and_tangent_to_its_rails() {
    let body = block();
    let asks = asks_of(&body, [1.0, 2.0]);
    let plan = planned(&body, &asks);
    let hole = setback_hole(
        &body,
        &plan,
        &asks,
        turn(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(hole.sections.len(), 2);
    assert_eq!(hole.springs.len(), 2);
    assert!(matches!(hole.springs[0].form, SpringForm::Parabola { .. }));
    let crease = &hole.springs[1];
    let SpringForm::Crease { inner, at, normal } = crease.form else {
        panic!("{:?}", crease.form);
    };
    // y's rail end on x = 10 (round 2: z = 8 at y = 7), x's on y = 10 (z = 9 at x = 7.75)
    let close = |a: Point3, b: Point3| (a - b).length() < 1e-12;
    assert!(
        close(crease.ends[0], p(10.0, 7.0, 8.0)),
        "{:?}",
        crease.ends
    );
    assert!(
        close(crease.ends[1], p(7.75, 10.0, 9.0)),
        "{:?}",
        crease.ends
    );
    // the middle on the sharp edge at its setback 3; the inner points where the rails meet
    // it, (10, 10, 8) and (10, 10, 9)
    assert!(close(at, p(10.0, 10.0, 7.0)));
    assert!(close(crease.base, at) && crease.base_at == 0.5);
    assert!(close(inner[0], p(10.0, 10.0, 8.0)));
    assert!(close(inner[1], p(10.0, 10.0, 9.0)));
    let m = crease.curve.point(0.5);
    assert!(close(m, at), "{m:?}");
    // each half on its face: x = 10, then y = 10
    for k in 0..=20 {
        let t = f64::from(k) / 40.0;
        assert!((crease.curve.point(t).x - 10.0).abs() < 1e-12);
        assert!((crease.curve.point(0.5 + t).y - 10.0).abs() < 1e-12);
    }
    // tangent to the rails at the ends (each end's first leg along its rail: y, then x),
    // and a cusp at C*: both halves run along the sharp edge there, the first down onto it
    // along (0, 0, -1), the second back up along (0, 0, 2)
    let (d0, d1) = (inner[0] - crease.ends[0], crease.ends[1] - inner[1]);
    assert!(
        d0.x.abs() < 1e-12 && d0.z.abs() < 1e-12 && d0.y > 0.0,
        "{d0:?}"
    );
    assert!(
        d1.y.abs() < 1e-12 && d1.z.abs() < 1e-12 && d1.x < 0.0,
        "{d1:?}"
    );
    let into = (at - inner[0]).normalized().unwrap().as_vec();
    let out = (inner[1] - at).normalized().unwrap().as_vec();
    assert!(into.dot(out) < -1.0 + 1e-12, "{into:?} {out:?}");
    assert!(into.x.abs() < 1e-12 && into.y.abs() < 1e-12 && into.z < 0.0);
    // just either side of the middle, the curve runs along those legs
    let h = 1e-6;
    let left = (at - crease.curve.point(0.5 - h))
        .normalized()
        .unwrap()
        .as_vec();
    let right = (crease.curve.point(0.5 + h) - at)
        .normalized()
        .unwrap()
        .as_vec();
    assert!(left.dot(into) > 1.0 - 1e-9 && right.dot(out) > 1.0 - 1e-9);
    // the mitre plane through the sharp edge: normal (-1, 1, 0)/√2 up to sign
    assert!((normal.x.abs() - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);
    assert!((normal.x + normal.y).abs() < 1e-12 && normal.z.abs() < 1e-12);
}

#[test]
fn a_sharp_edge_setback_under_its_least_is_refused() {
    let body = block();
    let [_, _, z] = corner_edges(&body);
    let opts = BlendOptions {
        setbacks: vec![asked(z, 1.5)],
        ..BlendOptions::default()
    };
    let err = run(&body, &asks_of(&body, [1.0, 2.0]), &opts).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::Fill {
                cause: FillError::Hole(HoleError::Setback(SetbackError::TooShort { edge, .. })),
                ..
            } if edge == z
        ),
        "{err:?}"
    );
}
