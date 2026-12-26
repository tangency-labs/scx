// Written for solidcorex. Apache-2.0.
//! Row `PF7438`: a ball's round whose rails leave past an end face written as a net runs out
//! on that face, as past the same face written as a plane (row `BL23`). The crossing is proved
//! on the net itself (`end_sheet`); no plane, ball or circle is read off a net.
//!
//! The body is the case lab's `wedge_dimple_notch`: a 20 mm wedge (the cube [0, 20]^3 below the
//! plane z = y) with a spherical dimple (radius 10 about (10, 5, 15)) breaking into a square
//! notch (x 5..15, y 10..21, z up to 10), every face its exact net. The rounds between dimple
//! and notch leave across the dimple's rim onto the slope.
//!
//! The true volumes are integrals of the removed sections (each round's section is a circle
//! turned about the line through the ball's centre square to the notch's face), two quadrature
//! levels agreeing to 1e-9 of them.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn block(f: &Frame, s: [f64; 3]) -> Brep {
    scx_make::block(f, s.map(mm), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

/// The wedge with its dimple and notch (the case lab's construction).
fn wedge() -> Brep {
    let cube = block(&frame([0.0; 3], Vec3::Z, Vec3::X), [20.0; 3]);
    // the half-space y - z >= 0: a box whose z axis is the plane's normal, its bottom face on
    // the plane z = y
    let h = 20.0 * 2.0_f64.sqrt();
    let n = 0.5_f64.sqrt();
    let half = block(
        &frame([-20.0, h, h], Vec3::new(0.0, n, -n), Vec3::X),
        [60.0, 80.0, 60.0],
    );
    let ball = scx_make::sphere(
        &frame([10.0, 5.0, 15.0], Vec3::Z, Vec3::X),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let notch = block(
        &frame([5.0, 10.0, -1.0], Vec3::Z, Vec3::X),
        [10.0, 11.0, 11.0],
    );
    let wedge = op(&cube, &half, BooleanOp::Intersect);
    op(
        &op(&wedge, &ball, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    )
}

/// The curves between the dimple's sphere and the notch: the sphere's edges but its rim on
/// the slope (the plane z = y).
fn dimple_notch_curves(b: &Brep) -> Vec<EdgeId> {
    let sphere = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap();
    let slope = |p: Point3| (p.z - p.y).abs() < 1e-9;
    let mut out: Vec<EdgeId> = sphere
        .uses()
        .map(|u| u.record().edge)
        .filter(|&e| {
            let e = b.edge(e).unwrap();
            !e.ends()
                .iter()
                .all(|&v| slope(b.vertex(v).unwrap().point()))
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The body with every face its exact NURBS image (the case lab's `nurbs on`), ids kept.
fn twin(b: &Brep) -> Brep {
    let t = nurbs_twin(b, &[]).unwrap();
    assert!(t.kept.is_empty(), "every face converted: {:?}", t.kept);
    assert!(b.faces().all(|f| matches!(
        t.body.face(f.id()).map(scx_brep::Face::surface),
        Some(Surface::Nurbs(_))
    )));
    t.body
}

/// `edges` of `b` blended `r` (a round or an equal chamfer) under `proofs`.
fn blended(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    section: Section,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let size = match section {
        Section::Circle => Size::Radius(mm(r)),
        _ => Size::Chamfer(scx_blend::Chamfer::Equal(mm(r))),
    };
    let asks = vec![BlendAsk {
        edges,
        size,
        section,
    }];
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

/// The body's volume and face count, after its Full check finds a clean solid.
fn clean(b: &Brep) -> (f64, usize) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    let v = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    (v, b.faces().count())
}

/// How far the volume may stand from the true one: every kept face is exact, and each round's
/// net is held within the body's approximation tolerance of the round, so at most that over
/// the rounds' area (47.1 mm^2 at r 1, all four, integrated from their sections; less for the
/// others), with a quarter more for the rounds' edges on their neighbours.
fn allowance(b: &Brep) -> f64 {
    b.resolution().approx().mm() * 60.0
}

/// The faces of a blend's result: those of the input (kept), those the blend made from its
/// edges (its rounds), and those it made at a vertex (corner patches), with the patches'
/// areas.
struct Made {
    kept: usize,
    rounds: usize,
    patches: Vec<f64>,
}

fn made(done: &scx_brep::op::Done<scx_blend::NoItems>) -> Made {
    use scx_brep::Origin;
    let out = &done.body;
    let mut m = Made {
        kept: 0,
        rounds: 0,
        patches: Vec::new(),
    };
    for f in out.faces() {
        let Some(o) = done.changes.faces.origins(f.id()) else {
            m.kept += 1;
            continue;
        };
        if o.iter().all(|e| matches!(e, Origin::Edge(_))) {
            m.rounds += 1;
        } else {
            assert!(o.iter().all(|e| matches!(e, Origin::Vertex(_))), "{o:?}");
            let area = scx_mass::face_area(
                f,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            m.patches.push(area);
        }
    }
    m
}

/// The curves but the ceiling's (the case lab's `curves`).
fn break_curves(b: &Brep, edges: &[EdgeId]) -> Vec<EdgeId> {
    let ceiling = |p: Point3| (p.z - 10.0).abs() < 1e-9;
    edges
        .iter()
        .copied()
        .filter(|&e| {
            let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                panic!("a curve");
            };
            !ceiling(curve.point(interval.mid()))
        })
        .collect()
}

/// The curves rounded `r` on nets (`three`: the break curves only): the volume `truth`, Full
/// clean, the ten faces kept and one a round, no corner patch, in both modes.
fn rounds_build(three: bool, r: f64, truth: f64) {
    let on = twin(&wedge());
    let mut edges = dimple_notch_curves(&wedge());
    assert_eq!(edges.len(), 4);
    if three {
        edges = break_curves(&wedge(), &edges);
        assert_eq!(edges.len(), 3);
    }
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blended(&on, edges.clone(), r, Section::Circle, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .done;
        let (v, faces) = clean(&done.body);
        println!("{proofs:?}: {v:.9}, {:.3e} over", v - truth);
        assert!(
            (v - truth).abs() <= allowance(&done.body),
            "{proofs:?}: {v} against {truth}"
        );
        let m = made(&done);
        assert_eq!(
            (faces, m.kept, m.rounds, m.patches.len()),
            (10 + edges.len(), 10, edges.len(), 0),
            "{proofs:?}"
        );
    }
}

/// Row `PF7438`: all four curves rounded 1.
#[test]
fn the_dimples_rounds_on_nets_run_out_on_the_slopes_net() {
    rounds_build(false, 1.0, 2_803.706_215_234);
}

/// Row `PF7438`: all four curves rounded 0.5, whose rails stay on their faces.
#[test]
fn the_dimples_small_rounds_on_nets_build() {
    rounds_build(false, 0.5, 2_812.454_585_731);
}

/// Row `PF7438`: the three break curves rounded 1.
#[test]
fn the_dimples_break_curves_rounded_on_nets_run_out_on_the_slopes_net() {
    rounds_build(true, 1.0, 2_809.601_056_280);
}

/// Rows `PF6008`, `PF1992`: all four curves chamfered 1 on nets, each foot held 1 along its face: the
/// volume the analytic body's chamfers leave (2802.733343973 there; 2802.733344021 by integrals of
/// the side and front runs apart from it), Full clean, one face a curve.
#[test]
fn the_dimples_chamfers_on_nets_are_the_analytic_body_s() {
    let truth = 2_802.733_343_973;
    let on = twin(&wedge());
    let edges = dimple_notch_curves(&wedge());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blended(&on, edges.clone(), 1.0, Section::Chord, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .done;
        let (v, faces) = clean(&done.body);
        assert!(
            (v - truth).abs() <= allowance(&done.body),
            "{proofs:?}: {v} against {truth}"
        );
        assert_eq!(faces, 10 + 4, "{proofs:?}");
    }
}
