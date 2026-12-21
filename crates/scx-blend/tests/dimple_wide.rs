// Written for solidcorex. Apache-2.0.
//! Row `PF6220`: the case lab's `wedge_dimple_notch` with the smaller dimple (R 9.2), every curve
//! where the dimple breaks into the notch rounded. The dimple's rim on the slope passes within
//! about 2.6 mm of the notch's corners, so from r 1.5 the rounds on the notch's side walls
//! roll their sphere rails across the rim onto the slope: the pin trims them there (its cliff
//! overflow, `trim_at_creases`), as the crease trim does here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, NurbsSite, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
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

/// The case lab's wedge with a dimple of radius `big` breaking into the notch.
fn body(big: f64) -> Brep {
    body_in(big, |v| v, [Vec3::Z, Vec3::X])
}

/// [`body`] moved by the rotation `rot` (every frame's origin and axes), its sphere's own frame
/// axes `pole` (z, x) before the rotation: the same sphere whatever its pole.
fn body_in(big: f64, rot: fn(Vec3) -> Vec3, pole: [Vec3; 2]) -> Brep {
    let at = |o: [f64; 3], z: Vec3, x: Vec3| {
        let o = rot(Vec3::new(o[0], o[1], o[2]));
        frame([o.x, o.y, o.z], rot(z), rot(x))
    };
    let cube = block(&at([0.0; 3], Vec3::Z, Vec3::X), [20.0; 3]);
    let h = 20.0 * 2.0_f64.sqrt();
    let n = 0.5_f64.sqrt();
    let half = block(
        &at([-20.0, h, h], Vec3::new(0.0, n, -n), Vec3::X),
        [60.0, 80.0, 60.0],
    );
    let ball = scx_make::sphere(
        &at([10.0, 5.0, 15.0], pole[0], pole[1]),
        mm(big),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let notch = block(&at([5.0, 10.0, -1.0], Vec3::Z, Vec3::X), [10.0, 11.0, 11.0]);
    let wedge = op(&cube, &half, BooleanOp::Intersect);
    op(
        &op(&wedge, &ball, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    )
}

/// Every edge between the sphere and a face of the notch (an axis plane; the slope is not).
fn break_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let kinds: Vec<_> = e
                .fins()
                .filter_map(|f| b.face(f.face).map(|f| f.surface().clone()))
                .collect();
            kinds.len() == 2
                && kinds.iter().any(|s| matches!(s, Surface::Sphere(_)))
                && kinds.iter().any(|s| match s {
                    Surface::Plane(p) => {
                        let n = p.normal(Point2::new(0.0, 0.0));
                        [n.x.abs(), n.y.abs(), n.z.abs()]
                            .iter()
                            .any(|c| (c - 1.0).abs() < 1e-12)
                    }
                    _ => false,
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, r: f64, section: Section) -> Result<Blended, InsertError> {
    blended_in(Proofs::Prove, b, edges, r, section)
}

/// [`blended`] under `proofs`.
fn blended_in(
    proofs: Proofs,
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    section: Section,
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
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

fn clean_volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The rounds of every break curve of the R 9.2 dimple, `r`: built, Full clean, with `faces`
/// faces and the pin's volume, whatever the order the four edges are picked in (row `PF6256`:
/// the six orders of [`orders_of`]). Both kernels build the rounds as exact
/// tori trimmed by exact planes and the sphere, so the two volumes differ only by where each
/// puts its vertices, within the zone (1e-5 mm) over the blend faces' area (under 100 mm^2):
/// 1e-3 mm^3, far below the 13 mm^3 the rounds remove at r 1. The pin's volumes were checked
/// independently by grid quadrature of the turned-region model (the removed volume to ~1e-4 of
/// itself). Every order builds the same body: the same faces, the volume to the same 1e-9 of
/// the part's 2900 mm^3 the mass integration reaches.
fn rounds_match_the_pin(r: f64, faces: usize, pin: f64) {
    let b = body(9.2);
    let mut first: Option<f64> = None;
    rounds_of(&b, true, r, faces, pin, &mut first);
    // the same sphere with its pole along x, and along a slant (row `PF6220`, t2: the trim
    // follows the wall, not the frame it is stored in), and the whole part rigidly turned
    // (x to y, y to z, z to x) with its sphere's pole: the same body each time
    let n = 3.0_f64.sqrt().recip();
    let slant = Vec3::new(n, n, n);
    let m = 0.5_f64.sqrt();
    let bodies = [
        body_in(9.2, |v| v, [Vec3::X, Vec3::Y]),
        body_in(9.2, |v| v, [slant, Vec3::new(0.0, m, -m)]),
        body_in(9.2, |v| Vec3::new(v.z, v.x, v.y), [Vec3::Z, Vec3::X]),
    ];
    for b in &bodies {
        rounds_of(b, false, r, faces, pin, &mut first);
    }
}

/// [`rounds_match_the_pin`] on the part `b`, its volume the same as `first`'s: picked in the
/// body's order, and where `every`, reversed and with each edge first.
fn rounds_of(b: &Brep, every: bool, r: f64, faces: usize, pin: f64, first: &mut Option<f64>) {
    let edges = break_edges(b);
    assert_eq!(edges.len(), 4);
    let orders = if every {
        orders_of(&edges)
    } else {
        vec![edges.clone()]
    };
    for order in orders {
        let out = blended(b, order.clone(), r, Section::Circle)
            .unwrap_or_else(|e| panic!("r {r}, picks {order:?}: {e:?}"));
        assert_eq!(
            out.done.body.faces().count(),
            faces,
            "r {r}, picks {order:?}"
        );
        let v = clean_volume(&out.done.body);
        assert!(
            (v - pin).abs() <= 1e-3,
            "r {r}, picks {order:?}: {v} against the pin's {pin}"
        );
        let same = *first.get_or_insert(v);
        assert!(
            (v - same).abs() <= 1e-9 * pin,
            "r {r}, picks {order:?}: {v} against {same} in the body's order"
        );
    }
}

/// At r 1 the side rounds' sphere rails would leave the sphere across the rim only past the
/// notch's corners: the leave runs out at its end face (row PF1204), as on main, and the body is
/// the pin's 14 faces.
#[test]
fn rounds_of_1_run_out_before_the_rim() {
    rounds_match_the_pin(1.0, 14, 2_893.539_066_4);
}

/// At r 1.5 the side rounds' sphere rails cross the dimple's rim partway along the notch's
/// short side-wall arcs: the crease trim cuts the turned rounds at the slope, the sphere face
/// left in four pieces (17 faces), the pin's body (row PF6220).
#[test]
fn rounds_of_1_5_are_trimmed_at_the_slope() {
    rounds_match_the_pin(1.5, 17, 2_880.108_427_501_888);
}

/// Six orders of the picks `edges`: the body's, reversed, each other edge first (three
/// rotations) and the first two swapped (not a rotation).
fn orders_of(edges: &[EdgeId]) -> Vec<Vec<EdgeId>> {
    let mut orders = vec![edges.to_vec(), edges.iter().rev().copied().collect()];
    for k in 1..edges.len() {
        let mut turned = edges.to_vec();
        turned.rotate_left(k);
        orders.push(turned);
    }
    let mut swapped = edges.to_vec();
    swapped.swap(0, 1);
    orders.push(swapped);
    orders
}

/// At r 2, the case lab's report, under Sample (what SolidCraft runs): the pin's 17 faces and
/// volume, Full clean, in every order of the picks (row `PF6256`: region by region, the first
/// picked round owned the corner piece, and one order was refused at its NURBS edge).
#[test]
fn rounds_of_2_are_trimmed_at_the_slope_in_any_order() {
    let b = body(9.2);
    let edges = break_edges(&b);
    assert_eq!(edges.len(), 4);
    let mut first: Option<f64> = None;
    for order in orders_of(&edges) {
        let out = blended_in(Proofs::Sample, &b, order.clone(), 2.0, Section::Circle)
            .unwrap_or_else(|e| panic!("picks {order:?}: {e:?}"));
        assert_eq!(out.done.body.faces().count(), 17, "picks {order:?}");
        let v = clean_volume(&out.done.body);
        assert!(
            (v - 2_863.735_053_019_455).abs() <= 1e-3,
            "picks {order:?}: {v} against the pin's"
        );
        let same = *first.get_or_insert(v);
        assert!(
            (v - same).abs() <= 1e-9 * same,
            "picks {order:?}: {v} against {same}"
        );
    }
}

/// At r 2 under Prove the united tool's second union is refused, in every order, at the NURBS
/// edge the side round's torus leaves on the ceiling plane, the same torus and plane coming
/// again with the side round's region (row `PF6279`, open: scx-boolean's coincident faces
/// along a NURBS edge). When the gap closes this becomes the Sample test's build.
#[test]
fn rounds_of_2_under_prove_are_refused_at_the_united_nurbs_edge() {
    let b = body(9.2);
    let edges = break_edges(&b);
    for order in orders_of(&edges) {
        let e = blended_in(Proofs::Prove, &b, order.clone(), 2.0, Section::Circle)
            .err()
            .unwrap_or_else(|| panic!("picks {order:?}: built; PF6279 closed, assert the build"));
        assert!(
            matches!(
                &e,
                InsertError::Crease {
                    chain: 0,
                    cause: scx_blend::CreaseError::Boolean(BooleanError::Unsupported(
                        BooleanUnsupported::Nurbs {
                            site: NurbsSite::AfterFoot,
                            ..
                        }
                    )),
                    ..
                }
            ),
            "picks {order:?}: {e:?}"
        );
    }
}
