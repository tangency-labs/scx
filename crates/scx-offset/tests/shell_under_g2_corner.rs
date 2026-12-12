// Written for solidcorex. Apache-2.0.
//! PF2212: a shell under a G2 corner (SolidCraft's eef-2 `shell_under_g2_corner`, kernel test
//! `corner_g2::tests::a_shell_under_a_g2_corner_is_sized_by_the_patch_on_its_face`, #20961).
//!
//! The body: a 53.5 x 37.5 x 10 block, its three edges at the far top corner rounded r 4 by
//! `scx_blend::blend_open`, set back 6 along each, and the corner filled G2 by
//! `scx_repair::patch_loop` (the matched fill, a dense bicubic net tangent to the rounds to
//! about 0.05 degrees). Shelled open at the bottom:
//!
//! - **1.25 in builds**: the fill's edges with the rounds are carried near-tangent, as the
//!   pin's tangent sectors are (`smooth::moved_edges`, row PF2212), with their proved gap
//!   recorded, so the fill's offset is fitted over its own box; their ends go to their moved
//!   ends (`smooth::carried_end_images`), where a wall's edge would cross the fill's offset at
//!   next to no angle. It takes minutes in the test profile, mostly in the offset's own two
//!   gates on the fill's dense net. The result
//!   passes scx's own Full check, and its volume lies between the wall's two faces' areas
//!   times the wall: the wall is a convex body's skin, whose parallel sections shrink from the
//!   outer area `A(0)` to the cavity's `A(d)`, so `A(d) d <= V <= A(0) d`.
//! - **2 in is refused as a fold** of the fill (its least radius of curvature on its side is
//!   about 1.46): the refusal names the fill and the largest wall it has room for, between
//!   1.25 and 2.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, OffsetError, shell};
use scx_repair::{Continuity, patch_loop};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-9).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area of `b`'s faces but those `skip` names.
fn area_but(b: &Brep, skip: &dyn Fn(FaceId) -> bool) -> f64 {
    let all = area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let skipped: f64 = b
        .faces()
        .filter(|f| skip(f.id()))
        .map(|f| {
            face_area(
                f,
                acc(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    all - skipped
}

/// The block, its far top corner rounded r 4, set back 6 and filled G2 (module docs).
fn g2_corner() -> Brep {
    let (x, y, z) = (53.5, 37.5, 10.0);
    let b = with_cx(|cx| scx_make::block(&Frame::WORLD, [mm(x), mm(y), mm(z)], cx))
        .unwrap()
        .body;
    let at = |p: Point3| {
        b.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let es = vec![
        at(Point3::new(x / 2.0, y, z)),
        at(Point3::new(x, y / 2.0, z)),
        at(Point3::new(x, y, z / 2.0)),
    ];
    let ask = scx_blend::BlendAsk {
        edges: es.clone(),
        size: scx_blend::Size::Radius(mm(4.0)),
        section: Section::Circle,
    };
    let corner = b
        .vertices()
        .find(|v| (v.point() - Point3::new(x, y, z)).length() < 1e-6)
        .unwrap()
        .id();
    let opts = scx_blend::BlendOptions {
        setbacks: es
            .iter()
            .map(|&edge| scx_blend::SetBack {
                edge,
                vertex: Some(corner),
                distance: mm(6.0),
            })
            .collect(),
        ..scx_blend::BlendOptions::default()
    };
    let open = with_cx(|cx| scx_blend::blend_open(&b, &[ask], &opts, cx)).unwrap();
    let hole: Vec<_> = open.holes[0].edges.iter().map(|h| h.edge).collect();
    with_cx(|cx| patch_loop(&open.done.body, &hole, Continuity::G2, &[], 0.0, cx))
        .unwrap()
        .done
        .body
}

/// The bottom face (z = 0).
fn bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().origin().z.abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id()
}

#[test]
fn a_shell_under_a_g2_corner_builds_at_a_wall_short_of_the_fill_s_least_radius() {
    let b = g2_corner();
    let open = bottom(&b);
    let d = 1.25;
    let s = with_cx(|cx| shell(&b, &[open], mm(-d), Join::Extend, cx))
        .unwrap()
        .body;
    let found = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    // The outer skin is the body's faces but the open bottom; the cavity's, the shell's faces
    // that are not the body's (module docs).
    let outer = area_but(&b, &|f| f == open);
    let inner = area_but(&s, &|f| b.face(f).is_some());
    let v = vol(&s);
    assert!(
        inner * d <= v && v <= outer * d,
        "{inner} * {d} <= {v} <= {outer} * {d}"
    );
}

#[test]
fn a_shell_under_a_g2_corner_past_the_fill_s_least_radius_is_a_fold_naming_the_wall() {
    let b = g2_corner();
    let open = bottom(&b);
    let e = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Extend, cx)).unwrap_err();
    let OffsetError::WallTooThin {
        face: Some(face),
        room,
        asked,
    } = e
    else {
        panic!("not a fold naming the wall: {e:?}");
    };
    assert!(
        matches!(b.face(face).unwrap().surface(), Surface::Nurbs(_)),
        "folds on {face:?}, not the fill"
    );
    assert_eq!(asked.mm(), 2.0);
    assert!(
        1.25 < room.mm() && room.mm() < 2.0,
        "names a wall of {room:?}"
    );
    // SolidCraft's `a_shell_under_a_g2_corner_is_sized_by_the_patch_on_its_face`
    // (`crates/kernel-solidcore/src/corner_g2_tests.rs`, PF3018 batch B1) also builds a wall
    // just under the one named, 0.95 of it.
    let under = 0.95 * room.mm();
    let s = with_cx(|cx| shell(&b, &[open], mm(-under), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("wall {under}: {e:?}"))
        .body;
    let found = with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap());
    assert_eq!(found.class, Class::Solid, "wall {under}: {found:?}");
}
