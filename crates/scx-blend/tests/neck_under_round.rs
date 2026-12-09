// Written for solidcorex. Apache-2.0.
//! A neck's underside round run over the head's bottom round (SolidCraft #17991, the
//! blend-track case `17991-fillet-head-bottom-round-then-neck-underside-round-r8`, row
//! `PF2361`).
//!
//! The head: the box `[-42, 42] x [-9, 57] x [-40, 0]`, its bottom front edge (y = 57, z = -40)
//! rounded 8. The neck: the D-shaped section in the plane y = 57, flat top on z = 0, sides
//! x = +-20 down to z = -12, two R18 quarter arcs about `(+-2, -12)` and the sole z = -30 from
//! x = -2 to 2, run 40 along +y and joined to the head's front face (tops flush). Then the
//! neck's five underside edges on the front face rounded 8 together. The sole's round has its
//! front contact at z = -38, under the front face's bottom edge (z = -32): it rolls over whole
//! onto the bottom round. The arcs' rails cross that edge at `x = +-(2 + sqrt(26^2 - 20^2))`
//! and roll on onto the bottom round there. The front face's edge is cut at both crossings,
//! and the front face falls into its two sides of the neck: the pin's 21 faces.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(case: &str, b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map_or_else(|err| panic!("{case}: {err:?}"), |d| d.done.body)
}

/// The head with its bottom front edge rounded 8 and the neck joined on.
fn head_and_neck() -> Brep {
    let frame = Frame::new(
        Point3::new(-42.0, -9.0, -40.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let head = with_cx(|cx| scx_make::block(&frame, [84.0, 66.0, 40.0].map(mm), cx))
        .unwrap()
        .body;
    let head = round(
        "the bottom round",
        &head,
        vec![edge_at(&head, [0.0, 57.0, -40.0])],
        8.0,
    );
    // the section in (x, z), run from y = 97 back to y = 47, inside the head past its face
    let doc = Document::default();
    let p = |x: f64, z: f64| Point2::new(x, z);
    let segs = vec![
        Segment::line(p(-20.0, 0.0), p(-20.0, -12.0)),
        Segment::arc(
            p(-2.0, -12.0),
            p(-20.0, -12.0),
            p(-2.0, -30.0),
            Sense::Forward,
        ),
        Segment::line(p(-2.0, -30.0), p(2.0, -30.0)),
        Segment::arc(p(2.0, -12.0), p(2.0, -30.0), p(20.0, -12.0), Sense::Forward),
        Segment::line(p(20.0, -12.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(-20.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(
        Point3::new(0.0, 97.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let neck = made::extrude(&region, &plane, Span::new(mm(0.0), mm(50.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&head, &neck, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The neck's five underside edges on the front face, by their middles.
fn underside(b: &Brep) -> Vec<EdgeId> {
    let a = 18.0 * core::f64::consts::FRAC_1_SQRT_2;
    [
        [0.0, 57.0, -30.0],
        [2.0 + a, 57.0, -12.0 - a],
        [-2.0 - a, 57.0, -12.0 - a],
        [20.0, 57.0, -6.0],
        [-20.0, 57.0, -6.0],
    ]
    .into_iter()
    .map(|p| edge_at(b, p))
    .collect()
}

/// The pin's own build of the case (blend-track's recorded run): its volume and counts.
const PIN_VOLUME: f64 = 264_160.925_536_440_16;
const PIN_FACES: usize = 21;
const PIN_EDGES: usize = 51;
const PIN_VERTICES: usize = 32;

/// #17991: the sole's round rolls over whole onto the bottom round and the arcs' rounds roll
/// on onto it from their crossings with the front face's bottom edge. That edge is cut at the
/// two crossings, its middle consumed, and the front face falls into its two sides: a sound
/// solid, the pin's face count and volume (before, refused `Crowded`: the far edge was read
/// as an open strip end).
#[test]
fn a_neck_round_run_over_the_bottom_round_cuts_the_front_face_in_two() {
    let b = head_and_neck();
    let got = round("the neck round", &b, underside(&b), 8.0);
    assert_eq!(class(&got), Class::Solid);
    assert_eq!(
        [
            got.faces().count(),
            got.edges().count(),
            got.vertices().count()
        ],
        [PIN_FACES, PIN_EDGES, PIN_VERTICES]
    );
    // the front face y = 57, in two pieces either side of the neck
    let front = got
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n: Vec3 = p.frame().z().into();
                n.y.abs() > 1.0 - 1e-12 && (p.frame().origin().y - 57.0).abs() < 1e-9
            }
            _ => false,
        })
        .count();
    assert_eq!(front, 2, "the front face's pieces");
    let v = vol(&got);
    assert!(
        (v - PIN_VOLUME).abs() < 1e-5,
        "the volume {v}, not the pin's {PIN_VOLUME}"
    );
}
