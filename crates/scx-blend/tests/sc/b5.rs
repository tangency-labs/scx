// Written for solidcorex. Apache-2.0.
//! SolidCraft's fillet, chamfer and blend tests of batch B5 (row `PF3018`), restated on scx's
//! own calls (the shared helpers below, as batch B3 has them). Each test keeps SolidCraft's
//! name and names its file at 3ca17ff6e4. SolidCraft measured some volumes off its display mesh; here every volume
//! is the exact one ([`vol`]), held to the same truths.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]

mod arc_wall;
mod knife;
mod mesh;
mod pocket;
mod rounds;
mod setback;

// The shared helpers (SolidCraft's calls restated on scx's), as batch B3 has them.

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// Runs `f` with a fresh context on the default document.
pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `o` with normal `z` and x axis `x`.
pub fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// SolidCraft's `box_solid(lo, hi)`: the box between two corners.
pub fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = frame(
        p3(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

/// A direction square to `z`.
fn square_to(z: Vec3) -> Vec3 {
    let a = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let s = a - z * z.dot(a);
    s * (1.0 / s.length())
}

/// SolidCraft's `cylinder(base, axis, radius, height)`.
pub fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let z = Vec3::new(axis[0], axis[1], axis[2]);
    let f = frame(p3(base[0], base[1], base[2]), z, square_to(z));
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

pub fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

/// The closed polygon through `pts`.
pub fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// SolidCraft's `Plane::XY`: the world frame.
pub fn plane_xy() -> Frame {
    Frame::WORLD
}

/// SolidCraft's `Plane::XZ`: x along x, y along z, its normal `x × z = -y`.
pub fn plane_xz() -> Frame {
    frame(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
}

/// The point at `(u, v)` in `f`'s plane, `n` along its normal.
pub fn on(f: &Frame, u: f64, v: f64, n: f64) -> Point3 {
    f.origin() + *f.x() * u + *f.y() * v + *f.z() * n
}

/// The region of `outer` with `holes`, extruded on `f` from `z0` to `z1` along its normal.
pub fn extrude_on(
    f: &Frame,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    z0: f64,
    z1: f64,
) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    extrude(
        &region,
        f,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge of `b` nearest `q` (SolidCraft's pick by a point), which must lie within 1e-6
/// of it.
pub fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let near =
        scx_bodyq::closest_to_point(b, &[], &edges, q, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
    assert!(near.distance.mm() < 1e-6, "no edge at {q:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// The edges at the picks, each once, in order.
pub fn edges_at(b: &Brep, qs: &[Point3]) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for q in qs {
        let e = edge_at(b, *q);
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out
}

/// The face of `e` whose surface `which` holds for.
pub fn face_of(b: &Brep, e: EdgeId, which: impl Fn(&scx_surface::Surface) -> bool) -> FaceId {
    b.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| which(b.face(*f).unwrap().surface()))
        .unwrap()
}

pub fn round_ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

pub fn chamfer_ask(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// SolidCraft's `fillet_g2`: the curvature-continuous round at the default (equal-area)
/// fullness.
pub fn g2_ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    }
}

/// `d1` back along `along`, `d2` along the edge's other face.
pub fn sides_ask(edges: Vec<EdgeId>, d1: f64, d2: f64, along: FaceId) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along,
        }),
        section: Section::Chord,
    }
}

/// `d` back along `along`, the chamfer at `angle` (radians) to it.
pub fn angle_ask(edges: Vec<EdgeId>, d: f64, angle: f64, along: FaceId) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(d),
            angle,
            along,
        }),
        section: Section::Chord,
    }
}

pub fn blend(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    with_cx(|cx| scx_blend::blend_with(b, asks, &BlendOptions::default(), cx)).map(|m| m.done.body)
}

/// SolidCraft's `fillet(body, picks, r)`.
pub fn fillet(b: &Brep, picks: &[Point3], r: f64) -> Result<Brep, InsertError> {
    blend(b, &[round_ask(edges_at(b, picks), r)])
}

/// SolidCraft's `chamfer(body, picks, d)`.
pub fn chamfer(b: &Brep, picks: &[Point3], d: f64) -> Result<Brep, InsertError> {
    blend(b, &[chamfer_ask(edges_at(b, picks), d)])
}

/// A round (`round`) or an equal chamfer of the picked edges (SolidCraft's test `blend`).
pub fn round_or_chamfer(
    b: &Brep,
    picks: &[Point3],
    size: f64,
    round: bool,
) -> Result<Brep, InsertError> {
    if round {
        fillet(b, picks, size)
    } else {
        chamfer(b, picks, size)
    }
}

/// The exact volume.
pub fn vol(b: &Brep) -> f64 {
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

/// The body is a solid and checks clean at [`Scope::Full`] (SolidCraft's `validity()` empty).
pub fn full_clean(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
}

pub fn faces(b: &Brep) -> usize {
    b.faces().count()
}

pub fn shells(b: &Brep) -> usize {
    b.shells().count()
}

/// Whether a vertex of `b` lies within `tol` of `p`.
pub fn has_vertex(b: &Brep, p: Point3, tol: f64) -> bool {
    b.vertices().any(|v| (v.point() - p).length() < tol)
}

/// `got` within `rel` of `want`, relative.
pub fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} against {want} ({:e})",
        (got - want) / want
    );
}

/// SolidCraft's fillet picks walk a tangent chain with 2 degrees to join, half a degree for
/// smoothness, and the stop where creases close (its `chain_of`; `scx_bodyq`'s docs).
pub const SC_CHAIN: ChainAngles = ChainAngles {
    join: 2.0 * core::f64::consts::PI / 180.0,
    smooth: 0.5 * core::f64::consts::PI / 180.0,
    stop_where_creases_close: true,
};

/// The tangent chain of the picked edges, as SolidCraft's `tangent_chain` walks it.
pub fn chain(b: &Brep, picks: &[Point3]) -> Vec<EdgeId> {
    let seeds = edges_at(b, picks);
    let c = tangent_edge_chain(
        b,
        &seeds,
        &[],
        SC_CHAIN,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(c.undecided.is_empty(), "{:?}", c.undecided);
    c.edges
}

use scx_num::math::Affine;

/// `got` within `tol` of `want`, absolute.
pub fn close_abs(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol,
        "{what}: {got} against {want} (off {:e}, allowed {tol:e})",
        got - want
    );
}

/// `b` checked in full with no finding and a solid, its undecided pairs left to `row` (they
/// fail [`full_clean`]; the row's ignored test holds it to that).
pub fn no_findings(b: &Brep, what: &str, row: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    if !found.undecided.is_empty() {
        eprintln!("{what}: {} undecided ({row})", found.undecided.len());
    }
}

/// The face of `b` nearest `q`, which must lie within 1e-6 of it.
pub fn face_at(b: &Brep, q: Point3) -> FaceId {
    let fs: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near = scx_bodyq::closest_to_point(b, &fs, &[], q, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "no face at {q:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Face(f) => f,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// `b` moved by `a` (SolidCraft's `transform_matrix`).
pub fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The mirror in the plane through the origin square to world axis `axis`.
pub fn mirror(axis: usize) -> Affine {
    let mut n = [0.0; 3];
    n[axis] = 1.0;
    Affine::reflection(Point3::ORIGIN, Vec3::new(n[0], n[1], n[2])).unwrap()
}
