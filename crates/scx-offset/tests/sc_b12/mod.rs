// Written for solidcorex. Apache-2.0.
//! What the SolidCraft shell, offset and thicken tests of batch B12 (row PF3018) share: the app's primitives as scx
//! makers, its picks (a point on a face or an edge), its fillet and chamfer as blends, its
//! shell (the wall inward, the faces at the points given left open), and the volume, check and
//! point class its tests read.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::{
    ChainAngles, PointClass, classify_point, closest_to_point, tangent_edge_chain, tight_boxes,
};
use scx_boolean::{BooleanOp, Tool, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Bound, Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, offset_faces, shell, thicken};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `f` under a fresh operation context on the default document.
pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `origin` with normal `z` and x axis `x`.
pub fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(origin),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The world frame moved to `origin`.
pub fn at(origin: [f64; 3]) -> Frame {
    frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// SolidCraft's `solid.box`: the box from `corner`, `size` along x, y and z.
pub fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_make::block(&at(corner), [mm(size[0]), mm(size[1]), mm(size[2])], cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's `solid.cylinder`: radius `r` from `base` along the unit `axis` by `h`.
pub fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x = if axis[0].abs() > 0.5 {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let f = frame(base, axis, x);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// The ball of radius `r` about `c`.
pub fn sphere(c: [f64; 3], r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&at(c), mm(r), cx).unwrap().body)
}

/// The ring torus about the z axis through `c`.
pub fn torus(c: [f64; 3], major: f64, minor: f64) -> Brep {
    with_cx(|cx| {
        scx_make::torus(&at(c), mm(major), mm(minor), cx)
            .unwrap()
            .body
    })
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
}

pub fn common(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Intersect, cx).unwrap().body)
}

/// The closed polygon through `pts`.
pub fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// The whole circle about `c`, counter-clockwise.
pub fn circle(c: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(c[0], c[1]), r, Sense::Forward)]
}

/// The region of `outer` less `holes` in `f`'s plane, extruded along `f`'s normal from
/// `from` to `to`.
pub fn extrude_in(
    f: &Frame,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    from: f64,
    to: f64,
) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, holes, cx.doc.resolution()).unwrap();
        extrude(&region, f, Span::new(mm(from), mm(to)), cx)
            .unwrap()
            .body
    })
}

/// The region in the world's XY plane extruded from `z0` to `z1`.
pub fn extrude_xy(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    extrude_in(&at([0.0; 3]), outer, Vec::new(), z0, z1)
}

/// Least distance from `p` to the edge `e`'s curve: 256 samples, then the best one's bracket
/// narrowed by golden section (an edge pick).
fn edge_reach(e: &scx_brep::Edge<'_>, p: Point3) -> f64 {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let n = 256;
            let at = |i: usize| interval.min() + interval.length() * (i as f64) / (n as f64);
            let d = |t: f64| (curve.point(t) - p).length();
            let best = (0..=n)
                .min_by(|&a, &b| d(at(a)).total_cmp(&d(at(b))))
                .unwrap_or(0);
            let (mut lo, mut hi) = (at(best.saturating_sub(1)), at((best + 1).min(n)));
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
                if d(a) < d(b) {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            d(0.5 * (lo + hi)).min(d(at(best)))
        }
        EdgeShape::Collapsed => f64::INFINITY,
    }
}

/// The edge of `b` a SolidCraft pick at `p` names: the one passing nearest it, within 1e-3.
/// A seam (one face on both sides) is no edge to SolidCraft's picks.
pub fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = p3(p);
    let (d, e) = b
        .edges()
        .filter(|e| {
            let mut fs = e.fins().map(|f| f.face);
            fs.next().is_none_or(|f0| fs.any(|f| f != f0))
        })
        .map(|e| (edge_reach(&e, q), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-3, "no edge at {p:?} (nearest {d})");
    e
}

pub fn edges_at(b: &Brep, ps: &[[f64; 3]]) -> Vec<EdgeId> {
    ps.iter().map(|&p| edge_at(b, p)).collect()
}

/// SolidCraft's tangent chain of `picks` (its default for fillets and chamfers): 2 degrees to
/// join, half a degree for smooth, stopping where creases close.
pub fn chain(b: &Brep, picks: &[EdgeId]) -> Vec<EdgeId> {
    let angles = ChainAngles {
        join: 2f64.to_radians(),
        smooth: 0.5f64.to_radians(),
        stop_where_creases_close: true,
    };
    tangent_edge_chain(
        b,
        picks,
        &[],
        angles,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| {
        blend(b, &[ask], cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .done
            .body
    })
}

/// SolidCraft's `solid.fillet`: the picks at `ps` with their tangent chain, radius `r`.
pub fn fillet(b: &Brep, ps: &[[f64; 3]], r: f64) -> Brep {
    let picks = edges_at(b, ps);
    blended(b, chain(b, &picks), Size::Radius(mm(r)), Section::Circle)
}

/// SolidCraft's `solid.chamfer`: the picks at `ps` with their tangent chain, distance `d`.
pub fn chamfer(b: &Brep, ps: &[[f64; 3]], d: f64) -> Brep {
    let picks = edges_at(b, ps);
    blended(
        b,
        chain(b, &picks),
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

/// The face of `b` a SolidCraft face pick at `q` names: the nearest, which must be within
/// 1e-6 of it.
pub fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let fs: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near = closest_to_point(b, &fs, &[], p3(q), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "no face at {q:?}: {near:?}");
    match near.member {
        Entity::Face(f) => f,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// SolidCraft's `solid.shell` (direction inside): a wall `t` thick inside `b`, the faces at the
/// points `open` left open.
pub fn shelled(b: &Brep, open: &[[f64; 3]], t: f64) -> Result<Brep, OffsetError> {
    let faces: Vec<FaceId> = open.iter().map(|&q| face_at(b, q)).collect();
    with_cx(|cx| shell(b, &faces, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// The volume of `b`, to 1e-12 relative.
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

/// The body passes the full check as a solid with nothing found (SolidCraft's
/// `validity().is_empty()`, `sound`).
pub fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// The shells of `b`'s solid regions: each lump's outer skin and its cavities (SolidCraft's
/// `shell_count`).
pub fn solid_shells(b: &Brep) -> usize {
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

/// Whether `p` lies in `b`'s material, away from its boundary (SolidCraft's `classify_point`
/// `Inside`); a point on the boundary panics, as no test asks one.
pub fn inside(b: &Brep, p: [f64; 3]) -> bool {
    match classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.region(r).is_some_and(scx_brep::Region::is_solid),
        other => panic!("{p:?} is {other:?}"),
    }
}

/// The relative difference of `a` from `b`.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// SolidCraft's `offset_faces`: each face picked at a point moved by its distance (out of the
/// body when positive).
pub fn offset_at(b: &Brep, asks: &[([f64; 3], f64)]) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(q, d)| (face_at(b, q), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// SolidCraft's `thicken` of a sheet.
pub fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    with_cx(|cx| thicken(sheet, how, Join::Extend, cx)).map(|d| d.body)
}

/// SolidCraft's `patch_region`: the region of `outer` less `holes` in `f`'s plane, as a sheet.
pub fn patch_in(f: &Frame, outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, holes, cx.doc.resolution()).unwrap();
        scx_make::sheet(&[region], f, cx).unwrap().body
    })
}

/// SolidCraft's `reverse_faces`: the faces of `b` at the points `qs` turned over.
pub fn turned(b: &Brep, qs: &[[f64; 3]]) -> Brep {
    let faces: Vec<FaceId> = qs.iter().map(|&q| face_at(b, q)).collect();
    turned_ids(b, &faces)
}

/// The faces `faces` of `b` turned over.
pub fn turned_ids(b: &Brep, faces: &[FaceId]) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.turn_over(&doc, faces).unwrap();
    d.finish(&doc).unwrap().0
}

/// The least and greatest `axis` coordinate of `b`'s vertices.
pub fn span_of(b: &Brep, axis: usize) -> (f64, f64) {
    b.vertices()
        .map(|v| v.point().to_array()[axis])
        .fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)))
}

/// The counts of faces, edges and vertices.
pub fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The boundary area of `b`, to 1e-12 relative.
pub fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area of `b` within `tol` relative of `want`, the closed form up to its exact trims, and what
/// lies between them and the edges as stored: an area runs up to those (row PF7143).
pub fn near_to_edges(case: &str, b: &Brep, want: f64, tol: f64) {
    let between = scx_testkit::bodies::past_trims(b);
    assert!(between.abs() < 5e-6, "{case}: {between:e}");
    let finer = scx_testkit::bodies::past_trims_over(b, 16_000) - between;
    let most = 0.1 * tol * want;
    assert!(finer.abs() < most, "{case}: not settled, {finer:e}");
    near(case, area(b), want + between, tol);
}

/// `a` within `tol` relative of `b`.
pub fn near(case: &str, a: f64, b: f64, tol: f64) {
    assert!(rel(a, b) <= tol, "{case}: {a} vs {b} ({:e})", rel(a, b));
}

/// The faces of `b` with ids `faces` moved `d` along their normals (away from the material)
/// and joined: SolidCraft's `offset_surface`; at 0 its `copy_faces`.
pub fn offset_copy_ids(b: &Brep, faces: &[FaceId], d: f64) -> Brep {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| scx_offset::offset_sheets(b, &asks, 0.01, cx))
        .unwrap_or_else(|e| panic!("offset sheets {d}: {e:?}"))
        .done
        .body
}

/// The faces of `b` picked at the points `qs` (one face picked twice taken once), copied out
/// as a sheet: SolidCraft's `copy_faces`.
pub fn copy_faces(b: &Brep, qs: &[[f64; 3]]) -> Brep {
    offset_copy_ids(b, &faces_at(b, qs), 0.0)
}

/// The faces picked at `qs`, each once, in pick order.
pub fn faces_at(b: &Brep, qs: &[[f64; 3]]) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = Vec::new();
    for &q in qs {
        let f = face_at(b, q);
        if !faces.contains(&f) {
            faces.push(f);
        }
    }
    faces
}

/// Every face of `b`.
pub fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The plane through `o` with normal `n`, as a surface.
pub fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    let x = if n[0].abs() > 0.5 {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    Surface::Plane(Plane::new(frame(o, n, x)))
}

/// SolidCraft's `trim` of a sheet by the plane through `o` with normal `n`, keeping the piece
/// at `keep`.
pub fn trim_by_plane(b: &Brep, o: [f64; 3], n: [f64; 3], keep: [f64; 3]) -> Brep {
    let tool = with_cx(|cx| {
        scx_make::face(
            &plane(o, n),
            &Bound::Box(Extent2d::from_bounds(-500.0, -500.0, 500.0, 500.0).unwrap()),
            cx,
        )
        .unwrap()
        .body
    });
    with_cx(|cx| scx_boolean::trim(b, &tool, &[p3(keep)], cx))
        .unwrap_or_else(|e| panic!("trim: {e:?}"))
        .body
}

/// The solid `b` split by the plane through `o` with normal `n`: both sides in one body.
pub fn split_by_plane(b: &Brep, o: [f64; 3], n: [f64; 3]) -> Brep {
    let s = plane(o, n);
    with_cx(|cx| scx_boolean::split(b, &Tool::Surface(&s), cx))
        .unwrap_or_else(|e| panic!("split: {e:?}"))
        .done
        .body
}

/// The unit normal of the plane face picked at `q`, as its sheet face faces.
pub fn plane_normal(b: &Brep, q: [f64; 3]) -> [f64; 3] {
    let f = face_at(b, q);
    match b.face(f).unwrap().surface() {
        Surface::Plane(p) => p.frame().z().as_vec().to_array(),
        other => panic!("{q:?} is on {other:?}"),
    }
}

/// The box of the points reached on `b`'s faces (not grown).
pub fn reach_box(b: &Brep) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for f in b.faces() {
        let t = with_cx(|cx| tight_boxes(b, Entity::Face(f.id()), cx))
            .unwrap()
            .inner;
        let (a, c) = (t.min().to_array(), t.max().to_array());
        for k in 0..3 {
            lo[k] = lo[k].min(a[k]);
            hi[k] = hi[k].max(c[k]);
        }
    }
    (lo, hi)
}

/// The centre of mass of `b`'s volume.
pub fn centroid(b: &Brep) -> [f64; 3] {
    let m = mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.about + m.first / m.volume).to_array()
}

mod barrel;
mod blocks;
mod history;
mod sheets;
mod spline_turn;
mod split_round;
mod surface_offset;
