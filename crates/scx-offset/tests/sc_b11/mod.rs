// Written for solidcorex. Apache-2.0.
//! What the SolidCraft shell tests of batch B11 (row PF3018) share: the app's primitives as scx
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
use scx_bodyq::{ChainAngles, PointClass, classify_point, closest_to_point, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;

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

pub fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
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
        other => panic!("{p:?}: {other:?}"),
    }
}

/// The relative difference of `a` from `b`.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}
