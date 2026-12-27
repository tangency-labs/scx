// Written for solidcorex. Apache-2.0.
//! What the SolidCraft test ports (`sc_*.rs`, row PF3018) share: the app's primitives as scx
//! makers, its edge picks (a point on the edge) and tangent chain, its fillet and chamfer as
//! [`blend`] asks, and the volume and check its tests read.
//!
//! SolidCraft's primitives put a cylinder's seam 0.6131 rad from its frame's x axis (its
//! `SEAM_ANGLE`); [`cylinder`] does the same, so a seam test picks the same pieces.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, WallFoot, blend, blend_with,
};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

pub mod b3;
pub mod b4;

pub use scx_blend::Chamfer;

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis (its kernel's
/// `SEAM_ANGLE`).
pub const SEAM_ANGLE: f64 = 0.6131;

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

/// SolidCraft's `solid.box`: the box from `corner`, `size` along x, y and z.
pub fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let f = frame(corner, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        scx_make::block(&f, [mm(size[0]), mm(size[1]), mm(size[2])], cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's `solid.cylinder`: radius `r` from `base` along `axis` (a unit axis of the
/// world) by `h`, its seam [`SEAM_ANGLE`] from the axis's frame x (world x, or world y for
/// an x axis), as SolidCraft's primitives put it.
pub fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x0 = if axis[0].abs() > 0.5 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let z = Vec3::new(axis[0], axis[1], axis[2]);
    let y0 = z.cross(x0);
    let x = x0 * fmath::cos(SEAM_ANGLE) + y0 * fmath::sin(SEAM_ANGLE);
    let f = Frame::new(p3(base), z, x).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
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

/// The rectangle with corners `a` and `b`, counter-clockwise.
pub fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Segment> {
    polygon(&[[a[0], a[1]], [b[0], a[1]], [b[0], b[1]], [a[0], b[1]]])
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
pub fn extrude_xy(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, z0: f64, z1: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    extrude_in(&f, outer, holes, z0, z1)
}

/// The region in `f`'s plane revolved a whole turn about `f`'s y axis.
pub fn revolve_in(f: &Frame, outer: Vec<Segment>) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, f, Turn::Full, cx).unwrap().body
    })
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

pub fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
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

/// The edges a SolidCraft pick at `q` chooses among: the part's edges (a seam, one face on
/// both sides, left out) when one of them passes through `q`, else every edge. A pick where
/// a seam ends on a rim is the rim's whatever the edges' order (PF4812: the pin's order puts
/// a cylinder's seam first), and a pick on a seam alone is the seam's.
pub fn pick_edges(b: &Brep, q: Point3) -> Vec<EdgeId> {
    let part: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let mut fs = e.fins().map(|f| f.face);
            fs.next().is_none_or(|f0| fs.any(|f| f != f0))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let on_part =
        scx_bodyq::closest_to_point(b, &[], &part, q, &mut Budget::unlimited(), &Stop::new())
            .ok()
            .flatten()
            .is_some_and(|near| near.distance.mm() < 1e-6);
    if on_part {
        part
    } else {
        b.edges().map(scx_brep::Edge::id).collect()
    }
}

/// The edge of `b` a SolidCraft pick at `p` names: the one passing nearest it, which must be
/// within 1e-3 (a pick on the edge, given to a few digits).
pub fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = p3(p);
    // a seam (one face on both sides) is no edge of the part to SolidCraft's picks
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

/// The vertex of `b` at `p`.
pub fn vertex_at(b: &Brep, p: [f64; 3]) -> scx_brep::VertexId {
    b.vertices()
        .find(|v| (v.point() - p3(p)).length() < 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {p:?}"))
        .id()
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
    let c = tangent_edge_chain(
        b,
        picks,
        &[],
        angles,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    c.edges
}

/// A blend of `edges` by `size` with `section`.
pub fn blended(
    b: &Brep,
    edges: &[EdgeId],
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

/// A blend of `edges` by `size` with `section`, its band cut under a wall's foot it reaches
/// ([`WallFoot::CutUnder`], row `PF5612`).
pub fn blended_cut_under(
    b: &Brep,
    edges: &[EdgeId],
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        wall_foot: WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx).map(|d| d.done.body))
}

/// A blend of `edges` by `size` with `section`, rolled past the far edge of a face narrower than it
/// ([`EdgeOverflow::RollPast`]): where that edge is a wall's foot, it stops on the wall carried down.
pub fn blended_past(
    b: &Brep,
    edges: &[EdgeId],
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx).map(|d| d.done.body))
}

/// [`round`] cut under a wall's foot ([`WallFoot::CutUnder`]).
pub fn round_cut_under(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    blended_cut_under(b, edges, Size::Radius(mm(r)), Section::Circle)
}

/// [`chamfer`] cut under a wall's foot ([`WallFoot::CutUnder`]).
pub fn chamfer_cut_under(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, InsertError> {
    blended_cut_under(
        b,
        edges,
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

/// SolidCraft's `solid.fillet` of `edges` (no tangent chain) at radius `r`.
pub fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    blended(b, edges, Size::Radius(mm(r)), Section::Circle)
}

/// `edges` blended, their far edges kept where they can be, asked for by name.
pub fn blended_keeping(
    b: &Brep,
    edges: &[EdgeId],
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &opts, cx).map(|d| d.done.body))
}

/// SolidCraft's `solid.chamfer` of `edges` (no tangent chain), equal distance `d`, as
/// [`blended_keeping`].
pub fn chamfer(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    blended_keeping(b, edges, size, Section::Chord)
}

/// The fillet SolidCraft's default makes: the picks at `ps` with their tangent chain.
pub fn round_chain(b: &Brep, ps: &[[f64; 3]], r: f64) -> Result<Brep, InsertError> {
    let picks = edges_at(b, ps);
    round(b, &chain(b, &picks), r)
}

/// The chamfer SolidCraft's default makes: the picks at `ps` with their tangent chain.
pub fn chamfer_chain(b: &Brep, ps: &[[f64; 3]], d: f64) -> Result<Brep, InsertError> {
    let picks = edges_at(b, ps);
    chamfer(b, &chain(b, &picks), d)
}

/// The refusal of a blend that must not build; a body built is reported by its volume.
pub fn refused(r: Result<Brep, InsertError>) -> InsertError {
    match r {
        Ok(b) => panic!("built, volume {}", vol(&b)),
        Err(e) => e,
    }
}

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

/// How far off its volume `after` itself says it may be by the faces it has and `before` has not:
/// each one's area times the largest of the accuracies recorded on its edges and their uses and
/// the bound its own net states. A face with none counts for nothing, so a body that states no
/// bound states 0.
pub fn stated(before: &Brep, after: &Brep) -> f64 {
    after
        .faces()
        .filter(|f| before.face(f.id()).is_none())
        .map(|f| {
            let far = f
                .uses()
                .flat_map(|u| [u.edge().accuracy(), u.bound()])
                .flatten()
                .filter_map(scx_num::cert::Recorded::stated)
                .fold(0.0, |m: f64, a| m.max(a.length().mm()));
            let net = match f.surface() {
                Surface::Procedural(p) => match p.definition() {
                    Definition::Blend(b) => {
                        let net = b.base();
                        net.bound().or_else(|| net.sampled()).unwrap_or(0.0)
                    }
                    _ => 0.0,
                },
                _ => 0.0,
            };
            let far = far.max(net);
            let area = scx_mass::face_area(
                f,
                RelAccuracy::new(1e-6).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            far * area.unwrap().value
        })
        .sum()
}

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

pub fn face_area(f: scx_brep::Face<'_>) -> f64 {
    scx_mass::face_area(
        f,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body is one solid under the full check (SolidCraft's `validity().is_empty()` and
/// `closed`).
pub fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// The relative difference of `a` from `b`.
pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

pub mod b5;

pub fn common(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Intersect, cx).unwrap().body)
}

/// The point on the three planes `(n, d)`, `n . p = d`, by Cramer's rule.
fn meet(planes: [(Vec3, f64); 3]) -> Point3 {
    let [(a, da), (b, db), (c, dc)] = planes;
    let det = a.dot(b.cross(c));
    let p = (b.cross(c) * da + c.cross(a) * db + a.cross(b) * dc) * (1.0 / det);
    Point3::new(p.x, p.y, p.z)
}

/// A vertex chamfer cut's tool as a body: the tetrahedron of its four half-spaces, each
/// face's ring turned so its normal is the half-space's outward one.
pub fn vertex_cut_tool(c: &scx_blend::VertexCut) -> Brep {
    let planes: Vec<(Vec3, f64)> = c.tool.iter().map(|(n, d)| (**n, *d)).collect();
    // corner j lies on every plane but j
    let corners: Vec<Point3> = (0..4)
        .map(|j| {
            let o: Vec<(Vec3, f64)> = (0..4).filter(|&i| i != j).map(|i| planes[i]).collect();
            meet([o[0], o[1], o[2]])
        })
        .collect();
    let rings: Vec<Vec<usize>> = (0..4)
        .map(|i| {
            let mut r: Vec<usize> = (0..4).filter(|&j| j != i).collect();
            let n = (corners[r[1]] - corners[r[0]]).cross(corners[r[2]] - corners[r[0]]);
            if n.dot(planes[i].0) < 0.0 {
                r.swap(1, 2);
            }
            r
        })
        .collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

/// Where `p` lies against `b`: inside the solid, outside it, or on its boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Where {
    Inside,
    Outside,
    On,
}

pub fn classify(b: &Brep, p: [f64; 3]) -> Where {
    match scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::On(_) => Where::On,
        scx_bodyq::PointClass::In(r) if r == b.outside().id() => Where::Outside,
        _ => Where::Inside,
    }
}

/// The arc of radius `r` about `c` from the angle `start` turning by `sweep` (radians,
/// counter-clockwise when positive): SolidCraft's `Seg2::Arc`.
pub fn arc(c: [f64; 2], r: f64, start: f64, sweep: f64) -> Segment {
    let at = |a: f64| p2(c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a));
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(p2(c[0], c[1]), at(start), at(start + sweep), sense)
}

/// The straight segment from `a` to `b`: SolidCraft's `Seg2::Line`.
pub fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

/// The points of `b`'s mesh at chord `chord`: each lies on one of its faces.
pub fn mesh_points(b: &Brep, chord: f64) -> Vec<Point3> {
    let spec = scx_tess::TessSpec::new(mm(chord), b.resolution()).unwrap();
    scx_tess::tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .positions
}

/// What a chamfer or a round of size `d` along a block's edge would take from inside a boss's own
/// sides carried on below its foot (row `PF6778`): at each depth `t` below the top the blend takes
/// `y` from 0 to its line there, and `area(t, y)` is the boss's section inside that. Simpson's rule
/// over the angle `t = d (1 - cos s)`, in which the round's line is smooth. It ends at the first depth
/// that leaves nothing: what the sides would hold further down, out of the blend again, is joined to
/// the boss nowhere and goes (row `PF9565`). Where the sides only touch the blend that depth is a single
/// one, which the rule's own depths can step over: [`kept_to`] is given it.
pub fn kept_below(rolled: bool, d: f64, area: impl Fn(f64, f64) -> f64) -> f64 {
    let none = |a: &f64| *a <= 1e-10;
    let (steps, h) = kept_steps(rolled, d, d, area);
    let kept = steps.skip_while(none).take_while(|a| !none(a));
    kept.sum::<f64>() * h
}

/// [`kept_below`] down to the depth `end`, worked out by the caller.
pub fn kept_to(rolled: bool, d: f64, end: f64, area: impl Fn(f64, f64) -> f64) -> f64 {
    let (steps, h) = kept_steps(rolled, d, end, area);
    steps.sum::<f64>() * h
}

/// The rule's steps down to `end`, and what each is to be scaled by.
fn kept_steps(
    rolled: bool,
    d: f64,
    end: f64,
    area: impl Fn(f64, f64) -> f64,
) -> (impl Iterator<Item = f64>, f64) {
    let n = 40_000_u32;
    let h = fmath::acos((1.0 - end / d).clamp(0.0, 1.0)) / f64::from(n);
    let at = move |i: u32| {
        let s = h * f64::from(i);
        let (sin, cos) = (fmath::sin(s), fmath::cos(s));
        let y = if rolled { d * (1.0 - sin) } else { d * cos };
        d * sin * area(d * (1.0 - cos), y)
    };
    let steps = (0..n / 2).map(move |i| at(2 * i) + 4.0 * at(2 * i + 1) + at(2 * i + 2));
    (steps, h / 3.0)
}

/// The area of the ellipse about `y = c`, of half widths `a` along the edge and `b` across it, with
/// `y` from 0 to `to`.
pub fn ellipse_within(c: f64, [a, b]: [f64; 2], to: f64) -> f64 {
    let below = |y: f64| {
        let u = ((y - c) / b).clamp(-1.0, 1.0);
        a * b * (u * (1.0 - u * u).sqrt() + fmath::asin(u))
    };
    (below(to) - below(0.0)).max(0.0)
}
