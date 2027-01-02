// Written for solidcorex. Apache-2.0.
//! The README's pictures: a few bodies built with scx, meshed with `scx-tess` and drawn as
//! flat-shaded isometric SVGs (painter's order, two lights, the body's edges on top of the
//! faces they bound). Nothing here is a check; the pictures are reproducible from the
//! repository with
//!
//! ```text
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example render_svg -- [OUT_DIR]
//! ```
//!
//! `OUT_DIR` defaults to `docs/assets`. Each scene prints its face, triangle and edge counts.
//!
//! Before a picture is written its body must pass `scx_check::contract` (the full body
//! contract), and its volume by `scx_mass::volume` must agree with an independent figure: the
//! closed form where the part has one (to a relative 1e-6), and always the volume enclosed by
//! a fine `scx-tess` mesh (to a relative 2e-3, the mesh's chord error). A scene that fails
//! either is reported and not drawn.

// A command-line tool over fixed inputs: printing is its output.
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::disallowed_macros,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::missing_docs_in_private_items,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::float_cmp,
    missing_docs
)]

use scx_brep::op::PlainCx;
use std::cell::RefCell;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::pick_at;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, EntityKind, FaceId};
use scx_make::{Turn, block, cylinder, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_tess::{Mesh, TessSpec, tessellate};

type R<T> = Result<T, String>;

/// One logged modelling op: its label and how long the kernel call took.
type OpLog = Vec<(&'static str, Duration)>;

thread_local! {
    /// The modelling ops run on this thread since the last `take_ops`.
    static OPS: RefCell<OpLog> = const { RefCell::new(Vec::new()) };
}

/// Runs one modelling op `f` and logs its label and time. Only the kernel call is timed:
/// finding edges, placing cutters and the checks are outside it.
fn timed<T>(label: &'static str, f: impl FnOnce() -> T) -> T {
    let t0 = Instant::now();
    let out = f();
    let dt = t0.elapsed();
    OPS.with(|o| o.borrow_mut().push((label, dt)));
    out
}

fn take_ops() -> OpLog {
    OPS.with(|o| std::mem::take(&mut *o.borrow_mut()))
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .expect("frame")
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn bx(o: [f64; 3], size: [f64; 3], doc: Document) -> R<Brep> {
    timed("block", || {
        block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc))
    })
    .map(|m| m.body)
    .map_err(|e| format!("block: {e:?}"))
}

fn cyl(f: &Frame, r: f64, h: f64, doc: Document) -> R<Brep> {
    timed("cylinder", || {
        cylinder(f, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
    })
    .map(|m| m.body)
    .map_err(|e| format!("cylinder: {e:?}"))
}

/// Runs `f` with a fresh operation context on `doc`.
fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp, doc: Document) -> R<Brep> {
    with_cx(doc, |cx| timed("boolean", || boolean(a, b, o, cx)))
        .map(|d| d.body)
        .map_err(|e| format!("boolean {o:?}: {e:?}"))
}

fn round(body: &Brep, edges: Vec<scx_brep::EdgeId>, r: f64, doc: Document) -> R<Brep> {
    blend_all(body, &[rounds(edges, r)], doc)
}

/// `body` with `edges` chamfered `c` back along both faces.
fn chamfer(body: &Brep, edges: Vec<scx_brep::EdgeId>, c: f64, doc: Document) -> R<Brep> {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(c))),
        section: Section::Chord,
    };
    blend_all(body, &[ask], doc)
}

/// A round of radius `r` on `edges`.
fn rounds(edges: Vec<scx_brep::EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// One `scx_blend::blend` call over every ask.
fn blend_all(body: &Brep, asks: &[BlendAsk], doc: Document) -> R<Brep> {
    with_cx(doc, |cx| timed("blend", || blend(body, asks, cx)))
        .map(|d| d.done.body)
        .map_err(|e| format!("blend: {e:?}"))
}

/// The edges of `body` whose start and end points satisfy `keep`.
fn edges_where(body: &Brep, keep: impl Fn([f64; 3], [f64; 3]) -> bool) -> Vec<scx_brep::EdgeId> {
    body.edges()
        .filter(|e| keep(p3(e.start().point()), p3(e.end().point())))
        .map(scx_brep::Edge::id)
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// Whether `p` lies on the circle of radius `r` about the z axis at height `z`.
fn on_ring(p: [f64; 3], r: f64, z: f64) -> bool {
    near(p[0].hypot(p[1]), r) && near(p[2], z)
}

/// The face of `body` nearest `p`.
fn face_at(body: &Brep, p: [f64; 3]) -> R<FaceId> {
    let q = [Point3::new(p[0], p[1], p[2])];
    let picked = pick_at(
        body,
        &q,
        EntityKind::Face,
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick: {e:?}"))?;
    match picked.first().and_then(|v| v.first()).map(|p| p.entity) {
        Some(Entity::Face(f)) => Ok(f),
        _ => Err("pick: no face".into()),
    }
}

/// A 60 x 40 x 25 block with all twelve edges rounded at 6: cylinder rounds and
/// sphere corners.
fn rounded_block(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [60.0, 40.0, 25.0], doc)?;
    let edges = b.edges().map(scx_brep::Edge::id).collect();
    round(&b, edges, 6.0, doc)
}

/// A 90 x 60 x 12 plate joined to a 16-radius boss, bored through, with four corner holes.
fn bracket(doc: Document) -> R<Brep> {
    let plate = bx([0.0; 3], [90.0, 60.0, 12.0], doc)?;
    let boss = cyl(&at([45.0, 30.0, 0.0]), 16.0, 36.0, doc)?;
    let mut body = op(&plate, &boss, BooleanOp::Union, doc)?;
    let bore = cyl(&at([45.0, 30.0, -5.0]), 9.0, 50.0, doc)?;
    body = op(&body, &bore, BooleanOp::Subtract, doc)?;
    for (x, y) in [(12.0, 12.0), (78.0, 12.0), (12.0, 48.0), (78.0, 48.0)] {
        let hole = cyl(&at([x, y, -5.0]), 5.0, 30.0, doc)?;
        body = op(&body, &hole, BooleanOp::Subtract, doc)?;
    }
    Ok(body)
}

/// A 60 x 40 x 30 block, its four upright edges rounded at 8, hollowed to a 2.5 wall with
/// the top open.
fn tray(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [60.0, 40.0, 30.0], doc)?;
    let upright: Vec<_> = b
        .edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    let rounded = round(&b, upright, 8.0, doc)?;
    let top = face_at(&rounded, [30.0, 20.0, 30.0])?;
    with_cx(doc, |cx| {
        timed("shell", || {
            shell(&rounded, &[top], mm(-2.5), Join::Round, cx)
        })
    })
    .map(|d| d.body)
    .map_err(|e| format!("shell: {e:?}"))
}

/// The area and the distance of the centroid from the corner (along each leg) of the
/// material a radius-`f` round adds in a square concave corner, or removes from a convex one.
fn round_section(f: f64) -> (f64, f64) {
    (
        f * f * (1.0 - PI / 4.0),
        f * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    )
}

/// `∫∫ x dA` over the polygon `pts` (counter-clockwise): times `2π`, the volume it sweeps
/// about the y axis (Pappus).
fn polygon_x_moment(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let ([x0, y0], [x1, y1]) = (pts[i], pts[(i + 1) % n]);
            (x0 + x1) * (x0 * y1 - x1 * y0)
        })
        .sum::<f64>()
        / 6.0
}

/// The pulley's half-section, `(radius, height)`, counter-clockwise: hub, web and a rim
/// with a V groove.
const PULLEY: [[f64; 2]; 15] = [
    [8.0, 0.0],
    [16.0, 0.0],
    [16.0, 10.0],
    [34.0, 10.0],
    [34.0, 4.0],
    [40.0, 4.0],
    [40.0, 11.0],
    [36.0, 14.0],
    [40.0, 17.0],
    [40.0, 24.0],
    [34.0, 24.0],
    [34.0, 16.0],
    [16.0, 16.0],
    [16.0, 30.0],
    [8.0, 30.0],
];

/// A V-groove pulley. `scx_make::revolve` turns the half-section a whole turn about z;
/// `scx_blend::blend` chamfers the four circular edges where the web meets hub and rim 2
/// (each a cone); `scx_boolean::boolean` subtracts six radius-3.5 holes on a radius-25 bolt
/// circle through the web.
fn pulley(doc: Document) -> R<Brep> {
    let pts: Vec<Point2> = PULLEY.iter().map(|p| Point2::new(p[0], p[1])).collect();
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| format!("region: {e:?}"))?;
    let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turned = timed("revolve", || {
        revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
    })
    .map(|m| m.body)
    .map_err(|e| format!("revolve: {e:?}"))?;
    let web = edges_where(&turned, |p, q| {
        [(16.0, 10.0), (16.0, 16.0), (34.0, 10.0), (34.0, 16.0)]
            .iter()
            .any(|&(r, z)| on_ring(p, r, z) && on_ring(q, r, z))
    });
    let mut body = chamfer(&turned, web, 2.0, doc)?;
    for k in 0..6 {
        let a = f64::from(k) * PI / 3.0;
        let hole = cyl(&at([25.0 * a.cos(), 25.0 * a.sin(), -5.0]), 3.5, 40.0, doc)?;
        body = op(&body, &hole, BooleanOp::Subtract, doc)?;
    }
    Ok(body)
}

/// The pulley's volume: Pappus on the half-section and on each chamfer's triangle (area
/// `c²/2`, centroid `c/3` from the corner), less the holes.
fn pulley_volume() -> f64 {
    let (a, d) = (2.0, 2.0 / 3.0);
    let moment = polygon_x_moment(&PULLEY) + 2.0 * a * (16.0 + d) + 2.0 * a * (34.0 - d);
    2.0 * PI * moment - 6.0 * PI * 3.5 * 3.5 * 6.0
}

/// A machined housing from an 80 x 60 x 30 block. `scx_blend::blend` rounds its four
/// upright edges at 8; `scx_boolean::boolean` cuts a 44 x 32 x 14 pocket; `blend` rounds the
/// pocket's four upright (concave) edges at 6; `boolean` bores a radius-10 hole through the
/// pocket floor and four counterbored holes (radius 3.5 through, radius 6 for 6 deep).
fn housing(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [80.0, 60.0, 30.0], doc)?;
    let upright = |p: [f64; 3], q: [f64; 3]| near(p[0], q[0]) && near(p[1], q[1]);
    let outer = edges_where(&b, upright);
    let mut body = round(&b, outer, 8.0, doc)?;
    let pocket = bx([18.0, 14.0, 16.0], [44.0, 32.0, 20.0], doc)?;
    body = op(&body, &pocket, BooleanOp::Subtract, doc)?;
    let inner = edges_where(&body, |p, q| {
        upright(p, q)
            && (near(p[0], 18.0) || near(p[0], 62.0))
            && (near(p[1], 14.0) || near(p[1], 46.0))
    });
    body = round(&body, inner, 6.0, doc)?;
    let bore = cyl(&at([40.0, 30.0, -5.0]), 10.0, 30.0, doc)?;
    body = op(&body, &bore, BooleanOp::Subtract, doc)?;
    for (x, y) in [(9.0, 9.0), (71.0, 9.0), (9.0, 51.0), (71.0, 51.0)] {
        let hole = cyl(&at([x, y, -5.0]), 3.5, 40.0, doc)?;
        body = op(&body, &hole, BooleanOp::Subtract, doc)?;
        let cbore = cyl(&at([x, y, 24.0]), 6.0, 10.0, doc)?;
        body = op(&body, &cbore, BooleanOp::Subtract, doc)?;
    }
    Ok(body)
}

/// The housing's volume, every term a prism or a cylinder.
fn housing_volume() -> f64 {
    let (a8, _) = round_section(8.0);
    let (a6, _) = round_section(6.0);
    let pocket = 44.0 * 32.0 * 14.0 - 4.0 * a6 * 14.0;
    let hole = PI * 3.5 * 3.5 * 30.0 + PI * (36.0 - 3.5 * 3.5) * 6.0;
    80.0 * 60.0 * 30.0 - 4.0 * a8 * 30.0 - pocket - PI * 100.0 * 16.0 - 4.0 * hole
}

/// An enclosure. `scx_make::block` 70 x 50 x 30; `scx_blend::blend` rounds its four upright
/// edges at 8; `scx_offset::shell` hollows it to a 2.5 wall with the top open;
/// `scx_boolean::boolean` unites four radius-4 screw bosses and a 2 mm rib across the
/// floor; `blend` chamfers each boss's foot 1.5 (a cone); `boolean` drills each boss
/// radius 1.6, 14 deep.
fn enclosure(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [70.0, 50.0, 30.0], doc)?;
    let upright = edges_where(&b, |p, q| near(p[0], q[0]) && near(p[1], q[1]));
    let rounded = round(&b, upright, 8.0, doc)?;
    let top = face_at(&rounded, [35.0, 25.0, 30.0])?;
    let mut body = with_cx(doc, |cx| {
        timed("shell", || {
            shell(&rounded, &[top], mm(-2.5), Join::Round, cx)
        })
    })
    .map(|d| d.body)
    .map_err(|e| format!("shell: {e:?}"))?;
    for (x, y) in BOSSES {
        let boss = cyl(&at([x, y, 1.0]), 4.0, 23.0, doc)?;
        body = op(&body, &boss, BooleanOp::Union, doc)?;
    }
    let rib = bx([1.0, 24.0, 1.0], [68.0, 2.0, 17.0], doc)?;
    body = op(&body, &rib, BooleanOp::Union, doc)?;
    let feet = edges_where(&body, |p, q| {
        BOSSES.iter().any(|&(x, y)| {
            on_ring([p[0] - x, p[1] - y, p[2]], 4.0, 2.5)
                && on_ring([q[0] - x, q[1] - y, q[2]], 4.0, 2.5)
        })
    });
    body = chamfer(&body, feet, 1.5, doc)?;
    for (x, y) in BOSSES {
        let hole = cyl(&at([x, y, 10.0]), 1.6, 20.0, doc)?;
        body = op(&body, &hole, BooleanOp::Subtract, doc)?;
    }
    Ok(body)
}

/// The enclosure's bosses, clear of the walls and the rib.
const BOSSES: [(f64, f64); 4] = [(14.0, 13.0), (56.0, 13.0), (14.0, 37.0), (56.0, 37.0)];

/// The enclosure's volume: the rounded block less its rounded cavity, plus the bosses, the
/// rib inside the cavity and each foot's chamfer (Pappus), less the drillings.
fn enclosure_volume() -> f64 {
    let rounded_box = |w: f64, d: f64, h: f64, r: f64| (w * d - 4.0 * round_section(r).0) * h;
    let (a, c) = (1.5 * 1.5 / 2.0, 0.5);
    rounded_box(70.0, 50.0, 30.0, 8.0) - rounded_box(65.0, 45.0, 27.5, 5.5)
        + 4.0 * PI * 16.0 * 21.5
        + 65.0 * 2.0 * 15.5
        + 4.0 * 2.0 * PI * (4.0 + c) * a
        - 4.0 * PI * 1.6 * 1.6 * 14.0
}

fn p3(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// One thing to paint: a filled triangle or an edge segment, at its depth.
enum Item {
    Tri([[f64; 2]; 3], [u8; 3]),
    Seg([[f64; 2]; 2]),
}

/// The mesh drawn from `eye` (a direction towards the viewer) as an SVG of `width` pixels.
/// A coarse depth buffer, one cell per pixel: the nearest depth drawn there (larger is nearer).
struct Zbuf {
    w: usize,
    h: usize,
    z: Vec<f64>,
}

impl Zbuf {
    fn new(w: f64, h: f64) -> Self {
        let (w, h) = (w as usize + 1, h as usize + 1);
        Self {
            w,
            h,
            z: vec![f64::NEG_INFINITY; w * h],
        }
    }

    /// Whether depth `d` at `(x, y)` is within `eps` of the nearest surface drawn around it.
    fn visible(&self, x: f64, y: f64, d: f64, eps: f64) -> bool {
        let (cx, cy) = (x as usize, y as usize);
        let mut near = f64::NEG_INFINITY;
        for j in cy.saturating_sub(1)..=(cy + 1).min(self.h - 1) {
            for i in cx.saturating_sub(1)..=(cx + 1).min(self.w - 1) {
                near = near.max(self.z[j * self.w + i]);
            }
        }
        d + eps >= near
    }
}

/// Rasterises one screen triangle `[x, y, depth]` into the buffer.
fn zfill(zb: &mut Zbuf, t: [[f64; 3]; 3]) {
    let [a, b, c] = t;
    let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if area.abs() < 1e-12 {
        return;
    }
    let x0 = a[0].min(b[0]).min(c[0]).floor().max(0.0) as usize;
    let y0 = a[1].min(b[1]).min(c[1]).floor().max(0.0) as usize;
    let x1 = (a[0].max(b[0]).max(c[0]).ceil() as usize).min(zb.w - 1);
    let y1 = (a[1].max(b[1]).max(c[1]).ceil() as usize).min(zb.h - 1);
    for y in y0..=y1 {
        for x in x0..=x1 {
            let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
            let w1 = ((px - a[0]) * (c[1] - a[1]) - (py - a[1]) * (c[0] - a[0])) / area;
            let w2 = ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0])) / area;
            let w0 = 1.0 - w1 - w2;
            if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 {
                let d = w0 * a[2] + w1 * b[2] + w2 * c[2];
                let z = &mut zb.z[y * zb.w + x];
                *z = z.max(d);
            }
        }
    }
}

fn svg(mesh: &Mesh, eye: [f64; 3], width: f64) -> String {
    let e = unit(eye);
    let right = unit(cross([0.0, 0.0, 1.0], e));
    let up = cross(e, right);
    let proj = |p: [f64; 3]| [dot(p, right), -dot(p, up), dot(p, e)];
    let pts: Vec<[f64; 3]> = mesh.positions.iter().map(|&p| proj(p3(p))).collect();
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for p in &pts {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let pad = 0.04 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let s = width / (hi[0] - lo[0] + 2.0 * pad);
    let height = ((hi[1] - lo[1] + 2.0 * pad) * s).ceil();
    let xy = |p: [f64; 3]| [(p[0] - lo[0] + pad) * s, (p[1] - lo[1] + pad) * s];
    let key = unit([0.5, -0.25, 0.83]);
    let base = [0.42, 0.56, 0.78];
    let span = hi[0] - lo[0];
    let split = 0.1 * span;
    let mut items: Vec<(f64, Item)> = Vec::new();
    let mut zbuf = Zbuf::new(width, height);
    for (t, ns) in mesh.triangles.iter().zip(&mesh.normals) {
        let [a, b, c] = t.map(|i| p3(mesh.positions[i as usize]));
        let g = cross(sub(b, a), sub(c, a));
        if dot(g, e) <= 0.0 {
            continue;
        }
        let n = unit(
            ns.iter()
                .fold([0.0; 3], |m, v| [m[0] + v.x, m[1] + v.y, m[2] + v.z]),
        );
        let n = if dot(n, g) < 0.0 { unit(g) } else { n };
        let lum = 0.3 + 0.75 * dot(n, key).max(0.0);
        let spec = dot(unit([key[0] + e[0], key[1] + e[1], key[2] + e[2]]), n)
            .max(0.0)
            .powi(40)
            * 0.35;
        let rgb = base.map(|c| (((c * lum + spec).min(1.0)) * 255.0).round() as u8);
        let q3 = t.map(|i| pts[i as usize]);
        zfill(
            &mut zbuf,
            q3.map(|p| {
                let [x, y] = xy(p);
                [x, y, p[2]]
            }),
        );
        let mut stack = vec![q3];
        while let Some(q) = stack.pop() {
            // Painter's order needs pieces small against the body: split at the longest edge.
            let len = |i: usize, j: usize| (0..3).map(|k| (q[i][k] - q[j][k]).powi(2)).sum::<f64>();
            let ls = [len(0, 1), len(1, 2), len(2, 0)];
            let m = (0..3).fold(0, |m, k| if ls[k] > ls[m] { k } else { m });
            if ls[m] > split * split {
                let (i, j, o) = (m, (m + 1) % 3, (m + 2) % 3);
                let h = [0, 1, 2].map(|k| (q[i][k] + q[j][k]) / 2.0);
                stack.push([q[i], h, q[o]]);
                stack.push([h, q[j], q[o]]);
                continue;
            }
            let depth = (q[0][2] + q[1][2] + q[2][2]) / 3.0;
            items.push((depth, Item::Tri(q.map(xy), rgb)));
        }
    }
    for ed in &mesh.edges {
        for w in ed.points.windows(2) {
            let (a, b) = (pts[w[0] as usize], pts[w[1] as usize]);
            let len = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
            // Short pieces, like the triangles, so each sorts against what hides it.
            let n = (len / (0.25 * split)).ceil().max(1.0);
            let lerp = |s: f64| [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * s);
            for k in 0..n as u32 {
                let (p, q) = (lerp(f64::from(k) / n), lerp(f64::from(k + 1) / n));
                let m = [0, 1, 2].map(|k| (p[k] + q[k]) / 2.0);
                let [x, y] = xy(m);
                if zbuf.visible(x, y, m[2], 0.01 * span) {
                    items.push((f64::INFINITY, Item::Seg([xy(p), xy(q)])));
                }
            }
        }
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Coordinates in tenths of a pixel, written as integers: small files, same picture.
    let mut out = String::new();
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {:.0} {:.0}\"><g stroke-width=\"10\" stroke-linejoin=\"round\" stroke-linecap=\"round\">",
        width * 10.0,
        height * 10.0
    );
    for (_, it) in &items {
        match it {
            Item::Tri(q, [r, g, b]) => {
                let _ = writeln!(
                    out,
                    "<path d=\"M{:.0} {:.0}L{:.0} {:.0}L{:.0} {:.0}z\" fill=\"#{r:02x}{g:02x}{b:02x}\" stroke=\"#{r:02x}{g:02x}{b:02x}\"/>",
                    q[0][0] * 10.0,
                    q[0][1] * 10.0,
                    q[1][0] * 10.0,
                    q[1][1] * 10.0,
                    q[2][0] * 10.0,
                    q[2][1] * 10.0
                );
            }
            Item::Seg(q) => {
                let _ = writeln!(
                    out,
                    "<path d=\"M{:.0} {:.0}L{:.0} {:.0}\" stroke=\"#1d2735\" stroke-width=\"13\"/>",
                    q[0][0] * 10.0,
                    q[0][1] * 10.0,
                    q[1][0] * 10.0,
                    q[1][1] * 10.0
                );
            }
        }
    }
    out.push_str("</g></svg>\n");
    out
}

/// A picture: its file name, the body, the direction to the eye, the chord and the turning
/// bound for the mesh drawn, and the body's volume in closed form where it has one.
type Scene = (
    &'static str,
    fn(Document) -> R<Brep>,
    [f64; 3],
    [f64; 2],
    Option<fn() -> f64>,
);

/// The volume the closed mesh encloses (divergence theorem over its outward triangles).
fn mesh_volume(mesh: &Mesh) -> f64 {
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| p3(mesh.positions[i as usize]));
            dot(a, cross(b, c))
        })
        .sum::<f64>()
        / 6.0
}

/// Proves `body` keeps the contract and checks its volume against the closed form (when
/// given) and a fine mesh's; the line to print, or why the body may not be shown.
fn verify(body: &Brep, closed: Option<f64>, doc: Document) -> R<String> {
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, scx_check::Contacts::Refused)
        .map_err(|e| format!("contract: {e:?}"))?;
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(body, acc, &mut scratch, &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("volume: {e:?}"))?
        .value;
    let spec = TessSpec::new(mm(0.02), doc.resolution())
        .and_then(|s| s.with_angle(0.05))
        .unwrap();
    let fine = tessellate(body, &spec, &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("tessellate: {e:?}"))?;
    let vm = mesh_volume(&fine);
    let rel = |x: f64| (v - x).abs() / x.abs();
    let mut line = format!(
        "contract ok, volume {v:.3} mm3, mesh {vm:.3} ({:.1e})",
        rel(vm)
    );
    if rel(vm) > 2e-3 {
        return Err(format!("volume {v} against mesh {vm}"));
    }
    if let Some(c) = closed {
        let _ = write!(line, ", closed form {c:.3} ({:.1e})", rel(c));
        if rel(c) > 1e-6 {
            return Err(format!("volume {v} against closed form {c}"));
        }
    }
    Ok(line)
}

/// How long a scene's modelling ops took to build it.
struct Timing {
    /// Median over the runs of the summed op times.
    total: Duration,
    /// Number of timed runs.
    runs: usize,
    /// Number of modelling ops in one build.
    ops: usize,
    /// The op with the largest median time: its position, label and median.
    slowest: (usize, &'static str, Duration),
}

/// Median of `v` (sorted in place).
fn median(v: &mut [Duration]) -> Duration {
    v.sort();
    v[v.len() / 2]
}

/// Builds the scene again and again (the warm-up run, whose ops are `first`, is not
/// counted) and takes the median of the summed op times, and of each op's time. The runs
/// are at least `MIN_RUNS` and fill about `BUDGET`, so a fast scene gets many runs.
fn time_build(build: fn(Document) -> R<Brep>, doc: Document, first: &OpLog) -> Timing {
    const MIN_RUNS: usize = 5;
    const MAX_RUNS: usize = 501;
    const BUDGET: Duration = Duration::from_secs(2);
    let one: Duration = first.iter().map(|o| o.1).sum();
    let runs = (BUDGET.as_secs_f64() / one.as_secs_f64().max(1e-6)).ceil() as usize;
    let runs = (runs.clamp(MIN_RUNS, MAX_RUNS)) | 1;
    let mut totals = Vec::with_capacity(runs);
    let mut per_op: Vec<Vec<Duration>> = vec![Vec::new(); first.len()];
    for _ in 0..runs {
        let _ = take_ops();
        build(doc).expect("the warm-up build succeeded");
        let ops = take_ops();
        assert_eq!(ops.len(), first.len(), "every build runs the same ops");
        totals.push(ops.iter().map(|o| o.1).sum());
        for (slot, o) in per_op.iter_mut().zip(&ops) {
            slot.push(o.1);
        }
    }
    let mut slowest = (0, first[0].0, Duration::ZERO);
    for (i, v) in per_op.iter_mut().enumerate() {
        let m = median(v);
        if m > slowest.2 {
            slowest = (i, first[i].0, m);
        }
    }
    Timing {
        total: median(&mut totals),
        runs,
        ops: first.len(),
        slowest,
    }
}

/// Prints the per-scene table of build times.
fn print_timings(timings: &[(&str, Timing)]) {
    println!("\nbuild time (release, one thread, median of the runs after a warm-up, ops only):");
    println!(
        "{:<22} {:>10} {:>5} {:>5}  slowest op",
        "scene", "build", "ops", "runs"
    );
    for (name, t) in timings {
        let ms = |d: Duration| d.as_secs_f64() * 1e3;
        println!(
            "{name:<22} {:>7.2} ms {:>5} {:>5}  #{} {} {:.2} ms ({:.0}%)",
            ms(t.total),
            t.ops,
            t.runs,
            t.slowest.0 + 1,
            t.slowest.1,
            ms(t.slowest.2),
            100.0 * t.slowest.2.as_secs_f64() / t.total.as_secs_f64()
        );
    }
}

fn main() {
    let dir = std::env::args()
        .nth(1)
        .map_or_else(|| PathBuf::from("docs/assets"), PathBuf::from);
    std::fs::create_dir_all(&dir).unwrap();
    let doc = Document::default();
    let scenes: [Scene; 6] = [
        (
            "render-rounded-block",
            rounded_block,
            [1.0, -1.25, 0.95],
            [0.5, 0.2],
            None,
        ),
        (
            "render-bracket",
            bracket,
            [1.0, -1.4, 1.1],
            [0.4, 0.2],
            None,
        ),
        ("render-tray", tray, [1.0, -1.3, 1.5], [0.4, 0.2], None),
        (
            "render-housing",
            housing,
            [1.0, -1.3, 1.4],
            [0.4, 0.2],
            Some(housing_volume),
        ),
        (
            "render-pulley",
            pulley,
            [1.0, -1.3, 1.1],
            [0.4, 0.1],
            Some(pulley_volume),
        ),
        (
            "render-enclosure",
            enclosure,
            [1.0, -1.3, 1.5],
            [0.4, 0.3],
            Some(enclosure_volume),
        ),
    ];
    let mut timings = Vec::new();
    for (name, build, eye, [chord, angle], closed) in scenes {
        // The warm-up build is the body that is checked and drawn.
        let body = match build(doc) {
            Ok(b) => b,
            Err(e) => {
                eprintln!("{name}: {e}");
                continue;
            }
        };
        let timing = time_build(build, doc, &take_ops());
        let built = timing.total.as_secs_f64();
        timings.push((name, timing));
        match verify(&body, closed.map(|f| f()), doc) {
            Ok(line) => println!("{name}: {line}"),
            Err(e) => {
                eprintln!("{name}: not drawn: {e}");
                continue;
            }
        }
        let spec = TessSpec::new(mm(chord), doc.resolution())
            .and_then(|s| s.with_angle(angle))
            .unwrap();
        let mesh = match tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("{name}: tessellate: {e:?}");
                continue;
            }
        };
        let text = svg(&mesh, eye, 720.0);
        let path = dir.join(format!("{name}.svg"));
        std::fs::write(&path, &text).unwrap();
        println!(
            "{name}: {} faces, {} edges, {} triangles, built in {:.1} ms, {} bytes",
            body.faces().count(),
            body.edges().count(),
            mesh.triangles.len(),
            built * 1e3,
            text.len()
        );
    }
    print_timings(&timings);
}
