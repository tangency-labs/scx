// Written for solidcorex. Apache-2.0.
//! The wall over a ledge that is narrower than the wall, beside a shell's opening (row `PF13047`): ribs, posts,
//! steps, pockets and bosses whose shells' volumes are worked out here from their sizes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId, Origin, UvSide};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box between two corners.
fn block(a: [f64; 3], b: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(b[i] - a[i]));
    with_cx(Proofs::Prove, |cx| scx_make::block(&at, size, cx))
        .unwrap()
        .body
}

/// A post along z with its seam at the angle `seam` from x.
fn post(c: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    let at = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, x).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(r), mm(h), cx)
    })
    .unwrap()
    .body
}

fn section(p: &[[f64; 2]]) -> Region {
    let to = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let ring = (0..p.len())
        .map(|i| Segment::line(to(p[i]), to(p[(i + 1) % p.len()])))
        .collect();
    Region::new(ring, vec![], Document::default().resolution()).unwrap()
}

/// The prism over a section in x and z, counterclockwise with x to the right, over a stretch of y.
fn prism(p: &[[f64; 2]], y: [f64; 2]) -> Brep {
    let r = section(p);
    let at = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&r, &at, Span::new(mm(-y[1]), mm(-y[0])), cx)
    })
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, o, cx))
        .unwrap()
        .body
}

/// The face that holds `p` inside it.
fn face_at(b: &Brep, p: [f64; 3]) -> FaceId {
    let p = Point3::new(p[0], p[1], p[2]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    b.faces()
        .find(|f| {
            let foot = f.surface().invert(p, None, None, &mut budget, &stop);
            let foot = foot.unwrap().into_foot();
            foot.distance < 1e-9 && f.contains_uv(foot.at) == Some(UvSide::Inside)
        })
        .expect("a face there")
        .id()
}

/// `b` with every face on the net of its surface, every id kept.
fn on_nets(b: &Brep) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut s,
        &mut n,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A part, points on the faces to open, and the volume its shell should have by hand.
struct Case {
    name: String,
    body: Brep,
    open: Vec<[f64; 3]>,
    wall: f64,
    want: f64,
}

/// The base every rib stands on: 30 x 24 x 8, whose hollow is 30 - 2w by 24 - 2w by 8 - 2w.
fn base() -> Brep {
    block([0.0; 3], [30.0, 24.0, 8.0])
}

fn base_hollow(w: f64) -> f64 {
    (30.0 - 2.0 * w) * (24.0 - 2.0 * w) * (8.0 - 2.0 * w)
}

/// The area over `z` of what lies right of both lines `x = a + k z` and `x = c + m z` and left of
/// `x = far`, both read from the lower end of the stretch `h` high.
fn right_of([a, k]: [f64; 2], [c, m]: [f64; 2], far: f64, h: f64) -> f64 {
    let gap = |z: f64| (a + k * z) - (c + m * z);
    let meet = -gap(0.0) / (k - m);
    let cuts = if meet > 0.0 && meet < h {
        vec![0.0, meet, h]
    } else {
        vec![0.0, h]
    };
    let left = |z: f64| (a + k * z).max(c + m * z);
    cuts.windows(2)
        .map(|z| (z[1] - z[0]) * (far - 0.5 * (left(z[0]) + left(z[1]))))
        .sum()
}

/// The rib 5 x 18 x 6, its outer side `s` in from the base's and leaning by `k`; the base's side leaning
/// by `m`, `s` being measured along the base's top.
fn rib(s: f64, w: f64, k: f64, m: f64) -> Case {
    let foot = s + 8.0 * m;
    let base = if m == 0.0 {
        base()
    } else {
        prism(
            &[[0.0, 0.0], [30.0, 0.0], [30.0, 8.0], [8.0 * m, 8.0]],
            [0.0, 24.0],
        )
    };
    let part = prism(
        &[
            [foot, 8.0],
            [foot + 5.0, 8.0],
            [foot + 5.0, 14.0],
            [foot + 6.0 * k, 14.0],
        ],
        [3.0, 21.0],
    );
    let body = op(&base, &part, BooleanOp::Union);
    // the base's side moved in, at the height z: m z + g
    let g = w * hypot(1.0, m);
    let wide = 24.0 - 2.0 * w;
    let long = 18.0 - 2.0 * w;
    let none = [-1e6, 0.0];
    let hollow = wide * right_of([m * w + g, m], none, 30.0 - w, 8.0 - 2.0 * w)
        + long * right_of([foot, k], none, foot + 5.0 - w, 6.0 - w)
        + long * right_of([foot - k * w, k], [m * (8.0 - w) + g, m], foot + 5.0 - w, w);
    Case {
        name: format!("rib s {s} w {w} lean {k} side {m}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[foot + 3.0 * k, 12.0, 11.0]],
        wall: w,
    }
}

/// A rib between the base's top's `x` 12 and a side that runs from `s` at y 3 to `s + 2.5` at y 21, which is open.
fn askew(s: f64, w: f64) -> Case {
    askew_by(s, w, 2.5 / 18.0)
}

/// The same with a side that runs from `s` at y 3 by `k` in for each unit along y.
fn askew_by(s: f64, w: f64, k: f64) -> Case {
    let part = [[s, 3.0], [12.0, 3.0], [12.0, 21.0], [s + 18.0 * k, 21.0]];
    let body = op(&base(), &upright(&part, 8.0, 14.0), BooleanOp::Union);
    let (line, long) = ([s + k * w, k], 18.0 - 2.0 * w);
    let none = [-1e6, 0.0];
    let hollow = base_hollow(w)
        + right_of(line, none, 12.0 - w, long) * (6.0 - w)
        + right_of(line, [w, 0.0], 12.0 - w, long) * w;
    Case {
        name: format!("askew s {s} w {w} by {k}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[s + 9.0 * k, 12.0, 11.0]],
        wall: w,
    }
}

/// The prism over a section in x and y, counterclockwise, between two heights.
fn upright(p: &[[f64; 2]], lo: f64, hi: f64) -> Brep {
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&section(p), &at, Span::new(mm(lo), mm(hi)), cx)
    })
    .unwrap()
    .body
}

/// The rib 5 x 18 x 6 at `s` with a buttress over it, y 9 to 15 and 18 high, flush with the base's side. It parts
/// the rib's side in two, and the one before it is open: the ledge under the opening and the buttress's side
/// behind it are both `s` wide and meet.
fn buttress(s: f64, w: f64) -> Case {
    let body = op(
        &base(),
        &block([s, 3.0, 8.0], [s + 5.0, 21.0, 14.0]),
        BooleanOp::Union,
    );
    let body = op(
        &body,
        &block([0.0, 9.0, 8.0], [s + 5.0, 15.0, 18.0]),
        BooleanOp::Union,
    );
    let far = s + 5.0 - w;
    // beside the buttress's side the base's wall stands up to that side, w deep; behind the closed part of
    // the rib's side it is that part's own wall
    let rest = w * (far - w) + (6.0 - 2.0 * w) * (far - w) + 6.0 * (far - s - w);
    let hollow = base_hollow(w)
        + w * ((6.0 - w) * (far - s.max(w)) + rest)
        + (6.0 - w) * ((6.0 - w) * (far - s) + rest)
        + 4.0 * (6.0 - 2.0 * w) * (far - w);
    Case {
        name: format!("buttress s {s} w {w}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[s, 6.0, 11.0]],
        wall: w,
    }
}

/// A post of radius 4, its wall `s` in from the base's side, open at its wall.
fn round(s: f64, w: f64) -> Case {
    round_from(s, w, 0.0)
}

fn round_from(s: f64, w: f64, seam: f64) -> Case {
    let r = 4.0;
    let body = op(
        &base(),
        &post([s + r, 12.0, 8.0], r, 6.0, seam),
        BooleanOp::Union,
    );
    let d = r + s - w;
    let cut = if d < r {
        r * r * acos(d / r) - d * (r * r - d * d).sqrt()
    } else {
        0.0
    };
    let disc = PI * r * r;
    Case {
        name: format!("post s {s} w {w}"),
        want: vol(&body) - base_hollow(w) - disc * (6.0 - w) - (disc - cut) * w,
        body,
        // clear of every seam asked
        open: vec![[s + r + r * cos(0.3), 12.0 + r * sin(0.3), 11.0]],
        wall: w,
    }
}

/// A rib between `lo` and `hi` in plan, 6 high, open at those of its sides `x lo`, `y lo`, `y hi`.
fn plan(name: &str, lo: [f64; 2], hi: [f64; 2], opens: [bool; 3], w: f64) -> Case {
    let body = op(
        &base(),
        &block([lo[0], lo[1], 8.0], [hi[0], hi[1], 14.0]),
        BooleanOp::Union,
    );
    let stays = |open: bool| if open { 0.0 } else { w };
    let (x0, x1) = (lo[0] + stays(opens[0]), hi[0] - w);
    let (y0, y1) = (lo[1] + stays(opens[1]), hi[1] - stays(opens[2]));
    let mid = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let open = [
        [lo[0], mid[1], 11.0],
        [mid[0], lo[1], 11.0],
        [mid[0], hi[1], 11.0],
    ];
    let hollow = base_hollow(w)
        + (x1 - x0) * (y1 - y0) * (6.0 - w)
        + (x1 - x0.max(w)) * (y1.min(24.0 - w) - y0.max(w)) * w;
    Case {
        name: format!("{name} w {w}"),
        want: vol(&body) - hollow,
        body,
        open: (0..3).filter(|&i| opens[i]).map(|i| open[i]).collect(),
        wall: w,
    }
}

/// The area of a polygon, counter-clockwise.
fn area(p: &[[f64; 2]]) -> f64 {
    let next = p.iter().cycle().skip(1);
    0.5 * p
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
}

/// What of a convex polygon lies left of the line from `a` to `b`, `d` in from it.
fn left_of(p: &[[f64; 2]], a: [f64; 2], b: [f64; 2], d: f64) -> Vec<[f64; 2]> {
    let (x, y) = (b[0] - a[0], b[1] - a[1]);
    let long = hypot(x, y);
    let far = |q: [f64; 2]| (x * (q[1] - a[1]) - y * (q[0] - a[0])) / long - d;
    let mut out = Vec::new();
    for (&q, &r) in p.iter().zip(p.iter().cycle().skip(1)) {
        let (i, j) = (far(q), far(r));
        if i >= 0.0 {
            out.push(q);
        }
        if i * j < 0.0 {
            let t = i / (i - j);
            out.push([q[0] + t * (r[0] - q[0]), q[1] + t * (r[1] - q[1])]);
        }
    }
    out
}

/// A rib of the convex foot `p`, 6 high, on the base, open at the sides that `opens` tells: side `i` runs from
/// corner `i` to the next. The hollow of the rib runs down to the ledge, and from there to the base's hollow
/// only as far as the base's walls let it.
fn on_foot(name: &str, p: &[[f64; 2]], opens: &[bool], w: f64) -> Case {
    let body = op(&base(), &upright(p, 8.0, 14.0), BooleanOp::Union);
    let mut inner = p.to_vec();
    let mut open = Vec::new();
    for (i, &is_open) in opens.iter().enumerate() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        if is_open {
            open.push([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 11.0]);
        } else {
            inner = left_of(&inner, a, b, w);
        }
    }
    let rect = [[0.0, 0.0], [30.0, 0.0], [30.0, 24.0], [0.0, 24.0]];
    let over = (0..4).fold(inner.clone(), |q, i| {
        left_of(&q, rect[i], rect[(i + 1) % 4], w)
    });
    let hollow = base_hollow(w) + area(&inner) * (6.0 - w) + area(&over) * w;
    Case {
        name: format!("{name} w {w}"),
        want: 5760.0 + 6.0 * area(p) - hollow,
        body,
        open,
        wall: w,
    }
}

/// The foot between `lo` and `hi`, its sides at y lo, x hi, y hi and x lo.
fn foot(lo: [f64; 2], hi: [f64; 2]) -> Vec<[f64; 2]> {
    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]]
}

/// Of a rib's sides as [`foot`] has them, all but the one at x hi.
const THREE: [bool; 4] = [true, false, true, true];

/// A post whose wall, open, stands `s` in from three of the base's sides.
fn wide_post(s: f64, w: f64) -> Case {
    let r = 12.0 - s;
    let body = op(
        &base(),
        &post([r + s, 12.0, 8.0], r, 6.0, 0.6131),
        BooleanOp::Union,
    );
    let (d, disc) = (12.0 - w, PI * r * r);
    let past = r * r * acos(d / r) - d * (r * r - d * d).sqrt();
    Case {
        name: format!("post near three sides s {s} w {w}"),
        want: 5760.0 + 6.0 * disc - base_hollow(w) - disc * (6.0 - w) - (disc - 3.0 * past) * w,
        body,
        open: vec![[s, 12.0, 11.0]],
        wall: w,
    }
}

/// A pocket 10 x 8 and `h` deep in the base's top, open at its floor.
fn pocket(h: f64, w: f64) -> Case {
    let body = op(
        &base(),
        &block([10.0, 8.0, 8.0 - h], [20.0, 16.0, 9.0]),
        BooleanOp::Subtract,
    );
    let hollow = if h < w {
        base_hollow(w) + 80.0 * (w - h)
    } else {
        base_hollow(w) - (10.0 + 2.0 * w) * (8.0 + 2.0 * w) * (h - w)
    };
    Case {
        name: format!("pocket h {h} w {w}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[15.0, 12.0, 8.0 - h]],
        wall: w,
    }
}

/// A pocket 18 x 18 x 6 in a plate 40 x 30 x 14, a window through its floor `s` from its near side, which is open.
fn window(s: f64, w: f64) -> Case {
    let plate = block([0.0; 3], [40.0, 30.0, 14.0]);
    let body = op(
        &plate,
        &block([14.0, 6.0, 8.0], [32.0, 24.0, 15.0]),
        BooleanOp::Subtract,
    );
    let body = op(
        &body,
        &block([14.0 + s, 10.0, -1.0], [28.0, 20.0, 9.0]),
        BooleanOp::Subtract,
    );
    // under the pocket's floor: 14 - 2w high less the pocket moved out, less the window moved out
    let whole = (40.0 - 2.0 * w) * (30.0 - 2.0 * w) * (14.0 - 2.0 * w);
    let sunk = (18.0 + w) * (18.0 + 2.0 * w) * (6.0 - w);
    let floor = (18.0 + w) * (18.0 + 2.0 * w) * w;
    let hole = (14.0 - s + 2.0 * w) * (10.0 + 2.0 * w) * (8.0 - 2.0 * w);
    let strip = (w - s).max(0.0) * (10.0 + 2.0 * w) * w;
    Case {
        name: format!("window s {s} w {w}"),
        want: vol(&body) - (whole - sunk - floor - hole - strip),
        body,
        open: vec![[14.0, 15.0, 11.0]],
        wall: w,
    }
}

/// The base with a step over its whole length whose riser leans by `k` and is open.
fn step_leaning(s: f64, w: f64, k: f64) -> Case {
    let part = [[s, 8.0], [30.0, 8.0], [30.0, 14.0], [s + 6.0 * k, 14.0]];
    let body = op(&base(), &prism(&part, [0.0, 24.0]), BooleanOp::Union);
    let long = 24.0 - 2.0 * w;
    let none = [-1e6, 0.0];
    let hollow = base_hollow(w)
        + long * right_of([s, k], none, 30.0 - w, 6.0 - w)
        + long * right_of([s - k * w, k], [w, 0.0], 30.0 - w, w);
    Case {
        name: format!("step s {s} w {w} lean {k}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[s + 3.0 * k, 12.0, 11.0]],
        wall: w,
    }
}

/// The base with a step over its whole length, open at the step's riser.
fn step(s: f64, w: f64) -> Case {
    let body = op(
        &base(),
        &block([s, 0.0, 8.0], [30.0, 24.0, 14.0]),
        BooleanOp::Union,
    );
    let long = 24.0 - 2.0 * w;
    let hollow = base_hollow(w) + long * ((30.0 - w - s) * (6.0 - w) + (30.0 - w - s.max(w)) * w);
    Case {
        name: format!("step s {s} w {w}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[s, 12.0, 11.0]],
        wall: w,
    }
}

/// A stem 10 x 24 x 10 with a cap 18 x 24 x `h` on it, open at the cap's top.
fn cap(h: f64, w: f64) -> Case {
    let body = op(
        &block([10.0, 0.0, 0.0], [20.0, 24.0, 10.0]),
        &block([6.0, 0.0, 10.0], [24.0, 24.0, 10.0 + h]),
        BooleanOp::Union,
    );
    let long = 24.0 - 2.0 * w;
    let hollow = long * ((10.0 - 2.0 * w) * (10.0 + h - w) + 8.0 * (h - w).max(0.0));
    Case {
        name: format!("cap h {h} w {w}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[8.0, 12.0, 10.0 + h]],
        wall: w,
    }
}

/// Outwards: the base with a boss 10 x 10 x `h`, open at the boss's top.
fn boss_out(h: f64, w: f64) -> Case {
    let body = op(
        &base(),
        &block([10.0, 7.0, 8.0], [20.0, 17.0, 8.0 + h]),
        BooleanOp::Union,
    );
    let grown = (30.0 + 2.0 * w) * (24.0 + 2.0 * w) * (8.0 + 2.0 * w);
    let want = if h < w {
        grown - 100.0 * (w - h)
    } else {
        grown + (10.0 + 2.0 * w) * (10.0 + 2.0 * w) * (h - w)
    } - vol(&body);
    Case {
        name: format!("boss outwards h {h} w {w}"),
        want,
        body,
        open: vec![[15.0, 12.0, 8.0 + h]],
        wall: -w,
    }
}

/// Outwards: the rib of [`rib`], upright.
fn rib_out(s: f64, w: f64) -> Case {
    let mut c = rib(s, w, 0.0, 0.0);
    let grown =
        (30.0 + 2.0 * w) * (24.0 + 2.0 * w) * (8.0 + 2.0 * w) + (5.0 + w) * (18.0 + 2.0 * w) * 6.0;
    c.want = grown - vol(&c.body);
    c.wall = -w;
    c.name = format!("rib outwards s {s} w {w}");
    c
}

fn cases() -> Vec<Case> {
    let mut all = Vec::new();
    for (w, s) in [
        (0.5, 0.15),
        (0.5, 0.4),
        (1.0, 0.15),
        (1.0, 0.4),
        (1.0, 0.9),
        (2.0, 0.15),
        (2.0, 0.4),
        (2.0, 0.9),
        (2.0, 1.4),
        (2.0, 2.5),
    ] {
        all.push(rib(s, w, 0.0, 0.0));
    }
    for (k, m) in [
        (0.2, 0.0),
        (-0.05, 0.0),
        (0.0, 0.2),
        (0.0, -0.2),
        (0.1, 0.1),
    ] {
        for (w, s) in [(1.0, 0.4), (1.0, 0.9), (1.0, 2.5), (2.0, 0.9)] {
            all.push(rib(s, w, k, m));
        }
    }
    // either side of 45 degrees
    for (k, m) in [
        (0.7, 0.0),
        (-0.9, 0.0),
        (-1.3, 0.0),
        (0.0, 0.9),
        (0.0, 1.2),
        (0.0, -0.9),
        (0.0, -1.2),
    ] {
        all.push(rib(0.4, 1.0, k, m));
    }
    // a hair, and the resolution, under the wall and over it
    for s in [
        1.0 - 1e-4,
        1.0 - 1.5e-5,
        1.0 - 1e-5,
        1.0 - 9e-6,
        1.0,
        1.0 + 1e-5,
        1.0 + 1e-4,
    ] {
        all.push(rib(s, 1.0, 0.0, 0.0));
    }
    // an opening that lands inside a wall, the resolution from it: no edge of the wall is at it
    all.push(boss_out(1.0 - 1e-5, 1.0));
    for (w, s) in [(1.0, 0.0), (1.0, 0.4), (2.0, 0.4), (1.0, 1.5), (1.0, 0.75)] {
        all.push(askew(s, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.9), (2.0, 0.9)] {
        all.push(buttress(s, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.9), (2.0, 0.9), (1.0, 2.5)] {
        all.push(round(s, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.9), (2.0, 0.9), (1.0, 2.5)] {
        all.push(plan(
            &format!("one of three s {s}"),
            [s, s],
            [s + 5.0, 24.0 - s],
            [true, false, false],
            w,
        ));
        all.push(plan(
            &format!("three of three s {s}"),
            [s, s],
            [s + 5.0, 24.0 - s],
            [true, true, true],
            w,
        ));
        all.push(plan(
            &format!("two at a corner s {s}"),
            [s, s],
            [s + 5.0, 12.0],
            [true, true, false],
            w,
        ));
        all.push(plan(
            &format!("two at a corner, s {s} and 3"),
            [s, 3.0],
            [s + 5.0, 12.0],
            [true, true, false],
            w,
        ));
    }
    all.push(plan(
        "flush at one end s 0.4",
        [0.4, 0.0],
        [5.4, 12.0],
        [true, false, false],
        1.0,
    ));
    for (h, w) in [(0.4, 1.0), (0.9, 1.0), (0.9, 2.0), (1.5, 1.0)] {
        all.push(pocket(h, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.8), (2.0, 0.9), (1.0, 2.0)] {
        all.push(window(s, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.9), (2.0, 0.9), (1.0, 2.5)] {
        all.push(step(s, w));
    }
    for k in [-0.5, -0.05, 0.05, 0.1] {
        all.push(step_leaning(0.4, 1.0, k));
    }
    for (h, w) in [(0.4, 1.0), (0.9, 2.0), (1.5, 1.0)] {
        all.push(cap(h, w));
    }
    for (h, w) in [(0.4, 1.0), (0.9, 2.0), (1.5, 1.0)] {
        all.push(boss_out(h, w));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 2.5)] {
        all.push(rib_out(s, w));
    }
    all
}

/// What the shell of `c` gives, on nets where `nets`: whether it is right, and a word on it.
fn asked(c: &Case, nets: bool, proofs: Proofs) -> (char, String) {
    let twin = nets.then(|| on_nets(&c.body));
    let b = twin.as_ref().unwrap_or(&c.body);
    let open: Vec<FaceId> = c.open.iter().map(|&p| face_at(b, p)).collect();
    match with_cx(proofs, |cx| shell(b, &open, mm(-c.wall), Join::Extend, cx)) {
        Ok(done) => {
            let got = vol(&done.body);
            let r = with_cx(proofs, |cx| {
                scx_check::check(&done.body, cx, Scope::Full).unwrap()
            });
            let clean = r.is_clean() && r.class == Class::Solid;
            let right = (got - c.want).abs() <= 1e-7 * c.want;
            let mark = match (right, clean) {
                (true, true) => '=',
                (true, false) => 'f',
                (false, _) => 'X',
            };
            let said: Vec<String> = done
                .report
                .warnings
                .iter()
                .map(|w| format!("{:?}", w.kind))
                .collect();
            let said = said.join(", ");
            (
                mark,
                format!(
                    "{got:.6} faces {} {}",
                    done.body.faces().count(),
                    &said[..said.len().min(150)]
                ),
            )
        }
        Err(e) => {
            let e = format!("{e:?}");
            ('-', e[..e.len().min(170)].to_string())
        }
    }
}

const WAYS: [(bool, Proofs); 4] = [
    (false, Proofs::Prove),
    (false, Proofs::Sample),
    (true, Proofs::Prove),
    (true, Proofs::Sample),
];

/// Every part here has its volume by hand and passes the full check, from planes and cylinders and from nets, in both
/// modes, also a step from end to end whose open riser leans.
#[test]
fn the_wall_is_whole_over_a_ledge_narrower_than_it() {
    let mut wrong = Vec::new();
    for c in cases() {
        for (nets, proofs) in WAYS {
            let (mark, word) = asked(&c, nets, proofs);
            if mark != '=' || word.contains("ThinBesideOpening") {
                wrong.push(format!(
                    "{mark} {} nets {nets} {proofs:?}: {word} for {}",
                    c.name, c.want
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A rib open at three sides that all stand nearer to the base's than the wall: its foot, moved in, runs out past the
/// base's inset round three corners and comes back over the same wall, the rib's fourth. The first four are those of
/// issue #4019, their volumes written out; the others are worked out from their outlines. Picks in both orders.
#[test]
fn a_rib_open_at_three_sides_has_the_whole_wall_over_its_ledges() {
    let straight = |s: f64, w: f64| {
        on_foot(
            &format!("three s {s}"),
            &foot([s, s], [s + 5.0, 24.0 - s]),
            &THREE,
            w,
        )
    };
    let mut all = Vec::new();
    for (w, s, want) in [
        (1.0, 0.4, 2221.2),
        (1.0, 0.9, 2200.2),
        (2.0, 0.9, 4003.6),
        (1.0, 2.5, 2178.0),
    ] {
        let c = straight(s, w);
        assert!((c.want - want).abs() < 1e-9, "{} {want}", c.want);
        all.push(c);
    }
    for (w, s) in [
        (0.2, 0.1),
        (0.5, 0.4),
        (1.0, 0.999),
        (1.0, 1.0),
        (1.0, 1.001),
        (2.0, 0.4),
        (3.0, 2.7),
    ] {
        all.push(straight(s, w));
    }
    for (x, y, z) in [
        (0.4, 0.7, 0.2),
        (0.9, 0.4, 0.4),
        (0.4, 0.4, 1.5),
        (1.5, 0.4, 0.4),
    ] {
        let p = foot([x, y], [x + 5.0, 24.0 - z]);
        all.push(on_foot(&format!("three, {x} {y} {z}"), &p, &THREE, 1.0));
    }
    for (name, p) in [
        (
            "askew ends",
            vec![[0.4, 0.4], [5.4, 0.6], [5.4, 23.5], [0.4, 23.6]],
        ),
        (
            "askew side",
            vec![[0.9, 0.4], [5.4, 0.4], [5.4, 23.6], [0.4, 23.6]],
        ),
        (
            "turned",
            vec![[0.1, 0.3], [5.1, 0.1], [5.9, 23.4], [0.9, 23.6]],
        ),
        (
            "fourth side aslant",
            vec![[0.4, 0.4], [5.4, 0.4], [7.4, 23.6], [0.4, 23.6]],
        ),
        (
            "six sides",
            vec![
                [1.4, 0.4],
                [6.4, 0.4],
                [6.4, 23.6],
                [1.4, 23.6],
                [0.4, 20.0],
                [0.4, 4.0],
            ],
        ),
    ] {
        let opens: Vec<bool> = (0..p.len()).map(|i| i != 1).collect();
        all.push(on_foot(name, &p, &opens, 1.0));
    }
    for (w, s) in [(1.0, 0.4), (1.0, 0.9), (2.0, 0.9)] {
        all.push(wide_post(s, w));
    }
    let mut wrong = Vec::new();
    for mut c in all {
        for order in ["given", "reversed"] {
            for (nets, proofs) in WAYS {
                let (mark, word) = asked(&c, nets, proofs);
                if mark != '=' || word.contains("ThinBesideOpening") {
                    wrong.push(format!(
                        "{mark} {} picks {order} nets {nets} {proofs:?}: {word} for {}",
                        c.name, c.want
                    ));
                }
            }
            c.open.reverse();
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// Under a leaning opening the wall may be lacking over a part of the ledge's depth only: at its bottom where the opening
/// leans away over the ledge (from all of it to the last hundredth, to where the two just meet and past that), at its top
/// where it leans to the side. So too over a ledge just as wide as the wall, where the opening leans away over it.
/// The volumes are held to 1e-6, less than any of the pieces.
#[test]
fn the_wall_is_whole_where_the_opening_passes_it_over_a_part_of_the_depth() {
    let mut wrong = Vec::new();
    let mut hold = |s: f64, k: f64| {
        let c = rib(s, 1.0, k, 0.0);
        for (nets, proofs) in WAYS {
            let twin = nets.then(|| on_nets(&c.body));
            let b = twin.as_ref().unwrap_or(&c.body);
            let open = [face_at(b, c.open[0])];
            let made = with_cx(proofs, |cx| shell(b, &open, mm(-1.0), Join::Extend, cx));
            let got = made.map(|d| vol(&d.body));
            if !got.as_ref().is_ok_and(|v| (v - c.want).abs() < 1e-6) {
                wrong.push(format!(
                    "{} {nets} {proofs:?}: {got:?} for {}",
                    c.name, c.want
                ));
            }
        }
    };
    for k in [0.1, 0.5] {
        hold(1.0, k);
        for part in [0.5, 0.88, 0.95, 0.99, 1.0, 1.02] {
            hold(1.0 + k * part, k);
        }
        for part in [0.0, 0.01, 0.12, 0.5, 1.0] {
            hold(1.0 - k * part, -k);
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// Over a ledge that widens along the opening the wall may be lacking on a short stretch only, next to the wall behind the
/// rib's end: from 0.8 long down to 0.005, to where that wall just covers it, and past that; and the other way round.
#[test]
fn the_wall_is_whole_where_the_ledge_widens_along_the_opening() {
    let k = 2.5 / 18.0;
    let mut wrong = Vec::new();
    for long in [0.8, 0.3, 0.05, 0.005, 0.0, -0.05] {
        // as wide as the wall at `long` past the end wall's inset
        let s = 1.0 - k * (1.0 + long);
        for c in [askew_by(s, 1.0, k), askew_by(s + 18.0 * k, 1.0, -k)] {
            for (nets, proofs) in WAYS {
                let (mark, word) = asked(&c, nets, proofs);
                let twin = nets.then(|| on_nets(&c.body));
                let b = twin.as_ref().unwrap_or(&c.body);
                let open = [face_at(b, c.open[0])];
                let got = with_cx(proofs, |cx| shell(b, &open, mm(-1.0), Join::Extend, cx))
                    .map(|d| vol(&d.body));
                if mark != '=' || !matches!(got, Ok(v) if (v - c.want).abs() < 1e-6) {
                    wrong.push(format!(
                        "{mark} {long} {} nets {nets} {proofs:?}: {word} for {}",
                        c.name, c.want
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// Walls from 15 to 100 resolutions on parts of an ordinary size.
#[test]
fn a_very_thin_wall_is_whole_over_a_ledge_narrower_than_it() {
    let mut wrong = Vec::new();
    for w in [0.00015, 0.0003, 0.0005, 0.00055, 0.00064, 0.000_641, 0.001] {
        for part in [0.1, 0.4, 0.9] {
            let c = rib(part * w, w, 0.0, 0.0);
            for (nets, proofs) in WAYS {
                let twin = nets.then(|| on_nets(&c.body));
                let b = twin.as_ref().unwrap_or(&c.body);
                let open = [face_at(b, c.open[0])];
                let made = with_cx(proofs, |cx| shell(b, &open, mm(-w), Join::Extend, cx));
                let got = made.map(|d| {
                    let r = with_cx(proofs, |cx| {
                        scx_check::check(&d.body, cx, Scope::Full).unwrap()
                    });
                    (vol(&d.body), r.is_clean())
                });
                // a tenth of the piece over the ledge
                let least = 0.1 * 18.0 * w * w * (1.0 - part);
                if !matches!(got, Ok((v, true)) if (v - c.want).abs() < least) {
                    wrong.push(format!(
                        "{} nets {nets} {proofs:?}: {got:?} for {}",
                        c.name, c.want
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// The same on parts turned and moved in space, and a post's seam at the places the bodies of an application have it.
#[test]
fn the_wall_is_whole_wherever_the_part_and_the_seam_stand() {
    let turn = Affine::from_axes(
        Vec3::new(3.0, 6.0, 2.0) / 7.0,
        Vec3::new(-6.0, 2.0, 3.0) / 7.0,
        Vec3::new(2.0, -3.0, 6.0) / 7.0,
        Point3::new(70.0, -40.0, 25.0),
    );
    let parts = [
        rib(0.4, 1.0, 0.0, 0.0),
        rib(0.4, 1.0, 0.1, 0.1),
        round(0.4, 1.0),
        window(0.4, 1.0),
        buttress(0.4, 1.0),
        step(0.4, 1.0),
        on_foot("three", &foot([0.4, 0.4], [5.4, 23.6]), &THREE, 1.0),
        wide_post(0.4, 1.0),
        rib(1.0 - 1e-5, 1.0, 0.0, 0.0),
    ];
    let mut wrong = Vec::new();
    for mut c in parts {
        let mut d = c.body.edit();
        d.transform(&turn, &Document::default()).unwrap();
        c.body = d
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        for p in &mut c.open {
            let q = turn.apply(Point3::new(p[0], p[1], p[2]));
            *p = [q.x, q.y, q.z];
        }
        for (nets, proofs) in WAYS {
            let (mark, word) = asked(&c, nets, proofs);
            if mark != '=' {
                wrong.push(format!(
                    "{mark} {} turned, nets {nets} {proofs:?}: {word}",
                    c.name
                ));
            }
        }
    }
    for seam in [0.0, 0.6131, FRAC_PI_2, 1.226, 1.9, PI, 3.0, -FRAC_PI_2] {
        for (nets, proofs) in WAYS {
            let (mark, word) = asked(&round_from(0.4, 1.0, seam), nets, proofs);
            if mark != '=' {
                wrong.push(format!("{mark} seam {seam} nets {nets} {proofs:?}: {word}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// The end of the hollow over the ledge is named for the ledge, and the wall beside it for the side.
#[test]
fn the_hollows_end_over_a_ledge_is_named_for_it() {
    let c = rib(0.4, 1.0, 0.0, 0.0);
    let [open, ledge, side] =
        [c.open[0], [0.2, 12.0, 8.0], [0.0, 12.0, 4.0]].map(|p| face_at(&c.body, p));
    let done = with_cx(Proofs::Prove, |cx| {
        shell(&c.body, &[open], mm(-1.0), Join::Extend, cx)
    })
    .unwrap();
    // the hollow's end lies in the ledge's plane beside it: one face, the ledge's own
    assert_eq!(face_at(&done.body, [0.7, 12.0, 8.0]), ledge);
    let wall = face_at(&done.body, [1.0, 12.0, 7.5]);
    let from = done.changes.faces.origins(wall).unwrap().as_slice();
    assert_eq!(from, [Origin::Offset(Entity::Face(side))]);
}

/// A block 40 x 40 x 20 with a bar of radius 5 across its edge y = 0, z = 20, open at its top: the bar's middle is on the
/// edge, it leans `down` and `side` degrees, and its seam is `turn` round from a level line. Its upper end stands clear of the
/// top by less than the wall, along the bar.
fn bar([down, side]: [f64; 2], half: f64, turn: f64, wall: f64, want: f64) -> Case {
    let (a, b) = (down.to_radians(), side.to_radians());
    let d = Vec3::new(sin(b), -cos(b) * cos(a), -cos(b) * sin(a));
    let x = Vec3::new(d.y, -d.x, 0.0).normalized().unwrap().as_vec();
    let x = x * cos(turn) + d.cross(x) * sin(turn);
    let at = Frame::new(Point3::new(20.0, 0.0, 20.0) - d * half, d, x).unwrap();
    let bar = with_cx(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(5.0), mm(2.0 * half), cx)
    });
    let body = op(
        &block([0.0; 3], [40.0, 40.0, 20.0]),
        &bar.unwrap().body,
        BooleanOp::Union,
    );
    Case {
        name: format!("bar {down} {side} half {half} turn {turn} w {wall}"),
        body,
        open: vec![[5.0, 30.0, 20.0]],
        wall,
        want,
    }
}

/// The bars of [`bar`] with the volume of their shells: the part less the block's hollow and the bar's united, and the piece
/// of the bar's end wall that stands under the opening, 0.1719, 0.6473, 0.1895 and 0.0024. All integrated over the bar's
/// chords, without a kernel.
const BARS: [([f64; 2], f64, f64, f64); 4] = [
    ([20.0, 0.0], 15.0, 2.0, 10_064.212_183),
    ([20.0, 15.0], 15.0, 2.0, 10_056.608_584),
    ([20.0, 15.0], 15.0, 1.5, 7_785.603_876),
    ([15.0, 0.0], 20.0, 1.5, 8_144.394_547),
];

/// The inset of the bar's upper end runs past the opening, where the end itself stands clear of it. The wall behind the end
/// is whole all the same (row `PF10439`), wherever the bar's seam is, and on nets.
#[test]
fn the_wall_is_whole_behind_the_end_of_a_bar_that_leans_out_of_the_opening() {
    let mut wrong = Vec::new();
    for (lean, half, wall, want) in BARS {
        for turn in [0.0, 0.6131, FRAC_PI_2, 2.5, PI, 4.0] {
            let c = bar(lean, half, turn, wall, want);
            for (nets, proofs) in WAYS {
                let (mark, word) = asked(&c, nets, proofs);
                if mark != '=' || word.contains("ThinBesideOpening") {
                    wrong.push(format!(
                        "{mark} {} nets {nets} {proofs:?}: {word} for {want}",
                        c.name
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// With less work allowed than it takes, the shell says that, and nothing else; with what it tells of its work it is made.
#[test]
fn a_short_budget_is_told_as_such() {
    short_budgets(&rib(0.4, 1.0, 0.0, 0.0));
    short_budgets(&on_foot(
        "three",
        &foot([0.4, 0.4], [5.4, 23.6]),
        &THREE,
        1.0,
    ));
    // the opening is looked for among the cavity's walls
    short_budgets(&rib(1.0 - 1e-5, 1.0, 0.0, 0.0));
    short_budgets(&pocket(1.0 - 1e-5, 1.0));
    let (lean, half, wall, want) = BARS[0];
    short_budgets(&bar(lean, half, 0.0, wall, want));
}

fn short_budgets(c: &Case) {
    let open: Vec<FaceId> = c.open.iter().map(|&p| face_at(&c.body, p)).collect();
    let run = |work: Option<u64>| {
        let d = Document::default();
        let mut settings = Settings::new();
        if let Some(work) = work {
            settings = settings.with_budget(work);
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        shell(
            &c.body,
            &open,
            mm(-c.wall),
            Join::Extend,
            &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace),
        )
    };
    let whole = run(None).unwrap().report.work;
    assert!(run(Some(whole)).is_ok());
    for part in 0..64 {
        let work = whole / 64 * part;
        let made = run(Some(work));
        assert!(
            matches!(&made, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{work} of {whole}: {:?}",
            made.map(|d| d.report)
        );
    }
}

/// A pocket's open floor that comes to stand the resolution over the cavity's top is an opening of the cavity,
/// though no edge of that top is at it. On nets the same pocket is refused as the ledge's.
#[test]
fn a_pockets_floor_the_resolution_over_the_cavity_opens_it() {
    let c = pocket(1.0 - 1e-5, 1.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (mark, word) = asked(&c, false, proofs);
        assert_eq!(mark, '=', "{proofs:?}: {word} for {}", c.want);
        let (mark, word) = asked(&c, true, proofs);
        assert!(
            mark == '-' && word.contains("FaceCloses"),
            "{proofs:?}: {word}"
        );
    }
}

/// A lid 30 x 24 x 2.4 with a wall 1.5 wide on it and a post that stands 0.15 back from the wall's side, open at that side
/// of the post. The first `rounds` upright edges of the lid are rounded with `r`; `bore` is the place and the radius of a hole
/// from the lid's bottom to the wall's top, clear of the post.
fn lid(w: f64, rounds: usize, r: f64, bore: Option<[f64; 3]>) -> Case {
    let mut base = block([0.0; 3], [30.0, 24.0, 2.4]);
    for (x, y) in [(0.0, 0.0), (30.0, 0.0), (30.0, 24.0), (0.0, 24.0)]
        .into_iter()
        .take(rounds)
    {
        let to = |x: f64, far: f64| if x > 0.0 { far - r } else { r };
        let c = [to(x, 30.0), to(y, 24.0)];
        let corner = block(
            [x.min(c[0]), y.min(c[1]), -1.0],
            [x.max(c[0]), y.max(c[1]), 3.4],
        );
        let corner = op(
            &corner,
            &post([c[0], c[1], -1.0], r, 4.4, 0.6131),
            BooleanOp::Subtract,
        );
        base = op(&base, &corner, BooleanOp::Subtract);
    }
    let wall = block([2.65, 2.65, 2.4], [4.15, 21.35, 5.4]);
    let tall = block([2.8, 8.0, 2.4], [4.4, 14.0, 14.1]);
    let mut body = op(&op(&base, &wall, BooleanOp::Union), &tall, BooleanOp::Union);
    let (off, n) = (1.0 - 0.25 * PI, rounds as f64);
    let inner = (r - w).max(0.0);
    let mut hollow = ((30.0 - 2.0 * w) * (24.0 - 2.0 * w) - n * off * inner * inner)
        * (2.4 - 2.0 * w)
        + 3.0 * ((1.5 - 2.0 * w).max(0.0) * 12.7 + (1.75 - 2.0 * w) * (6.0 - 2.0 * w))
        + (1.75 - 2.0 * w) * (6.0 - 2.0 * w) * w
        + (1.6 - w) * (6.0 - 2.0 * w) * (8.7 - w);
    if let Some([x, y, r]) = bore {
        let hole = post([x, y, -1.0], r, 8.0, 0.613);
        body = op(&body, &hole, BooleanOp::Subtract);
        let (out, half) = (r + w, 0.75 - w);
        hollow -= PI * out * out * (2.4 - 2.0 * w);
        if x < 4.15 {
            // what its own wall takes of the wall's cavity, a strip with the hole on its middle line
            let root = (out * out - half * half).sqrt();
            let strip = 2.0 * (half * root + out * out * scx_num::fmath::asin(half / out));
            hollow -= 3.0 * strip;
        }
    }
    Case {
        name: format!("lid w {w} rounds {rounds} of {r} bore {bore:?}"),
        want: vol(&body) - hollow,
        body,
        open: vec![[2.8, 11.1, 10.1]],
        wall: w,
    }
}

/// The wall under a narrow ledge is whole whatever curved faces the part has that do not touch it: rounded corners and
/// bores elsewhere (issue: a lid with one rounded corner was refused). The first volume is written out.
#[test]
fn a_curved_face_elsewhere_does_not_matter_to_a_ledge() {
    let mut all = Vec::new();
    for w in [0.3, 0.5, 0.7] {
        all.push(lid(w, 0, 0.0, None));
        for rounds in [1, 2, 4] {
            for r in [1.0, 3.0] {
                all.push(lid(w, rounds, r, None));
            }
        }
        all.push(lid(w, 1, 3.0, Some([20.0, 12.0, 2.0])));
    }
    all.push(lid(0.5, 1, 3.0, Some([3.4, 17.0, 0.1])));
    all.push(lid(0.5, 0, 0.0, Some([3.4, 15.5, 0.1])));
    all.push(lid(0.5, 1, 3.0, Some([3.4, 14.7, 0.1])));
    assert!((all[10].want - 886.337_366_399_658).abs() < 1e-8);
    let mut wrong = Vec::new();
    for c in all {
        for (nets, proofs) in WAYS {
            let (mark, word) = asked(&c, nets, proofs);
            if mark != '=' || word.contains("ThinBesideOpening") {
                wrong.push(format!(
                    "{mark} {} nets {nets} {proofs:?}: {word} for {}",
                    c.name, c.want
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A curved face near the ledge: the base's corner beside the rib's end rounded, and a hole down through the ledge past that
/// end. The wall is whole, or the shell is refused where the round comes to the rib's end or beside it; never thin.
#[test]
fn a_curved_face_beside_a_ledge_leaves_its_wall_whole_or_is_refused() {
    let off = 1.0 - 0.25 * PI;
    let mut all = Vec::new();
    for r in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0] {
        let mut c = rib(0.4, 1.0, 0.0, 0.0);
        let corner = op(
            &block([0.0, 0.0, -1.0], [r, r, 9.0]),
            &post([r, r, -2.0], r, 12.0, 0.6131),
            BooleanOp::Subtract,
        );
        c.body = op(&c.body, &corner, BooleanOp::Subtract);
        c.name = format!("round {r}");
        let inner = (r - 1.0_f64).max(0.0);
        c.want += off * (6.0 * inner * inner - 8.0 * r * r);
        all.push((c, r > 2.0));
    }
    for (x, y, r) in [
        (0.2, 2.5, 0.1),
        (0.2, 2.0, 0.1),
        (0.2, 1.0, 0.1),
        (0.5, 1.0, 0.3),
    ] {
        let mut c = rib(0.4, 1.0, 0.0, 0.0);
        c.body = op(
            &c.body,
            &post([x, y, -1.0], r, 10.0, 0.6131),
            BooleanOp::Subtract,
        );
        c.name = format!("hole {x} {y} {r}");
        // its own wall, 1 + r about it, takes what it has past the base's wall at x 1, and only half of that at y 1
        let (out, far): (f64, f64) = (1.0 + r, 1.0 - x);
        let cap = out * out * acos(far / out) - far * (out * out - far * far).sqrt();
        let part = if y < 1.5 { 0.5 } else { 1.0 };
        c.want += 6.0 * part * cap - 8.0 * PI * r * r;
        all.push((c, false));
    }
    let mut wrong = Vec::new();
    for (c, may_refuse) in &all {
        for (nets, proofs) in WAYS {
            let (mark, word) = asked(c, nets, proofs);
            if mark != '=' && !(*may_refuse && mark == '-') {
                wrong.push(format!(
                    "{mark} {} nets {nets} {proofs:?}: {word} for {}",
                    c.name, c.want
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}
