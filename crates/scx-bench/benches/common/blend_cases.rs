// Written for solidcorex. Apache-2.0.
//! CO10 (research 74): the fillet and chamfer groups of brep-bench as recipes, each a
//! mechanical translation of the case's own description (its solid, the edges it names, the
//! size it gives), run through `scx_blend::blend_with` and through the pin's `solidcore-ops`
//! blend entry points. Truth is the manifest's, never a kernel's output.
//!
//! A case with no recipe says why: an operation scx has no entry point for, a base solid
//! the recipe layer cannot build, or a definition that differs from the case's.
//!
//! Edges are named by geometry, never by an index: a point on the edge (a line's middle), a
//! circle (centre and radius, every sample of the edge on it), a predicate over five samples of
//! the edge, or every edge. Both sides read the same samples of their own edges.

use core::f64::consts::{FRAC_1_SQRT_2, TAU};
use scx_brep::op::PlainCx;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, EdgeLaw, InsertError, blend_with};
use scx_bodyq::pick_at;
use scx_brep::{EdgeId, EdgeShape, Entity, EntityKind};
use scx_surface::blend::{LawRound, Measure, Rho, Section};
use solidcore_ops as ops;

use super::{
    BooleanOp, Brep, Budget, Cx, Document, Frame, NoTrace, Op, Part, Scratch, Settings, Shape,
    Span, Stop, TFrame, XP2, extrude, mm, placed, scx_frame, scx_op, scx_part, world,
};

/// Five samples of an edge: at 0, 1/4, 1/2, 3/4 and 1 of its parameter interval.
pub type Samples = [[f64; 3]; 5];
type Test = fn(&Samples) -> bool;
type Pt = [f64; 3];

/// One piece of a profile.
#[derive(Clone)]
pub enum Pc {
    Line(Pt2, Pt2),
    Arc {
        c: Pt2,
        s: Pt2,
        e: Pt2,
        ccw: bool,
    },
    /// A quarter of an axis-aligned ellipse, from `s` to `e`, each on an axis.
    Quarter {
        c: Pt2,
        a: f64,
        b: f64,
        s: Pt2,
        e: Pt2,
        ccw: bool,
    },
}
type Pt2 = [f64; 2];

#[derive(Clone)]
pub enum Solid {
    Part(Part),
    Prism {
        frame: TFrame,
        outer: Vec<Pc>,
        holes: Vec<Vec<Pc>>,
        height: f64,
    },
    /// The solid bounded by planar faces, given by its corners and by each face's ring of
    /// corner indices, counter-clockwise seen from outside.
    Polyhedron {
        corners: Vec<Pt>,
        rings: Vec<Vec<usize>>,
    },
}

pub enum Pick {
    /// The edge through each point.
    At(Vec<Pt>),
    /// Each edge all of whose samples lie on one of these circles (centre, radius), in its plane.
    Circle(Vec<(Pt, f64)>),
    /// Each edge whose samples the test accepts.
    Where(Test),
    All,
    /// Every edge but those through these points.
    AllBut(Vec<Pt>),
}

pub enum Meas {
    /// A ball's radius.
    Round(f64),
    /// A chamfer of one distance on both faces.
    Equal(f64),
    /// `first` along the face through `on`, `second` along the other.
    Two { first: f64, second: f64, on: Pt },
    /// `d` along the face through `on`, the chamfer at `deg` degrees to it.
    Angle { d: f64, deg: f64, on: Pt },
    /// A radius varying linearly from `v[0]` at the vertex `from` to `v[1]` at the other end.
    Law { from: Pt, v: [f64; 2] },
    /// A conic of this rho whose feet are `feet` from the edge along each face (faces square).
    Conic { rho: f64, feet: f64 },
}

pub struct Ask {
    pub pick: Pick,
    pub meas: Meas,
}

pub enum St {
    Bool(Op, Solid),
    Blend { asks: Vec<Ask>, facet: bool },
}

pub struct Plan {
    pub base: Solid,
    pub steps: Vec<St>,
}

pub enum Lookup {
    Plan(Plan),
    No(&'static str),
}

// ---------------------------------------------------------------------------------------
// Builders

pub fn part(p: Part) -> Solid {
    Solid::Part(p)
}

/// The octahedron `|x| + |y| + |z| <= a`: corners `+x, -x, +y, -y, +z, -z`.
fn octahedron(a: f64) -> Solid {
    Solid::Polyhedron {
        corners: vec![
            [a, 0.0, 0.0],
            [-a, 0.0, 0.0],
            [0.0, a, 0.0],
            [0.0, -a, 0.0],
            [0.0, 0.0, a],
            [0.0, 0.0, -a],
        ],
        rings: [
            [0, 2, 4],
            [2, 1, 4],
            [1, 3, 4],
            [3, 0, 4],
            [2, 0, 5],
            [1, 2, 5],
            [3, 1, 5],
            [0, 3, 5],
        ]
        .iter()
        .map(|r| r.to_vec())
        .collect(),
    }
}

pub fn blk(o: Pt, size: Pt) -> Solid {
    part(super::blk(o, size))
}

pub fn cyl(o: Pt, r: f64, h: f64) -> Solid {
    part(super::cyl(o, r, h))
}

pub fn ball(o: Pt, r: f64) -> Solid {
    part(super::ball(o, r))
}

fn cone(o: Pt, radii: [f64; 2], h: f64) -> Solid {
    part(Part {
        frame: world(o),
        shape: Shape::Cone { radii, height: h },
    })
}

pub fn ln(a: Pt2, b: Pt2) -> Pc {
    Pc::Line(a, b)
}

pub fn poly(pts: &[Pt2]) -> Vec<Pc> {
    (0..pts.len())
        .map(|i| ln(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

pub fn prism(outer: Vec<Pc>, z0: f64, h: f64) -> Solid {
    Solid::Prism {
        frame: world([0.0, 0.0, z0]),
        outer,
        holes: Vec::new(),
        height: h,
    }
}

/// A prism on the polygon `pts` read as (x, z) in the plane y = `y0`, from there to `y0 + h`.
pub fn xz_prism(pts: &[Pt2], y0: f64, h: f64) -> Solid {
    let flipped: Vec<Pt2> = pts.iter().map(|p| [p[0], -p[1]]).collect();
    Solid::Prism {
        frame: placed([0.0, y0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        outer: poly(&flipped),
        holes: Vec::new(),
        height: h,
    }
}

/// The ellipse about `c` as four quarters.
pub fn ellipse(c: Pt2, a: f64, b: f64) -> Vec<Pc> {
    let at = |x: f64, y: f64| [c[0] + x, c[1] + y];
    let q = |s: Pt2, e: Pt2| Pc::Quarter {
        c,
        a,
        b,
        s,
        e,
        ccw: true,
    };
    vec![
        q(at(a, 0.0), at(0.0, b)),
        q(at(0.0, b), at(-a, 0.0)),
        q(at(-a, 0.0), at(0.0, -b)),
        q(at(0.0, -b), at(a, 0.0)),
    ]
}

/// The polygon through `corners` (each with the radius its corner is rounded to), in order.
pub fn rounded(corners: &[(Pt2, f64)]) -> Vec<Pc> {
    let n = corners.len();
    let unit = |a: Pt2, b: Pt2| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l = dx.hypot(dy);
        [dx / l, dy / l]
    };
    // per corner: the tangent point on the incoming side, the one on the outgoing side, the arc
    let mut cut = Vec::new();
    for i in 0..n {
        let (v, r) = corners[i];
        let (p, q) = (corners[(i + n - 1) % n].0, corners[(i + 1) % n].0);
        let (u1, u2) = (unit(v, p), unit(v, q));
        if r == 0.0 {
            cut.push((v, v, None));
            continue;
        }
        let cos = u1[0] * u2[0] + u1[1] * u2[1];
        let half = cos.acos() / 2.0;
        let t = r / half.tan();
        let t1 = [v[0] + u1[0] * t, v[1] + u1[1] * t];
        let t2 = [v[0] + u2[0] * t, v[1] + u2[1] * t];
        let bis = unit([0.0, 0.0], [u1[0] + u2[0], u1[1] + u2[1]]);
        let d = r / half.sin();
        let c = [v[0] + bis[0] * d, v[1] + bis[1] * d];
        let left = (v[0] - p[0]) * (q[1] - v[1]) - (v[1] - p[1]) * (q[0] - v[0]) > 0.0;
        cut.push((
            t1,
            t2,
            Some(Pc::Arc {
                c,
                s: t1,
                e: t2,
                ccw: left,
            }),
        ));
    }
    let mut out = Vec::new();
    for i in 0..n {
        let (t1, t2, arc) = &cut[i];
        if let Some(a) = arc {
            out.push(a.clone());
        }
        let next = cut[(i + 1) % n].0;
        let _ = t1;
        if (t2[0] - next[0]).hypot(t2[1] - next[1]) > 1e-12 {
            out.push(ln(*t2, next));
        }
    }
    out
}

pub fn arc(c: Pt2, s: Pt2, e: Pt2, ccw: bool) -> Pc {
    Pc::Arc { c, s, e, ccw }
}

/// A point at distance `rho` from the z axis, at 135 degrees round it (off every seam), at `z`.
pub fn rz(rho: f64, z: f64) -> Pt {
    let a = 135.0_f64.to_radians();
    [rho * a.cos(), rho * a.sin(), z]
}

fn along(o: Pt, dir: Pt, x: Pt, r: f64, h: f64) -> Solid {
    part(Part {
        frame: placed(o, dir, x),
        shape: Shape::Cylinder {
            radius: r,
            height: h,
        },
    })
}

fn bool_plan(steps: Vec<(Op, Solid)>) -> Vec<St> {
    steps.into_iter().map(|(o, s)| St::Bool(o, s)).collect()
}

fn ask(pick: Pick, meas: Meas) -> Ask {
    Ask { pick, meas }
}

fn one(base: Solid, mut pre: Vec<St>, asks: Vec<Ask>) -> Plan {
    pre.push(St::Blend { asks, facet: false });
    Plan { base, steps: pre }
}

fn z_is(s: &Samples, z: f64) -> bool {
    s.iter().all(|p| (p[2] - z).abs() < 1e-7)
}

fn inside(s: &Samples, hx: f64, hy: f64) -> bool {
    s.iter().all(|p| p[0].abs() <= hx && p[1].abs() <= hy)
}

fn box_xy(s: &Samples, lo: Pt2, hi: Pt2) -> bool {
    s.iter()
        .all(|p| p[0] >= lo[0] && p[0] <= hi[0] && p[1] >= lo[1] && p[1] <= hi[1])
}

/// The pyramid on the rectangle `(±a, ±b, 0)`, its apex at `(0, 0, h)`: corners `(+a, +b)`,
/// `(-a, +b)`, `(-a, -b)`, `(+a, -b)` on the base, then the apex.
fn rect_pyramid(a: f64, b: f64, h: f64) -> Solid {
    Solid::Polyhedron {
        corners: vec![
            [a, b, 0.0],
            [-a, b, 0.0],
            [-a, -b, 0.0],
            [a, -b, 0.0],
            [0.0, 0.0, h],
        ],
        rings: vec![
            vec![3, 2, 1, 0],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    }
}

// ---------------------------------------------------------------------------------------
// The cases

const CHORD: &str = "a distance measured as a straight chord on a ball: scx measures a chamfer distance in the support's tangent plane, so the operation differs from the case's";

fn lobed() -> Vec<Pc> {
    // six lobes of radius 8 about the points 40 from the axis at 0, 60, ..., 300 degrees, six
    // hollows of radius 30 between them at 30, 90, ..., 330 degrees, each 38 from both
    let d = 20.0 * 3.0_f64.sqrt() + 6.0 * 29.0_f64.sqrt();
    let at = |r: f64, deg: f64| {
        let a = deg.to_radians();
        [r * a.cos(), r * a.sin()]
    };
    let tangent = |lobe: Pt2, hollow: Pt2| {
        [
            lobe[0] + 8.0 * (hollow[0] - lobe[0]) / 38.0,
            lobe[1] + 8.0 * (hollow[1] - lobe[1]) / 38.0,
        ]
    };
    let mut out = Vec::new();
    for k in 0..6 {
        let deg = 60.0 * f64::from(k);
        let lobe = at(40.0, deg);
        let before = at(d, deg - 30.0);
        let after = at(d, deg + 30.0);
        let (s, e) = (tangent(lobe, before), tangent(lobe, after));
        out.push(arc(lobe, s, e, true));
        // the hollow after this lobe, from this lobe's end to the next lobe's start
        let next = at(40.0, deg + 60.0);
        out.push(arc(after, e, tangent(next, after), false));
    }
    out
}

fn frame_plan() -> Vec<Pc> {
    vec![
        ln([5.0, 0.0], [30.0, 0.0]),
        arc([30.0, -5.0], [30.0, 0.0], [35.0, -5.0], false),
        arc([45.0, -5.0], [35.0, -5.0], [55.0, -5.0], true),
        ln([55.0, -5.0], [55.0, 0.0]),
        arc([60.0, 0.0], [55.0, 0.0], [60.0, 5.0], false),
        ln([60.0, 5.0], [75.0, 5.0]),
        arc([75.0, 10.0], [75.0, 5.0], [80.0, 10.0], true),
        ln([80.0, 10.0], [80.0, 35.0]),
        arc([75.0, 35.0], [80.0, 35.0], [75.0, 40.0], true),
        ln([75.0, 40.0], [5.0, 40.0]),
        arc([5.0, 35.0], [5.0, 40.0], [0.0, 35.0], true),
        ln([0.0, 35.0], [0.0, 5.0]),
        arc([5.0, 5.0], [0.0, 5.0], [5.0, 0.0], true),
    ]
}

fn l_hexagon() -> Vec<Pt2> {
    vec![
        [0.0, 0.0],
        [9.0, 0.0],
        [9.0, 3.0],
        [3.0, 3.0],
        [3.0, 7.0],
        [0.0, 7.0],
    ]
}

fn chamfer_angle(base: Solid, pre: Vec<St>, rim: Pick, d: f64, deg: f64, on: Pt) -> Plan {
    one(base, pre, vec![ask(rim, Meas::Angle { d, deg, on })])
}

#[expect(clippy::too_many_lines, reason = "a table of cases, one arm each")]
pub fn lookup(id: &str) -> Option<Lookup> {
    use Op::{Difference as Cut, Intersection as Common, Union as Join};
    let (grp, name) = id.split_once('/')?;
    if grp != "fillet" && grp != "chamfer" {
        return None;
    }
    let ten = || blk([0.0; 3], [10.0; 3]);
    let ex = [1.0, 0.0, 0.0];
    let ey = [0.0, 1.0, 0.0];
    let ez = [0.0, 0.0, 1.0];
    let circle = |z: f64, r: f64| Pick::Circle(vec![([0.0, 0.0, z], r)]);
    let plan = |p: Plan| Some(Lookup::Plan(p));
    let no = |why: &'static str| Some(Lookup::No(why));
    match (grp, name) {
        // ---- fillet ----
        ("fillet", "ball-and-post") => plan(one(
            ball([0.0; 3], 10.0),
            bool_plan(vec![(Join, cyl([0.0; 3], 4.0, 15.0))]),
            vec![ask(circle(84.0_f64.sqrt(), 4.0), Meas::Round(2.0))],
        )),
        ("fillet", "boss-s-curve") => plan(one(
            blk([-20.0, -20.0, 0.0], [40.0, 40.0, 4.0]),
            vec![St::Bool(Join, cyl([0.0, 0.0, 4.0], 5.0, 4.0))],
            vec![ask(
                Pick::Circle(vec![([0.0, 0.0, 8.0], 5.0), ([0.0, 0.0, 4.0], 5.0)]),
                Meas::Round(2.0),
            )],
        )),
        ("fillet", "box-all-edges") => {
            plan(one(ten(), vec![], vec![ask(Pick::All, Meas::Round(1.0))]))
        }
        ("fillet", "box-one-edge") => plan(one(
            ten(),
            vec![],
            vec![ask(Pick::At(vec![[10.0, 10.0, 5.0]]), Meas::Round(2.0))],
        )),
        ("fillet", "conic-edge") => plan(one(
            blk([0.0; 3], [20.0, 10.0, 10.0]),
            vec![],
            vec![ask(
                Pick::At(vec![[20.0, 5.0, 10.0]]),
                Meas::Conic {
                    rho: 0.5,
                    feet: 3.0,
                },
            )],
        )),
        ("fillet", "cylinder-rim") => plan(one(
            cyl([0.0; 3], 5.0, 10.0),
            vec![],
            vec![ask(circle(10.0, 5.0), Meas::Round(1.0))],
        )),
        ("fillet", "cylinder-rim-to-dome") => plan(one(
            cyl([0.0; 3], 5.0, 10.0),
            vec![],
            vec![ask(circle(10.0, 5.0), Meas::Round(5.0))],
        )),
        ("fillet", "elliptic-boss-root") => plan(one(
            blk([-20.0, -15.0, 0.0], [40.0, 30.0, 4.0]),
            vec![St::Bool(
                Join,
                prism(ellipse([0.0; 2], 10.0, 6.0), 4.0, 6.0),
            )],
            vec![ask(
                Pick::Where(|s| z_is(s, 4.0) && inside(s, 10.01, 6.01)),
                Meas::Round(2.0),
            )],
        )),
        ("fillet", "elliptic-cylinder-rim") => plan(one(
            prism(ellipse([0.0; 2], 10.0, 6.0), 0.0, 8.0),
            vec![],
            vec![ask(Pick::Where(|s| z_is(s, 8.0)), Meas::Round(2.0))],
        )),
        ("fillet", "elliptic-hole-rim") => plan(one(
            blk([-15.0, -10.0, 0.0], [30.0, 20.0, 4.0]),
            vec![St::Bool(Cut, prism(ellipse([0.0; 2], 6.0, 3.0), -1.0, 6.0))],
            vec![ask(
                Pick::Where(|s| z_is(s, 4.0) && inside(s, 6.01, 3.01)),
                Meas::Round(1.0),
            )],
        )),
        ("fillet", "elliptic-section-cylinder-rim") => no(
            "an elliptic round section (1 across the top, 3 down the side): scx's sections are chord, circle, G-n and conic",
        ),
        ("fillet", "eye-across-a-bar") => {
            let s = 171.0_f64.sqrt();
            plan(one(
                blk([-40.0, -8.0, -5.0], [80.0, 16.0, 10.0]),
                vec![St::Bool(Join, along([0.0, -8.0, 0.0], ey, ex, 14.0, 16.0))],
                vec![ask(
                    Pick::At(vec![
                        [s, 0.0, 5.0],
                        [-s, 0.0, 5.0],
                        [s, 0.0, -5.0],
                        [-s, 0.0, -5.0],
                    ]),
                    Meas::Round(3.0),
                )],
            ))
        }
        ("fillet", "frame-rim-lobe-into-reverse-arc") => plan(one(
            prism(frame_plan(), 0.0, 10.0),
            vec![],
            vec![ask(Pick::Where(|s| z_is(s, 10.0)), Meas::Round(2.0))],
        )),
        ("fillet", "g2-edge") => no(
            "a quartic section fixed by its control points: scx's G-n section is fixed by equal area or a middle radius, not the case's quartic, so no entry matches",
        ),
        ("fillet", "half-cylinder-every-edge-rounded") => plan(one(
            cyl([0.0; 3], 5.0, 10.0),
            vec![St::Bool(Common, blk([-6.0, 0.0, -1.0], [12.0, 6.0, 12.0]))],
            vec![ask(Pick::All, Meas::Round(1.0))],
        )),
        ("fillet", "hole-waist") => plan(one(
            blk([-10.0, -10.0, 0.0], [20.0, 20.0, 2.0]),
            vec![St::Bool(Cut, cyl([0.0, 0.0, -1.0], 3.0, 4.0))],
            vec![ask(
                Pick::Circle(vec![([0.0, 0.0, 2.0], 3.0), ([0.0; 3], 3.0)]),
                Meas::Round(1.0),
            )],
        )),
        ("fillet", "knife-edge") => plan(one(
            prism(
                poly(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 10.0 * 5.0_f64.to_radians().tan()],
                ]),
                0.0,
                6.0,
            ),
            vec![],
            vec![ask(Pick::At(vec![[0.0, 0.0, 3.0]]), Meas::Round(0.1))],
        )),
        ("fillet", "l-block-end-mixed-corner") => plan(one(
            blk([0.0; 3], [20.0, 10.0, 6.0]),
            vec![St::Bool(Join, blk([0.0; 3], [6.0, 10.0, 20.0]))],
            vec![ask(
                Pick::At(vec![[6.0, 5.0, 6.0], [6.0, 0.0, 13.0], [13.0, 0.0, 6.0]]),
                Meas::Round(2.0),
            )],
        )),
        ("fillet", "l-block-inside-consumed") => plan(one(
            xz_prism(
                &[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 3.0],
                    [3.0, 3.0],
                    [3.0, 10.0],
                    [0.0, 10.0],
                ],
                0.0,
                10.0,
            ),
            vec![],
            vec![ask(Pick::At(vec![[3.0, 5.0, 3.0]]), Meas::Round(7.0))],
        )),
        ("fillet", "lobed-plate-rims") => plan(one(
            prism(lobed(), 0.0, 12.0),
            vec![],
            vec![ask(
                Pick::Where(|s| z_is(s, 0.0) || z_is(s, 12.0)),
                Meas::Round(1.0),
            )],
        )),
        ("fillet", "l-pocket-floor-round-as-tight-as-its-corners") => {
            let l = rounded(&[
                ([-12.0, -12.0], 1.0),
                ([12.0, -12.0], 1.0),
                ([12.0, 0.0], 1.0),
                ([0.0, 0.0], 3.0),
                ([0.0, 12.0], 1.0),
                ([-12.0, 12.0], 1.0),
            ]);
            plan(one(
                blk([-20.0, -20.0, 0.0], [40.0, 40.0, 8.0]),
                vec![St::Bool(Cut, prism(l, 3.0, 6.0))],
                vec![ask(Pick::Where(|s| z_is(s, 3.0)), Meas::Round(1.0))],
            ))
        }
        ("fillet", "l-prism-convex-edges") => plan(one(
            prism(poly(&l_hexagon()), 0.0, 5.0),
            vec![],
            vec![ask(Pick::AllBut(vec![[3.0, 3.0, 2.5]]), Meas::Round(1.0))],
        )),
        ("fillet", "nearly-flat-ridge") => plan(one(
            prism(
                poly(&[
                    [0.0, 0.0],
                    [8.0, 0.0],
                    [8.0, 5.0],
                    [4.0, 5.0 + 4.0 * 0.5_f64.to_radians().tan()],
                    [0.0, 5.0],
                ]),
                0.0,
                6.0,
            ),
            vec![],
            vec![ask(
                Pick::At(vec![[4.0, 5.0 + 4.0 * 0.5_f64.to_radians().tan(), 3.0]]),
                Meas::Round(180.0),
            )],
        )),
        ("fillet", "notched-cube-inside-corner") => plan(one(
            blk([0.0; 3], [20.0; 3]),
            vec![St::Bool(Cut, blk([10.0; 3], [10.0; 3]))],
            vec![ask(
                Pick::At(vec![
                    [15.0, 10.0, 10.0],
                    [10.0, 15.0, 10.0],
                    [10.0, 10.0, 15.0],
                ]),
                Meas::Round(3.0),
            )],
        )),
        ("fillet", "nurbs-cylinder-rim") => no(
            "the side is a rational B-spline surface; the recipe layer has no NURBS constructor and the case forbids a cylinder",
        ),
        // BL29: every edge chamfered by the distance sqrt 6 on both faces; the four chamfers at
        // each corner are cut by a square (the facet) or run on to meet at the point (the mitre)
        ("chamfer", "octahedron-all-edges") => Some(Lookup::Plan(Plan {
            base: octahedron(10.0),
            steps: vec![St::Blend {
                asks: vec![ask(Pick::All, Meas::Equal(6.0_f64.sqrt()))],
                facet: true,
            }],
        })),
        ("chamfer", "octahedron-all-edges-mitered") => plan(one(
            octahedron(10.0),
            vec![],
            vec![ask(Pick::All, Meas::Equal(6.0_f64.sqrt()))],
        )),
        ("fillet", "octahedron-all-edges") => plan(one(
            octahedron(10.0),
            vec![],
            vec![ask(Pick::All, Meas::Round(2.0))],
        )),
        // BL29c: every edge rounded by 3/2; the apex splits into two balls and the round
        // along the shrunk pyramid's ridge
        ("fillet", "rectangular-pyramid-all-edges") => plan(one(
            rect_pyramid(10.0, 6.0, 12.0),
            vec![],
            vec![ask(Pick::All, Meas::Round(1.5))],
        )),
        ("fillet", "parabolic-cylinder-rim") => plan(one(
            cyl([0.0; 3], 5.0, 10.0),
            vec![],
            vec![ask(
                circle(10.0, 5.0),
                Meas::Conic {
                    rho: 0.5,
                    feet: 2.0,
                },
            )],
        )),
        ("fillet", "plate-full-round") => plan(one(
            blk([0.0; 3], [40.0, 30.0, 6.0]),
            vec![],
            vec![ask(Pick::All, Meas::Round(3.0))],
        )),
        ("fillet", "plate-rim-over-a-blended-lug") => {
            let up = |x: f64, y: f64| [x, y, 6.5];
            let first = St::Blend {
                asks: vec![ask(
                    Pick::At(vec![
                        up(-40.0, -25.0),
                        up(40.0, -25.0),
                        up(-40.0, 25.0),
                        up(40.0, 25.0),
                    ]),
                    Meas::Round(10.0),
                )],
                facet: false,
            };
            let second = St::Blend {
                asks: vec![ask(
                    Pick::At(vec![up(-9.0, 25.0), up(9.0, 25.0)]),
                    Meas::Round(8.0),
                )],
                facet: false,
            };
            let third = St::Blend {
                asks: vec![ask(Pick::Where(|s| z_is(s, 0.0)), Meas::Round(2.0))],
                facet: false,
            };
            Some(Lookup::Plan(Plan {
                base: blk([-40.0, -25.0, 0.0], [80.0, 50.0, 13.0]),
                steps: vec![
                    first,
                    St::Bool(Join, cyl([0.0, 25.0, 0.0], 9.0, 13.0)),
                    second,
                    third,
                ],
            }))
        }
        ("fillet", "pocket-floor-round-as-tight-as-its-corners") => {
            let r = rounded(&[
                ([-25.0, -15.0], 4.0),
                ([25.0, -15.0], 4.0),
                ([25.0, 15.0], 4.0),
                ([-25.0, 15.0], 4.0),
            ]);
            plan(one(
                blk([-40.0, -30.0, 0.0], [80.0, 60.0, 16.0]),
                vec![St::Bool(Cut, prism(r, 6.0, 11.0))],
                vec![ask(Pick::Where(|s| z_is(s, 6.0)), Meas::Round(4.0))],
            ))
        }
        ("fillet", "rib-end-rounded-a-hair-under-half-its-width") => plan(one(
            blk([0.0; 3], [4.0, 8.0, 5.0]),
            vec![],
            vec![ask(
                Pick::At(vec![[0.0, 8.0, 2.5], [4.0, 8.0, 2.5]]),
                Meas::Round(1.999_999_95),
            )],
        )),
        ("fillet", "rounded-block-top-rim") => plan(one(
            prism(
                rounded(&[
                    ([-10.0, -6.0], 3.0),
                    ([10.0, -6.0], 3.0),
                    ([10.0, 6.0], 3.0),
                    ([-10.0, 6.0], 3.0),
                ]),
                0.0,
                5.0,
            ),
            vec![],
            vec![ask(Pick::Where(|s| z_is(s, 5.0)), Meas::Round(1.0))],
        )),
        ("fillet", "round-swallowing-a-tiny-face") => plan(one(
            prism(
                poly(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 9.9999],
                    [9.9999, 10.0],
                    [0.0, 10.0],
                ]),
                0.0,
                5.0,
            ),
            vec![],
            vec![ask(
                Pick::At(vec![[10.0, 9.9999, 2.5], [9.9999, 10.0, 2.5]]),
                Meas::Round(1.0),
            )],
        )),
        ("fillet", "slab-half-round") => plan(one(
            blk([0.0; 3], [10.0, 4.0, 6.0]),
            vec![],
            vec![ask(
                Pick::At(vec![[5.0, 0.0, 6.0], [5.0, 4.0, 6.0]]),
                Meas::Round(2.0),
            )],
        )),
        ("fillet", "sliver-strip") => plan(one(
            blk([0.0; 3], [20.0, 10.0, 2.0]),
            vec![],
            vec![ask(
                Pick::At(vec![[10.0, 10.0, 0.0], [10.0, 10.0, 2.0]]),
                Meas::Round(0.9999),
            )],
        )),
        ("fillet", "spline-boss-rim") | ("chamfer", "spline-boss-rim") => no(
            "the prism stands on a periodic uniform cubic B-spline; the recipe layer has no spline profile",
        ),
        ("fillet", "square-boss-root-mixed-corners") => {
            let first = St::Blend {
                asks: vec![ask(
                    Pick::At(vec![
                        [12.0, 7.0, 10.0],
                        [28.0, 7.0, 10.0],
                        [12.0, 23.0, 10.0],
                        [28.0, 23.0, 10.0],
                    ]),
                    Meas::Round(3.0),
                )],
                facet: false,
            };
            let second = St::Blend {
                asks: vec![ask(
                    Pick::Where(|s| z_is(s, 5.0) && box_xy(s, [11.99, 6.99], [28.01, 23.01])),
                    Meas::Round(2.0),
                )],
                facet: false,
            };
            Some(Lookup::Plan(Plan {
                base: blk([0.0; 3], [40.0, 30.0, 5.0]),
                steps: vec![
                    St::Bool(Join, blk([12.0, 7.0, 5.0], [16.0, 16.0, 10.0])),
                    first,
                    second,
                ],
            }))
        }
        ("fillet", "tee-of-two-cylinders") => plan(one(
            along([-20.0, 0.0, 0.0], ex, ey, 6.0, 40.0),
            vec![St::Bool(Join, cyl([0.0; 3], 3.0, 15.0))],
            vec![ask(
                Pick::Where(|s| {
                    s.iter().all(|p| {
                        (p[0].hypot(p[1]) - 3.0).abs() < 1e-6 && p[2] > 5.19 && p[2] < 6.0001
                    })
                }),
                Meas::Round(1.0),
            )],
        )),
        ("fillet", "variable-radius-concave-edge") => plan(one(
            xz_prism(
                &[
                    [0.0, 0.0],
                    [20.0, 0.0],
                    [20.0, 4.0],
                    [6.0, 4.0],
                    [6.0, 12.0],
                    [0.0, 12.0],
                ],
                0.0,
                10.0,
            ),
            vec![],
            vec![ask(
                Pick::At(vec![[6.0, 5.0, 4.0]]),
                Meas::Law {
                    from: [6.0, 0.0, 4.0],
                    v: [1.0, 3.0],
                },
            )],
        )),
        ("fillet", "variable-radius-edge") => plan(one(
            ten(),
            vec![],
            vec![ask(
                Pick::At(vec![[10.0, 10.0, 5.0]]),
                Meas::Law {
                    from: [10.0, 10.0, 0.0],
                    v: [1.0, 2.0],
                },
            )],
        )),
        ("fillet", "variable-radius-obtuse-edge") => {
            let hex: Vec<Pt2> = (0..6)
                .map(|k| {
                    let a = (60.0 * f64::from(k)).to_radians();
                    [6.0 * a.cos(), 6.0 * a.sin()]
                })
                .collect();
            plan(one(
                prism(poly(&hex), 0.0, 10.0),
                vec![],
                vec![ask(
                    Pick::At(vec![[6.0, 0.0, 5.0]]),
                    Meas::Law {
                        from: [6.0, 0.0, 0.0],
                        v: [1.0, 4.0],
                    },
                )],
            ))
        }
        ("fillet", "variable-radius-semicircular-rim") => plan(one(
            cyl([0.0; 3], 5.0, 6.0),
            vec![St::Bool(Common, blk([0.0, -6.0, -1.0], [6.0, 12.0, 8.0]))],
            vec![ask(
                circle(6.0, 5.0),
                Meas::Law {
                    from: [0.0, -5.0, 6.0],
                    v: [1.0, 2.0],
                },
            )],
        )),
        ("fillet", "variable-radius-to-a-point") => plan(one(
            ten(),
            vec![],
            vec![ask(
                Pick::At(vec![[10.0, 10.0, 5.0]]),
                Meas::Law {
                    from: [10.0, 10.0, 0.0],
                    v: [2.0, 0.0],
                },
            )],
        )),

        // ---- chamfer ----
        ("chamfer", n) if n.starts_with("ball-in-conical-seat-distance-") => {
            let (d, deg) = match n {
                "ball-in-conical-seat-distance-1-angle-45" => (1.0, 45.0),
                "ball-in-conical-seat-distance-2-angle-30" => (2.0, 30.0),
                _ => (3.0, 15.0),
            };
            let seat = vec![
                St::Bool(Cut, cone([0.0, 0.0, 1.0], [0.0, 10.0], 5.0)),
                St::Bool(Join, ball([0.0; 3], 5.0)),
            ];
            plan(chamfer_angle(
                cyl([0.0, 0.0, -6.0], 8.0, 11.0),
                seat,
                circle(3.0, 4.0),
                d,
                deg,
                rz(6.0, 4.0),
            ))
        }
        ("chamfer", n) if n.starts_with("ball-on-plate-rim-distance-") => {
            let (d, deg) = match n {
                "ball-on-plate-rim-distance-1-angle-50" => (1.0, 50.0),
                "ball-on-plate-rim-distance-2-angle-40" => (2.0, 40.0),
                _ => (2.0, 45.0),
            };
            plan(chamfer_angle(
                cyl([0.0, 0.0, -6.0], 8.0, 6.0),
                vec![St::Bool(Join, ball([0.0; 3], 5.0))],
                circle(0.0, 5.0),
                d,
                deg,
                rz(7.0, 0.0),
            ))
        }
        ("chamfer", "block-ridge") => plan(one(
            blk([0.0; 3], [10.0, 4.0, 6.0]),
            vec![],
            vec![ask(
                Pick::At(vec![[5.0, 0.0, 6.0], [5.0, 4.0, 6.0]]),
                Meas::Equal(2.0),
            )],
        )),
        ("chamfer", "box-top-asymmetric") => plan(one(
            blk([0.0; 3], [20.0, 10.0, 6.0]),
            vec![],
            vec![ask(
                Pick::At(vec![
                    [10.0, 0.0, 6.0],
                    [10.0, 10.0, 6.0],
                    [0.0, 5.0, 6.0],
                    [20.0, 5.0, 6.0],
                ]),
                Meas::Two {
                    first: 1.0,
                    second: 2.0,
                    on: [10.0, 5.0, 6.0],
                },
            )],
        )),
        ("chamfer", n) if n.starts_with("capped-frustum-rim-distance-") => {
            let (d, deg) = match n {
                "capped-frustum-rim-distance-1-angle-45" => (1.0, 45.0),
                "capped-frustum-rim-distance-1-angle-60" => (1.0, 60.0),
                _ => (2.0, 45.0),
            };
            plan(chamfer_angle(
                ball([0.0; 3], 5.0),
                vec![
                    St::Bool(Common, blk([-6.0, -6.0, 3.0], [12.0, 12.0, 3.0])),
                    St::Bool(Join, cone([0.0; 3], [2.0, 4.0], 3.0)),
                ],
                circle(3.0, 4.0),
                d,
                deg,
                rz(3.0, 1.5),
            ))
        }
        ("chamfer", "cube-all-edges" | "cube-all-edges-mitered") => Some(Lookup::Plan(Plan {
            base: ten(),
            steps: vec![St::Blend {
                asks: vec![ask(Pick::All, Meas::Equal(2.0))],
                facet: name == "cube-all-edges",
            }],
        })),
        ("chamfer", "cylinder-rim-to-point") => plan(one(
            cyl([0.0; 3], 5.0, 10.0),
            vec![],
            vec![ask(circle(10.0, 5.0), Meas::Equal(5.0))],
        )),
        ("chamfer", "elliptic-cylinder-rim") => plan(one(
            prism(ellipse([0.0; 2], 10.0, 6.0), 0.0, 8.0),
            vec![],
            vec![ask(Pick::Where(|s| z_is(s, 8.0)), Meas::Equal(2.0))],
        )),
        ("chamfer", "elliptic-hole-rim") => plan(one(
            blk([-15.0, -10.0, 0.0], [30.0, 20.0, 4.0]),
            vec![St::Bool(Cut, prism(ellipse([0.0; 2], 6.0, 3.0), -1.0, 6.0))],
            vec![ask(
                Pick::Where(|s| z_is(s, 4.0) && inside(s, 6.01, 3.01)),
                Meas::Equal(1.0),
            )],
        )),
        ("chamfer", n) if n.starts_with("hemisphere-rim-distance-") => {
            let d = if n == "hemisphere-rim-distance-1-angle-45" {
                1.0
            } else {
                2.0
            };
            plan(chamfer_angle(
                ball([0.0; 3], 5.0),
                vec![St::Bool(Common, blk([-6.0, -6.0, 0.0], [12.0, 12.0, 6.0]))],
                circle(0.0, 5.0),
                d,
                45.0,
                rz(2.0, 0.0),
            ))
        }
        ("chamfer", "hole-through-post-at-plate-edge") => plan(one(
            blk([-50.0, -50.0, 0.0], [100.0, 100.0, 20.0]),
            vec![
                St::Bool(Join, cyl([45.0, 0.0, 0.0], 15.0, 40.0)),
                St::Bool(Cut, cyl([45.0, 0.0, -1.0], 6.0, 42.0)),
            ],
            vec![ask(
                Pick::Circle(vec![([45.0, 0.0, 0.0], 6.0), ([45.0, 0.0, 40.0], 6.0)]),
                Meas::Equal(1.5),
            )],
        )),
        ("chamfer", "l-block-inside-consumed") => plan(one(
            xz_prism(
                &[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 3.0],
                    [3.0, 3.0],
                    [3.0, 10.0],
                    [0.0, 10.0],
                ],
                0.0,
                10.0,
            ),
            vec![],
            vec![ask(Pick::At(vec![[3.0, 5.0, 3.0]]), Meas::Equal(7.0))],
        )),
        ("chamfer", n) if n.contains("sector-rim-distance-") => {
            // the sector: the ball inside the cone from the origin; (cos alpha, d, degrees)
            let (cos, d, deg): (f64, f64, f64) = match n {
                "narrow-sector-rim-distance-2-angle-45" => (0.8, 2.0, 45.0),
                "spherical-sector-rim-distance-1-angle-45" => (0.6, 1.0, 45.0),
                "spherical-sector-rim-distance-2-angle-60" => (0.6, 2.0, 60.0),
                "spherical-sector-rim-distance-3-angle-30" => (0.6, 3.0, 30.0),
                "wide-sector-rim-distance-1-angle-45" => (5.0 / 13.0, 1.0, 45.0),
                "wide-sector-rim-distance-2-angle-30" => (5.0 / 13.0, 2.0, 30.0),
                _ => (5.0 / 13.0, 3.0, 20.0),
            };
            let (rho, z) = (5.0 * (1.0 - cos * cos).sqrt(), 5.0 * cos);
            let tan = rho / z;
            plan(chamfer_angle(
                ball([0.0; 3], 5.0),
                vec![St::Bool(Common, cone([0.0; 3], [0.0, 5.0 * tan], 5.0))],
                circle(z, rho),
                d,
                deg,
                rz(rho / 2.0, z / 2.0),
            ))
        }
        ("chamfer", "variable-distance-edge" | "variable-distance-semicircular-rim") => no(
            "a chamfer whose distances vary along the edge: scx's laws vary a radius or a chord width, a chamfer's distances have none",
        ),
        ("chamfer", n)
            if matches!(
                n,
                "ball-on-post-two-distances"
                    | "ball-segment-rim-chamfered-to-its-center"
                    | "ball-segment-rim-two-distances"
                    | "bored-ball-rim-chamfered-through-its-bore"
                    | "bored-ball-rim-two-distances"
                    | "hemisphere-rim-chamfered-to-its-center"
                    | "hemisphere-rim-two-distances"
                    | "lens-rim-two-distances"
                    | "spherical-sector-rim-two-distances"
            ) =>
        {
            no(CHORD)
        }
        _ => {
            let _ = (ez, TAU);
            None
        }
    }
}

// ---------------------------------------------------------------------------------------
// scx

pub fn dbg_name(e: &dyn core::fmt::Debug) -> String {
    format!("{e:?}")
        .split([' ', '{', '(', '\n'])
        .next()
        .unwrap_or("")
        .to_string()
}

fn pt2(q: Pt2) -> XP2 {
    XP2::from(q)
}

pub fn scx_pc(p: &Pc) -> scx_planar::Segment {
    use scx_num::frame::Sense;
    let sense = |ccw: bool| if ccw { Sense::Forward } else { Sense::Reversed };
    match *p {
        Pc::Line(a, b) => scx_planar::Segment::line(pt2(a), pt2(b)),
        Pc::Arc { c, s, e, ccw } => scx_planar::Segment::arc(pt2(c), pt2(s), pt2(e), sense(ccw)),
        Pc::Quarter { c, a, b, s, e, ccw } => {
            let (major, ratio) = if a >= b {
                (scx_num::vector2d::Vec2::new(a, 0.0), b / a)
            } else {
                (scx_num::vector2d::Vec2::new(0.0, b), a / b)
            };
            scx_planar::Segment::ellipse(pt2(c), major, ratio, [pt2(s), pt2(e)], sense(ccw))
        }
    }
}

pub fn scx_solid(s: &Solid, doc: Document) -> Result<Brep, String> {
    match s {
        Solid::Polyhedron { corners, rings } => {
            let pts: Vec<_> = corners
                .iter()
                .map(|c| scx_num::vector3d::Point3::new(c[0], c[1], c[2]))
                .collect();
            scx_make::polyhedron(&pts, rings, &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(|e| e.name().to_string())
        }
        Solid::Part(p) => scx_part(p, doc),
        Solid::Prism {
            frame,
            outer,
            holes,
            height,
        } => {
            let f = scx_frame(frame)?;
            let segs = |v: &[Pc]| v.iter().map(scx_pc).collect::<Vec<_>>();
            let region = scx_planar::Region::new(
                segs(outer),
                holes.iter().map(|h| segs(h)).collect(),
                doc.resolution(),
            )
            .map_err(|_| "region".to_string())?;
            extrude(
                &region,
                &f,
                Span::new(mm(0.0), mm(*height)),
                &mut PlainCx::new().cx(&doc),
            )
            .map(|m| m.body)
            .map_err(|e| e.name().to_string())
        }
    }
}

fn samples_scx(body: &Brep) -> Vec<(EdgeId, Samples)> {
    let mut out = Vec::new();
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let mut s = [[0.0; 3]; 5];
            for (k, slot) in s.iter_mut().enumerate() {
                let t = interval.min() + interval.length() * (k as f64) / 4.0;
                let p = curve.point(t);
                *slot = [p.x, p.y, p.z];
            }
            out.push((e.id(), s));
        }
    }
    out
}

fn on_circle(s: &Samples, c: Pt, r: f64) -> bool {
    s.iter()
        .all(|p| (p[2] - c[2]).abs() < 1e-7 && ((p[0] - c[0]).hypot(p[1] - c[1]) - r).abs() < 1e-6)
}

pub fn scx_at(body: &Brep, pts: &[Pt], want: EntityKind) -> Result<Vec<Entity>, String> {
    let q: Vec<_> = pts
        .iter()
        .map(|p| scx_num::vector3d::Point3::new(p[0], p[1], p[2]))
        .collect();
    let picked = pick_at(
        body,
        &q,
        want,
        scx_num::units::Length::from_mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick:{}", dbg_name(&e)))?;
    picked
        .iter()
        .map(|v| {
            v.first()
                .map(|p| p.entity)
                .ok_or_else(|| "pick:miss".to_string())
        })
        .collect()
}

fn scx_edges(body: &Brep, pick: &Pick) -> Result<Vec<EdgeId>, String> {
    let at = |pts: &[Pt]| -> Result<Vec<EdgeId>, String> {
        scx_at(body, pts, EntityKind::Edge)?
            .into_iter()
            .map(|e| match e {
                Entity::Edge(id) => Ok(id),
                _ => Err("pick:kind".to_string()),
            })
            .collect()
    };
    let sm = samples_scx(body);
    let mut ids: Vec<EdgeId> = match pick {
        Pick::At(p) => at(p)?,
        Pick::Circle(cs) => sm
            .iter()
            .filter(|(_, s)| cs.iter().any(|&(c, r)| on_circle(s, c, r)))
            .map(|(id, _)| *id)
            .collect(),
        Pick::Where(t) => sm.iter().filter(|(_, s)| t(s)).map(|(id, _)| *id).collect(),
        Pick::All => sm.iter().map(|(id, _)| *id).collect(),
        Pick::AllBut(p) => {
            let skip = at(p)?;
            sm.iter()
                .map(|(id, _)| *id)
                .filter(|id| !skip.contains(id))
                .collect()
        }
    };
    ids.sort();
    ids.dedup();
    if ids.is_empty() {
        return Err("pick:none".to_string());
    }
    Ok(ids)
}

fn scx_blend_ask(body: &Brep, a: &Ask) -> Result<BlendAsk, String> {
    use scx_blend::Size;
    let edges = scx_edges(body, &a.pick)?;
    let face = |on: &Pt| match scx_at(body, &[*on], EntityKind::Face)?.first() {
        Some(Entity::Face(f)) => Ok(*f),
        _ => Err("pick:face".to_string()),
    };
    let (size, section) = match &a.meas {
        Meas::Round(r) => (Size::Radius(mm(*r)), Section::Circle),
        Meas::Equal(d) => (Size::Chamfer(Chamfer::Equal(mm(*d))), Section::Chord),
        Meas::Two { first, second, on } => (
            Size::Chamfer(Chamfer::Distances {
                first: mm(*first),
                second: mm(*second),
                along: face(on)?,
            }),
            Section::Chord,
        ),
        Meas::Angle { d, deg, on } => (
            Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(*d),
                angle: deg.to_radians(),
                along: face(on)?,
            }),
            Section::Chord,
        ),
        Meas::Law { from, v } => {
            let vertex = match scx_at(body, &[*from], EntityKind::Vertex)?.first() {
                Some(Entity::Vertex(v)) => *v,
                _ => return Err("pick:vertex".to_string()),
            };
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(v[0]), mm(v[1])],
                vertex,
            )
            .map_err(|e| format!("law:{}", dbg_name(&e)))?;
            (Size::law(law), Section::Circle)
        }
        Meas::Conic { rho, feet } => (
            Size::ChordWidth(mm(feet * 2.0_f64.sqrt())),
            Section::Conic(Rho::new(*rho).map_err(|e| dbg_name(&e))?),
        ),
    };
    Ok(BlendAsk {
        edges,
        size,
        section,
    })
}

fn named(e: &InsertError) -> String {
    let mut s = e.name().to_string();
    if let Some(r) = e.row() {
        s = format!("{r}: {s}");
    }
    s
}

pub fn scx_run(plan: &Plan) -> Result<Brep, String> {
    catch_unwind(AssertUnwindSafe(|| scx_run_inner(plan)))
        .unwrap_or_else(|_| Err("panic".to_string()))
}

fn scx_run_inner(plan: &Plan) -> Result<Brep, String> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let mut body = scx_solid(&plan.base, doc)?;
    for st in &plan.steps {
        match st {
            St::Bool(op, tool) => {
                let tool = scx_solid(tool, doc)?;
                let settings = Settings::new().with_budget(1_000_000_000);
                let stop = Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                body = scx_boolean::boolean(&body, &tool, scx_op(*op), &mut cx)
                    .map(|d| d.body)
                    .map_err(|e| e.name().to_string())?;
            }
            St::Blend { asks, facet } => {
                let asks = asks
                    .iter()
                    .map(|a| scx_blend_ask(&body, a))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut opts = BlendOptions::default();
                opts.chamfer_corner = if *facet {
                    ChamferCorner::Facet
                } else {
                    ChamferCorner::Mitre
                };
                let settings = Settings::new().with_budget(1_000_000_000);
                let stop = Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                body = blend_with(&body, &asks, &opts, &mut cx)
                    .map(|b| b.done.body)
                    .map_err(|e| named(&e))?;
            }
        }
    }
    let _ = BooleanOp::Union;
    let _: Option<Frame> = None;
    Ok(body)
}

// ---------------------------------------------------------------------------------------
// The pin

pub fn perr(e: impl core::fmt::Debug) -> String {
    dbg_name(&e)
}

fn pin_v2(q: Pt2) -> cad_values::Vec2 {
    cad_values::Vec2::new(q[0], q[1])
}

fn pin_pc(p: &Pc) -> cad_values::Seg2 {
    use cad_values::Seg2;
    match *p {
        Pc::Line(a, b) => Seg2::Line {
            a: pin_v2(a),
            b: pin_v2(b),
        },
        Pc::Arc { c, s, e, ccw } => {
            let ang = |q: Pt2| (q[1] - c[1]).atan2(q[0] - c[0]);
            let start = ang(s);
            let mut sweep = ang(e) - start;
            if ccw && sweep <= 0.0 {
                sweep += TAU;
            }
            if !ccw && sweep >= 0.0 {
                sweep -= TAU;
            }
            Seg2::Arc {
                center: pin_v2(c),
                radius: (s[0] - c[0]).hypot(s[1] - c[1]),
                start,
                sweep,
            }
        }
        Pc::Quarter { c, s, e, .. } => Seg2::Conic {
            a: pin_v2(s),
            apex: pin_v2([s[0] + e[0] - c[0], s[1] + e[1] - c[1]]),
            b: pin_v2(e),
            w: FRAC_1_SQRT_2,
        },
    }
}

fn is_world(f: &TFrame) -> bool {
    f.x == [1.0, 0.0, 0.0] && f.y == [0.0, 1.0, 0.0] && f.z == [0.0, 0.0, 1.0]
}

fn placed_body(b: ops::Body, f: &TFrame) -> Result<ops::Body, String> {
    let m = [
        [f.x[0], f.x[1], f.x[2], 0.0],
        [f.y[0], f.y[1], f.y[2], 0.0],
        [f.z[0], f.z[1], f.z[2], 0.0],
        [f.origin[0], f.origin[1], f.origin[2], 1.0],
    ];
    b.transform(&m).map_err(perr)?;
    Ok(b)
}

pub fn pin_solid(s: &Solid) -> Result<ops::Body, String> {
    match s {
        Solid::Polyhedron { .. } => Err("no pin polyhedron constructor".to_string()),
        Solid::Part(p) => {
            let (o, rest) = if is_world(&p.frame) {
                (p.frame.origin, None)
            } else {
                ([0.0; 3], Some(&p.frame))
            };
            let b = match &p.shape {
                Shape::Block { size } => ops::make_box(o, *size),
                Shape::Cylinder { radius, height } => ops::make_cylinder(o, *radius, *height),
                Shape::Cone { radii, height } => ops::make_cone(o, radii[0], radii[1], *height),
                Shape::Sphere { radius } => ops::make_sphere(o, *radius),
                _ => return Err("no pin shape".to_string()),
            }
            .map_err(perr)?;
            match rest {
                Some(f) => placed_body(b, f),
                None => Ok(b),
            }
        }
        Solid::Prism {
            frame,
            outer,
            holes,
            height,
        } => {
            let loops = |v: &[Pc]| cad_values::Loop2 {
                segs: v.iter().map(pin_pc).collect(),
            };
            let region = cad_values::Region2 {
                outer: loops(outer),
                holes: holes.iter().map(|h| loops(h)).collect(),
            };
            let b =
                ops::prism::extrude_planar_regions(&cad_values::Plane::XY, &[region], 0.0, *height)
                    .map_err(perr)?;
            if is_world(frame) && frame.origin == [0.0; 3] {
                Ok(b)
            } else {
                placed_body(b, frame)
            }
        }
    }
}

fn pin_edges(body: &ops::Body, pick: &Pick) -> Result<Vec<usize>, String> {
    let at = |pts: &[Pt]| -> Result<Vec<usize>, String> {
        match ops::pick::edges(body, pts, 1e-6).map_err(perr)? {
            Ok(v) => Ok(v),
            Err(m) => Err(format!("pick:{}", perr(m))),
        }
    };
    let order = body.own_order();
    let sm = || -> Result<Vec<Vec<[f64; 3]>>, String> {
        body.edge_samples(&order, &[0.0, 0.25, 0.5, 0.75, 1.0])
            .map_err(perr)
    };
    let to5 = |v: &Vec<[f64; 3]>| -> Option<Samples> { v.as_slice().try_into().ok() };
    let mut ids: Vec<usize> = match pick {
        Pick::At(p) => at(p)?,
        Pick::Circle(cs) => sm()?
            .iter()
            .enumerate()
            .filter(|(_, v)| to5(v).is_some_and(|s| cs.iter().any(|&(c, r)| on_circle(&s, c, r))))
            .map(|(i, _)| i)
            .collect(),
        Pick::Where(t) => sm()?
            .iter()
            .enumerate()
            .filter(|(_, v)| to5(v).is_some_and(|s| t(&s)))
            .map(|(i, _)| i)
            .collect(),
        Pick::All => (0..order.edges.len()).collect(),
        Pick::AllBut(p) => {
            let skip = at(p)?;
            (0..order.edges.len())
                .filter(|i| !skip.contains(i))
                .collect()
        }
    };
    ids.sort_unstable();
    ids.dedup();
    if ids.is_empty() {
        return Err("pick:none".to_string());
    }
    Ok(ids)
}

pub fn pin_one(body: &ops::Body, pt: Pt, face: bool) -> Result<usize, String> {
    let r = if face {
        ops::pick::faces(body, &[pt], 1e-6)
    } else {
        ops::pick::vertices(body, &[pt], 1e-6)
    }
    .map_err(perr)?;
    match r {
        Ok(v) => v.first().copied().ok_or_else(|| "pick:miss".to_string()),
        Err(m) => Err(format!("pick:{}", perr(m))),
    }
}

fn pin_blend(body: &ops::Body, asks: &[Ask], facet: bool) -> Result<(), String> {
    use ops::blend::{Blend, BlendOptions as PinOptions, ChamferSecond, Corners};
    let mut round: (Vec<usize>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut equal: (Vec<usize>, Vec<f64>) = (Vec::new(), Vec::new());
    let options = PinOptions {
        turn: ops::blend::Turn::Auto,
        chamfer_corner: if facet {
            ops::blend::ChamferCorner::Facet
        } else {
            ops::blend::ChamferCorner::Mitre
        },
        ..PinOptions::default()
    };
    for a in asks {
        let edges = pin_edges(body, &a.pick)?;
        match &a.meas {
            Meas::Round(r) => {
                round.1.extend(edges.iter().map(|_| *r));
                round.0.extend(edges);
            }
            Meas::Equal(d) => {
                equal.1.extend(edges.iter().map(|_| *d));
                equal.0.extend(edges);
            }
            Meas::Two { first, second, on } => {
                let f = pin_one(body, *on, true)?;
                let along = vec![f; edges.len()];
                ops::blend::chamfer_sides(
                    body,
                    &edges,
                    &along,
                    *first,
                    ChamferSecond::Distance(*second),
                )
                .map_err(perr)?;
            }
            Meas::Angle { d, deg, on } => {
                let f = pin_one(body, *on, true)?;
                let along = vec![f; edges.len()];
                ops::blend::chamfer_sides(
                    body,
                    &edges,
                    &along,
                    *d,
                    ChamferSecond::Angle(deg.to_radians()),
                )
                .map_err(perr)?;
            }
            Meas::Law { from, v } => {
                let start = pin_one(body, *from, false)?;
                let &[edge] = edges.as_slice() else {
                    return Err("law needs one edge".to_string());
                };
                ops::blend::fillet_variable(body, edge, start, 1, &[0.0, 0.0, 1.0, 1.0], v)
                    .map_err(perr)?;
            }
            Meas::Conic { .. } => return Err("no pin entry".to_string()),
        }
    }
    let order = body.own_order();
    for (kind, (edges, sizes)) in [(Blend::Round, round), (Blend::Chamfer, equal)] {
        if edges.is_empty() {
            continue;
        }
        ops::blend::blend_ordered(
            body,
            &order,
            kind,
            &edges,
            &sizes,
            &[],
            Corners::Filled,
            options,
        )
        .map_err(perr)?;
    }
    Ok(())
}

pub fn pin_run(plan: &Plan) -> Result<(f64, f64), String> {
    catch_unwind(AssertUnwindSafe(|| pin_run_inner(plan)))
        .unwrap_or_else(|_| Err("panic".to_string()))
}

fn pin_run_inner(plan: &Plan) -> Result<(f64, f64), String> {
    ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
        .map_err(perr)?;
    let body = pin_plan(plan)?;
    let v = body.volume(super::ACCURACY).map_err(perr)?;
    let a = body.area(super::ACCURACY).map_err(perr)?;
    Ok((v, a))
}

/// The plan's solid built by the pin (its Boolean and blend steps in turn); the caller sets
/// the session's fixes.
pub fn pin_plan(plan: &Plan) -> Result<ops::Body, String> {
    let mut body = pin_solid(&plan.base)?;
    for st in &plan.steps {
        match st {
            St::Bool(op, tool) => {
                let tool = pin_solid(tool)?;
                let o = match op {
                    Op::Union => ops::BooleanOp::Union,
                    Op::Intersection => ops::BooleanOp::Intersect,
                    Op::Difference => ops::BooleanOp::Subtract,
                };
                body = ops::boolean::boolean(body, tool, o)
                    .map_err(perr)?
                    .ok_or_else(|| "Empty".to_string())?;
            }
            St::Blend { asks, facet } => pin_blend(&body, asks, *facet)?,
        }
    }
    Ok(body)
}
