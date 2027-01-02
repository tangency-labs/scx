// Written for solidcorex. Apache-2.0.
//! `CO10e` (research 74): the swept group of brep-bench as recipes. Each case is a tool body
//! (a cutter, a ring, a bar) moved by a rigid motion, and either the solid it fills or the
//! target it is cut from. scx builds the swept solid with `scx_make::sweep_solid` (a slide, a
//! turn about an axis, a composed motion or a path of pieces, the last two from `CO26`) and subtracts it from the target with the Boolean. Truth is the
//! manifest's, never a kernel's output.
//!
//! A case whose motion `sweep_solid` does not have (a screw, a carry along a curve, a generating
//! motion, a tumble) is refused by a stable name without building its tool; the names are in
//! [`Mot::Needs`] and the write-up (74 §102). The pin has no whole-body sweep, so the runner
//! does not run it on these cases. A turn that starts away from the tool's drawing (the
//! descriptions' "from -140 degrees") first turns the tool to its start.
//!
//! A failure building the tool or the target is named `base:` so it is never read as the
//! sweep's own.

#![allow(clippy::needless_pass_by_value)]

use scx_brep::op::PlainCx;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_brep::Brep;
use scx_make::{Motion, Steady, sweep_solid, sweep_solid_pieces};
use scx_num::math::Affine;

use super::blend_cases::{
    Ask, Meas, Pc, Pick, Plan, Solid, St, arc, ball, blk, cyl, ln, poly, scx_run as blend_run,
};
use super::shell_cases::{Base, deep_name, nurbs_ellipsoid_scx, rev, scx_base, solid};
use super::{
    Cx, Document, NoTrace, Op, Part, Scratch, Settings, Shape, Stop, XP3, XV3, placed, relations,
    scx_op,
};

type Pt = [f64; 3];

/// The motion of a case.
pub enum Mot {
    /// A straight slide by the vector.
    Slide(Pt),
    /// A turn about the line through `origin` along `axis`, from `from` to `to` degrees: the
    /// tool is first turned by `from`, then by `to - from`.
    Turn {
        origin: Pt,
        axis: Pt,
        from: f64,
        to: f64,
    },
    /// `CO26`: the steady motion `first` with `then` laid on it at the same rate.
    Composed { first: Step, then: Step },
    /// `CO26`: a path of pieces, each starting where the one before it left the tool.
    Pieces(Vec<Step>),
    /// A motion `sweep_solid` does not have, by the stable name it is refused under.
    Needs(&'static str),
}

/// One steady motion of a composed motion or a path (`CO26`).
#[derive(Clone, Copy)]
pub enum Step {
    /// A slide by the vector.
    Slide(Pt),
    /// A turn by `by` degrees about the line through `origin` along `axis`.
    Turn { origin: Pt, axis: Pt, by: f64 },
    /// A screw by `by` degrees about the line, rising `pitch` per whole turn.
    Screw {
        origin: Pt,
        axis: Pt,
        by: f64,
        pitch: f64,
    },
}

impl Step {
    fn steady(self) -> Steady {
        let p = |a: Pt| XP3::new(a[0], a[1], a[2]);
        let v = |a: Pt| XV3::new(a[0], a[1], a[2]);
        match self {
            Self::Slide(d) => Steady::Slide(v(d)),
            Self::Turn { origin, axis, by } => Steady::Turn {
                origin: p(origin),
                axis: v(axis),
                angle: deg(by),
            },
            Self::Screw {
                origin,
                axis,
                by,
                pitch,
            } => Steady::Screw {
                origin: p(origin),
                axis: v(axis),
                angle: deg(by),
                pitch,
            },
        }
    }
}

/// A tool as drawn, or moved to its place.
pub enum Tool {
    Base(Base),
    /// The triaxial ellipsoid of these semi-axes (along x, y, z) about `center`: the NURBS ball
    /// with each coordinate scaled.
    Ellipsoid {
        semi: Pt,
        center: Pt,
    },
    /// The block at `at` of `size` with every edge rounded to `r` and every corner to a ball: the
    /// box blended on all its edges.
    Rounded {
        at: Pt,
        size: Pt,
        r: f64,
    },
    /// The base moved: its own z axis along `z`, its x axis along `x`, its origin at `o`.
    At {
        base: Base,
        o: Pt,
        z: Pt,
        x: Pt,
    },
}

/// A swept case: the target the swept solid is cut from (none: the solid is the answer), the tool
/// and its motion.
pub struct Swept {
    target: Option<Base>,
    tool: Tool,
    motion: Mot,
}

pub enum Lookup {
    Case(Swept),
}

// ---------------------------------------------------------------------------------------
// Small vector helpers

fn nrm(v: Pt) -> Pt {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / l, v[1] / l, v[2] / l]
}

fn cross(a: Pt, b: Pt) -> Pt {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn at(o: Pt, k: f64, d: Pt) -> Pt {
    [o[0] + k * d[0], o[1] + k * d[1], o[2] + k * d[2]]
}

/// A unit vector square to the unit `z`.
fn perp(z: Pt) -> Pt {
    let a = if z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let p = cross(z, a);
    nrm(cross(p, z))
}

fn deg(d: f64) -> f64 {
    d.to_radians()
}

// ---------------------------------------------------------------------------------------
// Tools and targets

fn part(frame_o: Pt, z: Pt, x: Pt, shape: Shape) -> Solid {
    Solid::Part(Part {
        frame: placed(frame_o, z, x),
        shape,
    })
}

/// A cylinder from `o` along `z`.
fn cylz(o: Pt, z: Pt, r: f64, h: f64) -> Solid {
    part(
        o,
        z,
        perp(z),
        Shape::Cylinder {
            radius: r,
            height: h,
        },
    )
}

fn torus_on(o: Pt, z: Pt, major: f64, minor: f64) -> Solid {
    part(o, z, perp(z), Shape::Torus { major, minor })
}

fn cone_at(o: Pt, radii: [f64; 2], h: f64) -> Solid {
    part(
        o,
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        Shape::Cone { radii, height: h },
    )
}

fn plain(b: Base) -> Tool {
    Tool::Base(b)
}

/// A solid of revolution about the world z axis, moved by `at_`.
fn turned_at(profile: Vec<Pc>, o: Pt, z: Pt, x: Pt) -> Tool {
    Tool::At {
        base: rev(profile),
        o,
        z,
        x,
    }
}

/// A solid of revolution about the vertical line through (x, y), drawn at its own place.
fn turned_up(profile: Vec<Pc>, x: f64, y: f64) -> Tool {
    turned_at(profile, [x, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The sector of a ring about z: rho 8 to 12, z within `zh`, angles 0 to `d` degrees.
fn ring_sector(zh: f64, d: f64) -> Base {
    Base::Rev {
        profile: poly(&[[8.0, -zh], [12.0, -zh], [12.0, zh], [8.0, zh]]),
        turn: Some(deg(d)),
    }
}

/// The bar of `creased-bar-turned-through-ring-sector` as a polyhedron. It is drawn in the plane
/// through the origin spanned by u = (1, 0, 0) and v = (0, cos 20, -sin 20), with normal n = u x v:
/// every point a u + b v + h n with |h| <= 4, 10 + |h| t <= a <= 13 - |h| t and |b| <= 2 - |h| t,
/// t = tan 2 degrees. Its sections at h = -4, 0 and 4 are rectangles (12 corners, rings of 4),
/// and each side folds at h = 0 in a convex crease, so it has two caps and eight trapezoids.
fn drafted_bar() -> Base {
    let t = deg(2.0).tan();
    let (sn, cs) = (deg(20.0).sin(), deg(20.0).cos());
    let u = [1.0, 0.0, 0.0];
    let v = [0.0, cs, -sn];
    let n = [0.0, sn, cs];
    let mut corners = Vec::new();
    for h in [-4.0_f64, 0.0, 4.0] {
        let d = h.abs() * t;
        let (a0, a1, b) = (10.0 + d, 13.0 - d, 2.0 - d);
        for (a, bb) in [(a0, -b), (a1, -b), (a1, b), (a0, b)] {
            corners.push([
                a * u[0] + bb * v[0] + h * n[0],
                a * u[1] + bb * v[1] + h * n[1],
                a * u[2] + bb * v[2] + h * n[2],
            ]);
        }
    }
    // counter-clockwise seen from outside: the top as drawn, the bottom reversed
    let mut rings = vec![vec![8, 9, 10, 11], vec![0, 3, 2, 1]];
    for k in 0..2 {
        for j in 0..4 {
            let j1 = (j + 1) % 4;
            rings.push(vec![
                4 * k + j,
                4 * k + j1,
                4 * (k + 1) + j1,
                4 * (k + 1) + j,
            ]);
        }
    }
    Base::Poly { corners, rings }
}

fn plate(o: Pt, size: Pt) -> Base {
    solid(blk(o, size))
}

/// The plate 20 by 10 by 4 of the plunged and pushed cases.
fn slab() -> Base {
    plate([0.0, -5.0, 0.0], [20.0, 10.0, 4.0])
}

fn union_of(a: Solid, b: Solid) -> Base {
    solid(a).with_cut(Op::Union, b)
}

fn slide(target: Option<Base>, tool: Tool, v: Pt) -> Lookup {
    Lookup::Case(Swept {
        target,
        tool,
        motion: Mot::Slide(v),
    })
}

fn turn(target: Option<Base>, tool: Tool, from: f64, to: f64) -> Lookup {
    Lookup::Case(Swept {
        target,
        tool,
        motion: Mot::Turn {
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            from,
            to,
        },
    })
}

fn moved(target: Option<Base>, tool: Tool, motion: Mot) -> Lookup {
    Lookup::Case(Swept {
        target,
        tool,
        motion,
    })
}

fn turn_by(origin: Pt, by: f64) -> Step {
    Step::Turn {
        origin,
        axis: [0.0, 0.0, 1.0],
        by,
    }
}

fn needs(why: &'static str) -> Lookup {
    Lookup::Case(Swept {
        target: None,
        tool: plain(solid(blk([0.0; 3], [1.0; 3]))),
        motion: Mot::Needs(why),
    })
}

/// The refusal names of the motions `sweep_solid` does not have.
pub const SCREW: &str = "Unsupported/Screw";
const PATH: &str = "Unsupported/Path";
const ENVELOPE: &str = "Unsupported/Envelope";
const TUMBLE: &str = "Unsupported/Tumble";

pub fn lookup(id: &str) -> Option<Lookup> {
    let (group, name) = id.split_once('/')?;
    (group == "swept").then(|| swept_lookup(name))
}

#[expect(clippy::too_many_lines, reason = "a table of cases, one arm each")]
fn swept_lookup(id: &str) -> Lookup {
    let up = [0.0, 0.0, 1.0];
    let ex = [1.0, 0.0, 0.0];
    let ey = [0.0, 1.0, 0.0];
    let s = |d: f64| deg(d).sin();
    let c = |d: f64| deg(d).cos();
    // the tools turned past the ring sector, from -140 to +30 degrees
    let partway = |tool: Tool| turn(Some(ring_sector(1.0, 60.0)), tool, -140.0, 30.0);
    let across = |tool: Tool| turn(Some(ring_sector(1.0, 60.0)), tool, -140.0, 140.0);
    let rod = || solid(cyl([0.0; 3], 5.0, 20.0));
    match id {
        // ---- slides
        "bar-plunged-aslant-into-plate" => {
            let diamond = poly(&[[0.0, -7.0], [1.0, -6.0], [0.0, -5.0], [-1.0, -6.0]]);
            let bar = Solid::Prism {
                frame: placed([6.0, 0.0, 0.0], ex, ey),
                outer: diamond,
                holes: Vec::new(),
                height: 8.0,
            };
            let k = 0.91_f64.sqrt();
            slide(Some(slab()), plain(solid(bar)), [2.4, 0.0, 8.0 * k])
        }
        "box-slid-along-its-face" => slide(
            None,
            plain(solid(blk([0.0; 3], [10.0, 6.0, 4.0]))),
            [8.0, 5.0, 0.0],
        ),
        "box-slid-aslant" => slide(
            None,
            plain(solid(blk([0.0; 3], [10.0, 6.0, 4.0]))),
            [8.0, 5.0, 3.0],
        ),
        "bull-nose-pushed-in-at-a-lean" => {
            let a = [s(30.0), 0.0, c(30.0)];
            let tool = turned_at(
                vec![
                    ln([0.0, 0.0], [1.5, 0.0]),
                    arc([1.5, 0.5], [1.5, 0.0], [2.0, 0.5], true),
                    ln([2.0, 0.5], [2.0, 3.0]),
                    ln([2.0, 3.0], [0.0, 3.0]),
                    ln([0.0, 3.0], [0.0, 0.0]),
                ],
                [0.0, 0.0, 4.0],
                a,
                [c(30.0), 0.0, -s(30.0)],
            );
            slide(
                Some(plate([-8.0, -8.0, -8.0], [16.0, 16.0, 8.0])),
                tool,
                [0.0, 0.0, -8.0],
            )
        }
        "core-drill-pushed-aslant-through-plate" => {
            let u = [s(30.0), 0.0, c(30.0)];
            let o = at([0.0, 0.0, 2.0], -18.0, u);
            let tube = solid(cylz(o, u, 2.5, 12.0)).with_cut(Op::Difference, cylz(o, u, 1.5, 12.0));
            slide(
                Some(plate([-10.0, -10.0, 0.0], [20.0, 20.0, 4.0])),
                plain(tube),
                [24.0 * u[0], 0.0, 24.0 * u[2]],
            )
        }
        "drill-pushed-through-plate" => {
            let h1 = 2.0 / deg(59.0).tan();
            let drill = turned_at(
                vec![
                    ln([0.0, 0.0], [2.0, h1]),
                    ln([2.0, h1], [2.0, 8.0]),
                    ln([2.0, 8.0], [0.0, 8.0]),
                    ln([0.0, 8.0], [0.0, 0.0]),
                ],
                [10.0, 0.0, 6.0],
                up,
                ex,
            );
            slide(Some(slab()), drill, [0.0, 0.0, -20.0])
        }
        "drum-plunged-aslant-into-plate" => {
            let k = 0.91_f64.sqrt();
            slide(
                Some(slab()),
                plain(solid(cylz([6.0, 0.0, -5.0], ex, 2.0, 8.0))),
                [2.4, 0.0, 8.0 * k],
            )
        }
        "drum-pushed-through-plate" => slide(
            Some(slab()),
            plain(solid(cylz([6.0, 0.0, -5.0], ex, 2.0, 8.0))),
            [0.0, 0.0, 16.0],
        ),
        "ellipsoid-pushed-aslant-through-plate" => slide(
            Some(plate([-15.0, -15.0, 0.0], [30.0, 30.0, 4.0])),
            Tool::Ellipsoid {
                semi: [3.0, 2.0, 1.5],
                center: [-2.0, -1.5, -4.0],
            },
            [4.0, 3.0, 12.0],
        ),
        "end-mill-slid-across-block" => slide(
            Some(plate([0.0, -5.0, 0.0], [20.0, 10.0, 10.0])),
            plain(solid(cyl([-5.0, 0.0, 7.0], 2.0, 8.0))),
            [30.0, 0.0, 0.0],
        ),
        "ring-pushed-in-at-a-lean" | "ring-pushed-in-past-its-fold" => {
            let d = if id == "ring-pushed-in-at-a-lean" {
                35.0
            } else {
                65.0
            };
            slide(
                Some(plate([-8.0, -8.0, -8.0], [16.0, 16.0, 8.0])),
                plain(solid(torus_on(
                    [0.0, 0.0, 4.0],
                    [s(d), 0.0, c(d)],
                    3.0,
                    1.0,
                ))),
                [0.0, 0.0, -8.0],
            )
        }
        "ring-slid-flat-past-its-hole" => slide(
            None,
            plain(solid(torus_on([0.0; 3], up, 6.0, 2.0))),
            [15.0, 0.0, 0.0],
        ),
        "ring-slid-flat-short-of-its-hole" => slide(
            None,
            plain(solid(torus_on([0.0; 3], up, 6.0, 2.0))),
            [6.0, 0.0, 0.0],
        ),
        "rounded-block-slid-aslant" => slide(
            None,
            Tool::Rounded {
                at: [0.0; 3],
                size: [10.0, 6.0, 4.0],
                r: 1.0,
            },
            [8.0, 5.0, 3.0],
        ),
        "tilted-box-pushed-aslant-through-plate" => {
            let e1 = [2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0];
            let e2 = [-2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0];
            let e3 = [1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0];
            // the frame (e1, e2, -e3) is right-handed; the box's c runs from +1 to -1 along e3
            let mut o = at([-2.0, -1.0, -8.0], -2.0, e1);
            o = at(o, -1.5, e2);
            o = at(o, 1.0, e3);
            let b = Solid::Part(Part {
                frame: placed(o, [-e3[0], -e3[1], -e3[2]], e1),
                shape: Shape::Block {
                    size: [4.0, 3.0, 2.0],
                },
            });
            slide(
                Some(plate([-15.0, -15.0, 0.0], [30.0, 30.0, 4.0])),
                plain(solid(b)),
                [4.0, 2.0, 18.0],
            )
        }
        "torus-slid-through-rod" => slide(
            Some(rod()),
            plain(solid(torus_on([11.5, 0.0, -9.0], ey, 6.0, 2.0))),
            [0.0, 0.0, 38.0],
        ),
        "two-beads-slid-through-rod" => slide(
            Some(rod()),
            plain(union_of(
                torus_on([11.5, 0.0, -9.0], ey, 6.0, 2.0),
                torus_on([11.5, 1.5, -9.0], ey, 6.0, 1.5),
            )),
            [0.0, 0.0, 40.0],
        ),
        "v-bit-engraving-stopped" => slide(
            Some(plate([0.0, -10.0, -10.0], [30.0, 20.0, 10.0])),
            plain(solid(cone_at([5.0, 0.0, -2.0], [0.0, 5.0], 5.0))),
            [15.0, 0.0, 0.0],
        ),
        "v-wheel-slid-across-block" => {
            let t = 3.0 * deg(30.0).tan();
            let wheel = turned_at(
                vec![
                    ln([3.0, -t], [6.0, 0.0]),
                    ln([6.0, 0.0], [3.0, t]),
                    ln([3.0, t], [3.0, -t]),
                ],
                [-8.0, 0.0, 14.0],
                ey,
                ex,
            );
            slide(
                Some(plate([0.0, -5.0, 0.0], [20.0, 10.0, 10.0])),
                wheel,
                [36.0, 0.0, 0.0],
            )
        }
        // ---- turns
        "bar-end-turned-into-a-floor" => {
            let u = [c(20.0), 0.0, -s(20.0)];
            let n = [s(20.0), 0.0, c(20.0)];
            let ep = [c(5.0) * u[0], s(5.0), c(5.0) * u[2]];
            let eq = [-s(5.0) * u[0], c(5.0), -s(5.0) * u[2]];
            let o = at([10.0, 0.0, 0.0], -2.0, eq);
            let bar = Solid::Part(Part {
                frame: placed(o, n, ep),
                shape: Shape::Block {
                    size: [3.0, 4.0, 3.0],
                },
            });
            turn(
                Some(ring_sector(1.0, 60.0)),
                plain(solid(bar)),
                -140.0,
                140.0,
            )
        }
        "bar-swung-partway-into-ring-sector" => {
            partway(plain(solid(blk([10.0, -0.5, -0.6], [1.0, 1.0, 1.2]))))
        }
        "bar-turned-facing-the-axis" => {
            let w = [c(20.0), 0.0, -s(20.0)];
            let l = [s(20.0), 0.0, c(20.0)];
            let o = at(at([10.0, 0.0, 0.0], -2.0, ey), -3.0, l);
            let bar = Solid::Part(Part {
                frame: placed(o, l, w),
                shape: Shape::Block {
                    size: [3.0, 4.0, 6.0],
                },
            });
            across(plain(solid(bar)))
        }
        "ball-on-a-leaning-stem-swung-partway" => {
            let d = [0.0, s(20.0), c(20.0)];
            partway(plain(union_of(
                ball([10.0, 0.0, 0.0], 0.8),
                cylz([10.0, 0.0, 0.0], d, 0.4, 3.0),
            )))
        }
        "ball-swung-across-its-own-center-line" => {
            turn(None, plain(solid(ball([1.0, 0.0, 0.0], 2.0))), 0.0, 120.0)
        }
        "ball-swung-groove" => turn(
            Some(plate([-6.0, -6.0, -8.0], [24.0, 24.0, 8.0])),
            plain(solid(ball([12.0, 0.0, 0.0], 3.0))),
            0.0,
            90.0,
        ),
        "bull-nose-swung-partway-into-ring-sector" => partway(turned_up(
            vec![
                ln([0.0, -0.5], [0.7, -0.5]),
                arc([0.7, -0.2], [0.7, -0.5], [1.0, -0.2], true),
                ln([1.0, -0.2], [1.0, 0.5]),
                ln([1.0, 0.5], [0.0, 0.5]),
                ln([0.0, 0.5], [0.0, -0.5]),
            ],
            10.0,
            0.0,
        )),
        "coin-turned-about-a-line-through-its-rim" => turn(
            None,
            plain(solid(cylz([2.0, 0.0, 0.0], ey, 2.0, 0.5))),
            0.0,
            90.0,
        ),
        "cone-spun-about-a-line-through-it" => {
            let w = [c(30.0), 0.0, s(30.0)];
            let o = at([0.0; 3], -2.0, w);
            let cone = Solid::Part(Part {
                frame: placed(o, w, [-s(30.0), 0.0, c(30.0)]),
                shape: Shape::Cone {
                    radii: [0.0, 7.0 * deg(25.0).tan()],
                    height: 7.0,
                },
            });
            turn(None, plain(solid(cone)), 0.0, 150.0)
        }
        "creased-bar-turned-through-ring-sector" => across(plain(drafted_bar())),
        "cube-spun-on-its-diagonal-inside-a-block" => Lookup::Case(Swept {
            target: Some(plate([-3.0; 3], [6.0; 3])),
            tool: plain(solid(blk([-1.0; 3], [2.0; 3]))),
            motion: Mot::Turn {
                origin: [-1.0; 3],
                axis: [1.0; 3],
                from: 0.0,
                to: 360.0,
            },
        }),
        "domed-mill-swung-partway-into-ring-sector" => {
            let r3 = 3.0_f64.sqrt();
            partway(turned_up(
                vec![
                    arc([0.0, 1.2], [0.0, -0.8], [1.0, 1.2 - r3], true),
                    ln([1.0, 1.2 - r3], [1.0, 3.0]),
                    ln([1.0, 3.0], [0.0, 3.0]),
                    ln([0.0, 3.0], [0.0, -0.8]),
                ],
                10.0,
                0.0,
            ))
        }
        "drill-swung-partway-into-ring-sector" => {
            let h1 = -0.8 + 1.0 / deg(59.0).tan();
            partway(turned_up(
                vec![
                    ln([0.0, -0.8], [1.0, h1]),
                    ln([1.0, h1], [1.0, 3.0]),
                    ln([1.0, 3.0], [0.0, 3.0]),
                    ln([0.0, 3.0], [0.0, -0.8]),
                ],
                10.0,
                0.0,
            ))
        }
        "drum-leaning-across-a-turn" => {
            let d = [s(25.0), 0.0, c(25.0)];
            let o = at([5.0, 1.2, 0.0], -1.5, d);
            let ring = Base::Rev {
                profile: poly(&[[3.0, -2.5], [8.0, -2.5], [8.0, 2.5], [3.0, 2.5]]),
                turn: None,
            };
            turn(
                Some(ring),
                plain(solid(Solid::Part(Part {
                    frame: placed(o, d, [c(25.0), 0.0, -s(25.0)]),
                    shape: Shape::Cylinder {
                        radius: 1.0,
                        height: 3.0,
                    },
                }))),
                0.0,
                100.0,
            )
        }
        "drum-swung-partway-into-ring-sector" => {
            partway(plain(solid(cyl([10.0, 0.0, -0.5], 1.0, 1.0))))
        }
        "end-mill-turned-about-a-line-through-its-end" => turn(
            Some(plate([-10.0, -10.0, -5.0], [20.0, 20.0, 5.0])),
            plain(solid(cyl([1.5, 0.0, -2.0], 3.0, 6.0))),
            0.0,
            120.0,
        ),
        "flat-ring-swung-partway-into-ring-sector" => {
            partway(plain(solid(torus_on([10.0, 0.0, 0.0], up, 1.0, 0.4))))
        }
        "half-drum-swung-partway-into-ring-sector" => partway(plain(
            solid(cyl([10.0, 0.0, -0.5], 1.0, 1.0))
                .with_cut(Op::Intersection, blk([9.0, -1.0, -0.5], [2.0, 1.0, 1.0])),
        )),
        "pin-swung-through-ring-sector" => {
            across(plain(solid(cylz([6.0, 0.0, 0.0], ex, 0.5, 5.0))))
        }
        "ring-lying-flat-turned-whole" => turn(
            None,
            plain(solid(torus_on([8.0, 0.0, 0.0], up, 3.0, 1.0))),
            0.0,
            360.0,
        ),
        "rod-spun-about-a-line-through-it" => turn(
            None,
            plain(solid(cylz([-3.0, 0.0, 0.0], ex, 0.5, 8.0))),
            0.0,
            120.0,
        ),
        "square-bar-on-its-edge-swung" => {
            let bar = Solid::Prism {
                frame: placed([0.0; 3], up, ex),
                outer: poly(&[[4.0, 0.0], [6.0, 2.0], [8.0, 0.0], [6.0, -2.0]]),
                holes: Vec::new(),
                height: 3.0,
            };
            turn(None, plain(solid(bar)), 0.0, 90.0)
        }
        "torus-turned-across-block" => across(plain(solid(torus_on(
            [5.0, 0.0, 0.0],
            [0.0, s(25.0), c(25.0)],
            2.5,
            2.0,
        )))),
        "v-wheel-turned-once-round-rod" => {
            let d = [0.0, s(20.0), c(20.0)];
            let t = 2.5 * deg(30.0).tan();
            let wheel = turned_at(
                vec![
                    ln([7.5, -t], [10.0, 0.0]),
                    ln([10.0, 0.0], [7.5, t]),
                    ln([7.5, t], [7.5, -t]),
                ],
                [14.0, 0.0, 10.0],
                d,
                [-1.0, 0.0, 0.0],
            );
            turn(Some(rod()), wheel, 0.0, 360.0)
        }
        // ---- motions sweep_solid does not have
        "ball-end-mill-screwed-across-ring-sector"
        | "ball-screwed-round-a-tight-helix"
        | "ball-screwed-round-a-tight-helix-on-a-tilted-axis"
        | "ball-thread-groove"
        | "box-screwed-inside-a-rod"
        | "box-screwed-inside-a-tilted-rod"
        | "cone-point-screwed-through-rod"
        | "drafted-slot-screwed-through-rod"
        | "drum-end-screwed-through-rod"
        | "drum-leaning-to-a-screw"
        | "drum-screwed-across-ring-sector"
        | "fine-thread-with-sharp-crests"
        | "frustum-screwed-across-ring-sector"
        | "short-bar-screwed-through-rod"
        | "spheroid-wheel-screwed-through-rod"
        | "spline-bar-screwed-through-rod"
        | "square-bar-screwed-partway-up-rod"
        | "square-bar-screwed-through-rod"
        | "tetrahedron-screwed"
        | "torus-screwed-through-a-tilted-rod"
        | "torus-screwed-through-rod"
        | "v-wheel-screwed-through-rod" => needs(SCREW),
        // ---- composed motions and paths of pieces (CO26)
        "ball-turned-while-slid" => moved(
            None,
            plain(solid(ball([5.0, 0.0, 0.0], 1.0))),
            Mot::Composed {
                first: turn_by([0.0; 3], 180.0),
                then: Step::Slide([25.0, 0.0, 0.0]),
            },
        ),
        "square-on-a-planet-carrier" => moved(
            None,
            plain(solid(blk([4.0, -1.0, 0.0], [2.0, 2.0, 2.0]))),
            Mot::Composed {
                first: turn_by([5.0, 0.0, 0.0], -3.0 * 360.0),
                then: turn_by([0.0; 3], 360.0),
            },
        ),
        "plus-cut-wheel" => {
            let plus = poly(&[
                [4.0, -4.0],
                [30.0, -4.0],
                [30.0, 4.0],
                [4.0, 4.0],
                [4.0, 30.0],
                [-4.0, 30.0],
                [-4.0, 4.0],
                [-30.0, 4.0],
                [-30.0, -4.0],
                [-4.0, -4.0],
                [-4.0, -30.0],
                [4.0, -30.0],
            ]);
            // As seen from the wheel: the tool's own turn, then the wheel's undone.
            moved(
                Some(solid(cyl([-50.0, 0.0, -8.0], 40.0, 6.0))),
                plain(solid(super::blend_cases::prism(plus, -10.0, 10.0))),
                Mot::Composed {
                    first: turn_by([0.0; 3], 540.0),
                    then: turn_by([-50.0, 0.0, 0.0], 360.0),
                },
            )
        }
        "bull-nose-along-line-arc-line" => {
            let mill = turned_up(
                vec![
                    ln([0.0, -1.5], [1.5, -1.5]),
                    arc([1.5, -1.0], [1.5, -1.5], [2.0, -1.0], true),
                    ln([2.0, -1.0], [2.0, 5.0]),
                    ln([2.0, 5.0], [0.0, 5.0]),
                    ln([0.0, 5.0], [0.0, -1.5]),
                ],
                0.0,
                0.0,
            );
            moved(
                Some(solid(blk([-10.0, -10.0, -10.0], [50.0, 50.0, 10.0]))),
                mill,
                Mot::Pieces(vec![
                    Step::Slide([20.0, 0.0, 0.0]),
                    turn_by([20.0, 10.0, 0.0], 90.0),
                    Step::Slide([0.0, 20.0, 0.0]),
                ]),
            )
        }
        "square-thread-with-a-run-out" => {
            let axis = [0.0, 0.0, 1.0];
            let bar = Tool::At {
                base: solid(blk([4.0, -8.0, -1.0], [8.0, 16.0, 2.0])),
                o: [0.0, 0.0, -1.5],
                z: axis,
                x: [0.0, -1.0, 0.0],
            };
            moved(
                Some(rod()),
                bar,
                Mot::Pieces(vec![
                    Step::Screw {
                        origin: [0.0; 3],
                        axis,
                        by: 990.0,
                        pitch: 6.0,
                    },
                    Step::Slide([-3.0, 0.0, 0.0]),
                ]),
            )
        }
        "ball-along-spline-groove"
        | "bull-nose-along-a-looping-spline"
        | "bull-nose-carried-along-a-spline"
        | "coil-spring-pushed-aslant-through-plate"
        | "key-carried-along-a-spline"
        | "ring-carried-along-a-spline"
        | "square-thread-at-a-growing-lead" => needs(PATH),
        "rack-cut-tooth-space"
        | "helicon-face-gear-hobbed-by-its-worm"
        | "hypoid-gear-cut-by-its-pinion"
        | "spiroid-face-gear-hobbed-by-its-worm"
        | "straight-bevel-gear-cut-by-its-pinion"
        | "worm-wheel-hobbed-by-its-worm" => needs(ENVELOPE),
        n if n.starts_with("tumbling-") => needs(TUMBLE),
        _ => needs("no recipe"),
    }
}

// ---------------------------------------------------------------------------------------
// scx

fn scx_tool(t: &Tool, doc: Document) -> Result<Brep, String> {
    match t {
        Tool::Base(b) => scx_base(b, doc),
        Tool::Ellipsoid { semi, center } => {
            let surface = nurbs_ellipsoid_scx(*semi)?;
            let body = scx_make::nurbs_solid(surface, &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(|e| format!("base:{}", e.name()))?;
            let (x, y, z) = (
                XV3::new(1.0, 0.0, 0.0),
                XV3::new(0.0, 1.0, 0.0),
                XV3::new(0.0, 0.0, 1.0),
            );
            let affine = Affine::from_axes(x, y, z, XP3::new(center[0], center[1], center[2]));
            let map = relations::Map {
                name: "place",
                affine,
                scale: 1.0,
            };
            relations::moved(&body, &map).map_err(|e| format!("base:{e}"))
        }
        Tool::Rounded { at, size, r } => {
            let plan = Plan {
                base: blk(*at, *size),
                steps: vec![St::Blend {
                    asks: vec![Ask {
                        pick: Pick::All,
                        meas: Meas::Round(*r),
                    }],
                    facet: false,
                }],
            };
            blend_run(&plan).map_err(|e| format!("base:{e}"))
        }
        Tool::At { base, o, z, x } => {
            let body = scx_base(base, doc)?;
            let (z, x) = (nrm(*z), nrm(*x));
            let y = cross(z, x);
            let v = |p: Pt| XV3::new(p[0], p[1], p[2]);
            let affine = Affine::from_axes(v(x), v(y), v(z), XP3::new(o[0], o[1], o[2]));
            let map = relations::Map {
                name: "place",
                affine,
                scale: 1.0,
            };
            relations::moved(&body, &map).map_err(|e| format!("base:{e}"))
        }
    }
}

fn scx_swept(c: &Swept) -> Result<Brep, String> {
    let (motion, from) = match &c.motion {
        Mot::Needs(why) => return Err((*why).to_string()),
        Mot::Composed { first, then } => (
            Motion::Composed {
                first: first.steady(),
                then: then.steady(),
            },
            None,
        ),
        Mot::Pieces(_) => (Motion::Translate(XV3::new(0.0, 0.0, 0.0)), None),
        Mot::Slide(v) => (Motion::Translate(XV3::new(v[0], v[1], v[2])), None),
        &Mot::Turn {
            origin,
            axis,
            from,
            to,
        } => (
            Motion::Turn {
                origin: XP3::new(origin[0], origin[1], origin[2]),
                axis: XV3::new(axis[0], axis[1], axis[2]),
                angle: deg(to - from),
            },
            (from != 0.0).then_some((origin, axis, from)),
        ),
    };
    let doc = Document::default();
    let mut tool = scx_tool(&c.tool, doc)?;
    if let Some((origin, axis, from)) = from {
        let affine = Affine::rotation(
            XP3::new(origin[0], origin[1], origin[2]),
            XV3::new(axis[0], axis[1], axis[2]),
            deg(from),
        )
        .map_err(|e| format!("base:{}", e.name()))?;
        let map = relations::Map {
            name: "start",
            affine,
            scale: 1.0,
        };
        tool = relations::moved(&tool, &map).map_err(|e| format!("base:{e}"))?;
    }
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let swept = match &c.motion {
        Mot::Pieces(steps) => {
            let path: Vec<Motion> = steps.iter().map(|s| s.steady().motion()).collect();
            sweep_solid_pieces(&tool, &path, &mut cx)
        }
        _ => sweep_solid(&tool, &motion, &mut cx),
    }
    .map_err(|e| deep_name(&e))?;
    let Some(target) = &c.target else {
        return Ok(swept.body);
    };
    let body = scx_base(target, doc)?;
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(&body, &swept.body, scx_op(Op::Difference), &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("cut:{}", deep_name(&e)))
}

pub fn scx_run(c: &Swept) -> Result<Brep, String> {
    catch_unwind(AssertUnwindSafe(|| scx_swept(c))).unwrap_or_else(|_| Err("panic".to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_swept_case_has_a_recipe_or_a_named_refusal() {
        let rows = super::super::parse_manifest(super::super::MANIFEST).unwrap();
        let mut n = 0;
        for row in rows.iter().filter(|r| r.id.starts_with("swept/")) {
            let Some(Lookup::Case(c)) = lookup(&row.id) else {
                panic!("{}", row.id)
            };
            if let Mot::Needs(why) = &c.motion {
                assert_ne!(*why, "no recipe", "{}", row.id);
            }
            n += 1;
        }
        assert_eq!(n, 96);
    }

    fn measure(b: &Brep) -> (f64, f64) {
        let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let v = scx_mass::volume(
            b,
            acc,
            &mut scratch,
            &mut scx_num::budget::Budget::unlimited(),
            &stop,
        )
        .unwrap();
        let a = scx_mass::area(
            b,
            acc,
            &mut scratch,
            &mut scx_num::budget::Budget::unlimited(),
            &stop,
        )
        .unwrap();
        (v.value, a.value)
    }

    fn close(got: f64, want: f64, what: &str) {
        assert!(
            (got - want).abs() <= 1e-6 * want.abs(),
            "{what}: {got} vs {want}"
        );
    }

    /// The triaxial ellipsoid (3, 2, 1.5): V = 4/3 pi a b c.
    #[test]
    fn the_ellipsoid_tool_has_its_closed_form_volume() {
        let tool = Tool::Ellipsoid {
            semi: [3.0, 2.0, 1.5],
            center: [-2.0, -1.5, -4.0],
        };
        let body = scx_tool(&tool, Document::default()).unwrap();
        close(
            measure(&body).0,
            4.0 / 3.0 * core::f64::consts::PI * 3.0 * 2.0 * 1.5,
            "ellipsoid volume",
        );
    }

    /// The block 10 x 6 x 4 rounded to r 1 is the inner box 8 x 4 x 2 grown by 1 (Steiner):
    /// V = abc + S r + (pi/4) L r^2 + 4/3 pi r^3 with S = 2(ab + bc + ca), L = 4(a + b + c),
    /// and area S + 2 pi (a + b + c) r + 4 pi r^2.
    #[test]
    fn the_rounded_block_tool_has_its_closed_form_volume_and_area() {
        let tool = Tool::Rounded {
            at: [0.0; 3],
            size: [10.0, 6.0, 4.0],
            r: 1.0,
        };
        let body = scx_tool(&tool, Document::default()).unwrap();
        let pi = core::f64::consts::PI;
        let (a, b, c) = (8.0, 4.0, 2.0);
        let surf = 2.0 * (a * b + b * c + c * a);
        let (v, ar) = measure(&body);
        close(
            v,
            a * b * c + surf + pi * (a + b + c) + 4.0 / 3.0 * pi,
            "rounded block volume",
        );
        close(
            ar,
            surf + 2.0 * pi * (a + b + c) + 4.0 * pi,
            "rounded block area",
        );
    }

    /// The drafted bar is two prismatoids of height 4 on the 3 x 4 crease section, each ending in
    /// the (3 - 8t) x (4 - 8t) rectangle: V = 2 (4/6)(A0 + 4 Am + A1) with Am the mid section
    /// (3 - 4t)(4 - 4t); its area is the two caps and eight planar trapezoids.
    #[test]
    fn the_drafted_bar_has_its_closed_form_volume_and_area() {
        let Lookup::Case(c) = lookup("swept/creased-bar-turned-through-ring-sector").unwrap();
        let body = scx_tool(&c.tool, Document::default()).unwrap();
        let t = deg(2.0).tan();
        let a0 = 12.0;
        let am = (3.0 - 4.0 * t) * (4.0 - 4.0 * t);
        let a1 = (3.0 - 8.0 * t) * (4.0 - 8.0 * t);
        let (v, ar) = measure(&body);
        close(
            v,
            2.0 * 4.0 / 6.0 * (a0 + 4.0 * am + a1),
            "drafted bar volume",
        );
        let slant = (1.0 + t * t).sqrt();
        close(
            ar,
            2.0 * a1 + (112.0 - 128.0 * t) * slant,
            "drafted bar area",
        );
    }

    #[test]
    fn the_composed_motions_are_refused_by_the_librarys_own_names() {
        for (id, want) in [
            ("ball-turned-while-slid", "Unsupported/Pipe"),
            ("square-on-a-planet-carrier", "Unsupported/Planar"),
            ("plus-cut-wheel", "Unsupported/Planar"),
            ("square-thread-with-a-run-out", "Unsupported/ScrewSplit"),
        ] {
            let Some(Lookup::Case(c)) = lookup(&format!("swept/{id}")) else {
                panic!("{id}")
            };
            assert_eq!(scx_run(&c).unwrap_err(), want, "{id}");
        }
    }

    #[test]
    fn the_bull_nose_path_is_refused_at_joining_its_pieces() {
        // Each piece builds (two slides and a turn of a body with a torus face); the
        // Boolean refuses their union with a surface pair it cannot yet intersect.
        let Some(Lookup::Case(c)) = lookup("swept/bull-nose-along-line-arc-line") else {
            panic!()
        };
        let e = scx_run(&c).unwrap_err();
        assert_eq!(e, "Boolean/Unsupported/SsiPair");
    }

    #[test]
    fn the_screw_refusal_is_the_librarys_own_name() {
        let doc = Document::default();
        let body = scx_make::block(
            &scx_num::frame::Frame::new(
                XP3::new(0.0, 0.0, 0.0),
                XV3::new(0.0, 0.0, 1.0),
                XV3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            [scx_num::units::Length::from_mm(1.0); 3],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let mut scratch = Scratch::new();
        let settings = Settings::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let m = Motion::Screw {
            origin: XP3::new(0.0, 0.0, 0.0),
            axis: XV3::new(0.0, 0.0, 1.0),
            angle: 1.0,
            pitch: 1.0,
        };
        let e = sweep_solid(&body, &m, &mut cx).unwrap_err();
        assert_eq!(deep_name(&e), SCREW);
    }
}
