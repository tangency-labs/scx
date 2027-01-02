// Written for solidcorex. Apache-2.0.
//! `CO10d` (research 74): the edit, draft, sweep and loft groups of brep-bench as recipes. Each
//! case is a mechanical translation of its description: the solid it starts from (a closed
//! profile turned about z, a prism, a Boolean step, or a blend of one of those), the faces it
//! names by a point on each (or "every face that is not a plane"), and the edit or constructor
//! the description gives. Truth is the manifest's, never a kernel's output.
//!
//! - **edit** (53): `scx_local::delete_faces` (the gap closed by the neighbours), `move_faces`
//!   (a translation of a face, or an offset of a wall). The deletions also run the pin's four
//!   removals in turn (`pin_delete`), the two wall offsets its `offset_faces`.
//! - **draft** (15): `scx_local::draft_faces` and the pin's `draft`, both about a neutral plane.
//! - **sweep** (15) and **loft** (7): `scx_make`'s `sweep`, `revolve`, `screw`, `loft` and
//!   `loft_rails`, scx only. A case that needs a piece scx lacks is run as a named refusal
//!   (`Lacks:..`), never skipped; a case the recipe layer cannot yet build is `Lookup::No`.
//!
//! A failure building a base is named `base:`, so it never reads as the edit's own.

#![allow(clippy::needless_pass_by_value)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_brep::{Entity, EntityKind, FaceId};
use scx_local::{Motion, delete_faces, draft_faces, move_faces};
use scx_make::loft::{Loft, LoftRules, Section, Spiral, loft, loft_hull, loft_rails, loft_spirals};
use scx_make::{Path, PathFrame, Piece, RailFit, Screw, screw, sweep};
use scx_num::frame::{Frame as NFrame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2 as P2n;
use scx_num::vector3d::{Point3 as XP3, Vec3 as XV3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};
use solidcore_ops as ops;

use super::blend_cases::{
    Ask, Meas, Pc, Pick, Plan, Solid, St, arc, blk, cyl, ln, perr, pin_one, poly, prism, rounded,
    rz, scx_at, xz_prism,
};
use super::shell_cases::{
    Base, deep_name, pin_base, pin_cut, pin_fixes, pin_measure, rev, scx_base, scx_cut, solid,
};
use super::{
    Brep, Cx, Document, NoTrace, Op, Part, Scratch, Settings, Shape, Stop, mm, placed, world,
};

type Pt = [f64; 3];
type Pt2 = [f64; 2];

/// What a case builds before its edit.
pub enum B {
    /// A turned profile, a prism, a primitive.
    Base(Base),
    /// A Boolean step of two bodies.
    Do(Box<B>, Op, Box<B>),
    /// A solid with blend steps (`blend_cases`).
    Plan(Plan),
    /// A constructor call of its own (sweep, loft).
    Make(fn(Document) -> Result<Brep, String>),
    /// An operation scx lacks: the named refusal.
    Lacks(&'static str),
}

pub enum Sel {
    /// The face through each point.
    At(Vec<Pt>),
    /// Every face whose surface is not a plane.
    NonPlanar,
    /// Every face on a torus: a round whose rim a seam split in two.
    Torus,
}

pub enum Act {
    Delete,
    /// Every picked face moved along its outward normal (positive grows).
    Offset(f64),
    Translate(Pt),
    /// Drafted `deg` degrees about the plane z = `z0`, pulled up (or down).
    Draft {
        z0: f64,
        deg: f64,
        down: bool,
    },
}

pub struct Step {
    sel: Sel,
    act: Act,
}

pub struct Edit {
    base: B,
    steps: Vec<Step>,
    /// Whether the pin runs the same recipe.
    pin: bool,
}

impl Edit {
    pub const fn has_pin(&self) -> bool {
        self.pin
    }
}

pub enum Lookup {
    Case(Edit),
    No(&'static str),
}

// ---------------------------------------------------------------------------------------
// Builders

fn bx(o: Pt, s: Pt) -> B {
    B::Base(solid(blk(o, s)))
}
fn cy(o: Pt, r: f64, h: f64) -> B {
    B::Base(solid(cyl(o, r, h)))
}
fn ball_b(r: f64) -> B {
    B::Base(solid(super::blend_cases::ball([0.0; 3], r)))
}
fn pr(outline: Vec<Pc>, z0: f64, h: f64) -> B {
    B::Base(solid(prism(outline, z0, h)))
}
fn rv(pts: &[(Pt2, f64)]) -> B {
    B::Base(rev(rounded(pts)))
}
fn rvp(pts: &[Pt2]) -> B {
    B::Base(rev(poly(pts)))
}
fn rvc(profile: Vec<Pc>) -> B {
    B::Base(rev(profile))
}
fn dif(a: B, b: B) -> B {
    B::Do(Box::new(a), Op::Difference, Box::new(b))
}
fn uni(a: B, b: B) -> B {
    B::Do(Box::new(a), Op::Union, Box::new(b))
}
fn rzp(p: Pt2) -> Pt {
    rz(p[0], p[1])
}
fn at3(x: f64, y: f64, z: f64) -> Pt {
    [x, y, z]
}

/// The middle of the arc `rounded` puts at corner `i` of `c`.
fn mid(c: &[(Pt2, f64)], i: usize) -> Pt2 {
    let n = c.len();
    let (v, r) = c[i];
    let (p, q) = (c[(i + n - 1) % n].0, c[(i + 1) % n].0);
    let unit = |a: Pt2, b: Pt2| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l = dx.hypot(dy);
        [dx / l, dy / l]
    };
    let (u1, u2) = (unit(v, p), unit(v, q));
    let cos = u1[0] * u2[0] + u1[1] * u2[1];
    let half = cos.acos() / 2.0;
    let bis = unit([0.0, 0.0], [u1[0] + u2[0], u1[1] + u2[1]]);
    let d = r / half.sin() - r;
    [v[0] + bis[0] * d, v[1] + bis[1] * d]
}

fn edit(base: B, steps: Vec<Step>, pin: bool) -> Lookup {
    Lookup::Case(Edit { base, steps, pin })
}
fn del_at(base: B, at: Vec<Pt>) -> Lookup {
    edit(
        base,
        vec![Step {
            sel: Sel::At(at),
            act: Act::Delete,
        }],
        true,
    )
}
fn del_round(base: B) -> Lookup {
    edit(
        base,
        vec![Step {
            sel: Sel::NonPlanar,
            act: Act::Delete,
        }],
        true,
    )
}
fn step(at: Vec<Pt>, act: Act) -> Step {
    Step {
        sel: Sel::At(at),
        act,
    }
}
fn drafted(base: B, at: Vec<Pt>, z0: f64, deg: f64) -> Lookup {
    edit(
        base,
        vec![step(
            at,
            Act::Draft {
                z0,
                deg,
                down: false,
            },
        )],
        true,
    )
}

fn plan(base: Solid, steps: Vec<St>) -> B {
    B::Plan(Plan { base, steps })
}
fn round_edges(at: Vec<Pt>, r: f64) -> St {
    St::Blend {
        asks: vec![Ask {
            pick: Pick::At(at),
            meas: Meas::Round(r),
        }],
        facet: false,
    }
}

/// A part on the z axis at `o` whose frame is turned `turn` radians about it: the same solid,
/// with the seam of its surfaces at that angle.
fn turned_part(o: Pt, turn: f64, shape: Shape) -> Solid {
    Solid::Part(Part {
        frame: placed(o, [0.0, 0.0, 1.0], [turn.cos(), turn.sin(), 0.0]),
        shape,
    })
}
/// The round of radius `r` on the rim circle of radius `rho` at height `z`.
fn round_rim(z: f64, rho: f64, r: f64) -> St {
    St::Blend {
        asks: vec![Ask {
            pick: Pick::Circle(vec![([0.0, 0.0, z], rho)]),
            meas: Meas::Round(r),
        }],
        facet: false,
    }
}

fn l_outline(a: f64, b: f64, c: f64) -> Vec<Pt2> {
    // the L through (0,0), (a,0), (a,b), (c,b), (c,h), (0,h) with h = 15 for the 5-wide arms
    let h = if c == 5.0 { 15.0 } else { 25.0 };
    vec![[0.0, 0.0], [a, 0.0], [a, b], [c, b], [c, h], [0.0, h]]
}

/// The edge midpoints of a closed polygon at height `z`.
fn side_points(pts: &[Pt2], z: f64) -> Vec<Pt> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, z]
        })
        .collect()
}

const R2: f64 = core::f64::consts::FRAC_1_SQRT_2;

pub fn lookup(id: &str) -> Option<Lookup> {
    let (group, name) = id.split_once('/')?;
    match group {
        "edit" => Some(edit_lookup(name)),
        "draft" => Some(draft_lookup(name)),
        "sweep" => Some(sweep_lookup(name)),
        "loft" => Some(loft_lookup(name)),
        _ => None,
    }
}

/// A shaft: the cylinder of radius 5 from z = 0 to 20.
fn shaft() -> B {
    cy([0.0; 3], 5.0, 20.0)
}

#[expect(clippy::too_many_lines, reason = "a table of cases, one arm each")]
fn edit_lookup(id: &str) -> Lookup {
    let s2 = 2.0_f64.sqrt();
    match id {
        "ball-flat-deleted" => del_at(
            dif(ball_b(5.0), bx([-6.0, -6.0, 3.0], [12.0, 12.0, 6.0])),
            vec![at3(0.0, 0.0, 3.0)],
        ),
        "ball-on-plate-root-bevel-deleted" => del_at(
            rvc(vec![
                ln([0.0, -2.0], [8.0, -2.0]),
                ln([8.0, -2.0], [8.0, 0.0]),
                ln([8.0, 0.0], [4.0, 0.0]),
                ln([4.0, 0.0], [3.0, 1.0]),
                arc([0.0, 1.0], [3.0, 1.0], [0.0, 4.0], true),
                ln([0.0, 4.0], [0.0, -2.0]),
            ]),
            vec![rzp([3.5, 0.5])],
        ),
        "ball-on-plate-root-round-deleted" => del_at(
            rvc(vec![
                ln([0.0, -2.0], [8.0, -2.0]),
                ln([8.0, -2.0], [8.0, 0.0]),
                ln([8.0, 0.0], [4.0, 0.0]),
                arc([4.0, 1.0], [4.0, 0.0], [3.0, 1.0], false),
                arc([0.0, 1.0], [3.0, 1.0], [0.0, 4.0], true),
                ln([0.0, 4.0], [0.0, -2.0]),
            ]),
            vec![rzp([4.0 - R2, 1.0 - R2])],
        ),
        "blind-bore-floor-bevel-deleted" => del_at(
            dif(
                bx([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
                rvp(&[[0.0, 4.0], [3.0, 4.0], [4.0, 5.0], [4.0, 11.0], [0.0, 11.0]]),
            ),
            vec![rzp([3.5, 4.5])],
        ),
        "blind-bore-floor-round-deleted" => del_at(
            dif(
                bx([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
                rvc(vec![
                    ln([0.0, 4.0], [3.0, 4.0]),
                    arc([3.0, 5.0], [3.0, 4.0], [4.0, 5.0], true),
                    ln([4.0, 5.0], [4.0, 11.0]),
                    ln([4.0, 11.0], [0.0, 11.0]),
                    ln([0.0, 11.0], [0.0, 4.0]),
                ]),
            ),
            vec![rzp([3.0 + R2, 5.0 - R2])],
        ),
        "block-bevel-deleted" => del_at(
            B::Base(solid(xz_prism(
                &[
                    [0.0, 0.0],
                    [20.0, 0.0],
                    [20.0, 7.0],
                    [17.0, 10.0],
                    [0.0, 10.0],
                ],
                0.0,
                10.0,
            ))),
            vec![at3(18.5, 5.0, 8.5)],
        ),
        "block-edge-round-deleted" => del_round(plan(
            blk([0.0; 3], [20.0, 10.0, 10.0]),
            vec![round_edges(vec![at3(20.0, 5.0, 10.0)], 2.0)],
        )),
        "block-top-moved-up" => edit(
            dif(
                bx([0.0; 3], [40.0, 30.0, 10.0]),
                cy([20.0, 15.0, -1.0], 5.0, 12.0),
            ),
            vec![step(
                vec![at3(2.0, 2.0, 10.0)],
                Act::Translate([0.0, 0.0, 6.0]),
            )],
            false,
        ),
        "block-two-rounds-deleted" => del_round(plan(
            blk([0.0; 3], [20.0, 10.0, 10.0]),
            vec![round_edges(
                vec![at3(10.0, 0.0, 10.0), at3(10.0, 10.0, 10.0)],
                2.0,
            )],
        )),
        "boss-deleted" => del_at(
            rvp(&[
                [0.0, -4.0],
                [8.0, -4.0],
                [8.0, 0.0],
                [3.0, 0.0],
                [3.0, 8.0],
                [0.0, 8.0],
            ]),
            vec![rzp([3.0, 4.0]), rzp([1.5, 8.0])],
        ),
        "boss-root-round-deleted" => del_at(
            rvc(vec![
                ln([0.0, -4.0], [8.0, -4.0]),
                ln([8.0, -4.0], [8.0, 0.0]),
                ln([8.0, 0.0], [4.0, 0.0]),
                arc([4.0, 1.0], [4.0, 0.0], [3.0, 1.0], false),
                ln([3.0, 1.0], [3.0, 8.0]),
                ln([3.0, 8.0], [0.0, 8.0]),
                ln([0.0, 8.0], [0.0, -4.0]),
            ]),
            vec![rzp([4.0 - R2, 1.0 - R2])],
        ),
        "box-every-round-deleted" => del_round(plan(
            blk([0.0; 3], [20.0, 16.0, 12.0]),
            vec![St::Blend {
                asks: vec![Ask {
                    pick: Pick::All,
                    meas: Meas::Round(2.0),
                }],
                facet: false,
            }],
        )),
        "countersink-deleted" => del_at(
            dif(
                bx([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
                rvp(&[
                    [0.0, -1.0],
                    [2.0, -1.0],
                    [2.0, 8.0],
                    [5.0, 11.0],
                    [0.0, 11.0],
                ]),
            ),
            vec![rzp([3.0, 9.0])],
        ),
        "cube-corner-rounds-deleted" => del_round(plan(
            blk([0.0; 3], [10.0; 3]),
            vec![round_edges(
                vec![
                    at3(5.0, 10.0, 10.0),
                    at3(10.0, 5.0, 10.0),
                    at3(10.0, 10.0, 5.0),
                ],
                2.0,
            )],
        )),
        "cylinder-both-rims-rounds-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 2.0),
                ([6.0, 10.0], 2.0),
                ([0.0, 10.0], 0.0),
            ];
            del_at(rv(&c), vec![rzp(mid(&c, 1)), rzp(mid(&c, 2))])
        }
        "cylinder-rim-bevel-deleted" => del_at(
            rvp(&[[0.0, 0.0], [6.0, 0.0], [6.0, 8.0], [4.0, 10.0], [0.0, 10.0]]),
            vec![rzp([5.0, 9.0])],
        ),
        "cylinder-rim-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 0.0),
                ([6.0, 10.0], 2.0),
                ([0.0, 10.0], 0.0),
            ];
            del_at(rv(&c), vec![rzp(mid(&c, 2))])
        }
        // The seamed bases (CO34): the part above the rim is built with its frame turned about
        // the axis, so its surface's seam is off the lower part's; their union has the rim as
        // two edges, the round of the rim two faces, and both are deleted.
        "domed-post-cap-turned-rounds-deleted" => {
            // the ball about (0, 0, 3) cut to z >= 6 (the cap), united with the cylinder
            edit(
                plan(
                    turned_part([0.0, 0.0, 3.0], 1.5, Shape::Sphere { radius: 5.0 }),
                    vec![
                        St::Bool(Op::Intersection, blk([-6.0, -6.0, 6.0], [12.0, 12.0, 3.0])),
                        St::Bool(Op::Union, cyl([0.0; 3], 4.0, 6.0)),
                        round_rim(6.0, 4.0, 1.0),
                    ],
                ),
                vec![Step {
                    sel: Sel::Torus,
                    act: Act::Delete,
                }],
                false,
            )
        }
        "double-frustum-turned-rounds-deleted" => edit(
            plan(
                turned_part(
                    [0.0, 0.0, 4.0],
                    2.0,
                    Shape::Cone {
                        radii: [5.0, 2.0],
                        height: 4.0,
                    },
                ),
                vec![
                    St::Bool(
                        Op::Union,
                        Solid::Part(Part {
                            frame: world([0.0; 3]),
                            shape: Shape::Cone {
                                radii: [3.0, 5.0],
                                height: 4.0,
                            },
                        }),
                    ),
                    round_rim(4.0, 5.0, 1.0),
                ],
            ),
            vec![Step {
                sel: Sel::Torus,
                act: Act::Delete,
            }],
            false,
        ),
        "turned-post-cone-turned-rounds-deleted" => edit(
            plan(
                turned_part(
                    [0.0, 0.0, 6.0],
                    1.0,
                    Shape::Cone {
                        radii: [5.0, 2.0],
                        height: 4.0,
                    },
                ),
                vec![
                    St::Bool(Op::Union, cyl([0.0; 3], 5.0, 6.0)),
                    round_rim(6.0, 5.0, 1.0),
                ],
            ),
            vec![Step {
                sel: Sel::Torus,
                act: Act::Delete,
            }],
            false,
        ),
        "domed-post-round-deleted" => {
            let k7 = 7.0_f64.sqrt();
            let (cz, t) = (3.0 + k7, [3.75, 3.0 + 1.25 * k7]);
            let (dx, dz): (f64, f64) = (1.0 + 0.75, 0.25 * k7);
            let l = dx.hypot(dz);
            del_at(
                rvc(vec![
                    ln([0.0, 0.0], [4.0, 0.0]),
                    ln([4.0, 0.0], [4.0, cz]),
                    arc([3.0, cz], [4.0, cz], t, true),
                    arc([0.0, 3.0], t, [0.0, 8.0], true),
                    ln([0.0, 8.0], [0.0, 0.0]),
                ]),
                vec![rzp([3.0 + dx / l, cz + dz / l])],
            )
        }
        "double-frustum-ridge-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([3.0, 0.0], 0.0),
                ([5.0, 4.0], 1.0),
                ([2.0, 8.0], 0.0),
                ([0.0, 8.0], 0.0),
            ];
            del_at(rv(&c), vec![rzp(mid(&c, 2))])
        }
        "flat-cone-foot-round-deleted" => {
            let c = [([0.0, 0.0], 0.0), ([6.5, 0.0], 0.15), ([0.0, 3.5], 0.0)];
            del_at(rv(&c), vec![rzp(mid(&c, 1))])
        }
        "frustum-flat-deleted" => del_at(
            dif(
                rvp(&[[0.0, 0.0], [6.0, 0.0], [3.0, 20.0], [0.0, 20.0]]),
                bx([-7.0, -7.0, -1.0], [14.0, 3.0, 22.0]),
            ),
            vec![at3(0.0, -4.0, 5.0)],
        ),
        "frustum-rim-bevel-deleted" => del_at(
            rvp(&[[0.0, 0.0], [6.0, 0.0], [3.5, 5.0], [2.0, 6.0], [0.0, 6.0]]),
            vec![rzp([2.75, 5.5])],
        ),
        "frustum-rim-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 0.0),
                ([3.0, 6.0], 1.0),
                ([0.0, 6.0], 0.0),
            ];
            del_at(rv(&c), vec![rzp(mid(&c, 2))])
        }
        "frustum-ring-groove-deleted" => del_at(
            rvp(&[
                [0.0, 0.0],
                [6.0, 0.0],
                [4.8, 8.0],
                [4.0, 8.0],
                [4.0, 12.0],
                [4.2, 12.0],
                [3.0, 20.0],
                [0.0, 20.0],
            ]),
            vec![rzp([4.0, 10.0]), rzp([4.4, 8.0]), rzp([4.1, 12.0])],
        ),
        "half-torus-both-rims-rounds-deleted" | "half-torus-outer-rim-round-deleted" => {
            let both = id.starts_with("half-torus-both");
            let o = [6.0 + s2, 0.5];
            let i = [6.0 - s2, 0.5];
            let to = [6.0 + s2 * 4.0 / 3.0, 2.0 / 3.0];
            let ti = [6.0 - s2 * 4.0 / 3.0, 2.0 / 3.0];
            let towards = |c: Pt2, corner: Pt2| {
                let (dx, dz) = (corner[0] - c[0], corner[1] - c[1]);
                let l = dx.hypot(dz);
                [c[0] + 0.5 * dx / l, c[1] + 0.5 * dz / l]
            };
            let mut prof = Vec::new();
            let mut at = vec![rzp(towards(o, [8.0, 0.0]))];
            if both {
                prof.push(ln([6.0 - s2, 0.0], [6.0 + s2, 0.0]));
                prof.push(arc(o, [6.0 + s2, 0.0], to, true));
                prof.push(arc([6.0, 0.0], to, ti, true));
                prof.push(arc(i, ti, [6.0 - s2, 0.0], true));
                at.push(rzp(towards(i, [4.0, 0.0])));
            } else {
                prof.push(ln([4.0, 0.0], [6.0 + s2, 0.0]));
                prof.push(arc(o, [6.0 + s2, 0.0], to, true));
                prof.push(arc([6.0, 0.0], to, [4.0, 0.0], true));
            }
            del_at(rvc(prof), at)
        }
        "hemisphere-rim-round-deleted" => {
            let k = 15.0_f64.sqrt();
            let c = [k, 1.0];
            let t = [k * 1.25, 1.25];
            let (dx, dz) = (5.0 - c[0], -1.0);
            let l = dx.hypot(dz);
            del_at(
                rvc(vec![
                    ln([0.0, 0.0], [k, 0.0]),
                    arc(c, [k, 0.0], t, true),
                    arc([0.0, 0.0], t, [0.0, 5.0], true),
                    ln([0.0, 5.0], [0.0, 0.0]),
                ]),
                vec![rzp([c[0] + dx / l, c[1] + dz / l])],
            )
        }
        "hole-both-rim-rounds-deleted" => del_at(
            plan(
                blk([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
                vec![
                    St::Bool(Op::Difference, cyl([0.0, 0.0, -1.0], 2.0, 12.0)),
                    St::Blend {
                        asks: vec![Ask {
                            pick: Pick::Circle(vec![
                                ([0.0, 0.0, 10.0], 2.0),
                                ([0.0, 0.0, 0.0], 2.0),
                            ]),
                            meas: Meas::Round(1.0),
                        }],
                        facet: false,
                    },
                ],
            ),
            vec![rzp([3.0 - R2, 9.0 + R2]), rzp([3.0 - R2, 1.0 - R2])],
        ),
        "hole-deleted" => del_at(
            dif(
                bx([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
                cy([0.0, 0.0, -1.0], 3.0, 12.0),
            ),
            vec![rzp([3.0, 5.0])],
        ),
        "hole-rim-round-deleted" => del_at(
            plan(
                blk([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
                vec![
                    St::Bool(Op::Difference, cyl([0.0, 0.0, -1.0], 2.0, 12.0)),
                    St::Blend {
                        asks: vec![Ask {
                            pick: Pick::Circle(vec![([0.0, 0.0, 10.0], 2.0)]),
                            meas: Meas::Round(1.0),
                        }],
                        facet: false,
                    },
                ],
            ),
            vec![rzp([3.0 - R2, 9.0 + R2])],
        ),
        "hole-widened" => edit(
            dif(
                bx([0.0; 3], [40.0, 30.0, 8.0]),
                cy([20.0, 15.0, -1.0], 5.0, 10.0),
            ),
            vec![step(vec![at3(25.0, 15.0, 4.0)], Act::Offset(-2.0))],
            true,
        ),
        "holes-widened-until-merged" => edit(
            dif(
                dif(
                    bx([0.0; 3], [40.0, 30.0, 8.0]),
                    cy([15.0, 15.0, -1.0], 3.0, 10.0),
                ),
                cy([25.0, 15.0, -1.0], 3.0, 10.0),
            ),
            vec![step(
                vec![at3(18.0, 15.0, 4.0), at3(22.0, 15.0, 4.0)],
                Act::Offset(-3.0),
            )],
            true,
        ),
        "hub-keyway-deleted" => del_at(
            dif(
                rvp(&[[4.0, 0.0], [10.0, 0.0], [10.0, 20.0], [4.0, 20.0]]),
                bx([-1.0, -5.0, -1.0], [2.0, 5.0, 22.0]),
            ),
            vec![
                at3(0.0, -5.0, 10.0),
                at3(1.0, -4.5, 10.0),
                at3(-1.0, -4.5, 10.0),
            ],
        ),
        "l-block-inside-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([20.0, 0.0], 0.0),
                ([20.0, 5.0], 0.0),
                ([5.0, 5.0], 2.0),
                ([5.0, 15.0], 0.0),
                ([0.0, 15.0], 0.0),
            ];
            let m = mid(&c, 3);
            del_at(pr(rounded(&c), 0.0, 8.0), vec![at3(m[0], m[1], 4.0)])
        }
        "l-block-riser-moved" => edit(
            B::Base(solid(xz_prism(
                &[
                    [0.0, 0.0],
                    [40.0, 0.0],
                    [40.0, 10.0],
                    [15.0, 10.0],
                    [15.0, 30.0],
                    [0.0, 30.0],
                ],
                0.0,
                20.0,
            ))),
            vec![step(
                vec![at3(15.0, 10.0, 20.0)],
                Act::Translate([10.0, 0.0, 0.0]),
            )],
            false,
        ),
        "l-block-step-deleted" => del_at(
            pr(poly(&l_outline(20.0, 5.0, 5.0)), 0.0, 8.0),
            vec![at3(5.0, 10.0, 4.0), at3(12.0, 5.0, 4.0)],
        ),
        "open-slot-deleted" => del_at(
            dif(
                bx([0.0; 3], [20.0, 10.0, 10.0]),
                pr(
                    vec![
                        ln([8.0, -1.0], [12.0, -1.0]),
                        ln([12.0, -1.0], [12.0, 5.0]),
                        arc([10.0, 5.0], [12.0, 5.0], [8.0, 5.0], true),
                        ln([8.0, 5.0], [8.0, -1.0]),
                    ],
                    -1.0,
                    12.0,
                ),
            ),
            vec![at3(8.0, 2.0, 5.0), at3(12.0, 2.0, 5.0), at3(10.0, 7.0, 5.0)],
        ),
        "rounded-block-top-moved-up" => edit(
            plan(
                blk([0.0; 3], [40.0, 30.0, 10.0]),
                vec![round_edges(vec![at3(20.0, 30.0, 10.0)], 3.0)],
            ),
            vec![step(
                vec![
                    at3(10.0, 10.0, 10.0),
                    at3(20.0, 27.0 + 3.0 * R2, 7.0 + 3.0 * R2),
                ],
                Act::Translate([0.0, 0.0, 6.0]),
            )],
            false,
        ),
        "rounded-box-top-rim-chain-deleted" => {
            let mut at = vec![
                at3(10.0, 1.0 - R2, 7.0 + R2),
                at3(10.0, 11.0 + R2, 7.0 + R2),
                at3(1.0 - R2, 6.0, 7.0 + R2),
                at3(19.0 + R2, 6.0, 7.0 + R2),
            ];
            let out = (2.0 + R2) * R2;
            for (cx, cy_, sx, sy) in [
                (3.0, 3.0, -1.0, -1.0),
                (17.0, 3.0, 1.0, -1.0),
                (17.0, 9.0, 1.0, 1.0),
                (3.0, 9.0, -1.0, 1.0),
            ] {
                at.push(at3(cx + sx * out, cy_ + sy * out, 7.0 + R2));
            }
            del_at(
                plan(
                    blk([0.0; 3], [20.0, 12.0, 8.0]),
                    vec![
                        round_edges(
                            vec![
                                at3(0.0, 0.0, 4.0),
                                at3(20.0, 0.0, 4.0),
                                at3(20.0, 12.0, 4.0),
                                at3(0.0, 12.0, 4.0),
                            ],
                            3.0,
                        ),
                        St::Blend {
                            asks: vec![Ask {
                                pick: Pick::Where(|s| s.iter().all(|p| (p[2] - 8.0).abs() < 1e-9)),
                                meas: Meas::Round(1.0),
                            }],
                            facet: false,
                        },
                    ],
                ),
                at,
            )
        }
        "rounded-frustum-rounds-deleted" | "rounded-frustum-top-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 1.5),
                ([3.0, 6.0], 1.5),
                ([0.0, 6.0], 0.0),
            ];
            let mut at = vec![rzp(mid(&c, 2))];
            if id == "rounded-frustum-rounds-deleted" {
                at.push(rzp(mid(&c, 1)));
            }
            del_at(rv(&c), at)
        }
        "shaft-flat-deleted" => del_at(
            dif(shaft(), bx([-6.0, -6.0, -1.0], [12.0, 2.0, 22.0])),
            vec![at3(0.0, -4.0, 10.0)],
        ),
        "shaft-open-keyway-deleted" => del_at(
            dif(shaft(), bx([-1.0, -6.0, 8.0], [2.0, 3.0, 13.0])),
            vec![
                at3(0.0, -3.0, 15.0),
                at3(1.0, -4.0, 15.0),
                at3(-1.0, -4.0, 15.0),
                at3(0.0, -4.0, 8.0),
            ],
        ),
        "shaft-ring-groove-deleted" => del_at(
            rvp(&[
                [0.0, 0.0],
                [5.0, 0.0],
                [5.0, 8.0],
                [4.0, 8.0],
                [4.0, 12.0],
                [5.0, 12.0],
                [5.0, 20.0],
                [0.0, 20.0],
            ]),
            vec![rzp([4.0, 10.0]), rzp([4.5, 8.0]), rzp([4.5, 12.0])],
        ),
        "shaft-round-groove-deleted" => del_at(
            rvc(vec![
                ln([0.0, 0.0], [5.0, 0.0]),
                ln([5.0, 0.0], [5.0, 8.5]),
                arc([5.0, 10.0], [5.0, 8.5], [5.0, 11.5], false),
                ln([5.0, 11.5], [5.0, 20.0]),
                ln([5.0, 20.0], [0.0, 20.0]),
                ln([0.0, 20.0], [0.0, 0.0]),
            ]),
            vec![rzp([3.5, 10.0])],
        ),
        "shaft-two-flats-deleted" => del_at(
            dif(
                dif(shaft(), bx([4.0, -6.0, -1.0], [2.0, 12.0, 22.0])),
                bx([-6.0, -6.0, -1.0], [2.0, 12.0, 22.0]),
            ),
            vec![at3(4.0, 0.0, 10.0), at3(-4.0, 0.0, 10.0)],
        ),
        "shaft-v-groove-deleted" => del_at(
            rvp(&[
                [0.0, 0.0],
                [5.0, 0.0],
                [5.0, 8.0],
                [3.0, 10.0],
                [5.0, 12.0],
                [5.0, 20.0],
                [0.0, 20.0],
            ]),
            vec![rzp([4.0, 9.0]), rzp([4.0, 11.0])],
        ),
        "side-notch-deleted" => del_at(
            dif(
                bx([0.0; 3], [20.0, 10.0, 10.0]),
                cy([10.0, 0.0, -1.0], 3.0, 12.0),
            ),
            vec![at3(10.0, 3.0, 5.0)],
        ),
        "tube-bore-ring-groove-deleted" => del_at(
            rvp(&[
                [4.0, 0.0],
                [10.0, 0.0],
                [10.0, 20.0],
                [4.0, 20.0],
                [4.0, 12.0],
                [6.0, 12.0],
                [6.0, 8.0],
                [4.0, 8.0],
            ]),
            vec![rzp([6.0, 10.0]), rzp([5.0, 12.0]), rzp([5.0, 8.0])],
        ),
        "turned-post-round-deleted" => {
            let c = [
                ([0.0, 0.0], 0.0),
                ([5.0, 0.0], 0.0),
                ([5.0, 6.0], 1.0),
                ([2.0, 10.0], 0.0),
                ([0.0, 10.0], 0.0),
            ];
            del_at(rv(&c), vec![rzp(mid(&c, 2))])
        }
        _ => Lookup::No("no recipe"),
    }
}

// ---------------------------------------------------------------------------------------
// Draft

fn draft_lookup(id: &str) -> Lookup {
    let sides_box = |o: Pt, s: Pt, z: f64| -> Vec<Pt> {
        vec![
            [o[0], o[1] + s[1] / 2.0, z],
            [o[0] + s[0], o[1] + s[1] / 2.0, z],
            [o[0] + s[0] / 2.0, o[1], z],
            [o[0] + s[0] / 2.0, o[1] + s[1], z],
        ]
    };
    match id {
        "boss-on-plate" => drafted(
            uni(
                bx([-20.0, -20.0, 0.0], [40.0, 40.0, 5.0]),
                cy([0.0, 0.0, 5.0], 8.0, 12.0),
            ),
            vec![rz(8.0, 11.0)],
            5.0,
            4.0,
        ),
        "box-about-its-middle" => drafted(
            bx([0.0; 3], [20.0, 12.0, 10.0]),
            sides_box([0.0; 3], [20.0, 12.0, 10.0], 5.0),
            5.0,
            5.0,
        ),
        "box-cross-drilled" => drafted(
            dif(
                bx([0.0; 3], [30.0, 20.0, 20.0]),
                B::Base(solid(Solid::Part(Part {
                    frame: placed([-1.0, 10.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    shape: Shape::Cylinder {
                        radius: 4.0,
                        height: 32.0,
                    },
                }))),
            ),
            vec![at3(0.0, 3.0, 3.0), at3(30.0, 3.0, 3.0)],
            0.0,
            8.0,
        ),
        "box-four-sides" => drafted(
            bx([0.0; 3], [20.0, 12.0, 10.0]),
            sides_box([0.0; 3], [20.0, 12.0, 10.0], 5.0),
            0.0,
            5.0,
        ),
        "box-one-side" => drafted(
            bx([0.0; 3], [20.0, 12.0, 10.0]),
            vec![at3(20.0, 6.0, 5.0)],
            0.0,
            10.0,
        ),
        "box-outward" => drafted(
            bx([0.0; 3], [20.0, 12.0, 10.0]),
            sides_box([0.0; 3], [20.0, 12.0, 10.0], 5.0),
            0.0,
            -5.0,
        ),
        "box-top-drafted-away" => drafted(
            bx([0.0; 3], [30.0, 10.0, 10.0]),
            sides_box([0.0; 3], [30.0, 10.0, 10.0], 5.0),
            0.0,
            30.0,
        ),
        "cylinder-parted-both-ways" => edit(
            rvp(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0],
                [10.0, 20.0],
                [0.0, 20.0],
            ]),
            vec![
                step(
                    vec![rz(10.0, 15.0)],
                    Act::Draft {
                        z0: 10.0,
                        deg: 3.0,
                        down: false,
                    },
                ),
                step(
                    vec![rz(10.0, 5.0)],
                    Act::Draft {
                        z0: 10.0,
                        deg: 3.0,
                        down: true,
                    },
                ),
            ],
            true,
        ),
        "hole-tapered" => drafted(
            dif(
                bx([-15.0, -15.0, 0.0], [30.0, 30.0, 20.0]),
                cy([0.0, 0.0, -1.0], 6.0, 22.0),
            ),
            vec![rz(6.0, 10.0)],
            0.0,
            3.0,
        ),
        "l-block-sides" => {
            let o = l_outline(30.0, 10.0, 10.0);
            drafted(pr(poly(&o), 0.0, 12.0), side_points(&o, 6.0), 0.0, 6.0)
        }
        "l-block-sides-drafted-until-its-arms-close" => {
            let o = l_outline(20.0, 5.0, 5.0);
            drafted(pr(poly(&o), 0.0, 8.0), side_points(&o, 4.0), 0.0, 30.0)
        }
        "pocket-walls" => drafted(
            dif(
                bx([0.0; 3], [40.0, 30.0, 15.0]),
                bx([8.0, 8.0, 5.0], [24.0, 14.0, 11.0]),
            ),
            vec![
                at3(8.0, 15.0, 10.0),
                at3(32.0, 15.0, 10.0),
                at3(20.0, 8.0, 10.0),
                at3(20.0, 22.0, 10.0),
            ],
            5.0,
            5.0,
        ),
        "rounded-box-sides" => {
            let c = [
                ([0.0, 0.0], 4.0),
                ([30.0, 0.0], 4.0),
                ([30.0, 20.0], 4.0),
                ([0.0, 20.0], 4.0),
            ];
            let k = 4.0 * R2;
            let mut at = vec![
                at3(15.0, 0.0, 5.0),
                at3(30.0, 10.0, 5.0),
                at3(15.0, 20.0, 5.0),
                at3(0.0, 10.0, 5.0),
            ];
            for (x, y, sx, sy) in [
                (4.0, 4.0, -1.0, -1.0),
                (26.0, 4.0, 1.0, -1.0),
                (26.0, 16.0, 1.0, 1.0),
                (4.0, 16.0, -1.0, 1.0),
            ] {
                at.push(at3(x + sx * k, y + sy * k, 5.0));
            }
            drafted(pr(rounded(&c), 0.0, 10.0), at, 0.0, 5.0)
        }
        "rounded-pocket-walls" => {
            let c = [
                ([8.0, 8.0], 4.0),
                ([32.0, 8.0], 4.0),
                ([32.0, 22.0], 4.0),
                ([8.0, 22.0], 4.0),
            ];
            let k = 4.0 * R2;
            let mut at = vec![
                at3(8.0, 15.0, 10.0),
                at3(32.0, 15.0, 10.0),
                at3(20.0, 8.0, 10.0),
                at3(20.0, 22.0, 10.0),
            ];
            for (x, y, sx, sy) in [
                (12.0, 12.0, -1.0, -1.0),
                (28.0, 12.0, 1.0, -1.0),
                (28.0, 18.0, 1.0, 1.0),
                (12.0, 18.0, -1.0, 1.0),
            ] {
                at.push(at3(x + sx * k, y + sy * k, 10.0));
            }
            drafted(
                dif(bx([0.0; 3], [40.0, 30.0, 15.0]), pr(rounded(&c), 5.0, 11.0)),
                at,
                5.0,
                5.0,
            )
        }
        "t-block-sides-drafted-until-its-bar-and-stem-close" => {
            let o = [
                [0.0, 0.0],
                [20.0, 0.0],
                [20.0, 4.0],
                [13.0, 4.0],
                [13.0, 16.0],
                [7.0, 16.0],
                [7.0, 4.0],
                [0.0, 4.0],
            ];
            drafted(pr(poly(&o), 0.0, 8.0), side_points(&o, 4.0), 0.0, 45.0)
        }
        _ => Lookup::No("no recipe"),
    }
}

// ---------------------------------------------------------------------------------------
// Sweep and loft

fn make(f: fn(Document) -> Result<Brep, String>) -> Lookup {
    edit(B::Make(f), Vec::new(), false)
}
fn lacks(why: &'static str) -> Lookup {
    edit(B::Lacks(why), Vec::new(), false)
}

fn frm(o: Pt, z: Pt, x: Pt) -> Result<NFrame, String> {
    NFrame::new(
        XP3::new(o[0], o[1], o[2]),
        XV3::new(z[0], z[1], z[2]),
        XV3::new(x[0], x[1], x[2]),
    )
    .ok_or_else(|| "frame".to_string())
}

fn p2(x: f64, y: f64) -> P2n {
    P2n::new(x, y)
}

fn segs(pts: &[Pt2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

fn square_at(h: f64) -> Vec<Pt2> {
    vec![[-h, -h], [h, -h], [h, h], [-h, h]]
}

fn disk(c: Pt2, r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(c[0], c[1]), r, Sense::Forward)]
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, doc: Document) -> Result<Region, String> {
    Region::new(outer, holes, doc.resolution()).map_err(|_| "base:region".to_string())
}

fn unit3(v: Pt) -> Pt {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / l, v[1] / l, v[2] / l]
}

fn xp(p: Pt) -> XP3 {
    XP3::new(p[0], p[1], p[2])
}

fn swept(prof: &Region, frame: &NFrame, pieces: &[Piece], doc: Document) -> Result<Brep, String> {
    let path = Path::new(pieces, doc.resolution()).map_err(|e| deep_name(&e))?;
    sweep(
        prof,
        frame,
        &path,
        &PathFrame::Shaped(scx_make::Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))
}

fn line(a: Pt, b: Pt) -> Piece {
    Piece::Line {
        from: xp(a),
        to: xp(b),
    }
}

fn polyline(pts: &[Pt]) -> Vec<Piece> {
    pts.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn z_arc(deg: f64) -> Piece {
    Piece::Arc {
        centre: XP3::new(0.0, 0.0, 0.0),
        axis: XV3::new(0.0, 0.0, 1.0).normalized().expect("unit"),
        start: XP3::new(10.0, 0.0, 0.0),
        angle: deg.to_radians(),
    }
}

/// The section's frame at the arc's start: square to the path, the world x as its x.
fn arc_start() -> Result<NFrame, String> {
    frm([10.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])
}

fn circle_arc(deg: f64, doc: Document) -> Result<Brep, String> {
    let r = region(disk([0.0, 0.0], 2.0), Vec::new(), doc)?;
    swept(&r, &arc_start()?, &[z_arc(deg)], doc)
}

fn helix_pipe(turns: f64, doc: Document) -> Result<Brep, String> {
    let rise = 5.0 / TAU;
    let tangent = unit3([0.0, 10.0, rise]);
    let r = region(disk([0.0, 0.0], 1.0), Vec::new(), doc)?;
    let helix = Piece::Helix {
        centre: XP3::new(0.0, 0.0, 0.0),
        axis: XV3::new(0.0, 0.0, 1.0).normalized().expect("unit"),
        start: XP3::new(10.0, 0.0, 0.0),
        angle: turns * TAU,
        rise,
    };
    swept(
        &r,
        &frm([10.0, 0.0, 0.0], tangent, [1.0, 0.0, 0.0])?,
        &[helix],
        doc,
    )
}

/// A Boolean of two made bodies; its refusal is the Boolean's, not the base's.
fn boolean_of(body: &Brep, tool: &Brep, op: Op, doc: Document) -> Result<Brep, String> {
    scx_cut(body, tool, op, doc).map_err(|e| e.replacen("base:", "boolean:", 1))
}

fn union_with(body: Brep, tool: &Brep, doc: Document) -> Result<Brep, String> {
    boolean_of(&body, tool, Op::Union, doc)
}

fn ball_at(c: Pt, r: f64, doc: Document) -> Result<Brep, String> {
    super::scx_part(
        &Part {
            frame: world(c),
            shape: Shape::Sphere { radius: r },
        },
        doc,
    )
}

fn along(from: Pt, dir: Pt, r: f64, h: f64, doc: Document) -> Result<Brep, String> {
    let helper = if dir[0].abs() <= dir[1].abs() && dir[0].abs() <= dir[2].abs() {
        [1.0, 0.0, 0.0]
    } else if dir[1].abs() <= dir[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let d = dir[0] * helper[0] + dir[1] * helper[1] + dir[2] * helper[2];
    let x = unit3([
        helper[0] - d * dir[0],
        helper[1] - d * dir[1],
        helper[2] - d * dir[2],
    ]);
    super::scx_part(
        &Part {
            frame: placed(from, dir, x),
            shape: Shape::Cylinder {
                radius: r,
                height: h,
            },
        },
        doc,
    )
}

fn helical_pipe_round_ends(doc: Document) -> Result<Brep, String> {
    let pipe = helix_pipe(3.0, doc)?;
    let pipe = union_with(pipe, &ball_at([10.0, 0.0, 0.0], 1.0, doc)?, doc)?;
    union_with(pipe, &ball_at([10.0, 0.0, 15.0], 1.0, doc)?, doc)
}

fn coil_with_rod(doc: Document) -> Result<Brep, String> {
    let r = region(disk([7.0, 0.75], 0.5), Vec::new(), doc)?;
    let f = frm([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
    let motion = Screw {
        pitch: 2.5,
        turns: 2.0,
        law: Vec::new(),
    };
    let coil = screw(
        &r,
        &f,
        scx_make::ScrewAxis::of(&f),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))?;
    let dir = unit3([-1.0, 2.5, 1.0]);
    union_with(coil, &along([2.5, -6.5, 0.5], dir, 2.0, 15.0, doc)?, doc)
}

fn duct_elbow(doc: Document) -> Result<Brep, String> {
    // the section in (rho, z): the 18 x 18 square about rho = 30 with a 14 x 14 hole
    let sq =
        |c: f64, h: f64| -> Vec<Pt2> { vec![[c - h, -h], [c + h, -h], [c + h, h], [c - h, h]] };
    let r = region(segs(&sq(30.0, 9.0)), vec![segs(&sq(30.0, 7.0))], doc)?;
    let f = frm([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
    scx_make::revolve(
        &r,
        &f,
        scx_make::Turn::Partial {
            from: 0.0,
            to: PI / 2.0,
        },
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))
}

fn loft_two(a: Section, b: Section, doc: Document) -> Result<Brep, String> {
    loft(
        &[a, b],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))
}

/// The convex hull of two convex sections on parallel planes: a sheet-metal transition
/// piece, flat triangles and trapezoids joined by cones (CO32).
fn hull_two(a: Section, b: Section, doc: Document) -> Result<Brep, String> {
    loft_hull(&[a, b], &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|e| deep_name(&e))
}

fn level_y(y: f64) -> Result<NFrame, String> {
    frm([0.0, y, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])
}

fn level_z(z: f64) -> Result<NFrame, String> {
    frm([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn hollow_reducer(doc: Document) -> Result<Brep, String> {
    let outer = loft_two(
        Section::new(level_y(0.0)?, segs(&square_at(12.0))),
        Section::new(level_y(40.0)?, segs(&square_at(6.0))),
        doc,
    )?;
    // the hole's half-width runs 10 - 0.15 y, carried a unit past each end
    let hole = loft_two(
        Section::new(level_y(-1.0)?, segs(&square_at(10.15))),
        Section::new(level_y(41.0)?, segs(&square_at(3.85))),
        doc,
    )?;
    boolean_of(&outer, &hole, Op::Difference, doc)
}

fn mitered_elbow(doc: Document) -> Result<Brep, String> {
    let r = region(segs(&square_at(5.0)), Vec::new(), doc)?;
    let k = 20.0 * 3.0_f64.sqrt();
    swept(
        &r,
        &frm([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])?,
        &polyline(&[[0.0; 3], [40.0, 0.0, 0.0], [20.0, k, 0.0]]),
        doc,
    )
}

fn picture_frame(doc: Document) -> Result<Brep, String> {
    // the section's (s, z) on the side y = -20 with the frame's y taken as -z
    let prof: Vec<Pt2> = vec![
        [0.0, -2.0],
        [3.0, -2.0],
        [3.0, 0.0],
        [8.0, 0.0],
        [8.0, -6.0],
        [0.0, -6.0],
    ];
    let r = region(segs(&prof), Vec::new(), doc)?;
    swept(
        &r,
        &frm([0.0, -20.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0])?,
        &polyline(&[
            [0.0, -20.0, 0.0],
            [30.0, -20.0, 0.0],
            [30.0, 20.0, 0.0],
            [-30.0, 20.0, 0.0],
            [-30.0, -20.0, 0.0],
            [0.0, -20.0, 0.0],
        ]),
        doc,
    )
}

fn pipe_on_cube_edges(doc: Document) -> Result<Brep, String> {
    let r = region(disk([0.0, 0.0], 2.0), Vec::new(), doc)?;
    swept(
        &r,
        &frm([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])?,
        &polyline(&[
            [0.0; 3],
            [30.0, 0.0, 0.0],
            [30.0, 30.0, 0.0],
            [30.0, 30.0, 30.0],
        ]),
        doc,
    )
}

/// A quarter turn of radius 30 about z from angle `from` (radians from x) through `angle`.
fn bend30(from: f64, angle: f64) -> Piece {
    let (s, c) = from.sin_cos();
    Piece::Arc {
        centre: XP3::new(0.0, 0.0, 0.0),
        axis: XV3::new(0.0, 0.0, 1.0).normalized().expect("unit"),
        start: XP3::new(30.0 * c, 30.0 * s, 0.0),
        angle,
    }
}

fn narrowing_bend(doc: Document) -> Result<Brep, String> {
    // The wall stays 2 thick, so the outside and the hole narrow by different laws: the
    // outside's half-width 9 -> 6 over the quarter turn, the hole's 7 -> 4, the hole carried
    // 6 degrees past each end at the same rate (half-width 7.2 -> 3.8) and subtracted.
    let along = |half: f64, scale: f64, from: f64, angle: f64| -> Result<Brep, String> {
        let r = region(segs(&square_at(half)), Vec::new(), doc)?;
        let (s, c) = from.sin_cos();
        let start = frm([30.0 * c, 30.0 * s, 0.0], [-s, c, 0.0], [c, s, 0.0])?;
        let path =
            Path::new(&[bend30(from, angle)], doc.resolution()).map_err(|e| deep_name(&e))?;
        let shaped = PathFrame::Shaped(scx_make::Shape {
            end_scale: scale,
            ..scx_make::Shape::PLAIN
        });
        sweep(&r, &start, &path, &shaped, &mut PlainCx::new().cx(&doc))
            .map(|m| m.body)
            .map_err(|e| deep_name(&e))
    };
    let six = 6.0_f64.to_radians();
    let outer = along(9.0, 6.0 / 9.0, 0.0, PI / 2.0)?;
    let hole = along(7.2, 3.8 / 7.2, -six, PI / 2.0 + 2.0 * six)?;
    boolean_of(&outer, &hole, Op::Difference, doc)
}

fn twisted_duct(doc: Document) -> Result<Brep, String> {
    let s = 10.0;
    let d = 12.0;
    // the square's corners A, B, C, D and the diamond's A', B', C', D' in each plane's (x, z)
    let sq = vec![[s, -s], [-s, -s], [-s, s], [s, s]];
    let di = vec![[0.0, -d], [-d, 0.0], [0.0, d], [d, 0.0]];
    // a frame with its z along +y and x along world x: its y is -z
    let flip = |p: &[Pt2]| -> Vec<Pt2> { p.iter().map(|q| [q[0], -q[1]]).collect() };
    loft_two(
        Section::new(level_y(0.0)?, segs(&flip(&sq))),
        Section::new(level_y(40.0)?, segs(&flip(&di))),
        doc,
    )
}

fn square_to_octagon(doc: Document) -> Result<Brep, String> {
    let oct = vec![
        [6.0, -14.0],
        [14.0, -6.0],
        [14.0, 6.0],
        [6.0, 14.0],
        [-6.0, 14.0],
        [-14.0, 6.0],
        [-14.0, -6.0],
        [-6.0, -14.0],
    ];
    hull_two(
        Section::new(level_z(0.0)?, segs(&square_at(20.0))),
        Section::new(level_z(30.0)?, segs(&oct)),
        doc,
    )
}

fn square_to_round_with(s: f64, doc: Document) -> Result<Brep, String> {
    hull_two(
        Section::new(level_z(0.0)?, segs(&square_at(20.0 * s))),
        Section::new(level_z(30.0 * s)?, disk([0.0, 0.0], 15.0 * s)),
        doc,
    )
}

fn square_to_round(doc: Document) -> Result<Brep, String> {
    square_to_round_with(1.0, doc)
}

fn square_to_round_big(doc: Document) -> Result<Brep, String> {
    square_to_round_with(3.0, doc)
}

fn bezier(points: Vec<[f64; 3]>) -> Result<NurbsCurve<3>, String> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    let kv = KnotVector::new(d, knots).map_err(|_| "base:knots".to_string())?;
    NurbsCurve::new(kv, points, None).map_err(|_| "base:curve".to_string())
}

fn pinched_slab(doc: Document) -> Result<Brep, String> {
    let guide = [
        [12.0, 3.2, 0.0],
        [18.0, -2.8, 8.0],
        [15.0, 0.2, 19.0],
        [3.0, 12.2, 24.0],
    ];
    let mut rails = Vec::new();
    for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
        rails.push(bezier(
            guide.iter().map(|p| [p[0] * sx, p[1] * sy, p[2]]).collect(),
        )?);
    }
    let rect = |a: f64, b: f64| segs(&[[-a, -b], [a, -b], [a, b], [-a, b]]);
    let tol = Accuracy::new(Length::from_mm(1e-4)).ok_or_else(|| "base:tol".to_string())?;
    loft_rails(
        &[
            Section::new(level_z(0.0)?, rect(12.0, 3.2)),
            Section::new(level_z(24.0)?, rect(3.0, 12.2)),
        ],
        &Loft::new(LoftRules::as_saved()),
        &rails,
        RailFit::Scale,
        tol,
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))
}

/// A loft through two sections held to spirals about the z axis (`CO32c`): one spiral per
/// corner of `base`, from its corner turning `turn` and sized by `scale` by the height `h`.
/// The top section is the base turned and sized, listed from the same corner, so each rail
/// runs from a corner to its own corner.
fn spiral_loft(base: &[Pt2], h: f64, turn: f64, scale: f64, doc: Document) -> Result<Brep, String> {
    let (c, s) = (turn.cos() * scale, turn.sin() * scale);
    let top: Vec<Pt2> = base
        .iter()
        .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1]])
        .collect();
    let axis = level_z(0.0)?;
    let spirals: Vec<Spiral> = base
        .iter()
        .map(|p| {
            let (r, a) = (p[0].hypot(p[1]), p[1].atan2(p[0]));
            Spiral {
                axis,
                radius: [r, r * scale],
                angle: [a, a + turn],
                height: [0.0, h],
            }
        })
        .collect();
    let tol = Accuracy::new(Length::from_mm(2e-5)).ok_or_else(|| "base:tol".to_string())?;
    loft_spirals(
        &[
            Section::new(level_z(0.0)?, segs(base)),
            Section::new(level_z(h)?, segs(&top)),
        ],
        &Loft::new(LoftRules::as_saved()),
        &spirals,
        RailFit::Scale,
        tol,
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| deep_name(&e))
}

fn twisted_tapering_square(doc: Document) -> Result<Brep, String> {
    spiral_loft(&square_at(15.0), 40.0, PI, 1.0 / 3.0, doc)
}

fn twisted_thin_blade(doc: Document) -> Result<Brep, String> {
    let rect = [[-20.0, -0.2], [20.0, -0.2], [20.0, 0.2], [-20.0, 0.2]];
    spiral_loft(&rect, 60.0, TAU, 1.0, doc)
}

fn sweep_lookup(id: &str) -> Lookup {
    match id {
        "circle-along-arc" => make(|d| circle_arc(90.0, d)),
        "circle-along-a-nearly-full-arc" => make(|d| circle_arc(350.0, d)),
        "square-along-a-nearly-full-arc" => make(|d| {
            let r = region(segs(&square_at(1.0)), Vec::new(), d)?;
            swept(&r, &arc_start()?, &[z_arc(350.0)], d)
        }),
        "helical-pipe" => make(|d| helix_pipe(3.0, d)),
        "helical-pipe-forty-turns" => make(|d| helix_pipe(40.0, d)),
        "helical-pipe-round-ends" => make(helical_pipe_round_ends),
        "coil-united-with-a-leaning-rod" => make(coil_with_rod),
        "duct-elbow" => make(duct_elbow),
        "hollow-reducer" => make(hollow_reducer),
        "mitered-elbow" => make(mitered_elbow),
        "mitered-picture-frame" => make(picture_frame),
        "mitered-pipe-on-cube-edges" => make(pipe_on_cube_edges),
        "narrowing-bend" => make(narrowing_bend),
        "round-cornered-pipe" => lacks("Lacks:CornerStyleRound"),
        "twisted-duct" => make(twisted_duct),
        _ => Lookup::No("no recipe"),
    }
}

fn loft_lookup(id: &str) -> Lookup {
    match id {
        "square-to-octagon" => make(square_to_octagon),
        "square-to-round" => make(square_to_round),
        "square-to-round-three-times-larger" => make(square_to_round_big),
        "slab-pinched-on-four-guides" => make(pinched_slab),
        "square-spire-on-four-guides" => lacks("Lacks:LoftToPoint"),
        "twisted-tapering-square" => make(twisted_tapering_square),
        "twisted-thin-blade" => make(twisted_thin_blade),
        _ => Lookup::No("no recipe"),
    }
}

// ---------------------------------------------------------------------------------------
// scx

fn scx_b(b: &B, doc: Document) -> Result<Brep, String> {
    match b {
        B::Base(base) => scx_base(base, doc),
        B::Do(a, op, t) => scx_cut(&scx_b(a, doc)?, &scx_b(t, doc)?, *op, doc),
        B::Plan(p) => super::blend_cases::scx_run(p),
        B::Make(f) => f(doc),
        B::Lacks(why) => Err((*why).to_string()),
    }
}

fn picked(body: &Brep, sel: &Sel) -> Result<Vec<FaceId>, String> {
    let mut out: Vec<FaceId> = Vec::new();
    match sel {
        Sel::At(pts) => {
            for p in pts {
                match scx_at(body, &[*p], EntityKind::Face)?.first() {
                    Some(Entity::Face(f)) => {
                        if !out.contains(f) {
                            out.push(*f);
                        }
                    }
                    _ => return Err("pick:face".to_string()),
                }
            }
        }
        Sel::Torus => {
            out.extend(
                body.faces()
                    .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                    .map(scx_brep::Face::id),
            );
        }
        Sel::NonPlanar => {
            out.extend(
                body.faces()
                    .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                    .map(scx_brep::Face::id),
            );
        }
    }
    if out.is_empty() {
        return Err("pick:none".to_string());
    }
    Ok(out)
}

fn scx_edit(c: &Edit) -> Result<Brep, String> {
    let doc = Document::default();
    let mut body = scx_b(&c.base, doc)?;
    for st in &c.steps {
        let faces = picked(&body, &st.sel)?;
        let mut scratch = Scratch::new();
        let settings = Settings::new().with_budget(1_000_000_000);
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        body = match &st.act {
            Act::Delete => delete_faces(&body, &faces, &mut cx)
                .map(|d| d.body)
                .map_err(|e| deep_name(&e))?,
            Act::Offset(d) => move_faces(&body, &faces, Motion::Offset(mm(*d)), &mut cx)
                .map(|d| d.body)
                .map_err(|e| deep_name(&e))?,
            Act::Translate(v) => move_faces(
                &body,
                &faces,
                Motion::Translate(XV3::new(v[0], v[1], v[2])),
                &mut cx,
            )
            .map(|d| d.body)
            .map_err(|e| deep_name(&e))?,
            Act::Draft { z0, deg, down } => {
                let f = NFrame::new(
                    XP3::new(0.0, 0.0, *z0),
                    XV3::new(0.0, 0.0, 1.0),
                    XV3::new(1.0, 0.0, 0.0),
                )
                .ok_or_else(|| "frame".to_string())?;
                let pull = XV3::new(0.0, 0.0, if *down { -1.0 } else { 1.0 })
                    .normalized()
                    .ok_or_else(|| "pull".to_string())?;
                draft_faces(
                    &body,
                    &faces,
                    &Plane::new(f),
                    pull,
                    scx_local::DraftAngle::FromFace(deg.to_radians()),
                    &mut cx,
                )
                .map(|d| d.body)
                .map_err(|e| deep_name(&e))?
            }
        };
    }
    Ok(body)
}

pub fn scx_run(c: &Edit) -> Result<Brep, String> {
    catch_unwind(AssertUnwindSafe(|| scx_edit(c))).unwrap_or_else(|_| Err("panic".to_string()))
}

// ---------------------------------------------------------------------------------------
// The pin

fn pin_b(b: &B) -> Result<ops::Body, String> {
    match b {
        B::Base(base) => pin_base(base),
        B::Do(a, op, t) => pin_cut(pin_b(a)?, pin_b(t)?, *op),
        B::Plan(plan) => super::blend_cases::pin_plan(plan),
        _ => Err("pin:no-recipe".to_string()),
    }
}

/// The record faces a step picks, with the order they index.
fn pin_sel(body: &ops::Body, sel: &Sel) -> Result<(ops::Order, Vec<usize>), String> {
    use solidcore_record::brep::Surface as S;
    let (record, order) = body.to_record().map_err(perr)?;
    let of_kind = |keep: fn(&S) -> bool| -> Vec<usize> {
        let picked = record.faces.iter().enumerate();
        picked
            .filter_map(|(i, f)| keep(&f.surface).then_some(i))
            .collect()
    };
    let faces = match sel {
        Sel::At(pts) => {
            let mut faces = Vec::new();
            for p in pts {
                let i = pin_one(body, *p, true)?;
                if !faces.contains(&i) {
                    faces.push(i);
                }
            }
            faces
        }
        Sel::NonPlanar => of_kind(|s| !matches!(s, S::Plane { .. })),
        Sel::Torus => of_kind(|s| matches!(s, S::Torus { .. })),
    };
    Ok((order, faces))
}

/// One of the pin's removals: a copy healed, or `None` for a selection it does not take.
type PinRemoval = fn(
    &ops::Body,
    &ops::Order,
    &[usize],
) -> ops::Result<Option<(ops::Body, ops::history::History)>>;

/// The pin's faces deleted with the gap healed. Its operations layer has no one entry: it
/// has four removals, each taking the selections it recognises and giving `None` for the
/// rest, so they are asked in turn (fillet chain, ring groove, neighbours extended, crossing
/// patches) and the first that builds is the answer; a removal's error passes to the next.
/// None building is the first error, named by its removal, else `pin:no-removal`.
fn pin_delete(body: &ops::Body, order: &ops::Order, faces: &[usize]) -> Result<ops::Body, String> {
    let mut first: Option<String> = None;
    let mut failed = |route: &str, e: ops::Error| {
        first.get_or_insert_with(|| format!("{route}:{}", perr(e)));
    };
    match ops::blend::delete_fillet_chain(body, order, faces) {
        Ok(Some(chain)) => match ops::Body::from_record(&chain.record, true) {
            Ok((b, _)) => return Ok(b),
            Err(e) => failed("fillet_chain", e),
        },
        Ok(None) => {}
        Err(e) => failed("fillet_chain", e),
    }
    let routes: [(&str, PinRemoval); 3] = [
        ("ring_groove", ops::trim::remove_ring_groove),
        (
            "extending_neighbours",
            ops::trim::remove_extending_neighbours,
        ),
        (
            "crossing_patches",
            ops::trim::remove_feature_with_crossing_patches,
        ),
    ];
    for (route, remove) in routes {
        match remove(body, order, faces) {
            Ok(Some((b, _))) => return Ok(b),
            Ok(None) => {}
            Err(e) => failed(route, e),
        }
    }
    Err(first.unwrap_or_else(|| "pin:no-removal".to_string()))
}

fn pin_edit(c: &Edit) -> Result<(f64, f64), String> {
    pin_fixes()?;
    let mut body = pin_b(&c.base)?;
    for st in &c.steps {
        let (order, faces) = pin_sel(&body, &st.sel)?;
        match &st.act {
            Act::Delete => body = pin_delete(&body, &order, &faces)?,
            Act::Offset(d) => ops::offset_faces(&body, &order, &faces, *d).map_err(perr)?,
            Act::Draft { z0, deg, down } => {
                let pull = [0.0, 0.0, if *down { -1.0 } else { 1.0 }];
                ops::draft(
                    &body,
                    &order,
                    &faces,
                    [0.0, 0.0, *z0],
                    [0.0, 0.0, 1.0],
                    pull,
                    deg.to_radians(),
                )
                .map_err(perr)?;
            }
            Act::Translate(_) => return Err("pin:no-translate".to_string()),
        }
    }
    pin_measure(&body)
}

pub fn pin_run(c: &Edit) -> Result<(f64, f64), String> {
    catch_unwind(AssertUnwindSafe(|| pin_edit(c))).unwrap_or_else(|_| Err("panic".to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::budget::Budget;

    /// The seamed bases of CO34 build, and their rim round is two torus faces (the seam of the
    /// turned part is off the other part's, so the rim is two edges), as the descriptions say.
    /// The seamed rounds deleted (`CO34b`) give the unrounded union of the two parts: its
    /// closed-form volume and area, each to 1e-9.
    #[test]
    fn the_seamed_rounds_deleted_give_the_unrounded_union() {
        let frustum = |r0: f64, r1: f64, h: f64| {
            (
                PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1),
                PI * (r0 + r1) * (h * h + (r0 - r1) * (r0 - r1)).sqrt(),
            )
        };
        let (lo, lo_side) = frustum(3.0, 5.0, 4.0);
        let (hi, hi_side) = frustum(5.0, 2.0, 4.0);
        let cases = [
            // a cylinder (r 4, h 6) under the cap of height 2 of a ball of radius 5
            (
                "edit/domed-post-cap-turned-rounds-deleted",
                PI * 16.0 * 6.0 + PI * 4.0 * (15.0 - 2.0) / 3.0,
                PI * (16.0 + 48.0 + 20.0),
            ),
            (
                "edit/double-frustum-turned-rounds-deleted",
                lo + hi,
                PI * (9.0 + 4.0) + lo_side + hi_side,
            ),
            // a cylinder (r 5, h 6) under the upper frustum
            (
                "edit/turned-post-cone-turned-rounds-deleted",
                PI * 25.0 * 6.0 + hi,
                PI * (25.0 + 60.0 + 4.0) + hi_side,
            ),
        ];
        for (id, vol, area) in cases {
            let Some(Lookup::Case(case)) = lookup(id) else {
                panic!("{id}: no recipe");
            };
            let body = scx_run(&case).unwrap_or_else(|e| panic!("{id}: {e}"));
            let acc = scx_mass::RelAccuracy::new(1e-12).expect("accuracy");
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let v = scx_mass::volume(&body, acc, &mut scratch, &mut Budget::unlimited(), &stop)
                .expect(id)
                .value;
            let a = scx_mass::area(&body, acc, &mut scratch, &mut Budget::unlimited(), &stop)
                .expect(id)
                .value;
            assert!((v - vol).abs() <= 1e-9 * vol, "{id}: volume {v} != {vol}");
            assert!((a - area).abs() <= 1e-9 * area, "{id}: area {a} != {area}");
        }
    }

    #[test]
    fn the_seamed_bases_have_a_round_of_two_faces() {
        for id in [
            "edit/domed-post-cap-turned-rounds-deleted",
            "edit/double-frustum-turned-rounds-deleted",
            "edit/turned-post-cone-turned-rounds-deleted",
        ] {
            let Some(Lookup::Case(case)) = lookup(id) else {
                panic!("{id}: no recipe");
            };
            let body = scx_b(&case.base, Document::default()).expect(id);
            let tori = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .count();
            assert_eq!(tori, 2, "{id}");
            // the edit's answer is a body or a typed refusal, never a failed base
            if let Err(e) = scx_run(&case) {
                assert!(
                    !e.starts_with("base:") && !e.starts_with("pick:"),
                    "{id}: {e}"
                );
            }
        }
    }
}
