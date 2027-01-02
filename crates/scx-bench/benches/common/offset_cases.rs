// Written for solidcorex. Apache-2.0.
//! `CO10c` (research 74): the offset group of brep-bench as recipes. Each case is the base solid
//! its description gives, every face moved by the case's distance (positive grows, negative
//! shrinks), run through `scx_offset::offset_faces` and through the pin's `offset_faces` over
//! every face of the body. Truth is the manifest's, never a kernel's output.
//!
//! The join is the one the case's truth needs: `Join::Round` where the true result rounds an
//! edge (every growth with a convex edge, and a shrink with a concave one), `Join::Extend`
//! where the faces only move and meet (a sharp growth, a shrink of a body with no concave edge).
//! The pin has one join, the extended one, so a case that needs a round is graded as the pin
//! answers it. Bases come from `shell_cases` (a closed profile turned about z, a prism, a
//! Boolean step); a failure to build one is named `base:` so it never reads as the offset's.

#![allow(clippy::needless_pass_by_value)]

use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_brep::Brep;
use scx_offset::{Join, OffsetError, OffsetFacesError, offset_faces};
use solidcore_ops as ops;

use super::blend_cases::{Pc, arc, blk, cyl, ellipse, ln, perr, poly, prism, rounded, xz_prism};
use super::shell_cases::{
    Base, ball_tipped_cone, deep_name, pin_base, pin_fixes, pin_measure, rev, scx_base, solid,
    spheroid, spheroid_profile,
};
use super::{Cx, Document, NoTrace, Op, Scratch, Settings, Stop, mm};

type Pt2 = [f64; 2];

/// A base, the distance every face moves and the join.
pub struct Offset {
    base: Base,
    d: f64,
    round: bool,
}

pub enum Lookup {
    Case(Offset),
    No(&'static str),
}

fn round(base: Base, d: f64) -> Lookup {
    Lookup::Case(Offset {
        base,
        d,
        round: true,
    })
}

fn extend(base: Base, d: f64) -> Lookup {
    Lookup::Case(Offset {
        base,
        d,
        round: false,
    })
}

fn prism_base(outline: Vec<Pc>, h: f64) -> Base {
    solid(prism(outline, 0.0, h))
}

fn rev_poly(pts: &[Pt2]) -> Base {
    rev(poly(pts))
}

fn l_outline() -> Vec<Pc> {
    poly(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [5.0, 15.0],
        [0.0, 15.0],
    ])
}

fn plus_outline() -> Vec<Pc> {
    poly(&[
        [3.0, 0.0],
        [6.0, 0.0],
        [6.0, 3.0],
        [9.0, 3.0],
        [9.0, 6.0],
        [6.0, 6.0],
        [6.0, 9.0],
        [3.0, 9.0],
        [3.0, 6.0],
        [0.0, 6.0],
        [0.0, 3.0],
        [3.0, 3.0],
    ])
}

fn star_outline() -> Vec<Pc> {
    let at = |r: f64, deg: f64| {
        let a = deg.to_radians();
        [r * a.cos(), r * a.sin()]
    };
    let mut pts = Vec::new();
    for k in 0..5 {
        let k = f64::from(k);
        pts.push(at(10.0, 90.0 + 72.0 * k));
        pts.push(at(5.0, 126.0 + 72.0 * k));
    }
    poly(&pts)
}

fn dumbbell_outline() -> Vec<Pc> {
    poly(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [14.0, 4.0],
        [14.0, 0.0],
        [24.0, 0.0],
        [24.0, 10.0],
        [14.0, 10.0],
        [14.0, 6.0],
        [10.0, 6.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ])
}

fn rounded_rect(hx: f64, hy: f64, r: f64) -> Vec<Pc> {
    rounded(&[
        ([-hx, -hy], r),
        ([hx, -hy], r),
        ([hx, hy], r),
        ([-hx, hy], r),
    ])
}

/// The cylinder of radius 3 about z from z = -10 up to the plane z = x tan(deg).
fn slant_cylinder(deg: f64) -> Base {
    let t = deg.to_radians().tan();
    let cut = xz_prism(
        &[
            [-4.0, -11.0],
            [4.0, -11.0],
            [4.0, 4.0 * t],
            [-4.0, -4.0 * t],
        ],
        -4.0,
        8.0,
    );
    solid(cyl([0.0, 0.0, -10.0], 3.0, 20.0)).with_cut(Op::Intersection, cut)
}

/// The plate (a cylinder of radius 8 from z = -2 to 0) with the ball of radius 3 about (0, 0, 1),
/// the concave edge between them filleted to radius `f`.
fn ball_on_plate(f: f64) -> Base {
    let rho = ((3.0 + f).powi(2) - (f - 1.0).powi(2)).sqrt();
    let k = 3.0 / (3.0 + f);
    let t = [k * rho, 1.0 + k * (f - 1.0)];
    rev(vec![
        ln([0.0, -2.0], [8.0, -2.0]),
        ln([8.0, -2.0], [8.0, 0.0]),
        ln([8.0, 0.0], [rho, 0.0]),
        arc([rho, f], [rho, 0.0], t, false),
        arc([0.0, 1.0], t, [0.0, 4.0], true),
        ln([0.0, 4.0], [0.0, -2.0]),
    ])
}

/// The plate with the frustum boss (radius 4 at z = 0 to radius 1 at z = 6), the concave edge
/// filleted to radius `f`.
fn cone_boss(f: f64) -> Base {
    let s5 = 5.0_f64.sqrt();
    let rho = 4.0 + f * (s5 - 1.0) / 2.0;
    let t = [rho - 2.0 * f / s5, f - f / s5];
    rev(vec![
        ln([0.0, -2.0], [8.0, -2.0]),
        ln([8.0, -2.0], [8.0, 0.0]),
        ln([8.0, 0.0], [rho, 0.0]),
        arc([rho, f], [rho, 0.0], t, false),
        ln(t, [1.0, 6.0]),
        ln([1.0, 6.0], [0.0, 6.0]),
        ln([0.0, 6.0], [0.0, -2.0]),
    ])
}

fn turned_post() -> Base {
    rev(rounded(&[
        ([0.0, 0.0], 0.0),
        ([5.0, 0.0], 0.0),
        ([5.0, 6.0], 1.0),
        ([2.0, 10.0], 0.0),
        ([0.0, 10.0], 0.0),
    ]))
}

fn puck() -> Base {
    rev(rounded(&[
        ([0.0, 0.0], 0.0),
        ([6.0, 0.0], 2.0),
        ([6.0, 10.0], 2.0),
        ([0.0, 10.0], 0.0),
    ]))
}

fn rounded_frustum(bottom: f64) -> Base {
    rev(rounded(&[
        ([0.0, 0.0], 0.0),
        ([6.0, 0.0], bottom),
        ([3.0, 6.0], 1.5),
        ([0.0, 6.0], 0.0),
    ]))
}

fn rounded_hemisphere() -> Base {
    let s = 15.0_f64.sqrt();
    rev(vec![
        ln([0.0, 0.0], [s, 0.0]),
        arc([s, 1.0], [s, 0.0], [5.0 * s / 4.0, 1.25], true),
        arc([0.0, 0.0], [5.0 * s / 4.0, 1.25], [0.0, 5.0], true),
        ln([0.0, 5.0], [0.0, 0.0]),
    ])
}

/// The cube from (-10, -10, -10) to (10, 10, 10) with the oblate spheroid (6, 6, 3) as a closed
/// cavity at its middle.
fn cube_with_cavity() -> Base {
    Base::Hollowed {
        at: [-10.0; 3],
        size: [20.0; 3],
        cavity: spheroid_profile(6.0, 3.0),
    }
}

/// The regular tetrahedron with corners (3, 3, 3), (3, -3, -3), (-3, 3, -3) and (-3, -3, 3),
/// each face's ring counter-clockwise seen from outside.
fn tetrahedron() -> Base {
    Base::Poly {
        corners: vec![
            [3.0, 3.0, 3.0],
            [3.0, -3.0, -3.0],
            [-3.0, 3.0, -3.0],
            [-3.0, -3.0, 3.0],
        ],
        rings: vec![vec![0, 1, 2], vec![0, 3, 1], vec![0, 2, 3], vec![1, 3, 2]],
    }
}

fn drilled(r: f64, half: f64, h: f64) -> Base {
    solid(blk([-half, -half, 0.0], [2.0 * half, 2.0 * half, h]))
        .with_cut(Op::Difference, cyl([0.0, 0.0, -1.0], r, h + 2.0))
}

pub fn lookup(id: &str) -> Option<Lookup> {
    let (group, name) = id.split_once('/')?;
    (group == "offset").then(|| offset_lookup(name))
}

fn offset_lookup(id: &str) -> Lookup {
    match id {
        "ball-tipped-cone-shrunk-past-its-tip" => extend(ball_tipped_cone(), -1.5),
        "ball-tipped-cone-shrunk-twice-its-tip" => extend(ball_tipped_cone(), -2.0),
        "barrel-shrunk" => extend(
            rev(vec![
                ln([0.0, -3.0], [4.0, -3.0]),
                arc([0.0, 0.0], [4.0, -3.0], [4.0, 3.0], true),
                ln([4.0, 3.0], [0.0, 3.0]),
                ln([0.0, 3.0], [0.0, -3.0]),
            ]),
            -1.0,
        ),
        "blind-bored-block-grown-past-its-bore" => round(
            solid(blk([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]))
                .with_cut(Op::Difference, cyl([0.0, 0.0, 2.0], 3.0, 10.0)),
            4.0,
        ),
        "box-grown" => round(solid(blk([0.0; 3], [10.0, 8.0, 6.0])), 1.0),
        "box-shrunk" => extend(solid(blk([0.0; 3], [10.0, 8.0, 6.0])), -1.0),
        "box-with-a-spheroidal-cavity-grown" => round(cube_with_cavity(), 1.0),
        "box-with-a-spheroidal-cavity-shrunk" => round(cube_with_cavity(), -1.0),
        "cone-grown" => round(rev_poly(&[[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]]), 1.0),
        "cylinder-cut-at-thirty-degrees-grown" => round(slant_cylinder(30.0), 1.0),
        "cylinder-grown" => round(solid(cyl([0.0; 3], 5.0, 10.0)), 1.0),
        "drilled-plate-grown" => round(drilled(3.0, 10.0, 4.0), 1.0),
        "drilled-plate-grown-by-its-hole" => round(drilled(3.0, 10.0, 4.0), 3.0),
        "drilled-plate-grown-past-its-hole" => round(drilled(3.0, 10.0, 4.0), 4.0),
        "dumbbell-split" => round(prism_base(dumbbell_outline(), 6.0), -1.5),
        "elliptic-cylinder-grown" => round(prism_base(ellipse([0.0, 0.0], 5.0, 3.0), 10.0), 1.0),
        "elliptic-cylinder-shrunk" => extend(prism_base(ellipse([0.0, 0.0], 5.0, 3.0), 10.0), -1.0),
        "elliptic-cylinder-shrunk-past-its-curvature" => {
            extend(prism_base(ellipse([0.0, 0.0], 5.0, 3.0), 10.0), -2.5)
        }
        "filleted-ball-on-plate-grown-past-its-fillet" => round(ball_on_plate(1.0), 2.0),
        "filleted-ball-on-plate-grown-twice-its-fillet" => round(ball_on_plate(1.5), 3.0),
        "filleted-blind-bore-grown-past-its-fillet" => round(
            rev(vec![
                ln([0.0, 0.0], [10.0, 0.0]),
                ln([10.0, 0.0], [10.0, 8.0]),
                ln([10.0, 8.0], [5.0, 8.0]),
                ln([5.0, 8.0], [5.0, 4.0]),
                arc([3.0, 4.0], [5.0, 4.0], [3.0, 2.0], false),
                ln([3.0, 2.0], [0.0, 2.0]),
                ln([0.0, 2.0], [0.0, 0.0]),
            ]),
            3.0,
        ),
        "filleted-cone-boss-grown-by-its-fillet" => round(cone_boss(1.0), 1.0),
        "filleted-cone-boss-grown-past-its-fillet" => round(cone_boss(1.0), 2.0),
        "filleted-cone-boss-grown-twice-its-fillet" => round(cone_boss(1.5), 3.0),
        "filleted-post-grown-past-its-fillet" => round(
            rev(vec![
                ln([0.0, -4.0], [8.0, -4.0]),
                ln([8.0, -4.0], [8.0, 0.0]),
                ln([8.0, 0.0], [5.0, 0.0]),
                arc([5.0, 2.0], [5.0, 0.0], [3.0, 2.0], false),
                ln([3.0, 2.0], [3.0, 8.0]),
                ln([3.0, 8.0], [0.0, 8.0]),
                ln([0.0, 8.0], [0.0, -4.0]),
            ]),
            3.0,
        ),
        "flanged-drum-shrunk" => round(
            rev_poly(&[
                [0.0, 0.0],
                [8.0, 0.0],
                [8.0, 2.2],
                [11.0, 2.2],
                [11.0, 3.8],
                [8.0, 3.8],
                [8.0, 6.0],
                [0.0, 6.0],
            ]),
            -1.0,
        ),
        "flat-elliptic-cylinder-grown" => {
            round(prism_base(ellipse([0.0, 0.0], 10.0, 2.0), 10.0), 1.0)
        }
        "frustum-top-rounded-shrunk-past-its-round" => extend(rounded_frustum(0.0), -2.0),
        "grooved-drum-grown" => round(
            rev_poly(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 4.2],
                [7.0, 4.2],
                [7.0, 5.8],
                [10.0, 5.8],
                [10.0, 10.0],
                [0.0, 10.0],
            ]),
            1.0,
        ),
        "l-block-grown" => round(prism_base(l_outline(), 8.0), 1.0),
        "l-block-grown-sharp" => extend(prism_base(l_outline(), 8.0), 1.0),
        "l-block-rounded-inside-grown-past-its-round" => round(
            prism_base(
                rounded(&[
                    ([0.0, 0.0], 0.0),
                    ([20.0, 0.0], 0.0),
                    ([20.0, 5.0], 0.0),
                    ([5.0, 5.0], 4.0),
                    ([5.0, 15.0], 0.0),
                    ([0.0, 15.0], 0.0),
                ]),
                8.0,
            ),
            5.0,
        ),
        "l-block-shrunk" => round(prism_base(l_outline(), 8.0), -1.0),
        "napkin-ring-grown" => round(
            rev(vec![
                arc([0.0, 0.0], [3.0, -4.0], [3.0, 4.0], true),
                ln([3.0, 4.0], [3.0, -4.0]),
            ]),
            1.0,
        ),
        "nurbs-ball-grown" => round(Base::NurbsBall(5.0), 2.0),
        "oblate-spheroid-grown" => round(spheroid(6.0, 3.0), 1.0),
        "plate-with-a-square-hole-grown" => round(
            solid(blk([0.0; 3], [10.0, 10.0, 2.0]))
                .with_cut(Op::Difference, blk([3.0, 3.0, -1.0], [4.0, 4.0, 4.0])),
            1.0,
        ),
        "plus-shaped-plate-grown" => round(prism_base(plus_outline(), 2.0), 1.0),
        "plus-shaped-plate-shrunk" => round(prism_base(plus_outline(), 4.0), -1.0),
        "pocketed-block-grown-past-its-corners" => round(
            solid(blk([-20.0, -15.0, 0.0], [40.0, 30.0, 10.0])).with_cut(
                Op::Difference,
                prism(rounded_rect(10.0, 7.0, 2.0), 4.0, 7.0),
            ),
            3.0,
        ),
        "recessed-plate-grown-past-its-recess" => round(
            solid(blk([-10.0, -10.0, 0.0], [20.0, 20.0, 4.0]))
                .with_cut(Op::Difference, cyl([0.0, 0.0, 3.0], 3.0, 2.0)),
            4.0,
        ),
        "rounded-frustum-shrunk-past-its-rounds" => extend(rounded_frustum(1.5), -2.0),
        "rounded-frustum-shrunk-to-a-stub" => extend(rounded_frustum(1.5), -2.5),
        "rounded-hemisphere-shrunk-past-its-round" => extend(rounded_hemisphere(), -1.5),
        "rounded-puck-shrunk-by-its-rounds" => extend(puck(), -2.0),
        "rounded-puck-shrunk-past-its-rounds" => extend(puck(), -3.0),
        "slant-cut-cylinder-grown" => round(slant_cylinder(45.0), 1.0),
        "slant-cut-cylinder-grown-by-a-half" => round(slant_cylinder(45.0), 0.5),
        "slant-cut-cylinder-grown-by-four" => round(slant_cylinder(45.0), 4.0),
        "slant-cut-cylinder-grown-by-one-and-a-half" => round(slant_cylinder(45.0), 1.5),
        "slant-cut-cylinder-grown-by-two" => round(slant_cylinder(45.0), 2.0),
        "slant-cut-cylinder-grown-past-its-ellipse-curvature" => round(slant_cylinder(45.0), 2.5),
        "square-pocketed-block-grown" => round(
            solid(blk([0.0; 3], [20.0, 20.0, 6.0]))
                .with_cut(Op::Difference, blk([6.0, 6.0, 3.0], [8.0, 8.0, 4.0])),
            1.0,
        ),
        "star-prism-grown" => round(prism_base(star_outline(), 2.0), 0.5),
        "tetrahedron-grown" => round(tetrahedron(), 1.0),
        "torus-grown-past-its-hole" => round(Base::Torus(4.0, 2.0), 3.0),
        "torus-grown-to-its-hole" => round(Base::Torus(4.0, 2.0), 2.0),
        "torus-shrunk" => extend(Base::Torus(10.0, 3.0), -1.5),
        "turned-post-shrunk-past-its-round" => extend(turned_post(), -1.5),
        "turned-post-shrunk-twice-past-its-round" => extend(turned_post(), -2.0),
        "u-shaped-plate-grown" => round(
            prism_base(
                poly(&[
                    [0.0, 0.0],
                    [9.0, 0.0],
                    [9.0, 9.0],
                    [6.0, 9.0],
                    [6.0, 3.0],
                    [3.0, 3.0],
                    [3.0, 9.0],
                    [0.0, 9.0],
                ]),
                2.0,
            ),
            1.0,
        ),
        "wide-hole-plate-grown-by-its-hole" => round(drilled(20.0, 30.0, 4.0), 20.0),
        "windowed-plate-grown-past-its-corners" => round(
            solid(blk([-20.0, -15.0, 0.0], [40.0, 30.0, 4.0])).with_cut(
                Op::Difference,
                prism(rounded_rect(10.0, 7.0, 2.0), -1.0, 6.0),
            ),
            3.0,
        ),
        _ => Lookup::No("no recipe"),
    }
}

fn scx_offset(c: &Offset) -> Result<Brep, String> {
    let doc = Document::default();
    let body = scx_base(&c.base, doc)?;
    let asks: Vec<_> = body.faces().map(|f| (f.id(), mm(c.d))).collect();
    let join = if c.round { Join::Round } else { Join::Extend };
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    offset_faces(&body, &asks, join, &mut cx)
        .map(|d| d.body)
        .map_err(|e| match &e {
            // the face's own cause is the cause that matters, so the name goes one level in
            OffsetError::Faces(OffsetFacesError::Face { cause, .. }) => {
                format!("Faces/Face/{}", deep_name(cause))
            }
            _ => deep_name(&e),
        })
}

fn pin_offset(c: &Offset) -> Result<(f64, f64), String> {
    pin_fixes()?;
    let body = pin_base(&c.base)?;
    let order = body.own_order();
    let faces: Vec<usize> = (0..order.faces.len()).collect();
    ops::offset_faces(&body, &order, &faces, c.d).map_err(perr)?;
    pin_measure(&body)
}

pub fn scx_run(c: &Offset) -> Result<Brep, String> {
    catch_unwind(AssertUnwindSafe(|| scx_offset(c))).unwrap_or_else(|_| Err("panic".to_string()))
}

pub fn pin_run(c: &Offset) -> Result<(f64, f64), String> {
    catch_unwind(AssertUnwindSafe(|| pin_offset(c))).unwrap_or_else(|_| Err("panic".to_string()))
}
