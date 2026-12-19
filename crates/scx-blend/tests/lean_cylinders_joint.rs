// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius `rb`) that starts on `a`'s axis at the origin and leans 30 degrees from `x`
//! towards `z` (the case lab's `two_cylinders` at lean 30, row `PF5738`). `b`'s low side leaves
//! `a` through `a`'s end disc at `x = 3`, so the joint (the edges between `a`'s faces and
//! `b`'s wall) runs over `a`'s wall and its end disc and meets `a`'s rim at two corners. At
//! each the two rounds share `b`'s wall, a cylinder, and their side rails (one on `a`'s wall,
//! one on its disc) reach the rim apart: the corner of `b`'s wall there is concave, so the pin
//! cuts the deeper round by the disc's plane and fills the gap past the rim on the disc's
//! plane grown (its `adjust_topology_nx2` concave corner, the fork's WR-644), as on a plane
//! shared support (row `PF4342`).
//!
//! No closed form is known for these rounds; the volumes and areas are the pin's (bbb1e5b47b,
//! `blend_ordered`, `Corners::Filled`, every upstream fix on, `Body::check(All)` 0 failures),
//! held within the bound the rounds' approximation gives: the resolution's approximation
//! tolerance (5e-6 mm) times the rounds' area, under 1 mm^2 (a joint under 8 mm long, each
//! round's section under 0.16 mm across), so 5e-6 mm^3 and 5e-6 mm^2. The chamfers at `rb` 1
//! are held to the same bound against the pin's body with `b`'s seam off the joint, the one
//! solid wherever the seam lies (docs/12 `chamfer-wedge-at-link-middle`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const LEAN: f64 = 30.0;

/// The rounds' approximation bound on volume (mm^3) and area (mm^2): module docs.
const BOUND: f64 = 5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn measures(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    (v, a)
}

/// `b`'s axis direction.
fn dir() -> Vec3 {
    let t = LEAN.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, their frames' x directions as the case lab gives them.
fn joined(rb: f64) -> Brep {
    joined_with(rb, Vec3::new(1.0, 0.0, 0.0))
}

/// The union with `b`'s frame x direction from `hint`, which places `b`'s seam.
fn joined_with(rb: f64, hint: Vec3) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), dir(), hint).unwrap();
    let lb = RA / fmath::sin(LEAN.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(rb), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// Whether `q` lies on `a`'s boundary (its wall or end discs).
fn on_a(q: Point3) -> bool {
    let r = fmath::hypot(q.y, q.z);
    ((r - RA).abs() <= 1e-7 && q.x.abs() <= LA / 2.0 + 1e-7)
        || ((q.x.abs() - LA / 2.0).abs() <= 1e-7 && r <= RA + 1e-7)
}

/// Whether `q` lies on `b`'s wall.
fn on_b(q: Point3, rb: f64) -> bool {
    let v = Vec3::new(q.x, q.y, q.z);
    let off = v - dir() * v.dot(dir());
    (off.length() - rb).abs() <= 1e-7
}

/// The joint: the edges whose middle lies on `a` and on `b`'s wall.
fn joint(body: &Brep, rb: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                on_a(q) && on_b(q, rb)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The union's joint rounded `r`, Full checked.
fn rounded(rb: f64, r: f64, proofs: Proofs) -> Result<Brep, String> {
    built(
        &joined(rb),
        rb,
        Size::Radius(mm(r)),
        Section::Circle,
        proofs,
    )
}

/// Union `b`'s joint blended at `size` and `section`, Full checked.
fn built(b: &Brep, rb: f64, size: Size, section: Section, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: joint(b, rb),
        size,
        section,
    };
    let got = within(proofs, |cx| blend(b, &[ask], cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = within(proofs, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap().class
    });
    if class != Class::Solid {
        return Err(format!("{class:?}"));
    }
    Ok(got)
}

/// The unions themselves are the pin's to 1e-12: the joint the rounds take is the same.
#[test]
fn the_lean_unions_are_the_pins() {
    for (rb, pin, joints) in [(0.75, 22.659_334_278_006, 3), (1.0, 26.183_745_714_900, 5)] {
        let b = joined(rb);
        let (v, _) = measures(&b);
        assert!((v - pin).abs() <= 1e-9, "rb {rb}: {v} vs the pin's {pin}");
        assert_eq!(joint(&b, rb).len(), joints, "rb {rb}");
    }
}

/// Row `PF5738`: the joint rounded 0.05 and 0.1 builds at both rim corners, in Prove and
/// Sample alike, with the pin's volume and area.
#[test]
fn a_leaning_joint_rounded_past_the_end_disc_s_rim_is_the_pins() {
    let mut failed = Vec::new();
    for (rb, r, pin_v, pin_a) in [
        (0.75, 0.05, 22.661_240_342_444, 52.911_950_024_935),
        (0.75, 0.1, 22.665_902_096_314, 52.855_956_798_515),
        (1.0, 0.05, 26.184_869_726_535, 57.200_269_680_549),
        (1.0, 0.1, 26.187_880_619_610, 57.163_656_335_031),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match rounded(rb, r, proofs) {
                Ok(got) => {
                    let (v, a) = measures(&got);
                    if !((v - pin_v).abs() <= BOUND && (a - pin_a).abs() <= BOUND) {
                        failed.push(format!(
                            "rb {rb} r {r} {proofs:?}: v {v} a {a} vs the pin's {pin_v} {pin_a}"
                        ));
                    }
                }
                Err(e) => failed.push(format!("rb {rb} r {r} {proofs:?}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5738`: at `rb` 1 the joint chamfered 0.05 and 0.1 is the same solid wherever `b`'s
/// seam lies, and it is the pin's with the seam off the joint (`b`'s frame x along `y`). With
/// the seam where the case lab puts it, splitting the edge on `a`'s end disc at its middle,
/// the pin reads the chamfer's wedge at each half's middle and sets both feet back 0.048476
/// (0.096951) instead of 0.05 (0.1) where that edge crosses `y = 0`, the section in which both
/// faces are lines: 26.194238868 and 26.219416885 (docs/12 `chamfer-wedge-at-link-middle`).
#[test]
fn a_leaning_joint_chamfered_past_the_end_disc_s_rim_is_the_seam_free_body() {
    let mut failed = Vec::new();
    for (d, pin_v, pin_a) in [
        (0.05, 26.194_349_676_773, 57.138_180_470_206),
        (0.1, 26.219_907_078_111, 57.078_147_497_485),
    ] {
        for hint in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                match built(&joined_with(1.0, hint), 1.0, size, Section::Chord, proofs) {
                    Ok(got) => {
                        let (v, a) = measures(&got);
                        if !((v - pin_v).abs() <= BOUND && (a - pin_a).abs() <= BOUND) {
                            failed.push(format!(
                                "d {d} seam {hint:?} {proofs:?}: v {v} a {a} vs {pin_v} {pin_a}"
                            ));
                        }
                    }
                    Err(e) => failed.push(format!("d {d} seam {hint:?} {proofs:?}: {e}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5799`: at `rb` 0.75 the joint chamfered 0.05 and 0.1 builds at both rim corners,
/// in Prove and Sample, and is the same solid wherever `b`'s seam lies. Its corners are the
/// fixed-offset chamfers' (each run's offsets read once at its middle, row `BL54a`, where both
/// faces' sections in the plane `y = 0` are lines, so the feet are exactly `d` along them:
/// offsets `d tan 60` on the disc run, `d tan 75` on `a`'s wall run): the disc chamfer's
/// side rail on the disc's plane meets the wall chamfer at `x`, and their rails on `b`'s wall
/// cross at `c` (the pin's `calc_nx2_vert_fillet_x_fillet` vertex and its `FilletXFillet`
/// edge's other end), solved from those offsets alone (Newton on the two balls' centre
/// curves). The pin builds this corner by the same route; its
/// volume moves with `b`'s seam (22.695250, 22.674698, 22.665947 at 0.05 for seams by `x`,
/// `-x`, `y`) because it reads each piece of a run split by the seam at the piece's middle
/// (docs/12 `chamfer-wedge-at-link-middle`, fifth input): with the disc run read at its half's
/// middle, the same solve gives the pin's corner at the seam by `x`,
/// `x` (3, 0.53192, 1.03763) and `c` (3.05385, 0.50587, 1.12377).
#[test]
fn a_leaning_joint_chamfered_into_the_end_disc_s_rim_corner_is_the_fixed_offset_body() {
    let mut failed = Vec::new();
    for (d, x, c) in [
        (
            0.05,
            [3.0, 0.532_085_04, 1.036_585_12],
            [3.054_622_42, 0.505_649_58, 1.123_984_59],
        ),
        (
            0.1,
            [3.0, 0.630_389_18, 1.053_233_67],
            [3.119_048_32, 0.585_259_28, 1.259_215_82],
        ),
    ] {
        let mut first: Option<(f64, f64)> = None;
        for hint in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                let got = match built(&joined_with(0.75, hint), 0.75, size, Section::Chord, proofs)
                {
                    Ok(got) => got,
                    Err(e) => {
                        failed.push(format!("d {d} seam {hint:?} {proofs:?}: {e}"));
                        continue;
                    }
                };
                let (v, a) = measures(&got);
                let (v0, a0) = *first.get_or_insert((v, a));
                if !((v - v0).abs() <= BOUND && (a - a0).abs() <= BOUND) {
                    failed.push(format!(
                        "d {d} seam {hint:?} {proofs:?}: v {v} a {a} vs the first {v0} {a0}"
                    ));
                }
                // both rim corners, mirrored in `y = 0`
                for side in [1.0, -1.0] {
                    for (name, q) in [("x", x), ("c", c)] {
                        let q = Point3::new(q[0], side * q[1], q[2]);
                        let near = got
                            .vertices()
                            .map(|w| (w.point() - q).length())
                            .fold(f64::INFINITY, f64::min);
                        // Sample's corners within its own tolerance
                        let tol = if proofs == Proofs::Prove { 1e-6 } else { 1e-5 };
                        if near.is_nan() || near > tol {
                            failed.push(format!(
                                "d {d} seam {hint:?} {proofs:?}: no vertex at {name} {q:?} ({near})"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5799`: the joint at `rb` 0.75 with its disc run chamfered 0.05 and its wall run
/// chamfered 0.02, 0.05 or 0.1, asked as two asks, each in either order and each ask's edges
/// in either order (so the chains' links, and their fin orders against each other, are
/// read the other way round): each builds Full-clean in Prove and Sample at seams by `x` and
/// by `y`, and is the same solid whatever the order. The search past each rim corner reads
/// the other chain's own offsets: the wall at 0.02 crosses within WR-609's reach (estimate
/// 0.1417 against 0.1866), 0.05 and 0.1 past it (0.3879, 0.7982), so both sides of the
/// search's step are built. At 0.05 both asks are the equal chamfer's, the solid
/// [`a_leaning_joint_chamfered_into_the_end_disc_s_rim_corner_is_the_fixed_offset_body`]
/// builds.
#[test]
fn a_leaning_joint_chamfered_unequally_into_the_rim_corner_is_one_solid_in_any_order() {
    let mut failed = Vec::new();
    for wall in [0.02, 0.05, 0.1] {
        for hint in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
            let b = joined_with(0.75, hint);
            let edges = joint(&b, 0.75);
            let on_disc = |e: &EdgeId| match b.edge(*e).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, interval }) => {
                    (curve.point(interval.mid()).x - LA / 2.0).abs() <= 1e-7
                }
                _ => false,
            };
            let disc: Vec<EdgeId> = edges.iter().copied().filter(on_disc).collect();
            let rest: Vec<EdgeId> = edges.iter().copied().filter(|e| !on_disc(e)).collect();
            let ask = |edges: &[EdgeId], d: f64| BlendAsk {
                edges: edges.to_vec(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let rev = |v: &[EdgeId]| -> Vec<EdgeId> { v.iter().rev().copied().collect() };
            let orders = [
                vec![ask(&disc, 0.05), ask(&rest, wall)],
                vec![ask(&rev(&rest), wall), ask(&rev(&disc), 0.05)],
            ];
            let mut first: Option<(f64, f64)> = None;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (k, asks) in orders.iter().enumerate() {
                    let got = match within(proofs, |cx| blend(&b, asks, cx)) {
                        Ok(got) => got.done.body,
                        Err(e) => {
                            failed.push(format!(
                                "wall {wall} seam {hint:?} {proofs:?} order {k}: {e:?}"
                            ));
                            continue;
                        }
                    };
                    let class = within(proofs, |cx| {
                        scx_check::check(&got, cx, Scope::Full).unwrap().class
                    });
                    if class != Class::Solid {
                        failed.push(format!(
                            "wall {wall} seam {hint:?} {proofs:?} order {k}: {class:?}"
                        ));
                        continue;
                    }
                    let (v, a) = measures(&got);
                    let (v0, a0) = *first.get_or_insert((v, a));
                    if !((v - v0).abs() <= BOUND && (a - a0).abs() <= BOUND) {
                        failed.push(format!(
                            "wall {wall} seam {hint:?} {proofs:?} order {k}: v {v} a {a} vs {v0} {a0}"
                        ));
                    }
                    if wall == 0.05 && ((v - 22.695_292_361).abs() > BOUND || v.is_nan()) {
                        failed.push(format!(
                            "wall 0.05 seam {hint:?} {proofs:?} order {k}: v {v}"
                        ));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
