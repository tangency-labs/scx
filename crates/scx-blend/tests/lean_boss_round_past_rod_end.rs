// Written for solidcorex. Apache-2.0.
//! Cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united with cylinder
//! `b` (radius 0.49) that starts on `a`'s axis at the origin and leans from `x` towards `z`
//! (the case lab's `two_cylinders`, row `PF6104`). Between leans 30.5 and 30.7 the joint stays
//! on `a`'s wall, short of `a`'s end disc at `x = 3`, but the round of 0.1 along it reaches
//! past: its rail on `a`'s wall runs over the disc's rim (to `x` 3.030 and 3.008) while its
//! rail on `b` stays short of the disc's plane (to `x` 2.979 and 2.957). The round runs on
//! past the rim on `a`'s wall continued and is cut by the disc's plane, the disc growing by
//! the round's section there (the crease trim, as for every round past its face's edge).
//!
//! Below lean 29.87 the rail on `b` passes the disc's plane too, and so does the whole rib at
//! the round's seam (the reported 29, and 28; the joint itself reaches the disc near 27.4;
//! between 29.87 and 30.31236 see the last test): the crease on the disc is two
//! arcs, each from the rail on `a` to the rail on `b`, the round's part past the plane goes
//! whole (its seam and rib with it), and the plane cuts `b`'s wall along its ellipse between
//! the arcs' ends, the disc growing by the round's section there. The same truth applies
//! (the field's flux through the plane is zero).
//!
//! Truth, derived apart from both kernels: the union's volume is `6 pi` plus `b` outside `a`
//! (a double Gauss integral over `b`'s disc of how far each line along `b` runs past `a`'s
//! wall), 20.404204099131 and 20.403933062297, scx's union within 2e-12; the round adds the
//! air it fills on `x <= 3`, by the divergence theorem with the field `(x - 3, 0, 0)` (zero
//! flux through `a`'s wall and the disc's plane) over `b`'s strip under the round and the
//! ball's sweep, the spine in closed form from the two offset cylinders: 0.016321584758 and
//! 0.016186638657 (converged to 1e-14; the same sum gives the pin's lean 90 round, 0.003956060,
//! to 6e-11). The round is built on its certified net under either proofs mode (the crease
//! ring route, `crease_ring`), and lands 3.6e-12 from the truth; the bound, 1e-9, is the
//! truth's own (1e-12 relative mass accuracy, the quadrature to 1e-14) with room for the net's
//! certified gap. The pin refuses both (`TooLarge`, docs/12 `round-past-rod-end-refused`).
//!
//! The joint's vertex, where the round's net starts and ends, lies on the top of `b`'s
//! foot, nearest the disc: the crease on the disc's plane crosses the round's seam there, and
//! `b`'s seam runs through the start of the round's rail on `b`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const RA: f64 = 1.0;
const LA: f64 = 6.0;
const RB: f64 = 0.49;

/// The bound on volume (mm^3): module docs.
const BOUND: f64 = 1e-9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(b, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

/// `b`'s axis direction at `lean` degrees.
fn dir(lean: f64) -> Vec3 {
    let t = lean.to_radians();
    Vec3::new(fmath::cos(t), 0.0, fmath::sin(t))
}

/// The union of `a` and `b`, the frames as the case lab gives them.
fn joined(lean: f64) -> Brep {
    let doc = Document::default();
    let fa = Frame::new(
        Point3::new(-LA / 2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = made::cylinder(&fa, mm(RA), mm(LA), &doc).unwrap().body;
    let fb = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        dir(lean),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let lb = RA / fmath::sin(lean.to_radians()) + 2.0;
    let b = made::cylinder(&fb, mm(RB), mm(lb), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edges whose middle lies on `a`'s wall and on `b`'s.
fn joint(body: &Brep, lean: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                let v = Vec3::new(q.x, q.y, q.z);
                let off = v - dir(lean) * v.dot(dir(lean));
                (fmath::hypot(q.y, q.z) - RA).abs() <= 1e-7 && (off.length() - RB).abs() <= 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Row `PF6104`: the round of 0.1 whose rail on `a` runs over the end disc's rim builds in
/// Prove and Sample, Full clean, one face more than the union (the round), the disc grown by
/// the round's section, at the derived volume.
#[test]
fn a_leaning_boss_s_round_run_past_the_rod_s_end_is_cut_by_its_end_disc() {
    let mut failed = Vec::new();
    for (lean, union, adds) in [
        (30.5, 20.404_204_099_131, 0.016_321_584_758),
        (30.7, 20.403_933_062_297, 0.016_186_638_657),
        // both rails past the disc's plane: the crease from the rod's rail to the boss's
        (29.0, 20.406_363_258_026, 0.013_775_284_950),
        (28.0, 20.407_938_470_474, 0.009_813_242_648),
    ] {
        let body = joined(lean);
        assert!((vol(&body) - union).abs() <= 1e-9, "lean {lean}: the union");
        let edges = joint(&body, lean);
        assert_eq!(edges.len(), 1, "lean {lean}: one joint edge");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let got = match within(proofs, |cx| blend(&body, &[ask], cx)) {
                Ok(d) => d.done.body,
                Err(e) => {
                    failed.push(format!("lean {lean} {proofs:?}: {e:?}"));
                    continue;
                }
            };
            let report = within(proofs, |cx| {
                scx_check::check(&got, cx, Scope::Full).unwrap()
            });
            let v = vol(&got);
            let faces = got.faces().count();
            // a positive test, so a NaN volume fails
            let near = (v - (union + adds)).abs() <= BOUND;
            if !report.is_clean()
                || report.class != Class::Solid
                || !near
                || faces != body.faces().count() + 1
            {
                failed.push(format!(
                    "lean {lean} {proofs:?}: {faces} faces, v {v} vs {}, {report:?}",
                    union + adds
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF6104`'s open part (topology iii): between leans 29.87 and 30.31236 both rails run
/// past the disc's plane but the rib at the round's seam dips back across it (its lowest `x`,
/// the ball's centre less 0.1, under 3), so the plane cuts the round in two: a crease from
/// the rail on `a` back to it across the seam (the disc's crescent) and one from the rail on
/// `b` back to it across the seam (a planar crescent on `b`'s ellipse, a face of its own).
/// The crease ring takes neither pairing, so it refuses there as the roll's unfinished class
/// (`Unrolled`, `NotExact`), the refusal main gives, and builds no solid with a wrong crease.
#[test]
fn a_rib_dipping_back_across_the_disc_s_plane_is_refused() {
    let mut failed = Vec::new();
    for lean in [30.3, 30.0] {
        let body = joined(lean);
        let edges = joint(&body, lean);
        assert_eq!(edges.len(), 1, "lean {lean}: one joint edge");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            match within(proofs, |cx| blend(&body, &[ask], cx)) {
                Err(InsertError::Unrolled {
                    why: RollWhy::NotExact,
                    ..
                }) => {}
                other => failed.push(format!(
                    "lean {lean} {proofs:?}: {:?}",
                    other.map(|d| d.done.body.faces().count())
                )),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
