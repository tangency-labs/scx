// Written for solidcorex. Apache-2.0.
//! BO32: the Boolean on a screw's procedural walls (research 75 row BO32). The thread is
//! MK6's square thread, 1 x 1 from radius 5 to 6 about the y axis, at pitch 2 (one turn
//! unless said):
//! at the angle `theta` it fills `5 <= r <= 6`, `lambda theta <= y <= 1 + lambda theta`,
//! `lambda = 1 / pi`, so Pappus gives `V = 2 pi (36 - 25) / 2 = 11 pi`. Each cut's truth is
//! the same integral over the part kept:
//!
//! - the rod about the axis, radius `5.5`, cuts the walls along helices: outside it
//!   `turns pi (36 - 30.25)`;
//! - the plane `y = 1.5` cuts them along rulings: below it `5.5 int clamp(1.5 - theta / pi,
//!   0, 1) d theta` over the turn, `5.5 pi`, and the same above.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_bodyq::{PointClass, classify_point, pick, tight_body_box, tight_box_charged};
use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeShape, Entity, EntityKind, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_make::{Screw, ScrewAxis, Span, Turn, block, cylinder, extrude, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Invariant, Tolerance, violations};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The square thread, one turn at pitch 2 about the y axis.
fn thread(turns: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(5.0, 0.0), p(6.0, 0.0), p(6.0, 1.0), p(5.0, 1.0)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.0,
        turns,
        law: vec![],
    };
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The rod about the y axis, radius `r`, from `y = -10` to `10`.
fn rod(r: f64) -> Brep {
    rod_with_seam(r, [0.6, 0.0, 0.8])
}

/// [`rod`] with its seam in the direction `x`.
fn rod_with_seam(r: f64, x: [f64; 3]) -> Brep {
    let f = frame([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], x);
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The slab `-10 <= x, z <= 10`, `lo <= y <= hi`.
fn slab(lo: f64, hi: f64) -> Brep {
    let f = frame([-10.0, lo, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let size = [20.0, hi - lo, 20.0].map(Length::from_mm);
    block(&f, size, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, which: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

fn procedural(body: &Brep) -> usize {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count()
}

/// The result is a valid body, keeps procedural walls, and has the closed form's volume.
fn assert_cut(what: &str, got: &Brep, want: f64) {
    assert_cut_within(what, got, want, 1e-9);
}

/// [`assert_cut`], the pcurves of a loop joining within `uv`.
fn assert_cut_within(what: &str, got: &Brep, want: f64, uv: f64) {
    // Within the zone: a screw wall's edges lie on its net, within the net's bound of the
    // definition (the operand itself is off by that at the default 1e-7).
    let zone = Tolerance { space: 1e-5, uv };
    let bad = violations(&got.edit(), zone);
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert!(procedural(got) > 0, "{what}: no procedural wall kept");
    let v = volume(got);
    assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} vs {want}");
}

/// A rod about the axis, radius `5.5`, cuts the walls along helices, which leave their faces
/// at the wall's end, at a piece's break and at the rod's seam (`BO32b`). Under a turn both
/// wall cuts build, certified, with the closed form's volume (`turns pi (36 - 30.25)`
/// outside the rod). At a whole turn the rod's parts are placed by a body query whose ray
/// meets a screw wall's certified net within its bound (`BO32c`), and the cut builds too.
#[test]
fn a_rod_about_the_axis_cuts_the_walls_along_helices() {
    let t = thread(0.75);
    assert_cut(
        "0.75",
        &run(&t, &rod(5.5), BooleanOp::Subtract),
        0.75 * PI * (36.0 - 30.25),
    );
    let t = thread(1.0);
    assert_cut(
        "1",
        &run(&t, &rod(5.5), BooleanOp::Subtract),
        PI * (36.0 - 30.25),
    );
}

/// The same rod through a thread a hair over a turn long, the rod's seam at the thread's start
/// (PF940). Its wall outside the thread is a strip winding once round with its two ends
/// overlapping in height, so it spans more than the rod's period while it covers each place
/// once. The check read the span and refused the body. Outside the rod is
/// `turns pi (36 - 30.25)`, inside it `turns pi (30.25 - 25)`.
#[test]
fn a_rod_through_a_thread_a_hair_over_a_turn() {
    let core = PI * 30.25 * 20.0;
    for turns in [1.001, 1.0058, 1.02] {
        let (t, r) = (thread(turns), rod_with_seam(5.5, [1.0, 0.0, 0.0]));
        let (over, inside) = (turns * PI * 5.75, turns * PI * 5.25);
        for (what, a, b, op, want) in [
            ("united", &t, &r, BooleanOp::Union, core + over),
            ("rod less", &r, &t, BooleanOp::Subtract, core - inside),
            ("thread less", &t, &r, BooleanOp::Subtract, over),
            ("common", &t, &r, BooleanOp::Intersect, inside),
        ] {
            let what = format!("{turns} {what}");
            assert_cut(&what, &run(a, b, op), want);
        }
    }
}

/// The pin's #23611 case: a square groove `4 <= r <= 4.4`, `0.5 <= y <= 0.9`, three turns at
/// pitch 1, cut from a rod of radius 4.2 about the axis from `y = 0` to `6`.
/// The flanks meet the rod along exact helices (`PF19-a4`, the closed form of
/// `scx_ssi::analytic`): each such edge on the rod lies at its radius to rounding, not to a
/// trace's tolerance, and climbs one pitch a turn from a flank's height. The volume is the
/// rod's less the groove's part inside it, `0.2 x 0.4` at centroid radius 4.1 over three
/// turns (Pappus).
#[test]
fn a_grooved_rod_meets_the_flanks_along_exact_helices() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(4.0, 0.5), p(4.4, 0.5), p(4.4, 0.9), p(4.0, 0.9)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 1.0,
        turns: 3.0,
        law: vec![],
    };
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let groove = screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let rod = cylinder(
        &f,
        Length::from_mm(4.2),
        Length::from_mm(6.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = run(&rod, &groove, BooleanOp::Subtract);
    let want = PI * 4.2 * 4.2 * 6.0 - 0.2 * 0.4 * 2.0 * PI * 4.1 * 3.0;
    let v = volume(&cut);
    assert!((v - want).abs() <= 1e-7 * want, "volume {v}, want {want}");
    let mut helices = 0;
    for face in cut.faces() {
        let Surface::Cylinder(c) = face.surface() else {
            continue;
        };
        if (c.radius().mm() - 4.2).abs() > 1e-12 {
            continue;
        }
        for u in face.uses() {
            let EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            helices += 1;
            for i in 0..=16 {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                let q = n.point(t, Approach::Above).unwrap();
                let r = fmath::hypot(q[0], q[2]);
                assert!((r - 4.2).abs() <= 1e-12, "radius {r} at {t}");
                // Right handed about +y from the profile's plane (`+x`): `x` turns towards `-z`.
                let turn = fmath::atan2(-q[2], q[0]) / (2.0 * PI);
                let lag = |flank: f64| {
                    let d = (q[1] - turn - flank).rem_euclid(1.0);
                    d.min(1.0 - d)
                };
                let miss = lag(0.5).min(lag(0.9));
                assert!(miss <= 1e-5, "pitch: {miss} off a flank at {t}");
            }
        }
    }
    assert!(
        helices >= 2,
        "the flanks meet the rod along helices: {helices}"
    );
    // The pin's trims on the flank (row `PF1578`): each helix the rod shares with a flank is a
    // row of the flank's net, so the flank's pcurve of it is that row's straight uv line (the
    // pin's iso line, two points). The pin's wall is its net; scx's is the screw's definition,
    // which the net (and so the row) follows within the net's bound, so the line lifts onto
    // the helix within a certified bound the use records: the wall's own.
    let mut straight = 0;
    for face in cut.faces() {
        let s: &Surface = face.surface();
        let Surface::Procedural(wall) = s else {
            continue;
        };
        for u in face.uses() {
            let EdgeShape::Curve {
                curve: curve @ Curve::Nurbs(_),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            let on_rod = cut.faces().any(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 4.2).abs() <= 1e-12)
                    && f.uses().any(|w| w.edge().id() == u.edge().id())
            });
            if !on_rod {
                continue;
            }
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                panic!("a flank use of a rod helix with no pcurve")
            };
            let Curve2::Line(_) = pc else {
                panic!("the flank's pcurve of a rod helix is no uv line: {pc:?}")
            };
            let acc = u.bound().map_or(0.0, |r| r.acc.length().mm());
            // The wall's bound, and the rounding the certificate adds (2e-14 here).
            assert!(
                acc <= wall.bound() + 1e-12,
                "the use records {acc}, past the wall's bound {}",
                wall.bound()
            );
            for i in 0..=64 {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                let gap = (s.point(pc.point(t)) - curve.point(t)).length();
                assert!(
                    gap <= acc,
                    "the uv line lifts {gap} off the helix at {t}, past {acc}"
                );
            }
            straight += 1;
        }
    }
    assert!(
        straight >= 2,
        "the flanks meet the rod along straight trims: {straight}"
    );
}

/// Points classify against the thread by the walls' certified nets (`BO32c`): a body query's
/// ray meets a screw wall's net within its bound, so each point's answer is the closed
/// form's. At the half turn (`x < 0` on `z = 0`) the thread fills `1 <= y <= 2` for `5 <= r
/// <= 6`; a quarter turn either way of it (`x = 0`, `z = +-5.5`) it fills `0.5 <= y <= 1.5`
/// on one side and `1.5 <= y <= 2.5` on the other, so of `y = 1.2` exactly one is inside.
#[test]
fn points_classify_against_the_walls_nets() {
    let t = thread(1.0);
    let inside = |p: [f64; 3]| {
        let class = classify_point(
            &t,
            Point3::new(p[0], p[1], p[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{p:?}: {e:?}"));
        match class {
            PointClass::In(r) => r != t.outside().id(),
            PointClass::On(e) => panic!("{p:?}: on {e:?}"),
            _ => panic!("{p:?}: {class:?}"),
        }
    };
    assert!(inside([-5.5, 1.5, 0.0]), "in the half turn");
    for p in [
        [-5.5, 0.5, 0.0],
        [-5.5, 2.5, 0.0],
        [-4.5, 1.5, 0.0],
        [-6.5, 1.5, 0.0],
    ] {
        assert!(!inside(p), "{p:?}: outside the half turn");
    }
    let (a, b) = (inside([0.0, 1.2, 5.5]), inside([0.0, 1.2, -5.5]));
    assert!(a != b, "a quarter turn either way ({a}, {b})");
}

/// A pick ray meets a screw wall through its net (`BO32f`). A quarter turn either way of the
/// half turn (`x = 0`, `z = +-5.5`) the thread fills `0.5 <= y <= 1.5` on one side and
/// `1.5 <= y <= 2.5` on the other, so a ray along `+y` from `y = -5` enters the lower wall
/// and leaves by the upper at depths `5.5` and `6.5` on one side, `6.5` and `7.5` on the
/// other, each within the net's bound of the definition, on a procedural face. The walls
/// the ray misses (the other piece of each, every hull of which it clears) are no dip.
#[test]
fn a_pick_ray_meets_the_walls_through_their_nets() {
    let t = thread(1.0);
    let depths = |z: f64| {
        let hits = pick(
            &t,
            Point3::new(0.0, -5.0, z),
            Vec3::new(0.0, 1.0, 0.0),
            EntityKind::Face,
            Length::from_mm(0.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{z}: {e:?}"));
        for h in &hits {
            let Entity::Face(f) = h.entity else {
                panic!("{z}: {h:?}")
            };
            assert!(h.distance == 0.0, "{z}: {h:?}");
            assert!(
                matches!(t.face(f).unwrap().surface(), Surface::Procedural(_)),
                "{z}: {h:?}"
            );
        }
        hits.iter().map(|h| h.depth).collect::<Vec<_>>()
    };
    let (a, b) = (depths(5.5), depths(-5.5));
    let is = |d: &[f64], lo: f64| {
        d.len() == 2 && (d[0] - lo).abs() < 1e-5 && (d[1] - lo - 1.0).abs() < 1e-5
    };
    assert!(
        is(&a, 5.5) && is(&b, 6.5) || is(&a, 6.5) && is(&b, 5.5),
        "{a:?} {b:?}"
    );
}

#[test]
fn a_plane_square_to_the_axis_cuts_the_thread_along_rulings() {
    let t = thread(1.0);
    let below = slab(-10.0, 1.5);
    assert_cut(
        "below the plane",
        &run(&t, &below, BooleanOp::Intersect),
        5.5 * PI,
    );
    assert_cut(
        "above the plane",
        &run(&t, &below, BooleanOp::Subtract),
        5.5 * PI,
    );
}

/// The bbench `coil` (CO33): a disk of radius 0.5 at (7, 0.75), screwed two turns at pitch
/// 2.5 about the y axis, joined into one tube, and a rod of radius 2 and length 15 leaning
/// through it. The tube's walls close round the profile, so each face's box spans the period
/// of the profile's direction and a few ulps more; the net is read over that period.
fn coil_and_rod() -> (Brep, Brep) {
    let doc = Document::default();
    let disk = Segment::circle(Point2::new(7.0, 0.75), 0.5, Sense::Forward);
    let region = Region::new(vec![disk], vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.5,
        turns: 2.0,
        law: vec![],
    };
    let down = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let coil = screw(
        &region,
        &down,
        ScrewAxis::of(&down),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let unit = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let d = unit([-1.0, 2.5, 1.0]);
    let x = unit([1.0 - d[0] * d[0], -d[0] * d[1], -d[0] * d[2]]);
    let rod = cylinder(
        &frame([2.5, -6.5, 0.5], d, x),
        Length::from_mm(2.0),
        Length::from_mm(15.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    (coil, rod)
}

/// The coil unites with the rod into a valid body that keeps its screw walls, and so does
/// their common part: its shell placement reads the volume sign of a shell with a screw wall
/// through the wall's certified net, the enclosure padded by the net's bound (io4 slice 3).
/// The union's volume is checked by the ignored test below (its integrals are slow).
///
/// The common part's volume against two truths that share no code with `scx-mass`: the
/// quadrature [`coil_in_rod`] (within [`COIL_IN_ROD_ERR`]) and the brep-bench oracle's,
/// `7 pi^2 + 60 pi - 255.25976710721136 = 2.3230229158`, from the union two other kernels
/// agree on to `1.7e-10` relative (`corpus/brep-bench.tsv`; `5e-8` of the common part). scx's
/// volume is read at `1e-9`; the walls' nets stray from their definition by at most the read
/// bound, `1e-5`, over the part's area of under `15` (14.75). The pin builds the same common
/// part (5 faces), 2.3230249757 with walls at `1e-5` and 2.3230228831 at `1e-6` (io5 slice 1,
/// research 88); scx's is 2.3230229247.
#[test]
fn the_coil_unites_with_a_leaning_rod() {
    let (coil, rod) = coil_and_rod();
    let united = run(&coil, &rod, BooleanOp::Union);
    let bad = violations(
        &united.edit(),
        Tolerance {
            space: 1e-5,
            uv: 1e-9,
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert!(procedural(&united) > 0, "no procedural wall kept");
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let common = boolean(&coil, &rod, BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let bad = violations(
        &common.edit(),
        Tolerance {
            space: 1e-5,
            uv: 1e-9,
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert!(procedural(&common) > 0, "no procedural wall kept");
    let v = volume(&common);
    let quadrature = coil_in_rod(4000, 1000);
    let oracle = 7.0 * PI * PI + 60.0 * PI - 255.259_767_107_211_36;
    assert!(
        (quadrature - oracle).abs() <= COIL_IN_ROD_ERR,
        "the two truths: {quadrature} vs {oracle}"
    );
    let walls = 1e-5 * 15.0;
    assert!(
        (v - quadrature).abs() <= walls + COIL_IN_ROD_ERR,
        "common part {v} vs quadrature {quadrature}"
    );
    assert!(
        (v - oracle).abs() <= walls + 5e-8,
        "common part {v} vs oracle {oracle}"
    );
}

/// The bound on [`coil_in_rod`] at `(4000, 1000)`: thirty times its distance from the oracle
/// and from the same sum at `(16000, 4000)` (both about `3.2e-6`). The sum is the midpoint
/// rule over kinks (where a chord's end crosses the rod's wall or caps), whose error falls
/// unevenly with the step (`1.1e-5`, `4.0e-5`, `3.4e-6` between successive doublings from
/// `(1000, 250)`), so the bound is that wide.
const COIL_IN_ROD_ERR: f64 = 1e-4;

/// The coil of [`coil_and_rod`] inside its rod, by quadrature sharing no code with
/// `scx-mass` (io5 slice 1). The coil is the disc of radius `0.5` about `(rho, h) = (7,
/// 0.75)` in the meridian half-plane, turned right-handed about `z` through `theta` in `[0,
/// 4 pi]` and raised `2.5 theta / (2 pi)`. The motion moves a point at radius `rho` across its
/// meridian plane at `rho` per radian (the rise lies in the plane), so `dV = rho drho dh
/// dtheta`. At fixed `theta, h` the points `rho e(theta) + (0, 0, h + 2.5 theta / (2 pi))`
/// form a line, which meets the rod (radius `2` about the line from `(2.5, -6.5, 0.5)` along
/// `(-1, 2.5, 1)`, `0 <= s <= 15`) in one interval: the quadratic's roots for the wall,
/// clipped by the caps' slab and the disc's chord. `int rho drho` over it is exact. The
/// rest, over `theta` and `h = 0.75 + 0.5 sin phi` (no square-root end at the disc's rim), is
/// the midpoint rule on `n_theta x n_phi` cells.
fn coil_in_rod(n_theta: u32, n_phi: u32) -> f64 {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let off =
        |a: [f64; 3], k: f64, b: [f64; 3]| [a[0] - k * b[0], a[1] - k * b[1], a[2] - k * b[2]];
    let l = 8.25_f64.sqrt();
    let d = [-1.0 / l, 2.5 / l, 1.0 / l];
    let (base, radius, length) = ([2.5, -6.5, 0.5], 2.0, 15.0);
    let dt = 4.0 * PI / f64::from(n_theta);
    let dp = PI / f64::from(n_phi);
    let mut sum = 0.0;
    for i in 0..n_theta {
        let t = (f64::from(i) + 0.5) * dt;
        let (s, c) = fmath::sin_cos(t);
        let e = [c, s, 0.0];
        let ed = dot(e, d);
        let ep = off(e, ed, d);
        let a = dot(ep, ep);
        for j in 0..n_phi {
            let p = -PI / 2.0 + (f64::from(j) + 0.5) * dp;
            let (s, c) = fmath::sin_cos(p);
            let (h, w) = (0.75 + 0.5 * s, 0.5 * c);
            let q = off([0.0, 0.0, h + 2.5 * t / (2.0 * PI)], 1.0, base);
            let qd = dot(q, d);
            let qp = off(q, qd, d);
            let b = dot(ep, qp);
            let disc = b * b - a * (dot(qp, qp) - radius * radius);
            if disc <= 0.0 {
                continue;
            }
            let root = disc.sqrt();
            let (mut lo, mut hi) = ((-b - root) / a, (-b + root) / a);
            if ed == 0.0 {
                if !(0.0..=length).contains(&qd) {
                    continue;
                }
            } else {
                let (s0, s1) = (-qd / ed, (length - qd) / ed);
                lo = lo.max(s0.min(s1));
                hi = hi.min(s0.max(s1));
            }
            lo = lo.max(7.0 - w);
            hi = hi.min(7.0 + w);
            if hi > lo {
                // dh = w dphi
                sum += (hi * hi - lo * lo) / 2.0 * w;
            }
        }
    }
    sum * dt * dp
}

/// The coil's union against truth: the tube is `7 pi^2` (Pappus: the disk's area times its
/// centre's path round the axis, two turns) and the rod `60 pi`, so the union lies between
/// the rod and their sum, and within the walls' read bound times their area (1e-5 x 480) of
/// the brep-bench oracle's volume, 255.25976710721136 (`corpus/brep-bench.tsv`). Ignored for
/// time: the volume integrals over the screw walls take about 15 s at `1e-9` (CO33 Open).
/// Run it with
/// `cargo nextest run -p scx-make --run-ignored only -E 'test(screw_boolean::the_coil_union_has)'`.
#[test]
#[ignore = "slow (about 15 s of volume integrals over screw walls); run with --run-ignored only (CO33)"]
fn the_coil_union_has_its_truth_volume() {
    let (coil, rod) = coil_and_rod();
    let tube = 7.0 * PI * PI;
    let bar = 60.0 * PI;
    let (zone, area) = (1e-5, 480.0);
    assert!((volume(&coil) - tube).abs() <= zone * area, "tube");
    let u = volume(&run(&coil, &rod, BooleanOp::Union));
    assert!(u > bar && u < tube + bar, "the rod meets the tube: {u}");
    assert!((u - 255.259_767_107_211_36).abs() <= zone * area, "{u}");
}

/// brep-bench's `parts/knurled-cap-threaded-inside` (`corpus/brep-bench.tsv`): a cap
/// revolved from its section, 90 knurls on its rim, and a trapezoid ridge screwed five turns
/// at pitch 2.7 inside the skirt, cut to `2 <= z <= 8.8`, all united at once. The ridge
/// runs past the skirt's inner wall (radius 13.85) to 14, so its flanks meet that wall along
/// exact helices (`PF19-a4`), each a row of the flank's net inside its span; the flank's
/// pcurve of such a helix is that row's line (`PF104`). The volume is the case's closed form
/// within the relative `1e-6` of [`assert_cut`].
///
/// The area (`PF502`): the integration is converged (the same to 1e-13 at accuracies 1e-9
/// and 1e-13), and what is left of the closed form is the body's own geometry. The thread's
/// two end faces (`z = 2`, `z = 8.8`) are bounded by the plane's sections of the flanks,
/// Archimedean spirals that are NURBS fits certified to about `4e-7` (Krawczyk), about 19
/// long each: each end face is within `2 * 19 * 4e-7` of its closed form
/// `2 pi / p * int r w(r) dr` over `12.8 <= r <= 13.85`, and the whole area within `1e-8`
/// relative (found `1.0e-9`; scx-bench had `2.5e-8` on 12-03).
#[test]
fn a_knurled_cap_unites_with_its_inner_thread() {
    let doc = Document::default();
    let region = |pts: &[[f64; 2]]| {
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        Region::new(segs, vec![], doc.resolution()).unwrap()
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let section = region(&[
        [0.0, 10.4],
        [13.85, 10.4],
        [13.85, 0.0],
        [14.75, 0.0],
        [14.75, 11.6],
        [0.0, 11.6],
    ]);
    let shell = revolve(&section, &xz, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let th = 4f64.to_radians();
    let p = |r: f64, a: f64| [r * fmath::cos(a), r * fmath::sin(a)];
    let mut parts: Vec<Brep> = (0..90)
        .map(|n| {
            let n = f64::from(n);
            let q = region(&[
                p(14.75, (n + 0.5) * th),
                p(15.05, (n + 0.625) * th),
                p(15.05, (n + 0.875) * th),
                p(14.75, (n + 1.0) * th),
            ]);
            let span = Span::new(Length::from_mm(1.0), Length::from_mm(10.2));
            extrude(&q, &up, span, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
        .collect();
    let w = |r: f64| 0.675 + (r - 12.8) * 2.0 / 3f64.sqrt();
    let (r0, r1, z0) = (12.8, 14.0, 2.0 - 2.7);
    let trapezoid = region(&[
        [r0, z0 - w(r0) / 2.0],
        [r1, z0 - w(r1) / 2.0],
        [r1, z0 + w(r1) / 2.0],
        [r0, z0 + w(r0) / 2.0],
    ]);
    let motion = Screw {
        pitch: 2.7,
        turns: 5.0,
        law: vec![],
    };
    let ridge = screw(
        &trapezoid,
        &xz,
        ScrewAxis::of(&xz),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let axis = frame([0.0, 0.0, 2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cutter = cylinder(
        &axis,
        Length::from_mm(14.5),
        Length::from_mm(6.8),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    parts.push(run(&ridge, &cutter, BooleanOp::Intersect));
    let rest: Vec<&Brep> = parts.iter().collect();
    let mut scratch = Scratch::new();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cap = boolean_all(&shell, &rest, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("union: {e}"))
        .body;
    let v = volume(&cap);
    let want = 2_043.077_514_290_772_5;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    let a = scx_mass::area(
        &cap,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value;
    let want = 4_019.180_497_004_964_3;
    assert!((a - want).abs() <= 1e-8 * want, "area {a}, want {want}");
    // The end faces: the section across the ridge at radius r spans 2 pi w(r) / p of turn.
    let s3 = 3f64.sqrt();
    let prim = |r: f64| 0.675 * r * r / 2.0 + (2.0 / s3) * (r * r * r / 3.0 - 12.8 * r * r / 2.0);
    let end = 2.0 * PI / 2.7 * (prim(13.85) - prim(12.8));
    let ends: Vec<f64> = cap
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                let z = p.frame().origin().z;
                z == 2.0 || z == 8.8
            })
        })
        .map(|f| {
            scx_mass::face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    assert_eq!(ends.len(), 2, "{ends:?}");
    for e in ends {
        assert!(
            (e - end).abs() <= 2.0 * 19.0 * 4e-7,
            "end face {e}, want {end}"
        );
    }
}

/// A cut that cannot be closed is refused by name and never answers the body unchanged (the
/// pin's #23768, its `a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_
/// unchanged`). A ring sector `8 <= r <= 12`, `-1 <= z <= 1` over `0 <= theta <= pi / 3` has a
/// screwed groove `9 <= r <= 11`, half a millimetre each side of its helix (lead 0.5, from
/// -140 degrees over 280): `80 pi / 3 - 20 pi / 3`. It is cut by the screw sweep of a disc of
/// radius 1 lying square to the axis on the groove's top or bottom wall, which touches both
/// its side walls and takes `pi / 24`. The pin refuses both; scx refuses the sweep's NURBS
/// (`Unsupported(Nurbs)`), or since PF1917 (the rim's level wall read in closed form) the
/// walls' meeting (`Unsupported(SsiPair)`). Once NURBS operands reach the imprint (N1) the cut
/// must build at `479 pi / 24` or refuse by name; a `Defect` there is a bug to file, so this
/// test fails on it (TG38).
#[test]
fn a_cut_by_a_screwed_disc_touching_a_groove_is_refused_or_exact() {
    let doc = Document::default();
    let (lead, a0, turns) = (0.5, (-140_f64).to_radians(), 280.0 / 360.0);
    let lift = lead * a0 / (2.0 * PI);
    let start = Vec3::new(fmath::cos(a0), fmath::sin(a0), 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let rect = |x: [f64; 2], y: [f64; 2]| {
        let c = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]
            .map(|[x, y]| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
        Region::new(sides.collect(), vec![], doc.resolution()).unwrap()
    };
    let turn = Turn::Partial {
        from: 0.0,
        to: PI / 3.0,
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sector = revolve(
        &rect([8.0, 12.0], [-1.0, 1.0]),
        &xz,
        turn,
        &mut PlainCx::new().cx(&doc),
    );
    let axis = ScrewAxis {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: up,
    };
    let motion = Screw {
        pitch: lead,
        turns,
        law: vec![],
    };
    let origin = Point3::new(0.0, 0.0, lift);
    let section = Frame::new(origin, start.cross(up), start).unwrap();
    let groove = screw(
        &rect([9.0, 11.0], [-0.5, 0.5]),
        &section,
        axis,
        &motion,
        &mut PlainCx::new().cx(&doc),
    );
    let cut = run(
        &sector.unwrap().body,
        &groove.unwrap().body,
        BooleanOp::Subtract,
    );
    let want = 20.0 * PI;
    assert!((volume(&cut) - want).abs() <= 1e-6 * want);
    // SolidCraft's `perf_screwed_disc_groove`: the cut's tight box ran past 7 minutes (PF1689).
    // The groove lies inside the sector, so the box is the sector's: `8 cos(pi / 3) <= x <=
    // 12`, `0 <= y <= 12 sin(pi / 3)`, `-1 <= z <= 1`.
    let s = 12.0 * fmath::sin(PI / 3.0);
    assert_boxed_in_bounded_work("cut", &cut, [4.0, 0.0, -1.0, 12.0, s, 1.0]);
    for wall in [0.5, -0.5] {
        let circle = Segment::circle(Point2::new(10.0, 0.0), 1.0, Sense::Forward);
        let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
        let at = Frame::new(origin + up * wall, up, start).unwrap();
        let ramp = screw(&disc, &at, axis, &motion, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match boolean(&cut, &ramp, BooleanOp::Subtract, &mut cx) {
            Ok(d) => {
                let (got, want) = (volume(&d.body), 479.0 * PI / 24.0);
                assert!((got - want).abs() <= 1e-6 * want, "{wall}: {got}, {want}");
            }
            // The disc's rim sweeps a level circle's wall the union reads by its closed forms
            // since PF1917; the walls' meeting with the groove's is the named SSI refusal.
            Err(e) => assert!(
                matches!(
                    e,
                    BooleanError::Unsupported(
                        BooleanUnsupported::Nurbs { .. } | BooleanUnsupported::SsiPair { .. }
                    )
                ),
                "{wall}: {e:?}"
            ),
        }
    }
}

/// The thread with a block grown from its start face (PF660, the shape of the pin's "extrude
/// the start face of a coil"). The outer helices are tangent to the block's wall `x = 6` at
/// the corners the two bodies share. The two vertices place each corner, so nothing in the
/// union rests on a foot on a helix and nothing is Sampled: `V = turns 11 pi + 1`, whichever
/// body comes first (PF661).
#[test]
fn a_block_grown_from_the_start_face_owes_no_edge_foot() {
    for turns in [0.5, 0.75] {
        let at = frame([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let grown = block(
            &at,
            [1.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(turns);
        for (what, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let what = format!("turns {turns}, {what}");
            let got = run(a, b, BooleanOp::Union);
            assert_cut(&what, &got, turns * 11.0 * PI + 1.0);
            let owed = sampled_warnings(&got);
            assert!(owed.is_empty(), "{what}: {owed:?}");
        }
    }
}

/// The same union with a block whose edges run on other parameters than the thread's: the
/// same box set out from its far corner (its edges run the other way), a box twice as wide and
/// one from a millimetre below (an edge is split at the thread's corner, so its piece is part
/// of it), and the box a fifth of the zone aside (the two lines stand apart by that, and so do
/// a face's pcurves where one edge is the thread's and the next the block's). The thread's
/// walls keep their own pcurves, carried onto the block's edges (PF661).
#[test]
fn a_block_grown_from_the_start_face_builds_on_any_edge_parameter() {
    let aside = Document::default().resolution().zone().mm() / 5.0;
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let back = [-1.0, 0.0, 0.0];
    let exact = 1e-9;
    for (what, at, size, gain, uv) in [
        (
            "far corner",
            frame([6.0, 1.0, 0.0], z, back),
            [1.0; 3],
            1.0,
            exact,
        ),
        (
            "wide",
            frame([5.0, 0.0, 0.0], z, x),
            [2.0, 1.0, 1.0],
            2.0,
            exact,
        ),
        (
            "below",
            frame([5.0, -1.0, 0.0], z, x),
            [1.0, 2.0, 1.0],
            2.0,
            exact,
        ),
        (
            "aside",
            frame([5.0, aside, 0.0], z, x),
            [1.0; 3],
            1.0,
            aside + exact,
        ),
    ] {
        let grown = block(
            &at,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(0.5);
        for (order, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let got = run(a, b, BooleanOp::Union);
            assert_cut_within(&format!("{what}, {order}"), &got, 5.5 * PI + gain, uv);
        }
    }
}

/// A block on the start face that runs past the thread's inner corner `x = 5` (`PF745`). The
/// inner helix leaves that corner along the block's wall `z = 0`, so stage 2 reads a short span
/// of the helix on the wall. It reads it through the screw wall's net, so a net's gap farther
/// than the coincidence, and the span's open end stands that much off the wall's edge. The two
/// bodies share no volume: `V = turns 11 pi + 2`, whichever comes first.
#[test]
fn a_block_past_the_threads_inner_corner_is_united() {
    for (turns, x) in [(0.5, 4.0), (0.5, 4.5), (0.75, 4.0)] {
        let grown = block(
            &frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [2.0, 1.0, 1.0].map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(turns);
        for (what, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let got = run(a, b, BooleanOp::Union);
            let what = format!("turns {turns}, x {x}, {what}");
            assert_cut(&what, &got, turns * 11.0 * PI + 2.0);
        }
    }
}

/// The volume of the half turn of the thread united with the block `lo..hi`: the two bodies'
/// own, less the block's share of each ray of the thread, by the midpoint rule in the turn.
fn half_turn_and_block(lo: [f64; 3], hi: [f64; 3]) -> f64 {
    const RAYS: u32 = 400_000;
    let step = PI / f64::from(RAYS);
    let shared: f64 = (0..RAYS)
        .map(|i| {
            let turn = (f64::from(i) + 0.5) * step;
            let (c, s) = (fmath::cos(turn), -fmath::sin(turn));
            let mut r = [5.0_f64, 6.0];
            for (d, a, b) in [(c, lo[0], hi[0]), (s, lo[2], hi[2])] {
                let (p, q) = (a / d, b / d);
                r = [r[0].max(p.min(q)), r[1].min(p.max(q))];
            }
            let y = turn / PI;
            let rise = (y + 1.0).min(hi[1]) - y.max(lo[1]);
            let across = if r[1] > r[0] {
                r[1] * r[1] - r[0] * r[0]
            } else {
                0.0
            };
            0.5 * across * rise.max(0.0) * step
        })
        .sum();
    let block: f64 = (0..3).map(|k| hi[k] - lo[k]).product();
    5.5 * PI + block - shared
}

/// A block a few micrometres into the thread's start face (PF800). Its edge on `x = 6` stands
/// up to a resolution off the outer cylinder, so the line it becomes there is a near form and
/// the two faces part by a step. The use records that step and the merged vertex records its
/// move, inside the resolution, so the volume closes the faces onto the edge. Unrecorded, the
/// step's leak was up to 2.5e-5 of volume, and it moved with the body.
#[test]
fn a_step_inside_the_resolution_is_recorded_and_closed() {
    let doc = Document::default();
    let zone = doc.resolution().zone();
    for (x, wide, deep) in [
        (4.0, 2.0, 0.003),
        (4.0, 2.0, 0.009),
        (4.0, 2.0, 0.01),
        (4.0, 2.0, 0.0109),
        (5.0, 1.0, 0.009),
    ] {
        let grown = block(
            &frame([x, 0.0, -deep], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [wide, 1.0, 1.0].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let wound = thread(0.5);
        let want = half_turn_and_block([x, 0.0, -deep], [x + wide, 1.0, 1.0 - deep]);
        for (order, a, b) in [
            ("block first", &grown, &wound),
            ("thread first", &wound, &grown),
        ] {
            let what = format!("x {x}, {deep} deep, {order}");
            let got = run(a, b, BooleanOp::Union);
            let near = |v: f64, what: &str| {
                assert!((v - want).abs() <= 2e-7, "{what}: {v} vs {want}");
            };
            near(volume(&got), &what);

            // Every line on a cylinder records the distance it stands off it, greatest at an end;
            // one on the cylinder records nothing.
            let mut farthest = 0.0_f64;
            for face in got.faces() {
                let Surface::Cylinder(c) = face.surface() else {
                    continue;
                };
                for u in face.uses() {
                    let EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval,
                    } = u.edge().shape()
                    else {
                        continue;
                    };
                    let off = [interval.min(), interval.max()]
                        .map(|t| {
                            let p = line.point(t);
                            (fmath::hypot(p.x, p.z) - c.radius().mm()).abs()
                        })
                        .into_iter()
                        .fold(0.0, f64::max);
                    farthest = farthest.max(off);
                    match u.bound() {
                        None => assert!(off < 1e-13, "{what}: {off} unrecorded"),
                        Some(r) => {
                            let r = r.acc.length().mm();
                            assert!(
                                r >= off && r <= 1.05 * off + zone.mm() / 512.0,
                                "{what}: {r} for a step of {off}"
                            );
                        }
                    }
                }
            }
            // The block's line `x = 6`, `z = -deep` is among them.
            let step = fmath::hypot(6.0, deep) - 6.0;
            assert!(farthest > step - 1e-13, "{what}: {farthest}");

            // Moved, the records go along, and the volume with them.
            let mut moved = got.edit();
            let by = Affine::translation(Vec3::new(10.0, 10.0, 10.0));
            moved.transform(&by, &doc).unwrap();
            let (moved, _) = moved
                .finish(&doc)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(volume(&moved), &format!("{what}, moved"));
        }
    }
}

/// PF1156: a unit block whose face `x = 5` touches the thread's inner wall along its ruling
/// at `y = 0`, its bottom `0.01` under the thread's start, unites with it in either order,
/// as the pin builds it. The screw edge from the touch dips under the block's bottom within
/// a hair of that face: its end merges with the block's corner `1.000001e-5` off, the vertex
/// `5e-6` from each, and the piece between lies on the face within that gap, as stage 4 read
/// it (thread first it was refused as `Nurbs` at the block's face). Each result checks as a
/// solid and has the pin's volume to `1e-9`, in both orders.
#[test]
fn a_block_touching_the_inner_wall_unites_in_either_order() {
    for (turns, pin) in [(0.5, 18.278_759_561_43), (0.75, 26.918_139_358_80)] {
        let t = thread(turns);
        let f = frame([4.0, 0.0, -0.01], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let b = block(
            &f,
            [1.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        for (what, x, y) in [("thread first", &t, &b), ("block first", &b, &t)] {
            let got = run(x, y, BooleanOp::Union);
            let doc = Document::default();
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&got, &mut cx, scx_check::Scope::Import).unwrap();
            assert_eq!(
                report.class,
                scx_check::Class::Solid,
                "{turns} {what}: {report:?}"
            );
            let v = volume(&got);
            assert!(
                (v - pin).abs() <= 1e-9 * pin,
                "{turns} {what}: {v} vs {pin}"
            );
            // PF801: the merged vertex records `5e-6`, and the two uses meeting there end at
            // one uv on each face (they stood `2e-8` apart before), as the pin trims both to it.
            let bad = violations(
                &got.edit(),
                Tolerance {
                    space: 1e-5,
                    uv: 1e-9,
                },
            );
            assert!(!bad.contains(&Invariant::UvGap), "{turns} {what}: {bad:?}");
        }
    }
}

/// Blocks a hair and a quarter above the start face of the 0.75-turn thread (`PF802`), cut to
/// end at the thread's rim `x = 6`. Shell placement once refused them,
/// `Unsupported(Mass(ProceduralGap))`: the sign of a shell with a screw wall read its net only
/// when the net was exact. The sign now reads a certified net, padded by its bound, so they
/// build. The bodies share no volume: `V = 0.75 * 11 pi + (6 - x)`, whichever comes first.
#[test]
fn blocks_above_the_start_face_of_a_three_quarter_turn_are_united() {
    let turns = 0.75;
    let wound = thread(turns);
    for z in [0.01, 0.25] {
        for y in [0.0, 0.5, 1.0] {
            for x in [4.0, 4.5, 5.0] {
                let grown = block(
                    &frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                    [6.0 - x, 1.0, 1.0].map(Length::from_mm),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body;
                for (what, a, b) in [
                    ("thread first", &wound, &grown),
                    ("block first", &grown, &wound),
                ] {
                    let got = run(a, b, BooleanOp::Union);
                    let what = format!("x {x}, y {y}, z {z}, {what}");
                    assert_cut(&what, &got, turns * 11.0 * PI + (6.0 - x));
                }
            }
        }
    }
}

/// PF746: a round thread, a circle of radius `0.4` about `(5.5, 0.5)` swept half a turn, and a
/// rod along `z` whose rim is that circle on the thread's start face, the rod on the side the
/// thread leaves. The rim is an arc shared by the rod's end and the screw wall, on parameters
/// that differ by the two seams. `Build::carried` moves only lines and equal curves, so it
/// leaves this piece to the wall's own writer, which writes the rim exactly: every order
/// builds, contract-clean, with the closed form's volume, as the pin does (`9.187906697533`
/// for the union). `V_thread = 0.5 * 2 pi * 5.5 * pi 0.16` (Pappus), `V_rod = pi 0.16`.
#[test]
fn a_rod_on_a_round_threads_start_face_shares_its_rim() {
    let doc = Document::default();
    let thread_v = 0.5 * 2.0 * PI * 5.5 * PI * 0.16;
    let rod_v = PI * 0.16;
    let c = Point2::new(5.5, 0.5);
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // Each thread seam with one rod seam: the circles' starts a quarter turn, half a turn,
    // none and an angle off the axes apart.
    let (down, aslant) = ([0.0, -1.0, 0.0], [0.6, 0.8, 0.0]);
    for (seam, x) in [
        (Point2::new(5.9, 0.5), down),
        (Point2::new(5.5, 0.9), [1.0, 0.0, 0.0]),
        (Point2::new(5.1, 0.5), aslant),
        (Point2::new(5.9, 0.5), aslant),
    ] {
        let seg = Segment::circle_seamed_at(c, 0.4, seam, Sense::Forward).unwrap();
        let region = Region::new(vec![seg], vec![], doc.resolution()).unwrap();
        let motion = Screw {
            pitch: 2.0,
            turns: 0.5,
            law: vec![],
        };
        let wound = screw(
            &region,
            &plain,
            ScrewAxis::of(&plain),
            &motion,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let rod = cylinder(
            &frame([5.5, 0.5, 0.0], [0.0, 0.0, 1.0], x),
            Length::from_mm(0.4),
            Length::from_mm(1.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        for (what, a, b, op, want) in [
            (
                "rod first",
                &rod,
                &wound,
                BooleanOp::Union,
                thread_v + rod_v,
            ),
            (
                "thread first",
                &wound,
                &rod,
                BooleanOp::Union,
                thread_v + rod_v,
            ),
            ("rod less", &rod, &wound, BooleanOp::Subtract, rod_v),
            ("thread less", &wound, &rod, BooleanOp::Subtract, thread_v),
        ] {
            let what = format!("seam {seam:?}, rod x {x:?}, {what}");
            let got = run(a, b, op);
            let bad = violations(
                &got.edit(),
                Tolerance {
                    space: 1e-5,
                    uv: 1e-9,
                },
            );
            assert!(bad.is_empty(), "{what}: {bad:?}");
            let v = volume(&got);
            assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} vs {want}");
        }
    }
}

/// The square thread of [`thread`], one turn, its profile turned `ang` about the axis and
/// raised `ang / pi`: the same helix started `ang` on.
fn thread_started(ang: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(5.0, 0.0), p(6.0, 0.0), p(6.0, 1.0), p(5.0, 1.0)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.0,
        turns: 1.0,
        law: vec![],
    };
    let (c, s) = (fmath::cos(ang), fmath::sin(ang));
    let plain = frame([0.0, ang / PI, 0.0], [s, 0.0, c], [c, 0.0, -s]);
    screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// PF1684: two threads on one helix, the second started `ang` on:
/// their walls are one screw surface over the angles both reach (the SSI's phased twin);
/// each shared helix edge is written on the other's wall by the wall's own writer, exact
/// from the definitions, and the second's end rulings inside the first's wall get their
/// exact pcurves. The overlap is the turn both reach, `(1 - ang / 2 pi) 11 pi`, so union,
/// common and difference in either order have the closed forms, which the pin's volumes
/// match. `uv` is how far the pcurves of a loop may stand apart where they meet. No run is
/// left to its samples: each piece of one thread's helix along the other's edge is proved by
/// the screws' exact phased map (PF1730).
fn threads_a_phase_apart_combine(ang: f64, uv: f64) {
    let whole = 11.0 * PI;
    let common = (1.0 - ang / (2.0 * PI)) * whole;
    let (a, b) = (thread_started(0.0), thread_started(ang));
    for (which, want) in [
        (BooleanOp::Union, 2.0 * whole - common),
        (BooleanOp::Intersect, common),
        (BooleanOp::Subtract, whole - common),
    ] {
        for (o, x, y) in [("ab", &a, &b), ("ba", &b, &a)] {
            let what = format!("{ang:.3} {which:?} {o}");
            let got = run(x, y, which);
            assert_cut_within(&what, &got, want, uv);
            // every shared helix proved along its edge (PF1730: by the screws' phased map), so
            // no edge owes the run's proof or the pin's retry of it
            let owed: Vec<_> = sampled_warnings(&got)
                .into_iter()
                .filter(|w| {
                    matches!(
                        w.kind,
                        WarningKind::Sampled {
                            owed: Owed::RunAlongSampled | Owed::PinRetry
                        }
                    )
                })
                .collect();
            assert!(owed.is_empty(), "{what}: {owed:?}");
        }
    }
}

/// [`threads_a_phase_apart_combine`] at a half turn: the pin builds all 12 runs (union
/// 51.836, common and differences 17.279).
#[test]
fn threads_on_one_helix_a_half_turn_apart_combine() {
    threads_a_phase_apart_combine(PI, 1e-9);
}

/// [`threads_a_phase_apart_combine`] at a quarter turn: the pin builds all 12 runs (union
/// 43.197, common 25.918, differences 8.639). The second's end rulings lie inside the
/// first's walls, their pcurves exact at the ruling's angle; the first's helix edge meets
/// them at a vertex cut on its net row, which stands off the definition along the lift by
/// the net's recorded bound (under the zone), so the two pcurves' ends there differ in `u`
/// by that bound over the wall's rate (between 1e-6 and 1e-5; in 3-D within the zone, which
/// the check holds).
#[test]
fn threads_on_one_helix_a_quarter_turn_apart_combine() {
    threads_a_phase_apart_combine(0.5 * PI, 1e-5);
}

/// The work a body's tight box may take: the sum of its faces' own boxes, each searched
/// whole, bounds the body pass, which reads each face once and passes over what the box so
/// far holds. SolidCraft measures every body it makes (`Body::exact_bounds`), so a box that
/// runs on is a hang there (PF1689).
fn assert_boxed_in_bounded_work(what: &str, body: &Brep, truth: [f64; 6]) {
    let doc = Document::default();
    let (stop, mut budget) = (Stop::new(), Budget::new(1 << 40));
    for f in body.faces() {
        tight_box_charged(
            body,
            Entity::Face(f.id()),
            &mut Scratch::new(),
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{what}: face {:?}: {e:?}", f.id()));
    }
    let faces = budget.used();
    let settings = Settings::new().with_budget(faces);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = tight_body_box(body, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: in the faces' work {faces}: {e:?}"));
    let zone = doc.resolution().zone().mm();
    let (l, h) = (got.min(), got.max());
    let sides = [l.x, l.y, l.z, h.x, h.y, h.z];
    for i in 0..6 {
        // The box holds the body and is past it by at most twice the zone.
        let past = if i < 3 {
            truth[i] - sides[i]
        } else {
            sides[i] - truth[i]
        };
        assert!(
            (0.0..=2.0 * zone).contains(&(past + 1e-12)),
            "{what}: side {i}: {sides:?} vs {truth:?}"
        );
    }
}

/// SolidCraft's M10 thread (`perf_thread_m10_union`): the ISO ridge, a trapezoid from radius
/// `r0` to 5 with a flat of `P / 8` at its crest, screwed six turns at pitch 1.5 about z,
/// united with its core, a cylinder of radius `rc` over `0 <= z <= 12`. The union, its mass
/// and its tight box took milliseconds, seconds and over 7 minutes (PF1689); each is now
/// bounded, with the closed forms: the ridge outside the core by Pappus (a screw of a
/// meridian section sweeps `2 pi turns int r dA`, the section clipped at `rc`), the core
/// `pi rc^2 12`, the box `|x|, |y| <= 5` (the crest) by `0 <= z <= 12` (the core).
#[test]
fn an_m10_thread_ridge_on_its_core_unites_measures_and_boxes_in_bounded_work() {
    let doc = Document::default();
    let (pitch, turns, r0, z0, rc) = (
        1.5,
        6.0,
        4.038_101_183_952_088_f64,
        0.850_897_459_621_555_9_f64,
        4.188_101_183_952_088_f64,
    );
    let (crest_lo, crest_hi) = (1.406_25, 1.593_75);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [
        p(r0, z0),
        p(5.0, crest_lo),
        p(5.0, crest_hi),
        p(r0, 3.0 - z0),
    ];
    let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::new(0.0, 0.0, 1.0),
    };
    let motion = Screw {
        pitch,
        turns,
        law: vec![],
    };
    let ridge = screw(&region, &xz, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let core = cylinder(
        &up,
        Length::from_mm(rc),
        Length::from_mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let union = run(&core, &ridge, BooleanOp::Union);
    // The section outside the core: the flanks cut at `rc`, symmetric about z = 1.5.
    let za = z0 + (rc - r0) / (5.0 - r0) * (crest_lo - z0);
    let clipped = [(rc, za), (5.0, crest_lo), (5.0, crest_hi), (rc, 3.0 - za)];
    let moment: f64 = (0..4)
        .map(|i| {
            let ((x0, y0), (x1, y1)) = (clipped[i], clipped[(i + 1) % 4]);
            (x0 + x1) * (x0 * y1 - x1 * y0) / 6.0
        })
        .sum();
    let want = PI * rc * rc * 12.0 + 2.0 * PI * turns * moment.abs();
    let spec = scx_mass::MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let mut budget = Budget::new(MASS_WORK);
    let m = scx_mass::mass(
        &union,
        &spec,
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("mass: {e:?}"));
    assert!(
        (m.volume - want).abs() <= m.error.volume.max(1e-9 * want),
        "{} +- {} vs {want}",
        m.volume,
        m.error.volume
    );
    assert_boxed_in_bounded_work("union", &union, [-5.0, -5.0, 0.0, 5.0, 5.0, 12.0]);
}

/// The work the M10 union's mass may take at 1e-9: about 2.4 times the 437,333 it took on
/// 12-10 (SolidCraft's call allows `1 << 32`).
const MASS_WORK: u64 = 1 << 20;
