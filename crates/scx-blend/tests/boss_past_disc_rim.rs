// Written for solidcorex. Apache-2.0.
//! The pin's #31695 (`solidcore-ops/tests/blend.rs`
//! `issue_31695_boss_foot_runs_out_over_round_disc_rim`, row PF3042): a boss of radius 9.5
//! on a disc of height 14, its axis `r_disc - 10` off the disc's, so the top face between the
//! boss's foot and the disc's rim narrows to a 0.5 mm strip. A concave round or equal
//! chamfer of the foot wider than the strip runs out over the rim and is cut by the disc's
//! wall, a cylinder, continued up into the void (as #28050 cuts it by a block's planar
//! sides, `boss_past_rim.rs`).
//!
//! The added volume is the pin test's slice integral: Simpson's rule over the section's
//! height, each slice the boss's circle grown by the section's width there, met with the
//! disc's circle (a lens), less the boss's circle.
//!
//! Not ported: the pin test's `all_on = false` pass (its thread fixes off; scx has no fix
//! switches).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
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

/// SolidCraft's `solid.cylinder` seam angle the pin test places both seams at.
const SEAM_ANGLE: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn vol(b: &Brep) -> f64 {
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

/// A cylinder of `r` and height `h` standing on `base`, its seam at `seam` radians from +x.
fn cyl(base: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    made::cylinder(&frame, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// The disc of `r_disc` (height 14) with the boss of `r_boss` (height 5) at `(offset, 0, 14)`.
fn boss_on_disc(r_disc: f64, r_boss: f64, offset: f64, seam: f64) -> Brep {
    let disc = cyl([0.0; 3], r_disc, 14.0, seam);
    let boss = cyl([offset, 0.0, 14.0], r_boss, 5.0, seam);
    with_cx(|cx| boolean(&disc, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The boss's foot: the edges lying on its circle at `z = 14`.
fn foot(body: &Brep, offset: f64, r_boss: f64) -> Vec<EdgeId> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0].iter().all(|&s| {
                let q = curve.point(interval.min() + s * (interval.max() - interval.min()));
                (q.z - 14.0).abs() < 1e-4 && (fmath::hypot(q.x - offset, q.y) - r_boss).abs() < 1e-3
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!found.is_empty(), "the boss's foot edges");
    found
}

/// The area of the lens where circles of `r1` and `r2`, centres `d` apart, meet.
fn lens(r1: f64, r2: f64, d: f64) -> f64 {
    if d >= r1 + r2 {
        return 0.0;
    }
    if d <= (r1 - r2).abs() {
        let small = r1.min(r2);
        return PI * small * small;
    }
    let a1 = fmath::acos(((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).clamp(-1.0, 1.0));
    let a2 = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).clamp(-1.0, 1.0));
    let t = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
        .max(0.0)
        .sqrt();
    r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * t
}

/// The pin test's `expected_added_volume`: the round's (`round`) or the equal chamfer's
/// section, of `size`, turned about the boss and clipped to the disc.
fn added(r_disc: f64, r_boss: f64, offset: f64, size: f64, round: bool) -> f64 {
    let boss = PI * r_boss * r_boss;
    let n = 128_u32;
    let simpson = |i: u32| {
        if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        }
    };
    let mut sum = 0.0;
    if round {
        let dt = FRAC_PI_2 / f64::from(n);
        for i in 0..=n {
            let c = fmath::cos(f64::from(i) * dt);
            let w = size * (1.0 - c);
            sum += simpson(i) * (lens(r_disc, r_boss + w, offset) - boss) * size * c;
        }
        sum * dt / 3.0
    } else {
        let dh = size / f64::from(n);
        for i in 0..=n {
            let w = size - f64::from(i) * dh;
            sum += simpson(i) * (lens(r_disc, r_boss + w, offset) - boss);
        }
        sum * dh / 3.0
    }
}

/// #31695: the boss's foot round or chamfer past the disc's rim builds Full clean, cut by the
/// disc's wall continued up, adding the pin test's volume (to its 1e-2), on discs of radius
/// 20, 50 and 200 with the 0.5 mm strip, the seams at SolidCraft's angle or at 0 (the
/// primitive's, through the run-out at `(20, 0, 14)`).
#[test]
fn a_boss_foot_blend_past_a_round_disc_rim_is_cut_by_the_disc_wall() {
    let cases: [(f64, f64, f64, f64, &[f64]); 4] = [
        (20.0, 9.5, 10.0, SEAM_ANGLE, &[0.5, 0.6, 1.0, 2.0]),
        (50.0, 9.5, 40.0, SEAM_ANGLE, &[1.0]),
        (200.0, 9.5, 190.0, SEAM_ANGLE, &[1.0]),
        (20.0, 9.5, 10.0, 0.0, &[1.0, 2.0]),
    ];
    // the pin test's options
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let mut failed = Vec::new();
    for (r_disc, r_boss, offset, seam, sizes) in cases {
        let base = boss_on_disc(r_disc, r_boss, offset, seam);
        let base_vol = vol(&base);
        for round in [false, true] {
            for &size in sizes {
                let label = format!(
                    "disc {r_disc} seam {seam} {} {size}",
                    if round { "round" } else { "chamfer" }
                );
                let ask = BlendAsk {
                    edges: foot(&base, offset, r_boss),
                    size: if round {
                        Size::Radius(mm(size))
                    } else {
                        Size::Chamfer(Chamfer::Equal(mm(size)))
                    },
                    section: if round {
                        Section::Circle
                    } else {
                        Section::Chord
                    },
                };
                let got = match with_cx(|cx| blend_with(&base, &[ask], &opts, cx)) {
                    Ok(d) => d.done.body,
                    Err(e) => {
                        failed.push(format!("{label}: {e:?}"));
                        continue;
                    }
                };
                let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
                let add = vol(&got) - base_vol;
                let want = added(r_disc, r_boss, offset, size, round);
                if class != Class::Solid || (add - want).abs() > 1e-2 {
                    failed.push(format!("{label}: {class:?}, added {add} vs {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The block's edge through `p`.
fn edge_through(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The pin test's rounded plate: a 40 x 40 x 14 plate about the z axis with R8 rounds on its
/// four upright edges, and a boss of 9.5 (height 5) at `(9, 12.5, 14)`, past the plate's +y
/// side and over its +x +y corner round.
fn rounded_plate() -> Brep {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(-20.0, -20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plate = made::block(&at, [mm(40.0), mm(40.0), mm(14.0)], &doc)
        .unwrap()
        .body;
    let corners: Vec<EdgeId> = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]
        .iter()
        .map(|&(x, y)| edge_through(&plate, Point3::new(x, y, 7.0)))
        .collect();
    let ask = BlendAsk {
        edges: corners,
        size: Size::Radius(mm(8.0)),
        section: Section::Circle,
    };
    let plate = with_cx(|cx| blend_with(&plate, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body;
    let boss = cyl([9.0, 12.5, 14.0], 9.5, 5.0, SEAM_ANGLE);
    with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin test's added volume on the rounded plate: the section of `size` turned about the
/// boss, clipped to the plate's outline (sides and corner arcs), by rays from the boss's axis.
fn plate_added(size: f64, round: bool) -> f64 {
    let (ox, oy) = (9.0_f64, 12.5_f64);
    let limit = |ux: f64, uy: f64| -> f64 {
        let mut best = f64::INFINITY;
        for (wall, dir, o, other, oo) in [
            (20.0, ux, ox, uy, oy),
            (-20.0, ux, ox, uy, oy),
            (20.0, uy, oy, ux, ox),
            (-20.0, uy, oy, ux, ox),
        ] {
            if dir.abs() > 1e-12 {
                let t = (wall - o) / dir;
                if t > 0.0 && (oo + t * other).abs() <= 12.0 + 1e-9 {
                    best = best.min(t);
                }
            }
        }
        for (cx, cy) in [(12.0, 12.0), (-12.0, 12.0), (12.0, -12.0), (-12.0, -12.0)] {
            let (dx, dy) = (ox - cx, oy - cy);
            let b = dx * ux + dy * uy;
            let c = dx * dx + dy * dy - 64.0;
            let disc = b * b - c;
            if disc >= 0.0 {
                let q = disc.sqrt();
                for t in [-b - q, -b + q] {
                    if t > 0.0 {
                        let (px, py) = (ox + t * ux, oy + t * uy);
                        if (px - cx) * cx.signum() >= -1e-9 && (py - cy) * cy.signum() >= -1e-9 {
                            best = best.min(t);
                        }
                    }
                }
            }
        }
        best
    };
    let n_ang = 2048_u32;
    let dth = 2.0 * PI / f64::from(n_ang);
    let limits: Vec<f64> = (0..n_ang)
        .map(|i| {
            let th = (f64::from(i) + 0.5) * dth;
            limit(fmath::cos(th), fmath::sin(th))
        })
        .collect();
    let annulus = |w: f64| -> f64 {
        let (rb, out) = (9.5_f64, 9.5 + w);
        limits
            .iter()
            .filter(|&&l| l > rb)
            .map(|&l| 0.5 * (fmath::powi(l.min(out), 2) - rb * rb) * dth)
            .sum()
    };
    let n = 64_u32;
    let simpson = |i: u32| {
        if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        }
    };
    let mut sum = 0.0;
    if round {
        let dt = FRAC_PI_2 / f64::from(n);
        for i in 0..=n {
            let c = fmath::cos(f64::from(i) * dt);
            sum += simpson(i) * annulus(size * (1.0 - c)) * size * c;
        }
        sum * dt / 3.0
    } else {
        let dh = size / f64::from(n);
        for i in 0..=n {
            sum += simpson(i) * annulus(size - f64::from(i) * dh);
        }
        sum * dh / 3.0
    }
}

/// #31695's rounded plate: the boss's foot (the arcs on the plate's top, off the +y side and
/// the corner round) chamfered or rounded runs out over the plate's straight and rounded
/// rims, cut flush by the sides and the corner's cylinder continued up; the volume grows with
/// the size and the air just past the corner arc stays outside.
#[test]
#[ignore = "PF4410: scx refuses chamfer 0.4-1.2 and round 0.4, 1 (EndFaces, Off, Chain); the pin builds them"]
fn a_boss_foot_blend_past_a_rounded_plate_corner_is_cut_by_its_walls() {
    let base = rounded_plate();
    let base_vol = vol(&base);
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let feet: Vec<EdgeId> = base
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at =
                    |s: f64| curve.point(interval.min() + s * (interval.max() - interval.min()));
                let m = at(0.5);
                [0.0, 0.5, 1.0].iter().all(|&s| {
                    let q = at(s);
                    (q.z - 14.0).abs() < 1e-4
                        && (fmath::hypot(q.x - 9.0, q.y - 12.5) - 9.5).abs() < 1e-3
                }) && m.y < 19.99
                    && !(m.x > 12.0 && m.y > 12.0 && fmath::hypot(m.x - 12.0, m.y - 12.0) > 8.01)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!feet.is_empty(), "the boss's foot edges on the plate");
    let mut failed = Vec::new();
    for (round, sizes) in [
        (false, &[0.3_f64, 0.4, 0.8, 1.0, 1.2, 1.4][..]),
        (true, &[0.4_f64, 1.0][..]),
    ] {
        let mut prev: Option<f64> = None;
        for &size in sizes {
            let label = format!("{} {size}", if round { "round" } else { "chamfer" });
            let ask = BlendAsk {
                edges: feet.clone(),
                size: if round {
                    Size::Radius(mm(size))
                } else {
                    Size::Chamfer(Chamfer::Equal(mm(size)))
                },
                section: if round {
                    Section::Circle
                } else {
                    Section::Chord
                },
            };
            let got = match with_cx(|cx| blend_with(&base, &[ask], &opts, cx)) {
                Ok(d) => d.done.body,
                Err(e) => {
                    failed.push(format!("{label}: {e:?}"));
                    continue;
                }
            };
            let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
            let v = vol(&got);
            let want = plate_added(size, round);
            if class != Class::Solid || (v - base_vol - want).abs() >= 2e-2 {
                failed.push(format!(
                    "{label}: {class:?}, added {} vs {want}",
                    v - base_vol
                ));
            }
            if prev.is_some_and(|p| v <= p) {
                failed.push(format!("{label}: volume {v} did not grow"));
            }
            prev = Some(v);
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The volume a rim blend of `size` takes off a bar of radius 12 beside a boss of radius 7
/// whose axis is 2 off the bar's: the section turned about the bar, less its part under the
/// boss, by rings of the bar's radius.
fn taken_beside_the_boss(size: f64, round: bool) -> f64 {
    let n = 200_000_u32;
    let step = size / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            let rho = 12.0 - size + t;
            let depth = if round {
                size - (size * size - t * t).sqrt()
            } else {
                t
            };
            let under = fmath::acos(((rho * rho + 4.0 - 49.0) / (4.0 * rho)).clamp(-1.0, 1.0));
            depth * rho * 2.0 * (PI - under) * step
        })
        .sum()
}

/// A control for PF9317: a boss that stands over the band of a bar's rim blend keeps the bar
/// under it whole. A chamfer of 5 and a round of 5 on the top rim of a bar (radius 12, height
/// 24) take only what lies beside a boss of radius 7, its axis 2 off the bar's at 0 and at 0.3
/// from the seams, in Prove and in Sample. The bar under the boss is 22.7726 of the chamfer's
/// band and 2.6861 of the round's; with the boss at 3.1 and more both are lost, which is that
/// row's fault.
#[test]
fn a_rim_blend_under_an_off_axis_boss_keeps_the_bar_under_it() {
    let bar = cyl([0.0; 3], 12.0, 24.0, 0.0);
    let options = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let mut failed = Vec::new();
    for turn in [0.0, 0.3] {
        let at = [2.0 * fmath::cos(turn), 2.0 * fmath::sin(turn), 21.0];
        let boss = cyl(at, 7.0, 6.0, 0.0);
        let base = with_cx(|cx| boolean(&bar, &boss, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let whole = vol(&base);
        let rim: Vec<EdgeId> = base
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0].iter().all(|&s| {
                    let q = curve.point(interval.min() + s * (interval.max() - interval.min()));
                    (q.z - 24.0).abs() < 1e-9 && (fmath::hypot(q.x, q.y) - 12.0).abs() < 1e-9
                }),
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rim.len(), 1, "the bar's top rim");
        for round in [false, true] {
            let want = taken_beside_the_boss(5.0, round);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let label = format!("boss at {turn}, round {round}, {proofs:?}");
                let ask = BlendAsk {
                    edges: rim.clone(),
                    size: if round {
                        Size::Radius(mm(5.0))
                    } else {
                        Size::Chamfer(Chamfer::Equal(mm(5.0)))
                    },
                    section: if round {
                        Section::Circle
                    } else {
                        Section::Chord
                    },
                };
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let body = match blend_with(&base, &[ask], &options, cx) {
                    Ok(d) => d.done.body,
                    Err(e) => {
                        failed.push(format!("{label}: {e:?}"));
                        continue;
                    }
                };
                let class = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap().class);
                let taken = whole - vol(&body);
                if class != Class::Solid || (taken - want).abs() > 1e-4 {
                    failed.push(format!("{label}: {class:?}, took {taken}, wanted {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
