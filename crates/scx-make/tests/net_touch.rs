// Written for solidcorex. Apache-2.0.
//! A cylinder on rational nets lying on a block's top along one line (row PF6749): the block's top
//! is the plane `y = 0`, the cylinder's axis runs along `z` a radius over it. The nets' control
//! points are rounded, so the wall comes to the top to some 1e-16 of its place, a hair over it or
//! past it, over a stretch the square root of that long: one touch. The union is the two solids'
//! volumes, the difference the block's.
//!
//! Beside it, the same cylinder a small gap over the top or as far into it: 0.5, 2 and 10 zones, and
//! 1e-3. A wall that only passes near a plane is as good a body as one that touches it.
#![allow(clippy::unwrap_used, clippy::float_arithmetic)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, Undecided, Why};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn under<T>(proofs: Proofs, doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The area of the disc of radius `r` past a chord `d` from its rim: `(phi - sin phi) r^2 / 2` over
/// the chord's angle `phi`, by the series where the difference is small.
fn segment(r: f64, d: f64) -> f64 {
    let phi = 4.0 * fmath::asin((0.5 * d / r).sqrt());
    let (mut term, mut sum) = (phi, 0.0);
    for k in 1..12 {
        let k = f64::from(k);
        term *= phi * phi / (2.0 * k * (2.0 * k + 1.0));
        sum += term;
        term = -term;
    }
    0.5 * r * r * sum
}

/// The block, and the cylinder on nets of radius `r`, its axis at `x`, its seam along `seam` and its
/// wall `gap` over the block's top (into it where negative).
fn bodies(r: f64, x: f64, seam: Vec3, gap: f64, doc: Document) -> (Brep, Brep) {
    let at = Frame::new(Point3::new(x - r - 5.0, -10.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let size = [2.0 * r + 10.0, 10.0, 20.0];
    let a = block(&at, size.map(Length::from_mm), &doc).unwrap().body;
    let at = Frame::new(Point3::new(x, r + gap, 0.0), Vec3::Z, seam).unwrap();
    let b = cylinder(&at, Length::from_mm(r), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    (a, scx_bodyq::nurbs_twin(&b, &[]).unwrap().body)
}

/// Each operation's faults, with the radius `r`, the axis at `x`, the seam along `seam` and the
/// wall `gap` over the block's top (into it where negative).
fn faults(r: f64, x: f64, seam: Vec3, gap: f64) -> Vec<String> {
    let doc = Document::default();
    let (a, b) = bodies(r, x, seam, gap, doc);
    let whole = (2.0 * r + 10.0) * 200.0;
    let round = 10.0 * core::f64::consts::PI * r * r;
    let over = if gap < 0.0 {
        10.0 * segment(r, -gap)
    } else {
        0.0
    };
    // Within the zone a difference may leave the overlap in, and an intersection come out empty,
    // where its record says so: what it is off by is within the bounds the body states. A union
    // is told from a touch's, more by the overlap.
    let zone = doc.resolution().zone().mm();
    let mut wrong = Vec::new();
    for (op, want) in [
        (BooleanOp::Union, whole + round - over),
        (BooleanOp::Subtract, whole - over),
        (BooleanOp::Intersect, over),
    ] {
        // Two bodies that touch or stand apart meet in nothing: no body to read.
        if matches!(op, BooleanOp::Intersect) && gap >= 0.0 {
            continue;
        }
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!(
                "r{r} x{x} gap{gap:e} seam({:.1},{:.1}) {op:?} {proofs:?}",
                seam.x, seam.y
            );
            let done = match under(proofs, doc, |cx| boolean(&a, &b, op, cx)) {
                Ok(done) => done.body,
                Err(e) => {
                    let e: String = format!("{e:?}").chars().take(40).collect();
                    wrong.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let got = volume(&done);
            let stated: f64 = done.removed().iter().map(|r| r.bound).sum();
            let near = match op {
                _ if over == 0.0 => 1e-9 * want,
                BooleanOp::Union => (1e-9 * want).min(0.5 * over),
                // a lump left out with no record of it is off by all of it
                _ if gap.abs() <= zone => 0.25 * over + stated,
                BooleanOp::Intersect => 1e-6 * want,
                BooleanOp::Subtract => (1e-9 * want).min(0.25 * over),
            };
            if (got - want).abs() > near {
                wrong.push(format!("{what}: volume {got}, not {want}"));
            }
            let read = under(Proofs::Prove, doc, |cx| {
                scx_check::check(&done, cx, Scope::Full)
            })
            .unwrap();
            if !read.is_clean() {
                wrong.push(format!("{what}: {read:?}").chars().take(400).collect());
            }
        }
    }
    wrong
}

fn sweep(radii: &[f64], gaps: &[f64]) {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let mut wrong = Vec::new();
    for &r in radii {
        for x in [0.0, 100.0, 1000.0] {
            for seam in [Vec3::X, Vec3::new(h, h, 0.0), Vec3::Y, -Vec3::X, -Vec3::Y] {
                for &gap in gaps {
                    wrong.extend(faults(r, x, seam, gap));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("; ")
    );
}

#[test]
fn a_cylinder_on_nets_touches_a_blocks_top() {
    sweep(&[2.0, 10.0, 20.0, 50.0, 100.0, 200.0], &[0.0]);
}

#[test]
fn a_cylinder_on_nets_passes_within_a_zone_of_a_blocks_top() {
    let zone = Document::default().resolution().zone().mm();
    sweep(&[2.0, 20.0, 200.0], &[0.5 * zone, -0.5 * zone]);
}

#[test]
fn a_cylinder_on_nets_passes_over_a_blocks_top() {
    let zone = Document::default().resolution().zone().mm();
    sweep(&[2.0, 20.0, 200.0], &[2.0 * zone, 10.0 * zone, 1e-3]);
}

#[test]
fn a_cylinder_on_nets_dips_into_a_blocks_top() {
    let zone = Document::default().resolution().zone().mm();
    sweep(&[2.0, 20.0, 200.0], &[-2.0 * zone, -10.0 * zone, -1e-3]);
}

/// The same dip past the zone, 2e-5, under rims recorded 3e-5 wide: the wall and the top are one
/// place there by the record, so the lump between them may be left out, and then its record says by
/// how much: the strip's own depth, not the zone's half of it. Where the lump is all there is, the
/// intersection is refused by name.
#[test]
fn a_dip_under_a_wide_rim_is_stated_at_its_own_depth() {
    let doc = Document::default();
    let wide = Accuracy::new(Length::from_mm(3e-5)).unwrap();
    let dip = 2e-5;
    let h = core::f64::consts::FRAC_1_SQRT_2;
    for r in [2.0, 20.0] {
        for seam in [Vec3::X, Vec3::new(h, h, 0.0), Vec3::Y, -Vec3::Y] {
            let (a, b) = bodies(r, 0.0, seam, -dip, doc);
            let mut d = b.edit();
            for e in b.edges().map(scx_brep::Edge::id) {
                d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
                    acc: wide,
                    basis: Basis::Measured,
                }));
            }
            let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let whole = (2.0 * r + 10.0) * 200.0;
            let over = 10.0 * segment(r, dip);
            let round = 10.0 * core::f64::consts::PI * r * r;
            for (op, want) in [
                (BooleanOp::Union, whole + round - over),
                (BooleanOp::Subtract, whole - over),
                (BooleanOp::Intersect, over),
            ] {
                let done = match under(Proofs::Prove, doc, |cx| boolean(&a, &b, op, cx)) {
                    Ok(done) => done.body,
                    Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
                        ..
                    })) if matches!(op, BooleanOp::Intersect) => {
                        continue;
                    }
                    Err(e) => panic!("r{r} {seam:?} {op:?}: {e:?}"),
                };
                let stated: f64 = done.removed().iter().map(|r| r.bound).sum();
                let off = (volume(&done) - want).abs();
                assert!(
                    off <= 0.25 * over + stated,
                    "r{r} {seam:?} {op:?}: off {off}, the lump {over}, stated {stated}"
                );
                for one in done.removed() {
                    assert!(one.bound >= dip * one.area, "r{r} {seam:?} {op:?}: {one:?}");
                }
            }
        }
    }
}

/// A cylinder on nets whose radius grows by 0.5, 1.5 and 3 zones over its length: its wall is a
/// cone's, off an extrusion by as much, so to both sides of where one is read as an extrusion.
/// Tilted by that taper it lies on the block's top along one ruling; upright its far end dips
/// into the top by the growth and its near end touches. Every union and difference is built, with the
/// volume of what is there, in both modes, and the Full check finds no two of its faces crossing.
///
/// Open: the Full check does not settle all of these bodies. Where the wall lies on the top it cannot
/// tell the order of the faces about the ruling, tangent there, and where it dips in, the trims of
/// the crossing, a parabola's tip some 1e-6 wide, read as sharp and its edges as curved tighter than
/// the resolution. Nothing else may be found.
#[test]
fn a_cylinder_a_few_zones_off_one_lies_on_a_blocks_top_or_dips_into_it() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let mut wrong = Vec::new();
    let sizes = [(2.0, 0.5), (2.0, 1.5), (2.0, 3.0)];
    for (r, zones) in sizes {
        let grown = zones * zone;
        for tilted in [true, false] {
            for seam in [Vec3::new(h, h, 0.0), -Vec3::Y] {
                {
                    let (sin, cos) = if tilted {
                        fmath::sin_cos(fmath::atan2(grown, 10.0))
                    } else {
                        (0.0, 1.0)
                    };
                    let (a, _) = bodies(r, 0.0, seam, 0.0, doc);
                    let axis = Vec3::new(0.0, sin, cos);
                    let at = Point3::new(0.0, r * cos, -r * sin);
                    let at = Frame::new(at, axis, seam).unwrap();
                    let radii = [r, r + grown].map(Length::from_mm);
                    let b = cone(&at, radii, Length::from_mm(10.0), &doc).unwrap().body;
                    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
                    // over the wall's length, by the middle of 1000 slices
                    let over = if tilted {
                        0.0
                    } else {
                        let slice = |i: u32| {
                            let d = grown * (f64::from(i) + 0.5) / 1000.0;
                            0.01 * segment(r + d, d)
                        };
                        (0..1000).map(slice).sum()
                    };
                    let whole = (2.0 * r + 10.0) * 200.0;
                    let big = r + grown;
                    let round = 10.0 / 3.0 * core::f64::consts::PI * (r * r + r * big + big * big);
                    for (op, want) in [
                        (BooleanOp::Union, whole + round - over),
                        (BooleanOp::Subtract, whole - over),
                    ] {
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let what = format!(
                                "r{r} grown {grown:e} tilted {tilted} seam({:.1},{:.1}) {op:?} {proofs:?}",
                                seam.x, seam.y
                            );
                            let done = match under(proofs, doc, |cx| boolean(&a, &b, op, cx)) {
                                Ok(done) => done.body,
                                Err(e) => {
                                    let e: String = format!("{e:?}").chars().take(200).collect();
                                    wrong.push(format!("{what}: {e}"));
                                    continue;
                                }
                            };
                            let stated: f64 = done.removed().iter().map(|r| r.bound).sum();
                            let got = volume(&done);
                            if (got - want).abs() > 1e-9 * want + stated {
                                wrong.push(format!("{what}: volume {got}, not {want}"));
                            }
                            let read = under(Proofs::Prove, doc, |cx| {
                                scx_check::check(&done, cx, Scope::Full)
                            })
                            .unwrap();
                            let known = read.list.iter().all(|f| {
                                matches!(f, Finding::TrimShape { .. } | Finding::CurveShape { .. })
                            }) && read.undecided.iter().all(|u| {
                                matches!(
                                    u,
                                    Undecided::RadialOrder {
                                        why: Why::Tangent,
                                        ..
                                    }
                                )
                            });
                            if !known {
                                wrong.push(format!("{what}: {:?} {:?}", read.list, read.undecided));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
