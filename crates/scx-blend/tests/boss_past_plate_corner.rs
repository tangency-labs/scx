// Written for solidcorex. Apache-2.0.
//! Row PF9584: a boss on a plate whose sides run on smoothly into its rounded corners, the boss's
//! foot blended so wide that the band runs out over a side and on over the corner's arc. No wall
//! alone says what ends it (the corner's whole cylinder does not hold the boss): the band is kept
//! within the plate's outline, all its walls continued up.
//!
//! The plate is 40 x 24 x 10 about the z axis, its uprights rounded 10, the boss a cylinder of
//! radius 7 on the axis. By symmetry the circle of radius `rho` about it lies inside the outline
//! over four times one angle, in closed form, so the added volume is one integral over `rho`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const BOSS: f64 = 7.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn frame(o: [f64; 3]) -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn edges(body: &Brep, keep: impl Fn(&Curve, Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => keep(curve, curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(Proofs::Prove, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

fn plate() -> Brep {
    let doc = Document::default();
    let size = [40.0, 24.0, 10.0].map(mm);
    let block = made::block(&frame([-20.0, -12.0, 0.0]), size, &doc).unwrap();
    let uprights = edges(&block.body, |_, m| (m.z - 5.0).abs() < 1e-9);
    assert_eq!(uprights.len(), 4);
    let plate = round(&block.body, uprights, 10.0);
    let boss = made::cylinder(&frame([0.0, 0.0, 10.0]), mm(BOSS), mm(20.0), &doc).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&plate, &boss.body, BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// The angle over which the circle of radius `rho` about the axis lies inside the outline: up to
/// the side `y = 12` while it crosses it before the corner's arc, which starts at `x = 10`, then up
/// to that arc, of radius 10 about `(10, 2)`.
fn inside(rho: f64) -> f64 {
    if rho <= 12.0 {
        TAU
    } else if rho * rho <= 244.0 {
        4.0 * fmath::asin(12.0 / rho)
    } else {
        let d = 104.0_f64.sqrt();
        let to_arc = fmath::acos((rho * rho + 4.0) / (2.0 * rho * d));
        4.0 * (fmath::atan2(2.0, 10.0) + to_arc)
    }
}

/// The volume the foot's blend of size `s` adds inside the outline.
fn added(s: f64, circle: bool) -> f64 {
    let far = BOSS + s;
    let height = |rho: f64| {
        let w = far - rho;
        if circle {
            s - (s * s - w * w).max(0.0).sqrt()
        } else {
            w
        }
    };
    let knots = [BOSS, 12.0, 244.0_f64.sqrt(), far];
    let mut sum = 0.0;
    for k in 0..3 {
        let (a, b) = (knots[k].min(far), knots[k + 1].min(far));
        // Simpson over `rho = a + (b - a) sin^2 u`, which takes the roots at the ends smooth
        let n = 400_u32;
        for i in 0..=n {
            let u = FRAC_PI_2 * f64::from(i) / f64::from(n);
            let (c, q) = (fmath::cos(u), fmath::sin(u));
            let rho = a + (b - a) * q * q;
            let weight = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            sum += weight * rho * inside(rho) * height(rho) * (b - a) * 2.0 * q * c * FRAC_PI_2
                / f64::from(3 * n);
        }
    }
    sum
}

/// The band inside the sides (4), over the sides alone (6), over the sides and the corners'
/// arcs (9, 12), a round and a chamfer: Full clean and the outline's volume in both modes.
#[test]
fn a_foot_blend_over_a_plates_rounded_corners_is_kept_within_its_outline() {
    let base = plate();
    let corner = (4.0 - core::f64::consts::PI) * 100.0;
    let before = (40.0 * 24.0 - corner) * 10.0 + core::f64::consts::PI * BOSS * BOSS * 20.0;
    let foot = edges(&base, |c, m| {
        matches!(c, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
            && (m.z - 10.0).abs() < 1e-9
    });
    let mut failed = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for circle in [true, false] {
            for s in [4.0, 6.0, 9.0, 12.0] {
                let ask = BlendAsk {
                    edges: foot.clone(),
                    size: if circle {
                        Size::Radius(mm(s))
                    } else {
                        Size::Chamfer(Chamfer::Equal(mm(s)))
                    },
                    section: if circle {
                        Section::Circle
                    } else {
                        Section::Chord
                    },
                };
                let made = with_cx(proofs, |cx| {
                    blend_with(&base, &[ask], &BlendOptions::default(), cx)
                });
                let body = match made {
                    Ok(b) => b.done.body,
                    Err(e) => {
                        failed.push(format!("{proofs:?} round {circle} {s}: {e}"));
                        continue;
                    }
                };
                let class = with_cx(Proofs::Prove, |cx| {
                    scx_check::check(&body, cx, Scope::Full).unwrap().class
                });
                let (v, want) = (vol(&body), before + added(s, circle));
                if class != Class::Solid || (v - want).abs() > 1e-4 {
                    failed.push(format!(
                        "{proofs:?} round {circle} {s}: {class:?}, {v} for {want}"
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Two bosses on one plate (64 x 24, corners 10), their feet rounded 5 and 7 one after the other,
/// each over the long sides, 1 mm of floor left between the bands: the second band's floor is
/// bounded by the first round's contact, on a torus, which it stays clear of. The two add up.
#[test]
fn a_second_foot_beside_a_rounded_one_adds_its_own_volume() {
    let doc = Document::default();
    let size = [64.0, 24.0, 10.0].map(mm);
    let block = made::block(&frame([-32.0, -12.0, 0.0]), size, &doc).unwrap();
    let uprights = edges(&block.body, |_, m| (m.z - 5.0).abs() < 1e-9);
    let mut base = round(&block.body, uprights, 10.0);
    // the bands end 14 and 15 off the axes, 30 apart
    let bosses = [(-15.0, 9.0, 5.0), (15.0, 8.0, 7.0)];
    for (x, r, _) in bosses {
        let boss = made::cylinder(&frame([x, 0.0, 10.0]), mm(r), mm(20.0), &doc).unwrap();
        base = with_cx(Proofs::Prove, |cx| {
            boolean(&base, &boss.body, BooleanOp::Union, cx)
        })
        .unwrap()
        .body;
    }
    let rounded = |body: &Brep, (x, radius, size): (f64, f64, f64)| {
        let foot = edges(body, |c, m| {
            matches!(c, Curve::Circle(c) if (c.radius().mm() - radius).abs() < 1e-9
                && (c.frame().origin().x - x).abs() < 1e-9)
                && (m.z - 10.0).abs() < 1e-9
        });
        round(body, foot, size)
    };
    let [a, b] = bosses;
    let alone = [a, b].map(|x| vol(&rounded(&base, x)) - vol(&base));
    let both = rounded(&rounded(&base, a), b);
    let class = with_cx(Proofs::Prove, |cx| {
        scx_check::check(&both, cx, Scope::Full).unwrap().class
    });
    assert_eq!(class, Class::Solid);
    let (got, want) = (vol(&both), vol(&base) + alone[0] + alone[1]);
    assert!((got - want).abs() < 1e-6, "{got} for {want}");
    // past 8 the second band would run into the first: refused, and the size named is one that
    // builds
    let (first, (x, radius, _)) = (rounded(&base, a), b);
    let foot = edges(&first, |c, m| {
        matches!(c, Curve::Circle(c) if (c.radius().mm() - radius).abs() < 1e-9
            && (c.frame().origin().x - x).abs() < 1e-9)
            && (m.z - 10.0).abs() < 1e-9
    });
    let ask = BlendAsk {
        edges: foot,
        size: Size::Radius(mm(9.0)),
        section: Section::Circle,
    };
    let refused = with_cx(Proofs::Prove, |cx| {
        blend_with(&first, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap_err();
    let InsertError::TooLarge { fits, .. } = refused else {
        panic!("{refused}");
    };
    println!("named {fits}");
    if fits > 0.0 {
        rounded(&first, (x, radius, fits));
    }
}

/// The plate with an opening through it, `x` from `-18` to `near` and `|y| <= half`, beside the
/// boss.
fn plate_with_opening(near: f64, half: f64) -> Brep {
    let doc = Document::default();
    let size = [near + 18.0, 2.0 * half, 12.0].map(mm);
    let hole = made::block(&frame([-18.0, -half, -1.0]), size, &doc).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&plate(), &hole.body, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// The part of [`added`] over the opening whose near side is `x = -16`: past it the circle of
/// radius `rho` is over the opening along `2 acos(16 / rho)`, the band's end (17) short of the
/// opening's ends (`|y| = 6`, 17.088 off the axis) and of its far side.
fn over_opening(s: f64, circle: bool) -> f64 {
    let far = BOSS + s;
    let n = 400_u32;
    (0..=n)
        .map(|i| {
            let u = FRAC_PI_2 * f64::from(i) / f64::from(n);
            let (c, q) = (fmath::cos(u), fmath::sin(u));
            let rho = 16.0 + (far - 16.0) * q * q;
            let w = far - rho;
            let high = if circle {
                s - (s * s - w * w).max(0.0).sqrt()
            } else {
                w
            };
            let weight = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            weight * rho * 2.0 * fmath::acos(16.0 / rho) * high * (far - 16.0) * 2.0 * q * c
        })
        .sum::<f64>()
        * FRAC_PI_2
        / f64::from(3 * n)
}

/// An opening in the plate beside the boss, its near side reached by the band (`x = -16`, the
/// band's end 17 off the axis) or not (`x = -17.2`), while the band runs out over the plate's sides
/// and corners as well. The near side is no side of the plate's outline: the band ends at it by
/// its own wall, and at the plate's by their outline. An opening narrower than the band is wide
/// there (`|y| <= 4`) has floor beside it that its near side's plane would cut off: refused.
#[test]
fn a_foot_blend_over_a_plates_corners_ends_at_an_opening_too() {
    let over = over_opening(10.0, false);
    assert!((over - 3.063_722).abs() < 1e-6, "{over}");
    let corner = (4.0 - core::f64::consts::PI) * 100.0;
    let whole = (40.0 * 24.0 - corner) * 10.0 + core::f64::consts::PI * BOSS * BOSS * 20.0;
    let mut failed = Vec::new();
    for (near, half) in [(-16.0, 6.0), (-17.2, 6.0), (-16.0, 4.0)] {
        let base = plate_with_opening(near, half);
        let foot = edges(&base, |c, m| {
            matches!(c, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
                && (m.z - 10.0).abs() < 1e-9
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for circle in [false, true] {
                let ask = BlendAsk {
                    edges: foot.clone(),
                    size: if circle {
                        Size::Radius(mm(10.0))
                    } else {
                        Size::Chamfer(Chamfer::Equal(mm(10.0)))
                    },
                    section: if circle {
                        Section::Circle
                    } else {
                        Section::Chord
                    },
                };
                let said = format!("{proofs:?} round {circle}, opening {near} {half}");
                let made = with_cx(proofs, |cx| {
                    blend_with(&base, &[ask], &BlendOptions::default(), cx)
                });
                let body = match made {
                    Ok(_) if half < 6.0 => {
                        failed.push(format!("{said}: built"));
                        continue;
                    }
                    Err(InsertError::TooLarge { .. }) if half < 6.0 => continue,
                    Ok(b) => b.done.body,
                    Err(e) => {
                        failed.push(format!("{said}: {e}"));
                        continue;
                    }
                };
                let class = with_cx(Proofs::Prove, |cx| {
                    scx_check::check(&body, cx, Scope::Full).unwrap().class
                });
                let lost = if near > -17.0 {
                    over_opening(10.0, circle)
                } else {
                    0.0
                };
                let before = whole - (near + 18.0) * 2.0 * half * 10.0;
                let (v, want) = (vol(&body), before + added(10.0, circle) - lost);
                if class != Class::Solid || (v - want).abs() > 1e-4 {
                    failed.push(format!("{said}: {class:?}, {v} for {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
