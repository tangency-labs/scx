// Written for solidcorex. Apache-2.0.
//! Row PF2305 (found for PF1972): a boss of radius 6 and height `h` stands on a 60 x 60 x 10
//! plate's corner, its axis on the corner's vertical edge (30, 30), so a quarter of it stands on
//! the plate. Its foot on the plate is a quarter arc ending on the plate's sides `x = 30` and
//! `y = 30`, planes through the axis. A concave round of radius `r > h` there is wider than the
//! boss is tall: the pin rolls its ball on the plate and the boss's sharp top rim (its edge
//! support, the edge roll of `on_edge`), the centre `(6 + sqrt(r^2 - (r - h)^2), r)` in the
//! meridian, the round the torus the ball's arc from its foot on the plate to the rim sweeps,
//! the wall under it taken whole, the round ended on the plate's sides. The face records what
//! the ball touches: the plate and the rim edge (`MadeBlend::OnEdge`, ruled 12-08).
//!
//! Truth: what is added is the section between the wall, the plate and the ball's arc turned
//! a quarter turn, `pi / 4 \int ((rc - sqrt(r^2 - u^2))^2 - 6^2) du` over the depth `u` below
//! the ball's centre from `r - h` to `r` (Pappus; the closed form below). The pin's answers
//! (3.805276946543 and 16.005807842179 added, 11 faces, check valid) agree with it to 1e-11.
//! The whole boss (the boss's foot a closed circle) is `foot_past_top`'s, where scx departs from
//! the pin's refusal (PF1865).
//!
//! Row PF2339: the boss's axis off the corner, at (28, 28), so its foot ends on the plate's
//! sides, planes 2 from the axis. The pin builds the same roll ended on those planes (11 faces,
//! check valid). Truth: the section turned about the axis, each circle of radius `rho` of it
//! kept where `x <= 30` and `y <= 30`, an angle `3 pi / 2 - 2 acos(2 / rho)`: the volume
//! `\int\int rho (3 pi / 2 - 2 acos(2 / rho)) drho dz`, the inner integral in closed form, the
//! outer along the ball's arc by Simpson's rule.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, MadeBlend, RollWhy, SeamsHeld, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{ExactRound, Section};
use scx_testkit::bodies::made;

const BOSS: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate with the boss of height `h` on its corner, and the boss's foot on the plate.
fn boss_on_the_corner(h: f64) -> (Brep, EdgeId) {
    boss_at(30.0, h)
}

/// The plate with the boss of height `h` about `(at, at)`, and the boss's foot on the plate.
fn boss_at(at: f64, h: f64) -> (Brep, EdgeId) {
    boss_seam_at(at, h, 0.0)
}

/// [`boss_at`] with the boss's seam at `seam` degrees about its axis from `+x`.
fn boss_seam_at(at: f64, h: f64, seam: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let (sin, cos) = fmath::sincosd(seam);
    let f = Frame::new(Point3::new(at, at, 0.0), Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
    let boss = made::cylinder(&f, mm(BOSS), mm(h), &doc).unwrap().body;
    let body = boolean(
        &plate,
        &boss,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the foot: the arc at the plate's top through the quarter's middle
    let a = 225.0_f64.to_radians();
    let q = Point3::new(at + BOSS * fmath::cos(a), at + BOSS * fmath::sin(a), 0.0);
    let foot: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            // the arc on the boss's circle at the plate's top that passes by `q`: its samples
            // lie within half a step of it (the step under 0.5 for any arc of the circle)
            matches!(curve, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
                && (0..=64).all(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                    curve.point(t).z.abs() < 1e-9
                })
                && (0..=64).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                    (curve.point(t) - q).length() < 0.5
                })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(foot.len(), 1, "one foot arc");
    (body, foot[0])
}

/// What the round adds (module docs).
fn added(h: f64, r: f64) -> f64 {
    let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
    let (a, b) = (r - h, r);
    // the integral of sqrt(r^2 - u^2)
    let f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    0.25 * PI
        * ((rc * rc + r * r - BOSS * BOSS) * (b - a)
            - (b * b * b - a * a * a) / 3.0
            - 2.0 * rc * (f(b) - f(a)))
}

#[test]
fn the_pin_s_answers_for_what_the_rim_roll_adds_hold() {
    // the pin's volumes less its part's (12-08, pin ba1011fe0d)
    for (h, r, pin) in [
        (1.0, 1.5, 36116.902612475773 - 36113.097335529237),
        (2.0, 3.0, 36242.200478900646 - 36226.194671058460),
    ] {
        let truth = added(h, r);
        assert!(
            (truth - pin).abs() < 1e-10,
            "h {h} r {r}: {truth} against the pin's {pin}"
        );
    }
}

#[test]
fn a_root_round_past_a_corner_boss_s_height_rolls_on_its_rim() {
    let doc = Document::default();
    for (h, r) in [(1.0, 1.5), (2.0, 3.0)] {
        let (body, foot) = boss_on_the_corner(h);
        let before = vol(&body);
        let ask = BlendAsk {
            edges: vec![foot],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = blend(&body, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
        let out = &got.done.body;
        let report = scx_check::check(out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "h {h} r {r}: {report:?}");
        assert!(report.list.is_empty(), "h {h} r {r}: {report:?}");
        let (truth, diff) = (added(h, r), vol(out) - before);
        assert!(
            (diff - truth).abs() < 1e-9,
            "h {h} r {r}: added {diff}, truth {truth}"
        );
        // the pin's 11 less its wall split at the cylinder's seam
        assert_eq!(out.faces().count(), 10, "h {h} r {r}");
        // the face's definition: the ball on the plate and the boss's top rim
        let [m] = got.made.as_slice() else {
            panic!("h {h} r {r}: {:?}", got.made);
        };
        let MadeBlend::OnEdge(roll) = m.blend() else {
            panic!("h {h} r {r}: {:?}", m.blend());
        };
        assert!(m.blend().rolled().is_none());
        let Curve::Circle(rim) = roll.rim_curve() else {
            panic!("h {h} r {r}: {:?}", roll.rim_curve());
        };
        assert!((rim.radius().mm() - BOSS).abs() < 1e-12);
        assert!((rim.frame().origin().z - h).abs() < 1e-12);
        let Some(ExactRound::Torus(t)) = roll.round() else {
            panic!("h {h} r {r}: {:?}", roll.round());
        };
        let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
        assert!((t.major().mm() - rc).abs() < 1e-9, "{t:?}");
        assert!((t.minor().mm() - r).abs() < 1e-12, "{t:?}");
        assert!(matches!(roll.support().surface(), Surface::Plane(_)));
    }
}

/// What the round adds where the boss's axis is `d` inside each of the plate's sides at its
/// corner (module docs, row PF2339): for `rho > d sqrt 2` the circle keeps
/// `3 pi / 2 - 2 acos(d / rho)` of its turn, whose `rho`-weighted integral is `big(rho)`; the
/// ball's arc `rho = rc - r sin t`, `z = r (1 - cos t)` for `t` up to `acos((r - h) / r)`.
fn added_off_corner(h: f64, r: f64, d: f64) -> f64 {
    let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
    let big = |rho: f64| {
        0.75 * PI * rho * rho - rho * rho * fmath::acos(d / rho) + d * (rho * rho - d * d).sqrt()
    };
    let top = fmath::acos((r - h) / r);
    let g = |t: f64| (big(rc - r * fmath::sin(t)) - big(BOSS)) * r * fmath::sin(t);
    let n = 4000_u32;
    let step = top / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            w * g(step * f64::from(i))
        })
        .sum();
    step / 3.0 * (g(0.0) + g(top) + inner)
}

#[test]
fn the_pin_s_answers_off_the_corner_hold() {
    // the pin's volumes less its part's (12-08, pin ba1011fe0d)
    for (h, r, pin) in [
        (1.0, 1.5, 36118.461251647554 - 36113.097335529237),
        (2.0, 3.0, 36248.425644353934 - 36226.194671058467),
    ] {
        let truth = added_off_corner(h, r, 2.0);
        assert!(
            (truth - pin).abs() < 1e-10,
            "h {h} r {r}: {truth} against the pin's {pin}"
        );
    }
}

#[test]
fn a_root_round_off_the_corner_rolls_on_its_rim_cut_by_the_plate_s_sides() {
    let doc = Document::default();
    for (h, r) in [(1.0, 1.5), (2.0, 3.0)] {
        let (body, foot) = boss_at(28.0, h);
        let before = vol(&body);
        let ask = BlendAsk {
            edges: vec![foot],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = blend(&body, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
        let out = &got.done.body;
        let report = scx_check::check(out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "h {h} r {r}: {report:?}");
        assert!(report.list.is_empty(), "h {h} r {r}: {report:?}");
        let (truth, diff) = (added_off_corner(h, r, 2.0), vol(out) - before);
        assert!(
            (diff - truth).abs() < 1e-9,
            "h {h} r {r}: added {diff}, truth {truth}"
        );
        let [m] = got.made.as_slice() else {
            panic!("h {h} r {r}: {:?}", got.made);
        };
        let MadeBlend::OnEdge(roll) = m.blend() else {
            panic!("h {h} r {r}: {:?}", m.blend());
        };
        let Some(ExactRound::Torus(t)) = roll.round() else {
            panic!("h {h} r {r}: {:?}", roll.round());
        };
        let rc = BOSS + (r * r - (r - h) * (r - h)).sqrt();
        assert!((t.major().mm() - rc).abs() < 1e-9, "{t:?}");
        assert!((t.minor().mm() - r).abs() < 1e-12, "{t:?}");
        // the pin's 11 less its wall split at the cylinder's seam
        assert_eq!(out.faces().count(), 10, "h {h} r {r}");
        // the split of the roll's region tool owes its own retry, cut away with the tool's edges,
        // which the result states at body level (row PF3476). An edge of the result states one at
        // h 1, r 1.5 alone, beside its foot's proof, which hid it before row PF7569
        let warnings = &got.done.report.warnings;
        let owing = |kind: Owed| -> Vec<Entity> {
            let of = (warnings.iter()).filter(|w| w.kind == WarningKind::Sampled { owed: kind });
            of.map(|w| w.entity)
                .filter(|e| matches!(e, Entity::Edge(_) | Entity::Vertex(_)))
                .collect()
        };
        let retried = owing(Owed::ScxRetry);
        if (h, r) == (1.0, 1.5) {
            let [at @ Entity::Edge(_)] = retried[..] else {
                panic!("h {h} r {r}: {warnings:?}");
            };
            assert!(
                owing(Owed::NurbsEdgeFoot).contains(&at),
                "h {h} r {r}: {warnings:?}"
            );
        } else {
            assert!(retried.is_empty(), "h {h} r {r}: {warnings:?}");
        }
    }
}

/// The plate's top rim on its side `x = -30`.
fn plate_rim(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                [a, b]
                    .iter()
                    .all(|q| q.z.abs() <= 1e-9 && (q.x + 30.0).abs() <= 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one plate rim edge on x = -30");
    found[0]
}

/// Row PF1972: the boss's root round asked with the plate's far top rim (on `x = -30`, round
/// of 1) in one call. The root round is off its face, so it goes first alone (the pin's
/// `overflow_first`), the boss's seam left where it is (row `PF7082`); the rim then goes on
/// its body, apart. The pin's whole volumes (12-08, pin ba1011fe0d, the boss's seam at `+x`)
/// for the boss at (28, 28) and at the corner (30, 30); the boss's seam elsewhere off
/// the foot gives the same solid. The two rounds are apart: the plate's round takes
/// `(1 - pi / 4)` of its 60 long besides what the root round adds.
#[test]
fn a_root_round_that_goes_first_beside_a_far_rim_round_is_the_pin_s() {
    let doc = Document::default();
    for (at, h, r, pin) in [
        (28.0, 1.0, 1.5, 36_105.585_141_451_396),
        (28.0, 2.0, 3.0, 36_235.549_534_157_777),
        (30.0, 1.0, 1.5, 36_104.026_502_279_6),
        (30.0, 2.0, 3.0, 36_229.324_368_704_5),
    ] {
        let seams: &[f64] = if at < 30.0 {
            &[0.0, 45.0, 100.0, 300.0]
        } else {
            &[0.0]
        };
        for &seam in seams {
            let (body, foot) = boss_seam_at(at, h, seam);
            let asks = [
                BlendAsk {
                    edges: vec![foot],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![plate_rim(&body)],
                    size: Size::Radius(mm(1.0)),
                    section: Section::Circle,
                },
            ];
            let got = blend(&body, &asks, &mut PlainCx::new().cx(&doc)).unwrap();
            let out = &got.done.body;
            let report = scx_check::check(out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(
                report.list.is_empty(),
                "at {at} h {h} seam {seam}: {report:?}"
            );
            let v = vol(out);
            assert!(
                (v - pin).abs() < 1e-8,
                "at {at} h {h} seam {seam}: {v} vs the pin's {pin}"
            );
            let truth = vol(&body)
                + if at < 30.0 {
                    added_off_corner(h, r, 2.0)
                } else {
                    added(h, r)
                }
                - (1.0 - PI / 4.0) * 60.0;
            assert!(
                (v - truth).abs() < 1e-8,
                "at {at} h {h} seam {seam}: {v} vs {truth}"
            );
        }
    }
}

/// Row PF1972: with the boss's seam on the foot the root round is asked on (the seam at 200
/// degrees, the foot in two edges), only one of the foot's two arcs is asked: scx refuses its
/// end, the next arc of the same foot running on from it. Half as wide again as the boss is
/// high, the round is off the boss's wall, and off it still in the plan across the seam
/// (`SeamsHeld::Off`, row PF6638): that decides it, not the chain's bend. The pin refuses it
/// too (a vertex computation failure at h 1, the corner too large at h 2, pin ba1011fe0d).
#[test]
fn a_root_round_on_part_of_a_foot_split_by_the_seam_is_refused() {
    let doc = Document::default();
    for (h, r) in [(1.0, 1.5), (2.0, 3.0)] {
        let (body, foot) = boss_seam_at(28.0, h, 200.0);
        let asks = [
            BlendAsk {
                edges: vec![foot],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![plate_rim(&body)],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            },
        ];
        let err = blend(&body, &asks, &mut PlainCx::new().cx(&doc)).unwrap_err();
        let InsertError::EndFaces { cause, .. } = &err else {
            panic!("h {h}: {err:?}");
        };
        let InsertError::Unrolled {
            why: RollWhy::AcrossSeams {
                held: SeamsHeld::Off { face },
            },
            ..
        } = **cause
        else {
            panic!("h {h}: {err:?}");
        };
        let wall = body.face(face).unwrap();
        assert!(
            matches!(wall.surface(), Surface::Cylinder(_)),
            "h {h}: {err:?}"
        );
    }
}

/// Row PF5502: the arc's ends on nets, each plate side alone, both, and every face. With
/// promotion the round is the planes'; with it disabled (PF6194) the turn has no end to stand
/// on, and it is refused by name: never the crease trim's round past the rim.
#[test]
fn a_root_round_ending_on_nets_is_the_planes_or_refused() {
    let doc = Document::default();
    let stop = Stop::new();
    for (at, h, r) in [(30.0, 1.0, 1.25), (28.0, 1.0, 1.25)] {
        let (body, foot) = boss_at(at, h);
        let want = if at == 30.0 {
            added(h, r)
        } else {
            added_off_corner(h, r, 2.0)
        };
        let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        // the plate's sides x = 30 and y = 30
        let sides: Vec<_> = ids
            .iter()
            .copied()
            .filter(|&f| {
                let Surface::Plane(p) = body.face(f).unwrap().surface() else {
                    return false;
                };
                let (o, n): (_, Vec3) = (p.frame().origin(), p.frame().z().into());
                n.z.abs() < 1e-9 && (o - Point3::new(30.0, 30.0, 0.0)).dot(n).abs() < 1e-9
            })
            .collect();
        assert_eq!(sides.len(), 2);
        for nets in [vec![sides[0]], vec![sides[1]], sides.clone(), ids] {
            let mixed = scx_bodyq::nurbs_twin_of(&body, &nets).unwrap().body;
            for disabled in [false, true] {
                let settings = Settings::new().with_geometry_promotion_disabled(disabled);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![foot],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let got = blend(&mixed, &[ask], &mut cx);
                let name = format!("at {at}, {} nets, disabled {disabled}", nets.len());
                match got {
                    Ok(got) => {
                        assert!(!disabled, "{name}: built");
                        let more = vol(&got.done.body) - vol(&mixed);
                        assert!((more - want).abs() < 1e-7, "{name}: {more}, want {want}");
                    }
                    Err(e) => assert!(
                        disabled
                            && matches!(
                                e,
                                InsertError::Unrolled {
                                    why: RollWhy::FarEdge { .. },
                                    ..
                                } | InsertError::TooLarge { .. }
                            ),
                        "{name}: {e:?}"
                    ),
                }
            }
        }
    }
}
