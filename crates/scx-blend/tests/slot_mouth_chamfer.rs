// Written for solidcorex. Apache-2.0.
//! The whole mouth of a slot cut into a post, chamfered (row PF8166, the case lab's
//! `post_cross_cut_seam` with `tool` = slot): a post of radius 10 and height 20 on z, less a
//! slot 6 wide from the post's axis out along +x, its floor at 14. The mouth is one chain of
//! six edges: the floor's arc, the two uprights on the post's wall, the two top edges and the
//! back's top edge.
//!
//! At the wall's top an upright's chamfer and a top edge's, both planes, share the slot's side
//! wall, and their rails beside the unpicked rim leave apart: the upright's foot stands `d`
//! from the edge across the round wall, the top's `d` across the flat top, which reaches
//! further round the rim. The top's chamfer runs on past the upright's and the post's wall cuts
//! it in an ellipse. At the slot's back the two top chamfers meet in a mitre.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const R: f64 = 10.0;
const TOP: f64 = 20.0;
const FLOOR: f64 = 14.0;
/// Half the slot's width.
const HALF: f64 = 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The slotted post, its seam `seam` degrees about z.
fn slotted(seam: f64, proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let s = seam.to_radians();
        let x = Vec3::new(fmath::cos(s), fmath::sin(s), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let post = made::cylinder(&frame, mm(R), mm(TOP), cx.doc).unwrap().body;
        let corner = Frame::new(Point3::new(0.0, -HALF, FLOOR), Vec3::Z, Vec3::X).unwrap();
        let slot = made::block(&corner, [mm(40.0), mm(2.0 * HALF), mm(20.0)], cx.doc)
            .unwrap()
            .body;
        boolean(&post, &slot, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// Which part of the mouth an edge is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Floor,
    Upright,
    Side,
    Back,
}

/// The mouth's edges of `parts`: those of the slot's walls and floor on the post's wall or top.
fn mouth(body: &Brep, parts: &[Part]) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
            let wall = near(fmath::hypot(p.x, p.y), R);
            let part = if wall && near(p.z, FLOOR) {
                Part::Floor
            } else if wall && near(p.y.abs(), HALF) && p.x > 0.0 && p.z > FLOOR {
                Part::Upright
            } else if near(p.z, TOP) && near(p.y.abs(), HALF) {
                Part::Side
            } else if near(p.z, TOP) && near(p.x, 0.0) && p.y.abs() < HALF {
                Part::Back
            } else {
                return false;
            };
            parts.contains(&part)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

const ALL: [Part; 4] = [Part::Floor, Part::Upright, Part::Side, Part::Back];

fn chamfer(body: &Brep, parts: &[Part], d: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: mouth(body, parts),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with(proofs, |cx| blend(body, &[ask], cx))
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

/// `f` integrated over `[a, b]`: Gauss-Legendre at 8 points on each of `n` equal pieces.
fn integral(a: f64, b: f64, n: u32, f: &dyn Fn(f64) -> f64) -> f64 {
    const AT: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    if b <= a {
        return 0.0;
    }
    let h = 0.5 * (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let m = a + h * f64::from(2 * i + 1);
            AT.iter()
                .map(|(x, w)| w * h * (f(m - x * h) + f(m + x * h)))
                .sum::<f64>()
        })
        .sum()
}

/// The post's half width in x at `y`.
fn half(y: f64) -> f64 {
    (R * R - y * y).max(0.0).sqrt()
}

/// Half the post's section beyond `y`: `int_y^R sqrt(R^2 - t^2) dt`.
fn cap(y: f64) -> f64 {
    0.5 * (R * R * (FRAC_PI_2 - fmath::asin(y / R)) - y * half(y))
}

/// The volume of the slotted post, its whole mouth chamfered `d`: each foot `d` along its
/// face's own section (round the post's wall an arc, ruling D59) and every pair of chamfers
/// mitred. Integrated over the height from the solid's own sections, by the half `y > 0`.
///
/// - The slot takes `2 * 6 * int_0^3 sqrt(100 - y^2)`.
/// - At `t` above the top chamfers' low edge the walls stand `t` further out: behind the back,
///   `t (3 + t)` with the mitre's corner square, and beside the slot out to the post's wall.
/// - The upright's chamfer takes what lies outside the line from `(x0 - d, 3)` to its foot on
///   the wall at the angle `a0 + d / 10`, where the top's chamfer has not taken it.
/// - The floor's takes what lies outside its cone, `rho > 10 - d + s` at `s` above the cone's
///   foot on the wall, and beside the slot only what the upright's plane, run on down, leaves.
fn truth(d: f64) -> f64 {
    let x0 = half(HALF);
    let a = fmath::atan2(HALF, x0) + d / R;
    let foot = [R * fmath::cos(a), R * fmath::sin(a)];
    // the upright's plane at y
    let plane = |y: f64| x0 - d + (y - HALF) * (foot[0] - x0 + d) / (foot[1] - HALF);
    let upright = |from: f64| integral(from, foot[1], 16, &|y| half(y) - plane(y));
    let top = integral(0.0, d, 8, &|t| t * (HALF + t) + cap(HALF) - cap(HALF + t));
    // the wall's chamfer below the top's, and beside it where the top's has not reached
    let reached = foot[1] - HALF;
    let wall = (TOP - d - FLOOR) * upright(HALF)
        + integral(0.0, reached.min(d), 8, &|t| upright(HALF + t));
    let floor = integral(0.0, d, 32, &|s| {
        let c = R - s;
        let cone = |y: f64| (c * c - y * y).max(0.0).sqrt();
        let inside = integral(0.0, HALF, 4, &|y| half(y) - cone(y));
        // past the slot's wall, the outer of the cone and the plane, which cross once at most
        let outer = |y: f64| half(y) - cone(y).max(plane(y));
        let (mut lo, mut hi) = (HALF, foot[1]);
        let first = cone(lo) > plane(lo);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if (cone(mid) > plane(mid)) == first {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        inside + integral(HALF, lo, 8, &outer) + integral(lo, foot[1], 8, &outer)
    });
    let slot = 2.0 * (TOP - FLOOR) * (cap(0.0) - cap(HALF));
    PI * R * R * TOP - slot - 2.0 * (top + wall + floor)
}

fn full_clean(b: &Brep, proofs: Proofs, tag: &str) {
    let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
        "{tag} {proofs:?}: {found:?}"
    );
}

/// The whole mouth chamfered `d` on `body`: 13 faces, Full clean, the derived volume.
fn judge(body: &Brep, d: f64, proofs: Proofs, tag: &str) {
    judge_owing(body, d, proofs, tag, &[]);
}

/// [`judge`], where the build may owe `also` too.
fn judge_owing(body: &Brep, d: f64, proofs: Proofs, tag: &str, also: &[Owed]) {
    let tag = format!("{tag} {proofs:?} {d}");
    let done = chamfer(body, &ALL, d, proofs).unwrap_or_else(|e| panic!("{tag}: {e}"));
    let b = &done.done.body;
    assert_eq!(b.faces().count(), 13, "{tag}");
    // the corners are closed forms; a wide chamfer's rail may owe that it stays clear of another
    // chamfer's band (`RailBand`, the pin's fifteen samples, whatever the corners are)
    let sampled: Vec<_> = sampled_warnings(b)
        .into_iter()
        .filter(|w| {
            !matches!(w.kind, WarningKind::Sampled { owed }
                if owed == Owed::RailBand || also.contains(&owed))
        })
        .collect();
    assert!(sampled.is_empty(), "{tag}: {sampled:?}");
    let (v, want) = (vol(b), truth(d));
    assert!((v - want).abs() <= 1e-6, "{tag}: {v} against {want}");
    full_clean(b, proofs, &tag);
}

/// The user's sizes and the ends of what fits beside the 6 deep walls, the post's seam clear of
/// the mouth and on the floor's arc.
#[test]
fn the_whole_mouth_chamfers_at_every_size() {
    for proofs in PROOFS {
        for seam in [45.0, 0.0] {
            let body = slotted(seam, proofs);
            for d in [1.0, 2.2, 3.0, 5.0] {
                judge(&body, d, proofs, &format!("seam {seam}"));
            }
        }
    }
}

/// On the walls' NURBS forms, which the blend reads as the plane and the cylinder they are. With
/// that turned off (the case lab's twin) the uprights' feet stand too far back, row PF6008.
#[test]
fn the_mouth_chamfers_the_same_on_nurbs_faces() {
    for proofs in PROOFS {
        for seam in [45.0, 0.0] {
            let body = slotted(seam, proofs);
            let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
            // the check that no band cuts the part, before the build, finds no section at some
            // stations of a chamfer held along a net (row PF1992): a debt, not the chamfer's shape
            let also = [Owed::BandCutSections, Owed::PinRetry];
            judge_owing(&twin, 2.2, proofs, &format!("twin, seam {seam}"), &also);
        }
    }
}

/// The corner alone: one upright and the top edge beside it, on both sides of the slot. The top's
/// chamfer ends on the post's wall in an ellipse's arc.
#[test]
fn an_upright_and_the_top_beside_it_meet_across_the_rim() {
    for proofs in PROOFS {
        let body = slotted(45.0, proofs);
        let done = chamfer(&body, &[Part::Upright, Part::Side], 2.2, proofs).unwrap();
        let b = &done.done.body;
        full_clean(b, proofs, "corner");
        assert_eq!(b.faces().count(), 11, "{proofs:?}");
        let ellipses = b
            .edges()
            .filter(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, .. }
                    if matches!(curve, scx_curve::Curve::Ellipse(_)))
            })
            .count();
        assert_eq!(ellipses, 2, "{proofs:?}: one arc on each side");
    }
}

/// A half disc's plate (radius 10, `y > 0`, 10 high), its top's straight edge chamfered `front`
/// and its arc `arc`: a plane and a cone on one plane support, their rails beside the sharp
/// uprights apart, the deeper cut by the other's wall, the plate's front or its round.
///
/// At `u` below the top the front stands `front - u` in and the arc `arc - u`, so the volume is
/// the circle's segments summed over the height.
#[test]
fn a_front_and_an_arc_of_unequal_chamfers_cut_the_deeper_by_the_others_wall() {
    let segment = |c: f64, w: f64| c * c * fmath::acos(w / c) - w * (c * c - w * w).sqrt();
    for proofs in PROOFS {
        for (front, arc) in [(1.0, 2.0), (2.0, 1.0)] {
            let tag = format!("front {front} arc {arc}");
            let done = with(proofs, |cx| {
                let post = made::cylinder(&Frame::WORLD, mm(R), mm(R), cx.doc)
                    .unwrap()
                    .body;
                let at = Frame::new(Point3::new(-20.0, -20.0, -5.0), Vec3::Z, Vec3::X).unwrap();
                let off = made::block(&at, [mm(40.0), mm(20.0), mm(30.0)], cx.doc)
                    .unwrap()
                    .body;
                let half = boolean(&post, &off, BooleanOp::Subtract, cx).unwrap().body;
                let top = |round: bool| -> Vec<EdgeId> {
                    half.edges()
                        .filter(|e| {
                            let EdgeShape::Curve { curve, interval } = e.shape() else {
                                return false;
                            };
                            let p = curve.point(interval.mid());
                            (p.z - R).abs() < 1e-9 && (p.y > 1e-3) == round
                        })
                        .map(scx_brep::Edge::id)
                        .collect()
                };
                let ask = |edges, d| BlendAsk {
                    edges,
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                blend(&half, &[ask(top(false), front), ask(top(true), arc)], cx)
            })
            .unwrap_or_else(|e| panic!("{tag} {proofs:?}: {e}"));
            let b = &done.done.body;
            assert!(sampled_warnings(b).is_empty(), "{tag} {proofs:?}");
            let (lo, hi) = (front.min(arc), front.max(arc));
            let section = |u: f64| segment(R - (arc - u).max(0.0), (front - u).max(0.0));
            let want = integral(0.0, lo, 16, &section)
                + integral(lo, hi, 16, &section)
                + (R - hi) * segment(R, 0.0);
            let v = vol(b);
            assert!(
                (v - want).abs() <= 1e-6,
                "{tag} {proofs:?}: {v} against {want}"
            );
            full_clean(b, proofs, &tag);
        }
    }
}
