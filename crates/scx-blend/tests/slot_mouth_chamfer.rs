// Written for solidcorex. Apache-2.0.
//! The whole mouth of a slot cut into a post, chamfered (row PF8166, the case lab's
//! `post_slot_mouth`): a post of radius 10 and height 20 on z, less a
//! slot 6 wide from the post's axis out along +x, its floor at 14. The mouth is one chain of
//! six edges: the floor's arc, the two uprights on the post's wall, the two top edges and the
//! back's top edge.
//!
//! At the wall's top an upright's chamfer and a top edge's, both planes, share the slot's side
//! wall, and their rails beside the unpicked rim leave apart: the upright's foot stands `d`
//! from the edge across the round wall, the top's `d` across the flat top, which reaches
//! further round the rim. The top's chamfer runs on past the upright's and the post's wall cuts
//! it in an ellipse. At the slot's back the two top chamfers meet in a mitre.
//!
//! Rounds of the same mouth up to the largest ball, and chamfers wider than the slot is deep (rows
//! PF12246 and PF12247), on this slot, others and between planes.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, WarningKind, sampled_warnings,
};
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
    slot_of(seam, HALF, FLOOR, [Maker::Kit; 2], proofs)
}

/// Who makes the post and the slot's block. The two makers' solids are the same, their vertices,
/// edges and faces numbered in another order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Maker {
    /// The test kit.
    Kit,
    /// `scx-make`, as the case lab.
    Make,
}

/// The post and the slot's block by each pair of makers.
const MAKERS: [[Maker; 2]; 4] = [
    [Maker::Kit, Maker::Kit],
    [Maker::Kit, Maker::Make],
    [Maker::Make, Maker::Kit],
    [Maker::Make, Maker::Make],
];

/// The post less a slot `2 half` wide with its floor at `floor`.
fn slot_of(seam: f64, half: f64, floor: f64, [post, slot]: [Maker; 2], proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let s = seam.to_radians();
        let x = Vec3::new(fmath::cos(s), fmath::sin(s), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let post = match post {
            Maker::Kit => made::cylinder(&frame, mm(R), mm(TOP), cx.doc).unwrap().body,
            Maker::Make => scx_make::cylinder(&frame, mm(R), mm(TOP), cx).unwrap().body,
        };
        let corner = Frame::new(Point3::new(0.0, -half, floor), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(40.0), mm(2.0 * half), mm(20.0)];
        let slot = match slot {
            Maker::Kit => made::block(&corner, size, cx.doc).unwrap().body,
            Maker::Make => scx_make::block(&corner, size, cx).unwrap().body,
        };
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
    mouth_of(body, HALF, FLOOR, parts)
}

/// [`mouth`] of a slot `2 half` wide with its floor at `floor`.
fn mouth_of(body: &Brep, half: f64, floor: f64, parts: &[Part]) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
            let wall = near(fmath::hypot(p.x, p.y), R);
            let part = if wall && near(p.z, floor) {
                Part::Floor
            } else if wall && near(p.y.abs(), half) && p.x > 0.0 && p.z > floor {
                Part::Upright
            } else if near(p.z, TOP) && near(p.y.abs(), half) {
                Part::Side
            } else if near(p.z, TOP) && near(p.x, 0.0) && p.y.abs() < half {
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
        // the seam 0.08 beside the floor's corner: only the arc's longer piece rolls over, and the
        // two are blended as two links (row PF11507)
        judge(&slotted(17.0, proofs), 3.0, proofs, "seam 17");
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

/// The mouth on the walls' nets, kept as nets (the case lab's twin), `size` over all of it.
fn on_nets(seam: f64, size: Size, proofs: Proofs) -> Blended {
    let body = slotted(seam, proofs);
    nets_blended(&body, |b| mouth(b, &ALL), seam, size, proofs)
}

/// `size` over the edges `pick` names on the nets of `body`, its post's seam at `seam`.
fn nets_blended(
    body: &Brep,
    pick: impl Fn(&Brep) -> Vec<EdgeId>,
    seam: f64,
    size: Size,
    proofs: Proofs,
) -> Blended {
    let tag = format!("seam {seam} {size:?} {proofs:?}");
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let ask = BlendAsk {
        edges: pick(&twin),
        size,
        section,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    settings.disable_geometry_promotion = true;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(&twin, &[ask], &mut cx).unwrap_or_else(|e| panic!("{tag}: {e}"));
    full_clean(&done.done.body, proofs, &tag);
    done
}

/// The post's seam on the floor's arc, beside its corner with an upright at 17.46 degrees or on it
/// (row PF11507, a lab report: seam 10 at 2.2 refused): the short piece of the arc between them
/// is blended where it is, its rails run on past the corner on the same net, and the seam is not
/// turned away. Every seam gives the one solid.
#[test]
fn the_mouth_chamfers_over_a_seam_beside_its_corner() {
    let corner = fmath::asin(HALF / R).to_degrees();
    for proofs in PROOFS {
        for (seam, d) in [
            (10.0, 2.2),
            (-14.0, 2.2),
            (17.2, 1.0),
            (corner, 1.0),
            (corner + 1e-6, 1.0),
            (22.0, 2.2),
        ] {
            let b = on_nets(seam, Size::Chamfer(Chamfer::Equal(mm(d))), proofs)
                .done
                .body;
            assert_eq!(b.faces().count(), 13, "seam {seam} {d} {proofs:?}");
            let (v, want) = (vol(&b), truth(d));
            assert!(
                (v - want).abs() <= 2e-5,
                "seam {seam} {d} {proofs:?}: {v} against {want}"
            );
        }
    }
}

/// The same on another part: a post cut flat at `x = 7` down to 12, its floor's arc meeting the flat
/// at 45.57 degrees in an acute corner of the floor whose other edge is not picked. The floor's rail
/// ends on that edge, and the seam beside the corner stays (row PF11507). Every seam gives the solid
/// of the seam at the back.
#[test]
fn a_flat_cut_chamfers_over_a_seam_beside_its_corner() {
    const FLAT: f64 = 7.0;
    const LOW: f64 = 12.0;
    let cut = |seam: f64, d: f64, proofs: Proofs| {
        let body = with(proofs, |cx| {
            let s = seam.to_radians();
            let x = Vec3::new(fmath::cos(s), fmath::sin(s), 0.0);
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
            let post = made::cylinder(&frame, mm(R), mm(TOP), cx.doc).unwrap().body;
            let corner = Frame::new(Point3::new(FLAT, -20.0, LOW), Vec3::Z, Vec3::X).unwrap();
            let tool = made::block(&corner, [mm(40.0), mm(40.0), mm(20.0)], cx.doc)
                .unwrap()
                .body;
            boolean(&post, &tool, BooleanOp::Subtract, cx).unwrap().body
        });
        // the floor's arc, the two uprights and the top's chord
        let pick = |b: &Brep| -> Vec<EdgeId> {
            b.edges()
                .filter(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let p = curve.point(interval.mid());
                    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
                    let arc = near(p.z, LOW) && near(fmath::hypot(p.x, p.y), R) && p.x > FLAT;
                    let on_flat = near(p.x, FLAT) && !near(p.z, LOW);
                    arc || on_flat
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        nets_blended(&body, pick, seam, size, proofs).done.body
    };
    for proofs in PROOFS {
        for (seam, d) in [(44.57, 1.0), (42.57, 2.2)] {
            let (b, back) = (cut(seam, d, proofs), cut(180.0, d, proofs));
            assert_eq!(b.faces().count(), 9, "seam {seam} {d} {proofs:?}");
            let (v, want) = (vol(&b), vol(&back));
            assert!(
                (v - want).abs() <= 1e-5,
                "seam {seam} {d} {proofs:?}: {v} against {want}"
            );
        }
    }
}

/// The picks a blend says it did not honour.
fn passed_over(done: &Blended) -> Vec<&WarningKind> {
    (done.done.report.warnings.iter())
        .map(|w| &w.kind)
        .filter(|k| matches!(k, WarningKind::PickNotHonoured { .. }))
        .collect()
}

/// The mouth rounded by 3, half its width, so that the two uprights' rounds just meet, on its nets: one
/// solid at every seam, the exact faces' own (row `PF11741`). The floor round's rail on the post meets an
/// upright's 7.1 past the corner, where its foot on the floor stands at `y = 6`, the end of the floor's
/// net grown by its whole width.
#[test]
fn the_mouth_rounds_at_half_its_width_over_every_seam() {
    let r = Size::Radius(mm(HALF));
    // the seam on the floor's corner with an upright
    let corner = fmath::asin(HALF / R).to_degrees();
    for proofs in PROOFS {
        let body = slotted(45.0, proofs);
        let ask = BlendAsk {
            edges: mouth(&body, &ALL),
            size: r.clone(),
            section: Section::Circle,
        };
        let exact = with(proofs, |cx| blend(&body, &[ask], cx)).unwrap();
        let want = vol(&exact.done.body);
        for seam in [0.0, 45.0, 90.0, 16.0, 17.0, -17.0, corner, 180.0] {
            let v = vol(&on_nets(seam, r.clone(), proofs).done.body);
            assert!(
                (v - want).abs() <= 1e-4,
                "seam {seam} {proofs:?}: {v} against {want}"
            );
        }
    }
}

/// The volume of the post with a slot `2 h` wide, its floor at `floor`, the whole mouth rounded `r`:
/// the ball rolls round the back's two uprights. Integrated over the height from the solid's own
/// sections, by the half `y > 0`, each round's circle by its angle so that no root is left at an end.
///
/// - The upright's ball stands at `(x0, c)`, `c = h + r`, `R - r` from the axis, and touches the
///   post's wall at `y = R c / (R - r)`.
/// - Where the top's rounds stand `o` out, the back moves by `o`, the wall beside it by `o`, and round
///   the back's upright the section is a quarter disc.
/// - Under the floor the slot starts at `p` from the axis, on the floor round's circle.
fn rounded(h: f64, floor: f64, r: f64) -> f64 {
    let c = h + r;
    let x0 = ((R - r) * (R - r) - c * c).sqrt();
    let last = PI - fmath::acos((R * c / (R - r) - c) / r);
    // the slot past `y = c - r cos a` between `from` and the post's wall, over the upright's circle
    let beside = |from: f64, n: u32, inner: &dyn Fn(f64) -> f64| {
        integral(from, last, n, &|a| {
            let y = c - r * fmath::cos(a);
            let x = (x0 + r * fmath::sin(a)).max(inner(y));
            (half(y) - x).max(0.0) * r * fmath::sin(a)
        })
    };
    let above = |o: f64| {
        let from = fmath::acos(((r - o) / r).clamp(-1.0, 1.0));
        o * h + 0.25 * PI * o * o + cap(0.0) - cap(h + o) + beside(from, 16, &|_| 0.0)
    };
    let below = |p: f64| {
        let inner = |y: f64| (p * p - y * y).max(0.0).sqrt();
        integral(0.0, h, 8, &|y| half(y) - inner(y)) + beside(0.0, 200, &inner)
    };
    let top = integral(0.0, FRAC_PI_2, 16, &|b| {
        above(r * (1.0 - fmath::cos(b))) * r * fmath::cos(b)
    });
    let foot = integral(0.0, FRAC_PI_2, 16, &|b| {
        below(R - r + r * fmath::sin(b)) * r * fmath::sin(b)
    });
    PI * R * R * TOP - 2.0 * (top + (TOP - floor - r) * above(0.0) + foot)
}

/// A mouth rounded up to just under the largest ball that fits between the slot and the post's wall
/// (row `PF12246`: 3.5 at 6 wide, 3 at 8 wide, 2.5 at 10 wide), at every seam and whatever order the
/// post and the slot number their edges in. With the top rounded too one upright's rail was cut there
/// and came back a turn away on its round's cylinder; of the solid as `scx-make` numbers it the mitre
/// at that upright's foot was then not found from some size on (3.17 at 6 wide).
#[test]
fn the_mouth_rounds_up_to_the_ball_that_fits() {
    for proofs in PROOFS {
        for (h, floor, r, seams) in [
            (HALF, FLOOR, 3.1, &[45.0][..]),
            (HALF, FLOOR, 3.2, &[0.0, 17.0, 45.0, 180.0][..]),
            (HALF, FLOOR, 3.49, &[45.0, 79.0][..]),
            (4.0, 16.0, 2.9, &[0.0, 45.0][..]),
            (5.0, 12.0, 2.4, &[45.0][..]),
        ] {
            let want = rounded(h, floor, r);
            for (&seam, by) in seams.iter().flat_map(|s| MAKERS.map(|by| (s, by))) {
                let tag = format!("slot {h} {floor} round {r} seam {seam} by {by:?} {proofs:?}");
                let body = slot_of(seam, h, floor, by, proofs);
                let ask = BlendAsk {
                    edges: mouth_of(&body, h, floor, &ALL),
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let done = with(proofs, |cx| blend(&body, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{tag}: {e}"));
                let v = vol(&done.done.body);
                assert!((v - want).abs() <= 1e-4, "{tag}: {v} against {want}");
            }
        }
    }
}

/// The mouth rounded, the seam under an upright's strip: it leaves the strip across the floor
/// round's rail there, which no walk from the corner names (row PF11507). The volume at radius 1 is
/// the case lab's derived one. An upright's width is no reason to say that a pick was not honoured:
/// the post's wall is no plane, whatever its net's corners span.
#[test]
fn the_mouth_rounds_over_a_seam_under_an_upright() {
    for proofs in PROOFS {
        for (seam, r, want) in [
            (20.0, 1.0, Some(5_915.471_934)),
            (-20.0, 1.0, Some(5_915.471_934)),
            (35.0, 2.2, None),
        ] {
            let round = |seam| on_nets(seam, Size::Radius(mm(r)), proofs);
            let done = round(seam);
            let v = vol(&done.done.body);
            // at 2.2 the same mouth with its seam at the back
            let want = want.unwrap_or_else(|| vol(&round(180.0).done.body));
            assert!(
                (v - want).abs() <= 5e-5,
                "seam {seam} {r} {proofs:?}: {v} against {want}"
            );
            let passed = passed_over(&done);
            assert!(passed.is_empty(), "seam {seam} {r} {proofs:?}: {passed:?}");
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
///
/// With the seam 0.75 beside the arc's end, the arc's 1 is estimated to take that piece back at the front
/// (row `PF11507`) though the front's 0.25 leaves half of it: an estimate that only says where the seam
/// goes, and both sizes are cut as asked.
#[test]
fn a_front_and_an_arc_of_unequal_chamfers_cut_the_deeper_by_the_others_wall() {
    let segment = |c: f64, w: f64| c * c * fmath::acos(w / c) - w * (c * c - w * w).sqrt();
    for proofs in PROOFS {
        for (seam, front, arc) in [(0.0, 1.0, 2.0), (0.0, 2.0, 1.0), (0.075, 0.25, 1.0)] {
            let tag = format!("seam {seam} front {front} arc {arc}");
            let done = with(proofs, |cx| {
                let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
                let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
                let post = made::cylinder(&frame, mm(R), mm(R), cx.doc).unwrap().body;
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
            assert!(passed_over(&done).is_empty(), "{tag} {proofs:?}");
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

/// The volume of the post with a slot `2 h` wide, its floor at `floor`, the whole mouth chamfered
/// `d`, the slot's walls rolled past where they are lower than `d`. Integrated over the height
/// from the solid's own sections, by the half `y > 0`. At the height `z`:
///
/// - the walls stand `t` further out than the slot is, `t` the height over the top's chamfers'
///   low edge, also where that edge would lie under the floor;
/// - past the wall the upright's chamfer takes what lies outside the line from `d` along the wall to
///   `d` along the post;
/// - under the floor only what lies outside the floor's cone is taken.
fn widened(h: f64, floor: f64, d: f64) -> f64 {
    let a = fmath::asin(h / R) + d / R;
    let foot = [R * fmath::cos(a), R * fmath::sin(a)];
    let low = half(h) - d;
    let taken = |z: f64| {
        let t = (z - (TOP - d)).max(0.0);
        let cone = if z < floor { R - (z - (floor - d)) } else { R };
        let across = |b: f64| {
            let (y, x) = (R * fmath::sin(b), R * fmath::cos(b));
            let from = if y < h + t {
                (-t).max(-x)
            } else if y < foot[1] {
                x.min(low + (y - h) * (foot[0] - low) / (foot[1] - h))
            } else {
                return 0.0;
            };
            if z >= floor {
                return (x - from) * x;
            }
            let c = (cone * cone - y * y).max(0.0).sqrt();
            (x - from.max(c.min(x)) + (-c - from).max(0.0)) * x
        };
        // between the angles at which the section turns
        let mut at = [
            0.0,
            fmath::asin(h / R),
            fmath::asin(((h + t) / R).min(1.0)),
            a,
            fmath::asin(cone / R),
            fmath::acos((t / R).min(1.0)),
            FRAC_PI_2,
        ];
        at.sort_by(f64::total_cmp);
        let runs = at.iter().zip(at.iter().skip(1));
        runs.map(|(a, b)| integral(*a, *b, 8, &across)).sum::<f64>()
    };
    let (lo, hi) = (floor.min(TOP - d), floor.max(TOP - d));
    let heights = [floor - d, lo, hi, TOP];
    let taken: f64 = heights
        .iter()
        .zip(heights.iter().skip(1))
        .map(|(a, b)| integral(*a, *b, 24, &taken))
        .sum();
    PI * R * R * TOP - 2.0 * taken
}

/// The edges whose chamfer is said to roll past the wall's foot.
fn rolled_past(done: &Blended) -> usize {
    passed_over(done)
        .into_iter()
        .filter(|k| {
            matches!(k, WarningKind::PickNotHonoured { why } if *why == NotHonoured::EdgeRolledPast)
        })
        .count()
}

/// The whole mouth chamfered about as wide as the slot is deep, and wider (row `PF12247`, a lab
/// report): from 5.42 the top's chamfers meet past the post's rim, from 5.78 a side's is off the top
/// at its middle, from 6 the walls are used up and the chamfers roll past their feet, which is said,
/// and from 7 the top beside the slot is gone. One law at every size and every seam, whatever order the
/// post and the slot number their edges in.
#[test]
fn the_mouth_chamfers_past_the_depth_of_the_slot() {
    assert!((widened(HALF, FLOOR, 5.0) - truth(5.0)).abs() <= 1e-3);
    for proofs in PROOFS {
        for (h, floor, d, seams, past) in [
            (HALF, FLOOR, 5.5, &[45.0][..], 0),
            (HALF, FLOOR, 5.9, &[0.0, 45.0, 180.0][..], 0),
            (HALF, FLOOR, 6.5, &[45.0][..], 3),
            (HALF, FLOOR, 7.0, &[0.0, 17.0, 45.0][..], 3),
            (HALF, FLOOR, 8.0, &[45.0, 180.0][..], 3),
            (5.0, 16.0, 5.0, &[45.0][..], 3),
            (HALF, 17.0, 3.3, &[0.0, 45.0][..], 3),
        ] {
            let want = widened(h, floor, d);
            for (&seam, by) in seams.iter().flat_map(|s| MAKERS.map(|by| (s, by))) {
                let tag = format!("slot {h} {floor} chamfer {d} seam {seam} by {by:?} {proofs:?}");
                let body = slot_of(seam, h, floor, by, proofs);
                let ask = BlendAsk {
                    edges: mouth_of(&body, h, floor, &ALL),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let done = with(proofs, |cx| blend(&body, core::slice::from_ref(&ask), cx))
                    .unwrap_or_else(|e| panic!("{tag}: {e}"));
                let v = vol(&done.done.body);
                assert!((v - want).abs() <= 2e-3, "{tag}: {v} against {want}");
                assert_eq!(rolled_past(&done), past, "{tag}");
                let named = |e: &&EdgeId| done.made.iter().any(|m| m.edge() == **e);
                let bare: Vec<_> = ask.edges.iter().filter(|e| !named(e)).collect();
                assert!(bare.is_empty(), "{tag}: picks with no face: {bare:?}");
                full_clean(&done.done.body, proofs, &tag);
            }
        }
    }
}

/// A slot out of a block's side and a step across it, 6 deep, chamfered 7 (row `PF12247`): the same
/// law between planes, worked out by hand from the sections.
#[test]
fn a_slot_and_a_step_in_a_block_chamfer_past_their_depth() {
    for proofs in PROOFS {
        for (half, want) in [(3.0, 29500.0 + 1.0 / 6.0), (30.0, 24207.0 + 5.0 / 6.0)] {
            let tag = format!("{half} {proofs:?}");
            let body = with(proofs, |cx| {
                let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
                let block = made::block(
                    &at(-20.0, -20.0, 0.0),
                    [mm(40.0), mm(40.0), mm(TOP)],
                    cx.doc,
                );
                let slot = [mm(40.0), mm(2.0 * half), mm(20.0)];
                let slot = made::block(&at(0.0, -half, FLOOR), slot, cx.doc);
                let (block, slot) = (block.unwrap().body, slot.unwrap().body);
                boolean(&block, &slot, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            // the edges of the cut on the block's own sides
            let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
            let edges: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let p = curve.point(interval.mid());
                    let wall = near(p.x, 0.0) || near(p.y.abs(), half) || near(p.z, FLOOR);
                    let outer = near(p.x, 20.0) || near(p.y.abs(), 20.0) || near(p.z, TOP);
                    let rim = near(p.y.abs(), 20.0) && near(p.z, TOP);
                    wall && outer && !rim && p.x > -1e-6 && p.z > FLOOR - 1e-6
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(edges.len(), 6, "{tag}");
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(7.0))),
                section: Section::Chord,
            };
            let done = with(proofs, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{tag}: {e}"));
            let v = vol(&done.done.body);
            assert!((v - want).abs() <= 1e-6, "{tag}: {v} against {want}");
            assert_eq!(rolled_past(&done), if half < 20.0 { 3 } else { 1 }, "{tag}");
            full_clean(&done.done.body, proofs, &tag);
        }
    }
}
