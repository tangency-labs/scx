// Written for solidcorex. Apache-2.0.
//! Two rods 20 long, of radius 3 and `3 + dr`, crossing at their middles on axes a hair of an
//! angle apart (PF7179): each axis leans `lean` from z, their leans turned 45 degrees.
//!
//! Where the radii differ the walls' two branches pass `2 sqrt(6 dr / s)` apart at the sides,
//! `s` the sine of the axes' angle: 0.08 mm for `dr` 1e-7 at a lean of 4.5e-4. Read as crossing
//! there, the pair was refused ("a component took two answers"). The volumes are an integral
//! outside the kernel (rays from the common centre, composite Gauss, good to `slack`). The pin
//! refuses the union from a lean of 4.5e-5 down at `dr` 1e-7 and 1e-5, and all of 1e-5.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_4, FRAC_PI_8, PI};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Finding;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::cylinder;

/// `lean`, `dr`, the union's volume, the common part's, and how good the two are.
const TRUTH: [[f64; 5]; 23] = [
    [0.0045, 1e-9, 567.673_807_034, 563.299_548_635, 5e-7],
    [0.0045, 1e-7, 567.673_825_736, 563.299_567_256, 5e-7],
    [0.0045, 1e-5, 567.675_697_665, 563.301_427_545, 5e-7],
    [0.0045, 1e-3, 567.872_727_117, 563.477_682_125, 5e-7],
    [4.5e-4, 1e-9, 565.705_692_298, 565.267_663_371, 5e-8],
    [4.5e-4, 1e-7, 565.705_710_965, 565.267_682_027, 5e-8],
    [4.5e-4, 1e-5, 565.707_591_465, 565.269_533_744, 5e-8],
    [4.5e-4, 1e-3, 565.953_958_015, 565.396_451_227, 5e-8],
    [4.5e-4, 1e-10, 565.705_692_128, 565.267_663_202, 5e-8],
    // Within a point's rounding at x = 2000; from the two above, the volume's rate in `dr` 187 and 188.
    [4.5e-4, 1e-12, 565.705_692_110, 565.267_663_184, 5e-8],
    [4.5e-5, 1e-7, 565.508_600_978, 565.464_792_013, 5e-9],
    [4.5e-5, 1e-5, 565.510_566_973, 565.466_558_237, 5e-9],
    [4.5e-5, 1e-3, 565.864_971_323, 565.485_437_920, 5e-9],
    [1e-5, 1e-11, 565.491_545_365, 565.481_809_931, 5e-9],
    [1e-5, 1e-9, 565.491_545_551, 565.481_810_118, 5e-9],
    [1e-5, 1e-7, 565.491_564_282, 565.481_828_710, 5e-9],
    [1e-5, 1e-5, 565.493_761_750, 565.483_363_460, 5e-9],
    [1e-5, 1e-3, 565.864_007_120, 565.486_402_122, 5e-9],
    // Either side of two tolerances, where the trace takes over from the closed form. Not here, as it
    // is refused by either curve: a lean of 1e-5 with `dr` 1.95e-5 to 2.7e-5 (`pcurve_loop_winds`).
    [0.0045, 1.99e-5, 567.677_572_634, 563.303_284_806, 5e-7],
    [0.0045, 2.01e-5, 567.677_610_541, 563.303_322_298, 5e-7],
    [4.5e-4, 1.99e-5, 565.709_494_674, 565.271_362_766, 5e-8],
    [4.5e-4, 2.01e-5, 565.709_533_335, 565.271_399_504, 5e-8],
    [4.5e-5, 1.99e-5, 565.512_681_253, 565.468_176_188, 5e-9],
];

fn rod(lean: f64, turn: f64, r: f64, x: f64, doc: Document) -> Brep {
    let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
    let ex = Vec3::new(
        lean.cos() * turn.cos(),
        lean.cos() * turn.sin(),
        -lean.sin(),
    );
    let f = Frame::new(Point3::new(x, 0.0, 0.0) - z * 10.0, z, ex).unwrap();
    cylinder(&f, Length::from_mm(r), Length::from_mm(20.0), &doc)
        .unwrap()
        .body
}

/// `body` with its walls as their NURBS images, in the same uv (as `nurbs.rs`'s `twin`).
fn nets(body: &Brep) -> Brep {
    let snap = |x: f64, to: f64| if (x - to).abs() < 1e-12 { to } else { x };
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let b = f.uv_box().unwrap();
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Whether `f` is a place where both walls and both rims' planes pass within the resolution of
/// one point: at the rods' ends on the axes' common normal, where the wall's crescent and the
/// end's, both left by a subtraction, meet in one vertex.
fn pinch(body: &Brep, f: &Finding, [lean, dr]: [f64; 2], x: f64) -> bool {
    let Finding::VertexNotManifold { vertex, .. } = f else {
        return false;
    };
    let p = body.vertex(*vertex).unwrap().point();
    [(0.0, 3.0), (FRAC_PI_4, 3.0 + dr)]
        .iter()
        .all(|&(turn, r)| {
            let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
            let v = p - Point3::new(x, 0.0, 0.0);
            let h = v.dot(z);
            ((v - z * h).length() - r).abs() <= 1e-5 && (h.abs() - 10.0).abs() <= 1e-5
        })
}

/// What the check leaves open on these bodies, none of it a fault found: a rim within exactly
/// the resolution of the other wall where `dr` is the resolution; the order round an edge of two
/// walls under 1e-4 rad apart; and, proving, its own search of the walls a hair apart.
/// No `FacesCross` is.
fn open(undecided: &str, dr: f64, proofs: Proofs) -> bool {
    let is = |kind: &str| undecided.starts_with(&format!("undecided {kind} "));
    (is("EdgeOffFace") && dr == 1e-5 && undecided.contains("AtAllowance"))
        || is("RadialOrder")
        || (is("SsiRefused") && proofs == Proofs::Prove)
}

/// `op` on the rods of `truth`: a line for each way it is not the integral's solid.
fn wrong(
    [lean, dr, union, common, slack]: [f64; 5],
    x: f64,
    op: BooleanOp,
    proofs: Proofs,
    net: bool,
) -> Option<String> {
    let doc = Document::default();
    let mut a = rod(lean, 0.0, 3.0, x, doc);
    let mut b = rod(lean, FRAC_PI_4, 3.0 + dr, x, doc);
    if net {
        (a, b) = (nets(&a), nets(&b));
    }
    let settings = Settings::new().with_budget(1 << 22).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&a, &b, op, &mut cx);
    let tag = format!("x {x} lean {lean:e} dr {dr:e} {op:?} {proofs:?} net {net}");
    let short = |s: String| s.chars().take(260).collect::<String>();
    let body = match done {
        Ok(d) => d.body,
        Err(e) => return Some(format!("{tag}: {}", short(e.to_string()))),
    };
    let found = match scx_check::check(&body, &mut cx, scx_check::Scope::Full) {
        Ok(f) => f,
        Err(e) => return Some(format!("{tag}: check {}", short(format!("{e:?}")))),
    };
    let full: Vec<String> = found
        .list
        .iter()
        .filter(|f| !(op == BooleanOp::Subtract && pinch(&body, f, [lean, dr], x)))
        .map(|f| format!("{f:?}"))
        .chain(
            found
                .undecided
                .iter()
                .map(|f| format!("undecided {f:?}"))
                .filter(|f| !open(f, dr, proofs)),
        )
        .map(|f| f.chars().take(200).collect())
        .collect();
    let v = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = match op {
        BooleanOp::Union => union,
        BooleanOp::Intersect => common,
        BooleanOp::Subtract => PI * 180.0 - common,
    };
    // The curves stand within a sixteenth of the zone of the section, and move the volume by
    // its square; the rounding of a point far out moves the walls.
    let limit = slack + v.error + 1e-13 * x * 400.0;
    let off = (v.value - want).abs() > limit;
    (off || !full.is_empty()).then(|| {
        let faces = body.faces().len();
        format!(
            "{tag}: {} volume off {:e} (limit {limit:e}, error {:e}), {faces} faces; {}",
            if off { "WRONG" } else { "good" },
            v.value - want,
            v.error,
            full.join(" | ")
        )
    })
}

fn all(x: f64, proofs: Proofs, net: bool) {
    let wrong: Vec<String> = TRUTH
        .iter()
        .flat_map(|t| {
            [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .filter_map(|op| wrong(*t, x, op, proofs, net))
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} of 69:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

#[test]
fn rods_on_nearly_one_axis_join() {
    all(0.0, Proofs::Sample, false);
}

#[test]
fn rods_on_nearly_one_axis_join_proved() {
    all(0.0, Proofs::Prove, false);
}

#[test]
fn rods_on_nearly_one_axis_join_far_out() {
    all(2000.0, Proofs::Sample, false);
}

#[test]
fn rods_on_nearly_one_axis_join_far_out_proved() {
    all(2000.0, Proofs::Prove, false);
}

#[test]
fn rods_on_nearly_one_axis_join_as_nets() {
    all(0.0, Proofs::Sample, true);
}

/// `rod`, its seam turned `spin` from its lean.
fn seamed(long: f64, [lean, turn, r, x, spin]: [f64; 5], doc: Document) -> Brep {
    let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
    let ex = Vec3::new((turn + spin).cos(), (turn + spin).sin(), 0.0);
    let f = Frame::new(Point3::new(x, 0.0, 0.0) - z * (long / 2.0), z, ex).unwrap();
    cylinder(&f, Length::from_mm(r), Length::from_mm(long), &doc)
        .unwrap()
        .body
}

/// How [`built`] says a body was built that the Full check faults.
const FAULTED: &str = "a faulted body:";

/// The seams of both rods turned by each of these from their leans: where the crescents of
/// equal rods are widest is 1.1781 for the first; 0.393 is 9e-4 mm from the walls' section.
const SPINS: [f64; 6] = [0.0, 0.393, 0.6, 1.1781, 1.6, 2.4];

/// `op` on the rods of `[lean, dr]` at `x` with their seams turned by `spin`, `b` first where
/// `swap`: its faces and volume, held to the Full check. An error is a line saying what is wrong.
fn built(
    rods: [f64; 4],
    op: BooleanOp,
    proofs: Proofs,
    swap: bool,
) -> Result<(usize, f64, usize), String> {
    built_of([20.0; 2], rods, op, proofs, swap)
}

/// [`built`], the rods `long` long.
fn built_of(
    long: [f64; 2],
    [lean, dr, x, spin]: [f64; 4],
    op: BooleanOp,
    proofs: Proofs,
    swap: bool,
) -> Result<(usize, f64, usize), String> {
    let doc = Document::default();
    let mut a = seamed(long[0], [lean, 0.0, 3.0, x, spin], doc);
    let mut b = seamed(long[1], [lean, FRAC_PI_4, 3.0 + dr, x, spin], doc);
    if swap {
        core::mem::swap(&mut a, &mut b);
    }
    // Equal rods: a tenth of what the search of the rims' crossings alone would spend (PF7794).
    let budget = if dr == 0.0 { 400_000 } else { 1 << 22 };
    let settings = Settings::new().with_budget(budget).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let tag = format!("lean {lean:e} dr {dr:e} x {x} spin {spin} {op:?} {proofs:?} swap {swap}");
    let done = boolean(&a, &b, op, &mut cx).map_err(|e| format!("{tag}: {e}"))?;
    // The check's own proof of walls this near spends its budget on each pair (its cost, and
    // what it leaves open, are `rods_on_nearly_one_axis_join_proved`'s): sampled here.
    let proofs = Proofs::Sample;
    let settings = Settings::new().with_budget(1 << 22).with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full)
        .map_err(|e| format!("{tag}: check {e:?}"))?;
    // Two loops of an end closer than the resolution at a crescent's tip are left open.
    let left: Vec<String> = found
        .list
        .iter()
        .map(|f| format!("{f:?}"))
        .chain(found.undecided.iter().map(|f| format!("undecided {f:?}")))
        .filter(|f| !f.starts_with("undecided LoopsCross ") && !open(f, dr, proofs))
        .collect();
    if !left.is_empty() {
        return Err(format!("{tag}: {FAULTED} {:.300}", left.join(" | ")));
    }
    let v = scx_mass::volume(
        &done.body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let removed = done
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, scx_brep::op::WarningKind::FeatureRemoved { .. }))
        .count();
    Ok((done.body.faces().len(), v.value, removed))
}

/// Holds `op` to the volume `want` within `slack` at each of `spins`, in both orders, and proving at the
/// first (a pair past the closed form is traced: 5 s each).
fn holds(
    [lean, dr, x]: [f64; 3],
    op: BooleanOp,
    spins: &[f64],
    (want, slack): (f64, f64),
    wrong: &mut Vec<String>,
) {
    for &spin in spins {
        for (proofs, swap) in [
            (Proofs::Sample, false),
            (Proofs::Sample, true),
            (Proofs::Prove, false),
        ] {
            let proving = proofs == Proofs::Prove;
            if (swap && op == BooleanOp::Subtract) || (proving && Some(&spin) != spins.first()) {
                continue;
            }
            match built([lean, dr, x, spin], op, proofs, swap) {
                Err(e) => wrong.push(e),
                Ok((_, v, _)) if (v - want).abs() > slack + 1e-13 * x * 400.0 => wrong.push(format!(
                    "lean {lean:e} dr {dr:e} x {x} spin {spin} {op:?} {proofs:?} swap {swap}: off {:e}",
                    v - want
                )),
                Ok(_) => {}
            }
        }
    }
}

/// Equal rods whose walls stand nowhere farther apart than the resolution are one rod (PF7794):
/// 10 mm from their crossing the axes are 20 sin(lean) sin(22.5 degrees) apart, 1e-5 at a lean of 1.3066e-6.
/// Joined or in common they are the one rod; less the other nothing is left, with a warning.
#[test]
fn equal_rods_within_the_resolution_are_one() {
    let mut wrong = Vec::new();
    for lean in [5e-7, 1e-6, 1.25e-6] {
        for op in [BooleanOp::Union, BooleanOp::Intersect] {
            holds([lean, 0.0, 0.0], op, &SPINS, (PI * 180.0, 1e-9), &mut wrong);
        }
        for swap in [false, true] {
            match built(
                [lean, 0.0, 0.0, 0.0],
                BooleanOp::Subtract,
                Proofs::Sample,
                swap,
            ) {
                Ok((0, _, removed)) if removed > 0 => {}
                other => wrong.push(format!("lean {lean:e} swap {swap}: {other:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Past that lean each rod has a crescent outside the other, up to 2.5e-5 deep, wherever the
/// seams lie in it (PF7794: refused where one was shallower than 1e-5 along a seam, after up to
/// ten minutes). The volumes are the integral's but for the ends: their planes part by
/// less than the resolution over the rods, so they are one plane, and the wedges between them
/// (`2/3 r^3` times the axes' angle at each end) are not in the union, and in the common part.
#[test]
fn equal_rods_just_past_it_join_wherever_their_seams_are() {
    let mut wrong = Vec::new();
    for [lean, union, common] in [
        [1.31e-6, 565.487_315_319, 565.486_039_973],
        [1.5e-6, 565.487_407_806, 565.485_947_486],
        [2.0e-6, 565.487_651_192, 565.485_704_100],
        [2.8e-6, 565.488_040_610, 565.485_314_682],
    ] {
        let wedges = 2.0 * 18.0 * 2.0 * lean * (0.5 * FRAC_PI_4).sin();
        for x in [0.0, 2000.0] {
            let spins = if x == 0.0 { &SPINS[..] } else { &SPINS[..1] };
            for (op, want) in [
                (BooleanOp::Union, union - wedges),
                (BooleanOp::Intersect, common + wedges),
            ] {
                holds([lean, 0.0, x], op, spins, (want, 5e-9), &mut wrong);
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A seam on the walls' section, through the node where its branches cross, is no seam in a
/// crescent: read as before, these build.
#[test]
fn a_seam_through_the_sections_node_builds() {
    let mut wrong = Vec::new();
    for lean in [1e-4, 1e-3] {
        let common = built(
            [lean, 0.0, 0.0, 1.1781],
            BooleanOp::Intersect,
            Proofs::Sample,
            false,
        );
        let (_, want, _) = common.unwrap();
        for spin in [FRAC_PI_8, FRAC_PI_8 + 1e-6] {
            holds(
                [lean, 0.0, 0.0],
                BooleanOp::Intersect,
                &[spin],
                (want, 5e-9),
                &mut wrong,
            );
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rods all but equal with the first's seam up to 0.17 from the rims' crossing (PF7793): the rims'
/// crossing and the first rim's crossing of the second's end plane are two points then, 0.04 apart, and
/// the rims are one between them.
#[test]
fn a_seam_near_the_rims_crossing_builds() {
    let mut wrong = Vec::new();
    for [lean, dr, union, common] in [
        [8.222e-6, 1.376e-6, 565.490_950_117, 565.482_923_916],
        [1e-5, 1e-6, 565.491_738_979, 565.481_993_304],
    ] {
        for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
            let spins = [0.3928, 0.395, 0.41, 0.45, 0.5];
            for spin in spins {
                for swap in [false, true] {
                    if swap && spin > spins[0] {
                        continue;
                    }
                    match built([lean, dr, 0.0, spin], op, Proofs::Sample, swap) {
                        Err(e) => wrong.push(e),
                        Ok((_, v, _)) if (v - want).abs() > 5e-9 => wrong.push(format!(
                            "lean {lean:e} spin {spin} {op:?} swap {swap}: off {:e}",
                            v - want
                        )),
                        Ok(_) => {}
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Refused or sound, never a body the Full check faults (PF7793): a seam 3e-5 from the section's
/// node, whose loops would cross; ends whose planes part by 1.003 of the resolution at the rims, where
/// a rim would be read as lying in the other end; and equal rods far out, whose section turns by the
/// node on a radius under the resolution.
#[test]
fn a_seam_too_near_a_node_gives_no_faulted_body() {
    let mut wrong = Vec::new();
    for ([lean, dr, x, spin], op) in [
        ([1.5713e-6, 0.0, 0.0, 0.392_709_76], BooleanOp::Union),
        ([1.7102e-6, 0.0, 0.0, 0.392_707_005], BooleanOp::Intersect),
        (
            [4.3679e-6, 4.9259e-9, 0.0, 2.763_635_83],
            BooleanOp::Intersect,
        ),
        ([4.36e-6, 0.0, 0.0, 2.75], BooleanOp::Intersect),
        ([2.0502e-5, 0.0, 2000.0, 0.392_658_02], BooleanOp::Intersect),
        (
            [1.4195e-5, 0.0, 2000.0, 0.392_616_493],
            BooleanOp::Intersect,
        ),
        (
            [3.5552e-4, 0.0, 2000.0, 0.391_096_884],
            BooleanOp::Intersect,
        ),
    ] {
        if let Err(e) = built([lean, dr, x, spin], op, Proofs::Sample, false)
            && e.contains(FAULTED)
        {
            wrong.push(e);
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Equal rods with the first's seam 1e-5 to 5e-5 from the section's node (PF8411). The seam crosses the
/// other wall twice: beside the node, and farther on where it crosses the long branch, or past the rim.
/// With one of the two missed the loops crossed (`LoopsCross`) or a face was left a slit. The volumes are the
/// integral's; end planes parting by less than the resolution are one, a wedge of `36 angle`.
#[test]
fn a_seam_beside_a_node_crosses_the_section_twice() {
    let mut wrong = Vec::new();
    for ([lean, x, spin], union, common) in [
        // the second crossing inside the rod, 4e-5 and 1.6e-5 from the node
        (
            [1.6965e-5, 0.0, 0.392_685_01],
            565.494_935_708,
            565.478_419_584,
        ),
        (
            [5.0891e-5, 0.0, 0.392_704_463],
            565.511_449_599,
            565.461_905_694,
        ),
        // at the rim, within the resolution of the seam's own end, from inside and outside
        (
            [3.3331e-6, 0.0, 0.392_695_614],
            565.488_300_109,
            565.485_055_184,
        ),
        (
            [3.3447e-6, 0.0, 0.392_704_371],
            565.488_305_755,
            565.485_049_537,
        ),
        // past the rod's end
        (
            [2.2403e-6, 0.0, 0.392_709_037],
            565.487_768_164,
            565.485_587_129,
        ),
        (
            [1.63e-6, 0.0, 0.392_694_024],
            565.487_471_086,
            565.485_884_206,
        ),
        // far out the branches part by the coordinates' rounding, and the seam passes the bend
        (
            [9.3629e-4, 2000.0, 0.392_702_672],
            565.942_293_469,
            565.031_061_824,
        ),
        (
            [4.41e-4, 2000.0, 0.392_691_127],
            565.701_312_477,
            565.272_042_815,
        ),
    ] {
        let angle = 2.0 * lean * FRAC_PI_8.sin();
        let wedge = if 3.0 * angle < 1e-5 {
            36.0 * angle
        } else {
            0.0
        };
        for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
            for swap in [false, true] {
                match built([lean, 0.0, x, spin], op, Proofs::Sample, swap) {
                    Err(e) => wrong.push(e),
                    Ok((_, v, _)) if (v - want).abs() > wedge + 1e-8 + 1e-11 * x => {
                        wrong.push(format!(
                            "lean {lean:e} x {x} spin {spin} {op:?} swap {swap}: off {:e}",
                            v - want
                        ));
                    }
                    Ok(_) => {}
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Whether `f` is a node of the section of equal rods, on their axes' common normal: the crescents
/// above and below it, both left by a subtraction, meet in that one point.
fn node(body: &Brep, f: &Finding, lean: f64, x: f64) -> bool {
    let Finding::VertexNotManifold { vertex, .. } = f else {
        return false;
    };
    let p = body.vertex(*vertex).unwrap().point();
    let [z, w] = [0.0, FRAC_PI_4]
        .map(|turn: f64| Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos()));
    let n = z.cross(w) / z.cross(w).length();
    let v = p - Point3::new(x, 0.0, 0.0);
    [3.0, -3.0].iter().any(|r| (v - n * *r).length() <= 1e-5)
}

/// The second of two equal rods less the first, the seams 2e-5 to 1e-3 from the section's node (PF8612).
/// The section turns by the node on a radius near 1e-5, and far out the traced curve's turn beside the
/// bend is not the walls' own: the Full check, sampling, faulted it (`CurveShape`), and proving did not
/// ask there. In either mode the body has no fault but the crescents' tips at one point, at a rim or a node, in either
/// mode of the check, and the integral's volume; or it is refused by name. At the origin all build.
#[test]
fn a_turn_beside_a_node_is_the_walls_own_or_refused() {
    let mut wrong = Vec::new();
    let mut built_at_origin = 0;
    let stop = Stop::new();
    let doc = Document::default();
    for (lean, spin, common) in [
        (8.7693e-4, 0.392_498_74, 565.059_938_861_0),
        (8.7693e-4, 0.392_496, 565.059_938_861_0),
        (8.7693e-4, 0.392_502, 565.059_938_861_0),
    ] {
        for x in [0.0, 2000.0] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let tag = format!("lean {lean:e} spin {spin} x {x} {proofs:?}");
                let first = seamed(20.0, [lean, 0.0, 3.0, x, spin], doc);
                let second = seamed(20.0, [lean, FRAC_PI_4, 3.0, x, spin], doc);
                let settings = Settings::new().with_budget(1 << 22).with_proofs(proofs);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let body = match boolean(&second, &first, BooleanOp::Subtract, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        let e = format!("{e:?}");
                        if x == 0.0 || !e.contains("ThinnerThanResolution") {
                            wrong.push(format!("{tag}: {e}"));
                        }
                        continue;
                    }
                };
                built_at_origin += usize::from(x == 0.0);
                for asked in [Proofs::Sample, Proofs::Prove] {
                    let settings = Settings::new().with_budget(1 << 22).with_proofs(asked);
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                    for f in &found.list {
                        if !pinch(&body, f, [lean, 0.0], x) && !node(&body, f, lean, x) {
                            wrong.push(format!("{tag}, checked {asked:?}: {f:?}"));
                        }
                    }
                }
                let v = scx_mass::volume(
                    &body,
                    scx_mass::RelAccuracy::new(1e-10).unwrap(),
                    &mut scratch,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                let off = v.value - (PI * 180.0 - common);
                if off.abs() > 1e-8 + 1e-11 * x {
                    wrong.push(format!("{tag}: volume off {off:e}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert_eq!(built_at_origin, 6);
}

/// Rods of two lengths, the seam of one running on past the other's end (PF8411): turning the rods'
/// seams changes nothing of the solid, so its volume is the one with the seams far from the node.
#[test]
fn a_seam_beside_a_node_of_rods_of_two_lengths_changes_no_volume() {
    let mut wrong = Vec::new();
    for (long, lean, spin) in [
        ([20.0, 24.0], 1.8236e-6, 0.392_802_906),
        ([14.0, 20.0], 2.4537e-6, 0.392_711_205),
        ([24.0, 20.0], 1.6965e-5, 0.392_685_01),
        ([20.0, 24.0], 5.0891e-5, 0.392_704_463),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Intersect] {
            let at = |spin: f64| built_of(long, [lean, 0.0, 0.0, spin], op, Proofs::Sample, false);
            match (at(spin), at(0.7)) {
                (Ok((_, v, _)), Ok((_, want, _))) if (v - want).abs() <= 1e-9 => {}
                (got, want) => wrong.push(format!("{long:?} {lean:e} {op:?}: {got:?}, {want:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A crescent less than the resolution deep along a rod's seam, and deeper beside it (PF7793):
/// the seam crosses the other wall where its line does, and does not lie on it from there to the
/// rod's end. Refused (`pcurve_loop_winds`) with the seams at 0; the same body at every angle of
/// `spins`, both orders at the first.
fn shallow([lean, dr, union, common]: [f64; 4], ops: &[BooleanOp], spins: &[f64]) {
    let mut wrong = Vec::new();
    for &op in ops {
        let want = match op {
            BooleanOp::Union => union,
            BooleanOp::Intersect => common,
            BooleanOp::Subtract => PI * 180.0 - common,
        };
        for &spin in spins {
            for swap in [false, true] {
                if swap && (op == BooleanOp::Subtract || Some(&spin) != spins.first()) {
                    continue;
                }
                match built([lean, dr, 0.0, spin], op, Proofs::Sample, swap) {
                    Err(e) => wrong.push(e),
                    Ok((_, v, _)) if (v - want).abs() > 5e-9 => {
                        wrong.push(format!(
                            "spin {spin} {op:?} swap {swap}: off {:e}",
                            v - want
                        ));
                    }
                    Ok(_) => {}
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "lean {lean:e} dr {dr:e}: {}",
        wrong.join("\n")
    );
}

const ALL: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract];

#[test]
fn a_crescent_shallow_along_a_seam_is_kept() {
    shallow(
        [7e-6, 2e-5, 565.495_276_194, 565.485_618_946],
        &ALL,
        &[0.0, 0.1, 0.6, 1.1],
    );
}

#[test]
fn a_crescent_shallow_along_a_seam_is_kept_traced() {
    shallow(
        [1e-5, 2.3e-5, 565.497_287_314, 565.484_738_808],
        &ALL[..2],
        &[0.0, 0.6],
    );
}

#[test]
fn a_crescent_shallow_along_a_seam_is_kept_higher() {
    shallow(
        [1.4e-5, 3.2e-5, 565.501_472_711, 565.483_946_362],
        &ALL[..1],
        &[0.0, 1.1],
    );
}

/// The same proving, and far out.
#[test]
fn a_crescent_shallow_along_a_seam_is_kept_proved() {
    let mut wrong = Vec::new();
    for x in [0.0, 2000.0] {
        holds(
            [7e-6, 2e-5, x],
            BooleanOp::Union,
            &[0.0],
            (565.495_276_194, 5e-9),
            &mut wrong,
        );
    }
    let traced = built(
        [1e-5, 2.3e-5, 0.0, 0.0],
        BooleanOp::Union,
        Proofs::Prove,
        false,
    );
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    let (_, v, _) = traced.unwrap();
    assert!((v - 565.497_287_314).abs() < 5e-9, "{v}");
}
