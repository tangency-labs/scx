// Written for solidcorex. Apache-2.0.
//! Convex turns of two rounds on curved walls (rows PF4741, PF4742, PF4758):
//! torus(20, rt) ∩ {z <= h} ∩ cylinder((cx, 0), rc), the top's outer torus arc rounded r1 and
//! the cylinder's top arc r2. The two rounds, both tori on the one top plane, meet at the two
//! vertices where the arcs meet, beside the torus x cylinder wall edge, and no plane mirrors
//! the turn. Their side rails reach that edge apart, so the deeper round runs on and is cut by
//! the shallower round's side face, the torus wall or the cylinder wall: marched, as the pin
//! marches every side face (`calc_fillet_int_side_face`). Before PF4741 only a quadric side
//! face was taken, and every turn whose shallower round stands on the torus wall (every
//! r1 = r2 case, every h = 6 case) refused `blend_corner_solve` with its side rails apart.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{block, edges_at, frame, mm, op, p3, round_ask, vol};
use scx_blend::{BlendOptions, TurnChoice};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Findings, Scope, Undecided, Why};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

/// The body and the two asks' picks: (body, torus arc picks, cylinder arc picks), each arc
/// picked on both sides of the plane y = 0 that mirrors the body.
fn walls(rt: f64, h: f64, cx: f64, rc: f64) -> (Brep, [Point3; 2], [Point3; 2]) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut c = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f0 = frame(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
    let torus = scx_make::torus(&f0, mm(20.0), mm(rt), &mut c).unwrap().body;
    let fc = frame(p3(cx, 0.0, -40.0), Vec3::Z, Vec3::X);
    let cyl = scx_make::cylinder(&fc, mm(rc), mm(80.0), &mut c)
        .unwrap()
        .body;
    let slab = block([-60.0, -60.0, -40.0], [60.0, 60.0, h]);
    let b = op(
        &op(&torus, &slab, BooleanOp::Intersect),
        &cyl,
        BooleanOp::Intersect,
    );
    // the top's outer torus circle (radius ro) meets the cylinder's top circle at the turn's
    // vertex, at angle 2 tv; each arc is picked halfway along its run from there
    let ro = 20.0 + (rt * rt - h * h).sqrt();
    let cv = (ro * ro - cx * cx - rc * rc) / (2.0 * cx * rc);
    let (vx, vy) = (cx + rc * cv, rc * (1.0 - cv * cv).sqrt());
    let tv = fmath::atan2(vy, vx) * 0.5;
    let c20 = (400.0 - cx * cx - rc * rc) / (2.0 * cx * rc);
    let (sv, cv2) = fmath::sin_cos(tv);
    let p1 = p3(ro * cv2, ro * sv, h);
    let p2 = p3(cx + rc * c20, rc * (1.0 - c20 * c20).sqrt(), h);
    let m = |q: Point3| p3(q.x, -q.y, q.z);
    (b, [p1, m(p1)], [p2, m(p2)])
}

/// One case's input: the body and the two asks' picks (see [`walls`]).
struct Input {
    body: Brep,
    one: [Point3; 2],
    two: [Point3; 2],
}

impl Input {
    fn new(rt: f64, h: f64, cx: f64, rc: f64) -> Input {
        let (body, one, two) = walls(rt, h, cx, rc);
        Input { body, one, two }
    }
}

/// The input body's Full findings and volume under `proofs`. Cases that differ only in `r2`
/// share one input, so a caller reads this once per input, not once per case.
fn before(input: &Input, proofs: Proofs) -> (Findings, f64) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut c = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&input.body, &mut c, Scope::Full).unwrap();
    (found, vol(&input.body))
}

/// Rounds both arcs (whole, both halves) of `input` at `r1` (torus arc) and `r2` (cylinder
/// arc) under `proofs` with the default turn choice: the round's body with its Full findings,
/// or the refusal's name.
fn round(
    input: &Input,
    [r1, r2]: [f64; 2],
    proofs: Proofs,
) -> Result<(Brep, Findings), &'static str> {
    let asks = [
        round_ask(edges_at(&input.body, &input.one), r1),
        round_ask(edges_at(&input.body, &input.two), r2),
    ];
    let opts = BlendOptions {
        turn: TurnChoice::Auto,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut c = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_blend::blend_with(&input.body, &asks, &opts, &mut c) {
        Ok(o) => {
            let o = o.done.body;
            let found = scx_check::check(&o, &mut c, Scope::Full).unwrap();
            Ok((o, found))
        }
        Err(e) => Err(e.name()),
    }
}

/// The pin's removed volumes (pin a10f65bfd5, both halves of each arc in one call, every
/// body valid by its check), keyed `rt h cx rc r2` with r1 = 2: the 28 cases it builds. Where
/// scx built on main (r1 != r2, h = 3) it agreed with these to 1e-8.
const PIN: &[(f64, f64, f64, f64, f64, f64)] = &[
    (8.0, 3.0, 12.0, 22.0, 2.0, 71.765_938_007),
    (8.0, 3.0, 12.0, 22.0, 1.5, 50.297_621_043),
    (8.0, 3.0, 18.0, 22.0, 2.0, 56.565_906_483),
    (8.0, 3.0, 18.0, 22.0, 1.5, 42.109_820_309),
    (8.0, 3.0, 18.0, 26.0, 2.0, 66.389_698_662),
    (8.0, 3.0, 18.0, 26.0, 1.5, 50.191_584_567),
    (8.0, 6.0, 12.0, 22.0, 2.0, 41.521_847_728),
    (8.0, 6.0, 12.0, 22.0, 1.5, 25.065_630_815),
    (8.0, 6.0, 18.0, 22.0, 2.0, 29.878_929_989),
    (8.0, 6.0, 18.0, 22.0, 1.5, 18.565_239_856),
    (8.0, 6.0, 18.0, 26.0, 2.0, 33.888_348_971),
    (8.0, 6.0, 18.0, 26.0, 1.5, 21.276_177_534),
    (10.0, 3.0, 12.0, 22.0, 2.0, 90.453_313_841),
    (10.0, 3.0, 12.0, 22.0, 1.5, 61.000_196_890),
    (10.0, 3.0, 12.0, 26.0, 2.0, 106.872_971_559),
    (10.0, 3.0, 12.0, 26.0, 1.5, 74.907_855_487),
    (10.0, 3.0, 18.0, 22.0, 2.0, 69.300_270_899),
    (10.0, 3.0, 18.0, 22.0, 1.5, 50.602_025_702),
    (10.0, 3.0, 18.0, 26.0, 2.0, 82.133_492_874),
    (10.0, 3.0, 18.0, 26.0, 1.5, 60.980_520_072),
    (10.0, 6.0, 12.0, 22.0, 2.0, 64.584_214_975),
    (10.0, 6.0, 12.0, 22.0, 1.5, 39.899_132_679),
    (10.0, 6.0, 12.0, 26.0, 2.0, 80.645_721_777),
    (10.0, 6.0, 12.0, 26.0, 1.5, 50.486_699_403),
    (10.0, 6.0, 18.0, 22.0, 2.0, 46.320_496_846),
    (10.0, 6.0, 18.0, 22.0, 1.5, 29.987_459_623),
    (10.0, 6.0, 18.0, 26.0, 2.0, 53.266_080_026),
    (10.0, 6.0, 18.0, 26.0, 1.5, 34.940_493_801),
];

/// Whether the case's input already pinches: the cylinder touches the torus's inner equator
/// (radius 20 - rt) from inside at (cx - rc, 0, 0), so the body's faces round that vertex are
/// two pieces (row PF4742: rt 10, cx 12, rc 22 gives cx - rc = -10). The rounds are far from
/// it and keep it; a true pinch builds with its one finding (ruling 12-15).
fn pinched(rt: f64, cx: f64, rc: f64) -> bool {
    (cx - rc + (20.0 - rt)).abs() < 1e-9
}

/// The findings a built body may carry: none, or exactly the input's pinch, the same vertex
/// point as before.
fn findings_as_input(
    (input, input_found): (&Brep, &Findings),
    o: &Brep,
    found: &Findings,
    case: &str,
) {
    let pinch = |b: &Brep, f: &Findings| -> Vec<Point3> {
        f.list
            .iter()
            .map(|x| match x {
                Finding::VertexNotManifold { vertex, .. } => b.vertex(*vertex).unwrap().point(),
                other => panic!("{case}: {other:?}"),
            })
            .collect()
    };
    let (was, now) = (pinch(input, input_found), pinch(o, found));
    assert_eq!(was.len(), now.len(), "{case}: {:?}", found.list);
    for (p, q) in was.iter().zip(&now) {
        assert!((*p - *q).length() < 1e-9, "{case}: {p:?} {q:?}");
    }
}

/// The cases whose round's check leaves two rounds' faces' crossing undecided under Prove
/// (row PF4758): the equal-radius rounds meet at the shared rails' crossing on the top plane,
/// tangent there to it and to each other, and the pair's intersection is left unresolved (a
/// few 1e-6 across). No finding; the pin calls them valid.
const PF4758: &[(f64, f64, f64, f64, f64)] = &[
    (8.0, 6.0, 18.0, 22.0, 2.0),
    (10.0, 6.0, 18.0, 22.0, 2.0),
    (10.0, 6.0, 18.0, 22.0, 1.5),
];

/// The case whose check leaves its two smooth corners undecided under Prove (row PF8099): two
/// rounds' faces, each with the turn's, cross in one arm that ends where the faces are tangent at
/// the corner they share. The arm is read right, but bounded at that end only to 1.1e-4 mm, past
/// the allowance. No finding; the pin calls the body valid.
const PF8099: &[(f64, f64, f64, f64, f64)] = &[(8.0, 3.0, 18.0, 26.0, 2.0)];

/// Every case the pin builds builds under `proofs` and takes off the pin's volume (1e-8
/// relative). Its Full check finds nothing but the input's own pinch (PF4742), and leaves
/// undecided only what the input left (the pinch's radial orders) or, under Prove, PF4758's
/// pairs and PF8099's corners.
fn builds_as_the_pin(proofs: Proofs) {
    // consecutive cases share their input body (they differ in r2): its Full check and volume
    // are read once per input
    let mut last: Option<([f64; 4], Input, Findings, f64)> = None;
    for &(rt, h, cx, rc, r2, pin) in PIN {
        let case = format!("{rt} {h} {cx} {rc} r 2/{r2} {proofs:?}");
        let key = [rt, h, cx, rc];
        if last.as_ref().map(|l| l.0) != Some(key) {
            let input = Input::new(rt, h, cx, rc);
            let (found, v) = before(&input, proofs);
            last = Some((key, input, found, v));
        }
        let (_, input, before_found, before_vol) = last.as_ref().unwrap();
        let (o, found) =
            &round(input, [2.0, r2], proofs).unwrap_or_else(|e| panic!("{case}: refused {e}"));
        let removed = before_vol - vol(o);
        assert!(
            (removed - pin).abs() <= 1e-8 * pin,
            "{case}: removed {removed:.9}, the pin {pin:.9}"
        );
        findings_as_input((&input.body, before_found), o, found, &case);
        assert_eq!(pinched(rt, cx, rc), !found.list.is_empty(), "{case}");
        let owed = matches!(proofs, Proofs::Prove) && PF4758.contains(&(rt, h, cx, rc, r2));
        let pairs = found
            .undecided
            .iter()
            .filter(|u| matches!(u, Undecided::SsiRefused { .. }))
            .count();
        assert!(owed || pairs == 0, "{case}: {:?}", found.undecided);
        let corners = found
            .undecided
            .iter()
            .filter(|u| {
                matches!(
                    u,
                    Undecided::FacesCross {
                        why: Why::TangentCorner { .. },
                        ..
                    }
                )
            })
            .count();
        let owed = matches!(proofs, Proofs::Prove) && PF8099.contains(&(rt, h, cx, rc, r2));
        assert_eq!(
            corners,
            if owed { 2 } else { 0 },
            "{case}: {:?}",
            found.undecided
        );
        assert_eq!(
            found.undecided.len() - pairs - corners,
            before_found.undecided.len(),
            "{case}: {:?}",
            found.undecided
        );
    }
}

#[test]
fn curved_wall_turns_build_as_the_pin_under_prove() {
    builds_as_the_pin(Proofs::Prove);
}

#[test]
fn curved_wall_turns_build_as_the_pin_under_sample() {
    builds_as_the_pin(Proofs::Sample);
}

/// The four cases the pin refuses are refused: rc 26 at cx 12 and rt 8 (the pin: a blend past
/// its faces would take off part of the body beyond its sheet; at h = 6 too large, the pin
/// naming 0.698).
#[test]
fn curved_wall_turns_the_pin_refuses_are_refused() {
    for h in [3.0, 6.0] {
        let input = Input::new(8.0, h, 12.0, 26.0);
        for r2 in [2.0, 1.5] {
            assert!(
                round(&input, [2.0, r2], Proofs::Prove).is_err(),
                "8 {h} 12 26 r 2/{r2} built"
            );
        }
    }
}
