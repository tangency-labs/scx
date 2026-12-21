// Written for solidcorex. Apache-2.0.
//! Two balls of radius 5 whose centres are a little apart (PF2882).
//!
//! Centres `d` apart square to the balls' axes: each pole stands `d^2 / 2r` from the other
//! ball, within the resolution for `d` up to `sqrt(2 r res)` (0.01 at the default 1e-5),
//! while the crossing circle passes `d / 2` from it. The poles lie in the band of a shallow
//! crossing (the balls part by 2e-3 rad at `d` 0.01), not on the other ball: the seam's
//! crossing is a hit of its own beside the run's end at the pole, and the pole is apart
//! from the other ball, its face and its seam. Union, intersection and subtraction built
//! from 3.2e-5 to 0.01 (they failed `classify_seeds`, `imprint_loops` or `build`), each
//! checked against the closed-form lens; the pin builds them all. Along the axes (through
//! the poles) and aslant they were built before and still are.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanDefect, BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 5.0;

fn ball(c: Point3, doc: Document) -> Brep {
    let at = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    sphere(&at, Length::from_mm(R), &doc).unwrap().body
}

/// The volume of `op` on two balls of radius `R` whose centres are `d` apart: the lens is
/// `pi (4R + d) (2R - d)^2 / 12`.
fn want(op: BooleanOp, d: f64) -> f64 {
    let h = 2.0 * R - d;
    let lens = PI * (4.0 * R + d) * h * h / 12.0;
    let ball = 4.0 / 3.0 * PI * R * R * R;
    match op {
        BooleanOp::Union => 2.0 * ball - lens,
        BooleanOp::Intersect => lens,
        BooleanOp::Subtract => ball - lens,
    }
}

/// The volume `v`, read at 1e-12 of these balls' near-pole faces, holds the closed-form `want`
/// within its own stated error, and that error is under a hundredth of how far the answer is
/// from the touching balls' (d 0: `pi R^2 d` to first order, 8.6e-4 at d 1.1e-5), so the read
/// still tells the hair apart from the touch. The faces' circles pass `d / 2` from the poles
/// and are integrated in `scx-mass`'s last attempt (`ScxRetry`), whose stated error (1e-7 to
/// 1.4e-6 here) is the integrator's bound; a fixed bound below it held only by luck (PF4430:
/// reading the circles' chart rounding there moved values by up to 1.6e-8, within it).
fn within_its_error(tag: &str, v: &scx_mass::Estimate, op: BooleanOp, d: f64) {
    let w = want(op, d);
    let apart = (w - want(op, 0.0)).abs();
    assert!(
        (v.value - w).abs() <= v.error && v.error <= apart / 100.0,
        "{tag}: {} (error {}) against {w}",
        v.value,
        v.error
    );
}

fn check(dir: Vec3, d: f64) {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        let (a, b) = (ball(c, doc), ball(c + dir * d, doc));
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{dir:?} d {d} {op:?}: {}", e.name()));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{dir:?} d {d} {op:?}: contract {e:?}"));
        let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let v = scx_mass::volume(
            &done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // Well inside the resolution's sliver over the balls' area (314 * 1e-5).
        let w = want(op, d);
        assert!(
            (v - w).abs() <= 1e-7,
            "{dir:?} d {d} {op:?}: {v} against {w}"
        );
    }
}

/// 1.778e-5 (PF2898, under twice the resolution): every op failed `build` (12-11); the pin
/// builds all three valid at the closed-form lens.
#[test]
fn balls_a_little_apart_square_to_their_axes_are_built() {
    for d in [1.778e-5, 3.162e-5, 1e-4, 1e-3, 4e-3, 1e-2, 0.1] {
        check(Vec3::new(1.0, 0.0, 0.0), d);
    }
}

/// The pin's #33888 case (solidcore issue 33616): equal balls of radius 5 at resolution
/// `Z` = 1e-5, the second moved [`HAIR`] (3e-5) along y, square to their axes. Their poles lie
/// 3e-5 apart, more than twice `Z`, so they are two vertices. The circle the balls meet in
/// passes about 1.5e-5 from either pole: outside the zone `Z` of each pole, within the section
/// tolerance `2Z`. The pin gave one ball back unchanged for every operation (the crescent,
/// a ball less the lens, about 0.00235619449, came back as the whole ball); it now refuses by
/// name (`IntersectionNotImprinted`), and its test takes the closed form or that refusal.
fn hair_apart() -> Vec<(BooleanOp, bool, Result<Brep, BooleanError>)> {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let mut out = Vec::new();
    for first_a in [true, false] {
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let (a, b) = (ball(c, doc), ball(c + Vec3::new(0.0, HAIR, 0.0), doc));
            let (a, b) = if first_a { (a, b) } else { (b, a) };
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            out.push((op, first_a, boolean(&a, &b, op, &mut cx).map(|d| d.body)));
        }
    }
    out
}

/// How far the balls of [`hair_apart`] are apart.
const HAIR: f64 = 3e-5;

/// `body`, built by `op` on [`hair_apart`]'s balls, is the closed-form lens, union or
/// crescent within 1e-7: an operand given back (a whole ball) is farther than that from every
/// answer (by the crescent, 2.4e-3, at least).
fn is_the_closed_form(op: BooleanOp, first_a: bool, body: &Brep) {
    let v = scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let w = want(op, HAIR);
    assert!(
        (v - w).abs() <= 1e-7,
        "{op:?} (first {first_a}): {v} against {w}"
    );
}

/// No operation of [`hair_apart`], in either order, gives an operand back: what builds is the
/// closed form. Today scx builds none of the six: union, intersection and subtraction, each
/// with either ball first, all stop with `Defect(LooseSpan)`. That is a defect, not an
/// explained refusal, and the only known exception (PF6322, which builds them); any other
/// error (another defect, a refusal, unsupported, exhaustion or cancellation) fails here.
/// [`balls_a_hair_apart_are_built`] holds the six to building; when PF6322 builds them it is
/// run and the exception goes.
#[test]
fn balls_a_hair_apart_never_give_an_operand_back() {
    for (op, first_a, got) in hair_apart() {
        match got {
            Ok(body) => is_the_closed_form(op, first_a, &body),
            // PF6322: the known defect, until the six are built.
            Err(BooleanError::Defect(BooleanDefect::LooseSpan { .. })) => {}
            Err(e) => panic!(
                "{op:?} (first {first_a}): {} is neither the closed form nor the known PF6322 \
                 defect (loose_span)",
                e.name()
            ),
        }
    }
}

/// PF6322: the six operations of [`hair_apart`] build, each at its closed form.
#[test]
#[ignore = "PF6322: all six stop with Defect(LooseSpan); run it and drop the exception when built"]
fn balls_a_hair_apart_are_built() {
    for (op, first_a, got) in hair_apart() {
        let body = got.unwrap_or_else(|e| panic!("{op:?} (first {first_a}): {}", e.name()));
        is_the_closed_form(op, first_a, &body);
    }
}

#[test]
fn balls_a_little_apart_along_and_aslant_their_axes_are_built() {
    let s = 1.0 / 3f64.sqrt();
    for d in [1e-3, 1e-2] {
        check(Vec3::new(0.0, 0.0, 1.0), d);
        check(Vec3::new(s, s, s), d);
    }
}

/// PF2915 (ball-review-1): B rests on A's north pole, 1e-11 into it and 1e-6 aside (centres
/// `10 - 1e-11` apart along z), and B exactly touching A (centres 10 apart along z).
///
/// Exactly touching, the intersection is the empty result (no face, no shell: a correct
/// answer, which `scx_check::contract` does not take, as it takes no empty body).
///
/// At 1e-11 the lens the balls share is 9.95e-12 deep and about 1.4e-5 wide, the same object
/// as the 3e-11 lens PF2748 refused: thinner than the resolution, it is gone (Brett 12-12,
/// PF3173), the intersection empty, named and recorded over the lens's closed form.
/// The feet are closed forms, exact to about 5e-14 here (PF2924); the guard's old numeric
/// zero, `EPS_REL` of the faces' size (the pin's `SM_EFF_ZERO`, 1e-11 at size 10), read the
/// lens as a touch and returned the empty result.
///
/// The union and the difference are built, contract-clean, at the closed-form volumes (the
/// lens adds nothing at 1e-7); the union 1e-11 in is one solid, welded (PF2785), and
/// Full-clean. The pin refuses all three (`triangle_decomposition`: legs
/// shorter than the base).
#[test]
fn a_ball_resting_a_hair_into_a_pole_loses_its_lens_and_touching_it_is_empty() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for (at, d, exact) in [
        (
            Point3::new(1e-6, 0.0, 15.0 - 1e-11),
            (1e-12_f64 + (10.0 - 1e-11) * (10.0 - 1e-11)).sqrt(),
            false,
        ),
        (Point3::new(0.0, 0.0, 15.0), 10.0, true),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let (a, b) = (ball(c, doc), ball(at, doc));
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, op, &mut cx);
            if op == BooleanOp::Intersect && !exact {
                let done = got.unwrap_or_else(|e| panic!("{at:?} {op:?}: {}", e.name()));
                crate::x::gone(&done, want(op, d), &format!("{at:?} {op:?}"));
                continue;
            }
            let done = got.unwrap_or_else(|e| panic!("{at:?} {op:?}: {}", e.name()));
            let body = &done.body;
            if op == BooleanOp::Intersect {
                assert_eq!(
                    [body.faces().len(), body.shells().len()],
                    [0, 0],
                    "{at:?} {op:?}"
                );
                continue;
            }
            scx_check::contract(body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("{at:?} {op:?}: contract {e:?}"));
            // PF2785 W2-1: the union 1e-11 in is welded into one solid round both poles (the
            // two seams cross the weld at one point), Full-clean; touching, it is two.
            if op == BooleanOp::Union {
                let solids = body.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, if exact { 2 } else { 1 }, "{at:?} {op:?}: solids");
                if !exact {
                    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        found.is_clean(),
                        "{at:?} {op:?}: {:?} {:?}",
                        found.list,
                        found.undecided
                    );
                }
            }
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let w = want(op, d);
            assert!((v - w).abs() <= 1e-7, "{at:?} {op:?}: {v} against {w}");
        }
    }
}

/// PF2899: centres 5.623e-6 apart aslant the axes, under the resolution (1e-5): the balls are
/// one surface within the tolerance (`scx_ssi` reads them coincident), so the union and the
/// intersection are one ball, as from 1e-6 to 9.9e-6 along and square to the axes, and the
/// difference, a crescent at most 5.623e-6 thick, is gone (PF3173): empty, named and recorded
/// over its volume, under `pi R^2 d`.
/// The pin builds the union and the intersection as one ball too.
///
/// A's seam stands within the tolerance of B at every sample (4.6e-6) but 5.623e-6 off B's
/// nearest meridian at the same parameter (the centres' distance), past the tolerance and
/// past `NEAR` of the radius: no exact form, and its fit ran into B's pole
/// (`no_exact_pcurve`). Its pcurve is now that meridian, its certified gap within the
/// edge's reach and the zone, as for the seam 7e-6 off.
///
/// PF3103: the same centres apart along (0.6, 0.8, 0), square to the axes. A's seam leaves
/// A's pole 5.623e-6 from B's (one vertex) and passes B's axis 3.4e-6 along, inside its
/// interval: its pcurve on B would turn half a period about B's pole there (`imprint_loops`,
/// `CrossesPole`). The vertex holds that pass, so the seam ends at B's pole
/// (`end_at_pole`), as the pin's vertex use covers a trim ending on a pole. The pin builds
/// the union and the intersection as one ball, and returns the difference empty.
#[test]
fn balls_a_hair_apart_aslant_build_as_one_ball() {
    let s = 1.0 / 3f64.sqrt();
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let ball_volume = 4.0 / 3.0 * PI * R * R * R;
    for dir in [
        Vec3::new(s, s, s),
        Vec3::new(s, -s, s),
        Vec3::new(0.6, 0.8, 0.0),
    ] {
        let d = 5.623e-6;
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let (a, b) = (ball(c, doc), ball(c + dir * d, doc));
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, op, &mut cx);
            if op == BooleanOp::Subtract {
                let done = got.unwrap_or_else(|e| panic!("{dir:?} {op:?}: {}", e.name()));
                crate::x::gone(&done, PI * R * R * d, &format!("{dir:?} {op:?}"));
                continue;
            }
            let done = got.unwrap_or_else(|e| panic!("{dir:?} {op:?}: {}", e.name()));
            let body = &done.body;
            assert_eq!(body.faces().len(), 1, "{dir:?} {op:?}");
            scx_check::contract(body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("{dir:?} {op:?}: contract {e:?}"));
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{dir:?} {op:?}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            // One ball; the closed-form lens differs by the sub-resolution crescent,
            // `pi R^2 d - pi d^3 / 12` (4.4e-4), within the rounding of the two closed forms.
            assert!((v - ball_volume).abs() <= 1e-9, "{dir:?} {op:?}: {v}");
            let crescent = PI * R * R * d - PI * d * d * d / 12.0;
            let off = (v - want(op, d)).abs();
            assert!((off - crescent).abs() <= 1e-9, "{dir:?} {op:?}: {v}");
        }
    }
}

/// PF3559, PF3560: centres 1.2e-5 and 2e-5 apart along y, a little past the resolution,
/// the seams turned so that each crosses the crossing circle (x along +-y, or aslant). The
/// circle, in the plane `y = d / 2`, passes `d / 2` from each of the four poles, and both
/// poles at one end cut it at the same parameter; the two poles there are `d` apart, past
/// the reach of each other. Cut apart, each half of the circle ran from one ball's pole to
/// the other's: the fans did not close (`imprint_loops`, `build`), or the intersection was
/// built as a whole ball and the union as one ball. The circle's point there holds both
/// poles: one merged point (`pole_join`), the pin's proto vertex holding both. Each op in
/// both orders is built Full-clean at the closed-form lens; the pin builds 2e-5, and 1.2e-5
/// with A first, but with B first at 1.2e-5 builds the whole ball for the intersection and
/// refuses the difference, and at 1.1e-5 returns the whole ball for all three ops
/// (`bug:hair-apart-balls-whole-ball`).
#[test]
fn balls_a_hair_past_the_resolution_join_their_poles_on_the_circle() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let s = 1.0 / 2f64.sqrt();
    let turned = |at: Point3, x: Vec3| {
        let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        sphere(&f, Length::from_mm(R), &doc).unwrap().body
    };
    let frames = [
        (Vec3::new(0.0, 1.0, 0.0), &[1.2e-5, 2e-5][..]),
        (Vec3::new(0.0, -1.0, 0.0), &[1.2e-5, 2e-5][..]),
        (Vec3::new(0.0, 1.0, 0.0), &[1.2e-5, 2e-5][..]),
        (Vec3::new(s, s, 0.0), &[2e-5][..]),
        (Vec3::new(s, -s, 0.0), &[2e-5][..]),
    ];
    for (k, (x, ds)) in frames.into_iter().enumerate() {
        // The third pair: the two seams opposite.
        let xb = if k == 2 { Vec3::new(0.0, -1.0, 0.0) } else { x };
        for &d in ds {
            let (a, b) = (turned(c, x), turned(c + Vec3::new(0.0, d, 0.0), xb));
            for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                for (p, q, o) in [(&a, &b, "ab"), (&b, &a, "ba")] {
                    let tag = format!("{x:?}/{xb:?} d {d} {op:?} {o}");
                    let (settings, mut scratch, stop) =
                        (Settings::new(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let done = boolean(p, q, op, &mut cx)
                        .unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
                    let found =
                        scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        found.is_clean(),
                        "{tag}: {:?} {:?}",
                        found.list,
                        found.undecided
                    );
                    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
                    let v = scx_mass::volume(
                        &done.body,
                        acc,
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    within_its_error(&tag, &v, op, d);
                }
            }
        }
    }
}

/// `ball` with each vertex (its poles) recorded `Measured` at `acc`, as from an import.
fn ball_recorded(c: Point3, x: Vec3, acc: f64, doc: Document) -> Brep {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let body = sphere(&f, Length::from_mm(R), &doc).unwrap().body;
    let mut d = body.edit();
    let vertices: Vec<_> = body.vertices().map(scx_brep::Vertex::id).collect();
    for v in vertices {
        d.vertex_mut(v).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    d.finish(&doc).unwrap().0
}

/// PF3617: the poles joined on the circle (above) carry recorded accuracies, 1e-6 on `a`'s
/// and 2e-6 on `b`'s, centres 1.2e-5 apart. Each pole stood within its own accuracy of its
/// place and moves `d / 2` to the joined vertex, so the vertex records at least
/// `2e-6 + 6e-6`, not only the poles' spread `6e-6`. Each op, both orders, Full-clean at the
/// closed form.
#[test]
fn poles_joined_on_the_circle_record_their_own_accuracies_and_moves() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let x = Vec3::new(0.0, 1.0, 0.0);
    let d = 1.2e-5;
    let (a, b) = (
        ball_recorded(c, x, 1e-6, doc),
        ball_recorded(c + Vec3::new(0.0, d, 0.0), x, 2e-6, doc),
    );
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        for (p, q, o) in [(&a, &b, "ab"), (&b, &a, "ba")] {
            let tag = format!("d {d} {op:?} {o}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(p, q, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
            let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                &done.body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let w = want(op, d);
            assert!((v - w).abs() <= 1e-8, "{tag}: {v} against {w}");
            // Each joined vertex stands at a pole's place on the circle's plane: its record
            // holds b's pole's accuracy plus its move.
            let mut seen = 0;
            for top in [R + R, 0.0] {
                let at = Point3::new(0.0, d / 2.0, top);
                let Some(vx) = done.body.vertices().find(|v| v.point().distance(at) < 1e-9) else {
                    continue;
                };
                seen += 1;
                let rec = vx.record().accuracy.as_ref().map(|r| r.acc.length().mm());
                assert!(
                    rec.is_some_and(|mm| mm >= 2e-6 + d / 2.0 - 1e-12),
                    "{tag}: vertex at {at:?} records {rec:?}"
                );
            }
            assert!(seen > 0, "{tag}: no joined vertex");
        }
    }
}

/// PF3599: the same balls with both seams in the default frame (x along +x): each seam
/// passes the crossing circle `d / 2` from the other, so each lies on the other ball within
/// reach (a lying piece each), from one pole join to the other. Both are one edge
/// (`pole_join::seams`), as the pin keeps A's seam; with the two left apart, the faces
/// were traced from pieces that met nowhere (`imprint_trace`). The union and intersection
/// in both orders are built Full-clean at the closed-form lens. The pin returns the whole
/// ball for all three at 1.1e-5 and 1.6e-5 (`bug:hair-apart-balls-whole-ball`).
#[test]
fn balls_a_hair_apart_with_their_seams_together_join_the_seams() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for d in [1.1e-5, 1.6e-5] {
        let (a, b) = (ball(c, doc), ball(c + Vec3::new(0.0, d, 0.0), doc));
        for op in [BooleanOp::Union, BooleanOp::Intersect] {
            for (p, q, o) in [(&a, &b, "ab"), (&b, &a, "ba")] {
                let tag = format!("d {d} {op:?} {o}");
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done =
                    boolean(p, q, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
                let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(
                    found.is_clean(),
                    "{tag}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
                let v = scx_mass::volume(
                    &done.body,
                    acc,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                within_its_error(&tag, &v, op, d);
            }
        }
    }
}

/// The ball at `c` cut by the plane `x = cut` through its poles, the half on the `keep` side
/// of it (`+1.0` for `x >= cut`): its crease, the great circle in that plane, bounds both the
/// sphere's face and the flat one.
fn half_ball(c: Point3, cut: f64, keep: f64, doc: Document) -> Brep {
    let (lo, hi) = if keep > 0.0 {
        (cut, cut + R + 1.0)
    } else {
        (cut - R - 1.0, cut)
    };
    let frame = Frame::new(
        Point3::new(lo, c.y - R - 1.0, c.z - R - 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [hi - lo, 2.0 * R + 2.0, 2.0 * R + 2.0].map(Length::from_mm);
    let slab = block(&frame, size, &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ball(c, doc), &slab, BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("half ball: {}", e.name()))
        .body
}

/// PF3599 review: only seam edges join. `a` is the ball cut to `x >= 0`, `b` the same ball
/// moved `d` along x and cut to `x <= d`: each crease (the great circle through the poles in
/// the cut plane) lies on the other's sphere within `d^2 / 2R`, between the two pole joins,
/// and the two are proved together within twice the reach. But a crease bounds two faces:
/// joining them glued the intersection's two discs along one edge with the sphere's rim band
/// lost (Full: `FacesCross` undecided), and built the subtraction with `a`'s crease as the edge
/// of `b`'s plane, `d` off it (records of `d`). Each run is refused (as before the seam join)
/// or built Full-clean at the closed form with no edge recorded past the resolution. The
/// slab between the planes holds `pi (R^2 d - 7 d^3 / 12)` of both balls.
#[test]
fn pole_join_creases_stay_apart() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for d in [1.1e-5, 1.9e-5] {
        let a = half_ball(c, 0.0, 1.0, doc);
        let b = half_ball(c + Vec3::new(d, 0.0, 0.0), d, -1.0, doc);
        let both = PI * (R * R * d - 7.0 * d * d * d / 12.0);
        let half = 2.0 / 3.0 * PI * R * R * R;
        for (op, w) in [
            (BooleanOp::Intersect, both),
            (BooleanOp::Subtract, half - both),
        ] {
            for (p, q, o) in [(&a, &b, "ab"), (&b, &a, "ba")] {
                let tag = format!("d {d} {op:?} {o}");
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let Ok(done) = boolean(p, q, op, &mut cx) else {
                    continue;
                };
                let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(
                    found.is_clean(),
                    "{tag}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                for e in done.body.edges() {
                    let rec = e.accuracy().map(|r| r.acc.length().mm());
                    assert!(
                        rec.is_none_or(|mm| mm <= 1e-5),
                        "{tag}: edge {:?} records {rec:?}",
                        e.id()
                    );
                }
                let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
                let v = scx_mass::volume(
                    &done.body,
                    acc,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                assert!((v - w).abs() <= 1e-8, "{tag}: {v} against {w}");
            }
        }
    }
}

/// The uses of `b` whose bound is recorded `Deferred { PcurveEdgeGap }`, the pin's sampled
/// trim gap.
fn seen_gaps(b: &Brep) -> usize {
    use scx_num::cert::{Basis, Owed};
    b.edges()
        .flat_map(|e| e.uses().collect::<Vec<_>>())
        .filter(|u| {
            u.bound().is_some_and(|r| {
                r.basis
                    == Basis::Deferred {
                        owed: Owed::PcurveEdgeGap,
                    }
            })
        })
        .count()
}

/// Row PF4837: the balls 1.778e-5 apart (PF2898) under `Proofs::Sample`. The merged faces'
/// crossing circle stands off its chart pcurves by rounding beside the poles, where the
/// certified search of that gap was four fifths of the union (1.71G against the pin's 0.44G).
/// As the pin raises every trim it sets with "Certify geometry" off
/// (`sampled_trim_raise_distance`), the gap is read at the pin's samples and recorded
/// `Deferred { PcurveEdgeGap }`; under Prove none is. Both modes build the same counts at the
/// closed-form lens, and the Full check, which proves each deferred gap in place, is clean on
/// both.
#[test]
fn balls_a_little_apart_under_sample_read_the_circles_gaps_at_samples() {
    use scx_num::cert::Proofs;
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let d = 1.778e-5;
    let (a, b) = (ball(c, doc), ball(c + Vec3::new(d, 0.0, 0.0), doc));
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        let mut counts = Vec::new();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("{op:?} {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done =
                boolean(&a, &b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
            let body = &done.body;
            let seen = seen_gaps(body);
            if proofs == Proofs::Sample && op != BooleanOp::Subtract {
                assert!(seen > 0, "{tag}: no gap read at samples");
            } else if proofs == Proofs::Prove {
                assert_eq!(seen, 0, "{tag}");
            }
            let plain = Settings::new();
            let mut cx = Cx::new(&doc, &plain, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            within_its_error(&tag, &v, op, d);
            counts.push([
                body.faces().len(),
                body.edges().len(),
                body.vertices().len(),
            ]);
        }
        assert_eq!(counts[0], counts[1], "{op:?}: Prove and Sample counts");
    }
}
