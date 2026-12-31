// Written for solidcorex. Apache-2.0.
//! #655: a circular trim just outside a cap, and a circular section just past a wall's
//! end. Judge the full check separately from the Boolean and the volume integral.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Finding, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_testkit::bodies::made::{Segment, cylinder};

use crate::sc::{cuboid, frame, mm, p, prism, rod, volume};

const Z: [f64; 3] = [0., 0., 1.];

fn modes(mut run: impl FnMut(Proofs, &mut Cx<'_>)) {
    let doc = Document::default();
    for mode in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(mode);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        run(
            mode,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        );
    }
}

fn joined(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, BooleanOp::Union, cx).unwrap().body
}

fn verify(body: &Brep, expected: f64, pieces: usize, mode: Proofs, cx: &mut Cx<'_>, what: &str) {
    let got = volume(body);
    assert!(
        (got - expected).abs() < 1e-7,
        "{what} {mode:?}: {got} vs {expected}"
    );
    assert_eq!(body.lumps().count(), pieces, "{what} {mode:?}");
    let report = scx_check::check(body, cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what} {mode:?}");
    assert!(
        report.is_clean() && !report.ran_short(),
        "{what} {mode:?}: {report:?}"
    );
    assert!(
        report
            .unchecked
            .iter()
            .all(|(_, owed)| *owed != Owed::CrossPairs),
        "{what} {mode:?}: {report:?}"
    );
    if mode == Proofs::Prove {
        assert!(report.is_proved(), "{what}: {report:?}");
    }
    // A deterministic limit on the whole check, independent of how fast the CI host is.
    assert!(
        report.spent.work < 1 << 20,
        "{what} {mode:?}: {:?}",
        report.spent
    );
}

fn plate(cx: &mut Cx<'_>) -> Brep {
    let block = cuboid([-20., -20., 0.], [20., 20., 10.]);
    let bore = rod([0., 0., -1.], Z, 10., 12.);
    boolean(&block, &bore, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn pin(r: f64) -> Brep {
    let f = frame([0.; 3], Z, [0., 1., 0.]);
    cylinder(&f, mm(r), mm(10.), &Document::default())
        .unwrap()
        .body
}

#[test]
fn pin_clear_of_its_bore_down_to_two_zones() {
    modes(|mode, cx| {
        let plate = plate(cx);
        for gap in [1e-2, 1e-3, 1e-4, 2e-5] {
            let body = joined(&plate, &pin(10. - gap), cx);
            // The ring left empty has area pi times the sum and difference of the radii.
            let expected = 16000. - 10. * PI * gap * (20. - gap);
            verify(&body, expected, 2, mode, cx, &format!("pin {gap}"));
        }
    });
}

#[test]
fn a_rim_inside_the_annulus_still_crosses_the_cap() {
    modes(|mode, cx| {
        // Deliberately assemble overlapping shells. A union would erase the crossing.
        let mut d = plate(cx).into_draft();
        d.append(&pin(10.001)).unwrap();
        let body = d
            .finish(&Document::default())
            .map_err(|e| e.cause)
            .unwrap()
            .0;
        let r = scx_check::check(&body, cx, Scope::Full).unwrap();
        assert!(
            r.list
                .iter()
                .any(|f| matches!(f, Finding::FacesCross { witness, .. }
            if witness.z.abs().min((witness.z - 10.).abs()) < 1e-5)),
            "{mode:?}: {r:?}"
        );
    });
}

fn web(h: f64) -> Brep {
    let (a, b, c, d) = (p(12., -9.), p(28., -9.), p(28., 9.), p(12., 9.));
    let arc = |o, x, y| Segment::arc(o, x, y, Sense::Reversed);
    prism(
        vec![
            arc(p(20., -15.), a, b),
            arc(p(40., 0.), b, c),
            arc(p(20., 15.), c, d),
            arc(p(0., 0.), d, a),
        ],
        vec![],
        &Frame::WORLD,
        10. - h,
        10.,
    )
}

#[test]
fn a_web_on_either_or_both_posts_down_to_five_zones() {
    // Rectangle 16 by 18 less the four circular segments, each r² (angle - sin angle) / 2.
    let segment = |r: f64, half_chord: f64| {
        let angle = 2. * fmath::asin(half_chord / r);
        0.5 * r * r * (angle - fmath::sin(angle))
    };
    let area = 16. * 18. - 2. * (segment(15., 9.) + segment(10., 8.));
    let post = 2250. * PI;
    modes(|mode, cx| {
        let a = rod([0.; 3], Z, 15., 10.);
        for h in [1., 0.1, 0.01, 0.003, 0.001, 0.0003, 0.0001, 0.00005] {
            let b = rod([40., 0., 10. - h], Z, 15., 10.);
            let w = web(h);
            assert!((volume(&w) - area * h).abs() < 1e-9, "web {h}");
            let left = joined(&a, &w, cx);
            let right = joined(&b, &w, cx);
            let both = joined(&left, &b, cx);
            let reverse = joined(&w, &a, cx);
            let swapped = joined(&b, &reverse, cx);
            for (name, body, posts) in [
                ("lower", &left, 1.),
                ("upper", &right, 1.),
                ("both", &both, 2.),
                ("swapped", &swapped, 2.),
            ] {
                verify(
                    body,
                    posts * post + area * h,
                    1,
                    mode,
                    cx,
                    &format!("{name} h={h}"),
                );
            }
        }
    });
}

/// `a` and `b` as one body of two shells, neither cut by the other.
fn beside(a: &Brep, b: &Brep) -> Brep {
    let mut d = a.clone().into_draft();
    d.append(b).unwrap();
    let done = d.finish(&Document::default());
    done.map_err(|e| e.cause).unwrap().0
}

/// The web beside the first post alone, its arc there `cut` inside the post's wall.
fn web_into_post(h: f64, cut: f64) -> Brep {
    let r = 15. - cut;
    let x = (r * r - 81.).sqrt();
    let (a, b, c, d) = (p(x, -9.), p(28., -9.), p(28., 9.), p(x, 9.));
    let arc = Segment::arc(p(0., 0.), d, a, Sense::Reversed);
    let sides = [(a, b), (b, c), (c, d)].map(|(s, t)| Segment::line(s, t));
    prism(
        sides.into_iter().chain([arc]).collect(),
        vec![],
        &Frame::WORLD,
        10. - h,
        10.,
    )
}

#[test]
fn a_pin_or_a_web_that_reaches_the_other_wall_is_never_clean() {
    modes(|mode, cx| {
        let plate = plate(cx);
        let post = rod([0.; 3], Z, 15., 10.);
        for deep in [0., 1e-5, 1.5e-5, 2e-5, 5e-5, 1e-4, 1e-3] {
            let pin = pin(10. + deep);
            let webs = [1., 0.001, 0.00005].map(|h| web_into_post(h, deep));
            let pairs = webs.iter().map(|w| (&post, w)).chain([(&plate, &pin)]);
            for (a, b) in pairs {
                for (a, b) in [(a, b), (b, a)] {
                    let r = scx_check::check(&beside(a, b), cx, Scope::Full).unwrap();
                    assert!(!r.is_clean(), "{mode:?} {deep}: {r:?}");
                    assert!(
                        r.list.iter().any(|f| matches!(
                            f,
                            Finding::ShellsTouch { .. } | Finding::FacesCross { .. }
                        )),
                        "{mode:?} {deep}: {r:?}"
                    );
                }
            }
        }
    });
}

/// A pin with a nominal play of 1e-5, at home and 1e5 out, where a coordinate holds 1.5e-11. The stored radii, 10 and
/// 10 - 1e-5, give a gap about 3.79e-16 below the resolution, less than their own rounding: that is exactly the
/// resolution, and the two stand apart (D190). Sample says so; Prove says so or leaves it open, and names no touch.
/// A play thinner by more than the rounding is a touch, named in both: 1e-12 less at home, 1e-8 less out there.
#[test]
fn a_pin_with_the_resolution_of_play_stands_apart_and_one_with_less_touches() {
    modes(|mode, cx| {
        for (o, less) in [
            ([0.; 3], 0.),
            ([0.; 3], 1e-12),
            ([1e5, -1e5, 1e5], 0.),
            ([1e5, -1e5, 1e5], 1e-8),
        ] {
            let at = |dz: f64| frame([o[0], o[1], o[2] + dz], Z, [1., 0., 0.]);
            let doc = Document::default();
            let rod = |dz, r, h| cylinder(&at(dz), mm(r), mm(h), &doc).unwrap().body;
            let block = cuboid(
                [o[0] - 20., o[1] - 20., o[2]],
                [o[0] + 20., o[1] + 20., o[2] + 10.],
            );
            let plate = boolean(&block, &rod(-1., 10., 12.), BooleanOp::Subtract, cx);
            let (plate, pin) = (plate.unwrap().body, rod(0., 10. - 1e-5 + less, 10.));
            for (a, b) in [(&plate, &pin), (&pin, &plate)] {
                let r = scx_check::check(&beside(a, b), cx, Scope::Full).unwrap();
                let touches = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
                assert!(
                    if less > 0. {
                        r.list.iter().any(touches)
                    } else {
                        r.list.is_empty() && (r.is_clean() || mode == Proofs::Prove)
                    },
                    "{mode:?} {o:?} {less:e}: {r:?}"
                );
            }
        }
    });
}
