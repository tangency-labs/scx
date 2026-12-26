// Written for solidcorex. Apache-2.0.
//! A torus less an upright prism through its tube, every edge of the hole rounded (row
//! `PF7282`): the uprights are concave, the cut curves convex, the floor bends both ways, and
//! the hole's plan sets how much of each cut curve the uprights' rounds leave.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::fmath;
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc::{arc, cut, extrude_in, frame, line, mm, rect, vol, with_cx};

/// The torus (major 20, minor 5, about z) less the prism over `plan`, its axis leaning `lean`
/// (a sine) from z toward x.
fn holed(plan: Vec<Segment>, lean: f64) -> Brep {
    let torus = with_cx(|cx| {
        // its seams on the side away from the hole
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
        scx_make::torus(&f, mm(20.0), mm(5.0), cx).unwrap().body
    });
    let up = (1.0 - lean * lean).sqrt();
    let f = frame([0.0; 3], [lean, 0.0, up], [up, 0.0, -lean]);
    cut(&torus, &extrude_in(&f, plan, Vec::new(), -10.0, 10.0))
}

/// The quarter disc of radius 3 with its corner at `(20.5, -1.5)`, arms along x and y.
fn quarter() -> Vec<Segment> {
    let [x, y] = [20.5, -1.5];
    vec![
        line([x, y], [x + 3.0, y]),
        arc([x, y], 3.0, 0.0, FRAC_PI_2),
        line([x, y + 3.0], [x, y]),
    ]
}

/// The disc of radius 3 about `(20.3, 0)` less its part more than 2.6 toward the axis.
fn most_of_a_disc() -> Vec<Segment> {
    let turn = PI - fmath::acos(2.6 / 3.0);
    let y = (9.0_f64 - 2.6 * 2.6).sqrt();
    vec![
        arc([20.3, 0.0], 3.0, -turn, 2.0 * turn),
        line([17.7, y], [17.7, -y]),
    ]
}

/// The hole's cut curves and its uprights.
fn edges(b: &Brep) -> [Vec<EdgeId>; 2] {
    let on = |n: usize| {
        b.edges()
            .filter(|e| {
                let walls = e
                    .fins()
                    .filter(|f| !matches!(b.face(f.face).unwrap().surface(), Surface::Torus(_)));
                walls.count() == n
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    [on(1), on(2)]
}

/// The curves of `b` rounded `r` and the uprights `k` in one blend, geometry promotion off, on
/// `b` or on its NURBS twin: the body, checked clean, or the refusal.
fn rounded(b: &Brep, nets: bool, proofs: Proofs, [r, k]: [f64; 2]) -> Result<Brep, InsertError> {
    let [curves, uprights] = edges(b);
    let twin = nets.then(|| scx_bodyq::nurbs_twin(b, &[]).unwrap().body);
    let on = twin.as_ref().unwrap_or(b);
    let ask = |edges: Vec<EdgeId>, size: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(size)),
        section: scx_surface::blend::Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [ask(curves, r), ask(uprights, k)];
    let out = scx_blend::blend_with(on, &asks, &scx_blend::BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(report.is_clean(), "{r} {k}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{r} {k}");
    Ok(out)
}

/// Each hole's twin, its curves rounded 0.5, against the rolled ball's volume. The truth is an
/// integral apart from the kernel: `2 z dx dy` over the torus outside the ball's contact and over
/// the band of arcs between its two contacts (Gauss-Legendre, 48 and 96 points agreeing to 1e-6
/// on the disc and 1e-9 on the others; the same integral gives `torus_box_corner`'s truths). On
/// the quarter disc the two setbacks at an upright of the arc differ and the arc's run turns
/// back; on the disc the run curls round toward the corner it left. The one pass gave the quarter
/// disc 9811.692948 on the analytic body, with a clean check; the pin gives 9811.936445.
#[test]
fn a_hole_s_twin_is_the_rolling_ball_s() {
    for (what, plan, k, truth) in [
        ("quarter", quarter(), 1.0, 9_812.236_741_429),
        ("disc", most_of_a_disc(), 0.5, 9_601.831_491_810),
        ("disc", most_of_a_disc(), 1.0, 9_601.969_088_218),
        (
            "rectangle",
            rect([20.4, -2.5], [22.8, 2.5]),
            1.0,
            9_761.804_977_622,
        ),
    ] {
        let b = holed(plan, 0.0);
        let v = vol(&rounded(&b, true, Proofs::Sample, [0.5, k])
            .map_err(|e| format!("{what} {k}: {e:?}"))
            .unwrap());
        assert!(
            (v - truth).abs() < 1e-8 * truth,
            "{what} {k}: {v} against {truth}"
        );
    }
}

/// The box of `torus_box_corner` leaning 0.02 (a sine): its uprights lean on the floor, and each
/// one's two rails end at unlike stations. The two modes and forms agree with the pin's nets
/// (7543.105628 and 7578.078934) to 1e-8 of them; main's analytic bodies are the same, and its
/// nets were refused `trace_roll_on`.
#[test]
fn a_leaning_box_s_corners_are_rolled_in_either_form() {
    let b = holed(rect([-16.0, -16.0], [16.0, 16.0]), 0.02);
    for (r, pin) in [(1.0, 7_543.105_627_610), (0.5, 7_578.078_933_900)] {
        for (nets, proofs) in [
            (false, Proofs::Sample),
            (true, Proofs::Sample),
            (false, Proofs::Prove),
        ] {
            let v = vol(&rounded(&b, nets, proofs, [r, r]).unwrap());
            assert!(
                (v - pin).abs() < 1e-8 * pin,
                "{r} {nets} {proofs:?}: {v} against {pin}"
            );
        }
    }
}

/// The holes on the analytic body against the same truths. The first pass's cut curve has a knot
/// `3e-13` from the vertex the second pass's spine joins at: the net had a span that long, an
/// inner pole of the disc's four faces beside the arc wall, and the quarter disc was refused;
/// under Prove it was still refused (a rail step not enclosed) until a link's spine dropped such
/// a knot at its edge's end (row `PF7288`), and is now within 1e-9 of the truth.
/// The one pass gave 9601.829151, 9601.964626 and 9811.692948, each with a clean check; the pin
/// gives the quarter disc 9811.936454.
#[test]
fn a_hole_whose_cut_curve_has_a_knot_at_the_corner_is_clean() {
    use Proofs::{Prove, Sample};
    for (what, plan, k, truth, modes) in [
        (
            "disc",
            most_of_a_disc(),
            0.5,
            9_601.831_491_810,
            &[Sample, Prove][..],
        ),
        (
            "disc",
            most_of_a_disc(),
            1.0,
            9_601.969_088_218,
            &[Sample, Prove],
        ),
        (
            "quarter",
            quarter(),
            1.0,
            9_812.236_741_429,
            &[Sample, Prove],
        ),
    ] {
        let b = holed(plan, 0.0);
        for &proofs in modes {
            let v = vol(&rounded(&b, false, proofs, [0.5, k]).unwrap());
            assert!(
                (v - truth).abs() < 1e-8 * truth,
                "{what} {k} {proofs:?}: {v} against {truth}"
            );
        }
    }
}

/// Under Prove the quarter disc's NURBS twin is refused by name (a rail step not enclosed at a
/// knot line), never built off the ball's volume. When it builds, its volume is the truth above.
#[test]
fn the_quarter_disc_s_twin_is_refused_by_name_proving() {
    let e = rounded(&holed(quarter(), 0.0), true, Proofs::Prove, [0.5, 1.0]).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::Plan(scx_blend::PlanError::Trace {
                cause: scx_blend::TraceError::Rail { .. },
                ..
            })
        ),
        "{e:?}"
    );
}

/// What the traces the choice was read off owe stays on the result, though both passes trace
/// again: noted on the body where they are sampled, a net's. On the analytic body the odd
/// rounds are the closed form, whose crossings owe nothing in either mode, so nothing of them
/// is noted. The nets' `ExitSamples` is the choice's own: neither pass's body has it.
#[test]
fn a_sampled_choice_is_noted_on_the_body() {
    let b = holed(rect([-16.0, -16.0], [16.0, 16.0]), 0.0);
    let notes = |nets, proofs| {
        let out = rounded(&b, nets, proofs, [1.0, 1.0]).unwrap();
        [Owed::SampledTrace, Owed::ExitSamples, Owed::LeaveCross]
            .map(|owed| out.noted().contains(&Basis::Decided { owed }))
    };
    assert_eq!(notes(true, Proofs::Sample), [true; 3]);
    assert!(!notes(false, Proofs::Sample)[2]);
    assert_eq!(notes(false, Proofs::Prove), [false; 3]);
}

/// Uprights whose rounds leave no room on a cut curve between them are refused as too large, in
/// both forms and modes, never handed to the one pass: just past `3 sqrt(2) - 3`, where the arc's
/// round and the corner's meet on the quarter disc's arms, and past half the rectangle's width.
/// Those two are where the room ends (the pin names the first), but the blend is refused at them
/// too, with the odd uprights at their 0.5 or in ratio (a rail finds no crossing; 1.04 and 1.0
/// build), so neither is named (row PF7080): once they build, this names them.
#[test]
fn uprights_that_leave_a_curve_no_room_are_refused_with_no_size_that_is_refused_too() {
    for (plan, k, room) in [
        (quarter(), 1.2427, 3.0 * 2.0_f64.sqrt() - 3.0),
        (rect([20.4, -2.5], [22.8, 2.5]), 1.3, 1.2),
    ] {
        let b = holed(plan, 0.0);
        for (nets, proofs) in [
            (false, Proofs::Sample),
            (true, Proofs::Sample),
            (false, Proofs::Prove),
        ] {
            let e = rounded(&b, nets, proofs, [0.5, k]).unwrap_err();
            let InsertError::TooLarge { fits, .. } = e else {
                panic!("{k} {nets} {proofs:?}: {e:?}");
            };
            assert!(fits.abs() < 1e-12, "{k} {nets} {proofs:?}: {fits}");
            let under = room - 1e-3;
            for odd in [0.5, 0.5 * under / k] {
                let at = rounded(&b, nets, proofs, [odd, under]);
                assert!(at.is_err(), "{under} {odd} {nets} {proofs:?} builds");
            }
        }
    }
}
