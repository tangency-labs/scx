// Written for solidcorex. Apache-2.0.
//! The solidcore side computed in-process (PF5889, the `pin` feature): with no server and no
//! scx-lab-pin program, a published case's comparison comes from the viewer itself, natively
//! on the runner's thread and in the browser's worker (whose work, `job::serve`, is run here
//! natively), as the same JSON line scx-lab-pin prints (scx-lab-pin's tests/local.rs holds its
//! library's line to its program's).

#![cfg(feature = "pin")]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::time::Duration;

use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_view::CASES;
use scx_lab_view::job::{serve, serve_timed, serve_timed_streamed};
use scx_lab_view::pin::{
    Got, Pairing, PinRunner, ScxBody, ScxSide, body_of, local_line, local_only, rows, scx_side,
    side_of, timing_of,
};
use scx_lab_view::wire::{Ask, compared_of, pin_body_of, pin_text, untimed};

/// The published cases solidcore refuses at the values they open with: it does not thicken a sheet
/// with an edge of three or more faces (PF7243). It builds a body for every other case.
const NO_PIN_BODY: [&str; 2] = ["thicken_crossed_ribs", "thicken_floor_with_rib"];

/// Natively the viewer computes the solidcore side itself: no server is asked (none is
/// running here), and the answer is the comparison of the published case, with its time. The
/// pin's body comes first, before the comparison (lab-pin-early-1), and the comparison shown
/// draws it, its edges marked.
#[test]
fn a_published_case_is_compared_in_process_with_no_server() {
    assert!(local_only());
    let runner = PinRunner::new(|| {});
    let mut pairing = Pairing::default();
    for (i, (name, script)) in CASES.iter().enumerate() {
        let seq = i as u64 + 1;
        let want = local_line(script, &Point::new(), Mode::Sample, false).unwrap();
        let ask = pairing.ask(seq);
        // scx's side as the viewer builds it, once: the comparison runs only the pin
        let scx = scx_side(script, &Point::new(), Mode::Sample).unwrap();
        runner.ask(
            ask,
            name,
            &(*script).into(),
            &Point::new(),
            Mode::Sample,
            scx,
            false,
        );
        // at most 15 minutes, in 20 ms waits
        let mut waits = 0;
        let mut bodies = 0;
        'answer: loop {
            for d in runner.poll() {
                assert_eq!(d.seq, ask, "{name}");
                match d.got {
                    Got::Body(_) => {
                        bodies += 1;
                        assert!(pairing.waiting(), "{name}: the body after the comparison");
                        assert!(pairing.take_got(d.seq, d.got), "{name}");
                    }
                    Got::Compared(_) => {
                        assert!(pairing.take_got(d.seq, d.got), "{name}");
                        break 'answer;
                    }
                }
            }
            waits += 1;
            assert!(waits < 45_000, "{name}: no answer");
            std::thread::sleep(Duration::from_millis(20));
        }
        assert_eq!(bodies, 1, "{name}: one pin body, before the comparison");
        let body = pairing.body(seq).unwrap();
        let got = pairing
            .side(seq, Some(seq))
            .unwrap_or_else(|| panic!("{name}: {:?}", pairing.error(seq)));
        assert!(got.body_apart, "{name}");
        // the body drawn early is the comparison's, its outcome the pin's
        assert_eq!(body.pin.outcome, got.pin.outcome, "{name}");
        assert_eq!(
            body.scene.as_ref().map(|s| s.faces.len()).ok(),
            got.scene.as_ref().map(|s| s.faces.len()).ok(),
            "{name}"
        );
        let expected = side_of(&want).unwrap();
        // the same marks as the comparison carrying the body
        let marks = |s: &scx_lab_view::pin::Side| {
            s.scene.as_ref().map_or_else(
                |_| Vec::new(),
                |s| s.edges.iter().map(|e| (e.differs, e.unresolved)).collect(),
            )
        };
        assert_eq!(marks(got), marks(&expected), "{name}");
        assert_eq!(rows(got), rows(&expected), "{name}");
        assert_eq!(got.standing, expected.standing, "{name}");
        assert_eq!(got.check.as_deref(), Some("feature"), "{name}");
        let refused = got.scene.as_ref().err().map(String::as_str);
        let none = NO_PIN_BODY.contains(name).then_some("the pin made no body");
        assert_eq!(refused, none, "{name}");
        // the in-process pin runs as the mode does (PF5984): Sample, "Certify geometry" off
        assert_eq!(got.view.certified, Some(false), "{name}");
        // the solidcore view's Full source comes from the in-process route too (PF5920)
        assert_eq!(
            got.view.full.is_ok(),
            none.is_none(),
            "{name}: {:?}",
            got.view.full.as_ref().err()
        );
        assert!(got.took.is_some_and(|t| t > 0.0), "{name}: no time");
        assert!(
            got.timing
                .iter()
                .any(|(k, t)| k == "pin_build_s" && *t > 0.0),
            "{name}: {:?}",
            got.timing
        );
    }
}

/// scx's side as the browser hands it to the comparing worker: built once (in another
/// worker) and carried as its body's record.
fn worker_side(script: &str, mode: Mode) -> ScxSide {
    let mut s = scx_side(script, &Point::new(), mode).unwrap();
    s.body = s
        .body
        .record()
        .unwrap()
        .map_or(ScxBody::Not, ScxBody::Record);
    s
}

/// The browser's comparing worker answers a comparison ask, scx's side carried with it as a
/// report and a body record (lab-one-build-1), with the same line, numbered as asked, and its
/// timed answer carries the seconds apart from the line: the pin's stages and the
/// comparison's, never scx's (the viewer timed its one build).
#[test]
fn the_workers_comparison_is_the_viewers_line() {
    let (name, script) = CASES[0];
    let ask = Ask {
        seq: 7,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Prove,
        point: Point::new(),
        source: None,
    };
    let want = local_line(script, &Point::new(), Mode::Prove, false).unwrap();
    let message = pin_text(&ask, &worker_side(script, Mode::Prove)).unwrap();
    let answer = serve(&message);
    let (seq, line, timing) =
        compared_of(&answer).unwrap_or_else(|| panic!("{name}: {answer:.200}"));
    assert_eq!(seq, 7);
    // the line is the program's, to the byte; the timings come apart from it
    assert_eq!(line, want, "{name}");
    // the page's worker runs the pin certified for Prove (PF5984)
    assert_eq!(side_of(line).unwrap().view.certified, Some(true), "{name}");
    let stages: Vec<String> = timing_of(timing).into_iter().map(|(k, _)| k).collect();
    for k in ["scx_build_s", "scx_measure_s", "scx_check_s"] {
        assert!(!stages.iter().any(|s| s == k), "{name}: {k} in {timing}");
    }
    for k in [
        "pin_build_s",
        "pin_check_s",
        "pin_measure_s",
        "pin_record_s",
        "compare_s",
    ] {
        assert!(stages.iter().any(|s| s == k), "{name}: no {k} in {timing}");
    }
    let timed = serve_timed(&message);
    let (took, rest) = untimed(&timed);
    assert!(took.is_some_and(|t| t > 0.0), "{name}");
    let (_, line, _) = compared_of(rest).unwrap();
    assert_eq!(line, want, "{name}");
    // the page's worker posts the pin's body first, timed, then the comparison without it
    // (lab-pin-early-1)
    let mut early = Vec::new();
    let timed = serve_timed_streamed(&message, &mut |m| early.push(m));
    assert_eq!(early.len(), 1, "{name}");
    let (body_took, body) = untimed(&early[0]);
    let (seq, body) = pin_body_of(body).unwrap_or_else(|| panic!("{name}: {:.200}", early[0]));
    assert_eq!(seq, 7);
    let body = body_of(body).unwrap();
    assert!(body.scene.is_ok() && body.view.full.is_ok(), "{name}");
    let (took, rest) = untimed(&timed);
    assert!(
        body_took.zip(took).is_some_and(|(b, t)| 0.0 < b && b <= t),
        "{name}"
    );
    let (_, line, _) = compared_of(rest).unwrap();
    let apart = side_of(line).unwrap();
    assert!(apart.body_apart && !line.contains("pin_mesh"), "{name}");
    assert_eq!(rows(&apart), rows(&side_of(&want).unwrap()), "{name}");
}

/// A comparison ask for a case the worker does not have, or a script it refuses, is answered
/// as a failure with the ask's number (the page never waits on it).
#[test]
fn a_comparison_the_worker_cannot_run_fails_with_its_number() {
    let ask = Ask {
        seq: 3,
        scope: Scope::Feature,
        case: usize::MAX,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    let answer = serve(&pin_text(&ask, &worker_side(CASES[0].1, Mode::Sample)).unwrap());
    assert_eq!(
        scx_lab_view::wire::failed_of(&answer),
        Some((Some(3), "no such case".to_string()))
    );
    assert!(local_line("not a script (", &Point::new(), Mode::Sample, false).is_err());
}

/// Row PF5972: the worker compares the script the ask carries, not the bundled case of its
/// index. An edit to a bundled case (here its script replaced by another case's) is answered
/// with that script's line, which differs from the bundled case's; a script under a name the
/// worker does not bundle (no index) is compared too.
#[test]
fn the_worker_compares_the_edited_script_it_is_sent() {
    let [(bundled_name, bundled), (_, other), ..] = CASES else {
        panic!("two bundled cases needed");
    };
    let edited = format!("{other}\n// edited\n");
    let want = local_line(&edited, &Point::new(), Mode::Sample, false).unwrap();
    let bundled_line = local_line(bundled, &Point::new(), Mode::Sample, false).unwrap();
    assert_ne!(want, bundled_line, "{bundled_name}");
    let scx = worker_side(&edited, Mode::Sample);
    for (seq, case) in [(11, 0), (12, usize::MAX)] {
        let ask = Ask {
            seq,
            scope: Scope::Feature,
            case,
            mode: Mode::Sample,
            point: Point::new(),
            source: Some(edited.clone()),
        };
        let answer = serve(&pin_text(&ask, &scx).unwrap());
        let (got_seq, line, _) =
            compared_of(&answer).unwrap_or_else(|| panic!("case {case}: {answer:.200}"));
        assert_eq!(got_seq, seq);
        assert_eq!(line, want, "case {case}");
    }
}

/// The page's worker runs the pin as the ask's mode does (PF5984): Sample, with "Certify
/// geometry" off, and says so with the faces it left unproved.
#[test]
fn the_worker_runs_the_pin_uncertified_for_sample() {
    let (name, _) = CASES[0];
    let ask = Ask {
        seq: 5,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    let answer = serve(&pin_text(&ask, &worker_side(CASES[0].1, Mode::Sample)).unwrap());
    let (_, line, _) = compared_of(&answer).unwrap_or_else(|| panic!("{name}: {answer:.200}"));
    let side = side_of(line).unwrap();
    assert_eq!(side.view.certified, Some(false), "{name}");
    assert!(side.view.certify_line().contains("uncertified"), "{name}");
}
