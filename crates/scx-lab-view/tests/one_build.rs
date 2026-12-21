// Written for solidcorex. Apache-2.0.
//! scx builds a case once per input, for the viewer and its comparison alike (lab-one-build-1;
//! t2, zzLA §9): the body shown, its Feature check and the comparison all use that one build,
//! natively and in the browser's workers, with the comparison asked at once or opened later,
//! and nothing is built by a server (the comparison runs in-process: there is none to ask).
//!
//! One test in its own program: the count of builds is the process's.

#![cfg(feature = "pin")]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::time::Duration;

use scx_lab::run::{Scope, builds_made};
use scx_lab::{Mode, Point};
use scx_lab_view::CASES;
use scx_lab_view::job::{Done, Request, Runner, serve, serve_timed_streamed};
use scx_lab_view::pin::{
    Got, Pairing, PinGate, PinRunner, PinStep, ScxBody, ScxKey, ScxSide, local, local_only,
};
use scx_lab_view::wire::{
    Ask, build_text, checked_of, checked_text, compared_of, failed_of, pin_text, shown_of,
    unstaged, untimed,
};

/// Polls `runner` until `want` takes one of its results, 15 minutes at most.
fn until<T>(runner: &mut Runner, mut want: impl FnMut(Done) -> Option<T>) -> T {
    for _ in 0..45_000 {
        for d in runner.poll() {
            if let Some(t) = want(d) {
                return t;
            }
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    panic!("no answer");
}

/// The comparison of ask `ask` from `pins`, 15 minutes at most: whether it compared.
fn compared(pins: &PinRunner, pairing: &mut Pairing, ask: u64) -> Result<(), String> {
    for _ in 0..45_000 {
        for d in pins.poll() {
            assert_eq!(d.seq, ask);
            if let Got::Compared(r) = &d.got {
                let r = r.as_ref().map(|_| ()).map_err(Clone::clone);
                assert!(pairing.take_got(d.seq, d.got));
                return r;
            }
            assert!(pairing.take_got(d.seq, d.got));
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    panic!("no comparison");
}

/// The viewer's native flow for request `seq`: the body shown, its Feature check on the same
/// build, scx's side kept; the comparison asked as soon as the side is in (`later` false) or
/// once the body has been on screen a while (`later`: the comparison opened afterwards).
fn native(seq: u64, later: bool) {
    let (name, script) = CASES[0];
    let (point, mode) = (Point::new(), Mode::Sample);
    let req = Request {
        seq,
        case: 0,
        source: script.into(),
        point: point.clone(),
        mode,
    };
    let mut runner = Runner::new(|| {});
    let pins = PinRunner::new(|| {});
    let mut pairing = Pairing::default();
    runner.start(req.clone());
    until(&mut runner, |d| match d {
        Done::Shown(s) if s.seq == seq => Some(()),
        _ => None,
    });
    runner.check(req, Scope::Feature);
    let (report, body, key) = until(&mut runner, |d| match d {
        Done::Checked {
            seq: s,
            scope: Scope::Feature,
            report,
            body,
            key,
            ..
        } if s == seq => Some((report, body, key)),
        Done::Failed { why, .. } => panic!("{name}: {why}"),
        _ => None,
    });
    // the key as the build captured it: its input's
    let key = key.expect("the build's identity");
    assert_eq!(key, ScxKey::new(script, &point, mode), "{name}");
    let side = ScxSide {
        key,
        report: *report,
        check: Scope::Feature,
        body: body.expect("the check's body"),
    };
    assert!(matches!(side.body, ScxBody::Here(_)), "{name}");
    if later {
        std::thread::sleep(Duration::from_millis(500));
    }
    let ask = pairing.ask(seq);
    pins.ask(ask, name, &script.into(), &point, mode, side, false);
    compared(&pins, &mut pairing, ask).unwrap_or_else(|e| panic!("{name}: {e}"));
}

/// The browser's flow: the build worker posts the body, then its Feature report and body
/// record on the same build; the comparing worker gets them and runs only the pin.
fn browser(seq: u64) -> ScxSide {
    let (name, script) = CASES[0];
    let ask = Ask {
        seq,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    let mut early = Vec::new();
    let answer = serve_timed_streamed(&build_text(&ask), &mut |m| early.push(m));
    assert_eq!(early.len(), 1, "{name}: the body first");
    let (_, shown) = unstaged(untimed(&early[0]).1);
    assert!(shown_of(shown).is_some(), "{name}: {shown:.200}");
    let c = checked_of(untimed(&answer).1).unwrap_or_else(|| panic!("{name}: {answer:.200}"));
    assert_eq!((c.seq, c.scope), (seq, Scope::Feature));
    let side = ScxSide {
        key: c
            .key
            .filter(|k| *k == ScxKey::new(script, &ask.point, ask.mode))
            .expect("the build worker's identity of its build, its input's"),
        report: c.report,
        check: Scope::Feature,
        body: ScxBody::carried(c.body),
    };
    let pin = serve(&pin_text(&ask, &side).unwrap());
    assert!(compared_of(untimed(&pin).1).is_some(), "{name}: {pin:.200}");
    side
}

/// A side carried to the comparing worker for another input than its ask's (t2 1220zzLI):
/// the worker answers the ask's number with why, and runs no kernel.
fn refused_for(side: &ScxSide, ask: &Ask, what: &str) {
    let before = builds_made();
    let answer = serve(&pin_text(ask, side).unwrap());
    let (seq, why) = failed_of(untimed(&answer).1).unwrap_or_else(|| panic!("{answer:.200}"));
    assert_eq!(seq, Some(ask.seq), "{why}");
    assert!(why.contains(what), "{why}");
    assert_eq!(builds_made(), before, "{why}");
}

#[test]
fn scx_builds_each_input_once_with_the_comparison_on() {
    // no server: the comparison is computed here
    assert!(local_only());
    for (seq, later) in [(1, false), (2, true)] {
        let before = builds_made();
        native(seq, later);
        assert_eq!(
            builds_made() - before,
            1,
            "native, comparison later: {later}"
        );
    }
    let before = builds_made();
    let side = browser(3);
    assert_eq!(builds_made() - before, 1, "browser");
    // the browser's side, carried as built, refused for another valid point and another mode
    let (i, _) = CASES
        .iter()
        .enumerate()
        .find(|(_, (n, _))| *n == "box_sphere_cap")
        .unwrap();
    let mut ask = Ask {
        seq: 4,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    ask.mode = Mode::Prove;
    refused_for(&side, &ask, "mode");
    let at = |r: f64| Point::from([("R".to_string(), scx_lab::Value::Num(r))]);
    let side = scx_lab_view::pin::scx_side(CASES[i].1, &at(15.0), Mode::Sample).unwrap();
    let point = at(16.0);
    let ask = Ask {
        seq: 5,
        scope: Scope::Feature,
        case: i,
        mode: Mode::Sample,
        point,
        source: None,
    };
    refused_for(&side, &ask, "parameters");
    // a side is compared only for its own input: another point's is refused, unbuilt
    let (_, script) = CASES[0];
    let mut point = Point::new();
    point.insert("no_such_parameter".into(), scx_lab::Value::Num(1.0));
    let mut side = scx_lab_view::pin::scx_side(script, &Point::new(), Mode::Sample).unwrap();
    let before = builds_made();
    assert!(local(script, &point, Mode::Sample, &side, false).is_err());
    assert!(local(script, &Point::new(), Mode::Prove, &side, false).is_err());
    side.key.rev = "another build".into();
    assert!(local(script, &Point::new(), Mode::Sample, &side, false).is_err());
    assert_eq!(builds_made(), before);
    bodies_lost_are_refused_and_refusals_compared();
}

/// The page's comparison of `side` for request `seq` (script `CASES[0]`), the ask made
/// before the side settles (`later` false) or after: its answer.
fn asked(side: &ScxSide, seq: u64, later: bool) -> Result<(), String> {
    let (name, script) = CASES[0];
    let pins = PinRunner::new(|| {});
    let mut pairing = Pairing::default();
    let mut gate = PinGate::default();
    gate.input(seq);
    let ask = pairing.ask(seq);
    let step = if later {
        assert!(gate.settle(seq, Ok(side.clone())).is_none());
        gate.ask(ask)
    } else {
        assert!(gate.ask(ask).is_none());
        gate.settle(seq, Ok(side.clone()))
    };
    let Some(PinStep::Compare(a, s)) = step else {
        panic!("{name}: the side settled, the ask is compared");
    };
    pins.ask(
        a,
        name,
        &script.into(),
        &Point::new(),
        Mode::Sample,
        *s,
        false,
    );
    compared(&pins, &mut pairing, a)
}

/// A made body lost on the way (its record did not write, or none came) is refused before
/// any kernel runs, in the page and in the comparing worker, never compared as no body; a
/// kernel refusal, reported without a body, still is compared (t2 1221zzMJ).
fn bodies_lost_are_refused_and_refusals_compared() {
    let (_, script) = CASES[0];
    let made = scx_lab_view::pin::scx_side(script, &Point::new(), Mode::Sample).unwrap();
    assert!(made.report.not_made.is_none() && matches!(made.body, ScxBody::Here(_)));
    let ask = Ask {
        seq: 6,
        scope: Scope::Feature,
        case: 0,
        mode: Mode::Sample,
        point: Point::new(),
        source: None,
    };
    // the record that did not write is said so over the wire: the body is lost, not absent
    let wire = checked_text(
        6,
        Scope::Feature,
        &made.report,
        None,
        Some(Err("scx's body did not write: test")),
        Some(&made.key),
    );
    let lost = ScxSide {
        body: ScxBody::carried(checked_of(&wire).unwrap().body),
        ..made.clone()
    };
    assert!(matches!(lost.body, ScxBody::Lost(_)));
    assert!(pin_text(&ask, &lost).is_err());
    // a made report with no body: the comparing worker refuses it, numbered
    let gone = ScxSide {
        body: ScxBody::Not,
        ..made.clone()
    };
    refused_for(&gone, &ask, "did not come");
    let before = builds_made();
    for later in [false, true] {
        for side in [&lost, &gone] {
            let why = asked(side, 7, later).expect_err("a made body missing is refused");
            assert!(why.contains("did not come"), "{why}");
        }
    }
    assert_eq!(builds_made(), before);
    // a kernel refusal, its report made without a body, is compared (the pin runs, scx not)
    let refused = ScxSide {
        report: scx_lab::run::ModeReport {
            not_made: Some(scx_lab::run::NotMade {
                node: 0,
                kind: "refused".into(),
                name: "test_refusal".into(),
                entities: Vec::new(),
            }),
            ..made.report.clone()
        },
        body: ScxBody::Not,
        ..made
    };
    for later in [false, true] {
        asked(&refused, 8, later).unwrap_or_else(|e| panic!("a refusal is compared: {e}"));
    }
    assert_eq!(builds_made(), before);
}
