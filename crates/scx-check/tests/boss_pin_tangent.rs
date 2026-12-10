// Written for solidcorex. Apache-2.0.
//! Row `PF2747`: `check` (`Scope::Full`) on two plate-boss-pin cuts whose pin's side runs
//! tangent to the boss's top along a ruling, so the crossing of the two is a traced branch of
//! tens of thousands of knots whose certificate claims more than the allowance. Their
//! records are the cut bodies as the boolean built them (on the FZ1-1 tip), read directly
//! so that the test does not depend on the boolean. Before the row the check did not
//! finish: Bezier segments of the branch's edge cost `O(n^2)` a bound, and the crossing
//! search cut pieces no cut could decide toward [`PIECES`]. Each check is held to a time
//! bound by a stop flag set from a timer thread, so a hang fails rather than stalls.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::mpsc;
use std::time::Duration;

use scx_brep::FaceId;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{CheckError, Findings, Scope, Undecided, Why};
use scx_num::budget::Stop;

fn read(bytes: &[u8]) -> Brep {
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The boss/pin crossing, faces 10 and 19, held open at the allowance and nothing found.
fn held_open(f: &Findings) {
    assert!(f.list.is_empty(), "{:?}", f.list);
    let (a, b) = (FaceId::from_raw(10), FaceId::from_raw(19));
    assert!(
        f.undecided.iter().any(|u| matches!(
            u,
            Undecided::FacesCross { a: x, b: y, why: Why::AtAllowance, .. } if (*x, *y) == (a, b)
        )),
        "{:?}",
        f.undecided
    );
}

/// `check` on `b` with `Scope::Full`, stopped once `bound` passes: past it the check ends
/// `Cancelled`.
fn bounded(b: &Brep, bound: Duration) -> Result<Findings, CheckError> {
    let stop = Stop::new();
    let (done, wait) = mpsc::channel::<()>();
    std::thread::scope(|s| {
        let stop = &stop;
        s.spawn(move || {
            if wait.recv_timeout(bound).is_err() {
                stop.set();
            }
        });
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new();
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let found = scx_check::check(b, &mut cx, Scope::Full);
        let _ = done.send(());
        found
    })
}

/// Case A, SolidCraft's: the boss's seam turned, the pin's 8e-6 mm into the plate's flap,
/// its seam at 1.5695314 rad. The boss/pin crossing (faces 10 and 19) is held open at the
/// allowance: its certificate claims 2.1e-5 against an allowance of 1e-5.
#[test]
fn a_pin_tangent_to_a_turned_boss_finishes_open_at_the_allowance() {
    let b = read(include_bytes!("data/pf2747_a.scxr"));
    // 11 s on the build machine.
    let found = bounded(&b, Duration::from_secs(240));
    let f = found.unwrap();
    held_open(&f);
}

/// Case B: the boss's seam along `+x`, the pin 5e-5 mm into the flap, its seam 1e-4 rad past
/// the top ruling. It finishes, but in 6 minutes: its branch's pieces are set aside only
/// once cut fine enough to lie within `claim - allowed` of both faces' boundaries, and each
/// long piece's edge distance reads every span of a 27 953-knot edge.
#[test]
#[ignore = "6 minutes: the edge distances of a 27 953-knot branch's long pieces (PF2747)"]
fn a_pin_tangent_to_a_boss_past_its_seam_finishes_open_at_the_allowance() {
    let b = read(include_bytes!("data/pf2747_b.scxr"));
    let found = bounded(&b, Duration::from_secs(900));
    let f = found.unwrap();
    held_open(&f);
}
