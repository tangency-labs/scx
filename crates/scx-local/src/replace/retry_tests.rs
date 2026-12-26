// Written for solidcorex. Apache-2.0.
//! Row PF6291 (t2's review 1221zzRU): a section's short charge (its trace or its Sample
//! refit running out of budget) is the replacement's exhaustion. It is not a refusal for the
//! turned-seam retry ([`seams_turned_clear`]) to try again on a fresh budget, and a retry
//! already running passes it on instead of the first refusal.
//!
//! [`enter`] is the test's hook at the start of each run of [`replace_core`]: it counts the
//! runs, and in a run the test names it charges that run's budget past its limit and returns
//! the section's error [`section_error`] makes of it, as [`Work::traced`] does for a refit
//! that runs out (no replacement fixture reaches the refit with a limit that can be cut
//! short in one place; the injection is at the same boundary).

use super::*;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Document, FaceId};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Cylinder;
use std::sync::{Mutex, PoisonError};

/// The call (its stop, by address) whose runs of [`replace_core`] are counted, how the section
/// fails in its first run and in its second, and the runs made so far: one call's own, so the
/// tests running beside it read as they are.
static ARMED: Mutex<Option<Armed>> = Mutex::new(None);
/// Held for a whole armed call: one at a time.
static ONE: Mutex<()> = Mutex::new(());

#[derive(Clone, Copy, Debug)]
struct Armed {
    stop: usize,
    forced: [Option<Forced>; 2],
    runs: u32,
    /// Whether the call is stopped as its rim scan reads its first rim ([`scanning`]).
    halt: bool,
    /// The units its budget had used by then.
    scan: Option<u64>,
}

/// How the forced run's section fails.
#[derive(Clone, Copy, Debug)]
enum Forced {
    /// A short charge: the budget runs out.
    Short,
    /// A geometric refusal: a span not certified.
    Uncertified,
}

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop) as usize
}

/// The hook at the start of each run of [`replace_core`].
pub(super) fn enter(body: &Brep, budget: &mut Budget, stop: &Stop) -> Option<LocalError> {
    let how = {
        let mut armed = ARMED.lock().ok()?;
        let a = armed.as_mut().filter(|a| a.stop == key(stop))?;
        let run = a.runs as usize;
        a.runs += 1;
        a.forced.get(run).copied().flatten()?
    };
    let edge = body.edges().next()?;
    let cause = match how {
        Forced::Short => {
            SsiError::Budget(budget.charge(budget.remaining().saturating_add(1)).err()?)
        }
        Forced::Uncertified => SsiError::Uncertified {
            at: body.vertex(edge.ends()[0])?.point(),
        },
    };
    Some(section_error(edge.id(), cause))
}

/// The hook at the start of each rim [`crate::seams`]' scan reads, after the scan's own
/// counting.
pub(crate) fn scanning(budget: &Budget, stop: &Stop) {
    let Ok(mut armed) = ARMED.lock() else { return };
    let Some(a) = armed.as_mut().filter(|a| a.stop == key(stop)) else {
        return;
    };
    a.scan.get_or_insert_with(|| budget.used());
    if a.halt {
        stop.set();
    }
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A cylinder of radius `r`, `h` high on `z0` about +Z, centred at `c`, its seam at x.
fn cylinder(c: [f64; 2], z0: f64, r: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &f,
        mm(r),
        mm(h),
        &mut scx_brep::op::PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The PF610 fixture (`tests/replace.rs`): the cylinder r 10, 50 high, notched 9 degrees from
/// its seam by a cylinder r 1.2 through the rim, and every wall offset in by 1 (r 10 to 9,
/// the notch's r 1.2 to 2.2). It builds on its first run (row PF9303), and on the turned-seam
/// retry's where the first is refused.
fn notched_and_offset() -> (Brep, Vec<(FaceId, Surface)>) {
    let a = 9.0_f64.to_radians();
    let notch = cylinder(
        [10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a)],
        40.0,
        1.2,
        10.0,
    );
    let d = Document::default();
    let body = scx_boolean::boolean(
        &cylinder([0.0; 2], 0.0, 10.0, 50.0),
        &notch,
        scx_boolean::BooleanOp::Subtract,
        &mut scx_brep::op::PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let mut with = Vec::new();
    for f in body.faces() {
        if let Surface::Cylinder(c) = f.surface() {
            let to = if (c.radius().mm() - 10.0).abs() < 1e-9 {
                9.0
            } else {
                2.2
            };
            with.push((
                f.id(),
                Surface::Cylinder(Cylinder::new(*c.frame(), mm(to), Sense::Forward).unwrap()),
            ));
        }
    }
    (body, with)
}

/// The replacement with `forced` set, and the runs of [`replace_core`] it made.
fn run(
    body: &Brep,
    with: &[(FaceId, Surface)],
    forced: [Option<Forced>; 2],
) -> (Result<Done<Replaced>, LocalError>, u32) {
    // a limit well past the work, so a run's budget can be charged past it
    let (made, armed) = armed(body, with, 1 << 40, forced, false);
    (made, armed.runs)
}

/// The replacement under a budget of `limit`, and what its hooks saw.
fn armed(
    body: &Brep,
    with: &[(FaceId, Surface)],
    limit: u64,
    forced: [Option<Forced>; 2],
    halt: bool,
) -> (Result<Done<Replaced>, LocalError>, Armed) {
    let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
    let d = Document::default();
    let settings = Settings::new().with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    *ARMED.lock().unwrap() = Some(Armed {
        stop: key(&stop),
        forced,
        runs: 0,
        halt,
        scan: None,
    });
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = replace_faces(body, with, &mut cx);
    let armed = ARMED.lock().unwrap().take().unwrap();
    (made, armed)
}

/// A short charge in the first run is the call's exhaustion at once: no second run on a
/// fresh budget. One in the turned-seam retry's run is exhaustion too, not the first run's
/// refusal. A section refused for its geometry is still retried, and builds.
#[test]
fn a_short_section_charge_is_exhausted_and_never_tried_again() {
    let (body, with) = notched_and_offset();
    let (built, runs) = run(&body, &with, [None; 2]);
    built.unwrap_or_else(|e| panic!("the notch at 9 degrees: {e:?}"));
    assert_eq!(runs, 1, "built with the seam where it was");

    let (refused, runs) = run(&body, &with, [Some(Forced::Uncertified), None]);
    refused.unwrap_or_else(|e| panic!("an uncertified first section, retried: {e:?}"));
    assert_eq!(runs, 2, "the seam's retry ran");

    let (first, runs) = run(&body, &with, [Some(Forced::Short), None]);
    let e = first.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert_eq!(runs, 1, "no second attempt");

    let short_retry = [Some(Forced::Uncertified), Some(Forced::Short)];
    let (last, runs) = run(&body, &with, short_retry);
    let e = last.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert_eq!(runs, 2);
}

/// [`section_error`]: a stop is a stop, a spent budget exhaustion, a geometric refusal the
/// section's own cause, unsupported.
#[test]
fn a_section_error_keeps_a_stop_and_a_spent_budget() {
    let (body, _) = notched_and_offset();
    let e = body.edges().next().unwrap().id();
    let mut budget = Budget::new(3);
    let x = budget.charge(4).unwrap_err();
    assert_eq!(section_error(e, SsiError::Stopped), LocalError::Stopped);
    let spent = section_error(e, SsiError::Budget(x));
    assert_eq!(spent.kind(), ErrorKind::Exhausted, "{spent:?}");
    assert!(spent.spent());
    let at = Point3::new(0.0, 0.0, 0.0);
    let refused = section_error(e, SsiError::Uncertified { at });
    assert!(
        matches!(
            &refused,
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
                cause: SsiError::Uncertified { .. },
                ..
            }))
        ),
        "{refused:?}"
    );
    assert!(!refused.spent());
}

/// The cone r 25 to 10, 50 high, notched from the top through its rim by a cylinder r 1.2 whose
/// seam ends on the notch's arc of the top face, and that face's plane raised 3.9 (row PF5711,
/// `scx-offset/tests/cone_top_notch.rs`): the seam goes to the arc's new run first.
/// The plane leans by `lean` along y.
pub(crate) fn cone_and_raised_top(lean: f64) -> (Brep, Vec<(FaceId, Surface)>) {
    let on = |o: [f64; 3], degrees: f64| {
        let (sin, cos) = scx_num::fmath::sin_cos(degrees.to_radians());
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(cos, sin, 0.0),
        )
        .unwrap()
    };
    let d = Document::default();
    let mut cx = scx_brep::op::PlainCx::new();
    let cone = scx_make::cone(
        &on([0.0; 3], 0.0),
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut cx.cx(&d),
    );
    let tool = scx_make::cylinder(
        &on([0.0, 10.0, 40.0], 195.0),
        mm(1.2),
        mm(10.0),
        &mut cx.cx(&d),
    );
    let body = scx_boolean::boolean(
        &cone.unwrap().body,
        &tool.unwrap().body,
        scx_boolean::BooleanOp::Subtract,
        &mut cx.cx(&d),
    )
    .unwrap()
    .body;
    let top = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 50.0).abs() < 1e-9)
        })
        .unwrap();
    let Surface::Plane(p) = top.surface() else {
        unreachable!()
    };
    let raised = p.frame().origin() + Vec3::new(0.0, 0.0, 3.9);
    let raised = Frame::new(raised, Vec3::new(0.0, -lean, 1.0), Vec3::X).unwrap();
    let with = vec![(top.id(), Surface::Plane(scx_surface::Plane::new(raised)))];
    (body, with)
}

/// Row PF5711 (t2 1222lD): a budget that runs out once the rim scan has begun, and a stop set
/// there, are the call's answer: no replacement runs on the seam as it was, and no retry.
#[test]
fn a_rim_scan_cut_short_is_the_answer() {
    let (body, with) = cone_and_raised_top(0.0);
    let (built, whole) = armed(&body, &with, 1 << 40, [None; 2], false);
    built.unwrap_or_else(|e| panic!("the raised top: {e:?}"));
    assert_eq!(whole.runs, 1, "built on the first run");
    let begun = whole.scan.expect("the seam's rim is scanned");

    for limit in [begun, begun + 1] {
        let (short, seen) = armed(&body, &with, limit, [None; 2], false);
        let e = short.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "limit {limit}: {e:?}");
        assert_eq!((seen.scan, seen.runs), (Some(begun), 0), "limit {limit}");
    }

    let (stopped, seen) = armed(&body, &with, 1 << 40, [None; 2], true);
    let e = stopped.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
    assert_eq!((seen.scan, seen.runs), (Some(begun), 0));
}
