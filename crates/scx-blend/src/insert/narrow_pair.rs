// Written for solidcorex. Apache-2.0.
//! Two chamfers on one flat of which one goes on over the narrow face beside it (row `PF13048`): what
//! finding the pair costs, and which walls let it go on.

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_surface::blend::Section;

use super::{Before, Fits, InsertError};
use crate::plan::{Earlier, Plan};
use crate::steady_turn::tests::{FAR, FIRST, OTHER, as_spline, part, upright};
use crate::{BlendAsk, BlendOptions, Chamfer, Size};

const TOL: f64 = 1e-5;
/// Wider than the narrow face (1.342) and narrower than the flat the two share (2.823), on which two of
/// them overlap.
const SIZE: f64 = 2.0;

fn pair(body: &Brep, d: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: vec![upright(body, FIRST), upright(body, OTHER)],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }]
}

fn planned(body: &Brep) -> Plan {
    let tol = Document::default().resolution().approx();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    crate::plan::plan(body, &pair(body, SIZE), tol, &mut budget, &stop).unwrap()
}

/// The narrow face, between the picked corner and the one after it.
fn narrow(body: &Brep) -> FaceId {
    let [a, b] = [FIRST, FAR].map(|p| upright(body, p));
    let has = |f: &scx_brep::Face<'_>, e| f.uses().any(|u| u.edge().id() == e);
    let on = |f: &scx_brep::Face<'_>| has(f, a) && has(f, b);
    body.faces().find(on).unwrap().id()
}

/// The least grant `run` builds within, by halving between none and `most`, which it does.
fn least(most: u64, run: impl Fn(u64) -> bool) -> u64 {
    assert!(run(most) && !run(0));
    let (mut short, mut enough) = (0, most);
    while enough - short > 1 {
        let mid = u64::midpoint(short, enough);
        if run(mid) {
            enough = mid;
        } else {
            short = mid;
        }
    }
    enough
}

/// The pair is blended on what the look for it left of the grant: the call needs the units of the look
/// more than the blend of the pair does with the look at what stands beside it (row `PF13296`), and that
/// is the work it reports. It notes each part once.
#[test]
fn a_tied_pair_is_blended_on_what_the_look_for_it_left() {
    let doc = Document::default();
    let opts = BlendOptions::default();
    let body = part([0.27, 0.27]);
    let asks = pair(&body, SIZE);
    let clear = Stop::new();
    let with =
        |grant: Option<u64>, stop: &Stop, f: &dyn Fn(&mut Cx<'_>) -> Result<(), InsertError>| {
            let settings = grant.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
            let mut scratch = Scratch::new();
            let made = f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace));
            (made, scratch.charged())
        };
    let blend =
        |cx: &mut Cx<'_>| super::blend_uncrossed(&body, &asks, None, &opts, Earlier::default(), cx);
    let whole = |cx: &mut Cx<'_>| blend(cx).map(drop);
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
    let mut left = cx.budget();
    let rim = crate::rim_beside_edge::read(&body, &asks, &mut left, &cx);
    assert!(matches!(rim, Ok(None)));
    let found = super::bands_before(&body, &asks, &opts, &mut left, Fits::Own, &cx);
    let Ok(Before::Tied(tie)) = found else {
        panic!("not tied")
    };
    let look = left.used();
    let tied_and_stood = |cx: &mut Cx<'_>| {
        let none = Earlier::default();
        let made = super::blend_tied(&body, &asks, &opts, &tie, none, cx)?;
        super::stood(&body, made, (&asks, &opts, none), 0, cx).map(drop)
    };
    let (made, noted) = with(None, &clear, &whole);
    let (stood, by_itself) = with(None, &clear, &tied_and_stood);
    assert_eq!((made, stood), (Ok(()), Ok(())));
    assert!(look > 100, "{look}");
    assert_eq!(noted, look + by_itself);
    // a report may state more than was noted, and the last look is held to what it states
    let need = least(4 * noted, |g| with(Some(g), &clear, &whole).0.is_ok());
    let alone = least(4 * by_itself, |g| {
        with(Some(g), &clear, &tied_and_stood).0.is_ok()
    });
    assert_eq!(need, look + alone, "{look}, {noted}");
    let mut scratch = Scratch::new();
    let made = blend(&mut Cx::new(
        &doc,
        &settings,
        &mut scratch,
        &clear,
        &NoTrace,
    ));
    assert_eq!(need, made.unwrap().done.report.work, "{look}, {noted}");
    for grant in [need - 1, look, look - 1, 0] {
        let (short, spent) = with(Some(grant), &clear, &whole);
        let cause = short.unwrap_err();
        assert_eq!(cause.kind(), ErrorKind::Exhausted, "{grant}: {cause:?}");
        assert!(spent >= grant.min(look), "{grant}: {spent}");
    }
    let set = Stop::new();
    set.set();
    let stopped = with(None, &set, &whole).0.unwrap_err();
    assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{stopped:?}");
}

/// The far edge of the narrow face, or the pick, written as one line of many poles: each pole is paid
/// for, a grant one short is spent, and a stop in the middle of them ends the read.
#[test]
fn the_look_past_a_narrow_face_pays_for_every_pole_of_its_edges() {
    let plain = part([0.27, 0.27]);
    for at in [FAR, FIRST] {
        let mut first = None;
        for poles in [8_usize, 256, 32768] {
            let body = as_spline(&plain, upright(&plain, at), poles);
            let plan = planned(&body);
            let look = |budget: &mut Budget, stop: &Stop| {
                super::turning_away(&body, &plan, TOL, budget, stop)
            };
            let clear = Stop::new();
            let mut budget = Budget::unlimited();
            assert_eq!(look(&mut budget, &clear), Ok(vec![narrow(&body)]));
            let (n, used) = (poles as u64, budget.used());
            let rest = *first.get_or_insert(used - n);
            assert!(used > n && used - n == rest, "{at:?}, {n}: {used}");
            assert!(look(&mut Budget::new(used), &clear).is_ok());
            let short = look(&mut Budget::new(used - 1), &clear);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            if poles == 8 {
                continue;
            }
            // among the poles
            let half = used / 2;
            let mut budget = Budget::unlimited();
            let got = crate::trace::stops_after(half, |stop| look(&mut budget, stop));
            assert_eq!(got, Err(InsertError::Stopped));
            assert!(budget.used() <= half + 4, "{}, not {half}", budget.used());
        }
    }
}

/// A wall that turns away at one end of the edge and out at the other lets nothing go on, whichever
/// end is read first; neither does one that turns away by different angles, which is not known to turn
/// away between the ends. One that turns out never does.
#[test]
fn only_a_wall_that_turns_away_all_along_the_edge_lets_a_chamfer_go_on() {
    for (ds, on) in [
        ([0.27, 0.27], true),
        ([0.27, -0.09], false),
        ([-0.09, 0.27], false),
        ([0.27, 0.09], false),
        ([-0.09, -0.09], false),
    ] {
        let body = part(ds);
        let plan = planned(&body);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = super::turning_away(&body, &plan, TOL, &mut budget, &stop).unwrap();
        let want: Vec<FaceId> = on.then(|| narrow(&body)).into_iter().collect();
        assert_eq!(got, want, "{ds:?}");
    }
}
