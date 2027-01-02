// Written for solidcorex. Apache-2.0.
//! A march that creeps toward a place its ball's path turns back at (#4037):
//! [`Tracer::turn_ahead`], which finds the place, and [`Tracer::creeps_to_turn`], which asks.

use core::f64::consts::FRAC_PI_6;

use scx_brep::op::PlainCx;

use super::*;

/// The answers of the reads a test's own thread made: whether each came to a turn.
static READS: Mutex<Option<(std::thread::ThreadId, Vec<bool>)>> = Mutex::new(None);

/// Notes the answer of a read of the path ahead for the one test that asks.
pub(in crate::trace) fn read(turns: bool) {
    match READS.lock().unwrap().as_mut() {
        Some((of, reads)) if *of == std::thread::current().id() => reads.push(turns),
        _ => (),
    }
}

/// The ball round the post ([`round_a_post`]), its edge past both places it turns back at, 30
/// degrees either side; and its knot 18 degrees along `dir`, the centre 160 (200) degrees about the
/// post.
fn round_the_post(body: &Brep, dir: f64) -> (Tracer<'_>, RailKnot) {
    let t = Tracer {
        edge_t: [-1.0, 1.0],
        ..round_a_post(body, &[], None)
    };
    let a = (180.0 - dir * 20.0_f64).to_radians();
    let (x, y) = (4.0 + 2.0 * fmath::cos(a), 2.0 * fmath::sin(a));
    let seed = [Point2::new(x, y), Point2::new(a, 0.0)];
    let st = t.blend.station_from(fmath::atan2(y, x), seed).unwrap();
    let k0 = t.rail_knot(&st, Approach::Above).unwrap();
    (t, k0)
}

/// The read comes to the turn, at 30 degrees, in no more work than some knots take, and to none
/// where the leg ends before it. It gives a spent budget and a stop to its caller.
#[test]
fn the_path_ahead_is_read_to_where_it_turns_back() {
    let (body, stop) = (a_cylinder(), Stop::new());
    for dir in [1.0, -1.0] {
        let (t, k0) = round_the_post(&body, dir);
        let ahead = |limit: f64, budget: &mut Budget, stop: &Stop| {
            t.turn_ahead(&k0, [false; 2], [dir * limit, dir], budget, stop)
        };
        let mut all = Budget::unlimited();
        for limit in [0.5237, 0.7, 1.0] {
            let [at, step] = ahead(limit, &mut all, &stop).unwrap().unwrap();
            let short = FRAC_PI_6 - dir * at;
            assert!((0.0..1e-6).contains(&short), "{dir} {limit}: {short:e}");
            assert!(step > 0.0 && step < 1e-6, "{dir} {limit}: {step:e}");
        }
        assert!(all.used() < 3 * 2_000, "{}", all.used());
        for limit in [0.4, 0.5, FRAC_PI_6 - 1e-4] {
            assert_eq!(ahead(limit, &mut all, &stop), Ok(None), "{dir} {limit}");
        }
        let mut one = Budget::unlimited();
        ahead(0.7, &mut one, &stop).unwrap();
        for limit in 0..one.used() {
            let got = ahead(0.7, &mut Budget::new(limit), &stop);
            assert_eq!(got, Err(TraceError::Exhausted(Exhausted { limit })));
        }
        let stopped = Stop::new();
        stopped.set();
        let got = ahead(0.7, &mut Budget::unlimited(), &stopped);
        assert_eq!(got, Err(TraceError::Stopped));
    }
}

/// The march ends at the turn as it would at the cap, for a tenth of the work. (It took 262,000
/// units: 65,536 spans.)
#[test]
fn a_march_inside_its_edge_ends_where_the_path_turns_back() {
    let (body, stop) = (a_cylinder(), Stop::new());
    for dir in [1.0, -1.0] {
        let (t, k0) = round_the_post(&body, dir);
        let mut budget = Budget::unlimited();
        let march = |limit: f64, budget: &mut Budget| {
            t.march(&k0, dir, dir * limit, None, false, budget, &stop)
        };
        match march(0.7, &mut budget) {
            Err(TraceError::Stalled { t: at, .. }) => {
                assert!((0.0..1e-4).contains(&(FRAC_PI_6 - dir * at)), "{at}");
            }
            other => panic!("{:?}", other.map(|l| l.reached)),
        }
        assert!(budget.used() < 26_000, "{}", budget.used());
        // short of the turn it goes to its limit
        assert_eq!(march(0.52, &mut budget).unwrap().reached, dir * 0.52);
    }
}

/// The path is read for a certified leg inside its edge alone, whose spans can't bring it to its
/// limit, and that no rail's exit settles.
#[test]
fn only_a_leg_that_cannot_reach_its_limit_reads_the_path_ahead() {
    let (body, stop) = (a_cylinder(), Stop::new());
    let (t, k0) = round_the_post(&body, 1.0);
    let few = t
        .march(&k0, 1.0, 0.4, None, false, &mut Budget::unlimited(), &stop)
        .unwrap();
    let mut many = few.clone();
    let span = few.spans[0];
    many.spans.resize(MAX_SPANS - 1, span);
    // whether the leg ends, and whether that took a read
    let asked = |t: &Tracer<'_>, leg: &Leg| {
        let mut budget = Budget::unlimited();
        let got = t.creeps_to_turn(&k0, leg, [false; 2], [0.7, 1.0], &mut budget, &stop);
        (got.unwrap().is_some(), budget.used() > 0)
    };
    assert_eq!(asked(&t, &few), (false, false));
    assert_eq!(asked(&t, &many), (true, true));
    let mut left = many.clone();
    left.exits[0] = Some([0.3, 0.31]);
    assert_eq!(asked(&t, &left), (true, true));
    let with = |change: &dyn Fn(&mut Tracer<'_>)| {
        let mut t = round_the_post(&body, 1.0).0;
        change(&mut t);
        t
    };
    let settles = with(&|t| t.settles = true);
    assert_eq!(asked(&settles, &left), (false, false));
    assert_eq!(asked(&settles, &many), (true, true));
    let runs_out = with(&|t| t.runs_out = [false, true]);
    assert_eq!(asked(&runs_out, &left), (false, false));
    for not in [
        with(&|t| t.edge_t = [-0.1, 0.1]),
        with(&|t| t.sampled = Some(Owed::SampledTrace)),
        with(&|t| t.stretch = Stretch::PastEnd),
    ] {
        assert_eq!(asked(&not, &many), (false, false));
    }
}

/// A block 40 long whose underside is a bore of radius 10 across it, 2 under the top at its highest,
/// the front's edge there rounded by 1.5; and its top edge.
fn arched() -> (Brep, EdgeId) {
    let mm = Length::from_mm;
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = Frame::new(Point3::new(-20.0, -10.0, -30.0), Vec3::Z, Vec3::X).unwrap();
    let whole = scx_make::block(&at, [40.0, 20.0, 30.0].map(mm), cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(0.0, -20.0, -12.0), Vec3::Y, Vec3::X).unwrap();
    let bore = scx_make::cylinder(&at, mm(10.0), mm(60.0), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&whole, &bore, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let front = |e: &scx_brep::Edge<'_>, on: &dyn Fn(Point3) -> bool| {
        [e.start(), e.end()].iter().all(|v| {
            let p = v.point();
            (p.y + 10.0).abs() < 1e-9 && on(p)
        })
    };
    let arcs = cut.edges().filter(|e| front(e, &|p| p.x.abs() < 19.0));
    let arcs = arcs.map(scx_brep::Edge::id).collect();
    let body = over_the_bore(&cut, arcs, 1.5).unwrap();
    let tops = body.edges().filter(|e| front(e, &|p| p.z.abs() < 1e-9));
    let tops: Vec<EdgeId> = tops.map(scx_brep::Edge::id).collect();
    assert_eq!(tops.len(), 1);
    (body, tops[0])
}

fn over_the_bore(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, crate::InsertError> {
    let ask = crate::BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = scx_brep::Document::default();
    crate::blend(body, &[ask], &mut PlainCx::new().cx(&doc)).map(|b| b.done.body)
}

/// Over the bore a ball of r rolls onto the round and off it again. At the top its centre is
/// r - 1/2 under the round's axis, which it can't be past 3/2 - r: every ball over 1 is held up
/// there. One a little smaller is slowed down as much by it, and passes. Its march is asked, and it
/// is not taken to turn back. (No round is built there all the same: from
/// `(r - 1/2) r = (12 - r) sqrt(2 (1 - r))` up, r 0.998973, the ball's path bends more tightly than
/// the ball.)
#[test]
fn a_ball_that_slows_down_and_passes_is_not_taken_to_turn_back() {
    let (body, top) = arched();
    let reads = |r: f64| {
        *READS.lock().unwrap() = Some((std::thread::current().id(), Vec::new()));
        assert!(over_the_bore(&body, vec![top], r).is_err(), "{r}");
        READS.lock().unwrap().take().unwrap().1
    };
    for r in [0.99999, 0.999_999_9] {
        let got = reads(r);
        assert!(
            !got.is_empty() && got.iter().all(|turns| !turns),
            "{r}: {got:?}"
        );
    }
    assert!(reads(1.001).contains(&true));
}
