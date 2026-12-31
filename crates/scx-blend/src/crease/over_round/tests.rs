// Written for solidcorex. Apache-2.0.
//! The rounds beside an earlier one (row `PF12262`): what their questions cost, that no halt answers
//! them, and which cylinders are tangent along an edge.

#![allow(clippy::panic, clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::*;
use crate::Size;
use crate::crease::Links;

/// The approximation resolution.
const TOL: f64 = 1e-5;
/// How high the bodies stand, along z.
const HIGH: f64 = 20.0;

/// The body over the polygon `profile`, [`HIGH`] along z.
fn prism(profile: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let at = |i: usize| {
        let [x, y] = profile[i % profile.len()];
        Point2::new(x, y)
    };
    let sides = (0..profile.len()).map(|i| Segment::line(at(i), at(i + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(HIGH));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge whose middle is at `q`.
fn edge(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-3,
        EdgeShape::Collapsed => false,
    };
    body.edges().find(on).unwrap().id()
}

/// `ask` with a grant of exactly its work answers as it does with any, and with every grant of
/// `short` that is shorter it is out of budget. The answer and the work.
fn halts<T: PartialEq + core::fmt::Debug>(
    short: impl IntoIterator<Item = u64>,
    ask: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>,
) -> (T, u64) {
    let stop = Stop::new();
    let mut free = Budget::unlimited();
    let answer = ask(&mut free, &stop).unwrap();
    let used = free.used();
    assert_eq!(ask(&mut Budget::new(used), &stop).unwrap(), answer);
    for grant in short.into_iter().filter(|g| *g < used).chain([used - 1]) {
        let got = ask(&mut Budget::new(grant), &stop);
        assert!(
            matches!(&got, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{grant} of {used}: {got:?}"
        );
    }
    (answer, used)
}

/// The work `ask` does before it sees a stop that is set.
fn stopped<T: core::fmt::Debug>(ask: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) -> u64 {
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    stop.set();
    let got = ask(&mut budget, &stop);
    assert!(
        matches!(&got, Err(e) if e.kind() == ErrorKind::Cancelled),
        "{got:?}"
    );
    budget.used()
}

/// A spline of 10,000 poles along x that leaves its line at the last but one is paid for pole by
/// pole, and a stop is seen within a block of them.
#[test]
fn a_line_missed_at_a_late_pole_is_paid_for() {
    let n = 10_000_u32;
    let last = f64::from(n - 1);
    for off in [0.0, 1.0] {
        let mut poles: Vec<[f64; 3]> = (0..n).map(|i| [f64::from(i), 0.0, 0.0]).collect();
        poles[n as usize - 2][1] = off;
        let mut knots = vec![0.0];
        knots.extend((0..n).map(f64::from));
        knots.push(last);
        let knots = KnotVector::new(1, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
        let over = Extent1d::new(0.0, last).unwrap();
        let ask =
            |b: &mut Budget, s: &Stop| straight(&curve, over, TOL, &mut Paced::default(), b, s);
        let (line, used) = halts([0, 1, 63, 64, 5_000], ask);
        assert_eq!(line, off == 0.0);
        assert!(used >= u64::from(n) - 1, "{used}");
        assert!(stopped(ask) <= Paced::BLOCK as u64);
    }
}

/// A comb: a plate with `n` teeth along its low side, each tooth's tip a side of the cap face. Its
/// cap, and the tips.
fn comb(n: u32) -> (Brep, FaceId, Vec<EdgeId>) {
    let mut out = Vec::new();
    for i in 0..n {
        let x = 4.0 * f64::from(i);
        out.extend([[x, 0.0], [x + 2.0, 0.0], [x + 2.0, 2.0], [x + 4.0, 2.0]]);
    }
    let far = 4.0 * f64::from(n);
    out.extend([[far, 50.0], [0.0, 50.0]]);
    let body = prism(&out);
    let tips: Vec<EdgeId> = (0..n)
        .map(|i| edge(&body, [4.0 * f64::from(i) + 1.0, 0.0, HIGH]))
        .collect();
    let of = |e: EdgeId| body.edge_face_pair(e).unwrap();
    let cap = of(tips[0]).into_iter().find(|f| of(tips[1]).contains(f));
    let cap = cap.unwrap();
    (body, cap, tips)
}

/// The round of radius `r` along the tip `e` of a [`comb`], in `chain`.
fn tip_round(body: &Brep, cap: FaceId, (chain, e): (usize, EdgeId), r: f64) -> Round {
    let x = body.edge(e).unwrap();
    let side = body.edge_face_pair(e).unwrap();
    let side = side.into_iter().find(|f| *f != cap).unwrap();
    let (start, end) = (x.start().point(), x.end().point());
    Round {
        chain,
        edge: e,
        ask: 0,
        start,
        dir: unit(end - start).unwrap(),
        feet: [Vec3::new(0.0, r, 0.0), Vec3::new(0.0, 0.0, -r)],
        circle: Some((Vec3::new(0.0, r, -r), r)),
        equal_chamfer: None,
        ends: [x.start().id(), x.end().id()],
        faces: [cap, side],
        blend: None,
        turned: None,
        walls: [None; 2],
        taper: None,
        off: [false; 2],
        floors: [None; 2],
        note: None,
        arcs: Vec::new(),
        across: Vec::new(),
        beside: Vec::new(),
        landed: <[_; 2]>::default(),
    }
}

/// A round with many neighbours it is trimmed by on one face: the search goes on from the last one
/// found, so each chain is asked once, in as much work for each. No short grant ends it early, and
/// a stop set after some of them ends it there.
#[test]
fn many_neighbours_are_each_asked_once() {
    let work = [16_u32, 32, 64].map(|n| {
        let (body, cap, tips) = comb(n);
        let asks = [BlendAsk {
            edges: vec![tips[0]],
            size: Size::Radius(Length::from_mm(0.5)),
            section: Section::Circle,
        }];
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        let plan = crate::plan::plan(&body, &asks, Length::from_mm(TOL), &mut free, &go).unwrap();
        let search = |halt_at: Option<usize>, budget: &mut Budget| {
            let stop = Stop::new();
            let chains = tips.iter().enumerate();
            let mut links = Links {
                body: &body,
                of: chains.map(|(c, e)| (*e, vec![(c, 0)])).collect(),
                on: BTreeMap::new(),
            };
            let (mut paced, mut after, mut found) = (Paced::default(), None, Vec::new());
            let at = (0, tips[0], cap);
            while let Some(c) =
                links.near(&plan, at, (false, TOL, after), &mut paced, budget, &stop)?
            {
                (after, found) = (Some(c), [found, vec![c]].concat());
                if halt_at == Some(found.len()) {
                    stop.set();
                }
            }
            Ok::<_, InsertError>(found)
        };
        let ((), used) = halts(0..400, |b, _| {
            let all: Vec<usize> = (1..tips.len()).collect();
            assert_eq!(search(None, b)?, all);
            Ok(())
        });
        // the rest of the search is a block at the most
        let mut budget = Budget::unlimited();
        let got = search(Some(3), &mut budget);
        if n == 64 {
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
            assert!(budget.used() < used);
        }
        used
    });
    assert_eq!(work[2] - work[1], 2 * (work[1] - work[0]), "{work:?}");
}

/// Rounds on one face with many edges: its edges are read once for all of them, so the work grows with
/// the rounds and the edges, not with their product. Both of the look before the trim and in it.
#[test]
fn a_face_is_read_once_for_all_the_rounds_on_it() {
    let (doc, settings) = (Document::default(), Settings::new());
    let work = [16_u32, 32, 64].map(|n| {
        let (body, cap, tips) = comb(n);
        let asks = [BlendAsk {
            edges: tips.clone(),
            size: Size::Radius(Length::from_mm(0.5)),
            section: Section::Circle,
        }];
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        let plan = crate::plan::plan(&body, &asks, Length::from_mm(TOL), &mut free, &go).unwrap();
        assert_eq!(plan.chains().len(), tips.len());
        let before = |b: &mut Budget, s: &Stop| {
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, s, &NoTrace);
            Ok(over_round(&body, &plan, &asks, b, &cx)?.is_some())
        };
        let within = |b: &mut Budget, s: &Stop| {
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, s, &NoTrace);
            let (mut flats, mut smooth) = (Flats::default(), Smooth::default());
            for at in tips.iter().copied().enumerate() {
                let r = tip_round(&body, cap, at, 0.5);
                let (beside, gone) = read(&body, &r, (&mut flats, &mut smooth), b, &cx)?;
                assert!(beside.is_empty() && gone.is_none());
            }
            Ok(())
        };
        let (onto, looked) = halts(0..200, before);
        assert!(!onto);
        [looked, halts(0..200, within).1]
    });
    for k in 0..2 {
        let [a, b, c] = work.map(|w| w[k]);
        assert_eq!(c - b, 2 * (b - a), "{work:?}");
    }
}

/// The rounds of a plan are read once for all its pairs, and paid for: a second pair costs less than
/// the first by one unit a round. Two that share a corner, or a chain of two rounds, are none.
#[test]
fn the_rounds_are_read_once_for_every_pair() {
    let n = 100;
    let (body, cap, tips) = comb(n);
    let rounds: Vec<Round> = (tips.iter().copied().enumerate())
        .map(|at| tip_round(&body, cap, at, 1.0))
        .collect();
    let costs = |budget: &mut Budget, stop: &Stop| {
        let (mut trims, mut paced) = (Trims::new(&body, &rounds, TOL), Paced::default());
        let mut out = Vec::new();
        for c in [1, 1, 99] {
            let before = budget.used();
            assert!(trims.part_left([0, c], cap, &mut paced, budget, stop)?);
            out.push(budget.used() - before);
        }
        Ok(out)
    };
    let (each, _) = halts(0..300, costs);
    assert_eq!(each[0], each[1] + u64::from(n), "{each:?}");
    assert_eq!(each[1], each[2], "{each:?}");
    // seen in the reading of the rounds, before any edge of the face
    assert!(stopped(costs) <= Paced::BLOCK as u64);

    let pair = |rounds: &[Round]| {
        let (mut free, stop, mut paced) = (Budget::unlimited(), Stop::new(), Paced::default());
        Trims::new(&body, rounds, TOL)
            .part_left([0, 1], cap, &mut paced, &mut free, &stop)
            .unwrap()
    };
    assert!(pair(&rounds));
    let mut cornered = rounds.clone();
    cornered[2].ends[0] = cornered[1].ends[1];
    assert!(!pair(&cornered));
    let mut two = rounds;
    two[2].chain = 1;
    assert!(!pair(&two));
}

/// Two rounds of the cap that take it whole leave nothing: every edge of it is asked and paid for.
#[test]
fn a_face_taken_whole_is_no_pair_and_no_halt_says_so() {
    let (body, cap, tips) = comb(20);
    let rounds: Vec<Round> = (tips.iter().copied().enumerate())
        .map(|at| tip_round(&body, cap, at, 60.0))
        .collect();
    let ask = |b: &mut Budget, s: &Stop| {
        Trims::new(&body, &rounds, TOL).part_left([0, 1], cap, &mut Paced::default(), b, s)
    };
    let (left, used) = halts(0..400, ask);
    assert!(!left);
    let edges = body.face(cap).unwrap().uses().count() as u64;
    assert!(used >= edges + 20, "{used}");
}

/// The walk paid for at each corner sees a stop within a block, across the corners too.
#[test]
fn a_paid_walk_sees_a_stop_on_the_way() {
    let (body, _, _) = comb(20);
    let ask = |b: &mut Budget, s: &Stop| pay_walk(&body, &mut Paced::default(), b, s);
    let edges = body.edges().count() as u64;
    assert_eq!(halts(0..edges, ask).1, edges);
    assert!(edges > 2 * Paced::BLOCK as u64 && stopped(ask) == Paced::BLOCK as u64);
}

/// The whole question on a block whose side leans in at 45 degrees, the edge of its cap opposite
/// rounded, then the leaning edge of that cap: a ball of the first round's 6 or more passes onto it, and
/// one smaller by less than the resolution; at 5 the round stops short of it, and a ball of 2 rolls on
/// over a first round of 8. No short grant and no stop answers it.
#[test]
fn no_halt_answers_a_plans_round_beside_another() {
    let body = prism(&[[0.0, 0.0], [20.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let round = |e: EdgeId, r: f64| BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let (doc, settings) = (Document::default(), Settings::new());
    let first = |r: f64| {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = round(edge(&body, [0.0, 5.0, HIGH]), r);
        crate::blend(&body, &[ask], &mut cx).unwrap().done.body
    };
    for (before, r, onto) in [
        (6.0, 6.0, true),
        (6.0, 6.5, true),
        (6.0, 5.999_995, true),
        (6.0, 5.0, false),
        (8.0, 2.0, false),
    ] {
        let first = first(before);
        let asks = [round(edge(&first, [15.0, 5.0, HIGH]), r)];
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        let plan = crate::plan::plan(&first, &asks, Length::from_mm(TOL), &mut free, &go).unwrap();
        let ask = |b: &mut Budget, s: &Stop| {
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, s, &NoTrace);
            Ok(over_round(&first, &plan, &asks, b, &cx)?.is_some())
        };
        assert_eq!(halts(0..2_000, ask).0, onto, "{before} {r}");
        stopped(ask);
    }
}

/// A cylinder of 6 on a line 30 long in the plane z = 0, below it: tangent all along where its axis
/// runs with the line, and not where the axis leans to either side or up or down by more than the
/// allowance over the length, though it is tangent at the middle.
#[test]
fn only_an_axis_along_the_edge_is_tangent_along_it() {
    let (r, long) = (6.0, 30.0);
    let ends = [-0.5 * long, 0.5 * long].map(|y| Point3::new(3.0, y, 0.0));
    let cylinder = |lean: [f64; 2], r: f64| {
        let origin = Point3::new(3.0, 0.0, -6.0);
        let along = Vec3::new(lean[0], 1.0, lean[1]);
        let frame = Frame::new(origin, along, Vec3::Z).unwrap();
        Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let is = |lean: [f64; 2]| tangent_along(&cylinder(lean, r), ends, -Vec3::Z, TOL);
    assert!(is([0.0; 2]));
    // the ends stand off by the lean times half the length
    let least = TOL / (0.5 * long);
    for sign in [1.0, -1.0] {
        for k in 0..2 {
            for (part, held) in [(0.5, true), (2.0, false), (1e3, false)] {
                let mut lean = [0.0; 2];
                lean[k] = sign * part * least;
                assert_eq!(is(lean), held, "{lean:?}");
            }
        }
    }
    // the axis on the other side, and another radius
    assert!(!tangent_along(&cylinder([0.0; 2], r), ends, Vec3::Z, TOL));
    assert!(!tangent_along(
        &cylinder([0.0; 2], r + 1e-4),
        ends,
        -Vec3::Z,
        TOL
    ));
    // both ends are asked: an axis through the right place at one of them only
    let turned = 1.0_f64.to_radians();
    let frame = Frame::new(
        Point3::new(3.0, -0.5 * long, -r),
        Vec3::new(fmath::sin(turned), fmath::cos(turned), 0.0),
        Vec3::Z,
    );
    let one = Cylinder::new(frame.unwrap(), Length::from_mm(r), Sense::Forward).unwrap();
    assert!(!tangent_along(&one, ends, -Vec3::Z, TOL));
}
