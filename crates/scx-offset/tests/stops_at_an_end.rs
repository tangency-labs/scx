// Written for solidcorex. Apache-2.0.
//! A flat face moved past the end of a face beside it (#3183, #3737, #3764, #3673, #2689; Brett's D211 and D212). By
//! default it stops there: it reaches as far as the planes beside it do, and what stays past the end is named.
//! A saved choice cuts through to the next face, and a feature saved before there was a choice keeps its shape.
//!
//! **Truth.** By hand: what a move takes or adds is the space between the face's old and new place, bounded by the
//! planes beside it. Each part says how much that is.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use scx_brep::op::{Cx, Event, LeftAtEnd, NoTrace, Scratch, Settings, Trace, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_local::{AlongBy, Motion, PastEnd, move_reach};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces_with};

use crate::sc_b12::{
    block, chamfer, common, cut, cylinder, extrude_in, extrude_xy, face_at, fillet, frame, mm,
    polygon, sound, sphere, union, vol, with_cx,
};

/// A part and a move of one face.
struct Part {
    name: &'static str,
    body: Brep,
    /// A point of the face.
    at: [f64; 3],
    /// How far it goes out of the material.
    by: f64,
    /// By how much the volume changes with [`PastEnd::Stop`] and with [`PastEnd::CutThrough`].
    stop: f64,
    cut: f64,
    left: LeftAtEnd,
    /// How far the face goes before its neighbour ends.
    from: f64,
}

/// The outline (x, z) from y to y.
fn xz(o: &[[f64; 2]], from: f64, to: f64) -> Brep {
    let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&on, polygon(o), Vec::new(), -to, -from)
}

/// All that lies over a roof that is at `high` where x + y is at most `fold` and rises by `s` for each unit past it.
fn above(high: f64, fold: f64, s: f64) -> Brep {
    let root = 2.0_f64.sqrt();
    let line = [
        [-200.0 / root, high],
        [fold / root, high],
        [200.0 / root, high + s * (200.0 - fold)],
        [200.0 / root, 900.0],
        [-200.0 / root, 900.0],
    ];
    let on = frame([0.0; 3], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]);
    extrude_in(&on, polygon(&line), Vec::new(), -300.0, 300.0)
}

fn slab(from: [f64; 3], to: [f64; 3]) -> Brep {
    block(from, [to[0] - from[0], to[1] - from[1], to[2] - from[2]])
}

fn ell() -> Brep {
    let plan = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, -20.0],
        [40.0, -20.0],
        [40.0, 20.0],
        [0.0, 20.0],
    ];
    extrude_xy(polygon(&plan), 0.0, 300.0)
}

fn part(
    name: &'static str,
    (body, at, by): (Brep, [f64; 3], f64),
    [stop, cut]: [f64; 2],
    (left, from): (LeftAtEnd, f64),
) -> Part {
    Part {
        name,
        body,
        at,
        by,
        stop,
        cut,
        left,
        from,
    }
}

/// #3183: a roof's plane goes in past the valley at x = 12, z = 20.
fn roof() -> Part {
    let line = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [22.0, 24.0],
        [12.0, 20.0],
        [6.0, 23.0],
        [0.0, 17.0],
    ];
    let body = xz(&line, 0.0, 16.0);
    let (d, o) = (8.4, 8.4 * 2.0_f64.sqrt());
    // Under the old plane up to x = 6, under the falling one (26 - x / 2) from there, over the new one (17 + x - o).
    let stop = 16.0 * (6.0 * o + o * o / 3.0);
    // The new plane meets the rising one (15.2 + 0.4 x) at x = (o - 1.8) / 0.6.
    let end = (o - 1.8) / 0.6;
    // From the valley on: the beak between the falling plane run on and the lower of the other two.
    let meet = (9.0 + o) / 1.5;
    let beak = 0.5 * (o - 9.0) * (end - 12.0) - 0.5 * (o - 9.0) * (meet - 12.0);
    let cut = stop + 16.0 * beak;
    let left = (LeftAtEnd::Stock, -9.0 / 2.0_f64.sqrt());
    part("roof", (body, [3.0, 8.0, 20.0], -d), [-stop, -cut], left)
}

/// #3183: the top of a step goes in past the end of its riser, 2 deep, on a slope of 1 in 5.
fn step() -> Part {
    let line = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 8.0],
        [0.0, 6.0],
    ];
    let body = xz(&line, 0.0, 10.0);
    let left = (LeftAtEnd::Stock, -2.0);
    part(
        "step",
        (body, [15.0, 5.0, 10.0], -3.0),
        [-300.0, -325.0],
        left,
    )
}

/// #3636 and #3737: a wall goes in under a roof that rises by `s` past x + y = 21. The inside corner at x = 20 goes past
/// that by 7, so the pyramid over it has s 7^3 / 6.
fn wall(name: &'static str, s: f64) -> Part {
    let body = cut(&ell(), &above(60.0, 21.0, s));
    let over = s * 343.0 / 6.0;
    let moved = (body, [9.0, 0.0, 54.0], -8.0);
    part(
        name,
        moved,
        [-9600.0, -9600.0 - over],
        (LeftAtEnd::Stock, -1.0),
    )
}

/// #3737: a pocket's wall goes out under a roof that rises by `s` past x + y = 32.
fn pocket(name: &'static str, s: f64) -> Part {
    let block = cut(&slab([0.0; 3], [40.0, 40.0, 300.0]), &above(60.0, 32.0, s));
    let body = cut(&block, &slab([5.0, 5.0, 30.0], [15.0, 15.0, 400.0]));
    let moved = (body, [15.0, 10.0, 45.0], -9.0);
    let over = s * 343.0 / 6.0;
    part(
        name,
        moved,
        [-2700.0, -2700.0 - over],
        (LeftAtEnd::Stock, -2.0),
    )
}

/// The same with an upright step 14 high at x = 20. Turned by a quarter it is a notch in a riser, its floor going down
/// past the tread in front.
fn notch() -> Part {
    let block = cut(
        &slab([0.0; 3], [40.0, 40.0, 74.0]),
        &slab([-1.0, -1.0, 60.0], [20.0, 41.0, 80.0]),
    );
    let body = cut(&block, &slab([5.0, 5.0, 30.0], [15.0, 15.0, 400.0]));
    let moved = (body, [15.0, 10.0, 45.0], -9.0);
    part("notch", moved, [-2700.0, -3260.0], (LeftAtEnd::Stock, -5.0))
}

/// #2689: a bar under a roof that is level up to x = 0, falls by 0.2 from there and rises by 0.3 from x = 2 on, beside a
/// wall that leans by 0.12. It has 947.5712 mm3, and 384 cut through.
fn bar() -> Part {
    let plan = [
        [-15.0, 0.0],
        [10.0, 0.0],
        [10.0, 6.8],
        [0.0, 8.0],
        [-15.0, 8.0],
    ];
    let top = [
        [-15.0, -1.0],
        [10.0, -1.0],
        [10.0, 12.0],
        [2.0, 9.6],
        [0.0, 10.0],
        [-15.0, 10.0],
    ];
    let body = common(&extrude_xy(polygon(&plan), 0.0, 30.0), &xz(&top, -1.0, 9.0));
    let was = vol(&body);
    // Over z = 10 from x = 10 / 3 on, from y = 1.5 to the leaning wall: the integral of
    // 0.3 (x - 10/3) (6.5 - 0.12 x) up to x = 10.
    let (a, b) = (10.0_f64 / 3.0, 10.0_f64);
    let all =
        |x: f64| 0.3 * (-0.04 * fmath::powi(x, 3) + 0.5 * (6.5 + 0.12 * a) * x * x - 6.5 * a * x);
    let wedge = all(b) - all(a);
    let moved = (body, [-8.0, 8.0, 5.0], -6.5);
    // The corner of the two walls is at x = 10 / 3, where the roof comes back to z = 10, at 0.4.
    part(
        "bar",
        moved,
        [384.0 + wedge - was, 384.0 - was],
        (LeftAtEnd::Stock, -0.4),
    )
}

/// #3764: the wall of a closed pocket comes in, past where its ceiling begins to rise by `s`, at x = 1.2.
fn hollow(name: &'static str, s: f64) -> Part {
    let plan = [
        [-12.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [0.0, 8.0],
        [-12.0, 8.0],
    ];
    let roof = [
        [-40.0, -9.0],
        [40.0, -9.0],
        [40.0, 10.0 + s * 38.8],
        [1.2, 10.0],
        [-40.0, 10.0],
    ];
    let void = common(
        &extrude_xy(polygon(&plan), 0.0, 60.0),
        &xz(&roof, -40.0, 40.0),
    );
    let body = cut(&slab([-20.0, -20.0, -3.0], [20.0, 20.0, 45.0]), &void);
    let d: f64 = 1.5;
    let stop = 10.0 * (12.0 * d + d * d / 0.6);
    // Under the rising ceiling from x = 1.2 to the slanted wall: x runs 3.8 past the fold, y - 6.5 falls to none.
    let run = d / 0.3 - 1.2;
    let cut = stop + s * 0.3 * fmath::powi(run, 3) / 6.0;
    let moved = (body, [-6.0, 8.0, 5.0], d);
    part(name, moved, [stop, cut], (LeftAtEnd::Gap, 0.36))
}

/// #3673: the wall of a post goes out past the ridge at x + y = 41 of the floor, which falls by `s` from there.
fn post(name: &'static str, s: f64) -> Part {
    let ground = above(20.0, 41.0, -s);
    let plate = cut(&slab([-30.0, -30.0, -300.0], [40.0, 40.0, 90.0]), &ground);
    let body = union(&plate, &slab([0.0, 0.0, 19.0], [20.0, 20.0, 60.0]));
    let moved = (body, [20.0, 10.0, 40.0], 7.0);
    // The corner of the walls goes past the ridge by 6.
    part(
        name,
        moved,
        [5600.0, 5600.0 + s * 36.0],
        (LeftAtEnd::Gap, 1.0),
    )
}

fn parts() -> Vec<Part> {
    vec![
        roof(),
        step(),
        wall("wall under a rise of 1/2", 0.5),
        wall("wall under a rise of 1", 1.0),
        wall("wall under a rise of 2", 2.0),
        pocket("pocket under a rise of 1/2", 0.5),
        pocket("pocket under a rise of 2", 2.0),
        notch(),
        bar(),
        hollow("hollow under a rise of 1/5", 0.2),
        hollow("hollow under a rise of 3/2", 1.5),
        post("post over a fall of 1/5", 0.2),
        post("post over a fall of 2", 2.0),
    ]
}

type Made = Result<(Brep, Vec<Warning>), String>;
const CALLS: [&str; 3] = ["offset_faces", "direct", "local"];

fn moved(call: &str, body: &Brep, f: FaceId, by: f64, past: PastEnd, proofs: Proofs) -> Made {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let motion = Motion::Offset(mm(by));
    match call {
        "offset_faces" => offset_faces_with(body, &[(f, mm(by))], Join::Extend, past, cx)
            .map(|d| (d.body, d.report.warnings))
            .map_err(|e| format!("{e:?}")),
        "direct" => direct::move_faces_with(body, &[f], motion, past, cx)
            .map(|d| (d.body, d.report.warnings))
            .map_err(|e| format!("{e:?}")),
        _ => scx_local::move_faces_with(body, &[f], motion, past, cx)
            .map(|d| (d.body, d.report.warnings))
            .map_err(|e| format!("{e:?}")),
    }
}

/// The part as it is, and as a spline copy of itself, with the face to move.
fn forms(p: &Part) -> [(&'static str, Brep, FaceId); 2] {
    let f = face_at(&p.body, p.at);
    let i = p.body.faces().position(|x| x.id() == f).unwrap();
    let nets = scx_bodyq::nurbs_twin(&p.body, &[]).unwrap().body;
    let g = nets.faces().nth(i).unwrap().id();
    [("planes", p.body.clone(), f), ("nets", nets, g)]
}

/// What the warnings say was left past an end, with the face that they stand at.
fn said(warnings: &[Warning]) -> Vec<(Entity, LeftAtEnd)> {
    let of = |w: &Warning| match w.kind {
        WarningKind::StoppedAtEnd { left, .. } => Some((w.entity, left)),
        _ => None,
    };
    warnings.iter().filter_map(of).collect()
}

/// The faces said to be left standing behind the face `f`.
fn standing(warnings: &[Warning], f: FaceId) -> Vec<FaceId> {
    let of = |w: &Warning| match w.kind {
        WarningKind::LeftStanding { passed, by, .. } if by == f => Some(passed),
        _ => None,
    };
    warnings.iter().filter_map(of).collect()
}

/// By default each move stops at the end, in each of the three calls, for planes and spline copies, and what stays is
/// said once. Over the notch it stands on its own footprint, behind the upright step: there it is said to be left standing.
#[test]
fn a_move_stops_where_the_face_beside_ends_and_says_so() {
    for p in parts() {
        let was = vol(&p.body);
        for (form, b, f) in forms(&p) {
            for call in CALLS {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{}, {form}, {call}, {proofs:?}", p.name);
                    let made = moved(call, &b, f, p.by, PastEnd::default(), proofs);
                    let (made, warnings) = made.unwrap_or_else(|e| panic!("{case}: {e}"));
                    let got = vol(&made) - was;
                    assert!((got - p.stop).abs() < 1e-5, "{case}: {got} for {}", p.stop);
                    if p.name == "notch" {
                        let step = [face_at(&b, [20.0, 10.0, 67.0])];
                        assert_eq!(standing(&warnings, f), step, "{case}");
                        assert_eq!(said(&warnings), [], "{case}");
                    } else {
                        assert_eq!(said(&warnings), [(Entity::Face(f), p.left)], "{case}");
                    }
                    sound(&case, &made);
                }
            }
        }
    }
}

/// Cut through, a move gives the body that goes on to the next face, or refuses naming the fold. It never stops
/// in silence.
#[test]
fn a_move_that_cuts_through_goes_on_to_the_next_face_or_refuses() {
    for p in parts() {
        let was = vol(&p.body);
        for (form, b, f) in forms(&p) {
            for call in CALLS {
                let case = format!("{}, {form}, {call}", p.name);
                match moved(call, &b, f, p.by, PastEnd::CutThrough, Proofs::Sample) {
                    Ok((made, warnings)) => {
                        let got = vol(&made) - was;
                        assert!((got - p.cut).abs() < 1e-5, "{case}: {got} for {}", p.cut);
                        assert_eq!(said(&warnings), [], "{case}");
                    }
                    Err(e) => assert!(e.contains("PastFold"), "{case}: {e}"),
                }
            }
        }
    }
}

/// The room round the block with the notch: a post hangs from the lower ceiling, 30 high and 10 wide, and its side goes out by 9
/// past the step to the higher one. It stops with 2700 more, and says the gap above it; to cut through is to fill that gap as well, and
/// the one is never given for the other.
#[test]
fn an_overhang_is_not_what_a_cut_through_asks() {
    let p = notch();
    let room = cut(&slab([-90.0; 3], [300.0; 3]), &p.body);
    let f = face_at(&room, p.at);
    let was = vol(&room);
    for call in CALLS {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{call}, {proofs:?}");
            let (made, warnings) = moved(call, &room, f, 9.0, PastEnd::Stop, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e}"));
            // The higher ceiling over it, on the far side of the step.
            assert_eq!(standing(&warnings, f).len(), 1, "{case}: {warnings:?}");
            assert!((vol(&made) - was - 2700.0).abs() < 1e-5, "{case}");
            sound(&case, &made);
            if let Ok((made, _)) = moved(call, &room, f, 9.0, PastEnd::CutThrough, proofs) {
                let got = vol(&made) - was;
                assert!((got - 3260.0).abs() < 1e-5, "{case}: {got}");
            }
        }
    }
}

/// #2689's bar was cut through before there was a choice, and is where that is asked.
#[test]
fn the_bar_is_cut_through_where_that_is_asked() {
    let p = bar();
    let f = face_at(&p.body, p.at);
    for past in [PastEnd::CutThrough, PastEnd::AsBefore] {
        let (made, warnings) =
            moved("offset_faces", &p.body, f, p.by, past, Proofs::Prove).unwrap();
        assert!(
            (vol(&made) - 384.0).abs() < 1e-6,
            "{past:?}: {}",
            vol(&made)
        );
        assert_eq!(said(&warnings), [], "{past:?}");
    }
}

/// A move that ends where its neighbour does leaves nothing, and says nothing.
#[test]
fn a_move_up_to_the_end_says_nothing() {
    for p in parts() {
        if p.name == "bar" {
            continue;
        }
        let f = face_at(&p.body, p.at);
        let motion = Motion::Offset(mm(p.from));
        let reach = with_cx(|cx| move_reach(&p.body, &[f], motion, cx)).unwrap();
        assert!(
            reach.ends.is_empty() && reach.decided(),
            "{}: {reach:?}",
            p.name
        );
        for call in CALLS {
            let made = moved(call, &p.body, f, p.from, PastEnd::Stop, Proofs::Sample);
            if let Ok((_, warnings)) = made {
                assert_eq!(said(&warnings), [], "{}, {call}", p.name);
            }
        }
    }
}

/// The question before the move names the same place as the warning after it, how far the face goes until then,
/// and which faces would have to go along.
#[test]
fn the_reach_of_a_move_is_told_before_it_is_made() {
    for p in parts() {
        for (form, b, f) in forms(&p) {
            let case = format!("{}, {form}", p.name);
            let motion = Motion::Offset(mm(p.by));
            let reach = with_cx(|cx| move_reach(&b, &[f], motion, cx)).unwrap();
            assert!(reach.decided(), "{case}: {:?}", reach.undecided);
            let [end] = &reach.ends[..] else {
                panic!("{case}: {:?}", reach.ends)
            };
            assert_eq!((end.face, end.left), (f, p.left), "{case}");
            let from = end.from.mm();
            assert!(
                (from - p.from).abs() < 1e-6,
                "{case}: {from} for {}",
                p.from
            );
            let (_, warnings) = moved("local", &b, f, p.by, PastEnd::Stop, Proofs::Sample).unwrap();
            if p.name == "notch" {
                assert_eq!(standing(&warnings, f), [end.past], "{case}");
            } else {
                assert!(warnings.contains(&end.warning()), "{case}: {warnings:?}");
            }
        }
    }
    let ask = |p: &Part| {
        let f = face_at(&p.body, p.at);
        let motion = Motion::Offset(mm(p.by));
        let reach = with_cx(|cx| move_reach(&p.body, &[f], motion, cx)).unwrap();
        reach.ends[0]
            .along
            .iter()
            .map(|a| (a.face, a.by))
            .collect::<Vec<_>>()
    };
    // The leaning wall beside the bar's flat one.
    let p = bar();
    let leaning = face_at(&p.body, [6.0, 7.28, 5.0]);
    assert_eq!(ask(&p), [(leaning, AlongBy::NoSingleDistance)]);
    // The upright step at x = 20, level with the notch's wall when that is at 24.
    let p = notch();
    let riser = face_at(&p.body, [20.0, 10.0, 67.0]);
    let [(f, AlongBy::Offset(by))] = ask(&p)[..] else {
        panic!("{:?}", ask(&p))
    };
    assert!(f == riser && (by.mm() + 4.0).abs() < 1e-9, "{by:?}");
}

/// A piece of the neighbour that an edge was drawn on is no end of it, and changes nothing.
#[test]
fn a_drawn_line_is_no_end() {
    let p = wall("wall", 1.0);
    let knife = slab([-50.0, -7.0, -50.0], [50.0, 60.0, 400.0]);
    let edges = scx_boolean::Imprint::Edges;
    let b = with_cx(|cx| scx_boolean::imprint(&p.body, &knife, edges, cx))
        .unwrap()
        .body;
    assert!(b.faces().len() > p.body.faces().len());
    let f = face_at(&b, p.at);
    let (made, warnings) = moved("local", &b, f, p.by, PastEnd::Stop, Proofs::Prove).unwrap();
    assert!((vol(&made) - vol(&b) - p.stop).abs() < 1e-6);
    assert_eq!(said(&warnings), [(Entity::Face(f), p.left)]);
}

/// A rectangle drawn across the fold parts the edge at which the pocket's roof ends, and the first piece lies beside the
/// moved wall's side. The same body comes out as without it, for a rise of any slope.
#[test]
fn a_rectangle_drawn_across_the_fold_changes_nothing() {
    for s in [0.5, 0.9, 2.0] {
        let p = pocket("pocket", s);
        let knife = slab([17.0, 8.0, 55.0], [30.0, 12.0, 400.0]);
        let edges = scx_boolean::Imprint::Edges;
        let b = with_cx(|cx| scx_boolean::imprint(&p.body, &knife, edges, cx))
            .unwrap()
            .body;
        assert!(b.faces().len() > p.body.faces().len());
        let f = face_at(&b, p.at);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = moved("offset_faces", &b, f, p.by, PastEnd::Stop, proofs);
            let (made, warnings) = made.unwrap_or_else(|e| panic!("{s}: {e}"));
            assert!((vol(&made) - vol(&b) - p.stop).abs() < 1e-6, "{s}");
            assert_eq!(said(&warnings), [(Entity::Face(f), p.left)], "{s}");
            sound("drawn across", &made);
        }
    }
}

/// The reading is paid for and stops when asked to.
#[test]
fn the_reading_is_paid_and_stops() {
    let p = bar();
    let f = face_at(&p.body, p.at);
    let motion = Motion::Offset(mm(p.by));
    let doc = Document::default();
    let run = |settings: Settings, stop: &Stop| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        move_reach(&p.body, &[f], motion, &mut cx)
    };
    // The least grant that is enough, by halves: one less is not.
    let (mut short, mut enough) = (0_u64, 1_u64 << 20);
    assert!(run(Settings::new().with_budget(enough), &Stop::new()).is_ok());
    while enough - short > 1 {
        let half = short.midpoint(enough);
        match run(Settings::new().with_budget(half), &Stop::new()) {
            Ok(_) => enough = half,
            Err(e) => {
                assert!(format!("{e:?}").contains("Exhausted"), "{e:?}");
                short = half;
            }
        }
    }
    assert!(short > 0);
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(Settings::new(), &stop).err(),
        Some(scx_local::LocalError::Stopped)
    );
}

/// A plate 36 x 20 x 10 whose front is level at y = 0 up to a wall that comes forward by 1 in 6. That wall's far end, at
/// x = 36, is `low` forward at z = 0 and `high` at z = 10. `within` it is a pocket in a larger block.
fn plate([low, high]: [f64; 2], within: bool) -> Brep {
    let far = 36.0;
    let at = |c: f64, z: f64| {
        let corner = |x: f64, y: f64| Point3::new(x, y, z);
        [
            corner(far - 6.0 * c, 0.0),
            corner(far, -c),
            corner(far, 0.0),
        ]
    };
    let corners = [at(low, 0.0), at(high, 10.0)].concat();
    let rings = [
        vec![2, 1, 0],
        vec![3, 4, 5],
        vec![0, 1, 4, 3],
        vec![1, 2, 5, 4],
        vec![2, 0, 3, 5],
    ];
    let wedge = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    let plate = union(&slab([0.0; 3], [far, 20.0, 10.0]), &wedge);
    if within {
        cut(&slab([-20.0, -20.0, -10.0], [80.0, 40.0, 20.0]), &plate)
    } else {
        plate
    }
}

/// `body` with the lines drawn on it where the plane z = 5 cuts it.
fn drawn(body: &Brep) -> Brep {
    let knife = slab([-50.0, -50.0, 5.0], [100.0, 100.0, 90.0]);
    let edges = scx_boolean::Imprint::Edges;
    with_cx(|cx| scx_boolean::imprint(body, &knife, edges, cx))
        .unwrap()
        .body
}

/// The volume that `made` adds to the plate or, for a pocket, takes from the block.
fn change(was: &Brep, made: &Brep, within: bool) -> f64 {
    let more = vol(made) - vol(was);
    if within { -more } else { more }
}

/// The lip that forms as the end is passed bit by bit is followed on when the last of the neighbour goes. Pushed out by d
/// the front takes the neighbour's end from d = 1 on and is past all of it at 3. The lip has the section 3 (d - c)^2 at the
/// height where the end is c forward, c from 3 to 1 over 10 of height: 5 (d - 1)^3 in all, less 5 (d - 3)^3 past 3.
#[test]
fn a_lip_goes_on_when_the_last_of_the_neighbour_is_gone() {
    for within in [false, true] {
        let whole = plate([3.0, 1.0], within);
        let lines = drawn(&whole);
        assert!(lines.faces().len() > whole.faces().len());
        for (form, b) in [("whole", &whole), ("drawn", &lines)] {
            let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
            let fronts = |b: &Brep| {
                let mut all = vec![face_at(b, [5.0, 0.0, 2.0]), face_at(b, [5.0, 0.0, 8.0])];
                all.dedup();
                all
            };
            for d in [1.5_f64, 2.5, 2.999, 3.0, 3.001, 4.0] {
                // The level plate, the wedge still ahead of the front, less the wedge there was.
                let ahead = 5.0 * fmath::powi((3.0 - d).max(0.0), 3);
                let lip = 5.0 * (fmath::powi(d - 1.0, 3) - fmath::powi((d - 3.0).max(0.0), 3));
                let want = 360.0 * d + ahead + lip - 130.0;
                for (kind, b) in [("planes", b), ("nets", &nets)] {
                    let by = if within { -d } else { d };
                    let asks: Vec<_> = fronts(b).into_iter().map(|f| (f, mm(by))).collect();
                    let faces: Vec<_> = asks.iter().map(|a| a.0).collect();
                    let case = format!("within {within}, {form}, {kind}, {d}");
                    let made = with_cx(|cx| {
                        offset_faces_with(b, &asks, Join::Extend, PastEnd::Stop, cx)
                            .map(|m| (m.body, m.report.warnings))
                            .map_err(|e| format!("{e:?}"))
                    });
                    let moved = with_cx(|cx| {
                        let by = Motion::Offset(mm(by));
                        scx_local::move_faces_with(b, &faces, by, PastEnd::Stop, cx)
                            .map(|m| (m.body, m.report.warnings))
                            .map_err(|e| format!("{e:?}"))
                    });
                    for (call, made) in [("offset", made), ("local", moved)] {
                        let (made, warnings) =
                            made.unwrap_or_else(|e| panic!("{case}, {call}: {e}"));
                        let got = change(b, &made, within);
                        assert!(
                            (got - want).abs() < 1e-5,
                            "{case}, {call}: {got} for {want}"
                        );
                        assert!(!said(&warnings).is_empty(), "{case}, {call}");
                        sound(&case, &made);
                    }
                }
            }
        }
    }
}

/// Where the neighbour ends all at once no lip has formed: the next face takes over, the plate's side, and nothing is said of
/// the plate. As a pocket the same.
#[test]
fn past_a_neighbour_that_ends_all_at_once_the_next_face_takes_over() {
    for within in [false, true] {
        let b = plate([3.0, 3.0], within);
        let f = face_at(&b, [5.0, 0.0, 2.0]);
        for d in [2.999, 3.0, 3.001, 4.0] {
            let c = f64::min(d, 3.0);
            // The front goes on to x = 18 + 6 c; the wedge had 270.
            let want = 10.0 * (36.0 * d + 3.0 * (3.0 - c) * (3.0 - c)) - 270.0;
            for call in CALLS {
                let case = format!("within {within}, {d}, {call}");
                let by = if within { -d } else { d };
                let made = moved(call, &b, f, by, PastEnd::Stop, Proofs::Prove);
                let (made, warnings) = made.unwrap_or_else(|e| panic!("{case}: {e}"));
                let got = change(&b, &made, within);
                assert!((got - want).abs() < 1e-5, "{case}: {got} for {want}");
                if !within {
                    assert_eq!(said(&warnings), [], "{case}");
                }
                sound(&case, &made);
            }
        }
    }
}

/// One move of `f` with a grant, a stop and a trace of the caller's: its work and volume.
fn paid(
    call: &str,
    (body, f, by): (&Brep, FaceId, f64),
    (past, grant): (PastEnd, u64),
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<(u64, Brep), ErrorKind> {
    let settings = Settings::new().with_budget(grant);
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, trace);
    let motion = Motion::Offset(mm(by));
    match call {
        "offset_faces" => offset_faces_with(body, &[(f, mm(by))], Join::Extend, past, cx)
            .map(|d| (d.report.work, d.body))
            .map_err(|e| e.kind()),
        "direct" => direct::move_faces_with(body, &[f], motion, past, cx)
            .map(|d| (d.report.work, d.body))
            .map_err(|e| e.kind()),
        _ => scx_local::move_faces_with(body, &[f], motion, past, cx)
            .map(|d| (d.report.work, d.body))
            .map_err(|e| e.kind()),
    }
}

/// A move that stops where the one before the choice went on is made twice, on one grant. With the work it reports it is
/// made; with one unit less, and with any part of it, it ends as a spent grant and as nothing else. (The walls under a rise
/// and the posts need a little more than the work told, as they did before there was a choice.)
#[test]
fn a_move_that_stops_is_made_on_one_grant() {
    let free = Stop::new();
    for p in [roof(), step(), bar(), hollow("hollow", 1.5)] {
        let f = face_at(&p.body, p.at);
        let of = (&p.body, f, p.by);
        for call in CALLS {
            let run = |grant| paid(call, of, (PastEnd::Stop, grant), &free, &NoTrace);
            let (whole, _) = run(u64::MAX).unwrap();
            let case = format!("{}, {call}: {whole}", p.name);
            let (again, made) = run(whole).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(again, whole, "{case}");
            assert!((vol(&made) - vol(&p.body) - p.stop).abs() < 1e-5, "{case}");
            let parts = (0..24).map(|k| whole * k / 24);
            for grant in parts.chain([whole - 1]) {
                let got = run(grant).map(|m| m.0);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{case}, {grant}");
            }
        }
    }
}

/// Sets the stop at the event of this number.
struct StopAt<'a>(&'a Stop, usize, AtomicUsize);

impl Trace for StopAt<'_> {
    fn event(&self, _: Event) {
        if self.2.fetch_add(1, Relaxed) == self.1 {
            self.0.set();
        }
    }
}

/// A stop set before the move or at any step of it ends it as a stop, in the first making and in the second.
#[test]
fn a_move_that_stops_at_an_end_ends_when_told_to() {
    let mut told = 0;
    for p in [roof(), bar()] {
        let f = face_at(&p.body, p.at);
        let of = (&p.body, f, p.by);
        for call in CALLS {
            let run = |at: usize| {
                let stop = Stop::new();
                let trace = StopAt(&stop, at, AtomicUsize::new(0));
                let made = paid(call, of, (PastEnd::Stop, u64::MAX), &stop, &trace);
                (made.map(|m| m.0), trace.2.into_inner())
            };
            let (made, steps) = run(usize::MAX);
            assert!(made.is_ok(), "{}, {call}", p.name);
            // A move whose steps aren't told has only the stop before it.
            told += steps;
            // The last steps may be told after the last look at the stop.
            for at in 0..steps {
                let (made, _) = run(at);
                let late = made.is_ok() && at + 2 >= steps;
                assert!(
                    late || made == Err(ErrorKind::Cancelled),
                    "{}, {call}, {at} of {steps}: {made:?}",
                    p.name
                );
            }
            let stop = Stop::new();
            stop.set();
            let made = paid(call, of, (PastEnd::Stop, u64::MAX), &stop, &NoTrace);
            assert_eq!(made.map(|m| m.0), Err(ErrorKind::Cancelled), "{call}");
        }
    }
    assert!(told > 0);
}

/// Where the place asked is by less than the resolution short of the neighbour's end, or past it, the move is refused as
/// before there was a choice, or it is made right: it never stops at a wall thinner than the resolution.
#[test]
fn a_hair_off_the_end_a_move_is_right_or_refused_as_before() {
    for p in parts() {
        let was = vol(&p.body);
        for (form, b, f) in forms(&p) {
            for off in [-1.1e-5, -5e-6, -2e-7, 2e-7, 5e-6, 1.1e-5] {
                let by = p.from + off;
                for call in CALLS {
                    let case = format!("{}, {form}, {call}, {off:e}", p.name);
                    let run = |past| moved(call, &b, f, by, past, Proofs::Sample);
                    let (stop, before) = (run(PastEnd::Stop), run(PastEnd::AsBefore));
                    match (stop, before) {
                        (Ok((made, _)), Ok((old, _))) => {
                            // They part by what is past the end, which is thinner than the resolution.
                            assert!((vol(&made) - vol(&old)).abs() < 1e-3, "{case}");
                            sound(&case, &made);
                        }
                        (Err(e), Err(old)) => assert_eq!(e, old, "{case}"),
                        // By more than the resolution past the end it stops there, where it was refused before.
                        (Ok((made, _)), Err(old)) => {
                            assert!(off.abs() > 1e-5, "{case}: {} more: {old}", vol(&made) - was);
                            sound(&case, &made);
                        }
                        (Err(e), Ok(_)) => panic!("{case}: {e}"),
                    }
                }
            }
        }
    }
}

/// A prepared move takes the choice as the plain one does, and stops where none is given.
#[test]
fn a_prepared_move_has_the_choice() {
    for p in [roof(), step(), bar()] {
        let f = face_at(&p.body, p.at);
        let motion = Motion::Offset(mm(p.by));
        with_cx(|cx| {
            let plan = direct::prepare(&p.body, &[f], cx).unwrap();
            let plain = plan.apply(motion, cx).unwrap();
            assert!((vol(&plain.body) - vol(&p.body) - p.stop).abs() < 1e-5);
            assert_eq!(said(&plain.report.warnings), [(Entity::Face(f), p.left)]);
            for past in [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore] {
                let own = direct::move_faces_with(&p.body, &[f], motion, past, cx);
                match (plan.apply_with(motion, past, cx), own) {
                    (Ok(a), Ok(b)) => {
                        let case = format!("{}, {past:?}", p.name);
                        assert!((vol(&a.body) - vol(&b.body)).abs() < 1e-9, "{case}");
                        assert_eq!(a.report.warnings, b.report.warnings, "{case}");
                    }
                    (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind()),
                    (a, b) => panic!("{}, {past:?}: {} {}", p.name, a.is_ok(), b.is_ok()),
                }
            }
        });
    }
}

/// The room round a step and round a pocket under a rise along it: the same face moves the other way, and what it leaves is said
/// there too, a gap for stock. A step climbed whole says nothing only where it stands in the open.
#[test]
fn what_stays_is_said_from_the_other_side_too() {
    for p in [step(), roof(), pocket("pocket", 0.5), post("post", 0.5)] {
        let room = cut(&slab([-90.0; 3], [390.0; 3]), &p.body);
        let f = face_at(&room, p.at);
        let was = vol(&room);
        let left = match p.left {
            LeftAtEnd::Stock => LeftAtEnd::Gap,
            LeftAtEnd::Gap => LeftAtEnd::Stock,
        };
        for call in CALLS {
            let case = format!("{}, {call}", p.name);
            let (made, warnings) = moved(call, &room, f, -p.by, PastEnd::Stop, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{case}: {e}"));
            // To the accuracy of a volume of 480 cubed.
            assert!((vol(&made) - was + p.stop).abs() < 1e-3, "{case}");
            assert_eq!(said(&warnings), [(Entity::Face(f), left)], "{case}");
            sound(&case, &made);
        }
    }
}

/// Two faces moved together answer alike in either order of the picks: a wall under a rise, and the far side of the part.
#[test]
fn the_order_of_the_picks_does_not_matter() {
    let p = wall("wall", 0.5);
    let (f, far) = (face_at(&p.body, p.at), face_at(&p.body, [40.0, 0.0, 30.0]));
    let run = |asks: &[(FaceId, f64)], past| {
        let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
        with_cx(|cx| offset_faces_with(&p.body, &asks, Join::Extend, past, cx))
            .map(|d| (vol(&d.body), d.report.warnings))
            .map_err(|e| e.kind())
    };
    for past in [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore] {
        let one = run(&[(f, p.by), (far, -1.0)], past);
        let two = run(&[(far, -1.0), (f, p.by)], past);
        match (one, two) {
            (Ok(a), Ok(b)) => {
                assert!((a.0 - b.0).abs() < 1e-8, "{past:?}");
                assert_eq!(a.1, b.1, "{past:?}");
            }
            (a, b) => assert_eq!(a.map(|m| m.1), b.map(|m| m.1), "{past:?}"),
        }
    }
}

/// The reading grows as the outline it walks: four times the corners, no more than about four times the work. The plate has
/// the valley of [`roof`] over one end and a rounded far end in `n` flats; and with lines drawn across it, `n` pieces are one face.
#[test]
fn the_reading_grows_with_the_outline() {
    let least = |b: &Brep, faces: &[FaceId], by: f64| {
        let doc = Document::default();
        let enough = |grant: u64| {
            let (settings, stop) = (Settings::new().with_budget(grant), Stop::new());
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match move_reach(b, faces, Motion::Offset(mm(by)), cx) {
                Ok(reach) => {
                    assert!(!reach.ends.is_empty(), "{reach:?}");
                    true
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted);
                    false
                }
            }
        };
        let (mut short, mut top) = (0_u64, 1_u64 << 24);
        assert!(enough(top));
        while top - short > 1 {
            let half = short.midpoint(top);
            if enough(half) {
                top = half;
            } else {
                short = half;
            }
        }
        top
    };
    // A step 10 high over a tread that ends at x = 10, its far end round about x = 20.
    let round = |n: u32| {
        let mut plan = vec![[0.0, 10.0], [0.0, -10.0]];
        for k in 0..=n {
            let a = std::f64::consts::PI * (f64::from(k) / f64::from(n) - 0.5);
            plan.push([20.0 + 10.0 * fmath::cos(a), 10.0 * fmath::sin(a)]);
        }
        let all = extrude_xy(polygon(&plan), 0.0, 10.0);
        let b = cut(&all, &slab([-1.0, -11.0, 7.0], [10.0, 11.0, 11.0]));
        let f = face_at(&b, [20.0, 0.0, 10.0]);
        (b, vec![f])
    };
    let lined = |n: u32| {
        let mut b = round(8).0;
        for k in 0..n {
            let x = 12.0 + 7.0 * f64::from(k) / f64::from(n);
            let knife = slab([x, -50.0, 9.0], [90.0, 50.0, 50.0]);
            let edges = scx_boolean::Imprint::Edges;
            b = with_cx(|cx| scx_boolean::imprint(&b, &knife, edges, cx))
                .unwrap()
                .body;
        }
        let top = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(p, out)| out.z > 0.999 && p.z > 9.999)
        };
        let faces: Vec<_> = b.faces().filter(top).map(scx_brep::Face::id).collect();
        assert!(faces.len() > n as usize, "{}", faces.len());
        (b, faces)
    };
    for (what, few, many) in [
        ("round", round(24), round(96)),
        ("lines", lined(8), lined(32)),
    ] {
        let few = least(&few.0, &few.1, -4.0);
        let many = least(&many.0, &many.1, -4.0);
        assert!(many < 5 * few, "{what}: {few} and {many}");
    }
}

/// A block 40 x 40 x 20 whose top edge at x = 40 has a chamfer of 10, and a pocket under it with its floor at z = 6. The
/// floor goes up by 12: 2 past the top of its shorter wall at z = 16 and up to 18, over the chamfer.
fn under_a_chamfer() -> (Brep, FaceId) {
    let line = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [30.0, 20.0],
        [0.0, 20.0],
    ];
    let block = xz(&line, 0.0, 40.0);
    let body = cut(&block, &slab([24.0, 14.0, 6.0], [36.0, 26.0, 30.0]));
    let f = face_at(&body, [30.0, 20.0, 6.0]);
    (body, f)
}

/// All that a call answers to a request: the move by each of the three calls, and the reach asked before it.
fn answers(body: &Brep, picks: &[FaceId], by: f64, past: PastEnd) -> [Result<f64, String>; 4] {
    let motion = Motion::Offset(mm(by));
    let asks: Vec<_> = picks.iter().map(|&f| (f, mm(by))).collect();
    let of = |made: Result<Brep, String>| made.map(|b| vol(&b) - vol(body));
    [
        of(
            with_cx(|cx| offset_faces_with(body, &asks, Join::Extend, past, cx))
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}")),
        ),
        of(
            with_cx(|cx| direct::move_faces_with(body, picks, motion, past, cx))
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}")),
        ),
        of(
            with_cx(|cx| scx_local::move_faces_with(body, picks, motion, past, cx))
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}")),
        ),
        with_cx(|cx| move_reach(body, picks, motion, cx))
            .map(|r| f64::from(u8::try_from(r.ends.len()).unwrap()))
            .map_err(|e| format!("{e:?}")),
    ]
}

/// A face named twice, or one that is not of the body, is refused by name whatever the count: also with more names than the
/// body has faces, and never made as something else.
#[test]
fn a_request_that_is_none_is_refused_and_not_made_another_way() {
    let (body, f) = under_a_chamfer();
    let n = body.faces().len();
    let once = answers(&body, &[f], 12.0, PastEnd::Stop);
    assert!(once.iter().all(Result::is_ok), "{once:?}");
    let last = body.faces().map(scx_brep::Face::id).max().unwrap();
    let strange = roof().body;
    let strange = strange.faces().map(scx_brep::Face::id).chain(
        // Ids of a body with more faces than this one has.
        drawn(&strange)
            .faces()
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>(),
    );
    let strange = strange
        .filter(|&g| g > last && body.face(g).is_none())
        .max();
    for past in PastEnd::OFFERED {
        for count in [2, n - 1, n, n + 1, 64] {
            for got in answers(&body, &vec![f; count], 12.0, past) {
                let e = got.expect_err("a face named twice");
                assert!(e.contains("Repeated"), "{past:?}, {count}: {e}");
            }
        }
        if let Some(g) = strange {
            for got in answers(&body, &[f, g], 12.0, past) {
                let e = got.expect_err("a face of another body");
                assert!(e.contains("NoFace"), "{past:?}: {e}");
            }
        }
    }
}

/// The picks are paid for as they are read, and the stop is heard, also where there is nothing to read: with every face
/// picked, with none that moves, and with one that turns.
#[test]
fn the_picks_are_paid_for_before_they_are_read() {
    let body = slab([0.0; 3], [10.0; 3]);
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let turn = Motion::Rotate {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::new(1.0, 0.0, 0.0).normalized().unwrap(),
        angle: 0.1,
    };
    let asks = [
        (all.clone(), Motion::Offset(mm(2.0))),
        (all.clone(), Motion::Offset(mm(0.0))),
        (vec![all[0]], turn),
    ];
    let set = Stop::new();
    set.set();
    for (picks, by) in asks {
        let reach = |grant, stop: &Stop| {
            let settings = Settings::new().with_budget(grant);
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let made = move_reach(&body, &picks, by, cx).map(|_| ());
            (made.map_err(|e| e.kind()), scratch.charged())
        };
        let free = Stop::new();
        let (made, work) = reach(u64::MAX, &free);
        assert!(made.is_ok() && work >= picks.len() as u64, "{work}");
        assert_eq!(reach(work, &free).0, Ok(()));
        for grant in 0..work {
            assert_eq!(
                reach(grant, &free).0,
                Err(ErrorKind::Exhausted),
                "{grant} of {work}"
            );
        }
        assert_eq!(reach(u64::MAX, &set).0, Err(ErrorKind::Cancelled));
    }
}

/// A move cut short at any grant tells no more work as unreported than it charged, in the first making and in the second.
#[test]
fn a_spent_grant_charges_what_it_tells() {
    let (body, f) = under_a_chamfer();
    let free = Stop::new();
    let settings = |grant| Settings::new().with_budget(grant);
    for call in CALLS {
        let (whole, _) = paid(
            call,
            (&body, f, 12.0),
            (PastEnd::Stop, u64::MAX),
            &free,
            &NoTrace,
        )
        .unwrap();
        for k in 0..64 {
            let (doc, mut scratch, grant) = (Document::default(), Scratch::new(), whole * k / 64);
            let settings = settings(grant);
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &free, &NoTrace);
            let by = Motion::Offset(mm(12.0));
            let kind = match call {
                "offset_faces" => {
                    offset_faces_with(&body, &[(f, mm(12.0))], Join::Extend, PastEnd::Stop, cx)
                        .map(|_| ())
                        .map_err(|e| e.kind())
                }
                "direct" => direct::move_faces_with(&body, &[f], by, PastEnd::Stop, cx)
                    .map(|_| ())
                    .map_err(|e| e.kind()),
                _ => scx_local::move_faces_with(&body, &[f], by, PastEnd::Stop, cx)
                    .map(|_| ())
                    .map_err(|e| e.kind()),
            };
            assert_eq!(
                kind,
                Err(ErrorKind::Exhausted),
                "{call}, {grant} of {whole}"
            );
            let (charged, told) = (scratch.charged(), scratch.unreported());
            assert!(
                told <= charged,
                "{call}, {grant} of {whole}: {told} told, {charged} charged"
            );
        }
    }
}

/// Where the end isn't read, one warning at the moved face says that it was not decided, for both choices that are offered. A
/// saved move says nothing of it. Here a plate's top gets three times the resolution past the ledge of a counterbore in it: what would stay is no thicker than that.
#[test]
fn an_end_that_is_not_read_is_said_once() {
    let (_, body, ..) = held().swap_remove(0);
    let top = face_at(&body, [35.0, 35.0, 10.0]);
    let far = -4.0 - 3e-5;
    let by = Motion::Offset(mm(far));
    for past in [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore] {
        let of = |w: &&Warning| w.kind == WarningKind::EndNotDecided;
        let direct = with_cx(|cx| direct::move_faces_with(&body, &[top], by, past, cx)).unwrap();
        let asks = [(top, mm(far))];
        let offset = with_cx(|cx| offset_faces_with(&body, &asks, Join::Extend, past, cx)).unwrap();
        for warnings in [direct.report.warnings, offset.report.warnings] {
            let said: Vec<Entity> = warnings.iter().filter(of).map(|w| w.entity).collect();
            let due = if past == PastEnd::AsBefore {
                vec![]
            } else {
                vec![Entity::Face(top)]
            };
            assert_eq!(said, due, "{past:?}");
        }
    }
}

/// #3183: the top of the step lowered by 2.5 as a translation and as an offset. Stopped it takes 250, cut through also the
/// slope's wedge over the new top, 2.5 long and 0.5 high. scx-local's own move stops there too, and refuses the cut through by
/// name: the route that makes it is this crate's.
#[test]
fn a_step_lowered_by_a_translation_is_the_offset() {
    let p = step();
    let f = face_at(&p.body, p.at);
    let down = Motion::Translate(Vec3::new(0.0, 0.0, -2.5));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (past, due) in [(PastEnd::Stop, 1450.0), (PastEnd::CutThrough, 1443.75)] {
            for by in [down, Motion::Offset(mm(-2.5))] {
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let direct = direct::move_faces_with(&p.body, &[f], by, past, cx).unwrap();
                let made = vol(&direct.body);
                assert!((made - due).abs() < 1e-6, "{past:?}: {made}");
                match scx_local::move_faces_with(&p.body, &[f], by, past, cx) {
                    Ok(local) => {
                        assert_eq!(past, PastEnd::Stop);
                        assert!((vol(&local.body) - due).abs() < 1e-6);
                    }
                    Err(e) => {
                        assert_eq!(past, PastEnd::CutThrough);
                        assert!(format!("{e:?}").contains("PastFold"), "{e:?}");
                    }
                }
            }
        }
    }
}

/// #3183: where the top of the step stops does not hang on lines drawn on the slope: none, one across it, and a rectangle
/// on it that divides the edge at the riser. Lowered by 2.5 it takes 250 from each, and says that the slope stays.
#[test]
fn a_lowered_step_stops_the_same_with_lines_on_the_slope() {
    let p = step();
    let lined = |from: [f64; 3], to: [f64; 3]| {
        let edges = scx_boolean::Imprint::Edges;
        let made = with_cx(|cx| scx_boolean::imprint(&p.body, &slab(from, to), edges, cx));
        let b = made.unwrap().body;
        assert!(b.faces().len() > p.body.faces().len());
        b
    };
    let bodies = [
        ("plain", p.body.clone()),
        (
            "a line across",
            lined([5.0, -5.0, -5.0], [30.0, 15.0, 90.0]),
        ),
        ("a rectangle", lined([5.0, 2.0, 0.0], [30.0, 8.0, 9.0])),
    ];
    for (name, b) in bodies {
        let f = face_at(&b, p.at);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for call in CALLS {
                let made = moved(call, &b, f, -2.5, PastEnd::Stop, proofs);
                let (made, warnings) = made.unwrap_or_else(|e| panic!("{name} {call}: {e}"));
                let got = vol(&made);
                assert!((got - 1450.0).abs() < 1e-6, "{name} {call}: {got}");
                let left = [(Entity::Face(f), LeftAtEnd::Stock)];
                assert_eq!(said(&warnings), left, "{name} {call}");
                sound(name, &made);
            }
        }
    }
}

/// A plate with a rib on it, 10 wide, its foot at x = 25 rounded by 3.
fn rib() -> Brep {
    let both = union(
        &slab([0.0; 3], [40.0, 40.0, 5.0]),
        &slab([15.0, 0.0, 4.0], [25.0, 40.0, 25.0]),
    );
    fillet(&both, &[[25.0, 20.0, 5.0]], 3.0)
}

/// Moves that go past no end: the part, a point of the face and how far it goes out of the material.
fn ordinary() -> Vec<(&'static str, Brep, [f64; 3], [f64; 2])> {
    let plate = || slab([0.0; 3], [40.0, 40.0, 10.0]);
    let up = [0.0, 0.0, 1.0];
    let bore = |r: f64, z: f64| cylinder([20.0, 20.0, z], up, r, 30.0);
    let through = cut(&plate(), &bore(5.0, -5.0));
    let stepped = cut(&through, &bore(8.0, 6.0));
    let sunk = {
        let on = frame([20.0, 20.0, 6.0], up, [1.0, 0.0, 0.0]);
        let cone = with_cx(|cx| {
            scx_make::cone(&on, [mm(5.0), mm(9.0)], mm(4.0), cx)
                .unwrap()
                .body
        });
        cut(&through, &cone)
    };
    let holes = cut(&through, &cylinder([31.0, 20.0, -5.0], up, 3.0, 30.0));
    let boss = union(&plate(), &bore(5.0, 5.0));
    let upright = [
        [0.0, 0.0, 5.0],
        [40.0, 0.0, 5.0],
        [40.0, 40.0, 5.0],
        [0.0, 40.0, 5.0],
    ];
    let rim = [
        [20.0, 0.0, 10.0],
        [40.0, 20.0, 10.0],
        [20.0, 40.0, 10.0],
        [0.0, 20.0, 10.0],
    ];
    let round = fillet(&plate(), &upright, 6.0);
    let tray = fillet(&round, &rim[..1], 2.0);
    let bevel = chamfer(&plate(), &upright, 6.0);
    let dimple = cut(&plate(), &sphere([20.0, 20.0, 12.0], 5.0));
    let rod = cylinder([0.0; 3], up, 6.0, 20.0);
    let cross = cut(
        &plate(),
        &cylinder([20.0, -5.0, 5.0], [0.0, 1.0, 0.0], 3.0, 60.0),
    );
    let slot = {
        let ends = [15.0, 25.0].map(|x| cylinder([x, 20.0, -5.0], up, 4.0, 30.0));
        let middle = slab([15.0, 16.0, -5.0], [25.0, 24.0, 25.0]);
        ends.iter()
            .chain([&middle])
            .fold(plate(), |b, t| cut(&b, t))
    };
    vec![
        (
            "side of a rib over its round",
            rib(),
            [25.0, 20.0, 15.0],
            [-2.0, 2.0],
        ),
        ("top of a rib", rib(), [20.0, 20.0, 25.0], [-2.0, 2.0]),
        ("plate about a rib", rib(), [35.0, 20.0, 5.0], [-1.0, 1.0]),
        ("bore", through.clone(), [25.0, 20.0, 5.0], [-2.0, 2.0]),
        (
            "plate about a bore",
            through,
            [35.0, 20.0, 10.0],
            [-3.0, 3.0],
        ),
        (
            "bore under a counterbore",
            stepped.clone(),
            [25.0, 20.0, 3.0],
            [-2.9, 2.0],
        ),
        (
            "counterbore",
            stepped.clone(),
            [28.0, 20.0, 8.0],
            [-2.0, 2.0],
        ),
        (
            "ledge of a counterbore",
            stepped,
            [26.5, 20.0, 6.0],
            [-3.0, 3.0],
        ),
        ("countersink", sunk, [27.0, 20.0, 8.0], [-1.0, 1.0]),
        ("bore beside a bore", holes, [15.0, 20.0, 5.0], [-2.5, 2.0]),
        ("boss", boss.clone(), [25.0, 20.0, 20.0], [-2.0, 2.0]),
        (
            "top of a boss",
            boss.clone(),
            [20.0, 20.0, 35.0],
            [-3.0, 3.0],
        ),
        ("plate about a boss", boss, [35.0, 20.0, 10.0], [-3.0, 3.0]),
        (
            "side between rounds",
            round.clone(),
            [20.0, 0.0, 5.0],
            [-2.0, 2.0],
        ),
        ("top between rounds", round, [20.0, 20.0, 10.0], [-3.0, 3.0]),
        (
            "side under a round",
            tray.clone(),
            [20.0, 0.0, 5.0],
            [-1.0, 1.0],
        ),
        (
            "side beside a rounded rim",
            tray.clone(),
            [40.0, 20.0, 5.0],
            [-1.0, 1.0],
        ),
        (
            "top of a rounded rim",
            tray,
            [20.0, 20.0, 10.0],
            [-1.0, 1.0],
        ),
        ("side between bevels", bevel, [20.0, 0.0, 5.0], [-2.0, 2.0]),
        ("dimple", dimple.clone(), [20.0, 20.0, 7.0], [-1.0, 1.0]),
        (
            "plate about a dimple",
            dimple,
            [35.0, 35.0, 10.0],
            [-1.0, 1.0],
        ),
        ("side of a rod", rod.clone(), [6.0, 0.0, 10.0], [-2.0, 2.0]),
        ("end of a rod", rod, [0.0, 0.0, 20.0], [-5.0, 5.0]),
        (
            "side with a bore",
            cross.clone(),
            [10.0, 0.0, 5.0],
            [-3.0, 3.0],
        ),
        ("top over a bore", cross, [20.0, 20.0, 10.0], [-1.0, 1.0]),
        (
            "side of a slot",
            slot.clone(),
            [20.0, 24.0, 5.0],
            [-1.0, 1.0],
        ),
        (
            "end of a slot",
            slot.clone(),
            [29.0, 20.0, 5.0],
            [-1.0, 1.0],
        ),
        ("plate about a slot", slot, [35.0, 35.0, 10.0], [-3.0, 3.0]),
    ]
}

/// `b` with its face `f` in another place and at a slant.
fn slanted(b: &Brep, f: FaceId) -> (Brep, FaceId) {
    let i = b.faces().position(|x| x.id() == f).unwrap();
    let to = frame([3.0, -7.0, 11.0], [0.3, -0.5, 0.7], [0.7, 0.7, 0.2]).to_affine();
    let doc = Document::default();
    let mut edit = b.edit();
    edit.transform(&to, &doc).unwrap();
    let made = edit.finish(&doc).map_err(|_| ()).unwrap().0;
    let g = made.faces().nth(i).unwrap().id();
    (made, g)
}

/// An ordinary move goes past no end, and that is told: a bore made larger or smaller, a wall between rounds, a plate about a boss. The
/// same as spline copies and at a slant. Nothing is said of it when it is made.
#[test]
fn an_ordinary_move_is_not_left_undecided() {
    let mut open = Vec::new();
    for (name, body, at, by) in ordinary() {
        let f = face_at(&body, at);
        let i = body.faces().position(|x| x.id() == f).unwrap();
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let g = nets.faces().nth(i).unwrap().id();
        let (turned, h) = slanted(&body, f);
        for (form, b, f) in [
            ("as it is", &body, f),
            ("nets", &nets, g),
            ("slanted", &turned, h),
        ] {
            for d in by {
                let told = with_cx(|cx| move_reach(b, &[f], Motion::Offset(mm(d)), cx)).unwrap();
                if !told.decided() || !told.ends.is_empty() {
                    open.push(format!(
                        "{name}, {form}, {d}: {} {}",
                        told.ends.len(),
                        told.undecided.len()
                    ));
                }
            }
        }
        for d in by {
            for call in CALLS {
                if let Ok((_, said)) = moved(call, &body, f, d, PastEnd::Stop, Proofs::Sample)
                    && said.iter().any(|w| w.kind == WarningKind::EndNotDecided)
                {
                    open.push(format!("{name}, {call}, {d}: said"));
                }
            }
        }
    }
    assert!(open.is_empty(), "{}:\n{}", open.len(), open.join("\n"));
}

/// A bore made larger than the ledge around it goes past the ledge's end. That is not decided, and is said; short of the
/// end it is, also where the ledge that stays is narrow. One of a second bore that grows as well counts where it gets to.
#[test]
fn a_bore_that_passes_its_ledge_is_said() {
    let up = [0.0, 0.0, 1.0];
    let plate = slab([0.0; 3], [40.0, 40.0, 10.0]);
    let bore = |x: f64, z: f64, r: f64| cylinder([x, 20.0, z], up, r, 30.0);
    let stepped = cut(&cut(&plate, &bore(20.0, -5.0, 5.0)), &bore(20.0, 6.0, 8.0));
    let two = cut(&cut(&plate, &bore(12.0, -5.0, 5.0)), &bore(28.0, -5.0, 5.0));
    let reach = |b: &Brep, f: &[FaceId], d: f64| {
        with_cx(|cx| move_reach(b, f, Motion::Offset(mm(-d)), cx))
            .unwrap()
            .decided()
    };
    for twin in [false, true] {
        let form = |b: &Brep, at: &[[f64; 3]]| {
            let i: Vec<usize> = at
                .iter()
                .map(|&p| b.faces().position(|x| x.id() == face_at(b, p)).unwrap())
                .collect();
            let b = if twin {
                scx_bodyq::nurbs_twin(b, &[]).unwrap().body
            } else {
                b.clone()
            };
            let f: Vec<FaceId> = i.iter().map(|&i| b.faces().nth(i).unwrap().id()).collect();
            (b, f)
        };
        let (b, f) = form(&stepped, &[[25.0, 20.0, 3.0]]);
        for (d, clear) in [
            (1.0, true),
            (2.9, true),
            (2.999, true),
            (3.0, false),
            (3.5, false),
            (6.0, false),
        ] {
            assert_eq!(reach(&b, &f, d), clear, "twin {twin}, by {d}");
        }
        // 16 between the middles, 6 of plate between the bores.
        let (b, f) = form(&two, &[[17.0, 20.0, 5.0], [33.0, 20.0, 5.0]]);
        for (d, one, both) in [
            (2.5, true, true),
            (3.5, true, false),
            (5.9, true, false),
            (6.5, false, false),
        ] {
            assert_eq!(reach(&b, &f[..1], d), one, "twin {twin}, one by {d}");
            assert_eq!(reach(&b, &f, d), both, "twin {twin}, both by {d}");
        }
    }
}

/// A rib's side goes in past a bore along the rib or short of it. The bore counts, as it lies over the side; the plate's
/// edges below do not, though the side's plane passes them as well. The same turned about the side's lower or upper edge.
#[test]
fn what_lies_beside_the_moved_face_is_no_end() {
    let bore = cylinder([21.0, -5.0, 15.0], [0.0, 1.0, 0.0], 1.0, 60.0);
    let body = cut(&rib(), &bore);
    let f = face_at(&body, [25.0, 20.0, 20.0]);
    let i = body.faces().position(|x| x.id() == f).unwrap();
    let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let g = nets.faces().nth(i).unwrap().id();
    let (turned, h) = slanted(&body, f);
    for (form, b, f) in [
        ("planes", &body, f),
        ("nets", &nets, g),
        ("slanted", &turned, h),
    ] {
        for (d, clear) in [
            (2.0, true),
            (2.999, true),
            (3.0, false),
            (5.0, false),
            (6.0, false),
        ] {
            let told = with_cx(|cx| move_reach(b, &[f], Motion::Offset(mm(-d)), cx)).unwrap();
            assert_eq!(told.decided(), clear, "{form}, by {d}: {told:?}");
        }
    }
    for (b, form) in [(&body, "planes"), (&nets, "nets")] {
        let f = b.faces().nth(i).unwrap().id();
        // About the upper edge: over the bore, 10 below, the side gets 10 tan a in. Going in it leaves the circle of the
        // round at the rib's foot, so what lies beside is not told there.
        for (angle, clear) in [(0.1, false), (-0.1, true), (0.5, false)] {
            let by = Motion::Rotate {
                point: Point3::new(25.0, 0.0, 25.0),
                axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
                angle,
            };
            let told = with_cx(|cx| move_reach(b, &[f], by, cx)).unwrap();
            assert_eq!(told.decided(), clear, "{form}, turned by {angle}: {told:?}");
        }
    }
}

/// A shaft 16 long, on it a cone 2 high from `foot` in to 6, and one 2 high from 6 in to 4.
fn coned(foot: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let cone = |z: f64, r: [f64; 2]| {
        let on = frame([0.0, 0.0, z], up, [1.0, 0.0, 0.0]);
        with_cx(|cx| scx_make::cone(&on, r.map(mm), mm(2.0), cx).unwrap().body)
    };
    let shaft = cylinder([0.0; 3], up, foot, 16.0);
    union(
        &union(&shaft, &cone(16.0, [foot, 6.0])),
        &cone(18.0, [6.0, 4.0]),
    )
}

/// Parts with a rim that a flat face passes whole, or an upright wall that ends at a level face: a point of the moved face, how far it goes
/// out of the material, and the volume then.
fn rims() -> Vec<(String, Brep, [f64; 3], f64, f64)> {
    use core::f64::consts::PI;
    let up = [0.0, 0.0, 1.0];
    let plate = || slab([0.0; 3], [40.0, 40.0, 10.0]);
    let rod = cylinder([0.0; 3], up, 6.0, 20.0);
    let bored = cut(&plate(), &cylinder([20.0, 20.0, -5.0], up, 5.0, 30.0));
    let boss = union(&plate(), &cylinder([20.0, 20.0, 5.0], up, 5.0, 30.0));
    let upright = [
        [0.0, 0.0, 5.0],
        [40.0, 0.0, 5.0],
        [40.0, 40.0, 5.0],
        [0.0, 40.0, 5.0],
    ];
    let soft = fillet(&plate(), &upright, 6.0);
    let mut all = Vec::new();
    // Between a round of 2 and its corner, and how far from the corner the middle of that lies. Carried round a circle by Pappus.
    let area = 4.0 - PI;
    let deep = 2.0 * (10.0 - 3.0 * PI) / (3.0 * area);
    let ring = |r: f64| 2.0 * PI * r * area;
    for (kind, blend) in [
        ("bevel", chamfer as fn(&Brep, &[[f64; 3]], f64) -> Brep),
        ("round", fillet),
    ] {
        let mut put = |name: &str,
                       body: &Brep,
                       edge: [f64; 3],
                       at: [f64; 3],
                       by: &[f64],
                       rim: f64,
                       v: &dyn Fn(f64) -> f64| {
            let body = blend(body, &[edge], 2.0);
            for &d in by {
                // A round goes along with the face, a bevel is used up.
                let along = if kind == "round" { rim } else { 0.0 };
                all.push((
                    format!("{name}, {kind}, by {d}"),
                    body.clone(),
                    at,
                    d,
                    v(d) + along,
                ));
            }
        };
        let in_past = [-2.0, -2.001, -2.5, -5.0];
        let out_past = [2.0, 2.001, 2.5, 5.0];
        put(
            "end of a rod",
            &rod,
            [6.0, 0.0, 20.0],
            [0.0, 0.0, 20.0],
            &in_past,
            -ring(6.0 - deep),
            &|d| 36.0 * PI * (20.0 + d),
        );
        put(
            "plate about a bore",
            &bored,
            [25.0, 20.0, 10.0],
            [35.0, 35.0, 10.0],
            &in_past,
            -ring(5.0 + deep),
            &|d| (1600.0 - 25.0 * PI) * (10.0 + d),
        );
        put(
            "plate about a boss",
            &boss,
            [25.0, 20.0, 10.0],
            [35.0, 35.0, 10.0],
            &out_past,
            ring(5.0 + deep),
            &|d| 1600.0 * (10.0 + d) + 25.0 * PI * (25.0 - d),
        );
        put(
            "top with one edge",
            &plate(),
            [20.0, 0.0, 10.0],
            [20.0, 20.0, 10.0],
            &in_past,
            -40.0 * area,
            &|d| 1600.0 * (10.0 + d),
        );
        put(
            "top with a soft rim",
            &soft,
            [20.0, 0.0, 10.0],
            [20.0, 20.0, 10.0],
            &in_past,
            -112.0 * area - ring(6.0 - deep),
            &|d| (1600.0 - (4.0 - PI) * 36.0) * (10.0 + d),
        );
    }
    // Its cones lean in 1 in 1 and then 1 in 2: nothing stands out past the upper one.
    let steep = PI / 3.0 * (49.0 + 42.0 + 36.0) * 2.0;
    let r = 6.5;
    let top = PI / 3.0 * (r * r + r * 6.0 + 36.0);
    all.push((
        "steeper cone".into(),
        coned(7.0),
        [0.0, 0.0, 20.0],
        -3.0,
        784.0 * PI + steep - top,
    ));
    all
}

/// A rim passed whole is no end that something is left at, and that is told: by the reading in every form of the part, and by the move,
/// which makes what a saved one does. A flatter cone past a rim stands out, and stays undecided.
#[test]
fn a_rim_that_is_passed_whole_is_decided() {
    let (mut open, mut built) = (Vec::new(), 0);
    let record = |b: &Brep| scx_record::encode(b).unwrap();
    let same = |a: &Brep, b: &Brep| record(a) == record(b);
    for (name, body, at, by, want) in rims() {
        let f = face_at(&body, at);
        let i = body.faces().position(|x| x.id() == f).unwrap();
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let g = nets.faces().nth(i).unwrap().id();
        let (turned, h) = slanted(&body, f);
        for (form, b, f) in [
            ("as it is", &body, f),
            ("nets", &nets, g),
            ("slanted", &turned, h),
        ] {
            let told = with_cx(|cx| move_reach(b, &[f], Motion::Offset(mm(by)), cx)).unwrap();
            if !told.decided() || !told.ends.is_empty() {
                open.push(format!("{name}, {form}: {told:?}"));
            }
            // By 2 the end lies on the rim's edge. The distances between are made on the part as it is.
            if form != "as it is" && by.fract() != 0.0 {
                continue;
            }
            for call in CALLS {
                let [now, saved] = [PastEnd::Stop, PastEnd::AsBefore]
                    .map(|past| moved(call, b, f, by, past, Proofs::Sample));
                match (now, saved) {
                    (Ok((made, said)), Ok((saved, _))) => {
                        built += 1;
                        let v = vol(&made);
                        if (v - want).abs() > 1e-4 || !same(&made, &saved) {
                            open.push(format!("{name}, {form}, {call}: {v} for {want}"));
                        }
                        if said.iter().any(|w| w.kind == WarningKind::EndNotDecided) {
                            open.push(format!("{name}, {form}, {call}: said"));
                        }
                        sound(&name, &made);
                    }
                    (Err(_), Err(_)) => {}
                    (now, saved) => open.push(format!(
                        "{name}, {form}, {call}: {:?} against {:?}",
                        now.map(|m| vol(&m.0)),
                        saved.map(|m| vol(&m.0))
                    )),
                }
            }
        }
    }
    // The bevelled top with a soft rim is refused by all three calls, as before; the plain move refuses rims with a round.
    assert!(built > 100, "{built}");
    let flat = coned(10.0);
    let top = face_at(&flat, [0.0, 0.0, 20.0]);
    for (by, clear) in [(-1.0, true), (-3.0, false)] {
        let told = with_cx(|cx| move_reach(&flat, &[top], Motion::Offset(mm(by)), cx)).unwrap();
        assert_eq!(told.decided(), clear, "{by}");
    }
    assert!(open.is_empty(), "{}:\n{}", open.len(), open.join("\n"));
}

/// Parts with a hole in the moved face, or a boss on it, that it passes, and how far; the volume with [`PastEnd::Stop`], with what the hole holds left
/// as it is, and without.
fn held() -> Vec<(&'static str, Brep, f64, f64, f64)> {
    use core::f64::consts::PI;
    let up = [0.0, 0.0, 1.0];
    let plate = || slab([0.0; 3], [40.0, 40.0, 10.0]);
    let rod = |z: f64, r: f64, h: f64| cylinder([20.0, 20.0, z], up, r, h);
    let bored = cut(&plate(), &rod(-5.0, 5.0, 30.0));
    let stepped = cut(&bored, &rod(6.0, 8.0, 30.0));
    let slot = slab([20.0, 19.5, 6.0], [50.0, 20.5, 20.0]);
    let round = cut(&plate(), &rod(6.0, 8.0, 30.0));
    let square = cut(&plate(), &slab([14.0, 14.0, 6.0], [26.0, 26.0, 20.0]));
    let island = union(&round, &rod(5.0, 3.0, 3.0));
    let boss = union(&plate(), &rod(5.0, 5.0, 8.0));
    // What the slot, 1 wide, takes in the counterbore's circle.
    let within = 0.5 * 63.75_f64.sqrt() + 64.0 * fmath::asin(0.0625);
    let hole = 25.0 * PI;
    let ring = (64.0 - 25.0) * PI;
    vec![
        (
            "ring",
            stepped.clone(),
            -5.0,
            (1600.0 - hole) * 5.0 + ring,
            (1600.0 - hole) * 5.0,
        ),
        (
            "ring, just",
            stepped.clone(),
            -4.5,
            (1600.0 - hole) * 5.5 + 0.5 * ring,
            (1600.0 - hole) * 5.5,
        ),
        (
            "ring and slot",
            cut(&stepped, &slot),
            -5.0,
            (1600.0 - hole) * 5.0 + ring + 20.0 - within,
            (1600.0 - hole) * 5.0,
        ),
        ("round floor", round, -5.0, 8000.0 + 64.0 * PI, 8000.0),
        ("square floor", square, -5.0, 8144.0, 8000.0),
        (
            "island",
            island,
            -5.0,
            8000.0 + 64.0 * PI + 18.0 * PI,
            8000.0 + 27.0 * PI,
        ),
        ("boss", boss, 5.0, 24000.0 - 50.0 * PI, 24000.0),
    ]
}

/// Stop has no exception for a hole in the moved face, or a boss on it: what lies under its floor, or over its top, stays as it is and is named, by the
/// reading and by the move alike. A slot that leads out of the hole changes nothing. Where that is not built it is refused by name.
#[test]
fn what_a_hole_holds_stays_past_it() {
    let mut wrong = Vec::new();
    let mut built = 0;
    for (name, body, by, stop, before) in held() {
        let f = face_at(&body, [35.0, 35.0, 10.0]);
        let i = body.faces().position(|x| x.id() == f).unwrap();
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let g = nets.faces().nth(i).unwrap().id();
        let (turned, h) = slanted(&body, f);
        for (form, b, f) in [
            ("as it is", &body, f),
            ("nets", &nets, g),
            ("slanted", &turned, h),
        ] {
            let told = with_cx(|cx| move_reach(b, &[f], Motion::Offset(mm(by)), cx)).unwrap();
            let left = if by < 0.0 {
                LeftAtEnd::Stock
            } else {
                LeftAtEnd::Gap
            };
            if !told.decided() || told.ends.is_empty() || told.ends.iter().any(|e| e.left != left) {
                wrong.push(format!("{name}, {form}: {told:?}"));
            }
            for call in CALLS {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (past, want) in [
                        (PastEnd::Stop, stop),
                        (PastEnd::CutThrough, before),
                        (PastEnd::AsBefore, before),
                    ] {
                        // The plain move takes no ledge, floor or top along: it refuses, and so it did before.
                        let alone = call == "local" && past != PastEnd::Stop;
                        // A slot makes the ledge one beside the outside, which stays as before too. So there is no cut through.
                        let slot = name == "ring and slot";
                        let want = if slot { stop } else { want };
                        let what = format!("{name}, {form}, {call}, {proofs:?}, {past:?}");
                        match moved(call, b, f, by, past, proofs) {
                            Ok((made, said)) => {
                                let v = vol(&made);
                                sound(&what, &made);
                                if slot && past == PastEnd::CutThrough {
                                    wrong.push(format!("{what}: {v}"));
                                }
                                let named =
                                    !standing(&said, f).is_empty() || !self::said(&said).is_empty();
                                let undecided =
                                    said.iter().any(|w| w.kind == WarningKind::EndNotDecided);
                                if (v - want).abs() > 1e-4
                                    || undecided
                                    || (past == PastEnd::Stop && !named)
                                {
                                    wrong.push(format!("{what}: {v} for {want}, {said:?}"));
                                }
                                built += usize::from(past == PastEnd::Stop);
                            }
                            Err(_) if alone && past == PastEnd::AsBefore => {}
                            Err(e)
                                if (alone || slot)
                                    && past == PastEnd::CutThrough
                                    && e.contains("PastFold") => {}
                            Err(e) => wrong.push(format!("{what}: {e}")),
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{built} built; {}:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A post's end pulled back into the round at its foot stops at the post's own wall, run on: the round stays as it is, and what stands round the
/// new end is named. Before there was a choice the round took over.
#[test]
fn an_end_past_a_foot_round_leaves_the_round() {
    use core::f64::consts::PI;
    let post = cylinder([20.0, 20.0, 5.0], [0.0, 0.0, 1.0], 5.0, 12.0);
    let body = union(&slab([0.0; 3], [40.0, 40.0, 10.0]), &post);
    let body = fillet(&body, &[[25.0, 20.0, 10.0]], 1.0);
    let top = face_at(&body, [20.0, 20.0, 17.0]);
    // Between the round and its corner, and how far from the corner the middle of that lies.
    let area = 1.0 - PI / 4.0;
    let deep = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let foot = 2.0 * PI * (5.0 + deep) * area;
    let mut wrong = Vec::new();
    for (by, high) in [(-6.5, 0.5), (-7.5, -0.5)] {
        let want = 16000.0 + foot + 25.0 * PI * high;
        for call in CALLS {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match moved(call, &body, top, by, PastEnd::Stop, proofs) {
                    Ok((made, warnings)) => {
                        sound(call, &made);
                        let v = vol(&made);
                        let named =
                            !said(&warnings).is_empty() || !standing(&warnings, top).is_empty();
                        if (v - want).abs() > 1e-4 || !named {
                            wrong.push(format!(
                                "{call}, {proofs:?}, by {by}: {v} for {want}, {warnings:?}"
                            ));
                        }
                    }
                    Err(e) if e.contains("PastFold") => {}
                    Err(e) => wrong.push(format!("{call}, {proofs:?}, by {by}: {e}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}
