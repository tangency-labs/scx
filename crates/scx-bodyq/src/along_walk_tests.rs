// Written for solidcorex. Apache-2.0.
//! What is walked before an edge's first reading is paid for as it is walked (row PF11524): a use
//! of a screw's sweep whose pcurve has thousands of pieces within one of the screw's spans, where
//! no station's own charge ever comes.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Curve2, Line};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Procedural, Screw, Sweep};

use super::*;
use crate::convex_along::{opens_under_half_turn, round_pieces};
use crate::net_use::each_line_tests::closed;
use crate::runs_on::AtEdge;

/// The pieces of the pcurve.
const PIECES: usize = 3000;

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// A radial line turned three radians up `Z`: straight rungs, `u` the turn.
fn stair() -> Surface {
    let rung = Curve::Line(Line::new(Point3::new(4.0, 0.0, 0.0), Vec3::X).unwrap());
    let resolution = Resolution::DEFAULT;
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        6.0,
        ext(0.0, 3.0),
        None,
        resolution,
    )
    .unwrap();
    let sweep = Sweep::new(&rung, ext(0.0, 2.0), screw).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

/// A straight line across the turn from `from` to `to`, half way along the rungs, in [`PIECES`]
/// pieces over `[0, PIECES]`.
fn dense(from: f64, to: f64) -> Curve2 {
    let ends = (0..=PIECES).map(|i| i as f64);
    let knots = [0.0].into_iter().chain(ends).chain([PIECES as f64]);
    let knots = KnotVector::new(1, knots.collect()).unwrap();
    let at = |i: usize| [from + (to - from) * i as f64 / PIECES as f64, 1.0];
    let points = (0..=PIECES).map(at).collect();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// What a walk was asked to pay: how often, and how much.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Asked {
    times: usize,
    units: usize,
}

/// The use read and the edge cut into its first pieces, both paid for: how many pieces, and what
/// each of the two asked. The caller's stop comes at ask `last`.
fn walked(
    surface: &Surface,
    pcurve: &Curve2,
    last: usize,
) -> (Result<usize, BodyqError>, [Asked; 2]) {
    let over = ext(0.0, PIECES as f64);
    let along = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let mut asked = Asked::default();
    let mut pay = |n: usize| {
        asked.times += 1;
        asked.units += n;
        if asked.times > last {
            Err(BodyqError::Cancelled)
        } else {
            Ok(())
        }
    };
    let form = Form::of(surface).unwrap();
    let read = NetUse::paid(form, pcurve, over, Sense::Forward, 1.0, &mut pay);
    let first = asked;
    let used = match read {
        Ok(used) => Side::Net(used),
        Err(e) => return (Err(e), [first, first]),
    };
    let mut edge = Edge::across(&along, over.min(), over.max(), Faces::Same);
    edge.walks = true;
    let mut pay = |n: usize| {
        asked.times += 1;
        asked.units += n;
        if asked.times > last {
            Err(BodyqError::Cancelled)
        } else {
            Ok(())
        }
    };
    let pieces = edge.pieces_paid([&used], &mut pay);
    (pieces.map(|p| p.len()), [first, asked])
}

/// A pcurve of three thousand pieces that meets no station: each list is paid for as it is walked,
/// and wherever the stop comes nothing is walked after it.
#[test]
fn a_dense_use_within_one_span_is_paid_for_and_left_at_a_stop() {
    let (surface, p) = (stair(), dense(1e-3, 2e-3));
    let form = Form::of(&surface).unwrap();
    assert!(form.stored(ParamAxis::U), "the turn's lines are stations");
    assert_eq!(form.steps(ParamAxis::U, 1e-3, 2e-3).count(), 0);
    let (all, [read, cut]) = walked(&surface, &p, usize::MAX);
    assert_eq!(all, Ok(PIECES));
    assert!(read.units >= 4 * PIECES, "{read:?}");
    // the knots again, the sort, and each piece an axis
    let units = cut.units - read.units;
    assert!((4 * PIECES..5 * PIECES).contains(&units), "{units}");
    let middle = usize::midpoint(read.times, cut.times);
    for last in [0, 1, read.times / 2, read.times, middle, cut.times - 1] {
        let (got, [_, asked]) = walked(&surface, &p, last);
        assert_eq!((got, asked.times), (Err(BodyqError::Cancelled), last + 1));
    }
}

/// The same line over the whole turn: a unit more for each station it meets, and no more.
#[test]
fn a_use_across_stations_pays_for_those_it_meets() {
    let surface = stair();
    let form = Form::of(&surface).unwrap();
    let units = |from: f64, to: f64| {
        let (got, [read, cut]) = walked(&surface, &dense(from, to), usize::MAX);
        (got.unwrap(), cut.units - read.units)
    };
    let (_, none) = units(1e-3, 2e-3);
    let (pieces, some) = units(0.1, 2.9);
    let met = form.steps(ParamAxis::U, 0.1, 2.9).count();
    assert!(met > 0 && pieces > PIECES, "{met} {pieces}");
    // each station once, and the second sort of the cuts
    assert_eq!(some - none, met + pieces_and_cuts(met));
}

/// The cuts sorted once more where `met` stations are crossed: the two ends, the knots between, and
/// two either side of each station.
const fn pieces_and_cuts(met: usize) -> usize {
    PIECES + 1 + 2 * met
}

/// A straight pcurve in one piece from `(from, 0)` to `(to, 1)`, over `[0, PIECES]`.
fn straight(from: f64, to: f64) -> Curve2 {
    let end = PIECES as f64;
    let knots = KnotVector::new(1, vec![0.0, 0.0, end, end]).unwrap();
    let points = vec![[from, 0.0], [to, 1.0]];
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// Beside a net that repeats, one straight piece of a pcurve crosses the net's knots on every copy:
/// each crossing is asked for before it is looked for, so wherever the stop comes nothing is walked
/// after it, over sixteen copies and over a thousand.
#[test]
fn a_use_over_many_copies_of_a_net_pays_for_each_line_it_crosses() {
    let surface = Surface::Nurbs(Arc::new(closed(1000)));
    // sixteen copies' thousand knots, the two at the ends not strictly inside
    let met = 16 * 1000 - 1;
    let p = straight(0.25, 16.25);
    let (pieces, [read, cut]) = walked(&surface, &p, usize::MAX);
    assert!(pieces.is_ok_and(|n| n > met), "{met}");
    // the lines, and once each: the pcurve's knots, both sorts, the piece an axis; and two blocks of
    // the last copy's knots past the end
    assert_eq!(cut.times - read.times, met + 5 + 2);
    for last in [read.times + 3, cut.times / 2, cut.times - 1] {
        let (got, [_, asked]) = walked(&surface, &p, last);
        assert_eq!((got, asked.times), (Err(BodyqError::Cancelled), last + 1));
    }
    let (got, [_, asked]) = walked(&surface, &straight(0.25, 1024.25), 5000);
    assert_eq!((got, asked.times), (Err(BodyqError::Cancelled), 5001));
}

/// A list is visited a block at a time, each paid for before it.
#[test]
fn a_list_is_visited_no_further_than_it_is_paid_for() {
    let list: Vec<usize> = (0..1000).collect();
    for (grant, seen) in [(0, 0), (255, 0), (256, 256), (700, 512), (1000, 1000)] {
        let (mut budget, mut visits) = (Budget::new(grant), 0);
        let stop = Stop::new();
        let made = blocks(&list, &mut metered(&mut budget, &stop), |_| visits += 1);
        assert_eq!((made.is_ok(), visits), (grant >= 1000, seen), "{grant}");
    }
}

/// A net over the plane that a straight edge runs through as a zigzag, from side to side of the net in
/// each of its `n` spans: the crossings of two uses' proof are `n - 1` in each span, each paid for
/// before it is looked for. A grant of what is stored ends before the first, and so does a stop.
#[test]
fn a_zigzag_through_a_net_is_paid_for_before_its_crossings_are_looked_for() {
    let n = 64_usize;
    let to = n as f64;
    let knots = || {
        let inner = (0..=n).map(|i| i as f64);
        KnotVector::new(1, [0.0].into_iter().chain(inner).chain([to]).collect()).unwrap()
    };
    let at = |i: usize| if i.is_multiple_of(2) { 0.25 } else { to - 0.25 };
    let net = (0..=n).flat_map(|i| (0..=n).map(move |j| [i as f64, j as f64 - at(i), 0.0]));
    let net = Net::new(n + 1, n + 1, net.collect()).unwrap();
    let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let net = Surface::Nurbs(Arc::new(net));
    let image = (0..=n).map(|i| [i as f64, at(i)]).collect();
    let image = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots(), image, None).unwrap()));
    let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let upright = Surface::Plane(Plane::new(upright));
    let use_of = |k: u32, surface, image| AtEdge {
        face: FaceId::from_raw(k),
        surface,
        image,
        sense: Sense::Forward,
    };
    let a = use_of(0, &net, Some((&image, Sense::Forward)));
    let b = use_of(1, &upright, None);
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let over = ext(0.0, to);

    // what is read before the first proof, on `grant`, the stop told at ask `last`
    let read = |grant: u64, last: usize| {
        let mut budget = Budget::new(grant);
        let mut asked = Asked::default();
        let got = round_pieces(&line, over, [&a, &b], &mut |units| {
            asked.times += 1;
            asked.units += units;
            if asked.times > last {
                return Err(BodyqError::Cancelled);
            }
            Ok(budget.charge(units as u64)?)
        });
        (got.map(|(_, _, first)| first.len()), asked)
    };
    let lines = n * (n - 1);
    let (pieces, all) = read(u64::MAX, usize::MAX);
    assert!(pieces.is_ok_and(|p| p > lines), "{lines}");
    // an ask for each line in each span, and those before the first
    assert!((lines..lines + 8 * n).contains(&all.times), "{all:?}");

    let stored = 3 * n + 10;
    let (got, asked) = read(stored as u64, usize::MAX);
    assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{got:?}");
    // the stored size, and the first block of the image, refused
    assert_eq!(asked.times, 2, "{asked:?}");
    for last in [0, 1, 2, all.times / 2, all.times - 1] {
        let (got, asked) = read(u64::MAX, last);
        assert_eq!((got, asked.times), (Err(BodyqError::Cancelled), last + 1));
    }

    let whole = |grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let said = opens_under_half_turn(&line, over, [&a, &b], &mut budget, stop);
        (said, budget.used())
    };
    // the whole search is not covered by a grant that just falls short of it
    for grant in [stored, stored + lines / 2, all.units - 1] {
        let (said, _) = whole(grant as u64, &Stop::new());
        assert!(
            matches!(said, Err(BodyqError::Exhausted { .. })),
            "{said:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(whole(u64::MAX, &stop), (Err(BodyqError::Cancelled), 0));
}
