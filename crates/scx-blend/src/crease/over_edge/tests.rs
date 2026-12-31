// Written for solidcorex. Apache-2.0.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Span, extrude};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::*;

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const TOL: f64 = 1e-5;

/// A prism over a regular polygon of `n` corners about the origin, with `holes` square holes.
fn prism(n: u32, holes: u32) -> Brep {
    bent(n, holes, 1.0)
}

/// [`prism`] with the last corner `out` times as far out as the others.
fn bent(n: u32, holes: u32, out: f64) -> Brep {
    let ring = |c: [f64; 2], r: f64, n: u32| -> Vec<Segment> {
        let at = |i: u32| {
            let (s, k) = fmath::sin_cos(TAU * f64::from(i) / f64::from(n));
            let r = if i + 1 == n { r * out } else { r };
            Point2::new(c[0] + r * k, c[1] + r * s)
        };
        (0..n)
            .map(|i| Segment::line(at(i), at((i + 1) % n)))
            .collect()
    };
    let doc = Document::default();
    let mut fresh = PlainCx::new();
    let mut cx = fresh.cx(&doc);
    let holes = (0..holes)
        .map(|i| ring([f64::from(i) - 0.5 * f64::from(holes), 0.0], 0.3, 4))
        .collect();
    let region = Region::new(ring([0.0; 2], 40.0, n), holes, doc.resolution()).unwrap();
    let mm = Length::from_mm;
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &mut cx)
        .unwrap()
        .body
}

/// The outer boundary of the top, in the order it is made.
fn top(b: &Brep) -> Vec<EdgeId> {
    b.faces()
        .filter(|f| f.uses().all(|u| u.edge().start().point().z > 4.0))
        .flat_map(scx_brep::Face::loops)
        .max_by_key(|l| l.len())
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .collect()
}

fn asked(edges: &[EdgeId]) -> Picks {
    edges.iter().map(|e| (*e, (0, 0))).collect()
}

/// A straight side from `a` to `b`, its other parts those of a side of a block.
fn segment(a: [f64; 2], b: [f64; 2]) -> Side {
    let body = prism(4, 0);
    let picks = asked(&top(&body));
    let mut budget = Budget::unlimited();
    let (_, sides) = outline(&body, &picks, &mut budget, &Stop::new())
        .unwrap()
        .unwrap();
    let at = [a, b].map(|p| Point3::new(p[0], p[1], 0.0));
    let d = unit(at[1] - at[0]).unwrap();
    Side {
        at,
        along: [d, d],
        arc: None,
        ..sides[0]
    }
}

/// The arc swept on past its end is asked, not its chord: this one ends short of the segment by its
/// chord and crosses it on the way.
#[test]
fn an_arc_run_on_meets_what_its_chord_misses() {
    let run = |far: f64| Path {
        from: Point3::new(0.0, 0.0, 0.0),
        out: Vec3::new(1.0, 0.0, 0.0),
        arc: Some((Point3::new(0.0, -0.1, 0.0), 0.1, -UP)),
        far,
    };
    let s = segment([0.092, -0.095], [0.092, -0.05]);
    assert!(s.meets(&run(0.2), UP, TOL));
    assert!(!s.meets(&run(0.1), UP, TOL), "ends before it");
    let past = segment([0.092, -0.05], [0.092, 0.05]);
    assert!(!past.meets(&run(0.2), UP, TOL), "above where it crosses");
}

/// A segment on the path's own line is met where it covers any of the path, its ends in it or not.
#[test]
fn a_segment_along_the_path_is_met_where_it_covers_it() {
    let path = Path {
        from: Point3::new(0.0, 0.0, 0.0),
        out: Vec3::new(1.0, 0.0, 0.0),
        arc: None,
        far: 0.2,
    };
    for (a, b, met) in [
        (-1.0, 1.0, true),
        (1.0, -1.0, true),
        (0.05, 0.1, true),
        (0.1, 1.0, true),
        (-1.0, 0.0, false),
        (0.3, 1.0, false),
    ] {
        let s = segment([a, 0.0], [b, 0.0]);
        assert_eq!(s.meets(&path, UP, TOL), met, "{a} to {b}");
    }
    assert!(segment([0.1, -1.0], [0.1, 1.0]).meets(&path, UP, TOL));
    assert!(!segment([0.3, -1.0], [0.3, 1.0]).meets(&path, UP, TOL));
}

/// Reading the outline is paid as it goes and looks at the stop: a long loop whose last pick is not
/// its own, and a short grant on it, cost what was read and no more.
#[test]
fn an_outline_is_paid_and_stopped_as_it_is_read() {
    let body = prism(600, 0);
    let whole = top(&body);
    let go = Stop::new();
    let read = |picks: &[EdgeId], grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let got = outline(&body, &asked(picks), &mut budget, stop);
        (got.map(|x| x.map(|(_, s)| s.len())), budget.used())
    };
    let (got, _) = read(&whole, u64::MAX, &go);
    assert_eq!(got.unwrap(), Some(600));
    // the last one is an upright: the loop is of the right length and misses late
    let mut late = whole.clone();
    let upright = body
        .edges()
        .find(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .unwrap();
    late[599] = upright.id();
    let (got, used) = read(&late, u64::MAX, &go);
    assert_eq!(got.unwrap(), None);
    assert!(used <= 2 * 602, "{used}");
    for grant in [0, 4, 8, 300] {
        let (got, used) = read(&whole, grant, &go);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        assert!(used <= grant + 1, "{used} of {grant}");
    }
    let stop = Stop::new();
    stop.set();
    let (got, used) = read(&whole, u64::MAX, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    assert!(used <= 1, "{used}");
}

/// A loop of another length is one unit, whatever its edges, and so many holes are one each.
#[test]
fn holes_beside_the_outline_cost_a_unit_each() {
    let body = prism(100, 40);
    let mut some = top(&body);
    some.truncate(50);
    let mut budget = Budget::unlimited();
    let got = outline(&body, &asked(&some), &mut budget, &Stop::new()).unwrap();
    assert!(got.is_none());
    assert!(budget.used() <= 41 + 1, "{}", budget.used());
}

/// Comparing a face written again with what it was is paid use by use and looks at the stop: an edit
/// that names a cap whose edges all stay reads to the end, one that differs in a late edge to there.
#[test]
fn a_face_written_again_is_paid_as_it_is_compared() {
    const N: u32 = 600;
    let body = prism(N, 0);
    let caps: Vec<FaceId> = body
        .faces()
        .filter(|f| f.uses().count() == 600)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 2);
    let of = |cap: FaceId| {
        let mut changes = Changes::default();
        changes.faces.replaced = vec![(cap, scx_brep::Touch::Boundary)];
        changes
    };
    let kept = |out: &Brep, cap: FaceId, stop_at: usize| {
        let mut asked = 0;
        let got = without_rewritten(&body, out, &of(cap), &mut || {
            asked += 1;
            if asked == stop_at {
                return Err(InsertError::Stopped);
            }
            Ok(())
        })
        .map(|c| c.faces.replaced.len());
        (got, asked)
    };
    let (all, asked) = kept(&body, caps[0], usize::MAX);
    assert_eq!(all.unwrap(), 0, "nothing of it changed");
    assert!((600..620).contains(&asked), "{asked}");
    // as many edges, the last corner elsewhere: one of the caps is read from its first
    let other = bent(N, 0, 1.001);
    let late = caps.iter().map(|cap| {
        let (moved, asked) = kept(&other, *cap, usize::MAX);
        assert_eq!(moved.unwrap(), 1, "it did change");
        asked
    });
    let late = late.max().unwrap();
    assert!((590..620).contains(&late), "{late}");
    for at in [1, 4, 300, 600] {
        let (got, asked) = kept(&body, caps[0], at);
        assert!(matches!(got, Err(InsertError::Stopped)), "{at}: {got:?}");
        assert_eq!(asked, at);
    }
    let changes = of(caps[0]);
    let walls: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    for grant in [0, 4, 8, 300] {
        let mut budget = Budget::new(grant);
        let got = beside(&body, &body, &changes, &walls, &mut budget, &Stop::new());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        assert!(budget.used() <= grant + 1, "{} of {grant}", budget.used());
    }
    let mut budget = Budget::unlimited();
    let none = beside(&body, &body, &changes, &[], &mut budget, &Stop::new());
    assert_eq!(none.unwrap(), None);
    let stop = Stop::new();
    stop.set();
    let got = beside(&body, &body, &changes, &[], &mut budget, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
}
