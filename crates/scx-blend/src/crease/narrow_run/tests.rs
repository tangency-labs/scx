// Written for solidcorex. Apache-2.0.
//! Which faces of the outline a region is let over, where the step changed every face of the part: the
//! place of each edge decides, not that its faces changed.

use scx_brep::{Changes, Touch};
use scx_num::budget::{Budget, Stop};

use super::*;
use crate::steady_turn::tests::{FAR, FIRST, OTHER, as_spline, part, upright};

const TOL: f64 = 1e-5;
/// Wider than the narrow face (1.342), narrower than the flat on the other side of the pick (2.823).
const SIZE: f64 = 2.0;

/// A chamfer of `d` on the first corner of `body`, or a round where its feet lie `d` off.
fn blend_of(body: &Brep, d: f64, round: bool) -> Round {
    let e = body.edge(upright(body, FIRST)).unwrap();
    let to = |p: [f64; 2]| {
        let v = Vec3::new(p[0] - FIRST[0], p[1] - FIRST[1], 0.0);
        v * (d / v.length())
    };
    let feet = [to(FAR), to(OTHER)];
    // the ball's centre is on the line square to either face at its foot
    let circle = round.then(|| {
        let mid = (feet[0] + feet[1]) * 0.5;
        let centre = mid * (d * d / mid.dot(mid));
        (centre, (centre - feet[0]).length())
    });
    let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let dir = e.end().point() - e.start().point();
    Round {
        chain: 0,
        edge: e.id(),
        ask: 0,
        start: e.start().point(),
        dir: dir * (1.0 / dir.length()),
        feet,
        circle,
        equal_chamfer: None,
        ends: [e.start().id(), e.end().id()],
        faces: [faces[0], faces[1]],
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

/// A step that changed every face of `body`.
fn every(body: &Brep, budget: &mut Budget) -> Reach {
    let mut c = Changes::default();
    c.faces.replaced = body.faces().map(|f| (f.id(), Touch::Boundary)).collect();
    Reach::of(None, &c, budget, &Stop::new()).unwrap()
}

/// The wall after the narrow face.
fn wall(body: &Brep) -> FaceId {
    let e = body.edge(upright(body, FAR)).unwrap();
    let first = upright(body, FIRST);
    let beside = |f: &FaceId| {
        body.face(*f)
            .unwrap()
            .uses()
            .all(|u| u.edge().id() != first)
    };
    e.fins().map(|f| f.face).find(beside).unwrap()
}

fn walked(body: &Brep, r: &Round) -> Vec<FaceId> {
    let mut budget = Budget::unlimited();
    let reach = every(body, &mut budget);
    let found = faces(body, &reach, r, TOL, &mut budget, &Stop::new()).unwrap();
    found.into_iter().collect()
}

/// The narrow face is 1.342 wide. A chamfer goes over its far edge from that size on, and so does a
/// round whose foot would lie past it.
#[test]
fn a_face_is_let_change_only_where_the_region_goes_over_its_edge() {
    let body = part([0.27, 0.27]);
    let width = scx_num::fmath::hypot(FAR[0] - FIRST[0], FAR[1] - FIRST[1]);
    for (d, round, on) in [
        (width - 0.01, false, false),
        (width + 0.01, false, true),
        (SIZE, false, true),
        (width - 0.01, true, false),
        (SIZE, true, true),
    ] {
        let want: Vec<FaceId> = on.then(|| wall(&body)).into_iter().collect();
        assert_eq!(
            walked(&body, &blend_of(&body, d, round)),
            want,
            "{d}, {round}"
        );
    }
    // the same region beside another stretch of the edge's line
    let mut past = blend_of(&body, SIZE, false);
    past.start += past.dir * 12.0;
    assert_eq!(walked(&body, &past), Vec::new());
}

/// A wall that turns away in the middle of the edge and out at one end is not known to turn away.
#[test]
fn a_wall_that_turns_along_the_edge_is_not_followed() {
    for ds in [[0.27, -0.09], [-0.09, 0.27], [0.27, 0.09], [-0.09, -0.09]] {
        let body = part(ds);
        assert_eq!(
            walked(&body, &blend_of(&body, SIZE, false)),
            Vec::new(),
            "{ds:?}"
        );
    }
}

/// The far edge as one line of many poles: the walk pays for each, and stops among them.
#[test]
fn the_walk_pays_for_every_pole_of_the_edges_it_follows() {
    let plain = part([0.27, 0.27]);
    let mut first = None;
    for poles in [8_usize, 256, 32768] {
        let body = as_spline(&plain, upright(&plain, FAR), poles);
        let r = blend_of(&body, SIZE, false);
        let reach = every(&body, &mut Budget::unlimited());
        let walk = |budget: &mut Budget, stop: &Stop| faces(&body, &reach, &r, TOL, budget, stop);
        let clear = Stop::new();
        let mut budget = Budget::unlimited();
        assert!(walk(&mut budget, &clear).unwrap().contains(&wall(&body)));
        let (n, used) = (poles as u64, budget.used());
        let rest = *first.get_or_insert(used - n);
        assert!(used > n && used - n == rest, "{n}: {used}");
        assert!(walk(&mut Budget::new(used), &clear).is_ok());
        let short = walk(&mut Budget::new(used - 1), &clear);
        assert!(short.is_err_and(|e| e.kind() == scx_num::error::ErrorKind::Exhausted));
        let mut budget = Budget::unlimited();
        let half = n / 2;
        let got = crate::trace::stops_after(half, |stop| walk(&mut budget, stop));
        assert_eq!(got, Err(InsertError::Stopped));
        assert!(budget.used() <= half + 4, "{}, not {half}", budget.used());
    }
}
