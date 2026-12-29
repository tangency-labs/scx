// Written for solidcorex. Apache-2.0.
//! What a drill along a panel meets ([`drill_path`]), against closed forms of slanted, round,
//! oval and notched rims, on turned, moved and far panels.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::{Region, Segment};

type Loop = Vec<Segment>;
use scx_sheetmetal::{DrillEnd, DrillMeets, DrillPath, NoDrillPath, PanelDrill, drill_path};

const TOL: f64 = 1e-7;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn lp(segments: Vec<Segment>) -> Loop {
    segments
}

fn polygon(at: &[Point2]) -> Loop {
    let n = at.len();
    lp((0..n)
        .map(|i| Segment::line(at[i], at[(i + 1) % n]))
        .collect())
}

fn region(outer: Loop, holes: Vec<Loop>) -> Region {
    Region::new(outer, holes, Resolution::default()).unwrap()
}

fn drill(x: f64, y: f64, angle: f64, radius: f64) -> PanelDrill {
    PanelDrill {
        from: p(x, y),
        along: UnitVec2::from_angle(angle).unwrap(),
        radius,
    }
}

fn path(panel: &Region, d: &PanelDrill) -> DrillPath {
    drill_path(panel, d, TOL, &mut Budget::new(100_000), &Stop::new()).unwrap()
}

fn is(path: &DrillPath, want: &[(f64, f64, DrillMeets)], slack: f64) {
    let got = path.stretches();
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(want) {
        let near = (g.from - w.0).abs() <= slack && (g.to - w.1).abs() <= slack && g.meets == w.2;
        assert!(near, "{g:?} is not {w:?}");
    }
}

use DrillMeets::{Open, Rim, Solid};

#[test]
fn a_square_rim_lets_the_whole_width_out_at_once() {
    let plate = region(
        polygon(&[p(0.0, 0.0), p(60.0, 0.0), p(60.0, 25.0), p(0.0, 25.0)]),
        vec![],
    );
    let through = path(&plate, &drill(-5.0, 12.0, 0.0, 3.0));
    is(
        &through,
        &[(5.0, 5.0, Rim), (5.0, 65.0, Solid), (65.0, 65.0, Rim)],
        1e-12,
    );
    assert_eq!(through.at(0.0), DrillEnd::Open);
    let DrillEnd::Solid { leaves, clears } = through.at(30.0) else {
        panic!()
    };
    assert!((leaves - 65.0).abs() < 1e-12 && (clears - 65.0).abs() < 1e-12);
    assert_eq!(through.at(65.01), DrillEnd::Open);
}

#[test]
fn a_slanted_rim_is_cleared_a_half_width_times_its_slope_past_the_axis() {
    // the far rim leans so that it runs `slope` along for each 1 across
    for slope in [0.1, 1.0, 4.0, -2.5] {
        let far = |y: f64| p(80.0 + slope * (y - 10.0), y);
        let plate = polygon(&[p(0.0, 0.0), far(0.0), far(20.0), p(0.0, 20.0)]);
        let plate = region(plate, vec![]);
        for radius in [0.5, 2.0, 6.0] {
            let out = radius * slope.abs();
            let along = path(&plate, &drill(-1.0, 10.0, 0.0, radius));
            is(
                &along,
                &[
                    (1.0, 1.0, Rim),
                    (1.0, 81.0 - out, Solid),
                    (81.0 - out, 81.0 + out, Rim),
                ],
                1e-11,
            );
            let DrillEnd::Rim { clears } = along.at(81.0) else {
                panic!()
            };
            assert!((clears - 81.0 - out).abs() < 1e-11);
        }
    }
}

/// A plate with a round far end of radius `r` about `(50, r)`.
fn tongue(r: f64) -> Loop {
    let (a, b) = (p(50.0, 0.0), p(50.0, 2.0 * r));
    lp(vec![
        Segment::line(p(0.0, 0.0), a),
        Segment::arc(p(50.0, r), a, b, Sense::Forward),
        Segment::line(b, p(0.0, 2.0 * r)),
        Segment::line(p(0.0, 2.0 * r), p(0.0, 0.0)),
    ])
}

#[test]
fn a_round_rim_is_cleared_at_its_farthest_point_within_the_width() {
    let plate = region(tongue(10.0), vec![]);
    let x = |y: f64| 50.0 + (100.0 - y * y).sqrt();
    // up the middle: the crown is the last to leave
    let middle = path(&plate, &drill(0.0, 10.0, 0.0, 3.0));
    is(
        &middle,
        &[(0.0, 0.0, Rim), (0.0, x(3.0), Solid), (x(3.0), 60.0, Rim)],
        3e-7,
    );
    // off the middle: the side nearer to it is
    let aside = path(&plate, &drill(0.0, 15.0, 0.0, 2.0));
    is(
        &aside,
        &[(0.0, 0.0, Rim), (0.0, x(7.0), Solid), (x(7.0), x(3.0), Rim)],
        3e-7,
    );
}

#[test]
fn curved_rims_of_every_kind_are_read() {
    let (a, b) = (p(50.0, 0.0), p(50.0, 20.0));
    let base = |rim: Segment| {
        region(
            lp(vec![
                Segment::line(p(0.0, 0.0), a),
                rim,
                Segment::line(b, p(0.0, 20.0)),
                Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
            ]),
            vec![],
        )
    };
    // x = 50 + 24 s (1 - s), 6 out at s = 1/2, where y is 10
    let bulge = base(Segment::cubic(a, p(58.0, 2.0), p(58.0, 18.0), b));
    let s = |y: f64| {
        let f = |s: f64| {
            let r = 1.0 - s;
            6.0 * s * r * r + 54.0 * s * s * r + 20.0 * s * s * s - y
        };
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if f(m) < 0.0 { lo = m } else { hi = m }
        }
        lo
    };
    let x = |y: f64| 50.0 + 24.0 * s(y) * (1.0 - s(y));
    let along = path(&bulge, &drill(0.0, 10.0, 0.0, 4.0));
    is(
        &along,
        &[(0.0, 0.0, Rim), (0.0, x(6.0), Solid), (x(6.0), 56.0, Rim)],
        3e-7,
    );
    let low = path(&bulge, &drill(0.0, 5.0, 0.0, 2.0));
    is(
        &low,
        &[(0.0, 0.0, Rim), (0.0, x(3.0), Solid), (x(3.0), x(7.0), Rim)],
        3e-7,
    );
}

#[test]
fn a_curved_side_that_ends_just_beside_the_drill_is_no_rim() {
    // a step up at x = 50 from a hair over the drill's side, straight but written as a cubic
    let low = 12.001;
    let (a, b) = (p(50.0, low), p(50.0, 20.0));
    let plate = region(
        lp(vec![
            Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
            Segment::line(p(60.0, 0.0), p(60.0, low)),
            Segment::line(p(60.0, low), a),
            Segment::cubic(a, p(50.0, 12.1), p(50.0, 19.9), b),
            Segment::line(b, p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ]),
        vec![],
    );
    let want = [(0.0, 0.0, Rim), (0.0, 60.0, Solid), (60.0, 60.0, Rim)];
    is(&path(&plate, &drill(0.0, 10.0, 0.0, 2.0)), &want, 1e-12);
    // a little wider, and the step is in the way
    let wide = path(&plate, &drill(0.0, 10.0, 0.0, 2.1));
    assert_eq!(wide.stretches()[2].meets, Rim, "{wide:?}");
    assert!((wide.stretches()[2].from - 50.0).abs() < 1e-6);
}

#[test]
fn a_hole_in_the_way_is_a_rim_and_a_slot_across_is_open() {
    let hole = lp(vec![Segment::circle(p(20.0, 10.0), 1.5, Sense::Forward)]);
    let slot = polygon(&[p(40.0, 2.0), p(45.0, 2.0), p(45.0, 18.0), p(40.0, 18.0)]);
    let plate = polygon(&[p(0.0, 0.0), p(70.0, 0.0), p(70.0, 20.0), p(0.0, 20.0)]);
    let plate = region(plate, vec![hole, slot]);
    let along = path(&plate, &drill(0.0, 10.0, 0.0, 3.0));
    is(
        &along,
        &[
            (0.0, 0.0, Rim),
            (0.0, 18.5, Solid),
            (18.5, 21.5, Rim),
            (21.5, 40.0, Solid),
            (40.0, 40.0, Rim),
            (40.0, 45.0, Open),
            (45.0, 45.0, Rim),
            (45.0, 70.0, Solid),
            (70.0, 70.0, Rim),
        ],
        2e-7,
    );
    // a narrow hole lets no drill out: from before it, the slot is the first way out
    let DrillEnd::Solid { leaves, clears } = along.at(10.0) else {
        panic!()
    };
    assert!((leaves - 18.5).abs() < 2e-7 && (clears - 40.0).abs() < 1e-12);
    assert_eq!(along.at(42.0), DrillEnd::Open);
    assert!(
        matches!(along.at(50.0), DrillEnd::Solid { clears, .. } if (clears - 70.0).abs() < 1e-12)
    );
}

#[test]
fn a_rim_along_the_drill_s_side_is_beside_it_whichever_way_rounding_falls() {
    let plate = region(
        polygon(&[p(0.0, 0.0), p(60.0, 0.0), p(60.0, 20.0), p(0.0, 20.0)]),
        vec![],
    );
    let want = [(0.0, 0.0, Rim), (0.0, 60.0, Solid), (60.0, 60.0, Rim)];
    for off in [0.0, 1e-15, -1e-15, 0.9e-7, -0.9e-7] {
        is(&path(&plate, &drill(0.0, 3.0 + off, 0.0, 3.0)), &want, 1e-6);
        // and beside the plate the drill meets nothing
        assert_eq!(
            path(&plate, &drill(0.0, -3.0 + off, 0.0, 3.0)).stretches(),
            []
        );
    }
    // half in it, half out: a rim all along
    is(
        &path(&plate, &drill(0.0, 0.0, 0.0, 3.0)),
        &[(0.0, 60.0, Rim)],
        1e-12,
    );
}

#[test]
fn turned_moved_and_far_panels_say_the_same() {
    let plain = path(&region(tongue(10.0), vec![]), &drill(4.0, 13.0, 0.0, 2.5));
    for (turn, dx, dy) in [(0.8, 0.0, 0.0), (3.0, -70.0, 11.0), (-2.1, 1e6, -1e6)] {
        let at = |q: Point2| q.to_vec().rotate(turn).to_point() + Vec2::new(dx, dy);
        let (a, b) = (at(p(50.0, 0.0)), at(p(50.0, 20.0)));
        let outline = lp(vec![
            Segment::line(at(p(0.0, 0.0)), a),
            Segment::arc(at(p(50.0, 10.0)), a, b, Sense::Forward),
            Segment::line(b, at(p(0.0, 20.0))),
            Segment::line(at(p(0.0, 20.0)), at(p(0.0, 0.0))),
        ]);
        let from = at(p(4.0, 13.0));
        let there = path(&region(outline, vec![]), &drill(from.x, from.y, turn, 2.5));
        let want: Vec<_> = plain
            .stretches()
            .iter()
            .map(|s| (s.from, s.to, s.meets))
            .collect();
        is(&there, &want, 5e-7);
    }
}

#[test]
fn what_is_no_drill_or_no_tolerance_is_refused() {
    let plate = region(tongue(10.0), vec![]);
    let ask = |d: PanelDrill, tol: f64| {
        drill_path(&plate, &d, tol, &mut Budget::new(1_000), &Stop::new()).unwrap_err()
    };
    for bad in [
        drill(0.0, 10.0, 0.0, 0.0),
        drill(0.0, 10.0, 0.0, -2.0),
        drill(0.0, 10.0, 0.0, 1e-7),
        drill(0.0, 10.0, 0.0, f64::NAN),
        drill(f64::INFINITY, 10.0, 0.0, 2.0),
    ] {
        assert!(
            matches!(ask(bad, TOL), NoDrillPath::Drill { .. }),
            "{bad:?}"
        );
    }
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e-14] {
        assert_eq!(
            ask(drill(0.0, 10.0, 0.0, 2.0), tol).name(),
            "drill_tolerance",
            "{tol}"
        );
    }
}

#[test]
fn every_budget_short_of_the_work_and_a_set_stop_end_it() {
    let plate = region(tongue(10.0), vec![]);
    let d = drill(0.0, 14.0, 0.0, 3.0);
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        (
            drill_path(&plate, &d, TOL, &mut budget, stop),
            budget.used(),
        )
    };
    let (whole, used) = run(100_000, &Stop::new());
    assert!(whole.is_ok() && used < 1_000, "{used}");
    assert_eq!(run(used, &Stop::new()), (whole, used));
    for limit in 0..used {
        assert_eq!(
            run(limit, &Stop::new()).0.unwrap_err().kind(),
            ErrorKind::Exhausted
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(100_000, &stop).0, Err(NoDrillPath::Stopped));
}

#[test]
fn a_rim_holds_both_its_ends_also_one_of_no_length() {
    let plate = polygon(&[p(0.0, 0.0), p(60.0, 0.0), p(60.0, 20.0), p(0.0, 20.0)]);
    let slot = polygon(&[p(20.0, 0.5), p(25.0, 0.5), p(25.0, 19.5), p(20.0, 19.5)]);
    let hair = 1e-9;
    for (radius, slotted) in [(3.0, false), (3.0, true), (2.0, true)] {
        let holes = if slotted { vec![slot.clone()] } else { vec![] };
        let along = path(
            &region(plate.clone(), holes),
            &drill(0.0, 10.0, 0.0, radius),
        );
        let rim = |clears: f64| DrillEnd::Rim { clears };
        let solid = |leaves: f64| DrillEnd::Solid {
            leaves,
            clears: leaves,
        };
        let first = if slotted { 20.0 } else { 60.0 };
        let mut want = vec![
            (-hair, DrillEnd::Open),
            (0.0, rim(first)),
            (hair, solid(first)),
            (first - hair, solid(first)),
            (first, rim(first)),
            (first + hair, DrillEnd::Open),
            (60.0, rim(60.0)),
            (60.0 + hair, DrillEnd::Open),
        ];
        if slotted {
            want.extend([
                (25.0 - hair, DrillEnd::Open),
                (25.0, rim(60.0)),
                (25.0 + hair, solid(60.0)),
            ]);
        }
        for (depth, end) in want {
            assert_eq!(along.at(depth), end, "{radius} {slotted} {depth}");
        }
    }
    // a slanted exit, with a length: from 38 to 42
    let slanted = region(
        polygon(&[p(0.0, 0.0), p(30.0, 0.0), p(50.0, 20.0), p(0.0, 20.0)]),
        vec![],
    );
    let along = path(&slanted, &drill(0.0, 10.0, 0.0, 2.0));
    let DrillEnd::Solid { leaves, clears } = along.at(20.0) else {
        panic!("{along:?}")
    };
    assert!((leaves - 38.0).abs() < 1e-9 && (clears - 42.0).abs() < 1e-9);
    for depth in [leaves, 40.0, clears] {
        assert_eq!(along.at(depth), rim_to(clears), "{depth}");
    }
    assert_eq!(along.at(clears + hair), DrillEnd::Open);
}

fn rim_to(clears: f64) -> DrillEnd {
    DrillEnd::Rim { clears }
}

#[test]
fn every_side_is_read_at_one_radius_no_less_than_the_tolerance_allows() {
    // the far rim is x = 60 + slope y; the near side y = 0 is `off` into the width
    for slope in [1.0, 100.0, 1e4] {
        let plate = region(
            polygon(&[
                p(0.0, 0.0),
                p(60.0, 0.0),
                p(60.0 + 20.0 * slope, 20.0),
                p(0.0, 20.0),
            ]),
            vec![],
        );
        for off in [-9e-8, -1e-9, 0.0, 1e-15, 1e-9, 5e-8, 9e-8, 0.99e-7] {
            let along = path(&plate, &drill(0.0, 3.0 - off, 0.0, 3.0));
            let solid: Vec<_> = along
                .stretches()
                .iter()
                .filter(|s| s.meets == Solid)
                .collect();
            assert_eq!(solid.len(), 1, "{slope} {off}: {along:?}");
            let DrillEnd::Solid { leaves, clears } = along.at(30.0) else {
                panic!("{along:?}")
            };
            // the radius the far rim was read at, from where the drill's top side leaves it
            let radius = (clears - 60.0) / slope - (3.0 - off);
            let rounding = 1e-10 / slope + 1e-14;
            assert!(
                (3.0 - TOL - rounding..=3.0 + rounding).contains(&radius),
                "{slope} {off}"
            );
            // that drill has the near side beside it
            assert!(3.0 - off >= radius - rounding, "{slope} {off}: {radius}");
            let near_side = 60.0 + slope * (3.0 - off - radius).max(0.0);
            assert!(
                (leaves - near_side).abs() < 1e-6 * slope,
                "{slope} {off}: {leaves}"
            );
        }
        // farther in than the tolerance: a rim all along
        let along = path(&plate, &drill(0.0, 3.0 - 1.1e-7, 0.0, 3.0));
        assert_eq!(along.at(30.0), along.at(0.0), "{slope}: {along:?}");
        assert!(matches!(along.at(30.0), DrillEnd::Rim { .. }));
    }
}

#[test]
fn a_curved_side_is_read_at_the_radius_of_the_others() {
    // a dip y = 2 u^2 + low about x = 30, u = (x - 30) / 10, into the drill's lower side at y = 7
    let dip = |low: f64| {
        let top = |x: f64, y: f64| p(x, 7.0 + low + y);
        let (a, b) = (top(20.0, -2.0), top(40.0, -2.0));
        region(
            lp(vec![
                Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
                Segment::line(p(20.0, 0.0), a),
                // -2 u^2 raised to a cubic
                Segment::cubic(
                    a,
                    top(20.0 + 20.0 / 3.0, 2.0 / 3.0),
                    top(40.0 - 20.0 / 3.0, 2.0 / 3.0),
                    b,
                ),
                Segment::line(b, p(40.0, 0.0)),
                Segment::line(p(40.0, 0.0), p(60.0, 0.0)),
                Segment::line(p(60.0, 0.0), p(2060.0, 20.0)),
                Segment::line(p(2060.0, 20.0), p(0.0, 20.0)),
                Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
            ]),
            vec![],
        )
    };
    for low in [-1e-7, -1e-15, 0.0, 1e-15, 3e-8, 9e-8] {
        let along = path(&dip(low), &drill(0.0, 10.0, 0.0, 3.0));
        let radius = (along.stretches().last().unwrap().to - 60.0) / 100.0 - 10.0;
        assert!(
            (3.0 - TOL - 1e-11..=3.0 + 1e-11).contains(&radius),
            "{low}: {radius}"
        );
        let DrillEnd::Rim { .. } = along.at(0.0) else {
            panic!("{along:?}")
        };
    }
}
