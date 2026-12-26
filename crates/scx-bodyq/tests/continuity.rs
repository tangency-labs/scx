// Written for solidcorex. Apache-2.0.
//! `continuity` against closed forms (research 74 §25, BW4): the proved order kept apart
//! from the drops measured, on the pin's box and round cases (the round as a stadium's
//! tangent arcs), two arcs tangent inside one another (the curvature's sign), a cylinder's
//! caps and seam, and a kink at the angle tolerance; `seam_stations` (row PF2214) station by
//! station on the same edges; a net cut into cells along an edge (PF2648); the rates (G3,
//! G4) across a net sampled (PF4603), on the pin's plane-into-transition cases.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common::nurbs_twin;

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use along_common::{between, deg, doc, extrude_polygon, nested_arcs, seams, stadium};
use scx_bodyq::{
    BodyqError, BodyqRefusal, Continuity, ContinuityTolerances, Limit, Order, Station, continuity,
    seam_stations,
};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn tol() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: deg(0.5),
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    }
}

fn run(body: &Brep, e: EdgeId) -> Continuity {
    continuity(body, e, &tol(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The drop's bracket holds `want` to within `slack`.
fn near(c: &Continuity, order: Order, want: f64, slack: f64) {
    let d = c.measured[order as usize];
    assert!(
        d.bracket.lo <= want + slack && d.bracket.hi >= want - slack,
        "{order:?}: {:?} vs {want}",
        d.bracket
    );
    assert!(
        d.bracket.hi - d.bracket.lo <= 2.0 * slack,
        "{order:?}: {:?}",
        d.bracket
    );
}

fn refuted_at(c: &Continuity) -> Order {
    match c.limit {
        Some(Limit::Refuted { order, .. }) => order,
        other => panic!("not refuted: {other:?}"),
    }
}

#[test]
fn box_edges_meet_square_with_flat_faces() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    for e in m.body.edges() {
        let c = run(&m.body, e.id());
        assert_eq!(c.proved, Some(Order::G0));
        assert_eq!(refuted_at(&c), Order::G1);
        near(&c, Order::G0, 0.0, 1e-12);
        near(&c, Order::G1, FRAC_PI_2, 1e-12);
        for o in [Order::G2, Order::G3, Order::G4] {
            near(&c, o, 0.0, 1e-12);
        }
    }
}

#[test]
fn a_line_into_its_tangent_arc_jumps_in_curvature_by_the_inverse_radius() {
    let (body, f) = stadium();
    let walls = &f.walls[0];
    let mut seen = 0;
    for (i, &w) in walls.iter().enumerate() {
        for e in between(&body, w, walls[(i + 1) % walls.len()]) {
            let c = run(&body, e);
            assert_eq!(c.proved, Some(Order::G1), "{c:?}");
            assert_eq!(refuted_at(&c), Order::G2);
            near(&c, Order::G0, 0.0, 1e-12);
            near(&c, Order::G1, 0.0, 1e-12);
            near(&c, Order::G2, 0.5, 1e-9);
            near(&c, Order::G3, 0.0, 1e-9);
            near(&c, Order::G4, 0.0, 1e-9);
            seen += 1;
        }
    }
    assert_eq!(seen, 4);
}

#[test]
fn arcs_tangent_inside_one_another_jump_by_the_difference_of_curvatures() {
    // radii 3 and 2, both bending the same way at (3, 0): the jump is 1/2 - 1/3, not the sum
    let (body, f) = nested_arcs();
    let [big, _, small] = [f.walls[0][0], f.walls[0][1], f.walls[0][2]];
    let es = between(&body, big, small);
    assert_eq!(es.len(), 1);
    let c = run(&body, es[0]);
    assert_eq!(c.proved, Some(Order::G1));
    assert_eq!(refuted_at(&c), Order::G2);
    near(&c, Order::G2, 1.0 / 6.0, 1e-9);
    near(&c, Order::G3, 0.0, 1e-9);
    near(&c, Order::G4, 0.0, 1e-9);
}

#[test]
fn a_cylinder_s_caps_are_g0_and_its_seam_g4() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    for cap in [m.faces.bottom, m.faces.top] {
        for e in between(&m.body, m.faces.wall, cap) {
            let c = run(&m.body, e);
            assert_eq!(c.proved, Some(Order::G0));
            assert_eq!(refuted_at(&c), Order::G1);
            near(&c, Order::G1, FRAC_PI_2, 1e-9);
        }
    }
    for e in seams(&m.body) {
        let c = run(&m.body, e);
        assert_eq!(c.proved, Some(Order::G4));
        assert_eq!(c.limit, None);
        assert_eq!(c.upper_bounds, [Some(0.0); 5]);
        for d in c.measured {
            assert_eq!(d.bracket.hi, 0.0);
        }
    }
}

#[test]
fn a_kink_at_the_angle_tolerance_is_undecided_at_g1() {
    let k = deg(0.3);
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0 * fmath::tan(k)],
            [20.0, 10.0],
            [0.0, 10.0],
        ],
        2.0,
    );
    let e = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let t = ContinuityTolerances { angle: k, ..tol() };
    let c = continuity(&body, e, &t, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(c.proved, Some(Order::G0));
    assert!(c.upper_bounds[1..].iter().all(Option::is_none));
    assert!(
        matches!(
            c.limit,
            Some(Limit::Undecided {
                order: Order::G1,
                ..
            })
        ),
        "{c:?}"
    );
    // the drops are measured all the same
    near(&c, Order::G1, k, 1e-12);
}

#[test]
fn bad_tolerances_are_refused() {
    let m = block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc()).unwrap();
    let e = m.body.edges().next().unwrap().id();
    let bad = [
        ContinuityTolerances {
            gap: Length::from_mm(-1.0),
            ..tol()
        },
        ContinuityTolerances {
            angle: f64::NAN,
            ..tol()
        },
        ContinuityTolerances {
            curvature: f64::INFINITY,
            ..tol()
        },
        ContinuityTolerances {
            curvature_rate: -1.0,
            ..tol()
        },
        ContinuityTolerances {
            curvature_accel: f64::NAN,
            ..tol()
        },
    ];
    for t in bad {
        assert_eq!(
            continuity(&m.body, e, &t, &mut Budget::unlimited(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance)),
            "{t:?}"
        );
    }
}

#[test]
fn one_budget_for_every_order() {
    let (body, f) = stadium();
    let e = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let mut b = Budget::unlimited();
    let c = continuity(&body, e, &tol(), &mut b, &Stop::new()).unwrap();
    let used = b.used();
    assert!(used > 0);
    let mut short = Budget::new(used - 1);
    assert!(matches!(
        continuity(&body, e, &tol(), &mut short, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    let mut exact = Budget::new(used);
    assert_eq!(
        continuity(&body, e, &tol(), &mut exact, &Stop::new()),
        Ok(c)
    );
}

#[test]
fn past_the_curvature_jump_the_rates_are_proved_equal() {
    // with the curvature's tolerance above 1/2, the stadium's tangent edges are proved G4:
    // both sections are circles or lines, whose rates are 0
    let (body, f) = stadium();
    let e = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let t = ContinuityTolerances {
        curvature: 0.6,
        ..tol()
    };
    let c = continuity(&body, e, &t, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(c.proved, Some(Order::G4), "{c:?}");
    assert_eq!(c.limit, None);
    assert!(c.upper_bounds.iter().all(Option::is_some));
    assert!((0.5..=0.6).contains(&c.upper_bounds[2].unwrap()));
    near(&c, Order::G2, 0.5, 1e-9);
}

/// The orders past G2 are sampled through a net's use (PF4603): marked, their drops points.
fn sampled_past_g2(c: &Continuity) {
    assert_eq!(c.sampled, Some(Owed::SeamRatesSampled), "{c:?}");
    for o in [Order::G3, Order::G4] {
        let d = c.measured[o as usize].bracket;
        assert!(d.lo == d.hi && d.lo.is_finite(), "{o:?}: {d:?}");
    }
}

#[test]
fn a_nurbs_face_meets_its_plane_at_its_slope_and_no_closer() {
    // the patch rises at 45 degrees from the floor's edge: G0, and G1 refuted by pi / 4
    let (body, e, _) = along_common::nurbs_meets_plane();
    let c = run(&body, e);
    assert_eq!(c.proved, Some(Order::G0), "{c:?}");
    assert_eq!(refuted_at(&c), Order::G1);
    near(&c, Order::G0, 0.0, 1e-9);
    near(&c, Order::G1, 0.25 * std::f64::consts::PI, 1e-9);
    sampled_past_g2(&c);
}

#[test]
fn a_nurbs_twin_stadium_jumps_in_curvature_by_the_inverse_radius() {
    // every face a net: the same G1 edges and the same jump of 1/2 as the analytic stadium
    let (body, f) = stadium();
    let twin = nurbs_twin(&body);
    let walls = &f.walls[0];
    let mut seen = 0;
    for (i, &w) in walls.iter().enumerate() {
        for e in between(&twin, w, walls[(i + 1) % walls.len()]) {
            let c = run(&twin, e);
            assert_eq!(c.proved, Some(Order::G1), "{c:?}");
            assert_eq!(refuted_at(&c), Order::G2);
            near(&c, Order::G0, 0.0, 1e-9);
            near(&c, Order::G1, 0.0, 1e-9);
            near(&c, Order::G2, 0.5, 1e-9);
            // a line into a circle: the rates agree, as the analytic stadium's
            sampled_past_g2(&c);
            near(&c, Order::G3, 0.0, 1e-9);
            near(&c, Order::G4, 0.0, 1e-9);
            seen += 1;
        }
    }
    assert_eq!(seen, 4);
}

#[test]
fn a_nurbs_twin_cylinder_seam_is_g2_proved_and_g4_sampled() {
    // one rational net on both sides of the seam: G2 proved, G3 and G4 met at the samples
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let twin = nurbs_twin(&m.body);
    let s = seams(&twin);
    assert!(!s.is_empty());
    for e in s {
        let c = run(&twin, e);
        assert_eq!(c.proved, Some(Order::G4), "{c:?}");
        assert_eq!(c.limit, None);
        near(&c, Order::G2, 0.0, 1e-9);
        sampled_past_g2(&c);
        near(&c, Order::G3, 0.0, 1e-9);
        near(&c, Order::G4, 0.0, 1e-9);
    }
    for cap in [m.faces.bottom, m.faces.top] {
        for e in between(&twin, m.faces.wall, cap) {
            let c = run(&twin, e);
            assert_eq!(c.proved, Some(Order::G0));
            assert_eq!(refuted_at(&c), Order::G1);
            near(&c, Order::G1, FRAC_PI_2, 1e-9);
        }
    }
}

fn stations_of(body: &Brep, e: EdgeId, count: usize) -> Vec<Station> {
    seam_stations(body, e, count, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// Each station's drop at `order` holds `want` to within `slack`.
fn every_station(s: &[Station], order: Order, want: f64, slack: f64) {
    for st in s {
        let d = st.drops[order as usize];
        assert!(
            d.lo <= want + slack && d.hi >= want - slack && d.hi - d.lo <= 2.0 * slack,
            "{order:?} at {}: {d:?} vs {want}",
            st.at
        );
    }
}

/// PF2214: along the stadium's line-into-arc edges, every station is G1 with a curvature
/// jump of the inverse radius, 1/2; the stations run evenly from end to end, each point on
/// the edge's curve, and their largest drops are `continuity`'s measured ones.
#[test]
fn the_stadium_s_stations_each_jump_by_the_inverse_radius() {
    let (body, f) = stadium();
    let e = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let s = stations_of(&body, e, 17);
    assert_eq!(s.len(), 17);
    every_station(&s, Order::G0, 0.0, 1e-12);
    every_station(&s, Order::G1, 0.0, 1e-12);
    every_station(&s, Order::G2, 0.5, 1e-9);
    every_station(&s, Order::G3, 0.0, 1e-9);
    let edge = body.edge(e).unwrap();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!()
    };
    assert_eq!(s[0].at, interval.min());
    assert_eq!(s[16].at, interval.max());
    for st in &s {
        assert_eq!(curve.point(st.at), st.point);
    }
    for w in s.windows(2) {
        let step = (interval.max() - interval.min()) / 16.0;
        assert!((w[1].at - w[0].at - step).abs() <= 1e-12 * step.abs().max(1.0));
    }
    // continuity's measured drops are the largest of nine stations'
    let c = run(&body, e);
    let nine = stations_of(&body, e, 9);
    for o in Order::ALL {
        let worst = nine
            .iter()
            .map(|st| st.drops[o as usize])
            .fold(None::<Ivl>, |w, d| match w {
                Some(w) if w.hi >= d.hi => Some(w),
                _ => Some(d),
            })
            .unwrap();
        assert_eq!(c.measured[o as usize].bracket, worst, "{o:?}");
    }
}

/// PF2214: a box edge is square at every station; a cylinder's seam has zero drops.
#[test]
fn box_stations_are_square_and_a_seam_s_are_zero() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    let e = m.body.edges().next().unwrap().id();
    let s = stations_of(&m.body, e, 5);
    every_station(&s, Order::G0, 0.0, 1e-12);
    every_station(&s, Order::G1, FRAC_PI_2, 1e-9);
    let c = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    for e in seams(&c.body) {
        for st in stations_of(&c.body, e, 3) {
            assert_eq!(st.drops, [Ivl::from(0.0); 5]);
        }
    }
}

/// PF2214: across a net (the stadium's NURBS twin) the stations read G0 to G2 as the
/// analytic stadium's, and G3 and G4 as its too, sampled (PF4603).
#[test]
fn a_nurbs_twin_s_stations_read_as_the_stadium_s() {
    let (body, f) = stadium();
    let twin = nurbs_twin(&body);
    let e = between(&twin, f.walls[0][0], f.walls[0][1])[0];
    let s = stations_of(&twin, e, 9);
    every_station(&s, Order::G0, 0.0, 1e-9);
    every_station(&s, Order::G1, 0.0, 1e-9);
    every_station(&s, Order::G2, 0.5, 1e-9);
    every_station(&s, Order::G3, 0.0, 1e-9);
    every_station(&s, Order::G4, 0.0, 1e-9);
    assert!(
        s.iter()
            .all(|st| st.sampled == Some(Owed::SeamRatesSampled))
    );
}

/// PF4603, the pin's SolidCraft `a_plane_into_a_g2_transition_is_curvature_continuous_but_not_g3`:
/// a plane into a cubic whose first three control points lie on the plane's line, extruded
/// (a NURBS face). For (0,0), (L,0), (2L,0), (3L,H) the curvature starts at zero (G2) and its
/// arc-length rate at 2H / (9L^3): with L = H = 10, 2 / 900 per mm^2, so G3 fails there.
#[test]
fn a_plane_into_a_g2_transition_is_g2_and_not_g3() {
    let (body, e, _) =
        along_common::plane_into_bezier(&[[0.0, 0.0], [10.0, 0.0], [20.0, 0.0], [30.0, 10.0]]);
    let c = run(&body, e);
    assert_eq!(c.proved, Some(Order::G2), "{c:?}");
    assert_eq!(refuted_at(&c), Order::G3);
    assert_eq!(c.sampled, Some(Owed::SeamRatesSampled));
    near(&c, Order::G2, 0.0, 1e-6);
    near(&c, Order::G3, 2.0 / 900.0, 1e-9);
}

/// PF4603, the pin's `a_plane_into_a_g3_transition_holds_the_change_of_curvature_but_not_g4`:
/// a plane into a quartic whose first four control points lie evenly on the plane's line.
/// For (0,0), (L,0), (2L,0), (3L,0), (4L,H) the curvature and its rate start at zero (G3)
/// and the rate's rate at 3H / (32L^4): with L = 5, H = 10, 3 / 2000 per mm^3. Within a
/// looser tolerance on it the same edge is G4.
#[test]
fn a_plane_into_a_g3_transition_is_g3_and_not_g4() {
    let (body, e, _) = along_common::plane_into_bezier(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [10.0, 0.0],
        [15.0, 0.0],
        [20.0, 10.0],
    ]);
    let c = run(&body, e);
    assert_eq!(c.proved, Some(Order::G3), "{c:?}");
    assert_eq!(refuted_at(&c), Order::G4);
    near(&c, Order::G3, 0.0, 1e-9);
    near(&c, Order::G4, 3.0 / 2000.0, 1e-9);
    let loose = ContinuityTolerances {
        curvature_accel: 1e-2,
        ..tol()
    };
    let c = continuity(&body, e, &loose, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(c.proved, Some(Order::G4), "{c:?}");
    assert_eq!(c.limit, None);
}

/// PF2214: no station is an empty list, one the edge's start (as the pin's
/// `continuity_along`); one budget unit per drop read.
#[test]
fn one_station_is_the_start_and_each_drop_is_charged() {
    let (body, f) = stadium();
    let e = between(&body, f.walls[0][0], f.walls[0][1])[0];
    assert!(stations_of(&body, e, 0).is_empty());
    let one = stations_of(&body, e, 1);
    let two = stations_of(&body, e, 2);
    assert_eq!((one.len(), two.len()), (1, 2));
    assert_eq!(one[0], two[0]);
    let mut b = Budget::unlimited();
    seam_stations(&body, e, 4, &mut b, &Stop::new()).unwrap();
    assert_eq!(b.used(), 20);
    let mut short = Budget::new(19);
    assert!(matches!(
        seam_stations(&body, e, 4, &mut short, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
}

/// `body` with the NURBS face `f`'s net given interior knots at `at` along u: the same
/// surface, cut into more cells.
fn refined(body: &Brep, f: FaceId, at: &[f64]) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let Surface::Nurbs(n) = face.surface() else {
        panic!("not a net")
    };
    let mut net: NurbsSurface<3> = (**n).clone();
    for &t in at {
        net = net.insert_knot(ParamAxis::U, t, 1).unwrap();
    }
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// PF2648: a net read through an edge whose pcurve crosses its knot lines answers as the
/// same net in one cell, at a bounded cost. A piece that ends where the pcurve crosses a line
/// has a box past the line by its rounding: read on the hull of the partials over the box,
/// it was split down to the rounding, with the part past the line kept at each halving.
#[test]
fn a_net_cut_into_cells_along_the_edge_answers_as_one_cell_at_a_bounded_cost() {
    let (body, e, f) = along_common::nurbs_meets_plane();
    let lines = [0.1, 1.0 / 7.0, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.8, 0.9];
    let cut = refined(&body, f, &lines);
    let charged = |b: &Brep| {
        let mut budget = Budget::unlimited();
        let c = continuity(b, e, &tol(), &mut budget, &Stop::new()).unwrap();
        (c, budget.used())
    };
    let (one, one_cost) = charged(&body);
    let (many, cost) = charged(&cut);
    assert_eq!(many.proved, Some(Order::G0), "{many:?}");
    assert_eq!(refuted_at(&many), Order::G1);
    assert_eq!(many.proved, one.proved);
    near(&many, Order::G0, 0.0, 1e-9);
    near(&many, Order::G1, 0.25 * std::f64::consts::PI, 1e-9);
    sampled_past_g2(&many);
    // a few pieces per line, not a split to the rounding at each (615 before, 46 after)
    assert!(
        cost <= one_cost + 4 * lines.len() as u64,
        "{cost} vs {one_cost}"
    );
}

/// A degree (6, k) net. Each u span is a Bezier patch. Only the chosen span
/// has height, `3.2 B_3^6(s) v^k = 64 s^3 (1-s)^3 v^k` in local coordinates.
fn bump(k: usize, breaks: &[f64], raised: Option<usize>) -> NurbsSurface<3> {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    let mut knots = vec![0.0];
    let mut points = Vec::new();
    for (span, pair) in breaks.windows(2).enumerate() {
        knots.extend([pair[0]; 6]);
        for i in usize::from(span != 0)..=6 {
            let u = pair[0] + (pair[1] - pair[0]) * i as f64 / 6.0;
            for j in 0..=k {
                let peak = Some(span) == raised && i == 3 && j == k;
                points.push([
                    100.0 * u,
                    10.0 * j as f64 / k as f64,
                    if peak { 3.2 } else { 0.0 },
                ]);
            }
        }
    }
    knots.extend([1.0; 7]);
    NurbsSurface::new(
        KnotVector::new(6, knots).unwrap(),
        KnotVector::new(k, [vec![0.0; k + 1], vec![1.0; k + 1]].concat()).unwrap(),
        Net::new(6 * (breaks.len() - 1) + 1, k + 1, points).unwrap(),
        None,
    )
    .unwrap()
}

/// Trim both faces, leaving their supports alone. On the shared edge u = t
/// (reversed: u = 1 - t). The other three sides of the net are its isocurves.
fn trimmed(net: &NurbsSurface<3>, [lo, hi]: [f64; 2], reverse: bool) -> (Brep, EdgeId, FaceId) {
    use scx_brep::{
        Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense::{Forward, Reversed};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;
    use scx_surface::Plane;

    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut vertex = |[x, y, z]: [f64; 3]| {
        d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
            .unwrap()
    };
    let [a, b] = [lo, hi].map(|u| vertex([100.0 * u, 0.0, 0.0]));
    let [c, h] = [lo, hi].map(|u| vertex([100.0 * u, -10.0, 0.0]));
    let [p, q] = [lo, hi].map(|u| vertex(net.point([u, 1.0], [Approach::Above; 2]).unwrap()));
    let trim = Extent1d::new(lo, hi).unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edge = |curve, interval, ends| {
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let on = |e, sense, interval, [x, y, dx, dy]: [f64; 4]| {
        let curve = Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(dx, dy)).unwrap());
        EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval })
    };
    let mut flat = |ends, sense, interval, [x, y, dx, dy]: [f64; 4]| {
        let line = Line::new(Point3::new(x, y, 0.0), Vec3::new(dx, dy, 0.0)).unwrap();
        let e = edge(Curve::Line(line), interval, ends);
        on(e, sense, interval, [x, y, dx, dy])
    };
    let (u, du, ends, sense, span) = if reverse {
        let back = Extent1d::new(1.0 - hi, 1.0 - lo).unwrap();
        (1.0, -1.0, [b, a], Reversed, back)
    } else {
        (0.0, 1.0, [a, b], Forward, trim)
    };
    let axis = [100.0 * u, 0.0, 100.0 * du, 0.0];
    let shared = flat(ends, sense.reversed(), span, axis);
    let seam = shared.edge;
    let floor = vec![
        shared,
        flat([c, a], Reversed, unit, [100.0 * lo, -10.0, 0.0, 10.0]),
        flat([c, h], Forward, trim, [0.0, -10.0, 100.0, 0.0]),
        flat([h, b], Forward, unit, [100.0 * hi, -10.0, 0.0, 10.0]),
    ];
    let mut iso = |ends, sense, axis, t| {
        let (interval, uv) = match axis {
            ParamAxis::U => (unit, [t, 0.0, 0.0, 1.0]),
            ParamAxis::V => (trim, [0.0, t, 1.0, 0.0]),
        };
        let curve = Curve::Nurbs(Arc::new(net.iso(axis, t).unwrap()));
        on(edge(curve, interval, ends), sense, interval, uv)
    };
    let patch = vec![
        on(seam, sense, span, [u, 0.0, du, 0.0]),
        iso([b, q], Forward, ParamAxis::U, hi),
        iso([p, q], Reversed, ParamAxis::V, 1.0),
        iso([a, p], Reversed, ParamAxis::U, lo),
    ];
    let mut face = |surface, uses| {
        d.add_face(FaceRecord::new(
            surface,
            [shell; 2],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap()
    };
    face(Surface::Plane(Plane::new(Frame::WORLD)), floor);
    let f = face(Surface::Nurbs(Arc::new(net.clone())), patch);
    (d.finish(&doc()).map_err(|e| e.cause).unwrap().0, seam, f)
}

/// In the same physical frame on both faces (+Z normal, +Y transverse), the
/// first nonzero height derivative is also the first nonzero section jump.
fn height_jump(body: &Brep, e: EdgeId, t: f64, k: usize) -> f64 {
    use scx_brep::UseGeom;
    use scx_forms::fill::linkage::surface_jet;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::Approach;

    let edge = body.edge(e).unwrap();
    let mut heights = edge.uses().map(|side| {
        let UseGeom::Pcurve { curve, .. } = side.geom() else {
            panic!("no pcurve")
        };
        let jet = surface_jet(
            side.face().surface(),
            curve.point(t),
            [Approach::Above; 2],
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
            k,
        )
        .unwrap();
        jet.form(k, [0.0, 1.0]).unwrap()
    });
    (heights.next().unwrap() - heights.next().unwrap()).abs()
}

/// At v = 0 the k-th transverse derivative peaks at k! / 10^k. On the
/// first quarter the peak moves to the trim end and scales by 27/64.
#[test]
fn trimmed_height_jumps_follow_the_retained_interval() {
    for (k, peak) in [(2, 0.02), (3, 0.006), (4, 0.0024)] {
        let net = bump(k, &[0.0, 1.0], Some(0));
        for (span, reverse, at, factor) in [
            ([0.0, 1.0], false, 0.5, 1.0),
            ([0.0, 0.25], false, 0.25, 27.0 / 64.0),
            ([0.0, 0.25], true, 0.75, 27.0 / 64.0),
            ([0.25, 0.75], false, 0.5, 1.0),
        ] {
            let (body, e, f) = trimmed(&net, span, reverse);
            let want = peak * factor;
            assert!((height_jump(&body, e, at, k) - want).abs() < 1e-12);
            if span == [0.0, 1.0] {
                every_station(&stations_of(&body, e, 2), Order::ALL[k], 0.0, 1e-9);
            }
            let cut = refined(&body, f, &[0.125, 0.5]);
            for b in [&body, &cut] {
                let mut budget = Budget::new(256);
                let c = continuity(b, e, &tol(), &mut budget, &Stop::new()).unwrap();
                assert_eq!(c.proved, Some(Order::ALL[k - 1]), "{c:?}");
                assert_eq!(refuted_at(&c), Order::ALL[k]);
                sampled_past_g2(&c);
                assert_eq!(c.measured[k].at, at);
                assert!(c.upper_bounds[..k.min(3)].iter().all(Option::is_some));
                assert!(c.upper_bounds[k.min(3)..].iter().all(Option::is_none));
                for &order in &Order::ALL[..k] {
                    near(&c, order, 0.0, 1e-9);
                }
                near(&c, Order::ALL[k], want, 1e-9);
            }
        }
    }
}

#[test]
fn trimmed_sampled_zero_can_hide_a_jump_between_stations() {
    // No station of nine is inside (1/4, 3/8). Station 5 of 17 hits its peak.
    for (k, peak) in [(2, 0.02), (3, 0.006), (4, 0.0024)] {
        for raised in [None, Some(1)] {
            let net = bump(k, &[0.0, 0.25, 0.375, 1.0], raised);
            let (body, e, _) = trimmed(&net, [0.0, 1.0], false);
            let mut budget = Budget::new(256);
            let c = continuity(&body, e, &tol(), &mut budget, &Stop::new()).unwrap();
            sampled_past_g2(&c);
            assert_eq!(c.upper_bounds[3..], [None; 2]);
            near(&c, Order::ALL[k], 0.0, 1e-9);
            let s = stations_of(&body, e, 17);
            let want = if raised.is_none() { 0.0 } else { peak };
            assert_eq!(s[5].at, 5.0 / 16.0);
            assert!((height_jump(&body, e, s[5].at, k) - want).abs() < 1e-12);
            assert!((s[5].drops[k].hi - want).abs() < 1e-9);

            if k == 2 && raised.is_some() {
                // The proof sees the jump even when the nine stations miss it.
                let Some(Limit::Refuted { order, at, .. }) = c.limit else {
                    panic!("{c:?}")
                };
                assert_eq!(order, Order::G2);
                assert!(at > 0.25 && at < 0.375);
                assert_eq!(c.upper_bounds[2], None);
                let loose = ContinuityTolerances {
                    curvature: 0.021,
                    ..tol()
                };
                let bounded = continuity(&body, e, &loose, &mut budget, &Stop::new()).unwrap();
                near(&bounded, Order::G2, 0.0, 1e-9);
                let bound = bounded.upper_bounds[2].unwrap();
                assert!((peak..=loose.curvature).contains(&bound));
            } else {
                assert_eq!(c.proved, Some(Order::G4));
                assert!(c.upper_bounds[2].unwrap() <= tol().curvature);
            }
        }
    }
}
