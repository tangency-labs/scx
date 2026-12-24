// Written for solidcorex. Apache-2.0.
//! `tangent_all_along` against closed forms (research 74 §25, BW4): the pin's tangent-edge
//! cases, each judged against the dihedral angle the body's construction gives (not the
//! pin's output), and the refusals, budget and determinism.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common::nurbs_twin;

use std::f64::consts::{FRAC_PI_2, PI};

use along_common::{
    between, deg, doc, extrude_polygon, seams, span_of, stadium, tangency, tilted_sheet,
};
use scx_bodyq::{
    BodyqError, BodyqRefusal, Tangency, TubeRegularity, tangent_all_along, tube_regularity,
};
use scx_brep::{EdgeId, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

/// The pin's "smooth" angle: half a degree.
const SMOOTH: f64 = 0.5 * PI / 180.0;

/// Asserts the edge's angle is `want` to within `tol`: not tangent at `want - tol`, tangent
/// at `want + tol` (with a bound in between).
fn parts_by(body: &scx_brep::Brep, e: EdgeId, want: f64, tol: f64) {
    match tangency(body, e, want - tol) {
        Tangency::NotTangent { angle, .. } => {
            assert!(
                angle.lo <= want + tol && angle.hi >= want - tol,
                "{angle:?} vs {want}"
            );
        }
        other => panic!("{e}: at {} expected NotTangent, got {other:?}", want - tol),
    }
    match tangency(body, e, (want + tol).min(PI - 1e-15)) {
        Tangency::Tangent { bound } => {
            assert!(
                bound >= want - tol && bound <= want + tol,
                "{bound} vs {want}"
            );
        }
        other => panic!("{e}: at {} expected Tangent, got {other:?}", want + tol),
    }
}

#[test]
fn box_edges_are_square() {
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
    assert_eq!(m.body.edges().len(), 12);
    for e in m.body.edges() {
        parts_by(&m.body, e.id(), FRAC_PI_2, 1e-12);
        assert!(matches!(
            tangency(&m.body, e.id(), SMOOTH),
            Tangency::NotTangent { .. }
        ));
    }
}

#[test]
fn wedge_prism_edges_turn_by_their_angles() {
    // an equilateral prism: walls 120 degrees apart, caps square to them
    let h = 3.0_f64.sqrt() * 5.0;
    let (body, f) = extrude_polygon(&[[0.0, 0.0], [10.0, 0.0], [5.0, h]], 6.0);
    for (i, &w) in f.walls[0].iter().enumerate() {
        let next = f.walls[0][(i + 1) % 3];
        for e in between(&body, w, next) {
            parts_by(&body, e, deg(120.0), 1e-12);
        }
        for cap in [f.start, f.end] {
            for e in between(&body, w, cap) {
                parts_by(&body, e, FRAC_PI_2, 1e-12);
            }
        }
    }
}

#[test]
fn thin_wedge_ridge_and_base() {
    // apex half-angle 2.5 degrees: the ridge turns by 175, each base edge by 92.5
    let half = deg(2.5);
    let tip = [0.0, 20.0];
    let x = 20.0 * fmath::tan(half);
    let (body, f) = extrude_polygon(&[[-x, 0.0], [x, 0.0], tip], 3.0);
    let [base, right, left] = [f.walls[0][0], f.walls[0][1], f.walls[0][2]];
    for e in between(&body, right, left) {
        parts_by(&body, e, deg(175.0), 1e-9);
    }
    for e in between(&body, base, right)
        .into_iter()
        .chain(between(&body, left, base))
    {
        parts_by(&body, e, deg(92.5), 1e-9);
    }
}

#[test]
fn cylinder_caps_are_square_and_the_seam_tangent() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    for cap in [f.bottom, f.top] {
        let es = between(&m.body, f.wall, cap);
        assert!(!es.is_empty());
        for e in es {
            parts_by(&m.body, e, FRAC_PI_2, 1e-9);
            assert!(matches!(
                tangency(&m.body, e, SMOOTH),
                Tangency::NotTangent { .. }
            ));
        }
    }
    let s = seams(&m.body);
    assert!(!s.is_empty());
    for e in s {
        assert_eq!(tangency(&m.body, e, 0.0), Tangency::Tangent { bound: 0.0 });
    }
}

#[test]
fn frustum_rims_turn_by_the_slant() {
    // radii 5 and 2 over height 4: the slant's normal is (4, 3) / 5
    let m = cone(
        &Frame::WORLD,
        [Length::from_mm(5.0), Length::from_mm(2.0)],
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    for e in between(&m.body, f.wall, f.bottom.unwrap()) {
        parts_by(&m.body, e, fmath::acos(-0.6), 1e-9);
    }
    for e in between(&m.body, f.wall, f.top.unwrap()) {
        parts_by(&m.body, e, fmath::acos(0.6), 1e-9);
    }
}

#[test]
fn shallow_frustum_by_its_slope() {
    // a frustum whose top rim turns by `a` from the top: tangent at any angle above `a`
    for a in [deg(1.0), deg(10.0), deg(45.0), deg(80.0)] {
        let h = 3.0 * fmath::tan(a);
        let m = cone(
            &Frame::WORLD,
            [Length::from_mm(5.0), Length::from_mm(2.0)],
            Length::from_mm(h),
            &doc(),
        )
        .unwrap();
        let f = m.faces;
        // top normal z, the wall's (h, 3) / |(h, 3)| in (radial, z): the angle is atan(h / 3)
        let want = fmath::atan2(h, 3.0);
        for e in between(&m.body, f.wall, f.top.unwrap()) {
            parts_by(&m.body, e, want, 1e-9);
            let verdict = tangency(&m.body, e, SMOOTH);
            assert!(
                matches!(verdict, Tangency::NotTangent { .. }),
                "{a}: {verdict:?}"
            );
        }
    }
}

#[test]
fn oblique_wall_angle_varies_along() {
    // a cylinder tilted 30 degrees, cut by z = 0: along the ellipse the wall meets the plane
    // between 60 and 120 degrees
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    parts_by(&body, rim, deg(120.0), 1e-6);
    for (theta, want) in [
        (125.0, true),
        (119.0, false),
        (90.0, false),
        (60.0, false),
        (59.0, false),
    ] {
        let got = tangency(&body, rim, deg(theta));
        assert_eq!(
            matches!(got, Tangency::Tangent { .. }),
            want,
            "{theta}: {got:?}"
        );
    }
}

#[test]
fn stadium_line_arc_edges_are_tangent() {
    let (body, f) = stadium();
    let walls = &f.walls[0];
    for (i, &w) in walls.iter().enumerate() {
        let next = walls[(i + 1) % walls.len()];
        for e in between(&body, w, next) {
            match tangency(&body, e, SMOOTH) {
                Tangency::Tangent { bound } => assert!(bound < 1e-9, "{bound}"),
                other => panic!("{e}: {other:?}"),
            }
        }
        for cap in [f.start, f.end] {
            for e in between(&body, w, cap) {
                parts_by(&body, e, FRAC_PI_2, 1e-9);
            }
        }
    }
}

#[test]
fn kinked_walls_by_their_kink() {
    // two walls 0.3 degrees apart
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
    let es = between(&body, f.walls[0][0], f.walls[0][1]);
    assert_eq!(es.len(), 1);
    let e = es[0];
    assert!(matches!(
        tangency(&body, e, SMOOTH),
        Tangency::Tangent { .. }
    ));
    assert!(matches!(
        tangency(&body, e, deg(0.2)),
        Tangency::NotTangent { .. }
    ));
    let (lo, hi) = span_of(&body, e);
    match tangency(&body, e, k) {
        Tangency::Undecided { at, angle } => {
            assert!(at > lo && at < hi);
            assert!(angle.lo <= k && angle.hi >= k, "{angle:?}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn closed_surface_seams_are_tangent() {
    let s = sphere(&Frame::WORLD, Length::from_mm(2.0), &doc()).unwrap();
    let t = torus(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(1.5),
        &doc(),
    )
    .unwrap();
    let c = cone(
        &Frame::WORLD,
        [Length::from_mm(3.0), Length::from_mm(0.0)],
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    for body in [&s.body, &t.body, &c.body] {
        let es = seams(body);
        assert!(!es.is_empty());
        for e in es {
            assert_eq!(tangency(body, e, 0.0), Tangency::Tangent { bound: 0.0 });
        }
    }
}

#[test]
fn refusals() {
    let m = block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc()).unwrap();
    let e = m.body.edges().next().unwrap().id();
    let run = |b: &scx_brep::Brep, e, a| {
        tangent_all_along(b, e, a, &mut Budget::unlimited(), &Stop::new())
    };
    for bad in [-1.0, f64::NAN, f64::INFINITY, PI, 4.0] {
        assert_eq!(
            run(&m.body, e, bad),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance)),
            "{bad}"
        );
    }
    let gone = EdgeId::from_raw(999);
    assert_eq!(
        run(&m.body, gone, SMOOTH),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(gone)
        }))
    );
    let (sheet, rim) = tilted_sheet(deg(30.0), 2.0);
    let open = sheet
        .edges()
        .find(|x| x.fins().len() == 1)
        .map(scx_brep::Edge::id)
        .unwrap();
    assert_eq!(
        run(&sheet, open, SMOOTH),
        Err(BodyqError::Refused(BodyqRefusal::OneSided { edge: open }))
    );
    assert!(run(&sheet, rim, SMOOTH).is_ok());
}

#[test]
fn a_nurbs_face_meets_its_plane_at_its_slope() {
    // the patch rises at 45 degrees from the floor's edge, its natural normal
    // (0, -1, -1) / sqrt 2; the finished sheet runs it coherently with the floor, its normal
    // turned to (0, 1, 1) / sqrt 2, 45 degrees from the floor's +z (the analytic faces' rule)
    let (body, e, _) = along_common::nurbs_meets_plane();
    parts_by(&body, e, 0.25 * PI, 1e-9);
}

/// A net whose partial along the edge jumps at a knot line (a knot of full multiplicity:
/// the parametrisation C0 there, the face one flat sheet) lies tangent to the floor all
/// along their edge, proved: a piece cut where the pcurve crosses the line is read on the
/// cell past it as well as on its own, not on its own cell's polynomial widened by the jump,
/// which no halving shrinks (26766's R5 round beside its flat, row PF2409). Truth: the two
/// faces lie in one plane, so the angle is 0.
#[test]
fn a_net_whose_partial_jumps_at_a_knot_line_is_tangent_to_its_floor() {
    let (body, e, _) = along_common::kinked_net_beside_plane();
    let mut budget = Budget::unlimited();
    let got = tangent_all_along(&body, e, 2.0_f64.to_radians(), &mut budget, &Stop::new()).unwrap();
    let Tangency::Tangent { bound } = got else {
        panic!("{got:?}");
    };
    assert!(bound < 1e-9, "{bound}");
    // a few pieces, not a split to the rounding
    assert!(budget.used() < 200, "{}", budget.used());
}

#[test]
fn a_nurbs_twin_box_is_square() {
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
    let twin = nurbs_twin(&m.body);
    for e in twin.edges() {
        parts_by(&twin, e.id(), FRAC_PI_2, 1e-9);
    }
}

#[test]
fn a_nurbs_twin_cylinder_has_square_caps_and_a_tangent_seam() {
    // the twin's wall is a rational net: its normal along the caps' circles and the seam
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let twin = nurbs_twin(&m.body);
    let f = m.faces;
    for cap in [f.bottom, f.top] {
        let es = between(&twin, f.wall, cap);
        assert!(!es.is_empty());
        for e in es {
            parts_by(&twin, e, FRAC_PI_2, 1e-9);
        }
    }
    let s = seams(&twin);
    assert!(!s.is_empty());
    for e in s {
        match tangency(&twin, e, 1e-6) {
            Tangency::Tangent { bound } => assert!(bound < 1e-9, "{bound}"),
            other => panic!("{e}: {other:?}"),
        }
    }
}

#[test]
fn a_nurbs_twin_stadium_is_tangent_where_its_lines_meet_its_arcs() {
    // tangent to a micro-radian on a modest budget: the normals are Taylor models along the
    // pcurves, so the bound falls with the piece faster than its width
    let (body, f) = stadium();
    let twin = nurbs_twin(&body);
    let walls = &f.walls[0];
    for (i, &w) in walls.iter().enumerate() {
        let next = walls[(i + 1) % walls.len()];
        for e in between(&twin, w, next) {
            let mut budget = Budget::new(10_000);
            match tangent_all_along(&twin, e, 1e-6, &mut budget, &Stop::new()) {
                Ok(Tangency::Tangent { bound }) => assert!(bound < 1e-9, "{bound}"),
                other => panic!("{e}: {other:?}"),
            }
        }
        for cap in [f.start, f.end] {
            for e in between(&twin, w, cap) {
                parts_by(&twin, e, FRAC_PI_2, 1e-9);
            }
        }
    }
}

#[test]
fn nurbs_edge_curve_between_planes() {
    // a NURBS curve with interior knots, along the crease of two planes 90 degrees apart
    let (body, e) = along_common::nurbs_crease();
    parts_by(&body, e, FRAC_PI_2, 1e-9);
}

#[test]
fn budget_and_stop() {
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    let mut tiny = Budget::new(3);
    assert!(matches!(
        tangent_all_along(&body, rim, deg(121.0), &mut tiny, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        tangent_all_along(&body, rim, deg(121.0), &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
}

#[test]
fn deterministic() {
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    let go = || {
        let mut b = Budget::unlimited();
        let t = tangent_all_along(&body, rim, deg(121.0), &mut b, &Stop::new()).unwrap();
        (t, b.used())
    };
    let first = go();
    assert!(matches!(first.0, Tangency::Tangent { .. }));
    for _ in 0..3 {
        assert_eq!(go(), first);
    }
}

/// [`tube_regularity`] of `e` at radius `d`.
fn tube(body: &scx_brep::Brep, e: EdgeId, d: f64, outward: bool) -> TubeRegularity {
    tube_regularity(body, e, d, outward, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_rims_tube_folds_past_its_radius_on_the_axis_side_only() {
    // The pin's #13685 truths on a cylinder r 3: a rim's curvature vector points at the axis
    // with length 1/3. Into the body (the arc from the wall's inward normal to the cap's),
    // max u . k is 1/3, so the tube is regular below d = 3 and folds past it; out of it the
    // arc faces away from the axis, max u . k is 0, and it never folds. The seam is
    // straight: k = 0. The same on the NURBS twin, its normals read through the uses.
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    let twin = nurbs_twin(&m.body);
    for body in [&m.body, &twin] {
        for cap in [f.bottom, f.top] {
            for e in between(body, f.wall, cap) {
                assert_eq!(tube(body, e, 2.9, false), TubeRegularity::Regular);
                assert_eq!(tube(body, e, 3.5, true), TubeRegularity::Regular);
                assert_eq!(tube(body, e, 100.0, true), TubeRegularity::Regular);
                match tube(body, e, 3.5, false) {
                    TubeRegularity::Folds { largest } => {
                        // The sizing names a radius proved regular, short of 3.
                        let r = largest.expect("a regular radius named");
                        assert!(r < 3.0 && r > 1.5, "{r}");
                        assert_eq!(tube(body, e, r, false), TubeRegularity::Regular);
                    }
                    v => panic!("rim at 3.5 inward: {v:?}"),
                }
            }
        }
        for e in seams(body) {
            assert_eq!(tube(body, e, 50.0, false), TubeRegularity::Regular);
        }
    }
    let e = between(&m.body, f.wall, f.top)[0];
    for d in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            tube_regularity(&m.body, e, d, true, &mut Budget::unlimited(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::BadOption { name: "d" }))
        );
    }
    let ghost = EdgeId::from_raw(999);
    assert_eq!(
        tube_regularity(
            &m.body,
            ghost,
            1.0,
            true,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(ghost)
        }))
    );
}

/// The pin's #33291 `a_round_holes_rim_folds_exactly_at_its_radius`: a rim between a plane
/// square to its axis and a cylinder of radius 2 is a circle on two surfaces turned about that
/// axis, so its tube's fold is decided by the closed form, not the bound over pieces, which
/// proved only about 1.33 of the radius. The pin's hole is drilled in a plate; its rim's arc
/// of normals out of the plate runs from the top's +Z to the wall's, at the axis. A solid
/// cylinder's rim read into the body has the same arc (the cap's -Z to the wall's, at the
/// axis): `d_max = 2`, and read out of it the arc runs away from the axis and never folds.
#[test]
fn a_round_rim_folds_exactly_at_its_radius() {
    const RHO: f64 = 2.0;
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(RHO),
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    let mut rims = 0;
    for cap in [f.bottom, f.top] {
        for e in between(&m.body, f.wall, cap) {
            rims += 1;
            for d in [1.5, 1.9, 1.95] {
                assert_eq!(tube(&m.body, e, d, false), TubeRegularity::Regular, "d {d}");
            }
            for d in [2.05, 2.5] {
                let TubeRegularity::Folds {
                    largest: Some(largest),
                } = tube(&m.body, e, d, false)
                else {
                    panic!("d {d}: not a fold");
                };
                assert!(
                    largest < RHO && RHO - largest < 1e-3,
                    "d {d}: largest {largest}"
                );
            }
            assert_eq!(tube(&m.body, e, 2.5, true), TubeRegularity::Regular);
        }
    }
    assert_eq!(rims, 2, "both rim circles must be checked");
}

/// Where the arc between the faces' normals is not read, the tube is decided on the edge's
/// curvature alone (the pin's #25823): `d |k| < 1` all along proves it regular whichever way
/// the arc turns, and nothing proves a fold. A sheet has no solid on either side, so none of
/// its arcs is read. Its rim is an ellipse of semi-axes `2 / cos 30` and `2`, `|k|` from
/// `cos^2 30 / 2 = 0.375` to `1 / (2 cos 30) = 0.577` (truth: the ellipse's curvature
/// `a b / (a^2 sin^2 + b^2 cos^2)^(3/2)` at the axes' ends).
#[test]
fn a_sheets_tubes_are_decided_on_the_curvature_alone() {
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    for outward in [true, false] {
        // 0.577 d < 1: regular, every edge of the sheet (its straight sides have k = 0)
        for e in body.edges().map(scx_brep::Edge::id) {
            assert_eq!(
                tube(&body, e, 1.0, outward),
                TubeRegularity::Regular,
                "{e:?}"
            );
        }
        // 0.375 d < 1 < 0.577 d at d = 2, and 0.375 d > 1 at d = 3: no lower bound of the
        // arc's reach is read, so neither is proved to fold
        for d in [2.0, 3.0] {
            assert_eq!(tube(&body, rim, d, outward), TubeRegularity::NotCertified);
        }
    }
}

/// `tangent_between` (two faces read before they are sewn, the defeature's extended
/// neighbours) gives `tangent_all_along`'s answer on every edge of a closed block: each
/// face's front is its way out, so no face is turned.
#[test]
fn tangent_between_agrees_with_the_edges_of_a_block() {
    use scx_bodyq::tangent_between;
    use scx_brep::EdgeShape;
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
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("collapsed edge")
        };
        let f: Vec<_> = e.fins().map(|f| f.face).collect();
        let face = |i: usize| (m.body.face(f[i]).unwrap().surface(), f[i], false);
        for angle in [SMOOTH, FRAC_PI_2 + 1e-12] {
            let got = tangent_between(
                curve,
                *interval,
                [face(0), face(1)],
                [None, None],
                angle,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let want = tangency(&m.body, e.id(), angle);
            assert_eq!(
                matches!(got, Tangency::Tangent { .. }),
                matches!(want, Tangency::Tangent { .. }),
                "{}: {got:?} vs {want:?}",
                e.id()
            );
        }
    }
}

/// A plane touching a cylinder along a ruling: tangent there with both fronts outward, and
/// folded back (the angle pi) with one of them turned.
#[test]
fn tangent_between_a_plane_and_a_cylinder_along_a_ruling() {
    use scx_bodyq::tangent_between;
    use scx_brep::FaceId;
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Plane, Surface};
    let cyl = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
    );
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let ruling = Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::Z).unwrap());
    let span = Extent1d::new(0.0, 5.0).unwrap();
    let run = |turned: bool| {
        tangent_between(
            &ruling,
            span,
            [
                (&cyl, FaceId::from_raw(0), false),
                (&plane, FaceId::from_raw(1), turned),
            ],
            [None, None],
            SMOOTH,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(
        matches!(run(false), Tangency::Tangent { .. }),
        "{:?}",
        run(false)
    );
    match run(true) {
        Tangency::NotTangent { angle, .. } => assert!(angle.hi >= PI - 1e-9, "{angle:?}"),
        other => panic!("expected NotTangent, got {other:?}"),
    }
}

/// A plane touching a cylinder's NURBS image along a ruling (the defeature's extended round
/// against a flat's plane, PF1573): the NURBS face is read through the ruling's exact pcurve
/// on its net, as `tangent_all_along` reads a NURBS face through its use. Tangent with both
/// fronts outward, folded back with the plane turned; with no pcurve the NURBS face cannot
/// be read and the call is `Unsupported` naming it.
#[test]
fn tangent_between_a_plane_and_a_nurbs_cylinder_reads_the_net_through_a_pcurve() {
    use scx_bodyq::{BodyqError, BodyqUnsupported, tangent_between};
    use scx_brep::FaceId;
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    use scx_num::units::Resolution;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Plane, Surface, pcurve_of};
    use std::sync::Arc;
    let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap();
    // A quarter turn from the ruling at x = 2, and a height past the span read.
    let over = Extent2d::from_bounds(0.0, -1.0, FRAC_PI_2 * 2.0, 6.0).unwrap();
    let net = Surface::Nurbs(Arc::new(cyl.to_nurbs(&over).unwrap()));
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let ruling = Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::Z).unwrap());
    let span = Extent1d::new(0.0, 5.0).unwrap();
    let pcurve = pcurve_of(&ruling, &net, span, Resolution::default()).unwrap();
    let (fn_, fp) = (FaceId::from_raw(0), FaceId::from_raw(1));
    let run = |turned: bool, pc: Option<&scx_curve::Curve2>| {
        tangent_between(
            &ruling,
            span,
            [(&net, fn_, false), (&plane, fp, turned)],
            [pc.map(|p| (p, Sense::Forward)), None],
            SMOOTH,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let got = run(false, Some(&pcurve)).unwrap();
    assert!(matches!(got, Tangency::Tangent { .. }), "{got:?}");
    match run(true, Some(&pcurve)).unwrap() {
        Tangency::NotTangent { angle, .. } => assert!(angle.hi >= PI - 1e-9, "{angle:?}"),
        other => panic!("expected NotTangent, got {other:?}"),
    }
    match run(false, None) {
        Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs { at })) => {
            assert_eq!(at, Entity::Face(fn_));
        }
        other => panic!("expected Unsupported, got {other:?}"),
    }
}

/// A net that folds along a knot line (level for `y < 0`, climbing 10 in 40 past it), read along
/// the fold against the level plane: the face is on one side of the fold, left of its loop, so
/// its use's sense decides which half is read. Level where the loop has the level half on its
/// left, `atan(10 / 40)` where it has the other, along the line and against it, the net given
/// first or second. The senses compare no normals: the plane turned over is `pi` away or `pi`
/// less the climb.
#[test]
fn tangent_between_reads_a_folded_net_on_the_side_its_use_is_on() {
    use scx_bodyq::tangent_between;
    use scx_brep::FaceId;
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_num::units::Resolution;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface, pcurve_of};
    use std::sync::Arc;
    let points = [0.0, 100.0]
        .iter()
        .flat_map(|&x| [[x, -40.0, 0.0], [x, 0.0, 0.0], [x, 40.0, 10.0]])
        .collect();
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(u, v, Net::new(2, 3, points).unwrap(), None).unwrap();
    let net = Surface::Nurbs(Arc::new(net));
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let span = Extent1d::new(0.0, 100.0).unwrap();
    let climb = fmath::atan(0.25);
    // Along `+x` the level half is on the right, along `-x` on the left.
    for (from, way, level) in [
        (0.0, Vec3::X, Sense::Reversed),
        (100.0, -Vec3::X, Sense::Forward),
    ] {
        let line = Curve::Line(Line::new(Point3::new(from, 0.0, 0.0), way).unwrap());
        let image = pcurve_of(&line, &net, span, Resolution::default()).unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            for turned in [false, true] {
                for swapped in [false, true] {
                    let mut faces = [
                        (&net, FaceId::from_raw(0), false),
                        (&plane, FaceId::from_raw(1), turned),
                    ];
                    let mut images = [Some((&image, sense)), None];
                    if swapped {
                        faces.reverse();
                        images.reverse();
                    }
                    let got = tangent_between(
                        &line,
                        span,
                        faces,
                        images,
                        SMOOTH,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    let own = if sense == level { 0.0 } else { climb };
                    let want = if turned { PI - own } else { own };
                    let case = format!("from {from} {sense:?} turned {turned} swapped {swapped}");
                    match got {
                        Tangency::Tangent { .. } => assert!(want == 0.0, "{case}"),
                        Tangency::NotTangent { angle, .. } => assert!(
                            angle.lo <= want + 1e-9 && angle.hi >= want - 1e-9 && want > 0.0,
                            "{case}: {angle:?} for {want}"
                        ),
                        other @ Tangency::Undecided { .. } => panic!("{case}: {other:?}"),
                    }
                }
            }
        }
    }
}

/// A net level at `x = k` and steep about it, `S(u, v) = (64 d, v, 32 d^2 / h)` with `d = u - k`
/// within `h = 2^-17`, against the level plane: the angle at `u` is `atan(d / h)`. The edge's
/// pcurve on it is rational, `(k, 0), (k, 1/2), (k, 1)` with weights 1, 3, 1. At `k = 1e8` the
/// weighted points hold `u = k` exactly and the two are tangent. At `k = 100000000.1`, `3 k` is
/// stored `2^-25` short, so at the middle, where the weights sum to 2, `d = -2^-27` and the angle
/// is `atan(1 / 1024)`, over twice the one asked: equal control points are no proof that the
/// curve holds `u = k`.
#[test]
fn a_rational_pcurve_is_held_to_its_weighted_points() {
    use scx_bodyq::tangent_between;
    use scx_brep::FaceId;
    use scx_curve::{Curve, Curve2, Line};
    use scx_num::expansion::Expansion;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};
    use std::sync::Arc;
    let h = 1.0 / 131_072.0;
    let bezier = |lo: f64, hi: f64| KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let edge = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Y).unwrap());
    let span = Extent1d::new(0.0, 1.0).unwrap();
    for (k, short) in [(1e8, 0.0), (100_000_000.1, 1.0 / 33_554_432.0)] {
        let rows = [
            (-64.0 * h, 32.0 * h),
            (0.0, -32.0 * h),
            (64.0 * h, 32.0 * h),
        ];
        let rows = rows.iter().flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]]);
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, rows.collect()).unwrap();
        let net = NurbsSurface::new(bezier(k - h, k + h), v, net, None).unwrap();
        let net = Surface::Nurbs(Arc::new(net));
        let points = vec![[k, 0.0], [k, 0.5], [k, 1.0]];
        let image = NurbsCurve::new(bezier(0.0, 1.0), points, Some(vec![1.0, 3.0, 1.0])).unwrap();
        let stored = image.weighted_points().unwrap()[1][0];
        let off = Expansion::of(3.0)
            .mul(&Expansion::of(k))
            .sub(&Expansion::of(stored));
        assert_eq!(off.exact_double(), Some(short), "{k}");
        let image = Curve2::Nurbs(Arc::new(image));
        for sense in [Sense::Forward, Sense::Reversed] {
            for swapped in [false, true] {
                let mut faces = [
                    (&net, FaceId::from_raw(0), false),
                    (&plane, FaceId::from_raw(1), false),
                ];
                let mut images = [Some((&image, sense)), None];
                if swapped {
                    faces.reverse();
                    images.reverse();
                }
                let got = tangent_between(
                    &edge,
                    span,
                    faces,
                    images,
                    4.472_136e-4,
                    &mut Budget::new(100_000),
                    &Stop::new(),
                )
                .unwrap();
                let tangent = matches!(got, Tangency::Tangent { .. });
                assert_eq!(tangent, short == 0.0, "{k} {sense:?} {swapped}: {got:?}");
            }
        }
    }
}
