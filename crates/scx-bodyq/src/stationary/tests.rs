// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used)]
use super::*;
use scx_brep::{
    Brep, Document,
    iso_face::{box_loops, iso_sheet},
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

fn sheet(s: &NurbsSurface<3>, hole: Option<Extent2d>) -> Brep {
    let mut loops = box_loops(&s.domain()).unwrap();
    if let Some(b) = hole {
        let rim = box_loops(&b).unwrap().pop().unwrap();
        loops.push(rim.into_iter().rev().map(|[a, b]| [b, a]).collect());
    }
    iso_sheet(
        &Surface::from(s.clone()),
        s,
        loops,
        hole.is_none(),
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

fn saddle() -> NurbsSurface<3> {
    let k = KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
    let coords = [0., 0.25, 0.75, 1.];
    let points = coords
        .into_iter()
        .flat_map(|x| coords.map(|y| [x, y, x * y]))
        .collect();
    NurbsSurface::new(k.clone(), k, Net::new(4, 4, points).unwrap(), None).unwrap()
}

#[test]
fn a_trim_past_an_open_end_needs_more_than_the_natural_spans() {
    let flat = |end| {
        let u = KnotVector::new(1, vec![0., 0., end, end]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = vec![[0., 0., 0.], [0., 1., 0.], [end, 0., 0.], [end, 1., 0.]];
        NurbsSurface::new(u, v, Net::new(2, 2, points).unwrap(), None).unwrap()
    };
    let body = sheet(&flat(1.), None);
    let id = body.faces().next().unwrap().id();
    let mut draft = body.edit();
    // The same plane x=u, y=v. Leave the outer loop at x=1.
    let end = 1. - 1e-6;
    draft.face_mut(id).unwrap().surface = Surface::from(flat(end));
    let body = draft
        .finish(&Document::default())
        .map_err(|e| e.cause)
        .unwrap()
        .0;
    let face = body.face(id).unwrap();
    assert!(face.uv_cover().unwrap().x_max() <= end);
    assert!(face.net_reach().unwrap().x_max() >= 1.);
    // The squared distance decreases across the entire natural domain,
    // then has an interior zero on the continuation of the last span.
    let uv = scx_num::vector2d::Point2::new(end.midpoint(1.), 0.5);
    assert_eq!(face.contains_uv(uv), Some(UvSide::Inside));
    // This threshold includes the entire face. Only the slope can
    // exclude the distant foot, including on the continued cell.
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    let excludes = |budget: &mut Budget| {
        excludes_interior_minimum(
            face,
            Point3::new(2., 0.5, 0.),
            Length::from_mm(4.),
            budget,
            &stop,
        )
    };
    assert!(excludes(&mut work).unwrap());
    assert!(excludes(&mut Budget::new(work.used())).unwrap());
    assert!(matches!(
        excludes(&mut Budget::new(work.used() - 1)),
        Err(BodyqError::Exhausted { .. })
    ));
    let p = face.surface().point(uv);
    assert_eq!(
        trimmed_spline_distance(
            face,
            p,
            Length::from_mm(0.5),
            Length::from_mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyqError::Unsupported(BodyqUnsupported::TrimmedSpline {
            face: id,
            reason: Reason::OutsideDomain,
        }))
    );
    assert!(
        !excludes_interior_minimum(
            face,
            p,
            Length::from_mm(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    );
}

#[test]
fn removal_of_the_stationary_point_changes_the_proof() {
    let stop = Stop::new();
    let p = Point3::new(0.5, 0.5, 0.25);
    let test = |body: &Brep, work: &mut Budget, stop: &Stop| {
        excludes_interior_minimum(
            body.faces().next().unwrap(),
            p,
            Length::from_mm(0.2),
            work,
            stop,
        )
    };
    let full = sheet(&saddle(), None);
    assert!(!test(&full, &mut Budget::unlimited(), &stop).unwrap());
    let cut = sheet(&saddle(), Extent2d::from_bounds(0.375, 0.375, 0.625, 0.625));
    let mut work = Budget::unlimited();
    assert!(test(&cut, &mut work, &stop).unwrap());
    let limit = work.used();
    assert!(test(&cut, &mut Budget::new(limit), &stop).unwrap());
    assert!(matches!(
        test(&cut, &mut Budget::new(limit - 1), &stop),
        Err(BodyqError::Exhausted { .. })
    ));
    stop.set();
    assert!(matches!(
        test(&cut, &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    ));
    // At a hole edge the trim enclosure intersects the stationary cell.
    let touching = sheet(&saddle(), Extent2d::from_bounds(0.5, 0.375, 0.625, 0.625));
    assert!(!test(&touching, &mut Budget::unlimited(), &Stop::new()).unwrap());
}

fn trough(crease: bool) -> NurbsSurface<3> {
    trough_to(crease, 1.)
}

fn trough_to(crease: bool, end: f64) -> NurbsSurface<3> {
    let (degree, knots, mid) = if crease {
        (1, vec![0., 0., 0.5, 1., 1.], 0.)
    } else {
        (2, vec![0., 0., 0., 1., 1., 1.], -1.)
    };
    let points = [(0., 1.), (0.5, mid), (1., 1.)]
        .into_iter()
        .flat_map(|(x, z)| [[x, 0., z], [x, end, z]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(degree, knots).unwrap(),
        KnotVector::new(1, vec![0., 0., end, end]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

#[test]
fn the_crease_continues_past_the_transverse_end() {
    let body = sheet(&trough(true), None);
    let id = body.faces().next().unwrap().id();
    let mut draft = body.edit();
    let end = 1. - 1e-6;
    draft.face_mut(id).unwrap().surface = Surface::from(trough_to(true, end));
    let body = draft
        .finish(&Document::default())
        .map_err(|e| e.cause)
        .unwrap()
        .0;
    let face = body.face(id).unwrap();
    assert!(face.net_reach().unwrap().y_max() >= 1.);
    let excludes = |x| {
        excludes_interior_minimum(
            face,
            Point3::new(x, end.midpoint(1.), -0.125),
            Length::from_mm(8.),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    // Below the crease the minimum is on its continuation. Far to
    // the right both sides descend, including the neighbouring strip.
    assert!(!excludes(0.5));
    assert!(excludes(4.));
}

#[test]
fn a_hole_hiding_one_minimum_does_not_exclude_another() {
    // z = (2x - 1)^2. The left foot is trimmed away. A point at
    // x = 0.9 on the surviving right branch is within 0.5 mm.
    let body = sheet(&trough(false), Extent2d::from_bounds(0.03, 0.3, 0.23, 0.7));
    let face = body.faces().next().unwrap();
    let p = Point3::new(0.48, 0.5, 0.75);
    let proof = |r| {
        excludes_interior_minimum(
            face,
            p,
            Length::from_mm(r),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(proof(0.25));
    assert!(!proof(0.5));
}

#[test]
fn a_knot_crease_can_minimise_without_a_stationary_foot() {
    let body = sheet(&trough(true), None);
    let face = body.faces().next().unwrap();
    assert!(
        !excludes_interior_minimum(
            face,
            Point3::new(0.5, 0.5, -0.2),
            Length::from_mm(0.3),
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .unwrap()
    );
}

#[test]
fn a_ridge_in_squared_distance_excludes_both_spans() {
    // At (1/2,1/2,2) above z=|2u-1|, half the squared-distance
    // slope in u is 5u+3/2 on the left and 5u-13/2 on the right.
    // Distance decreases away from the crease. A joined range
    // contains zero even though the minima are on the outer rim.
    let s = trough(true);
    for patch in [&s, &s.swapped()] {
        let body = sheet(patch, None);
        let face = body.faces().next().unwrap();
        let run = |work: &mut Budget| {
            excludes_interior_minimum(
                face,
                Point3::new(0.5, 0.5, 2.),
                Length::from_mm(2.5),
                work,
                &Stop::new(),
            )
        };
        let mut work = Budget::unlimited();
        assert!(run(&mut work).unwrap());
        // One call, four uses, five breakpoints and two single-piece cells.
        assert_eq!(work.used(), 12);
        assert!(matches!(
            run(&mut Budget::new(11)),
            Err(BodyqError::Exhausted { .. })
        ));
    }
}

#[test]
fn only_the_missing_pole_in_the_axial_direction_can_be_excluded() {
    use scx_num::frame::{Frame, Sense};
    let make = |sense| scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(2.), sense).unwrap();
    let forward = make(Sense::Forward);
    let reverse = make(Sense::Reversed);
    let cover = Extent2d::from_bounds(0., 0., 1., 0.75).unwrap();
    let p = Point3::new(0., 0., 3.);
    assert!(missing_pole(&forward, p, cover));
    assert!(!missing_pole(&reverse, p, cover));
    assert!(missing_pole(&reverse, Point3::new(0., 0., -3.), cover));
    assert!(!missing_pole(&forward, Point3::ORIGIN, cover));
    assert!(!missing_pole(
        &forward,
        Point3::new(f64::from_bits(1), 0., 3.),
        cover
    ));
    assert!(!missing_pole(&forward, Point3::new(3., 0., 0.), cover));
    assert!(!missing_pole(
        &forward,
        p,
        Extent2d::from_bounds(0., 0., 1., 1.).unwrap()
    ));
}

fn prove_cut(s: &NurbsSurface<3>, p: Point3, through: f64) {
    let test = |body: &Brep, work: &mut Budget, stop: &Stop| {
        excludes_interior_minimum(
            body.faces().next().unwrap(),
            p,
            Length::from_mm(through),
            work,
            stop,
        )
    };
    let stop = Stop::new();
    let full = sheet(s, None);
    assert!(!test(&full, &mut Budget::unlimited(), &stop).unwrap());
    let cut = sheet(s, Extent2d::from_bounds(0.375, 0.375, 0.625, 0.625));
    let mut work = Budget::unlimited();
    assert!(test(&cut, &mut work, &stop).unwrap());
    let cost = work.used();
    assert!(test(&cut, &mut Budget::new(cost), &stop).unwrap());
    assert!(matches!(
        test(&cut, &mut Budget::new(cost - 1), &stop),
        Err(BodyqError::Exhausted { .. })
    ));
    stop.set();
    assert!(matches!(
        test(&cut, &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    ));
}

#[test]
fn a_hole_can_exclude_the_only_minimum_on_a_knot_crease() {
    // At the bottom of z=|2x-1| both u-slopes are nonzero. The
    // retained interior after cutting has no local minimum.
    let s = trough(true);
    for patch in [&s, &s.swapped()] {
        prove_cut(patch, Point3::new(0.5, 0.5, -0.125), 0.25);
    }
}

#[test]
fn a_rational_corner_requires_all_four_incident_spans() {
    let k = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
    let a = [0_f64, 0.5, 1.];
    let points = a
        .into_iter()
        .flat_map(|x| a.map(|y| [x, y, (x - 0.5).abs() + (y - 0.5).abs()]))
        .collect();
    let weights = vec![1., 1., 1., 1., 1.5, 1., 1., 1., 1.];
    let s = NurbsSurface::new(
        k.clone(),
        k,
        Net::new(3, 3, points).unwrap(),
        Some(Net::new(3, 3, weights).unwrap()),
    )
    .unwrap();
    // Each quadrant is a rational parametrisation of one planar
    // ramp. The unique closest point is their common vertex.
    prove_cut(&s, Point3::new(0.5, 0.5, -0.125), 0.25);
}

fn seventh_degree() -> NurbsSurface<3> {
    let u = KnotVector::new(7, [vec![0.; 8], vec![1.; 8]].concat()).unwrap();
    let v = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    // A symmetric net. At (1/2,1/2) the paired u,v
    // products give the exact x,y midpoint by reflection.
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for x in [0_f64, 0.125, 0.25, 0.375, 0.625, 0.75, 0.875, 1.] {
        for y in [0_f64, 0.5, 1.] {
            let middle = (x - 0.5).abs() == 0.125 && y == 0.5;
            points.push([x, y, if middle { 1. } else { 0. }]);
            weights.push(if middle { 1.5 } else { 1. });
        }
    }
    NurbsSurface::new(
        u,
        v,
        Net::new(8, 3, points).unwrap(),
        Some(Net::new(8, 3, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn seventh_degree_rational_patch_with_a_retained_or_removed_foot() {
    let s = seventh_degree();
    // The two raised controls have product-basis mass
    // 2 * 35/128 * 1/2 = 35/128. Thus z = (3*35)/(256+35).
    prove_cut(&s, Point3::new(0.5, 0.5, 105. / 291.), 1. / 64.);
}

#[test]
fn adjacent_knots_are_enclosed_without_passing_a_second_line() {
    let lo = 0.5_f64;
    let hi = lo.next_up();
    let lines = [lo.next_down(), lo, hi, hi.next_up()];
    assert_eq!(neighbour(lo, hi, &lines, true), Some((lo.next_down(), lo)));
    assert_eq!(neighbour(lo, hi, &lines, false), Some((hi, hi.next_up())));
    assert_eq!(
        neighbour(-0., lo, &[0.], true),
        Some((0_f64.next_down(), 0.))
    );
    assert_eq!(neighbour(lo, hi, &[hi], true), None);
    assert_eq!(neighbour(lo, hi, &[lo], false), None);
}

#[test]
fn a_degree_one_grid_checks_only_the_downhill_neighbour() {
    let a = [0., 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.];
    let k = KnotVector::new(1, [vec![0.], a.to_vec(), vec![1.]].concat()).unwrap();
    let points = a.into_iter().flat_map(|x| a.map(|y| [x, y, 0.])).collect();
    let s = NurbsSurface::new(k.clone(), k, Net::new(9, 9, points).unwrap(), None).unwrap();
    let body = sheet(&s, None);
    let face = body.faces().next().unwrap();
    // For either sign, the u slope alone excludes every cell. Eight
    // cells touch the downhill outer rim and need no adjacent piece.
    for x in [-1., 2.] {
        let run = |work: &mut Budget| {
            excludes_interior_minimum(
                face,
                Point3::new(x, -1., 1.),
                Length::from_mm(4.),
                work,
                &Stop::new(),
            )
        };
        let mut work = Budget::unlimited();
        assert!(run(&mut work).unwrap());
        assert_eq!(work.used(), 1 + 4 + 18 + 64 + 56);
        assert!(run(&mut Budget::new(work.used())).unwrap());
        assert!(matches!(
            run(&mut Budget::new(work.used() - 1)),
            Err(BodyqError::Exhausted { .. })
        ));
    }
}

fn bracket(body: &Brep, p: Point3, cap: f64, tol: f64) -> TrimmedSplineDistance {
    trimmed_spline_distance(
        body.faces().next().unwrap(),
        p,
        Length::from_mm(cap),
        Length::from_mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn a_negative_cap_is_refused_and_zero_is_a_valid_bound() {
    let body = sheet(&saddle(), None);
    let face = body.faces().next().unwrap();
    let mut work = Budget::unlimited();
    let stop = Stop::new();
    let cap = Length::from_mm(-0.5);
    let p = Point3::ORIGIN;
    let err =
        trimmed_spline_distance(face, p, cap, Length::from_mm(1e-6), &mut work, &stop).unwrap_err();
    assert_eq!(err, BodyqError::Refused(BodyqRefusal::NegativeCap));
    assert_eq!(err.name(), "negative_cap");
    assert!(!excludes_interior_minimum(face, p, cap, &mut work, &stop).unwrap());
    let result = bracket(&body, p, 0., 1e-6);
    assert_eq!(result.distance.lower(), 0.);
    assert_eq!(result.distance.upper(), 0.);
    assert_eq!(result.witness, None);
    assert_eq!(result.termination, SplineDistanceTermination::Converged);
}

#[test]
fn distance_rejects_high_degree_and_periodic_faces_separately() {
    let check = |s: &NurbsSurface<3>, reason| {
        let body = sheet(s, None);
        let face = body.faces().next().unwrap();
        let mut work = Budget::unlimited();
        let stop = Stop::new();
        let cap = Length::from_mm(1.);
        let p = Point3::ORIGIN;
        let err = trimmed_spline_distance(face, p, cap, Length::from_mm(1e-6), &mut work, &stop)
            .unwrap_err();
        assert_eq!(
            err,
            BodyqError::Unsupported(BodyqUnsupported::TrimmedSpline {
                face: face.id(),
                reason
            })
        );
        assert!(!excludes_interior_minimum(face, p, cap, &mut work, &stop).unwrap());
    };
    let u = KnotVector::new(8, [vec![0.; 9], vec![1.; 9]].concat()).unwrap();
    let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let points = (0..=8)
        .flat_map(|i| [0., 1.].map(|y| [f64::from(i) / 8., y, 0.]))
        .collect();
    let high = NurbsSurface::new(u, v.clone(), Net::new(9, 2, points).unwrap(), None).unwrap();
    check(&high, Reason::Degree);

    let u = KnotVector::new(1, vec![0., 0., 1., 2., 3., 3.]).unwrap();
    let points = [(0., 0.), (1., 0.), (0., 1.), (0., 0.)]
        .into_iter()
        .flat_map(|(x, y)| [0., 1.].map(|z| [x, y, z]))
        .collect();
    let periodic = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None)
        .unwrap()
        .with_period(U)
        .unwrap();
    check(&periodic, Reason::Periodic);
}

#[test]
fn subdivision_stalls_when_the_u_interval_has_no_midpoint() {
    // At 2^30 the unit interval runs out of binary64 midpoints at depth 22.
    let a = 1_073_741_824.;
    let u = KnotVector::new(1, vec![a, a, a + 1., a + 1.]).unwrap();
    let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let ps = vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]];
    let s = NurbsSurface::new(u, v, Net::new(2, 2, ps).unwrap(), None).unwrap();
    let p = Point3::new(1. / 3., 0.5, 0.125);
    let result = bracket(&sheet(&s, None), p, 0.5, 1e-30);
    assert_eq!(result.termination, SplineDistanceTermination::Stalled);
    assert!(result.distance.lower() <= 0.125 && 0.125 <= result.distance.upper());
}

#[test]
fn the_closer_untrimmed_foot_yields_to_a_retained_local_minimum() {
    // z=(2x-1)^2. With F the squared distance and F* at (7/8,1/2),
    // F-F* = (y-1/2)^2 + (8x-7)^2(16x-3)(16x-1)/1024.
    // At (1/8,1/2) this is negative. It can be negative only for
    // 1/16<x<3/16, where the polynomial term is >= -49/1024.
    // The hole removes that entire interval for |y-1/2|<1/4,
    // so the unique surviving minimum is (7/8,1/2), off the rim.
    let s = trough(false);
    let p = Point3::new(61. / 128., 0.5, 89. / 128.);
    let expected = 17. * 10_f64.sqrt() / 128.;
    let tol = 1e-8;
    let full = bracket(&sheet(&s, None), p, 0.5, tol);
    assert!(full.distance.upper() < expected);
    assert!(full.witness.unwrap().x < 0.25);

    let cut = sheet(&s, Extent2d::from_bounds(1. / 32., 0.25, 0.25, 0.75));
    let face = cut.faces().next().unwrap();
    let stop = Stop::new();
    let ask = |work: &mut Budget| {
        trimmed_spline_distance(
            face,
            p,
            Length::from_mm(0.5),
            Length::from_mm(tol),
            work,
            &stop,
        )
    };
    let mut work = Budget::unlimited();
    let result = ask(&mut work).unwrap();
    assert_eq!(result.termination, SplineDistanceTermination::Converged);
    let uv = result.witness.unwrap();
    assert!(uv.x > 0.75);
    assert_eq!(face.contains_uv(uv), Some(UvSide::Inside));
    let d = result.distance;
    assert!(d.lower() <= expected && expected <= d.upper());
    assert!(d.width() <= tol);
    assert_eq!(ask(&mut Budget::new(work.used())).unwrap(), result);
    assert!(matches!(
        ask(&mut Budget::new(work.used() - 1)),
        Err(BodyqError::Exhausted { .. })
    ));
    stop.set();
    assert!(matches!(
        ask(&mut Budget::unlimited()),
        Err(BodyqError::Cancelled)
    ));

    // A cap below the surviving minimum must not acquire a witness
    // from a midpoint or the closer foot in the hole.
    let small = bracket(&cut, p, 0.4, tol);
    assert_eq!(small.termination, SplineDistanceTermination::Converged);
    assert_eq!(small.witness, None);
    assert_eq!(small.distance.lower(), 0.4);
    assert_eq!(small.distance.upper(), 0.4);
}

#[test]
fn brackets_a_retained_crease_and_preserves_an_unresolved_lower_bound() {
    let full = sheet(&trough(true), None);
    let p = Point3::new(0.5, 0.5, -0.125);
    for tol in [1e-7, 1e-30] {
        let result = bracket(&full, p, 0.5, tol);
        let d = result.distance;
        assert!(d.lower() <= 0.125 && 0.125 <= d.upper());
        assert!(result.witness.is_some());
        if tol == 1e-7 {
            assert_eq!(result.termination, SplineDistanceTermination::Converged);
            assert!(d.width() <= tol);
        } else {
            assert_eq!(result.termination, SplineDistanceTermination::DepthLimit);
            assert!(d.width() > tol);
        }
    }
}

#[test]
fn minimum_on_a_hole_is_approached_from_the_retained_side() {
    let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let ps = vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]];
    let s = NurbsSurface::new(k.clone(), k, Net::new(2, 2, ps).unwrap(), None).unwrap();
    let body = sheet(&s, Extent2d::from_bounds(0.375, 0.375, 0.625, 0.625));
    let p = Point3::new(0.5, 0.5, 0.125);
    let expected = 2_f64.sqrt() / 8.;
    let result = bracket(&body, p, 0.5, 1e-4);
    let d = result.distance;
    assert!(d.lower() <= expected && expected <= d.upper());
    assert!(d.width() <= 1e-4);
    let limited = bracket(&body, p, 0.5, 1e-12);
    assert_eq!(limited.termination, SplineDistanceTermination::CellLimit);
    assert!(limited.distance.lower() <= expected && expected <= limited.distance.upper());
    assert!(limited.distance.width() > 1e-12);
    assert_eq!(
        body.faces()
            .next()
            .unwrap()
            .contains_uv(result.witness.unwrap()),
        Some(UvSide::Inside)
    );
}

#[test]
fn the_degree_seven_peak_is_retained_only_on_the_uncut_patch() {
    // The two raised basis functions sum to
    // a = 35 (u(1-u))^3 2v(1-v). Their height is 3a/(2+a).
    // The unique maximum is 105/291 at u=v=1/2. Outside the
    // hole a is at most 15/16 of its maximum, putting the
    // entire retained surface more than 9/64 below p.
    let s = seventh_degree();
    let p = Point3::new(0.5, 0.5, 0.5);
    let expected = 0.5 - 105. / 291.;
    let full = bracket(&sheet(&s, None), p, 0.25, 1e-7);
    assert!(full.distance.lower() <= expected && expected <= full.distance.upper());
    assert!(full.distance.width() <= 1e-7);
    assert!(full.witness.is_some());
    let cut = sheet(&s, Extent2d::from_bounds(0.375, 0.375, 0.625, 0.625));
    let cap = 9. / 64.;
    let result = bracket(&cut, p, cap, 1e-7);
    assert_eq!(result.witness, None);
    assert_eq!(result.distance.lower(), cap);
    assert_eq!(result.distance.upper(), cap);
}

/// Seeded points over the unit square less its middle quarter, whose distance is a formula: each
/// bracket holds it, at every cap, and a witness is a place of the face as near as it says.
#[test]
fn brackets_hold_the_distance_to_a_square_with_a_hole() {
    use scx_num::fmath::hypot;
    let k = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let ps = vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]];
    let s = NurbsSurface::new(k.clone(), k, Net::new(2, 2, ps).unwrap(), None).unwrap();
    let body = sheet(&s, Extent2d::from_bounds(0.25, 0.25, 0.75, 0.75));
    let face = body.faces().next().unwrap();
    let mut seed = 20_261_226_u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 40) as f64 / 16_777_216.
    };
    let mut capped = 0;
    for _ in 0..200 {
        let p = Point3::new(2. * next() - 0.5, 2. * next() - 0.5, next());
        let cap = 0.25 + next();
        let past = |x: f64| (x - x.clamp(0., 1.)).abs();
        let within = |x: f64| (x - 0.25).min(0.75 - x);
        let flat = if within(p.x) > 0. && within(p.y) > 0. {
            within(p.x).min(within(p.y))
        } else {
            hypot(past(p.x), past(p.y))
        };
        let want = hypot(flat, p.z).min(cap);
        let got = bracket(&body, p, cap, 1e-3);
        let d = got.distance;
        assert!(
            d.lower() <= want + 1e-12 && want <= d.upper() + 1e-12,
            "{p:?} {want} {d:?}"
        );
        match got.witness {
            Some(uv) => {
                assert_eq!(face.contains_uv(uv), Some(UvSide::Inside));
                let q = face.surface().point(uv);
                assert!((q - p).dot(q - p).sqrt() <= d.upper() + 1e-12);
            }
            None => capped += 1,
        }
    }
    assert!((20..180).contains(&capped), "{capped}");
}

// The periodic cross-section follows the triangle OX, XY, YO. The
// retained part YO, OX crosses the cut at O. Its own two-span net
// writes the exact edges on parameters to either side of that cut.
fn wrapped_corner(cut: f64) -> Brep {
    let wall = |u: Vec<f64>, profile: &[(f64, f64)]| {
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = profile
            .iter()
            .flat_map(|&(x, y)| [0., 1.].map(|z| [x, y, z]))
            .collect();
        NurbsSurface::new(u, v, Net::new(profile.len(), 2, points).unwrap(), None).unwrap()
    };
    let o = (0., 0.);
    let x = (1., 0.);
    let y = (0., 1.);
    let base = wall(vec![0., 0., 1., 2., 3., 3.], &[o, x, y, o])
        .with_period(U)
        .unwrap();
    let (a, b) = (cut - 1., cut + 1.);
    let piece = wall(vec![a, a, cut, b, b], &[y, o, x]);
    iso_sheet(
        &Surface::from(base),
        &piece,
        box_loops(&piece.domain()).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

#[test]
fn a_periodic_cut_cannot_hide_a_corner_or_a_wrapped_minimum() {
    for cut in [0., 3.] {
        let body = wrapped_corner(cut);
        let face = body.faces().next().unwrap();
        let excludes = |p, cap| {
            excludes_interior_minimum(
                face,
                p,
                Length::from_mm(cap),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        // Both smooth slopes point to the cut, a strict minimum.
        assert!(!excludes(Point3::new(-1., -1., 0.5), 2.));
        // The two retained spans each supply an interior zero.
        assert!(!excludes(Point3::new(0., 0.5, 0.5), 0.25));
        assert!(!excludes(Point3::new(0.5, 0., 0.5), 0.25));
        // Only the omitted diagonal would pass through this point.
        assert!(excludes(Point3::new(0.5, 0.5, 0.5), 0.25));
        // Even on the cut the vertical derivative excludes an interior foot.
        assert!(excludes(Point3::new(-1., -1., 2.), 3.));
    }
}

#[test]
fn wrapped_cells_use_the_callers_budget_and_stop() {
    let body = wrapped_corner(3.);
    let test = |work: &mut Budget, stop: &Stop| {
        excludes_interior_minimum(
            body.faces().next().unwrap(),
            Point3::new(0.5, 0.5, 0.5),
            Length::from_mm(0.25),
            work,
            stop,
        )
    };
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    assert!(test(&mut work, &stop).unwrap());
    assert!(test(&mut Budget::new(work.used()), &stop).unwrap());
    assert!(matches!(
        test(&mut Budget::new(work.used() - 1), &stop),
        Err(BodyqError::Exhausted { .. })
    ));
    stop.set();
    assert_eq!(test(&mut work, &stop), Err(BodyqError::Cancelled));
}

#[test]
fn the_original_and_adjacent_copies_do_not_cover_a_second_turn() {
    for cut in [-3., 6.] {
        let body = wrapped_corner(cut);
        let face = body.faces().next().unwrap();
        assert!(
            !excludes_interior_minimum(
                face,
                Point3::new(-1., -1., 2.),
                Length::from_mm(3.),
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .unwrap()
        );
    }
}

// Both ways past the knots at once: a copy across the cut of `u`, and
// the end polynomial past the open end of `v`.
#[test]
fn a_wrapped_trim_past_an_open_end_reads_the_copies_and_the_continuation() {
    let end = 1. - 1e-6;
    let short = |body: &Brep| {
        let id = body.faces().next().unwrap().id();
        let u = KnotVector::new(1, vec![0., 0., 1., 2., 3., 3.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., end, end]).unwrap();
        let points = [(0., 0.), (1., 0.), (0., 1.), (0., 0.)]
            .into_iter()
            .flat_map(|(x, y)| [0., end].map(|z| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        let mut draft = body.edit();
        draft.face_mut(id).unwrap().surface = Surface::from(net.with_period(U).unwrap());
        draft
            .finish(&Document::default())
            .map_err(|e| e.cause)
            .unwrap()
            .0
    };
    for cut in [0., 3.] {
        let body = short(&wrapped_corner(cut));
        let face = body.faces().next().unwrap();
        let reach = face.net_reach().unwrap();
        assert!(reach.y_max() >= 1. && (reach.x_min() < 0. || reach.x_max() > 3.));
        let excludes = |p, cap| {
            excludes_interior_minimum(
                face,
                p,
                Length::from_mm(cap),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        // a foot past the open end, on either side of the cut and on it
        let z = end.midpoint(1.);
        for (x, y) in [(0., 0.5), (0.5, 0.), (0., 0.)] {
            assert!(!excludes(Point3::new(x, y, z), 1e-7), "cut {cut}: {x} {y}");
        }
        // the omitted diagonal, away from the end
        assert!(excludes(Point3::new(0.5, 0.5, 0.5), 0.25));
        // the vertical slope holds on the continued cells too
        assert!(excludes(Point3::new(-1., -1., 2.), 3.));
    }
}
