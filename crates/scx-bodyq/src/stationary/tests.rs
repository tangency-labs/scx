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
    let p = face.surface().point(uv);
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
    let (degree, knots, mid) = if crease {
        (1, vec![0., 0., 0.5, 1., 1.], 0.)
    } else {
        (2, vec![0., 0., 0., 1., 1., 1.], -1.)
    };
    let points = [(0., 1.), (0.5, mid), (1., 1.)]
        .into_iter()
        .flat_map(|(x, z)| [[x, 0., z], [x, 1., z]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(degree, knots).unwrap(),
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap()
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

#[test]
fn seventh_degree_rational_patch_with_a_retained_or_removed_foot() {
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
    let s = NurbsSurface::new(
        u,
        v,
        Net::new(8, 3, points).unwrap(),
        Some(Net::new(8, 3, weights).unwrap()),
    )
    .unwrap();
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
