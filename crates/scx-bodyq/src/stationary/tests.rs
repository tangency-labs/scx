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
    // A foot well beyond both ends of the search cannot win. The
    // threshold includes the entire face, so only the slope can decide.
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
    assert!(excludes(&mut Budget::new(work.used() - 1)).is_err());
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
