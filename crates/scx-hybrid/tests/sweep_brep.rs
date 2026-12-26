// Written for solidcorex. Apache-2.0.
//! Check path connectivity and trimmed face exclusion on constructed solids.

use scx_brep::{Brep, Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::{
    native::BrepSolid,
    sweep::{BallSweep, Separation},
};
use scx_make::{Span, Turn};
use scx_num::{
    budget::{Budget, Stop},
    frame::{Frame, Sense},
    units::Length,
    vector2d::{Point2, Vec2},
    vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const P: fn(f64, f64) -> Point2 = Point2::new;
const Q: fn(f64, f64, f64) -> Point3 = Point3::new;
const MM: fn(f64) -> Length = Length::from_mm;

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

fn checked(body: &Brep, doc: Document) -> Result<BrepSolid, String> {
    let checked = scx_check::contract_with_budget(
        body,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Manifold,
        &mut Budget::new(10_000_000),
    )
    .map_err(explain)?;
    BrepSolid::metered_only(checked.into_body()).map_err(explain)
}

fn segment(solid: &BrepSolid, a: Point3, b: Point3, r: f64) -> Result<Separation, String> {
    let mut work = Budget::new(2_000_000);
    BallSweep::new(a, b, MM(r))
        .map_err(explain)?
        .against_brep(solid, &mut work, &Stop::new())
        .map_err(explain)
}

fn plate() -> Result<BrepSolid, String> {
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::line(P(-5., -5.), P(5., -5.)),
            Segment::line(P(5., -5.), P(5., 5.)),
            Segment::line(P(5., 5.), P(-5., 5.)),
            Segment::line(P(-5., 5.), P(-5., -5.)),
        ],
        vec![vec![Segment::circle(P(0., 0.), 2.5, Sense::Reversed)]],
        doc.resolution(),
    )
    .map_err(explain)?;
    let shape = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(MM(-4.), MM(4.)),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(explain)?;
    checked(&shape.body, doc)
}

#[test]
fn a_five_mm_bore_keeps_tangency_unresolved() -> Result<(), String> {
    let body = plate()?;
    let (a, b) = (Q(0., 0., -8.), Q(0., 0., 8.));
    assert_eq!(segment(&body, a, b, 2.25)?, Separation::Separated);
    // Both end plates have the same trim. Reversing the move changes
    // which one it meets first, but the report follows face ID order.
    let first = body.body().faces().next().ok_or("first face")?.id();
    for r in [2.5, 2.75] {
        assert_eq!(segment(&body, a, b, r)?, Separation::Unresolved(first));
        assert_eq!(segment(&body, b, a, r)?, Separation::Unresolved(first));
    }
    Ok(())
}

#[test]
fn the_polyline_needs_one_exterior_centre_and_checks_every_move() -> Result<(), String> {
    let body = plate()?;
    let (a, b, c, d) = (
        Q(0., 0., -8.),
        Q(0., 0., -1.),
        Q(0.125, 0., 1.),
        Q(0., 0., 8.),
    );
    assert_eq!(segment(&body, b, c, 2.25)?, Separation::NoExteriorAnchor);
    let stop = Stop::new();
    let run = |points: &[Point3], work: &mut Budget| {
        BallSweep::path_against_brep(points, MM(2.25), &body, work, &stop)
    };
    let mut work = Budget::unlimited();
    let path = [a, b, b, c, d];
    assert_eq!(run(&path, &mut work), Ok(Separation::Separated));
    let used = work.used();
    assert!(used < 20_000);
    assert_eq!(
        run(&path, &mut Budget::new(used)),
        Ok(Separation::Separated)
    );
    assert_eq!(run(&path, &mut Budget::new(used - 1)), Err(Error::Limit));
    for points in [[a, b, c], [c, b, a], [c, a, b]] {
        assert_eq!(run(&points, &mut work), Ok(Separation::Separated));
    }
    assert_eq!(run(&[b, c], &mut work), Ok(Separation::NoExteriorAnchor));
    assert!(matches!(
        run(&[a, b, Q(0.5, 0., 0.), c, d], &mut work),
        Ok(Separation::Unresolved(_))
    ));
    for bad in [&[][..], &[a], &[a, b, Q(0., 0., f64::NAN)]] {
        assert_eq!(run(bad, &mut work), Err(Error::Invalid));
    }
    stop.set();
    assert_eq!(run(&path, &mut work), Err(Error::Cancelled));
    Ok(())
}

fn revolved(segments: Vec<Segment>) -> Result<BrepSolid, String> {
    let doc = Document::default();
    let section = Region::new(segments, vec![], doc.resolution()).map_err(explain)?;
    let shape = scx_make::revolve(
        &section,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(explain)?;
    checked(&shape.body, doc)
}

#[test]
fn conical_and_toroidal_walls_on_the_same_ring() -> Result<(), String> {
    let body = revolved(vec![
        Segment::line(P(2., -2.), P(4., -2.)),
        Segment::line(P(4., -2.), P(5., 0.)),
        Segment::Arc {
            centre: P(4., 0.),
            start: P(5., 0.),
            end: P(4., 1.),
            sense: Sense::Forward,
        },
        Segment::line(P(4., 1.), P(2., 1.)),
        Segment::line(P(2., 1.), P(2., -2.)),
    ])?;
    // The ring's axis is Y, and the inner radius is 2.
    assert_eq!(
        segment(&body, Q(0., -4., 0.), Q(0., 4., 0.), 1.75)?,
        Separation::Separated
    );
    let cone = body
        .body()
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .ok_or("cone")?;
    let torus = body
        .body()
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .ok_or("torus")?;
    // Each line meets one of the two outer walls at z=0.
    for (x, y, id) in [(4.5, -1., cone.id()), (4.8, 0.6, torus.id())] {
        assert_eq!(
            segment(&body, Q(x, y, -6.), Q(x, y, 6.), 0.125)?,
            Separation::Unresolved(id)
        );
    }
    Ok(())
}

#[test]
fn procedural_revolution_has_a_usable_distant_box() -> Result<(), String> {
    // Revolve half an ellipse on the outside of a ring.
    let body = revolved(vec![
        Segment::line(P(2., -1.), P(4., -1.)),
        Segment::Ellipse {
            centre: P(4., 0.),
            major: Vec2::new(2., 0.),
            ratio: 0.5,
            start: P(4., -1.),
            end: P(4., 1.),
            sense: Sense::Forward,
        },
        Segment::line(P(4., 1.), P(2., 1.)),
        Segment::line(P(2., 1.), P(2., -1.)),
    ])?;
    let wall = body
        .body()
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .ok_or("procedural")?;
    assert!(wall.bounding_box().is_some());
    assert_eq!(
        segment(&body, Q(20., -4., 0.), Q(20., 4., 0.), 1.)?,
        Separation::Separated
    );
    assert_eq!(
        segment(&body, Q(6., -4., 0.), Q(6., 4., 0.), 0.125)?,
        Separation::Unresolved(wall.id())
    );
    Ok(())
}
