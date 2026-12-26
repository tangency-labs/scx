// Written for solidcorex. Apache-2.0.
//! Check path connectivity and trimmed face exclusion on constructed solids.

use scx_brep::{Brep, Document, Edge, EdgeShape, op::PlainCx};
use scx_curve::{Curve, Line};
use scx_field::Error;
use scx_hybrid::{
    native::BrepSolid,
    sweep::{BallSweep, Separation},
};
use scx_make::{Span, Turn};
use scx_num::{
    budget::{Budget, Stop},
    cert::{Basis, Recorded},
    fmath::hypot,
    frame::{Frame, Sense},
    units::{Accuracy, Length},
    vector2d::{Point2, Vec2},
    vector3d::Point3,
};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use std::sync::Arc;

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

/// A valid block whose corner stands 28 nm off its wall: the wall's edges there end 9 nm off
/// it, and the corner 19 nm off them, inside the check's two reaches of 10 nm. The ball meets
/// what the wall's own box does not hold.
#[test]
fn a_corner_and_an_edge_off_their_wall_keep_the_ball_away() -> Result<(), String> {
    let doc = Document::default();
    let size = [MM(2.), MM(2.), MM(2.)];
    let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
    let body = made.map_err(explain)?.body;
    let most = |x: fn(Point3) -> f64| {
        body.vertices()
            .map(|v| x(v.point()))
            .fold(f64::MIN, f64::max)
    };
    let corner = Q(most(|p| p.x), most(|p| p.y), most(|p| p.z));
    let id = body
        .vertices()
        .find(|v| v.point() == corner)
        .ok_or("no corner")?
        .id();
    let ends = body
        .edges()
        .filter(|e| e.start().id() == id || e.end().id() == id);
    let edges: Vec<_> = ends.map(Edge::id).collect();
    assert_eq!(edges.len(), 3);
    let mut draft = body.into_draft();
    for e in edges {
        let shape = &mut draft.edge_mut(e).ok_or("no edge")?.shape;
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = shape
        else {
            return Err("a block's edge is a line".into());
        };
        let o = l.origin();
        *l = Line::new(Q(o.x + 9e-6, o.y, o.z), l.direction()).map_err(explain)?;
    }
    draft.vertex_mut(id).ok_or("no corner")?.point.x += 28e-6;
    let (body, _) = draft.finish(&doc).map_err(explain)?;
    let solid = checked(&body, doc)?;
    let still = |x: f64, z: f64| {
        let at = Q(corner.x + 1. + x, corner.y, corner.z + z);
        segment(&solid, at, at, 1.)
    };
    // 27 nm off the wall: clear of its box and of the edges', but the corner is in the ball
    assert!(matches!(still(27e-6, 0.)?, Separation::Unresolved(_)));
    // 15 nm off the wall beside the edge's middle: clear of the wall, in reach of the edge
    assert!(matches!(still(15e-6, -1.)?, Separation::Unresolved(_)));
    assert_eq!(still(50e-6, 0.)?, Separation::Separated);
    assert_eq!(still(25e-6, -1.)?, Separation::Separated);
    Ok(())
}

/// A sphere's pole edge is a point with a record of its own, 1 um, wider than its vertex's. The
/// vertex stands 18 nm above the pole, so the edge's reach ends at z = 2.001028.
#[test]
fn a_pole_edge_keeps_the_ball_off_by_its_own_record() -> Result<(), String> {
    let doc = Document::default();
    let made = scx_make::sphere(&Frame::WORLD, MM(2.), &mut PlainCx::new().cx(&doc));
    let body = made.map_err(explain)?.body;
    let is_pole = |e: &Edge<'_>| matches!(e.shape(), EdgeShape::Collapsed);
    let north = body
        .edges()
        .find(|e| is_pole(e) && e.start().point().z > 0.)
        .ok_or("no north pole")?;
    let (edge, vertex) = (north.id(), north.start().id());
    let mut draft = body.into_draft();
    draft.edge_mut(edge).ok_or("no edge")?.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(MM(0.001)).ok_or("no accuracy")?,
        basis: Basis::Measured,
    }));
    draft.vertex_mut(vertex).ok_or("no vertex")?.point.z += 18e-6;
    let (body, _) = draft.finish(&doc).map_err(explain)?;
    let solid = checked(&body, doc)?;
    let still = |d: f64| segment(&solid, Q(0., 0., 3. + d), Q(0., 0., 3. + d), 1.);
    for d in [0.001_009, 0.001_014, 0.001_025] {
        assert!(matches!(still(d)?, Separation::Unresolved(_)), "{d}");
    }
    assert_eq!(still(0.001_030)?, Separation::Separated);
    Ok(())
}

/// The least distance from the segment `a b` to the solid of revolution about Z whose half
/// section holds `(r, z)` at the distance `off`: the least over 2,001 places, less their spacing.
fn clearance(a: Point3, b: Point3, off: impl Fn(f64, f64) -> f64) -> f64 {
    let d = b - a;
    let least = (0..=2000).map(|i| {
        let q = a + d * (f64::from(i) / 2000.);
        off(hypot(q.x, q.y), q.z)
    });
    least.fold(f64::INFINITY, f64::min) - d.dot(d).sqrt() / 4000.
}

/// Seeded sweeps past a whole ball, a cone with its tip and a ring, told apart by the solids'
/// own formulas: a separated sweep has a true gap, and one with a wide gap is separated.
#[test]
fn separated_sweeps_have_a_true_gap() -> Result<(), String> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let ball = scx_make::sphere(&Frame::WORLD, MM(2.), &mut cx).map_err(explain)?;
    let cone = scx_make::cone(&Frame::WORLD, [MM(2.), MM(0.)], MM(3.), &mut cx).map_err(explain)?;
    let ring = scx_make::torus(&Frame::WORLD, MM(3.), MM(1.), &mut cx).map_err(explain)?;
    let in_ball = |r: f64, z: f64| hypot(r, z) - 2.;
    // the cone's slant from (2, 0) to (0, 3), and its base
    let in_cone = |r: f64, z: f64| {
        let t = ((2. - r) * 2. + z * 3.) / 13.;
        let slant = hypot(r - 2. + 2. * t.clamp(0., 1.), z - 3. * t.clamp(0., 1.));
        let base = hypot((r - 2.).max(0.), z);
        let inside = z >= 0. && 3. * r + 2. * z <= 6.;
        slant.min(base) * if inside { -1. } else { 1. }
    };
    let in_ring = |r: f64, z: f64| hypot(r - 3., z) - 1.;
    let offs: [&dyn Fn(f64, f64) -> f64; 3] = [&in_ball, &in_cone, &in_ring];
    let mut seed = 20_261_226_u64;
    let mut next = |wide: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        wide * ((seed >> 40) as f64 / 8_388_608. - 1.)
    };
    for (body, off) in [ball.body, cone.body, ring.body].iter().zip(offs) {
        let solid = checked(body, Document::default())?;
        let (mut apart, mut wide) = (0, 0);
        for _ in 0..200 {
            let a = Q(next(6.), next(6.), next(6.));
            let b = Q(next(6.), next(6.), next(6.));
            let r = 0.75 + next(0.5);
            let gap = clearance(a, b, off) - r;
            let anchored = segment(&solid, a, b, r)?;
            if anchored == Separation::Separated {
                assert!(gap > -0.01, "{a:?} {b:?} {r} {gap}");
                apart += 1;
            } else if gap > 0.05 {
                assert_eq!(
                    anchored,
                    Separation::NoExteriorAnchor,
                    "{a:?} {b:?} {r} {gap}"
                );
                wide += 1;
            }
        }
        eprintln!("{apart} separated, {wide} with a gap and no anchor");
        assert!(apart >= 40);
    }
    Ok(())
}
