// Written for solidcorex. Apache-2.0.
//! Rays cast straight down on a block askew in a ball: a ray that crosses
//! the ball's sphere outside the face it bounds is not searched for a dip toward it. And rays
//! that cross a trimmed sphere or cylinder only where it is cut away: the face is picked once,
//! at its rim or by the ray's start, whichever is nearer.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
use scx_bodyq::RayPicked;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn square_prism(frame: &Frame, h: f64, height: f64) -> Brep {
    let d = Document::default();
    let c = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i][0], c[i][1]),
                Point2::new(c[(i + 1) % 4][0], c[(i + 1) % 4][1]),
            )
        })
        .collect();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    scx_make::extrude(
        &r,
        frame,
        scx_make::Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(height),
        },
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The rays that pick a face, and the work the picks charged, of 400 rays straight down.
fn cast(b: &Brep) -> (usize, u64) {
    let mut budget = Budget::unlimited();
    let mut hits = 0;
    for i in 0..20 {
        for j in 0..20 {
            let (x, y) = (
                -15.0 + 30.0 * f64::from(i) / 19.0,
                -15.0 + 30.0 * f64::from(j) / 19.0,
            );
            let p = scx_bodyq::pick(
                b,
                Point3::new(x, y, 100.0),
                Vec3::new(0.0, 0.0, -1.0),
                EntityKind::Face,
                Length::from_mm(0.0),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            hits += usize::from(!p.is_empty());
        }
    }
    (hits, budget.used())
}

/// A block 28 x 28 x 22 on a plane square to (1, 2, 2), less what lies outside a ball 35 about
/// its middle: 400 rays down pick the same 281 rays, and the picks' work is the count of the
/// faces' crossings and boundary approaches. The ends of the rays, far above and below, are told
/// clear of the sphere without a search (340 units more when each was looked up), and no ray
/// that crosses the sphere outside the face searches it for a dip (22100 more).
#[test]
fn rays_crossing_a_ball_outside_its_face_search_no_dip() {
    let (part, _, _) = askew_ball_part();
    assert_eq!(cast(&part), (281, 12576));
}

/// The block askew in the ball, its frame and the ball's centre.
fn askew_ball_part() -> (Brep, Frame, Point3) {
    let n = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let askew = Frame::new(
        Point3::new(3.0, -4.0, 5.0),
        n,
        Vec3::new(2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0),
    )
    .unwrap();
    let prism = square_prism(&askew, 14.0, 22.0);
    let middle = Point3::new(3.0, -4.0, 5.0) + n * 11.0;
    let ball = run(|cx| {
        scx_make::sphere(
            &Frame::new(middle, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(17.5),
            cx,
        )
    })
    .unwrap()
    .body;
    let part = run(|cx| boolean(&prism, &ball, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    (part, askew, middle)
}

/// A ray from 0.05 mm inside a corner's spherical face, headed for the sphere's point below the
/// block's base (which the block cuts away), crosses the sphere only outside the face it starts
/// by: at an aperture of 0.1 mm it still picks that face at its origin, depth 0.
#[test]
fn a_ray_starting_by_a_balls_face_picks_it_at_its_origin() {
    let (part, askew, middle) = askew_ball_part();
    // The corner's direction from the centre, in the block's frame (14, 14, 11 of its half).
    let (x, y, z) = (askew.x().as_vec(), askew.y().as_vec(), askew.z().as_vec());
    let u = (x * 14.0 + y * 14.0 + z * 11.0)
        .normalized()
        .unwrap()
        .as_vec();
    let origin = middle + u * (17.5 - 0.05);
    let below = middle - z * 17.5;
    let picks = scx_bodyq::pick(
        &part,
        origin,
        below - origin,
        EntityKind::Face,
        Length::from_mm(0.1),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let at_origin: Vec<_> = picks.iter().filter(|p| p.depth.abs() <= 1e-9).collect();
    assert!(
        !at_origin.is_empty() && at_origin.iter().all(|p| p.distance <= 0.1),
        "{picks:?}"
    );
}

/// The hits on `part`'s one face of the kind `is`, of a ray from `o` along `d`.
fn hits_on(
    part: &Brep,
    is: fn(&Surface) -> bool,
    o: [f64; 3],
    d: [f64; 3],
    aperture: f64,
) -> Vec<RayPicked> {
    let faces: Vec<_> = part.faces().filter(|f| is(f.surface())).collect();
    assert_eq!(faces.len(), 1);
    let want = Entity::Face(faces[0].id());
    let mut picks = scx_bodyq::pick(
        part,
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(d[0], d[1], d[2]),
        EntityKind::Face,
        Length::from_mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    picks.retain(|p| p.entity == want);
    picks
}

/// One hit, at one of `depths`, `distance` from the ray.
fn one(hits: &[RayPicked], depths: &[f64], distance: f64) {
    assert_eq!(hits.len(), 1, "{hits:?}");
    let h = hits[0];
    assert!(
        depths.iter().any(|d| (h.depth - d).abs() < 1e-6) && (h.distance - distance).abs() < 1e-8,
        "{h:?}, not at {depths:?}, {distance} off"
    );
}

/// Where the ball of radius 10 is cut square to x: its rim there is a circle of radius 0.2.
fn cut_at() -> f64 {
    (100.0_f64 - 0.04).sqrt()
}

/// A ball of radius 10 about the origin, its seam away from both ends of the x axis, less what
/// lies past [`cut_at`] along x.
fn ball_less_a_cap() -> Brep {
    let ball = run(|cx| {
        scx_make::sphere(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap(),
            Length::from_mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let past = Frame::new(
        Point3::new(cut_at(), 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::Y,
    )
    .unwrap();
    let tool = square_prism(&past, 5.0, 5.0);
    run(|cx| boolean(&ball, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

const fn is_sphere(s: &Surface) -> bool {
    matches!(s, Surface::Sphere(_))
}

const fn is_cylinder(s: &Surface) -> bool {
    matches!(s, Surface::Cylinder(_))
}

/// Along x from inside the ball, the sphere is crossed where its cap is cut away. The face's
/// nearest is then the rim, 0.2 off, or its far side behind the start: the nearer is the one hit.
#[test]
fn a_cut_away_crossing_picks_the_nearer_of_the_rim_and_the_start() {
    let part = ball_less_a_cap();
    let x = [1.0, 0.0, 0.0];
    // The start is 0.5 off the far side: the rim wins, though the start is within the aperture.
    let h = hits_on(&part, is_sphere, [-9.5, 0.0, 0.0], x, 1.0);
    one(&h, &[9.5 + cut_at()], 0.2);
    // The start is 0.05 off: it wins, and it is still the only hit.
    let h = hits_on(&part, is_sphere, [-9.95, 0.0, 0.0], x, 1.0);
    one(&h, &[0.0], 0.05);
    // Neither is within the aperture.
    assert!(hits_on(&part, is_sphere, [-9.5, 0.0, 0.0], x, 0.1).is_empty());
}

/// A ray touching the sphere inside the face is on it there; one touching it where the cap is
/// cut away comes nearest at the rim, on either side.
#[test]
fn a_touching_ray_is_picked_on_the_face_or_at_the_rim() {
    let part = ball_less_a_cap();
    let h = hits_on(&part, is_sphere, [-5.0, 10.0, 0.0], [1.0, 0.0, 0.0], 0.1);
    one(&h, &[5.0], 0.0);
    let h = hits_on(&part, is_sphere, [10.0, -5.0, 0.0], [0.0, 1.0, 0.0], 0.1);
    one(&h, &[4.8, 5.2], 10.0 - cut_at());
}

/// From the ball's centre through a point of the rim and through its vertex: one hit there.
#[test]
fn a_ray_through_the_rim_or_its_vertex_is_picked_once() {
    let part = ball_less_a_cap();
    let v = part
        .vertices()
        .map(scx_brep::Vertex::point)
        .find(|p| (p.x - cut_at()).abs() < 1e-9)
        .expect("the rim has a vertex");
    for to in [[cut_at(), 0.12, 0.16], [v.x, v.y, v.z]] {
        one(&hits_on(&part, is_sphere, [0.0; 3], to, 0.1), &[10.0], 0.0);
    }
}

/// A cylinder of radius 10 about z cut square to (0, -1, 1) through the origin, its part above
/// kept, all moved `x` along x; `down` runs its axis, and with it its rim, the other way.
fn cut_cylinder(down: bool, x: f64) -> Brep {
    let (foot, axis) = if down {
        (20.0, Vec3::new(0.0, 0.0, -1.0))
    } else {
        (-20.0, Vec3::Z)
    };
    let bar = run(|cx| {
        scx_make::cylinder(
            &Frame::new(Point3::new(x, 0.0, foot), axis, Vec3::X).unwrap(),
            Length::from_mm(10.0),
            Length::from_mm(40.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let r2 = 2.0_f64.sqrt();
    let below = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(0.0, 1.0 / r2, -1.0 / r2),
        Vec3::X,
    )
    .unwrap();
    let tool = square_prism(&below, 40.0, 60.0);
    run(|cx| boolean(&bar, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A ray down (0, -1, -1.2) from 0.05 outside a cut cylinder's wall crosses it below the cut:
/// the rim at (0, 10, 10), nearer than the start, is the one hit. Down a ruling, the wall has no
/// hit.
#[test]
fn a_ray_past_a_cylinders_cut_is_picked_at_its_rim_and_along_a_ruling_not_at_all() {
    let part = cut_cylinder(false, 0.0);
    let o = [0.0, 10.05, 10.01];
    let h = hits_on(&part, is_cylinder, o, [0.0, -1.0, -1.2], 0.1);
    // From the start the rim is (0, -0.05, -0.01).
    let long = 2.44_f64.sqrt();
    one(&h, &[0.062 / long], 0.05 / long);
    let h = hits_on(&part, is_cylinder, [10.0, 0.0, 30.0], [0.0, 0.0, -1.0], 0.1);
    assert!(h.is_empty(), "{h:?}");
}

/// A ray 0.04 below a cylinder's slanting cut and parallel to it passes the rim's top (0, 10, 10)
/// and its bottom (0, -10, -10) at the same distance, `0.04 / sqrt 2`: the pick is the one it
/// comes to first, from either end and whichever way the rim runs. A ray turned until the far one
/// is the nearer, by 14 nm or by a micron and a half, is picked there. The same a kilometre out
/// along x, square to all of it: how far the ray is from the origin decides nothing.
#[test]
fn of_two_rim_places_as_near_the_first_along_the_ray_is_picked() {
    let r2 = 2.0_f64.sqrt();
    for (down, x) in [(false, 0.0), (true, 0.0), (false, 1e6), (true, 1e6)] {
        let part = cut_cylinder(down, x);
        let top = [x, 10.05, 10.01];
        let h = hits_on(&part, is_cylinder, top, [0.0, -1.0, -1.0], 0.1);
        one(&h, &[0.06 / r2], 0.04 / r2);
        let bottom = [x, -10.05, -10.09];
        let h = hits_on(&part, is_cylinder, bottom, [0.0, 1.0, 1.0], 0.1);
        one(&h, &[0.14 / r2], 0.04 / r2);
        for turn in [1e-9, 1e-7] {
            // The far place is `20 turn / sqrt 2` nearer than the first one, or farther.
            let h = hits_on(&part, is_cylinder, top, [0.0, -1.0, -1.0 + turn], 0.1);
            one(&h, &[40.06 / r2], (0.04 - 20.05 * turn) / r2);
            let h = hits_on(&part, is_cylinder, top, [0.0, -1.0, -1.0 - turn], 0.1);
            one(&h, &[0.06 / r2], 0.04 / r2);
        }
    }
}
