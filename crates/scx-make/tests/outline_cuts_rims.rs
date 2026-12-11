// Written for solidcorex. Apache-2.0.
//! `scx_bodyq::outline_cuts` on bodies a boolean or a revolve made, so their rims are traced
//! or revolved curves, not the maker's circles (the pin's ops `measure::Body::outline_cuts`
//! tests, `solidcore-ops/src/measure.rs`):
//!
//! - a ball less a bore off its axis, its contour seen along z and along an oblique direction
//!   (the second is the pin's `outline_cuts_of_a_hole_seen_off_axis_are_exact_inside_its_rims`:
//!   the bore's rims cross the contour inside the rim edges, so the cut is read on the face
//!   across them);
//! - a frustum less a box, whose cut edge is a hyperbola (the pin's
//!   `outline_cuts_of_a_cut_cone_keep_only_its_own_silhouette`, its first body, with the
//!   mirrored cut as its other one);
//! - a hemisphere and a cylinder revolved as one solid, meeting smoothly (the pin's
//!   `outline_cuts_keep_a_rim_where_the_faces_meet_smoothly`);
//! - a rim edge of more than two faces: `Unsupported(NonManifold)`.
//!
//! Every expected cut is a closed form written in the comment above it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_bodyq::{BodyqError, BodyqUnsupported, outline_cuts};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    unite_or(a, b, BooleanOp::Subtract)
}

fn unite_or(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

/// The faces of `body` on a surface `is` picks.
fn faces_on(body: &Brep, is: fn(&Surface) -> bool) -> Vec<FaceId> {
    body.faces()
        .filter(|f| is(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn cuts(
    body: &Brep,
    faces: &[FaceId],
    outline: &Curve,
    interval: [f64; 2],
    on: [f64; 3],
    normal: [f64; 3],
) -> Result<Vec<f64>, BodyqError> {
    outline_cuts(
        body,
        faces,
        outline,
        &Extent1d::new(interval[0], interval[1]).unwrap(),
        Point3::new(on[0], on[1], on[2]),
        Vec3::new(normal[0], normal[1], normal[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn close(cuts: &[f64], want: &[f64]) -> bool {
    cuts.len() == want.len() && cuts.iter().zip(want).all(|(a, b)| (a - b).abs() <= 1e-9)
}

/// The ball of radius 5 about the origin less the bore of radius 1 about the line `x = 3,
/// y = 0` (the cylinder is 20 long, so it runs through).
fn bored_ball() -> Brep {
    let doc = Document::default();
    let ball = sphere(&at([0.0; 3]), mm(5.0), &doc).unwrap().body;
    let bore = cylinder(&at([3.0, 0.0, -10.0]), mm(1.0), mm(20.0), &doc)
        .unwrap()
        .body;
    subtract(&ball, &bore)
}

fn circle(f: &Frame, r: f64) -> Curve {
    Curve::Circle(Circle::new(*f, mm(r), Sense::Forward).unwrap())
}

/// After the pin's `outline_cuts_of_a_sphere_with_a_hole_are_the_contour_s_closed_form_angles`:
/// seen along y, the ball's contour is the circle of radius 5 in y = 0, which the bore's rims
/// cross where x = 2 (z = +-sqrt 21) and x = 4 (z = +-3). The contour's angle `t` runs from +x
/// towards +z, so the cuts are atan2(3, 4), atan2(sqrt 21, 2) and their mirrors in the turn.
#[test]
fn a_ball_bored_off_axis_is_cut_by_its_contour_at_the_closed_form_angles() {
    let body = bored_ball();
    let contour = circle(&frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), 5.0);
    let got = cuts(
        &body,
        &faces_on(&body, |s| matches!(s, Surface::Sphere(_))),
        &contour,
        [0.0, TAU],
        [0.0; 3],
        [0.0, 1.0, 0.0],
    )
    .unwrap();
    let (near, far) = (fmath::atan2(3.0, 4.0), fmath::atan2(21.0f64.sqrt(), 2.0));
    assert!(
        close(&got, &[near, far, TAU - far, TAU - near]),
        "{got:?} against {:?}",
        [near, far, TAU - far, TAU - near]
    );
}

/// The pin's `outline_cuts_of_a_hole_seen_off_axis_are_exact_inside_its_rims`: the same body
/// seen along (7, -24, 0) / 25. The contour is the circle of radius 5 in the plane of z and
/// d = (24, 7, 0) / 25, at angle t from d towards +z. A point s along d is on the bore where
/// s^2 - 6 s (24 / 25) + 8 = 0, so at s = (72 -+ sqrt 184) / 25, and the bore's rims cut the
/// contour at acos(s / 5) and at their mirrors. They cross the contour's plane away from the
/// seams, inside the rim edges, whose curves the boolean traced: the cut is read on the face
/// across.
#[test]
fn a_bore_seen_off_axis_is_cut_exactly_inside_its_rims() {
    let body = bored_ball();
    // x axis d, y axis z, so the circle's normal is d x z = (7, -24, 0) / 25 up to sign
    let contour = circle(&frame([0.0; 3], [0.28, -0.96, 0.0], [0.96, 0.28, 0.0]), 5.0);
    let got = cuts(
        &body,
        &faces_on(&body, |s| matches!(s, Surface::Sphere(_))),
        &contour,
        [0.0, TAU],
        [0.0; 3],
        [0.28, -0.96, 0.0],
    )
    .unwrap();
    let root = 184.0f64.sqrt();
    let (near, far) = (
        fmath::acos((72.0 + root) / 125.0),
        fmath::acos((72.0 - root) / 125.0),
    );
    assert!(
        close(&got, &[near, far, TAU - far, TAU - near]),
        "{got:?} against {:?}",
        [near, far, TAU - far, TAU - near]
    );
}

/// The pin's `outline_cuts_of_a_cut_cone_keep_only_its_own_silhouette` (first body): a frustum
/// of base radius 4 and top radius 1, 6 high, has its apex at z = 8 and its right silhouette
/// seen along y runs from the apex to (4, 0, 0), x = 4 - z / 2. Less the part past x = 2, its
/// cut edge (a hyperbola) crosses that silhouette at (2, 0, 4), half way; the top circle meets
/// it at (1, 0, 6), a quarter of the way. Less the part where x < -2 instead, the hyperbola
/// crosses the mirror silhouette at (-2, 0, 4), which is no cut of this one; the base circle's
/// (4, 0, 0) is its end.
#[test]
fn a_cone_cut_by_a_box_is_cut_by_its_silhouette_at_the_hyperbola() {
    let doc = Document::default();
    let silhouette =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 8.0), Vec3::new(4.0, 0.0, -8.0)).unwrap());
    let cut = |from_x: f64| {
        let frustum = cone(&at([0.0; 3]), [mm(4.0), mm(1.0)], mm(6.0), &doc)
            .unwrap()
            .body;
        let past = block(
            &at([from_x, -10.0, -1.0]),
            [mm(10.0), mm(20.0), mm(10.0)],
            &doc,
        )
        .unwrap()
        .body;
        let body = subtract(&frustum, &past);
        cuts(
            &body,
            &faces_on(&body, |s| matches!(s, Surface::Cone(_))),
            &silhouette,
            [0.0, 1.0],
            [0.0; 3],
            [0.0, 1.0, 0.0],
        )
        .unwrap()
    };
    let got = cut(2.0);
    assert!(close(&got, &[0.25, 0.5]), "{got:?}");
    let other = cut(-12.0);
    assert!(close(&other, &[0.25, 1.0]), "{other:?}");
}

/// The pin's `outline_cuts_keep_a_rim_where_the_faces_meet_smoothly`: a hemisphere of radius 5
/// below z = 0 and a cylinder of radius 5 from z = 0 to 5, one revolved solid; they meet
/// smoothly on the circle of radius 5 in z = 0. Seen along y, the hemisphere's contour is the
/// circle of radius 5 in y = 0 at angle t from -z towards +x; the rim crosses it at (5, 0, 0)
/// and (-5, 0, 0), t = pi / 2 and -pi / 2.
#[test]
fn a_rim_where_a_hemisphere_meets_a_cylinder_smoothly_is_cut_at_the_contour() {
    let doc = Document::default();
    // Profile in the frame's x, y plane, turned about its y axis, which is the world z axis.
    let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segments = vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(5.0, 0.0), Sense::Forward),
        Segment::line(p(5.0, 0.0), p(5.0, 5.0)),
        Segment::line(p(5.0, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
    ];
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let made = revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc)).unwrap();
    let body = made.body;
    let spheres = faces_on(&body, |s| matches!(s, Surface::Sphere(_)));
    assert_eq!(spheres.len(), 1, "{spheres:?}");
    let contour = circle(&frame([0.0; 3], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]), 5.0);
    let got = cuts(
        &body,
        &spheres,
        &contour,
        [-PI, PI],
        [0.0; 3],
        [0.0, 1.0, 0.0],
    )
    .unwrap();
    assert!(close(&got, &[-FRAC_PI_2, FRAC_PI_2]), "{got:?}");
}

/// A rim edge with more than one face across it is refused, not guessed: a block of width 5
/// and a cylinder of radius 7.5 along x resting on its top face (the pin's tangent-line case,
/// as `scx-boolean`'s `ops_cases` build it), united, the block's face exactly the resolution
/// off the cylinder. The line of contact is one edge of four fins: the cylinder's wall slit on
/// both sides of it, and the block face split into two by it. With the wall alone as the face
/// set, the two block faces are across the line. Within the resolution the union closes the
/// crevice into one solid instead (PF2957), so the face stands the resolution off, where the
/// four-fin edge remains (clause (e)); before PF2957 the face lay on the cylinder.
#[test]
fn a_rim_edge_with_two_faces_across_it_is_not_manifold() {
    let doc = Document::default();
    let cylinder_on_edge = cylinder(
        &frame([0.0, 15.0, 2.5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(7.5),
        mm(25.0),
        &doc,
    )
    .unwrap()
    .body;
    let slab = block(&at([0.0, -1e-5, 0.0]), [mm(5.0), mm(7.5), mm(5.0)], &doc)
        .unwrap()
        .body;
    let both = unite_or(&cylinder_on_edge, &slab, BooleanOp::Union);
    let four = both.edges().filter(|e| e.fins().len() == 4).count();
    assert_eq!(four, 1, "one line of contact");
    let wall = faces_on(&both, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(wall.len(), 1, "{wall:?}");
    // A line along y through the contact line's middle (2.5, 7.5, 2.5), in the plane x = 2.5.
    let outline =
        Curve::Line(Line::new(Point3::new(2.5, 0.0, 2.5), Vec3::new(0.0, 15.0, 0.0)).unwrap());
    let got = cuts(
        &both,
        &wall,
        &outline,
        [0.0, 1.0],
        [2.5, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    assert!(
        matches!(
            got,
            Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at: Entity::Edge(_)
            }))
        ),
        "{got:?}"
    );
}
