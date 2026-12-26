// Written for solidcorex. Apache-2.0.
//! A bar's end put on another curved wall (row PF8710, review 1281W).
//! The bar runs along x, half a disc across, and one of its edges is the x axis, between its flat
//! and its round side. Its end is a cylinder of radius 5 about (3, -4) in xy, which starts the
//! axis at 0; about (4, 4) the same cylinder cuts the axis at 1 and 7. The bar keeps what is
//! inside, so its edge starts at 1, on the run it had. The nearest point of the new wall to the
//! old corner is on the other side of the old wall's normal, so nothing of the old end's side
//! says that the edge must run on.
//!
//! And a bar's flat end put on a plane (review 1284I), where the side is the same from every point
//! the plane is recorded from: turned by 2^-46 its record 2^32 mm away stands above the old end, and
//! the plane at the bar below it.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_local::replace_faces;
use scx_make::{Span, cylinder, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, powi, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

/// The bar from its end on the wall about (3, -4) to x = 4, and that end.
fn bar() -> (Brep, FaceId) {
    let (from, to) = (Point2::new(0.0, 0.0), Point2::new(0.2, 0.0));
    let sides = vec![
        Segment::arc(Point2::new(0.1, 0.0), from, to, Sense::Forward),
        Segment::line(to, from),
    ];
    let region = Region::new(sides, Vec::new(), Document::default().resolution()).unwrap();
    let across = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(4.0));
    let stock = run(|cx| extrude(&region, &across, span, cx)).unwrap().body;
    let foot = Frame::new(Point3::new(3.0, -4.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let wall = run(|cx| cylinder(&foot, Length::from_mm(5.0), Length::from_mm(2.0), cx)).unwrap();
    let made = run(|cx| boolean(&stock, &wall.body, BooleanOp::Intersect, cx));
    let made = made.unwrap().body;
    let end = made
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 1.0))
        .unwrap()
        .id();
    (made, end)
}

/// `b` with the face `f` recorded the other way round.
fn turned_over(b: &Brep, f: FaceId) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.edit_face(f, |r| {
        r.surface = r.surface.reversed(ParamAxis::V).0;
        r.sides.swap(0, 1);
        for l in &mut r.loops {
            l.uses.reverse();
            for u in &mut l.uses {
                u.sense = match u.sense {
                    Sense::Forward => Sense::Reversed,
                    Sense::Reversed => Sense::Forward,
                };
            }
        }
    })
    .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    d.finish_checking_all(&doc).unwrap().0
}

/// The bar's volume from a wall that leaves `along(y)` of it at `y`, by the midpoints round the
/// half disc.
fn bar_volume(along: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let a = (f64::from(i) + 0.5) * step;
            let half = 0.1 * sin(a);
            along(0.1 - 0.1 * cos(a)) * half * half * step
        })
        .sum()
}

#[test]
fn an_end_put_on_another_curved_wall_is_cut_on_its_run() {
    let (made, end) = bar();
    let was = bar_volume(|y| 1.0 + (25.0 - (y + 4.0) * (y + 4.0)).sqrt());
    assert!(
        (volume(&made) - was).abs() < 1e-8,
        "{} {was}",
        volume(&made)
    );
    let want = bar_volume(|y| (25.0 - (y - 4.0) * (y - 4.0)).sqrt());
    for body in [turned_over(&made, end), made] {
        let to = body.face(end).unwrap().surface();
        let by = Affine::translation(Vec3::new(1.0, 8.0, 0.0));
        let to = to.transformed(&by).unwrap().0;
        let done = run(|cx| replace_faces(&body, &[(end, to)], cx))
            .unwrap()
            .body;
        let got = volume(&done);
        assert!((got - want).abs() < 1e-8, "{got} for {want}");
        let on = Point3::new(1.0, 0.0, 0.0);
        assert!(done.vertices().any(|v| v.point().distance(on) < 1e-9));
        let found = run(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
    }
}

/// The half-disc bar from z = -4 to its flat end at z = 0, and that end.
fn standing_bar() -> (Brep, FaceId) {
    let (from, to) = (Point2::new(0.0, 0.0), Point2::new(0.2, 0.0));
    let sides = vec![
        Segment::arc(Point2::new(0.1, 0.0), from, to, Sense::Forward),
        Segment::line(to, from),
    ];
    let region = Region::new(sides, Vec::new(), Document::default().resolution()).unwrap();
    let across = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(-4.0), Length::from_mm(0.0));
    let made = run(|cx| extrude(&region, &across, span, cx)).unwrap().body;
    let end = made
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().z.abs() > 0.5 && p.frame().origin().z.abs() < 1.0,
            _ => false,
        })
        .unwrap()
        .id();
    (made, end)
}

#[test]
fn a_plane_puts_an_end_in_one_place_from_any_origin_it_is_recorded_from() {
    let (body, end) = standing_bar();
    let far = powi(2.0, 32);
    let (turn, up) = (powi(2.0, -46), powi(2.0, -15));
    // The turned plane is at z = -2^-15 over the bar, the parallel ones at 1 and at -1.
    let cases = [
        (Vec3::new(turn, 0.0, 1.0), Point3::new(-far, 0.0, up), -up),
        (Vec3::new(turn, 0.0, 1.0), Point3::new(0.0, 0.0, -up), -up),
        (Vec3::Z, Point3::new(-far, 0.0, 1.0), 1.0),
        (Vec3::Z, Point3::new(0.0, 0.0, 1.0), 1.0),
        (Vec3::Z, Point3::new(-far, 0.0, -1.0), -1.0),
        (Vec3::Z, Point3::new(0.0, 0.0, -1.0), -1.0),
    ];
    for (n, at, z) in cases {
        for n in [n, -n] {
            let to = Surface::Plane(Plane::new(Frame::new(at, n, Vec3::Y).unwrap()));
            let done = run(|cx| replace_faces(&body, &[(end, to)], cx));
            let done = done.unwrap_or_else(|e| panic!("{n:?} {at:?}: {e:?}")).body;
            let (got, want) = (volume(&done), 0.005 * PI * (4.0 + z));
            assert!((got - want).abs() < 1e-7, "{n:?} {at:?}: {got} for {want}");
            let on = Point3::new(0.0, 0.0, z);
            assert!(done.vertices().any(|v| v.point().distance(on) < 1e-5));
            let found = run(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
            assert!(found.list.is_empty(), "{found:?}");
            // 2^32 mm away the check's own rounding of a pcurve is past its 1e-5.
            assert!(at.x != 0.0 || found.undecided.is_empty(), "{found:?}");
        }
    }
}
