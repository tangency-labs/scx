// Written for solidcorex. Apache-2.0.
//! What of an edge counts as behind a replaced plane before it moves ([`stays_behind`]).

use super::*;
use core::f64::consts::PI;
use scx_curve::{Circle, Ellipse, Parabola};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

const ZONE: f64 = 1e-6;

/// [`super::stays_behind`] under no limit.
fn stays_behind(plane: &Plane, out: f64, curve: &Curve, over: Extent1d, zone: f64) -> bool {
    let mut budget = Budget::unlimited();
    super::stays_behind(plane, out, curve, over, zone, &mut budget, &Stop::new()).unwrap()
}

/// The circular rim `(sin t, 0, -cos t)` over the plane z = 0 (t2 1222iV): its middle is behind
/// the plane, its ends in front. No piece of it that reaches in front is taken as staying
/// behind, wherever the rim is split, nor is the whole. A piece wholly behind is.
#[test]
fn a_rim_on_both_sides_of_the_old_plane_does_not_stay_behind() {
    // x along -z, y along x: at t the point is -cos t in z, sin t in x.
    let on = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let rim = Curve::Circle(Circle::new(on, Length::from_mm(1.0), Sense::Forward).unwrap());
    assert!((rim.point(0.0).z + 1.0).abs() < 1e-15);
    let plane = Plane::new(Frame::WORLD);
    let stays =
        |a: f64, b: f64| stays_behind(&plane, 1.0, &rim, Extent1d::new(a, b).unwrap(), ZONE);
    assert!(!stays(-PI, PI));
    for split in [-2.0, -1.0, 0.0, 0.3, 1.0, 2.0] {
        assert!(!stays(-PI, split) && !stays(split, PI), "{split}");
    }
    // Behind all along, and ending on the plane.
    assert!(stays(-1.5, 1.5) && stays(-0.5 * PI, 0.5 * PI));
    // The other side out: only the ends are behind.
    assert!(!stays_behind(
        &plane,
        -1.0,
        &rim,
        Extent1d::new(-PI, PI).unwrap(),
        ZONE
    ));
}

/// A floor stays behind; an edge on the plane, one in front and one that leans through do not.
#[test]
fn only_an_edge_behind_the_old_plane_stays_behind() {
    let at = |z: f64, lean: f64| {
        let on = Frame::new(
            Point3::new(3.0, 0.0, z),
            Vec3::new(-lean, 0.0, 1.0),
            Vec3::new(1.0, 0.0, lean),
        )
        .unwrap();
        Curve::Ellipse(
            Ellipse::new(
                on,
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let plane = Plane::new(Frame::WORLD);
    let turn = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let stays = |c: &Curve| stays_behind(&plane, 1.0, c, turn, ZONE);
    assert!(stays(&at(-10.0, 0.0)) && stays(&at(-1.0, 0.4)));
    assert!(!stays(&at(0.0, 0.0)) && !stays(&at(1.0, 0.0)) && !stays(&at(-0.5, 0.4)));
}

/// The notch wall's seam at 195 degrees, clear of the wall's own loops: it is turned where the
/// raised top's rim is read, and left where the top leans and its section is no circle.
#[test]
fn a_rim_not_read_leaves_the_seam_where_it_was() {
    for (lean, turns) in [(0.0, true), (0.01, false)] {
        let (body, with) = crate::replace::retry_tests::cone_and_raised_top(lean);
        let asked: BTreeSet<FaceId> = with.iter().map(|(f, _)| *f).collect();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let cleared = clear(&body, &with, &asked, &plain.cx(&doc)).unwrap();
        let turned = cleared.map_or(0, |c| c.turned.len());
        assert_eq!(turned > 0, turns, "lean {lean}: {turned}");
    }
}

/// The segment from `a` to `b`, over [0, 1].
fn segment(a: [f64; 3], b: [f64; 3]) -> (Curve, Extent1d) {
    let [a, b] = [a, b].map(|[x, y, z]| Point3::new(x, y, z));
    let line = Curve::Line(scx_curve::Line::new(a, b - a).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    assert!(line.point(over.max()).distance(b) < 1e-12);
    (line, over)
}

/// [`super::was_behind`] in the zone [`ZONE`], under `budget` and `stop`.
fn read(
    old: &Surface,
    out: f64,
    (curve, over): &(Curve, Extent1d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    super::was_behind(old, out, curve, *over, ZONE, budget, stop)
}

/// [`read`] under no limit.
fn was_behind(old: &Surface, out: f64, edge: &(Curve, Extent1d)) -> bool {
    read(old, out, edge, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The cone of radius `25 - 0.3 z` about z, its apex at z = 83.33, and the sign that makes its
/// normal point away from the axis; its axis the frame's z or the other way.
fn cones() -> [(Surface, f64); 2] {
    let half = scx_num::fmath::atan(0.3);
    [(Sense::Forward, -half, 1.0), (Sense::Reversed, half, -1.0)].map(|(sense, half, away)| {
        let r = Length::from_mm(25.0);
        let cone = Cone::new(Frame::WORLD, r, half, sense).unwrap();
        assert!((cone.point(Point2::new(0.0, 0.0)).x - 25.0).abs() < 1e-12);
        (Surface::Cone(cone), away)
    })
}

/// A chord's end on the old cone at z = 0, at angle `a`, `past` further out from the axis.
fn on_rim(a: f64, past: f64) -> [f64; 3] {
    let (sin, cos) = scx_num::fmath::sin_cos(a);
    [(25.0 + past) * cos, (25.0 + past) * sin, 0.0]
}

/// Chords of the old cone from rim to rim, off its axis: behind it when they end on it or
/// inside it, or pass it by less than the zone; not when an end stands out by more, though by
/// less than the document's zone. Read the
/// other way out, for a conical hole, only an edge clear of the nappe is behind, past the apex
/// too.
#[test]
fn an_edge_is_behind_an_old_cone_only_when_all_of_it_is() {
    for (cone, away) in cones() {
        let chord = |past: f64| segment(on_rim(0.3, past), on_rim(2.0, 0.0));
        for (past, behind) in [
            (-5.0, true),
            (0.0, true),
            (4e-7, true),
            (5e-6, false),
            (0.1, false),
        ] {
            assert_eq!(was_behind(&cone, away, &chord(past)), behind, "{past}");
            assert!(!was_behind(&cone, -away, &chord(past)), "{past}, hole");
        }
        for (a, b, hole) in [
            ([28.0, -20.0, 1.0], [28.0, 20.0, 3.0], true),
            // Past the apex, through the axis' far side and off it.
            ([-9.0, 1.0, 90.0], [9.0, 2.0, 95.0], true),
            // Its middle past the apex, one end inside the cone.
            ([1.0, 2.0, 60.0], [1.0, 2.0, 130.0], false),
        ] {
            let edge = segment(a, b);
            assert_eq!(was_behind(&cone, -away, &edge), hole, "{a:?}");
            assert!(!was_behind(&cone, away, &edge), "{a:?}");
        }
    }
}

/// An edge that leaves the old cone at its start, passes 1 mm out in front of it and comes back
/// to within the zone of that start before it goes in: the middle is behind, and the edge is
/// not.
#[test]
fn an_edge_that_returns_to_its_start_is_not_behind() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let start = Point3::new(25.0 - 3e-7, 0.0, 0.0);
    let knots = vec![0.0, 0.0, 0.1, 0.2, 0.3, 1.0, 1.0];
    let points = vec![
        [start.x, 0.0, 0.0],
        [26.0, 0.5, 0.0],
        [26.0, -0.5, 0.0],
        [start.x, 0.0, 0.0],
        [5.0, 3.0, 0.0],
    ];
    let path = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let edge = (
        Curve::Nurbs(std::sync::Arc::new(path)),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    for (cone, away) in cones() {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let mid = behind(&cone, away, edge.0.point(0.5), ZONE, budget, stop).unwrap();
        assert_eq!(mid, Some(true));
        assert!(!was_behind(&cone, away, &edge));
    }
}

/// The unit square net in z = 0 and a segment that passes z = 0 at x = 1.2, off the net (t2
/// 1222pL): its middle is behind, but its far end is in front. A
/// net does not part space, so the edge stays in the lens.
#[test]
fn an_edge_round_the_rim_of_an_old_net_is_not_behind() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    let net = NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap();
    let net = Surface::from(net);
    let edge = segment([0.0, 0.5, -3.0], [1.6, 0.5, 1.0]);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let mut side = |t: f64| {
        let p = edge.0.point(t);
        behind(&net, 1.0, p, ZONE, budget, stop).unwrap()
    };
    assert_eq!(
        [side(0.0), side(0.5), side(1.0)],
        [Some(true), Some(true), Some(false)]
    );
    assert!(!was_behind(&net, 1.0, &edge));
}

/// A parabola in the plane of a generator of the cone of radius 0.01 at 45 degrees, bent away
/// from it (t2 1222sF): `rise (1 - s^2)` out from the wall at `s = -1` to `7`, where it moves
/// `s / sqrt(2)` along the wall. It touches or crosses the wall at `s = -1` and `1` alone, and
/// its middle, at `s = 3`, is `8 rise` in.
fn grazing(rise: f64) -> (Curve, Extent1d) {
    let r2 = std::f64::consts::SQRT_2;
    let frame = Frame::from_axes(
        Point3::new(0.51 + rise / r2, 0.0, 0.5 - rise / r2),
        Vec3::new(-1.0, 0.0, 1.0) / r2,
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let focal = Length::from_mm(1.0 / (8.0 * rise.abs()));
    let curve = Curve::Parabola(Parabola::new(frame, focal, Sense::Forward).unwrap());
    let a = 2.0 * r2 * rise.abs();
    (curve, Extent1d::new(-a, 7.0 * a).unwrap())
}

/// An edge that goes in front of an old cone by just over the zone, between two places where it
/// meets the cone and far from either end, is not behind; by just under the zone it is. Its
/// height out is quadratic, by hand, so the bound has to be sharp to a twentieth of the zone.
/// Read the other way out, the same edge's middle is in front.
#[test]
fn an_edge_that_rises_over_an_old_cone_between_its_meetings_is_not_behind() {
    let half = std::f64::consts::FRAC_PI_4;
    for (sense, half, away) in [(Sense::Forward, half, 1.0), (Sense::Reversed, -half, -1.0)] {
        let cone = Cone::new(Frame::WORLD, Length::from_mm(0.01), half, sense).unwrap();
        let cone = Surface::Cone(cone);
        for (rise, stays) in [(1.05 * ZONE, false), (0.95 * ZONE, true)] {
            let edge = grazing(rise);
            let top = edge.0.point(0.0);
            let out = (top.x - top.z - 0.01) / std::f64::consts::SQRT_2;
            assert!((out - rise).abs() < 1e-3 * ZONE, "{out}");
            assert_eq!(was_behind(&cone, away, &edge), stays, "{rise}");
            assert!(!was_behind(&cone, -away, &edge), "{rise}, the other way");
        }
    }
}

/// The same rise the other way: over the wall of a conical hole, whose outside is its axis'
/// side.
#[test]
fn an_edge_that_rises_into_an_old_conical_hole_is_not_behind() {
    let r2 = std::f64::consts::SQRT_2;
    let cone = Cone::new(
        Frame::WORLD,
        Length::from_mm(0.01),
        std::f64::consts::FRAC_PI_4,
        Sense::Forward,
    );
    let cone = Surface::Cone(cone.unwrap());
    for (rise, stays) in [(1.05 * ZONE, false), (0.95 * ZONE, true)] {
        // `grazing`'s, turned over in the plane of the generator.
        let frame = Frame::from_axes(
            Point3::new(0.51 - rise / r2, 0.0, 0.5 + rise / r2),
            Vec3::new(1.0, 0.0, -1.0) / r2,
            Vec3::new(0.0, -1.0, 0.0),
        )
        .unwrap();
        let focal = Length::from_mm(1.0 / (8.0 * rise));
        let curve = Curve::Parabola(Parabola::new(frame, focal, Sense::Forward).unwrap());
        let a = 2.0 * r2 * rise;
        let edge = (curve, Extent1d::new(-a, 7.0 * a).unwrap());
        assert!((edge.0.point(a).x - 1.01).abs() < 1e-5);
        assert_eq!(was_behind(&cone, -1.0, &edge), stays, "{rise}");
        assert!(!was_behind(&cone, 1.0, &edge), "{rise}, the other way");
    }
}

/// An edge that lies on the old cone, a generator of it, is not behind it.
#[test]
fn an_edge_along_an_old_cone_is_not_behind_it() {
    for (cone, away) in cones() {
        // A generator, from z = 0 to 40.
        let edge = segment([25.0, 0.0, 0.0], [13.0, 0.0, 40.0]);
        assert!(!was_behind(&cone, away, &edge));
        assert!(!was_behind(&cone, -away, &edge));
    }
}

/// A stop and a spent budget are the reading's answer, not "in front".
#[test]
fn a_stop_or_a_spent_budget_ends_the_reading_of_an_old_cone() {
    let edge = segment(on_rim(0.3, 0.0), on_rim(2.0, 0.0));
    for (cone, away) in cones() {
        let spent = read(&cone, away, &edge, &mut Budget::new(0), &Stop::new());
        assert!(spent.as_ref().is_err_and(LocalError::spent), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = read(&cone, away, &edge, &mut Budget::unlimited(), &stop);
        assert!(stopped.is_err(), "{stopped:?}");
    }
}

/// The rays agree to a zone at radius 1, but not at radius 10.
#[test]
fn both_rim_radii_limit_a_common_seam_in_either_order() {
    let small = (Vec3::X, 1.);
    let tilted = |angle: f64| {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        (Vec3::new(c, s, 0.), 10.)
    };
    let far = tilted(0.5 * ZONE);
    let near = tilted(0.05 * ZONE);
    assert_eq!(common_ray(small, far, ZONE), None);
    assert_eq!(common_ray(far, small, ZONE), None);
    assert_eq!(common_ray(small, near, ZONE), Some(near));
    assert_eq!(common_ray(near, small, ZONE), Some(near));
}
