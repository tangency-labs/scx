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
        let cleared = clear(&body, &with, &asked, &mut plain.cx(&doc)).unwrap();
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
    if matches!(old, Surface::Nurbs(_)) {
        let kept = net::not_behind(old, out, curve, vec![*over], ZONE, budget, stop)?;
        return Ok(kept.is_empty());
    }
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

/// A round surface, the sign of its way out and its wall's point so far out.
type Round = (Surface, f64, fn(f64) -> Point3);

/// A cylinder, a ball and a ring of tube radius 3, each in both senses, with the sign that
/// makes its normal point out of the round, and the point of its wall `past` further out, at
/// the ring's eye and at its outside.
fn rounds() -> Vec<Round> {
    let mm = Length::from_mm;
    let mut all: Vec<Round> = Vec::new();
    for (sense, away) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
        let tube = scx_surface::Cylinder::new(Frame::WORLD, mm(3.0), sense).unwrap();
        let ball = scx_surface::Sphere::new(Frame::WORLD, mm(3.0), sense).unwrap();
        let ring = scx_surface::Torus::new(Frame::WORLD, mm(10.0), mm(3.0), sense).unwrap();
        all.push((tube.into(), away, |past| Point3::new(3.0 + past, 0.0, 0.0)));
        all.push((ball.into(), away, |past| Point3::new(3.0 + past, 0.0, 0.0)));
        all.push((ring.into(), away, |past| Point3::new(13.0 + past, 0.0, 0.0)));
        all.push((ring.into(), away, |past| Point3::new(7.0 - past, 0.0, 0.0)));
    }
    all
}

/// The drum's rims, circles of radius 50 at 60 to either side, are behind the old wall of a
/// hole, a dimple or a groove (material outside the round) whatever its sense, and in front of
/// that of a boss, a knob or a bead. A small circle round the tube's middle is behind the
/// second and in front of the first, and one through the wall is behind neither.
#[test]
fn a_drum_s_rims_are_behind_the_old_wall_of_a_hole() {
    let circle = |c: Point3, r: f64, z: Vec3| {
        let on = Frame::from_axes(c, Vec3::X, z).unwrap();
        let c = Circle::new(on, Length::from_mm(r), Sense::Forward).unwrap();
        (Curve::Circle(c), Extent1d::new(-PI, PI).unwrap())
    };
    for (s, away, wall) in rounds() {
        for h in [-60.0, 60.0] {
            // About an axis square to the round's, so that a cylinder's rims pass its ends by.
            let rim = circle(Point3::new(0.0, h, 0.0), 50.0, Vec3::Y);
            assert!(was_behind(&s, -away, &rim) && !was_behind(&s, away, &rim));
        }
        let small = circle(wall(-3.0), 1.0, Vec3::Z);
        assert!(was_behind(&s, away, &small) && !was_behind(&s, -away, &small));
        let through = circle(wall(0.0), 1.0, Vec3::Z);
        assert!(!was_behind(&s, away, &through) && !was_behind(&s, -away, &through));
    }
}

/// A straight edge outside a round, square to the way out, dips into its wall by `dip` near one
/// end; its middle is well outside. In front of a hole's wall by just over the zone it is not
/// behind it, by just under the zone it is. The depth is by hand: the line's nearest point to
/// the round's middle, at the outside and in the ring's eye alike.
#[test]
fn an_edge_that_dips_into_an_old_round_hole_is_not_behind() {
    for (s, away, wall) in rounds() {
        for (dip, stays) in [(1.05 * ZONE, false), (0.95 * ZONE, true)] {
            let at = wall(-dip);
            // Square to the cylinder's axis; along the ring's, where its eye is no nearer.
            let way = if matches!(s, Surface::Torus(_)) {
                Vec3::Z
            } else {
                Vec3::Y
            };
            let [a, b] = [-0.5, 4.0].map(|t| at + way * t);
            let edge = segment([a.x, a.y, a.z], [b.x, b.y, b.z]);
            assert_eq!(was_behind(&s, -away, &edge), stays, "{s:?} {dip}");
            assert!(!was_behind(&s, away, &edge), "{s:?} {dip}, a boss");
        }
    }
}

/// The tube of radius 3 and length 10 along z, the ball of radius 3, the ring of radii 10 and 3, and the drum of radius 50
/// and length 120, as nets, each in both senses with the sign that makes its normal point out
/// of the round.
fn nets() -> Vec<([Surface; 4], f64)> {
    let mm = Length::from_mm;
    let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)]
        .into_iter()
        .map(|(sense, away)| {
            let tube = |r: f64, half: f64| {
                let s = scx_surface::Cylinder::new(Frame::WORLD, mm(r), sense).unwrap();
                let turn = ext(0.0, 2.0 * PI * r);
                let s = Surface::from(s);
                let over = Extent2d::from_intervals(turn, ext(-half, half));
                Surface::from(s.to_nurbs(&over).unwrap())
            };
            let whole = |s: Surface| {
                let any = scx_num::domain::Clamp::Sample;
                Surface::from(s.to_nurbs(&s.domain().working(any, any)).unwrap())
            };
            let ball = scx_surface::Sphere::new(Frame::WORLD, mm(3.0), sense).unwrap();
            let ring = scx_surface::Torus::new(Frame::WORLD, mm(10.0), mm(3.0), sense).unwrap();
            let [ball, ring] = [ball.into(), ring.into()].map(whole);
            ([tube(3.0, 5.0), ball, ring, tube(50.0, 60.0)], away)
        })
        .collect()
}

/// The same of old nets: a drum's rims are behind the wall of a hole, a dimple and a groove and not
/// behind that of a boss, a knob or a bead, whose nets say nothing of what lies past their ends; a
/// hole's floor is behind the wall of the drum it is in. Not behind a hole's wall: an edge
/// out of the hole's open end, which never meets the net, and one that runs through it.
#[test]
fn a_drum_s_rims_are_behind_the_old_net_of_a_hole() {
    let circle = |c: Point3, r: f64, z: Vec3| {
        let on = Frame::from_axes(c, Vec3::new(z.y, z.z, z.x), z).unwrap();
        let c = Circle::new(on, Length::from_mm(r), Sense::Forward).unwrap();
        (Curve::Circle(c), Extent1d::new(-PI, PI).unwrap())
    };
    for ([tube, ball, ring, drum], away) in nets() {
        for round in [&tube, &ball, &ring] {
            for h in [-60.0, 60.0] {
                let rim = circle(Point3::new(0.0, h, 0.0), 50.0, Vec3::Y);
                assert!(was_behind(round, -away, &rim), "{h}");
                assert!(!was_behind(round, away, &rim), "{h}, a boss");
            }
        }
        let floor = circle(Point3::new(30.0, 0.0, 10.0), 3.0, Vec3::X);
        assert!(was_behind(&drum, away, &floor) && !was_behind(&drum, -away, &floor));
        for (a, b) in [
            ([0.0, 0.0, 0.0], [1.0, 0.0, 40.0]),
            ([0.0, -20.0, 0.0], [0.0, 30.0, 0.0]),
        ] {
            assert!(!was_behind(&tube, -away, &segment(a, b)), "{a:?}");
        }
        // One that starts on the wall and runs out of it is behind but for a sliver, if that.
        let edge = segment([0.0, 3.0, 0.0], [0.0, 30.0, 0.0]);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let kept = net::not_behind(&tube, -away, &edge.0, vec![edge.1], ZONE, budget, stop);
        let kept = kept.unwrap();
        assert!(kept.iter().all(|k| k.max() <= 1.0 / 128.0), "{kept:?}");
    }
}

/// A square net facing +x, `y` and `z` from -3 to 3 at the `x` given, one corner lifted by `lift`.
fn square(x: f64, lift: f64) -> Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [x, -3.0, -3.0],
        [x, -3.0, 3.0],
        [x, 3.0, -3.0],
        [x + lift, 3.0, 3.0],
    ];
    NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None)
        .unwrap()
        .into()
}

/// The drum's rim past the wall of a square boss: of the circle of radius 50 at height 60, the
/// half on the back of the net of side 6 at x = 3, facing +x, is behind it and all but a sliver
/// of the rest is not. The same for the net with one corner lifted by half the zone, which lies
/// on no plane so closely: the net is read as it is.
#[test]
fn a_rim_past_the_end_of_a_small_net_is_parted_where_it_passes() {
    let on = Frame::new(Point3::new(0.0, 0.0, 60.0), Vec3::Z, Vec3::X).unwrap();
    let rim = Circle::new(on, Length::from_mm(50.0), Sense::Forward).unwrap();
    let rim = Curve::Circle(rim);
    // Behind the net from where cos = 3 / 50 to its mirror image, by hand.
    let edge = scx_num::fmath::acos(0.06);
    for lift in [0.0, 0.5 * ZONE] {
        let over = Extent1d::new(0.0, 2.0 * PI).unwrap();
        let kept = net::not_behind(
            &square(3.0, lift),
            1.0,
            &rim,
            vec![over],
            ZONE,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let [first, last] = kept[..] else {
            panic!("{kept:?}")
        };
        let sliver = 2.0 * PI / 256.0;
        assert_eq!((first.min(), last.max()), (over.min(), over.max()));
        assert!(
            first.max() >= edge && first.max() < edge + sliver,
            "{kept:?}"
        );
        let back = 2.0 * PI - last.min();
        assert!(back >= edge && back < edge + sliver, "{kept:?}");
    }
}

/// A square net moved from x = -3 to 3 and the straight edge at y = 0, z = 60 past both their ends,
/// which meets neither: what lies between the two is newly cut wherever the edge's middle stands,
/// in front of the new net, behind it or between, and nothing else but a sliver; all of an edge
/// between them; none of one that is behind both, or in front of both. The same moved back, with
/// the sides changed over, and with a corner of each net lifted by half the zone.
#[test]
fn what_lies_between_two_small_nets_is_newly_cut_past_their_ends() {
    let res = Resolution::default();
    for lift in [0.0, 0.5 * res.zone().mm()] {
        let nets = [-3.0, 3.0].map(|x| square(x, lift));
        let overs = nets.each_ref().map(|n| {
            let ends = |d: scx_num::domain::ParamDomain| match d {
                scx_num::domain::ParamDomain::Bounded(e) => e,
                _ => panic!("{d:?}"),
            };
            Extent2d::from_intervals(ends(n.domain().u), ends(n.domain().v))
        });
        let wall = |k: usize, out: f64| Wall {
            surface: &nets[k],
            out,
            over: Some(&overs[k]),
        };
        for (was, now) in [(wall(0, 1.0), wall(1, 1.0)), (wall(1, -1.0), wall(0, -1.0))] {
            for (a, b) in [
                (-1.0, 9.0),
                (9.0, -1.0),
                (-9.0, 1.0),
                (1.0, -9.0),
                (-20.0, 6.0),
                (-6.0, 20.0),
                (-9.0, 9.0),
                (-2.0, 2.0),
                (-9.0, -4.0),
                (4.0, 9.0),
            ] {
                let (curve, over) = segment([a, 0.0, 60.0], [b, 0.0, 60.0]);
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let cut = newly_cut(&curve, over, &was, &now, res, budget, stop)
                    .unwrap()
                    .unwrap();
                // Where x is -3 and 3 along the edge, by hand.
                let at = |x: f64| ((x - a) / (b - a)).clamp(0.0, 1.0);
                let (lo, hi) = (at(-3.0).min(at(3.0)), at(-3.0).max(at(3.0)));
                if lo == hi {
                    assert!(cut.is_empty(), "{a} {b}: {cut:?}");
                    continue;
                }
                let [cut] = cut[..] else {
                    panic!("{a} {b}: {cut:?}")
                };
                let sliver = 1.0 / 128.0;
                assert!(
                    cut.min() <= lo && cut.min() > lo - sliver,
                    "{a} {b}: {cut:?}"
                );
                assert!(
                    cut.max() >= hi && cut.max() < hi + sliver,
                    "{a} {b}: {cut:?}"
                );
            }
        }
    }
}

/// The rims of a ring, circles of radius 47.94 at 9 to either side of its middle, are behind a knob
/// on it, a ball of radius 4 at 52 from the axis whose net's pole faces outward: all but the
/// stretch whose foot is at the far pole, across the ring. There the net has no normal and nothing
/// is told; how long that reading takes says nothing of the rest of the rim.
#[test]
fn a_rim_is_behind_a_knob_s_net_but_across_from_its_pole() {
    let any = scx_num::domain::Clamp::Sample;
    let mm = Length::from_mm;
    for turned in [-0.231, -0.1, 0.0, 0.1, 0.231] {
        let (s, c) = scx_num::fmath::sin_cos(turned);
        let n = Vec3::new(c, s, 0.0);
        let on = Frame::new(Point3::ORIGIN + n * 52.0, n, Vec3::Z).unwrap();
        let ball = Surface::from(scx_surface::Sphere::new(on, mm(4.0), Sense::Forward).unwrap());
        let whole = ball.domain().working(any, any);
        let ball = Surface::from(ball.to_nurbs(&whole).unwrap());
        for h in [-9.0, 9.0] {
            let on = Frame::from_axes(Point3::new(0.0, 0.0, h), Vec3::X, Vec3::Z).unwrap();
            let rim = Curve::Circle(Circle::new(on, mm(47.94), Sense::Forward).unwrap());
            let over = Extent1d::new(0.0, 2.0 * PI).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            // Forward, the ball's normal points out of it: behind it is within it.
            let kept = net::not_behind(&ball, -1.0, &rim, vec![over], ZONE, budget, stop).unwrap();
            for k in kept {
                assert!(
                    k.min() > 0.75 * PI && k.max() < 1.25 * PI,
                    "{turned} {h}: {k:?}"
                );
            }
        }
    }
}

/// Straight over the open end of a hole's net, within its bore: outside its hull, but in front of
/// the wall at every foot, at any height and in both senses, as of the whole cylinder. Beside the
/// bore, past the end, it is behind.
#[test]
fn an_edge_over_the_bore_of_an_old_net_is_not_behind_its_wall() {
    for ([tube, ..], away) in nets() {
        for z in [4.0, 10.0, 60.0] {
            let within = segment([1.0, 0.0, z], [2.0, 0.0, z]);
            let middle = within.0.point(0.5);
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let side = behind(&tube, -away, middle, ZONE, budget, stop).unwrap();
            assert_eq!(side, Some(false), "{z}");
            let kept = net::not_behind(&tube, -away, &within.0, vec![within.1], ZONE, budget, stop);
            assert_eq!(kept.unwrap(), [within.1], "{z}");
            let beside = segment([4.0, 0.0, z], [9.0, 0.0, z]);
            assert!(was_behind(&tube, -away, &beside), "{z}");
            assert!(!was_behind(&tube, away, &beside), "{z}");
        }
    }
}

/// An edge along the old one of two small nets, or a hair off it on either side, was not behind it:
/// all of it is newly cut, as it is with the plane the old net lies on, however long it is. One
/// two zones behind the old net was, and one that starts on it and runs away behind it. The same
/// moved back, with the sides changed over.
#[test]
fn an_edge_a_hair_off_an_old_net_is_not_behind_it() {
    let res = Resolution::default();
    let zone = res.zone().mm();
    for out in [1.0, -1.0] {
        // `out` is the way the wall moves: from x = -3 to 3, or back.
        let nets = [-3.0 * out, 3.0 * out].map(|x| square(x, 0.0));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let over = Extent2d::from_intervals(unit, unit);
        let [was, now] = nets.each_ref().map(|surface| Wall {
            surface,
            out,
            over: Some(&over),
        });
        let on = Point3::new(-3.0 * out, 0.0, 0.0);
        let plane = Plane::new(Frame::new(on, Vec3::X, Vec3::Y).unwrap());
        let kept = |edge: &(Curve, Extent1d)| {
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            newly_cut(&edge.0, edge.1, &was, &now, res, budget, stop)
                .unwrap()
                .unwrap()
        };
        let at = |f: f64| (-3.0 + f * zone) * out;
        for (half, z) in [(1.0, 60.0), (100.0, 60.0), (1.0, 0.0)] {
            for (f, behind) in [
                (-2.0, true),
                (-0.5, false),
                (0.0, false),
                (0.5, false),
                (2.0, false),
            ] {
                let edge = segment([at(f), -half, z], [at(f), half, z]);
                let as_plane = stays_behind(&plane, out, &edge.0, edge.1, zone);
                assert_eq!(as_plane, behind, "{out} {half} {z} {f}");
                let all = if behind { vec![] } else { vec![edge.1] };
                assert_eq!(kept(&edge), all, "{out} {half} {z} {f}");
            }
            let well = segment([-5.0 * out, -half, z], [-5.0 * out, half, z]);
            assert!(kept(&well).is_empty());
            let away = segment([-3.0 * out, 0.0, z], [-9.0 * out, half, z]);
            assert!(kept(&away).is_empty(), "{:?}", kept(&away));
        }
    }
}

/// The same round a hole: a rim that lies on the old net of its wall, or half a zone to either side,
/// is not behind it; one at 4 is, and in the other sense one at 2.
#[test]
fn a_rim_on_the_old_net_of_a_hole_is_not_behind_it() {
    for ([tube, ..], away) in nets() {
        let kept = |r: f64, out: f64| {
            let on = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
            let rim = Curve::Circle(Circle::new(on, Length::from_mm(r), Sense::Forward).unwrap());
            let over = Extent1d::new(0.0, 2.0 * PI).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let kept = net::not_behind(&tube, out, &rim, vec![over], ZONE, budget, stop).unwrap();
            (kept == [over], kept.is_empty())
        };
        for out in [-away, away] {
            for r in [3.0 - 0.5 * ZONE, 3.0, 3.0 + 0.5 * ZONE] {
                assert_eq!(kept(r, out), (true, false), "{r} {out}");
            }
        }
        assert_eq!(kept(4.0, -away), (false, true));
        assert_eq!(kept(2.0, -away), (true, false));
        assert_eq!(kept(2.0, away), (false, true));
        assert_eq!(kept(4.0, away), (true, false));
    }
}

/// A flat net facing +x at x = 3, `y` and `z` from -3 to 3, of `nu` by `nv` spans.
fn flat(nu: usize, nv: usize) -> Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let along =
        |n: usize| -> Vec<f64> { (0..=n).map(|k| 6.0 * k as f64 / n as f64 - 3.0).collect() };
    let knots = |at: &[f64]| {
        let mut k = vec![-3.0];
        k.extend(at);
        k.push(3.0);
        KnotVector::new(1, k).unwrap()
    };
    let (us, vs) = (along(nu), along(nv));
    let points = us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| [3.0, u, v]))
        .collect();
    let net = Net::new(nu + 1, nv + 1, points).unwrap();
    Surface::from(NurbsSurface::new(knots(&us), knots(&vs), net, None).unwrap())
}

/// A flat net of 200 by 200 spans, and one crowded along one side alone, read against an edge
/// that passes its end: on a short grant the answer is that the grant is spent; with the stop set,
/// the stop, and nothing is read; under no limit it ends, and keeps what is in front.
#[test]
fn a_crowded_net_is_read_on_the_budget_and_the_stop() {
    for (nu, nv) in [(200, 200), (4000, 1), (1, 4000)] {
        let net = flat(nu, nv);
        let (curve, over) = segment([-1.0, 0.0, 60.0], [9.0, 0.0, 60.0]);
        let ask = |budget: &mut Budget, stop: &Stop| {
            net::not_behind(&net, 1.0, &curve, vec![over], ZONE, budget, stop)
        };
        for grant in [0, 1, 40, 400] {
            let spent = ask(&mut Budget::new(grant), &Stop::new());
            assert!(spent.as_ref().is_err_and(LocalError::spent), "{spent:?}");
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let stopped = ask(&mut budget, &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
        assert_eq!(budget.used(), 0);
        // Behind it up to x = 3, at 0.4: that part may stay for want of reading, the other must.
        let kept = ask(&mut budget, &Stop::new()).unwrap();
        assert!(
            kept.last()
                .is_some_and(|k| k.min() <= 0.4 && k.max() == 1.0)
        );
    }
}

/// `pieces` of the edge along x from -1 to 9 past the end of `net`, asked with `most` of the net
/// to read: what stays, and the units it took.
fn within(net: &Surface, most: u64, pieces: &[Extent1d]) -> (Vec<Extent1d>, u64) {
    let (curve, _) = segment([-1.0, 0.0, 60.0], [9.0, 0.0, 60.0]);
    let ask = net::Ask {
        net,
        out: 1.0,
        zone: ZONE,
        deep: true,
        most,
    };
    let mut budget = Budget::unlimited();
    let kept = net::not_shown(&ask, &curve, pieces.to_vec(), &mut budget, &Stop::new());
    (kept.unwrap(), budget.used())
}

/// A net of 8 by 8 spans, of which only so much may be read. The known point is one piece and the
/// box of the whole net 64, which are read only where they fit; once nothing may be read, a piece
/// that waits costs nothing, not even the search for its foot, and stays.
#[test]
fn what_does_not_fit_in_the_cap_is_not_read() {
    let net = flat(8, 8);
    let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let pieces = [e(0.0, 0.1), e(0.2, 0.3), e(0.5, 1.0)];
    let [first, ..] = pieces;
    assert_eq!(within(&net, 0, &pieces), (pieces.to_vec(), 0));
    let (kept, point) = within(&net, 1, &[first]);
    assert!(kept == [first] && point > 0);
    for most in [1, 2, 64] {
        // One left for the point, or one short of the box.
        assert_eq!(within(&net, most, &pieces), (pieces.to_vec(), point));
    }
    let (_, read) = within(&net, 65, &[first]);
    assert_eq!(read, point + 64);
    let (kept, used) = within(&net, 65, &pieces);
    assert_eq!(used, read);
    assert!(kept.ends_with(&pieces[1..]), "{kept:?}");
    // With room for all, those behind are shown to be, and what is in front stays.
    let (kept, _) = within(&net, 16_384, &pieces);
    assert_eq!(kept, [pieces[2]]);
}

/// An offset's box and normal read its base, which its own net says nothing of: a dense base under
/// a sparse fit is not read at all, and all of the edge stays. An extrusion reads its generator
/// beside its net: that is counted, and what is behind it is told.
#[test]
fn a_wall_is_read_only_where_what_it_reads_is_counted() {
    use scx_surface::{Extrusion, Offset, Procedural, WholeBox};
    let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let pieces = [e(0.0, 0.1), e(0.5, 1.0)];
    let over = Extent2d::from_intervals(e(-3.0, 3.0), e(-3.0, 3.0));
    for proofs in [scx_num::Proofs::Prove, scx_num::Proofs::Sample] {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let by = Length::from_mm(0.5);
        let made = Offset::regular_on(
            flat(200, 200),
            by,
            over,
            (over, &WholeBox),
            (1e-3, proofs),
            budget,
            stop,
        );
        let offset = Procedural::new(made.unwrap()).unwrap();
        assert!(offset.net().knots(scx_nurbs_surface::ParamAxis::U).len() < 50);
        let offset = Surface::from(offset);
        assert_eq!(within(&offset, 16_384, &pieces), (pieces.to_vec(), 0));
    }
    let line = |n: usize| {
        let at = |k: usize| 6.0 * k as f64 / n as f64 - 3.0;
        let mut knots = vec![-3.0];
        knots.extend((0..=n).map(at));
        knots.push(3.0);
        let points = (0..=n).map(|k| [3.0, at(k), -3.0]).collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        Curve::from(scx_nurbs::NurbsCurve::new(knots, points, None).unwrap())
    };
    let wall = |n: usize| {
        let made = Extrusion::new(&line(n), e(-3.0, 3.0), Vec3::Z, e(0.0, 6.0));
        Surface::from(Procedural::new(made.unwrap()).unwrap())
    };
    let (kept, _) = within(&wall(8), 16_384, &pieces);
    assert_eq!(kept, [pieces[1]]);
    // The point is one span of the net and two of the generator, the whole wall 8 and 16.
    let (_, point) = within(&wall(8), 3, &pieces);
    assert_eq!(within(&wall(8), 26, &pieces).1, point);
    assert_eq!(within(&wall(8), 27, &pieces).1, point + 24);
}

/// Cuts at the ends, twice at one place and outside part an extent only where they are inside it.
#[test]
fn an_extent_is_parted_at_the_cuts_inside_it() {
    let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let cuts = [-1.0, 0.0, 0.25, 0.25, 0.5, 1.0, 2.0];
    assert_eq!(
        pieces(e(0.0, 1.0), &cuts),
        [e(0.0, 0.25), e(0.25, 0.5), e(0.5, 1.0)]
    );
    assert_eq!(pieces(e(0.3, 0.4), &cuts), [e(0.3, 0.4)]);
    assert_eq!(pieces(e(3.0, 4.0), &cuts), [e(3.0, 4.0)]);
    assert_eq!(pieces(e(3.0, 4.0), &[]), [e(3.0, 4.0)]);
}

/// The straight edge through a ring's eye, along its axis, is behind the wall of a groove and
/// not behind that of a bead.
#[test]
fn an_edge_through_a_ring_s_eye_is_outside_its_tube() {
    let edge = segment([0.0, 0.0, -20.0], [0.0, 0.0, 25.0]);
    for (s, away, _) in rounds() {
        if matches!(s, Surface::Torus(_)) {
            assert!(was_behind(&s, -away, &edge) && !was_behind(&s, away, &edge));
        }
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

/// An edge behind the plane but for a dip in front of it on knot spans a few floats long. Its extremes
/// there have no float between two others to be read at; where they are not proved it does not
/// count as behind.
#[test]
fn a_dip_in_front_on_a_span_of_a_few_floats_does_not_stay_behind() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let plane = Plane::new(Frame::WORLD);
    for n in [1_u32, 2, 3, 10, 13, 1000] {
        for t in [0.4, -0.4, 1000.3] {
            let up = |t: f64| (0..n).fold(t, |t, _| t.next_up());
            let (a, b, c) = (t, up(t), up(up(t)));
            let dip = |knots: Vec<f64>, points: &[[f64; 2]]| {
                let points: Vec<_> = points.iter().map(|p| [p[0], 0.0, p[1]]).collect();
                let knots = KnotVector::new(knots.len() - points.len() - 1, knots);
                let curve = NurbsCurve::new(knots.unwrap(), points, None).unwrap();
                let over = Extent1d::new(t - 1.0, t + 1.0).unwrap();
                stays_behind(
                    &plane,
                    1.0,
                    &Curve::Nurbs(std::sync::Arc::new(curve)),
                    over,
                    ZONE,
                )
            };
            let (s, e) = (t - 1.0, t + 1.0);
            let line = [
                [0.0, -1.0],
                [5.0, -1.0],
                [9.0, 4.0],
                [15.0, -1.0],
                [20.0, -1.0],
            ];
            assert!(!dip(vec![s, s, a, b, c, e, e], &line), "{n} floats at {t}");
            let low = [-1.0, -1.0, 3.0, 3.0, -1.0, -1.0];
            let arcs: Vec<_> = (0_u8..)
                .map(|x| 4.0 * f64::from(x))
                .zip(low)
                .map(|(x, z)| [x, z])
                .collect();
            assert!(
                !dip(vec![s, s, s, a, b, c, e, e, e], &arcs),
                "{n} floats at {t}"
            );
        }
    }
}

/// A cylinder's wall uses its seam twice and wraps. Half of it, cut along the axis so that no seam
/// is left, uses each of its edges once and doesn't.
#[test]
fn a_wall_wraps_where_it_uses_an_edge_twice() {
    let doc = scx_brep::Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mm = Length::from_mm;
    let whole = scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(10.0), cx).unwrap();
    let at = Point3::new(0.0, -10.0, -10.0);
    let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    let side = scx_make::block(&at, [mm(20.0), mm(20.0), mm(30.0)], cx).unwrap();
    let cut = scx_boolean::BooleanOp::Subtract;
    let half = scx_boolean::boolean(&whole.body, &side.body, cut, cx).unwrap();
    for (body, twice) in [(&whole.body, true), (&half.body, false)] {
        let mut walls = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let wall = walls.next().unwrap();
        assert!(walls.next().is_none());
        let edges: BTreeSet<EdgeId> = wall.uses().map(|u| u.edge().id()).collect();
        assert_eq!(
            (wall.uses().count(), edges.len()),
            (4, if twice { 3 } else { 4 })
        );
        assert_eq!(wraps(wall), twice);
    }
}
