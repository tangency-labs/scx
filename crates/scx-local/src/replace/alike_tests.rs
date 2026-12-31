// Written for solidcorex. Apache-2.0.
//! [`faces_alike`] at points on an end of a net's domain: a point a rounding off its foot is
//! on the net and is read; a point that stands off the end is not; one where the net closes at
//! an angle, or where the new net ends on it, does not decide against the others.

use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Cylinder;

/// The flat net over `x` in `[x0, x0 + 1]` and `y` in `[0, 1]` at height `z`, facing up.
fn square(x0: f64, z: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [x0, 0.0, z],
        [x0, 1.0, z],
        [x0 + 1.0, 0.0, z],
        [x0 + 1.0, 1.0, z],
    ];
    Surface::from(NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap())
}

fn alike(old: &Surface, new: &Surface, points: impl IntoIterator<Item = Point3>) -> Option<bool> {
    alike_with(old, new, points, None)
}

/// [`alike`] with `inside` the point known to lie inside the face.
fn alike_with(
    old: &Surface,
    new: &Surface,
    points: impl IntoIterator<Item = Point3>,
    inside: Option<Point3>,
) -> Option<bool> {
    // a net here has one sheet, so a point's foot is its place
    let place = |p: Point3| {
        let inv = old.invert(p, None, None, &mut Budget::unlimited(), &Stop::new());
        (p, inv.unwrap().foot().at)
    };
    faces_alike(
        old,
        new,
        points.into_iter().map(place),
        || inside.map(place),
        Resolution::DEFAULT.zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A face that fills its net has its vertices on the ends of the net's domain, and a vertex
/// is stored a rounding off the net's own value there, in any direction. Here each corner
/// stands 1e-13 off its net, in the net's plane and outward. The net 0.67 below faces the same
/// way, so the corners say so.
#[test]
fn a_corner_a_rounding_off_its_net_is_read() {
    let (old, new) = (square(0.0, 0.0), square(0.0, -0.67));
    let h = 1.0e-13;
    let corners = [
        Point3::new(-h, -h, 0.0),
        Point3::new(1.0 + h, -h, 0.0),
        Point3::new(1.0 + h, 1.0 + h, 0.0),
        Point3::new(-h, 1.0 + h, 0.0),
    ];
    assert_eq!(alike(&old, &new, corners), Some(true));
    let (turned, _) = new.reversed(ParamAxis::U);
    assert_eq!(alike(&old, &turned, corners), Some(false));
}

/// Past the zone the rule holds as it did: a new net that ends short of the face has every
/// corner's foot on the end of its domain, 5.41 or more to the side, and that end's normal says
/// nothing of the corner's side.
#[test]
fn a_corner_that_stands_off_the_end_of_the_new_net_is_not_read() {
    let (old, new) = (square(0.0, 0.0), square(6.41, -0.67));
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    assert_eq!(alike(&old, &new, corners), None);
}

/// The wall over the `x, z` polyline `profile`, from `y` 0 to 1, a line of the net to each leg.
fn wall(profile: &[[f64; 2]]) -> Surface {
    let last = profile.len() - 1;
    let mut along = vec![0.0];
    along.extend((0..=last).map(|i| i as f64));
    along.push(last as f64);
    let points = profile
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let net = Net::new(profile.len(), 2, points).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::from(NurbsSurface::new(KnotVector::new(1, along).unwrap(), across, net, None).unwrap())
}

/// The new net runs 0.67 under the face, on past it, and its margin turns back over itself to
/// end 5e-6 beside the face's right corners: on them, within the zone. That end faces down; the
/// part under the face faces up as the face does, and the left corners say so.
#[test]
fn a_margin_folded_back_to_a_corner_does_not_decide() {
    let old = square(0.0, 0.0);
    let new = wall(&[[0.0, -0.67], [1.0, -0.67], [1.3, -0.3], [1.0 + 5e-6, 0.0]]);
    let corners = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    assert_eq!(alike(&old, &new, corners), Some(true));
    let (turned, _) = new.reversed(ParamAxis::U);
    assert_eq!(alike(&old, &turned, corners), Some(false));
}

/// A drop: its wall closes on its tip at an angle, so a vertex there has two normals, and the
/// nearest of the old wall's two ends need not go with the nearest of the new wall's. The far
/// side's middle tells.
#[test]
fn the_tip_of_a_drop_does_not_decide() {
    let drop = [[0.0, 0.0], [10.0, -2.0], [10.0, 2.0], [0.0, 0.0]];
    let old = wall(&drop);
    // each side moved out by 1: the lower down, the upper up, the end to the right
    let s = 1.0 / 26f64.sqrt();
    let (nx, nz) = (-s, 5.0 * s);
    let new = wall(&[[nx, -nz], [11.0, -2.2 - nz], [11.0, 2.2 + nz], [nx, nz]]);
    let h = 1.0e-13;
    for side in [-h, h] {
        let points = [Point3::new(0.0, 0.0, side), Point3::new(10.0, 1.0, 0.0)];
        assert_eq!(alike(&old, &new, points), Some(true), "{side}");
        let (turned, _) = new.reversed(ParamAxis::U);
        assert_eq!(alike(&old, &turned, points), Some(false), "{side}");
    }
}

/// The square's four corners, then its edges' middles, as a face `w` wide gives them
/// ([`side_points`]).
fn rim(w: f64) -> [Point3; 8] {
    let h = 0.5 * w;
    [
        [0.0, 0.0],
        [w, 0.0],
        [w, 1.0],
        [0.0, 1.0],
        [h, 0.0],
        [w, 0.5],
        [h, 1.0],
        [0.0, 0.5],
    ]
    .map(|[x, y]| Point3::new(x, y, 0.0))
}

/// Both margins of the new net fold back to the face's edges, `off` outside them, on them, or just
/// inside (the foot is then short of the tip). Every
/// corner and end's middle is then at a tip that faces down, while the part under the face faces
/// up. On a face 1 wide nothing else is told, and there is no answer; on one 4 wide the long
/// edges' middles have their feet on the part below, and those say up. Either way round, and with `u` or
/// the profile reversed.
#[test]
fn margins_folded_back_at_both_ends_never_turn_a_face() {
    let flat = |w: f64| wall(&[[0.0, 0.0], [w, 0.0]]);
    for off in [5e-6, 1e-13, 0.0, -5e-6] {
        for (w, says) in [(1.0, None), (4.0, Some(true))] {
            let profile = [
                [-off, 0.0],
                [-0.3, -0.3],
                [0.0, -0.67],
                [w, -0.67],
                [w + 0.3, -0.3],
                [w + off, 0.0],
            ];
            let old = flat(w);
            let new = wall(&profile);
            let (turned, _) = new.reversed(ParamAxis::U);
            // the same place mirrored in x = w / 2: the profile run the other way faces down
            let mirrored = wall(&profile.map(|[x, z]| [w - x, z]));
            let mut back = rim(w);
            back.reverse();
            for points in [rim(w), back] {
                let what = format!("{off} {w}");
                let mid = Some(Point3::new(0.5 * w, 0.5, 0.0));
                assert_eq!(alike(&old, &new, points), says, "{what}");
                assert_eq!(alike_with(&old, &new, points, mid), says, "{what} inside");
                let against = says.map(|s: bool| !s);
                for (new, how) in [(&turned, "turned"), (&mirrored, "mirrored")] {
                    let got = alike_with(&old, new, points, mid);
                    assert_eq!(got, against, "{what} {how}");
                }
            }
        }
    }
}

/// A new net through the whole of the face's rim, sagging 0.2 between its ends, ends on every
/// corner: a point inside the face tells its side, and without one there is no answer.
#[test]
fn a_net_hung_from_the_face_s_own_rim_is_read_inside() {
    let old = square(0.0, 0.0);
    let new = wall(&[[0.0, 0.0], [0.5, -0.2], [1.0, 0.0]]);
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    let (turned, _) = new.reversed(ParamAxis::U);
    // at the crease of the two legs the foot is on one of them, and both face up
    let mid = Some(Point3::new(0.4, 0.5, 0.0));
    assert_eq!(alike_with(&old, &new, corners, mid), Some(true));
    assert_eq!(alike_with(&old, &turned, corners, mid), Some(false));
    assert_eq!(alike(&old, &new, corners), None);
}

/// Half the angle of the shallow patches below: they rise 4.5e-6 over their chord, under the zone.
const HALF: f64 = 0.003;

/// The point of the unit cylinder about z at angle `t` and height `z`.
fn round(t: f64, z: f64) -> Point3 {
    Point3::new(cos(t), sin(t), z)
}

/// The flat net on the chord of the arc `at - HALF..at + HALF`, over `z` 0 to 1, facing out.
fn chord_net(at: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ends = [at - HALF, at + HALF];
    let points = ends
        .iter()
        .flat_map(|&t| [round(t, 0.0), round(t, 1.0)])
        .map(|p| [p.x, p.y, p.z])
        .collect();
    Surface::from(NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap())
}

/// A shallow patch of a cylinder, across the line its angles start from or elsewhere, and the flat
/// net on its chord: every point of the rim is within the zone of the net's ends. A point inside
/// the patch tells the side. No mean of the rim's places may stand for it: the angles below and
/// above the line are a turn apart, and their mean is on the cylinder's back.
#[test]
fn a_patch_across_a_cylinder_s_seam_is_not_read_on_its_back() {
    let mm = Length::from_mm;
    for start in [0.0, 0.5, core::f64::consts::PI] {
        let x = Vec3::new(cos(start), sin(start), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let old = Surface::from(Cylinder::new(frame, mm(1.0), Sense::Forward).unwrap());
        let new = chord_net(0.0);
        // the upper arc split at a quarter from one side, the lower at a quarter from the other
        let (a, h) = (HALF, 0.5 * HALF);
        let rim = [
            round(-a, 0.0),
            round(-h, 0.0),
            round(a, 0.0),
            round(a, 1.0),
            round(h, 1.0),
            round(-a, 1.0),
            round(-1.5 * h, 0.0),
            round(0.5 * h, 0.0),
            round(a, 0.5),
            round(1.5 * h, 1.0),
            round(-0.5 * h, 1.0),
            round(-a, 0.5),
        ];
        let inside = Some(round(0.0002, 0.51));
        let (turned, _) = new.reversed(ParamAxis::U);
        assert_eq!(alike_with(&old, &new, rim, inside), Some(true), "{start}");
        let got = alike_with(&old, &turned, rim, inside);
        assert_eq!(got, Some(false), "{start}");
        assert_eq!(alike(&old, &new, rim), None, "{start}");
    }
}

/// The same patch as a face of a body, a thin wedge of a disc: its own [`Face::inner_point`] is
/// on the patch wherever the wedge points.
#[test]
fn a_shallow_face_is_read_at_its_own_inner_point() {
    let doc = Document::default();
    let p = Point2::new;
    for at in [0.0, 0.5, 2.0, core::f64::consts::PI, 5.5] {
        let (from, to) = (at - HALF, at + HALF);
        let on = |r: f64, t: f64| p(r * cos(t), r * sin(t));
        let segs = vec![
            Segment::arc(p(0.0, 0.0), on(1.0, from), on(1.0, to), Sense::Forward),
            Segment::line(on(1.0, to), on(0.5, to)),
            Segment::line(on(0.5, to), on(0.5, from)),
            Segment::line(on(0.5, from), on(1.0, from)),
        ];
        let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let body = scx_make::extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let inside = face.inner_point().unwrap();
        assert!(
            inside.distance(round(at, inside.z)) < HALF,
            "{at}: {inside:?}"
        );
        let new = chord_net(at);
        let (turned, _) = new.reversed(ParamAxis::U);
        for (new, says) in [(new, true), (turned, false)] {
            let got = alike_with(
                face.surface(),
                &new,
                side_points(face).map(|(p, _)| p),
                Some(inside),
            );
            assert_eq!(got, Some(says), "{at}");
        }
    }
}

/// A quarter of a rod and the plane its side runs into (row PF11200): where the rod's normal lies in the
/// plane the two stand square to each other, which says nothing, and the next point decides.
#[test]
fn a_point_where_the_new_surface_stands_square_does_not_decide() {
    let rod = Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap();
    let rod = Surface::Cylinder(rod);
    let (side, top) = (
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(1.0, 3.0_f64.sqrt(), 0.0),
    );
    // the plane across y, facing along it
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let plane = Surface::Plane(scx_surface::Plane::new(up.unwrap()));
    assert_eq!(alike(&rod, &plane, [side]), None);
    assert_eq!(alike(&rod, &plane, [side, top]), Some(true));
    assert_eq!(alike(&rod, &plane, [top, side]), Some(true));
    let (turned, _) = plane.reversed(ParamAxis::U);
    assert_eq!(alike(&rod, &turned, [side, top]), Some(false));
}

/// A cone's net whose apex row is a ring of 1e-9, as a rounding leaves a pole far from the origin:
/// the points over it have their feet there, where the normal is noise. They say nothing, whichever
/// way it points; a point beside the wall does.
#[test]
fn a_foot_at_a_pole_does_not_decide() {
    let k = |n: usize| {
        let ends = [
            vec![0.0; 2],
            (1..n - 1).map(|i| i as f64).collect(),
            vec![(n - 1) as f64; 2],
        ];
        KnotVector::new(1, ends.concat()).unwrap()
    };
    // eight flat sides, the apex ring turned by half a turn against the rim as the noise may be
    let ring = |r: f64, z: f64| {
        (0..=8).map(move |i| {
            let t = f64::from(i) * core::f64::consts::FRAC_PI_4;
            [r * cos(t), r * sin(t), z]
        })
    };
    let cone = |tip: f64| {
        let points = ring(tip, 1.0).chain(ring(1.0, 0.0)).collect();
        let net = Net::new(2, 9, points).unwrap();
        Surface::from(NurbsSurface::new(k(2), k(9), net, None).unwrap())
    };
    let old = cone(0.5);
    let zone = Resolution::DEFAULT.zone();
    for tip in [1e-9, -1e-9] {
        let new = cone(tip);
        let reads_pole = |p: Point3, units: u64| {
            let inv = new.invert(p, None, None, &mut Budget::unlimited(), &Stop::new());
            let (inv, mut budget) = (inv.unwrap(), Budget::new(units));
            let foot = inv.foot();
            at_pole(&new, foot.at, foot.point, zone, &mut budget, &Stop::new())
        };
        // the apex's nine lines are paid for, two points each, and only where the foot is near it
        let above = Point3::new(0.0, 0.0, 1.5);
        assert!(reads_pole(above, 18).unwrap(), "{tip}");
        let short = reads_pole(above, 17).unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted, "{tip}");
        assert!(!reads_pole(Point3::new(0.9, 0.4, 0.5), 0).unwrap(), "{tip}");
        let on = Point3::from_array([0.75 * cos(0.3), 0.75 * sin(0.3), 0.5]);
        assert_eq!(alike(&old, &new, [on]), Some(true), "{tip}");
    }
}

/// A side whose control points lie too far apart for their distance to be a number is not told to be
/// one point or none: a foot on it does not decide, though the normal there is a number.
#[test]
fn a_foot_on_a_side_that_cannot_be_read_does_not_decide() {
    let k = |n: usize| {
        let inner = (1..n - 1).map(|i| i as f64);
        let mut knots = vec![0.0; 2];
        knots.extend(inner);
        knots.extend(vec![(n - 1) as f64; 2]);
        KnotVector::new(1, knots).unwrap()
    };
    let strip = |far: f64| {
        let points = [0.0, 1.0, far].map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let net = Net::new(3, 2, points.concat()).unwrap();
        NurbsSurface::new(k(3), k(2), net, None).unwrap()
    };
    let zone = Resolution::DEFAULT.zone();
    let (uv, foot) = (Point2::new(0.5, 0.0), Point3::new(0.5, 0.0, 0.0));
    for (far, unread) in [(2.0, false), (1e200, true)] {
        let net = strip(far);
        let told = net.boundary_collapsed(Boundary::VMin, zone.mm());
        assert_eq!(told.is_err(), unread, "{far}");
        let s = Surface::from(net);
        assert!(s.normal(uv, SIDES).is_some(), "{far}");
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let pole = at_pole(&s, uv, foot, zone, &mut budget, &stop).unwrap();
        assert_eq!(pole, unread, "{far}");
        stop.set();
        let stopped = at_pole(&s, uv, foot, zone, &mut budget, &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)), "{far}");
    }
}
