// Written for solidcorex. Apache-2.0.
//! The least and the greatest angle along a joint (`angle_range`, `pair_angle_range`), each case's
//! angles worked out from the shape alone. With outward normals `o1` and `o2` the angle between
//! two faces is `acos(-o1 . o2)`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_make::{Span, extrude};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    AngleProof, AngleRange, FaceJoint, JointError, angle_range, between_angle, joints_between,
    pair_angle, pair_angle_range,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn rod(at: &Frame, r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(at, mm(r), mm(h), cx).unwrap().body)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    }
}

fn prism(outer: Vec<Segment>, at: &Frame, h: f64) -> Brep {
    let region = Region::new(outer, Vec::new(), Document::default().resolution()).unwrap();
    with_cx(|cx| {
        extrude(&region, at, Span::new(Length::ZERO, mm(h)), cx)
            .unwrap()
            .body
    })
}

fn polygon(p: &[[f64; 2]], at: &Frame, h: f64) -> Brep {
    let outer = (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect();
    prism(outer, at, h)
}

/// A plate 100 by 100 about the origin, 10 thick, its top at z = 0.
fn plate() -> Brep {
    let p = [[-50.0, -50.0], [50.0, -50.0], [50.0, 50.0], [-50.0, 50.0]];
    polygon(&p, &frame([0.0, 0.0, -10.0], Vec3::Z, Vec3::X), 10.0)
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

/// The edges whose middle `on` holds.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => on(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn face(body: &Brep, on: impl Fn(&Surface) -> bool) -> FaceId {
    body.faces().find(|f| on(f.surface())).unwrap().id()
}

fn top(body: &Brep) -> FaceId {
    face(body, |s| {
        matches!(s, Surface::Plane(p) if p.frame().origin().z.abs() < 1e-9
            && p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12)
    })
}

/// The range over all of `edges`, and the widest `within` proved.
fn over(body: &Brep, edges: &[EdgeId]) -> (AngleRange, f64) {
    let ranges: Vec<AngleRange> = edges
        .iter()
        .map(|&e| with_cx(|cx| pair_angle_range(body, e, None, cx).unwrap()))
        .collect();
    let mut all = ranges[0];
    let mut widest = 0.0_f64;
    for r in &ranges {
        let AngleProof::Enclosed { within } = r.proof else {
            panic!("{r:?}")
        };
        widest = widest.max(within);
        if r.least.angle < all.least.angle {
            all.least = r.least;
        }
        if r.greatest.angle > all.greatest.angle {
            all.greatest = r.greatest;
        }
    }
    (all, widest)
}

fn within(r: &AngleRange) -> f64 {
    match r.proof {
        AngleProof::Enclosed { within } => within,
        AngleProof::Sampled { .. } => panic!("{r:?}"),
    }
}

/// A floor and a wall at 60, 90 and 120 degrees: both ends are that angle, and what `pair_angle`
/// reads at the middle.
#[test]
fn two_plates_have_one_angle() {
    for degrees in [60.0_f64, 90.0, 120.0] {
        let want = degrees.to_radians();
        let (s, c) = (fmath::sin(want), fmath::cos(want));
        let part = polygon(
            &[
                [-40.0, -10.0],
                [40.0, -10.0],
                [40.0, 0.0],
                [0.0, 0.0],
                [30.0 * c, 30.0 * s],
                [-40.0, 30.0 * s],
            ],
            &frame([0.0; 3], Vec3::Z, Vec3::X),
            50.0,
        );
        let e = edges(&part, |p| fmath::hypot(p.x, p.y) < 1e-9);
        let r = with_cx(|cx| pair_angle_range(&part, e[0], None, cx).unwrap());
        let middle = with_cx(|cx| pair_angle(&part, e[0], None, cx).unwrap());
        for got in [r.least.angle, r.greatest.angle, middle] {
            assert!((got - want).abs() < 1e-12, "{degrees}: {got}");
        }
        assert!(within(&r) < 1e-11, "{r:?}");
    }
}

/// A pipe of radius 5 standing square on a pipe of radius 15 along x. At the turn `t` about the
/// small pipe's axis the normals are `(cos t, sin t, 0)` and `(0, 5 sin t / 15, ..)`, so the
/// cosine is `-sin^2 t / 3`: 90 degrees on the two sides along the big pipe's axis (y = 0), and
/// `90 + asin(1/3)` = 109.471221 degrees on the two across it (y = 5 or -5).
#[test]
fn a_pipe_on_a_pipe_goes_from_90_to_109_degrees() {
    let big = rod(&frame([-60.0, 0.0, 0.0], Vec3::X, Vec3::Y), 15.0, 120.0);
    let small = rod(&frame([0.0; 3], Vec3::Z, Vec3::X), 5.0, 60.0);
    let part = union(&big, &small);
    let foot = edges(&part, |p| {
        (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-5 && (fmath::hypot(p.y, p.z) - 15.0).abs() < 1e-5
    });
    assert!(!foot.is_empty());
    let (r, off) = over(&part, &foot);
    println!("pipe on pipe: {} edges, off {off:e}, {r:?}", foot.len());
    assert!((r.least.angle - FRAC_PI_2).abs() < 1e-7, "{r:?}");
    let most = FRAC_PI_2 + fmath::asin(1.0 / 3.0);
    assert!((r.greatest.angle - most).abs() < 1e-7, "{r:?}");
    assert!(off < 1e-9, "{off:e}");
    let (a, b) = (r.least.point, r.greatest.point);
    assert!(a.y.abs() < 1e-2 && (a.x.abs() - 5.0).abs() < 1e-4, "{a:?}");
    assert!(b.x.abs() < 1e-2 && (b.y.abs() - 5.0).abs() < 1e-4, "{b:?}");
}

/// A pipe of radius 5 leaning 30 degrees towards +x on a plate: the cosine is
/// `-cos t sin 30`, so 120 degrees on the side it leans away from and 60 under it. Between two
/// parts, from an end of the joint to the other end, and with both extremes at the ends.
#[test]
fn a_pipe_leaning_30_degrees_goes_from_60_to_120() {
    let lean = 30.0_f64.to_radians();
    let axis = Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean));
    let start = Point3::new(0.0, 0.0, 0.0) - axis * 8.0;
    let pipe = rod(
        &frame([start.x, start.y, start.z], axis, Vec3::Y),
        5.0,
        60.0,
    );
    let ground = plate();
    let part = union(&ground, &pipe);
    let foot = edges(&part, |p| {
        let q = p - Point3::new(0.0, 0.0, 0.0);
        p.z.abs() < 1e-7 && (q.cross(axis).length() - 5.0).abs() < 1e-5
    });
    let (least, greatest) = (60.0_f64.to_radians(), 120.0_f64.to_radians());
    let (r, off) = over(&part, &foot);
    println!("leaning pipe: {} edges, off {off:e}, {r:?}", foot.len());
    assert!((r.least.angle - least).abs() < 1e-7, "{r:?}");
    assert!((r.greatest.angle - greatest).abs() < 1e-7, "{r:?}");
    assert!(off < 1e-9, "{off:e}");
    // the foot is an ellipse of half axes 5 / cos 30 along x and 5 along y
    let reach = 5.0 / fmath::cos(lean);
    assert!((r.least.point.x - reach).abs() < 1e-4, "{r:?}");
    assert!((r.greatest.point.x + reach).abs() < 1e-4, "{r:?}");

    // as two parts, on a stretch of the foot from the one extreme to the other
    let wall = face(&pipe, |s| matches!(s, Surface::Cylinder(_)));
    let faces = [wall, top(&ground)];
    let EdgeShape::Curve { curve, .. } = part.edge(foot[0]).unwrap().shape() else {
        panic!()
    };
    let (mut lo, mut hi) = (None, None);
    let domain = match part.edge(foot[0]).unwrap().shape() {
        EdgeShape::Curve { interval, .. } => *interval,
        EdgeShape::Collapsed => panic!(),
    };
    for i in 0..=4000 {
        let t = domain.min() + (domain.max() - domain.min()) * f64::from(i) / 4000.0;
        let x = curve.point(t).x;
        if lo.is_none_or(|(_, least)| x > least) {
            lo = Some((t, x));
        }
        if hi.is_none_or(|(_, least)| x < least) {
            hi = Some((t, x));
        }
    }
    let (a, b) = (lo.unwrap(), hi.unwrap());
    let joint = FaceJoint {
        curve: curve.clone(),
        interval: Extent1d::new(a.0.min(b.0), a.0.max(b.0)).unwrap(),
    };
    let r = with_cx(|cx| angle_range([&pipe, &ground], faces, &joint, cx).unwrap());
    // the normal at x on the ellipse: cos t = x / reach
    let at = |x: f64| fmath::acos(x / reach * fmath::sin(lean));
    assert!((r.least.angle - at(a.1)).abs() < 1e-7, "{r:?} {a:?}");
    assert!((r.greatest.angle - at(b.1)).abs() < 1e-7, "{r:?} {b:?}");
    for end in [r.least.at, r.greatest.at] {
        let near = (end - joint.interval.min()).min(joint.interval.max() - end);
        assert!(
            near < 2e-3 * (domain.max() - domain.min()),
            "{end} {joint:?}"
        );
    }
    let middle = with_cx(|cx| between_angle([&pipe, &ground], faces, &joint, cx).unwrap());
    assert!(r.least.angle < middle && middle < r.greatest.angle);
}

/// A rod standing square on a plate meets it at 90 degrees all round, and a cone whose wall leans
/// 45 degrees in at 135: closed forms, proved to rounding. A ball of radius 10 sunk so that its
/// centre is 5 above the plate meets it at 60 degrees all round, which only the search tells.
#[test]
fn round_parts_standing_square_have_one_angle() {
    let ground = plate();
    let up = frame([0.0; 3], Vec3::Z, Vec3::X);
    let cone = with_cx(|cx| {
        scx_make::cone(&up, [mm(20.0), mm(10.0)], mm(10.0), cx)
            .unwrap()
            .body
    });
    for (body, want) in [(rod(&up, 15.0, 40.0), 90.0_f64), (cone, 135.0)] {
        let wall = face(&body, |s| !matches!(s, Surface::Plane(_)));
        let faces = [wall, top(&ground)];
        let joints = with_cx(|cx| joints_between([&body, &ground], faces, cx).unwrap());
        assert_eq!(joints.len(), 1);
        let r = with_cx(|cx| angle_range([&body, &ground], faces, &joints[0], cx).unwrap());
        let want = want.to_radians();
        assert!((r.least.angle - want).abs() < 1e-12, "{r:?}");
        assert!((r.greatest.angle - want).abs() < 1e-12, "{r:?}");
        assert!(within(&r) < 1e-11, "{r:?}");
    }
    let ball = with_cx(|cx| {
        scx_make::sphere(&frame([0.0, 0.0, 5.0], Vec3::Z, Vec3::X), mm(10.0), cx)
            .unwrap()
            .body
    });
    let part = union(&ground, &ball);
    let foot = edges(&part, |p| {
        p.z.abs() < 1e-7 && (fmath::hypot(p.x, p.y) - 75.0_f64.sqrt()).abs() < 1e-5
    });
    let (r, off) = over(&part, &foot);
    println!("ball: {} edges, off {off:e}, {r:?}", foot.len());
    let want = 60.0_f64.to_radians();
    assert!((r.least.angle - want).abs() < 1e-7, "{r:?}");
    assert!((r.greatest.angle - want).abs() < 1e-7, "{r:?}");
    assert!(off < 1e-5, "{off:e}");
}

/// A post whose front is the spline of `ctrl`, leaning 20 degrees forward on a plate: the
/// range along the front's foot, and the foot's interval.
fn leaning_front(ctrl: [[f64; 2]; 4]) -> (AngleRange, Extent1d) {
    let lean = 20.0_f64.to_radians();
    let axis = Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean));
    let across = Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean));
    let start = Point3::new(0.0, 0.0, 0.0) - axis * 8.0;
    let [start_at, c1, c2, end] = ctrl.map(|[x, y]| Point2::new(x, y));
    let front = Segment::Cubic {
        start: start_at,
        c1,
        c2,
        end,
    };
    let post = prism(
        vec![front, line(ctrl[3], ctrl[0])],
        &frame([start.x, start.y, start.z], axis, across),
        50.0,
    );
    let part = union(&plate(), &post);
    let foot = edges(&part, |p| {
        p.z.abs() < 1e-7 && p.x > 4.0 && p.x < 30.0 && p.y.abs() < 9.0
    });
    assert_eq!(foot.len(), 1);
    let EdgeShape::Curve { interval, .. } = part.edge(foot[0]).unwrap().shape() else {
        panic!()
    };
    let interval = *interval;
    let r = with_cx(|cx| pair_angle_range(&part, foot[0], None, cx).unwrap());
    (r, interval)
}

/// The front's normal turns from one side through straight ahead to the other, and the cosine
/// is `sin 20` times the cosine of that turn: 70 degrees where the front runs straight across,
/// and widest at both its ends. The front's normal has no formula, so the range is read at
/// stations and says so.
#[test]
fn a_spline_wall_is_sampled_and_says_so() {
    let (r, _) = leaning_front([[0.0, -10.0], [12.0, -7.0], [12.0, 7.0], [0.0, 10.0]]);
    println!("spline wall: {r:?}");
    let owed = Owed::JointAngleSampled;
    assert_eq!(r.proof, AngleProof::Sampled { owed });
    assert!(
        (r.least.angle - 70.0_f64.to_radians()).abs() < 1e-7,
        "{r:?}"
    );
    assert!(r.least.point.y.abs() < 1e-2, "{r:?}");
    // at an end the front runs along (12, 3): its normal is off straight ahead by a cosine of
    // 3 / |(12, 3)|
    let lean = 20.0_f64.to_radians();
    let end = fmath::acos(fmath::sin(lean) * 3.0 / 153.0_f64.sqrt());
    assert!((r.greatest.angle - end).abs() < 1e-7, "{r:?}");
    assert!((r.greatest.point.y.abs() - 10.0).abs() < 1e-4, "{r:?}");
}

/// The same with a lopsided front, which runs straight across where `x' = 0`, that is
/// `3 t^2 - 8 t + 3 = 0`: `t = (4 - sqrt 7) / 3` = 0.451416, station 115.56 of 256. Read at the
/// stations alone the least angle is about 1e-6 too large; narrowed, it is 70 degrees there.
#[test]
fn an_extreme_between_two_stations_is_narrowed() {
    let ctrl = [[0.0, -10.0], [12.0, -7.0], [8.0, 7.0], [0.0, 10.0]];
    let (r, foot) = leaning_front(ctrl);
    println!("lopsided front: {r:?} over {foot:?}");
    assert!(matches!(r.proof, AngleProof::Sampled { .. }));
    let share = (r.least.at - foot.min()) / (foot.max() - foot.min());
    let off = (share * 256.0 - (share * 256.0).round()).abs();
    assert!(off > 0.3, "{share} is a station");
    let want = 70.0_f64.to_radians();
    assert!(
        (r.least.angle - want).abs() < 1e-11,
        "{:e}",
        r.least.angle - want
    );
    // the front's y at that t, unchanged by the lean
    let t = (4.0 - 7.0_f64.sqrt()) / 3.0;
    let u = 1.0 - t;
    let y = -10.0 * u * u * u - 21.0 * u * u * t + 21.0 * u * t * t + 10.0 * t * t * t;
    assert!((r.least.point.y - y).abs() < 1e-4, "{r:?} {y}");
}

/// The refusals of the calls beside them, and the caller's stop.
#[test]
fn the_refusals_and_the_stop_are_those_of_the_angle_at_the_middle() {
    let part = polygon(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        50.0,
    );
    let outside = edges(&part, |p| fmath::hypot(p.x, p.y) < 1e-9)[0];
    assert_eq!(
        with_cx(|cx| pair_angle_range(&part, outside, None, cx)),
        Err(JointError::NotInsideCorner { edge: outside })
    );
    let (ground, post) = (plate(), rod(&frame([0.0; 3], Vec3::Z, Vec3::X), 15.0, 40.0));
    let wall = face(&post, |s| matches!(s, Surface::Cylinder(_)));
    let faces = [wall, top(&ground)];
    let joint = with_cx(|cx| joints_between([&post, &ground], faces, cx).unwrap()).remove(0);
    assert_eq!(
        with_cx(|cx| angle_range([&post, &post], [wall, wall], &joint, cx)),
        Err(JointError::SameFace { face: wall })
    );
    let (d, settings) = (Document::default(), Settings::new());
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        angle_range([&post, &ground], faces, &joint, &cx),
        Err(JointError::Stopped)
    );
}
