// Written for solidcorex. Apache-2.0.
//! [`net_crossing`] against closed forms: a line through a cylinder written as NURBS.

use super::*;
use crate::Cylinder;
use scx_curve::Line;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

const R: f64 = 2.0;

fn net() -> NurbsSurface<3> {
    let world = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Cylinder::new(world, Length::from_mm(R), Sense::Forward)
        .unwrap()
        .to_nurbs(&Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU * R, 1.0).unwrap())
        .unwrap()
}

/// The line's two crossings with the cylinder `x^2 + y^2 = R^2`, in closed form.
fn roots(o: Point3, d: Vec3) -> [f64; 2] {
    let a = d.x * d.x + d.y * d.y;
    let b = 2.0 * (o.x * d.x + o.y * d.y);
    let c = o.x * o.x + o.y * o.y - R * R;
    let q = (b * b - 4.0 * a * c).sqrt();
    [(-b - q) / (2.0 * a), (-b + q) / (2.0 * a)]
}

/// A line crossing the cylinder, started from each crossing's `t` moved by 1e-4 and a uv
/// a little off (as a hit read on a stand-in surface gives it): each start is refined to the
/// closed-form crossing, on the net, with a bound far under the start's error.
#[test]
fn a_line_through_a_nurbs_cylinder_is_refined_onto_it() {
    let net = net();
    let (o, d) = (Point3::new(-5.0, 0.3, -0.2), Vec3::new(1.0, 0.1, 0.05));
    let line = Curve::Line(Line::new(o, d).unwrap());
    let interval = Extent1d::new(0.0, 10.0).unwrap();
    for truth in roots(o, d) {
        let p = o + d * truth;
        let angle = scx_num::fmath::atan2(p.y, p.x).rem_euclid(core::f64::consts::TAU);
        let start = Point2::new(R * angle + 1e-3, p.z - 1e-3);
        let got = net_crossing(&line, interval, &net, truth + 1e-4, start).unwrap();
        assert!((got.t - truth).abs() <= 1e-12, "t {} want {truth}", got.t);
        let rho = scx_num::fmath::hypot(got.point.x, got.point.y);
        assert!((rho - R).abs() <= 1e-12, "off the net by {}", rho - R);
        assert!(got.point.distance(p) <= 1e-12, "{:?} want {p:?}", got.point);
        assert!(got.bound <= 1e-9, "bound {}", got.bound);
    }
}

/// A line tangent to the cylinder, started off the net, has no proved crossing (the system
/// is singular at the touch; started on the touch the start is answered as it stands, the
/// caller routing only crossing hits here), and one whose crossing lies past the curve's
/// interval has none either.
#[test]
fn a_tangent_line_or_a_crossing_past_the_interval_is_not_answered() {
    let net = net();
    let tangent =
        Curve::Line(Line::new(Point3::new(R, -3.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
    let interval = Extent1d::new(0.0, 6.0).unwrap();
    // Started a tenth short of the touch (off the net), the solve meets the singular root.
    assert_eq!(
        net_crossing(&tangent, interval, &net, 2.9, Point2::new(0.0, 0.0)),
        None
    );
    let (o, d) = (Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let line = Curve::Line(Line::new(o, d).unwrap());
    // crossings at t = 3 and 7; the interval stops at 2.5
    let short = Extent1d::new(0.0, 2.5).unwrap();
    let start = Point2::new(R * core::f64::consts::PI, 0.0);
    assert_eq!(net_crossing(&line, short, &net, 2.5, start), None);
    assert!(net_crossing(&line, Extent1d::new(0.0, 4.0).unwrap(), &net, 2.9, start).is_some());
}

/// A pie net: a degree-1 sheet over the triangle (0, 0, 0), (1, 0, 0), (0, 1, 0), its `u = 0`
/// row collapsed to the apex, where `S_v` vanishes and the solve's system is singular.
fn pie() -> NurbsSurface<3> {
    let k1 = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    NurbsSurface::new(
        k1(),
        k1(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// A line through a pie net's apex, started there (a hit a reading placed on the net, as at
/// a weld's pie corner): the start lies on the net, so it is the crossing, with its bound the
/// start's distance from the net (0 within its enclosure), though the solve has no footing at the apex. A start a
/// tenth off the net is not taken as it is.
#[test]
fn a_start_already_on_the_net_is_the_crossing_even_at_a_collapsed_row() {
    let net = pie();
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0)).unwrap());
    let interval = Extent1d::new(0.0, 2.0).unwrap();
    let got = net_crossing(&line, interval, &net, 1.0, Point2::new(0.0, 0.5)).unwrap();
    assert_eq!(got.t, 1.0);
    assert_eq!(got.uv, Point2::new(0.0, 0.5));
    assert_eq!(got.point, Point3::new(0.0, 0.0, 0.0));
    assert!(got.bound <= 1e-15, "bound {}", got.bound);
    // The start past the interval is none of the curve's.
    assert_eq!(
        net_crossing(
            &line,
            Extent1d::new(0.0, 0.5).unwrap(),
            &net,
            1.0,
            Point2::new(0.0, 0.5)
        ),
        None
    );
    // Off the net by 0.1: the start is no crossing as it stands.
    let off = net_crossing(&line, interval, &net, 0.9, Point2::new(0.0, 0.5));
    assert!(off.is_none_or(|x| x.t != 0.9), "{off:?}");
}

/// The wall `y = x^2 / 100 - 2000 x^4` over `x` in `[-0.02, 0.02]`, 4e7 long, never reaches
/// the line `y = 1e-6` (it rises to 1.25e-8). At `x = -0.01` and `0.01` it is 2e-5 under it,
/// within the gap a foot on that net is known to: [`net_crossing`] answers such a start as it
/// stands, and [`net_root`] proves nothing there.
#[test]
fn a_start_near_a_long_net_the_curve_never_meets_is_no_root() {
    let row = [
        [-0.02, -0.000_316],
        [-0.01, 0.000_32],
        [0.0, -0.000_32 - 0.000_004 / 3.0],
        [0.01, 0.000_32],
        [0.02, -0.000_316],
    ];
    let points = row
        .into_iter()
        .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 4e7]])
        .collect();
    let net = NurbsSurface::new(
        scx_nurbs::KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap(),
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 1e-6, 2e7), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let interval = Extent1d::new(-0.02, 0.02).unwrap();
    for (t, u) in [(-0.01, 0.25), (0.01, 0.75)] {
        let start = Point2::new(u, 0.5);
        let near = net_crossing(&line, interval, &net, t, start).unwrap();
        assert_eq!(near.t, t);
        assert!(near.bound >= 2e-5, "bound {}", near.bound);
        assert_eq!(net_root(&line, &net, t, start), None);
    }
}

/// The bound holds the rounding of the point itself. The line `(t, 2^23 + 2^-30 t, 0)` meets
/// the plane `x = 1` at `t = 1`, where its `y` is `2^23 + 2^-30`: half a unit in the last place
/// past `2^23`, which is what is stored.
#[test]
fn the_bound_holds_the_rounding_of_the_stored_point() {
    let (big, small) = (8_388_608.0_f64, 1.0 / 1_073_741_824.0);
    let k1 = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [1.0, big - 1.0, -1.0],
        [1.0, big - 1.0, 1.0],
        [1.0, big + 1.0, -1.0],
        [1.0, big + 1.0, 1.0],
    ];
    let net = NurbsSurface::new(
        k1(),
        k1(),
        scx_nurbs_surface::Net::new(2, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let line =
        Curve::Line(Line::new(Point3::new(0.0, big, 0.0), Vec3::new(1.0, small, 0.0)).unwrap());
    let got = net_root(&line, &net, 1.1, Point2::new(0.5, 0.5)).unwrap();
    assert_eq!(got.crossing.point.y, big);
    assert!(got.crossing.bound >= small, "bound {}", got.crossing.bound);
    assert!(got.crossing.bound <= 1e-8, "bound {}", got.crossing.bound);
}

/// A root is proved wherever on the curve it is, its `t` enclosed, and the interval is asked
/// after: past an end it is none of the interval's, and one whose box holds an end is there.
#[test]
fn a_root_past_an_interval_is_proved_and_is_none_of_it() {
    let net = net();
    let line =
        Curve::Line(Line::new(Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let start = Point2::new(R * core::f64::consts::PI, 0.0);
    // the crossing at t = 3
    let root = net_root(&line, &net, 2.9, start).unwrap();
    assert!(root.t_box.min() <= 3.0 && 3.0 <= root.t_box.max());
    let over = |a: f64, b: f64| root.over(&line, Extent1d::new(a, b).unwrap());
    assert_eq!(over(0.0, 2.5), None);
    assert_eq!(over(3.5, 6.0), None);
    assert_eq!(over(0.0, 4.0), Some(root.crossing));
    let end = root.t_box.min();
    let at = over(0.0, end).unwrap();
    assert_eq!(at.t, end);
    assert!(at.point.distance(Point3::new(-2.0, 0.0, 0.0)) <= at.bound);
}

/// The square tube of side 1, period 4 and height 2 about the `z` axis, cut at a corner; its
/// height along `u` where `swapped`.
fn tube(swapped: bool) -> NurbsSurface<3> {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};
    let ring = [
        [-0.5, -0.5],
        [0.5, -0.5],
        [0.5, 0.5],
        [-0.5, 0.5],
        [-0.5, -0.5],
    ];
    let pts = (ring.iter()).flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 1.0]]);
    let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let up = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(round, up, Net::new(5, 2, pts.collect()).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    if swapped { net.swapped() } else { net }
}

/// Row `PF9189`: a line a hair outside the corner a closed net is cut at meets it nowhere there,
/// though the end piece carried on past the cut meets the line.
#[test]
fn a_line_past_the_corner_at_the_cut_does_not_cross_there() {
    for swapped in [false, true] {
        let net = tube(swapped);
        let at = |u: f64| {
            if swapped {
                Point2::new(0.0, u)
            } else {
                Point2::new(u, 0.0)
            }
        };
        // (the line's place and way, the start past the cut)
        for (o, d, u) in [
            ([-1.5, -0.505], [1.0, 0.0], 4.004),
            ([-0.505, -1.5], [0.0, 1.0], -0.004),
        ] {
            let line = Curve::Line(
                Line::new(Point3::new(o[0], o[1], 0.0), Vec3::new(d[0], d[1], 0.0)).unwrap(),
            );
            let got = net_root(&line, &net, 1.0, at(u));
            assert_eq!(got, None);
        }
    }
}

/// A tube of period 4 and height 2, straight between the corners of its section, whose first row
/// is at `x = d` and whose last, the same corner a turn on, is at `x = -d`; its height along `u`
/// where `swapped`.
fn stepped(d: f64, swapped: bool) -> NurbsSurface<3> {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};
    let ring = [
        [d, 0.0],
        [1.0 + d, 0.0],
        [0.0, 1.0],
        [-1.0 - d, 0.0],
        [-d, 0.0],
    ];
    let pts = (ring.iter()).flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 1.0]]);
    let round = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let up = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(round, up, Net::new(5, 2, pts.collect()).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    if swapped { net.swapped() } else { net }
}

/// Row `PF9189`: a line through the step a closed net makes at its cut meets it nowhere, however
/// small the step is. Where the two sides lie over each other instead it meets each once, and a
/// root names one of them; where the ends meet there is one, over the cut.
#[test]
fn a_line_through_the_step_at_a_cut_has_no_root() {
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let line = Curve::Line(line);
    for swapped in [false, true] {
        for turn in [0.0, 4.0, -8.0] {
            let cut = 4.0 + turn;
            let root = |d: f64, u: f64| {
                let uv = if swapped {
                    Point2::new(0.0, u)
                } else {
                    Point2::new(u, 0.0)
                };
                let r = net_root(&line, &stepped(d, swapped), 0.0, uv)?;
                let on = if swapped {
                    r.uv_box.y_interval()
                } else {
                    r.uv_box.x_interval()
                };
                assert!(r.t_box.min() <= 0.0 && 0.0 <= r.t_box.max());
                Some([on.min(), on.max()])
            };
            for u in [cut, cut - 1e-4, cut + 1e-4, cut - 1e-10, cut + 1e-10] {
                let what = format!("{swapped} {cut} {u}");
                assert_eq!(root(1e-10, u), None, "{what}");
                let [lo, hi] = root(0.0, u).unwrap();
                assert!(lo <= cut && cut <= hi, "{what}: {lo} {hi}");
                if let Some([lo, hi]) = root(-1e-10, u) {
                    let holds = |x: f64| lo - 1e-14 <= x && x <= hi + 1e-14;
                    assert!(hi < cut || cut < lo, "{what}: {lo} {hi}");
                    assert!(
                        holds(cut - 1e-10) != holds(cut + 1e-10),
                        "{what}: {lo} {hi}"
                    );
                }
            }
            // started on a side, the root on it is proved
            for u in [cut - 1e-10, cut + 1e-10] {
                assert!(root(-1e-10, u).is_some(), "{swapped} {cut} {u}");
            }
        }
    }
}
