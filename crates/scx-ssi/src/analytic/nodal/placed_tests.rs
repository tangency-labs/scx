// Written for solidcorex. Apache-2.0.
//! The nodal pairs turned in space and far out (rows PF9843, PF9839): what each curve states is
//! held against both surfaces, and a pair a real distance off its class is not read as nodal.

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Sphere, Surface};

use crate::analytic::{
    Beyond, Intersection, IntersectionCurve, Places, Rims, ThinLens, asks_capture, intersect,
    intersect_lens, touch_in_a_corner, touches_as_placed,
};

type Face = (Surface, Extent2d);

/// A part of a cylinder: its angles and its heights.
type Part = [[f64; 2]; 2];

/// A place turned by a 3-4-5 and a 5-12-13 angle, `far` along each axis.
fn place(far: f64) -> Frame {
    Frame::from_axes(
        Point3::new(far, -0.7 * far, 0.3 * far),
        Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
        Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
    )
    .unwrap()
}

/// The frame at `o` with the axis `z` and reference `x` of `at`.
fn frame(at: &Frame, [ox, oy, oz]: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    let o = at.to_world(Point3::new(ox, oy, oz));
    Frame::new(o, at.dir_to_world(z), at.dir_to_world(x)).unwrap()
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn over(lo: Point2, hi: Point2) -> Extent2d {
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap()
}

fn ball(f: Frame, r: f64) -> Face {
    let s = Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let at = |u, v| s.from_step(Point2::new(u, v));
    let e = over(at(0.0, -0.25 * TAU), at(TAU, 0.25 * TAU));
    (Surface::Sphere(s), e)
}

fn post(f: Frame, r: f64, h: f64) -> Face {
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let at = |u, v| c.from_step(Point2::new(u, v));
    let e = over(at(0.0, -h), at(TAU, h));
    (Surface::Cylinder(c), e)
}

fn solve(a: &Face, b: &Face) -> Closed<Intersection> {
    // A Boolean's capture distance at this tolerance, where no two vertices are near each other.
    let capture = Length::from_mm(0.01);
    asked(a, b, Places::Rounded { capture }, 0.0)
}

/// The pair asked for with `places`, each face recorded as `acc` near its surface.
fn asked(a: &Face, b: &Face, places: Places, acc: f64) -> Closed<Intersection> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (rims, beyond) = (Rims::default(), Beyond::default());
    let lens = ThinLens::Touch;
    intersect_lens(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        [Accuracy::new(Length::from_mm(acc)).unwrap(); 2],
        res,
        rims,
        lens,
        places,
        beyond,
    )
}

/// How far `p` stands from the wall or the ball.
fn off(s: &Surface, p: Point3) -> f64 {
    match s {
        Surface::Sphere(b) => (p.distance(b.frame().origin()) - b.radius().mm()).abs(),
        Surface::Cylinder(c) => {
            let across = (p - c.frame().origin()).cross(*c.frame().z());
            (across.length() - c.radius().mm()).abs()
        }
        _ => panic!("neither"),
    }
}

/// The curves through one node or two of a pair read as its class, each within what it states of
/// both surfaces (`slack` is this test's own rounding).
fn held(got: &Closed<Intersection>, [a, b]: [&Face; 2], nodes: usize, slack: f64, what: &str) {
    let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
        panic!("{what}: {got:?}");
    };
    assert_eq!(points.len(), nodes, "{what}: {points:?}");
    for c in curves {
        let IntersectionCurve {
            near, on_surfaces, ..
        } = c;
        let stated = on_surfaces.map_or(near.mm(), |d| d.mm().min(near.mm()));
        for i in 0..=500 {
            let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 500.0;
            let p = c.curve.point(t);
            let d = off(&a.0, p).max(off(&b.0, p));
            assert!(d <= stated + slack, "{what}: {d} past {stated} at {t}");
        }
    }
}

/// A ball and a post that touches it inside, built on the class and stored where it stands: one
/// node and two lobes at every place, both orders, and so for one off the class by a gap its walls
/// are proved to touch at, wherever it stands. Past that, up to twice the tolerance, there is no node
/// and the walls meet in the curves of `ball_post`, or the pair is the general path's where those
/// would turn too tightly beside the touch; farther off it is always the general path's.
#[test]
fn a_ball_and_its_post_turned_and_far_out_meet_in_the_node() {
    for (big, r) in [
        (10.0, 5.0),
        (10.0, 9.0),
        (10.0, 2.0),
        (100.0, 50.0),
        (1.0, 0.5),
    ] {
        for far in [0.0, 1e3, 1e5] {
            let at = place(far);
            let sphere = ball(frame(&at, [0.0; 3], Z, X), big);
            let slack = 2.0 * rounding_of_copies(far + big).mm();
            let post_at = |gap: f64| {
                let axis = frame(&at, [big - r + gap, 0.0, 0.0], Z, X);
                post(axis, r, 1.5 * big)
            };
            let on = post_at(0.0);
            let what = format!("{big} {r} at {far}");
            held(&solve(&sphere, &on), [&sphere, &on], 1, slack, &what);
            held(&solve(&on, &sphere), [&on, &sphere], 1, slack, &what);
            for gap in [2e-10, -2e-10] {
                let near = post_at(gap);
                let what = format!("{what}, {gap} off");
                held(&solve(&sphere, &near), [&sphere, &near], 1, slack, &what);
            }
            for gap in [1e-8, -1e-8, 1e-6, -1e-6, 1e-3, -1e-3] {
                let beside = post_at(gap);
                let got = solve(&sphere, &beside);
                let what = format!("{what}, {gap} off");
                let general = matches!(got, Closed::General);
                assert!(general || gap.abs() < 1e-5, "{what}: {got:?}");
                assert!(!general || gap.abs() != 1e-6 || r != 0.5 * big, "{what}");
                if !general {
                    held(&got, [&sphere, &beside], 0, slack, &what);
                }
            }
        }
    }
}

/// A patch of a ball and one of a post `1e5` up z, `3e-10` off their touch either way, both from
/// `2e-4` to `8e-4` above it: the walls cross all along both, and nowhere farther than the tolerance from each
/// other. A cut gets that crossing, along the lobe, and not only the touch, which neither patch
/// holds. Truth: at the height `z` over the touch the walls cross at `y^2 = u (10 - u)`, `u = (z^2 + g (20 + g)) /
/// (2 (5 + g))`.
#[test]
fn a_crossing_beside_the_touch_is_given_where_neither_patch_holds_it() {
    let (lo, hi, up) = (2e-4, 8e-4, 1e5);
    for gap in [3e-10, -3e-10] {
        let q = 5.0 + gap;
        let truth = |z: f64| {
            let u = (z * z + gap * (20.0 + gap)) / (2.0 * q);
            (u * (10.0 - u)).sqrt()
        };
        let y = truth(lo);
        let world = Frame::new(Point3::new(0.0, 0.0, up), Z, X).unwrap();
        let s = Sphere::new(world, Length::from_mm(10.0), Sense::Forward).unwrap();
        let axis = Frame::new(Point3::new(q, 0.0, up), Z, X).unwrap();
        let c = Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap();
        let lat = |z: f64| fmath::asin(z / 10.0);
        let ball = over(
            s.from_step(Point2::new(fmath::asin(y / 10.0), lat(lo))),
            s.from_step(Point2::new(0.01, lat(hi))),
        );
        let wall = over(
            c.from_step(Point2::new(fmath::asin(y / 5.0), lo)),
            c.from_step(Point2::new(0.01, hi)),
        );
        let (ball, wall) = ((Surface::Sphere(s), ball), (Surface::Cylinder(c), wall));
        for (a, b) in [(&ball, &wall), (&wall, &ball)] {
            let got = solve(a, b);
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{gap}: {got:?}");
            };
            assert_eq!(curves.len(), 1, "{gap}: {curves:?}");
            let c = &curves[0];
            let [p, q] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
            // From the patches' lower corner, but for what the lobe is off the crossing there.
            let (low, high) = (p.z.min(q.z) - up, p.z.max(q.z) - up);
            assert!(low <= lo + 3e-5 && high >= hi - 1e-8, "{gap}: {low} {high}");
            let m = c.curve.point(0.5 * (c.span.min() + c.span.max()));
            assert!((m.y - truth(m.z - up)).abs() <= 2e-5, "{gap}: {m:?}");
        }
    }
}

/// Two bars of one radius whose axes cross, stored where they stand: two nodes, cut there into
/// four halves of ellipses or more, at each angle. Axes a real distance apart are not read so.
#[test]
fn equal_bars_turned_and_far_out_meet_in_two_nodes() {
    for r in [0.5, 5.0, 50.0] {
        for far in [0.0, 1e3, 1e5] {
            let at = place(far);
            let slack = 2.0 * rounding_of_copies(far + 4.0 * r).mm();
            let one = post(frame(&at, [0.0; 3], Z, X), r, 4.0 * r);
            for axis in [X, Vec3::new(0.8, 0.0, 0.6)] {
                let bar = |apart: f64| post(frame(&at, [0.0, apart, 0.0], axis, Y), r, 4.0 * r);
                let two = bar(0.0);
                let what = format!("{r} at {far}, {axis:?}");
                held(&solve(&one, &two), [&one, &two], 2, slack, &what);
                let got = solve(&one, &bar(1e-6 * r));
                let nodes = got.as_solved().map(|i| match i {
                    Intersection::Pieces { points, .. } => points.len(),
                    _ => usize::MAX,
                });
                assert!(nodes.is_none_or(|n| n == 0), "{what}, apart: {got:?}");
            }
        }
    }
}

/// Pairs off their class, the ball's by `2e-10` and the cylinders' by `1.5e-11`, a gap along x that
/// the stored numbers hold: `1e5` up z it is within the coordinates' rounding, and the curves
/// state their distance from the two surfaces ALONE (`on_surfaces` as large as `near`, which a
/// Boolean records as `Claim::CurveOnSurfaces`), no less than the gap. At the origin the ball and
/// the post are read so still, as their walls are proved to touch; the cylinders are not. No
/// answer changes where a cylinder's stored origin is `1e5` along its own axis.
#[test]
fn a_gap_within_the_rounding_of_the_place_states_the_surfaces_alone() {
    let (gap, slight) = (2e-10, 1.5e-11);
    let up = |x: f64, high: f64, z: Vec3, r: f64| {
        post(
            Frame::new(Point3::new(x, 0.0, high), z, X).unwrap(),
            r,
            20.0,
        )
    };
    let pairs = |high: f64| {
        let sphere = ball(Frame::new(Point3::new(0.0, 0.0, high), Z, X).unwrap(), 10.0);
        [
            ("ball and post", sphere, up(5.0 + gap, high, Z, 5.0), 1),
            (
                "tee",
                up(0.0, high, Z, 5.0),
                up(2.0 + slight, high, Y, 3.0),
                1,
            ),
            ("bars", up(0.0, high, Z, 5.0), up(slight, high, Y, 5.0), 2),
        ]
    };
    let rounded = rounding_of_copies(1e5 + 40.0).mm();
    // What the gap opens the branches by, at least, which is not what is stated: the gap is, with
    // the rounding of the curve's construction.
    for (what, a, b, nodes) in pairs(1e5) {
        let gap = if what == "ball and post" { gap } else { slight };
        let opening = (2.0 * 5.0 * gap).sqrt();
        for (a, b) in [(&a, &b), (&b, &a)] {
            let got = solve(a, b);
            held(&got, [a, b], nodes, 2.0 * rounded, what);
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{what}: {got:?}");
            };
            assert!(!curves.is_empty(), "{what}");
            for c in curves {
                assert_eq!(c.on_surfaces, Some(c.near), "{what}");
                assert!(
                    c.near.mm() >= 0.99 * gap && c.near.mm() <= 0.01 * opening,
                    "{what}: {:?}",
                    c.near
                );
            }
        }
    }
    // A caller that asks where the walls meet is not given the touch.
    for (what, a, b, _) in pairs(1e5) {
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let got = intersect(&a.0, &a.1, &b.0, &b.1, [Accuracy::ZERO; 2], res);
        if let Some(Intersection::Pieces { curves, points }) = got.as_solved() {
            assert!(points.is_empty(), "{what} as stored: {points:?}");
            assert!(
                curves.iter().all(|c| c.on_surfaces.is_none()),
                "{what} as stored"
            );
        }
    }
    for (what, a, b, _) in pairs(0.0) {
        let got = solve(&a, &b);
        let nodes = match got.as_solved() {
            Some(Intersection::Pieces { points, .. }) => points.len(),
            _ => 0,
        };
        let want = usize::from(what == "ball and post");
        assert_eq!(nodes, want, "{what} at the origin: {got:?}");
    }
    let slid = |f: &Face| match &f.0 {
        Surface::Cylinder(c) => {
            let (at, z) = (c.frame(), c.frame().z().as_vec());
            let moved = Frame::new(at.origin() + z * 1e5, z, at.x().as_vec()).unwrap();
            let moved = Cylinder::new(moved, c.radius(), Sense::Forward).unwrap();
            let on = |u, v| moved.from_step(Point2::new(u, v - 1e5));
            (
                Surface::Cylinder(moved),
                over(on(0.0, -20.0), on(TAU, 20.0)),
            )
        }
        _ => f.clone(),
    };
    let nodes = |a: &Face, b: &Face| match solve(a, b).as_solved() {
        Some(Intersection::Pieces { points, .. }) => points.len(),
        _ => 0,
    };
    for high in [0.0, 1e5] {
        for (what, a, b, touch) in pairs(high) {
            let read = high > 0.0 || what == "ball and post";
            let want = if read { touch } else { 0 };
            for (a1, b1) in [
                (slid(&a), b.clone()),
                (a.clone(), slid(&b)),
                (slid(&a), slid(&b)),
            ] {
                assert_eq!(nodes(&a1, &b1), want, "{what} at {high}, an origin moved");
            }
        }
    }
}

/// Equal bars `1e5` out whose axes stand apart by `1.5e-11` times the sine and lean by a sine of 0.001 to 1 either way,
/// with a seam of the one or the other beside the node. The ruling `y` beside it crosses the ellipses
/// at `(+-1 - cos) y / sin` along it: two nodes where both places are the node within the
/// tolerance, and the pair's own two branches where one is not, however near the ruling passes.
#[test]
fn a_seam_beside_a_shallow_node_is_on_it_only_where_it_crosses_the_ellipses_there() {
    let (r, high) = (5.0, 1e5);
    let nodes = |a: &Face, b: &Face| match solve(a, b).as_solved() {
        Some(Intersection::Pieces { points, .. }) => points.len(),
        _ => 0,
    };
    for s in [0.001_f64, -0.001, 0.04, -0.04, 0.1, -0.1, 1.0] {
        let c = (1.0 - s * s).sqrt();
        // where the farther crossing is the tolerance off the node, the chord across included
        let edge = 1e-5 / fmath::hypot((1.0 + c) / s, 1.0);
        for (y, on) in [
            (0.0, true),
            (0.95 * edge, true),
            (1.05 * edge, false),
            (8e-6, false),
            (1.1e-5, false),
        ] {
            for y in [y, -y] {
                let x = (r * r - y * y).sqrt();
                for of_the_first in [true, false] {
                    let (ya, yb) = if of_the_first { (y, 0.0) } else { (0.0, y) };
                    let xa = if of_the_first { x } else { r };
                    let xb = if of_the_first { r } else { x };
                    let up = Frame::new(Point3::new(0.0, 0.0, high), Z, Vec3::new(xa, ya, 0.0));
                    let leaning = Frame::new(
                        Point3::new(1.5e-11 * s.abs(), 0.0, high),
                        Vec3::new(0.0, -s, c),
                        Vec3::new(xb, yb * c, yb * s),
                    );
                    let a = post(up.unwrap(), r, 20.0);
                    let b = post(leaning.unwrap(), r, 20.0);
                    // a lean this shallow is left to the two branches (`Pair::stored`)
                    let want = if on && s.abs() > 0.01 { 2 } else { 0 };
                    let what = format!("sine {s}, seam {y:e} of the first {of_the_first}");
                    assert_eq!(nodes(&a, &b), want, "{what}");
                    assert_eq!(nodes(&b, &a), want, "{what}, the other way");
                }
            }
        }
    }
}

/// The tangent tee: a rod of 3 inside a bar of 5, touching it.
#[test]
fn a_tee_turned_and_far_out_meets_in_the_node() {
    for far in [0.0, 1e3, 1e5] {
        let at = place(far);
        let slack = 2.0 * rounding_of_copies(far + 20.0).mm();
        let bar = post(frame(&at, [0.0; 3], Z, X), 5.0, 20.0);
        for axis in [Y, Vec3::new(0.0, 0.8, 0.6)] {
            let rod = |gap: f64| post(frame(&at, [2.0 + gap, 0.0, 0.0], axis, X), 3.0, 20.0);
            let on = rod(0.0);
            let what = format!("at {far}, {axis:?}");
            held(&solve(&bar, &on), [&bar, &on], 1, slack, &what);
            held(&solve(&on, &bar), [&on, &bar], 1, slack, &what);
            for gap in [1e-8, -1e-8, 1e-5, -1e-5] {
                let got = solve(&bar, &rod(gap));
                assert!(matches!(got, Closed::General), "{what}, {gap} off: {got:?}");
            }
        }
    }
}

/// A ball of 100 and a post of 50, a gap within the rounding of the ball's radius: no caller but one
/// that asks for the touch is told a section farther off than half the document's tolerance, the
/// check and a cut alike, however coarse the faces are recorded. At `3e-13` the true section opens by
/// `sqrt(2 R g - g^2)`, 7.7e-6 and more; about `1.25e-13` it passes 5e-6.
#[test]
fn the_faces_accuracy_does_not_raise_what_is_stated_of_a_near_touch() {
    let at = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
    let one = ball(frame(&at, [0.0; 3], Z, X), 100.0);
    let (mut told, mut not) = (0, 0);
    // Places near 50 are 2^-47, 7.1e-15, apart.
    let steps = (1..=24).map(|k| f64::from(k) * f64::EPSILON * 32.0);
    for gap in steps.chain([3e-13]).flat_map(|g| [g, -g]) {
        let two = post(frame(&at, [50.0 + gap, 0.0, 0.0], Z, X), 50.0, 150.0);
        let g = (50.0 + gap) - 50.0;
        let opening = (200.0 * g.abs() - g * g).sqrt();
        for places in [Places::Stated, Places::AsStored] {
            let mut first = None;
            for acc in [0.0, 1e-6, 2e-5] {
                let what = format!("{gap} {places:?} {acc}");
                let got = asked(&one, &two, places, acc);
                let near = match got.as_solved() {
                    Some(Intersection::Pieces { curves, .. }) => {
                        Some(curves.iter().map(|k| k.near.mm()).fold(0.0, f64::max))
                    }
                    Some(_) => panic!("{what}: {got:?}"),
                    None => None,
                };
                assert!(
                    near.is_none_or(|d| opening <= d && d <= 0.5e-5),
                    "{what}: {near:?} for {opening}"
                );
                assert!(near.is_none() || opening <= 0.5e-5, "{what}");
                let told_first = *first.get_or_insert_with(|| near.is_some());
                assert_eq!(told_first, near.is_some(), "{what}");
                if near.is_some() {
                    told += 1;
                } else {
                    not += 1;
                }
            }
        }
    }
    assert!(told > 60 && not > 60, "{told} {not}");
}

/// `2e-5` off touching either way, a ball and a post are the general path's at the document's
/// tolerance of `1e-5`, and between faces recorded at `2e-5` they meet in the curves of `ball_post`,
/// each within what it states of both walls and with no node.
#[test]
fn a_gap_of_twice_the_tolerance_is_answered_by_the_tolerance_it_is_asked_at() {
    let at = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
    let one = ball(frame(&at, [0.0; 3], Z, X), 10.0);
    for gap in [2e-5, -2e-5] {
        let two = post(frame(&at, [5.0 + gap, 0.0, 0.0], Z, X), 5.0, 15.0);
        for (places, how) in [(Places::AsStored, "as stored"), (Places::Stated, "stated")] {
            let what = format!("{gap} {how}");
            let fine = asked(&one, &two, places, 0.0);
            assert!(matches!(fine, Closed::General), "{what}: {fine:?}");
            let coarse = asked(&one, &two, places, 2e-5);
            let slack = 2.0 * rounding_of_copies(10.0).mm();
            held(&coarse, [&one, &two], 0, slack, &what);
        }
    }
}

/// What the check is told ([`Places::Stated`]): the touch's curves with a distance that holds the
/// whole section, only where that is within half the document's tolerance (1e-5 here). Past it, a gap past the
/// tolerance among them, nothing is said. A cut, which asks as stored, gets nothing at any of these
/// gaps. Truth: at the angle `psi` about the post the walls meet at `y = r sin psi`, `x = d + r cos psi`
/// and `z^2 = R^2 - x^2 - y^2`, `d` the axis's distance.
#[test]
fn a_caller_that_only_asks_is_told_a_section_proved_near_the_touch() {
    let at = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
    for (big, gap, told) in [
        (10.0_f64, 1e-13, true),
        (10.0, -1e-13, true),
        (10.0, 1e-12, true),
        (10.0, -1e-12, true),
        (1.0, 1e-11, true),
        (10.0, 2e-12, false),
        (10.0, -2e-12, false),
        (10.0, 8e-12, false),
        (10.0, -8e-12, false),
        (10.0, 5e-5, false),
        (10.0, -5e-5, false),
    ] {
        let (r, what) = (big / 2.0, format!("{big} {gap}"));
        let d = r + gap;
        let one = ball(frame(&at, [0.0; 3], Z, X), big);
        let two = post(frame(&at, [d, 0.0, 0.0], Z, X), r, 1.5 * big);
        let stored = asked(&one, &two, Places::AsStored, 0.0);
        assert!(matches!(stored, Closed::General), "{what}: {stored:?}");
        // Faces recorded coarser than the document's tolerance get no more.
        let coarse = asked(&one, &two, Places::Stated, 2e-5);
        assert!(
            told || matches!(coarse, Closed::General),
            "{what}: {coarse:?}"
        );
        let got = asked(&one, &two, Places::Stated, 0.0);
        if !told {
            assert!(matches!(got, Closed::General), "{what}: {got:?}");
            continue;
        }
        let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
            panic!("{what}: {got:?}");
        };
        let near = curves.iter().map(|k| k.near.mm()).fold(0.0, f64::max);
        assert!(near <= 0.5e-5, "{what}: {near}");
        assert!(curves.iter().all(|k| k.on_surfaces.is_none()), "{what}");
        let n = 40_000;
        let line: Vec<Point3> = curves
            .iter()
            .flat_map(|k| {
                let (t0, t1) = (k.span.min(), k.span.max());
                (0..=n).map(move |i| k.curve.point(t0 + (t1 - t0) * f64::from(i) / f64::from(n)))
            })
            .collect();
        // Half the samples' spacing along the curve, and the chord's sag in it.
        let step = line
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .filter(|&l| l < 0.01 * big)
            .fold(0.0, f64::max);
        for psi in [0.0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-3, 0.3, 1.0, 2.0, 3.0] {
            let (sin, cos) = fmath::sin_cos(psi);
            let (x, y) = (d + r * cos, r * sin);
            let z2 = big * big - y * y - x * x;
            if z2 < 0.0 {
                continue;
            }
            let p = Point3::new(x, y, z2.sqrt());
            let off = line
                .windows(2)
                .filter(|w| w[0].distance(w[1]) <= step)
                .map(|w| {
                    let ab = w[1] - w[0];
                    let t = ((p - w[0]).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
                    p.distance(w[0] + ab * if t.is_finite() { t } else { 0.0 })
                })
                .fold(f64::INFINITY, f64::min);
            assert!(
                off <= near + step * step / r,
                "{what}: {off} past {near} at {psi}"
            );
        }
    }
}

/// Bars of 250 that lean by a sine of 0.04, `1e5` up, a seam `1.9e-7` beside a node: read as touching
/// only where the seam's farther crossing with the other wall as stored is within the caller's
/// capture distance of the node. Truth, on `y'^2 = y^2 + d (2 x - d)`: it is `(|y'| + c y) / s` along
/// the seam, which is the branches' own way there and the seam's offset together.
#[test]
fn a_seam_on_a_node_is_crossed_within_the_callers_capture() {
    let (r, high, s, y) = (250.0_f64, 1e5, 0.04_f64, 1.9e-7_f64);
    let (c, x) = ((1.0 - s * s).sqrt(), (r * r - y * y).sqrt());
    for (parts, capture, crossing) in [
        (0.009_990, 0.01, 0.009_994_747),
        (0.009_998, 0.01, 0.010_002_747),
        (0.010_002, 0.01, 0.010_006_747),
        // The caller's own, where two vertices of a body are near each other.
        (0.005, 0.005, 0.005_004_747),
        (0.004_990, 0.005, 0.004_994_747),
        (0.009_990, 0.005, 0.009_994_747),
    ] {
        let d = (parts * s) * (parts * s) / (2.0 * r);
        let far = ((y * y + d * (2.0 * x - d)).sqrt() + c * y) / s;
        assert!((far - crossing).abs() < 1e-8, "{parts}: {far}");
        let bar = |o: [f64; 3], z: Vec3, x: Vec3| {
            let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
            post(f, r, 20_000.0)
        };
        let one = bar([0.0, 0.0, high], Z, Vec3::new(x, y, 0.0));
        let two = bar([d, 0.0, high], Vec3::new(0.0, -s, c), X);
        for (a, b, order) in [(&one, &two, "one, two"), (&two, &one, "two, one")] {
            let places = Places::Rounded {
                capture: Length::from_mm(capture),
            };
            let got = asked(a, b, places, 0.0);
            let nodes = got.as_solved().map_or(0, |i| match i {
                Intersection::Pieces { points, .. } => points.len(),
                _ => usize::MAX,
            });
            let want = if crossing <= capture { 2 } else { 0 };
            assert_eq!(nodes, want, "{parts} of {capture}, {order}: {got:?}");
        }
    }
}

/// Only bars of one radius a rounding apart, which open past the tolerance, are asked for the caller's
/// capture distance: not a tee, not bars a real gap apart, nor bars that meet exactly, nor a ball.
#[test]
fn the_capture_is_asked_for_only_where_it_can_decide() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let asks = |a: &Face, b: &Face| {
        let one = asks_capture(&a.0, &a.1, &b.0, &b.1, [Accuracy::ZERO; 2], res);
        let two = asks_capture(&b.0, &b.1, &a.0, &a.1, [Accuracy::ZERO; 2], res);
        assert_eq!(one, two);
        one
    };
    let bar = |high: f64, off: f64, axis: Vec3, r: f64| {
        let f = Frame::new(Point3::new(off, 0.0, high), axis, X).unwrap();
        post(f, r, 20.0)
    };
    let (far, near) = (bar(1e5, 0.0, Z, 5.0), bar(0.0, 0.0, Z, 5.0));
    assert!(asks(&far, &bar(1e5, 1.5e-11, Y, 5.0)));
    assert!(!asks(&far, &bar(1e5, 2.0, Y, 3.0)));
    assert!(!asks(&far, &bar(1e5, 1e-6, Y, 5.0)));
    assert!(!asks(&near, &bar(0.0, 0.0, Y, 5.0)));
    let f = Frame::new(Point3::new(0.0, 0.0, 1e5), Z, X).unwrap();
    assert!(!asks(&far, &ball(f, 10.0)));
}

/// A part of the cylinder of `r` about `f`'s axis: angles from its x, and lengths along it.
fn rod(f: Frame, r: f64, [[a0, a1], [h0, h1]]: Part) -> Face {
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let at = |u, v| c.from_step(Point2::new(u, v));
    let e = over(at(a0, h0), at(a1, h1));
    (Surface::Cylinder(c), e)
}

/// A post of `big` along `z` at the height `far` along `y`, and a bar of `r` along `x` that stands `gap` past its touch
/// of the post's wall from inside, at the foot `(0, far - big, 0)`. Each is over the part given: angles from `x` and
/// from `y`, and lengths along the axes.
fn tee(
    (far, gap): (f64, f64),
    [big, r]: [f64; 2],
    post_over: [[f64; 2]; 2],
    bar_over: [[f64; 2]; 2],
) -> [Face; 2] {
    let at = |y: f64, z, x| Frame::new(Point3::new(0.0, y, 0.0), z, x).unwrap();
    [
        rod(at(far, Z, X), big, post_over),
        rod(at(far - (big - r) - gap, X, Y), r, bar_over),
    ]
}

/// A bar and a post stored a rounding off their touch may be read as touching by a cut where the touch is a corner
/// of both parts, with one branch of the section or none running from it into both. Not where two do, nor all four,
/// nor where the walls as stored cross too far beside the touch, nor for a gap past the places' rounding, nor where
/// the numbers have the touch.
#[test]
fn a_touch_in_a_corner_is_told_from_one_the_section_runs_through() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    // Paid for only where the section is solved: never for a pair its axes tell.
    let asks = |[a, b]: &[Face; 2]| {
        let told = |a: &Face, b: &Face| {
            let acc = [Accuracy::ZERO; 2];
            let mut paid = 0;
            let pay = || -> Result<(), ()> {
                paid += 1;
                Ok(())
            };
            let walls: [&[_]; 2] = [&[(&a.0, a.1)], &[(&b.0, b.1)]];
            let yes = touch_in_a_corner(walls, acc, res, pay).unwrap().is_some();
            let axes = touches_as_placed((&a.0, &a.1), (&b.0, &b.1), acc, res);
            assert_eq!(paid > 0, axes);
            assert!(axes || !yes);
            let refused = touch_in_a_corner(walls, acc, res, || Err(()));
            assert_eq!(refused, if axes { Err(()) } else { Ok(None) });
            yes
        };
        let one = told(a, b);
        assert_eq!(one, told(b, a));
        one
    };
    let quarter = 0.25 * TAU;
    // The post's wall past the touch; the bar's to one side of its line of contact, and to the other.
    let (past, one_side, other) = (
        [-quarter, 0.0],
        [0.5 * TAU, 0.75 * TAU],
        [quarter, 0.5 * TAU],
    );
    for size in [[8.0, 5.0], [8.0, 7.99]] {
        let l = 3.0 * size[0];
        let (long, back, on) = ([-l, l], [-l, 0.0], [0.0, l]);
        // A unit in the last place of 1e5, either way: no more than 1.6e-5 beside the walls' crossing, and at
        // eight 3.4e-5 or more.
        let last = 1.0 / 68_719_476_736.0;
        for gap in [last, -last] {
            let ask = |post, bar| asks(&tee((1e5, gap), size, post, bar));
            let what = format!("{size:?} {gap:e}");
            assert!(ask([past, long], [one_side, back]), "none: {what}");
            assert!(ask([past, long], [one_side, on]), "one: {what}");
            assert!(ask([past, long], [other, on]), "the other: {what}");
            let both = [quarter, 0.75 * TAU];
            assert!(!ask([past, long], [both, on]), "two: {what}");
            assert!(!ask([[0.0, TAU], long], [[0.0, TAU], long]), "four: {what}");
        }
        let part = |place| asks(&tee(place, size, [past, long], [one_side, back]));
        assert!(!part((1e5, 8.0 * last)), "too far beside it: {size:?}");
        assert!(!part((1e5, -8.0 * last)), "too far beside it: {size:?}");
        assert!(!part((1e5, 1e-6)), "a real gap: {size:?}");
        assert!(!part((0.0, 0.0)), "touching as stored: {size:?}");
    }
}

/// The branches are counted over the whole of either wall: a wall divided through the touch, or a hair beside it,
/// has one branch or none in each pair of its parts, and no pair of them is in a corner. Every pair of the parts is
/// told alike, one that the touch is not on among them, and a face on another cylinder is no part of the wall.
#[test]
fn a_wall_divided_through_a_touch_is_counted_whole() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (quarter, whole) = (0.25 * TAU, [[0.0, TAU], [-20.0, 20.0]]);
    let size = [9.0, 4.0];
    let last = 1.0 / 68_719_476_736.0;
    for gap in [last, -last] {
        let part = |post, bar| tee((1e5, gap), size, post, bar);
        // Whether each pair of the walls' parts is told as in a corner: one answer.
        let told = |posts: &[Part], bars: &[Part], more: &[Face]| {
            let posts: Vec<Face> = (posts.iter()).map(|&p| part(p, whole)[0].clone()).collect();
            let bars: Vec<Face> = (bars.iter()).map(|&p| part(whole, p)[1].clone()).collect();
            // The part asked about first, then the others and `more`.
            let list = |own: &[Face], at: usize| -> Vec<Face> {
                let mut all = own.to_vec();
                all.swap(0, at);
                all.extend(more.iter().cloned());
                all
            };
            let mut said = Vec::new();
            for i in 0..posts.len() {
                for j in 0..bars.len() {
                    let (a, b) = (list(&posts, i), list(&bars, j));
                    let a: Vec<_> = a.iter().map(|(s, e)| (s, *e)).collect();
                    let b: Vec<_> = b.iter().map(|(s, e)| (s, *e)).collect();
                    let acc = [Accuracy::ZERO; 2];
                    for walls in [[&a[..], &b[..]], [&b[..], &a[..]]] {
                        let touch =
                            touch_in_a_corner(walls, acc, res, || Ok::<(), ()>(())).unwrap();
                        if let Some(p) = touch {
                            assert!(p.distance(Point3::new(0.0, 1e5 - 9.0, 0.0)) < 1e-5, "{p:?}");
                        }
                        said.push(touch.is_some());
                    }
                }
            }
            assert!(said.iter().all(|s| Some(s) == said.first()), "{said:?}");
            said.first().copied().unwrap()
        };
        let (past, one_side, other) = (
            [-quarter, 0.0],
            [0.5 * TAU, 0.75 * TAU],
            [quarter, 0.5 * TAU],
        );
        let (back, on) = ([-20.0, 0.0], [0.0, 20.0]);
        let round = [0.0, TAU];
        let halves = |at: f64| [[round, [-20.0, at]], [round, [at, 20.0]]];
        for at in [0.0, 3e-6, -3e-6, 3e-5] {
            assert!(!told(&halves(at), &halves(at), &[]), "{gap:e} at {at:e}");
            assert!(!told(&halves(at), &halves(0.0), &[]), "{gap:e} at {at:e}");
        }
        assert!(!told(&halves(0.0), &[whole], &[]));
        // One quadrant of the bar and the post's wall past the touch, the post divided or not.
        let far = [[past, back], [past, on]];
        assert!(told(&[[past, [-20.0, 20.0]]], &[[one_side, on]], &[]));
        assert!(told(&far, &[[one_side, on]], &[]));
        // Two quadrants of it, each a corner by itself.
        assert!(!told(&far, &[[one_side, on], [other, on]], &[]));
        // Other cylinders' faces are none of the wall's.
        let others = tee((1e5 + 3.0, 0.0), [7.0, 2.0], whole, whole);
        assert!(told(&far, &[[one_side, on]], &others));
    }
}

/// Whether the first of `posts` and the first of `bars` are told as in a corner, with what it paid.
fn told(posts: &[Face], bars: &[Face]) -> (bool, usize) {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let a: Vec<_> = posts.iter().map(|(s, e)| (s, *e)).collect();
    let b: Vec<_> = bars.iter().map(|(s, e)| (s, *e)).collect();
    let mut paid = 0;
    let pay = || -> Result<(), ()> {
        paid += 1;
        Ok(())
    };
    let touch = touch_in_a_corner([&a, &b], [Accuracy::ZERO; 2], res, pay).unwrap();
    (touch.is_some(), paid)
}

/// The one answer of every pair of the parts, each list told from each of its parts, forwards and backwards,
/// and the walls either way round.
fn one_answer(posts: &[Face], bars: &[Face]) -> bool {
    let orders = |all: &[Face]| -> Vec<Vec<Face>> {
        let turned = (0..all.len()).map(|i| {
            let mut v = all.to_vec();
            v.rotate_left(i);
            v
        });
        turned
            .flat_map(|v| {
                let mut back = v.clone();
                back.reverse();
                [v, back]
            })
            .collect()
    };
    let mut said = Vec::new();
    for a in orders(posts) {
        for b in orders(bars) {
            said.extend([told(&a, &b).0, told(&b, &a).0]);
        }
    }
    assert!(said.iter().all(|s| Some(s) == said.first()), "{said:?}");
    said[0]
}

/// Two parts of a post stored some last places apart: one may be near enough its touch with the bar and the other
/// not. Every pair has to be, so the answer is the same whichever part is asked about first, in either list's order.
/// It went by the first pair alone.
#[test]
fn parts_of_a_wall_some_last_places_apart_are_told_alike() {
    let (quarter, last) = (0.25 * TAU, 1.0 / 68_719_476_736.0);
    let past = [-quarter, 0.0];
    let whole = [[0.0, TAU], [-20.0, 20.0]];
    let bar_over = [[0.5 * TAU, 0.75 * TAU], [0.0, 20.0]];
    let [_, bar] = tee((1e5, last), [9.0, 4.0], whole, bar_over);
    let post = |n: f64, h| {
        let f = Frame::new(Point3::new(0.0, 1e5 + n * last, 0.0), Z, X).unwrap();
        rod(f, 9.0, [past, h])
    };
    for (n, corner) in [
        (0.0, true),
        (3.0, false),
        (5.0, false),
        (7.0, false),
        (23.0, false),
    ] {
        let posts = [post(0.0, [-20.0, 0.0]), post(n, [0.0, 20.0])];
        assert_eq!(
            one_answer(&posts, std::slice::from_ref(&bar)),
            corner,
            "{n} last places"
        );
    }
}

/// Both walls divided, and a part of each some last places off the other. A pair may cross up to between three and four
/// last places off its touch here. While each pair is within that there is one node, in every order of the lists and of
/// the walls; and none in any order as soon as one pair is not, though that pair is away from the touch.
#[test]
fn both_walls_in_parts_give_one_node_in_every_order() {
    let last = 1.0 / 68_719_476_736.0;
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (past, one_side) = ([-0.25 * TAU, 0.0], [0.5 * TAU, 0.75 * TAU]);
    for gap in [last, -last] {
        for (j, corner) in [(0.0, true), (1.0, true), (2.0, false), (3.0, false)] {
            // The post's far part and the bar's stand off the touch opposite ways, so the last pair stands farthest.
            let post = |off: f64, h| {
                tee((1e5 + off, gap), [9.0, 4.0], [past, h], [one_side; 2])[0].clone()
            };
            let bar = |off: f64, h| {
                tee((1e5 - off, gap), [9.0, 4.0], [past; 2], [one_side, h])[1].clone()
            };
            let posts = [post(0.0, [-20.0, 4.0]), post(gap, [4.0, 20.0])];
            let bars = [bar(0.0, [0.0, 7.0]), bar(j * gap, [7.0, 20.0])];
            let mut nodes = Vec::new();
            for turned in 0..8 {
                let list = |all: &[Face; 2], back: bool| {
                    let [a, b] = [0, 1].map(|i| all[usize::from(back) ^ i].clone());
                    [a, b]
                };
                let (a, b) = (list(&posts, turned & 1 != 0), list(&bars, turned & 2 != 0));
                let a = a.each_ref().map(|(s, e)| (s, *e));
                let b = b.each_ref().map(|(s, e)| (s, *e));
                let walls: [&[_]; 2] = if turned & 4 != 0 { [&b, &a] } else { [&a, &b] };
                let pay = || Ok::<(), ()>(());
                nodes.extend(touch_in_a_corner(walls, [Accuracy::ZERO; 2], res, pay).unwrap());
            }
            assert_eq!(nodes.len(), if corner { 8 } else { 0 }, "{gap:e}, {j}");
            assert!(nodes.iter().all(|n| Some(n) == nodes.first()), "{nodes:?}");
        }
    }
}

/// Faces that are one cylinder to some of its parts and not to others: along the bar, where the touch stays a touch,
/// a post's three parts stand a step apart each. Within the tolerance from first to last they are one wall. Past it
/// the middle one is of both, and there is no telling, from any of them.
#[test]
fn a_wall_is_the_same_faces_from_each_of_its_parts() {
    let (quarter, last) = (0.25 * TAU, 1.0 / 68_719_476_736.0);
    let past = [-quarter, 0.0];
    let whole = [[0.0, TAU], [-20.0, 20.0]];
    let bar_over = [[0.5 * TAU, 0.75 * TAU], [0.0, 20.0]];
    let [_, bar] = tee((1e5, last), [9.0, 4.0], whole, bar_over);
    for (step, corner) in [(2e-6, true), (4e-6, true), (7e-6, false), (2.5e-5, true)] {
        let posts = [(0.0, [-20.0, -5.0]), (1.0, [-5.0, 5.0]), (2.0, [5.0, 20.0])].map(|(n, h)| {
            let f = Frame::new(Point3::new(n * step, 1e5, 0.0), Z, X).unwrap();
            rod(f, 9.0, [past, h])
        });
        if step > 1e-5 {
            // Three cylinders, told each by itself: the touch is on the middle one's part alone.
            let held = [0, 1, 2].map(|i| {
                let mut own = posts.to_vec();
                own.swap(0, i);
                told(&own, std::slice::from_ref(&bar)).0
            });
            assert_eq!(held, [false, corner, false], "{step:e}");
        } else {
            assert_eq!(
                one_answer(&posts, std::slice::from_ref(&bar)),
                corner,
                "{step:e}"
            );
        }
    }
}

/// What is paid grows with the faces looked at, and with the pairs of the walls' parts alone. A refusal to pay comes
/// out as it is wherever it falls, among the faces that are no part of either wall too.
#[test]
fn a_corner_is_paid_for_face_by_face() {
    let (quarter, last) = (0.25 * TAU, 1.0 / 68_719_476_736.0);
    let over = [[-quarter, 0.0], [-20.0, 20.0]];
    let bar_over = [[0.5 * TAU, 0.75 * TAU], [0.0, 20.0]];
    let count = |n: usize| {
        let [post, bar] = tee((1e5, last), [9.0, 4.0], over, bar_over);
        let (mut posts, mut bars) = (vec![post], vec![bar]);
        for i in 1..n {
            let h = 25.0 + 2.0 * f64::from(u32::try_from(i).unwrap());
            posts.push(tee((1e5, last), [9.0, 4.0], [over[0], [h, h + 1.0]], bar_over)[0].clone());
            bars.push(tee((1e5 + h, last), [9.0, 4.0], over, bar_over)[1].clone());
        }
        let (yes, paid) = told(&posts, &bars);
        assert!(yes, "{n}");
        // The lists' faces three times over, then each post's part with the one bar twice.
        assert_eq!(paid, 3 * 2 * n + 2 * n, "{n}");
        (posts, bars, paid)
    };
    count(64);
    let (posts, bars, paid) = count(16);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let a: Vec<_> = posts.iter().map(|(s, e)| (s, *e)).collect();
    let b: Vec<_> = bars.iter().map(|(s, e)| (s, *e)).collect();
    for grant in 0..=paid {
        let mut left = grant;
        let pay = || {
            left = left.checked_sub(1).ok_or(())?;
            Ok(())
        };
        let got = touch_in_a_corner([&a, &b], [Accuracy::ZERO; 2], res, pay);
        assert_eq!(
            got.map(|t| t.is_some()),
            if grant < paid { Err(()) } else { Ok(true) }
        );
    }
}
