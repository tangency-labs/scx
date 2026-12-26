// Written for solidcorex. Apache-2.0.
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::frame::Sense;
use scx_surface::{Cylinder, Plane};

use super::*;
use crate::join::{Join, Offset, offset_unsaid};

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::from_axes(Point3::from_array(o), x, z).unwrap()
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    with(|cx| scx_make::block(&frame(lo, Vec3::Z, Vec3::X), size, cx))
        .unwrap()
        .body
}

/// A pin along z.
fn pin(o: [f64; 3], r: f64, h: f64) -> Brep {
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    with(|cx| scx_make::cylinder(&frame(o, Vec3::Z, Vec3::X), r, h, cx))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The face of `b` on a plane whose normal is along `n`, at height `h` along it.
fn flat(b: &Brep, n: Vec3, h: f64) -> Face<'_> {
    let on = |f: &Face<'_>| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let f = p.frame();
        f.z().as_vec().cross(n).length() < 1e-9
            && ((f.origin() - Point3::new(0., 0., 0.)).dot(n) - h).abs() < 1e-9
    };
    b.faces().find(on).unwrap()
}

/// Review 1323F: a plane, and a cylinder's axis, whose stored origins are 4.4e12 away. By plain arithmetic
/// the unit square whose corner lies on the plane reads 0.00049 clear of it; it is not, and nor is the pin shown to be.
#[test]
fn a_far_origin_shows_no_touching_square_clear() {
    let far = 4_398_046_511_104_f64;
    let (z, x) = (Vec3::new(0.6, 0.8, 0.), Vec3::new(0.8, -0.6, 0.));
    let p = [-0.75, 0.562_194_824_218_75, 0.];
    let plane = Plane::new(frame([far, -0.75 * far, 0.], z, x));
    let plain = |q: [f64; 3]| (Point3::from_array(q) - plane.frame().origin()).dot(z);
    assert!(plain(p) < -4e-4, "{}", plain(p));
    let surface = Surface::Plane(plane);
    let square = |by: f64| {
        let [a, b] = [p[0] - by * z.x, p[1] - by * z.y];
        block([a - 1., b - 1., -1.], [a, b, 0.])
    };
    let top = |b: &Brep| {
        let f = flat(b, Vec3::Z, 0.);
        largest(f, false, past(&surface).unwrap()).unwrap()
    };
    assert!(top(&square(0.)) >= 4.16e-17);
    // a tenth away it is clear, and is shown to be
    let clear = top(&square(0.1));
    assert!((-0.1 - 1e-2..-0.09).contains(&clear), "{clear}");

    // the wall of radius 5 about an axis along z, x: the square's corner on it, its centre beyond
    let wall = |o: Point3| {
        let f = Frame::from_axes(o, z, x).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(5.), Sense::Forward).unwrap())
    };
    // the corner is 5 along z from the axis
    let from = plane.frame().origin() - z * 5.;
    let far = largest(
        flat(&square(0.), Vec3::Z, 0.),
        false,
        past(&wall(from)).unwrap(),
    );
    assert!(far.unwrap() >= 0.);
    let far = largest(
        flat(&square(0.1), Vec3::Z, 0.),
        false,
        past(&wall(from)).unwrap(),
    );
    assert!((-0.1 - 1e-2..-0.09).contains(&far.unwrap()), "{far:?}");
}

/// Whether the top of `made`, touched over `over` in x (y 0 to 2) by a block on it, is covered by the top of `body` it was.
fn kept(body: &Brep, made: &Brep, over: [f64; 2], at: [f64; 3]) -> bool {
    let on = block([over[0], 0., 0.], [over[1], 2., 1.]);
    let was = flat(body, Vec3::Z, 0.);
    let now = Now {
        made,
        face: flat(made, Vec3::Z, 0.),
        other: flat(&on, Vec3::Z, 0.),
        at: Point3::from_array(at),
        allowed: 2e-5,
    };
    let mut budget = Budget::unlimited();
    let covered = now.covered(body, was, &mut budget, &Stop::new()).unwrap();
    // the same with what it took, and no less
    let mut same = Budget::new(budget.used());
    assert_eq!(now.covered(body, was, &mut same, &Stop::new()), Ok(covered));
    let mut short = Budget::new(budget.used() - 1);
    let end = now.covered(body, was, &mut short, &Stop::new());
    assert_eq!(end, Err(OffsetError::Exhausted));
    covered
}

/// Review 1323F: a bite out of the middle of a touch, straight or round, whose places all lie on the strips either side of
/// it. Gone, the touch is longer. Made anew it is shorter. Away from the touch either is
/// nothing to it.
#[test]
fn a_bite_closed_makes_a_touch_longer() {
    let whole = block([0., 0., -5.], [20., 6., 0.]);
    let straight = cut(&whole, &block([8., -1., -6.], [12., 4., 1.]));
    let round = cut(&whole, &pin([10., 0., -6.], 1.5, 8.));
    let hole = cut(&whole, &pin([10., 1., -6.], 0.5, 8.));
    let (long, at) = ([1., 19.], [2., 1., 0.]);
    for (name, bitten) in [("straight", &straight), ("round", &round), ("hole", &hole)] {
        assert!(!kept(bitten, &whole, long, at), "{name} closed");
        assert!(kept(&whole, bitten, long, at), "{name} anew");
        assert!(kept(bitten, bitten, long, at), "{name} as it was");
        for (a, b) in [(bitten, &whole), (&whole, bitten)] {
            assert!(kept(a, b, [1., 6.], at), "{name}, away from the touch");
        }
    }
    // a smaller bite, and a larger
    let less = cut(&whole, &block([8., -1., -6.], [12., 1., 1.]));
    assert!(!kept(&straight, &less, long, at));
    assert!(kept(&less, &straight, long, at));
    // an end that goes, and one that comes
    let short = block([0., 0., -5.], [15., 6., 0.]);
    assert!(kept(&whole, &short, long, at));
    assert!(!kept(&short, &whole, long, at));
    assert!(kept(&short, &whole, [1., 14.], at));
}

/// One balance over the touches, their ends, what was there, and the search after the two corners are joined: what the first of
/// these takes leaves nothing for the last. A stop is a stop.
#[test]
fn a_joined_corner_is_checked_on_one_balance() {
    let stock = block([0.; 3], [33., 27., 9.]);
    let hollow = block([4.; 3], [6., 8., 5.]);
    let body = cut(&cut(&stock, &hollow), &block([7., -5., 5.], [11., 4., 20.]));
    let side = flat_at(&body, 6.);
    let made =
        with(|cx| offset_unsaid(&body, &[(side, Length::from_mm(-1.))], Join::Extend, cx).unwrap());
    let run = |(body, made): (&Brep, &Done<Offset>), limit: u64, stop: &Stop| {
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let done = apart(body, made.clone(), &mut cx);
        let done = done.map(|d| (d.body.vertices().count(), d.report));
        (done, scratch.charged())
    };
    // the hollow's far side, the touch the part came with: all that was said stays, and the work is added
    let far = flat_at(&made.body, 4.);
    let on = with(|cx| {
        offset_unsaid(
            &made.body,
            &[(far, Length::from_mm(-0.5))],
            Join::Extend,
            cx,
        )
        .unwrap()
    });
    let (done, spent) = run((&made.body, &on), u64::MAX, &Stop::new());
    assert!(spent > 0);
    assert_eq!(done, Ok((24, on.report.clone().plus_work(spent))));
    let of = (&body, &made);
    let (done, spent) = run(of, u64::MAX, &Stop::new());
    assert_eq!(done.map(|d| d.0), Ok(23));
    let mut first = Budget::unlimited();
    let new = new_touches(&body, &made, &mut first, &Stop::new());
    assert!(!new.unwrap().0.is_empty());
    let first = first.used();
    assert!(first < spent, "{first} of {spent}");
    for limit in [first + (spent - first) / 2, first, 1] {
        let (done, used) = run(of, limit, &Stop::new());
        assert_eq!(done, Err(OffsetError::Exhausted), "{limit} of {spent}");
        assert!(used > 0);
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(of, u64::MAX, &stop).0, Err(OffsetError::Stopped));
}

/// The hollow's side at `x`.
fn flat_at(b: &Brep, x: f64) -> FaceId {
    flat(b, Vec3::X, x).id()
}
