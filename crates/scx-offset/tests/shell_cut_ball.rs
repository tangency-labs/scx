// Written for solidcorex. Apache-2.0.
//! Shells of bodies with sphere faces, read as a union of terms of their faces' sides
//! (`terms`, research 88 PF611; the pin's #23785): the wall makes a hole's side cross a
//! sphere it did not meet. Each volume is held to its slices: at every height the body and
//! the cavity are discs, strips and their overlaps, whose areas are closed forms, integrated
//! here between the heights where a form changes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The frame at `o` about +Z with its x axis (the seam) `turn` radians off +X.
fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &turned(o, 0.0),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    scx_make::cylinder(
        &turned(o, seam),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn ball(o: [f64; 3], r: f64, seam: f64) -> Brep {
    scx_make::sphere(
        &turned(o, seam),
        mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// `body` shelled inward by `w`, checked solid and the same twice over; its volume.
fn shelled(body: &Brep, open: &[FaceId], w: f64) -> Result<f64, String> {
    let run = || with_cx(|cx| shell(body, open, mm(-w), Join::Extend, cx));
    let one = run().map_err(|e| format!("{e:?}"))?.body;
    let two = run().map_err(|e| format!("{e:?}"))?.body;
    assert_eq!(format!("{one:?}"), format!("{two:?}"), "not deterministic");
    match with_cx(|cx| scx_check::check(&one, cx, Scope::Import).unwrap().class) {
        Class::Solid => Ok(vol(&one)),
        c => Err(format!("{c:?}")),
    }
}

fn hold(what: &str, got: Result<f64, String>, want: f64) {
    let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// The area of the overlap of two discs of radii `a`, `b` whose centres are `d` apart.
fn discs(a: f64, b: f64, d: f64) -> f64 {
    if a <= 0.0 || b <= 0.0 || d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    // Segments cut by the chord at `x` from the first centre and `d - x` from the second.
    let x = (d * d + a * a - b * b) / (2.0 * d);
    beyond(a, x) + beyond(b, d - x)
}

/// The area of the disc of radius `r` beyond the line at `x` from its centre.
fn beyond(r: f64, x: f64) -> f64 {
    if x >= r {
        return 0.0;
    }
    if x <= -r {
        return PI * r * r;
    }
    r * r * acos(x / r) - x * (r * r - x * x).sqrt()
}

/// `f` over `[a, b]` by Simpson's rule in the angle `s`, `z = (a + b - (b - a) cos s) / 2`:
/// a square root at an end is smooth in it.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000_u32;
    let h = PI / f64::from(n);
    let g = |i: u32| {
        let s = h * f64::from(i);
        f(0.5 * (a + b - (b - a) * cos(s))) * sin(s)
    };
    let inner: f64 = (1..n)
        .map(|i| g(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    0.5 * (b - a) * (g(0) + g(n) + inner) * h / 3.0
}

/// `f` over `[a, b]`, parted at the `at` inside it.
fn parted(a: f64, b: f64, at: &[f64], f: impl Fn(f64) -> f64) -> f64 {
    let mut cuts: Vec<f64> = at.iter().copied().filter(|&z| z > a && z < b).collect();
    cuts.extend([a, b]);
    cuts.sort_by(f64::total_cmp);
    cuts.windows(2).map(|w| integral(w[0], w[1], &f)).sum()
}

/// A ball of radius `r` about the origin, cut flat at `z = top`, less a hole of radius `h`
/// about the vertical line at `x`, from `floor` up.
#[derive(Clone, Copy)]
struct CutBall {
    r: f64,
    top: f64,
    x: f64,
    h: f64,
    floor: f64,
}

impl CutBall {
    fn body(self, ball_seam: f64, hole_seam: f64) -> Brep {
        let Self {
            r,
            top,
            x,
            h,
            floor,
        } = self;
        let m = 1.5 * r;
        let cut = op(
            &ball([0.0; 3], r, ball_seam),
            &block([-m, -m, top], [2.0 * m, 2.0 * m, 2.0 * m]),
            BooleanOp::Subtract,
        );
        let hole = cylinder([x, 0.0, floor], h, top - floor + r, hole_seam);
        op(&cut, &hole, BooleanOp::Subtract)
    }

    fn volume(self) -> f64 {
        let Self {
            r,
            top,
            x,
            h,
            floor,
        } = self;
        let rho = |z: f64| (r * r - z * z).max(0.0).sqrt();
        // Where the hole's side meets the sphere, outermost and innermost.
        let level = |s: f64| (r * r - s * s).max(0.0).sqrt();
        let (a, b) = (level(x + h), level(x - h));
        parted(-r, top, &[floor, a, -a, b, -b], |z| {
            let p = rho(z);
            let cut = if z > floor { discs(p, h, x) } else { 0.0 };
            PI * p * p - cut
        })
    }

    /// The walls of `w`, closed, or open at the flat top.
    fn shell(self, w: f64, open: bool) -> f64 {
        let cavity = Self {
            r: self.r - w,
            top: if open { self.top } else { self.top - w },
            x: self.x,
            h: self.h + w,
            floor: self.floor - w,
        };
        self.volume() - cavity.volume()
    }
}

fn plane_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - z).abs() < 1e-9
                    && p.frame().z().as_vec().z.abs() > 0.5)
        })
        .unwrap()
        .id()
}

/// The pin's ball, scaled: a hole just inside the rim, at turns of the sphere's seam away
/// from the crossing, beside it and in it, and of the hole's.
#[test]
fn a_hole_just_inside_the_rim_at_every_seam() {
    let c = CutBall {
        r: 10.0,
        top: 6.0,
        x: 6.9,
        h: 1.0,
        floor: -2.0,
    };
    let want = c.shell(1.0, false);
    for (ball_seam, hole_seam) in [
        (0.0, 0.6131),
        (0.0, 0.0),
        (0.02, PI),
        (2.1, 0.0),
        // On one of the two lines where the moved hole leaves the moved sphere on top.
        (crossing(9.0, 5.0, 6.9, 2.0), 1.0),
    ] {
        let body = c.body(ball_seam, hole_seam);
        hold("body", Ok(vol(&body)), c.volume());
        hold(
            &format!("seams {ball_seam} {hole_seam}"),
            shelled(&body, &[], 1.0),
            want,
        );
    }
}

/// The angle about the ball's axis where the sphere `r` at `z` meets the cylinder `h` at `x`.
fn crossing(r: f64, z: f64, x: f64, h: f64) -> f64 {
    let p2 = r * r - z * z;
    acos((p2 + x * x - h * h) / (2.0 * x * p2.sqrt()))
}

/// The hole is off centre and crosses the rim on one side itself: the body's top is a disc
/// less a bite, its sphere is notched.
#[test]
fn a_hole_across_the_rim_on_one_side() {
    let c = CutBall {
        r: 10.0,
        top: 6.0,
        x: 7.5,
        h: 1.0,
        floor: 2.0,
    };
    for seam in [0.0, 0.7, crossing(10.0, 6.0, 7.5, 1.0)] {
        let body = c.body(seam, 0.6131);
        hold("body", Ok(vol(&body)), c.volume());
        hold(
            &format!("seam {seam}"),
            shelled(&body, &[], 0.5),
            c.shell(0.5, false),
        );
    }
}

/// A hole right through: no join of the body is concave, so it is one term.
#[test]
fn a_hole_right_through_just_inside_the_rim() {
    let c = CutBall {
        r: 5.0,
        top: 2.0,
        x: 21.0_f64.sqrt() - 0.5 - 1e-4,
        h: 0.5,
        floor: -8.0,
    };
    let want = c.shell(0.3, false);
    for seam in [0.0, 0.7, crossing(4.7, 1.7, c.x, 0.8)] {
        let body = c.body(seam, 0.6131);
        hold("body", Ok(vol(&body)), c.volume());
        hold(&format!("seam {seam}"), shelled(&body, &[], 0.3), want);
    }
}

/// Open at the flat top.
#[test]
fn a_cut_ball_open_at_its_top() {
    let c = CutBall {
        r: 10.0,
        top: 6.0,
        x: 6.5,
        h: 1.0,
        floor: -2.0,
    };
    let body = c.body(0.0, 0.6131);
    let top = plane_at(&body, 6.0);
    hold("open", shelled(&body, &[top], 1.0), c.shell(1.0, true));
}

/// A flat-floored pocket with a sphere's side in a block, 0.5 from the block's side: the
/// wall takes the sphere, grown, past the side, moved in.
#[test]
fn a_spherical_pocket_beside_a_wall() {
    let (x, r, floor) = (16.5, 3.0, 8.0);
    let tool = op(
        &ball([x, 10.0, 10.0], r, 0.3),
        &block([0.0, 0.0, floor], [30.0, 20.0, 10.0]),
        BooleanOp::Intersect,
    );
    let body = op(
        &block([0.0; 3], [20.0, 20.0, 10.0]),
        &tool,
        BooleanOp::Subtract,
    );
    // The box of sides `[w, 20 - w]^2 x [w, 10 - w]` less the ball `r + w` above `floor - w`.
    let held = |w: f64| {
        let (g, side) = (r + w, 20.0 - w - x);
        let a = 20.0 - 2.0 * w;
        let leave = 10.0 - (g * g - side * side).max(0.0).sqrt();
        a * a * (10.0 - 2.0 * w)
            - parted(floor - w, 10.0 - w, &[leave], |z| {
                let p = (g * g - (z - 10.0) * (z - 10.0)).max(0.0).sqrt();
                PI * p * p - beyond(p, side)
            })
    };
    hold("body", Ok(vol(&body)), held(0.0));
    hold("pocket", shelled(&body, &[], 1.0), held(0.0) - held(1.0));
}

/// Two blind holes just inside the rim, both grown over it.
#[test]
fn two_holes_beside_the_rim() {
    let one = CutBall {
        r: 10.0,
        top: 6.0,
        x: 6.0,
        h: 1.5,
        floor: -2.0,
    };
    let two = CutBall {
        x: 7.0,
        h: 1.2,
        ..one
    };
    let body = op(
        &one.body(0.0, 0.6131),
        &cylinder([0.0, 7.0, -2.0], 1.2, 12.0, 0.6131),
        BooleanOp::Subtract,
    );
    let w = 0.8;
    // The holes stay apart, so each takes its own part of the walls of the plain cut ball.
    let plain = |r: f64, top: f64| PI * (r * r * (top + r) - (top * top * top + r * r * r) / 3.0);
    let walls = plain(10.0, 6.0) - plain(10.0 - w, 6.0 - w);
    let want = one.shell(w, false) + two.shell(w, false) - walls;
    hold("two holes", shelled(&body, &[], w), want);
}

/// The pin's `a_cut_sphere_notched_beside_its_meridian_shells_like_a_rotated_notch` (#25653,
/// #25577): the ball r 20 cut at z = 12 with a notch r 2 about the vertical line 16 from its
/// axis, from the equator up through the rim, shelled 0.8 open at its top. The pin turned the
/// sphere's seam clear of the notch (`shell_seams::placement_with`, a sphere under
/// `Clearance::Features`, a meridian's end at its pole read from its other end); its notches
/// stand 0.125 and 0.5 radians off the sphere's seam. scx's shell builds every turn of the
/// notch, the seam through it included, to the closed form (the issue's 3235.719685555 by its
/// own disc and lens integral, which the pin holds to 1e-5).
#[test]
fn a_cut_sphere_notched_beside_its_meridian_shells_like_a_rotated_notch() {
    let c = CutBall {
        r: 20.0,
        top: 12.0,
        x: 16.0,
        h: 2.0,
        floor: 0.0,
    };
    let want = c.shell(0.8, true);
    assert!((want - 3_235.719_685_555).abs() < 1e-6, "{want}");
    for turn in [-0.125, -0.5, 0.0, 0.125] {
        let body = c.body(turn, 0.0);
        hold("body", Ok(vol(&body)), c.volume());
        let top = plane_at(&body, 12.0);
        hold(&format!("turn {turn}"), shelled(&body, &[top], 0.8), want);
    }
}
