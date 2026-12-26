// Written for solidcorex. Apache-2.0.
//! A bar cut by a 45 degree cone on a parallel axis, whose circle in the bar's cap passes the
//! bar's wall by less than the resolution (PF8129). The two circles cross twice, far farther
//! apart than the circle dips: `3.1e-3` for a dip of 1e-8. Both crossings are corners of the
//! body whatever the dip, and wherever the seams stand. Places and volumes from closed forms.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_testkit::bodies::made::{cone, cylinder};

/// The bar's radius and height, and the bevel's width at the contact.
const RADIUS: f64 = 10.0;
const HEIGHT: f64 = 17.0;
const WIDTH: f64 = 0.75;
/// The dips: from one whose crossings stand `3.1e-5` apart to one where they stand `1.7e-2`.
const DIPS: [f64; 3] = [1e-12, 1e-8, 3e-7];

fn along(degrees: f64) -> Vec3 {
    let (s, c) = sin_cos(degrees / 360.0 * TAU);
    Vec3::new(c, s, 0.0)
}

/// The bar and the cone, their seams at the angles given; they pass each other at angle 0.
fn operands(dip: f64, seams: [f64; 2]) -> [Brep; 2] {
    ending(dip, seams, 0.5)
}

/// The same with the cone's end `over` above the bar's cap.
fn ending(dip: f64, [bar, hood]: [f64; 2], over: f64) -> [Brep; 2] {
    let (mm, doc) = (Length::from_mm, Document::default());
    let rim = RADIUS - WIDTH;
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, along(bar)).unwrap();
    let bar = cylinder(&at, mm(RADIUS), mm(HEIGHT), &doc).unwrap().body;
    let at = Frame::new(Point3::new(WIDTH + dip, 0.0, -1.0), Vec3::Z, along(hood)).unwrap();
    let radii = [mm(rim + HEIGHT + 1.0), mm(rim - over)];
    let hood = cone(&at, radii, mm(HEIGHT + 1.0 + over), &doc)
        .unwrap()
        .body;
    [bar, hood]
}

/// The volume of the bar inside the cone, by the midpoint rule round the cone's axis.
fn inside(dip: f64) -> f64 {
    let (n, r, e) = (1 << 16, RADIUS - WIDTH, WIDTH + dip);
    let step = TAU / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            // The wall's distance from the cone's axis.
            let l = sqrt(RADIUS * RADIUS - e * e * sin(t) * sin(t)) - e * cos(t);
            step * if l <= r {
                HEIGHT * l * l / 2.0
            } else {
                r * r * HEIGHT / 2.0 + (HEIGHT + r) * (l * l - r * r) / 2.0
                    - (l * l * l - r * r * r) / 3.0
            }
        })
        .sum()
}

/// The two places where the bar's rim and the cone's circle in the cap cross.
fn crossings(dip: f64) -> [Point3; 2] {
    let short = dip * (2.0 * (RADIUS - WIDTH) - dip) / (2.0 * (WIDTH + dip));
    let y = sqrt(short * (2.0 * RADIUS - short));
    [-y, y].map(|y| Point3::new(RADIUS - short, y, HEIGHT))
}

/// `body` is clean under the Full check, holds `volume`, and has a vertex at each crossing.
fn sound(body: &Brep, dip: f64, volume: f64, at: &str) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let found = scx_check::check(body, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{at}: {:?} {:?}",
        found.list,
        found.undecided
    );
    let got = scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (got - volume).abs() <= 1e-9 * volume,
        "{at}: {got} for {volume}"
    );
    // Rounding of the operands and of the solve moves a circle against the other by a few ulps of
    // 17 to 27 mm, `1e-13` with room; the crossings move by that over the sine they cross at.
    let bend = RADIUS * (RADIUS - WIDTH) / WIDTH;
    let near = 1e-13 * bend / crossings(dip)[1].y + 1e-9;
    for q in crossings(dip) {
        let n = body
            .vertices()
            .filter(|v| v.point().distance(q) <= near)
            .count();
        assert_eq!(n, 1, "{at}: vertices at {q:?}");
    }
}

fn run([a, b]: [&Brep; 2], op: BooleanOp, at: &str) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{at}: {e:?}"))
        .body
}

#[test]
fn a_cone_a_hair_past_the_wall_crosses_the_rim_twice_wherever_the_seams_stand() {
    let bar_volume = PI * RADIUS * RADIUS * HEIGHT;
    for dip in DIPS {
        let kept = inside(dip);
        for seams in [[37.0, 90.0], [0.0, 37.0]] {
            let at = format!("dip {dip:e}, seams {seams:?}");
            let [bar, hood] = operands(dip, seams);
            // Either order, a seam placement each.
            let pair = if seams[0] == 0.0 {
                [&bar, &hood]
            } else {
                [&hood, &bar]
            };
            let body = run(pair, BooleanOp::Intersect, &at);
            sound(&body, dip, kept, &at);
            let counts = [
                body.faces().count(),
                body.edges().count(),
                body.vertices().count(),
            ];
            assert_eq!(counts, [4, 6, 4], "{at}");
            let rest = run([&bar, &hood], BooleanOp::Subtract, &at);
            sound(&rest, dip, bar_volume - kept, &at);
        }
    }
}

#[test]
fn a_bar_split_by_a_cone_a_hair_past_the_wall_gives_two_sound_solids() {
    let doc = Document::default();
    let bar_volume = PI * RADIUS * RADIUS * HEIGHT;
    let dip = 1e-8;
    let (at, kept) = (format!("dip {dip:e}"), inside(dip));
    let [bar, hood] = operands(dip, [37.0, 90.0]);
    let wall = hood
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .surface()
        .clone();
    let cx = &mut PlainCx::new();
    let sides = split(&bar, &Tool::Surface(&wall), &mut cx.cx(&doc)).unwrap();
    let part = |keep| sides.done.body.part(keep, &doc).unwrap().0;
    sound(&part(&sides.back), dip, kept, &at);
    sound(&part(&sides.front), dip, bar_volume - kept, &at);
}

/// `body` with its curved faces as their exact NURBS forms in the same `uv`.
fn as_nets(body: &Brep) -> Brep {
    let mut d = body.edit();
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Plane(_)) {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
    }
    d.finish(&Document::default()).unwrap().0
}

/// The same with the cone, the bar or both as NURBS surfaces.
#[test]
fn as_nets_the_rim_is_crossed_twice_too() {
    let (dip, bar_volume) = (1e-8, PI * RADIUS * RADIUS * HEIGHT);
    let kept = inside(dip);
    let [bar, hood] = operands(dip, [37.0, 90.0]);
    let nets = [as_nets(&bar), as_nets(&hood)];
    for (name, pair) in [
        ("cone", [&bar, &nets[1]]),
        ("bar", [&nets[0], &hood]),
        ("both", [&nets[0], &nets[1]]),
    ] {
        let body = run(pair, BooleanOp::Intersect, name);
        sound(&body, dip, kept, name);
        let rest = run(pair, BooleanOp::Subtract, name);
        sound(&rest, dip, bar_volume - kept, name);
    }
}

/// The cone ends in the plane of the bar's cap, on the circle that passes the wall.
#[test]
fn a_cone_that_ends_flush_with_the_cap_crosses_the_rim_twice_too() {
    let (dip, bar_volume) = (1e-8, PI * RADIUS * RADIUS * HEIGHT);
    let kept = inside(dip);
    for seams in [[37.0, 0.0], [0.0, 90.0]] {
        let at = format!("flush, seams {seams:?}");
        let [bar, hood] = ending(dip, seams, 0.0);
        let body = run([&bar, &hood], BooleanOp::Intersect, &at);
        sound(&body, dip, kept, &at);
        let rest = run([&bar, &hood], BooleanOp::Subtract, &at);
        sound(&rest, dip, bar_volume - kept, &at);
    }
}
