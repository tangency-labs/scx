// Written for solidcorex. Apache-2.0.
//! The offset and shell regression scenarios of the pin move to solidcore 3f041184c1
//! (research 80 `PM1-2c as built`), each against its closed form:
//!
//! - #22957 (solidcraft#22784): a 4.8 mm cube pad on a 60 x 40 x 25 block, turned about its
//!   own vertical axis and moved along x, shelled closed with a 3 mm wall. The pad's opposite
//!   sides' offsets cross, so it stays solid at every angle: the cavity is the block's alone.
//! - #22859 (solidcraft#22811): a ball cut flat with the flat's rim rounded; the flat moved
//!   up and down. The result is the same construction at the flat's new height.
//! - #22985 (solidcore#3424): a cylinder cut by a plane tilted 20 degrees, its slanted rim
//!   rounded; shelled closed by 1. The cavity is the same construction moved in by 1.
//! - #22039: a block with a blind hole whose floor is 11 thick, shelled 10 open at a side:
//!   the walls from the floor and the bottom cross. The pin refuses its unmerged inset there;
//!   the shell's cavity is the slab of points 10 inside, less the hole grown by 10.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(f: &Frame, s: [f64; 3]) -> Brep {
    scx_make::block(
        f,
        [mm(s[0]), mm(s[1]), mm(s[2])],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edges whose curve's points at a few parameters all satisfy `on`.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    blended(b, edges, &Size::Radius(mm(r)))
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: &Size) -> Brep {
    let ask = BlendAsk {
        edges,
        section: if matches!(size, Size::Chamfer(_)) {
            Section::Chord
        } else {
            Section::Circle
        },
        size: size.clone(),
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The edges of the circle of radius `r` about the z axis at height `z`.
fn circle_at(b: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    let rim = edges(b, |p| {
        (p.z - z).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - r).abs() < 1e-7
    });
    assert!(!rim.is_empty(), "the circle r {r} at z {z}");
    rim
}

/// The plane face whose normal is along `n` and which passes through `p`.
fn plane(b: &Brep, p: Point3, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

// ------------------------------------------------------------------- #22957

/// The block `[-30, 30] x [-20, 20] x [0, 25]` with the 4.8 mm cube pad on its top, turned
/// `deg` about its own vertical axis and moved `dx` along x.
fn padded(deg: f64, dx: f64) -> Brep {
    let base = block(&up([-30.0, -20.0, 0.0]), [60.0, 40.0, 25.0]);
    let (s, c) = fmath::sin_cos(deg.to_radians());
    // the pad's corner (-2.4, -2.4) turned about the z axis, then moved
    let o = [-2.4 * c + 2.4 * s + dx, -2.4 * s - 2.4 * c, 25.0];
    let pad = block(&frame(o, [0.0, 0.0, 1.0], [c, s, 0.0]), [4.8; 3]);
    op(&base, &pad, BooleanOp::Union)
}

/// #22957: the turned narrow pad stays solid at every angle and position; the cavity is the
/// block's alone, `54 x 34 x 19`.
#[test]
fn a_turned_narrow_pad_stays_solid_when_shelled() {
    let want = 60.0 * 40.0 * 25.0 + 4.8 * 4.8 * 4.8 - 54.0 * 34.0 * 19.0;
    for (deg, dx) in [
        (0.0, 0.0),
        (10.0, 0.0),
        (45.0, 0.0),
        (90.0, 0.0),
        (45.0, 7.5),
        (30.0, -12.5),
    ] {
        let body = padded(deg, dx);
        let got = with_cx(|cx| shell(&body, &[], mm(-3.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("turned {deg}, moved {dx}: {e:?}"))
            .body;
        assert_eq!(class(&got), Class::Solid, "turned {deg}, moved {dx}");
        close(&format!("turned {deg}, moved {dx}"), vol(&got), want, 1e-9);
    }
}

// ------------------------------------------------------------------- #22859

/// The ball of radius `big` about the origin cut flat at `h`, the flat's rim rounded `r`.
fn rounded_ball(big: f64, h: f64, r: f64) -> Brep {
    let ball = scx_make::sphere(
        &Frame::WORLD,
        mm(big),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let side = 3.0 * big;
    let above = block(&up([-side / 2.0, -side / 2.0, h]), [side, side, 2.0 * big]);
    let cut = op(&ball, &above, BooleanOp::Subtract);
    let rho = (big * big - h * h).sqrt();
    let rim = edges(&cut, |p| {
        (p.z - h).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - rho).abs() < 1e-7
    });
    assert!(!rim.is_empty(), "the flat's rim");
    rounded(&cut, rim, r)
}

/// The ball of radius `big`, flat at `h`, the flat's rim rounded `r`: a solid of revolution
/// (the ball up to where the round touches it, then the round up to the flat).
fn rounded_ball_volume(big: f64, h: f64, r: f64) -> f64 {
    let zc = h - r;
    let rho = ((big - r) * (big - r) - zc * zc).sqrt();
    let zs = big * zc / (big - r);
    let cap = |z: f64| big * big * z - z * z * z / 3.0;
    let round = |u: f64| {
        let w = ((r * r - u * u).max(0.0)).sqrt();
        rho * rho * u + rho * (u * w + r * r * fmath::asin(u / r)) + r * r * u - u * u * u / 3.0
    };
    PI * (cap(zs) - cap(-big)) + PI * (round(r) - round(zs - zc))
}

/// #22859: the rounded flat of a ball moves up and down, its round following.
#[test]
fn the_rounded_flat_of_a_ball_moves() {
    close(
        "the issue's part",
        rounded_ball_volume(10.0, 7.0, 1.0),
        3933.1967,
        1e-7,
    );
    for (big, h, r, d) in [
        (10.0, 6.0, 1.0, 1.0),
        (10.0, 6.0, 1.0, -1.0),
        (10.0, 0.0, 1.0, 1.0),
        (10.0, -6.0, 1.0, 1.0),
    ] {
        let body = rounded_ball(big, h, r);
        close("built", vol(&body), rounded_ball_volume(big, h, r), 1e-9);
        let top = plane(&body, Point3::new(0.0, 0.0, h), Vec3::new(0.0, 0.0, 1.0));
        let got = with_cx(|cx| offset_faces(&body, &[(top, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("ball {big} flat {h} moved {d}: {e:?}"))
            .body;
        assert_eq!(class(&got), Class::Solid);
        close(
            &format!("ball {big} flat {h} moved {d}"),
            vol(&got),
            rounded_ball_volume(big, h + d, r),
            1e-9,
        );
    }
}

// ------------------------------------------------------------------- #22985

/// A cylinder of radius `r` from `z = bottom` to 40, less the half-space above the plane
/// through `(0, 0, 25 - drop)` tilted 20 degrees about x (normal `(0, -sin 20, cos 20)`,
/// `drop` along it), its slanted rim rounded `round`.
fn slanted_rim_cylinder(r: f64, bottom: f64, drop: f64, round: f64) -> Brep {
    let body = cylinder([0.0, 0.0, bottom], r, 40.0 - bottom);
    let (s, c) = fmath::sin_cos(20f64.to_radians());
    let n = Vec3::new(0.0, -s, c);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = n.cross(x);
    let p = Point3::new(0.0, 0.0, 25.0) + n * -drop;
    let o = p - x * 60.0 - y * 60.0;
    let cap = block(
        &frame([o.x, o.y, o.z], [n.x, n.y, n.z], [1.0, 0.0, 0.0]),
        [120.0, 120.0, 60.0],
    );
    let cut = op(&body, &cap, BooleanOp::Subtract);
    let rim = edges(&cut, |q| {
        (fmath::hypot(q.x, q.y) - r).abs() < 1e-7 && (q - p).dot(n).abs() < 1e-7
    });
    assert!(!rim.is_empty(), "the slanted rim");
    rounded(&cut, rim, round)
}

/// #22985: the round between a plane and a cylinder at a slant shells by its offset; the
/// body is convex, so the cavity is the construction moved in by 1. Its new radius is read
/// in closed form. The round's removal closes its rails, the cylinder's cut by its seam, as
/// one ring (research 80 PF8).
#[test]
fn a_round_on_a_slanted_rim_shells() {
    let body = slanted_rim_cylinder(10.0, 0.0, 0.0, 2.0);
    let cavity = slanted_rim_cylinder(9.0, 1.0, 1.0, 1.0);
    let (outer, inner) = (vol(&body), vol(&cavity));
    let got = with_cx(|cx| shell(&body, &[], mm(-1.0), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(class(&got), Class::Solid);
    close("shell", vol(&got), outer - inner, 1e-8);
}

// ------------------------------------------------------------------- #22039

/// #22039: the block `[-100, 100]² x [-40, 0]` with a blind hole of radius 25 about
/// `(50, 25)` from `z = -29` up, shelled 10 open at its side `y = -100`. The floor under the
/// hole is 11 thick, so the walls from it and from the bottom cross; there the wall is
/// solid. The cavity is `[-90, 90] x [-100, 90] x [-30, -10]` less the hole grown by 10
/// (radius 35, its floor at `z = -39`, below the cavity), which crosses the whole slab.
#[test]
fn a_shell_whose_floors_cross_under_a_blind_hole_keeps_the_floor_solid() {
    let base = block(&up([-100.0, -100.0, -40.0]), [200.0, 200.0, 40.0]);
    let hole = cylinder([50.0, 25.0, -29.0], 25.0, 40.0);
    let body = op(&base, &hole, BooleanOp::Subtract);
    let outer = 200.0 * 200.0 * 40.0 - PI * 25.0 * 25.0 * 29.0;
    close("built", vol(&body), outer, 1e-9);
    let side = plane(
        &body,
        Point3::new(0.0, -100.0, -20.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let cavity = 180.0 * 190.0 * 20.0 - PI * 35.0 * 35.0 * 20.0;
    match with_cx(|cx| shell(&body, &[side], mm(-10.0), Join::Extend, cx)) {
        Ok(done) => {
            assert_eq!(class(&done.body), Class::Solid);
            close("shell", vol(&done.body), outer - cavity, 1e-9);
        }
        // a typed refusal is the pin's answer too; it must not be a wrong body
        Err(e) => panic!("refused: {e:?}"),
    }
}

// ------------------------------------------------------------------- #23020

/// #23020 (T-1504): a cylinder r 12.7 to z = 7.9375, its rim chamfered 1.5875, with a
/// cylinder r 11.1125 standing 11.1125 on its cap, the top rim rounded 11: a dome on a
/// chamfered base, shelled 1.5875 open at its bottom. Every face moves in `t` and the moved
/// faces meet where they cross, so the cavity is the solid of revolution of the moved
/// profile (the pin's closed form): cylinder, frustum along the chamfer's moved line,
/// cylinder to the round's centre, and the round `r - t` about the same circle. A cylinder is
/// `pi R² L`, a frustum `pi L (R1² + R1 R2 + R2²) / 3`, and a quarter-turn round `a` about the
/// circle of radius `b` is `pi (a b² + pi a² b / 2 + 2 a³ / 3)`.
///
/// Already right on main: scx's seam trim needs no `Contains` root (research 88
/// `PF7/PF9 as built`). The round is a spindle band (ball 11 about a centre circle of
/// 0.1125, row `PF1080b`): its face is the procedural blend on its revolution net, so the
/// shell carries it as a blend (re-rounded at `r - t`), not as a net that the join refuses
/// and the plain-hole retry (#24675) then tries again (`PF617`).
#[test]
fn a_dome_on_a_chamfered_base_shells_open_at_its_bottom() {
    let cyl = |r: f64, l: f64| PI * r * r * l;
    let frustum = |r1: f64, r2: f64, l: f64| PI * l * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0;
    let round = |a: f64, b: f64| PI * (a * b * b + PI * a * a * b / 2.0 + 2.0 * a * a * a / 3.0);
    let (r, h, c, dome, t) = (12.7, 7.9375, 1.5875, 11.1125, 1.5875);
    let (centre, b) = (h + dome - 11.0, dome - 11.0);
    let outer = cyl(r, h - c) + frustum(r, dome, c) + cyl(dome, centre - h) + round(11.0, b);
    let line = r + h - c - t * 2f64.sqrt();
    let (z1, z2) = (line - (r - t), line - (dome - t));
    let cavity = cyl(r - t, z1)
        + frustum(r - t, dome - t, z2 - z1)
        + cyl(dome - t, centre - z2)
        + round(11.0 - t, b);

    let base = cylinder([0.0; 3], r, h);
    let rim = circle_at(&base, r, h);
    let base = blended(&base, rim, &Size::Chamfer(Chamfer::Equal(mm(c))));
    let body = op(
        &base,
        &cylinder([0.0, 0.0, h], dome, dome),
        BooleanOp::Union,
    );
    let top = circle_at(&body, dome, h + dome);
    let body = rounded(&body, top, 11.0);
    close("built", vol(&body), outer, 1e-9);
    assert!(
        body.faces()
            .any(|f| matches!(f.surface(), Surface::Procedural(p)
            if matches!(p.definition(), Definition::Blend(_)))),
        "the spindle band is a procedural blend face"
    );
    let bottom = plane(&body, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let got = with_cx(|cx| shell(&body, &[bottom], mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("refused: {e:?}"))
        .body;
    assert_eq!(class(&got), Class::Solid);
    close("shell", vol(&got), outer - cavity, 1e-9);
    // no retry built it (the plain-hole retry records the pin's)
    assert!(
        !got.edges().any(|e| matches!(
            e.accuracy().and_then(|r| r.basis.owed()),
            Some(Owed::PinRetry | Owed::ScxRetry)
        )),
        "a retry built the shell"
    );
}
