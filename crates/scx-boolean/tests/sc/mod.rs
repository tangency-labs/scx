// Written for solidcorex. Apache-2.0.
//! What the SolidCraft boolean test ports (`sc_*.rs`, row PF3018 batch B7) share: boxes,
//! cylinders and extruded profiles as the app builds them, the boolean, the volume, area and
//! Full check its tests read, and the quadrature the closed forms are integrated with.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `o` along `z`, its x axis `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// The box from `lo` to `hi`.
pub fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        size,
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cylinder of radius `r` from `base` along the unit `axis` for `h`.
pub fn rod(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x = if axis[2].abs() > 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let f = frame(base, axis, x);
    cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

pub fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The closed polygon through `corners`.
pub fn polygon(corners: &[[f64; 2]]) -> Vec<Segment> {
    corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(p(a[0], a[1]), p(b[0], b[1])))
        .collect()
}

/// `outer` less `holes`, placed in `f`'s x, y plane, extruded along its z from `z0` to `z1`.
pub fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, f: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    extrude(&region, f, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

pub fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default())).map(|d| d.body)
}

pub fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    try_run(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

pub fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

pub fn area(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

pub fn solids(b: &Brep) -> usize {
    b.regions().filter(|g| g.is_solid()).count()
}

/// `b` checks (Full) as solids only, with nothing found, and has `n` solid regions.
pub fn clean(b: &Brep, n: usize, what: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
    assert_eq!(solids(b), n, "{what}: solid regions");
}

pub fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// `f` over the pieces between consecutive `breaks` (ascending), each by tanh-sinh
/// quadrature on `n` equal panels: exact to rounding for smooth pieces, and for the square-root
/// ends where a section meets a round wall tangentially, so `breaks` must hold every kink.
pub fn quad(f: impl Fn(f64) -> f64, breaks: &[f64], n: u32) -> f64 {
    const H: f64 = 1.0 / 16.0;
    let mut sum = 0.0;
    for w in breaks.windows(2) {
        let step = (w[1] - w[0]) / f64::from(n);
        for i in 0..n {
            let a = w[0] + f64::from(i) * step;
            let (c, d) = (a + step / 2.0, step / 2.0);
            for k in -64..=64 {
                let t = f64::from(k) * H;
                let u = std::f64::consts::FRAC_PI_2 * fmath::sinh(t);
                let wt = std::f64::consts::FRAC_PI_2 * fmath::cosh(t)
                    / (fmath::cosh(u) * fmath::cosh(u));
                let x = c + d * fmath::tanh(u);
                if x > a && x < a + step {
                    sum += wt * f(x) * H * d;
                }
            }
        }
    }
    sum
}

/// The area of the disc of radius `r` about 0 between `y0` and `y1` (clamped to it).
pub fn strip(r: f64, y0: f64, y1: f64) -> f64 {
    let f = |y: f64| {
        let y = y.clamp(-r, r);
        y * (r * r - y * y).max(0.0).sqrt() + r * r * fmath::asin(y / r)
    };
    if y1 <= y0 { 0.0 } else { f(y1) - f(y0) }
}

pub mod b10;
