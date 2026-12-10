// Written for solidcorex. Apache-2.0.
//! The pin's rolled-off loop of `geometry_bands_clear_other_rails` (a face a round rolled
//! off whole, the tangent roll-over, is taken beside the round's edge, so another blend's
//! rail on it there is inside the band) has no case scx reaches: scx rolls a round over only
//! off a strip ([`scx_blend::RollWhy::NotStrip`]), whose edges other than the round's edge
//! and its far edge share a vertex with the round's edge, so no other blend's rail lies on it
//! beside the edge's interior. The face with another blend's rail on it, a strip drilled
//! through, refuses there, on the pin and in scx alike. Pin answers recorded with the pin probe
//! at the current pin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn prism(profile: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - q).length() < 1e-7
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!found.is_empty(), "{q:?}");
    found[0]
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

fn rounds(body: &Brep, asks: &[(EdgeId, f64)]) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    with(|cx| blend(body, &asks, cx))
}

/// The L step along z (0..10): the strip `y = 0`, `0 <= x <= 3`, below the wall `x = 0`; its
/// rim at `(3, 0)` rounded `r1`; a hole of radius `hr` about `(hx, *, hz)` through the strip.
fn part(r1: f64, hx: f64, hz: f64, hr: f64) -> Brep {
    let body = prism(&[
        [-10.0, -5.0],
        [3.0, -5.0],
        [3.0, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ]);
    let rim = edge_at(&body, Point3::new(3.0, 0.0, 5.0));
    let body = rounds(&body, &[(rim, r1)]).unwrap().done.body;
    let frame = Frame::new(
        Point3::new(hx, -6.0, hz),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let drill = made::cylinder(&frame, mm(hr), mm(7.0), &Document::default())
        .unwrap()
        .body;
    with(|cx| {
        boolean(&body, &drill, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The volume the foot's round `r` adds to the L step 3 wide (its rim rounded 2) drilled r 0.2
/// through the strip at `(0.5, *, 3)`, with the hole run on through the fill: the ball (centre
/// `(r, cy)`) touches the wall `x = 0` and the rim's circle (centre `(1, -2)`, radius 2), so
/// its section is the area under its arc over the strip (`0 <= x <= 1`) and over the rim's
/// circle (to the contact `xc`), less the fill over the hole's disc. The fill's height over
/// the floor is `cy - sqrt(r^2 - (x - r)^2)`, smooth across the disc, so the disc is taken in
/// its angle (`x = 0.5 + 0.2 sin t`, chord `0.4 cos t`) by Simpson's rule, n = 4000.
fn foot_fill_over_hole(r: f64) -> f64 {
    let big = 2.0;
    let cy = ((r + big) * (r + big) - (r - 1.0) * (r - 1.0)).sqrt() - big;
    let xc = 1.0 + (r - 1.0) * big / (r + big);
    // The integral of sqrt(rr^2 - u^2) from 0 to u.
    let quarter =
        |u: f64, rr: f64| (u * (rr * rr - u * u).sqrt() + rr * rr * fmath::asin(u / rr)) / 2.0;
    let under = |a: f64, b: f64| cy * (b - a) - (quarter(b - r, r) - quarter(a - r, r));
    let rim = -big * (xc - 1.0) + quarter(xc - 1.0, big) - quarter(0.0, big);
    let section = under(0.0, 1.0) + under(1.0, xc) - rim;
    let h = |x: f64| cy - (r * r - (x - r) * (x - r)).sqrt();
    let n = 4000_u32;
    let half = core::f64::consts::FRAC_PI_2;
    let sum: f64 = (0..=n)
        .map(|i| {
            let t = -half + core::f64::consts::PI * f64::from(i) / f64::from(n);
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * h(0.5 + 0.2 * fmath::sin(t)) * 0.08 * fmath::cos(t) * fmath::cos(t)
        })
        .sum();
    10.0 * section - sum * core::f64::consts::PI / f64::from(n) / 3.0
}

/// The L step 3 wide (its rim rounded 2), drilled r 0.2 through the strip at `(0.5, *, 3)`:
/// the wall's foot rounded 1.5 or 1.1 rolls over the strip onto the rim, whole along the
/// edge. The pin refuses it (`TrimLeaks`: the faces the rails enclose reach past them) and,
/// with the hole's rim rounded 0.05 too, refuses both (`NoRoom`, its rolled-off loop); the
/// hole's rim alone builds (pin 1640.786896165431926). scx builds the foot's round alone with
/// the hole run on through its fill, a cut through the body in a concave round's band
/// (PF2614 case 2), to the closed form [`foot_fill_over_hole`]: the pin's refusal is its
/// trim, not the part. With the hole's round too it refuses, the face not being a strip; the
/// hole's rim alone builds as the pin's.
#[test]
fn a_round_rolling_off_a_drilled_strip_runs_the_hole_through_its_fill_and_is_refused_with_the_hole_s_round()
 {
    let p = part(2.0, 0.5, 3.0, 0.2);
    assert!((vol(&p) - 1640.787608005179891).abs() < 1e-9, "{}", vol(&p));
    let foot = edge_at(&p, Point3::new(0.0, 0.0, 5.0));
    let rim = edge_at(&p, Point3::new(0.5, 0.0, 3.2));
    for r in [1.5, 1.1] {
        match rounds(&p, &[(foot, r), (rim, 0.05)]) {
            Ok(b) => panic!("r {r} both: built V {:.15}", vol(&b.done.body)),
            Err(e) => println!("r {r} both: {e:?}"),
        }
        let foot_alone = rounds(&p, &[(foot, r)]).unwrap();
        let (got, want) = (vol(&foot_alone.done.body), vol(&p) + foot_fill_over_hole(r));
        println!("r {r} foot: V {got:.15} want {want:.15}");
        assert!((got - want).abs() < 1e-9, "r {r} foot: {got} vs {want}");
    }
    let alone = rounds(&p, &[(rim, 0.05)]).unwrap();
    let v = vol(&alone.done.body);
    println!("rim alone V {v:.15}");
    assert!((v - 1640.786896165431926).abs() < 1e-9, "{v}");
}
