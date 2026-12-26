// Written for solidcorex. Apache-2.0.
//! Two edges of one side that touch where they meet, rounded together (row `PF9558`): a
//! block's bottom edge and the edge of a cylinder cut tangent to its bottom. The side between
//! them narrows to a point, and the two rounds meet in a crease that runs out there, tangent
//! to both. Whether it was built hung on the last bits of the body and of the size.
//!
//! Every volume is the side's own: at the depth `y` a round of radius `r` stands
//! `r - sqrt(r^2 - (r - y)^2)` in from its edge, so the section there is the side with both
//! edges moved in by that, an area in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Point3::new(lo[0], lo[1], lo[2]);
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

/// The cylinder of radius `r` along y through `(60, ., z)`, right through every block here, its
/// seam at `turn`.
fn rod(z: f64, r: f64, turn: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turn);
    let frame = Frame::new(
        Point3::new(60.0, -5.0, z),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    made::cylinder(&frame, mm(r), mm(30.0), &Document::default())
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The block 60 x 20 x 20 less the cylinder of 20 through `(60, ., 20 + low)`.
fn ramp(low: f64, turn: f64) -> Brep {
    let whole = block([0.0; 3], [60.0, 20.0, 20.0]);
    join(&whole, &rod(20.0 + low, 20.0, turn), BooleanOp::Subtract)
}

const BOTTOM: [f64; 3] = [30.0, 0.0, 0.0];

/// The middle of the edge of a cylinder of `r` that touches `z = 0` from above.
fn middle(r: f64) -> [f64; 3] {
    let d = r * fmath::sin(core::f64::consts::FRAC_PI_4);
    [60.0 - d, 0.0, r - d]
}

fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|x, y| far(x.shape()).total_cmp(&far(y.shape())))
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(5e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Rounds the edges of `b` through `picks` by `r` in one ask: a sound solid of `truth`'s
/// volume, in both modes.
fn rounds(case: &str, b: &Brep, picks: [Point3; 2], r: f64, truth: f64) {
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: picks.map(|p| edge_at(b, p)).to_vec(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let out = blend(b, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{case} {r} {proofs:?}: {e}"))
            .done
            .body;
        let mut plain = PlainCx::new();
        let report = scx_check::check(&out, &mut plain.cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{case} {r} {proofs:?}");
        scx_check::contract(&out, &mut plain.cx(&doc), Contacts::Refused)
            .unwrap_or_else(|e| panic!("{case} {r} {proofs:?}: {e:?}"));
        assert_eq!(out.faces().count(), b.faces().count() + 2, "{case} {r}");
        let got = vol(&out);
        assert!(
            (got - truth).abs() <= 2e-5,
            "{case} {r} {proofs:?}: {got}, not {truth}"
        );
    }
}

/// `int sqrt(R^2 - x^2) dx` from 0 to `x`.
fn under(r: f64, x: f64) -> f64 {
    let x = x.clamp(-r, r);
    0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * fmath::asin(x / r))
}

/// What two rounds of `r` leave of a side 20 deep whose area is `area(d)` with both edges
/// moved in by `d`: by the ball's angle `t`, the depth `r (1 - cos t)` and `d = r (1 - sin t)`.
fn left(area: impl Fn(f64) -> f64, r: f64) -> f64 {
    const N: u32 = 2000;
    let whole = area(0.0);
    let gone = |t: f64| (whole - area(r * (1.0 - fmath::sin(t)).max(0.0))) * r * fmath::sin(t);
    let h = FRAC_PI_2 / f64::from(N);
    let inner: f64 = (1..N)
        .map(|i| f64::from(2 + 2 * (i % 2)) * gone(f64::from(i) * h))
        .sum();
    20.0 * whole - (gone(0.0) + inner + gone(FRAC_PI_2)) * h / 3.0
}

/// The ramp's side: under `z = 20`, over the bottom and outside the circle.
fn ramp_side(d: f64) -> f64 {
    let r = 20.0 + d;
    60.0 * (20.0 - d) - under(r, 20.0 - d)
}

fn at(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The user's part, from a thin round to one more than half the block's height.
#[test]
fn a_bottom_edge_and_the_ramp_it_runs_out_on_are_rounded_at_every_size() {
    let b = ramp(0.0, 0.0);
    for r in [0.1, 1.0, 2.0, 7.0, 12.0] {
        let truth = left(ramp_side, r);
        rounds("ramp", &b, [at(BOTTOM), at(middle(20.0))], r, truth);
    }
}

/// The same part turned in space, and with the cylinder's seam elsewhere: the last bits of
/// the body do not decide.
#[test]
fn where_the_body_stands_does_not_decide_it() {
    let doc = Document::default();
    let axis = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
    let turn = Affine::rotation(Point3::new(3.0, 5.0, 7.0), axis, 0.7).unwrap();
    let flip = Affine::reflection(at([60.0, 0.0, 0.0]), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for (case, seam, map) in [("turned", 1.0, turn), ("mirrored", 2.0, flip)] {
        let mut draft = ramp(0.0, seam).edit();
        draft.transform(&map, &doc).unwrap();
        let b = draft.finish(&doc).unwrap().0;
        let picks = [BOTTOM, middle(20.0)].map(|p| map.apply(at(p)));
        for r in [2.0, 10.0] {
            rounds(case, &b, picks, r, left(ramp_side, r));
        }
    }
}

/// The cylinder a little high or low, so that the edges stand apart or cross at a shallow angle:
/// built where that is taken for a touch, and never wrong, whichever edge is asked first. Past the
/// quarter of the tolerance, on either side of the angle that is read as one, both are refused.
#[test]
fn edges_that_nearly_touch_are_built_right_or_not_at_all() {
    let doc = Document::default();
    let tol = doc.resolution().approx().mm();
    for low in [0.2, -0.2, 0.99, -0.99, 1.01, -1.01] {
        let b = ramp(low * tol, 0.0);
        let mut picks = [at(BOTTOM), at(middle(20.0))];
        let truth = left(|d| ramp_side(d) + 20.0 * low * tol, 2.0);
        let built = [0, 1].map(|_| {
            picks.reverse();
            let mut plain = PlainCx::new();
            let ask = BlendAsk {
                edges: picks.map(|p| edge_at(&b, p)).to_vec(),
                size: Size::Radius(mm(2.0)),
                section: Section::Circle,
            };
            let out = blend(&b, &[ask], &mut plain.cx(&doc)).ok()?;
            Some(vol(&out.done.body))
        });
        for got in built {
            assert_eq!(got.is_some(), low.abs() < 0.25, "{low}");
            assert!(
                got.is_none_or(|v| (v - truth).abs() < 2e-3),
                "{low}: {got:?}, not {truth}"
            );
        }
    }
}

/// The part as a mould: its side the floor of a pocket, both edges filled.
#[test]
fn a_pocket_whose_floor_narrows_to_a_point_is_filled() {
    let whole = block([-10.0, -10.0, -10.0], [70.0, 20.0, 30.0]);
    let b = join(&whole, &ramp(0.0, 0.0), BooleanOp::Subtract);
    let truth = 96_000.0 - left(ramp_side, 2.0);
    rounds("pocket", &b, [at(BOTTOM), at(middle(20.0))], 2.0, truth);
}

/// Two arcs that touch, bending away from each other (a spandrel) and one inside the other (a
/// crescent).
#[test]
fn rounds_on_two_arcs_that_touch_run_out_too() {
    // over the cylinder of 30 through z -30 and under that of 20 through z 20, x from 32
    let spandrel = join(
        &join(
            &block([32.0, 0.0, -14.0], [60.0, 20.0, 14.0]),
            &rod(20.0, 20.0, 0.0),
            BooleanOp::Subtract,
        ),
        &rod(-30.0, 30.0, 0.0),
        BooleanOp::Subtract,
    );
    let low = middle(30.0);
    let picks = [at(middle(20.0)), at([low[0], 0.0, -low[2]])];
    // each half from the arcs' crossing out to x 32, cut off at 14
    let half = |r: f64, own: f64, from: f64| {
        let cut = (r * r - (own - 14.0) * (own - 14.0)).sqrt();
        own * (cut - from) - (under(r, cut) - under(r, from)) + 14.0 * (28.0 - cut)
    };
    let side = |d: f64| {
        let (r, s) = (20.0 + d, 30.0 + d);
        let a = (2500.0 + r * r - s * s) / 100.0;
        let from = (r * r - a * a).max(0.0).sqrt();
        half(r, 20.0, from) + half(s, 30.0, from)
    };
    rounds("spandrel", &spandrel, picks, 2.0, left(side, 2.0));

    // inside the cylinder of 60 through z 60 and outside that of 20, under z 20
    let crescent = join(
        &join(
            &block([15.0, 0.0, 0.0], [60.0, 20.0, 20.0]),
            &rod(60.0, 60.0, 0.0),
            BooleanOp::Intersect,
        ),
        &rod(20.0, 20.0, 0.0),
        BooleanOp::Subtract,
    );
    let picks = [
        at(middle(20.0)),
        at([42.0, 0.0, 60.0 - (3600.0_f64 - 324.0).sqrt()]),
    ];
    let side = |d: f64| {
        let (r, s) = (20.0 + d, 60.0 - d);
        let from = (r * r - s * s + 3200.0) / 80.0;
        under(s, -40.0) - under(s, from - 60.0) + under(r, from - 20.0)
    };
    rounds("crescent", &crescent, picks, 3.0, left(side, 3.0));
}
