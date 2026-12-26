// Written for solidcorex. Apache-2.0.
//! A crease of two rounds that ends within 1e-9 of a third round and crosses it a few 1e-5
//! further on (row PF9899).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The box between two corners.
fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ([a, b, c], [d, e, g]) = (lo, hi);
    let size = [d - a, e - b, g - c].map(mm);
    block(&f, size, &doc).unwrap().body
}

fn rod(o: [f64; 3], z: Vec3, x: Vec3, r: f64, h: f64, doc: Document) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    cylinder(&f, mm(r), mm(h), &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    boolean(a, b, op, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The box 60 x 40 x 20, its top edge at y = 40 rounded by 5 and the one at x = 60 by 3.
fn rounded(doc: Document) -> Brep {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let cut = |a: &Brep, b: &Brep| op(a, b, BooleanOp::Subtract, doc).unwrap();
    let along_x = cut(
        &cuboid([-1.0, 35.0, 15.0], [61.0, 41.0, 21.0], doc),
        &rod([-2.0, 35.0, 15.0], x, y, 5.0, 64.0, doc),
    );
    let along_y = cut(
        &cuboid([57.0, -1.0, 17.0], [61.0, 41.0, 21.0], doc),
        &rod([57.0, -2.0, 17.0], y, x, 3.0, 44.0, doc),
    );
    cut(
        &cut(&cuboid([0.0; 3], [60.0, 40.0, 20.0], doc), &along_x),
        &along_y,
    )
}

/// What the upright's round of radius `r` takes from [`rounded`]'s section at height `z`: the corner
/// outside the round's circle under the lower of the two top rounds.
fn upright_layer(z: f64, r: f64) -> f64 {
    let s = |h: f64, c: f64| (h * h - c * c).max(0.0).sqrt();
    let x = if z <= 17.0 {
        60.0
    } else {
        57.0 + s(3.0, z - 17.0)
    };
    let y = if z <= 15.0 {
        40.0
    } else {
        35.0 + s(5.0, z - 15.0)
    };
    let (a, b) = (x - (60.0 - r), y - (40.0 - r));
    if a <= 0.0 || b <= 0.0 || a * a + b * b <= r * r {
        return 0.0;
    }
    let under = |t: f64| 0.5 * (t * s(r, t) + r * r * asin((t / r).min(1.0)));
    let x0 = s(r, b);
    a * b - (b * x0.min(a) + (under(a) - under(x0)).max(0.0))
}

/// What the upright's round takes in all: constant to z = 15, Simpson's rule above.
fn upright_taken(r: f64) -> f64 {
    let n = 100_000;
    let mut sum = 15.0 * upright_layer(7.5, r);
    for (lo, hi) in [(15.0, 17.0), (17.0, 20.0)] {
        let h = (hi - lo) / f64::from(n);
        let mut s = upright_layer(lo, r) + upright_layer(hi, r);
        for i in 1..n {
            s +=
                f64::from(if i % 2 == 1 { 4 } else { 2 }) * upright_layer(lo + f64::from(i) * h, r);
        }
        sum += s * h / 3.0;
    }
    sum
}

/// The crease of the two top rounds ends at `(60, 39.5825757, 17)`, `d` past the tangent point of a
/// round of radius `r` about the upright, `d = r - 0.4174243`. It ends `1.2 d^2` off that round, crosses
/// it `1.24 d` further up and stays within `3.3 d^2` of it for `15.8 d`. Between `d` 2e-5 and 5e-5
/// the crossing was not read: the crease and the round's section then ran beside each other between
/// two places, crossed in between, and the walk round the face lost its way (row PF9899).
#[test]
fn an_upright_round_is_cut_where_a_crease_ends_a_hair_off_it() {
    let doc = Document::default();
    let body = rounded(doc);
    let before = vol(&body);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let mut wrong = Vec::new();
    for r in [
        0.4, 0.417, 0.4174, 0.41742, 0.417424, 0.417425, 0.41743, 0.417435, 0.41744, 0.417445,
        0.41745, 0.417455, 0.41746, 0.417465, 0.41747, 0.41748, 0.4175, 0.418, 0.42, 0.43,
    ] {
        let bar = rod([60.0 - r, 40.0 - r, -31.0], z, x, r, 62.0, doc);
        let square = cuboid([60.0 - r, 40.0 - r, -30.0], [61.0, 41.0, 30.0], doc);
        let tool = op(&square, &bar, BooleanOp::Subtract, doc).unwrap();
        let want = upright_taken(r);
        for how in [BooleanOp::Subtract, BooleanOp::Intersect] {
            match op(&body, &tool, how, doc) {
                Ok(t) => {
                    let took = if how == BooleanOp::Subtract {
                        before - vol(&t)
                    } else {
                        vol(&t)
                    };
                    if (took - want).abs() > 1e-8 {
                        wrong.push(format!("{r} {how:?}: took {took} for {want}"));
                    }
                    let mut made = PlainCx::new();
                    let found =
                        scx_check::check(&t, &mut made.cx(&doc), scx_check::Scope::Full).unwrap();
                    if !found.is_clean() {
                        wrong.push(format!(
                            "{r} {how:?}: {:?} {:?}",
                            found.list, found.undecided
                        ));
                    }
                }
                Err(e) => wrong.push(format!("{r} {how:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
