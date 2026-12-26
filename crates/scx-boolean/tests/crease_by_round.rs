// Written for solidcorex. Apache-2.0.
//! A crease of two rounds that ends within 1e-9 of a third round and crosses it a few 1e-5
//! further on (row PF9899).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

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

/// Where the part stands: its origin and its axes in the world.
#[derive(Clone, Copy)]
struct Stand {
    o: Point3,
    axes: [Vec3; 3],
}

impl Stand {
    const UPRIGHT: Self = Self {
        o: Point3::new(0.0, 0.0, 0.0),
        axes: [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
    };

    /// Turned about no axis of the part, through the origin.
    fn turned() -> Self {
        let a = |x: f64, y: f64, z: f64| Vec3::new(x / 3.0, y / 3.0, z / 3.0);
        Self {
            axes: [a(2.0, 2.0, -1.0), a(-1.0, 2.0, 2.0), a(2.0, -1.0, 2.0)],
            ..Self::UPRIGHT
        }
    }

    /// Upright, some metres off the origin.
    fn far() -> Self {
        Self {
            o: Point3::new(3000.0, -2000.0, 1000.0),
            ..Self::UPRIGHT
        }
    }

    fn frame(self, [a, b, c]: [f64; 3], z: usize, x: usize) -> Frame {
        let [i, j, k] = self.axes;
        let o = self.o + i * a + j * b + k * c;
        Frame::new(o, self.axes[z], self.axes[x]).unwrap()
    }
}

/// The part's axes, by place in [`Stand::axes`].
const X: usize = 0;
const Y: usize = 1;
const Z: usize = 2;

/// The box between two corners.
fn cuboid(at: Stand, lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let ([a, b, c], [d, e, g]) = (lo, hi);
    let size = [d - a, e - b, g - c].map(mm);
    block(&at.frame(lo, Z, X), size, &doc).unwrap().body
}

/// The rod from `o` along the axis `z`, its seam towards `x`.
fn rod(at: Stand, o: [f64; 3], (z, x): (usize, usize), r: f64, h: f64, doc: Document) -> Brep {
    cylinder(&at.frame(o, z, x), mm(r), mm(h), &doc)
        .unwrap()
        .body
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
fn rounded(at: Stand, doc: Document) -> Brep {
    let cut = |a: &Brep, b: &Brep| op(a, b, BooleanOp::Subtract, doc).unwrap();
    let along_x = cut(
        &cuboid(at, [-1.0, 35.0, 15.0], [61.0, 41.0, 21.0], doc),
        &rod(at, [-2.0, 35.0, 15.0], (X, Y), 5.0, 64.0, doc),
    );
    let along_y = cut(
        &cuboid(at, [57.0, -1.0, 17.0], [61.0, 41.0, 21.0], doc),
        &rod(at, [57.0, -2.0, 17.0], (Y, X), 3.0, 44.0, doc),
    );
    let whole = cuboid(at, [0.0; 3], [60.0, 40.0, 20.0], doc);
    cut(&cut(&whole, &along_x), &along_y)
}

/// The upright's rod of radius `r`, and the corner of a square bar less it.
fn tools(at: Stand, r: f64, doc: Document) -> [Brep; 2] {
    let corner = [60.0 - r, 40.0 - r];
    let bar = rod(at, [corner[0], corner[1], -31.0], (Z, X), r, 62.0, doc);
    let lo = [corner[0], corner[1], -30.0];
    let square = cuboid(at, lo, [61.0, 41.0, 30.0], doc);
    let prism = op(&square, &bar, BooleanOp::Subtract, doc).unwrap();
    [prism, bar]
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

/// The part of the rod's circle of radius `r` inside [`rounded`]'s section at height `z`: under the lines
/// `x = a` and `y = b` from its centre, both nearer than `r` or on the circle.
fn rod_layer(z: f64, r: f64) -> f64 {
    let s = |h: f64, c: f64| (h * h - c * c).max(0.0).sqrt();
    let a = if z <= 17.0 {
        r
    } else {
        s(3.0, z - 17.0) - 3.0 + r
    };
    let b = if z <= 15.0 {
        r
    } else {
        s(5.0, z - 15.0) - 5.0 + r
    };
    let (a, b) = (a.clamp(-r, r), b.clamp(-r, r));
    // the area of the disc left of `t`, and under the upper half of the circle left of `t`
    let half = |t: f64| 0.5 * (t * s(r, t) + r * r * asin((t / r).clamp(-1.0, 1.0)));
    let c = s(r, b);
    let (lo, hi) = (-c, c.min(a));
    let strip = if hi > lo { half(hi) - half(lo) } else { 0.0 };
    if b >= 0.0 {
        2.0 * (half(a) - half(-r)) - (strip - b * (hi - lo).max(0.0))
    } else {
        strip + b * (hi - lo).max(0.0)
    }
}

/// `layer` over the part's height: constant to z = 15, Simpson's rule above.
fn over_height(layer: impl Fn(f64) -> f64) -> f64 {
    let n = 100_000;
    let mut sum = 15.0 * layer(7.5);
    for (lo, hi) in [(15.0, 17.0), (17.0, 20.0)] {
        let h = (hi - lo) / f64::from(n);
        let mut s = layer(lo) + layer(hi);
        for i in 1..n {
            s += f64::from(if i % 2 == 1 { 4 } else { 2 }) * layer(lo + f64::from(i) * h);
        }
        sum += s * h / 3.0;
    }
    sum
}

/// Both tools' volume inside the part, by the integral: the prism's, then the rod's.
fn inside(r: f64) -> [f64; 2] {
    [
        over_height(|z| upright_layer(z, r)),
        over_height(|z| rod_layer(z, r)),
    ]
}

/// What `how` of the part and `tool` makes of `want`, the tool's volume inside the part: `None` where its
/// volume is within `within` of it and the Full check is clean.
fn wrong(
    body: &Brep,
    tool: &Brep,
    how: BooleanOp,
    want: f64,
    within: f64,
    doc: Document,
) -> Option<String> {
    let made = match op(body, tool, how, doc) {
        Ok(made) => made,
        Err(e) => return Some(format!("{e:?}")),
    };
    let took = match how {
        BooleanOp::Subtract => vol(body) - vol(&made),
        BooleanOp::Intersect => vol(&made),
        BooleanOp::Union => vol(body) + vol(tool) - vol(&made),
    };
    if (took - want).abs() > within {
        return Some(format!("took {took} for {want}"));
    }
    let mut cx = PlainCx::new();
    let found = scx_check::check(&made, &mut cx.cx(&doc), scx_check::Scope::Full).unwrap();
    (!found.is_clean()).then(|| format!("{:?} {:?}", found.list, found.undecided))
}

/// The crease of the two top rounds ends at `(60, 39.5825757, 17)`, `d` past the tangent point of a
/// round of radius `r` about the upright, `d = r - 0.4174243`. It ends `1.2 d^2` off that round, crosses
/// it `1.24 d` further up and stays within `3.3 d^2` of it for `15.8 d`. Between `d` 2e-5 and 5e-5
/// the crossing was not read: the crease and the round's section then ran beside each other between
/// two places, crossed in between, and the walk round the face lost its way (row PF9899).
#[test]
fn an_upright_round_is_cut_where_a_crease_ends_a_hair_off_it() {
    let doc = Document::default();
    let at = Stand::UPRIGHT;
    let body = rounded(at, doc);
    let mut bad = Vec::new();
    for r in [
        0.4, 0.417, 0.4174, 0.41742, 0.417424, 0.417425, 0.41743, 0.417435, 0.41744, 0.417445,
        0.41745, 0.417455, 0.41746, 0.417465, 0.41747, 0.41748, 0.4175, 0.418, 0.42, 0.43,
    ] {
        let [prism, _] = tools(at, r, doc);
        let [want, _] = inside(r);
        for how in [BooleanOp::Subtract, BooleanOp::Intersect] {
            if let Some(x) = wrong(&body, &prism, how, want, 1e-8, doc) {
                bad.push(format!("{r} {how:?}: {x}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The crease's crossing a little past its end and the one where it leaves the round again are two
/// places on the prism's face only where the face's edge parts them; the whole rod holds both, and the
/// crease touches it. Nearer the end than two reaches the crossing is no place of its own either. The
/// bodies that read one lost: the prism's below 0.41744, the rod's to 0.417445 (row PF9899).
#[test]
fn a_crease_dipping_through_the_whole_rod_touches_it() {
    let doc = Document::default();
    let at = Stand::UPRIGHT;
    let body = rounded(at, doc);
    let (both, meet) = (BooleanOp::Union, BooleanOp::Intersect);
    let mut bad = Vec::new();
    for (r, prism_ops, rod_ops) in [
        (0.417435, &[both][..], &[both][..]),
        (0.41743625, &[meet], &[]),
        (0.4174375, &[meet], &[]),
        (0.41743875, &[meet], &[meet, both]),
        (0.41744, &[], &[both]),
        (0.41744125, &[], &[both]),
        (0.4174425, &[], &[both]),
        (0.41744375, &[], &[both]),
        (0.417445, &[both, meet], &[]),
    ] {
        let tools = tools(at, r, doc);
        let named = [("prism", prism_ops), ("rod", rod_ops)];
        for (((name, ops), tool), want) in named.into_iter().zip(&tools).zip(inside(r)) {
            for &how in ops {
                if let Some(x) = wrong(&body, tool, how, want, 1e-7, doc) {
                    bad.push(format!("{name} {r} {how:?}: {x}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The same part turned about none of its axes, and metres off the origin.
#[test]
fn a_crease_by_a_round_is_read_alike_where_the_part_stands() {
    let doc = Document::default();
    let mut bad = Vec::new();
    for (place, at) in [("turned", Stand::turned()), ("far", Stand::far())] {
        let body = rounded(at, doc);
        for r in [0.41744, 0.41745] {
            let [prism, _] = tools(at, r, doc);
            let [want, _] = inside(r);
            for how in [BooleanOp::Subtract, BooleanOp::Intersect] {
                if let Some(x) = wrong(&body, &prism, how, want, 1e-6, doc) {
                    bad.push(format!("{place} {r} {how:?}: {x}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
