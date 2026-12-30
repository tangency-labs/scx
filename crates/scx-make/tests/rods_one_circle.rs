// Written for solidcorex. Apache-2.0.
//! PF12532 (#3202): two bent rods that start from one circle and run off side by side, joined, cut
//! and intersected. Their tubes touch along the whole circle and cross from two of its points
//! (`scx_ssi`'s `ring_joint`), which was refused.
//!
//! Volumes: a rod is `pi r^2` times its centre line. The common part of two bends away from each
//! other in one plane is, at each height `z`, with `h = sqrt(r^2 - z^2)`, half the lens of two
//! circles of radius `A + h` and `B + h` whose centres are `A + B` apart ([`lens`]). For a second
//! bend turned about the rod it is an integral over the first rod's tube, worked out apart from the
//! kernel (each number to about 1e-7 of itself).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// Where the shared circle is: its centre, the first bend's way out from its axis, the rods' way.
#[derive(Clone, Copy)]
struct Stand {
    o: Point3,
    out: Vec3,
    along: Vec3,
}

const PLAIN: Stand = Stand {
    o: Point3::ORIGIN,
    out: Vec3::X,
    along: Vec3::Y,
};

fn turned() -> Stand {
    let along = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
    let out = along
        .cross(Vec3::new(0.2, 0.9, 0.4))
        .normalized()
        .unwrap()
        .as_vec();
    Stand {
        o: Point3::new(31.0, -47.0, 12.5),
        out,
        along,
    }
}

/// A rod of radius `r` that leaves the circle along the stand's `along` on a bend of `big`, its
/// axis `deg` about the rod from the first bend's, `turn` radians long.
fn rod(at: &Stand, big: f64, r: f64, deg: f64, turn: f64) -> Brep {
    let doc = Document::default();
    let third = at.out.cross(at.along);
    let out = match deg {
        0.0 => at.out,
        180.0 => -at.out,
        d => at.out * fmath::cos(d * PI / 180.0) + third * fmath::sin(d * PI / 180.0),
    };
    let disc = Region::new(
        vec![Segment::circle(
            Point2::new(big, 0.0),
            r,
            scx_planar::Sense::Forward,
        )],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    scx_make::revolve(
        &disc,
        &Frame::new(at.o - out * big, -at.along, out).unwrap(),
        scx_make::Turn::Partial {
            from: 0.0,
            to: turn,
        },
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Whether `u` is the order of the two walls at an edge, left open within 1e-4 of one of its ends.
/// Beside the two points where a cut's walls touch on their own crossing they part by the square of
/// the distance, about 1e-13 of a radian at 1e-5: less than the check can read on turned rods. A bend
/// cut by a straight rod is left so too.
fn beside_a_touch(body: &Brep, u: &Undecided) -> bool {
    let Undecided::RadialOrder { edge, at, .. } = u else {
        return false;
    };
    body.edges().any(|e| {
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return false;
        };
        e.id() == *edge && (at.lo - interval.min() < 1e-4 || interval.max() - at.hi < 1e-4)
    })
}

/// `op` on `a` and `b`: a clean solid, its volume and its number of faces.
fn made(name: &str, a: &Brep, b: &Brep, op: BooleanOp) -> (f64, usize) {
    let doc = Document::default();
    let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{name}, {op:?}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{name}, {op:?}: {found:?}");
    let open = |u: &Undecided| op == BooleanOp::Subtract && beside_a_touch(&body, u);
    assert!(
        found.undecided.iter().all(open),
        "{name}, {op:?}: {:?}",
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{name}, {op:?}");
    let volume = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (volume, body.faces().len())
}

/// Every operation and order on two rods whose common part is `common`, to `tol`.
fn all_of(name: &str, [a, b]: [&Brep; 2], [va, vb]: [f64; 2], common: f64, tol: f64) {
    let near = |what: &str, got: f64, want: f64| {
        assert!(
            (got - want).abs() <= tol,
            "{name}, {what}: {got}, want {want}"
        );
    };
    for (x, y, vx) in [(a, b, va), (b, a, vb)] {
        // the two walls and the two far ends: the shared circle's disc is inside
        let (v, faces) = made(name, x, y, BooleanOp::Union);
        near("join", v, va + vb - common);
        assert!(faces >= 4, "{name}: {faces} faces");
        near("cut", made(name, x, y, BooleanOp::Subtract).0, vx - common);
        near("common", made(name, x, y, BooleanOp::Intersect).0, common);
    }
}

/// The common part of two bends `a` and `b` away from each other in one plane (module docs).
fn lens(a: f64, b: f64, r: f64) -> f64 {
    let half_lens = |h: f64| {
        let (p, q, d) = (a + h, b + h, a + b);
        let x = (d * d + p * p - q * q) / (2.0 * d);
        let y = ((p - x) * (p + x)).max(0.0).sqrt();
        // each circle's segment past the common chord, the half of it on the rods' side
        let part = |p: f64, x: f64| 0.5 * (p * p * fmath::atan2(y, x) - x * y);
        part(p, x) + part(q, d - x)
    };
    // `z = r sin t`: smooth all the way, the ends too
    let n = 4000_u32;
    let step = PI / f64::from(n);
    (0..n)
        .map(|k| {
            let t = -FRAC_PI_2 + (f64::from(k) + 0.5) * step;
            half_lens(r * fmath::cos(t)) * r * fmath::cos(t) * step
        })
        .sum()
}

fn whole(big: f64, r: f64, turn: f64) -> f64 {
    PI * r * r * big * turn
}

/// The three joins of the issue, at the volumes worked out there by hand.
#[test]
fn half_turns_away_from_each_other() {
    for (a, b, r, common, joined) in [
        (75.0, 75.0, 1.5, 65.091_614, 3_265.899_871),
        (75.0, 60.0, 1.5, 61.415_717, 2_936.476_620),
        (20.0, 20.0, 3.0, 197.416_926, 3_355.640_658),
    ] {
        let v = [whole(a, r, PI), whole(b, r, PI)];
        assert!((lens(a, b, r) - common).abs() < 1e-5);
        assert!((v[0] + v[1] - common - joined).abs() < 1e-5);
        let rods = [rod(&PLAIN, a, r, 0.0, PI), rod(&PLAIN, b, r, 180.0, PI)];
        all_of(
            &format!("{a}/{b} r {r}"),
            [&rods[0], &rods[1]],
            v,
            lens(a, b, r),
            1e-4,
        );
    }
}

/// The second bend of 25 turned about the rod from the side of the first, of 40, on the world's axes
/// and off them: each as the integral has it (module docs).
#[test]
fn the_second_bend_turned_about_the_rod() {
    let v = [whole(40.0, 3.0, FRAC_PI_2), whole(25.0, 3.0, FRAC_PI_2)];
    for (stand, deg, common) in [
        (turned(), 0.0, 500.649_850),
        (PLAIN, 45.0, 361.690_109),
        (turned(), 135.0, 250.134_134),
    ] {
        let rods = [
            rod(&stand, 40.0, 3.0, 0.0, FRAC_PI_2),
            rod(&stand, 25.0, 3.0, deg, FRAC_PI_2),
        ];
        let name = format!("second bend at {deg}");
        all_of(&name, [&rods[0], &rods[1]], v, common, 1e-4);
    }
}

/// Two bends to one side that part by less than their tube over the whole quarter turn: the walls
/// cross along two curves that run from the circle to the far ends.
#[test]
fn two_bends_to_one_side_that_hardly_part() {
    let v = [whole(40.0, 3.0, FRAC_PI_2), whole(38.5, 3.0, FRAC_PI_2)];
    let rods = [
        rod(&PLAIN, 40.0, 3.0, 0.0, FRAC_PI_2),
        rod(&PLAIN, 38.5, 3.0, 0.0, FRAC_PI_2),
    ];
    all_of("one side", [&rods[0], &rods[1]], v, 1_527.934_743, 3e-4);
}

/// The outer of two bends to one side less the inner, a crescent whose walls part from the circle at
/// about 1e-7 of a radian: with exact proofs and with sampled ones its edges stay on the walls'
/// crossing. Sampled, the edge was drawn anew within the tolerance of both walls, 1.06e-5 aside of the
/// crossing, and the two walls crossed beside it.
#[test]
fn a_thin_crescent_keeps_its_walls_apart() {
    let doc = Document::default();
    let rods = [
        rod(&PLAIN, 75.0, 1.5, 0.0, FRAC_PI_2),
        rod(&PLAIN, 74.0, 1.5, 0.0, 2.0 * PI / 3.0),
    ];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&rods[0], &rods[1], BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{proofs:?}: {found:?}");
        assert!(
            found.undecided.iter().all(|u| beside_a_touch(&body, u)),
            "{proofs:?}: {found:?}"
        );
        // the edges between the two walls stand on the walls' crossing
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let walls = e
                .uses()
                .all(|u| matches!(u.face().surface(), scx_surface::Surface::Torus(_)));
            if !walls {
                continue;
            }
            for k in 1..2000_u32 {
                let s = f64::from(k) / 2000.0;
                let s = s * s * s;
                for t in [
                    interval.min() + s * (interval.max() - interval.min()),
                    interval.max() - s * (interval.max() - interval.min()),
                ] {
                    let q = curve.point(t);
                    if q.y < 1e-9 {
                        continue;
                    }
                    // At one height `z` a wall stands `+-sqrt(r^2 - z^2)` from its tube's middle, so
                    // where the two cross off the circle the two distances are opposite: a sheet
                    // that meets the walls steeply.
                    let off = |x: f64, y: f64| {
                        (fmath::hypot(x + 75.0, y) - 75.0) + (fmath::hypot(x + 74.0, y) - 74.0)
                    };
                    let turn = fmath::hypot(
                        (off(q.x + 1e-3, q.y) - off(q.x - 1e-3, q.y)) / 2e-3,
                        (off(q.x, q.y + 1e-3) - off(q.x, q.y - 1e-3)) / 2e-3,
                    );
                    let aside = (off(q.x, q.y) / turn).abs();
                    assert!(aside < 1e-5, "{proofs:?} at {q:?}: {aside:e} aside");
                }
            }
        }
    }
}
