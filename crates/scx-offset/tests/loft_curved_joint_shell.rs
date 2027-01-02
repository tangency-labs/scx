// Written for solidcorex. Apache-2.0.
//! Lofts through three sections, shelled with an end open (row `PF12207`). The walls are tangent
//! to each other along their joints and curved along the loft, so past the open end a joint's
//! offset runs on along the walls' own continuation and not along the joint's end tangent. Run on
//! along the tangent it ended short of the opening, and the shell was a defect: a wall's loop open
//! in `(u, v)` by an amount that grew with the wall.
//!
//! Truth ([`shell_volume`]): the sections are slots, `half` long each side of the middle and
//! `radius` round, all of one shape, so the skin runs between like points of them, and the first
//! and the last alike, so its middle section is half way along it: both sizes are quadratics of the
//! height. The end's wall at the angle `a` is
//! `((half + radius cos a), radius sin a, z)`, its normal along `(cos a, sin a, -g)` with
//! `g = half' cos a + radius'`; the straight walls are its lines at a right angle run across. The
//! level sections of the cavity are integrated from that, with nothing of the kernel in it.

#![allow(clippy::unwrap_used, clippy::panic)] // test

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;

/// The height of every loft here.
const H: f64 = 18.0;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn slot(half: f64, radius: f64) -> Vec<Segment> {
    let p = Point2::new;
    let end = |x: f64, from: f64| {
        let (a, b) = (p(x, from * radius), p(x, -from * radius));
        Segment::arc(p(x, 0.0), a, b, Sense::Forward)
    };
    vec![
        Segment::line(p(-half, -radius), p(half, -radius)),
        end(half, -1.0),
        Segment::line(p(half, radius), p(-half, radius)),
        end(-half, 1.0),
    ]
}

fn through(sections: Vec<(Frame, Vec<Segment>)>) -> Brep {
    let sections: Vec<Section> = sections
        .into_iter()
        .map(|(at, of)| {
            let joins = vec![false; of.len()];
            Section::new(at, of).with_joins(joins)
        })
        .collect();
    let made = run(Proofs::Prove, |cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
    });
    made.unwrap().body
}

/// The flat ends asked for, by whether each is the top one.
fn ends(b: &Brep, open: &[bool]) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => open.contains(&(p.frame().origin().z > 0.5 * H)),
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// `b` shelled `t` thick inward, a clean solid, under both proofs; its volumes.
fn shelled(b: &Brep, open: &[bool], t: f64) -> [f64; 2] {
    let open = ends(b, open);
    [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let made = run(proofs, |cx| {
            shell(b, &open, Length::from_mm(-t), Join::Extend, cx)
        })
        .unwrap_or_else(|e| panic!("wall {t} {proofs:?}: {e}"))
        .body;
        let found = run(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert_eq!(found.class, Class::Solid, "wall {t} {proofs:?}");
        assert!(found.is_clean(), "wall {t} {proofs:?}: {found:?}");
        vol(&made)
    })
}

/// The quadratic through `ends` at 0 and `H` and `middle` between them, and its slope, at `z`.
fn quadratic(ends: f64, middle: f64, z: f64) -> (f64, f64) {
    let bend = 4.0 * (ends - middle) / (H * H);
    (
        middle + bend * (z - 0.5 * H) * (z - 0.5 * H),
        bend * (2.0 * z - H),
    )
}

/// The area inside the walls of the loft through slots `ends` and `middle` (half length, radius)
/// moved in by `t`, at the height `at`.
fn area(ends: [f64; 2], middle: [f64; 2], t: f64, at: f64) -> f64 {
    const N: u32 = 512;
    let point = |a: f64| {
        let (s, c) = sin_cos(a);
        let mut z = at;
        // the wall's point whose offset is at that height: a contraction for these slopes
        for _ in 0..60 {
            let g = quadratic(ends[0], middle[0], z).1 * c + quadratic(ends[1], middle[1], z).1;
            z = at - t * g / (1.0 + g * g).sqrt();
        }
        let ((half, dh), (radius, dr)) = (
            quadratic(ends[0], middle[0], z),
            quadratic(ends[1], middle[1], z),
        );
        let g = dh * c + dr;
        let r = radius - t / (1.0 + g * g).sqrt();
        (half + r * c, r * s)
    };
    // a quarter of the section, by the trapezoid rule and one step of Richardson's
    let quarter = |n: u32| {
        let step = core::f64::consts::FRAC_PI_2 / f64::from(n);
        let mut sum = 0.0;
        let mut p = point(0.0);
        for i in 1..=n {
            let q = point(step * f64::from(i));
            sum += 0.5 * (p.0 * q.1 - q.0 * p.1);
            p = q;
        }
        sum + 0.5 * p.0 * p.1
    };
    4.0 * (4.0 * quarter(2 * N) - quarter(N)) / 3.0
}

/// The volume of the shell `t` thick of that loft, its floor and its roof as thick where not open.
fn shell_volume(ends: [f64; 2], middle: [f64; 2], open: &[bool], t: f64) -> f64 {
    // Simpson's rule: the areas are smooth in the height
    let between = |lo: f64, hi: f64, t: f64| {
        const N: u32 = 64;
        let step = (hi - lo) / f64::from(N);
        let sum: f64 = (0..=N)
            .map(|i| {
                let w = match i {
                    0 | N => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * area(ends, middle, t, lo + step * f64::from(i))
            })
            .sum();
        sum * step / 3.0
    };
    let lo = if open.contains(&false) { 0.0 } else { t };
    let hi = if open.contains(&true) { H } else { H - t };
    between(0.0, H, 0.0) - between(lo, hi, t)
}

fn slots(ends: [f64; 2], middle: [f64; 2]) -> Brep {
    through(
        [(0.0, ends), (0.5 * H, middle), (H, ends)]
            .map(|(z, [half, radius])| (level(z), slot(half, radius)))
            .into(),
    )
}

/// A slot loft that is widest half way up, open at the top, at the bottom and at both.
#[test]
fn a_loft_curved_along_its_joints_shells_open_to_its_integrated_volume() {
    let (ends, middle) = ([6.0, 8.0], [7.5, 10.0]);
    let body = slots(ends, middle);
    for (open, t) in [
        (&[true][..], 0.3),
        (&[true][..], 2.0),
        (&[false][..], 1.0),
        (&[true, false][..], 1.0),
    ] {
        let truth = shell_volume(ends, middle, open, t);
        for v in shelled(&body, open, t) {
            let off = (v - truth).abs() / truth;
            assert!(off < 2e-6, "{open:?} wall {t}: {v} for {truth}");
        }
    }
}
