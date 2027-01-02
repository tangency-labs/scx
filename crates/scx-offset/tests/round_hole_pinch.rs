// Written for solidcorex. Apache-2.0.
//! Round holes grown past their radius (row PF4659, the pin's #33289,
//! `offset_executive::tube_pinch`): the rounded outset by `d >= rho` of a body whose round
//! hole's rim tube pinches at the hole's axis. The wall's offset vanishes, the hole is filled,
//! and over each rim the outset keeps the tube's part `v in [pi/2, v*]`, `cos v* = -rho / d`:
//! the apple of the spindle torus of major radius `rho` and minor `d`, closing at the apex on
//! the axis `h* = sqrt(d^2 - rho^2)` above the rim's plane, the dimple above it left out.
//!
//! The closed forms are the pin's test's (the dimple's volume and the torus's area integrated
//! over the section, independently of the construction).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{asin, cos, sin};
use scx_offset::{Join, OffsetError, offset_sheet};
use scx_planar::Segment;
use scx_surface::{Definition, Generator, Revolution, Surface};

use crate::sc_b11::{block, cut, cylinder, extrude_xy, mm, p2, rel, sound, union, vol, with_cx};

/// The `(volume, area)` of the `a x b x c` block grown by a ball of radius `d`.
fn grown_box(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    (
        a * b * c
            + 2.0 * (a * b + b * c + c * a) * d
            + PI * (a + b + c) * d * d
            + 4.0 * PI * d * d * d / 3.0,
        2.0 * (a * b + b * c + c * a) + 2.0 * PI * (a + b + c) * d + 4.0 * PI * d * d,
    )
}

/// The dimple over one rim, `(volume, torus area)`, its floor at `u` above the rim's plane
/// where it is kept (above the apex): the space `r < rho`, `(rho - r)^2 + z^2 > d^2`,
/// `max(u, .) < z <= d`, and the torus's area from `v = pi/2` to where it ends.
fn dimple(rho: f64, d: f64, u: Option<f64>) -> (f64, f64) {
    let q = (d * d - rho * rho).max(0.0).sqrt();
    let phi = asin((rho / d).min(1.0));
    // the whole dimple: (pi rho^2 d) less the solid of revolution under the torus arc
    let whole = 2.0
        * PI
        * (d * rho * rho / 2.0 - rho / 2.0 * (rho * q + d * d * phi)
            + (d * d * d - q * q * q) / 3.0);
    let torus = |v: f64| 2.0 * PI * d * (rho * (v - PI / 2.0) - d * (1.0 - sin(v)));
    match u {
        Some(u) if u > q => {
            // cut at z = u: the torus to v_f = pi - asin(u / d), the floor's disc of radius r_f
            let vf = PI - asin(u / d);
            let rf = rho + d * cos(vf);
            // the volume between the torus and z = u over r < r_f: the integral of
            // 2 pi r (u - h(r)), h(r) = sqrt(d^2 - (rho - r)^2)
            let below = {
                // the antiderivative of (rho - t) sqrt(d^2 - t^2) in t = rho - r
                let f = |t: f64| {
                    let w = (d * d - t * t).max(0.0).sqrt();
                    rho * (t * w / 2.0 + d * d / 2.0 * asin((t / d).clamp(-1.0, 1.0)))
                        + w * w * w / 3.0
                };
                let integral = 2.0 * PI * (f(rho) - f(rho - rf));
                PI * rf * rf * u - integral
            };
            (whole - below, torus(vf))
        }
        _ => (whole, torus(PI / 2.0 + phi)),
    }
}

/// The plate `[-w/2, w/2]^2 x [0, t]` less the cylinder of radius `rho` on the z axis from
/// `z0` up past the top.
fn holed(w: f64, t: f64, rho: f64, z0: f64) -> Brep {
    let plate = block([-w / 2.0, -w / 2.0, 0.0], [w, w, t]);
    let drill = cylinder([0.0, 0.0, z0], [0.0, 0.0, 1.0], rho, t - z0 + 5.0);
    cut(&plate, &drill)
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The solid `b` grown by `d`, rounded (SolidCraft's `offset_solid`).
fn grown(b: &Brep, d: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| offset_sheet(b, mm(d), Join::Round, cx)).map(|done| done.body)
}

/// Holds `b` (the outset) to `(v, a)` and its dimples: the full check, `faces` spindle-torus
/// faces of radii `(rho, d)` (horn faces counted with them; the pin's `Torus` faces: scx holds a
/// spindle torus's apple as a revolution of its tube arc, one seamed face per dimple as the
/// pin's), and a vertex on the z axis at each of `apexes`.
fn assert_pinched(
    case: &str,
    b: &Brep,
    (v, a): (f64, f64),
    (rho, d): (f64, f64),
    faces: usize,
    apexes: &[f64],
) {
    sound(case, b);
    let (got_v, got_a) = (vol(b), area(b));
    assert!(rel(got_v, v) < 1e-9, "{case}: V {got_v} vs {v}");
    assert!(rel(got_a, a) < 1e-9, "{case}: A {got_a} vs {a}");
    let tori = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => {
                    tube(r).is_some_and(|(m, n)| (m - rho).abs() < 1e-9 && (n - d).abs() < 1e-9)
                }
                _ => false,
            },
            _ => false,
        })
        .count();
    assert_eq!(tori, faces, "{case}: torus faces");
    for &z in apexes {
        assert!(
            b.vertices().any(|x| {
                let p = x.point();
                (p.x * p.x + p.y * p.y).sqrt() < 1e-9 && (p.z - z).abs() < 1e-9
            }),
            "{case}: no apex at z {z}"
        );
    }
}

/// The major and minor radii of a revolved circle that meets its axis: a spindle torus's
/// ([`Revolution::spindle`]), or a horn torus's (`d == rho`, which `spindle` leaves out: its
/// tube's centre is its radius from the axis).
fn tube(r: &Revolution) -> Option<(f64, f64)> {
    if let Some(t) = r.spindle() {
        return Some((t.major().mm(), t.minor().mm()));
    }
    let Generator::Conic { origin, a, .. } = r.generator() else {
        return None;
    };
    let z = r.axis().as_vec();
    let w = origin - r.origin();
    Some(((w - z * w.dot(z)).length(), a.length()))
}

/// A through hole grown past its radius: a spindle (`d` 4 past `rho` 3), the horn (`d = rho`
/// 3) and the horn at a wider scale. Both rims dimple.
#[test]
fn a_through_hole_grown_past_its_radius_fills_and_dimples_both_rims() {
    for (w, t, rho, d, want) in [
        (
            20.0,
            4.0,
            3.0,
            4.0,
            (8_548.447_246_501_72, 2_430.166_661_073_631),
        ),
        (
            20.0,
            4.0,
            3.0,
            3.0,
            (6_300.904_006_357_122, 2_070.484_672_002_697_6),
        ),
        (
            60.0,
            4.0,
            20.0,
            20.0,
            (362_114.348_369_331_9, 29_124.708_959_805_027),
        ),
    ] {
        let (v0, a0) = grown_box(w, w, t, d);
        let (dv, ta) = dimple(rho, d, None);
        let derived = (v0 - 2.0 * dv, a0 - 2.0 * PI * rho * rho + 2.0 * ta);
        assert!(
            rel(derived.0, want.0) < 1e-12 && rel(derived.1, want.1) < 1e-12,
            "{derived:?}"
        );
        let x = holed(w, t, rho, -1.0);
        let case = format!("through rho {rho} d {d}");
        let o = grown(&x, d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let h = (d * d - rho * rho).sqrt();
        // one seamed face per rim, as the pin's (PF4825)
        assert_pinched(&case, &o, want, (rho, d), 2, &[t + h, -h]);
    }
}

/// A bore 8 deep in a block 10 high: its floor, raised to 4 below the top, is buried. A
/// recess 1 deep in a plate 4 high: its floor, raised to 3 above the top, is above the apex
/// (`h* = sqrt 7`), and the floor's disc of radius `3 - sqrt 7` is kept.
#[test]
fn a_blind_bore_and_a_recess_grown_past_their_radius() {
    let (rho, d) = (3.0f64, 4.0f64);
    let h = (d * d - rho * rho).sqrt();
    let x = holed(20.0, 10.0, rho, 2.0);
    let (v0, a0) = grown_box(20.0, 20.0, 10.0, d);
    let (dv, ta) = dimple(rho, d, Some(d - 8.0));
    let want = (v0 - dv, a0 - PI * rho * rho + ta);
    assert!(
        rel(want.0, 13_175.698_418_612_252) < 1e-12 && rel(want.1, 3_059.331_049_855_802_6) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("bore: {e:?}"));
    assert_pinched("bore", &o, want, (rho, d), 1, &[10.0 + h]);
    let x = holed(20.0, 4.0, rho, 3.0);
    let (v0, a0) = grown_box(20.0, 20.0, 4.0, d);
    let (dv, ta) = dimple(rho, d, Some(d - 1.0));
    let rf = rho - (d * d - 9.0f64).sqrt();
    let want = (v0 - dv, a0 - PI * rho * rho + ta + PI * rf * rf);
    assert!(
        rel(want.0, 8_554.149_195_314_04) < 1e-12 && rel(want.1, 2_428.382_592_429_648_6) < 1e-12,
        "{want:?}"
    );
    let o = grown(&x, d).unwrap_or_else(|e| panic!("recess: {e:?}"));
    assert_pinched("recess", &o, want, (rho, d), 1, &[]);
}

/// A through hole's rim with a 2 x 2 x 2 boss on the top 3.5 from the hole's axis, grown by
/// 4: the boss is within the distance of the dimple over the rim, so the hole is not this
/// event's. Its tube folds: refused as the fold, naming the largest distance short of the
/// hole's radius.
#[test]
fn a_boss_beside_a_pinched_rim_is_refused_as_the_fold() {
    let x = union(
        &holed(20.0, 4.0, 3.0, -1.0),
        &block([3.5, -1.0, 4.0], [2.0, 2.0, 2.0]),
    );
    let e = grown(&x, 4.0).unwrap_err();
    let OffsetError::TubeFolds {
        largest: Some(largest),
        ..
    } = e
    else {
        panic!("{e:?}");
    };
    let largest = largest.mm();
    assert!(largest < 3.0 && largest > 3.0 - 1e-3, "largest {largest}");
}

/// A plate with an elliptic hole (semi-axes 5 and 3) grown by 4: its rim is not a circle,
/// outside this event, and its outset stays refused.
#[test]
fn an_elliptic_rim_grown_past_its_curvature_stays_refused() {
    let (a, b) = (5.0, 3.0);
    let quarter = |(x0, y0): (f64, f64), (x1, y1): (f64, f64)| {
        Segment::conic(
            p2(a * x0, b * y0),
            p2(a * (x0 + x1), b * (y0 + y1)),
            p2(a * x1, b * y1),
            FRAC_1_SQRT_2,
        )
        .unwrap()
    };
    let ellipse = vec![
        quarter((1.0, 0.0), (0.0, 1.0)),
        quarter((0.0, 1.0), (-1.0, 0.0)),
        quarter((-1.0, 0.0), (0.0, -1.0)),
        quarter((0.0, -1.0), (1.0, 0.0)),
    ];
    let x = cut(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 4.0]),
        &extrude_xy(ellipse, -1.0, 5.0),
    );
    assert!(grown(&x, 4.0).is_err());
}

/// The work a grown solid says is on the balance of a caller that meters it, once: one with a hole that fills, the
/// reading of its dimples with it, and one grown piece by piece.
#[test]
fn a_grown_solid_is_paid_by_a_caller_that_meters_it() {
    let doc = Document::default();
    for x in [
        holed(20.0, 4.0, 3.0, -5.0),
        holed(20.0, 4.0, 3.0, 3.0),
        block([0.0; 3], [20.0, 20.0, 4.0]),
    ] {
        let mut own = PlainCx::new();
        let (cx, mut budget) = (&mut own.cx(&doc), Budget::unlimited());
        let grown = cx.metered(&mut budget, |cx| offset_sheet(&x, mm(4.0), Join::Round, cx));
        let Done { report, .. } = grown.unwrap();
        assert!(report.work > 0);
        assert_eq!(budget.used(), report.work);
    }
}

/// The work such an outset says is the least limit that makes it, the plane found over each rim and the
/// foot read on its skin with it: down to the apex, and down to a raised floor.
#[test]
fn a_hole_grown_past_its_radius_builds_on_the_work_it_says() {
    let doc = Document::default();
    for z0 in [-5.0, 3.0] {
        let x = holed(20.0, 4.0, 3.0, z0);
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_sheet(&x, mm(4.0), Join::Round, &mut own.cx(&doc));
            // counted only: nothing is made of the report here
            made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
                .map_err(|e| e.kind())
        };
        let (whole, work) = run(u64::MAX).unwrap();
        assert_eq!(run(work), Ok((whole, work)));
        assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
    }
}
