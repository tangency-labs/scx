// Written for solidcorex. Apache-2.0.
//! #19680: a hole whose wall passes a hair from an extruded spline's seam (the pin's
//! `a_hole_whose_wall_passes_a_hair_from_an_extruded_splines_seam_leaves_one_valid_body`,
//! `issue_19680s_second_hole_is_cut_beside_the_first_holes_thin_wall` and
//! `a_hole_run_on_above_the_top_a_hair_inside_an_extruded_splines_seam_is_cut`;
//! `scx_boolean`'s `seam_strip`, PF1860).
//!
//! The part is a 2 mm extrusion of the closed spline the pin's test fits through (2, 0),
//! (1.51, 1.14), ... closed at (2, 0), one spline wall whose seam is the line through (2, 0).
//! The hole, radius 0.145, passes `d` inside the seam: its wall meets the spline wall in a line
//! L1 7.8e-5 from the seam (at d = 1e-5), the strip between them within the band of both
//! surfaces, so the seam stands for L1. Closed form: the outline's area by Green's theorem over
//! its cubic pieces, less the hole's disc past the lens outside the outline (Green's theorem
//! again), the hole 1 mm deep; within the wall left between L1 and the seam, `d` times L1's
//! distance from the seam over the 1 mm height (and the integration's 1e-9 for the run-on).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};

type B = [[f64; 2]; 4];

fn outline() -> Vec<B> {
    let p = [
        (2.0, 0.0),
        (1.51, 1.14),
        (0.0, 1.35),
        (-1.51, 1.14),
        (-2.0, 0.0),
        (-1.31, -0.986),
        (0.0, -1.65),
        (1.31, -0.986),
        (2.0, 0.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    fit_beziers(&p, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|b| b.map(|q| [q.x, q.y]))
        .collect()
}

fn bezier_at(b: &B, t: f64) -> ([f64; 2], [f64; 2]) {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let dw = [
        -3.0 * s * s,
        3.0 * s * (s - 2.0 * t),
        3.0 * t * (2.0 * s - t),
        3.0 * t * t,
    ];
    let (mut p, mut d) = ([0.0; 2], [0.0; 2]);
    for i in 0..4 {
        for k in 0..2 {
            p[k] += w[i] * b[i][k];
            d[k] += dw[i] * b[i][k];
        }
    }
    (p, d)
}

fn green(b: &B, t0: f64, t1: f64) -> f64 {
    let g: f64 = 0.6;
    let g = g.sqrt();
    let (mid, half) = (0.5 * (t0 + t1), 0.5 * (t1 - t0));
    [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)]
        .iter()
        .map(|&(x, w)| {
            let (p, d) = bezier_at(b, mid + half * x);
            w * half * 0.5 * (p[0] * d[1] - p[1] * d[0])
        })
        .sum()
}

fn crossings(b: &B, c: [f64; 2], r: f64) -> Vec<f64> {
    let f = |t: f64| {
        let (p, _) = bezier_at(b, t);
        let (dx, dy) = (p[0] - c[0], p[1] - c[1]);
        dx * dx + dy * dy - r * r
    };
    let n = 1 << 17;
    let mut roots = Vec::new();
    for i in 0..n {
        let (mut lo, mut hi) = (f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n));
        if f(lo).signum() == f(hi).signum() {
            continue;
        }
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if f(m).signum() == f(lo).signum() {
                lo = m;
            } else {
                hi = m;
            }
        }
        roots.push(0.5 * (lo + hi));
    }
    roots
}

fn part(pieces: &[B], doc: Document) -> Brep {
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let segs: Vec<Segment> = pieces
        .iter()
        .map(|b| Segment::cubic(pt(b[0]), pt(b[1]), pt(b[2]), pt(b[3])))
        .collect();
    let joins = vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()];
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    scx_make::extrude_joined(
        &r,
        &joins,
        &f,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn hole(c: [f64; 2], r: f64, z: f64, h: f64, seam: f64, doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], z),
        Vec3::Z,
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn closed_form(pieces: &[B], c: [f64; 2], r: f64) -> (f64, [f64; 2]) {
    let area: f64 = pieces.iter().map(|b| green(b, 0.0, 1.0)).sum();
    let last = pieces.last().unwrap();
    let roots = crossings(last, c, r);
    assert_eq!(roots.len(), 2, "{roots:?}");
    let (t1, t2) = (roots[0], roots[1]);
    let angle = |t: f64| {
        let (p, _) = bezier_at(last, t);
        fmath::atan2(p[1] - c[1], p[0] - c[0])
    };
    let (phi1, phi2) = (angle(t1), angle(t2));
    let along_arc = 0.5
        * (r * r * (phi1 - phi2)
            + r * (c[0] * (fmath::sin(phi1) - fmath::sin(phi2))
                - c[1] * (fmath::cos(phi1) - fmath::cos(phi2))));
    let lens = (green(last, t1, t2) + along_arc).abs();
    (2.0 * area - (PI * r * r - lens), bezier_at(last, t2).0)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn sub(a: &Brep, b: &Brep, doc: Document) -> Result<Brep, String> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The cut checked clean, one solid, its volume within `wall` of `want`.
fn holds(tag: &str, cut: Result<Brep, String>, want: f64, wall: f64, doc: Document) -> f64 {
    let b = cut.unwrap_or_else(|e| panic!("{tag}: {e}"));
    let found = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    // At w = 2e-5 the wall left inside the seam is the summed reaches (2e-5) wide: its edge
    // along the rim, split at the seam, reads at the allowance, undecided (PF2767). That wall
    // is above the resolution and stays (12-10 sub-resolution ruling); PF2816 moves the
    // check's bar to max(res, acc1, acc2) (with PF2788), after which it reads clean.
    if tag == "w=0.00002" {
        assert!(found.list.is_empty(), "{tag}: {:?}", found.list);
        assert!(
            matches!(
                found.undecided.as_slice(),
                [scx_check::Undecided::EdgeAlongChain {
                    why: scx_check::Why::AtAllowance,
                    ..
                }]
            ),
            "{tag}: {:?}",
            found.undecided
        );
    } else {
        assert!(found.is_clean(), "{tag}: {:?}", found.list);
    }
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1, "{tag}");
    let v = volume(&b);
    assert!(
        (v - want).abs() <= wall,
        "{tag}: volume {v}, closed form {want}, wall {wall}"
    );
    v
}

/// The first hole at `d` inside the seam: the cut, the closed form and the wall's bound.
fn first_hole(d: f64, doc: Document) -> (Result<Brep, String>, f64, f64) {
    let pieces = outline();
    let r = 0.145;
    let c = [1.855 - d, 0.0];
    let (want, l1) = closed_form(&pieces, c, r);
    let wall = d * fmath::hypot(2.0 - l1[0], l1[1]);
    let cut = sub(&part(&pieces, doc), &hole(c, r, 1.0, 1.0, 0.6131, doc), doc);
    (cut, want, wall)
}

/// The pin refuses d = 1.5e-5 (`LoopLeftOpen`); scx builds it, the strip there wider than
/// the band allows the seam to stand for, the section kept: beyond the pin, at the closed
/// form.
#[test]
fn a_hole_whose_wall_passes_a_hair_from_an_extruded_splines_seam_leaves_one_valid_body() {
    let doc = Document::default();
    for d in [5e-6, 1e-5, 1.5e-5] {
        let (cut, want, wall) = first_hole(d, doc);
        holds(&format!("d={d}"), cut, want, wall, doc);
    }
}

/// After the first hole, a second of radius 0.12, 0.8 deep at the outline's centre, from
/// z = 1.2 up through the top, well inside the outline: it takes its whole cylinder.
#[test]
fn a_second_hole_is_cut_beside_the_first_holes_thin_wall() {
    let doc = Document::default();
    for d in [5e-6, 1e-5] {
        let (cut, first, wall) = first_hole(d, doc);
        let cut = cut.unwrap_or_else(|e| panic!("{d}: {e}"));
        let want = first - PI * 0.12 * 0.12 * 0.8;
        let second = hole([0.0, 0.0], 0.12, 1.2, 0.8, 0.0, doc);
        holds(
            &format!("d={d}, second"),
            sub(&cut, &second, doc),
            want,
            wall,
            doc,
        );
    }
}

/// The hole command's tool, run on 0.1 above the top, its wall `w` inside the seam point;
/// moved out, more of the bore lies past the outline and the body keeps more. At w = 0 the
/// hole's wall passes through the seam point, so the two walls meet along the spline wall's
/// seam (its rim) and again about 0.038 away across its last piece; the pin cuts it, and so does scx
/// since the field trace splits toward a rim span (PF1861).
#[test]
fn a_hole_run_on_above_the_top_a_hair_inside_an_extruded_splines_seam_is_cut() {
    let doc = Document::default();
    let pieces = outline();
    let p = part(&pieces, doc);
    let r = 0.145;
    let mut last = f64::NEG_INFINITY;
    for w in [4e-5, 3e-5, 2e-5, 1e-5, 0.0] {
        let c = [2.0 - w - r, 0.0];
        let (want, l1) = closed_form(&pieces, c, r);
        let wall = w * fmath::hypot(2.0 - l1[0], l1[1]) + 1e-9;
        let h = hole(c, r, 1.0, 1.1, 0.613, doc);
        let v = holds(&format!("w={w}"), sub(&p, &h, doc), want, wall, doc);
        assert!(v > last, "{w}: {v} after {last}");
        last = v;
    }
}
