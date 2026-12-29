// Written for solidcorex. Apache-2.0.
//! Cuts of a body by a tool that meets only a ridge inside one of its faces, or is clear of it
//! (PF10912). The Boolean built them; the body's box ended below the ridge, so a caller that asks
//! the two boxes first took the tool as clear, and the cut was lost without an error. Each cut
//! that meets the ridge asks the box as such a caller does.
//!
//! Truth: the tent stands `h (1 - |s|)` high, `h = 1 - t^2`, at `(5 + 5 t, 5 + 5 s)`. What it holds
//! above the height `c` is `25 (h - c)^2 / h` for a unit of `t`, over `|t| < T = sqrt(1 - c)`:
//! `25 (2 T - 2 T^3 / 3 - 4 c T + 2 c^2 atanh T)`.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
// The integral the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_testkit::bodies::{net_lid, net_tube};

/// The solid under parabolas along `x`, each `z` of a pair `[v, z]` its middle control point, ruled
/// from one to the next, the net's lines evenly spaced over the 10 x 10 square of `stand`.
fn ruled(lines: &[[f64; 2]], stand: &Frame) -> Brep {
    let doc = Document::default();
    let smooth = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let (from, to) = (lines[0][0], lines[lines.len() - 1][0]);
    let mut knots = vec![from];
    knots.extend(lines.iter().map(|l| l[0]));
    knots.push(to);
    let creased = KnotVector::new(1, knots).unwrap();
    let step = 10.0 / (lines.len() - 1) as f64;
    let mut rows = Vec::new();
    for i in 0..3 {
        for (j, &[_, z]) in lines.iter().enumerate() {
            let z = if i == 1 { z } else { 0.0 };
            let p = stand.to_world(Point3::new(5.0 * f64::from(i), step * j as f64, z));
            rows.push([p.x, p.y, p.z]);
        }
    }
    let net = Net::new(3, lines.len(), rows).unwrap();
    let net = NurbsSurface::new(smooth, creased, net, None).unwrap();
    let whole = [[0.0, from], [1.0, from], [1.0, to], [0.0, to]];
    let floor = Frame::new(stand.origin(), -*stand.z(), *stand.x()).unwrap();
    let (draft, _) = net_lid(&net, &whole, Some(floor), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The tent over the 10 x 10 square, 1 high, its ridge at the knot `at` of `v`.
fn tent(at: f64) -> Brep {
    ruled(&[[0.0, 0.0], [at, 2.0], [1.0, 0.0]], &Frame::WORLD)
}

/// The top of the body's box.
fn top(b: &Brep, proofs: Proofs) -> f64 {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let held = scx_bodyq::tight_body_box(b, &mut cx).unwrap();
    held.max().z
}

/// The box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    block_on(&Frame::WORLD, lo, hi)
}

/// The box from `lo` to `hi` of `stand`.
fn block_on(stand: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|k| Length::from_mm(hi[k] - lo[k]));
    let corner = stand.to_world(Point3::new(lo[0], lo[1], lo[2]));
    let at = Frame::new(corner, *stand.z(), *stand.x()).unwrap();
    scx_testkit::bodies::made::block(&at, size, &Document::default())
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    combined(a, b, BooleanOp::Subtract, proofs)
}

fn combined(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The volume and the area as SolidCraft measures them, to 1e-9 of themselves.
fn measure(b: &Brep) -> [f64; 2] {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let m = scx_mass::mass(b, &spec, &mut Scratch::new(), &mut budget, &stop).unwrap();
    [m.volume, m.area]
}

fn volume(b: &Brep) -> f64 {
    measure(b)[0]
}

#[test]
fn a_cut_that_meets_only_the_ridge_takes_the_top_off() {
    let c: f64 = 0.9;
    let t = (1.0 - c).sqrt();
    let above = 25.0 * (2.0 * t - 2.0 * t.powi(3) / 3.0 - 4.0 * c * t + 2.0 * c * c * t.atanh());
    let tool = block([3.0, 4.0, c], [7.0, 6.0, 2.0]);
    for at in [0.25, 0.3, 0.5] {
        let body = tent(at);
        let whole = volume(&body);
        // `50 (1 - t^2) / 2` for a unit of `t`: `25 (2 - 2 / 3)`
        assert!((whole - 100.0 / 3.0).abs() < 1e-4, "ridge at {at}: {whole}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            assert!(top(&body, proofs) >= 1.0, "ridge at {at}");
            let left = cut(&body, &tool, proofs);
            let gone = whole - volume(&left);
            assert!(
                (gone - above).abs() < 1e-4,
                "ridge at {at}: {gone} for {above}"
            );
            assert_eq!(left.faces().count(), 3, "ridge at {at}");
        }
    }
}

#[test]
fn a_tool_clear_of_the_ridge_takes_nothing() {
    let tool = block([3.0, 4.0, 1.001], [7.0, 6.0, 2.0]);
    for at in [0.25, 0.3, 0.5] {
        let body = tent(at);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let left = cut(&body, &tool, proofs);
            assert_eq!(left.faces().count(), 2, "ridge at {at}");
            assert_eq!(left.edges().count(), 4, "ridge at {at}");
        }
    }
}

/// The lens the fault was reported on, in `n` chords: parabolas over the square of `stand`, their
/// heights a sine. With it what it holds in all, and above the height 0.8 over `x` and `y` from 4 to
/// 6, where `n` has a chord line at either end. The lines' knots run from `from` to `from + 1`.
fn lens(n: u16, stand: &Frame, from: f64) -> (Brep, f64, f64) {
    let heights: Vec<f64> = (0..=n)
        .map(|j| (2e6 * (core::f64::consts::PI * f64::from(j) / f64::from(n)).sin()).round() / 1e6)
        .collect();
    let lines: Vec<[f64; 2]> = (0..=n)
        .zip(&heights)
        .map(|(j, &z)| [f64::from(j) / f64::from(n) + from, z])
        .collect();
    // A parabola of middle control point `h` holds `10 h (x^2 - 2 x^3 / 3)` below `10 x`, and
    // between two lines the heights are straight.
    let below = |x: f64| 10.0 * x * x * (1.0 - 2.0 * x / 3.0);
    let under = |x: [f64; 2], y: core::ops::Range<u16>| {
        let across: f64 = y
            .map(usize::from)
            .map(|j| (heights[j] + heights[j + 1]) * 5.0 / f64::from(n))
            .sum();
        (below(x[1]) - below(x[0])) * across
    };
    // (it is above 0.8 over the whole of that foot: 0.96 times 0.95 at a corner)
    let above = under([0.4, 0.6], 2 * n / 5..3 * n / 5) - 4.0 * 0.8;
    (ruled(&lines, stand), under([0.0, 1.0], 0..n), above)
}

/// The reported cut: a tool that meets only the middle of the lens.
#[test]
fn a_lens_ruled_through_a_hundred_parabolas_is_cut_at_its_top() {
    let (body, whole, above) = lens(100, &Frame::WORLD, 0.0);
    let tool = block([4.0, 4.0, 0.8], [6.0, 6.0, 3.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(top(&body, proofs) >= 1.0);
        let left = cut(&body, &tool, proofs);
        assert_eq!(left.faces().count(), 7);
        let left = volume(&left);
        assert!((left - (whole - above)).abs() < 1e-6, "{left}");
        assert!((left - 41.756_081_138_667).abs() < 1e-6, "{left}");
    }
}

/// Two walls of the tool run along creases of the lens. A sampled cut's edge there is a little off
/// the face, and its trim rounds to either side of the crease: what lies between the two is measured
/// from one side of it (PF11304; the measure gave up). So where the crease is the knot 0, on which a
/// trim's `v` has no size of its own to round by.
#[test]
fn a_cut_along_a_crease_is_measured() {
    let far = Point3::new(1e3, -2e3, 5e2);
    let lean = Vec3::new(1.0, 2.0, 3.0);
    let stands = [
        ("plain", Frame::WORLD, 0.0),
        ("far", Frame::new(far, Vec3::Z, Vec3::X).unwrap(), 0.0),
        (
            "turned",
            Frame::new(Point3::ORIGIN, lean, Vec3::X).unwrap(),
            0.0,
        ),
        (
            "turned and far",
            Frame::new(far, lean, Vec3::X).unwrap(),
            0.0,
        ),
        ("at the knot 0", Frame::WORLD, -0.4),
        (
            "at the knot 0, turned and far",
            Frame::new(far, lean, Vec3::X).unwrap(),
            -0.4,
        ),
    ];
    for (name, stand, from) in &stands {
        for n in [5, 10, 50] {
            let (body, whole, above) = lens(n, stand, *from);
            let tool = block_on(stand, [4.0, 4.0, 0.8], [6.0, 6.0, 3.0]);
            let held = 2.0 * 2.0 * 2.2;
            for (op, want) in [
                (BooleanOp::Subtract, whole - above),
                (BooleanOp::Union, whole + held - above),
                (BooleanOp::Intersect, above),
            ] {
                let [proved, sampled] = [Proofs::Prove, Proofs::Sample]
                    .map(|proofs| measure(&combined(&body, &tool, op, proofs)));
                for [v, _] in [proved, sampled] {
                    assert!((v - want).abs() < 2e-5, "{name} {n} {op:?}: {v} for {want}");
                }
                let [a, b] = [proved[1], sampled[1]];
                assert!((a - b).abs() < 2e-4, "{name} {n} {op:?}: areas {a} and {b}");
            }
        }
    }
}

/// A square tube 10 high round `z`, closed round `u`, whose corners bulge from 5 out to 7 half way
/// up; the corner on the `+x` side is the net's line `u = at`.
fn ring(at: usize) -> NurbsSurface<3> {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut rows = Vec::new();
    for i in 0..5 {
        let (x, y) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][(i + 4 - at) % 4];
        for (r, z) in [(5.0, 0.0), (9.0, 5.0), (5.0, 10.0)] {
            rows.push([r * x, r * y, z]);
        }
    }
    let net = NurbsSurface::new(u, v, Net::new(5, 3, rows).unwrap(), None).unwrap();
    net.with_period(ParamAxis::U).unwrap()
}

/// PF11373: a closed tube and a box that reaches only the corner on its `+x` side, that corner on
/// the cut and on the lines 1 and 3 (on the line 2 the cut is refused, PF11375). At the height
/// `10 t` the tube is the square of half diagonal `r = 5 + 8 t (1 - t)`, and what stands beyond
/// `x = 6.5` has the area `(r - 6.5)^2`.
#[test]
fn a_cut_that_meets_only_the_corner_of_a_closed_wall() {
    let doc = Document::default();
    let floor = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
    let roof = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let tool = block([6.5, -4.0, 1.0], [9.0, 4.0, 9.0]);
    let (whole, above, held) = (2428.0 / 3.0, 2.0 / 3.0, 160.0);
    for at in [0, 1, 3] {
        let tube = net_tube(&ring(at), [floor, roof], &doc).unwrap();
        let tube = tube.finish(&doc).unwrap().0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let reach = scx_bodyq::tight_body_box(&tube, &mut cx).unwrap().max().x;
            assert!((7.0..7.0 + 3e-5).contains(&reach), "{at}: {reach}");
            for (op, want) in [
                (BooleanOp::Subtract, whole - above),
                (BooleanOp::Union, whole + held - above),
                (BooleanOp::Intersect, above),
            ] {
                let [v, _] = measure(&combined(&tube, &tool, op, proofs));
                assert!((v - want).abs() < 2e-5, "{at} {op:?}: {v} for {want}");
            }
        }
    }
}

/// The creases a check lists, and the rest of its list.
fn listed(found: scx_check::Findings) -> (usize, Vec<scx_check::Finding>) {
    let all = found.list.len();
    let crease = |f: &scx_check::Finding| match f {
        scx_check::Finding::SurfaceFlaw { flaw, .. } => {
            matches!(flaw, scx_surface::Flaw::Crease { .. })
        }
        _ => false,
    };
    let rest: Vec<_> = found.list.into_iter().filter(|f| !crease(f)).collect();
    (all - rest.len(), rest)
}

/// The tent's own check names its crease, and so does the check of what a cut leaves of it; the new
/// edges that cross the crease turn there as their crossing does and are not named (PF11407). The
/// check of the cut as an edit of the tent does not name the crease again (PF11304): the tent had it.
/// Against the other operand, which has not that surface, it is named.
#[test]
fn a_cut_over_a_crease_is_named_for_the_crease_alone() {
    let block = block([4.0, 4.0, -1.0], [6.0, 6.0, 2.0]);
    let (full, edited) = (scx_check::Scope::Full, scx_check::Scope::Feature);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for at in [0.3, 0.5] {
            let tent = tent(at);
            let alone = scx_check::check(&tent, &mut cx, full).unwrap();
            assert_eq!(listed(alone), (1, vec![]));
            for (a, b, op) in [
                (&tent, &block, BooleanOp::Subtract),
                (&tent, &block, BooleanOp::Union),
                (&tent, &block, BooleanOp::Intersect),
                // the tool's crease, on a face it gives the block
                (&block, &tent, BooleanOp::Subtract),
            ] {
                let made = combined(a, b, op, proofs);
                let whole = scx_check::check(&made, &mut cx, full).unwrap();
                assert_eq!(listed(whole), (1, vec![]), "{proofs:?} {at} {op:?}");
                let since_tent = scx_check::check_edit(&made, &tent, &mut cx, edited).unwrap();
                assert_eq!(listed(since_tent), (0, vec![]), "{proofs:?} {at} {op:?}");
                let since_block = scx_check::check_edit(&made, &block, &mut cx, edited).unwrap();
                assert_eq!(listed(since_block), (1, vec![]), "{proofs:?} {at} {op:?}");
            }
        }
    }
}

/// Two walls of the tool cross nine creases of the lens each, every one a turn of about a degree.
#[test]
fn a_cut_over_many_creases_is_named_for_the_crease_alone() {
    let (body, _, _) = lens(50, &Frame::WORLD, 0.0);
    let tool = block([4.1, 4.1, 0.8], [5.9, 5.9, 3.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = combined(&body, &tool, BooleanOp::Subtract, proofs);
        let whole = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
        assert_eq!(listed(whole), (1, vec![]), "{proofs:?}");
    }
}

/// Crossings that meet the crease aslant, on a turned box, and curved, on a rod.
#[test]
fn a_slanted_or_a_round_cut_over_a_crease_is_named_for_the_crease_alone() {
    let aslant = Frame::new(
        Point3::new(5.0, 5.0, 0.0),
        Vec3::Z,
        Vec3::new(3.0, 1.0, 0.0),
    )
    .unwrap();
    let turned = block_on(&aslant, [-1.0, -1.0, -1.0], [1.0, 1.0, 2.0]);
    let foot = Frame::new(Point3::new(5.0, 4.7, -1.0), Vec3::Z, Vec3::X).unwrap();
    let [radius, height] = [1.5, 3.0].map(Length::from_mm);
    let rod = scx_testkit::bodies::made::cylinder(&foot, radius, height, &Document::default())
        .unwrap()
        .body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for at in [0.3, 0.5] {
            for (name, tool) in [("turned", &turned), ("rod", &rod)] {
                for op in [BooleanOp::Subtract, BooleanOp::Union, BooleanOp::Intersect] {
                    let made = combined(&tent(at), tool, op, proofs);
                    let whole = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
                    assert_eq!(listed(whole), (1, vec![]), "{name} {proofs:?} {at} {op:?}");
                }
            }
        }
    }
}
