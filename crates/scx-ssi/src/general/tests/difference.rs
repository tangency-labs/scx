// Written for solidcorex. Apache-2.0.
//! The difference of two spindle tori's forms (rows PF7135, PF7136): the cubic against the two
//! quartics exactly, its enclosures, the order and the signs, and the traces made on it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Definition, SpindlePart, Surface};

use super::super::{NodeKind, OnSurface, Traced, intersect_spindles};
use super::*;
use crate::error::{Refusal, SsiError};

/// The user's spindle: an arc of radius 109/6 about a centre 91/6 off its chord, 20 long.
const BIG: f64 = 91.0 / 6.0;
const SMALL: f64 = 109.0 / 6.0;

fn torus(o: [f64; 3], a: [f64; 3], major: f64, minor: f64) -> SpindleTorus {
    SpindleTorus {
        origin: Point3::new(o[0], o[1], o[2]),
        axis: Vec3::new(a[0], a[1], a[2]),
        major,
        minor,
        part: TorusPart::Lemon,
        within: 0.0,
    }
}

/// The two spindles of the saved file (its solved values, 0.45 um off z, 45 degrees turned).
fn saved() -> SpindlePair {
    SpindlePair::new(
        [
            torus(
                [-1.196988471882654e-13, 0.0, -6.217248937900877e-14],
                [-4.4999999957578967e-5, 0.0, 0.9999999989875],
                15.166666682021013,
                18.16666667948539,
            ),
            torus(
                [
                    -8.463986889833963e-14,
                    -8.463986889833963e-14,
                    -6.217248937900877e-14,
                ],
                [
                    -3.181980512339844e-5,
                    -3.181980512339843e-5,
                    0.9999999989875,
                ],
                15.166666682021015,
                18.16666667948539,
            ),
        ],
        [0.0; 2],
    )
    .unwrap()
}

/// `N F` of `t` at the exact point `x`, `N` its axis's squared length, exactly.
fn quartic(t: &SpindleTorus, x: [f64; 3]) -> Expansion {
    let ex = Expansion::of;
    let w = [
        Expansion::difference(x[0], t.origin.x),
        Expansion::difference(x[1], t.origin.y),
        Expansion::difference(x[2], t.origin.z),
    ];
    let a = [ex(t.axis.x), ex(t.axis.y), ex(t.axis.z)];
    let (ww, h, aa) = (dot(&w, &w), dot(&a, &w), dot(&a, &a));
    let r2 = ex(t.major).mul(&ex(t.major));
    let s = ww.add(&r2).sub(&ex(t.minor).mul(&ex(t.minor)));
    let rho = ww.mul(&aa).sub(&h.mul(&h));
    s.mul(&s).mul(&aa).sub(&ex(4.0).mul(&r2).mul(&rho))
}

/// A few points of all sizes about the pair, reproducible.
fn points() -> Vec<[f64; 3]> {
    let mut seed = 0x9e37_79b9_u32;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        f64::from(seed) / f64::from(u32::MAX) * 2.0 - 1.0
    };
    (0..60)
        .map(|k| {
            let s = [3.0, 10.0, 40.0][k % 3];
            [s * next(), s * next(), s * next()]
        })
        .collect()
}

/// Pairs that differ in all seven numbers, from square axes to a hair, with the saved one.
fn pairs() -> Vec<SpindlePair> {
    let a = torus([1.3, -0.7, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let mut out = vec![saved()];
    for e in [1.0, 0.1, 1e-3, 1e-6, 1e-9, 1e-12] {
        let b = torus(
            [1.3 + 0.7 * e, -0.7 - 0.4 * e, 2.1 + 0.3 * e],
            [0.6 + 0.08 * e, 0.09 * e, 0.8 - 0.06 * e],
            BIG + 0.3 * e,
            SMALL - 0.2 * e,
        );
        let n = b.axis.length();
        let b = SpindleTorus {
            axis: b.axis / n,
            ..b
        };
        out.push(SpindlePair::new([a, b], [0.0; 2]).unwrap());
    }
    out
}

/// `D` is `|a|^2 |b|^2 (F_B - F_A)` times its power of two, exactly, at any point and for any
/// pair; its enclosure at the point holds it, no wider than a few roundings of its own size.
#[test]
fn the_cubic_is_the_two_quartics_difference_exactly() {
    for pair in pairs() {
        let d = Difference::of(&pair).unwrap();
        let [ta, tb] = pair.tori();
        let len = |t: &SpindleTorus| {
            let a = [t.axis.x, t.axis.y, t.axis.z].map(Expansion::of);
            dot(&a, &a)
        };
        let n = len(ta).mul(&len(tb));
        // The power of two, read off the unit.
        let one = Expansion::of(2.0_f64.powf((d.unit.mid() / n.enclosure().mid()).log2().round()));
        for x in points() {
            let y = [
                Expansion::difference(x[0], ta.origin.x),
                Expansion::difference(x[1], ta.origin.y),
                Expansion::difference(x[2], ta.origin.z),
            ];
            // `N_A F_A |b|^2` and `N_B F_B |a|^2`.
            let want = quartic(tb, x)
                .mul(&len(ta))
                .sub(&quartic(ta, x).mul(&len(tb)))
                .mul(&one);
            let one_ = Bounded::exact(Bernstein2::constant(1.0));
            let zero = Bounded::exact(Bernstein2::constant(0.0));
            let got = d
                .about(&[zero.clone(), zero.clone(), zero], &one_, &y)
                .unwrap();
            let v = got.f.eval(0.5, 0.5);
            let off = Expansion::of(v).sub(&want).enclosure().mag();
            assert!(off <= got.err, "{off} {}", got.err);
            // `about` a point with no step is the exact value rounded once.
            assert!(off <= 1e-15 * v.abs() + 1e-300, "{off} {v}");
            let near = d.value(y.each_ref().map(Expansion::enclosure));
            let e = want.enclosure();
            assert!(near.lo <= e.lo && e.hi <= near.hi, "{near:?} {e:?}");
        }
    }
}

/// One torus twice has no difference, also where the axis is written the other way; one last
/// place in one radius has.
#[test]
fn one_torus_has_no_difference() {
    let a = torus([1.3, -0.7, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let back = SpindleTorus { axis: -a.axis, ..a };
    let none = |b| Difference::of(&SpindlePair::new([a, b], [0.0; 2]).unwrap()).is_none();
    assert!(none(a) && none(back));
    let ulp = SpindleTorus {
        minor: SMALL.next_up(),
        ..a
    };
    assert!(!none(ulp));
}

/// Beside a tip a form's slope grows from nothing, so what a step off it changes the form by is told
/// by the slopes along the step, not by the one at the tip.
#[test]
fn a_step_off_a_tip_is_within_the_bound() {
    let up = [0.0, 0.0, 1.0];
    let (a, b) = (
        torus([0.0; 3], up, 0.5 * BIG, 0.5 * SMALL),
        torus([0.0; 3], up, BIG, SMALL),
    );
    let d = Difference::of(&SpindlePair::new([a, b], [0.0; 2]).unwrap()).unwrap();
    // the second's tip: `sqrt(minor^2 - major^2)` up, 10 to rounding
    let tip = [Ivl::from(0.0), Ivl::from(0.0), Ivl::from(10.0)];
    let step = 1e-3;
    let bound = d.margins(tip, step, 0.0).0;
    for by in [[step, 0.0, 0.0], [0.0, 0.0, step], [0.0, 0.0, -step]] {
        let form = quartic(&b, [by[0], by[1], 10.0 + by[2]]);
        let moved = (Ivl::from(form.enclosure().mag()) * d.unit).lo;
        assert!(0.0 < moved && moved <= bound, "{by:?}: {moved} {bound}");
    }
}

/// The order depends on the two definitions, not on which is given first.
#[test]
fn the_pair_has_one_order() {
    for pair in pairs() {
        assert_ne!(pair.in_order(), pair.turned().in_order());
    }
}

/// Far outside, the difference is positive as it is inside the lemon; the part's own value tells
/// the two apart.
#[test]
fn the_side_is_the_parts_own() {
    let a = torus([0.0; 3], [0.0, 0.0, 1.0], BIG, SMALL);
    let b = torus([100.0, 0.0, 0.0], [0.0, 0.0, 1.0], BIG, SMALL);
    let pair = SpindlePair::new([a, b], [0.0; 2]).unwrap();
    let d = Difference::of(&pair).unwrap();
    let at = |x: f64| Vec3::new(Ivl::from(x), Ivl::from(0.0), Ivl::from(0.0));
    assert!(d.value([Ivl::from(3.0), Ivl::from(0.0), Ivl::from(0.0)]).lo > 0.0);
    assert!(pair.inside(1, at(3.0)).lo > 0.0);
    assert!(pair.inside(1, at(98.0)).hi < 0.0);
    assert!(pair.inside(0, at(2.0)).hi < 0.0);
}

fn lemon(o: [f64; 3], z: Vec3, big: f64, small: f64) -> (Surface, Extent2d, SpindleTorus) {
    let x = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let mm = Length::from_mm;
    let p = SpindlePart::new(&f, mm(big), mm(small), TorusPart::Lemon).unwrap();
    let over = p.over();
    let Definition::Revolution(r) = p.surface().definition() else {
        panic!("a revolution");
    };
    let t = r.spindle_torus(&over).unwrap();
    (Surface::Nurbs(Arc::new(p.to_nurbs().unwrap())), over, t)
}

/// The second derivatives of `D` and of the net side's form hold the change of their gradients
/// across a box: what [`Difference::across`] carries its product on by.
#[test]
fn the_second_derivatives_carry_the_gradients() {
    let v = |[a, b, c]: [Ivl; 3]| Vec3::new(a, b, c);
    for pair in pairs() {
        let Some(d) = Difference::of(&pair) else {
            continue;
        };
        for x in points() {
            for k in 0..3 {
                let far: [f64; 3] =
                    std::array::from_fn(|i| x[i] + if i == k { 0.125 } else { 0.0 });
                let y: [Ivl; 3] =
                    std::array::from_fn(|i| Ivl::new(x[i].min(far[i]), x[i].max(far[i])));
                let h = Ivl::from(far[k]) - Ivl::from(x[k]);
                let at = |p: [f64; 3]| p.map(Ivl::from);
                for (a, b, by) in [
                    (d.gradient(at(x)), d.gradient(at(far)), d.bend(y)[k]),
                    (
                        d.net.normal(v(at(x))),
                        d.net.normal(v(at(far))),
                        d.net.bend(v(y))[k],
                    ),
                ] {
                    for (a, b, c) in [(a.x, b.x, by.x), (a.y, b.y, by.y), (a.z, b.z, by.z)] {
                        let (change, held) = (b - a, c * h);
                        assert!(
                            held.lo <= change.hi && change.lo <= held.hi,
                            "{x:?} axis {k}: {change:?} outside {held:?}"
                        );
                    }
                }
            }
        }
    }
}

type Lemon = (Surface, Extent2d, SpindleTorus);

fn cross(a: &Lemon, b: &Lemon, proofs: Proofs) -> Result<(Traced, u64), Refusal> {
    let pair = SpindlePair::new([a.2, b.2], [1e-14; 2]).unwrap();
    let res = Resolution::default();
    let acc = Accuracy::new(Length::from_mm(1e-12)).unwrap();
    let mut budget = Budget::new(1 << 20);
    let stop = Stop::new();
    let t = intersect_spindles(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        &pair,
        [acc, acc],
        &[],
        res,
        res.zone(),
        proofs,
        &mut budget,
        &stop,
    )?
    .settle_with(|_| {})
    .unwrap();
    Ok((t, budget.used()))
}

/// Two leaning spindles about the origin, the second turned 45 degrees about z.
fn leaning(lean: f64) -> [Lemon; 2] {
    let (s, c) = lean.sin_cos();
    let h = 0.5_f64.sqrt();
    [
        lemon([0.0; 3], Vec3::new(s, 0.0, c), BIG, SMALL),
        lemon([0.0; 3], Vec3::new(s * h, s * h, c), BIG, SMALL),
    ]
}

/// The distance of `x` from the outer part of `t`, whole.
fn off(t: &SpindleTorus, x: Point3) -> f64 {
    let r = x - t.origin;
    let h = r.dot(t.axis);
    let out = (r.length_squared() - h * h).max(0.0).sqrt();
    ((out + t.major).hypot(h) - t.minor).abs()
}

/// Two equal spindles about one centre meet on the two planes through it square to the sum and
/// to the difference of their axes: every branch lies on one of them and on both spindles, within
/// what it records, and the branches cross at two nodes, on both planes.
#[test]
fn leaning_spindles_cross_on_their_two_planes() {
    for lean in [0.1, 0.03, std::f64::consts::FRAC_PI_4] {
        let [a, b] = leaning(lean);
        let (t, _) = cross(&a, &b, Proofs::Sample).unwrap();
        let planes = [a.2.axis + b.2.axis, a.2.axis - b.2.axis].map(|n| n * (1.0 / n.length()));
        let from = |x: Point3| planes.map(|n| (x - Point3::ORIGIN).dot(n).abs());
        let nodes: Vec<Point3> = t
            .nodes
            .iter()
            .filter(|n| matches!(n.kind, NodeKind::Crossing))
            .map(|n| n.point)
            .collect();
        assert_eq!(nodes.len(), 2, "{lean}");
        for p in nodes {
            assert!(from(p).iter().all(|d| *d <= 1e-9), "{lean}: node {p:?}");
        }
        assert!(t.touches.is_empty() && t.coincident.is_empty(), "{lean}");
        for br in &t.branches {
            let within = br.certificate.curve.to_surfaces().mm();
            assert!(within <= 5e-6, "{lean}: {within}");
            let d = br.curve.domain();
            for k in 0..=200 {
                let s = d.min() + d.length() * f64::from(k) / 200.0;
                let [x, y, z] = br.curve.point(s, Approach::Above).unwrap();
                let x = Point3::new(x, y, z);
                let [p, q] = from(x);
                let worst = off(&a.2, x).max(off(&b.2, x)).max(p.min(q));
                assert!(
                    worst <= within + 1e-12,
                    "{lean}: {worst} past {within} at {x:?}"
                );
            }
        }
    }
}

/// Two equal spindles about one centre as doubles write them (the saved pair, 0.45 um off z): `D` at
/// its two saddles is not 0, and what it is would hold the branches apart by more than a node. The
/// form they are traced on is 0 there, and it is moved by less than the distances recorded of the
/// two could move it. A pair whose radii differ by more than those distances is left as it is.
#[test]
fn a_pair_is_traced_with_the_nodes_its_definitions_allow() {
    let saved = saved();
    let [mut a, b] = *saved.tori();
    let pair = SpindlePair::new([a, b], [3e-13; 2]).unwrap();
    let n = a.axis.cross(b.axis);
    let n = n * (1.0 / n.length());
    let at = |d: &Difference, side: f64| {
        let p = n * (side * (a.minor - a.major));
        d.at([p.x, p.y, p.z]).0
    };
    let (plain, noded) = (
        Difference::of(&pair).unwrap(),
        Difference::with_nodes(&pair).unwrap(),
    );
    let was = [1.0, -1.0].map(|s| at(&plain, s).abs());
    assert!(was[0].max(was[1]) > 1e-13, "{was:?}");
    for side in [1.0, -1.0] {
        assert!(at(&noded, side).abs() <= 4e-16, "{}", at(&noded, side));
    }
    let y = [n.x * 3.0, n.y * 3.0, n.z * 3.0].map(Ivl::from);
    assert!(noded.moved <= 16.0 * plain.margins(y, 0.0, 0.0).0);
    // Radii apart by 1e-9 mm, past the 3e-13 recorded: two surfaces with no node there.
    a.minor += 1e-9;
    let apart = SpindlePair::new([a, b], [3e-13; 2]).unwrap();
    assert_eq!(Difference::with_nodes(&apart), Difference::of(&apart));
}

/// The saved pair again, its nodes allowed by the nets' distances alone. An edge of either spindle is
/// read on the very form the section is traced on: of either order, and in a frame of the nets' own,
/// whose rounding is no part of what was recorded.
#[test]
fn both_orders_and_every_frame_read_one_form() {
    let [a, b] = *saved().tori();
    let bare = SpindlePair::new([a, b], [0.0; 2]).unwrap();
    assert_eq!(Difference::with_nodes(&bare), Difference::of(&bare));
    let pair = SpindlePair::new([a, b], [2e-13, 3e-13]).unwrap();
    let (one, from) = Difference::traced(&pair).unwrap();
    assert!(one.moved > 0.0);
    let (other, at) = Difference::traced(&pair.turned()).unwrap();
    assert_eq!(from, at);
    let sides = Difference {
        net: one.field.clone(),
        field: one.net.clone(),
        ..one.clone()
    };
    assert_eq!(other, sides);
    // The form the section is traced on is the one in the pair's order.
    let ordered = if pair.in_order() { pair } else { pair.turned() };
    let (section, edges) = if pair.in_order() {
        (&one, &other)
    } else {
        (&other, &one)
    };
    assert_eq!(Difference::with_nodes(&ordered).as_ref(), Some(section));
    assert_eq!(section.moved, edges.moved);
    // Told by its recorded distances where the frame's rounding would allow more, too.
    for (pair, moves) in [(pair, true), (bare, false)] {
        let framed = pair.framed(Vec3::new(1.0, 2.0, 3.0), [1e-9; 2]);
        let (f, _) = Difference::traced(&framed).unwrap();
        assert_eq!(f.moved > 0.0, moves);
        let (home, _) = Difference::traced(&pair).unwrap();
        assert_eq!((&f.m, &f.c), (&home.m, &home.c));
    }
}

/// Where two parts touch, and how near a seam or a parallel runs to it: two parts about one centre
/// have their nodes on the widest circles, square to both axes. A meridian through one is at it to
/// its rounding, one turned a little is off by that turn round the ring, and one on the far side of
/// the axis is not at it. Both orders are read alike. Centres apart along the square of both axes
/// leave no touch, and along one of the axes move both nodes off the widest circles.
#[test]
fn a_seam_is_as_far_from_a_node_as_it_is_turned() {
    let zone = 1e-5;
    let at = |p: &SpindlePair| -> Vec<Point3> { p.touches(zone).iter().map(|t| t.at).collect() };
    let ring = SMALL - BIG;
    let o = [1.3, -0.7, 2.1];
    let y = Vec3::new(0.0, 1.0, 0.0);
    let a = torus(o, [0.0, 0.0, 1.0], BIG, SMALL);
    for lean in [1e-4_f64, 0.1, 1.0] {
        let b = torus(o, [fmath::sin(lean), 0.0, fmath::cos(lean)], BIG, SMALL);
        let pair = SpindlePair::new([a, b], [0.0; 2]).unwrap();
        let nodes = at(&pair);
        assert_eq!(nodes.len(), 2, "{lean}");
        assert!(pair.touches(zone).iter().all(|t| !t.open), "{lean}");
        assert_eq!(pair.touches(zone), pair.turned().touches(zone), "{lean}");
        let near = nodes.iter().find(|n| n.y > 0.0).unwrap();
        for (k, off) in [(0, 0.0), (1, 0.0), (0, 1e-6), (1, 1e-3), (0, -0.4)] {
            let t = pair.tori()[k];
            let turn = off / ring;
            let out = y * fmath::cos(turn) + t.axis.cross(y) * fmath::sin(turn);
            let seam = t.origin + out * 2.0 + t.axis * 5.0;
            let got = pair.off_meridian(*near, k, seam);
            let want = ring * fmath::sin(turn.abs());
            assert!((got - want).abs() <= 1e-12, "{lean} {k} {off}: {got}");
            assert!(pair.off_parallel(*near, k, 0.0) <= 1e-12, "{lean} {k}");
            let far = nodes.iter().find(|n| n.y < 0.0).unwrap();
            assert!(pair.off_meridian(*far, k, seam) >= 2.9, "{lean} {k}");
        }
    }
    let aside = torus([1.3, -0.6, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let pair = SpindlePair::new([a, aside], [0.0; 2]).unwrap();
    assert!(pair.touches(zone).is_empty());
    // Nearer than the resolution they touch, and the branches pass each other.
    let beside = torus([1.3, -0.7 + 1e-6, 2.1], [0.6, 0.0, 0.8], BIG, SMALL);
    let pair = SpindlePair::new([a, beside], [0.0; 2]).unwrap();
    assert!(pair.touches(zone).len() == 2 && pair.touches(zone).iter().all(|t| t.open));
    let above = torus([1.3, -0.7, 2.1 + 1e-6], [0.6, 0.0, 0.8], BIG, SMALL);
    let pair = SpindlePair::new([a, above], [0.0; 2]).unwrap();
    assert!(pair.alike(zone) && !pair.share_an_apex(zone));
    let nodes = at(&pair);
    assert_eq!(nodes.len(), 2);
    // Beside the touch each part falls off by `(x^2 / 3 + z^2 / r) / 2`, 3 its widest radius and `z`
    // along its axis. With one part `h` up the other's axis the two falls' difference has its saddle
    // at `z = h r / (r - 3)`, at any angle between the axes.
    let want = 1e-6 * SMALL / (SMALL - 3.0);
    for n in &nodes {
        let off = pair.off_parallel(*n, 0, 0.0);
        assert!((off - want).abs() <= 1e-3 * want, "{off}, want {want}");
    }
}

/// Parts of one axis and one length and of two widths are not alike, and share their apexes; the
/// same one turned over is alike. (10 long from the middle: `r^2 - R^2 = 100`.)
#[test]
fn parts_of_two_widths_share_their_apexes() {
    let zone = 1e-5;
    let (o, up) = ([1.3, -0.7, 2.1], [0.0, 0.0, 1.0]);
    let a = torus(o, up, BIG, SMALL);
    let major = (100.0 - 3.01 * 3.01) / 6.02;
    let pair = |b| SpindlePair::new([a, b], [0.0; 2]).unwrap();
    let wider = pair(torus(o, up, major, major + 3.01));
    assert!(!wider.alike(zone) && wider.share_an_apex(zone));
    let over = pair(torus(o, [0.0, 0.0, -1.0], BIG, SMALL));
    assert!(over.alike(zone) && over.share_an_apex(zone));
    let along = pair(torus([1.3, -0.7, 2.1 + 1e-3], up, BIG, SMALL));
    assert!(!along.alike(zone) && !along.share_an_apex(zone));
}

/// Two spindles leaning by a slope of 0.0005, 45 degrees apart about z, each net's cut on the side it leans to.
fn hair_apart() -> [Lemon; 2] {
    let s = 0.0005_f64;
    let c = (1.0 - s * s).sqrt();
    let h = 0.5_f64.sqrt();
    [(1.0, 0.0), (h, h)].map(|(x, y)| {
        let z = Vec3::new(s * x, s * y, c);
        let f = Frame::new(Point3::ORIGIN, z, Vec3::new(c * x, c * y, -s)).unwrap();
        let mm = Length::from_mm;
        let p = SpindlePart::new(&f, mm(BIG), mm(SMALL), TorusPart::Lemon).unwrap();
        let Definition::Revolution(r) = p.surface().definition() else {
            panic!("a revolution");
        };
        let t = r.spindle_torus(&p.over()).unwrap();
        (Surface::Nurbs(Arc::new(p.to_nurbs().unwrap())), p.over(), t)
    })
}

/// `s` over the box `[u0, u1, v0, v1]`, in shares of its whole extent, `u` moved by `turns`.
fn boxed(s: &Lemon, [u0, u1, v0, v1]: [f64; 4], turns: f64) -> Lemon {
    let (e, wide) = (s.1, s.1.x_length());
    let u = |x: f64| e.x_min() + wide * (x + turns);
    let v = |y: f64| e.y_min() + e.y_length() * y;
    let over = Extent2d::from_bounds(u(u0), v(v0), u(u1), v(v1)).unwrap();
    (s.0.clone(), over, s.2)
}

/// The length of the branches of `t`, each on both spindles within the bar asked for.
fn length_on(t: &Traced, [a, b]: [&SpindleTorus; 2]) -> f64 {
    let mut sum = 0.0;
    for br in &t.branches {
        let d = br.curve.domain();
        let at = |k: i32| {
            let q = br
                .curve
                .point(d.min() + d.length() * f64::from(k) / 64.0, Approach::Above)
                .unwrap();
            let p = Point3::new(q[0], q[1], q[2]);
            assert!(off(a, p) <= 1e-5 && off(b, p) <= 1e-5, "{p:?}");
            p
        };
        sum += (0..64).map(|k| at(k).distance(at(k + 1))).sum::<f64>();
    }
    sum
}

/// The curve two spindles share is in the answer whichever copy of a closed net a box lies on,
/// either operand first (row PF10451: of the first box, on another copy, the whole curve was left
/// out with no debt, as every foot came on the net's own copy).
#[test]
fn a_box_on_another_copy_of_a_net_keeps_its_curve() {
    let [a, b] = hair_apart();
    let (low, high) = (0.5 - 1.652e-7, 0.5 + 1.8e-7);
    // The share of `a`'s turn, and the length of the curves there. The first is the box the
    // check asked: the curve runs beside the widest circles, 2e-4 mm inside the box.
    for (share, curves) in [([0.0, 0.0021596], 1), ([0.0, 0.2], 1), ([0.0, 0.7], 2)] {
        let [u0, u1] = share;
        let half = boxed(&a, [u0, u1, 0.0, low], 0.0);
        let own = boxed(&b, [0.0, 1.0, high, 1.0], 0.0);
        let (t, _) = cross(&half, &own, Proofs::Sample).unwrap();
        let whole = length_on(&t, [&a.2, &b.2]);
        assert_eq!(t.branches.len(), curves);
        for [m, n] in [[-1.0, 0.0], [0.0, -1.0], [-1.0, -1.0], [2.0, -3.0]] {
            let x = boxed(&a, [u0, u1, 0.0, low], m);
            let y = boxed(&b, [0.0, 1.0, high, 1.0], n);
            for (x, y) in [(&x, &y), (&y, &x)] {
                let (t, _) = cross(x, y, Proofs::Sample).unwrap();
                assert_eq!(t.debts().count(), 0, "{share:?} {m} {n}");
                assert_eq!(t.branches.len(), curves, "{share:?} {m} {n}");
                let l = length_on(&t, [&a.2, &b.2]);
                assert!((l - whole).abs() <= 2e-5, "{share:?} {m} {n}: {l} {whole}");
            }
        }
        // A box over the cut holds what its two parts hold.
        let half = |k: f64| boxed(&b, [0.5 * k, 0.5 * (k + 1.0), high, 1.0], 0.0);
        let parts: f64 = [half(0.0), half(1.0)]
            .iter()
            .map(|y| {
                let x = boxed(&a, [u0, u1, 0.0, low], 0.0);
                length_on(&cross(&x, y, Proofs::Sample).unwrap().0, [&a.2, &b.2])
            })
            .sum();
        assert!((parts - whole).abs() <= 2e-5, "{share:?}: {parts} {whole}");
        let over = boxed(&b, [-0.5, 0.5, high, 1.0], 0.0);
        let x = boxed(&a, [u0, u1, 0.0, low], 0.0);
        let (t, _) = cross(&x, &over, Proofs::Sample).unwrap();
        let l = length_on(&t, [&a.2, &b.2]);
        assert!((l - whole).abs() <= 2e-5, "{share:?}: {l} {whole}");
    }
}

/// The most a branch's images on the two nets stand off its curve, at 65 places of each, every
/// one within what the branch states of it. The images are `home` turns out on each net: they are
/// read there moved back by them, exactly, as far out the reading alone rounds by a step of the
/// parameter.
fn images_off(t: &Traced, nets: [&Lemon; 2], home: [f64; 2]) -> f64 {
    let mut most = 0.0_f64;
    for br in &t.branches {
        let d = br.curve.domain();
        for (((image, net), on), turns) in (br.pcurves.iter().zip(nets))
            .zip(br.certificate.on_surface)
            .zip(home)
        {
            let (Curve2::Nurbs(c), OnSurface::Within(bound)) = (image, on) else {
                panic!("a net's image is a spline with a bound");
            };
            let by = turns * net.0.domain().u.period().unwrap();
            let points = c.points().iter().map(|[u, v]| {
                assert_eq!((u - by) + by, *u);
                [u - by, *v]
            });
            let own = NurbsCurve::new(c.knot_vector().clone(), points.collect(), None).unwrap();
            for k in 0..=64 {
                let x = d.min() + d.length() * f64::from(k) / 64.0;
                let q = br.curve.point(x, Approach::Above).unwrap();
                let [u, v] = own.point(x, Approach::Above).unwrap();
                let off = (net.0.point(Point2::new(u, v))).distance(Point3::new(q[0], q[1], q[2]));
                assert!(off <= bound.mm() + 1e-12, "{off} {bound:?} {turns}");
                most = most.max(off);
            }
        }
    }
    most
}

/// A box wider than a turn has one copy of the curve, cut where the turn read from the box's low
/// end closes, and nowhere inside it: a foot was given the copy nearest the box's middle, and of two
/// copies in the box that turned over at a place inside, so the same box two turns on was refused.
/// A box of one turn that starts on the curve cuts it there.
#[test]
fn a_box_wider_than_a_turn_has_one_copy_of_the_curve() {
    let [a, b] = hair_apart();
    let (low, high) = (0.5 - 1.652e-7, 0.5 + 1.8e-7);
    let x = boxed(&a, [0.0, 0.002_159_6, 0.0, low], 0.0);
    let far = 268_435_456.0;
    // From where to where the box runs, and the branches: the first jumped inside at two turns on.
    for (from, to, curves) in [
        (0.375_976_562_5, 2.375_976_562_5, 1),
        (0.375_976_562_5, 1.375_976_562_5, 1),
        (0.875_976_562_5, 1.875_976_562_5, 2),
        (0.875_976_562_5, 2.875_976_562_5, 2),
    ] {
        for turns in [0.0, 2.0, -3.0, far] {
            let y = boxed(&b, [from, to, high, 1.0], turns);
            for (first, second, home) in [(&x, &y, [0.0, turns]), (&y, &x, [turns, 0.0])] {
                let (t, _) = cross(first, second, Proofs::Sample).unwrap();
                let at = (from, to, turns);
                assert_eq!(t.branches.len(), curves, "{at:?}");
                assert_eq!(t.debts().count(), 0, "{at:?}");
                let seams = t.nodes.iter().filter(|n| n.kind == NodeKind::Seam).count();
                assert_eq!(seams, curves - 1, "{at:?}");
                let l = length_on(&t, [&a.2, &b.2]);
                assert!((l - 0.036_742_132).abs() <= 2e-8, "{at:?}: {l}");
                // Far out, the parameter's own step is all of it.
                let off = images_off(&t, [first, second], home);
                assert!(turns == far || off <= 1e-7, "{at:?}: {off}");
            }
        }
    }
}

/// A foot a hair past a box's end whose stored parameter rounds onto that end does not say which side
/// of it the foot is on: the pair is refused, and not read as a crossing in the box or as none. The
/// curve starts at 0.8750000133 of the turn here, and `2^28` turns out that is stored as the box's
/// end, 0.875. At home the same box holds nothing; one that ends clear of the curve holds nothing
/// as far out too, and one of a whole turn holds the curve.
#[test]
fn a_foot_that_rounds_onto_a_boxs_end_is_refused() {
    let [a, b] = hair_apart();
    let (low, high) = (0.5 - 1.652e-7, 0.5 + 1.8e-7);
    let x = boxed(&a, [0.0, 0.002_159_6, 0.0, low], 0.0);
    let far = 268_435_456.0;
    // Where the box runs, how many turns out, and the branches: none where it is refused.
    for (from, to, turns, curves) in [
        (0.85, 0.875, far, None),
        (0.85, 0.875, 0.0, Some(0)),
        (0.7, 0.75, far, Some(0)),
        (0.0, 1.0, 2.0, Some(1)),
    ] {
        let y = boxed(&b, [from, to, high, 1.0], turns);
        for (first, second) in [(&x, &y), (&y, &x)] {
            let at = (from, to, turns);
            match (cross(first, second, Proofs::Sample), curves) {
                (Err(r), None) => {
                    assert!(matches!(r.error, SsiError::Unresolved { .. }), "{at:?}");
                }
                (Ok((t, _)), Some(n)) => {
                    assert_eq!(t.branches.len(), n, "{at:?}");
                    assert_eq!(t.debts().count(), 0, "{at:?}");
                    let l = length_on(&t, [&a.2, &b.2]);
                    let whole = if n == 0 { 0.0 } else { 0.036_742_132_02 };
                    assert!((l - whole).abs() <= 1e-10, "{at:?}: {l}");
                }
                (got, want) => panic!("{at:?}: {got:?}, not {want:?}"),
            }
        }
    }
}

/// How far inside a box's side a curve is found: a hundredth of the tolerance, on any copy. A side
/// as far on the curve's other side holds none.
#[test]
fn a_curve_is_found_a_hundredth_of_the_tolerance_inside_a_side() {
    let [a, b] = hair_apart();
    let e = a.1;
    // The curve's height at `a`'s cut: on the plane through the centre square to the two axes' sum.
    let cut = |v: f64| a.0.point(Point2::new(e.x_min(), v)) - Point3::ORIGIN;
    let sum = a.2.axis + b.2.axis;
    let (mut lo, mut hi) = (e.y_min(), e.y_max());
    let rises = cut(lo).dot(sum) < cut(hi).dot(sum);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if (cut(mid).dot(sum) < 0.0) == rises {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let tall = 20.0 / e.y_length();
    for (d, found) in [(1e-4, 1), (1e-5, 1), (1e-7, 1), (-1e-7, 0), (-1e-5, 0)] {
        for n in [0.0, -1.0] {
            let side = lo + d / tall;
            let (u, w) = (e.x_min(), e.x_length());
            let x = Extent2d::from_bounds(u, e.y_min(), u + 1e-5 * w, side).unwrap();
            let x = (a.0.clone(), x, a.2);
            let y = boxed(&b, [0.0, 1.0, 0.5, 1.0], n);
            let (t, _) = cross(&x, &y, Proofs::Sample).unwrap();
            assert_eq!(t.branches.len(), found, "{d} {n}");
        }
    }
}
