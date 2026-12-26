// Written for solidcorex. Apache-2.0.
//! The difference of two spindle tori's forms (rows PF7135, PF7136): the cubic against the two
//! quartics exactly, its enclosures, the order and the signs, and the traces made on it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{Definition, SpindlePart, Surface};

use super::super::{NodeKind, Traced, intersect_spindles};
use super::*;
use crate::error::Refusal;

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
