// Written for solidcorex. Apache-2.0.
//! A six-sided bar, each flat side in several faces of one plane, is shelled with one end open as
//! the bar with whole sides is (scx 2712): walls to the inside and to the outside, at the origin
//! and 12 m from it, the pieces of even and of uneven size.
//!
//! The pieces lie on planes, or on flat cubic patches. A patch whose inner poles are not at the
//! thirds runs along its side at an uneven speed, and its polynomial turns back a little past the
//! end: the shell asked it for the place where two walls meet and was refused, with
//! `ContinuationUndefined`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_base::error::ErrorKind;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::nurbs_sheet;
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, shell};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

use crate::sc_b12::{
    at, counts, cut, cylinder, mm, p3, patch_in, polygon, rel, sound, vol, with_cx,
};

type P2 = [f64; 2];

/// The bar's side and length.
const SIDE: f64 = 10.0;
const LONG: f64 = 30.0;
/// From the axis to a side.
const DEEP: f64 = 8.660_254_037_844_386;
/// Where the bar stands.
const PLACES: [P2; 2] = [[0.0, 0.0], [12_000.0, -12_000.0]];
/// The shares of a patch's inner poles: at the thirds its speed is even.
const EVEN: P2 = [1.0 / 3.0, 2.0 / 3.0];
/// The shares of the uneven patches: slow at both ends, at one end, and fast at both.
const UNEVEN: [P2; 4] = [[0.1, 0.9], [0.05, 0.4], [0.5, 0.95], [0.45, 0.55]];

fn mix(a: P2, b: P2, t: f64) -> P2 {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

/// The bar's section, a corner on the x axis, each side cut at the shares `cuts`.
fn section(cuts: &[f64]) -> Vec<P2> {
    let half = 0.5 * SIDE;
    let corners = [
        [SIDE, 0.0],
        [half, DEEP],
        [-half, DEEP],
        [-SIDE, 0.0],
        [-half, -DEEP],
        [half, -DEEP],
    ];
    let mut out = Vec::new();
    for (i, &a) in corners.iter().enumerate() {
        out.push(a);
        out.extend(cuts.iter().map(|&t| mix(a, corners[(i + 1) % 6], t)));
    }
    out
}

/// The cuts of a side in `n` pieces of one size.
fn even(n: u8) -> Vec<f64> {
    (1..n).map(|i| f64::from(i) / f64::from(n)).collect()
}

/// The flat cubic patch between the corners `q`, given round it, its inner poles at the shares `u`
/// along its first side and `v` across.
fn patch(q: [[f64; 3]; 4], u: P2, v: P2) -> Brep {
    let mix = |a: [f64; 3], b: [f64; 3], t: f64| {
        core::array::from_fn::<f64, 3, _>(|k| a[k] + t * (b[k] - a[k]))
    };
    let mut poles = Vec::new();
    for s in [0.0, u[0], u[1], 1.0] {
        let (a, b) = (mix(q[0], q[1], s), mix(q[3], q[2], s));
        poles.extend([0.0, v[0], v[1], 1.0].map(|t| mix(a, b, t)));
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(kv(), kv(), Net::new(4, 4, poles).unwrap(), None).unwrap();
    with_cx(|cx| nurbs_sheet(net, None, cx)).unwrap().body
}

/// What a piece or an end lies on.
#[derive(Clone, Copy, PartialEq)]
enum On {
    Plane,
    /// A flat patch with these shares.
    Net(P2, P2),
    /// The same with `u` and `v` changed over, so that its normal looks the other way.
    Turned(P2, P2),
}

fn piece(a: P2, b: P2, [lo, hi]: P2, on: On) -> Brep {
    let up = |p: P2, z: f64| [p[0], p[1], z];
    match on {
        On::Net(u, v) => patch([up(a, lo), up(b, lo), up(b, hi), up(a, hi)], u, v),
        On::Turned(u, v) => patch([up(a, lo), up(a, hi), up(b, hi), up(b, lo)], v, u),
        On::Plane => {
            let along = Vec3::new(b[0] - a[0], b[1] - a[1], 0.0);
            let wide = along.length();
            let out = Vec3::new(along.y, -along.x, 0.0);
            let f = Frame::new(p3(up(a, lo)), out, along).unwrap();
            let high = hi - lo;
            let outline = [[0.0, 0.0], [wide, 0.0], [wide, high], [0.0, high]];
            patch_in(&f, polygon(&outline), vec![])
        }
    }
}

/// An end of the bar at height `z`: the outline `q` on one plane, or two patches of four sides.
fn end(q: &[P2], z: f64, on: On) -> Vec<Brep> {
    let c = section(&[]).into_iter().map(|p| [p[0], p[1], z]);
    let c: Vec<[f64; 3]> = c.collect();
    match on {
        On::Net(u, v) | On::Turned(u, v) => vec![
            patch([c[0], c[1], c[2], c[3]], u, v),
            patch([c[3], c[4], c[5], c[0]], u, v),
        ],
        On::Plane => vec![patch_in(&at([0.0, 0.0, z]), polygon(q), vec![])],
    }
}

/// The bar with its sides cut at the shares `cuts` and at the `heights`, the pieces lying by turns
/// on `sides`, its bottom and its top on `ends`.
fn bar(cuts: &[f64], heights: &[f64], sides: &[On], ends: [On; 2]) -> Brep {
    let q = section(cuts);
    let mut parts = end(&q, 0.0, ends[0]);
    parts.extend(end(&q, LONG, ends[1]));
    let mut on = sides.iter().cycle();
    for (i, &a) in q.iter().enumerate() {
        for h in heights.windows(2) {
            let b = q[(i + 1) % q.len()];
            parts.push(piece(a, b, [h[0], h[1]], *on.next().unwrap()));
        }
    }
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Solid, cx))
        .unwrap()
        .done
        .body
}

fn moved(b: &Brep, [x, y]: P2) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&Affine::translation(Vec3::new(x, y, 0.0)), &doc)
        .unwrap();
    d.finish(&doc).unwrap().0
}

/// The faces of the bar's top.
fn top(b: &Brep) -> Vec<FaceId> {
    let high = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().min().z > LONG - 1.0;
    b.faces().filter(high).map(scx_brep::Face::id).collect()
}

/// `b` shelled with its top open: a wall `t` to the outside, or to the inside below zero.
fn hollow(b: &Brep, t: f64, settings: Settings) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(b, &top(b), mm(t), Join::Extend, &mut cx).map(|d| d.body)
}

/// The area of the bar's section, its sides moved out by `t`.
fn area(t: f64) -> f64 {
    let deep = DEEP + t;
    2.0 * 3.0_f64.sqrt() * deep * deep
}

/// The volume of the whole bar's wall.
fn wall(t: f64) -> f64 {
    (area(t) * (LONG + t) - area(0.0) * LONG).abs()
}

/// Every vertex of the shell `b` of the bar at `c` lies on the bar's sides or on those `t` out from
/// them, at one of its `heights` (its floor, its end and the cuts across it) or `t` under its floor.
fn corners(case: &str, b: &Brep, heights: &[f64], c: P2, t: f64) {
    let half = 0.5 * 3.0_f64.sqrt();
    for v in b.vertices() {
        let p = v.point();
        let (x, y) = ((p.x - c[0]).abs(), (p.y - c[1]).abs());
        let deep = y.max(half * x + 0.5 * y);
        let near = |a: f64, b: f64| (a - b).abs() < 1e-8;
        assert!(near(deep, DEEP) || near(deep, DEEP + t), "{case}: {p:?}");
        let level = near(p.z, -t) || heights.iter().any(|&h| near(p.z, h));
        assert!(level, "{case}: {p:?}");
    }
}

/// `b`, a bar made at the origin and cut across at `heights`, shelled by `walls` at every place, its
/// proofs exact and sampled: the volume is the whole bar's, every corner is in its place, and the full
/// check of the exact one finds nothing.
fn holds(case: &str, b: &Brep, heights: &[f64], walls: &[f64]) {
    for c in PLACES {
        let b = moved(b, c);
        for &t in walls {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{case}, wall {t}, at {c:?}, {proofs:?}");
                let made = hollow(&b, t, Settings::new().with_proofs(proofs));
                let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!(rel(vol(&made), wall(t)) < 1e-11, "{case}: {}", vol(&made));
                corners(&case, &made, heights, c, t);
                if proofs == Proofs::Prove {
                    sound(&case, &made);
                }
            }
        }
    }
}

fn nets(b: &Brep) -> usize {
    let net = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    b.faces().filter(net).count()
}

const WHOLE: [f64; 2] = [0.0, LONG];

#[test]
fn pieces_on_planes_are_shelled_as_the_whole_sides() {
    let sides = [On::Plane];
    for (what, cuts) in [
        ("whole", vec![]),
        ("two", even(2)),
        ("eight", even(8)),
        ("uneven", vec![0.1, 0.35, 0.9]),
    ] {
        let b = bar(&cuts, &WHOLE, &sides, [On::Plane; 2]);
        assert_eq!(b.faces().len(), 6 * (cuts.len() + 1) + 2);
        holds(what, &b, &WHOLE, &[-0.8, 0.8]);
    }
}

#[test]
fn pieces_on_flat_nets_are_shelled_as_the_whole_sides() {
    let [slow, one, ..] = UNEVEN;
    for (what, cuts, on) in [
        ("whole", vec![], On::Net(slow, slow)),
        ("two", even(2), On::Net(slow, slow)),
        ("eight", even(8), On::Net(EVEN, slow)),
        ("uneven", vec![0.1, 0.35, 0.9], On::Net(one, EVEN)),
    ] {
        let b = bar(&cuts, &WHOLE, &[on], [On::Plane; 2]);
        holds(what, &b, &WHOLE, &[-0.8, 0.8]);
    }
    let heights = [0.0, 4.0, 19.0, LONG];
    let b = bar(&even(2), &heights, &[On::Net(slow, EVEN)], [On::Plane; 2]);
    holds("along and across", &b, &heights, &[-0.8, 0.8]);
}

#[test]
fn neighbours_may_run_at_other_speeds_and_look_either_way() {
    let [a, b, c, d] = UNEVEN;
    let sides = [
        On::Net(a, b),
        On::Turned(EVEN, c),
        On::Net(d, EVEN),
        On::Turned(b, a),
        On::Net(EVEN, EVEN),
    ];
    let made = bar(&even(2), &WHOLE, &sides, [On::Plane; 2]);
    holds("mixed", &made, &WHOLE, &[-0.8, 0.8, -4.0, 4.0]);
}

/// The ends on patches too, whose sides lean to each other, both of the top's faces open; and one
/// side partly on planes and partly on nets.
#[test]
fn every_face_may_be_a_net_or_only_some() {
    let slow = On::Net(UNEVEN[0], UNEVEN[0]);
    let lean = On::Net(UNEVEN[0], UNEVEN[1]);
    let b = bar(&even(2), &WHOLE, &[slow], [lean; 2]);
    assert_eq!(nets(&b), b.faces().len());
    holds("all nets", &b, &WHOLE, &[-4.0, 0.8]);
    let b = bar(&[0.2, 0.55], &WHOLE, &[slow, On::Plane], [On::Plane; 2]);
    holds("some nets", &b, &WHOLE, &[-0.8, 0.8, 4.0]);
}

/// Patches that run at an even speed reach as far as any plane, and yet the bar was refused to the
/// outside: beside a piece on a plane, and with two of them open at the top.
#[test]
fn even_nets_are_shelled_as_planes_too() {
    let even_net = On::Net(EVEN, EVEN);
    let b = bar(&even(2), &WHOLE, &[even_net, On::Plane], [On::Plane; 2]);
    holds("some even nets", &b, &WHOLE, &[-0.8, 0.8]);
    let b = bar(&[0.35], &WHOLE, &[even_net], [even_net; 2]);
    holds("all even nets", &b, &WHOLE, &[-0.8, 0.8]);
}

/// The faces given stay what they were: only the walls made are planes.
#[test]
fn the_faces_given_keep_their_nets() {
    let b = bar(
        &even(2),
        &WHOLE,
        &[On::Net(UNEVEN[0], UNEVEN[0])],
        [On::Plane; 2],
    );
    for t in [-0.8, 0.8] {
        let made = hollow(&b, t, Settings::new()).unwrap();
        assert_eq!(counts(&made), [27, 72, 48], "wall {t}");
        assert_eq!(nets(&made), 12, "wall {t}");
    }
}

/// A bore along the bar is no plane, so the sides are moved on their nets, which go on along their
/// end tangents; and so they are where no net may be made a plane.
#[test]
fn flat_nets_go_on_in_their_plane_where_the_body_is_not_all_flat() {
    let bar = bar(
        &[0.35],
        &WHOLE,
        &[On::Net(UNEVEN[0], UNEVEN[1])],
        [On::Plane; 2],
    );
    let rod = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 3.0, LONG + 2.0);
    let bored = cut(&bar, &rod);
    let ring = |t: f64| area(t) - core::f64::consts::PI * (3.0 - t) * (3.0 - t);
    for c in PLACES {
        let (bar, bored) = (moved(&bar, c), moved(&bored, c));
        for (t, proofs) in [
            (-0.8, Proofs::Prove),
            (-0.8, Proofs::Sample),
            (0.8, Proofs::Prove),
            (0.8, Proofs::Sample),
        ] {
            let case = format!("wall {t}, at {c:?}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let made = hollow(&bored, t, settings);
            let made = made.unwrap_or_else(|e| panic!("bored, {case}: {e:?}"));
            let want = (ring(t) * (LONG + t) - ring(0.0) * LONG).abs();
            assert!(rel(vol(&made), want) < 1e-10, "bored, {case}");
            sound(&case, &made);
            let settings = settings.with_geometry_promotion_disabled(true);
            let made = hollow(&bar, t, settings);
            let made = made.unwrap_or_else(|e| panic!("kept nets, {case}: {e:?}"));
            assert!(rel(vol(&made), wall(t)) < 1e-10, "kept nets, {case}");
            corners(&case, &made, &WHOLE, c, t);
            sound(&case, &made);
        }
    }
}

/// A budget that ends in the reading of the nets, or anywhere after it, and a stop end the shell by
/// name, and say nothing of the body.
#[test]
fn a_short_budget_or_a_stop_ends_the_shell_by_name() {
    let slow = On::Net(UNEVEN[0], UNEVEN[0]);
    let b = bar(&even(2), &WHOLE, &[slow], [On::Plane; 2]);
    let doc = Document::default();
    let on = |grant: u64, stopped: bool| {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&b, &top(&b), mm(-0.8), Join::Extend, &mut cx);
        made.map(|d| (vol(&d.body), d.report.work))
    };
    let (_, work) = on(Settings::new().budget().limit(), false).unwrap();
    assert!(work > 0);
    let parts = (1..16).map(|part| work * part / 16);
    for grant in (0..64).map(|k| k * 8).chain(parts) {
        match on(grant, false) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
            Ok((v, _)) => assert!(rel(v, wall(-0.8)) < 1e-11, "{grant}: {v}"),
        }
    }
    assert_eq!(on(work, true), Err(OffsetError::Stopped));
}
