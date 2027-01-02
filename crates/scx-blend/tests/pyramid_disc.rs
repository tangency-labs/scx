// Written for solidcorex. Apache-2.0.
//! Row PF13512 (#4219): the joints between a pyramid and a disc a little wider than its corners.
//!
//! Below the disc the walls lean out, so the bands of two walls meet farther out than the pyramid's corner. The
//! disc's side, carried on down, ends them. The volume is one integral over the band's height, each slice as
//! long as the pyramid's corners and the disc let it be.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::time::Duration;

use scx_base::error::ErrorKind;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, atan, atan2, cos, sin, tan};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper, extrude};

use crate::sc::{edge_at, frame, mm, polygon, union, vol};

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// How far a wall stands from the axis at height `z`.
fn wall(n: usize, z: f64) -> f64 {
    24.0 * cos(PI / n as f64) * (1.0 - z / 36.0)
}

fn pyramid(n: usize, disc: f64) -> Brep {
    turned(n, disc, 0.0)
}

/// The pyramid with a disc whose seam stands `turn` round from a corner.
fn turned(n: usize, disc: f64, turn: f64) -> Brep {
    let at = frame(
        [0.0, 0.0, 10.0],
        [0.0, 0.0, 1.0],
        [cos(turn), sin(turn), 0.0],
    );
    let disc = under(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(disc), mm(4.0), cx).unwrap().body
    });
    union(&bare(n), &disc)
}

/// The pyramid by itself.
fn bare(n: usize) -> Brep {
    let pts: Vec<[f64; 2]> = (0..n)
        .map(|i| TAU / n as f64 * i as f64)
        .map(|a| [24.0 * cos(a), 24.0 * sin(a)])
        .collect();
    under(Proofs::Prove, |cx| {
        let region = Region::new(polygon(&pts), vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let taper = Taper::new(atan(wall(n, 0.0) / 36.0), Corner::Extend);
        extrude(&region, &f, Span::new(mm(0.0), mm(35.0)), taper, cx)
            .unwrap()
            .body
    })
}

/// Every edge between the pyramid and the disc.
fn joints(b: &Brep, n: usize, disc: f64) -> Vec<EdgeId> {
    let tip = 36.0 - 1.5 * disc;
    let mut at = vec![];
    for i in 0..n {
        let a = TAU / n as f64 * (i as f64 + 0.5);
        for z in [10.0, 14.0] {
            at.push([wall(n, z) * cos(a), wall(n, z) * sin(a), z]);
        }
        if tip > 10.0 {
            let z = 10.0 + 0.6 * (tip - 10.0);
            let u = acos(wall(n, z) / disc);
            at.extend([a - u, a + u].map(|v| [disc * cos(v), disc * sin(v), z]));
        }
    }
    at.into_iter().map(|p| edge_at(b, p)).collect()
}

/// What stands between a wall and a round of `r` (or a chamfer of legs `r`) along the disc's side at
/// `z`, `up` over it or below it, no farther out than `disc`: each slice across the wall is as long as
/// the pyramid's corners and the disc let it be.
fn fills(n: usize, disc: f64, r: f64, z: f64, up: bool, chamfer: bool) -> f64 {
    let half = PI / n as f64;
    let slope = wall(n, 0.0) / 36.0;
    let s = if up { 1.0 } else { -1.0 };
    // the angle in the air between the disc's side and the wall
    let open = PI / 2.0 + s * atan(slope);
    let leg = if chamfer { r } else { r / tan(open / 2.0) };
    // the area between the axis and `x`, no farther out than the disc
    let area = |x: f64| {
        let corner = disc * cos(half);
        let x = x.min(disc);
        if x <= corner {
            return x * x * tan(half);
        }
        let y = (disc * disc - x * x).max(0.0).sqrt();
        disc * disc * (half - atan2(y, x)) + x * y
    };
    let high = leg * sin(open);
    // the outer side of the fill at `h` off the disc
    let out = |h: f64| {
        let foot = wall(n, z) + leg;
        if chamfer {
            return foot - h / high * (leg - leg * cos(open));
        }
        foot - (r * r - (r - h) * (r - h)).max(0.0).sqrt()
    };
    let slice = |h: f64| area(out(h)) - area(wall(n, z + s * h));
    // split where the outer side passes the disc and the line between the corners
    let mut at = vec![0.0, high];
    for limit in [disc, disc * cos(half)] {
        if out(0.0) > limit && out(high) < limit {
            let (mut lo, mut hi) = (0.0, high);
            for _ in 0..200 {
                let mid = f64::midpoint(lo, hi);
                if out(mid) > limit {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            at.push(lo);
        }
    }
    let line = (z - 36.0 + 36.0 * disc * cos(half) / wall(n, 0.0)) * -s;
    if line > 0.0 && line < high {
        at.push(line);
    }
    at.sort_by(f64::total_cmp);
    let steps = 4000;
    let mut sum = 0.0;
    for w in at.windows(2) {
        let long = w[1] - w[0];
        // h = w0 + long * t^2 (3 - 2 t): smooth at both ends
        let f = |i: usize| {
            let t = i as f64 / f64::from(steps);
            slice(w[0] + long * t * t * (3.0 - 2.0 * t)) * 6.0 * t * (1.0 - t)
        };
        let n = steps as usize;
        let inner: f64 = (1..n)
            .map(|i| f(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        sum += (f(0) + f(n) + inner) * long / (3.0 * f64::from(steps));
    }
    sum * n as f64
}

fn made(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    chamfer: bool,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    };
    under(proofs, |cx| {
        blend(
            b,
            &[BlendAsk {
                edges,
                size,
                section,
            }],
            cx,
        )
        .map(|d| d.done.body)
    })
}

fn clean(b: &Brep, proofs: Proofs) -> bool {
    under(proofs, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap().is_clean()
    })
}

/// The joints below the disc (`up` over it).
fn ring(b: &Brep, n: usize, up: bool) -> Vec<EdgeId> {
    let z = if up { 14.0 } else { 10.0 };
    (0..n)
        .map(|i| TAU / n as f64 * (i as f64 + 0.5))
        .map(|a| edge_at(b, [wall(n, z) * cos(a), wall(n, z) * sin(a), z]))
        .collect()
}

const CORNER: f64 = 52.0 / 3.0;

/// The body is clean and holds `by` more than `b`, to what its volume is read to.
fn right(name: &str, b: &Brep, d: Result<Brep, scx_blend::InsertError>, by: f64, proofs: Proofs) {
    let d = d.unwrap_or_else(|e| panic!("{name} {proofs:?}: {e}"));
    let off = vol(&d) - vol(b) - by;
    assert!(off.abs() < 1e-7, "{name} {proofs:?}: off by {off}");
    assert!(clean(&d, proofs), "{name} {proofs:?}: not clean");
}

/// Discs a thousandth to 2 wider than the corners, the joints below: the bands of two walls meet past the
/// rim up to 1.035 over, and stand bare of the wall there up to 0.49 over. From 0.447 to 0.49 the round
/// comes between two pieces of the disc's side.
#[test]
fn every_disc_wider_than_the_corners() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for over in [
            0.001, 0.0067, 0.4, 0.447, 0.4667, 0.487, 0.4907, 0.5, 0.667, 1.03, 1.035, 1.04, 2.0,
        ] {
            let (disc, b) = (CORNER + over, pyramid(5, CORNER + over));
            for chamfer in [false, true] {
                let by = fills(5, disc, 0.5, 10.0, false, chamfer);
                let d = made(&b, ring(&b, 5, false), 0.5, chamfer, proofs);
                right(&format!("{disc} chamfer {chamfer}"), &b, d, by, proofs);
            }
        }
    }
}

/// Three to eight sides and sizes that take the whole band past the rim in places. (Seven sides, 0.05 over
/// and a round of 1 are left out: the middle of its rail passes the rim by 3e-4, and the Boolean refuses.)
#[test]
fn other_numbers_of_sides_and_sizes() {
    for n in 3..=8 {
        for over in [0.06, 0.4, 1.0] {
            let b = pyramid(n, CORNER + over);
            for r in [0.1, 0.5, 1.0] {
                for chamfer in [false, true] {
                    let by = fills(n, CORNER + over, r, 10.0, false, chamfer);
                    let d = made(&b, ring(&b, n, false), r, chamfer, Proofs::Sample);
                    right(
                        &format!("{n} sides, {over} over, {r}, chamfer {chamfer}"),
                        &b,
                        d,
                        by,
                        Proofs::Sample,
                    );
                }
            }
        }
    }
}

/// The size whose contact on the wall, below a disc whose side gains `lean` for each unit up, comes `deep`
/// within that side carried on, in the middle of the edge, where the wall stands nearest the axis.
fn reaching(n: usize, (disc, lean): (f64, f64), chamfer: bool, deep: f64) -> f64 {
    let slope = wall(n, 0.0) / 36.0;
    let open = PI / 2.0 - atan(slope);
    let leg = (disc - deep - wall(n, 10.0)) / ((slope + lean) * sin(open));
    if chamfer { leg } else { leg * tan(open / 2.0) }
}

/// The least size that lies wholly past that side. A round's middle bends in farther than its contact on
/// the wall, so it is larger than the one whose contact reaches the side; a chamfer's is that one.
fn past(n: usize, (disc, lean): (f64, f64), chamfer: bool) -> f64 {
    if chamfer {
        return reaching(n, (disc, lean), chamfer, 0.0);
    }
    let open = PI / 2.0 - atan(wall(n, 0.0) / 36.0);
    (disc - wall(n, 10.0)) / (1.0 / tan(open / 2.0) + lean - (1.0 + lean * lean).sqrt())
}

/// How deep the contact comes within the side at the size a refusal names.
const DEEP: f64 = 0.005;

/// A round or chamfer that lies wholly past the disc is refused as too large. The size it names is the one
/// whose contact still comes [`DEEP`] within the disc's side, and builds, right and clean; one edge by itself
/// names the same.
#[test]
fn a_size_wholly_past_the_disc_names_one_that_builds() {
    for (n, lean) in [(7, 0.0), (8, 0.0), (8, 0.25), (8, -0.25)] {
        let disc = CORNER + 0.06;
        let side = Disc {
            centre: 0.0,
            radius: disc,
            tan: lean,
        };
        let b = if lean == 0.0 {
            pyramid(n, disc)
        } else {
            side.on(n)
        };
        for chamfer in [false, true] {
            let asked = 1.05 * past(n, (disc, lean), chamfer);
            let fit = reaching(n, (disc, lean), chamfer, DEEP);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let name =
                    format!("{n} sides, leaning {lean}, {asked}, chamfer {chamfer}, {proofs:?}");
                let named = |edges: Vec<EdgeId>| match made(&b, edges, asked, chamfer, proofs) {
                    Err(scx_blend::InsertError::TooLarge { fits, .. }) => fits,
                    d => panic!("{name}: {:?}", d.map(|_| "built")),
                };
                let ring = ring(&b, n, false);
                let fits = named(ring.clone());
                assert!((fits - fit).abs() < 1e-5, "{name}: {fits} for {fit}");
                let one = named(ring[..1].to_vec());
                assert!((one - fit).abs() < 1e-5, "{name}: one {one} for {fit}");
                let by = if lean == 0.0 {
                    fills(n, disc, fits, 10.0, false, chamfer)
                } else {
                    side.fills(n, fits, 10.0, false, chamfer)
                };
                right(&name, &b, made(&b, ring, fits, chamfer, proofs), by, proofs);
            }
        }
    }
}

/// A short grant ends as spent, or with the whole answer, never with another: no refusal without its size.
#[test]
fn a_short_grant_names_no_other_size() {
    let b = pyramid(8, CORNER + 0.06);
    let edges = ring(&b, 8, false);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let run = |grant: u64, stop: &Stop| {
            let settings = Settings::new().with_proofs(proofs).with_budget(grant);
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(2.0)),
                section: Section::Circle,
            };
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let refused = blend(&b, &[ask], &mut cx).map(|_| ()).unwrap_err();
            (refused, scratch.charged())
        };
        let go = Stop::new();
        let (full, whole) = run(u64::MAX, &go);
        assert_eq!(full.kind(), ErrorKind::Refused, "{proofs:?}: {full}");
        let mut short = 0;
        for grant in (0..48).map(|k| whole / 48 * k).chain(whole - 16..whole) {
            let (e, _) = run(grant, &go);
            if e.kind() == ErrorKind::Exhausted {
                short += 1;
            } else {
                assert_eq!(e, full, "{proofs:?}: {grant} of {whole}");
            }
        }
        assert!(short >= 24, "{proofs:?}: {short}");
        let stop = Stop::new();
        stop.set();
        assert_eq!(run(u64::MAX, &stop).0.kind(), ErrorKind::Cancelled);
    }
}

/// The joints on both sides of the disc in one call and one ring after the other, and the disc's seam at a
/// corner, beside it and between two.
#[test]
fn both_rings_in_any_order_and_the_seam_anywhere() {
    let by = |disc: f64, up| fills(5, disc, 0.5, if up { 14.0 } else { 10.0 }, up, false);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for disc in [17.34, 17.8, 18.0] {
            let b = pyramid(5, disc);
            let all = by(disc, false) + by(disc, true);
            for first in [false, true] {
                let one = made(&b, ring(&b, 5, first), 0.5, false, proofs).unwrap();
                let two = made(&one, ring(&one, 5, !first), 0.5, false, proofs);
                right(
                    &format!("{disc}, above first {first}"),
                    &b,
                    two,
                    all,
                    proofs,
                );
            }
            let both = made(&b, joints(&b, 5, disc), 0.5, false, proofs);
            right(&format!("{disc}, both"), &b, both, all, proofs);
            for turn in [0.005, 0.6131, PI / 5.0, 1.226, 1.9] {
                let b = turned(5, disc, turn);
                let d = made(&b, ring(&b, 5, false), 0.5, false, proofs);
                right(
                    &format!("{disc}, seam at {turn}"),
                    &b,
                    d,
                    by(disc, false),
                    proofs,
                );
            }
        }
    }
}

/// A disc about `(centre, 0)`, `radius` wide at z = 10 and `tan` wider for each unit up: its side leans.
#[derive(Clone, Copy)]
struct Disc {
    centre: f64,
    radius: f64,
    tan: f64,
}

impl Disc {
    fn on(self, n: usize) -> Brep {
        let at = frame([self.centre, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let radii = [self.radius, self.radius + 4.0 * self.tan].map(mm);
        let disc = under(Proofs::Prove, |cx| {
            scx_make::cone(&at, radii, mm(4.0), cx).unwrap().body
        });
        union(&bare(n), &disc)
    }

    /// The area of the regular polygon whose sides stand `inner` from the axis, within the disc's side at `z`.
    fn area(self, n: usize, inner: f64, z: f64) -> f64 {
        let r = self.radius + self.tan * (z - 10.0);
        let long = inner / cos(PI / n as f64);
        let at = |i: usize| {
            let a = TAU / n as f64 * i as f64;
            [long * cos(a) - self.centre, long * sin(a)]
        };
        // from the disc's axis, side by side: a triangle where the side is within, a sector where it is not
        let piece = |p: [f64; 2], q: [f64; 2]| {
            let cross = p[0] * q[1] - p[1] * q[0];
            let mid = [f64::midpoint(p[0], q[0]), f64::midpoint(p[1], q[1])];
            if mid[0] * mid[0] + mid[1] * mid[1] <= r * r {
                cross / 2.0
            } else {
                r * r * atan2(cross, p[0] * q[0] + p[1] * q[1]) / 2.0
            }
        };
        let mut sum = 0.0;
        for i in 0..n {
            let (p, q) = (at(i), at(i + 1));
            let d = [q[0] - p[0], q[1] - p[1]];
            let (a, b) = (d[0] * d[0] + d[1] * d[1], p[0] * d[0] + p[1] * d[1]);
            let c = p[0] * p[0] + p[1] * p[1] - r * r;
            let root = (b * b - a * c).max(0.0).sqrt();
            let mut t = vec![0.0, 1.0];
            t.extend(
                [(-b - root) / a, (-b + root) / a]
                    .into_iter()
                    .filter(|t| *t > 0.0 && *t < 1.0),
            );
            t.sort_by(f64::total_cmp);
            let on = |t: f64| [p[0] + t * d[0], p[1] + t * d[1]];
            sum += t.windows(2).map(|w| piece(on(w[0]), on(w[1]))).sum::<f64>();
        }
        sum
    }

    /// What the blends of `r` along the joints at `z` add, `up` over them or below.
    fn fills(self, n: usize, r: f64, z: f64, up: bool, chamfer: bool) -> f64 {
        let slope = wall(n, 0.0) / 36.0;
        let s = if up { 1.0 } else { -1.0 };
        let open = PI / 2.0 + s * atan(slope);
        let leg = if chamfer { r } else { r / tan(open / 2.0) };
        let high = leg * sin(open);
        let out = |h: f64| {
            let foot = wall(n, z) + leg;
            if chamfer {
                return foot - h / high * (leg - leg * cos(open));
            }
            foot - (r * r - (r - h) * (r - h)).max(0.0).sqrt()
        };
        // h = high t^2: smooth where the round leaves the disc
        let f = |t: f64| {
            let h = high * t * t;
            let z = z + s * h;
            (self.area(n, out(h), z) - self.area(n, wall(n, z), z)) * 2.0 * high * t
        };
        // Simpson's rule, each stretch halved until its halves agree with it
        let mut sum = 0.0;
        let mut open = vec![(0.0, 1.0, f(0.0), f(0.5), f(1.0), 0)];
        while let Some((a, b, fa, fm, fb, deep)) = open.pop() {
            let (m, w) = (f64::midpoint(a, b), b - a);
            let (l, h) = (f(f64::midpoint(a, m)), f(f64::midpoint(m, b)));
            let whole = w / 6.0 * (fa + 4.0 * fm + fb);
            let halves = w / 12.0 * (fa + 4.0 * l + 2.0 * fm + 4.0 * h + fb);
            if deep >= 6 && ((whole - halves).abs() < 1e-10 * w || deep >= 30) {
                sum += halves;
            } else {
                open.push((a, m, fa, l, fm, deep + 1));
                open.push((m, b, fm, h, fb, deep + 1));
            }
        }
        sum
    }
}

/// A disc beside the pyramid's axis and one whose side leans in or out: the side carried on ends the bands
/// there as it does on a straight disc about the axis, whose volume comes out by both integrals.
#[test]
fn a_disc_off_the_axis_or_with_a_leaning_side() {
    let straight = Disc {
        centre: 0.0,
        radius: 18.0,
        tan: 0.0,
    };
    let twice =
        straight.fills(5, 0.5, 10.0, false, false) - fills(5, 18.0, 0.5, 10.0, false, false);
    assert!(twice.abs() < 1e-8, "{twice}");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (centre, radius, tan) in [
            (0.3, 18.0, 0.0),
            (-0.3, 18.0, 0.0),
            (0.0, 17.6, 0.25),
            (0.0, 17.6, -0.25),
            (0.3, 18.0, -0.25),
        ] {
            let disc = Disc {
                centre,
                radius,
                tan,
            };
            let b = disc.on(5);
            for chamfer in [false, true] {
                let by = disc.fills(5, 0.5, 10.0, false, chamfer);
                let d = made(&b, ring(&b, 5, false), 0.5, chamfer, proofs);
                right(
                    &format!("{centre} {radius} {tan}, chamfer {chamfer}"),
                    &b,
                    d,
                    by,
                    proofs,
                );
            }
        }
    }
}

/// A trimmed ring is built again on at most three times what it takes, and no grant is overspent by one that
/// builds. One of the last few units short of what it takes, and every grant far short, ends as spent. A stop set
/// before it or while it runs is a stop. (A step inside the trim wants more left over than it spends, so what it
/// takes does not buy it again.)
#[test]
fn a_short_grant_or_a_stop_ends_a_trimmed_ring() {
    let b = pyramid(5, 17.4);
    let edges = ring(&b, 5, false);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let run = |grant: u64, stop: &Stop| {
            let settings = Settings::new().with_proofs(proofs).with_budget(grant);
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(0.5)),
                section: Section::Circle,
            };
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let got = blend(&b, &[ask], &mut cx).map(|d| d.done.report.work);
            (got, scratch.charged())
        };
        let go = Stop::new();
        let (said, whole) = run(u64::MAX, &go);
        // (a blend's report leaves out what is read before any route)
        let unsaid = whole - said.unwrap();
        assert!(unsaid < 10, "{proofs:?}: {unsaid}");
        let mut grants = (0..=32).map(|k| whole + whole / 16 * k);
        // each that does not build on the way there ends as spent
        let enough = grants.find(|g| match run(*g, &go).0 {
            Ok(_) => true,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{proofs:?} {g}: {e}");
                false
            }
        });
        assert!(enough.is_some(), "{proofs:?}: {whole}");
        let mut short = 0;
        for grant in (whole - 16..=whole).chain(enough) {
            match run(grant, &go) {
                (Ok(_), spent) => assert!(spent <= grant, "{proofs:?}: {spent} of {grant}"),
                (Err(e), _) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{proofs:?} {grant}: {e}");
                    short += 1;
                }
            }
        }
        assert!(short > 0, "{proofs:?}: {whole}");
        for grant in (0..32).map(|k| whole / 32 * k) {
            let e = run(grant, &go).0.unwrap_err();
            assert_eq!(
                e.kind(),
                ErrorKind::Exhausted,
                "{proofs:?} {grant} of {whole}: {e}"
            );
        }
        // set by another thread, it comes where it comes: a blend that is done by then is whole
        for part in 0..8 {
            let stop = Stop::new();
            if part == 0 {
                stop.set();
            }
            let got = std::thread::scope(|s| {
                s.spawn(|| {
                    std::thread::sleep(Duration::from_millis(4 * part));
                    stop.set();
                });
                run(u64::MAX, &stop).0
            });
            match got {
                Ok(_) => assert!(part > 0),
                Err(e) => assert_eq!(e.kind(), ErrorKind::Cancelled, "{proofs:?} {part}: {e}"),
            }
        }
    }
}
