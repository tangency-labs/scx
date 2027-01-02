// Written for solidcorex. Apache-2.0.
//! Row `PF14411`: a block 60 x 40 x 30 with one top edge chamfered 12, the slope's edge on the side
//! chamfered `s` (the bevel), and the top edge that ends at that corner rounded `R`, a little more
//! than `s`: the round runs onto the bevel. Then, in one call, the bevel's edge on the side and the
//! curved edge where the round runs onto the bevel are rounded `r`, smaller than `R`.
//!
//! The ball rolls up inside the first round, over onto the top a distance `r - √2 (R - s)`
//! before the slope, and on between the top and the bevel until the slope cuts it. What the first
//! round would have it do past the top is not part of it: with `r` over about `0.586 R` that ball
//! turns back before it comes to the slope's edge.
//!
//! The truth is worked out from the definition alone ([`taken`]): what is left is every ball of
//! radius `r` that fits between the side, the first round, the top and the bevel, cut by the slope.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const Q: f64 = FRAC_1_SQRT_2;

fn sq(x: f64) -> f64 {
    x * x
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge nearest `q` of those that pass within 0.02 of it.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=2000 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 2000.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 0.02, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn with(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    settings: &Settings,
    stop: &Stop,
) -> (Result<Blended, InsertError>, u64) {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    let got = blend(body, &asks, &mut cx);
    let work = got.as_ref().map_or(0, |b| b.done.report.work);
    (got, work)
}

fn made(body: &Brep, at: [f64; 3], size: Size) -> Brep {
    let edges = vec![edge_at(body, at)];
    let (got, _) = with(body, edges, size, &Settings::new(), &Stop::new());
    got.unwrap().done.body
}

/// The block with its slope, its bevel `s` and its first round `big`.
fn block(s: f64, big: f64) -> Brep {
    let doc = Document::default();
    let p = [[0.0, 0.0], [60.0, 0.0], [60.0, 40.0], [0.0, 40.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), &doc)
        .unwrap()
        .body;
    let equal = |d| Size::Chamfer(Chamfer::Equal(mm(d)));
    let b = made(&b, [60.0, 20.0, 30.0], equal(12.0));
    let b = made(&b, [54.0, 0.0, 24.0], equal(s));
    made(&b, [20.0, 0.0, 30.0], Size::Radius(mm(big)))
}

/// The bevel's edge on the side, and the curved edge where the first round runs onto the bevel.
fn picks(b: &Brep, s: f64, big: f64) -> [EdgeId; 2] {
    let y = big * (1.0 - Q);
    [
        edge_at(b, [54.0 - s * Q, 0.0, 24.0 - s * Q]),
        edge_at(b, [48.0 - SQRT_2 * (s - y) + y, y, 30.0 - y]),
    ]
}

/// What the second round takes away, by integrals over `(y, z)`, to 3e-5 for the sizes asked here.
///
/// The bevel is `x = g(y, z) = 78 - z - √2 (s - y)`, the slope `x = 78 - z`. Of the balls that fit,
/// those touching the bevel have their centre on `x = g - 2 r` over the profile shrunk by `r`, whose
/// border is the line `y = r`, the arc of radius `R - r` and the line `z = 30 - r`. Where the
/// bevel's own foot at `(y, z)` belongs to a centre inside that profile, the bevel stays; elsewhere
/// the part now ends at the farthest `x` of any ball with its centre over the border, found along
/// the border's length. Far below the top nothing changes along the bevel's edge: there the piece
/// is the round of a straight edge of 135 degrees, its area times the way of its centroid down to
/// `x = 60`.
fn taken(s: f64, big: f64, r: f64) -> f64 {
    let g = |y: f64, z: f64| 78.0 - z - (s - y) * SQRT_2;
    let rho = big - r;
    let quarter = rho * PI / 2.0;
    let border = |u: f64| {
        let a = u.clamp(0.0, quarter) / rho;
        (
            big - rho * fmath::cos(a) + (u - quarter).max(0.0),
            30.0 - big + rho * fmath::sin(a) + u.min(0.0),
        )
    };
    let end = |y: f64, z: f64| {
        let (cy, cz) = (y + r * Q, z - 0.5 * r);
        let in_corner = cy < big && cz > 30.0 - big;
        let out = in_corner && sq(cy - big) + sq(cz - 30.0 + big) > rho * rho;
        if cy >= r && cz <= 30.0 - r && !out {
            return g(y, z);
        }
        let reach = |u: f64| {
            let (by, bz) = border(u);
            let h = r * r - sq(by - y) - sq(bz - z);
            if h >= 0.0 {
                g(by, bz) - 2.0 * r + h.sqrt()
            } else {
                -1e3 + h
            }
        };
        let (from, to) = (-6.0 * r - 5.0, quarter + s + 5.0 * r + 5.0);
        let step = (to - from) / 400.0;
        let at = (0..=400)
            .map(|i| from + step * f64::from(i))
            .max_by(|a, b| reach(*a).total_cmp(&reach(*b)))
            .unwrap();
        let (mut a, mut b) = (at - step, at + step);
        for _ in 0..60 {
            let (c, d) = (b - 0.6 * (b - a), a + 0.6 * (b - a));
            if reach(c) > reach(d) {
                b = d;
            } else {
                a = c;
            }
        }
        reach(0.5 * (a + b))
    };
    let nodes = crate::knife_tip_loop::gauss_legendre(20);
    // panels of twenty points over 0..1, as pairs of a place and a weight
    let over = |panels: u32| {
        let w = 1.0 / f64::from(panels);
        let mut at = Vec::new();
        for i in 0..panels {
            for (u, k) in &nodes {
                at.push((w * (f64::from(i) + 0.5 * (1.0 + u)), 0.5 * w * k));
            }
        }
        at
    };
    let low = 30.0 - big - 3.0 * r - 2.0;
    let (ys, zs) = (over(6), over(6));
    let mut total = 0.0;
    for cut in [0.0, s, big, s + 2.0 * r + 1.0].windows(2) {
        for (t, wy) in &ys {
            // the arc leaves the side upright: denser at both ends of the stretch
            let y = cut[0] + (cut[1] - cut[0]) * t * t * (3.0 - 2.0 * t);
            let wy = wy * (cut[1] - cut[0]) * 6.0 * t * (1.0 - t);
            let top = 30.0 - big + (big * big - sq(big - y.min(big))).sqrt();
            for (u, wz) in &zs {
                let z = top - (top - low) * u * u;
                let gone = g(y, z).min(78.0 - z) - end(y, z).min(78.0 - z);
                total += wy * wz * 2.0 * u * (top - low) * gone;
            }
        }
    }
    let half = PI / 8.0;
    let (kite, pie) = (r * r * fmath::tan(half), r * r * half);
    let way = (kite * (r * fmath::cos(half) + r / fmath::cos(half)) / 3.0
        - pie * 2.0 * r * fmath::sin(half) / (3.0 * half))
        / (kite - pie);
    let off = (r / fmath::cos(half) - way) * fmath::cos(3.0 * half);
    total + (kite - pie) * SQRT_2 * (low - (18.0 - SQRT_2 * (s + off)))
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(b, acc, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A sound solid that lost what [`taken`] says, its round ending on the slope at
/// the two places the ball between the top and the bevel has its feet there.
fn right(what: &str, before: &Brep, after: &Brep, [s, big, r]: [f64; 3], truth: f64) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(after, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    scx_check::contract(after, &mut cx, Contacts::Refused).unwrap();
    // the nine before and the round's three: along the side and the bevel, the first round and the
    // bevel, the top and the bevel. With `r` near `R` the first of them is in two pieces
    let n = after.faces().count();
    assert!(n == 12 || (n == 13 && r > 0.8 * big), "{what}: {n} faces");
    for q in [
        Point3::new(48.0, s + Q * r, 30.0),
        Point3::new(48.0 + 0.5 * r, s, 30.0 - 0.5 * r),
    ] {
        let d = (after.vertices())
            .map(|v| (v.point() - q).length())
            .fold(f64::INFINITY, f64::min);
        assert!(d < 1e-4, "{what}: no corner at {q:?}, the nearest {d} off");
    }
    let gone = vol(before) - vol(after);
    assert!(
        (gone - truth).abs() < 1e-4,
        "{what}: took {gone}, by hand {truth}"
    );
}

/// The ball turns back inside the first round before it comes to the slope's edge (the first
/// five), or the slope's edge runs on in one line past the first round (the last three, whose arc
/// in the slope is thinner than the resolution). Both pick orders.
#[test]
fn a_bevels_edge_and_the_round_that_runs_onto_it_are_rounded_together() {
    for (s, over, r) in [
        (3.0, 1.001, 2.5),
        (3.0, 1.03, 2.9),
        (3.0, 1.1, 2.5),
        (2.0, 1.3, 2.5),
        (4.0, 1.01, 2.9),
        (3.0, 1.001, 1.0),
        (4.0, 1.0001, 2.0),
        (2.0, 1.001, 1.0),
    ] {
        let big = s * over;
        let b = block(s, big);
        let truth = taken(s, big, r);
        let [e, f] = picks(&b, s, big);
        for edges in [vec![e, f], vec![f, e]] {
            let what = format!("{s} {over} {r} {edges:?}");
            let (got, _) = with(
                &b,
                edges,
                Size::Radius(mm(r)),
                &Settings::new(),
                &Stop::new(),
            );
            let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            right(&what, &b, &got.done.body, [s, big, r], truth);
        }
    }
}

/// The same in Sample and in Prove, and with every face a spline copy of itself.
#[test]
fn it_builds_in_both_modes_and_on_spline_copies() {
    for (s, over, r) in [(3.0, 1.001, 2.5), (3.0, 1.001, 1.0)] {
        let big = s * over;
        let b = block(s, big);
        let truth = taken(s, big, r);
        let edges = picks(&b, s, big).to_vec();
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (body, twin) in [(&b, false), (&net, true)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{s} {over} {r} twin {twin} {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(twin);
                let size = Size::Radius(mm(r));
                let (got, _) = with(body, edges.clone(), size, &settings, &Stop::new());
                let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                right(&what, body, &got.done.body, [s, big, r], truth);
            }
        }
    }
}

/// On any budget it builds the same or says that the work ran out, from nothing up to the least
/// that is enough and one unit short of that; a stop set before it starts is answered as one.
#[test]
fn short_work_and_a_stop_are_told_as_themselves() {
    let (s, big, r) = (3.0, 3.003, 1.0);
    let b = block(s, big);
    let edges = picks(&b, s, big).to_vec();
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        with(&b, edges.clone(), Size::Radius(mm(r)), &settings, stop)
    };
    let (whole, work) = run(None, &Stop::new());
    let whole = vol(&whole.unwrap().done.body);
    let built = |limit: u64| match run(Some(limit), &Stop::new()).0 {
        Ok(got) => {
            assert!((vol(&got.done.body) - whole).abs() < 1e-9, "{limit}");
            true
        }
        Err(e) => {
            let kind = e.kind();
            assert_eq!(kind, ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
            false
        }
    };
    let (mut short, mut enough) = (0, 2 * work);
    assert!(!built(short) && built(enough));
    while enough - short > 1 {
        let mid = short + (enough - short) / 2;
        if built(mid) {
            enough = mid;
        } else {
            short = mid;
        }
    }
    for k in 0..16 {
        assert!(!built(short * k / 16), "{k} sixteenths of {short}");
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(None, &stop).0.err(),
        Some(InsertError::Stopped)
    ));
}
