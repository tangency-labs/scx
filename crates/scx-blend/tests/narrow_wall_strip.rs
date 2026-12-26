// Written for solidcorex. Apache-2.0.
//! A round that leaves a strip of the wall beside it about as narrow as the resolution (row
//! `PF7192`). A post of radius 5 stands `h` out of its foot and leans in by `theta` above; the rim
//! between is rounded by 1, whose foot on the post is `tan(theta / 2)` below the rim, so `gap` =
//! `h - tan(theta / 2)` of the post is left. The post on a net creased by 5e-8 at its cut (a net may
//! record a period up to 1e-4 open or creased) sways the foot, and with it the strip's height.
//!
//! A strip may go only where the edge left in its place lies on the round, within the resolution
//! (1e-5). A round on an exact torus runs on past its foot, and holds the post's lower edge to
//! second order; one on a net ends at its foot, so there a strip wider than the resolution anywhere
//! is a face. The insertion took it away up to the reach two vertices are one within (2e-5 and the
//! trace's bound), and left that edge 1.007e-5 to 2.0e-5 off the round: a definite `EdgeOffFace`. The
//! pin drops the strip up to 3e-5 high under an edge tolerance of 8e-5, and refuses the post creased
//! the other way.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Findings, Scope, Undecided, Why};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::sc::{block, cut, edge_at, extrude_xy, frame, mm, polygon, revolve_in};

/// `body` with the round wall `id`, about the upright line at `x0`, on a net over one turn that
/// records its period, its first leg after the cut turned outward by `crease` radians.
fn on_net(body: &Brep, id: FaceId, x0: f64, crease: f64) -> Brep {
    let face = body.face(id).unwrap();
    let turn = face.surface().domain().u.period().unwrap();
    let uv = face.uv_box().unwrap();
    let over =
        Extent2d::from_bounds(uv.x_min(), uv.y_min(), uv.x_min() + turn, uv.y_max()).unwrap();
    let n = face.surface().to_nurbs(&over).unwrap();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut pts = n.points().points().to_vec();
    for j in 0..cols {
        let (p, q) = (pts[j], pts[cols + j]);
        let leg = fmath::hypot(fmath::hypot(q[0] - p[0], q[1] - p[1]), q[2] - p[2]);
        let d = [p[0] - x0, p[1]];
        let out = fmath::hypot(d[0], d[1]);
        for i in 0..2 {
            pts[cols + j][i] += crease * leg * d[i] / out;
        }
    }
    let net = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, pts).unwrap(),
        n.weights().cloned(),
    )
    .unwrap();
    let net = net.with_period(ParamAxis::U).unwrap();
    let mut draft = body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let done = draft.finish(&Document::with_resolution(body.resolution()));
    done.map_err(|u| u.cause).unwrap().0
}

/// The edge `r` from the upright line at `x0`, at height `z`, all along it.
fn rim(body: &Brep, x0: f64, r: f64, z: f64) -> EdgeId {
    let found = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
        if [0.25, 0.5, 0.75].iter().all(|s| {
            let p = curve.point(interval.min() + s * interval.length());
            (p.z - z).abs() < 1e-9 && (fmath::hypot(p.x - x0, p.y) - r).abs() < 1e-9
        }))
    });
    found.unwrap().id()
}

fn round(body: &Brep, e: EdgeId, r: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    made(body, e, Size::Radius(mm(r)), Section::Circle, proofs)
}

fn made(
    body: &Brep,
    e: EdgeId,
    size: Size,
    section: Section,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    blend(body, &[ask], &mut cx)
}

/// What the full check finds in `b`.
fn checked(b: &Brep) -> Findings {
    let d = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-8).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The post about the upright line at `x`, and its rim's height.
fn post(theta: f64, gap: f64, x: f64) -> (Brep, f64) {
    let z = 1.0 + fmath::tan(0.5 * theta) + gap;
    let top = [5.0 - 2.0 * fmath::sin(theta), z + 2.0 * fmath::cos(theta)];
    let b = revolve_in(
        &frame([x, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 1.0],
            [5.0, 1.0],
            [5.0, z],
            top,
            [0.0, top[1]],
        ]),
    );
    (b, z)
}

/// The rounded post's volume: the foot, the strip, the round's zone (radius `4 + sqrt(1 - s^2)` at
/// `s` above its centre) and the cone's.
fn rounded(theta: f64, gap: f64) -> f64 {
    let (s, c) = (fmath::sin(theta), fmath::cos(theta));
    let round = 17.0 * s - s * s * s / 3.0 + 4.0 * (s * c + theta);
    let (from, to) = (4.0 + c, 5.0 - 2.0 * s);
    let high = fmath::tan(0.5 * theta) + 2.0 * c - s;
    PI * (36.0 + 25.0 * gap + round + high * (from * from + from * to + to * to) / 3.0)
}

/// The rounded rim of the post, its strip there (seven faces) or gone (six): nothing found and the
/// closed form's volume. What the check leaves open is returned.
fn holds(theta: f64, gap: f64, x: f64, crease: Option<f64>, stands: bool) -> usize {
    left_open(theta, gap, x, crease, stands)
        .iter()
        .map(|(_, _, open)| open.len())
        .sum()
}

/// [`holds`]'s two bodies, each with its mode and what the check leaves open on it.
fn left_open(
    theta: f64,
    gap: f64,
    x: f64,
    crease: Option<f64>,
    stands: bool,
) -> Vec<(Proofs, Brep, Vec<Undecided>)> {
    let what = format!("theta {theta}, gap {gap:e}, x {x}, crease {crease:?}");
    let (plain, z) = post(theta, gap, x);
    let e = rim(&plain, x, 5.0, z);
    let mut beside = plain.edge(e).unwrap().fins().map(|f| f.face);
    let side = beside.find(|&f| matches!(plain.face(f).unwrap().surface(), Surface::Cylinder(_)));
    let body = crease.map_or_else(|| plain.clone(), |t| on_net(&plain, side.unwrap(), x, t));
    let mut open = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let out = round(&body, e, 1.0, proofs)
            .unwrap_or_else(|x| panic!("{what}, {proofs:?}: {x}"))
            .done
            .body;
        let found = checked(&out);
        assert!(
            found.list.is_empty(),
            "{what}, {proofs:?}: {:?}",
            found.list
        );
        assert_eq!(found.class, Class::Solid, "{what}, {proofs:?}");
        assert_eq!(
            out.faces().count(),
            6 + usize::from(stands),
            "{what}, {proofs:?}"
        );
        // the strip's volume is `25 pi gap`, 7.9e-4 at the resolution; the crease moves the round
        // by less than its first leg's 2.5e-7 over the sine of a wedge, on 31 of area
        let (got, want) = (vol(&out), rounded(theta, gap));
        assert!(
            (got - want).abs() < 3e-5,
            "{what}, {proofs:?}: {got} {want}"
        );
        open.push((proofs, out, found.undecided));
    }
    open
}

/// Nothing is left open on the creased post with a strip of `gap`, but where the strip is the
/// resolution high and the crease only narrows it: there, in each mode, at most the one pair of the
/// strip's own two edges, at the allowance, which lies in the gap's bracket.
fn at_most_the_limit(theta: f64, gap: f64, crease: f64) {
    let zone = 1e-5;
    let at_limit = (gap - zone).abs() < 1e-15 && crease > 0.0;
    for (proofs, body, open) in left_open(theta, gap, 0.0, Some(crease), true) {
        let what = format!("theta {theta}, gap {gap:e}, crease {crease:e}, {proofs:?}: {open:?}");
        // the height of an edge that runs round the wall at the strip, to twice the resolution
        let height = |e: EdgeId| {
            let edge = body.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("{what}: no curve");
            };
            let heights = [0.1, 0.3, 0.5, 0.7, 0.9].map(|s| {
                let p = curve.point(interval.min() + s * interval.length());
                assert!((fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-5, "{what}: {p:?}");
                p.z - 1.0
            });
            heights.into_iter().fold(0.0, f64::max)
        };
        match open.as_slice() {
            [] => {}
            [
                Undecided::EdgesWithinCoincidence {
                    a,
                    b,
                    gap: found,
                    why: Why::AtAllowance,
                    ..
                },
            ] if at_limit => {
                assert!(found.lower() <= zone && zone <= found.upper(), "{what}");
                assert!(found.upper() - found.lower() < 1e-12, "{what}");
                // the foot's edge at the bottom, the round's rail a strip above it
                let (low, high) = (height(*a).min(height(*b)), height(*a).max(height(*b)));
                assert!(
                    low.abs() < 1e-9 && (high - gap).abs() < 1e-9,
                    "{what}: {low}, {high}"
                );
            }
            _ => panic!("{what}"),
        }
    }
}

/// The strip the round leaves on the creased post, about 1e-5 high: wider somewhere than the
/// resolution, it stays. The crease moves the wall's first leg alone, so round the rest of the turn
/// the strip is `gap` high: where that is the resolution itself and the crease only narrows the
/// strip, its two edges are the resolution apart, to rounding. Whether they are further is no
/// question the check can settle, and it may leave that pair open, at its allowance.
#[test]
fn a_strip_wider_than_the_resolution_somewhere_stays() {
    for theta in [0.1, 1.0] {
        for gap in [1e-5, 1.0001e-5, 1.5e-5] {
            for crease in [5e-8, -5e-8] {
                at_most_the_limit(theta, gap, crease);
            }
        }
    }
}

/// Walls a hundredth apart: the foot sways by 8e-6, so a strip of 5e-6 is 1.3e-5 high somewhere and
/// stays, pinched to a point at its seam. Whether the round crosses the walls it touches so flatly
/// the check may leave open, as it does beside a strip of 4e-5; it finds nothing.
#[test]
fn a_strip_the_foots_sway_widens_stays() {
    for gap in [1e-5, 1.5e-5] {
        holds(0.01, gap, 0.0, Some(5e-8), true);
    }
    for gap in [5e-6, 9e-6, 1e-5, 1.5e-5] {
        holds(0.01, gap, 0.0, Some(-5e-8), true);
    }
}

/// On the smooth post, a cylinder or its net, the round is the exact torus, which holds the post's
/// lower edge: the strip goes up to the reach, and the body is the closed form's all the same.
#[test]
fn an_exact_round_runs_on_over_the_strip() {
    for wall in [None, Some(0.0)] {
        for (gap, stands) in [
            (9e-6, false),
            (1.1e-5, false),
            (1.9e-5, false),
            (3e-5, true),
        ] {
            assert_eq!(holds(0.1, gap, 0.0, wall, stands), 0);
        }
    }
    // a foot past the post's end by as little is on it
    assert_eq!(holds(0.1, -1.1e-5, 0.0, None, false), 0);
}

/// A strip nowhere as wide as the resolution goes.
#[test]
fn a_strip_below_the_resolution_goes() {
    for crease in [5e-8, -5e-8] {
        assert_eq!(holds(0.1, 5e-6, 0.0, Some(crease), false), 0);
        assert_eq!(holds(1.0, 9e-6, 0.0, Some(crease), false), 0);
    }
}

/// Two metres from the origin the answers are the same.
#[test]
fn a_strip_far_from_the_origin_is_judged_alike() {
    for (gap, crease, stands) in [
        (5e-6, 5e-8, false),
        (1e-5, 5e-8, true),
        (1e-5, -5e-8, true),
        (1.5e-5, 0.0, false),
    ] {
        assert_eq!(holds(0.1, gap, 2000.0, Some(crease), stands), 0);
    }
}

/// Where the far edge of a ledge runs: up the wall behind it, down the ledge's back, or up one half
/// and down the other, two pieces of one line.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Far {
    Up,
    Split,
}

/// A block 20 x 30 x 20 with a ledge at z 10 along its front, `5 + from` deep at x 0 and `5 + to`
/// at x 20; behind the ledge the wall goes up, or for [`Far::Split`] down to z 5 past x 10. With its
/// volume. The block starts at x `at`.
fn ledge(at: f64, from: f64, to: f64, far: Far) -> (Brep, f64) {
    let to_x = |pts: [[f64; 2]; 4]| polygon(&pts.map(|[x, y]| [at + x, y]));
    let deep = |x: f64| 5.0 + from + (to - from) * x / 20.0;
    let front = extrude_xy(
        to_x([
            [-1.0, -1.0],
            [21.0, -1.0],
            [21.0, deep(21.0)],
            [-1.0, deep(-1.0)],
        ]),
        vec![],
        10.0,
        30.0,
    );
    let b = cut(&block([at, 0.0, 0.0], [20.0, 30.0, 20.0]), &front);
    let v = 12_000.0 - 200.0 * deep(10.0);
    if far == Far::Up {
        return (b, v);
    }
    let back = extrude_xy(
        to_x([
            [10.0, deep(10.0)],
            [21.0, deep(21.0)],
            [21.0, 40.0],
            [10.0, 40.0],
        ]),
        vec![],
        5.0,
        30.0,
    );
    (cut(&b, &back), v - 150.0 * (30.0 - deep(15.0)))
}

/// Row `PF7192`: the ledge's front edge rounded by the ledge's depth, which leaves `from` to `to` of
/// it. A G2 round's net ends at its rail: the ledge goes only where its far edge is within the
/// resolution of the rail all along, be that edge one piece or two, and else stays whole though it is
/// under the resolution at one end. A circle's cylinder holds one far edge up to the reach; two are
/// given to it only within the resolution. Nothing is found and nothing left open.
#[test]
fn a_ledge_stays_where_its_far_edge_would_be_off_the_round() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    for (far, from, to, section, faces) in [
        (Far::Up, 6e-6, 6e-6, g2, 8),
        (Far::Up, 1.5e-5, 1.5e-5, g2, 9),
        (Far::Up, 1.5e-5, 5e-6, g2, 9),
        (Far::Up, 1.5e-5, 1.5e-5, Section::Circle, 8),
        // row PF7387: the far edge slants off the cylinder's ruling
        (Far::Up, 1.5e-5, 5e-6, Section::Circle, 8),
        (Far::Up, 8e-6, 5e-6, Section::Circle, 8),
        (Far::Split, 6e-6, 6e-6, g2, 11),
        (Far::Split, 1.5e-5, 1.5e-5, g2, 12),
        (Far::Split, 3e-5, 5e-6, g2, 12),
        (Far::Split, 1.5e-5, 1.5e-5, Section::Circle, 12),
    ] {
        for at in [0.0, 2000.0] {
            let (b, v) = ledge(at, from, to, far);
            let want = v - 20.0 * (1.0 - PI / 4.0) * 25.0;
            let e = edge_at(&b, [at + 7.0, 0.0, 10.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{far:?} {from:e} {to:e} {section:?} at {at}, {proofs:?}");
                let doc = Document::with_resolution(b.resolution());
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(mm(5.0)),
                    section,
                };
                let out = blend(&b, &[ask], &mut cx)
                    .unwrap_or_else(|x| panic!("{what}: {x}"))
                    .done
                    .body;
                let found = checked(&out);
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
                assert_eq!(found.class, Class::Solid, "{what}");
                assert_eq!(out.faces().count(), faces, "{what}");
                assert!(
                    (vol(&out) - want).abs() < 1e-6,
                    "{what}: {} {want}",
                    vol(&out)
                );
            }
        }
    }
}

/// Row `PF7388`: the post's rim chamfered by its wall's height less `gap`. The chamfer runs on past
/// its rail at its slope, and the far edge, a circle, is lifted level onto its cone, `gap tan(theta /
/// 2)` away: within the resolution the strip goes and the edge records that, past it (from 1.83e-5 at
/// 1 rad, 1.19e-5 at 1.4) the strip stays. The volume is the
/// foot, the strip and two frusta; an edge that stands off its face leaves a sliver open, whose flux
/// is at most a third of its area by the distance from the origin, 5.1.
#[test]
fn a_chamfer_takes_the_strip_whose_far_edge_it_holds() {
    let frustum = |high: f64, a: f64, b: f64| PI * high * (a * a + a * b + b * b) / 3.0;
    for (theta, gap, stands) in [
        (1.0, 9e-6, false),
        (1.0, 1.2e-5, false),
        (1.0, 1.5e-5, false),
        (1.0, 1.9e-5, true),
        (1.0, 2.1e-5, true),
        (1.4, 1.1e-5, false),
        (1.4, 1.9e-5, true),
    ] {
        let (b, z) = post(theta, gap, 0.0);
        let e = rim(&b, 0.0, 5.0, z);
        let d = fmath::tan(0.5 * theta);
        let (s, c) = (fmath::sin(theta), fmath::cos(theta));
        let (from, to) = (5.0 - d * s, 5.0 - 2.0 * s);
        let want = PI * (36.0 + 25.0 * gap)
            + frustum(d * (1.0 + c), 5.0, from)
            + frustum((2.0 - d) * c, from, to);
        let off = if stands {
            0.0
        } else {
            gap * fmath::tan(0.5 * theta)
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{theta} {gap:e} {proofs:?}");
            let size = Size::Chamfer(Chamfer::Equal(mm(d)));
            let out = made(&b, e, size, Section::Chord, proofs)
                .unwrap_or_else(|x| panic!("{what}: {x}"))
                .done
                .body;
            let found = checked(&out);
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            assert_eq!(out.faces().count(), 6 + usize::from(stands), "{what}");
            let (got, room) = (vol(&out), off * 10.0 * PI * 5.1 / 3.0 + 1e-7 * want);
            assert!((got - want).abs() < room, "{what}: {got} {want}");
        }
    }
}
