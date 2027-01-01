// Written for solidcorex. Apache-2.0.
//! Row `PF8133`: a round wider than the bevel its edge ends on stops where the bevel ends, as a
//! chamfer does (row `PF2702`, `hell_chamfer.rs`; docs/12 `chamfer-notch-past-narrow-end-face`).
//!
//! The body is a tab `|y| <= 10`, `0 <= z <= 20`, from `x = 0` to `x = -60`, there bevelled by
//! `deep` across over a run of `run` along `x`, down to a narrower end `tail` long. Its long
//! bottom edges are blended. With `A(t)` the area of the blend's section further than `t` in
//! from the side, each edge takes `60 A(0)` of the tab and, the bevel having gone `t` in at
//! `run t / deep` past the edge's end, `(run / deep) int_0^deep A(t) dt` beside the bevel. The
//! narrow end past it keeps its corner whole.
//!
//! Row `PF8295`: with concave edges asked too. Rows `PF8578` and `PF8811`: with a corner at the
//! edge's far end.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, RollWhy, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceSide, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion on or off.
fn within<T>(proofs: Proofs, promote: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's tab past `x = -60`: `[l, t]`, the side `t` in at `x = -60 - l`. A bevel of 45
/// degrees, 3 across, and a narrower end 2 long.
const TAB: &[[f64; 2]] = &[[0.0, 0.0], [3.0, 3.0], [5.0, 3.0]];

/// The tab whose sides past `x = -60` run through `past`, `0 <= z <= 20`.
fn tab(past: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let side = |s: f64| past.iter().map(move |[l, t]| (-60.0 - l, s * (10.0 - t)));
    let mut pts = vec![(0.0, -10.0), (0.0, 10.0)];
    pts.extend(side(1.0));
    pts.extend(side(-1.0).rev());
    pts.dedup();
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p.0, p.1), Point2::new(q.0, q.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The long bottom edge at `y`.
fn long(b: &Brep, y: f64) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.y - y).abs() < 1e-9 && p.z.abs() < 1e-9 && p.x > -60.0
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

/// `A(t)` for a round of radius `r`.
fn round(r: f64) -> impl Fn(f64) -> f64 {
    move |t| {
        let q = (r - t).max(0.0);
        r * q - f64::midpoint(q * (r * r - q * q).sqrt(), r * r * fmath::asin(q / r))
    }
}

/// `A(t)` for a chamfer `up` the side and `across` the bottom.
fn cut(up: f64, across: f64) -> impl Fn(f64) -> f64 {
    move |t| {
        let q = (across - t).max(0.0);
        up * q * q / (2.0 * across)
    }
}

/// What one edge's blend takes, by its section's `A` and its `width` on the bottom, where it
/// goes on beside the sides `past` and no farther: `60 A(0)`, and beside each side that goes in
/// from `t0` to `t1` over `l`, `l / (t1 - t0) int_t0^t1 A(t) dt`.
fn taken(past: &[[f64; 2]], width: f64, a: impl Fn(f64) -> f64) -> f64 {
    let sides: f64 = past
        .windows(2)
        .map(|w| {
            let ([l0, t0], [l1, t1]) = (w[0], w[1]);
            if t1 - t0 < 1e-12 {
                return (l1 - l0) * a(t0);
            }
            let top = t1.min(width);
            if top <= t0 {
                return 0.0;
            }
            // Simpson in `t = top - w^2`, which takes out the round's root at its foot
            let n = 4000;
            let h = (top - t0).sqrt() / f64::from(n);
            let sum: f64 = (0..=n)
                .map(|i| {
                    let w = h * f64::from(i);
                    let k = if i == 0 || i == n {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    k * a((top - w * w).max(t0)) * 2.0 * w
                })
                .sum();
            (l1 - l0) / (t1 - t0) * sum * h / 3.0
        })
        .sum();
    60.0 * a(0.0) + sides
}

/// The blend asked of each edge.
#[derive(Debug, Clone, Copy)]
enum Ask {
    Round(f64),
    /// Back along the bottom, then up the side.
    Chamfer(f64, f64),
}

/// `ask` along `body`'s long bottom edges at `ys`.
fn along(body: &Brep, ys: &[f64], ask: Ask) -> BlendAsk {
    let edges: Vec<EdgeId> = ys.iter().map(|y| long(body, *y)).collect();
    let (size, section) = match ask {
        Ask::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        Ask::Chamfer(d, e) if d.to_bits() == e.to_bits() => {
            (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
        }
        Ask::Chamfer(first, second) => {
            let along = floor(body);
            let (first, second) = (mm(first), mm(second));
            let size = Chamfer::Distances {
                first,
                second,
                along,
            };
            (Size::Chamfer(size), Section::Chord)
        }
    };
    BlendAsk {
        edges,
        size,
        section,
    }
}

/// `body` blended along its long bottom edges at `ys`, clean under a full check, takes `want`
/// along each.
fn takes(body: &Brep, ys: &[f64], ask: Ask, want: f64, proofs: Proofs) -> Brep {
    let asked = along(body, ys, ask);
    let done = within(proofs, true, |cx| {
        blend_with(body, &[asked], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{ask:?} on {ys:?}: {e}"))
    .done
    .body;
    let full = within(proofs, true, |cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{ask:?} on {ys:?}: {full:?}");
    let (got, want) = (vol(body) - vol(&done), want * ys.len() as f64);
    // Simpson's error at a round's foot, where its section's area runs out as a power 3/2
    assert!(
        (got - want).abs() <= 1e-7,
        "{ask:?} on {ys:?}: took {got}, not {want}"
    );
    done
}

/// What [`Ask`] takes along one edge beside `past`.
fn takes_beside(past: &[[f64; 2]], ask: Ask) -> f64 {
    match ask {
        Ask::Round(r) => taken(past, r, round(r)),
        Ask::Chamfer(d, e) => taken(past, d, cut(e, d)),
    }
}

/// The bottom face.
fn floor(b: &Brep) -> FaceId {
    let sides = [long(b, -10.0), long(b, 10.0)].map(|e| {
        let on: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
        on
    });
    *sides[0].iter().find(|f| sides[1].contains(f)).unwrap()
}

/// The vertices at `x`, between the bottom and the top.
fn corners_at(b: &Brep, x: f64) -> usize {
    b.vertices()
        .filter(|v| {
            let p = v.point();
            (p.x - x).abs() < 1e-9 && p.z > 1e-9 && p.z < 20.0 - 1e-9
        })
        .count()
}

const BOTH: &[f64] = &[-10.0, 10.0];
const ONE: &[f64] = &[-10.0];

/// SolidCraft's body (their #33634): 24,919.717129 left, not 24,918.597184 with the round run on
/// along the narrow end, nor 24,919.437063 with the bevel's plane run on into it.
#[test]
fn a_round_wider_than_the_bevel_it_ends_on_stops_where_the_bevel_ends() {
    let body = tab(TAB);
    let want = takes_beside(&TAB[..2], Ask::Round(5.018));
    let b = takes(&body, BOTH, Ask::Round(5.018), want, Proofs::Sample);
    assert!((vol(&b) - 24_919.717_128_6).abs() < 1e-6, "{}", vol(&b));
    // each round's flat end stands on the narrow end's side at the bevel's foot; its far end is whole
    assert_eq!((corners_at(&b, -63.0), corners_at(&b, -65.0)), (2, 0));
}

/// Whether the rail, run on past the bevel, reaches the narrow end's far side or stops before it
/// is no matter: `4` stops before the end of the long one and `6` passes it.
#[test]
fn a_blends_end_at_a_bevel_does_not_turn_on_its_size_or_the_narrow_ends_length() {
    for tail in [2.0, 10.0] {
        let sides = [[0.0, 0.0], [3.0, 3.0], [3.0 + tail, 3.0]];
        let body = tab(&sides);
        for ask in [
            Ask::Round(4.0),
            Ask::Round(6.0),
            Ask::Chamfer(4.0, 4.0),
            Ask::Chamfer(6.0, 6.0),
            Ask::Chamfer(5.0, 4.0),
            Ask::Chamfer(4.0, 5.0),
        ] {
            let want = takes_beside(&sides[..2], ask);
            takes(&body, ONE, ask, want, Proofs::Sample);
        }
        let want = takes_beside(&sides[..2], Ask::Round(4.0));
        takes(&body, BOTH, Ask::Round(4.0), want, Proofs::Prove);
    }
}

#[test]
fn a_round_stops_where_a_steep_or_a_slight_bevel_ends() {
    for run in [1.0, 8.0] {
        let sides = [[0.0, 0.0], [run, 3.0], [run + 6.0, 3.0]];
        for ask in [Ask::Round(4.0), Ask::Round(6.0)] {
            let want = takes_beside(&sides[..2], ask);
            takes(&tab(&sides), ONE, ask, want, Proofs::Sample);
        }
    }
}

/// As wide as the bevel, or narrower, a round ends on the bevel itself.
#[test]
fn a_round_no_wider_than_the_bevel_ends_on_it() {
    let body = tab(TAB);
    for r in [2.0, 3.0] {
        let want = takes_beside(&TAB[..2], Ask::Round(r));
        let b = takes(&body, BOTH, Ask::Round(r), want, Proofs::Sample);
        assert_eq!(corners_at(&b, -63.0), 0);
    }
}

/// The front of the part beside a still narrower end caps the round flush.
#[test]
fn a_round_past_the_bevel_ends_on_the_front_face_there() {
    let sides = [[0.0, 0.0], [3.0, 3.0], [3.0, 4.5], [8.0, 4.5]];
    for r in [4.0, 5.018, 6.0] {
        let want = takes_beside(&sides[..2], Ask::Round(r));
        takes(&tab(&sides), ONE, Ask::Round(r), want, Proofs::Sample);
    }
}

/// With nothing of the part beyond the bevel, or an end that only goes in further, no narrower
/// end stands beside the round: it runs on to its foot, and leaves no stub of the edge's corner.
#[test]
fn a_round_runs_on_where_the_end_only_goes_in_further() {
    for sides in [
        &[[0.0, 0.0], [3.0, 3.0]][..],
        &[[0.0, 0.0], [3.0, 3.0], [8.0, 9.0]],
    ] {
        let want = takes_beside(sides, Ask::Round(5.018));
        takes(&tab(sides), ONE, Ask::Round(5.018), want, Proofs::Sample);
    }
}

/// The same faces written as nets, read as the planes they are.
#[test]
fn a_blend_stops_where_a_bevel_written_as_a_net_ends() {
    for tail in [2.0, 10.0] {
        let sides = [[0.0, 0.0], [3.0, 3.0], [3.0 + tail, 3.0]];
        let body = nurbs_twin(&tab(&sides), &[]).unwrap().body;
        for ask in [Ask::Round(4.0), Ask::Round(5.018), Ask::Chamfer(6.0, 6.0)] {
            let want = takes_beside(&sides[..2], ask);
            takes(&body, ONE, ask, want, Proofs::Sample);
        }
    }
}

/// A curved end is no narrower planar one: the round of 4 runs on past the quarter circle about
/// `(-1, 2)` from `(0, 0)` to `(1, 3)` and out over the flat front at `l = 1`, which must not cut
/// it: the circle stands out to `5^1/2 - 1` beside it. It takes `int_0^4 z(t) l(t) dt` past the
/// edge, `z` the round's height `t` in and `l` the end there. Capped on the front it left 0.183270 of
/// that standing. Alone, and with the other long edge, whose end is [`TAB`]'s.
#[test]
fn a_flat_face_past_a_curved_end_does_not_cut_the_round() {
    let doc = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(q(a[0], a[1]), q(b[0], b[1]));
    let round_end = Segment::arc(
        q(-59.0, -8.0),
        q(-61.0, -7.0),
        q(-60.0, -10.0),
        Sense::Forward,
    );
    let segs = vec![
        line([0.0, -10.0], [0.0, 10.0]),
        line([0.0, 10.0], [-60.0, 10.0]),
        line([-60.0, 10.0], [-63.0, 7.0]),
        line([-63.0, 7.0], [-65.0, 7.0]),
        line([-65.0, 7.0], [-65.0, -5.5]),
        line([-65.0, -5.5], [-61.0, -5.5]),
        line([-61.0, -5.5], [-61.0, -7.0]),
        round_end,
        line([-60.0, -10.0], [0.0, -10.0]),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let r = 4.0_f64;
    // `t = w^2` takes out the round's root at its side
    let n = 200_000;
    let h = r.sqrt() / f64::from(n);
    let past: f64 = (0..n)
        .map(|i| {
            let w = h * (f64::from(i) + 0.5);
            let t = w * w;
            let z = r - (r * r - (r - t) * (r - t)).sqrt();
            let l = if t < 3.0 {
                (5.0 - (t - 2.0) * (t - 2.0)).sqrt() - 1.0
            } else {
                1.0
            };
            z * l * 2.0 * w * h
        })
        .sum();
    let alone = 60.0 * round(r)(0.0) + past;
    let tabbed = takes_beside(&TAB[..2], Ask::Round(r));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for promote in [true, false] {
            for ys in [ONE, BOTH] {
                let asked = BlendAsk {
                    edges: ys.iter().map(|y| long(&body, *y)).collect(),
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let what = format!("{proofs:?}, promotion {promote}, {ys:?}");
                let done = within(proofs, promote, |cx| {
                    blend_with(&body, &[asked], &BlendOptions::default(), cx)
                })
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
                let full = within(proofs, promote, |cx| {
                    scx_check::check(&done, cx, Scope::Full)
                })
                .unwrap();
                assert!(full.list.is_empty(), "{what}: {full:?}");
                let want = if ys.len() == 1 { alone } else { alone + tabbed };
                let got = vol(&body) - vol(&done);
                assert!((got - want).abs() <= 1e-7, "{what}: took {got}, not {want}");
            }
        }
    }
}

/// Row `PF8295`: [`tab`] with a slot of 90 degrees `|y| <= 3`, 3 deep, in its front, `x = 0`,
/// whose root edge up the part at `(-3, 0)` is concave and apart from every other blend here.
fn slotted(past: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let mut pts = vec![
        (0.0, -10.0),
        (0.0, -3.0),
        (-3.0, 0.0),
        (0.0, 3.0),
        (0.0, 10.0),
    ];
    pts.extend(past.iter().map(|[l, t]| (-60.0 - l, 10.0 - t)));
    pts.extend(past.iter().rev().map(|[l, t]| (-60.0 - l, t - 10.0)));
    pts.dedup();
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p.0, p.1), Point2::new(q.0, q.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge up the part at `(x, y)`.
fn upright(b: &Brep, x: f64, y: f64) -> EdgeId {
    let found = b.edges().find(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()].iter().all(|t| {
            let p = curve.point(*t);
            (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9
        }),
        EdgeShape::Collapsed => false,
    });
    found.unwrap().id()
}

/// The slot's root edge.
fn root(b: &Brep) -> EdgeId {
    upright(b, -3.0, 0.0)
}

/// Every face `out` made of `asks` on `body` is in the result, rounds an edge of its own ask and
/// names the chain of the body's own plan that holds that edge; every pick has a face.
fn told_as_asked(body: &Brep, asks: &[BlendAsk], out: &Blended, what: &str) {
    let plan = scx_blend::plan(
        body,
        asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    for m in &out.made {
        assert!(out.done.body.face(m.face()).is_some(), "{what}: {m:?}");
        assert!(asks[m.ask()].edges.contains(&m.edge()), "{what}: {m:?}");
        let chain = &plan.chains()[m.chain()];
        assert!(
            chain.chain().links().iter().any(|l| l.covers(m.edge())),
            "{what}: {m:?} is not of its chain"
        );
    }
    for e in asks.iter().flat_map(|a| &a.edges) {
        assert!(
            out.made.iter().any(|m| m.edge() == *e),
            "{what}: {e:?} has no face"
        );
    }
}

/// What is asked of the body one turn is given.
type Turn<'a> = &'a dyn Fn(&Brep) -> Vec<BlendAsk>;

/// Row `PF8295`: with a concave edge asked too, each long edge's blend still stops at the
/// bevel's foot, and the concave round of `rho` adds `20 (1 - pi/4) rho^2`: the body of the two
/// asked one after the other, in either order. Where the blend's trace stopped short of the
/// narrow end's far side it was cut on the bevel's plane instead: 0.010483 mm^3 too much a round
/// of 4, 0.166667 a chamfer. In two asks in either order, and in one ask that holds edges of
/// both bends.
#[test]
fn a_concave_edge_asked_too_leaves_the_blend_at_the_bevels_foot() {
    let rho = 2.0;
    let fill = |r: f64| 20.0 * (1.0 - core::f64::consts::FRAC_PI_4) * r * r;
    let sized = |ask: Ask| match ask {
        Ask::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        Ask::Chamfer(d, _) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
    };
    let sharp = |edges: Vec<EdgeId>, ask: Ask| {
        let (size, section) = sized(ask);
        BlendAsk {
            edges,
            size,
            section,
        }
    };
    let check = |body: &Brep, turns: &[Turn<'_>], want: f64, proofs, what: &str| {
        let mut at = body.clone();
        for asks in turns {
            let asks = asks(&at);
            let out = within(proofs, true, |cx| {
                blend_with(&at, &asks, &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            told_as_asked(&at, &asks, &out, what);
            at = out.done.body;
        }
        let full = within(proofs, true, |cx| scx_check::check(&at, cx, Scope::Full)).unwrap();
        assert!(full.list.is_empty(), "{what}: {full:?}");
        let got = vol(body) - vol(&at);
        assert!((got - want).abs() <= 1e-7, "{what}: took {got}, not {want}");
    };
    for tail in [2.0, 10.0] {
        let sides = [[0.0, 0.0], [3.0, 3.0], [3.0 + tail, 3.0]];
        let body = slotted(&sides);
        for ask in [
            Ask::Round(4.0),
            Ask::Round(5.018),
            Ask::Chamfer(4.0, 4.0),
            Ask::Chamfer(6.0, 6.0),
        ] {
            for ys in [ONE, BOTH] {
                let cut = |b: &Brep| sharp(ys.iter().map(|y| long(b, *y)).collect(), ask);
                let round = |b: &Brep| sharp(vec![root(b)], Ask::Round(rho));
                let want = takes_beside(&sides[..2], ask) * ys.len() as f64 - fill(rho);
                let what = format!("tail {tail}, {ask:?} on {ys:?}");
                let together = |b: &Brep| vec![cut(b), round(b)];
                let turned = |b: &Brep| vec![round(b), cut(b)];
                check(&body, &[&together], want, Proofs::Sample, &what);
                check(&body, &[&turned], want, Proofs::Prove, &what);
                let (first, then) = (|b: &Brep| vec![cut(b)], |b: &Brep| vec![round(b)]);
                check(&body, &[&first, &then], want, Proofs::Sample, &what);
                check(&body, &[&then, &first], want, Proofs::Sample, &what);
            }
        }
        // one size on edges of both bends, in one ask
        for r in [4.0, 4.2] {
            let all = |b: &Brep| {
                let edges = vec![long(b, -10.0), root(b), long(b, 10.0)];
                vec![sharp(edges, Ask::Round(r))]
            };
            let back = |b: &Brep| {
                let mut asks = all(b);
                asks[0].edges.reverse();
                asks
            };
            let want = 2.0 * takes_beside(&sides[..2], Ask::Round(r)) - fill(r);
            let what = format!("tail {tail}, one ask of {r}");
            check(&body, &[&all], want, Proofs::Sample, &what);
            check(
                &body,
                &[&back],
                want,
                Proofs::Prove,
                &format!("{what}, reversed"),
            );
        }
    }
}

/// Row `PF8295`: the concave edge at the bevel's own foot, `(-63, -7)`, asked at 1 with the long
/// edge's blend. The blend goes first and its cap stands on that edge, so the edge asked is what
/// is left of it above the blend; the cap's own corner below is not asked.
///
/// The two walls turn by 45 degrees there, so the fill has the section `F` of area `tan(pi/8) -
/// pi/8`, all of it in the void below the tail's side `y = -7`. A chamfer of `d` leaves it
/// standing on the chamfer's plane, `z = d - 3 + s` at `s` below that side: it adds
/// `(23 - d) |F| - int_F s dA`.
#[test]
fn the_concave_edge_at_the_bevels_foot_is_filled_above_the_blend() {
    // `F` from the tail's tangent point to the bevel's, between the walls and the ball
    let reach = fmath::tan(core::f64::consts::FRAC_PI_8);
    let (lo, n) = (-reach, 200_000);
    let h = (reach / 2.0_f64.sqrt() - lo) / f64::from(n);
    let (mut area, mut moment) = (0.0, 0.0);
    for i in 0..n {
        let u = lo + h * (f64::from(i) + 0.5);
        let wall = u.max(0.0);
        let ball = 1.0 - (1.0 - (u + reach) * (u + reach)).sqrt();
        area += (ball - wall) * h;
        moment += (ball * ball - wall * wall) / 2.0 * h;
    }
    assert!((area - (reach - core::f64::consts::FRAC_PI_8)).abs() < 1e-10);
    let sides = [[0.0, 0.0], [3.0, 3.0], [13.0, 3.0]];
    let body = tab(&sides);
    let asks = |size: Size, section| {
        vec![
            BlendAsk {
                edges: vec![upright(&body, -63.0, -7.0)],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![long(&body, -10.0)],
                size,
                section,
            },
        ]
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [4.0, 6.0] {
            let asked = asks(Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
            let made = within(proofs, true, |cx| {
                blend_with(&body, &asked, &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("chamfer {d}: {e}"));
            told_as_asked(&body, &asked, &made, &format!("chamfer {d}"));
            let done = made.done.body;
            let full = within(proofs, true, |cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
            assert!(full.list.is_empty(), "chamfer {d}: {full:?}");
            let want = takes_beside(&sides[..2], Ask::Chamfer(d, d)) - ((23.0 - d) * area - moment);
            let got = vol(&body) - vol(&done);
            assert!(
                (got - want).abs() <= 1e-7,
                "chamfer {d}: took {got}, not {want}"
            );
        }
        // the fill's end on a round and its cap is not built: refused, never the edge left sharp
        for r in [4.0, 5.018, 6.0] {
            let asked = asks(Size::Radius(mm(r)), Section::Circle);
            let made = within(proofs, true, |cx| {
                blend_with(&body, &asked, &BlendOptions::default(), cx)
            });
            // by the end's own name, no defect
            let refused = made.err().unwrap();
            assert!(
                matches!(refused, InsertError::EndFaces { .. })
                    && refused.kind() == ErrorKind::Unsupported,
                "round {r}: {refused:?}"
            );
        }
    }
}
/// Row `PF8578`: [`tab`]'s long side `y = -10` met by a flange out to `y = -40`, `0 <= x <= 20`:
/// the long bottom edge, the flange's bottom edge at `x = 0` and the concave edge up the part
/// share the corner `(0, -10, 0)`, 60 from the bevel.
fn flanged(past: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let mut pts = vec![(0.0, -10.0), (0.0, -40.0), (20.0, -40.0), (20.0, 10.0)];
    pts.extend(past.iter().map(|[l, t]| (-60.0 - l, 10.0 - t)));
    pts.extend(past.iter().rev().map(|[l, t]| (-60.0 - l, t - 10.0)));
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p.0, p.1), Point2::new(q.0, q.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The flange's bottom edge at `x = 0`.
fn flange_foot(b: &Brep) -> EdgeId {
    let found = b.edges().find(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let p = curve.point(interval.mid());
            p.x.abs() < 1e-9 && (p.y + 25.0).abs() < 1e-9 && p.z.abs() < 1e-9
        }
        EdgeShape::Collapsed => false,
    });
    found.unwrap().id()
}

/// Row `PF8578`: a long edge's blend wider than the bevel, asked with the concave edge at its
/// other vertex. The corner lies 60 from the bevel, so whatever it takes, the bevel's end takes
/// what it takes beside [`tab`]: `int_0^3 A(t) dt` more than the same request on the part with no
/// bevel. A request that the passes part builds so; one whose corner keeps both bends in one
/// build is blended on the part filled to the bevel's foot (row `PF8811`). It was cut on the bevel's
/// plane carried on: `(d - 3)^3 / 6` too much a chamfer of `d`, 0.0105 to 0.578 a round. A chamfer beside a round goes second, along the
/// round: it builds where its rail stays on the faces past the bevel, and is refused where not.
#[test]
fn a_blend_past_a_bevel_stops_at_its_foot_beside_a_concave_edge_in_one_build() {
    let sized = |edge: EdgeId, ask: Ask| {
        let (size, section) = match ask {
            Ask::Round(r) => (Size::Radius(mm(r)), Section::Circle),
            Ask::Chamfer(d, _) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        };
        BlendAsk {
            edges: vec![edge],
            size,
            section,
        }
    };
    let run = |body: &Brep, l: Ask, f: bool, u: Ask, proofs| {
        let mut asks = vec![sized(long(body, -10.0), l)];
        if f {
            asks.push(sized(flange_foot(body), l));
        }
        asks.push(sized(upright(body, 0.0, -10.0), u));
        within(proofs, true, |cx| {
            blend_with(body, &asks, &BlendOptions::default(), cx)
        })
    };
    let bevel = [[0.0, 0.0], [3.0, 3.0]];
    let square = flanged(&[[0.0, 0.0]]);
    let mut wrong = Vec::new();
    for tail in [2.0, 10.0] {
        let body = flanged(&[bevel[0], bevel[1], [3.0 + tail, 3.0]]);
        for d in [2.0, 4.0, 5.018, 6.0] {
            let cut = Ask::Chamfer(d, d);
            for u in [2.0, 4.0, 7.0] {
                let turned = Ask::Chamfer(u, u);
                // long edge, with the flange's edge, upright, whether refused past the bevel
                let mut asked = vec![
                    (Ask::Round(d), false, Ask::Round(u), false),
                    (Ask::Round(d), true, Ask::Round(u), false),
                    (cut, false, turned, false),
                    (cut, true, turned, false),
                ];
                if u == 2.0 {
                    asked.push((cut, false, Ask::Round(u), d > 4.0 || tail < 10.0));
                    asked.push((cut, true, Ask::Round(u), false));
                }
                for (l, f, u, refused) in asked {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let what = format!("tail {tail}, {l:?}, flange {f}, {u:?}, {proofs:?}");
                        let made = run(&body, l, f, u, proofs);
                        if refused && d > 3.0 {
                            match made {
                                Err(InsertError::Unrolled { .. }) => {}
                                Err(e) => wrong.push(format!("{what}: {e:?}")),
                                Ok(_) => wrong.push(format!("{what}: built")),
                            }
                            continue;
                        }
                        let (made, plain) = match (made, run(&square, l, f, u, proofs)) {
                            (Ok(a), Ok(b)) => (a.done.body, b.done.body),
                            (a, b) => {
                                wrong.push(format!("{what}: {:?} {:?}", a.err(), b.err()));
                                continue;
                            }
                        };
                        let full =
                            within(proofs, true, |cx| scx_check::check(&made, cx, Scope::Full))
                                .unwrap();
                        if !full.list.is_empty() {
                            wrong.push(format!("{what}: {full:?}"));
                        }
                        let past = takes_beside(&bevel, l) - takes_beside(&[[0.0, 0.0]], l);
                        let got = (vol(&body) - vol(&made)) - (vol(&square) - vol(&plain));
                        if (got - past).abs() > 1e-7 {
                            wrong.push(format!("{what}: took {got}, not {past}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF8578`: the same without a concave edge. [`tab`]'s long edge meets the front's bottom
/// edge and its upright at a corner of three rounds, 60 from the bevel. Where the corner is a
/// setback, of two or three unlike sizes, the round of 4 stops at the bevel's foot all the same: on
/// the part filled to it (row `PF8811`). Cut on the bevel's plane it took 0.010483 mm^3 too much.
#[test]
fn a_round_past_a_bevel_stops_at_its_foot_where_its_far_corner_is_a_setback() {
    let front = |b: &Brep| {
        let found = b.edges().find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                p.x.abs() < 1e-9 && p.y.abs() < 1e-9 && p.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        });
        found.unwrap().id()
    };
    let bevel = [[0.0, 0.0], [3.0, 3.0]];
    let body = tab(&[bevel[0], bevel[1], [13.0, 3.0]]);
    let square = tab(&[[0.0, 0.0]]);
    let l = Ask::Round(4.0);
    let past = takes_beside(&bevel, l) - takes_beside(&[[0.0, 0.0]], l);
    for (f, u) in [
        (2.0, 3.0),
        (5.0, 3.0),
        (3.0, 5.0),
        (2.0, 2.0),
        (3.0, 3.0),
        (6.0, 6.0),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("front {f}, upright {u}, {proofs:?}");
            let run = |b: &Brep| {
                let sized = |edge: EdgeId, r: f64| BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let asks = [
                    sized(long(b, -10.0), 4.0),
                    sized(front(b), f),
                    sized(upright(b, 0.0, -10.0), u),
                ];
                within(proofs, true, |cx| {
                    blend_with(b, &asks, &BlendOptions::default(), cx)
                })
            };
            let made = run(&body);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
            let plain = run(&square)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            let full = within(proofs, true, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(full.list.is_empty(), "{what}: {full:?}");
            let got = (vol(&body) - vol(&made)) - (vol(&square) - vol(&plain));
            assert!((got - past).abs() <= 1e-7, "{what}: took {got}, not {past}");
        }
    }
}

/// Row `PF8811`: the corner at the front of [`tab`], its long bottom edge, the front's bottom edge
/// and the upright, asked in one request with sizes `l`, `f` and `u`; at both corners of the front
/// where `both`.
fn front_corner(body: &Brep, [l, f, u]: [Ask; 3], both: bool) -> Vec<BlendAsk> {
    let front = body.edges().find(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let p = curve.point(interval.mid());
            p.x.abs() < 1e-9 && p.y.abs() < 1e-9 && p.z.abs() < 1e-9
        }
        EdgeShape::Collapsed => false,
    });
    let mut picks = vec![
        (long(body, -10.0), l),
        (front.unwrap().id(), f),
        (upright(body, 0.0, -10.0), u),
    ];
    if both {
        picks.extend([(long(body, 10.0), l), (upright(body, 0.0, 10.0), u)]);
    }
    picks
        .into_iter()
        .map(|(edge, ask)| {
            let (size, section) = match ask {
                Ask::Round(r) => (Size::Radius(mm(r)), Section::Circle),
                Ask::Chamfer(d, _) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
            };
            BlendAsk {
                edges: vec![edge],
                size,
                section,
            }
        })
        .collect()
}

/// The part past the bevel, its sides the blend runs along, the sizes, whether at both corners, nets.
type Case<'a> = (&'a [[f64; 2]], &'a [[f64; 2]], [Ask; 3], bool, bool);

/// Row `PF8811`: three rounds or three chamfers at a corner, of one size, two or three, whose long
/// edge ends on a bevel at its far end. The corner lies 60 from the bevel, so the bevel's end takes
/// what one edge's blend takes there, `int A(t) dt` beside the sides up to its cap, whatever the
/// corner. The bevel is the body's own face still. On planes and on their nets.
#[test]
fn a_corner_of_three_leaves_the_blend_at_the_bevels_foot() {
    let (r, c) = (Ask::Round, |d| Ask::Chamfer(d, d));
    let foot = [[0.0, 0.0], [3.0, 3.0]];
    let tail = [foot[0], foot[1], [13.0, 3.0]];
    let short = [foot[0], foot[1], [5.0, 3.0]];
    let steep = [[0.0, 0.0], [1.0, 3.0], [11.0, 3.0]];
    // the sides past the bevel cap the blend flush: square to the edge, and leaning on out
    let shoulder = [foot[0], foot[1], [3.0, 4.5], [8.0, 4.5]];
    let lean = [foot[0], foot[1], [3.3, 6.0], [8.0, 6.0]];
    let cases: &[Case<'_>] = &[
        (&tail, &foot, [r(4.0); 3], false, false),
        (&short, &foot, [r(5.018); 3], false, false),
        (&tail, &foot, [r(6.0); 3], true, false),
        (&tail, &foot, [c(4.0); 3], false, false),
        (&short, &foot, [c(6.0); 3], true, false),
        (&tail, &foot, [r(4.0), r(4.0), r(2.0)], false, false),
        (&short, &foot, [r(5.018), r(2.0), r(5.018)], false, false),
        (&tail, &foot, [r(4.0), r(4.0), r(3.0)], false, false),
        (&tail, &foot, [r(5.018), r(4.0), r(3.0)], false, false),
        (&tail, &foot, [c(4.0), c(2.0), c(4.0)], false, false),
        (&short, &foot, [c(5.018), c(4.0), c(3.0)], false, false),
        (&steep, &steep[..2], [r(4.0); 3], false, false),
        (&shoulder, &foot, [r(6.0); 3], false, false),
        (&lean, &lean[..3], [r(6.0); 3], false, false),
        (&lean, &lean[..3], [c(4.0); 3], true, false),
        (&tail, &foot, [r(4.0); 3], false, true),
        (&shoulder, &foot, [c(6.0); 3], true, true),
    ];
    let mut wrong = Vec::new();
    for &(past, along, sizes, both, nets) in cases {
        let part = |past: &[[f64; 2]]| {
            let b = tab(past);
            if nets {
                nurbs_twin(&b, &[]).unwrap().body
            } else {
                b
            }
        };
        let (body, square) = (part(past), part(&[[0.0, 0.0]]));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{past:?}, {sizes:?}, both {both}, nets {nets}, {proofs:?}");
            let run = |b: &Brep| {
                let asks = front_corner(b, sizes, both);
                within(proofs, true, |cx| {
                    blend_with(b, &asks, &BlendOptions::default(), cx)
                })
            };
            let (made, plain) = match (run(&body), run(&square)) {
                (Ok(a), Ok(b)) => (a, b.done.body),
                (a, b) => {
                    wrong.push(format!("{what}: {:?} {:?}", a.err(), b.err()));
                    continue;
                }
            };
            if !nets {
                told_as_asked(&body, &front_corner(&body, sizes, both), &made, &what);
            }
            let out = &made.done.body;
            let full = within(proofs, true, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
            if !full.list.is_empty() {
                wrong.push(format!("{what}: {full:?}"));
            }
            let ends = if both { 2.0 } else { 1.0 };
            let want =
                ends * (takes_beside(along, sizes[0]) - takes_beside(&[[0.0, 0.0]], sizes[0]));
            let got = (vol(&body) - vol(out)) - (vol(&square) - vol(&plain));
            if (got - want).abs() > 1e-7 {
                wrong.push(format!("{what}: took {got}, not {want}"));
            }
            for f in body.faces() {
                let now = made.done.changes.faces.kept(f.id());
                if !now.iter().any(|&g| out.face(g).is_some()) {
                    wrong.push(format!("{what}: {:?} is gone", f.id()));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF8811`: what is still not built there is refused by name: rounds of unlike sizes set back
/// at a corner with a concave edge (the pin refuses them too).
#[test]
fn unlike_rounds_beside_a_concave_edge_past_a_bevel_are_refused() {
    let body = flanged(&[[0.0, 0.0], [3.0, 3.0], [13.0, 3.0]]);
    let round = |edge: EdgeId, r: f64| BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let asks = [
            round(long(&body, -10.0), 4.0),
            round(flange_foot(&body), 2.0),
            round(upright(&body, 0.0, -10.0), 2.0),
        ];
        let made = within(proofs, true, |cx| {
            blend_with(&body, &asks, &BlendOptions::default(), cx)
        });
        assert!(
            matches!(
                made,
                Err(InsertError::Unrolled {
                    why: RollWhy::NarrowEnd { .. },
                    ..
                })
            ),
            "{proofs:?}: {:?}",
            made.map(|o| vol(&body) - vol(&o.done.body))
        );
    }
}

/// `body` and the block between the corners `lo` and `hi` as one body.
fn with_block(body: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [
        p(lo[0], lo[1]),
        p(hi[0], lo[1]),
        p(hi[0], hi[1]),
        p(lo[0], hi[1]),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(lo[2]), mm(hi[2]));
    let block = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let (op, mut cx) = (BooleanOp::Union, PlainCx::new());
    boolean(body, &block.body, op, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// `body`'s front corner blended with `size` thrice, under `proofs`.
fn cornered(body: &Brep, size: Ask, proofs: Proofs) -> Result<Blended, InsertError> {
    let asks = front_corner(body, [size; 3], false);
    within(proofs, true, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx)
    })
}

/// Row `PF8811`: a separate solid beside the bevel, clear of the part, is kept as it was, each of
/// its faces told as itself, whether the blend's section passes over it past the bevel (`z = 0.2`)
/// or it stands above that. The part beside it is the one blended with nothing there.
#[test]
fn a_loose_solid_beside_the_bevel_is_kept_as_it_was() {
    let part = tab(TAB);
    for z in [0.2, 5.0] {
        let body = with_block(&part, [-62.5, -9.6, z], [-62.0, -9.1, z + 0.5]);
        let of_part = |f: &scx_brep::Face<'_>| {
            let b = f.bounding_box().unwrap();
            b.max().x - b.min().x > 0.6
                || b.max().y - b.min().y > 0.6
                || b.max().z - b.min().z > 0.6
        };
        let cube: Vec<FaceId> = body
            .faces()
            .filter(|f| !of_part(f))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(cube.len(), 6);
        for size in [Ask::Round(4.0), Ask::Chamfer(4.0, 4.0)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("z {z}, {size:?}, {proofs:?}");
                let made = cornered(&body, size, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                let alone = cornered(&part, size, proofs).unwrap();
                let out = &made.done.body;
                let [got, want] = [vol(out), vol(&alone.done.body) + 0.125];
                assert!((got - want).abs() < 1e-7, "{what}: {got}, not {want}");
                assert_eq!(out.faces().count(), alone.done.body.faces().count() + 6);
                for &f in &cube {
                    let now = made.done.changes.faces.kept(f);
                    let [g] = *now.as_slice() else {
                        panic!("{what}: {f:?} went to {now:?}");
                    };
                    let [was, is] = [body.face(f).unwrap(), out.face(g).unwrap()];
                    assert_eq!(was.surface(), is.surface(), "{what}: {f:?}");
                    assert_eq!(was.bounding_box(), is.bounding_box(), "{what}: {f:?}");
                }
                told_as_asked(&body, &front_corner(&body, [size; 3], false), &made, &what);
                let full = within(proofs, true, |cx| scx_check::check(out, cx, Scope::Full));
                assert!(full.unwrap().list.is_empty(), "{what}");
            }
        }
    }
}

/// A block between two corners.
type Block = [[f64; 3]; 2];

/// Row `PF8811`: an arm of the same solid between the bevel and its foot, off the bevel or from
/// the narrow end round to it, or one that stands flush on the side the blend would run on along,
/// beside a cap square to the edge and one that leans: refused by name, or the part blended as
/// without it.
#[test]
fn an_arm_of_the_part_beside_the_bevel_is_not_blended_away() {
    let square = [[0.0, 0.0], [3.0, 3.0], [13.0, 3.0]];
    let lean = [[0.0, 0.0], [3.0, 3.0], [3.3, 6.0], [13.0, 6.0]];
    let arms: &[(&str, bool, &[Block])] = &[
        (
            "off the bevel",
            true,
            &[[[-62.0, -9.6, 5.0], [-61.5, -6.0, 6.0]]],
        ),
        (
            "off the bevel, low",
            true,
            &[[[-62.0, -9.6, 0.5], [-61.5, -6.0, 1.0]]],
        ),
        (
            "round",
            true,
            &[
                [[-69.0, -9.6, 0.5], [-68.5, 0.0, 1.0]],
                [[-69.0, -9.6, 0.5], [-61.5, -9.1, 1.0]],
            ],
        ),
        (
            "flush, at the edge",
            false,
            &[
                [[-70.0, -12.0, 0.0], [-69.0, 0.0, 1.0]],
                [[-70.0, -12.0, 0.0], [-61.0, -10.0, 1.0]],
            ],
        ),
        (
            "flush, off the edge",
            false,
            &[
                [[-70.0, -12.0, 1.0], [-69.0, 0.0, 3.0]],
                [[-70.0, -12.0, 1.0], [-61.0, -10.0, 3.0]],
            ],
        ),
    ];
    let mut wrong = Vec::new();
    for past in [&square[..], &lean[..]] {
        let part = tab(past);
        for &(arm, inside, blocks) in arms {
            let body = blocks
                .iter()
                .fold(part.clone(), |b, [lo, hi]| with_block(&b, *lo, *hi));
            for size in [Ask::Round(4.0), Ask::Chamfer(4.0, 4.0)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{past:?}, {arm}, {size:?}, {proofs:?}");
                    let narrow = |e: &InsertError| {
                        matches!(
                            e,
                            InsertError::Unrolled {
                                why: RollWhy::NarrowEnd { .. },
                                ..
                            }
                        )
                    };
                    let took =
                        cornered(&body, size, proofs).map(|o| vol(&body) - vol(&o.done.body));
                    match took {
                        Err(e) if narrow(&e) => {}
                        Ok(got) if !inside => {
                            let alone = cornered(&part, size, proofs).unwrap();
                            let want = vol(&part) - vol(&alone.done.body);
                            if (got - want).abs() > 1e-7 {
                                wrong.push(format!("{what}: took {got}, not {want}"));
                            }
                        }
                        other => wrong.push(format!("{what}: {other:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF8811`: past an end face square to the edge and narrower than the blend, the blend runs
/// out there beside a corner of three unlike ones set back at the edge's far end, on one long edge
/// or on both, of one size or of two, whichever is picked first: each long edge takes `60 A(0)` as
/// it does with nothing past `x = -60`.
#[test]
fn leaves_at_a_square_step_run_out_beside_a_distant_setback_in_either_order() {
    let (step, plain) = (
        tab(&[[0.0, 0.0], [0.0, 3.0], [10.0, 3.0]]),
        tab(&[[0.0, 0.0]]),
    );
    let (r, c) = (Ask::Round, |d| Ask::Chamfer(d, d));
    let mut wrong = Vec::new();
    for sizes in [[r(4.0), r(3.0), r(2.0)], [c(4.0), c(3.0), c(2.0)]] {
        // the second long edge's, a chamfer beside chamfers and a round beside rounds
        let like = |d: f64| match sizes[0] {
            Ask::Round(_) => r(d),
            Ask::Chamfer(..) => c(d),
        };
        for other in [None, Some(like(4.0)), Some(like(2.0)), Some(like(5.0))] {
            for back in [false, true] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{sizes:?}, {other:?}, back {back}, {proofs:?}");
                    let took = |b: &Brep| {
                        let mut asks = front_corner(b, sizes, false);
                        if let Some(o) = other {
                            let mut second = front_corner(b, [o; 3], true);
                            asks.push(second.remove(3));
                        }
                        if back {
                            asks.reverse();
                        }
                        within(proofs, true, |cx| {
                            blend_with(b, &asks, &BlendOptions::default(), cx)
                        })
                        .map(|o| vol(b) - vol(&o.done.body))
                    };
                    let (a, b) = (took(&step), took(&plain));
                    match (a, b) {
                        (Ok(a), Ok(b)) if (a - b).abs() < 1e-7 => {}
                        (a, b) => wrong.push(format!("{what}: {a:?}, not {b:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A vertex in space.
fn point(at: Point3) -> Brep {
    let mut d = Draft::new();
    let v = d.add_vertex(VertexRecord::new(at)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// A straight wire of 0.5 along x.
fn wire(at: Point3) -> Brep {
    let mut d = Draft::new();
    let ends = [0.0, 0.5].map(|x| d.add_vertex(VertexRecord::new(at + Vec3::X * x)).unwrap());
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::new(at, Vec3::X).unwrap()),
        interval: Extent1d::new(0.0, 0.5).unwrap(),
    };
    let e = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// One face of a cube of 0.5, alone.
fn sheet(at: Point3) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(at.x + x, at.y + y);
    let c = [p(0.0, 0.0), p(0.5, 0.0), p(0.5, 0.5), p(0.0, 0.5)];
    let sides = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(at.z), mm(at.z + 0.5));
    let cube = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let gone: Vec<FaceId> = cube.body.faces().skip(1).map(scx_brep::Face::id).collect();
    cube.body.without_faces(&gone, &doc).unwrap()
}

/// Where the faces with no solid, the wires and the lone vertices of `b` are, by their boxes' corners.
fn in_space(b: &Brep) -> [Vec<[Point3; 2]>; 3] {
    let at = |b: scx_num::extent3d::Extent3d| [b.min(), b.max()];
    let sheets = b
        .faces()
        .filter(|f| {
            !FaceSide::BOTH
                .iter()
                .any(|&s| f.shell(s).region().is_solid())
        })
        .map(|f| at(f.bounding_box().unwrap()));
    let wires = b.shells().flat_map(scx_brep::Shell::wires);
    let points = b.shells().flat_map(scx_brep::Shell::lone_vertices);
    [
        sheets.collect(),
        wires.map(|e| at(e.bounding_box().unwrap())).collect(),
        points.map(|v| [v.point(); 2]).collect(),
    ]
}

/// Row `PF8811`: a sheet, a wire or a lone vertex in the body stays where it was, or the blend is
/// refused by name: beside a solid that is set aside (a solid's part of a body has none of them) and
/// in the fill itself, beside the bevel. Clear of the fill, with no solid to set aside, the blend is
/// the part's alone.
#[test]
fn what_is_in_space_with_no_solid_stays_or_the_blend_is_refused() {
    let part = tab(TAB);
    let cube = |z: f64| with_block(&part, [-62.5, -9.6, z], [-62.0, -9.1, z + 0.5]);
    let (far, beside) = (
        Point3::new(100.0, 100.0, 100.0),
        Point3::new(-62.5, -9.6, 0.2),
    );
    let mut wrong = Vec::new();
    for (kind, thing) in [(0, sheet as fn(Point3) -> Brep), (1, wire), (2, point)] {
        for (name, solids, at, stays) in [
            ("alone, far", part.clone(), far, true),
            ("alone, in the fill", part.clone(), beside, false),
            ("cube low", cube(0.2), far, false),
            ("cube high", cube(5.0), far, false),
        ] {
            let doc = Document::default();
            let body = scx_brep::compound(&[&solids, &thing(at)], &doc).unwrap().0;
            let was = in_space(&body);
            assert_eq!(was[kind].len(), 1, "{was:?}");
            for size in [Ask::Round(4.0), Ask::Chamfer(4.0, 4.0)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("kind {kind}, {name}, {size:?}, {proofs:?}");
                    match cornered(&body, size, proofs) {
                        Ok(made) => {
                            let alone = cornered(&solids, size, proofs).unwrap().done.body;
                            let (out, now) = (&made.done.body, in_space(&made.done.body));
                            let off = vol(out) - vol(&alone);
                            if !stays || now != was || off.abs() > 1e-7 {
                                wrong
                                    .push(format!("{what}: built, {off} more, {was:?} to {now:?}"));
                            }
                        }
                        Err(InsertError::Unrolled {
                            why: RollWhy::NarrowEnd { .. },
                            ..
                        }) if !stays => {}
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// `body`'s long bottom edges at `ys` blended with `ask`, under `proofs`.
fn trimmed(body: &Brep, ys: &[f64], ask: Ask, proofs: Proofs) -> Result<Blended, InsertError> {
    let asked = along(body, ys, ask);
    within(proofs, true, |cx| {
        blend_with(body, &[asked], &BlendOptions::default(), cx)
    })
}

fn in_the_way(e: &InsertError) -> bool {
    matches!(e, InsertError::InTheWay { .. })
}

/// The sizes `PF9243`'s rows are blended at: up to the bevel's 3 across, and past it.
const SIZES: [Ask; 7] = [
    Ask::Round(2.5),
    Ask::Round(4.0),
    Ask::Round(5.018),
    Ask::Round(6.0),
    Ask::Chamfer(2.5, 2.5),
    Ask::Chamfer(4.0, 4.0),
    Ask::Chamfer(6.0, 6.0),
];

/// Row `PF9243`: the long edges alone, which the crease trim cuts, past a bevel with a separate
/// cube beside it: in the blend's section there (`z = 0.2`), or above it. The tab loses what it
/// loses with nothing there, and the cube stays, each face told as itself; so on planes, on nets,
/// and with a second cube beside the first.
#[test]
fn the_long_edges_blend_alone_leaves_a_loose_solid_beside_the_bevel() {
    let lo = |z: f64| [-62.5, -9.6, z];
    let hi = |z: f64| [-62.0, -9.1, z + 0.5];
    let cube = |z: f64| with_block(&tab(TAB), lo(z), hi(z));
    let two = with_block(&cube(0.2), [-61.8, -9.6, 0.2], [-61.3, -9.1, 0.7]);
    let mut wrong = Vec::new();
    for (name, body, cubes) in [
        ("low", cube(0.2), 1),
        ("high", cube(5.0), 1),
        ("two", two, 2),
    ] {
        for (form, body) in [
            ("planes", body.clone()),
            ("nets", nurbs_twin(&body, &[]).unwrap().body),
        ] {
            let loose: Vec<FaceId> = body
                .faces()
                .filter(|f| {
                    let b = f.bounding_box().unwrap();
                    let d = b.max() - b.min();
                    d.x < 0.6 && d.y < 0.6 && d.z < 0.6
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(loose.len(), 6 * cubes);
            for ys in [ONE, BOTH] {
                for ask in SIZES {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let what = format!("{name}, {form}, {ys:?}, {ask:?}, {proofs:?}");
                        let made = match trimmed(&body, ys, ask, proofs) {
                            Ok(made) => made,
                            Err(e) => {
                                wrong.push(format!("{what}: {e}"));
                                continue;
                            }
                        };
                        let out = &made.done.body;
                        let want = takes_beside(&TAB[..2], ask) * ys.len() as f64;
                        let got = vol(&body) - vol(out);
                        if (got - want).abs() > 1e-7 {
                            wrong.push(format!("{what}: took {got}, not {want}"));
                        }
                        // a net kept as a face is written as the plane it is: its box to a rounding
                        let stays = |f: &FaceId| {
                            let now = made.done.changes.faces.kept(*f);
                            let at = |b: &Brep, f| b.face(f).and_then(scx_brep::Face::bounding_box);
                            let [g] = *now.as_slice() else {
                                return false;
                            };
                            let (Some(a), Some(b)) = (at(&body, *f), at(out, g)) else {
                                return false;
                            };
                            a.min().distance(b.min()) < 1e-7 && a.max().distance(b.max()) < 1e-7
                        };
                        if !loose.iter().all(stays) {
                            wrong
                                .push(format!("{what}: a cube's faces are not told as themselves"));
                        }
                        let full =
                            within(proofs, true, |cx| scx_check::check(out, cx, Scope::Full));
                        let full = full.unwrap();
                        if !full.list.is_empty() {
                            wrong.push(format!("{what}: {full:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9243`: an arm of the tab itself off the bevel. In the section of the blend that runs on
/// there it is refused by name; above that, or flush on the side the section runs along, the tab
/// is blended as without it. solidcore cuts the arm (`bug:arm-past-a-bevel-blended-away`).
#[test]
fn an_arm_in_the_long_edges_blend_past_the_bevel_is_refused_by_name() {
    let arms: &[(&str, bool, &[Block])] = &[
        ("in it", true, &[[[-62.0, -9.6, 0.5], [-61.5, -6.0, 1.0]]]),
        (
            "above it",
            false,
            &[[[-62.0, -9.6, 7.0], [-61.5, -6.0, 8.0]]],
        ),
        (
            "flush",
            false,
            &[
                [[-65.0, -12.0, 1.0], [-64.0, 0.0, 3.0]],
                [[-65.0, -12.0, 1.0], [-61.0, -10.0, 3.0]],
            ],
        ),
    ];
    let part = tab(TAB);
    let mut wrong = Vec::new();
    for &(arm, stands, blocks) in arms {
        let body = blocks
            .iter()
            .fold(part.clone(), |b, [lo, hi]| with_block(&b, *lo, *hi));
        for (form, body) in [
            ("planes", body.clone()),
            ("nets", nurbs_twin(&body, &[]).unwrap().body),
        ] {
            for ys in [ONE, BOTH] {
                for ask in SIZES {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let what = format!("{arm}, {form}, {ys:?}, {ask:?}, {proofs:?}");
                        let want = takes_beside(&TAB[..2], ask) * ys.len() as f64;
                        // no wider than the bevel, the blend ends on it, short of the arm
                        let stands =
                            stands && !matches!(ask, Ask::Round(d) | Ask::Chamfer(d, _) if d < 3.0);
                        match trimmed(&body, ys, ask, proofs) {
                            Err(e) if stands && in_the_way(&e) => {}
                            Ok(made) if !stands => {
                                let got = vol(&body) - vol(&made.done.body);
                                if (got - want).abs() > 1e-7 {
                                    wrong.push(format!("{what}: took {got}, not {want}"));
                                }
                            }
                            Ok(made) => {
                                let got = vol(&body) - vol(&made.done.body);
                                wrong.push(format!("{what}: built, took {got}, alone {want}"));
                            }
                            Err(e) => wrong.push(format!("{what}: {e}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9243` (t2's review 1301J): the same arm in the section, with a groove of radius 0.35
/// along y through the bevel, far above the blend: inside the bevel's face, or across its top edge,
/// whose outline then has an arc. The arm is refused whatever bounds the bevel elsewhere, and
/// without it the tab loses what it loses with no groove.
#[test]
fn an_arm_past_a_bevel_with_a_curved_edge_is_refused_by_name() {
    let mut wrong = Vec::new();
    for h in [19.0, 20.0, 20.2] {
        let at = Frame::new(Point3::new(-61.8, -13.0, h), Vec3::Y, Vec3::X).unwrap();
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let bar = scx_make::cylinder(&at, mm(0.35), mm(10.0), &mut plain.cx(&doc)).unwrap();
        let cut = BooleanOp::Subtract;
        let grooved = boolean(&tab(TAB), &bar.body, cut, &mut plain.cx(&doc)).unwrap();
        let grooved = grooved.body;
        let armed = with_block(&grooved, [-62.0, -9.6, 0.5], [-61.5, -6.0, 1.0]);
        for (stands, body) in [(false, grooved), (true, armed)] {
            for (form, body) in [
                ("planes", body.clone()),
                ("nets", nurbs_twin(&body, &[]).unwrap().body),
            ] {
                for ask in [
                    Ask::Round(4.0),
                    Ask::Round(6.0),
                    Ask::Chamfer(4.0, 4.0),
                    Ask::Chamfer(6.0, 6.0),
                ] {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let what = format!("{h}, arm {stands}, {form}, {ask:?}, {proofs:?}");
                        let want = takes_beside(&TAB[..2], ask);
                        match trimmed(&body, ONE, ask, proofs) {
                            Err(e) if stands && in_the_way(&e) => {}
                            Ok(made) => {
                                let got = vol(&body) - vol(&made.done.body);
                                if stands || (got - want).abs() > 1e-7 {
                                    wrong.push(format!("{what}: took {got}, alone {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{what}: {e}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9243`: a sheet, a wire or a lone vertex in the body with the long edge blended alone:
/// it stays where it was, or, with a solid in the blend's section past the bevel to set aside, or a
/// sheet standing there itself, the blend is refused by name. A vertex there bounds nothing and stays.
#[test]
fn what_is_loose_in_space_stays_beside_the_long_edges_blend_or_it_is_refused() {
    let part = tab(TAB);
    let cube = with_block(&part, [-62.5, -9.6, 0.2], [-62.0, -9.1, 0.7]);
    let far = Point3::new(100.0, 100.0, 100.0);
    let beside = |z: f64| Point3::new(-62.5, -9.6, z);
    let mut wrong = Vec::new();
    for (kind, thing) in [(0, sheet as fn(Point3) -> Brep), (1, wire), (2, point)] {
        for (name, solids, at, stays) in [
            ("alone, far", &part, far, true),
            ("alone, above the section", &part, beside(7.0), true),
            ("alone, in the section", &part, beside(0.2), kind == 2),
            ("a cube in the section", &cube, far, false),
        ] {
            let doc = Document::default();
            let body = scx_brep::compound(&[solids, &thing(at)], &doc).unwrap().0;
            let was = in_space(&body);
            assert_eq!(was[kind].len(), 1, "{was:?}");
            for ask in [Ask::Round(4.0), Ask::Chamfer(4.0, 4.0)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("kind {kind}, {name}, {ask:?}, {proofs:?}");
                    match trimmed(&body, ONE, ask, proofs) {
                        Ok(made) => {
                            let now = in_space(&made.done.body);
                            let off = vol(&body) - vol(&made.done.body);
                            let off = off - takes_beside(&TAB[..2], ask);
                            if !stays || now != was || off.abs() > 1e-7 {
                                wrong
                                    .push(format!("{what}: built, {off} more, {was:?} to {now:?}"));
                            }
                        }
                        Err(e) if !stays && in_the_way(&e) => {}
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The tab standing free in the hollow of a case, with a lone vertex in that hollow: beside the bevel
/// where the blend's tool takes the space, or far from it, the vertex stays, told as the one it was.
#[test]
fn a_lone_vertex_in_a_hollow_stays_beside_the_long_edges_blend() {
    let part = tab(TAB);
    let doc = Document::default();
    let block = |lo: [f64; 3], hi: [f64; 3]| {
        let empty = Draft::new().finish(&doc).unwrap().0;
        with_block(&empty, lo, hi)
    };
    let outer = block([-100.0, -40.0, -30.0], [30.0, 40.0, 50.0]);
    let inner = block([-90.0, -30.0, -20.0], [20.0, 30.0, 40.0]);
    let doing = |a: &Brep, b: &Brep, op| {
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let shell = doing(&outer, &inner, BooleanOp::Subtract);
    let whole = doing(&shell, &part, BooleanOp::Union);
    let hollow = whole
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside())
        .unwrap()
        .id();
    let mut wrong = Vec::new();
    for at in [Point3::new(-62.5, -9.6, 0.2), Point3::new(0.0, 0.0, 35.0)] {
        let mut d = whole.edit();
        let v = d.add_vertex(VertexRecord::new(at)).unwrap();
        let mut s = ShellRecord::new(hollow);
        s.lone_vertices.push(v);
        d.add_shell(s).unwrap();
        let body = d.finish(&doc).unwrap().0;
        for ask in [Ask::Round(4.0), Ask::Chamfer(4.0, 4.0)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{at:?}, {ask:?}, {proofs:?}");
                let made = match trimmed(&body, ONE, ask, proofs) {
                    Ok(made) => made,
                    Err(e) => {
                        wrong.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                let out = &made.done.body;
                let off = vol(&body) - vol(out) - takes_beside(&TAB[..2], ask);
                let now: Vec<_> = out
                    .shells()
                    .filter(|s| !s.region().is_solid() && !s.region().is_outside())
                    .flat_map(scx_brep::Shell::lone_vertices)
                    .map(|v| (v.id(), v.point()))
                    .collect();
                let told = |id| {
                    let mut c = made.done.changes.vertices.created.iter();
                    let was = scx_brep::Origin::Vertex(v);
                    id == v || c.any(|(new, from)| *new == id && from.contains(was))
                };
                if off.abs() > 1e-7 || now.len() != 1 || now[0].1 != at || !told(now[0].0) {
                    wrong.push(format!("{what}: {off} more, {now:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
