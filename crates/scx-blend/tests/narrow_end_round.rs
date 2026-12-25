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

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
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
                (p.y - y).abs() < 1e-9 && p.z.abs() < 1e-9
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

/// `body` blended along its long bottom edges at `ys`, clean under a full check, takes `want`
/// along each.
fn takes(body: &Brep, ys: &[f64], ask: Ask, want: f64, proofs: Proofs) -> Brep {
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
    let asked = BlendAsk {
        edges,
        size,
        section,
    };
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
