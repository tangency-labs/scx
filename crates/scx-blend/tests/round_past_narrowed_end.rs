// Written for solidcorex. Apache-2.0.
//! Rounds along a bar whose end is narrowed by a slanted wall on each side.
//!
//! The bar is x in [-46, 0], z in [0, 18], of half width 11 from x = -40 to 0. From x = -40
//! to -44 each side slants in at 45 degrees to the half width 7, kept to the end x = -46. The
//! bottom edges y = 11 and y = -11, from x = -40 to 0, are rounded. Each edge ends where its
//! side wall meets the slanted wall. Up to r = 4 the round ends on that wall. A wider one stops
//! square at the wall's foot, x = -44, and the narrow end keeps its corners whole (row `PF8133`,
//! `narrow_end_round.rs`), whether its walls are flat or curved (row `PF8446`). The rail on the
//! bottom, |y| = 11 - r, would meet the slanted wall's plane, |y| = 51 + x, at x = -40 - r:
//! inside the bottom up to r = 6, and past the bar's end x = -46 from there on.
//!
//! Where the narrow end's own bottom edges are chamfered or rounded first, no corner is left there
//! to keep. That blend ends on the slanted wall's plane, and so does the round, on its other side: the
//! two cuts share no volume. The same body with every face a net and every edge a NURBS curve gives the
//! same (row `PF8606`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The bar's length, half width and height, the x where each slant starts and ends, and the
/// narrow end's half width.
const LENGTH: f64 = 46.0;
const HALF: f64 = 11.0;
const HEIGHT: f64 = 18.0;
const SLANT_FROM: f64 = -40.0;
const SLANT_TO: f64 = -44.0;
const NARROW: f64 = 7.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| {
        let full = scx_check::check(b, cx, Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{full:?}");
        full.class
    })
}

fn vertex_at(b: &Brep, at: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(at) < 1e-8)
        .map(scx_brep::Vertex::id)
        .unwrap()
}

/// The bar.
fn bar() -> Brep {
    let outline = [
        [-LENGTH, -NARROW],
        [SLANT_TO, -NARROW],
        [SLANT_FROM, -HALF],
        [0.0, -HALF],
        [0.0, HALF],
        [SLANT_FROM, HALF],
        [SLANT_TO, NARROW],
        [-LENGTH, NARROW],
    ];
    let corners: Vec<Point3> = [0.0, HEIGHT]
        .iter()
        .flat_map(|z| outline.map(|[x, y]: [f64; 2]| Point3::new(x, y, *z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = (0..8)
        .map(|i| vec![i, (i + 1) % 8, (i + 1) % 8 + 8, i + 8])
        .collect();
    rings.push((0..8).rev().collect());
    rings.push((8..16).collect());
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The bar's volume: its outline's area, the 46 x 22 box less the two corners the narrowing
/// takes, times its height.
fn bar_volume() -> f64 {
    let cut = HALF - NARROW;
    let corner = 0.5 * cut * cut + cut * (SLANT_TO + LENGTH);
    (LENGTH * 2.0 * HALF - 2.0 * corner) * HEIGHT
}

/// The bar with the narrow end's walls on arcs instead, `rise` out from the flat ones midway.
fn curved_bar(rise: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = 0.5 * (SLANT_TO + LENGTH);
    let (mid, r) = (SLANT_TO - c, (c * c + rise * rise) / (2.0 * rise.abs()));
    let turn = if rise > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let center = NARROW + rise - r * rise.signum();
    let wall = |s: f64| {
        let (from, to) = (p(mid + s * c, s * NARROW), p(mid - s * c, s * NARROW));
        Segment::arc(p(mid, s * center), from, to, turn)
    };
    // against the clock from the wide end
    let segs = vec![
        Segment::line(p(0.0, -HALF), p(0.0, HALF)),
        Segment::line(p(0.0, HALF), p(SLANT_FROM, HALF)),
        Segment::line(p(SLANT_FROM, HALF), p(SLANT_TO, NARROW)),
        wall(1.0),
        Segment::line(p(-LENGTH, NARROW), p(-LENGTH, -NARROW)),
        wall(-1.0),
        Segment::line(p(SLANT_TO, -NARROW), p(SLANT_FROM, -HALF)),
        Segment::line(p(SLANT_FROM, -HALF), p(0.0, -HALF)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(HEIGHT)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The two bottom edges of the wide part.
fn bottom_edges(body: &Brep) -> Vec<EdgeId> {
    bottom_edges_between(body, HALF, [SLANT_FROM, 0.0])
}

/// The two bottom edges at `|y| = half` between the two `x`.
fn bottom_edges_between(body: &Brep, half: f64, xs: [f64; 2]) -> Vec<EdgeId> {
    [-half, half]
        .iter()
        .map(|y| {
            let ends = xs.map(|x| vertex_at(body, Point3::new(x, *y, 0.0)));
            body.edges()
                .find(|e| ends.iter().all(|v| e.ends().contains(v)))
                .unwrap()
                .id()
        })
        .collect()
}

/// Simpson's rule for `f` over `[from, to]`.
fn simpson(from: f64, to: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (to - from) / f64::from(n);
    let weight = |i: i32| match i {
        i if i == 0 || i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(from + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// The area a round of radius `r` takes off one side's section within `|y| <= w`: at the
/// angle `a` from the bottom's contact, y = 11 - r + r sin a and the cut is r - r cos a high.
fn taken(r: f64, w: f64) -> f64 {
    let top = ((w - HALF + r) / r).clamp(0.0, 1.0);
    simpson(0.0, asin(top), &|a| r * (1.0 - cos(a)) * r * cos(a))
}

/// What both rounds of radius `r` take, each ended by its slanted wall's plane: the whole
/// section along the edge, and past it the section within `|y| <= 51 + x` down to `x = to`.
fn taken_to_the_slants(r: f64, to: f64) -> f64 {
    let along = -SLANT_FROM * taken(r, HALF);
    let past = simpson(to, SLANT_FROM, &|x| taken(r, HALF + x - SLANT_FROM));
    2.0 * (along + past)
}

/// Rounds both bottom edges of `body` by `r` and holds what they take to `want`, and the result
/// to a sound solid.
fn holds(body: &Brep, r: f64, want: f64) {
    holds_on(body, &bottom_edges(body), r, want);
}

/// [`holds`], of the bottom edges `edges` alone.
fn holds_on(body: &Brep, edges: &[EdgeId], r: f64, want: f64) {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .copied()
        .map(|e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let got = with_cx(|cx| blend(body, &asks, cx))
        .unwrap_or_else(|err| panic!("r {r}: {err:?}"))
        .done
        .body;
    assert_eq!(class(&got), Class::Solid, "r {r}");
    let took = vol(body) - vol(&got);
    assert!((took - want).abs() < 1e-6, "r {r}: took {took}, not {want}");
}

/// The rail ending on the slanted wall's edge (3), on its line inside the bottom (5), on the
/// bar's end or past it (6 to 7.5), and past the wall's far corner at the edge's end (8.5).
#[test]
fn a_round_past_a_narrowed_end_stops_at_the_slant_s_foot() {
    let body = bar();
    assert!((vol(&body) - bar_volume()).abs() < 1e-6);
    for r in [3.0, 5.0, 6.0, 6.5, 7.5, 8.5] {
        holds(&body, r, taken_to_the_slants(r, SLANT_TO));
    }
}

/// A narrow end whose walls bulge out or in from the slants' feet keeps its corners as a flat one.
#[test]
fn a_round_stops_at_the_foot_before_a_curved_narrow_wall() {
    for rise in [0.2, -0.2] {
        let body = curved_bar(rise);
        for r in [5.0, 6.0, 7.5] {
            holds(&body, r, taken_to_the_slants(r, SLANT_TO));
        }
    }
}

/// The narrow end's bottom edges chamfered 1 first: the rounds end on the slants' planes.
#[test]
fn a_round_beside_a_chamfered_narrow_end_ends_on_the_slant_s_plane() {
    let bar = bar();
    let ask = BlendAsk {
        edges: bottom_edges_between(&bar, NARROW, [-LENGTH, SLANT_TO]),
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let body = with_cx(|cx| blend(&bar, &[ask], cx)).unwrap().done.body;
    for r in [5.0, 5.5, 6.0, 6.5, 7.5, 8.5] {
        holds(&body, r, taken_to_the_slants(r, -LENGTH));
    }
}

/// The narrow end's bottom edges rounded 1 first, tangent to the bottom: as beside a chamfer, and
/// one long edge at a time takes the same as its mirror image.
#[test]
fn a_round_beside_a_rounded_narrow_end_ends_on_the_slant_s_plane_on_either_side() {
    let bar = bar();
    let ask = BlendAsk {
        edges: bottom_edges_between(&bar, NARROW, [-LENGTH, SLANT_TO]),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend(&bar, &[ask], cx)).unwrap().done.body;
    for r in [5.5, 6.0, 7.5] {
        let want = 0.5 * taken_to_the_slants(r, -LENGTH);
        for e in bottom_edges(&body) {
            holds_on(&body, &[e], r, want);
        }
    }
}

/// The chamfered and the rounded narrow end with every surface a net and every edge a NURBS curve,
/// under a round and under a chamfer of the long edges: what the stored planes give.
#[test]
fn a_blend_beside_a_blended_narrow_end_of_nets_ends_on_the_slant_s_plane() {
    let bar = bar();
    for (size, section) in [
        (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord),
        (Size::Radius(mm(1.0)), Section::Circle),
    ] {
        let ask = BlendAsk {
            edges: bottom_edges_between(&bar, NARROW, [-LENGTH, SLANT_TO]),
            size,
            section,
        };
        let body = with_cx(|cx| blend(&bar, &[ask], cx)).unwrap().done.body;
        let nets = nurbs_twin(&body, &[]).unwrap().body;
        for r in [5.5, 6.0, 8.5] {
            holds(&nets, r, taken_to_the_slants(r, -LENGTH));
            chamfer_holds(&nets, r);
        }
    }
}

/// Chamfers both bottom edges of `body` by `d` and holds what they take to the closed form, each
/// ended by its slanted wall's plane: past the edge's end `t` in from the side, at `x = -40 - t`, the
/// section `(d - t)^2 / 2`, down to the bar's end.
fn chamfer_holds(body: &Brep, d: f64) {
    let past = (d - (LENGTH + SLANT_FROM)).max(0.0);
    let want = 2.0 * (-SLANT_FROM * d * d / 2.0 + (d * d * d - past * past * past) / 6.0);
    let ask = BlendAsk {
        edges: bottom_edges(body),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let got = with_cx(|cx| blend(body, &[ask], cx))
        .unwrap_or_else(|err| panic!("chamfer {d}: {err:?}"))
        .done
        .body;
    assert_eq!(class(&got), Class::Solid, "chamfer {d}");
    let took = vol(body) - vol(&got);
    assert!(
        (took - want).abs() < 1e-6,
        "chamfer {d}: took {took}, not {want}"
    );
}
