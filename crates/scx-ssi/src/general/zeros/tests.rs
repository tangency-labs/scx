// Written for solidcorex. Apache-2.0.
//! The column evaluations a vertex's bound relies on (research 74 §53c) give the same bits
//! as one de Casteljau evaluation per column, written out plainly here (research 74 §53e);
//! an arc's own bend bounds its sampled second derivative (research 87 "`QK3a` as built").

use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::Net;

use super::*;

/// De Casteljau as written before §53e: a fresh copy, levels in turn, `(1 - t) a + t b`.
fn plain(c: &[f64], t: f64) -> f64 {
    let mut w = c.to_vec();
    let n = w.len();
    for level in 1..n {
        for k in 0..n - level {
            if let (Some(&a), Some(&b)) = (w.get(k), w.get(k + 1))
                && let Some(x) = w.get_mut(k)
            {
                *x = (1.0 - t) * a + t * b;
            }
        }
    }
    w.first().copied().unwrap_or(0.0)
}

/// The cell of an arc no chord is joined to: [`link`] does not read it.
fn nowhere() -> Extent2d {
    let Some(e) = Extent2d::from_bounds(0.0, 0.0, 0.0, 0.0) else {
        panic!("a point's box");
    };
    e
}

const SCALES: [f64; 7] = [1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3];

/// Coefficients of mixed signs and magnitudes, the same on every run.
fn coefficients(n: usize, seed: u64) -> Vec<f64> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let m = ((x >> 11) as f64 / (1_u64 << 53) as f64) - 0.5;
            m * SCALES.get(((x >> 3) % 7) as usize).copied().unwrap_or(1.0)
        })
        .collect()
}

const PLACES: [f64; 7] = [0.0, 1.0, 0.5, 0.1, 0.37, 0.999_999_9, 1e-9];

/// The part of an edge asked past its ends is held to them, and a NaN is not taken for an end.
#[test]
fn a_part_of_an_edge_is_held_to_it() {
    let c = [0.0, 0.0, 1.0];
    assert_eq!(restrict1(&c, 0.5, 0.75), [0.25, 0.375, 0.5625]);
    assert_eq!(restrict1(&c, -1.0, 2.0), c);
    assert_eq!(restrict1(&c, -1.0, 0.5), [0.0, 0.0, 0.25]);
    assert_eq!(restrict1(&c, 1.0, 1.0), [1.0; 3]);
    for (a, b) in [(f64::NAN, 1.0), (0.0, f64::NAN)] {
        assert!(restrict1(&c, a, b).iter().any(|x| x.is_nan()), "{a} {b}");
    }
}

#[test]
fn columns_are_one_casteljau_each() {
    let mut out = Vec::new();
    let mut w = Vec::new();
    for du in 0..7 {
        for dv in 0..7 {
            let c = coefficients((du + 1) * (dv + 1), (du * 7 + dv) as u64);
            let b = Bernstein2::new(du, dv, c);
            assert!(b.is_ok(), "degrees {du}, {dv}");
            let Ok(b) = b else { continue };
            for s in PLACES {
                at_first_in(&b, s, &mut out, &mut w);
                let want: Vec<u64> = (0..=dv)
                    .map(|j| plain(&column(&b, j), s).to_bits())
                    .collect();
                let got: Vec<u64> = out.iter().map(|x| x.to_bits()).collect();
                assert_eq!(got, want, "degrees {du}, {dv} at {s}");
            }
        }
    }
}

#[test]
fn a_pair_is_two_casteljaus() {
    let (mut w, mut wd) = (Vec::new(), Vec::new());
    for n in 1..9 {
        let c = coefficients(n, n as u64);
        let d = coefficients(n.saturating_sub(1).max(1), 100 + n as u64);
        for t in PLACES {
            let (f, g) = eval1_pair(&c, &d, t, &mut w, &mut wd);
            assert_eq!(f.to_bits(), plain(&c, t).to_bits(), "{n} at {t}");
            assert_eq!(g.to_bits(), plain(&d, t).to_bits(), "{n} at {t}");
            assert_eq!(eval1(&c, t).to_bits(), plain(&c, t).to_bits(), "{n} at {t}");
        }
    }
}

/// The same buffers serve successive columns of different degrees. Cross
/// the boundary of the last three levels in both directions, including zeros
/// of both signs. The two rows need not reach those levels together.
#[test]
fn the_last_levels_read_only_the_live_coefficients() {
    let (mut w, mut wd) = (Vec::new(), Vec::new());
    for (n, m) in [(17, 16), (4, 3), (5, 4), (2, 1), (6, 5), (1, 0), (3, 5)] {
        let c = coefficients(n, 113);
        let mut d = coefficients(m, 89);
        if let Some(first) = d.first_mut() {
            *first = -0.0;
        }
        if let Some(second) = d.get_mut(1) {
            *second = 0.0;
        }
        for t in PLACES {
            let (f, g) = eval1_pair(&c, &d, t, &mut w, &mut wd);
            assert_eq!(f.to_bits(), plain(&c, t).to_bits());
            assert_eq!(g.to_bits(), plain(&d, t).to_bits());
        }
    }
}

/// A rational biquadratic sheet over `[0, 1]^2`: arched, twisted and unevenly weighted.
fn sheet() -> NurbsSurface<3> {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for i in 0..3_u32 {
        for j in 0..3_u32 {
            let (x, y) = (f64::from(i) - 1.0, f64::from(j) - 1.0);
            let z = if i == 1 { -0.6 } else { 0.3 * x * y };
            pts.push([x, y + 0.2 * x * x, z]);
            w.push(if i == 1 && j == 1 {
                2.0
            } else {
                1.0 + 0.1 * f64::from(i + j)
            });
        }
    }
    NurbsSurface::new(
        kv(),
        kv(),
        Net::new(3, 3, pts).unwrap(),
        Some(Net::new(3, 3, w).unwrap()),
    )
    .unwrap()
}

/// The bend of a path `uv(t) = c + d t + e t^2 / 2` over `t` in `[0, 1]`, bounded from the
/// partials over its box, holds for the path's second derivative in space sampled by central
/// differences (the truth), and is no looser than the whole sheet's partials bound it.
#[test]
fn an_arcs_own_bend_holds_for_its_sampled_second_derivative() {
    let s = sheet();
    let paths: [([f64; 2], [f64; 2], [f64; 2]); 4] = [
        ([0.2, 0.3], [0.3, 0.1], [0.0, 0.2]),
        ([0.6, 0.1], [-0.2, 0.4], [0.1, -0.3]),
        ([0.05, 0.9], [0.5, -0.05], [0.0, 0.0]),
        ([0.4, 0.4], [0.01, 0.02], [0.0, 0.05]),
    ];
    let at = |uv: [f64; 2]| s.point(uv, [Approach::Above; 2]).unwrap();
    for (c, d, e) in paths {
        let path = |t: f64| [0, 1].map(|i| c[i] + d[i] * t + 0.5 * e[i] * t * t);
        let ends = [path(0.0), path(1.0), path(0.5)];
        let lo = |i: usize| ends.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let hi = |i: usize| ends.iter().map(|p| p[i]).fold(f64::NEG_INFINITY, f64::max);
        let uv = [0, 1].map(|i| Ivl::new(lo(i), hi(i)));
        let vel = [0, 1].map(|i| Ivl::new(d[i].min(d[i] + e[i]), d[i].max(d[i] + e[i])));
        let acc = [0, 1].map(|i| Ivl::from(e[i]));
        let bend = path_bend(&s, uv, vel, acc).unwrap();
        let h = 1e-3;
        let mut seen = 0.0_f64;
        for k in 0..=200_u32 {
            let t = h + (1.0 - 2.0 * h) * f64::from(k) / 200.0;
            let (a, b, c) = (at(path(t - h)), at(path(t)), at(path(t + h)));
            let dd = [0, 1, 2].map(|i| (a[i] - 2.0 * b[i] + c[i]) / (h * h));
            seen = seen.max(dd.iter().map(|x| x * x).sum::<f64>().sqrt());
        }
        assert!(
            seen <= bend * (1.0 + 1e-4) + 1e-6,
            "{c:?} {d:?} {e:?}: {seen} > {bend}"
        );
        let whole = path_bend(&s, [Ivl::new(0.0, 1.0); 2], vel, acc).unwrap();
        assert!(bend <= whole, "{c:?}: {bend} > {whole}");
    }
}

/// A curve across three pieces, the middle one narrower than the ports' slack, so that every
/// port between them is within the slack of three others: one chain, through the edges the
/// pieces share, whichever way the pieces are stacked (row `PF106`).
#[test]
fn a_curve_links_through_a_piece_narrower_than_its_slack() {
    let top = 1_u64 << MAX_LEVEL;
    let cuts = [0.0, 0.5, 0.500_02, 1.0];
    for horizontal in [true, false] {
        let place = |x: f64| {
            if horizontal {
                Point2::new(0.3, x)
            } else {
                Point2::new(x, 0.3)
            }
        };
        let mut ports = BTreeMap::new();
        let mut arcs = Vec::new();
        for (cell, ends) in cuts.windows(2).enumerate() {
            let [lo, hi] = [0, 1].map(|k| ends.get(k).copied().unwrap_or(0.0));
            let key = |line| PortKey {
                cell,
                horizontal,
                line,
                a: 0,
                b: top,
                index: 0,
            };
            ports.insert(key(0), (place(lo), 3e-5, [0.0, 1.0]));
            ports.insert(key(top), (place(hi), 3e-5, [0.0, 1.0]));
            arcs.push(ArcOut {
                verts: vec![(place(lo), 0.0), (place(hi), 0.0)],
                ports: [key(0), key(top)],
                sag: 0.0,
                net: 0.0,
                d2: 0.0,
                cell: nowhere(),
            });
        }
        let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
            panic!("no unit square");
        };
        let chains = link(&ne, &arcs, &ports, &[], false);
        assert!(chains.is_ok(), "refused, horizontal {horizontal}");
        for c in chains.iter().flatten() {
            assert_eq!(c.ends, Some([Open::Rim, Open::Rim]));
            let at: Vec<Point2> = c.verts.iter().map(|v| v.0).collect();
            assert_eq!(at, cuts.map(place));
        }
        assert_eq!(chains.map_or(0, |c| c.len()), 1);
    }
}

/// A curve that touches a knot line from below at a corner of four pieces (row `PF1131`: a
/// plane through a torus at its major radius, whose section meets the top circle, a knot
/// line, at a knot): each lower piece ends its arc at the corner on its top edge, and each
/// upper piece holds the touch as an arc of no length between its two edges there. Each
/// lower port is on the line of both upper pieces' bottom ports; the one across its edge is
/// the one whose segment shares a length of it, and the curve is one chain from rim to rim.
#[test]
fn a_curve_touching_a_knot_line_at_a_corner_links_across_the_edges() {
    let top = 1_u64 << MAX_LEVEL;
    let corner = Point2::new(0.5, 0.5);
    let (left, right) = (Point2::new(0.0, 0.2), Point2::new(1.0, 0.2));
    let key = |cell, horizontal, line| PortKey {
        cell,
        horizontal,
        line,
        a: 0,
        b: top,
        index: 0,
    };
    let (lo, hi) = ([0.0, 0.5], [0.5, 1.0]);
    // Cells: 0 lower left, 1 upper left, 2 lower right, 3 upper right.
    let arcs_of = [
        (
            (key(0, false, 0), left, lo),
            (key(0, true, top), corner, lo),
        ),
        (
            (key(1, true, 0), corner, lo),
            (key(1, false, top), corner, hi),
        ),
        (
            (key(2, true, top), corner, hi),
            (key(2, false, top), right, lo),
        ),
        (
            (key(3, false, 0), corner, hi),
            (key(3, true, 0), corner, hi),
        ),
    ];
    let mut ports = BTreeMap::new();
    let mut arcs = Vec::new();
    for ((ka, pa, sa), (kb, pb, sb)) in arcs_of {
        ports.insert(ka, (pa, 1e-9, sa));
        ports.insert(kb, (pb, 1e-9, sb));
        arcs.push(ArcOut {
            verts: vec![(pa, 0.0), (pb, 0.0)],
            ports: [ka, kb],
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
            cell: nowhere(),
        });
    }
    let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
        panic!("no unit square");
    };
    let chains = link(&ne, &arcs, &ports, &[], false);
    let Ok([c]) = chains.as_deref() else {
        panic!("not one chain: {:?}", chains.map(|c| c.len()));
    };
    assert_eq!(c.ends, Some([Open::Rim, Open::Rim]));
    let at: Vec<Point2> = c.verts.iter().map(|v| v.0).collect();
    let (first, last) = (at.first().copied(), at.last().copied());
    assert!(
        (first, last) == (Some(left), Some(right)) || (first, last) == (Some(right), Some(left)),
        "{at:?}"
    );
    assert!(at.iter().all(|p| p.y <= 0.5), "{at:?}");

    // Only one column survived the field's box screen. The other
    // end of its grazing arc is loose, never another bridge over
    // the same edge. Either column can be the one retained.
    for column in [0..2, 2..4] {
        let mut subset = BTreeMap::new();
        let pieces = arcs.get(column).unwrap();
        for arc in pieces {
            for key in arc.ports {
                subset.insert(key, *ports.get(&key).unwrap());
            }
        }
        let chains = link(&ne, pieces, &subset, &[], false).unwrap();
        let [only] = chains.as_slice() else {
            panic!("expected one chain")
        };
        assert!(matches!(
            only.ends,
            Some([Open::Rim, Open::Loose] | [Open::Loose, Open::Rim])
        ));
    }
}

/// Two cells left of the four, whichever of them is numbered first and whichever way its arc is
/// given: the grazed one's end on the edge with no neighbour is loose, and its other end is the
/// one linked, so the chain runs from the rim to the corner.
#[test]
fn a_grazed_cell_with_one_neighbour_links_the_same_in_any_order() {
    let top = 1_u64 << MAX_LEVEL;
    let corner = Point2::new(0.5, 0.5);
    let left = Point2::new(0.0, 0.2);
    let (lo, hi) = ([0.0, 0.5], [0.5, 1.0]);
    let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
        panic!("no unit square");
    };
    // Lower left, its arc from the rim to the corner; upper left, grazed at the corner.
    let below = [(false, 0, left, lo), (true, top, corner, lo)];
    let grazed = [(true, 0, corner, lo), (false, top, corner, hi)];
    for (number, turned) in [(0, false), (0, true), (1, false), (1, true)] {
        let mut ports = BTreeMap::new();
        let mut arcs = Vec::new();
        for (cell, mut ends) in [(number, below), (1 - number, grazed)] {
            if turned {
                ends.reverse();
            }
            let keys = ends.map(|(horizontal, line, at, span)| {
                let key = PortKey {
                    cell,
                    horizontal,
                    line,
                    a: 0,
                    b: top,
                    index: 0,
                };
                ports.insert(key, (at, 1e-9, span));
                key
            });
            arcs.push(ArcOut {
                verts: ends.iter().map(|e| (e.2, 0.0)).collect(),
                ports: keys,
                sag: 0.0,
                net: 0.0,
                d2: 0.0,
                cell: nowhere(),
            });
        }
        let chains = link(&ne, &arcs, &ports, &[], false);
        let Ok([c]) = chains.as_deref() else {
            panic!("{number} {turned}: {:?}", chains.map(|c| c.len()));
        };
        let (first, last) = (c.verts.first().map(|v| v.0), c.verts.last().map(|v| v.0));
        match c.ends {
            Some([Open::Rim, Open::Loose]) => {
                assert_eq!((first, last), (Some(left), Some(corner)));
            }
            Some([Open::Loose, Open::Rim]) => {
                assert_eq!((first, last), (Some(corner), Some(left)));
            }
            other => panic!("{number} {turned}: {other:?}"),
        }
    }
}

/// An arc's end: whether along `u`, on which line, its place, its slack and its segment.
type End = (bool, u64, Point2, f64, [f64; 2]);

/// Row PF11615: the curve of `a_curve_touching_a_knot_line_at_a_corner_links_across_the_edges`
/// where the upper left piece's arc round the corner has some length, less than its ends are
/// known to. It links the same, whatever the order of the cells. Without the right column its
/// end there is loose. With a second crossing on the segment it leaves by, nothing tells which
/// of the two is the one across: refused.
#[test]
fn an_arc_round_a_corner_shorter_than_its_ends_are_known_to_links_across_the_edges() {
    let top = 1_u64 << MAX_LEVEL;
    let corner = Point2::new(0.5, 0.5);
    let before = Point2::new(0.5 - 4e-8, 0.5);
    let (left, right) = (Point2::new(0.0, 0.2), Point2::new(1.0, 0.2));
    let (lo, hi) = ([0.0, 0.5], [0.5, 1.0]);
    let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
        panic!("no unit square");
    };
    // Each arc's piece (0 lower left, 1 upper left, 2 lower right, 3 upper right) and its ends:
    // along which edge, at which place, known to what, on which segment.
    let whole: [(usize, [End; 2]); 4] = [
        (
            0,
            [(false, 0, left, 1e-9, lo), (true, top, corner, 3e-8, lo)],
        ),
        (
            1,
            [(true, 0, before, 6e-8, lo), (false, top, corner, 3e-8, hi)],
        ),
        (
            2,
            [(true, top, corner, 3e-8, hi), (false, top, right, 1e-9, lo)],
        ),
        (
            3,
            [(false, 0, corner, 3e-8, hi), (true, 0, corner, 3e-8, hi)],
        ),
    ];
    let linked = |pieces: &[(usize, [End; 2])], order: [usize; 4]| {
        let (mut arcs, mut ports) = (Vec::new(), BTreeMap::new());
        for (index, &(piece, ends)) in pieces.iter().enumerate() {
            let keys = ends.map(|(horizontal, line, at, slack, span)| {
                let key = PortKey {
                    cell: order[piece],
                    horizontal,
                    line,
                    a: 0,
                    b: top,
                    index,
                };
                ports.insert(key, (at, slack, span));
                key
            });
            arcs.push(ArcOut {
                verts: ends.iter().map(|e| (e.2, 0.0)).collect(),
                ports: keys,
                sag: 0.0,
                net: 0.0,
                d2: 0.0,
                cell: nowhere(),
            });
        }
        link(&ne, &arcs, &ports, &[], false)
    };
    for order in [[0, 1, 2, 3], [3, 2, 1, 0], [1, 0, 3, 2], [2, 3, 0, 1]] {
        let chains = linked(&whole, order);
        let Ok([c]) = chains.as_deref() else {
            panic!("{order:?}: {:?}", chains.map(|c| c.len()));
        };
        assert_eq!(c.ends, Some([Open::Rim, Open::Rim]), "{order:?}");
        let ends = [c.verts.first(), c.verts.last()].map(|v| v.map(|v| v.0));
        assert!(
            ends == [Some(left), Some(right)] || ends == [Some(right), Some(left)],
            "{order:?}: {ends:?}"
        );

        let chains = linked(&whole[..2], order);
        let Ok([c]) = chains.as_deref() else {
            panic!("{order:?}: {:?}", chains.map(|c| c.len()));
        };
        assert!(
            matches!(
                c.ends,
                Some([Open::Rim, Open::Loose] | [Open::Loose, Open::Rim])
            ),
            "{order:?}: {:?}",
            c.ends
        );

        let mut two = whole.to_vec();
        let out = Point2::new(0.2, 1.0);
        two.push((1, [(true, 0, before, 6e-8, lo), (true, top, out, 1e-9, lo)]));
        assert!(linked(&two, order).is_err(), "{order:?}");
    }
}

/// The node at the middle of the unit square as a proof finds it, its four branches one a
/// quadrant.
struct Middle(Point2);

impl NodeProof for Middle {
    type Error = Infallible;

    fn node(&mut self, uvs: &[Point2]) -> Result<Option<ProvedNode>, Self::Error> {
        let uv = self.0;
        let far = uvs.iter().map(|p| (*p - uv).length()).fold(0.0, f64::max);
        Ok((far < 1e-6).then_some(ProvedNode { uv, far, id: 0 }))
    }

    fn placed(&self, node: &ProvedNode, uv: Point2) -> Option<ProvedNode> {
        ((uv - node.uv).length() <= 1e-14).then_some(ProvedNode { uv, ..*node })
    }

    fn one_each(
        &mut self,
        node: &ProvedNode,
        arms: &[Vec<(Point2, f64)>],
    ) -> Result<bool, Self::Error> {
        let mut held: Vec<[bool; 2]> = arms
            .iter()
            .filter_map(|a| a.last())
            .map(|v| [v.0.x > node.uv.x, v.0.y > node.uv.y])
            .collect();
        held.sort_unstable();
        Ok(held == [[false; 2], [false, true], [true, false], [true; 2]])
    }
}

/// The chains of straight arcs from `outs`, each a cell's (its index the cell: 0 lower left,
/// 1 upper left, 2 lower right, 3 upper right), to the middle corner of the four, where they
/// end on the cell's horizontal edge there, the node proved at `node`; `None` where they are
/// refused.
fn at_the_middle(outs: &[(usize, Point2)], node: Point2) -> Option<Vec<Chain>> {
    let top = 1_u64 << MAX_LEVEL;
    let (mut arcs, mut ports) = (Vec::new(), BTreeMap::new());
    for (index, &(cell, out)) in outs.iter().enumerate() {
        let key = |horizontal, line| PortKey {
            cell,
            horizontal,
            line,
            a: 0,
            b: top,
            index,
        };
        let side = |far: bool| if far { [0.5, 1.0] } else { [0.0, 0.5] };
        let inner = if cell % 2 == 0 { top } else { 0 };
        let (from, to) = (key(false, if cell < 2 { 0 } else { top }), key(true, inner));
        let middle = Point2::new(0.5, 0.5);
        ports.insert(from, (out, 1e-9, side(cell % 2 == 1)));
        ports.insert(to, (middle, 1e-9, side(cell >= 2)));
        let [u0, u1] = side(cell >= 2);
        let [v0, v1] = side(cell % 2 == 1);
        arcs.push(ArcOut {
            verts: vec![(out, 0.0), (middle, 1e-9)],
            ports: [from, to],
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
            cell: Extent2d::from_bounds(u0, v0, u1, v1)?,
        });
    }
    // The lower left piece's arc ends at a node square of its own beside the corner, joined to
    // it by a chord, farther from it than either's slack.
    if let Some(a) = arcs.first_mut() {
        let a_cell = a.cell;
        let own = PortKey {
            cell: 0,
            horizontal: false,
            line: NODE_LINE,
            a: 0,
            b: 0,
            index: 0,
        };
        let (beside, corner) = (Point2::new(0.5 - 2e-7, 0.5 - 2e-7), a.ports[1]);
        ports.insert(own, (beside, 1e-7, [0.0; 2]));
        a.ports[1] = own;
        a.verts[1] = (beside, 1e-7);
        arcs.push(ArcOut {
            verts: vec![(Point2::new(0.5, 0.5), 1e-7), (beside, 1e-7)],
            ports: [corner, own],
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
            cell: a_cell,
        });
    }
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)?;
    assert!(
        link(&ne, &arcs, &ports, &[], false).is_err(),
        "paired with no node"
    );
    link_at_nodes(&ne, &mut arcs, &mut ports, &[], &mut Middle(node)).ok()
}

/// Two branches crossing at a corner of four pieces (row PF7503: Viviani's double point on a
/// net's knot lines): no arc is paired across an edge, and each ends at the one node proved
/// there. A missing branch, a fifth end, or a second end in one sector in place of the
/// missing one stays refused.
#[test]
fn four_branches_at_a_corner_of_four_pieces_end_at_the_proved_node() {
    let [ll, ul, lr, ur] = [
        (0, Point2::new(0.0, 0.1)),
        (1, Point2::new(0.0, 0.9)),
        (2, Point2::new(1.0, 0.1)),
        (3, Point2::new(1.0, 0.9)),
    ];
    let middle = Point2::new(0.5, 0.5);
    let Some(chains) = at_the_middle(&[ll, ul, lr, ur], middle) else {
        panic!("refused");
    };
    assert_eq!(chains.len(), 4);
    let mut names = Vec::new();
    for c in &chains {
        let Some([Open::Rim, Open::Node(n)] | [Open::Node(n), Open::Rim]) = c.ends else {
            panic!("ends {:?}", c.ends);
        };
        names.push(n);
        // The chord to the node carries the port's own bound.
        assert!(c.verts.iter().any(|v| v.1 >= 1e-9), "{:?}", c.verts);
    }
    assert!(names.windows(2).all(|w| w[0] == w[1]), "{names:?}");
    let again = (0, Point2::new(0.0, 0.3));
    assert!(
        at_the_middle(&[ll, ul, lr], middle).is_none(),
        "a branch missing"
    );
    assert!(
        at_the_middle(&[ll, ul, lr, ur, again], middle).is_none(),
        "a fifth"
    );
    assert!(
        at_the_middle(&[ll, ul, lr, again], middle).is_none(),
        "two in one sector"
    );
}

/// The same four pieces on a surface that runs along `u` at 3/8 the speed below the knot
/// `u = 1/2`: `x = u - 1/2` above it, `3 (u - 1/2) / 8` below, flat in each piece, so that no
/// piece has a second partial. A chord from `h` below the knot to `h` above it is `5 h / 16`
/// off the surface at its middle, which the pieces' second partials bound by nothing: a node
/// past the knot line is no end for the slow side's arcs, and the crowd is refused. One past
/// it by rounding is taken at the corner the four pieces share, and every chord then lies in
/// one piece, on the surface as its bound says.
#[test]
fn a_node_past_a_knot_line_is_no_end_for_the_arcs_before_it() {
    let outs = [
        (0, Point2::new(0.0, 0.1)),
        (1, Point2::new(0.0, 0.9)),
        (2, Point2::new(1.0, 0.1)),
        (3, Point2::new(1.0, 0.9)),
    ];
    let place = |u: f64| if u < 0.5 { 0.375 } else { 1.0 } * (u - 0.5);
    let off = |a: f64, b: f64| (place(0.5 * (a + b)) - 0.5 * (place(a) + place(b))).abs();
    let h = 1e-7;
    let across = off(0.5 - h, 0.5 + h);
    assert!((across - 5.0 * h / 16.0).abs() < 1e-15, "{across}");
    for (du, dv) in [(h, 0.0), (-h, 0.0), (0.0, h), (h, -h)] {
        let node = Point2::new(0.5 + du, 0.5 + dv);
        assert!(at_the_middle(&outs, node).is_none(), "{du} {dv}");
    }
    let Some(chains) = at_the_middle(&outs, Point2::new(0.5 + 2e-15, 0.5 - 1e-15)) else {
        panic!("refused");
    };
    assert_eq!(chains.len(), 4);
    for c in &chains {
        assert!(c.verts.iter().any(|v| v.0 == Point2::new(0.5, 0.5)));
        for w in c.verts.windows(2) {
            let sag = off(w[0].0.x, w[1].0.x);
            assert!(sag <= c.net + 1e-16, "{sag} past {}", c.net);
        }
    }
}

/// One rim edge's field, its Bernstein coefficients exact.
fn edge(c: &[f64]) -> Bounded {
    Bounded {
        f: Bernstein2::new(c.len() - 1, 0, c.to_vec()).unwrap(),
        err: 0.0,
    }
}

/// Row PF1093 rule 1: an edge whose field has simple zeros farther apart than the
/// coincidence is crossed there, at any scale of the field; a double zero, zeros closer than
/// the coincidence, or a field of zero all along it are not proved, and the edge keeps its
/// refusal.
#[test]
fn rim_edge_crossed_only_at_simple_zeros_apart() {
    for scale in SCALES {
        // (t - 0.3)(t - 0.7), then (t - 0.4)^2, each times `scale` (zeros off the halving
        // points).
        let two = edge(&[0.21 * scale, -0.29 * scale, 0.21 * scale]);
        assert!(crossed(&two, 1.0, 1e-3), "{scale}");
        assert!(!crossed(&two, 1.0, 0.5), "{scale}: zeros 0.4 apart");
        let double = edge(&[0.16 * scale, -0.24 * scale, 0.36 * scale]);
        assert!(!crossed(&double, 1.0, 1e-3), "{scale}: a double zero");
        // Signed all along: no zero, so nothing runs along the edge either.
        let signed = edge(&[scale, 0.5 * scale, scale]);
        assert!(crossed(&signed, 1.0, 1e-3), "{scale}");
    }
    assert!(!crossed(&edge(&[0.0, 0.0, 0.0]), 1.0, 1e-3));
}

/// `link`'s dip pairing needs the two crossings told apart (PF1542). The torii fillet's dip:
/// the pieces agree on each crossing to 2.4e-9, the crossings 1.7e-7 apart, so they are
/// told apart. The round ending on a curved cliff (`curved_end_face`, `c 7 r 0.5`): the
/// pieces disagree by 7.5e-9 on crossings 4.3e-9 apart on one side, so they are not.
/// Nor where both pieces give the same bits (one finding).
#[test]
fn a_dip_is_paired_only_where_its_crossings_are_told_apart() {
    let torii_here = [15.999_999_917_004_75, 16.000_000_082_995_17];
    let torii_across = [15.999_999_914_639_481, 16.000_000_085_360_44];
    assert!(told_apart(torii_here, torii_across));
    assert!(told_apart([torii_here[1], torii_here[0]], torii_across));
    let cliff_here = [-3.500_000_002_150_13, -3.499_999_997_849_87];
    let cliff_across = [-3.500_000_009_604_645, -3.499_999_990_395_355];
    assert!(!told_apart(cliff_here, cliff_across));
    // one place on a side: nothing to tell apart
    assert!(!told_apart([1.0, 1.0], [1.0, 1.0]));
    // the fin top round at 0.93 (`tangent_rollover`): both pieces give the same bits, one
    // finding, which measures nothing
    let fin = [0.245_376_640_385_693_48, 0.245_376_641_343_865_53];
    assert!(!told_apart(fin, fin));
}

/// A field of degree (2, 1) from its Bernstein coefficients, rows the first parameter.
fn field(c: [[f64; 2]; 3], err: f64) -> Bounded {
    Bounded {
        f: Bernstein2::new(2, 1, c.concat()).unwrap(),
        err,
    }
}

/// The double quotient off two edges meeting at a corner (row PF1858): `s t (1 + s)` is zero
/// along `s = 0` and `t = 0` and its quotient `1 + s` is positive, so both edges are its zeros
/// and the rounding bounds how far from them; `(1 - s)(1 - t)` reads the same at the far
/// corner. A field that leaves a corner edge, or whose quotient changes sign (a third curve,
/// `s = 1/2`), is not a corner.
#[test]
fn a_field_zero_along_two_edges_is_their_corner() {
    // s + s^2 = [0, 1/2, 2] and t = [0, 1] in Bernstein form.
    let st = field([[0.0, 0.0], [0.0, 0.5], [0.0, 2.0]], 0.0);
    // Exact coefficients leave the quotient's own rounding: zeros within ~3e-8 of the edges.
    assert!(off_corner(&st, 0, 2, None).is_some_and(|(sign, root)| sign == 1 && root < 1e-7));
    let (sign, root) = off_corner(
        &field([[0.0, 0.0], [0.0, 0.5], [0.0, 2.0]], 1e-12),
        0,
        2,
        None,
    )
    .unwrap();
    // eps >= (err g + err h) / max H, with err h >= 2 n err g and max H = 2.
    assert_eq!(sign, 1);
    assert!(root >= (2.5e-12_f64).sqrt() && root < 1e-5, "{root}");
    // (1 - s)(1 - t): [1, 1/2, 0] times [1, 0].
    let far = field([[1.0, 0.0], [0.5, 0.0], [0.0, 0.0]], 0.0);
    assert!(off_corner(&far, 1, 3, None).is_some_and(|(sign, root)| sign == 1 && root < 1e-7));
    assert_eq!(off_corner(&far, 0, 2, None), None);
    // s (t + 1): zero along s = 0 only.
    let one = field([[0.0, 0.0], [0.5, 1.0], [1.0, 2.0]], 0.0);
    assert_eq!(off_corner(&one, 0, 2, None), None);
    // s t (s - 1/2): s^2 - s/2 = [0, -1/4, 1/2].
    let third = field([[0.0, 0.0], [0.0, -0.25], [0.0, 0.5]], 0.0);
    assert_eq!(off_corner(&third, 0, 2, None), None);
}

/// The exact edges bound the corner's blur where the field's rounding does not (row PF1858):
/// `s t (1 + s)` scaled to the size of a plane tangent to a crown at its corner, `H` ~ 3e-11
/// against a rounding of 7e-14, leaves `sqrt(eps)` near 0.08 of the square on the rounding
/// alone; edges proved exactly in the plane leave no blur past underflow, and edges proved
/// within 1e-17 of it leave `sqrt((1e-17 + 2 n 1e-17) / min H)`, an ulp-sized blur. The exact
/// bound only narrows: a looser one than the rounding's keeps the rounding's.
#[test]
fn exact_edges_bound_a_tangent_corner() {
    let h = 1.5e-11;
    let tangent = field([[0.0, 0.0], [0.0, 0.5 * h], [0.0, 2.0 * h]], 6.9e-14);
    let (_, rounded) = off_corner(&tangent, 0, 2, None).unwrap();
    assert!(rounded > 0.05, "{rounded}");
    let (sign, exact) = off_corner(&tangent, 0, 2, Some([0.0, 0.0])).unwrap();
    assert_eq!(sign, 1);
    assert!(exact < 1e-100, "{exact}");
    let (_, near) = off_corner(&tangent, 0, 2, Some([1e-17, 1e-17])).unwrap();
    // eps = (1e-17 + 4e-17) / min H, min H = h less its rounding: sqrt(3.5e-6) = 1.86e-3.
    assert!(near > 1.8e-3 && near < 1.9e-3, "{near}");
    let (_, loose) = off_corner(&tangent, 0, 2, Some([1.0, 1.0])).unwrap();
    assert_eq!(loose.to_bits(), rounded.to_bits());
}

/// Every pair tested, as the node squares' and the touches' groups were found before the box
/// tree (row PF1931): the same groups, in the same order, on chains, clusters, boxes that
/// meet only within the tolerance and boxes that meet at a face.
fn groups_by_every_pair(boxes: &[Extent3d], tol: f64) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..boxes.len()).collect();
    for (i, a) in boxes.iter().enumerate() {
        for (j, b) in boxes.iter().enumerate().skip(i + 1) {
            if !a.are_disjoint(b, tol) {
                union_find::join(&mut parent, i, j);
            }
        }
    }
    let mut out = Vec::new();
    for g in 0..boxes.len() {
        if union_find::root(&mut parent, g) != g {
            continue;
        }
        out.push(
            (0..boxes.len())
                .filter(|&k| union_find::root(&mut parent, k) == g)
                .collect(),
        );
    }
    out
}

#[test]
fn box_groups_are_the_every_pair_groups() {
    use scx_num::vector3d::Point3;
    let cube = |x: f64, y: f64, z: f64, s: f64| {
        Extent3d::from_corners(Point3::new(x, y, z), Point3::new(x + s, y + s, z + s)).unwrap()
    };
    // Coordinates from a fixed sequence, so the run is the same every time.
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut boxes: Vec<Extent3d> = (0..300)
        .map(|_| cube(10.0 * next(), 10.0 * next(), next(), 0.05 + 0.4 * next()))
        .collect();
    // A chain along x, each cube touching the next at a face, and one cube a gap of 1e-3
    // past the chain's end: one group at tolerance 0, joined at 1e-3.
    boxes.extend((0..20).map(|i| cube(20.0 + f64::from(i), 0.0, 0.0, 1.0)));
    boxes.push(cube(40.001, 0.0, 0.0, 1.0));
    for tol in [0.0, 1e-3, 0.1] {
        let got = box_groups(&boxes, tol);
        assert_eq!(got, groups_by_every_pair(&boxes, tol), "tol {tol}");
        assert!(got.iter().all(|g| g.is_sorted()));
    }
    let at = |tol| {
        box_groups(&boxes, tol)
            .into_iter()
            .find(|g| g.contains(&300))
            .unwrap()
    };
    assert_eq!(at(0.0), (300..320).collect::<Vec<_>>());
    assert_eq!(at(1e-3), (300..321).collect::<Vec<_>>());
}

/// The flat unit square `(u, v, 0)` as a bilinear NURBS surface.
fn flat_square() -> Surface {
    let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    Surface::Nurbs(std::sync::Arc::new(
        NurbsSurface::new(kv(), kv(), Net::new(2, 2, pts).unwrap(), None).unwrap(),
    ))
}

/// A field zero along the rim `u = 0` of the traced square, `s (1 + s) (1 + t)`, positive
/// inside: [`trace_zeros`] refuses it by name (`AlongRim`); [`trace_zeros_on_rim`] answers it
/// as one span of that side over the whole of `v`, every zero within an eighth of the
/// tolerance of it, and no chain. A field crossing the rim at one simple zero, `s - 1/2 + t`,
/// gives a chain and no span from both.
#[test]
fn a_field_zero_along_the_rim_is_a_rim_span() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-6);
    // s + s^2 = [0, 1/2, 2] times 1 + t = [1, 2].
    let along = field([[0.0, 0.0], [0.5, 1.0], [2.0, 4.0]], 0.0);
    let plain = trace_zeros(
        &s,
        &over,
        [(over, along.clone())],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(plain.why, StallWhy::AlongRim);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, along)],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(got.chains.is_empty(), "{:?}", got.chains);
    let [rim] = got.rims.as_slice() else {
        panic!("{:?}", got.rims);
    };
    assert_eq!(rim.side, RimSide::ULow);
    assert_eq!((rim.along.min(), rim.along.max()), (0.0, 1.0));
    assert!(rim.strip <= 0.125 * tol.mm(), "{}", rim.strip);
    assert!(
        rim.speed.iter().all(|&j| (1.0..1.0 + 1e-9).contains(&j)),
        "{:?}",
        rim.speed
    );
    // s - 1/2 + t over (2, 1): [-1/2, 1/2; 0, 1; 1/2, 3/2].
    let crossing = field([[-0.5, 0.5], [0.0, 1.0], [0.5, 1.5]], 0.0);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, crossing.clone())],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert_eq!((got.chains.len(), got.rims.len()), (1, 0));
    let plain = trace_zeros(
        &s,
        &over,
        [(over, crossing)],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert_eq!(plain, got.chains);
}

/// A zero leaving the rim (row PF2051): `s (t - 1/2)` vanishes along the rim `u = 0` and on
/// the line `t = 1/2`, which meets the rim there, a saddle of the field. [`trace_zeros`]
/// refuses it by name (`AlongRim`); [`trace_zeros_on_rim`] splits toward a node square at
/// the junction: one chain on `t = 1/2` (within the tolerance) from the node to `u = 1`, and
/// the rim spans of `u = 0` covering the side but within the tolerance of the junction.
#[test]
fn a_zero_leaving_the_rim_is_a_chain_from_a_node() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-6);
    // s = [0, 1/2, 1] times t - 1/2 = [-1/2, 1/2].
    let junction = field([[0.0, 0.0], [-0.25, 0.25], [-0.5, 0.5]], 0.0);
    let plain = trace_zeros(
        &s,
        &over,
        [(over, junction.clone())],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(plain.why, StallWhy::AlongRim);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, junction)],
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    // The node square's piece of the rim may come back as a chain within the tolerance
    // of the junction, on the rim.
    let (long, rest): (Vec<&ZeroChain>, Vec<&ZeroChain>) = got
        .chains
        .iter()
        .partition(|c| c.verts.iter().any(|(p, _)| p.x > tol.mm()));
    let [chain] = long.as_slice() else {
        panic!("{:?}", got.chains);
    };
    for (p, _) in rest.iter().flat_map(|c| &c.verts) {
        assert!(p.x == 0.0 && (p.y - 0.5).abs() <= tol.mm(), "{p:?}");
    }
    for (p, _) in &chain.verts {
        assert!((p.y - 0.5).abs() <= tol.mm(), "{p:?}");
    }
    let xs: Vec<f64> = chain.verts.iter().map(|(p, _)| p.x).collect();
    let (lo, hi) = xs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    assert!(lo <= tol.mm() && hi == 1.0, "{lo} {hi}");
    assert!(!got.rims.is_empty());
    let mut covered = 0.0;
    for r in &got.rims {
        assert_eq!(r.side, RimSide::ULow, "{r:?}");
        assert!(r.strip <= 0.125 * tol.mm(), "{r:?}");
        covered += r.along.max() - r.along.min();
    }
    assert!(covered >= 1.0 - tol.mm() && covered <= 1.0, "{covered}");
}

/// A ruled field zero along the rim whose rounding there is over the bar (row PF2051):
/// `s (1 + t)` vanishes along `u = 0` and its Hessian is a saddle everywhere (determinant
/// `-1`), but with a rounding of `1e-6` the strip it bounds there, `err / max |h|`, is wider
/// than an eighth of the tolerance, and no split square bounds a narrower one: refused by
/// name at once, not split toward a node at every point of the edge (which ran out of
/// budget). Within the bar the same field is the rim span.
#[test]
fn a_ruled_field_along_the_rim_over_the_bar_is_refused_at_once() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-6);
    // s = [0, 1/2, 1] times 1 + t = [1, 2].
    let ruled = |err| field([[0.0, 0.0], [0.5, 1.0], [1.0, 2.0]], err);
    let mut budget = Budget::new(10_000);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, ruled(1e-6))],
        tol,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(got.why, StallWhy::AlongRim);
    assert!(budget.used() <= 4, "{}", budget.used());
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, ruled(1e-9))],
        tol,
        &mut Budget::new(10_000),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(got.chains.is_empty(), "{:?}", got.chains);
    let [rim] = got.rims.as_slice() else {
        panic!("{:?}", got.rims);
    };
    assert_eq!(rim.side, RimSide::ULow);
}

/// A zero leaving the rim at a corner of the cell (row PF2051): `s (t - 1 + s / 2)` vanishes
/// along `u = 0` and on the line `t = 1 - s / 2`, which leaves the rim at the corner `(0, 1)`,
/// where the quotient off the rim is zero at the edge's end. The chain runs from the corner
/// (within the tolerance) to `(1, 1/2)`; the rim spans cover the side.
#[test]
fn a_zero_leaving_the_rim_at_a_corner_is_a_chain_from_a_node() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-6);
    // s (t - 1) + s^2 / 2 over (2, 1).
    let corner = field([[0.0, 0.0], [-0.5, 0.0], [-0.5, 0.5]], 0.0);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, corner)],
        tol,
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let (long, rest): (Vec<&ZeroChain>, Vec<&ZeroChain>) = got
        .chains
        .iter()
        .partition(|c| c.verts.iter().any(|(p, _)| p.x > tol.mm()));
    let [chain] = long.as_slice() else {
        panic!("{:?}", got.chains);
    };
    for (p, _) in rest.iter().flat_map(|c| &c.verts) {
        assert!(p.x == 0.0 && (p.y - 1.0).abs() <= tol.mm(), "{p:?}");
    }
    for (p, _) in &chain.verts {
        assert!((p.y - (1.0 - 0.5 * p.x)).abs() <= tol.mm(), "{p:?}");
    }
    let xs: Vec<f64> = chain.verts.iter().map(|(p, _)| p.x).collect();
    let (lo, hi) = xs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    assert!(lo <= tol.mm() && hi == 1.0, "{lo} {hi}");
    let mut covered = 0.0;
    for r in &got.rims {
        assert_eq!(r.side, RimSide::ULow, "{r:?}");
        assert!(r.strip <= 0.125 * tol.mm(), "{r:?}");
        covered += r.along.max() - r.along.min();
    }
    assert!(covered >= 1.0 - tol.mm() && covered <= 1.0, "{covered}");
}

/// A zero leaving the rim at a corner of the cell, where the square is no proved saddle (row
/// PF2051): `s ((t - 1)(k t - 1) + s / 2)` vanishes along `u = 0` and on an arc leaving the
/// rim at `t = 1/k` and coming back at the corner `t = 1`. For `k = 3` the arc reaches
/// `s = 2/3` at `t = 2/3`, and the Hessian is not indefinite over the cell (its determinant
/// `6s - (6t - 4)^2` is positive by `t = 2/3`), so only the junctions' proof splits it: the
/// quotient on the edge, `(t - 1)(3t - 1)`, is monotone by each zero and zero at the edge's
/// end `t = 1`, which `crossed` alone cannot prove. For `k = 2` (out to `s = 1/4`) the inner
/// junction is also at a halving point, `t = 1/2`, where the pieces either side are one
/// monotone run. One chain on the arc; the rim spans cover the side.
#[test]
fn a_zero_leaving_the_rim_at_a_corner_of_no_saddle_is_split_to_its_node() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-6);
    for k in [3.0_f64, 2.0] {
        // s = [0, 1/2, 1] times (t - 1)(k t - 1) = [1, 1 - (k + 1) / 2, 0], plus
        // s^2 / 2 = [0, 0, 1/2] times [1, 1, 1].
        let b1 = 1.0 - 0.5 * (k + 1.0);
        let arc = Bounded {
            f: Bernstein2::new(
                2,
                2,
                vec![0.0, 0.0, 0.0, 0.5, 0.5 * b1, 0.0, 1.5, b1 + 0.5, 0.5],
            )
            .unwrap(),
            err: 0.0,
        };
        let got = trace_zeros_on_rim(
            &s,
            &over,
            [(over, arc)],
            tol,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let (long, rest): (Vec<&ZeroChain>, Vec<&ZeroChain>) = got
            .chains
            .iter()
            .partition(|c| c.verts.iter().any(|(p, _)| p.x > tol.mm()));
        let [chain] = long.as_slice() else {
            panic!("{k}: {:?}", got.chains);
        };
        for (p, _) in rest.iter().flat_map(|c| &c.verts) {
            assert!(p.x == 0.0, "{k}: {p:?}");
        }
        let mut far: f64 = 0.0;
        for (p, _) in &chain.verts {
            let off = (p.y - 1.0) * (k * p.y - 1.0) + 0.5 * p.x;
            assert!(
                p.x <= tol.mm() || off.abs() <= 4.0 * tol.mm(),
                "{k}: {p:?} {off}"
            );
            far = far.max(p.x);
        }
        // The arc's farthest point: `(k - 1)^2 / (2 k)`; the chain's vertices reach near it.
        let top = (k - 1.0) * (k - 1.0) / (2.0 * k);
        assert!(far > 0.9 * top && far <= top + tol.mm(), "{k}: {far}");
        let mut covered = 0.0;
        for r in &got.rims {
            assert_eq!(r.side, RimSide::ULow, "{k}: {r:?}");
            assert!(r.strip <= 0.125 * tol.mm(), "{k}: {r:?}");
            covered += r.along.max() - r.along.min();
        }
        assert!(
            covered >= 1.0 - 2.0 * tol.mm() && covered <= 1.0,
            "{k}: {covered}"
        );
    }
}

/// `ka (s - a)^2 + kb (t - b)^2` on the unit square, degree two each way, exact: the
/// Bernstein coefficients of `(s - a)^2` are `a^2`, `a^2 - a`, `(1 - a)^2`.
fn quadric(ka: f64, a: f64, kb: f64, b: f64) -> Bounded {
    let sq = |x: f64| [x * x, x * x - x, (1.0 - x) * (1.0 - x)];
    let (pa, pb) = (sq(a), sq(b));
    let c = (0..9)
        .map(|k| ka * pa[k / 3] + kb * pb[k % 3])
        .collect::<Vec<_>>();
    Bounded::exact(Bernstein2::new(2, 2, c).unwrap())
}

/// [`saddle_in`] of `f` over its unit square.
fn proves_a_node(f: &Bounded) -> bool {
    let (fs, ft) = (f.deriv_u(), f.deriv_v());
    let hess = [
        range(&fs.deriv_u()),
        range(&fs.deriv_v()),
        range(&ft.deriv_v()),
    ];
    saddle_in(hess, [point(&fs, [0.5, 0.5]), point(&ft, [0.5, 0.5])])
}

/// Row PF2621 (ruled 12-10): a node group reads its ring only where its field proves one
/// non-degenerate saddle in its box. The closed forms: the saddle `(s - a)^2 - 4 (t - b)^2`
/// with its critical point `(a, b)` inside the square is proved, wherever in it, and at its
/// rounding's scale (the hyperbola's field near 1e-15); outside the square, or a minimum,
/// or a tangent band (`(s - a)^2`, its Hessian singular, its gradient zero all along
/// `s = a`), or a saddle whose curvature one way is within its rounding, is not.
#[test]
fn a_node_group_proves_only_a_non_degenerate_saddle_inside_its_box() {
    for (a, b) in [(0.5, 0.5), (0.1, 0.8), (0.97, 0.03)] {
        assert!(proves_a_node(&quadric(1.0, a, -4.0, b)), "{a} {b}");
        assert!(proves_a_node(&quadric(1e-15, a, -4e-15, b)), "{a} {b}");
    }
    for (a, b) in [(1.3, 0.5), (0.5, -0.01), (-2.0, 3.0)] {
        assert!(!proves_a_node(&quadric(1.0, a, -4.0, b)), "{a} {b}");
    }
    assert!(!proves_a_node(&quadric(1.0, 0.5, 4.0, 0.5)), "a minimum");
    assert!(
        !proves_a_node(&quadric(1.0, 0.5, 0.0, 0.5)),
        "a tangent band"
    );
    let within = Bounded {
        err: 1e-20,
        ..quadric(1.0, 0.5, -1e-30, 0.5)
    };
    assert!(!proves_a_node(&within), "a saddle within its rounding");
}

/// The band rule (row PF2726) splits only a square whose Hessian looks indefinite in a way the
/// splits can prove by the node size: the determinant's middle below 0 and its spread within
/// `2 diag / node` times that. A near tangent run, whose determinant is tiny but not negative,
/// or negative only within a spread the levels left cannot close, is refused at once as
/// before; a crossing whose determinant is clearly negative is split, and the saddle is then
/// left to the certified test. At the node size the rule asks the determinant to be proved
/// negative, so it splits no further there.
#[test]
fn the_band_rule_splits_only_a_hessian_that_looks_indefinite() {
    let x = Ivl::new;
    // Eight levels above the node size: a side 256 times the node's.
    let (diag, node) = (256.0 * 1e-3, 1e-3);
    // A tangent run: g_ss ~ curvature, g_tt ~ 0, g_st ~ 0; the determinant is 0 to rounding.
    assert!(!band_splits(
        [x(0.5, 0.5), x(-1e-12, 1e-12), x(-1e-12, 1e-12)],
        diag,
        node
    ));
    // Tiny and not negative at its middle.
    assert!(!band_splits(
        [x(0.5, 0.5), x(0.0, 0.0), x(1e-14, 3e-14)],
        diag,
        node
    ));
    // Negative at its middle, its spread (about 400 times the middle) past what eight levels
    // close (512 times is the limit there, so nine would): split only with a level more.
    let wide = [x(0.5, 0.5), x(0.0, 0.0), x(-1e-3, 9.9e-4)];
    assert!(band_splits(wide, diag, node));
    assert!(!band_splits(wide, 0.5 * diag, node));
    // A crossing: indefinite, not yet proved over the square (the determinant reaches 0).
    let crossing = [x(0.5, 0.5), x(-0.1, 0.1), x(-0.3, 0.05)];
    assert!(band_splits(crossing, diag, node));
    let [a, b, c] = crossing;
    assert!((a * c - b * b).hi >= 0.0);
    // At the node size the rule asks `det.hi < 0`: a square not proved a saddle is refused.
    assert!(!band_splits(crossing, node, node));
}

/// Row PF3803: a node group's ring splits a touching graph square larger than its squares
/// first, unless the group is wide with its node proved by the rules (`whole`): its ring is
/// then read as it is, the grown box stating its width, instead of being split to the
/// group's size only to join it as more node squares, one round of the cell's assembly at
/// a time (a tangent run on the rim of 1207's round, 127 rounds under `Proofs::Sample`).
/// Squares without arcs are no part of the ring either way; one already taken by another
/// group refuses it.
#[test]
fn a_wide_groups_ring_is_read_unsplit() {
    use scx_num::vector3d::Point3;
    let square = |i: u64, j: u64, level: u32| Square {
        i,
        j,
        level,
        g: quadric(1.0, 0.5, -4.0, 0.5),
        wk: None,
        hess: None,
        in_loop: false,
        local: false,
    };
    let unit =
        Extent3d::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)).unwrap();
    let fine = MAX_LEVEL;
    // Two node squares at the finest level, side by side along `s` at the grid's middle.
    let mid = 1_u64 << (MAX_LEVEL - 1);
    let nodes = [
        (square(mid, mid, fine), unit),
        (square(mid + 1, mid, fine), unit),
    ];
    // Around them: a coarse square touching the group (holding arcs), a fine one touching
    // it (holding arcs), a coarse one touching it with no arcs, and one well clear.
    let coarse = 1_u64 << (MAX_LEVEL - fine + 3);
    let squares = [
        (square(mid - coarse, mid, fine - 3), false),
        (square(mid + 2, mid, fine), false),
        (square(mid, mid - coarse, fine - 3), false),
        (square(0, 0, 2), false),
    ];
    let boxes = [Some(unit); 4];
    let arcs = [0..1, 1..2, 2..2, 3..4];
    let read = GraphRead {
        squares: &squares,
        boxes: &boxes,
        arcs: &arcs,
    };
    let ring = |whole, taken: &[usize]| match Cell::<Plain<'_, false>>::ring(
        &[0, 1],
        &nodes,
        &read,
        taken,
        whole,
    ) {
        Ring::Read(ks) => format!("read {ks:?}"),
        Ring::Split(ks) => format!("split {ks:?}"),
        Ring::Empty => "empty".to_owned(),
        Ring::Refused => "refused".to_owned(),
    };
    assert_eq!(ring(false, &[]), "split [0]");
    assert_eq!(ring(true, &[]), "read [0, 1]");
    assert_eq!(ring(true, &[1]), "refused");
}

/// Row PF7021: `(2s - 1)^2 - (1 - n) + 0.36 t`, `n = 4e-4`, a graph over `s` that crosses `t = 0` a distance
/// 1e-4 from either corner, inside the window a crossing there may be taken at the corner in, and
/// `t = 1` near `s = 0.1` and `0.9`; between those it is past the square. Its zeros in the square are
/// two arcs, one at each side. They were lost, and the two crossings of `t = 1` joined along it, where
/// the field is `-0.64` in the middle. The square turned over and its axes changed, either sign.
#[test]
fn a_graph_that_crosses_a_side_beside_both_its_corners_is_two_arcs() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let tol = Length::from_mm(1e-3);
    let n = 4e-4;
    let value = |x: f64, y: f64| (2.0 * x - 1.0) * (2.0 * x - 1.0) - (1.0 - n) + 0.36 * y;
    let mut wrong = Vec::new();
    for case in 0..8 {
        let (flip, swap, sign) = (
            case & 1 != 0,
            case & 2 != 0,
            if case & 4 == 0 { 1.0 } else { -1.0 },
        );
        // (2s - 1)^2 in Bernstein form is [1, -1, 1].
        let rows = [1.0, -1.0, 1.0].map(|q: f64| {
            let row = [q - (1.0 - n), q - (1.0 - n) + 0.36].map(|c| sign * c);
            if flip { [row[1], row[0]] } else { row }
        });
        let g = field(rows, 1e-15);
        let g = if swap { g.transpose_uv() } else { g };
        let got = trace_zeros(
            &s,
            &over,
            [(over, g)],
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let back = |uv: Point2| {
            let (x, y) = if swap { (uv.y, uv.x) } else { (uv.x, uv.y) };
            (x, if flip { 1.0 - y } else { y })
        };
        // The slope of the field along `t` is 0.36, across it at most 4: a point within the
        // tolerance of the zeros has no larger a value.
        let near = got
            .iter()
            .flat_map(|c| &c.verts)
            .map(|v| back(v.0))
            .all(|(x, y)| value(x, y).abs() <= 5.0 * tol.mm());
        let mut spans: Vec<[f64; 2]> = got
            .iter()
            .map(|c| {
                let [p, q] = [c.verts.first(), c.verts.last()].map(|v| back(v.unwrap().0));
                assert!(!c.closed);
                assert!((p.1 - q.1).abs() > 1.0 - 2e-3, "{case}: {p:?} {q:?}");
                [p.0.min(q.0), p.0.max(q.0)]
            })
            .collect();
        spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let half = 0.5 * (0.64_f64 - n).sqrt();
        let want = [[1e-4, 0.5 - half], [0.5 + half, 1.0 - 1e-4]];
        let right = spans.len() == 2
            && spans
                .iter()
                .flatten()
                .zip(want.iter().flatten())
                .all(|(a, b)| (a - b).abs() <= tol.mm());
        if !(near && right) {
            wrong.push((case, near, spans));
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A field in each of its eight readings: turned over in value, its second parameter run
/// backwards, its parameters exchanged. The row `c[i]` runs along the second parameter.
fn readings(c: &[Vec<f64>], err: f64) -> Vec<(String, [bool; 2], Bounded)> {
    let mut out = Vec::new();
    for (negated, back, swapped) in (0..8_u8).map(|k| (k & 1 > 0, k & 2 > 0, k & 4 > 0)) {
        let mut rows = c.to_vec();
        for r in &mut rows {
            if negated {
                for x in r.iter_mut() {
                    *x = -*x;
                }
            }
            if back {
                r.reverse();
            }
        }
        if swapped {
            rows = (0..rows[0].len())
                .map(|j| rows.iter().map(|r| r[j]).collect())
                .collect();
        }
        let f = Bernstein2::new(rows.len() - 1, rows[0].len() - 1, rows.concat()).unwrap();
        out.push((
            format!("negated {negated} back {back} swapped {swapped}"),
            [back, swapped],
            Bounded { f, err },
        ));
    }
    out
}

/// What [`trace_zeros`] makes of `f` over the unit square of the plane at 1e-5: each chain's
/// points, read as (along, off the side) of [`readings`]' first reading.
fn unit_chains(f: Bounded, [back, swapped]: [bool; 2]) -> Result<Vec<Vec<[f64; 2]>>, Stall> {
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let got = trace_zeros(
        &flat_square(),
        &over,
        [(over, f)],
        Length::from_mm(1e-5),
        &mut Budget::new(200_000),
        &Stop::new(),
    )
    .unwrap()?;
    let read = |p: Point2| {
        let (a, b) = if swapped { (p.y, p.x) } else { (p.x, p.y) };
        [a, if back { 1.0 - b } else { b }]
    };
    Ok(got
        .iter()
        .map(|c| c.verts.iter().map(|v| read(v.0)).collect())
        .collect())
}

/// Holds that `chain` ([`unit_chains`]) is the section `v = k u (1 - u)`, from corner to corner.
fn on_the_section(chain: &[[f64; 2]], k: f64, within: f64) {
    let ends = [chain[0], chain[chain.len() - 1]].map(|p| p[0]);
    assert_eq!([ends[0].min(ends[1]), ends[0].max(ends[1])], [0.0, 1.0]);
    for &[u, v] in chain {
        assert!((v - k * u * (1.0 - u)).abs() <= within, "{u} {v}");
    }
    assert!(chain.iter().any(|p| (p[0] - 0.5).abs() < 0.26), "{chain:?}");
}

/// A section from one corner of the square to the next, 40 tolerances deep, whose side is far
/// smaller than the field across the square (row PF7363, review 1228O):
/// `2^-30 v + C v^8 - 2^-39 u (1 - u)`, exact, rising in `v`, so `v = 2^-9 u (1 - u)` to 1e-20.
/// The side's `2^-41` is under the rounding of the whole field from `C = 16` on, and was read
/// as crossed nowhere. Each reading gives the one chain, whole, or from `C = 256` on is refused
/// where it lies.
#[test]
fn a_shallow_side_of_a_steep_field_keeps_its_section() {
    // 2^-30 and 2^-40
    let small = 1.0 / f64::from(1_u32 << 30);
    let dip = small / 1024.0;
    for power in 0..=10 {
        let c = f64::from(1_u32 << power);
        let rows: Vec<Vec<f64>> = [0.0, -dip, 0.0]
            .iter()
            .map(|x| {
                (0..=8_u8)
                    .map(|k| x + small * f64::from(k) / 8.0 + if k == 8 { c } else { 0.0 })
                    .collect()
            })
            .collect();
        for (name, how, f) in readings(&rows, 0.0) {
            match unit_chains(f, how) {
                Ok(chains) => {
                    assert_eq!(chains.len(), 1, "C {c} {name}: {chains:?}");
                    on_the_section(&chains[0], 2.0 * dip / small, 1e-14);
                }
                // From here on the rounding at the far side leaves the side unread.
                Err(at) => assert!(c > 128.0, "C {c} {name}: {at:?}"),
            }
        }
    }
}

/// The same with an error stated on the field (review 1228O's second control), a third, a
/// fifth and a twelfth of the coefficient that dips: `m v - 4 k e u (1 - u)`, `e` the error.
/// The section's place is known to `e / m`, from 1e-4: ten tolerances and more. Whatever is
/// answered, it is not that there is no section: refused where it lies at a third, the chain
/// at the others.
#[test]
fn a_side_under_the_fields_error_is_not_read_as_empty() {
    for (rise, err) in [(1.0, 1e-4), (1e-8, 1e-12), (1e-9, 1e-13)] {
        for times in [3.0, 5.0, 12.0] {
            let dip = 2.0 * times * err;
            let rows = [0.0, -dip, 0.0].map(|x| vec![x, x + rise]);
            for (name, how, f) in readings(&rows, err) {
                match unit_chains(f, how) {
                    Ok(chains) => {
                        assert_eq!(chains.len(), 1, "{rise:e} {times} {name}: {chains:?}");
                        on_the_section(&chains[0], 2.0 * dip / rise, 1e-14);
                    }
                    Err(at) => assert!(times < 5.0, "{rise:e} {times} {name}: {at:?}"),
                }
            }
        }
    }
}

/// A section that leaves the edge it shares with a node square and comes back to it, under
/// the field's error between (row PF7363). The square beside the node square reads the edge
/// only once its own box is within the tolerance, and is split until then; no edge is read so
/// that no node square has. Turned over in value the ends count positive and the field
/// falls into the square, so the sides hold the section and it is read.
#[test]
fn an_unproved_node_edge_is_read_only_within_the_tolerance() {
    use scx_num::vector3d::Point3;

    let surface = flat_square();
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (net, j, d2) = cell_bounds(&surface, &uv).unwrap();
    let plain = Plain::<false> {
        floor: 1e-5 / 64.0,
        surface: &surface,
    };
    let err = 1e-4;
    let rows = [0.0, -6.0 * err, 0.0].map(|x| vec![x, x + 1.0]);
    for (name, _, g) in readings(&rows, err) {
        let cell = Cell {
            id: 0,
            uv,
            tol: 1e-5,
            bar: 1e-5,
            g,
            j,
            d2,
            net: net.clone(),
            rim: [false; 4],
            rules: &plain,
        };
        let square = Trace::new(&cell, None).todo.swap_remove(0);
        let over_s = !name.ends_with("swapped true");
        let cuts = Cell::<Plain<'_, false>>::cuts([&square].into_iter());
        let read = |nodes: &[(Square, Extent3d)], small| {
            let mut memo = Memo::default();
            memo.set_nodes(nodes);
            cell.square_arcs(&square, over_s, small, &mut memo, &cuts)
                .map(|arcs| arcs.len())
        };
        let b =
            Extent3d::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)).unwrap();
        let nodes = [(square.clone(), b)];
        assert_eq!(read(&[], true), None, "{name}");
        assert_eq!(read(&nodes, false), None, "{name}");
        let by_the_sides = usize::from(name.starts_with("negated true"));
        assert_eq!(read(&nodes, true), Some(by_the_sides), "{name}");
    }
}

/// What proves that an edge with both its end roots dropped hides no curve (row PF7363). A
/// field monotone along the edge is zero on it once at most, whatever its rate off the edge.
/// One that dips between its ends is not, and holds a curve as far off the edge as its error
/// over its rate off it: proved where that is within the coincidence, and not where it is past.
#[test]
fn an_edge_hides_no_curve_where_monotone_or_within_the_coincidence() {
    let err = 1e-12;
    let read = |along: [f64; 3], off: f64| {
        let rows = along.map(|x| [x, x + off]);
        let g = Bounded {
            f: Bernstein2::new(2, 1, rows.concat()).unwrap(),
            err,
        };
        let edge = EdgeLine {
            g: &g,
            horizontal: true,
            at: 0.0,
            along: [0.0, 1.0],
            e: &along,
            reach: 1e-5,
            w: 0.125,
        };
        (edge.crossed_once(), edge.keeps_sign(true, [0.125, 0.875]))
    };
    // Rising along the edge by twenty errors, and level across it.
    assert!(read([0.0, 10.0 * err, 20.0 * err], 0.0).0);
    // Rising by less than its rate's error.
    assert_eq!(read([0.0, err, 2.0 * err], 0.0), (false, false));
    // Dipping by half an error: back at zero within 1.25e-6 of the edge, or 1.25e-4.
    let dip = [0.0, -0.5 * err, 0.0];
    assert_eq!(read(dip, 1e-6), (false, true));
    assert_eq!(read(dip, 1e-8), (false, false));
}

/// Two roots within one end's window of an edge, a curve between them 13 to 1500 tolerances
/// deep (row PF7363, review 1237B): `v = C (u - a) (b - u)`, `b` 2^-19, a fifth of the
/// tolerance, and `a` the corner or a quarter of it. The two were dropped as one place, and no
/// section answered. `a` a little before the corner leaves one root in the window (a control), the curve
/// coming in by the side beside the corner. In each reading, and at either end of the edge, the
/// one chain is answered, from root to root and to the top between them.
#[test]
fn two_roots_in_one_ends_window_keep_the_curve_between_them() {
    let b = 1.0 / f64::from(1_u32 << 19);
    for a in [0.0, 0.25 * b, -b / 4096.0] {
        for steep in [1.0, 64.0] {
            let c = steep * f64::from(1_u32 << 28);
            let along = [
                c * a * b,
                c * (a * b - 0.5 * (a + b)),
                c * (1.0 - a) * (1.0 - b),
            ];
            let top = 0.25 * c * (b - a) * (b - a);
            for far in [false, true] {
                let mut rows: Vec<Vec<f64>> = along.iter().map(|&x| vec![x, x + 1.0]).collect();
                if far {
                    rows.reverse();
                }
                for (name, how, f) in readings(&rows, 0.0) {
                    let name = format!("{a:e} C {c:e} far {far} {name}");
                    let chains = unit_chains(f, how).unwrap_or_else(|at| panic!("{name}: {at:?}"));
                    assert_eq!(chains.len(), 1, "{name}: {chains:?}");
                    let chain: Vec<[f64; 2]> = chains[0]
                        .iter()
                        .map(|&[u, v]| [if far { 1.0 - u } else { u }, v])
                        .collect();
                    let ends = [chain[0], chain[chain.len() - 1]];
                    for (end, x) in [
                        (ends[0][0].min(ends[1][0]), a.max(0.0)),
                        (ends[0][0].max(ends[1][0]), b),
                    ] {
                        assert!((end - x).abs() < 1e-9, "{name}: {ends:?}");
                    }
                    for &[u, v] in &chain {
                        // The curve's place along the edge at that height, on either side.
                        let half = 0.5 * (b - a) * (1.0 - (v / top).min(1.0)).max(0.0).sqrt();
                        let off = ((u - 0.5 * (a + b)).abs() - half).abs();
                        assert!(off < 1e-9 || (v - top).abs() < 1e-6, "{name}: {u} {v}");
                    }
                    let high = chain.iter().map(|p| p[1]).fold(0.0, f64::max);
                    assert!(top - high <= 1e-5, "{name}: {high} of {top}");
                }
            }
        }
    }
}

/// A square of level `level` at grid column and row `i` and `j` (in squares of that level),
/// its field `g`.
fn square_of(level: u32, i: u64, j: u64, g: Bounded) -> Square {
    let side = 1_u64 << (MAX_LEVEL - level);
    Square {
        i: i * side,
        j: j * side,
        level,
        g,
        wk: None,
        hess: None,
        in_loop: false,
        local: false,
    }
}

/// What [`Cell::node_arcs`] makes of the node squares `nodes` beside the graph squares
/// `graph` in a cell of field `g` over `uv`, its sides on the rim where `rim`: each
/// chord vertex and the bound it states, or `None` where the group is refused. No group is
/// left to a floor join.
fn node_verts(
    g: Bounded,
    uv: Extent2d,
    rim: bool,
    nodes: &[Square],
    graph: &[Square],
) -> Option<Verts> {
    let (verts, joins) = node_answer(g, uv, rim, nodes, graph)?;
    assert!(joins.is_empty());
    Some(verts)
}

/// Chord vertices, each with the bound it states.
type Verts = Vec<(Point2, f64)>;

/// [`node_verts`], with the groups left to a floor join.
fn node_answer(
    g: Bounded,
    uv: Extent2d,
    rim: bool,
    nodes: &[Square],
    graph: &[Square],
) -> Option<(Verts, Vec<Join>)> {
    let surface = flat_square();
    let (net, j, d2) = cell_bounds(&surface, &uv).unwrap();
    let plain = Plain::<false> {
        floor: 1e-9,
        surface: &surface,
    };
    let cell = Cell {
        id: 0,
        uv,
        tol: 1e-5,
        bar: 1e-5,
        g,
        j,
        d2,
        net,
        rim: [rim; 4],
        rules: &plain,
    };
    let boxed = |q: &Square| surface.box_over(cell.square_uv(q).unwrap()).unwrap();
    let nodes: Vec<(Square, Extent3d)> = nodes.iter().map(|q| (q.clone(), boxed(q))).collect();
    let squares: Vec<(Square, bool)> = graph.iter().map(|q| (q.clone(), true)).collect();
    let boxes: Vec<Option<Extent3d>> = graph.iter().map(|q| Some(boxed(q))).collect();
    let cuts = Cell::<Plain<'_, false>>::cuts(nodes.iter().map(|n| &n.0).chain(graph));
    let mut memo = Memo::default();
    memo.set_nodes(&nodes);
    // The graph squares take the group's edges and read no arc of their own.
    for q in graph {
        let arcs = cell.square_arcs(q, true, true, &mut memo, &cuts).unwrap();
        assert!(arcs.is_empty());
    }
    let spans = vec![0..0; graph.len()];
    let read = GraphRead {
        squares: &squares,
        boxes: &boxes,
        arcs: &spans,
    };
    let (mut arcs, mut ports) = (Vec::new(), BTreeMap::new());
    let got = cell
        .node_arcs(
            &nodes,
            &read,
            &mut memo,
            &cuts,
            &mut arcs,
            &mut ports,
            &mut Budget::new(1000),
            &Stop::new(),
        )
        .unwrap();
    match got {
        Ok(found) => {
            assert!(found.split.is_empty() && found.failed.is_empty());
            let verts = arcs.iter().flat_map(|a| a.verts.clone()).collect();
            Some((verts, found.joins))
        }
        Err(_) => None,
    }
}

/// A piece lost at a node square's edge (row PF7363, review 1237B): the section
/// `v = 1/2 + 1.96 u' (1 - u')`, `u' = 2 u`, leaves the node square under it by their shared
/// edge and comes back, the edge not read. It lies in the square above, up to a tolerance past
/// the node's box: every vertex the node answers states a bound that holds it whole, which the
/// node box's diagonal is not.
#[test]
fn a_piece_lost_beside_a_node_is_within_the_bound_of_its_chords() {
    let at = |u: f64, v: f64| v - 0.5 - 1.96 * u * (1.0 - u);
    // Quadratic along `u`, linear along `v`, over `[0, 1] x [v0, v1]` with `u` run to `wide`.
    let over = |wide: f64, v0: f64, v1: f64| {
        let row = |v: f64| {
            let (a, m, b) = (at(0.0, v), at(0.5 * wide, v), at(wide, v));
            [a, 2.0 * m - 0.5 * (a + b), b]
        };
        let (lo, hi) = (row(v0), row(v1));
        let f = Bernstein2::new(2, 1, (0..3).flat_map(|k| [lo[k], hi[k]]).collect()).unwrap();
        Bounded { f, err: 0.15 }
    };
    // Squares of 1e-6 by 8e-6.
    let uv = Extent2d::from_bounds(0.0, 0.0, 2e-6, 1.6e-5).unwrap();
    let node = square_of(1, 0, 0, over(1.0, 0.0, 0.5));
    let above = square_of(1, 0, 1, over(1.0, 0.5, 1.0));
    let verts = node_verts(over(2.0, 0.0, 1.0), uv, false, &[node], &[above]).unwrap();
    assert!(!verts.is_empty());
    let node_box = (1e-12_f64 + 64e-12).sqrt();
    let mut past = false;
    for k in 0..=64 {
        let u = f64::from(k) / 64.0;
        let lost = [1e-6 * u, 1.6e-5 * (0.5 + 1.96 * u * (1.0 - u))];
        for (p, err) in &verts {
            let off = p.distance(Point2::new(lost[0], lost[1]));
            assert!(
                off <= *err,
                "{lost:?} is {off} from {p:?}, which states {err}"
            );
            past |= off > node_box;
        }
    }
    assert!(past);
}

/// A section in and out by the rim of the extent, the rim edge not read (row PF7363, review
/// 1237B): dropped only where the group's box is within the tolerance, not within it and two
/// rounding floors. The field is a saddle whose floor is a fifth of its box.
#[test]
fn a_group_reading_no_crossing_on_the_rim_is_dropped_only_within_the_tolerance() {
    let rows = [0.0, -0.1, 0.0].map(|x| [x, x + 0.5, x + 0.5]);
    let g = Bounded {
        f: Bernstein2::new(2, 2, rows.concat()).unwrap(),
        err: 0.02,
    };
    for (size, dropped) in [(0.9e-5, true), (1.2e-5, false)] {
        let side = size / 2.0_f64.sqrt();
        let uv = Extent2d::from_bounds(0.0, 0.0, side, side).unwrap();
        let node = square_of(0, 0, 0, g.clone());
        let floor = node
            .floor_span(&flat_square().box_over(uv).unwrap(), [side, side])
            .unwrap();
        assert!(1.2e-5 < 1e-5 + 2.0 * floor, "{floor}");
        let got = node_verts(g.clone(), uv, true, &[node], &[]);
        assert_eq!(got.map(|v| v.len()), dropped.then_some(0), "{size}");
    }
}

/// Two roots in the window of each end of one edge (row PF7363, review 1237B):
/// `v = -C u (u - d) (1 - u) (1 - u - d)`, `d` 2^-19, a section at each corner and none
/// between. Both are answered, to their tops.
#[test]
fn two_roots_at_each_end_of_an_edge_keep_both_curves() {
    let d = 1.0 / f64::from(1_u32 << 19);
    for steep in [1.0, 64.0] {
        let c = steep * f64::from(1_u32 << 28);
        let (p, q) = ([0.0, -0.5 * d, 1.0 - d], [1.0 - d, -0.5 * d, 0.0]);
        let along = [
            c * p[0] * q[0],
            c * 0.5 * (p[0] * q[1] + p[1] * q[0]),
            c * (p[0] * q[2] + 4.0 * p[1] * q[1] + p[2] * q[0]) / 6.0,
            c * 0.5 * (p[1] * q[2] + p[2] * q[1]),
            c * p[2] * q[2],
        ];
        let top = 0.25 * c * d * d;
        let rows: Vec<Vec<f64>> = along.iter().map(|&x| vec![x, x + 1.0]).collect();
        for (name, how, f) in readings(&rows, 0.0) {
            let chains = unit_chains(f, how).unwrap_or_else(|at| panic!("C {c:e} {name}: {at:?}"));
            assert_eq!(chains.len(), 2, "C {c:e} {name}: {chains:?}");
            let mut low = 0;
            for chain in &chains {
                low += usize::from(chain[0][0] < 0.5);
                let high = chain.iter().map(|p| p[1]).fold(0.0, f64::max);
                assert!(
                    (top - high).abs() <= 2e-5,
                    "C {c:e} {name}: {high} of {top}"
                );
                assert!(chain.iter().all(|p| p[0].min(1.0 - p[0]) <= d + 1e-9));
            }
            assert_eq!(low, 1, "C {c:e} {name}");
        }
    }
}

/// A blind group on a cell's inner edge, left to a floor's join (row PF7363, review 1241P): the
/// ellipse through both ends of the edge a node square and the graph square above it share, its
/// lower half in the one, its upper in the other, neither reading a crossing; the group is that
/// node square and the one under it. The join carries all of the ellipse, and is taken only at a
/// vertex within the tolerance of all of it: not where the graph square reaches past that, though
/// the group's own box does not, nor where no chain ends at a node there. The square the join is
/// made in is a thousand tolerances wide.
#[test]
fn a_blind_group_is_joined_only_where_all_it_may_hide_is_within_the_tolerance() {
    // `(4 u (u - 1) + 5/4 v^2) / 2` in the squares' own unit, `v = 0` their shared edge: exact at
    // the corners, and under four of its errors along the edge, whose sign is so not told.
    let over = |u: [f64; 3], v: [f64; 3]| {
        let c = u.map(|x| v.map(|y| 0.5 * (x + 1.25 * y)));
        let f = Bernstein2::new(2, 2, c.concat()).unwrap();
        Bounded { f, err: 0.15 }
    };
    let one = [0.0, -2.0, 0.0];
    let tol = 1e-5;
    let abouts = [Extent2d::from_bounds(-5e-3, -5e-3, 5e-3, 5e-3).unwrap()];
    for (high, taken) in [(3e-6, true), (4.5e-6, false)] {
        let wide = 1e-6;
        let uv = Extent2d::from_bounds(0.0, 0.0, 4.0 * wide, 4.0 * high).unwrap();
        let nodes = [
            square_of(2, 0, 0, over(one, [4.0, 2.0, 1.0])),
            square_of(2, 0, 1, over(one, [1.0, 0.0, 0.0])),
        ];
        let above = square_of(2, 0, 2, over(one, [0.0, 0.0, 1.0]));
        let whole = over([0.0, -8.0, 48.0], [4.0, -4.0, 4.0]);
        let (verts, joins) = node_answer(whole, uv, false, &nodes, &[above]).unwrap();
        assert!(verts.is_empty());
        let [join] = joins.as_slice() else {
            panic!("{joins:?}");
        };
        // The knot's vertex, in the lower node square.
        let vertex = Point2::new(0.5 * wide, 0.1 * high);
        let point = |p: Point2| flat_square().point(p);
        let reach = join.reach(point(vertex));
        let mut far = 0.0_f64;
        for i in 0..64 {
            let (s, c) = scx_num::fmath::sin_cos(f64::from(i) * core::f64::consts::TAU / 64.0);
            let lost = Point2::new(wide * (0.5 + 0.5 * c), high * (2.0 + s * 0.8_f64.sqrt()));
            far = far.max(lost.distance(vertex));
        }
        assert!(far <= reach, "{far} past {reach}");
        // The group's own box is within the tolerance either way.
        assert!(scx_num::fmath::hypot(wide, 2.0 * high) < tol);
        assert_eq!(far <= tol, taken);
        let chain = |end| Chain {
            verts: vec![(Point2::new(1.0, 0.0), 0.0), (vertex, 0.0)],
            ends: Some([Open::Rim, end]),
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
        };
        let joined =
            |end| crate::general::field::joined_at(join, &[chain(end)], (&abouts, 7), tol, point);
        assert_eq!(joined(Open::Node(7)), taken, "{high}");
        assert!(!joined(Open::Rim) && !joined(Open::Loose) && !joined(Open::Node(3)));
    }
}

/// The crossings [`Cell::crossings`] reads on the segment `[a, b]` (in the cell's unit) of the
/// line `t = 0` of a field `along` it, good to `err` and rising by `off` across it; the cell is
/// the unit square at `tol`, so a root is taken at the segment's end within a quarter of it.
fn read_line(
    along: &[f64],
    (off, err, tol): (f64, f64, f64),
    [a, b]: [f64; 2],
    ends: [bool; 2],
) -> Option<(Vec<f64>, bool)> {
    let surface = flat_square();
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (net, j, d2) = cell_bounds(&surface, &uv).unwrap();
    let plain = Plain::<false> {
        floor: 1e-9,
        surface: &surface,
    };
    let c: Vec<f64> = along.iter().flat_map(|&x| [x, x + off]).collect();
    let g = Bounded {
        f: Bernstein2::new(along.len() - 1, 1, c).unwrap(),
        err,
    };
    let cell = Cell {
        id: 0,
        uv,
        tol,
        bar: tol,
        g: g.clone(),
        j,
        d2,
        net,
        rim: [false; 4],
        rules: &plain,
    };
    let grid = [a, b].map(|x| (x * SCALE) as u64);
    cell.crossings(
        &g,
        true,
        [0.0, a, b],
        [0, grid[0], grid[1]],
        ends,
        [false; 2],
    )
}

/// Roots left undecided across the end of the window a root is taken at the segment's end in
/// (row PF7363, review 1241P) are one place, all of it the end's: `((N + 1) u - 1)^2` along the
/// edge, which touches it at `1 / (N + 1)`, and the cube, which crosses it there once, the
/// window's end inside the piece left undecided. That no curve is lost is proved where the field
/// rises across the edge, never where it is level. The cube's one crossing is the end's: read as
/// two single roots, one in the window and one past it, it was the second of them, nothing asked.
#[test]
fn an_undecided_piece_across_a_windows_end_is_one_place() {
    // The window is a quarter of the tolerance over the cell's bound of the surface's speed: the
    // piece is 2^-48 long, so the tolerance is made from that bound, not from the speed 1.
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (_, [speed, _], _) = cell_bounds(&flat_square(), &uv).unwrap();
    let (n, m) = (399_000.0, 399.0);
    for (mut along, crossed) in [
        (vec![1.0, -n, n * n], false),
        (vec![-1.0, m, -m * m, m * m * m], true),
    ] {
        for far in [false, true] {
            let what = format!("crossed {crossed} far {far}");
            let roots = bernstein_roots(&along, 0.0, 1.0, RootLimits::DEFAULT);
            let [[p, q]] = roots.undecided[..] else {
                panic!("{what}: {roots:?}");
            };
            assert_eq!(roots.places, [p, q], "{what}");
            let middle = 0.5 * (p + q);
            let tol = 4.0 * speed * if far { 1.0 - middle } else { middle };
            let w = 0.25 * tol / speed;
            let end = if far { 1.0 - w } else { w };
            assert!(p < end && end < q, "{what}: {p} {end} {q}");
            let signs = [along[0] > 0.0, along[along.len() - 1] > 0.0];
            let at = if far { 1.0 } else { 0.0 };
            let want = if crossed { vec![at] } else { Vec::new() };
            let steep = along.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
            for (off, proved) in [(steep, true), (0.0, false)] {
                let got = read_line(&along, (off, 0.0, tol), [0.0, 1.0], signs);
                assert_eq!(got, Some((want.clone(), proved)), "{what} off {off}");
            }
            along.reverse();
        }
    }
}

/// A crossing beside a corner two segments of a line share inside the cell (row PF7363, review
/// 1241P): one crossing on the two segments together, within a quarter of the tolerance of the
/// root, for either sign of the corner where the field's own is not sure there, else for its own.
#[test]
fn a_crossing_beside_a_shared_corner_is_read_once_for_either_sign_of_it() {
    let w = 2.5e-6;
    for by in [-1.5, -0.9, -0.5, 0.0, 0.5, 0.9, 1.5_f64] {
        let root = 0.5 + by * w;
        for negated in [false, true] {
            let along = [-root, 1.0 - root].map(|x| if negated { -x } else { x });
            for corner in [false, true] {
                // Within the window the corner's value is under the field's error.
                if by.abs() > 1.0 && corner != ((by < 0.0) != negated) {
                    continue;
                }
                let what = format!("by {by} negated {negated} corner {corner}");
                let how = (1.0, w, 4.0 * w);
                let mut all = Vec::new();
                for (over, ends) in [
                    ([0.0, 0.5], [negated, corner]),
                    ([0.5, 1.0], [corner, !negated]),
                ] {
                    let part = read_line(&along, how, over, ends);
                    all.extend(part.unwrap_or_else(|| panic!("{what}: unread")).0);
                }
                let [x] = all.as_slice() else {
                    panic!("{what}: {all:?}");
                };
                assert!((x - root).abs() <= 1.01 * w, "{what}: {x}");
            }
        }
    }
}

/// A zero leaving the rim where it meets the edge between two cells (row PF7363, review 1241P):
/// `v (s - 1 + v / 2)`, `s = 2 u`, the rim `v = 0` and a line from the corner the cells share into the first.
/// The second cell's node square there reads no crossing, and what it may hide is left to a
/// floor's join, which this trace has none of: it stalls at the corner.
#[test]
fn a_blind_group_where_the_rim_meets_a_cells_edge_stalls_the_rim_trace() {
    let part = |k: f64| Extent2d::from_bounds(0.5 * k, 0.0, 0.5 * k + 0.5, 1.0).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let of = |u: f64| {
        let row = |u: f64| vec![0.0, 0.5 * u, u + 0.5];
        let f = Bernstein2::new(1, 2, [row(u), row(u + 1.0)].concat()).unwrap();
        Bounded { f, err: 0.0 }
    };
    let got = trace_zeros_on_rim(
        &flat_square(),
        &over,
        [(part(0.0), of(-1.0)), (part(1.0), of(0.0))],
        Length::from_mm(1e-5),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    match got {
        Err(at) => {
            assert_eq!(at.why, StallWhy::Unresolved, "{at:?}");
            assert!(at.at.distance(Point2::new(0.5, 0.0)) <= 1e-5, "{at:?}");
        }
        Ok(t) => panic!("{:?} {:?}", t.chains, t.rims),
    }
}

/// Two squares side by side on a rim, one wider: the same small value where they meet is within
/// the rounding of one's quotient and past the other's, which signs it (row PF8326). The first
/// makes it zero and says so; the second does not read it as zero, and the caller compares them.
#[test]
fn a_rims_corner_may_be_zero_to_one_square_and_signed_to_the_next() {
    // `s (t + c)` and `s (t - 1 + c)` over the unit square, the edge `s = 0`, of degree 2 in `s`.
    let square = |a: f64, b: f64, err: f64| field([[0.0, 0.0], [0.5 * a, 0.5 * b], [a, b]], err);
    let small = -1e-12;
    let coarse = square(small, 1.0, 1e-12);
    let fine = square(-1.0, small, 1e-14);
    let (_, zero) = off_rim(&coarse, 0).unwrap();
    assert_eq!(zero, [true, false]);
    assert!(zero_off_rim(&coarse, 0, false));
    assert!(!zero_off_rim(&fine, 0, true));
    assert!(off_rim(&fine, 0).is_none());
    // Where the finer square's own rounding holds it too, both read the corner as zero.
    let fine = square(-1.0, small, 1e-12);
    assert_eq!(off_rim(&fine, 0).unwrap().1, [false, true]);
    assert!(zero_off_rim(&fine, 0, true));
}

/// A rim that could be zero is proved a crossing only by the field's derivative across it (row
/// PF8460): `5e-15 + 1e-7 s + s^2`, known to `1e-14`, is zero to its rounding on `s = 0` and
/// its quotient off that edge is positive, but it is never zero, on either side of the edge.
/// With a slope of 1 for the `1e-7` it crosses zero within `4 (5e-15 + 1e-14)` of the edge.
#[test]
fn a_near_miss_along_the_rim_is_not_a_crossing() {
    let at = |a: f64, b: f64, c: f64| {
        // a + b s + c s^2 in Bernstein form, the same all along t.
        field([[a; 2], [a + 0.5 * b; 2], [a + b + c; 2]], 1e-14)
    };
    let one = field([[1.0; 2]; 3], 0.0);
    let near = at(5e-15, 1e-7, 1.0);
    let (_, h) = quotient(&near, 0).unwrap();
    assert_eq!(strict_sign(&h), Some(1), "the quotient alone allows it");
    for sign in [1.0, -1.0] {
        let near = at(sign * 5e-15, sign * 1e-7, sign);
        assert_eq!(crossing_past(&near, Some(&one), 0, 0.0), None);
        let real = at(5e-15, sign, 1.0);
        let d = crossing_past(&real, Some(&one), 0, 0.0).unwrap();
        assert!((6e-14..6.1e-14).contains(&d), "{d:e}");
        // What the exact field may differ by is held too.
        let d = crossing_past(&real, Some(&one), 0, 1e-12).unwrap();
        assert!(d > 4e-12, "{d:e}");
        // The same edge as `t = 0`.
        let d = crossing_past(&real.transpose_uv(), Some(&one), 2, 0.0).unwrap();
        assert!((6e-14..6.1e-14).contains(&d), "{d:e}");
    }
    // The far edge, `s = 1`: `(1 - s) + (1 - s)^2` is `2 - 3 s + s^2`.
    let far = at(2.0, -3.0, 1.0);
    assert!(crossing_past(&far, Some(&one), 1, 0.0).is_some());
    assert_eq!(crossing_past(&far, Some(&one), 0, 0.0), None, "2 there");
}

/// The same stop for a field that is no saddle (row PF7189): `s + s^2`, zero along the rim to
/// a rounding whose strip, `err / max |h|`, is over the bar. A split halves the quotient with
/// the side, so no part of the rim bounds a narrower strip: refused by name at the first
/// square, however deep the grid goes.
#[test]
fn a_rounding_over_the_bar_along_the_rim_is_refused_at_once() {
    let s = flat_square();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::new(10_000);
    let got = trace_zeros_on_rim(
        &s,
        &over,
        [(over, field([[0.0, 0.0], [0.5, 0.5], [2.0, 2.0]], 1e-6))],
        Length::from_mm(1e-6),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(got.why, StallWhy::AlongRim);
    assert_eq!(budget.used(), 1);
}
