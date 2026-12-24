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
            });
        }
        let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
            panic!("no unit square");
        };
        let chains = link(&ne, &arcs, &ports, &[]);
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
        });
    }
    let Some(ne) = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0) else {
        panic!("no unit square");
    };
    let chains = link(&ne, &arcs, &ports, &[]);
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
        let chains = link(&ne, pieces, &subset, &[]).unwrap();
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
            });
        }
        let chains = link(&ne, &arcs, &ports, &[]);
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
                let (ri, rj) = (root(&mut parent, i), root(&mut parent, j));
                if let Some(p) = parent.get_mut(ri.max(rj)) {
                    *p = ri.min(rj);
                }
            }
        }
    }
    let mut out = Vec::new();
    for g in 0..boxes.len() {
        if root(&mut parent, g) != g {
            continue;
        }
        out.push(
            (0..boxes.len())
                .filter(|&k| root(&mut parent, k) == g)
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
