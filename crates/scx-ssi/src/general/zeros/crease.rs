// Written for solidcorex. Apache-2.0.
//! A fold along a crease between cells (PF1935): where the surface is only C0 across a
//! cell side (a knot line with a kink in the net, as a thread flank's arcs joined with a
//! small turn), the field `g` on the two sides of that line is not one polynomial's two
//! restrictions but two, and their zeros on the line need not meet. Where one side's
//! crossing and the other's lie apart on the line, with nothing between, and the two
//! sides' fields are of strictly opposite signs between them, the normal turns through the
//! plane normal to the sight across the crease along that stretch: the stretch of the line
//! is itself part of the zero set (a fold), and the curve runs from one side's crossing
//! along the line to the other's.
//!
//! [`link`](super::link) matches crossings across a side only within their slack; a fold
//! longer than that left both ends loose and the trace refused. The fold is an arc of its
//! own between the two ports, added before linking, so the chain passes through it.
//!
//! On a surface smooth across the side the two fields are one sign times each other (the
//! normal is one direction scaled), so the sign test never holds there: a fold arc is only
//! made where the crease is real, proved by the fields' values past their rounding.

use std::collections::BTreeMap;

use scx_algo::bernstein::Bounded;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;

use super::{
    ArcOut, MAX_LEVEL, Port, PortKey, RIM_ULPS, at_first, at_second, casteljau_err, chord_net,
    eval1, lerp,
};

/// The fold arcs between ports that `link` would leave loose (module docs): the cells
/// `uvs` with their fields `fields` (by `PortKey::cell`), the traced `arcs` and their
/// `ports`, within the trace's `over` and tolerance `tol` (each chord's sag from the surface
/// at most half of it).
pub(super) fn folds(
    over: &Extent2d,
    uvs: &[Extent2d],
    fields: &[Bounded],
    arcs: &[ArcOut],
    ports: &BTreeMap<PortKey, Port>,
    tol: f64,
) -> Vec<ArcOut> {
    let at = |x: f64, b: f64| (x - b).abs() <= RIM_ULPS * f64::EPSILON * b.abs().max(1.0);
    let on_rim = |p: Point2| {
        at(p.x, over.x_min())
            || at(p.x, over.x_max())
            || at(p.y, over.y_min())
            || at(p.y, over.y_max())
    };
    let outer = |k: &PortKey| k.line == 0 || k.line == 1_u64 << MAX_LEVEL;
    // Each port's arc end: its vertex bound and the arc's second-partial bound.
    let mut seen: BTreeMap<PortKey, (usize, f64, f64)> = BTreeMap::new();
    for a in arcs {
        let ends = [a.verts.first(), a.verts.last()];
        for (k, v) in a.ports.iter().zip(ends) {
            let e = seen.entry(*k).or_insert((0, 0.0, 0.0));
            e.0 += 1;
            e.1 = e.1.max(v.map_or(f64::INFINITY, |v| v.1));
            e.2 = e.2.max(a.d2);
        }
    }
    // A port's line coordinate and its place along the line.
    let split = |k: &PortKey, p: Point2| if k.horizontal { (p.y, p.x) } else { (p.x, p.y) };
    // The ports one arc ends at on a cell's outer edge, as `link` takes them.
    let ends: Vec<(PortKey, Port, f64, f64)> = ports
        .iter()
        .filter(|(k, _)| outer(k))
        .filter_map(|(k, port)| match seen.get(k) {
            Some(&(1, e, d2)) => Some((*k, *port, e, d2)),
            _ => None,
        })
        .collect();
    // An end on the rim, or one `link` matches by place (another cell's end within the
    // slack of either), is not a fold's.
    let near = |i: usize| {
        ends.get(i).is_none_or(|(ki, (pi, si, _), _, _)| {
            on_rim(*pi)
                || ends.iter().any(|(kj, (pj, sj, _), _, _)| {
                    kj.cell != ki.cell && (pi.x - pj.x).abs() + (pi.y - pj.y).abs() <= si.max(*sj)
                })
        })
    };
    let mut taken = vec![false; ends.len()];
    let mut out = Vec::new();
    for i in 0..ends.len() {
        let Some(&(ki, (pi, _, _), ei, di)) = ends.get(i) else {
            continue;
        };
        if taken.get(i) == Some(&true) || near(i) {
            continue;
        }
        let (ci, ai) = split(&ki, pi);
        let mut found = Vec::new();
        for (j, &(kj, (pj, _, _), _, _)) in ends.iter().enumerate() {
            if kj.cell == ki.cell || kj.horizontal != ki.horizontal || taken.get(j) == Some(&true) {
                continue;
            }
            let (cj, aj) = split(&kj, pj);
            if !at(ci, cj) || near(j) {
                continue;
            }
            let (lo, hi) = (ai.min(aj), ai.max(aj));
            // Nothing between on the line: every crossing of either side there is a port.
            let between = ports.iter().any(|(k, (p, _, _))| {
                let (c, a) = split(k, *p);
                k.horizontal == ki.horizontal && at(c, ci) && lo < a && a < hi
            });
            if between {
                continue;
            }
            if opposite(uvs, fields, &ki, &kj, lo, hi) {
                found.push(j);
            }
        }
        let [j] = found.as_slice() else {
            continue;
        };
        let Some(&(kj, (pj, _, _), ej, dj)) = ends.get(*j) else {
            continue;
        };
        let d2 = di.max(dj);
        // Steps along the line, each chord's sag within half the tolerance.
        let whole = chord_net(pi, pj, d2);
        let half = 0.5 * tol;
        let steps = if whole <= half {
            1
        } else {
            // The sag goes with the square of the step.
            let n = (whole / half).sqrt().ceil();
            if !n.is_finite() || n > f64::from(1_u32 << 16) {
                continue;
            }
            n as usize
        };
        let Some(cell) = Extent2d::from_bounds(
            pi.x.min(pj.x),
            pi.y.min(pj.y),
            pi.x.max(pj.x),
            pi.y.max(pj.y),
        ) else {
            continue;
        };
        let mut verts = Vec::with_capacity(steps + 1);
        verts.push((pi, ei));
        let (_, aj) = split(&kj, pj);
        for k in 1..steps {
            let a = lerp(ai, aj, k as f64 / steps as f64);
            // On the line exactly: its coordinate is the port's own.
            let p = if ki.horizontal {
                Point2::new(a, ci)
            } else {
                Point2::new(ci, a)
            };
            verts.push((p, 0.0));
        }
        verts.push((pj, ej));
        let sag = verts
            .windows(2)
            .map(|w| match w {
                [a, b] => chord_net(a.0, b.0, d2),
                _ => 0.0,
            })
            .fold(0.0, f64::max);
        out.push(ArcOut {
            verts,
            ports: [ki, kj],
            sag,
            net: sag,
            d2,
            // `d2` is read for the stretch of the line between the ports.
            cell,
        });
        for x in [i, *j] {
            if let Some(t) = taken.get_mut(x) {
                *t = true;
            }
        }
    }
    out
}

/// Whether the cells of `ki` and `kj` lie on the two sides of their common line, both
/// over the stretch `[lo, hi]` along it, with fields of strictly opposite signs (past their
/// rounding) at its middle.
fn opposite(
    uvs: &[Extent2d],
    fields: &[Bounded],
    ki: &PortKey,
    kj: &PortKey,
    lo: f64,
    hi: f64,
) -> bool {
    let sign = |k: &PortKey| -> Option<(i8, bool)> {
        let uv = uvs.get(k.cell)?;
        let g = fields.get(k.cell)?;
        let (a0, a1) = if k.horizontal {
            (uv.x_min(), uv.x_max())
        } else {
            (uv.y_min(), uv.y_max())
        };
        if !(a0 <= lo && hi <= a1 && a1 > a0) {
            return None;
        }
        let m = 0.5 * (lo + hi);
        let local = (m - a0) / (a1 - a0);
        let side = k.line as f64 / (1_u64 << MAX_LEVEL) as f64;
        let line = if k.horizontal {
            at_second(&g.f, side)
        } else {
            at_first(&g.f, side)
        };
        let x = eval1(&line, local);
        let (du, dv) = g.f.degrees();
        let err = casteljau_err(g, 2 * (du + dv));
        let s = if x > err {
            1
        } else if x < -err {
            -1
        } else {
            return None;
        };
        // The high side of the cell (`line` at 1) faces the other cell's low side.
        Some((s, k.line != 0))
    };
    match (sign(ki), sign(kj)) {
        (Some((si, hi_i)), Some((sj, hi_j))) => si == -sj && hi_i != hi_j,
        _ => false,
    }
}
