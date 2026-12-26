// Written for solidcorex. Apache-2.0.
//! A surface of extrusion lying in a plane (row `PT64c`; research 88, `PT64c` as built):
//! the pin's `surface::surf_of_extrusion::plane_patch` in scx's shape.
//!
//! The extrusion `S(u, v) = G(u) + v E` over its extent `[u0, u1] x [v0, v1]` lies in the
//! plane, within the tolerance, when every point `G(u)` of the generator over `[u0, u1]` is
//! within `h` of the plane and `|v| |n . E| <= w` over `[v0, v1]`, with `h + w` and their
//! rounding within the tolerance. `h` is bounded on the generator's own data, so the answer
//! is certified, not sampled: a line's ends, a conic's centre and semi-diameters
//! (`|n . (o - p)| + |n . a| + |n . b|`), a NURBS curve's control points of the spans that
//! meet `[u0, u1]` (with positive weights a rational curve lies in their convex hull). The
//! pin's `certify_in_plane` bounds the same two parts on the same control points, to the
//! working precision; here the bar is the pair's tolerance, as for two planes.
//!
//! The answer is [`Intersection::Coincident`]: the extrusion's extent carried into the
//! plane's uv and cut to the plane's extent. The image of a piece `[a, b] x [v0, v1]` is
//! affine in `(u, v)` along `v` exactly (`E` is a constant vector) and along `u` when the
//! generator's piece runs along its chord: each piece is halved until its plane uv at a
//! quarter, the middle and three quarters of `u` lies within half the tolerance of the
//! chord's (the general field path's rule for its coincident squares,
//! `general::field` `overlap`, which samples the same way). Each piece's quadrilateral is
//! clipped to the plane's extent (Sutherland and Hodgman) and carried back by the inverse
//! of the piece's affine map, so the pieces are convex polygons in both uv, vertex for
//! vertex, as the closed forms' other coincident answers.
//!
//! | pin | here |
//! |---|---|
//! | `certify_in_plane`, `generator_in_plane` (control net within the working precision) | [`in_plane`]'s bound (control data within the tolerance), certified |
//! | `net_points` (the split's rounding of the control net) | not needed: the bound reads the stored control points of the spans that meet the range, not a split |
//! | the region `R = I cut to D` (monotone sweep, slab), its boundary curves, `close_ring`, `merged_corner`, vertex merges | the pieces cut to the plane's extent: the boolean takes a coincident region's boundary from its lying edges (`scx_boolean` stage 4), not from the intersection |
//! | `flat_stretches_shorter_than` (a monotone range's stretch along the sweep bounded by its two copies while shorter than the sweep) | [`flat_runs`]: a run of pieces along the sweep (no area) between pieces with area, shorter than the sweep, is on their edges and left out; longer, or at a range end, [`Closed::General`] (Open at an end, where the pin answers with the end's directrix) |
//! | `bisect`, `roots`, `chord` (the monotone sweep's breaks where `mu` passes a corner of the domain or a copy crosses a side; the line `uv + v E` cut to the domain) | not needed: each piece's parallelogram is clipped to the plane's extent exactly, so no break is searched |
//! | `plane_deviation`, `Plane::curve_deviation`, `curve_source_deviation` (the output curves' distance to the plane and to the extrusion, on their control nets) | the bound is the construction's: [`in_plane`]'s on the generator's control data, a directrix's `near` its height, drift and offset (`parallel`), [`carried`]'s `near` the ruled net's offset |
//! | ranges of the generator in the plane, `past_end`, `extended_ranges`, the point solutions beside them | Open: an extrusion only partly in the plane meets it along curves (the directrices where it leaves) as well as over a region, which [`Intersection`] cannot hold together; such a pair stays [`Closed::General`] |
//!
//! A plane across the sweep (PF543; research 88, `PF543` as built): the pin's
//! `IntersectWithPlane` branch for a planar generator whose plane is parallel to the cutting
//! one (`Perpendicular`, `Independent`), there the generator projected along `E`
//! (`create_plane_projection`), here for any NURBS generator (no planarity needed). The
//! section is the affine image `P(G)`, `P(x) = x + E (n . (p0 - x)) / (n . E)`: a NURBS
//! curve with the generator's knots and weights and `P` of its control points, exact up to
//! `P`'s rounding. It is certified on the same control points: their `v` (where each is
//! carried to) inside the sweep's extent and their plane uv inside the plane's, so the
//! curve, in their hull, is in both. A plane past the sweep by more than the tolerance
//! meets nothing ([`Intersection::Empty`]); one through the sweep's end stays
//! [`Closed::General`]. [`ruled`] takes scx's own extrude of a NURBS generator, a ruled
//! net of two rows one vector apart (within `off`), as the same extrusion: the pin's
//! `IsNurbSurfaceSurfOfExtrusion`.
//!
//! | pin | here |
//! |---|---|
//! | `IsNurbSurfaceSurfOfExtrusion` (any net whose rows are translates) | [`ruled`]: a net of degree 1 and two rows along the sweep, the rows' difference within `off` of one vector (scx's extrude makes no other extrusion net) |
//! | the plane's distance along `E` snapped to the sweep's ends within `tol` | not snapped: a plane within the tolerance of an end is [`Closed::General`], a plane past it [`Intersection::Empty`] |
//! | the projected curve's box against the plane's, then `trim_curve_to_plane_domain` | every carried control point inside the plane's extent, else [`Closed::General`] (no trim) |

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Extrusion, Generator, Plane, Surface};

use super::section::Order;
use super::{Contact, Intersection, IntersectionCurve, Overlap};

/// The relative rounding allowed each bound's terms: well above the rounding of a dot
/// product of a few terms (a few `gamma(8)`), well below any tolerance.
const REL_SLACK: f64 = 1e-12;

/// The most pieces one answer may cut the generator into; past it the pair is
/// [`Closed::General`](scx_surface::Closed::General).
const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the range, a halving may make.
const MIN_SPLIT: f64 = 1.0 / 1_048_576.0; // 2^-20

/// The coincidence of the extrusion `s` (whose definition is `e`) over `se` with `plane`
/// over `pe` within `tol` mm (module docs): `Some` answer when `s` lies in the plane over
/// `se` (coincident pieces, or [`Intersection::Empty`] when the extents do not meet);
/// `None` when it is not proved to (the general method answers).
pub(super) fn in_plane(
    s: &Surface,
    e: &Extrusion,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let (u0, u1) = (se.min().x, se.max().x);
    let (v0, v1) = (se.min().y, se.max().y);
    let along = e.along();
    let v_most = v0.abs().max(v1.abs());
    let w = v_most * n.dot(along).abs();
    let w_slack = REL_SLACK * v_most * along.length();
    let (h, h_slack) = generator_bound(&e.generator(), u0, u1, n, p0)?;
    // A NaN anywhere fails the comparison.
    let within = h + h_slack + w + w_slack <= tol;
    if !within {
        return None;
    }
    let uv = |q: Point3| {
        let d = q - p0;
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let ev = Vec2::new(along.dot(*f.x()), along.dot(*f.y()));
    // The plane uv of `G(u)` (the surface at `v = 0`, `E` added per `v` below).
    let base = |u: f64| uv(s.point(Point2::new(u, 0.0)));
    let cuts = joints(&e.generator(), u0, u1);
    let to_uv = |u: f64, v: f64| clamp(Point2::new(u, v), se);
    let out = region(&base, &cuts, [u0, u1], (ev, [v0, v1]), &to_uv, pe, tol)?;
    Some(if out.is_empty() {
        Intersection::Empty
    } else {
        Intersection::Coincident(out)
    })
}

/// The coincident pieces of the sweep `base(u) + v ev` (plane uv) over `[a, b] x [v0, v1]`
/// cut to the plane's extent `pe` (module docs): `[a, b]` cut at `cuts` and halved until the
/// plane uv at a quarter, the middle and three quarters lies within half of `tol` of the chord,
/// each piece's parallelogram clipped to `pe` and carried back to the surface's uv by
/// `to_uv(u, v)` (clamped to its extent there). A piece's parallelogram may turn either way
/// in the plane's uv (the generator running back across the sweep, a fold): its pieces
/// overlap there, each kept. Pieces that only touch `pe` (within `tol`) when none crosses
/// it; empty when none meets it. `None` past [`MAX_PIECES`] or for a flat stretch
/// [`flat_runs`] refuses.
fn region(
    base: &dyn Fn(f64) -> Point2,
    cuts: &[f64],
    [a, b]: [f64; 2],
    (ev, [v0, v1]): (Vec2, [f64; 2]),
    to_uv: &dyn Fn(f64, f64) -> Point2,
    pe: &Extent2d,
    tol: f64,
) -> Option<Vec<Overlap>> {
    let pieces = pieces(cuts, a, b, |a, b| {
        let (qa, qb) = (base(a), base(b));
        [0.25, 0.5, 0.75].into_iter().all(|t| {
            let m = a + (b - a) * t;
            let chord = qa + (qb - qa) * t;
            (base(m) - chord).length() <= 0.5 * tol
        })
    })?;
    let e3 = ev * (v1 - v0);
    let mut flat = Vec::with_capacity(pieces.len());
    for &[a, b] in &pieces {
        let e1 = base(b) - base(a);
        let det = e1.x * e3.y - e1.y * e3.x;
        if !det.is_finite() {
            return None;
        }
        flat.push(det == 0.0);
    }
    if !flat_runs(&pieces, &flat, base, e3) {
        return None;
    }
    let mut out = Vec::new();
    for slack in [0.0, tol] {
        for (&[a, b], _) in pieces.iter().zip(&flat).filter(|(_, f)| !**f) {
            let q0 = base(a) + ev * v0;
            let e1 = base(b) - base(a);
            let det = e1.x * e3.y - e1.y * e3.x;
            let quad = [q0, q0 + e1, q0 + e1 + e3, q0 + e3];
            let clipped = clip(&quad, pe, slack);
            let area = polygon_area(&clipped);
            let keep = if slack == 0.0 {
                clipped.len() >= 3 && area != 0.0
            } else {
                clipped.len() >= 2
            };
            if !keep {
                continue;
            }
            let on_b: Vec<Point2> = dedup(clipped.iter().map(|&q| clamp(q, pe)).collect());
            let on_a = on_b
                .iter()
                .map(|&q| {
                    let d = q - q0;
                    let x = (d.x * e3.y - d.y * e3.x) / det;
                    let y = (e1.x * d.y - e1.y * d.x) / det;
                    to_uv(a + (b - a) * x, v0 + (v1 - v0) * y)
                })
                .collect();
            out.push(Overlap { on_a, on_b });
        }
        if !out.is_empty() {
            return Some(out);
        }
    }
    Some(out)
}

/// Whether each maximal run of flat pieces (`flat[i]`: the piece runs along the sweep `e3`,
/// its parallelogram of no area) lies between pieces with area and spans, along the sweep,
/// less than the sweep's length `|e3|` (the pin's `flat_stretches_shorter_than`). The run's
/// image is then on the edges its neighbours share with it, the copies of its ends swept
/// over the extent, which overlap or meet along it: the region is the other pieces'. A run
/// as long as the sweep would leave a gap between those edges that the surfaces share only
/// along a line, and a run at an end of the range a line past its neighbour's edge, which
/// pieces with area cannot hold (the general method answers; Open at a range end, where the
/// pin answers with the end's directrix).
fn flat_runs(pieces: &[[f64; 2]], flat: &[bool], base: &dyn Fn(f64) -> Point2, e3: Vec2) -> bool {
    let sweep = e3.length();
    if !(sweep > 0.0 && sweep.is_finite()) {
        return false;
    }
    let along = e3 * (1.0 / sweep);
    let n = flat.len();
    let mut at = 0;
    for run in pieces
        .iter()
        .zip(flat)
        .collect::<Vec<_>>()
        .chunk_by(|x, y| x.1 == y.1)
    {
        let (start, end) = (at, at + run.len());
        at = end;
        if !run.first().is_some_and(|(_, f)| **f) {
            continue;
        }
        if start == 0 || end == n {
            return false;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &(&[a, b], _) in run {
            for u in [a, b] {
                let d = base(u).to_vec().dot(along);
                lo = lo.min(d);
                hi = hi.max(d);
            }
        }
        let short = hi - lo < sweep * (1.0 - REL_SLACK);
        if !short {
            return false;
        }
    }
    true
}

/// The section of the extrusion `e` over `se` by `plane` over `pe` where the sweep crosses
/// the plane (row `PF543`; research 88, `PF543` as built): the pin's
/// `SurfOfExtrusion::IntersectWithPlane` gives the generator carried along the extrusion
/// onto a plane square to it; here any crossing plane ([`carried`]), and a plane along the
/// sweep ([`parallel::parallel`]). A conic generator is taken as its exact rational arcs in
/// the surface's own `u` (row PF2077: an oblique extrusion of a rim arc, which no quadric
/// holds); `None` for a line generator (a plane, the planes' own case) and where neither
/// gives one.
pub(super) fn across(
    e: &Extrusion,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    // A conic generator as its exact rational arcs in the surface's own `u` (row PF2077: a
    // rim arc slid aslant, an oblique extrusion no quadric holds). A line's extrusion is a
    // plane, the planes' own case.
    let c = match e.generator() {
        Generator::Nurbs(c) => c,
        Generator::Conic { .. } => Arc::new(e.generator_nurbs()?),
        _ => return None,
    };
    let sweep = Sweep {
        generator: &c,
        along: e.along(),
        u: [se.min().x, se.max().x],
        v: [se.min().y, se.max().y],
        v_at: 0.0,
        off: 0.0,
        held: 0.0,
        read: 0.0,
        swapped: false,
        net: None,
    };
    meet(&sweep, plane, pe, tol, order)
}

/// The section of a NURBS surface that is an extrusion, by `plane` (rows `PF543`, `PF1514`): the
/// pin's `IsNurbSurfaceSurfOfExtrusion` recognises a B-spline surface whose rows along one
/// direction are translates of each other, and intersects it as the extrusion. Here the net is
/// of degree one in the sweep direction, its `k` columns `C_j` at the Greville places `g_j` (the
/// sweep knots `lo = g_0 < ... < g_{k-1} = hi`); with `E = (C_{k-1,0} - C_{0,0}) / (hi - lo)` the
/// surface is within `max |C_{j,i} - C_{0,i} - (g_j - lo) E|` of the extrusion
/// `C_0(t) + (s - lo) E` (weights along each row equal but for rounding, whose drift is
/// added; the convex hull of each span); that
/// bound and the section's rounding within `tol` give [`carried`]'s answer for the extrusion.
/// Two columns is scx's own extrude; more is a ruled net grown along its sweep
/// (`scx_surface::extend_sides`, the extended closure's NURBS rings). `None` otherwise.
pub(super) fn ruled(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    ruled_by(n, se, |sweep| meet(sweep, plane, pe, tol, order))
}

/// Where the net `n`, read as the extrusion it is ([`ruled`]), comes to a plane along its sweep
/// within `tol` on rulings the extents may keep: those rulings, whatever is there not decided.
///
/// Asked only where the net as read is within `tol` of the extrusion: farther off, what the
/// extrusion's rulings do says nothing of the net (a sheet whose far row is lifted 1 mm more than its
/// near one has its own reading 1 mm off).
pub(super) fn may_meet(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> Vec<[Point3; 2]> {
    ruled_by(n, se, |sweep| {
        (sweep.read <= tol && parallel::along(sweep, plane))
            .then(|| parallel::may_meet(sweep, plane, pe, tol))
    })
    .unwrap_or_default()
}

/// Whether the net `n` is an extrusion ([`ruled`]) along the plane: what [`ruled`] leaves open there it
/// does not prove, and no other closed form of the same rulings is asked (PF7402).
pub(super) fn is_along(n: &NurbsSurface<3>, se: &Extent2d, plane: &Plane, tol: f64) -> bool {
    ruled_by(n, se, |sweep| {
        Some(sweep.read <= tol && parallel::along(sweep, plane))
    })
    .unwrap_or(false)
}

/// `f` of the extrusion the net `n` is over `se` ([`ruled`]), `None` where it is not one.
fn ruled_by<T>(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    f: impl FnOnce(&Sweep<'_>) -> Option<T>,
) -> Option<T> {
    let (gen_axis, sweep_axis, swapped) = if n.degree(ParamAxis::V) == 1 {
        (ParamAxis::U, ParamAxis::V, false)
    } else if n.degree(ParamAxis::U) == 1 {
        (ParamAxis::V, ParamAxis::U, true)
    } else {
        return None;
    };
    let sk = n.knots(sweep_axis);
    // Degree one: the column places are the knots between the doubled ends.
    let places = sk.get(1..sk.len().checked_sub(1)?)?;
    let (lo, hi) = (*places.first()?, *places.last()?);
    if !(places.len() >= 2 && lo < hi && places.windows(2).all(|w| matches!(w, [a, b] if a < b))) {
        return None;
    }
    let (count, cols) = if swapped {
        (n.points().ncols(), n.points().nrows())
    } else {
        (n.points().nrows(), n.points().ncols())
    };
    if cols != places.len() {
        return None;
    }
    let at = |i: usize, j: usize| -> Option<([f64; 3], Option<f64>)> {
        let (r, c) = if swapped { (j, i) } else { (i, j) };
        let w = match n.weights() {
            Some(w) => Some(*w.get(r, c)?),
            None => None,
        };
        // where the net is evaluated: its stored numerators over the weight, which its control point
        // need not be to the last bit (PF6749)
        let p = match (n.weighted_points(), w) {
            (Some(net), Some(w)) => net.get(r, c)?.map(|x| x / w),
            _ => *n.points().get(r, c)?,
        };
        Some((p, w))
    };
    // The same point in intervals, from the numerators and the weight as stored: at a far overrun the
    // rounding of that division is grown with the rest (PF8537).
    let stored = |i: usize, j: usize| -> Option<[Ivl; 3]> {
        let (r, c) = if swapped { (j, i) } else { (i, j) };
        Some(match (n.weighted_points(), n.weights()) {
            (Some(net), Some(ws)) => {
                let w = Ivl::from(*ws.get(r, c)?);
                net.get(r, c)?.map(|x| Ivl::from(x).div_ulp(w))
            }
            _ => n.points().get(r, c)?.map(Ivl::from),
        })
    };
    let (first, _) = at(0, 0)?;
    let (last, _) = at(0, cols - 1)?;
    let along =
        Vec3::new(last[0] - first[0], last[1] - first[1], last[2] - first[2]) * (1.0 / (hi - lo));
    let mut bottom = Vec::with_capacity(count);
    let mut weights = n.weights().map(|_| Vec::with_capacity(count));
    let mut off = 0.0_f64;
    let mut drift = 0.0_f64;
    // The farthest gap and the largest drift, outward bounds of the net as stored.
    let (mut held, mut slid) = (0.0_f64, 0.0_f64);
    let (mut lows, mut highs) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..count {
        let (b, wb) = at(i, 0)?;
        let foot = stored(i, 0)?;
        for (j, &g) in places.iter().enumerate().skip(1) {
            let (t, wt) = at(i, j)?;
            if let (Some(wb), Some(wt)) = (wb, wt) {
                if !(wb > 0.0 && wt > 0.0) {
                    return None;
                }
                drift = drift.max((wt / wb - 1.0).abs());
                if wt.to_bits() != wb.to_bits() {
                    let part = Ivl::from(wt).div_ulp(Ivl::from(wb));
                    slid = slid.max(part.sub_ulp(Ivl::from(1.0)).mag());
                }
            }
            for ((lo, hi), (x, y)) in lows.iter_mut().zip(highs.iter_mut()).zip(t.iter().zip(b)) {
                *lo = lo.min(*x).min(y);
                *hi = hi.max(*x).max(y);
            }
            let gap = Vec3::new(t[0] - b[0], t[1] - b[1], t[2] - b[2]) - along * (g - lo);
            off = off.max(gap.length());
            let up = Ivl::from(g).sub_ulp(Ivl::from(lo));
            let ([hx, hy, hz], [fx, fy, fz]) = (stored(i, j)?, foot);
            let [x, y, z] = [(hx, fx, along.x), (hy, fy, along.y), (hz, fz, along.z)]
                .map(|(h, f, e)| h.sub_ulp(f).sub_ulp(Ivl::from(e).mul_ulp(up)).mag());
            held = held.max(norm3_upper([x, y, z]));
        }
        if let (Some(ws), Some(w)) = (weights.as_mut(), wb) {
            ws.push(w);
        }
        bottom.push(b);
    }
    // Weights along a row equal but for rounding (an extension's rows are built by arithmetic):
    // each point of the net is a convex combination of its control points, and moving the
    // weights by at most the relative `drift` moves the combination's coefficients by at most
    // `2 drift / (1 - drift)` in sum, so the point by that times the net's diameter
    // (`diam`, enclosing the translates too, which lie within `off` of the net's points).
    let (us, vs) = ([se.min().x, se.max().x], [se.min().y, se.max().y]);
    let (u, v) = if swapped { (vs, us) } else { (us, vs) };
    // Past an end of the knots the end's own piece runs on, `past` of its length at most, and is
    // no convex combination of its two columns: a row's distance from its translate, linear
    // between them, grows to `1 + 2 past` of what it is at the columns, and so does its weight's
    // from the first column's. There the unequal weights also slide the point along its row by up
    // to `2 past drift / (1 - drift)` of the net's diameter (row PF8537).
    let (head, tail) = (places.get(..2)?, places.get(places.len() - 2..)?);
    let (&[a, b], &[y, z]) = (
        <&[f64; 2]>::try_from(head).ok()?,
        <&[f64; 2]>::try_from(tail).ok()?,
    );
    let past = ((a - v[0]) / (b - a)).max((v[1] - z) / (z - y)).max(0.0) * (1.0 + REL_SLACK);
    let grown = 1.0 + 2.0 * past;
    drift *= grown;
    slid *= grown * (1.0 + REL_SLACK);
    if !(drift <= 1e-9 && slid <= 2e-9 && held.is_finite() && past.is_finite()) {
        return None;
    }
    let ([l0, l1, l2], [h0, h1, h2]) = (lows, highs);
    let diam = Vec3::new(h0 - l0, h1 - l1, h2 - l2).length() + off;
    let share = |drift: f64| 2.0 * drift / (1.0 - drift) * diam * (1.0 + 3.0 * past);
    off = grown * off + share(drift);
    let read = off;
    // The same of the net as stored: every decision reads this one. What it has over the figure read
    // in doubles is a rounding of the net's points where the sweep is asked near its knots, and is no
    // distance to state on its own; grown past that it is the net's as any other.
    let held = (grown * held + share(slid)) * (1.0 + REL_SLACK);
    let size = [l0, l1, l2, h0, h1, h2]
        .map(f64::abs)
        .into_iter()
        .fold(0.0, f64::max);
    if held - off > 32.0 * f64::EPSILON * size {
        off = held;
    }
    // The first row from the same numerators, which `w P` taken again need not give.
    let knots = n.knot_vector(gen_axis).clone();
    let c = match (weights, n.weighted_points()) {
        (Some(weights), Some(net)) => {
            let row = |i: usize| {
                if swapped {
                    net.get(0, i)
                } else {
                    net.get(i, 0)
                }
            };
            let row = (0..count).map(|i| row(i).copied()).collect::<Option<_>>()?;
            NurbsCurve::from_homogeneous(knots, row, weights).ok()?
        }
        _ => NurbsCurve::new(knots, bottom, None).ok()?,
    };
    let sweep = Sweep {
        generator: &c,
        along,
        u,
        v: v.map(|v| v - lo),
        v_at: lo,
        off,
        held: held.max(off),
        read,
        swapped,
        net: Some(n),
    };
    f(&sweep)
}

/// A NURBS generator swept along a vector: `S = G(u) + v along` over `u` and `v`, within
/// `off` of the surface asked; `swapped` when the surface's own parameters are `(v, u)`
/// (its natural normal then `along x G'`).
struct Sweep<'a> {
    generator: &'a NurbsCurve<3>,
    along: Vec3,
    u: [f64; 2],
    v: [f64; 2],
    /// The surface's own sweep parameter at `v = 0`.
    v_at: f64,
    off: f64,
    /// `off` with the rounding it was read by, an outward bound of the surface as stored: what a
    /// decision reads, where `off` is what an answer states.
    held: f64,
    /// `off` as read in doubles alone. A net this calls an extrusion and `held` does not is one
    /// for no closed form, and proved apart from nothing.
    read: f64,
    swapped: bool,
    /// The net the sweep was read from.
    net: Option<&'a NurbsSurface<3>>,
}

/// The section of `sweep` by `plane` over `pe`: [`parallel::parallel`] where the sweep runs
/// along the plane, else [`carried`] (where it crosses).
fn meet(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    if parallel::along(sweep, plane) {
        parallel::parallel(sweep, plane, pe, tol, order)
    } else {
        carried(sweep, plane, pe, tol, order)
    }
}

/// The section of `sweep` by `plane` over `pe` where the sweep crosses the plane: the point
/// of the line `G(u) + v E` on the plane is `P(G(u))`, with `P(x) = x + E (n . (p0 - x)) /
/// (n . E)` affine, so the section is the generator with each control point carried by `P`
/// (an affine map keeps a NURBS curve's weights and knots), exact to the rounding of `P`.
/// The curve runs along `u` where `n_s x n_plane` does (`n_s = G' x E`:
/// `(G' x E) x n = -(n . E) P'(G')`), so `order` (and a swapped surface) picks it or its
/// reversal.
///
/// `Some` answer when the control points of the spans that meet `u` (the curve lies in their
/// hull, positive weights) carry to heights inside `v` and to plane points inside `pe` (the
/// whole piece), or all to heights more than `tol` from the sweep (`Empty`); `None`
/// otherwise: a section cut by the extents' sides stays general (Open).
fn carried(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let c = sweep.generator;
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let along = sweep.along;
    let ne = n.dot(along);
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let dom = c.domain();
    if !(ne.is_finite() && ne != 0.0 && dom.min() <= u0 && u1 <= dom.max() && u0 < u1) {
        return None;
    }
    let carry = |q: Point3| -> (Point3, f64) {
        let v = n.dot(p0 - q) / ne;
        (q + along * v, v)
    };
    let p = c.degree();
    let knots = c.knots();
    let weights = c.weights();
    let mut pts = Vec::with_capacity(c.points().len());
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut in_plane_extent = true;
    let mut slack = 0.0_f64;
    // How far a written point may be from its own ruling: one product and one sum of each
    // coordinate, whatever the height itself was rounded by.
    let mut ruling = 0.0_f64;
    for (i, q) in c.points().iter().enumerate() {
        let q = Point3::new(q[0], q[1], q[2]);
        let (on, v) = carry(q);
        if !(on.is_finite() && v.is_finite()) {
            return None;
        }
        pts.push([on.x, on.y, on.z]);
        ruling = ruling.max(8.0 * f64::EPSILON * (q.to_vec().length() + on.to_vec().length()));
        // The basis function `N_i` lives on `[t_i, t_(i+p+1)]`.
        let (lo, hi) = (*knots.get(i)?, *knots.get(i + p + 1)?);
        if hi <= u0 || lo >= u1 {
            continue;
        }
        if let Some(w) = weights {
            let w = *w.get(i)?;
            if !(w > 0.0 && w.is_finite()) {
                return None;
            }
        }
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);
        // `P`'s rounding: a few units of the last place of each term, carried by `E / ne`.
        let d = q - p0;
        slack = slack.max(
            REL_SLACK
                * (d.length() + q.to_vec().length() + p0.to_vec().length())
                * (1.0 + along.length() / ne.abs()),
        );
        let w = on - p0;
        in_plane_extent &= pe.contains_point(Point2::new(w.dot(*f.x()), w.dot(*f.y())), 0.0);
    }
    // Every point of the sweep is `|ne| |v - v*(u)|` from the plane, the surface as stored within
    // `held` of it, and the heights read to `slack`.
    let away = ne.abs() * (v_lo - v1).max(v0 - v_hi);
    if away > tol + sweep.held + slack {
        return Some(Intersection::Empty);
    }
    if !(slack + sweep.held <= tol && v0 <= v_lo && v_hi <= v1 && in_plane_extent) {
        return None;
    }
    // How far closing the curve moves it.
    let mut closed = 0.0_f64;
    let mut weights = weights.map(<[f64]>::to_vec);
    if closes(c, [u0, u1], slack) {
        // A generator that closes on itself to `P`'s rounding (a net round a whole turn whose
        // seam columns are a few ulps apart, with no period recorded), asked over its whole
        // domain: its section is closed. Its last control point is made its first, within
        // the `slack` the answer already carries, so the section closes to the bit as the
        // closed forms' whole conics do, and is read as closed (PF1735: else its two ends
        // were one cut and the whole loop a stub).
        let at = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
        if let Some([first, .., last]) = weights.as_deref_mut() {
            // The last point's share of the curve changes by no more than its weight does, in
            // parts of it, and moves the curve by that much of the points' spread.
            let part = (*last - *first).abs() / last.min(*first);
            let from = pts.last().map(at)?;
            let spread = (pts.iter().map(|p| at(p).distance(from))).fold(0.0, f64::max);
            closed += 2.0 * part * spread;
            *last = *first;
        }
        if let [first, .., last] = pts.as_mut_slice() {
            closed += at(first).distance(at(last));
            *last = *first;
        }
    }
    let curve = NurbsCurve::new(KnotVector::new(p, knots.to_vec()).ok()?, pts, weights).ok()?;
    // Both curves are evaluated from their stored numerators over the weights, and a product may
    // lose what its point holds (a weight near the least double): what that moves either.
    let read = evaluated(&curve);
    let stored = apart(&read, curve.points()).max(apart(&evaluated(c), c.points()));
    // What the curve as written is proved within, of the two walls and of their crossing: nothing
    // to state where the surface is the sweep and the curve its projection to a rounding, exact as
    // every closed form's. The curve lies in the hull of its points as evaluated, so it is no
    // farther from the plane than they are, and it is one curve of the sweep's moved by no more
    // than they are off their rulings.
    let (near, walls) = if sweep.off > 0.0 || closed > 0.0 || stored > ruling {
        let side = sweep.held + ruling + closed + stored;
        let flat = read.iter().fold(0.0_f64, |most, &p| {
            let long = p.to_vec().length() + p0.to_vec().length();
            most.max(n.dot(p - p0).abs() + 8.0 * f64::EPSILON * long)
        });
        let walls = side.max(flat) * (1.0 + REL_SLACK);
        if !read.iter().all(|p| p.is_finite()) || walls.is_nan() || walls > tol {
            return None;
        }
        (
            crossing_shift(side + flat, along.length(), ne)?,
            Some(walls),
        )
    } else {
        (0.0, None)
    };
    let forward = match order {
        Order::PlaneSecond => ne < 0.0,
        Order::PlaneFirst => ne > 0.0,
    } != sweep.swapped;
    let (curve, span) = if forward {
        (curve, Extent1d::new(u0, u1)?)
    } else {
        (curve.reversed(), Extent1d::new(-u1, -u0)?)
    };
    Some(Intersection::pieces(
        vec![IntersectionCurve {
            // The curve is on the swept generator (to `P`'s rounding, as every closed
            // form's), the surface asked within `off` of that sweep: the pin's
            // `curve_source_deviation`, zero for an extrusion's own sweep. The surface's own
            // section is farther from it than that where the plane leans (PF8537).
            near: Length::from_mm(near),
            on_surfaces: walls.map(Length::from_mm),
            ..IntersectionCurve::new(Curve::Nurbs(Arc::new(curve)), span, Contact::Transversal)
        }],
        Vec::new(),
    ))
}

/// The control points `c` is evaluated from: its stored numerators over its weights, which its
/// control points need not be (PF6749).
fn evaluated(c: &NurbsCurve<3>) -> Vec<Point3> {
    let at = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    match (c.weighted_points(), c.weights()) {
        (Some(q), Some(w)) => q.iter().zip(w).map(|(q, w)| at(q.map(|x| x / w))).collect(),
        _ => c.points().iter().map(|&p| at(p)).collect(),
    }
}

/// The farthest of `read` from its own of `points`.
fn apart(read: &[Point3], points: &[[f64; 3]]) -> f64 {
    (read.iter().zip(points))
        .map(|(q, p)| q.distance(Point3::new(p[0], p[1], p[2])))
        .fold(0.0, f64::max)
}

/// How far the crossing of a surface and a plane may stand from a curve, at most (row PF8537). The
/// surface is within some `a` of a sweep along `E` (`long` its length, `n . E = ne`), the curve
/// within `b` of the sweep, ruling for ruling, and within `d` of the plane; `off` is `a + b + d`.
/// The surface's point on a ruling is the curve's moved by `w`, `|w| <= a + b`, and by the step
/// along `E` that puts it on the plane: `w - E (n . w) / ne`, an oblique projection of `w`, whose
/// norm is `|E| / |ne|`, and `d |E| / |ne|` more. So it is `off` over the cosine of the plane's
/// lean, twice `off` at 60 degrees. Rounded outward; `None` where the plane is along the sweep to
/// rounding, or the figure is past the doubles.
fn crossing_shift(off: f64, long: f64, ne: f64) -> Option<f64> {
    let least = ne.abs() - REL_SLACK * long;
    let far = off * long / least * (1.0 + REL_SLACK);
    (least > 0.0 && far.is_finite()).then_some(far)
}

/// Whether the generator `c`, asked over `[u0, u1]`, is a closed curve to `slack`: the span
/// is its whole domain, its knots clamped at both ends (its ends are its first and last
/// control points), those two points within `slack` of each other, and their weights one to
/// the same relative rounding.
fn closes(c: &NurbsCurve<3>, [u0, u1]: [f64; 2], slack: f64) -> bool {
    let dom = c.domain();
    let p = c.degree();
    let k = c.knots();
    let clamped = |ends: &[f64]| ends.windows(2).all(|w| w.first() == w.last());
    let (Some(head), Some(tail)) = (k.get(..=p), k.get(k.len().saturating_sub(p + 1)..)) else {
        return false;
    };
    let (Some(a), Some(b)) = (c.points().first(), c.points().last()) else {
        return false;
    };
    let gap = Point3::new(a[0], a[1], a[2]).distance(Point3::new(b[0], b[1], b[2]));
    let weights_one = c.weights().is_none_or(|w| match (w.first(), w.last()) {
        (Some(x), Some(y)) => (x - y).abs() <= REL_SLACK * x.abs().max(y.abs()),
        _ => false,
    });
    u0 == dom.min()
        && u1 == dom.max()
        && clamped(head)
        && clamped(tail)
        && gap <= slack
        && weights_one
}

/// A bound `h` of `|n . (G(u) - p0)|` over `[u0, u1]` and the rounding of its terms; `None`
/// for data that is not finite or a weight that is not positive.
fn generator_bound(g: &Generator, u0: f64, u1: f64, n: Vec3, p0: Point3) -> Option<(f64, f64)> {
    let at = |q: Point3| -> (f64, f64) {
        let d = q - p0;
        (
            n.dot(d).abs(),
            REL_SLACK * (d.length() + q.to_vec().length() + p0.to_vec().length()),
        )
    };
    let (h, slack) = match g {
        Generator::Line { origin, direction } => {
            let (ha, sa) = at(*origin + *direction * u0);
            let (hb, sb) = at(*origin + *direction * u1);
            (ha.max(hb), sa.max(sb))
        }
        // `o + a c + b s` with `|c|, |s| <= 1` over every angle.
        Generator::Conic { origin, a, b } => {
            let (ho, so) = at(*origin);
            (
                ho + n.dot(*a).abs() + n.dot(*b).abs(),
                so + REL_SLACK * (a.length() + b.length()),
            )
        }
        Generator::Nurbs(c) => {
            let p = c.degree();
            let knots = c.knots();
            let weights = c.weights();
            let mut h = 0.0_f64;
            let mut slack = 0.0_f64;
            for (i, q) in c.points().iter().enumerate() {
                // The basis function `N_i` lives on `[t_i, t_(i+p+1)]`.
                let (lo, hi) = (knots.get(i)?, knots.get(i + p + 1)?);
                if *hi < u0 || *lo > u1 {
                    continue;
                }
                if let Some(w) = weights {
                    let w = *w.get(i)?;
                    if !(w > 0.0 && w.is_finite()) {
                        return None;
                    }
                }
                let (hq, sq) = at(Point3::new(q[0], q[1], q[2]));
                h = h.max(hq);
                slack = slack.max(sq);
            }
            (h, slack)
        }
        _ => return None,
    };
    (h.is_finite() && slack.is_finite()).then_some((h, slack))
}

/// The generator's own joints strictly inside `[u0, u1]`: a NURBS curve's knots, a conic's
/// quarter arcs; none for a line.
fn joints(g: &Generator, u0: f64, u1: f64) -> Vec<f64> {
    let mut cuts = Vec::new();
    match g {
        Generator::Nurbs(c) => cuts.extend(c.knots().iter().copied().filter(|&k| k > u0 && k < u1)),
        Generator::Conic { .. } => {
            let mut k = (u0 * 4.0).floor() + 1.0;
            while k / 4.0 < u1 {
                cuts.push(k / 4.0);
                k += 1.0;
            }
        }
        _ => {}
    }
    cuts
}

/// The pieces `[a, b]` of `[u0, u1]`: cut at `joints` (those strictly inside) and halved
/// until `flat(a, b)` holds; `None` past [`MAX_PIECES`] or [`MIN_SPLIT`].
fn pieces(
    joints: &[f64],
    u0: f64,
    u1: f64,
    flat: impl Fn(f64, f64) -> bool,
) -> Option<Vec<[f64; 2]>> {
    let mut cuts = vec![u0];
    cuts.extend(joints.iter().copied().filter(|&k| k > u0 && k < u1));
    cuts.push(u1);
    cuts.dedup();
    let narrowest = (u1 - u0) * MIN_SPLIT;
    let mut todo: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .rev()
        .map(|(&a, &b)| [a, b])
        .collect();
    let mut out = Vec::new();
    while let Some([a, b]) = todo.pop() {
        if out.len() + todo.len() >= MAX_PIECES {
            return None;
        }
        if flat(a, b) {
            out.push([a, b]);
            continue;
        }
        if b - a <= narrowest {
            return None;
        }
        let m = 0.5 * (a + b);
        todo.push([m, b]);
        todo.push([a, m]);
    }
    Some(out)
}

/// The convex polygon `poly` cut to the rectangle `e` grown by `slack`.
fn clip(poly: &[Point2], e: &Extent2d, slack: f64) -> Vec<Point2> {
    let (lo, hi) = (e.min(), e.max());
    let mut poly = poly.to_vec();
    for (on_y, bound, sign) in [
        (false, lo.x - slack, -1.0),
        (false, hi.x + slack, 1.0),
        (true, lo.y - slack, -1.0),
        (true, hi.y + slack, 1.0),
    ] {
        let side = |p: Point2| sign * (if on_y { p.y } else { p.x } - bound);
        poly = half(&poly, side);
        if poly.is_empty() {
            break;
        }
    }
    poly
}

/// The convex polygon `poly` cut to `side(p) <= 0`.
fn half(poly: &[Point2], side: impl Fn(Point2) -> f64) -> Vec<Point2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (&p, &q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (fp, fq) = (side(p), side(q));
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(p + (q - p) * t);
        }
    }
    out
}

/// The signed area of a polygon (shoelace).
fn polygon_area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

fn clamp(p: Point2, e: &Extent2d) -> Point2 {
    let (lo, hi) = (e.min(), e.max());
    Point2::new(p.x.clamp(lo.x, hi.x), p.y.clamp(lo.y, hi.y))
}

/// `poly` without a vertex equal to the one before it (round the turn).
fn dedup(mut poly: Vec<Point2>) -> Vec<Point2> {
    poly.dedup();
    while poly.len() > 1 && poly.first() == poly.last() {
        poly.pop();
    }
    poly
}

pub(super) mod near;
pub(super) mod parallel;

#[cfg(test)]
mod tests;
