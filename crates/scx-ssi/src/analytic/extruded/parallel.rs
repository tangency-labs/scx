// Written for solidcorex. Apache-2.0.
//! A plane along the sweep (row `PT64c`, the pin's `IntersectWithPlane` sweep-parallel
//! branch with `plane_patch`; research 88, surface port slice 18 as built): the sweep `E` is
//! square to the plane's normal `n`, so the height of `S(u, v) = G(u) + v E` over the plane is
//! the generator's height `f(u) = n . (G(u) - p0)` plus `v (n . E)`, which the extent keeps
//! within `w = max |v| |n . E|` (the drift). Where the generator meets the plane the surface
//! meets it along the line `G(t) + v E` (a directrix); where a stretch of the generator lies
//! in the plane the surfaces coincide over that stretch swept along `E`.
//!
//! The generator's zeros over its range are the certified search's
//! ([`Curve::property_zeros`] for [`Property::Plane`], to `room = tol - w - off`, the
//! tolerance less the drift and the ruled net's offset): a [`Zero::At`] is a proved
//! crossing, a [`Zero::Near`] a zero not ruled out (a touch), a [`Zero::Along`] a stretch
//! enclosed within `room` of the plane. A stretch of a NURBS generator in the plane is whole
//! spans (a polynomial or rational span in a plane over an interval is in it everywhere), so
//! the ranges are the whole spans inside an `Along` stretch whose own Bézier points are within
//! `room` ([`lying`], the in-plane answer's bound); an `Along` stretch holding none is a
//! touch, at its extreme height ([`Fine::turns`]), or, with places on both
//! sides of the plane, each of its crossings ([`Heights::met`]): a dip past the plane and back
//! within the tolerance is its two crossings, never one contact, as a trim of either face may
//! part them and no trim is seen here (PF6749).
//!
//! A crossing or a contact is left out only where another is proved to stand for it: every
//! height that decides so is an enclosure, the generator is proved to rise or fall between the
//! places it is read at, and one point stands for a stretch only where that is proved no longer
//! than the tolerance ([`one_place`]). Two rulings a hair apart may be cut quite differently by an
//! extent whose side leans little to them, so what stands for another is the ruling as the
//! extents cut it, never the point on the generator ([`Heights::stands`]). Where that is not
//! proved the answer keeps the contact, or the pair is the general method's. Past a range's end the
//! stretch may run on while the generator stays within `room`: no farther than a departure
//! at the tangent angle (2 degrees) would, `room / sin 2deg`, or any length where the
//! generator is proved on one side of the plane past it ([`Heights::ends`],
//! PF7486, PF12662: the range ends at its knot, however slowly the generator leaves), else the pair
//! is the general method's. Each range is the coincident
//! pieces of the range swept over the extent and cut to the plane's (the in-plane answer's
//! [`region`]); each point is the directrix cut to the plane's extent and the sweep's, a
//! point where that is no longer than the tolerance and the point is within it of all the line
//! answers for (else the pair is the general method's). A directrix along a side of the plane's
//! extent and within the tolerance of it is on that side (kept, cut exactly along it).
//!
//! | pin | here |
//! |---|---|
//! | the solver's ranges, `extended_ranges` and `past_end` (a span certified in the plane at the working precision, the departure past it certified by a Bernstein bound, else declined) | the search's `Along` stretches, cut to the whole spans whose control points are within `room` (the in-plane answer's bar, the tolerance, where the pin's is the working precision); the stretch past a range end no longer than `room / sin 2deg` (a departure steeper than the tangent angle), or proved on one side of the plane ([`Heights::ends`]), else declined: the departure certificate, and the departure zone's point solutions are inside the stretch |
//! | `range_piece`, `monotone_region`, `slab_region`, `close_ring`, `merged_corner`, `directrix`, `segment` (the region's boundary curves, from the monotone sweep's copies and sides or the slab's cut polygon, vertices merged within their bounds) | [`region`]'s pieces: each a convex polygon in both uv, the boolean taking a coincident region's boundary from its lying edges, but for a range's end at a crease inside the sweep's extent, where no edge lies: its directrix is a curve of the answer, as the pin's `RegionBoundary` (PF1075); the polygons' sides at the range ends are the end directrices cut to the extents exactly, the sides along `u` the copies at `v0` and `v1`, so the boundary is the pin's without a merge. A folded range (no monotone `mu`) is its pieces, overlapping where it folds, where the pin needs the slab's certificate |
//! | a point solution whose directrix `mu` lies within a region's `[alpha, beta]` declines | the same: a directrix met by a range (the search for `mu (G - G(t)) = 0` over it, to the tolerance) declines (Open: the region would hold a crossing curve) |
//! | `create_directrix_from_point` trimmed by `trim_plane_line_to_plane_domain`, `length < tol` made a degenerate (touching) line | the line `G(t) + v E` cut to the plane's extent and to `[v0, v1]` (both exact); no longer than the tolerance: an [`IntersectionPoint`] |
//! | tangent when the generator's unit tangent is square to `n` within 2 degrees (and its speed above the scaled zero) | the same rule |
//! | close tangent hits and a closed generator's seam hits deduplicated, the smaller solution value kept | crossings in a row at the plane to rounding, proved one place, are one where the generator is proved on opposite sides about them ([`Heights::each_crossing`]; a closed generator's first and last through its seam too), however near others are each kept; a contact goes where a kept line stands for its whole ruling. The line's gap holds how far the others are from it |
//! | the curve types `Crossing`, `Tangent`, `Touching`, `RegionBoundary` in one list | [`Intersection::Mixed`] when a stretch lies in the plane and another meets it, else [`Intersection::Coincident`] or [`Intersection::Pieces`] |
//!
//! [`Intersection::Empty`] needs the generator's control points (of the spans meeting the
//! range, positive weights) all on one side of the plane, more than `tol + w + off` from it;
//! without zeros otherwise the pair stays [`Closed::General`](scx_surface::Closed::General).

use std::sync::Arc;

use scx_curve::{Curve, Line, Property, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::whole_pieces::WholePieces;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::bezier::{Hb, spans};
use scx_surface::Plane;
use scx_surface::parting::{self, height, point, rounding};

use super::super::section::Order;
use super::super::{Contact, Intersection, IntersectionCurve, IntersectionPoint};
use super::{REL_SLACK, Sweep, region};
use crate::analytic::TANGENT_SINE;
use crate::one_place;
use fine::Fine;

/// The pieces the searches of one answer may look at (the pin's `PIECE_BUDGET`, the share
/// of its patch's searches).
const PIECE_BUDGET: u64 = 4000;

/// Whether the sweep runs along the plane: `E` square to `n` within `EFF_ZERO_SQRT` (the
/// pin's `sweep_parallel_to_plane`, `is_perpendicular_to` with that angle).
pub(super) fn along(sweep: &Sweep<'_>, plane: &Plane) -> bool {
    let e = sweep.along;
    let ne = plane.frame().z().dot(e);
    ne.abs() <= EFF_ZERO_SQRT * e.length()
}

/// The section of `sweep` by `plane` over `pe` where the sweep runs along the plane (module
/// docs): `Some` answer, or `None` where no rule above proves one (the general method).
pub(super) fn parallel(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let c = sweep.generator;
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let normal = n.normalized()?;
    let along = sweep.along;
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let dom = c.domain();
    if !(dom.min() <= u0
        && u1 <= dom.max()
        && u0 < u1
        && v0 < v1
        && v0.is_finite()
        && v1.is_finite())
    {
        return None;
    }
    let v_most = v0.abs().max(v1.abs());
    let w = v_most * n.dot(along).abs() + REL_SLACK * v_most * along.length();
    let room = tol - w - sweep.held;
    // (a NaN fails the comparison)
    // The search reads the generator alone: what it leaves out is `room` off the plane there, so off it
    // on all of a ruling only where the drift is less.
    let roomy = room > w + sweep.held;
    if !roomy {
        return None;
    }
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let range = Extent1d::new(u0, u1)?;
    let mut budget = Budget::new(PIECE_BUDGET);
    let stop = Stop::new();
    let mut zeros = curve
        .property_zeros(
            range,
            Property::Plane { origin: p0, normal },
            room,
            &mut budget,
            &stop,
        )
        .ok()?;
    let at = Heights {
        sweep,
        curve: &curve,
        plane,
        pe,
        tol,
        room,
        drift: w + sweep.held,
        loose: loose(sweep.generator),
        lean: lean(sweep, n),
        climb: climb(sweep, n),
        fine: None,
    };
    if zeros.is_empty() && apart(sweep, n, p0, tol + w + sweep.held) {
        return Some(Intersection::Empty);
    }
    let close = at.close([u0, u1]);
    if zeros.is_empty() && close.is_empty() {
        return Some(Intersection::Empty);
    }

    let pieces = WholePieces::new(c);
    // Every run of whole spans, carried on to the side of the plane's face, where one is.
    let whole_spans = lying(sweep, &pieces, (n, p0), room, [u0, u1])?;
    let onward = if whole_spans.is_empty() {
        None
    } else {
        onward::Onward::new(sweep, at.closed(), (plane, pe), room)
    };
    let carried = onward.and_then(|on| on.carried(&whole_spans));
    let strips_in = |over: [f64; 2]| match &carried {
        Some(all) => Some(
            (all.iter().copied())
                .filter(|r| r[0] < over[1] && over[0] < r[1])
                .collect(),
        ),
        None => lying(sweep, &pieces, (n, p0), room, over),
    };

    // Whole spans within the tolerance that stay a hair to one side of the plane have no zero for
    // the search to answer, and are in it all the same: no one ruling, the nearest, stands for them
    // (PF9176: a tool's flat side 8e-10 beside the block's, whose nearest ruling was past the block's
    // face, read as nothing met).
    let (mut flat, mut beside) = (Vec::new(), Vec::new());
    let mut whole: Vec<[f64; 2]> = Vec::new();
    for &[a, b] in &close {
        let met: Vec<Zero> = (zeros.iter().copied())
            .filter(|z| z.start() <= b && a <= z.end())
            .collect();
        if !met.is_empty() {
            // Beside a crossing whole spans may lie within the tolerance all the same, on one side of the
            // plane, for the search answers every zero: they are the strip, and what the search found is
            // told by itself. The crossing alone said nothing of the strip (#1980).
            let runs = strips_in([a, b])?;
            let inside = |z: &Zero| runs.iter().any(|&[x, y]| z.start() < y && x < z.end());
            // Of a run it finds itself on the search answers the spans that may hold a zero, and no
            // span that only stays beside the plane: which these are hangs on where the seam cuts the
            // wall. The strip is the whole run.
            if met.iter().any(inside) {
                for &[x, y] in &runs {
                    let on = |z: &Zero| matches!(z, Zero::Along(e) if e.min() < y && x < e.max());
                    let mut over = [x, y];
                    for z in met.iter().filter(|z| on(z)) {
                        over = [over[0].min(z.start()), over[1].max(z.end())];
                    }
                    if met.iter().any(on) {
                        whole.push(over);
                    }
                }
                continue;
            }
            let mut from = a;
            for to in met.iter().map(Zero::start).chain([b]) {
                let mut here = runs.iter().filter(|&&[x, y]| from <= x && y <= to);
                if let Some(&[x, y]) = here.next() {
                    let y = here.next_back().map_or(y, |r| r[1]);
                    flat.push(Zero::Along(Extent1d::new(x, y)?));
                }
                from = to;
            }
            continue;
        }
        if lying(sweep, &pieces, (n, p0), room, [a, b])?.is_empty() {
            beside.push([a, b]);
        } else {
            flat.push(Zero::Along(Extent1d::new(a, b)?));
        }
    }
    // A run carried on is told whole, with its rest past a closed wall's cut.
    if let Some(all) = &carried {
        flat.retain(|z| !all.iter().any(|r| r[0] < z.end() && z.start() < r[1]));
        whole.extend(all);
        whole.sort_by(|x, y| x[0].total_cmp(&y[0]));
    }
    // A stretch found over two runs joins them, as it did alone.
    let mut strips: Vec<[f64; 2]> = Vec::new();
    for [x, y] in whole {
        match strips.last_mut() {
            Some(last) if x < last[1] => last[1] = last[1].max(y),
            _ => strips.push([x, y]),
        }
    }
    if !strips.is_empty() {
        // one proved at a strip's end stays: at the seam no other line stands for the end
        zeros.retain(|z| {
            !strips.iter().any(|&[x, y]| match z {
                Zero::Along(e) => x <= e.min() && e.max() <= y,
                Zero::At(t) | Zero::Near(t) => x < *t && *t < y,
            })
        });
        for &[x, y] in &strips {
            flat.push(Zero::Along(Extent1d::new(x, y)?));
        }
    }
    if !flat.is_empty() {
        zeros.extend(flat);
        zeros.sort_by(|x, y| x.start().total_cmp(&y.start()));
    }

    // The ranges in the plane, and the points where the generator meets it.
    let mut ranges: Vec<[f64; 2]> = Vec::new();
    let mut touches: Vec<Met> = Vec::new();
    let mut roots: Vec<Found> = Vec::new();
    // The stretches that pass near the plane, or through it, with no whole span in it.
    let mut slopes: Vec<Extent1d> = Vec::new();
    // The stretches within the tolerance about the ranges: nothing meets the plane there but these.
    let mut held: Vec<[f64; 2]> = Vec::new();
    for z in zeros {
        match z {
            Zero::At(t) => roots.push(Found::at(t)),
            Zero::Near(t) => touches.push(Met::at(t)),
            Zero::Along(e) => {
                let mut runs = strips_in([e.min(), e.max()])?;
                // Whole spans proved no longer than the tolerance are one place of the generator, no
                // strip of the plane: the generator meets the plane there, or comes by it, on one
                // ruling. As a strip each of its two ends gave one, within the tolerance of each
                // other (two knots 3e-6 apart on a smooth wall the plane passes between).
                runs.retain(|&[a, b]| !at.short(a, b));
                if runs.is_empty() {
                    slopes.push(e);
                    continue;
                }
                // Past a range's end the generator may stay within the tolerance of the plane; any other
                // way on than [`Heights::ends`] tells (or a stretch between two ranges) is the general
                // method's, as the pin's departure certificate.
                let (&[a, _], &[_, b]) = (runs.first()?, runs.last()?);
                let apart = runs.windows(2).any(|w| match w {
                    [x, y] => (curve.point(y[0]) - curve.point(x[1])).length() > at.spill(),
                    _ => false,
                });
                if apart
                    || !at.ends(a, [e.min().min(a), a], &mut budget)
                    || !at.ends(b, [b, e.max().max(b)], &mut budget)
                {
                    return None;
                }
                ranges.extend(runs);
                held.push([e.min(), e.max()]);
            }
        }
    }
    // At the cut of a closed wall no line is given for a range's end: the cut is the edge there. A range
    // does not end at it by the cut alone, for the polynomial pieces are read through it ([`WholePieces`]):
    // where it ends there, the wall leaves the plane there as at any knot.
    let at_start = ranges.iter().any(|r| r[0] <= u0);
    let at_end = ranges.iter().any(|r| r[1] >= u1);
    let told = at.told((roots, touches), slopes, &ranges, |e| {
        at.turns(e, &mut budget)
    });
    let told = told.and_then(|sols| match sols.iter().find(|m| !at.claims(m)) {
        None => Ok(sols),
        Some(m) if m.open => Err(Left::Sign),
        Some(_) => Err(Left::Unread),
    });
    // The search answers where the generator may be on the plane, not every place it passes within the
    // tolerance of: those are where its height is least. The stretches about the ranges are told.
    // perf: the generator's turns once more, over the stretches not proved past the tolerance.
    let told = told.and_then(|sols| {
        let mut near = Vec::new();
        for [a, b] in if ranges.is_empty() { close } else { beside } {
            let over = Extent1d::new(a, b).ok_or(Left::Unread)?;
            near.extend(at.least(&at.turns(over, &mut budget)?)?);
        }
        Ok(at.merged(sols, near))
    });
    let mut sols = match told {
        Ok(sols) => sols,
        // The heights' rounding hides what no one ruling stands for: they are read more closely, on
        // what is left of the same budget. The stretches about the ranges are told already.
        Err(Left::Sign) => at.closer([u0, u1], &held, &mut budget).ok()?,
        Err(_) => return None,
    };
    // A strip through the cut of a closed wall is a range at either end of the generator. The cut's ruling
    // is inside it, as one at a knot within a range is, and bounds nothing: the least height
    // of a wall that leaves the plane past the cut is found there by the cut alone.
    if at.closed() && at_start && at_end {
        sols.retain(|m| u0 < m.t && m.t < u1);
    }
    sols.sort_by(|x, y| x.t.total_cmp(&y.t));
    let uv = |q: Point3| at.uv(q);
    let ev = at.slope();

    // A directrix that meets a range would cross the region or run along its edge (Open,
    // as the pin): the general method.
    let across = n.cross(along).normalized()?;
    for m in &sols {
        let q = curve.point(m.t);
        for &[a, b] in &ranges {
            let met = curve
                .property_zeros(
                    Extent1d::new(a, b)?,
                    Property::Plane {
                        origin: q,
                        normal: across,
                    },
                    tol,
                    &mut budget,
                    &stop,
                )
                .ok()?;
            // The end of a closed wall is the place a strip starts at through its seam, and the line
            // there bounds the strip as one at a knot does.
            let seam = at.closed()
                && ((m.t <= u0 && b >= u1) || (m.t >= u1 && a <= u0))
                && met.iter().all(|z| {
                    let end = if m.t <= u0 { u1 } else { u0 };
                    at.short(z.start().min(end), z.end().max(end))
                });
            if !met.is_empty() && !seam {
                return None;
            }
        }
    }

    // A range's end inside the sweep's extent (a crease where the generator leaves the plane)
    // bounds the coincident region where no edge of either face may lie: its directrix is a
    // curve too, as the pin's region boundary, the generator's derivative taken on the side
    // leaving the plane (PF1075).
    let leaving: Vec<(f64, Approach)> = ranges
        .iter()
        .flat_map(|&[a, b]| [(a, Approach::Below), (b, Approach::Above)])
        .filter(|&(t, _)| {
            t > u0
                && t < u1
                && !ranges.iter().any(|&[a, b]| a < t && t < b)
                && ranges.iter().filter(|r| r.contains(&t)).count() == 1
        })
        .collect();
    let mut curves = Vec::new();
    let mut points = Vec::new();
    let ends = leaving.into_iter().map(|(t, side)| (Met::at(t), side));
    let met = sols.into_iter().map(|m| (m, Approach::Above));
    for (m, side) in met.chain(ends) {
        let Met { t, reach, .. } = m;
        let jet = curve.jet::<1>(t, side);
        let (q, d1) = (jet.point, jet.d[0]);
        let Some([va, vb]) = clip_line(uv(q), ev, [v0, v1], pe, tol) else {
            continue;
        };
        let near = at.gap(t) + reach;
        if !at.claims(&m) {
            return None;
        }
        let speed = d1.length();
        let scaled_zero = EFF_ZERO * (1.0 + speed.max(q.to_vec().max_dimension()));
        let tangent = speed > scaled_zero && (d1.dot(n) / speed).abs() <= TANGENT_SINE;
        let contact = if tangent {
            Contact::Tangent
        } else {
            Contact::Transversal
        };
        let (pa, pb) = (q + along * va, q + along * vb);
        if (pb - pa).length() <= tol {
            // A point says nothing of how far off the section may be, and is read as within the
            // tolerance: it must be that near all the line answers for. How short the ruling is does
            // not tell, the section may be off across it, or the point rounded off it (PF8063).
            let point = pa + (pb - pa) * 0.5;
            let kept = at
                .cut_at_most([t, t])
                .map_or([va, vb], |[a, b]| [a.min(va), b.max(vb)]);
            let high = at.place([t, t]).height.mag();
            let near = Ivl::from(at.gap(t).max((Ivl::from(high) + Ivl::from(sweep.off)).hi))
                + Ivl::from(reach);
            if !stands_alone(point, (at.points([t, t]), along), kept, near, tol) {
                return None;
            }
            points.push(IntersectionPoint {
                point,
                contact,
                narrow: false,
            });
            continue;
        }
        // `n_s x n` (the surface first) is `E (G' . n)`: along `E` where the generator
        // rises through the plane.
        let forward = ((d1.dot(n) >= 0.0) == matches!(order, Order::PlaneSecond)) != sweep.swapped;
        let (line, span) = if forward {
            (Line::new(q, along).ok()?, Extent1d::new(va, vb)?)
        } else {
            (Line::new(q, -along).ok()?, Extent1d::new(-vb, -va)?)
        };
        curves.push(IntersectionCurve {
            // The heights over the plane, and the net's offset, say how far the line is from
            // each surface; where the generator crosses the plane at a slope the section is
            // farther (PF8537).
            near: Length::from_mm(near),
            on_surfaces: Some(Length::from_mm(near)),
            ..IntersectionCurve::new(Curve::Line(line), span, contact)
        });
    }

    // The coincident pieces of each range.
    let base = |u: f64| uv(curve.point(u));
    let to_uv = |u: f64, v: f64| {
        let (u, v) = (u.clamp(u0, u1), v.clamp(v0, v1) + sweep.v_at);
        if sweep.swapped {
            Point2::new(v, u)
        } else {
            Point2::new(u, v)
        }
    };
    let mut overlaps = Vec::new();
    for [a, b] in ranges {
        let cuts: Vec<f64> = c
            .knots()
            .iter()
            .copied()
            .filter(|&k| a < k && k < b)
            .collect();
        overlaps.extend(region(
            &base,
            &cuts,
            [a, b],
            (ev, [v0, v1]),
            &to_uv,
            pe,
            tol,
        )?);
    }
    Some(if overlaps.is_empty() {
        Intersection::pieces(curves, points)
    } else if curves.is_empty() && points.is_empty() {
        Intersection::Coincident(overlaps)
    } else {
        Intersection::Mixed {
            overlaps,
            curves,
            points,
        }
    })
}

/// Whether `point`, as it is stored, is proved within `tol` of all that is within `near` of the
/// ruling `q + v along` for `v` from `a` to `b`: no point of a segment is farther from it than the
/// farther end, and the ends are taken from the line itself, not from their rounded points.
fn stands_alone(
    point: Point3,
    (q, along): (Point3<Ivl>, Vec3),
    [a, b]: [f64; 2],
    near: Ivl,
    tol: f64,
) -> bool {
    [a, b].into_iter().all(|v| {
        let part =
            |q: Ivl, e: f64, p: f64| (q - Ivl::from(p) + Ivl::from(v) * Ivl::from(e)).square();
        let far =
            part(q.x, along.x, point.x) + part(q.y, along.y, point.y) + part(q.z, along.z, point.z);
        // (a NaN fails the comparison)
        (far.sqrt() + near).hi <= tol
    })
}

/// The distance of `q` from the segment `a` to `b`.
fn off(q: Point3, [a, b]: [Point3; 2]) -> f64 {
    scx_num::line::distance_to_segment(q, a, b)
}

/// Where `sweep`, along the plane, comes within `tol` of it on rulings both extents may keep some
/// of, not decided any further: the middle one of each such stretch, as far as they may keep any
/// of the stretch. Where the search does not end, the whole wall is one.
pub(super) fn may_meet(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> Vec<[Point3; 2]> {
    let f = plane.frame();
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let curve = Curve::Nurbs(Arc::new(sweep.generator.clone()));
    let stretch = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
        let p = curve.point(0.5 * (a + b));
        [p + sweep.along * c, p + sweep.along * d]
    };
    let unknown = || vec![stretch([u0, u1], [v0, v1])];
    let (Some(normal), Some(range)) = (f.z().normalized(), Extent1d::new(u0, u1)) else {
        return unknown();
    };
    let prop = Property::Plane {
        origin: f.origin(),
        normal,
    };
    // The surface as stored is up to `held` from the sweep: past the tolerance the sweep tells
    // nothing of where they meet, and the search takes in the rest.
    if sweep.held > tol {
        return unknown();
    }
    let mut budget = Budget::new(PIECE_BUDGET);
    let within = tol + sweep.held;
    let Ok(zeros) = curve.property_zeros(range, prop, within, &mut budget, &Stop::new()) else {
        return unknown();
    };
    let at = Heights {
        sweep,
        curve: &curve,
        plane,
        pe,
        tol,
        room: tol,
        drift: sweep.held,
        loose: loose(sweep.generator),
        lean: lean(sweep, *f.z()),
        climb: climb(sweep, *f.z()),
        fine: None,
    };
    zeros
        .iter()
        .filter_map(|z| {
            let (a, b) = (z.start(), z.end());
            Some(stretch([a, b], at.cut_at_most([a, b])?))
        })
        .collect()
}

/// How often [`Heights::close`] halves the generator.
const CLOSE_HALVINGS: usize = 5;

/// Where the generator meets the plane, and how far from there on it the true place may be.
#[derive(Clone, Copy, Debug)]
struct Met {
    t: f64,
    reach: f64,
    /// Whether `reach` is for a height whose side of the plane is not told.
    open: bool,
    /// Whether it is the wall's own end, for a stretch at the plane to the coordinates' rounding
    /// ([`Heights::rim`]).
    rim: bool,
}

impl Met {
    /// At `t`, to its float.
    const fn at(t: f64) -> Self {
        Self {
            t,
            reach: 0.0,
            open: false,
            rim: false,
        }
    }
}

/// Why the heights give no answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Left {
    /// A height's side of the plane, or which of two is the less, is not told from their enclosures,
    /// and no one ruling is proved to stand for what may be there: closer heights may tell.
    Sign,
    /// The search spent its budget or refused, or no ruling stands for a stretch whose heights are
    /// told: no closer height changes that.
    Unread,
}

/// A crossing found, and the stretch of the generator holding every other the plane may have
/// there: the search, or the heights' rounding, does not tell them apart.
#[derive(Clone, Copy, Debug)]
struct Found {
    t: f64,
    over: [f64; 2],
}

impl Found {
    /// At `t`, and no other beside it.
    const fn at(t: f64) -> Self {
        Self { t, over: [t, t] }
    }
}

/// A place where the generator's height may turn, or an end of the stretch looked at: a
/// parameter, or a stretch over which it is flat.
struct Place {
    at: [f64; 2],
    /// The height over all of it and all along its rulings, enclosed.
    height: Ivl,
    /// The height but for what the sweep climbs, which is the same on every ruling.
    level: Ivl,
}

impl Place {
    /// Which side of the plane it is on (above), where that is proved.
    fn side(&self) -> Option<bool> {
        if self.height.lo > 0.0 {
            Some(true)
        } else if self.height.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    }

    /// Whether it is proved farther from the plane than `o`.
    fn above(&self, o: &Self) -> bool {
        match (self.side(), o.side()) {
            (Some(true), Some(true)) => self.level.lo > o.level.hi,
            (Some(false), Some(false)) => self.level.hi < o.level.lo,
            _ => self.height.mig() > o.height.mag(),
        }
    }

    /// The one point it is, where the generator is at the plane there to the last bit: its height
    /// enclosed by no more than an enclosure widens zero by. The height rises or falls all the way
    /// from there to the next place, so no other zero is beside it.
    fn exact(&self) -> Option<f64> {
        let [a, b] = self.at;
        (a == b && self.height.mag() <= 1e-280).then_some(a)
    }

    fn middle(&self) -> f64 {
        0.5 * (self.at[0] + self.at[1])
    }
}

/// The heights of a generator over the plane, enclosed, and what the extents keep of its rulings.
struct Heights<'a> {
    sweep: &'a Sweep<'a>,
    curve: &'a Curve,
    plane: &'a Plane,
    pe: &'a Extent2d,
    tol: f64,
    /// How far from the plane the generator may be there: the tolerance less the drift.
    room: f64,
    /// The most a ruling drifts from the generator's height, and the surface from the sweep.
    drift: f64,
    /// How far the generator evaluated may be from the one its control points give ([`loose`]).
    loose: f64,
    /// How far along the normal the net's other rows may be from the generator moved ([`lean`]).
    lean: f64,
    /// What the sweep adds to the generator's height, along all of a ruling ([`climb`]).
    climb: Ivl,
    /// The heights to twice the precision, where they are read so.
    fine: Option<Fine<'a>>,
}

impl Heights<'_> {
    /// How far the ruling at `t` may be from either surface.
    fn gap(&self, t: f64) -> f64 {
        let f = self.plane.frame();
        f.z().dot(self.curve.point(t) - f.origin()).abs() + self.drift
    }

    /// The stretches of `over` whose rulings are not all proved farther than the tolerance from the
    /// plane, to a piece in `2^CLOSE_HALVINGS`. One ends where `over` does, or at a ruling proved
    /// farther: next to it every ruling is.
    fn close(&self, over: [f64; 2]) -> Vec<[f64; 2]> {
        let far = self.tol + self.sweep.held;
        let mut open = vec![over];
        for k in 0..=CLOSE_HALVINGS {
            open.retain(|&x| self.place(x).height.mig() <= far);
            if k < CLOSE_HALVINGS {
                open = open
                    .into_iter()
                    .flat_map(|[a, b]| {
                        let m = 0.5 * (a + b);
                        [[a, m], [m, b]]
                    })
                    .collect();
            }
        }
        let mut close: Vec<[f64; 2]> = Vec::new();
        for [a, b] in open {
            match close.last_mut() {
                Some(last) if last[1] == a => last[1] = b,
                _ => close.push([a, b]),
            }
        }
        close
    }

    /// Whether the line at `m` is proved within the tolerance of all it answers for.
    fn claims(&self, m: &Met) -> bool {
        let far = if m.rim { self.spill() } else { self.tol };
        self.gap(m.t) + m.reach <= far
    }

    /// How far along itself the generator may stay within `room` of the plane where it leaves it at
    /// the tangent angle.
    fn spill(&self) -> f64 {
        self.room / TANGENT_SINE
    }

    /// Whether a range in the plane ends at its knot `end`, where `past` is the stretch within the
    /// search's tolerance that goes on from it: no longer than a departure at the tangent angle would
    /// be ([`Self::spill`]), or proved on one side of the plane, however slowly it leaves, past what is
    /// at the plane to rounding beside the knot (PF7486; a plane a part of the tolerance off a flat
    /// side, PF12662). The first is the distance of the stretch's two ends: it does not bound the travel
    /// of a curve that comes back.
    fn ends(&self, end: f64, past: [f64; 2], budget: &mut Budget) -> bool {
        let [x, y] = past;
        if (self.curve.point(y) - self.curve.point(x)).length() <= self.spill() {
            return true;
        }
        let Some(Ok(mut places)) = Extent1d::new(x, y).map(|e| self.turns(e, budget)) else {
            return false;
        };
        if y == end {
            places.reverse();
        }
        let mut sides = places.iter().map(Place::side).skip_while(Option::is_none);
        let Some(Some(side)) = sides.next() else {
            return false;
        };
        sides.all(|s| s == Some(side))
    }

    /// The wall's own end, for a stretch `over` from there on longer than the tolerance whose every
    /// height is the rounding of the coordinates it is read from: a wall leaving the plane at its
    /// end as a cube is, where the plane or its rulings are turned, on neither side of the plane that
    /// anyone gave it for some 1e-5 (PF8063, SolidCraft #36862). No trim was meant to part what is
    /// there, as past a strip's knot (PF7486). The line says how far the section may be from it, more
    /// than the tolerance, and no more than a strip's end may be out ([`Self::spill`]).
    fn rim(&self, over: [f64; 2]) -> Option<Met> {
        self.fine.as_ref()?;
        let [u0, u1] = self.sweep.u;
        let t = match over {
            [a, b] if a <= u0 && b < u1 => u0,
            [a, b] if b >= u1 && a > u0 => u1,
            _ => return None,
        };
        let f = self.plane.frame();
        let off = rounding(*f.z(), f.origin(), self.sweep.generator.points());
        if self.place(over).height.mag() > off {
            return None;
        }
        let m = Met {
            t,
            reach: self.stands(t, over)?,
            open: true,
            rim: true,
        };
        self.claims(&m).then_some(m)
    }

    /// The places where the height may turn over `e` ([`Self::places`]), found on the heights to
    /// twice the precision whichever way the places are read then: a wall that leaves the plane as
    /// a cube is flat to a double's rounding for longer than a tolerance (PF8063).
    fn turns(&self, e: Extent1d, budget: &mut Budget) -> Result<Vec<Place>, Left> {
        let made;
        let fine = if let Some(fine) = &self.fine {
            fine
        } else {
            let f = self.plane.frame();
            made = Fine::new(self.sweep.generator, f.origin(), *f.z()).ok_or(Left::Unread)?;
            &made
        };
        let flat = fine.turns([e.min(), e.max()], budget);
        flat.map(|flat| self.places(flat, e)).ok_or(Left::Unread)
    }

    /// The lines at the zeros the search answered: its crossings `roots`, its `touches`, and the
    /// stretches `slopes` near the plane or through it with no whole span in it. [`Left::Sign`] where
    /// the heights' rounding leaves open what none of them is proved to stand for.
    fn told(
        &self,
        (mut roots, mut touches): (Vec<Found>, Vec<Met>),
        slopes: Vec<Extent1d>,
        ranges: &[[f64; 2]],
        mut turns: impl FnMut(Extent1d) -> Result<Vec<Place>, Left>,
    ) -> Result<Vec<Met>, Left> {
        let mut places = |a: f64, b: f64| turns(Extent1d::new(a, b).ok_or(Left::Unread)?);
        // A touch of the generator is one of every ruling only where they are all as high.
        let told = |m: &Met| self.place([m.t, m.t]).side().is_some();
        if !self.even() && !touches.iter().all(told) {
            return Err(Left::Sign);
        }
        // The generator crosses the plane inside a stretch flat as it is there: the directrix is
        // at the crossing, where the edges of either face meet the other, not at the extreme
        // height beside it (PF5027: a spline wall leaving the plane's side at a tangent, the plane
        // 5e-10 inside it, crosses it 7e-5 on). Every crossing is its own (PF6749).
        let mut clear: Vec<Vec<Place>> = Vec::new();
        for e in slopes {
            let turns = places(e.min(), e.max())?;
            let (crossings, contacts) = self.met(&turns)?;
            if crossings.is_empty() && contacts.is_empty() {
                clear.push(turns);
            }
            roots.extend(crossings);
            touches.extend(contacts);
        }
        roots.sort_by(|x, y| x.t.total_cmp(&y.t));
        // The stretches that stay on one side, their height least at an end. The search halves its
        // range, so a dip may come back as a crossing and a stretch beside it, whose height falls to
        // that crossing all the way: that one is the crossing's flank. Else a touch at the end.
        for turns in clear {
            let ends = [turns.first(), turns.last()];
            let inner = [turns.get(1), turns.iter().nth_back(1)];
            for (k, (end, beside)) in ends.into_iter().zip(inner).enumerate() {
                let (Some(end), Some(beside)) = (end, beside) else {
                    return Err(Left::Unread);
                };
                if end.above(beside) {
                    continue;
                }
                let low = k == 0;
                let next = if low {
                    roots.iter().map(|r| r.t).rfind(|&r| r < end.at[0])
                } else {
                    roots.iter().map(|r| r.t).find(|&r| r > end.at[1])
                };
                let Some(r) = next else {
                    touches.push(self.contact(end, end.at)?);
                    continue;
                };
                let mut way = places(r.min(end.at[0]), r.max(end.at[1]))?;
                if low {
                    way.reverse();
                }
                // Neither a flank nor a touch of its own is proved: the general method's.
                if !self.falls(&way) {
                    return Err(Left::Sign);
                }
            }
        }
        let breaks: Vec<f64> = touches
            .iter()
            .map(|m| m.t)
            .chain(ranges.iter().flatten().copied())
            .collect();
        let sols = self.each_crossing(roots, &breaks, &mut places)?;
        Ok(self.merged(sols, touches))
    }

    /// Every line where the generator meets the plane over its range `[u0, u1]`, but for the stretches
    /// `held` about the ranges in the plane, or comes nearest it within the tolerance, from its heights read to twice the precision ([`Fine`]): between two turns
    /// next to each other there is one crossing or none, whatever the search made of it. A dip
    /// proved past the plane is its two crossings, one that is not is a contact known to some 1e-12
    /// of its span. An error where that leaves more open than one ruling stands for still.
    ///
    /// Asked only where the heights in doubles do not tell a side ([`Left::Sign`]): a touch they do
    /// not tell from a dip of a few roundings is one contact where one ruling stands for either.
    /// `budget` is the one the whole answer is given.
    fn closer(
        &self,
        [u0, u1]: [f64; 2],
        held: &[[f64; 2]],
        budget: &mut Budget,
    ) -> Result<Vec<Met>, Left> {
        let f = self.plane.frame();
        let fine = Fine::new(self.sweep.generator, f.origin(), *f.z()).ok_or(Left::Unread)?;
        let at = Self {
            fine: Some(fine),
            ..*self
        };
        let mut held = held.to_vec();
        held.sort_by(|x, y| x[0].total_cmp(&y[0]));
        let mut open: Vec<[f64; 2]> = Vec::new();
        let mut from = u0;
        for [a, b] in held {
            open.push([from, a]);
            from = from.max(b);
        }
        open.push([from, u1]);
        let (mut crossings, mut contacts) = (Vec::new(), Vec::new());
        for [a, b] in open {
            if a >= b {
                continue;
            }
            let turns = at.turns(Extent1d::new(a, b).ok_or(Left::Unread)?, budget)?;
            let (found, met) = at.met(&turns)?;
            crossings.extend(found);
            contacts.extend(met);
            // Where a stretch ends at one held, the height goes on falling to the range there: no
            // place nearest the plane.
            contacts.extend(at.least_ends(&turns, [a == u0, b == u1])?);
        }
        let sols = crossings
            .into_iter()
            .map(|Found { t, over }| {
                Ok(Met {
                    t,
                    reach: at.stands(t, over).ok_or(Left::Sign)?,
                    open: over != [t, t],
                    rim: false,
                })
            })
            .collect::<Result<Vec<_>, Left>>()?;
        Ok(at.merged(sols, contacts))
    }

    /// The crossings `sols`, in order, each two next to each other that are one touch as that: the
    /// wall dips past the plane and back so near that one ruling between them, as the extents cut
    /// it, is proved to stand within the tolerance for every one of that stretch ([`Self::stands`]).
    /// No trim tells the two apart there, and as two they bound a sliver of no width. A net's wall on a
    /// plane it touches is such a dip wherever its rounded control points fall a float past it. The
    /// first and the last of a closed generator may be one through its seam.
    fn touching(&self, sols: Vec<Met>) -> Vec<Met> {
        let [u0, u1] = self.sweep.u;
        let knots = self.sweep.generator.knots();
        let one = |x: &Met, y: &Met| {
            let over = [x.t, y.t];
            let knot = knots.iter().copied().find(|k| x.t <= *k && *k <= y.t);
            let t = knot.unwrap_or(0.5 * (x.t + y.t));
            let reach = self.stands(t, over)? + x.reach.max(y.reach);
            let open = x.open || y.open;
            let rim = x.rim || y.rim;
            let m = Met {
                t,
                reach,
                open,
                rim,
            };
            self.claims(&m).then_some(m)
        };
        let mut each: Vec<Met> = Vec::with_capacity(sols.len());
        let mut paired = false;
        for y in sols {
            let pair = each.last().filter(|_| !paired).and_then(|x| one(x, &y));
            paired = pair.is_some();
            if paired {
                each.pop();
            }
            each.push(pair.unwrap_or(y));
        }
        if let [first, .., last] = each[..]
            && self.closed()
            && let Some(a) = self.stands(u0, [u0, first.t])
            && let Some(b) = self.stands(u0, [last.t, u1])
        {
            let reach = a.max(b) + first.reach.max(last.reach);
            let open = first.open || last.open;
            let rim = first.rim || last.rim;
            let m = Met {
                t: u0,
                reach,
                open,
                rim,
            };
            if self.claims(&m) {
                each.pop();
                if let Some(x) = each.first_mut() {
                    *x = m;
                }
            }
        }
        each
    }

    /// The lines of the crossings `sols` and of the contacts `touches` they do not stand for.
    fn merged(&self, sols: Vec<Met>, mut touches: Vec<Met>) -> Vec<Met> {
        let mut sols = self.touching(sols);
        let (curve, along) = (self.curve, self.sweep.along);
        let ruling = |t: f64| {
            let q = curve.point(t);
            self.cut(t).map(|v| v.map(|v| q + along * v))
        };
        touches.sort_by(|x, y| self.gap(x.t).total_cmp(&self.gap(y.t)));
        for m in touches {
            // A contact whose whole ruling lies within the tolerance of a kept one's, both cut to the
            // extents, is that one, which then answers for the distance between them too.
            let Some(own) = ruling(m.t) else { continue };
            let stands = sols.iter_mut().find_map(|x| {
                let kept = ruling(x.t)?;
                let apart = own.iter().map(|&q| off(q, kept)).fold(0.0, f64::max);
                let reach = x.reach.max(apart + m.reach);
                (self.gap(x.t) + reach <= self.tol).then_some((x, reach))
            });
            match stands {
                Some((x, reach)) => {
                    x.reach = reach;
                    x.open |= m.open;
                }
                None => sols.push(m),
            }
        }
        sols
    }

    /// The points over `[a, b]`, enclosed.
    fn points(&self, [a, b]: [f64; 2]) -> Point3<Ivl> {
        if a < b {
            let q = self.curve.enclose_over(a, b);
            if self.loose == 0.0 {
                return q;
            }
            let wide = Ivl::new(-self.loose, self.loose);
            Point3::new(q.x + wide, q.y + wide, q.z + wide)
        } else {
            self.curve.point_over(Ivl::from(a))
        }
    }

    fn place(&self, at: [f64; 2]) -> Place {
        let height = match &self.fine {
            Some(fine) => fine.over(at).unwrap_or(Ivl::whole()),
            None => self.along(self.points(at), *self.plane.frame().z()),
        };
        let level = if self.lean == 0.0 {
            height
        } else {
            height + Ivl::new(-self.lean, self.lean)
        };
        let height = if self.even() {
            height
        } else {
            level + self.climb
        };
        Place { at, height, level }
    }

    /// Whether every ruling is at one height all along it, to the bit. Else a height read is all of a
    /// ruling's, and a side told holds for the whole of it: how the wall meets the plane does not
    /// change along it where the sides are told (PF6749).
    fn even(&self) -> bool {
        self.lean == 0.0 && self.climb == Ivl::from(0.0)
    }

    /// How far the points `q` are from the plane's origin along `n`, enclosed.
    fn along(&self, q: Point3<Ivl>, n: Vec3) -> Ivl {
        let o = self.plane.frame().origin();
        let part = |x: Ivl, o: f64, n: f64| (x - Ivl::from(o)) * Ivl::from(n);
        part(q.x, o.x, n.x) + part(q.y, o.y, n.y) + part(q.z, o.z, n.z)
    }

    fn uv(&self, q: Point3) -> Point2 {
        let f = self.plane.frame();
        let d = q - f.origin();
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    }

    /// The rulings' direction in the plane's uv.
    fn slope(&self) -> Vec2 {
        let (e, f) = (self.sweep.along, self.plane.frame());
        Vec2::new(e.dot(*f.x()), e.dot(*f.y()))
    }

    /// What both extents keep of the ruling at `t`, in the sweep's `v`.
    fn cut(&self, t: f64) -> Option<[f64; 2]> {
        let q = self.uv(self.curve.point(t));
        clip_line(q, self.slope(), self.sweep.v, self.pe, self.tol)
    }

    /// A stretch of `v` that holds what both extents keep of every ruling over `over`, or `None`
    /// where they are proved to keep nothing of any.
    fn cut_at_most(&self, over: [f64; 2]) -> Option<[f64; 2]> {
        let (q, e, f) = (self.points(over), self.sweep.along, self.plane.frame());
        let [mut a, mut b] = self.sweep.v;
        let (lo, hi) = (self.pe.min(), self.pe.max());
        for (axis, l, h) in [(*f.x(), lo.x, hi.x), (*f.y(), lo.y, hi.y)] {
            let x = self.along(q, axis);
            let part = |e: f64, n: f64| Ivl::from(e) * Ivl::from(n);
            let dx = part(e.x, axis.x) + part(e.y, axis.y) + part(e.z, axis.z);
            // along a side to rounding: kept whole up to the tolerance past it, as `clip_line`
            let slack = Ivl::new(-self.tol, self.tol);
            // the surface's own ruling may be `held` to a side of the sweep's
            let room = Ivl::new(l - self.sweep.held, h + self.sweep.held) - x;
            if dx.lo <= 0.0 && dx.hi >= 0.0 {
                let reached = room + slack - dx * Ivl::new(a, b);
                if reached.lo > 0.0 || reached.hi < 0.0 {
                    return None;
                }
                continue;
            }
            let v = room / dx;
            a = a.max(v.lo);
            b = b.min(v.hi);
        }
        (a <= b).then_some([a, b])
    }

    /// The ruling at `t`, cut to the extents, standing for each one over `over`, cut to them
    /// too: how far at most a point of those is from it. `None` where it is not proved to: the
    /// extents keep none of it and may keep some of another.
    fn stands(&self, t: f64, over: [f64; 2]) -> Option<f64> {
        if over == [t, t] {
            return Some(0.0);
        }
        let reach = Ivl::from(self.reach(t, over));
        let Some([a, b]) = self.cut_at_most(over) else {
            return Some(reach.hi);
        };
        let [c, d] = self.cut(t)?;
        let past = (Ivl::from(c) - Ivl::from(a))
            .hi
            .max((Ivl::from(b) - Ivl::from(d)).hi);
        let e = self.sweep.along;
        let long =
            (Ivl::from(e.x).square() + Ivl::from(e.y).square() + Ivl::from(e.z).square()).sqrt();
        Some((reach + Ivl::from(past.max(0.0)) * long).hi)
    }

    /// The control point the generator passes through at `t`: a knot as many times over as its
    /// degree, or an end so.
    fn through(&self, t: f64) -> Option<usize> {
        let c = self.sweep.generator;
        let (p, knots) = (c.degree(), c.knots());
        let i = knots.partition_point(|&k| k < t);
        let whole = knots.get(i..i + p)?.iter().all(|&k| k == t);
        whole.then(|| i.saturating_sub(1))
    }

    /// Whether the generator is at the plane at `t` to the last bit: a control point it passes
    /// through, whose height is enclosed by no more than an enclosure widens zero by.
    fn on_plane(&self, t: f64) -> bool {
        let f = self.plane.frame();
        self.even()
            && self
                .through(t)
                .and_then(|i| fine::height(self.sweep.generator, i, f.origin(), *f.z()))
                .is_some_and(|h| h.mag() <= 1e-280)
    }

    /// Whether the generator ends where it starts, to the rounding of its ends.
    fn closed(&self) -> bool {
        let [p, q] = self.sweep.u.map(|u| self.points([u, u]));
        let one = |x: Ivl, y: Ivl| x.lo <= y.hi && y.lo <= x.hi;
        one(p.x, q.x) && one(p.y, q.y) && one(p.z, q.z)
    }

    /// Whether the generator is within the tolerance of the plane at `p`, less the drift.
    fn near(&self, p: &Place) -> bool {
        p.height.mid().abs() <= self.room
    }

    /// Where the height may turn over `e`, in order, and `e`'s ends: its flat places `flat`
    /// ([`Fine::turns`], which leaves none out) and its knots.
    /// Between two places next to each other the height rises all the way or falls all the way.
    fn places(&self, flat: Vec<[f64; 2]>, e: Extent1d) -> Vec<Place> {
        let knots = self.sweep.generator.knots().iter().copied();
        let points = knots
            .filter(|&t| e.min() < t && t < e.max())
            .chain([e.min(), e.max()])
            .map(|t| [t, t]);
        let mut at: Vec<[f64; 2]> = flat.into_iter().chain(points).collect();
        at.sort_by(|x, y| x[0].total_cmp(&y[0]).then(y[1].total_cmp(&x[1])));
        // a knot or an end inside a flat stretch is of it
        at.dedup_by(|x, last| x[1] <= last[1]);
        at.into_iter().map(|at| self.place(at)).collect()
    }

    /// A contact at the place `p` of the stretch `over`, all of it at the plane to rounding. Where
    /// `p` starts or ends where the generator does, or at a knot, it is flat because of that
    /// break: a rim the wall leaves to a high order, whose contact is the rim. Else `p` is about
    /// its turn: its middle. The true contact, or two crossings, may be anywhere on `over`: an error
    /// where the contact's ruling does not stand for all of those.
    ///
    /// perf: a touch whose height is under its rounding for longer than the tolerance is read a
    /// second time ([`Self::closer`]): a wall of radius 50 touching a plane at its middle, 100 from
    /// the origin, is at 1e-5, and one of radius 5 at 1e-6 (row PF7048).
    fn contact(&self, p: &Place, over: [f64; 2]) -> Result<Met, Left> {
        let knots = self.sweep.generator.knots().iter().copied();
        let mut breaks = self.sweep.u.into_iter().chain(knots);
        let t = breaks
            .find(|b| p.at.contains(b))
            .unwrap_or_else(|| p.middle());
        let open = p.side().is_none();
        let left = if open { Left::Sign } else { Left::Unread };
        let reach = self.stands(t, over).ok_or(left)?;
        Ok(Met {
            t,
            reach,
            open,
            rim: false,
        })
    }

    /// From a place `from` proved on a side to one at the plane to rounding, `to`, the height
    /// rising all the way or falling all the way: a parameter up to which it is proved on that
    /// side, near where that stops.
    fn off_until(&self, from: f64, to: f64) -> f64 {
        let side = self.place([from, from]).side();
        let [u0, u1] = self.sweep.u;
        let least = f64::EPSILON * (u1 - u0);
        let (mut off, mut on) = (from, to);
        loop {
            let (m, left) = (0.5 * (off + on), (off - on).abs());
            let near = on != to && left <= 0.125 * (off - to).abs();
            if m == off || m == on || left <= least || near {
                return off;
            }
            if self.place([m, m]).side() == side {
                off = m;
            } else {
                on = m;
            }
        }
    }

    /// The farthest the generator over `[a, b]` may be from its point at `t`.
    fn reach(&self, t: f64, over: [f64; 2]) -> f64 {
        if over == [t, t] {
            return 0.0;
        }
        let (q, o) = (self.points(over), self.points([t, t]));
        let d = (q.x - o.x).square() + (q.y - o.y).square() + (q.z - o.z).square();
        d.sqrt().hi
    }

    /// At most how far apart two points of the generator from `a` to `b` are.
    fn across(&self, a: f64, b: f64) -> Ivl {
        let q = self.points([a.min(b), a.max(b)]);
        let wide = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
        (wide(q.x).square() + wide(q.y).square() + wide(q.z).square()).sqrt()
    }

    /// Whether the generator from `a` to `b` is proved one place at the tolerance.
    fn short(&self, a: f64, b: f64) -> bool {
        one_place(self.across(a, b).hi, self.tol)
    }

    /// The crossings and the contacts at the plane itself of a stretch of the places `turns`.
    /// Between two places next to each other the height only rises or only falls, so there is
    /// one crossing between two proved on opposite sides and none between two on one side.
    /// Places whose side is not proved, in a row, are at the plane to the heights' rounding: with
    /// opposite sides about them, part of that crossing; else a contact, which no crossing found
    /// stands for. The row holds more crossings than the one, or two for the contact, anywhere up
    /// to where the height is proved off the plane again: the one answered has to stand for that
    /// whole stretch, else there is no answer ([`Left::Sign`]). But one turn between opposite sides, at a
    /// point, leaves room for no more than the one. A place between two on its own side, not proved farther from the plane than
    /// either, is a contact too: the height is least about there, and within the tolerance.
    fn met(&self, turns: &[Place]) -> Result<(Vec<Found>, Vec<Met>), Left> {
        let (mut crossings, mut contacts) = (Vec::new(), Vec::new());
        let mut last: Option<(&Place, bool)> = None;
        let mut row: Vec<&Place> = Vec::new();
        // The row and as far on as the height is not proved off the plane.
        let whole = |row: &[&Place], q: Option<&Place>, p: Option<&Place>| {
            if let [one] = row
                && let Some(t) = one.exact()
            {
                return Some([t, t]);
            }
            let (a, b) = (row.first()?.at[0], row.last()?.at[1]);
            Some([
                q.map_or(a, |q| self.off_until(q.at[1], a)),
                p.map_or(b, |p| self.off_until(p.at[0], b)),
            ])
        };
        let contact = |row: &[&Place], over: Option<[f64; 2]>| -> Result<Option<Met>, Left> {
            let near = |p: &&&Place| p.height.mid().abs();
            let at = row.iter().min_by(|x, y| near(x).total_cmp(&near(y)));
            let (Some(p), Some(over)) = (at, over) else {
                return Ok(None);
            };
            if !self.short(over[0], over[1]) {
                return self.rim(over).map(Some).ok_or(Left::Sign);
            }
            self.contact(p, over).map(Some)
        };
        for p in turns {
            let Some(above) = p.side() else {
                row.push(p);
                continue;
            };
            let over = whole(&row, last.map(|(q, _)| q), Some(p));
            match last {
                Some((q, side)) if side != above => {
                    let t = match row[..] {
                        [one] => one.exact(),
                        _ => None,
                    };
                    let t = t.unwrap_or_else(|| self.root_between(q.at[1], p.at[0], side));
                    let one = row.len() <= 1 && row.iter().all(|r| r.at[0] == r.at[1]);
                    crossings.push(match over {
                        Some([a, b]) if !one => Found {
                            t,
                            over: [a.min(t), b.max(t)],
                        },
                        _ => Found::at(t),
                    });
                }
                _ => contacts.extend(contact(&row, over)?),
            }
            row.clear();
            last = Some((p, above));
        }
        let over = whole(&row, last.map(|(q, _)| q), None);
        contacts.extend(contact(&row, over)?);
        contacts.extend(self.least_inside(turns)?);
        Ok((crossings, contacts))
    }

    /// The contacts where the generator is within the tolerance of the plane without reaching it: where
    /// its height, over all of its range from one of `turns` to the next, is least beside or at an end.
    fn least(&self, turns: &[Place]) -> Result<Vec<Met>, Left> {
        let mut contacts = self.least_inside(turns)?;
        contacts.extend(self.least_ends(turns, [true; 2])?);
        Ok(contacts)
    }

    /// [`Self::least`]'s contacts between two places on their own side, neither proved the nearer.
    fn least_inside(&self, turns: &[Place]) -> Result<Vec<Met>, Left> {
        let mut contacts = Vec::new();
        for w in turns.windows(3) {
            if let [a, p, b] = w
                && let Some(above) = p.side()
                && a.side() == Some(above)
                && b.side() == Some(above)
                && !p.above(a)
                && !p.above(b)
            {
                contacts.extend(self.nearest(p)?);
            }
        }
        Ok(contacts)
    }

    /// [`Self::least`]'s contacts at the ends of the range, at those of the two `asked`.
    fn least_ends(&self, turns: &[Place], asked: [bool; 2]) -> Result<Vec<Met>, Left> {
        let mut contacts = Vec::new();
        let ends = [
            (turns.first(), turns.get(1)),
            (turns.last(), turns.iter().nth_back(1)),
        ];
        for ((end, beside), _) in ends.into_iter().zip(asked).filter(|(_, a)| *a) {
            let (Some(end), Some(beside)) = (end, beside) else {
                return Err(Left::Unread);
            };
            // toward a place across the plane, or at it, the height falls to a crossing or a contact
            if end.side().is_some() && end.side() == beside.side() && !end.above(beside) {
                contacts.extend(self.nearest(end)?);
            }
        }
        Ok(contacts)
    }

    /// The contact at `p`, where the height is least, if that is within the tolerance.
    fn nearest(&self, p: &Place) -> Result<Option<Met>, Left> {
        if self.near(p) {
            return self.contact(p, p.at).map(Some);
        }
        if !self.even() && p.height.mig() <= self.tol {
            // near the plane over a part of its length
            return Err(Left::Unread);
        }
        Ok(None)
    }

    /// The root of the height between `a`, on the side `above`, and `b`, on the other, by
    /// bisection.
    fn root_between(&self, a: f64, b: f64, above: bool) -> f64 {
        let f = self.plane.frame();
        let (n, p0) = (*f.z(), f.origin());
        let up = |t: f64| match &self.fine {
            Some(_) => self.place([t, t]).height.mid() > 0.0,
            None => n.dot(self.curve.point(t) - p0) > 0.0,
        };
        let (mut lo, mut hi) = (a, b);
        loop {
            let m = 0.5 * (lo + hi);
            if m <= lo || m >= hi {
                return m;
            }
            if up(m) == above {
                lo = m;
            } else {
                hi = m;
            }
        }
    }

    /// Whether the height is proved to fall all the way along the places `way` to the crossing at
    /// the last of them, but for a run at the plane to rounding that is one place with it.
    fn falls(&self, way: &[Place]) -> bool {
        let steps = way.iter().zip(way.iter().skip(1));
        let down = steps.take_while(|(x, y)| x.above(y)).count();
        let (Some(from), Some(to)) = (way.get(down), way.last()) else {
            return false;
        };
        let rest = way.iter().skip(down);
        down + 1 == way.len()
            || (rest.map(Place::side).all(|s| s.is_none())
                && self.short(from.at[0].min(to.at[0]), from.at[1].max(to.at[1])))
    }

    /// The crossings `roots`, in order, each once. A knot at the plane to rounding is answered by
    /// the span that ends there, and the crossing beside it by the other span. Such a row, proved
    /// one place with no height in it (over the `places` there) proved off the plane, is one
    /// crossing only where the generator is proved on opposite sides about it: an odd number of
    /// crossings, of which one stands for all. On one side about it, the crossings are an even
    /// number and each is kept; where neither is proved there is no answer ([`Left::Sign`]). The first and
    /// the last of a closed generator, one place through its ends, are such a row too: two ends
    /// near each other are not a seam. The one kept has to stand for the others as the extents cut
    /// them ([`Self::stands`]), else there is no answer. `breaks` are the other places where the
    /// generator may meet the plane.
    fn each_crossing(
        &self,
        mut roots: Vec<Found>,
        breaks: &[f64],
        mut places: impl FnMut(f64, f64) -> Result<Vec<Place>, Left>,
    ) -> Result<Vec<Met>, Left> {
        let whole = |x: [f64; 2], y: [f64; 2]| [x[0].min(y[0]), x[1].max(y[1])];
        roots.dedup_by(|x, last| {
            let same = x.t <= last.t;
            if same {
                last.over = whole(last.over, x.over);
            }
            same
        });
        let mut rows: Vec<Vec<Found>> = Vec::new();
        for &r in &roots {
            if let Some(row) = rows.last_mut()
                && let (Some(from), Some(upto)) = (row.first(), row.last())
                && self.short(from.t, r.t)
                && places(upto.t, r.t)?.iter().all(|p| p.side().is_none())
            {
                row.push(r);
            } else {
                rows.push(vec![r]);
            }
        }
        let [u0, u1] = self.sweep.u;
        let mut stops: Vec<f64> = roots.iter().map(|r| r.t).chain(breaks.to_vec()).collect();
        stops.extend([u0, u1]);
        // The side the generator is on from `t` to the next place it may meet the plane at, where
        // that is proved: it is one all the way there.
        let below = |t: f64| {
            let to = stops.iter().copied().filter(|&x| x < t);
            self.side_between(to.fold(u0, f64::max), t)
        };
        let above = |t: f64| {
            let to = stops.iter().copied().filter(|&x| x > t);
            self.side_between(t, to.fold(u1, f64::min))
        };
        let near = |t: f64| self.place([t, t]).height.mid().abs();
        let mut each: Vec<Found> = Vec::with_capacity(roots.len());
        for row in rows {
            let (Some(from), Some(upto)) = (row.first(), row.last()) else {
                continue;
            };
            let (from, upto) = (from.t, upto.t);
            // At an end of the generator there is no side before the row to tell from the other.
            let one = row.len() == 1
                || from <= u0
                || upto >= u1
                || below(from).ok_or(Left::Sign)? != above(upto).ok_or(Left::Sign)?;
            if one {
                let over = row.iter().map(|r| r.over).reduce(whole);
                let t = row
                    .into_iter()
                    .map(|r| r.t)
                    .min_by(|x, y| near(*x).total_cmp(&near(*y)));
                each.extend(t.zip(over).map(|(t, over)| Found { t, over }));
            } else {
                each.extend(row);
            }
        }
        let at_plane = |u: f64| self.place([u, u]).side().is_none();
        // The first and the last are one place only where the ways to both ends and across the
        // seam are together: each within the tolerance does not put them within it of each other.
        let mut seam = None;
        if let [first, .., last] = each[..]
            && self.closed()
            && at_plane(u0)
            && at_plane(u1)
            && let ways = [[u0, first.over[1]], [last.over[0], u1]]
            && ways
                .iter()
                .all(|&w| one_place(self.reach(first.t, w), self.tol))
            && ((first.t <= u0 && last.t >= u1)
                || above(first.t).ok_or(Left::Sign)? != below(last.t).ok_or(Left::Sign)?)
        {
            each.pop();
            // the very point the first is at, where the control points there are one
            let same = last.over == [u1, u1]
                && first.t <= u0
                && self
                    .through(u0)
                    .zip(self.through(u1))
                    .is_some_and(|(i, j)| fine::one_point(self.sweep.generator, i, j));
            let [x, y] = ways.map(|w| match w {
                [a, b] if same && a == b => Some(0.0),
                _ => self.stands(first.t, w),
            });
            seam = Some(x.zip(y).map(|(x, y)| x.max(y)).ok_or(Left::Sign)?);
        }
        let mut met = Vec::with_capacity(each.len());
        for Found { t, over } in each {
            let reach = match seam.take() {
                Some(reach) => reach,
                None => self
                    .stands(t, whole(over, self.rounded(t, &stops)))
                    .ok_or(Left::Sign)?,
            };
            let open = reach > 0.0;
            // Where the rulings climb the crossing moves over `over`, and is on both surfaces: the
            // line is no farther from them than from it, so the two bounds are not added.
            let reach = if self.even() {
                reach
            } else {
                (reach + self.drift - self.gap(t)).max(0.0)
            };
            met.push(Met {
                t,
                reach,
                open,
                rim: false,
            });
        }
        Ok(met)
    }

    /// Where the crossing answered at `t` may be. At a knot or an end the search answers one that
    /// is there only to the heights' rounding: it is somewhere up to where the height is proved off
    /// the plane, on each side, or up to the next of `stops`. So is any where the rulings are not
    /// each at one height ([`Self::even`]): it moves along them. Anywhere else, and where the
    /// generator is on the plane there to the last bit, at `t`.
    fn rounded(&self, t: f64, stops: &[f64]) -> [f64; 2] {
        let [u0, u1] = self.sweep.u;
        let broken =
            !self.even() || t <= u0 || t >= u1 || self.sweep.generator.knots().contains(&t);
        if !broken || self.on_plane(t) {
            return [t, t];
        }
        let upto = |to: Option<f64>| {
            to.map_or(t, |x| match 0.5 * (x + t) {
                m if self.place([m, m]).side().is_some() => self.off_until(m, t),
                _ => x,
            })
        };
        let stops = || stops.iter().copied();
        [
            upto(stops().filter(|&x| x < t).reduce(f64::max)),
            upto(stops().filter(|&x| x > t).reduce(f64::min)),
        ]
    }

    /// The side of the plane the generator is on between two places it may meet it at, next to
    /// each other, where that is proved.
    fn side_between(&self, a: f64, b: f64) -> Option<bool> {
        let m = 0.5 * (a + b);
        self.place([m, m]).side()
    }
}

/// How far a point of the rational curve `c` as it is evaluated, its stored numerators over its
/// weights, may be from the one its control points give: an enclosure over a range may read either.
/// Each is the same combination of its control points, so no farther than those two are apart.
fn loose(c: &NurbsCurve<3>) -> f64 {
    let (Some(ws), Some(hs)) = (c.weights(), c.weighted_points()) else {
        return 0.0;
    };
    let off = |((q, h), w): ((&[f64; 3], &[f64; 3]), &f64)| {
        let each = q.iter().zip(h);
        each.map(|(&q, &h)| (Ivl::from(h) / Ivl::from(*w) - Ivl::from(q)).mag())
            .fold(0.0, f64::max)
    };
    c.points()
        .iter()
        .zip(hs)
        .zip(ws)
        .map(off)
        .fold(0.0, f64::max)
}

/// What `sweep` adds to its generator's height along `n`, over all of its `v`: 0 to the bit where it
/// runs square to `n` to the bit.
fn climb(sweep: &Sweep<'_>, n: Vec3) -> Ivl {
    let e = sweep.along;
    let [v0, v1] = sweep.v;
    let c = fine::dot([e.x, e.y, e.z], n) * Ivl::new(v0, v1);
    // an enclosure widens zero by some 1e-300
    if c.mag() <= 1e-280 { Ivl::from(0.0) } else { c }
}

/// At most how far along `n` a net's rulings are from the first row's points moved along the sweep.
/// A side of the plane told with the heights widened by that and by the [`climb`] is every ruling's,
/// whole. 0 where the rows are the same along `n` to the bit, and for an extrusion.
///
/// Two things part them. The rows' control points, where the net is evaluated (the stored
/// numerators over the weights). And the weights: where those of one row are not the first's times
/// one number, that row's points are other combinations of its control points. With `w_ij = r_j (1 +
/// d) w_i0`, `|d| <= D`, the combination's coefficients differ by at most `2 D / (1 - D)` in sum, and
/// their differences sum to zero, so the height by `D / (1 - D)` times the control heights' range
/// (t2's control: control heights alike in both rows, a weight one float off, and the plane between
/// what the two rows reach).
fn lean(sweep: &Sweep<'_>, n: Vec3) -> f64 {
    let Some(net) = sweep.net else { return 0.0 };
    let (rows, weights) = (
        net.weighted_points().unwrap_or_else(|| net.points()),
        net.weights(),
    );
    let (count, cols, axis) = if sweep.swapped {
        (rows.ncols(), rows.nrows(), ParamAxis::U)
    } else {
        (rows.nrows(), rows.ncols(), ParamAxis::V)
    };
    let part = |[x, y, z]: [Ivl; 3]| x * Ivl::from(n.x) + y * Ivl::from(n.y) + z * Ivl::from(n.z);
    let at = |i: usize, j: usize| {
        let (r, c) = if sweep.swapped { (j, i) } else { (i, j) };
        let w = weights.map_or(Some(1.0), |w| w.get(r, c).copied())?;
        Some((*rows.get(r, c)?, w))
    };
    let e = sweep.along;
    let climb = fine::dot([e.x, e.y, e.z], n);
    // of degree one: the rows' places are the knots between the doubled ends
    let places = net.knots(axis);
    let far = |i: usize, j: usize| -> Option<f64> {
        let ((p, x), (q, y)) = (at(i, 0)?, at(i, j)?);
        if x == 1.0 && y == 1.0 {
            let [to, from] = [*places.get(j + 1)?, *places.get(1)?];
            return Some(fine::slipped([p, q], [e.x, e.y, e.z], [from, to], n).mag());
        }
        let d: [Ivl; 3] = core::array::from_fn(|k| match (p.get(k), q.get(k)) {
            (Some(p), Some(q)) if p == q && x == y => Ivl::from(0.0),
            (Some(&p), Some(&q)) => Ivl::from(q) / Ivl::from(y) - Ivl::from(p) / Ivl::from(x),
            _ => Ivl::whole(),
        });
        let up = Ivl::from(*places.get(j + 1)?) - Ivl::from(*places.get(1)?);
        Some((part(d) - climb * up).mag())
    };
    // The weights of the point `i` at the row `j` over the first row's.
    let ratio = |i: usize, j: usize| -> Option<Ivl> {
        let ((_, x), (_, y)) = (at(i, 0)?, at(i, j)?);
        Some(if x == y {
            Ivl::from(1.0)
        } else {
            Ivl::from(y) / Ivl::from(x)
        })
    };
    let one = Ivl::from(1.0);
    // How far the ratios of the row `j` are from the first of them, and that from 1.
    let turned = |i: usize, j: usize| -> Option<[f64; 2]> {
        let (r, o) = (ratio(i, j)?, ratio(0, j)?);
        let apart = if r == one && o == one {
            0.0
        } else {
            (r / o - one).mag()
        };
        Some([apart, if r == one { 0.0 } else { (r - one).mag() }])
    };
    let each = || (0..count).flat_map(|i| (1..cols).map(move |j| (i, j)));
    let most = each()
        .map(|(i, j)| far(i, j).unwrap_or(f64::INFINITY))
        .fold(0.0, f64::max);
    let [apart, off] = each()
        .map(|(i, j)| turned(i, j).unwrap_or([f64::INFINITY; 2]))
        .fold([0.0_f64, 0.0_f64], |[a, b], [c, d]| [a.max(c), b.max(d)]);
    // an enclosure widens zero by some 1e-300
    let most = if most <= 1e-280 { 0.0 } else { most };
    if off == 0.0 {
        return most;
    }
    if off >= 0.5 {
        return f64::INFINITY;
    }
    // The control heights' range, over every row: about the first, so that no origin enters.
    let first = at(0, 0);
    let height = |i: usize, j: usize| -> Option<Ivl> {
        let ((p, x), (q, y)) = (first?, at(i, j)?);
        Some(part(core::array::from_fn(|k| match (p.get(k), q.get(k)) {
            (Some(&p), Some(&q)) => Ivl::from(q) / Ivl::from(y) - Ivl::from(p) / Ivl::from(x),
            _ => Ivl::whole(),
        })))
    };
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for (i, j) in (0..count).flat_map(|i| (0..cols).map(move |j| (i, j))) {
        let h = height(i, j).unwrap_or(Ivl::whole());
        (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
    }
    let share = Ivl::from(apart) / (one - Ivl::from(apart));
    // Between two rows of other weights a point is not where the sweep's parameter puts it: along the
    // sweep by at most `off / (1 - off)` of the way.
    let slid = Ivl::from(off) / (one - Ivl::from(off));
    let long = match (places.get(1), places.get(cols)) {
        (Some(&a), Some(&b)) => Ivl::from(b) - Ivl::from(a),
        _ => Ivl::whole(),
    };
    let moved = share * (Ivl::from(hi) - Ivl::from(lo)) + slid * (climb * long);
    (Ivl::from(most) + Ivl::new(0.0, moved.mag())).hi
}

/// The runs of whole spans of `sweep`'s generator inside `[a, b]` (cut at the range's ends
/// where those are the extent's) whose own Bézier points are within `room` of the plane `(n, p0)`, rounding
/// added (positive weights: the span lies in their hull), and whose polynomial piece (`pieces`, of the
/// generator) is told to have none farther off. The first is the proof. The second takes spans away alone: by
/// the piece the strips are the same wherever the wall's seam or a knot put into it lies, where by
/// each span's own points the same wall would lie along the plane farther or less far. Where the piece's points
/// are too rough to tell, the spans' own decide. A polynomial or rational span
/// within the plane over a stretch is within it everywhere, so a stretch of the generator
/// in the plane is whole spans. `None` for a weight that is not positive, and for a span that
/// the rounding of the coordinates leaves in doubt.
fn lying(
    sweep: &Sweep<'_>,
    pieces: &WholePieces,
    (n, p0): (Vec3, Point3),
    room: f64,
    [a, b]: [f64; 2],
) -> Option<Vec<[f64; 2]>> {
    let c = sweep.generator;
    let [u0, u1] = sweep.u;
    let knots = c.knots();
    let mut cuts: Vec<f64> = Vec::new();
    if a <= u0 {
        cuts.push(u0);
    }
    cuts.extend(
        knots
            .iter()
            .copied()
            .filter(|&k| a <= k && k <= b && u0 <= k && k <= u1),
    );
    if b >= u1 {
        cuts.push(u1);
    }
    cuts.dedup();
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2) {
        let [s, t] = *w else { continue };
        if s >= t {
            continue;
        }
        // how far off the plane a point is, and the rounding of that
        let height = |([x, y, z, w], [ex, ey, ez, ew]): &Hb| {
            let least = w - ew;
            if least.is_nan() || least <= 0.0 {
                return None;
            }
            let q = Point3::new(x / w, y / w, z / w);
            // The coordinates the normal does not read are not in the height, nor their
            // rounding: a slide along the plane changes nothing here (PF7486).
            let slack: f64 = [
                (n.x, q.x, p0.x, ex),
                (n.y, q.y, p0.y, ey),
                (n.z, q.z, p0.z, ez),
            ]
            .iter()
            .map(|(n, q, o, e)| {
                let stored = REL_SLACK * ((q - o).abs() + q.abs() + o.abs());
                n.abs() * (stored + (*e + q.abs() * ew) / least)
            })
            .sum();
            Some((n.dot(q - p0).abs(), slack))
        };
        let of = pieces.over([s, t])?;
        let mut off = false;
        for q in of.whole {
            let ([_, _, _, w], _) = q;
            if w.is_nan() || *w <= 0.0 {
                return None;
            }
            off |= height(q).is_some_and(|(h, slack)| h - slack > room);
        }
        if off {
            continue;
        }
        let (mut within, mut may) = (true, true);
        for q in of.own {
            let (h, slack) = height(q)?;
            within &= h + slack <= room;
            may &= h <= room + slack;
        }
        if may && !within {
            // in the plane or beside it, by less than the rounding tells
            return None;
        }
        if !within {
            continue;
        }
        match runs.last_mut() {
            Some(r) if r[1] == s => r[1] = t,
            _ => runs.push([s, t]),
        }
    }
    Some(runs)
}

/// A span: its ends and its weighted heights over a plane.
type Span = (f64, f64, Vec<Hb>);

/// The heights of `c` over the plane `(n, p0)`, span by span, from the points as stored, and how far off
/// it a height within the rounding of the coordinates may be ([`rounding`], no more than `room`).
/// `None` for a weight that is not positive.
fn heights(c: &NurbsCurve<3>, n: Vec3, p0: Point3, room: f64) -> Option<(Vec<Span>, f64)> {
    // weighted where the generator has weights
    let stored = c.weighted_points().unwrap_or_else(|| c.points());
    let net: Vec<Hb> = stored
        .iter()
        .enumerate()
        .map(|(i, q)| {
            let w = c.weights().map_or(Some(1.0), |w| w.get(i).copied())?;
            Some(point(height((p0, n), q, w)?, w))
        })
        .collect::<Option<_>>()?;
    let off = rounding(n, p0, c.points()).min(room);
    Some((spans(c.knots(), c.degree(), &net), off))
}

/// The share of the span `next` of `c`, from the knot it has in common with the span `flat`, over which
/// `c` is within the rounding of the plane `(n, p0)`, `flat` being in the plane as stored. `None` where
/// `flat` is not, or `c` does not leave within `next`.
fn level(
    c: &NurbsCurve<3>,
    (n, p0): (Vec3, Point3),
    room: f64,
    [flat, next]: [[f64; 2]; 2],
) -> Option<f64> {
    let (all, off) = heights(c, n, p0, room)?;
    let back = next[1] <= flat[0];
    let read = |[a, b]: [f64; 2]| {
        let (_, _, net) = all.iter().find(|(s, t, _)| [*s, *t] == [a, b])?;
        parting::Heights::new(net, back)
    };
    let (inside, beyond) = (read(flat)?, read(next)?);
    (inside.within(1.0, off) && !beyond.within(1.0, off)).then(|| beyond.reach(off))
}

/// The least and the greatest height over the plane `(n, p0)` of the control points of the spans
/// of `sweep`'s generator that meet its range, rounding included: the generator lies between them
/// (positive weights: it lies in their hull). `None` for a weight that is not positive, or a height
/// that is not finite.
pub(super) fn heights_over(sweep: &Sweep<'_>, n: Vec3, p0: Point3) -> Option<[f64; 2]> {
    let c = sweep.generator;
    let [u0, u1] = sweep.u;
    let p = c.degree();
    let knots = c.knots();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (i, q) in c.points().iter().enumerate() {
        let (Some(&a), Some(&b)) = (knots.get(i), knots.get(i + p + 1)) else {
            return None;
        };
        if b <= u0 || a >= u1 {
            continue;
        }
        if let Some(w) = c.weights().and_then(|w| w.get(i))
            && !(*w > 0.0 && w.is_finite())
        {
            return None;
        }
        let q = Point3::new(q[0], q[1], q[2]);
        let h = n.dot(q - p0);
        let slack = REL_SLACK * ((q - p0).length() + q.to_vec().length() + p0.to_vec().length());
        // `min` and `max` pass over what is no number
        if !(h.is_finite() && slack.is_finite()) {
            return None;
        }
        lo = lo.min(h - slack);
        hi = hi.max(h + slack);
    }
    Some([lo, hi])
}

/// Whether the spans of `sweep`'s generator that meet its range are on one side of the plane
/// `(n, p0)`, more than `gap` from it ([`heights_over`]).
fn apart(sweep: &Sweep<'_>, n: Vec3, p0: Point3, gap: f64) -> bool {
    heights_over(sweep, n, p0).is_some_and(|[lo, hi]| lo > gap || hi < -gap)
}

/// The parameters `[va, vb]` within `[v0, v1]` where the plane-uv line `q + v ev` is inside
/// `pe` (sides included), or `None` where it misses (Liang and Barsky). A line along a
/// side is inside up to `slack` past it (on the side to rounding); across a side the cut
/// is exact.
fn clip_line(
    q: Point2,
    ev: Vec2,
    [v0, v1]: [f64; 2],
    pe: &Extent2d,
    slack: f64,
) -> Option<[f64; 2]> {
    let (lo, hi) = (pe.min(), pe.max());
    let (mut a, mut b) = (v0, v1);
    for (x, dx, l, h) in [(q.x, ev.x, lo.x, hi.x), (q.y, ev.y, lo.y, hi.y)] {
        if dx == 0.0 {
            if !(l - slack <= x && x <= h + slack) {
                return None;
            }
            continue;
        }
        let (s, t) = ((l - x) / dx, (h - x) / dx);
        let (s, t) = if s <= t { (s, t) } else { (t, s) };
        a = a.max(s);
        b = b.min(t);
    }
    (a <= b && a.is_finite() && b.is_finite()).then_some([a, b])
}

pub(in crate::analytic) mod beside;
pub(in crate::analytic) mod fine;
mod onward;
#[cfg(test)]
mod tests;
