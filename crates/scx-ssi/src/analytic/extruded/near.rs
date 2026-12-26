// Written for solidcorex. Apache-2.0.
//! Where a wall of straight rulings comes within a tolerance of a plane along a stretch of one
//! (PF7300): a cylinder, an extrusion, or a net that is an extrusion's ([`super::ruled_by`]).
//!
//! The height of `G(u) + v E` over the plane is `f(u) + v (n . E)`: the ruling nearest the plane
//! at one `v` is nearest at each, so the nearest rulings are where `f` turns, and how near each is
//! changes linearly along it. A wall leaning a hair has no section with the plane and still lies
//! within the tolerance of it over a part of its length, which the section's answer does not say.
//!
//! What is given is where to look: a caller that states a contact reads the height of the wall's
//! own point there.

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Curve, Property, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Definition, Generator, Plane, Surface};

use super::super::clip::{Axes, step_bounds};
use super::{REL_SLACK, Sweep, parallel, ruled_by};
use crate::analytic::{NearRuling, TANGENT_SINE};

/// The pieces the search for the turns of one generator may look at.
const PIECE_BUDGET: u64 = 4000;

/// What part of its length a ruling climbs at least where [`only_spots`] may answer: over the half
/// its argument needs, by far more than the climb rounds.
const CLIMB: f64 = 0.6;

/// The halvings that place a parameter to its own precision.
const HALVINGS: usize = 60;

/// The stretches of `wall`'s rulings over `se` within `tol` of `plane` ([`NearRuling`]), each
/// longer than the wall is wide there; none for a wall of another kind, and none where the turns
/// of its generator are not found.
pub(in crate::analytic) fn near_rulings(
    wall: &Surface,
    se: &Extent2d,
    plane: &Plane,
    tol: f64,
) -> Vec<NearRuling> {
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    match wall {
        Surface::Cylinder(k) => on_cylinder(k, se, (n, p0), tol),
        Surface::Nurbs(net) => ruled_by(net, se, |sweep| {
            on_sweep(sweep, (n, p0), tol, &mut Budget::new(PIECE_BUDGET))
        })
        .unwrap_or_default(),
        Surface::Procedural(p) => {
            let Definition::Extrusion(e) = p.definition() else {
                return Vec::new();
            };
            let c = match e.generator() {
                Generator::Nurbs(c) => Some(c),
                Generator::Conic { .. } => e.generator_nurbs().map(Arc::new),
                _ => None,
            };
            c.and_then(|c| {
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
                on_sweep(&sweep, (n, p0), tol, &mut Budget::new(PIECE_BUDGET))
            })
            .unwrap_or_default()
        }
        _ => Vec::new(),
    }
}

/// The part of `[v0, v1]` where the height `f + v k` is within `tol` of 0, and the least it is
/// from 0 there; `None` where there is none.
fn stretch(f: f64, k: f64, [v0, v1]: [f64; 2], tol: f64) -> Option<([f64; 2], f64)> {
    let ends = if k == 0.0 {
        [v0, v1]
    } else {
        let (x, y) = ((-tol - f) / k, (tol - f) / k);
        [v0.max(x.min(y)), v1.min(x.max(y))]
    };
    let [a, b] = ends;
    let (ha, hb) = (f + a * k, f + b * k);
    let within = a <= b && ha.abs().min(hb.abs()) <= tol * (1.0 + 1e-9);
    // signed: the height nearest 0, 0 where it changes sign
    let least = if ha * hb <= 0.0 {
        0.0
    } else if ha.abs() <= hb.abs() {
        ha
    } else {
        hb
    };
    within.then_some((ends, least))
}

/// [`near_rulings`] of a cylinder: its two generators farthest to either side of the axis.
fn on_cylinder(k: &Cylinder, se: &Extent2d, (n, p0): (Vec3, Point3), tol: f64) -> Vec<NearRuling> {
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let [nx, ny, nz] = axes.local_vec(n);
    let s = fmath::hypot(nx, ny);
    let ([u0, u1], heights) = step_bounds(|p| k.to_step(p), se);
    let own = |angle: f64| k.arcs().parameter(angle);
    let mut out = Vec::new();
    if s == 0.0 {
        return out;
    }
    let axis = n.dot(axes.o - p0);
    for side in [1.0, -1.0] {
        let Some((v, least)) = stretch(axis + side * r * s, nz, heights, tol) else {
            continue;
        };
        // `d` from the generator the height is `r s (1 - cos d)` nearer the axis's
        let room = ((tol + side * least) / (r * s)).clamp(0.0, 2.0);
        let half = fmath::acos(1.0 - room);
        let width = r * fmath::sin(half.min(0.25 * TAU));
        if v[1] - v[0] <= 2.0 * width {
            continue;
        }
        let at = fmath::atan2(side * ny, side * nx);
        let mut u = at + TAU * ((u0 - half - at) / TAU).ceil();
        while u <= u1 + half {
            let strip = [(u - half).max(u0), (u + half).min(u1)];
            let low = u.clamp(u0, u1);
            out.push(NearRuling {
                across: [0.5 * (strip[0] + low), low, 0.5 * (low + strip[1])].map(own),
                strip: strip.map(own),
                along: v,
                swapped: false,
                width,
            });
            u += TAU;
        }
    }
    out
}

/// Whether no ruling of a sweep, `curve` its generator, is within `tol` of the plane for longer
/// than the wall is wide there, seen before any turn is looked for (PF8793): the end of a leaning
/// or a square wall. `k` is what a ruling climbs by unit parameter and `lo`, `hi` hold the
/// generator's heights.
///
/// A ruling that climbs at least half its length is within the tolerance over at most `4 tol` of
/// it. Where the generator's heights differ by no more than the tolerance, a ruling that reaches
/// the plane has the whole generator within the tolerance beside it: the wall there is at least
/// half as wide as two points of the generator are apart, so `4 tol` between two will do. One that
/// ends before the plane, `m` within the tolerance, goes on for `2 m` at most, and is `m` wide or
/// as wide as the generator. What is asked leaves room for rounding: [`CLIMB`] of the length, and
/// `8 tol` between two points besides what their places round by.
///
/// The turns of such a generator are the ones that cost: flat but for rounding, as a wall's end
/// is once its body is turned, its height turns nowhere the search can show, and it runs through
/// [`PIECE_BUDGET`].
fn only_spots(curve: &Curve, sweep: &Sweep<'_>, k: f64, [lo, hi]: [f64; 2], tol: f64) -> bool {
    let [u0, u1] = sweep.u;
    let (climb, length) = (k.abs(), sweep.along.length());
    // each asked so that a value that is no number declines
    let flat = climb.is_finite() && climb >= CLIMB * length && hi - lo <= tol;
    if !flat {
        return false;
    }
    // Only points of the generator over the range asked: past it a trimmed one may go on far. So
    // the last is read at `u1` itself, and each from the side of the range it is on.
    let first = curve.jet::<0>(u0, Approach::Above).point;
    // a closed generator's ends are one point
    [0.25, 0.5, 0.75]
        .map(|x| (u0 * (1.0 - x) + u1 * x).clamp(u0, u1))
        .into_iter()
        .chain([u1])
        .filter(|t| *t > u0)
        .any(|t| {
            let q = curve.jet::<0>(t, Approach::Below).point;
            let apart = (q - first).length();
            let room = REL_SLACK * (q.to_vec().length() + first.to_vec().length());
            apart.is_finite() && apart >= 8.0 * tol + room
        })
}

/// [`near_rulings`] of a sweep: the rulings where its generator's height turns, and its ends where
/// it is tangent to the plane. Turns next to each other within the tolerance are one place, since
/// the height between them is between theirs.
///
/// `None` where the turns are not found.
fn on_sweep(
    sweep: &Sweep<'_>,
    (n, p0): (Vec3, Point3),
    tol: f64,
    budget: &mut Budget,
) -> Option<Vec<NearRuling>> {
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let c = sweep.generator;
    let dom = c.domain();
    let k = n.dot(sweep.along);
    let climb = v0.abs().max(v1.abs()) * k.abs();
    // The wall stands up to `held` from the sweep read: a net that is none (a cone's) is not asked.
    let tol = tol - sweep.held;
    let asked =
        tol > 0.0 && dom.min() <= u0 && u1 <= dom.max() && u0 < u1 && v0 < v1 && climb.is_finite();
    if !asked {
        return None;
    }
    let heights = parallel::heights_over(sweep, n, p0);
    let gap = tol + climb + 2.0 * sweep.held;
    if heights.is_some_and(|[lo, hi]| lo > gap || hi < -gap) {
        return None;
    }
    let normal = n.normalized()?;
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let height = |t: f64| n.dot(curve.point(t) - p0);
    if heights.is_some_and(|h| only_spots(&curve, sweep, k, h, tol)) {
        return None;
    }
    let turns = curve
        .property_zeros(
            Extent1d::new(u0, u1)?,
            Property::Across(normal),
            EFF_ZERO,
            budget,
            &Stop::new(),
        )
        .ok()?;
    let flat = |t: f64, side| {
        let d = curve.jet::<1>(t, side).d[0];
        d.dot(n).abs() <= TANGENT_SINE * d.length()
    };
    // every place the height turns or ends, in order, and whether it may be a touch
    let mut places: Vec<(f64, bool)> = vec![(u0, flat(u0, Approach::Above))];
    places.extend(turns.iter().map(|z| match z {
        Zero::At(t) | Zero::Near(t) => (*t, true),
        Zero::Along(e) => (0.5 * (e.min() + e.max()), true),
    }));
    places.push((u1, flat(u1, Approach::Below)));
    let near: Vec<Option<([f64; 2], f64)>> = places
        .iter()
        .map(|&(t, may)| stretch(height(t), k, sweep.v, tol).filter(|_| may))
        .collect();

    let mut out = Vec::new();
    let mut i = 0;
    while i < places.len() {
        let from = i;
        i += 1;
        if near.get(from)?.is_none() {
            continue;
        }
        while near.get(i).is_some_and(Option::is_some) {
            i += 1;
        }
        let (&(t, _), &(v, least)) = (from..i)
            .filter_map(|j| Some((places.get(j)?, near.get(j)?.as_ref()?)))
            .min_by(|x, y| x.1.1.abs().total_cmp(&y.1.1.abs()))?;
        // as far as the wall is within the tolerance where this ruling is nearest the plane
        let shift = least - height(t);
        let within = |x: f64| (height(x) + shift).abs() <= tol;
        let reach = |mut inside: f64, beyond: Option<&(f64, bool)>| {
            let Some(&(mut outside, _)) = beyond else {
                return inside;
            };
            if within(outside) {
                return outside;
            }
            for _ in 0..HALVINGS {
                let m = 0.5 * (inside + outside);
                if within(m) {
                    inside = m;
                } else {
                    outside = m;
                }
            }
            inside
        };
        let before = from.checked_sub(1).and_then(|j| places.get(j));
        let strip = [
            reach(places.get(from)?.0, before),
            reach(places.get(i - 1)?.0, places.get(i)),
        ];
        let q = curve.point(t);
        // read between the ends too: a closed generator lying along the plane ends where it starts
        let mut over = vec![strip[0]];
        over.extend((from..i).filter_map(|j| Some(places.get(j)?.0)));
        over.push(strip[1]);
        let middles: Vec<f64> = over
            .windows(2)
            .map(|w| 0.5 * w.iter().sum::<f64>())
            .collect();
        let width = over
            .iter()
            .chain(&middles)
            .map(|&x| (curve.point(x) - q).length())
            .fold(0.0, f64::max);
        if (v[1] - v[0]) * sweep.along.length() <= 2.0 * width {
            continue;
        }
        out.push(NearRuling {
            across: [0.5 * (strip[0] + t), t, 0.5 * (t + strip[1])],
            strip,
            along: v.map(|v| v + sweep.v_at),
            swapped: sweep.swapped,
            width,
        });
    }
    Some(out)
}

#[cfg(test)]
mod tests;
