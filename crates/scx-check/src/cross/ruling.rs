// Written for solidcorex. Apache-2.0.
//! A planar shared trim can separate a cylindrical round from a
//! spline corner, even at a pole where the spline collapses.
//! A monotone radial coordinate also covers nonplanar trims.

pub(super) mod sections;

use scx_brep::{EdgeId, EdgeShape, Face, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    extent2d::Extent2d,
    frame::Sense,
    interval::Ivl,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Surface,
    patch::{Jet1, Patch, pieces_met},
};

// The scan and the general intersector spend one pair share. A miss
// still pays for every visited span, hull and gap subdivision. The
// optional proof alone cannot distinguish a miss from a refused tick.
pub(super) fn scan(
    budget: &mut Budget,
    stop: &Stop,
    proof: impl FnOnce(&mut Budget) -> Option<()>,
) -> Result<bool, super::Halt> {
    let found = proof(budget).is_some();
    stop.check().map_err(|_| super::Halt::Cancelled)?;
    if budget.used() > budget.limit() {
        return Err(super::Halt::Exhausted);
    }
    Ok(found)
}

/// A blend beyond the end of a cylinder (#798). Read the cylinder's
/// axial extent on the trim itself: pulling a space arc's box through
/// a tilted frame can carry the cylinder far past its end. Cut only
/// the usual wide rim strips, leaving a side near a seam whole.
/// The blend is kept whole, including any continuation of its net.
/// A common point outside the strips must project into both intervals
/// after widening by the travel past the net. A strict gap rules it out.
/// Only used at a shared edge, where there is no shell contact to test.
pub(super) fn past_end(
    [(a, wa), (b, wb)]: [(Face<'_>, f64); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    use std::{collections::BTreeMap, sync::Arc};

    let (wall, wide, patch, net) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(_), Surface::Procedural(p)) => (a, wa, b, p.exact_shared_net()?),
        (Surface::Procedural(p), Surface::Cylinder(_)) => (b, wb, a, p.exact_shared_net()?),
        _ => return None,
    };
    // Each read of a face's box below runs through its trims without a poll.
    for face in [wall, patch] {
        trims_read(face.uses().map(Use::geom), &mut paid(budget, stop))?;
    }
    let uv = wall.uv_enclosure_within(budget, stop).ok()??;
    let s = wall.surface();
    let axes = super::band::axis_speeds(s, uv)?;
    let cut = super::inner(wall, s, uv, Some(&axes), 0., wide, (wide, &[], &[]))?;
    stop.check().ok()?;
    let whole = patch.uv_whole()?;
    let on = whole.intersect(net.domain())?;
    // no width either way leaves no span of the net to read, and shows no gap
    if on.min().x >= on.max().x || on.min().y >= on.max().y {
        return None;
    }
    let surface = Surface::Nurbs(Arc::clone(net));
    // perf: a round that runs along the wall, not past its end, has its middle beside what is left
    // of the wall: no gap along the axis, told by one point and not by every hull of its net.
    if let Surface::Cylinder(c) = s {
        let f = c.frame();
        let at = (surface.point(on.mid()) - f.origin()).dot(f.z().as_vec()) * c.sense().sign();
        if cut.y_min() <= at && at <= cut.y_max() {
            return None;
        }
    }
    let off = {
        let mut pay = paid(budget, stop);
        overhang(&surface, whole, on, &mut || pay(1))?
    };
    super::apart_along_axis(
        [s, &surface],
        [cut, on],
        off,
        &mut BTreeMap::new(),
        budget,
        stop,
    )
    .ok()?
    .then_some(())
}

/// Polls `stop`, then charges `budget` for the work that follows.
fn paid<'a>(budget: &'a mut Budget, stop: &'a Stop) -> impl FnMut(u64) -> Option<()> + 'a {
    move |work| {
        stop.check().ok()?;
        budget.charge(work).ok()
    }
}

/// The most a face's trims may take to read for [`past_end`], in [`trims_read`]'s units: each read of
/// them is one run with no poll. Far more than a round's or a corner's own trims.
const MOST_TRIMS: u64 = 4096;

/// Pays for the trims `uses`, each as it is reached: one, and a spline's knots times the points a
/// span reads. `None` past [`MOST_TRIMS`], the rest neither counted nor read, and where `charge`
/// refuses.
fn trims_read<'a>(
    uses: impl Iterator<Item = &'a UseGeom>,
    charge: &mut impl FnMut(u64) -> Option<()>,
) -> Option<()> {
    let spline = |knots: usize, degree: usize| (knots as u64).saturating_mul(degree as u64 + 1);
    let mut left = MOST_TRIMS;
    for geom in uses {
        let size = match geom {
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(c),
                ..
            } => spline(c.knots().len(), c.degree()),
            UseGeom::Pcurve {
                curve: Curve2::OnChart(c),
                ..
            } => match c.curve() {
                Curve::Nurbs(n) => spline(n.knots().len(), n.degree()),
                _ => 0,
            },
            _ => 0,
        };
        let size = size.saturating_add(1);
        // one unit to have looked at a trim too large to read
        charge(if size > left { 1 } else { size })?;
        left = left.checked_sub(size)?;
    }
    Some(())
}

/// At most how far a point of the net `s` over `whole` is from one over `on`, the part of `whole` in
/// its domain: zero where they are one. `None` for a net with a period.
///
/// A trim can pass an open end by a rounding. Follow the end polynomial back to the domain, one
/// coordinate at a time, and bound its speed over the continuation too. Extending the homogeneous
/// net first multiplies its rounding by the reach of the placed points when it is converted back to
/// mm. The speeds are read a knot rectangle at a time ([`cells`]), each paid for by `step` and read
/// once: one whose weights are not proved positive as it stands is not cut, and leaves no bound.
fn overhang(
    s: &Surface,
    whole: Extent2d,
    on: Extent2d,
    step: &mut impl FnMut() -> Option<()>,
) -> Option<f64> {
    if whole == on {
        return Some(0.);
    }
    let Surface::Nurbs(net) = s else { return None };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&axis| net.period(axis).is_some())
    {
        return None;
    }
    let (mut du, mut dv) = (0f64, 0f64);
    cells(s, &whole, step, |jet| {
        let [u, v] = [jet.su, jet.sv].map(|d| d.norm().hi);
        // a bound not finite, or no number, is none
        if !(u.is_finite() && v.is_finite()) {
            return None;
        }
        (du, dv) = (du.max(u), dv.max(v));
        Some(())
    })?;
    let past = |x: Extent1d, y: Extent1d| {
        (Ivl::from(y.min()) - Ivl::from(x.min())).hull(Ivl::from(x.max()) - Ivl::from(y.max()))
    };
    let u = past(whole.x_interval(), on.x_interval());
    let v = past(whole.y_interval(), on.y_interval());
    let off = (u * Ivl::from(du) + v * Ivl::from(dv)).hi;
    off.is_finite().then_some(off)
}

/// Squared length of the rational trigonometric pair, enclosing
/// all four rounded rotations of the cylinder's unit quarter.
pub(super) fn arc_scale(c: &scx_surface::Cylinder) -> Option<Ivl> {
    let arcs = c.arcs();
    let mut r = None;
    for k in 0..4 {
        let t = (f64::from(k) + 0.5) * arcs.span();
        let (p, q) = arcs.cos_sin(Ivl::from(t), arcs.piece(t, scx_nurbs::Approach::Above));
        let m = p.square() + q.square();
        r = Some(r.map_or(m, |v: Ivl| v.hull(m)));
    }
    r
}

/// Width of |(P-O) x Z| on the cylinder. Do not assume the stored frame
/// is orthonormal. Each rational quarter rotates a unit pair by its
/// rounded midpoint pair, whose squared length is constant on the arc.
fn radial_width(c: &scx_surface::Cylinder) -> Option<Ivl> {
    let f = c.frame();
    let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| v.as_vec().map(Ivl::from));
    let (a, b) = (x.cross(z), y.cross(z));
    let one = Ivl::from(1.);
    let err = Ivl::from((a.dot(a) - one).mag()) + Ivl::from((b.dot(b) - one).mag());
    let delta = err + Ivl::from(2.) * Ivl::from(a.dot(b).mag());
    let rho = arc_scale(c)?;
    let bound = (rho * (one + Ivl::new(-delta.hi, delta.hi))).sqrt() * Ivl::from(c.radius().mm());
    (bound.is_finite() && bound.lo > 0.).then_some(bound)
}

/// A line on each of two parallel cylinders can miss either patch in
/// angle alone. Prove that for both lines at once, independently of
/// their length and the conditioning of the fitted intersection.
pub(super) fn separate_generators(
    [a, b]: [Face<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let (Surface::Cylinder(c), Surface::Cylinder(k)) = (a.surface(), b.surface()) else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let other = k.frame().z().as_vec();
    if axis != other && axis != -other {
        return None;
    }
    let extent = |f: Face<'_>, own: &mut Budget| {
        let uv = f.uv_enclosure_within(own, stop).ok()??;
        Some(Ivl::new(uv.x_min(), uv.x_max()))
    };
    separate_turns(
        [(c, extent(a, budget)?), (k, extent(b, budget)?)],
        budget,
        stop,
    )
}

fn separate_turns(
    [(c, u), (k, v)]: [(&scx_surface::Cylinder, Ivl); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let axis = c.frame().z().as_vec();
    // Project with P -> (P - O) x Z, without assuming unit stored axes.
    // In this plane a common point has distances r and s from 0 and d.
    // Subtracting their squares gives its component along d. Both signs
    // of the other component must be excluded, possibly on different faces.
    let z = axis.map(Ivl::from);
    let o = c.frame().origin().map(Ivl::from).to_vec();
    let d = (k.frame().origin().map(Ivl::from).to_vec() - o).cross(z);
    let d2 = d.dot(d);
    if !d2.is_finite() || d2.lo <= 0. {
        return None;
    }
    let r2 = radial_width(c)?.square();
    let s2 = radial_width(k)?.square();
    let t = (r2 + d2 - s2) / (Ivl::from(2.) * d2);
    let h2 = (r2 / d2 - t.square()) / z.dot(z);
    if !h2.is_finite() || h2.lo <= 0. {
        return None;
    }
    let side = d.cross(z) * h2.sqrt();
    let mid = d * t;
    let mut left = [true, true];
    for (angle, wall, centre) in [
        (u, c, o),
        (v, k, k.frame().origin().map(Ivl::from).to_vec()),
    ] {
        // Solve for the coefficients of the two projected radial axes.
        // The entire angular interval is tested, across every quarter and seam.
        let f = wall.frame();
        let [x, y] = [f.x(), f.y()].map(|v| v.as_vec().map(Ivl::from).cross(z));
        let det = x.cross(y).dot(z) * Ivl::from(wall.radius().mm());
        if !det.is_finite() || det.mig() <= 0. {
            return None;
        }
        let coords = [mid + side, mid - side].map(|p| {
            let v = p - (centre - o).cross(z);
            (v.cross(y).dot(z) / det, x.cross(v).dot(z) / det)
        });
        let mut possible = [false; 2];
        let arcs = wall.arcs();
        let (mut lo, hi) = (angle.lo, angle.hi);
        if !angle.is_finite() || lo >= hi || hi - lo >= arcs.length() {
            return None;
        }
        for end in arcs.breaks(lo, hi)?.into_iter().chain([hi]) {
            stop.check().ok()?;
            budget.charge(1).ok()?;
            let piece = arcs.piece(lo, scx_nurbs::Approach::Above);
            if piece != arcs.piece(end, scx_nurbs::Approach::Below) {
                return None;
            }
            let (cos, sin) = arcs.cos_sin(Ivl::new(lo, end), piece);
            let apart =
                |a: Ivl, b: Ivl| a.is_finite() && b.is_finite() && (a.hi < b.lo || b.hi < a.lo);
            for (hit, (u, v)) in possible.iter_mut().zip(coords) {
                *hit |= !apart(u, cos) && !apart(v, sin);
            }
            lo = end;
        }

        for (keep, hit) in left.iter_mut().zip(possible) {
            *keep &= hit;
        }
    }
    (!left.into_iter().any(|hit| hit)).then_some(())
}

/// If distance from the axis is strictly monotone across a patch,
/// every crossing can be reached from its shared trim by walking across
/// one parameter. The trim need not be an isoparametric curve.
pub(super) fn radial_trim(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    let &[id] = shared else { return None };
    let (c, patch, n) = match (a.surface(), b.surface()) {
        (Surface::Cylinder(c), Surface::Nurbs(n)) => (c, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(c)) => (c, a, n),
        _ => return None,
    };
    if [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .any(|d| n.period(d).is_some())
    {
        return None;
    }
    let uv = patch.uv_cover()?;
    let mut step = || {
        stop.check().ok()?;
        budget.charge(1).ok()
    };
    let mut uses = patch.uses();
    let u = loop {
        step()?;
        let u = uses.next()?;
        if u.edge().id() == id {
            break u;
        }
    };
    let edge = u.edge();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pc,
        interval: on,
    } = u.geom()
    else {
        return None;
    };
    if interval != on || edge.fins().len() != 2 {
        return None;
    }
    let other = edge.uses().find(|v| v.face().id() != patch.id())?;
    if !matches!(other.geom(), UseGeom::Pcurve { interval: t, .. } if t == on) {
        return None;
    }
    // For every coordinate between the ends some trim point has
    // exactly that coordinate. Pay the distance to the closer end
    // for the part of the box past this guaranteed range.

    match pc {
        Curve2::Line(_) => {}
        Curve2::Nurbs(curve)
            if on.min() >= curve.domain().min() && on.max() <= curve.domain().max() => {}
        _ => return None,
    }
    let [p, q] = [on.min(), on.max()].map(|t| pc.point_over(Ivl::from(t)));
    let past = |lo: f64, hi: f64, a: Ivl, b: Ivl| {
        if !a.is_finite() || !b.is_finite() {
            return f64::INFINITY;
        }
        let low = Ivl::from(a.hi.min(b.hi)) - Ivl::from(lo);
        let high = Ivl::from(hi) - Ivl::from(a.lo.max(b.lo));
        0_f64.max(low.hi).max(high.hi)
    };
    let dx = past(uv.x_min(), uv.x_max(), p.x, q.x);
    let dy = past(uv.y_min(), uv.y_max(), p.y, q.y);
    let across_u = dy < dx;
    let excess = if across_u { dy } else { dx };
    let (drift, speed) = radial_rates(c, patch.surface(), &uv, across_u, &mut step)?;
    let z = c.frame().z().as_vec().map(Ivl::from);
    let end = Ivl::from(excess) * Ivl::from(speed);
    if !(end.is_finite() && end.hi < allowed) {
        return None;
    }
    // A genuine intersection and the cylinder trim both have radial
    // coordinate in r. The patch trim can differ by at most the sum
    // of the two certified lift gaps times the axis length.
    let r = radial_width(c)?;
    let g = Ivl::from(crate::gaps::joint_lift(u, zone, budget, stop)?);
    let h = Ivl::from(crate::gaps::joint_lift(other, zone, budget, stop)?);
    let scale = z.norm();
    let width = (Ivl::from(r.hi) - Ivl::from(r.lo)) / scale;
    let radial = width + g + h + end;
    // In cylindrical coordinates the squared distance is
    // (R1-R2)^2 + R1 R2 |u1-u2|^2 + (H1-H2)^2, u a unit radial
    // vector. Along the monotone path the length in (u,H), with
    // angular distances scaled by the minimum radius, is at most
    // drift times radial travel. The initial trim gap contributes
    // no more than its full length in that metric.
    let low = Ivl::from(r.lo) / scale - g - h - end;
    let high = Ivl::from(r.hi) / scale + g + h + end;
    if !(low.is_finite() && low.lo > 0.) {
        return None;
    }
    let sideways = (g + end + Ivl::from(drift) * radial) * high / low;
    let distance = ((width + h).square() + sideways.square()).sqrt();
    (distance.hi <= allowed).then_some(())
}

/// Bound transverse drift per unit radial travel, and speed in the
/// other parameter. Require a common strict radial sign on all spans.
/// Split each cell once to reduce dependency between position and tangent.
fn radial_rates(
    c: &scx_surface::Cylinder,
    surface: &Surface,
    uv: &Extent2d,
    across_u: bool,
    step: &mut impl FnMut() -> Option<()>,
) -> Option<(f64, f64)> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let frame = c.frame();
    let origin = frame.origin().map(Ivl::from);
    let z = frame.z().as_vec().map(Ivl::from);
    let mut drift = 0_f64;
    let mut speed = 0_f64;
    let mut range = None;
    let mut read = |j: Jet1| {
        let v = (j.p - Vec3::new(origin.x, origin.y, origin.z)).cross(z);
        let (across, along) = if across_u { (j.su, j.sv) } else { (j.sv, j.su) };
        let w = across.cross(z);
        let rate = v.dot(w);
        if !rate.is_finite() || rate.mig() <= 0. {
            return None;
        }
        let all = range.map_or(rate, |r: Ivl| r.hull(rate));
        if all.mig() <= 0. {
            return None;
        }
        range = Some(all);
        // Lagrange's identity bounds arc length per unit change
        // in radius without dividing independent speed extrema.
        let skew = v.cross(w);
        let square = |v: Vec3<Ivl>| v.x.square() + v.y.square() + v.z.square();
        let k = ((square(skew) + square(v) * across.dot(z).square()) / rate.square()).sqrt();
        let d = along.norm();
        if !k.is_finite() || !d.is_finite() {
            return None;
        }
        drift = drift.max(k.hi);
        speed = speed.max(d.hi);
        Some(())
    };
    rectangles(n, uv, |u, v| {
        let piece = Patch::at(surface, Point2::new(u.lo, v.lo))?;
        let half = |t: Ivl| {
            let m = t.lo.midpoint(t.hi);
            [Ivl::new(t.lo, m), Ivl::new(m, t.hi)]
        };
        for x in half(u) {
            for y in half(v) {
                step()?;
                read(piece.jet1_tight(x, y)?)?;
            }
        }
        Some(())
    })?;
    range?;
    Some((drift, speed))
}

/// Bound travel along a generator. For plane normal n and ruling
/// direction z the absolute rate per unit length is
/// |n.z| / (|n| |z|). A parallel ruling proves nothing.
fn travel(n: Vec3, z: Vec3, past: f64, reach: f64) -> Option<f64> {
    let n = n.map(Ivl::from);
    let z = z.map(Ivl::from);
    let dot = z.dot(n);
    let speed = dot.lo.max(-dot.hi);
    if !speed.is_finite() || speed <= 0. || !past.is_finite() || !reach.is_finite() {
        return None;
    }
    let along = (Ivl::from(past) + Ivl::from(reach)) * n.norm() * z.norm() / Ivl::from(speed);
    along.hi.is_finite().then_some(along.hi)
}

/// The point and first partials of `s` over `uv`, one knot rectangle
/// of a net at a time, each paid for before it is read. In particular
/// a refused tick must not first count or allocate the remaining grid.
fn cells(
    s: &Surface,
    uv: &Extent2d,
    step: &mut impl FnMut() -> Option<()>,
    mut read: impl FnMut(Jet1) -> Option<()>,
) -> Option<()> {
    let Surface::Nurbs(net) = s else {
        step()?;
        let (u, v) = (uv.x_interval(), uv.y_interval());
        let (u, v) = (Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max()));
        return read(Patch::new(s, uv)?.jet1_tight(u, v)?);
    };
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&k| net.period(k).is_some())
    {
        return cells_on_copies(s, net, uv, step, read);
    }
    rectangles(net, uv, |u, v| {
        step()?;
        read(Patch::at(s, Point2::new(u.lo, v.lo))?.jet1_tight(u, v)?)
    })
}

/// Visit each knot rectangle of a non-periodic surface.
fn rectangles(
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    mut visit: impl FnMut(Ivl, Ivl) -> Option<()>,
) -> Option<()> {
    let ends = |axis, lo, hi| {
        net.knot_vector(axis)
            .breakpoints_from(lo)
            .map(|(t, _)| t)
            .take_while(move |&t| t < hi)
            .filter(move |&t| t > lo)
            .chain([hi])
    };
    let mut u = uv.x_min();
    for x in ends(ParamAxis::U, u, uv.x_max()) {
        let mut v = uv.y_min();
        for y in ends(ParamAxis::V, v, uv.y_max()) {
            visit(Ivl::new(u, x), Ivl::new(v, y))?;
            v = y;
        }
        u = x;
    }
    Some(())
}

/// [`cells`] of a net with a period: cut at the lines of every copy `uv` meets, not at the net's own
/// knots alone, which past the cut are none of its lines (row `PF8464`). A copy's lines are rounded
/// as written, so a cell there is read through every span it may meet, each paid for.
fn cells_on_copies(
    s: &Surface,
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    step: &mut impl FnMut() -> Option<()>,
    mut read: impl FnMut(Jet1) -> Option<()>,
) -> Option<()> {
    let mut u = uv.x_min();
    let across = net.knot_lines(ParamAxis::U, u, uv.x_max())?.map(|k| k.at);
    for x in across.chain([uv.x_max()]) {
        let mut v = uv.y_min();
        let along = net.knot_lines(ParamAxis::V, v, uv.y_max())?.map(|k| k.at);
        for y in along.chain([uv.y_max()]) {
            let (iu, iv) = (Ivl::new(u, x), Ivl::new(v, y));
            for _ in 0..pieces_met(s, iu, iv)? {
                step()?;
            }
            let jet = Patch::jet1_tight_over_pieces(s, iu, iv, &mut Budget::unlimited());
            read(jet.ok()??)?;
            v = y;
        }
        u = x;
    }
    Some(())
}

/// Along a parameter line of a blend with strictly monotone signed
/// height, a height change of h takes at most h |n| sup |S'| / inf
/// |n.S'| of arc length. Either parameter direction that `along` still
/// allows ([`joins`]) suffices. Require continuity in that direction,
/// and stay inside the exact placed net.
fn along_blend(
    s: &Surface,
    wall: Face<'_>,
    n: Vec3,
    along: [bool; 2],
    step: &mut impl FnMut() -> Option<()>,
) -> Option<Ivl> {
    let Surface::Nurbs(net) = s else { return None };
    let uv = wall.uv_box()?;
    let domain = net.domain();
    if !(domain.min().x <= uv.min().x
        && uv.max().x <= domain.max().x
        && domain.min().y <= uv.min().y
        && uv.max().y <= domain.max().y)
    {
        return None;
    }
    let mut jet: Option<Jet1> = None;
    cells(s, &uv, step, |piece| {
        jet = Some(jet.map_or(piece, |h| h.hull(&piece)));
        Some(())
    })?;
    let jet = jet?;
    // Continuity also reads the part of a knot vector beyond the trim.
    let mut continuous = |axis| {
        let knots = net.knot_vector(axis);
        let d = knots.domain();
        for (at, mult) in knots.breakpoints() {
            step()?;
            if d.min() < at && at < d.max() && mult > knots.degree() {
                return Some(false);
            }
        }
        Some(true)
    };
    let normal = n.map(Ivl::from);
    let mut best = f64::INFINITY;
    let ways = [(ParamAxis::U, jet.su), (ParamAxis::V, jet.sv)];
    for ((axis, derivative), open) in ways.into_iter().zip(along) {
        if !open {
            continue;
        }
        let d = derivative.dot(normal);
        let speed = derivative.norm().hi;
        let rate = d.lo.max(-d.hi);
        if d.is_finite() && rate > 0. && speed.is_finite() && continuous(axis)? {
            best = best.min((Ivl::from(speed) * n.map(Ivl::from).norm() / Ivl::from(rate)).hi);
        }
    }
    best.is_finite().then(|| Ivl::from(best))
}

/// Whether the walks in u and in v run along `q`: its v, or its u, is
/// one constant exactly ([`Curve2::held`]). Any other curve is taken to
/// cross both.
fn runs_along(q: &Curve2) -> [bool; 2] {
    let [u, v] = q.held();
    [v.is_some(), u.is_some()]
}

/// The parameter at which the loop leaves `u` (`last`) or enters it.
fn end_of(u: Use<'_>, last: bool) -> Option<(f64, &Curve2)> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let t = if last == (u.sense() == Sense::Forward) {
        interval.max()
    } else {
        interval.min()
    };
    Some((t, curve))
}

/// The rest of the wall's boundary: the straight joins in uv between
/// consecutive pcurves, which no edge's image bound speaks of, and the
/// seams, which the pair's allowance is not measured to.
///
/// A walk that ends on a join is as near a real edge as the join's whole
/// image is to the end of one that it joins. The largest such distance
/// is returned, and counts as an image gap: it bounds the join's height
/// too, since that edge's end is among the heights. A walk along a seam
/// ends where the seam does, on the next real edge or a join to one, so
/// `along` keeps the directions in which every seam runs. A seam that
/// both walks can cross, a join between two seams, and a region that is
/// not proved to end by its loops leave nothing to say.
fn joins(
    surface: &Surface,
    wall: Face<'_>,
    along: &mut [bool; 2],
    step: &mut impl FnMut() -> Option<()>,
) -> Option<f64> {
    if wall.record().is_bounded_region() != Some(true) {
        return None;
    }
    let region = wall.uv_box()?;
    let mut far = 0f64;
    for l in wall.loops() {
        for (a, b) in l.uses().zip(l.uses().cycle().skip(1)) {
            step()?;
            let (at, image) = end_of(a, true)?;
            let (next, onto) = end_of(b, false)?;
            if super::seam(a.edge(), wall) {
                for (way, runs) in along.iter_mut().zip(runs_along(image)) {
                    *way &= runs;
                }
                if *along == [false; 2] {
                    return None;
                }
            }
            let mut ends = [(a, at), (b, next)].map(|(u, t)| {
                let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                    return None;
                };
                let p = curve.point_over(Ivl::from(t));
                (!super::seam(u.edge(), wall)).then_some((Vec3::new(p.x, p.y, p.z), 0f64))
            });
            if ends.iter().all(Option::is_none) {
                return None;
            }
            let (p, q) = (
                image.point_over(Ivl::from(at)),
                onto.point_over(Ivl::from(next)),
            );
            if p == q && p.x.lo == p.x.hi && p.y.lo == p.y.hi {
                continue;
            }
            let (x, y) = (p.x.hull(q.x), p.y.hull(q.y));
            let uv = Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?.intersect(region)?;
            cells(surface, &uv, step, |image| {
                for (end, off) in ends.iter_mut().flatten() {
                    *off = off.max((image.p - *end).norm().hi);
                }
                Some(())
            })?;
            let near = ends
                .iter()
                .flatten()
                .map(|e| e.1)
                .fold(f64::INFINITY, f64::min);
            if !near.is_finite() {
                return None;
            }
            far = far.max(near);
        }
    }
    Some(far)
}

// A knot interval at a time, even on a boundary other than the
// shared one. Keep just the accumulated range and this span's hull.
// Include zero so the two ends record excursions from the plane.
fn heights(
    curve: &Curve,
    (a, b): (f64, f64),
    signed: impl Fn(Point3<Ivl>) -> Ivl,
    limit: f64,
    mut step: impl FnMut() -> Option<()>,
) -> Option<Ivl> {
    if a >= b {
        return None;
    }
    let ks = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let inside = ks.get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))?;
    let mut from = a;
    let mut range = Ivl::from(0.);
    for to in inside.iter().copied().chain([b]) {
        if to <= from {
            continue;
        }
        step()?;
        let (points, err) = curve.hull_points(from, to)?;
        if points.is_empty() || !err.is_finite() {
            return None;
        }
        let pad = Ivl::new(-err, err);
        for p in points {
            let h = signed(p.map(|x| Ivl::from(x) + pad));
            if !h.is_finite() || h.hi > limit || -h.lo > limit {
                return None;
            }
            range = range.hull(h);
        }
        from = to;
    }
    Some(range)
}

/// A cylinder or an exact blend net and a spline patch meeting
/// along a planar trim. Follow a ruling or a monotone parameter
/// line from a common point towards the spline side. In that
/// direction signed height increases strictly. The finite face
/// must end by its greatest boundary height. The first exit may
/// be through a side edge instead of the shared trim, or between
/// two of them where their images do not meet ([`joins`]).
pub(super) fn near_trim(
    a: Face<'_>,
    b: Face<'_>,
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<()> {
    // One shared arc proposes the plane, including when a seam splits
    // the rail. All other arcs are tested as part of the wall below.
    let &id = shared.first()?;
    let (wall, patch, net) = match (a.surface(), b.surface()) {
        // Only a placed blend evaluates as its net. A fitted procedural
        // support could cross the plane even when its net does not.
        (Surface::Cylinder(_), Surface::Procedural(p)) => (a, b, p.exact_shared_net()?),
        (Surface::Procedural(p), Surface::Cylinder(_)) => (b, a, p.exact_shared_net()?),
        (Surface::Cylinder(_) | Surface::Procedural(_), Surface::Nurbs(n)) => (a, b, n),
        (Surface::Nurbs(n), Surface::Cylinder(_) | Surface::Procedural(_)) => (b, a, n),
        _ => return None,
    };
    let placed;
    let surface = match wall.surface() {
        Surface::Cylinder(_) => wall.surface(),
        Surface::Procedural(p) => {
            placed = Surface::Nurbs(p.exact_shared_net()?.clone());
            &placed
        }
        _ => return None,
    };
    let edge = wall.uses().find(|u| u.edge().id() == id)?.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (Curve::Nurbs(_) | Curve::Circle(_) | Curve::Ellipse(_)) = curve else {
        return None;
    };
    if edge.fins().len() != 2 {
        return None;
    }
    let uv = patch
        .uv_reach_by(|work| {
            stop.check().map_err(|_| ())?;
            budget.charge(work).map_err(|_| ())
        })
        .ok()??;
    let mut step = || {
        stop.check().ok()?;
        budget.charge(1).ok()
    };
    step()?;
    // Three samples only propose a plane. Prove the bound using all
    // enclosed control points, one nonempty span at a time so even a
    // long traced trim can be interrupted.
    let (a, b) = (interval.min(), interval.max());
    let o = curve.point(a);
    // Do not rely on distinct endpoints of a periodic edge.
    let chord = curve.point(a.midpoint(a.midpoint(b))) - o;
    let across = curve.point(a.midpoint(b)) - o;
    let n = chord.cross(across).normalized()?.as_vec();
    wall.uv_box()?;
    let blend = matches!(surface, Surface::Nurbs(_));
    let norm = n.map(Ivl::from).norm();
    let origin = o.map(Ivl::from);
    let signed = |p: Point3<Ivl>| (p - origin).dot(n.map(Ivl::from)) / norm;
    let shared = heights(curve, (a, b), signed, allowed, &mut step)?;
    let (mut low, mut high) = (-shared.lo, shared.hi);
    for u in wall.uses() {
        step()?;
        if u.edge().id() == id {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let (a, b) = (interval.min(), interval.max());
        let h = if blend || matches!(curve, Curve::Nurbs(_)) {
            // A box loses the correlation of the coordinates on an
            // oblique rim. Bound its signed height on the control hull.
            heights(curve, (a, b), signed, f64::INFINITY, &mut step)?
        } else if matches!(curve, Curve::Line(_)) {
            let x = signed(curve.enclose_over(a, a));
            let y = signed(curve.enclose_over(b, b));
            Ivl::new(x.lo.min(y.lo), x.hi.max(y.hi))
        } else {
            signed(curve.enclose_over(a, b))
        };
        if !h.lo.is_finite() || !h.hi.is_finite() {
            return None;
        }
        low = low.max(-h.lo);
        high = high.max(h.hi);
        if low > allowed && high > allowed {
            return None;
        }
    }
    // A wall bounded below by -low meets the net only up to the
    // net's greatest height. Reverse both signs for the upper bound.
    // Past an open end of the net the face is on the exact
    // continuation, which is bounded there by patches of its own (the
    // uv box is cut at that end and does not tell). A wrapped net
    // cannot be bounded by the patches in its original domain alone.
    // perf: the continuation is made for a face past an end by however little.
    let domain = net.domain();
    let longer;
    let (net, off) = if uv.is_contained_by(&domain, 0.0) {
        (&**net, 0.0)
    } else {
        let wraps = |axis, have: Extent1d, want: Extent1d| {
            net.period(axis).is_some() && (want.min() < have.min() || want.max() > have.max())
        };
        if wraps(ParamAxis::U, domain.x_interval(), uv.x_interval())
            || wraps(ParamAxis::V, domain.y_interval(), uv.y_interval())
        {
            return None;
        }
        step()?;
        let (net, off) = net.extended_within(uv).ok()?;
        longer = net;
        (&longer, off?)
    };
    let zo = origin.x * Ivl::from(n.x) + origin.y * Ivl::from(n.y) + origin.z * Ivl::from(n.z);
    let mut above = 0f64;
    let mut below = 0f64;
    net.visit_hulls_over(&uv, |hull| {
        step()?;
        let h = (hull.range_along(n) - zo) / norm + Ivl::new(-off, off);
        if !h.is_finite() {
            return None;
        }
        above = above.max(h.hi);
        below = below.max(-h.lo);
        if (above > allowed || low > allowed) && (below > allowed || high > allowed) {
            return None;
        }
        Some(())
    })?;
    // A ruling is a line of constant u.
    let mut along = [blend, true];
    let joined = joins(surface, wall, &mut along, &mut step)?;
    if joined > allowed {
        return None;
    }
    let slope = if blend {
        Some(along_blend(surface, wall, n, along, &mut step)?)
    } else {
        None
    };
    let sides = [(above, low), (below, high)];
    let cap = allowed * 0.25;
    // For a blend with travel factor m we need
    // m (past + reach + gap) + gap <= allowed. Use the resulting
    // target only to guide a search. The interval test below still
    // has to certify the measured upper bound for the whole wall.
    let target = slope.map(|m| {
        sides
            .into_iter()
            .filter(|&(_, reach)| reach <= allowed)
            .map(|(past, reach)| (allowed - m.hi * (past + reach)) / (1. + m.hi))
            .fold(0., f64::max)
            .min(cap)
    });
    if target.is_some_and(|goal| goal <= 0.) {
        return None;
    }
    let mut gap = joined;
    // No recorded bound does not imply a zero gap. Measure every
    // use, including the shared trim. The gap enters twice, once
    // for the height range and once to reach the edge in space.
    for u in wall.uses() {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        let UseGeom::Pcurve {
            curve: q,
            interval: on,
        } = u.geom()
        else {
            return None;
        };
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        if on != interval {
            return None;
        }
        // The surface gap reader can compare a chart pullback to the
        // same space curve by bounding its radial residual. Subdividing
        // the two derivatives independently loses that cancellation.
        if let Some(goal) = target.or_else(|| {
            matches!(
                q,
                Curve2::OnChart(_) | Curve2::AngleLine(_) | Curve2::AngleWave(_)
            )
            .then_some(cap)
        }) {
            let trim = match q {
                Curve2::Nurbs(trim) => trim.knots().len(),
                _ => 0,
            };
            let edge = match curve {
                Curve::Nurbs(edge) => edge.knots().len(),
                _ => 0,
            };
            // The search sorts both knot sequences before its first unit.
            let work = u64::try_from(edge.checked_add(trim)?).ok()?;
            budget.charge(work).ok()?;
            let aim = scx_surface::Aim::near(goal);
            let bound =
                scx_surface::pcurve_edge_gap(surface, q, curve, on, aim, budget, stop).ok()?;
            if bound.upper() > goal {
                return None;
            }
            gap = gap.max(bound.upper());
            continue;
        }
        gap = gap.max(super::band::image_gap(
            surface,
            q,
            curve,
            (on.min(), on.max()),
            cap,
            cap,
            || {
                stop.check().ok()?;
                budget.charge(1).ok()
            },
        )?);
    }
    for (past, reach) in sides {
        if reach > allowed {
            continue;
        }
        let depth = Ivl::from(reach) + Ivl::from(gap);
        let dist = match (surface, slope) {
            (Surface::Cylinder(c), _) => travel(n, c.frame().z().as_vec(), past, depth.hi)?,
            (_, Some(mult)) => ((Ivl::from(past) + depth) * mult).hi,
            _ => return None,
        };
        if (Ivl::from(dist) + Ivl::from(gap)).hi <= allowed {
            return Some(());
        }
    }
    None
}

#[cfg(test)]
mod exits;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_generators_must_be_off_a_trimmed_turn() {
        use scx_num::{frame::Frame, units::Length};
        let unit = Length::from_mm(1.);
        let first = scx_surface::Cylinder::new(Frame::WORLD, unit, Sense::Forward).unwrap();
        let other = |x| {
            let frame = Frame::new(
                Point3::new(x, 0., 0.),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap();
            scx_surface::Cylinder::new(frame, unit, Sense::Reversed).unwrap()
        };
        let second = other(1.);
        let tangent = other(2.);
        // At x=1/2 the two lines have opposite y signs. Keep only the
        // positive one on the first surface, only the negative on the second.
        let q = first.arcs().span();
        let upper = Ivl::new(-q / 4., q);
        let lower = Ivl::new(2. * q, 3. * q);
        let test = |a, b, k| {
            separate_turns(
                [(&first, a), (k, b)],
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        assert!(test(upper, lower, &second).is_some());
        assert!(test(upper, Ivl::new(-2. * q, -q), &second).is_some());
        assert!(test(upper, Ivl::new(q, 3. * q), &second).is_none());
        assert!(test(Ivl::new(-q, q), lower, &second).is_none());
        assert!(test(upper, lower, &tangent).is_none());
        assert!(test(upper, lower, &first).is_none());
        assert!(
            separate_turns(
                [(&first, upper), (&second, lower)],
                &mut Budget::new(0),
                &Stop::new()
            )
            .is_none()
        );
        let stop = Stop::new();
        stop.set();
        assert!(
            separate_turns(
                [(&first, upper), (&second, lower)],
                &mut Budget::unlimited(),
                &stop
            )
            .is_none()
        );
    }

    #[test]
    fn radial_travel_needs_one_sign_even_across_a_knot() {
        use scx_num::{frame::Frame, units::Length};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let c =
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(5.), Sense::Forward).unwrap();
        let uv = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
        let rates = |xs: [f64; 3]| {
            let points = xs
                .into_iter()
                .flat_map(|x| [[x, 0., 0.], [x, 0., 1.]])
                .collect();
            let n = NurbsSurface::new(
                KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
                KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
                Net::new(3, 2, points).unwrap(),
                None,
            )
            .unwrap();
            let s = Surface::Nurbs(n.into());
            radial_rates(&c, &s, &uv, true, &mut || Some(()))
        };
        let r = radial_width(&c).unwrap();
        assert!(r.lo <= 5. && r.hi >= 5.);
        for xs in [[5., 6., 7.], [5., 4., 3.]] {
            let (drift, speed) = rates(xs).unwrap();
            assert!(drift < 1e-10 && speed >= 1.);
        }
        // The second span returns through the cylinder.
        assert!(rates([5., 6., 4.]).is_none());
        assert!(rates([5., 5., 4.]).is_none());
    }

    /// The four walls of a unit square tube along `y`, one whole period of `u` in `[0, 4]`, a side to a
    /// unit from the floor's `(0, 0)`.
    fn tube() -> Surface {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)];
        let points = corners
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let ku = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let n = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n.with_period(ParamAxis::U).unwrap()))
    }

    /// Row `PF8464`: the cells of a box round a corner of the tube hold its points up to 0.3 over the
    /// floor, past the cut as on the net's own copy, and pay a step for each.
    #[test]
    fn the_cells_past_a_cut_are_cut_at_the_lines_there() {
        let s = tube();
        for at in [0.0, 4.0, -4.0, 40.0] {
            let uv = Extent2d::from_bounds(at + 0.4, 0.2, at + 1.3, 0.6).unwrap();
            // the box's end as `f64` has it, over the corner: exact
            let top = uv.x_max() - (at + 1.0);
            let (mut steps, mut z) = (0, Ivl::from(0.0));
            let mut step = || {
                steps += 1;
                Some(())
            };
            cells(&s, &uv, &mut step, |j| {
                z = z.hull(j.p.z);
                Some(())
            })
            .unwrap();
            assert!(
                z.lo > -1e-9 && z.hi >= top && z.hi < top + 1e-9,
                "{at}: {z:?}"
            );
            assert_eq!(steps, 2, "{at}");
        }
    }

    #[test]
    fn a_late_miss_leaves_only_the_balance_for_intersection() {
        let mut budget = Budget::new(11);
        assert!(budget.charge(2).is_ok());
        let proved = scan(&mut budget, &Stop::new(), |share| {
            for _ in 0..7 {
                share.charge(1).ok()?;
            }
            None
        });
        assert!(matches!(proved, Ok(false)));
        assert_eq!(budget.used(), 9);
        assert!(budget.charge(2).is_ok());
        assert!(budget.charge(1).is_err());
    }

    #[test]
    fn a_refused_tick_ends_the_pair_and_cancellation_keeps_spent_work() {
        let stop = Stop::new();
        let mut budget = Budget::new(2);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            share.charge(1).ok()
        });
        assert!(matches!(result, Err(super::super::Halt::Exhausted)));
        let mut budget = Budget::new(3);
        let result = scan(&mut budget, &stop, |share| {
            share.charge(2).ok()?;
            stop.set();
            None
        });
        assert!(matches!(result, Err(super::super::Halt::Cancelled)));
        assert_eq!(budget.used(), 2);
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_partial_boundary_range_proves_nothing() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = KnotVector::new(1, vec![0., 0., 1., 2., 3., 3.]).unwrap();
        let points = vec![[0., 0., 0.], [1., 0., -1.], [2., 0., 0.], [3., 0., 8.]];
        let curve = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let read = |budget: &mut Budget| {
            heights(
                &curve,
                (0., 3.),
                |p| p.z,
                f64::INFINITY,
                || budget.charge(1).ok(),
            )
        };
        let mut short = Budget::new(2);
        assert!(read(&mut short).is_none());
        // Budget includes the refused charge for the last span.
        assert_eq!(short.used(), 3);
        let mut full = Budget::new(3);
        let all = read(&mut full).unwrap();
        assert_eq!(full.used(), 3);
        assert!(all.lo <= -1. && all.hi >= 8.);
    }

    #[test]
    fn travel_includes_both_sides_and_the_slope() {
        let n = Vec3::new(3., 0., 4.);
        let allowance = 1e-5;
        for z in [Vec3::Z, -Vec3::Z] {
            let d = travel(n, z, 3e-6, 4e-6);
            assert!(d.is_some_and(|x| (8.75e-6..allowance).contains(&x)));
            assert!(travel(n, z, 4.1e-6, 4e-6).is_some_and(|x| x > allowance));
        }
        assert!(travel(n, Vec3::Y, 0., 0.).is_none());
    }

    /// #798: the trims are paid for one at a time as they are reached. A short grant and a stop end
    /// the walk there, and too many trims, or one too large, leave the pair undecided.
    #[test]
    fn dense_trims_are_paid_for_as_they_are_reached() {
        use scx_curve::Line2;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};

        let side = |curve| UseGeom::Pcurve {
            curve,
            interval: Extent1d::new(0., 1.).unwrap(),
        };
        let spline = |points: usize| {
            let mut knots = vec![0.; 2];
            knots.extend((1..points - 1).map(|k| k as f64));
            knots.extend([(points - 1) as f64; 2]);
            let at = (0..points).map(|k| [k as f64, 0.]).collect();
            let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), at, None).unwrap();
            side(Curve2::Nurbs(std::sync::Arc::new(c)))
        };
        let line = side(Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::X).unwrap()));
        // what the scan says, the trims reached and the units spent; the stop set at a trim
        let read = |trims: &[UseGeom], limit, halt: Option<usize>| {
            let (mut budget, stop, mut seen) = (Budget::new(limit), Stop::new(), 0);
            let told = scan(&mut budget, &stop, |share| {
                let reached = trims.iter().inspect(|_| {
                    seen += 1;
                    if halt == Some(seen) {
                        stop.set();
                    }
                });
                trims_read(reached, &mut paid(share, &stop))
            });
            (told, seen, budget.used())
        };
        let few = vec![line.clone(); 9];
        assert!(matches!(read(&few, 9, None), (Ok(true), 9, 9)));
        let dense = vec![line.clone(); 100_000];
        let short = read(&dense, 5, None);
        assert!(matches!(short, (Err(super::super::Halt::Exhausted), 6, 6)));
        let stopped = read(&dense, u64::MAX, Some(4));
        assert!(matches!(
            stopped,
            (Err(super::super::Halt::Cancelled), 4, 3)
        ));
        let most = MOST_TRIMS as usize;
        let (told, seen, used) = read(&dense, u64::MAX, None);
        assert!(matches!(told, Ok(false)));
        assert_eq!((seen, used), (most + 1, MOST_TRIMS + 1));
        // a spline of ten points has twelve knots, two points to a span
        let own = [line.clone(), spline(10)];
        assert!(matches!(read(&own, 26, None), (Ok(true), 2, 26)));
        assert!(matches!(
            read(&own, 25, None),
            (Err(super::super::Halt::Exhausted), 2, 26)
        ));
        let large = [spline(most), line];
        assert!(matches!(read(&large, u64::MAX, None), (Ok(false), 1, 1)));
    }

    /// #798: a trim a hair past the open side of a net of many spans. The speeds there are read a
    /// knot rectangle at a time, so a short grant and a stop end the read where they fall.
    #[test]
    fn a_continuation_over_many_spans_is_paid_for_by_the_piece() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;

        let spans = 3000u32;
        let mut ku = vec![0.; 2];
        ku.extend((1..spans).map(f64::from));
        ku.extend([f64::from(spans); 2]);
        let points = (0..=spans)
            .flat_map(|x| [0., 3.].map(|y| [f64::from(x), y, 0.]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            Net::new(spans as usize + 1, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let on = net.domain();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        let past = 1e-6;
        let whole = Extent2d::from_bounds(0., 0., f64::from(spans), 1. + past).unwrap();
        let read = |whole, limit, halt: Option<u64>| {
            let (mut budget, stop, mut off) = (Budget::new(limit), Stop::new(), None);
            let told = scan(&mut budget, &stop, |share| {
                let (mut pay, mut steps) = (paid(share, &stop), 0);
                off = overhang(&s, whole, on, &mut || {
                    steps += 1;
                    if halt == Some(steps) {
                        stop.set();
                    }
                    pay(1)
                });
                off.map(|_| ())
            });
            (told, off, budget.used())
        };
        // nothing past the net costs nothing
        assert!(matches!(read(on, 0, None), (Ok(true), Some(0.), 0)));
        // each span, and its continuation
        let all = 2 * u64::from(spans);
        let (told, off, used) = read(whole, all, None);
        assert!(matches!(told, Ok(true)));
        assert_eq!(used, all);
        // the net runs 3 mm a unit of v
        assert!(off.is_some_and(|d| d >= 3. * (whole.y_max() - 1.) && d < 3.001 * past));
        let short = read(whole, 7, None);
        assert!(matches!(
            short,
            (Err(super::super::Halt::Exhausted), None, 8)
        ));
        let stopped = read(whole, u64::MAX, Some(5));
        assert!(matches!(
            stopped,
            (Err(super::super::Halt::Cancelled), None, 4)
        ));
    }
}
