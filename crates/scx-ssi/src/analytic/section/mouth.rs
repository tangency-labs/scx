// Written for solidcorex. Apache-2.0.
//! The opened mouth of a near-tangent plane section (PF2786, PF2787; Brett's sub-resolution
//! ruling 12-10, clauses (a) and (b)).
//!
//! Where a plane and a cylinder along it, or a plane and a sphere, part by no more than the
//! tolerance at their nearest, [`super::section`] answers one tangent line or a touch point
//! (the depth rule); a plane square to a torus's axis at its tube's top or bottom, the tangent
//! circle there (PF5775: its mouth is two circles, [`torus`]). A caller that has read the place as a wall thinner than the resolution
//! between two voids asks for the mouth instead: two lines or a circle, the edges of the
//! opening, where the surfaces part by the zone: the section by the plane moved the zone
//! towards the quadric. The curves lie on the quadric and stand the zone off the plane, each
//! curve's [`near`](super::super::IntersectionCurve::near) a certified bound on its distance
//! from both surfaces, in outward-rounded intervals, so it covers the placement's rounding
//! and the curve's own (PF2995: a line placed exactly the zone off evaluated a hair past it,
//! and the pcurve writer read the miss past its record as a defect): the material between the plane and the quadric inside them, thinner than the resolution
//! everywhere, is opened.
//!
//! The same for a quadric that passes the plane by less than the tolerance (a hole that
//! breaks a wall's end by `h`): the exact crossing would leave the wall's sub-resolution
//! sliver beside each of its edges, and notches `h` deep in the faces the section's curve
//! crosses, which the rest of the Boolean reads as touches (the depth rule there too) and
//! cannot build below a few nanometres; opened at the zone, the mouth is one construction
//! for every place from `-zone` to the tolerance, continuous across the touch.
//!
//! A cylinder leaning so far along the plane that the lines would stand too near each other to
//! be told from the tangent ruling, or stand on the plane at their near end (a lean of half
//! the zone over the face's half height, the knife edge between the lines and no mouth;
//! PF3853), has a slot for its mouth: the lines from the near end, standing the zone off at
//! the slot's top, and the cylinder's circle there between them, ending at two corners inside
//! both faces ([`cylinder`]).
//!
//! A quadric farther than the zone from the plane leaves a wall at or above the resolution,
//! which is not opened (clause (e)): `None`, as for any other pair.
//!
//! Two cylinders whose axes run parallel within the tolerance, touching along a line within
//! the tolerance (side by side, or one inside the other's bore), have the same mouth
//! ([`cylinders`], PF2995): two lines on the smaller where it parts from the larger by the
//! zone, the larger standing for the plane (its wall moved the zone towards the smaller).

use core::cmp::Ordering::{Equal, Greater, Less};

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cone, Cylinder, Plane, Sphere, Surface, Torus};

use super::super::Intersection;
use super::super::clip::{Axes, Clip, Part, step_bounds};
use super::super::coaxial::Revolution;
use super::super::quadric::Parallel;
use super::{Found, Order, Transversal, Z, add, clipped, cut_heights, heights, lean, scale};

/// The mouth of `s` over `se` against `plane` over `pe` (module docs), its curves oriented by
/// `order`; `None` where the pair is no near-tangent plane and cylinder along it, plane and
/// sphere, or plane and torus at its tube's top or bottom, within `tol` and past `-zone`.
pub(in crate::analytic) fn opened(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    zone: f64,
    order: Order,
) -> Option<Closed<Intersection>> {
    let p0 = plane.frame().origin();
    let mut found = Found::default();
    let shape = match s {
        Surface::Cylinder(k) => cylinder(k, se, plane, pe, tol, zone, &mut found)?,
        Surface::Sphere(k) => {
            sphere(k, plane, p0, tol, zone, &mut found)?;
            Mouth::Whole
        }
        Surface::Torus(k) => {
            torus(k, plane, p0, tol, zone, &mut found)?;
            Mouth::Whole
        }
        Surface::Cone(k) => {
            cone(k, se, plane, p0, tol, zone, &mut found)?;
            Mouth::Whole
        }
        _ => return None,
    };
    let part = Part::of(s, se)?;
    let flat = Part::plane(plane, pe);
    let clip = match order {
        Order::PlaneSecond => Clip::new(part, flat, tol),
        Order::PlaneFirst => Clip::new(flat, part, tol),
    };
    let mut answer = clipped(&clip, found, tol);
    if let (Mouth::Slot, Closed::Solved(Intersection::Pieces { curves, .. })) = (shape, &mut answer)
    {
        // The slot's pieces: the lines below its top and the top circle's arc between them,
        // each standing within the zone of the plane; the lines above the top and the
        // circle's far side stand past it (`slot`).
        let n = *plane.frame().z();
        curves.retain(|c| (c.curve.point(c.span.mid()) - p0).dot(n).abs() < zone);
    }
    // Each curve's record: a certified bound on its distance from both surfaces over its
    // span, so it covers the placement's rounding and its own evaluation's (PF2995); the
    // placement puts it within the zone.
    // perf: two interval distance bounds per curve.
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer {
        for c in curves {
            let off = match (s, &c.curve) {
                (Surface::Cylinder(k), Curve::Line(l)) => {
                    off_cylinder(l, c.span, k)?.max(off_plane(l, c.span, plane)?)
                }
                (Surface::Cylinder(k), Curve::Circle(l)) => {
                    arc_off_cylinder(l, k)?.max(arc_off_plane(l, c.span, plane)?)
                }
                (Surface::Sphere(k), Curve::Circle(l)) => {
                    let [to_plane, to_sphere] = circle_off(l, plane, k)?;
                    to_plane.max(to_sphere)
                }
                (Surface::Torus(k), Curve::Circle(l)) => {
                    arc_off_torus(l, k)?.max(arc_off_plane(l, c.span, plane)?)
                }
                (Surface::Cone(k), Curve::Parabola(l)) => {
                    let [to_plane, to_cone] = parabola_off(l, c.span, plane, k)?;
                    // A generator along the plane only to within the lean: the parabola
                    // leaves the cone by more than the zone, no mouth (the depth rule's
                    // answer stands, as for a leaning cylinder past its slot, PF2937).
                    if !matches!(to_cone.partial_cmp(&zone), Some(Less)) {
                        return None;
                    }
                    to_plane.max(to_cone)
                }
                _ => return None,
            };
            c.near = Length::from_mm(off);
        }
    }
    Some(answer)
}

/// What [`cylinder`] placed: the mouth's lines over the whole height, or a slot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mouth {
    /// Curves kept whole, as clipped to the faces.
    Whole,
    /// A slot ([`slot`]): only the pieces standing within the zone of the plane are kept.
    Slot,
}

/// A cylinder whose axis runs along the plane within half the zone over the heights where
/// both faces lie: the two lines, within the zone of the plane. The
/// lines run along the axis, so their stand-off from the plane changes by the lean over the
/// height: they are placed from the end where they stand farthest, the zone off the plane
/// there and nearer it everywhere else, so no wall the zone thick or more is opened (clause
/// (e)).
///
/// A lean of half the zone or more would bring the lines' near end to the plane or past it:
/// no mouth, and the depth rule's answer stands (PF2937). Where the lines would stand too
/// near each other to be told apart from the tangent ruling (no farther apart than twice the
/// tolerance and the zone, as a crevice's too narrow mouth, PF2957) and the tangent ruling
/// touches the plane at the near end, the mouth is a [`slot`] instead: the lines close to
/// nothing at the knife edge, a lean of half the zone, where the wall under the zone is still
/// the region about the near end bounded by the plane's section moved the zone (a conic tipped
/// at the far end; PF3853). Where no slot fits, the lines are placed as they stand (a ruling
/// clear of the plane all along and within the zone, PF2938).
///
/// The heights are the cylinder face's cut to the plane face's span ([`cut_heights`]), as the
/// depth rule reads them: the wall lies only where both faces do (PF2938).
fn cylinder(
    k: &Cylinder,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<Mouth> {
    let n = *plane.frame().z();
    let p0 = plane.frame().origin();
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let nz = nl[2];
    let d = n.dot(p0 - axes.o);
    let (_, face) = step_bounds(|p| k.to_step(p), se);
    let [v0, v1] = cut_heights(face, heights(&axes, plane, pe))?;
    let (vm, hh) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
    if s == 0.0 {
        return None;
    }
    let dm = (d - nz * vm) / s;
    // How far the cylinder passes the plane at its deepest, along the plane's normal.
    let depth = s * (r - dm.abs());
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    // Along the plane within half the zone over the height: the lines' stand-off changes by
    // twice this from end to end.
    let lean_by = nz.abs() * hh;
    if !matches!(lean_by.partial_cmp(&(0.5 * zone)), Some(Less)) {
        return None;
    }
    // The plane moved towards the axis by the zone less the lean: the lines stand the zone
    // off it at their far end and `zone - 2 lean_by` (above none) at the near one.
    let delta = dm.abs() - (zone - lean_by) / s;
    if !(0.0..r).contains(&delta) {
        return None;
    }
    let half = ((r - delta) * (r + delta)).sqrt();
    if half.partial_cmp(&(tol + zone)) != Some(Greater)
        && let Some(m) = slot(&axes, (s, nz, d, e_r, e_t), r, [v0, v1], tol, zone, found)
    {
        return Some(m);
    }
    let toward = scale(e_r, delta * dm.signum());
    for side in [1.0, -1.0] {
        let at = add(add(toward, scale(e_t, side * half)), scale(Z, vm));
        found.line(axes.point(at), axes.z, Transversal)?;
    }
    Some(Mouth::Whole)
}

/// The mouth as a slot from the cylinder face's near end (where its tangent ruling stands
/// nearest the plane, `w0` off it): the two lines stand the zone off the plane at the slot's
/// top, a height `L` along the axis from the near end, and the cylinder's circle there closes
/// it between them. Everything inside stands within the zone of the plane, so no wall the
/// zone thick or more is opened (clause (e)); the slot is the largest such of its shape
/// inside the wall under the zone (the region the plane's section moved the zone bounds, a
/// conic): its area `L sqrt(2 r (zone - w0 - g L))` (`g` the lean per height) is largest at
/// `L = 2 (zone - w0) / (3 g)`, the lines then `(zone - w0) / 3` nearer the plane than the
/// zone along their foot. Derived from the zone and the lean, no constant but the rounding the
/// touch is read to. `None` where the ruling stands clear of the plane at the near end, the
/// slot would reach the far end (the lines' case), or its lines stand no farther apart than
/// twice the tolerance and the zone.
///
/// The lines and the circle go to `found`, each cut at the slot's two corners (branch points);
/// [`opened`] keeps the pieces within the zone of the plane.
fn slot(
    axes: &Axes,
    (s, nz, d, e_r, e_t): (f64, f64, f64, [f64; 3], [f64; 3]),
    r: f64,
    [v0, v1]: [f64; 2],
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<Mouth> {
    let g = nz.abs();
    if g == 0.0 {
        return None;
    }
    // The axis's distance from the plane along `e_r` at height `v`, and the tangent ruling's
    // stand-off there.
    let delta = |v: f64| (d - nz * v) / s;
    let gap = |v: f64| s * (delta(v).abs() - r);
    let (near, far) = if gap(v0) <= gap(v1) {
        (v0, v1)
    } else {
        (v1, v0)
    };
    if delta(near).signum() != delta(far).signum() {
        return None;
    }
    // The ruling touches the plane at its near end, to the rounding of its stand-off there:
    // the exact body would meet the plane along a line ending at a point, which it cannot
    // build. Standing clear of the plane there (a wall the hole stops a hair short of, its
    // whole ruling within the zone), the depth rule's answer stands and builds the exact
    // body (PF2938).
    let w0 = gap(near);
    let rounding = 16.0 * f64::EPSILON * (d.abs() + s * r);
    if !matches!(w0.partial_cmp(&rounding), Some(Less | Equal)) {
        return None;
    }
    let length = 2.0 * (zone - w0) / (3.0 * g);
    if length.partial_cmp(&(far - near).abs()) != Some(Less) {
        return None;
    }
    let top = near + length * (far - near).signum();
    let at_top = delta(top);
    let line = at_top.abs() - zone / s;
    if !(0.0..r).contains(&line) {
        return None;
    }
    let half = ((r - line) * (r + line)).sqrt();
    if half.partial_cmp(&(tol + zone)) != Some(Greater) {
        return None;
    }
    let toward = scale(e_r, line * at_top.signum());
    let corners = [1.0, -1.0]
        .map(|side| axes.point(add(add(toward, scale(e_t, side * half)), scale(Z, top))));
    let placed = found.raws.len();
    for c in corners {
        if found.line(c, axes.z, Transversal).is_none() {
            // All or nothing: the lines' case is placed instead.
            found.raws.truncate(placed);
            return None;
        }
    }
    found.conic(
        axes.point(scale(Z, top)),
        axes.x * r,
        axes.y * r,
        true,
        Transversal,
    );
    // The corners are where the slot's curves end, inside both faces: branch points
    // ([`clipped`] cuts the curves there and lists them, so the Boolean ends the pieces at
    // them).
    found.branches.extend(corners);
    Some(Mouth::Slot)
}

/// A sphere within `tol` of the plane: the circle, the zone off the plane.
fn sphere(
    k: &Sphere,
    plane: &Plane,
    p0: Point3,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<()> {
    let o = k.frame().origin();
    let big = k.radius().mm();
    let fp = plane.frame();
    let n = *fp.z();
    let d = n.dot(p0 - o);
    let depth = big - d.abs();
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    // The plane moved the zone towards the centre.
    let h = d.abs() - zone;
    if !(0.0..big).contains(&h) {
        return None;
    }
    let rho = ((big - h) * (big + h)).sqrt();
    let c = o + n * (h * d.signum());
    found.conic(c, *fp.x() * rho, *fp.y() * rho, true, Transversal);
    Some(())
}

/// A ring torus whose axis stands square to the plane, the plane at the tube's top or bottom
/// within `tol` and past `-zone` (PF5775): the tube touches it along the circle of the core's
/// radius, the section's tangent circle. The mouth is the torus's section by the plane moved
/// towards the core circle's plane by the zone less the lean: two circles across the axis,
/// the core's radius give or take `sqrt(small^2 - h^2)` (`h` the moved plane's height on the
/// axis), as the sphere's one circle. The axis's lean `s` tips every circle across it by up to
/// `s (big + small)` along the normal over its turn, so the circles are placed that much
/// nearer the plane than the zone and stand within it everywhere, no wall the zone thick or
/// more opened (clause (e)); a lean of half the zone or more leaves no mouth, and the depth
/// rule's answer stands, as for a cylinder's (PF2937). Where the circles would stand no
/// farther apart than twice the tolerance and the zone (a tube too thin to tell them from the
/// tangent circle), or the inner one would pass the axis, there is no mouth either.
fn torus(
    k: &Torus,
    plane: &Plane,
    p0: Point3,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<()> {
    let axes = Axes::new(k.frame(), k.sense());
    let (big, small) = (k.major().mm(), k.minor().mm());
    let n = *plane.frame().z();
    let (nl, s, _, _) = lean(&axes, n);
    let nz = nl[2];
    if nz == 0.0 {
        return None;
    }
    // The plane's height on the axis, and how far the tube passes it at its top or bottom.
    let h = n.dot(p0 - axes.o) / nz;
    let depth = small - h.abs();
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    let lean_by = s * (big + small);
    if !matches!(lean_by.partial_cmp(&(0.5 * zone)), Some(Less)) {
        return None;
    }
    let moved = h.abs() - (zone - lean_by);
    if !(0.0..small).contains(&moved) {
        return None;
    }
    let half = ((small - moved) * (small + moved)).sqrt();
    if half.partial_cmp(&(tol + zone)) != Some(Greater) || half >= big {
        return None;
    }
    let c = axes.point(scale(Z, moved * h.signum()));
    for rho in [big + half, big - half] {
        found.conic(c, axes.x * rho, axes.y * rho, true, Transversal);
    }
    Some(())
}

/// A cone whose generator nearest the plane runs along it within `tol` and past `-zone` over
/// the heights of its face (PF5797): the cone touches the plane along that generator, the
/// section's tangent line ([`super::cone`], the depth rule). The mouth is the cone's section
/// by the plane moved the zone less the lean towards its nappe: a plane parallel to a
/// generator cuts a cone in a parabola (`super::cone`'s, `beta^2 = g alpha - c0` with
/// `e = 0`), about the tangent generator, its vertex by the apex and its two arms standing
/// the zone off the plane all along. The generator's stand-off from the plane changes by
/// the lean from end to end of the face, so the plane is moved that much less than the zone
/// and the arms stand within it everywhere, as a cylinder's lines (clause (e)); a lean of half
/// the zone or more leaves no mouth, and the depth rule's answer stands (PF2937). The arms
/// must lie apart on the face: no mouth where the vertex lies within the face's heights, or
/// the arms stand no farther apart than twice the tolerance and the zone at the face's end
/// nearer the vertex (no telling them from the tangent generator there). [`opened`] records
/// each arm's certified distance from both surfaces ([`parabola_off`]), and leaves the pair
/// without a mouth where the arm leaves the cone by the zone or more (a generator along the
/// plane only to within the lean).
fn cone(
    k: &Cone,
    se: &Extent2d,
    plane: &Plane,
    p0: Point3,
    tol: f64,
    zone: f64,
    found: &mut Found,
) -> Option<()> {
    let axes = Axes::new(k.frame(), k.sense());
    let r = k.radius().mm();
    let kk = k.slope();
    if kk == 0.0 || !kk.is_finite() {
        return None;
    }
    let n = *plane.frame().z();
    let (nl, s, e_r, e_t) = lean(&axes, n);
    let nz = nl[2];
    if s == 0.0 || nz == 0.0 {
        return None;
    }
    let (_, [v0, v1]) = step_bounds(|p| k.to_step(p), se);
    // The cone's circle at height `v`: its centre's height over the plane, and how far its
    // point nearest the plane stands off it (below zero, past it).
    let stand = |v: f64| {
        let d = n.dot(axes.point([0.0, 0.0, v]) - p0);
        (d.abs() - s * (r + kk * v).abs(), d)
    };
    let ((g0, d0), (g1, d1)) = (stand(v0), stand(v1));
    if d0.signum() != d1.signum() {
        return None;
    }
    let depth = -g0.min(g1);
    if !(depth <= tol && depth > -zone) {
        return None;
    }
    let lean_by = (g1 - g0).abs();
    if !matches!(lean_by.partial_cmp(&(0.5 * zone)), Some(Less)) {
        return None;
    }
    // The plane moved towards the nappe (where `kk delta nz > 0`, `delta` the plane's height
    // over the apex) by the zone less the lean.
    let za = -r / kk;
    let apex = axes.point([0.0, 0.0, za]);
    let towards = (kk * nz).signum();
    let delta = n.dot(p0 - apex) + towards * (zone - lean_by);
    if !matches!((kk * delta * nz).partial_cmp(&0.0), Some(Greater)) {
        return None;
    }
    let g = 2.0 * delta * s * nz * (1.0 + kk * kk);
    let c0 = delta * delta * (s * s - kk * kk * nz * nz);
    let av = c0 / g;
    let f = 0.25 * g.abs();
    let e1 = add(scale(e_r, -nz), scale(Z, s));
    let vertex = add(scale(nl, delta), scale(e1, av));
    // Heights over the apex along the axis: the vertex's, and the arms' at the face's ends
    // (the arm's height grows by `f t^2 s` along it, `t` the parabola's parameter, so its
    // half-width at a height `h` past the vertex's is `2 sqrt(f h / s)`).
    let up = g.signum();
    let past = [v0 - za - vertex[2], v1 - za - vertex[2]].map(|h| h * up);
    if !past.iter().all(|&h| h > 0.0) {
        return None;
    }
    let near = past[0].min(past[1]);
    let half = 2.0 * (f * near / s).sqrt();
    if half.partial_cmp(&(tol + zone)) != Some(Greater) {
        return None;
    }
    let x = axes.vec(e1) * (f * up);
    found.parabola(apex + axes.vec(vertex), x, axes.vec(e_t) * (2.0 * f));
    Some(())
}

/// The mouth of two cylinders `a` over `ae` and `b` over `be` whose axes run parallel within
/// `tol`, touching along a line: a gap under `zone`, or a lens proved thinner than it (side by
/// side, or the smaller inside the larger), curves in `a`'s order then `b`'s (module docs, PF2995): `None` for any
/// other pair.
///
/// The lines lie on the smaller cylinder (`a` for equal radii) where it stands the zone off
/// the larger: the smaller's circle across the larger's circle moved the zone towards it (out
/// for two side by side, in for the smaller inside), in the smaller's cross-section. The axes'
/// tilt moves the larger by up to its reach over the extents ([`Parallel`]): the lines are
/// placed the zone less that reach off it, so they stand within the zone everywhere and no
/// wall or gap the zone thick or more is taken (clause (e)); a reach of half the zone or more
/// leaves no mouth, and the depth rule's answer stands, as for a plane's lean (PF2937).
pub(in crate::analytic) fn cylinders(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
    zone: f64,
) -> Option<Closed<Intersection>> {
    let (Surface::Cylinder(ka), Surface::Cylinder(kb)) = (a, b) else {
        return None;
    };
    let (ra, rb) = (Revolution::of(a, ae)?, Revolution::of(b, be)?);
    let [small, large] = if kb.radius().mm() < ka.radius().mm() {
        [rb, ra]
    } else {
        [ra, rb]
    };
    let Parallel {
        r: [r_s, r_l],
        delta,
        c,
        depth: lens,
        ..
    } = Parallel::of(&small, &large, tol, zone)?;
    if !matches!(delta.partial_cmp(&(0.5 * zone)), Some(Less)) {
        return None;
    }
    let d = c.to_vec().length();
    if d == 0.0 {
        return None;
    }
    // How far the smaller passes the larger's wall at the touch: across the gap of two side
    // by side, or out through the larger's wall from inside it.
    let out = r_s + r_l - d;
    let inn = d - (r_l - r_s);
    let inside = inn < out;
    let depth = out.min(inn);
    // A touch: a gap under the zone, or a lens proved thinner than it (`Depth`, the depth
    // rule `circles` reads by); a lens at the zone or deeper is two crossings, no mouth.
    if !(depth > -zone && lens.under(depth, r_s + r_l + 2.0 * d, tol)) {
        return None;
    }
    // The larger's circle moved towards the smaller by the zone less the tilt's reach.
    let stand = zone - delta;
    let rho = if inside { r_l - stand } else { r_l + stand };
    // The smaller's circle (centre 0, radius `r_s`) across the moved one (centre `c`).
    let x = 0.5 * (d + (r_s - rho) * (r_s + rho) / d);
    let h2 = (r_s - x) * (r_s + x);
    if h2.partial_cmp(&0.0) != Some(Greater) {
        return None;
    }
    let half = h2.sqrt();
    let u = c.to_vec() * (1.0 / d);
    let mut found = Found::default();
    for side in [1.0, -1.0] {
        let at = [
            u.x * x - side * u.y * half,
            u.y * x + side * u.x * half,
            0.0,
        ];
        found.line(small.axes.point(at), small.axes.z, Transversal)?;
    }
    let clip = Clip::new(Part::of(a, ae)?, Part::of(b, be)?, tol);
    let mut answer = clipped(&clip, found, tol);
    // Each line's record: a certified bound on its distance from both cylinders over its
    // span, so it covers the placement's rounding (the zone off the larger, less the tilt's
    // reach, as computed) and its own evaluation's (PF2995).
    // perf: two interval distance bounds per line (four point enclosures and a hull each).
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer {
        for c in curves {
            let Curve::Line(l) = &c.curve else {
                return None;
            };
            let near = off_cylinder(l, c.span, ka)?.max(off_cylinder(l, c.span, kb)?);
            c.near = Length::from_mm(near);
        }
    }
    Some(answer)
}

/// A certified bound on how far the line `l` over `span` stands from the cylinder `k`'s
/// surface: `|rho - r|` at most, `rho` the distance from `k`'s axis, in outward-rounded
/// intervals ([`Ivl`]), so it covers the line's own placement and evaluation rounding. Off
/// the axis the line is `A + t B`, whose length is convex in `t`: at most its larger end's
/// over the span, and at least both the span's enclosure and the whole line's distance from
/// the axis (`|A x B| / |B|`). `None` where the bound is not finite.
fn off_cylinder(l: &Line, span: Extent1d, k: &Cylinder) -> Option<f64> {
    let f = k.frame();
    let o = f.origin().map(Ivl::from);
    let z = (*f.z()).map(Ivl::from);
    let zz = z.dot(z);
    let off = |v: Vec3<Ivl>| v - z * (v.dot(z) / zz);
    let a = off(l.origin().map(Ivl::from) - o);
    let b = off(l.direction().map(Ivl::from));
    let at = |t: Ivl| (a + b * t).norm();
    let (n0, n1) = (at(Ivl::from(span.min())), at(Ivl::from(span.max())));
    let hi = n0.hi.max(n1.hi);
    let mut lo = at(Ivl::new(span.min(), span.max())).lo;
    let bn = b.norm();
    if bn.lo > 0.0 {
        lo = lo.max((a.cross(b).norm() / bn).lo.min(n0.lo).min(n1.lo));
    }
    let r = Ivl::from(k.radius().mm());
    let gap = (Ivl::from(hi) - r).hi.max((r - Ivl::from(lo)).hi);
    gap.is_finite().then_some(gap.max(0.0))
}

/// A certified bound on how far the circle `l` stands from the cylinder `k`'s surface over its
/// whole turn: `|rho - r|`, `rho` the distance from `k`'s axis, with `rho^2` enclosed as in
/// [`circle_off`] from the circle's centre, `x` and `y` taken off the axis, each angle term
/// over its whole range, in outward-rounded intervals ([`Ivl`]). The slot's circle is the
/// cylinder's own at a height (its centre on the axis, its plane square to it), so only the
/// rounding is left. `None` where it is not finite.
fn arc_off_cylinder(l: &scx_curve::Circle, k: &Cylinder) -> Option<f64> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let unit = Ivl::new(-1.0, 1.0);
    let kf = k.frame();
    let z = iv(*kf.z());
    let zz = z.dot(z);
    let off = |v: Vec3<Ivl>| v - z * (v.dot(z) / zz);
    let f = l.frame();
    let q = off(f.origin().map(Ivl::from) - kf.origin().map(Ivl::from));
    let (x, y) = (off(iv(*f.x())), off(iv(*f.y())));
    let r = Ivl::from(l.radius().mm());
    let (xx, yy) = (x.dot(x), y.dot(y));
    let rho2 = q.dot(q)
        + r * r * (xx.hull(yy) + unit * Ivl::from(x.dot(y).mag()))
        + Ivl::from(2.0) * r * unit * (Ivl::from(q.dot(x).mag()) + Ivl::from(q.dot(y).mag()));
    let gap = (rho2.sqrt() - Ivl::from(k.radius().mm())).mag();
    gap.is_finite().then_some(gap)
}

/// A certified bound on how far the circle `l` stands from the torus `k`, over its whole turn,
/// in outward-rounded intervals ([`Ivl`]): `|sqrt((rho - big)^2 + z^2) - small|`, with `z` the
/// circle's point's height on the torus's axis and `rho` its distance from it, each angle term
/// taken over its whole range as [`circle_off`] does (a mouth's circle lies across the axis, so
/// only the rounding is left). `None` where it is not finite.
fn arc_off_torus(l: &scx_curve::Circle, k: &Torus) -> Option<f64> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let unit = Ivl::new(-1.0, 1.0);
    let kf = k.frame();
    let z = iv(*kf.z());
    let zl = z.dot(z).sqrt();
    let f = l.frame();
    let q = f.origin().map(Ivl::from) - kf.origin().map(Ivl::from);
    let (x, y) = (iv(*f.x()), iv(*f.y()));
    let r = Ivl::from(l.radius().mm());
    let (xx, yy) = (x.dot(x), y.dot(y));
    let all2 = q.dot(q)
        + r * r * (xx.hull(yy) + unit * Ivl::from(x.dot(y).mag()))
        + Ivl::from(2.0) * r * unit * (Ivl::from(q.dot(x).mag()) + Ivl::from(q.dot(y).mag()));
    let height =
        (q.dot(z) + r * unit * (Ivl::from(x.dot(z).mag()) + Ivl::from(y.dot(z).mag()))) / zl;
    let h2 = height * height;
    let rho = (all2 - h2).sqrt();
    let core = rho - Ivl::from(k.major().mm());
    let gap = ((core * core + h2).sqrt() - Ivl::from(k.minor().mm())).mag();
    gap.is_finite().then_some(gap)
}

/// A certified bound on how far the arc of the circle `l` over `span` stands from `plane`: its
/// signed distance `h(t)` is `a + b cos t + c sin t`, so its greatest size over the span is at
/// an end or at a turning point inside (`a + amp` or `a - amp`, `amp = sqrt(b^2 + c^2)`, at
/// the angle of `(b, c)` and half a turn on), each in outward-rounded intervals ([`Ivl`]), a
/// turning point taken wherever its enclosure meets the span. `None` where it is not finite.
fn arc_off_plane(l: &scx_curve::Circle, span: Extent1d, plane: &Plane) -> Option<f64> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let pf = plane.frame();
    let p0 = pf.origin().map(Ivl::from);
    let n = iv(*pf.z());
    let nn = n.dot(n).sqrt();
    let f = l.frame();
    let r = Ivl::from(l.radius().mm());
    let sense = Ivl::from(l.sense().sign());
    let (b, c) = (r * n.dot(iv(*f.x())), r * sense * n.dot(iv(*f.y())));
    let a = (f.origin().map(Ivl::from) - p0).dot(n) / nn;
    let at = |t: f64| ((l.point_over(Ivl::from(t)) - p0).dot(n) / nn).mag();
    let (lo, hi) = (span.min(), span.max());
    let mut gap = at(lo).max(at(hi));
    // `h` is greatest at `phi` (`a + amp`) and least at `phi + pi` (`a - amp`), a turn apart.
    // Where `(b, c)` lies on `atan2`'s cut (`b < 0`, `c` zero to its rounding: a plane whose
    // normal points back along the circle's `x`), its angle encloses the whole turn, and every
    // turning point would read both extremes (PF4843: a slot's arc, 6.7e-6 off a rib's face,
    // bounded by the far side's 0.14). The angle of `(-b, -c)` is the least's, half a turn on,
    // off the cut: the narrower of the two is read, its even turns then the least.
    let amp = (b * b + c * c).sqrt() / nn;
    let (most, least) = (
        scx_num::trig::Trig::atan2(c, b),
        scx_num::trig::Trig::atan2(-c, -b),
    );
    let (phi, peak) = if least.hi - least.lo < most.hi - most.lo {
        (least, [a - amp, a + amp])
    } else {
        (most, [a + amp, a - amp])
    };
    let pi = Ivl::from(core::f64::consts::PI);
    let turns = |x: Ivl| (x / pi).hi.floor();
    let (first, last) = (
        turns(Ivl::from(lo) - phi) - 1.0,
        turns(Ivl::from(hi) - phi) + 1.0,
    );
    let mut k = first;
    while k <= last {
        let crit = phi + pi * Ivl::from(k);
        if crit.hi >= lo && crit.lo <= hi {
            let [even, odd] = peak;
            let top = if k.rem_euclid(2.0) == 0.0 { even } else { odd };
            gap = gap.max(top.mag());
        }
        k += 1.0;
    }
    gap.is_finite().then_some(gap)
}

/// A certified bound on how far the line `l` over `span` stands from `plane`: its signed
/// distance is affine along the line, so its largest magnitude is at an end, enclosed in
/// outward-rounded intervals ([`Ivl`]). `None` where it is not finite.
fn off_plane(l: &Line, span: Extent1d, plane: &Plane) -> Option<f64> {
    let f = plane.frame();
    let n = (*f.z()).map(Ivl::from);
    let p0 = f.origin().map(Ivl::from);
    let nn = n.dot(n).sqrt();
    let at = |t: f64| ((l.point_over(Ivl::from(t)) - p0).dot(n) / nn).mag();
    let gap = at(span.min()).max(at(span.max()));
    gap.is_finite().then_some(gap)
}

/// Certified bounds on how far the parabola `l` over `span` stands from `plane` and from the
/// cone `k`, in outward-rounded intervals ([`Ivl`]). Its point is `w(t) = O + t Y + t^2 X`
/// (`X = F x`, `Y = 2 F y` signed by its sense). To the plane: `n . (w - p0)`, a quadratic
/// in `t` whose coefficients are taken first (the arms run along the plane, so `n . X` and
/// `n . Y` are rounding), then over the span. To the cone: about its apex, with `u` the
/// axis and `k` the slope, `G = |w|^2 - (1 + k^2) (u . w)^2` vanishes on the cone and is a
/// quartic in `t`; its coefficients are taken first too (each the rounding of a parabola on
/// the cone), so `|G| <= sum |G_i| T^i`, `T` the span's reach. A point at height `h` over
/// the apex and `rho` from the axis stands `|rho - |k h|| / sqrt(1 + k^2)` off the cone, and
/// `|rho - |k h|| = |G| / (rho + |k h|)`, at most `|G| / (|k| |h|)`, with `|h|` bounded
/// below over the span. `None` where either is not finite, or the height's enclosure meets
/// the apex.
fn parabola_off(
    l: &scx_curve::Parabola,
    span: Extent1d,
    plane: &Plane,
    k: &Cone,
) -> Option<[f64; 2]> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let f = l.frame();
    let focal = Ivl::from(l.focal().mm());
    let xx = iv(*f.x()) * focal;
    let yy = iv(*f.y()) * (Ivl::from(2.0 * l.sense().sign()) * focal);
    let o = f.origin().map(Ivl::from);
    let t = Ivl::new(span.min(), span.max());
    let reach = Ivl::from(span.min().abs().max(span.max().abs()));
    let quadratic = |[a, b, c]: [Ivl; 3]| a + b * t + c * (t * t);
    // To the plane.
    let pf = plane.frame();
    let n = iv(*pf.z());
    let nn = n.dot(n).sqrt();
    let to_plane = (quadratic([
        (o - pf.origin().map(Ivl::from)).dot(n),
        yy.dot(n),
        xx.dot(n),
    ]) / nn)
        .mag();
    // To the cone, about its apex.
    let axes = Axes::new(k.frame(), k.sense());
    let slope = Ivl::from(k.slope());
    let za = Ivl::from(-k.radius().mm()) / slope;
    let u = iv(axes.z);
    let uu = u.dot(u);
    let q = (o - axes.o.map(Ivl::from)) - u * za;
    let (a0, a1, a2) = (q.dot(u), yy.dot(u), xx.dot(u));
    let w2 = [
        q.dot(q),
        Ivl::from(2.0) * q.dot(yy),
        yy.dot(yy) + Ivl::from(2.0) * q.dot(xx),
        Ivl::from(2.0) * xx.dot(yy),
        xx.dot(xx),
    ];
    let h2 = [
        a0 * a0,
        Ivl::from(2.0) * a0 * a1,
        a1 * a1 + Ivl::from(2.0) * a0 * a2,
        Ivl::from(2.0) * a1 * a2,
        a2 * a2,
    ];
    let wide = (Ivl::from(1.0) + slope * slope) / uu;
    let mut most = Ivl::from(0.0);
    let mut power = Ivl::from(1.0);
    for (w, h) in w2.into_iter().zip(h2) {
        most = most + Ivl::from((w - wide * h).mag()) * power;
        power = power * reach;
    }
    let height = quadratic([a0, a1, a2]) / uu.sqrt();
    let low = height.mig();
    if !matches!(low.partial_cmp(&0.0), Some(Greater)) {
        return None;
    }
    let to_cone = most
        / (Ivl::from(k.slope().abs()) * Ivl::from(low) * (Ivl::from(1.0) + slope * slope).sqrt());
    let out = [to_plane, to_cone.hi];
    out.iter().all(|v| v.is_finite()).then_some(out)
}

/// Certified bounds on how far the circle `l` stands from `plane` and from the sphere `k`
/// (each point `O + r (cos t X + sin t Y)`), over its whole turn, in outward-rounded
/// intervals ([`Ivl`]): to the plane, `|n . (O - p0)| + r (|n . X| + |n . Y|)` over `|n|`;
/// to the sphere, `|rho - R|` with `rho^2 = |q|^2 + r^2 (cos^2 t |X|^2 + sin^2 t |Y|^2 +
/// sin 2t X . Y) + 2 r (cos t q . X + sin t q . Y)`, `q = O - o`, each angle term taken
/// over its whole range. `None` where either is not finite.
fn circle_off(l: &scx_curve::Circle, plane: &Plane, k: &Sphere) -> Option<[f64; 2]> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let unit = Ivl::new(-1.0, 1.0);
    let f = l.frame();
    let (o, x, y) = (f.origin().map(Ivl::from), iv(*f.x()), iv(*f.y()));
    let r = Ivl::from(l.radius().mm());
    let pf = plane.frame();
    let n = iv(*pf.z());
    let to_plane = (Ivl::from((o - pf.origin().map(Ivl::from)).dot(n).mag())
        + r * Ivl::from(n.dot(x).mag())
        + r * Ivl::from(n.dot(y).mag()))
        / n.dot(n).sqrt();
    let q = o - k.frame().origin().map(Ivl::from);
    let (xx, yy) = (x.dot(x), y.dot(y));
    let rho2 = q.dot(q)
        + r * r * (xx.hull(yy) + unit * Ivl::from(x.dot(y).mag()))
        + Ivl::from(2.0) * r * unit * (Ivl::from(q.dot(x).mag()) + Ivl::from(q.dot(y).mag()));
    let rho = rho2.sqrt();
    let big = Ivl::from(k.radius().mm());
    let to_sphere = (rho - big).mag();
    let out = [to_plane.hi, to_sphere];
    out.iter().all(|v| v.is_finite()).then_some(out)
}
