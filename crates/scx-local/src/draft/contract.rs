// Written for solidcorex. Apache-2.0.
//! A complete round wall that a draft contracts, built as the body less the radial sweep
//! between its old and new surfaces (the pin's `local_operation::contract_complete_cone`,
//! with `complete_cylinder_boundary`, `coaxial_slab`, `radial_sweep`, `fixed_rim_plane` and
//! `rims_by_end`).
//!
//! The route is chosen by geometry before anything is built, as the pin chooses it, and an
//! error on it is the draft's error: nothing falls back to [`replace_faces`]. It is taken
//! where:
//!
//! 1. one face is drafted, a cylinder or a cone becoming a cylinder or a cone, on the old
//!    axis within the tolerance over the wall's extent (its origin's offset from the old
//!    axis plus its tilt times the extent);
//! 2. the face is the whole wall: one loop of seam uses and rim arcs, each arc on the old
//!    surface's circle at one of two end heights, the arcs at each end running a whole turn
//!    together, and every face across a rim a plane;
//! 3. the body is a solid, its material on the axis side of the wall (a pin, not a hole),
//!    with one material region, and, where the old wall is a cone, no cavity (the pin leaves
//!    a shelled cone to its local operation);
//! 4. at both end heights both radii are past the tolerance and the new one is nowhere past
//!    the old by more than the tolerance (the radii are affine in height, so this holds
//!    across the slab), and at one end at least the new one is below the old by more: an
//!    annular cap there.
//!
//! The sweep `r_new(h) <= rho <= r_old(h)` over the slab is the revolution of its meridian,
//! a trapezoid (a triangle where an end is the hinge), about the old axis, and the result is
//! the body less it ([`scx_boolean::boolean`]): a face inside the annulus, such as a cavity
//! beside the wall, is cut away with it, where [`replace_faces`] would leave it inside. The
//! sweep's inner wall is the drafted face in the result's lineage.
//!
//! [`replace_faces`]: crate::replace_faces

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_make::Turn;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{Drafted, out_sign};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::wedge::operand_as;

/// A round surface's axis: origin and unit direction, and the radius as an affine function
/// of the height along it.
#[derive(Clone, Copy)]
struct Round {
    o: Point3,
    z: Vec3,
    /// The radius at height 0 and its growth per unit of height.
    r0: f64,
    k: f64,
}

impl Round {
    fn of(s: &Surface) -> Option<Self> {
        let (frame, cone) = match s {
            Surface::Cylinder(c) => (*c.frame(), false),
            Surface::Cone(c) => (*c.frame(), true),
            _ => return None,
        };
        let (o, z) = (frame.origin(), frame.z().as_vec());
        // Two points of one ruling give the radius law along `z`.
        let at = |v: f64| {
            let p = s.point(Point2::new(0.0, v));
            let h = (p - o).dot(z);
            (h, ((p - o) - z * h).length())
        };
        let ((h0, a), (h1, b)) = (at(0.0), at(1.0));
        let k = if cone { (b - a) / (h1 - h0) } else { 0.0 };
        let r0 = a - k * h0;
        (k.is_finite() && r0.is_finite()).then_some(Self { o, z, r0, k })
    }

    fn radius(self, h: f64) -> f64 {
        self.r0 + self.k * h
    }
}

/// The route, chosen: the face, the old axis, the end heights on it and the radii there.
pub(super) struct Contract {
    face: FaceId,
    axis: Round,
    heights: [f64; 2],
    /// The new radii at the end heights.
    new: [f64; 2],
    /// The wall's rims at the two end heights (the pin's `rims_by_end`), and whether each end
    /// is closed by an annular cap (the new radius below the old), where the sweep's rim
    /// takes the old rim's place.
    rims: [Vec<EdgeId>; 2],
    caps: [bool; 2],
    /// The sweep's meridian and the frame it turns in.
    meridian: Region,
    frame: Frame,
    /// The drafted surface, which the sweep's inner wall takes as it is.
    surface: Surface,
}

/// The route for drafting `face` onto `new` (module docs), or `None` where it is not taken.
pub(super) fn choose(
    body: &Brep,
    with: &[(FaceId, Surface)],
) -> Result<Option<Contract>, LocalError> {
    let [(f, new)] = with else {
        return Ok(None);
    };
    let tol = body.resolution().xsect().mm();
    let face = body.face(*f).ok_or(LocalRefusal::NoFace(*f))?;
    let (Some(was), Some(now)) = (Round::of(face.surface()), Round::of(new)) else {
        return Ok(None);
    };
    if face.loops().len() != 1 {
        return Ok(None);
    }
    // 2. The rims: each arc's height and radius on the old axis, and its share of a turn.
    // Any other edge of the loop runs across the wall: a cut, where a recess (a notch through
    // a rim) cuts into it (the pin's `SideBoundary::cuts`, #18252).
    let mut ends: Vec<(f64, f64)> = Vec::new();
    let mut cuts = Vec::new();
    let mut arcs: Vec<(EdgeId, f64)> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        if e.fins().all(|fin| fin.face == *f) {
            continue;
        }
        let on_planes = e.fins().all(|fin| {
            fin.face == *f
                || body
                    .face(fin.face)
                    .is_some_and(|g| matches!(g.surface(), Surface::Plane(_)))
        });
        let rim = match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } if on_planes => {
                let centre = c.frame().origin();
                let h = (centre - was.o).dot(was.z);
                let off = ((centre - was.o) - was.z * h).length();
                let tilt = c.frame().z().as_vec().cross(was.z).length();
                let r = c.radius().mm();
                (off <= tol && tilt * r <= tol && (r - was.radius(h)).abs() <= tol)
                    .then_some((c, interval, h))
            }
            _ => None,
        };
        let Some((c, interval, h)) = rim else {
            cuts.push(e.id());
            continue;
        };
        let Some(period) = c.domain().period() else {
            return Ok(None);
        };
        let share = (interval.max() - interval.min()) / period;
        arcs.push((e.id(), h));
        match ends.iter_mut().find(|(at, _)| (at - h).abs() <= tol) {
            Some((_, s)) => *s += share,
            None => ends.push((h, share)),
        }
    }
    // An arc on the old circle between the end heights (a recess's floor meeting the wall) is
    // a cut too: the rims are the arcs at the lowest and the highest heights.
    if ends.len() > 2 && !cuts.is_empty() {
        let lo = ends.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
        let hi = ends.iter().map(|x| x.0).fold(f64::NEG_INFINITY, f64::max);
        let inner = |h: f64| (h - lo).abs() > tol && (h - hi).abs() > tol;
        cuts.extend(arcs.iter().filter(|a| inner(a.1)).map(|a| a.0));
        ends.retain(|x| !inner(x.0));
    }
    let [(h0, s0), (h1, s1)] = ends.as_slice() else {
        return Ok(None);
    };
    let whole = |s: f64, h: f64| (s - 1.0).abs() * core::f64::consts::TAU * was.radius(h) <= tol;
    if cuts.is_empty() && (!whole(*s0, *h0) || !whole(*s1, *h1)) {
        return Ok(None);
    }
    let heights = if h0 < h1 { [*h0, *h1] } else { [*h1, *h0] };
    // The rims by end: the arcs at the end heights that are not cuts (the pin's
    // `rims_by_end`, a cut across the wall no rim).
    let rims = heights.map(|at| {
        arcs.iter()
            .filter(|(e, h)| (h - at).abs() <= tol && !cuts.contains(e))
            .map(|a| a.0)
            .collect::<Vec<_>>()
    });
    // With cuts, the recesses must lie inside the old support (`recesses_inside`).
    if !cuts.is_empty() && !recesses_inside(body, *f, was, heights, &cuts, tol) {
        return Ok(None);
    }
    // 1. The new axis on the old one over the extent.
    let extent = heights.iter().fold(0.0_f64, |m, h| m.max(h.abs()));
    let away = now.o - was.o;
    let off = (away - was.z * away.dot(was.z)).length();
    let tilt = was.z.cross(now.z).length();
    if off + tilt * extent > tol {
        return Ok(None);
    }
    // 3. A solid's pin, one material region, no cavity round a cone.
    let solid = body.regions().filter(|r| r.is_solid()).count();
    if solid != 1
        || (matches!(face.surface(), Surface::Cone(_)) && body.regions().len() != 2)
        || out_sign(body, *f)? * outward(face.surface(), was) <= 0.0
    {
        return Ok(None);
    }
    // 4. The radii at the ends, the new one on its own axis at the same plane.
    let along = |h: f64| {
        let p = was.o + was.z * h;
        (p - now.o).dot(now.z)
    };
    let old = heights.map(|h| was.radius(h));
    let inner = heights.map(|h| now.radius(along(h)));
    let mut caps = [false; 2];
    for ((w, n), cap) in old.iter().zip(&inner).zip(&mut caps) {
        if !(*w > tol && *n > tol && n - w <= tol) {
            return Ok(None);
        }
        *cap = n - w < -tol;
    }
    if !caps.iter().any(|&c| c) {
        return Ok(None);
    }
    // The sweep's meridian, in the plane of the axis and the old frame's x: (radius, height),
    // an end at the hinge one corner. The revolve turns it about its frame's y axis: y along
    // the old axis, x the old frame's x.
    let [a, b] = heights;
    let mut corners = vec![
        Point2::new(inner[0], a),
        Point2::new(old[0], a),
        Point2::new(old[1], b),
        Point2::new(inner[1], b),
    ];
    corners.dedup_by(|p, q| p.distance(*q) <= tol);
    let segments: Vec<Segment> = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q))
        .collect();
    let Ok(meridian) = Region::new(segments, Vec::new(), body.resolution()) else {
        return Ok(None);
    };
    let x = match face.surface() {
        Surface::Cylinder(s) => s.frame().x().as_vec(),
        Surface::Cone(s) => s.frame().x().as_vec(),
        _ => return Ok(None),
    };
    let Some(frame) = Frame::new(was.o, x.cross(was.z), x) else {
        return Ok(None);
    };
    Ok(Some(Contract {
        face: *f,
        axis: was,
        heights,
        new: inner,
        rims,
        caps,
        meridian,
        frame,
        surface: new.clone(),
    }))
}

/// The most faces a wall's recesses may have for [`recesses_inside`] to prove them (the pin's
/// `RECESS_FACES`).
const RECESS_FACES: usize = 64;

/// Whether the recesses cut into the wall `f` (on the round `was`, over the slab `heights`)
/// lie inside its old support, so that the body less the radial sweep takes exactly what the
/// drafted wall leaves out, as for a whole wall (the pin's `recesses_inside`, #18252). The
/// recesses are the faces across the `cuts` and the faces joined to them through edges, short
/// of the wall and the planes across its rims (at most [`RECESS_FACES`]). Each is proved
/// inside the old support grown by `tol` within the slab's heights grown by it
/// ([`OldWall::holds_face`]).
///
/// Any other surface, or an edge not proved, is not proved: `false`, and the draft is left to
/// [`replace_faces`](crate::replace_faces) (which refuses it as before).
fn recesses_inside(
    body: &Brep,
    f: FaceId,
    was: Round,
    heights: [f64; 2],
    cuts: &[EdgeId],
    tol: f64,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    // the planes across the rims: the faces across the wall's edges that are not cuts
    let rims: Vec<FaceId> = face
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| !cuts.contains(&e.id()))
        .flat_map(|e| e.fins().map(|x| x.face))
        .filter(|&g| g != f)
        .collect();
    let mut recess: Vec<FaceId> = Vec::new();
    let join = |g: FaceId, recess: &mut Vec<FaceId>| {
        if g != f && !rims.contains(&g) && !recess.contains(&g) {
            recess.push(g);
        }
    };
    for &e in cuts {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        for fin in edge.fins() {
            join(fin.face, &mut recess);
        }
    }
    let mut next = 0;
    while let Some(&g) = recess.get(next) {
        next += 1;
        if recess.len() > RECESS_FACES {
            return false;
        }
        let Some(joined) = body.face(g) else {
            return false;
        };
        for u in joined.uses() {
            for fin in u.edge().fins() {
                join(fin.face, &mut recess);
            }
        }
    }
    if recess.is_empty() {
        return false;
    }
    let wall = OldWall {
        axis: was,
        heights,
        tol,
        vertices: face.uses().map(|u| u.start().id()).collect(),
    };
    recess.iter().all(|&g| wall.holds_face(body, f, g))
}

/// The old support of a drafted wall, as [`recesses_inside`] proves points inside it (the
/// pin's `OldWall`): its axis and radius law, its slab's heights, the tolerance, and the
/// wall's vertices.
struct OldWall {
    axis: Round,
    heights: [f64; 2],
    tol: f64,
    /// The wall's vertices: an edge's end at one of them is on the old support (the
    /// topology's word, not a distance test).
    vertices: Vec<VertexId>,
}

impl OldWall {
    /// Whether every point of the recess face `g` is inside: `g = rho - r(h) <= tol` (`rho` the
    /// distance from the axis, `r(h)` the old radius at the height `h`) and `h` within the
    /// slab's heights grown by `tol`.
    ///
    /// `rho - r(h)` is convex along every line (a norm of an affine map less an affine
    /// function), so over a plane face (in its boundary's convex hull) and over a cylinder face
    /// of any axis (each ruling through a point of it leaves the face at its boundary) it
    /// peaks on the face's boundary: the face holds where each of its edges does
    /// ([`Self::holds_edge`]). The pin proves the same peak on `rho^2 - r(h)^2`, which is not
    /// convex, from its tilt for a plane and from a one-signed slope along the rulings for a
    /// cylinder, and tries the face's enclosure first (the union of its edges' boxes, here
    /// each edge's own box); convexity proves both kinds with no condition. Any other surface
    /// (a sphere, a torus, a cone, a spline) is not proved.
    fn holds_face(&self, body: &Brep, f: FaceId, g: FaceId) -> bool {
        let Some(face) = body.face(g) else {
            return false;
        };
        matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_))
            && face.uses().all(|u| self.holds_edge(u.edge(), f))
    }

    /// Whether every point of the edge `e` of a recess face is inside, within its recorded
    /// accuracy (the pin's `OldWall::holds_edge`): an edge of the wall `f` lies on the old
    /// support; any other holds where every corner of its curve's box
    /// ([`Curve::enclose_tight_over`]) does (`rho - r(h)` is convex, so it peaks over a box at
    /// a corner); or, where that box reaches past (an arc ending on the wall, whose box's
    /// corner stands outside it), a circular arc between two distinct vertices holds where
    /// it peaks at its ends ([`Self::arc_peaks_at_its_ends`]). Any other curve is not proved.
    fn holds_edge(&self, e: scx_brep::Edge<'_>, f: FaceId) -> bool {
        if e.fins().any(|fin| fin.face == f) {
            return true;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let acc = e.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm());
        let t = self.tol - acc;
        let b = curve.enclose_tight_over(interval.min(), interval.max());
        let (lo, hi) = (self.heights[0] - self.tol, self.heights[1] + self.tol);
        let corners = [b.x.lo, b.x.hi].into_iter().all(|x| {
            [b.y.lo, b.y.hi].into_iter().all(|y| {
                [b.z.lo, b.z.hi].into_iter().all(|z| {
                    let (gv, h, err) = self.g_at(Point3::new(x, y, z));
                    gv + err <= t && h >= lo && h <= hi
                })
            })
        });
        if corners {
            return true;
        }
        let (start, end) = (e.start(), e.end());
        if start.id() == end.id() {
            return false;
        }
        let Curve::Circle(arc) = curve else {
            return false;
        };
        // `g2 = rho^2 - r^2` at the ends: 0 at a vertex of the wall, else enclosed there.
        let mut highest = 0.0_f64;
        for v in [start, end] {
            if self.vertices.contains(&v.id()) {
                continue;
            }
            let Some((g2, _)) = self.equation_at(ivl_point(v.point())) else {
                return false;
            };
            highest = highest.max(g2.hi);
        }
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        let middle = curve.point(0.5 * (interval.min() + interval.max()));
        self.arc_peaks_at_its_ends(arc, ends, middle, highest, t)
    }

    /// `rho - r(h)` at `p`, its height `h`, and a bound on its rounding.
    fn g_at(&self, p: Point3) -> (f64, f64, f64) {
        let was = self.axis;
        let d = p - was.o;
        let h = d.dot(was.z);
        let rho = (d - was.z * h).length();
        let mag = d.x.abs() + d.y.abs() + d.z.abs() + was.r0.abs() + (was.k * h).abs();
        (rho - was.radius(h), h, scx_num::certified::gamma(16) * mag)
    }

    /// `g2 = rho^2 - r(h)^2` over the point `p` and the radius `r(h)` there, in interval
    /// arithmetic (the pin's `OldWall::equation_at`); `None` where `h` is outside the slab's
    /// heights grown by the tolerance or `r` is not above the tolerance.
    fn equation_at(&self, p: Point3<Ivl>) -> Option<(Ivl, Ivl)> {
        let was = self.axis;
        let z = ivl_vec(was.z);
        let x = p - ivl_point(was.o);
        let h = x.dot(z);
        let tol = Ivl::from(self.tol);
        let (bottom, top) = (
            Ivl::from(self.heights[0]) - tol,
            Ivl::from(self.heights[1]) + tol,
        );
        if !(h.is_finite() && h.lo >= bottom.hi && h.hi <= top.lo) {
            return None;
        }
        let r = Ivl::from(was.r0) + Ivl::from(was.k) * h;
        if !(r.is_finite() && r.lo > self.tol) {
            return None;
        }
        let perp = x - z * h;
        let g2 = perp.dot(perp) - r * r;
        g2.is_finite().then_some((g2, r))
    }

    /// Whether `g2 = rho^2 - r(h)^2` stays within `2 r t + t^2` (so `rho <= r + t`) over the
    /// arc of the circle `arc` from `ends[0]` to `ends[1]` through `middle`, where `g2` is at
    /// most `highest` at the ends (the pin's `OldWall::arc_peaks_at_its_ends`).
    ///
    /// On the circle `P = c + R (cos s X + sin s Y)`, with `w = cos s (X.z) + sin s (Y.z)`
    /// (`|w| <= sigma`, `sigma^2 = (X.z)^2 + (Y.z)^2`), the squared distance from the axis is
    /// `rho^2 = |c_perp|^2 + R^2 + 2 R (p cos s + q sin s) - R^2 w^2`
    /// (`p = c_perp.X`, `q = c_perp.Y`) and `h = h_c + R w`, so `g2` is the model
    /// `A + B cos(s - s*)` (`B >= 0`, `(cos s*, sin s*)` along `(p, q)`) less
    /// `R^2 w^2 + 2 k r(h_c) R w + k^2 R^2 w^2`, which is at most
    /// `dev = R^2 sigma^2 (1 + k^2) + 2 |k| r(h_c) R sigma` either way. The model peaks at an
    /// end unless the arc holds `s*`, the point `F = c + R (p X + q Y) / |(p, q)|`: proved
    /// missed by `F` and `middle` on opposite sides of the chord. Then
    /// `g2 <= highest + 2 dev` over the arc. The band is taken at the least radius over the
    /// arc, `r(h_c) - |k| R sigma` (the pin takes it at `r(h_c)`, which overstates it by
    /// `2 |k| R sigma t` where the arc dips below its centre's height). A centre on the axis
    /// (`p = q = 0`) makes the model constant. Every sign is proved in interval arithmetic:
    /// else `false`.
    fn arc_peaks_at_its_ends(
        &self,
        arc: &scx_curve::Circle,
        ends: [Point3; 2],
        middle: Point3,
        highest: f64,
        t: f64,
    ) -> bool {
        if t.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let frame = arc.frame();
        let z = ivl_vec(self.axis.z);
        let (xa, ya, n) = (
            ivl_vec(frame.x().as_vec()),
            ivl_vec(frame.y().as_vec()),
            ivl_vec(frame.z().as_vec()),
        );
        let c = ivl_point(frame.origin());
        let Some((_, rc)) = self.equation_at(c) else {
            return false;
        };
        let off = c - ivl_point(self.axis.o);
        let c_perp = off - z * off.dot(z);
        let (p, q) = (c_perp.dot(xa), c_perp.dot(ya));
        let (xz, yz) = (xa.dot(z), ya.dot(z));
        let radius = Ivl::from(arc.radius().mm());
        let k = Ivl::from(self.axis.k);
        let k_abs = Ivl::from(self.axis.k.abs());
        let sigma = (xz * xz + yz * yz).sqrt();
        let two = Ivl::from(2.0);
        let dev = radius * radius * sigma * sigma * (Ivl::from(1.0) + k * k)
            + two * k_abs * rc * radius * sigma;
        let peak = Ivl::from(highest) + two * dev;
        let least = rc - k_abs * radius * sigma;
        let tt = Ivl::from(t);
        let band = two * Ivl::from(least.lo) * tt + tt * tt;
        if !(least.lo > 0.0 && peak.is_finite() && band.is_finite() && peak.hi <= band.lo) {
            return false;
        }
        let length = (p * p + q * q).sqrt();
        if length.hi <= 0.0 {
            return true;
        }
        if length.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let far = c + (xa * p + ya * q) * (radius / length);
        let [e0, e1] = ends.map(ivl_point);
        let chord = e1 - e0;
        let side = |at: Point3<Ivl>| chord.cross(at - e0).dot(n);
        let (fs, ms) = (side(far), side(ivl_point(middle)));
        (fs.lo > 0.0 && ms.hi < 0.0) || (fs.hi < 0.0 && ms.lo > 0.0)
    }
}

/// A point as three point intervals.
fn ivl_point(p: Point3) -> Point3<Ivl> {
    p.map(Ivl::from)
}

/// A vector as three point intervals.
fn ivl_vec(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The sign of the old surface's natural normal along the radius away from the axis.
fn outward(s: &Surface, axis: Round) -> f64 {
    let uv = Point2::new(0.0, 0.0);
    let p = s.point(uv);
    let h = (p - axis.o).dot(axis.z);
    let radial = (p - axis.o) - axis.z * h;
    s.normal(uv, [scx_nurbs::Approach::Above; 2])
        .map_or(0.0, |n| n.as_vec().dot(radial).signum())
}

/// The body less the radial sweep of `c` (module docs).
///
/// # Errors
///
/// The Boolean's own error ([`LocalError::Boolean`], a cancelled one
/// [`LocalError::Stopped`]); [`LocalDefect::Make`] where the sweep, whose meridian the
/// choice made, cannot be revolved.
pub(super) fn build(
    body: &Brep,
    c: &Contract,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let [h0, h1] = c.heights;
    let tol = body.resolution().xsect().mm();
    let sweep =
        scx_make::revolve(&c.meridian, &c.frame, Turn::Full, cx).map_err(LocalDefect::Make)?;
    // The sweep's inner wall: the wall on the new radii at both ends (the outer wall meets
    // it at a hinge, so one end alone does not tell them apart).
    let inner = sweep
        .body
        .faces()
        .find(|g| {
            Round::of(g.surface()).is_some_and(|r| {
                [(h0, c.new[0]), (h1, c.new[1])].iter().all(|&(h, want)| {
                    let p = c.axis.o + c.axis.z * h;
                    (r.radius((p - r.o).dot(r.z)) - want).abs() <= tol
                })
            })
        })
        .map(scx_brep::Face::id);
    // The inner wall takes the drafted surface itself, the same cone to rounding, run the
    // other way in `u` where its normal faces against the revolve's (an exact reversal, so
    // the result's wall is the draft's surface to the bit, turned as the Boolean turns it).
    let doc = cx.doc;
    let mut tool = sweep.body.edit();
    if let Some(g) = inner {
        let made = sweep.body.face(g).ok_or(LocalRefusal::NoFace(g))?.surface();
        let turned = outward(made, c.axis) * outward(&c.surface, c.axis) < 0.0;
        let rec = tool.face_mut(g).ok_or(LocalRefusal::NoFace(g))?;
        rec.surface = if turned {
            c.surface.reversed(ParamAxis::U).0
        } else {
            c.surface.clone()
        };
        tool.write_pcurves(g, doc).map_err(LocalDefect::Pcurves)?;
    }
    let (tool, _) = tool.finish(doc).map_err(|u| LocalDefect::Finish(u.cause))?;
    let done = match scx_boolean::boolean(body, &tool, BooleanOp::Subtract, cx) {
        Ok(done) => done,
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e) => return Err(LocalError::Boolean(e)),
    };
    // The lineage: the sweep's inner wall is the drafted face, and on a capped end its rim is
    // the old rim it takes the place of, as the pin copies the rims' marks across
    // (`contract_complete_cone`'s pairs from `rims_by_end`); at the hinge the old rim stays.
    let middle = 0.5 * (h0 + h1);
    let rim_of = |t: EdgeId| -> Vec<scx_brep::Origin> {
        let Some(e) = tool.edge(t) else {
            return Vec::new();
        };
        let on_wall = e.fins().any(|fin| Some(fin.face) == inner);
        if !on_wall || e.fins().all(|fin| Some(fin.face) == inner) {
            return Vec::new();
        }
        let end = usize::from((e.start().point() - c.axis.o).dot(c.axis.z) > middle);
        match (c.caps.get(end), c.rims.get(end)) {
            (Some(true), Some(rims)) => rims.iter().map(|&r| scx_brep::Origin::Edge(r)).collect(),
            _ => Vec::new(),
        }
    };
    let mut changes = done.changes;
    let operand = scx_brep::Operand::from_raw(1);
    operand_as(&mut changes, |op, x| match x {
        _ if op != operand => Vec::new(),
        scx_brep::Entity::Face(g) if Some(g) == inner => vec![scx_brep::Origin::Face(c.face)],
        scx_brep::Entity::Edge(t) => rim_of(t),
        _ => Vec::new(),
    });
    Ok(Done::new(
        done.body,
        changes,
        Report::empty(done.report.work),
    ))
}

#[cfg(test)]
mod tests;
