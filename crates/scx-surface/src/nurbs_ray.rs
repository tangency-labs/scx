// Written for solidcorex. Apache-2.0.
//! A ray's meetings with a NURBS surface as the pin's ray fire finds them, sampled (row
//! `PF3769`, [`Owed::PointClass`](scx_num::cert::Owed::PointClass)): the Sample arm of point
//! classification reads each NURBS face a ray meets by this, where the Prove arm runs the
//! certified box search ([`crate::intersect_curve`], `nurbs_hits`).
//!
//! The pin's `SmBrep::RayFire` (`topology::brep::p2::ray_fire`, `SolverOperation::Rayfire`)
//! walks each face's surface tree, keeping a branch only where the ray, grown by the
//! tolerance, enters its box (`MayContainAnswer`), and solves each leaf left by a local f64
//! solve: nothing bounds a root it does not converge to. In scx's form, on the surface's
//! [`PatchTree`]:
//!
//! - a node is kept where the ray over `[0, len]` enters its control box grown by `tol`, and
//!   a leaf is one Bezier patch of the surface (a knot span pair: the pin's solve cache is
//!   built with no chord-height or angle tolerance, so its leaves are the exact patches);
//! - each patch kept is solved as the pin's `SmLSIGlobalSolver::LocalSolve` solves a leaf
//!   (`surface::surface::p10::LsiGlobalSolver::local_solve_branch`): the ray's stretch in the
//!   patch's box, grown by twice the tolerance, is the line interval; the guess is its middle,
//!   dropped to the tangent plane at the patch's middle, then (where that leaves the patch) the
//!   interval's tenth and ninth tenths, then the patch's middle against the interval's
//!   middle, start and end; each guess is solved by the pin's local curve-surface solve
//!   ([`Local::local_solve`], `Surface::local_curve_intersect`); where the first guess's root
//!   has the ray within 20 degrees of the tangent plane, the ray's other meeting with the
//!   surface's osculating circle there is one more guess (`classify_curve_surface_xsect_point`,
//!   row PF4025: a ray crossing a rounded edge twice, once near a patch's end);
//! - then the ray's crossings of the patch are looked for by halving the patch as the ray sees it,
//!   until every part of it is decided or the ray is undecided ([`across`], row PF10772);
//! - two hits within `tol` of each other along the ray are one.
//!
//! In place of the pin's search with "Certify geometry" off (`LsiGlobalSolver::add_sampled_roots`:
//! the local solve from a 3 x 3 grid over the patch, and from its border where the normal faces the
//! ray the other way there than at every crossing found). A wall that bends back can be crossed three
//! times by a ray in one patch. The grid then finds the two far ones, one of each side, so the
//! border is not looked at, and the first crossing, the one that tells the side, is missed.
//!
//! Not ported (row PF3769, research 88): the pseudo-box narrowing of the line interval, the
//! patch normal map's "no other crossing" decision, the boundary solves at the patch's
//! discontinuities, and the trimmed cache's splitting of patches along the face's trim (the
//! caller classifies hits against the face).
//!
//! A hit is a [`Contact::Crossing`] where the surface has a normal there, else
//! [`Contact::Tangent`]; the caller reads how steeply the ray meets it. The arithmetic is plain
//! `f64` and nothing is proved: the answer is sampled, never a bound.

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::span_tree::SpanBox;
use scx_nurbs_surface::patch_tree::PatchTree;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::intersect::{Contact, CurveSurfaceHit};
use crate::nurbs_hits::Halt;
use crate::nurbs_hits::seeded::{Cell, Local};

mod across;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The pin's angle, in degrees, within which a ray runs near the tangent plane at a root and
/// its other crossing nearby is guessed (`classify_curve_surface_xsect_point`: "not within 20
/// degrees of tangency").
const NEAR_TANGENT_DEG: f64 = 20.0;

/// A hit: the ray's parameter, the surface's, the point and the contact.
type Hit = (f64, Point2, Point3, Contact);

/// The ray's frame and the walk's limits.
struct Ray<'a> {
    surface: &'a NurbsSurface<3>,
    /// The ray as a curve, `o + t d`, for the local solve.
    line: Curve,
    o: Point3,
    d: Vec3,
    len: f64,
    tol: f64,
    /// Where Newton may move: `se` within the surface's domain.
    within: Extent2d,
    stop: &'a Stop,
}

/// The meetings of the ray `o + t d` (`d` a unit vector), `t` in `[0, len]`, with the NURBS
/// surface `n` inside `se`, within `tol`, as the pin's ray fire finds them (module doc), sorted
/// by `t`. Each is a [`CurveSurfaceHit::Point`] whose `t` is the distance along the ray. Only a
/// decision site's sampled arm calls it: it takes that arm's `licence`.
///
/// One unit of `budget` for each tree node and patch tested and for each Newton step and each step
/// tried of the local solve; of the halving ([`across`]) one, more at a high degree, for each part
/// read and each Newton step. `stop` is polled at each node and at each charge of the halving.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop` is
/// set, and [`SurfaceError::Undecided`] for a meeting whose parameter in `se` is not at its point
/// and where the halving leaves a part of a patch undecided (a ray in the surface, touching it, or
/// through a pole); none returns a partial answer.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ray_hits_sampled(
    _licence: &Licence<'_>,
    n: &NurbsSurface<3>,
    o: Point3,
    d: Vec3,
    len: f64,
    se: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let Ok(line) = Line::new(o, d) else {
        return Err(SurfaceError::Undecided { t: 0.0 });
    };
    // A face across a closed net's seam has a box from below the domain's start to above it:
    // its points past an end are the net's near the other (PF3595, as the certified search
    // reads them). Each part of the box taken by whole periods into the domain is walked, and
    // each hit's parameters moved back into `se`; a crossing at the seam found from both
    // parts is one (the run below).
    // perf: one walk per part, only for a box across a closed net's seam.
    let parts = crate::nurbs_hits::seam_parts(n, se, tol);
    let tree = n.patch_tree();
    let mut hits: Vec<Hit> = Vec::new();
    for part in parts
        .as_deref()
        .unwrap_or_else(|| core::slice::from_ref(se))
    {
        let Some(within) = part.intersect(n.domain()) else {
            continue;
        };
        let ray = Ray {
            surface: n,
            line: Curve::Line(line),
            o,
            d,
            len,
            tol,
            within,
            stop,
        };
        let from = hits.len();
        ray.walk(tree, &mut hits, budget)?;
        if parts.is_some() {
            for h in hits.iter_mut().skip(from) {
                h.1 = crate::nurbs_hits::seam_home(n, se, h.1);
                if !crate::nurbs_hits::stands_at(n, h.1, h.2, tol) {
                    return Err(SurfaceError::Undecided { t: h.0 });
                }
            }
        }
    }
    hits.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.x.total_cmp(&b.1.x))
            .then(a.1.y.total_cmp(&b.1.y))
    });
    // two runs that end within the tolerance of each other along the ray found one root
    let mut out: Vec<CurveSurfaceHit> = Vec::with_capacity(hits.len());
    let mut last = f64::NEG_INFINITY;
    for (t, uv, point, contact) in hits {
        if t - last <= tol {
            continue;
        }
        last = t;
        out.push(CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        });
    }
    Ok(out)
}

fn tick(budget: &mut Budget) -> Result<(), Halt> {
    budget.charge(1).map_err(Halt::Exhausted)
}

impl Ray<'_> {
    /// Where the ray over `[0, len]` lies in `b` grown by the tolerance: its stretch of `t`
    /// there, `None` where it misses.
    fn enters(&self, b: &SpanBox<3>) -> Option<Ivl> {
        let o = [self.o.x, self.o.y, self.o.z];
        let d = [self.d.x, self.d.y, self.d.z];
        let (mut lo, mut hi) = (0.0_f64, self.len);
        for (((&blo, &bhi), &ok), &dk) in b.lo.iter().zip(&b.hi).zip(&o).zip(&d) {
            let (a, z) = (blo - self.tol, bhi + self.tol);
            // a box with a coordinate not a number bounds nothing: the patch is looked at
            let Some(order) = a.partial_cmp(&z) else {
                continue;
            };
            if order == core::cmp::Ordering::Greater {
                return None;
            }
            if dk == 0.0 {
                if ok < a || ok > z {
                    return None;
                }
                continue;
            }
            let (t0, t1) = ((a - ok) / dk, (z - ok) / dk);
            let (t0, t1) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
            lo = lo.max(t0);
            hi = hi.min(t1);
            if lo > hi {
                return None;
            }
        }
        Some(Ivl::new(lo, hi))
    }

    /// The tree walk, node by node in pre-order (module doc).
    fn walk(
        &self,
        tree: &PatchTree<3>,
        hits: &mut Vec<Hit>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let mut todo = vec![0_usize];
        while let Some(i) = todo.pop() {
            self.stop.check().map_err(|_| Halt::Stopped)?;
            tick(budget)?;
            // (a surface with no patches among them: a node not there is not a miss)
            let Some(node) = tree.nodes().get(i) else {
                return Err(Halt::Undecided(0.0));
            };
            if self.enters(&node.bounds.bbox).is_none() {
                continue;
            }
            match node.halves {
                // the second half is pushed first, so the first is walked first
                Some([a, b]) => todo.extend([b, a]),
                None => {
                    for k in node.run.clone() {
                        let (Some(&[su, sv]), Some(pb)) =
                            (tree.patches().get(k), tree.patch_boxes().get(k))
                        else {
                            return Err(Halt::Undecided(0.0));
                        };
                        tick(budget)?;
                        if let Some(stretch) = self.enters(&pb.bbox) {
                            self.patch(su, sv, stretch, hits, budget)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The patch `(su, sv)`, which the ray meets over `stretch` of its box: the pin's leaf
    /// solve, and every crossing of the patch (module doc).
    fn patch(
        &self,
        su: usize,
        sv: usize,
        stretch: Ivl,
        hits: &mut Vec<Hit>,
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let n = self.surface;
        let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
        let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
            (ku.get(su), ku.get(su + 1), kv.get(sv), kv.get(sv + 1))
        else {
            return Err(Halt::Undecided(stretch.lo));
        };
        let (lo, hi) = (self.within.min(), self.within.max());
        let (u0, u1, v0, v1) = (u0.max(lo.x), u1.min(hi.x), v0.max(lo.y), v1.min(hi.y));
        // (the pin's "remaining domain has a zero length dimension": no work)
        if !(u0 < u1 && v0 < v1) {
            return Ok(());
        }
        // The line interval: the ray's stretch in the box, expanded by more than the
        // tolerance (the pin's [B242]), from just behind the ray's start (the pin's band a
        // ray's roots are looked for in).
        let behind = EFF_ZERO * (1.0 + self.o.x.abs().max(self.o.y.abs()).max(self.o.z.abs()))
            + 2.0 * self.tol;
        let t = Ivl::new(
            (stretch.lo - 2.0 * self.tol).max(-behind),
            stretch.hi + 2.0 * self.tol,
        );
        let cell = Cell {
            u: Ivl::new(u0, u1),
            v: Ivl::new(v0, v1),
            t,
        };
        let local = Local {
            n,
            c: &self.line,
            tol: self.tol,
        };
        let at = |f: f64| t.lo + f * (t.hi - t.lo);
        let mid = cell.mid();
        let drop = |t: f64| local.tangent_drop(mid, self.line.point(t));
        // The guesses (`LocalSolve`): the interval's middle dropped to the tangent plane at
        // the patch's middle; where that leaves the patch, its tenth, then its ninth tenth;
        // where those leave it too, the first clamped into the patch and the patch's middle
        // against the interval's middle, start and end.
        let eps = EFF_ZERO * (1.0 + (u1 - u0).max(v1 - v0));
        let inside = |uv: Point2, eps: f64| {
            u0 - eps <= uv.x && uv.x <= u1 + eps && v0 - eps <= uv.y && uv.y <= v1 + eps
        };
        let mut guesses: Vec<(Point2, f64)> = Vec::with_capacity(4);
        let (mut first_t, mut first_uv) = (at(0.5), drop(at(0.5)));
        if !inside(first_uv, eps) {
            (first_t, first_uv) = (at(0.1), drop(at(0.1)));
            if !inside(first_uv, 0.0) {
                (first_t, first_uv) = (at(0.9), drop(at(0.9)));
                if !inside(first_uv, 0.0) {
                    first_uv = cell.clamp(first_uv);
                    guesses.extend([0.5, 0.1, 0.9].map(|f| (mid, at(f))));
                }
            }
        }
        guesses.insert(0, (first_uv, first_t));
        let mut charge = || tick(budget);
        let mut i = 0;
        while let Some(&(uv, t)) = guesses.get(i) {
            i += 1;
            let Some(r) = local.local_solve(&cell, uv, t, &mut charge)? else {
                continue;
            };
            let Some(hit) = self.hit(r.t, r.uv)? else {
                continue;
            };
            hits.push(hit);
            // The pin's look for a second crossing near this one (`LocalSolve`'s
            // `classify_curve_surface_xsect_point`, after the first guess's root only): where
            // the ray runs near the tangent plane, its other meeting with the surface's
            // osculating circle there is one more guess.
            if i == 1
                && let Some(next) = self.near_tangent_guess(&cell, r.uv, r.t)
            {
                guesses.push(next);
            }
        }
        // the patch's crossings, however many and however near its border (row PF10772), in place of the pin's starts on a grid and on the patch's border (`add_sampled_roots`)
        let line = across::Ahead {
            o: self.o,
            dir: self.d,
            behind,
            tol: self.tol,
        };
        let foot = |uv: Point2| {
            let p = local.surface_point(uv)?;
            let t = (p - self.o).dot(self.d);
            Some((t, (p - (self.o + self.d * t)).length()))
        };
        let mut charge = |units: u64| {
            self.stop.check().map_err(|_| Halt::Stopped)?;
            budget.charge(units).map_err(Halt::Exhausted)
        };
        let span = ([u0, u1], [v0, v1]);
        for uv in across::crossings(n, (su, sv), span, &line, &foot, &mut charge)? {
            let (t, _) = foot(uv).ok_or(Halt::Undecided(0.0))?;
            hits.extend(self.hit(t, uv)?);
        }
        Ok(())
    }

    /// The pin's guess at a second crossing near the crossing at the ray's `t` and the
    /// surface's `uv` (`classify_curve_surface_xsect_point`, `surface::surface::p4`, for a
    /// straight curve): where the ray lies within [`NEAR_TANGENT_DEG`] of the tangent plane
    /// and the surface's normal section along it bends, the ray's other meeting with that
    /// section's osculating circle, moved to `uv` by the first partials; clamped into `cell`.
    /// `None` where the ray crosses steeply, the section is flat, the ray meets the circle
    /// once (tangent) or not, or the guess leaves both the interval and the patch.
    fn near_tangent_guess(&self, cell: &Cell, uv: Point2, t: f64) -> Option<(Point2, f64)> {
        let j = self.surface.jet::<2>(uv.to_array(), ABOVE).ok()?;
        let v = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        let (s, su, sv) = (v(0, 0)?, v(1, 0)?, v(0, 1)?);
        let (suu, suv, svv) = (v(2, 0)?, v(1, 1)?, v(0, 2)?);
        let n = su.cross(sv).normalized()?.as_vec();
        // (the pin: no work where the ray is not within 20 degrees of the tangent plane)
        if n.dot(self.d).abs() >= fmath::sin(NEAR_TANGENT_DEG.to_radians()) {
            return None;
        }
        // The normal section along the ray (its plane holds the ray and the normal): its
        // curvature from the fundamental forms, with `d`'s tangent part in `uv`.
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        let (a, b) = (su.dot(self.d), sv.dot(self.d));
        let (w1, w2) = ((g * a - f * b) / det, (e * b - f * a) / det);
        let first = e * w1 * w1 + 2.0 * f * w1 * w2 + g * w2 * w2;
        let second = suu.dot(n) * w1 * w1 + 2.0 * suv.dot(n) * w1 * w2 + svv.dot(n) * w2 * w2;
        let bend = second / first;
        // (a flat section: the ray and the section are two lines, which cross once)
        if first <= 0.0 || !bend.is_finite() || bend.abs() < EFF_ZERO_SQRT {
            return None;
        }
        let radius = 1.0 / bend.abs();
        let centre = s + n * (radius * bend.signum());
        // The ray's meetings with the circle (`line_coplanar_circle_intersect_distinct`: the
        // band the solve's tolerance and the pin's curve band, the point tolerance the
        // solve's), from the ray's point at `t` along `d`.
        let p = self.o.to_vec() + self.d * t;
        let along = (centre - p).dot(self.d);
        let gap = (p + self.d * along - centre).length();
        let band = self.tol + EFF_ZERO_SQRT;
        if gap >= radius {
            return None;
        }
        let half = ((radius + gap) * (radius - gap)).sqrt();
        if gap > radius - band {
            if 2.0 * half <= band && radius - gap <= self.tol {
                return None;
            }
            let at = p + self.d * (along - half);
            if (radius - gap).abs() < (radius - (at - centre).length()).abs() {
                return None;
            }
        }
        // the meeting farther from the ray's point: the one not found
        let (lo, hi) = (along - half, along + half);
        let step = if hi.abs() > lo.abs() { hi } else { lo };
        let found = self.d * step;
        let (b0, b1) = (su.dot(found), sv.dot(found));
        let (n0, n1) = (b0 * g - b1 * f, e * b1 - f * b0);
        if det == 0.0 || det.abs() < n0.abs() * EFF_ZERO || det.abs() < n1.abs() * EFF_ZERO {
            return None;
        }
        let next_uv = Point2::new(uv.x + n0 / det, uv.y + n1 / det);
        let next_t = t + step;
        if !(next_t.is_finite() && next_uv.x.is_finite() && next_uv.y.is_finite()) {
            return None;
        }
        // (a guess outside both the interval and the patch is left to the other starts)
        if (next_t < cell.t.lo || next_t > cell.t.hi) && !cell.holds(next_uv) {
            return None;
        }
        Some((cell.clamp(next_uv), next_t.clamp(cell.t.lo, cell.t.hi)))
    }

    /// The hit at the ray's `t` and the surface's `uv`, where `t` lies on `[0, len]`.
    ///
    /// # Errors
    ///
    /// [`Halt::Undecided`] where the surface has no derivatives there: a meeting not read is not
    /// a miss.
    fn hit(&self, t: f64, uv: Point2) -> Result<Option<Hit>, Halt> {
        if !(0.0..=self.len).contains(&t) {
            return Ok(None);
        }
        let first = self.surface.jet::<1>(uv.to_array(), ABOVE).ok();
        let first = first.and_then(|j| Some((j.get(1, 0)?, j.get(0, 1)?)));
        let Some((su, sv)) = first else {
            return Err(Halt::Undecided(t));
        };
        let normal = Vec3::new(su[0], su[1], su[2]).cross(Vec3::new(sv[0], sv[1], sv[2]));
        let contact = if normal.length_squared() > 0.0 {
            Contact::Crossing
        } else {
            Contact::Tangent
        };
        Ok(Some((t, uv, self.o + self.d * t, contact)))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::budget::Exhausted;
    use scx_num::cert::{DecisionSite, Proofs};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::hash::Rng;
    use scx_num::units::Resolution;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::intersect::{intersect_curve, intersect_line_sampled};
    use crate::surface::Surface;

    /// A rational bicubic over `m x m` spans, rolling twice across its square: a line square
    /// to it may cross it twice inside one patch.
    fn rolling(m: usize) -> NurbsSurface<3> {
        let mut knots = vec![0.0; 4];
        knots.extend((1..m).map(|i| i as f64));
        knots.extend([m as f64; 4]);
        let k = m + 3;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..k {
            for j in 0..k {
                let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
                points.push([x, y, 0.2 * fmath::sin(9.0 * x) * fmath::cos(7.0 * y)]);
                weights.push(1.0 + 0.5 * (1.0 + fmath::sin(3.0 * x + 2.0 * y)));
            }
        }
        let u = KnotVector::new(3, knots.clone()).unwrap();
        let v = KnotVector::new(3, knots).unwrap();
        let w = Some(Net::new(k, k, weights).unwrap());
        NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), w).unwrap()
    }

    fn sampled(
        line: &Curve,
        ce: &Extent1d,
        s: &Surface,
        se: &Extent2d,
        budget: &mut Budget,
    ) -> Vec<CurveSurfaceHit> {
        tried(line, ce, s, se, budget).unwrap()
    }

    fn tried(
        line: &Curve,
        ce: &Extent1d,
        s: &Surface,
        se: &Extent2d,
        budget: &mut Budget,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let stop = Stop::new();
        let res = Resolution::DEFAULT;
        let d = Proofs::Sample.fork_decision(
            DecisionSite::PointClass,
            budget,
            (),
            |_, ()| -> Result<_, core::convert::Infallible> { unreachable!("Sample samples") },
            |budget, licence, ()| {
                let hits = intersect_line_sampled(licence, line, ce, s, se, res, budget, &stop);
                Ok(licence.unproved(hits))
            },
        );
        let d = d.unwrap_or_else(|e| match e {});
        assert!(d.is_sampled());
        d.settle_with(|_| {})
    }

    /// The crossings `intersect_line_sampled` finds on `n` against the certified search's,
    /// for 60 lines from a box around `n` (scaled by `size`) through it: the crossings found
    /// and the work units of each.
    fn agree(n: NurbsSurface<3>, size: f64, seed: u64) -> (usize, u64, u64) {
        let se = n.domain();
        let s = Surface::Nurbs(Arc::new(n));
        let mut rng = Rng::new(seed);
        let (mut found, mut certified_units, mut sampled_units) = (0, 0, 0);
        for _ in 0..60 {
            let mut r = |lo: f64, hi: f64| size * (lo + (hi - lo) * rng.next_f64());
            let o = Point3::new(r(-0.2, 1.2), r(-0.2, 1.2), r(-1.0, 1.0));
            let aim = Point3::new(r(0.1, 0.9), r(0.1, 0.9), r(-0.2, 0.2));
            let Ok(line) = Line::new(o, (aim - o).normalized().unwrap().as_vec()) else {
                continue;
            };
            let line = Curve::Line(line);
            let ce = Extent1d::new(0.0, 4.0 * size).unwrap();
            let mut budget = Budget::unlimited();
            let res = Resolution::DEFAULT;
            let want =
                intersect_curve(&line, &ce, &s, &se, res, &mut budget, &Stop::new()).unwrap();
            certified_units += budget.used();
            let mut budget = Budget::unlimited();
            let got = sampled(&line, &ce, &s, &se, &mut budget);
            sampled_units += budget.used();
            let t = |h: &[CurveSurfaceHit]| -> Vec<f64> {
                h.iter()
                    .filter_map(|h| match h {
                        CurveSurfaceHit::Point {
                            t,
                            contact: Contact::Crossing,
                            ..
                        } => Some(*t),
                        _ => None,
                    })
                    .collect()
            };
            let (w, g) = (t(&want), t(&got));
            assert_eq!(w.len(), g.len(), "{o:?} {aim:?}: {want:?} {got:?}");
            for (a, b) in w.iter().zip(&g) {
                assert!((a - b).abs() < 1e-6 * size, "{o:?} {aim:?}: {a} {b}");
            }
            found += w.len();
        }
        (found, certified_units, sampled_units)
    }

    /// Row PF3769: the pin's ray fire on a NURBS surface finds the certified search's
    /// crossings, at the same places: lines steep and shallow, crossing once, twice in one
    /// patch and not at all.
    #[test]
    fn a_sampled_ray_finds_the_certified_crossings() {
        let (found, _, _) = agree(rolling(6), 1.0, 0x3769);
        assert!(found > 60, "{found}");
    }

    /// Row PF3769: a wide rational patch of degree 1 across (a ruled loft between two cubic
    /// rails, one Bezier patch 40 units on a side, as the parts whose rays the earlier grid
    /// missed): every crossing the certified search finds, the ray fire finds.
    #[test]
    fn a_sampled_ray_meets_a_wide_rational_ruled_patch() {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..4_u8 {
            let x = f64::from(i) / 3.0;
            for (j, y) in [0.0, 1.0].into_iter().enumerate() {
                let z = if j == 0 {
                    0.3 * fmath::sin(5.0 * x)
                } else {
                    -0.25 * x
                };
                points.push([40.0 * x, 40.0 * y, 40.0 * z]);
                weights.push(if i % 3 == 0 {
                    1.0
                } else {
                    0.6 + 0.3 * j as f64
                });
            }
        }
        let w = Some(Net::new(4, 2, weights).unwrap());
        let n = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), w).unwrap();
        let (found, _, _) = agree(n, 40.0, 0x15858);
        assert!(found > 40, "{found}");
    }

    /// Row PF4025: a ray that runs near the tangent plane crosses a rational quadratic
    /// quarter cylinder twice inside one patch, the first crossing near the patch's end
    /// (as a fillet's band middle cast across a rounded edge): no start of the grid
    /// converges to it, and the pin's guess at the near-tangent ray's other crossing of the
    /// osculating circle finds it. The ray fire finds both crossings the certified search
    /// finds; before, it found the far one only, read the point outside and refused the
    /// chamfer.
    #[test]
    fn a_shallow_ray_finds_both_crossings_of_a_quarter_cylinder() {
        let (r, h) = (2.6, core::f64::consts::FRAC_1_SQRT_2);
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![-30.0, -30.0, 30.0, 30.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for ([x, z], w) in [[r, 0.0], [r, r], [0.0, r]].into_iter().zip([1.0, h, 1.0]) {
            for y in [-30.0, 30.0] {
                points.push([x, y, z]);
                weights.push(w);
            }
        }
        let w = Some(Net::new(3, 2, weights).unwrap());
        let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), w).unwrap();
        let se = n.domain();
        let s = Surface::Nurbs(Arc::new(n));
        let on = |a: f64, y: f64| Point3::new(r * fmath::cos(a), y, r * fmath::sin(a));
        let (near, far) = (on(0.001, -20.0), on(0.37, -19.5));
        let d = (far - near).normalized().unwrap().as_vec();
        let line = Curve::Line(Line::new(near - d * 4.5, d).unwrap());
        let ce = Extent1d::new(0.0, 20.0).unwrap();
        let res = Resolution::DEFAULT;
        let mut budget = Budget::unlimited();
        let want = intersect_curve(&line, &ce, &s, &se, res, &mut budget, &Stop::new()).unwrap();
        let got = sampled(&line, &ce, &s, &se, &mut Budget::unlimited());
        let t = |h: &[CurveSurfaceHit]| -> Vec<f64> {
            h.iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .collect()
        };
        let (w, g) = (t(&want), t(&got));
        assert_eq!(w.len(), 2, "{want:?}");
        assert_eq!(g.len(), 2, "{got:?}");
        for (a, b) in w.iter().zip(&g) {
            assert!((a - b).abs() < 1e-6, "{a} {b}");
        }
    }

    /// Row PF7383: a ray that dips `dip` into a rational quarter cylinder and out again is hit
    /// at both crossings, `sqrt(dip (2 r - dip))` either side of its deepest place over the
    /// arc's plane, where the dip is far under the tolerance too: the ray fire solves by
    /// [`Local::local_solve`] on its own, its hits not read as runs.
    #[test]
    fn a_ray_dipping_shallowly_into_a_quarter_cylinder_hits_it_twice() {
        let (r, h) = (2.6, core::f64::consts::FRAC_1_SQRT_2);
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![-30.0, -30.0, 30.0, 30.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for ([x, z], w) in [[r, 0.0], [r, r], [0.0, r]].into_iter().zip([1.0, h, 1.0]) {
            for y in [-30.0, 30.0] {
                points.push([x, y, z]);
                weights.push(w);
            }
        }
        let w = Some(Net::new(3, 2, weights).unwrap());
        let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), w).unwrap();
        let se = n.domain();
        let s = Surface::Nurbs(Arc::new(n));
        let ts = |h: &[CurveSurfaceHit]| -> Vec<f64> {
            h.iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .collect()
        };
        for a in [0.3, 0.7, 0.785, 1.0] {
            for lean in [0.0, 0.5] {
                for dip in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
                    let (c, sn) = (fmath::cos(a), fmath::sin(a));
                    let mid = Point3::new((r - dip) * c, 1.0, (r - dip) * sn);
                    let along = Vec3::new(-sn, lean, c);
                    let d = along.normalized().unwrap().as_vec();
                    let line = Curve::Line(Line::new(mid - d * 5.0, d).unwrap());
                    let ce = Extent1d::new(0.0, 10.0).unwrap();
                    let half = (dip * (2.0 * r - dip)).sqrt() * along.length();
                    let got = ts(&sampled(&line, &ce, &s, &se, &mut Budget::unlimited()));
                    let [t0, t1] = got[..] else {
                        panic!("{a} {lean} {dip:e}: two hits wanted: {got:?}");
                    };
                    let off = (t0 - 5.0 + half).abs().max((t1 - 5.0 - half).abs());
                    assert!(off < 1e-9, "{a} {lean} {dip:e}: {got:?}, half {half}");
                }
            }
        }
    }

    /// Row PF5467 (a SolidCraft user's blade, the twist-0 control): an elliptic cylinder held
    /// as one closed net of four rational quadratic quarters (semi-axes 5 along x and 10 along
    /// y, 10 high, `u` repeating every 4 from the seam at the major tip (0, 10)), and a face of
    /// it across the seam, its box `u` in `[-0.74, 0.74]`. A ray from inside the blade leaves
    /// through the wall once, just before the seam (`u` near -0.2, the net's 3.8). The ray fire
    /// reads the face's box past the domain's start as the net's end (PF3595), as the
    /// certified search does; before, it clipped the box to `[0, 0.74]`, found nothing, read
    /// the round's band middle outside the part and refused an r1 round as too large.
    #[test]
    fn a_ray_leaves_an_elliptic_wall_near_its_seam() {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let u = KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [
            ([0.0, 10.0], 1.0),
            ([-5.0, 10.0], h),
            ([-5.0, 0.0], 1.0),
            ([-5.0, -10.0], h),
            ([0.0, -10.0], 1.0),
            ([5.0, -10.0], h),
            ([5.0, 0.0], 1.0),
            ([5.0, 10.0], h),
            ([0.0, 10.0], 1.0),
        ];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for ([x, y], w) in ring {
            for z in [0.0, 10.0] {
                points.push([x, y, z]);
                weights.push(w);
            }
        }
        let w = Some(Net::new(9, 2, weights).unwrap());
        let n = NurbsSurface::new(u, v, Net::new(9, 2, points).unwrap(), w).unwrap();
        let se = Extent2d::from_bounds(-0.74, 0.0, 0.74, 1.0).unwrap();
        let s = Surface::Nurbs(Arc::new(n.with_period(ParamAxis::U).unwrap()));
        let o = Point3::new(3.448_954_170_530_929, 5.754_747_778_401_256, 0.156_25);
        let d = Vec3::new(
            -0.196_509_246_426_42,
            0.447_889_599_890_425_3,
            0.872_226_474_247_895_9,
        );
        let line = Curve::Line(Line::new(o, d).unwrap());
        let ce = Extent1d::new(0.0, 30.0).unwrap();
        let res = Resolution::DEFAULT;
        let want = intersect_curve(
            &line,
            &ce,
            &s,
            &se,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let got = sampled(&line, &ce, &s, &se, &mut Budget::unlimited());
        let t = |h: &[CurveSurfaceHit]| -> Vec<f64> {
            h.iter()
                .filter_map(|h| match h {
                    CurveSurfaceHit::Point { t, .. } => Some(*t),
                    CurveSurfaceHit::Overlap { .. } => None,
                })
                .collect()
        };
        let (w, g) = (t(&want), t(&got));
        assert_eq!(w.len(), 1, "{want:?}");
        assert_eq!(g.len(), 1, "{got:?}");
        assert!((w[0] - g[0]).abs() < 1e-6, "{w:?} {g:?}");
        // the crossing in closed form: x^2 / 25 + y^2 / 100 = 1 along the ray
        let (a, b, c) = (
            d.x * d.x / 25.0 + d.y * d.y / 100.0,
            2.0 * (o.x * d.x / 25.0 + o.y * d.y / 100.0),
            o.x * o.x / 25.0 + o.y * o.y / 100.0 - 1.0,
        );
        let exact = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
        assert!((g[0] - exact).abs() < 1e-6, "{g:?} {exact}");
        // its parameter is the face's, below the seam
        let CurveSurfaceHit::Point { uv, .. } = got[0] else {
            panic!("{got:?}")
        };
        assert!(uv.x < 0.0 && uv.x > -0.74, "{uv:?}");
    }

    /// The wall over the plane Bezier curve with poles `c`, `tall` high.
    fn wall(c: &[[f64; 2]], tall: f64) -> NurbsSurface<3> {
        let ends = |p: usize| [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        let p = c.len() - 1;
        let points = c
            .iter()
            .flat_map(|q| [[q[0], q[1], 0.0], [q[0], q[1], tall]])
            .collect();
        NurbsSurface::new(
            KnotVector::new(p, ends(p)).unwrap(),
            KnotVector::new(1, ends(1)).unwrap(),
            Net::new(p + 1, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// Where the ray `o + t d` crosses [`wall`], without the kernel: the changes of side of the
    /// curve's point against the ray seen from above, at 4000 equal steps, each bisected.
    fn by_side(c: &[[f64; 2]], tall: f64, o: Point3, d: Vec3) -> Vec<f64> {
        let at = |u: f64| {
            let mut q = c.to_vec();
            while q.len() > 1 {
                q = q
                    .windows(2)
                    .map(|w| [0, 1].map(|k| w[0][k] + u * (w[1][k] - w[0][k])))
                    .collect();
            }
            q[0]
        };
        let side = |u: f64| (at(u)[0] - o.x) * d.y - (at(u)[1] - o.y) * d.x;
        let mut out: Vec<f64> = (0..4000)
            .map(|i| [i, i + 1].map(|i| f64::from(i) / 4000.0))
            .filter(|[a, b]| side(*a) * side(*b) < 0.0)
            .map(|[mut a, mut b]| {
                for _ in 0..50 {
                    let m = 0.5 * (a + b);
                    if side(a) * side(m) <= 0.0 {
                        b = m;
                    } else {
                        a = m;
                    }
                }
                ((at(a)[0] - o.x) * d.x + (at(a)[1] - o.y) * d.y) / (d.x * d.x + d.y * d.y)
            })
            .filter(|t| *t > 0.0 && (0.0..=tall).contains(&(o.z + t * d.z)))
            .collect();
        out.sort_by(f64::total_cmp);
        out
    }

    fn met(c: &[[f64; 2]], tall: f64, o: Point3, d: Vec3) -> Vec<f64> {
        let n = wall(c, tall);
        let se = n.domain();
        let line = Curve::Line(Line::new(o, d).unwrap());
        let ce = Extent1d::new(0.0, 200.0).unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        sampled(&line, &ce, &s, &se, &mut Budget::unlimited())
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { t, .. } => Some(*t),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect()
    }

    /// The user's lobe: one closed quartic whose ends meet in a notch.
    const LOBE: [[f64; 2]; 5] = [
        [0.0, 0.0],
        [0.0, -10.0],
        [30.0, 30.0],
        [-10.0, 0.0],
        [0.0, 0.0],
    ];

    /// Row PF10772: the first ray of the point classification from the middle of a round's section
    /// (r 0.25, on the lobe's rim) crosses the one wall three times: at 0.3 %, 99.9 % and 87 % of its
    /// length. The first was missed, the point was read outside the part, and the round
    /// was refused as too large.
    #[test]
    fn a_ray_crosses_a_lobe_three_times() {
        let o = Point3::new(
            0.516_818_025_517_522,
            -1.306_801_058_034_455,
            0.073_223_304_703_363_19,
        );
        let d = Vec3::new(
            -0.196_509_246_426_42,
            0.447_889_599_890_425_3,
            0.872_226_474_247_895_9,
        );
        let (want, got) = (by_side(&LOBE, 10.0, o, d), met(&LOBE, 10.0, o, d));
        assert_eq!(want.len(), 3, "{want:?}");
        assert_eq!(got.len(), 3, "{got:?} for {want:?}");
        for (a, b) in want.iter().zip(&got) {
            assert!((a - b).abs() < 1e-9, "{got:?} for {want:?}");
        }
    }

    /// Row PF10772: 1000 rays, from anywhere about a wall and from right beside its ends, each hit
    /// as often as the curve changes sides of it: none to five times.
    #[test]
    fn rays_are_hit_at_every_crossing_of_a_wall() {
        let wavy = [
            [0.0, 0.0],
            [4.0, 30.0],
            [6.0, -45.0],
            [10.0, 45.0],
            [14.0, -30.0],
            [18.0, 0.0],
        ];
        let mut rng = Rng::new(0x10772);
        let mut counts = [0_usize; 6];
        for i in 0..1000 {
            let c: &[[f64; 2]] = if i % 2 == 0 { &LOBE } else { &wavy };
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let near = if i % 4 < 2 { 1.0 } else { 12.0 };
            let o = Point3::new(r(-near, near), r(-near, near), r(0.0, 10.0));
            let aim = Point3::new(r(-3.0, 18.0), r(-9.0, 9.0), r(0.0, 10.0));
            let Some(d) = (aim - o).normalized() else {
                continue;
            };
            let (want, got) = (by_side(c, 10.0, o, d.as_vec()), met(c, 10.0, o, d.as_vec()));
            // a ray within the tolerance of a contact, or of the wall's rim, may be read either way
            let clear = want.windows(2).all(|w| w[1] - w[0] > 1e-2)
                && [&want, &got].iter().all(|w| {
                    w.iter()
                        .all(|t| (1e-3..=9.999).contains(&(o.z + t * d.as_vec().z)))
                });
            if !clear {
                continue;
            }
            assert_eq!(
                want.len(),
                got.len(),
                "ray {i} {o:?} {d:?}: {got:?} for {want:?}"
            );
            for (a, b) in want.iter().zip(&got) {
                assert!((a - b).abs() < 1e-9, "ray {i}: {got:?} for {want:?}");
            }
            counts[want.len()] += 1;
        }
        assert!(
            counts[1] > 125 && counts[2] > 25 && counts[3] > 5,
            "{counts:?}"
        );
    }

    /// What `intersect_line_sampled` makes of the line from `o` along `d` for 20, on `n`, with
    /// `limit` units of work, and the units used.
    fn asked(
        n: NurbsSurface<3>,
        o: Point3,
        d: Vec3,
        limit: u64,
    ) -> (Result<Vec<CurveSurfaceHit>, SurfaceError>, u64) {
        let se = n.domain();
        let line = Curve::Line(Line::new(o, d).unwrap());
        let ce = Extent1d::new(0.0, 20.0).unwrap();
        let mut budget = Budget::new(limit);
        let s = Surface::Nurbs(Arc::new(n));
        let got = tried(&line, &ce, &s, &se, &mut budget);
        (got, budget.used())
    }

    /// One Bezier patch of degrees `(p, q)` on the unit square, its control point `(i, j)`
    /// `at(i, j)`.
    fn bezier_patch(p: usize, q: usize, at: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
        let ends = |p: usize| [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        let points = (0..=p)
            .flat_map(|i| (0..=q).map(move |j| (i, j)))
            .map(|(i, j)| at(i, j))
            .collect();
        NurbsSurface::new(
            KnotVector::new(p, ends(p)).unwrap(),
            KnotVector::new(q, ends(q)).unwrap(),
            Net::new(p + 1, q + 1, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// `(u, v - u, (u - 1/8) (u - 3/4)^4 + lift + u (v - u))`: along `x` a ray sees `v = u`, where
    /// the height rises once through 0 and then all but touches it, without a contact.
    fn near_touch(lift: f64, turned: bool) -> NurbsSurface<3> {
        // the quintic's Bernstein coefficient: the linear factor taken by each argument in turn
        let coefficient = |i: usize| {
            let arg = |k: usize| if k < i { 1.0 } else { 0.0 };
            let one = |k: usize| {
                (0..5).fold(1.0, |a, m| a * (arg(m) - if m == k { 0.125 } else { 0.75 }))
            };
            (0..5).map(one).sum::<f64>() / 5.0
        };
        bezier_patch(5, 1, move |i, j| {
            let (i, j) = if turned { (5 - i, 1 - j) } else { (i, j) };
            let (k, y) = (i as f64, j as f64);
            let x = k / 5.0;
            [
                x,
                y - x,
                coefficient(i) + lift + x * y - k * (k - 1.0) / 20.0,
            ]
        })
    }

    /// Row PF10772: a ray's one plain crossing of a patch, which it nearly touches a second time
    /// far from there. The halving ran out of cells at the near touch and the crossing was left
    /// out, so the ray was read as a miss.
    #[test]
    fn a_crossing_beside_a_near_touch_is_hit() {
        for (lift, want) in [
            (1.0e-3, 1.118_703_956_359_666),
            (1.0e-4, 1.124_347_370_196_843_4),
        ] {
            for turned in [false, true] {
                let n = near_touch(lift, turned);
                let o = Point3::new(-1.0, 0.0, 0.0);
                let (got, units) = asked(n, o, Vec3::X, u64::MAX);
                let got = got.unwrap();
                let [CurveSurfaceHit::Point { t, contact, .. }] = got.as_slice() else {
                    panic!("lift {lift} turned {turned}: {got:?}");
                };
                assert_eq!(*contact, Contact::Crossing);
                assert!((t - want).abs() < 1e-12, "{t} for {want}");
                assert!(units < 1000, "{units}");
            }
        }
    }

    /// Row PF10772: the nearer that second place comes to the ray, down to a touch and past it, the
    /// more parts the halving reads. It may give up, and never answers without the crossing.
    #[test]
    fn a_crossing_beside_a_touch_is_hit_or_the_ray_is_undecided() {
        let (mut hit, mut undecided) = (0, 0);
        for k in 0..60 {
            let size = fmath::powf(10.0, -2.0 - 0.25 * f64::from(k / 2));
            let lift = if k % 2 == 0 {
                size
            } else {
                0.0 - 1.0e-3 * size
            };
            for turned in [false, true] {
                let o = Point3::new(-1.0, 0.0, 0.0);
                let (got, units) = asked(near_touch(lift, turned), o, Vec3::X, u64::MAX);
                assert!(units < 10_000, "lift {lift} turned {turned}: {units}");
                match got {
                    Ok(hits) => {
                        let first = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Point { t, .. } if (1.05..1.15).contains(t));
                        assert!(hits.iter().any(first), "lift {lift}: {hits:?}");
                        hit += 1;
                    }
                    Err(SurfaceError::Undecided { .. }) => undecided += 1,
                    Err(e) => panic!("lift {lift} turned {turned}: {e:?}"),
                }
            }
        }
        assert!(hit > 20, "{hit} hit, {undecided} undecided");
    }

    /// Row PF10772: a ray that goes by a large flat patch 7e-5 and 7e-4 off its side, a hair in its
    /// parameters, does not meet it.
    #[test]
    fn a_ray_beside_a_large_patch_misses_it() {
        for size in [1.0e5, 1.0e6] {
            let n = bezier_patch(1, 1, |i, j| {
                let (u, v) = (i as f64, j as f64);
                [size * (u + v), size * (u - v), 0.0]
            });
            let (u, v) = (-5.0e-10, 0.25);
            let o = Point3::new(size * (u + v), size * (u - v), -1.0);
            let (got, _) = asked(n, o, Vec3::Z, u64::MAX);
            assert_eq!(got, Ok(vec![]), "{size}");
        }
    }

    /// Work that runs out inside the halving is the caller's, never an answer.
    #[test]
    fn a_short_grant_ends_the_halving() {
        let o = Point3::new(-1.0, 0.0, 0.0);
        let (_, all) = asked(near_touch(1.0e-3, false), o, Vec3::X, u64::MAX);
        for limit in 1..all {
            let (got, _) = asked(near_touch(1.0e-3, false), o, Vec3::X, limit);
            assert_eq!(got, Err(SurfaceError::Exhausted(Exhausted { limit })));
        }
        assert!(asked(near_touch(1.0e-3, false), o, Vec3::X, all).0.is_ok());
    }

    /// A line that runs in the surface keeps the halving going: it ends, undecided.
    #[test]
    fn a_ray_in_the_wall_is_undecided() {
        let flat = [[0.0, 0.0], [3.0, 0.0], [7.0, 0.0], [10.0, 0.0]];
        let o = Point3::new(1.0, 0.0, 1.0);
        let (got, units) = asked(wall(&flat, 10.0), o, Vec3::new(0.6, 0.0, 0.8), u64::MAX);
        assert!(
            matches!(got, Err(SurfaceError::Undecided { .. })),
            "{got:?}"
        );
        assert!(units < 5000, "{units}");
    }
}
