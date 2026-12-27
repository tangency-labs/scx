// Written for solidcorex. Apache-2.0.
//! The pin's interior start point (row PF1053 step 2): the local solve
//! `Surface::local_surface_intersect` from the middles of a pair of pieces, as
//! `find_interior_curves_from_node_pairs` runs it on each leaf pair away from the curves
//! found. Only the pairs the survey leaves undecided come here
//! ([`Survey::plans_beside`](super::loops::Survey::plans_beside)): a point that converges seeds
//! the march, and a pair where none does is passed over. Neither is a proof: an answer that
//! rests on this owes `Owed::InteriorStart`.
//!
//! The solve is the pin's: the two points on their surfaces and the plane through their
//! middle across both normals (`n_A x n_B`, none where the normals are parallel), by Newton's
//! method in the four parameters, held inside both extents, at most [`STEPS`] steps, until
//! the points are within a hundredth of the coincidence of each other (the pin's
//! `ssi_node_tol`).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQ;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Branch;
use super::march::solve4;
use super::pieces::PiecePair;
use super::rim_curves::runs_through;
use super::touch_end::height_hessian_over;
use crate::error::SsiError;

/// The pin's most Newton steps (`set_maximum_iterations(20)`, `surface/surface/p11.rs`).
const STEPS: usize = 20;

/// The pin's most times a step may stop at a side of an extent before the solve gives up
/// (`BoundaryHandler::TotalBoundaryHits`, 3).
const SIDE_HITS: usize = 3;

/// The pin's most far steps out of an extent before its curve solve gives up
/// (`BoundaryHandler::TotalBoundaryHits`, 6, `cs_intersect_local_solve`).
const RIM_HITS: usize = 6;

/// The part of a parameter's range a step out of it is counted from (the pin's `1.0e-3 *
/// ext.length()`, `LocalSolveNd::solve_it`): a crossing at a corner of the extents is stepped
/// about by less, time after time.
const FAR_STEP: f64 = 1e-3;

/// The pin's node tolerance as a part of the coincidence (`distance_tolerance / 100.0`).
const NODE_TOL: f64 = 0.01;

/// The part of its largest terms, squared, by which a form's determinant is below zero where the form
/// is taken for a saddle's: beside zero the surfaces are as good as tangent along a line.
const SADDLE: f64 = 1e-6;

/// The most parts of a net [`saddle`] encloses for one surface: a box about a corner of its spans
/// has four, one about two knots set close each way nine.
const SADDLE_PARTS: usize = 16;

/// The point both surfaces reach from the middles of `pair`'s pieces, with its parameters,
/// within [`NODE_TOL`] of `tol`; `None` where the normals there are parallel, a step leaves
/// the extents more than [`SIDE_HITS`] times, or the solve does not converge.
pub(super) fn start(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    pair: &PiecePair,
    tol: f64,
) -> Option<(Point3, [Point2; 2])> {
    let [sa, sb] = s;
    let mut uv = [pair.a.uv.mid(), pair.b.uv.mid()];
    let frame = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let (pa, au, av) = frame(sa, uv[0])?;
    let (pb, bu, bv) = frame(sb, uv[1])?;
    let n = au.cross(av).cross(bu.cross(bv));
    if n.length_squared() < EFF_ZERO_SQ {
        return None;
    }
    let n: Vec3 = Vec3::from(n.normalized()?);
    let origin = pa + (pb - pa) * 0.5;
    let near = NODE_TOL * tol;
    let mut hits = 0;
    for _ in 0..STEPS {
        let (pa, au, av) = frame(sa, uv[0])?;
        let (pb, bu, bv) = frame(sb, uv[1])?;
        let gap = pa - pb;
        if gap.length() <= near {
            return Some((pa + gap * -0.5, uv));
        }
        let m = [
            [au.x, av.x, -bu.x, -bv.x, -gap.x],
            [au.y, av.y, -bu.y, -bv.y, -gap.y],
            [au.z, av.z, -bu.z, -bv.z, -gap.z],
            [n.dot(au), n.dot(av), 0.0, 0.0, -n.dot(pa - origin)],
        ];
        let [du, dv, ds, dt] = solve4(m)?;
        let next = [
            inside(e[0], Point2::new(uv[0].x + du, uv[0].y + dv)),
            inside(e[1], Point2::new(uv[1].x + ds, uv[1].y + dt)),
        ];
        if next[0].1 || next[1].1 {
            hits += 1;
            if hits > SIDE_HITS {
                return None;
            }
        }
        uv = [next[0].0, next[1].0];
    }
    let (pa, _, _) = frame(sa, uv[0])?;
    let gap = pa - sb.point(uv[1]);
    (gap.length() <= near).then(|| (pa + gap * -0.5, uv))
}

/// Whether the height between two surfaces along their common normal has a clear saddle at `uv`, a
/// place where they have one, `au` and `av` being the first's tangents there.
///
/// Each surface's second derivatives are taken as a height over one plane square to the normal and
/// are enclosed, the change from its own parameters to the plane's included
/// ([`height_hessian_over`]), over the box of `wide` to either side of `uv`, cut to the extents. It
/// is a clear saddle where the determinant of their difference is below zero by more than
/// [`SADDLE`] of the largest terms it is taken from, all rounded outward. Anything else is not
/// told: tangents so nearly parallel that the change of parameters is not proved, a box over a knot
/// the curvature jumps at, one over more than [`SADDLE_PARTS`] parts of a net, surfaces nearly
/// tangent along a line.
///
/// The sign is sure for the box and no further. The box bounds neither how far the solve is from
/// the place nor a ball in space, and a saddle rules out no other loop, not even one around it.
/// So it only keeps a sampled answer, which owes `Owed::InteriorStart` either way, from one reason
/// to look for more.
// perf: an enclosed jet of each surface over at most `SADDLE_PARTS` parts, counted first, for a
// pair whose solve found a place in it.
fn saddle(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    uv: [Point2; 2],
    [au, av]: [Vec3; 2],
    wide: [[f64; 2]; 2],
) -> bool {
    let (Some(n), Some(e1)) = (au.cross(av).normalized(), au.normalized()) else {
        return false;
    };
    let (n, e1) = (n.as_vec(), e1.as_vec());
    let frame = [e1, n.cross(e1), n];
    let form = |k: usize| {
        let (s, e, q, [du, dv]) = (s.get(k)?, e.get(k)?, uv.get(k)?, wide.get(k)?);
        let about = Extent2d::from_bounds(
            (q.x - du).max(e.x_min()),
            (q.y - dv).max(e.y_min()),
            (q.x + du).min(e.x_max()),
            (q.y + dv).min(e.y_max()),
        )?;
        if !s.jet_parts_within(about, SADDLE_PARTS) {
            return None;
        }
        height_hessian_over(s, about, frame)
    };
    let (Some([a11, a12, a22]), Some([b11, b12, b22])) = (form(0), form(1)) else {
        return false;
    };
    let (h11, h12, h22) = (a11 - b11, a12 - b12, a22 - b22);
    let det = h11 * h22 - h12 * h12;
    let size = |a: Ivl, b: Ivl| (Ivl::from(a.mag()) + Ivl::from(b.mag())).hi;
    let most = Ivl::from(size(a11, b11).max(size(a12, b12)).max(size(a22, b22)));
    det.hi < -(Ivl::from(SADDLE) * most * most).hi
}

/// The place near `pair` where one line is normal to both surfaces, by Newton's method from its
/// pieces' middles: its parameters where they lie in both pieces, a place within `tol` of a
/// piece's edge counted in it. `None` where the solve leaves them or does not converge,
/// and at a clear [`saddle`] of the height between the surfaces: a loop surrounds an extreme, and
/// where the surfaces touch at a saddle two curves cross, which the edges beside it would start
/// anew.
///
/// Unlike the survey's critical points, which are those of the height along the pair's own
/// direction, the place does not depend on the pair: where it lies on an edge or a corner of
/// pieces, it is a place of each. Each solve starts from its own pair's middles, so one may miss
/// it or settle on another. A place counted in from just past an edge is not on the piece: past
/// a knot the piece's own formula is another surface's.
pub(super) fn common_normal(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    pair: &PiecePair,
    tol: f64,
) -> Option<[Point2; 2]> {
    let [sa, sb] = s;
    let mut uv = [pair.a.uv.mid(), pair.b.uv.mid()];
    let frame = |s: &Surface, q: Point2| {
        let j = s.jet::<2>(q, [Approach::Above; 2]);
        let first = [j.get(1, 0)?, j.get(0, 1)?];
        Some((
            s.point(q),
            first,
            [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?],
        ))
    };
    // How far the last step moved either point, in space.
    let mut moved = f64::INFINITY;
    for _ in 0..STEPS {
        let (pa, [au, av], [auu, auv, avv]) = frame(sa, uv[0])?;
        let (pb, [bu, bv], [buu, buv, bvv]) = frame(sb, uv[1])?;
        if moved <= NODE_TOL * tol {
            let held = |uv: &Extent2d, q: Point2, du: Vec3, dv: Vec3| {
                let past = |x: f64, lo: f64, hi: f64| (lo - x).max(x - hi).max(0.0);
                past(q.x, uv.x_min(), uv.x_max()) * du.length() <= tol
                    && past(q.y, uv.y_min(), uv.y_max()) * dv.length() <= tol
            };
            let inside = held(&pair.a.uv, uv[0], au, av) && held(&pair.b.uv, uv[1], bu, bv);
            // The scale of the last step, over each tangent's length by itself.
            let near = |du: Vec3, dv: Vec3| [du, dv].map(|d| NODE_TOL * tol / d.length());
            let wide = [near(au, av), near(bu, bv)];
            let saddle = || saddle([sa, sb], e, uv, [au, av], wide);
            return (inside && !saddle()).then_some(uv);
        }
        let d = pa - pb;
        let n = au.cross(av);
        let (nu, nv) = (auu.cross(av) + au.cross(auv), auv.cross(av) + au.cross(avv));
        let m = [
            [
                au.dot(au) + d.dot(auu),
                av.dot(au) + d.dot(auv),
                -bu.dot(au),
                -bv.dot(au),
                -d.dot(au),
            ],
            [
                au.dot(av) + d.dot(auv),
                av.dot(av) + d.dot(avv),
                -bu.dot(av),
                -bv.dot(av),
                -d.dot(av),
            ],
            [nu.dot(bu), nv.dot(bu), n.dot(buu), n.dot(buv), -n.dot(bu)],
            [nu.dot(bv), nv.dot(bv), n.dot(buv), n.dot(bvv), -n.dot(bv)],
        ];
        let [du, dv, ds, dt] = solve4(m)?;
        uv = [
            inside(e[0], Point2::new(uv[0].x + du, uv[0].y + dv)).0,
            inside(e[1], Point2::new(uv[1].x + ds, uv[1].y + dt)).0,
        ];
        moved = (au * du + av * dv)
            .length()
            .max((bu * ds + bv * dt).length());
    }
    None
}

/// The pin's boundary start point on a rim of a pair (`find_boundary_start_points_under`: the
/// local solve of a surface's natural boundary curve against the other surface, from the
/// middles of a leaf pair of the two): the point where the side of piece `on` (0 or 1) at its
/// `u` (`along_u` false) or `v` (`along_u` true) fixed at `at` meets the other piece's
/// surface, by Newton's method from the side's middle and the other piece's middle, as
/// [`start`] solves (the same steps), the side's fixed parameter held. A step out of the
/// extents is held at the bounds or cut to them, whichever comes nearer, and only a far one
/// counts to giving up ([`RIM_HITS`], [`FAR_STEP`]): counted every time, the solve gave up at a
/// crossing at a corner of both windows. (The pin also cuts a step that makes the gap grow, by
/// tens; not ported.)
///
/// As the pin's own curve solve (`cs_intersect_local_solve`, to a tenth of `SM_EFF_ZERO`), it
/// goes on until the points come no nearer each other, not only to the node tolerance: where
/// the surfaces are nearly tangent a point within that tolerance of both lies far along the rim
/// from the crossing (row PF6453: 3.4e-4 at two ring tori, and the march stalled there).
/// `None` where the nearest pair is not within the node tolerance. Not a proof: a rim
/// crossing that no leaf's solve lands on is not found, as in the pin.
pub(super) fn rim_start(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    pair: &PiecePair,
    (on, along_u, at): (usize, bool, f64),
    tol: f64,
) -> Option<(Point3, [Point2; 2])> {
    let [sa, sb] = s;
    let fix = |p: Point2| {
        if along_u {
            Point2::new(p.x, at)
        } else {
            Point2::new(at, p.y)
        }
    };
    let mut uv = [pair.a.uv.mid(), pair.b.uv.mid()];
    if let Some(q) = uv.get_mut(on) {
        *q = fix(*q);
    }
    let frame = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    // The side's fixed parameter: its column in `[du, dv, ds, dt]`.
    let held = 2 * on + usize::from(along_u);
    let near = NODE_TOL * tol;
    let mut hits = 0;
    let mut best: Option<(f64, Point3, [Point2; 2])> = None;
    for _ in 0..=STEPS {
        let (pa, au, av) = frame(sa, uv[0])?;
        let (pb, bu, bv) = frame(sb, uv[1])?;
        let gap = pa - pb;
        let off = gap.length();
        if best.is_some_and(|(b, ..)| b <= near && off >= b) {
            break;
        }
        if best.is_none_or(|(b, ..)| off < b) {
            best = Some((off, pa + gap * -0.5, uv));
        }
        if off == 0.0 {
            break;
        }
        let mut last = [0.0; 5];
        if let Some(x) = last.get_mut(held) {
            *x = 1.0;
        }
        let m = [
            [au.x, av.x, -bu.x, -bv.x, -gap.x],
            [au.y, av.y, -bu.y, -bv.y, -gap.y],
            [au.z, av.z, -bu.z, -bv.z, -gap.z],
            last,
        ];
        let Some([du, dv, ds, dt]) = solve4(m) else {
            break;
        };
        let d = [Vec2::new(du, dv), Vec2::new(ds, dt)];
        // How far along the step the extents reach, the least over the parameters.
        let mut part = 1.0_f64;
        for ((e, q), d) in e.iter().zip(&uv).zip(&d) {
            for (x, d, [lo, hi]) in [
                (q.x, d.x, [e.x_min(), e.x_max()]),
                (q.y, d.y, [e.y_min(), e.y_max()]),
            ] {
                let to = x + d;
                if to < lo || to > hi {
                    hits += usize::from(d.abs() > FAR_STEP * (hi - lo));
                    part = part.min((to.clamp(lo, hi) - x) / d);
                }
            }
        }
        if hits > RIM_HITS {
            break;
        }
        let to = |part: f64| {
            let ([ea, eb], [qa, qb], [da, db]) = (e, uv, d);
            [inside(ea, qa + da * part).0, inside(eb, qb + db * part).0]
        };
        let mut next = to(1.0);
        // The pin's two ways to stay inside: each parameter held at its bound, or the whole step
        // cut to where it leaves; the nearer pair of points.
        if 0.0 < part && part < 1.0 {
            let cut = to(part);
            let off = |uv: [Point2; 2]| (sa.point(uv[0]) - sb.point(uv[1])).length();
            if off(cut) < off(next) {
                next = cut;
            }
        }
        uv = next;
        if let Some(q) = uv.get_mut(on) {
            *q = fix(*q);
        }
    }
    best.and_then(|(off, p, uv)| (off <= near).then_some((p, uv)))
}

/// Whether the pin passes over `pair` as near a curve found: one of `branches` runs through
/// the meet of its boxes, the first grown by `tol` (`is_near_curve`, by the curve's tree of
/// boxes). Boxes that do not meet hold no point of the intersection: passed over too.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn passed(
    pair: &PiecePair,
    branches: &[Branch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let Some(region) = pair
        .a
        .bbox
        .expanded(tol)
        .and_then(|a| a.intersect(pair.b.bbox))
    else {
        return Ok(true);
    };
    for b in branches {
        let (lo, hi) = b.curve.knot_vector().ends();
        let curve = Curve::Nurbs(Arc::clone(&b.curve));
        let Some(over) = Extent1d::new(lo, hi) else {
            return Ok(true);
        };
        if runs_through(&curve, over, &region, 0.0, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the pin passes over `pair` as near a boundary curve found before its interior
/// step: one of `rims` (curves over their ranges) runs through the meet of its boxes, the
/// first grown by `tol`, as [`passed`] reads the branches.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn passed_rims(
    pair: &PiecePair,
    rims: &[(Curve, Extent1d)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    if rims.is_empty() {
        return Ok(false);
    }
    let Some(region) = pair
        .a
        .bbox
        .expanded(tol)
        .and_then(|a| a.intersect(pair.b.bbox))
    else {
        return Ok(true);
    };
    for (curve, over) in rims {
        if runs_through(curve, *over, &region, 0.0, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `p` held inside `e`, and whether it was moved.
fn inside(e: &Extent2d, p: Point2) -> (Point2, bool) {
    let q = Point2::new(
        p.x.clamp(e.x_min(), e.x_max()),
        p.y.clamp(e.y_min(), e.y_max()),
    );
    (q, q != p)
}
