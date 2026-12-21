// Written for solidcorex. Apache-2.0.
//! A plane and a NURBS face that meet along a shared edge whose pcurve on the NURBS face is
//! not a side of its box (row `PF2576`, SD250; the `band` module doc, "Creases on a plane").
//!
//! Here a NURBS face includes a blend evaluated on its exact placed net. A fitted net
//! gives no such guarantee on the surface's derivatives.
//!
//! An offset shell's cap plane against a side wall's offset net, or a rim plane against a
//! cavity's: the edge is where the wall's net meets the plane, and its pcurve runs across
//! the net's box. A side band cannot be laid there, and the pair asked whole traced the
//! crease itself from end to end (0.15 to 0.26 s a pair, 70 to 90% of the shell's gate on
//! the loft shells). Yet the edge lies on the plane, so the net's height over the plane is
//! about zero along the pcurve and leaves it at a certified rate: the pair is decided from
//! that height, at the pair's first ask (once the strips, bands and balls leave one), where
//! it can be.
//!
//! **Heights.** Take `n` the plane frame's normal as stored (any vector: nothing below
//! reads it as unit or as normal to the plane's axes), `h(x) = n . S(x)` on the NURBS face's
//! surface `S`, and `R` an enclosure of `n . P(y)` over the plane face's box (with its
//! pcurves' enclosures on the edges below), `P` the plane's surface. Every common point
//! `S(x) = P(y)` of the two faces has `y` in the plane face's box, so `h(x)` lies in `R`.
//!
//! **The edge.** Let `p` be the edge's pcurve on the NURBS face and `C` the edge's curve,
//! over the same parameters. `S(p(t))` lies within `acc` of `C(t)` (the face's accuracy on
//! this use, as the bands read it: the use's recorded bound, the edge's and its ends', or
//! the image measured against the edge where that is smaller, `band::image_gap`), and
//! `C(t)` within `acc'` of the plane's image of its own pcurve, whose height lies in `R`.
//! So `h(p(t))` lies within `|n| (acc + acc')` of `R`.
//!
//! **The proof.** The face's uv box is cut into cells, each decided on its own; a cell no
//! rule decides is halved across its longer side (in space), and the pair is decided only
//! where every cell is, within [`MAX_CELLS`]. A cell is decided where:
//!
//! - **Apart**: the enclosure of `h` over it misses `R`. No common point has its
//!   parameters there.
//! - **Outside**: the face's own cell test proves it outside the face (`Face::side_of_cell`).
//!   No point of the face is there.
//! - **At an end**: its image's box lies within the allowance of an end of the shared edge.
//!   That end is a point of the face's boundary, so every point of the cell has `sd` (the
//!   distance to the face's boundary, signed) at most the allowance.
//! - **Beside the edge**: a uv direction `d` is chosen (the one whose image climbs
//!   steepest over the plane at the pcurve's point nearest the cell, `G^-1 grad h`: a choice
//!   of method), and a parameter range `T = [ta, tb]` of the edge, so that `l(x) = x × d` over
//!   the cell lies strictly between `l(p(ta))` and `l(p(tb))` (outward enclosures). Then for
//!   each `x` of the cell, `l(p(t)) - l(x)` changes sign over `T` and, `p` being continuous,
//!   has a root: `x = p(t) + s d` for some `t` in `T`, exactly. The segment from `p(t)` to
//!   `x` lies in the hull `H` of the cell and `p`'s enclosure over `T`. Over `H` enclose
//!   `n . J d` (`J` the partials of `S`) and `|J d|`, with `|n . J d| >= g > 0`. By the mean
//!   value theorem along the segment, `h(x) - h(p(t)) = s (n . J d)(xi)`, so if `x` is a
//!   common point, `|s| g <= e = width(R) + |n| (acc + acc')`, and `S(x)` lies within
//!   `|s| |J d| <= e |J d| / g` of `S(p(t))`, so within that plus `acc` of `C(t)`, a point of
//!   the face's boundary. Where that is within the allowance no common point of the cell
//!   scores past it (`sd` is at most the distance to any boundary point).
//!
//! No common point of the faces then has a score past the allowance: the pair holds no
//! crossing, decided from certified enclosures before the intersector is called. Nothing here
//! reads the crease's angle; `e |J d| / g` is the crease's `e / sin theta`, the band's
//! Cramer bound, read on the one face. A cell holding a true crossing away from the edge
//! is never decided (`h` meets `R` there, and its points are no image of the pcurve moved
//! a bounded `s`), so such a pair falls through to the search as before.
//!
//! The work is counted on a budget of its own, charged to the pair's only where the pair is
//! decided: where it is not, the search that follows has the share it had before, so no
//! verdict changes but undecided to decided.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, UseGeom, UvSide};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::patch::Jet1;
use scx_surface::{AlongKept, Surface};

/// The most cells one pair is cut into: past it the pair is not decided here and is asked
/// as before. A choice of method (the cells are a proof search; a cell left is never
/// decided by default).
const MAX_CELLS: usize = 4096;

/// How many times the parameter range about a cell's nearest edge point is doubled while
/// looking for one whose ends bracket the cell ("Beside the edge"). A search over a stated
/// sizing, as the cells' halving is.
const WIDENINGS: u32 = 10;

/// How many even nodes of each shared edge's pcurve the nearest point is chosen among (a
/// choice of method: the proof does not read which node is taken).
const NODES: usize = 64;

/// One shared edge as the NURBS face reads it: its pcurve over the edge's parameters, the
/// face's accuracy on it, the bound `e` on how far its heights lie from the plane's, the
/// enclosures of the edge's two ends, and the pcurve's even nodes.
struct Crease<'a> {
    pcurve: &'a Curve2,
    span: (f64, f64),
    acc: f64,
    e: f64,
    ends: [Point3<Ivl>; 2],
    nodes: Vec<(f64, Point2)>,
}

/// The wall must be the net itself at the same parameters. A fitted
/// net, even one with a small gap bound, cannot certify the climb of
/// the surface it approximates.
fn plane_and_wall([a, b]: [Face<'_>; 2]) -> Option<(Face<'_>, Face<'_>)> {
    let wall = |s: &Surface| match s {
        Surface::Nurbs(_) => true,
        Surface::Procedural(p) => p.exact_net().is_some(),
        _ => false,
    };
    match (a.surface(), b.surface()) {
        (Surface::Plane(_), s) if wall(s) => Some((a, b)),
        (s, Surface::Plane(_)) if wall(s) => Some((b, a)),
        _ => None,
    }
}

/// Whether `faces` are a plane and a NURBS face one of whose shared edges' pcurves on the
/// net lies too far off every side of its box for a side band to be proved there: the
/// pcurve's enclosure off its nearer side, across the box, at the net's speed across at the
/// pcurve's middle, reaches the allowance (`band`'s `slanted`, read at one point). Sizing
/// only, a choice of when the proof is tried first: such a pair would get a tube or be asked
/// whole, so the proof is tried before the strips and bands; any other is tried at its first
/// ask. The proof itself reads none of this.
pub(in crate::cross) fn across_the_box(
    faces: [Face<'_>; 2],
    shared: &[EdgeId],
    allowed: f64,
) -> bool {
    let Some((_, face)) = plane_and_wall(faces) else {
        return false;
    };
    let Some(bx) = face.uv_box() else {
        return false;
    };
    face.uses()
        .filter(|u| shared.contains(&u.edge().id()))
        .any(|u| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            let p = curve.enclose_over(interval.min(), interval.max());
            let across = usize::from(p.y.hi - p.y.lo < p.x.hi - p.x.lo);
            let (e, lo, hi) = if across == 0 {
                (p.x, bx.x_min(), bx.x_max())
            } else {
                (p.y, bx.y_min(), bx.y_max())
            };
            let gap = |c: f64| (e.hi - c).abs().max((e.lo - c).abs());
            let off = gap(lo).min(gap(hi));
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            let jet = face.surface().jet::<1>(mid, [Approach::Above; 2]);
            let speed = if across == 0 {
                jet.get(1, 0)
            } else {
                jet.get(0, 1)
            };
            speed.is_some_and(|v| off * v.length() >= allowed)
        })
}

/// Whether the plane face and the NURBS face of `faces` (either order), which share the
/// edges `shared`, are proved to hold no crossing past `allowed` (module doc); false for any
/// other pair of kinds and wherever a cell is left undecided. `zone` is the
/// resolution's; `kept` keeps each NURBS face's whole knot spans for its other pairs
/// ([`AlongKept`]); `budget` is charged the work only where the pair is decided.
pub(in crate::cross) fn plane_crease_clean<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, AlongKept<'a>>,
    budget: &mut Budget,
) -> bool {
    if shared.is_empty() || allowed.is_nan() || allowed <= 0.0 {
        return false;
    }
    let Some((plane_face, face)) = plane_and_wall(faces) else {
        return false;
    };
    let Surface::Plane(plane) = plane_face.surface() else {
        return false;
    };
    let surface = face.surface();
    let (Some(uv), Some(plane_box)) = (face.uv_box(), plane_face.uv_box()) else {
        return false;
    };
    let n = plane.frame().z().as_vec();
    let n_len = {
        let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
        (x * x + y * y + z * z).sqrt().hi
    };
    if !n_len.is_finite() || n_len <= 0.0 {
        return false;
    }
    let mut own = Budget::new(budget.remaining());
    // The plane's heights over its box and its pcurves on the shared edges ("Heights").
    let mut over = plane_box;
    for u in plane_face.uses() {
        if !shared.contains(&u.edge().id()) {
            continue;
        }
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return false;
        };
        let q = curve.enclose_over(interval.min(), interval.max());
        let Some(qb) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
            return false;
        };
        over = over.union(qb);
    }
    let Some(r) = plane_face.surface().along(n, over).map(|x| x.range) else {
        return false;
    };
    if !r.is_finite() {
        return false;
    }
    let creases: Option<Vec<Crease<'_>>> = shared
        .iter()
        .map(|&e| crease(face, plane_face, e, r, n_len, zone, allowed, &mut own))
        .collect();
    let Some(creases) = creases.filter(|c| !c.is_empty()) else {
        return false;
    };
    // A blend evaluates its placed net. Read that net directly for the
    // knot-span height and derivative bounds, keeping the original face
    // for the pcurves and the side of each cell.
    let mut decide = |s: &Surface, along: &mut AlongKept<'_>| {
        cells(face, s, along, uv, n, r, &creases, allowed, &mut own)
    };
    let decided = if let Surface::Procedural(p) = surface {
        let Some(n) = p.exact_shared_net() else {
            return false;
        };
        let net = Surface::Nurbs(n.clone());
        decide(&net, &mut AlongKept::new(&net))
    } else {
        let along = kept
            .entry(face.id())
            .or_insert_with(|| AlongKept::new(surface));
        decide(surface, along)
    };
    if decided {
        // A share is at most what is left, so this charge fits.
        budget.record(own.used().min(budget.remaining()));
    }
    decided
}

/// The shared edge `e` as the NURBS face `face` reads it ([`Crease`]); `None` where it is
/// no curve, either face's use of it is not one pcurve over the edge's parameters, or the
/// bound `e` leaves no room under the allowance.
#[allow(clippy::too_many_arguments)]
fn crease<'a>(
    face: Face<'a>,
    plane_face: Face<'a>,
    e: EdgeId,
    r: Ivl,
    n_len: f64,
    zone: f64,
    allowed: f64,
    budget: &mut Budget,
) -> Option<Crease<'a>> {
    let use_of = |f: Face<'a>| {
        let mut found = f.uses().filter(|u| u.edge().id() == e);
        let u = found.next()?;
        // Used twice by one face (a seam): not read here.
        found.next().is_none().then_some(u)
    };
    let (u, w) = (use_of(face)?, use_of(plane_face)?);
    let edge = u.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (t0, t1) = (interval.min(), interval.max());
    if t0 >= t1 {
        return None;
    }
    // The edge's own and its end vertices' recorded accuracies, as the bands read them.
    let own = [
        edge.accuracy(),
        edge.start().accuracy(),
        edge.end().accuracy(),
    ]
    .into_iter()
    .flatten()
    .fold(0.0f64, |a, r| a.max(r.acc.length().mm()));
    let accuracy = |f: Face<'a>, use_: scx_brep::Use<'a>, budget: &mut Budget| {
        let acc = use_.bound().map_or(own, |r| own.max(r.acc.length().mm()));
        let UseGeom::Pcurve {
            curve: pcurve,
            interval: on,
        } = use_.geom()
        else {
            return None;
        };
        if on.min() != t0 || on.max() != t1 {
            return None;
        }
        // perf: one measured image per such edge side whose recorded accuracy is past the
        // zone, as the bands measure theirs (row PF1483).
        let acc = if acc > zone {
            super::image_gap(f.surface(), pcurve, curve, (t0, t1), zone, acc, || {
                budget.charge(1).ok()
            })
            .map_or(acc, |g| g.min(acc))
        } else {
            acc
        };
        Some((pcurve, acc))
    };
    let (pcurve, acc) = accuracy(face, u, budget)?;
    let (_, acc_plane) = accuracy(plane_face, w, budget)?;
    // `e = width(R) + |n| (acc + acc')`, rounded up ("The edge").
    let e = (Ivl::from(r.hi) - Ivl::from(r.lo)
        + Ivl::from(n_len) * (Ivl::from(acc) + Ivl::from(acc_plane)))
    .hi;
    // Every bound "Beside the edge" reaches is at least `e / |n| + acc` (`g <= |n| |J d|`):
    // past the allowance no cell beside the edge is decided, so the pair is not tried.
    let least = (Ivl::from(e).div_ulp(Ivl::from(n_len)) + Ivl::from(acc)).lo;
    if !(e.is_finite() && least < allowed) {
        return None;
    }
    let ends = [t0, t1].map(|t| curve.enclose_over(t, t));
    let nodes = (0..=NODES)
        .map(|k| {
            let t = if k == NODES {
                t1
            } else {
                t0 + (t1 - t0) * (k as f64 / NODES as f64)
            };
            (t, pcurve.point(t))
        })
        .collect();
    Some(Crease {
        pcurve,
        span: (t0, t1),
        acc,
        e,
        ends,
        nodes,
    })
}

/// Whether every cell of `uv` is decided (module doc, "The proof"), within [`MAX_CELLS`] and
/// the budget (one unit a cell).
#[allow(clippy::too_many_arguments)]
fn cells(
    face: Face<'_>,
    surface: &Surface,
    kept: &mut AlongKept<'_>,
    uv: Extent2d,
    n: Vec3,
    r: Ivl,
    creases: &[Crease<'_>],
    allowed: f64,
    budget: &mut Budget,
) -> bool {
    let mut stack = vec![uv];
    let mut count = 0usize;
    while let Some(cell) = stack.pop() {
        count += 1;
        if count > MAX_CELLS || budget.charge(1).is_err() {
            return false;
        }
        // The same bits as `surface.along(n, cell)`, its whole knot spans kept.
        let Some(along) = kept.along(n, cell) else {
            return false;
        };
        // Apart: no height of the cell is a plane's.
        if along.range.hi < r.lo || along.range.lo > r.hi {
            continue;
        }
        let Some(image) = surface.box_over(cell) else {
            return false;
        };
        let image = [
            Ivl::new(image.x_min(), image.x_max()),
            Ivl::new(image.y_min(), image.y_max()),
            Ivl::new(image.z_min(), image.z_max()),
        ];
        // At an end: every point of the cell within the allowance of a boundary point.
        if creases
            .iter()
            .flat_map(|c| c.ends.iter())
            .any(|end| farthest(&image, end) <= allowed)
        {
            continue;
        }
        if matches!(face.side_of_cell(cell), Some(UvSide::Outside)) {
            continue;
        }
        if creases.iter().any(|c| beside(surface, c, cell, n, allowed)) {
            continue;
        }
        // Halved across its longer side in space.
        let (lo, hi) = (cell.min(), cell.max());
        let (mx, my) = ((lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0);
        let across_u = {
            let jet = surface.jet::<1>(cell.mid(), [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0), jet.get(0, 1));
            let (su, sv) = (su.map_or(1.0, Vec3::length), sv.map_or(1.0, Vec3::length));
            (hi.x - lo.x) * su >= (hi.y - lo.y) * sv
        };
        let split_u = || {
            (lo.x < mx && mx < hi.x).then(|| {
                [
                    Extent2d::from_bounds(lo.x, lo.y, mx, hi.y),
                    Extent2d::from_bounds(mx, lo.y, hi.x, hi.y),
                ]
            })
        };
        let split_v = || {
            (lo.y < my && my < hi.y).then(|| {
                [
                    Extent2d::from_bounds(lo.x, lo.y, hi.x, my),
                    Extent2d::from_bounds(lo.x, my, hi.x, hi.y),
                ]
            })
        };
        // The other side where the longer one is too short to halve (a side the surface
        // shrinks to a point along, as at a pole).
        let halves = if across_u {
            split_u().or_else(split_v)
        } else {
            split_v().or_else(split_u)
        };
        // A cell that cannot be halved is not decided.
        let Some([Some(x), Some(y)]) = halves else {
            return false;
        };
        stack.push(x);
        stack.push(y);
    }
    true
}

/// An upper bound on the distance from any point of the box `b` to any point of `p`.
fn farthest(b: &[Ivl; 3], p: &Point3<Ivl>) -> f64 {
    let d = [b[0] - p.x, b[1] - p.y, b[2] - p.z].map(Ivl::mag);
    let [x, y, z] = d.map(Ivl::from);
    (x * x + y * y + z * z).sqrt().hi
}

/// Whether every common point of the faces with its parameters in `cell` lies within
/// `allowed` of the edge `c` (module doc, "Beside the edge").
fn beside(surface: &Surface, c: &Crease<'_>, cell: Extent2d, n: Vec3, allowed: f64) -> bool {
    let m = cell.mid();
    // The nearest node, then the direction across the edge there (choices of method).
    let Some((k, &(t_near, at))) = c
        .nodes
        .iter()
        .enumerate()
        .min_by(|x, y| (x.1.1 - m).length().total_cmp(&(y.1.1 - m).length()))
    else {
        return false;
    };
    let Some(d) = steepest(surface, at, n) else {
        return false;
    };
    let l = |x: Ivl, y: Ivl| x * Ivl::from(d.y) - y * Ivl::from(d.x);
    let lc = l(
        Ivl::new(cell.min().x, cell.max().x),
        Ivl::new(cell.min().y, cell.max().y),
    );
    let g = |t: f64| {
        let q = c.pcurve.enclose_over(t, t);
        l(q.x, q.y)
    };
    let (t0, t1) = c.span;
    let dt = (t1 - t0) / NODES as f64;
    // The pcurve's step between nodes beside the nearest.
    let step = c
        .nodes
        .get(k + 1)
        .or_else(|| k.checked_sub(1).and_then(|j| c.nodes.get(j)))
        .map_or(0.0, |&(_, q)| (q - at).length());
    let diag = (cell.max() - cell.min()).length();
    // The first half-width: about the cell's reach along the pcurve.
    let mut half = if step > 0.0 { diag / step * dt } else { dt };
    if !(half.is_finite() && half > 0.0) {
        half = dt;
    }
    for _ in 0..WIDENINGS {
        let (ta, tb) = ((t_near - half).max(t0), (t_near + half).min(t1));
        half *= 2.0;
        if ta >= tb {
            continue;
        }
        let (ga, gb) = (g(ta), g(tb));
        let bracketed = (ga.hi < lc.lo && lc.hi < gb.lo) || (gb.hi < lc.lo && lc.hi < ga.lo);
        if !bracketed {
            if ta <= t0 && tb >= t1 {
                return false;
            }
            continue;
        }
        return held(surface, c, cell, (ta, tb), n, d, allowed);
    }
    false
}

/// The bound of "Beside the edge" over the range `(ta, tb)` that brackets `cell` along `d`:
/// whether it is within `allowed`.
fn held(
    surface: &Surface,
    c: &Crease<'_>,
    cell: Extent2d,
    (ta, tb): (f64, f64),
    n: Vec3,
    d: Vec2,
    allowed: f64,
) -> bool {
    let q = c.pcurve.enclose_over(ta, tb);
    let Some(qb) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
        return false;
    };
    let h = cell.union(qb);
    let (du, dv) = (Ivl::from(d.x), Ivl::from(d.y));
    // `e |J d| / g + acc`, rounded up; `None` where the climb `g` is not proved above zero.
    // Outward interval arithmetic throughout, so a wider jet never gives a smaller bound:
    // the jet is read part by part and given up at the first hull already past the
    // allowance (`Surface::jet1_over_unless`, row PF3774).
    let bound = |jet: &Jet1| {
        let jd = [
            jet.su.x * du + jet.sv.x * dv,
            jet.su.y * du + jet.sv.y * dv,
            jet.su.z * du + jet.sv.z * dv,
        ];
        let climb = jd[0] * Ivl::from(n.x) + jd[1] * Ivl::from(n.y) + jd[2] * Ivl::from(n.z);
        let g = climb.mig();
        if g.is_nan() || g <= 0.0 || !climb.is_finite() {
            return None;
        }
        let len = (jd[0] * jd[0] + jd[1] * jd[1] + jd[2] * jd[2]).sqrt().hi;
        Some(
            (Ivl::from(c.e) * Ivl::from(len))
                .div_ulp(Ivl::from(g))
                .add_ulp(Ivl::from(c.acc))
                .hi,
        )
    };
    let within = |jet: &Jet1| bound(jet).is_some_and(|b| b.is_finite() && b <= allowed);
    surface.jet1_over_unless(h, |j| !within(j)).is_some()
}

/// The uv direction whose image climbs steepest over the plane at `at`, `G^-1 grad h` with
/// `G` the first fundamental form there (a choice of method; the proof holds for any `d`);
/// `None` where the form is singular or the climb is level.
fn steepest(surface: &Surface, at: Point2, n: Vec3) -> Option<Vec2> {
    let jet = surface.jet::<1>(at, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (hu, hv) = (n.dot(su), n.dot(sv));
    let det = e * g - f * f;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let d = Vec2::new((g * hu - f * hv) / det, (e * hv - f * hu) / det);
    let len = d.length();
    (len.is_finite() && len > 0.0).then(|| d / len)
}
#[cfg(test)]
mod tests {
    //! Closed forms: a flat sheet at `z = 0` and a flat wall leaning off it along a shared line
    //! `A B`, the wall a NURBS image of its plane whose uv axes run across the line (so the
    //! edge's pcurve is no side of the wall's box). The faces meet only along the edge: the pair
    //! is decided here, with no ask. The same wall run on past `B` and down through the sheet
    //! (the line beyond `B` inside both faces, about a millimetre from either's boundary) is a
    //! true crossing: no cell beside it is decided, and the search finds the crossing.
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use super::*;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, FaceId, FaceRecord, RegionId, ShellRecord, VertexId,
        VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Plane;

    use crate::Finding;

    /// The shared line's ends on the sheet.
    const A: Point3 = Point3::new(0.0, 0.8, 0.0);
    const B: Point3 = Point3::new(10.0, 2.4, 0.0);

    /// The wall's point `s` along the line (per mm of `x`) and `t` up it.
    fn wall_at(s: f64, t: f64) -> Point3 {
        Point3::new(A.x + s, A.y + 0.16 * s + t, A.z + 2.0 * t)
    }

    /// The sheet's corners (in order about `+z`, ending `B`, `A`) and the wall's (in `(s, t)`,
    /// in order about its normal, starting `A`, `B`).
    fn body(sheet: &[[f64; 2]], wall: &[[f64; 2]]) -> (Brep, [FaceId; 2], EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: Point3| d.add_vertex(VertexRecord::new(p)).unwrap();
        let line = |d: &mut Draft, a: VertexId, b: VertexId| {
            let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
        };
        let (va, vb) = (vertex(&mut d, A), vertex(&mut d, B));
        let ab = line(&mut d, va, vb);
        // The sheet: its corners, then `B` to `A` along the shared edge reversed.
        let mut ring: Vec<VertexId> = vec![va];
        ring.extend(
            sheet
                .iter()
                .map(|&[x, y]| vertex(&mut d, Point3::new(x, y, 0.0))),
        );
        ring.push(vb);
        let mut flat: Vec<(EdgeId, Sense)> = ring
            .windows(2)
            .map(|w| (line(&mut d, w[0], w[1]), Sense::Forward))
            .collect();
        flat.push((ab, Sense::Reversed));
        // The wall: `A`, `B`, then its corners back to `A`.
        let mut uses = vec![(ab, Sense::Forward)];
        let mut from = vb;
        for &[s, t] in wall {
            let v = vertex(&mut d, wall_at(s, t));
            uses.push((line(&mut d, from, v), Sense::Forward));
            from = v;
        }
        uses.push((line(&mut d, from, va), Sense::Forward));
        let sheet_plane = Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        // The wall's frame: its normal, and `u` up the wall, across the shared line.
        let (along, up) = (B - A, wall_at(0.0, 1.0) - A);
        let wall_plane = Surface::Plane(Plane::new(Frame::new(A, along.cross(up), up).unwrap()));
        let mut ids = Vec::new();
        for (surface, uses) in [(sheet_plane, flat), (wall_plane, uses)] {
            let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
            ids.push(
                d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                    .unwrap(),
            );
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        // The wall as the NURBS image of its plane over its box, the same parameters.
        let wall = body.face(ids[1]).unwrap();
        let image = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
        let mut d = body.clone().into_draft();
        d.face_mut(ids[1]).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, [ids[0], ids[1]], ab)
    }

    fn decided(body: &Brep, faces: [FaceId; 2], edge: EdgeId) -> bool {
        let faces = faces.map(|f| body.face(f).unwrap());
        let zone = body.resolution().zone().mm();
        let mut budget = Budget::new(1 << 20);
        plane_crease_clean(
            faces,
            &[edge],
            1e-5,
            zone,
            &mut BTreeMap::new(),
            &mut budget,
        )
    }

    fn crossings(body: &Brep) -> crate::Findings {
        let doc = Document::with_resolution(body.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::faces_cross(body, &mut cx).unwrap()
    }

    #[test]
    fn a_wall_leaning_off_a_sheet_along_a_slanted_pcurve_is_decided_from_its_heights() {
        let (body, faces, edge) = body(&[[0.0, -3.0], [10.0, -3.0]], &[[10.0, 2.0], [0.0, 2.0]]);
        // The pcurve on the wall crosses its box: no side of it.
        let wall = body.face(faces[1]).unwrap();
        let bx = wall.uv_box().unwrap();
        let u = wall.uses().find(|u| u.edge().id() == edge).unwrap();
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            panic!("no pcurve")
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        assert!(
            (p.x - q.x).abs() > 0.1 * (bx.x_max() - bx.x_min())
                && (p.y - q.y).abs() > 0.1 * (bx.y_max() - bx.y_min())
        );
        assert!(decided(&body, faces, edge));
        let f = crossings(&body);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    #[test]
    fn a_wall_run_on_down_through_the_sheet_is_not_decided_and_crosses() {
        let (body, faces, edge) = body(
            &[[0.0, -3.0], [18.0, -3.0], [18.0, 5.0]],
            &[[13.0, -1.0], [16.0, -1.0], [16.0, 2.0], [0.0, 2.0]],
        );
        assert!(!decided(&body, faces, edge));
        let f = crossings(&body);
        assert!(
            f.list
                .iter()
                .any(|x| matches!(x, Finding::FacesCross { .. })),
            "{f:?}"
        );
    }
}
