// Written for solidcorex. Apache-2.0.
//! Neighbours that never enclose a gap, read from one section across it (PF1566, the pin's
//! `open_piece_limit` cause [`NoClosure::NotEnclosed`](super::NoClosure::NotEnclosed),
//! `blend/feature_executive.rs`).
//!
//! Say some neighbours of a gap are planes with one normal `d` (the **caps**), and take a
//! plane `Π` square to `d` at a level strictly between two levels of the gap's vertices (no
//! cap lies on it: each cap holds an edge of the cycle, so its level is a vertex level). Any
//! patch `P` the neighbours could close the gap with has the cycle `C` as its boundary, and
//! lies on the neighbours' surfaces within the region the pin extends them over. So `P ∩ Π`
//! is a set of curves on the other neighbours' sections by `Π`, inside that region, whose
//! ends (counted mod 2) are the points where `C` crosses `Π`. Group the other neighbours so
//! that two are in one group unless their surfaces are proved apart inside the region: then
//! no curve of `P ∩ Π` joins two groups, and each group must hold an even number of the
//! crossings. Where one group holds an odd number, no patch exists: the pin's patch keeps an
//! open piece and refuses (`single_face_filleted_box_0`: the box's top between two parallel
//! rounds and the two end walls).
//!
//! **Crossings.** An edge of `C` from `a` to `b` crosses `Π` an odd number of times exactly
//! when `a` and `b` lie on opposite sides of it, whatever its curve; the crossing lies on
//! the neighbour the edge bounds. Levels are read from the vertices' points.
//!
//! **The region.** The pin grows each neighbour over its face's box by its extension
//! distance (`extension_distance`, [`super::extended`]); every such ring lies in the ball
//! round the neighbours' boxes grown by twice that distance. A group that is coarser than
//! the true pieces of the sections only merges more, so the test stays sound: any surface
//! kind is one node, joined to every other node unless proved apart.
//!
//! **Apart.** Two cylinders are apart when the parts of their axes in the ball (each grown
//! by its radius) are further apart than the two radii; a cylinder and a plane when its
//! axis part lies to one side of the plane further than its radius. Both are judged with a
//! margin of the delete's tolerance, so a crossing within tolerance of one surface lies on
//! no other. Planes, and any other kind, are never proved apart here.

use std::collections::BTreeSet;

use scx_base::union_find;
use scx_brep::{Brep, FaceId};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{LocalDefect, LocalError};
use crate::replace::absent;

use super::Bound;

/// A neighbour's surface as the test reads it.
#[derive(Clone, Copy)]
enum Kind {
    Plane { at: Point3, n: Vec3 },
    Cylinder { at: Point3, axis: Vec3, r: f64 },
    Other,
}

fn kind(s: &Surface) -> Kind {
    match s {
        Surface::Plane(p) => Kind::Plane {
            at: p.frame().origin(),
            n: p.frame().z().as_vec(),
        },
        Surface::Cylinder(c) => Kind::Cylinder {
            at: c.frame().origin(),
            axis: c.frame().z().as_vec(),
            r: c.radius().mm(),
        },
        _ => Kind::Other,
    }
}

/// Whether gap cycle `c` is one no patch on its neighbours closes, by the section argument
/// (module docs), its region grown by `ext` (the pin's extension distance) and its
/// separations judged with margin `tol`.
pub(super) fn never_encloses(
    body: &Brep,
    c: &[Bound],
    ext: f64,
    tol: f64,
) -> Result<bool, LocalError> {
    let faces: Vec<FaceId> = c
        .iter()
        .map(|b| b.face)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut kinds = Vec::with_capacity(faces.len());
    let mut over: Option<Extent3d> = None;
    for &f in &faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        kinds.push(kind(face.surface()));
        let bx = face.bounding_box().ok_or(LocalDefect::NoBox)?;
        over = Some(over.map_or(bx, |o| o.union(bx)));
    }
    let over = over.ok_or(LocalDefect::NoBox)?;
    let ball = (over.mid(), 0.5 * over.size().length() + 2.0 * ext);
    // each bound: its neighbour's index and its two ends
    let mut ends = Vec::with_capacity(c.len());
    for b in c {
        let p = |v| -> Result<Point3, LocalError> {
            Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
        };
        let i = faces
            .binary_search(&b.face)
            .map_err(|_| LocalDefect::Boundary)?;
        ends.push((i, p(b.from)?, p(b.to)?));
    }
    // Each plane normal is a candidate `d`; its caps are the planes square to it exactly.
    for k in &kinds {
        let Kind::Plane { n: d, .. } = *k else {
            continue;
        };
        let caps: Vec<bool> = kinds
            .iter()
            .map(|k| matches!(k, Kind::Plane { n, .. } if n.cross(d) == Vec3::ZERO))
            .collect();
        let group = groups(&kinds, &caps, ball, tol);
        let mut levels: Vec<f64> = ends
            .iter()
            .flat_map(|&(_, a, b)| [level(a, d), level(b, d)])
            .collect();
        levels.sort_by(f64::total_cmp);
        for (&lo, &hi) in levels.iter().zip(levels.iter().skip(1)) {
            if hi - lo <= 2.0 * tol {
                continue;
            }
            let t = 0.5 * (lo + hi);
            let mut odd = vec![false; kinds.len()];
            for &(i, a, b) in &ends {
                if (level(a, d) < t) == (level(b, d) < t) {
                    continue;
                }
                // a cap's edge lies on its own level, a vertex level, so it never crosses
                if caps.get(i).copied().unwrap_or(true) {
                    return Ok(false);
                }
                let g = group.get(i).copied().ok_or(LocalDefect::Boundary)?;
                if let Some(o) = odd.get_mut(g) {
                    *o = !*o;
                }
            }
            if odd.iter().any(|&o| o) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn level(p: Point3, d: Vec3) -> f64 {
    p.to_vec().dot(d)
}

/// Each neighbour's group (its least member's index): two non-caps share one unless proved
/// apart in the ball (module docs). Caps meet no section and keep their own.
fn groups(kinds: &[Kind], caps: &[bool], ball: (Point3, f64), tol: f64) -> Vec<usize> {
    let mut g: Vec<usize> = (0..kinds.len()).collect();
    let free = |i: usize| caps.get(i) == Some(&false);
    for (i, a) in kinds.iter().enumerate() {
        for (j, b) in kinds.iter().enumerate().skip(i + 1) {
            if !free(i) || !free(j) || apart(a, b, ball, tol) {
                continue;
            }
            union_find::join(&mut g, i, j);
        }
    }
    (0..kinds.len())
        .map(|i| union_find::root(&mut g, i))
        .collect()
}

/// The part of the line through `at` along `axis` within `r` of the ball: its two ends.
fn axis_part(at: Point3, axis: Vec3, (mid, radius): (Point3, f64), r: f64) -> Option<[Point3; 2]> {
    let u = axis.length_and_unit()?.1.as_vec();
    let s = (mid - at).dot(u);
    let h = radius + r;
    Some([at + u * (s - h), at + u * (s + h)])
}

fn apart(a: &Kind, b: &Kind, ball: (Point3, f64), tol: f64) -> bool {
    match (*a, *b) {
        (
            Kind::Cylinder { at, axis, r },
            Kind::Cylinder {
                at: at2,
                axis: axis2,
                r: r2,
            },
        ) => {
            let (Some(s), Some(t)) = (
                axis_part(at, axis, ball, r),
                axis_part(at2, axis2, ball, r2),
            ) else {
                return false;
            };
            apart_by(s, t) > r + r2 + tol
        }
        (Kind::Cylinder { at, axis, r }, Kind::Plane { at: p, n })
        | (Kind::Plane { at: p, n }, Kind::Cylinder { at, axis, r }) => {
            let (Some(s), Some((_, n))) = (axis_part(at, axis, ball, r), n.length_and_unit())
            else {
                return false;
            };
            let n = n.as_vec();
            let [d0, d1] = s.map(|q| (q - p).dot(n));
            let m = r + tol;
            (d0 > m && d1 > m) || (d0 < -m && d1 < -m)
        }
        _ => false,
    }
}

/// A lower bound on the distance between segments `p` and `q`: the width of the slab
/// square to the line between their nearest points (found as Ericson, *Real-Time Collision
/// Detection* 5.1.9) that parts them. Read from the four ends, it never exceeds the true
/// distance, however the nearest points round.
fn apart_by([p0, p1]: [Point3; 2], [q0, q1]: [Point3; 2]) -> f64 {
    let (d1, d2, r) = (p1 - p0, q1 - q0, p0 - q0);
    let (a, e, f) = (d1.dot(d1), d2.dot(d2), d2.dot(r));
    let c = d1.dot(r);
    let b = d1.dot(d2);
    if a <= 0.0 || e <= 0.0 {
        return 0.0;
    }
    let den = a * e - b * b;
    let mut s = if den > 0.0 {
        ((b * f - c * e) / den).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mut t = (b * s + f) / e;
    if t < 0.0 {
        t = 0.0;
        s = (-c / a).clamp(0.0, 1.0);
    } else if t > 1.0 {
        t = 1.0;
        s = ((b - c) / a).clamp(0.0, 1.0);
    }
    let Some((_, n)) = ((p0 + d1 * s) - (q0 + d2 * t)).length_and_unit() else {
        return 0.0;
    };
    let n = n.as_vec();
    let lo = p0.to_vec().dot(n).min(p1.to_vec().dot(n));
    let hi = q0.to_vec().dot(n).max(q1.to_vec().dot(n));
    lo - hi
}
