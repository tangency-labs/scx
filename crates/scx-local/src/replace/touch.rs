// Written for solidcorex. Apache-2.0.
//! The touches of a face's loops at a vertex, and whether a move parts their two sides (the
//! pin's `vertex_fans::find_pinch`, `loop_touches`, `pinch_sides`, `across_ids`,
//! `faces_across` and `sides_offset_apart`).
//!
//! A touch has two sides, each a run of the face's uses from one pass through the vertex to
//! the next ([`touches`]): a loop through the vertex twice gives the run from its first pass
//! to its second and the rest of it (the pin's `find_pinch` and `pinch_sides`), and two loops
//! through it give each loop whole (the pin's `loop_touches`). The faces across a side are
//! those across its first and last use ([`across`], the pin's `across_ids`).
//!
//! The pin reads only the first touch of a kind at a vertex: of a loop through it three times
//! or more, its first two passes; of three loops or more, the first two. It cuts and splits
//! one touch at a time, and once a vertex is parted its other touches are other vertices' or
//! gone; scx parts the vertex into all its fans at once ([`crate::part`]), so the first
//! touch that parts decides it, as the pin's first cut does.

use scx_brep::{Brep, EdgeId, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::tol::within_coincidence_tol;
use scx_num::units::Accuracy;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::absent;
use crate::draft::out_side;
use crate::error::LocalError;

/// One side of a touch: its first use (leaving the vertex) and its last (arriving there), each
/// as (loop, position in the loop).
pub(super) type Side = [(usize, usize); 2];

/// The touches of `face`'s loops at `v` that the pin reads (module docs), each its two sides:
/// for each loop through `v` twice or more, not at a seam's end (an edge at `v` the loop uses
/// twice), its first two passes; then, where two loops or more pass `v`, the first pass of the
/// first two.
pub(super) fn touches(face: Face<'_>, v: VertexId) -> Vec<[Side; 2]> {
    let mut out = Vec::new();
    // Each loop through `v`: its index, its length and the first two of its passes.
    let mut firsts: Vec<(usize, usize, usize)> = Vec::new();
    for lp in face.loops() {
        let n = lp.len();
        let mut passes = Vec::new();
        let mut at: Vec<EdgeId> = Vec::new();
        for (i, u) in lp.uses().enumerate() {
            if u.start().id() == v {
                passes.push(i);
            }
            if u.start().id() == v || u.end().id() == v {
                at.push(u.record().edge);
            }
        }
        let Some(&a) = passes.first() else {
            continue;
        };
        firsts.push((lp.index(), n, a));
        let seam = at
            .iter()
            .enumerate()
            .any(|(i, e)| at.iter().skip(i + 1).any(|x| x == e));
        if let (Some(&b), false) = (passes.get(1), seam) {
            let l = lp.index();
            out.push([[(l, a), (l, b - 1)], [(l, b), (l, (a + n - 1) % n)]]);
        }
    }
    if let [(la, na, a), (lb, nb, b), ..] = firsts[..] {
        out.push([
            [(la, a), (la, (a + na - 1) % na)],
            [(lb, b), (lb, (b + nb - 1) % nb)],
        ]);
    }
    out
}

/// The faces other than `face`'s across the first and last use of `side` (the pin's
/// `across_ids`), each once.
pub(super) fn across(body: &Brep, face: Face<'_>, side: &Side) -> Result<Vec<FaceId>, LocalError> {
    let mut faces = Vec::new();
    for &(l, i) in side {
        let Some(u) = face.loops().nth(l).and_then(|lp| lp.uses().nth(i)) else {
            continue;
        };
        let e = body
            .edge(u.record().edge)
            .ok_or_else(|| absent(u.record().edge.into()))?;
        for g in e.fins().map(|f| f.face) {
            if g != face.id() && !faces.contains(&g) {
                faces.push(g);
            }
        }
    }
    Ok(faces)
}

/// Whether the two sides of a touch of `face` at `v` have their offsets by `reach` (the
/// distance from `v` to the face's new surface) meet in two points: whether a face across one
/// side has, at `v`, an outward normal no face across the other has (the pin's
/// `sides_offset_apart`). Two faces' offsets part at the vertex by at most
/// `|n_a - n_b| reach`; the normals are the same where that is within the coincidence reach of
/// the vertex's accuracy (the pin's "within the vertex's tolerance", PF1179). The normals are
/// of the faces' exact surfaces at its foot on the part their own corners lie on, so the pin's
/// proved normal bounds are none here. A side with no face across it parts, as the pin's; so does a
/// face whose outward normal at `v` is not defined (a cone's apex, a face with material or void on
/// both sides), which the pin cannot read either, and a net not proved to pass `v` on the part its
/// corner lies on.
pub(super) fn sides_offset_apart(
    body: &Brep,
    face: Face<'_>,
    v: VertexId,
    sides: &[Side; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let acc = vx.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
    let at = vx.point();
    let size = at.x.abs().max(at.y.abs()).max(at.z.abs());
    let res = body.resolution();
    let mut normals: [Vec<Vec3>; 2] = [Vec::new(), Vec::new()];
    for (side, into) in sides.iter().zip(&mut normals) {
        for g in across(body, face, side)? {
            let across = body.face(g).ok_or_else(|| absent(g.into()))?;
            let s = across.surface();
            let own = across.uv_at_corner(v).ok_or_else(|| absent(v.into()))?;
            let near = (own, body.resolution().zone().max(acc.length()));
            let Some(uv) = s.foot_by(at, near, budget, stop)? else {
                return Ok(true);
            };
            let n = s.normal(uv, [Approach::Above; 2]);
            let (Some(n), Some(out)) = (n, out_side(body, g)?) else {
                return Ok(true);
            };
            into.push(n.as_vec() * out);
        }
    }
    let [one, other] = &normals;
    if one.is_empty() || other.is_empty() {
        return Ok(true);
    }
    let same = |a: &Vec3, b: &Vec3| {
        within_coincidence_tol(
            res,
            (*a - *b).length() * reach.abs(),
            acc,
            Accuracy::ZERO,
            size,
        )
    };
    let covered = |xs: &[Vec3], ys: &[Vec3]| xs.iter().all(|x| ys.iter().any(|y| same(x, y)));
    Ok(!(covered(one, other) && covered(other, one)))
}
