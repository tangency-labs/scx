// Written for solidcorex. Apache-2.0.
//! A convex chain's end on an end face narrower than its blend (row `PF2702`, beyond the pin,
//! docs/12 `chamfer-notch-past-narrow-end-face`).
//!
//! **The pin** cuts the blend at its end vertex `v` by its end face `E`'s plane carried on
//! (SMLib's Nx1 end on the extended end face). Where `E` is narrower than the blend (a small
//! corner chamfer under a wide chamfer), that plane runs past `E` into the face beyond it, and
//! the blend's cap there notches that face.
//!
//! **Here** the blend runs on across `E` and is capped where `E` ends:
//!
//! - `E` is narrower than the blend where an edge of `E` from `v` along a support `G` of the
//!   blend ends at a vertex `v'` inside the blend's band on `G`. That is, `v'` lies past `v`
//!   along the run-out direction `t` (the edge's tangent at `v`, away from it) by `d > tol`,
//!   and its foot in `v`'s section plane lies on the section's leg from the edge to the foot
//!   on `G`, within `tol` of it and short of the foot.
//! - `E` faces out along `t`. A wall facing the chain, which the edge runs into (a window's side
//!   under its ceiling), is no end of the part: the material goes on beside it, and a blend run
//!   on past it would notch that material (row `PF6539`). There the pin's cut on `E`'s plane
//!   stands, whatever the size.
//! - The face `F` beyond `E` at `v'` (the one face there that is neither `E` nor `G`) must be
//!   a plane standing square to `G` or leaning back over it. A face that bevels `G`'s edge
//!   there is another blend ending on `E` (a chamfer of `G`'s next edge, built before): the
//!   two blends meet past `E`, and the pin's cut on `E`'s plane settles that (rule 3), as the
//!   cube's top chamfers past its upright ones are built (`pin_move_pm1_2c.rs`).
//! - (1) The cap lies flush on `F` where `F` crosses the run-out. Its plane through
//!   `v'` must stay past `v`'s section plane over the whole section, so it never cuts the
//!   chain's own run before its end: across the section's widest span `s` the plane leans
//!   back by at most `s sqrt(1 - c^2) / c` along `t`, `c = |n . t|`, so it is taken where
//!   `d c >= s sqrt(1 - c^2)`. A face along the run-out (`c = 0`) never caps. The cap lies
//!   flush on `F` and adds no plane of its own.
//! - (2) Otherwise the cap is the plane through `v'` square to `t`: the blend ends flat
//!   where `E` ends.
//! - (3) Where no edge of `E` from `v` ends inside the band, or the face beyond is not one
//!   plane square to `G` or leaning back, the pin's cut on `E`'s plane stands (the caller's).
//! - An end that meets another chamfer of the same request across `E`
//!   ([`crate::plan::Earlier::ends`], row `PF7628`) is not read here: the two chamfers are one
//!   corner past `E`, and a cap would leave a stub proud of the other. The pin's cut stands.
//!
//! SolidCraft's `hell_with_a_chamfer` (`tests/hell_chamfer.rs`) takes (2): past its corner
//! chamfer the face at `v'` is the boss's side, along the run-out.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::vector3d::{Point3, Vec3};

use crate::runout::outward;

/// The cosine past which the face beyond the end face bevels the support (module docs): no
/// more than two unit normals' rounding, so only a face square to the support or leaning back
/// over it is taken.
const BEVEL: f64 = 1e-12;

/// The cap of a blend run on across a narrow end face (module docs).
#[derive(Debug, Clone, Copy)]
pub(crate) struct RunOut {
    /// `v'`, a point of the cap's plane.
    pub(crate) at: Point3,
    /// The cap's unit normal, toward the chain.
    pub(crate) normal: Vec3,
    /// The face whose plane the cap lies on (rule 1), or `None` for the plane square to the
    /// run-out (rule 2).
    pub(crate) on: Option<FaceId>,
}

/// The blend's section where it reaches its end vertex.
pub(crate) struct EndSection {
    /// The end vertex `v` and its point.
    pub(crate) vertex: (VertexId, Point3),
    /// The unit direction the chain runs out in at `v`, away from the edge.
    pub(crate) out: Vec3,
    /// From `v` to each foot of the section there, with the support it lies on.
    pub(crate) feet: [(Vec3, FaceId); 2],
    /// The chain's edge ending at `v`.
    pub(crate) edge: EdgeId,
}

/// The cap at `sec`'s vertex where the end face `end` is narrower than the blend (module
/// docs, rules 1 and 2); `None` where it is not (rule 3: the caller's cut on `end`'s plane).
pub(crate) fn run_out(body: &Brep, sec: &EndSection, end: FaceId, tol: f64) -> Option<RunOut> {
    let (v, pv) = sec.vertex;
    let t = sec.out;
    // a wall the edge runs into (its concave side edge under a convex blend) is no narrow end:
    // the body goes on past it, and the blend is cut on its plane carried on (row PF6539)
    if outward(body, end).is_some_and(|n| n.dot(t) <= 0.0) {
        return None;
    }
    let square = |w: Vec3| w - t * w.dot(t);
    let [(f0, _), (f1, _)] = sec.feet;
    let s = (f0 - f1).length().max(f0.length()).max(f1.length());
    let vx = body.vertex(v)?;
    for e in vx.edges() {
        if e.id() == sec.edge {
            continue;
        }
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if !faces.contains(&end) {
            continue;
        }
        // the leg of the section on the support this edge of `end` runs along
        let Some(&(leg, g)) = sec
            .feet
            .iter()
            .find(|(_, g)| *g != end && faces.contains(g))
        else {
            continue;
        };
        let [a, b] = e.ends();
        let far = if a == v { b } else { a };
        let Some(q) = body.vertex(far).map(scx_brep::Vertex::point) else {
            continue;
        };
        let d = (q - pv).dot(t);
        if d.is_nan() || d <= tol {
            continue;
        }
        let (p, w) = (square(q - pv), square(leg));
        let ww = w.dot(w);
        if ww.is_nan() || ww <= 0.0 {
            continue;
        }
        let lam = p.dot(w) / ww;
        if !(lam > 0.0 && lam < 1.0 && (p - w * lam).length() <= tol) {
            continue;
        }
        // the faces at v' other than `end` and `G`
        let mut beyond: Vec<FaceId> = Vec::new();
        for e2 in body.vertex(far)?.edges() {
            for f in e2.fins() {
                if f.face != end && f.face != g && !beyond.contains(&f.face) {
                    beyond.push(f.face);
                }
            }
        }
        // the one face beyond, a plane standing square to `G` or leaning back over it: one
        // that bevels `G`'s edge there (another blend ending on `E`, built before) meets this
        // blend past `E`, which the pin's cut on `E`'s plane settles (rule 3)
        let [f] = beyond.as_slice() else {
            return None;
        };
        let (nf, ng) = (outward(body, *f)?, outward(body, g)?);
        if nf.dot(ng) > BEVEL {
            return None;
        }
        // (1) the body's own face beyond `end` at v', crossing the run-out
        let c = nf.dot(t).abs();
        let on_face = (c > 0.0 && d * c >= s * (1.0 - c * c).max(0.0).sqrt()).then_some((*f, nf));
        // (2) otherwise the plane through v' square to the run-out
        let (on, mut normal) = on_face.map_or((None, t), |(f, n)| (Some(f), n));
        if normal.dot(t) > 0.0 {
            normal *= -1.0;
        }
        return Some(RunOut { at: q, normal, on });
    }
    None
}
