// Written for solidcorex. Apache-2.0.
//! Which side of an edge a face lies on, against a direction, proved by an interval bound.
//!
//! A use of an edge leaves into its face along `d = sense (N x T)`: `N` the surface's natural
//! normal, `T` the edge curve's tangent and `sense` the use's. The face lies on the far side
//! of the edge (the way `along` points) where `d . along > 0` and behind it where it is
//! negative. Over a piece `[a, b]` of the edge both are enclosed (the pcurve's uv box, the
//! surface's normal box over it, the curve's derivative box), so a box of `d . along` that
//! keeps one sign proves the side over the whole piece. A box that holds zero is halved,
//! down to [`DEPTH`] halvings; the pieces left are then judged by [`TOUCH`]. Where the
//! tangent is along `along` (a generator) the side is undefined and the piece is
//! [`Side::Along`].
//!
//! This replaces sampling at fixed fractions (the pin's seven per cut edge): the answer
//! holds between the samples too, and an edge whose side changes is found, not missed.

use scx_brep::{Edge, EdgeShape, UseGeom};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

/// The most halvings of one edge's parameter interval.
pub const DEPTH: u32 = 24;

/// A piece left undecided at [`DEPTH`] whose box of `d . along` is no wider than this
/// fraction of `|N| |T| |along|` grazes the generator: the face meets the edge tangent to
/// `along` there, which orders nothing, and the piece takes the side of the pieces around it.
pub const TOUCH: f64 = 1e-9;

/// Where a face lies against an edge of it, seen along `along`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// Behind the edge over all of it: the face is on the start side.
    Behind,
    /// Past the edge over all of it.
    Past,
    /// The edge runs along `along` over all of it (a generator): no side.
    Along,
    /// Behind over part and past over part: a sign change was proved.
    Mixed,
    /// Not decided within [`DEPTH`] halvings, or a box could not be enclosed.
    Undecided,
}

/// The work of one [`side`]: pieces enclosed.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Work {
    /// Pieces whose boxes were computed.
    pub pieces: u64,
}

/// The side of use `use_at` (an index into `edge.uses()`) of `edge`, against `along`.
/// Each piece enclosed charges one unit to `budget`.
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub fn side(
    edge: Edge<'_>,
    use_at: usize,
    along: Vec3<f64>,
    budget: &mut Budget,
    work: &mut Work,
) -> Result<Side, Exhausted> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Side::Undecided);
    };
    let Some(u) = edge.uses().nth(use_at) else {
        return Ok(Side::Undecided);
    };
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return Ok(Side::Undecided);
    };
    let surface = u.face().surface();
    let sense = u.sense().sign();
    let a = Vec3::new(Ivl::from(along.x), Ivl::from(along.y), Ivl::from(along.z));
    let along_len = along.dot(along).sqrt();
    let (mut behind, mut past, mut along_seen, mut open) = (false, false, false, false);
    let mut stack = vec![(interval.min(), interval.max(), 0_u32)];
    while let Some((lo, hi, depth)) = stack.pop() {
        budget.charge(1)?;
        work.pieces += 1;
        let t = curve.enclose_jet_over(lo, hi).d[0];
        let uv = pc.enclose_over(lo, hi);
        let n = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)
            .and_then(|bx| surface.normal_over(bx));
        let Some(n) = n else {
            open = true;
            continue;
        };
        // The tangent along the generator over the whole piece (a line edge that is one):
        // no side here.
        let ta = t.cross(a);
        if mag(ta) <= TOUCH * mag(t) * along_len {
            along_seen = true;
            continue;
        }
        let s = n.cross(t).dot(a) * Ivl::from(sense);
        let scale = mag(n) * mag(t) * along_len;
        // The plain interval sums do not round outward; a margin far above their error does.
        let margin = 1e-12 * scale;
        let (s_lo, s_hi) = (s.lo - margin, s.hi + margin);
        if s_hi < 0.0 {
            behind = true;
        } else if s_lo > 0.0 {
            past = true;
        } else if depth < DEPTH && hi - lo > f64::EPSILON * (lo.abs() + hi.abs()) {
            let mid = 0.5 * (lo + hi);
            stack.push((mid, hi, depth + 1));
            stack.push((lo, mid, depth + 1));
        } else if !holds_zero(ta) && s_hi - s_lo > TOUCH * scale {
            open = true;
        }
        if behind && past {
            return Ok(Side::Mixed);
        }
    }
    Ok(match (behind, past, open) {
        (true, false, false) => Side::Behind,
        (false, true, false) => Side::Past,
        (false, false, false) if along_seen => Side::Along,
        _ => Side::Undecided,
    })
}

/// Whether every component's box holds zero.
fn holds_zero(v: Vec3<Ivl>) -> bool {
    [v.x, v.y, v.z].iter().all(|c| c.lo <= 0.0 && 0.0 <= c.hi)
}

/// The upper bound of a box vector's length.
fn mag(v: Vec3<Ivl>) -> f64 {
    let m = |c: Ivl| c.lo.abs().max(c.hi.abs());
    let (x, y, z) = (m(v.x), m(v.y), m(v.z));
    (x * x + y * y + z * z).sqrt()
}
