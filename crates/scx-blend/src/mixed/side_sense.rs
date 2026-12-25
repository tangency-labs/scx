// Written for solidcorex. Apache-2.0.
//! Whether a corner patch keeps one sense against its sides' supports along each side (row
//! `PF7352`): the patch's own normal field there, `S_t x (S's rate into the patch)`, against
//! the support's normal. A side is turned over only where a point of it is shown with the
//! opposite sense. How the size of that field varies says nothing of its sense: it is a matter
//! of the sides' parameters, and only sends the search closer.
//!
//! The patch is polynomial, so on each of its knot pieces the field is a Bezier polynomial in
//! the side's parameter, and lies in its control vectors' hull. With the support's normals
//! over the piece inside a cone of half angle `h` about `a`, every control vector `c` with
//! `c . a >= |c| sin h` keeps the field on one side of the support there ([`Piece::keeps`]). A
//! piece that is not settled so is halved and its middle read, [`SPLITS`] times at most.
//!
//! Sampled where the support gives no cone over a piece (its normals at three points stand for
//! it), and as to the patch away from its sides: the corner's record says so
//! ([`Owed::MixedCorner`](scx_num::cert::Owed::MixedCorner)).

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::concave_nxn::FIELD_PIECES;
use super::tangent_sides::On;
use super::three_two::{ThreeTwoStep, nurbs_pieces, refuse};
use crate::corner::CornerError;

/// How often a piece of the patch is halved: to a 4096th of a knot piece. A field that comes
/// within a 2^24th of zero, against its curvature there, is not told from one that touches it.
const SPLITS: u32 = 12;

/// [`ThreeTwoStep::Folded`] where a side of the patch `net` (on the unit square, its
/// weights 1 to rounding)
/// is shown with both senses against its support in `on`; [`ThreeTwoStep::SenseUndecided`]
/// where the search ends without showing one sense or both (module docs). Read first at the
/// ends and middles of [`FIELD_PIECES`] even pieces and at the quarter points of the patch's
/// own knot pieces, then bounded on every piece.
pub(super) fn one_sense(
    net: &NurbsSurface<3>,
    on: &On,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    for side in [0, 2, 3] {
        let Some((support, pc)) = on.get(side).and_then(Option::as_ref) else {
            continue;
        };
        let pieces = pieces(net, side).ok_or(CornerError::Patch)?;
        let mut sense = None;
        let mut agree = |read: Option<bool>| match read {
            Some(here) if *sense.get_or_insert(here) != here => {
                Err(refuse(ThreeTwoStep::Folded { side }))
            }
            _ => Ok(sense),
        };
        let even = 2 * FIELD_PIECES;
        for i in 1..even {
            let t = i as f64 / even as f64;
            if let Some(p) = pieces.iter().find(|p| t <= p.to) {
                agree(p.read(t, support, pc))?;
            }
        }
        for p in &pieces {
            for f in [0.0, 0.25, 0.5, 0.75] {
                agree(p.read(p.from + f * (p.to - p.from), support, pc))?;
            }
        }
        let mut left: Vec<(Piece, u32)> = pieces.into_iter().map(|p| (p, 0)).collect();
        while let Some((p, depth)) = left.pop() {
            stop.check().map_err(|_| CornerError::Stopped)?;
            budget.charge(1).map_err(CornerError::Exhausted)?;
            let mid = 0.5 * (p.from + p.to);
            // no point of the side has a readable sense yet: this middle may be the first
            let Some(up) = agree(p.read(mid, support, pc))? else {
                return Err(refuse(ThreeTwoStep::SenseUndecided { side }));
            };
            if p.keeps(up, support, pc) {
                continue;
            }
            if depth >= SPLITS {
                return Err(refuse(ThreeTwoStep::SenseUndecided { side }));
            }
            let (a, b) = p.halves();
            left.push((b, depth + 1));
            left.push((a, depth + 1));
        }
    }
    Ok(())
}

/// The patch's normal field along a side over `from..to` of the side's parameter, up to a
/// positive factor: its Bezier control vectors, and what rounding can move one by.
#[derive(Debug, Clone)]
struct Piece {
    from: f64,
    to: f64,
    field: Vec<Vec3>,
    floor: f64,
}

impl Piece {
    /// The field's two halves (de Casteljau).
    fn halves(&self) -> (Self, Self) {
        let mut row = self.field.clone();
        let (mut low, mut high) = (Vec::new(), Vec::new());
        while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
            low.push(a);
            high.push(b);
            row = between(&row, 0.5);
        }
        high.reverse();
        let mid = 0.5 * (self.from + self.to);
        let part = |from, to, field| Self {
            from,
            to,
            field,
            floor: self.floor,
        };
        (part(self.from, mid, low), part(mid, self.to, high))
    }

    /// Whether the field at `t` is on the support normal's side; `None` where rounding hides
    /// it (at the point side the field is zero) or the support has no normal.
    fn read(&self, t: f64, support: &Surface, pc: &Curve2) -> Option<bool> {
        let f = (t - self.from) / (self.to - self.from);
        let mut row = self.field.clone();
        while row.len() > 1 {
            row = between(&row, f);
        }
        let d = row.first()?.dot(normal(support, pc, t)?);
        (d.abs() > self.floor).then_some(d > 0.0)
    }

    /// Whether the whole field is shown on the support normal's side (`up`) or on the other,
    /// to rounding (module docs).
    fn keeps(&self, up: bool, support: &Surface, pc: &Curve2) -> bool {
        let Some((axis, half)) = cone(support, pc, self.from, self.to) else {
            return false;
        };
        let axis = axis * (if up { 1.0 } else { -1.0 } / axis.length());
        let sin = scx_num::fmath::sin(half);
        self.field
            .iter()
            .all(|c| c.dot(axis) + self.floor >= c.length() * sin)
    }
}

/// One step of de Casteljau: the points at `f` between each point of `row` and the next.
fn between(row: &[Vec3], f: f64) -> Vec<Vec3> {
    let next = row.iter().skip(1);
    row.iter()
        .zip(next)
        .map(|(&a, &b)| a * (1.0 - f) + b * f)
        .collect()
}

/// The patch's field along `side` on each of its knot pieces, in order. The side's row of
/// control points and the next one are two curves on the side's knots; the rate into the patch
/// is their difference times a positive constant.
fn pieces(net: &NurbsSurface<3>, side: usize) -> Option<Vec<Piece>> {
    let points = net.points();
    // the fill's weights are 1 but for its knot insertions' rounding: how far off, which moves
    // a control point by that share of its size
    let off = net.weights().map_or(0.0, |w| {
        let apart = w.points().iter().map(|w| (w - 1.0).abs());
        apart.fold(0.0_f64, f64::max)
    });
    if off > gamma(1024) {
        return None;
    }
    let axis = if side < 2 { ParamAxis::U } else { ParamAxis::V };
    let row = |k: usize| -> Option<Vec<[f64; 3]>> {
        if side < 2 {
            Some(points.column(k)?.copied().collect())
        } else {
            Some(points.row(k)?.to_vec())
        }
    };
    let last = if side < 2 {
        points.ncols()
    } else {
        points.nrows()
    }
    .checked_sub(1)?;
    let (edge, next) = if side.is_multiple_of(2) {
        (0, 1)
    } else {
        (last, last.checked_sub(1)?)
    };
    let knots = net.knots(axis);
    let unit = Extent1d::new(0.0, 1.0)?;
    let curve = |k: usize| {
        let at = row(k)?;
        let degree = knots.len().checked_sub(at.len() + 1)?;
        let kv = scx_nurbs::KnotVector::new(degree, knots.to_vec()).ok()?;
        nurbs_pieces(&scx_nurbs::NurbsCurve::new(kv, at, None).ok()?, unit)
    };
    let (edge, next) = (curve(edge)?, curve(next)?);
    let mut out = Vec::with_capacity(edge.seg.len());
    for ((ends, p), q) in edge.brk.windows(2).zip(&edge.seg).zip(&next.seg) {
        let &[from, to] = ends else { return None };
        let point = |c: &[f64; 4]| Vec3::new(c[0], c[1], c[2]);
        let along: Vec<Vec3> = p
            .iter()
            .zip(p.iter().skip(1))
            .map(|(a, b)| point(b) - point(a))
            .collect();
        let into: Vec<Vec3> = p.iter().zip(q).map(|(a, b)| point(b) - point(a)).collect();
        let most = |v: &[Vec3]| v.iter().map(|x| x.length()).fold(0.0_f64, f64::max);
        let size = p
            .iter()
            .chain(q)
            .map(|c| point(c).length())
            .fold(0.0_f64, f64::max);
        // a control point stands within a few roundings per knot inserted of its own place
        let slip = (gamma(8 * (p.len() + 1)) + 4.0 * off) * size;
        out.push(Piece {
            from,
            to,
            field: cross(&along, &into)?,
            floor: 4.0 * slip * (most(&along) + most(&into) + slip),
        });
    }
    Some(out)
}

/// The Bezier control vectors of the cross product of two Bezier polynomials.
fn cross(a: &[Vec3], b: &[Vec3]) -> Option<Vec<Vec3>> {
    let (m, n) = (a.len().checked_sub(1)?, b.len().checked_sub(1)?);
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let mut out = vec![Vec3::new(0.0, 0.0, 0.0); m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let share = choose(m, i) * choose(n, j) / choose(m + n, i + j);
            let c = out.get_mut(i + j)?;
            *c += x.cross(*y) * share;
        }
    }
    Some(out)
}

fn normal(support: &Surface, pc: &Curve2, t: f64) -> Option<Vec3> {
    support
        .normal(pc.point(t), [Approach::Above; 2])
        .map(Vec3::from)
}

/// A cone about the support's normals along the side over `a..b`: `(axis, half angle)`, proved
/// over the pcurve's box; where the support gives none, about its normals at the piece's ends
/// and middle, twice as wide as they lie from the middle's (Sampled, module docs).
fn cone(support: &Surface, pc: &Curve2, a: f64, b: f64) -> Option<(Vec3, f64)> {
    let uv = pc.enclose_boxed_over(a, b);
    let proved = Extent2d::from_bounds(uv.x.lo, uv.y.lo, uv.x.hi, uv.y.hi)
        .and_then(|r| support.normal_cone_over(r));
    if proved.is_some() {
        return proved;
    }
    let axis = normal(support, pc, 0.5 * (a + b))?;
    let mut half = 0.0_f64;
    for t in [a, b] {
        let n = normal(support, pc, t)?;
        half = half.max(scx_num::fmath::atan2(axis.cross(n).length(), axis.dot(n)));
    }
    Some((axis, (2.0 * half).min(core::f64::consts::FRAC_PI_2)))
}

#[cfg(test)]
#[path = "side_sense/tests.rs"]
mod tests;
