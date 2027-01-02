// Written for solidcorex. Apache-2.0.
//! Two neighbouring edges of a loop that lie on each other (row PF13947, #4667): the second runs
//! back over the first from the vertex they share.
//!
//! The gate's other questions do not see it. Two edges with a vertex in common are not asked whether
//! they cross, and the spike encloses nothing, so the face's region and the body's volume are right.
//! The full check has it as [`Finding::EdgesOverlap`](scx_check::Finding::EdgesOverlap); this reads
//! the neighbours alone, on lines and conics, whose place on each other is a closed form.
//!
//! "On each other" is to the rounding of the coordinates there, a few parts in 1e15 of them, never a
//! share of an edge's length that a thin wedge could fit in: the two long sides of a wedge are sides,
//! however small its angle. So this does not see
//!
//! - a piece that runs back beside its neighbour, moved aside by more than that (1e-12 in a body of 10):
//!   it has the shape of a wedge;
//! - a spline, also an exact copy of a line that is seen;
//! - two edges between the same two vertices.
//!
//! It is a screen for the spike that an offset leaves, no proof that no edge runs back: the few parts in
//! 1e15 are an estimate, which the cancellation in a far parameter or a far place can pass, so a spike can
//! be missed within them too. A check after the feature ([`Scope::Feature`](scx_check::Scope::Feature), or
//! the full one) asks all three. In our tests it names the first two as overlapping edges and does not pass
//! the third as clean; far from the origin, an edge moved aside by nearly the resolution passed it too.
//! Without a check they go out unseen.

use core::mem::discriminant;

use scx_brep::{EdgeShape, Face, Use};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;

use crate::OffsetError;
use crate::between::read as pay;

/// An overlap is longer than this many times what its edges and vertex are known to, as the full
/// check has it (`scx_check`'s `loops::LONG`): two edges that only touch at their vertex lie within
/// any allowance of each other for some way.
const LONG: f64 = 10.0;

/// The rounding of a point and of its foot, in units in the last place of the largest coordinate at the
/// place and at the vertex: an edge lies on another where the two part by no more than that. A wedge
/// opens by more, however long its sides and however small its angle: it is a face with two sides, and
/// whether those stand far enough apart is the full check's to say. A curve written from a centre far
/// off (an ellipse cut almost along a cylinder's axis) is known less well than this, and a piece of one
/// that runs back may be missed; what such a record's last digits excuse is no overlap shown.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// A curve and the stretch of it that is an edge.
type Piece<'a> = (&'a Curve, &'a Extent1d);

/// The largest coordinate of `p`.
fn size(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// Whether the whole of `short`, which ends at `from`, lies on the stretch `long` and reaches farther
/// than `longer` from there: its far end and three places between are on it, each to the rounding of its
/// coordinates ([`ROUNDING`]), and never where it stands farther off than `zone`. So no
/// angle between two lines is small enough to be taken for none unless their last digits allow it.
fn lies_on(
    (short, run): Piece<'_>,
    (long, over): Piece<'_>,
    from: Point3,
    [longer, zone]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let [lo, hi] = [run.min(), run.max()];
    let far = if short.point(lo).distance(from) > short.point(hi).distance(from) {
        lo
    } else {
        hi
    };
    if short.point(far).distance(from) <= longer {
        return Ok(false);
    }
    let between = [0.5, 0.25, 0.75].map(|s| lo + s * (hi - lo));
    for t in [far].into_iter().chain(between) {
        pay(budget, 1, stop)?;
        let p = short.point(t);
        let met = long
            .invert_within(p, Some(over), budget, stop)
            .and_then(|met| long.foot_within_metered(over, p, met, budget, stop));
        let off = match met {
            Ok(foot) => foot.distance,
            Err(CurveError::Stopped) => return Err(OffsetError::Stopped),
            Err(CurveError::Exhausted(_)) => return Err(OffsetError::Exhausted),
            Err(_) => return Ok(false),
        };
        if off > (ROUNDING * size(p).max(size(from))).min(zone) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `b`, the use after `a`, lies back along it, or `a` along `b` (module docs).
fn back_over(
    a: Use<'_>,
    b: Use<'_>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let (e, f) = (a.edge(), b.edge());
    // the two uses of a slit's edge, or of a seam's
    if e.id() == f.id() {
        return Ok(false);
    }
    let (
        EdgeShape::Curve {
            curve: c,
            interval: i,
        },
        EdgeShape::Curve {
            curve: d,
            interval: j,
        },
    ) = (e.shape(), f.shape())
    else {
        return Ok(false);
    };
    if matches!(c, Curve::Nurbs(_)) || discriminant(c) != discriminant(d) {
        return Ok(false);
    }
    // from one vertex to one other, both: a contact line or two halves, the full check's to tell
    let [[p, q], [r, s]] = [e.ends(), f.ends()];
    if [p, q] == [r, s] || [q, p] == [r, s] {
        return Ok(false);
    }
    // two lines this far apart in direction do not lie within the resolution of each other for long
    if let (Curve::Line(_), Curve::Line(_)) = (c, d) {
        let v = a.end().point();
        let (back, on) = (a.start().point() - v, b.end().point() - v);
        if back.dot(on) < 0.5 * back.length() * on.length() {
            return Ok(false);
        }
    }
    let zone = res.zone().mm();
    let of = |r: Option<&Recorded>| {
        r.and_then(Recorded::stated)
            .map_or(0.0, |x| x.length().mm())
    };
    let known = [of(e.accuracy()), of(f.accuracy()), of(a.end().accuracy())]
        .into_iter()
        .fold(zone, f64::max);
    let (from, by) = (a.end().point(), [LONG * known, zone]);
    Ok(lies_on((d, j), (c, i), from, by, budget, stop)?
        || lies_on((c, i), (d, j), from, by, budget, stop)?)
}

/// Whether an edge of `face` runs back over the one before it in its loop, for longer than their
/// vertex is known to (module docs).
///
/// # Errors
///
/// The stop, and [`OffsetError::Exhausted`] where `budget` runs out.
// perf: a unit for each corner of a face, and one or two distances where two lines meet sharply or two
// arcs meet.
pub(crate) fn runs_back(
    face: Face<'_>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for l in face.loops() {
        for u in l.uses() {
            pay(budget, 1, stop)?;
            if back_over(u, u.next(), res, budget, stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests;
