// Written for solidcorex. Apache-2.0.
//! A straight edge left off one of its faces by a Boolean's lens collapse (row `PF2667`).
//!
//! A union whose sliver face between two edges within their coincidence is dropped
//! (`scx_boolean`'s lens collapse) keeps one of the two edges: a straight chord on a plane
//! face, up to its stated accuracy off the curved face across it (a boss standing a hair over
//! a block's side: the chord on the side plane, off the boss's cylinder by the overhang). The
//! two new surfaces' section is not the moved chord: a plane offset meets a cylinder offset
//! near it in lines across the chord, and no one curve joins its ends.
//!
//! The pin moves the chord with its plane and links the moved vertices to it by fitted
//! edges. Here the chord is carried along its plane's normal, as a given edge
//! ([`scx_local::replace_faces_opened`]): it stays on the new plane exactly, and its gap to
//! the other face's new surface is certified over its interval. Taken only where that bound
//! is within the edge's stated accuracy: the move adds no error. The replacement then links
//! each end to where the faces meet by the faces' own section (`scx_local`'s given split).
//! A gap past the stated accuracy, or one not proved, gives nothing, and the edge is met as
//! any other (and the replacement refuses where it cannot be).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_surface::{Aim, Surface, curve_surface_gap};

/// The chords of `body` off a curved face past the zone and within their stated accuracy of
/// it (module docs), moved with their plane face, with their certified records; edges already
/// in `given` are left as they are.
pub(crate) fn off_chords(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    new: &BTreeMap<FaceId, &Surface>,
    (given, records): (
        &mut BTreeMap<EdgeId, Curve>,
        &mut BTreeMap<EdgeId, Arc<Recorded>>,
    ),
    budget: &mut Budget,
    stop: &Stop,
) {
    let tol = body.resolution().zone().mm();
    let aim = Aim::Width(tol);
    for edge in body.edges() {
        if given.contains_key(&edge.id()) {
            continue;
        }
        let Some(stated) = edge.accuracy().map(|r| r.acc.length().mm()) else {
            continue;
        };
        if stated <= tol {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let Some(line) = curve.as_line() else {
            continue;
        };
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        if fa == fb {
            continue;
        }
        let gap = |c: &Curve, s: &Surface, budget: &mut Budget| {
            curve_surface_gap(c, interval, s, aim, budget, stop).ok()
        };
        let old = Curve::Line(line);
        // The plane face holding the chord within the zone, and the curved one across.
        let mut found = None;
        for (p, q) in [(ua, ub), (ub, ua)] {
            let (Surface::Plane(plane), other) = (p.face().surface(), q.face().surface()) else {
                continue;
            };
            if matches!(other, Surface::Plane(_)) {
                continue;
            }
            let on = gap(&old, p.face().surface(), budget).map(|b| b.upper());
            let off = gap(&old, other, budget).map(|b| b.lower());
            if on.is_some_and(|g| g <= tol) && off.is_some_and(|g| g > tol) {
                found = Some((
                    p.face().id(),
                    q.face().id(),
                    plane.normal(Point2::new(0.0, 0.0)),
                ));
                break;
            }
        }
        let Some((fp, fq, n)) = found else {
            continue;
        };
        let (Some(&along), Some(&sp), Some(&sq)) = (alongs.get(&fp), new.get(&fp), new.get(&fq))
        else {
            continue;
        };
        let Ok(moved) = Line::new(line.origin() + n.as_vec() * along, line.direction()) else {
            continue;
        };
        let moved = Curve::Line(moved);
        // Both bounds proved, the plane's within the zone and the other's within the stated
        // accuracy; a bound not proved (`None`, NaN) is past it.
        let (Some(on), Some(off)) = (gap(&moved, sp, budget), gap(&moved, sq, budget)) else {
            continue;
        };
        let (on, off) = (on.upper(), off.upper());
        if on.partial_cmp(&tol).is_none_or(core::cmp::Ordering::is_gt)
            || off
                .partial_cmp(&stated)
                .is_none_or(core::cmp::Ordering::is_gt)
        {
            continue;
        }
        let bound = Length::from_mm(on.max(off));
        let Some(acc) = Accuracy::new(bound) else {
            continue;
        };
        given.insert(edge.id(), moved);
        records.insert(
            edge.id(),
            Arc::new(Recorded {
                acc,
                basis: Basis::Certified(Cert {
                    claim: Claim::CurveOnSurfaces,
                    bound,
                    method: Method::Interval,
                    reads: Reads::NONE,
                }),
            }),
        );
    }
}
