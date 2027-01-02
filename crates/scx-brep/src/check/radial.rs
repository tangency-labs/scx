// Written for solidcorex. Apache-2.0.
//! The radial order of an edge's fins (research 63 §6.15): an edge with more than two fins
//! lists them counter-clockwise about its direction (the right-hand rule), and the faces
//! must leave the edge in that order.
//!
//! At a sample of the edge, each fin's face leaves the edge in the direction `d = σ N × T`:
//! `T` the edge's unit tangent, `N` the face's surface normal at the use's lift of the
//! sample, `σ` the use's sense. Taken in the fins' order, the counter-clockwise gaps from
//! each direction to the next add up to a whole number of turns: one turn when the order
//! is right, more when it is not. The check sums lower bounds on the gaps and refuses
//! only when they prove a second turn: [`GeometryCause::RadialOrder`]. A gap it cannot bound counts
//! as nothing.
//!
//! A pair ordered by its bends where those are an estimate ([`crate::radial_tie::Lens`]) proves
//! nothing of the turn. A second sum takes each such pair at its best, its faces one just past the
//! other. Where that sum proves a second turn too, the order is wrong whichever way those pairs lie.
//! Where only the first does, the build still does not take an order that the estimate it goes by
//! says is wrong, and refuses it as that: [`GeometryCause::RadialOrderEstimated`].
//!
//! Each direction is known within its *spread*: the normal is taken at the lift, which
//! stands within the use's reach and the edge's of the true edge, so it is off by at most
//! the surface's largest curvature times that distance, plus rounding. Two directions
//! within their spreads of each other are faces tangent along the edge: they are ordered
//! by how each bends away from the edge (its normal curvature along `d`, with the use's
//! sense), which is the order every reading within the resolution shows past the edge's
//! tube. Where the bends tie too the pair is undecided, and the caller's order stands.
//!
//! The edge's midpoint is sampled first; a quarter and three quarters only when a pair
//! there is undecided. The rule runs after the faces' check, which has put each use's
//! pcurve on the edge.

use std::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::geometry::reach;
use super::{Sel, each_by};
use crate::finish::{FinishCause, GeometryCause};
use crate::id::EdgeId;
use crate::paying::Purse;
use crate::record::{EdgeShape, EdgeUse, FaceRecord, Fin, UseGeom};
use crate::tables::Tables;

/// The fractions of the edge's interval sampled, in turn, while a sample is undecided.
const SAMPLES: [f64; 3] = [0.5, 0.25, 0.75];

/// The rounding of a leaving direction, in radians: the normal's and the tangent's
/// rounding, the cross product and its normalizing, and the angle between two (a few ulps
/// each; counted generously, as a NURBS normal's rounding is not bounded here).
fn rounding() -> f64 {
    gamma(64)
}

use crate::radial_tie::CURVATURE_SLACK;

/// How a face leaves an edge at a sample.
#[derive(Debug, Clone, Copy)]
struct Leaving {
    /// The unit direction, normal to the edge's tangent.
    d: Vec3,
    /// How far, in radians, `d` may be from the true direction.
    spread: f64,
    /// The face's bend toward the counter-clockwise side, past `d`: its normal curvature
    /// along `d` with the use's sense. Larger is further counter-clockwise.
    bend: f64,
    /// How far `bend` may be from the true bend.
    bend_spread: f64,
    /// The face's largest principal curvature there.
    kmax: f64,
    /// The face's surface's [`scx_surface::Surface::quadric_tan`].
    quadric: Option<f64>,
    /// How far the lift may stand from the true edge.
    rho: f64,
}

/// What one sample shows of the fins' order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Order {
    /// One turn: the order is right, by an estimate that owes a proof or by none.
    Right(Option<Owed>),
    /// More than one turn: proved, or by an estimate that owes a proof and not without it.
    Wrong(Option<Owed>),
    /// Neither proved.
    Undecided,
}

/// The rule on the selected edges with more than two fins, in id order: on success, the proof
/// owed where an order was found right by an estimate ([`crate::radial_tie::Lens`]). `purse` pays
/// for each edge, for finding its fins' uses, and a unit for each face read at a sample.
pub(super) fn check(
    t: &Tables,
    res: Resolution,
    edges: Sel<'_, EdgeId>,
    purse: &mut Purse<'_>,
) -> Result<Option<Owed>, FinishCause> {
    let mut owed = None;
    each_by(&t.adjacency, edges, purse, |id, adj, purse| {
        purse.pass::<FinishCause>(|| 1)?;
        if adj.fins.len() > 2 {
            let found = edge_order(t, res, id, &adj.fins, purse)?;
            owed = owed.or(found);
        }
        Ok(())
    })?;
    Ok(owed)
}

fn edge_order(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    fins: &[Fin],
    purse: &mut Purse<'_>,
) -> Result<Option<Owed>, FinishCause> {
    // Each fin's use is looked for among all of its face's, whose loops are paid for before the uses in
    // them are counted: many fins may name one face.
    let faces = || fins.iter().filter_map(|fin| t.faces.get(fin.face));
    purse.count::<FinishCause>(|| faces().map(|f| f.loops.len()).sum())?;
    purse.record::<FinishCause>(|| {
        let loops = faces().flat_map(|f| &f.loops);
        loops.map(|l| 1 + l.uses.len()).sum()
    })?;
    let uses = uses_of(t, id, fins);
    let look = &mut |faces: usize| purse.units::<FinishCause>(|| faces);
    let found = match decided(t, res, id, &uses, look)? {
        Some((Order::Right(owed), _)) => Ok(owed),
        Some((Order::Wrong(None), at)) => Err(GeometryCause::RadialOrder { edge: id, at }),
        Some((Order::Wrong(Some(owed)), at)) => {
            Err(GeometryCause::RadialOrderEstimated { edge: id, at, owed })
        }
        Some((Order::Undecided, _)) | None => Ok(None),
    };
    found.map_err(FinishCause::Geometry)
}

/// A fin's use, with its face; `None` where the face does not hold it.
pub(crate) type Found<'a> = Option<(&'a FaceRecord, &'a EdgeUse)>;

/// The use behind each of an edge's `fins`.
fn uses_of<'a>(t: &'a Tables, id: EdgeId, fins: &[Fin]) -> Vec<Found<'a>> {
    (fins.iter())
        .map(|fin| {
            let face = t.faces.get(fin.face)?;
            let mut uses = face.loops.iter().flat_map(|l| &l.uses);
            let u = uses.find(|u| u.edge == id && u.sense == fin.sense)?;
            Some((&**face, u))
        })
        .collect()
}

/// The faces read from one look to the next.
const BLOCK: usize = 64;

/// The order at the first sample that decides it, and its parameter; `None` where none does, or the
/// edge is collapsed: it has no direction to turn about.
///
/// `look` is asked before each block of faces read, with how many they are; its error ends the reading.
fn decided<E>(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    uses: &[Found<'_>],
    look: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
) -> Result<Option<(Order, f64)>, E> {
    let Some(edge) = t.edges.get(id) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(None);
    };
    let re = reach(edge.accuracy.as_ref(), res);
    let (lo, hi) = (interval.min(), interval.max());
    for f in SAMPLES {
        let s = lo + (hi - lo) * f;
        let order = sample(res, curve, s, re, uses, look)?;
        if order != Order::Undecided {
            return Ok(Some((order, s)));
        }
    }
    Ok(None)
}

/// An order found right, and the proof it owes where an estimate found it so.
pub(crate) struct Right(pub(crate) Option<Owed>);

/// Whether the order of an edge's fins, by their `uses`, is found right at a sample; `None` where no sample
/// decides it. It is what the finish let stand, read again. `look` as in [`decided`].
pub(crate) fn found_right<E>(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    uses: &[Found<'_>],
    look: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
) -> Result<Option<Right>, E> {
    Ok(match decided(t, res, id, uses, look)? {
        Some((Order::Right(owed), _)) => Some(Right(owed)),
        _ => None,
    })
}

/// The unit direction in which the face of each of an edge's `uses` leaves it at the fraction `f` of its
/// interval, and how far that may be from the true one, in radians; `None` where one is not read. `look`
/// as in [`decided`].
pub(crate) fn ways<E>(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    uses: &[Found<'_>],
    f: f64,
    look: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
) -> Result<Option<Vec<(Vec3, f64)>>, E> {
    let Some(edge) = t.edges.get(id) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(None);
    };
    let s = interval.min() + (interval.max() - interval.min()) * f;
    let Some(tan) = curve.tangent_dir(s, Approach::Above) else {
        return Ok(None);
    };
    let re = reach(edge.accuracy.as_ref(), res);
    let all = leaving(res, (s, tan.as_vec()), re, uses, look)?;
    Ok((all.into_iter())
        .map(|l| l.map(|l| (l.d, l.spread)))
        .collect())
}

/// The fins' order at parameter `s` of the edge.
fn sample<E>(
    res: Resolution,
    curve: &Curve,
    s: f64,
    re: f64,
    uses: &[Found<'_>],
    look: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
) -> Result<Order, E> {
    let Some(tan) = curve.tangent_dir(s, Approach::Above) else {
        return Ok(Order::Undecided);
    };
    let tan = tan.as_vec();
    Ok(order(tan, &leaving(res, (s, tan), re, uses, look)?))
}

/// How the face of each use leaves the edge at its parameter `s`, where its unit tangent is `tan`.
fn leaving<E>(
    res: Resolution,
    (s, tan): (f64, Vec3),
    re: f64,
    uses: &[Found<'_>],
    look: &mut (impl FnMut(usize) -> Result<(), E> + ?Sized),
) -> Result<Vec<Option<Leaving>>, E> {
    let mut out = Vec::with_capacity(uses.len());
    for block in uses.chunks(BLOCK) {
        look(block.len())?;
        out.extend(block.iter().map(|found| {
            let (face, u) = (*found)?;
            let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
                return None;
            };
            let rho = reach(u.bound.as_ref(), res) + re;
            leaves(&face.surface, pc.point(s), u.sense, tan, rho)
        }));
    }
    Ok(out)
}

/// How a face on `surface` leaves the edge at `uv`, its use in `sense`, the edge's unit
/// tangent `tan`; `rho` bounds the distance from the lift to the true edge.
fn leaves(surface: &Surface, uv: Point2, sense: Sense, tan: Vec3, rho: f64) -> Option<Leaving> {
    let side = [Approach::Above; 2];
    let n = surface.normal(uv, side)?.as_vec();
    let d = (n.cross(tan) * sense.sign()).normalized()?.as_vec();
    let jet = surface.jet::<2>(uv, side);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    // The first and second fundamental forms, the second with the sensed normal.
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
    let det = e * g - f * f;
    if !det.is_finite() || det <= 0.0 {
        return None;
    }
    // The largest principal curvature, from the mean and Gaussian curvatures.
    let mean = (l * g - 2.0 * m * f + nn * e) / (2.0 * det);
    let gauss = (l * nn - m * m) / det;
    let kmax = mean.abs() + (mean * mean - gauss).max(0.0).sqrt();
    // `d` in uv: it is in the tangent plane, so `J w = d` has the least-squares solution.
    let (a, b) = (su.dot(d), sv.dot(d));
    let (w1, w2) = ((g * a - f * b) / det, (e * b - f * a) / det);
    let first = e * w1 * w1 + 2.0 * f * w1 * w2 + g * w2 * w2;
    let second = l * w1 * w1 + 2.0 * m * w1 * w2 + nn * w2 * w2;
    if !first.is_finite() || first <= 0.0 {
        return None;
    }
    let bend = sense.sign() * second / first;
    let spread = kmax * rho + rounding();
    if !(spread.is_finite() && bend.is_finite()) {
        return None;
    }
    Some(Leaving {
        d,
        spread,
        // Moving the sample by `rho` and turning `d` by its spread moves the bend by
        // about twice `kmax^2 rho`; doubled again for the change of curvature along the
        // surface, which the jet does not bound.
        bend_spread: 4.0 * kmax * kmax * rho + CURVATURE_SLACK * kmax.max(bend.abs()),
        bend,
        kmax,
        quadric: surface.quadric_tan(),
        rho,
    })
}

/// The order the leaving directions show, in the fins' order, about `tan`.
fn order(tan: Vec3, leaving: &[Option<Leaving>]) -> Order {
    let n = leaving.len();
    // Bounds on the sum of the counter-clockwise gaps.
    let (mut lower, mut upper) = (0.0, 0.0);
    // The lower bound with each pair that an estimate orders at its best.
    let mut best = 0.0;
    let mut undecided = false;
    let mut owed = None;
    for (i, a) in leaving.iter().enumerate() {
        let (Some(a), Some(b)) = (a, leaving.get((i + 1) % n).copied().flatten()) else {
            undecided = true;
            upper += TAU;
            continue;
        };
        let spread = a.spread + b.spread;
        let theta = fmath::atan2(a.d.cross(b.d).dot(tan), a.d.dot(b.d));
        // Faces further apart than their spreads that part by no more than the reach between
        // their two crossings, their bends ordering them against their directions, are
        // ordered by bend (a lens under the reach, [`crate::radial_tie`], PF3410): the
        // build's rule, and scx-check's, among three or more fins.
        let pair = [a, &b].map(|v| crate::radial_tie::Leave {
            bend: v.bend,
            kmax: v.kmax,
            quadric: v.quadric,
        });
        let (most, rho) = (theta.abs() + spread, a.rho.max(b.rho));
        let tied = (n > 2 && (b.bend - a.bend).signum() != theta.signum())
            .then(|| crate::radial_tie::lens_tied(most, pair, rho))
            .flatten();
        let lens = tied.is_some();
        // within the spread the bends order them whatever the lens (PF6972)
        let rests = if theta.abs() > spread {
            tied
        } else {
            (n > 2).then(|| crate::radial_tie::spread_tied(most, pair, rho))
        };
        let estimate = rests.and_then(crate::radial_tie::Lens::owed);
        owed = owed.or(estimate);
        if theta.abs() > spread && !lens {
            let gap = if theta > 0.0 { theta } else { theta + TAU };
            lower += (gap - spread).max(0.0);
            best += (gap - spread).max(0.0);
            upper += gap + spread;
            continue;
        }
        // Tangent along the edge, or a lens under the reach: the bends order them, the gap
        // within the spread (or the lens's angle with it).
        let tie = if theta.abs() > spread {
            theta.abs() + spread
        } else {
            spread
        };
        // Reading a lens pair by bend moves one face's direction by up to the lens's angle,
        // and its other gap with it: that gap's bounds widen by as much.
        let shift = if lens { tie } else { 0.0 };
        let bends = b.bend - a.bend;
        if bends > a.bend_spread + b.bend_spread {
            // `b` just past `a`.
            lower -= shift;
            best -= shift;
            upper += tie + shift;
        } else if -bends > a.bend_spread + b.bend_spread {
            // `b` just before `a`: all but a whole turn; at best, `b` just past `a`.
            lower += TAU - tie - shift;
            best += if estimate.is_some() {
                -shift
            } else {
                TAU - tie - shift
            };
            upper += TAU + shift;
        } else {
            undecided = true;
            upper += TAU;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let slack = TAU * gamma(2 * n + 4);
    if lower > TAU + slack {
        Order::Wrong(owed.filter(|_| best <= TAU + slack))
    } else if !undecided && upper < 2.0 * TAU - slack {
        Order::Right(owed)
    } else {
        Order::Undecided
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_surface::{Cylinder, Plane};

    #[allow(clippy::unnecessary_wraps)] // Rings mix known and unknown directions.
    fn flat(d: Vec3, bend: f64) -> Option<Leaving> {
        Some(Leaving {
            d,
            spread: rounding(),
            bend,
            bend_spread: CURVATURE_SLACK,
            kmax: bend.abs(),
            quadric: None,
            rho: 0.0,
        })
    }

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    #[test]
    fn directions_in_turning_order_are_right() {
        // About +x, counter-clockwise: +y, +z, -y, -z.
        let ring = [flat(Y, 0.0), flat(Z, 0.0), flat(-Y, 0.0), flat(-Z, 0.0)];
        assert_eq!(order(X, &ring), Order::Right(None));
        let swapped = [flat(Y, 0.0), flat(-Y, 0.0), flat(Z, 0.0), flat(-Z, 0.0)];
        assert_eq!(order(X, &swapped), Order::Wrong(None));
        // Reversing the whole ring turns it the other way: three turns' worth of gaps.
        let back = [flat(-Z, 0.0), flat(-Y, 0.0), flat(Z, 0.0), flat(Y, 0.0)];
        assert_eq!(order(X, &back), Order::Wrong(None));
    }

    #[test]
    fn an_unknown_direction_only_ever_lets_an_order_stand() {
        let ring = [flat(Y, 0.0), None, flat(-Y, 0.0), flat(-Z, 0.0)];
        assert_eq!(order(X, &ring), Order::Undecided);
        // Still proved wrong: +y, -y, +z, -z with one gap unknown is over a turn already.
        let wrong = [
            flat(Y, 0.0),
            flat(-Y, 0.0),
            flat(Z, 0.0),
            flat(-Z, 0.0),
            None,
        ];
        assert_eq!(order(X, &wrong), Order::Wrong(None));
    }

    /// The world plane, and a unit cylinder along x lying on it, touching along the x axis.
    fn plane_and_cylinder() -> (Surface, Surface) {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let frame = Frame::new(Point3::new(0.0, 0.0, 1.0), X, Y).unwrap();
        let cyl = Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        (plane, Surface::Cylinder(cyl))
    }

    #[test]
    fn faces_tangent_along_the_edge_are_ordered_by_their_bend() {
        let (plane, cyl) = plane_and_cylinder();
        let rho = 1e-6;
        // The plane's half `y > 0` (a forward use about +x) and its half `y < 0`.
        let up = leaves(&plane, Point2::new(0.0, 0.0), Sense::Forward, X, rho).unwrap();
        let down = leaves(&plane, Point2::new(0.0, 0.0), Sense::Reversed, X, rho).unwrap();
        // The cylinder at its foot, the point at (0, 0, 0): its outward normal is -z, so a
        // reversed use leaves along +y, bending up (counter-clockwise about +x).
        let foot = (0..4)
            .map(|k| Point2::new(f64::from(k) * std::f64::consts::FRAC_PI_2, 0.0))
            .find(|&uv| (cyl.point(uv) - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12)
            .unwrap();
        let roll = leaves(&cyl, foot, Sense::Reversed, X, rho).unwrap();
        assert!((roll.d - Y).length() < 1e-12 && (up.d - Y).length() < 1e-12);
        assert!((down.d + Y).length() < 1e-12);
        assert!((roll.bend - 1.0).abs() < 1e-9 && up.bend == 0.0);
        // The plane, then the cylinder just above it, then the plane's other half.
        let right = [Some(up), Some(roll), Some(down)];
        assert_eq!(order(X, &right), Order::Right(None));
        let wrong = [Some(roll), Some(up), Some(down)];
        assert_eq!(order(X, &wrong), Order::Wrong(None));
    }

    /// Row PF6831: a cylinder that leaves a plane's edge a thousandth of a radian below it and bends
    /// back over it, the lens between them 5e-7 thick, is past the plane by its bend. By a proof on
    /// the cylinder; the same wall of no known form is as right, and owes one. Listed the other way
    /// round it is wrong, by that proof or by that estimate; and by a proof on either wall where the
    /// rest of the ring is wrong too.
    #[test]
    fn an_order_read_by_an_estimated_lens_owes_its_proof_right_or_wrong() {
        let (plane, cyl) = plane_and_cylinder();
        let rho = 1e-6;
        let up = leaves(&plane, Point2::new(0.0, 0.0), Sense::Forward, X, rho).unwrap();
        let down = leaves(&plane, Point2::new(0.0, 0.0), Sense::Reversed, X, rho).unwrap();
        let foot = (0..4)
            .map(|k| Point2::new(f64::from(k) * std::f64::consts::FRAC_PI_2, 0.0))
            .find(|&uv| (cyl.point(uv) - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12)
            .unwrap();
        let mut roll = leaves(&cyl, foot, Sense::Reversed, X, rho).unwrap();
        let (sin, cos) = fmath::sin_cos(1e-3);
        roll.d = Y * cos - Z * sin;
        for (quadric, owed) in [(Some(0.0), None), (None, Some(Owed::LensBends))] {
            roll.quadric = quadric;
            let right = [Some(up), Some(roll), Some(down)];
            assert_eq!(order(X, &right), Order::Right(owed));
            let wrong = [Some(roll), Some(up), Some(down)];
            assert_eq!(order(X, &wrong), Order::Wrong(owed));
            // Two more fins the wrong way round: over a turn however the wall lies.
            let worse = [
                Some(roll),
                Some(up),
                flat(-Z, 0.0),
                Some(down),
                flat(Z, 0.0),
            ];
            assert_eq!(order(X, &worse), Order::Wrong(None));
        }
        // Row PF6972: tangent to the plane, within the spread, the same bend orders it.
        roll.d = Y;
        for (quadric, owed) in [(Some(0.0), None), (None, Some(Owed::LensBends))] {
            roll.quadric = quadric;
            let right = [Some(up), Some(roll), Some(down)];
            assert_eq!(order(X, &right), Order::Right(owed));
            let wrong = [Some(roll), Some(up), Some(down)];
            assert_eq!(order(X, &wrong), Order::Wrong(owed));
            // Two more fins the wrong way round: over a turn however the wall lies.
            let worse = [
                Some(roll),
                Some(up),
                flat(-Z, 0.0),
                Some(down),
                flat(Z, 0.0),
            ];
            assert_eq!(order(X, &worse), Order::Wrong(None));
        }
        // Ahead of the plane by its direction too, it needs no lens and owes nothing.
        roll.d = Y * cos + Z * sin;
        assert_eq!(
            order(X, &[Some(up), Some(roll), Some(down)]),
            Order::Right(None)
        );
    }

    #[test]
    fn faces_tangent_with_the_same_bend_leave_the_order_to_the_caller() {
        let (plane, _) = plane_and_cylinder();
        let up = leaves(&plane, Point2::new(0.0, 0.0), Sense::Forward, X, 1e-6).unwrap();
        let down = leaves(&plane, Point2::new(0.0, 0.0), Sense::Reversed, X, 1e-6).unwrap();
        // Two coincident halves: either order of the pair stands.
        assert_eq!(
            order(X, &[Some(up), Some(up), Some(down)]),
            Order::Undecided
        );
    }
}
