// Written for solidcorex. Apache-2.0.
//! Where a net's run-on is cut back before it narrows to a point (#3728).
//!
//! A join sizes a face's continuation by more than its meets need ([`crate::margin`]). Where a net goes on
//! Ruled and draws in to the side it leaves, the straight lines it goes on along come together past that
//! side: a turned side's at the tip of its cone. A run-on that reaches the tip has no normal there, so it
//! has no offset, and goes on past it the other way up. Only the net is too long then, not the wall: what
//! meets short of the tip is as it would be on a shorter one.
//!
//! The offset's own lines come together elsewhere, on the narrowing side of the wall before the base's do.
//! What lies past that is no part of a wall either, and a net made over it lies over itself behind the
//! face, where the Full check, which reads what stands beside the face's edge, may settle nothing. So the
//! offset stops short of its own tip too.
//!
//! Where the offset's tip doesn't come first, as on the wide side of the wall, the offset stops a hundredth of
//! the way short of the net's ([`CLEAR_OF_TIP`]). Nearer to it the rounding of the net's own points decides
//! whether its normal is bounded, so that a wall built where the part was drawn and was refused once the part
//! was turned.
//!
//! **Which run-ons.** Only one that goes past a point at which every leg of its end row comes to nothing
//! ([`past_tip`]), read from the net before anything is asked of it. Where they do exactly, the net has no normal
//! and its offset is refused over any box that holds the point, so nothing that could be built is cut. They are
//! read to come to nothing within a billionth of their length ([`NOTHING`]), and that proves no such point: lines
//! that pass each other that near are cut as well, though their net may have a normal all the way. A run-on that
//! ends at the point or before it, or of which only some lines come together, goes on as it is.
//!
//! The places to stop at prove nothing: the offset is asked whether it is defined over what is left, and the
//! join is made of that and gated as any other. Where it isn't built, the wall may need the run-on past the
//! point, and the refusal names the normal lost there.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Surface, SurfaceError, ruled_short_of_crossing};

use crate::error::OffsetSurfaceError;
use crate::meets::surface_error;
use crate::surface::{clamped, implicit};

/// How much of the way from the net's own side to where its run-on is cut, just short of its tip, the offset
/// leaves free.
const CLEAR_OF_TIP: f64 = 0.01;

/// How far, of a leg's length, rounding may leave it from nothing at a tip; and how near, of the run-on's
/// length, a tip at the end of a box is read as that end, where a net may close as at a cone's apex.
const NOTHING: f64 = 1e-9;

/// Where `grown`, the net `own` continued Ruled, goes past a tip strictly inside the box `over`: the part of
/// `over` beyond `own`'s side that holds it. Every leg between neighbours of the end row is linear in how far
/// it has gone, and at a tip they all come to nothing at once, here within [`NOTHING`] of their length: a near
/// miss is taken for a tip. `None` where no side has one.
///
/// perf: on every face that goes on Ruled: a unit for each control point of `grown`, paid before its rows are
/// read, the stop asked before each side.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn past_tip(
    grown: &Surface,
    own: &NurbsSurface<3>,
    over: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetSurfaceError> {
    let Surface::Nurbs(grown) = grown else {
        return Ok(None);
    };
    pay(grown.points().points().len(), budget, stop)?;
    let (d, to) = (own.domain(), grown.domain());
    let [lo, hi] = [over.min(), over.max()];
    let sides = [
        (ParamAxis::U, d.x_min(), to.x_min(), lo.x),
        (ParamAxis::U, d.x_max(), to.x_max(), hi.x),
        (ParamAxis::V, d.y_min(), to.y_min(), lo.y),
        (ParamAxis::V, d.y_max(), to.y_max(), hi.y),
    ];
    for (axis, side, end, box_end) in sides {
        stop.check()
            .map_err(|_| surface_error(SurfaceError::Stopped))?;
        if end == side {
            continue;
        }
        let Some(share) = tip_at(grown, axis, side, end) else {
            continue;
        };
        if share + NOTHING < (box_end - side) / (end - side) {
            let [a, b] = [side.min(box_end), side.max(box_end)];
            return Ok(match axis {
                ParamAxis::U => Extent2d::from_bounds(a, lo.y, b, hi.y),
                ParamAxis::V => Extent2d::from_bounds(lo.x, a, hi.x, b),
            });
        }
    }
    Ok(None)
}

/// The share of the way from the row of `grown` at `side` to the one at `end` at which all its legs come to
/// nothing together, within [`NOTHING`] of the longest, which has turned round past it.
fn tip_at(grown: &NurbsSurface<3>, axis: ParamAxis, side: f64, end: f64) -> Option<f64> {
    let legs = |at: f64| -> Option<(Vec<Vec3>, f64)> {
        let row = grown.iso(axis, at).ok()?;
        let p: Vec<Point3> = (row.points().iter())
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let far = p
            .iter()
            .map(|p| (*p - Point3::ORIGIN).length())
            .fold(0.0, f64::max);
        let legs = p.iter().zip(p.iter().skip(1)).map(|(p, q)| *q - *p);
        Some((legs.collect(), far))
    };
    let ((from, near), (to, far)) = (legs(side)?, legs(end)?);
    // what the rounding of coordinates this far out leaves of a difference
    let round = 16.0 * f64::EPSILON * near.max(far);
    let long = from.iter().map(|a| a.length()).fold(0.0, f64::max);
    let (a, b) = (from.iter().zip(&to)).find(|(a, _)| a.length() == long)?;
    let share = a.dot(*a) / (a.dot(*a) - a.dot(*b));
    // the longest turns right round, and there is no leg that hasn't come to nothing with it
    let gone = (from.iter().zip(&to))
        .all(|(a, b)| (*a + (*b - *a) * share).length() <= NOTHING * long + round);
    (long > round && a.dot(*b) < 0.0 && gone).then_some(share)
}

/// `grown`, the net `own` continued Ruled, short of where its lines come together, and of the box `over` of
/// it what lies short of where those of its offset by `along` do. `None` where the net itself loses nothing
/// of `over`, or a place to stop is not found.
///
/// perf: a unit for each control point of `grown`, whose end rows are read and which is cut, and one for each
/// offset point, paid before it is read; the stop is asked before each row of them.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn short_of_tip(
    grown: &Surface,
    own: &NurbsSurface<3>,
    along: Length,
    over: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Extent2d)>, OffsetSurfaceError> {
    let Surface::Nurbs(grown) = grown else {
        return Ok(None);
    };
    pay(grown.points().points().len(), budget, stop)?;
    let Some(cut) = ruled_short_of_crossing(Arc::clone(grown), own.domain()) else {
        return Ok(None);
    };
    let cut = Surface::Nurbs(cut);
    let Some(left) = clamped(over, &cut).filter(|left| *left != over) else {
        return Ok(None);
    };
    let moved = offset_short_of_tip(&cut, own, along, left, budget, stop)?;
    let clear = clear_of_tip(own.domain(), left, over);
    Ok(moved
        .zip(clear)
        .and_then(|(moved, clear)| moved.intersect(clear))
        .map(|moved| (cut, moved)))
}

/// The box `left`, what a cut left of `over`, each side that was cut drawn in by [`CLEAR_OF_TIP`] of its way
/// from `own`.
fn clear_of_tip(own: Extent2d, left: Extent2d, over: Extent2d) -> Option<Extent2d> {
    let end = |side: f64, left: f64, over: f64| {
        if left == over {
            left
        } else {
            side + (1.0 - CLEAR_OF_TIP) * (left - side)
        }
    };
    Extent2d::from_bounds(
        end(own.x_min(), left.x_min(), over.x_min()),
        end(own.y_min(), left.y_min(), over.y_min()),
        end(own.x_max(), left.x_max(), over.x_max()),
        end(own.y_max(), left.y_max(), over.y_max()),
    )
}

/// Pays for `n` reads, the stop asked first.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetSurfaceError> {
    stop.check()
        .map_err(|_| surface_error(SurfaceError::Stopped))?;
    budget
        .charge(u64::try_from(n).unwrap_or(u64::MAX))
        .map_err(|e| surface_error(SurfaceError::Exhausted(e)))
}

/// The part of the box `over` of `base`, which continues the net `own`, that lies short of where the lines
/// of the offset by `along` come together past `own`: [`ruled_short_of_crossing`] of the net through the
/// offset's points, one for each control point of `own` and one more each side for the run-on.
fn offset_short_of_tip(
    base: &Surface,
    own: &NurbsSurface<3>,
    along: Length,
    over: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetSurfaceError> {
    let Some(held) = own.domain().intersect(over) else {
        return Ok(None);
    };
    let Ok(offset) = implicit(base, along, over) else {
        return Ok(None);
    };
    let places = |axis, held, over| places(own.knot_vector(axis), held, over);
    let us = places(ParamAxis::U, held.x_interval(), over.x_interval());
    let vs = places(ParamAxis::V, held.y_interval(), over.y_interval());
    let mut points = Vec::new();
    for &u in &us {
        pay(vs.len(), budget, stop)?;
        points.extend(
            vs.iter()
                .map(|&v| offset.point(Point2::new(u, v)).to_array()),
        );
    }
    Ok(stops_at(us, vs, points, held))
}

/// Where a net of the knots `kv` is read along one of its directions: at the ends of `over` and of the part
/// `held` of it that is the net's own, and between those at each control point's own place, the mean of its
/// knots, on whatever parameters the net has. Places nearer each other than rounding sets them count once: a
/// leg between two such points has no direction.
fn places(kv: &KnotVector, held: Extent1d, over: Extent1d) -> Vec<f64> {
    let near = 1e-9 * (held.max() - held.min());
    let (knots, degree) = (kv.knots(), kv.degree());
    let inside = knots.get(1..knots.len().saturating_sub(1)).unwrap_or(&[]);
    let mut at = vec![over.min()];
    if held.min() > over.min() {
        at.push(held.min());
    }
    let mut last = held.min();
    for own in inside.windows(degree) {
        let t = own.iter().sum::<f64>() / degree as f64;
        if t > last + near && t < held.max() - near {
            at.push(t);
            last = t;
        }
    }
    at.push(held.max());
    if over.max() > held.max() {
        at.push(over.max());
    }
    at
}

/// Where the net of lines through `points`, over the places `us` and `vs`, stops short of where the
/// lines past `held` come together.
fn stops_at(us: Vec<f64>, vs: Vec<f64>, points: Vec<[f64; 3]>, held: Extent2d) -> Option<Extent2d> {
    let net = Net::new(us.len(), vs.len(), points).ok()?;
    let lines = |at: Vec<f64>| {
        let ends = (at.first().copied()?, at.last().copied()?);
        KnotVector::new(1, [vec![ends.0], at, vec![ends.1]].concat()).ok()
    };
    let through = NurbsSurface::new(lines(us)?, lines(vs)?, net, None).ok()?;
    Some(ruled_short_of_crossing(Arc::new(through), held)?.domain())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::OffsetError;

    /// A quarter of a cone's side, of radius 10 at the height 0 and 5 at the height 10, where `v` is 0
    /// and 1: its tip is at `v = 2`.
    fn cone() -> NurbsSurface<3> {
        cone_from(0.0, 1.0)
    }

    /// The same, both parameters from `from` and `long`.
    fn cone_from(from: f64, long: f64) -> NurbsSurface<3> {
        let knots = |degree, at: Vec<f64>| {
            let at = at.into_iter().map(|t| from + long * t).collect();
            KnotVector::new(degree, at).unwrap()
        };
        let ring = |[x, y]: [f64; 2]| [[x, y, 0.0], [0.5 * x, 0.5 * y, 10.0]];
        let points = [[10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let w = 0.5_f64.sqrt();
        NurbsSurface::new(
            knots(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            knots(1, vec![0.0, 0.0, 1.0, 1.0]),
            Net::new(3, 2, points.into_iter().flat_map(ring).collect()).unwrap(),
            Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
        )
        .unwrap()
    }

    /// Where the net's `v` ends and how far of it is left for the offset by `along`, the cone continued
    /// Ruled by `margin`.
    fn stops(margin: f64, along: f64) -> Option<[f64; 2]> {
        stops_of(&cone(), margin, along)
    }

    /// [`stops`] of the cone `own`.
    fn stops_of(own: &NurbsSurface<3>, margin: f64, along: f64) -> Option<[f64; 2]> {
        let s = Surface::from(own.clone());
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (grown, to, _) =
            scx_surface::extend_ruled_by_margin(&s, own.domain(), margin, budget, &stop);
        let over = clamped(to, &grown).unwrap();
        let along = Length::from_mm(along);
        let (net, left) = short_of_tip(&grown, own, along, over, budget, &stop).unwrap()?;
        let Surface::Nurbs(net) = net else {
            return None;
        };
        assert_eq!(left.y_min(), over.y_min(), "the wide end keeps its run-on");
        assert_eq!(left.x_interval(), over.x_interval(), "so do the sides");
        Some([net.domain().y_max(), left.y_max()])
    }

    /// A thousandth of the way short of the tip, the net of its own and the offset of the offset's: moved
    /// in by 1 the radius is `10 - 5 v - 2 / √5`, none at `v = 1.821_115`; moved out the offset's tip lies
    /// past the net's, and the offset stops a hundredth of the way short of where the net does. A run-on that ends before the tip is left as it is.
    #[test]
    fn a_run_on_stops_before_the_tip_of_the_net_and_of_its_offset() {
        let near = |got: Option<[f64; 2]>, by_hand: [f64; 2]| {
            let got = got.unwrap();
            let off = got.iter().zip(by_hand).map(|(a, b)| (a - b).abs());
            assert!(
                off.fold(0.0, f64::max) < 1e-6,
                "{got:?} by hand {by_hand:?}"
            );
        };
        near(stops(20.0, -1.0), [1.999, 1.820_293]);
        near(stops(20.0, 1.0), [1.999, 1.989_01]);
        assert_eq!(stops(5.0, -1.0), None);
    }

    /// The places don't depend on the parameters the net is written with. (Only a net on 0 to 1 was cut, so of
    /// a loft's equal sides the first was and the second, on 1 to 2, was not.)
    #[test]
    fn a_run_on_stops_at_the_same_places_on_other_parameters() {
        for along in [-1.0, 1.0] {
            let plain = stops(20.0, along).unwrap();
            for (from, long) in [(1.0, 1.0), (-3.0, 0.1), (100.0, 40.0)] {
                let own = cone_from(from, long);
                let got = stops_of(&own, 20.0, along).unwrap();
                for (a, b) in got.iter().zip(plain) {
                    let back = (a - from) / long;
                    assert!((back - b).abs() < 1e-9, "{from} {long} {along}: {back} {b}");
                }
            }
        }
    }

    /// A run-on is cut only for a tip strictly inside its box: one short of it, one that ends at it, where the net
    /// closes, and one whose lines don't all come together there are asked as they are. Far off too.
    #[test]
    fn only_a_run_on_past_its_tip_is_cut() {
        let past = |own: &NurbsSurface<3>, to: f64| {
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let s = Surface::from(own.clone());
            let (grown, _, _) =
                scx_surface::extend_ruled_by_margin(&s, own.domain(), 30.0, budget, &stop);
            let Surface::Nurbs(net) = &grown else {
                panic!("a net");
            };
            assert!(net.domain().y_max() > 2.1);
            let d = own.domain();
            let over = Extent2d::from_bounds(d.x_min(), d.y_min(), d.x_max(), to).unwrap();
            past_tip(&grown, own, over, budget, &stop).unwrap()
        };
        let own = cone();
        for to in [1.5, 1.999, 2.0] {
            assert_eq!(past(&own, to), None, "{to}");
        }
        for to in [2.001, 2.1] {
            let cell = past(&own, to).unwrap();
            assert_eq!((cell.y_min(), cell.y_max()), (1.0, to));
        }
        let moved = |by: f64, lift: f64| {
            let mut at = own.points().points().to_vec();
            for p in &mut at {
                p[0] += by;
            }
            at[5][2] += lift;
            let net = Net::new(3, 2, at).unwrap();
            let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| own.knot_vector(a).clone());
            NurbsSurface::new(u, v, net, own.weights().cloned()).unwrap()
        };
        assert!(past(&moved(1e6, 0.0), 2.1).is_some());
        assert_eq!(past(&moved(0.0, 0.1), 2.1), None);
        // lines that pass each other, by twice the lift where the tip was: taken for a tip within a billionth
        // of the legs' length, 5, and no nearer one is told from it
        assert!(past(&moved(0.0, 1e-9), 2.1).is_some());
        assert_eq!(past(&moved(0.0, 1e-7), 2.1), None);
    }

    /// Every grant short of what the two places cost is spent, and a stop is heard; neither is taken for a net
    /// without a place to stop.
    #[test]
    fn the_places_to_stop_are_paid_for_and_hear_the_stop() {
        let own = cone();
        let s = Surface::from(own.clone());
        let (all, stop) = (&mut Budget::unlimited(), Stop::new());
        let (grown, to, _) =
            scx_surface::extend_ruled_by_margin(&s, own.domain(), 20.0, all, &stop);
        let over = clamped(to, &grown).unwrap();
        let ask = |budget: &mut Budget, stop: &Stop| {
            let past = past_tip(&grown, &own, over, budget, stop)?;
            assert!(past.is_some());
            short_of_tip(&grown, &own, Length::from_mm(-1.0), over, budget, stop)
        };
        let mut paid = Budget::unlimited();
        assert!(ask(&mut paid, &stop).unwrap().is_some());
        let Surface::Nurbs(net) = &grown else {
            panic!("a net");
        };
        let points = u64::try_from(net.points().points().len()).unwrap();
        assert!(paid.used() > points, "{} of {points}", paid.used());
        for limit in 0..paid.used() {
            let short = ask(&mut Budget::new(limit), &stop).unwrap_err().halt();
            assert!(
                matches!(short, Some(OffsetError::Exhausted)),
                "{limit}: {short:?}"
            );
        }
        assert!(ask(&mut Budget::new(paid.used()), &stop).unwrap().is_some());
        stop.set();
        let stopped = ask(&mut Budget::unlimited(), &stop).unwrap_err().halt();
        assert!(matches!(stopped, Some(OffsetError::Stopped)), "{stopped:?}");
    }
}
