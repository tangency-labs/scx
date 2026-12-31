// Written for solidcorex. Apache-2.0.
//! The plane the walk round a vertex on a crease of its face is seen in (PF12978).
//!
//! A net may bend sharply along one of its own lines: where it closes on itself (the wall of an
//! outline drawn as one spline from a corner back to it) or at a knot repeated to its degree. The
//! two sides have a normal each there. Seen along the one side's, the other side folds back over it
//! as soon as they part by a quarter turn or more, and the half-edges on it come out in the wrong
//! order. Seen along the middle of the two, either side leans by half the angle between them, less
//! than a quarter turn, so the face is seen one to one and its half-edges in their own order,
//! however sharp the crease.
//!
//! The crease is the one at the vertex's own foot in the chart. Another part of the net may pass
//! the same place in space (a wall that comes back to the resolution of itself): its lines are not
//! asked. Nor does a net go on past its end where the other end is not there: far out one is told closed
//! by the rounding of its coordinates though its ends stand apart by more than the resolution, so both ends'
//! places are read at the vertex. So the lines are found by walking the knots from the foot, either way along either
//! parameter, as far as the surface stays at the vertex, on past the end of a net that closes.
//! Where more than one crease is met so, or a line is as near as that but the way to it is not
//! shown to be short, no one crease is the vertex's, and the order in uv holds.

use scx_num::extent2d::Extent2d;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::TIE;
use crate::error::BooleanError;

/// A line the surface may bend sharply across: its place in the chart on either side, and the side.
type Line = [(f64, Approach); 2];

/// How a face is seen from a vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Seen {
    /// No crease passes the vertex: its one normal holds.
    Smooth,
    /// Along this, which every side of the crease faces.
    Along(Vec3),
    /// No direction is known to face every side: they lie back to back, one has no normal, or
    /// which sides are the vertex's is not told.
    Untold,
}

/// How a net goes on past its ends along a parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Cut {
    Open,
    Smooth,
    Creased,
}

/// The creases met from a foot along one parameter.
#[derive(Debug, Default)]
struct Met {
    /// Knots the surface stays at the vertex on the way to; the cut of a closed net by its upper end.
    lines: Vec<f64>,
    /// Knots at the vertex with a way there not shown to be short.
    doubtful: Vec<f64>,
}

/// The creases of one net, as the vertices of a face ask for them.
#[derive(Debug)]
pub(super) struct Creases<'a> {
    surface: &'a Surface,
    net: Option<&'a NurbsSurface<3>>,
    /// How it goes on past its ends along u and v, read when a vertex first stands at one.
    cuts: [Option<Cut>; 2],
}

/// A vertex: its place, its foot's, and how far from it the surface still is at it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stand {
    pub p: Point3,
    pub at: Point2,
    pub zone: f64,
}

impl Stand {
    fn along(&self, axis: ParamAxis) -> f64 {
        match axis {
            ParamAxis::U => self.at.x,
            ParamAxis::V => self.at.y,
        }
    }

    /// The zone and the rounding of two copies of a place here.
    fn reach(&self) -> f64 {
        let size = self.p.x.abs().max(self.p.y.abs()).max(self.p.z.abs());
        self.zone + rounding_of_copies(size).mm()
    }

    /// The foot moved to `k` along `axis`.
    const fn moved(&self, axis: ParamAxis, k: f64) -> Point2 {
        match axis {
            ParamAxis::U => Point2::new(k, self.at.y),
            ParamAxis::V => Point2::new(self.at.x, k),
        }
    }
}

/// The way from the vertex to a knot.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Way {
    /// The knot is off the vertex.
    Off,
    /// The surface stays at the vertex all the way.
    Short,
    /// The knot is at the vertex, the way there not shown to stay at it.
    Unknown,
}

/// Pays for units of work about to be done, and looks at the stop before it.
pub(super) type Pay<'p> = dyn FnMut(u64) -> Result<(), BooleanError> + 'p;

impl<'a> Creases<'a> {
    /// Those of `surface`; nothing is read yet.
    pub(super) fn of(surface: &'a Surface) -> Self {
        Self {
            surface,
            net: surface.exact_net(),
            cuts: [None; 2],
        }
    }

    /// How the net goes on past its ends along `axis`: two readings of its points, once a face.
    fn cut(
        &mut self,
        net: &NurbsSurface<3>,
        axis: ParamAxis,
        pay: &mut Pay<'_>,
    ) -> Result<Cut, BooleanError> {
        let [u, v] = &mut self.cuts;
        let slot = match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        };
        if let Some(known) = *slot {
            return Ok(known);
        }
        let all = net.points().points().len() as u64;
        pay(all)?;
        let read = if net.closes(axis) {
            pay(all)?;
            if net.closes_smoothly(axis) {
                Cut::Smooth
            } else {
                Cut::Creased
            }
        } else {
            Cut::Open
        };
        *slot = Some(read);
        Ok(read)
    }

    /// The way along `axis` from `from`, at the vertex, to the next knot `k`.
    fn way(
        &self,
        of: &Stand,
        axis: ParamAxis,
        [from, k]: [f64; 2],
        pay: &mut Pay<'_>,
    ) -> Result<Way, BooleanError> {
        pay(1)?;
        let there = of.moved(axis, k);
        let off = (self.surface.point(there) - of.p).length();
        if off.is_nan() || off > of.zone {
            return Ok(Way::Off);
        }
        // How long it is at most: the fastest the surface goes on it, times its length in uv.
        let [a, b] = [of.moved(axis, from), there];
        let Some(over) =
            Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
        else {
            return Ok(Way::Unknown);
        };
        pay(self.surface.partials_units(over))?;
        let longest = self.surface.partials_over(over).map(|(su, sv)| {
            let s = match axis {
                ParamAxis::U => su,
                ParamAxis::V => sv,
            };
            Vec3::new(s.x.mag(), s.y.mag(), s.z.mag()).length() * (k - from).abs()
        });
        Ok(if longest.is_some_and(|l| l <= 2.0 * of.zone) {
            Way::Short
        } else {
            Way::Unknown
        })
    }

    /// The way across the cut of a net that closes along `axis`, beside the vertex: [`Way::Off`] where its two
    /// ends stand apart there by more than the vertex reaches, [`Way::Unknown`] where they do not but either is
    /// off the vertex, or has no place.
    fn across(
        net: &NurbsSurface<3>,
        of: &Stand,
        axis: ParamAxis,
        pay: &mut Pay<'_>,
    ) -> Result<Way, BooleanError> {
        let (lo, hi) = net.knot_vector(axis).ends();
        let mut place = |k: f64, side: Approach| -> Result<Option<Point3>, BooleanError> {
            pay(1)?;
            let at = of.moved(axis, k);
            let sides = match axis {
                ParamAxis::U => [side, Approach::Above],
                ParamAxis::V => [Approach::Above, side],
            };
            Ok(net.point([at.x, at.y], sides).ok().map(Point3::from_array))
        };
        let ends = (place(lo, Approach::Above)?, place(hi, Approach::Below)?);
        let (Some(a), Some(b)) = ends else {
            return Ok(Way::Unknown);
        };
        let reach = of.reach();
        Ok(if a.distance(b) > reach {
            Way::Off
        } else if a.distance(of.p) <= reach && b.distance(of.p) <= reach {
            Way::Short
        } else {
            Way::Unknown
        })
    }

    /// Adds to `met` the creases met from the foot along `axis`, towards the greater parameters
    /// where `up`, till the surface leaves the vertex, the net ends or the way is round.
    // perf: added work (PF12978): four of these a vertex of a traced face on a net, each one
    // point of the surface unless a knot is at the vertex.
    fn walk(
        &mut self,
        net: &NurbsSurface<3>,
        of: &Stand,
        (axis, up): (ParamAxis, bool),
        met: &mut Met,
        pay: &mut Pay<'_>,
    ) -> Result<(), BooleanError> {
        let knots = net.knot_vector(axis);
        let (lo, hi) = knots.ends();
        let mut own = of.along(axis);
        if !(lo <= own && own <= hi) && self.cut(net, axis, pay)? != Cut::Open {
            own = lo + (own - lo).rem_euclid(hi - lo);
        }
        let (near, far) = if up { (lo, hi) } else { (hi, lo) };
        // Whether the whole way so far is shown to stay at the vertex.
        let mut sure = true;
        for round in [false, true] {
            let start = if round { near } else { own };
            let mut from = start;
            let mut next: Box<dyn Iterator<Item = (f64, usize)> + '_> = if up {
                Box::new(knots.breakpoints_from(start))
            } else {
                Box::new(knots.breakpoints_down_from(start))
            };
            loop {
                pay(1)?;
                let Some((k, times)) = next.next() else {
                    return Ok(());
                };
                if round && k == start {
                    continue;
                }
                if round && (if up { k >= own } else { k <= own }) {
                    return Ok(());
                }
                let way = if k == from {
                    Way::Short
                } else {
                    self.way(of, axis, [from, k], pay)?
                };
                if way == Way::Off {
                    return Ok(());
                }
                sure &= way == Way::Short;
                from = k;
                let end = k == lo || k == hi;
                let mut cut = if end {
                    self.cut(net, axis, pay)?
                } else {
                    Cut::Smooth
                };
                if end && cut != Cut::Open {
                    match Self::across(net, of, axis, pay)? {
                        Way::Off => cut = Cut::Open,
                        Way::Unknown => sure = false,
                        Way::Short => {}
                    }
                }
                if (end && cut == Cut::Creased) || (!end && times >= knots.degree()) {
                    let line = if end { hi } else { k };
                    if sure {
                        met.lines.push(line);
                    } else {
                        met.doubtful.push(line);
                    }
                }
                if k == far && cut == Cut::Open {
                    return Ok(());
                }
                if k == far {
                    break;
                }
            }
        }
        Ok(())
    }

    /// Whether a crease that runs across the cut along `axis` is at the vertex, from either of the net's ends
    /// there. The two ends may part along it, so the sides about where they cross are not told.
    fn crossed(
        &mut self,
        net: &NurbsSurface<3>,
        of: &Stand,
        axis: ParamAxis,
        pay: &mut Pay<'_>,
    ) -> Result<bool, BooleanError> {
        let (lo, hi) = net.knot_vector(axis).ends();
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        for end in [lo, hi] {
            let at = of.moved(axis, end);
            let mut met = Met::default();
            for up in [true, false] {
                self.walk(net, &Stand { at, ..*of }, (other, up), &mut met, pay)?;
            }
            if !(met.lines.is_empty() && met.doubtful.is_empty()) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// How the face is seen from the vertex `of`.
    pub(super) fn seen(&mut self, of: &Stand, pay: &mut Pay<'_>) -> Result<Seen, BooleanError> {
        let Some(net) = self.net else {
            return Ok(Seen::Smooth);
        };
        // Whether more than one crease, or none for certain, is the vertex's.
        let mut several = false;
        let mut sides: [Vec<(f64, Approach)>; 2] = [Vec::new(), Vec::new()];
        for (axis, sides) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut sides) {
            let mut met = Met::default();
            for up in [true, false] {
                self.walk(net, of, (axis, up), &mut met, pay)?;
            }
            // A line met either way is one, and one shown to be near is not in doubt.
            let Met {
                mut lines,
                doubtful,
            } = met;
            lines.sort_by(f64::total_cmp);
            lines.dedup();
            pay((lines.len() + doubtful.len()) as u64)?;
            let known = lines.len();
            for k in doubtful {
                let shown = lines.get(..known).unwrap_or_default();
                if shown.binary_search_by(|x| x.total_cmp(&k)).is_err() {
                    several = true;
                    lines.push(k);
                }
            }
            several |= lines.len() > 1;
            let (lo, hi) = net.knot_vector(axis).ends();
            if lines.contains(&hi) && self.crossed(net, of, axis, pay)? {
                return Ok(Seen::Untold);
            }
            sides.extend(lines.iter().flat_map(|&k| -> Line {
                [
                    (if k == hi { lo } else { k }, Approach::Above),
                    (k, Approach::Below),
                ]
            }));
        }
        if sides.iter().all(Vec::is_empty) {
            return Ok(Seen::Smooth);
        }
        for (axis, sides) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut sides) {
            if sides.is_empty() {
                sides.push((of.along(axis), Approach::Above));
            }
        }
        let [us, vs] = &sides;
        // The sides' normals, and the box they lie in: they agree whatever their order.
        let mut normals: Vec<Vec3> = Vec::new();
        let (mut least, mut most) = (Vec3::ZERO, Vec3::ZERO);
        let mut sum = Vec3::ZERO;
        for &(u, su) in us {
            for &(v, sv) in vs {
                // Each line was met from the foot, and where two cross is another place.
                pay(1)?;
                let there = net.point([u, v], [su, sv]).ok().map(Point3::from_array);
                if !there.is_some_and(|q| q.distance(of.p) <= of.reach()) {
                    return Ok(Seen::Untold);
                }
                pay(1)?;
                let Some(n) = self.surface.normal(Point2::new(u, v), [su, sv]) else {
                    return Ok(Seen::Untold);
                };
                let n = n.as_vec();
                if normals.is_empty() {
                    (least, most) = (n, n);
                }
                least = Vec3::new(least.x.min(n.x), least.y.min(n.y), least.z.min(n.z));
                most = Vec3::new(most.x.max(n.x), most.y.max(n.y), most.z.max(n.z));
                sum += n;
                normals.push(n);
                if several && (most - least).length() > TIE {
                    return Ok(Seen::Untold);
                }
            }
        }
        if (most - least).length() <= TIE {
            return Ok(Seen::Smooth);
        }
        Ok(match sum.normalized().map(UnitVec3::as_vec) {
            Some(m) if normals.iter().all(|n| n.dot(m) > TIE) => Seen::Along(m),
            _ => Seen::Untold,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    const ZONE: f64 = 1e-5;

    /// The wall of height 1 over the polyline through `at`, one knot at each point.
    fn wall(at: &[[f64; 2]]) -> Surface {
        let last = at.len() - 1;
        let mut knots = vec![0.0];
        knots.extend((0..=last).map(|i| f64::from(u32::try_from(i).unwrap())));
        knots.push(*knots.last().unwrap());
        let points = at.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
        let net = Net::new(at.len(), 2, points.collect()).unwrap();
        let u = KnotVector::new(1, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The polyline the other way.
    fn back(at: &[[f64; 2]]) -> Vec<[f64; 2]> {
        at.iter().rev().copied().collect()
    }

    fn stand(s: &Surface, u: f64) -> Stand {
        let at = Point2::new(u, 0.5);
        let p = s.point(at);
        Stand { p, at, zone: ZONE }
    }

    fn paid(s: &Surface, us: &[f64], budget: &mut Budget) -> Result<Vec<Seen>, BooleanError> {
        stopped_at(s, us, budget, u64::MAX)
    }

    /// As [`paid`], the stop set once `at` units are used.
    fn stopped_at(
        s: &Surface,
        us: &[f64],
        budget: &mut Budget,
        at: u64,
    ) -> Result<Vec<Seen>, BooleanError> {
        let (mut creases, stop) = (Creases::of(s), Stop::new());
        let mut pay = |units: u64| -> Result<(), BooleanError> {
            if budget.used() >= at {
                stop.set();
            }
            stop.check()?;
            Ok(budget.charge(units)?)
        };
        us.iter()
            .map(|&u| creases.seen(&stand(s, u), &mut pay))
            .collect()
    }

    /// How `s` is seen from its point at `u`, half way up.
    fn at(s: &Surface, u: f64) -> Seen {
        paid(s, &[u], &mut Budget::unlimited()).unwrap()[0]
    }

    fn along(s: &Surface, u: f64) -> Vec3 {
        match at(s, u) {
            Seen::Along(n) => n,
            other => panic!("at {u}: {other:?}"),
        }
    }

    fn normal(s: &Surface, u: f64) -> Vec3 {
        let n = s.normal(Point2::new(u, 0.5), [Approach::Above; 2]);
        n.unwrap().as_vec()
    }

    /// A kite's wall, its sharp corner of about 11 degrees at the ends and one of its two blunt ones at
    /// the first knot: from either both sides are faced, at the ends from either end's place.
    #[test]
    fn a_crease_is_seen_from_the_middle_of_its_sides() {
        let kite = wall(&[
            [10.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, -1.0],
            [10.0, 0.0],
        ]);
        for u in [0.0, 4.0, 1e-7, 4.0 - 1e-7] {
            let n = along(&kite, u);
            assert!((n - Vec3::X).length() < 1e-12, "{n:?}");
        }
        let n = along(&kite, 1.0);
        for beside in [0.5, 1.5] {
            assert!(normal(&kite, beside).dot(n) > 0.7);
        }
        assert_eq!(at(&kite, 0.5), Seen::Smooth);
    }

    /// A knot the wall runs straight across is no crease, nor are the ends of an open wall.
    #[test]
    fn a_straight_knot_is_no_crease() {
        let straight = wall(&[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0]]);
        for u in [0.0, 1.0, 2.0] {
            assert_eq!(at(&straight, u), Seen::Smooth);
        }
    }

    /// Two sides on one another have no direction both face.
    #[test]
    fn a_wall_folded_back_on_itself_is_not_seen_along_a_normal() {
        let folded = wall(&[[0.0, 0.0], [1.0, 0.0], [0.0, 0.0]]);
        assert_eq!(at(&folded, 1.0), Seen::Untold);
    }

    /// A wall that comes back to within the resolution of one of its corners, millimetres of wall later:
    /// at either corner its own two sides are faced, whichever way the wall runs, and beside them the
    /// one side. The view took the first corner's sides for both.
    #[test]
    fn a_corner_beside_another_part_of_the_wall_is_seen_along_its_own_sides() {
        for h in [0.99999e-5, 1e-5, 1.00001e-5, 0.0] {
            let line = [
                [0.0, 0.0],
                [1.0, 0.0],
                [1.0, -1.0],
                [2.0, -1.0],
                [2.0, h],
                [1.0, h],
                [1.0, 1.0],
            ];
            for (line, corners) in [(line.to_vec(), [1.0, 5.0]), (back(&line), [5.0, 1.0])] {
                let s = wall(&line);
                for u in corners {
                    let n = along(&s, u);
                    for side in [u - 0.5, u + 0.5] {
                        let d = normal(&s, side).dot(n);
                        assert!((d - 0.5_f64.sqrt()).abs() < 1e-12, "{h} at {u}: {d}");
                    }
                }
                // Two hundredths of a millimetre along the wall from the corner, the other's is as near.
                assert_eq!(at(&s, corners[1] - 2e-5), Seen::Smooth);
            }
        }
    }

    /// A closed wall whose seam stands on a straight side, by a corner nearer than the resolution: from
    /// the seam, from the corner and from between them the corner is seen, across the seam.
    #[test]
    fn a_corner_just_past_a_smooth_seam_is_seen() {
        let line = [
            [0.0, 4e-6],
            [0.0, 5.0],
            [7.0, 5.0],
            [7.0, 0.0],
            [0.0, 0.0],
            [0.0, 4e-6],
        ];
        for (line, us) in [
            (line.to_vec(), [0.0, 5.0, 4.0, 4.5, 1e-7]),
            (back(&line), [0.0, 5.0, 1.0, 0.5, 5.0 - 1e-7]),
        ] {
            let s = wall(&line);
            let middle = (normal(&s, 1.5) + normal(&s, 3.5)).length();
            assert!(middle < 1e-12, "opposite sides");
            let first = along(&s, us[0]);
            for u in us {
                assert!((along(&s, u) - first).length() < 1e-12, "at {u}");
            }
            assert!(first.x.abs() > 0.7 && first.y.abs() > 0.7, "{first:?}");
        }
    }

    /// A wall whose ends stand apart by more than the resolution is open, a hundred metres out too, where the
    /// rounding of its coordinates has it closed: its ends are no crease, from them or beside them. Closed, or
    /// open by less than the resolution, the corner is seen from either end. Where the other end is off the
    /// vertex though the two ends are not apart, it is not told.
    #[test]
    fn the_ends_of_a_wall_a_step_apart_are_no_crease() {
        for far in [0.0, 1e5] {
            let line = |g: f64| {
                [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, g]]
                    .map(|[x, y]| [far + x, y])
            };
            for g in [2e-5, 1.1e-4] {
                for s in [wall(&line(g)), wall(&back(&line(g)))] {
                    for u in [0.0, 3e-6, 4.0 - 3e-6, 4.0] {
                        assert_eq!(at(&s, u), Seen::Smooth, "{far} {g:e} at {u}");
                    }
                }
            }
            for s in [wall(&line(0.0)), wall(&back(&line(0.0)))] {
                for u in [0.0, 3e-6, 4.0 - 3e-6, 4.0] {
                    let n = along(&s, u);
                    for side in [0.5, 3.5] {
                        let d = normal(&s, side).dot(n);
                        assert!((d - 0.5_f64.sqrt()).abs() < 1e-9, "{far} at {u}: {d}");
                    }
                }
            }
        }
        let line = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 9e-6]];
        let near = wall(&line.map(|[x, y]| [1e5 + x, y]));
        for u in [0.0, 4.0] {
            assert!(matches!(at(&near, u), Seen::Along(_)), "at {u}");
        }
        assert_eq!(at(&near, 4.0 - 4e-6), Seen::Untold);
    }

    /// Ends that meet at the vertex and part along a crease that crosses them close by: from either end, and with
    /// the net's parameters changed over, the crossing is not told. The two ends' normals were taken at the
    /// crossing, where they stand 2e-5 apart. Nor is it told on a closed corner, and a
    /// crossing of two inner creases is seen from its middle.
    #[test]
    fn a_seam_a_crease_crosses_beside_the_vertex_is_not_told() {
        let grid = |over: bool, xs: &dyn Fn(usize) -> [[f64; 2]; 5], step: f64| {
            let point = |i: usize, j: usize| {
                let [x, y] = xs(j)[i];
                [1e5 + x, y, step * f64::from(u32::try_from(j).unwrap())]
            };
            let long = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let short = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
            let (net, u, v) = if over {
                let all = (0..3).flat_map(|j| (0..5).map(move |i| point(i, j)));
                (Net::new(3, 5, all.collect()), short, long)
            } else {
                let all = (0..5).flat_map(|i| (0..3).map(move |j| point(i, j)));
                (Net::new(5, 3, all.collect()), long, short)
            };
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(u, v, net.unwrap(), None).unwrap(),
            ))
        };
        let look = |s: &Surface, over: bool, [a, b]: [f64; 2]| {
            let at = if over {
                Point2::new(b, a)
            } else {
                Point2::new(a, b)
            };
            let of = Stand {
                p: s.point(at),
                at,
                zone: ZONE,
            };
            Creases::of(s).seen(&of, &mut |_| Ok(())).unwrap()
        };
        for over in [false, true] {
            for last in [-2e-5, 2e-5] {
                let parting = |j: usize| {
                    let d = [-2e-5, 2e-5, last][j];
                    [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [d, 0.2 * d]]
                };
                let s = grid(over, &parting, 1.6e-5);
                for a in [0.0, 4.0] {
                    assert_eq!(
                        look(&s, over, [a, 0.5]),
                        Seen::Untold,
                        "{over} {last:e} {a}"
                    );
                }
            }
            // A post whose walls bend outwards half way up: at the bend, at the closed corner and an inner one.
            let post = |j: usize| {
                let w = [1.0, 1.0, 1.5][j];
                [[0.0, 0.0], [w, 0.0], [w, w], [0.0, w], [0.0, 0.0]]
            };
            let s = grid(over, &post, 1.0);
            assert_eq!(look(&s, over, [0.0, 1.0]), Seen::Untold);
            assert_eq!(look(&s, over, [4.0, 1.0]), Seen::Untold);
            assert!(matches!(look(&s, over, [4.0, 0.5]), Seen::Along(_)));
            assert!(matches!(look(&s, over, [2.0, 1.0]), Seen::Along(_)));
        }
    }

    /// Two corners with less than the resolution of wall between them: neither is the vertex's alone,
    /// from any place there, and the order in uv holds.
    #[test]
    fn two_corners_at_one_place_are_not_told_apart() {
        let line = [[0.0, 0.0], [3.0, 0.0], [3.0, 5e-6], [0.0, 1.0]];
        for line in [line.to_vec(), back(&line)] {
            let s = wall(&line);
            for u in [1.0, 1.5, 2.0] {
                assert_eq!(at(&s, u), Seen::Untold, "at {u}");
            }
        }
    }

    /// A smooth loop that comes back to its own corner, on one span of its net: half way round the corner is
    /// millimetres of wall away, though both its ends are near a place the loop passes. A foot whose way to
    /// the corner is not shown to be short is not seen from the corner's middle.
    #[test]
    fn a_corner_a_loop_away_is_not_taken_for_the_vertexs() {
        // The cubic x = t (1 - t) (1 - 2 t), y = t (1 - t), closed at the origin.
        let poles = [
            [0.0, 0.0],
            [1.0 / 3.0, 1.0 / 3.0],
            [-1.0 / 3.0, 1.0 / 3.0],
            [0.0, 0.0],
        ];
        let points = poles.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
        let net = Net::new(4, 2, points.collect()).unwrap();
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        // At the corner from either end, and a thousandth of the resolution off it.
        for u in [0.0, 1.0, 1e-8, 1.0 - 1e-8] {
            assert!((along(&s, u).x).abs() < 1e-6, "at {u}");
        }
        // Off it by more than the resolution one normal holds.
        for u in [1e-4, 0.5, 1.0 - 1e-4] {
            assert_eq!(at(&s, u), Seen::Smooth, "at {u}");
        }
        // A resolution as large as the loop: every place is near the corner, and none is told to be at it.
        let mut half = stand(&s, 0.5);
        half.zone = 0.3;
        let seen = Creases::of(&s).seen(&half, &mut |_| Ok(()));
        assert_eq!(seen.unwrap(), Seen::Untold);
    }

    /// A long straight wall: what a vertex pays does not grow with the wall, and a short grant and a stop
    /// come out as themselves.
    #[test]
    fn the_work_at_a_vertex_does_not_grow_with_the_wall() {
        let feet: Vec<f64> = (0..128).map(|i| f64::from(i) * 2.0 + 0.5).collect();
        let used = [256_u32, 1024, 4096].map(|n| {
            let line: Vec<[f64; 2]> = (0..=n).map(|i| [f64::from(i), 0.0]).collect();
            let s = wall(&line);
            let mut budget = Budget::unlimited();
            let seen = paid(&s, &feet, &mut budget).unwrap();
            assert!(seen.iter().all(|&s| s == Seen::Smooth));
            budget.used()
        });
        assert_eq!(used, [128 * 8; 3]);
    }

    /// A stretch of many corners at one place, across the seam: the grant that is just enough gives the
    /// answer, one less is exhausted, and a stop set anywhere on the way is a stop. The work grows with
    /// the corners walked.
    #[test]
    fn a_short_grant_and_a_stop_come_out_of_the_walk() {
        let used = [16_u32, 64].map(|n| {
            let mut line = vec![[1.0, 0.0]];
            line.extend((0..n).map(|i| [f64::from(i) * 1e-8, 0.0]));
            line.extend([[0.0, 2.0], [1.0, 2.0], [1.0, 0.0]]);
            let s = wall(&line);
            let run = |budget: &mut Budget| paid(&s, &[2.0], budget);
            let mut all = Budget::unlimited();
            assert_eq!(run(&mut all).unwrap(), [Seen::Untold]);
            let used = all.used();
            assert_eq!(run(&mut Budget::new(used)).unwrap(), [Seen::Untold]);
            for short in [0, 1, used / 2, used - 1] {
                let e = run(&mut Budget::new(short)).unwrap_err();
                assert!(matches!(e, BooleanError::Exhausted { .. }), "{e:?}");
            }
            for part in [0, used / 2, used - 1] {
                let e = stopped_at(&s, &[2.0], &mut Budget::unlimited(), part).unwrap_err();
                assert!(matches!(e, BooleanError::Cancelled), "{e:?}");
            }
            used
        });
        assert!(used[1] > 3 * used[0] && used[1] < 5 * used[0], "{used:?}");
    }
}
