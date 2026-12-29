// Written for solidcorex. Apache-2.0.
//! Two pieces of net surfaces told apart by a plane between them (row PF7284).
//!
//! The boxes of two pieces may meet although the pieces do not: a long thin strip beside a
//! face, turned across the axes, has a box many times its own size. Along the valley of two
//! spindles nearly all of the tens of thousands of asks left after the bands were such pairs,
//! and each went through the whole crossing search to come back empty.
//!
//! **The proof.** A rational Bézier patch with positive weights lies in the convex hull of its
//! control points, and [`Hull`] holds those as boxes: the weights are checked, the rounding of
//! every cut is in them, and so is the distance of a procedural surface from the net that
//! stands for it. Where the two hulls' ranges along one direction are further apart than the
//! reach, rounded outward, no point of one piece is within the reach of a point of the other.
//! Any direction proves; plain floats choose which one is tried. Where none does, the longer
//! patch is halved and both halves are asked, [`PAIRS`] pairs at most.
//!
//! What is not told apart is asked of the intersector as before.
//!
//! **What it costs.** The patches of a piece are counted before any is made, and pieces with more
//! than [`PAIRS`] pairs between them are left to the intersector for nothing. Each patch made,
//! each read of a net's cut and each pair looked at is paid for first, the stop looked at with it;
//! only a piece's patches made to the last are kept.

use core::cell::OnceCell;
use std::collections::BTreeMap;

use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    interval::Ivl,
    vector3d::Vec3,
};
use scx_surface::{BezierPatch, CutGaps, Hull, Parts, Surface};

use super::{BoxKey, Halt, box_key};

/// The most pairs of patches looked at for one pair of pieces: a bound on the work, not a
/// tolerance.
const PAIRS: usize = 64;

/// One Bézier patch of a piece, its hull and what the choice of a direction reads.
struct Patch {
    net: BezierPatch,
    hull: Hull,
    /// The control points' middles: only what chooses a direction reads them.
    points: Vec<Vec3>,
    centre: Vec3,
    /// How long the patch is along `u` and along `v`, as its corners say.
    long: [f64; 2],
    /// The patch's own directions: its normal, and across each of its sides in its plane.
    ways: Vec<Vec3>,
    halves: OnceCell<Option<Box<[Patch; 2]>>>,
}

impl Patch {
    /// `None` where the patch has no certified hull.
    fn of(patch: BezierPatch) -> Option<Self> {
        let hull = patch.hull()?;
        let points: Vec<Vec3> = (hull.points().iter())
            .map(|p| Vec3::new(p[0].mid(), p[1].mid(), p[2].mid()))
            .collect();
        #[allow(clippy::cast_precision_loss)]
        let centre = points.iter().fold(Vec3::ZERO, |c, p| c + *p) * (1.0 / points.len() as f64);
        let (p, q) = patch.degrees();
        let at = |i: usize, j: usize| points.get(i * (q + 1) + j).copied();
        let corners = [at(0, 0)?, at(p, 0)?, at(p, q)?, at(0, q)?];
        let [a, b, c, d] = corners;
        let long = [
            (b - a).length().max((c - d).length()),
            (d - a).length().max((c - b).length()),
        ];
        let mut ways = Vec::with_capacity(5);
        if let Some(n) = hull.axis() {
            ways.push(n);
            ways.extend([b - a, c - b, d - c, a - d].map(|side| side.cross(n)));
        }
        Some(Self {
            net: patch,
            hull,
            points,
            centre,
            long,
            ways,
            halves: OnceCell::new(),
        })
    }

    fn size(&self) -> f64 {
        let [u, v] = self.long;
        u.max(v)
    }

    fn halves(&self) -> Option<&[Self; 2]> {
        let made = self.halves.get_or_init(|| {
            let [u, v] = self.long;
            let (x, y) = self.net.halves(u >= v);
            Some(Box::new([Self::of(x)?, Self::of(y)?]))
        });
        made.as_deref()
    }

    /// Whether every point of `self` is proved further than `reach` from every point of `o`.
    fn apart(&self, o: &Self, reach: f64) -> bool {
        let mut own = Vec::with_capacity(4);
        if let (Some(&n), Some(&m)) = (self.ways.first(), o.ways.first()) {
            let across = n.cross(m);
            own.extend([across, across.cross(n), across.cross(m)]);
        }
        own.push(o.centre - self.centre);
        // the gap a direction seems to leave, as a length
        let seems = |d: Vec3| {
            let range = |points: &[Vec3]| {
                points
                    .iter()
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                        let x = p.dot(d);
                        [lo.min(x), hi.max(x)]
                    })
            };
            let ([a, b], [c, e]) = (range(&self.points), range(&o.points));
            (c - b).max(a - e) / d.length()
        };
        let best = (self.ways.iter().chain(&o.ways).chain(&own))
            .map(|&d| (d, seems(d)))
            .filter(|(_, gap)| *gap > reach)
            .max_by(|x, y| x.1.total_cmp(&y.1));
        best.is_some_and(|(d, _)| gap(&self.hull, &o.hull, d) > reach)
    }
}

/// A length no pair of points of the two hulls is nearer to each other than, by their ranges along
/// `d`; negative or NaN where the ranges tell nothing.
fn gap(a: &Hull, b: &Hull, d: Vec3) -> f64 {
    let (x, y) = (a.range_along(d), b.range_along(d));
    let between = (Ivl::from(y.lo) - Ivl::from(x.hi))
        .lo
        .max((Ivl::from(x.lo) - Ivl::from(y.hi)).lo);
    let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
    let long = (dx * dx + dy * dy + dz * dz).sqrt();
    if between > 0.0 && long.hi.is_finite() {
        (Ivl::from(between) / Ivl::from(long.hi)).lo
    } else {
        -1.0
    }
}

/// The patches of one pair of faces' pieces, each made once however many asks it is in.
#[derive(Default)]
pub(super) struct Pieces {
    sides: [Side; 2],
}

/// The patches of one face's pieces.
#[derive(Default)]
struct Side {
    /// `None` for a piece with no certified hulls.
    kept: BTreeMap<BoxKey, Option<Vec<Patch>>>,
    gaps: CutGaps,
}

/// `units` of `budget` charged and `stop` looked at.
fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(units).map_err(|_| Halt::Exhausted)
}

impl Side {
    /// How many patches `s` has over `uv`, and their parts where they are not made yet; `None`
    /// where they are more than [`PAIRS`] or have no certified hulls.
    fn counted<'s>(&self, s: &'s Surface, uv: Extent2d) -> Option<(usize, Option<Parts<'s>>)> {
        if let Some(made) = self.kept.get(&box_key(uv)) {
            return Some((made.as_ref()?.len(), None));
        }
        let parts = s.bezier_parts_over(&uv, PAIRS)?;
        Some((parts.len(), Some(parts)))
    }

    /// The patches over `uv`, made of `parts` where they are not kept.
    fn made(
        &mut self,
        uv: Extent2d,
        parts: Option<Parts<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<&[Patch]>, Halt> {
        let key = box_key(uv);
        if let Some(parts) = parts {
            let made = parts.made(&mut self.gaps, |units| pay(units, budget, stop), Patch::of)?;
            self.kept.insert(key, made);
        }
        Ok(self.kept.get(&key).and_then(Option::as_deref))
    }
}

impl Pieces {
    /// Whether every point of `surfaces[0]` over `boxes[0]` is proved further than `reach` from
    /// every point of `surfaces[1]` over `boxes[1]`. `false` proves nothing.
    pub(super) fn apart(
        &mut self,
        surfaces: [&Surface; 2],
        boxes: [Extent2d; 2],
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        // Only nets have hulls.
        let net = |s: &Surface| matches!(s, Surface::Nurbs(_) | Surface::Procedural(_));
        if !surfaces.into_iter().all(net) {
            return Ok(false);
        }
        stop.check().map_err(|_| Halt::Cancelled)?;
        let ([sa, sb], [ea, eb], [first, second]) = (surfaces, boxes, &mut self.sides);
        let (Some((na, a)), Some((nb, b))) = (first.counted(sa, ea), second.counted(sb, eb)) else {
            return Ok(false);
        };
        if na.saturating_mul(nb) > PAIRS {
            return Ok(false);
        }
        let Some(a) = first.made(ea, a, budget, stop)? else {
            return Ok(false);
        };
        let Some(b) = second.made(eb, b, budget, stop)? else {
            return Ok(false);
        };
        let mut todo: Vec<(&Patch, &Patch)> = Vec::new();
        for x in a {
            todo.extend(b.iter().map(|y| (x, y)));
        }
        let mut left = PAIRS;
        while let Some((x, y)) = todo.pop() {
            if left == 0 {
                return Ok(false);
            }
            pay(1, budget, stop)?;
            left -= 1;
            if x.apart(y, reach) {
                continue;
            }
            // more waiting than may still be looked at: they are not all told apart
            if todo.len() + 2 > left {
                return Ok(false);
            }
            let first = x.size() >= y.size();
            let Some([p, q]) = (if first { x } else { y }).halves() else {
                return Ok(false);
            };
            todo.extend(if first {
                [(p, y), (q, y)]
            } else {
                [(x, p), (x, q)]
            });
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Torus;

    use super::*;

    const REACH: f64 = 1e-5;

    /// A net of one patch, 2 x 2, its rows of three points along `u`, and the middle weight.
    fn net(rows: [[[f64; 3]; 3]; 3], weight: f64) -> Surface {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = Net::new(3, 3, rows.concat()).unwrap();
        let mut w = vec![1.0; 9];
        w[4] = weight;
        let weights = Net::new(3, 3, w).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), points, Some(weights)).unwrap(),
        ))
    }

    /// A strip 0.1 wide along the diagonal of the square of side 10 in `z = 0`, moved `off` across
    /// itself in the plane, its middle row `bulge` high.
    fn strip(off: f64, bulge: f64, weight: f64) -> Surface {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        net(
            [0.0, 5.0, 10.0].map(|t| {
                [0.0, 0.05, 0.1].map(|w| {
                    let across = (off + w) * h;
                    let z = if t == 5.0 { bulge } else { 0.0 };
                    [t - across, t + across, z]
                })
            }),
            weight,
        )
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    fn ask(a: &Surface, b: &Surface, budget: &mut Budget) -> Result<bool, Halt> {
        let stop = Stop::new();
        Pieces::default().apart([a, b], [whole(); 2], REACH, budget, &stop)
    }

    #[test]
    fn strips_whose_boxes_meet_are_told_apart_past_the_reach_and_not_within_it() {
        let a = strip(0.0, 0.0, 1.0);
        for (gap, parted) in [
            (1.0, true),
            (1.01 * REACH, true),
            (0.99 * REACH, false),
            (0.0, false),
            (-0.05, false),
        ] {
            let b = strip(0.1 + gap, 0.0, 1.0);
            for (x, y) in [(&a, &b), (&b, &a)] {
                let boxes = [x, y].map(|s| s.box_over(whole()));
                assert!(!super::super::boxes_apart(boxes[0], boxes[1], REACH));
                let got = ask(x, y, &mut Budget::unlimited());
                assert!(matches!(got, Ok(p) if p == parted), "{gap}: {got:?}");
            }
        }
    }

    #[test]
    fn a_bent_pair_no_plane_parts_whole_is_told_apart_in_halves() {
        // two arches of one shape, one over the other by less than the arch is high
        let (a, b) = (strip(0.0, 4.0, 1.0), {
            let h = core::f64::consts::FRAC_1_SQRT_2;
            net(
                [0.0, 5.0, 10.0].map(|t| {
                    [0.0, 0.05, 0.1].map(|w| {
                        let z = if t == 5.0 { 4.3 } else { 0.3 };
                        [t - w * h, t + w * h, z]
                    })
                }),
                1.0,
            )
        });
        let mut budget = Budget::unlimited();
        let got = ask(&a, &b, &mut budget);
        assert!(matches!(got, Ok(true)), "{got:?}");
        assert!(
            (3..=PAIRS as u64).contains(&budget.used()),
            "{}",
            budget.used()
        );
    }

    #[test]
    fn a_net_with_no_hull_is_told_from_nothing() {
        // a box past the net's domain (a net with a weight that is not positive is never made)
        let a = strip(0.0, 0.0, 1.0);
        let far = strip(5.0, 0.0, 1.0);
        let past = Extent2d::from_bounds(0.5, 0.0, 1.5, 1.0).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut pieces = Pieces::default();
        let got = pieces.apart([&a, &far], [past, whole()], REACH, &mut budget, &stop);
        assert!(matches!(got, Ok(false)), "{got:?}");
    }

    /// A closed net's box over its cut, or whole periods from its own copy, is read where it lies: a
    /// sheet clear of the tube there is told apart, one that crosses it there never is.
    #[test]
    fn a_box_over_the_cut_or_on_another_copy_is_told_from_what_is_there() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let (r, tube) = (Length::from_mm(3.0), Length::from_mm(1.0));
        let ring = Torus::new(frame, r, tube, Sense::Forward).unwrap();
        let n = Arc::new(ring.to_nurbs(&whole()).unwrap()).with_smooth_periods();
        let ends = [ParamAxis::U, ParamAxis::V].map(|x| n.knot_vector(x).ends());
        let ring = Surface::Nurbs(n);
        // the ring over a twentieth of a turn about `turns` from its start, all round the tube
        let part = |turns: f64| {
            let [(a, b), (c, d)] = ends;
            let at = |t: f64| a + (b - a) * t;
            Extent2d::from_bounds(at(turns - 0.025), c, at(turns + 0.025), d).unwrap()
        };
        let sheet = |x: f64| {
            net(
                [-1.0, 0.0, 1.0].map(|y| [-1.0, 0.0, 1.0].map(|z| [x, y, z])),
                1.0,
            )
        };
        let stop = Stop::new();
        for (turns, side) in [
            (0.0, 1.0),
            (-1.0, 1.0),
            (3.0, 1.0),
            (0.5, -1.0),
            (-0.5, -1.0),
        ] {
            let uv = part(turns);
            // the ring's outermost points lie at 4 on that side
            for (x, parted) in [(4.5, true), (3.9, false), (-3.9, true)] {
                let b = sheet(x * side);
                let mut budget = Budget::unlimited();
                let got =
                    Pieces::default().apart([&ring, &b], [uv, whole()], REACH, &mut budget, &stop);
                assert!(matches!(got, Ok(p) if p == parted), "{turns} {x}: {got:?}");
            }
        }
    }

    #[test]
    fn a_crossing_pair_ends_at_the_cap_and_a_spent_budget_or_a_stop_as_itself() {
        let a = strip(0.0, 0.0, 1.0);
        let across = net(
            [0.0, 5.0, 10.0].map(|t| [-1.0, 0.0, 1.0].map(|z| [t, 10.0 - t, z])),
            1.0,
        );
        let mut budget = Budget::unlimited();
        let got = ask(&a, &across, &mut budget);
        assert!(matches!(got, Ok(false)), "{got:?}");
        assert!((2..=PAIRS as u64).contains(&budget.used()));
        // two patches made, one pair looked at
        let got = ask(&a, &across, &mut Budget::new(3));
        assert!(matches!(got, Err(Halt::Exhausted)), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let got = Pieces::default().apart([&a, &across], [whole(); 2], REACH, &mut budget, &stop);
        assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
    }

    /// A net of `spans` flat spans along `u`, the points `row` as `(x, z)`, drawn along `y` from
    /// 10000 to 10001.
    fn drawn(row: &[[f64; 2]]) -> NurbsSurface<3> {
        let n = row.len();
        #[allow(clippy::cast_precision_loss)]
        let at: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
        drawn_at(&at, row)
    }

    /// [`drawn`] with the points of `row` at the parameters `at`.
    fn drawn_at(at: &[f64], row: &[[f64; 2]]) -> NurbsSurface<3> {
        let n = row.len();
        let u: Vec<f64> = (at.first().into_iter().chain(at).chain(at.last()))
            .copied()
            .collect();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = row
            .iter()
            .flat_map(|&[x, z]| [[x, 1e4, z], [x, 10001.0, z]]);
        let points = Net::new(n, 2, points.collect()).unwrap();
        NurbsSurface::new(KnotVector::new(1, u).unwrap(), v, points, None).unwrap()
    }

    fn wall(x: f64) -> Surface {
        Surface::Nurbs(Arc::new(drawn(&[[x, -1.0], [x, 1.0]])))
    }

    /// A closed net whose two sides are 5e-6 apart at the cut, and a wall 6e-6 from the side the
    /// point on the cut is read from: within the reach on the net's own copy as on the next, from
    /// both ends of it, and told apart further off.
    #[test]
    fn a_wall_within_the_reach_of_a_cuts_other_side_is_not_told_apart() {
        let far = 5e-6;
        let ring = |rows: [[f64; 2]; 5], axis| {
            let n = drawn(&rows);
            let n = if axis == ParamAxis::U { n } else { n.swapped() };
            Surface::Nurbs(Arc::new(n.with_stated_period(axis).unwrap()))
        };
        let rows = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [far, 0.0]];
        let mut back = rows;
        back.reverse();
        let stop = Stop::new();
        for axis in [ParamAxis::U, ParamAxis::V] {
            // the quarter whose own row is the one 5e-6 off: the last, or the first reversed
            for (rows, from) in [(rows, 0.75), (back, 0.0)] {
                let a = ring(rows, axis);
                for turn in [0.0, 1.0, -1.0] {
                    let (lo, hi) = (from + turn, from + turn + 0.25);
                    let uv = match axis {
                        ParamAxis::U => Extent2d::from_bounds(lo, 0.0, hi, 1.0),
                        ParamAxis::V => Extent2d::from_bounds(0.0, lo, 1.0, hi),
                    }
                    .unwrap();
                    for (x, parted) in [(-6e-6, false), (-1.6e-5, true)] {
                        let b = wall(x);
                        for ([s, t], [e, f]) in
                            [([&a, &b], [uv, whole()]), ([&b, &a], [whole(), uv])]
                        {
                            let mut budget = Budget::unlimited();
                            let got =
                                Pieces::default().apart([s, t], [e, f], REACH, &mut budget, &stop);
                            assert!(
                                matches!(got, Ok(p) if p == parted),
                                "{axis:?} {lo} {x}: {got:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// A point whole periods away is read where the rounding of its move home puts it, on a short
    /// span as much as the whole of it off: a wall within the reach of the point so read is not told
    /// apart, and one is told apart where the move does not round, however short the span.
    #[test]
    fn a_wall_beside_a_point_read_past_a_short_span_is_not_told_apart() {
        let square = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
        let (least, small) = (f64::EPSILON, f64::EPSILON.sqrt());
        let far = 1_073_741_824.0; // 2^30 periods
        // the short span's length, the periods, and the x the end of the box is read at
        let cases = [
            (least, 0.0, 1.0),
            (small, 0.0, 1.0),
            (small, 2.0, 1.0),
            (least, 2.0, 0.0),
            (least, far, 0.0),
            (small, far, 0.0),
        ];
        let stop = Stop::new();
        for (a, k, x) in cases {
            // the short span last, and the same net backward with it first
            let ends = [a, 0.25, 0.5, 1.0, 1.0 + a];
            let mut back = ends.map(|t| -t);
            back.reverse();
            for (at, uv) in [
                (ends, [k + 0.75, k + 1.0]),
                (back, [-(k + 1.0), -(k + 0.75)]),
            ] {
                let forward = at == ends;
                let end = if forward { uv[1] } else { uv[0] };
                for axis in [ParamAxis::U, ParamAxis::V] {
                    let n = drawn_at(&at, &square);
                    let n = if axis == ParamAxis::U { n } else { n.swapped() };
                    let ring = Surface::Nurbs(Arc::new(n.with_stated_period(axis).unwrap()));
                    let (over, p) = match axis {
                        ParamAxis::U => (
                            Extent2d::from_bounds(uv[0], 0.0, uv[1], 1.0),
                            Point2::new(end, 0.5),
                        ),
                        ParamAxis::V => (
                            Extent2d::from_bounds(0.0, uv[0], 1.0, uv[1]),
                            Point2::new(0.5, end),
                        ),
                    };
                    let (over, read) = (over.unwrap(), ring.point(p));
                    assert!(!forward || read == Point3::new(x, 10000.5, 0.0), "{read:?}");
                    for off in [-6e-6, -1.6e-5] {
                        let near = (read.x - off).abs() <= REACH;
                        let b = wall(off);
                        for ([s, t], [e, f]) in [
                            ([&ring, &b], [over, whole()]),
                            ([&b, &ring], [whole(), over]),
                        ] {
                            let mut budget = Budget::unlimited();
                            let got =
                                Pieces::default().apart([s, t], [e, f], REACH, &mut budget, &stop);
                            let parted = got.unwrap_or_else(|e| panic!("{e:?}"));
                            // backward the move may be exact and is not told from one that rounds
                            let right = if forward || near {
                                parted != near
                            } else {
                                true
                            };
                            assert!(right, "{a} {k} {axis:?} {forward} {off}: {parted}");
                        }
                    }
                }
            }
        }
    }

    /// The rows of a cut are paid for as they are read: a grant that ends inside them ends the ask
    /// there, however long they are, and nothing of them is kept.
    #[test]
    fn a_grant_that_ends_inside_a_cuts_rows_ends_the_ask_there() {
        let (long, square) = (
            1000_u32,
            [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]],
        );
        let points = square
            .iter()
            .flat_map(|&[x, z]| (0..long).map(move |j| [x, f64::from(j), z]))
            .collect();
        let ends = |n: u32| {
            let last = f64::from(n - 1);
            let mut knots = vec![0.0];
            knots.extend((0..n).map(|j| f64::from(j) / last));
            knots.push(1.0);
            KnotVector::new(1, knots).unwrap()
        };
        let net = Net::new(5, long as usize, points).unwrap();
        let weights = Net::new(5, long as usize, vec![2.0; 5 * long as usize]).unwrap();
        for weights in [None, Some(weights)] {
            let n = NurbsSurface::new(ends(5), ends(long), net.clone(), weights).unwrap();
            let ring = Surface::Nurbs(Arc::new(n.with_period(ParamAxis::U).unwrap()));
            let uv = Extent2d::from_bounds(0.75, 0.0, 1.0, 0.0005).unwrap();
            let (b, stop) = (wall(-1.0), Stop::new());
            let mut pieces = Pieces::default();
            let mut budget = Budget::new(3);
            let got = pieces.apart([&ring, &b], [uv, whole()], REACH, &mut budget, &stop);
            assert!(matches!(got, Err(Halt::Exhausted)), "{got:?}");
            assert_eq!(budget.used(), 4);
            // from the start again: sixteen blocks of the rows, a patch each and the one pair
            let mut budget = Budget::unlimited();
            let got = pieces.apart([&ring, &b], [uv, whole()], REACH, &mut budget, &stop);
            assert!(matches!(got, Ok(true)), "{got:?}");
            assert_eq!(budget.used(), 19);
        }
    }

    /// Patches are counted before one is made and paid for one by one: past the limit nothing is
    /// made or paid, and an ask that ends early keeps no part of a list.
    #[test]
    fn patches_are_counted_first_and_only_whole_lists_are_kept() {
        let long = |spans: u32| {
            let row: Vec<[f64; 2]> = (0..=spans).map(|i| [f64::from(i), 0.0]).collect();
            Surface::Nurbs(Arc::new(drawn(&row)))
        };
        let (one, stop) = (wall(-1.0), Stop::new());
        for spans in [65, 512, 2048] {
            let (mut pieces, mut budget) = (Pieces::default(), Budget::new(0));
            let s = long(spans);
            let got = pieces.apart([&s, &one], [whole(); 2], REACH, &mut budget, &stop);
            assert!(matches!(got, Ok(false)), "{spans}: {got:?}");
            assert_eq!(budget.used(), 0);
            assert!(pieces.sides.iter().all(|s| s.kept.is_empty()));
        }
        let eight = long(8);
        for (units, whole_lists) in [(0, [0, 0]), (7, [0, 0]), (8, [1, 0]), (9, [1, 1])] {
            let (mut pieces, mut budget) = (Pieces::default(), Budget::new(units));
            let got = pieces.apart([&eight, &one], [whole(); 2], REACH, &mut budget, &stop);
            assert!(matches!(got, Err(Halt::Exhausted)), "{units}: {got:?}");
            assert_eq!([0, 1].map(|i| pieces.sides[i].kept.len()), whole_lists);
            // what was kept is not paid for again
            let mut more = Budget::unlimited();
            let got = pieces.apart([&eight, &one], [whole(); 2], REACH, &mut more, &stop);
            assert!(matches!(got, Ok(true)), "{got:?}");
            let kept = [8, 1].iter().zip(whole_lists).map(|(n, k)| n * k as u64);
            assert_eq!(more.used() + kept.sum::<u64>(), 17);
        }
        stop.set();
        for spans in [8, 65, 2048] {
            let mut pieces = Pieces::default();
            let mut budget = Budget::unlimited();
            let s = long(spans);
            let got = pieces.apart([&s, &one], [whole(); 2], REACH, &mut budget, &stop);
            assert!(matches!(got, Err(Halt::Cancelled)), "{spans}: {got:?}");
            assert!(pieces.sides.iter().all(|s| s.kept.is_empty()) && budget.used() == 0);
        }
    }
}
