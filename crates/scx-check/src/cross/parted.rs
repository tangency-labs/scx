// Written for solidcorex. Apache-2.0.
//! Separating trimmed faces by cells. For a shared boundary see [`Joint`].
//! Faces of separate shells can lie apart although their boxes and surfaces meet (row
//! PF6567): a mark's wall crosses the surface of the ring round it inside that ring's hole.

use scx_brep::{CellSides, Face, UvSide};
use scx_num::{
    budget::{Budget, Stop},
    extent2d::Extent2d,
    extent3d::Extent3d,
    interval::Ivl,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_surface::Surface;

use super::{Bound, Halt, box_far, boxes_apart, spend};

/// The most pairs of cells looked at for one pair of faces: a bound on the work, not a
/// tolerance (a ring's wall 0.55 from the ring round it takes a few hundred). With pairs still
/// waiting after it the faces are not proved apart and are asked of the intersector.
pub(super) const PAIRS: usize = 1 << 12;

/// A uv cell of a face that may hold points of it, and its surface's box over the cell.
#[derive(Clone, Copy)]
struct Cell {
    uv: Extent2d,
    image: Extent3d,
}

impl Cell {
    /// `Ok(None)` for a cell with no point of the face; `Err(())` for one not enclosed.
    fn of(s: &Surface, sides: &mut CellSides<'_>, uv: Extent2d) -> Result<Option<Self>, ()> {
        if sides.side_of(uv) == Some(UvSide::Outside) {
            return Ok(None);
        }
        let image = s.box_over(uv).ok_or(())?;
        Ok(Some(Self { uv, image }))
    }

    fn size(&self) -> f64 {
        (self.image.max() - self.image.min()).length()
    }

    /// The cell cut across the parameter it is longer along in space, as three points a side
    /// read it (any cut would do); `None` where it cannot be cut finer.
    fn halves(&self, s: &Surface) -> Option<[Extent2d; 2]> {
        let (lo, hi, m) = (self.uv.min(), self.uv.max(), self.uv.mid());
        let long = |a: Point2, b: Point2| {
            let at = s.point(m);
            (s.point(a) - at).length() + (s.point(b) - at).length()
        };
        let along_u = long(Point2::new(lo.x, m.y), Point2::new(hi.x, m.y));
        let along_v = long(Point2::new(m.x, lo.y), Point2::new(m.x, hi.y));
        if along_u >= along_v {
            (lo.x < m.x && m.x < hi.x).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ])
        } else {
            (lo.y < m.y && m.y < hi.y).then_some(())?;
            Some([
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ])
        }
    }
}

/// Whether a face with the boundary `rim` is the whole of its uv box `window`: every piece of
/// the boundary lies along a side of the box (a full turn's two rims, wherever each is lifted
/// to; a patch's four sides; no rim at all), so nothing in the box is trimmed away. `false`
/// where that is not shown: a hole, a notch, a rim that waves, two lifts that end apart.
pub(super) fn fills(rim: &[Bound<'_>], window: Extent2d) -> bool {
    // The rounding of a box's side, as a part of the box: this only chooses who is asked.
    const ROUNDING: f64 = 1e-9;
    let (lo, hi) = (window.min(), window.max());
    let along = |x: Ivl, lo: f64, hi: f64| {
        let near = ROUNDING * (hi - lo);
        [lo, hi]
            .iter()
            .any(|side| (x.lo - side).abs() <= near && (x.hi - side).abs() <= near)
    };
    rim.iter().all(|b| {
        b.uv.is_some_and(|c| {
            let at = c.enclose_over(b.over.min(), b.over.max());
            along(at.x, lo.x, hi.x) || along(at.y, lo.y, hi.y)
        })
    })
}

/// How much smaller than the reach cells are cut where some are `held`: two faces on opposite
/// sides of a vertex stand twice a ball's radius apart where they leave it, less a cell each.
const HELD_CUTS: f64 = 8.0;

/// Whether faces `a` and `b`, in their uv boxes, are proved further apart than `reach` but
/// inside the balls `held` (centre and radius): every pair of their cells is, or has a cell in a
/// ball, each cell with no point of its face dropped. `false` proves
/// nothing; it is also the answer where more than `pairs` pairs of cells would be looked at.
// perf: at most `pairs` pairs of cells ([`PAIRS`]), each cut enclosing two images and two sides, once on a
// pair of faces of separate shells whose boxes meet and no closed form answers; it takes the
// place of the intersector's ask where it proves the pair.
pub(super) fn parted(
    [a, b]: [Face<'_>; 2],
    [ea, eb]: [Extent2d; 2],
    held: &[(Point3, f64)],
    reach: f64,
    pairs: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let surfaces = [a.surface(), b.surface()];
    let mut sides = [a.cell_sides(), b.cell_sides()];
    let [sides_a, sides_b] = &mut sides;
    let (Ok(first), Ok(second)) = (
        Cell::of(surfaces[0], sides_a, ea),
        Cell::of(surfaces[1], sides_b, eb),
    ) else {
        return Ok(false);
    };
    let (Some(first), Some(second)) = (first, second) else {
        return Ok(true);
    };
    let least = if held.is_empty() {
        reach
    } else {
        reach / HELD_CUTS
    };
    let inside = |c: &Cell| {
        let (lo, hi) = (c.image.min(), c.image.max());
        let image = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)].map(|(lo, hi)| Ivl { lo, hi });
        held.iter().any(|&(at, r)| box_far(at, &image) <= r)
    };
    let mut todo = vec![(first, second)];
    let mut read = 0;
    while let Some((x, y)) = todo.pop() {
        // Every pair looked at counts, those found apart too.
        if read >= pairs {
            return Ok(false);
        }
        spend(budget, stop)?;
        read += 1;
        if boxes_apart(Some(x.image), Some(y.image), reach) || inside(&x) || inside(&y) {
            continue;
        }
        let cut_first = x.size() >= y.size();
        let (cut, s, side) = if cut_first {
            (x, surfaces[0], &mut *sides_a)
        } else {
            (y, surfaces[1], &mut *sides_b)
        };
        // Two cells within the reach of each other, both no longer than it: near enough.
        if cut.size() <= least {
            return Ok(false);
        }
        let Some(halves) = cut.halves(s) else {
            return Ok(false);
        };
        for uv in halves {
            match Cell::of(s, side, uv) {
                Ok(Some(c)) => todo.push(if cut_first { (c, y) } else { (x, c) }),
                Ok(None) => {}
                Err(()) => return Ok(false),
            }
        }
    }
    Ok(true)
}

/// Only ends left open by the corner proof count. One joint serves all asks
/// of the pair, so a short run must not mask a long one at the other end.
#[derive(Default)]
pub(super) struct JointEnds<'a> {
    last: Option<(scx_brep::Edge<'a>, scx_brep::VertexId)>,
    longest: f64,
}

impl<'a> JointEnds<'a> {
    pub(super) fn add(&mut self, edge: scx_brep::Edge<'a>, vertex: scx_brep::VertexId, run: f64) {
        self.last = Some((edge, vertex));
        self.longest = self.longest.max(run);
    }

    pub(super) fn joint(self, faces: [Face<'_>; 2], allowed: f64) -> Option<Joint<'a>> {
        let (edge, vertex) = self.last?;
        if !Joint::fits_run(self.longest, allowed)
            && faces
                .iter()
                .any(|f| matches!(f.surface(), Surface::Torus(_)))
        {
            return None;
        }
        // Keep the same starting point for the projection as before.
        Joint::new(edge, vertex)
    }
}

/// A shared boundary whose band leaves an end run at a collapsed side. A fitted
/// corner can have no proved tangent plane there. The untrimmed surfaces may
/// touch beyond the edge even where the faces themselves are disjoint.
///
/// Along shared edges the check asks for crossings. Every common
/// point in a pair of cells lies in the intersection of their image boxes.
/// Discard a pair only if a cell is outside its trim, the boxes miss, or the
/// entire overlap is proved within the allowance of one point of the shared
/// curve. Otherwise split one cell and account for both children. A search
/// that leaves even one pair open proves nothing about the ask.
pub(super) struct Joint<'a> {
    curve: &'a scx_curve::Curve,
    span: (f64, f64),
    start: f64,
    left: usize,
}

impl<'a> Joint<'a> {
    const LIMIT: usize = 1 << 17;

    /// Work estimate for a torus meeting a collapsed net. The strip left
    /// along their shared edge grows roughly linearly in units of the
    /// allowance. Count 24 cell pairs per unit: on rounded segments, runs of
    /// 4,800 units took about 130,000 pairs, while runs over 6,100 exhausted
    /// the cap. This only chooses a method. A long run goes to the ordinary
    /// intersector without taking any box out of its asks.
    fn fits_run(reach: f64, allowed: f64) -> bool {
        24.0 * reach <= Self::LIMIT as f64 * allowed
    }

    fn new(edge: scx_brep::Edge<'a>, vertex: scx_brep::VertexId) -> Option<Self> {
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (lo, hi) = (interval.min(), interval.max());
        let start = if edge.start().id() == vertex { lo } else { hi };
        Some(Self {
            curve,
            span: (lo, hi),
            start,
            // One cap across all asks of this pair. The common strip along a
            // rounded circular segment can take tens of thousands of cells.
            left: Self::LIMIT,
        })
    }

    /// Two projections from the end only choose a parameter. Acceptance uses
    /// the enclosure of the curve at it, even for a poor or nonunique foot.
    fn covers(&self, common: Extent3d, allowed: f64) -> bool {
        use scx_nurbs::Approach;
        let (lo, hi) = self.span;
        let mut t = self.start;
        for _ in 0..2 {
            let side = if t < hi {
                Approach::Above
            } else {
                Approach::Below
            };
            let j = self.curve.jet::<1>(t, side);
            let [d] = j.d;
            let step = (common.mid() - j.point).dot(d) / d.dot(d);
            if !step.is_finite() {
                break;
            }
            t = (t + step).clamp(lo, hi);
        }
        let (l, h) = (common.min(), common.max());
        let overlap = [Ivl::new(l.x, h.x), Ivl::new(l.y, h.y), Ivl::new(l.z, h.z)];
        let point = super::boxed(self.curve.enclose_over(t, t));
        point.iter().all(|x| x.is_finite()) && super::boxes_far(&overlap, &point) <= allowed
    }

    /// One unit per cell pair. Keep the halves of a cell when several cells
    /// on the other face meet it, particularly along a collapsed row of a net.
    pub(super) fn clear(
        &mut self,
        [a, b]: [Face<'_>; 2],
        [ea, eb]: [Extent2d; 2],
        [sa, sb]: &mut [CellSides<'_>; 2],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<()> {
        use std::collections::{BTreeMap, btree_map::Entry};
        if self.left == 0 || stop.is_set() || budget.remaining() == 0 {
            return None;
        }
        let mut todo = vec![(
            Cell::of(a.surface(), sa, ea).ok()??,
            Cell::of(b.surface(), sb, eb).ok()??,
        )];
        let (mut ca, mut cb) = (BTreeMap::new(), BTreeMap::new());
        while let Some((x, y)) = todo.pop() {
            self.left = self.left.checked_sub(1)?;
            spend(budget, stop).ok()?;
            let Some(common) = x.image.intersect(y.image) else {
                continue;
            };
            if common.size().length() <= 2. * allowed && self.covers(common, allowed) {
                continue;
            }
            let first = x.size() >= y.size();
            let (cut, s, side, kept) = if first {
                (x, a.surface(), &mut *sa, &mut ca)
            } else {
                (y, b.surface(), &mut *sb, &mut cb)
            };
            // Leave a possible crossing well inside both trims to the intersector.
            if cut.size() < allowed * 0.01 {
                return None;
            }
            let kids = match kept.entry(super::box_key(cut.uv)) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => {
                    let [u, v] = cut.halves(s)?;
                    e.insert([Cell::of(s, side, u).ok()?, Cell::of(s, side, v).ok()?])
                }
            };
            for &c in kids.iter().flatten() {
                todo.push(if first { (c, y) } else { (x, c) });
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    //! Squares of side 3 turned 45 degrees about `x`, so that no box of a whole face tells
    //! them from their neighbours: two parallel ones 0.5 apart, and one standing with an edge
    //! on the inside of a level one.
    #![allow(clippy::unwrap_used)]

    use scx_brep::{Brep, Document, FaceId};
    use scx_num::{math::Affine, vector3d::Vec3};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    /// Four allowances, as the check asks.
    const REACH: f64 = 4e-5;

    /// The box `[0, 3]^3` (the testkit's cavity) moved by `map`.
    fn cube(map: &Affine) -> Brep {
        let doc = Document::default();
        let mut draft = generate(Kind::Cavity, 0, 1).unwrap().draft;
        draft.transform(map, &doc).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The box's face on which `within` holds of its bounding box.
    fn side(within: impl Fn(Extent3d) -> bool) -> FaceId {
        let b = cube(&Affine::IDENTITY);
        b.faces()
            .find(|f| within(f.bounding_box().unwrap()))
            .unwrap()
            .id()
    }

    fn turned(by: Vec3) -> Affine {
        let (o, x) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        Affine::translation(by) * Affine::rotation(o, x, core::f64::consts::FRAC_PI_4).unwrap()
    }

    /// The answer within `pairs` and `limit`, and the pairs looked at.
    fn ask(
        faces: [Face<'_>; 2],
        pairs: usize,
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, Halt>, u64) {
        let mut budget = Budget::new(limit);
        let boxes = faces.map(|f| f.uv_box().unwrap());
        let got = parted(faces, boxes, &[], REACH, pairs, &mut budget, stop);
        (got, budget.used())
    }

    /// The side `y = 0` of the turned box and the same side moved 0.5 along its normal.
    fn parallel() -> ([Brep; 2], FaceId) {
        let d = 0.5 * core::f64::consts::FRAC_1_SQRT_2;
        let bodies = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, d, d)].map(|v| cube(&turned(v)));
        (bodies, side(|b| b.max().y < 0.01))
    }

    #[test]
    fn the_cap_counts_pairs_found_apart() {
        let ([a, b], id) = parallel();
        let faces = [a.face(id).unwrap(), b.face(id).unwrap()];
        let stop = Stop::new();
        let (got, all) = ask(faces, PAIRS, u64::MAX, &stop);
        assert!(matches!(got, Ok(true)), "{got:?}");
        assert!((8..PAIRS as u64).contains(&all), "{all}");
        // Enough for the last pair and no more: proved. One short of it, only a pair that is
        // apart is waiting, and the cap holds all the same; so it does at every smaller cap.
        for pairs in 0..=all {
            let (got, used) = ask(faces, usize::try_from(pairs).unwrap(), u64::MAX, &stop);
            assert!(
                matches!(got, Ok(p) if p == (pairs == all)),
                "{pairs}: {got:?}"
            );
            assert_eq!(used, pairs);
        }
    }

    #[test]
    fn a_rim_on_the_other_face_is_not_proved_apart() {
        // The turned box's lowest edge, its corner line `y = z = 0`, laid on the level top.
        let level = cube(&Affine::IDENTITY);
        let on = cube(&turned(Vec3::new(0.0, 1.5, 3.0)));
        let top = side(|b| b.min().z > 2.99);
        let stop = Stop::new();
        for wall in [side(|b| b.max().y < 0.01), side(|b| b.max().z < 0.01)] {
            let faces = [level.face(top).unwrap(), on.face(wall).unwrap()];
            let (got, all) = ask(faces, PAIRS, u64::MAX, &stop);
            assert!(matches!(got, Ok(false)), "{got:?}");
            assert!((8..=PAIRS as u64).contains(&all), "{all}");
            let (got, used) = ask(faces, 7, u64::MAX, &stop);
            assert!(matches!(got, Ok(false)), "{got:?}");
            assert_eq!(used, 7);
        }
    }

    #[test]
    fn a_ball_at_a_shared_vertex_holds_the_cells_in_it_and_no_others() {
        // Two standing squares on the level top, `x` up to 3 and from 3 on, moved apart along
        // `x` by less than the reach: near each other all along their upright sides. A ball
        // about the lower end holds that end alone; one about both sides whole holds them.
        let on = |x: f64| cube(&turned(Vec3::new(x, 1.5, 3.0)));
        let (left, right) = (on(0.0), on(3.0 + 0.1 * REACH));
        let wall = side(|b| b.max().y < 0.01);
        let faces = [left.face(wall).unwrap(), right.face(wall).unwrap()];
        let boxes = faces.map(|f| f.uv_box().unwrap());
        let ask = |at: Point3, r: f64| {
            let mut budget = Budget::unlimited();
            parted(
                faces,
                boxes,
                &[(at, r)],
                REACH,
                PAIRS,
                &mut budget,
                &Stop::new(),
            )
        };
        let foot = Point3::new(3.0, 1.5, 3.0);
        let got = ask(foot, 4.0 * REACH);
        assert!(matches!(got, Ok(false)), "{got:?}");
        let got = ask(foot, 10.0);
        assert!(matches!(got, Ok(true)), "{got:?}");
    }

    #[test]
    fn the_joint_work_estimate_scales_with_the_allowance() {
        for allowed in [1e-8, 1e-5, 1e-2] {
            assert!(Joint::fits_run(5_030.0 * allowed, allowed));
            assert!(!Joint::fits_run(6_100.0 * allowed, allowed));
        }
    }

    #[test]
    fn either_long_end_rules_out_the_joint_only_on_a_torus() {
        let body = cube(&Affine::IDENTITY);
        let edge = body.edges().next().unwrap();
        let flat = edge.uses().next().unwrap().face();
        let ring = generate(Kind::Torus, 0, 1)
            .unwrap()
            .draft
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let torus = ring.faces().next().unwrap();
        let (short, long) = (100.0 * REACH, 6_100.0 * REACH);
        let ends = |runs: [f64; 2]| {
            let mut ends = JointEnds::default();
            for (vertex, run) in edge.ends().into_iter().zip(runs) {
                ends.add(edge, vertex, run);
            }
            ends
        };
        assert!(ends([short, short]).joint([torus, flat], REACH).is_some());
        for runs in [[short, long], [long, short]] {
            assert!(ends(runs).joint([torus, flat], REACH).is_none());
            assert!(ends(runs).joint([flat, torus], REACH).is_none());
            assert!(ends(runs).joint([flat, flat], REACH).is_some());
        }
    }

    #[test]
    fn a_shared_edge_does_not_excuse_the_interior_of_a_face() {
        let body = cube(&Affine::IDENTITY);
        let edge = body.edges().next().unwrap();
        let face = edge.uses().next().unwrap().face();
        let mut joint = Joint::new(edge, edge.start().id()).unwrap();
        let mut sides = [face.cell_sides(), face.cell_sides()];
        let uv = face.uv_box().unwrap();
        let stop = Stop::new();
        let ask = |joint: &mut Joint<'_>, sides: &mut [CellSides<'_>; 2], budget: &mut Budget| {
            joint.clear([face; 2], [uv; 2], sides, REACH, budget, &stop)
        };
        let mut budget = Budget::unlimited();
        assert!(ask(&mut joint, &mut sides, &mut budget).is_none());
        assert!(budget.used() > 1);
        let mut joint = Joint::new(edge, edge.start().id()).unwrap();
        let left = joint.left;
        let mut empty = Budget::new(0);
        assert!(ask(&mut joint, &mut sides, &mut empty).is_none());
        assert_eq!(empty.used(), 0);
        assert_eq!(joint.left, left);

        stop.set();
        let mut fresh = Budget::unlimited();
        assert!(ask(&mut joint, &mut sides, &mut fresh).is_none());
        assert_eq!(fresh.used(), 0);
        assert_eq!(joint.left, left);
    }

    #[test]
    fn a_spent_budget_and_a_stop_end_it_as_themselves() {
        let ([a, b], id) = parallel();
        let faces = [a.face(id).unwrap(), b.face(id).unwrap()];
        let stop = Stop::new();
        let (got, _) = ask(faces, PAIRS, 7, &stop);
        assert!(matches!(got, Err(Halt::Exhausted)), "{got:?}");
        // The cap reached with the budget: nothing more is charged.
        let (got, used) = ask(faces, 7, 7, &stop);
        assert!(matches!(got, Ok(false)), "{got:?}");
        assert_eq!(used, 7);
        stop.set();
        let (got, used) = ask(faces, PAIRS, u64::MAX, &stop);
        assert!(matches!(got, Err(Halt::Cancelled)), "{got:?}");
        assert_eq!(used, 0);
    }

    /// How many faces of `kind` fill their windows, of those `on` holds of, and how many are.
    fn filled(kind: Kind, size: usize, on: impl Fn(&Surface) -> bool) -> [usize; 2] {
        let doc = Document::default();
        let mut draft = generate(kind, 0, size).unwrap().draft;
        draft
            .transform(&turned(Vec3::new(1.0, 2.0, 3.0)), &doc)
            .unwrap();
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let faces: Vec<_> = body.faces().filter(|f| on(f.surface())).collect();
        let fill = |f: &&Face<'_>| {
            let rim = crate::cross::bounds(**f).unwrap();
            fills(
                &rim,
                crate::cross::asked_box(**f, false, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .unwrap(),
            )
        };
        [faces.iter().filter(fill).count(), faces.len()]
    }

    #[test]
    fn a_whole_turn_and_a_patch_fill_their_windows_and_a_trimmed_face_does_not() {
        let wall = |s: &Surface| matches!(s, Surface::Cylinder(_));
        let any = |_: &Surface| true;
        // A rod's wall in three faces, one of them across the seam; a link's torus,
        // whole and in patches; a box's sides.
        assert_eq!(filled(Kind::Cylinder, 3, wall), [3, 3]);
        for size in [1, 2, 3] {
            let [fill, all] = filled(Kind::Torus, size, any);
            assert_eq!((fill, all), (all, size * size), "{size}");
        }
        assert_eq!(filled(Kind::Block, 1, any), [6, 6]);
        // A rod's round caps, a star's caps (each one loop with notches), a hole's two faces.
        assert_eq!(filled(Kind::Cylinder, 3, |s| !wall(s)), [0, 2]);
        let [fill, all] = filled(Kind::Prism, 3, any);
        assert_eq!(all - fill, 2);
        let [fill, all] = filled(Kind::Holed, 1, any);
        assert_eq!(all - fill, 2);
    }
}
