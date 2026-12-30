// Written for solidcorex. Apache-2.0.
//! How far a solid's control points reach across a plane, for the rule that a spline is read as a
//! plane only where that moves it little beside its body (row PF9052). Two sheets bowed `1e-5` apart
//! are each within a zone of a plane, and the slab between those planes is another solid.
//!
//! The width is of a hull that holds the body, so it is at least the body's own: a small trim of a
//! large net has the net's width, and a thin flange under a tall boss the boss's. What the rule
//! refuses is a move that is not small beside even that.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::part42::geom::Surface;
use scx_surface::Plane;

/// The most a spline may move to be read as a plane, as a share of its hull's width across that
/// plane: an import policy, not a bound of the volume's change.
const PLANE_SHARE: f64 = 1e-3;

/// Points read for one unit of the budget, whose dearness is of an evaluation.
const POINTS_A_UNIT: usize = 64;

/// Points read between two polls of the stop.
const POINTS_A_POLL: usize = 4096;

/// Polls `stop` at the end of each [`POINTS_A_POLL`] of a run, `i` the item's place in it.
///
/// # Errors
///
/// [`Stopped`] once `stop` is set.
pub(crate) fn poll(i: usize, stop: &Stop) -> Result<(), Stopped> {
    if i % POINTS_A_POLL == POINTS_A_POLL - 1 {
        stop.check()?;
    }
    Ok(())
}

/// The directions whose farthest points are kept ([`Hull::far`]): the axes and a cube's diagonals.
const AXES: [[f64; 3]; 7] = [
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [1.0, 1.0, 1.0],
    [1.0, 1.0, -1.0],
    [1.0, -1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

/// Points whose hull holds a solid: the control points of its splines, each surface once however
/// many faces lie on it, and its edges' ends.
#[derive(Debug, Default)]
pub struct Hull {
    seen: BTreeSet<u64>,
    nets: Vec<Arc<Surface>>,
    ends: Vec<Point3>,
    /// How many points these are, counted as they are added.
    count: usize,
    /// The farthest points along each of [`AXES`], read the first time a plane is asked about.
    far: Option<Vec<Point3>>,
    /// The width across each plane's normal read whole, by the normal's bits: the faces on one
    /// spline all ask about one plane.
    widths: BTreeMap<[u64; 3], f64>,
    /// How often a net's rows were walked, to count or to read its points.
    #[cfg(test)]
    row_walks: usize,
}

impl Hull {
    /// Whether surface `id` is still to be added.
    pub(crate) fn lacks(&self, id: u64) -> bool {
        !self.seen.contains(&id)
    }

    /// Adds surface `id` where it is not held, counting its points. Whether the hull still holds the
    /// body: false for a kind that is neither a plane (its edges are its neighbours' too: on another
    /// plane a line, on a spline in that net's hull) nor a B-spline surface of positive weights.
    ///
    /// # Errors
    ///
    /// [`Stopped`] once `stop` is set.
    pub(crate) fn add(
        &mut self,
        id: u64,
        surface: &Arc<Surface>,
        stop: &Stop,
    ) -> Result<bool, Stopped> {
        if !self.seen.insert(id) {
            return Ok(true);
        }
        let n = match &**surface {
            Surface::Plane { .. } => return Ok(true),
            Surface::BSpline(n) => n,
            _ => return Ok(false),
        };
        for (i, &w) in n.weights.iter().flatten().flatten().enumerate() {
            poll(i, stop)?;
            if w.is_nan() || w <= 0.0 {
                return Ok(false);
            }
        }
        #[cfg(test)]
        {
            self.row_walks += 1;
        }
        for (i, row) in n.points.iter().enumerate() {
            poll(i, stop)?;
            self.count += row.len();
        }
        self.nets.push(surface.clone());
        Ok(true)
    }

    /// Whether the body has a spline.
    pub(crate) fn has_nets(&self) -> bool {
        !self.nets.is_empty()
    }

    /// Adds an end of one of the body's edges.
    pub(crate) fn add_end(&mut self, end: Point3) {
        self.ends.push(end);
        self.count += 1;
    }

    /// The points, the splines' by surface.
    fn points(&self) -> impl Iterator<Item = Point3> + '_ {
        let nets = self.nets.iter().flat_map(|s| match &**s {
            Surface::BSpline(n) => n.points.as_slice(),
            _ => &[],
        });
        nets.flatten()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .chain(self.ends.iter().copied())
    }

    /// Gives `on` each point, charged to `budget` and polling `stop`. False, with nothing read or
    /// charged, where the budget has not the units left.
    fn each(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
        mut on: impl FnMut(Point3),
    ) -> Result<bool, Stopped> {
        stop.check()?;
        let work = self.count.div_ceil(POINTS_A_UNIT) as u64;
        if budget.remaining() < work || budget.charge(work).is_err() {
            return Ok(false);
        }
        #[cfg(test)]
        {
            self.row_walks += self.nets.len();
        }
        for (i, p) in self.points().enumerate() {
            poll(i, stop)?;
            on(p);
        }
        Ok(true)
    }

    /// Whether `moved` mm is at most [`PLANE_SHARE`] of the hull's width across `plane`. False too
    /// where `budget` has not the units to read the points: the spline is then kept as it is. The
    /// farthest points along [`AXES`] mostly show it, their width being no more than the hull's;
    /// where they do not, every point is read, once for a normal.
    ///
    /// # Errors
    ///
    /// [`Stopped`] once `stop` is set.
    pub(crate) fn dwarfs(
        &mut self,
        moved: f64,
        plane: &Plane,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Stopped> {
        let small = |width: f64| moved <= PLANE_SHARE * width;
        let z = Vec3::from(plane.frame().z());
        if self.far.is_none() {
            let mut ends: [Option<[(f64, Point3); 2]>; 7] = [None; 7];
            let read = self.each(budget, stop, |p| {
                for (end, &[x, y, z]) in ends.iter_mut().zip(&AXES) {
                    let h = (p - Point3::ORIGIN).dot(Vec3::new(x, y, z));
                    let [lo, hi] = end.get_or_insert([(h, p); 2]);
                    if h < lo.0 {
                        *lo = (h, p);
                    }
                    if h > hi.0 {
                        *hi = (h, p);
                    }
                }
            })?;
            if !read {
                return Ok(false);
            }
            let ends = ends.iter().flatten().flatten().map(|e| e.1);
            self.far = Some(ends.collect());
        }
        let mut quick = Width::default();
        for &p in self.far.iter().flatten() {
            quick.take(p, z);
        }
        if small(quick.of()) {
            return Ok(true);
        }
        let key = [z.x, z.y, z.z].map(f64::to_bits);
        if let Some(&width) = self.widths.get(&key) {
            return Ok(small(width));
        }
        let mut whole = Width::default();
        if !self.each(budget, stop, |p| whole.take(p, z))? {
            return Ok(false);
        }
        self.widths.insert(key, whole.of());
        Ok(small(whole.of()))
    }
}

/// The width along a direction of the points taken, measured from the first.
#[derive(Default)]
struct Width {
    first: Option<Point3>,
    lo: f64,
    hi: f64,
}

impl Width {
    fn take(&mut self, p: Point3, along: Vec3) {
        let h = (p - *self.first.get_or_insert(p)).dot(along);
        self.lo = self.lo.min(h);
        self.hi = self.hi.max(h);
    }

    fn of(&self) -> f64 {
        self.hi - self.lo
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::frame::Frame;
    use scx_p21::part42::geom::{BSplineSurface, KnotSpec, Logical, SurfaceForm};

    use super::*;

    /// An `n` by `n` grid over a 10 mm square at height `z`, its inner points `h` up.
    fn grid(n: usize, z: f64, h: f64) -> Arc<Surface> {
        let at = |i: usize| 10.0 * i as f64 / (n - 1) as f64;
        let inner = |i: usize| i > 0 && i + 1 < n;
        let up = |i: usize, j: usize| if inner(i) && inner(j) { z + h } else { z };
        let mut mults = vec![1; n];
        mults[0] = 2;
        mults[n - 1] = 2;
        let knots: Vec<f64> = (0..n).map(|k| k as f64).collect();
        Arc::new(Surface::BSpline(Box::new(BSplineSurface {
            u_degree: 1,
            v_degree: 1,
            points: (0..n)
                .map(|i| (0..n).map(|j| [at(i), at(j), up(i, j)]).collect())
                .collect(),
            weights: None,
            u_knots: knots.clone(),
            u_multiplicities: mults.clone(),
            v_knots: knots,
            v_multiplicities: mults,
            form: SurfaceForm::Unspecified,
            u_closed: Logical::Unknown,
            v_closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        })))
    }

    fn level() -> Plane {
        let z = Vec3::new(0.0, 0.0, 1.0);
        Plane::new(Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap())
    }

    /// A 100 by 100 grid on top of a flat one of 4 points at `below`: 10,004 points, 157 units.
    fn block(below: f64) -> Hull {
        let mut hull = Hull::default();
        for (id, net) in [(7, grid(100, 0.0, 1e-5)), (8, grid(2, below, 0.0))] {
            assert_eq!(hull.add(id, &net, &Stop::new()), Ok(true));
        }
        assert_eq!((hull.points().count(), hull.count), (10_004, 10_004));
        hull
    }

    /// A thousand faces on one grid of 10,000 points read the points twice, once for the farthest
    /// ones and once across the plane they all ask about, not once a face; on a thick body, once.
    /// The rows are walked for that and once more as each net is added.
    #[test]
    fn faces_on_one_grid_read_its_points_once() {
        let faces = 1000;
        for (below, passes, small) in [(-1e-5, 2, false), (-10.0, 1, true)] {
            let mut hull = block(below);
            let top = grid(100, 0.0, 1e-5);
            for _ in 0..faces {
                assert_eq!(hull.add(7, &top, &Stop::new()), Ok(true));
            }
            let mut budget = Budget::unlimited();
            for _ in 0..faces {
                let got = hull.dwarfs(5e-6, &level(), &mut budget, &Stop::new());
                assert_eq!(got, Ok(small), "{below}");
            }
            assert_eq!(budget.used(), passes * 157, "{below}");
            assert_eq!(hull.row_walks as u64, 2 + 2 * passes, "{below}");
        }
    }

    /// Where the budget cannot pay for the points no plane is taken, thick as the body is, nothing is
    /// charged and no row is walked, however often it is asked: before the first pass, and before the
    /// second, which a thin body needs.
    #[test]
    fn a_width_that_cannot_be_read_takes_no_plane() {
        // (height of the foot, limit, answer, units used, row walks: two as the nets are added)
        for (below, limit, small, used, walks) in [
            (-10.0, 156, false, 0, 2),
            (-10.0, 157, true, 157, 4),
            (-1e-5, 313, false, 157, 4),
        ] {
            let mut hull = block(below);
            let mut budget = Budget::new(limit);
            for _ in 0..1000 {
                let got = hull.dwarfs(5e-6, &level(), &mut budget, &Stop::new());
                assert_eq!(got, Ok(small), "{below} {limit}");
            }
            let got = (budget.used(), hull.row_walks);
            assert_eq!(got, (used, walks), "{below} {limit}");
        }
    }

    /// A set stop ends the reading of the points, and of a long net's weights as it is added.
    #[test]
    fn a_set_stop_is_passed_on() {
        let stop = Stop::new();
        stop.set();
        let got = block(-10.0).dwarfs(5e-6, &level(), &mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(Stopped));
        let Surface::BSpline(mut net) = Arc::unwrap_or_clone(grid(100, 0.0, 0.0)) else {
            unreachable!()
        };
        net.weights = Some(vec![vec![1.0; 100]; 100]);
        let net = Arc::new(Surface::BSpline(net));
        assert_eq!(Hull::default().add(7, &net, &Stop::new()), Ok(true));
        assert_eq!(Hull::default().add(7, &net, &stop), Err(Stopped));
    }
}
