// Moved from solidcore `solidcore/crates/solidcore/src/geom/point_set.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmPointSet.cpp`,
// `source/SMLib/inc/SmPointSet.h`.
// Changes: a set is an immutable value whose fit, frame and boxes are computed when it is
// built (no lazy cache, `clear_cache` or `&mut self` getters); a given normal is a
// `UnitVec3` and is not written back; a closed sequence is its own type and an open one is
// gone; the tight box is a `&self` query. Results unchanged otherwise; the cases that differ
// are in the Deviations below.
//! Point sets and closed point loops: the best-fit frame, the axis-aligned and pseudo
//! bounding boxes, a tightened pseudo box, the enclosed area and winding-number point
//! containment.
//!
//! Upstream: `source/SMLib/src/SmPointSet.cpp`, `source/SMLib/inc/SmPointSet.h`.
//!
//! | Rust | Upstream |
//! |---|---|
//! | [`PointSet`] | `SmPointSet3d` |
//! | [`PointSet::new`] | `SmPointSet3d(rTArray, dTol3d)`, then `SetUpAxes` and `SetUpBBoxes` |
//! | [`PointSet::with_normal`] | `SmPointSet3d(rTArray, dTol3d, bPlanar, pOptNormal)` |
//! | [`PointSet::centroid`], [`PointSet::normal`], [`PointSet::bbox`], [`PointSet::pbox`] | `GetCentroid`, `GetNormal`, `GetBBox` |
//! | [`PointSet::tight_pbox`], [`PointSet::tight_pbox_about`] | `GetTightPBox` (`SetUpTightPseudoBox`) |
//! | [`PointLoop`] | `SmPointSequence` with `bClosed` |
//! | [`PointLoop::area`] | `SmPointSequence::GetArea` |
//! | [`PointLoop::containment`] | `SmPointSequence::PointContainment` |
//! | [`PointContainment`] | `SmPointObjectContainmentType` |
//!
//! Cost: [`PointSet::new`] does the work upstream spreads over its getters, once: the plane
//! fit (three passes over the points and a 3x3 eigen solve) and one pass for both boxes.
//! [`PointSet::with_normal`] skips the eigen solve (one pass for the centroid, one for the
//! boxes). [`PointSet::tight_pbox`] is not cached: one pass to project the points, a sort for
//! their convex hull, a linear rotating-calipers walk over the hull and one box pass.
//! [`PointLoop::area`] is one pass, [`PointLoop::containment`] one pass after the box test.
//!
//! Deviations:
//! - Upstream computes each property on first request and caches it, so the centroid
//!   depends on call order: before `GetNormal` it is a block-wise average (summed in blocks
//!   of 50), after it the plane fit's plain average. Here it is the plain average always
//!   (the fit's, or [`best_fit_point`]'s for a given normal): the two round apart by ulps.
//! - `GetTightPBox(pOptInputPBoxZ)` reuses the cached box when the new `z` is within
//!   `SM_EFF_ZERO` of its third vector, so its `x` and `y` axes depend on earlier calls.
//!   [`PointSet::tight_pbox_about`] always builds the frame of the given `z`.
//! - A given normal and box `z` are `UnitVec3`s and are not written back (upstream
//!   unitises the caller's vectors in place); upstream's zero-length normal, which it
//!   ignores, is the caller's `None` (use [`PointSet::new`]).
//! - The deviations are not computed for a set with a given normal (upstream leaves them
//!   unset); they are `None` there.
//! - An open `SmPointSequence` contains nothing and its area is that of its closing; only
//!   the closed form is ported, as [`PointLoop`].
//! - [`PointLoop::area`] of no points is 0 (upstream's `polygon_area` fails and it
//!   answers -1).
//! - A set with no points has no boxes (`None`; upstream's are empty extents).
//! - `SetUpTightPseudoBox` tried five rotations about the normal and, for planar sets, one
//!   that was meant to lay a hull edge on the box, so its base was only roughly the least
//!   (a rectangle turned 53° in its plane got 13.44 for 10). The tight box here is exact
//!   (`TV3b`): rotating calipers over the convex hull of the points projected along the
//!   box's third vector, for every set type. A turned basis that `SetBasis` refuses keeps
//!   the start box.
//! - The plane fit's gap is the largest absolute distance ([`best_fit_plane`]), so a set
//!   bent to one side of its plane is [`PointSetType::Scattered`], with the frame and box
//!   that follow.

use scx_num::error::Result;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, UnitVec3};

use crate::geom::fit::{PointSetType, best_fit_plane, best_fit_point};
use crate::geom::line::segment_point_distance;
use crate::geom::polygon::polygon_area;
use crate::pseudo_box::{BoxBasis, PseudoBox};

/// A point against a closed point loop (`SmPointObjectContainmentType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PointContainment {
    /// The winding count was inconsistent (`SM_POC_UNKNOWN`).
    Unknown,
    /// `SM_POC_INSIDE`.
    Inside,
    /// `SM_POC_OUTSIDE`.
    Outside,
    /// Within tolerance of a point or a segment (`SM_POC_ON_BOUNDARY`).
    OnBoundary,
}

/// How far the points stray from the set's fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Deviations {
    /// The largest point/plane distance (point/line for a linear set, 0 for fewer
    /// dimensions).
    pub max_plane_gap: f64,
    /// The largest point/centroid distance.
    pub max_centroid_gap: f64,
}

/// A set of points with its best-fit frame and bounding boxes (`SmPointSet3d`).
///
/// The frame `[x_axis, y_axis, normal]` comes from the best-fit plane (or line) through the
/// points, or from a normal given when the set is built.
#[derive(Debug, Clone, PartialEq)]
pub struct PointSet {
    points: Vec<Point3>,
    tol_3d: f64,
    set_type: PointSetType,
    centroid: Point3,
    frame: [UnitVec3; 3],
    deviations: Option<Deviations>,
    bbox: Option<Extent3d>,
    pbox: Option<PseudoBox>,
}

/// `[z, x, y]` of `v`'s frame as `[x, y, z]`.
fn frame_of(v: UnitVec3) -> [UnitVec3; 3] {
    // a unit vector always has a frame
    let [z, x, y] =
        v.make_unit_ortho_vectors(None)
            .unwrap_or([UnitVec3::Z, UnitVec3::X, UnitVec3::Y]);
    [x, y, z]
}

/// The box of `frame` around `points`.
fn box_of(frame: [UnitVec3; 3], points: &[Point3]) -> Option<PseudoBox> {
    let [x, y, z] = frame;
    PseudoBox::bounding(BoxBasis::new(*x, *y, *z)?, points.iter().copied())
}

impl PointSet {
    /// The set of `points`, distinct to `tol_3d` (taken as `|tol_3d|`), with the frame of
    /// its best-fit plane: for a linear set `x` is along the line, for a planar or
    /// scattered one `normal` is the plane's, and for fewer dimensions the frame is the
    /// axes.
    ///
    /// # Errors
    /// The plane fit's ([`best_fit_plane`]), when its matrix is not finite.
    pub fn new(points: Vec<Point3>, tol_3d: f64) -> Result<Self> {
        let tol_3d = tol_3d.abs();
        let fit = best_fit_plane(&points, tol_3d)?;
        let axes = [UnitVec3::X, UnitVec3::Y, UnitVec3::Z];
        let frame = match (fit.set_type, fit.direction) {
            (PointSetType::Linear, Some(d)) => {
                // `x` along the line: the line's frame, rolled
                let [x, y, z] = frame_of(d);
                [z, x, y]
            }
            (PointSetType::Planar | PointSetType::Scattered, Some(n)) => frame_of(n),
            _ => axes,
        };
        Ok(Self::with_frame(
            points,
            tol_3d,
            fit.set_type,
            fit.point,
            frame,
            Some(Deviations {
                max_plane_gap: fit.max_plane_gap,
                max_centroid_gap: fit.max_centroid_gap,
            }),
        ))
    }

    /// The set of `points` in the plane of `normal`, never checked against them: the set
    /// is taken as [`PointSetType::Planar`] (`SmPointSet3d` with `pOptNormal`).
    #[must_use]
    pub fn with_normal(points: Vec<Point3>, tol_3d: f64, normal: UnitVec3) -> Self {
        let tol_3d = tol_3d.abs();
        let centroid = best_fit_point(&points, tol_3d).center;
        let frame = frame_of(normal);
        Self::with_frame(points, tol_3d, PointSetType::Planar, centroid, frame, None)
    }

    fn with_frame(
        points: Vec<Point3>,
        tol_3d: f64,
        set_type: PointSetType,
        centroid: Point3,
        frame: [UnitVec3; 3],
        deviations: Option<Deviations>,
    ) -> Self {
        let bbox = Extent3d::hull(points.iter().copied());
        let pbox = box_of(frame, &points);
        Self {
            points,
            tol_3d,
            set_type,
            centroid,
            frame,
            deviations,
            bbox,
            pbox,
        }
    }

    /// The points.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// The distinct-point tolerance.
    #[must_use]
    pub const fn tol_3d(&self) -> f64 {
        self.tol_3d
    }

    /// How the points spread (given as planar for a set with a given normal).
    #[must_use]
    pub const fn set_type(&self) -> PointSetType {
        self.set_type
    }

    /// The average of the points (the origin for none).
    #[must_use]
    pub const fn centroid(&self) -> Point3 {
        self.centroid
    }

    /// The frame `[x_axis, y_axis, normal]`.
    #[must_use]
    pub const fn frame(&self) -> [UnitVec3; 3] {
        self.frame
    }

    /// The frame's normal (`GetNormal`).
    #[must_use]
    pub const fn normal(&self) -> UnitVec3 {
        self.frame[2]
    }

    /// The fit's deviations; `None` for a set with a given normal.
    #[must_use]
    pub const fn deviations(&self) -> Option<Deviations> {
        self.deviations
    }

    /// The axis-aligned bounding box (`GetBBox`); `None` for no points.
    #[must_use]
    pub const fn bbox(&self) -> Option<Extent3d> {
        self.bbox
    }

    /// The bounding box in the set's frame; `None` for no points.
    #[must_use]
    pub const fn pbox(&self) -> Option<PseudoBox> {
        self.pbox
    }

    /// The frame's box rotated about the normal to its least base area (`GetTightPBox`);
    /// `None` for no points. Not cached: see the module's cost note.
    #[must_use]
    pub fn tight_pbox(&self) -> Option<PseudoBox> {
        self.pbox.map(|b| self.tighten(b))
    }

    /// As [`PointSet::tight_pbox`], for the box with third vector `z` and the frame `z`
    /// makes (`GetTightPBox(pOptInputPBoxZ)`).
    #[must_use]
    pub fn tight_pbox_about(&self, z: UnitVec3) -> Option<PseudoBox> {
        let [zz, x, y] = z.make_unit_ortho_vectors(None).ok()?;
        box_of([x, y, zz], &self.points).map(|b| self.tighten(b))
    }

    /// `SetUpTightPseudoBox`: `start` turned about its third vector to the least base
    /// area, by rotating calipers over the convex hull of the points projected along it
    /// (the least-area rectangle about a convex polygon has a side on a hull edge).
    fn tighten(&self, start: PseudoBox) -> PseudoBox {
        let points = &self.points;
        let [x0, y0, z] = start.basis().vectors();
        let flat: Vec<[f64; 2]> = points
            .iter()
            .map(|p| [p.to_vec().dot(x0), p.to_vec().dot(y0)])
            .filter(|q| q[0].is_finite() && q[1].is_finite())
            .collect();
        let Some([ex, ey]) = least_area_direction(&convex_hull(flat)) else {
            return start;
        };
        let turned = BoxBasis::new(ex * x0 + ey * y0, -ey * x0 + ex * y0, z)
            .and_then(|basis| PseudoBox::bounding(basis, points.iter().copied()));
        match turned {
            Some(b) if b.xy_area() < start.xy_area() => b,
            _ => start,
        }
    }
}

/// The counter-clockwise convex hull of `pts` with no three vertices collinear (Andrew's
/// monotone chain); fewer than three vertices when the points are coincident or collinear.
fn convex_hull(mut pts: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    pts.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    pts.dedup();
    if pts.len() < 3 {
        return pts;
    }
    let turn = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    };
    let mut hull: Vec<[f64; 2]> = Vec::with_capacity(pts.len() + 1);
    // the lower chain left to right, then the upper one back
    for pass in [pts.as_slice(), &[]] {
        let _ = pass;
    }
    for &p in &pts {
        while let [.., a, b] = hull[..] {
            if turn(a, b, p) > 0.0 {
                break;
            }
            hull.pop();
        }
        hull.push(p);
    }
    let lower = hull.len() + 1;
    for &p in pts.iter().rev().skip(1) {
        while hull.len() >= lower {
            let [.., a, b] = hull[..] else { break };
            if turn(a, b, p) > 0.0 {
                break;
            }
            hull.pop();
        }
        hull.push(p);
    }
    // the last point is the first again
    hull.pop();
    hull
}

/// The unit direction of the hull edge that the least-area bounding rectangle of the
/// counter-clockwise convex polygon `hull` lies along (rotating calipers, linear in the
/// vertices); `None` for fewer than two vertices.
fn least_area_direction(hull: &[[f64; 2]]) -> Option<[f64; 2]> {
    let m = hull.len();
    let at = |i: usize| hull.get(i % m).copied().unwrap_or([0.0; 2]);
    let dot = |a: [f64; 2], d: [f64; 2]| a[0] * d[0] + a[1] * d[1];
    let edge = |i: usize| {
        let (a, b) = (at(i), at(i + 1));
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let len = scx_num::fmath::hypot(dx, dy);
        [dx / len, dy / len]
    };
    match m {
        0 | 1 => return None,
        2 => return Some(edge(0)),
        _ => {}
    }
    // the far vertex along the edge, across it (the inward normal), and back along it
    let e0 = edge(0);
    let n0 = [-e0[1], e0[0]];
    let arg = |key: &dyn Fn(usize) -> f64| {
        (1..m).fold(0, |best, i| if key(i) > key(best) { i } else { best })
    };
    let mut far = arg(&|i| dot(at(i), e0));
    let mut top = arg(&|i| dot(at(i), n0));
    let mut back = arg(&|i| -dot(at(i), e0));
    let mut best: Option<(f64, [f64; 2])> = None;
    for i in 0..m {
        let e = edge(i);
        let n = [-e[1], e[0]];
        // each extreme only moves forward as the edge turns; m steps bound each walk
        for _ in 0..m {
            if dot(at(far + 1), e) > dot(at(far), e) {
                far += 1;
            } else {
                break;
            }
        }
        for _ in 0..m {
            if dot(at(top + 1), n) > dot(at(top), n) {
                top += 1;
            } else {
                break;
            }
        }
        for _ in 0..m {
            if dot(at(back + 1), e) < dot(at(back), e) {
                back += 1;
            } else {
                break;
            }
        }
        let area = (dot(at(far), e) - dot(at(back), e)) * (dot(at(top), n) - dot(at(i), n));
        if best.is_none_or(|(a, _)| area < a) {
            best = Some((area, e));
        }
    }
    best.map(|(_, e)| e)
}

/// A closed loop of points, each joined to the next and the last to the first
/// (`SmPointSequence` with `bClosed`).
#[derive(Debug, Clone, PartialEq)]
pub struct PointLoop {
    set: PointSet,
}

impl PointLoop {
    /// The loop through the set's points, in order.
    #[must_use]
    pub const fn new(set: PointSet) -> Self {
        Self { set }
    }

    /// The set of the loop's points.
    #[must_use]
    pub const fn set(&self) -> &PointSet {
        &self.set
    }

    /// The signed area enclosed, projected along the set's normal, positive
    /// counter-clockwise (`GetArea`); 0 for no points.
    #[must_use]
    pub fn area(&self) -> f64 {
        polygon_area(&self.set.points, self.set.normal())
    }

    /// The quadrant of `test - origin` in the set's `x`/`y` axes (`CalcQuadNum`): 0 for
    /// `+x+y`, 1 for `-x+y`, 2 for `-x-y`, 3 for `+x-y`.
    fn quadrant(&self, origin: Point3, test: Point3) -> i32 {
        let v = test - origin;
        let [x, y, _] = self.set.frame;
        match (v.dot(*x) > 0.0, v.dot(*y) > 0.0) {
            (true, true) => 0,
            (true, false) => 3,
            (false, true) => 1,
            (false, false) => 2,
        }
    }

    /// Where `point` is against the loop, by its winding number (`PointContainment`).
    #[must_use]
    pub fn containment(&self, point: Point3) -> PointContainment {
        let tol = self.set.tol_3d;
        let points = &self.set.points;
        let (Some(bbox), Some(&last)) = (self.set.bbox, points.last()) else {
            return PointContainment::Outside;
        };
        if !bbox.contains_point(point, tol) {
            return PointContainment::Outside;
        }
        let normal = self.set.normal();
        let mut this_pt = last;
        let mut prev_quad = self.quadrant(point, this_pt);
        let mut accum = 0;
        for &p in points {
            let prev_pt = this_pt;
            this_pt = p;
            if this_pt.closer_than(tol, point) {
                return PointContainment::OnBoundary;
            }
            let this_quad = self.quadrant(point, this_pt);
            let delta = this_quad - prev_quad;
            if delta != 0 {
                if segment_point_distance(prev_pt, this_pt, point).0 <= tol {
                    return PointContainment::OnBoundary;
                }
                accum += match delta {
                    1 | -3 => 1,
                    -1 | 3 => -1,
                    // a diagonal step: clockwise or counter-clockwise about the point
                    _ if (prev_pt - point).cross(this_pt - point).dot(*normal) > 0.0 => 2,
                    _ => -2,
                };
            }
            prev_quad = this_quad;
        }
        match accum {
            -1..=1 => PointContainment::Outside,
            -5..=-3 | 3..=5 => PointContainment::Inside,
            _ => PointContainment::Unknown,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn a_square_loop_contains_its_middle() -> Result<()> {
        let pts = vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(0.0, 1.0, 0.0),
        ];
        let lp = PointLoop::new(PointSet::with_normal(pts, 1e-9, UnitVec3::Z));
        assert_eq!(lp.containment(p(0.5, 0.5, 0.0)), PointContainment::Inside);
        assert_eq!(lp.containment(p(2.0, 0.5, 0.0)), PointContainment::Outside);
        assert_eq!(
            lp.containment(p(1.0, 0.5, 0.0)),
            PointContainment::OnBoundary
        );
        assert!((lp.area() - 1.0).abs() < 1e-15);
        let set = PointSet::new(lp.set().points().to_vec(), 1e-9)?;
        assert_eq!(set.set_type(), PointSetType::Planar);
        Ok(())
    }

    #[test]
    fn a_tight_box_is_no_larger() -> Result<()> {
        let pts = vec![
            p(0.0, 0.0, 0.0),
            p(3.0, 1.0, 0.0),
            p(2.5, 2.5, 0.0),
            p(-0.5, 1.5, 0.0),
        ];
        let set = PointSet::new(pts, 1e-9)?;
        let (Some(b), Some(t)) = (set.pbox(), set.tight_pbox()) else {
            panic!("four points have boxes");
        };
        assert!(t.xy_area() <= b.xy_area());
        Ok(())
    }
}
