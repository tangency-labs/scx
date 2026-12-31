// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_curves.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: positions are `Point3` and directions `Vec3`; the pin's `Transform` is `Affine`;
// a fitted station is evaluated on a `NurbsSurface` (the pin's `plan::nurbs_derivs` over a flat
// control array); a swept strip trims a `NurbsCurve` (the pin's `pcurve::segment`) and is
// returned as a `NurbsSurface`; the work counter is a `Budget` and its refusals are typed
// (`FormsError`), where the pin answered `None`. `guide_frame` is `affine_fit::frame`. The
// mirror axis is an `Axis` (the pin's index, `None` past 2).
//! Geometry tests for ordered curve controls and directed rim stations.

mod sampling;

pub use sampling::chord_samples;

use scx_num::affine_fit;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::coons::surface_of_net;
use scx_nurbs_surface::parameter_line::homogeneous_points;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::error::{FormsError, Result, invalid};

/// The squared length below which a boundary segment has no closest point (the pin's).
const SEGMENT_FLOOR: f64 = 1e-20;
/// The squared length at or below which a selection cross product is singular (the pin's).
const SELECTION_FLOOR: f64 = 1e-16;
/// A wall thinner than this has no caps (the pin's).
const WALL_MIN: f64 = 1e-9;
/// The largest sewing tolerance of a wall (the pin's), and its fraction of the thickness.
const WALL_SEW: f64 = 1e-7;
/// The fraction of a wall's thickness its sewing tolerance may reach (the pin's).
const WALL_SEW_FRACTION: f64 = 0.01;
/// The most edges or controls a rim or ordered net may have (the pin's `256`).
const MAX_RIM: usize = 256;
/// The largest degree of a swept strip (the pin's `16`).
const MAX_SWEPT_DEGREE: usize = 16;

/// Carry an authored coefficient from the ordinary subdivision stencil to its continuation.
#[must_use]
pub fn continued_control(point: Point3, ordinary: Point3, continued: Point3) -> Point3 {
    point + (continued - ordinary)
}

/// Whether two finite chart stations agree at the supplied distance.
#[must_use]
pub fn stations_agree(a: Point3, b: Point3, tolerance: f64) -> bool {
    a.distance(b) <= tolerance
}

/// Evaluate a chart station in its fitted tensor and place it in the Form frame: `None`
/// outside the tensor's domain or for a point not finite.
#[must_use]
pub fn fitted_station(
    surface: &NurbsSurface<3>,
    uv: [f64; 2],
    placement: &Affine,
) -> Option<Point3> {
    for (parameter, axis) in uv.into_iter().zip([ParamAxis::U, ParamAxis::V]) {
        let (lo, hi) = surface.knot_vector(axis).ends();
        if !(lo <= parameter && parameter <= hi) {
            return None;
        }
    }
    let p = surface.point(uv, [Approach::Above; 2]).ok()?;
    let point = placement.apply(Point3::from_array(p));
    point.is_finite().then_some(point)
}

/// Unit direction of an authored segment longer than the evaluator's tolerance (shared
/// with the cage crate).
pub use scx_forms_model::segment_direction;

/// [`segment_direction`] as a method, for the ports that normalise in a chain (the pin's
/// `VecExt::normalized`).
pub(crate) trait PinUnit {
    /// `self / |self|`, or `None` for a vector not finite or at most the pin's `1e-9` long.
    fn pin_unit(self) -> Option<Vec3>;
}

impl PinUnit for Vec3 {
    fn pin_unit(self) -> Option<Vec3> {
        segment_direction(self)
    }
}

/// Signed component along a direction. For two unit directions this is their alignment.
#[must_use]
pub fn component_along(vector: Vec3, direction: Vec3) -> f64 {
    vector.dot(direction)
}

/// Sine of the angle between two regular chart directions.
#[must_use]
pub fn transverse_sine(first: Vec3, second: Vec3) -> Option<f64> {
    Some(
        segment_direction(first)?
            .cross(segment_direction(second)?)
            .length(),
    )
}

/// Carry an authored offset into the new guide frame, keeping its physical lengths.
#[must_use]
pub fn transport_detail(
    origin: Point3,
    delta: Vec3,
    before: [Vec3; 3],
    after: [Vec3; 3],
) -> Point3 {
    let local = affine_fit::frame_vector(before, delta);
    let [x, y, z] = after;
    origin + x * local.x + y * local.y + z * local.z
}

/// Orient the certified normal to the area swept by consecutive boundary stations.
#[must_use]
pub fn winding_normal(
    origin: Point3,
    normal: Vec3,
    stations: impl Iterator<Item = Point3>,
) -> Vec3 {
    let mut previous: Option<Vec3> = None;
    let mut area = Vec3::ZERO;
    for point in stations {
        let next = point - origin;
        if let Some(first) = previous {
            area += first.cross(next);
        }
        previous = Some(next);
    }
    if area.dot(normal) < 0.0 {
        -normal
    } else {
        normal
    }
}

/// The fraction and distance of the closest point on a usable boundary segment.
#[must_use]
pub fn segment_proximity(point: Point3, start: Point3, end: Point3) -> Option<(f64, f64)> {
    let delta = end - start;
    let squared = delta.length_squared();
    if squared < SEGMENT_FLOOR {
        return None;
    }
    let t = ((point - start).dot(delta) / squared).clamp(0.0, 1.0);
    Some((t, (start + delta * t).distance(point)))
}

/// Normalize a finite editing direction without squaring its original scale.
#[must_use]
pub fn selection_unit(vector: Vec3) -> Option<Vec3> {
    let scale = vector.x.abs().max(vector.y.abs()).max(vector.z.abs());
    if !vector.is_finite() || !scale.is_finite() || scale <= 0.0 {
        return None;
    }
    let scaled = vector / scale;
    let length = scaled.length();
    (length.is_finite() && length > 0.0).then(|| scaled / length)
}

/// Oriented surface normal from its differential, refusing a singular chart.
#[must_use]
pub fn selection_normal(du: Vec3, dv: Vec3) -> Option<Vec3> {
    let cross = selection_unit(du)?.cross(selection_unit(dv)?);
    if cross.length_squared() <= SELECTION_FLOOR {
        return None;
    }
    selection_unit(cross)
}

/// Proper editing axes with X along the directed tangent projected into the
/// tangent plane, and Z along the oriented surface normal.
#[must_use]
pub fn selection_axes(tangent: Vec3, normal: Vec3) -> Option<[Vec3; 3]> {
    let x = selection_unit(tangent)?;
    let z = selection_unit(normal)?;
    let tangent = x - z * x.dot(z);
    if tangent.length_squared() <= SELECTION_FLOOR {
        return None;
    }
    let x = selection_unit(tangent)?;
    Some([x, selection_unit(z.cross(x))?, z])
}

/// Editing frame at an exact surface differential. The supplied two-dimensional
/// direction follows the logical chart's directed reference in its UV metric.
#[must_use]
pub fn selection_frame(du: Vec3, dv: Vec3, direction: [f64; 2]) -> Option<[Vec3; 3]> {
    let [u, v] = direction;
    if !u.is_finite() || !v.is_finite() {
        return None;
    }
    selection_axes(du * u + dv * v, selection_normal(du, dv)?)
}

/// Return the first plane's normal if the remaining oriented planes (an origin and two
/// spanning directions each) coincide to roundoff.
#[must_use]
pub fn coplanar_normal(mut planes: impl Iterator<Item = (Point3, Vec3, Vec3)>) -> Option<Vec3> {
    // The pin's: 64 ulps of the normal, and at most 1e-7 of height.
    const ROUNDOFF: f64 = 64.0 * f64::EPSILON;
    const MAX_HEIGHT: f64 = 1e-7;
    let (origin, x, y) = planes.next()?;
    let normal = x.cross(y);
    planes
        .all(|(next, x, y)| {
            let reach = origin.to_vec().length().max(next.to_vec().length());
            let height = (ROUNDOFF * (1.0 + reach)).min(MAX_HEIGHT);
            (normal - x.cross(y)).length() <= ROUNDOFF
                && (next - origin).dot(normal).abs() <= height
        })
        .then_some(normal)
}

/// Offsets for the two caps of a planar wall and the sewing tolerance.
#[must_use]
pub fn wall_offsets(normal: Vec3, thickness: f64, symmetric: bool) -> Option<([Vec3; 2], f64)> {
    if !thickness.is_finite() || thickness.abs() <= WALL_MIN {
        return None;
    }
    let delta = normal
        * if symmetric {
            thickness.abs()
        } else {
            thickness
        };
    let start = if symmetric { -delta / 2.0 } else { Vec3::ZERO };
    Some((
        [start, start + delta],
        (thickness.abs() * WALL_SEW_FRACTION).min(WALL_SEW),
    ))
}

/// A tensor strip joining two translated copies of `curve` trimmed to `range`.
///
/// The strip's `u` runs from the first offset's copy to the second (degree 1 on
/// `[0, 0, 1, 1]`) and its `v` along the trimmed curve, so its net is the pin's rows: the
/// first copy's controls, then the second's. The budget is charged the pin's work: the
/// curve's controls, then two per trimmed control.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a degree past 16 or a range not increasing, [`FormsError::Exhausted`] when the budget
/// runs out, and the trim's and the strip's own causes.
pub fn swept_controls(
    curve: &NurbsCurve<3>,
    [a, b]: [f64; 2],
    offsets: [Vec3; 2],
    budget: &mut Budget,
) -> Result<NurbsSurface<3>> {
    const OP: &str = "curves::swept_controls";
    if curve.degree() > MAX_SWEPT_DEGREE {
        return Err(invalid(OP, "a swept boundary has degree 1 to 16"));
    }
    charge(budget, curve.points().len())?;
    let range = Extent1d::new(a, b)
        .filter(|_| a < b)
        .ok_or_else(|| invalid(OP, "the trim range is increasing, inside the domain"))?;
    let trimmed = curve.trimmed(range)?;
    let controls = homogeneous_points(&trimmed);
    charge(budget, controls.len().saturating_mul(2))?;
    let rows: Vec<[f64; 4]> = offsets
        .into_iter()
        .flat_map(|v| {
            controls
                .iter()
                .map(move |&[x, y, z, w]| [x + w * v.x, y + w * v.y, z + w * v.z, w])
        })
        .collect();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
    let along = trimmed.knot_vector().clone();
    Ok(surface_of_net(across, along, 2, controls.len(), &rows)?)
}

/// A uniquely identified cyclic shift of a reversed rim.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RimPhase {
    /// No cyclic phase fits within the tolerance.
    Missing,
    /// The index on the second rim paired with the first edge.
    Unique(usize),
    /// Multiple cyclic phases fit within the tolerance.
    Ambiguous,
}

/// Match a directed edge's endpoints, retaining both possible orientations.
#[must_use]
pub fn endpoint_directions([a, b]: [Point3; 2], [c, d]: [Point3; 2], tolerance: f64) -> [bool; 2] {
    [
        a.distance(c) <= tolerance && b.distance(d) <= tolerance,
        a.distance(d) <= tolerance && b.distance(c) <= tolerance,
    ]
}

/// Identify a reversed cyclic rim phase by both endpoints of every edge.
/// A match nominates a phase for subsequent complete-curve qualification.
#[must_use]
pub fn reversed_rim_phase(
    first: &[[Point3; 2]],
    second: &[[Point3; 2]],
    tolerance: f64,
) -> RimPhase {
    let n = first.len();
    if n != second.len() || !(3..=MAX_RIM).contains(&n) || !tolerance.is_finite() || tolerance < 0.0
    {
        return RimPhase::Missing;
    }
    let mut phases = (0..n).filter(|&phase| {
        first
            .iter()
            .zip(second.iter().rev().cycle().skip(n - 1 - phase))
            .all(|(&a, &b)| {
                let [_, reversed] = endpoint_directions(a, b, tolerance);
                reversed
            })
    });
    match (phases.next(), phases.next()) {
        (Some(index), None) => RimPhase::Unique(index),
        (Some(_), Some(_)) => RimPhase::Ambiguous,
        (None, _) => RimPhase::Missing,
    }
}

/// The curve's Euclidean controls in the source frame `inverse` maps into, and its weights
/// divided by the first weight; `None` past 256 controls or for a value not finite.
#[must_use]
pub fn rational_controls_in_frame(
    curve: &NurbsCurve<3>,
    inverse: &Affine,
) -> Option<(Vec<Point3>, Vec<f64>)> {
    let controls = homogeneous_points(curve);
    if !(2..=MAX_RIM).contains(&controls.len()) {
        return None;
    }
    let &[_, _, _, first] = controls.first()?;
    if !first.is_finite() || first <= 0.0 {
        return None;
    }
    controls
        .iter()
        .map(|&[x, y, z, w]| {
            if !w.is_finite() || w <= 0.0 {
                return None;
            }
            let point = inverse.apply(Point3::new(x / w, y / w, z / w));
            let weight = w / first;
            (point.is_finite() && weight.is_finite() && weight > 0.0).then_some((point, weight))
        })
        .collect::<Option<Vec<_>>>()
        .map(|controls| controls.into_iter().unzip())
}

/// Check whether an ordered net follows the original after translation and
/// uniform positive scaling. Preserving the order retains the curve's seam and direction.
#[must_use]
pub fn controls_follow(
    saved: impl Clone + ExactSizeIterator<Item = Point3>,
    current: impl Clone + ExactSizeIterator<Item = Point3>,
) -> bool {
    // The pin's: the scale range, and the relative and roundoff parts of the tolerance.
    const SCALE: core::ops::RangeInclusive<f64> = 1e-9..=1e9;
    const RELATIVE: f64 = 1e-8;
    const ROUNDOFF: f64 = 64.0 * f64::EPSILON;
    const MAX_FRACTION: f64 = 0.01;
    if saved.len() != current.len() || !(2..=MAX_RIM).contains(&saved.len()) {
        return false;
    }
    #[expect(clippy::cast_precision_loss, reason = "at most 256 controls")]
    let n = saved.len() as f64;
    let before = saved.clone().fold(Vec3::ZERO, |a, p| a + p.to_vec()) / n;
    let after = current.clone().fold(Vec3::ZERO, |a, p| a + p.to_vec()) / n;
    let old_size = saved
        .clone()
        .map(|p| (p.to_vec() - before).length_squared())
        .sum::<f64>();
    let new_size = current
        .clone()
        .map(|p| (p.to_vec() - after).length_squared())
        .sum::<f64>();
    let scale = (new_size / old_size).sqrt();
    if !scale.is_finite() || !SCALE.contains(&scale) {
        return false;
    }
    let extent = (new_size / n).sqrt();
    let position = current
        .clone()
        .flat_map(Point3::to_array)
        .map(f64::abs)
        .fold(0.0_f64, f64::max);
    let tolerance = extent * RELATIVE + position * ROUNDOFF;
    tolerance.is_finite()
        && tolerance < extent * MAX_FRACTION
        && saved.zip(current).all(|(a, b)| {
            ((after + (a.to_vec() - before) * scale).to_point()).distance(b) <= tolerance
        })
}

/// Compare a subdivision continuation to the old coefficients after refinement,
/// permitting arithmetic roundoff independently of the modeling tolerance.
#[must_use]
pub fn continued_control_within_roundoff(actual: Point3, expected: Point3, levels: usize) -> bool {
    // The pin's: 128 ulps per squared level.
    const ROUNDOFF: f64 = 128.0 * f64::EPSILON;
    let coordinates = actual.to_array().into_iter().chain(expected.to_array());
    if !coordinates.clone().all(f64::is_finite) {
        return false;
    }
    let scale = coordinates.map(f64::abs).fold(1.0_f64, f64::max);
    #[expect(clippy::cast_precision_loss, reason = "a refinement level count")]
    let levels = levels as f64 + 1.0;
    let roundoff = ROUNDOFF * scale * (levels * levels);
    actual.distance(expected) <= roundoff
}

/// Charge `work` to `budget`.
pub(crate) fn charge(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(u64::try_from(work).unwrap_or(u64::MAX))
        .map_err(FormsError::from)
}

#[cfg(test)]
mod edge_forms;

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs_surface::Net;

    fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
        (a - b).length() < tol
    }

    #[test]
    fn selection_frames_preserve_differential_orientation_across_scales() {
        // S(u,v) = (2u, 3v, uv) at (1/2,1/2).
        let du = Vec3::new(2.0, 0.0, 0.5);
        let dv = Vec3::new(0.0, 3.0, 0.5);
        let frame = selection_frame(du, dv, [1.0, 0.0]).unwrap();
        assert!(affine_fit::proper_axes(frame, 1e-12));
        assert!(close(frame[0], du / du.length(), 1e-12));
        let normal = du.cross(dv);
        assert!(close(frame[2], normal / normal.length(), 1e-12));
        for (u_scale, v_scale) in [(1e-240, 1e-240), (1e240, 1e240), (1e-240, 1e240)] {
            let actual = selection_frame(du * u_scale, dv * v_scale, [1.0, 0.0]).unwrap();
            assert!(
                actual
                    .into_iter()
                    .zip(frame)
                    .all(|(a, b)| close(a, b, 1e-12))
            );
        }
        let reversed = selection_frame(du, dv, [-1.0, 0.0]).unwrap();
        assert!(close(reversed[0], -frame[0], 1e-12));
        assert!(close(reversed[1], -frame[1], 1e-12));
        assert!(close(reversed[2], frame[2], 1e-12));
        let swapped = selection_frame(dv, du, [0.0, 1.0]).unwrap();
        assert!(close(swapped[0], frame[0], 1e-12));
        assert!(close(swapped[2], -frame[2], 1e-12));
    }

    #[test]
    fn selection_frames_refuse_singular_and_nonfinite_directions() {
        for (du, dv) in [
            (Vec3::ZERO, Vec3::Y),
            (Vec3::X, Vec3::X),
            (Vec3::X, Vec3::new(1.0, 1e-10, 0.0)),
            (Vec3::new(f64::NAN, 0.0, 0.0), Vec3::Y),
            (Vec3::X, Vec3::new(0.0, f64::INFINITY, 0.0)),
        ] {
            assert!(selection_frame(du, dv, [1.0, 0.0]).is_none());
        }
        assert!(selection_frame(Vec3::X, Vec3::Y, [0.0, 0.0]).is_none());
        assert!(selection_frame(Vec3::X, Vec3::Y, [f64::NAN, 1.0]).is_none());
        assert!(selection_axes(Vec3::Z, Vec3::Z).is_none());
    }

    #[test]
    fn evaluates_a_weighted_corner_in_its_rigid_placement() {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let controls = [
            [0.0, 0.0, 0.0, 1.0],
            [4.0, 0.0, 0.0, 2.0],
            [0.0, 3.0, 0.0, 1.0],
            [4.0, 6.0, 0.0, 2.0],
        ];
        let weighted =
            Net::new(2, 2, controls.iter().map(|c| [c[0], c[1], c[2]]).collect()).unwrap();
        let weights = Net::new(2, 2, controls.iter().map(|c| c[3]).collect()).unwrap();
        let surface = NurbsSurface::from_homogeneous(k(), k(), weighted, weights).unwrap();
        let placement = Affine::from_axes(Vec3::Y, Vec3::Z, Vec3::X, Point3::new(9.0, 8.0, 7.0));
        let at = |uv| fitted_station(&surface, uv, &placement);
        assert_eq!(at([1.0, 1.0]), Some(Point3::new(9.0, 10.0, 10.0)));
        assert_eq!(at([1.1, 1.0]), None);
        assert_eq!(
            continued_control(
                Point3::new(0.0, 0.0, 1.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0)
            ),
            Point3::new(0.0, 1.0, 1.0)
        );
    }

    #[test]
    fn ordered_controls_follow_positive_scale_and_translation_but_refuse_direction_reversal() {
        let saved = [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::ZERO].map(Vec3::to_point);
        let current = saved.map(|p| (p.to_vec() * 2.0 + Vec3::new(12.0, -10.0, 1.0)).to_point());
        assert!(controls_follow(saved.into_iter(), current.into_iter()));
        assert!(!controls_follow(
            saved.into_iter(),
            current.into_iter().rev()
        ));
    }

    #[test]
    fn reversed_rims_have_one_phase_and_coincident_edges_are_ambiguous() {
        let (o, x, y) = (Point3::ORIGIN, Vec3::X.to_point(), Vec3::Y.to_point());
        let a = [[o, x], [x, y], [y, o]];
        let b = [[y, x], [x, o], [o, y]];
        assert_eq!(reversed_rim_phase(&a, &b, 1e-7), RimPhase::Unique(1));
        assert_eq!(reversed_rim_phase(&a, &a, 1e-7), RimPhase::Missing);
        let repeated = [[o, o]; 3];
        assert_eq!(
            reversed_rim_phase(&repeated, &repeated, 1e-7),
            RimPhase::Ambiguous
        );
    }

    // Not in the pin: the strip's net is the pin's rows, offset-major.
    #[test]
    fn swept_strip_rows_are_the_two_translated_copies() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let curve =
            NurbsCurve::from_homogeneous(k, vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], vec![1.0, 2.0])
                .unwrap();
        let strip = swept_controls(
            &curve,
            [0.0, 1.0],
            [Vec3::ZERO, Vec3::Z],
            &mut Budget::unlimited(),
        )
        .unwrap();
        let p = strip.point([1.0, 1.0], [Approach::Above; 2]).unwrap();
        assert!(close(Vec3::from_array(p), Vec3::new(1.0, 0.0, 1.0), 1e-14));
        assert!(
            swept_controls(
                &curve,
                [0.0, 1.0],
                [Vec3::ZERO, Vec3::Z],
                &mut Budget::new(3)
            )
            .is_err()
        );
    }

    #[test]
    fn a_normal_is_turned_to_the_way_the_boundary_goes_round() {
        // an L, seen from inside, from one of its corners, and from where two of its sides are passed the
        // other way
        let corners = [
            [0., 0.],
            [4., 0.],
            [4., 1.],
            [1., 1.],
            [1., 3.],
            [0., 3.],
            [0., 0.],
        ];
        let shift = Vec3::new(100.0, -50.0, 7.0);
        for (x, y) in [(0.5, 0.5), (0.0, 0.0), (2.0, -1.0)] {
            let origin = Point3::new(x, y, 0.0);
            let at = corners.map(|[x, y]| Point3::new(x, y, 0.0) + shift);
            let origin = origin + shift;
            for normal in [Vec3::Z, -Vec3::Z] {
                assert_eq!(winding_normal(origin, normal, at.into_iter()), Vec3::Z);
                let back = winding_normal(origin, normal, at.into_iter().rev());
                assert_eq!(back, -Vec3::Z);
            }
        }
        // a boundary that is not closed goes round one point and back round another
        let arc = [Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
        let far = Point3::new(1.0, 1.0, 0.0);
        assert_eq!(
            winding_normal(Point3::ORIGIN, Vec3::Z, arc.into_iter()),
            Vec3::Z
        );
        assert_eq!(winding_normal(far, Vec3::Z, arc.into_iter()), -Vec3::Z);
        // nothing swept: the normal stays as it is given
        for stations in [&[][..], &[Vec3::X.to_point()][..]] {
            let kept = winding_normal(Point3::ORIGIN, -Vec3::Z, stations.iter().copied());
            assert_eq!(kept, -Vec3::Z);
        }
    }

    #[test]
    fn a_walls_caps_lie_a_thickness_apart_on_the_side_asked_for() {
        let offsets = |thickness, symmetric| {
            wall_offsets(Vec3::Z, thickness, symmetric)
                .map(|(caps, _)| caps.map(|c| [c.x, c.y, c.z]))
        };
        for (thickness, symmetric, caps) in [
            (2.0, false, [0.0, 2.0]),
            (-2.0, false, [0.0, -2.0]),
            (2.0, true, [-1.0, 1.0]),
            (-2.0, true, [-1.0, 1.0]),
        ] {
            let want = caps.map(|z| [0.0, 0.0, z]);
            assert_eq!(
                offsets(thickness, symmetric),
                Some(want),
                "{thickness} {symmetric}"
            );
        }
        for none in [0.0, 1e-9, -1e-9, f64::NAN, f64::INFINITY] {
            assert_eq!(offsets(none, false), None, "{none}");
            assert_eq!(offsets(none, true), None, "{none}");
        }
        // sewn to a hundredth of the thickness, and never wider than 1e-7
        for (thickness, sew) in [(2e-9, 2e-11), (-2e-6, 2e-8), (1e-4, 1e-7), (-5.0, 1e-7)] {
            let (_, got) = wall_offsets(Vec3::Z, thickness, false).unwrap();
            assert!((got - sew).abs() <= 1e-12 * sew, "{thickness}: {got}");
        }
    }

    #[test]
    fn rational_controls_are_read_in_the_frame_with_the_first_weight_one() {
        let line = |points: Vec<[f64; 3]>, weights: Option<Vec<f64>>| {
            let last = points.len() - 1;
            #[expect(clippy::cast_precision_loss, reason = "at most 257 controls")]
            let mut knots: Vec<f64> = (0..=last).map(|i| i as f64).collect();
            knots.insert(0, knots[0]);
            knots.push(knots[last + 1]);
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, weights).unwrap()
        };
        let ends = || vec![[9.0, 8.0, 7.0], [9.0, 10.0, 12.0]];
        // the frame's axes along Y, Z and X from (9, 8, 7)
        let placement = Affine::from_axes(Vec3::Y, Vec3::Z, Vec3::X, Point3::new(9.0, 8.0, 7.0));
        let inverse = placement.inverse().unwrap();
        let points = vec![Point3::ORIGIN, Point3::new(2.0, 5.0, 0.0)];
        for (weights, want) in [
            (None, vec![1.0, 1.0]),
            (Some(vec![2.0, 4.0]), vec![1.0, 2.0]),
            (Some(vec![4.0, 1.0]), vec![1.0, 0.25]),
        ] {
            let got = rational_controls_in_frame(&line(ends(), weights), &inverse);
            assert_eq!(got, Some((points.clone(), want)));
        }
        // a weight that is no number any more, or zero, once it is divided by the first
        for weights in [vec![1e-200, 1e200], vec![1e200, 1e-200]] {
            assert_eq!(
                rational_controls_in_frame(&line(ends(), Some(weights)), &inverse),
                None
            );
        }
        // a point the frame carries past what a number holds
        let huge = Affine::from_axes(Vec3::X * 1e200, Vec3::Y, Vec3::Z, Point3::ORIGIN);
        let far = line(vec![[0.0; 3], [1e200, 0.0, 0.0]], None);
        assert_eq!(rational_controls_in_frame(&far, &huge), None);
        for (count, read) in [(256, true), (257, false)] {
            let points = (0..count).map(|i| [f64::from(i), 0.0, 0.0]).collect();
            let got = rational_controls_in_frame(&line(points, None), &inverse);
            assert_eq!(got.is_some(), read, "{count} controls");
        }
    }
}
