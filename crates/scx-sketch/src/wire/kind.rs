// Written for solidcorex. Apache-2.0.
//! The 3-D wire constraint kinds and their residuals (the pin's `WireConstraintKind`, its
//! operands resolved to points by the caller).

use scx_num::vector3d::{Axis, Point3, Vec3};

use super::num::{
    Num, V, circumcenter, circumradius, plane_angle, plane_angle_residual, plane_distance,
    point_on_curve, size, unit, weight,
};

/// Below this many radians from 0 (or from π) an angle holds its lines parallel by their
/// directions, smooth where the lines are parallel, not by the angle itself.
const PARALLEL_ANGLE: f64 = 1e-9;

/// A plane a constraint is held to: a point of it and its unit normal (an origin plane, a
/// model face's or construction plane's, resolved by the caller).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WirePlane {
    /// A point of the plane.
    pub origin: Point3,
    /// Its unit normal.
    pub normal: Vec3,
}

impl WirePlane {
    /// The plane through the world origin square to `axis` (XY is square to Z).
    pub fn origin_square_to(axis: Axis) -> WirePlane {
        WirePlane {
            origin: Point3::new(0.0, 0.0, 0.0),
            normal: axis_unit(axis),
        }
    }
}

/// The unit vector along a coordinate axis.
pub fn axis_unit(axis: Axis) -> Vec3 {
    match axis {
        Axis::X => Vec3::new(1.0, 0.0, 0.0),
        Axis::Y => Vec3::new(0.0, 1.0, 0.0),
        Axis::Z => Vec3::new(0.0, 0.0, 1.0),
    }
}

/// A 3-D wire constraint. The operands (see [`WireKind::operands`]) are points in this
/// order; a line is its two ends, an arc its start, through and end points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum WireKind {
    /// Two points at one place: `[a, b]`.
    Coincident,
    /// A point on the infinite line through two: `[p, start, end]`.
    PointOnLine,
    /// A point held at `at`: `[p]`.
    Fix {
        /// Where.
        at: Point3,
    },
    /// A line along a coordinate axis: `[start, end]`.
    AlongAxis {
        /// The axis.
        axis: Axis,
    },
    /// The distance between two points: `[a, b]`.
    Distance {
        /// mm.
        value: f64,
    },
    /// How far `b` is past `a` along an axis (before it, when `reversed`): `[a, b]`.
    AxisDistance {
        /// The axis.
        axis: Axis,
        /// Measured the other way.
        reversed: bool,
        /// mm.
        value: f64,
    },
    /// The angle between two lines' directions, each from its start to its end or reversed:
    /// `[a start, a end, b start, b end]`.
    Angle {
        /// `a` runs from its end to its start.
        a_reversed: bool,
        /// `b` runs from its end to its start.
        b_reversed: bool,
        /// Radians, 0 to π.
        value: f64,
    },
    /// The radius of the circle through an arc's three points: `[start, through, end]`.
    Radius {
        /// mm.
        value: f64,
    },
    /// Two lines parallel: `[a start, a end, b start, b end]`.
    Parallel,
    /// Two lines square: `[a start, a end, b start, b end]`.
    Perpendicular,
    /// The second line on the first's line: `[a start, a end, b start, b end]`.
    Collinear,
    /// Two lines of one length (`[a start, a end, b start, b end]`), or two arcs of one radius
    /// (`[a start, a through, a end, b start, b through, b end]`).
    Equal {
        /// Arcs, not lines.
        arcs: bool,
    },
    /// A line leaving an arc's end the way the arc runs on past it, its end held on the arc's:
    /// `[line start, line end, arc start, arc through, arc end]`.
    Tangent {
        /// The line's end at the arc is its end, not its start.
        line_at_end: bool,
        /// The arc's end the line meets is its end, not its start.
        arc_at_end: bool,
    },
    /// A line parallel to a plane: `[start, end]`.
    ParallelToPlane {
        /// The plane.
        plane: WirePlane,
    },
    /// A point on a plane: `[p]`.
    OnPlane {
        /// The plane.
        plane: WirePlane,
    },
    /// A point's distance from a plane, before it when `reversed`: `[p]`.
    PlaneDistance {
        /// The plane.
        plane: WirePlane,
        /// Behind the plane.
        reversed: bool,
        /// mm.
        value: f64,
    },
    /// The angle a line rises at to a plane, 0 to π/2: `[start, end]`.
    PlaneAngle {
        /// The plane.
        plane: WirePlane,
        /// Rising behind the plane.
        reversed: bool,
        /// Radians.
        value: f64,
    },
    /// A point on a curve's infinite line (two operands) or whole circle (three):
    /// `[p, curve points…]`.
    PointOnCurve,
}

impl WireKind {
    /// How many operand points it reads; `None` for [`WireKind::PointOnCurve`] (one, then two
    /// or three of its curve).
    pub fn operands(&self) -> Option<usize> {
        Some(match self {
            WireKind::Fix { .. } | WireKind::OnPlane { .. } | WireKind::PlaneDistance { .. } => 1,
            WireKind::Coincident
            | WireKind::AlongAxis { .. }
            | WireKind::Distance { .. }
            | WireKind::AxisDistance { .. }
            | WireKind::ParallelToPlane { .. }
            | WireKind::PlaneAngle { .. } => 2,
            WireKind::PointOnLine | WireKind::Radius { .. } => 3,
            WireKind::Angle { .. }
            | WireKind::Parallel
            | WireKind::Perpendicular
            | WireKind::Collinear
            | WireKind::Equal { arcs: false } => 4,
            WireKind::Tangent { .. } => 5,
            WireKind::Equal { arcs: true } => 6,
            WireKind::PointOnCurve => return None,
        })
    }

    /// Whether it can be read of `n` points.
    pub(super) fn reads(&self, n: usize) -> bool {
        self.operands()
            .map_or(matches!(n, 3 | 4), |operands| n == operands)
    }

    /// A dimension's value (mm, or radians for an angle).
    pub fn value(&self) -> Option<f64> {
        match self {
            WireKind::Distance { value }
            | WireKind::AxisDistance { value, .. }
            | WireKind::Angle { value, .. }
            | WireKind::Radius { value }
            | WireKind::PlaneDistance { value, .. }
            | WireKind::PlaneAngle { value, .. } => Some(*value),
            _ => None,
        }
    }

    /// Whether its residuals say how far a point has still to go: lengths, not angles (an
    /// angle's residual is weighed into mm too, but turning a line moves its end along an arc,
    /// in steps). Direction rows weighed into mm would let a turned line step far.
    pub(super) fn in_mm(&self) -> bool {
        !matches!(
            self,
            WireKind::Angle { .. }
                | WireKind::PlaneAngle { .. }
                | WireKind::Parallel
                | WireKind::Perpendicular
                | WireKind::ParallelToPlane { .. }
                | WireKind::Collinear
                | WireKind::Tangent { .. }
        )
    }

    /// What a dimension measures with its operands at `at`; `None` where it measures nothing
    /// (an arc whose points are in a line has no radius) or is no dimension.
    pub fn measure(&self, at: &[Point3]) -> Option<f64> {
        let p = |i: usize| {
            at.get(i)
                .map_or_else(|| V::of([0.0; 3]), |q| V::<f64>::of(xyz(*q)))
        };
        let v = match self {
            WireKind::Distance { .. } => (p(1) - p(0)).len(),
            WireKind::AxisDistance { axis, reversed, .. } => {
                let d = plane_distance(p(1), p(0), V::of(vxyz(axis_unit(*axis))));
                if *reversed { -d } else { d }
            }
            WireKind::Angle {
                a_reversed,
                b_reversed,
                ..
            } => {
                let (u, v) = (
                    directed(p(0), p(1), *a_reversed),
                    directed(p(2), p(3), *b_reversed),
                );
                Num::atan2(u.cross(v).len(), u.dot(v))
            }
            WireKind::Radius { .. } => {
                let (a, b, c) = (p(0), p(1), p(2));
                let twice_area = (b - a).cross(c - a).len();
                if twice_area <= 1e-12 * ((b - a).len() * (a - c).len()).max(1e-300) {
                    return None;
                }
                (b - a).len() * (c - b).len() * (a - c).len() / (2.0 * twice_area)
            }
            WireKind::PlaneDistance {
                plane, reversed, ..
            } => {
                let d = plane_distance(p(0), V::of(xyz(plane.origin)), V::of(vxyz(plane.normal)));
                if *reversed { -d } else { d }
            }
            WireKind::PlaneAngle { plane, .. } => {
                plane_angle(p(0), p(1), V::of(vxyz(plane.normal))).0.abs()
            }
            _ => return None,
        };
        v.is_finite().then_some(v)
    }

    /// Its residuals from its operands' positions, in [`WireKind::operands`] order, appended to
    /// `out`.
    pub(super) fn residuals<T: Num>(&self, at: &[V<T>], out: &mut Vec<T>) {
        let zero = V::of([0.0; 3]);
        let p = |i: usize| at.get(i).copied().unwrap_or(zero);
        match self {
            WireKind::Coincident => out.extend((p(0) - p(1)).xyz()),
            WireKind::PointOnLine | WireKind::PointOnCurve => {
                point_on_curve(p(0), at.get(1..).unwrap_or(&[]), out);
            }
            WireKind::Fix { at } => out.extend((p(0) - V::of(xyz(*at))).xyz()),
            WireKind::AlongAxis { axis } => {
                let d = p(1) - p(0);
                out.extend(match axis {
                    Axis::X => [d.y, d.z],
                    Axis::Y => [d.z, d.x],
                    Axis::Z => [d.x, d.y],
                });
            }
            WireKind::Distance { value } => out.push((p(1) - p(0)).len() - T::num(*value)),
            WireKind::AxisDistance {
                axis,
                reversed,
                value,
            } => {
                let d = plane_distance(p(1), p(0), V::of(vxyz(axis_unit(*axis))));
                out.push(if *reversed { -d } else { d } - T::num(*value));
            }
            WireKind::Angle {
                a_reversed,
                b_reversed,
                value,
            } => {
                // Weighed by the lines' size (a constant of the step, so shrinking a line gains
                // nothing): residuals in mm, so the angle weighs as much as a length at any size.
                let (du, dv) = (
                    directed(p(0), p(1), *a_reversed),
                    directed(p(2), p(3), *b_reversed),
                );
                let (u, v, w) = (unit(du), unit(dv), size(du, dv));
                if *value <= PARALLEL_ANGLE {
                    // The same direction: smooth where the lines are parallel, unlike the angle.
                    out.extend((u - v).scale(w).xyz());
                } else if *value >= core::f64::consts::PI - PARALLEL_ANGLE {
                    out.extend((u + v).scale(w).xyz());
                } else {
                    // The angle itself: smooth everywhere but where the lines are parallel,
                    // which this value is not (a solve that starts there is nudged off it).
                    out.push((u.cross(v).len().atan2(u.dot(v)) - T::num(*value)) * w);
                }
            }
            WireKind::Radius { value } => {
                out.push(circumradius(p(0), p(1), p(2)) - T::num(*value));
            }
            // Directions are compared as units, then weighed by the lines' size: residuals in
            // mm, so a direction weighs as much as a length at any size.
            WireKind::Parallel => {
                let (u, v) = (p(1) - p(0), p(3) - p(2));
                out.extend(unit(u).cross(unit(v)).scale(size(u, v)).xyz());
            }
            // Zero gradient where they start parallel: such a start is nudged off.
            WireKind::Perpendicular => {
                let (u, v) = (p(1) - p(0), p(3) - p(2));
                out.push(unit(u).dot(unit(v)) * size(u, v));
            }
            WireKind::Collinear => {
                let (u, v) = (p(1) - p(0), p(3) - p(2));
                let d = unit(u);
                out.extend(d.cross(unit(v)).scale(size(u, v)).xyz());
                // b's start on a's line too.
                out.extend((p(2) - p(0)).cross(d).xyz());
            }
            WireKind::Equal { arcs: true } => {
                out.push(circumradius(p(0), p(1), p(2)) - circumradius(p(3), p(4), p(5)));
            }
            WireKind::Equal { arcs: false } => {
                out.push((p(1) - p(0)).len() - (p(3) - p(2)).len());
            }
            WireKind::Tangent {
                line_at_end,
                arc_at_end,
            } => {
                // Where the arc ends, the way it runs on past that end: the circle's direction
                // about its normal (the arc runs from start through to end about it), out of
                // the arc. The line leaves the shared end that way, so it cannot fold back.
                let (s, m, e) = (p(2), p(3), p(4));
                let n = (m - s).cross(e - s);
                let center = circumcenter(s, m, e);
                let (at, out_of) = if *arc_at_end {
                    (e, T::num(1.0))
                } else {
                    (s, -T::num(1.0))
                };
                let along = unit(n.cross(at - center)).scale(out_of);
                let (near, far) = if *line_at_end {
                    (p(1), p(0))
                } else {
                    (p(0), p(1))
                };
                out.extend(
                    (unit(far - near) - along)
                        .scale(weight((far - near).len()))
                        .xyz(),
                );
                // And the line's end held on the arc's end.
                out.extend((near - at).xyz());
            }
            WireKind::ParallelToPlane { plane } => {
                let u = p(1) - p(0);
                out.push(unit(u).dot(V::of(vxyz(plane.normal))) * weight(u.len()));
            }
            WireKind::OnPlane { plane } => {
                out.push(plane_distance(
                    p(0),
                    V::of(xyz(plane.origin)),
                    V::of(vxyz(plane.normal)),
                ));
            }
            WireKind::PlaneDistance {
                plane,
                reversed,
                value,
            } => {
                let d = plane_distance(p(0), V::of(xyz(plane.origin)), V::of(vxyz(plane.normal)));
                out.push(if *reversed { -d } else { d } - T::num(*value));
            }
            WireKind::PlaneAngle {
                plane,
                reversed,
                value,
            } => plane_angle_residual(
                p(0),
                p(1),
                V::of(vxyz(plane.normal)),
                *reversed,
                *value,
                out,
            ),
        }
    }

    /// Its residuals in plain numbers.
    pub(super) fn residuals_at(&self, at: &[Point3]) -> Vec<f64> {
        let at: Vec<V<f64>> = at.iter().map(|p| V::of(xyz(*p))).collect();
        let mut out = Vec::new();
        self.residuals(&at, &mut out);
        out
    }

    /// How many residuals it has with `operands` points.
    pub(super) fn rows(&self, operands: usize) -> usize {
        self.residuals_at(&vec![Point3::new(0.0, 0.0, 0.0); operands])
            .len()
    }
}

/// A line's direction from `a` to `b`, or from `b` to `a` when `reversed`.
fn directed<P: core::ops::Sub<Output = P>>(a: P, b: P, reversed: bool) -> P {
    if reversed { a - b } else { b - a }
}

/// A point's coordinates.
pub(super) fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// A vector's coordinates.
fn vxyz(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}
