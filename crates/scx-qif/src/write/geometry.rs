// Written for solidcorex. Apache-2.0.
//! The kernel's curves and surfaces as QIF's, in mm and radians.
//!
//! The forms come from the STEP writer's mapping ([`scx_step::write::geometry`]), exact. What
//! QIF adds is that nothing is unbounded: a curve has its `domain`, and a plane, cylinder or
//! cone the piece of it that the face needs ([`Reach`]).
//!
//! The schema's text leaves these open; they are read off the DMSC's published sample models
//! (NIST CTC and FTC, `qif-community`), whose vertices lie where these rules put them:
//!
//! - an arc's `domain` is in radians from `DirBeg`, counter-clockwise about `Normal`;
//! - `AxisPoint` is the end of a cylinder or cone where the height is 0, `DiameterBottom` is
//!   the cone's diameter there, and the axis points to the other end;
//! - a net's control points run along u fastest;
//! - a surface's own normal is `∂S/∂u × ∂S/∂v`: `DirU × DirV` of a plane, away from the axis
//!   of a cylinder, cone, sphere or torus.

use scx_brep::Edge;
use scx_brep::EdgeShape;
use scx_num::eft::less_product;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{norm3_upper, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_p21::part42::geom::{self as g, Placement};
use scx_step::write::{Unwritable, geometry};
use scx_surface::Surface;

use super::LengthUnit;

pub(super) type V3 = [f64; 3];

/// A curve over its `domain`.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Curve {
    Segment {
        ends: [V3; 2],
    },
    Arc {
        radius: f64,
        frame: Axes,
        domain: [f64; 2],
    },
    Ellipse {
        semi: [f64; 2],
        frame: Axes,
        domain: [f64; 2],
    },
    Nurbs {
        order: usize,
        knots: Vec<f64>,
        points: Vec<V3>,
        weights: Option<Vec<f64>>,
        domain: [f64; 2],
        /// How far `points` are from the kernel's own ([`unlike`]), in mm.
        off: f64,
    },
}

/// A surface, as much of it as its face needs.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Shape {
    Plane {
        frame: Axes,
        domain: [[f64; 2]; 2],
    },
    Cylinder {
        frame: Axes,
        diameter: f64,
        length: f64,
    },
    Cone {
        frame: Axes,
        /// At the axis point, then at the other end.
        diameters: [f64; 2],
        length: f64,
    },
    Sphere {
        frame: Axes,
        diameter: f64,
    },
    Torus {
        frame: Axes,
        major: f64,
        minor: f64,
    },
    Nurbs {
        orders: [usize; 2],
        knots: [Vec<f64>; 2],
        /// Along u fastest.
        points: Vec<V3>,
        weights: Option<Vec<f64>>,
    },
}

/// How far a curve or surface may be from the kernel's own by the rounding of its numbers: what
/// a tolerance between two of them has to allow for. A reader's own arithmetic is not in it.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Rounding {
    /// By how its form is stated, in mm.
    own: f64,
    /// The sizes, in mm, of the lengths that move it when each is a little off.
    lengths: f64,
}

/// Twice the relative error of one rounding.
const EPS: f64 = f64::EPSILON;

/// How far a point at distance 1 along a frame's axes may be from where exact axes put it: they
/// are unit, and square to each other, to 8 [`EPS`] in their products
/// ([`scx_num::frame::AXIS_TOLERANCE`]), and the third is a rounded product. The kernel's points
/// run along the axes as they are; a diameter is written as if they were exact.
const AXES: f64 = 10.0 * EPS;

impl Rounding {
    /// In `unit`, but still as mm. A length is rounded as decimal text (which reads back as the
    /// same `f64`, but is another number), and in another unit than mm by the division too: each
    /// time by half of [`EPS`] of itself at most.
    pub fn of(self, unit: LengthUnit) -> f64 {
        match unit {
            LengthUnit::Millimetre => self.own + EPS / 2.0 * self.lengths,
            LengthUnit::Inch => self.own + EPS * self.lengths,
        }
    }

    /// A point's.
    pub fn point(p: V3) -> Self {
        Self {
            own: 0.0,
            lengths: size(p),
        }
    }
}

/// The length of `a`.
fn size(a: V3) -> f64 {
    fmath::hypot(fmath::hypot(a[0], a[1]), a[2])
}

/// The greatest length of `points`. A spline moves by no more than its control points do, so
/// this stands for all of it: its weights are above 0, and they, its knots and its trim are
/// written exactly.
fn farthest(points: &[V3]) -> f64 {
    points.iter().map(|p| size(*p)).fold(0.0, f64::max)
}

/// How far at most any of `points`, as they are written, is from the one the kernel evaluates,
/// rounded up: a rational spline's points are made of `w P`, rounded (`weighted`). With little
/// weight that runs out of digits, and the control points kept are any distance from it;
/// [`scx_step::write::geometry`] gives the evaluated ones there. As [`farthest`], it
/// stands for the whole spline. Infinite where no bound is found.
fn unlike(points: &[V3], weighted: &[V3], weights: &[f64]) -> f64 {
    /// 2^537. Twice it brings the least weight there is to 1.
    const UP: f64 = f64::from_bits((1023 + 537) << 52);
    /// 2^-400, far above where a product loses digits.
    const SMALL: f64 = f64::from_bits((1023 - 400) << 52);
    let each = points.iter().zip(weighted).zip(weights);
    each.map(|((p, h), &w)| {
        // Exact, or infinite, and then so is the bound.
        let up = |x: f64| if w < SMALL { x * UP * UP } else { x };
        let w = up(w);
        let mut apart = [0.0; 3];
        for ((apart, h), p) in apart.iter_mut().zip(h).zip(p) {
            let (gap, err) = less_product(up(*h), *p, w);
            if gap != 0.0 || err != 0.0 {
                *apart = round_up(gap.abs() + err);
            }
        }
        let gap = norm3_upper(apart);
        if gap == 0.0 { 0.0 } else { round_up(gap / w) }
    })
    .fold(0.0, f64::max)
}

/// An origin with its z and x axes, unit vectors square to each other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Axes {
    pub origin: V3,
    pub z: V3,
    pub x: V3,
}

impl Axes {
    /// `p`'s, the axes it leaves out as ISO 10303-42 defaults them.
    fn of(p: &Placement) -> Self {
        Self {
            origin: p.origin,
            z: p.axis.unwrap_or([0.0, 0.0, 1.0]),
            x: p.ref_direction.unwrap_or([1.0, 0.0, 0.0]),
        }
    }

    pub fn y(&self) -> V3 {
        cross(self.z, self.x)
    }

    /// These axes with the origin `h` along z.
    fn raised(self, h: f64) -> Self {
        Self {
            origin: along(self.origin, self.z, h),
            ..self
        }
    }
}

pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(super) fn minus(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `p` moved by `h` along `d`.
pub(super) fn along(p: V3, d: V3, h: f64) -> V3 {
    [p[0] + h * d[0], p[1] + h * d[1], p[2] + h * d[2]]
}

pub(super) fn distance(a: V3, b: V3) -> f64 {
    let d = minus(a, b);
    dot(d, d).sqrt()
}

pub(super) const fn point(p: Point3) -> V3 {
    [p.x, p.y, p.z]
}

/// Each knot as often as its multiplicity says.
fn full_knots(knots: &[f64], mults: &[usize]) -> Vec<f64> {
    knots
        .iter()
        .zip(mults)
        .flat_map(|(k, m)| std::iter::repeat_n(*k, *m))
        .collect()
}

/// `edge`'s curve from its first vertex to its second, at `ends`; `None` for a collapsed edge,
/// which has no curve.
///
/// A line runs from vertex to vertex, as in the other formats: that is within the accuracy the
/// edge records of its own line. Every other curve is the kernel's own.
pub(super) fn curve(edge: Edge<'_>, ends: [V3; 2]) -> Result<Option<Curve>, Unwritable> {
    let EdgeShape::Curve { curve: c, interval } = &edge.geometry().shape else {
        return Ok(None);
    };
    curve_over(c, [interval.min(), interval.max()], ends).map(Some)
}

/// `c` over `domain`, which ends at `ends`.
fn curve_over(c: &scx_curve::Curve, domain: [f64; 2], ends: [V3; 2]) -> Result<Curve, Unwritable> {
    Ok(match geometry::curve(c)? {
        g::Curve::Line { .. } => Curve::Segment { ends },
        g::Curve::Circle { position, radius } => Curve::Arc {
            radius,
            frame: Axes::of(&position),
            domain,
        },
        g::Curve::Ellipse {
            position,
            semi_axis_1,
            semi_axis_2,
        } => {
            // An ellipse longer along its frame's y is stated from that axis, a quarter turn on
            // (`scx_step::write::geometry::curve`).
            let turned = matches!(c, scx_curve::Curve::Ellipse(k) if k.semi_x() < k.semi_y());
            let from = if turned {
                core::f64::consts::FRAC_PI_2
            } else {
                0.0
            };
            Curve::Ellipse {
                semi: [semi_axis_1, semi_axis_2],
                frame: Axes::of(&position),
                domain: domain.map(|t| t - from),
            }
        }
        g::Curve::BSpline(s) => Curve::Nurbs {
            order: s.degree + 1,
            knots: full_knots(&s.knots, &s.multiplicities),
            off: match c {
                scx_curve::Curve::Nurbs(n) => match (n.weighted_points(), n.weights()) {
                    (Some(h), Some(w)) => Some(unlike(&s.points, h, w)),
                    _ => Some(0.0),
                },
                _ => None,
            }
            .filter(|off| off.is_finite())
            .ok_or(Unwritable::Curve)?,
            points: s.points,
            weights: s.weights,
            domain,
        },
        // The schema's text does not say what a parabola's or hyperbola's A and B are.
        _ => return Err(Unwritable::Curve),
    })
}

/// The boundary of a face, for how far its surface has to reach. A height along an axis, or a
/// distance along a plane, has no extreme inside a face of a cylinder, cone or plane, so the
/// boundary's extremes are the face's.
#[derive(Default)]
pub(super) struct Reach {
    pub points: Vec<V3>,
    pub curves: Vec<Curve>,
}

impl Reach {
    /// The least and greatest `(p - o)·d` over the boundary, `None` for a face without one. For
    /// a spline it is its control points' range, which holds the curve.
    fn along(&self, o: V3, d: V3) -> Option<[f64; 2]> {
        let mut range: Option<[f64; 2]> = None;
        let mut take = |x: f64| {
            range = Some(range.map_or([x, x], |[a, b]| [a.min(x), b.max(x)]));
        };
        let at = |p: V3| dot([p[0] - o[0], p[1] - o[1], p[2] - o[2]], d);
        for p in &self.points {
            take(at(*p));
        }
        for c in &self.curves {
            let (frame, [a, b], domain) = match c {
                Curve::Segment { ends } => {
                    for p in ends {
                        take(at(*p));
                    }
                    continue;
                }
                Curve::Nurbs { points, .. } => {
                    for p in points {
                        take(at(*p));
                    }
                    continue;
                }
                Curve::Arc {
                    radius,
                    frame,
                    domain,
                } => (frame, [*radius; 2], *domain),
                Curve::Ellipse {
                    semi,
                    frame,
                    domain,
                } => (frame, *semi, *domain),
            };
            // `h + m cos t + n sin t`: its ends, and its extremes where they are on the arc.
            let (h, m, n) = (at(frame.origin), a * dot(frame.x, d), b * dot(frame.y(), d));
            let height = |t: f64| {
                let (s, c) = fmath::sin_cos(t);
                h + m * c + n * s
            };
            for t in domain {
                take(height(t));
            }
            let swing = fmath::hypot(m, n);
            let peak = fmath::atan2(n, m);
            for (t, x) in [(peak, h + swing), (peak + core::f64::consts::PI, h - swing)] {
                let turn = core::f64::consts::TAU;
                // The first time at or after the arc's start that the angle comes round.
                if t + ((domain[0] - t) / turn).ceil() * turn <= domain[1] {
                    take(x);
                }
            }
        }
        range
    }
}

/// How far round its axis a face of a round surface goes, and for a sphere or torus how far
/// from pole to pole or round the tube, in radians as the surface's element counts them;
/// `None` for all the way.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Sweep {
    pub longitude: Option<[f64; 2]>,
    pub latitude: Option<[f64; 2]>,
}

/// The sweep of the face of `s` whose region is in `uv`, `shape` being what is written of it.
pub(super) fn sweep(s: &Surface, shape: &Shape, uv: Extent2d) -> Sweep {
    let (frame, major) = match shape {
        Shape::Cylinder { frame, .. } | Shape::Cone { frame, .. } | Shape::Sphere { frame, .. } => {
            (frame, 0.0)
        }
        Shape::Torus { frame, major, .. } => (frame, major / 2.0),
        Shape::Plane { .. } | Shape::Nurbs { .. } => return Sweep::default(),
    };
    let (lo, hi) = (uv.min(), uv.max());
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    // The point's coordinates along the frame's axes.
    let local = |u: f64, v: f64| {
        let d = minus(point(s.point(Point2::new(u, v))), frame.origin);
        [dot(d, frame.x), dot(d, frame.y()), dot(d, frame.z)]
    };
    let longitude = |u: f64| {
        let [x, y, _] = local(u, mid.y);
        fmath::atan2(y, x)
    };
    let latitude = |v: f64| {
        let [x, y, z] = local(mid.x, v);
        fmath::atan2(z, fmath::hypot(x, y) - major)
    };
    let domain = s.domain();
    let turn = turned(longitude, [lo.x, hi.x], domain.u.period());
    let latitude = match shape {
        Shape::Torus { .. } => turned(latitude, [lo.y, hi.y], domain.v.period()),
        Shape::Sphere { .. } => {
            let [a, b] = [latitude(lo.y), latitude(hi.y)];
            let [a, b] = [a.min(b), a.max(b)];
            let pole = core::f64::consts::FRAC_PI_2 - 1e-9;
            (a > -pole || b < pole).then_some([a, b])
        }
        _ => None,
    };
    Sweep {
        longitude: turn,
        latitude,
    }
}

/// The range of `angle` as its parameter goes over `[a, b]`, from its start counter-clockwise;
/// `None` for a whole period. The angle runs one way all along.
fn turned(angle: impl Fn(f64) -> f64, [a, b]: [f64; 2], period: Option<f64>) -> Option<[f64; 2]> {
    let whole = period?;
    if b - a > whole * (1.0 - 1e-9) {
        return None;
    }
    let turn = core::f64::consts::TAU;
    let [from, mid, to] = [angle(a), angle(0.5 * (a + b)), angle(b)];
    let after = |x: f64| (x - from).rem_euclid(turn);
    Some(if after(mid) <= after(to) {
        [from, from + after(to)]
    } else {
        [to, to + (from - to).rem_euclid(turn)]
    })
}

/// `s` over the face whose boundary is `reach`, and how far its numbers' rounding moves it.
///
/// What is counted, beside each length's change of unit ([`Rounding::of`]): a plane's `DirV` is
/// a rounded product, which tilts it about its origin, as the decimals of any direction do; a
/// diameter is that of exact axes ([`AXES`]); a spline's control points are not quite those the
/// kernel evaluates ([`unlike`]); a
/// cylinder's or cone's `AxisPoint` is moved along the axis, which rounds twice at the size of
/// what is added; a cone's diameters go
/// through the tangent of its angle, whose error across the wall grows with the wall's length.
///
/// # Errors
///
/// [`Unwritable::Surface`] for a surface with no form here (a procedural one, a torus that
/// meets itself) or whose control points cannot be bounded, and for a plane, cylinder or cone whose face has no boundary or no height.
pub(super) fn surface(s: &Surface, reach: &Reach) -> Result<(Shape, Rounding), Unwritable> {
    let none = Unwritable::Surface;
    let along = |o: V3, d: V3| {
        reach
            .along(o, d)
            .filter(|[a, b]| a < b)
            .ok_or(Unwritable::Surface)
    };
    Ok(match geometry::surface(s)? {
        g::Surface::Plane { position } => {
            let frame = Axes::of(&position);
            let domain = [
                along(frame.origin, frame.x)?,
                along(frame.origin, frame.y())?,
            ];
            let [u, v] = domain.map(|[a, b]| a.abs().max(b.abs()));
            let rounding = Rounding {
                own: 4.0 * EPS * fmath::hypot(u, v),
                lengths: size(frame.origin),
            };
            (Shape::Plane { frame, domain }, rounding)
        }
        g::Surface::Cylinder { position, radius } => {
            let frame = Axes::of(&position);
            let [a, b] = along(frame.origin, frame.z)?;
            let far = size(frame.origin) + a.abs();
            let rounding = Rounding {
                own: EPS * (far + (b - a)) + AXES * radius,
                lengths: far + radius,
            };
            let shape = Shape::Cylinder {
                frame: frame.raised(a),
                diameter: 2.0 * radius,
                length: b - a,
            };
            (shape, rounding)
        }
        g::Surface::Cone {
            position,
            radius,
            semi_angle,
        } => {
            let frame = Axes::of(&position);
            let slope = fmath::tan(semi_angle);
            let [a, b] = along(frame.origin, frame.z)?;
            // Never past the apex, which rounding could reach.
            let a = a.max(-radius / slope);
            if a >= b || a.is_nan() {
                return Err(none);
            }
            let far = size(frame.origin) + a.abs();
            let wall = radius + a.abs().max(b.abs()) * fmath::hypot(1.0, slope);
            let rounding = Rounding {
                own: EPS * far + (10.0 * EPS + AXES) * wall,
                lengths: far + 3.0 * wall,
            };
            let shape = Shape::Cone {
                frame: frame.raised(a),
                diameters: [a, b].map(|h| (2.0 * (radius + h * slope)).max(0.0)),
                length: b - a,
            };
            (shape, rounding)
        }
        g::Surface::Sphere { position, radius } => {
            let rounding = Rounding {
                own: AXES * radius,
                lengths: size(position.origin) + radius,
            };
            let shape = Shape::Sphere {
                frame: Axes::of(&position),
                diameter: 2.0 * radius,
            };
            (shape, rounding)
        }
        g::Surface::Torus {
            position,
            major_radius,
            minor_radius,
        } => {
            let rounding = Rounding {
                own: (EPS + AXES) * (major_radius + minor_radius),
                lengths: size(position.origin) + major_radius + minor_radius,
            };
            let shape = Shape::Torus {
                frame: Axes::of(&position),
                major: 2.0 * major_radius,
                minor: 2.0 * minor_radius,
            };
            (shape, rounding)
        }
        g::Surface::BSpline(b) => {
            let nv = b.points.first().map_or(0, Vec::len);
            if nv == 0 || b.points.iter().any(|row| row.len() != nv) {
                return Err(none);
            }
            let points = u_fastest(&b.points, nv);
            let off = match s {
                Surface::Nurbs(n) => match (n.weighted_points(), n.weights()) {
                    (Some(h), Some(w)) => unlike(&b.points.concat(), h.points(), w.points()),
                    _ => 0.0,
                },
                _ => return Err(none),
            };
            if !off.is_finite() {
                return Err(none);
            }
            let rounding = Rounding {
                own: off,
                lengths: farthest(&points),
            };
            let shape = Shape::Nurbs {
                orders: [b.u_degree + 1, b.v_degree + 1],
                knots: [
                    full_knots(&b.u_knots, &b.u_multiplicities),
                    full_knots(&b.v_knots, &b.v_multiplicities),
                ],
                points,
                weights: b.weights.as_ref().map(|w| u_fastest(w, nv)),
            };
            (shape, rounding)
        }
        _ => return Err(none),
    })
}

/// The entries of `rows` (each of constant u, `nv` long), along u fastest.
fn u_fastest<T: Copy>(rows: &[Vec<T>], nv: usize) -> Vec<T> {
    (0..nv)
        .flat_map(|j| rows.iter().filter_map(move |row| row.get(j).copied()))
        .collect()
}

fn finite(xs: &[f64]) -> bool {
    xs.iter().all(|x| x.is_finite())
}

impl Axes {
    fn is_finite(&self) -> bool {
        finite(&self.origin) && finite(&self.z) && finite(&self.x)
    }
}

impl Curve {
    /// How far its numbers' rounding moves it, and what its control points were off before. A conic's second axis is the product of the other
    /// two, rounded, on directions that are decimals; an ellipse's domain may be a quarter turn
    /// off the kernel's, which rounds at the size of its angles.
    pub fn rounding(&self) -> Rounding {
        match self {
            Self::Segment { ends } => Rounding {
                own: 0.0,
                lengths: farthest(ends),
            },
            Self::Arc { radius, frame, .. } => Rounding {
                own: (4.0 * EPS + AXES) * radius,
                lengths: size(frame.origin) + radius,
            },
            Self::Ellipse {
                semi: [a, _],
                frame,
                domain,
            } => Rounding {
                own: a * (AXES + EPS * (6.0 + domain[0].abs().max(domain[1].abs()))),
                lengths: size(frame.origin) + a,
            },
            Self::Nurbs { points, off, .. } => Rounding {
                own: *off,
                lengths: farthest(points),
            },
        }
    }

    /// Whether every number in it is finite.
    pub fn is_finite(&self) -> bool {
        match self {
            Self::Segment { ends } => finite(ends.as_flattened()),
            Self::Arc {
                radius,
                frame,
                domain,
            } => radius.is_finite() && frame.is_finite() && finite(domain),
            Self::Ellipse {
                semi,
                frame,
                domain,
            } => finite(semi) && frame.is_finite() && finite(domain),
            Self::Nurbs {
                knots,
                points,
                weights,
                domain,
                off,
                ..
            } => {
                off.is_finite()
                    && finite(knots)
                    && finite(points.as_flattened())
                    && weights.as_ref().is_none_or(|w| finite(w))
                    && finite(domain)
            }
        }
    }
}

impl Shape {
    /// Whether every number in it is finite.
    pub fn is_finite(&self) -> bool {
        match self {
            Self::Plane { frame, domain } => frame.is_finite() && finite(domain.as_flattened()),
            Self::Cylinder {
                frame,
                diameter,
                length,
            } => frame.is_finite() && finite(&[*diameter, *length]),
            Self::Cone {
                frame,
                diameters: [a, b],
                length,
            } => frame.is_finite() && finite(&[*a, *b, *length]),
            Self::Sphere { frame, diameter } => frame.is_finite() && diameter.is_finite(),
            Self::Torus {
                frame,
                major,
                minor,
            } => frame.is_finite() && finite(&[*major, *minor]),
            Self::Nurbs {
                knots: [u, v],
                points,
                weights,
                ..
            } => {
                finite(u)
                    && finite(v)
                    && finite(points.as_flattened())
                    && weights.as_ref().is_none_or(|w| finite(w))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// An ellipse longer along its frame's y is stated from that axis, so its domain moves by a
    /// quarter turn and its points stay the kernel's.
    #[test]
    fn a_tall_ellipse_keeps_its_points_over_its_domain() {
        let frame = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 1.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            for [a, b] in [[1.0, 3.0], [3.0, 1.0]] {
                let own = scx_curve::Curve::Ellipse(
                    scx_curve::Ellipse::new(frame, Length::from_mm(a), Length::from_mm(b), sense)
                        .unwrap(),
                );
                let over = [0.25, 2.0];
                let Curve::Ellipse {
                    semi,
                    frame: f,
                    domain,
                } = curve_over(&own, over, [[0.0; 3]; 2]).unwrap()
                else {
                    panic!("not an ellipse")
                };
                assert_eq!(semi, [3.0, 1.0]);
                for (t, s) in over.into_iter().zip(domain) {
                    let (sin, cos) = fmath::sin_cos(s);
                    let (x, y, q) = (f.x, f.y(), point(own.point(t)));
                    for i in 0..3 {
                        let p = f.origin[i] + semi[0] * cos * x[i] + semi[1] * sin * y[i];
                        assert!((p - q[i]).abs() < 1e-12, "{sense:?} {a} {b}: {p} {}", q[i]);
                    }
                }
            }
        }
    }

    /// The kernel's points run along a frame's axes as they are, up to 4 `EPS` from unit; the
    /// diameter written is that of unit axes, and the difference is allowed for.
    #[test]
    fn a_diameter_allows_for_axes_that_are_not_quite_unit() {
        let long = 1.0 + 3.0 * EPS;
        let axes = [Vec3::new(long, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
        let frame = Frame::from_axes(Point3::ORIGIN, axes[0], axes[1]).unwrap();
        let (r, out) = (Length::from_mm(1.0), Sense::Forward);
        let reach = Reach {
            points: vec![[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
            curves: Vec::new(),
        };
        let cylinder = scx_surface::Cylinder::new(frame, r, out).unwrap();
        let sphere = scx_surface::Sphere::new(frame, r, out).unwrap();
        for s in [Surface::Cylinder(cylinder), Surface::Sphere(sphere)] {
            let (shape, rounding) = surface(&s, &reach).unwrap();
            let (Shape::Cylinder { diameter, .. } | Shape::Sphere { diameter, .. }) = shape else {
                panic!("neither")
            };
            // On the x axis: at any height of the cylinder, half way between the sphere's poles.
            let at = Point2::new(0.0, 0.5);
            let off = s.point(at).x - diameter / 2.0;
            assert!(off > 2.0 * EPS, "{off}");
            assert!(rounding.of(LengthUnit::Millimetre) >= off, "{off}");
        }
    }

    /// The control points written against those the kernel evaluates: none apart where the
    /// products are exact, the whole of a coordinate that ran out of digits, no more than a
    /// rounding at common weights, and no document where there is no bound.
    #[test]
    fn a_splines_control_points_are_measured_against_its_numerators() {
        let tiny = f64::from_bits(1 << 14);
        let off = |p: V3, w: f64| unlike(&[p], &[p.map(|x| x * w)], &[w]);
        assert_eq!(off([1.0, -2.5, 3.0], tiny), 0.0);
        assert_eq!(off([0.1, 0.2, 0.3], 0.5), 0.0);
        let lost = off([5.0, 0.0, 2e-5], tiny);
        assert!((2e-5..2.000_001e-5).contains(&lost), "{lost}");
        let common = off([0.1, 0.2, 0.3], 0.7);
        assert!(common > 0.0 && common < EPS, "{common}");
        assert!(off([0.1, 0.2, 0.3], 1e300) < EPS);

        let over = |x: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [x, 0.0, 0.0]];
            let n = NurbsCurve::new(knots, points, Some(vec![tiny; 2])).unwrap();
            let c = scx_curve::Curve::Nurbs(Arc::new(n));
            curve_over(&c, [0.0, 1.0], [[0.0; 3]; 2])
        };
        assert!(over(1.0).is_ok());
        assert_eq!(over(1e307), Err(Unwritable::Curve));
    }

    /// The reach of an arc along a direction is exact: its top counts only if the arc has it.
    #[test]
    fn the_reach_of_an_arc_is_that_of_the_arc_and_not_of_its_circle() {
        let arc = |domain| Reach {
            points: Vec::new(),
            curves: vec![Curve::Arc {
                radius: 2.0,
                frame: Axes {
                    origin: [0.0; 3],
                    z: [0.0, 0.0, 1.0],
                    x: [1.0, 0.0, 0.0],
                },
                domain,
            }],
        };
        let up = |r: Reach| r.along([0.0; 3], [0.0, 1.0, 0.0]).unwrap();
        let near = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
            assert!((a - c).abs() < 1e-12 && (b - d).abs() < 1e-12, "{a} {b}");
        };
        let sixth = core::f64::consts::FRAC_PI_6;
        near(up(arc([0.0, sixth])), [0.0, 1.0]);
        near(up(arc([sixth, 5.0 * sixth])), [1.0, 2.0]);
        // The same arc a turn earlier, and one over the bottom.
        near(up(arc([-11.0 * sixth, -7.0 * sixth])), [1.0, 2.0]);
        near(up(arc([6.0 * sixth, 12.0 * sixth])), [-2.0, 0.0]);
        assert_eq!(Reach::default().along([0.0; 3], [0.0, 1.0, 0.0]), None);
    }
}
