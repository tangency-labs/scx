// Written for solidcorex. Apache-2.0.
//! The kernel's curves and surfaces as the model's carriers, in millimetres.
//!
//! The model's carriers are STEP's (CD0), so this is the STEP writer's own conversion
//! (`scx_step::carriers::to_part42_curve` and `to_part42_surface`: a reversed conic's frame with
//! its z turned, a cone that narrows as the cone that widens the other way, the surface's normal
//! against the face's) followed by a change of vocabulary from Part 42's data to the model's.
//! What the reader does in the other direction (`crate::carrier`) is the inverse of this, kind
//! by kind. A procedural surface is written by its definition where the model has one
//! (a revolution or an extrusion of a line, a conic in its own axes or a NURBS curve) and
//! otherwise as its net, which [`Approximation`](super::Approximation) records with the
//! certified distance from the definition.

use scx_p21::part42::geom::{self, BSplineCurve, BSplineSurface, Placement};
use scx_step::carriers::{to_part42_curve, to_part42_surface};
use scx_surface::{Generator, Procedural, Surface};

use crate::geometry::{CurveCarrier, Frame, NurbsCurve, NurbsSurface, SurfaceCarrier};

/// The frame of a Part 42 placement, both directions stated; `None` where the writer left one
/// out (it never does).
fn frame(p: &Placement) -> Option<Frame> {
    Some(Frame {
        origin: p.origin,
        axis: p.axis?,
        x: p.ref_direction?,
    })
}

/// A full knot vector from distinct knots and their multiplicities.
fn full(knots: &[f64], mults: &[usize]) -> Vec<f64> {
    knots
        .iter()
        .zip(mults)
        .flat_map(|(&k, &m)| core::iter::repeat_n(k, m))
        .collect()
}

fn nurbs_curve(b: &BSplineCurve) -> NurbsCurve {
    NurbsCurve {
        degree: u32::try_from(b.degree).unwrap_or(u32::MAX),
        knots: full(&b.knots, &b.multiplicities),
        points: b.points.clone(),
        weights: b.weights.clone(),
        periodic: false,
    }
}

fn nurbs_surface(b: &BSplineSurface) -> NurbsSurface {
    NurbsSurface {
        u_degree: u32::try_from(b.u_degree).unwrap_or(u32::MAX),
        v_degree: u32::try_from(b.v_degree).unwrap_or(u32::MAX),
        u_knots: full(&b.u_knots, &b.u_multiplicities),
        v_knots: full(&b.v_knots, &b.v_multiplicities),
        points: b.points.clone(),
        weights: b.weights.clone(),
        u_periodic: false,
        v_periodic: false,
    }
}

/// The carrier of a Part 42 curve of the kinds the STEP writer makes.
fn curve_of(c: &geom::Curve) -> Option<CurveCarrier> {
    Some(match c {
        geom::Curve::Line { origin, vector } => {
            let (o, m) = (vector.orientation, vector.magnitude);
            CurveCarrier::Line {
                origin: *origin,
                direction: [o[0] * m, o[1] * m, o[2] * m],
            }
        }
        geom::Curve::Circle { position, radius } => CurveCarrier::Circle {
            frame: frame(position)?,
            radius: *radius,
        },
        geom::Curve::Ellipse {
            position,
            semi_axis_1,
            semi_axis_2,
        } => CurveCarrier::Ellipse {
            frame: frame(position)?,
            major: *semi_axis_1,
            minor: *semi_axis_2,
        },
        geom::Curve::Parabola {
            position,
            focal_dist,
        } => CurveCarrier::Parabola {
            frame: frame(position)?,
            focal: *focal_dist,
        },
        geom::Curve::Hyperbola {
            position,
            semi_axis,
            semi_imag_axis,
        } => CurveCarrier::Hyperbola {
            frame: frame(position)?,
            major: *semi_axis,
            minor: *semi_imag_axis,
        },
        geom::Curve::BSpline(b) => CurveCarrier::Nurbs(nurbs_curve(b)),
        _ => return None,
    })
}

/// The model's carrier of a kernel curve over the same parameter.
pub(super) fn curve(c: &scx_curve::Curve) -> Option<CurveCarrier> {
    curve_of(&to_part42_curve(c).ok()?)
}

/// The carrier of a surface that has a Part 42 form, and whether its normal is the face's
/// natural one.
fn surface_of(s: &geom::Surface) -> Option<SurfaceCarrier> {
    Some(match s {
        geom::Surface::Plane { position } => SurfaceCarrier::Plane {
            frame: frame(position)?,
        },
        geom::Surface::Cylinder { position, radius } => SurfaceCarrier::Cylinder {
            frame: frame(position)?,
            radius: *radius,
        },
        geom::Surface::Cone {
            position,
            radius,
            semi_angle,
        } => SurfaceCarrier::Cone {
            frame: frame(position)?,
            radius: *radius,
            half_angle: *semi_angle,
        },
        geom::Surface::Sphere { position, radius } => SurfaceCarrier::Sphere {
            frame: frame(position)?,
            radius: *radius,
        },
        geom::Surface::Torus {
            position,
            major_radius,
            minor_radius,
        }
        // The horn torus, whose radii are equal: STEP writes it as the outer part of a degenerate
        // torus, and the model as the torus it is. Any other part is no torus of the model's.
        | geom::Surface::DegenerateTorus {
            position,
            major_radius,
            minor_radius,
            select_outer: true,
        } if *minor_radius <= *major_radius => SurfaceCarrier::Torus {
            frame: frame(position)?,
            major: *major_radius,
            minor: *minor_radius,
        },
        geom::Surface::BSpline(b) => SurfaceCarrier::Nurbs(nurbs_surface(b)),
        _ => return None,
    })
}

/// The carrier of a surface that is not procedural, and whether the face's natural normal is
/// the carrier's own.
pub(super) fn surface(s: &Surface) -> Option<(SurfaceCarrier, bool)> {
    let (written, agrees) = to_part42_surface(s).ok()?;
    Some((surface_of(&written)?, agrees))
}

/// A generator in its own axes as a curve carrier: a line, a circle or an ellipse whose
/// semi-diameters are square, or a NURBS curve. `None` for a conic whose conjugate
/// semi-diameters are not square (its principal axes are not computed here), which is written
/// as its net.
pub(super) fn generator(g: &Generator) -> Option<CurveCarrier> {
    match g {
        Generator::Line { origin, direction } => Some(CurveCarrier::Line {
            origin: origin.to_array(),
            direction: direction.to_array(),
        }),
        Generator::Conic { origin, a, b } => {
            let (la, lb) = (a.length(), b.length());
            // Square within 16 ε of the product, the bound the procedural kind itself uses.
            if !(la > 0.0 && lb > 0.0) || a.dot(*b).abs() > 16.0 * f64::EPSILON * la * lb {
                return None;
            }
            let f = Frame {
                origin: origin.to_array(),
                axis: a.cross(*b).to_array(),
                x: a.to_array(),
            };
            Some(if (la - lb).abs() <= 16.0 * f64::EPSILON * la.max(lb) {
                CurveCarrier::Circle {
                    frame: f,
                    radius: la,
                }
            } else {
                CurveCarrier::Ellipse {
                    frame: f,
                    major: la,
                    minor: lb,
                }
            })
        }
        Generator::Nurbs(n) => curve(&scx_curve::Curve::Nurbs(n.clone())),
        _ => None,
    }
}

/// The net of a procedural surface as a NURBS carrier.
pub(super) fn net(p: &Procedural) -> Option<SurfaceCarrier> {
    let net = Surface::Nurbs(std::sync::Arc::clone(p.shared_net()));
    surface(&net).map(|(c, _)| c)
}
