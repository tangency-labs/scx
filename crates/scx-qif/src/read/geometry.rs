// Written for solidcorex. Apache-2.0.
//! QIF's curves and surfaces as ISO 10303-42 data, by the conventions the writer states
//! (`write::geometry`), in mm.
//!
//! A surface's scales and offsets of its parameters (`scaleU`, `offsetV`) say nothing of its
//! shape and are passed over; `turnedV` turns its normal ([`turned`]).

use scx_num::fmath;
use scx_p21::part42::geom::{
    BSplineCurve, BSplineSurface, Curve, CurveForm, KnotSpec, Logical, Placement, Surface,
    SurfaceForm, Vector,
};

use super::agree::{Fit, Off, dot, judge, square, unit_known};
use super::document::{Document, R, Unread, V3, cross, direction, flag, may, moved, need, unit};
use super::model::ACCURACY;
use super::tree::At;

/// The highest order of a spline read.
const MAX_ORDER: usize = 33;

/// The element's core, which must not be placed by a transformation.
fn core<'t, 'a>(e: At<'t, 'a>) -> R<At<'t, 'a>> {
    if e.child("Transform").is_some() {
        return Err(Unread::Transform);
    }
    let mut cores = e.children().filter(|c| c.name().ends_with("Core"));
    match (cores.next(), cores.next()) {
        (Some(core), None) => Ok(core),
        (Some(_), Some(_)) => Err(Unread::Repeated("Core")),
        (None, _) => Err(Unread::Missing("Core")),
    }
}

fn placed(origin: V3, z: V3, x: V3) -> R<Placement> {
    // The reference direction only has to lie to one side of the axis.
    if unit(cross(z, x)).is_none() {
        return Err(Unread::Degenerate);
    }
    Ok(Placement {
        origin,
        axis: Some(z),
        ref_direction: Some(x),
    })
}

/// The 3-D curve `e` (`Curve13`).
pub(super) fn curve<'t, 'a>(d: &mut Document<'t, 'a>, e: At<'t, 'a>) -> R<Curve> {
    let c = core(e)?;
    let conic = |d: &Document<'t, 'a>| {
        placed(
            d.point(need(c, "Center")?)?,
            direction(need(c, "Normal")?)?,
            direction(need(c, "DirBeg")?)?,
        )
    };
    match e.name() {
        "Segment13" => {
            let a = d.point(need(c, "StartPoint")?)?;
            let b = d.point(need(c, "EndPoint")?)?;
            let along = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            Ok(Curve::Line {
                origin: a,
                vector: Vector {
                    orientation: unit(along).ok_or(Unread::Degenerate)?,
                    magnitude: 1.0,
                    scale: [1.0; 3],
                },
            })
        }
        "ArcCircular13" => Ok(Curve::Circle {
            position: conic(d)?,
            radius: d.size(c, "Radius")?,
        }),
        "ArcConic13" => {
            if c.given("form") != Some("ELLIPSE") {
                return Err(Unread::word(c.given("form").unwrap_or_default()));
            }
            let (a, b) = (d.size(c, "A")?, d.size(c, "B")?);
            let mut position = conic(d)?;
            // The build would turn an axis that is not in the curve's plane into it, which makes
            // another ellipse. Of a circle, or a surface about its axis, it only moves the start.
            if let (Some(z), Some(x)) = (position.axis, position.ref_direction) {
                let moved = Off::sure(dot(unit_known(z), unit_known(x))) * a.max(b);
                if !square(z, x) || judge(moved, ACCURACY) != Fit::Same {
                    return Err(Unread::Undecided("DirBeg"));
                }
            }
            if a < b {
                // The longer axis first, a quarter turn on: the same curve the same way round.
                position.ref_direction = match (position.axis, position.ref_direction) {
                    (Some(z), Some(x)) => unit(cross(z, x)),
                    _ => None,
                };
            }
            Ok(Curve::Ellipse {
                position,
                semi_axis_1: a.max(b),
                semi_axis_2: a.min(b),
            })
        }
        "Nurbs13" => {
            let points = control_points(d, c)?;
            let (degree, knots, multiplicities) = knots(d, c, "Order", "Knots", points.len())?;
            Ok(Curve::BSpline(Box::new(BSplineCurve {
                degree,
                weights: weights(d, c, points.len())?,
                points,
                knots,
                multiplicities,
                form: CurveForm::Unspecified,
                closed: Logical::Unknown,
                self_intersect: Logical::Unknown,
                knot_spec: KnotSpec::Unspecified,
            })))
        }
        _ => Err(Unread::kind_of(e)),
    }
}

/// Whether the normal of the surface `e` is turned from the one its kind has.
pub(super) fn turned(e: At<'_, '_>) -> R<bool> {
    flag(core(e)?, "turnedV", false)
}

/// The surface `e`.
pub(super) fn surface<'t, 'a>(d: &mut Document<'t, 'a>, e: At<'t, 'a>) -> R<Surface> {
    let c = core(e)?;
    let axis = |d: &Document<'t, 'a>| -> R<(V3, V3)> {
        let a = need(c, "Axis")?;
        Ok((
            d.point(need(a, "AxisPoint")?)?,
            direction(need(a, "Direction")?)?,
        ))
    };
    let from = |of: &'static str, name: &'static str| direction(need(need(c, of)?, name)?);
    match e.name() {
        "Plane23" => {
            let x = direction(need(c, "DirU")?)?;
            let y = direction(need(c, "DirV")?)?;
            let z = unit(cross(x, y)).ok_or(Unread::Degenerate)?;
            Ok(Surface::Plane {
                position: placed(d.point(need(c, "Origin")?)?, z, x)?,
            })
        }
        "Cylinder23" => {
            let (o, z) = axis(d)?;
            Ok(Surface::Cylinder {
                position: placed(o, z, from("Sweep", "DirBeg")?)?,
                radius: 0.5 * d.size(c, "Diameter")?,
            })
        }
        "Cone23" => {
            let (o, z) = axis(d)?;
            let x = from("Sweep", "DirBeg")?;
            let bottom = 0.5 * d.length(need(c, "DiameterBottom")?)?;
            let top = 0.5 * d.length(need(c, "DiameterTop")?)?;
            let length = d.size(c, "Length")?;
            if bottom < 0.0 || top < 0.0 || (bottom == 0.0 && top == 0.0) {
                return Err(Unread::Degenerate);
            }
            // STEP's cones widen along their axis: one that narrows is stated from its top.
            let (origin, z, radius) = if top < bottom {
                (moved(o, z, length), z.map(|x| -x), top)
            } else {
                (o, z, bottom)
            };
            let position = placed(origin, z, x)?;
            let semi_angle = fmath::atan2((top - bottom).abs(), length);
            Ok(if semi_angle == 0.0 {
                Surface::Cylinder { position, radius }
            } else {
                Surface::Cone {
                    position,
                    radius,
                    semi_angle,
                }
            })
        }
        "Sphere23" => Ok(Surface::Sphere {
            position: placed(
                d.point(need(c, "Location")?)?,
                from("LatitudeLongitudeSweep", "DirNorthPole")?,
                from("LatitudeLongitudeSweep", "DirMeridianPrime")?,
            )?,
            radius: 0.5 * d.size(c, "Diameter")?,
        }),
        "Torus23" => {
            let (o, z) = axis(d)?;
            Ok(Surface::Torus {
                position: placed(o, z, from("LatitudeLongitudeSweep", "DirMeridianPrime")?)?,
                major_radius: 0.5 * d.size(c, "DiameterMajor")?,
                minor_radius: 0.5 * d.size(c, "DiameterMinor")?,
            })
        }
        "Nurbs23" => {
            let points = control_points(d, c)?;
            // The number of points along v follows from its knots; u's from the rest.
            let kv = need(c, "KnotsV")?;
            let count_v = d.numbers(kv)?.len();
            let order_v = order(c, "OrderV")?;
            let nv = count_v
                .checked_sub(order_v)
                .filter(|n| *n > 0 && points.len().is_multiple_of(*n))
                .ok_or(Unread::Spline)?;
            let nu = points.len() / nv;
            let (u_degree, u_knots, u_multiplicities) = knots(d, c, "OrderU", "KnotsU", nu)?;
            let (v_degree, v_knots, v_multiplicities) = knots(d, c, "OrderV", "KnotsV", nv)?;
            let w = weights(d, c, points.len())?;
            Ok(Surface::BSpline(Box::new(BSplineSurface {
                u_degree,
                v_degree,
                points: rows(&points, nu),
                weights: w.map(|w| rows(&w, nu)),
                u_knots,
                u_multiplicities,
                v_knots,
                v_multiplicities,
                form: SurfaceForm::Unspecified,
                u_closed: Logical::Unknown,
                v_closed: Logical::Unknown,
                self_intersect: Logical::Unknown,
                knot_spec: KnotSpec::Unspecified,
            })))
        }
        _ => Err(Unread::kind_of(e)),
    }
}

/// The entries of a net listed along u fastest, `nu` along u, as rows of constant u.
fn rows<T: Copy>(all: &[T], nu: usize) -> Vec<Vec<T>> {
    (0..nu)
        .map(|i| all.iter().skip(i).step_by(nu).copied().collect())
        .collect()
}

fn control_points<'t, 'a>(d: &mut Document<'t, 'a>, c: At<'t, 'a>) -> R<Vec<V3>> {
    if c.child("CPsBinary").is_some() {
        return Err(Unread::Binary);
    }
    d.points(need(c, "CPs")?)
}

fn weights<'t, 'a>(d: &mut Document<'t, 'a>, c: At<'t, 'a>, count: usize) -> R<Option<Vec<f64>>> {
    let Some(w) = may(c, "Weights")? else {
        return Ok(None);
    };
    let w = d.numbers(w)?;
    if w.len() == count && w.iter().all(|w| *w > 0.0) {
        Ok(Some(w))
    } else {
        Err(Unread::Spline)
    }
}

fn order(c: At<'_, '_>, name: &'static str) -> R<usize> {
    need(c, name)?
        .text()
        .parse()
        .ok()
        .filter(|k| (2..=MAX_ORDER).contains(k))
        .ok_or(Unread::Spline)
}

/// The degree, distinct knots and multiplicities of a spline of `count` control points.
fn knots<'t, 'a>(
    d: &mut Document<'t, 'a>,
    c: At<'t, 'a>,
    order_name: &'static str,
    name: &'static str,
    count: usize,
) -> R<(usize, Vec<f64>, Vec<usize>)> {
    let order = order(c, order_name)?;
    let full = d.numbers(need(c, name)?)?;
    let (mut knots, mut mults) = (Vec::<f64>::new(), Vec::<usize>::new());
    for k in &full {
        match (knots.last(), mults.last_mut()) {
            (Some(last), Some(m)) if last == k => *m += 1,
            (Some(last), _) if last > k => return Err(Unread::Spline),
            _ => {
                knots.push(*k);
                mults.push(1);
            }
        }
    }
    if full.len() != count + order || count < order || knots.len() < 2 {
        return Err(Unread::Spline);
    }
    Ok((order - 1, knots, mults))
}
