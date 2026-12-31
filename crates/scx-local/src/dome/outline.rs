// Written for solidcorex. Apache-2.0.
//! The outline of a planar face, read from the body: its edges in loop order, each as an exact
//! NURBS form running the way the cap will; the face's outward normal; its area and centroid.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, ShellId, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Surface;

use super::spline::{self, FormFault};
use super::{DomeRefusal, DomeUnsupported};
use crate::error::LocalError;
use crate::runs_on::Meter;

/// How many Gauss-Legendre nodes a span of the outline is integrated with. The integrands are
/// smooth on a span (rational of degree at most `3p`), so the rule is exact to rounding for
/// the quadratic and cubic outlines a dome meets.
const NODES: usize = 24;

/// One edge of the outline.
#[derive(Debug, Clone)]
pub(super) struct Piece {
    /// The body's edge.
    pub edge: EdgeId,
    /// Whether the cap runs along the edge's own direction.
    pub forward: bool,
    /// The edge's interval.
    pub interval: Extent1d,
    /// The edge's exact NURBS form, in the edge's own direction and parameter.
    pub form: NurbsCurve<3>,
    /// Whether the edge's curve is replaced by `form`: a circle or ellipse, whose angle
    /// parameter is not a rational one, so a pcurve on the cap would not be a line.
    pub replace: bool,
    /// The form running the way the cap does, on the parameter `[0, length]`, `length` the
    /// interval's.
    pub run: NurbsCurve<3>,
    /// The arc length of the edge, which the cap's parameter follows so that its speed does not
    /// jump at a joint between pieces.
    pub length: f64,
    /// The vertex the cap leaves this edge from.
    pub from: VertexId,
}

/// A dome's outline.
#[derive(Debug)]
pub(super) struct Outline {
    /// The edges in the order the cap runs: counter-clockwise about the outward normal.
    pub pieces: Vec<Piece>,
    /// The outward unit normal.
    pub normal: [f64; 3],
    /// The area centroid.
    pub centre: [f64; 3],
    /// The radius, when the outline is one whole circle about the centroid.
    pub circle_radius: Option<f64>,
    /// The face's shells (front, back) swapped so that the cap's front is outside.
    pub sides: [ShellId; 2],
}

/// Reads the outline of `face`, which must be a planar face of one loop between a solid and a
/// void. Each edge is paid for by its control points before it is read, and each span of it a
/// unit before it is integrated.
pub(super) fn read(
    body: &Brep,
    face: FaceId,
    meter: &mut Meter<'_>,
) -> Result<Outline, LocalError> {
    let f = body.face(face).ok_or(crate::LocalRefusal::NoFace(face))?;
    let Surface::Plane(plane) = f.surface() else {
        return Err(DomeRefusal::NotPlanar.into());
    };
    if f.loops().len() != 1 {
        return Err(DomeRefusal::Holes.into());
    }
    let solid_front = f.shell(FaceSide::Front).region().is_solid();
    let solid_back = f.shell(FaceSide::Back).region().is_solid();
    // the cap runs counter-clockwise about the outward normal; the face's loop does so about
    // its natural normal, which is outward when the solid is on the back
    let flipped = match (solid_front, solid_back) {
        (false, true) => false,
        (true, false) => true,
        _ => return Err(DomeRefusal::NotOnSolid.into()),
    };
    let natural = plane.normal(Point2::new(0.0, 0.0)).as_vec().to_array();
    let normal = if flipped {
        natural.map(|x| -x)
    } else {
        natural
    };
    let record = f.record();
    let sides = if flipped {
        [record.sides[1], record.sides[0]]
    } else {
        record.sides
    };
    let Some(lp) = f.loops().next() else {
        return Err(DomeRefusal::OpenOutline.into());
    };
    let mut pieces = Vec::with_capacity(lp.len());
    for u in lp.uses() {
        let edge = u.edge();
        meter.spend(match edge.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => 1 + c.points().len(),
            _ => 1,
        })?;
        let EdgeShape::Curve { curve, interval } = edge.geometry().shape.clone() else {
            return Err(DomeRefusal::OpenOutline.into());
        };
        let form = spline::exact_form(&curve, interval).map_err(|fault| match fault {
            FormFault::Kind | FormFault::Unclamped | FormFault::Nurbs(_) | FormFault::Interval => {
                DomeUnsupported::EdgeCurve { edge: edge.id() }
            }
        })?;
        let replace = matches!(curve, Curve::Circle(_) | Curve::Ellipse(_));
        let with_edge = u.sense() == Sense::Forward;
        let (t0, t1) = (interval.min(), interval.max());
        // a use against the edge, or the whole outline turned over, runs the form the other way
        let forward = with_edge != flipped;
        let run = if forward {
            spline::affine(&form, 1.0, -t0)
        } else {
            spline::affine(&form, -1.0, t1)
        }
        .map_err(|_| DomeUnsupported::EdgeCurve { edge: edge.id() })?;
        let length = arc_length(&run, meter)?
            .ok_or_else(|| DomeUnsupported::EdgeCurve { edge: edge.id() })?;
        let from = if flipped {
            u.end().id()
        } else {
            u.start().id()
        };
        pieces.push(Piece {
            edge: edge.id(),
            forward,
            interval,
            form,
            replace,
            run,
            length,
            from,
        });
    }
    if flipped {
        pieces.reverse();
    }
    let centre = centre_of(&pieces, plane.frame(), meter)?;
    let circle_radius = match pieces.as_slice() {
        [only] => circle_about(body, only.edge, centre),
        _ => None,
    };
    Ok(Outline {
        pieces,
        normal,
        centre,
        circle_radius,
        sides,
    })
}

/// The arc length of `c`, by Gauss-Legendre on each span.
fn arc_length(c: &NurbsCurve<3>, meter: &mut Meter<'_>) -> Result<Option<f64>, LocalError> {
    let nodes = gauss_legendre(NODES);
    let cuts: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        let [a, b] = w else { continue };
        meter.spend(1)?;
        let (half, mid) = (0.5 * (b - a), 0.5 * (a + b));
        for &(x, weight) in &nodes {
            let Ok([_, d]) = c.derivs::<2>(mid + half * x, Approach::Above) else {
                return Ok(None);
            };
            sum += weight * half * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        }
    }
    Ok((sum > 0.0 && sum.is_finite()).then_some(sum))
}

/// Relative slack on a circle's radius and centre, for rounding only.
const RADIUS_SLACK: f64 = 1e-9;

/// The radius of the edge when it is a whole circle about `centre`.
fn circle_about(body: &Brep, edge: EdgeId, centre: [f64; 3]) -> Option<f64> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
        return None;
    };
    let (origin, rx, ry) = match curve {
        Curve::Circle(c) => (c.frame().origin(), c.radius().mm(), c.radius().mm()),
        Curve::Ellipse(c) => (c.frame().origin(), c.semi_x().mm(), c.semi_y().mm()),
        _ => return None,
    };
    let off = [
        origin.x - centre[0],
        origin.y - centre[1],
        origin.z - centre[2],
    ];
    let round = (ry - rx).abs() <= rx * RADIUS_SLACK
        && (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt() <= rx * RADIUS_SLACK;
    round.then_some(rx)
}

/// The centroid of the region the pieces bound, by Green's theorem on each span:
/// `A = 1/2 oint (x dy - y dx)`, `A cx = oint x^2/2 dy`, `A cy = -oint y^2/2 dx`, in the
/// plane's coordinates about the first point, with Gauss-Legendre nodes.
fn centre_of(
    pieces: &[Piece],
    frame: &scx_num::frame::Frame,
    meter: &mut Meter<'_>,
) -> Result<[f64; 3], LocalError> {
    let first = pieces
        .first()
        .and_then(|p| p.run.points().first().copied())
        .ok_or(DomeRefusal::OpenOutline)?;
    let (ex, ey) = (frame.x().to_array(), frame.y().to_array());
    let local = |p: [f64; 3]| {
        let d = [p[0] - first[0], p[1] - first[1], p[2] - first[2]];
        (
            d[0] * ex[0] + d[1] * ex[1] + d[2] * ex[2],
            d[0] * ey[0] + d[1] * ey[1] + d[2] * ey[2],
        )
    };
    let nodes = gauss_legendre(NODES);
    let (mut twice_area, mut mx, mut my) = (0.0, 0.0, 0.0);
    for piece in pieces {
        let domain = piece.run.domain();
        let mut cuts: Vec<f64> = piece
            .run
            .knot_vector()
            .breakpoints()
            .map(|(k, _)| k)
            .collect();
        if cuts.len() < 2 {
            cuts = vec![domain.min(), domain.max()];
        }
        for w in cuts.windows(2) {
            let [a, b] = w else { continue };
            meter.spend(1)?;
            let (half, mid) = (0.5 * (b - a), 0.5 * (a + b));
            for &(x, weight) in &nodes {
                let t = mid + half * x;
                let [p, d] = piece
                    .run
                    .derivs::<2>(t, Approach::Above)
                    .map_err(|_| DomeUnsupported::EdgeCurve { edge: piece.edge })?;
                let ((px, py), (dx, dy)) = (
                    local(p),
                    (
                        d[0] * ex[0] + d[1] * ex[1] + d[2] * ex[2],
                        d[0] * ey[0] + d[1] * ey[1] + d[2] * ey[2],
                    ),
                );
                let k = weight * half;
                twice_area += k * (px * dy - py * dx);
                mx += k * 0.5 * px * px * dy;
                my -= k * 0.5 * py * py * dx;
            }
        }
    }
    let area_signed = 0.5 * twice_area;
    if area_signed == 0.0 || !area_signed.is_finite() {
        return Err(DomeRefusal::OpenOutline.into());
    }
    let (cx, cy) = (mx / area_signed, my / area_signed);
    let centre = [
        first[0] + cx * ex[0] + cy * ey[0],
        first[1] + cx * ex[1] + cy * ey[1],
        first[2] + cx * ex[2] + cy * ey[2],
    ];
    Ok(centre)
}

/// The nodes and weights of the `n`-point Gauss-Legendre rule on `[-1, 1]`, by Newton's
/// method on the Legendre polynomial from the usual starting guesses.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let kf = k as f64;
                (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}
