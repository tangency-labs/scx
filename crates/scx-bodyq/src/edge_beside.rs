// Written for solidcorex. Apache-2.0.
//! How an edge runs beside a point (solidcore-ops `datum::edge_beside`, #37372). An edge picked
//! by a point nearest it can be another than the one meant: a copied blend's point beside a
//! corner that has its own round lies nearest an arc of that round. Which way the edge runs there,
//! how far across it the point is and how far past its end tell the two apart.

use scx_algo::geom::datum::{DatumError, Tolerances};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_curve::datum::beside;
use scx_num::budget::{Budget, Stop};
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;

use crate::error::{BodyqError, BodyqRefusal};
use crate::reads::edge_closest_point;

/// How an edge runs beside a point ([`edge_beside`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeBeside {
    /// The unit direction the edge runs in where it is nearest the point, either way along it.
    pub direction: UnitVec3,
    /// How far the point is from the edge's line or circle, continued past the edge's ends; from
    /// the edge itself for any other curve.
    pub across: Length,
    /// How far past the edge's end the point lies: `sqrt(nearest^2 - across^2)`, `nearest` its
    /// distance from the edge itself. Along a line that is the length past the end. Past the end
    /// of an arc it is a score of distance, neither the arc's length nor its chord to the point's
    /// foot. 0 beside the edge, and for any curve that is no line or circle.
    pub past: Length,
    /// How far the point is from the farther end of the edge; `None` for a closed edge.
    pub to_end: Option<Length>,
}

/// How edge `edge` of `body` runs beside `p`: which way, how far off across it and how far past
/// its end ([`scx_curve::datum::beside`]). `None` where the edge has no direction there, and on a
/// circle's axis, where every point of the circle is as near and no direction is meant. One unit
/// of work for the foot.
///
/// # Errors
///
/// Those of [`edge_closest_point`].
pub fn edge_beside(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeBeside>, BodyqError> {
    let near = edge_closest_point(body, edge, p, budget, stop)?;
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let to_end = (e.start().id() != e.end().id()).then(|| {
        let far = e.start().point().distance(p);
        Length::from_mm(far.max(e.end().point().distance(p)))
    });
    let tol = Tolerances::of_model(body.resolution(), Length::from_mm(MODEL_SIZE_ESTIMATE));
    let whole = beside(curve, *interval, p, near.distance.mm(), &tol)
        .map_err(|_: DatumError| BodyqError::Refused(BodyqRefusal::NotFinite))?;
    if let Some(b) = whole {
        return Ok(Some(EdgeBeside {
            direction: b.tangent,
            across: Length::from_mm(b.across),
            past: Length::from_mm(b.past),
            to_end,
        }));
    }
    // on a circle's axis: the nearest parameter found is only where the circle's seam lies
    if matches!(curve, Curve::Circle(_)) {
        return Ok(None);
    }
    // from inside the edge at either end
    let side = if near.parameter <= interval.min() {
        Approach::Above
    } else {
        Approach::Below
    };
    Ok(curve
        .tangent_dir(near.parameter, side)
        .map(|direction| EdgeBeside {
            direction,
            across: near.distance,
            past: Length::from_mm(0.0),
            to_end,
        }))
}
