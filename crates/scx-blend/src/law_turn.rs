// Written for solidcorex. Apache-2.0.
//! Law rounds at a turn (row `PF712`; the pin's `calc_nx2_vert_fillet_x_fillet`, the
//! two-fillet mitre of its Nx2 vertex, which takes a variable-radius fillet as it takes a
//! constant one).
//!
//! Two rounds on line edges between planes meet at a vertex whose third edge stays sharp, at
//! least one of them sized by a radius law. The pin rolls a ball along each and mitres the
//! two fillet surfaces where they cross, whatever their radii do; it builds no corner patch
//! there (`MakeAnalyticCornerSurface` is for the three- and four-sided corners, which a
//! variable round never makes analytic). Here the turn takes the same route as two rounds of
//! one radius each: [`crate::corner::mitre`], which meets two analytic rounds (a linear
//! rolling-ball law between planes is its exact cone) in [`crate::turn::exact_mitre`], and
//! nets in [`crate::turn::net_mitre`].
//!
//! A round that runs to zero at the vertex ends on it, its side rail at the vertex: the
//! other round's rail reaches the sharp edge apart from it, and the mitre is the side turn
//! (the pin's 7.8139 mm³ on a 10 mm block, [0,2] beside [1,2]).

use scx_brep::Brep;
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{LawRound, Measure, Section, linear};
use scx_surface::{Closed, Cone, Plane, Surface};

use crate::FaceRail;
use crate::corner::{ask_of, plane_round};
use crate::size::Size;
use crate::{BlendAsk, Corner, CornerKind, Plan};

/// Whether `ask` rounds its edge with an analytic round between planes: one radius (a
/// cylinder), or a rolling-ball radius law linear on every piece (its exact cone, row
/// `BL56c`), with a circle section. Read from the ask alone, before any trace.
pub(crate) fn analytic_round(ask: &BlendAsk) -> bool {
    ask.section == Section::Circle
        && match &ask.size {
            Size::Radius(_) => true,
            Size::Law(law) => {
                law.measure() == Measure::Radius
                    && law.round() == LawRound::RollingBall
                    && (0..law.pieces()).all(|j| linear(law.values(j)))
            }
            Size::Touches(_) | Size::ChordWidth(_) | Size::Chamfer(_) => false,
        }
}

/// Whether `corner` is a turn of two circular rounds at a vertex of one other edge, at least
/// one of the rounds sized by a radius law, that a mitre builds, whatever its supports:
///
/// - both analytic, on line edges between planes ([`analytic_round`];
///   [`crate::turn::exact_mitre`], its side turn where the side rails reach the sharp edge
///   apart);
/// - two nets, by the tests the router reads for two nets of one radius each (row `PF6661`):
///   their side rails leaving at one point ([`crate::turn::closes`],
///   [`crate::turn::net_mitre`]); apart on a plane support
///   ([`crate::turn::nets_side_turn`]); apart on any other, a NURBS face lying in a plane
///   among them ([`crate::turn::stepped`]).
///
/// The nets' routes read the traced rails and the supports as they are, so they ask nothing of
/// the supports' kind, as the pin's two-fillet mitre does not. Any other law turn is the
/// vertex blend's, refused at the route as before.
pub(crate) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let [a, b] = corner.blended() else {
        return false;
    };
    let round = |e| {
        ask_of(plan, asks, e).filter(|k| {
            k.section == Section::Circle
                && match &k.size {
                    Size::Radius(_) => true,
                    Size::Law(law) => law.measure() == Measure::Radius,
                    Size::Touches(_) | Size::ChordWidth(_) | Size::Chamfer(_) => false,
                }
        })
    };
    let (Some(x), Some(y)) = (round(*a), round(*b)) else {
        return false;
    };
    let exact = [(a, x), (b, y)]
        .iter()
        .all(|(e, k)| plane_round(body, **e) && analytic_round(k));
    matches!(corner.kind(), CornerKind::Turn)
        && corner.others().len() == 1
        && [x, y].iter().any(|k| matches!(k.size, Size::Law(_)))
        && (exact
            || crate::turn::closes(body, plan, corner)
            || crate::turn::nets_side_turn(body, plan, corner)
            || crate::turn::stepped(body, plan, corner))
}

/// The section of the deeper round's cone `cone` by the shallower round's side plane `plane`
/// (row `PF712`; [`crate::turn`]'s side turn, the pin's `calc_fillet_int_side_face` on a
/// variable fillet): the closed-form conic ([`analytic::section_by_plane`]), the ellipse or
/// circle nearest `at` on the nappe that holds it, or, where the plane holds the cone's axis,
/// the generator nearest `at` (a chamfer's cone cut by a side face through its axis: the
/// groove's front face beside its top arc's chamfer, SolidCraft #12316, row `PF1297`). A side
/// plane that leans to the axis by no more than the cone's side does (a cube's face beside the
/// chamfer of the next face's circle, row `PF6449`) cuts it in a parabola or a branch of a
/// hyperbola, an open curve: the caller takes the run between its two ends' feet on it. The
/// cone is read over one turn and from its apex to three times `at`'s height above it, the
/// plane over a square about `at` as wide as every point of that cone lies from `at`, so the
/// section near `at` is within both. `None` where the section there is not solved in closed
/// form within `tol`'s zone.
pub(crate) fn cone_cut(cone: &Cone, plane: &Plane, at: Point3, tol: Resolution) -> Option<Curve> {
    let apex = cone.pole();
    let rise = (at - apex.point).dot(axis(cone));
    let far = apex.v + 3.0 * rise;
    let se = Extent2d::from_corners(
        Point2::new(0.0, apex.v.min(far)),
        Point2::new(1.0, apex.v.max(far)),
    )?;
    // every point of the cone over `se` lies within three times `at`'s distance from the
    // apex of the apex, so within four times of `at`
    let wide = 4.0 * (at - apex.point).length();
    let f = plane.frame();
    let q = at - f.origin();
    let c = Point2::new(q.dot(f.x().as_vec()), q.dot(f.y().as_vec()));
    let pe = Extent2d::from_corners(c - Vec2::new(wide, wide), c + Vec2::new(wide, wide))?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::section_by_plane(&Surface::Cone(*cone), &se, plane, &pe, tol)
    else {
        return None;
    };
    curves
        .into_iter()
        .filter(|c| c.near == Length::ZERO)
        .filter_map(|c| {
            // the conics' feet are closed forms (no budget, no refusal)
            let foot = match &c.curve {
                Curve::Ellipse(e) => e.invert(at, None),
                Curve::Circle(e) => e.invert(at, None),
                Curve::Line(l) => l.invert(at, None),
                Curve::Parabola(p) => p.invert(at, None),
                Curve::Hyperbola(h) => h.invert(at, None),
                _ => return None,
            };
            Some((c.curve, foot.foot().distance))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(c, _)| c)
}

/// The cone's axis, the direction `v` grows along (its frame's z in its sense).
fn axis(cone: &Cone) -> Vec3 {
    cone.frame().z().as_vec() * cone.sense().sign()
}

/// The spine parameter where the shallower round's side rail `rail`, a line, meets the
/// deeper round's cone `cone` nearest its end `k` (row `PF712`; [`crate::turn`]'s rail stop,
/// as `rail_on_cylinder` for a radius): the line's roots on the cone's quadric
/// `|w_perp|^2 = k^2 (w.z)^2` about the apex, in closed form, on the nappe the cone's `v`
/// runs over (`k (w.z) >= 0`). `None` for a rail that is no line, or that misses that nappe.
pub(crate) fn rail_on_cone(rail: &FaceRail, k: usize, cone: &Cone) -> Option<f64> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    let (z, slope) = (axis(cone), cone.slope());
    let w0 = l.origin() - cone.pole().point;
    let d = l.direction();
    let (a, b) = (d.dot(z), w0.dot(z));
    let (p, q) = (w0 - z * b, d - z * a);
    let k2 = slope * slope;
    let (qa, qb, qc) = (
        q.dot(q) - k2 * a * a,
        2.0 * (p.dot(q) - k2 * a * b),
        p.dot(p) - k2 * b * b,
    );
    let roots: Vec<f64> = if qa.abs() <= f64::EPSILON * (q.dot(q) + k2 * a * a) {
        // the line runs along a generator's direction: one root, or none
        if qb == 0.0 {
            Vec::new()
        } else {
            vec![-qc / qb]
        }
    } else {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc.is_nan() || disc < 0.0 {
            return None;
        }
        let root = disc.sqrt();
        vec![(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)]
    };
    roots
        .into_iter()
        .filter(|&t| slope * (b + a * t) >= 0.0)
        .min_by(|x, y| (x - end).abs().total_cmp(&(y - end).abs()))
}
