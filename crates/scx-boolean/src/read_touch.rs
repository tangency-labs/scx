// Written for solidcorex. Apache-2.0.
//! Whether the faces let a ball and a post, stored a little off their touch, be read as touching
//! (rows PF9843 and PF10462).
//!
//! Read so, the pair is cut along the touch's curves, which run through the touch. The walls as
//! stored cross up to the opening `sqrt(2 R g)` beside it instead. An edge of either face is cut
//! with the other wall, not with those curves: near the touch the two places are up to the opening
//! apart, and past the tolerance the face's outline does not close. So the touch is read only where,
//! from the stored faces and before anything is solved,
//!
//! 1. the whole opening is within the tolerance, or every edge of both faces stays out of the ball
//!    about the touch past which the section stands within the tolerance of the curves
//!    ([`near_touch`]). A seam is an edge like any other;
//! 2. the touch lies on both faces: inside, or on the boundary, where 1 has decided.
//!
//! Where either is not shown the pair is asked for as stored. Owed (PF10462): a ball's seam through
//! its touch, whose opening is past the tolerance, is left to that. The cure is a vertex where the
//! seam does cross the other wall, as an edge farther from the touch has.

use scx_brep::{EdgeShape, Face, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{Places, asks_capture, near_touch, touch_in_a_corner, touches_as_placed};
use scx_surface::Surface;

use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError};
use crate::geom::{Operands, Side, face_foot, passes_within};
use crate::quadric::outward;

/// How a common part or a join of `faces`, over `extents`, asks for their section. `reach` is the
/// coincidence the closed form is held to, `capture` the operands' own capture distance, asked for
/// only where it can decide ([`asks_capture`]), as it is a sweep of all their vertices.
// perf: a ball and a post near their touch alone pay for it: at most two passes over their edges.
pub(crate) fn places(
    faces: [Face<'_>; 2],
    extents: [&Extent2d; 2],
    (reach, res): (Accuracy, Resolution),
    capture: impl FnOnce(&mut Budget) -> Result<f64, BooleanError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Places, BooleanError> {
    let [a, b] = faces;
    let [ae, be] = extents;
    let asked = asks_capture(a.surface(), ae, b.surface(), be, [reach, reach], res);
    let rounded = Places::Rounded {
        capture: if asked {
            Length::from_mm(capture(budget)?)
        } else {
            res.capture()
        },
    };
    let Some(near) = near_touch(a.surface(), ae, b.surface(), be, [reach, reach], res) else {
        return Ok(rounded);
    };
    let tol = reach.length().mm();
    // The edges are read only where the opening does not fit, and no further than the first that fails.
    if near.opening.is_none_or(|d| d.mm() > tol) {
        let Some(rho) = near.within else {
            return Ok(Places::AsStored);
        };
        for face in [a, b] {
            if passes(face, near.touch, rho.mm() + tol, budget, stop)? {
                return Ok(Places::AsStored);
            }
        }
    }
    for (face, side) in [(a, Side::A), (b, Side::B)] {
        // One unit an edge: where the touch lies against the face is read off its whole boundary.
        stop.check()?;
        budget.charge(face.uses().count() as u64)?;
        let inside = face_foot(face, side, near.touch, budget, stop)?.side == Some(UvSide::Inside);
        if !inside && !passes(face, near.touch, tol, budget, stop)? {
            return Ok(Places::AsStored);
        }
    }
    Ok(rounded)
}

/// How a cut of `faces`, over `extents`, asks for their section where it is no join or common part of them
/// ([`joined_by_a_cut`]): as stored, but for two rods that touch, one inside the other, in a corner of both their
/// walls and no farther off than the faces allow ([`touch_in_a_corner`]). There no two branches of the section
/// run from the touch, so the two walls do not pinch the cut at it (PF12295). Flat sides that end at the touch still
/// may, and the result then says so, as it does where the walls are taken as stored. A wall is every face of its body on the
/// cylinder, so faces it is divided into are asked for alike. A net that reaches the
/// touch and bends there as the wall does may be a part of it, and leaves the pair as stored.
///
/// All of this is asked at the operation's own coincidence, whatever accuracy the two faces state: with each pair's
/// own, the parts of one wall could be answered unlike. That one answer is the analytic walls' test's. A net is held
/// against the radius of the face at hand.
///
/// # Errors
///
/// [`BooleanError::Unsupported`] for a coincidence that is no accuracy, [`BooleanError::Exhausted`] and
/// [`BooleanError::Cancelled`].
// perf: two rods whose distance is a rounding off their touch alone pay for it: a look at each face of either body,
// a few at each cylinder among them, and the section solved once more for each pair of the walls' parts.
pub(crate) fn cut_places(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    [ae, be]: [&Extent2d; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Places, BooleanError> {
    let [a, b] = faces;
    let res = ops.a.resolution();
    let reach = Accuracy::new(Length::from_mm(ops.coincidence(None, None)))
        .ok_or_else(crate::imprint::unbounded)?;
    if !touches_as_placed((a.surface(), ae), (b.surface(), be), [reach; 2], res) {
        return Ok(Places::AsStored);
    }
    let mut walls = [vec![(a.surface(), *ae)], vec![(b.surface(), *be)]];
    let mut nets = Vec::new();
    for ((body, side, own), wall) in [(ops.a, Side::A, a), (ops.b, Side::B, b)]
        .into_iter()
        .zip(&mut walls)
    {
        for face in body.faces().filter(|f| f.id() != own.id()) {
            stop.check()?;
            budget.charge(1)?;
            match face.surface() {
                Surface::Cylinder(_) => {
                    let uv = face.uv_box().ok_or_else(|| {
                        BooleanError::Defect(BooleanDefect::NoUvBox {
                            operand: side.operand(),
                            face: face.id(),
                        })
                    })?;
                    wall.push((face.surface(), uv));
                }
                Surface::Nurbs(_) | Surface::Procedural(_) => nets.push((face, side)),
                _ => {}
            }
        }
    }
    let mut pay = || -> Result<(), BooleanError> {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    let [wall_a, wall_b] = &walls;
    let Some(touch) = touch_in_a_corner([wall_a, wall_b], [reach; 2], res, &mut pay)? else {
        return Ok(Places::AsStored);
    };
    let tol = reach.length().mm();
    for (face, side) in nets {
        stop.check()?;
        budget.charge(1)?;
        let clear = face
            .bounding_box()
            .is_some_and(|x| x.min_distance_to_point(touch) > tol);
        if clear {
            continue;
        }
        let foot = face_foot(face, side, touch, budget, stop)?;
        let own = match side {
            Side::A => a.surface(),
            Side::B => b.surface(),
        };
        if foot.distance > tol || !bends_as(face.surface(), foot.uv, own) {
            continue;
        }
        if foot.side == Some(UvSide::Inside) || passes(face, touch, tol, budget, stop)? {
            return Ok(Places::AsStored);
        }
    }
    Ok(Places::Rounded {
        capture: res.capture(),
    })
}

/// Whether a cut of two rods' walls is a join or a common part of the solids beside them: one operand's material
/// within its wall and the other's outside (PF12295). What a round's tool takes off a rounded corner is such a cut.
/// Its material is outside the round, so what is left is the corner's post and the round's rod in common. There the
/// result is bounded by one wall or the other along any line across them, a touch or a gap between them alike,
/// and so it is never pinched, however the walls are divided into faces. A post less a rod has both materials within,
/// and is.
///
/// # Errors
///
/// [`BooleanError::Defect`] for a face its body does not have.
pub(crate) fn joined_by_a_cut(
    ops: Operands<'_>,
    [a, b]: [Face<'_>; 2],
) -> Result<bool, BooleanError> {
    let (Surface::Cylinder(_), Surface::Cylinder(_)) = (a.surface(), b.surface()) else {
        return Ok(false);
    };
    // Behind a wall whose normal points out is within it.
    let within = [
        material_back(ops.a, a.id())? == (outward(a.surface()) == Some(true)),
        material_back(ops.b, b.id())? == (outward(b.surface()) == Some(true)),
    ];
    Ok(within[0] != within[1])
}

/// Whether `net` bends at `uv` as the cylinder `wall` does, from one side of it at least: straight one way and by its
/// radius the other, to a hundredth of that bend. A round that goes on from the wall about a corner bends both ways and
/// is no part of it. So it is too where the net's bend is not told.
fn bends_as(net: &Surface, uv: Point2, wall: &Surface) -> bool {
    let Surface::Cylinder(c) = wall else {
        return true;
    };
    let bend = 1.0 / c.radius().mm();
    let sides = [Approach::Below, Approach::Above];
    sides.iter().any(|&u| {
        sides.iter().any(|&v| {
            net.principal_curvatures(uv, [u, v]).is_none_or(|k| {
                let [low, high] = k.map(f64::abs);
                low.min(high) <= 0.01 * bend && (low.max(high) - bend).abs() <= 0.01 * bend
            })
        })
    })
}

/// Whether an edge of `face` passes within `reach` of `p`. One unit an edge, and what
/// [`passes_within`] charges.
fn passes(
    face: Face<'_>,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for u in face.uses() {
        stop.check()?;
        budget.charge(1)?;
        if let EdgeShape::Curve { curve, interval } = u.edge().shape()
            && passes_within(curve, *interval, p, reach, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}
