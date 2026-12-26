// Written for solidcorex. Apache-2.0.
//! The lab's tapered extrusion (PF5979, [`scx_lab::taper`]) on the pin: the profile's pieces
//! ([`Profile::pieces`], the same points scx gets; a cubic as its one-span degree-3 NURBS) as
//! `solidcore_ops::sweep::Curve`s in the `x, y` plane, extruded along z by `solidcore_ops::sweep::extrude` with the draft in radians
//! (positive inward, as the lab signs it), its corner rule (`DraftCorner::Curvature` for scx's
//! `Corner::Extend`) and both caps; the caller places it by the frame.

use scx_lab::taper::{CornerRule, Piece, Profile, Tapered};
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::{Curve, DraftCorner};

/// The pin's curves of `profile`, `None` where [`Profile::pieces`] makes none.
fn curves(profile: &Profile) -> Option<Vec<Curve>> {
    let p3 = |p: [f64; 2]| [p[0], p[1], 0.0];
    let arc = |centre: [f64; 2], radius: f64, start: f64, end: f64| Curve::Arc {
        center: p3(centre),
        axis: [0.0, 0.0, 1.0],
        reference: [1.0, 0.0, 0.0],
        radius,
        start,
        end,
    };
    Some(
        profile
            .pieces()?
            .into_iter()
            .map(|piece| match piece {
                Piece::Line { start, end } => Curve::Line {
                    start: p3(start),
                    end: p3(end),
                },
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    clockwise: false,
                    ..
                } => arc(centre, radius, from, to),
                // clockwise: the same arc about -z, its angles negated
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    clockwise: true,
                    ..
                } => Curve::Arc {
                    center: p3(centre),
                    axis: [0.0, 0.0, -1.0],
                    reference: [1.0, 0.0, 0.0],
                    radius,
                    start: -from,
                    end: -to,
                },
                // a cubic Bezier: the degree-3 B-spline on one clamped span, weights 1
                Piece::Cubic { start, c1, c2, end } => Curve::Nurbs {
                    degree: 3,
                    points: [start, c1, c2, end]
                        .map(|q| [q[0], q[1], 0.0, 1.0])
                        .to_vec(),
                    knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                },
                // a conic: the rational quadratic of its controls
                Piece::Conic {
                    start,
                    apex,
                    end,
                    weight,
                } => Curve::Nurbs {
                    degree: 2,
                    points: [(start, 1.0), (apex, weight), (end, 1.0)]
                        .map(|(q, w)| [q[0], q[1], 0.0, w])
                        .to_vec(),
                    knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                },
                Piece::Circle { centre, radius } => {
                    arc(centre, radius, 0.0, 2.0 * core::f64::consts::PI)
                }
            })
            .collect(),
    )
}

/// `t` built on the pin in its own frame (the caller transforms it).
///
/// # Errors
///
/// [`ops::Error::Argument`] for a profile that makes no region; the pin's extrude's error.
pub fn make(t: &Tapered) -> ops::Result<Body> {
    let mut profile = curves(&t.profile).ok_or(ops::Error::Argument)?;
    let one_wall = match t.profile {
        // its cubics are one curve, so one wall, as SolidCraft joins them
        Profile::ClosedSpline { .. } => t.draft == 0.0,
        Profile::EllipseArcs { one_wall, .. } => one_wall,
        _ => false,
    };
    if one_wall {
        profile = vec![ops::sweep::join_profile_pieces(&profile)?];
    }
    ops::sweep::extrude(
        &profile,
        [0.0, 0.0, 1.0],
        t.height,
        t.draft.to_radians(),
        match t.corner {
            CornerRule::Extend => DraftCorner::Curvature,
            CornerRule::Tangent => DraftCorner::Tangent,
        },
        true,
    )
}
