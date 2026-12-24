// Written for solidcorex. Apache-2.0.
//! The lab's straight extrusions (PF7661, [`scx_lab::extruded`]) on the pin: the outline's
//! curves placed in its frame, the spans of each spline made the one curve they are
//! (`sweep::join_profile_pieces`, as SolidCraft's `extrude_whole_sides` does with the spans it
//! calls one curve), pulled up by `sweep::extrude` without draft, capped. In world coordinates.

use scx_lab::extruded::{Outline, Stretch};
use scx_num::vector3d::Point3;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::{Curve, DraftCorner};

/// `o` pulled `height` up on the pin.
///
/// # Errors
///
/// The pin's joining's and extrude's errors.
pub fn make(o: &Outline, height: f64) -> ops::Result<Body> {
    let mut profile = Vec::with_capacity(o.curves.len());
    for c in &o.curves {
        let placed: Vec<Curve> = c.iter().flat_map(|s| placed(s, o)).collect();
        if placed.len() > 1 {
            profile.push(ops::sweep::join_profile_pieces(&placed)?);
        } else {
            profile.extend(placed);
        }
    }
    ops::sweep::extrude(
        &profile,
        o.frame.z().as_vec().to_array(),
        height,
        0.0,
        DraftCorner::Curvature,
        true,
    )
}

/// One stretch of `o` placed in its frame.
fn placed(s: &Stretch, o: &Outline) -> Vec<Curve> {
    match s {
        Stretch::Piece(p) => crate::swept::placed(vec![*p], &o.frame),
        // the B-spline of its degree on one clamped span, weights 1
        Stretch::Bezier(c) => {
            let points = c
                .iter()
                .map(|q| {
                    let [x, y, z] = o.frame.to_world(Point3::new(q[0], q[1], 0.0)).to_array();
                    [x, y, z, 1.0]
                })
                .collect();
            let mut knots = vec![0.0; c.len()];
            knots.resize(2 * c.len(), 1.0);
            vec![Curve::Nurbs {
                degree: c.len().saturating_sub(1),
                points,
                knots,
            }]
        }
    }
}
