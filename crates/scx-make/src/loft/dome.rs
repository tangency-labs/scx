// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09: `solidcore/crates/solidcore-sweep/src/sweep/point_dome.rs`
// (`dome_wall_net`) and `solidcore/crates/solidcore-ops/src/sweep.rs` (`loft_to_point_tangent`).
// Changes: the section is matched and written as curves by the plain loft's plan, and the body
// is written by its grid, so the walls are the plan's (one per matched segment) with their
// pcurves known instead of stitched. Errors are typed.

//! [`loft_to_point_tangent`]: a loft from one planar section to a point that closes in a dome,
//! the pin's (#24502).
//!
//! Every wall leaves the section square to its plane and reaches the apex tangent to the plane
//! through it parallel to the section's. With `n` the section's unit normal and `F` the apex's
//! foot on the section's plane, the wall over a curve `C(u)` of the section is
//!
//! ```text
//! S(u, t) = F + cos t (C(u) - F) + sin t (apex - F),   t in [0, pi / 2]
//! ```
//!
//! a quarter ellipse from `C(u)` to the apex for every `u`. As a rational quadratic across, its
//! rows are the curve's control points `P[i]`, the same moved along `n` into the apex's plane,
//! and the apex, with the curve's weights times `1, 1/sqrt 2, 1` ([`dome_wall_net`]). So the
//! wall is that surface exactly. The section at height `z` of `h = |apex - F|` is the base
//! scaled about `F` by `sqrt(1 - (z / h)^2)`, so the dome's volume is 2/3 of the base's area
//! times `h`, wherever the foot lies; a circle to a point its radius above its centre is a
//! hemisphere.
//!
//! **The walls meet only where they are built to (PF1047).** Write
//! `Phi(q, t) = F + cos t (q - F) + sin t (apex - F)` for a point `q` of the section's plane and
//! `t` in `[0, pi / 2)`. Its height above the plane is `sin t h`, `h > 0`, so `p = Phi(q, t)`
//! gives `t`, and then `q = F + (p - F - sin t (apex - F)) / cos t`: `Phi` is one-to-one. The
//! wall over a piece is `Phi` of that piece's curve times `[0, pi / 2]`, exactly: its net is
//! linear in the curve's control points ([`dome_wall_net`]), so it is within the face's recorded
//! accuracy of that image. The pieces of one simple closed loop meet only at their shared ends,
//! so two walls meet only on `Phi` of a shared end (the ruling up from that corner) and at
//! `t = pi / 2`, the apex. Nothing else crosses, wherever the foot lies. A loop that crosses
//! itself is not looked for here (nor by the pin), and its walls cross where it does, as the
//! walls of a loop of one piece do. The pin does not check crossings either: it stitches the walls and checks
//! only that the result is a closed manifold. The face-crossing check
//! (`scx_check::faces_cross`) leaves these pairs undecided at the apex (an unresolved tangency
//! there, minutes of work), so the tests check validity and the exact volume instead.

use core::f64::consts::FRAC_1_SQRT_2;

use scx_brep::op::Cx;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::build::{LoftCertificate, LoftEnd, LoftFaces, Plan};
use super::error::{LoftDefect, LoftError};
use super::grid::Flat;
use super::rules::LoftRules;
use super::section::Section;
use crate::Made;
use crate::error::MakeError;
use scx_num::vector3d::{Point3, Vec3};

/// The control points and weights of the wall from a curve of a planar section to `apex`,
/// three across for each of the curve's `points`: the point, the same moved along `normal`
/// (the section's unit normal) into the plane through `apex`, and `apex`, with the point's
/// weight times `1, 1/sqrt 2, 1` (the pin's `dome_wall_net`). A curve with no weights weighs 1
/// at every point.
#[must_use]
pub fn dome_wall_net(
    points: &[Point3],
    weights: Option<&[f64]>,
    normal: Vec3,
    apex: Point3,
) -> (Vec<Point3>, Vec<f64>) {
    let net = points
        .iter()
        .flat_map(|&p| [p, p + normal * (apex - p).dot(normal), apex])
        .collect();
    let net_weights = (0..points.len())
        .flat_map(|i| {
            let w = weights.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
            [w, w * FRAC_1_SQRT_2, w]
        })
        .collect();
    (net, net_weights)
}

/// The loft from the planar `section` to `apex`, off its plane, that closes in a dome instead
/// of a point (the pin's `loft_to_point_tangent`): the base cap on the section, and on each of
/// its matched segments one wall, the rational surface of degree 2 across from the segment's
/// curve to the apex ([`dome_wall_net`]), collapsed there on an edge of no length.
///
/// # Errors
///
/// As [`loft_to_point`](super::loft_to_point) for one section: the section's refusals, an apex
/// not finite ([`LoftRefusal::NotFinite`]) or not past the section's plane along its normal
/// ([`LoftRefusal::ApexNotAhead`]).
///
/// A section of more than one piece is built, one wall a piece, as the pin builds it (PF1047).
/// Its walls meet only along the rulings from the pieces' shared ends and at the apex, by
/// construction (the module doc, "The walls meet only where they are built to").
pub fn loft_to_point_tangent(
    section: &Section,
    apex: Point3,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mark = cx.scratch.owed_mark();
    let made = tangent(section, apex, cx);
    crate::owing(made, cx, mark)
}

/// [`loft_to_point_tangent`]'s body, its notes left in `cx`'s scratch.
fn tangent(section: &Section, apex: Point3, cx: &mut Cx<'_>) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let plan = Plan::to_apex(
        core::slice::from_ref(section),
        apex,
        LoftEnd::Free,
        LoftRules::as_saved(),
        *cx.doc,
        &mut budget,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used());
    let plan = plan?;
    plan.owe(cx);
    // Several walls are not refused: the module doc proves that they meet
    // only along the shared rulings and at the apex (PF1047).
    let wall = dome(&plan, apex)?;
    let (body, faces) = plan.body(cx, &wall, Flat::Skin)?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            sources: faces.sources(&plan.sources),
            walls: faces.walls,
            collapsed: faces.collapsed,
            certificate: LoftCertificate {
                // The wall's first row is the section's curve: it holds the section exactly.
                through: 0.0,
                wires: 1,
                spans: Vec::new(),
                held: Vec::new(),
                limited: None,
            },
            warnings: plan.warnings,
        },
    })
}

/// The dome over `plan`'s one section to `apex`: the section's curve is its `u` rows, and
/// [`dome_wall_net`] its columns, on the quadratic Bézier knots across.
fn dome(plan: &Plan, apex: Point3) -> Result<NurbsSurface<3>, LoftError> {
    let placed = plan
        .placed
        .first()
        .ok_or(LoftError::Defect(LoftDefect::Matching))?;
    let knots = plan.curves.knot_vector();
    let n = knots.point_count();
    let points: Vec<Point3> = plan
        .curves
        .points()
        .iter()
        .take(n)
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let weights = plan.curves.weights().map(|w| w.get(..n).unwrap_or(w));
    let (net, net_weights) = dome_wall_net(&points, weights, placed.n, apex);
    let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
        .map_err(|e| LoftError::Defect(LoftDefect::Nurbs(e)))?;
    let surface = |e| LoftError::Defect(LoftDefect::Surface(e));
    let points = Net::new(n, 3, net.iter().map(|p| [p.x, p.y, p.z]).collect()).map_err(surface)?;
    let weights = Net::new(n, 3, net_weights).map_err(surface)?;
    NurbsSurface::new(knots.clone(), across, points, Some(weights)).map_err(surface)
}
