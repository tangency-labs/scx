// Written for solidcorex. Apache-2.0.
//! The lab's sheets and their split (PF6665, [`scx_lab::sheet`]) on the pin: the sheet's path
//! as one `solidcore_ops::sweep::Curve` in world coordinates ([`Sheet::piece`] in
//! [`Sheet::frame`], the same numbers scx gets) extruded without caps by
//! `solidcore_ops::sweep::extrude`, and a body split by a sheet, the piece at a point kept.
//! (A trim is `solidcore_ops::trim::trim_sheet` as it is.)

use scx_lab::sheet::{Sheet, Thick, settles};
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::measure::PointClass;
use solidcore_ops::sweep::DraftCorner;

/// `s` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a path that makes no piece; the pin's
/// extrude's error.
pub fn make(s: &Sheet) -> ops::Result<Body> {
    let f = s.frame().ok_or(ops::Error::Argument)?;
    let piece = s.piece().ok_or(ops::Error::Argument)?;
    ops::sweep::extrude(
        &crate::swept::placed(vec![piece], &f),
        f.z().as_vec().to_array(),
        s.width,
        0.0,
        DraftCorner::Curvature,
        false,
    )
}

/// How near two edges must lie to be stitched, mm: the lab's sheets share theirs exactly.
const STITCH: f64 = 1e-6;

/// `sheets` stitched ([`Thick`]'s module docs), left as they come: two faces to an edge.
///
/// # Errors
///
/// The pin's.
pub fn stitched(sheets: &[Body]) -> ops::Result<Body> {
    let all: Vec<&Body> = sheets.iter().collect();
    ops::stitch::stitch(ops::stitch::gather(&all)?, STITCH).map(|(body, _)| body)
}

/// `sheet` thickened as `t` says. The pin grows one way, or both ways alike.
///
/// # Errors
///
/// The pin's; [`ops::Error::Argument`] for two walls that differ, which it has no call for.
pub fn thickened(t: &Thick, sheet: &Body) -> ops::Result<()> {
    if t.inside == 0.0 {
        ops::offset::thicken(sheet, t.out, false)
    } else if t.out == 0.0 {
        ops::offset::thicken(sheet, -t.inside, false)
    } else if t.out == t.inside {
        ops::offset::thicken(sheet, t.out + t.inside, true)
    } else {
        Err(ops::Error::Argument)
    }
}

/// `body` split by the sheet `tool`, the piece at `at`: a solid's side of the tool that `at`
/// is inside, a sheet's region nearest it. `None` where the point settles no piece, as on scx
/// ([`scx_lab::sheet::split`]).
///
/// # Errors
///
/// The pin's; [`ops::Error::CurveDoesNotCut`] for a sheet that does not divide the solid (the
/// pin answers `None`).
pub fn split(body: &Body, tool: &Body, at: [f64; 3]) -> ops::Result<Option<Body>> {
    if body.is_manifold_solid()? {
        let (_, order) = tool.to_record()?;
        let (back, front) = ops::split::split_body_by_sheet(body, tool, &order, 0)?
            .ok_or(ops::Error::CurveDoesNotCut)?;
        for side in [back, front] {
            if side.classify_point(at)? == PointClass::Inside {
                return Ok(Some(side));
            }
        }
        return Ok(None);
    }
    let mut ranked = Vec::new();
    for piece in ops::trim::split_sheet(body, tool)? {
        let (record, order) = piece.to_record()?;
        let mut near = f64::INFINITY;
        for face in 0..record.faces.len() {
            if let [Some(d)] = piece.face_distances(&order, face, &[at])?.as_slice() {
                near = near.min(*d);
            } else {
                // a distance the pin does not answer: which piece is nearest is not known
                return Ok(None);
            }
        }
        ranked.push((near, piece));
    }
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    if let [(near, _), (next, _), ..] = ranked.as_slice()
        && !settles(*near, *next)
    {
        return Ok(None);
    }
    Ok(ranked.into_iter().next().map(|(_, piece)| piece))
}
