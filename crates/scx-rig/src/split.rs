// Written for solidcorex. Apache-2.0.
//! `split_faces` (`faces`, `tools`): `scx_boolean::split_faces` of the picked faces by the
//! traced tool surfaces.
//!
//! The rig traces a tool as the pin's bounded patch: a plane over a `u` and `v` range, a
//! cylinder over an angle and a height range. scx's tools are whole surfaces (a quadric's
//! sheet cut down to reach past the body), so a traced patch maps to its surface only where
//! it covers every picked face: each face's box corners inside the plane's `u` and `v`
//! ranges, or a cylinder of a whole turn whose height range spans the faces' boxes along its
//! axis. A patch that stops inside the faces (where the pin's cut would stop short), and the
//! other traced kinds (cone, sphere, torus, NURBS), land unsupported as `split_faces tool
//! <what>`. Faces are picked by record index: on a body scx built (the whole-case chain) the
//! record's order means nothing and a face pick holds no place, so that lands unsupported as
//! `split_faces faces on a built body`.
//!
//! `split_body` (`tool`) and `split_body_by_sheet` (`face`, the second operand the sheet):
//! `scx_boolean::split` of the body by the traced tool's surface (mapped as for
//! `split_faces`, covering the whole body's box) or by the sheet with its record face `face`
//! naming the sides. As the pin's kernel `split_body` hands them back, the result is one body
//! per part: the parts behind the tool first, then those in front, each lump its own body
//! (`Brep::part`), and the body whole where the tool leaves a side empty.

use scx_boolean::{Sides, Tool};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_import_sc::Value as Json;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Cylinder, Plane, Surface};

use crate::json::{field, get, num, nums};
use crate::ops::{Outputs, Ran};
use crate::profile::{point, vector};
use crate::{Land, Operand, input, landed};

/// A whole turn, within rounding of the traced degrees.
const TURN_DEG: f64 = 360.0 - 1e-9;

fn unsupported(op: &str, what: &str) -> Land {
    Land::Unsupported(format!("{op} {what}"))
}

/// A traced range `[a, b]`.
fn range(j: &Json) -> Option<(f64, f64)> {
    match nums(j)?.as_slice() {
        &[a, b] if a <= b => Some((a, b)),
        _ => None,
    }
}

/// What a tool of `op` must reach past: the picked faces, or the whole body.
fn reach(op: &str) -> &'static str {
    if op == "split_faces" { "faces" } else { "body" }
}

/// The eight corners of each box in `boxes`: `None` where one is missing.
fn corners(boxes: impl IntoIterator<Item = Option<Extent3d>>) -> Option<Vec<Point3>> {
    let mut out = Vec::new();
    for b in boxes {
        let b = b?;
        let (lo, hi) = (b.min(), b.max());
        for k in 0..8 {
            out.push(Point3::new(
                if k & 1 == 0 { lo.x } else { hi.x },
                if k & 2 == 0 { lo.y } else { hi.y },
                if k & 4 == 0 { lo.z } else { hi.z },
            ));
        }
    }
    Some(out)
}

/// A traced tool's frame: `origin`, `xaxis`, `yaxis`, its z their cross.
fn frame(spec: &Json) -> Option<Frame> {
    let o = point(get(spec, "origin"))?;
    let (x, y) = (vector(get(spec, "xaxis"))?, vector(get(spec, "yaxis"))?);
    Frame::new(o, x.cross(y), x)
}

/// One traced tool of `op` as a surface covering `pts`, or why it is not mapped.
fn tool(op: &str, t: &Json, pts: &[Point3]) -> Result<Surface, Land> {
    let bad = || input(op, "tool");
    if let Some(spec) = field(t, "plane") {
        let f = frame(spec).ok_or_else(bad)?;
        let (u, v) = (
            range(get(spec, "u")).ok_or_else(bad)?,
            range(get(spec, "v")).ok_or_else(bad)?,
        );
        let o = f.origin();
        let inside = pts.iter().all(|p| {
            let d = *p - o;
            let (a, b) = (d.dot(f.x().into()), d.dot(f.y().into()));
            (u.0..=u.1).contains(&a) && (v.0..=v.1).contains(&b)
        });
        if !inside {
            return Err(unsupported(
                op,
                &format!("tool plane short of the {}", reach(op)),
            ));
        }
        return Ok(Surface::Plane(Plane::new(f)));
    }
    if let Some(spec) = field(t, "cylinder") {
        let f = frame(spec).ok_or_else(bad)?;
        let r = num(get(spec, "radius")).ok_or_else(bad)?;
        let (a, h) = (
            range(get(spec, "angle_deg")).ok_or_else(bad)?,
            range(get(spec, "height")).ok_or_else(bad)?,
        );
        if a.1 - a.0 < TURN_DEG {
            return Err(unsupported(op, "tool cylinder short of a turn"));
        }
        let o = f.origin();
        if !pts
            .iter()
            .all(|p| (h.0..=h.1).contains(&(*p - o).dot(f.z().into())))
        {
            return Err(unsupported(
                op,
                &format!("tool cylinder short of the {}", reach(op)),
            ));
        }
        let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).map_err(|_| bad())?;
        return Ok(Surface::Cylinder(c));
    }
    let kind = t
        .as_object()
        .and_then(|m| m.keys().next().map(str::to_owned))
        .unwrap_or_default();
    Err(unsupported(op, &format!("tool {kind}")))
}

/// `split_faces` of one operand.
pub(crate) fn split_faces(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let [o] = inputs else {
        return Err(input("split_faces", "one operand"));
    };
    let Some(ix) = o.index else {
        return Err(unsupported("split_faces", "faces on a built body"));
    };
    let at = get(p, "faces")
        .as_array()
        .ok_or_else(|| input("split_faces", "faces"))?
        .iter()
        .map(|i| {
            i.as_u64()
                .and_then(|i| usize::try_from(i).ok())
                .and_then(|i| ix.faces.get(i).copied())
                .ok_or_else(|| input("split_faces", "face out of range"))
        })
        .collect::<Result<Vec<FaceId>, Land>>()?;
    let pts = corners(
        at.iter()
            .map(|&f| o.body.face(f).and_then(scx_brep::Face::bounding_box)),
    )
    .ok_or_else(|| input("split_faces", "face box"))?;
    let surfaces = get(p, "tools")
        .as_array()
        .ok_or_else(|| input("split_faces", "tools"))?
        .iter()
        .map(|t| tool("split_faces", t, &pts))
        .collect::<Result<Vec<Surface>, Land>>()?;
    let tools: Vec<Tool<'_>> = surfaces.iter().map(Tool::Surface).collect();
    scx_boolean::split_faces(o.body, &at, &tools, cx)
        .map(|d| Ran {
            body: d.body,
            work: d.report.work,
            warnings: d.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// The parts of a split, one body each: the lumps behind the tool, then those in front
/// (each side's by region id), then those a sheet does not reach; the body whole where a side is
/// empty, as the pin's kernel `sliced` returns it.
fn parts(sides: Sides, cx: &Cx<'_>) -> Result<Outputs, Land> {
    let Sides {
        done,
        front,
        back,
        clear,
    } = sides;
    let work = done.report.work;
    let warnings = done.report.warnings;
    if front.is_empty() || back.is_empty() {
        return Ok(Outputs {
            bodies: vec![done.body],
            work,
            warnings,
        });
    }
    let bodies = back
        .iter()
        .chain(&front)
        .chain(&clear)
        .map(|&r| {
            done.body
                .part(&[r], cx.doc)
                .map(|(b, _)| b)
                .map_err(|e| landed(e.kind(), e.name()))
        })
        .collect::<Result<Vec<Brep>, Land>>()?;
    Ok(Outputs {
        bodies,
        work,
        warnings,
    })
}

/// `split_body` of one operand by its traced `tool`.
pub(crate) fn split_body(
    p: &Json,
    inputs: &[Operand<'_>],
    cx: &mut Cx<'_>,
) -> Result<Outputs, Land> {
    let [o] = inputs else {
        return Err(input("split_body", "one operand"));
    };
    let pts = corners([o.body.bounding_box()]).ok_or_else(|| input("split_body", "body box"))?;
    let by = tool("split_body", get(p, "tool"), &pts)?;
    let sides = scx_boolean::split(o.body, &Tool::Surface(&by), cx)
        .map_err(|e| landed(e.kind(), e.name()))?;
    parts(sides, cx)
}

/// `split_body_by_sheet` of the first operand by the second, a sheet, its record face `face`
/// naming the sides.
pub(crate) fn split_body_by_sheet(
    p: &Json,
    inputs: &[Operand<'_>],
    cx: &mut Cx<'_>,
) -> Result<Outputs, Land> {
    let [o, sheet] = inputs else {
        return Err(input("split_body_by_sheet", "two operands"));
    };
    let Some(ix) = sheet.index else {
        return Err(unsupported("split_body_by_sheet", "face on a built sheet"));
    };
    let facing = get(p, "face")
        .as_u64()
        .and_then(|i| usize::try_from(i).ok())
        .and_then(|i| ix.faces.get(i).copied())
        .ok_or_else(|| input("split_body_by_sheet", "face"))?;
    let sides = scx_boolean::split(
        o.body,
        &Tool::Sheet {
            sheet: sheet.body,
            facing,
        },
        cx,
    )
    .map_err(|e| landed(e.kind(), e.name()))?;
    parts(sides, cx)
}
