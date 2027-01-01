// Written for solidcorex. Apache-2.0.
//! Sheets in the case lab, and their trim and split (PF6665): a path pulled straight sideways
//! into an open sheet, a sheet trimmed by another keeping the regions picked, and a body
//! split by a sheet, the piece at a point kept, as SolidCraft's surface trim and split build
//! them.
//!
//! A script writes:
//! - `sheet(frame, path, width)`: the path (`line(length)` or `arc_path(radius, deg)` of less
//!   than a full turn, the paths `swept` takes: from the frame's origin along its `z`, an arc
//!   bending toward its `+x`) pulled `width` along the frame's `+y`: a rectangle, or a strip of
//!   a cylinder about the line through `[radius, 0, 0]` along `y`. It has area and no volume;
//! - `trim(sheet, tool, [[x, y, z], ...])`: `sheet` cut where the sheet `tool` crosses it, the
//!   regions nearest the points kept;
//! - `split(body, tool, [x, y, z])`: `body` cut by the sheet `tool`, the piece at the point
//!   kept. A sheet's piece is the region nearest the point; a solid's is the side of the tool
//!   the point is inside. A point that does not settle the piece is the lab's own refusal,
//!   `lab_piece_undecided`;
//! - `stitch([sheet, ...])`: the sheets joined along the edges they share, left a sheet;
//! - `thicken(sheet, out, inside)`: `sheet` made a solid that reaches `out` along its faces'
//!   normals and `inside` against them (PF7243).
//!
//! `imprint` cuts the same lines and keeps every region in one body; `subtract` and
//! `intersect` with a solid tool are Booleans, not these.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `sheet` | [`scx_make::extrude_sheet`] of the one segment | `solidcore_ops::sweep::extrude` of the one curve, no draft, no caps |
//! | `trim` | [`scx_boolean::trim`] | `solidcore_ops::trim::trim_sheet` |
//! | `split`, a sheet | [`scx_boolean::split_sheet`] | `solidcore_ops::trim::split_sheet` |
//! | `split`, a solid | [`scx_boolean::split`], the side taken out by [`Brep::part`] | `solidcore_ops::split::split_body_by_sheet` |
//! | `stitch` | [`scx_stitch::stitch`], sheets wanted | `solidcore_ops::stitch::gather` and `stitch` |
//! | `thicken` | [`scx_offset::thicken()`] | `solidcore_ops::offset::thicken`, one side or both alike |
//!
//! Both kernels get the path from [`Sheet::piece`] in [`Sheet::frame`], the same numbers.

use scx_bodyq::{PointClass, classify_point, pick_at};
use scx_boolean::{BooleanError, Tool};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EntityKind, Region};
use scx_make::Span;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Polycurve, Segment};

use crate::case::Place;
use crate::run::NotMade;
use crate::swept::Path;
use crate::taper::Piece;

/// An open sheet: a path pulled straight sideways (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Sheet {
    /// Its frame: the path starts at the origin along `z`, and is pulled along `y`.
    pub at: Place,
    /// The path.
    pub path: Path,
    /// How far it is pulled.
    pub width: f64,
}

impl Sheet {
    /// The path as one piece in [`Sheet::frame`]'s `x, y` plane. `None` for a path that is
    /// neither a line nor an arc of less than a full turn, or a size not above 0.
    #[must_use]
    pub fn piece(&self) -> Option<Piece> {
        let positive = |x: f64| x.is_finite() && x > 0.0;
        if !positive(self.width) {
            return None;
        }
        match self.path {
            Path::Line { length } if positive(length) => Some(Piece::Line {
                start: [0.0; 2],
                end: [length, 0.0],
            }),
            Path::Arc { radius, angle } if positive(radius) && positive(angle) && angle < 360.0 => {
                let (turn, from) = (angle.to_radians(), -core::f64::consts::FRAC_PI_2);
                Some(Piece::Arc {
                    centre: [0.0, radius],
                    radius,
                    start: [0.0; 2],
                    end: [radius * fmath::sin(turn), radius * (1.0 - fmath::cos(turn))],
                    from,
                    to: from + turn,
                    clockwise: false,
                })
            }
            _ => None,
        }
    }

    /// The frame the path is drawn in and pulled along the `z` axis of: its `x`, `y` and `z`
    /// are the sheet's frame's `z`, `x` and `y`.
    #[must_use]
    pub fn frame(&self) -> Option<Frame> {
        let f = crate::run::frame(&self.at)?;
        Frame::new(f.origin(), *f.y(), *f.z())
    }
}

/// `s` built on scx. A failure is node `node`'s, by the kernel's name.
///
/// # Errors
///
/// `lab_frame_degenerate`, `lab_profile_degenerate` for a path [`Sheet::piece`] refuses, and
/// the extrusion's errors.
pub fn build(s: &Sheet, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let f = s.frame().ok_or_else(|| lab(node, "lab_frame_degenerate"))?;
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let segment = match s.piece() {
        Some(Piece::Line { start, end }) => Segment::line(p(start), p(end)),
        Some(Piece::Arc {
            centre, start, end, ..
        }) => Segment::arc(p(centre), p(start), p(end), Sense::Forward),
        _ => return Err(lab(node, "lab_profile_degenerate")),
    };
    let chain = Polycurve::new(vec![segment], cx.doc.resolution())
        .map_err(|e| named(node, e.kind().name(), e.name()))?;
    let span = Span::new(Length::ZERO, Length::from_mm(s.width));
    scx_make::extrude_sheet(&chain, &f, span, cx)
        .map(|m| m.body)
        .map_err(|e| named(node, e.kind().name(), e.name()))
}

/// A sheet to thicken (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Thick {
    /// The sheet.
    pub body: usize,
    /// How far along its faces' normals.
    pub out: f64,
    /// How far against them.
    pub inside: f64,
}

/// `sheets` joined along the edges they share. A failure is node `node`'s, by the kernel's name.
///
/// # Errors
///
/// The stitch's.
pub fn stitched(
    sheets: &[&Brep],
    node: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_stitch::NoItems>, NotMade> {
    scx_stitch::stitch(sheets, scx_stitch::Want::Sheets, cx)
        .map(|s| s.done)
        .map_err(|e| named(node, e.kind().name(), e.name()))
}

/// `sheet` thickened as `t` says.
///
/// # Errors
///
/// The thicken's.
pub fn thickened(
    t: &Thick,
    sheet: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_offset::Thickened>, scx_offset::OffsetError> {
    let how = scx_offset::Thicken::Both {
        out: Length::from_mm(t.out),
        inside: Length::from_mm(t.inside),
    };
    scx_offset::thicken(sheet, how, scx_offset::Join::Extend, cx)
}

fn named(node: usize, kind: &str, name: &str) -> NotMade {
    NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

fn lab(node: usize, name: &str) -> NotMade {
    named(node, "refused", name)
}

fn boolean(node: usize, e: &BooleanError) -> NotMade {
    named(node, e.kind().name(), e.name())
}

/// The point of three numbers.
fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// `body` trimmed by `tool`, the regions nearest `keep` kept (module docs).
///
/// # Errors
///
/// The kernel's, as node `node`'s.
pub fn trim(
    body: &Brep,
    tool: &Brep,
    keep: &[[f64; 3]],
    node: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, NotMade> {
    let keep: Vec<Point3> = keep.iter().map(|&p| point(p)).collect();
    scx_boolean::trim(body, tool, &keep, cx).map_err(|e| boolean(node, &e))
}

/// `body` split by the sheet `tool`, the piece at `at` kept (module docs).
///
/// # Errors
///
/// The kernel's, as node `node`'s; `lab_piece_undecided` for a point that settles no piece.
pub fn split(
    body: &Brep,
    tool: &Brep,
    at: [f64; 3],
    node: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, NotMade> {
    let at = point(at);
    if body.regions().any(Region::is_solid) {
        side_at(body, tool, at, node, cx)
    } else {
        region_at(body, tool, at, node, cx)
    }
}

/// The side of the solid `body` that `at` is inside, cut by `tool`; the part alone where `tool` does
/// not reach the part `at` is inside.
fn side_at(
    body: &Brep,
    tool: &Brep,
    at: Point3,
    node: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, NotMade> {
    let undecided = || lab(node, "lab_piece_undecided");
    let facing = tool
        .faces()
        .next()
        .ok_or_else(|| lab(node, "lab_tool_no_face"))?
        .id();
    let tool = Tool::Sheet {
        sheet: tool,
        facing,
    };
    let sides = scx_boolean::split(body, &tool, cx).map_err(|e| boolean(node, &e))?;
    let mut budget = cx.budget();
    let class = classify_point(&sides.done.body, at, &mut budget, cx.stop)
        .map_err(|e| named(node, e.kind().name(), e.name()))?;
    let PointClass::In(r) = class else {
        return Err(undecided());
    };
    let side = [sides.front, sides.back]
        .into_iter()
        .chain(sides.clear.into_iter().map(|part| vec![part]))
        .find(|s| s.contains(&r))
        .ok_or_else(undecided)?;
    let (part, changes) = sides
        .done
        .body
        .part(&side, cx.doc)
        .map_err(|e| named(node, e.kind().name(), e.name()))?;
    let part = Done::new(part, changes, Report::empty(budget.used()));
    Ok(sides.done.then(part))
}

/// The region of the sheet `body`, cut by `tool`, nearest `at`.
fn region_at(
    body: &Brep,
    tool: &Brep,
    at: Point3,
    node: usize,
    cx: &mut Cx<'_>,
) -> Result<Done<scx_boolean::NoItems>, NotMade> {
    let undecided = || lab(node, "lab_piece_undecided");
    let pieces = scx_boolean::split_sheet(body, tool, cx).map_err(|e| boolean(node, &e))?;
    let mut budget = cx.budget();
    let mut ranked = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let reach = piece
            .body
            .bounding_box()
            .ok_or_else(undecided)?
            .max_distance_to_point(at);
        let near = pick_at(
            &piece.body,
            &[at],
            EntityKind::Face,
            Length::from_mm(reach),
            &mut budget,
            cx.stop,
        )
        .map_err(|e| named(node, e.kind().name(), e.name()))?;
        // sorted by distance: the first is the piece's own
        let near = near
            .first()
            .and_then(|row| row.first())
            .ok_or_else(undecided)?
            .distance;
        ranked.push((near, piece));
    }
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut ranked = ranked.into_iter();
    let (near, piece) = ranked.next().ok_or_else(undecided)?;
    if let Some((next, _)) = ranked.next()
        && !settles(near, next)
    {
        return Err(undecided());
    }
    Ok(piece)
}

/// Whether a point `near` one piece and `next` from the second nearest is surely the first's:
/// 1e-3 mm apart or more, a hundred of the kernels' resolutions. A case's point says which
/// piece is meant, so it is given well inside one.
#[must_use]
pub fn settles(near: f64, next: f64) -> bool {
    next - near >= 1e-3
}
