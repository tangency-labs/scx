// Written for solidcorex. Apache-2.0.
//! One traced operation run through scx.
//!
//! Each op the rig traces maps to one scx call ([`run`]); the doc line of each mapping names
//! it. An op with no scx mapping yet lands `unsupported op <name>`, and a parameter the
//! mapping does not take yet (an open extrude, a sweep along a curved path) lands
//! `unsupported <op> <what>`: each is a gap of the swap from solidcore to scx.

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::Brep;
use scx_brep::op::{Cx, Done, Warning};
use scx_import_sc::Value as Json;
use scx_make::{Made, MakeError};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_paths::Caused as _;
use scx_planar::{Corner, PlanarError, Polycurve, Region, SegmentKind, find_profiles};
use scx_surface::Plane;
use scx_taper::Taper;

use crate::json::{field, get, num, nums};

use crate::profile::{Placed, arc_mids, placed, point, points, vector};
use crate::{Land, Operand, input, landed};
use scx_num::vector3d::Point3;

/// The ops [`run`] maps; any other lands `unsupported op <name>`.
pub const MAPPED: &[&str] = &[
    "extrude",
    "revolve",
    "sweep",
    "loft",
    "sweep_stations",
    "make_sphere",
    "boolean",
    "boolean_tagged",
    "union_all",
    "blend_dropping",
    "stitch",
    "blend_setback",
    "blend_setback_open",
    "chamfer_sides",
    "fillet_variable",
    "fillet_two_distances",
    "shell",
    "transform",
    "make_torus",
    "thicken",
    "offset_faces",
    "transform_face",
    "draft",
    "merge_faces",
    "screw_sweep",
    "untrim_face",
    "extend_sheet",
    "split_body",
    "split_body_by_sheet",
];

/// A traced op scx built.
#[derive(Debug, Clone)]
pub struct Ran {
    /// The body.
    pub body: Brep,
    /// The work the scx call reports (its `Report::work`); 0 for a maker, which reports none.
    pub work: u64,
    /// The warnings the scx call reports (its `Report::warnings`): for a maker, those of the
    /// union joining its regions' bodies ([`joined`], row `PF4223`), else none.
    pub warnings: Vec<Warning>,
}

impl Ran {
    const fn made(body: Brep) -> Self {
        Self {
            body,
            work: 0,
            warnings: Vec::new(),
        }
    }
}

/// What a traced call that may make several bodies made ([`run_all`]).
#[derive(Debug, Clone)]
pub struct Outputs {
    /// The bodies, in the order the trace names its outputs.
    pub bodies: Vec<Brep>,
    /// The work the scx call reports.
    pub work: u64,
    /// The warnings the scx call reports ([`Ran::warnings`]).
    pub warnings: Vec<Warning>,
}

/// The traced op `op` as [`run`] runs it, with every body it makes: a split's parts
/// (`split_body`, `split_body_by_sheet`) one body each, any other op its one body.
///
/// # Errors
///
/// As [`run`].
pub fn run_all(
    op: &str,
    params: &Json,
    inputs: &[Operand<'_>],
    cx: &mut Cx<'_>,
) -> Result<Outputs, Land> {
    match op {
        "split_body" => crate::split::split_body(params, inputs, cx),
        "split_body_by_sheet" => crate::split::split_body_by_sheet(params, inputs, cx),
        _ => run(op, params, inputs, cx).map(|r| Outputs {
            bodies: vec![r.body],
            work: r.work,
            warnings: r.warnings,
        }),
    }
}

/// The traced op `op` with `params` on `inputs` (the operand bodies, in the trace's order),
/// through scx. A pick in `params` is read on its operand by record index where the operand
/// was opened from a traced record, else by its place ([`crate::pick`]).
///
/// # Errors
///
/// How the call landed ([`Land`]): scx's refusal, `unsupported op <name>` for an op with no
/// mapping, `unsupported <op> <what>` for a parameter the mapping does not take, or
/// [`Land::Input`] for a call that is not well formed.
pub fn run(op: &str, params: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let none = |cx: &mut Cx<'_>, f: fn(&Json, &mut Cx<'_>) -> Result<Ran, Land>| {
        if inputs.is_empty() {
            f(params, cx)
        } else {
            Err(input(op, "takes no operands"))
        }
    };
    match op {
        "extrude" => none(cx, extrude),
        "revolve" => none(cx, revolve),
        "sweep" => none(cx, sweep),
        "loft" => none(cx, |p, cx| loft(p, cx).map(Ran::made)),
        "sweep_stations" => none(cx, |p, cx| sweep_stations(p, cx).map(Ran::made)),
        "make_sphere" => none(cx, |p, cx| sphere(p, cx).map(Ran::made)),
        "make_torus" => none(cx, |p, cx| torus(p, cx).map(Ran::made)),
        "screw_sweep" => none(cx, screw_sweep),
        "boolean" | "boolean_tagged" => boolean(op, params, &bodies(inputs), cx),
        "union_all" => union_all(&bodies(inputs), cx),
        _ if crate::blend::OPS.contains(&op) => blend(op, params, inputs, cx),
        "shell" => shell(params, inputs, cx),
        "stitch" => stitch(params, inputs, cx),
        "transform" => transform(params, inputs, cx),
        "thicken" => thicken(params, inputs, cx),
        "offset_faces" => offset_faces(params, inputs, cx),
        "transform_face" => transform_face(params, inputs, cx),
        "draft" => draft(params, inputs, cx),
        "merge_faces" => merge_faces(params, inputs, cx),
        "untrim_face" => untrim_face(params, inputs, cx),
        "extend_sheet" => extend_sheet(params, inputs, cx),
        "split_faces" => crate::split::split_faces(params, inputs, cx),
        "split_body" | "split_body_by_sheet" => {
            let Outputs {
                bodies,
                work,
                warnings,
            } = run_all(op, params, inputs, cx)?;
            match <[Brep; 1]>::try_from(bodies) {
                Ok([body]) => Ok(Ran {
                    body,
                    work,
                    warnings,
                }),
                Err(_) => Err(input(op, "makes several bodies: ops::run_all")),
            }
        }
        other => Err(Land::Unsupported(format!("op {other}"))),
    }
}

fn bodies<'a>(inputs: &[Operand<'a>]) -> Vec<&'a Brep> {
    inputs.iter().map(|o| o.body).collect()
}

fn made<X>(r: Result<Made<X>, MakeError>) -> Result<Brep, Land> {
    r.map(|m| m.body).map_err(|e| landed(e.kind(), e.name()))
}

fn booleaned(r: Result<Done<scx_boolean::NoItems>, BooleanError>) -> Result<Ran, Land> {
    r.map(|d| Ran {
        body: d.body,
        work: d.report.work,
        warnings: d.report.warnings,
    })
    .map_err(|e| landed(e.kind(), e.name()))
}

/// The regions `profile`'s pieces bound in `frame`'s plane, taken even-odd as the rig's
/// kernel takes a profile's loops: a region filling another's hole is left out, a region
/// inside that one's hole is kept, and so on ([`find_profiles`]).
fn regions(op: &str, profile: &Json, frame: &Frame, cx: &mut Cx<'_>) -> Result<Vec<Region>, Land> {
    regions_placed(op, profile, frame, cx).map(|(r, _)| r)
}

/// [`regions`], with the points where two spans of one NURBS piece meet ([`Placed::joints`]).
fn regions_placed(
    op: &str,
    profile: &Json,
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(Vec<Region>, Vec<Point2>), Land> {
    let res = cx.doc.resolution();
    let Placed {
        segments: segs,
        joints,
    } = placed(profile, frame, res.zone().mm())?;
    let mut budget = cx.budget();
    let found = find_profiles(&segs, res, &mut budget, cx.stop)
        .map_err(|e| Land::Refused(format!("{op} profile {e}").replace(' ', "_")))?;
    let ps = found.profiles;
    // depth: how many holes a profile's outer loop fills, by the input pieces bounding them
    let filling: Vec<Option<usize>> = ps
        .iter()
        .enumerate()
        .map(|(i, p)| {
            ps.iter()
                .enumerate()
                .position(|(j, q)| j != i && q.hole_pieces.contains(&p.outer_pieces))
        })
        .collect();
    let depth: Vec<usize> = (0..ps.len())
        .map(|i| {
            let mut d = 0;
            let mut at = filling.get(i).copied().flatten();
            while let Some(j) = at {
                d += 1;
                at = if d > ps.len() {
                    None
                } else {
                    filling.get(j).copied().flatten()
                };
            }
            d
        })
        .collect();
    let kept: Vec<Region> = ps
        .into_iter()
        .zip(depth)
        .filter(|(_, d)| d % 2 == 0)
        .map(|(p, _)| p.region)
        .collect();
    if kept.is_empty() {
        return Err(Land::Refused(format!("{op}_profile_bounds_no_region")));
    }
    Ok((kept, joints))
}

/// `joins[l][i]` for [`scx_make::extrude_joined`]: segment `i` of loop `l` (the outer loop,
/// then the holes) starts at a joint of one NURBS piece's spans, so goes on the curve of the
/// segment before it.
fn joins(region: &Region, joints: &[Point2]) -> Vec<Vec<bool>> {
    let zone = region.resolution().zone().mm();
    std::iter::once(region.outer())
        .chain(region.holes())
        .map(|l| {
            l.segments()
                .iter()
                .map(|s| joints.iter().any(|&j| (s.start() - j).length() <= zone))
                .collect()
        })
        .collect()
}

/// Each region's body, joined into one when there are several (`scx_boolean::boolean_all`
/// union), as a maker's result: no work, the union's warnings (row `PF4223`: a gap or
/// crevice under the resolution it closes is said).
fn joined(mut bodies: Vec<Brep>, cx: &mut Cx<'_>) -> Result<Ran, Land> {
    if bodies.len() == 1 {
        return bodies
            .pop()
            .map(Ran::made)
            .ok_or_else(|| Land::Input("no bodies".into()));
    }
    let [first, rest @ ..] = bodies.as_slice() else {
        return Err(Land::Input("no bodies".into()));
    };
    let rest: Vec<&Brep> = rest.iter().collect();
    booleaned(scx_boolean::boolean_all(first, &rest, BooleanOp::Union, cx)).map(|r| Ran {
        warnings: r.warnings,
        ..Ran::made(r.body)
    })
}

/// `extrude` (profile, direction, distance, draft, corner, cap): `scx_make::extrude` of each
/// region the profile bounds in the plane normal to `direction`, over `0..distance`; with a
/// draft, [`drafted`]; open (`cap` false), [`extrude_open`]. A profile not normal to the
/// direction is not mapped yet.
fn extrude(p: &Json, cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let (Some(d), Some(len)) = (vector(get(p, "direction")), num(get(p, "distance"))) else {
        return Err(input("extrude", "direction or distance"));
    };
    let draft = match get(p, "draft") {
        Json::Null => 0.0,
        j => num(j).ok_or_else(|| input("extrude", "draft"))?,
    };
    if get(p, "cap").as_bool() == Some(false) {
        return extrude_open(p, d, len, draft, cx).map(Ran::made);
    }
    let frame = extrude_frame(p, d)?;
    if draft != 0.0 {
        return drafted(p, &frame, len, draft, cx).map(Ran::made);
    }
    let span = extrude_span(len);
    let mut bodies = Vec::new();
    let (regions, joints) = regions_placed("extrude", get(p, "profile"), &frame, cx)?;
    for r in regions {
        let joins = joins(&r, &joints);
        bodies.push(made(scx_make::extrude_joined(
            &r, &joins, &frame, span, cx,
        ))?);
    }
    joined(bodies, cx)
}

/// An extrude's frame: at the profile's first point, its z along `d`.
fn extrude_frame(p: &Json, d: Vec3) -> Result<Frame, Land> {
    let origin = *points(get(p, "profile"))
        .first()
        .ok_or_else(|| input("extrude", "profile"))?;
    let hint = if d.x.abs() < 0.9 * d.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    Frame::new(origin, d, hint).ok_or_else(|| input("extrude", "direction"))
}

/// An extrude's span along its frame's z: `0..len`, or `len..0` for a negative length.
fn extrude_span(len: f64) -> scx_make::Span {
    if len >= 0.0 {
        scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(len))
    } else {
        scx_make::Span::new(Length::from_mm(len), Length::from_mm(0.0))
    }
}

/// An open (uncapped) `extrude` (`cap` false): `scx_make::extrude_sheet_joined` of the
/// profile's pieces as one polycurve (open, or closed into a tube) in the plane normal to
/// `direction`, over `0..distance`: the walls alone, a sheet, the spans of one NURBS piece one
/// run. A drafted open extrude, a profile of several chains (a gap between pieces) and a
/// profile not normal to the direction are not mapped yet.
fn extrude_open(p: &Json, d: Vec3, len: f64, draft: f64, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    if draft != 0.0 {
        return Err(Land::Unsupported("extrude open draft".into()));
    }
    let frame = extrude_frame(p, d)?;
    let (chain, joins) = open_chain("extrude", get(p, "profile"), &frame, cx)?;
    made(scx_make::extrude_sheet_joined(
        &chain,
        &joins,
        &frame,
        extrude_span(len),
        cx,
    ))
}

/// The profile of an open (uncapped) `op`, placed in `frame`'s plane, as one polycurve (open,
/// or closed), with whether each of its segments starts at a joint within one NURBS piece
/// ([`Placed::joints`]). A profile of several chains (a gap between pieces) is not mapped yet;
/// a chain that crosses or touches itself is refused, `<op>_profile_<why>`.
fn open_chain(
    op: &str,
    profile: &Json,
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(Polycurve, Vec<bool>), Land> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let Placed {
        segments: segs,
        joints,
    } = placed(profile, frame, zone)?;
    let chain = match Polycurve::new(segs, res) {
        Ok(c) => c,
        Err(PlanarError::Open { .. }) => {
            return Err(Land::Unsupported(format!("{op} open several chains")));
        }
        Err(e) => {
            return Err(Land::Refused(format!("{op} profile {e}").replace(' ', "_")));
        }
    };
    let joins = chain
        .segments()
        .iter()
        .map(|s| joints.iter().any(|&j| (s.start() - j).length() <= zone))
        .collect();
    Ok((chain, joins))
}

/// Whether the profile, placed in `frame`'s plane, is one open chain of pieces end to end
/// (its last piece not ending where its first starts): a `Polycurve` that is not closed.
fn open_one_chain(profile: &Json, frame: &Frame, cx: &mut Cx<'_>) -> Result<bool, Land> {
    let res = cx.doc.resolution();
    let segs = placed(profile, frame, res.zone().mm())?.segments;
    Ok(Polycurve::new(segs, res).is_ok_and(|c| !c.closed()))
}

/// A drafted `extrude`: `scx_taper::extrude` of the one region the profile bounds, over
/// `0..distance` along the direction, every wall leaning by `draft` radians (positive
/// inward, as the pin signs it), corners closed by `corner` (`curvature`, `tangent`, `round`:
/// the pin's `DraftCorner`, mapped to [`Corner::Extend`], [`Corner::Tangent`],
/// [`Corner::Round`]). As the pin's ops `extrude`, the distance must be finite and positive
/// (else the call is not well formed), and a drafted profile one closed loop: several loops
/// or a hole are refused, `extrude_draft_profile_not_one_loop`.
fn drafted(p: &Json, frame: &Frame, len: f64, draft: f64, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    if !(draft.is_finite() && len.is_finite() && len > 0.0) {
        return Err(input("extrude", "draft or distance"));
    }
    let corner = match get(p, "corner") {
        Json::Null => Corner::Extend,
        j => match j.as_str() {
            Some("curvature") => Corner::Extend,
            Some("tangent") => Corner::Tangent,
            Some("round") => Corner::Round,
            _ => return Err(input("extrude", "corner")),
        },
    };
    let mut found = regions("extrude", get(p, "profile"), frame, cx)?;
    let region = match found.pop() {
        Some(r) if found.is_empty() && r.holes().is_empty() => r,
        _ => return Err(Land::Refused("extrude_draft_profile_not_one_loop".into())),
    };
    // The pin's ops also refuse |draft| >= pi/2 - 1e-6: a tolerance cap, not ported;
    // scx_taper refuses |draft| >= pi/2 (AngleOutOfRange) and builds below it.
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(len));
    scx_taper::extrude(&region, frame, span, Taper::new(draft, corner), cx)
        .map(|m| m.body)
        .map_err(|e| landed(e.kind(), e.name()))
}

/// `revolve` (profile, origin, direction, angle, cap): `scx_make::revolve` of each region the
/// profile bounds, in its plane through the axis, by `angle` about `direction` (a whole turn
/// from 2 pi). Uncapped (`cap` false, the pin's rotational sweep with no caps), a partial turn
/// of any profile, and a whole turn of a profile that bounds no region (an open chain), is
/// `scx_make::revolve_open` of the profile as one polycurve: its walls alone, a sheet. A whole
/// turn of a closed profile is the same closed solid capped or not, and keeps the regions'
/// route.
fn revolve(p: &Json, cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let (Some(o), Some(axis), Some(angle)) = (
        point(get(p, "origin")),
        vector(get(p, "direction")).and_then(Vec3::normalized),
        num(get(p, "angle")),
    ) else {
        return Err(input("revolve", "origin, direction or angle"));
    };
    let open = get(p, "cap").as_bool() == Some(false);
    turned(get(p, "profile"), o, axis.as_vec(), angle, open, cx)
}

/// [`revolve`]'s build: `profile` turned `angle` about the unit `axis` through `o`, uncapped
/// when `open`.
fn turned(
    profile: &Json,
    o: Point3,
    axis: Vec3,
    angle: f64,
    open: bool,
    cx: &mut Cx<'_>,
) -> Result<Ran, Land> {
    let whole = angle.abs() >= core::f64::consts::TAU - 1e-12;
    // the profile's plane: through the axis and the profile point farthest from it (an
    // arc's middle counted: a half circle's ends and centre may all lie on the axis)
    let off = points(profile)
        .into_iter()
        .chain(arc_mids(profile))
        .map(|q| {
            let d = q - o;
            d - axis * d.dot(axis)
        })
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .ok_or_else(|| input("revolve", "profile"))?;
    let normal = axis
        .cross(off)
        .normalized()
        .ok_or_else(|| Land::Refused("revolve_profile_on_its_axis".into()))?
        .as_vec();
    // frame: y along the axis, x out towards the profile
    let frame =
        Frame::new(o, normal, axis.cross(normal)).ok_or_else(|| input("revolve", "frame"))?;
    let turn = if whole {
        scx_make::Turn::Full
    } else if angle > 0.0 {
        scx_make::Turn::Partial {
            from: 0.0,
            to: angle,
        }
    } else {
        scx_make::Turn::Partial {
            from: angle,
            to: 0.0,
        }
    };
    // Uncapped, a partial turn is always the sheet; a whole turn is when the profile is one
    // open chain, decided from the profile (closed loops, one or several, are the regions'
    // closed solid, as before, and their refusals stay theirs).
    if open && (!whole || open_one_chain(profile, &frame, cx)?) {
        let (chain, joins) = open_chain("revolve", profile, &frame, cx)?;
        return made(scx_make::revolve_open(&chain, &joins, &frame, turn, cx)).map(Ran::made);
    }
    let mut bodies = Vec::new();
    for r in regions("revolve", profile, &frame, cx)? {
        bodies.push(made(scx_make::revolve(&r, &frame, turn, cx))?);
    }
    joined(bodies, cx)
}

/// `screw_sweep` (profile, origin, direction, pitch, turns, tolerance): `scx_paths::sweep_helix`
/// of each region the profile bounds in its own plane ([`section_plane`]: through the axis,
/// a thread's section, or across it, a screwed disc), carried `turns` right-handed turns about
/// the axis through `origin` along `direction`, rising `pitch` (signed) per turn, capped, one
/// face per surface piece of a wall (the pin's `ScrewWalls::Pieces` splits them per half
/// turn). The pin's `tolerance` is how near its fitted walls lie to the true screw
/// surfaces; scx's walls are the screw surfaces themselves (exact, or under
/// `Owed::HelixTilt` across the axis), so it is read and checked only (finite and positive,
/// as the pin asks).
fn screw_sweep(p: &Json, cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let (Some(o), Some(axis), Some(pitch), Some(turns), Some(tol)) = (
        point(get(p, "origin")),
        vector(get(p, "direction")),
        num(get(p, "pitch")),
        num(get(p, "turns")),
        num(get(p, "tolerance")),
    ) else {
        return Err(input(
            "screw_sweep",
            "origin, direction, pitch, turns or tolerance",
        ));
    };
    if !(tol.is_finite() && tol > 0.0) {
        return Err(input("screw_sweep", "tolerance"));
    }
    let profile = get(p, "profile");
    let frame = section_plane(profile, cx.doc.resolution().zone().mm())
        .ok_or_else(|| Land::Unsupported("screw_sweep profile in no plane".into()))?;
    let helix = scx_paths::Helix {
        pitch,
        turns,
        law: &[],
    };
    let mut bodies = Vec::new();
    for r in regions("screw_sweep", profile, &frame, cx)? {
        let m = scx_paths::sweep_helix(&r, &frame, o, axis, &helix, cx)
            .map_err(|e| landed(e.kind(), e.name()))?;
        bodies.push(m.body);
    }
    joined(bodies, cx)
}

/// Match `scx-make`'s `ARC_PATH_GAP` in mm. Axes within the document's zone can still
/// put the end of a wide profile off the path if read as a single turn.
const ARC_PATH_GAP: f64 = 1e-9;

/// `sweep` (profile, path, frame, cap): `scx_paths::sweep_point_path` of each region the
/// profile bounds along the path's pieces (lines, arcs, NURBS: `scx_paths::curve_segs`), the
/// pin's `sweep_placed`. `frame: follow` keeps the profile square to the path (the plane at the
/// path's start across its tangent, [`scx_make::Orientation::Perpendicular`]); `translate`
/// carries it as drawn ([`scx_make::Orientation::Parallel`], in the profile's own plane, with
/// no least crossing: the pin's `SweepFrame::Translate` takes any path that leaves that plane).
/// Along lines and arcs, a NURBS piece's spans that are lines or arcs within the zone among
/// them, the sweep is exact; along a free-form span it is Sampled (`Owed::PathSkin`, the pin's
/// curve sweep). An open sweep is [`sweep_open`]. With
/// `frame: follow`, a path of arcs about one axis (`scx_paths::path_as_arc`, a whole turn at
/// most) is the pin's rotational sweep (`sweep_placed`'s arc route, `create_rotational_sweep`,
/// row PF3060): the profile turned about the axis ([`turned`]), one wall a profile segment
/// however many arcs the path has (four quarter arcs of one circle make a ring of 4 faces,
/// where the walls piece by piece make 16).
fn sweep(p: &Json, cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let translate = match get(p, "frame").as_str() {
        Some("follow") => false,
        Some("translate") => true,
        _ => return Err(input("sweep", "frame")),
    };
    let path_land = |e: scx_paths::PathCause| landed(e.kind(), e.name());
    let mut segs = Vec::new();
    for side in crate::space::sides(get(p, "path"))? {
        let span = [side.interval.min(), side.interval.max()];
        let res = cx.doc.resolution();
        segs.extend(scx_paths::curve_segs(&side.curve, span, res).map_err(path_land)?);
    }
    if get(p, "cap").as_bool() == Some(false) {
        return sweep_open(p, &segs, translate, cx);
    }
    // the pin's arc route (a path of arcs is no line, the route before it)
    // (one arc's walls along it are already the turn's, one column; a profile the revolve
    // does not take, the walls along the path take, as before)
    if !translate
        && segs.len() > 1
        && let Some(arc) = scx_paths::path_as_arc(&segs, ARC_PATH_GAP)
    {
        let profile = get(p, "profile");
        match turned(profile, arc.centre, arc.axis.as_vec(), arc.angle, false, cx) {
            Err(Land::Unsupported(_)) => {}
            ran => return ran,
        }
    }
    let (frame, shape) = sweep_frame(p, &segs, translate, cx)?;
    let path = scx_paths::PointPath {
        pieces: vec![scx_paths::PathPiece::Segs(segs)],
    };
    let mut bodies = Vec::new();
    for r in regions("sweep", get(p, "profile"), &frame, cx)? {
        let mut budget = cx.budget();
        let made = scx_paths::sweep_point_path(&r, &frame, &path, &shape, cx, &mut budget)
            .map_err(|e| landed(e.kind(), e.name()))?;
        bodies.push(made.body);
    }
    joined(bodies, cx)
}

/// A `sweep`'s profile plane at the path's start and its frame: square to the path's tangent
/// for `follow` ([`scx_make::Orientation::Perpendicular`]), the profile's own plane for
/// `translate` ([`scx_make::Orientation::Parallel`], no least crossing).
fn sweep_frame(
    p: &Json,
    segs: &[scx_paths::PathSeg],
    translate: bool,
    cx: &Cx<'_>,
) -> Result<(Frame, scx_make::PathFrame), Land> {
    let path_land = |e: scx_paths::PathCause| landed(e.kind(), e.name());
    let (from, t) = scx_paths::along_segs(segs, 0.0).map_err(path_land)?;
    let zone = cx.doc.resolution().zone().mm();
    let (frame, orientation) = if translate {
        let drawn = section_plane(get(p, "profile"), zone)
            .ok_or_else(|| Land::Unsupported("sweep profile in no plane".into()))?;
        let frame = Frame::new(from, drawn.z().as_vec(), drawn.x().as_vec())
            .ok_or_else(|| input("sweep", "frame"))?;
        let parallel = scx_make::Orientation::Parallel {
            least_crossing: 0.0,
        };
        (frame, parallel)
    } else {
        let hint = if t.z.abs() < 0.9 * t.length() {
            Vec3::Z
        } else {
            Vec3::X
        };
        let frame = Frame::new(from, t, hint).ok_or_else(|| input("sweep", "frame"))?;
        (frame, scx_make::Orientation::Perpendicular)
    };
    let shape = scx_make::PathFrame::Shaped(scx_make::Shape {
        orientation,
        ..scx_make::Shape::PLAIN
    });
    Ok((frame, shape))
}

/// An open (uncapped) `sweep`, by the pin's `sweep_placed` routes in its order: a path of
/// lines along one line (`scx_paths::path_as_line`) is the linear sweep, the profile's walls
/// along it ([`extrude_open`]'s `scx_make::extrude_sheet_joined`); with `frame: follow`, a path
/// of arcs about one axis (`scx_paths::path_as_arc`) is the rotational sweep, the profile
/// turned about it uncapped ([`turned`]'s `scx_make::revolve_open`). Any other path (the
/// pin's sweep along segments and its curve sweep, uncapped) is the chain's walls alone along
/// it, `scx_paths::sweep_point_path_open` (KC-18: exact along lines and arcs, the skin along a
/// NURBS piece).
fn sweep_open(
    p: &Json,
    segs: &[scx_paths::PathSeg],
    translate: bool,
    cx: &mut Cx<'_>,
) -> Result<Ran, Land> {
    let zone = cx.doc.resolution().zone().mm();
    if let Some(line) = scx_paths::path_as_line(segs, zone) {
        let d = line.direction.as_vec();
        let frame = extrude_frame(p, d)?;
        let (chain, joins) = open_chain("sweep", get(p, "profile"), &frame, cx)?;
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(line.length));
        return made(scx_make::extrude_sheet_joined(
            &chain, &joins, &frame, span, cx,
        ))
        .map(Ran::made);
    }
    if !translate && let Some(arc) = scx_paths::path_as_arc(segs, ARC_PATH_GAP) {
        let profile = get(p, "profile");
        return turned(profile, arc.centre, arc.axis.as_vec(), arc.angle, true, cx);
    }
    let (frame, shape) = sweep_frame(p, segs, translate, cx)?;
    let (chain, _) = open_chain("sweep", get(p, "profile"), &frame, cx)?;
    let path = scx_paths::PointPath {
        pieces: vec![scx_paths::PathPiece::Segs(segs.to_vec())],
    };
    let mut budget = cx.budget();
    let made = scx_paths::sweep_point_path_open(&chain, &frame, &path, &shape, cx, &mut budget)
        .map_err(|e| landed(e.kind(), e.name()))?;
    Ok(Ran::made(made.body))
}

/// `make_sphere` (center, radius): `scx_make::sphere`.
fn sphere(p: &Json, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    let (Some(c), Some(r)) = (point(get(p, "center")), num(get(p, "radius"))) else {
        return Err(input("make_sphere", "center or radius"));
    };
    let frame = Frame::new(c, Vec3::Z, Vec3::X).ok_or_else(|| input("make_sphere", "frame"))?;
    made(scx_make::sphere(&frame, Length::from_mm(r), cx))
}

/// `make_torus` (center, major and minor radius): `scx_make::torus` about +Z through the
/// centre, as the pin makes it.
fn torus(p: &Json, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    let (Some(c), Some(r), Some(t)) = (
        point(get(p, "center")),
        num(get(p, "major_radius")),
        num(get(p, "minor_radius")),
    ) else {
        return Err(input("make_torus", "center or radii"));
    };
    let frame = Frame::new(c, Vec3::Z, Vec3::X).ok_or_else(|| input("make_torus", "frame"))?;
    made(scx_make::torus(
        &frame,
        Length::from_mm(r),
        Length::from_mm(t),
        cx,
    ))
}

/// The one operand of `op`.
fn one<'a>(op: &str, inputs: &[Operand<'a>]) -> Result<Operand<'a>, Land> {
    match inputs {
        [o] => Ok(*o),
        _ => Err(input(op, "one operand")),
    }
}

/// A pick of `op`'s, a malformed one landing as `op`'s input.
fn picked<T>(op: &str, r: Result<T, Land>) -> Result<T, Land> {
    r.map_err(|l| match l {
        Land::Input(w) => input(op, &w),
        l => l,
    })
}

/// `body` finished from a draft the call edited, landing the finish's refusal.
fn finished(draft: scx_brep::Draft, cx: &Cx<'_>) -> Result<Ran, Land> {
    draft
        .finish(cx.doc)
        .map(|(body, _)| Ran::made(body))
        .map_err(|u| landed(u.kind(), u.name()))
}

/// `transform` (matrix: the pin's column-major 4x4, SMLib's `SmTransform` layout) of one
/// operand: [`scx_brep::Draft::transform`] by the [`Affine`] read from it as upstream reads it.
/// A projective matrix is input the pin's `SmBrep::Transform` does not take either.
fn transform(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let o = one("transform", inputs)?;
    let rows = get(p, "matrix")
        .as_array()
        .filter(|r| r.len() == 4)
        .ok_or_else(|| input("transform", "matrix"))?;
    let mut m = [[0.0; 4]; 4];
    for (row, j) in m.iter_mut().zip(rows) {
        let v = nums(j)
            .filter(|v| v.len() == 4)
            .ok_or_else(|| input("transform", "matrix"))?;
        row.copy_from_slice(&v);
    }
    let a = Affine::try_from(m).map_err(|_| input("transform", "matrix projective"))?;
    let mut draft = o.body.edit();
    draft
        .transform(&a, cx.doc)
        .map_err(|e| landed(e.kind(), e.name()))?;
    finished(draft, cx)
}

/// `thicken` (thickness, symmetric) of a sheet: `scx_offset::thicken` along the sheet's
/// normal (`Out`), against it for a negative thickness (`In`), or half each way when
/// symmetric (`Both`), the layers' faces extended to meet ([`scx_offset::Join::Extend`]).
fn thicken(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    use scx_offset::Thicken;
    let o = one("thicken", inputs)?;
    let t = num(get(p, "thickness")).ok_or_else(|| input("thicken", "thickness"))?;
    let symmetric = get(p, "symmetric").as_bool().unwrap_or(false);
    let how = if symmetric {
        let half = Length::from_mm(t.abs() / 2.0);
        Thicken::Both {
            out: half,
            inside: half,
        }
    } else if t < 0.0 {
        Thicken::In(Length::from_mm(-t))
    } else {
        Thicken::Out(Length::from_mm(t))
    };
    scx_offset::thicken(o.body, how, scx_offset::Join::Extend, cx)
        .map(|d| Ran {
            body: d.body,
            work: d.report.work,
            warnings: d.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// The choice `past_end` of a face move by its name, [`scx_local::PastEnd::AsBefore`] for a record that has none.
fn past_end(op: &str, p: &Json) -> Result<scx_local::PastEnd, Land> {
    let word = get(p, "past_end");
    if matches!(word, Json::Null) {
        return Ok(scx_local::PastEnd::AsBefore);
    }
    word.as_str()
        .and_then(|code| scx_local::PastEnd::from_code(Some(code)))
        .ok_or_else(|| input(op, "past_end"))
}

/// The choices of a face move by their names, `past_end` and `chamfers`; what a record has no name for is as it was
/// before there was that choice.
fn move_options(op: &str, p: &Json) -> Result<scx_local::MoveOptions, Land> {
    let word = get(p, "chamfers");
    let chamfers = match word.as_str() {
        None if !matches!(word, Json::Null) => None,
        code => scx_local::MovedChamfers::from_code(code),
    };
    Ok(scx_local::MoveOptions::as_saved()
        .past_end(past_end(op, p)?)
        .chamfers(chamfers.ok_or_else(|| input(op, "chamfers"))?))
}

/// `offset_faces` (faces, distance) of one operand: `scx_offset::offset_faces` with every
/// picked face moved `distance` along its outward normal, the faces around extended or
/// trimmed to meet ([`scx_offset::Join::Extend`]). Past the end of a face beside it as `past_end` says.
fn offset_faces(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let o = one("offset_faces", inputs)?;
    let d = num(get(p, "distance")).ok_or_else(|| input("offset_faces", "distance"))?;
    let faces = picked("offset_faces", crate::pick::faces(get(p, "faces"), o, cx))?;
    let asks: Vec<_> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
    let options = move_options("offset_faces", p)?;
    scx_offset::offset_faces_with(o.body, &asks, scx_offset::Join::Extend, options, cx)
        .map(|d| Ran {
            body: d.body,
            work: d.report.work,
            warnings: d.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// `transform_face` (`face`, `translate`, `origin`, `axis`, `angle`) of one operand:
/// [`scx_local::move_faces`] of the picked face by [`scx_local::Motion::TurnThenShift`], the
/// pin's `FaceMotion` (turned `angle` radians about `axis` through `origin`, then moved by
/// `translate`); the other faces meet the moved one again. A zero axis is not well formed,
/// even with no turn (the pin's `FaceMotion::new`). A motion that leaves the face's surface as
/// it was returns the operand as it was (the pin's `Ok(false)`). Past the end of a face beside it as `past_end` says.
fn transform_face(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    use scx_local::Motion;
    let o = one("transform_face", inputs)?;
    let (Some(shift), Some(point), Some(axis), Some(angle)) = (
        vector(get(p, "translate")),
        point(get(p, "origin")),
        vector(get(p, "axis")).and_then(Vec3::normalized),
        num(get(p, "angle")),
    ) else {
        return Err(input("transform_face", "translate, origin, axis or angle"));
    };
    let faces = picked("transform_face", crate::pick::faces(get(p, "face"), o, cx))?;
    let [face] = faces.as_slice() else {
        return Err(input("transform_face", "face: one face"));
    };
    let by = Motion::TurnThenShift {
        point,
        axis,
        angle,
        shift,
    };
    let options = move_options("transform_face", p)?;
    scx_local::move_faces_with(o.body, &[*face], by, options, cx)
        .map(|d| Ran {
            body: d.body,
            work: d.report.work,
            warnings: d.report.warnings,
        })
        .map_err(|e| landed(e.kind(), &format!("transform_face {e}")))
}

/// `draft` (faces, neutral plane, pull, angle) of one operand: `scx_offset::draft_faces`, the
/// faces turned about their trace on the neutral plane, a positive angle turning the outward
/// normal toward the pull (the pin's "leaning in going along pull"), blends following.
fn draft(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let o = one("draft", inputs)?;
    let (Some(origin), Some(normal), Some(pull), Some(angle)) = (
        point(get(p, "neutral_origin")),
        vector(get(p, "neutral_normal")),
        vector(get(p, "pull")).and_then(Vec3::normalized),
        num(get(p, "angle")),
    ) else {
        return Err(input("draft", "neutral plane, pull or angle"));
    };
    let hint = if normal.cross(Vec3::X).length() > 1e-3 * normal.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    let frame = Frame::new(origin, normal, hint).ok_or_else(|| input("draft", "neutral plane"))?;
    let faces = picked("draft", crate::pick::faces(get(p, "faces"), o, cx))?;
    // The pin adds the angle to the lean each face has.
    let angle = scx_local::DraftAngle::FromFace(angle);
    scx_offset::draft_faces(o.body, &faces, &Plane::new(frame), pull, angle, cx)
        .map(|d| Ran {
            body: d.body,
            work: d.report.work,
            warnings: d.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// `merge_faces` (keep: picked edges) of one operand: [`scx_brep::Draft::heal`], the pin's
/// `SmBrep::RemoveTopologicalEdgesAndVertices`: faces on one surface merged across their
/// edges and edges on one curve joined at a vertex nothing else uses, again until neither
/// finds more, the kept edges protected. The shape does not change.
fn merge_faces(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let o = one("merge_faces", inputs)?;
    let sel = get(p, "keep");
    let keep = if get(sel, "picked").as_array().is_some_and(|a| !a.is_empty()) {
        picked("merge_faces", crate::pick::edges(sel, o, cx))?
    } else {
        Vec::new()
    };
    let mut draft = o.body.edit();
    draft
        .heal(&keep.into_iter().collect(), cx.doc)
        .map_err(|_| input("merge_faces", "keep: an edge the body does not hold"))?;
    finished(draft, cx)
}

/// `extend_sheet` (`edge`, `distance`, `how`) of one operand: `scx_local::extend_sheet` of
/// the picked boundary edge, grown `distance` outward across its face, continued as `how`
/// says (`natural`, `tangent`, `curvature` or `ruled`; an analytic surface continues as itself for each but `ruled`),
/// the distance met as `measure` says (`all_along`, also where the call names none, or
/// `at_middle`).
fn extend_sheet(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    use scx_local::{Continuation, Measure};
    let o = one("extend_sheet", inputs)?;
    let edges = picked("extend_sheet", crate::pick::edges(get(p, "edge"), o, cx))?;
    let d = num(get(p, "distance")).ok_or_else(|| input("extend_sheet", "distance"))?;
    let how = match get(p, "how").as_str() {
        Some("natural") => Continuation::Natural,
        Some("tangent") => Continuation::Tangent,
        Some("curvature") => Continuation::Curvature,
        Some("ruled") => Continuation::Ruled,
        _ => return Err(input("extend_sheet", "how")),
    };
    let measure = match get(p, "measure") {
        Json::Null => Measure::AllAlong,
        named => match named.as_str() {
            Some("all_along") => Measure::AllAlong,
            Some("at_middle") => Measure::AtMiddle,
            _ => return Err(input("extend_sheet", "measure")),
        },
    };
    scx_local::extend_sheet(o.body, &edges, Length::from_mm(d), how, measure, cx)
        .map(|done| Ran {
            body: done.body,
            work: done.report.work,
            warnings: done.report.warnings,
        })
        .map_err(|e| landed(e.kind(), &format!("extend_sheet {e}")))
}

/// `untrim_face` (`face`, `holes`, `outer`, `in_place`) of one operand: `scx_local::untrim` of the
/// picked face, every hole taken away (`holes` null: the pin's `Holes::All`) and, with
/// `outer`, its outer loop put back on the surface's natural box. A face of a solid is copied
/// out as a sheet of its own (the pin's `in_place` false); a sheet's face is untrimmed where
/// it is, so a copy out of a sheet of several faces, a solid's face untrimmed in the solid,
/// and holes named by point, are not mapped yet.
fn untrim_face(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    use scx_local::{Holes, Untrim};
    let o = one("untrim_face", inputs)?;
    let faces = picked("untrim_face", crate::pick::faces(get(p, "face"), o, cx))?;
    let [face] = faces.as_slice() else {
        return Err(input("untrim_face", "face: one face"));
    };
    if !get(p, "holes").is_null() {
        return Err(Land::Unsupported("untrim_face holes by point".into()));
    }
    let (Some(outer), Some(in_place)) = (get(p, "outer").as_bool(), get(p, "in_place").as_bool())
    else {
        return Err(input("untrim_face", "outer or in_place"));
    };
    // a solid's face has the solid on one side (the sides of a sheet's face are both outside)
    let solid = o
        .body
        .face(*face)
        .is_some_and(|f| f.record().sides[0] != f.record().sides[1]);
    if !in_place && !solid && o.body.faces().len() > 1 {
        return Err(Land::Unsupported("untrim_face copy out of a sheet".into()));
    }
    if in_place && solid {
        return Err(Land::Unsupported("untrim_face in a solid".into()));
    }
    let what = if outer {
        Untrim::Outer { holes: Holes::All }
    } else {
        Untrim::Holes(Holes::All)
    };
    scx_local::untrim(o.body, *face, what, cx)
        .map(|u| Ran {
            body: u.done.body,
            work: u.done.report.work,
            warnings: u.done.report.warnings,
        })
        .map_err(|e| landed(e.kind(), &format!("untrim_face {e}")))
}

/// `boolean` and `boolean_tagged` (op: union, subtract or intersect) of two operands:
/// `scx_boolean::boolean`. The tags SolidCraft puts on `boolean_tagged`'s operands name its
/// faces' features; scx's result keeps its own face history, so the op is the Boolean alone.
/// As the pin's ops Boolean, each operand's edges lying within a vertex accuracy of the other
/// are squeezed first, the second operand against the first and then the first against it
/// (`scx_repair::squeezed_into`, PF1853: the caller's call, not the Boolean's). Before that,
/// as the pin's `tightened_to_finer`, each operand's accuracies stated by a file past what the
/// other's features need are narrowed to what its geometry needs (`scx_repair::narrowed`,
/// PF2284).
fn boolean(op: &str, p: &Json, inputs: &[&Brep], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let kind = match get(p, "op").as_str() {
        Some("union") => BooleanOp::Union,
        Some("subtract") => BooleanOp::Subtract,
        Some("intersect") => BooleanOp::Intersect,
        _ => return Err(input(op, "op")),
    };
    let [a, b] = inputs else {
        return Err(input(op, "two operands"));
    };
    let (a, b) = (narrowed(a, b, cx)?, narrowed(b, a, cx)?);
    let b = squeezed(&b, &a, cx)?;
    let a = squeezed(&a, &b, cx)?;
    booleaned(scx_boolean::boolean(&a, &b, kind, cx))
}

/// `body` with its accuracies stated by a file past what `other` needs narrowed to what its
/// geometry needs (PF2284); unchanged when it has none.
fn narrowed(body: &Brep, other: &Brep, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    scx_repair::narrowed(body, other, cx)
        .map(|d| d.body)
        .map_err(|e| landed(e.kind(), &format!("narrow {}", e.name())))
}

/// `body` with its edges inside `other`'s vertex accuracies squeezed (PF1853); unchanged when
/// none is.
fn squeezed(body: &Brep, other: &Brep, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    scx_repair::squeezed_into(body, other, cx)
        .map(|d| d.body)
        .map_err(|e| landed(e.kind(), &format!("squeeze {}", e.name())))
}

/// `union_all` of every operand: `scx_boolean::boolean_all` union.
fn union_all(inputs: &[&Brep], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let [first, rest @ ..] = inputs else {
        return Err(input("union_all", "operands"));
    };
    booleaned(scx_boolean::boolean_all(first, rest, BooleanOp::Union, cx))
}

/// `blend_dropping`, `blend_setback`, `chamfer_sides`, `fillet_variable` and
/// `fillet_two_distances` on one operand: `scx_blend::blend_with` of the asks [`crate::blend::asks`] reads from the call.
/// `blend_setback_open` is the same blend with its set-back corners left open
/// (`scx_blend::blend_open`, the pin's `Corners::Open`): the sheet, its holes the app's to fill
/// (row PF1674).
fn blend(op: &str, p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let [o] = inputs else {
        return Err(input(op, "one operand"));
    };
    let (asks, opts) = crate::blend::asks(op, p, *o, cx)?;
    if op == "blend_setback_open" {
        return scx_blend::blend_open(o.body, &asks, &opts, cx)
            .map(|b| Ran {
                body: b.done.body,
                work: b.done.report.work,
                warnings: b.done.report.warnings,
            })
            .map_err(|e| match e {
                scx_blend::OpenError::Blend(e) => landed(e.kind(), e.name()),
                scx_blend::OpenError::NotADisc { .. } => {
                    landed(e.kind(), "blend_open_corner_not_a_disc")
                }
                e => landed(e.kind(), &format!("blend_open {e:?}")),
            });
    }
    scx_blend::blend_with(o.body, &asks, &opts, cx)
        .map(|b| Ran {
            body: b.done.body,
            work: b.done.report.work,
            warnings: b.done.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// `stitch`: [`scx_stitch::sew_within`] the call's `tolerance`, closed where the joins close
/// it ([`scx_stitch::Want::Closed`]: the pin orients a closed result, and leaves a sheet open).
fn stitch(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let [o] = inputs else {
        return Err(input("stitch", "one operand"));
    };
    let t = num(get(p, "tolerance")).ok_or_else(|| input("stitch", "tolerance"))?;
    scx_stitch::sew_within(o.body, Length::from_mm(t), scx_stitch::Want::Closed, cx)
        .map(|s| Ran {
            body: s.done.body,
            work: s.done.report.work,
            warnings: s.done.report.warnings,
        })
        .map_err(|e| landed(e.kind(), e.name()))
}

/// `shell` (`open_faces`, `thickness`) of one operand: `scx_offset::shell` with the picked faces
/// open, the wall inside for a negative thickness, its faces' offsets extended to meet
/// ([`scx_offset::Join::Extend`], the pin's natural join).
fn shell(p: &Json, inputs: &[Operand<'_>], cx: &mut Cx<'_>) -> Result<Ran, Land> {
    let [o] = inputs else {
        return Err(input("shell", "one operand"));
    };
    let t = num(get(p, "thickness")).ok_or_else(|| input("shell", "thickness"))?;
    let sel = get(p, "open_faces");
    let open = if get(sel, "picked").as_array().is_some_and(|a| !a.is_empty()) {
        crate::pick::faces(sel, *o, cx).map_err(|l| match l {
            Land::Input(w) => input("shell", &w),
            l => l,
        })?
    } else {
        Vec::new()
    };
    scx_offset::shell(
        o.body,
        &open,
        Length::from_mm(t),
        scx_offset::Join::Extend,
        cx,
    )
    .map(|d| Ran {
        body: d.body,
        work: d.report.work,
        warnings: d.report.warnings,
    })
    .map_err(|e| landed(e.kind(), e.name()))
}

/// `loft` (sections, degree, cap), the pin's two routes (its skin primitive's
/// `has_nonplanar_wire`): with every section a closed loop in a plane and capped,
/// `scx_make::loft::loft_piecewise` through them (the pin's skin of each piece on its own
/// parameter, PF5353), free at both ends, its skin of degree one less than
/// the sections' count, at most cubic (a traced degree other than that is not mapped yet);
/// with a section in no plane, the sections given curve by curve,
/// `scx_make::loft::loft_capped` at the traced degree (its end sections must lie in planes,
/// as the pin's caps need); uncapped, `scx_make::loft::loft_sheet` through them.
fn loft(p: &Json, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    let sections = get(p, "sections")
        .as_array()
        .ok_or_else(|| input("loft", "sections"))?;
    let cap = get(p, "cap").as_bool() != Some(false);
    let degree = get(p, "degree")
        .as_u64()
        .and_then(|d| usize::try_from(d).ok())
        .ok_or_else(|| input("loft", "degree"))?;
    let zone = cx.doc.resolution().zone().mm();
    let planes: Option<Vec<Frame>> = sections.iter().map(|s| section_plane(s, zone)).collect();
    // a section of several loops (holes) goes curve by curve, as the pin's faces with holes
    let looped = sections
        .iter()
        .map(|s| crate::space::sides(s).map(|v| crate::space::loops(v, zone)))
        .collect::<Result<Vec<_>, _>>();
    let one_loop = looped
        .as_ref()
        .map_or(true, |l| l.iter().all(|loops| loops.len() == 1));
    // sections of as many curves each are the pin's skin, curve i with curve i, whatever their
    // planes (SolidCraft #2570, #3111)
    let paired = sections
        .iter()
        .map(|s| s.as_array().map(<[_]>::len))
        .collect::<Option<Vec<_>>>()
        .is_some_and(|n| n.windows(2).all(|w| w.first() == w.last()));
    // other planar one-loop sections whose pieces the plane loft takes go to it; others
    // (sections in no plane, holes, NURBS pieces it does not take) curve by curve, the pin's
    // wire route
    let planar = match planes {
        Some(planes) if cap && one_loop && !paired => {
            if degree != sections.len().saturating_sub(1).min(3) {
                return Err(Land::Unsupported("loft degree".into()));
            }
            let mut out = Vec::new();
            for (s, frame) in sections.iter().zip(planes) {
                match placed(s, &frame, zone) {
                    // a NURBS of more than one span, or a kind past a cubic, goes the wire
                    // route, as before NURBS pieces were placed by their spans
                    Ok(p)
                        if p.joints.is_empty()
                            && p.segments.iter().all(|g| {
                                matches!(
                                    g.kind(),
                                    SegmentKind::Line
                                        | SegmentKind::Arc
                                        | SegmentKind::Circle
                                        | SegmentKind::Cubic
                                )
                            }) =>
                    {
                        out.push(scx_make::loft::Section::new(frame, p.segments));
                    }
                    // (a NURBS `nurbs_segments` refuses, too)
                    Ok(_) | Err(Land::Unsupported(_) | Land::Refused(_)) => break,
                    Err(e) => return Err(e),
                }
            }
            (out.len() == sections.len()).then_some(out)
        }
        _ => None,
    };
    if let Some(out) = planar {
        return made(scx_make::loft::loft_piecewise(
            &out,
            scx_make::loft::LoftRules::as_saved(),
            cx,
        ));
    }
    let loops = looped?;
    if !one_loop {
        // sections with holes: each loop lofted through its own curves, the ends capped by
        // faces bounded by all their loops (the pin's skin through faces)
        if !cap {
            return Err(Land::Unsupported("loft open with holes".into()));
        }
        return made(scx_make::loft::loft_capped_loops(
            &loops,
            degree,
            scx_make::loft::LoftRules::as_saved(),
            cx,
        ));
    }
    let sides: Vec<_> = loops.into_iter().flatten().collect();
    if cap {
        made(scx_make::loft::loft_capped(
            &sides,
            degree,
            scx_make::loft::LoftRules::as_saved(),
            cx,
        ))
    } else {
        let free = [scx_make::loft::Leave::default(); 2];
        made(scx_make::loft::loft_sheet(&sides, degree, free, cx))
    }
}

/// `sweep_stations` (profile, stations, ends): `scx_make::loft::sweep_stations`, the profile's
/// curves in space placed by each station's affine map (`m`, the images of the axes, and `t`,
/// the image of the origin), ended open, capped or joined.
fn sweep_stations(p: &Json, cx: &mut Cx<'_>) -> Result<Brep, Land> {
    let profile = crate::space::sides(get(p, "profile"))?;
    let stations = get(p, "stations")
        .as_array()
        .ok_or_else(|| input("sweep_stations", "stations"))?
        .iter()
        .map(|s| {
            let m = get(s, "m").as_array()?;
            let [x, y, z] = m else {
                return None;
            };
            Some(Affine::from_axes(
                vector(x)?,
                vector(y)?,
                vector(z)?,
                point(get(s, "t"))?,
            ))
        })
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| input("sweep_stations", "stations"))?;
    let ends = match get(p, "ends").as_str() {
        Some("open") => scx_make::loft::StationEnds::Open,
        Some("capped") => scx_make::loft::StationEnds::Capped,
        Some("joined") => scx_make::loft::StationEnds::Joined,
        _ => return Err(input("sweep_stations", "ends")),
    };
    made(scx_make::loft::sweep_stations(
        &profile, &stations, ends, cx,
    ))
}

/// The plane `section` lies in, within `zone`: through its points ([`plane_of`]), or where
/// they fix none (a whole circle: its centre and its one end), its first arc's; every point
/// within `zone` of it and every arc about its normal. `None` for a section in no plane.
fn section_plane(section: &Json, zone: f64) -> Option<Frame> {
    let arcs: Vec<&Json> = section
        .as_array()?
        .iter()
        .filter_map(|piece| field(piece, "arc"))
        .collect();
    let pts = points(section);
    let frame = plane_of(&pts).or_else(|| {
        let a = arcs.first()?;
        Frame::new(
            point(get(a, "center"))?,
            vector(get(a, "axis"))?,
            vector(get(a, "reference"))?,
        )
    })?;
    let z = frame.z().as_vec();
    let on = pts
        .iter()
        .all(|&q| (q - frame.origin()).dot(z).abs() <= zone);
    let about = arcs.iter().all(|a| {
        vector(get(a, "axis"))
            .and_then(Vec3::normalized)
            .is_some_and(|v| v.as_vec().dot(z).abs() >= 1.0 - 1e-9)
    });
    (on && about).then_some(frame)
}

/// A frame in the plane through `pts` (Newell's normal about their mean), its x towards the
/// first point; `None` for fewer than three points or points on one line.
fn plane_of(pts: &[Point3]) -> Option<Frame> {
    let first = *pts.first()?;
    let k = pts.len() as f64;
    let sum = pts
        .iter()
        .fold([0.0; 3], |a, p| [a[0] + p.x, a[1] + p.y, a[2] + p.z]);
    let c = Point3::new(sum[0] / k, sum[1] / k, sum[2] / k);
    let mut n = Vec3::new(0.0, 0.0, 0.0);
    for (a, b) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        n += (*a - c).cross(*b - c);
    }
    let x = pts
        .iter()
        .map(|p| *p - c)
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .unwrap_or(first - c);
    Frame::new(c, n, x)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Removal, WarningKind};

    /// The 5 mm cube at `x` along x.
    fn cube(x: f64, doc: Document) -> Brep {
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [Length::from_mm(5.0); 3];
        scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// Two regions' bodies a hair apart: the union joining them closes the gap, and the
    /// maker's result says so (row `PF4223`: `joined` kept only the union's body). The
    /// bodies are made here: the profile finder already joins regions drawn within the
    /// resolution of each other, so an extrude of two squares a hair apart is one region.
    #[test]
    fn joined_bodies_a_hair_apart_warn_the_gap_closed() {
        let doc = Document::default();
        for g in [1e-6, 5e-6] {
            let bodies = vec![cube(0.0, doc), cube(5.0 + g, doc)];
            let ran = joined(bodies, &mut PlainCx::new().cx(&doc)).unwrap();
            assert!(
                ran.warnings.iter().any(|w| matches!(
                    w.kind,
                    WarningKind::FeatureRemoved {
                        how: Removal::Closed
                    }
                )),
                "gap {g}: {:?}",
                ran.warnings
            );
            assert!(!ran.body.removed().is_empty(), "gap {g}: no record");
            assert_eq!(ran.work, 0, "a maker reports no work");
        }
    }
}
