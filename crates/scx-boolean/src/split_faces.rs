// Written for solidcorex. Apache-2.0.
//! [`split_faces`]: several faces of a body cut by several tools in one pass (`BO15b`; 75
//! §2.6, §7; the pin's `split_faces`, `O/split.rs:282`).
//!
//! The pin cuts with one tool at a time, and each tool cuts every piece the earlier ones
//! left: tool `k` is intersected with the pieces of tools `0..k`, and each cut is a merge
//! of curves on one face. Here every tool meets the asked faces as they are, and the
//! faces are written once:
//!
//! 1. **Each tool's sections.** Stages 1 to 4 of the body against the tool, over the face
//!    pairs whose body face is asked: the curves where the tool crosses each asked face,
//!    cut where they meet the face's boundary or the tool's. A plane is section's block
//!    ([`section`](crate::section)), so only its face on the plane meets the body; a
//!    cylinder, cone, sphere or ring torus is one face of its own surface cut down to reach past
//!    the body (the `quadric` module); a NURBS or procedural surface is one face over its own
//!    domain (the `iso_tool` module), and so is a horn torus (its exact image, the pole inside
//!    the face), so a cut of it may stop short; a sheet is itself. A surface tool's own seam can fall in a plane of
//!    the body, where stage 4 keeps it as an edge lying in the face and not as a crossing: it is
//!    a cut there too.
//! 2. **Where tools cross.** Two tools' sections on one face are cut where they cross.
//!    Where one section came from a plane, the crossings are closed forms: the other's
//!    signed distance from that plane is affine along a line and `c + p cos s + q sin s`
//!    along a circle or an ellipse, so its roots are exact on any face, each kept if it
//!    lies on the plane's section. Otherwise, on a planar face, lines and circles are
//!    crossed by `scx_planar::crossings`, so each crossing is certified. Off a plane, two
//!    circles or two lines are decided first from their curves: one circle or one line is a
//!    shared stretch (arcs of it that only meet end to end meet at their ends), and two
//!    circles that touch meet at the touch, each tangent to the line where their planes meet.
//!    Two circles touching on a planar face meet at their touch, a closed form, and stage 5
//!    orders the tangent pairs there by curvature (PF1453). Any other pair (on a curved,
//!    NURBS or procedural face, or a curve other than a line or a circle) is met in space,
//!    as the pin's `merge_curves_on_surface` classifies a curve against the face's others
//!    with its general curve-curve intersection (`global_curve_intersect`): by
//!    [`Curve::meetings`] within the coincidence, whatever the face's seams and poles. A
//!    stretch the meetings prove both cuts keep along is a shared stretch; points they prove
//!    to be all (each place one crossing, one run, or a conic's touch, `Curve::one_touch`)
//!    are the meets; points found and not proved (two NURBS sections touching) are the pin's
//!    answer, used owing `Owed::SplitMeetingsUnproved`; an overlap not proved along is not
//!    answered ([`SplitUnsupported::Crossing`]). Sections that are one stretch (the same
//!    ends, and points along each on the other) are one cut, made by every tool on it;
//!    sections that share only part of a stretch are each parted where the other ends
//!    inside it, and the pieces on the shared stretch are one cut (PF2456), however many
//!    tools are stacked on it (PF2809), as the pin's
//!    merge classifies a later curve's stretch onto the edge an earlier one made. A shared
//!    stretch not answered so (a whole closed cut, or no end of either inside the other)
//!    is refused ([`SplitRefusal::ToolsOverlap`]).
//! 3. **What cuts nothing.** A section with an end inside the face that no other section
//!    reaches (a tool that stops short) cuts nothing off and is dropped, until none is left.
//!    When nothing is split and one was dropped, the call is refused
//!    ([`SplitRefusal::ToolStopsShort`]), as the pin refuses it.
//! 4. **One imprint.** The sections left go to stage 5 together, as
//!    [`imprint_curves`](crate::imprint_curves) hands it curves on a face: each face's edges
//!    cut where a section meets them, each section a new edge, each face traced into the
//!    regions its sections bound. The tools' faces are not in the result, and nothing is
//!    classified: the body's material and outward sense are as they were.
//! 5. **Lineage.** Each cut's edge is a part of its face (stage 5's `Origin::Face`) and is
//!    made by each tool on it: `Origin::Operand(i + 1, Face(g))` for tool `i`'s face `g`,
//!    as stage 5 names an operand's face for a boolean's section. A new vertex a cut ends
//!    at names the same, so a crossing names both tools.
//!
//! So each tool is intersected with the asked faces once, never with another tool's
//! pieces, and the body is edited once.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Draft, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_curve::circle_gap::{conic_terms, distance_range};
use scx_curve::{Curve, Curve2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Atom, CrossError, Which, crossings};
use scx_ssi::analytic::Contact;
use scx_surface::{Surface, SurfaceKind};

use crate::boolean::{Interference, NoItems, interfere_pairs, same_document};
use crate::contact::{On, Touched};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, Section, Stated, face_face};
use crate::geom::{Operands, Side, face_foot};
use crate::given::Given;
use crate::imprint::{draft_defect, imprint as stage5};
use crate::imprint_curves::{place, segment, touch};
use crate::imprint_op::finish_target;
use crate::pairs::face_pairs;
use crate::points::Point;
use crate::section;
use crate::split::{SplitRefusal, SplitUnsupported, Tool};
use crate::{iso_tool, quadric};

/// A closed conic's span is a whole turn when this long.
const FULL_TURN: f64 = core::f64::consts::TAU - 1e-9;

const fn refused(cause: SplitRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Split(cause))
}

const fn unsupported(cause: SplitUnsupported) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Split(cause))
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A tool as a body to meet: section's block for a plane, a cylinder's, cone's or sphere's
/// sheet (the `quadric` module), the sheet itself.
enum Held<'a> {
    Made(Brep),
    Sheet(&'a Brep),
}

impl Held<'_> {
    const fn get(&self) -> &Brep {
        match self {
            Held::Made(b) => b,
            Held::Sheet(b) => b,
        }
    }
}

/// A section of one tool on one asked face, its ends in the merged points of all tools.
#[derive(Debug, Clone)]
struct Cut {
    tool: usize,
    face: FaceId,
    /// The tool's face it lies on.
    tool_face: FaceId,
    /// Other tools' cuts on the same stretch, merged into this one: each tool and its face.
    also: Vec<(usize, FaceId)>,
    curve: Curve,
    t: Extent1d,
    contact: Contact,
    ends: Option<[usize; 2]>,
    /// The section's traced pcurve on the face's surface, its certificate's statement, its
    /// sampled record and its distance from a closed form ([`Section`]'s), carried to stage 5
    /// so a traced cut's edge records what its section did; `None` and zero for a closed
    /// form's curve and a tool's own edge.
    pcurve: Option<Curve2>,
    /// The pcurve's gap where a closed form gave it ([`Section`]'s `gaps`).
    gap: Option<Length>,
    stated: Option<Stated>,
    sampled: Option<Arc<Recorded>>,
    near: Length,
}

/// `faces` of `body` cut where `tools` cross them, in one pass, built in `body.edit()`.
///
/// Each asked face is cut by every tool at once: where a tool crosses the face, a new
/// edge; where two tools' cuts cross on the face, a vertex they share; the face's edges
/// cut where a tool's cut meets them (so a neighbouring face gains a vertex there). The
/// pieces of each asked face are in [`Done::changes`] (`faces.split_of`), and the body's
/// material and outward sense are unchanged. Faces not asked are cut only at the vertices
/// their edges gain. A tool's cut that ends inside a face, meeting no other cut there,
/// cuts nothing off and is not written. When no tool crosses an asked face, the body is
/// returned as it was, `changes` empty.
///
/// Each new edge a tool made, and each new vertex where its cut ends, has
/// `Origin::Operand(Operand::from_raw(i + 1), Entity::Face(g))` among its origins in
/// [`Done::changes`] for tool `i`: `g` is the sheet's face the cut lies on, or for a plane
/// the face on the plane of the block it is met as (as [`section`](crate::section)'s
/// lineage names it). Tools whose cuts of a face are one stretch make one edge, and it
/// names each of them; cuts that share part of a stretch are parted at its ends, and the
/// shared piece is one edge naming both (PF2456).
///
/// A [`Tool::Sheet`]'s `facing` names sides for [`split`](crate::split) and is not read
/// here.
///
/// # Errors
///
/// - [`SplitRefusal`] (as [`BooleanRefusal::Split`]): no face or no tool; a face that is
///   not the body's, or asked twice; a tool sheet that is not a sheet; two tools whose
///   cuts share part of a stretch of a face that is not a piece of each between their ends
///   (a whole closed cut); and [`SplitRefusal::ToolStopsShort`] when no face is
///   split but a tool ends inside a face (the first such tool, then face). Two tools whose
///   cuts are the same stretch are not refused: they make one edge.
/// - [`SplitUnsupported`] (as [`BooleanUnsupported::Split`]): a NURBS, procedural or horn
///   torus surface whose sheet is not written ([`SplitUnsupported::Surface`]), or two tools'
///   cuts whose crossing on a face is not answered ([`SplitUnsupported::Crossing`]: a shared
///   stretch not proved).
/// - [`BooleanRefusal::OtherDocument`]: the body (operand 0) or tool `i`'s sheet (operand
///   `i + 1`) finished under another resolution.
/// - As [`imprint`](crate::imprint) otherwise, an error of tool `i`'s stages naming it as
///   operand `i + 1`.
pub fn split_faces(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'_>],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    same_document(body, Operand::from_raw(0), cx)?;
    if faces.is_empty() {
        return Err(refused(SplitRefusal::NoFaces));
    }
    if tools.is_empty() {
        return Err(refused(SplitRefusal::NoTools));
    }
    let mut asked = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(refused(SplitRefusal::NotBodyFace(f)));
        }
        if !asked.insert(f) {
            return Err(refused(SplitRefusal::FaceTwice(f)));
        }
    }
    let doc = *cx.doc;
    let held = held(body, tools, cx)?;
    let mut budget = cx.budget();
    let coin = Operands { a: body, b: body }.coincidence(None, None);
    // 1. Each tool's sections on the asked faces, their ends merged across tools.
    let mut points: Vec<Point> = Vec::new();
    let mut cuts: Vec<Cut> = Vec::new();
    for (i, h) in held.iter().enumerate() {
        let Some(h) = h else { continue };
        let at = |e: BooleanError| e.at_step(operand(i));
        let ops = Operands {
            a: body,
            b: h.get(),
        };
        let mut pairs = face_pairs(ops, cx.stop).map_err(at)?;
        pairs.retain(|(fa, _)| asked.contains(fa));
        if pairs.is_empty() {
            continue;
        }
        let mut found =
            interfere_pairs(ops, pairs, &Given::NONE, &mut budget, cx.stop).map_err(at)?;
        let ff = face_face(ops, &mut found, &mut budget, cx.stop).map_err(at)?;
        let mut mapped: BTreeMap<usize, usize> = BTreeMap::new();
        for s in ff.sections {
            let [face, tool_face] = s.faces;
            if !asked.contains(&face) {
                continue;
            }
            let ends = match s.ends {
                Some(ends) => {
                    let mut out = [0; 2];
                    for (o, e) in out.iter_mut().zip(ends) {
                        *o = if let Some(&k) = mapped.get(&e) {
                            k
                        } else {
                            let p = found.points.get(e).ok_or_else(defect)?;
                            let k = merged(&mut points, p, coin);
                            mapped.insert(e, k);
                            k
                        };
                    }
                    Some(out)
                }
                None => None,
            };
            let [pcurve, _] = s.pcurves;
            let [gap, _] = s.gaps;
            cuts.push(Cut {
                tool: i,
                face,
                tool_face,
                also: Vec::new(),
                curve: s.curve,
                t: s.t,
                contact: s.contact,
                ends,
                pcurve,
                gap,
                stated: s.stated,
                sampled: s.sampled,
                near: s.near,
            });
        }
        // A surface tool's own edge lying in an asked face is a cut there too: a seam
        // ruling that falls in a plane of the body (a plane through the axis, or tangent to
        // it) is not a crossing of the two surfaces, so stage 4 keeps it as a lying edge.
        if matches!(tools.get(i), Some(Tool::Surface(_))) {
            let tool_face = h
                .get()
                .faces()
                .next()
                .map(scx_brep::Face::id)
                .ok_or_else(defect)?;
            for l in &ff.lying {
                if l.side != Side::B || l.along.is_some() || !asked.contains(&l.face) {
                    continue;
                }
                let EdgeShape::Curve { curve, .. } =
                    h.get().edge(l.edge).ok_or_else(defect)?.shape()
                else {
                    continue;
                };
                let mut ends = [0; 2];
                for (o, e) in ends.iter_mut().zip(l.ends) {
                    *o = if let Some(&k) = mapped.get(&e) {
                        k
                    } else {
                        let p = found.points.get(e).ok_or_else(defect)?;
                        let k = merged(&mut points, p, coin);
                        mapped.insert(e, k);
                        k
                    };
                }
                cuts.push(Cut {
                    tool: i,
                    face: l.face,
                    tool_face,
                    also: Vec::new(),
                    curve: curve.clone(),
                    t: l.t,
                    contact: Contact::Transversal,
                    ends: Some(ends),
                    pcurve: None,
                    gap: None,
                    stated: None,
                    sampled: None,
                    near: Length::ZERO,
                });
            }
        }
    }
    // 2. Where two tools' sections cross on a face.
    let (cuts, owed) = crossed(body, &held, cuts, &mut points, coin, &mut budget, cx)?;
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    // 3. What cuts nothing.
    let (cuts, short) = pruned(cuts, &points, &mut budget, cx.stop)?;
    if cuts.is_empty() {
        if let Some((tool, face)) = short {
            return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
        }
        let (out, changes) = body.edit().finish(cx.doc).map_err(|_| defect())?;
        return Ok(Done::new(out, changes, Report::empty(budget.used())));
    }
    // 4. One imprint of every section left, over the points they use.
    let (points, cuts) = compact(points, cuts);
    let empty = Draft::new()
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Draft))?
        .0;
    let ops = Operands { a: body, b: &empty };
    let found = Interference {
        pairs: Vec::new(),
        points,
        spans: Vec::new(),
        touched: Touched::default(),
        feet: BTreeSet::new(),
        ranged: BTreeSet::new(),
        readings: crate::reading::Readings::default(),
        tangent: Vec::new(),
        pinch: None,
    };
    let ff = FaceFace {
        sections: cuts
            .iter()
            .map(|c| Section {
                faces: [c.face, c.face],
                curve: c.curve.clone(),
                t: c.t,
                contact: c.contact,
                ends: c.ends,
                pcurves: [c.pcurve.clone(), None],
                sampled: c.sampled.clone(),
                stated: c.stated,
                gaps: [c.gap, None],
                near: c.near,
            })
            .collect(),
        ..FaceFace::default()
    };
    let mut m = stage5(
        ops,
        &found,
        &ff,
        doc,
        cx.settings.proofs,
        &mut budget,
        cx.stop,
    )?;
    // 5. Lineage: each cut's edge, and each new vertex it ends at, from its tools' faces.
    if m.sections.len() != cuts.len() {
        return Err(defect());
    }
    for (c, &e) in cuts.iter().zip(&m.sections) {
        for (tool, face) in core::iter::once((c.tool, c.tool_face)).chain(c.also.iter().copied()) {
            let from = Origin::Operand(operand(tool), Entity::Face(face));
            m.draft.derive(e, from).map_err(draft_defect)?;
            for k in c.ends.into_iter().flatten() {
                let v = *m.points.get(k).ok_or_else(defect)?;
                if body.vertex(v).is_none() {
                    m.draft.derive(v, from).map_err(draft_defect)?;
                }
            }
        }
    }
    let any_split = faces
        .iter()
        .any(|f| m.pieces.get(&(Side::A, *f)).is_some_and(|p| p.len() > 1));
    if !any_split && let Some((tool, face)) = short {
        return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
    }
    finish_target(m, cx, &budget)
}

fn operand(tool: usize) -> Operand {
    Operand::from_raw(u32::try_from(tool + 1).unwrap_or(u32::MAX))
}

/// Each tool as a body to meet, `None` for a plane that misses the body.
fn held<'a>(
    body: &Brep,
    tools: &[Tool<'a>],
    cx: &mut Cx<'_>,
) -> Result<Vec<Option<Held<'a>>>, BooleanError> {
    let mut out = Vec::with_capacity(tools.len());
    for (i, t) in tools.iter().enumerate() {
        out.push(match *t {
            Tool::Surface(Surface::Plane(plane)) => {
                section::tool(body, plane, *cx.doc)?.map(Held::Made)
            }
            Tool::Surface(by) if quadric::takes(by) => {
                quadric::sheet(body, by, *cx.doc)?.map(Held::Made)
            }
            Tool::Surface(by) if iso_tool::takes(by) => {
                let made = iso_tool::sheet(by, *cx.doc)?;
                // A fitted procedural tool's cuts lie within its net's bound of it (PF1455).
                if let Some(owed) = iso_tool::owed(by) {
                    cx.scratch.owe(owed, None);
                }
                made.map(|(sheet, _)| Held::Made(sheet))
            }
            Tool::Surface(other) => {
                return Err(unsupported(SplitUnsupported::Surface(SurfaceKind::of(
                    other,
                ))));
            }
            Tool::Sheet { sheet, .. } => {
                same_document(sheet, operand(i), cx)?;
                if sheet.faces().len() == 0 || sheet.regions().any(scx_brep::Region::is_solid) {
                    return Err(refused(SplitRefusal::NotSheet));
                }
                Some(Held::Sheet(sheet))
            }
        });
    }
    Ok(out)
}

/// The index of `p` among `points`: the one within `coin` of it, else `p` added. Only
/// the body's side of `p` is kept: the tools are not in the imprint.
fn merged(points: &mut Vec<Point>, p: &Point, coin: f64) -> usize {
    if let Some(k) = points.iter().position(|q| q.at.distance(p.at) <= coin) {
        return k;
    }
    let mut p = p.clone();
    p.on[1].clear();
    if matches!(p.anchor, Some((Side::B, _))) {
        p.anchor = None;
    }
    points.push(p);
    points.len() - 1
}

/// Where `curve` over `t` meets the plane through `o` with unit normal `n`, in closed
/// form: the parameters (a line's root of its affine distance; a conic's roots of
/// `c + p cos s + q sin s = 0`, `s = atan2(q, p) +- acos(-c / hypot(p, q))`).
/// `Meet::Along` when the curve lies in the plane; `None` for a kind with no closed form.
/// A NURBS section is taken by [`spline_roots`].
fn plane_roots(curve: &Curve, t: Extent1d, o: Point3, n: Vec3, coin: f64) -> Option<Meet<f64>> {
    if let Curve::Nurbs(spline) = curve {
        return spline_roots(curve, spline.points(), t, o, n, coin);
    }
    let (lo, hi) = distance_range(curve, t, o, n)?;
    if lo >= -coin && hi <= coin {
        return Some(Meet::Along);
    }
    let mut out = Vec::new();
    if lo > coin || hi < -coin {
        return Some(Meet::At(out));
    }
    if let Curve::Line(_) = curve {
        let lin = |p: Point3| (p - o).dot(n);
        let (a, b) = (lin(curve.point(t.min())), lin(curve.point(t.max())));
        if a != b {
            let f = (a / (a - b)).clamp(0.0, 1.0);
            out.push(t.min() + (t.max() - t.min()) * f);
        }
        return Some(Meet::At(out));
    }
    let (c, p, q) = conic_terms(curve, o, n)?;
    let r = scx_num::fmath::hypot(p, q);
    if r > 0.0 {
        let s0 = scx_num::fmath::atan2(q, p);
        let w = scx_num::fmath::acos((-c / r).clamp(-1.0, 1.0));
        for s in [s0 + w, s0 - w] {
            let s = t.min() + (s - t.min()).rem_euclid(core::f64::consts::TAU);
            if s <= t.max() && out.iter().all(|&u: &f64| (u - s).abs() > f64::EPSILON) {
                out.push(s);
            }
        }
    }
    Some(Meet::At(out))
}

/// Where a NURBS `curve` (control points `points`) over `t` meets the plane through `o`
/// with unit normal `n`: `Meet::Along` where every control point is within `coin` of the
/// plane (the curve lies in its hull, its weights positive); otherwise the ends within
/// `coin`, and, where [`Curve::plane_crossings`] proves one crossing between ends on
/// opposite sides, that root, found by halving the sign change. `None` where the count is
/// not proved (more than one crossing, or none proved), as for a kind with no closed form.
fn spline_roots(
    curve: &Curve,
    points: &[[f64; 3]],
    t: Extent1d,
    o: Point3,
    n: Vec3,
    coin: f64,
) -> Option<Meet<f64>> {
    let off = |p: Point3| (p - o).dot(n);
    if points
        .iter()
        .all(|&[x, y, z]| off(Point3::new(x, y, z)).abs() <= coin)
    {
        return Some(Meet::Along);
    }
    let (a, b) = (t.min(), t.max());
    let (da, db) = (off(curve.point(a)), off(curve.point(b)));
    let mut out: Vec<f64> = [(a, da), (b, db)]
        .iter()
        .filter(|(_, d)| d.abs() <= coin)
        .map(|&(s, _)| s)
        .collect();
    match curve.plane_crossings(t, o, n)? {
        0 => {}
        1 if out.is_empty() && da.signum() != db.signum() => {
            let (mut lo, mut hi) = (a, b);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid <= lo || mid >= hi {
                    break;
                }
                if off(curve.point(mid)).signum() == da.signum() {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(0.5 * (lo + hi));
        }
        1 if !out.is_empty() => {}
        _ => return None,
    }
    Some(Meet::At(out))
}

/// The plane of the tool face `c` came from, as its origin and unit normal.
fn tool_plane(held: &[Option<Held<'_>>], c: &Cut) -> Option<(Point3, Vec3)> {
    let Some(Some(h)) = held.get(c.tool) else {
        return None;
    };
    let face = h.get().face(c.tool_face)?;
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let f = plane.frame();
    Some((f.origin(), f.z().as_vec()))
}

/// Whether `p` lies on the cut `d`, its ends included.
fn on_cut(
    d: &Cut,
    p: Point3,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let u = param(d, p, budget, stop)?.clamp(d.t.min(), d.t.max());
    Ok([u, d.t.min(), d.t.max()]
        .iter()
        .any(|&s| d.curve.point(s).distance(p) <= coin))
}

/// Where a cut meets a plane or another cut.
enum Meet<T> {
    /// At these.
    At(Vec<T>),
    /// Along a stretch: the cut lies in the plane, or the cuts overlap.
    Along,
    /// The cuts overlap along stretches that end at these, found with the stretches (and
    /// any points they meet at besides).
    AlongTo(Vec<T>),
}

/// What the closed form says of where `c` and `d` cross: the points (each on both), from
/// one cut's curve against the other's tool plane, or `Meet::Along` when they share a
/// stretch; `None` when neither pairing has a closed form.
fn closed(
    held: &[Option<Held<'_>>],
    c: &Cut,
    d: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meet<Point3>>, BooleanError> {
    for (x, y) in [(c, d), (d, c)] {
        let Some((o, n)) = tool_plane(held, y) else {
            continue;
        };
        let Some(roots) = plane_roots(&x.curve, x.t, o, n, coin) else {
            continue;
        };
        let Meet::At(roots) = roots else {
            // x lies in y's plane, so both are pieces of the face's section by that plane:
            // they overlap where they share more than an end (PF2809: a cut inside the other
            // from a shared end has its middle off the other's when it is the shorter); else
            // they do not meet.
            return Ok(Some(if pieces_overlap(c, d, coin, budget, stop)? {
                Meet::Along
            } else {
                Meet::At(Vec::new())
            }));
        };
        let mut at = Vec::with_capacity(roots.len());
        for s in roots {
            let p = x.curve.point(s);
            if on_cut(y, p, coin, budget, stop)? {
                at.push(p);
            }
        }
        return Ok(Some(Meet::At(at)));
    }
    Ok(None)
}

/// Whether `c` and `d`, found to share a stretch, are that stretch whole: the same ends
/// (or both a whole turn with none), and points along each lying on the other. Two
/// sections of one face lying in one tool's plane are pieces of one curve, the face's
/// section by that plane, so their ends and a point inside settle it.
fn same_stretch(
    c: &Cut,
    d: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ends = match (c.ends, d.ends) {
        (Some([a, b]), Some([x, y])) => (a == x && b == y) || (a == y && b == x),
        (None, None) => whole(c) && whole(d),
        _ => false,
    };
    if !ends {
        return Ok(false);
    }
    for (x, y) in [(c, d), (d, c)] {
        for f in [0.25, 0.5, 0.75] {
            let s = x.t.min() + (x.t.max() - x.t.min()) * f;
            if !on_cut(y, x.curve.point(s), coin, budget, stop)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether two pieces of one curve (two arcs of one circle, two stretches of one line, two
/// pieces of a face's section by one plane) share more than their ends: an end of one
/// strictly inside the other (within `coin` of it, not of its ends), or a middle of one on the
/// other. Two pieces that overlap in part hold an end of one inside the other; one inside the
/// other, or both the same, hold the inner one's middle on the other.
fn pieces_overlap(
    c: &Cut,
    d: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (x, y) in [(c, d), (d, c)] {
        let y_ends = [y.curve.point(y.t.min()), y.curve.point(y.t.max())];
        let mid = x.curve.point(0.5 * (x.t.min() + x.t.max()));
        if on_cut(y, mid, coin, budget, stop)? {
            return Ok(true);
        }
        for s in [x.t.min(), x.t.max()] {
            let p = x.curve.point(s);
            if y_ends.iter().all(|e| e.distance(p) > coin) && on_cut(y, p, coin, budget, stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the line cuts `c` (on line `a`) and `d` (on `b`) lie on one line to within
/// `zone`: each cut's ends within it of the other's line, so the whole of each cut is.
fn one_line(c: &Cut, a: &scx_curve::Line, d: &Cut, b: &scx_curve::Line, zone: f64) -> bool {
    let off = |l: &scx_curve::Line, p: Point3| {
        let dir = l.direction();
        (p - l.origin()).cross(dir).length() / dir.length()
    };
    [(c, b), (d, a)].iter().all(|&(x, l)| {
        [x.t.min(), x.t.max()]
            .iter()
            .all(|&s| off(l, x.curve.point(s)) <= zone)
    })
}

/// Whether circles `a` and `b` are one circle to within `zone`: the same centre and radius,
/// and planes whose tilt moves the rim no more than it.
fn one_circle(a: &scx_curve::Circle, b: &scx_curve::Circle, zone: f64) -> bool {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let tilt = a
        .frame()
        .z()
        .as_vec()
        .cross(b.frame().z().as_vec())
        .length();
    a.frame().origin().distance(b.frame().origin()) <= zone
        && (ra - rb).abs() <= zone
        && tilt * ra.max(rb) <= zone
}

/// Where two circles in their own planes touch: each tangent, within `zone`, to the line
/// where their planes meet, at one point of it, within `zone`; `None` where they cross, miss
/// or are one circle. Two circles meet only on that line, and a circle tangent to it meets it
/// once, so a touch is their one meeting. Circles in one plane (planes parallel within `zone`
/// over the circles, and as near) are [`touch`]'s.
fn touch_apart(a: &scx_curve::Circle, b: &scx_curve::Circle, zone: f64) -> Option<Point3> {
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let (na, nb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let line = na.cross(nb);
    let s = line.length();
    if s * ra.max(rb) <= zone {
        return if (ob - oa).dot(na).abs() <= zone {
            touch(a, b, zone)
        } else {
            None
        };
    }
    let u = line * (1.0 / s);
    // A point on both planes: x0 = (da (nb x line) + db (line x na)) / |line|^2.
    let (da, db) = (na.dot(oa - Point3::ORIGIN), nb.dot(ob - Point3::ORIGIN));
    let x0 = Point3::ORIGIN + (nb.cross(line) * da + line.cross(na) * db) * (1.0 / (s * s));
    let foot = |o: Point3| x0 + u * (o - x0).dot(u);
    let (pa, pb) = (foot(oa), foot(ob));
    let tangent = (pa.distance(oa) - ra).abs() <= zone && (pb.distance(ob) - rb).abs() <= zone;
    (tangent && pa.distance(pb) <= zone).then(|| pa + (pb - pa) * 0.5)
}

/// Whether the cut runs a whole turn with no point on it.
fn whole(c: &Cut) -> bool {
    c.ends.is_none() && c.t.length() >= FULL_TURN
}

/// The cut in the face's plane, as atoms; `None` where it is not a line or a circle. A
/// whole turn is the circle, a point on it or not: its two ends are one point, and as an
/// arc between them, a rounding apart, it would be the hairline between.
fn atoms(c: &Cut, k: usize, frame: &Frame) -> Option<Vec<Atom>> {
    if !matches!(c.curve, Curve::Line(_) | Curve::Circle(_)) {
        return None;
    }
    let round = matches!(c.curve, Curve::Circle(_)) && c.t.length() >= FULL_TURN;
    let seg = segment(&c.curve, &c.t, round, frame);
    Some(Atom::split(seg, Which::A, k))
}

/// The parameter of `c`'s curve at `p`, inside its span's turn for a closed conic; a NURBS
/// curve's by the certified search over its span (PF1248: the analytic inversion refuses a
/// NURBS curve of degree 2 or more, and a crossing must not be dropped for it).
fn param(c: &Cut, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<f64, BooleanError> {
    let domain = matches!(c.curve, Curve::Nurbs(_)).then_some(&c.t);
    let at = c
        .curve
        .invert_within(p, domain, budget, stop)
        .map_err(|e| match e {
            scx_curve::CurveError::Exhausted(x) => BooleanError::of_budget(x),
            scx_curve::CurveError::Stopped => BooleanError::Cancelled,
            _ => defect(),
        })?
        .foot()
        .at;
    Ok(if matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        c.t.min() + (at - c.t.min()).rem_euclid(core::f64::consts::TAU)
    } else {
        at
    })
}

/// The cuts, each cut again where another tool's cut crosses it on its face, and what a
/// meeting used owes ([`Owed::SplitMeetingsUnproved`], from [`space_meets`]).
fn crossed(
    body: &Brep,
    held: &[Option<Held<'_>>],
    mut cuts: Vec<Cut>,
    points: &mut Vec<Point>,
    coin: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<Cut>, Option<Owed>), BooleanError> {
    let mut owed = None;
    let mut by_face: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (k, c) in cuts.iter().enumerate() {
        by_face.entry(c.face).or_default().push(k);
    }
    // Each cut's points inside it, by index into `points`.
    let mut marks: Vec<Vec<usize>> = vec![Vec::new(); cuts.len()];
    // Cuts on the same stretch as an earlier one: (kept, dropped).
    let mut twins: Vec<(usize, usize)> = Vec::new();
    let mut gone: BTreeSet<usize> = BTreeSet::new();
    // Cuts sharing part of a stretch, parted where the other ends inside: (i, j, tools, face).
    let mut partial: Vec<(usize, usize, [usize; 2], FaceId)> = Vec::new();
    for (&face, ks) in &by_face {
        let tools: BTreeSet<usize> = ks
            .iter()
            .filter_map(|&k| cuts.get(k))
            .map(|c| c.tool)
            .collect();
        if tools.len() < 2 {
            continue;
        }
        let view = body.face(face).ok_or_else(defect)?;
        let frame = match view.surface() {
            Surface::Plane(p) => Some(*p.frame()),
            _ => None,
        };
        for (x, &i) in ks.iter().enumerate() {
            for &j in ks.iter().skip(x + 1) {
                let (Some(c), Some(d)) = (cuts.get(i), cuts.get(j)) else {
                    return Err(defect());
                };
                if c.tool == d.tool || gone.contains(&i) || gone.contains(&j) {
                    continue;
                }
                budget.charge(1)?;
                let pair = [c.tool.min(d.tool), c.tool.max(d.tool)];
                let overlap = || refused(SplitRefusal::ToolsOverlap { tools: pair, face });
                // Two circles touching on a planar face meet at their touch, a closed form
                // (PF1453): the crossings would find it singular. Each cut is parted there, as
                // the pin's merge parts a circle where the next one reaches it, and stage 5
                // orders the two tangent pairs at that vertex by their curvatures.
                //
                // Off a plane, two circles are decided in space first, from their planes
                // (the pin's `merge_curves_on_surface` classifies a curve against the face's
                // others in 3D, never in uv): one circle, or one line, is a shared stretch,
                // and two circles that touch meet at the touch, where their pcurves' meet in
                // uv stays singular.
                let zone = cx.doc.resolution().zone().mm();
                let touching = match (frame, &c.curve, &d.curve) {
                    (Some(_), Curve::Circle(a), Curve::Circle(b)) => touch(a, b, zone),
                    (None, Curve::Circle(a), Curve::Circle(b)) => touch_apart(a, b, zone),
                    _ => None,
                };
                let one = match (frame, &c.curve, &d.curve) {
                    (None, Curve::Circle(a), Curve::Circle(b)) => one_circle(a, b, zone),
                    (None, Curve::Line(a), Curve::Line(b)) => one_line(c, a, d, b, zone),
                    _ => false,
                };
                // The route from the kinds: a touch of two circles on a planar face, a closed
                // form where one tool is a plane, the certified planar crossings of lines and
                // circles on a planar face, else the cuts' pcurves met in the face's uv.
                let meet = match touching {
                    _ if one => {
                        if pieces_overlap(c, d, coin, budget, cx.stop)? {
                            Meet::Along
                        } else {
                            // Arcs of one circle end to end: they meet at their shared ends.
                            Meet::At(Vec::new())
                        }
                    }
                    Some(p) => {
                        let on = on_cut(c, p, coin, budget, cx.stop)?
                            && on_cut(d, p, coin, budget, cx.stop)?;
                        Meet::At(if on { vec![p] } else { Vec::new() })
                    }
                    None => match closed(held, c, d, coin, budget, cx.stop)? {
                        Some(m) => m,
                        None => match planar_meets(c, i, d, j, frame.as_ref(), budget, cx)? {
                            Some(m) => m,
                            None => space_meets(c, d, coin, budget, cx.stop)?
                                .map(|(m, o)| {
                                    owed = owed.or(o);
                                    m
                                })
                                .ok_or_else(|| {
                                    unsupported(SplitUnsupported::Crossing { tools: pair, face })
                                })?,
                        },
                    },
                };
                let at = match meet {
                    Meet::At(at) => at,
                    Meet::Along | Meet::AlongTo(_) => {
                        if same_stretch(c, d, coin, budget, cx.stop)? {
                            twins.push((i, j));
                            gone.insert(j);
                            continue;
                        }
                        // Cuts sharing part of a stretch (PF2456): each is parted at the
                        // stretch's ends (where the other ends inside it, or where the curves
                        // part), and the pieces on it become one cut below, as the pin's
                        // `merge_curves_on_surface` classifies the stretch of a later curve
                        // onto the edge an earlier one made.
                        let stretch = match meet {
                            Meet::AlongTo(p) => p,
                            _ => Vec::new(),
                        };
                        let at = overlap_marks(c, d, stretch, points, coin, budget, cx.stop)?
                            .ok_or_else(overlap)?;
                        partial.push((i, j, pair, face));
                        at
                    }
                };
                for p3 in at {
                    let k = if let Some(k) = points.iter().position(|q| q.at.distance(p3) <= coin) {
                        k
                    } else {
                        let foot = face_foot(view, Side::A, p3, budget, cx.stop)?;
                        points.push(Point {
                            at: p3,
                            anchor: None,
                            gap: 0.0,
                            on: [vec![On::Face { face, uv: foot.uv }], Vec::new()],
                            tangent: false,
                        });
                        points.len() - 1
                    };
                    for (n, cut) in [(i, c), (j, d)] {
                        let own = cut.ends.is_some_and(|e| e.contains(&k));
                        if let Some(m) = marks.get_mut(n)
                            && !own
                            && !m.contains(&k)
                        {
                            m.push(k);
                        }
                    }
                }
            }
        }
    }
    // Each dropped twin's tools go to the cut kept in its place.
    for &(keep, drop) in &twins {
        let d = cuts.get(drop).ok_or_else(defect)?;
        let mut more = vec![(d.tool, d.tool_face)];
        more.extend(d.also.iter().copied());
        cuts.get_mut(keep).ok_or_else(defect)?.also.extend(more);
    }
    // Each cut at its marks, and the cut each piece came from.
    let mut out = Vec::with_capacity(cuts.len());
    let mut from: Vec<usize> = Vec::with_capacity(cuts.len());
    let mut owner = usize::MAX;
    for (n, (c, ms)) in cuts.into_iter().zip(marks).enumerate() {
        if gone.contains(&n) {
            continue;
        }
        // The pieces pushed since the last cut began are that cut's.
        from.resize(out.len(), owner);
        owner = n;
        if ms.is_empty() {
            out.push(c);
            continue;
        }
        let mut at: Vec<(f64, usize)> = Vec::with_capacity(ms.len());
        for k in ms {
            let p = points.get(k).ok_or_else(defect)?;
            at.push((param(&c, p.at, budget, cx.stop)?, k));
        }
        at.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        let piece = |a: f64, b: f64, ends: [usize; 2]| -> Result<Cut, BooleanError> {
            Ok(Cut {
                t: Extent1d::new(a, b).ok_or_else(defect)?,
                ends: Some(ends),
                ..c.clone()
            })
        };
        if let Some([s, e]) = c.ends {
            let mut from = (c.t.min(), s);
            for &(t, k) in &at {
                if t <= c.t.min() || t >= c.t.max() {
                    continue;
                }
                out.push(piece(from.0, t, [from.1, k])?);
                from = (t, k);
            }
            out.push(piece(from.0, c.t.max(), [from.1, e])?);
        } else {
            // A closed cut: the marks part it into arcs, the last wrapping round.
            let (Some(&first), Some(&last)) = (at.first(), at.last()) else {
                return Err(defect());
            };
            for w in at.windows(2) {
                if let [(ta, ka), (tb, kb)] = *w {
                    out.push(piece(ta, tb, [ka, kb])?);
                }
            }
            if matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                out.push(piece(
                    last.0,
                    first.0 + core::f64::consts::TAU,
                    [last.1, first.1],
                )?);
            } else {
                // A closed traced cut (a loop on a curved or procedural face, PF1454) has no
                // period to wrap by: it closes at its span's ends, which become a vertex
                // (a mark there already is one), and the last arc runs to the span's end
                // and on from its start.
                let at0 = c.curve.point(c.t.min());
                let z = if let Some(k) = points.iter().position(|q| q.at.distance(at0) <= coin) {
                    k
                } else {
                    let view = body.face(c.face).ok_or_else(defect)?;
                    let foot = face_foot(view, Side::A, at0, budget, cx.stop)?;
                    points.push(Point {
                        at: at0,
                        anchor: None,
                        gap: 0.0,
                        on: [
                            vec![On::Face {
                                face: c.face,
                                uv: foot.uv,
                            }],
                            Vec::new(),
                        ],
                        tangent: false,
                    });
                    points.len() - 1
                };
                if last.1 != z {
                    out.push(piece(last.0, c.t.max(), [last.1, z])?);
                }
                if first.1 != z {
                    out.push(piece(c.t.min(), first.0, [z, first.1])?);
                }
            }
        }
    }
    from.resize(out.len(), owner);
    // A pair with a cut gone as another's twin is answered by that other's own pairs.
    partial.retain(|&(i, j, ..)| !gone.contains(&i) && !gone.contains(&j));
    let out = shared_pieces(out, &from, &partial, coin, budget, cx.stop)?;
    Ok((out, owed))
}

/// Where two cuts found to share part of a stretch are parted so the shared stretch is a
/// piece of each: the points `stretch` names (the ends of the stretches, from the curves'
/// meetings), and each end of one cut lying inside the other. `None` (not answered, the
/// caller's `ToolsOverlap`) for a cut with no ends (a whole closed curve), or when there is
/// no such point.
fn overlap_marks(
    c: &Cut,
    d: &Cut,
    mut stretch: Vec<Point3>,
    points: &[Point],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3>>, BooleanError> {
    let (Some(ce), Some(de)) = (c.ends, d.ends) else {
        return Ok(None);
    };
    for (x, ye) in [(c, de), (d, ce)] {
        let own = [x.curve.point(x.t.min()), x.curve.point(x.t.max())];
        for k in ye {
            let p = points.get(k).ok_or_else(defect)?.at;
            if own.iter().all(|e| e.distance(p) > coin) && on_cut(x, p, coin, budget, stop)? {
                stretch.push(p);
            }
        }
    }
    Ok((!stretch.is_empty()).then_some(stretch))
}

/// The pieces with each pair of cuts that share part of a stretch (`partial`, by the cut
/// index `from` names each piece by) made one on it: pieces of the two cuts that are the same
/// stretch are one class, and every class keeps its first piece, which takes the tools of the
/// others, as [`crossed`]'s twins. Classes join across pairs, so a stretch that any number of
/// stacked tools share is one piece made by each of them (PF2809). A pair with no such
/// pieces is refused ([`SplitRefusal::ToolsOverlap`]): the stretch they share is not one
/// piece of each.
fn shared_pieces(
    out: Vec<Cut>,
    from: &[usize],
    partial: &[(usize, usize, [usize; 2], FaceId)],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Cut>, BooleanError> {
    // Each piece's class, by the least piece in it (a union-find, the root the least).
    let mut root: Vec<usize> = (0..out.len()).collect();
    let find = |root: &[usize], mut q: usize| -> Result<usize, BooleanError> {
        loop {
            let r = *root.get(q).ok_or_else(defect)?;
            if r == q {
                return Ok(q);
            }
            q = r;
        }
    };
    for &(i, j, tools, face) in partial {
        let mut merged = false;
        for q in (0..out.len()).filter(|&q| from.get(q) == Some(&j)) {
            for p in (0..out.len()).filter(|&p| from.get(p) == Some(&i)) {
                let (Some(x), Some(y)) = (out.get(p), out.get(q)) else {
                    return Err(defect());
                };
                if !same_stretch(x, y, coin, budget, stop)? {
                    continue;
                }
                merged = true;
                let (a, b) = (find(&root, p)?, find(&root, q)?);
                let (lo, hi) = (a.min(b), a.max(b));
                *root.get_mut(hi).ok_or_else(defect)? = lo;
                break;
            }
        }
        if !merged {
            return Err(refused(SplitRefusal::ToolsOverlap { tools, face }));
        }
    }
    // Each piece not its class's first gives its tools to that first piece.
    let mut more: BTreeMap<usize, Vec<(usize, FaceId)>> = BTreeMap::new();
    for q in 0..out.len() {
        let r = find(&root, q)?;
        if r != q {
            let y = out.get(q).ok_or_else(defect)?;
            let to = more.entry(r).or_default();
            to.push((y.tool, y.tool_face));
            to.extend(y.also.iter().copied());
        }
    }
    let mut kept = Vec::with_capacity(out.len());
    for (q, mut c) in out.into_iter().enumerate() {
        if find(&root, q)? != q {
            continue;
        }
        for t in more.remove(&q).into_iter().flatten() {
            if t != (c.tool, c.tool_face) && !c.also.contains(&t) {
                c.also.push(t);
            }
        }
        kept.push(c);
    }
    Ok(kept)
}

/// Where `c` and `d` cross on a planar face by the planar crossings of their atoms (each
/// meet settled onto an atom end within the resolution, and each atom end within the
/// resolution of the other cut): the points, or `Meet::Along` when they overlap; `None`
/// off a planar face or for a curve with no atom.
fn planar_meets(
    c: &Cut,
    i: usize,
    d: &Cut,
    j: usize,
    frame: Option<&Frame>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Meet<Point3>>, BooleanError> {
    let res = cx.doc.resolution();
    let Some(frame) = frame else {
        return Ok(None);
    };
    let (Some(pa), Some(qa)) = (atoms(c, i, frame), atoms(d, j, frame)) else {
        return Ok(None);
    };
    let mut at = Vec::new();
    for p in &pa {
        for q in &qa {
            if p.bbox().apart(&q.bbox(), res.zone().mm()) {
                continue;
            }
            let found =
                crossings(p.conic(), q.conic(), res, budget, cx.stop).map_err(|e| match e {
                    CrossError::Exhausted(x) => BooleanError::of_budget(x),
                    CrossError::Stopped(_) => BooleanError::Cancelled,
                    _ => BooleanError::Unsupported(BooleanUnsupported::PlanarUndecided),
                })?;
            if !found.overlaps.is_empty() {
                return Ok(Some(Meet::Along));
            }
            // As the planar Boolean places them (81 §11): a meet a rounding before an end is
            // that end, and an end on the other cut a rounding short of it cuts it there.
            let zone = res.zone().mm();
            let meets = found.meets.iter().map(|m| p.settle(q, m.at, zone));
            at.extend(meets.chain(p.ends_on(q, zone)).map(|pt| place(frame, pt)));
        }
    }
    Ok(Some(Meet::At(at)))
}

/// A meet and what it owes ([`space_meets`]).
type Owing = (Meet<Point3>, Option<Owed>);

/// Where `c` and `d` meet, a pair no closed form and no planar crossing takes (on a curved,
/// NURBS or procedural face, or on a plane where a cut is not a line or a circle), decided
/// in space from their curves, as the pin's
/// `merge_curves_on_surface` classifies a curve against the face's others with its general
/// curve-curve intersection (`global_curve_intersect`, here [`Curve::meetings`] within the
/// coincidence): a stretch they share is `Meet::AlongTo` its ends, kept only where the stretch is
/// proved to keep each within the coincidence of the other along it (no
/// [`Meetings::owed`](scx_curve::Meetings::owed)); otherwise each meeting's point on
/// `c`, kept only where the meetings are proved to be all of them
/// ([`Meetings::proved`](scx_curve::Meetings::proved): every place one crossing, or one
/// run of one curve near the other, so a touch of two conics is its one meeting). Points
/// the meetings do not prove to be all of them (a touch of two NURBS sections) are the pin's
/// answer, found by its search as here, and are used owing
/// [`Owed::SplitMeetingsUnproved`] (parity first; the certificate is owed). `None` for an
/// overlap that is not proved, so the crossing is not answered (the caller's typed
/// `Crossing`).
// perf: traced NURBS cuts on a procedural face meet here, not by uv halving: +7.1% on
// split_faces::crossings_on_a_procedural_face (88 ledger-ops-10 slice 1).
fn space_meets(
    c: &Cut,
    d: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Owing>, BooleanError> {
    let met = match c.curve.meetings(c.t, &d.curve, d.t, coin, budget, stop) {
        Ok(m) => m,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(scx_curve::CurveError::Stopped) => return Err(BooleanError::Cancelled),
        // A range or weight the intersection does not take: the crossing is not answered.
        Err(_) => return Ok(None),
    };
    if met
        .meets
        .iter()
        .any(|m| matches!(m, Meeting::Overlap { .. }))
    {
        // The stretches' ends and any points met besides, each on `c`: where the cuts are
        // parted when they share only part of a stretch.
        let to = met
            .meets
            .iter()
            .flat_map(|m| match *m {
                Meeting::Point { t, .. } => vec![t[0]],
                Meeting::Overlap { over, .. } => vec![over[0].min(), over[0].max()],
            })
            .map(|t| c.curve.point(t))
            .collect();
        return Ok(met.owed.is_none().then_some((Meet::AlongTo(to), None)));
    }
    // sampled: the meetings found by search and not proved all, as the pin's
    // `global_curve_intersect` finds them (Owed::SplitMeetingsUnproved)
    let owed = (!met.proved).then_some(Owed::SplitMeetingsUnproved);
    let at = Meet::At(
        met.meets
            .iter()
            .filter_map(|m| match *m {
                Meeting::Point { t, .. } => Some(c.curve.point(t[0])),
                Meeting::Overlap { .. } => None,
            })
            .collect(),
    );
    Ok(Some((at, owed)))
}

/// Whether the point lies inside a face only: no vertex or edge of the body through it.
fn inside_only(p: &Point) -> bool {
    p.on[0].iter().all(|o| matches!(o, On::Face { .. }))
}

/// The cuts [`pruned`] keeps, and the first it dropped, by tool then face.
type Pruned = (Vec<Cut>, Option<(usize, FaceId)>);

/// The cuts with every one that ends inside its face, reached by no other cut there,
/// dropped until none is left; and the first dropped, by tool then face. Each round scans
/// every cut: a unit of `budget` and a poll of `stop` a round (row `PF1443`).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn pruned(
    mut cuts: Vec<Cut>,
    points: &[Point],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pruned, BooleanError> {
    let mut short: Option<(usize, FaceId)> = None;
    loop {
        budget.charge(1)?;
        stop.check()?;
        let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
        for c in &cuts {
            for e in c.ends.into_iter().flatten() {
                *degree.entry(e).or_default() += 1;
            }
        }
        let hangs = |c: &Cut| {
            c.ends.into_iter().flatten().any(|e| {
                points.get(e).is_some_and(inside_only) && degree.get(&e).copied().unwrap_or(0) < 2
            })
        };
        let before = cuts.len();
        let mut kept = Vec::with_capacity(before);
        for c in cuts {
            if hangs(&c) {
                let at = (c.tool, c.face);
                short = Some(short.map_or(at, |s| s.min(at)));
            } else {
                kept.push(c);
            }
        }
        cuts = kept;
        if cuts.len() == before {
            return Ok((cuts, short));
        }
    }
}

/// The points the cuts use, in their order, and the cuts' ends renumbered to them.
fn compact(points: Vec<Point>, mut cuts: Vec<Cut>) -> (Vec<Point>, Vec<Cut>) {
    let used: BTreeSet<usize> = cuts
        .iter()
        .flat_map(|c| c.ends.into_iter().flatten())
        .collect();
    let new: BTreeMap<usize, usize> = used.iter().enumerate().map(|(n, &o)| (o, n)).collect();
    let kept = points
        .into_iter()
        .enumerate()
        .filter(|(i, _)| used.contains(i))
        .map(|(_, p)| p)
        .collect();
    for c in &mut cuts {
        if let Some(ends) = c.ends.as_mut() {
            for e in ends {
                *e = new.get(e).copied().unwrap_or(*e);
            }
        }
    }
    (kept, cuts)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pruning charges a unit a round and polls the stop (PF1443): no cuts end in one round,
    /// so one unit; none left ends it `Exhausted`, a set stop `Cancelled`.
    #[test]
    fn pruning_charges_a_round_and_stops() {
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let (cuts, short) = pruned(Vec::new(), &[], &mut all, &stop).unwrap();
        assert!(cuts.is_empty() && short.is_none());
        assert_eq!(all.used(), 1);
        assert!(matches!(
            pruned(Vec::new(), &[], &mut Budget::new(0), &stop),
            Err(BooleanError::Exhausted { .. })
        ));
        stop.set();
        assert!(matches!(
            pruned(Vec::new(), &[], &mut Budget::unlimited(), &stop),
            Err(BooleanError::Cancelled)
        ));
    }
}
