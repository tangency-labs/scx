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
//!    lies on the plane's section. An end of another tool's section on the plane's section is
//!    a crossing too, asked of the end itself: where two sheets of one level meet, a rounding
//!    can put the root past the end of both their sections. Two sections that start together
//!    and are shown to stay within the coincidence until they cross share that stretch.
//!    Otherwise, on a planar face,
//!    lines and circles are crossed by `scx_planar::crossings`, so each crossing is
//!    certified. Off a plane, two circles or two lines are decided first from their curves:
//!    one circle or one line is a shared stretch (arcs of it that only meet end to end meet
//!    at their ends), and two circles that touch meet at the touch, each tangent to the
//!    line where their planes meet.
//!    Two circles touching on a planar face meet at their touch, a closed form, and stage 5
//!    orders the tangent pairs there by curvature (PF1453). Any other pair (on a curved,
//!    NURBS or procedural face, or a curve other than a line or a circle) is met in space,
//!    as the pin's `merge_curves_on_surface` classifies a curve against the face's others
//!    with its general curve-curve intersection (`global_curve_intersect`): by
//!    [`Curve::meetings`] within the coincidence, whatever the face's seams and poles. A
//!    stretch the meetings prove both cuts keep along is a shared stretch; points they prove
//!    to be all (each place one crossing or one run, `Curve::one_run`)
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

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, VertexId};
use scx_curve::circle_gap::{circle_on_arc, conic_terms, distance_range, same_circle};
use scx_curve::{Curve, Curve2, Meeting, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::certified::gamma;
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
use crate::faceface::{FaceFace, Section, Stated, face_face_sampled};
use crate::geom::{Operands, Side, face_foot, pay};
use crate::given::Given;
use crate::imprint::{Dangling, draft_defect, imprint as stage5};
use crate::imprint_curves::{place, segment, touch};
use crate::imprint_op::finish_target;
use crate::pairs::face_pairs;
use crate::passing_edge::Walk;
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
pub(crate) enum Held<'a> {
    Made(Brep),
    Sheet(&'a Brep),
}

impl Held<'_> {
    pub(crate) const fn get(&self) -> &Brep {
        match self {
            Held::Made(b) => b,
            Held::Sheet(b) => b,
        }
    }
}

/// A section of one tool on one asked face, its ends in the merged points of all tools.
#[derive(Debug, Clone)]
pub(crate) struct Cut {
    tool: usize,
    pub(crate) face: FaceId,
    /// The tool's face it lies on.
    pub(crate) tool_face: FaceId,
    /// Other tools' cuts on the same stretch, merged into this one: each tool and its face.
    pub(crate) also: Vec<(usize, FaceId)>,
    pub(crate) curve: Curve,
    pub(crate) t: Extent1d,
    pub(crate) contact: Contact,
    ends: Option<[usize; 2]>,
    /// The section's traced pcurve on the face's surface, its certificate's statement, its
    /// sampled record and its distance from a closed form ([`Section`]'s), carried to stage 5
    /// so a traced cut's edge records what its section did; `None` and zero for a closed
    /// form's curve and a tool's own edge.
    pcurve: Option<Curve2>,
    /// The pcurve's gap where a closed form gave it ([`Section`]'s `gaps`).
    gap: Option<Length>,
    pub(crate) stated: Option<Stated>,
    pub(crate) sampled: Option<Arc<Recorded>>,
    near: Length,
    /// [`Section::near_faces`].
    near_faces: bool,
    /// The tool's own open boundary edge lying in the face (a wall standing on a floor,
    /// PF5167): it has no other side, so it is a cut wherever it is ([`crate::grazing`]).
    pub(crate) open: bool,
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
    let mark = cx.scratch.owed_mark();
    let mut done = cx.own_budget(|budget, cx| split_faces_on(body, faces, tools, budget, cx))?;
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// [`split_faces`] on `budget`.
fn split_faces_on(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'_>],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let found = cuts_of(body, faces, tools, budget, cx)?;
    Ok(imprinted(body, faces, &found, budget, cx)?.0)
}

/// Steps 1 to 3 of [`split_faces`]: the tools as they are met, and the cuts of the asked
/// faces no step of its own drops.
pub(crate) struct Sectioned<'a> {
    pub(crate) held: Vec<Option<Held<'a>>>,
    points: Vec<Point>,
    pub(crate) cuts: Vec<Cut>,
    /// The first cut dropped as stopping short, by tool then face.
    short: Option<(usize, FaceId)>,
    /// The body's own joins that lie on a tool's face.
    pub(crate) own: Vec<Own>,
}

/// A stretch of one of the body's own edges, a join of two asked faces, that lies on a tool's
/// face: the tool meets the body there though no new edge is made (a ring's seam round its outer
/// equator, in the plane that halves it). An imprint has nothing to do for it; a trim asks
/// whether the tool passes through (the pin's common edges, `sheet_regions`, O/trim.rs).
#[derive(Debug, Clone)]
pub(crate) struct Own {
    /// The edge, in the body as given.
    edge: EdgeId,
    /// The stretch as a cut, its ends unnamed.
    cut: Cut,
    /// What stages 2 and 4 owe for the stretch lying on the face, and along the tool's own
    /// edge there, where they sampled or decided that.
    pub(crate) owes: BTreeSet<Owed>,
}

/// `over` of `curve` as `stretches` cover it: its held parts in order, each with the stretches
/// (by index) that hold all of it, however short, as what is held there may only touch. A gap
/// between two held parts, or before the first or past the last, is in none of them and counts
/// as covered only where the curve is proved to stay within `reach` of a held part's tip beside
/// it all through the gap, never by its ends alone, which a curve that runs away and comes back
/// brings together. `None` where some gap is not, or nothing is held.
fn covered(
    curve: &Curve,
    over: Extent1d,
    stretches: &[Extent1d],
    reach: f64,
) -> Option<Vec<(Extent1d, Vec<usize>)>> {
    let still = |tip: f64, to: f64| curve.stays_within(tip, to, curve.point(tip), reach);
    let (start, end) = (over.min(), over.max());
    let held: Vec<(f64, f64, usize)> = stretches
        .iter()
        .enumerate()
        .map(|(i, s)| (s.min().max(start), s.max().min(end), i))
        .filter(|(lo, hi, _)| lo < hi)
        .collect();
    let mut at: Vec<f64> = held.iter().flat_map(|&(lo, hi, _)| [lo, hi]).collect();
    at.extend([start, end]);
    at.sort_by(f64::total_cmp);
    at.dedup();
    let mut out = Vec::new();
    for w in at.windows(2) {
        let &[a, b] = w else { continue };
        let on: Vec<usize> = held
            .iter()
            .filter(|&&(lo, hi, _)| lo <= a && b <= hi)
            .map(|h| h.2)
            .collect();
        if !on.is_empty() {
            out.push((Extent1d::new(a, b)?, on));
        } else if !(a > start && still(a, b) || b < end && still(b, a)) {
            // An end of a gap inside `over` is a held part's tip.
            return None;
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Each edge of `cut`, the body imprinted, that `own`'s stretches cover between two different
/// faces, once for each part of it on other faces of the tools ([`Own::cut`]'s `t` the part): the
/// tool may pass through at one and only touch at the next. Two parts on the same faces are one
/// only where they meet: a gap between them is in neither. A piece they are not shown to cover
/// whole ([`covered`]) parts nothing.
pub(crate) fn own_lines(cut: &Done<NoItems>, own: &[Own], coin: f64) -> Vec<(EdgeId, Own)> {
    let mut by: BTreeMap<EdgeId, Vec<&Own>> = BTreeMap::new();
    for o in own {
        by.entry(o.edge).or_default().push(o);
    }
    let mut out: Vec<(EdgeId, Own)> = Vec::new();
    for (from, stretches) in by {
        for id in cut.changes.edges.kept(from) {
            let Some(piece) = cut.body.edge(id) else {
                continue;
            };
            let mut fins = piece.fins().map(|f| f.face);
            let first = fins.next();
            if fins.all(|f| Some(f) == first) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = piece.shape() else {
                continue;
            };
            let on: Vec<&Own> = stretches
                .iter()
                .copied()
                .filter(|o| o.cut.curve == *curve)
                .collect();
            let spans: Vec<Extent1d> = on.iter().map(|o| o.cut.t).collect();
            for (t, by) in covered(curve, *interval, &spans, coin).unwrap_or_default() {
                let mut here = by.iter().filter_map(|&i| on.get(i).copied());
                let Some(mut line) = here.next().cloned() else {
                    continue;
                };
                line.cut.t = t;
                for o in here {
                    line.join(o);
                }
                match out.last_mut() {
                    Some((e, last))
                        if *e == id && last.cut.t.max() == t.min() && last.alike(&line) =>
                    {
                        last.cut.t = last.cut.t.union(t);
                        last.owes.extend(line.owes);
                    }
                    _ => out.push((id, line)),
                }
            }
        }
    }
    out
}

impl Own {
    pub(crate) const fn cut(&self) -> &Cut {
        &self.cut
    }

    /// The tools' faces it lies on.
    fn faces(&self) -> BTreeSet<(usize, FaceId)> {
        core::iter::once((self.cut.tool, self.cut.tool_face))
            .chain(self.cut.also.iter().copied())
            .collect()
    }

    /// Whether `next` lies on the same faces, and is open where this is.
    fn alike(&self, next: &Self) -> bool {
        self.cut.open == next.cut.open && self.faces() == next.faces()
    }

    /// Adds `o`, which lies over the same stretch: open only where both are.
    fn join(&mut self, o: &Self) {
        self.cut.open &= o.cut.open;
        self.owes.extend(o.owes.iter().copied());
        let had = self.faces();
        self.cut.also.extend(o.faces().difference(&had).copied());
    }
}

impl Sectioned<'_> {
    /// The cuts whose `keep` (by index) names a tool's face, as those faces' alone, less those
    /// left ending inside a face. A cut parted only where a dropped one met it is whole again.
    pub(crate) fn retain(
        &mut self,
        keep: &[Vec<FaceId>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let mut met: BTreeSet<usize> = BTreeSet::new();
        let mut left = Vec::with_capacity(self.cuts.len());
        for (mut c, by) in core::mem::take(&mut self.cuts).into_iter().zip(keep) {
            let Some(&first) = by.first() else {
                met.extend(c.ends.into_iter().flatten());
                continue;
            };
            if !by.contains(&c.tool_face) {
                c.tool_face = first;
            }
            let own = c.tool_face;
            c.also.retain(|a| a.1 != own && by.contains(&a.1));
            left.push(c);
        }
        for k in met {
            if self.points.get(k).is_some_and(inside_only) {
                rejoin(&mut left, k);
            }
        }
        let (cuts, short) = pruned(left, &self.points, budget, stop)?;
        self.cuts = cuts;
        self.short = self.short.or(short);
        Ok(())
    }
}

/// The two cuts meeting at point `k` made one, where they are two stretches of one section and
/// no other cut ends there.
fn rejoin(cuts: &mut Vec<Cut>, k: usize) {
    let at: Vec<usize> = cuts
        .iter()
        .enumerate()
        .filter(|(_, c)| c.ends.is_some_and(|e| e.contains(&k)))
        .map(|(i, _)| i)
        .collect();
    let [i, j] = *at.as_slice() else { return };
    let (Some(a), Some(b)) = (cuts.get(i), cuts.get(j)) else {
        return;
    };
    let (Some([a0, a1]), Some([b0, b1])) = (a.ends, b.ends) else {
        return;
    };
    let one = (a.tool, a.face, a.tool_face, a.contact, a.stated)
        == (b.tool, b.face, b.tool_face, b.contact, b.stated)
        && a.also == b.also
        && a.curve == b.curve
        && a.pcurve == b.pcurve
        && a.open == b.open;
    let ends = if a1 == k && b0 == k && a.t.max() == b.t.min() {
        [a0, b1]
    } else if b1 == k && a0 == k && b.t.max() == a.t.min() {
        [b0, a1]
    } else {
        return;
    };
    let t = Extent1d::new(a.t.min().min(b.t.min()), a.t.max().max(b.t.max()));
    // A whole turn's two ends are one point: left in two.
    let (true, Some(t), true) = (one, t, ends[0] != ends[1]) else {
        return;
    };
    if let Some(a) = cuts.get_mut(i) {
        a.t = t;
        a.ends = Some(ends);
    }
    cuts.remove(j);
}

/// Steps 1 to 3 of [`split_faces`].
///
/// # Errors
///
/// As [`split_faces`].
pub(crate) fn cuts_of<'a>(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'a>],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Sectioned<'a>, BooleanError> {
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
    let held = held(body, tools, cx)?;
    let coin = Operands { a: body, b: body }.coincidence(None, None);
    // 1. Each tool's sections on the asked faces, their ends merged across tools.
    let mut points: Vec<Point> = Vec::new();
    let mut cuts: Vec<Cut> = Vec::new();
    let mut own: Vec<Own> = Vec::new();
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
        let mut found = interfere_pairs(
            ops,
            pairs,
            &Given::NONE,
            &mut crate::contact::Sampling::new(Proofs::Prove),
            budget,
            cx.stop,
        )
        .map_err(at)?;
        let proofs = cx.settings.proofs;
        let ff = face_face_sampled(ops, &mut found, proofs, budget, cx.stop).map_err(at)?;
        // What a pair's answer owes, the split does, also where the faces turn out not to cross.
        // A sliver such an answer leaves beside a side ([`FaceFace::strips`]) is not taken out
        // here: a split keeps both its sides.
        for owed in (ff.sampled.iter().map(|&(_, owed)| owed))
            .chain(ff.decided.iter().filter_map(|&(_, basis)| basis.decided()))
            .collect::<BTreeSet<_>>()
        {
            cx.scratch.rest_on(owed);
        }
        own.extend(own_joins(ops, &ff, &asked, i)?);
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
                near_faces: s.near_faces,
                open: false,
            });
        }
        // A tool's own edge lying in an asked face is a cut there too, as the pin's imprint
        // makes it a common edge (`trim_sheet`'s `intersection_edges`, O/trim.rs:315): a
        // surface's seam ruling that falls in a plane of the body (a plane through the axis,
        // or tangent to it), or a sheet's boundary edge lying in the face (a wall standing
        // on a floor, PF5167), is not a crossing of the two surfaces, so stage 4 keeps it as
        // a lying edge. A sheet's cut names the face the edge bounds; a surface's, its only
        // face.
        let surface_face = match tools.get(i) {
            Some(Tool::Surface(_)) => Some(
                h.get()
                    .faces()
                    .next()
                    .map(scx_brep::Face::id)
                    .ok_or_else(defect)?,
            ),
            _ => None,
        };
        for l in &ff.lying {
            if l.side != Side::B || l.along.is_some() || !asked.contains(&l.face) {
                continue;
            }
            let edge = h.get().edge(l.edge).ok_or_else(defect)?;
            let open = surface_face.is_none() && edge.fins().len() < 2;
            let tool_face = match surface_face {
                Some(f) => f,
                None => edge.fins().next().map(|f| f.face).ok_or_else(defect)?,
            };
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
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
                near_faces: false,
                open,
            });
        }
    }
    // 2. Where two tools' sections cross on a face.
    let (cuts, owed) = crossed(body, &held, cuts, &mut points, coin, budget, cx)?;
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    // 3. What cuts nothing.
    let (cuts, short) = pruned(cuts, &points, budget, cx.stop)?;
    Ok(Sectioned {
        held,
        points,
        cuts,
        short,
        own,
    })
}

/// The joins of `ops.a`'s `asked` faces that lie on the faces of tool `i`, `ops.b` ([`Own`]).
/// Where a face beside the join lies in the tool's own face, the two share a region, not a line,
/// and the join is none.
fn own_joins(
    ops: Operands<'_>,
    ff: &FaceFace,
    asked: &BTreeSet<FaceId>,
    i: usize,
) -> Result<Vec<Own>, BooleanError> {
    let mut out = Vec::new();
    for l in ff.lying.iter().filter(|l| l.side == Side::A) {
        let edge = ops.a.edge(l.edge).ok_or_else(defect)?;
        let shared = |f: FaceId| ff.coincident.iter().any(|c| c.faces == [f, l.face]);
        if edge.fins().len() < 2
            || edge
                .fins()
                .any(|f| !asked.contains(&f.face) || shared(f.face))
        {
            continue;
        }
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            continue;
        };
        // Along the tool's own free edge the tool has no other side (PF5167).
        let open = match l.along {
            Some(e) => ops.b.edge(e).ok_or_else(defect)?.fins().len() < 2,
            None => false,
        };
        let face = edge.fins().next().map(|f| f.face).ok_or_else(defect)?;
        let on = (Side::A, l.edge);
        let mut owes = BTreeSet::new();
        if ff.ranged.contains(&on) {
            owes.insert(Owed::CoincidentRange);
        } else if ff.feet.contains(&on) {
            owes.insert(Owed::NurbsEdgeFoot);
        }
        // That it runs along the tool's edge is read of that edge, under every setting.
        if let Some(e) = l.along {
            let by = (Side::B, e);
            if ff.runs.contains(&by) {
                owes.insert(Owed::RunAlongSampled);
            }
            if ff.retried.contains(&by) {
                owes.insert(Owed::PinRetry);
            }
            if ff.undecided.contains(&by) {
                owes.insert(Owed::ScxRetry);
            }
            owes.extend(ff.coincided.get(&by).and_then(Basis::owes));
        }
        out.push(Own {
            owes,
            edge: l.edge,
            cut: Cut {
                tool: i,
                face,
                tool_face: l.face,
                also: Vec::new(),
                curve: curve.clone(),
                t: l.t,
                contact: Contact::Transversal,
                ends: None,
                pcurve: None,
                gap: None,
                stated: None,
                sampled: None,
                near: Length::ZERO,
                near_faces: false,
                open,
            },
        });
    }
    Ok(out)
}

/// Steps 4 and 5 of [`split_faces`]: the cuts of `made` imprinted on `body`, and each cut's
/// edge in the result, in the cuts' order.
///
/// # Errors
///
/// As [`split_faces`].
pub(crate) fn imprinted(
    body: &Brep,
    faces: &[FaceId],
    made: &Sectioned<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, Vec<EdgeId>), BooleanError> {
    let doc = *cx.doc;
    let (points, cuts, short) = (made.points.clone(), made.cuts.clone(), made.short);
    if cuts.is_empty() {
        if let Some((tool, face)) = short {
            return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
        }
        let (out, changes) = body.edit().finish(cx.doc).map_err(|_| defect())?;
        return Ok((
            Done::new(out, changes, Report::empty(budget.used())),
            Vec::new(),
        ));
    }
    // 4. One imprint of every section left, over the points they use.
    let (points, cuts) = compact(points, cuts);
    let empty = Draft::new()
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Draft))?
        .0;
    let ops = Operands { a: body, b: &empty };
    let found = Interference {
        cuts: Vec::new(),
        pairs: Vec::new(),
        points,
        spans: Vec::new(),
        apart: Vec::new(),
        touched: Touched::default(),
        feet: BTreeSet::new(),
        ranged: BTreeSet::new(),
        readings: crate::reading::Readings::default(),
        tangent: Vec::new(),
        pinch: None,
        links: None,
        touches: Vec::new(),
        shortened: Vec::new(),
        shut: Vec::new(),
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
                near_faces: c.near_faces,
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
        Dangling::Dropped,
        budget,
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
    let pieces = |f| m.pieces.get(&(Side::A, f)).map_or(&[][..], Vec::as_slice);
    traced_as_it_lies(body, &m.draft, pieces, &cuts, budget, cx.stop)?;
    let any_split = faces
        .iter()
        .any(|f| m.pieces.get(&(Side::A, *f)).is_some_and(|p| p.len() > 1));
    if !any_split && let Some((tool, face)) = short {
        return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
    }
    let edges = m.sections.clone();
    Ok((finish_target(m, cx, budget)?, edges))
}

/// Refuses a face cut by several tools whose pieces were traced through the cuts in an order that no
/// drawing on it has. Where two cuts leave one point within the coincidence of each other and part by little more,
/// the order of the two there can be read the wrong way round, and the trace then runs along both sides of a
/// cut in one piece: the face comes out whole, each cut in it twice.
///
/// By Euler's formula: the corners less the edges, with the traced loops and the outer side of each of the face's own
/// loops, are twice the parts that hang together, and a wrong order leaves that two short or more.
///
/// A curved face, and one that uses an edge of its own twice, has no such outer side. There the corners less the
/// edges, with two for each piece less its loops, are as many after the split as before it, and a wrong order
/// leaves them two short or more. A face with a pole is not asked: its side of no length is written anew
/// for each piece that passes there.
// perf: a unit for 64 of the cuts, and of the loops and uses of a face cut by several tools and of its pieces.
fn traced_as_it_lies<'a>(
    body: &Brep,
    draft: &Draft,
    pieces: impl Fn(FaceId) -> &'a [FaceId],
    cuts: &[Cut],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut by_face: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    let mut walk = Walk::default();
    for c in cuts {
        walk.on(1, budget, stop)?;
        by_face.entry(c.face).or_default().insert(c.tool);
    }
    for (&face, tools) in &by_face {
        stop.check()?;
        let mut tools = tools.iter();
        let (Some(&p), Some(&q)) = (tools.next(), tools.next()) else {
            continue;
        };
        let own = body.face(face).ok_or_else(defect)?;
        let mut flat = matches!(own.surface(), Surface::Plane(_));
        let mut pole = false;
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        let mut before: BTreeSet<VertexId> = BTreeSet::new();
        for u in own.uses() {
            walk.on(1, budget, stop)?;
            let e = u.record().edge;
            flat &= once.insert(e);
            let g = body.edge(e).ok_or_else(defect)?.geometry();
            pole |= matches!(g.shape, EdgeShape::Collapsed);
            before.extend(g.ends);
        }
        if pole && !flat {
            continue;
        }
        let mut sides = 0;
        for l in own.loops() {
            walk.on(1, budget, stop)?;
            sides += usize::from(l.uses().len() > 0);
        }
        let outlines = sides;
        let count = pieces(face).len();
        let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
        // The corners, and the parts that hang together: one more for a new corner, one less for
        // an edge between two of them.
        let mut joined = union_find::Sets::<VertexId>::default();
        let (mut corners, mut parts) = (0, 0);
        for &piece in pieces(face) {
            walk.on(1, budget, stop)?;
            for l in draft.face(piece).ok_or_else(defect)?.loops() {
                walk.on(1, budget, stop)?;
                sides += usize::from(l.uses().len() > 0);
                for u in l.uses() {
                    walk.on(1, budget, stop)?;
                    let e = u.record().edge;
                    let [a, b] = draft.edge(e).ok_or_else(defect)?.geometry().ends;
                    edges.insert(e);
                    for v in [a, b] {
                        if !joined.contains(v) {
                            joined.add(v);
                            corners += 1;
                            parts += 1;
                        }
                    }
                    parts -= usize::from(joined.join(a, b));
                }
            }
        }
        // A stop during the count comes out as itself and not as the refusal.
        stop.check()?;
        let wrong = if flat {
            corners + sides + 2 <= edges.len() + 2 * parts
        } else {
            // corners - edges + 2 count - loops, against the same of the whole face, each side moved
            // to where nothing is taken away.
            corners + 2 * count + once.len() + 2 * outlines < before.len() + 2 + edges.len() + sides
        };
        if wrong {
            let tools = [p, q];
            return Err(unsupported(SplitUnsupported::Crossing { tools, face }));
        }
    }
    Ok(())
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
/// `None` for a kind with no closed form. For a curve that lies in the plane they say nothing:
/// [`closed`] asks that first. A NURBS section is taken by [`spline_roots`].
fn plane_roots(curve: &Curve, t: Extent1d, o: Point3, n: Vec3, coin: f64) -> Option<Vec<f64>> {
    if let Curve::Nurbs(_) = curve {
        return spline_roots(curve, t, o, n, coin);
    }
    let (lo, hi) = distance_range(curve, t, o, n)?;
    let mut out = Vec::new();
    if lo > coin || hi < -coin {
        return Some(out);
    }
    if let Curve::Line(_) = curve {
        let lin = |p: Point3| (p - o).dot(n);
        let (a, b) = (lin(curve.point(t.min())), lin(curve.point(t.max())));
        if a != b {
            let f = (a / (a - b)).clamp(0.0, 1.0);
            out.push(t.min() + (t.max() - t.min()) * f);
        }
        return Some(out);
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
    Some(out)
}

/// Where a NURBS `curve` over `t`, one that does not lie in it, meets the plane through `o` with
/// unit normal `n`: where [`Curve::plane_crossings`] proves one crossing between ends on opposite
/// sides, that root, found by halving the sign change, as a conic's roots are; where it proves
/// none, the ends within `coin`. An end within `coin` beside a crossing is [`at_ends`]' to mark.
/// `None` where the count is not proved (more than one crossing, or none proved), as for a kind
/// with no closed form.
fn spline_roots(curve: &Curve, t: Extent1d, o: Point3, n: Vec3, coin: f64) -> Option<Vec<f64>> {
    let off = |p: Point3| (p - o).dot(n);
    let (a, b) = (t.min(), t.max());
    let (da, db) = (off(curve.point(a)), off(curve.point(b)));
    let out: Vec<f64> = [(a, da), (b, db)]
        .iter()
        .filter(|(_, d)| d.abs() <= coin)
        .map(|&(s, _)| s)
        .collect();
    match curve.plane_crossings(t, o, n)? {
        0 => {}
        1 if da.signum() != db.signum() => {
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
            return Some(vec![0.5 * (lo + hi)]);
        }
        1 if !out.is_empty() => {}
        _ => return None,
    }
    Some(out)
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

/// The plane to read a cut against the cut `y` of a plane tool by, and whether the distance from it
/// is the distance from `y`'s line: on a planar face (`frame`) the upright plane through that line,
/// for the tool's own, leaning on the face, is near places far from its cut. Off a planar face
/// the tool's plane, which says no more than where its cut can be. `None` for another tool's cut,
/// and for a cut on a planar face that is no line (the tool lies in the face).
fn cut_plane(
    held: &[Option<Held<'_>>],
    y: &Cut,
    frame: Option<&Frame>,
) -> Option<((Point3, Vec3), bool)> {
    let tool = tool_plane(held, y)?;
    let Some(frame) = frame else {
        return Some((tool, false));
    };
    let Curve::Line(line) = &y.curve else {
        return None;
    };
    let n = frame.z().as_vec().cross(line.direction());
    let size = n.length();
    (size > 0.0).then(|| ((y.curve.point(y.t.min()), n * (1.0 / size)), true))
}

/// What the closed form says of where `c` and `d` cross: the points (each on both), from
/// one cut's curve against the plane of the other ([`cut_plane`]), or `Meet::Along` when they share a
/// stretch; `None` when neither pairing has a closed form. Where they start at one of `points`
/// together and the one is shown to stay within `coin` of the other from there to where it
/// crosses it ([`keeps_to`]), they share that stretch.
///
/// Near the other's plane is near the other only on a planar face, against the upright plane. On
/// any other face a stretch is shared where it is shown beside the other cut itself
/// ([`shared`]), and every crossing outside such a stretch is kept.
// perf: one more range of distances for each crossing of two cuts that end at one point, and off a
// planar face a proof along each stretch of a cut that lies in the other's plane.
#[allow(
    clippy::too_many_arguments,
    reason = "`crossed`'s tables and the work's limits"
)]
fn closed(
    held: &[Option<Held<'_>>],
    c: &Cut,
    d: &Cut,
    frame: Option<&Frame>,
    points: &[Point],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meet<Point3>>, BooleanError> {
    for (x, y) in [(c, d), (d, c)] {
        let Some(((o, n), upright)) = cut_plane(held, y, frame) else {
            continue;
        };
        let level = stays(&x.curve, x.t, (o, n), coin, budget, stop)?;
        if level && upright {
            // All of x is within the coincidence of y's line: they overlap where they share more
            // than an end (PF2809: a cut inside the other from a shared end has its middle
            // off the other's when it is the shorter); else they do not meet.
            return Ok(Some(if pieces_overlap(c, d, coin, budget, stop)? {
                Meet::Along
            } else {
                Meet::At(Vec::new())
            }));
        }
        let (along, whole) = if level {
            shared(x, y, coin, budget, stop)?
        } else {
            (Vec::new(), false)
        };
        if whole {
            return Ok(Some(Meet::Along));
        }
        let Some(roots) = plane_roots(&x.curve, x.t, o, n, coin) else {
            // All of y beside x leaves x no other place to meet it.
            if !along.is_empty() && shared(y, x, coin, budget, stop)?.1 {
                return Ok(Some(Meet::Along));
            }
            continue;
        };
        let (mut at, mut run) = (Vec::with_capacity(roots.len()), !along.is_empty());
        for s in roots {
            let p = x.curve.point(s);
            if along.iter().any(|a| a.min() <= s && s <= a.max())
                || !on_cut(y, p, coin, budget, stop)?
            {
                continue;
            }
            at.push(p);
            for (k, t) in x.ends.into_iter().flatten().zip([x.t.min(), x.t.max()]) {
                let apart = points.get(k).is_some_and(|q| q.at.distance(p) > coin);
                if apart
                    && y.ends.is_some_and(|e| e.contains(&k))
                    && let Some(over) = Extent1d::new(t.min(s), t.max(s))
                {
                    run |= keeps_to(x, over, y, coin, budget, stop)?;
                }
            }
        }
        return Ok(Some(if run { Meet::AlongTo(at) } else { Meet::At(at) }));
    }
    Ok(None)
}

/// The parameter in `c`'s span of its place nearest `p`.
fn foot_in(c: &Cut, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<f64, BooleanError> {
    let (lo, hi) = (c.t.min(), c.t.max());
    let mut best = param(c, p, budget, stop)?.clamp(lo, hi);
    // A place a rounding before a conic's start is read a whole turn on.
    for s in [lo, hi] {
        if c.curve.point(s).distance(p) < c.curve.point(best).distance(p) {
            best = s;
        }
    }
    Ok(best)
}

/// The error of a proof along a curve, as this module's.
fn of_curve(e: &scx_curve::CurveError) -> BooleanError {
    match e {
        scx_curve::CurveError::Exhausted(x) => BooleanError::of_budget(*x),
        scx_curve::CurveError::Stopped => BooleanError::Cancelled,
        _ => defect(),
    }
}

/// Whether all of `x` over `over` is shown to lie within `coin` of the cut `y`, its ends
/// included: of a straight cut by the hull's distance from the segment, of an arc by the circles' closed form, else
/// by a path of pairs along both ([`Curve::proved_along_paid`]). `false` proves nothing.
fn keeps_to(
    x: &Cut,
    over: Extent1d,
    y: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    pay(1, budget, stop)?;
    let (from, to) = (x.curve.point(over.min()), x.curve.point(over.max()));
    if let Curve::Line(_) = y.curve {
        if let Curve::Line(_) = x.curve {
            // The distance from a segment is convex: its most is at an end.
            return Ok(on_cut(y, from, coin, budget, stop)? && on_cut(y, to, coin, budget, stop)?);
        }
        let segment = [y.curve.point(y.t.min()), y.curve.point(y.t.max())];
        return (x.curve.near_segment(&over, segment, coin, budget, stop))
            .map(|d| d.is_some())
            .map_err(|e| of_curve(&e));
    }
    if let (Curve::Circle(a), Curve::Circle(b)) = (&x.curve, &y.curve)
        && circle_on_arc(a, over, b, y.t, coin)
    {
        return Ok(true);
    }
    // The places on `y` of the two ends. Where `y` closes, a place at its join is at both its ends,
    // and the middle tells which way the stretch runs.
    let (lo, hi) = (y.t.min(), y.t.max());
    let join = y.curve.point(lo);
    let closes = join.distance(y.curve.point(hi)) <= coin;
    let mut places = [Vec::new(), Vec::new()];
    for (out, p) in places.iter_mut().zip([from, to]) {
        out.push(foot_in(y, p, budget, stop)?);
        if closes && join.distance(p) <= coin {
            out.extend([lo, hi]);
        }
    }
    let middle = x.curve.point(over.min() + 0.5 * (over.max() - over.min()));
    let middle = foot_in(y, middle, budget, stop)?;
    let [starts, ends] = &places;
    for &a in starts {
        for &b in ends {
            if closes && !(a.min(b) < middle && middle < a.max(b)) {
                continue;
            }
            let (from, to) = ([over.min(), a], [over.max(), b]);
            if (x.curve)
                .proved_along_paid(&y.curve, from, to, coin, budget, stop)
                .map_err(|e| of_curve(&e))?
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether all of `x` over `over` is shown to lie within `coin` of one place of the cut `y`, the one
/// nearest `m`. It tells a stretch of a rounding's length, whose ends have one place on `y` and no path
/// along it. `false` proves nothing.
fn near_place(
    x: &Cut,
    over: Extent1d,
    y: &Cut,
    m: Point3,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let place = y.curve.point(foot_in(y, m, budget, stop)?);
    (x.curve.near_segment(&over, [place; 2], coin, budget, stop))
        .map(|d| d.is_some())
        .map_err(|e| of_curve(&e))
}

/// The stretches of `x` between its ends and the places of `y`'s ends on it that are shown to lie
/// within `coin` of `y` ([`keeps_to`]), and whether they are all of `x`. One whose start, middle and end
/// are within `coin` of each other is too small to be a stretch and is not listed, but it is shown near
/// `y` as the others are, or `x` is not all beside `y`: between three places a curve can go anywhere.
fn shared(
    x: &Cut,
    y: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Extent1d>, bool), BooleanError> {
    let mut breaks = vec![x.t.min(), x.t.max()];
    for u in [y.t.min(), y.t.max()] {
        let q = y.curve.point(u);
        if on_cut(x, q, coin, budget, stop)? {
            breaks.push(foot_in(x, q, budget, stop)?);
        }
    }
    breaks.sort_by(f64::total_cmp);
    let (mut out, mut whole) = (Vec::new(), true);
    for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
        let Some(over) = Extent1d::new(a, b).filter(|t| t.length() > 0.0) else {
            continue;
        };
        let [p, m, q] = [a, 0.5 * (a + b), b].map(|t| x.curve.point(t));
        let small = p.distance(m).max(p.distance(q)) <= coin;
        // The middle first: it tells most stretches that leave.
        let near = on_cut(y, m, coin, budget, stop)?
            && ((small && near_place(x, over, y, m, coin, budget, stop)?)
                || keeps_to(x, over, y, coin, budget, stop)?);
        if !near {
            whole = false;
        } else if !small {
            out.push(over);
        }
    }
    whole &= !out.is_empty();
    Ok((out, whole))
}

/// Whether `c` and `d` end at one point and are both shown to lie within `coin` of each other from there to
/// their meeting `p` ([`keeps_to`]): all of that is one place with the end, and a mark at `p` would part the
/// two again with a piece between them thinner than the coincidence. Two splines that leave a point beside
/// each other are met where they are nearest (#4954).
// perf: for a meeting of two cuts with an end in common, the place of their middle, and where that is near
// both, a proof along each.
fn beside_from_an_end(
    c: &Cut,
    d: &Cut,
    p: Point3,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(of_c), Some(of_d)) = (c.ends, d.ends) else {
        return Ok(false);
    };
    let from =
        |x: &Cut, high: bool, budget: &mut Budget| -> Result<Option<Extent1d>, BooleanError> {
            let at = foot_in(x, p, budget, stop)?;
            let end = if high { x.t.max() } else { x.t.min() };
            Ok(Extent1d::new(at.min(end), at.max(end)).filter(|t| t.length() > 0.0))
        };
    for (i, a) in of_c.into_iter().enumerate() {
        for (j, b) in of_d.into_iter().enumerate() {
            if a != b {
                continue;
            }
            pay(1, budget, stop)?;
            let (Some(tc), Some(td)) = (from(c, i == 1, budget)?, from(d, j == 1, budget)?) else {
                continue;
            };
            let middle = c.curve.point(0.5 * (tc.min() + tc.max()));
            if on_cut(d, middle, coin, budget, stop)?
                && keeps_to(c, tc, d, coin, budget, stop)?
                && keeps_to(d, td, c, coin, budget, stop)?
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `c` and `d`, found to share a stretch, are that stretch whole: the same ends
/// (or both a whole turn with none), and each shown to lie within `coin` of the other between its ends
/// ([`keeps_to`], else [`Curve::proved_near`]). The answer is the same whichever comes first.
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
    // Readings prove nothing, but one off the other settles it.
    for (x, y) in [(c, d), (d, c)] {
        for f in [0.25, 0.5, 0.75] {
            let s = x.t.min() + (x.t.max() - x.t.min()) * f;
            if !on_cut(y, x.curve.point(s), coin, budget, stop)? {
                return Ok(false);
            }
        }
    }
    if c.ends.is_none() {
        return Ok(shared(c, d, coin, budget, stop)?.1 && shared(d, c, coin, budget, stop)?.1);
    }
    // Both ways: one beside a part of the other leaves the rest of it unread.
    if keeps_to(c, c.t, d, coin, budget, stop)? && keeps_to(d, d.t, c, coin, budget, stop)? {
        return Ok(true);
    }
    // Each way with the balls round the other's ends, which are places of the other: in a ball round
    // its own end a cut is near itself, and may be farther than `coin` from the other.
    for (x, y) in [(c, d), (d, c)] {
        let balls = [y.t.min(), y.t.max()].map(|t| (y.curve.point(t), coin));
        let near = (x.curve).proved_near(&x.t, &y.curve, &y.t, coin, &balls, budget, stop);
        if !near.map_err(|e| of_curve(&e))? {
            return Ok(false);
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
    let mut walk = Walk::default();
    for (k, c) in cuts.iter().enumerate() {
        walk.on(1, budget, cx.stop)?;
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
                    (None, Curve::Circle(a), Curve::Circle(b)) => same_circle(a, b, zone),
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
                    None => {
                        match closed(held, c, d, frame.as_ref(), points, coin, budget, cx.stop)? {
                            Some(m) => m,
                            None => {
                                if let Some(m) =
                                    planar_meets(c, i, d, j, frame.as_ref(), budget, cx)?
                                {
                                    m
                                } else {
                                    let met = space_meets(c, d, coin, budget, cx.stop)?;
                                    let Some((m, o)) = met else {
                                        cx.stop.check()?;
                                        return Err(unsupported(SplitUnsupported::Crossing {
                                            tools: pair,
                                            face,
                                        }));
                                    };
                                    owed = owed.or(o);
                                    m
                                }
                            }
                        }
                    }
                };
                let at = match meet {
                    Meet::At(at) => {
                        let mut kept = Vec::with_capacity(at.len());
                        for p in at {
                            if !beside_from_an_end(c, d, p, coin, budget, cx.stop)? {
                                kept.push(p);
                            }
                        }
                        kept
                    }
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
                            banded: false,
                            crossed: 0.0,
                            inside: Vec::new(),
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
    at_ends(
        held,
        &cuts,
        &gone,
        by_face.values(),
        points,
        &mut marks,
        coin,
        budget,
        cx.stop,
    )?;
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
                        banded: false,
                        crossed: 0.0,
                        inside: Vec::new(),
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

/// The most pieces of a curve [`stays`] halves.
const STAY_HALVINGS: usize = 64;

/// Whether all of `curve` over `over` is shown to lie within `coin` of the plane through `o`
/// with unit normal `n`: by its closed form, or by its hull, halved where that is wider than the
/// curve. `false` where it leaves, and where [`STAY_HALVINGS`] don't settle it.
fn stays(
    curve: &Curve,
    over: Extent1d,
    (o, n): (Point3, Vec3),
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    pay(1, budget, stop)?;
    if let Some((lo, hi)) = distance_range(curve, over, o, n) {
        return Ok(lo >= -coin && hi <= coin);
    }
    if let Curve::Nurbs(spline) = curve {
        pay(spline.points().len() as u64, budget, stop)?;
        // All of it lies in the hull of its control points, its weights positive.
        let off = |&[x, y, z]: &[f64; 3]| (Point3::new(x, y, z) - o).dot(n).abs();
        if spline.points().iter().all(|p| off(p) <= coin) {
            return Ok(true);
        }
    }
    let Some(breaks) = curve.hull_breaks(over.min(), over.max()) else {
        return Ok(false);
    };
    let mut left: Vec<(f64, f64)> = breaks
        .iter()
        .copied()
        .zip(breaks.iter().copied().skip(1))
        .collect();
    if left.is_empty() {
        return Ok(false);
    }
    let mut halvings = 0;
    while let Some((a, b)) = left.pop() {
        pay(enclosure_units(curve), budget, stop)?;
        let Some((hull, off)) = curve.hull_points(a, b) else {
            return Ok(false);
        };
        let far = hull.iter().fold(0.0_f64, |m, &p| m.max((p - o).length()));
        let pad = off * 3.0_f64.sqrt() + gamma(8) * (far + o.to_vec().length());
        let near = |p: Point3| (p - o).dot(n).abs() + pad <= coin;
        if hull.iter().all(|&p| near(p)) {
            continue;
        }
        let mid = 0.5 * (a + b);
        if halvings == STAY_HALVINGS || mid <= a || mid >= b || !near(curve.point(mid)) {
            return Ok(false);
        }
        halvings += 1;
        left.extend([(a, mid), (mid, b)]);
    }
    Ok(true)
}

/// Each cut made by a plane is marked where an end of another tool's cut lies on it, within
/// `coin`, as [`planar_meets`] marks it on a planar face. Where two sheets of one level meet on
/// such a cut, the crossing is the end of both their cuts, and a rounding can put its root past
/// the one and before the other, so [`plane_roots`] has it in neither. An end beside a crossing
/// already marked is that crossing and not a second one where all of its own cut between them is
/// shown to lie within `coin` of the plane's cut ([`keeps_to`]); where that isn't shown, both are marked.
// perf: on a face cut by a plane and another tool, a unit for each distance of an end of another
// tool's cut from a plane's, and for each other place of a cut that ends on one. The entries of the
// lists read, every face's cuts, the ends, a cut's marks and the cuts that end at a point, are a
// unit for 64 ([`Walk`]).
#[allow(
    clippy::too_many_arguments,
    reason = "`crossed`'s tables and the work's limits"
)]
fn at_ends<'a>(
    held: &[Option<Held<'_>>],
    cuts: &[Cut],
    gone: &BTreeSet<usize>,
    faces: impl Iterator<Item = &'a Vec<usize>>,
    points: &[Point],
    marks: &mut [Vec<usize>],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut walk = Walk::default();
    for ks in faces {
        // The cuts a plane made, and whether another tool's cut is on the face with one.
        walk.on(ks.len(), budget, stop)?;
        let mut planes: Vec<(usize, &Cut, (Point3, Vec3))> = Vec::new();
        let (mut first, mut several) = (None, false);
        for &k in ks {
            stop.check()?;
            let Some(c) = cuts.get(k).filter(|_| !gone.contains(&k)) else {
                continue;
            };
            several |= *first.get_or_insert(c.tool) != c.tool;
            if let Some(plane) = tool_plane(held, c) {
                planes.push((k, c, plane));
            }
        }
        if planes.is_empty() || !several {
            continue;
        }
        // Each end: its point, the cuts that end there, and the parameter of each there.
        let mut ends: BTreeMap<usize, Vec<(usize, &Cut, f64)>> = BTreeMap::new();
        for &n in ks {
            stop.check()?;
            let Some(c) = cuts.get(n).filter(|_| !gone.contains(&n)) else {
                continue;
            };
            for (k, t) in c.ends.into_iter().flatten().zip([c.t.min(), c.t.max()]) {
                ends.entry(k).or_default().push((n, c, t));
            }
        }
        for (m, d, (o, normal)) in planes {
            // The points `d` has: its ends and its marks, those made here with them.
            let known = marks.get(m).ok_or_else(defect)?;
            walk.on(known.len(), budget, stop)?;
            stop.check()?;
            let mut met: BTreeSet<usize> = known.iter().copied().collect();
            met.extend(d.ends.into_iter().flatten());
            for (&k, at) in &ends {
                stop.check()?;
                walk.on(1, budget, stop)?;
                if met.contains(&k) {
                    continue;
                }
                let mut on = None;
                for (_, c, t) in at {
                    stop.check()?;
                    walk.on(1, budget, stop)?;
                    if c.tool == d.tool {
                        continue;
                    }
                    pay(1, budget, stop)?;
                    let p = c.curve.point(*t);
                    if (p - o).dot(normal).abs() <= coin {
                        on = Some(p);
                        break;
                    }
                }
                let Some(p) = on else {
                    continue;
                };
                let tip = |t: f64| d.ends.is_some() && d.curve.point(t).distance(p) <= coin;
                if tip(d.t.min()) || tip(d.t.max()) || !on_cut(d, p, coin, budget, stop)? {
                    continue;
                }
                if !beside(at, k, &met, points, marks, d, coin, budget, stop)? {
                    marks.get_mut(m).ok_or_else(defect)?.push(k);
                    met.insert(k);
                }
            }
        }
    }
    Ok(())
}

/// Whether one of the cuts `at` that end at the point `k` has another point of `met` on it, an end
/// or a mark, and is shown to stay within `coin` of the cut `d` from `k` to there.
#[allow(
    clippy::too_many_arguments,
    reason = "[`at_ends`]' tables and the work's limits"
)]
fn beside(
    at: &[(usize, &Cut, f64)],
    k: usize,
    met: &BTreeSet<usize>,
    points: &[Point],
    marks: &[Vec<usize>],
    d: &Cut,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for &(n, c, t) in at {
        // The other end by its own parameter: read back from its point, a rounding can turn it
        // a whole turn on, to this end.
        let other = (c.ends.into_iter().flatten().zip([c.t.min(), c.t.max()]))
            .filter(|&(j, _)| j != k)
            .map(|(j, s)| (j, Some(s)));
        let inside = marks.get(n).into_iter().flatten().map(|&j| (j, None));
        for (j, s) in other.chain(inside) {
            pay(1, budget, stop)?;
            if !met.contains(&j) {
                continue;
            }
            let s = if let Some(s) = s {
                s
            } else {
                let q = points.get(j).ok_or_else(defect)?.at;
                param(c, q, budget, stop)?.clamp(c.t.min(), c.t.max())
            };
            if let Some(over) = Extent1d::new(t.min(s), t.max(s))
                && keeps_to(c, over, d, coin, budget, stop)?
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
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
                union_find::join(&mut root, p, q);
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
        let r = union_find::root(&mut root, q);
        if r != q {
            let y = out.get(q).ok_or_else(defect)?;
            let to = more.entry(r).or_default();
            to.push((y.tool, y.tool_face));
            to.extend(y.also.iter().copied());
        }
    }
    let mut kept = Vec::with_capacity(out.len());
    for (q, mut c) in out.into_iter().enumerate() {
        if union_find::root(&mut root, q) != q {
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
    use scx_brep::Document;
    use scx_num::frame::Sense;
    use scx_nurbs::{KnotVector, NurbsCurve};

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

    fn places(ps: &[[f64; 3]]) -> Vec<Point> {
        let at = |&[x, y, z]: &[f64; 3]| Point {
            at: Point3::new(x, y, z),
            anchor: None,
            gap: 0.0,
            on: [Vec::new(), Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        ps.iter().map(at).collect()
    }

    fn a_cut(tool: usize, face: FaceId, curve: Curve, t: Extent1d, ends: [usize; 2]) -> Cut {
        Cut {
            tool,
            face,
            tool_face: face,
            also: Vec::new(),
            curve,
            t,
            contact: Contact::Transversal,
            ends: Some(ends),
            pcurve: None,
            gap: None,
            stated: None,
            sampled: None,
            near: Length::ZERO,
            near_faces: false,
            open: false,
        }
    }

    /// Many cuts that end at one point off a plane's cut: a unit for each there and for each at its far end, and
    /// one for 64 entries of the lists, the face's cuts, the ends and the cuts at each end.
    #[test]
    fn the_cuts_that_end_at_one_point_are_paid_for() {
        let doc = Document::default();
        let block =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc);
        let block = block.unwrap();
        let held = [Some(Held::Sheet(&block.body)), None];
        let bottom = block.faces.bottom;
        for n in [64_usize, 256] {
            let mut ps = vec![[-5.0, 0.0, 0.0], [5.0, 0.0, 0.0], [1.0, 0.0, 1.0]];
            ps.extend((0..n).map(|i| [f64::from(u32::try_from(i).unwrap()), 0.0, 2.0]));
            let points = places(&ps);
            let cut = |tool, [a, b]: [usize; 2]| {
                let (p, q) = (points[a].at, points[b].at);
                let line = Curve::Line(scx_curve::Line::new(p, q - p).unwrap());
                a_cut(tool, bottom, line, span(0.0, 1.0), [a, b])
            };
            let mut cuts = vec![cut(0, [0, 1])];
            cuts.extend((0..n).map(|i| cut(1, [2, 3 + i])));
            let ks: Vec<usize> = (0..=n).collect();
            let read = |budget: &mut Budget| {
                let mut marks = vec![Vec::new(); n + 1];
                let faces = core::iter::once(&ks);
                let (gone, stop) = (BTreeSet::new(), Stop::new());
                at_ends(
                    &held, &cuts, &gone, faces, &points, &mut marks, 1e-5, budget, &stop,
                )
            };
            let units = (2 * n + (n + 1 + n + 3 + 2 * n) / 64) as u64;
            let mut used = Budget::unlimited();
            read(&mut used).unwrap();
            assert_eq!(used.used(), units);
            assert!(read(&mut Budget::new(units)).is_ok());
            let short = read(&mut Budget::new(units - 1));
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        }
    }

    /// A half circle that starts and ends on a plane's cut meets it at both, wherever it starts on its
    /// circle: its start, read back from its point, can turn to its end.
    #[test]
    fn an_arc_with_both_ends_on_a_planes_cut_is_marked_at_both() {
        let doc = Document::default();
        let block =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc);
        let block = block.unwrap();
        let held = [Some(Held::Sheet(&block.body)), None];
        let bottom = block.faces.bottom;
        for deg in 1..=360 {
            let from = f64::from(deg).to_radians();
            // Upright, its start turned into the plane z = 0 of the bottom.
            let x = Vec3::new(scx_num::fmath::cos(from), 0.0, -scx_num::fmath::sin(from));
            let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, x).unwrap();
            let radius = Length::from_mm(2.0);
            let circle = scx_curve::Circle::new(frame, radius, Sense::Forward);
            let arc = Curve::Circle(circle.unwrap());
            let t = span(from, from + core::f64::consts::PI);
            let [p, q] = [t.min(), t.max()].map(|t| arc.point(t));
            assert!(p.z.abs() < 1e-12 && q.z.abs() < 1e-12, "{p:?} {q:?}");
            let line = scx_curve::Line::new(Point3::new(-5.0, 0.0, 0.0), Vec3::X).unwrap();
            let points = places(&[
                [-5.0, 0.0, 0.0],
                [5.0, 0.0, 0.0],
                [p.x, p.y, p.z],
                [q.x, q.y, q.z],
            ]);
            let cuts = [
                a_cut(0, bottom, Curve::Line(line), span(0.0, 10.0), [0, 1]),
                a_cut(1, bottom, arc, t, [2, 3]),
            ];
            let (mut marks, ks) = (vec![Vec::new(); 2], vec![0, 1]);
            at_ends(
                &held,
                &cuts,
                &BTreeSet::new(),
                core::iter::once(&ks),
                &points,
                &mut marks,
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(marks, [vec![2, 3], Vec::new()], "{deg}");
        }
    }

    /// A cut along x in a tool's plane, and two cuts of another tool that end on it at x = 1, on either side
    /// of that plane, no meeting known: the end is marked on the first. Where they end a hair off the plane and
    /// cross it a thousandth further on, a place already marked, the end is that place. All that is read is charged
    /// before it is, and a face with no plane's cut, or one tool's, pays for its list alone.
    #[test]
    fn an_end_on_a_planes_cut_is_marked_once() {
        let doc = Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let block = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc);
        let block = block.unwrap();
        let held = [Some(Held::Sheet(&block.body)), None];
        let bottom = block.faces.bottom;
        let on = |faces: &[Vec<usize>],
                  ps: &[[f64; 3]],
                  known: Vec<Vec<usize>>,
                  budget: &mut Budget,
                  stop: &Stop| {
            let points = places(ps);
            let cut = |tool, [a, b]: [usize; 2]| {
                let (p, q) = (points[a].at, points[b].at);
                let line = Curve::Line(scx_curve::Line::new(p, q - p).unwrap());
                a_cut(tool, bottom, line, span(0.0, 1.0), [a, b])
            };
            let cuts = [cut(0, [0, 1]), cut(1, [2, 3]), cut(1, [4, 2])];
            let mut marks = known;
            let gone = BTreeSet::new();
            // The stop is set between the first face and the second, where that is asked.
            let faces = faces.iter().enumerate().map(|(i, ks)| {
                if i == 1 {
                    stop.set();
                }
                ks
            });
            at_ends(
                &held, &cuts, &gone, faces, &points, &mut marks, 1e-5, budget, stop,
            )
            .map(|()| marks)
        };
        let all = [vec![0, 1, 2]];
        let run = |ps: &[[f64; 3]], known, budget: &mut Budget, stop: &Stop| {
            on(&all, ps, known, budget, stop)
        };
        let none = || vec![Vec::new(); 3];
        let (go, ample) = (Stop::new(), Budget::unlimited);
        let (from, to) = ([-5.0, 0.0, 0.0], [5.0, 0.0, 0.0]);
        let square = [from, to, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [1.0, 0.0, -1.0]];
        let mut used = ample();
        let want = vec![vec![2], Vec::new(), Vec::new()];
        assert_eq!(run(&square, none(), &mut used, &go).unwrap(), want);
        // The three ends of the other tool's cuts, and the far ends of the two that end at x = 1.
        assert_eq!(used.used(), 3 + 2);
        assert!(run(&square, none(), &mut Budget::new(5), &go).is_ok());
        for limit in 0..5 {
            let short = run(&square, none(), &mut Budget::new(limit), &go);
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{limit}"
            );
        }
        // No cut of a plane, and no other tool's beside one: a unit for 64 of the list, before it is read.
        for k in [1, 0] {
            let list = [vec![k; 640]];
            let mut used = ample();
            assert_eq!(on(&list, &square, none(), &mut used, &go).unwrap(), none());
            assert_eq!(used.used(), 10);
            let short = on(&list, &square, none(), &mut Budget::new(9), &go);
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        }
        // Stopped after the first of two faces: that one is paid, the other is not.
        let (mut used, late) = (ample(), Stop::new());
        let two = [vec![0, 1, 2], vec![0, 1, 2]];
        let stopped = on(&two, &square, none(), &mut used, &late);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        assert_eq!(used.used(), 5);
        let stop = Stop::new();
        stop.set();
        let stopped = run(&square, none(), &mut ample(), &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        // Falling 0.005 a millimetre: 5e-6 above the plane at x = 1, on it at 1.001.
        let down = |x: f64| [x, 0.0, 0.005 * (1.001 - x)];
        let slant = [
            from,
            to,
            down(1.0),
            down(3.0),
            down(-1.0),
            [1.001, 0.0, 0.0],
        ];
        let known = vec![vec![5], vec![5], Vec::new()];
        assert_eq!(
            run(&slant, known.clone(), &mut ample(), &go).unwrap(),
            known
        );
        assert_eq!(run(&slant, none(), &mut ample(), &go).unwrap(), want);
    }

    /// The cubic over `[0, 1]` with the poles (0, `ys[0]`), (1, `ys[1]`), (2, `ys[2]`), (3, `ys[3]`).
    fn cubic(ys: [f64; 4]) -> Curve {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let net = [0.0, 1.0, 2.0, 3.0].into_iter().zip(ys);
        let net = net.map(|(x, y)| [x, y, 0.0]).collect();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots.unwrap(), net, None).unwrap(),
        ))
    }

    /// A spline that starts beside the plane y = 0 and crosses it further on has the crossing, in both senses,
    /// however near the plane it is halfway there: the third is 1.09e-5 off at t = 0.1, 9.4e-6 at 0.25, and
    /// crosses at 0.5. Where it crosses nowhere it has the end.
    #[test]
    fn a_spline_that_starts_beside_a_plane_still_crosses_it_further_on() {
        let roots = |ys: [f64; 4]| match plane_roots(
            &cubic(ys),
            span(0.0, 1.0),
            Point3::ORIGIN,
            Vec3::Y,
            1e-5,
        ) {
            Some(at) => at,
            None => panic!("its crossings"),
        };
        // y = 3 t (1 - t)^2 - t^3 but for the hair: zero where 3 (1 - t)^2 = t^2.
        let far = 3.0_f64.sqrt() / (1.0 + 3.0_f64.sqrt());
        for (ys, want) in [
            ([1e-6, 1.0, 0.0, -1.0], far),
            ([1e-6, -1.0, -2.0, -3.0], 0.0),
            ([0.9e-5, 2e-5, -1.9e-5, -1.2e-5], 0.5),
        ] {
            let [a, b, c, d] = ys;
            for (ys, want) in [(ys, want), ([d, c, b, a], 1.0 - want)] {
                let at = roots(ys);
                assert!(
                    at.len() == 1 && (at[0] - want).abs() < 1e-4,
                    "{ys:?}: {at:?}"
                );
            }
        }
        assert_eq!(roots([1e-6, 1.0, 1.0, 1.0]), [0.0]);
    }

    /// A stretch is beside a plane only where all of it is: the cubic that is 9.4e-6 off halfway to its
    /// crossing and 1.09e-5 a fifth of the way is not, and is from 0.25 on. One whose poles are off, 1.2e-5,
    /// and that stays within 9e-6 is, by its halves. Each hull is charged, and a stop is heard.
    #[test]
    fn a_stretch_is_beside_a_plane_where_all_of_it_is() {
        let at = (Point3::ORIGIN, Vec3::Y);
        let read = |c: &Curve, t: Extent1d, budget: &mut Budget, stop: &Stop| {
            stays(c, t, at, 1e-5, budget, stop)
        };
        let yes =
            |c: &Curve, t: Extent1d| read(c, t, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let back = cubic([-1.2e-5, -1.9e-5, 2e-5, 0.9e-5]);
        let there = cubic([0.9e-5, 2e-5, -1.9e-5, -1.2e-5]);
        assert!(!yes(&there, span(0.0, 0.5)) && !yes(&back, span(0.5, 1.0)));
        assert!(yes(&there, span(0.25, 0.5)) && yes(&back, span(0.5, 0.75)));
        // Its height is 3.6e-5 t (1 - t), 9e-6 at the most.
        let bow = cubic([0.0, 1.2e-5, 1.2e-5, 0.0]);
        assert!(yes(&bow, span(0.0, 1.0)));
        let mut all = Budget::unlimited();
        read(&bow, span(0.0, 1.0), &mut all, &Stop::new()).unwrap();
        // One, the four poles, and more than one hull.
        assert!(all.used() > 1 + 4 + 1, "{}", all.used());
        assert!(
            read(
                &bow,
                span(0.0, 1.0),
                &mut Budget::new(all.used()),
                &Stop::new()
            )
            .is_ok()
        );
        for limit in 0..all.used() {
            let short = read(&bow, span(0.0, 1.0), &mut Budget::new(limit), &Stop::new());
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        }
        let stop = Stop::new();
        stop.set();
        let stopped = read(&bow, span(0.0, 1.0), &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    }

    /// A cut is beside another only where all of it is shown to be, over the other's span: a cubic with its peaks
    /// 1.013e-5 off a line and its quarters nearer is not, one 9.9e-6 off is, on a line and on the line's own
    /// cubic, and neither is past the line's end. An arc is beside the whole circle from any start, over its join
    /// too, and the circle is not beside the arc. What is charged is the least that does, and a stop is heard.
    #[test]
    fn a_cut_is_beside_another_where_all_of_it_is_over_the_others_span() {
        let face = FaceId::from_raw(0);
        let of = |curve: &Curve, t: Extent1d| a_cut(0, face, curve.clone(), t, [0, 1]);
        let read = |x: &Cut, y: &Cut, budget: &mut Budget, stop: &Stop| {
            keeps_to(x, x.t, y, 1e-5, budget, stop)
        };
        let yes = |x: &Cut, y: &Cut| read(x, y, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let all = span(0.0, 1.0);
        let wave = |p: f64| of(&cubic([0.0, p, -p, 0.0]), all);
        let (far, near) = (wave(3.51e-5), wave(3.42e-5));
        let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let level = cubic([0.0; 4]);
        for y in [of(&line, span(0.0, 3.0)), of(&level, all)] {
            assert!(!yes(&far, &y) && yes(&near, &y));
            assert!(!yes(&y, &far) && yes(&y, &near));
        }
        for y in [of(&line, span(0.0, 2.0)), of(&level, span(0.0, 0.7))] {
            assert!(!yes(&near, &y));
            let part = shared(&near, &y, 1e-5, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(part.unwrap().0.len(), 1);
        }
        let radius = Length::from_mm(5.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let round = scx_curve::Circle::new(frame, radius, Sense::Forward).unwrap();
        let round = Curve::Circle(round);
        let oval = scx_curve::Ellipse::new(frame, radius, Length::from_mm(3.0), Sense::Forward);
        let oval = Curve::Ellipse(oval.unwrap());
        for c in [round, oval] {
            for from in [-3.0, 0.0, 0.5, 5.0] {
                let arc = of(&c, span(from, from + 2.0));
                let turn = of(&c, span(1.0, 1.0 + core::f64::consts::TAU));
                let over = shared(&arc, &turn, 1e-5, &mut Budget::unlimited(), &Stop::new());
                assert!(over.unwrap().1, "{from}");
                assert!(!yes(&turn, &arc), "{from}");
            }
        }
        for y in [of(&line, span(0.0, 3.0)), of(&level, all)] {
            let mut used = Budget::unlimited();
            read(&near, &y, &mut used, &Stop::new()).unwrap();
            assert!(read(&near, &y, &mut Budget::new(used.used()), &Stop::new()).unwrap());
            for limit in 0..used.used() {
                let short = read(&near, &y, &mut Budget::new(limit), &Stop::new());
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{limit}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let stopped = read(&near, &y, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        }
    }

    /// The pieces of a square parted by `n` cuts from one point of its side to one of the other, in a draft: each
    /// between its neighbours, or the two beside the first cut and the one beyond the second traced as one,
    /// along both sides of the two.
    fn parted(n: usize, wrong: bool, doc: Document) -> (Draft, Vec<FaceId>) {
        use scx_brep::{EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
        let mut draft = Draft::new();
        let shell = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE));
        let shell = shell.unwrap();
        // Round from the left: the point there, the two corners above, the right, the two below.
        let at = [[0, 1], [0, 2], [2, 2], [2, 1], [2, 0], [0, 0]];
        let at = at.map(|[x, y]: [i32; 2]| Point3::new(x.into(), y.into(), 0.0));
        let v = at.map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap());
        let mut edge = |a: usize, b: usize| {
            let curve = Curve::Line(scx_curve::Line::new(at[a], at[b] - at[a]).unwrap());
            let interval = span(0.0, 1.0);
            let shape = EdgeShape::Curve { curve, interval };
            draft.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap()
        };
        let rim: Vec<EdgeId> = (0..6).map(|a| edge(a, (a + 1) % 6)).collect();
        let cuts: Vec<EdgeId> = (0..n).map(|_| edge(0, 3)).collect();
        let on = |es: &[EdgeId]| es.iter().map(|&e| (e, Sense::Forward)).collect::<Vec<_>>();
        let (above, below) = (on(&rim[..3]), on(&rim[3..]));
        let back = |k: usize| vec![(cuts[k], Sense::Reversed)];
        let mut loops = if wrong {
            // Over the top to the right, back on the first, and again below the second.
            let under = rim[3..].iter().rev().map(|&e| (e, Sense::Reversed));
            vec![[above, back(0), under.collect(), back(1)].concat()]
        } else {
            let first = [above, back(0)].concat();
            vec![first, [on(&cuts[n - 1..]), below].concat()]
        };
        for k in usize::from(wrong)..n - 1 {
            loops.push([on(&cuts[k..=k]), back(k + 1)].concat());
        }
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let surface = Surface::Plane(scx_surface::Plane::new(frame));
        let faces = loops.into_iter().map(|l| {
            let l = draft.exact_loops(&surface, &[l], &doc).unwrap();
            let face = FaceRecord::new(surface.clone(), [shell, shell], l);
            draft.add_face(face).unwrap()
        });
        let faces = faces.collect();
        (draft, faces)
    }

    /// The pieces of a square parted by 2 and by 100 cuts pass, and two cuts traced in the wrong order are refused by
    /// name. A unit for 64 of the cuts, the square's loop and sides, and the pieces, their loops and sides; each
    /// smaller grant is `Exhausted`. A stop is `Cancelled`, set before or as the pieces are asked for, with the
    /// count still to come: it never comes out as the refusal, nor is it missed on a small face.
    #[test]
    fn a_stop_during_the_count_of_the_pieces_is_not_a_refusal() {
        let doc = Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = scx_testkit::bodies::made::block(&frame, [Length::from_mm(3.0); 3], &doc);
        let body = body.unwrap().body;
        let face = body.faces().next().unwrap().id();
        for (n, wrong, units) in [
            (2_u32, false, (5 * 2 + 13) / 64),
            (2, true, (5 * 2 + 7) / 64),
            (100, false, (5 * 100 + 13) / 64),
            (100, true, (5 * 100 + 7) / 64),
        ] {
            let (draft, pieces) = parted(n as usize, wrong, doc);
            let line = scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap();
            let of = |tool| a_cut(tool, face, Curve::Line(line), span(0.0, 1.0), [0, 1]);
            let cuts: Vec<Cut> = (0..n as usize).map(|k| of(k % 2)).collect();
            let read = |budget: &mut Budget, stop: &Stop, late: bool| {
                let ask = |_| {
                    if late {
                        stop.set();
                    }
                    pieces.as_slice()
                };
                traced_as_it_lies(&body, &draft, ask, &cuts, budget, stop)
            };
            let told = |r: Result<(), BooleanError>| match r {
                Ok(()) => !wrong,
                Err(BooleanError::Unsupported(BooleanUnsupported::Split(
                    SplitUnsupported::Crossing { tools, face: f },
                ))) => wrong && tools == [0, 1] && f == face,
                Err(_) => false,
            };
            let mut used = Budget::unlimited();
            assert!(told(read(&mut used, &Stop::new(), false)), "{n} {wrong}");
            assert_eq!(used.used(), units, "{n} {wrong}");
            assert!(told(read(&mut Budget::new(units), &Stop::new(), false)));
            for limit in 0..units {
                let short = read(&mut Budget::new(limit), &Stop::new(), false);
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{limit}"
                );
            }
            let set = Stop::new();
            set.set();
            for (stop, late) in [(set, false), (Stop::new(), true)] {
                let stopped = read(&mut Budget::unlimited(), &stop, late);
                assert!(
                    matches!(stopped, Err(BooleanError::Cancelled)),
                    "{n} {wrong}"
                );
            }
        }
    }

    /// The cut that runs from the origin out by 2.9e-4 to one side and the other and is back on the x axis at `d`,
    /// then along it to 3: its start, the middle of the way to `d` and `d` are within 1e-5.
    fn hairpin(d: f64) -> Curve {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let out = [[0.0, 0.0], [d / 3.0, 0.001], [2.0 * d / 3.0, -0.001]];
        let on = [[d, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]];
        let net = out.into_iter().chain(on).map(|[x, y]| [x, y, 0.0]);
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, net.collect(), None).unwrap(),
        ))
    }

    /// The cut that runs from the origin out to 9.5e-6 and back to the x axis at `d`, then along it to 3, and the line from
    /// half of `d` on: at t = 0.45 the cut is 1.032e-5 from the line's start, its nearest place, though
    /// within 1e-5 of its own start. They are not one cut, whichever comes first and runs which way.
    #[test]
    fn a_cut_near_its_own_start_alone_is_not_beside_the_other() {
        let (d, h) = (9.99e-6, 12.8e-6);
        let out = [[0.0, 0.0], [0.005 * d, h], [0.010 * d, h]];
        let on = [[d, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]];
        let net = out.into_iter().chain(on).map(|[x, y]| [x, y, 0.0]);
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 5.0, 5.0, 5.0, 5.0];
        let knots = KnotVector::new(3, knots).unwrap();
        let bent = NurbsCurve::new(knots, net.collect(), None).unwrap();
        let bent = Curve::Nurbs(Arc::new(bent));
        let (from, to) = (Point3::new(0.5 * d, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0));
        let out = bent.point(0.45);
        assert!(out.distance(Point3::ORIGIN) < 1e-5 && out.distance(from) > 1.03e-5);
        let face = FaceId::from_raw(0);
        let bent = a_cut(0, face, bent, Extent1d::new(0.0, 5.0).unwrap(), [0, 1]);
        for (a, b, ends) in [(from, to, [0, 1]), (to, from, [1, 0])] {
            let line = Curve::Line(scx_curve::Line::new(a, b - a).unwrap());
            let line = a_cut(1, face, line, Extent1d::new(0.0, 1.0).unwrap(), ends);
            for (c, d) in [(&bent, &line), (&line, &bent)] {
                let one = same_stretch(c, d, 1e-5, &mut Budget::unlimited(), &Stop::new());
                assert!(!one.unwrap());
            }
        }
    }

    /// A stretch whose start, middle and end are beside each other can leave them between: the cut out by 2.9e-4 and back
    /// before the other cut's start is beside that from there on and not whole, and the two are not one
    /// cut, whichever comes first and runs which way. A level one that starts as far before is whole.
    /// What is charged is the least that does, and a stop is heard.
    #[test]
    fn a_hairpin_before_the_others_start_is_not_beside_it() {
        let face = FaceId::from_raw(0);
        let go = Stop::new();
        for d in [5e-6, 9e-6] {
            let bent = a_cut(0, face, hairpin(d), span(0.0, 2.0), [0, 1]);
            let (from, to) = (Point3::new(d, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0));
            let line = |a: Point3, b: Point3| Curve::Line(scx_curve::Line::new(a, b - a).unwrap());
            let start = Point3::ORIGIN;
            let level = a_cut(0, face, line(start, to), span(0.0, 1.0), [0, 1]);
            for (curve, ends) in [(line(from, to), [0, 1]), (line(to, from), [1, 0])] {
                let y = a_cut(1, face, curve, span(0.0, 1.0), ends);
                let read =
                    |x: &Cut, budget: &mut Budget, stop: &Stop| shared(x, &y, 1e-5, budget, stop);
                let (along, whole) = read(&bent, &mut Budget::unlimited(), &go).unwrap();
                assert!(!whole && along.len() == 1, "{d}: {along:?}");
                assert!((along[0].min() - 1.0).abs() < 1e-3, "{along:?}");
                let (along, whole) = read(&level, &mut Budget::unlimited(), &go).unwrap();
                assert!(whole && along.len() == 1, "{d}: {along:?}");
                for (a, b) in [(&bent, &y), (&y, &bent)] {
                    let one = same_stretch(a, b, 1e-5, &mut Budget::unlimited(), &go);
                    assert!(!one.unwrap(), "{d}");
                }
                assert!(same_stretch(&level, &y, 1e-5, &mut Budget::unlimited(), &go).unwrap());
                for x in [&bent, &level] {
                    let mut used = Budget::unlimited();
                    let want = read(x, &mut used, &go).unwrap();
                    let least = read(x, &mut Budget::new(used.used()), &go).unwrap();
                    assert_eq!(least, want);
                    for limit in 0..used.used() {
                        let short = read(x, &mut Budget::new(limit), &go);
                        assert!(
                            matches!(short, Err(BooleanError::Exhausted { .. })),
                            "{limit}"
                        );
                    }
                    let stop = Stop::new();
                    stop.set();
                    let stopped = read(x, &mut Budget::unlimited(), &stop);
                    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
                }
            }
        }
    }

    fn span(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap()
    }

    /// A join that runs a millimetre away and comes back: x = 4 t (1 - t),
    /// y = x (2 t - 1) + t coin / 2, so its points at t = 0 and t = 1 are half a coincidence
    /// apart. Where the tool holds it only past one of them, before, after or on both sides,
    /// the ends of the gap meet and the join between them is off the tool: not covered, run
    /// either way. All of it held, and a whole circle, are.
    #[test]
    fn a_join_that_leaves_and_comes_back_is_not_covered_by_its_ends() {
        let coin = 1e-5;
        // The cubic a + b t + c t^2 + d t^3 over [lo, hi] by its polar form's values.
        let (lo, hi) = (-0.25_f64, 1.25_f64);
        let polar = |[a, b, c, d]: [f64; 4], [r, s, t]: [f64; 3]| {
            a + b * (r + s + t) / 3.0 + c * (r * s + r * t + s * t) / 3.0 + d * r * s * t
        };
        let points: Vec<[f64; 3]> = [[lo, lo, lo], [lo, lo, hi], [lo, hi, hi], [hi, hi, hi]]
            .into_iter()
            .map(|at| {
                [
                    polar([0.0, 4.0, -4.0, 0.0], at),
                    polar([0.0, -4.0 + coin / 2.0, 12.0, -8.0], at),
                    0.0,
                ]
            })
            .collect();
        let curve = |points: Vec<[f64; 3]>| {
            let knots = KnotVector::new(3, [vec![lo; 4], vec![hi; 4]].concat()).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
        };
        let forth = curve(points.clone());
        // `forth` at 1 - t
        let back = curve(points.into_iter().rev().collect());
        assert!(forth.point(0.0).distance(forth.point(1.0)) <= coin);
        assert!((forth.point(0.5).x - 1.0).abs() < 1e-12);
        let (before, after) = (span(lo, 0.0), span(1.0, hi));
        for c in [&forth, &back] {
            // The gap leads, trails, and is inside.
            assert_eq!(covered(c, span(0.0, hi), &[after], coin), None);
            assert_eq!(covered(c, span(lo, 1.0), &[before], coin), None);
            assert_eq!(covered(c, span(lo, hi), &[before, after], coin), None);
        }
        let all = span(0.0, hi);
        // A stretch whose ends meet is not nothing: with it the join is covered, in its parts.
        let held = [span(0.0, 1.0), after];
        let parts = vec![(held[0], vec![0]), (held[1], vec![1])];
        assert_eq!(covered(&forth, all, &held, coin), Some(parts));
        // A gap the curve does stay in is none.
        let near = [span(0.0, 0.5), span(0.5 + 1e-7, hi)];
        assert_eq!(covered(&forth, all, &near, coin).map(|p| p.len()), Some(2));
        let round = Curve::Circle(
            scx_curve::Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(5.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let turn = span(0.0, core::f64::consts::TAU);
        assert_eq!(
            covered(&round, turn, &[turn], coin),
            Some(vec![(turn, vec![0])])
        );
        let short = span(0.0, core::f64::consts::PI);
        assert_eq!(covered(&round, turn, &[short], coin), None);
    }

    /// In units of the coincidence r the join x = 4.2 t^2 - 3.4 t, y = 0.3 t, held over [1, 2]:
    /// all of [0, 1] is within r of its unheld end t = 0, but at t = 0.4 it is 1.49 r in x from
    /// the held tip and from all the tool holds. Not covered, whichever way it runs. With
    /// [-0.5, 0] held as well, t = 0 is a held tip, near all of the gap: covered, both ways.
    #[test]
    fn a_gap_is_read_from_a_held_tip_whichever_way_the_join_runs() {
        let r = 1e-5;
        let (lo, hi) = (-0.5_f64, 2.0_f64);
        let x = |s: f64, t: f64| r * (4.2 * s * t - 3.4 * 0.5 * (s + t));
        let y = |s: f64, t: f64| r * 0.3 * 0.5 * (s + t);
        let points: Vec<[f64; 3]> = [(lo, lo), (lo, hi), (hi, hi)]
            .into_iter()
            .map(|(s, t)| [x(s, t), y(s, t), 0.0])
            .collect();
        let curve = |points: Vec<[f64; 3]>| {
            let knots = KnotVector::new(2, [vec![lo; 3], vec![hi; 3]].concat()).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
        };
        let forth = curve(points.clone());
        // `forth` at 1.5 - t
        let back = curve(points.into_iter().rev().collect());
        assert!(forth.stays_within(0.0, 1.0, forth.point(0.0), r));
        assert!(forth.point(0.4).distance(forth.point(1.0)) > 1.4 * r);
        let (tail, head) = (span(1.0, hi), span(lo, 0.0));
        assert_eq!(covered(&forth, span(0.0, hi), &[tail], r), None);
        let (tail_back, head_back) = (span(lo, 0.5), span(1.5, hi));
        assert_eq!(covered(&back, span(lo, 1.5), &[tail_back], r), None);
        let all = span(lo, hi);
        assert_eq!(
            covered(&forth, all, &[tail, head], r),
            Some(vec![(head, vec![1]), (tail, vec![0])])
        );
        assert_eq!(
            covered(&back, all, &[tail_back, head_back], r),
            Some(vec![(tail_back, vec![0]), (head_back, vec![1])])
        );
    }

    /// In units of the coincidence, a straight join over [0, 20] held over [0, 8] and [11.75, 20]
    /// and between them by three stretches that overlap, or by one: every part between is
    /// shorter than the coincidence, and each stays, with what holds it.
    #[test]
    fn a_held_part_stays_however_short() {
        let r = 1e-5;
        let line = scx_curve::Line::new(Point3::ORIGIN, Vec3::X * r).unwrap();
        let line = Curve::Line(line);
        let all = span(0.0, 20.0);
        let (from, to) = (span(0.0, 8.0), span(11.75, 20.0));
        let three = [
            from,
            span(8.0, 10.25),
            span(8.75, 11.0),
            span(9.5, 11.75),
            to,
        ];
        assert_eq!(
            covered(&line, all, &three, r),
            Some(vec![
                (from, vec![0]),
                (span(8.0, 8.75), vec![1]),
                (span(8.75, 9.5), vec![1, 2]),
                (span(9.5, 10.25), vec![1, 2, 3]),
                (span(10.25, 11.0), vec![2, 3]),
                (span(11.0, 11.75), vec![3]),
                (to, vec![4]),
            ])
        );
        let middle = span(8.0, 11.75);
        assert_eq!(
            covered(&line, all, &[from, middle, to], r),
            Some(vec![(from, vec![0]), (middle, vec![1]), (to, vec![2])])
        );
        // Held by none, 3.75 of it is no small gap.
        assert_eq!(covered(&line, all, &[from, to], r), None);
    }

    /// A join lying on a tool along the tool's own free edge owes what each side does: the
    /// target's sampled place on the face, and the samples or the retry its run along the
    /// tool's edge rests on; both reach the lines a result is parted along, whichever stretch
    /// they came with.
    #[test]
    fn a_join_owes_for_its_place_and_for_its_run_along_the_tools_edge() {
        let doc = Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let block = scx_testkit::bodies::made::block(&frame, [Length::from_mm(1.0); 3], &doc);
        let block = block.unwrap().body;
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let net = scx_nurbs_surface::NurbsSurface::new(
            knots(),
            knots(),
            scx_nurbs_surface::Net::new(2, 2, net).unwrap(),
            None,
        );
        let by = Surface::Nurbs(Arc::new(net.unwrap()));
        let (tool, tool_face) = iso_tool::sheet(&by, doc).unwrap().unwrap();
        let free = tool.edges().next().unwrap();
        assert_eq!(free.fins().len(), 1);
        let free = free.id();
        let join = block.edges().next().unwrap();
        let EdgeShape::Curve { interval, .. } = join.shape() else {
            panic!("a line");
        };
        let (t, edge) = (*interval, join.id());
        let half = t.min() + 0.5 * (t.max() - t.min());
        let lying = |t: Extent1d, along: Option<EdgeId>| crate::faceface::Lying {
            side: Side::A,
            edge,
            face: tool_face,
            t,
            along,
            ends: [0, 1],
        };
        let asked: BTreeSet<FaceId> = block.faces().map(scx_brep::Face::id).collect();
        let ops = Operands {
            a: &block,
            b: &tool,
        };
        let mut ff = FaceFace {
            lying: vec![
                lying(span(t.min(), half), Some(free)),
                lying(span(half, t.max()), None),
            ],
            ..FaceFace::default()
        };
        ff.ranged.insert((Side::A, edge));
        ff.runs.insert((Side::B, free));
        ff.retried.insert((Side::B, free));
        // What was left undecided of the join itself says nothing of the tool's edge.
        ff.undecided.insert((Side::A, edge));
        let own = own_joins(ops, &ff, &asked, 0).unwrap();
        let both = BTreeSet::from([Owed::CoincidentRange, Owed::RunAlongSampled, Owed::PinRetry]);
        let place = BTreeSet::from([Owed::CoincidentRange]);
        let got: Vec<_> = own.iter().map(|o| (o.cut.open, o.owes.clone())).collect();
        assert_eq!(got, [(true, both.clone()), (false, place)]);

        let same = || {
            let (body, changes) = block.edit().finish(&doc).map_err(|u| u.cause).unwrap();
            Done::new(body, changes, Report::empty(0))
        };
        // An open part and one that is not stay two; the same face over both is one line.
        let lines = own_lines(&same(), &own, 1e-5);
        assert_eq!(lines.len(), 2);
        ff.lying = vec![
            lying(span(t.min(), half), None),
            lying(span(half, t.max()), None),
            lying(t, Some(free)),
        ];
        let own = own_joins(ops, &ff, &asked, 0).unwrap();
        let lines = own_lines(&same(), &own, 1e-5);
        assert_eq!(lines.len(), 1);
        let (e, line) = &lines[0];
        assert_eq!((*e, line.cut.t, line.cut.open), (edge, t, false));
        assert_eq!(line.owes, both);
        // What holds a part shorter than the coincidence is a line there still, with its debt.
        let at = |f: f64| t.min() + f * (t.max() - t.min());
        let coin = 0.05 * join.start().point().distance(join.end().point());
        ff.lying = vec![
            lying(span(t.min(), at(0.4)), None),
            lying(span(at(0.4), at(0.42)), Some(free)),
            lying(span(at(0.42), t.max()), None),
        ];
        let own = own_joins(ops, &ff, &asked, 0).unwrap();
        let lines = own_lines(&same(), &own, coin);
        let got: Vec<_> = lines.iter().map(|l| (l.1.cut.t, l.1.cut.open)).collect();
        let parts = [
            (span(t.min(), at(0.4)), false),
            (span(at(0.4), at(0.42)), true),
            (span(at(0.42), t.max()), false),
        ];
        assert_eq!(got, parts);
        assert_eq!(lines[1].1.owes, both);
        // Held by nothing, it is in neither line beside it, though both are on one face.
        ff.lying.remove(1);
        let own = own_joins(ops, &ff, &asked, 0).unwrap();
        let lines = own_lines(&same(), &own, coin);
        let got: Vec<_> = lines.iter().map(|l| (l.1.cut.t, l.1.cut.open)).collect();
        assert_eq!(got, [parts[0], parts[2]]);
        // Half of the join alone is no line.
        ff.lying.truncate(1);
        let own = own_joins(ops, &ff, &asked, 0).unwrap();
        assert!(own_lines(&same(), &own, 1e-5).is_empty());
    }
}
