// Written for solidcorex. Apache-2.0.
//! Stage 6, second half: select and build (BO4, 72 §5.4 steps 6 and 7, §14.29).
//!
//! - **Select.** Each piece is kept or dropped by its class and the [`Rule`] (BO25: the
//!   cells' membership; [`cells::pick`]); a piece kept with its material on the wrong
//!   side is turned over (its sides swapped), and a wall or lamina the rule's faces keep
//!   has one kind on both sides.
//! - **Merge.** Two kept faces meeting at an edge only they bound are one face where they
//!   are pieces of one operand face (a cut the selection left with one face each side, or
//!   a seam the trace crossed), or lie on one surface with their material on one side
//!   (coplanar faces of the two operands, a flat NURBS face beside a plane it is proved to
//!   lie in among them, the plane staying). The edges inside a merged face go: its loops
//!   are walked across them. A merged face of one operand face keeps its pcurves; one of
//!   two surfaces has its loops written exact on the survivor's.
//! - **Vertices.** An edge no kept face bounds goes, and a vertex no edge ends at; a
//!   vertex left between two edges on one curve, bounding the same faces, goes too: the
//!   edges are one, whichever way each is stored (lines and circles; PF904). Two circles that
//!   are one circle in two frames are one curve.
//! - **Shells.** Each set of kept faces connected across edges two faces bound bounds one
//!   solid region, with a shell on each side: the shells of its lowest face of `a` where it
//!   has one, else new ones; the void one starts in the outside, whatever it bounded in `a`.
//!   An edge more than two bound (the result touching itself or
//!   another lump along a line) has its fins put in radial order, and the shells meeting
//!   across each of its sectors are one ([`pinch`]). With more than one set, each shell
//!   then goes to its region by its volume's sign and the shells holding it: a cavity's
//!   wall to the lump round it, a lump inside a cavity to that cavity's void. A result
//!   with walls or laminas has its shells from [`cells::shells`] instead.
//! - **Touches.** Where the operands touch at a point inside a face of each and both faces
//!   keep a piece there, each such piece gets a point loop at the touch's vertex
//!   ([`cells::touches`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{MergeFaces, Raise, Removal, Removed, Warning, WarningKind};
use scx_brep::pcurve::moved_by_periods;
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    FaceSide, Fin, FitCause, KeptUses, LoopRecord, Origin, PcurveWriteError, RegionId, ShellId,
    ShellRecord, UseGeom, UvSide, VertexId, turns_past_check,
};
use scx_curve::Curve;
use scx_curve::circle_gap::same_circle;
use scx_mass::Sign;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Surface};

use crate::cells::{self, Labels, Membership, Partner, Rule, pick};
use crate::classify::{Class, Classes, Joins, material_back};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, poles};
use crate::geom::{Operands, Side, passes_within, recorded};
use crate::imprint::{Imprint, loops_error, on_loop, pole_use};
use crate::pinch;

mod handles;
mod lens;
mod run_on;

/// Two uses' middles closer than this in uv are one place: a cut, not a seam.
const SAME_UV: f64 = 1e-7;

/// Faces whose normals at a shared edge are further apart than 60 degrees (or nearer than
/// 120) are not on one surface, which the merge then need not test.
const PARALLEL: f64 = 0.5;

/// A kept face: its operand face, whether its material is behind it, and, for a wall or a
/// lamina, the one kind both its sides are (solid for a wall, void for a lamina). A wall
/// or lamina is kept facing as its operand face did: `back` is that face's material side.
#[derive(Debug, Clone, Copy)]
struct Kept {
    side: Side,
    of: FaceId,
    back: bool,
    both: Option<bool>,
    /// The cells on its (front, back) sides.
    cells: [Membership; 2],
}

impl Kept {
    /// Whether its (front, back) sides are solid.
    const fn solid(self) -> [bool; 2] {
        match self.both {
            Some(s) => [s, s],
            None => [!self.back, self.back],
        }
    }
}

/// A built result, with the cell each region is when asked for.
pub(crate) struct Built {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    pub(crate) cells: Option<BTreeMap<RegionId, Membership>>,
    /// What the build says besides: each lens it collapsed (PF2204), each face of a film it
    /// left out (PF2783).
    pub(crate) warnings: Vec<Warning>,
    /// The edges whose accuracy a collapsed lens raised.
    pub(crate) raised: Vec<Raise>,
    /// Each face of `body` that is a piece of one operand face alone, with that face: every
    /// kept face but a merge's survivor (research 101).
    pub(crate) origins: BTreeMap<FaceId, (Side, FaceId)>,
}

/// The kept piece of `side`'s face `of` that loses the tangent contact `e`, if one does:
/// no kept piece of `of` is cut by `e`, yet one runs across `e`'s midpoint (inside it, or
/// too near its boundary to tell). Where the pieces of `of` round `e` are all dropped (a
/// cell's wall, or a face coincident with a kept face of the other side, in a walls
/// build), the result has no face of `of` there to lose the contact in.
fn loses(
    m: &Imprint,
    e: EdgeId,
    side: Side,
    of: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, BooleanError> {
    let pieces: Vec<_> = m
        .pieces
        .get(&(side, of))
        .into_iter()
        .flatten()
        .filter_map(|&p| m.draft.face(p))
        .collect();
    if pieces
        .iter()
        .any(|f| f.uses().any(|u| u.record().edge == e))
    {
        return Ok(None);
    }
    let Some(EdgeShape::Curve { curve, interval }) =
        m.draft.edge(e).and_then(scx_brep::Edge::shape)
    else {
        return Err(defect());
    };
    let at = curve.point(0.5 * (interval.min() + interval.max()));
    for view in pieces {
        let domain = view.uv_box();
        let uv = view
            .surface()
            .invert(at, None, domain.as_ref(), budget, stop)
            .map_err(|_| defect())?
            .foot()
            .at;
        if !matches!(view.contains_uv(uv), Some(UvSide::Outside)) {
            return Ok(Some(view.id()));
        }
    }
    Ok(None)
}

/// Keeps the tangent contact `e` that piece `p` would lose (research 75, `BO31b`) as a slit in `p`: `e`
/// used both ways, either as a loop of its own (both ends inside `p`) or spliced into the
/// loop that passes its one end on `p`'s boundary. `e` then bounds `p` twice beside the
/// other side's two faces, the edge of four fins in radial order that D5 builds and the
/// seam case already gives (75 BO31 as built): where the line lies no longer decides the
/// outcome. `false` where the slit has no such place (both ends on `p`'s boundary, an end
/// it passes twice, a closed `e`) or no exact pcurve on `p`: the contact is then refused.
fn slit(
    m: &mut Imprint,
    e: EdgeId,
    p: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(edge) = m.draft.edge(e) else {
        return Err(defect());
    };
    let ends = edge.geometry().ends;
    let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
        return Err(defect());
    };
    if ends[0] == ends[1] {
        return Ok(false);
    }
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let face = m.draft.face(p).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let periods = {
        let d = surface.domain();
        [d.u.period(), d.v.period()]
    };
    // The loops' uses passing each end: (loop, the use that arrives there).
    let mut arrive: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
    for (l, lp) in face.record().loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let g = m.draft.edge(u.edge).ok_or_else(defect)?.geometry();
            let to = g.end(u.sense);
            for (k, v) in ends.iter().enumerate() {
                if to == *v {
                    arrive.get_mut(k).ok_or_else(defect)?.push((l, i));
                }
            }
        }
    }
    let [a0, a1] = &arrive;
    // Out from the boundary end and back, or both ways from the start for a loop alone.
    let (seq, at) = match (a0.as_slice(), a1.as_slice()) {
        ([], []) => ([(e, Sense::Forward), (e, Sense::Reversed)], None),
        ([at], []) => ([(e, Sense::Forward), (e, Sense::Reversed)], Some(*at)),
        ([], [at]) => ([(e, Sense::Reversed), (e, Sense::Forward)], Some(*at)),
        _ => return Ok(false),
    };
    // A contact off the face within the coincidence (a cylinder sunk 1e-5 into a flat face:
    // its tangent line stands the tolerance off the face, no exact pcurve) is fitted as the
    // loops writer fits any edge with none (`write_loops`, BO24), and kept only where every
    // span is proved within the edge's reach plus the zone, as [`crate::imprint::certified`]
    // accepts a fit.
    let loops = [seq.to_vec()];
    let mut written = match m.draft.exact_loops(&surface, &loops, &doc) {
        Ok(w) => w,
        Err(PcurveWriteError::NeedsFit { .. }) => {
            match m
                .draft
                .fitted_loops(&surface, &loops, &[], &doc, m.proofs, budget, stop)
            {
                Ok((w, fit)) if fit.iter().all(|u| u.proved && u.raise.is_none()) => w,
                // A fit's budget running out is the Boolean's, and a stop its cancel.
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(x),
                    ..
                }) => return Err(BooleanError::of_budget(x)),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => return Ok(false),
            }
        }
        Err(_) => return Ok(false),
    };
    let Some(mut lr) = written.pop() else {
        return Err(defect());
    };
    // Where the slit's uv must start: the arriving use's end, or for a loop alone the
    // face's own uv of the contact's middle.
    let (want, got) = if let Some((l, i)) = at {
        let u = face
            .record()
            .loops
            .get(l)
            .and_then(|lp| lp.uses.get(i))
            .ok_or_else(defect)?;
        (use_end(u, true), lr.uses.first().map(|u| use_end(u, false)))
    } else {
        let domain = face.uv_box();
        let uv = surface
            .invert(mid, None, domain.as_ref(), budget, stop)
            .map_err(|_| defect())?
            .foot()
            .at;
        let half = lr.uses.first().and_then(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                Some(curve.point(0.5 * (interval.min() + interval.max())))
            }
            UseGeom::Point(_) => None,
        });
        (uv, half)
    };
    let got = got.ok_or_else(defect)?;
    let shift = [
        periods[0].map_or(0.0, |t| ((want.x - got.x) / t).round()),
        periods[1].map_or(0.0, |t| ((want.y - got.y) / t).round()),
    ];
    if shift != [0.0, 0.0] {
        for u in &mut lr.uses {
            let Some(g) = moved_by_periods(&surface, &u.geom, shift) else {
                return Ok(false);
            };
            u.geom = g;
        }
    }
    budget.charge(1)?;
    m.draft
        .edit_face(p, |r| match at {
            None => r.loops.push(lr),
            Some((l, i)) => {
                if let Some(lp) = r.loops.get_mut(l) {
                    let tail = lp.uses.split_off(i + 1);
                    lp.uses.append(&mut lr.uses);
                    lp.uses.extend(tail);
                }
            }
        })
        .ok_or_else(defect)?;
    Ok(true)
}

/// Selects, merges and finishes `m`'s draft for `rule`, `a`'s regions the cells `labels`
/// says; with the cell of each of the result's regions where `cells` (a selection whose
/// regions are each one cell: the merge's walls). A defect after a point was placed on a
/// curved NURBS edge through its foot is refused at that edge ([`FaceFace::after_feet`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn build(
    ops: Operands<'_>,
    m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    across: MergeFaces,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, BooleanError> {
    selected(
        ops, m, ff, cls, rule, labels, cells, across, doc, budget, stop,
    )
    .map_err(|e| ff.after_feet(e))
}

/// The partner of `side`'s lone piece `f` (a piece of its face `of`) found on the other
/// operand's face `g` ([`Labels::kept_patch`], [`Labels::kept_patch_of_a`]): the one piece
/// of `g` across an edge of `f` that is no coincident piece itself (one that is stands for
/// another place). `None` (the piece keeps its rule from before) where there is no such piece
/// or more than one, and where the two faces' surfaces are not of other analytic kinds
/// ([`other_kinds`]): the pin takes only such a pair for a tangent patch.
fn partner(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    side: Side,
    (f, of): (FaceId, FaceId),
    g: FaceId,
) -> Result<Option<FaceId>, BooleanError> {
    let (Some(mine), Some(theirs)) = (ops.of(side).face(of), ops.of(side.other()).face(g)) else {
        return Err(defect());
    };
    if !other_kinds(mine.surface(), theirs.surface()) {
        return Ok(None);
    }
    let face = m.draft.face(f).ok_or_else(defect)?;
    let mut partners = BTreeSet::new();
    for u in face.uses() {
        let edge = m.draft.edge(u.record().edge).ok_or_else(defect)?;
        for fin in edge.fins() {
            let p = fin.face;
            if cls.owner.get(&p) == Some(&(side.other(), g))
                && !matches!(cls.class.get(&p), Some(Class::On { .. }))
            {
                partners.insert(p);
            }
        }
    }
    Ok(match partners.into_iter().collect::<Vec<_>>()[..] {
        [p] => Some(p),
        _ => None,
    })
}

/// Whether two surfaces are of other analytic kinds, which coincide only over a patch where
/// they stay within coincidence: plane, cylinder or cone, sphere or torus (the two a torus with
/// no hole joins), each its own; a NURBS or procedural surface is of no kind. The pin's
/// `Surface::is_other_analytic_kind`.
pub(crate) fn other_kinds(s: &Surface, t: &Surface) -> bool {
    let rank = |s: &Surface| match s {
        Surface::Plane(_) => Some(0_u8),
        Surface::Cylinder(_) | Surface::Cone(_) => Some(1),
        Surface::Sphere(_) | Surface::Torus(_) => Some(2),
        _ => None,
    };
    rank(s).zip(rank(t)).is_some_and(|(a, b)| a != b)
}

/// [`build`], a defect as it is.
#[allow(clippy::too_many_arguments)]
fn selected(
    ops: Operands<'_>,
    mut m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    across: MergeFaces,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, BooleanError> {
    let mut kept: BTreeMap<FaceId, Kept> = BTreeMap::new();
    // A lone piece on a face of the other operand goes by its partner's selection, so after
    // it (partners are never lone). Where the other operand has a lone piece of that face
    // lying on the piece's own face, the two are copies of each other, a coincident pair:
    // `a`'s copy goes by the pair's rule ([`Labels::sides`]) and `b`'s goes, as for any
    // coincident pair (PF1156: the screw's inner wall and the block's face
    // touching it each leave a sliver on the other).
    let copied = |f: &FaceId, g: FaceId| {
        cls.owner.get(f).is_some_and(|&(side, of)| {
            cls.lying
                .iter()
                .any(|(h, &k)| k == of && cls.owner.get(h) == Some(&(side.other(), g)))
        })
    };
    let lone = |f: &FaceId| cls.lying.get(f).is_some_and(|&g| !copied(f, g));
    // Each one's partner, read before the selection removes the pieces it drops.
    let mut partners: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (&f, &g) in &cls.lying {
        let Some(&(side, of)) = cls.owner.get(&f) else {
            continue;
        };
        if lone(&f)
            && let Some(p) = partner(ops, &m, cls, side, (f, of), g)?
        {
            partners.insert(f, p);
        }
    }
    // PF2783: each lone piece lying on a face of the other side, and each strip, read before
    // the selection removes it: where it is a side of a film, its vertices and its area.
    // A strip's pair of pieces ([`Classes::strips`]) is asked the same way, at `a`'s piece.
    let strips = cls.strips.iter().filter_map(|&[pa, pb]| {
        let &(_, g) = cls.owner.get(&pb)?;
        Some((pa, g))
    });
    let mut lone_pieces = Vec::new();
    for (f, g) in cls.lying.iter().map(|(&f, &g)| (f, g)).chain(strips) {
        let (Some(&(side, of)), Some(face)) = (cls.owner.get(&f), m.draft.face(f)) else {
            continue;
        };
        let at = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .filter_map(scx_brep::Use::start)
            .map(scx_brep::Vertex::point)
            .collect();
        let area = face.uv_box().map_or(f64::INFINITY, |b| {
            crate::removed::area_over(face.surface(), b)
        });
        let faces = match side {
            Side::A => [of, g],
            Side::B => [g, of],
        };
        lone_pieces.push(crate::removed::Lone {
            faces,
            of_a: side == Side::A,
            at,
            area,
        });
    }
    // PF2819: each lens at a touch or tangent line the selection leaves out, with the pieces
    // of its two faces whose uv boxes hold the contact (every piece of a face where none
    // does), read before the selection removes them.
    let mut lenses: Vec<(crate::removed::Lens, Vec<FaceId>)> = Vec::new();
    for lens in crate::removed::lenses(ops, ff, rule, labels, budget, stop)? {
        let mut named = Vec::new();
        for ((side, of), uv) in [Side::A, Side::B].into_iter().zip(lens.faces).zip(lens.uv) {
            let pieces = m.pieces.get(&(side, of)).map_or(&[][..], Vec::as_slice);
            let holding: Vec<FaceId> = pieces
                .iter()
                .copied()
                .filter(|&p| {
                    m.draft
                        .face(p)
                        .and_then(scx_brep::Face::uv_box)
                        .is_some_and(|b| b.contains_point(uv, 0.0))
                })
                .collect();
            named.extend(if holding.is_empty() {
                pieces.to_vec()
            } else {
                holding
            });
        }
        lenses.push((lens, named));
    }
    let order = cls.owner.iter().filter(|(f, _)| !lone(f));
    let lone_last = cls.owner.iter().filter(|(f, _)| lone(f));
    // PF2784: each piece on a face of the other side (a coincident pair's) the selection
    // drops, read before it goes.
    let mut dropped: Vec<crate::guard::Dropped> = Vec::new();
    // PF2786: each piece left out of a wall opened at a pinch, read before it goes. A
    // union's mouth closes a crevice between two solids instead (PF2957).
    let unites = crate::mouth::Pinch::of(rule).is_some_and(crate::mouth::Pinch::unites);
    let mut mouth_pieces: Vec<([FaceId; 2], Side, FaceId, f64)> = Vec::new();
    // Each draft edge's faces, by operand face: a piece on the other side's face shares its
    // edges with that face's pieces (its partner among the pair it is a copy of).
    let mut edge_faces: BTreeMap<EdgeId, Vec<(Side, FaceId)>> = BTreeMap::new();
    for fc in m.draft.faces() {
        if let Some(&owner) = cls.owner.get(&fc.id()) {
            for u in fc.uses() {
                edge_faces.entry(u.record().edge).or_default().push(owner);
            }
        }
    }
    for (&f, &(side, of)) in order.chain(lone_last) {
        let c = cls.class.get(&f).copied().ok_or_else(defect)?;
        // A sheet's piece (PF2252): no material side to add the tool on; kept by the cell
        // it lies in.
        if let Some((cell, own)) = labels.sheet_cell(ops, side, of, c)? {
            match cells::keeps_sheet(rule, cell, own) {
                Some(p) => {
                    kept.insert(
                        f,
                        Kept {
                            side,
                            of,
                            back: p.back,
                            both: p.both,
                            cells: [cell, cell],
                        },
                    );
                }
                None => {
                    m.draft.remove_face(f);
                }
            }
            continue;
        }
        let back = material_back(ops.of(side), of)?;
        let sides = match (cls.lying.get(&f), c) {
            (Some(&g), Class::On { same }) if side == Side::B => match partners.get(&f) {
                Some(p) => {
                    let partner = Partner {
                        cells: labels.face_cells(ops.a, g)?,
                        back: material_back(ops.a, g)?,
                        kept: kept.contains_key(p),
                    };
                    labels.kept_patch(rule, partner, same, back)
                }
                None => None,
            },
            (Some(_), Class::On { same }) => match partners.get(&f) {
                Some(p) => labels.kept_patch_of_a(
                    rule,
                    labels.face_cells(ops.a, of)?,
                    kept.contains_key(p),
                    same,
                    back,
                ),
                None => labels.sides(ops, side, of, c, back)?,
            },
            _ => labels.sides(ops, side, of, c, back)?,
        };
        let picked = sides.and_then(|sides| Some((sides, pick(rule, sides, back)?)));
        if let Some((sides, p)) = picked {
            kept.insert(
                f,
                Kept {
                    side,
                    of,
                    back: p.back,
                    both: p.both,
                    cells: sides,
                },
            );
        } else {
            // PF3189: a piece of a wall opened at a pinch is dropped as a coincident pair's
            // is, whether stage 5 read it as lying on the other face or not: a hole tilted a
            // hair into a wall's side passes the plane, so the piece between its mouth's
            // lines is not `On`, and the split the opening made went unseen.
            let mouth = crate::mouth::opened_piece(ff, &m, side, of, f);
            let solid = match (c, sides) {
                (Class::On { .. }, Some(sides)) => Some((rule.solid)(sides[0])),
                _ => mouth.filter(|_| !unites).map(|_| false),
            };
            if let Some(solid) = solid {
                let edges: Vec<EdgeId> = m
                    .draft
                    .face(f)
                    .map_or_default(|fc| fc.uses().map(|u| u.record().edge).collect());
                let across: BTreeSet<FaceId> = edges
                    .iter()
                    .flat_map(|e| edge_faces.get(e).into_iter().flatten())
                    .filter(|&&(s, _)| s != side)
                    .map(|&(_, g)| g)
                    .collect();
                // perf: one corner read per face across a dropped piece (its edges' ends;
                // thin-review-2: a lump or body removed whole needs its offset proved).
                let zone = ops.a.resolution().zone().mm();
                let off = m.draft.face(f).map_or_default(|piece| {
                    across
                        .iter()
                        .filter_map(|&g| {
                            let face = ops.of(side.other()).face(g)?;
                            let bound =
                                crate::guard::piece_within_plane(face.surface(), piece, zone)?;
                            Some((g, bound))
                        })
                        .collect()
                });
                dropped.push(crate::guard::Dropped {
                    side,
                    of,
                    across,
                    solid,
                    edges,
                    off,
                });
            }
            if let Some((pair, area)) = mouth {
                mouth_pieces.push((pair, side, f, area));
            }
            m.draft.remove_face(f);
        }
    }
    // PF2783: a coincident pair's film that the selection leaves out (a wall between two
    // voids opened, a gap between two solids closed), where no piece of the pair on either
    // face is kept: each piece left out is named, and the result records the film's area
    // and its bound on the volume.
    let mut warnings: Vec<Warning> = Vec::new();
    let left_out = crate::removed::films(ops, ff, &lone_pieces, rule, labels, budget, stop)?;
    for film in &left_out {
        let on: Vec<FaceId> = [(Side::A, film.faces[0]), (Side::B, film.faces[1])]
            .iter()
            .flat_map(|key| m.pieces.get(key).into_iter().flatten().copied())
            .filter(|p| matches!(cls.class.get(p), Some(Class::On { .. })))
            .collect();
        if on.is_empty() || on.iter().any(|p| kept.contains_key(p)) {
            continue;
        }
        warnings.extend(on.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how: film.how },
        }));
        m.draft.note_removed(Removed {
            how: film.how,
            area: film.area,
            bound: film.area * ops.a.resolution().zone().mm(),
        });
    }
    // PF2786: each wall opened at a pinch ([`crate::mouth`]): the plane's pieces between its
    // mouth's edges the selection leaves out are named, and the result records their area
    // and its bound on the volume, as a film's. A union's mouth closes a crevice between two
    // solids instead (PF2957), recorded as closed.
    let how = if unites {
        Removal::Closed
    } else {
        Removal::Opened
    };
    for pair in &ff.opened {
        let pieces: Vec<&([FaceId; 2], Side, FaceId, f64)> =
            mouth_pieces.iter().filter(|x| x.0 == *pair).collect();
        let named = |p: FaceId| warnings.iter().any(|w| w.entity == Entity::Face(p));
        if pieces.is_empty() || pieces.iter().any(|x| named(x.2)) {
            continue;
        }
        let area: f64 = pieces.iter().map(|x| x.3).sum();
        warnings.extend(pieces.iter().map(|x| Warning {
            entity: Entity::Face(x.2),
            kind: WarningKind::FeatureRemoved { how },
        }));
        m.draft.note_removed(Removed {
            how,
            area,
            bound: area * ops.a.resolution().zone().mm(),
        });
    }
    // A solid kept elsewhere is bounded by a kept face that lies within coincidence of no
    // face of the other side: a face of a coincident pair may itself bound only the sliver
    // (`PF1647`; blocks a hair apart, whose difference is slabs alone).
    let near = crate::guard::near_faces(ff);
    let solid_cell = |m: Membership| {
        kept.values()
            .filter(|k| !near.contains(&(k.side, k.of)))
            .any(|k| {
                let [front, back] = k.solid();
                (front && k.cells[0] == m) || (back && k.cells[1] == m)
            })
    };
    let mut thin = crate::guard::thin_at_contacts(
        ops,
        ff,
        rule,
        labels,
        &solid_cell,
        &cls.strip_edges,
        budget,
        stop,
    )?;
    // What the build drops between coincident pairs, with the kept faces along each sheet's
    // outline, held to the result's connectivity once it is built (PF2784): the films read
    // above, and the walls opened and gaps closed PF2783 read on coincident pairs and on
    // strips (PF2751's pairs of pieces read as one place; `PF2748`: a slot under a top
    // tilted a hair under the plate's, read as a strip, split the plate). A lone piece's film
    // is held only against a lump or shell removed whole (`PF2867`: holding it against a
    // split refuses the pin's grooved-target wedge cuts, whose kept groove sliver lies on the
    // wedge's plane).
    let mut held: BTreeSet<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    held.extend(
        cls.strips
            .iter()
            .filter_map(|&[pa, pb]| Some([cls.owner.get(&pa)?.1, cls.owner.get(&pb)?.1])),
    );
    // PF3189: a wall opened at a pinch is held to the result's connectivity as a coincident
    // pair's is, never as a lone piece's: its mouth was cut because the wall lies within the
    // zone, and an opening that leaves two solids sharing nothing is a body split (Brett's
    // sub-resolution ruling (c)), as the untilted touch's is. A hole tilted a hair away from
    // a wall's side lies on it as a lone piece would, and was held only against a lump
    // removed whole. (A union's mouth closes a crevice, held as before.)
    if !unites {
        held.extend(ff.opened.iter().copied());
        thin.walls.extend(ff.opened.iter().copied());
    }
    // PF2867: a lone piece's film is held too, but only against a lump or shell it removes
    // whole ([`crate::guard::Sheet::lone`]).
    for film in &left_out {
        if !held.contains(&film.faces) {
            thin.lone.insert(film.faces);
        }
        match film.how {
            Removal::Opened => thin.walls.insert(film.faces),
            Removal::Closed => thin.gaps.insert(film.faces),
            _ => false,
        };
    }
    // PF2785: each weld's kept pieces, held to one solid once built.
    let welds: Vec<(Vec<FaceId>, [FaceId; 2])> = ff
        .welds
        .iter()
        .map(|w| {
            let pieces = kept
                .iter()
                .filter(|(_, k)| {
                    (k.side, k.of) == (Side::A, w.faces[0])
                        || (k.side, k.of) == (Side::B, w.faces[1])
                })
                .map(|(&p, _)| p)
                .collect();
            (pieces, w.faces)
        })
        .collect();
    // PF2785 with PF2819 plan A (the 12-10 sub-resolution ruling (d)): each weld closes the
    // crevice round its neck, a void between the two solids under the resolution. Its kept
    // pieces are named and the result records the band's area with the bound area x zone,
    // as a lens left out at a touch. A weld that does not hold refuses below.
    for (w, (pieces, _)) in ff.welds.iter().zip(&welds) {
        warnings.extend(pieces.iter().map(|&p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Closed,
            },
        }));
        m.draft.note_removed(Removed {
            how: Removal::Closed,
            area: w.area(),
            bound: w.area() * ops.a.resolution().zone().mm(),
        });
    }
    let sheets = crate::guard::sheets(
        ops,
        &dropped,
        &thin,
        m.draft
            .faces()
            .map(|fc| (fc.id(), fc.uses().map(|u| u.record().edge).collect())),
    );
    let films = thin.films;
    // PF2819: the guard passed, so each lens found above is left out of the result.
    for (lens, named) in lenses {
        warnings.extend(named.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how: lens.how },
        }));
        m.draft.note_removed(Removed {
            how: lens.how,
            area: lens.area,
            bound: lens.area * ops.a.resolution().zone().mm(),
        });
    }
    // PF3173 (Brett 12-12, sub-resolution geometry is gone): each pair at which the guard
    // read a solid lost, thinner than the resolution with no kept face of its kind, is left
    // out of the result. Its pieces no film or lens above named already are named
    // (Removal::Opened: a solid between two voids), and the result records it: the solid
    // lies between the pair's two faces, so its area is at most the smaller face's (each
    // bounded over its uv box, [`crate::removed::area_over`]) and its volume that times the
    // zone (the ruling's (d)). A pair all of whose pieces a film or lens above named is
    // recorded there already; one with a piece not yet named (a face in two pairs, one a
    // film's) is recorded here, its unnamed pieces named.
    // PF3319 (Brett 12-12, ruling (b)): each pair whose wall the guard proved under the
    // resolution along a tangent section is built pinched to an edge of four fins (D5); the
    // pair's kept pieces beside the pinch are named and the result records it as the lost
    // pairs are, area at most the smaller face's, bound that times the zone.
    let zone = ops.a.resolution().zone().mm();
    let lost = thin.lost.iter().map(|f| (f, false));
    let pinched = thin.pinched.iter().map(|f| (f, true));
    for (faces, pinch) in lost.chain(pinched) {
        let named = |p: &FaceId| warnings.iter().any(|w| w.entity == Entity::Face(*p));
        let pieces: Vec<FaceId> = [Side::A, Side::B]
            .into_iter()
            .zip(*faces)
            .flat_map(|key| m.pieces.get(&key).into_iter().flatten().copied())
            .filter(|p| kept.contains_key(p) == pinch)
            .collect();
        if !pieces.is_empty() && pieces.iter().all(named) {
            continue;
        }
        let pieces: Vec<FaceId> = pieces.into_iter().filter(|p| !named(p)).collect();
        let area = [ops.a.face(faces[0]), ops.b.face(faces[1])]
            .into_iter()
            .map(|f| {
                f.and_then(|f| f.uv_box().map(|b| (f, b)))
                    .map_or(f64::INFINITY, |(f, b)| {
                        crate::removed::area_over(f.surface(), b)
                    })
            })
            .fold(f64::INFINITY, f64::min);
        warnings.extend(pieces.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Opened,
            },
        }));
        m.draft.note_removed(Removed {
            how: Removal::Opened,
            area,
            bound: area * zone,
        });
    }

    // PF3006: each sliver a traced section along a face's side stands in for (the side taken
    // as the curve, the surfaces' crossing a hair beside it), left out of the result as
    // thinner than the resolution: the kept pieces of its two faces beside it are named
    // (every kept piece of them where no uv box holds it), and the result records its area
    // with the bound area x zone. Opened or closed as a mouth's is (a union closes it). A pair
    // with no kept piece of either face leaves nothing out along it.
    for (faces, strip) in &ff.strips {
        let of_pair: Vec<(FaceId, usize)> = kept
            .iter()
            .filter_map(|(&p, k)| {
                [(Side::A, faces[0]), (Side::B, faces[1])]
                    .iter()
                    .position(|&key| (k.side, k.of) == key)
                    .map(|i| (p, i))
            })
            .collect();
        if of_pair.is_empty() {
            continue;
        }
        let holding: Vec<FaceId> = of_pair
            .iter()
            .filter(|&&(p, i)| {
                let uv = strip.uv.get(i).copied();
                m.draft
                    .face(p)
                    .and_then(scx_brep::Face::uv_box)
                    .zip(uv)
                    .is_some_and(|(b, uv)| b.contains_point(uv, 0.0))
            })
            .map(|&(p, _)| p)
            .collect();
        let named = if holding.is_empty() {
            of_pair.iter().map(|&(p, _)| p).collect()
        } else {
            holding
        };
        warnings.extend(named.into_iter().map(|p| Warning {
            entity: Entity::Face(p),
            kind: WarningKind::FeatureRemoved { how },
        }));
        m.draft.note_removed(Removed {
            how,
            area: strip.area,
            bound: strip.area * ops.a.resolution().zone().mm(),
        });
    }
    let keeps = |faces: [FaceId; 2]| {
        [Side::A, Side::B]
            .into_iter()
            .zip(faces)
            .all(|(side, of)| kept.values().any(|k| (k.side, k.of) == (side, of)))
    };
    // A tangent line or circle that ends inside a face (BO22): a section, or an edge of
    // one side lying inside the other's face. That face's trace drops it as a cut that
    // dangles, so where both sides of it are kept the result would lose the contact: the
    // piece across it is slit along it (BO31b), and refused where it cannot be.
    let lost = |at: FaceId| {
        Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Face(at),
        }))
    };
    let mut slits: Vec<(EdgeId, FaceId, FaceId, Side)> = Vec::new();
    for (i, s) in ff.sections.iter().enumerate() {
        let e = *m.sections.get(i).ok_or_else(defect)?;
        if s.contact != analytic::Contact::Tangent || !keeps(s.faces) {
            continue;
        }
        // Each face's piece the line ends inside, read on both sides before either is slit:
        // where the line ends inside both faces (two cylinders side by side, offset along
        // their axes: PF3056), neither piece holds it yet.
        let [fa, fb] = s.faces;
        let (lose_a, lose_b) = (
            loses(&m, e, Side::A, fa, budget, stop)?,
            loses(&m, e, Side::B, fb, budget, stop)?,
        );
        // The contact is in the result only where a kept piece of a face runs along the
        // line, holding it as an edge or across it: where every piece beside it was dropped
        // (the line lies under the other solid), the other face passes over it and nothing
        // is lost.
        let along = |lose: Option<FaceId>, side: Side, of: FaceId| {
            lose.is_some_and(|p| kept.contains_key(&p))
                || kept.iter().any(|(f, kp)| {
                    (kp.side, kp.of) == (side, of)
                        && m.draft
                            .face(*f)
                            .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
                })
        };
        let (along_a, along_b) = (along(lose_a, Side::A, fa), along(lose_b, Side::B, fb));
        for (lose, side, of, other_along) in [
            (lose_a, Side::A, fa, along_b),
            (lose_b, Side::B, fb, along_a),
        ] {
            let (Some(p), true) = (lose, other_along) else {
                continue;
            };
            if !slit(&mut m, e, p, doc, budget, stop)? {
                return lost(of);
            }
            slits.push((e, p, of, side));
        }
    }
    for (i, l) in ff.lying.iter().enumerate() {
        let Some(e) = m.lying.get(i).copied().flatten() else {
            continue;
        };
        // A piece a crossing section was folded into stands for that crossing, not a
        // contact along the face (`PF2794`).
        if m.folded.binary_search(&e).is_ok() {
            continue;
        }
        let other = l.side.other();
        let edge_kept = ops.of(l.side).edge(l.edge).is_some_and(|x| {
            x.fins()
                .any(|f| kept.values().any(|k| (k.side, k.of) == (l.side, f.face)))
        });
        let face_kept = kept.values().any(|k| (k.side, k.of) == (other, l.face));
        if !(edge_kept && face_kept) {
            continue;
        }
        // The edge is a contact in the result only where a kept piece of its own operand
        // runs along it; where the pieces beside it were all dropped, the other face
        // passes over it and nothing is lost.
        let along = kept.iter().any(|(f, kp)| {
            kp.side == l.side
                && m.draft
                    .face(*f)
                    .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
        });
        if !along {
            continue;
        }
        if let Some(p) = loses(&m, e, other, l.face, budget, stop)? {
            if !slit(&mut m, e, p, doc, budget, stop)? {
                return lost(l.face);
            }
            slits.push((e, p, l.face, other));
        }
    }
    // A slit is a contact only beside two faces of the other side: else the line bounds
    // nothing kept there, and it stays refused as before. Where the other side already
    // meets itself along the line (its own edge of four or more fins there, PF1672: a
    // plane tangent to two cylinders), the slit joins that edge: every fin beside the
    // slit's two is a kept face of the other side, an even count. Their radial order is
    // then the Boolean's certified one ([`pinch::order_fins`] in [`edges`]), which refuses
    // faces it cannot tell apart; any other count stays refused.
    for &(e, p, of, side) in &slits {
        let fins: Vec<_> = m.draft.edge(e).ok_or_else(defect)?.fins().collect();
        let twice = fins.iter().filter(|f| f.face == p).count() == 2;
        let joins = fins.len() > 4
            && fins.len() % 2 == 0
            && fins
                .iter()
                .filter(|f| f.face != p)
                .all(|f| kept.get(&f.face).is_some_and(|k| k.side != side));
        if !twice || (fins.len() != 4 && !joins) {
            return lost(of);
        }
    }
    stop.check()?;
    // A wall or a lamina: the result is not one manifold solid, and its shells are found
    // over cells.
    let cellular = kept.values().any(|k| k.both.is_some());
    // The ends of the edges between two faces before the merge: those the merge takes out
    // are where a vertex may have been left between two edges of one curve (`PF1686`).
    let between: Vec<(EdgeId, [VertexId; 2])> = m
        .draft
        .edges()
        .filter(|e| e.fins().count() == 2)
        .map(|e| (e.id(), e.ends()))
        .collect();
    let absorbed = merge(ops, &mut m, &mut kept, across, doc, budget, stop)?;
    edges(&mut m, cellular, ops.a.resolution().zone().mm())?;
    let mut joinable: BTreeSet<VertexId> = m.points.iter().copied().collect();
    for (e, ends) in between {
        if m.draft.edge(e).is_none() {
            joinable.extend(ends);
        }
    }
    // A touch inside a face (stage 4 records no other) where both faces keep a piece: the
    // result meets itself at that point, a lone vertex in the face. Written before edges
    // are joined, so a vertex an edge was cut at for the touch stays.
    // PF3336: so is an edge or vertex of one side touching the inside of a face of the
    // other at a merged point alone (`FaceFace::edge_touches`).
    if !ff.touches.is_empty() || !ff.edge_touches.is_empty() {
        let live: Vec<(FaceId, Side, FaceId)> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.side, k.of))
            .collect();
        cells::touches(&mut m, &ff.touches, &live, budget, stop)?;
        cells::touches(&mut m, &ff.edge_touches, &live, budget, stop)?;
    }
    join_edges(ops, &mut m, &joinable, doc, budget, stop)?;
    vertices(&mut m);
    stop.check()?;
    // Before the shells, whose nesting reads a finished copy of the draft: a face's loops
    // passing one vertex are one loop there already.
    one_loop(&mut m, &mut kept, budget, stop)?;
    // PF2204: a lens under the coincidence is one edge; a cellular build keeps its walls.
    let (mut raised, collapsed) = if cellular {
        (Vec::new(), BTreeMap::new())
    } else {
        let done = lens::lenses(&mut m, doc, budget, stop)?;
        for x in &done.warnings {
            if let Entity::Face(f) = x.entity {
                kept.remove(&f);
            }
        }
        warnings.extend(done.warnings);
        (done.raised, done.across)
    };
    // The tool's features left out on its way are the result's too (`a`'s come with its
    // draft).
    for &r in ops.b.removed() {
        m.draft.note_removed(r);
    }
    if cellular {
        let solid: BTreeMap<FaceId, [bool; 2]> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.solid()))
            .collect();
        cells::shells(&mut m, &solid, doc, budget, stop)?;
    } else {
        shells(ops, &mut m, &kept, &absorbed, doc, budget, stop)?;
    }
    // The result's faces from an operand face with no contact stage 4 found (CO8's guard
    // passes a region with one); the draft's face ids are the body's.
    let far: BTreeSet<FaceId> = kept
        .iter()
        .filter(|(_, k)| !near.contains(&(k.side, k.of)))
        .map(|(&f, _)| f)
        .collect();
    // PF801: every stage has decided on the loops as written; the result's uses meeting at
    // a vertex that records an accuracy now end at one uv, as the pin trims each pcurve
    // to the vertex.
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        m.draft.end_at_one_uv(f, &doc).map_err(|_| defect())?;
    }
    for film in &films {
        record_film(&mut m, &kept, film, &mut warnings, &mut raised)?;
    }
    record_bridged(&mut m, doc, &mut warnings, &mut raised, budget, stop)?;
    m.record_sampled();
    // PF1574: a result edge shorter than the resolution (a slab whose thickness is the
    // resolution within rounding, its edges across it measured a hair under) is a body this
    // document cannot hold, as a sliver thinner than it is: refused, not a defect.
    let (body, changes) = m.draft.finish(&doc).map_err(|e| match e.cause {
        scx_brep::FinishCause::Geometry(scx_brep::GeometryCause::EdgeTooShort { .. }) => {
            BooleanError::Refused(BooleanRefusal::ShorterThanResolution)
        }
        _ => defect(),
    })?;
    // A result that cannot be enclosed (a face or an edge with no box) is one its own
    // queries (classification, mass, the contract) cannot answer for: not a result.
    if body.bounding_box().is_none() && body.faces().next().is_some() {
        return Err(defect());
    }
    crate::guard::encloses_volume(&body, |f| !far.contains(&f), budget, stop)?;
    let cells = cells
        .then(|| region_cells(&body, &kept, rule))
        .transpose()?;
    // A kept face as it is in the body: merged into its survivor, then each lens or strip
    // collapse onto the face across (one of its own shell: the same regions, PF2857).
    let live = |f: FaceId| {
        let mut f = absorbed.get(&f).map_or(f, |&(s, _, _)| s);
        while let Some(&g) = collapsed.get(&f) {
            f = g;
        }
        f
    };
    crate::guard::sheets_held(&body, live, &sheets)?;
    crate::guard::welds_held(&body, live, &welds)?;
    for &(survivor, _, _) in absorbed.values() {
        kept.remove(&survivor);
    }
    let origins = kept
        .into_iter()
        .filter(|(f, _)| body.face(*f).is_some())
        .map(|(f, k)| (f, (k.side, k.of)))
        .collect();
    Ok(Built {
        body,
        changes,
        cells,
        warnings,
        raised,
        origins,
    })
}

/// What dropping `film` moved the result by (PF2684): each edge of a kept piece of either
/// face of the pair stands off the exact result's by up to the film's `bound`, its recorded
/// accuracy raised to that where it was less ([`scx_brep::op::Report::raised`], with an
/// [`WarningKind::AccuracyRaised`] warning).
fn record_film(
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    film: &crate::guard::Film,
    warnings: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<(), BooleanError> {
    let after = Accuracy::new(Length::from_mm(film.bound)).ok_or_else(defect)?;
    let pieces: Vec<FaceId> = kept
        .iter()
        .filter(|(f, k)| {
            [(Side::A, film.faces[0]), (Side::B, film.faces[1])].contains(&(k.side, k.of))
                && m.draft.face(**f).is_some()
        })
        .map(|(&f, _)| f)
        .collect();
    let mut edges = BTreeSet::new();
    for f in pieces {
        let face = m.draft.face(f).ok_or_else(defect)?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    for e in edges {
        let g = m.draft.edge_mut(e).ok_or_else(defect)?;
        let before = g.accuracy.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
        if after <= before {
            continue;
        }
        g.accuracy = Some(Arc::new(Recorded {
            acc: after,
            basis: Basis::Measured,
        }));
        raised.push(Raise {
            entity: Entity::Edge(e),
            before,
            after,
        });
        warnings.push(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::AccuracyRaised,
        });
    }
    Ok(())
}

/// What bridging a stage-2 span over a gap moved the result by (PF3002, 12-10 sub-resolution
/// ruling (d)): the result stands off the exact one by up to the gap where the gap was
/// closed, as sampled at the gap's quarter points, so recorded [`Basis::Sampled`] owing
/// [`Owed::BridgeGap`] (neither the bridge choice nor the gap is proved). The draft pieces of
/// the edge over the span record it; where the build left none of them (the edge ran where
/// the closed strip was, as a bore's end circle across a pocket whose top a hair under the
/// end face is opened), the draft edges whose curve passes within the resolution of the
/// edge's point at the gap, where the result now meets the closed place (a pocket's wall
/// moved into the bore by `dl` meets the bore `sqrt(2 r dl)` from that point, but its top
/// edge passes `dl` from it). A bridged span with no such edge is a defect: the dropped
/// strip is never left unrecorded. Each such edge's recorded accuracy is raised to the gap
/// where it was less ([`scx_brep::op::Report::raised`], with an
/// [`WarningKind::AccuracyRaised`] warning).
fn record_bridged(
    m: &mut Imprint,
    doc: Document,
    warnings: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = doc.resolution().zone().mm();
    let mut at: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for (pieces, gap, point) in &m.bridged {
        let mut edges: Vec<EdgeId> = pieces
            .iter()
            .copied()
            .filter(|&e| m.draft.edge(e).is_some())
            .collect();
        if edges.is_empty() {
            // perf: one foot of the gap's point on each draft edge (a NURBS edge's skipped by
            // its hull), only for a bridged span whose own edge the build left nowhere.
            for e in m.draft.edges() {
                let near = match e.shape() {
                    Some(EdgeShape::Curve { curve, interval }) => {
                        passes_within(curve, *interval, *point, zone, budget, stop)?
                    }
                    Some(EdgeShape::Collapsed) => e
                        .start()
                        .is_some_and(|v| v.point().distance(*point) <= zone),
                    None => false,
                };
                if near {
                    edges.push(e.id());
                }
            }
        }
        // A closed gap the result holds nowhere would leave its strip dropped unrecorded
        // (ruling (d)): never silent.
        if edges.is_empty() {
            return Err(defect());
        }
        for e in edges {
            let g = at.entry(e).or_insert(*gap);
            *g = g.max(*gap);
        }
    }
    for (e, gap) in at {
        let after = Accuracy::new(Length::from_mm(gap)).ok_or_else(defect)?;
        let g = m.draft.edge_mut(e).ok_or_else(defect)?;
        let before = g.accuracy.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
        if after <= before {
            continue;
        }
        g.accuracy = Some(Arc::new(Recorded {
            acc: after,
            basis: Basis::Sampled {
                owed: Owed::BridgeGap,
            },
        }));
        raised.push(Raise {
            entity: Entity::Edge(e),
            before,
            after,
        });
        warnings.push(Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::AccuracyRaised,
        });
    }
    Ok(())
}

/// The cell of each of `body`'s regions, read from the kept faces bounding it: every face
/// of a solid region must say one cell. A void region is labelled no operand's cell: its
/// faces may face different void cells (outside both operands, or in an operand `rule`
/// leaves void), but each must be one `rule` leaves void.
fn region_cells(
    body: &Brep,
    kept: &BTreeMap<FaceId, Kept>,
    rule: &Rule<'_>,
) -> Result<BTreeMap<RegionId, Membership>, BooleanError> {
    let mut cells = BTreeMap::from([(body.outside().id(), Membership::NONE)]);
    for face in body.faces() {
        let k = kept.get(&face.id()).ok_or_else(defect)?;
        for (fs, m) in [FaceSide::Front, FaceSide::Back].into_iter().zip(k.cells) {
            let region = face.shell(fs).region();
            let solid = region.is_solid();
            if (rule.solid)(m) != solid {
                return Err(defect());
            }
            let label = if solid { m } else { Membership::NONE };
            if *cells.entry(region.id()).or_insert(label) != label {
                return Err(defect());
            }
        }
    }
    Ok(cells)
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// Each face a merge absorbed, to its survivor and the operand face it was a piece of.
type Absorbed = BTreeMap<FaceId, (FaceId, Side, FaceId)>;

/// Merges the kept faces that are one face, returning the faces absorbed.
///
/// With [`MergeFaces::KeepOperandEdges`] two pieces of different faces of one operand stay
/// apart across the edge between them (`PF1686`): two faces of one operand meet only along
/// that operand's own edges, so the edge is one the operand had (a split drawn on purpose, an
/// imported edge). The pin likewise tests only edges with a mate in the other operand
/// (`boolean_post_process`, `check_all_edges` false). Such an edge inside a group the
/// operation's own merges join (both its faces merged with one flush face of the other
/// operand) is a slit of the merged face and goes with the group's other inner edges, as the
/// pin's slit pass (WR-304) takes it.
#[allow(clippy::too_many_arguments)]
fn merge(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    across: MergeFaces,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Absorbed, BooleanError> {
    let mut set = Joins::new(kept.keys().copied());
    let mut same_surface: BTreeMap<(Side, FaceId, Side, FaceId), bool> = BTreeMap::new();
    let edges: Vec<EdgeId> = m.draft.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        let Some(view) = m.draft.edge(e) else {
            continue;
        };
        // A collapsed edge (a pole) is one point: faces meeting there alone stay apart.
        if matches!(view.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let fins: Vec<_> = view.fins().collect();
        let (Some(f0), Some(f1), 2) = (fins.first(), fins.get(1), fins.len()) else {
            continue;
        };
        if f0.face == f1.face {
            continue;
        }
        let (Some(&k0), Some(&k1)) = (kept.get(&f0.face), kept.get(&f1.face)) else {
            continue;
        };
        if k0.both != k1.both {
            continue;
        }
        // Faces turned against each other (one material behind, the other's in front)
        // run their loops opposite ways about one normal, so they use the edge in one
        // sense; faces turned alike use it in opposite senses.
        let turned = k0.back != k1.back;
        if (f0.sense == f1.sense) != turned {
            continue;
        }
        let (Some(v0), Some(v1)) = (m.draft.face(f0.face), m.draft.face(f1.face)) else {
            continue;
        };
        let (s0, s1) = (v0.surface(), v1.surface());
        // Faces that meet only across their surface's seam are apart in uv: one face of them
        // would be two regions. Where they meet along other edges too, those join them.
        let seam = || {
            let place = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                use_mid(u.geom())
            };
            place(v0)
                .zip(place(v1))
                .is_some_and(|(p, q)| on_seam(s0, p, q))
        };
        if (k0.side, k0.of) == (k1.side, k1.of) {
            if !seam() {
                set.join(f0.face, f1.face);
            }
            continue;
        }
        // Two faces of one operand stay apart across its own edge unless asked (`PF1686`).
        // One side of a fold's step may hold several operands' walls: faces of different
        // operands there bound different cells, and merge as two operands' faces do.
        if k0.side == k1.side && k0.cells == k1.cells && across == MergeFaces::KeepOperandEdges {
            continue;
        }
        // On one surface, the material lies on one side where the natural normals agree and
        // the faces are turned alike, or they are opposite and the faces turned against each
        // other (a subtraction's turned piece beside a face of `a`, §14.35).
        let one_side = || {
            let normal = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                let uv = use_mid(u.geom())?;
                f.surface().normal(uv, [Approach::Above, Approach::Above])
            };
            let (Some(n0), Some(n1)) = (normal(v0), normal(v1)) else {
                return false;
            };
            let dot = n0.as_vec().dot(n1.as_vec());
            dot.abs() >= PARALLEL && (dot < 0.0) == turned
        };
        let one = match (s0, s1) {
            // One surface, so one natural normal: turned faces have material either side.
            // Faces of two operand faces on one procedural surface (a screw wall's pieces)
            // stay as the operand had them: their joined loops would need pcurves no
            // closed form writes and the fitter has no chart for (BO32).
            _ if s0 == s1 => !turned && !matches!(s0, Surface::Procedural(_)) && !seam(),
            // A flat NURBS face beside a plane of the other operand it lies in (PF687). An
            // operand's own such edge stays, as the pin keeps every edge with no mate in the
            // other operand. The net's test comes first: it ends at the first control point
            // off the plane, so it costs a pair at an angle a few products.
            (Surface::Plane(plane), Surface::Nurbs(net))
            | (Surface::Nurbs(net), Surface::Plane(plane))
                if k0.side != k1.side =>
            {
                let (flat, on) = if matches!(s0, Surface::Plane(_)) {
                    (v1, s0)
                } else {
                    (v0, s1)
                };
                plane.holds(net, ops.a.resolution().zone()) && one_side() && {
                    stop.check()?;
                    budget.charge(1)?;
                    takes_boundary(m, flat, on, doc)
                }
            }
            // Two different nets of one plane (row PF2291: scx-ssi answers such a pair
            // coincident since PF2277) stay as the operands had them: the merged face would be
            // written on the survivor's net, which need not reach the other's loops (a loft's
            // cap inside a wall's face), and no net is made to hold both. As before PF2277,
            // when the pair had no closed form.
            (Surface::Nurbs(_), Surface::Nurbs(_)) => false,
            // Coincident surfaces have parallel normals where they meet, so the normals, read
            // first, also spare the surface test for faces at an angle. Two procedural
            // records on one surface (twin walls on collinear pieces of a line, PF1560) stay
            // apart for the reason equal ones do above (BO32).
            _ if core::mem::discriminant(s0) == core::mem::discriminant(s1)
                && !matches!(s0, Surface::Procedural(_)) =>
            {
                one_side() && {
                    let key = (k0.side, k0.of, k1.side, k1.of);
                    if let Some(&on) = same_surface.get(&key) {
                        on
                    } else {
                        stop.check()?;
                        budget.charge(1)?;
                        let on = coincide(ops, k0, k1)?;
                        same_surface.insert(key, on);
                        on
                    }
                }
            }
            _ => false,
        };
        if one {
            set.join(f0.face, f1.face);
        }
    }
    let mut groups: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &f in kept.keys() {
        groups.entry(set.root(f)).or_default().push(f);
    }
    let mut absorbed = Absorbed::new();
    let zone = ops.a.resolution().zone().mm();
    for faces in groups.into_values().filter(|g| g.len() > 1) {
        stop.check()?;
        // A plane before a NURBS face lying in it, then a face of `a`, then the first.
        let survivor = faces
            .iter()
            .copied()
            .min_by_key(|f| {
                let plane = m
                    .draft
                    .face(*f)
                    .is_some_and(|v| matches!(v.surface(), Surface::Plane(_)));
                let of_a = kept.get(f).is_some_and(|k| k.side == Side::A);
                (!plane, !of_a)
            })
            .ok_or_else(defect)?;
        let loops = splice(ops, m, &faces, survivor, kept, doc, zone, budget, stop)?;
        for &f in &faces {
            if f != survivor {
                m.draft.merge_face(f, survivor).ok_or_else(defect)?;
                let k = kept.remove(&f).ok_or_else(defect)?;
                absorbed.insert(f, (survivor, k.side, k.of));
            }
        }
        m.draft
            .edit_face(survivor, |r| r.loops = loops)
            .ok_or_else(defect)?;
    }
    Ok(absorbed)
}

/// Whether the surfaces of two kept faces' operand faces coincide over their uv boxes.
///
/// The merge does not depend on which face is met first. For two planes the closed form
/// (`section::plane_plane`) finds them one place where either face's box lies on the other
/// plane (PF3191), so each box is also tested on the other plane: two planes a hair apart in
/// angle are one over a short face's box and apart over a long one's (PF2592, a sweep's run
/// carried 0.008 mm past a corner of 2.3e-5 rad beside the next run's 30 mm wall, 6.9e-4 mm
/// off at its far end), and one merged face would be written on the survivor's plane and
/// miss the other's far edge. Every other kind is asked both ways round and both must answer
/// coincident (PF2605 made the cone pair's one-cone test independent of the order), so for
/// them the second ask only confirms.
///
/// # Errors
///
/// [`Operands::closed_form`]'s: a coincidence reach that is no accuracy (PF1657).
fn coincide(ops: Operands<'_>, k0: Kept, k1: Kept) -> Result<bool, BooleanError> {
    let (Some(f0), Some(f1)) = (ops.of(k0.side).face(k0.of), ops.of(k1.side).face(k1.of)) else {
        return Ok(false);
    };
    let (Some(u0), Some(u1)) = (f0.uv_box(), f1.uv_box()) else {
        return Ok(false);
    };
    let (s0, s1, a0, a1) = (f0.surface(), f1.surface(), f0.accuracy(), f1.accuracy());
    let coincident = |x| matches!(x, Closed::Solved(Intersection::Coincident(_)));
    if !coincident(ops.closed_form([s0, s1], [&u0, &u1], a0, a1)?) {
        return Ok(false);
    }
    // Two planes: the closed form finds them one place where either face's box lies on the
    // other plane, as two faces meeting are one place wherever they overlap (PF3191). A merge
    // writes both faces on one plane, so it needs each box on the other plane (PF2592: a
    // 0.008 mm lead wall 2.3e-5 rad off a 30 mm wall, 6.9e-4 mm apart at its far edge, stays
    // two faces). perf: eight corner heights per pair of plane faces found coincident.
    if let (Surface::Plane(p0), Surface::Plane(p1)) = (s0, s1) {
        let tol = ops.closed_form_tol(a0, a1)?;
        return Ok(box_on(p0, &u0, p1, tol) && box_on(p1, &u1, p0, tol));
    }
    // Other kinds both ways round, so the answer does not hang on which face is met first.
    // perf: a second closed form per pair of faces met across an edge, asked only when the
    // first finds them coincident (cached per operand-face pair).
    Ok(coincident(ops.closed_form([s1, s0], [&u1, &u0], a1, a0)?))
}

/// Whether the plane face over `ke` on `k` lies within `tol` of `other` (strictly, as the
/// closed form reads it, Brett's 12-10 ruling clause (e)): its box's corners bound its
/// height off `other`, which is affine.
fn box_on(
    k: &scx_surface::Plane,
    ke: &scx_num::extent2d::Extent2d,
    other: &scx_surface::Plane,
    tol: f64,
) -> bool {
    let (n, o) = (*other.frame().z(), other.frame().origin());
    [
        (ke.x_min(), ke.y_min()),
        (ke.x_max(), ke.y_min()),
        (ke.x_min(), ke.y_max()),
        (ke.x_max(), ke.y_max()),
    ]
    .iter()
    .all(|&(u, v)| n.dot(k.point(Point2::new(u, v)) - o).abs() < tol)
}

/// Whether the loops of the flat NURBS face `f` can be written on `plane`, without the
/// collapsed edges a plane has no pole for ([`spliced`] drops them too). An edge may stand
/// off the patch by its own accuracy, so past the plane's reach though the patch is not: the
/// faces then stay apart, as a face with a seam does (an edge used both ways, which would be
/// a slit in the plane).
fn takes_boundary(
    m: &Imprint,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    plane: &Surface,
    doc: Document,
) -> bool {
    let loops: Vec<Vec<(EdgeId, Sense)>> = f
        .record()
        .loops
        .iter()
        .map(|l| {
            l.uses
                .iter()
                .filter(|u| !is_collapsed(m, u.edge))
                .map(|u| (u.edge, u.sense))
                .collect()
        })
        .collect();
    let mut seen = BTreeSet::new();
    loops.iter().flatten().all(|&(e, _)| seen.insert(e))
        && m.draft.exact_loops(plane, &loops, &doc).is_ok()
}

/// The middle of a use's pcurve.
fn use_mid(g: &UseGeom) -> Option<Point2> {
    match g {
        UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
        UseGeom::Point(_) => None,
    }
}

/// Whether an edge whose two uses on `s` are at `p` and `q` at one parameter is a seam no period
/// takes away: the surface comes back to the edge's line from its other side, at another place
/// in a direction in which it records no period (a closed net, `BO23c`, `PF872b`). An analytic
/// surface comes back to a line only by a period.
fn on_seam(s: &Surface, p: Point2, q: Point2) -> bool {
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return false;
    }
    let d = s.domain();
    let apart = |x: &ParamDomain, a: f64, b: f64| x.period().is_none() && (a - b).abs() > SAME_UV;
    apart(&d.u, p.x, q.x) || apart(&d.v, p.y, q.y)
}

/// Whether `p` lies on `s`'s seam in a periodic direction: a period's start, to [`SAME_UV`].
fn at_period_seam(s: &Surface, p: Point2) -> bool {
    let d = s.domain();
    let on = |x: &ParamDomain, a: f64| match *x {
        ParamDomain::Periodic { period, base, .. } => {
            let off = (a - base).rem_euclid(period);
            off.min(period - off) <= SAME_UV
        }
        _ => false,
    };
    on(&d.u, p.x) || on(&d.v, p.y)
}

/// A use, by (face, loop, position).
type At = (FaceId, usize, usize);

/// The loops of the face the group `faces` makes, walked across the edges inside it.
///
/// Pieces of one operand face meeting a period apart meet across its seam, and the seam
/// goes with the other edges inside, unless that leaves a loop winding round the surface
/// (BO22: a ruling cut through a periodic face rim to rim, the pieces joined again): then
/// the seam stays and the pieces' own pcurves are kept.
///
/// Where the group's one seam ends inside it (a disc standing on a bar's round end, `PF1167`),
/// it is run on to the group's boundary first, as the pin completes a merged face's seam
/// ([`run_on`]); slits are tried only where that shape is not met.
///
/// Where the edges inside close round the surface (two bands of a cylinder meeting along a
/// whole circle, their seams at different places), removing them all leaves each
/// band's loop winding alone. Edges inside then stay as slits, each used both ways, so the
/// bands' seams join through them into one: one edge, else two, the first set in edge
/// order whose loops close (at most [`SLIT_PAIRS`] edges inside are tried in pairs). The
/// face covers the same points, and every loop is still written and checked by the exact
/// writer, so slits that do not close them are refused like any other.
///
/// A group of two operands' pieces on one surface whose pieces meet a period apart only
/// within one operand face's pieces is decided up front: it keeps the seam as that face's
/// pieces do ([`on_one_net`], PF970).
#[allow(clippy::too_many_arguments)]
fn splice(
    ops: Operands<'_>,
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    doc: Document,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LoopRecord>, BooleanError> {
    let side = kept.get(&survivor).map_or(Side::A, |k| k.side);
    let refused = |e: PcurveWriteError| loops_error(&e, side.operand(), survivor);
    // A group with a handle is cut along its slits from the start, decided from its
    // topology ([`handles`]): walked across every edge inside, it would leave no outer loop.
    if let Some(slits) = handles::slits(m, faces) {
        budget.charge(1)?;
        return spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            doc,
            Seams::Kept,
            &slits,
            None,
            budget,
            stop,
        )?
        .map_err(refused);
    }
    if on_one_net(m, faces, survivor, kept) {
        budget.charge(1)?;
        return spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            doc,
            Seams::KeptOnNet,
            &[],
            None,
            budget,
            stop,
        )?
        .map_err(refused);
    }
    let first = spliced(
        ops,
        m,
        faces,
        survivor,
        kept,
        doc,
        Seams::Joined,
        &[],
        None,
        budget,
        stop,
    )?;
    let Err(PcurveWriteError::Winds { .. }) = first else {
        return first.map_err(refused);
    };
    // Owed::ScxRetry (PF1251): every step below runs only after the walk above was refused
    // `Winds` (scx's own chain; the pin completes a merged face's seam up front). A face
    // written by one of them is recorded owing it ([`late`]).
    let r = spliced(
        ops,
        m,
        faces,
        survivor,
        kept,
        doc,
        Seams::Kept,
        &[],
        None,
        budget,
        stop,
    )?;
    let Err(PcurveWriteError::Winds { .. }) = r else {
        return late(m, r).map_err(refused);
    };
    // The pin's route where it applies (`complete_merged_face_seam`): the seam run on to the
    // group's boundary, decided before any slit is tried.
    match run_on::plan(m, faces, survivor, zone, doc)? {
        run_on::Route::NotShape => {}
        run_on::Route::Unproved => return r.map_err(refused),
        run_on::Route::Cut(cut) => {
            budget.charge(1)?;
            let cut = cut.map_err(refused)?;
            let slits = cut.edges.clone();
            let got = spliced(
                ops,
                m,
                faces,
                survivor,
                kept,
                doc,
                Seams::Kept,
                &slits,
                Some(&cut),
                budget,
                stop,
            )?;
            return late(m, got).map_err(refused);
        }
    }
    let edges = inside(m, faces);
    let singles = edges.iter().map(|&e| vec![e]);
    let pairs = edges
        .iter()
        .enumerate()
        .filter(|_| edges.len() <= SLIT_PAIRS)
        .flat_map(|(i, &e)| edges.iter().skip(i + 1).map(move |&d| vec![e, d]));
    for slits in singles.chain(pairs) {
        budget.charge(1)?;
        match spliced(
            ops,
            m,
            faces,
            survivor,
            kept,
            doc,
            Seams::Kept,
            &slits,
            None,
            budget,
            stop,
        )? {
            Err(PcurveWriteError::Winds { .. }) => {}
            got => return late(m, got).map_err(refused),
        }
    }
    r.map_err(refused)
}

/// Whether the group `faces` is two operands' pieces on one surface, turned alike (one uv),
/// whose pieces meet a period apart only within one operand face's pieces, at one edge at
/// least: the seam is that face's, split among its pieces, and the other operand's pieces
/// join them at their own places (PF970: a thread's crest, winding round the shank's
/// cylinder in one face, merged with the cylinder's pieces cut along its seam). Decided from
/// the pieces' uses before any walk; the merge keeps that seam ([`Seams::KeptOnNet`]).
fn on_one_net(
    m: &Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
) -> bool {
    if one_operand_face(faces, kept) || !one_surface(m, faces, survivor, kept) {
        return false;
    }
    let owner = |f: FaceId| kept.get(&f).map(|k| (k.side, k.of));
    let mut uses: BTreeMap<EdgeId, Vec<(FaceId, Option<Point2>)>> = BTreeMap::new();
    for &f in faces {
        let Some(v) = m.draft.face(f) else {
            return false;
        };
        for u in v.uses() {
            uses.entry(u.record().edge)
                .or_default()
                .push((f, use_mid(u.geom())));
        }
    }
    let mut seam_owner = None;
    for (&e, at) in &uses {
        let (Some(&(f, Some(p))), Some(&(g, Some(q))), 2) = (at.first(), at.get(1), at.len())
        else {
            continue;
        };
        if f == g || p.distance(q) <= SAME_UV || is_collapsed(m, e) {
            continue;
        }
        let (Some(of), true) = (owner(f), owner(f) == owner(g)) else {
            return false;
        };
        if seam_owner.is_some_and(|o| o != of) {
            return false;
        }
        seam_owner = Some(of);
    }
    seam_owner.is_some()
}

/// How [`spliced`] treats edges inside a merged group whose two uses lie a period apart.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Seams {
    /// Joined with the other edges inside (the first walk).
    Joined,
    /// Kept as the face's seam where the group is one operand face's pieces.
    Kept,
    /// Kept also where the group is two operands' pieces on one surface ([`on_one_net`]).
    KeptOnNet,
}

/// Whether every face of the group `faces` lies on `survivor`'s surface, turned as it is:
/// the faces share one uv.
fn one_surface(
    m: &Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
) -> bool {
    let Some(surface) = m.draft.face(survivor).map(|v| v.surface().clone()) else {
        return false;
    };
    faces.iter().all(|&f| {
        kept.get(&f).map(|k| k.back) == kept.get(&survivor).map(|k| k.back)
            && m.draft.face(f).is_some_and(|v| *v.surface() == surface)
    })
}

/// A merged face's loops written by a step of [`splice`]'s chain after its first walk was
/// refused: where written, their edges are kept to record the face owing
/// [`Owed::ScxRetry`](scx_num::cert::Owed::ScxRetry) (PF1251) on one of them
/// ([`Imprint::record_sampled`]), so the fallback shows in the result.
fn late(
    m: &mut Imprint,
    got: Result<Vec<LoopRecord>, PcurveWriteError>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    if let Ok(loops) = &got {
        let edges: Vec<EdgeId> = loops.iter().flat_map(|l| &l.uses).map(|u| u.edge).collect();
        m.spliced_late.push(edges);
    }
    got
}

/// Whether the group `faces` is all pieces of one operand face.
fn one_operand_face(faces: &[FaceId], kept: &BTreeMap<FaceId, Kept>) -> bool {
    let mut owners = faces
        .iter()
        .filter_map(|f| kept.get(f).map(|k| (k.side, k.of)));
    let first = owners.next();
    owners.all(|o| Some(o) == first)
}

/// The most edges inside a merged group whose pairs [`splice`] tries as slits.
const SLIT_PAIRS: usize = 16;

/// The edges each used once by two faces of the group `faces`, in edge order: the edges
/// inside the group a slit may keep ([`splice`]).
fn inside(m: &Imprint, faces: &[FaceId]) -> Vec<EdgeId> {
    let mut by_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for &f in faces {
        let Some(view) = m.draft.face(f) else {
            continue;
        };
        for u in view.record().loops.iter().flat_map(|l| &l.uses) {
            by_edge.entry(u.edge).or_default().push(f);
        }
    }
    by_edge
        .into_iter()
        .filter(|(e, fs)| matches!(fs.as_slice(), [p, q] if p != q) && !is_collapsed(m, *e))
        .map(|(e, _)| e)
        .collect()
}

/// [`splice`], keeping the seam where `seams` and the edges `slits` as slits; the exact writer's refusal is returned for
/// [`splice`] to read.
/// A refused try may leave pole edges ([`pole_use`]) no face bounds; [`edges`] sweeps them.
#[expect(clippy::too_many_lines, reason = "one walk over the group's loops")]
#[allow(clippy::too_many_arguments)]
fn spliced(
    ops: Operands<'_>,
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    doc: Document,
    seams: Seams,
    slits: &[EdgeId],
    cut: Option<&run_on::Cut>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<LoopRecord>, PcurveWriteError>, BooleanError> {
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let one_face = one_operand_face(faces, kept);
    // A face's loops: as the draft holds them, or as the seam's run-on cuts them.
    let loops_of = |f: FaceId| -> Option<&[LoopRecord]> {
        match cut.and_then(|c| c.faces.get(&f)) {
            Some(loops) => Some(loops.as_slice()),
            None => m.draft.face(f).map(|v| v.record().loops.as_slice()),
        }
    };
    let mut lens: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
    let mut by_edge: BTreeMap<EdgeId, Vec<At>> = BTreeMap::new();
    for &f in faces {
        for (l, lp) in loops_of(f).ok_or_else(defect)?.iter().enumerate() {
            lens.insert((f, l), lp.uses.len());
            for (p, u) in lp.uses.iter().enumerate() {
                by_edge.entry(u.edge).or_default().push((f, l, p));
            }
        }
    }
    let record = |at: At| loops_of(at.0).and_then(|ls| ls.get(at.1)?.uses.get(at.2).cloned());
    let surface = m.draft.face(survivor).ok_or_else(defect)?.surface().clone();
    // Faces of one surface, turned alike, share their uv: a kept seam's two uses stay at their
    // places, which no writer could tell apart from the edge alone.
    // On the last step that holds for two operands' pieces on any surface ([`Seams::KeptOnNet`]).
    let one_net = one_face
        || (seams == Seams::KeptOnNet || matches!(surface, Surface::Nurbs(_)))
            && one_surface(m, faces, survivor, kept);
    let net = seams == Seams::KeptOnNet;
    let seams = seams != Seams::Joined;
    let mut seam_kept = false;
    // On a sphere only: a cylinder's or cone's seam runs on along its ruling ([`run_on`]),
    // and elsewhere the pieces between group faces go as before.
    let through = match (cut, &surface) {
        (None, Surface::Sphere(_)) => seam_through(m, &by_edge, &members, slits, &record),
        _ => BTreeSet::new(),
    };
    // The edges inside: both uses in the group, on two faces, at one place.
    let mut twin: BTreeMap<At, At> = BTreeMap::new();
    // A twin a period apart: the pieces meet across the face's seam, so the
    // records cannot be kept and the loops are made again from the edges.
    let mut shifted = false;
    // The uses of collapsed edges among the twins.
    let mut poles: BTreeSet<At> = BTreeSet::new();
    for (&e, at) in &by_edge {
        let (Some(&p), Some(&q), 2) = (at.first(), at.get(1), at.len()) else {
            continue;
        };
        // Uses on two faces of the group are twins; a collapsed edge's are the pole's
        // (below).
        if p.0 == q.0 || slits.contains(&e) || through.contains(&e) {
            continue;
        }
        let fins_inside = m
            .draft
            .edge(e)
            .is_some_and(|v| v.fins().all(|f| members.contains(&f.face)));
        if !fins_inside {
            continue;
        }
        // A collapsed edge (a sphere's pole) inside: the two pieces' uses are parts of
        // the pole's line in uv, which the merged face keeps as one use, so its loops are
        // made again with the edge once where the walk crosses it.
        if m.draft
            .edge(e)
            .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)))
        {
            poles.insert(p);
            poles.insert(q);
            shifted = true;
        } else if one_net {
            let (Some(rp), Some(rq)) = (record(p), record(q)) else {
                return Err(defect());
            };
            let (Some(mp), Some(mq)) = (use_mid(&rp.geom), use_mid(&rq.geom)) else {
                continue;
            };
            if mp.distance(mq) > SAME_UV {
                if on_seam(&surface, mp, mq) {
                    seam_kept = true;
                    continue;
                }
                // Pieces of one operand face a period apart meet across its seam only where
                // the edge lies on the seam: one written a period on from the other off it is
                // an edge inside like any other (PF2614 case 3, a thread's crest edges over a
                // hole wall, each piece's helix charted in its own period). perf: SD306: such a
                // group's walk then winds and goes on to the slit search (Owed::ScxRetry,
                // PF1251), about 117 single-slit walks on the capture: 59,575M to 61,454M
                // instructions for the op (+3.2%; pin not measured).
                if seams && (net || one_face && at_period_seam(&surface, mp)) {
                    continue;
                }
                shifted = true;
            }
        }
        twin.insert(p, q);
        twin.insert(q, p);
    }
    // A face turned against the survivor (§14.35) runs its loops the other way about the
    // survivor's normal: it is walked backwards, each use against its own sense.
    let back = |f: FaceId| kept.get(&f).map(|k| k.back);
    let turned: BTreeSet<FaceId> = faces
        .iter()
        .copied()
        .filter(|&f| back(f) != back(survivor))
        .collect();
    let next = |at: At| -> At {
        let n = lens.get(&(at.0, at.1)).copied().unwrap_or(1);
        let step = if turned.contains(&at.0) { n - 1 } else { 1 };
        (at.0, at.1, (at.2 + step) % n)
    };
    let total: usize = lens.values().sum();
    let mut seen: BTreeSet<At> = BTreeSet::new();
    let mut cycles: Vec<Vec<At>> = Vec::new();
    for (&(f, l), &n) in &lens {
        for p in 0..n {
            let start = (f, l, p);
            if twin.contains_key(&start) || seen.contains(&start) {
                continue;
            }
            let mut cycle = Vec::new();
            let mut cur = start;
            loop {
                if !seen.insert(cur) {
                    return Err(defect());
                }
                cycle.push(cur);
                let mut nx = next(cur);
                let mut steps = 0;
                while let Some(&t) = twin.get(&nx) {
                    if poles.contains(&nx) {
                        cycle.push(nx);
                    }
                    nx = next(t);
                    steps += 1;
                    if steps > total {
                        return Err(defect());
                    }
                }
                if nx == start {
                    break;
                }
                cur = nx;
            }
            cycles.push(cycle);
        }
    }
    // Two passes of one pole in a row (each piece's own collapsed edge, the pieces met at
    // the pole): the merged face's loop runs on along the pole's line in uv, one pass over
    // both on the first's edge, as a loop of one face passes a pole once there; the loops
    // are made again from the edges (the other edge, bounding no face, goes).
    let pole_at = |at: At| {
        record(at)
            .filter(|u| is_collapsed(m, u.edge))
            .and_then(|u| Some(m.draft.edge(u.edge)?.geometry().ends[0]))
    };
    for c in &mut cycles {
        let at: Vec<Option<VertexId>> = c.iter().map(|&a| pole_at(a)).collect();
        let n = at.len();
        let again = |i: usize| {
            let prev = at.get((i + n - 1) % n).copied().flatten();
            at.get(i)
                .copied()
                .flatten()
                .is_some_and(|v| Some(v) == prev)
        };
        if n < 2 || !(0..n).any(again) || (0..n).all(again) {
            continue;
        }
        let mut i = 0;
        c.retain(|_| {
            i += 1;
            !again(i - 1)
        });
        shifted = true;
    }
    if (one_face || seam_kept) && !shifted && slits.is_empty() {
        let mut loops = cycles
            .into_iter()
            .map(|c| {
                c.into_iter()
                    .map(|at| record(at).ok_or_else(defect))
                    .collect::<Result<Vec<_>, _>>()
                    .map(LoopRecord::new)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut seen = BTreeSet::new();
        for u in loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if is_collapsed(m, u.edge) {
                u.edge = pole_use(&mut m.draft, &mut seen, u.edge, u.sense)?;
            }
        }
        // The outer loop first: a loop proved counter-clockwise in uv before the others,
        // which keep the walk's order (EC2: a sampled polygon's area turns on a thin loop).
        let mut keyed: Vec<(bool, LoopRecord)> = loops
            .into_iter()
            .map(|lp| (lp.is_outer(&surface) == Some(true), lp))
            .collect();
        keyed.sort_by_key(|(outer, _)| !outer);
        return Ok(Ok(keyed.into_iter().map(|(_, lp)| lp).collect()));
    }
    let mut seqs: Vec<Vec<(EdgeId, Sense)>> = cycles
        .into_iter()
        .map(|c| {
            c.into_iter()
                .map(|at| {
                    let u = record(at).ok_or_else(defect)?;
                    let sense = if turned.contains(&at.0) {
                        u.sense.reversed()
                    } else {
                        u.sense
                    };
                    Ok::<_, BooleanError>((u.edge, sense))
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<_, _>>()?;
    // A plane has no pole: a collapsed edge a NURBS face merged into it brought (a side of its
    // net that is one point) goes. A lone vertex's loop is its one collapsed use, and stays.
    if matches!(surface, Surface::Plane(_)) {
        for seq in seqs.iter_mut().filter(|s| s.len() > 1) {
            seq.retain(|&(e, _)| !is_collapsed(m, e));
        }
    }
    let mut seen = BTreeSet::new();
    for (edge, sense) in seqs.iter_mut().flatten() {
        if is_collapsed(m, *edge) {
            *edge = pole_use(&mut m.draft, &mut seen, *edge, *sense)?;
        }
    }
    // A straight edge either writer finds off a plane survivor, one run along it within the
    // coincidence as the contact stage matched it, is recorded with its gap and the loops
    // are written again, as imprint's writer records it ([`crate::imprint::record_plane_run`],
    // PF605/PF1179: a joined top whose edges lie a tie off the joined plane). Each edge is
    // recorded once; past that the writer's refusal stands.
    let operand = kept.get(&survivor).map_or(Side::A, |k| k.side).operand();
    let of = kept.get(&survivor).map_or(survivor, |k| k.of);
    // An edge with no exact pcurve on the survivor's surface (a section of two curved
    // surfaces, or an edge recorded off it with its gap) where faces of the two operands are
    // joined: fitted, each span accepted by its certified gap as imprint's are (BO24); the pin
    // fits it as it fits any loop's edge. Pieces of one operand face joined across its seam (a
    // cut the other solid only touches) keep the pcurves imprint wrote and certified for them,
    // as given, moved by whole periods (PF46: two cylinders overlapping by the tolerance), on
    // an analytic surface, whose seam and periods are exact, and on a spline surface that
    // records a period, which takes a place a period away to itself by definition (PF717),
    // or a procedural surface that records one (a closed conic profile swept, its whole turn
    // the period: PF2678, a twisted sweep's tube cut across its seam by a hub). Pieces of one
    // spline or procedural face with no period stay refused (the coil's common part,
    // `scx-make`'s `screw_boolean`). What the fit does not prove is refused as before.
    let fits = !one_face
        || match surface {
            Surface::Nurbs(_) | Surface::Procedural(_) => {
                let d = surface.domain();
                d.u.period().is_some() || d.v.period().is_some()
            }
            _ => true,
        };
    let mut recorded: Vec<EdgeId> = Vec::new();
    let (written, fitted) = loop {
        let mut got = m.draft.exact_loops(&surface, &seqs, &doc);
        let fitted = fits && matches!(got, Err(PcurveWriteError::NeedsFit { .. }));
        if fitted {
            let mut given: Vec<scx_brep::Given> = Vec::new();
            for &f in faces.iter().filter(|&&f| one_face || f == survivor) {
                let view = m.draft.face(f).ok_or_else(defect)?;
                for u in view.record().loops.iter().flat_map(|l| &l.uses) {
                    if let UseGeom::Pcurve { curve, interval } = &u.geom {
                        given.push(scx_brep::Given {
                            edge: u.edge,
                            sense: u.sense,
                            pcurve: curve.clone(),
                            interval: *interval,
                            bound: u.bound.clone(),
                        });
                    }
                }
            }
            got = match m
                .draft
                .fitted_loops(&surface, &seqs, &given, &doc, m.proofs, budget, stop)
            {
                Ok((loops, fit)) => {
                    crate::imprint::certified(&fit, operand, survivor)?;
                    Ok(loops)
                }
                Err(e) => Err(e),
            };
        }
        let Err(PcurveWriteError::OffSurface { edge, miss, .. }) = &got else {
            break (got, fitted);
        };
        let (edge, miss) = (*edge, *miss);
        let within = crate::imprint::met(ops, &m.draft, edge, operand, of);
        if recorded.contains(&edge)
            || !crate::imprint::record_plane_run(&mut m.draft, edge, miss, &surface, within)?
        {
            break (got, fitted);
        }
        recorded.push(edge);
    };
    if fitted {
        return Ok(written);
    }
    let loops = match written {
        Ok(loops) => loops,
        Err(e) => return Ok(Err(e)),
    };
    // The walk finds the loops in the order of the uses it starts from, so where the
    // pieces close round a hole (faces of the two operands joined along two separate
    // edges, a ring closed by a union) the hole's loop may come first. The outer loop
    // runs counter-clockwise in uv and goes first: where the first loop is proved a hole,
    // the first loop proved counter-clockwise (EC2: not by a sampled polygon's area),
    // written again with the others after it so their periods are placed from it.
    let outer = |lp: &LoopRecord| lp.is_outer(&surface);
    if loops.len() < 2 || loops.first().is_none_or(|lp| outer(lp) != Some(false)) {
        return Ok(Ok(loops));
    }
    let Some(k) = (1..loops.len()).find(|&k| loops.get(k).and_then(outer) == Some(true)) else {
        return Ok(Ok(loops));
    };
    let Some(head) = seqs.get_mut(..=k) else {
        return Ok(Ok(loops));
    };
    head.rotate_right(1);
    Ok(m.draft.exact_loops(&surface, &seqs, &doc))
}

/// The seam pieces of a merged group that its faces' kept seam runs on through (PF763).
///
/// A seam piece between two faces of the group (its two uses a period apart) would go with
/// the other edges inside. But where the group keeps a seam edge (one face uses it at both
/// places: the face crosses its surface's seam) ending at one of its vertices, removing it
/// leaves that seam ending inside the merged face, a spur no loop of the face can hold (a
/// ball's cap below a floor joined to the ball outside a hole the cap fills: the cap's own
/// seam runs on through the filled hole's pieces to the floor). Those pieces stay, used
/// at both places, so the merged face's seam runs whole from its boundary or pole to its
/// boundary, as the pin completes a merged face's seam (`complete_merged_face_seam`).
/// A piece continues a seam of its own period only (its uses apart along the same
/// parameter). Asked for a sphere's group only: on cylinders and tori it kept pieces the
/// pin's merged faces do not have (coaxial sweeps refused non-manifold, the peg's blends).
/// Decided from the group's uses before its walk; a pole ends a seam and joins none.
fn seam_through(
    m: &Imprint,
    by_edge: &BTreeMap<EdgeId, Vec<At>>,
    members: &BTreeSet<FaceId>,
    slits: &[EdgeId],
    record: &dyn Fn(At) -> Option<EdgeUse>,
) -> BTreeSet<EdgeId> {
    // The parameter two uses lie apart along (`true` for u), `None` at one place.
    let apart = |p: At, q: At| {
        let mid = |a: At| record(a).and_then(|u| use_mid(&u.geom));
        mid(p)
            .zip(mid(q))
            .filter(|(a, b)| a.distance(*b) > SAME_UV)
            .map(|(a, b)| (b.x - a.x).abs() >= (b.y - a.y).abs())
    };
    // Whether the use at `p` keeps one place in the parameter `along` names (`true` for u),
    // read at its pcurve's ends and middle.
    let iso = |p: At, along: bool| {
        let Some(EdgeUse {
            geom: UseGeom::Pcurve { curve, interval },
            ..
        }) = record(p)
        else {
            return false;
        };
        let at = |t: f64| {
            let q = curve.point(t);
            if along { q.x } else { q.y }
        };
        let (a, b, c) = (at(interval.min()), at(interval.mid()), at(interval.max()));
        (a - b).abs() <= SAME_UV && (a - c).abs() <= SAME_UV
    };
    let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
    let poles: BTreeSet<VertexId> = by_edge
        .keys()
        .filter(|&&e| is_collapsed(m, e))
        .filter_map(|&e| ends(e))
        .flatten()
        .collect();
    // The two uses of each edge of the group used twice, but a pole's or a slit's.
    let twice = by_edge.iter().filter_map(|(&e, at)| match at.as_slice() {
        &[p, q] if !is_collapsed(m, e) && !slits.contains(&e) => Some((e, p, q)),
        _ => None,
    });
    // The kept seams first (one face using the edge at both places): most groups keep none,
    // and then no use's place is read.
    let mut seam_at: BTreeSet<(VertexId, bool)> = BTreeSet::new();
    for (e, p, q) in twice.clone().filter(|(_, p, q)| p.0 == q.0) {
        if let (Some(along), Some(vs)) = (apart(p, q), ends(e)) {
            seam_at.extend(
                vs.into_iter()
                    .filter(|v| !poles.contains(v))
                    .map(|v| (v, along)),
            );
        }
    }
    if seam_at.is_empty() {
        return BTreeSet::new();
    }
    // The pieces between two faces of the group, each read for its period only once an end
    // of it is on a kept seam.
    let mut across: Vec<(EdgeId, [VertexId; 2], At, At)> = Vec::new();
    for (e, p, q) in twice.filter(|(_, p, q)| p.0 != q.0) {
        let inside = m
            .draft
            .edge(e)
            .is_some_and(|v| v.fins().all(|f| members.contains(&f.face)));
        if let (true, Some(vs)) = (inside, ends(e)) {
            across.push((e, vs, p, q));
        }
    }
    let mut through = BTreeSet::new();
    let mut read: BTreeMap<EdgeId, Option<bool>> = BTreeMap::new();
    loop {
        let before = through.len();
        for &(e, vs, p, q) in &across {
            if through.contains(&e)
                || !vs
                    .iter()
                    .any(|&v| seam_at.range((v, false)..=(v, true)).next().is_some())
            {
                continue;
            }
            let Some(along) = *read.entry(e).or_insert_with(|| apart(p, q)) else {
                continue;
            };
            // A seam piece runs along the seam, at one place in the parameter its uses lie
            // apart along; a piece across it (a band's parallel through the kept seam's end,
            // its uses a period apart only as the two faces place it) is an edge inside.
            if !iso(p, along) {
                continue;
            }
            if vs.iter().any(|&v| seam_at.contains(&(v, along))) {
                through.insert(e);
                seam_at.extend(
                    vs.into_iter()
                        .filter(|v| !poles.contains(v))
                        .map(|v| (v, along)),
                );
            }
        }
        if through.len() == before {
            return through;
        }
    }
}

/// Joins a face's loops that pass one vertex into one loop: the face's boundary there
/// touches itself, so it is one walk passing the vertex twice (the loop that runs to the
/// vertex, round the other loop from it, and on). The first loop stays first; a lone
/// vertex's loop (one collapsed use) is left as it is. Two loops that meet at the vertex
/// only in space, a gap in uv that whole periods do not close, are two faces: the other
/// loop, with the holes inside it, goes to a new face on the surface, kept as `f` was.
/// Each look at a face's loops charges `budget` a unit and polls `stop` (row `PF1443`).
fn one_loop(
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        loop {
            budget.charge(1)?;
            stop.check()?;
            let view = m.draft.face(f).ok_or_else(defect)?;
            let mut on: Vec<(VertexId, usize, usize)> = Vec::new();
            for (l, lp) in view.loops().enumerate() {
                if lp.uses().len() == 1 && lp.uses().all(|u| is_collapsed(m, u.record().edge)) {
                    continue;
                }
                for (p, u) in lp.uses().enumerate() {
                    if let Some(v) = u.start() {
                        on.push((v.id(), l, p));
                    }
                }
            }
            on.sort_unstable();
            let Some(((l, p), (k, q))) = on.windows(2).find_map(|w| match *w {
                [(a, l, p), (b, k, q)] if a == b && l != k => Some(((l, p), (k, q))),
                _ => None,
            }) else {
                break;
            };
            let surface = view.surface().clone();
            let domain = surface.domain();
            let periods = [domain.u.period(), domain.v.period()];
            let operand = kept.get(&f).map(|k| k.side.operand());
            let split = m
                .draft
                .edit_face(f, |r| {
                    let mut other = r.loops.remove(k);
                    let lp = r.loops.get_mut(l)?;
                    lp.uses.rotate_left(p);
                    other.uses.rotate_left(q);
                    // The other loop's images moved by the whole periods between them at
                    // the vertex, so the joined loop runs on in uv (a loop placed a turn
                    // round a torus from the first).
                    let gap = use_end(lp.uses.last()?, true) - use_end(other.uses.first()?, false);
                    let [pu, pv] = periods;
                    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
                    let m = [whole(gap.x, pu), whole(gap.y, pv)];
                    // Where whole periods do not close the gap, the loops only meet at the
                    // vertex in space: on a closed surface with a bounded parameter (a
                    // sphere's or a pipe's spline twin) a piece crossed by its seam is two
                    // loops at its two ends in uv, each closed there. Joined they would jump
                    // the whole range, so the other loop bounds a face of its own.
                    let left = |g: f64, n: f64, p: Option<f64>| (g - n * p.unwrap_or(0.0)).abs();
                    let [mu, mv] = m;
                    if left(gap.x, mu, pu) > SAME_UV || left(gap.y, mv, pv) > SAME_UV {
                        // The loop alone bounds its inside (a counter-clockwise loop) or
                        // all but it (a clockwise one), its turn proved by the certified
                        // area (EC2: a sampled polygon's area turns on a thin loop).
                        let refuse = || {
                            operand.map_or_else(defect, |operand| {
                                BooleanError::Unsupported(BooleanUnsupported::LoopSense {
                                    operand,
                                    face: f,
                                })
                            })
                        };
                        let alone = FaceRecord::new(surface.clone(), r.sides, vec![other]);
                        let Some(turn) = alone.is_bounded_region() else {
                            return Some(Err(refuse()));
                        };
                        let within = if turn {
                            UvSide::Inside
                        } else {
                            UvSide::Outside
                        };
                        // The holes inside the loop go with it: a hole, turned the other
                        // way, is placed by points on its own exact pcurves, tested exactly
                        // against the loop.
                        let mut held = Vec::new();
                        let mut kk = 0;
                        while let Some(h) = r.loops.get(kk) {
                            let Some(h_turn) = h.is_outer(&surface) else {
                                return Some(Err(refuse()));
                            };
                            let mut inside = false;
                            if h_turn != turn {
                                let side = on_loop(h).into_iter().find_map(|q| {
                                    match alone.contains_uv(q) {
                                        Some(s @ (UvSide::Inside | UvSide::Outside)) => Some(s),
                                        _ => None,
                                    }
                                });
                                let Some(side) = side else {
                                    return Some(Err(refuse()));
                                };
                                inside = side == within;
                            }
                            if inside {
                                held.push(r.loops.remove(kk));
                            } else {
                                kk += 1;
                            }
                        }
                        let mut moved = alone.loops;
                        moved.extend(held);
                        return Some(Ok(Some((r.sides, moved))));
                    }
                    if m != [0.0, 0.0] {
                        for u in &mut other.uses {
                            u.geom = moved_by_periods(&surface, &u.geom, m)?;
                        }
                    }
                    lp.uses.append(&mut other.uses);
                    Some(Ok(None))
                })
                .flatten()
                .ok_or_else(defect)??;
            if let Some((sides, loops)) = split {
                let k = *kept.get(&f).ok_or_else(defect)?;
                let new = m
                    .draft
                    .add_face(FaceRecord::new(surface, sides, loops))
                    .map_err(|_| defect())?;
                m.draft
                    .derive(new, Origin::Operand(k.side.operand(), Entity::Face(k.of)))
                    .map_err(|_| defect())?;
                kept.insert(new, k);
            }
        }
    }
    Ok(())
}

/// Two edges of one straight shape between the same two vertices, one face bounding each and
/// using them in opposite senses, are one edge of the two faces (`PF2237`). An operand's edge
/// four faces bound (a hole's end disc meeting a pocket's corner along its diameter, the
/// disc's halves and the pocket's walls) leaves one edge per side where the other operand
/// takes the walls away; each then bounds one face, and the two lie on one segment between
/// one pair of vertices. The pin reaches the same edge through its self-touch glue
/// (`glue_self_touching_edges`, #16392).
pub(crate) fn glue_twins(draft: &mut Draft) -> Result<(), BooleanError> {
    let mut lone: BTreeMap<[VertexId; 2], Vec<(EdgeId, Fin)>> = BTreeMap::new();
    for e in draft.edges() {
        let ends = e.ends();
        let mut fins = e.fins();
        if let (
            Some(f),
            None,
            Some(EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }),
        ) = (fins.next(), fins.next(), e.shape())
            && ends[0] != ends[1]
        {
            lone.entry(ends).or_default().push((e.id(), f));
        }
    }
    for twins in lone.into_values() {
        let [(keep, kept), (gone, fin)] = twins[..] else {
            continue;
        };
        let shape = |e: EdgeId| draft.edge(e).and_then(|v| v.shape().cloned());
        if kept.sense == fin.sense || shape(keep) != shape(gone) {
            continue;
        }
        draft.merge_edge(gone, keep).ok_or_else(defect)?;
        draft
            .edit_face(fin.face, |r| {
                for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                    if u.edge == gone {
                        u.edge = keep;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    Ok(())
}

/// Where a use's image in uv ends (`end`) or starts, in the use's own sense.
fn use_end(u: &EdgeUse, end: bool) -> Point2 {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let last = end == (u.sense == Sense::Forward);
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    }
}

/// Whether draft edge `e` is collapsed (a pole, or a lone vertex's).
fn is_collapsed(m: &Imprint, e: EdgeId) -> bool {
    m.draft
        .edge(e)
        .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)))
}

/// Removes the edges no face bounds and refuses an edge one face bounds, unless `free`
/// (a lamina's or a sheet's edge); puts the fins of an edge more than two bound in radial
/// order ([`pinch::order_fins`]), `zone` the body's resolution. Twin straight edges are one
/// edge first ([`glue_twins`]).
fn edges(m: &mut Imprint, free: bool, zone: f64) -> Result<(), BooleanError> {
    glue_twins(&mut m.draft)?;
    let mut gone = Vec::new();
    let mut pinched = Vec::new();
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        let collapsed = matches!(e.shape(), Some(EdgeShape::Collapsed));
        match fins.as_slice() {
            [] => gone.push(e.id()),
            [_] if collapsed => {}
            [_, _] => {}
            [_] if free => {}
            [_] => return Err(defect()),
            _ => pinched.push(e.id()),
        }
    }
    for e in gone {
        m.draft.remove_edge(e);
    }
    for e in pinched {
        pinch::order_fins(&mut m.draft, e, free, zone)?;
    }
    Ok(())
}

/// Removes the vertices no edge ends at, and no shell holds.
fn vertices(m: &mut Imprint) {
    let mut used: BTreeSet<VertexId> = BTreeSet::new();
    for e in m.draft.edges() {
        used.extend(e.ends());
    }
    for s in m.draft.shells() {
        used.extend(s.record().lone_vertices.iter().copied());
    }
    let gone: Vec<VertexId> = m
        .draft
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !used.contains(v))
        .collect();
    for v in gone {
        m.draft.remove_vertex(v);
    }
}

/// Joins two edges that meet at a vertex no other edge ends at, run on along one curve and
/// bound the same faces the same way, whichever way each line is stored: the vertex goes.
///
/// Each join rewrites its faces' loops, resolving only the joined edge's uses: the others
/// keep the pcurves and bounds the face holds ([`KeptUses`]). A face of `n` joins so writes
/// each use about once rather than `n` times (PF34: a helix wall's joins made the union
/// quadratic in the turns), and a joined top, with edges up to a zone off it and so without
/// an exact pcurve, still loses the vertices on its straight runs (PF605).
///
/// Only the vertices in `joinable` go (`PF1686`, the pin's `boolean_post_process` vertex
/// list): where the operands meet (the merged points) and the ends of the edges the merge
/// took out. An operand's own vertex between two of its edges stays, as the operand had it.
///
/// Each join scans every edge's ends: a unit of `budget` and a poll of `stop` a join (row
/// `PF1443`).
fn join_edges(
    ops: Operands<'_>,
    m: &mut Imprint,
    joinable: &BTreeSet<VertexId>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut kept = BTreeSet::new();
    let mut uses: BTreeMap<FaceId, KeptUses> = BTreeMap::new();
    loop {
        budget.charge(1)?;
        stop.check()?;
        let mut ends: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for e in m.draft.edges() {
            for v in e.ends() {
                ends.entry(v).or_default().push(e.id());
            }
        }
        let mut joined = false;
        for (v, es) in ends {
            let (Some(&e0), Some(&e1), 2) = (es.first(), es.get(1), es.len()) else {
                continue;
            };
            if e0 == e1 || kept.contains(&v) || !joinable.contains(&v) {
                continue;
            }
            if let Some(plan) = join_plan(ops, m, v, e0, e1) {
                if apply_join(m, v, &plan, doc, &mut uses)? {
                    joined = true;
                    break;
                }
                kept.insert(v);
            }
        }
        if !joined {
            return Ok(());
        }
    }
}

/// A closed curve's period.
const fn period(c: &Curve) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        _ => None,
    }
}

/// The interval of `curve` from `i0`'s start running on through `i1`, when `i1` starts where
/// `i0` ends, up to a whole period and `slack` (radians or the curve's parameter) besides
/// rounding; `None` if it does not, or if the two pass more than a period. The run ends at
/// most at the end of a curve that has one (PF1769): `i1` shifted by `shift`, a rounding of
/// the join's own tolerance, would otherwise end a rounding past a NURBS curve's knot range.
pub(crate) fn run_on(curve: &Curve, i0: Extent1d, i1: Extent1d, slack: f64) -> Option<Extent1d> {
    let shift = i0.max() - i1.min();
    let period = period(curve);
    let fits = shift.abs() <= 1e-12 * (1.0 + i0.max().abs()) + slack
        || period.is_some_and(|p| {
            let k = (shift / p).round();
            k != 0.0 && (shift - k * p).abs() <= 1e-12 * (1.0 + p) + slack
        });
    if !fits {
        return None;
    }
    let end = i1.max() + shift;
    if period.is_some_and(|p| end - i0.min() > p * (1.0 + 1e-12)) {
        return None;
    }
    let end = match curve.domain() {
        ParamDomain::Bounded(d) => end.min(d.max()),
        _ => end,
    };
    Extent1d::new(i0.min(), end)
}

/// Whether `b` is the circle `a` written in another frame, each within `reach` of the
/// other: `Some((at, slack))`, `b`'s parameter `t` being
/// `a`'s `t + at`, and `slack` the angle `reach` spans on `a`. Their frames' normals must lie
/// on one side (as the bound this test replaced read them; PF3005 open: whether the senses
/// should sign them), and the circles be one within `reach` ([`same_circle`], the kernel's
/// one closed-form test).
fn one_circle(a: &scx_curve::Circle, b: &scx_curve::Circle, reach: f64) -> Option<(f64, f64)> {
    let (fa, fb) = (a.frame(), b.frame());
    let sa = a.sense().sign();
    let ra = a.radius().mm();
    let one_side = fa.z().as_vec().dot(fb.z().as_vec()) > 0.0;
    if !(one_side && ra > reach && same_circle(a, b, reach)) {
        return None;
    }
    // `b`'s start on `a`: its x axis in `a`'s (x, sense y).
    let x = fb.x().as_vec();
    let at = scx_num::fmath::atan2(x.dot(fa.y().as_vec()) * sa, x.dot(fa.x().as_vec()));
    Some((at, reach / ra))
}

/// How two edges become one: `keep` absorbs `gone`, over `interval` from `ends[0]` to
/// `ends[1]`.
struct Join {
    keep: EdgeId,
    gone: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    faces: Vec<FaceId>,
    /// The joined edge's accuracy ([`joined_accuracy`]).
    accuracy: Option<Arc<Recorded>>,
}

/// The one line two pieces of line lie on, `a` running into their vertex and `b` out of it,
/// and its interval from `a`'s start to `b`'s end: `a`'s line if `keep_a`, else `b`'s. Both
/// must run the same way, and every end of both lie within `reach` of that line.
pub(crate) fn lines_run_on(
    (l0, i0): (&scx_curve::Line, Extent1d),
    (l1, i1): (&scx_curve::Line, Extent1d),
    keep_a: bool,
    reach: f64,
) -> Option<(scx_curve::Line, Extent1d)> {
    if l0.direction().dot(l1.direction()) <= 0.0 {
        return None;
    }
    let line = if keep_a { l0 } else { l1 };
    let ends = [
        l0.point(i0.min()),
        l0.point(i0.max()),
        l1.point(i1.min()),
        l1.point(i1.max()),
    ];
    let off = |p: scx_num::vector3d::Point3| {
        (p - line.origin()).cross(line.direction()).length() / line.direction().length()
    };
    if ends.into_iter().any(|p| off(p) > reach) {
        return None;
    }
    // On the kept line: its parameter at the far end of the other.
    let t = |p: scx_num::vector3d::Point3| {
        (p - line.origin()).dot(line.direction()) / line.direction().length_squared()
    };
    let (s, e) = (t(l0.point(i0.min())), t(l1.point(i1.max())));
    Some((*line, Extent1d::new(s, e)?))
}

/// The edge run the other way, `C'(t) = C(-t)`, its interval negated: exact for a line and a
/// circle (the same points to the bit). `None` for every other curve.
pub(crate) fn backwards(curve: &Curve, i: Extent1d) -> Option<(Curve, Extent1d)> {
    let back = match curve {
        Curve::Line(l) => Curve::Line(l.reversed()),
        Curve::Circle(c) => Curve::Circle(c.reversed()),
        _ => return None,
    };
    Some((back, Extent1d::new(-i.max(), -i.min())?))
}

/// How `e0` and `e1` become one at `v`, if they run on there.
///
/// Which way an edge is stored says nothing about the solid: a section line runs along the
/// cross product of its planes' normals, which a mirror turns over against the operands' own
/// edges. So where both run into `v`, or both out of it, the edge that goes is read
/// [`backwards`] (PF904), its ends swapped and its fins' senses turned, and then tested as
/// any other; the edge kept is never turned, so its uses' senses stand. Two pieces that fold
/// back on each other have opposite directions once one is turned, and stay apart.
fn join_plan(ops: Operands<'_>, m: &Imprint, v: VertexId, e0: EdgeId, e1: EdgeId) -> Option<Join> {
    let (keep, gone) = (m.draft.edge(e0.min(e1))?, m.draft.edge(e0.max(e1))?);
    let closed = |e: [VertexId; 2]| e[0] == e[1];
    if closed(keep.ends()) || closed(gone.ends()) {
        return None;
    }
    let runs_in = keep.ends()[1] == v;
    let turned = runs_in == (gone.ends()[1] == v);
    let (
        Some(EdgeShape::Curve {
            curve: ck,
            interval: ik,
        }),
        Some(EdgeShape::Curve {
            curve: cg,
            interval: ig,
        }),
    ) = (keep.shape(), gone.shape())
    else {
        return None;
    };
    let (back, gone_ends);
    let (cg, ig) = if turned {
        back = backwards(cg, *ig)?;
        gone_ends = [gone.ends()[1], gone.ends()[0]];
        (&back.0, &back.1)
    } else {
        gone_ends = gone.ends();
        (cg, ig)
    };
    let mut fa: Vec<_> = keep
        .fins()
        .map(|f| (f.face, f.sense == Sense::Forward))
        .collect();
    let mut fb: Vec<_> = gone
        .fins()
        .map(|f| (f.face, (f.sense == Sense::Forward) != turned))
        .collect();
    fa.sort();
    fb.sort();
    if fa != fb || fa.is_empty() {
        return None;
    }
    // `first` runs into `v`, `second` out of it.
    let (first, second) = if runs_in { (keep, gone) } else { (gone, keep) };
    let ((c0, i0), (c1, i1), ends) = if runs_in {
        ((ck, ik), (cg, ig), [keep.ends()[0], gone_ends[1]])
    } else {
        ((cg, ig), (ck, ik), [gone_ends[0], keep.ends()[1]])
    };
    // A vertex in a pole zone of a face the edges bound stays (BO33b): it is the end a use
    // passing that near the pole needs, the joined edge would pass the pole without one.
    let at = m.draft.vertex(v)?.point();
    let zone = ops.a.resolution().zone().mm()
        + ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
    let beside = fa.iter().any(|&(f, _)| {
        m.draft
            .face(f)
            .is_some_and(|g| poles(g.surface()).iter().any(|p| p.distance(at) <= zone))
    });
    if beside {
        return None;
    }
    // The kept piece's accuracy, but where two pieces of one curve or two lines join
    // ([`joined_accuracy`]).
    let mut accuracy = keep.accuracy().map(|r| Arc::new(*r));
    let (curve, interval) = if c0 == c1 {
        accuracy = joined_accuracy(first.accuracy(), second.accuracy());
        (c0.clone(), run_on(c0, *i0, *i1, 0.0)?)
    } else if let (Curve::Circle(k0), Curve::Circle(k1)) = (c0, c1) {
        // One circle written in two frames (a profile's two arcs, each turned or cut with
        // its own start; MR1r): the second's interval read in the first's frame runs on.
        if first.accuracy() != second.accuracy() {
            return None;
        }
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        let (at, slack) = one_circle(k0, k1, reach)?;
        let i1 = Extent1d::new(i1.min() + at, i1.max() + at)?;
        (c0.clone(), run_on(c0, *i0, i1, slack)?)
    } else if let (Curve::Line(l0), Curve::Line(l1)) = (c0, c1) {
        // One line within the edges' coincidence: every end of both pieces lies that near
        // the kept line, so the absorbed piece runs along it nowhere farther (a near-coplanar
        // front merged across its jog, §14.42). The joined edge claims the larger of the two
        // pieces' accuracies ([`joined_accuracy`]), so it covers each (PF1179: a joined top's
        // run, one piece on the plane, the other recorded its gap off it).
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        let (line, i) = lines_run_on((l0, *i0), (l1, *i1), runs_in, reach)?;
        accuracy = joined_accuracy(first.accuracy(), second.accuracy());
        (Curve::Line(line), i)
    } else {
        return None;
    };
    Some(Join {
        keep: keep.id(),
        gone: gone.id(),
        curve,
        interval,
        ends,
        faces: fa.into_iter().map(|f| f.0).collect(),
        accuracy,
    })
}

/// The accuracy an edge joined from two pieces of one curve claims: the larger of theirs,
/// so it covers each piece, Sampled where either is ([`Basis::join`]); `None` only where
/// both are exact.
fn joined_accuracy(a: Option<&Recorded>, b: Option<&Recorded>) -> Option<Arc<Recorded>> {
    match (a, b) {
        (None, None) => None,
        (Some(r), None) | (None, Some(r)) => Some(Arc::new(*r)),
        (Some(p), Some(q)) => {
            let (wide, narrow) = if p.acc.length().mm() >= q.acc.length().mm() {
                (p, q)
            } else {
                (q, p)
            };
            Some(Arc::new(Recorded {
                acc: wide.acc,
                basis: wide.basis.join(narrow.basis),
            }))
        }
    }
}

/// Joins `j` at `v`, or leaves both edges (`false`) when a face has no exact pcurve for
/// the joined curve (BO24: two pieces of a traced section, each with its own pcurve, can
/// join into a curve neither the closed forms nor the fitter take). It leaves them too, before
/// touching either, when the joined curve turns round a face's surface further than a
/// body's edge may ([`turns_past_check`]: a thread's crest, cut by the rod's seam once a
/// turn, would run on across it). The pieces keep their pcurves then.
fn apply_join(
    m: &mut Imprint,
    v: VertexId,
    j: &Join,
    doc: Document,
    uses: &mut BTreeMap<FaceId, KeptUses>,
) -> Result<bool, BooleanError> {
    let mut faces = j.faces.clone();
    faces.dedup();
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        if turns_past_check(view.surface(), &j.curve, j.interval, doc.resolution()) {
            return Ok(false);
        }
    }
    // Seeded from the faces as they stand, before the kept edge takes the joined curve.
    for &f in &faces {
        if let Entry::Vacant(e) = uses.entry(f) {
            e.insert(m.draft.kept_uses(f, &doc).ok_or_else(defect)?);
        }
    }
    let (shape, ends, accuracy) = {
        let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
        let old = (g.shape.clone(), g.ends, g.accuracy.clone());
        g.shape = EdgeShape::Curve {
            curve: j.curve.clone(),
            interval: j.interval,
        };
        g.ends = j.ends;
        g.accuracy.clone_from(&j.accuracy);
        old
    };
    let mut written = Vec::with_capacity(faces.len());
    let mut taken = Vec::with_capacity(faces.len());
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .filter(|u| u.edge != j.gone)
                    .map(|u| (u.edge, u.sense))
                    .collect()
            })
            .collect();
        let kept = uses.get_mut(&f).ok_or_else(defect)?;
        taken.push((f, kept.take(j.keep)));
        match m.draft.exact_loops_kept(view.surface(), &loops, &doc, kept) {
            Ok(w) => written.push(w),
            Err(e) if e.kind() == ErrorKind::Unsupported => {
                let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
                g.shape = shape;
                g.ends = ends;
                g.accuracy = accuracy;
                // The edge's uses are the piece's again: a joined top's may have no exact
                // pcurve to resolve them from.
                for (f, was) in taken {
                    if let Some(k) = uses.get_mut(&f) {
                        k.put_back(was);
                    }
                }
                return Ok(false);
            }
            Err(e) => return Err(loops_error(&e, Side::A.operand(), f)),
        }
    }
    m.draft.merge_edge(j.gone, j.keep).ok_or_else(defect)?;
    for (f, w) in faces.into_iter().zip(written) {
        m.draft
            .edit_face(f, |r| {
                for (lp, w) in r.loops.iter_mut().zip(w) {
                    lp.uses.retain(|u| u.edge != j.gone);
                    for (u, w) in lp.uses.iter_mut().zip(w.uses) {
                        u.geom = w.geom;
                        u.bound = w.bound;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    m.draft.remove_vertex(v);
    Ok(true)
}

/// Gives each connected set of kept faces its region and shells.
fn shells(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let live: Vec<FaceId> = kept
        .keys()
        .copied()
        .filter(|f| m.draft.face(*f).is_some())
        .collect();
    let mut set = Joins::new(live.iter().copied());
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        if let [f, g] = fins.as_slice() {
            set.join(f.face, g.face);
        }
    }
    let mut comps: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &f in &live {
        comps.entry(set.root(f)).or_default().push(f);
    }
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    // Each set's material shell and void shell.
    let mut pairs: Vec<(ShellId, ShellId)> = Vec::new();
    for faces in comps.values() {
        let reuse = faces
            .iter()
            .find(|f| kept.get(f).is_some_and(|k| k.side == Side::A))
            .and_then(|&f| {
                let k = kept.get(&f)?;
                let sides = m.draft.face(f)?.record().sides;
                let (mat, void) = if k.back {
                    (sides[1], sides[0])
                } else {
                    (sides[0], sides[1])
                };
                let solid = |s: ShellId| {
                    m.draft
                        .shell(s)
                        .and_then(scx_brep::Shell::region)
                        .map(scx_brep::Region::is_solid)
                };
                let ok = mat != void
                    && !claimed.contains(&mat)
                    && !claimed.contains(&void)
                    && solid(mat) == Some(true)
                    && solid(void) == Some(false);
                ok.then_some((mat, void))
            });
        let (mat, void) = if let Some(p) = reuse {
            p
        } else {
            let r = m.draft.add_region(true).map_err(|_| defect())?;
            let mat = m
                .draft
                .add_shell(ShellRecord::new(r))
                .map_err(|_| defect())?;
            let void = m
                .draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|_| defect())?;
            (mat, void)
        };
        claimed.insert(mat);
        claimed.insert(void);
        pairs.push((mat, void));
        for &f in faces {
            let back = kept.get(&f).is_some_and(|k| k.back);
            let want = if back { [void, mat] } else { [mat, void] };
            if m.draft.face(f).is_some_and(|v| v.record().sides != want) {
                m.draft.face_mut(f).ok_or_else(defect)?.sides = want;
            }
        }
    }
    // Every void starts in the outside, and [`pinch::nest`] finds which of several is a cavity's.
    // A shell reused from `a` may have been a cavity's while the set it now bounds is a lump's: a
    // piece cut out of `a` beside its cavity keeps faces of the cavity and none of `a`'s outside
    // (PF940).
    for &(_, void) in &pairs {
        let record = m.draft.shell(void).ok_or_else(defect)?.record();
        if record.region != RegionId::OUTSIDE {
            m.draft.shell_mut(void).ok_or_else(defect)?.region = RegionId::OUTSIDE;
        }
    }
    let moved = pinch::link(&mut m.draft, &mut claimed)?;
    unused(m, &claimed);
    if pairs.len() > 1 {
        let to = |s: ShellId| moved.get(&s).copied().unwrap_or(s);
        let mirrored: Vec<(ShellId, ShellId)> = pairs
            .iter()
            .copied()
            .filter(|(mat, void)| !moved.contains_key(mat) && !moved.contains_key(void))
            .filter(|(mat, void)| !moved.values().any(|r| r == mat || r == void))
            .collect();
        let mut all: Vec<ShellId> = pairs.iter().flat_map(|&(a, b)| [to(a), to(b)]).collect();
        all.sort_unstable();
        all.dedup();
        // `pairs` is in `comps`' order: each set beside its shells.
        let whole: Vec<Option<Sign>> = pairs
            .iter()
            .zip(comps.values())
            .map(|(_, faces)| whole_shell(ops, m, kept, absorbed, faces))
            .collect();
        let mut known: BTreeMap<ShellId, Sign> = BTreeMap::new();
        // A shell is made of the sets of the pairs it holds (one when no link joined it).
        // Signed volume adds over closed sets, so where every set is an operand shell whole
        // and all are of one sign, the shell has it (a void shell the opposite). Anything
        // else is measured.
        let mut joined: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        let mut voids: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        for (&(mat, void), &s) in pairs.iter().zip(&whole) {
            joined.entry(to(mat)).or_default().push(s);
            voids.entry(to(void)).or_default().push(s);
        }
        let all_of = |v: &[Option<Sign>]| match v.first().copied().flatten() {
            Some(first) if v.iter().all(|&s| s == Some(first)) => Some(first),
            _ => None,
        };
        for (root, v) in &joined {
            if let Some(s) = all_of(v) {
                known.insert(*root, s);
            }
        }
        for (root, v) in &voids {
            if let Some(s) = all_of(v) {
                known.insert(*root, flip(s));
            }
        }
        pinch::nest(&mut m.draft, &all, &mirrored, &known, doc, budget, stop)?;
        unused(m, &claimed);
    }
    Ok(())
}

/// The sign of the volume a set of kept faces bounds from its material side, where the set
/// is one operand shell whole: each face with all the pieces of its operand face (a piece
/// merged away is in its survivor, which took nothing of another face), all of one operand,
/// all the shell's faces, each once (no sheet), its material on one side of that
/// shell. Its surface is the operand shell's, so its sign is the operand's: a shell of
/// the outside is negative, the one shell of a region positive (a valid operand's, as
/// classification already trusts). `None` where that does not settle it (a region with a
/// cavity), and nesting measures the sign (§14.42).
fn whole_shell(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    faces: &[FaceId],
) -> Option<Sign> {
    let first = kept.get(faces.first()?)?;
    let body = ops.of(first.side);
    // The operand side the draft's material is on: the back where the face is kept with
    // its material behind it.
    let at = |k: &Kept| {
        if k.back {
            FaceSide::Back
        } else {
            FaceSide::Front
        }
    };
    let shell = body.face(first.of)?.shell(at(first));
    let set: BTreeSet<FaceId> = faces.iter().copied().collect();
    // A piece merged away is covered by its survivor.
    let live = |p: FaceId| absorbed.get(&p).map_or(p, |&(s, _, _)| s);
    let mut ofs = BTreeSet::new();
    let mut covered = BTreeSet::new();
    for f in faces {
        let k = kept.get(f)?;
        // Every piece of its operand face is in the set (a face cut by a contact edge still
        // covers its surface).
        let all = m.pieces.get(&(k.side, k.of))?;
        if k.side != first.side
            || !all.iter().all(|&p| set.contains(&live(p)))
            || body.face(k.of)?.shell(at(k)).id() != shell.id()
        {
            return None;
        }
        if ofs.insert(k.of) {
            covered.extend(all.iter().map(|&p| live(p)));
        }
    }
    // Nothing of another operand face was merged into the set.
    if absorbed
        .values()
        .any(|&(s, side, of)| set.contains(&s) && (side != first.side || !ofs.contains(&of)))
    {
        return None;
    }
    let mut sides = 0;
    for (f, _) in shell.faces() {
        sides += 1;
        if !ofs.contains(&f.id()) {
            return None;
        }
    }
    if sides != ofs.len() || covered.len() != faces.len() {
        return None;
    }
    let region = shell.region();
    if region.is_outside() {
        Some(Sign::Negative)
    } else if region.shells().count() == 1 {
        Some(Sign::Positive)
    } else {
        None
    }
}

/// The opposite sign.
const fn flip(s: Sign) -> Sign {
    match s {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
    }
}

/// Removes the shells no face bounds, and the regions no shell bounds.
pub(crate) fn unused(m: &mut Imprint, claimed: &BTreeSet<ShellId>) {
    let gone: Vec<ShellId> = m
        .draft
        .shells()
        .filter(|s| {
            !claimed.contains(&s.id())
                && s.record().wires.is_empty()
                && s.record().lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    for s in gone {
        m.draft.remove_shell(s);
    }
    let used: BTreeSet<RegionId> = m.draft.shells().map(|s| s.record().region).collect();
    let gone: Vec<RegionId> = m
        .draft
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in gone {
        m.draft.remove_region(r);
    }
}
