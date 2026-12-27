// Written for solidcorex. Apache-2.0.
//! [`blend_open`]: a blend whose set-back corners are left open (the pin's ops
//! `blend::open_corners` under `Corners::Open`, the app's `blend_setback_open`).
//!
//! The blend is [`blend_with`]'s; each setback corner it fills (a [`MadeCorner`]) is then taken
//! off again with [`scx_local::remove_faces`], so the result is a sheet whose free edges are
//! the holes' edges, one [`Hole`] per filled corner. The caller fills or caps the holes its
//! own way.
//!
//! **Each patch must be a disc** between the faces round it, as the pin required: every edge
//! of a fill face that is not shared with another face of the same fill lies between that
//! fill face and exactly one other face, which is in no fill, and those edges close one loop.
//! Anything else is [`OpenError::NotADisc`], decided on the blended solid before anything is
//! removed, where each face's outward side is known.
//!
//! **Order.** The holes are in the fills' order (the plan's) and each names its corner's
//! vertex in the input body; the pin gave them in the order the setbacks were asked, by
//! index, which a caller rebuilds from the vertices. No fill is the blended solid unchanged,
//! with no holes.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide, VertexId};
use scx_local::{LocalError, remove_faces};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;

use crate::insert::{Blended, InsertError, MadeFace, NoItems};
use crate::{BlendAsk, BlendOptions, MadeCorner, blend_with};

/// One edge round an opened corner's hole.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HoleEdge {
    /// The edge.
    pub edge: EdgeId,
    /// The face beside it, outside the hole.
    pub face: FaceId,
    /// Whether that face's boundary, run counter-clockwise about its outward normal (on the
    /// solid, before the corner was opened), runs the edge from its start vertex to its end.
    pub forward: bool,
}

/// An opened corner's hole: its edges in order, each starting where the one before ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hole {
    /// The corner's vertex in the input body (gone from the result).
    pub vertex: VertexId,
    /// The edges round the hole.
    pub edges: Vec<HoleEdge>,
}

/// The sheet a blend with open corners leaves.
#[derive(Debug, Clone)]
pub struct OpenBlended {
    /// The sheet (or the solid, where no corner was filled), what changed from the input and
    /// the work done.
    pub done: Done<NoItems>,
    /// The faces the blend made, as [`Blended::made`]; no fill face is among them.
    pub made: Vec<MadeFace>,
    /// Each opened corner's hole, in the fills' order.
    pub holes: Vec<Hole>,
}

/// Why [`blend_open`] gives no sheet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OpenError {
    /// The blend's own refusal or failure. The scale a [`crate::FillError::SetbackTooShort`]
    /// names here opens the corner; it says nothing of a patch put in the hole, which may
    /// need more ([`crate::blend_patched_sizes`]).
    Blend(InsertError),
    /// A filled corner's faces are not a disc between faces outside every fill (the module
    /// docs).
    NotADisc {
        /// The corner's vertex in the input body.
        vertex: VertexId,
    },
    /// The fills' removal failed.
    Remove(LocalError),
}

impl OpenError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Blend(e) => e.kind(),
            Self::NotADisc { .. } => ErrorKind::Unsupported,
            Self::Remove(e) => e.kind(),
        }
    }
}

/// `body` with `asks` blended under `opts` and every setback corner's fill taken off again,
/// its hole returned (the module docs). The work is the blend's and the removal's.
///
/// # Errors
///
/// [`OpenError::Blend`] with [`blend_with`]'s error; [`OpenError::NotADisc`] for a fill
/// that is not a disc between faces outside every fill; [`OpenError::Remove`] with
/// [`remove_faces`]' error.
pub fn blend_open(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<OpenBlended, OpenError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blend_with(body, asks, opts, cx).map_err(OpenError::Blend)?;
    let fills: Vec<&MadeCorner> = corners.iter().filter(|c| c.is_filled()).collect();
    if fills.is_empty() {
        return Ok(OpenBlended {
            done,
            made,
            holes: Vec::new(),
        });
    }
    let any: BTreeSet<FaceId> = fills
        .iter()
        .flat_map(|f| f.faces().iter().copied())
        .collect();
    let holes = fills
        .iter()
        .map(|fill| {
            rim(&done.body, fill, &any).ok_or_else(|| OpenError::NotADisc {
                vertex: fill.vertex(),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let gone: Vec<FaceId> = any.into_iter().collect();
    let removal = remove_faces(&done.body, &gone, cx).map_err(OpenError::Remove)?;
    let mut sheet = removal.done;
    let work = done.report.work.saturating_add(sheet.report.work);
    let changes = done.changes.then(sheet.changes, &sheet.body, |o| o);
    let mut report = done.report;
    report.work = work;
    report.warnings.append(&mut sheet.report.warnings);
    report.raised.append(&mut sheet.report.raised);
    Ok(OpenBlended {
        done: Done::new(sheet.body, changes, report),
        made,
        holes,
    })
}

/// The hole `fill` leaves in `body` once every fill's faces (`any`) are off: the edges round
/// it in loop order, each as the face outside runs it about its outward normal; `None` where
/// the fill is not a disc between faces outside every fill.
fn rim(body: &Brep, fill: &MadeCorner, any: &BTreeSet<FaceId>) -> Option<Hole> {
    let mine: BTreeSet<FaceId> = fill.faces().iter().copied().collect();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut rim: Vec<(HoleEdge, [VertexId; 2])> = Vec::new();
    for &f in fill.faces() {
        for u in body.face(f)?.uses() {
            let edge = u.edge();
            if !seen.insert(edge.id()) {
                continue;
            }
            let fins: Vec<_> = edge.fins().collect();
            let mut outside = fins.iter().filter(|x| !mine.contains(&x.face));
            let (Some(other), more) = (outside.next(), outside.next()) else {
                continue; // between two faces of the fill
            };
            if more.is_some() || fins.len() != 2 || any.contains(&other.face) {
                return None;
            }
            // the fin's sense is against the face's natural normal; the outward normal is
            // the natural one where the material is behind the face
            let solid_front = body
                .face(other.face)?
                .shell(FaceSide::Front)
                .region()
                .is_solid();
            let forward = (other.sense == Sense::Forward) != solid_front;
            let [s, t] = edge.ends();
            let ends = if forward { [s, t] } else { [t, s] };
            rim.push((
                HoleEdge {
                    edge: edge.id(),
                    face: other.face,
                    forward,
                },
                ends,
            ));
        }
    }
    let (&(front, [start, mut end]), _) = rim.split_first()?;
    let mut used = vec![false; rim.len()];
    *used.first_mut()? = true;
    let mut edges = vec![front];
    // each turn takes a rim edge not yet in the hole, so it ends within the rim's length
    while end != start {
        let mut next = None;
        for (i, (_, [s, _])) in rim.iter().enumerate() {
            if !used.get(i).copied().unwrap_or(true) && *s == end {
                if next.is_some() {
                    return None;
                }
                next = Some(i);
            }
        }
        let i = next?;
        *used.get_mut(i)? = true;
        let (h, [_, t]) = *rim.get(i)?;
        edges.push(h);
        end = t;
    }
    (edges.len() == rim.len()).then_some(Hole {
        vertex: fill.vertex(),
        edges,
    })
}
