// Written for solidcorex. Apache-2.0.
//! [`blend_patched`]: a blend whose set-back corners are opened ([`blend_open`]) and each filled
//! by [`scx_repair::patch_loop`] in one operation (row `PF8800`), and [`blend_patched_sizes`],
//! the setbacks such a blend builds with where the ones asked are too short.
//!
//! **Why one operation.** A corner's opening is cut by the blend's own fill, which certifies at
//! smaller setbacks than the patch that takes its place meets its faces at: the size
//! [`blend_open`] names is what the opening needs. Only the two together say what builds.
//!
//! **The patch's origin.** Each patch face is made from the picked edges that meet at its
//! corner and the corner itself ([`patch_origins`]).
//!
//! **The sizes.** [`blend_patched_sizes`] runs the whole blend over and over, so it is a call
//! of its own, for whoever shows the answer; [`blend_patched`] says only which corner failed
//! and why. It raises the first corner that is too short to a size it is no longer too short
//! at, then the next, each on its own scale of the setbacks asked there, in whole thousandths
//! of a millimetre rounded up, so that a size printed to six places is the size that was
//! built. Every corner is opened before any is patched, so a corner raised for its opening may
//! be too short again for its patch, and is raised once for each ([`Stage`]). The last run,
//! all of them raised, is built whole and checked before any is named.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, FaceId, Origin, Origins, VertexId};
use scx_check::{CheckError, Findings, Scope};
use scx_make::{CurvatureJump, PatchError, PatchUnsupported};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_repair::{Continuity, Join, PatchCause, RepairCause, RepairError, patch_loop};

use crate::insert::{InsertError, MadeFace};
use crate::open_corners::{OpenBlended, OpenError, blend_open};
use crate::setback::{Monotone, ScaleFound, ScaleGrid, search_scale};
use crate::{BlendAsk, BlendOptions, FillError, HoleError, SetBack, SetbackError};

/// How the opened corners are filled.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerPatchSpec {
    /// How each patch meets the faces round it.
    pub continuity: Continuity,
    /// The most curvature jump (1/mm) a patch may report ([`ReportedJump`]): finite and not
    /// negative. It binds the figure, not the surfaces: a bound may be over it where the jump
    /// itself is not, a reading at stations may miss a larger one between them, and a patch
    /// that reports no jump passes. `None` for no limit but the patch's own.
    pub most_reported_jump: Option<f64>,
}

/// The largest curvature jump a patch reports to the faces beside it: of
/// [`scx_repair::Hole::jumps`], of [`scx_repair::Hole::matched`], and of
/// [`scx_repair::Hole::iso`].
///
/// A matched fill's figure (a G2 patch's) is sampled, and leaves out the stretch beside each
/// corner of the hole: 15 per cent ([`scx_make::FADE_SHARE`]) of the run to the next corner. The
/// curvature is free there on purpose, since the faces that meet at the corner ask two. A corner
/// is where the loop turns by more than a degree, so a run may be several edges.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReportedJump {
    /// The figure (1/mm).
    pub jump: f64,
    /// What it rests on.
    pub basis: JumpBasis,
}

/// What a [`ReportedJump`] rests on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JumpBasis {
    /// Every figure is a proved bound: no jump is larger.
    Bounded,
    /// One at least was read at stations: a jump between them may be larger.
    Sampled,
}

/// One corner's patch.
#[derive(Debug, Clone, PartialEq)]
pub struct CornerPatch {
    /// The corner's vertex in the input body (gone from the result).
    pub vertex: VertexId,
    /// The patch. Its `faces`, `joins` and `inner` name the result's faces and edges; its
    /// `edges` (and `jumps`, in their order) are the hole's as it stood when it was filled, in a
    /// sheet that is not kept.
    pub patch: scx_repair::Hole,
    /// The curvature jump it reports; `None` where it reports none, which is not a jump of 0.
    pub jump: Option<ReportedJump>,
}

/// A blend with its set-back corners patched.
#[derive(Debug, Clone)]
pub struct BlendPatched {
    /// The body, what changed from the input body and the work done.
    pub done: Done<PatchCause>,
    /// The faces the blend made ([`crate::Blended::made`]); no patch is among them.
    pub made: Vec<MadeFace>,
    /// Each set-back corner's patch, in the plan's order.
    pub patches: Vec<CornerPatch>,
}

/// Why [`blend_patched`] gives no body: the first failure.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PatchedError {
    /// The blend, or the opening of its corners. A setback too short for the opening is here;
    /// the scale it names is the opening's, which a patch may not build at.
    Open(OpenError),
    /// A corner's patch is refused or fails.
    Patch {
        /// The corner's vertex in the input body.
        vertex: VertexId,
        /// The cause; what it names is the opened sheet's, not the input body's.
        cause: RepairError,
    },
    /// A corner's patch reports a curvature jump over [`CornerPatchSpec::most_reported_jump`].
    /// It does not show that the corner's setbacks are too short.
    Jump {
        /// The corner's vertex in the input body.
        vertex: VertexId,
        /// What the patch reports.
        jump: ReportedJump,
        /// The most asked.
        most: f64,
    },
    /// [`CornerPatchSpec::most_reported_jump`] is not finite, or negative.
    MostJump {
        /// The limit given.
        most: f64,
    },
    /// The body builds as asked and [`scx_check::check`] finds a fault in it: only of
    /// [`blend_patched_sizes`], which checks what it builds.
    Unsound,
    /// [`scx_check::check`] did not finish on a body [`blend_patched_sizes`] built, which says
    /// nothing of the body.
    Check(CheckError),
}

impl PatchedError {
    /// What kind of failure.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Open(e) => e.kind(),
            Self::Patch { cause, .. } => cause.kind(),
            Self::Jump { .. } | Self::MostJump { .. } => ErrorKind::Refused,
            Self::Unsound => ErrorKind::Unsupported,
            Self::Check(e) => e.kind(),
        }
    }

    /// The corner whose setbacks are too short, and for what, where that is the failure.
    fn short(&self) -> Option<(VertexId, Stage)> {
        match self {
            Self::Open(OpenError::Blend(InsertError::Fill {
                vertex,
                cause: FillError::SetbackTooShort { .. },
            })) => Some((*vertex, Stage::Opening)),
            Self::Patch {
                vertex,
                cause:
                    RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
                        cause: PatchError::Unsupported(PatchUnsupported::MatchShort { .. }),
                        ..
                    })),
            }
            | Self::Jump { vertex, .. } => Some((*vertex, Stage::Patch)),
            _ => None,
        }
    }

    /// Whether a setback does not fit on its edge.
    const fn too_long(&self) -> bool {
        matches!(
            self,
            Self::Open(OpenError::Blend(InsertError::Fill {
                cause: FillError::Hole(HoleError::Setback(SetbackError::TooLong { .. })),
                ..
            }))
        )
    }
}

impl core::fmt::Display for PatchedError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            // the opening's own size would not build the patch, so it is not told here
            Self::Open(_) if self.short().is_some() => {
                f.write_str("a corner's setbacks are too short for its opening")
            }
            Self::Open(OpenError::Blend(e)) => write!(f, "{e}"),
            Self::Open(OpenError::NotADisc { .. }) => {
                f.write_str("a corner's own fill is not one piece between the faces round it")
            }
            Self::Open(OpenError::Remove(e)) => write!(f, "a corner is not opened: {e}"),
            Self::Patch { cause, .. } => write!(f, "a corner is not patched: {cause}"),
            Self::Jump { jump, most, .. } => write!(
                f,
                "a corner's patch reports a curvature jump of {} per mm, over {most}",
                jump.jump
            ),
            Self::MostJump { most } => write!(
                f,
                "the most curvature jump asked, {most}, is not a finite number from 0 up"
            ),
            Self::Unsound => f.write_str("the patched body has a fault"),
            Self::Check(e) => write!(f, "the patched body is not checked: {e}"),
        }
    }
}

impl std::error::Error for PatchedError {}

impl scx_brep::Located for PatchedError {
    /// Places of the input body: a patch's cause, or a removal's, names the opened sheet's.
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Open(OpenError::Blend(e)) => e.loci(),
            Self::Open(OpenError::NotADisc { vertex })
            | Self::Patch { vertex, .. }
            | Self::Jump { vertex, .. } => vertex.loci(),
            Self::Open(OpenError::Remove(_))
            | Self::MostJump { .. }
            | Self::Unsound
            | Self::Check(_) => Vec::new(),
        }
    }
}

/// `body` with `asks` blended under `opts` and every setback corner filled by a patch as `spec`
/// says, instead of by the blend's own fill (module docs). With no setback corner it is the
/// blend. The result is not checked here.
///
/// # Errors
///
/// The first failure ([`PatchedError`]).
pub fn blend_patched(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    spec: &CornerPatchSpec,
    cx: &mut Cx<'_>,
) -> Result<BlendPatched, PatchedError> {
    if let Some(most) = spec.most_reported_jump
        && !(most.is_finite() && most >= 0.0)
    {
        return Err(PatchedError::MostJump { most });
    }
    let OpenBlended { done, made, holes } =
        blend_open(body, asks, opts, cx).map_err(PatchedError::Open)?;
    let mut done: Done<PatchCause> = done.kind();
    // each hole's edges as the body stands: a patch may cut the edges it shares with the next
    let mut open: Vec<_> = holes
        .iter()
        .map(|h| h.edges.iter().map(|e| e.edge).collect::<Vec<_>>())
        .collect();
    let mut patches: Vec<CornerPatch> = Vec::with_capacity(holes.len());
    for (i, hole) in holes.iter().enumerate() {
        let vertex = hole.vertex;
        let edges = open.get(i).map_or(&[][..], Vec::as_slice);
        let patched = patch_loop(&done.body, edges, spec.continuity, &[], 0.0, cx)
            .map_err(|cause| PatchedError::Patch { vertex, cause })?;
        let (kept, now) = (&patched.done.changes, &patched.done.body);
        for later in open.iter_mut().skip(i + 1) {
            *later = later.iter().flat_map(|&e| kept.edges.kept(e)).collect();
        }
        for CornerPatch { patch: before, .. } in &mut patches {
            let faces = &mut before.faces;
            *faces = faces.iter().flat_map(|&f| kept.faces.kept(f)).collect();
            for joins in [&mut before.joins, &mut before.inner] {
                *joins = joins.iter().flat_map(|j| carried(j, kept, now)).collect();
            }
            // a piece's new id may pass those of the joins after it
            before.joins.sort_by_key(|j| j.edge);
        }
        for patch in patched.holes {
            let jump = reported_jump(&patch, spec.continuity);
            if let (Some(most), Some(jump)) = (spec.most_reported_jump, jump)
                && jump
                    .jump
                    .partial_cmp(&most)
                    .is_none_or(core::cmp::Ordering::is_gt)
            {
                return Err(PatchedError::Jump { vertex, jump, most });
            }
            patches.push(CornerPatch {
                vertex,
                patch,
                jump,
            });
        }
        done = done.then(patched.done);
    }
    for CornerPatch { vertex, patch, .. } in &patches {
        let from = patch_origins(body, asks, *vertex);
        for &face in &patch.faces {
            set_origins(&mut done, face, &from);
        }
    }
    Ok(BlendPatched {
        done,
        made,
        patches,
    })
}

/// What the patch of the corner at `v` is made from (module docs): the picked edges that end
/// there and the vertex, of the input body.
fn patch_origins(body: &Brep, asks: &[BlendAsk], v: VertexId) -> Origins {
    let edges = picked_at(body, asks, v).into_iter().map(Origin::Edge);
    Origins::new(edges.chain([Origin::Vertex(v)]).collect())
}

/// The edges of `asks` that end at `v`, in the asks' order.
fn picked_at(body: &Brep, asks: &[BlendAsk], v: VertexId) -> Vec<scx_brep::EdgeId> {
    asks.iter()
        .flat_map(|a| a.edges.iter().copied())
        .filter(|&e| body.edge(e).is_some_and(|e| e.ends().contains(&v)))
        .collect()
}

/// `face`, new in `done`, recorded as made from `from`.
fn set_origins(done: &mut Done<PatchCause>, face: FaceId, from: &Origins) {
    let created = &mut done.changes.faces.created;
    match created.binary_search_by(|(f, _)| f.cmp(&face)) {
        Ok(at) => {
            if let Some(slot) = created.get_mut(at) {
                slot.1 = from.clone();
            }
        }
        Err(at) => created.insert(at, (face, from.clone())),
    }
}

/// `join` in the body `now` that a later patch made of its own with `kept`: one for each piece of
/// its edge that still lies between its two faces. A bound over the edge holds over each piece.
fn carried(join: &Join, kept: &Changes, now: &Brep) -> Vec<Join> {
    let [first, second] = join.faces.map(|f| kept.faces.kept(f));
    let pieces = kept.edges.kept(join.edge).into_iter();
    pieces
        .filter_map(|edge| {
            let beside: Vec<FaceId> = now.edge(edge)?.uses().map(|u| u.face().id()).collect();
            let a = beside.iter().position(|f| first.contains(f))?;
            let b = (0..beside.len())
                .find(|&k| k != a && beside.get(k).is_some_and(|f| second.contains(f)))?;
            Some(Join {
                edge,
                faces: [*beside.get(a)?, *beside.get(b)?],
                tangency: join.tangency,
            })
        })
        .collect()
}

/// What `patch`, asked `continuity`, reports of its curvature jump.
fn reported_jump(patch: &scx_repair::Hole, continuity: Continuity) -> Option<ReportedJump> {
    let jumps = patch.jumps.iter().map(|j| match j {
        CurvatureJump::Within { jump, .. } => (*jump, JumpBasis::Bounded),
        CurvatureJump::Unbounded { sampled } => (*sampled, JumpBasis::Sampled),
    });
    // a matched fill not asked its curvature reads none it holds to
    let matched = (patch.matched.iter())
        .filter(|m| m.curvature_tol.is_finite())
        .map(|m| (m.curvature, JumpBasis::Sampled));
    // an isoparametric fill gives 0 for an order it was not asked
    let iso = (patch.iso.iter())
        .filter(|_| continuity.order() >= 2)
        .filter_map(|i| i.jumps.get(2))
        .map(|&jump| (jump, JumpBasis::Sampled));
    jumps
        .chain(matched)
        .chain(iso)
        .map(|(jump, basis)| ReportedJump { jump, basis })
        .reduce(|a, b| ReportedJump {
            // a figure that is no number is kept: it passes no limit
            jump: if a.jump >= b.jump || a.jump.is_nan() {
                a.jump
            } else {
                b.jump
            },
            basis: if a.basis == JumpBasis::Bounded {
                b.basis
            } else {
                a.basis
            },
        })
}

/// A corner that does not build with the setbacks asked, or whose patch reports too large a jump.
#[derive(Debug, Clone, PartialEq)]
pub struct ShortCorner {
    /// The corner's vertex.
    pub vertex: VertexId,
    /// Why it does not build with the setbacks asked.
    pub why: PatchedError,
    /// The setbacks it was built with, one for each asked at the corner, in whole thousandths
    /// of a millimetre: [`blend_patched`] built the body with these at every corner listed
    /// together, and [`scx_check::check`] at [`Scope::Feature`] completed without a finding
    /// (undecided items may remain). They are not claimed to be the least. `None`: the
    /// search found none up to twice the setbacks asked, before the rounding up, or the room
    /// along their edges; one may still exist.
    pub builds: Option<Vec<SetBack>>,
    /// The curvature jump the corner's patch reports with `builds`; `None` where it reports
    /// none, or without `builds`.
    pub jump: Option<ReportedJump>,
}

/// The corners of [`blend_patched`]'s blend whose setbacks are too short, with setbacks it
/// builds with (module docs), found by building; none where it builds as asked and
/// [`Scope::Feature`] completed without a finding. A corner is met only once those before it are
/// raised, so where the search found none for one the list ends with it, and names none for any.
///
/// `cx.stop` is asked between the builds and by each.
///
/// # Errors
///
/// A failure of the blend as asked that is not a corner too short, [`PatchedError::Unsound`]
/// among them. From any build and its check, the kinds [`ErrorKind::Exhausted`] (each has
/// `cx`'s whole budget: too small a one never reads as setbacks that do not build),
/// [`ErrorKind::Cancelled`] and [`ErrorKind::Defect`].
// perf: about ten to twenty whole builds a short corner (a grid of a thousandth, bisected);
// main named the opening's own size at none
pub fn blend_patched_sizes(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    spec: &CornerPatchSpec,
    cx: &mut Cx<'_>,
) -> Result<Vec<ShortCorner>, PatchedError> {
    let mut short: Vec<ShortCorner> = Vec::new();
    // each raise made, and the scale each corner stands at, in thousandths
    let mut done: Vec<(VertexId, Stage)> = Vec::new();
    let mut scales: BTreeMap<VertexId, u32> = BTreeMap::new();
    let mut raised = opts.clone();
    loop {
        let why = match attempt(body, asks, &raised, spec, cx)? {
            Tried::Builds(jumps) => {
                for s in &mut short {
                    s.jump = (jumps.iter().find(|(v, _)| *v == s.vertex)).and_then(|(_, j)| *j);
                }
                return Ok(short);
            }
            Tried::Wrong if short.is_empty() => return Err(PatchedError::Unsound),
            Tried::Wrong => return Ok(unnamed(short)),
            Tried::Fails(e) => e,
        };
        let turn = match why.short() {
            Some(turn) if !done.contains(&turn) => turn,
            None if short.is_empty() => return Err(why),
            // raised for that already, or failing otherwise: they do not build together
            _ => return Ok(unnamed(short)),
        };
        let (vertex, _) = turn;
        if short.iter().all(|s| s.vertex != vertex) {
            short.push(ShortCorner {
                vertex,
                why,
                builds: None,
                jump: None,
            });
        }
        let corner = Raise {
            asked: picked_at(body, asks, vertex)
                .into_iter()
                .filter_map(|edge| {
                    opts.asked(edge, vertex).map(|distance| SetBack {
                        edge,
                        vertex: Some(vertex),
                        distance,
                    })
                })
                .collect(),
            turn,
            from: scales
                .get(&vertex)
                .copied()
                .unwrap_or(ScaleGrid::THOUSANDTHS.ends()[0]),
            done: &done,
        };
        let Some(scale) = corner.search(body, asks, &raised, spec, cx)? else {
            return Ok(unnamed(short));
        };
        let sets = scaled(&corner.asked, scale);
        raised = with(&raised, &sets);
        scales.insert(vertex, scale);
        if let Some(s) = short.iter_mut().find(|s| s.vertex == vertex) {
            s.builds = Some(sets);
        }
        done.push(turn);
    }
}

/// `short` with no setbacks named: they do not build together.
fn unnamed(mut short: Vec<ShortCorner>) -> Vec<ShortCorner> {
    for s in &mut short {
        s.builds = None;
        s.jump = None;
    }
    short
}

/// What a corner's setbacks are too short for: all openings come before any patch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stage {
    Opening,
    Patch,
}

/// What a build came to.
#[derive(Debug, PartialEq)]
enum Tried {
    /// It is built and its check has no finding, with the jump each corner's patch reports.
    Builds(Vec<(VertexId, Option<ReportedJump>)>),
    /// It is built, and the check finds a fault in it.
    Wrong,
    Fails(PatchedError),
}

/// One build of [`blend_patched_sizes`], checked. What says nothing of the setbacks is an error:
/// a build or a check that ran out of its budget or was cancelled, and a defect.
fn attempt(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    spec: &CornerPatchSpec,
    cx: &mut Cx<'_>,
) -> Result<Tried, PatchedError> {
    match blend_patched(body, asks, opts, spec, cx) {
        Ok(got) => {
            let checked = scx_check::check(&got.done.body, cx, Scope::Feature);
            let jumps = got.patches.iter().map(|p| (p.vertex, p.jump)).collect();
            judged(checked, jumps)
        }
        Err(e) => match e.kind() {
            ErrorKind::Exhausted | ErrorKind::Cancelled | ErrorKind::Defect => Err(e),
            ErrorKind::Refused | ErrorKind::Unsupported => Ok(Tried::Fails(e)),
        },
    }
}

/// What a built body's check says of it.
fn judged(
    checked: Result<Findings, CheckError>,
    jumps: Vec<(VertexId, Option<ReportedJump>)>,
) -> Result<Tried, PatchedError> {
    let found = checked.map_err(PatchedError::Check)?;
    // what the check leaves undecided is no fault found, as in a feature's own check
    Ok(if found.list.is_empty() {
        Tried::Builds(jumps)
    } else {
        Tried::Wrong
    })
}

/// `opts` with `sets` asked before all others.
fn with(opts: &BlendOptions, sets: &[SetBack]) -> BlendOptions {
    let mut out = opts.clone();
    out.setbacks = sets.iter().chain(&opts.setbacks).copied().collect();
    out
}

/// `sets` at `i` thousandths of themselves, in whole thousandths of a millimetre rounded up.
fn scaled(sets: &[SetBack], i: u32) -> Vec<SetBack> {
    let up = |mm: f64| (mm * f64::from(i)).ceil() / 1000.0;
    sets.iter()
        .map(|s| SetBack {
            distance: Length::from_mm(up(s.distance.mm())),
            ..*s
        })
        .collect()
}

/// One corner's raise.
struct Raise<'a> {
    /// The setbacks asked at it.
    asked: Vec<SetBack>,
    /// The corner and what it is too short for.
    turn: (VertexId, Stage),
    /// The scale it fails at now, in thousandths of the setbacks asked.
    from: u32,
    /// The raises before it.
    done: &'a [(VertexId, Stage)],
}

/// What a scale of one corner's setbacks came to.
#[derive(Clone, Copy, PartialEq)]
enum At {
    Holds,
    Fails,
    NoRoom,
}

impl Raise<'_> {
    /// What the blend under `opts` came to with this corner at scale `i`.
    fn at(
        &self,
        i: u32,
        body: &Brep,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        spec: &CornerPatchSpec,
        cx: &mut Cx<'_>,
    ) -> Result<At, PatchedError> {
        let opts = with(opts, &scaled(&self.asked, i));
        Ok(match attempt(body, asks, &opts, spec, cx)? {
            Tried::Builds(_) => At::Holds,
            Tried::Wrong => At::Fails,
            Tried::Fails(e) if e.too_long() => At::NoRoom,
            // a corner not raised yet has its turn after this one
            Tried::Fails(e) => match e.short() {
                Some(next) if next.0 != self.turn.0 && !self.done.contains(&next) => At::Holds,
                _ => At::Fails,
            },
        })
    }

    /// The scale, in thousandths, at which this corner is no longer the one that fails
    /// ([`blend_patched_sizes`]), or none found.
    fn search(
        &self,
        body: &Brep,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        spec: &CornerPatchSpec,
        cx: &mut Cx<'_>,
    ) -> Result<Option<u32>, PatchedError> {
        if self.asked.is_empty() {
            return Ok(None);
        }
        let mut seen: BTreeMap<u32, At> = BTreeMap::from([(self.from, At::Fails)]);
        let mut at = |i: u32| -> Result<At, PatchedError> {
            if let Some(&known) = seen.get(&i) {
                return Ok(known);
            }
            let got = self.at(i, body, asks, opts, spec, cx)?;
            seen.insert(i, got);
            Ok(got)
        };
        let [_, mut last] = ScaleGrid::THOUSANDTHS.ends();
        // the greatest scale that has room on the edges, at this corner and at their far ends
        if at(last)? == At::NoRoom {
            let mut fits = self.from;
            while last - fits > 1 {
                let mid = u32::midpoint(fits, last);
                if at(mid)? == At::NoRoom {
                    last = mid;
                } else {
                    fits = mid;
                }
            }
            last = fits;
        }
        let Some(grid) = ScaleGrid::new(self.from, last, 1000) else {
            return Ok(None);
        };
        let search = search_scale(grid, Monotone::unproven(), |k| {
            // a grid scale is its index over 1000, so this is the index again
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let i = (k * 1000.0).round() as u32;
            Ok::<_, PatchedError>(at(i)? == At::Holds)
        })?;
        Ok(match search.found {
            ScaleFound::At { index, .. } => Some(index),
            ScaleFound::Nowhere { .. } => None,
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::BooleanOp;
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeShape};
    use scx_make::Tangency;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        let mut cx = PlainCx::new();
        scx_make::block(
            &at,
            size.map(Length::from_mm),
            &mut cx.cx(&Document::default()),
        )
        .unwrap()
        .body
    }

    /// A join whose edge a later step cuts in two is carried as two, each between the faces it
    /// has in the later body, the patch's first.
    #[test]
    fn a_join_cut_by_a_later_step_is_carried_piece_by_piece() {
        let body = block([0.0; 3], [30.0, 10.0, 10.0]);
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - Point3::new(15.0, 0.0, 10.0)).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap();
        let mut faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        // a notch across the edge's middle
        let notch = block([13.0, -1.0, 8.0], [4.0, 3.0, 4.0]);
        let mut cx = PlainCx::new();
        let cut = scx_boolean::boolean(
            &body,
            &notch,
            BooleanOp::Subtract,
            &mut cx.cx(&Document::default()),
        )
        .unwrap();
        for _ in 0..2 {
            faces.reverse();
            let join = Join {
                edge: edge.id(),
                faces: [faces[0], faces[1]],
                tangency: Tangency::Within { angle: 1e-3 },
            };
            let now = carried(&join, &cut.changes, &cut.body);
            assert_eq!(now.len(), 2, "{now:?}");
            assert_ne!(now[0].edge, now[1].edge);
            for j in &now {
                let beside: Vec<FaceId> = (cut.body.edge(j.edge).unwrap().uses())
                    .map(|u| u.face().id())
                    .collect();
                assert!(j.faces.iter().all(|f| beside.contains(f)), "{j:?}");
                for (now, before) in j.faces.iter().zip(join.faces) {
                    assert!(cut.changes.faces.kept(before).contains(now), "{j:?}");
                }
                assert_eq!(j.tangency, join.tangency);
            }
        }
    }

    /// Only a check that finished says anything of the body.
    #[test]
    fn a_check_that_did_not_finish_is_not_a_fault() {
        for e in [CheckError::Exhausted { limit: 7 }, CheckError::Cancelled] {
            let got = judged(Err(e), Vec::new()).unwrap_err();
            assert_eq!(got, PatchedError::Check(e));
            assert_eq!(got.kind(), e.kind());
        }
    }

    /// The largest figure is told, with the weakest basis among them all.
    #[test]
    fn a_reported_jump_is_as_sure_as_its_weakest_figure() {
        let mut patch = scx_repair::Hole {
            item: 0,
            edges: Vec::new(),
            fill: scx_repair::Fill::Tangent,
            faces: Vec::new(),
            joins: Vec::new(),
            inner: Vec::new(),
            jumps: Vec::new(),
            matched: None,
            iso: None,
        };
        assert_eq!(reported_jump(&patch, Continuity::G2), None);
        let within = |jump| CurvatureJump::Within { jump, sampled: 0.0 };
        patch.jumps = vec![within(1.0), within(3.0), within(2.0)];
        let mut told = ReportedJump {
            jump: 3.0,
            basis: JumpBasis::Bounded,
        };
        assert_eq!(reported_jump(&patch, Continuity::G2), Some(told));
        patch.jumps.push(CurvatureJump::Unbounded { sampled: 0.5 });
        told.basis = JumpBasis::Sampled;
        assert_eq!(reported_jump(&patch, Continuity::G2), Some(told));
        patch
            .jumps
            .insert(1, CurvatureJump::Unbounded { sampled: f64::NAN });
        assert!(reported_jump(&patch, Continuity::G2).unwrap().jump.is_nan());
    }
}
