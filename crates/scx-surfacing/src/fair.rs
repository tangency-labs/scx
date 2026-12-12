// Written for solidcorex. Apache-2.0.
//! [`fair_faces`]: the picked NURBS faces of a solid faired (research 88 PT31, the pin's
//! kernel `fair_faces`).
//!
//! Each face's control net is faired by [`scx_nurbs_surface::fair::fair_surface`], its
//! boundary rows held (and with [`Hold::Tangent`] the rows next to them), so its edges are
//! the same curves bit for bit and the faces about it are not touched; the moved inner
//! points go in through [`scx_local::move_face_cvs`], the body's one control-point edit,
//! and the body is proved at the exit ([`crate::exit_since`]).
//!
//! As the pin's: the picks are deduplicated in order; a face whose every control point the
//! hold covers (a single-span cubic with [`Hold::Tangent`], an extruded curve's two rows) is
//! left as it is, with an unmoved report at its energy; the report is the faces' together:
//! the energies summed, the most steps and the farthest movement of any face, and the traces
//! summed step by step, a face that stopped early counting at its final energy.
//!
//! Where the pin swaps the surface of any B-spline face under its fixed edges, a face that
//! is not its surface's whole box (trimmed, or with holes) is refused here by `face_net`'s
//! [`NetUnsupported`](scx_local::NetUnsupported) causes: the boundary held is the net's
//! border, which is the face's boundary only on an untrimmed face; on a trimmed one the
//! faired surface leaves its edges (88 PT31 as built).

use core::fmt;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, FaceId};
use scx_check::Contacts;
use scx_local::{LocalError, NetMoved, NetUnsupported, face_net, move_face_cvs};
use scx_num::error::ErrorKind;
use scx_nurbs_surface::fair::{FairError, FairOptions, FairReport, fair_surface, fairness_energy};
use scx_surface::Surface;

use crate::error::Feature;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};

pub use scx_nurbs_surface::fair::Hold;

/// Why [`fair_faces`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FairCause {
    /// No face was picked.
    NoFaces,
    /// The body has no such face.
    NoFace(FaceId),
    /// Reading or editing the face's net failed: a face not on a NURBS surface, trimmed or
    /// with holes ([`scx_local::NetUnsupported`]), or the edit's own causes.
    Net {
        /// The face.
        face: FaceId,
        /// The edit's error.
        cause: LocalError,
    },
    /// The face's net was not faired.
    Fair {
        /// The face.
        face: FaceId,
        /// Why.
        cause: FairError,
    },
}

impl Caused for FairCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces | Self::NoFace(_) => ErrorKind::Refused,
            Self::Net { cause, .. } => cause.kind(),
            Self::Fair { cause, .. } => cause.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "fair_no_faces",
            Self::NoFace(_) => "fair_no_face",
            Self::Net { .. } => "fair_net",
            Self::Fair { cause, .. } => cause.name(),
        }
    }
}

impl fmt::Display for FairCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("pick the faces to fair"),
            Self::NoFace(_) => write!(f, "the body has no such face"),
            Self::Net { cause, .. } => write!(f, "the face: {cause}"),
            Self::Fair { cause, .. } => write!(f, "the face: {cause}"),
        }
    }
}

impl std::error::Error for FairCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Net { cause, .. } => Some(cause),
            Self::Fair { cause, .. } => Some(cause),
            Self::NoFaces | Self::NoFace(_) => None,
        }
    }
}

/// A faired body and what the fairing did.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Faired {
    /// The body, proved; its changes name each moved face as modified.
    pub featured: Featured<NetMoved>,
    /// The faces' fairing together (module notes).
    pub fairing: FairReport,
}

type Error = FeatureError<FairCause>;

fn fail(stage: Stage, cause: FairCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::Fair, stage),
        cause,
    }
}

/// `body` with the NURBS faces `faces` faired by `opts` (module notes). The pin's
/// `fair_faces`.
///
/// # Errors
///
/// [`FairCause::NoFaces`] and [`FairCause::NoFace`] at [`Stage::Params`]; at
/// [`Stage::Make`], [`FairCause::Net`] for a face that is not a whole NURBS box or an edit
/// that failed, and [`FairCause::Fair`] for a net the fairing refuses; the contract at the
/// exit.
pub fn fair_faces(
    body: &Brep,
    faces: &[FaceId],
    opts: &FairOptions,
    cx: &mut Cx<'_>,
) -> Result<Faired, Error> {
    let mut picked: Vec<FaceId> = Vec::with_capacity(faces.len());
    for &f in faces {
        if body.face(f).is_none() {
            return Err(fail(Stage::Params, FairCause::NoFace(f)));
        }
        if !picked.contains(&f) {
            picked.push(f);
        }
    }
    if picked.is_empty() {
        return Err(fail(Stage::Params, FairCause::NoFaces));
    }
    let mut done: Option<Done<NetMoved>> = None;
    let mut reports = Vec::with_capacity(picked.len());
    for &face in &picked {
        let current = done.as_ref().map_or(body, |d| &d.body);
        let net_err = |cause| fail(Stage::Make, FairCause::Net { face, cause });
        let fair_err = |cause| fail(Stage::Make, FairCause::Fair { face, cause });
        // The pin fairs B-spline faces only: a plane or analytic face, which a control-net
        // edit takes on its Coons spline or exact form (PF2961, PF2987), is refused by name.
        let on_nurbs = current
            .face(face)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        if !on_nurbs {
            return Err(net_err(NetUnsupported::NotNurbs(face).into()));
        }
        let net = face_net(current, face, cx).map_err(net_err)?;
        let (surface, report) = match fair_surface(&net.surface, opts) {
            Ok(r) => r,
            Err(FairError::AllHeld { .. }) => {
                let e = fairness_energy(&net.surface).map_err(fair_err)?;
                reports.push(FairReport::unmoved(e));
                continue;
            }
            Err(cause) => return Err(fair_err(cause)),
        };
        let (before, after) = (net.surface.points(), surface.points());
        let moves: Vec<_> = (0..before.nrows())
            .flat_map(|i| (0..before.ncols()).map(move |j| (i, j)))
            .filter_map(|(i, j)| {
                let to = *after.get(i, j)?;
                (before.get(i, j) != Some(&to)).then_some(((i, j), to))
            })
            .collect();
        reports.push(report);
        if moves.is_empty() {
            continue;
        }
        let next = move_face_cvs(current, face, &moves, cx).map_err(net_err)?;
        done = Some(match done {
            None => next,
            Some(prev) => chain(prev, next),
        });
    }
    let fairing = combined(&reports);
    // Every face held: the body as it was, nothing changed.
    let done =
        done.unwrap_or_else(|| Done::new(body.clone(), Changes::default(), Report::empty(0)));
    let featured = exit_since(Feature::Fair, body, done, cx, Contacts::Refused)?;
    Ok(Faired { featured, fairing })
}

/// Two edits in turn as one.
fn chain(first: Done<NetMoved>, next: Done<NetMoved>) -> Done<NetMoved> {
    let changes = first.changes.then(next.changes, &next.body, |op| op);
    let (a, b) = (first.report, next.report);
    let report = Report::new(
        a.warnings.into_iter().chain(b.warnings).collect(),
        a.skipped.into_iter().chain(b.skipped).collect(),
        a.raised.into_iter().chain(b.raised).collect(),
        a.work + b.work,
    );
    Done::new(next.body, changes, report)
}

/// The faces' reports as one (module notes).
fn combined(reports: &[FairReport]) -> FairReport {
    let longest = reports
        .iter()
        .map(|r| r.energy_trace.len())
        .max()
        .unwrap_or(0);
    FairReport {
        energy_before: reports.iter().map(|r| r.energy_before).sum(),
        energy_after: reports.iter().map(|r| r.energy_after).sum(),
        steps: reports.iter().map(|r| r.steps).max().unwrap_or(0),
        movement: reports.iter().fold(0.0_f64, |m, r| m.max(r.movement)),
        energy_trace: (0..longest)
            .map(|k| {
                reports
                    .iter()
                    .map(|r| r.energy_trace.get(k).copied().unwrap_or(r.energy_after))
                    .sum()
            })
            .collect(),
    }
}
