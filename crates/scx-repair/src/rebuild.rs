// Written for solidcorex. Apache-2.0.
//! The analytic rebuild (research 75 §6.5, RP7): a NURBS face proved to be a plane,
//! cylinder, cone, sphere or torus is put on that surface, its pcurves written again from
//! its edges. A face the proof refutes or leaves undecided is kept as it is, and said so.
//!
//! **Candidates, then a proof.** Each item is one NURBS face ([`rebuild_items`]), in id
//! order. Its surface is restricted to the face's uv box (within the surface's domain), and
//! [`scx_surface::candidates`] fits each kind to points of it, simplest first. Each
//! candidate is put in the frame the face wants (below) and held to
//! [`on_analytic`]'s certificate at the approximation tolerance (half the zone). The first
//! proved is the face's surface. The samples only choose what to ask; only the certificate
//! decides, so a face is rebuilt only on a proof and refuted only by a witness (a point of
//! the face's surface past the tolerance from the candidate). The verdict is the fitted
//! candidates': a refuted face is not proved to be no analytic kind at all.
//!
//! **The frame.** The certificate reads the kind's implicit form, which a turn about its axis
//! leaves alone; the uv chart does not. So the cylinder, cone and torus keep their axis and
//! origin and take the frame's x axis away from the face's middle point, so a face less than
//! a whole turn lies inside one period, off the seam. The sphere's z axis goes through a
//! pole of the face (the vertex of a collapsed edge) where it has one, so its pole segments
//! stay poles; else square to the middle point, which then sits on the equator. The sense
//! is the NURBS surface's: its normal at the box's middle agrees with the kind's.
//!
//! **Pcurves.** The surface installed, every use of the face is written again by
//! [`Draft::write_pcurves_projecting`]: exactly, in closed form, where the edge's curve has
//! one on the kind (lines and circles on it), and else as its projection with the certified
//! gap recorded as the use's bound. No accuracy grows: a gap past its edge's reach fails
//! the item ([`RebuildCause::EdgeOff`]), as does a face whose pcurves cannot be written
//! ([`RebuildCause::Pcurve`]). Such a face is kept, its old surface put back. So is a face
//! the body's check refuses at the finish ([`RebuildCause::Finish`]): a face that goes all
//! round whose fitted axis is a little off its seam spans more than a period.
//!
//! **What is a failure.** A refuted or undecided face is an answer, not a failure: it is in
//! [`Rebuild::faces`] with its verdict and never in the errors or `skipped`. Only a proved
//! face that cannot be installed is an item failure, and [`OnItemFailure`] says what it does.
//!
//! The rebuild retries nothing and widens no tolerance: one candidate list, one
//! certificate each, at one tolerance.

use std::borrow::Cow;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, FinishCause, PcurveWriteError};
use scx_num::cert::Recorded;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::certificate::{Analytic, on_analytic};
use scx_surface::{
    Cone, Cylinder, GapError, Plane, Short, Sphere, Surface, SurfaceError, Torus, candidates,
};

use crate::error::{RebuildCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// A rebuild: the body, and each NURBS face's verdict.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Rebuild {
    /// The body with the proved faces on their analytic surfaces; a failing item's in
    /// `done.report.skipped` (under [`OnItemFailure::Skip`]).
    pub done: Done<RebuildCause>,
    /// Each item's verdict, in item order.
    pub faces: Vec<FaceRebuild>,
}

impl scx_brep::op::Outcome for Rebuild {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// One NURBS face's verdict.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FaceRebuild {
    /// The face, by its id in the given body (the result keeps it).
    pub face: FaceId,
    /// What the rebuild found.
    pub outcome: Outcome,
    /// The budget it spent on the face, candidates, certificates and pcurves together.
    pub work: u64,
}

/// What the rebuild found for one face.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Outcome {
    /// Proved and installed: the face is on `surface`, every point of its old surface over
    /// the face's box within `deviation` of it.
    Rebuilt {
        /// The face's new surface.
        surface: Analytic,
        /// The proved bound of the old surface's distance from it.
        deviation: Length,
    },
    /// Proved but not installed: its pcurves could not be written within the edges'
    /// reaches, or the face does not pass the body's check on the surface. The face is
    /// kept; the cause is the item's failure.
    NotInstalled {
        /// The proved surface.
        surface: Analytic,
        /// The proved bound.
        deviation: Length,
    },
    /// Every fitted candidate refuted. `candidate` is the one nearest the samples; the
    /// face's surface at `at` (its uv) is at least `by` from it. The face is kept.
    Refuted {
        /// The nearest candidate.
        candidate: Analytic,
        /// The witness's parameter on the face's surface.
        at: Point2,
        /// A proved lower bound of the witness's distance, above the tolerance.
        by: Length,
    },
    /// No candidate proved and one at least neither proved nor refuted, or no candidate at
    /// all (`candidate` `None`: no fit built, or the face has no bounded uv box). The face is
    /// kept.
    Undecided {
        /// The nearest undecided candidate.
        candidate: Option<Analytic>,
        /// The bound the certificate reached for it, where one holds.
        bound: Option<Length>,
    },
}

/// The rebuild's items for `body`, in order: its NURBS faces, by id.
#[must_use]
pub fn rebuild_items(body: &Brep) -> Vec<FaceId> {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// Rebuilds `body`'s NURBS faces as analytic surfaces where a certificate proves them one,
/// in item order ([`rebuild_items`]). The body's accuracies are kept; a proved face whose
/// pcurves would need a larger one fails its item.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] when `body` was finished under another resolution;
/// - by `on_failure`: [`RepairError::Cause`] with the lowest failing item's
///   [`RebuildCause`], or [`RepairError::Items`] with every one; under
///   [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set;
/// - [`RepairError::Defect`] when a surface query refuses what the rebuild gave it, or the
///   draft does not finish: a bug.
pub fn rebuild_analytic(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Rebuild, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut budget = cx.budget();
    let items = rebuild_items(body);
    budget
        .charge(body.faces().len() as u64)
        .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
    let tol = Accuracy::new(res.approx()).ok_or(RepairError::Defect(RepairDefect::Draft))?;
    let mut d = body.edit();
    let mut faces = Vec::with_capacity(items.len());
    let mut failed: Vec<Skipped<RebuildCause>> = Vec::new();
    for (item, &face) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let before = budget.used();
        let surface_err = |e: SurfaceError| match e {
            SurfaceError::Exhausted(_) => RepairError::Exhausted { item, work: before },
            SurfaceError::Stopped => RepairError::Cancelled,
            other => RepairError::Defect(RepairDefect::Surface(other)),
        };
        let verdict = decide(body, face, tol, &mut budget, cx.stop).map_err(surface_err)?;
        let outcome = match verdict {
            Verdict::Proved { surface, deviation } => {
                match install(&mut d, body, face, surface, deviation, res, cx, &mut budget) {
                    Ok(()) => Outcome::Rebuilt { surface, deviation },
                    Err(Install::Error(e)) => return Err(e),
                    Err(Install::Cause(cause)) if ran_short(&cause) == Some(true) => {
                        return Err(RepairError::Exhausted { item, work: before });
                    }
                    Err(Install::Cause(cause)) if ran_short(&cause) == Some(false) => {
                        return Err(RepairError::Cancelled);
                    }
                    Err(Install::Cause(cause)) => {
                        if on_failure == OnItemFailure::Stop {
                            return Err(RepairError::Cause(RepairCause::Rebuild(cause)));
                        }
                        failed.push(Skipped {
                            item,
                            round: 1,
                            cause,
                        });
                        Outcome::NotInstalled { surface, deviation }
                    }
                }
            }
            Verdict::Kept(outcome) => outcome,
        };
        faces.push(FaceRebuild {
            face,
            outcome,
            work: budget.used() - before,
        });
    }
    let finished = finish(d, body, on_failure, cx, &mut faces, &mut failed)?;
    failed.sort_by_key(|s| s.item);
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Rebuild(s.cause),
                })
                .collect(),
        ));
    }
    let work = budget.used();
    let report = Report::new(Vec::new(), failed, Vec::new(), work);
    let done = match finished {
        Some((rebuilt, changes)) => Done::new(rebuilt, changes, report),
        None => Done::new(body.clone(), Changes::default(), report),
    };
    Ok(Rebuild { done, faces })
}

fn is_rebuilt(f: &FaceRebuild) -> bool {
    matches!(f.outcome, Outcome::Rebuilt { .. })
}

/// Finishes `d` (`None` where no face is rebuilt, and nothing to finish). A face the body's
/// check refuses on its new surface is put back as it was and fails its item
/// ([`RebuildCause::Finish`]), and the draft is finished again: at most once more per
/// rebuilt face. A refusal at anything other than a rebuilt face is a defect.
fn finish(
    mut d: scx_brep::Draft,
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &Cx<'_>,
    faces: &mut [FaceRebuild],
    failed: &mut Vec<Skipped<RebuildCause>>,
) -> Result<Option<(Brep, Changes)>, RepairError> {
    let defect = || RepairError::Defect(RepairDefect::Draft);
    while faces.iter().any(is_rebuilt) {
        let u = match d.finish(cx.doc) {
            Ok(fin) => return Ok(Some(fin)),
            Err(u) => *u,
        };
        let at = match u.cause {
            FinishCause::Geometry(g) => g.face().and_then(|face| {
                let item = faces.iter().position(|f| f.face == face && is_rebuilt(f))?;
                Some((item, face, g))
            }),
            _ => None,
        };
        let Some((item, face, g)) = at else {
            return Err(RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))));
        };
        let cause = RebuildCause::Finish { face, cause: g };
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Rebuild(cause)));
        }
        let entry = faces.get_mut(item).ok_or_else(defect)?;
        if let Outcome::Rebuilt { surface, deviation } = entry.outcome {
            entry.outcome = Outcome::NotInstalled { surface, deviation };
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
        d = u.draft;
        let back = body.face(face).ok_or_else(defect)?.record().clone();
        d.edit_face(face, |rec| {
            rec.surface = back.surface;
            rec.loops = back.loops;
        })
        .ok_or_else(defect)?;
    }
    Ok(None)
}

/// A face's verdict before it is installed.
enum Verdict {
    Proved {
        surface: Analytic,
        deviation: Length,
    },
    Kept(Outcome),
}

/// The certificate's verdict on `face`'s candidates.
fn decide(
    body: &Brep,
    face: FaceId,
    tol: Accuracy,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Verdict, SurfaceError> {
    let none = Verdict::Kept(Outcome::Undecided {
        candidate: None,
        bound: None,
    });
    let Some(f) = body.face(face) else {
        return Ok(none);
    };
    let Surface::Nurbs(n) = f.surface() else {
        return Ok(none);
    };
    let Some(over) = f.uv_box().and_then(|b| b.intersect(n.domain())) else {
        return Ok(none);
    };
    let whole = f.surface();
    let cands = candidates(whole, &over, tol, budget, stop)?;
    let restricted = whole.restrict(over)?;
    let Surface::Nurbs(piece) = &restricted else {
        return Ok(none);
    };
    let mid_uv = over.mid();
    let mid = whole.point(mid_uv);
    let normal = whole.normal(mid_uv, [Approach::Above; 2]);
    let poles = poles(body, face);
    let mut refuted: Option<(Length, Outcome)> = None;
    let mut undecided: Option<(Length, Outcome)> = None;
    for c in cands {
        let Some(kind) = reframed(
            c.analytic,
            mid,
            normal.map(scx_num::math::UnitVec3::as_vec),
            &poles,
        ) else {
            continue;
        };
        let nearer = |kept: &Option<(Length, Outcome)>| {
            kept.as_ref().is_none_or(|(s, _)| c.sampled.mm() < s.mm())
        };
        match on_analytic(piece, &kind, tol, budget, stop)? {
            scx_surface::certificate::Proof::Proved { bound } => {
                return Ok(Verdict::Proved {
                    surface: kind,
                    deviation: bound,
                });
            }
            scx_surface::certificate::Proof::Refuted { at, by } => {
                if nearer(&refuted) {
                    refuted = Some((
                        c.sampled,
                        Outcome::Refuted {
                            candidate: kind,
                            at,
                            by,
                        },
                    ));
                }
            }
            scx_surface::certificate::Proof::Undecided { bound } => {
                if nearer(&undecided) {
                    undecided = Some((
                        c.sampled,
                        Outcome::Undecided {
                            candidate: Some(kind),
                            bound,
                        },
                    ));
                }
            }
        }
    }
    Ok(undecided
        .or(refuted)
        .map_or(none, |(_, outcome)| Verdict::Kept(outcome)))
}

/// The points of `face`'s collapsed edges: its poles.
fn poles(body: &Brep, face: FaceId) -> Vec<Point3> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        if matches!(e.shape(), EdgeShape::Collapsed) && seen.insert(e.id()) {
            out.push(e.start().point());
        }
    }
    out
}

/// `a` in the frame the face wants (the module's docs), its sense agreeing with `normal` at
/// `mid`; `None` where no frame or kind builds.
fn reframed(a: Analytic, mid: Point3, normal: Option<Vec3>, poles: &[Point3]) -> Option<Analytic> {
    let away = |o: Point3, z: Vec3| {
        let w = mid - o;
        (w - z * w.dot(z)) * -1.0
    };
    let about = |f: &Frame| {
        let (o, z) = (f.origin(), f.z().as_vec());
        Frame::new(o, z, away(o, z)).unwrap_or(*f)
    };
    // The forward kind's normal at `mid`, then the sense that agrees with `normal`.
    let sense = |forward: Vec3| match normal {
        Some(n) if forward.dot(n) < 0.0 => Sense::Reversed,
        _ => Sense::Forward,
    };
    Some(match a {
        Analytic::Plane(k) => {
            let f = k.frame();
            if normal.is_some_and(|n| f.z().as_vec().dot(n) < 0.0) {
                let flipped = Frame::new(f.origin(), f.z().as_vec() * -1.0, f.x().as_vec())?;
                Analytic::Plane(Plane::new(flipped))
            } else {
                a
            }
        }
        Analytic::Cylinder(k) => {
            let f = about(k.frame());
            let radial = (away(f.origin(), f.z().as_vec())) * -1.0;
            let s = sense(radial);
            Analytic::Cylinder(Cylinder::new(f, k.radius(), s).ok()?)
        }
        Analytic::Cone(k) => {
            let f = about(k.frame());
            let z = f.z().as_vec();
            let radial = (away(f.origin(), z)) * -1.0;
            let slope = scx_num::fmath::tan(k.half_angle());
            let forward = radial
                .normalized()
                .map_or(z * -1.0, |r| r.as_vec() - z * slope);
            let s = sense(forward);
            Analytic::Cone(Cone::new(f, k.radius(), k.half_angle(), s).ok()?)
        }
        Analytic::Torus(k) => {
            let f = about(k.frame());
            let z = f.z().as_vec();
            let w = mid - f.origin();
            let radial = w - z * w.dot(z);
            let core = radial
                .normalized()
                .map_or(z * 0.0, |r| r.as_vec() * k.major().mm());
            let s = sense(w - core);
            Analytic::Torus(Torus::new(f, k.major(), k.minor(), s).ok()?)
        }
        Analytic::Sphere(k) => {
            let c = k.frame().origin();
            let w = mid - c;
            let f = if let Some(&p) = poles.first() {
                let z = p - c;
                let zu = z.normalized()?.as_vec();
                Frame::toward_first(c, z, &[(w - zu * w.dot(zu)) * -1.0, k.frame().x().as_vec()])?
            } else {
                let x = w * -1.0;
                let z = x.cross(k.frame().z().as_vec());
                let z = if z.length() > 0.5 * x.length() {
                    z
                } else {
                    x.cross(k.frame().x().as_vec())
                };
                Frame::new(c, z, x)?
            };
            let s = sense(w);
            Analytic::Sphere(Sphere::new(f, k.radius(), s).ok()?)
        }
    })
}

/// Whether `cause` is the call's budget (`Some(true)`) or stop (`Some(false)`) ending a
/// projected pcurve's gap search: not the item's failure but the call's.
fn ran_short(cause: &RebuildCause) -> Option<bool> {
    match cause {
        RebuildCause::Pcurve {
            cause:
                PcurveWriteError::Gap {
                    cause: GapError::Undecided { why, .. },
                    ..
                },
            ..
        } => match why {
            Short::Exhausted(_) => Some(true),
            Short::Stopped => Some(false),
            _ => None,
        },
        _ => None,
    }
}

/// The surface `a` is.
fn surface_of(a: Analytic) -> Surface {
    match a {
        Analytic::Plane(k) => Surface::Plane(k),
        Analytic::Cylinder(k) => Surface::Cylinder(k),
        Analytic::Cone(k) => Surface::Cone(k),
        Analytic::Sphere(k) => Surface::Sphere(k),
        Analytic::Torus(k) => Surface::Torus(k),
    }
}

/// Why a proved face was not installed.
enum Install {
    /// The item's failure.
    Cause(RebuildCause),
    /// Not the item's: the call's.
    Error(RepairError),
}

/// The reach of a recorded accuracy: finish's rule, at least the zone.
fn reach(recorded: Option<&Recorded>, res: Resolution) -> Length {
    let zone = res.zone();
    recorded.map_or(zone, |r| {
        Length::from_mm(r.acc.reveal_length().mm().max(zone.mm()))
    })
}

/// Puts `face` on `surface` in `d` and writes its pcurves again; on a failure, puts its old
/// surface back and leaves its pcurves as they were.
#[allow(clippy::too_many_arguments)]
fn install(
    d: &mut scx_brep::Draft,
    body: &Brep,
    face: FaceId,
    surface: Analytic,
    deviation: Length,
    res: Resolution,
    cx: &Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<(), Install> {
    let defect = || Install::Error(RepairError::Defect(RepairDefect::Draft));
    let f = body.face(face).ok_or_else(defect)?;
    let edges: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
    let reach_of = |e: EdgeId| reach(body.edge(e).and_then(scx_brep::Edge::accuracy), res);
    let within = edges
        .iter()
        .map(|&e| reach_of(e).mm())
        .fold(res.zone().mm(), f64::max)
        + deviation.mm();
    let old = d
        .edit_face(face, |rec| {
            core::mem::replace(&mut rec.surface, surface_of(surface))
        })
        .ok_or_else(defect)?;
    let written =
        d.write_pcurves_projecting(face, cx.doc, Length::from_mm(within), budget, cx.stop);
    let failure = match written {
        Ok(projected) => projected.into_iter().find_map(|p| {
            let allowed = reach_of(p.edge);
            // A gap not at or below the reach (NaN included) is off.
            let within = matches!(
                p.gap.upper().partial_cmp(&allowed.mm()),
                Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
            );
            (!within).then_some(RebuildCause::EdgeOff {
                face,
                edge: p.edge,
                gap: p.gap,
                allowed,
            })
        }),
        Err(cause) => Some(RebuildCause::Pcurve { face, cause }),
    };
    let Some(cause) = failure else {
        return Ok(());
    };
    // Put back what the face was: its surface and, for a gap past reach, its pcurves.
    let back = body.face(face).ok_or_else(defect)?.record().clone();
    d.edit_face(face, |rec| {
        rec.surface = old;
        rec.loops = back.loops;
    })
    .ok_or_else(defect)?;
    Err(Install::Cause(cause))
}
