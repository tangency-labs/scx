// Written for solidcorex. Apache-2.0.

//! The spine of a roll-on piece past its edge's open end, where it leaves one wall for the next
//! (row `PF11737`). A chamfer held from its edge measures its feet from the spine's point, so past
//! the end the spine is the curve the walls there meet in. The run follows its own two faces on
//! ([`super::met_past`]); a piece rolled over a smooth seam runs beside a wall that ends at that
//! seam. Once the spine is over the seam too, the wall under it is the face rolled onto: from
//! there the spine is the curve that face and the kept one meet in, and nothing of a section lies
//! on the face rolled off any more. Read on the old wall run on, the sections started off the part's
//! wall by the seam's bend (0.09 mm at the end of `angled_corner_block`'s rim, chamfered 2.6).
//!
//! The run up to the rail's own crossing is not touched: its foot leaves the face before the spine
//! does, else there is no such piece.
//!
//! A spine is not the walls' curve past the place where a wall that is a net ends: there the run went
//! on along a tangent line, off its walls. Whether the crossing lies there is asked of the run and its
//! faces before anything is built ([`walls_ended`]); such a piece keeps the run's spine (row `PF11973`).
//! Any other crossing takes the next wall or refuses the piece.

use scx_brep::{Brep, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{RolledOff, Spine, Support};
use scx_surface::{Surface, SurfaceError};

use super::{RUN_ROOM, along_tangent, foot_past, one_place, room};
use crate::TraceError;
use crate::link_edge::LinkEdge;
use crate::rib_march::{Miss, Onward, onward};

/// The stations the spine past the end is read at for its crossing of the seam.
const STATIONS: u32 = 64;

/// The halvings that place the crossing: past the last bit of any parameter.
const HALVINGS: u32 = 64;

/// The seam as far as a crossing is read on it.
struct Seam<'a> {
    lead: &'a RolledOff,
    /// The line it is, run on past its ends as the walls are, with the direction across it into the
    /// face rolled off. Without one the seam is read over its own span only.
    line: Option<(Point3, Vec3)>,
    stop: &'a Stop,
}

impl<'a> Seam<'a> {
    fn new(
        lead: &'a RolledOff,
        within: f64,
        budget: &mut Budget,
        stop: &'a Stop,
    ) -> Result<Self, TraceError> {
        let [a, b] = lead.span;
        let line = match &lead.seam {
            Curve::Line(_) => Some(lead.seam.point(a)),
            other => match Extent1d::new(a.min(b), a.max(b)) {
                Some(over) => other
                    .line_within_paid(over, within, || {
                        stop.check().map_err(|_| TraceError::Stopped)?;
                        budget.charge(1).map_err(TraceError::Exhausted)
                    })?
                    .map(|(at, _)| at),
                None => None,
            },
        };
        let line = line.and_then(|at| {
            let along = (lead.seam.point(b) - lead.seam.point(a)) * (b - a).signum();
            into(lead, along, lead.seed).map(|w| (at, w))
        });
        Ok(Self { lead, line, stop })
    }

    /// How far `q` stands from the seam on the side of the face rolled off, negative past the seam.
    /// `None` where the seam has no foot of it: not known, neither side.
    fn behind(&self, q: Point3, budget: &mut Budget) -> Result<Option<f64>, TraceError> {
        budget.charge(1)?;
        self.stop.check().map_err(|_| TraceError::Stopped)?;
        if let Some((at, w)) = self.line {
            return Ok(Some((q - at).dot(w)));
        }
        let [a, b] = self.lead.span;
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        let foot = match (self.lead.seam).invert_within(q, Some(&over), budget, self.stop) {
            Ok(scx_curve::Inversion::Inside(f)) => f.at,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
            Ok(_) | Err(_) => return Ok(None),
        };
        let jet = self.lead.seam.jet::<1>(foot, Approach::Above);
        let Some(uv) = foot_on(
            &self.lead.surface,
            jet.point,
            self.lead.seed,
            budget,
            self.stop,
        )?
        else {
            return Ok(None);
        };
        Ok(into(self.lead, jet.d[0], uv).map(|w| (q - jet.point).dot(w)))
    }
}

/// The unit direction in the face rolled off, away from its seam that runs `along` at `uv`
/// ([`RolledOff::fin`]).
fn into(lead: &RolledOff, along: Vec3, uv: Point2) -> Option<Vec3> {
    let n = lead.surface.normal(uv, [Approach::Above; 2])?.as_vec();
    let w = n.cross(match lead.fin {
        Sense::Forward => along,
        Sense::Reversed => -along,
    });
    w.normalized().map(scx_num::vector3d::UnitVec3::as_vec)
}

/// The foot of `q` on `s` near `near`; `None` where it has none.
fn foot_on(
    s: &Surface,
    q: Point3,
    near: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, TraceError> {
    budget.charge(1)?;
    match s.foot_near(q, near, budget, stop) {
        Ok(uv) => Ok(Some(uv)),
        Err(SurfaceError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The refusal of a spine whose crossing at `t` is not placed or not followed on from.
const fn lost(e: &LinkEdge<'_>, t: f64) -> TraceError {
    TraceError::SeamCrossing { edge: e.named(), t }
}

/// Whether the crossing at `cross`, past the open end `from`, lies where the run's `spine` is no curve
/// of its walls because one that is a net ended. Three facts of the run as it is, none of them the
/// outcome of anything built from the crossing:
///
/// - the spine was not followed as far: it is a fitted edge's curve with no followed piece there, or
///   the tangent line past the last one ([`super::met_past`]);
/// - at the last place it was followed to it stands on a side of the net of one of `faces`, and its
///   tangent leaves the net over that side (the side the edge itself runs along is none);
/// - at the crossing it stands off one of the two walls, each net read on past its end, by more than
///   `tol`.
///
/// Where a wall has no foot of either point the third is not known, and the answer is no: the caller
/// builds the piece or refuses it.
fn walls_ended(
    body: &Brep,
    spine: &Spine,
    (end, from, cross): (usize, f64, f64),
    faces: [FaceId; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let after = end == 1;
    let dir = if after { 1.0 } else { -1.0 };
    let pieces = if after { spine.after() } else { spine.before() };
    if !matches!(spine.own(), Curve::Nurbs(_)) {
        return Ok(false);
    }
    // a followed curve's end is the joint its tangent line starts at; with no line after it, its own
    let last = match pieces.last() {
        None => from,
        Some(p) => match &p.curve {
            Curve::Nurbs(n) => {
                let d = n.domain();
                let ends = [p.t(d.min()), p.t(d.max())];
                if after {
                    ends[0].max(ends[1])
                } else {
                    ends[0].min(ends[1])
                }
            }
            _ => p.joint,
        },
    };
    if (cross - last) * dir <= 0.0 {
        return Ok(false);
    }
    let back = if after {
        Approach::Below
    } else {
        Approach::Above
    };
    let mut ended = false;
    let mut off = false;
    for f in faces {
        let Some(wall) = body.face(f).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        budget.charge(1)?;
        let foot = match wall.invert(spine.point(last), None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Ok(false),
        };
        let q = spine.point(cross);
        let stands = match wall {
            Surface::Nurbs(n) => {
                let jet = spine.jet::<1>(last, back);
                ended |= leaves(wall, n, foot, jet.d[0] * (cross - last));
                budget.charge(1)?;
                room::continued(n).and_then(|to| foot_past(wall, q, foot, to))
            }
            _ => foot_on(wall, q, foot, budget, stop)?.map(|uv| wall.point(uv).distance(q)),
        };
        let Some(stands) = stands else {
            return Ok(false);
        };
        off |= stands > tol;
    }
    Ok(ended && off)
}

/// Whether the step `by` in space from `foot`, which stands on a side of the domain of the net `n` that
/// `wall` is, goes out over that side: to a millionth of the domain's size, as
/// [`crate::rib_march::onward`] ends at one. A direction the net runs round in has no end, only a cut
/// ([`room::continued`] takes it as it is).
fn leaves(wall: &Surface, n: &NurbsSurface<3>, foot: Point2, by: Vec3) -> bool {
    let d = n.domain();
    let ends = |a: ParamAxis| n.period(a).is_none();
    let j = wall.jet::<1>(foot, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return false;
    };
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (a, b) = (by.dot(su), by.dot(sv));
    let det = e * g - f * f;
    let step = Vec2::new((a * g - b * f) / det, (b * e - a * f) / det);
    let out = |x: f64, dx: f64, lo: f64, hi: f64| {
        let slack = 1e-6 * (hi - lo);
        (x >= hi - slack && dx > slack) || (x <= lo + slack && dx < -slack)
    };
    (ends(ParamAxis::U) && out(foot.x, step.x, d.x_min(), d.x_max()))
        || (ends(ParamAxis::V) && out(foot.y, step.y, d.y_min(), d.y_max()))
}

/// Where a reading that stands above zero short of the seam and below it past it changes sign.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Crossed {
    /// No two readings stand on the seam's two sides, the one short of it first.
    No,
    /// Between this place, read past it, and its neighbour, read short of it.
    At(f64),
    /// Between two readings, at or beside this place, which is not read.
    Unread(f64),
}

/// The first crossing of `read` between `from` and `far`, found at [`STATIONS`] steps and halved. Both
/// ends of the bracket stay places that were read.
fn crossing(
    [from, far]: [f64; 2],
    mut read: impl FnMut(f64) -> Result<Option<f64>, TraceError>,
) -> Result<Crossed, TraceError> {
    let mut near = None;
    let mut crossed = None;
    for i in 0..=STATIONS {
        let t = from + (far - from) * f64::from(i) / f64::from(STATIONS);
        let Some(behind) = read(t)? else {
            continue;
        };
        if behind > 0.0 {
            near = Some(t);
        } else if let Some(near) = near {
            crossed = Some([near, t]);
            break;
        }
    }
    let Some([mut a, mut b]) = crossed else {
        return Ok(Crossed::No);
    };
    for _ in 0..HALVINGS {
        let m = f64::midpoint(a, b);
        if m == a || m == b {
            break;
        }
        // a place not read is on neither side: the crossing may lie on either hand of it
        match read(m)? {
            Some(behind) if behind > 0.0 => a = m,
            Some(_) => b = m,
            None => return Ok(Crossed::Unread(m)),
        }
    }
    Ok(Crossed::At(b))
}

/// `spine` of edge `e`, run past its end `end` (0 or 1) at `from` and read as far as `limit`, with
/// what lies past its crossing of the seam of `lead` on the curve `onto`, the support across the
/// seam, meets `kept` in; and the spine parameter of the crossing. `feet` are parameters on `onto`
/// and `kept` near there; `faces` are the run's, whose supports `walls` are. `None` where no two
/// readings of the spine stand on the seam's two sides, and where the crossing lies past the place a
/// net of the run's ended at ([`walls_ended`]).
///
/// The curve is followed as [`super::met_past`]'s is, sampled, under the same
/// [`Owed::ChamferAlong`](scx_num::cert::Owed::ChamferAlong) of its run.
///
/// # Errors
///
/// [`TraceError::SeamCrossing`] where it crosses and the crossing is not placed between two readings,
/// or the curve is not followed from there; a spent budget or a stop.
// perf: PF11737, on a held chamfer's piece to an open end: 65 points of its spine read against the
// seam, and where they cross it one more march of some 10 to 40 steps
#[allow(clippy::too_many_arguments)]
pub(super) fn over(
    body: &Brep,
    e: &LinkEdge<'_>,
    spine: &Spine,
    (end, from, limit): (usize, f64, f64),
    lead: &RolledOff,
    faces: [FaceId; 2],
    [onto, kept]: [&Support; 2],
    feet: [Point2; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Spine, f64)>, TraceError> {
    let after = end == 1;
    let dir = if after { 1.0 } else { -1.0 };
    let pieces = if after { spine.after() } else { spine.before() };
    // as far as the walls were followed, no less than the run with its room
    let far =
        pieces
            .iter()
            .map(|p| p.joint)
            .fold(from + (limit - from) * RUN_ROOM, |far, joint| {
                if (joint - far) * dir > 0.0 {
                    joint
                } else {
                    far
                }
            });
    if !((far - from) * dir > 0.0) {
        return Ok(None);
    }
    budget.charge(u64::from(STATIONS))?;
    let seam = Seam::new(lead, one_place(body), budget, stop)?;
    let b = match crossing([from, far], |t| seam.behind(spine.point(t), budget))? {
        Crossed::No => return Ok(None),
        Crossed::At(t) => t,
        Crossed::Unread(t) => return Err(lost(e, t)),
    };
    if walls_ended(body, spine, (end, from, b), faces, tol, budget, stop)? {
        return Ok(None);
    }
    // a wall that is a net ends at its seam, and the curve followed on it with it: that joint is
    // the crossing, no sliver is left between the two
    let speed = spine.jet::<1>(b, Approach::Below).d[0].length();
    let joint = pieces
        .iter()
        .map(|p| p.joint)
        .find(|j| (j - b).abs() * speed <= tol);
    let cross = joint.unwrap_or(b);
    let kept_pieces = |side: &[scx_surface::blend::Piece]| -> Vec<_> {
        side.iter()
            .filter(|p| (cross - p.joint) * dir > 0.0)
            .cloned()
            .collect()
    };
    let cut = if after {
        Spine::from_pieces(
            spine.own().clone(),
            spine.before().to_vec(),
            kept_pieces(pieces),
        )
    } else {
        Spine::from_pieces(
            spine.own().clone(),
            kept_pieces(pieces),
            spine.after().to_vec(),
        )
    };
    let side = if after {
        Approach::Below
    } else {
        Approach::Above
    };
    let q = spine.jet::<1>(cross, side);
    let cut = cut.map_err(|_| lost(e, cross))?;
    let [a_uv, b_uv] = feet;
    let walls = [onto.surface(), kept.surface()];
    let (Some(a_uv), Some(b_uv)) = (
        foot_on(walls[0], q.point, a_uv, budget, stop)?,
        foot_on(walls[1], q.point, b_uv, budget, stop)?,
    ) else {
        return Err(lost(e, cross));
    };
    let domains = walls.map(|s| match s {
        Surface::Nurbs(n) => room::continued(n),
        _ => None,
    });
    let length = (far - cross).abs() * q.d[0].length();
    let on = match onward(
        walls[0],
        walls[1],
        domains,
        (q.point, [a_uv, b_uv]),
        q.d[0] * dir,
        length.max(tol),
        tol,
        budget,
        stop,
    ) {
        Ok(Onward::Runs { on, .. }) => on,
        Ok(_) | Err(Miss::Declined) => return Err(lost(e, cross)),
        Err(Miss::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(Miss::Stopped) => return Err(TraceError::Stopped),
    };
    let gap = e.accuracy(body).unwrap_or(tol) + tol;
    let last = on.over.max();
    let joined = cut
        .joined(after, cross, on.curve, on.over.min(), true, gap)
        .map_err(|_| lost(e, cross))?;
    let joined = joined.tangent_at_last_joint(after).0;
    let pieces = if after {
        joined.after()
    } else {
        joined.before()
    };
    let end = pieces.last().map(|p| p.t(last));
    let out = match end {
        Some(end) => along_tangent(joined, end, after),
        None => joined,
    };
    Ok(Some((out, cross)))
}

#[cfg(test)]
mod tests;
