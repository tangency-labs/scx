// Written for solidcorex. Apache-2.0.
//! A plain sweep through a corner next to an arc piece (SolidCraft's `smlib_sweeps::cornered`,
//! with `corner_mitre_lead` and `mitre_cutter`; kernel-crate audit KC-3).
//!
//! At a corner between two lines the walls meet on the mitre in closed form ([`walls`]). Next
//! to an arc piece the mitre plane cuts the arc's walls (a cone, sphere or torus) in curves
//! that are not conics, so the walls cannot be built to meet there. Such a path is decided up
//! front ([`takes`]) and swept as SolidCraft sweeps every cornered path:
//!
//! - **Runs.** The path is cut at each corner next to an arc piece (a closed path also at its
//!   closing corner when an arc piece meets it there). Corners between lines stay inside a run
//!   and keep their closed-form mitres. A closed path not cut where it closes runs its last
//!   run on through its start into its first.
//! - **Leads.** Each run is swept on straight past each of its cut corners, along its tangent
//!   there, far enough that every point of the section reaches the corner's mitre plane (the
//!   plane through the joint halving the corner): a section point standing `a` on the far
//!   side of the plane needs `a / cos(angle / 2)` ([`lead`]).
//! - **Cuts.** Each run loses what lies past its mitre planes near the corner: a box on the far
//!   side of each plane, fitted in the corner's frame (the plane's normal, the corner's axis
//!   and their cross product) round the section swept over the lead and back across to the
//!   plane, and padded by how far the next arc's turn moves the section over that stretch
//!   ([`cutter`], SolidCraft's `mitre_cutter`, #13543 and #23185). The box is local, not a
//!   half-space: a run that curls back past its own mitre plane far from the corner (#13543)
//!   keeps what lies there. Both boxes are subtracted in one Boolean.
//! - **Union.** The cut runs are united neighbours first, in a balanced tree (SolidCraft's
//!   `joined_runs`), each meeting the next across its mitre plane.
//!
//! The walls are named through the cuts and the union ([`SweepFaces::walls`], by given
//! piece); a lead's walls are not a piece's: what is left of them is named by corner
//! ([`SweepFaces::corners`], PF1706), as are an open chain's gap fills. A wall the cuts take whole is
//! [`Unsupported::CornerWallLost`].
//!
//! **Sheets** (an open chain's walls, [`sweep_open`](crate::sweep_open), KC-18; SolidCraft's
//! `sweep_sheet` through its `cornered`). The runs, leads and cutter boxes are the solid's.
//! Each run's sheet is trimmed by each box's face on its mitre plane
//! ([`scx_boolean::trim`]), keeping what a point of the run's own walls picks (the chain's
//! first segment's middle halfway along the run), and the cut runs are stitched
//! ([`scx_stitch::stitch`]). Two runs meet on one curve of the plane only where every point
//! of the section at the corner reaches the plane along a line or a lead on both sides: a
//! point short of the plane does (both runs' leads), one past it reaches it on each run's
//! piece at the corner, so next to an arc piece it lands elsewhere on each side (by about the
//! square of its reach past the plane over the arc's radius). That is decided up front from
//! the section's reach across the plane ([`meets`]); where the runs part, the gap between
//! their cuts is filled with faces of the mitre plane copying their cut edges ([`gap`],
//! PF1536, the 12-06 ruling: never sewn over a gap), as the solid's union does. SolidCraft
//! cuts with whole planes and sews at ten times the record's tolerance, joining edges that
//! lie apart (docs/12 `sheet-arc-corner-sewn-over`). An edge the stitch leaves open on a
//! mitre is [`Unsupported::CornerSeamOpen`]. A chain tilted from the path at its start
//! (kc-make7, [`walls::tilted`]) is carried rigidly: each run swept tilted from its carried
//! section, its sections at the joint on the two sides turned through the corner, so each
//! side's reach across the plane is its own section's ([`meets`]) and the gap is taken on the
//! arc's side ([`gap`]). A tilted solid's region is still refused [`Refusal::Placement`].
//!
//! The mitre between an arc's run and the next is the Booleans' plane-surface curve, not a
//! closed form: exactly as exact as the Boolean's intersection curve. What is not checked:
//! two mitre planes of one run meeting inside its section (a run shorter than its mitres),
//! which SolidCraft does not check either.

use std::collections::BTreeMap;

use scx_boolean::{BooleanError, BooleanOp, boolean_all, boolean_with, trim};
use scx_brep::op::Cx;
use scx_brep::op::MergeFaces;
use scx_brep::{Absent, Brep, Changes, Entity, FaceId, Operand, Origin};
use scx_num::budget::Stopped;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::Surface;

use super::ends::{kept, taken};
use super::gap;
use super::walls::{self, CornerFaces, Profile, SweepFaces, reach, renamed};
use crate::Made;
use crate::block::block;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Stop, frames};
use crate::revolve::Wall;
use crate::sheet::sheet;

/// A cut corner: the joint, the arriving and the leaving unit tangents.
#[derive(Debug, Clone, Copy)]
struct Mitre {
    at: Point3,
    from: UnitVec3,
    to: UnitVec3,
    /// The corner's number ([`Stop::Corner`]); a closed path's closing corner is the one
    /// after its last.
    corner: usize,
}

impl Mitre {
    /// SolidCraft's `mitre_of`: the unit normal of the plane halving the corner (along the
    /// leaving run), the corner's unit axis `from x to`, the binormal `normal x axis` and
    /// `cos(angle / 2)`.
    fn frame(&self) -> Result<(Vec3, Vec3, Vec3, f64), MakeError> {
        let (t1, t2) = (self.from.as_vec(), self.to.as_vec());
        let normal = (t1 + t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        let axis = t1
            .cross(t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        // SolidCraft's floor on the half turn's cosine
        Ok((normal, axis, normal.cross(axis), t1.dot(normal).max(1e-6)))
    }
}

/// Where `path` is cut: by piece, the corner before it when that corner is cut; and the
/// closing corner of a closed path when it is cut.
struct Cuts {
    before: Vec<Option<Mitre>>,
    closing: Option<Mitre>,
    closed: bool,
}

/// A piece's start and end.
fn ends(p: &Piece) -> (Point3, Point3) {
    match *p {
        Piece::Line { from, to } => (from, to),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let rise = match *p {
                Piece::Helix { rise, .. } => axis.as_vec() * (rise * angle),
                _ => Vec3::ZERO,
            };
            let end = centre + Rotation::about(axis, angle).apply(start - centre) + rise;
            (start, end)
        }
    }
}

fn cuts(path: &Path, res: Resolution) -> Option<Cuts> {
    let joints: Vec<(Piece, Option<crate::frames::Corner>)> =
        path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
    if joints.iter().any(|(p, _)| matches!(p, Piece::Helix { .. })) {
        // the walls refuse a helix piece first (`Unsupported::HelixPiece`)
        return None;
    }
    let is_arc = |i: usize| matches!(joints.get(i), Some((Piece::Arc { .. }, _)));
    let mut corners = 0;
    let before: Vec<Option<Mitre>> = joints
        .iter()
        .enumerate()
        .map(|(i, (_, c))| {
            let corner = corners;
            corners += usize::from(c.is_some());
            c.filter(|_| i > 0 && (is_arc(i - 1) || is_arc(i)))
                .map(|c| Mitre {
                    at: c.at,
                    from: c.from,
                    to: c.to,
                    corner,
                })
        })
        .collect();
    let closed = path.is_closed(res);
    let n = joints.len();
    // the closing corner as the walls read it: the tangents at the end and the start apart
    // by more than the G1 rule
    let closing = match (joints.first(), joints.last()) {
        (Some((first, _)), Some((last, _))) if closed && (is_arc(0) || is_arc(n - 1)) => {
            let (t_start, t_end) = (first.tangents()?.0, last.tangents()?.1);
            ((t_end.as_vec() - t_start.as_vec()).length() > G1_TANGENTS).then(|| Mitre {
                at: ends(first).0,
                from: t_end,
                to: t_start,
                corner: corners,
            })
        }
        _ => None,
    };
    (before.iter().any(Option::is_some) || closing.is_some()).then_some(Cuts {
        before,
        closing,
        closed,
    })
}

/// Whether the plain sweep along `path` goes this way: a corner next to an arc piece, decided
/// from the path alone.
pub(super) fn takes(path: &Path, res: Resolution) -> bool {
    cuts(path, res).is_some()
}

/// The section: the profile's outer loop placed at `origin` with axes `x`, `y`.
#[derive(Clone, Copy)]
struct Section<'a> {
    outer: &'a [Segment],
    origin: Point3,
    x: Vec3,
    y: Vec3,
    zone: f64,
}

impl Section<'_> {
    /// How far the section reaches from `from` along `d` (SolidCraft's `reach_along`):
    /// exactly for lines, arcs and circles ([`reach`]).
    fn reach(&self, from: Point3, d: Vec3) -> f64 {
        (self.origin - from).dot(d) + reach(self.outer, (self.x.dot(d), self.y.dot(d)), self.zone)
    }

    /// How far a run goes on straight past the cut corner `m` (SolidCraft's
    /// `corner_mitre_lead`): `behind / cos(angle / 2)` takes the section's point farthest
    /// short of the mitre plane to it, with SolidCraft's margin, a tenth more and a
    /// thousandth of the section's span in the corner's frame, and the zone (SolidCraft's
    /// 1e-6 mm) so the run's cap lies clear past the plane.
    fn lead(&self, m: &Mitre, exit: bool) -> Result<f64, MakeError> {
        let (normal, axis, binormal, cos_half) = m.frame()?;
        let cut = if exit { normal } else { -normal };
        let behind = self.reach(m.at, -cut).max(0.0);
        let ahead = self.reach(m.at, cut).max(0.0);
        let u_span = (self.reach(m.at, axis) + self.reach(m.at, -axis)).max(0.0);
        let v_span = (self.reach(m.at, binormal) + self.reach(m.at, -binormal)).max(0.0);
        let span = (ahead + behind).max(u_span).max(v_span);
        Ok((behind / cos_half) * 1.1 + span * 1e-3 + self.zone)
    }

    /// What the mitre at `m` cuts from a run (SolidCraft's `mitre_cutter`): a box on the
    /// `cut` side of the mitre plane (`cut` the plane's normal for the arriving run, its
    /// opposite for the leaving one), fitted in the frame `(cut, axis, cut x axis)` round
    /// the section swept along `dir` over the `lead` and back across to the plane. Next to
    /// an arc piece (`arc`: its centre, axis and angle) the box is padded by how far turning
    /// the section about the arc's axis over the stretch back to the plane moves it along
    /// each of the box's axes (#23185: an arc bending along the corner's axis). The pads
    /// are SolidCraft's: a twentieth of each span, the stretch's tenth more turn, and
    /// 1e-3 mm. The box's frame (its corner on the mitre plane, `z` the cut side, `x` the
    /// corner's axis) and its size: its face on the plane is the `x, y` rectangle of the size's
    /// first two.
    #[allow(clippy::many_single_char_names)]
    fn cutter(
        &self,
        m: &Mitre,
        exit: bool,
        dir: Vec3,
        lead: f64,
        arc: Option<(Point3, UnitVec3, f64)>,
    ) -> Result<(Frame, [Length; 3]), MakeError> {
        let (normal, axis, _, _) = m.frame()?;
        let at = m.at;
        let n = if exit { normal } else { -normal };
        let u = axis;
        let v = n.cross(u);
        let cos_half = dir.dot(n).max(1e-6);
        let ahead = self.reach(at, n).max(0.0);
        let back = ahead / cos_half;
        let u_min = -self.reach(at, -u);
        let u_max = self.reach(at, u);
        let dv = dir.dot(v);
        let s_v_min = (-back * dv).min(lead * dv);
        let s_v_max = (-back * dv).max(lead * dv);
        let v_min = -self.reach(at, -v) + s_v_min;
        let v_max = self.reach(at, v) + s_v_max;
        let n_max = ahead + lead * cos_half;
        let (pad_u, pad_v, pad_n) = match arc {
            Some((centre, k, angle)) if back > 0.0 => {
                let radius = at.distance(centre);
                let k = k.as_vec();
                if radius > 0.0 {
                    let theta = ((back / radius) * 1.1).min(angle.abs());
                    let one_minus_cos = if theta >= core::f64::consts::PI {
                        2.0
                    } else {
                        1.0 - scx_num::fmath::cos(theta)
                    };
                    let sin_bound = if theta >= core::f64::consts::FRAC_PI_2 {
                        1.0
                    } else {
                        scx_num::fmath::sin(theta)
                    };
                    let tiny = |w: Vec3| w.length() <= 1e-12;
                    let disp = |w: Vec3| {
                        let w_perp = w - k * w.dot(k);
                        let w_cross = w.cross(k);
                        let r_w = if tiny(w_perp) {
                            0.0
                        } else {
                            self.reach(centre, w_perp)
                                .abs()
                                .max(self.reach(centre, -w_perp).abs())
                        };
                        let c_w = if tiny(w_cross) {
                            0.0
                        } else {
                            self.reach(at, w_cross)
                                .abs()
                                .max(self.reach(at, -w_cross).abs())
                        };
                        one_minus_cos * r_w + sin_bound * c_w
                    };
                    (disp(u), disp(v), disp(n))
                } else {
                    (0.0, 0.0, 0.0)
                }
            }
            _ => (0.0, 0.0, 0.0),
        };
        let pad_u = 0.05 * (u_max - u_min).max(0.0) + pad_u + 1e-3;
        let pad_v = 0.05 * (v_max - v_min).max(0.0) + 0.05 * (lead + back) + pad_v + 1e-3;
        let pad_n = 0.05 * n_max.max(0.0) + pad_n + 1e-3;
        let (u0, u1) = (u_min - pad_u, u_max + pad_u);
        let (v0, v1) = (v_min - pad_v, v_max + pad_v);
        let depth = n_max + pad_n;
        let frame =
            Frame::new(at + u * u0 + v * v0, n, u).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let size = [
            Length::from_mm(u1 - u0),
            Length::from_mm(v1 - v0),
            Length::from_mm(depth),
        ];
        Ok((frame, size))
    }
}

/// One run: its given pieces in order, the corner it leaves and the one it arrives at.
struct Run {
    pieces: Vec<usize>,
    entry: Option<Mitre>,
    exit: Option<Mitre>,
}

fn runs(c: &Cuts) -> Vec<Run> {
    let n = c.before.len();
    let starts: Vec<usize> = (0..n)
        .filter(|&i| c.before.get(i).is_some_and(Option::is_some))
        .collect();
    let at = |i: usize| c.before.get(i).copied().flatten();
    let mut out = Vec::new();
    if c.closed && c.closing.is_none() {
        // runs from cut to cut, the last one on through the start
        for (k, &s) in starts.iter().enumerate() {
            let e = starts
                .get(k + 1)
                .copied()
                .unwrap_or_else(|| starts.first().copied().unwrap_or(0) + n);
            out.push(Run {
                pieces: (s..e).map(|i| i % n).collect(),
                entry: at(s),
                exit: at(e % n),
            });
        }
        return out;
    }
    let mut bounds = vec![0];
    bounds.extend(starts.iter().copied().filter(|&s| s > 0));
    bounds.push(n);
    for w in bounds.windows(2) {
        let &[s, e] = w else { continue };
        out.push(Run {
            pieces: (s..e).collect(),
            entry: if s == 0 { c.closing } else { at(s) },
            exit: if e == n { c.closing } else { at(e) },
        });
    }
    out
}

/// A cut run or a union of them: its body, its walls by given piece and its caps.
pub(super) struct Part {
    pub(super) body: Brep,
    pub(super) walls: Vec<PieceWalls>,
    /// Every face of the sweep's start cap the part holds ([`SweepFaces::start`]).
    pub(super) start: Vec<FaceId>,
    /// Every face of the sweep's end cap the part holds ([`SweepFaces::end`]).
    pub(super) end: Vec<FaceId>,
    /// Walls that may be buried in another part (a bend's side, module `bent`): `None`
    /// where the part has no face for the segment or a union buried it.
    pub(super) loose: Vec<LooseWalls>,
    /// The faces at the cut corners that are no piece's wall ([`SweepFaces::corners`]), each
    /// with every face a cut or a union made of it.
    pub(super) at_corners: Vec<AtCorner>,
}

/// A face at a cut corner ([`SweepFaces::corners`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct AtCorner {
    /// The corner's number ([`Stop::Corner`]).
    corner: usize,
    /// A lead's wall, by `(loop, segment)`, or `None` for a face on the mitre plane.
    lead: Option<(usize, usize)>,
    face: FaceId,
}

/// `at` with each face taken by `map` to every face made of it.
fn descended(at: Vec<AtCorner>, map: &impl Fn(FaceId) -> Vec<FaceId>) -> Vec<AtCorner> {
    at.into_iter()
        .flat_map(|a| {
            map(a.face)
                .into_iter()
                .map(move |face| AtCorner { face, ..a })
        })
        .collect()
}

/// Every face of a Boolean's left operand's face `f` in its result, each once: `f` while it
/// is live (neither removed nor absorbed; a split keeps `f`'s id on one piece), the face it
/// merged into, and each piece made of it (`Changes::faces::split_of` and the new faces whose
/// origin it is).
fn kept_all(changes: &Changes, f: FaceId) -> Vec<FaceId> {
    let faces = &changes.faces;
    let absorbed = faces.merged.iter().any(|m| m.absorbed.contains(&f));
    let live = (!absorbed && !faces.removed.contains(&f)).then_some(f);
    let made = live
        .into_iter()
        .chain(
            faces
                .merged
                .iter()
                .filter(|m| m.absorbed.contains(&f))
                .map(|m| m.survivor),
        )
        .chain(
            faces
                .split_of(f)
                .into_iter()
                .flat_map(|s| s.pieces.iter().copied()),
        )
        .chain(
            faces
                .created
                .iter()
                .filter(|(_, os)| os.contains(Origin::Face(f)))
                .map(|(id, _)| *id),
        );
    let mut out: Vec<FaceId> = Vec::new();
    for g in made {
        if !out.contains(&g) {
            out.push(g);
        }
    }
    out
}

/// Every face of a Boolean's right operand's (operand 1) face `g` in its result: each piece
/// made of it and the face it merged into.
fn taken_all(changes: &Changes, g: FaceId) -> Vec<FaceId> {
    let o = Origin::Operand(Operand::from_raw(1), Entity::Face(g));
    changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .chain(
            changes
                .faces
                .merged
                .iter()
                .filter(|m| m.taken.contains(&o))
                .map(|m| m.survivor),
        )
        .collect()
}

/// A path piece's index and its walls that may be buried, `[loop][segment]`.
pub(super) type LooseWalls = (usize, Vec<Vec<Option<Wall>>>);

/// `walls` with their faces taken by `map`, a face it loses `None`.
fn loosely(walls: Vec<LooseWalls>, map: &impl Fn(FaceId) -> Option<FaceId>) -> Vec<LooseWalls> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let loops = loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| w.and_then(|w| moved(w, map)))
                        .collect()
                })
                .collect();
            (piece, loops)
        })
        .collect()
}

/// A path piece's index and its walls, `[loop][segment]`.
pub(super) type PieceWalls = (usize, Vec<Vec<Wall>>);

/// `w` with its faces taken by `map`; `None` where one has gone.
fn moved(w: Wall, map: &impl Fn(FaceId) -> Option<FaceId>) -> Option<Wall> {
    Some(match w {
        Wall::OnAxis => Wall::OnAxis,
        Wall::Buried => Wall::Buried,
        Wall::Face(f) => Wall::Face(map(f)?),
        Wall::Split { before, after } => Wall::Split {
            before: map(before)?,
            after: map(after)?,
        },
    })
}

fn carried(
    walls: Vec<PieceWalls>,
    map: &impl Fn(FaceId) -> Option<FaceId>,
) -> Result<Vec<PieceWalls>, MakeError> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let lost = || MakeError::Unsupported(Unsupported::CornerWallLost { piece });
            loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| moved(w, map).ok_or_else(lost))
                        .collect::<Result<Vec<Wall>, MakeError>>()
                })
                .collect::<Result<Vec<_>, MakeError>>()
                .map(|l| (piece, l))
        })
        .collect()
}

fn joined(e: BooleanError) -> MakeError {
    match e {
        BooleanError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::CornerJoin(e)),
    }
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, a path [`takes`] takes
/// (module docs).
pub(super) fn plain(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    swept(Profile::Region(profile), joins, plane, path, cx)
}

/// The open sweep's walls of the chain `profile`, placed in `plane`, along `path`, a path
/// [`takes`] takes (module docs, "Sheets"): each run's sheet cut back to its mitre planes and
/// the runs stitched, where every cut corner's runs meet on one curve
/// ([`meets`]); otherwise [`Unsupported::CornerOnArc`] for the first corner where they
/// do not.
pub(super) fn open(
    profile: &Polycurve,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    swept(Profile::Chain(profile), joins, plane, path, cx)
}

/// One run as it is swept: its given pieces, the route with its leads, the frame it starts
/// in, its sections at its two ends and its leads' lengths.
struct Planned {
    /// The corners cut at its start and its end (a chain's section in the mitre plane is
    /// not cut).
    entry: Option<Mitre>,
    exit: Option<Mitre>,
    /// Whether the runs part at its exit corner, the gap to be filled.
    parted: bool,
    run: Run,
    given: Vec<Piece>,
    core: Path,
    start: (Point3, Vec3, Vec3),
    end: (Point3, Vec3, Vec3),
    pre: f64,
    post: f64,
    t0: UnitVec3,
    t1: UnitVec3,
    /// The run's free rims, at the open path's start and end ([`gap::Rim`]).
    rims: (Option<gap::Rim>, Option<gap::Rim>),
}

/// Whether the two runs at the cut corner `m` meet on one curve of its mitre plane: each
/// point of the section arriving there (`end`) reaches the plane along a line or a lead on
/// both sides, never along an arc's walls. The leaving run's section is the arriving one
/// turned through the corner, which takes a point's height over the plane to its opposite.
/// So a point short of the plane (behind, along its normal) before the joint reaches it on
/// both runs' leads, and they meet; one past it (ahead) reaches it on the arriving piece
/// before the joint and on the leaving piece after it. Next to an arc piece on either side
/// the runs meet only where the section lies wholly behind the plane, within the zone; where
/// an arc carries a point to the plane its two runs reach it in different places, and the
/// gap between them is filled (module `gap`, PF1536).
///
/// The arriving arc carries a point of the arriving section `end` past the plane, the leaving
/// arc one of the leaving section `start` short of it. A square section is one at the joint
/// on both sides as far as the plane goes (its heights agree); a tilted one (kc-make7) is
/// turned through the corner, so each side's heights are its own section's.
fn meets(
    m: &Mitre,
    end: &Section<'_>,
    start: &Section<'_>,
    arriving_arc: bool,
    leaving_arc: bool,
) -> Result<bool, MakeError> {
    let (normal, ..) = m.frame()?;
    Ok((!arriving_arc || end.reach(m.at, normal) <= end.zone)
        && (!leaving_arc || start.reach(m.at, -normal) <= start.zone))
}

/// Whether the section `at` lies in the mitre plane of `m` and square to the path's unit
/// tangent `t` there (along the corner's axis, so the turn through the corner keeps it),
/// within the zone.
fn in_plane(m: &Mitre, at: &Section<'_>, t: Vec3) -> Result<bool, MakeError> {
    let (normal, ..) = m.frame()?;
    Ok([normal, -normal, t, -t]
        .iter()
        .all(|&d| at.reach(m.at, d) <= at.zone))
}

/// Where face `g` of operand `k` of a stitch went.
pub(crate) fn stitched_face(changes: &Changes, k: usize, g: FaceId) -> Option<FaceId> {
    let o = Origin::Operand(Operand::from_raw(u32::try_from(k).ok()?), Entity::Face(g));
    changes
        .faces
        .created
        .iter()
        .find(|(_, os)| os.contains(o))
        .map(|(id, _)| *id)
        .or_else(|| {
            changes
                .faces
                .merged
                .iter()
                .find(|m| m.taken.contains(&o))
                .map(|m| m.survivor)
        })
}

#[allow(clippy::too_many_lines)]
fn swept(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let Some(c) = cuts(path, res) else {
        return walls::built(profile, joins, plane, path, doc);
    };
    let pieces: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let n = pieces.len();
    // the stations at each piece's start (a corner's leaving side): the profile's place there
    let stops: Vec<Stop> = pieces.iter().map(|&(_, f)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let first = stations
        .first()
        .ok_or(MakeError::Defect(Defect::Interval))?;
    let offset = plane.origin().distance(first.at);
    let tilt = (plane.z().as_vec() - first.tangent.as_vec()).length();
    // a chain tilted from the path is carried rigidly round the corners (kc-make7): each run
    // swept tilted ([`walls::tilted`]), the gaps where its runs part filled on the arc's side
    let tilted = matches!(profile, Profile::Chain(_))
        && walls::tilted(plane.z().as_vec(), first.tangent.as_vec());
    if !(offset <= zone && (tilt <= G1_TANGENTS || tilted)) {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let outer = match profile {
        Profile::Region(r) => r.outer().segments(),
        Profile::Chain(c) => c.segments(),
    };
    let section = |(origin, x, y): (Point3, Vec3, Vec3)| Section {
        outer,
        origin,
        x,
        y,
        zone,
    };
    let is_arc = |i: usize| matches!(pieces.get(i), Some((Piece::Arc { .. }, _)));

    // Every run planned before any is built, so a corner whose runs do not meet is refused
    // at the cost of the plan alone.
    let mut planned = Vec::new();
    for run in runs(&c) {
        let Some(&s) = run.pieces.first() else {
            continue;
        };
        let given: Vec<Piece> = run
            .pieces
            .iter()
            .filter_map(|&i| pieces.get(i).map(|p| p.0))
            .collect();
        let (Some(head), Some(tail)) = (given.first(), given.last()) else {
            continue;
        };
        let st = stations.get(s).ok_or(MakeError::Defect(Defect::Interval))?;
        let (px, py) = (st.turn.apply(x), st.turn.apply(y));
        let t0 = head
            .tangents()
            .ok_or(MakeError::Defect(Defect::Interval))?
            .0;
        let t1 = tail
            .tangents()
            .ok_or(MakeError::Defect(Defect::Interval))?
            .1;
        let (a0, b1) = (ends(head).0, ends(tail).1);
        let core = path.alike(&given, res)?;
        let end_turn = match run.exit {
            Some(_) => {
                frames(&core, &[Stop::At(1.0)])
                    .map_err(|e| MakeError::Defect(Defect::Station(e)))?
                    .first()
                    .ok_or(MakeError::Defect(Defect::Interval))?
                    .turn
            }
            None => Rotation::IDENTITY,
        };
        let start = (a0, px, py);
        let end = (b1, end_turn.apply(px), end_turn.apply(py));
        // a chain's runs that part at the corner get the gap filled (module `gap`)
        let parted = match (profile, run.exit) {
            (Profile::Chain(_), Some(m)) => {
                let last = run.pieces.last().copied().unwrap_or(s);
                let next = (last + 1) % n;
                let st = stations
                    .get(next)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let start = (st.at, st.turn.apply(x), st.turn.apply(y));
                !meets(
                    &m,
                    &section(end),
                    &section(start),
                    is_arc(last),
                    is_arc(next),
                )?
            }
            _ => false,
        };
        // A chain's section lying in a mitre plane (along the corner's axis) ends its run there
        // as it is: no lead and no cut, its edge the neighbour's (the turn through the corner
        // keeps the axis). A cut there would only touch the run along that edge.
        let cut = |m: Option<Mitre>,
                   at: (Point3, Vec3, Vec3),
                   t: UnitVec3|
         -> Result<Option<Mitre>, MakeError> {
            match (profile, m) {
                (Profile::Chain(_), Some(m)) if in_plane(&m, &section(at), t.as_vec())? => Ok(None),
                (_, m) => Ok(m),
            }
        };
        let entry = cut(run.entry, start, t0)?;
        let exit = cut(run.exit, end, t1)?;
        let pre = entry.map_or(Ok(0.0), |m| section(start).lead(&m, false))?;
        let post = exit.map_or(Ok(0.0), |m| section(end).lead(&m, true))?;
        // the free rims (an open path's ends): the section's plane there, facing the run
        let rim = |at: Point3, (x, y): (Vec3, Vec3), into: Vec3| {
            let n = x.cross(y);
            gap::Rim {
                at,
                x,
                y,
                inward: if n.dot(into) < 0.0 { -n } else { n },
            }
        };
        let open_end = !c.closed;
        let rims = (
            (open_end && run.entry.is_none()).then(|| rim(a0, (px, py), t0.as_vec())),
            match (open_end, run.exit) {
                (true, None) => {
                    let turn = frames(&core, &[Stop::At(1.0)])
                        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
                        .first()
                        .ok_or(MakeError::Defect(Defect::Interval))?
                        .turn;
                    Some(rim(b1, (turn.apply(px), turn.apply(py)), -t1.as_vec()))
                }
                _ => None,
            },
        );
        planned.push(Planned {
            entry,
            exit,
            parted,
            run,
            given,
            core,
            start,
            end,
            pre,
            post,
            t0,
            t1,
            rims,
        });
    }

    let arc = |p: &Piece| match *p {
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Some((centre, axis, angle)),
        Piece::Line { .. } | Piece::Helix { .. } => None,
    };
    // each corner whose runs part (its mitre, arriving run and side), and each run's leaving
    // side by the corner it starts at
    let mut parted = Vec::new();
    let mut leaving = BTreeMap::new();
    for (k, p) in planned.iter().enumerate() {
        if let (true, Some(m)) = (p.parted, p.exit) {
            let side = gap::Side {
                x: p.end.1,
                y: p.end.2,
                tangent: p.t1.as_vec(),
                arc: p.given.last().and_then(arc),
                rim: p.rims.0,
            };
            parted.push((m, k, side));
        }
        if let Some(m) = p.entry {
            let side = gap::Side {
                x: p.start.1,
                y: p.start.2,
                tangent: p.t0.as_vec(),
                arc: p.given.first().and_then(arc),
                rim: p.rims.1,
            };
            leaving.insert(m.corner, (k, side));
        }
    }

    let mut parts = Vec::new();
    for p in planned {
        let Planned {
            entry,
            exit,
            parted: _,
            run,
            given,
            core,
            start,
            end,
            pre,
            post,
            t0,
            t1,
            rims,
        } = p;
        let Some(&s) = run.pieces.first() else {
            continue;
        };
        let (a0, px, py) = start;
        let b1 = end.0;
        let mut route = Vec::with_capacity(given.len() + 2);
        let lead_in = usize::from(entry.is_some());
        if entry.is_some() {
            route.push(Piece::Line {
                from: a0 - t0.as_vec() * pre,
                to: a0,
            });
        }
        route.extend_from_slice(&given);
        if exit.is_some() {
            route.push(Piece::Line {
                from: b1,
                to: b1 + t1.as_vec() * post,
            });
        }
        let route = path.alike(&route, res)?;
        let frame = if s == 0 && entry.is_none() {
            *plane
        } else {
            // a tilted run's frame is its carried section's (kc-make7)
            let z = if tilted { px.cross(py) } else { t0.as_vec() };
            Frame::new(a0 - t0.as_vec() * pre, z, px)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        };
        let index = |k: usize| {
            k.checked_sub(lead_in)
                .and_then(|k| run.pieces.get(k).copied())
                .unwrap_or(s)
        };
        let made =
            walls::built(profile, joins, &frame, &route, doc).map_err(|e| renamed(e, index))?;
        // the leads' walls, by the corner each runs past (module docs: a lead's walls are
        // not a piece's)
        let mut leads = Vec::new();
        for (m, k) in [(entry, 0), (exit, lead_in + given.len())] {
            let (Some(m), Some(loops)) = (m, made.faces.walls.get(k)) else {
                continue;
            };
            for (l, segs) in loops.iter().enumerate() {
                for (g, w) in segs.iter().enumerate() {
                    for face in faces_of(w) {
                        leads.push(AtCorner {
                            corner: m.corner,
                            lead: Some((l, g)),
                            face,
                        });
                    }
                }
            }
        }
        let walls: Vec<PieceWalls> = made
            .faces
            .walls
            .into_iter()
            .enumerate()
            .filter_map(|(k, w)| {
                let k = k.checked_sub(lead_in)?;
                run.pieces.get(k).map(|&i| (i, w))
            })
            .collect();
        let (Some(head), Some(tail)) = (given.first(), given.last()) else {
            continue;
        };
        let mut boxes = Vec::with_capacity(2);
        let cut_corners: Vec<Mitre> = entry.into_iter().chain(exit).collect();
        if let Some(m) = entry {
            boxes.push(section(start).cutter(&m, false, -t0.as_vec(), pre, arc(head))?);
        }
        if let Some(m) = exit {
            boxes.push(section(end).cutter(&m, true, t1.as_vec(), post, arc(tail))?);
        }
        let mut mitres = Vec::new();
        let (body, map_changes) = match profile {
            Profile::Region(_) => {
                let mut blocks = Vec::with_capacity(boxes.len());
                for (frame, size) in &boxes {
                    blocks.push(block(frame, *size, cx)?.body);
                }
                let rest: Vec<&Brep> = blocks.iter().collect();
                let done =
                    boolean_all(&made.body, &rest, BooleanOp::Subtract, cx).map_err(joined)?;
                // what the boxes leave on the run: its faces on the mitre planes
                for (face, os) in &done.changes.faces.created {
                    if os.iter().any(|o| matches!(o, Origin::Operand(..))) {
                        let corner = on_mitre(&done.body, *face, &cut_corners)?;
                        mitres.push(AtCorner {
                            corner,
                            lead: None,
                            face: *face,
                        });
                    }
                }
                (done.body, vec![done.changes])
            }
            Profile::Chain(chain) => {
                // the sheet trimmed by each box's face on its mitre plane, keeping what a point
                // of the run's own walls picks: the chain's middle placed halfway along the core
                let mut keep = vec![core_point(&core, chain, start)?];
                // and, at the run's free rim (an open path's end), each vertex of the chain
                // standing on the kept side of the mitre plane: where the plane cuts the
                // walls out to the rim and back (a stretch reaching the plane past the
                // path's end), what lies between the rim and the plane beyond is the run's
                // too, an island the first point does not reach (kc-make9)
                let cut_at = |m: Option<Mitre>, exit: bool| -> Result<_, MakeError> {
                    m.map(|m| m.frame().map(|(n, ..)| (m.at, if exit { n } else { -n })))
                        .transpose()
                };
                for (r, m) in [
                    (rims.0, cut_at(exit, true)?),
                    (rims.1, cut_at(entry, false)?),
                ] {
                    let (Some(r), Some((at, cut))) = (r, m) else {
                        continue;
                    };
                    for s in chain.segments() {
                        for q in [s.start(), s.end()] {
                            let p = r.at + r.x * q.x + r.y * q.y;
                            if (p - at).dot(cut) < -zone {
                                keep.push(p);
                            }
                        }
                    }
                }
                let mut body = made.body;
                let mut steps = Vec::with_capacity(boxes.len());
                for (frame, size) in &boxes {
                    let face = mitre_face(frame, size, res, cx)?;
                    let done = trim(&body, &face, &keep, cx).map_err(joined)?;
                    steps.push(done.changes);
                    body = done.body;
                }
                (body, steps)
            }
        };
        let map = |f: FaceId| {
            let mut at = Some(f);
            for (k, ch) in map_changes.iter().enumerate() {
                let b = if k + 1 == map_changes.len() {
                    Some(&body)
                } else {
                    None
                };
                at = at.and_then(|g| match b {
                    Some(b) => kept(b, ch, g),
                    None => kept_in(ch, g),
                });
            }
            at
        };
        let map_all = |f: FaceId| {
            let mut at = vec![f];
            for ch in &map_changes {
                at = at.into_iter().flat_map(|g| kept_all(ch, g)).collect();
            }
            at
        };
        let mut at_corners = descended(leads, &map_all);
        at_corners.extend(mitres);
        parts.push(Part {
            loose: Vec::new(),
            at_corners,
            walls: carried(walls, &map)?,
            start: if run.entry.is_none() {
                made.faces.start.iter().filter_map(|&f| map(f)).collect()
            } else {
                Vec::new()
            },
            end: if run.exit.is_none() {
                made.faces.end.iter().filter_map(|&f| map(f)).collect()
            } else {
                Vec::new()
            },
            body,
        });
    }
    let whole = match profile {
        Profile::Region(_) => {
            // neighbours first, in a balanced tree
            while parts.len() > 1 {
                let mut next = Vec::with_capacity(parts.len().div_ceil(2));
                let mut it = parts.into_iter();
                while let Some(a) = it.next() {
                    match it.next() {
                        Some(b) => next.push(unite(a, b, cx)?),
                        None => next.push(a),
                    }
                }
                parts = next;
            }
            parts.pop().ok_or(MakeError::Defect(Defect::Interval))?
        }
        Profile::Chain(_) => {
            let mut gaps = Vec::new();
            for &(m, k, arriving) in &parted {
                let (normal, ..) = m.frame()?;
                let found = leaving.get(&m.corner).and_then(|&(l, side)| {
                    Some((l, side, &parts.get(k)?.body, &parts.get(l)?.body))
                });
                let Some((l, leaving, a, b)) = found else {
                    return Err(MakeError::Defect(Defect::Interval));
                };
                let corner = gap::Corner {
                    number: m.corner,
                    at: m.at,
                    normal,
                    chain: outer,
                    arriving,
                    leaving,
                    tilted,
                    zone,
                };
                let filled = gap::filled(&corner, a, b, cx)?;
                // the runs with their cut edges split where a gap ends inside one
                for (i, body) in [(k, filled.arriving), (l, filled.leaving)] {
                    if let (Some(body), Some(part)) = (body, parts.get_mut(i)) {
                        part.body = body;
                    }
                }
                gaps.extend(filled.faces.into_iter().map(|g| (m.corner, g)));
            }
            // The runs' cut edges carry their exact curves where one is known (`gap::filled`:
            // the lead's image of the segment, an arc run's ruling, the arriving run's own cut
            // over a gap of no area), so the stitch joins one curve on both sides and does not
            // search two fits' gap to 1e-9 (SD60, SD77, SD87: the S cubic at a quarter then a
            // line 46.5G -> 573M instructions against the app's 670M; the bent chain tilted
            // facing back up then a quarter 24.3G -> 93M against 142M; the arched chain between
            // two arcs 218.5G -> 622M against 950M).
            parts.extend(gaps.into_iter().map(|(corner, body)| {
                Part {
                    at_corners: body
                        .faces()
                        .map(|f| AtCorner {
                            corner,
                            lead: None,
                            face: f.id(),
                        })
                        .collect(),
                    body,
                    walls: Vec::new(),
                    start: Vec::new(),
                    end: Vec::new(),
                    loose: Vec::new(),
                }
            }));
            sewn(parts, cx)?
        }
    };
    let mut walls: Vec<Option<Vec<Vec<Wall>>>> = vec![None; n];
    for (i, w) in whole.walls {
        if let Some(slot) = walls.get_mut(i) {
            *slot = Some(w);
        }
    }
    let walls = walls
        .into_iter()
        .enumerate()
        .map(|(piece, w)| {
            w.ok_or(MakeError::Unsupported(Unsupported::CornerWallLost {
                piece,
            }))
        })
        .collect::<Result<Vec<_>, MakeError>>()?;
    // each cut corner by the piece leaving it
    let leaving_piece: BTreeMap<usize, usize> = runs(&c)
        .iter()
        .filter_map(|r| Some((r.entry?.corner, *r.pieces.first()?)))
        .collect();
    let caps: Vec<FaceId> = whole.start.iter().chain(&whole.end).copied().collect();
    let corners = corner_faces(
        &whole.body,
        &whole.at_corners,
        &caps,
        &walls,
        &leaving_piece,
    )?;
    Ok(Made {
        body: whole.body,
        faces: SweepFaces {
            start: whole.start,
            end: whole.end,
            walls,
            corners,
            basis: None,
        },
    })
}

/// The faces of a [`Wall`].
fn faces_of(w: &Wall) -> Vec<FaceId> {
    match *w {
        Wall::Face(f) => vec![f],
        Wall::Split { before, after } => vec![before, after],
        Wall::OnAxis | Wall::Buried => Vec::new(),
    }
}

/// The corner of `cuts` on whose mitre plane the face `face` of `body`, made of a cutter box,
/// lies: the one whose plane is nearest the face's plane when the run is cut at both ends (a
/// box leaves faces on its mitre plane only).
fn on_mitre(body: &Brep, face: FaceId, cuts: &[Mitre]) -> Result<usize, MakeError> {
    let absent = || {
        MakeError::Defect(Defect::Absent(Absent {
            entity: Entity::Face(face),
        }))
    };
    // a box's faces are planes, and a Boolean keeps a face's surface
    let origin = match body.face(face).ok_or_else(absent)?.surface() {
        Surface::Plane(p) => p.frame().origin(),
        _ => return Err(MakeError::Defect(Defect::PlaneFrame)),
    };
    let mut best: Option<(f64, usize)> = None;
    for m in cuts {
        let (n, ..) = m.frame()?;
        let d = (origin - m.at).dot(n).abs();
        if best.is_none_or(|(b, _)| d < b) {
            best = Some((d, m.corner));
        }
    }
    best.map(|(_, c)| c)
        .ok_or(MakeError::Defect(Defect::Interval))
}

/// [`SweepFaces::corners`] from the faces at the corners of the united or sewn `body`: each
/// face of it no piece's wall and no cap, by the piece leaving its corner; a face at a corner
/// no run leaves is [`Defect::CornerUnrun`] (every cut corner is some run's entry, so that is
/// our bug).
fn corner_faces(
    body: &Brep,
    at: &[AtCorner],
    caps: &[FaceId],
    walls: &[Vec<Vec<Wall>>],
    leaving_piece: &BTreeMap<usize, usize>,
) -> Result<Vec<CornerFaces>, MakeError> {
    let named: Vec<FaceId> = walls
        .iter()
        .flatten()
        .flatten()
        .flat_map(faces_of)
        .chain(caps.iter().copied())
        .collect();
    let mut by: BTreeMap<usize, CornerFaces> = BTreeMap::new();
    let mut seen: Vec<FaceId> = Vec::new();
    for a in at {
        if named.contains(&a.face) || seen.contains(&a.face) || body.face(a.face).is_none() {
            continue;
        }
        seen.push(a.face);
        let piece = *leaving_piece
            .get(&a.corner)
            .ok_or(MakeError::Defect(Defect::CornerUnrun { corner: a.corner }))?;
        let c = by.entry(piece).or_insert_with(|| CornerFaces {
            piece,
            leads: Vec::new(),
            mitre: Vec::new(),
        });
        match a.lead {
            Some((l, g)) => {
                if c.leads.len() <= l {
                    c.leads.resize(l + 1, Vec::new());
                }
                if let Some(segs) = c.leads.get_mut(l) {
                    if segs.len() <= g {
                        segs.resize(g + 1, Vec::new());
                    }
                    if let Some(faces) = segs.get_mut(g) {
                        faces.push(a.face);
                    }
                }
            }
            None => c.mitre.push(a.face),
        }
    }
    Ok(by.into_values().collect())
}

/// A point of a run's own walls, clear of its mitres: the chain's first segment's middle
/// placed at the station halfway along the run's given pieces.
fn core_point(
    core: &Path,
    chain: &Polycurve,
    (_, px, py): (Point3, Vec3, Vec3),
) -> Result<Point3, MakeError> {
    let st = frames(core, &[Stop::At(0.5)]).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let st = st.first().ok_or(MakeError::Defect(Defect::Interval))?;
    let q = chain
        .segments()
        .first()
        .ok_or(MakeError::Defect(Defect::Interval))?
        .point_at(0.5);
    Ok(st.at + st.turn.apply(px) * q.x + st.turn.apply(py) * q.y)
}

/// The face of a cutter box (`frame`, `size`) on its mitre plane, as a sheet.
fn mitre_face(
    frame: &Frame,
    size: &[Length; 3],
    res: Resolution,
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    let (w, h) = (size[0].mm(), size[1].mm());
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(w, 0.0),
        Point2::new(w, h),
        Point2::new(0.0, h),
    ];
    let outer = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let rect = Region::new(outer, Vec::new(), res).map_err(MakeError::from)?;
    Ok(sheet(&[rect], frame, cx)?.body)
}

/// Where face `f` of a step's input went, when the step's result is not at hand: the face
/// it merged into, else the face made from it (as [`kept`] reads them); `f` itself when the
/// step names no change to it.
fn kept_in(changes: &Changes, f: FaceId) -> Option<FaceId> {
    if let Some(m) = changes
        .faces
        .merged
        .iter()
        .find(|m| m.absorbed.contains(&f))
    {
        return Some(m.survivor);
    }
    if let Some((id, _)) = changes
        .faces
        .created
        .iter()
        .find(|(_, os)| os.contains(Origin::Face(f)))
    {
        return Some(*id);
    }
    (!changes.faces.removed.contains(&f)).then_some(f)
}

/// The cut runs of an open sweep stitched into one sheet. Their cut edges meet on their
/// mitre planes (decided up front by [`meets`]); an edge the stitch leaves open there is a
/// defect, never a slit left in the sheet.
fn sewn(parts: Vec<Part>, cx: &mut Cx<'_>) -> Result<Part, MakeError> {
    if parts.len() == 1 {
        return parts
            .into_iter()
            .next()
            .ok_or(MakeError::Defect(Defect::Interval));
    }
    let sheets: Vec<&Brep> = parts.iter().map(|p| &p.body).collect();
    let done = stitch(&sheets, Want::Sheets, cx).map_err(|e| match e {
        StitchError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::CornerSew {
            kind: e.kind(),
            name: e.name(),
        }),
    })?;
    if !done.report.left.is_empty() {
        return Err(MakeError::Unsupported(Unsupported::CornerSeamOpen {
            open: done.report.left.len(),
        }));
    }
    let changes = &done.done.changes;
    let body = &done.done.body;
    let mut walls = Vec::new();
    let mut at_corners = Vec::new();
    for (k, p) in parts.into_iter().enumerate() {
        let map = |f: FaceId| {
            if k == 0 {
                kept(body, changes, f)
            } else {
                stitched_face(changes, k, f)
            }
        };
        walls.extend(carried(p.walls, &map)?);
        at_corners.extend(descended(p.at_corners, &|f| map(f).into_iter().collect()));
    }
    Ok(Part {
        body: done.done.body,
        walls,
        start: Vec::new(),
        end: Vec::new(),
        loose: Vec::new(),
        at_corners,
    })
}

/// Every face a union of `a` and `b` made of the cap faces `a` (its left operand) and `b`
/// hold, each once, in order.
fn capped(a: &[FaceId], b: &[FaceId], changes: &Changes) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    let made = a
        .iter()
        .flat_map(|&f| kept_all(changes, f))
        .chain(b.iter().flat_map(|&g| taken_all(changes, g)));
    for f in made {
        if !out.contains(&f) {
            out.push(f);
        }
    }
    out
}

/// `a` and `b` united, their walls and caps carried.
pub(super) fn unite(a: Part, b: Part, cx: &mut Cx<'_>) -> Result<Part, MakeError> {
    // both pieces are the sweep's own: merge across their construction edges
    let done = boolean_with(
        &a.body,
        &b.body,
        BooleanOp::Union,
        MergeFaces::AcrossOperandEdges,
        cx,
    )
    .map_err(joined)?;
    let (body, changes): (&Brep, &Changes) = (&done.body, &done.changes);
    let left = |f: FaceId| kept(body, changes, f);
    let right = |g: FaceId| taken(changes, g);
    let mut walls = carried(a.walls, &left)?;
    walls.extend(carried(b.walls, &right)?);
    let mut loose = loosely(a.loose, &left);
    loose.extend(loosely(b.loose, &right));
    let mut at_corners = descended(a.at_corners, &|f| kept_all(changes, f));
    at_corners.extend(descended(b.at_corners, &|g| taken_all(changes, g)));
    Ok(Part {
        walls,
        loose,
        at_corners,
        // every face of each cap either holds, once (a bend's two sides' caps may merge
        // into one face across the axis)
        start: capped(&a.start, &b.start, changes),
        end: capped(&a.end, &b.end, changes),
        body: done.body,
    })
}

#[cfg(test)]
mod tests {
    //! Where a union puts its left operand's faces ([`kept_all`], [`capped`]).

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    fn boxed(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Made<crate::BlockFaces> {
        let frame = Frame::new(
            Point3::new(at[0], at[1], at[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        block(&frame, size.map(Length::from_mm), cx).unwrap()
    }

    /// A 10 x 4 x 4 block united with a 2 x 6 x 2 bar through the middle of its bottom face
    /// (bend-review-1): the bottom is split in two, one piece keeping its id; both are the
    /// bottom's, and a cap held there names both.
    #[test]
    fn a_split_left_face_names_every_piece() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let a = boxed([0.0; 3], [10.0, 4.0, 4.0], cx);
        let b = boxed([4.0, -1.0, -1.0], [2.0, 6.0, 2.0], cx);
        let done = boolean_with(
            &a.body,
            &b.body,
            BooleanOp::Union,
            MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap();
        let bottom = a.faces.bottom;
        let split = done.changes.faces.split_of(bottom).unwrap();
        assert_eq!(split.pieces.len(), 2, "{split:?}");
        assert!(split.pieces.contains(&bottom));
        assert!(done.body.face(bottom).is_some());
        let mut got = kept_all(&done.changes, bottom);
        got.sort();
        assert_eq!(got, split.pieces);
        let mut caps = capped(&[bottom], &[], &done.changes);
        caps.sort();
        assert_eq!(caps, split.pieces);
        // a face the union leaves alone is itself
        assert_eq!(kept_all(&done.changes, a.faces.top), [a.faces.top]);
    }
}
