// Written for solidcorex. Apache-2.0.
//! A plain sweep whose profile reaches past the centre of an arc piece (SolidCraft's
//! `smlib_sweeps::swept_run` with `bends_reached` and `halves_across`; kernel-crate audit
//! KC-1).
//!
//! The walls turn the profile about an arc piece's axis and refuse a profile that crosses
//! it ([`Refusal::TightArc`]): turned whole, the part past the axis would sweep back
//! through the rest. Such a bend is swept apart instead: the profile, where the path brings
//! it to the bend, is cut along the axis, and each side is revolved about the axis on its
//! own ([`revolve`]: the side on the path's side and the side past the axis, which wraps
//! round the axis the other way). The stretches between such bends sweep as before
//! ([`super::ends::plain`]). Each stretch joins the sides of the bend after it, the side
//! nearer the path first (the sides meet each other only along the axis, the stretch face
//! to face), then the stretches join neighbours first ([`super::cornered::unite`]).
//!
//! Taken only where it is decided whole up front ([`takes`]): an open path of lines and
//! arcs, each such bend between two pieces that are not such bends, joined to both
//! smoothly (no corner either side); else the walls refuse the bend as before. A profile
//! segment the axis cuts names both its walls ([`Wall::Split`], the side nearer the path
//! first) where both are faces of the result; a segment lying on the axis sweeps nothing
//! ([`Wall::OnAxis`]); one whose faces all lie inside the stretches is [`Wall::Buried`]
//! (the side past the axis usually is: it sweeps round inside both legs).
//!
//! Exact: the cut is the planar Boolean's (lines, arcs and circles, exact atoms), each side's
//! walls are surfaces of revolution.

use core::f64::consts::SQRT_2;

use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_num::tol::zone_for_size;
use scx_num::vector2d::Point2;
use scx_planar::{LoopId, Region, RegionBooleanError, RegionOp, Segment, Which};

use super::cornered::{Part, unite};
use super::ends::turned;
use super::walls::{SweepFaces, reach};
use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{Path, Piece, Station, Stop, frames};
use crate::revolve::{Turn, Wall, revolve};
use scx_num::budget::Stopped;

/// The station at fraction `f` of `path`.
fn station(path: &Path, f: f64) -> Result<Station, MakeError> {
    frames(path, &[Stop::At(f)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .first()
        .copied()
        .ok_or(MakeError::Defect(Defect::Interval))
}

/// A reached bend: its piece, its axis seen from the profile there.
struct Bend {
    piece: usize,
    radius: f64,
    reach: f64,
}

/// For each piece of `path`, whether it is an arc whose axis the profile, carried there by
/// the sweep, reaches past by more than the walls' corner band (walls' `AxisReach` rule).
fn reached(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Vec<Option<Bend>>, MakeError> {
    let outer = profile.outer().segments();
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let mut out = Vec::new();
    for (i, (piece, f, _)) in path.joints().enumerate() {
        let Piece::Arc {
            centre,
            axis,
            start,
            ..
        } = *piece
        else {
            out.push(None);
            continue;
        };
        let st = station(path, f)?;
        let (ex, ey) = (st.turn.apply(x), st.turn.apply(y));
        let a = axis.as_vec();
        let d = start - centre;
        let radial = d - a * a.dot(d);
        let radius = radial.length();
        let Some(u) = radial.normalized() else {
            out.push(None);
            continue;
        };
        let u = u.as_vec() * -1.0;
        let inward = reach(outer, (u.dot(ex), u.dot(ey)), zone);
        let near = zone.max(zone_for_size(radius).mm() * SQRT_2);
        out.push((radius - inward < -near).then_some(Bend {
            piece: i,
            radius,
            reach: inward,
        }));
    }
    Ok(out)
}

/// Whether the plain sweep of `profile` along `path` takes this route (module docs).
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn takes(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    closed: bool,
) -> Result<bool, MakeError> {
    let pieces: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    if closed || pieces.iter().any(|(p, _)| matches!(p, Piece::Helix { .. })) {
        return Ok(false);
    }
    let bends = reached(profile, plane, path, zone)?;
    if bends.iter().all(Option::is_none) {
        return Ok(false);
    }
    let n = pieces.len();
    Ok(bends.iter().enumerate().all(|(i, b)| {
        b.is_none()
            || (i > 0
                && i + 1 < n
                && bends.get(i - 1).is_some_and(Option::is_none)
                && bends.get(i + 1).is_some_and(Option::is_none)
                && pieces.get(i).is_some_and(|(_, c)| !c)
                && pieces.get(i + 1).is_some_and(|(_, c)| !c))
    }))
}

/// The two sides of a bend revolved: each part's body and its walls for the bend's piece,
/// [`Wall::OnAxis`] where that side has none of a segment.
fn sides(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    bend: &Bend,
    cx: &mut Cx<'_>,
) -> Result<Vec<Part>, MakeError> {
    let res = cx.doc.resolution();
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let Some(&(
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        },
        f,
    )) = joints.get(bend.piece)
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let (k, turn) = if angle < 0.0 {
        (axis.as_vec() * -1.0, -angle)
    } else {
        (axis.as_vec(), angle)
    };
    let tight = || {
        MakeError::Refused(Refusal::TightArc {
            piece: bend.piece,
            radius: bend.radius,
            reach: bend.reach,
        })
    };
    let st = station(path, f)?;
    let t = st.tangent.as_vec();
    // revolve about the frame's y axis, the bend's; z the path's tangent so the profile's
    // plane maps to the frame's by a turn, not a mirror
    let frame = Frame::new(centre, t, k.cross(t)).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (rx, ry) = (frame.x().as_vec(), frame.y().as_vec());
    if (ry - k).length() > 1e-9 {
        return Err(MakeError::Defect(Defect::PlaneFrame));
    }
    let ex = st.turn.apply(plane.x().as_vec());
    let rot = (ex.dot(rx), ex.dot(ry));
    let shift = ((st.at - centre).dot(rx), (st.at - centre).dot(ry));
    let moved = |segs: &[Segment]| turned(segs, rot, shift).ok_or_else(tight);
    let holes = profile
        .holes()
        .iter()
        .map(|h| moved(h.segments()))
        .collect::<Result<Vec<_>, _>>()?;
    let mapped = Region::new(moved(profile.outer().segments())?, holes, res)?;
    // the path lies at x = -radius: the near side is x < 0
    let size = core::iter::once(profile.outer())
        .chain(profile.holes())
        .flat_map(scx_planar::Loop::segments)
        .map(|g| {
            let (a, b) = (g.start(), g.point_at(0.5));
            a.x.abs().max(a.y.abs()).max(b.x.abs()).max(b.y.abs())
        })
        .fold(bend.radius, f64::max);
    let far = 4.0 * (size + bend.radius) + 1.0;
    let mut out = Vec::new();
    for sign in [-1.0, 1.0] {
        let corners = if sign < 0.0 {
            [(-far, -far), (0.0, -far), (0.0, far), (-far, far)]
        } else {
            [(0.0, -far), (far, -far), (far, far), (0.0, far)]
        };
        let half: Vec<Segment> = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
            .collect();
        let half = Region::new(half, Vec::new(), res)?;
        let mut budget = cx.budget();
        let cut = scx_planar::boolean_with_sources(
            &[&mapped],
            &[&half],
            RegionOp::Intersect,
            res,
            &mut budget,
            cx.stop,
        )
        .map_err(|e| match e {
            RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
            e => MakeError::Unsupported(Unsupported::BendCut(e)),
        })?;
        for piece in cut {
            let made = revolve(
                &piece.region,
                &frame,
                Turn::Partial {
                    from: 0.0,
                    to: turn,
                },
                cx,
            )?;
            let Some(src) = piece.sources else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            // the profile's walls, each segment's face on this side or none
            let mut walls: Vec<Vec<Option<Wall>>> = core::iter::once(profile.outer())
                .chain(profile.holes())
                .map(|l| vec![None; l.segments().len()])
                .collect();
            let loops = core::iter::once(&src.outer).chain(src.holes.iter());
            for (l, segs) in loops.enumerate() {
                for (j, from) in segs.iter().enumerate() {
                    let Some(w) = made.faces.walls.get(l).and_then(|w| w.get(j)).copied() else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    for s in from.iter().filter(|s| s.operand == Which::A) {
                        let at = match s.in_loop {
                            LoopId::Outer => 0,
                            LoopId::Hole(h) => h + 1,
                        };
                        let Some(slot) = walls.get_mut(at).and_then(|w| w.get_mut(s.segment))
                        else {
                            return Err(MakeError::Defect(Defect::Interval));
                        };
                        // a segment in two pieces on one side is not named by one wall
                        if slot.is_some() {
                            return Err(tight());
                        }
                        *slot = Some(w);
                    }
                }
            }
            out.push(Part {
                body: made.body,
                walls: Vec::new(),
                start: None,
                end: None,
                loose: vec![(bend.piece, walls)],
                at_corners: Vec::new(),
            });
        }
    }
    Ok(out)
}

/// The walls a bend's sides name, merged: a segment's faces on the sides that keep one, the
/// nearer side's first (two make a split); on the axis where neither has a face but one
/// lies on it; [`Wall::Buried`] where no side keeps a face; `None` past two faces.
fn merged(sides: &[Vec<Vec<Option<Wall>>>]) -> Option<Vec<Vec<Wall>>> {
    let first = sides.first()?;
    first
        .iter()
        .enumerate()
        .map(|(l, lp)| {
            (0..lp.len())
                .map(|k| {
                    let ws: Vec<Wall> = sides
                        .iter()
                        .filter_map(|s| s.get(l).and_then(|lp| lp.get(k)).copied().flatten())
                        .collect();
                    let mut faces: Vec<FaceId> = Vec::new();
                    for w in &ws {
                        match *w {
                            Wall::Face(f) => faces.push(f),
                            Wall::Split { before, after } => faces.extend([before, after]),
                            Wall::OnAxis | Wall::Buried => {}
                        }
                    }
                    faces.dedup();
                    match faces[..] {
                        [] if ws.contains(&Wall::OnAxis) => Some(Wall::OnAxis),
                        // every segment has a part on some side: none kept is buried
                        [] => Some(Wall::Buried),
                        [f] => Some(Wall::Face(f)),
                        [before, after] => Some(Wall::Split { before, after }),
                        _ => None,
                    }
                })
                .collect()
        })
        .collect()
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, a path [`takes`] takes.
///
/// # Errors
///
/// The stretches' plain sweep's, [`revolve`]'s for a side, [`Unsupported::BendCut`] where
/// the cut is not decided, [`Refusal::TightArc`] where a side holds a segment in two
/// pieces, [`Unsupported::CornerJoin`] where a union fails, [`Unsupported::CornerWallLost`]
/// where a wall has no face left, or a [`Defect`].
pub(super) fn plain(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let bends = reached(profile, plane, path, zone)?;
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let n = joints.len();
    let (x, z) = (plane.x().as_vec(), plane.z().as_vec());
    let mut groups: Vec<Part> = Vec::new();
    let mut i = 0;
    while i < n {
        let j = i + bends.iter().skip(i).take_while(|b| b.is_none()).count();
        if j > i {
            let pieces: Vec<Piece> = joints
                .get(i..j)
                .unwrap_or_default()
                .iter()
                .map(|(p, _)| *p)
                .collect();
            let sub = path.alike(&pieces, res)?;
            let f = joints.get(i).map_or(0.0, |(_, f)| *f);
            let st = station(path, f)?;
            let pose = if i == 0 {
                *plane
            } else {
                Frame::new(st.at, st.turn.apply(z), st.turn.apply(x))
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            };
            let made = super::ends::plain(profile, &[], &pose, &sub, cx)
                .map_err(|e| super::walls::renamed(e, |k| k + i))?;
            groups.push(Part {
                body: made.body,
                walls: made
                    .faces
                    .walls
                    .into_iter()
                    .enumerate()
                    .map(|(k, w)| (k + i, w))
                    .collect(),
                start: if i == 0 { made.faces.start } else { None },
                end: if j == n { made.faces.end } else { None },
                loose: Vec::new(),
                at_corners: Vec::new(),
            });
        }
        if let Some(Some(bend)) = bends.get(j) {
            let parts = sides(profile, plane, path, bend, cx)?;
            let Some(mut acc) = groups.pop() else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            for p in parts {
                acc = unite(acc, p, cx)?;
            }
            groups.push(acc);
        }
        i = j + 1;
    }
    while groups.len() > 1 {
        let mut next = Vec::with_capacity(groups.len().div_ceil(2));
        let mut it = groups.into_iter();
        while let Some(a) = it.next() {
            match it.next() {
                Some(b) => next.push(unite(a, b, cx)?),
                None => next.push(a),
            }
        }
        groups = next;
    }
    let Some(whole) = groups.pop() else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let mut walls: Vec<Option<Vec<Vec<Wall>>>> = vec![None; n];
    let lost = |piece| MakeError::Unsupported(Unsupported::CornerWallLost { piece });
    for (i, w) in whole.walls {
        if let Some(slot) = walls.get_mut(i) {
            *slot = Some(w);
        }
    }
    for b in bends.iter().flatten() {
        let sides: Vec<Vec<Vec<Option<Wall>>>> = whole
            .loose
            .iter()
            .filter(|(i, _)| *i == b.piece)
            .map(|(_, w)| w.clone())
            .collect();
        let w = merged(&sides).ok_or_else(|| lost(b.piece))?;
        if let Some(slot) = walls.get_mut(b.piece) {
            *slot = Some(w);
        }
    }
    let walls = walls
        .into_iter()
        .enumerate()
        .map(|(piece, w)| w.ok_or_else(|| lost(piece)))
        .collect::<Result<Vec<_>, MakeError>>()?;
    Ok(Made {
        body: whole.body,
        faces: SweepFaces {
            start: whole.start,
            end: whole.end,
            walls,
            corners: Vec::new(),
            basis: None,
        },
    })
}
