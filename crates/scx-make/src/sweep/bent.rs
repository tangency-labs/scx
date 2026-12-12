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
//! arcs, each such bend next to no other such bend, joined smoothly (no corner) to the
//! pieces either side it has; else the walls refuse the bend as before. A bend at an end of
//! the path has no stretch there: what is left of both sides' caps there is the sweep's cap
//! ([`SweepFaces::start`], [`SweepFaces::end`]). A lone bend (PF3238) is its two sides alone;
//! turned at most half way they meet only along the axis, so the result is two solids
//! touching there (the swept point set), each with its own caps, all named. A profile
//! segment the axis cuts names both its walls ([`Wall::Split`], the side nearer the path
//! first) where both are faces of the result; a segment lying on the axis sweeps nothing
//! ([`Wall::OnAxis`]); one whose faces all lie inside the stretches is [`Wall::Buried`]
//! (the side past the axis usually is: it sweeps round inside both legs).
//!
//! Exact for lines, arcs, circles, ellipse and hyperbola arcs (the planar Boolean's exact
//! atoms); a cubic or a Bezier is cut as chords and put back exact, the sweep's basis then
//! the Boolean's [`CHORDED`](scx_planar::CHORDED) (owing `ChordArrangement`). Each side's
//! walls are surfaces of revolution; a run of segments the sweep joins (PF2617) revolves as
//! one wall on each side of the cut, its parts there found by the cut's sources.

use core::f64::consts::SQRT_2;

use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_num::cert::Basis;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::tol::zone_for_size;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{LoopId, Region, RegionBooleanError, RegionOp, Segment, Which};

use super::cornered::{Part, unite};
use super::ends::turned;
use super::walls::{SweepFaces, reach};
use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::one_curve_kinds;
use crate::frames::{Path, Piece, Station, Stop, frames};
use crate::revolve::{RevolveOptions, Turn, Wall, revolve_joined};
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
    // a bend at an end of the path has no stretch on that side: its sides' caps are the
    // sweep's (PF3238, a lone bend both)
    Ok(bends.iter().enumerate().all(|(i, b)| {
        b.is_none()
            || ((i == 0
                || (bends.get(i - 1).is_some_and(Option::is_none)
                    && pieces.get(i).is_some_and(|(_, c)| !c)))
                && (i + 1 == n
                    || (bends.get(i + 1).is_some_and(Option::is_none)
                        && pieces.get(i + 1).is_some_and(|(_, c)| !c))))
    }))
}

/// The two sides of a bend revolved: each part's body and its walls for the bend's piece,
/// [`Wall::OnAxis`] where that side has none of a segment.
fn sides(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    bend: &Bend,
    basis: &mut Option<Basis>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Part>, MakeError> {
    let res = cx.doc.resolution();
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let last = bend.piece + 1 == joints.len();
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
    // a line, an arc or a circle turned in closed form; any other curve (an ellipse arc, a
    // cubic, a conic, a Bezier: PF2617, the runs it joins) as the rigid map's image, its
    // controls moved and weights kept (`skin::mapped`), exactly
    let rigid = Affine::from_axes(
        Vec3::new(rot.0, rot.1, 0.0),
        Vec3::new(-rot.1, rot.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(shift.0, shift.1, 0.0),
    );
    let moved = |segs: &[Segment]| -> Result<Vec<Segment>, MakeError> {
        segs.iter()
            .map(|g| {
                let one = core::slice::from_ref(g);
                if g.is_general() {
                    super::skin::mapped(one, &rigid).ok()
                } else {
                    turned(one, rot, shift)
                }
                .and_then(|mut v| v.pop())
                .ok_or_else(tight)
            })
            .collect()
    };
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
        let near = sign < 0.0;
        let corners = if near {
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
            let Some(src) = piece.sources else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            // a cubic or a Bezier was cut as chords and put back exact: the side owes the
            // arrangement's proof (`scx_planar::CHORDED`), recorded on the sweep
            if piece.basis.is_some() {
                *basis = piece.basis;
            }
            let piece_joins = side_joins(profile, joins, &piece.region, &src);
            let made = revolve_joined(
                &piece.region,
                &piece_joins,
                &frame,
                Turn::Partial {
                    from: 0.0,
                    to: turn,
                },
                RevolveOptions::default(),
                cx,
            )?;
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
                // at an end of the path both sides' caps there are the sweep's: the unions keep
                // what is left of each (none where a stretch buries it, one face where the two
                // merge across the axis, one each round a lone bend turned at most half way,
                // whose sides meet only along the axis: PF3238)
                start: if bend.piece == 0 {
                    made.faces.start.into_iter().collect()
                } else {
                    Vec::new()
                },
                end: if last {
                    made.faces.end.into_iter().collect()
                } else {
                    Vec::new()
                },
                loose: vec![(bend.piece, walls)],
                at_corners: Vec::new(),
            });
        }
    }
    Ok(out)
}

/// The runs `joins` asks for (as given to the profile's [`Region::new`]) carried onto one
/// side `region` of the cut, by its segments' `sources` (PF2617), as given to the side's
/// [`Region::new`]: side segment `j` goes on the curve of the side segment before it where each
/// is the whole or a cut part of exactly one profile segment, of one loop, the two coming one
/// after the other there (the side runs each loop as the profile stores it, so the other way
/// round from the given order where the profile turned the loop) and their joint asked, both
/// free-form of one degree ([`one_curve_kinds`], the sweep's rule). A run the axis cuts keeps
/// its parts on each side; nothing joins across the axis, where the side's loop runs along
/// the cut.
fn side_joins(
    profile: &Region,
    joins: &[Vec<bool>],
    region: &Region,
    sources: &scx_planar::Sources,
) -> Vec<Vec<bool>> {
    if !joins.iter().flatten().any(|&j| j) {
        return Vec::new();
    }
    // each profile loop's segment count and whether the profile turned it
    let loops: Vec<(usize, bool)> = crate::extrude::loops_of(profile)
        .map(|(l, turned, _)| (l.segments().len(), turned))
        .collect();
    let one = |from: &[scx_planar::SegmentSource]| -> Option<(usize, usize)> {
        let mut it = from.iter().filter(|s| s.operand == Which::A);
        let s = it.next()?;
        if it.next().is_some() {
            return None;
        }
        let at = match s.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(h) => h + 1,
        };
        Some((at, s.segment))
    };
    let asked = |at: usize, k: usize| joins.get(at).and_then(|l| l.get(k)).copied() == Some(true);
    let srcs = core::iter::once(&sources.outer).chain(sources.holes.iter());
    crate::extrude::loops_of(region)
        .zip(srcs)
        .map(|((lp, side_turned, _), src)| {
            let segs = lp.segments();
            let n = segs.len();
            let stored: Vec<bool> = (0..n)
                .map(|j| {
                    let b = (j + n - 1) % n.max(1);
                    let (Some(here), Some(before)) = (src.get(j), src.get(b)) else {
                        return false;
                    };
                    let (Some((at, k)), Some((at_b, kb))) = (one(here), one(before)) else {
                        return false;
                    };
                    let Some(&(m, turned)) = loops.get(at) else {
                        return false;
                    };
                    // the joint between given segments `kb` and `k`, at the start of the
                    // later one in the given order
                    let joint = if turned {
                        (kb == (k + 1) % m.max(1)).then_some(kb)
                    } else {
                        (k == (kb + 1) % m.max(1)).then_some(k)
                    };
                    n > 1
                        && m > 1
                        && at == at_b
                        && joint.is_some_and(|g| asked(at, g))
                        && segs
                            .get(b)
                            .zip(segs.get(j))
                            .is_some_and(|(s, t)| one_curve_kinds(s, t))
                })
                .collect();
            // the side's stored order back to the order its region was given the loop
            (0..n)
                .map(|g| {
                    let k = if side_turned { (n - g) % n.max(1) } else { g };
                    stored.get(k).copied().unwrap_or(false)
                })
                .collect()
        })
        .collect()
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
    joins: &[Vec<bool>],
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
    let mut basis = None;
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
            let made = super::ends::plain(profile, joins, &pose, &sub, cx)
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
                start: if i == 0 { made.faces.start } else { Vec::new() },
                end: if j == n { made.faces.end } else { Vec::new() },
                loose: Vec::new(),
                at_corners: Vec::new(),
            });
        }
        if let Some(Some(bend)) = bends.get(j) {
            let parts = sides(profile, joins, plane, path, bend, &mut basis, cx)?;
            // the stretch before the bend, none for a bend that starts the path
            let mut acc = if j > i { groups.pop() } else { None };
            for p in parts {
                acc = Some(match acc {
                    Some(a) => unite(a, p, cx)?,
                    None => p,
                });
            }
            let Some(acc) = acc else {
                return Err(MakeError::Defect(Defect::Interval));
            };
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
            basis,
        },
    })
}

#[cfg(test)]
mod tests {
    //! The runs carried onto the cut's sides ([`side_joins`], PF2617): a cubic split in three
    //! spans of one curve and closed by a line, cut by the line `x = 15` through its middle
    //! span.

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The cut's pieces of `profile` on the side `x < 15` (`near`) or `x > 15`.
    fn cut(profile: &Region, near: bool) -> Vec<scx_planar::RegionPiece> {
        let res = Document::default().resolution();
        let (a, b) = if near { (-100.0, 15.0) } else { (15.0, 100.0) };
        let half = Region::new(
            vec![
                Segment::line(p(a, -100.0), p(b, -100.0)),
                Segment::line(p(b, -100.0), p(b, 100.0)),
                Segment::line(p(b, 100.0), p(a, 100.0)),
                Segment::line(p(a, 100.0), p(a, -100.0)),
            ],
            Vec::new(),
            res,
        )
        .unwrap();
        scx_planar::boolean_with_sources(
            &[profile],
            &[&half],
            RegionOp::Intersect,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    #[test]
    fn a_run_cut_by_the_axis_joins_its_parts_on_each_side() {
        // the cubic (0, 0), (8, 12), (22, 12), (30, 0) split at t = 1/3 and t = 2/3: the
        // middle span runs from x = 9.56 to x = 20.44, the cut at 15 inside it
        let at = |t: f64| {
            let u = 1.0 - t;
            p(
                3.0 * u * u * t * 8.0 + 3.0 * u * t * t * 22.0 + t * t * t * 30.0,
                3.0 * u * u * t * 12.0 + 3.0 * u * t * t * 12.0,
            )
        };
        let whole = [p(0.0, 0.0), p(8.0, 12.0), p(22.0, 12.0), p(30.0, 0.0)];
        // de Casteljau control points of the spans [0, 1/3], [1/3, 2/3], [2/3, 1]
        let span = |t0: f64, t1: f64| {
            let d = |t: f64| {
                let u = 1.0 - t;
                let c = whole;
                let dx = 3.0 * u * u * (c[1].x - c[0].x)
                    + 6.0 * u * t * (c[2].x - c[1].x)
                    + 3.0 * t * t * (c[3].x - c[2].x);
                let dy = 3.0 * u * u * (c[1].y - c[0].y)
                    + 6.0 * u * t * (c[2].y - c[1].y)
                    + 3.0 * t * t * (c[3].y - c[2].y);
                (dx, dy)
            };
            let h = (t1 - t0) / 3.0;
            let (a, b) = (at(t0), at(t1));
            let (da, db) = (d(t0), d(t1));
            Segment::cubic(
                a,
                p(a.x + h * da.0, a.y + h * da.1),
                p(b.x - h * db.0, b.y - h * db.1),
                b,
            )
        };
        let profile = Region::new(
            vec![
                span(0.0, 1.0 / 3.0),
                span(1.0 / 3.0, 2.0 / 3.0),
                span(2.0 / 3.0, 1.0),
                Segment::line(whole[3], whole[0]),
            ],
            Vec::new(),
            Document::default().resolution(),
        )
        .unwrap();
        let joins = vec![vec![false, true, true, false]];
        for near in [true, false] {
            let pieces = cut(&profile, near);
            assert_eq!(pieces.len(), 1);
            let piece = &pieces[0];
            let src = piece.sources.as_ref().unwrap();
            let got = side_joins(&profile, &joins, &piece.region, src);
            // each side: two cubic parts of the run (joined), the line's part, the cut line
            let segs = piece.region.outer().segments();
            assert_eq!(segs.len(), 4, "{segs:?}");
            let cubics: Vec<usize> = (0..4)
                .filter(|&j| matches!(segs[j], Segment::Cubic { .. }))
                .collect();
            assert_eq!(cubics.len(), 2, "{segs:?}");
            let n = segs.len();
            for j in 0..n {
                let after_cubic = cubics.contains(&j) && cubics.contains(&((j + n - 1) % n));
                assert_eq!(got[0][j], after_cubic, "near {near}: {got:?} {segs:?}");
            }
            // no joins asked: none
            assert!(side_joins(&profile, &[], &piece.region, src).is_empty());
            // the joint at the middle span's start not asked: the near side has no run
            let part = side_joins(
                &profile,
                &[vec![false, false, true, false]],
                &piece.region,
                src,
            );
            assert_eq!(part[0].contains(&true), !near, "{part:?}");
        }
    }
}
