// Written for solidcorex. Apache-2.0.
//! Faces that are the outside of their loops, on a surface closed all round (rows PF7477; the
//! pin's `complete_sphere_outside`, `complete_revolved_outside`, `patch_beside`, `runs_right`,
//! `wall_areas` and `beyond`, `assembly/seams.rs`, #15046, #25090, #34324).
//!
//! A sphere, or a revolution closed at both poles, whose file writes no seam bounds its face by
//! the rims of its holes alone. Which side of a rim the face is, the rim says by the way it runs
//! and by nothing else, and a file may have that wrong. So the face is taken as the outside of
//! its rims only where what they say is proved right by another statement of the file:
//!
//! - **A face of a run on one sphere**, by the areas of the run
//!   ([`Assembler::settle_sphere_runs`]).
//! - **One rim**, by a face beside it ([`Assembler::patch_beside`]): one on the same sphere
//!   facing the same way, or one on a surface open one way at least, a plane, a cylinder, a cone
//!   or a spline, whose own loops are proved to run the right way round and which runs the rim
//!   against the face, as two faces of a closed shell run an edge they share.
//! - **Two rims or more** on a sphere, by each other: the face reaches them all, so each must
//!   have the others on its left ([`Assembler::has_on_left`]).
//!
//! Where a face beside the one rim is right itself and runs it the same way as this face, the
//! file contradicts itself and the rim is what is wrong: it is turned, and that is noted
//! ([`Assembler::rim_said`], [`Note::TurnedFace`]), before any face is completed. A rim nothing
//! settles stays as read.
//!
//! Everything is decided on the Bezier pieces of the edges' NURBS forms ([`sweep`]): enclosures,
//! no samples, and never by which reading gives a valid body. The one exception is which of a
//! wall's two rims lies above the other where the wall has no axis: their pcurves say it, which may
//! be read at samples, and only where the curves are proved to be apart
//! ([`Assembler::turn_band_rims`]).
//!
//! [`Note::TurnedFace`]: crate::import::Note::TurnedFace

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::UnitVec3;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Sphere, Surface};

use super::about::{Blocked, Perpendicular, Piece, Sweep, sweep};
use super::beside::{Seen, has_seam};
use super::borne::Doubt;
use super::spline_outside::ball_like;
use super::{Lifted, TURN, Work, meridian, poles, revolution};
use crate::ShellRole;
use crate::assemble::{Assembler, Result, reversed};
use crate::import::Note;

/// The equal parts an edge's interval is read in, whose pieces' hulls lie close to its curve
/// (the pin's `SAMPLES`).
pub(super) const PARTS: u32 = 16;

/// A sphere face's rims tried for the one its sphere's upper pole is put in (the pin's
/// `MAX_SEATS`).
const MAX_SEATS: usize = 12;

/// The `v` of a sphere's equator, midway between its poles at 0 and 1.
pub(super) const EQUATOR: f64 = 0.5;

/// How a sphere face that is the outside of its loops gets its seam.
pub(super) enum Outside {
    /// On its sphere turned about its centre, one loop then winding round the upper pole.
    Seated(Surface),
    /// On its sphere as it is, both its poles on the face: along the meridian at this `u`, clear
    /// of the loops.
    Meridian(f64),
}

/// What the faces beside the one rim of a face say of it ([`Assembler::rim_said`]).
#[derive(Default)]
pub(super) struct RimSaid {
    /// Whether it is written the wrong way round.
    pub(super) wrong: Option<bool>,
    /// The face beside it that says so.
    pub(super) by: Option<usize>,
    /// What that rests on though the file contradicts it.
    pub(super) doubts: Vec<Doubt>,
    /// The face beside it with which the file contradicts itself, with nothing to settle it.
    pub(super) refused: Option<usize>,
}

/// The area a loop, or two loops that wind round the axis together, encloses, and the most that
/// is off by.
struct Enclosed {
    loops: Vec<usize>,
    area: f64,
    error: f64,
}

/// The loop that certainly encloses the most (the pin's `largest_loop`).
fn largest(areas: &[Enclosed]) -> Option<usize> {
    let (best, most) = areas
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.area.abs().total_cmp(&b.1.area.abs()))?;
    areas
        .iter()
        .enumerate()
        .all(|(i, a)| i == best || most.area.abs() - most.error > a.area.abs() + a.error)
        .then_some(best)
}

/// The way `surface`'s natural normal points from its axis (`about`'s): 1 away from it, -1
/// towards it, read at the middle of its `v`. For a cylinder, a cone, a sphere and a revolution
/// whose generator's height runs one way, that is so all over it.
pub(super) fn outward(surface: &Surface, about: &Perpendicular, v: f64) -> Option<f64> {
    let uv = Point2 { x: 0.0, y: v };
    let normal = surface
        .normal(uv, [Approach::Above, Approach::Above])?
        .as_vec();
    let along = about.radial(surface.point(uv)).dot(normal);
    (along != 0.0).then(|| along.signum())
}

impl Assembler<'_> {
    /// How face `fi` on sphere `surface` is completed when it is the outside of its loops `nat`
    /// (about the natural normal, none winding round the axis; `lifted` each one's pcurves), the
    /// sphere less what they enclose; `None` to leave it as read (module docs). A ball written
    /// as two faces sharing one loop, a cap and the rest round it, has the rest so, and read as
    /// the cap turned over it comes in with both faces on the cap.
    ///
    /// The sphere is turned about its centre (the same surface) to put its upper pole inside one
    /// loop's patch, towards the loop's mean point, and its x axis through the loop's first
    /// vertex. The loop must then run once round the axis clockwise: the face holds the lower
    /// pole, or one other loop runs round that, and the seam pass joins them. The loop taken is
    /// the first that leaves that seam an angle clear of the others. Where none does (a C-shaped
    /// loop's mean point may lie outside its patch), the axis stays where both its poles are on
    /// the face, which then gets a whole meridian as its outer bound.
    pub(super) fn sphere_outside(
        &mut self,
        surface: &Surface,
        fi: usize,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Result<Option<Outside>> {
        let Surface::Sphere(sphere) = surface else {
            return Ok(None);
        };
        let centre = sphere.frame().origin();
        let own = Perpendicular::from_frame(sphere.frame(), TURN);
        let Some(out) = outward(surface, &own, EQUATOR) else {
            return Ok(None);
        };
        let rims: Vec<Vec<(EdgeId, Sense)>> = if out > 0.0 {
            nat.to_vec()
        } else {
            nat.iter().map(|l| reversed(l)).collect()
        };
        // A loop that runs anticlockwise about the outward normal is the face's outer bound: the
        // face is inside it and needs no other (the pin's test of its patches' areas). A loop
        // through a pole has no area about this axis, and is left to the proof.
        let bounded = rims.iter().any(|l| {
            self.sweep(&own, l)
                .is_some_and(|s| s.turns == 0 && s.area > s.error)
        });
        if bounded {
            return Ok(None);
        }
        let proved = if self.neighbours.settled(fi) {
            true
        } else if rims.len() == 1 {
            let mine = self.faces.get(fi).and_then(|f| f.loops.first());
            match mine {
                Some(mine) => self.patch_beside(fi, mine, work)?,
                None => false,
            }
        } else {
            rims.iter()
                .zip(rims.iter().cycle().skip(1))
                .all(|(l, other)| self.has_on_left(l, other, centre) == Some(true))
        };
        if !proved {
            return Ok(None);
        }
        let sweeps = |about: &Perpendicular| -> Option<Vec<Sweep>> {
            rims.iter().map(|l| self.sweep(about, l)).collect()
        };
        for (li, lift) in lifted.iter().enumerate().take(MAX_SEATS) {
            let Some(frame) = self.seat(centre, lift) else {
                continue;
            };
            let Some(swept) = sweeps(&Perpendicular::from_frame(&frame, TURN)) else {
                continue;
            };
            let mut opposite = li;
            let settled = swept.iter().enumerate().all(|(k, s)| match s.turns {
                -1 => k == li,
                0 => k != li,
                1 if k != li && opposite == li => {
                    opposite = k;
                    true
                }
                _ => false,
            });
            if !settled {
                continue;
            }
            let Some(seated) = turned_to(sphere, frame.z().as_vec(), frame.x().as_vec()) else {
                continue;
            };
            let room = rims.len() == 1
                || self
                    .hull(&seated, nat, &[], [li, opposite])
                    .is_some_and(|(_, blocked)| blocked.widest_clear().is_some());
            if room {
                return Ok(Some(Outside::Seated(seated)));
            }
        }
        Ok(self.outside_meridian(surface, nat).map(Outside::Meridian))
    }

    /// The `u` of a meridian of sphere `surface` clear of the loops `nat` (about the natural
    /// normal) of a face that is the outside of them all: where each goes round neither pole and
    /// runs clockwise about the outward normal, so that both poles are on the face.
    pub(super) fn outside_meridian(
        &self,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
    ) -> Option<f64> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        let own = Perpendicular::from_frame(sphere.frame(), TURN);
        let out = outward(surface, &own, EQUATOR)?;
        let hole = |l: &Vec<(EdgeId, Sense)>| {
            let swept = if out > 0.0 {
                self.sweep(&own, l)
            } else {
                self.sweep(&own, &reversed(l))
            };
            swept.is_some_and(|s| s.turns == 0 && s.area < -s.error)
        };
        if !nat.iter().all(hole) {
            return None;
        }
        self.clear_meridian(surface, nat, &[])
    }

    /// Sphere `surface` turned about its centre to have a pole at each of `points`, where a face
    /// that is all of it is bounded by them alone (one point, or two opposite each other): they
    /// may lie anywhere on it (ISO 10303-42 5.5.14 and 5.5.21), and its seam runs from pole to
    /// pole. `None` where no turn does, or another surface.
    pub(super) fn seated_at(&self, surface: &Surface, points: &[VertexId]) -> Option<Surface> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        let frame = sphere.frame();
        let up = self.point_of(*points.first()?)? - frame.origin();
        let [x, y] = [frame.x(), frame.y()].map(UnitVec3::as_vec);
        let across = if x.dot(up).abs() <= y.dot(up).abs() {
            x
        } else {
            y
        };
        let seated = turned_to(sphere, up, across)?;
        self.at_poles(points, &poles(&seated)).then_some(seated)
    }

    /// [`Sweep::ends_held`] of loop `l` about the axis through `centre` along `axis`. `None` too
    /// where the loop comes too near the axis.
    pub(super) fn ends_held(
        &self,
        l: &[(EdgeId, Sense)],
        centre: Point3,
        axis: Vec3,
    ) -> Option<[bool; 2]> {
        self.sweep(&about_axis(centre, axis)?, l)?.ends_held()
    }

    /// The frame about `centre` whose `z` points to the mean point of the loop `lift` and whose
    /// `x` to its first vertex; `None` for a loop with no such side (a great circle's mean is
    /// the centre) or whose first vertex is on that axis.
    fn seat(&self, centre: Point3, lift: &Lifted) -> Option<Frame> {
        let mut sum = Vec3::default();
        let mut n = 0.0;
        for u in &lift.uses {
            let curve = &self.edge_in(u.edge)?.curve;
            // The last sample is the next use's first: counted once, a whole circle's mean is
            // its centre.
            let own = u.ts.len().saturating_sub(1);
            for &t in u.ts.iter().take(own) {
                sum += curve.point(t) - centre;
                n += 1.0;
            }
        }
        let up = sum * (1.0 / n);
        if up.length().is_nan() || up.length() <= self.allowance() {
            return None;
        }
        Frame::new(
            centre,
            up,
            self.point_of(lift.uses.first()?.start)? - centre,
        )
    }

    /// Whether loop `l` has `other` on its left, both loops of one face on the sphere about
    /// `centre` about its outward normal: the face, which reaches `other` without crossing `l`,
    /// is on that side of it too ([`Self::left_of`]). `None` where that is not proved.
    pub(super) fn has_on_left(
        &self,
        l: &[(EdgeId, Sense)],
        other: &[(EdgeId, Sense)],
        centre: Point3,
    ) -> Option<bool> {
        other
            .first()
            .and_then(|&(e, _)| self.left_of(l, e, centre))
            .or_else(|| self.left_across(l, other, centre))
    }

    /// [`Self::left_of`] for a loop `other` across the sphere from `l`: two flats of one depth
    /// have rims whose points are opposite each other, so every axis through a point of one
    /// meets the other. About the axis towards the middle of `other`, where all of `l` lies lower
    /// than all of `other`, the sphere above `l` holds `other` and that end of the axis: both are
    /// on one side of `l`.
    fn left_across(
        &self,
        l: &[(EdgeId, Sense)],
        other: &[(EdgeId, Sense)],
        centre: Point3,
    ) -> Option<bool> {
        let mut to = Vec3::default();
        for &(e, _) in other {
            let x = self.edge_in(e)?;
            for share in [0.0, 0.25, 0.5, 0.75] {
                to += x
                    .curve
                    .point(x.interval.min() + x.interval.length() * share)
                    - centre;
            }
        }
        let about = about_axis(centre, to)?;
        let heights = |l| -> Option<[f64; 2]> {
            let pieces = self.fine_pieces(&about, l)?;
            Some(
                pieces
                    .iter()
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                        [lo.min(p.heights[0]), hi.max(p.heights[1])]
                    }),
            )
        };
        let apart = heights(l)?[1] + self.allowance() < heights(other)?[0] - self.allowance();
        let [there, _] = self.sweep(&about, l).filter(|_| apart)?.ends_held()?;
        Some(there)
    }

    /// Whether loop `l`, on the sphere about `centre` about its outward normal, has edge `e` on
    /// its left. Decided about the axis through a point of `e`, the first of three that tells: a
    /// loop that runs round it anticlockwise has the point on its left, and one that does not go
    /// round it has both ends of the axis on one side, on its left where it runs clockwise.
    pub(super) fn left_of(&self, l: &[(EdgeId, Sense)], e: EdgeId, centre: Point3) -> Option<bool> {
        let edge = self.edge_in(e)?;
        let (lo, length) = (edge.interval.min(), edge.interval.length());
        let left = |share: f64| {
            let to = edge.curve.point(lo + length * share) - centre;
            self.ends_held(l, centre, to).map(|[there, _]| there)
        };
        [0.5, 0.25, 0.75].into_iter().find_map(left)
    }

    /// The `u` of the meridian that is the outer bound of face `fi`, on revolution `surface`
    /// closed at both poles (an ellipsoid), when it is the outside of its loops `nat` (about the
    /// natural normal): each goes round neither pole, runs clockwise, and has a face beside it
    /// that settles its way round. The way it runs is told from its area in the angle about the
    /// axis and the height along it, so only where the generator's height goes one way from pole
    /// to pole. The meridian is the first of the four quarter lines from the generator, where
    /// the turned generator is exact, that every loop is clear of. `None` leaves the face as
    /// read.
    pub(super) fn revolved_outside(
        &self,
        surface: &Surface,
        fi: usize,
        nat: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<Option<f64>> {
        let Some((about, outward)) = self.closed_revolution(surface) else {
            return Ok(None);
        };
        let Some(mine) = self.faces.get(fi).map(|f| &f.loops) else {
            return Ok(None);
        };
        if nat.is_empty() || nat.len() != mine.len() {
            return Ok(None);
        }
        for (l, written) in nat.iter().zip(mine) {
            let hole = self
                .sweep(&about, l)
                .is_some_and(|s| s.turns == 0 && outward * s.area < -s.error);
            if !hole || !self.patch_beside(fi, written, work)? {
                return Ok(None);
            }
        }
        let Some(pieces) = nat
            .iter()
            .map(|l| self.fine_pieces(&about, l))
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let blocked = Blocked {
            arcs: pieces.iter().flatten().map(Piece::blocked).collect(),
        };
        Ok([0.0, 0.25, 0.5, 0.75]
            .into_iter()
            .find(|&u| blocked.clear(about.angle_at(u))))
    }

    /// A revolution closed at both poles whose generator's height goes one way between them:
    /// angles about its axis from its generator, and the way its natural normal points from the
    /// axis ([`outward`]).
    fn closed_revolution(&self, surface: &Surface) -> Option<(Perpendicular, f64)> {
        let r = revolution(surface)?;
        let [south, north] = poles(surface)[..] else {
            return None;
        };
        let (origin, axis) = (r.origin(), r.axis().as_vec());
        let (generator, over) = meridian(r, 0.0, south.v, north.v)?;
        let form = generator.nurbs_form(over).ok()?;
        if form
            .curve
            .weights()
            .is_some_and(|w| w.iter().any(|&w| w.is_nan() || w <= 0.0))
        {
            return None;
        }
        // The generator's height goes the way its control points' does, where that is one way.
        let points: Vec<Vec3> = form
            .curve
            .points()
            .iter()
            .map(|&p| Point3::from_array(p) - origin)
            .collect();
        let up = (north.point - south.point).dot(axis).signum();
        let mut top = f64::NEG_INFINITY;
        for p in &points {
            let h = up * p.dot(axis);
            if h.is_nan() || h < top - self.allowance() {
                return None;
            }
            top = top.max(h);
        }
        let off = points
            .iter()
            .map(|&p| p - axis * p.dot(axis))
            .max_by(|p, q| p.length().total_cmp(&q.length()))?;
        let about = Perpendicular::from_frame(&Frame::new(origin, axis, off)?, TURN);
        let outward = outward(surface, &about, 0.5 * (south.v + north.v))?;
        Some((about, outward))
    }

    /// Turns the one rim of face `fi` ([`Note::TurnedFace`]), which is then what the rim encloses,
    /// and returns whether it did: a face is turned once, whatever is read of it afterwards.
    pub(super) fn turn_rim(&mut self, fi: usize) -> bool {
        let Some(f) = self.faces.get_mut(fi) else {
            return false;
        };
        if !self.turned_rims.insert(fi) {
            return false;
        }
        for l in &mut f.loops {
            *l = reversed(l);
        }
        for g in &mut f.given {
            g.1 = g.1.reversed();
        }
        let face = f.entity;
        self.notes.push(Note::TurnedFace { face });
        true
    }

    /// Whether a face beside face `fi` says that its one rim is written the wrong way round, or
    /// `Some(false)` that it is right: that face's own loops are proved right
    /// ([`Self::runs_right`]), and it runs the rim the same way as this face, where two faces of a
    /// closed shell run it against each other. Not in a sheet, whose faces may face either way.
    /// `None` where nothing tells, or they say both.
    ///
    /// How the two lie to each other along the rim tells nothing. Where they are tangent and look
    /// opposite ways this face lies back along the other, but that is a knife edge and a body all
    /// the same: a post hollowed out by a half ball of its own radius, a cone with a ball in it that
    /// opens where the two touch, or the slot round a dome in a bore. Which of the two lies further
    /// out only tells the edge from the slot. So a face that runs its rim against the other has
    /// the sense the file gives it.
    ///
    /// Only a plane its edges lie in, a cylinder or a cone turns a rim ([`Self::may_turn`]). A plane
    /// a hair off, a spline and any other wall are asked where none of those tells, and only
    /// whether the rim is right: which of the two faces is written wrong where they disagree is a
    /// guess, for one turned over as a whole, sense and loops, is right in itself and still runs
    /// the rim the wrong way.
    ///
    /// On a sphere, or a spline closed at two poles, every rim is asked so, whichever way it runs and wherever the poles are: a rim
    /// round a pole has one on each side, and which of its sides holds none depends on the frame.
    /// On a revolution closed at both poles only a face that says it is the outside of its rim
    /// (which runs clockwise about the outward normal) is.
    ///
    /// One of those turned over as a whole is told by the others beside it
    /// ([`Self::weigh_beside`]), and then says the opposite. Where they leave that open, or two of
    /// them disagree about a rim that is one circle, nothing tells and the file is refused.
    ///
    /// Beside a sphere's face, a flat whose loops all disagree with its own plane's normal
    /// says that the rim is right, where no face that is right itself tells. One mistake in the
    /// file explains it either way, and it is the flat's: its loop, where the two run the rim the
    /// same way, or its sense, where they run it against each other. A rim written wrong would
    /// leave the flat right in itself, or in its other loops ([`Self::flat_the_other_way`]).
    ///
    /// Not a lune the flats beside it left open ([`Self::settle_lunes`]): a void's shell may face
    /// either way, so there a flat that is right in itself still names no side.
    pub(super) fn rim_said(&self, fi: usize, work: &mut Work<'_>) -> Result<RimSaid> {
        let Some(beside) = self.beside_one_rim(fi) else {
            return Ok(RimSaid::default());
        };
        let Some(f) = self.faces.get(fi) else {
            return Ok(RimSaid::default());
        };
        let rim: BTreeSet<EdgeId> = f.loops.iter().flatten().map(|&(e, _)| e).collect();
        let (turning, others): (Vec<_>, Vec<_>) = beside
            .iter()
            .filter_map(|(&gi, &against)| Some((gi, self.neighbours.face(gi)?, against)))
            .filter(|(_, g, _)| g.shell == f.shell)
            .partition(|(_, g, _)| self.may_turn(g));
        let mut out = RimSaid::default();
        // The faces that say the rim is right, that it is wrong, and the flats that say it is right
        // by contradicting themselves.
        let ([mut right, mut wrong], mut flat) = ([None; 2], None);
        for (gi, g, against) in turning {
            match self.runs_right(gi, &rim, work)? {
                Some(true) => {
                    let said = self.weigh_beside(fi, gi, against, work)?;
                    let Some(turned) = said.turned else {
                        out.refused = Some(gi);
                        return Ok(out);
                    };
                    if said.doubted {
                        out.doubts.push(Doubt {
                            beside: gi,
                            turned: Some(turned),
                        });
                    }
                    // Turned over as a whole itself, it says the opposite of what it seems to.
                    let says = if against == turned {
                        &mut wrong
                    } else {
                        &mut right
                    };
                    says.get_or_insert(gi);
                }
                Some(false) if self.flat_the_other_way(g, &rim, work)? => {
                    flat.get_or_insert((gi, g.loops.len() > 1));
                }
                _ => {}
            }
        }
        match (right, wrong) {
            // On a ball they may say both; a revolution's rim that one says is right stays.
            (Some(_), Some(gi)) if ball_like(&f.surface) => {
                out.refused = self.one_circle(f).then_some(gi);
                return Ok(out);
            }
            (Some(gi), _) => {
                (out.wrong, out.by) = (Some(false), Some(gi));
                return Ok(out);
            }
            (None, Some(gi)) => {
                (out.wrong, out.by) = (Some(true), Some(gi));
                return Ok(out);
            }
            (None, None) => {}
        }
        // The others can but say the same as such a flat.
        if let Some((gi, several)) = flat {
            // Its other loops may tell it from a rim that is wrong, or be wrong with it.
            if several {
                out.doubts.push(Doubt {
                    beside: gi,
                    turned: None,
                });
            }
            (out.wrong, out.by) = (Some(false), Some(gi));
            return Ok(out);
        }
        let mut right = None;
        for (gi, _, against) in others {
            match self.runs_right(gi, &rim, work)? {
                Some(true) if against => right = Some(gi),
                Some(true) => return Ok(out),
                _ => {}
            }
        }
        (out.wrong, out.by) = (right.map(|_| false), right);
        Ok(out)
    }

    /// Whether `g`, whose loops do not run the right way round, is a flat whose loops with an edge
    /// in `rim` all do about its plane's other normal.
    fn flat_the_other_way(
        &self,
        g: &Seen,
        rim: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        if !matches!(g.surface, Surface::Plane(_)) || g.loops.len() == 1 {
            return Ok(matches!(g.surface, Surface::Plane(_)));
        }
        work.charge(g.loops.iter().map(Vec::len).sum())?;
        let other: Vec<_> = if g.natural {
            g.loops.iter().map(|l| reversed(l)).collect()
        } else {
            g.loops.clone()
        };
        Ok(self.flat_runs_right(&g.surface, &other, rim, work)? == Some(true))
    }

    /// Whether what face `g` says of a rim can turn it ([`Self::rim_said`]).
    pub(super) fn may_turn(&self, g: &Seen) -> bool {
        match &g.surface {
            Surface::Cylinder(_) | Surface::Cone(_) => true,
            Surface::Plane(_) => self
                .draft
                .exact_loops(&g.surface, &g.loops, self.doc)
                .is_ok(),
            _ => false,
        }
    }

    /// The faces beside the one rim of face `fi` that are asked whether it is written the wrong
    /// way round ([`Self::rim_said`]), each with whether it runs the rim against the face;
    /// `None` where the face is not to be asked about.
    fn beside_one_rim(&self, fi: usize) -> Option<BTreeMap<usize, bool>> {
        let f = self.faces.get(fi)?;
        let [mine] = f.loops.as_slice() else {
            return None;
        };
        let surface = &f.surface;
        let sphere = ball_like(surface);
        if !(sphere || revolution(surface).is_some())
            || self.neighbours.settled(fi)
            || self.narrower_lune(f.entity)
            || has_seam(&f.loops)
            || !self.points_on_loops(f)
            || self.shells.get(f.shell)?.role == ShellRole::Sheet
        {
            return None;
        }
        let beside = self.neighbours.beside(fi, mine);
        if !sphere {
            // Only a face that runs the rim the same way can contradict it.
            if beside.values().all(|&against| against) {
                return None;
            }
            let (about, outward) = self.closed_revolution(surface)?;
            // About the natural normal the loop runs as written, or the other way.
            let natural = if f.natural { 1.0 } else { -1.0 };
            let s = self.sweep(&about, mine)?;
            if s.turns != 0 || natural * outward * s.area >= -s.error {
                return None;
            }
        }
        Some(beside)
    }

    /// Whether the face of `entity` was taken as the narrower of the two lunes of its loop.
    pub(super) fn narrower_lune(&self, entity: u64) -> bool {
        self.notes
            .iter()
            .any(|n| matches!(n, Note::NarrowerLune { face, .. } if *face == entity))
    }

    /// Whether the loops of face `gi` with an edge in `rim` run the right way round, the face on
    /// a surface open one way at least, whose loops tell on their own: a plane, a cylinder or a
    /// cone (the pin's `runs_right`), a wall between two rims proved apart
    /// ([`Assembler::turn_band_rims`]), or any other without a pole. The face's outer loop runs
    /// anticlockwise about the surface's natural normal, every other clockwise. `None` on another
    /// surface, or where the loops cannot be measured.
    pub(super) fn runs_right(
        &self,
        gi: usize,
        rim: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let Some(g) = self.neighbours.face(gi) else {
            return Ok(None);
        };
        if self.neighbours.band_right(gi, rim) {
            return Ok(Some(true));
        }
        work.charge(g.loops.iter().map(Vec::len).sum())?;
        let nat: Vec<Vec<(EdgeId, Sense)>> = if g.natural {
            g.loops.clone()
        } else {
            g.loops.iter().map(|l| reversed(l)).collect()
        };
        match &g.surface {
            Surface::Plane(_) => self.flat_runs_right(&g.surface, &nat, rim, work),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                Ok(self.wall_runs_right(&g.surface, &nat, rim))
            }
            // Closed neither way, a loop bounds a face one way only there too.
            Surface::Nurbs(n)
                if n.period(ParamAxis::U).is_none() && n.period(ParamAxis::V).is_none() =>
            {
                self.flat_runs_right(&g.surface, &nat, rim, work)
            }
            surface => self.band_runs_right(gi, surface, &nat, rim, work),
        }
    }

    /// [`Self::runs_right`] on any other surface that closes round one way: the wall of a bulging
    /// post. A loop that does not wind round it bounds a face one way only, and so does one that
    /// runs from rim to rim with the wall's own seam in it, where no pole lies beyond. Of two rims
    /// that wind, [`Assembler::turn_band_rims`] has told; a hole beside them is one of the first
    /// kind.
    fn band_runs_right(
        &self,
        gi: usize,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        rim: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let domain = surface.domain();
        let across = match [domain.u.period(), domain.v.period()] {
            [Some(_), None] => 1,
            [None, Some(_)] => 0,
            _ => return Ok(None),
        };
        if self.closes_across(surface, across) {
            return Ok(None);
        }
        if let Some(rims) = self.neighbours.band(gi) {
            for l in nat {
                let hole = !l.iter().any(|(e, _)| rims.contains(e));
                if hole && l.iter().any(|(e, _)| rim.contains(e)) {
                    match self.region(surface, core::slice::from_ref(l), work)? {
                        Some(false) => {}
                        said => return Ok(said.map(|_| false)),
                    }
                }
            }
            return Ok(Some(true));
        }
        if !poles(surface).is_empty() {
            return Ok(None);
        }
        for l in nat {
            if self
                .lift(l, surface, &[], work)
                .is_none_or(|x| x.turns != [0, 0])
            {
                return Ok(None);
            }
        }
        self.flat_runs_right(surface, nat, rim, work)
    }

    /// [`Self::runs_right`] on a plane or an open spline, by the certified signed area of the loops' exact
    /// pcurves ([`Self::region`]): the face as a whole bounds a region, and of the loops with
    /// an edge in `rim` one that alone runs clockwise is a hole in it, and one that runs
    /// anticlockwise must be the outer one, enclosing more than all the others.
    fn flat_runs_right(
        &self,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        rim: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let whole = self.region(surface, nat, work)?;
        if whole != Some(true) || nat.len() == 1 {
            return Ok(whole);
        }
        for (i, l) in nat.iter().enumerate() {
            if !l.iter().any(|(e, _)| rim.contains(e)) {
                continue;
            }
            match self.region(surface, core::slice::from_ref(l), work)? {
                Some(true) => {}
                Some(false) => continue,
                None => return Ok(None),
            }
            // The loop with every other one as a hole in it.
            let mut as_outer = vec![l.clone()];
            for (_, other) in nat.iter().enumerate().filter(|&(k, _)| k != i) {
                match self.region(surface, core::slice::from_ref(other), work)? {
                    Some(true) => as_outer.push(reversed(other)),
                    Some(false) => as_outer.push(other.clone()),
                    None => return Ok(None),
                }
            }
            match self.region(surface, &as_outer, work)? {
                Some(true) => {}
                said => return Ok(said),
            }
        }
        Ok(Some(true))
    }

    /// [`Self::runs_right`] on a cylinder or a cone, by the areas its loops enclose in its angle
    /// and height ([`Self::wall_areas`]): the one that certainly encloses the most is the outer.
    fn wall_runs_right(
        &self,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        rim: &BTreeSet<EdgeId>,
    ) -> Option<bool> {
        let areas = self.wall_areas(surface, nat)?;
        let outer = largest(&areas)?;
        let right = areas.iter().enumerate().all(|(i, a)| {
            let beside = a
                .loops
                .iter()
                .filter_map(|&k| nat.get(k))
                .flatten()
                .any(|(e, _)| rim.contains(e));
            !beside
                || if i == outer {
                    a.area > a.error
                } else {
                    a.area < -a.error
                }
        });
        Some(right)
    }

    /// The areas the loops `nat` of a face on a cylinder or a cone enclose in its angle and
    /// height, positive anticlockwise about its natural normal ([`Self::sweep`]). Loops that go
    /// round the axis enclose nothing on their own: the two rims of a band do together (a wall
    /// written with no seam line), and one rim with the cone's tip, which heights are taken
    /// from. A loop that is a seam alone encloses nothing. `None` where a loop cannot be
    /// followed, or the loops round the axis bound no such face.
    fn wall_areas(&self, surface: &Surface, nat: &[Vec<(EdgeId, Sense)>]) -> Option<Vec<Enclosed>> {
        let (frame, tip) = match surface {
            Surface::Cylinder(c) => (*c.frame(), None),
            Surface::Cone(c) => (*c.frame(), Some(poles(surface).first()?.point)),
            _ => return None,
        };
        let frame = Frame::new(
            tip.unwrap_or_else(|| frame.origin()),
            frame.z().as_vec(),
            frame.x().as_vec(),
        )?;
        let about = Perpendicular::from_frame(&frame, TURN);
        let v = off_the_pole(surface);
        let outward = outward(surface, &about, v)?;
        let mut areas = Vec::new();
        let mut round = Enclosed {
            loops: Vec::new(),
            area: 0.0,
            error: 0.0,
        };
        let mut turns = 0;
        for (k, l) in nat.iter().enumerate() {
            if crossed_out(l).is_empty() {
                continue;
            }
            let s = self.sweep(&about, l)?;
            let (area, error) = (outward * s.area, s.error);
            if s.turns == 0 {
                areas.push(Enclosed {
                    loops: vec![k],
                    area,
                    error,
                });
            } else {
                round.loops.push(k);
                round.area += area;
                round.error += error;
                turns += s.turns;
            }
        }
        match (round.loops.len(), turns) {
            (0, _) => {}
            (2, 0) => areas.push(round),
            (1, 1 | -1) if tip.is_some() => areas.push(round),
            _ => return None,
        }
        Some(areas)
    }

    /// What loop `l`, followed once round, sweeps about an axis ([`sweep`]), on the pieces of
    /// its edges ([`Self::fine_pieces`]).
    pub(super) fn sweep(&self, about: &Perpendicular, l: &[(EdgeId, Sense)]) -> Option<Sweep> {
        sweep(&self.fine_pieces(about, l)?, self.allowance())
    }

    /// Whether loop `l`, which does not go round the axis through `centre` along `axis`, runs
    /// anticlockwise about the normal away from that axis; `None` where it goes round it or
    /// the area it encloses does not certainly tell. On a surface whose height along the axis
    /// goes one way from pole to pole.
    pub(crate) fn rims_run(
        &self,
        centre: Point3,
        axis: Vec3,
        l: &[(EdgeId, Sense)],
    ) -> Option<bool> {
        let s = self.sweep(&about_axis(centre, axis)?, l)?;
        (s.turns == 0 && s.area.abs() > s.error).then_some(s.area > 0.0)
    }

    /// The Bezier pieces of loop `l` about an axis, in its order, each edge read in [`PARTS`]
    /// parts. An edge the loop runs both ways, a seam, is passed over. `None` for an edge with
    /// no NURBS form.
    pub(super) fn fine_pieces(
        &self,
        about: &Perpendicular,
        l: &[(EdgeId, Sense)],
    ) -> Option<Vec<Piece>> {
        let tol = self.allowance();
        let mut pieces = Vec::new();
        for (e, sense) in crossed_out(l) {
            let x = self.edge_in(e)?;
            let (lo, length) = (x.interval.min(), x.interval.length());
            let at = |k: u32| {
                if k == PARTS {
                    x.interval.max()
                } else {
                    lo + length * f64::from(k) / f64::from(PARTS)
                }
            };
            let mut own = Vec::new();
            for k in 0..PARTS {
                let form = x.curve.nurbs_form(Extent1d::new(at(k), at(k + 1))?).ok()?;
                own.extend(about.pieces(Some(&*form.curve), tol));
            }
            if sense == Sense::Reversed {
                own.reverse();
                own = own.into_iter().map(Piece::reversed).collect();
            }
            pieces.extend(own);
        }
        Some(pieces)
    }
}

/// `sphere` turned about its centre: its upper pole towards `up`, its seam on the side of `x`. Its
/// polar axis is its frame's `z` turned by its sense.
fn turned_to(sphere: &Sphere, up: Vec3, x: Vec3) -> Option<Surface> {
    let frame = Frame::new(sphere.frame().origin(), up * sphere.sense().sign(), x)?;
    let turned = Sphere::new(frame, sphere.radius(), sphere.sense()).ok()?;
    Some(Surface::Sphere(turned))
}

/// Whether every point of either sphere is within `reach` of the other: their centres' distance
/// and their radii's difference together, rounded up.
pub(super) fn same_sphere(a: &Sphere, b: &Sphere, reach: f64) -> bool {
    let centre = |s: &Sphere| s.frame().origin().to_vec().map(Ivl::from);
    let apart = (centre(a) - centre(b)).norm();
    let radii = Ivl::from(a.radius().mm()) - Ivl::from(b.radius().mm());
    (apart + Ivl::from(radii.mag())).hi <= reach
}

/// Angles about the axis through `origin` along `z`, from any direction square to it.
pub(super) fn about_axis(origin: Point3, z: Vec3) -> Option<Perpendicular> {
    let hint = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(z).abs().total_cmp(&b.dot(z).abs()))?;
    Some(Perpendicular::from_frame(
        &Frame::new(origin, z, hint)?,
        TURN,
    ))
}

/// Loop `l` without the edges it runs both ways.
pub(super) fn crossed_out(l: &[(EdgeId, Sense)]) -> Vec<(EdgeId, Sense)> {
    let uses: BTreeSet<(EdgeId, bool)> = l.iter().map(|&(e, s)| (e, s == Sense::Forward)).collect();
    l.iter()
        .copied()
        .filter(|&(e, s)| !uses.contains(&(e, s != Sense::Forward)))
        .collect()
}

/// A `v` of a cylinder or a cone off its tip: one past the tip's.
pub(super) fn off_the_pole(surface: &Surface) -> f64 {
    let v = poles(surface).first().map_or(0.0, |p| p.v);
    if surface.domain().v.holds(v + 1.0) {
        v + 1.0
    } else {
        v - 1.0
    }
}

#[cfg(test)]
pub(super) mod tests;
