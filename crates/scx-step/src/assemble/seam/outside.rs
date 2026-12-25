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
//!   facing the same way, or one on a plane, a cylinder or a cone whose own loops are proved to
//!   run the right way round and which runs the rim against the face, as two faces of a closed
//!   shell run an edge they share.
//! - **Two rims or more** on a sphere, by each other: the face reaches them all, so each must
//!   have the others on its left ([`Assembler::beyond`]).
//!
//! Where a face beside the one rim is right itself and runs it the same way as this face, the
//! file contradicts itself and the rim is what is wrong: it is turned, and that is noted
//! ([`Assembler::rim_contradicted`], [`Note::TurnedFace`]), before any face is completed. A rim nothing settles stays as read.
//!
//! Everything is decided on the Bezier pieces of the edges' NURBS forms ([`sweep`]): enclosures,
//! no samples, and never by which reading gives a valid body.
//!
//! [`Note::TurnedFace`]: crate::import::Note::TurnedFace

use std::collections::BTreeSet;

use scx_brep::{EdgeId, FaceRecord, ShellId};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Sphere, Surface};

use super::about::{Blocked, Perpendicular, Piece, Sweep, sweep};
use super::beside::has_seam;
use super::{Lifted, TURN, meridian, poles, revolution};
use crate::ShellRole;
use crate::assemble::{Assembler, reversed};
use crate::import::Note;

/// The equal parts an edge's interval is read in, whose pieces' hulls lie close to its curve
/// (the pin's `SAMPLES`).
const PARTS: u32 = 16;

/// A sphere face's rims tried for the one its sphere's upper pole is put in (the pin's
/// `MAX_SEATS`).
const MAX_SEATS: usize = 12;

/// The `v` of a sphere's equator, midway between its poles at 0 and 1.
const EQUATOR: f64 = 0.5;

/// How a sphere face that is the outside of its loops gets its seam.
pub(super) enum Outside {
    /// On its sphere turned about its centre, one loop then winding round the upper pole.
    Seated(Surface),
    /// On its sphere as it is, both its poles on the face: along the meridian at this `u`, clear
    /// of the loops.
    Meridian(f64),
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
fn outward(surface: &Surface, about: &Perpendicular, v: f64) -> Option<f64> {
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
    ) -> Option<Outside> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        let centre = sphere.frame().origin();
        let own = Perpendicular::from_frame(sphere.frame(), TURN);
        let rims: Vec<Vec<(EdgeId, Sense)>> = if outward(surface, &own, EQUATOR)? > 0.0 {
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
            return None;
        }
        let proved = if self.neighbours.settled(fi) {
            true
        } else if rims.len() == 1 {
            let mine = self.faces.get(fi)?.loops.first()?;
            self.patch_beside(fi, mine)
        } else {
            rims.iter()
                .zip(rims.iter().cycle().skip(1))
                .all(|(l, other)| self.beyond(l, other, centre))
        };
        if !proved {
            return None;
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
            // The polar axis is the frame's `z` turned by the sense.
            let up = frame.z().as_vec() * sphere.sense().sign();
            let Some(seated) = Frame::new(centre, up, frame.x().as_vec())
                .and_then(|f| Sphere::new(f, sphere.radius(), sphere.sense()).ok())
            else {
                continue;
            };
            let seated = Surface::Sphere(seated);
            let room = rims.len() == 1
                || self
                    .hull(&seated, nat, &[], [li, opposite])
                    .is_some_and(|(_, blocked)| blocked.widest_clear().is_some());
            if room {
                return Some(Outside::Seated(seated));
            }
        }
        let clear = sweeps(&own)?
            .iter()
            .all(|s| s.turns == 0 && s.area < -s.error);
        clear
            .then(|| self.clear_meridian(surface, nat, &[]))
            .flatten()
            .map(Outside::Meridian)
    }

    /// [`Sweep::ends_held`] of loop `l` about the axis through `centre` along `axis`. `None` too
    /// where the loop comes too near the axis.
    fn ends_held(&self, l: &[(EdgeId, Sense)], centre: Point3, axis: Vec3) -> Option<[bool; 2]> {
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

    /// Loop `l` certainly has `other` on its left, both loops of one face on the sphere about
    /// `centre` about its outward normal: the face, which reaches `other` without crossing `l`,
    /// is on that side of it too. Decided about the axis through a point of `other`, the first
    /// of three that tells: a loop that runs round it anticlockwise has the point on its left,
    /// and one that does not go round it has both ends of the axis on one side, on its left
    /// where it runs clockwise.
    fn beyond(&self, l: &[(EdgeId, Sense)], other: &[(EdgeId, Sense)], centre: Point3) -> bool {
        let Some(edge) = other.first().and_then(|&(e, _)| self.edge_in(e)) else {
            return false;
        };
        let (lo, length) = (edge.interval.min(), edge.interval.length());
        let left = |share: f64| {
            let to = edge.curve.point(lo + length * share) - centre;
            self.ends_held(l, centre, to).map(|[there, _]| there)
        };
        [0.5, 0.25, 0.75].into_iter().find_map(left) == Some(true)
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
    ) -> Option<f64> {
        let (about, outward) = self.closed_revolution(surface)?;
        let mine = &self.faces.get(fi)?.loops;
        if nat.is_empty() || nat.len() != mine.len() {
            return None;
        }
        for (l, written) in nat.iter().zip(mine) {
            let s = self.sweep(&about, l)?;
            let hole = s.turns == 0 && outward * s.area < -s.error;
            if !hole || !self.patch_beside(fi, written) {
                return None;
            }
        }
        let arcs = nat
            .iter()
            .map(|l| self.fine_pieces(&about, l))
            .collect::<Option<Vec<_>>>()?;
        let blocked = Blocked {
            arcs: arcs.iter().flatten().map(Piece::blocked).collect(),
        };
        [0.0, 0.25, 0.5, 0.75]
            .into_iter()
            .find(|&u| blocked.clear(about.angle_at(u)))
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

    /// Turns the one rim of face `fi` ([`Self::rim_contradicted`], [`Note::TurnedFace`]): the
    /// face is then what the rim encloses.
    pub(super) fn turn_rim(&mut self, fi: usize) {
        let Some(f) = self.faces.get_mut(fi) else {
            return;
        };
        for l in &mut f.loops {
            *l = reversed(l);
        }
        for g in &mut f.given {
            g.1 = g.1.reversed();
        }
        let face = f.entity;
        self.notes.push(Note::TurnedFace { face });
    }

    /// Whether a face beside face `fi` says that its one rim is written the wrong way round, or
    /// `Some(false)` that it is right: that face is on a plane, a cylinder or a cone, its own
    /// loops are proved right ([`Self::runs_right`]), and it runs the rim the same way as this
    /// face, where two faces of a closed shell run it against each other. Not in a sheet, whose
    /// faces may face either way. `None` where nothing tells, or they say both.
    ///
    /// On a sphere every rim is asked so, whichever way it runs and wherever the poles are: a rim
    /// round a pole has one on each side, and which of its sides holds none depends on the frame.
    /// On a revolution closed at both poles only a face that says it is the outside of its rim
    /// (which runs clockwise about the outward normal) is.
    ///
    /// Beside a sphere's face, a flat of one loop that disagrees with its own plane's normal
    /// says that the rim is right, where no face that is right itself tells. One mistake in the
    /// file explains it either way, and it is the flat's: its loop, where the two run the rim the
    /// same way, or its sense, where they run it against each other. A rim written wrong would
    /// leave the flat right in itself.
    ///
    /// Not a lune the flats beside it left open ([`Self::settle_lunes`]): a void's shell may face
    /// either way, so there a flat that is right in itself still names no side.
    pub(super) fn rim_contradicted(&self, fi: usize) -> Option<bool> {
        let f = self.faces.get(fi)?;
        let [mine] = f.loops.as_slice() else {
            return None;
        };
        let surface = &f.surface;
        let sphere = matches!(surface, Surface::Sphere(_));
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
        let rim: BTreeSet<EdgeId> = mine.iter().map(|&(e, _)| e).collect();
        let (mut right, mut wrong, mut flat) = (false, false, false);
        for (gi, against) in beside {
            let Some(g) = self.neighbours.face(gi).filter(|g| g.shell == f.shell) else {
                continue;
            };
            match self.runs_right(gi, &rim) {
                Some(true) if against => right = true,
                Some(true) => wrong = true,
                Some(false) => {
                    flat |= matches!(g.surface, Surface::Plane(_)) && g.loops.len() == 1;
                }
                None => {}
            }
        }
        match (right, wrong) {
            (false, true) => Some(true),
            (true, false) => Some(false),
            // On a sphere they may say both; a revolution's rim that one says is right stays.
            (true, true) => (!sphere).then_some(false),
            (false, false) => flat.then_some(false),
        }
    }

    /// Whether the face of `entity` was taken as the narrower of the two lunes of its loop.
    fn narrower_lune(&self, entity: u64) -> bool {
        self.notes
            .iter()
            .any(|n| matches!(n, Note::NarrowerLune { face, .. } if *face == entity))
    }

    /// Whether the loops of face `gi` with an edge in `rim` run the right way round, the face on
    /// a plane, a cylinder or a cone, whose loops tell on their own (the pin's `runs_right`):
    /// the face's outer loop anticlockwise about the surface's natural normal, every other
    /// clockwise. `None` on another surface, or where the loops cannot be measured.
    pub(super) fn runs_right(&self, gi: usize, rim: &BTreeSet<EdgeId>) -> Option<bool> {
        let g = self.neighbours.face(gi)?;
        let nat: Vec<Vec<(EdgeId, Sense)>> = if g.natural {
            g.loops.clone()
        } else {
            g.loops.iter().map(|l| reversed(l)).collect()
        };
        match &g.surface {
            Surface::Plane(_) => self.flat_runs_right(gi, &nat, rim),
            Surface::Cylinder(_) | Surface::Cone(_) => self.wall_runs_right(&g.surface, &nat, rim),
            _ => None,
        }
    }

    /// [`Self::runs_right`] on a plane, by the certified signed area of the loops' exact
    /// pcurves: the face as a whole bounds a region ([`Self::plane_way`]), and of the loops with
    /// an edge in `rim` one that alone runs clockwise is a hole in it, and one that runs
    /// anticlockwise must be the outer one, enclosing more than all the others.
    fn flat_runs_right(
        &self,
        gi: usize,
        nat: &[Vec<(EdgeId, Sense)>],
        rim: &BTreeSet<EdgeId>,
    ) -> Option<bool> {
        if !self.plane_way(gi)? {
            return Some(false);
        }
        if nat.len() == 1 {
            return Some(true);
        }
        let surface = &self.faces.get(gi)?.surface;
        let way = |loops: &[Vec<(EdgeId, Sense)>]| {
            let records = self.draft.exact_loops(surface, loops, self.doc).ok()?;
            FaceRecord::new(surface.clone(), [ShellId::from_raw(0); 2], records).is_bounded_region()
        };
        for (i, l) in nat.iter().enumerate() {
            if !l.iter().any(|(e, _)| rim.contains(e)) || !way(core::slice::from_ref(l))? {
                continue;
            }
            // The loop with every other one as a hole in it.
            let mut as_outer = vec![l.clone()];
            for (_, other) in nat.iter().enumerate().filter(|&(k, _)| k != i) {
                as_outer.push(if way(core::slice::from_ref(other))? {
                    reversed(other)
                } else {
                    other.clone()
                });
            }
            if !way(&as_outer)? {
                return Some(false);
            }
        }
        Some(true)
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
    fn fine_pieces(&self, about: &Perpendicular, l: &[(EdgeId, Sense)]) -> Option<Vec<Piece>> {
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
fn crossed_out(l: &[(EdgeId, Sense)]) -> Vec<(EdgeId, Sense)> {
    let uses: BTreeSet<(EdgeId, bool)> = l.iter().map(|&(e, s)| (e, s == Sense::Forward)).collect();
    l.iter()
        .copied()
        .filter(|&(e, s)| !uses.contains(&(e, s != Sense::Forward)))
        .collect()
}

/// A `v` of a cylinder or a cone off its tip: one past the tip's.
fn off_the_pole(surface: &Surface) -> f64 {
    let v = poles(surface).first().map_or(0.0, |p| p.v);
    if surface.domain().v.holds(v + 1.0) {
        v + 1.0
    } else {
        v - 1.0
    }
}

#[cfg(test)]
mod tests;
