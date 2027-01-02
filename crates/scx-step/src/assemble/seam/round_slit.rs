// Written for solidcorex. Apache-2.0.
//! A sphere face whose bounds are a slit and rims, the slit saying which side of the rims the
//! face is (the pin's `complete_sphere_round_slit` and `drop_inner_slits`, #34295; row PF5714),
//! and a sphere face whose seam the source writes as a bound of its own (the pin's
//! `mark_seam_outer`).
//!
//! A slit (a loop out along edges and straight back) that is not the sphere's seam encloses
//! nothing, but it lies on the face. Where no other loop winds round the sphere's axis, the
//! face could be either side of each rim; the slit says which. As in the pin, the sphere is
//! turned (any frame about its centre is the same surface) to put its upper pole at a point
//! of the slit, tried in the pin's order: the middle, the first quarter and the last quarter
//! of each slit edge, at most [`MAX_SLIT_POINTS`]. About that axis every rim must settle the
//! face before anything is built:
//!
//! - no rim runs through either pole;
//! - a rim that does not wind runs clockwise about the natural normal (a hole), judged on its
//!   exact pcurves as the reader judges every face ([`FaceRecord::is_bounded_region`], where
//!   the pin integrates samples of each use);
//! - at most one rim winds, once, the way `u` rises: the upper pole is on its left, the
//!   face's side.
//!
//! With no rim winding the face is the sphere less what the rims enclose, and gets the
//! sphere's seam, a meridian from pole to pole clear of the rims; with one, the face is the
//! cap round the upper pole that rim bounds, and gets its seam from the rim to that pole. The
//! poles are new vertices. A point that leaves a rim unsettled is passed over with nothing
//! built; where none settles the face (a rim that runs counter-clockwise about the file's own
//! axis: a cap, or a slit off the cap its rim bounds), the face is left as its rims read, as in
//! the pin.
//!
//! Either way the slit is then left out ([`Assembler::drop_slit`], [`Note::SlitDropped`]), as
//! the pin leaves it out: a slit inside a face is no valid bound (scx-check's `Finding::Slit`), and
//! the edges that remain bound the same face. A slit that is the sphere's seam, a clear half
//! meridian from pole to pole, is not one of these: [`Assembler::seam_slit_outer`] makes it
//! the outer bound, and it is kept as the seam (docs/12 `sphere-seam-loop-read-as-slit`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find;
use scx_brep::{EdgeId, VertexId};
use scx_curve::CurveError;
use scx_curve::arcs::Arcs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::UnitVec3;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Sphere, Surface};

use super::about::Perpendicular;
use super::slit::{slit_path, slit_path_paid};
use super::{
    Assembler, BLOCK, Result, Seam, Steps, Work, closed_at_two_poles, poles, revolution,
    spline_ends, through_pole,
};
use crate::import::{BuildError, Note, Waits};

/// The most points along a face's slits tried for the upper pole (the pin's
/// `MAX_SLIT_POINTS`).
const MAX_SLIT_POINTS: usize = 12;

/// Where along each slit edge, as a share of its interval, the upper pole is tried, in the
/// pin's order.
const SLIT_SHARES: [f64; 3] = [0.5, 0.25, 0.75];

/// What [`Assembler::seam_slit_outer`] read of a spline, for [`Assembler::inner_slits`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum SplineRead {
    /// Its poles were not asked for, or the surface is no spline.
    NotAsked,
    /// It does not close at two poles.
    Open,
    /// It closes at these two poles, and no slit is shown to be its seam.
    Closed([Point3; 2]),
    /// Its seam was found: it is the face's outer bound now.
    Seamed,
}

impl Assembler<'_> {
    /// Seam face `fi` (on `surface`, its loops `nat` about the natural normal, none winding
    /// round the surface's axis) from its inner slits `inner` (by index in `nat`, as
    /// [`Self::inner_slits`] classes them; module docs), and leave them out. Where no point of the slit settles the face, the face is as read and the slit is
    /// left out all the same (the pin's `drop_inner_slits` runs whether or not the face was
    /// completed): the face is seamed again from its other loops. Returns whether the face
    /// had such a slit; `false` leaves it as read. A seam to the pole that cannot be placed
    /// once the face is settled waits ([`Waits::Seamless`]), as the seam pass does.
    pub(super) fn sphere_round_slit(
        &mut self,
        fi: usize,
        entity: u64,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        inner: &[usize],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let Surface::Sphere(sphere) = surface else {
            return Ok(false);
        };
        if inner.is_empty() {
            return Ok(false);
        }
        // The slits' edges, in the order the pole is tried, and the rims (by index in `nat`).
        let mut slit: Vec<EdgeId> = Vec::new();
        let mut rims: Vec<Vec<(EdgeId, Sense)>> = Vec::new();
        let mut others: Vec<usize> = Vec::new();
        for (li, l) in nat.iter().enumerate() {
            if inner.binary_search(&li).is_ok() {
                if let Some(path) = slit_path(l) {
                    slit.extend(path.iter().map(|&(e, _)| e));
                }
            } else if l.is_empty() {
                return Ok(false);
            } else {
                others.push(li);
                rims.push(l.clone());
            }
        }
        if slit.is_empty() || rims.is_empty() {
            return Ok(false);
        }
        // The slits' edges, taken before the seam moves the loops.
        let gone = self.slit_edges(fi, inner);
        let Some((seated, seam)) = self.seat_on_slit(sphere, &slit, &rims, entity, work)? else {
            self.drop_slit(fi, &gone, work)?;
            self.seam_face(fi, work)?;
            return Ok(true);
        };
        let to_face = |i: Option<usize>| i.and_then(|i| others.get(i).copied());
        let seam = Seam {
            a: to_face(seam.a),
            b: to_face(seam.b),
            ..seam
        };
        if let Some(f) = self.faces.get_mut(fi) {
            f.surface = seated;
            f.given.clear();
        }
        self.add_seam(fi, entity, seam)?;
        self.drop_slit(fi, &gone, work)?;
        Ok(true)
    }

    /// The sphere `sphere` seated with its upper pole at a point of `slit` where every one of
    /// `rims` settles the face, and the face's seam about it (module docs), its loops by index
    /// in `rims`; `None`, with nothing built, where no point does. Every rim must first be a
    /// hole about the file's own axis, or run through a pole of it (the pin's first test of
    /// each loop).
    fn seat_on_slit(
        &mut self,
        sphere: &Sphere,
        slit: &[EdgeId],
        rims: &[Vec<(EdgeId, Sense)>],
        entity: u64,
        work: &mut Work<'_>,
    ) -> Result<Option<(Surface, Seam)>> {
        let surface = Surface::Sphere(*sphere);
        for l in rims {
            if !self.through_a_pole(l, &surface) && !self.clockwise(&surface, l, work)? {
                return Ok(None);
            }
        }
        let mut points: Vec<Point3> = Vec::new();
        for &e in slit.iter().take(MAX_SLIT_POINTS) {
            let Some(x) = self.edge_in(e) else { continue };
            let (lo, hi) = (x.interval.min(), x.interval.max());
            points.extend(SLIT_SHARES.map(|s| x.curve.point(lo + (hi - lo) * s)));
        }
        let frame = sphere.frame();
        let centre = frame.origin();
        for at in points.into_iter().take(MAX_SLIT_POINTS) {
            // Its upper pole at the point; any x axis square to it, the file's own where it is
            // farthest from it.
            let Some(up) = (at - centre).normalized().map(UnitVec3::as_vec) else {
                continue;
            };
            let hint = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()]
                .into_iter()
                .min_by(|a, b| a.dot(up).abs().total_cmp(&b.dot(up).abs()));
            let Some(seated) = hint
                .and_then(|x| Frame::new(centre, up, x))
                .and_then(|f| Sphere::new(f, sphere.radius(), sphere.sense()).ok())
                .map(Surface::Sphere)
            else {
                continue;
            };
            // Settled before anything is built: a point passed over leaves the build as it was.
            let ps = poles(&seated);
            let mut lifted = Vec::with_capacity(rims.len());
            let mut round: Option<usize> = None;
            let mut settled = true;
            for (i, l) in rims.iter().enumerate() {
                let Some(x) = self.lift(l, &seated, &ps, work) else {
                    settled = false;
                    break;
                };
                settled = !self.through_a_pole(l, &seated)
                    && match x.turns {
                        [0, 0] => self.clockwise(&seated, l, work)?,
                        [1, 0] => round.replace(i).is_none(),
                        _ => false,
                    };
                lifted.push(x);
                if !settled {
                    break;
                }
            }
            if !settled {
                continue;
            }
            let seam = match round {
                None => {
                    let Some(u) = self.clear_meridian(&seated, rims, &[]) else {
                        continue;
                    };
                    // Builds nothing where it gives no seam.
                    let Some(seam) = self.whole_meridian(&seated, &mut Vec::new(), u)? else {
                        continue;
                    };
                    seam
                }
                Some(a) => {
                    let hull = self.hull(&seated, rims, &[], [a, a]);
                    let d = seated.domain();
                    let pers = [d.u.period(), d.v.period()];
                    let placed = self.seam_to_pole(
                        &seated,
                        &lifted,
                        a,
                        pers,
                        hull.as_ref(),
                        &mut Vec::new(),
                        work,
                    )?;
                    let Some(seam) = placed else {
                        return Err(BuildError::Pending {
                            entity,
                            waits: Waits::Seamless,
                        });
                    };
                    seam
                }
            };
            return Ok(Some((seated, seam)));
        }
        Ok(None)
    }

    /// Make the outer bound of face `fi` its slit that is its surface's seam (the pin's
    /// `mark_seam_outer`): on a surface closed at two poles, a sphere or a revolution whose
    /// generator ends on its axis at both ends (row PF5745), a slit from one pole to the other
    /// along one half meridian (on a sphere [`Self::half_meridian`], on a revolution
    /// [`Self::revolution_meridian`]), at an angle about the axis no other loop reaches
    /// ([`Self::hull_about`], at the middle of its edge farthest from the axis). That slit
    /// bounds the face from outside whichever bound the source marks outer or writes first, and
    /// the other loops are holes in it. Of several such slits the first clear one is the seam;
    /// where other loops reach every one, the face is left as read. A slit the file marks outer
    /// that is not a clear seam (no half meridian between the poles, or one another loop
    /// crosses) encloses nothing: beside an edge loop it is no outer bound, and loses the mark
    /// ([`Note::SeamMarkLeft`]); on a sphere it is then an inner slit like any other
    /// ([`Self::inner_slits`]). So a slit still marked outer at loop 0 beside other loops is a
    /// verified seam, and the only slit kept. A spline closed at two poles has no axis to read an
    /// angle about: [`Self::spline_seam_outer`]. Returns what that read of a spline: on one the
    /// mark alone does not say that the seam was found.
    pub(super) fn seam_slit_outer(&mut self, fi: usize, work: &mut Work<'_>) -> Result<SplineRead> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(SplineRead::NotAsked);
        };
        if f.loops.len() < 2 {
            return Ok(SplineRead::NotAsked);
        }
        // The surface's two poles and the frame about its axis the seam's angle is read in.
        let surface = f.surface.clone();
        if let Surface::Nurbs(n) = &surface {
            return self.spline_seam_outer(fi, n, work);
        }
        let ps = poles(&surface);
        let frame = match (&surface, revolution(&surface)) {
            (Surface::Sphere(_), _) => Perpendicular::of(&surface),
            (_, Some(r)) => Frame::toward_first(
                r.origin(),
                r.axis().as_vec(),
                &[UnitVec3::X, UnitVec3::Y, UnitVec3::Z].map(UnitVec3::as_vec),
            )
            .zip(surface.domain().u.period())
            .map(|(frame, period)| Perpendicular::from_frame(&frame, Arcs::turn(period))),
            _ => None,
        };
        let (Some(frame), [south, north]) = (frame, ps.as_slice()) else {
            return Ok(SplineRead::NotAsked);
        };
        let [south, north] = [south.point, north.point];
        if (south - north).length() <= self.allowance() {
            return Ok(SplineRead::NotAsked);
        }
        // The slits (by loop index, with their paths) and the other loops, in one pass.
        let mut slits: Vec<(usize, Vec<(EdgeId, Sense)>)> = Vec::new();
        let mut rest: Vec<Vec<(EdgeId, Sense)>> = Vec::new();
        for (li, l) in f.loops.iter().enumerate() {
            match slit_path(l) {
                Some(p) => slits.push((li, p)),
                None => rest.push(l.clone()),
            }
        }
        if slits.is_empty() {
            return Ok(SplineRead::NotAsked);
        }
        let first_slit = slits.first().is_some_and(|(li, _)| *li == 0);
        let (marked, beside) = (f.marked && first_slit, !rest.is_empty());
        let none = rest.len();
        let blocked = self.hull_about(&frame, &ps, &rest, &f.points, [none, none]);
        let mut seam = None;
        for (li, path) in &slits {
            let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
                continue;
            };
            let ends = [
                self.start_of(first),
                self.start_of((last.0, last.1.reversed())),
            ];
            let [Some(a), Some(b)] = ends.map(|v| v.and_then(|v| self.point_of(v))) else {
                continue;
            };
            let reach = self.allowance();
            let at = |p: Point3, q: Point3| (p - q).length() <= reach;
            if !((at(a, south) && at(b, north)) || (at(a, north) && at(b, south))) {
                continue;
            }
            let far = match &surface {
                Surface::Sphere(sphere) => self
                    .half_meridian(path, sphere, work)?
                    .map(|radial| sphere.frame().origin() + radial * sphere.radius().mm()),
                _ => self
                    .revolution_meridian(path, &surface)
                    .and_then(|_| self.farthest_middle(path, &frame)),
            };
            if far.is_some_and(|p| blocked.clear(frame.angle(p))) {
                seam = Some(*li);
                break;
            }
        }
        let Some(f) = self.faces.get_mut(fi) else {
            return Ok(SplineRead::NotAsked);
        };
        match seam {
            Some(k) => {
                let l = f.loops.remove(k);
                f.loops.insert(0, l);
                f.marked = true;
            }
            None if marked && beside => {
                f.marked = false;
                let face = f.entity;
                self.notes.push(Note::SeamMarkLeft { face });
            }
            None => {}
        }
        Ok(SplineRead::NotAsked)
    }

    /// [`Self::seam_slit_outer`] for the spline `n` of face `fi`, closed at two poles whichever
    /// parameter goes round. The seam is the first slit from one pole to the other that lies
    /// along one of the spline's meridians ([`Self::column_of`]) and that the other loops are
    /// proved to keep clear of ([`Self::keeps_clear`]). A spline closed round `v` is exchanged
    /// for the same surface with `u` and `v` swapped, as [`Self::seam_face`] exchanges it.
    ///
    /// The pin reads the seam's angle about the world's z axis here, which a spline need not go
    /// round, and leaves a spline closed round `v` out: its seam is then dropped as a slit, and
    /// the face is what the rim cuts off (docs/12 `spline-seam-loop-round-v-read-as-slit`). Where
    /// no slit is shown to be the seam, the face is left as read, a slit marked outer included.
    ///
    /// The uses of the loops are charged to the work's budget before they are looked at, and the net
    /// before it is copied with its parameters exchanged, which is only for a slit that runs from
    /// one pole to the other.
    fn spline_seam_outer(
        &mut self,
        fi: usize,
        n: &Arc<NurbsSurface<3>>,
        work: &mut Work<'_>,
    ) -> Result<SplineRead> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(SplineRead::NotAsked);
        };
        let mut slits: Vec<(usize, Vec<(EdgeId, Sense)>)> = Vec::new();
        // The other loops, whose uses are not read before a slit is asked against them.
        let mut rims: Vec<&[(EdgeId, Sense)]> = Vec::new();
        let mut steps = Steps::default();
        for (li, l) in f.loops.iter().enumerate() {
            steps.next(&mut |n| work.charge(n))?;
            match slit_path_paid(l, &mut |n| work.charge(n))? {
                Some(path) => slits.push((li, path)),
                None if l.is_empty() => {}
                None => rims.push(l),
            }
        }
        if slits.is_empty() {
            return Ok(SplineRead::NotAsked);
        }
        let net = n.points().points().len();
        work.charge(net)?;
        let Some(ends) = spline_ends(n) else {
            return Ok(SplineRead::Open);
        };
        let none = Ok(SplineRead::Closed(ends));
        if (ends[0] - ends[1]).length() <= self.allowance()
            || !self.points_at(&f.points, ends, work)?
        {
            return none;
        }
        let mut through = Vec::new();
        for slit in slits {
            steps.next(&mut |n| work.charge(n))?;
            if self.runs_between(&slit.1, ends) {
                through.push(slit);
            }
        }
        let slits = through;
        if slits.is_empty() {
            return none;
        }
        let round_v = n.period(ParamAxis::U).is_none();
        let n = if round_v {
            work.charge(net)?;
            Arc::new(n.swapped())
        } else {
            Arc::clone(n)
        };
        let surface = Surface::Nurbs(Arc::clone(&n));
        let mut seam = None;
        for (li, path) in &slits {
            // The net is read for the column at each slit.
            work.charge(net)?;
            let on_column = self.column_of(path, &surface, &n, work)?.is_some();
            if on_column && self.keeps_clear(&rims, path, work)? {
                seam = Some(*li);
                break;
            }
        }
        let Some(seam) = seam else {
            return none;
        };
        let Some(f) = self.faces.get_mut(fi) else {
            return none;
        };
        let l = f.loops.remove(seam);
        f.loops.insert(0, l);
        f.marked = true;
        if round_v {
            f.surface = surface;
            f.natural = !f.natural;
            f.given.clear();
        }
        Ok(SplineRead::Seamed)
    }

    /// Whether `path` runs from one of the points `ends` to the other, within the allowance.
    fn runs_between(&self, path: &[(EdgeId, Sense)], [south, north]: [Point3; 2]) -> bool {
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return false;
        };
        let at = |u| self.start_of(u).and_then(|v| self.point_of(v));
        let (Some(a), Some(b)) = (at(first), at((last.0, last.1.reversed()))) else {
            return false;
        };
        let near = |p: Point3, q: Point3| (p - q).length() <= self.allowance();
        (near(a, south) && near(b, north)) || (near(a, north) && near(b, south))
    }

    /// Whether each of `points` is at one of `poles`. A `VERTEX_LOOP` there crosses no seam. One
    /// anywhere else declines it: how near it the point is is not asked, and the face waits for that
    /// point anyway ([`Waits::VertexLoop`]). The points are charged to the work's budget block by block
    /// before they are looked at.
    fn points_at(
        &self,
        points: &[VertexId],
        poles: [Point3; 2],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let reach = self.allowance();
        let at_a_pole = |p: Point3| poles.iter().any(|q| (p - *q).length() <= reach);
        for block in points.chunks(BLOCK) {
            work.charge(block.len())?;
            for &v in block {
                #[cfg(test)]
                work.walks(super::Walk::Points);
                if !self.point_of(v).is_some_and(at_a_pole) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether each edge of `rims`, the loops of a face that are no slits, is proved farther than
    /// the allowance from `path`, a cut from pole to pole ([`scx_curve::Curve::meetings`]): a loop
    /// that goes round the poles crosses it. Each edge is paid for before it is held against one of
    /// `path`. A search that the budget or the stop ended is that error, and no answer.
    fn keeps_clear(
        &self,
        rims: &[&[(EdgeId, Sense)]],
        path: &[(EdgeId, Sense)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let reach = self.allowance();
        for rim in rims {
            #[cfg(test)]
            work.walks(super::Walk::Loops);
            for &(e, _) in *rim {
                #[cfg(test)]
                work.walks(super::Walk::Rims);
                for &(c, _) in path {
                    work.charge(1)?;
                    let (Some(x), Some(y)) = (self.edge_in(e), self.edge_in(c)) else {
                        return Ok(false);
                    };
                    let met = x.curve.meetings(
                        x.interval,
                        &y.curve,
                        y.interval,
                        reach,
                        work.budget,
                        work.stop,
                    );
                    match met {
                        Ok(m) if m.proved && m.meets.is_empty() => {}
                        Err(CurveError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
                        Err(CurveError::Stopped) => return Err(BuildError::Cancelled),
                        Ok(_) | Err(_) => return Ok(false),
                    }
                }
            }
        }
        Ok(true)
    }

    /// The middle of the edge of `path` farthest from `frame`'s axis (the pin's `mark_seam_outer`
    /// reads a seam's angle there, where rounding near the poles is least).
    fn farthest_middle(&self, path: &[(EdgeId, Sense)], frame: &Perpendicular) -> Option<Point3> {
        let mut far: Option<(f64, Point3)> = None;
        for &(e, _) in path {
            let x = self.edge_in(e)?;
            let p = x.curve.point(0.5 * (x.interval.min() + x.interval.max()));
            let off = frame.off_axis(p);
            if far.is_none_or(|(d, _)| off > d) {
                far = Some((off, p));
            }
        }
        far.map(|(_, p)| p)
    }

    /// The inner slits of face `fi` (by loop index, ascending) the pin's `drop_inner_slits` leaves out,
    /// classed before anything is built and apart from choosing a seat: on a face with
    /// a rim (a loop that is no slit), each loop that is a slit
    /// ([`Self::encloses_nothing`]), is not the outer bound (a slit marked
    /// outer at loop 0; on a sphere the verified seam, [`Self::seam_slit_outer`]),
    /// and whose every edge has exactly its two uses in the body, out and
    /// back along it (a use anywhere else, a rim of this face or a `VERTEX_LOOP`'s face
    /// included, keeps it). A face of slits alone is left as it is, and so is a revolution closed
    /// at two poles, where a slit can be the seam. On a spline closed so, whichever parameter goes
    /// round, a slit can be the seam only where it reaches both poles, alone or with others it
    /// meets ([`Self::leave_possible_seams`]), and none can beside the seam
    /// [`Self::seam_slit_outer`] found (`spline`), which bounds the face with or without a
    /// rim. The face's own loops are
    /// looked at first; the body's uses are counted only where it has both a slit and a rim,
    /// for its slits' edges alone. All that is looked at is charged to the work's budget before, the
    /// loops block by block.
    pub(super) fn inner_slits(
        &self,
        fi: usize,
        spline: SplineRead,
        work: &mut Work<'_>,
    ) -> Result<Vec<usize>> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(Vec::new());
        };
        // Most faces have one loop, and no surface is asked for its poles.
        let sphere = matches!(f.surface, Surface::Sphere(_));
        let net = match &f.surface {
            Surface::Nurbs(n) => Some(n),
            _ => None,
        };
        if f.loops.len() < 2 || (!sphere && net.is_none() && closed_at_two_poles(&f.surface)) {
            return Ok(Vec::new());
        }
        let mut slits: Vec<usize> = Vec::new();
        let mut rim = spline == SplineRead::Seamed;
        let mut steps = Steps::default();
        for (li, l) in f.loops.iter().enumerate() {
            steps.next(&mut |n| work.charge(n))?;
            if self.encloses_nothing(l, sphere, work)? {
                slits.push(li);
            } else {
                rim |= !l.is_empty();
            }
        }
        if slits.is_empty() || !rim {
            return Ok(Vec::new());
        }
        let ends = match (spline, net) {
            (SplineRead::Closed(ends), _) => Some(ends),
            // Slits that branch alone: nothing asked for the poles before.
            (SplineRead::NotAsked, Some(n)) => {
                work.charge(n.points().points().len())?;
                spline_ends(n)
            }
            _ => None,
        };
        // A slit marked outer can be a piece of the seam as any other.
        if let Some(ends) = ends {
            self.leave_possible_seams(&f.loops, &mut slits, ends, work)?;
        }
        slits.retain(|&li| li != 0 || !f.marked);
        if slits.is_empty() {
            return Ok(Vec::new());
        }
        // The slits' uses are paid for: the stop alone is looked at, here and once they are counted.
        let mut mine: BTreeSet<EdgeId> = BTreeSet::new();
        for &(e, _) in slits.iter().filter_map(|&li| f.loops.get(li)).flatten() {
            steps.next(&mut |n| work.charge(n))?;
            #[cfg(test)]
            work.walks(super::Walk::Mine);
            mine.insert(e);
        }
        let uses = self.uses_of(&mine, work)?;
        let mut inner = Vec::new();
        for li in slits {
            let mut own = f.loops.get(li).is_some();
            for (e, _) in f.loops.get(li).into_iter().flatten() {
                steps.next(&mut |n| work.charge(n))?;
                #[cfg(test)]
                work.walks(super::Walk::Counted);
                own = uses.get(e) == Some(&2);
                if !own {
                    break;
                }
            }
            if own {
                inner.push(li);
            }
        }
        Ok(inner)
    }

    /// Takes from `slits` (indices in `loops`) each that could be the seam between `poles`: one
    /// with a vertex at every pole, and the pieces that have so together, each sharing a vertex
    /// off the poles with another. The uses are charged to the work's budget block by block, its
    /// stop asked before each.
    fn leave_possible_seams(
        &self,
        loops: &[Vec<(EdgeId, Sense)>],
        slits: &mut Vec<usize>,
        poles: [Point3; 2],
        work: &mut Work<'_>,
    ) -> Result<()> {
        let reach = self.allowance();
        let mut parent: Vec<usize> = (0..slits.len()).collect();
        let mut met: BTreeMap<VertexId, usize> = BTreeMap::new();
        let mut at_pole: Vec<(usize, usize)> = Vec::new();
        for (k, &li) in slits.iter().enumerate() {
            for block in loops.get(li).into_iter().flat_map(|l| l.chunks(BLOCK)) {
                work.charge(block.len())?;
                for &u in block {
                    let Some(v) = self.start_of(u) else { continue };
                    let Some(p) = self.point_of(v) else { continue };
                    let near = poles.map(|q| (p - q).length() <= reach);
                    at_pole.extend(
                        (0..)
                            .zip(near)
                            .filter(|&(_, near)| near)
                            .map(|(i, _)| (k, i)),
                    );
                    if near == [false; 2] {
                        union_find::join(&mut parent, *met.entry(v).or_insert(k), k);
                    }
                }
            }
        }
        // Paid for above, both walks.
        let mut steps = Steps::default();
        let mut reached: BTreeSet<(usize, usize)> = BTreeSet::new();
        for (k, i) in at_pole {
            steps.next(&mut |n| work.charge(n))?;
            reached.insert((union_find::root(&mut parent, k), i));
        }
        let mut kept = Vec::new();
        for (k, &li) in slits.iter().enumerate() {
            steps.next(&mut |n| work.charge(n))?;
            let run = union_find::root(&mut parent, k);
            if (0..2).any(|i| !reached.contains(&(run, i))) {
                kept.push(li);
            }
        }
        *slits = kept;
        Ok(())
    }

    /// Whether loop `l` is a slit of no area. On a sphere, a loop out along edges and straight
    /// back ([`slit_path`]): a branched one stays, as in the pin, since a part of it can be the
    /// sphere's seam. On any other surface, a loop that walks edges branching like a tree out
    /// and back (the pin's `walks_a_tree`, #37222), a straight run among them: each edge once
    /// each way, one after another, with no way round among them. A closed edge out and back
    /// (a torus's seam) is a way round. The uses are charged to the work's budget block by block
    /// before they are looked at, its stop asked with each.
    fn encloses_nothing(
        &self,
        l: &[(EdgeId, Sense)],
        sphere: bool,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        if sphere {
            return Ok(slit_path_paid(l, &mut |n| work.charge(n))?.is_some());
        }
        let mut ways: BTreeMap<EdgeId, [usize; 2]> = BTreeMap::new();
        for block in l.chunks(BLOCK) {
            work.charge(block.len())?;
            for &(e, s) in block {
                let [out, back] = ways.entry(e).or_default();
                let way = if s == Sense::Forward { out } else { back };
                if *way > 0 {
                    // Twice the same way: whatever follows, it is none.
                    return Ok(false);
                }
                *way = 1;
            }
        }
        if l.is_empty() || ways.values().any(|w| *w != [1, 1]) {
            return Ok(false);
        }
        let mut met = BTreeSet::new();
        for (k, (&(e, s), &next)) in l.iter().zip(l.iter().cycle().skip(1)).enumerate() {
            if k.is_multiple_of(BLOCK) {
                work.charge(BLOCK.min(l.len() - k))?;
            }
            match self.start_of(next) {
                Some(v) if self.start_of((e, s.reversed())) == Some(v) => met.insert(v),
                _ => return Ok(false),
            };
        }
        // One connected walk: a tree has one vertex more than edges, a way round fewer.
        Ok(met.len() == ways.len() + 1)
    }

    /// Leave the inner slits `inner` (loop indices, from [`Self::inner_slits`]) out of face
    /// `fi` and of the body, all at once ([`Self::drop_slit`]).
    pub(super) fn drop_inner_slits(
        &mut self,
        fi: usize,
        inner: &[usize],
        work: &mut Work<'_>,
    ) -> Result<()> {
        let gone = self.slit_edges(fi, inner);
        self.drop_slit(fi, &gone, work)
    }

    /// The edges of face `fi`'s loops `inner` (by index).
    fn slit_edges(&self, fi: usize, inner: &[usize]) -> BTreeSet<EdgeId> {
        let Some(f) = self.faces.get(fi) else {
            return BTreeSet::new();
        };
        inner
            .iter()
            .filter_map(|&li| f.loops.get(li))
            .flatten()
            .map(|&(e, _)| e)
            .collect()
    }

    /// The number of uses in every face's loops of each edge of `of`: one scan of the body's
    /// loops, charged to the work's budget, after a check of its stop.
    pub(super) fn uses_of(
        &self,
        of: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<BTreeMap<EdgeId, usize>> {
        work.charge(
            self.faces
                .iter()
                .map(|f| f.loops.iter().map(Vec::len).sum::<usize>())
                .sum(),
        )?;
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for block in self
            .faces
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|l| l.chunks(BLOCK))
        {
            // Paid for above: only the stop is asked.
            work.charge(0)?;
            for &(e, _) in block {
                if of.contains(&e) {
                    *uses.entry(e).or_default() += 1;
                }
            }
        }
        Ok(uses)
    }

    /// Whether loop `l` has a vertex at a pole of `surface` or an edge through one
    /// ([`through_pole`]).
    fn through_a_pole(&self, l: &[(EdgeId, Sense)], surface: &Surface) -> bool {
        let ps: Vec<Point3> = poles(surface).iter().map(|p| p.point).collect();
        let reach = self.allowance();
        l.iter().any(|&(e, s)| {
            self.start_of((e, s))
                .and_then(|v| self.point_of(v))
                .is_some_and(|p| ps.iter().any(|&q| (p - q).length() <= reach))
                || self.edge_in(e).is_some_and(|x| {
                    let eps = 1e-9 * x.interval.length();
                    through_pole(x, surface, &ps, reach, eps).is_some()
                })
        })
    }

    /// Whether loop `l` (about the natural normal) runs clockwise on `surface`, round a patch
    /// it holds as a hole: judged on its exact pcurves as the reader judges every face
    /// ([`FaceRecord::is_bounded_region`]). `false` where they are not written.
    fn clockwise(
        &self,
        surface: &Surface,
        l: &[(EdgeId, Sense)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        Ok(self.region(surface, &[l.to_vec()], work)? == Some(false))
    }

    /// Leave the slit edges `gone` out of face `fi` and of the body, with the vertices only
    /// they used (the pin's `drop_inner_slits`): a slit inside a face is no valid bound (the
    /// check's `Finding::Slit`). Each edge of `gone` has no use but its two along its slit
    /// ([`Self::inner_slits`]). One pass over the edges, the loops and the vertices, charged to
    /// the work's budget after a check of its stop; one [`Note::SlitDropped`] for the face.
    pub(super) fn drop_slit(
        &mut self,
        fi: usize,
        gone: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<()> {
        if gone.is_empty() {
            return Ok(());
        }
        let loops: usize = self
            .faces
            .iter()
            .map(|f| f.loops.iter().map(Vec::len).sum::<usize>())
            .sum();
        work.charge(self.edges.len() + self.by_ends.len() + loops + self.vertices.len())?;
        // Each kept edge's new index, and the ends of those that go.
        let mut moved: Vec<Option<usize>> = Vec::with_capacity(self.edges.len());
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        let mut kept = 0;
        for e in &self.edges {
            if gone.contains(&e.id) {
                moved.push(None);
                ends.extend(e.ends);
            } else {
                moved.push(Some(kept));
                kept += 1;
            }
        }
        self.edges.retain(|e| !gone.contains(&e.id));
        for &id in gone {
            self.draft.remove_edge(id);
        }
        for list in self.by_ends.values_mut() {
            *list = list
                .iter()
                .filter_map(|&i| moved.get(i).copied().flatten())
                .collect();
        }
        self.by_ends.retain(|_, l| !l.is_empty());
        self.edge_at.retain(|_, (e, _)| !gone.contains(e));
        for f in &mut self.faces {
            for l in &mut f.loops {
                l.retain(|(u, _)| !gone.contains(u));
            }
            f.loops.retain(|l| !l.is_empty());
            f.given.retain(|g| !gone.contains(&g.0));
        }
        for e in &self.edges {
            for v in e.ends {
                ends.remove(&v);
            }
        }
        for f in &self.faces {
            for v in &f.points {
                ends.remove(v);
            }
        }
        let freed: BTreeSet<VertexId> = ends
            .into_iter()
            .filter(|&v| self.draft.remove_vertex(v).is_some())
            .collect();
        if !freed.is_empty() {
            self.vertices.retain(|x| !freed.contains(&x.1));
            self.vertex_at.retain(|_, s| !freed.contains(&s.0));
            self.local.retain(|s| !freed.contains(&s.0));
        }
        if let Some(f) = self.faces.get(fi) {
            self.notes.push(Note::SlitDropped {
                face: f.entity,
                edges: gone.len(),
            });
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
pub(super) mod tests {
    use std::collections::BTreeMap;
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Sphere, Surface};

    use super::super::super::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
    use super::super::{BLOCK, BuildError, Result, Walk, Work};
    use super::{ParamAxis, SplineRead};
    use crate::import::Note;
    use crate::{ShellRole, SolidOrSheet, Uncertainty};

    /// The spline of a sphere of radius 5 closed at its two poles, with a rim that goes round no
    /// pole and, as a bound of its own, the meridian from pole to pole out and back: the seam
    /// pass keeps the meridian's edge, whichever of the spline's parameters goes round, and
    /// says no [`Note::SlitDropped`]. The spline cut at its equator has one pole: there a slit
    /// from the rim's plane up is left out, with its face and its one edge told. Asked of the
    /// pass alone; the bodies are read in `tests/analytic.rs`.
    #[test]
    fn a_meridian_from_pole_to_pole_is_kept_whichever_parameter_goes_round() {
        let (o, r) = (Point3::ORIGIN, Length::from_mm(5.0));
        let [x, y, z] =
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|[x, y, z]| Vec3::new(x, y, z));
        let ball = Sphere::new(Frame::new(o, z, x).unwrap(), r, Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let net = |v0: f64| {
            let part = Extent2d::from_bounds(0.0, v0, 1.0, 1.0).unwrap();
            ball.to_nurbs(&part).unwrap().with_periods()
        };
        let (whole, half) = (net(0.0), net(0.5));
        for (what, n, from, dropped) in [
            ("round u", whole.clone(), -5.0_f64, false),
            ("round v", whole.swapped(), -5.0, false),
            ("one pole", half, 3.0, true),
        ] {
            let doc = Document::default();
            let mut asm = Assembler::new(
                &doc,
                SolidOrSheet::Sheet,
                Uncertainty::Stated(1e-6),
                crate::ProvedTo::Document,
                vec![ShellSpec {
                    entity: 1,
                    role: ShellRole::Outer,
                    reversed: false,
                }],
                None,
            );
            let mut edge = |key: u64, at: Frame, r: f64, ends: [Point3; 2]| {
                let [start, end] = if ends[0] == ends[1] {
                    let v = asm.add_vertex(key, ends[0]).unwrap();
                    [v, v]
                } else {
                    [
                        asm.add_vertex(key, ends[0]).unwrap(),
                        asm.add_vertex(key + 1, ends[1]).unwrap(),
                    ]
                };
                let k = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
                let spec = EdgeSpec {
                    entity: key,
                    curve_entity: key + 1000,
                    curve: Curve::Circle(k),
                    start,
                    end,
                    same_sense: true,
                };
                asm.add_edge(spec, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
            };
            // On the side of -x, above the equator: 4.8 from the centre, so 1.4 across.
            let (c, rim_r) = (Vec3::new(-0.6, 0.0, 0.8), 1.4);
            let at = o + c * 4.8;
            let start = at + y * rim_r;
            let rim = edge(10, Frame::new(at, c, y).unwrap(), rim_r, [start; 2]);
            // In the plane y = 0 on the side of +x, up to the north pole.
            let low = Point3::new((25.0 - from * from).sqrt(), 0.0, from);
            let up = Frame::new(o, y * -1.0, x).unwrap();
            let (e, s) = edge(20, up, 5.0, [low, Point3::new(0.0, 0.0, 5.0)]);
            let bound = |uses| BoundSpec {
                uses,
                outer: false,
                pcurves: Vec::new(),
            };
            asm.add_face(FaceSpec {
                entity: 7,
                shell: 0,
                surface: Surface::Nurbs(Arc::new(n)),
                natural: what != "round v",
                bounds: vec![bound(vec![rim]), bound(vec![(e, s), (e, s.reversed())])],
                points: Vec::new(),
            });
            // Whether the face then gets a seam is not asked here.
            let _ = asm.seams(&mut Budget::unlimited(), &Stop::new());
            let kept = asm.edge_in(e).is_some();
            let told: Vec<(u64, usize)> = asm
                .notes
                .iter()
                .filter_map(|n| match n {
                    Note::SlitDropped { face, edges } => Some((*face, *edges)),
                    _ => None,
                })
                .collect();
            assert_eq!(kept, !dropped, "{what}");
            let want: &[(u64, usize)] = if dropped { &[(7, 1)] } else { &[] };
            assert_eq!(told, want, "{what}");
        }
    }

    /// Whether the seam pass takes the meridian from pole to pole for the seam of the face of
    /// [`a_meridian_from_pole_to_pole_is_kept_whichever_parameter_goes_round`]'s whole sphere,
    /// its rim a loop beside it, with a `VERTEX_LOOP` at `point` and, where `second`, another
    /// slit from the equator at +y half way up.
    fn takes_the_seam(round_v: bool, point: Option<Point3>, second: bool) -> bool {
        let (o, r) = (Point3::ORIGIN, Length::from_mm(5.0));
        let [x, y, z] =
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|[x, y, z]| Vec3::new(x, y, z));
        let ball = Sphere::new(Frame::new(o, z, x).unwrap(), r, Sense::Forward).unwrap();
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let net = Surface::Sphere(ball).to_nurbs(&all).unwrap().with_periods();
        let doc = Document::default();
        let mut asm = Assembler::new(
            &doc,
            SolidOrSheet::Sheet,
            Uncertainty::Stated(1e-6),
            crate::ProvedTo::Document,
            vec![ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            }],
            None,
        );
        let mut edge = |key: u64, at: Frame, r: f64, [a, b]: [Point3; 2]| {
            let start = asm.add_vertex(key, a).unwrap();
            let end = if a == b {
                start
            } else {
                asm.add_vertex(key + 1, b).unwrap()
            };
            let k = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
            let spec = EdgeSpec {
                entity: key,
                curve_entity: key + 1000,
                curve: Curve::Circle(k),
                start,
                end,
                same_sense: true,
            };
            asm.add_edge(spec, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let c = Vec3::new(-0.6, 0.0, 0.8);
        let at = o + c * 4.8;
        let rim = edge(10, Frame::new(at, c, y).unwrap(), 1.4, [at + y * 1.4; 2]);
        let up = Frame::new(o, y * -1.0, x).unwrap();
        let (seam, s) = edge(20, up, 5.0, [o - z * 5.0, o + z * 5.0]);
        let mut loops = vec![vec![rim], vec![(seam, s), (seam, s.reversed())]];
        if second {
            let half = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
            let up = Frame::new(o, x, y).unwrap();
            let (e, s) = edge(30, up, 5.0, [o + y * 5.0, o + y * half + z * half]);
            loops.insert(1, vec![(e, s), (e, s.reversed())]);
        }
        let points = point
            .map(|p| asm.add_vertex(40, p).unwrap().id())
            .into_iter()
            .collect();
        asm.add_face(FaceSpec {
            entity: 7,
            shell: 0,
            surface: Surface::Nurbs(Arc::new(if round_v { net.swapped() } else { net })),
            natural: !round_v,
            bounds: loops
                .into_iter()
                .map(|uses| BoundSpec {
                    uses,
                    outer: false,
                    pcurves: Vec::new(),
                })
                .collect(),
            points,
        });
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        asm.seam_slit_outer(0, &mut work).unwrap();
        let f = &asm.faces[0];
        f.marked && f.loops[0].first().is_some_and(|u| u.0 == seam)
    }

    /// A spline's seam is taken beside a rim alone, beside a point at a pole, and beside another
    /// slit clear of it. A point anywhere else on the face declines it: on the seam, a hair
    /// (0.01 mm) off it, or far from it.
    #[test]
    fn a_splines_seam_is_declined_beside_a_point_off_its_poles() {
        for round_v in [false, true] {
            let at = |x: f64, y: f64, z: f64| Some(Point3::new(x, y, z));
            assert!(takes_the_seam(round_v, None, false), "{round_v}");
            assert!(takes_the_seam(round_v, None, true), "{round_v}");
            assert!(takes_the_seam(round_v, at(0.0, 0.0, 5.0), false));
            for p in [
                at(5.0, 0.0, 0.0),
                at((25.0_f64 - 1e-4).sqrt(), 0.01, 0.0),
                at(0.0, 5.0, 0.0),
            ] {
                assert!(!takes_the_seam(round_v, p, false), "{round_v} {p:?}");
            }
        }
    }

    /// The slits [`Assembler::inner_slits`] takes out of the face of
    /// [`a_meridian_from_pole_to_pole_is_kept_whichever_parameter_goes_round`]'s whole sphere, by
    /// loop index once the seam pass has looked for its seam: the rim first, then a slit for each
    /// of `slits` along the meridian so many degrees round from x, between two heights in degrees.
    /// Ends at one place are one vertex. With `marked`, the first slit is the outer bound and so
    /// the first loop; with `shared`, another face runs its edge.
    fn left_out(round_v: bool, slits: &[(i32, [i32; 2])], how: [bool; 2]) -> Vec<usize> {
        left_out_within(round_v, slits, how, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// [`left_out`] within `budget` and until `stop`.
    fn left_out_within(
        round_v: bool,
        slits: &[(i32, [i32; 2])],
        how: [bool; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<usize>> {
        let mut work = Work::new(budget, stop);
        with_slits(round_v, 0, slits, how, |asm| classed(asm, &mut work))
    }

    /// The inner slits of face 0, as the seam pass asks for them.
    fn classed(asm: &mut Assembler<'_>, work: &mut Work<'_>) -> Result<Vec<usize>> {
        let spline = asm.seam_slit_outer(0, work)?;
        asm.inner_slits(0, spline, work)
    }

    /// `run` on what holds the face of [`left_out`], its net with `more` knots each way.
    pub(in crate::assemble::seam) fn with_slits<R>(
        round_v: bool,
        more: u32,
        slits: &[(i32, [i32; 2])],
        [marked, shared]: [bool; 2],
        run: impl FnOnce(&mut Assembler<'_>) -> R,
    ) -> R {
        let (o, r) = (Point3::ORIGIN, Length::from_mm(5.0));
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
        let ball = Sphere::new(Frame::new(o, z, x).unwrap(), r, Sense::Forward).unwrap();
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut net = Surface::Sphere(ball).to_nurbs(&all).unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (lo, hi) = net.knot_vector(axis).ends();
            for k in 0..more {
                // Off the knots there are, at quarters.
                let at = (f64::from(k) + 0.37) / f64::from(more);
                net = net.insert_knot(axis, lo + (hi - lo) * at, 1).unwrap();
            }
        }
        let net = net.with_periods();
        let net = Arc::new(if round_v { net.swapped() } else { net });
        let doc = Document::default();
        let mut asm = Assembler::new(
            &doc,
            SolidOrSheet::Sheet,
            Uncertainty::Stated(1e-6),
            crate::ProvedTo::Document,
            vec![ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            }],
            None,
        );
        let mut edge = |key: u64, at: Frame, r: f64, ends: [(u64, Point3); 2]| {
            let [start, end] = ends.map(|(key, p)| asm.add_vertex(key, p).unwrap());
            let k = Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap();
            let spec = EdgeSpec {
                entity: key,
                curve_entity: key + 1000,
                curve: Curve::Circle(k),
                start,
                end,
                same_sense: true,
            };
            asm.add_edge(spec, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let c = Vec3::new(-0.6, 0.0, 0.8);
        let at = o + c * 4.8;
        let rim = Frame::new(at, c, y).unwrap();
        let mut loops = vec![vec![edge(10, rim, 1.4, [(11, at + y * 1.4); 2])]];
        for (key, &(turn, ends)) in (20..).zip(slits) {
            let (s, c) = fmath::sin_cos(f64::from(turn).to_radians());
            let out = Vec3::new(c, s, 0.0);
            let ends = ends.map(|t| match t {
                -90 => (100, o - z * 5.0),
                90 => (101, o + z * 5.0),
                _ => {
                    let (up, along) = fmath::sin_cos(f64::from(t).to_radians());
                    let key = u64::try_from(1000 * turn + t + 500).unwrap();
                    (key, o + out * (5.0 * along) + z * (5.0 * up))
                }
            });
            let up = Frame::new(o, Vec3::new(s, -c, 0.0), out).unwrap();
            let (e, s) = edge(key, up, 5.0, ends);
            loops.push(vec![(e, s), (e, s.reversed())]);
        }
        let other = shared.then(|| loops[1].clone());
        if marked {
            loops.swap(0, 1);
        }
        for (entity, loops) in [(7, Some(loops)), (8, other.map(|l| vec![l]))] {
            let Some(loops) = loops else { continue };
            let bound = |(i, uses)| BoundSpec {
                uses,
                outer: marked && i == 0,
                pcurves: Vec::new(),
            };
            asm.add_face(FaceSpec {
                entity,
                shell: 0,
                surface: Surface::Nurbs(Arc::clone(&net)),
                natural: !round_v,
                bounds: (0..).zip(loops).map(bound).collect(),
                points: Vec::new(),
            });
        }
        run(&mut asm)
    }

    /// Every use and every net is paid for before it is looked at, and the stop is heard on the way,
    /// through the seam pass itself: for a walk of 10,740 uses, each edge out and back, that is no slit
    /// as it leaps from one meridian to the next; for the seam with 1,790 slits beside it; and for the
    /// seam of a net of 100 more knots each way, closed round `v`, which is copied. A grant short of
    /// what telling the slits takes ends in [`BuildError::Exhausted`], and a stop set at any look on the way in
    /// [`BuildError::Cancelled`].
    #[test]
    fn slits_are_paid_for_before_they_are_told() {
        let up = |turn: i32| (-90..89).map(move |t| (turn, [t, t + 1]));
        let long: Vec<_> = (0..30).flat_map(|k| up(5 * k)).collect();
        let seam = [(0, [-90, 90])];
        let many: Vec<_> = (1..11).flat_map(|k| up(5 * k)).chain(seam).collect();
        let few = [(0, [-90, 90]), (60, [-20, 30])];
        for (what, round_v, more, slits, walk, least, gone) in [
            ("late", false, 0, &long[..], true, 10_740, 0),
            ("many", true, 0, &many, false, 2 * 2 * 1_790, 1_790),
            ("dense", true, 100, &few, false, 2 * 100 * 100, 1),
        ] {
            let on_face = |run: &mut dyn FnMut(&mut Assembler<'_>)| {
                with_slits(round_v, more, slits, [false; 2], |asm| {
                    if walk {
                        let loops = &mut asm.faces[0].loops;
                        let out: Vec<_> = loops.drain(1..).map(|l| l[0]).collect();
                        let back = out.iter().rev().map(|&(e, s)| (e, s.reversed()));
                        loops.push(out.iter().copied().chain(back).collect());
                    }
                    run(asm);
                });
            };
            let (mut paid, mut looks) = (0, 0);
            on_face(&mut |asm| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                assert_eq!(classed(asm, &mut work).unwrap().len(), gone, "{what}");
                looks = work.looks.0;
                paid = budget.used();
            });
            assert!(paid >= least && looks > 2, "{what}: {paid} {looks}");
            for grant in [0, 1, paid / 2, paid - 1] {
                on_face(&mut |asm| {
                    let (mut budget, stop) = (Budget::new(grant), Stop::new());
                    let out = asm.seam_face(0, &mut Work::new(&mut budget, &stop));
                    let ran_out = matches!(out, Err(BuildError::Exhausted(_)));
                    assert!(ran_out, "{what} {grant} of {paid}: {out:?}");
                });
            }
            for look in [1, 2, looks / 2, looks] {
                on_face(&mut |asm| {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut work = Work::new(&mut budget, &stop);
                    work.looks.1 = Some(look);
                    let out = asm.seam_face(0, &mut work);
                    let heard = matches!(out, Err(BuildError::Cancelled));
                    assert!(heard, "{what} look {look} of {looks}: {out:?}");
                });
            }
        }
    }

    /// The stop is heard within a block of where it is set, in each walk that asks no more budget: the
    /// slits' uses gathered, and asked for their count where every slit's edge is used elsewhere too,
    /// so that none goes.
    #[test]
    fn a_stop_is_heard_in_the_last_walks_too() {
        let slits: Vec<_> = (0..30)
            .flat_map(|k| (-90..89).map(move |t| (5 * k, [t, t + 1])))
            .collect();
        let run = |stop_at: Option<(Walk, usize)>| {
            with_slits(false, 0, &slits, [false, true], |asm| {
                asm.faces[1].loops = asm.faces[0].loops[1..].to_vec();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.walked.1 = stop_at;
                (classed(asm, &mut work), work.walked.0)
            })
        };
        let n = slits.len();
        let all = BTreeMap::from([(Walk::Mine, 2 * n), (Walk::Counted, n)]);
        assert_eq!(run(None), (Ok(Vec::new()), all));
        for (walk, at) in [(Walk::Mine, 100), (Walk::Mine, 5_000), (Walk::Counted, 100)] {
            let (out, walked) = run(Some((walk, at)));
            assert_eq!(out, Err(BuildError::Cancelled), "{walk:?} {at}");
            let here = walked[&walk];
            assert!((at..=at + BLOCK).contains(&here), "{walk:?} {at}: {here}");
            assert_eq!(walked.contains_key(&Walk::Counted), walk == Walk::Counted);
        }
    }

    /// A rim of an odd number of uses is no slit by that alone. It is not read or copied before a slit
    /// is paid for, nor where no slit goes from pole to pole; where one does, it is read then. The
    /// `VERTEX_LOOP`s are paid for before they are looked at.
    #[test]
    fn a_long_rim_is_not_read_before_it_is_needed() {
        const LONG: usize = 2 * BLOCK + 1;
        let run = |slit: [i32; 2], points: usize, grant: u64| {
            with_slits(false, 0, &[(0, slit)], [false; 2], |asm| {
                let of = asm.faces[0].loops[0][0];
                asm.faces[0].loops[0] = vec![of; LONG];
                let pole = asm.start_of(asm.faces[0].loops[1][0]).unwrap();
                asm.faces[0].points = vec![pole; points];
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                let out = asm.seam_slit_outer(0, &mut work);
                let (looks, walked) = (work.looks.0, work.walked.0);
                (out, looks, walked, budget.used())
            })
        };
        let (out, looks, walked, _) = run([-90, 90], 0, 0);
        assert!(matches!(out, Err(BuildError::Exhausted(_))), "{out:?}");
        assert!(looks <= 2 && walked.is_empty(), "{looks} {walked:?}");
        let (out, _, walked, _) = run([-90, 30], 0, 1 << 40);
        assert!(matches!(out, Ok(SplineRead::Closed(_))), "{out:?}");
        assert!(walked.is_empty(), "{walked:?}");
        let (out, _, walked, _) = run([-90, 90], 0, 1 << 40);
        assert_eq!(out, Ok(SplineRead::Seamed));
        assert_eq!(
            walked,
            BTreeMap::from([(Walk::Rims, LONG), (Walk::Loops, 1)])
        );

        let (out, _, walked, paid) = run([-90, 30], LONG, 1 << 40);
        assert!(matches!(out, Ok(SplineRead::Closed(_))), "{out:?}");
        assert_eq!(walked, BTreeMap::from([(Walk::Points, LONG)]));
        let (out, _, walked, _) = run([-90, 30], LONG, paid - 1);
        assert!(matches!(out, Err(BuildError::Exhausted(_))), "{out:?}");
        assert_eq!(walked, BTreeMap::from([(Walk::Points, 2 * BLOCK)]));
    }

    /// Each of many columns that a rim round the pole crosses is held against that rim alone, not
    /// against the other columns, wherever the rim stands among them: twice as many cost twice as
    /// much. A stop on the way, at the last of them too, ends it as one, and so does the budget's end:
    /// neither is told as a face with no seam.
    #[test]
    fn a_column_is_held_against_the_rims_alone() {
        let run = |n: usize, last: bool, stop_at: Option<usize>, grant: u64| {
            let slits: Vec<_> = (0..60).map(|k| (5 * k, [-90, 90])).collect();
            with_slits(false, 0, &slits, [false; 2], |asm| {
                // The circle 45 degrees up.
                let h = 5.0 * fmath::sin_cos(45.0_f64.to_radians()).0;
                let at = Point3::ORIGIN + Vec3::Z * h;
                let v = asm.add_vertex(9_000, at + Vec3::X * h).unwrap();
                let round = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let round = Circle::new(round, Length::from_mm(h), Sense::Forward).unwrap();
                let spec = EdgeSpec {
                    entity: 9_001,
                    curve_entity: 9_002,
                    curve: Curve::Circle(round),
                    start: v,
                    end: v,
                    same_sense: true,
                };
                let rim = asm
                    .add_edge(spec, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                let loops = &mut asm.faces[0].loops;
                let columns: Vec<_> = loops.drain(..).skip(1).collect();
                loops.extend(columns.into_iter().cycle().take(n));
                loops.insert(if last { n } else { 0 }, vec![rim]);
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.walked.1 = stop_at.map(|at| (Walk::Loops, at));
                let out = asm.seam_slit_outer(0, &mut work);
                let walked = work.walked.0;
                (out, walked, budget.used())
            })
        };
        for last in [false, true] {
            let [one, two] = [40, 80].map(|n| {
                let (out, walked, paid) = run(n, last, None, 1 << 40);
                assert!(matches!(out, Ok(SplineRead::Closed(_))), "{out:?}");
                let each = BTreeMap::from([(Walk::Loops, n), (Walk::Rims, n)]);
                assert_eq!(walked, each, "rim last {last}");
                paid
            });
            assert!(two <= 2 * one, "rim last {last}: {one} {two}");
            for at in [1, 20, 40] {
                let (out, walked, _) = run(40, last, Some(at), 1 << 40);
                assert_eq!(out, Err(BuildError::Cancelled), "rim last {last}, {at}");
                assert_eq!(walked[&Walk::Loops], at, "rim last {last}");
            }
            for grant in [one / 2, one - 1] {
                let (out, ..) = run(40, last, None, grant);
                assert!(matches!(out, Err(BuildError::Exhausted(_))), "{out:?}");
            }
        }
    }

    /// Slits that hang together in long chains are looked at once each: ten chains cost at most ten
    /// times the work of one, whether each could be the seam (it stays) or ends short of a pole (it goes).
    /// The budget's end and the stop are heard.
    #[test]
    fn a_long_chain_of_slits_costs_what_it_is_long() {
        // From one pole up each of `n` meridians in steps of a degree to `last`.
        let chains = |n: i32, last: i32| -> Vec<(i32, [i32; 2])> {
            let up = |turn| (-90..last).map(move |t| (turn, [t, t + 1]));
            (0..n).flat_map(|k| up(5 * k)).collect()
        };
        for (last, stays) in [(90, true), (89, false)] {
            let [few, many] = [1, 10].map(|n| {
                let slits = chains(n, last);
                let mut budget = Budget::new(1 << 40);
                let gone = left_out_within(false, &slits, [false; 2], &mut budget, &Stop::new());
                let gone = gone.unwrap().len();
                assert_eq!(gone, if stays { 0 } else { slits.len() });
                budget.used()
            });
            assert!(few > 0 && many <= 10 * few, "{few} {many}");
            let slits = chains(1, last);
            let out = left_out_within(
                false,
                &slits,
                [false; 2],
                &mut Budget::new(100),
                &Stop::new(),
            );
            assert!(matches!(out, Err(BuildError::Exhausted(_))), "{out:?}");
            let stop = Stop::new();
            stop.set();
            let out = left_out_within(false, &slits, [false; 2], &mut Budget::unlimited(), &stop);
            assert!(matches!(out, Err(BuildError::Cancelled)), "{out:?}");
        }
    }

    /// Which slits go from a spline closed at two poles, beside a rim round a point at -x: one that
    /// cannot be the seam, alone or with those it meets, and any beside the seam. One that runs
    /// from pole to pole but crosses the rim stays, and so do two that meet and together run so,
    /// and one whose edge another face runs too. A slit that meets another at a pole alone is not
    /// joined to it.
    #[test]
    fn a_slit_goes_from_a_closed_spline_unless_it_could_be_the_seam() {
        for round_v in [false, true] {
            let plain = [false, false];
            let pieces = &[(60, [-90, 10]), (60, [10, 90])][..];
            for (what, slits, how, gone) in [
                ("part of the way", &[(60, [-20, 30])][..], plain, &[1][..]),
                ("up to a pole", &[(60, [10, 90])], plain, &[1]),
                ("across the rim", &[(180, [-90, 90])], plain, &[]),
                ("in two pieces", pieces, plain, &[]),
                ("in two pieces, one marked", pieces, [true, false], &[]),
                (
                    "in four pieces, in no order",
                    &[
                        (60, [30, 70]),
                        (60, [-90, -40]),
                        (60, [70, 90]),
                        (60, [-40, 30]),
                    ],
                    plain,
                    &[],
                ),
                (
                    "in three pieces, short of a pole",
                    &[(60, [30, 70]), (60, [-90, -40]), (60, [-40, 30])],
                    plain,
                    &[1, 2, 3],
                ),
                (
                    "two that meet the seam at its poles",
                    &[(120, [-90, 5]), (60, [10, 90]), (0, [-90, 90])],
                    plain,
                    &[2, 3],
                ),
                (
                    "in two apart",
                    &[(60, [-90, 0]), (60, [10, 90])],
                    plain,
                    &[1, 2],
                ),
                (
                    "met at a pole only",
                    &[(60, [10, 90]), (180, [-90, 90])],
                    plain,
                    &[1],
                ),
                ("run elsewhere too", &[(60, [-20, 30])], [false, true], &[]),
                // The seam is moved to the front.
                (
                    "beside the seam",
                    &[(0, [-90, 90]), (60, [-20, 30])],
                    plain,
                    &[2],
                ),
            ] {
                assert_eq!(left_out(round_v, slits, how), gone, "{what}, {round_v}");
            }
            // With neither a seam nor a rim every slit stays.
            let short = [(60, [-90, 0]), (60, [10, 90])];
            let stays = with_slits(round_v, 0, &short, plain, |asm| {
                asm.faces[0].loops.remove(0);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                classed(asm, &mut Work::new(&mut budget, &stop)).unwrap()
            });
            assert!(stays.is_empty(), "{round_v}: {stays:?}");
        }
    }
    /// A spline closed both ways (a torus) has no pole a seam could end at: a slit goes from it as
    /// from any surface, one along the line the spline starts at too, and a circle round the tube
    /// run out and back, which can be a seam of it, stays.
    #[test]
    fn a_slit_goes_from_a_spline_closed_both_ways() {
        let (o, [big, small]) = (Point3::ORIGIN, [10.0, 3.0].map(Length::from_mm));
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
        let ring = Frame::new(o, z, x).unwrap();
        let ring = scx_surface::Torus::new(ring, big, small, Sense::Forward).unwrap();
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let net = Surface::Torus(ring).to_nurbs(&all).unwrap().with_periods();
        for net in [net.swapped(), net] {
            let doc = Document::default();
            let shell = ShellSpec {
                entity: 1,
                role: ShellRole::Outer,
                reversed: false,
            };
            let (kind, zone) = (SolidOrSheet::Sheet, Uncertainty::Stated(1e-6));
            let proved = crate::ProvedTo::Document;
            let mut asm = Assembler::new(&doc, kind, zone, proved, vec![shell], None);
            // Round the tube at x and at y from its outside up, by so many degrees.
            let mut round = |key: u64, out: Vec3, degrees: f64| {
                let tube = Frame::new(o + out * 10.0, out.cross(z), out).unwrap();
                let (s, c) = fmath::sin_cos(degrees.to_radians());
                let end = o + out * (10.0 + 3.0 * c) + z * (3.0 * s);
                let start = asm.add_vertex(key, o + out * 13.0).unwrap();
                let end = if degrees < 360.0 {
                    asm.add_vertex(key + 1, end).unwrap()
                } else {
                    start
                };
                let spec = EdgeSpec {
                    entity: key + 2,
                    curve_entity: key + 3,
                    curve: Curve::Circle(Circle::new(tube, small, Sense::Forward).unwrap()),
                    start,
                    end,
                    same_sense: true,
                };
                asm.add_edge(spec, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
            };
            let back = |(e, s): (super::EdgeId, Sense)| vec![(e, s), (e, s.reversed())];
            let rim = vec![round(10, -x, 360.0)];
            let bounds = [
                rim,
                back(round(20, x, 50.0)),
                back(round(30, y, 360.0)),
                back(round(40, -y, 90.0)),
            ];
            let bound = |uses| BoundSpec {
                uses,
                outer: false,
                pcurves: Vec::new(),
            };
            asm.add_face(FaceSpec {
                entity: 7,
                shell: 0,
                surface: Surface::Nurbs(Arc::new(net)),
                natural: true,
                bounds: bounds.into_iter().map(bound).collect(),
                points: Vec::new(),
            });
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            let read = asm.seam_slit_outer(0, &mut work).unwrap();
            assert_eq!(read, SplineRead::Open);
            assert_eq!(asm.inner_slits(0, read, &mut work).unwrap(), [1, 3]);
        }
    }
}
