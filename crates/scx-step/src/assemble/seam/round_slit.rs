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

use scx_brep::{EdgeId, FaceRecord, ShellId, VertexId};
use scx_curve::arcs::Arcs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::UnitVec3;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Sphere, Surface};

use super::about::Perpendicular;
use super::slit::slit_path;
use super::{Assembler, Result, Seam, Work, closed_at_two_poles, poles, revolution, through_pole};
use crate::import::{BuildError, Note, Waits};

/// The most points along a face's slits tried for the upper pole (the pin's
/// `MAX_SLIT_POINTS`).
const MAX_SLIT_POINTS: usize = 12;

/// Where along each slit edge, as a share of its interval, the upper pole is tried, in the
/// pin's order.
const SLIT_SHARES: [f64; 3] = [0.5, 0.25, 0.75];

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
    /// angle about: [`Self::spline_seam_outer`].
    pub(super) fn seam_slit_outer(&mut self, fi: usize, work: &mut Work<'_>) {
        let Some(f) = self.faces.get(fi) else { return };
        if f.loops.len() < 2 {
            return;
        }
        // The surface's two poles and the frame about its axis the seam's angle is read in.
        let surface = f.surface.clone();
        if let Surface::Nurbs(n) = &surface {
            self.spline_seam_outer(fi, n, work);
            return;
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
            return;
        };
        let [south, north] = [south.point, north.point];
        if (south - north).length() <= self.allowance() {
            return;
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
            return;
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
                    .half_meridian(path, sphere, work)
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
            return;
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
    fn spline_seam_outer(&mut self, fi: usize, n: &NurbsSurface<3>, work: &mut Work<'_>) {
        let Some(f) = self.faces.get(fi) else { return };
        let slits: Vec<(usize, Vec<(EdgeId, Sense)>)> = f
            .loops
            .iter()
            .enumerate()
            .filter_map(|(li, l)| slit_path(l).map(|p| (li, p)))
            .collect();
        if slits.is_empty() {
            return;
        }
        let round_v = n.period(ParamAxis::U).is_none() && n.period(ParamAxis::V).is_some();
        let turned = round_v.then(|| Arc::new(n.swapped()));
        let n = turned.as_deref().unwrap_or(n);
        let surface = Surface::Nurbs(turned.clone().unwrap_or_else(|| Arc::new(n.clone())));
        let [south, north] = poles(&surface)[..] else {
            return;
        };
        let ends = [south.point, north.point];
        if (ends[0] - ends[1]).length() <= self.allowance() {
            return;
        }
        let seam = slits.iter().find(|(_, path)| {
            self.runs_between(path, ends)
                && self
                    .column_of(path, &surface, n, work)
                    .is_some_and(|_| self.keeps_clear(fi, path, ends, work))
        });
        let Some(&(seam, _)) = seam else { return };
        let Some(f) = self.faces.get_mut(fi) else {
            return;
        };
        let l = f.loops.remove(seam);
        f.loops.insert(0, l);
        f.marked = true;
        if turned.is_some() {
            f.surface = surface;
            f.natural = !f.natural;
            f.given.clear();
        }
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

    /// Whether every loop of face `fi` that is no slit is proved farther than the allowance from
    /// `path`, a cut from pole to pole ([`scx_curve::Curve::meetings`]): one that goes round
    /// the poles crosses it. A `VERTEX_LOOP` at a pole crosses nothing. One anywhere else declines
    /// the seam: how near `path` it is is not asked, and the face waits for that point anyway
    /// ([`Waits::VertexLoop`]).
    fn keeps_clear(
        &self,
        fi: usize,
        path: &[(EdgeId, Sense)],
        poles: [Point3; 2],
        work: &mut Work<'_>,
    ) -> bool {
        let Some(f) = self.faces.get(fi) else {
            return false;
        };
        let reach = self.allowance();
        let at_a_pole = |p: Point3| poles.iter().any(|q| (p - *q).length() <= reach);
        if !f
            .points
            .iter()
            .all(|&v| self.point_of(v).is_some_and(at_a_pole))
        {
            return false;
        }
        let rims = f.loops.iter().filter(|l| slit_path(l).is_none()).flatten();
        for &(e, _) in rims {
            for &(c, _) in path {
                let (Some(x), Some(y)) = (self.edge_in(e), self.edge_in(c)) else {
                    return false;
                };
                let met = x.curve.meetings(
                    x.interval,
                    &y.curve,
                    y.interval,
                    reach,
                    work.budget,
                    work.stop,
                );
                if !met.is_ok_and(|m| m.proved && m.meets.is_empty()) {
                    return false;
                }
            }
        }
        true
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
    /// included, keeps it). A face of slits alone is left as it is, and so is a surface other
    /// than a sphere closed at two poles, whichever parameter goes round, where a slit can be
    /// the seam. The face's own loops are
    /// looked at first; the body's uses are counted only where it has both a slit and a rim,
    /// for its slits' edges alone, the count charged to the work's budget.
    pub(super) fn inner_slits(&self, fi: usize, work: &mut Work<'_>) -> Result<Vec<usize>> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(Vec::new());
        };
        // Most faces have one loop, and no surface is asked for its poles.
        let sphere = matches!(f.surface, Surface::Sphere(_));
        if f.loops.len() < 2 || (!sphere && closed_at_two_poles(&f.surface)) {
            return Ok(Vec::new());
        }
        let mut slits: Vec<usize> = Vec::new();
        let mut rim = false;
        for (li, l) in f.loops.iter().enumerate() {
            if !self.encloses_nothing(l, sphere) {
                rim |= !l.is_empty();
            } else if li != 0 || !f.marked {
                slits.push(li);
            }
        }
        if slits.is_empty() || !rim {
            return Ok(Vec::new());
        }
        let mine: BTreeSet<EdgeId> = slits
            .iter()
            .filter_map(|&li| f.loops.get(li))
            .flatten()
            .map(|&(e, _)| e)
            .collect();
        let uses = self.uses_of(&mine, work)?;
        let Some(f) = self.faces.get(fi) else {
            return Ok(Vec::new());
        };
        Ok(slits
            .into_iter()
            .filter(|&li| {
                f.loops
                    .get(li)
                    .is_some_and(|l| l.iter().all(|(e, _)| uses.get(e) == Some(&2)))
            })
            .collect())
    }

    /// Whether loop `l` is a slit of no area. On a sphere, a loop out along edges and straight
    /// back ([`slit_path`]): a branched one stays, as in the pin, since a part of it can be the
    /// sphere's seam. On any other surface, a loop that walks edges branching like a tree out
    /// and back (the pin's `walks_a_tree`, #37222), a straight run among them: each edge once
    /// each way, one after another, with no way round among them. A closed edge out and back
    /// (a torus's seam) is a way round.
    fn encloses_nothing(&self, l: &[(EdgeId, Sense)], sphere: bool) -> bool {
        if sphere {
            return slit_path(l).is_some();
        }
        let mut ways: BTreeMap<EdgeId, [usize; 2]> = BTreeMap::new();
        for &(e, s) in l {
            let [out, back] = ways.entry(e).or_default();
            *(if s == Sense::Forward { out } else { back }) += 1;
        }
        if l.is_empty() || ways.values().any(|w| *w != [1, 1]) {
            return false;
        }
        let mut met = BTreeSet::new();
        for (&(e, s), &next) in l.iter().zip(l.iter().cycle().skip(1)) {
            match self.start_of(next) {
                Some(v) if self.start_of((e, s.reversed())) == Some(v) => met.insert(v),
                _ => return false,
            };
        }
        // One connected walk: a tree has one vertex more than edges, a way round fewer.
        met.len() == ways.len() + 1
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
    fn uses_of(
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
        for &(e, _) in self.faces.iter().flat_map(|f| f.loops.iter().flatten()) {
            if of.contains(&e) {
                *uses.entry(e).or_default() += 1;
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
        let one = [l.to_vec()];
        let near = self.near_proofs(surface, &one, work)?;
        let Ok(written) = self
            .draft
            .exact_loops_proved(surface, &one, &near, self.doc)
        else {
            return Ok(false);
        };
        let sides = [ShellId::from_raw(0); 2];
        Ok(
            FaceRecord::new(surface.clone(), sides, written.records).is_bounded_region()
                == Some(false),
        )
    }

    /// Leave the slit edges `gone` out of face `fi` and of the body, with the vertices only
    /// they used (the pin's `drop_inner_slits`): a slit inside a face is no valid bound (the
    /// check's `Finding::Slit`). Each edge of `gone` has no use but its two along its slit
    /// ([`Self::inner_slits`]). One pass over the edges, the loops and the vertices, charged to
    /// the work's budget after a check of its stop; one [`Note::SlitDropped`] for the face.
    fn drop_slit(&mut self, fi: usize, gone: &BTreeSet<EdgeId>, work: &mut Work<'_>) -> Result<()> {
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
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Sphere, Surface};

    use super::super::super::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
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
        let mut work = super::super::Work {
            budget: &mut budget,
            stop: &stop,
        };
        asm.seam_slit_outer(0, &mut work);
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
}
