// Written for solidcorex. Apache-2.0.
//! A solid's voids that bound no material, decided from the file before anything of the body
//! is made: a flat sheet written on both sides is left out (the pin's
//! `Assembly::drop_flat_voids`), and doubled triangles that reach outside the outer shell keep
//! their triangles as a sheet (the pin's `assembly::exterior_voids`).
//!
//! What is read here is the file's own data: each face's `PLANE`, its bounds' points, and its
//! edges' curves. A face or bound this cannot read is not flat and not a triangle, so the build
//! reads it as before (and refuses it where it refused it).
//!
//! It is decided before the body's edge uses are counted ([`super::uses`]), as what is left out
//! has none. A file may list one loop for any number of faces, so each loop and each curve is
//! read once, and held against each different plane once. Voids that take more than that limit
//! even so are not looked for further: the body is refused as one of so many uses.
//!
//! All of it is paid for before it is done, a list in blocks of [`REFS_AT_ONCE`]: the build's
//! budget or a stop ends it inside a long loop or hull, and what it ends is no answer about the
//! loop. A curve is decoded only for a loop whose ends all lie in the plane, a surface only where
//! it can be a plane.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_p21::part42::geom as file;
use scx_p21::part42::read::{MAX_GEOM_DEPTH, Reader};
use scx_p21::{Exchange, Instance, Param};

use super::uses::{Uses, loop_of};
use super::{BuildError, Result};
use crate::geom;
use crate::skeleton::{REFS_AT_ONCE, boolean, flat, is_own_plane, reference};
use crate::{FacePlan, ImportedBody, ShellRole};

/// A face's plane: a point of it and its unit normal.
type Plane = (Point3, UnitVec3);

/// A triangle's three corners, each as its coordinates' bits (`-0` as `0`), sorted: one key
/// whichever way round and from whichever corner a file writes the triangle.
type TriangleKey = [[u64; 3]; 3];

/// One side of a triangle: its two corners' keys, sorted.
type SideKey = [[u64; 3]; 2];

/// A loop as written, once for every face it bounds.
struct Outline {
    /// The ends of its sides (the point of a `VERTEX_LOOP`).
    ends: Vec<Point3>,
    /// How many sides it has.
    sides: usize,
    /// The curves its `EDGE_CURVE`s name, each once; a `POLY_LOOP`'s sides are the lines between
    /// its points.
    curves: BTreeSet<u64>,
    /// Its corners, where it has three sides.
    corners: Option<[Point3; 3]>,
}

/// Points whose hull holds the whole of a curve, with their rounding.
type Hull = (Vec<Point3>, f64);

/// A plane as its coordinates' bits: the key of what was held against it.
type PlaneKey = [u64; 6];

/// What is held against a plane, by its id in the file.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Part {
    Face(u64),
    Loop(u64),
    Curve(u64),
}

/// The file's side of the decision: the exchange and a reader of its geometry in the body's
/// units.
pub(super) struct Voids<'a> {
    ex: &'a Exchange,
    reader: Reader<'a>,
    /// What the reader was given of the locally refined curves.
    locals: geom::refined::Locals,
    /// Whether the body is built by the rules of 0.8.0.
    as_in_0_8: bool,
    /// The body's allowance: how far a point may be off a plane, or past the outer shell's
    /// box, and still be within it (the pin's tolerance of the file).
    tol: f64,
    /// The planes of the surfaces read, and `None` for one that is no plane or cannot be read.
    planes: BTreeMap<u64, Option<Plane>>,
    /// The loops read, and `None` for one that cannot be read here.
    outlines: BTreeMap<u64, Option<Rc<Outline>>>,
    /// The curves read, and `None` for one that cannot be read.
    curves: BTreeMap<u64, Option<Rc<Curve>>>,
    /// The hulls made, and `None` for a curve with no bounded one.
    hulls: BTreeMap<u64, Option<Rc<Hull>>>,
    /// The entities whose reading is paid: those of every curve that was read ([`Voids::pay`]).
    paid: BTreeSet<u64>,
    /// Whether a part lies in a plane, once it was asked.
    held: BTreeMap<(Part, PlaneKey), bool>,
    /// The uses of all the body's faces, the flat voids' too.
    uses: &'a Uses,
    /// The uses looked at against a plane, and one for each bound of a loop already known: never
    /// more than the body has.
    asked: usize,
    /// Charged one for each void and each face looked at, and one for each point read or held against
    /// a plane, and for each curve of a loop held against one; for a curve, one for each entity and
    /// each item listed that it is read from, and what [`Curve::walk_hull`] takes.
    work: &'a mut Budget,
    stop: &'a Stop,
    /// What was done, for the tests.
    #[cfg(test)]
    pub(super) seen: Seen,
}

/// What a search did, counted where it is done and not where it is charged.
#[cfg(test)]
#[derive(Debug, Default)]
pub(super) struct Seen {
    /// The surfaces [`Voids::read_plane`] was asked for, each time.
    pub(super) planes: Vec<u64>,
    /// The surfaces decoded.
    pub(super) surfaces: Vec<u64>,
    /// The curves decoded.
    pub(super) curves: Vec<u64>,
    /// The points of loops read.
    pub(super) points: usize,
    /// The points held against a plane.
    pub(super) held: usize,
    /// The curves of loops asked against a plane, known from another loop or not.
    pub(super) asked: usize,
    /// The one of them at which a test has the stop set.
    pub(super) stop_at: Option<usize>,
    /// The entities added to those that are paid.
    pub(super) paid: usize,
}

#[cfg(test)]
impl Seen {
    /// Counts one curve of a loop asked against a plane.
    fn asks(&mut self, stop: &Stop) {
        self.asked += 1;
        if self.stop_at == Some(self.asked) {
            stop.set();
        }
    }
}

impl<'a> Voids<'a> {
    /// Of `body`, whose faces have `uses`, within `tol`, on `work`.
    pub(super) fn new(
        ex: &'a Exchange,
        body: &ImportedBody,
        tol: f64,
        uses: &'a Uses,
        (work, stop): (&'a mut Budget, &'a Stop),
    ) -> Self {
        Self {
            ex,
            reader: Reader::new(ex, body.context.units),
            locals: geom::refined::Locals::default(),
            as_in_0_8: body.source.is_as_in_0_8(),
            tol,
            planes: BTreeMap::new(),
            outlines: BTreeMap::new(),
            curves: BTreeMap::new(),
            hulls: BTreeMap::new(),
            paid: BTreeSet::new(),
            held: BTreeMap::new(),
            uses,
            asked: 0,
            work,
            stop,
            #[cfg(test)]
            seen: Seen::default(),
        }
    }

    /// The indices in `body.shells` of the voids that enclose no volume: a void whose faces
    /// all lie on planes, its every bound within the allowance of the first face's plane (the
    /// pin's `drop_flat_voids` and `is_flat_shell`, #15018: a flat cavity a mesh converter
    /// writes as a sheet on both sides). A planar face whose bounds lie in that plane lies in
    /// it, so the shell bounds no material.
    ///
    /// The pin tests each edge at nine points; here every point of a side is held by its
    /// curve's hull ([`Curve::hull_points`], over the whole curve for a circle, an ellipse or
    /// a B-spline, and the ends for a line), so a side that bulges off the plane between
    /// samples is never read as flat. A curve with no bounded hull is not flat.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`], as [`Voids::charge`];
    /// [`Uses::within`]'s where the voids alone take more uses than the body may have.
    pub(super) fn flat(&mut self, body: &ImportedBody) -> Result<BTreeSet<usize>> {
        let mut flat = BTreeSet::new();
        for (k, s) in body.shells.iter().enumerate().skip(1) {
            if s.role == ShellRole::Void && self.is_flat(&s.faces)? {
                flat.insert(k);
            }
            if self.asked > self.uses.limit() {
                self.uses.within(body.entity)?;
            }
        }
        Ok(flat)
    }

    /// Charges `points` read or held against a plane.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] where the budget runs out, [`BuildError::Cancelled`] once the
    /// stop is set.
    fn charge(&mut self, points: usize) -> Result<()> {
        self.poll()?;
        let points = u64::try_from(points).unwrap_or(u64::MAX);
        self.work.charge(points).map_err(BuildError::Exhausted)
    }

    /// Looks at the stop in a walk that is paid for already.
    ///
    /// # Errors
    ///
    /// [`BuildError::Cancelled`] once the stop is set.
    fn poll(&self) -> Result<()> {
        self.stop.check().map_err(|_| BuildError::Cancelled)
    }

    fn is_flat(&mut self, faces: &[FacePlan]) -> Result<bool> {
        self.charge(1)?;
        let Some(plane) = faces.first().and_then(|f| self.plane(f.surface)) else {
            return Ok(false);
        };
        for f in faces {
            self.charge(1)?;
            if !f.reads || self.plane(f.surface).is_none() || !self.face_in(f.entity, &plane)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether every bound of the face `id` lies within the allowance of `plane`; not where one
    /// cannot be read.
    fn face_in(&mut self, id: u64, plane: &Plane) -> Result<bool> {
        let key = (Part::Face(id), plane_key(plane));
        if let Some(&known) = self.held.get(&key) {
            return Ok(known);
        }
        let bounds = self.bounds(id);
        let mut within = bounds.is_some();
        for bound in bounds.unwrap_or_default() {
            within = match bound.as_ref_id().and_then(|b| loop_of(self.ex, b)) {
                // Past the limit no void is told flat: the body is refused.
                Some(l) => self.loop_in(l, plane)? && self.asked <= self.uses.limit(),
                None => false,
            };
            if !within {
                break;
            }
        }
        self.held.insert(key, within);
        Ok(within)
    }

    /// [`Voids::face_in`] of the loop `id`.
    fn loop_in(&mut self, id: u64, plane: &Plane) -> Result<bool> {
        let key = (Part::Loop(id), plane_key(plane));
        if let Some(&known) = self.held.get(&key) {
            self.asked = self.asked.saturating_add(1);
            self.charge(1)?;
            return Ok(known);
        }
        let mut within = false;
        if let Some(outline) = self.outline(id)? {
            self.asked = self.asked.saturating_add(outline.sides);
            within = self.all_on(&outline.ends, 0.0, plane)?;
            // Those known from another loop cost no more than this: a block is paid before it is
            // asked, and none is once one is off the plane.
            let count = outline.curves.len();
            for (k, &c) in outline.curves.iter().enumerate() {
                if !within {
                    break;
                }
                if k.is_multiple_of(REFS_AT_ONCE) {
                    self.charge(REFS_AT_ONCE.min(count - k))?;
                }
                #[cfg(test)]
                self.seen.asks(self.stop);
                within = self.curve_in(c, plane)?;
            }
        }
        self.held.insert(key, within);
        Ok(within)
    }

    /// [`Voids::face_in`] of the curve `id`. A line lies between the ends of its side, which are
    /// asked themselves.
    fn curve_in(&mut self, id: u64, plane: &Plane) -> Result<bool> {
        let key = (Part::Curve(id), plane_key(plane));
        if let Some(&known) = self.held.get(&key) {
            return Ok(known);
        }
        let within = match self.curve(id)?.as_deref() {
            None => false,
            Some(Curve::Line(_)) => true,
            Some(curve) => match self.hull(id, curve)?.as_deref() {
                None => false,
                Some((points, rounding)) => self.all_on(points, *rounding, plane)?,
            },
        };
        self.held.insert(key, within);
        Ok(within)
    }

    /// Whether every one of `points` is within the allowance of `plane` ([`on`]).
    fn all_on(&mut self, points: &[Point3], rounding: f64, plane: &Plane) -> Result<bool> {
        for some in points.chunks(REFS_AT_ONCE) {
            self.charge(some.len())?;
            #[cfg(test)]
            {
                self.seen.held += some.len();
            }
            if !some.iter().all(|&p| on(plane, self.tol, p, rounding)) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The faces to keep of a solid with voids whose voids are doubled triangles some of which
    /// reach outside its outer shell (the pin's `exterior_void_facets`): a triangulated file
    /// can label faces below its outer shell as a doubled void, which cannot bound a cavity.
    ///
    /// Every face of the outer shell must be a triangle on a plane, and every void a set of
    /// triangles each written exactly twice. A void with a corner past the outer shell's box
    /// (by more than the allowance on each side) is outside it, and so is a void that shares
    /// a whole side with one outside (the outer shell is not in that graph, so it never joins
    /// two voids). The faces kept are the outer shell's triangles and one copy of each of the
    /// outside voids' triangles, each triangle once, in the file's order; `None` where the
    /// body is not of that kind or no void is outside.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`], as [`Voids::charge`].
    pub(super) fn exterior_facets(&mut self, body: &ImportedBody) -> Result<Option<BTreeSet<u64>>> {
        let Some((outer, voids)) = body.shells.split_first() else {
            return Ok(None);
        };
        if outer.role != ShellRole::Outer
            || outer.faces.is_empty()
            || voids.is_empty()
            || voids.iter().any(|v| v.role != ShellRole::Void)
        {
            return Ok(None);
        }
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        let mut seen = BTreeSet::new();
        let mut keep = BTreeSet::new();
        for f in &outer.faces {
            let Some(corners) = self.triangle(f)? else {
                return Ok(None);
            };
            for p in corners {
                for ((lo, hi), x) in lower.iter_mut().zip(&mut upper).zip(p.to_array()) {
                    *lo = lo.min(x);
                    *hi = hi.max(x);
                }
            }
            if seen.insert(triangle_key(corners)) {
                keep.insert(f.entity);
            }
        }
        let tol = self.tol;
        let mut doubled: Vec<Vec<(TriangleKey, u64)>> = Vec::with_capacity(voids.len());
        let mut seeds = Vec::new();
        for v in voids {
            let mut copies = BTreeMap::<TriangleKey, usize>::new();
            let mut distinct = Vec::new();
            let mut outside = false;
            for f in &v.faces {
                let Some(corners) = self.triangle(f)? else {
                    return Ok(None);
                };
                outside |= corners.iter().any(|p| {
                    p.to_array()
                        .into_iter()
                        .zip(lower.into_iter().zip(upper))
                        .any(|(x, (lo, hi))| x + tol < lo - tol || x - tol > hi + tol)
                });
                let key = triangle_key(corners);
                let n = copies.entry(key).or_default();
                *n += 1;
                if *n == 1 {
                    distinct.push((key, f.entity));
                }
            }
            if copies.values().any(|&n| n != 2) {
                return Ok(None);
            }
            if outside {
                seeds.push(doubled.len());
            }
            doubled.push(distinct);
        }
        if seeds.is_empty() {
            return Ok(None);
        }
        for k in self.connected(&doubled, seeds)? {
            for &(key, face) in doubled.get(k).into_iter().flatten() {
                self.poll()?;
                if seen.insert(key) {
                    keep.insert(face);
                }
            }
        }
        Ok(Some(keep))
    }

    /// The voids of `shells` outside the outer shell: those of `seeds`, and every void that
    /// shares a whole side with one of them (the pin's `connected_exterior_shells`). Each triangle
    /// is paid for when it is read, and gone through twice here at most.
    fn connected(
        &self,
        shells: &[Vec<(TriangleKey, u64)>],
        mut seeds: Vec<usize>,
    ) -> Result<BTreeSet<usize>> {
        let sides = |[a, b, c]: TriangleKey| -> [SideKey; 3] { [[a, b], [a, c], [b, c]] };
        let mut on: BTreeMap<SideKey, Vec<usize>> = BTreeMap::new();
        for (k, faces) in shells.iter().enumerate() {
            for &(t, _) in faces {
                self.poll()?;
                for s in sides(t) {
                    on.entry(s).or_default().push(k);
                }
            }
        }
        let mut chosen = BTreeSet::new();
        while let Some(k) = seeds.pop() {
            if !chosen.insert(k) {
                continue;
            }
            for &(t, _) in shells.get(k).into_iter().flatten() {
                self.poll()?;
                for s in sides(t) {
                    if let Some(next) = on.remove(&s) {
                        seeds.extend(next);
                    }
                }
            }
        }
        Ok(chosen)
    }

    /// The plane of the surface `id` where it is a `PLANE` (or a trimmed one): a point of it
    /// and its normal. The face's sense does not matter here. It is read the first time it is asked
    /// for: the reader keeps no surface that it cannot read, and any number of faces may name one.
    fn plane(&mut self, id: u64) -> Option<Plane> {
        if let Some(&known) = self.planes.get(&id) {
            return known;
        }
        let plane = self.read_plane(id);
        self.planes.insert(id, plane);
        plane
    }

    fn read_plane(&mut self, id: u64) -> Option<Plane> {
        #[cfg(test)]
        self.seen.planes.push(id);
        if !self.may_be_plane(id) {
            return None;
        }
        #[cfg(test)]
        self.seen.surfaces.push(id);
        let read = self.reader.surface(id).ok()?;
        let (basis, _) = geom::untrimmed(&read);
        let file::Surface::Plane { position } = basis else {
            return None;
        };
        let f = geom::frame(position)?;
        Some((f.origin(), f.z()))
    }

    /// Whether the surface `id` is written as a `PLANE`, or as one trimmed: any other is none,
    /// whatever its poles, so it is not decoded for that.
    fn may_be_plane(&self, mut id: u64) -> bool {
        for _ in 0..=MAX_GEOM_DEPTH {
            match self.ex.get(id) {
                Some(e) if !e.is_complex() && e.name() == "PLANE" => return true,
                Some(e) if !e.is_complex() && e.name() == "RECTANGULAR_TRIMMED_SURFACE" => {
                    let Some(basis) = e.params().get(1).and_then(Param::as_ref_id) else {
                        return false;
                    };
                    id = basis;
                }
                _ => return false,
            }
        }
        false
    }

    /// The corners of the face `plan` where it is a triangle the pin's `facet_points` takes:
    /// on a plane, one bound, a loop of three straight sides through three different points.
    fn triangle(&mut self, plan: &FacePlan) -> Result<Option<[Point3; 3]>> {
        self.charge(1)?;
        // A `FACE` of polygons lies on the plane of its corners.
        // It was none to 0.8.0.
        let own = !self.as_in_0_8 && is_own_plane(self.ex, plan);
        if !own && self.plane(plan.surface).is_none() {
            return Ok(None);
        }
        let Some([bound]) = self.bounds(plan.entity) else {
            return Ok(None);
        };
        let Some(only) = bound.as_ref_id().and_then(|b| loop_of(self.ex, b)) else {
            return Ok(None);
        };
        let Some(outline) = self.outline(only)? else {
            return Ok(None);
        };
        let Some(corners) = outline
            .corners
            .filter(|[p, q, r]| p != q && q != r && r != p)
        else {
            return Ok(None);
        };
        for &c in &outline.curves {
            if !matches!(self.curve(c)?.as_deref(), Some(Curve::Line(_))) {
                return Ok(None);
            }
        }
        Ok(Some(corners))
    }

    /// The bounds the face `id` lists; `None` where it has no such list.
    fn bounds(&self, id: u64) -> Option<&'a [Param]> {
        let e = self.ex.get(id)?;
        e.record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .or_else(|| flat(e, |i| self.ex.get(i)))?
            .get(1)?
            .as_list()
    }

    /// The loop `id`, read the first time it is asked for; `None` where it cannot be read here.
    fn outline(&mut self, id: u64) -> Result<Option<Rc<Outline>>> {
        if let Some(read) = self.outlines.get(&id) {
            return Ok(read.clone());
        }
        let read = self.read_loop(id)?.map(Rc::new);
        self.outlines.insert(id, read.clone());
        Ok(read)
    }

    /// The loop `id` as written, each block of its list charged before it is read; `None` where it
    /// cannot be read here.
    fn read_loop(&mut self, id: u64) -> Result<Option<Outline>> {
        self.charge(1)?;
        let Some(e) = self.ex.get(id) else {
            return Ok(None);
        };
        if let Some(p) = e.record("VERTEX_LOOP") {
            let at = reference(id, p, 1).ok().and_then(|v| self.vertex(v));
            return Ok(at.map(|at| Outline {
                ends: vec![at],
                sides: 1,
                curves: BTreeSet::new(),
                corners: None,
            }));
        }
        if let Some(p) = e.record("POLY_LOOP") {
            return self.read_poly(p);
        }
        let Some(list) = e
            .record("EDGE_LOOP")
            .and_then(|p| p.get(1))
            .and_then(Param::as_list)
        else {
            return Ok(None);
        };
        let (mut starts, mut stops) = (Vec::new(), Vec::new());
        let mut curves = BTreeSet::new();
        for some in list.chunks(REFS_AT_ONCE) {
            self.charge(some.len())?;
            for side in some {
                let Some((from, to, curve)) = side.as_ref_id().and_then(|s| self.side(s)) else {
                    return Ok(None);
                };
                starts.push(from);
                stops.push(to);
                curves.insert(curve);
            }
        }
        let corners = <[Point3; 3]>::try_from(starts.as_slice()).ok();
        let sides = starts.len();
        starts.append(&mut stops);
        Ok(Some(Outline {
            ends: starts,
            sides,
            curves,
            corners,
        }))
    }

    /// The `POLY_LOOP` of record `p`: a point listed again right after itself, or last as it is
    /// first, is one corner.
    fn read_poly(&mut self, p: &[Param]) -> Result<Option<Outline>> {
        let Some(list) = p.get(1).and_then(Param::as_list) else {
            return Ok(None);
        };
        let (mut first, mut last) = (None, None);
        let mut ends = Vec::new();
        for some in list.chunks(REFS_AT_ONCE) {
            self.charge(some.len())?;
            for point in some {
                let Some(id) = point.as_ref_id() else {
                    return Ok(None);
                };
                if last == Some(id) {
                    continue;
                }
                let Some(at) = self.point(id) else {
                    return Ok(None);
                };
                first = first.or(Some(id));
                last = Some(id);
                ends.push(at);
            }
        }
        if ends.len() > 1 && first == last {
            ends.pop();
        }
        Ok(Some(Outline {
            sides: ends.len(),
            corners: <[Point3; 3]>::try_from(ends.as_slice()).ok(),
            ends,
            curves: BTreeSet::new(),
        }))
    }

    /// Where the side `id` of an `EDGE_LOOP` starts and stops, and its edge's curve.
    fn side(&mut self, id: u64) -> Option<(Point3, Point3, u64)> {
        let e = self.ex.get(id)?;
        let p = e
            .record("ORIENTED_EDGE")
            .or_else(|| e.record("SEAM_EDGE"))?;
        let edge = reference(id, p, 3).ok()?;
        let forward = boolean(id, p, 4).ok()?;
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let a = self.vertex(reference(edge, p, 1).ok()?)?;
        let b = self.vertex(reference(edge, p, 2).ok()?)?;
        let curve = reference(edge, p, 3).ok()?;
        Some(if forward {
            (a, b, curve)
        } else {
            (b, a, curve)
        })
    }

    /// The curve `id`, paid for and read the first time it is asked for; `None` where it cannot be
    /// read.
    fn curve(&mut self, id: u64) -> Result<Option<Rc<Curve>>> {
        if let Some(read) = self.curves.get(&id) {
            return Ok(read.clone());
        }
        let from = self.pay(id)?;
        #[cfg(test)]
        self.seen.curves.push(id);
        self.locals
            .offer(self.ex, &mut self.reader, id, self.work, self.stop)?;
        let read = self.reader.curve(id).ok();
        if read.is_some() {
            // Of a curve that does not read, what met the nesting limit the reader reads again for the
            // next curve that names it, so its parts are paid again. One by one: what was paid before is
            // not gone through.
            for (k, id) in from.into_iter().enumerate() {
                if k.is_multiple_of(REFS_AT_ONCE) {
                    self.poll()?;
                }
                #[cfg(test)]
                {
                    self.seen.paid += 1;
                }
                self.paid.insert(id);
            }
        }
        let made = read
            .and_then(|read| geom::edge_curve(&read).ok())
            .map(|(curve, _)| Rc::new(curve));
        self.curves.insert(id, made.clone());
        Ok(made)
    }

    /// Charges what the reader takes to read the curve `id`: one for each entity it is made from and
    /// each item one of them lists, but for those already paid. Answers the entities.
    fn pay(&mut self, id: u64) -> Result<BTreeSet<u64>> {
        let ex = self.ex;
        let mut from = BTreeSet::new();
        let mut next = vec![id];
        while let Some(id) = next.pop() {
            if self.paid.contains(&id) || !from.insert(id) {
                continue;
            }
            self.charge(1)?;
            let Some(e) = ex.get(id) else {
                continue;
            };
            for list in e
                .records()
                .iter()
                .flat_map(|r| &r.params)
                .filter_map(Param::as_list)
            {
                for some in list.chunks(REFS_AT_ONCE) {
                    self.charge(some.len())?;
                    for row in some.iter().filter_map(Param::as_list) {
                        self.charge(row.len())?;
                    }
                }
            }
            next.extend(made_from(e));
        }
        Ok(from)
    }

    /// The hull of the whole of `curve`, the curve `id`, made the first time it is asked for; `None`
    /// where it has no bounded one.
    fn hull(&mut self, id: u64, curve: &Curve) -> Result<Option<Rc<Hull>>> {
        if let Some(made) = self.hulls.get(&id) {
            return Ok(made.clone());
        }
        let over = match curve.domain() {
            ParamDomain::Bounded(e) => Some((e.min(), e.max())),
            // one period of a closed one
            ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
            _ => None,
        };
        let mut made = None;
        if let Some((a, b)) = over {
            let (mut points, mut rounding) = (Vec::new(), 0.0_f64);
            let walked = curve.walk_hull(a, b, self.work, self.stop, |some, by| {
                points.extend_from_slice(some);
                rounding = rounding.max(by);
                true
            });
            match walked {
                Ok(Some(true)) => made = Some(Rc::new((points, rounding))),
                Err(CurveError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
                Err(CurveError::Stopped) => return Err(BuildError::Cancelled),
                // No bounded hull; the walk has no other error.
                Ok(_) | Err(_) => {}
            }
        }
        self.hulls.insert(id, made.clone());
        Ok(made)
    }

    /// Where `VERTEX_POINT` `v` is written.
    fn vertex(&mut self, v: u64) -> Option<Point3> {
        let at = self
            .ex
            .get(v)?
            .record("VERTEX_POINT")?
            .get(1)?
            .as_ref_id()?;
        self.point(at)
    }

    /// Where `CARTESIAN_POINT` `id` is.
    fn point(&mut self, id: u64) -> Option<Point3> {
        #[cfg(test)]
        {
            self.seen.points += 1;
        }
        let q = self.reader.point(id).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    }
}

/// Whether `p`, each of its coordinates within `rounding`, is within `tol` of `plane`.
fn on((origin, normal): &Plane, tol: f64, p: Point3, rounding: f64) -> bool {
    (p - *origin).dot(normal.as_vec()).abs() + rounding * 3f64.sqrt() <= tol
}

fn plane_key((origin, normal): &Plane) -> PlaneKey {
    let ([a, b, c], [d, e, f]) = (origin.to_array(), normal.as_vec().to_array());
    [a, b, c, d, e, f].map(f64::to_bits)
}

/// The entities a curve or surface `e` is read from, which may list much: what it trims, moves or
/// sweeps, and for a curve on surfaces those too. A placement or an axis lists next to nothing.
fn made_from(e: &Instance) -> impl Iterator<Item = u64> + '_ {
    let several = match e.name() {
        "TRIMMED_CURVE"
        | "OFFSET_CURVE_3D"
        | "CURVE_REPLICA"
        | "DEFINITIONAL_REPRESENTATION"
        | "SURFACE_OF_REVOLUTION"
        | "SURFACE_OF_LINEAR_EXTRUSION"
        | "OFFSET_SURFACE"
        | "RECTANGULAR_TRIMMED_SURFACE"
        | "SURFACE_REPLICA" => 1,
        "PCURVE"
        | "SURFACE_CURVE"
        | "SEAM_CURVE"
        | "INTERSECTION_CURVE"
        | "BOUNDED_SURFACE_CURVE" => 2,
        _ => 0,
    };
    let given = e
        .params()
        .iter()
        .skip(1)
        .take(if e.is_complex() { 0 } else { several });
    given.flat_map(|p| {
        let listed = p.as_list().unwrap_or_default().iter().take(2);
        p.as_ref_id()
            .into_iter()
            .chain(listed.filter_map(Param::as_ref_id))
    })
}

/// The key of a triangle with corners `p` ([`TriangleKey`]).
fn triangle_key(p: [Point3; 3]) -> TriangleKey {
    let mut key = p.map(|q| q.to_array().map(|x| if x == 0.0 { 0 } else { x.to_bits() }));
    key.sort_unstable();
    key
}
