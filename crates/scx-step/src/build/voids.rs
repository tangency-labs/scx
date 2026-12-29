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

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_p21::part42::geom as file;
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Param};

use super::uses::{Uses, loop_of};
use super::{BuildError, Result};
use crate::geom;
use crate::skeleton::{boolean, reference, refs};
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

/// An edge's whole curve.
enum Reach {
    /// A line: it lies between the ends of its side.
    Straight,
    /// Points whose hull holds it, with their rounding.
    Hull(Vec<Point3>, f64),
}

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
    /// The body's allowance: how far a point may be off a plane, or past the outer shell's
    /// box, and still be within it (the pin's tolerance of the file).
    tol: f64,
    /// The planes of the surfaces read, and `None` for one that is no plane or cannot be read.
    planes: BTreeMap<u64, Option<Plane>>,
    /// The loops read, and `None` for one that cannot be read here.
    outlines: BTreeMap<u64, Option<Rc<Outline>>>,
    /// The curves read, and `None` for one that cannot be read or has no bounded hull.
    curves: BTreeMap<u64, Option<Reach>>,
    /// Whether a part lies in a plane, once it was asked.
    held: BTreeMap<(Part, PlaneKey), bool>,
    /// The uses of all the body's faces, the flat voids' too.
    uses: &'a Uses,
    /// The uses looked at against a plane, and one for each bound of a loop already known: never
    /// more than the body has.
    asked: usize,
    /// Charged one for each void and each face looked at, and one for each point read or held against
    /// a plane.
    work: &'a mut Budget,
    stop: &'a Stop,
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
            tol,
            planes: BTreeMap::new(),
            outlines: BTreeMap::new(),
            curves: BTreeMap::new(),
            held: BTreeMap::new(),
            uses,
            asked: 0,
            work,
            stop,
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
        self.stop.check().map_err(|_| BuildError::Cancelled)?;
        let points = u64::try_from(points).unwrap_or(u64::MAX);
        self.work.charge(points).map_err(BuildError::Exhausted)
    }

    fn is_flat(&mut self, faces: &[FacePlan]) -> Result<bool> {
        self.charge(1)?;
        let Some(plane) = faces.first().and_then(|f| self.plane(f.surface)) else {
            return Ok(false);
        };
        for f in faces {
            self.charge(1)?;
            if self.plane(f.surface).is_none() || !self.face_in(f.entity, &plane)? {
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
            self.charge(outline.ends.len())?;
            within = outline.ends.iter().all(|&p| on(plane, self.tol, p, 0.0));
            for &c in &outline.curves {
                within = within && self.curve_in(c, plane)?;
            }
        }
        self.held.insert(key, within);
        Ok(within)
    }

    /// [`Voids::face_in`] of the curve `id`, already read. A line lies between the ends of its
    /// side, which are asked themselves.
    fn curve_in(&mut self, id: u64, plane: &Plane) -> Result<bool> {
        let key = (Part::Curve(id), plane_key(plane));
        if let Some(&known) = self.held.get(&key) {
            return Ok(known);
        }
        let (within, points) = match self.curves.get(&id) {
            Some(Some(Reach::Straight)) => (true, 0),
            Some(Some(Reach::Hull(points, rounding))) => {
                let on = |&p: &Point3| on(plane, self.tol, p, *rounding);
                (points.iter().all(on), points.len())
            }
            _ => (false, 0),
        };
        self.charge(points)?;
        self.held.insert(key, within);
        Ok(within)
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
        let outside = connected(&doubled, seeds);
        for (k, distinct) in doubled.into_iter().enumerate() {
            if outside.contains(&k) {
                for (key, face) in distinct {
                    if seen.insert(key) {
                        keep.insert(face);
                    }
                }
            }
        }
        Ok(Some(keep))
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
        let read = self.reader.surface(id).ok()?;
        let (basis, _) = geom::untrimmed(&read);
        let file::Surface::Plane { position } = basis else {
            return None;
        };
        let f = geom::frame(position)?;
        Some((f.origin(), f.z()))
    }

    /// The corners of the face `plan` where it is a triangle the pin's `facet_points` takes:
    /// on a plane, one bound, a loop of three straight sides through three different points.
    fn triangle(&mut self, plan: &FacePlan) -> Result<Option<[Point3; 3]>> {
        self.charge(1)?;
        if self.plane(plan.surface).is_none() {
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
        let straight = |c| matches!(self.curves.get(c), Some(Some(Reach::Straight)));
        Ok(outline
            .corners
            .filter(|[p, q, r]| p != q && q != r && r != p)
            .filter(|_| outline.curves.iter().all(straight)))
    }

    /// The bounds the face `id` lists; `None` where it has no such list.
    fn bounds(&self, id: u64) -> Option<&'a [Param]> {
        let e = self.ex.get(id)?;
        e.record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))?
            .get(1)?
            .as_list()
    }

    /// The loop `id`, read the first time it is asked for; `None` where it cannot be read here.
    fn outline(&mut self, id: u64) -> Result<Option<Rc<Outline>>> {
        if let Some(read) = self.outlines.get(&id) {
            return Ok(read.clone());
        }
        let read = self.read_loop(id).map(Rc::new);
        self.charge(read.as_ref().map_or(1, |o| o.ends.len()))?;
        self.outlines.insert(id, read.clone());
        Ok(read)
    }

    fn read_loop(&mut self, lid: u64) -> Option<Outline> {
        let ex = self.ex;
        let le = ex.get(lid)?;
        let mut curves = BTreeSet::new();
        if let Some(vp) = le.record("VERTEX_LOOP") {
            let ends = vec![self.vertex(reference(lid, vp, 1).ok()?)?];
            let corners = None;
            return Some(Outline {
                ends,
                sides: 1,
                curves,
                corners,
            });
        }
        if let Some(pp) = le.record("POLY_LOOP") {
            let mut pts = refs(lid, pp, 1).ok()?;
            pts.dedup();
            if pts.len() > 1 && pts.first() == pts.last() {
                pts.pop();
            }
            let ends = pts
                .iter()
                .map(|&q| self.point(q))
                .collect::<Option<Vec<_>>>()?;
            let corners = <[Point3; 3]>::try_from(ends.as_slice()).ok();
            return Some(Outline {
                sides: ends.len(),
                ends,
                curves,
                corners,
            });
        }
        let lp = le.record("EDGE_LOOP")?;
        let (mut starts, mut stops) = (Vec::new(), Vec::new());
        for oid in refs(lid, lp, 1).ok()? {
            let oe = ex.get(oid)?;
            let op = oe
                .record("ORIENTED_EDGE")
                .or_else(|| oe.record("SEAM_EDGE"))?;
            let ec = reference(oid, op, 3).ok()?;
            let forward = boolean(oid, op, 4).ok()?;
            let cp = ex.get(ec)?.record("EDGE_CURVE")?;
            let (v1, v2, g) = (
                reference(ec, cp, 1).ok()?,
                reference(ec, cp, 2).ok()?,
                reference(ec, cp, 3).ok()?,
            );
            let (a, b) = (self.vertex(v1)?, self.vertex(v2)?);
            if curves.insert(g) && !self.curves.contains_key(&g) {
                let reach = self.reach(g);
                self.curves.insert(g, reach);
            }
            starts.push(if forward { a } else { b });
            stops.push(if forward { b } else { a });
        }
        let corners = <[Point3; 3]>::try_from(starts.as_slice()).ok();
        let sides = starts.len();
        starts.append(&mut stops);
        Some(Outline {
            ends: starts,
            sides,
            curves,
            corners,
        })
    }

    /// The whole of the curve `id`; `None` where it cannot be read or has no bounded hull.
    fn reach(&mut self, id: u64) -> Option<Reach> {
        let read = self.reader.curve(id).ok()?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        if matches!(curve, Curve::Line(_)) {
            return Some(Reach::Straight);
        }
        whole_hull(&curve).map(|(points, rounding)| Reach::Hull(points, rounding))
    }

    /// Where `VERTEX_POINT` `v` is written.
    fn vertex(&self, v: u64) -> Option<Point3> {
        let at = self
            .ex
            .get(v)?
            .record("VERTEX_POINT")?
            .get(1)?
            .as_ref_id()?;
        self.point(at)
    }

    /// Where `CARTESIAN_POINT` `id` is.
    fn point(&self, id: u64) -> Option<Point3> {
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

/// Points whose hull holds the whole of `curve` (one period of a closed one), with their
/// rounding; `None` for a curve with no bounded domain.
fn whole_hull(curve: &Curve) -> Option<(Vec<Point3>, f64)> {
    let (a, b) = match curve.domain() {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        _ => return None,
    };
    curve.hull_points(a, b)
}

/// The key of a triangle with corners `p` ([`TriangleKey`]).
fn triangle_key(p: [Point3; 3]) -> TriangleKey {
    let mut key = p.map(|q| q.to_array().map(|x| if x == 0.0 { 0 } else { x.to_bits() }));
    key.sort_unstable();
    key
}

/// The voids of `shells` outside the outer shell: those of `seeds`, and every void that
/// shares a whole side with one of them (the pin's `connected_exterior_shells`).
fn connected(shells: &[Vec<(TriangleKey, u64)>], mut seeds: Vec<usize>) -> BTreeSet<usize> {
    let sides = |[a, b, c]: TriangleKey| -> [SideKey; 3] { [[a, b], [a, c], [b, c]] };
    let mut on: BTreeMap<SideKey, Vec<usize>> = BTreeMap::new();
    for (k, faces) in shells.iter().enumerate() {
        for &(t, _) in faces {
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
            for s in sides(t) {
                if let Some(next) = on.remove(&s) {
                    seeds.extend(next);
                }
            }
        }
    }
    chosen
}
