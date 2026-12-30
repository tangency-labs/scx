// Written for solidcorex. Apache-2.0.
//! What a file states of its tessellated shapes, against the meshes read from them (the CAx-IF
//! practice for 3D tessellated geometry 1.1, section 8).
//!
//! A `tessellated validation property` is of a part (its `PRODUCT_DEFINITION_SHAPE`) or of a
//! `SHAPE_ASPECT` that names some of its tessellated items. It has a value in an item of these
//! names, one or several in a representation:
//! - of triangles: `number of facets` (an `INTEGER_REPRESENTATION_ITEM`), `tessellated surface
//!   area`, `tessellated surface centre point`;
//! - of polylines: `number of segments`, `tessellated curve length`, `tessellated curve centre
//!   point`;
//! - of points: `tessellated point set centre point`;
//! - of all of these: two `bounding box corner point`s.
//!
//! The area and the length are sums over the triangles and segments, and the centres the means
//! of theirs by area and by length. Triangles with no area and segments with no length count as
//! found (sections 8.4.1.1 and 8.4.2.1), and the reader keeps them.
//!
//! A part's values are of its main shape. Where that has nothing a value could be of, they are of
//! the one alternative shape that has.
//! What only construction geometry places is of neither.
//!
//! A total is compared only where all of a shape is there: not where a mesh of it did not read, a
//! mapped item was left out of it ([`ProductTree::lacking`]) or a limit ended the walk
//! ([`ProductTree::meshes_cut`]), as the rest could agree with the file by chance.
//!
//! A mapped item, or the placement of a tessellated item, turns what is far out by the digits its
//! directions are written with. A centre or a box over its limit is then judged by these, as that of
//! a body is ([`Why::FewDigits`]). They change no area and no length.

use std::collections::BTreeMap;

use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use super::assembly::{Placed, rounding};
use super::outcome::{Kind, Value, Why};
use super::sums::{Long, norm};
use super::{
    Figure, Judged, Limits, box_by_digits, by_digits, corners, counted, diagonal, judged_box, near,
    scalar,
};
use crate::products::{LackingShape, ProductTree, World};
use crate::tessellated::{
    ImportedMesh, MAX_CORNERS, MAX_TRIANGLES, PlacedMesh, TessellatedMesh, read_error,
};
use crate::turned::{Digits, scale};

/// The name every tessellated validation property carries.
pub(crate) const NAME: &str = "tessellated validation property";

/// The most triangles, corners and points measured where a part has them through a map (a mapped
/// item, or another length unit): as many as a file has, four times over. Those a part has as
/// they were read are measured once each.
const MAX_MAPPED: usize = 4 * (MAX_TRIANGLES + MAX_CORNERS);

/// What a triangle or a segment smaller than [`TINY`] may lose where a product of it is below the
/// smallest number with all its digits: each of the few products half of the last place there is.
const LOST: f64 = 8.0 * f64::from_bits(1);

/// Far above where [`LOST`] is any part of the rounding, mm² of a triangle's sides and mm of a
/// segment.
const TINY: f64 = 1e-270;

/// What triangles, polylines and points add up to, and how far that may be off by rounding.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sizes {
    /// How many triangles there are.
    pub facets: u64,
    /// Their area.
    area: Long,
    /// Their centres weighted by area, not yet divided.
    by_area: [Long; 3],
    /// The squares of the two sides each triangle is measured by, summed: its area's rounding goes
    /// by them, however thin it is.
    sides: f64,
    /// How many of them have sides, and these below [`TINY`].
    tiny_facets: u64,
    /// How many segments there are.
    segments: u64,
    /// Their length.
    length: Long,
    /// How many of them have a length, and it below [`TINY`].
    tiny_segments: u64,
    /// Their centres weighted by length, not yet divided.
    by_length: [Long; 3],
    /// How many points there are.
    points: u64,
    /// Their sum.
    by_point: [Long; 3],
    /// The box about all.
    hull: Hull3d,
    /// The box about those the file does not hide.
    shown: Hull3d,
    /// How far a point may be from its place in the shape by all of them alike, mm.
    moved: f64,
    /// And by itself, mm.
    each: f64,
    /// What of that is there before the sides are taken, mm: an end of a side is off by it.
    ends: f64,
    /// How far a side may be off by the turn and scale of all, as a part of its length.
    turn: f64,
    /// Whether some of them are stretched one way more than another, and which way is not known:
    /// nothing is of their sizes.
    distorted: bool,
    /// How far the digits of their placements leave open where they are.
    digits: Digits,
}

/// A number and how far it may be off.
type Known = (f64, f64);

#[allow(clippy::cast_precision_loss)] // counts of what was read or is written, far below 2^53
const fn number(n: u64) -> f64 {
    n as f64
}

/// The length of `v`: the plain one where its squares are numbers that say something.
fn length(v: Vec3) -> f64 {
    let plain = v.length();
    if plain > 1e-150 && plain < f64::INFINITY {
        plain
    } else {
        norm(v.to_array())
    }
}

fn add(sums: &mut [Long; 3], v: Vec3) {
    for (sum, x) in sums.iter_mut().zip(v.to_array()) {
        sum.add(x);
    }
}

fn both(mut a: [Long; 3], b: [Long; 3]) -> [Long; 3] {
    for (a, b) in a.iter_mut().zip(b) {
        a.and(b);
    }
    a
}

impl Sizes {
    /// Nothing.
    pub(crate) const NONE: Self = Self {
        facets: 0,
        area: Long::ZERO,
        by_area: [Long::ZERO; 3],
        sides: 0.0,
        tiny_facets: 0,
        segments: 0,
        length: Long::ZERO,
        tiny_segments: 0,
        by_length: [Long::ZERO; 3],
        points: 0,
        by_point: [Long::ZERO; 3],
        hull: Hull3d::EMPTY,
        shown: Hull3d::EMPTY,
        moved: 0.0,
        each: 0.0,
        ends: 0.0,
        turn: 0.0,
        distorted: false,
        digits: Digits::NONE,
    };

    /// Those of the triangles and edge strips on `positions` as written.
    pub(crate) fn of_items<'t>(
        positions: &[Point3],
        triangles: impl IntoIterator<Item = &'t [u32; 3]>,
        strips: impl IntoIterator<Item = &'t [u32]>,
    ) -> Self {
        let mut out = Self::NONE;
        for t in triangles {
            out.triangle(t.map(|i| positions.get(i as usize).copied()), None);
        }
        let read = |i: u32| positions.get(i as usize).copied();
        for strip in strips {
            out.strip(strip, read, None);
        }
        out.shown = out.hull;
        out
    }

    fn strip(&mut self, strip: &[u32], read: impl Fn(u32) -> Option<Point3>, map: Option<&Affine>) {
        for ends in strip.windows(2) {
            if let &[a, b] = ends {
                self.segment([read(a), read(b)], map);
            }
        }
    }

    /// Those of `mesh`, moved by `map` where there is one; `hidden`: the file hides it.
    fn of_mesh(mesh: &TessellatedMesh, hidden: bool, map: Option<&Affine>) -> Self {
        let read = |i: u32| mesh.positions.get(i as usize).copied();
        let at = |i: u32| read(i).map(|p| map.map_or(p, |map| map.apply(p)));
        let mut out = Self::NONE;
        for t in &mesh.triangles {
            out.triangle(t.map(read), map);
        }
        for c in &mesh.curves {
            out.strip(&c.points, read, map);
        }
        for p in mesh.points.iter().flat_map(|p| &p.points) {
            if let Some(p) = at(*p) {
                out.points += 1;
                add(&mut out.by_point, p - Point3::ORIGIN);
                out.hull.add(p);
            }
        }
        if !hidden {
            out.shown = out.hull;
        }
        out
    }

    /// Adds the triangle of `corners`, moved by `map`. Its sides are taken before they are moved:
    /// far out, corners that are apart can come to one place.
    fn triangle(&mut self, corners: [Option<Point3>; 3], map: Option<&Affine>) {
        // A mesh names only points it has, so none is passed over.
        let [Some(a), Some(b), Some(c)] = corners else {
            return;
        };
        let sides = [b - a, c - a];
        let [u, v] = sides.map(|side| map.map_or(side, |map| map.apply_vec(side)));
        let corners = [a, b, c].map(|p| map.map_or(p, |map| map.apply(p)));
        let area = length(u.cross(v)) / 2.0;
        let sum = corners
            .iter()
            .fold(Vec3::ZERO, |sum, p| sum + (*p - Point3::ORIGIN));
        let squares = u.dot(u) + v.dot(v);
        self.facets += 1;
        self.area.add(area);
        self.sides += squares;
        if squares < TINY && sides.iter().all(|&side| side != Vec3::ZERO) {
            self.tiny_facets += 1;
        }
        add(&mut self.by_area, sum * (area / 3.0));
        for p in corners {
            self.hull.add(p);
        }
    }

    /// Adds the segment between `ends`, as [`Self::triangle`] does.
    fn segment(&mut self, ends: [Option<Point3>; 2], map: Option<&Affine>) {
        let [Some(a), Some(b)] = ends else {
            return;
        };
        let along = b - a;
        let length = length(map.map_or(along, |map| map.apply_vec(along)));
        let ends = [a, b].map(|p| map.map_or(p, |map| map.apply(p)));
        self.segments += 1;
        self.length.add(length);
        if length < TINY && along != Vec3::ZERO {
            self.tiny_segments += 1;
        }
        let sum = ends
            .iter()
            .fold(Vec3::ZERO, |sum, p| sum + (*p - Point3::ORIGIN));
        add(&mut self.by_length, sum * (length / 2.0));
        for p in ends {
            self.hull.add(p);
        }
    }

    /// These and `more`.
    pub(crate) fn and(&self, more: &Self) -> Self {
        let sum = |mut a: Long, b: Long| {
            a.and(b);
            a
        };
        Self {
            facets: self.facets.saturating_add(more.facets),
            area: sum(self.area, more.area),
            by_area: both(self.by_area, more.by_area),
            sides: self.sides + more.sides,
            tiny_facets: self.tiny_facets.saturating_add(more.tiny_facets),
            segments: self.segments.saturating_add(more.segments),
            length: sum(self.length, more.length),
            tiny_segments: self.tiny_segments.saturating_add(more.tiny_segments),
            by_length: both(self.by_length, more.by_length),
            points: self.points.saturating_add(more.points),
            by_point: both(self.by_point, more.by_point),
            hull: self.hull.union(more.hull),
            shown: self.shown.union(more.shown),
            moved: self.moved.max(more.moved),
            each: self.each.max(more.each),
            ends: self.ends.max(more.ends),
            turn: self.turn.max(more.turn),
            distorted: self.distorted || more.distorted,
            digits: match (self.empty(), more.empty()) {
                (true, _) => more.digits,
                (_, true) => self.digits,
                _ => self.digits.beside(&more.digits),
            },
        }
    }

    /// Whether there is nothing.
    const fn empty(&self) -> bool {
        self.facets == 0 && self.segments == 0 && self.points == 0
    }

    /// How far a side may be off by the turn and scale of all, as a part of the length found: none
    /// is known where it is not well below the true one.
    fn turned(&self) -> f64 {
        if self.turn < 0.5 {
            self.turn / (1.0 - self.turn)
        } else {
            f64::INFINITY
        }
    }

    /// The area. Eight last places of the sides' squares are more than the differences, the
    /// product and its length take. Two sides off by a part `t` of theirs take at most `t` times
    /// their squares, the product of the two errors with it, as `t` is at most 1. Ends that are
    /// `e` off take `e` times the two sides and twice its square; all sides together are at most
    /// the root of twice their squares and their number.
    pub(crate) fn area(&self) -> Known {
        self.sized(self.by_sides())
    }

    /// `size`, of which nothing is known where all are distorted.
    const fn sized(&self, (size, error): Known) -> Known {
        (size, if self.distorted { f64::INFINITY } else { error })
    }

    /// [`Self::area`] as if none were distorted.
    fn by_sides(&self) -> Known {
        let (n, turned) = (number(self.facets), self.turned());
        let e = (1.0 + turned) * self.ends;
        let sides = (2.0 * self.sides).sqrt() * n.sqrt();
        let error = (8.0 * f64::EPSILON + turned) * self.sides + e * sides + 2.0 * e * e * n;
        (self.area.value(), error + LOST * number(self.tiny_facets))
    }

    /// The length of the curves, as if none were distorted.
    fn curves(&self) -> Known {
        let (length, turned) = (self.length.value(), self.turned());
        let ends = 2.0 * (1.0 + turned) * self.ends * number(self.segments);
        let error = (8.0 * f64::EPSILON + turned) * length + ends;
        (length, error + LOST * number(self.tiny_segments))
    }

    /// The mean of `weighted` by the `weight` it was added up with. What a weight is off moves the
    /// mean by its part of the weight times how large the whole is; the products, their sum and
    /// the division take less than eight last places of the farthest point. Each of the
    /// `products` that were added may lose a last place that does not go by its size.
    fn mean(
        &self,
        weighted: [Long; 3],
        (weight, off): Known,
        products: u64,
    ) -> Option<([f64; 3], f64)> {
        let at = weighted.map(|x| x.value() / weight);
        let hull = self.hull.finish()?;
        let [low, high] = corners(hull);
        let far = norm(low).max(norm(high));
        // Below none of it is known.
        let share = if off < weight {
            off / (weight - off)
        } else {
            f64::INFINITY
        };
        // The rounding is there for each of the three axes. What is lost of a turn counts by how
        // far the point is from the origin, and is in `moved`.
        let error = self.moved + self.each + 16.0 * f64::EPSILON * far;
        // A whole of no size has its centre in it, whatever its parts weigh. So has any other.
        let size = diagonal(hull) + 2.0 * self.each;
        let error = error + if size > 0.0 { share * size } else { 0.0 };
        let error = if self.distorted {
            error + size + 2.0 * self.moved
        } else {
            error
        };
        let error = if products == 0 {
            error
        } else if off < weight {
            error + LOST * (1.0 + (1.0 + far) * number(products) / (weight - off))
        } else {
            f64::INFINITY
        };
        (weight > 0.0).then_some((at, error))
    }

    /// The centre of the area and how far it may be off; `None` for no area.
    pub(crate) fn centre(&self) -> Option<([f64; 3], f64)> {
        self.mean(self.by_area, self.by_sides(), self.facets)
    }

    /// The box about what the file does not hide.
    pub(crate) fn shown(&self) -> Option<Extent3d> {
        self.shown.finish()
    }

    /// Whether there is something a value of `kind` could be of.
    fn has(&self, kind: Kind) -> bool {
        match kind {
            Kind::Facets | Kind::MeshArea | Kind::MeshCentre => self.facets > 0,
            Kind::Segments | Kind::CurveLength | Kind::CurveCentre => self.segments > 0,
            Kind::PointsCentre => self.points > 0,
            // A box is about what the file does not hide.
            _ => self.shown().is_some(),
        }
    }

    /// The file's figure against these.
    fn judged(&self, (kind, stated): Figure, limits: &Limits) -> Judged {
        // The file's own numbers are read as the points are, and a limit goes by one, or by a size
        // found.
        let number_of = |stated: f64, (found, error): Known| {
            let read = read_error(stated.abs());
            let limit = if limits.mesh.is_finite() {
                limits.mesh * read
            } else {
                0.0
            };
            certain(scalar(stated, found, limits.mesh), error + read + limit)
        };
        // `error` of what was found, and so of the size the limit goes by; `read` of the stated.
        let of_size = |error: f64, read: f64| {
            let by = limits.mesh_point.of_size;
            error
                + read
                + if by.is_finite() {
                    2.0 * by * error
                } else {
                    0.0
                }
        };
        let point = |stated: [f64; 3], found: Option<([f64; 3], f64)>| {
            let Some((found, error)) = found else {
                return Judged::Skipped(Why::NoSize);
            };
            let size = self.hull.finish().map_or(0.0, diagonal);
            let limit = limits.mesh_point.of(size);
            let error = of_size(error, read_error(norm(stated)));
            let judged = near(Value::Point(stated), Value::Point(found), limit);
            by_digits(
                certain(judged, error),
                [found, stated],
                &self.digits,
                size,
                error,
            )
        };
        match (kind, stated) {
            (Kind::Facets, Value::Count(n)) => counted(n, self.facets),
            (Kind::MeshArea, Value::Number(a)) => number_of(a, self.area()),
            (Kind::MeshCentre, Value::Point(c)) => point(c, self.centre()),
            (Kind::Segments, Value::Count(n)) => counted(n, self.segments),
            (Kind::CurveLength, Value::Number(l)) => number_of(l, self.sized(self.curves())),
            (Kind::CurveCentre, Value::Point(c)) => {
                point(c, self.mean(self.by_length, self.curves(), self.segments))
            }
            (Kind::PointsCentre, Value::Point(c)) => {
                point(c, self.mean(self.by_point, (number(self.points), 0.0), 0))
            }
            (Kind::MeshBox, Value::Box(stated)) => match self.shown() {
                Some(found) => {
                    let judged = judged_box(stated, found, limits.mesh_point);
                    let [low, high] = stated.map(norm);
                    let error = self.moved + self.each;
                    let error = of_size(error, read_error(low.max(high)));
                    box_by_digits(certain(judged, error), self.digits.open, error)
                }
                None => Judged::Skipped(Why::NoSize),
            },
            _ => Judged::Skipped(Why::Unsupported),
        }
    }
}

/// `judged`, unless what was found may be off by `error` and that could turn it.
fn certain(judged: Judged, error: f64) -> Judged {
    let turns = match &judged {
        Judged::Matches(Some(c)) => !error.is_finite() || c.off + error > c.limit,
        // Nothing is within a limit that is no number, however uncertain.
        Judged::Off {
            compared: Some(c), ..
        } => !c.limit.is_nan() && (!error.is_finite() || c.off - error <= c.limit),
        _ => false,
    };
    if turns {
        Judged::Skipped(Why::Uncertain)
    } else {
        judged
    }
}

/// What the meshes of a part's shapes add up to.
struct Shapes {
    main: Result<Sizes, Why>,
    /// Those of each alternative that has one.
    alternatives: Vec<Result<Sizes, Why>>,
}

impl Shapes {
    /// The sizes a value of `kind` is of.
    fn sizes(&self, kind: Kind) -> Result<Sizes, Why> {
        // One that could not be measured may have something the value is of.
        let has = |s: &Result<Sizes, Why>| s.as_ref().map_or(true, |s| s.has(kind));
        if has(&self.main) {
            return self.main;
        }
        let mut others = self.alternatives.iter().filter(|s| has(s));
        match (others.next(), others.next()) {
            (None, _) => Ok(Sizes::NONE),
            (Some(one), None) => *one,
            (Some(_), Some(_)) => Err(Why::Alternatives),
        }
    }
}

/// The meshes a caller read, by what a file states values of.
pub(super) struct Meshes<'a> {
    read: BTreeMap<u64, &'a ImportedMesh>,
    /// Those of each instance.
    placed: BTreeMap<usize, Vec<&'a PlacedMesh>>,
    /// The shapes of each instance that the tree lacks something of.
    lacking: BTreeMap<usize, Vec<&'a LackingShape>>,
    /// What each mesh asked for adds up to, as it was read.
    own: BTreeMap<u64, Result<Sizes, Why>>,
    /// What those of each part asked for do.
    parts: BTreeMap<u64, Shapes>,
    /// What is left of [`MAX_MAPPED`].
    left: usize,
}

impl<'a> Meshes<'a> {
    pub(super) fn new(meshes: &'a [ImportedMesh], tree: Option<&'a ProductTree>) -> Self {
        let mut placed: BTreeMap<usize, Vec<&PlacedMesh>> = BTreeMap::new();
        // Construction geometry is no part of a shape, nor what only it places.
        let of_shapes = tree.into_iter().flat_map(|tree| &tree.meshes);
        let read: BTreeMap<u64, &ImportedMesh> = meshes.iter().map(|m| (m.entity, m)).collect();
        // What a file states of a part's tessellated geometry is not of a point cloud beside it.
        let scanned = |p: &PlacedMesh| read.get(&p.mesh).is_some_and(|m| m.kind.is_scanned());
        for p in of_shapes.filter(|p| !p.construction && !scanned(p)) {
            placed.entry(p.instance).or_default().push(p);
        }
        let mut lacking: BTreeMap<usize, Vec<&LackingShape>> = BTreeMap::new();
        for shape in tree.into_iter().flat_map(|tree| &tree.lacking) {
            lacking.entry(shape.instance).or_default().push(shape);
        }
        Self {
            read,
            placed,
            lacking,
            own: BTreeMap::new(),
            parts: BTreeMap::new(),
            left: MAX_MAPPED,
        }
    }

    /// What mesh `#item` adds up to as it was read.
    fn own(&mut self, item: u64) -> Result<Sizes, Why> {
        let mesh = self.read.get(&item);
        *self.own.entry(item).or_insert_with(|| {
            let m = mesh.ok_or(Why::Mesh { item })?;
            let mesh = m.mesh.as_ref().map_err(|_| Why::Mesh { item })?;
            let [each, ends] = mesh.off;
            Ok(Sizes {
                each,
                ends,
                digits: mesh.digits,
                ..Sizes::of_mesh(mesh, m.invisible, None)
            })
        })
    }

    /// What the meshes `items` add up to as they were read.
    pub(super) fn named(&mut self, items: impl IntoIterator<Item = u64>) -> Result<Sizes, Why> {
        items
            .into_iter()
            .try_fold(Sizes::NONE, |sum, item| Ok(sum.and(&self.own(item)?)))
    }

    /// What the placed mesh `p` adds up to in the frame of its instance, which is at `at`.
    fn moved(&mut self, p: &PlacedMesh, at: &World) -> Result<Sizes, Why> {
        let unread = Why::Mesh { item: p.mesh };
        let m = *self.read.get(&p.mesh).ok_or(unread)?;
        // An instance with no place gives none to what is in it, whatever maps it there: only what
        // its own representation lists, in the units it was read in, is known to be as it was read.
        let own = p.mapped_by.is_empty() && p.representation == m.representation;
        if own {
            return self.own(p.mesh);
        }
        let (parent, world) = at.placed().zip(p.world.placed()).ok_or(unread)?;
        let [origin, axes] = rounding(parent, world).ok_or(unread)?;
        let far = |b: Extent3d| {
            let [low, high] = corners(b);
            norm(low).max(norm(high))
        };
        let as_read = self.own(p.mesh)?;
        // How far out the points are, before the map.
        let read = as_read.hull.finish().map_or(0.0, far);
        // What the mapped items themselves are off by. They are worked out in the world, and so by
        // the more of it the less evenly the part is scaled there.
        let uneven = (scale(parent) * scale(&parent.inverse().ok_or(unread)?) / 3.0).max(1.0);
        let placed = uneven * p.turned.moved(read);
        let mesh = m.mesh.as_ref().map_err(|_| unread)?;
        let (within, uncertain) = mesh.turned;
        let distorted = p.turned.distorts(uncertain);
        let sheared = uneven * p.turned.sheared();
        // Those of the mesh's own places, in the part's frame.
        let own = |local: &Affine| as_read.digits.moved(local, &p.through);
        // Those of the mapped items for what is in the box about all, in the part's frame.
        let digits = |hull: Hull3d, own: Digits| match hull.finish() {
            Some(all) => {
                let [[ax, ay, az], [bx, by, bz]] = corners(all);
                let middle = [0.5 * (ax + bx), 0.5 * (ay + by), 0.5 * (az + bz)];
                own.within(&Digits::of(&p.through, middle, 0.5 * diagonal(all)))
            }
            None => own,
        };
        // One place for the part and the mesh does not say that the map between them does nothing:
        // far out, a small one is lost in the rounding of the two. It is no more than that.
        if world == parent {
            return Ok(Sizes {
                moved: origin + axes * read + placed,
                turn: (axes + sheared + within) * scale(&Affine::IDENTITY),
                distorted,
                digits: digits(as_read.hull, own(&Affine::IDENTITY)),
                ..as_read
            });
        }
        let local = parent.inverse().ok_or(unread)? * *world;
        let polylines = mesh.curves.iter().map(|c| c.points.len());
        let points = mesh.points.iter().map(|p| p.points.len());
        let size = mesh.triangles.len() + polylines.sum::<usize>() + points.sum::<usize>();
        self.left = self.left.checked_sub(size).ok_or(Why::TooMany)?;
        let mut sizes = Sizes::of_mesh(mesh, m.invisible, Some(&local));
        let moved = sizes.hull.finish().map_or(0.0, far);
        sizes.moved = origin + axes * read + placed;
        let applied = 8.0 * f64::EPSILON * scale(&local);
        sizes.turn = (axes + sheared + applied + scale(&local) * within)
            * scale(&local.inverse().ok_or(unread)?);
        sizes.distorted = distorted;
        sizes.digits = digits(sizes.hull, own(&local));
        let [each, ends] = mesh.off.map(|off| scale(&local) * off + LOST);
        sizes.ends = ends;
        sizes.each = applied * read + 8.0 * f64::EPSILON * moved + each;
        Ok(sizes)
    }

    /// Whether a triangle of the part of definition `#definition` was read: its file states their
    /// values then, also where another of its meshes did not read.
    pub(super) fn has_facets(&self, placed: &Placed<'a>, definition: u64) -> bool {
        let Some((instance, false)) = placed.part(definition) else {
            return false;
        };
        let mut meshes = self.placed.get(&instance).into_iter().flatten();
        meshes.any(|p| {
            let read = self.read.get(&p.mesh).map(|m| m.mesh.as_ref());
            matches!(read, Some(Ok(mesh)) if !mesh.triangles.is_empty())
        })
    }

    /// What the tessellated shapes of definition `#definition` add up to, those a value of
    /// `kind` is of.
    pub(super) fn part(
        &mut self,
        placed: &Placed<'a>,
        definition: u64,
        kind: Kind,
    ) -> Result<Sizes, Why> {
        let (instance, assembly) = placed.part(definition).ok_or(Why::NotRead)?;
        if assembly {
            return Err(Why::Assembly);
        }
        if let Some(shapes) = self.parts.get(&definition) {
            return shapes.sizes(kind);
        }
        let tree = placed.tree();
        let at = tree.instances.get(instance).ok_or(Why::NotRead)?.world;
        if tree.meshes_cut.is_some_and(|first| instance >= first) {
            return Err(Why::TooMany);
        }
        let mut main = Ok(Sizes::NONE);
        // By the representation that is the alternative: one can have several.
        let mut alternatives: BTreeMap<u64, Result<Sizes, Why>> = BTreeMap::new();
        for shape in self.lacking.get(&instance).into_iter().flatten() {
            // The others alone would be a total of less than the file has.
            let lacks = Err(Why::Mesh { item: shape.item });
            match shape.alternative {
                Some(root) => {
                    alternatives.insert(root, lacks);
                }
                None => main = lacks,
            }
        }
        for p in self.placed.get(&instance).cloned().unwrap_or_default() {
            let shape = tree.shapes.get(p.shape).filter(|s| s.alternative);
            let sum = match shape {
                Some(s) => alternatives.entry(s.root).or_insert(Ok(Sizes::NONE)),
                None => &mut main,
            };
            if let Ok(before) = *sum {
                *sum = self.moved(p, &at).map(|one| before.and(&one));
            }
        }
        let shapes = Shapes {
            main,
            alternatives: alternatives.into_values().collect(),
        };
        let sizes = shapes.sizes(kind);
        self.parts.insert(definition, shapes);
        sizes
    }
}

/// The file's figure against what the meshes it is of add up to.
pub(super) fn judged(stated: Figure, found: &Result<Sizes, Why>, limits: &Limits) -> Judged {
    match found {
        Ok(found) => found.judged(stated, limits),
        Err(why) => Judged::Skipped(*why),
    }
}
