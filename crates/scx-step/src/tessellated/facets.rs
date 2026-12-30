// Written for solidcorex. Apache-2.0.
//! [`Reader`]: the triangles, polylines and points of tessellated items, read within one budget
//! for the whole file.
//!
//! A face's triangles index couples of a point and a normal (`1..=pnmax`); `pnindex` gives
//! each couple's point, and with an empty one couple `i` is point `i`. Triangles are written
//! one by one (`TRIANGULATED_FACE`, `TRIANGULATED_SURFACE_SET`) or as strips and fans
//! (`COMPLEX_TRIANGULATED_FACE`, `COMPLEX_TRIANGULATED_SURFACE_SET`). Of a strip
//! `p1, p2, p3, ...` triangle `j` is `pj, pj+1, pj+2` for an odd `j` and `pj, pj+2, pj+1` for
//! an even one, of a fan `p1, pj+1, pj+2`, so all of one strip or fan face one way.
//!
//! An item is read in two steps. The first finds its pieces ([`super::pieces`]), checks every
//! list and index of each and counts its triangles, and takes no memory for them; a face many
//! items list is checked once. The second runs only where the count is within what the file's
//! budget still has.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use scx_base::hash::FixedState;
use scx_brep::Document;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, Instance, Param};

use super::cloud::{self, Cloud};
use super::item::name_of;
use super::lines::Lines;
use super::pieces::{Form, Piece, Pieces};
use super::soup::{GivenNormals, TessellatedFace, TessellatedMesh, read_error};
use super::{
    Counted, MAX_CLOUD_POINTS, MAX_COORDINATE, MAX_CORNERS, MAX_ITEMS, MAX_TRIANGLES, MAX_VERTICES,
    Malformed, TessellatedError, count, index, unsupported,
};
use crate::presentation::Style;
use crate::turned::{Digits, Through};
use crate::validation::sums::norm;

type Result<T> = core::result::Result<T, TessellatedError>;

/// Reads the tessellated items of one file, within one budget for them all ([`MAX_VERTICES`],
/// [`MAX_TRIANGLES`], [`MAX_CORNERS`], [`MAX_ITEMS`], [`MAX_CLOUD_POINTS`]).
///
/// [`import`](crate::import) reads those the file's shapes list. A caller that finds others,
/// such as those a drawn annotation is made of, reads them by entity id with one of its own.
#[derive(Debug)]
pub struct Reader<'a> {
    pub(super) edges: bool,
    pub(super) ex: &'a Exchange,
    /// The points the budget still has: each `COORDINATES_LIST` is read, and charged, once in
    /// each unit it is used in.
    points: usize,
    /// The triangles the budget still has: each item is charged its own.
    triangles: usize,
    /// The corners of polylines and points of point sets it still has.
    corners: usize,
    /// The points of point clouds it still has: each item is charged its own.
    clouds: usize,
    /// The items of solids, shells, wires and sets it still has.
    pub(super) items: usize,
    /// The lists read, by entity and the bits of the millimetres per file unit.
    lists: BTreeMap<(u64, u64), Vec<Point3>>,
    /// The box around the points of each list looked through, in file units; `None`
    /// where one of its points is not three numbers. A list is looked through once, however many
    /// units it is used in, so that one which does not read costs no more than its length.
    boxes: BTreeMap<u64, Option<Bounds>>,
    /// The pieces checked.
    checked: BTreeMap<u64, Result<Checked>>,
    /// The look of each styled entity.
    styles: BTreeMap<u64, Arc<Style>>,
}

/// The least and the greatest of each coordinate.
type Bounds = [[f64; 2]; 3];

/// The points of a mesh being read, by coordinates list, placement and place in the list.
type Used = HashMap<(u64, u32, usize), u32, FixedState>;

/// A piece whose lists and indices are checked.
#[derive(Clone, Debug)]
struct Checked {
    name: Arc<str>,
    /// Its `COORDINATES_LIST`; itself where it is a point cloud.
    list: u64,
    triangles: usize,
    corners: usize,
    /// The points it has as a point cloud, which are in no list the pieces share.
    cloud: usize,
}

/// The pieces of an item, checked, and what they have together.
struct Whole {
    checked: Vec<Checked>,
    triangles: usize,
    corners: usize,
    clouds: usize,
}

/// A face (or surface set) as the file writes it: its counts agree, its lists are not read.
pub(crate) struct Written<'a> {
    /// The `COORDINATES_LIST` and how many points it has.
    pub(crate) list: u64,
    listed: usize,
    /// How many couples of a point and a normal the triangles index (`pnmax`).
    pub(crate) couples: usize,
    normals: &'a [Param],
    link: Option<u64>,
    /// `pnindex`.
    points: &'a [Param],
    pub(crate) facets: Facets<'a>,
}

/// How a face's triangles are written.
pub(crate) enum Facets<'a> {
    Triangles(&'a [Param]),
    Strips {
        strips: &'a [Param],
        fans: &'a [Param],
    },
}

impl Facets<'_> {
    /// How many entries its lists have: triangles, or strips and fans.
    pub(crate) fn runs(&self) -> usize {
        match self {
            Self::Triangles(list) => list.len(),
            Self::Strips { strips, fans } => strips.len() + fans.len(),
        }
    }

    /// How many triangles it has, by the lengths of its lists alone: one or more for each run;
    /// `None` where a run is none.
    pub(crate) fn count(&self) -> Option<usize> {
        match self {
            Self::Triangles(list) => Some(list.len()),
            Self::Strips { strips, fans } => strips
                .iter()
                .chain(*fans)
                .map(|run| run.as_list()?.len().checked_sub(2).filter(|n| *n > 0))
                .sum(),
        }
    }

    /// Calls `f` with the couples (0-based, below `couples`) of each triangle, in order.
    pub(crate) fn each(
        &self,
        couples: usize,
        mut f: impl FnMut([usize; 3]),
    ) -> core::result::Result<(), Malformed> {
        let at = |q: &Param| index(q, couples).ok_or(Malformed::Index);
        let run = |q| {
            Param::as_list(q)
                .filter(|run| run.len() >= 3)
                .ok_or(Malformed::Strip)
        };
        match self {
            Self::Triangles(list) => {
                for triangle in *list {
                    let Some([a, b, c]) = triangle.as_list() else {
                        return Err(Malformed::Triangle);
                    };
                    f([at(a)?, at(b)?, at(c)?]);
                }
            }
            Self::Strips { strips, fans } => {
                for strip in *strips {
                    for (j, corners) in run(strip)?.windows(3).enumerate() {
                        let [a, b, c] = corners else { continue };
                        let [a, b, c] = [at(a)?, at(b)?, at(c)?];
                        f(if j % 2 == 0 { [a, b, c] } else { [a, c, b] });
                    }
                }
                for fan in *fans {
                    let [hub, rim @ ..] = run(fan)? else {
                        continue;
                    };
                    let hub = at(hub)?;
                    for corners in rim.windows(2) {
                        let [b, c] = corners else { continue };
                        f([hub, at(b)?, at(c)?]);
                    }
                }
            }
        }
        Ok(())
    }
}

/// The points of `COORDINATES_LIST` `id`, as many as it says.
pub(crate) fn coordinates(ex: &Exchange, id: u64) -> Option<Result<&[Param]>> {
    let e = ex
        .get(id)
        .filter(|c| !c.is_complex() && c.name() == "COORDINATES_LIST")?;
    let bad = |what| TessellatedError::Malformed { entity: id, what };
    let p = e.params();
    let stated = count(p.get(1), MAX_VERTICES).ok_or_else(|| bad(Malformed::Count));
    Some(stated.and_then(|stated| {
        let points = p
            .get(2)
            .and_then(Param::as_list)
            .ok_or_else(|| bad(Malformed::List))?;
        if points.len() == stated {
            Ok(points)
        } else {
            Err(bad(Malformed::PointCount))
        }
    }))
}

impl<'a> Written<'a> {
    /// Face or surface set `id`, its counts checked against each other.
    pub(crate) fn of(ex: &'a Exchange, id: u64, e: &'a Instance) -> Result<Self> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let form = Form::of(e);
        let Form::Facets { face, strips } = form else {
            return Err(unsupported(id, e));
        };
        let p = form.attributes(e);
        let list = p
            .get(0)
            .and_then(Param::as_ref_id)
            .ok_or_else(|| bad(Malformed::Coordinates))?;
        let listed = coordinates(ex, list)
            .ok_or_else(|| bad(Malformed::Coordinates))??
            .len();
        let couples = count(p.get(1), MAX_VERTICES).ok_or_else(|| bad(Malformed::Count))?;
        let list_at = |i: usize| {
            p.get(i)
                .and_then(Param::as_list)
                .ok_or_else(|| bad(Malformed::List))
        };
        let normals = list_at(2)?;
        if !normals.is_empty() && normals.len() != 1 && normals.len() != couples {
            return Err(bad(Malformed::NormalCount));
        }
        // A face has its geometric link between its normals and its `pnindex`.
        let rest = if face { 4 } else { 3 };
        let points = list_at(rest)?;
        if (points.is_empty() && couples != listed)
            || (!points.is_empty() && points.len() != couples)
        {
            return Err(bad(Malformed::IndexCount));
        }
        let facets = if strips {
            Facets::Strips {
                strips: list_at(rest + 1)?,
                fans: list_at(rest + 2)?,
            }
        } else {
            Facets::Triangles(list_at(rest + 1)?)
        };
        Ok(Self {
            list,
            listed,
            couples,
            normals,
            link: form.link(e),
            points,
            facets,
        })
    }

    /// The point of couple `i`, 0-based in the coordinates list.
    pub(crate) fn point(&self, i: usize) -> Option<usize> {
        if self.points.is_empty() {
            (i < self.listed).then_some(i)
        } else {
            index(self.points.get(i)?, self.listed)
        }
    }

    /// The unit normal the file gives couple `i`; `None` where it gives none, or one with no
    /// direction.
    fn normal(&self, i: usize) -> Option<Vec3> {
        let given = match self.normals {
            [one] => one,
            each => each.get(i)?,
        };
        let [x, y, z] = given.as_list()? else {
            return None;
        };
        Some(*Vec3::new(x.as_f64()?, y.as_f64()?, z.as_f64()?).normalized()?)
    }

    /// How many triangles it has, every index checked.
    fn check(&self) -> core::result::Result<usize, Malformed> {
        if !(0..self.points.len()).all(|i| self.point(i).is_some()) {
            return Err(Malformed::Index);
        }
        let mut triangles = 0_usize;
        self.facets.each(self.couples, |_| triangles += 1)?;
        if triangles == 0 {
            return Err(Malformed::TriangleCount);
        }
        Ok(triangles)
    }
}

impl<'a> Reader<'a> {
    /// A reader of `ex` with the whole budget.
    #[must_use]
    pub fn new(ex: &'a Exchange) -> Self {
        Self::styled(ex, BTreeMap::new(), &crate::ReadOptions::default())
    }

    /// [`Reader::new`], giving each face its look from `styles`.
    pub(super) fn styled(
        ex: &'a Exchange,
        styles: BTreeMap<u64, Arc<Style>>,
        opts: &crate::ReadOptions,
    ) -> Self {
        Self {
            ex,
            edges: opts.tessellated_edges == super::MeshEdges::IncludeBoundaries,
            points: MAX_VERTICES,
            triangles: MAX_TRIANGLES,
            corners: MAX_CORNERS,
            clouds: opts
                .max_scan_points
                .map_or(MAX_CLOUD_POINTS, |limit| limit.min(MAX_CLOUD_POINTS)),
            items: MAX_ITEMS,
            lists: BTreeMap::new(),
            checked: BTreeMap::new(),
            boxes: BTreeMap::new(),
            styles,
        }
    }

    /// The look of the first of `entities` that has one.
    pub(super) fn style(&self, entities: &[Option<u64>]) -> Option<Arc<Style>> {
        entities
            .iter()
            .flatten()
            .find_map(|e| self.styles.get(e))
            .cloned()
    }

    /// The tessellated item `id` in millimetres, its coordinates `mm` millimetres per file
    /// unit, checked for closedness within `doc`. Its faces' looks are not asked for
    /// ([`TessellatedFace::style`]; [`import`](crate::import) gives them).
    ///
    /// # Errors
    ///
    /// [`TessellatedError`] as its variants say.
    pub fn read(&mut self, id: u64, mm: f64, doc: &Document) -> Result<TessellatedMesh> {
        Ok(self.soup(id, mm)?.found_closed(*doc))
    }

    /// Item `id` as [`Reader::read`] gives it, its closedness not looked at
    /// ([`TessellatedMesh::closed`] says empty).
    pub(super) fn soup(&mut self, id: u64, mm: f64) -> Result<TessellatedMesh> {
        let pieces = self.pieces(id, mm)?;
        let mut mesh = self.joined(id, &pieces, mm)?;
        mesh.skipped_edges = pieces.skipped_edges;
        Ok(mesh)
    }

    /// Whether item `id` reads by itself, with the triangles and points of the whole budget;
    /// `None` where fewer than `items` items do not tell. It takes of the budget what
    /// [`Reader::pieces`] takes, and reads no point.
    pub(super) fn reads(&mut self, id: u64, mm: f64, items: usize) -> Option<bool> {
        self.items = items.min(MAX_ITEMS);
        let pieces = self.pieces(id, mm);
        match pieces.and_then(|pieces| self.whole(id, &pieces, mm)) {
            Err(TessellatedError::TooMany {
                what: Counted::Items,
                ..
            }) if items < MAX_ITEMS => None,
            looked => Some(looked.is_ok()),
        }
    }

    /// The pieces `pieces` of item `id` as one mesh.
    fn joined(&mut self, id: u64, pieces: &Pieces, mm: f64) -> Result<TessellatedMesh> {
        let Whole {
            checked,
            triangles,
            corners,
            clouds,
        } = self.whole(id, pieces, mm)?;
        for c in checked.iter().filter(|c| c.cloud == 0) {
            self.load(c.list, mm)?;
        }
        self.triangles -= triangles;
        self.corners -= corners;
        self.clouds -= clouds;
        let lists: Vec<u64> = checked.iter().map(|c| c.list).collect();
        let mut mesh = TessellatedMesh::with_capacity(triangles);
        let mut used = Used::default();
        for (piece, c) in pieces.of.iter().zip(checked) {
            let placed = match piece.placement {
                0 => None,
                at => pieces.placements.get(at as usize),
            };
            self.fill(piece, c, mm, placed, &mut used, &mut mesh)?;
        }
        mesh.off = self.off(pieces, &lists, mm, &mesh.positions);
        let turned = pieces.carried.iter().map(|(_, turned)| turned);
        mesh.turned = turned.fold((0.0, false), |(by, more), turned| {
            (turned.sheared().max(by), more || turned.uncertain())
        });
        mesh.digits = self.digits(pieces, &lists, mm);
        Ok(mesh)
    }

    /// How far the digits of the placements of `pieces`, each of its list, leave open where they are
    /// ([`TessellatedMesh::digits`]).
    fn digits(&self, pieces: &Pieces, lists: &[u64], mm: f64) -> Digits {
        if !pieces.through.iter().any(Through::any) {
            return Digits::NONE;
        }
        let of = pieces.of.iter().zip(lists).filter_map(|(piece, list)| {
            let sides = (*self.boxes.get(list)?)?;
            let at = pieces.placements.get(piece.placement as usize)?;
            let middle = sides.map(|[low, high]| 0.5 * (low + high) * mm);
            let half = norm(sides.map(|[low, high]| 0.5 * (high - low) * mm));
            let [x, y, z] = middle;
            let middle = at.apply(Point3::new(x, y, z)).to_array();
            let through = pieces.through.get(piece.placement as usize)?;
            Some(Digits::of(through, middle, half))
        });
        let all = of.reduce(|sum, one| sum.beside(&one));
        // The numbers of the places are those of this item alone.
        all.map_or(Digits::NONE, |all| {
            all.moved(&Affine::IDENTITY, &Through::default())
        })
    }

    /// How far the `positions` of `pieces`, each of its list, may be from what the file states
    /// ([`TessellatedMesh::off`]). A placement rounds a point by how far out it is before and after
    /// it; what it was itself rounded by, its axes with it, moves a piece and keeps its sides.
    fn off(&self, pieces: &Pieces, lists: &[u64], mm: f64, positions: &[Point3]) -> [f64; 2] {
        let far = |p: Point3| (p - Point3::ORIGIN).length();
        let placed = positions.iter().map(|p| far(*p)).fold(0.0_f64, f64::max);
        let (mut read, mut levels, mut moved) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (piece, list) in pieces.of.iter().zip(lists) {
            let mut out = 0.0;
            if let Some(Some(sides)) = self.boxes.get(list) {
                let [x, y, z] = sides.map(|ends| ends.iter().fold(0.0, |m: f64, c| m.max(c.abs())));
                out = far(Point3::new(x * mm, y * mm, z * mm));
                read = read.max(out);
            }
            if let Some((of, turned)) = pieces.carried.get(piece.placement as usize) {
                levels = levels.max(*of);
                moved = moved.max(turned.moved(out));
            }
        }
        let ends = read_error((1.0 + levels) * (read + placed));
        [ends + moved, ends]
    }

    /// The pieces `pieces` of item `id`, all that can be wrong with them and their coordinates
    /// checked, and within the budget. Nothing is taken of that yet.
    fn whole(&mut self, id: u64, pieces: &Pieces, mm: f64) -> Result<Whole> {
        let mut checked = Vec::with_capacity(pieces.of.len());
        let (mut triangles, mut corners, mut clouds) = (0_usize, 0_usize, 0_usize);
        for piece in &pieces.of {
            let c = self.check(piece)?;
            triangles = triangles.saturating_add(c.triangles);
            corners = corners.saturating_add(c.corners);
            clouds = clouds.saturating_add(c.cloud);
            checked.push(c);
        }
        if checked.is_empty() {
            return Err(TessellatedError::Malformed {
                entity: id,
                what: Malformed::TriangleCount,
            });
        }
        for (what, count, left) in [
            (Counted::Triangles, triangles, self.triangles),
            (Counted::Corners, corners, self.corners),
            (Counted::Points, clouds, self.clouds),
        ] {
            if count > left {
                return Err(TessellatedError::TooMany {
                    entity: id,
                    what,
                    count,
                    left,
                });
            }
        }
        let (clouds_of, lists): (Vec<_>, Vec<_>) = checked.iter().partition(|c| c.cloud > 0);
        self.afford(id, lists.iter().map(|c| c.list), mm)?;
        for c in clouds_of {
            self.sound(c.list, mm)?;
        }
        for (piece, c) in pieces.of.iter().zip(&checked) {
            self.within(piece, c.list, pieces, mm)?;
        }
        Ok(Whole {
            checked,
            triangles,
            corners,
            clouds,
        })
    }

    /// Refuses `piece`, one of `pieces`, where its placement puts a corner of the box around the
    /// points of `list`, its coordinates list, out of the range. The box is all that is looked at,
    /// as a file can place one list of many points any number of times.
    fn within(&self, piece: &Piece, list: u64, pieces: &Pieces, mm: f64) -> Result<()> {
        let placed = match piece.placement {
            0 => None,
            at => pieces.placements.get(at as usize),
        };
        let (Some(placed), Some(&Some([x, y, z]))) = (placed, self.boxes.get(&list)) else {
            return Ok(());
        };
        let fits = |x: f64, y: f64, z: f64| {
            let p = placed.apply(Point3::new(x * mm, y * mm, z * mm));
            [p.x, p.y, p.z].iter().all(|c| c.abs() < MAX_COORDINATE)
        };
        let all = |x| y.iter().all(|&y| z.iter().all(|&z| fits(x, y, z)));
        if x.into_iter().all(all) {
            return Ok(());
        }
        Err(TessellatedError::Malformed {
            entity: piece.id,
            what: Malformed::Coordinate,
        })
    }

    /// Piece `piece`, its lists and indices checked, once.
    fn check(&mut self, piece: &Piece) -> Result<Checked> {
        let id = piece.id;
        if let Some(known) = self.checked.get(&id) {
            return known.clone();
        }
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let look = || {
            let e = self.ex.get(id).ok_or_else(|| bad(Malformed::Item))?;
            let name = name_of(e).into();
            if piece.form == Form::Cloud {
                return Ok(Checked {
                    name,
                    list: id,
                    triangles: 0,
                    corners: 0,
                    cloud: Cloud::of(e).and_then(|c| c.check()).map_err(bad)?,
                });
            }
            let lines = Lines::of(self.ex, id, e, piece.form).transpose()?;
            let (list, triangles, corners) = if let Some(lines) = lines {
                (lines.list, 0, lines.check().map_err(bad)?)
            } else {
                let written = Written::of(self.ex, id, e)?;
                (written.list, written.check().map_err(bad)?, 0)
            };
            Ok(Checked {
                name,
                list,
                triangles,
                corners,
                cloud: 0,
            })
        };
        let made = look();
        self.checked.insert(id, made.clone());
        made
    }

    /// Refuses item `id` where those of `lists` that are not read yet have more points together
    /// than the budget has left, or one of them is wrong, so that none is read for an item that is
    /// refused.
    fn afford(&mut self, id: u64, lists: impl Iterator<Item = u64>, mm: f64) -> Result<()> {
        let mut met = BTreeSet::new();
        let new: Vec<u64> = lists
            .filter(|&list| !self.lists.contains_key(&(list, mm.to_bits())))
            .filter(|&list| met.insert(list))
            .collect();
        let mut count = 0_usize;
        for &list in &new {
            // One that is wrong is refused below, in its turn.
            if let Some(Ok(points)) = coordinates(self.ex, list) {
                count = count.saturating_add(points.len());
            }
        }
        if count <= self.points {
            return new
                .iter()
                .try_for_each(|&list| self.sound(list, mm).map(|_| ()));
        }
        let one = new.first().filter(|_| new.len() == 1);
        Err(TessellatedError::TooMany {
            entity: one.copied().unwrap_or(id),
            what: Counted::Points,
            count,
            left: self.points,
        })
    }

    /// The points of `COORDINATES_LIST` or point cloud `id`, each of three numbers within the range
    /// at `mm` millimetres per unit.
    fn sound(&mut self, id: u64, mm: f64) -> Result<&'a [Param]> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let points = match cloud::listed(self.ex, id) {
            Some(points) => points.map_err(bad)?,
            None => coordinates(self.ex, id).ok_or_else(|| bad(Malformed::Coordinates))??,
        };
        let bounds = *self.boxes.entry(id).or_insert_with(|| bounds(points));
        // The least and the greatest are the first to leave the range, as a scale keeps the order.
        let fits = |c: &f64| (c * mm).abs() < MAX_COORDINATE;
        if bounds.is_some_and(|b| b.iter().flatten().all(fits)) {
            Ok(points)
        } else {
            Err(bad(Malformed::Coordinate))
        }
    }

    /// Reads `COORDINATES_LIST` `id` at `mm` millimetres per unit into [`Reader::lists`],
    /// once, where the budget has as many points left; those of a list that is wrong stay in it.
    fn load(&mut self, id: u64, mm: f64) -> Result<()> {
        let key = (id, mm.to_bits());
        if self.lists.contains_key(&key) {
            return Ok(());
        }
        let points = self.sound(id, mm)?;
        if points.len() > self.points {
            return Err(TessellatedError::TooMany {
                entity: id,
                what: Counted::Points,
                count: points.len(),
                left: self.points,
            });
        }
        let scaled = |[x, y, z]: [f64; 3]| Point3::new(x * mm, y * mm, z * mm);
        let read: Vec<Point3> = points.iter().filter_map(numbers).map(scaled).collect();
        self.points -= read.len();
        self.lists.insert(key, read);
        Ok(())
    }

    /// Adds `piece`, placed by `placed`, to `mesh`; `used` has the points it has already.
    fn fill(
        &self,
        piece: &Piece,
        checked: Checked,
        mm: f64,
        placed: Option<&Affine>,
        used: &mut Used,
        mesh: &mut TessellatedMesh,
    ) -> Result<()> {
        let id = piece.id;
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let e = self.ex.get(id).ok_or_else(|| bad(Malformed::Item))?;
        if piece.form == Form::Cloud {
            let cloud = Cloud::of(e).map_err(bad)?;
            let filled = cloud.fill(piece, mm, placed, mesh);
            return filled.ok_or_else(|| bad(Malformed::Coordinate));
        }
        let Some(points) = self.lists.get(&(checked.list, mm.to_bits())) else {
            return Err(bad(Malformed::Coordinates));
        };
        // Point `i` of the list, placed. A point is one for all the pieces that share the list
        // and the placement.
        let point = |i: usize| {
            let p = *points.get(i)?;
            Some(placed.map_or(p, |to| to.apply(p)))
        };
        let mut place = |positions: &mut Vec<Point3>, i: usize, p: Point3| {
            *used
                .entry((checked.list, piece.placement, i))
                .or_insert_with(|| {
                    positions.push(p);
                    // Within `u32`: at most three for each triangle and one for each corner.
                    (positions.len() - 1) as u32
                })
        };
        if let Some(lines) = Lines::of(self.ex, id, e, piece.form) {
            return lines?
                .fill(piece, mesh, |mesh, i| {
                    Some(place(&mut mesh.positions, i, point(i)?))
                })
                .ok_or_else(|| bad(Malformed::Index));
        }
        let written = Written::of(self.ex, id, e)?;
        // Within `u32`: at most `MAX_TRIANGLES`, each face having one.
        let face = mesh.faces.len() as u32;
        let first = mesh.triangles.len();
        let mut lost = false;
        written
            .facets
            .each(written.couples, |couples| {
                let at = couples.map(|i| {
                    let i = written.point(i)?;
                    Some((i, point(i)?))
                });
                let [Some(a), Some(b), Some(c)] = at else {
                    lost = true;
                    return;
                };
                let own = (b.1 - a.1)
                    .cross(c.1 - a.1)
                    .normalized()
                    .map_or(Vec3::ZERO, |n| *n);
                let normal = |i| {
                    let n = written.normal(i)?;
                    Some(placed.map_or(n, |to| to.apply_vec(n)))
                };
                mesh.triangles
                    .push([a, b, c].map(|(i, p)| place(&mut mesh.positions, i, p)));
                mesh.normals.push(couples.map(|i| normal(i).unwrap_or(own)));
                mesh.face_of.push(face);
            })
            .map_err(bad)?;
        if lost {
            return Err(bad(Malformed::Index));
        }
        let style = self.style(&[Some(id), written.link]);
        mesh.faces.push(TessellatedFace {
            entity: id,
            name: checked.name,
            within: piece.within,
            link: written.link,
            style: style.or_else(|| piece.style.clone()),
            given: match written.normals.len() {
                0 => GivenNormals::None,
                1 => GivenNormals::One,
                _ => GivenNormals::Each,
            },
            triangles: first..mesh.triangles.len(),
        });
        Ok(())
    }
}

/// A point of a coordinates list, in millimetres.
pub(crate) fn point(p: &Param, mm: f64) -> Option<Point3> {
    let p = numbers(p)?.map(|v| v * mm);
    let near = p.iter().all(|v| v.abs() < MAX_COORDINATE);
    near.then(|| Point3::from_array(p))
}

/// The coordinates of a point of a coordinates list, in file units.
pub(super) fn numbers(p: &Param) -> Option<[f64; 3]> {
    let [x, y, z] = p.as_list()? else {
        return None;
    };
    Some([x.as_f64()?, y.as_f64()?, z.as_f64()?])
}

/// The box around `points`; `None` where one is not three numbers.
fn bounds(points: &[Param]) -> Option<Bounds> {
    let none = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    points.iter().try_fold(none, |[a, b, c], p| {
        let [x, y, z] = numbers(p)?;
        let with = |[least, greatest]: [f64; 2], v: f64| [least.min(v), greatest.max(v)];
        Some([with(a, x), with(b, y), with(c, z)])
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn file(last: &str) -> Exchange {
        let text = format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AP242'));ENDSEC;\nDATA;\n\
             #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),{last}));\n\
             ENDSEC;\nEND-ISO-10303-21;\n"
        );
        scx_p21::parse(&text).unwrap().exchange
    }

    #[test]
    fn a_list_that_does_not_read_is_looked_through_once_whatever_its_units_are() {
        let bad = Err(TessellatedError::Malformed {
            entity: 30,
            what: Malformed::Coordinate,
        });
        let (wrong, right) = (file("(0.,1.)"), file("(0.,1.,0.)"));
        let mut reader = Reader::new(&wrong);
        assert_eq!(reader.load(30, 1.0), bad);
        // A second look, for another scale, would find the list right.
        reader.ex = &right;
        assert_eq!(reader.load(30, 25.4), bad);
        assert_eq!(reader.points, MAX_VERTICES);
    }
}
