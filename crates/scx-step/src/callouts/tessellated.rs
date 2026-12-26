// Written for solidcorex. Apache-2.0.
//! Tessellated drawings (RP 4.1 §8.2): the line strips of the `TESSELLATED_CURVE_SET`s and the
//! triangles of the surface sets of a `TESSELLATED_GEOMETRIC_SET`, each set where its
//! `REPOSITIONED_TESSELLATED_ITEM` puts it. The triangles' lists are checked and walked by
//! [`crate::tessellated`].

use std::collections::BTreeMap;

use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::part42::read::Reader;

use super::placeholder::frame;
use super::reader::Skips;
use super::strokes::take;
use super::{Budget, MAX_DEPTH, Skip, Skipped, Stroke, Triangles, word};
use crate::tessellated::facets::{Written, coordinates, point};

/// What a tessellated drawing is made of.
#[derive(Default)]
pub(super) struct Tessellation {
    pub(super) paths: Vec<Vec<Stroke>>,
    pub(super) triangles: Triangles,
}

/// Reads the tessellated item `id` and what it holds into `out`; what of it does not read is
/// listed in `skipped`.
pub(super) fn tessellation(
    ex: &Exchange,
    p42: &Reader<'_>,
    id: u64,
    left: &mut Budget,
    out: &mut Tessellation,
    skipped: &mut Skips<'_>,
) {
    let mut read = Read {
        ex,
        p42,
        left,
        out,
        skipped,
    };
    read.item(id, &[], 0);
}

struct Read<'r, 'x, 's> {
    ex: &'x Exchange,
    p42: &'r Reader<'x>,
    left: &'r mut Budget,
    out: &'r mut Tessellation,
    skipped: &'r mut Skips<'s>,
}

impl Read<'_, '_, '_> {
    /// Reads `id`, put through `places` from the last to the first.
    fn item(&mut self, id: u64, places: &[Frame], depth: usize) {
        if let Err(why) = self.try_item(id, places, depth) {
            self.skipped.push(Skipped { entity: id, why });
        }
    }

    fn try_item(&mut self, id: u64, places: &[Frame], depth: usize) -> Result<(), Skip> {
        let e = self.ex.get(id).ok_or(Skip::Broken)?;
        let mut own = Vec::new();
        if let Some(at) = e.record("REPOSITIONED_TESSELLATED_ITEM") {
            let at = at.last().and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
            own.extend_from_slice(places);
            own.push(frame(self.p42, at)?);
        }
        let places = if own.is_empty() { places } else { &own };
        if e.has("TESSELLATED_GEOMETRIC_SET") {
            if depth >= MAX_DEPTH {
                return Err(Skip::TooMuch);
            }
            let children = attribute(e, "TESSELLATED_GEOMETRIC_SET", 0)
                .and_then(Param::as_list)
                .ok_or(Skip::Broken)?;
            take(&mut self.left.entries, children.len())?;
            for c in children {
                match c.as_ref_id() {
                    Some(c) => self.item(c, places, depth + 1),
                    None => self.skipped.push(Skipped {
                        entity: id,
                        why: Skip::Broken,
                    }),
                }
            }
            Ok(())
        } else if e.has("TESSELLATED_CURVE_SET") {
            self.strips(e, places)
        } else if e.has("COMPLEX_TRIANGULATED_SURFACE_SET") || e.has("TRIANGULATED_SURFACE_SET") {
            self.triangles(id, e, places)
        } else {
            Err(Skip::Content(kind(e)))
        }
    }

    fn strips(&mut self, e: &Instance, places: &[Frame]) -> Result<(), Skip> {
        let list = attribute(e, "TESSELLATED_CURVE_SET", 0)
            .and_then(Param::as_ref_id)
            .ok_or(Skip::Broken)?;
        let points = listed(self.ex, list)?;
        let strips = attribute(e, "TESSELLATED_CURVE_SET", 1)
            .and_then(Param::as_list)
            .ok_or(Skip::Broken)?;
        take(&mut self.left.entries, strips.len())?;
        let strips = strips
            .iter()
            .map(|s| s.as_list().filter(|s| s.len() >= 2).ok_or(Skip::Broken))
            .collect::<Result<Vec<_>, _>>()?;
        take(&mut self.left.points, strips.iter().map(|s| s.len()).sum())?;
        let mm = self.p42.units().len;
        let read = strips
            .iter()
            .map(|strip| {
                let line = strip
                    .iter()
                    .map(|i| {
                        let i = usize::try_from(i.as_i64()?).ok()?.checked_sub(1)?;
                        Some(placed(point(points.get(i)?, mm)?, places)).filter(|p| p.is_finite())
                    })
                    .collect::<Option<Vec<_>>>()?;
                Some(vec![Stroke::Line(line)])
            })
            .collect::<Option<Vec<_>>>()
            .ok_or(Skip::Broken)?;
        self.out.paths.extend(read);
        Ok(())
    }

    fn triangles(&mut self, id: u64, e: &Instance, places: &[Frame]) -> Result<(), Skip> {
        let set = Written::of(self.ex, id, e).map_err(|_| Skip::Broken)?;
        let points = listed(self.ex, set.list)?;
        // Counted before they are walked or memory is taken. A strip goes from one patch to the next through
        // triangles with a corner twice; they are no area, and are left out.
        let corners = |c: [usize; 3]| {
            let [a, b, c] = c.map(|i| set.point(i));
            Some([a?, b?, c?])
        };
        let flat = |[a, b, c]: [usize; 3]| a == b || b == c || c == a;
        let left = &mut self.left.triangles;
        take(left, set.facets.runs())?;
        let n = set.facets.count().ok_or(Skip::Broken)?;
        // Each run has one or more.
        take(left, n - set.facets.runs())?;
        let mm = self.p42.units().len;
        let start = self.out.triangles.points.len();
        let mut used: BTreeMap<usize, u32> = BTreeMap::new();
        let mut made: Vec<Point3> = Vec::new();
        let mut triangles = Vec::with_capacity(n);
        let left = &mut self.left.points;
        let mut bad: Option<Skip> = None;
        set.facets
            .each(set.couples, |c| {
                let Some(c) = corners(c) else {
                    bad.get_or_insert(Skip::Broken);
                    return;
                };
                if flat(c) || bad.is_some() {
                    return;
                }
                let mut out = [0; 3];
                for (slot, i) in out.iter_mut().zip(c) {
                    *slot = if let Some(k) = used.get(&i) {
                        *k
                    } else {
                        if let Err(why) = take(left, 1) {
                            bad = Some(why);
                            return;
                        }
                        let Some(p) = points.get(i).and_then(|p| point(p, mm)) else {
                            bad = Some(Skip::Broken);
                            return;
                        };
                        // Within `u32`: the budget of points is below it.
                        let k = (start + made.len()) as u32;
                        let p = placed(p, places);
                        if !p.is_finite() {
                            bad = Some(Skip::Broken);
                            return;
                        }
                        made.push(p);
                        used.insert(i, k);
                        k
                    };
                }
                triangles.push(out);
            })
            .map_err(|_| Skip::Broken)?;
        if let Some(why) = bad {
            return Err(why);
        }
        self.out.triangles.points.extend(made);
        self.out.triangles.triangles.extend(triangles);
        Ok(())
    }
}

/// The points of the `COORDINATES_LIST` `id`, as the file writes them.
fn listed(ex: &Exchange, id: u64) -> Result<&[Param], Skip> {
    coordinates(ex, id)
        .ok_or(Skip::Broken)?
        .map_err(|_| Skip::Broken)
}

/// `p` put through `places` from the last to the first.
fn placed(p: Point3, places: &[Frame]) -> Point3 {
    places.iter().rev().fold(p, |p, f| f.to_world(p))
}

/// Attribute `k` of `record`'s own: after the name in a simple instance, in its record of a
/// complex one.
fn attribute<'a>(e: &'a Instance, record: &str, k: usize) -> Option<&'a Param> {
    if e.is_complex() {
        e.record(record)?.get(k)
    } else {
        e.params().get(k + 1)
    }
}

/// The entity type to name an item by: of a complex instance, the first that says what it is.
fn kind(e: &Instance) -> String {
    let says = |n: &str| {
        !matches!(
            n,
            "GEOMETRIC_REPRESENTATION_ITEM"
                | "REPRESENTATION_ITEM"
                | "TESSELLATED_ITEM"
                | "REPOSITIONED_TESSELLATED_ITEM"
        )
    };
    let name = e
        .records()
        .iter()
        .map(|r| r.name.as_str())
        .find(|n| says(n))
        .unwrap_or_else(|| e.name());
    word(name)
}
