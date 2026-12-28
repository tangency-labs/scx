// Written for solidcorex. Apache-2.0.
//! What a file states of its assemblies and of the parts placed in them, against the placements
//! the reader made of it (the CAx-IF practice for geometric and assembly validation properties
//! 4.6, sections 5 and 7).
//!
//! - **Number of children.** An `assembly validation property` on the assembly's
//!   `PRODUCT_DEFINITION` with an `INTEGER_REPRESENTATION_ITEM` (written as a real number, `4.`)
//!   or a `VALUE_REPRESENTATION_ITEM` of a `COUNT_MEASURE`: the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s
//!   that place something in it.
//! - **Notional solids centroid.** An `assembly validation property` on the assembly's
//!   `PRODUCT_DEFINITION_SHAPE` with a `CARTESIAN_POINT`: the mean, over the same occurrences, of
//!   the point (10, 10, 10) of what each places, in the assembly's frame. It needs no geometry,
//!   and a part placed wrong or turned wrong moves it.
//! - **Centroid of an instance.** A `geometric validation property` on the shape of an
//!   occurrence: the centre of all it places, in the frame of the assembly it is placed in.
//!
//! Each is of all that is placed, and compared only where all of it is in the tree: not where a
//! use of a part was left out of it ([`ProductTree::lacking_uses`]).

use std::collections::BTreeMap;

use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_p21::Exchange;
use scx_p21::exchange::Instance;

use super::outcome::{Compared, Kind, Value, Why};
use super::sums::{Total, norm};
use super::{
    Judged, Limits, Property, Sum, Totals, Unread, apart, count, counted, is_occurrence, item_name,
    point,
};
use crate::products::{LackingUses, LeftOutUse, ProductTree};
use crate::turned::Written;

/// The name every assembly validation property carries.
pub(crate) const NAME: &str = "assembly validation property";

/// The coordinate, on each axis of what is placed, of its notional solid's centre.
const CENTRE: f64 = 10.0;

/// How far from square, or from one length, the images of a placement's axes may be, relatively,
/// for it to scale every area alike.
const SIMILAR: f64 = 1e-9;

/// How far a place in an assembly may be off by rounding, for each millimetre the assembly and what
/// it places stand from the file's origin: the reader has their places there, and this one is
/// worked out from the two. Each coordinate takes fewer than sixteen roundings, and the root of
/// three is for its three axes.
const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// What a file states of an assembly.
#[derive(Clone, Copy, Debug)]
pub(super) enum Stated {
    /// Its number of children.
    Children(u64),
    /// Its notional solids centroid (mm), and the millimetres in the file's length unit there.
    Notional([f64; 3], f64),
}

/// The value item `#id` of `property`, an assembly validation property, states. An item with no
/// name of its own is what the representation is named.
pub(super) fn stated<'e>(
    ex: &'e Exchange,
    id: u64,
    property: &Property<'e>,
) -> Result<Stated, Unread<'e>> {
    let e = ex.get(id).ok_or(Unread::Value(Kind::Other))?;
    let name = match item_name(e) {
        name if name.trim().is_empty() => property.name,
        name => name,
    };
    let is = |wanted: Kind| name.trim().eq_ignore_ascii_case(wanted.item());
    if is(Kind::Children) {
        count(e)
            .map(Stated::Children)
            .ok_or(Unread::Value(Kind::Children))
    } else if is(Kind::NotionalCentre) || name.trim().eq_ignore_ascii_case(NOTIONAL_NAME) {
        // The representation's name, for a point with none of its own.
        let kind = Kind::NotionalCentre;
        let at = point(e, kind, property.length)?;
        let unit = property.length.ok_or(Unread::Unit(kind, None))?;
        Ok(Stated::Notional(at, unit))
    } else {
        Err(Unread::Name(name))
    }
}

/// The name of the representation of a notional solids centroid.
pub(crate) const NOTIONAL_NAME: &str = "notional solids centroid";

impl Stated {
    /// Which value it is.
    pub(super) const fn kind(self) -> Kind {
        match self {
            Self::Children(_) => Kind::Children,
            Self::Notional(..) => Kind::NotionalCentre,
        }
    }
}

/// The product tree a caller read, by what a file states values of.
pub(super) struct Placed<'a> {
    tree: &'a ProductTree,
    /// The instance each definition's places are looked at in: one that has a place before one
    /// that has none, then one with all below it that the file has, then the one with the most
    /// below it, then the first. The reader cuts an assembly nested too deep, and the same one may
    /// stand whole elsewhere.
    parts: BTreeMap<u64, usize>,
    /// The same for each occurrence.
    occurrences: BTreeMap<u64, usize>,
    /// The instances placed in each instance, in order.
    children: Vec<Vec<usize>>,
    /// The definition of each instance that lacks a use the tree does not say it lacks: one that
    /// did not read.
    short: Vec<Option<u64>>,
    /// The uses left out of each instance.
    lacking: BTreeMap<usize, &'a LackingUses>,
    /// What is placed in each definition that is an assembly.
    assemblies: BTreeMap<u64, Assembly>,
}

/// What occurrences of the kind the practice counts place in an assembly.
struct Assembly {
    /// How many there are, in the instance of it with the most: the count needs no place. `Err`:
    /// every instance lacks some.
    children: Result<u64, Why>,
    /// Their notional solids; `Err`: one has no place, or is not there.
    notional: Result<Notional, Why>,
}

impl<'a> Placed<'a> {
    pub(super) fn new(ex: &Exchange, tree: &'a ProductTree) -> Self {
        let n = tree.instances.len();
        let mut out = Self {
            tree,
            parts: BTreeMap::new(),
            occurrences: BTreeMap::new(),
            children: vec![Vec::new(); n],
            short: vec![None; n],
            lacking: tree.lacking_uses.iter().map(|l| (l.instance, l)).collect(),
            assemblies: BTreeMap::new(),
        };
        for (i, instance) in tree.instances.iter().enumerate() {
            // An instance stands after the one it is placed in; a tree made by hand that has it
            // otherwise could go round in circles.
            if let Some(list) = instance
                .parent
                .filter(|&p| p < i)
                .and_then(|p| out.children.get_mut(p))
            {
                list.push(i);
            }
        }
        // The children the practice counts: how many each definition has in the file, and each
        // instance in the tree.
        let mut in_file: BTreeMap<u64, u64> = BTreeMap::new();
        for (_, e) in ex.instances() {
            if let Some(assembly) = relating(e) {
                *in_file.entry(assembly).or_default() += 1;
            }
        }
        let counted: Vec<u64> = (0..n).map(|i| out.counted(ex, i).count() as u64).collect();
        for (i, (instance, &counted)) in tree.instances.iter().zip(&counted).enumerate() {
            let left_out = out.lacking.get(&i).map_or(0, |l| l.number as u64);
            let definition = tree.parts.get(instance.part).map(|p| p.definition);
            if let Some(short) = out.short.get_mut(i) {
                let known = counted + left_out;
                *short = definition.filter(|d| in_file.get(d).is_some_and(|&all| all > known));
            }
        }
        // How many instances stand at and below each, and whether all do: they come after it.
        let mut below = vec![1_usize; n];
        let short = out.short.iter().enumerate();
        let mut whole: Vec<bool> = short
            .map(|(i, short)| short.is_none() && !out.lacking.contains_key(&i))
            .collect();
        for i in (0..n).rev() {
            let children = out.children.get(i).map_or(&[][..], Vec::as_slice);
            let sum: usize = children.iter().filter_map(|&c| below.get(c)).sum();
            if let Some(b) = below.get_mut(i) {
                *b += sum;
            }
            let all = children.iter().all(|&c| whole.get(c) == Some(&true));
            if let Some(w) = whole.get_mut(i) {
                *w &= all;
            }
        }
        let better = |i: usize, than: usize| {
            let rank = |i: usize| {
                let placed = (tree.instances.get(i)).is_some_and(|x| x.world.placed().is_some());
                (placed, whole.get(i), below.get(i))
            };
            rank(i) > rank(than)
        };
        let keep = |kept: &mut BTreeMap<u64, usize>, id: u64, i: usize| {
            let at = kept.entry(id).or_insert(i);
            if better(i, *at) {
                *at = i;
            }
        };
        for (i, instance) in tree.instances.iter().enumerate() {
            if let Some(part) = tree.parts.get(instance.part) {
                keep(&mut out.parts, part.definition, i);
            }
            if let Some(by) = &instance.by {
                keep(&mut out.occurrences, by.entity, i);
            }
        }
        // The most children an instance has, and the first use every one lacks, if so.
        let mut most: BTreeMap<u64, (u64, Option<LeftOutUse>)> = BTreeMap::new();
        for (i, (instance, &counted)) in tree.instances.iter().zip(&counted).enumerate() {
            if let Some(part) = tree.parts.get(instance.part) {
                let lacks = out.lacking.get(&i).and_then(|l| l.counted);
                let (most, all) = most.entry(part.definition).or_insert((counted, lacks));
                *most = counted.max(*most);
                *all = all.filter(|_| lacks.is_some());
            }
        }
        out.assemblies = most
            .into_iter()
            .filter(|&(_, (children, lacks))| children > 0 || lacks.is_some())
            .filter_map(|(definition, (children, lacks))| {
                let children = lacks.map_or(Ok(children), |lacks| Err(lacks.into()));
                let notional = out.notional(ex, *out.parts.get(&definition)?);
                Some((definition, Assembly { children, notional }))
            })
            .collect();
        out
    }

    /// The name of definition or occurrence `#id`.
    pub(super) fn name(&self, id: u64) -> Option<&'a str> {
        if let Some(i) = self.occurrences.get(&id) {
            let by = self.tree.instances.get(*i)?.by.as_ref()?;
            return Some(if by.name.trim().is_empty() {
                &by.id
            } else {
                &by.name
            });
        }
        let i = self.parts.get(&id)?;
        let part = self.tree.instances.get(*i)?.part;
        Some(&self.tree.parts.get(part)?.name)
    }

    /// The product tree.
    pub(super) const fn tree(&self) -> &'a ProductTree {
        self.tree
    }

    /// The definitions, in entity order, each with the instance it is looked at in.
    pub(super) fn parts(&self) -> impl Iterator<Item = (u64, usize)> {
        self.parts.iter().map(|(&definition, &i)| (definition, i))
    }

    /// The instance definition `#definition` is looked at in, and whether it is an assembly;
    /// `None` where it was not read.
    pub(super) fn part(&self, definition: u64) -> Option<(usize, bool)> {
        let i = *self.parts.get(&definition)?;
        Some((i, self.assemblies.contains_key(&definition)))
    }

    /// The definitions that are assemblies, in entity order.
    pub(super) fn assemblies(&self) -> impl Iterator<Item = u64> {
        self.assemblies.keys().copied()
    }

    /// The instances the practice counts of those placed in instance `i`.
    fn counted(&self, ex: &Exchange, i: usize) -> impl Iterator<Item = usize> {
        let children = self.children.get(i).map_or(&[][..], Vec::as_slice);
        children.iter().copied().filter(|&c| {
            let by = self.tree.instances.get(c).and_then(|i| i.by.as_ref());
            by.is_some_and(|by| is_occurrence(ex, by.entity))
        })
    }

    /// Why nothing is said of all that instance `i` places, where it does not have all of it:
    /// `first` is the first of its uses left out that the value is of.
    fn incomplete(
        &self,
        i: usize,
        first: impl Fn(&LackingUses) -> Option<LeftOutUse>,
    ) -> Option<Why> {
        let known = self.lacking.get(&i).and_then(|&lacks| first(lacks));
        known.map(Why::from).or_else(|| {
            let definition = self.short.get(i).copied().flatten()?;
            Some(Why::Incomplete { definition })
        })
    }

    /// The notional solids of what is placed in instance `i`.
    fn notional(&self, ex: &Exchange, i: usize) -> Result<Notional, Why> {
        let mut notional = Notional::default();
        for c in self.counted(ex, i) {
            let local = self.local(c)?;
            let [origin, axes] = self.rounding(c).ok_or(Why::NotRead)?;
            notional.n += 1.0;
            let diagonal = local.apply_vec(Vec3::new(1.0, 1.0, 1.0));
            for (sums, of, error) in [
                (&mut notional.origins, local.translation_part(), origin),
                (&mut notional.diagonals, diagonal, axes),
            ] {
                for (sum, x) in sums.iter_mut().zip(of.to_array()) {
                    sum.add(1.0, x, error);
                }
            }
        }
        self.incomplete(i, |l| l.counted).map_or(Ok(notional), Err)
    }

    /// How far [`Self::local`] of instance `i` may be off by rounding ([`rounding`]).
    fn rounding(&self, i: usize) -> Option<[f64; 2]> {
        let instance = self.tree.instances.get(i)?;
        let world = instance.world.placed()?;
        let parent = self.tree.instances.get(instance.parent?)?.world.placed()?;
        rounding(parent, world)
    }

    /// The map from the frame of what instance `i` places to that of the instance it is placed
    /// in; `Err`: its occurrence (or that of an assembly above it) gives no place.
    fn local(&self, i: usize) -> Result<Affine, Why> {
        let instance = self.tree.instances.get(i).ok_or(Why::NotRead)?;
        let by = instance.by.as_ref().ok_or(Why::NotRead)?.entity;
        let world = instance.world.placed();
        let parent = instance
            .parent
            .and_then(|p| self.tree.instances.get(p)?.world.placed()?.inverse());
        match (parent, world) {
            (Some(parent), Some(world)) => Ok(parent * *world),
            _ => Err(Why::Unplaced {
                occurrence: self.unplaced(i).unwrap_or(by),
            }),
        }
    }

    /// The occurrence that keeps instance `i` from having a place: the outermost at or above it
    /// that has none, as all below that one has none for its sake.
    fn unplaced(&self, mut i: usize) -> Option<u64> {
        let mut at_fault = None;
        loop {
            let instance = self.tree.instances.get(i)?;
            if instance.world.placed().is_none() {
                at_fault = instance.by.as_ref().map(|by| by.entity);
            }
            match instance.parent {
                Some(parent) if parent < i => i = parent,
                _ => return at_fault,
            }
        }
    }

    /// What the file states of definition `#definition` against what the reader placed in it.
    pub(super) fn judged(&self, definition: u64, stated: Stated, limits: &Limits) -> Judged {
        if !self.parts.contains_key(&definition) {
            return Judged::Skipped(Why::NotRead);
        }
        let assembly = self.assemblies.get(&definition);
        match stated {
            Stated::Children(stated) => match assembly.map_or(Ok(0), |a| a.children) {
                Ok(found) => counted(stated, found),
                Err(why) => Judged::Skipped(why),
            },
            Stated::Notional(stated, unit) => match assembly.map(|a| &a.notional) {
                Some(Ok(found)) => judged_notional(stated, unit, found, limits),
                Some(Err(why)) => Judged::Skipped(*why),
                None => Judged::Skipped(Why::NoChildren),
            },
        }
    }

    /// What the solids, or `sheets`, in and below each instance add up to, in its frame, when `own`
    /// has those of a definition's own bodies in its frame.
    pub(super) fn sums(&self, sheets: bool, mut own: impl FnMut(u64) -> Totals) -> Vec<Totals> {
        let of_kind = |l: &LackingUses| if sheets { l.sheets } else { l.solids };
        let instances = &self.tree.instances;
        let mut out = vec![Totals::Known(Sum::NONE); instances.len()];
        // What an instance places stands after it, so it has its sum when the instance needs it.
        for (i, instance) in instances.iter().enumerate().rev() {
            let part = self.tree.parts.get(instance.part);
            let mut total = part.map_or(Totals::Unknown(Why::NotRead), |p| own(p.definition));
            if let (Totals::Known(_), Some(why)) = (total, self.incomplete(i, of_kind)) {
                total = Totals::Unknown(why);
            }
            for &c in self.children.get(i).map_or(&[][..], Vec::as_slice) {
                let Totals::Known(sum) = total else { break };
                total = match self.moved(c, &out) {
                    Totals::Known(more) => Totals::Known(sum.and(&more)),
                    unknown @ Totals::Unknown(_) => unknown,
                };
            }
            if let Some(slot) = out.get_mut(i) {
                *slot = total;
            }
        }
        out
    }

    /// What occurrence `#occurrence` places adds up to in the frame of the assembly it is in
    /// (`sums`: [`Self::sums`]).
    pub(super) fn of_occurrence(&self, occurrence: u64, sums: &[Totals]) -> Totals {
        match self.occurrences.get(&occurrence) {
            Some(&i) => self.moved(i, sums),
            None => Totals::Unknown(Why::NotRead),
        }
    }

    /// The definition of the assembly instance `i` is placed in, where the file means another
    /// amount of the part than the one that has a place (four screws at the place of the first).
    fn amount_elsewhere(&self, i: usize) -> Option<u64> {
        let instance = self.tree.instances.get(i)?;
        instance
            .by
            .as_ref()?
            .quantity
            .filter(|quantity| !quantity.is_one())?;
        let assembly = self.tree.instances.get(instance.parent?)?.part;
        self.tree.parts.get(assembly).map(|p| p.definition)
    }

    /// The sum of instance `i` in the frame it is placed in.
    fn moved(&self, i: usize, sums: &[Totals]) -> Totals {
        let Some(&Totals::Known(sum)) = sums.get(i) else {
            return sums
                .get(i)
                .copied()
                .unwrap_or(Totals::Unknown(Why::NotRead));
        };
        // Nothing there: where it is does not matter.
        if !sum.any {
            return Totals::Known(sum);
        }
        if let Some(definition) = self.amount_elsewhere(i) {
            return Totals::Unknown(Why::Incomplete { definition });
        }
        let local = match self.local(i) {
            Ok(local) => local,
            Err(why) => return Totals::Unknown(why),
        };
        let by = self.tree.instances.get(i).and_then(|i| i.by.as_ref());
        let written = self.tree.instances.get(i).map(|i| i.written);
        match (sum.moved(&local, written.unwrap_or_default()), by) {
            (Some(sum), _) => Totals::Known(sum),
            (None, Some(by)) => Totals::Unknown(Why::Stretched {
                occurrence: by.entity,
            }),
            (None, None) => Totals::Unknown(Why::NotRead),
        }
    }

    /// The definitions with an instance at or below one that an occurrence in `occurrences`
    /// places.
    pub(super) fn below(&self, occurrences: &[u64]) -> Vec<u64> {
        let mut wanted = vec![false; self.tree.instances.len()];
        for o in occurrences {
            if let Some(w) = self.occurrences.get(o).and_then(|&i| wanted.get_mut(i)) {
                *w = true;
            }
        }
        let mut out = Vec::new();
        for i in 0..wanted.len() {
            if wanted.get(i) != Some(&true) {
                continue;
            }
            let part = self.tree.instances.get(i).map(|i| i.part);
            if let Some(part) = part.and_then(|p| self.tree.parts.get(p)) {
                out.push(part.definition);
            }
            for &c in self.children.get(i).map_or(&[][..], Vec::as_slice) {
                if let Some(w) = wanted.get_mut(c) {
                    *w = true;
                }
            }
        }
        out
    }
}

impl From<LeftOutUse> for Why {
    fn from(LeftOutUse { occurrence, why }: LeftOutUse) -> Self {
        Self::UseLeftOut { occurrence, why }
    }
}

impl Sum {
    /// These bodies moved by `map`, which may be off by `written`; `None` for a map that does not
    /// scale every direction alike, which gives no area from the area alone.
    fn moved(&self, map: &Affine, written: Written) -> Option<Self> {
        let [x, y, z] = [map.x_axis(), map.y_axis(), map.z_axis()].map(|a| norm(a.to_array()));
        let scale = (x + y + z) / 3.0;
        let even = |l: f64| (l - scale).abs() <= SIMILAR * scale;
        let square = |a: Vec3, b: Vec3| a.dot(b).abs() <= SIMILAR * scale * scale;
        let (ax, ay, az) = (map.x_axis(), map.y_axis(), map.z_axis());
        if !(map.is_finite() && scale > 0.0 && even(x) && even(y) && even(z))
            || !(square(ax, ay) && square(ay, az) && square(az, ax))
        {
            return None;
        }
        let (by_area, by_volume) = (scale * scale, scale * scale * scale);
        let centre = |sum: [f64; 3], w: f64, by: f64| {
            let [x, y, z] = sum;
            let moved = map.apply_vec(Vec3::new(x, y, z)) + map.translation_part() * w;
            [moved.x * by, moved.y * by, moved.z * by]
        };
        // What this place adds to what those further in do, each by the distance at its own level.
        let [of_volume, of_area] = self.written;
        let off = |before: f64, sum: [f64; 3], w: f64, by: f64| {
            (before + written.moved(sum, w)) * scale * by
        };
        Some(Self {
            written: [
                off(of_volume, self.by_volume, self.volume, by_volume),
                off(of_area, self.by_area, self.area, by_area),
            ],
            volume: self.volume * by_volume,
            area: self.area * by_area,
            by_volume: centre(self.by_volume, self.volume, by_volume),
            by_area: centre(self.by_area, self.area, by_area),
            ..*self
        })
    }
}

/// How far the map from what stands at `world` to the frame of `parent` may be off by rounding, made
/// of the two: its origin, and what it makes of the vector (1, 1, 1). A parent that does not scale
/// every direction alike has the more of it, by its conditioning.
pub(super) fn rounding(parent: &Affine, world: &Affine) -> Option<[f64; 2]> {
    let size =
        |map: &Affine| norm([map.x_axis(), map.y_axis(), map.z_axis()].map(|a| norm(a.to_array())));
    let from = |map: &Affine| norm(map.translation_part().to_array());
    let back = size(&parent.inverse()?);
    // Three for a map that turns and scales alike.
    let uneven = size(parent) * back / 3.0;
    let each = ROUNDING * uneven * uneven * back;
    Some([each * (from(world) + from(parent)), each * size(world)])
}

/// The assembly an occurrence the practice counts (`e`) is in: the definition's entity id.
fn relating(e: &Instance) -> Option<u64> {
    let own = e.record("NEXT_ASSEMBLY_USAGE_OCCURRENCE")?;
    let relationship = if e.is_complex() {
        e.record("PRODUCT_DEFINITION_RELATIONSHIP")?
    } else {
        own
    };
    relationship.get(3)?.as_ref_id()
}

/// The sums over an assembly's children, in its frame (mm), of the origin of what each places
/// and of the vector (1, 1, 1) of its axes: a notional solid's centre is some way along it.
#[derive(Clone, Copy, Default)]
struct Notional {
    origins: [Total; 3],
    diagonals: [Total; 3],
    /// How many children there are.
    n: f64,
}

impl Notional {
    /// The centroid of solids whose centre is at `centre` on each axis, and how far it may be off.
    fn centroid(&self, centre: f64) -> ([f64; 3], f64) {
        let (mut at, mut error) = ([0.0; 3], [0.0; 3]);
        let sums = self.origins.iter().zip(&self.diagonals);
        for ((at, error), (origin, diagonal)) in at.iter_mut().zip(&mut error).zip(sums) {
            let along = diagonal.value * centre;
            *at = (origin.value + along) / self.n;
            let rounding = 4.0 * f64::EPSILON * (origin.value.abs() + along.abs());
            *error = (origin.error + centre.abs() * diagonal.error + rounding) / self.n;
        }
        (at, norm(error))
    }
}

/// A notional solids centroid against the children's. The practice gives the notional solid no
/// unit: a file in inches may mean ten of them, or 10 mm, and the centroid is right when it is
/// so for either. Where rounding could take it over the limit nothing is said of it.
fn judged_notional(stated: [f64; 3], unit: f64, notional: &Notional, limits: &Limits) -> Judged {
    let (mut uncertain, mut nearest) = (false, None::<([f64; 3], Compared)>);
    for centre in [CENTRE, CENTRE * unit] {
        let (found, error) = notional.centroid(centre);
        let off = apart(stated, found);
        let Some(limit) = limits.notional.of(norm(found)).filter(|_| off.is_finite()) else {
            return Judged::Skipped(Why::TooLarge);
        };
        let compared = Compared { off, limit };
        // Nothing is within a limit that is none, or below 0, however uncertain.
        if !limit.is_nan() {
            // The limit goes by the centroid found, and may be off with it.
            let error = error * (1.0 + 2.0 * limits.notional.of_size)
                + 8.0 * f64::EPSILON * (norm(stated) + norm(found) + limit);
            if ![limit, error].iter().all(|x| x.is_finite()) {
                return Judged::Skipped(Why::TooLarge);
            }
            if off + error <= limit {
                return Judged::Matches(Some(compared));
            }
            uncertain |= off - error <= limit;
        }
        if nearest.is_none_or(|(_, nearest)| off < nearest.off) {
            nearest = Some((found, compared));
        }
    }
    let Some((found, compared)) = nearest.filter(|_| !uncertain) else {
        return Judged::Skipped(Why::Uncertain);
    };
    Judged::Off {
        stated: Value::Point(stated),
        found: Value::Point(found),
        compared: Some(compared),
    }
}
