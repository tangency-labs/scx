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
    Judged, Limits, Property, Sum, Totals, Turns, Unread, apart, count, counted, is_occurrence,
    item_name, point,
};
use crate::products::{LackingUses, LeftOutUse, ProductTree};
use crate::turned::{Turn, Written, alike};

/// The name every assembly validation property carries.
pub(crate) const NAME: &str = "assembly validation property";

/// The coordinate, on each axis of what is placed, of its notional solid's centre.
const CENTRE: f64 = 10.0;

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
            let written = self.tree.instances.get(c).map(|i| i.written);
            let written = written.unwrap_or_default();
            let [turned, moved] = &mut notional.written;
            let [_, open] = written.moved([0.0; 3], 1.0);
            *turned += written.open;
            *moved += open;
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
        let scale = alike(map)?;
        let (by_area, by_volume) = (scale * scale, scale * scale * scale);
        let centre = |sum: [f64; 3], w: f64, by: f64| {
            let [x, y, z] = sum;
            let moved = map.apply_vec(Vec3::new(x, y, z)) + map.translation_part() * w;
            [moved.x * by, moved.y * by, moved.z * by]
        };
        // What this place adds to what those further in do, each by the distance at its own level.
        let [of_volume, of_area] = self.written;
        let [open_volume, open_area] = self.open;
        let off = |before: [f64; 2], sum: [f64; 3], w: f64, by: f64| {
            let [turn, open] = written.moved(sum, w);
            let [before_turn, before_open] = before;
            [
                (before_turn + turn) * scale * by,
                (before_open + open) * scale * by,
            ]
        };
        let [volume_off, volume_open] = off(
            [of_volume, open_volume],
            self.by_volume,
            self.volume,
            by_volume,
        );
        let [area_off, area_open] = off([of_area, open_area], self.by_area, self.area, by_area);
        let turns = match self.turns {
            Turns::None if written.rounded => Turns::One(Turn::of(written, *map)),
            Turns::One(turn) if !written.rounded => Turns::One(turn.moved(map)),
            Turns::None => Turns::None,
            Turns::One(_) | Turns::Several => Turns::Several,
        };
        let one = matches!(turns, Turns::One(_)) && written.rounded;
        let [volume, area] = self.others;
        let others = |before: f64, sum: [f64; 3], w: f64, by: f64| {
            let [_, open] = written.moved(sum, w);
            (before + if one { 0.0 } else { open }) * scale * by
        };
        Some(Self {
            others: [
                others(volume, self.by_volume, self.volume, by_volume),
                others(area, self.by_area, self.area, by_area),
            ],
            turns,
            written: [volume_off, area_off],
            open: [volume_open, area_open],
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
    /// The sums of how far the axes of their places may be turned at the most by the digits these are
    /// written with ([`Written::open`]), and of that by how far from the child's own origin the place turns it (mm).
    written: [f64; 2],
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

    /// How far the centroid of solids whose centre is at `centre` on each axis may be off by the
    /// digits the places are written with.
    fn digits(&self, centre: f64) -> f64 {
        let [turned, moved] = self.written;
        (turned * norm([centre; 3]) + moved) / self.n
    }
}

/// A notional solids centroid against the children's. The practice gives the notional solid no
/// unit: a file in inches may mean ten of them, or 10 mm, and the centroid is right when it is
/// so for either. Where rounding could take it over the limit nothing is said of it, and neither is
/// where it is over it by no more than the digits allow that the places are written with: they bound
/// how far it may be, and do not say that it may be there.
fn judged_notional(stated: [f64; 3], unit: f64, notional: &Notional, limits: &Limits) -> Judged {
    let (mut uncertain, mut nearest) = (None, None::<([f64; 3], Compared)>);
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
            if off - error <= limit {
                uncertain = uncertain.or(Some(Why::Uncertain));
            } else if limit >= 0.0 && off - error <= limit + notional.digits(centre) {
                uncertain = uncertain.or(Some(Why::FewDigits));
            }
        }
        if nearest.is_none_or(|(_, nearest)| off < nearest.off) {
            nearest = Some((found, compared));
        }
    }
    let Some((found, compared)) = nearest.filter(|_| uncertain.is_none()) else {
        return Judged::Skipped(uncertain.unwrap_or(Why::Uncertain));
    };
    Judged::Off {
        stated: Value::Point(stated),
        found: Value::Point(found),
        compared: Some(compared),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_base::hash::Rng;
    use scx_num::vector3d::Point3;
    use scx_p21::part42::geom::Placement;
    use scx_p21::product::Frame;

    use super::*;
    use crate::turned::Made;
    use crate::validation::{Near, centre};

    /// Places in places, up to eight deep, each of a pair of placements with origins up to 1e6 mm out
    /// and directions of six decimals: what is in the innermost is no further from where the exact
    /// directions put it than is said, and at the worst by more than a tenth of that.
    #[test]
    fn what_the_digits_allow_holds_for_places_in_places() {
        let mut draw = Rng::new(9347);
        let mut worst = 0.0_f64;
        for k in 0..5_000 {
            let mut three = |far: f64| [0; 3].map(|_| far * draw.next_signed_unit());
            let (volume, at) = (8.0, three(1e3));
            let mut exact = Point3::new(at[0], at[1], at[2]);
            let mut sum = Sum {
                volume,
                area: 24.0,
                by_volume: at.map(|x| x * volume),
                by_area: at.map(|x| x * 24.0),
                any: true,
                ..Sum::NONE
            };
            for _ in 0..=k % 8 {
                let mut made = || {
                    let origin = three(1e6);
                    let [z, x] = [three(1.0), three(1.0)].map(|[x, y, z]| {
                        let v = Vec3::new(x, y, z).normalized();
                        v.unwrap().to_array()
                    });
                    let of = |write: &dyn Fn(f64) -> f64| {
                        Made::frame(&Frame::Placement(Placement {
                            origin,
                            axis: Some(z.map(write)),
                            ref_direction: Some(x.map(write)),
                        }))
                    };
                    let written = of(&|x| format!("{x:.6}").parse().unwrap());
                    (of(&|x| x).unwrap(), written.unwrap())
                };
                let ((to, to_written), (from, from_written)) = (made(), made());
                exact = (*to.map() * from.map().inverse().unwrap()).apply(exact);
                let map = *to_written.map() * from_written.map().inverse().unwrap();
                let written = Written::of(&to_written, Some(&from_written));
                sum = sum.moved(&map, written).unwrap();
            }
            for (by, w, written) in [
                (sum.by_volume, sum.volume, sum.written[0]),
                (sum.by_area, sum.area, sum.written[1]),
            ] {
                let off = apart(by.map(|x| x / w), exact.to_array());
                let said = written / w;
                // 1e-6: the rounding of coordinates of some 1e7 mm.
                assert!(off <= said + 1e-6, "{k}: {off} {said}");
                worst = worst.max(off / said);
            }
        }
        assert!(worst > 0.1, "{worst}");
    }

    /// A body of volume 8 and area 24 with its centre at `at`.
    fn body(at: [f64; 3]) -> Sum {
        Sum {
            volume: 8.0,
            area: 24.0,
            by_volume: at.map(|x| x * 8.0),
            by_area: at.map(|x| x * 24.0),
            any: true,
            ..Sum::NONE
        }
    }

    /// The place with these axes at `origin`; `None` where they give no map.
    fn place(origin: [f64; 3], [z, x]: [[f64; 3]; 2]) -> Option<Made> {
        Made::frame(&Frame::Placement(Placement {
            origin,
            axis: Some(z),
            ref_direction: Some(x),
        }))
    }

    /// Z written (0.6, 0.8, 0) may be just that, or be rounded from what is 0.087 off. A right centre
    /// that the second would explain is not compared, one that is nearer to the origin differs, and so
    /// does one that neither explains. Where other digits show that such a Z would have more, 5 mm
    /// off differs.
    #[test]
    fn a_direction_that_seems_exact_leaves_a_centre_open() {
        let says = |x: [f64; 3], leaning: f64, further: f64| {
            let to = place([0.0; 3], [[0.6, 0.8, 0.0], x]).unwrap();
            let sum = body([0.0, 0.0, 100.0]);
            let sum = sum.moved(to.map(), Written::of(&to, None)).unwrap();
            let far = 100.0 + further;
            let (s, c) = scx_num::fmath::sin_cos(leaning);
            // Z turned about the z axis of the frame it is in.
            let at = [(0.6 * c - 0.8 * s) * far, (0.8 * c + 0.6 * s) * far, 0.0];
            centre(at, &sum, false, 20.0, Limits::default().centre)
        };
        let short = [0.8, -0.6, 0.0];
        assert!(matches!(says(short, 0.0, 0.0), Judged::Matches(_)));
        assert!(matches!(
            says(short, 0.05, 0.0),
            Judged::Skipped(Why::FewDigits)
        ));
        assert!(matches!(says(short, 0.05, 1.0), Judged::Off { .. }));
        assert!(matches!(says(short, 0.4, 0.0), Judged::Off { .. }));
        let long = [0.4, -0.3, 0.866_025_4];
        assert!(matches!(says(long, 0.05, 0.0), Judged::Off { .. }));
    }

    /// The right centre never differs, by volume or by area, where one place of up to three is
    /// written with one to six decimals: the turn the exact directions make of it is one that
    /// [`Turn::takes`] finds, or one that the digits leave open. But for a place whose directions are
    /// all of whole numbers: that is exact.
    #[test]
    fn a_right_centre_never_differs_for_the_digits_of_one_place() {
        let mut draw = Rng::new(1111);
        let (mut matched, mut open) = (0, 0);
        for k in 0..20_000 {
            let mut three = |far: f64| [0; 3].map(|_| far * draw.next_signed_unit());
            let at = three(1e3);
            let (mut exact, mut sum) = (Point3::new(at[0], at[1], at[2]), body(at));
            for level in 0..3 {
                let mut made = || {
                    let origin = three(1e3);
                    let axes = [three(1.0), three(1.0)]
                        .map(|[x, y, z]| Vec3::new(x, y, z).normalized().unwrap().to_array());
                    let n = 1 + k % 6;
                    let short = |x: f64| format!("{x:.n$}").parse().unwrap();
                    let written = if level == k % 3 {
                        axes.map(|v| v.map(short))
                    } else {
                        axes
                    };
                    let whole = written.iter().flatten().all(|x: &f64| x.fract() == 0.0);
                    let written = if whole { axes } else { written };
                    let exact = || place(origin, axes).unwrap();
                    // One decimal may leave the two directions along each other.
                    (exact(), place(origin, written).unwrap_or_else(exact))
                };
                let ((to, to_written), (from, from_written)) = (made(), made());
                exact = (*to.map() * from.map().inverse().unwrap()).apply(exact);
                let map = *to_written.map() * from_written.map().inverse().unwrap();
                let written = Written::of(&to_written, Some(&from_written));
                sum = sum.moved(&map, written).unwrap();
            }
            for by_area in [false, true] {
                let limit = Limits::default().centre;
                match centre(exact.to_array(), &sum, by_area, 10.0, limit) {
                    Judged::Matches(_) => matched += 1,
                    Judged::Skipped(Why::FewDigits) => open += 1,
                    _ => panic!("{k}, {by_area}"),
                }
            }
        }
        assert!(matched > 10_000 && open > 1_000, "{matched} {open}");
    }

    /// A right centre over its limit behind one placement with two to five decimals is found in nine of ten
    /// (the turns looked for keep the angle between the two directions as it is written), and else
    /// left open.
    #[test]
    fn most_right_centres_are_found_from_the_digits() {
        let mut draw = Rng::new(2390);
        let (mut found, mut open) = (0, 0);
        for k in 0..4_000 {
            let mut three = |far: f64| [0; 3].map(|_| far * draw.next_signed_unit());
            let (at, n) = (three(1e5), 2 + k % 4);
            let axes = [three(1.0), three(1.0)]
                .map(|[x, y, z]| Vec3::new(x, y, z).normalized().unwrap().to_array());
            let short = |x: f64| format!("{x:.n$}").parse().unwrap();
            let exact = place([0.0; 3], axes).unwrap();
            let Some(to) = place([0.0; 3], axes.map(|v| v.map(short))) else {
                continue;
            };
            let sum = body(at).moved(to.map(), Written::of(&to, None)).unwrap();
            let right = exact.map().apply(Point3::new(at[0], at[1], at[2]));
            let off = apart(right.to_array(), sum.by_volume.map(|x| x / sum.volume));
            if off <= 0.03 {
                continue;
            }
            for by_area in [false, true] {
                // To 0.03 mm, of something larger than the digits allow.
                match centre(right.to_array(), &sum, by_area, 1e9, Near::new(0.03, 0.0)) {
                    Judged::Matches(_) => found += 1,
                    Judged::Skipped(Why::FewDigits) => open += 1,
                    _ => panic!("{k}, {by_area}"),
                }
            }
        }
        assert!(found > 9 * open && open > 0, "{found} {open}");
    }

    /// With X written (0.7, 0.7, 0) a centre 105 mm out may be 5 mm round the axis, and not 5 mm
    /// further along x, by volume and by area. Where only one of two bodies stands in such a place,
    /// or they stand in two, the digits leave both open, and far enough off both differ.
    #[test]
    fn the_digits_of_several_places_leave_a_centre_open() {
        let (z, x) = ([0.0, 0.0, 1.0], [0.7, 0.7, 0.0]);
        let to = place([0.0; 3], [z, x]).unwrap();
        let placed = body([105.0, 5.0, 5.0]);
        let placed = placed.moved(to.map(), Written::of(&to, None)).unwrap();
        let twice = placed.moved(to.map(), Written::of(&to, None)).unwrap();
        for by_area in [false, true] {
            let says = |sum: &Sum, turn: f64, further: f64| {
                let [x, y, z] = sum.by_volume.map(|x| x / sum.volume);
                let (s, c) = scx_num::fmath::sin_cos(turn);
                let at = [x * c - y * s + further, x * s + y * c, z];
                centre(at, sum, by_area, 20.0, Limits::default().centre)
            };
            let open = |j: Judged| matches!(j, Judged::Skipped(Why::FewDigits));
            let off = |j: Judged| matches!(j, Judged::Off { .. });
            assert!(matches!(says(&placed, 0.05, 0.0), Judged::Matches(_)));
            assert!(off(says(&placed, 0.0, 5.0)));
            // X would be written (0.6, 0.8, 0) there.
            assert!(open(says(&placed, 0.086, 0.0)));
            for sum in [
                placed.and(&body([105.0, 5.0, 5.0])),
                placed.and(&placed),
                twice,
            ] {
                assert!(matches!(says(&sum, 0.0, 0.0), Judged::Matches(_)));
                assert!(open(says(&sum, 0.04, 0.0)));
                assert!(open(says(&sum, 0.0, 3.0)));
                assert!(off(says(&sum, 0.0, 60.0)));
            }
        }
    }
}
