// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! Read a shared zone's projections, runout definitions and planes once. Count both the
//! original and each copy against the read's budget. Read its datum system against each
//! frame's own part, as for the references of the frame itself.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Instance, Param};
use scx_p21::units::Units;

use super::held::MAX_HELD;
use super::losses::{Room, attributes, compartments};
use super::{
    AffectedPlane, FileItem, FrameIds, Projection, Reader, Runout, RunoutReference, Tolerance,
    ZoneDirection, ZoneWithDatum,
};

/// A runout definition, with the part of the features it is measured from, where it names some.
struct HeldRunout {
    definition: u64,
    of: Option<u64>,
    runout: Runout<FileItem>,
}

impl HeldRunout {
    /// Whether a frame of the part `shape` can hold it.
    fn is_of(&self, shape: u64) -> bool {
        self.of.is_none_or(|of| of == shape)
    }
}

/// What one zone holds, by the file's entities: the definition of each projection, the shape
/// aspect of each plane and the definition of each runout.
#[derive(Default)]
struct HeldZone {
    projections: Vec<(u64, Projection<FileItem>)>,
    planes: Vec<(u64, AffectedPlane)>,
    runout: Vec<HeldRunout>,
    /// How many visits handing them to one tolerance takes.
    size: usize,
}

/// The units of each representation context, none where they cannot be read.
pub(super) type ContextUnits = BTreeMap<Option<u64>, Option<Units>>;

/// The zones read so far.
#[derive(Default)]
pub(super) struct HeldZones {
    zones: BTreeMap<u64, HeldZone>,
    units: ContextUnits,
    /// The frames for which the shared definitions and planes did not fit.
    without: BTreeSet<u64>,
    /// The part of each frame that shares its zone with one of another part, and so does not hold
    /// the runouts measured from features of that.
    elsewhere: BTreeMap<u64, u64>,
    /// Frames that hold the zone's own datum system and direction or orientation.
    pub(super) directed: BTreeSet<u64>,
}

impl HeldZones {
    /// The projection definitions, plane aspects and runout definitions held by frame `id`.
    pub(super) fn of(&self, id: u64, zone: u64) -> [Vec<u64>; 3] {
        let held = self.zones.get(&zone);
        held.filter(|_| !self.without.contains(&id))
            .map_or_else(Default::default, |z| {
                [
                    z.projections.iter().map(|p| p.0).collect(),
                    z.planes.iter().map(|p| p.0).collect(),
                    z.runout
                        .iter()
                        .filter(|r| self.elsewhere.get(&id).is_none_or(|&s| r.is_of(s)))
                        .map(|r| r.definition)
                        .collect(),
                ]
            })
    }
}

impl Reader<'_> {
    /// A plane angle in radians, never a length or a number without a unit.
    fn zone_angle(&self, value: &Param) -> Option<f64> {
        let id = value.as_ref_id()?;
        let e = self.find(id)?;
        if !e.has("PLANE_ANGLE_MEASURE_WITH_UNIT") || e.has("LENGTH_MEASURE_WITH_UNIT") {
            return None;
        }
        let (v, _, angle) = self.measure(id).ok()?;
        (angle && v.is_finite()).then_some(v)
    }

    /// The two subtypes are alternatives. An oriented zone takes an angle exactly when
    /// angular (ISO 10303-47, `oriented_tolerance_zone` WR1).
    fn direction(&self, e: &Instance) -> Option<ZoneDirection> {
        use ZoneDirection as D;
        let directed = "DIRECTED_TOLERANCE_ZONE";
        let oriented = "ORIENTED_TOLERANCE_ZONE";
        match (e.has(directed), e.has(oriented)) {
            (true, false) => {
                let [word] = attributes(e, directed, 7) else {
                    return None;
                };
                match word.as_enum()? {
                    "PARALLEL" => Some(D::DirectedParallel),
                    "PERPENDICULAR" => Some(D::DirectedPerpendicular),
                    "INCLUDING" => Some(D::Including),
                    "SYMMETRICAL_TO" => Some(D::SymmetricalTo),
                    "ANGULAR" => Some(D::DirectedAngular),
                    _ => None,
                }
            }
            (false, true) => {
                let [word, angle] = attributes(e, oriented, 7) else {
                    return None;
                };
                match (word.as_enum()?, angle) {
                    ("PARALLEL", Param::Unset) => Some(D::OrientedParallel),
                    ("PERPENDICULAR", Param::Unset) => Some(D::OrientedPerpendicular),
                    ("ANGULAR", value) => Some(D::OrientedAngular(self.zone_angle(value)?)),
                    _ => None,
                }
            }
            _ => None,
        }
    }

    /// Keep a zone's direction only with its own complete datum system. In particular,
    /// never borrow the frame's system when a zone has none.
    pub(super) fn zone_with_datum(
        &self,
        zone: u64,
        shape: u64,
        room: &mut Room,
        ids: &mut FrameIds,
    ) -> Option<ZoneWithDatum> {
        let e = self.find(zone)?;
        let direction = self.direction(e)?;
        let system = zone_system(e)?;
        let id = system.as_ref_id()?;
        let parts = compartments(self.find(id)?)?;
        if !(1..=3).contains(&parts.len())
            || self.shape(zone) != Some(shape)
            || self.shape(id) != Some(shape)
        {
            return None;
        }
        for part in parts {
            let c = part.as_ref_id()?;
            if !self.find(c)?.has("DATUM_REFERENCE_COMPARTMENT") || self.shape(c) != Some(shape) {
                return None;
            }
        }
        let systems = core::slice::from_ref(system);
        let (datums, references) = self.read_systems(systems, shape, room).ok()?;
        for c in &datums {
            let mut letters = BTreeSet::new();
            if c.references.is_empty() {
                return None;
            }
            for d in &c.references {
                if d.letters.is_empty() || !letters.insert(&d.letters) {
                    return None;
                }
            }
        }
        ids.datums.extend(references.datums);
        room.zones.directed.insert(ids.entity);
        Some(ZoneWithDatum { direction, datums })
    }

    /// The orientation's reference is a relationship, with two distinct roles. Do not
    /// substitute an absolute angle for one whose reference is missing or unreadable, or is of one
    /// more kind, or an end of which any item is of another part. Its ends are of one part, given with it: the zone's own need not be the part of
    /// each tolerance that shares it.
    fn runout_reference(
        &self,
        relation: &Param,
        left: &mut usize,
    ) -> Option<(u64, RunoutReference<FileItem>)> {
        let e = self.find(relation.as_ref_id()?)?;
        let [name, description, from, to] = e.record("SHAPE_ASPECT_RELATIONSHIP")? else {
            return None;
        };
        if e.records().len() > 1 {
            return None;
        }
        let name = name.as_str()?;
        let description = match description {
            Param::Unset => None,
            p => Some(p.as_str()?),
        };
        let start = from.as_ref_id()?;
        let shape = self.shape(start)?;
        // An end may be of this part and lead to features of another, by the members of a group,
        // the sources of a centre or the representation a usage names.
        let part = self.part_of(start)?;
        let mut items = |p: &Param| {
            let aspect = p.as_ref_id()?;
            if self.shape(aspect) != Some(shape) {
                return None;
            }
            self.items_on_part_within(Some(part), aspect, left)?.ok()
        };
        let relating = items(from)?;
        let related = items(to)?;
        let text = name.len().saturating_add(description.map_or(0, str::len));
        *left = left.checked_sub(text / super::MAX_TEXT)?;
        let reference = RunoutReference {
            name: name.to_owned(),
            description: description.map(str::to_owned),
            relating,
            related,
        };
        Some((shape, reference))
    }

    /// The angle belongs to the orientation, never to the tolerance itself.
    fn runout(&self, id: u64, left: &mut usize) -> Option<HeldRunout> {
        let definition = self.find(id)?;
        let kind = "RUNOUT_ZONE_DEFINITION";
        if !definition.has(kind)
            || definition.has("PROJECTED_ZONE_DEFINITION")
            || definition.has("NON_UNIFORM_ZONE_DEFINITION")
        {
            return None;
        }
        let [orientation] = attributes(definition, kind, 2) else {
            return None;
        };
        let e = self.find(orientation.as_ref_id()?)?;
        let base = "RUNOUT_ZONE_ORIENTATION";
        let relative = "RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION";
        let (angle, relation) = if e.is_complex() {
            if e.records().len() > 2 {
                return None;
            }
            let [angle] = e.record(base)? else {
                return None;
            };
            let [relation] = e.record(relative)? else {
                return None;
            };
            (angle, Some(relation))
        } else {
            match (e.name(), e.params()) {
                (name, [angle]) if name == base => (angle, None),
                (name, [angle, relation]) if name == relative => (angle, Some(relation)),
                _ => return None,
            }
        };
        let angle_rad = self.zone_angle(angle)?;
        let reference = match relation {
            Some(p) => Some(self.runout_reference(p, left)?),
            None => None,
        };
        let (of, reference) = reference.unzip();
        let runout = Runout {
            angle_rad,
            reference,
        };
        Some(HeldRunout {
            definition: id,
            of,
            runout,
        })
    }

    /// Read shared definitions once and count the items copied into each frame, which is of the
    /// part `shape`.
    pub(super) fn fill_zone(
        &self,
        id: u64,
        zone: u64,
        shape: u64,
        room: &mut Room,
        t: &mut Tolerance<FileItem>,
    ) {
        let (zones, left) = (&mut room.zones, &mut room.visits);
        let units = &mut zones.units;
        let held = zones.zones.entry(zone).or_insert_with(|| {
            let projections = self.projections(zone, left);
            let planes = self.affected_planes(zone, units);
            let from = projections.iter().map(|(_, p)| match &*p.from {
                [] => 1,
                from => from.iter().map(item_size).sum(),
            });
            let runout: Vec<_> = self
                .zone_definitions(zone)
                .iter()
                .take(MAX_HELD)
                .filter_map(|&d| self.runout(d, left))
                .collect();
            let references = runout.iter().filter_map(|r| r.runout.reference.as_ref());
            let mut size = from.sum::<usize>() + planes.len() + runout.len();
            for d in references {
                let text = d.name.len() + d.description.as_ref().map_or(0, String::len);
                size += text / super::MAX_TEXT;
                let ends = d.relating.iter().chain(&d.related);
                size += ends.map(item_size).sum::<usize>();
            }
            HeldZone {
                projections,
                planes,
                runout,
                size,
            }
        });
        let Some(rest) = left.checked_sub(held.size) else {
            zones.without.insert(id);
            return;
        };
        *left = rest;
        t.projected = held.projections.iter().map(|p| p.1.clone()).collect();
        t.affected_planes = held.planes.iter().map(|p| p.1).collect();
        let own = held.runout.iter().filter(|r| r.is_of(shape));
        t.runout = own.map(|r| r.runout.clone()).collect();
        if t.runout.len() < held.runout.len() {
            zones.elsewhere.insert(id, shape);
        }
    }
}

/// A system on the zone itself follows the four shape aspect and two zone attributes.
pub(super) fn zone_system(e: &Instance) -> Option<&Param> {
    attributes(e, "TOLERANCE_ZONE_WITH_DATUM", 6).first()
}

/// How many entities `item` names.
fn item_size(item: &FileItem) -> usize {
    match item {
        FileItem::CentreOf(faces) => faces.len(),
        _ => 1,
    }
}
