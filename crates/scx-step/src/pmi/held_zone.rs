// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What the zones of a file's tolerances hold, each zone read once. Any number of tolerances may
//! be of one zone, and any number of its projections from one feature, so what is read and what is
//! handed to a tolerance is within the room of the read ([`Room`](super::losses::Room)): past it a
//! tolerance has none of its zone's projections and planes, and [`losses`](super::losses) names
//! them.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::units::Units;

use super::{AffectedPlane, FileItem, Projection, Reader};

/// What one zone holds, by the file's entities: the definition of each projection, the shape
/// aspect of each plane.
#[derive(Default)]
struct HeldZone {
    projections: Vec<(u64, Projection<FileItem>)>,
    planes: Vec<(u64, AffectedPlane)>,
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
    /// The tolerances there was no room for their zone's projections and planes.
    without: BTreeSet<u64>,
}

impl HeldZones {
    /// The definitions of the projections and the aspects of the planes that the record of the
    /// tolerance `id` holds of `zone`.
    pub(super) fn of(&self, id: u64, zone: u64) -> (Vec<u64>, Vec<u64>) {
        let held = self.zones.get(&zone);
        held.filter(|_| !self.without.contains(&id))
            .map_or_else(Default::default, |z| {
                let projections = z.projections.iter().map(|p| p.0).collect();
                (projections, z.planes.iter().map(|p| p.0).collect())
            })
    }
}

impl Reader<'_> {
    /// The projections and the planes the record of the tolerance `id` holds of its `zone`: all
    /// that the zone holds, or none where they are more than the `left` visits.
    pub(super) fn of_zone(
        &self,
        id: u64,
        zone: u64,
        zones: &mut HeldZones,
        left: &mut usize,
    ) -> (Vec<Projection<FileItem>>, Vec<AffectedPlane>) {
        let units = &mut zones.units;
        let held = zones.zones.entry(zone).or_insert_with(|| {
            let projections = self.projections(zone, left);
            let planes = self.affected_planes(zone, units);
            let from = projections.iter().map(|(_, p)| match &*p.from {
                [] => 1,
                from => from.iter().map(size).sum(),
            });
            let size = from.sum::<usize>() + planes.len();
            HeldZone {
                projections,
                planes,
                size,
            }
        });
        let Some(rest) = left.checked_sub(held.size) else {
            zones.without.insert(id);
            return Default::default();
        };
        *left = rest;
        (
            held.projections.iter().map(|p| p.1.clone()).collect(),
            held.planes.iter().map(|p| p.1).collect(),
        )
    }
}

/// How many entities `item` names.
fn size(item: &FileItem) -> usize {
    match item {
        FileItem::CentreOf(faces) => faces.len(),
        _ => 1,
    }
}
