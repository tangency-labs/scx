// Written for solidcorex. Apache-2.0.
//! The three independent resource references of a reading (QIF 3.0, issue 2426).

use super::{
    At, BTreeMap, BTreeSet, MeasurementDevice, ReadError, Reader, Skipped, Tree, Work, id,
};
use crate::read::tree::xml_space;
use crate::read::xml;

/// A device in this document's `MeasurementResources/MeasurementDevices`, keyed in
/// [`Results::devices`](super::Results::devices).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct DeviceId(pub u32);

/// A traceability in this document's `ManufacturingProcessTraceabilities`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProcessId(pub u32);

/// Where a reference belongs and the kind of target it requires.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResourceRole {
    /// A measurement device permitted by the characteristic item.
    PermittedDevice,
    /// A measurement device used for this reading.
    UsedDevice,
    /// A manufacturing process traceability named by this reading.
    ManufacturingProcess,
}

/// Why a local device or process could not be identified.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ResourceError {
    /// The number has no target in this document.
    Missing(u32),
    /// The number identifies something other than the required kind.
    WrongKind(u32),
    /// The number has a target of the required kind, and a second QIF element of this
    /// document, of any kind and anywhere, has the same number. None was chosen.
    Ambiguous(u32),
    /// The reference names another document. No local lookup was made.
    External {
        /// Local number of the external document.
        document: u32,
        /// The number in that document (`xId`).
        id: u32,
    },
    /// The reference names another document by a number that `ExternalQIFReferences` does
    /// not list.
    UnlistedDocument(u32),
    /// An invalid reference or a list member other than `Id`.
    Invalid,
    /// The list was present without any entries. QIF requires at least one.
    EmptyList,
    /// More than one list or more than one process reference. None was chosen.
    Repeated,
    /// Readings that share an item each repeat its permitted devices and what is wrong with
    /// them. Together these copies take more bytes than
    /// [`Limits::work`](crate::read::Limits::work), so this reading has no list of them.
    Limit,
}

/// The sections of the two tables, and the studies. A fault in their numbers makes a link or a
/// study unreadable, never the readings.
pub(super) const SECTIONS: [&str; 3] = [
    "MeasurementResources",
    "ManufacturingProcessTraceabilities",
    "Statistics",
];

/// The head of the QIF 3.0 substitution group and its members, including the
/// substitutions for `CMM` and `ManualMeasurementDevice` (`QIFMeasurementResources`).
pub(super) fn is_device(name: &str) -> bool {
    matches!(
        name,
        "MeasurementDevice"
            | "CMM"
            | "AACMM"
            | "CartesianCMM"
            | "MultipleCarriageCartesianCMM"
            | "ParallelLinkCMM"
            | "LightPenCMM"
            | "ManualMeasurementDevice"
            | "Microscope"
            | "Autocollimator"
            | "OpticalComparator"
            | "UniversalLengthMeasuring"
            | "LaserRadar"
            | "LaserTracker"
            | "ComputedTomography"
            | "Theodolite"
            | "Caliper"
            | "CaliperDial"
            | "CaliperDigital"
            | "Micrometer"
            | "MicrometerAnalog"
            | "MicrometerDigital"
            | "GageDevice"
            | "SineBar"
    )
}

/// Only XML white space may surround a link, a target number, a study's status word
/// or a calibration date. The device and master strings keep even that white space, but for the
/// device's name, a token.
pub(super) fn is_exact(parent: &str, name: &str) -> bool {
    match parent {
        "MeasurementDeviceIds" | "ResultsIds" => name == "Id",
        "StatisticalStudiesResults"
        | "StatisticalStudyPlans"
        | "SimpleStudyResults"
        | "SimpleStudyPlan"
        | "Calibration"
        | "CalibrationMaster" => true,
        "Status" => name == "StatsEvalStatusEnum",
        "MeasurementDevices" => is_device(name),
        "ManufacturingProcessTraceabilities" => name == "ManufacturingProcessTraceability",
        _ => {
            name == "ManufacturingProcessId"
                || (super::history::device_field(name) && is_device(parent))
        }
    }
}

/// How many QIF elements have each device number or number a link asks for, up to two.
pub(super) struct Numbers(BTreeMap<u32, u8>);

impl Numbers {
    /// Counts them in one more pass over the text, for the tree holds only what the results are
    /// read from. A document without devices or local links takes none.
    pub(super) fn count(tree: &Tree<'_>, nodes: usize) -> Result<Self, ReadError> {
        let numbers = tree.exact().filter_map(|e| match e.name() {
            "Id" | "ManufacturingProcessId" | "StudyId" if e.given("xId").is_none() => id(e.text()),
            kind if is_device(kind) => e.number(),
            _ => None,
        });
        let mut found: BTreeMap<_, _> = numbers.map(|number| (number, 0)).collect();
        if found.is_empty() {
            return Ok(Self(found));
        }
        // perf: a second look at the whole text, as the number of a device may stand anywhere.
        let mut reader = xml::Reader::new(tree.text(), nodes);
        while let Some(event) = reader.next_event()? {
            let xml::Event::Start(e) = event else {
                continue;
            };
            // An element of another namespace has no number of the document, but one of the
            // document's may stand inside it.
            if e.ours
                && let Some((_, value)) = e.given.iter().find(|(name, _)| name == "id")
                && let Some(number) = id(value.trim_matches(xml_space))
                && let Some(count) = found.get_mut(&number)
            {
                *count = (*count + 1).min(2);
            }
        }
        Ok(Self(found))
    }

    fn of(&self, number: u32) -> u8 {
        self.0.get(&number).copied().unwrap_or(0)
    }
}

/// Only direct members of these tables are targets. An element's name alone
/// says nothing about where in the document it was found.
pub(super) struct Tables {
    devices: BTreeSet<u32>,
    processes: BTreeSet<u32>,
    /// The result sets, which a study names. One whose number has a no-break space beside it
    /// is read, but has not the number a link asks for.
    pub(super) reports: BTreeSet<u32>,
    /// The documents of `ExternalQIFReferences`, by the same rule.
    pub(super) listed: BTreeSet<u32>,
    /// The simple study plans, which a study names.
    pub(super) study_plans: BTreeSet<u32>,
    numbers: Numbers,
    /// The bytes of the copies of permitted devices, counted apart from the reader's work so
    /// that they take no reading.
    copies: Work,
}

impl Tables {
    pub(super) fn read(
        root: At<'_, '_>,
        numbers: Numbers,
        most: usize,
        devices: &mut BTreeMap<DeviceId, MeasurementDevice>,
    ) -> Self {
        let section = |name: &'static str| {
            root.children()
                .filter(move |e| e.name() == name)
                .flat_map(At::children)
        };
        let [resources, traceabilities, statistics] = SECTIONS;
        // Of the resources only `MeasurementDevices` is kept.
        // Keep ambiguous numbers for link diagnostics, but never choose a history for one.
        let mut targets = BTreeSet::new();
        for device in section(resources).flat_map(At::children) {
            if is_device(device.name())
                && let Some(number) = device.number()
            {
                targets.insert(number);
                if numbers.of(number) == 1 {
                    devices.insert(DeviceId(number), MeasurementDevice::read(device));
                }
            }
        }
        let processes = section(traceabilities);
        let reports = section("Results")
            .filter(|e| e.name() == "MeasurementResultsSet")
            .flat_map(At::children);
        let study_plans = section(statistics)
            .filter(|e| e.name() == "StatisticalStudyPlans")
            .flat_map(At::children);
        Self {
            devices: targets,
            processes: processes
                .filter(|e| e.name() == "ManufacturingProcessTraceability")
                .filter_map(At::number)
                .collect(),
            reports: reports
                .filter(|e| e.name() == "MeasurementResults")
                .filter_map(At::exact_number)
                .collect(),
            listed: section("ExternalQIFReferences")
                .filter_map(At::exact_number)
                .collect(),
            study_plans: study_plans
                .filter(|e| e.name() == "SimpleStudyPlan")
                .filter_map(At::number)
                .collect(),
            numbers,
            copies: Work::new(most),
        }
    }
}

impl Reader<'_, '_> {
    /// The number of the one target that `link` names in this document.
    pub(super) fn local(
        &self,
        link: At<'_, '_>,
        targets: &BTreeSet<u32>,
    ) -> Result<u32, ResourceError> {
        let number = id(link.text()).ok_or(ResourceError::Invalid)?;
        if let Some(other) = link.given("xId") {
            let id = id(other).ok_or(ResourceError::Invalid)?;
            return Err(if self.resources.listed.contains(&number) {
                ResourceError::External {
                    document: number,
                    id,
                }
            } else {
                ResourceError::UnlistedDocument(number)
            });
        }
        match (targets.contains(&number), self.resources.numbers.of(number)) {
            // A target is always counted itself.
            (_, 0) => Err(ResourceError::Missing(number)),
            (true, 1) => Ok(number),
            (true, _) => Err(ResourceError::Ambiguous(number)),
            (false, _) => Err(ResourceError::WrongKind(number)),
        }
    }

    pub(super) fn devices(
        &mut self,
        owner: At<'_, '_>,
        role: ResourceRole,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Option<Vec<DeviceId>> {
        let problem = |why| Skipped::Resource {
            set,
            measurement,
            role,
            why,
        };
        let list = owner
            .only("MeasurementDeviceIds")
            .map_err(|_| lost.push(problem(ResourceError::Repeated)))
            .ok()??;
        if list.children().next().is_none() {
            lost.push(problem(ResourceError::EmptyList));
        }
        let before = lost.len();
        let mut devices = Vec::new();
        for entry in list.children() {
            let link = if entry.name() == "Id" {
                self.local(entry, &self.resources.devices)
            } else {
                Err(ResourceError::Invalid)
            };
            // Only an item is read again for each reading that names it.
            if role == ResourceRole::PermittedDevice {
                let bytes = link.map_or(size_of::<Skipped>(), |_| size_of::<DeviceId>());
                if self.resources.copies.spend(bytes).is_none() {
                    lost.truncate(before);
                    lost.push(problem(ResourceError::Limit));
                    return None;
                }
            }
            match link {
                Ok(number) => devices.push(DeviceId(number)),
                Err(why) => lost.push(problem(why)),
            }
        }
        Some(devices)
    }

    pub(super) fn process(
        &self,
        reading: At<'_, '_>,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Option<ProcessId> {
        let mut report = |why| {
            lost.push(Skipped::Resource {
                set,
                measurement,
                role: ResourceRole::ManufacturingProcess,
                why,
            });
        };
        let link = reading
            .only("ManufacturingProcessId")
            .map_err(|_| report(ResourceError::Repeated))
            .ok()??;
        self.local(link, &self.resources.processes)
            .map(ProcessId)
            .map_err(report)
            .ok()
    }
}
