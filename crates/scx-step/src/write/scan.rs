// Written for solidcorex. Apache-2.0.
//! Point clouds (AP242 editions 2 to 4). Only scanned data items belong in a
//! `SCAN_DATA_SHAPE_REPRESENTATION`, and a `SCANNED_DATA_ITEM` may only be used in such a
//! representation (WR1). The part's shape carries the placements.

use core::fmt;
use std::collections::BTreeMap;

use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::protocol::Ap242Edition;

use super::{WriteError, WriteOptions, axis_item, r, refs, s};
use crate::tessellated::{MAX_CLOUD_POINTS, MAX_COORDINATE};

/// The first edition with both `POINT_CLOUD_DATASET` and `SCAN_DATA_SHAPE_REPRESENTATION`.
pub(super) const FIRST: Ap242Edition = Ap242Edition::Second;

/// A scan in a part's frame: a point cloud, and with [`Self::more_clouds`] several. To place it
/// independently of a body, give it a part of its own and place that part with one or more
/// [children](super::Child). Each occurrence shares the same local samples. A scan contributes
/// no body or volume.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Scan {
    /// The name of the `POINT_CLOUD_DATASET`, and of the `SCAN_3D_MODEL` where there is a device.
    pub name: String,
    /// The part in the list of parts.
    pub part: usize,
    /// The samples in order, in local millimetres.
    pub points: Vec<Point3>,
    /// Local direction ratios, one triple per sample. The reader normalizes nonzero
    /// directions and keeps a zero triple as zero. `None` means no normal channel.
    pub normals: Option<Vec<Vec3>>,
    /// Red, green and blue, one triple per sample. Black is distinct from no channel.
    pub colours: Option<Vec<[u8; 3]>>,
    /// One finite value per sample. Zero is distinct from no channel.
    pub intensities: Option<Vec<f64>>,
    /// The device at acquisition. Its frame describes the device only.
    pub scanner: Option<Scanner>,
    /// The scan's other devices, written after [`Self::scanner`] in this order.
    pub more_scanners: Vec<Scanner>,
    /// The scan's other clouds, written after its own points in this order. They need a device
    /// ([`ScanCause::NoScanner`]).
    pub more_clouds: Vec<Cloud>,
}

/// One of several clouds of a [`Scan`], in the scan's frame. The lists are as the scan's own.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Cloud {
    /// The name of the `POINT_CLOUD_DATASET`.
    pub name: String,
    /// The samples in order, in local millimetres.
    pub points: Vec<Point3>,
    /// Direction ratios, as [`Scan::normals`].
    pub normals: Option<Vec<Vec3>>,
    /// Red, green and blue, as [`Scan::colours`].
    pub colours: Option<Vec<[u8; 3]>>,
    /// Readings, as [`Scan::intensities`].
    pub intensities: Option<Vec<f64>>,
}

impl Cloud {
    /// A cloud with no channels.
    #[must_use]
    pub fn new(name: impl Into<String>, points: Vec<Point3>) -> Self {
        Self {
            name: name.into(),
            points,
            normals: None,
            colours: None,
            intensities: None,
        }
    }

    fn samples(&self) -> Samples<'_> {
        Samples {
            name: &self.name,
            points: &self.points,
            normals: self.normals.as_deref(),
            colours: self.colours.as_deref(),
            intensities: self.intensities.as_deref(),
        }
    }
}

/// One cloud, the scan's own or another of it.
#[derive(Clone, Copy)]
struct Samples<'a> {
    name: &'a str,
    points: &'a [Point3],
    normals: Option<&'a [Vec3]>,
    colours: Option<&'a [[u8; 3]]>,
    intensities: Option<&'a [f64]>,
}

impl Scan {
    /// One dataset of `part`, with no channels or scanner record.
    #[must_use]
    pub fn new(name: impl Into<String>, part: usize, points: Vec<Point3>) -> Self {
        Self {
            name: name.into(),
            part,
            points,
            normals: None,
            colours: None,
            intensities: None,
            scanner: None,
            more_scanners: Vec::new(),
            more_clouds: Vec::new(),
        }
    }

    /// Its clouds, its own first.
    fn clouds(&self) -> impl Iterator<Item = Samples<'_>> {
        core::iter::once(self.own()).chain(self.more_clouds.iter().map(Cloud::samples))
    }

    fn own(&self) -> Samples<'_> {
        Samples {
            name: &self.name,
            points: &self.points,
            normals: self.normals.as_deref(),
            colours: self.colours.as_deref(),
            intensities: self.intensities.as_deref(),
        }
    }

    /// Its devices, in the order they are written.
    fn scanners(&self) -> impl Iterator<Item = &Scanner> {
        self.scanner.iter().chain(&self.more_scanners)
    }
}

/// The `SCANNER_BASIC_PROPERTIES` of a device at acquisition.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Scanner {
    /// Name of the scanner record.
    pub name: String,
    /// The device's `scanner_identification`.
    pub identification: String,
    /// Device frame in the scan's local coordinates, with origin in millimetres.
    pub location: Frame,
    /// If supplied, a finite positive length in millimetres.
    pub uncertainty: Option<f64>,
}

impl Scanner {
    /// A scanner with no stated uncertainty.
    #[must_use]
    pub fn new(
        name: impl Into<String>,
        identification: impl Into<String>,
        location: Frame,
    ) -> Self {
        Self {
            name: name.into(),
            identification: identification.into(),
            location,
            uncertainty: None,
        }
    }
}

/// A list supplied alongside the points of a scan.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScanChannel {
    /// Direction ratios.
    Normals,
    /// RGB triples.
    Colours,
    /// Intensity readings.
    Intensities,
}

impl fmt::Display for ScanChannel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Normals => "normals",
            Self::Colours => "colours",
            Self::Intensities => "intensities",
        })
    }
}

/// Why a scan does not write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScanCause {
    /// The scan has no part in the list.
    NotAPart,
    /// A dataset must have at least one sample.
    Empty,
    /// A coordinate is non-finite or at least 1e9 mm in magnitude.
    Coordinate {
        /// The sample, counted from zero.
        point: usize,
    },
    /// A supplied channel must have exactly one entry per point.
    ChannelLength {
        /// The mismatched list.
        channel: ScanChannel,
        /// How many values were supplied.
        count: usize,
        /// How many points the dataset has.
        points: usize,
    },
    /// A direction ratio or intensity is not finite.
    ChannelValue {
        /// Which list holds the bad value.
        channel: ScanChannel,
        /// The sample, counted from zero.
        point: usize,
    },
    /// The uncertainty of one of its scanners is non-finite or not positive.
    ScannerUncertainty,
    /// It has several clouds and no scanner. Only a `SCAN_3D_MODEL` holds them together, and the
    /// schema wants at least one device in it.
    NoScanner,
    /// The dataset exceeds the remaining budget for points or for all values together.
    TooMany {
        /// How many entries it needs from that budget.
        count: usize,
        /// How many more are allowed.
        left: usize,
    },
    /// The chosen edition cannot hold scans.
    Edition {
        /// The first edition that holds them.
        first: Ap242Edition,
    },
}

impl ScanCause {
    /// The class of the cause.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooMany { .. } => ErrorKind::Exhausted,
            Self::Edition { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotAPart => "step_write_scan_not_a_part",
            Self::Empty => "step_write_scan_empty",
            Self::Coordinate { .. } => "step_write_scan_coordinate",
            Self::ChannelLength { .. } => "step_write_scan_channel_length",
            Self::ChannelValue { .. } => "step_write_scan_channel_value",
            Self::ScannerUncertainty => "step_write_scan_scanner_uncertainty",
            Self::NoScanner => "step_write_scan_no_scanner",
            Self::TooMany { .. } => "step_write_scan_too_many",
            Self::Edition { .. } => "step_write_scan_edition",
        }
    }
}

impl fmt::Display for ScanCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAPart => f.write_str("its part is not one of the parts"),
            Self::Empty => f.write_str("it has no samples"),
            Self::Coordinate { point } => write!(
                f,
                "sample {point} has a non-finite coordinate or one of magnitude 1e9 mm or more"
            ),
            Self::ChannelLength {
                channel,
                count,
                points,
            } => {
                write!(f, "it has {count} {channel} for {points} points")
            }
            Self::ChannelValue { channel, point } => {
                write!(f, "its {channel} have a non-finite value at sample {point}")
            }
            Self::ScannerUncertainty => {
                f.write_str("its scanner uncertainty must be a finite positive length")
            }
            Self::NoScanner => f.write_str("several clouds are one scan only with a scanner"),
            Self::TooMany { count, left } => write!(f, "it needs {count} entries with {left} left"),
            Self::Edition { first } => write!(f, "it needs edition {} of AP242", first.number()),
        }
    }
}

impl std::error::Error for ScanCause {}

/// How many samples are looked at or written between two looks at the caller's stop.
pub(super) const BLOCK: usize = 4096;

/// [`WriteError::Cancelled`] once the caller asks to stop. `stopped` is
/// [`Stop::is_set`](scx_num::budget::Stop::is_set).
pub(super) fn go_on(stopped: &dyn Fn() -> bool) -> Result<(), WriteError> {
    if stopped() {
        return Err(WriteError::Cancelled);
    }
    Ok(())
}

/// Count each reachable dataset once, before making any instances or splitting into files.
/// Hears a stop before each scan, also one of a part that is in no place, and in each block of
/// samples.
pub(super) fn check(
    opts: &WriteOptions,
    reach: &[bool],
    stopped: &dyn Fn() -> bool,
) -> Result<BTreeMap<usize, Vec<usize>>, WriteError> {
    let mut by_part = BTreeMap::<_, Vec<_>>::new();
    let mut left = Left {
        points: MAX_CLOUD_POINTS,
        entries: opts.max_scan_points,
    };
    for (k, scan) in opts.scans.iter().enumerate() {
        go_on(stopped)?;
        let fault = |cause| WriteError::Scan { scan: k, cause };
        match reach.get(scan.part) {
            None => return Err(fault(ScanCause::NotAPart)),
            Some(false) => continue,
            Some(true) => {}
        }
        for (at, cloud) in scan.clouds().enumerate() {
            // Its own cloud is the scan itself, and so are its devices.
            let fault = |cause| match at.checked_sub(1) {
                None => fault(cause),
                Some(cloud) => WriteError::ScanCloud {
                    scan: k,
                    cloud,
                    cause,
                },
            };
            if cloud.points.is_empty() {
                return Err(fault(ScanCause::Empty));
            }
            if at == 0 {
                devices(scan).map_err(fault)?;
            }
            left.take(cloud).map_err(fault)?;
            samples(cloud, stopped, fault)?;
        }
        by_part.entry(scan.part).or_default().push(k);
    }
    Ok(by_part)
}

/// Whether the devices of `scan` can be written, and hold its clouds together.
fn devices(scan: &Scan) -> Result<(), ScanCause> {
    let mut uncertain = scan.scanners().filter_map(|s| s.uncertainty);
    if uncertain.any(|u| !u.is_finite() || u <= 0.0) {
        return Err(ScanCause::ScannerUncertainty);
    }
    if !scan.more_clouds.is_empty() && scan.scanners().next().is_none() {
        return Err(ScanCause::NoScanner);
    }
    Ok(())
}

/// What the clouds of all scans together may still have.
struct Left {
    /// Points, as many as the reader takes.
    points: usize,
    /// Points and channel entries, as many as the caller allows.
    entries: usize,
}

impl Left {
    /// Count `cloud`, whose channels have one entry per point.
    fn take(&mut self, cloud: Samples<'_>) -> Result<(), ScanCause> {
        let count = cloud.points.len();
        let mut entries = count;
        for (channel, len) in [
            (ScanChannel::Normals, cloud.normals.map(<[_]>::len)),
            (ScanChannel::Colours, cloud.colours.map(<[_]>::len)),
            (ScanChannel::Intensities, cloud.intensities.map(<[_]>::len)),
        ] {
            if let Some(len) = len {
                if len != count {
                    return Err(ScanCause::ChannelLength {
                        channel,
                        count: len,
                        points: count,
                    });
                }
                entries = entries.saturating_add(len);
            }
        }
        // The reader limits coordinates. The caller budgets for the channels too.
        for (count, left) in [(count, &mut self.points), (entries, &mut self.entries)] {
            *left = left
                .checked_sub(count)
                .ok_or(ScanCause::TooMany { count, left: *left })?;
        }
        Ok(())
    }
}

/// Check the values of `cloud`.
fn samples(
    cloud: Samples<'_>,
    stopped: &dyn Fn() -> bool,
    fault: impl Fn(ScanCause) -> WriteError,
) -> Result<(), WriteError> {
    validate(
        cloud.points,
        stopped,
        |p| p.to_array().iter().all(|c| c.abs() < MAX_COORDINATE),
        |point| fault(ScanCause::Coordinate { point }),
    )?;
    let bad = |channel| {
        let fault = &fault;
        move |point| fault(ScanCause::ChannelValue { channel, point })
    };
    if let Some(normals) = cloud.normals {
        validate(
            normals,
            stopped,
            |n| n.is_finite(),
            bad(ScanChannel::Normals),
        )?;
    }
    if let Some(intensities) = cloud.intensities {
        validate(
            intensities,
            stopped,
            |i| i.is_finite(),
            bad(ScanChannel::Intensities),
        )?;
    }
    Ok(())
}

/// Check one list in order, naming the first bad sample. RGB bytes are valid by construction.
fn validate<T>(
    values: &[T],
    stopped: &dyn Fn() -> bool,
    valid: impl Fn(&T) -> bool,
    fault: impl Fn(usize) -> WriteError,
) -> Result<(), WriteError> {
    for (k, block) in values.chunks(BLOCK).enumerate() {
        go_on(stopped)?;
        if let Some(at) = block.iter().position(|v| !valid(v)) {
            return Err(fault(k * BLOCK + at));
        }
    }
    Ok(())
}

/// Keep the same stop interval when copying a scan into a split file and forming
/// each of its Part 21 lists.
fn mapped<T, U>(
    values: &[T],
    stopped: &dyn Fn() -> bool,
    map: impl Fn(&T) -> U,
) -> Result<Vec<U>, WriteError> {
    go_on(stopped)?;
    let mut rows = Vec::with_capacity(values.len());
    for (i, block) in values.chunks(BLOCK).enumerate() {
        if i != 0 {
            go_on(stopped)?;
        }
        rows.extend(block.iter().map(&map));
    }
    Ok(rows)
}

impl Samples<'_> {
    /// Copy one checked cloud. Its first block of points is always nonempty.
    fn copied(&self, stopped: &dyn Fn() -> bool) -> Result<Cloud, WriteError> {
        fn copy<T: Copy>(
            values: Option<&[T]>,
            stopped: &dyn Fn() -> bool,
        ) -> Result<Option<Vec<T>>, WriteError> {
            values.map(|v| mapped(v, stopped, |x| *x)).transpose()
        }
        Ok(Cloud {
            points: mapped(self.points, stopped, |p| *p)?,
            name: self.name.to_owned(),
            normals: copy(self.normals, stopped)?,
            colours: copy(self.colours, stopped)?,
            intensities: copy(self.intensities, stopped)?,
        })
    }
}

impl Scan {
    /// Copy one checked scan.
    pub(super) fn for_file(&self, stopped: &dyn Fn() -> bool) -> Result<Self, WriteError> {
        let own = self.own().copied(stopped)?;
        let more = self.more_clouds.iter();
        Ok(Self {
            name: own.name,
            part: self.part,
            points: own.points,
            normals: own.normals,
            colours: own.colours,
            intensities: own.intensities,
            scanner: self.scanner.clone(),
            more_scanners: self.more_scanners.clone(),
            more_clouds: more
                .map(|c| c.samples().copied(stopped))
                .collect::<Result<_, _>>()?,
        })
    }
}

fn list<T>(
    values: &[T],
    stopped: &dyn Fn() -> bool,
    param: impl Fn(&T) -> Param,
) -> Result<Param, WriteError> {
    mapped(values, stopped, param).map(Param::List)
}

/// AP242 editions 2–4 allow any combination of the three subtypes. A single leaf
/// inherits the name and coordinates in order. With several leaves each declaring
/// type supplies its own attributes once (Part 21 external mapping).
/// The points are in the length unit of `w`. The normals are ratios, and have none.
fn dataset(
    w: &Writer,
    cloud: Samples<'_>,
    stopped: &dyn Fn() -> bool,
) -> Result<Instance, WriteError> {
    let triple = |xyz: [f64; 3]| Param::List(xyz.map(Param::Real).to_vec());
    let points = list(cloud.points, stopped, |p| {
        triple(p.to_array().map(|mm| w.length(mm)))
    })?;
    let mut channels = Vec::new();
    if let Some(rgb) = cloud.colours {
        let values = list(rgb, stopped, |c| {
            Param::List(c.map(|v| Param::Int(i64::from(v))).to_vec())
        })?;
        channels.push(("POINT_CLOUD_DATASET_WITH_COLOURS", values));
    }
    if let Some(intensities) = cloud.intensities {
        let values = list(intensities, stopped, |i| Param::Real(*i))?;
        channels.push(("POINT_CLOUD_DATASET_WITH_INTENSITIES", values));
    }
    if let Some(normals) = cloud.normals {
        let values = list(normals, stopped, |n| triple(n.to_array()))?;
        channels.push(("POINT_CLOUD_DATASET_WITH_NORMALS", values));
    }
    let name = s(cloud.name);
    if channels.is_empty() {
        return Ok(Instance::simple("POINT_CLOUD_DATASET", vec![name, points]));
    }
    if channels.len() == 1
        && let Some((kind, values)) = channels.pop()
    {
        return Ok(Instance::simple(kind, vec![name, points, values]));
    }
    let mut records = vec![
        Record::new("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
        Record::new("POINT_CLOUD_DATASET", vec![points]),
        Record::new("REPRESENTATION_ITEM", vec![name]),
        Record::new("SCANNED_DATA_ITEM", vec![]),
    ];
    records.extend(
        channels
            .into_iter()
            .map(|(kind, values)| Record::new(kind, vec![values])),
    );
    Ok(Instance::complex(records))
}

/// The devices and clouds of one scan. Even identical properties belong to separate acquisitions.
/// Hears a stop before each device.
fn model(
    w: &mut Writer,
    scan: &Scan,
    datasets: &[u64],
    stopped: &dyn Fn() -> bool,
) -> Result<u64, WriteError> {
    let mut devices = Vec::new();
    for scanner in scan.scanners() {
        go_on(stopped)?;
        let location = axis_item(w, "", &scanner.location)?;
        devices.push(w.add_distinct(Instance::simple(
            "SCANNER_BASIC_PROPERTIES",
            vec![
                s(&scanner.name),
                s(&scanner.identification),
                r(location),
                scanner
                    .uncertainty
                    .map_or(Param::Unset, |mm| Param::Real(w.length(mm))),
            ],
        ))?);
    }
    Ok(w.add_distinct(Instance::simple(
        "SCAN_3D_MODEL",
        vec![s(&scan.name), refs(&devices), refs(datasets)],
    ))?)
}

/// Write distinct datasets, even for two equal lists. Their context gives the file's length
/// unit. Hears a stop before each dataset and in each block of samples.
pub(super) fn write(
    w: &mut Writer,
    scans: &[Scan],
    indices: &[usize],
    name: &str,
    shape: u64,
    ctx: u64,
    stopped: &dyn Fn() -> bool,
) -> Result<Vec<(usize, u64)>, WriteError> {
    let mut datasets = Vec::new();
    for (k, scan) in indices.iter().filter_map(|&k| Some((k, scans.get(k)?))) {
        let mut ids = Vec::new();
        for cloud in scan.clouds() {
            go_on(stopped)?;
            ids.push(w.add_distinct_with(dataset(w, cloud, stopped)?, stopped)?);
        }
        datasets.push((k, scan, ids));
    }
    // Both sets on a SCAN_3D_MODEL must be nonempty. Without a device, the
    // dataset itself is the item in the representation and in Written::scans.
    let mut written = Vec::with_capacity(datasets.len());
    for (k, scan, ids) in datasets {
        let item = match ids[..] {
            [alone] if scan.scanners().next().is_none() => alone,
            _ => model(w, scan, &ids, stopped)?,
        };
        written.push((k, item));
    }
    let items: Vec<_> = written.iter().map(|&(_, item)| item).collect();
    let rep = w.add_distinct(Instance::simple(
        "SCAN_DATA_SHAPE_REPRESENTATION",
        vec![s(name), refs(&items), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_REPRESENTATION_RELATIONSHIP",
        vec![s(""), s(""), r(shape), r(rep)],
    ))?;
    Ok(written)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::sync::atomic::{AtomicUsize, Ordering};

    use super::*;

    /// Three blocks of samples, the last sample `last`.
    fn large(part: usize, last: f64) -> Scan {
        let mut points = vec![Point3::ORIGIN; 3 * BLOCK - 1];
        points.push(Point3::new(last, 0.0, 0.0));
        Scan::new("large", part, points)
    }

    /// What `f` gives with a stop that is set after `free` looks at it, and how many looks it took.
    fn stopping<T>(free: usize, f: impl FnOnce(&dyn Fn() -> bool) -> T) -> (T, usize) {
        let looks = AtomicUsize::new(0);
        let out = f(&|| looks.fetch_add(1, Ordering::Relaxed) >= free);
        (out, looks.into_inner())
    }

    /// The bad sample is in the last block: a stop set while the earlier ones are looked at is
    /// heard before it.
    #[test]
    fn a_late_stop_is_heard_inside_the_check_of_one_scan() {
        let opts = WriteOptions::default().with_scans([large(0, f64::NAN)], 3 * BLOCK);
        for free in 0..4 {
            let (got, looks) = stopping(free, |stopped| check(&opts, &[true], stopped));
            assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
            assert_eq!(looks, free + 1);
        }
        let (got, _) = stopping(4, |stopped| check(&opts, &[true], stopped));
        let cause = ScanCause::Coordinate {
            point: 3 * BLOCK - 1,
        };
        assert_eq!(got.unwrap_err(), WriteError::Scan { scan: 0, cause });
    }

    /// A scan of a part in no place counts for nothing, but the stop is looked at before it.
    #[test]
    fn a_stop_is_heard_between_scans_that_are_skipped() {
        let skipped = vec![large(0, 0.0); 3];
        let opts = WriteOptions::default().with_scans(skipped, 0);
        for free in 0..3 {
            let (got, _) = stopping(free, |stopped| check(&opts, &[false], stopped));
            assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
        }
        let (got, looks) = stopping(3, |stopped| check(&opts, &[false], stopped));
        assert!(got.unwrap().is_empty());
        assert_eq!(looks, 3);
    }

    /// The first cloud is one sample. The stop is heard in the blocks of the second.
    #[test]
    fn a_stop_in_another_cloud_ends_check_copy_and_write() {
        let mut scan = Scan::new("scan", 0, vec![Point3::ORIGIN]);
        scan.scanner = Some(Scanner::new("", "device", Frame::WORLD));
        scan.more_clouds = vec![Cloud::new("large", large(0, 1.0).points)];
        let opts = WriteOptions::default().with_scans([scan.clone()], 3 * BLOCK + 1);
        // One look before the scan, one at the first cloud and three at the blocks of the second.
        let (got, _) = stopping(4, |stop| check(&opts, &[true], stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
        let (got, looks) = stopping(5, |stop| check(&opts, &[true], stop));
        assert_eq!((got.unwrap().len(), looks), (1, 5));
        let (got, _) = stopping(3, |stop| scan.for_file(stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
        let (got, looks) = stopping(4, |stop| scan.for_file(stop));
        assert_eq!((got.unwrap(), looks), (scan, 4));
        let mut w = Writer::new();
        let (got, _) = stopping(5, |stop| {
            write(&mut w, &opts.scans, &[0], "part", 1, 2, stop)
        });
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
    }

    #[test]
    fn a_stop_in_a_channel_ends_check_copy_and_write() {
        let mut scan = large(0, 1.);
        scan.intensities = Some(vec![0.; scan.points.len()]);
        let opts = WriteOptions::default().with_scans([scan.clone()], 6 * BLOCK);
        // Allow all three point blocks and the first channel block. The check and
        // write also poll once before the scan. The copy starts at the first block.
        let (got, _) = stopping(5, |stop| check(&opts, &[true], stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
        let (got, _) = stopping(4, |stop| scan.for_file(stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
        let mut w = Writer::new();
        let (got, _) = stopping(5, |stop| {
            write(&mut w, &opts.scans, &[0], "part", 1, 2, stop)
        });
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
    }

    /// Bypass the input check so a bad value in the second intensity block
    /// distinguishes a stop during formatting from a check after the whole list.
    #[test]
    fn a_stop_while_formatting_intensities_precedes_the_next_block() {
        use crate::write::File;
        use scx_p21::{DataSection, Exchange, Header};

        let mut scan = large(0, 1.);
        let mut values = vec![0.; scan.points.len()];
        *values.get_mut(BLOCK).unwrap() = f64::NAN;
        scan.intensities = Some(values);
        let mut w = Writer::new();
        // One scan, six blocks built, then the instance and three point
        // blocks formatted. Stop at the end of the first intensity block.
        let scans = std::slice::from_ref(&scan);
        let (got, _) = stopping(11, |stop| write(&mut w, scans, &[0], "part", 1, 2, stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);
        assert!(w.is_empty());

        // The last instance in the final file is the same scan. Let the
        // first instance, the scan and its three point blocks through.
        let first = Instance::simple("A", vec![]);
        assert_eq!(w.add_distinct(first.clone()).unwrap(), 1);
        let last = dataset(&Writer::new(), scan.own(), &|| false).unwrap();
        let data = DataSection::new(None, vec![(1, first), (2, last)]).0;
        let ex = Exchange::new(Header::default(), data);
        let (got, _) = stopping(5, |stop| File::from_exchange(ex.clone(), true, stop));
        assert_eq!(got.unwrap_err(), WriteError::Cancelled);

        // One more block would reach the invalid value before any later
        // check. An end-of-file check alone therefore cannot pass this test.
        let (got, _) = stopping(6, |stop| File::from_exchange(ex, true, stop));
        assert!(matches!(
            got,
            Err(WriteError::Exchange(error))
                if error.id() == Some(2) && error.name() == "non_finite_real"
        ));
    }

    #[test]
    fn a_late_stop_is_heard_while_one_scan_is_written() {
        let scans = [large(0, 1.0)];
        // Scan, three blocks built, instance, three blocks formatted, commit.
        for free in 0..=9 {
            let mut w = Writer::new();
            let (got, _) = stopping(free, |stopped| {
                write(&mut w, &scans, &[0], "part", 1, 2, stopped)
            });
            if free < 9 {
                assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
            } else {
                assert_eq!(got.unwrap().len(), 1);
            }
        }
    }
}
