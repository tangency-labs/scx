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

/// A point cloud in a part's frame. To place it independently of a body, give it
/// a part of its own and place that part with one or more [children](super::Child).
/// Each occurrence shares the same local samples. A scan contributes no body or volume.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Scan {
    /// The name of the `POINT_CLOUD_DATASET`.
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
        }
    }
}

/// The `SCANNER_BASIC_PROPERTIES` of one acquisition.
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
    /// The scanner's uncertainty is non-finite or not positive.
    ScannerUncertainty,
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
    let mut points_left = MAX_CLOUD_POINTS;
    let mut left = opts.max_scan_points;
    for (scan, cloud) in opts.scans.iter().enumerate() {
        go_on(stopped)?;
        let fault = |cause| WriteError::Scan { scan, cause };
        match reach.get(cloud.part) {
            None => return Err(fault(ScanCause::NotAPart)),
            Some(false) => continue,
            Some(true) => {}
        }
        let count = cloud.points.len();
        if count == 0 {
            return Err(fault(ScanCause::Empty));
        }
        if let Some(u) = cloud.scanner.as_ref().and_then(|s| s.uncertainty)
            && (!u.is_finite() || u <= 0.0)
        {
            return Err(fault(ScanCause::ScannerUncertainty));
        }
        let mut entries = count;
        for (channel, len) in [
            (ScanChannel::Normals, cloud.normals.as_ref().map(Vec::len)),
            (ScanChannel::Colours, cloud.colours.as_ref().map(Vec::len)),
            (
                ScanChannel::Intensities,
                cloud.intensities.as_ref().map(Vec::len),
            ),
        ] {
            if let Some(len) = len {
                if len != count {
                    return Err(fault(ScanCause::ChannelLength {
                        channel,
                        count: len,
                        points: count,
                    }));
                }
                entries = entries.saturating_add(len);
            }
        }
        // The reader limits coordinates. The caller budgets for the channels too.
        if count > points_left {
            return Err(fault(ScanCause::TooMany {
                count,
                left: points_left,
            }));
        }
        if entries > left {
            return Err(fault(ScanCause::TooMany {
                count: entries,
                left,
            }));
        }
        points_left -= count;
        left -= entries;
        validate(
            &cloud.points,
            stopped,
            |p| p.to_array().iter().all(|c| c.abs() < MAX_COORDINATE),
            |point| fault(ScanCause::Coordinate { point }),
        )?;
        let bad = |channel| move |point| fault(ScanCause::ChannelValue { channel, point });
        if let Some(normals) = &cloud.normals {
            validate(
                normals,
                stopped,
                |n| n.is_finite(),
                bad(ScanChannel::Normals),
            )?;
        }
        if let Some(intensities) = &cloud.intensities {
            validate(
                intensities,
                stopped,
                |i| i.is_finite(),
                bad(ScanChannel::Intensities),
            )?;
        }
        by_part.entry(cloud.part).or_default().push(scan);
    }
    Ok(by_part)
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

impl Scan {
    /// Copy one checked scan. Its first block of points is always nonempty.
    pub(super) fn for_file(&self, stopped: &dyn Fn() -> bool) -> Result<Self, WriteError> {
        fn copy<T: Copy>(
            values: Option<&[T]>,
            stopped: &dyn Fn() -> bool,
        ) -> Result<Option<Vec<T>>, WriteError> {
            values.map(|v| mapped(v, stopped, |x| *x)).transpose()
        }
        Ok(Self {
            points: mapped(&self.points, stopped, |p| *p)?,
            name: self.name.clone(),
            part: self.part,
            normals: copy(self.normals.as_deref(), stopped)?,
            colours: copy(self.colours.as_deref(), stopped)?,
            intensities: copy(self.intensities.as_deref(), stopped)?,
            scanner: self.scanner.clone(),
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
fn dataset(scan: &Scan, stopped: &dyn Fn() -> bool) -> Result<Instance, WriteError> {
    let triple = |xyz: [f64; 3]| Param::List(xyz.map(Param::Real).to_vec());
    let points = list(&scan.points, stopped, |p| triple(p.to_array()))?;
    let mut channels = Vec::new();
    if let Some(rgb) = &scan.colours {
        let values = list(rgb, stopped, |c| {
            Param::List(c.map(|v| Param::Int(i64::from(v))).to_vec())
        })?;
        channels.push(("POINT_CLOUD_DATASET_WITH_COLOURS", values));
    }
    if let Some(intensities) = &scan.intensities {
        let values = list(intensities, stopped, |i| Param::Real(*i))?;
        channels.push(("POINT_CLOUD_DATASET_WITH_INTENSITIES", values));
    }
    if let Some(normals) = &scan.normals {
        let values = list(normals, stopped, |n| triple(n.to_array()))?;
        channels.push(("POINT_CLOUD_DATASET_WITH_NORMALS", values));
    }
    let name = s(&scan.name);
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

/// Even identical properties belong to separate acquisitions.
fn model(w: &mut Writer, name: &str, scanner: &Scanner, dataset: u64) -> Result<u64, WriteError> {
    let location = axis_item(w, "", &scanner.location)?;
    let device = w.add_distinct(Instance::simple(
        "SCANNER_BASIC_PROPERTIES",
        vec![
            s(&scanner.name),
            s(&scanner.identification),
            r(location),
            scanner.uncertainty.map_or(Param::Unset, Param::Real),
        ],
    ))?;
    Ok(w.add_distinct(Instance::simple(
        "SCAN_3D_MODEL",
        vec![s(name), refs(&[device]), refs(&[dataset])],
    ))?)
}

/// Write distinct datasets, even for two equal lists. Their context gives millimetres. Hears a
/// stop before each dataset and in each block of samples.
pub(super) fn write(
    w: &mut Writer,
    scans: &[Scan],
    indices: &[usize],
    name: &str,
    shape: u64,
    ctx: u64,
    stopped: &dyn Fn() -> bool,
) -> Result<Vec<(usize, u64)>, WriteError> {
    let mut written = Vec::new();
    for (k, scan) in indices.iter().filter_map(|&k| Some((k, scans.get(k)?))) {
        go_on(stopped)?;
        let id = w.add_distinct_with(dataset(scan, stopped)?, stopped)?;
        written.push((k, id));
    }
    // Both sets on a SCAN_3D_MODEL must be nonempty. Without a device, the
    // dataset itself is the item in the representation and in Written::scans.
    let mut items = Vec::with_capacity(written.len());
    for (k, item) in &mut written {
        if let Some(scan) = scans.get(*k)
            && let Some(scanner) = &scan.scanner
        {
            go_on(stopped)?;
            *item = model(w, &scan.name, scanner, *item)?;
        }
        items.push(*item);
    }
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
        let last = dataset(&scan, &|| false).unwrap();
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
