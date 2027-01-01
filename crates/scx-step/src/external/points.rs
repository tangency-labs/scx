// Written for solidcorex. Apache-2.0.
//! Part 21 deliveries whose REFERENCE entries supply Cartesian points, directions or placements
//! (issue 931).
//!
//! Neither a point nor a direction has references of its own. Point coordinates take their
//! units from the representation using them. Direction ratios are dimensionless. Copying an
//! arbitrary entity this way could bind its references to unrelated local records.
//!
//! An `AXIS2_PLACEMENT_3D` or an `AXIS1_PLACEMENT` names its point and its directions by the ids of
//! its own file. They are looked up there and copied with it, under numbers that nothing in the root
//! has or names ([`Copied`]). The coordinates of the point take their units like any other point's.
//!
//! A file that supplies a point can state another length unit than the root. Its numbers are read in
//! the root's unit all the same, and [`Bound::other_units`] names the file and both units.
//!
//! ```
//! use std::collections::BTreeMap;
//! use scx_num::budget::{Budget, Stop};
//! use scx_p21::Exchange;
//! use scx_step::external::points::{Delivery, Unbound};
//! use scx_step::{ReadOptions, read};
//!
//! fn read_pair(root: &Exchange, points: &Exchange, stop: &Stop) -> Result<(), Unbound> {
//!     let files = BTreeMap::from([("root.stp", root), ("part.stp", points)]);
//!     if let Some(delivery) = Delivery::new("root.stp", files) {
//!         let bound = delivery.bind_points(&mut Budget::new(1 << 24), stop)?;
//!         // Keep the findings even if reading the model itself fails.
//!         let _model = read(&bound.exchange, &ReadOptions::default());
//!     }
//!     Ok(())
//! }
//! ```
//!
//! # Work
//!
//! The caller chooses the files, and with them their number: the size of each is bounded as it is
//! parsed ([`scx_p21::Limits`]).
//!
//! - **Indexing**, once: [`Delivery::new`] goes through the two link sections of each file, sorts
//!   the ids of a file put together from several DATA sections, and finds the root's key, as
//!   [`links::Resolver`] says. It has no budget and no stop.
//! - **Binding**: each call pays before it reads. A unit is for a local name (at
//!   most [`links::MAX_HOPS`] links, which compare numbers alone), as much for each entity that a
//!   placement names, for a section or a record looked at, or for 32 parts of what is copied: a parameter at any depth, or up to 64 bytes of a text or a
//!   keyword, the header, the anchors and the names of the targets included. The stop is asked for
//!   at each payment. Memory is taken only for what is paid.
//!   Each file that a point comes from is gone through once for the units it states, and where one
//!   states any, the root is too: a unit for each of their records, for each lookup that tells what
//!   a context lists, and for each file held to the root. The size of a length unit is a part each
//!   time it is copied or compared. All notes share one list of the root's ([`OtherUnits::root`]).

use core::fmt;
use core::sync::atomic::{AtomicU64, Ordering};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_p21::exchange::{Lookup, Record};
use scx_p21::units::{UnitKind, listed, unit_factor};
use scx_p21::{DataSection, Exchange, Instance, Param, links};

/// One member to read and the caller's index of supplied exchanges.
pub struct Delivery<'a> {
    name: &'a str,
    exchange: &'a Exchange,
    files: BTreeMap<&'a str, &'a Exchange>,
    root: links::Root<'a>,
}

/// A working copy for [`crate::read()`] or [`crate::import()`], with the findings for this member.
#[derive(Debug)]
#[must_use]
pub struct Bound<'a> {
    /// Local DATA with the supplied definitions at their local REFERENCE numbers.
    /// No source signature or REFERENCE section is carried into this copy.
    pub exchange: Exchange,
    /// One per failed local name, in id order.
    pub findings: Vec<Finding<'a>>,
    /// The points and directions copied because a placement names them, by their number in
    /// [`Self::exchange`]. Reading may name one of these, which the caller's file does not have.
    pub copied: Vec<Copied<'a>>,
    /// The documents that a point comes from and that state other length units than the root, in the
    /// order of their names. The coordinates are still read in the root's.
    pub other_units: Vec<OtherUnits<'a>>,
}

/// A document that supplies a point, by itself or as a placement's location, and that states other
/// length units than the root. Nothing is converted: 2 is 2 of the root's unit, wherever the file it
/// comes from means 2 of its own.
///
/// A file states a unit in each of its representation contexts. There is no note where both files
/// state the same ones, or where either states none whose size can be read.
#[derive(Clone, Debug, PartialEq)]
pub struct OtherUnits<'a> {
    /// The document that supplies the point.
    pub document: &'a str,
    /// The sizes in millimetres of the length units it states, ascending.
    pub units: Vec<f64>,
    /// Those of the length units that the root states, ascending: one list that all notes share.
    pub root: Arc<[f64]>,
}

/// A point or a direction that a placement of another file names. There is one copy of it however
/// many placements name it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Copied<'a> {
    /// Its number in the working copy, above every number that the root has or names.
    pub number: u64,
    /// Document it comes from.
    pub document: &'a str,
    /// Id there.
    pub id: u64,
}

/// Where a reference failed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Finding<'a> {
    /// REFERENCE id in the root.
    pub source: u64,
    /// Document at the failed step.
    pub document: &'a str,
    /// Id there.
    pub id: u64,
    /// Why the target was left out.
    pub problem: Problem<'a>,
}

/// Why a target could not be supplied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Problem<'a> {
    /// The Part 21 lookup failed.
    Link(links::Problem<'a>),
    /// The target is of this type, which the chosen binding does not accept.
    WrongType(&'a str),
    /// Something other than a name and one to three finite coordinates.
    InvalidPoint,
    /// The direction lacks a name or one to three finite ratios, or every ratio is zero.
    InvalidDirection,
    /// Something other than a name, a location and, each a reference or `$`, the directions that
    /// the placement can have.
    InvalidPlacement,
    /// Copying the name would pass [`super::MAX_EXTERNAL_TEXT`] bytes of target names.
    NameLimit,
    /// The root has or names such a high number that none is left for what the placement names.
    NoFreeNumber,
}

/// Why binding ended without a copy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unbound {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped(Stopped),
}

impl Unbound {
    /// The class of the cause (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Exhausted(e) => e.name(),
            Self::Stopped(e) => e.name(),
        }
    }
}

impl fmt::Display for Unbound {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for Unbound {}

impl From<Exhausted> for Unbound {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for Unbound {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// The parts of what is copied that one unit of the budget pays for.
const PARTS_PER_UNIT: u64 = 32;

/// The bytes of a text that are one part.
const BYTES_PER_PART: usize = 64;

/// What is about to be read (the tests count them).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Seen {
    Source,
    Record,
    Param,
    /// So many bytes, to be copied.
    Text(usize),
    /// The size of a length unit, to be copied or held to another.
    Size,
}

/// How far apart, as a part of either, two readings of one length unit may lie: an inch of 25.4 mm
/// and one of 0.0254 m.
const SAME_UNIT: f64 = 1e-12;

/// Whether `a` and `b`, in millimetres, are one length unit.
fn same_unit(a: f64, b: f64) -> bool {
    (a - b).abs() <= SAME_UNIT * a.max(b)
}

/// The units for looking what `instance` is, which can ask each of its records.
fn look(instance: &Instance) -> u64 {
    1 + instance.records().len() as u64 / PARTS_PER_UNIT
}

/// An exchange for a reader that takes no budget: each instance looked up is counted, and none is
/// found any more once `budget` does not hold them or the stop is set. What the reader says then is
/// not to be used ([`Meter::looked_up`]).
struct Paid<'a> {
    exchange: &'a Exchange,
    budget: Budget,
    stop: &'a Stop,
    used: AtomicU64,
}

impl Lookup for Paid<'_> {
    fn instance(&self, id: u64) -> Option<&Instance> {
        let found = self.exchange.get(id);
        let units = found.map_or(1, look);
        let used = self.used.fetch_add(units, Ordering::Relaxed);
        let mut budget = self.budget;
        let holds = budget.charge(used.saturating_add(units)).is_ok();
        found.filter(|_| holds && !self.stop.is_set())
    }
}

/// Pays for what is read and copied, before it is.
struct Meter<'b, F> {
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// Parts paid for and not yet read.
    paid: u64,
    /// The highest number that a parameter read so far names.
    highest: u64,
    seen: F,
}

impl<F: FnMut(Seen)> Meter<'_, F> {
    fn pay(&mut self, units: u64) -> Result<(), Unbound> {
        self.stop.check()?;
        Ok(self.budget.charge(units)?)
    }

    /// A name to look up.
    fn source(&mut self) -> Result<(), Unbound> {
        self.pay(1)?;
        (self.seen)(Seen::Source);
        Ok(())
    }

    fn parts(&mut self, parts: u64) -> Result<(), Unbound> {
        if let Some(more) = parts.checked_sub(self.paid).filter(|more| *more > 0) {
            let units = more.div_ceil(PARTS_PER_UNIT);
            self.pay(units)?;
            self.paid += units * PARTS_PER_UNIT;
        }
        self.paid -= parts;
        Ok(())
    }

    fn text(&mut self, text: &str) -> Result<(), Unbound> {
        self.parts(text.len().div_ceil(BYTES_PER_PART) as u64)?;
        (self.seen)(Seen::Text(text.len()));
        Ok(())
    }

    fn params(&mut self, params: &[Param]) -> Result<(), Unbound> {
        for p in params {
            self.parts(1)?;
            (self.seen)(Seen::Param);
            match p {
                Param::List(list) => self.params(list)?,
                Param::Typed { name, value } => {
                    self.text(name)?;
                    self.params(core::slice::from_ref(value))?;
                }
                Param::Str(text) | Param::Enum(text) | Param::Binary(text) => self.text(text)?,
                Param::Ref(id) => self.highest = self.highest.max(*id),
                _ => {}
            }
        }
        Ok(())
    }

    fn records(&mut self, records: &[Record]) -> Result<(), Unbound> {
        for r in records {
            self.pay(1)?;
            (self.seen)(Seen::Record);
            self.text(&r.name)?;
            self.params(&r.params)?;
        }
        Ok(())
    }

    /// What `read` finds in `ex`, if all that it looks up there is paid for.
    fn looked_up<T>(
        &mut self,
        ex: &Exchange,
        read: impl FnOnce(&Paid<'_>) -> T,
    ) -> Result<T, Unbound> {
        let paid = Paid {
            exchange: ex,
            budget: *self.budget,
            stop: self.stop,
            used: AtomicU64::new(0),
        };
        let found = read(&paid);
        self.pay(paid.used.into_inner())?;
        Ok(found)
    }

    /// A length unit's size to copy or to hold to another.
    fn size(&mut self) -> Result<(), Unbound> {
        self.parts(1)?;
        (self.seen)(Seen::Size);
        Ok(())
    }

    /// The sizes in millimetres of the length units that the representation contexts of `ex` list,
    /// ascending, each once. A unit whose size the file does not state is left out.
    fn length_units(&mut self, ex: &Exchange) -> Result<Vec<f64>, Unbound> {
        // By their bits, which put positive numbers in their order.
        let mut found = BTreeSet::new();
        for section in &ex.sections {
            self.pay(1)?;
            for (id, instance) in section.instances() {
                self.pay(look(instance))?;
                // Of an id that two sections define, the first is the one that is read.
                let other = |first: &Instance| !core::ptr::eq(first, instance);
                if !instance.has("GLOBAL_UNIT_ASSIGNED_CONTEXT") || ex.get(*id).is_none_or(other) {
                    continue;
                }
                self.records(instance.records())?;
                let units = self.looked_up(ex, |ex| listed(ex, *id))?;
                for (_, unit) in units.into_iter().filter(|u| u.0 == UnitKind::Length) {
                    let size = self.looked_up(ex, |ex| unit_factor(ex, unit))?;
                    found.extend(size.map(|(_, size)| size.to_bits()));
                }
            }
        }
        let mut sizes: Vec<f64> = Vec::new();
        for size in found.into_iter().map(f64::from_bits) {
            self.size()?;
            if sizes.last().is_none_or(|last| !same_unit(size, *last)) {
                sizes.push(size);
            }
        }
        Ok(sizes)
    }

    /// Whether `a` and `b`, each as [`Self::length_units`] gives them, are the same units.
    fn same_units(&mut self, a: &[f64], b: &[f64]) -> Result<bool, Unbound> {
        if a.len() != b.len() {
            return Ok(false);
        }
        for (&a, &b) in a.iter().zip(b) {
            self.size()?;
            if !same_unit(a, b) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Only points are moved by the writer's `into_point_files`.
pub(crate) fn point_name(instance: &Instance) -> Option<&str> {
    Targets::Points.name(instance).ok()
}

#[derive(Clone, Copy)]
enum Targets {
    Points,
    Directions,
    PointsAndDirections,
    /// These, and what is a point or a direction.
    Placements,
}

impl Targets {
    /// The name of a target of these types. Check the whole record: what it names is looked up in
    /// its own file, so nothing but a placement may name anything, and arbitrary extra parameters
    /// or typed wrappers are not copied once per use of the same anchor.
    fn name(self, instance: &Instance) -> Result<&str, Problem<'_>> {
        let placements = matches!(self, Self::Placements);
        match instance.name() {
            "CARTESIAN_POINT" if !matches!(self, Self::Directions) => {
                numbers(instance, Problem::InvalidPoint)
            }
            "DIRECTION" if !matches!(self, Self::Points) => {
                numbers(instance, Problem::InvalidDirection)
            }
            "AXIS1_PLACEMENT" if placements => placement(instance, 1),
            "AXIS2_PLACEMENT_3D" if placements => placement(instance, 2),
            other => Err(Problem::WrongType(other)),
        }
    }
}

/// The name of a point or of a direction, a record of one to three numbers.
fn numbers<'a>(instance: &'a Instance, invalid: Problem<'a>) -> Result<&'a str, Problem<'a>> {
    let [Param::Str(name), Param::List(values)] = instance.params() else {
        return Err(invalid);
    };
    if instance.is_complex() || !(1..=3).contains(&values.len()) {
        return Err(invalid);
    }
    let mut nonzero = false;
    for value in values {
        if !matches!(value, Param::Int(_) | Param::Real(_)) {
            return Err(invalid);
        }
        nonzero |= value.as_f64().ok_or(invalid)? != 0.0;
    }
    if instance.name() == "DIRECTION" && !nonzero {
        return Err(Problem::InvalidDirection);
    }
    Ok(name)
}

/// The name of a placement that has a location and `directions` directions, each of which the file
/// may leave out. Whether they are a point and directions is asked where they are looked up.
fn placement(instance: &Instance, directions: usize) -> Result<&str, Problem<'_>> {
    let [Param::Str(name), Param::Ref(_), axes @ ..] = instance.params() else {
        return Err(Problem::InvalidPlacement);
    };
    let whole = axes
        .iter()
        .all(|a| matches!(a, Param::Ref(_) | Param::Unset));
    if instance.is_complex() || axes.len() != directions || !whole {
        return Err(Problem::InvalidPlacement);
    }
    Ok(name)
}

/// The highest number after a `#` in `text`, wherever it stands: one that is no name of an entity
/// only makes the numbers of the copies higher.
fn highest(text: &str) -> u64 {
    let numbers = text.split('#').skip(1).filter_map(|t| {
        let digits = t.bytes().take_while(u8::is_ascii_digit).count();
        t.get(..digits)?.parse().ok()
    });
    numbers.max().unwrap_or(0)
}

/// What is copied from the other files.
struct Copies<'a> {
    records: Vec<(u64, Instance)>,
    /// Bytes of names that may still be copied.
    left: usize,
    /// The highest number in use.
    last: u64,
    /// The number of what a placement names, by its address in the supplied exchange. That tells
    /// one instance from another and nothing else: no order of addresses is seen outside.
    numbers: BTreeMap<*const Instance, u64>,
    copied: Vec<Copied<'a>>,
    /// The documents that a point comes from.
    measured: BTreeSet<&'a str>,
}

/// Why one reference supplies nothing, or all of the binding ends.
enum Refused<'a> {
    Finding(Finding<'a>),
    Unbound(Unbound),
}

impl<'a> From<Finding<'a>> for Refused<'a> {
    fn from(f: Finding<'a>) -> Self {
        Self::Finding(f)
    }
}

impl From<Unbound> for Refused<'_> {
    fn from(e: Unbound) -> Self {
        Self::Unbound(e)
    }
}

impl<'a> Delivery<'a> {
    /// Index the supplied files once. None if the caller did not supply the root.
    /// Names match exactly, also in case, so `Part.stp` and `part.stp` are two files. Nothing is
    /// opened and no path is interpreted. The map holds one exchange for a name: a caller with
    /// two files of one name decides which is meant before it hands them in.
    pub fn new(name: &'a str, files: BTreeMap<&'a str, &'a Exchange>) -> Option<Self> {
        let exchange = *files.get(name)?;
        let root = links::Resolver::new(files.clone()).into_root(name)?;
        Some(Self {
            name,
            exchange,
            files,
            root,
        })
    }

    /// Take each entity reference of the root as a point. Use only for deliveries
    /// with this convention, such as [`crate::write::Written::into_point_files`].
    /// The original exchanges retain the links and any signatures.
    ///
    /// One [`links::Resolver::resolve`] per distinct local name. Only the root and the
    /// points are copied (the [module](self)'s Work).
    ///
    /// # Errors
    ///
    /// [`Unbound`]: `budget` ran out or `stop` was set. What fails for one reference alone is a
    /// [`Finding`].
    pub fn bind_points(&self, budget: &mut Budget, stop: &Stop) -> Result<Bound<'_>, Unbound> {
        self.bind(Targets::Points, budget, stop, |_| ())
    }

    /// Like [`Self::bind_points`], also accepting simple `DIRECTION` records. Ratios are
    /// copied as written. The reader checks the type at each use, so a direction in
    /// place of a point still fails there. For point-only deliveries use [`Self::bind_points`]
    /// to report such a target as a [`Finding`] before reading the model.
    ///
    /// # Errors
    ///
    /// [`Unbound`] if the budget runs out or the caller asks to stop.
    pub fn bind_points_and_directions(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Bound<'_>, Unbound> {
        self.bind(Targets::PointsAndDirections, budget, stop, |_| ())
    }

    /// Like [`Self::bind_points_and_directions`], also accepting an `AXIS2_PLACEMENT_3D` or an
    /// `AXIS1_PLACEMENT` with the point and the directions it names in its own file, or through that
    /// file's own REFERENCE section. A placement is supplied whole or not at all: of one that can't
    /// be, there is one [`Finding`], which names the document and the id that failed.
    ///
    /// Each local name has one record of its own, however many entities of the root use it. What
    /// placements name is copied once for all of them ([`Bound::copied`]).
    ///
    /// The coordinates of a location take the length unit of the representation in the root that uses
    /// the placement, like every point's, and not the unit that their own file states. Where the two
    /// files state different ones, [`Bound::other_units`] says so.
    ///
    /// # Errors
    ///
    /// [`Unbound`] if the budget runs out or the caller asks to stop.
    pub fn bind_placements(&self, budget: &mut Budget, stop: &Stop) -> Result<Bound<'_>, Unbound> {
        self.bind(Targets::Placements, budget, stop, |_| ())
    }

    /// Bind the chosen targets, telling `seen` what is about to be read.
    fn bind(
        &self,
        targets: Targets,
        budget: &mut Budget,
        stop: &Stop,
        seen: impl FnMut(Seen),
    ) -> Result<Bound<'_>, Unbound> {
        stop.check()?;
        let mut meter = Meter {
            budget,
            stop,
            paid: 0,
            highest: 0,
            seen,
        };
        // A name given by both DATA and REFERENCE is ambiguous. Keep neither
        // definition, or the ordinary import would silently use the local one.
        let mut sections = Vec::new();
        for section in &self.exchange.sections {
            meter.pay(1)?;
            meter.params(section.params.as_deref().unwrap_or_default())?;
            let mut local = Vec::new();
            for (id, instance) in section.instances() {
                // Looking whether it stays.
                meter.pay(1)?;
                if !self.root.gives(*id) {
                    meter.records(instance.records())?;
                    local.push((*id, instance.clone()));
                }
            }
            sections.push(DataSection::new(section.params.clone(), local).0);
        }
        meter.records(&self.exchange.header.records)?;
        let anchor = self.exchange.anchor.as_deref().unwrap_or_default();
        meter.text(anchor)?;

        // Above what the root names too: a number that nothing defines must stay undefined.
        let ids = [self.exchange.last_id(), self.root.ids().next_back()];
        let named = meter.highest.max(highest(anchor));
        let mut copies = Copies {
            records: Vec::new(),
            left: super::MAX_EXTERNAL_TEXT,
            last: ids.into_iter().flatten().fold(named, u64::max),
            numbers: BTreeMap::new(),
            copied: Vec::new(),
            measured: BTreeSet::new(),
        };
        let mut findings = Vec::new();
        for source in self.root.ids() {
            match self.supply(source, targets, &mut copies, &mut meter) {
                Ok(()) => {}
                Err(Refused::Finding(f)) => findings.push(f),
                Err(Refused::Unbound(e)) => return Err(e),
            }
        }
        let other_units = self.other_units(&copies.measured, &mut meter)?;
        if !copies.records.is_empty() {
            sections.push(DataSection::new(None, copies.records).0);
        }
        let exchange = Exchange {
            sections: sections.into(),
            header: self.exchange.header.clone(),
            anchor: self.exchange.anchor.clone(),
            ends_early: self.exchange.ends_early,
            ..Exchange::default()
        };
        Ok(Bound {
            exchange,
            findings,
            copied: copies.copied,
            other_units,
        })
    }

    /// Those of `documents` that state other length units than the root. Neither the root nor a file
    /// is gone through where there is nothing to hold its units to.
    fn other_units<'s>(
        &'s self,
        documents: &BTreeSet<&'s str>,
        meter: &mut Meter<'_, impl FnMut(Seen)>,
    ) -> Result<Vec<OtherUnits<'s>>, Unbound> {
        let mut found = Vec::new();
        for &document in documents {
            meter.pay(1)?;
            let Some(file) = self.files.get(document).filter(|_| document != self.name) else {
                continue;
            };
            let units = meter.length_units(file)?;
            if !units.is_empty() {
                found.push((document, units));
            }
        }
        if found.is_empty() {
            return Ok(Vec::new());
        }
        let root = meter.length_units(self.exchange)?;
        if root.is_empty() {
            return Ok(Vec::new());
        }
        meter.parts(root.len() as u64)?;
        let root: Arc<[f64]> = root.into();
        let mut others = Vec::new();
        for (document, units) in found {
            meter.pay(1)?;
            if !meter.same_units(&units, &root)? {
                others.push(OtherUnits {
                    document,
                    units,
                    root: Arc::clone(&root),
                });
            }
        }
        Ok(others)
    }

    /// Copies what the root's `source` leads to and what that names: all of it is checked before any
    /// is copied.
    fn supply<'s>(
        &'s self,
        source: u64,
        targets: Targets,
        copies: &mut Copies<'s>,
        meter: &mut Meter<'_, impl FnMut(Seen)>,
    ) -> Result<(), Refused<'s>> {
        let link = |f: links::Finding<'s>| Finding {
            source,
            document: f.document,
            id: f.id,
            problem: Problem::Link(f.problem),
        };
        let at = |target: &links::Target<'s>, problem| Finding {
            source,
            document: target.document,
            id: target.id,
            problem,
        };
        meter.source()?;
        let found = self.root.find(source).map_err(link)?;
        let target = found.target();
        let name = targets.name(target.instance).map_err(|p| at(&target, p))?;
        let (mut left, mut last) = (copies.left, copies.last);
        let mut takes = |target: &links::Target<'s>, name: &str| {
            left = left
                .checked_sub(name.len())
                .ok_or_else(|| at(target, Problem::NameLimit))?;
            Ok::<_, Finding<'s>>(())
        };
        takes(&target, name)?;
        // For each parameter, the number of the copy that it is to name.
        let mut names = Vec::new();
        let mut new: Vec<(u64, links::Target<'s>)> = Vec::new();
        for (place, param) in target.instance.params().iter().enumerate() {
            let Param::Ref(id) = param else {
                names.push(None);
                continue;
            };
            meter.source()?;
            let part = found.resolve(*id).map_err(link)?.target();
            // The location is first, after the name.
            let wanted = if place == 1 {
                Targets::Points
            } else {
                Targets::Directions
            };
            let name = wanted.name(part.instance).map_err(|p| at(&part, p))?;
            let known = copies.numbers.get(&core::ptr::from_ref(part.instance));
            let known = known.copied().or_else(|| {
                let mut new = new.iter();
                new.find_map(|(n, t)| core::ptr::eq(t.instance, part.instance).then_some(*n))
            });
            if known.is_none() {
                takes(&part, name)?;
                last = last
                    .checked_add(1)
                    .ok_or_else(|| at(&target, Problem::NoFreeNumber))?;
                new.push((last, part));
            }
            names.push(known.or(Some(last)));
        }

        let supplied = new.iter().map(|(_, part)| part).chain([&target]);
        let measured: Vec<_> = supplied
            .filter(|t| t.instance.name() == "CARTESIAN_POINT")
            .map(|t| t.document)
            .collect();
        for (number, part) in new {
            meter.records(part.instance.records())?;
            copies.records.push((number, part.instance.clone()));
            copies
                .numbers
                .insert(core::ptr::from_ref(part.instance), number);
            copies.copied.push(Copied {
                number,
                document: part.document,
                id: part.id,
            });
        }
        // A location is new, or its document is in there already.
        copies.measured.extend(measured);
        meter.records(target.instance.records())?;
        let params = target.instance.params().iter().zip(names);
        let params = params.map(|(p, name)| name.map_or_else(|| p.clone(), Param::Ref));
        let copy = Instance::simple(target.instance.name(), params.collect());
        copies.records.push((source, copy));
        (copies.left, copies.last) = (left, last);
        Ok(())
    }
}

#[cfg(test)]
mod tests;
