// Written for solidcorex. Apache-2.0.
//! Part 21 deliveries whose REFERENCE entries supply Cartesian points (issue 931).
//!
//! A point has no references of its own. Its coordinates take their units from the
//! representation using it, just as for a local point. Copying an arbitrary entity
//! this way would let its references pick up unrelated records of the same number.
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
//! - **Binding**: [`Delivery::bind_points`] pays before it reads. A unit is for a local name (at
//!   most [`links::MAX_HOPS`] links, which compare numbers alone), a section or a record looked at,
//!   or 32 parts of what is copied: a parameter at any depth, or up to 64 bytes of a text or a
//!   keyword, the header, the anchors and the names of the points included. The stop is asked for
//!   at each payment. Memory is taken only for what is paid.

use core::fmt;
use std::collections::BTreeMap;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_p21::exchange::Record;
use scx_p21::{DataSection, Exchange, Instance, Param, links};

/// One member to read and the caller's index of supplied exchanges.
pub struct Delivery<'a> {
    exchange: &'a Exchange,
    root: links::Root<'a>,
}

/// A working copy for [`crate::read()`] or [`crate::import()`], with the findings for this member.
#[derive(Debug)]
#[must_use]
pub struct Bound<'a> {
    /// Local DATA with the point definitions at their local REFERENCE numbers.
    /// No source signature or REFERENCE section is carried into this copy.
    pub exchange: Exchange,
    /// One per failed local name, in id order.
    pub findings: Vec<Finding<'a>>,
}

/// Where a point reference failed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Finding<'a> {
    /// REFERENCE id in the root.
    pub source: u64,
    /// Document at the failed step.
    pub document: &'a str,
    /// Id there.
    pub id: u64,
    /// Why the point was left out.
    pub problem: Problem<'a>,
}

/// Why a point could not be supplied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Problem<'a> {
    /// The Part 21 lookup failed.
    Link(links::Problem<'a>),
    /// The target is of this type instead of `CARTESIAN_POINT`.
    WrongType(&'a str),
    /// Something other than a name and one to three finite coordinates.
    InvalidPoint,
    /// Copying the name would pass [`super::MAX_EXTERNAL_TEXT`] bytes of point names.
    NameLimit,
}

/// Why [`Delivery::bind_points`] ended without a copy.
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
}

/// Pays for what is read and copied, before it is.
struct Meter<'b, F> {
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// Parts paid for and not yet read.
    paid: u64,
    seen: F,
}

impl<F: FnMut(Seen)> Meter<'_, F> {
    fn pay(&mut self, units: u64) -> Result<(), Unbound> {
        self.stop.check()?;
        Ok(self.budget.charge(units)?)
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
}

// Check the whole record, including that it has no foreign ids. Do not copy
// arbitrary extra parameters or typed wrappers once per use of the same anchor.
pub(crate) fn point_name(instance: &Instance) -> Option<&str> {
    let [Param::Str(name), Param::List(coords)] = instance.params() else {
        return None;
    };
    (!instance.is_complex()
        && instance.name() == "CARTESIAN_POINT"
        && (1..=3).contains(&coords.len())
        && coords
            .iter()
            .all(|c| matches!(c, Param::Int(_) | Param::Real(_)) && c.as_f64().is_some()))
    .then_some(name)
}

impl<'a> Delivery<'a> {
    /// Index the supplied files once. None if the caller did not supply the root.
    /// Names match exactly, also in case, so `Part.stp` and `part.stp` are two files. Nothing is
    /// opened and no path is interpreted. The map holds one exchange for a name: a caller with
    /// two files of one name decides which is meant before it hands them in.
    pub fn new(name: &'a str, files: BTreeMap<&'a str, &'a Exchange>) -> Option<Self> {
        let exchange = *files.get(name)?;
        let root = links::Resolver::new(files).into_root(name)?;
        Some(Self { exchange, root })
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
        self.bind(budget, stop, |_| ())
    }

    /// [`Self::bind_points`], telling `seen` what it is about to read.
    fn bind(
        &self,
        budget: &mut Budget,
        stop: &Stop,
        seen: impl FnMut(Seen),
    ) -> Result<Bound<'_>, Unbound> {
        stop.check()?;
        let mut meter = Meter {
            budget,
            stop,
            paid: 0,
            seen,
        };
        let mut findings = Vec::new();
        let mut points = Vec::new();
        let mut left = super::MAX_EXTERNAL_TEXT;
        for source in self.root.ids() {
            meter.pay(1)?;
            (meter.seen)(Seen::Source);
            let target = match self.root.resolve(source) {
                Ok(target) => target,
                Err(f) => {
                    findings.push(Finding {
                        source,
                        document: f.document,
                        id: f.id,
                        problem: Problem::Link(f.problem),
                    });
                    continue;
                }
            };
            let instance = target.instance;
            let problem = if instance.name() != "CARTESIAN_POINT" {
                Problem::WrongType(instance.name())
            } else if let Some(name) = point_name(instance) {
                if name.len() <= left {
                    left -= name.len();
                    meter.records(instance.records())?;
                    points.push((source, instance.clone()));
                    continue;
                }
                Problem::NameLimit
            } else {
                Problem::InvalidPoint
            };
            findings.push(Finding {
                source,
                document: target.document,
                id: target.id,
                problem,
            });
        }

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
        if !points.is_empty() {
            sections.push(DataSection::new(None, points).0);
        }
        meter.records(&self.exchange.header.records)?;
        meter.text(self.exchange.anchor.as_deref().unwrap_or_default())?;
        let exchange = Exchange {
            sections: sections.into(),
            header: self.exchange.header.clone(),
            anchor: self.exchange.anchor.clone(),
            ends_early: self.exchange.ends_early,
            ..Exchange::default()
        };
        Ok(Bound { exchange, findings })
    }
}

#[cfg(test)]
mod tests;
