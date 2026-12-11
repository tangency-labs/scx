// Written for solidcorex. Apache-2.0.
//! The basic groove of a catalogue thread, the polygon a screw sweep cuts, and the tapped hole's drills.
//!
//! A child of [`super`] (the catalogue): `impl Thread` blocks for [`Thread::groove`],
//! [`Thread::modelled_groove`], [`Thread::modelled_crest_diameter`], [`Thread::default_drill`],
//! [`Thread::tap_drill_range`], and the section machinery they share, with [`Groove`].
//!
//! Lengths at the edge are [`Length`] (millimetres); the arithmetic inside is on millimetres as `f64`,
//! as the pin's is. Angles stay `f64` (radians in a [`Groove`], degrees in a [`Form`]).

use scx_num::fmath::tan;
use scx_num::units::Length;

use super::{
    Class, DefaultDrill, FamilyThread, Form, Item, MeasuredLimits, Profile, TapDrillFrom, Thread,
};
use crate::error::{Broken, Quantity, Result, Sought, ThreadError};
use crate::types::{Inches, Limits, Side};
use crate::{acme, custom, hose, metric, pipe, square, tap_drills};

/// Millimetres in an inch.
const MM_PER_INCH: f64 = 25.4;

/// The error of a dimension a catalogue thread should give and does not.
const MISSING: ThreadError = ThreadError::Arithmetic {
    what: Quantity::CatalogueDimension,
};

const fn broken(why: Broken) -> ThreadError {
    ThreadError::NotAThread { why }
}

const fn no_such_class() -> ThreadError {
    ThreadError::NotFound {
        what: Sought::ClassOfCatalogueThread,
    }
}

/// A limit in millimetres: an inch standard's times 25.4 as it is, not rounded as the limits files write it
/// (the groove is cut at the middle of the class, not at a printed number).
fn limits_mm(l: &MeasuredLimits) -> Limits<Length> {
    match l {
        MeasuredLimits::Millimetre(m) => *m,
        MeasuredLimits::Inch(i) => {
            let mm = |v: Option<Inches>| v.map(|x| Length::from_mm(x.inches() * MM_PER_INCH));
            Limits {
                major_max: mm(i.major_max),
                major_min: mm(i.major_min),
                pitch_max: mm(i.pitch_max),
                pitch_min: mm(i.pitch_min),
                minor_max: mm(i.minor_max),
                minor_min: mm(i.minor_min),
            }
        }
    }
}

/// The diameters of one side of a thread, millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct SideDiameters {
    /// The diameter of the thread's crest.
    pub(super) crest: f64,
    /// The pitch diameter.
    pub(super) pitch_diameter: f64,
    /// The diameter of the thread's root.
    pub(super) root: f64,
}

/// A thread's profile as diameters, millimetres: the pitch, the flank angles (degrees), the diameters of each
/// side, and for a taper thread its taper and the lengths of its gauge and its useful thread.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Section {
    pitch: f64,
    flanks: (f64, f64),
    pub(super) external: SideDiameters,
    pub(super) internal: SideDiameters,
    taper: Option<f64>,
    gauge_length: Option<f64>,
    thread_length: Option<f64>,
}

impl Thread {
    /// The basic groove of one side of the thread, the polygon a screw sweep cuts ([`Groove`]), in millimetres:
    /// the standard's basic profile of that side's member between its crest and its root, with straight flanks
    /// at the form's angles and flat crests and roots (rounds are not modelled), each tooth half a pitch wide at
    /// the pitch diameter. Its diameters are the family's basic dimensions ([`Thread::dimensions`]):
    ///
    /// - the 60 degree fastener threads (ISO metric, unified, STI) and the rounded V forms (Whitworth, BA, G, R,
    ///   Rc, Rp, Pg): the one basic profile both sides share (ISO 68-1, ASME B1.1, ISO 228-1, ISO 7-1), the
    ///   external root at the internal thread's minor diameter and the internal root at the major;
    /// - MJ, UNJ, trapezoidal and buttress threads: each side to its own root, the external thread's root
    ///   diameter and the internal thread's major diameter of the basic dimensions;
    /// - Acme and Stub Acme: the crest clearance of table XII.4 below the minor and above the major;
    /// - the American pipe threads and the hose threads: the handbook's form about E1 (pipe) or the pitch
    ///   diameter (hose), the pipe threads' taper and their gauge and useful lengths;
    /// - the square thread and the custom threads: their own dimensions.
    ///
    /// # Errors
    ///
    /// [`Broken::RoundFormNotAPolygon`] for a knuckle thread; [`Broken::GrooveNotAGroove`] where the pitch is
    /// too fine for the clearances to make a groove; a family's own refusal of its dimensions.
    pub fn groove(&self, side: Side) -> Result<Groove> {
        let s = self.profile_section()?;
        let (flank_lo, flank_hi, p) = match side {
            Side::External => (s.flanks.0, s.flanks.1, s.external),
            Side::Internal => (s.flanks.1, s.flanks.0, s.internal),
        };
        let widen = tan(s.flanks.0.to_radians()) + tan(s.flanks.1.to_radians());
        // The tooth is half a pitch wide at the pitch diameter and narrows by `widen` per unit of radius
        // towards its crest.
        let crest_flat = s.pitch / 2.0 - (p.crest - p.pitch_diameter).abs() / 2.0 * widen;
        let root_flat = s.pitch - crest_flat - (p.crest - p.root).abs() / 2.0 * widen;
        let groove = Groove {
            flank_lo: flank_lo.to_radians(),
            flank_hi: flank_hi.to_radians(),
            crest_r: Length::from_mm(p.crest / 2.0),
            crest_flat: Length::from_mm(crest_flat),
            root_r: Length::from_mm(p.root / 2.0),
            basic_depth: Length::from_mm((s.external.crest - s.internal.crest) / 2.0),
            internal: side == Side::Internal,
            taper: s.taper,
            gauge_length: s.gauge_length.map(Length::from_mm),
            thread_length: s.thread_length.map(Length::from_mm),
            pitch: Length::from_mm(s.pitch),
        };
        groove.checked(root_flat, Broken::GrooveNotAGroove)
    }

    /// The groove a model cuts: with no class the basic groove ([`Thread::groove`]); in a class of the thread's
    /// side the thread at the middle of the class's limits of size, with the same flanks. The pitch diameter is
    /// the middle of the class's, the crest and root the middle of the class's limits of them where it gives
    /// both, else the basic form moved with the flanks and kept within the one limit it gives; the groove is as
    /// wide at the class's pitch diameter as the basic groove is at the basic one.
    ///
    /// # Errors
    ///
    /// [`ThreadError::NotFound`] for a class the thread does not offer; [`Broken::ClassOnTheOtherSide`];
    /// [`Broken::TaperTakesNoClass`]; [`Broken::ModelledGrooveNotAGroove`] where the middle of the class makes
    /// no groove; the refusals of [`Thread::groove`] and [`Thread::limits`].
    pub fn modelled_groove(&self, side: Side, class: Option<&Class>) -> Result<Groove> {
        let Some(&class) = class else {
            return self.groove(side);
        };
        if !self.offers(class) {
            return Err(no_such_class());
        }
        if class.side() != side {
            return Err(broken(Broken::ClassOnTheOtherSide));
        }
        if self.form().taper.is_some() {
            return Err(broken(Broken::TaperTakesNoClass));
        }
        let made = self.limits(class)?;
        let basic = self.groove(side)?;
        let s = self.profile_section()?;
        let l = limits_mm(&made.limits);
        let mm = |x: Option<Length>| x.map(Length::mm);
        // The side's basic diameters, and the class's limits of its crest and its root, (smallest, largest).
        let (p, crest_limits, root_limits) = match side {
            Side::External => (
                s.external,
                (mm(l.major_min), mm(l.major_max)),
                (mm(l.minor_min), mm(l.minor_max)),
            ),
            Side::Internal => (
                s.internal,
                (mm(l.minor_min), mm(l.minor_max)),
                (mm(l.major_min), mm(l.major_max)),
            ),
        };
        let pitch_diameter = placed((mm(l.pitch_min), mm(l.pitch_max)), p.pitch_diameter);
        // How far the flanks move: a crest or root the class leaves open moves with them.
        let moved = pitch_diameter - p.pitch_diameter;
        let crest = placed(crest_limits, p.crest + moved);
        let root = placed(root_limits, p.root + moved);
        // How far radius `r` lies from a crest at radius `crest_r` towards the root.
        let into = |crest_r: f64, r: f64| match side {
            Side::External => crest_r - r,
            Side::Internal => r - crest_r,
        };
        let widen = tan(basic.flank_lo) + tan(basic.flank_hi);
        // The basic tooth's width at the basic pitch diameter (half a pitch), which the modelled tooth has at
        // the class's: the groove is as wide there as the basic groove is at the basic one.
        let tooth =
            basic.crest_flat.mm() + into(basic.crest_r.mm(), p.pitch_diameter / 2.0) * widen;
        let crest_r = crest / 2.0;
        let crest_flat = tooth - into(crest_r, pitch_diameter / 2.0) * widen;
        let root_flat = s.pitch - crest_flat - into(crest_r, root / 2.0) * widen;
        let basic_depth = match side {
            Side::External => (crest - s.internal.crest) / 2.0,
            Side::Internal => (s.external.crest - crest) / 2.0,
        };
        let groove = Groove {
            crest_r: Length::from_mm(crest_r),
            crest_flat: Length::from_mm(crest_flat),
            root_r: Length::from_mm(root / 2.0),
            basic_depth: Length::from_mm(basic_depth),
            ..basic
        };
        groove.checked(root_flat, Broken::ModelledGrooveNotAGroove)
    }

    /// The diameter a model sets the thread's face to before cutting [`Thread::modelled_groove`]: its crest.
    ///
    /// # Errors
    ///
    /// The refusals of [`Thread::modelled_groove`].
    pub fn modelled_crest_diameter(&self, side: Side, class: Option<&Class>) -> Result<Length> {
        self.modelled_groove(side, class)
            .map(|g| Length::from_mm(2.0 * g.crest_r.mm()))
    }

    /// The one drill a tapped hole is made with: [`Thread::default_drill`]'s diameter.
    ///
    /// # Errors
    ///
    /// The refusals of [`Thread::default_drill`].
    pub fn default_tap_drill(&self) -> Result<Length> {
        self.default_drill().map(|d| d.diameter)
    }

    /// The one drill to make a tapped hole with, with the table it comes from: the handbook's drill of class
    /// 1B and 2B nearest 75 percent of the thread, else the first of an ISO 2306 table, the Pg rule or the
    /// custom thread's basic minor diameter; a thread in no table (an ISO metric size off the lists, a Rc) its
    /// ISO 2306 rule or its basic minor diameter, rounded to a micrometre, with no table.
    ///
    /// # Errors
    ///
    /// [`Broken::TapDrillNotPositive`] where the diameter would be no diameter; the refusals of the
    /// thread's dimensions and tap drills.
    pub fn default_drill(&self) -> Result<DefaultDrill> {
        let drills = self.tap_drill()?;
        let handbook = drills
            .iter()
            .filter(|d| d.from == TapDrillFrom::Table(tap_drills::Series::Handbook))
            .filter_map(|d| {
                let drill = d
                    .drill
                    .as_ref()
                    .filter(|x| x.class == tap_drills::Class::B1And2B)?;
                Some((drill.percent_of_thread?.abs_diff(75), d))
            })
            .min_by_key(|&(off, _)| off)
            .map(|(_, d)| d);
        let table = || {
            drills.iter().find(|d| match d.from {
                TapDrillFrom::Table(series) => series.iso_table().is_some(),
                TapDrillFrom::PgRule | TapDrillFrom::BasicMinor => true,
            })
        };
        if let Some(d) = handbook.or_else(table) {
            return Ok(DefaultDrill {
                diameter: d.diameter,
                drill: Some(d.clone()),
            });
        }
        let diameter = match self.iso_metric_rule() {
            Some(d) => d,
            None => self.minor_drill()?,
        };
        Ok(DefaultDrill {
            diameter,
            drill: None,
        })
    }

    /// The diameters a tapped hole accepts, (smallest, largest), by the standards' minor diameters: with no
    /// class, the basic minor diameter to the drill; in a class of the internal thread, the class's limits of
    /// the minor diameter; a taper thread, from its drill to its minor diameter at the gauge plane, in each
    /// internal class it has as with none.
    ///
    /// # Errors
    ///
    /// [`Broken::TappedHoleClassNotInternal`] for a class of the external thread;
    /// [`ThreadError::NotFound`] for a taper thread's class it does not have; the refusals of
    /// [`Thread::default_drill`], [`Thread::groove`] and [`Thread::limits`].
    pub fn tap_drill_range(&self, class: Option<&Class>) -> Result<(Length, Length)> {
        if class.is_some_and(|c| c.side() != Side::Internal) {
            return Err(broken(Broken::TappedHoleClassNotInternal));
        }
        let drill = self.default_tap_drill()?;
        let ordered = |a: Length, b: Length| {
            if b < a { (b, a) } else { (a, b) }
        };
        if self.form().taper.is_some() {
            // Gauged, not toleranced by limits: a class it does not have is refused as `limits` refuses one,
            // and its own are not asked for the limits of size it has none of.
            if class.is_some_and(|&c| !self.offers(c)) {
                return Err(no_such_class());
            }
            let minor = Length::from_mm(2.0 * self.groove(Side::Internal)?.crest_r.mm());
            return Ok(ordered(drill, minor));
        }
        if let Some(&class) = class {
            let l = limits_mm(&self.limits(class)?.limits);
            if let (Some(least), Some(most)) = (l.minor_min, l.minor_max) {
                return Ok((least, most));
            }
        }
        // The table's basic minor diameter, else the internal groove's crest; a refused groove
        // refuses the range, as the doc says (PF1227: it was read as no minor).
        let minor = match self.dimensions_mm()?.minor_internal {
            Some(m) => m,
            None => Length::from_mm(2.0 * self.groove(Side::Internal)?.crest_r.mm()),
        };
        let minor = Some(minor)
            .filter(|m| m.mm().is_finite() && m.mm() > 0.0)
            .unwrap_or(drill);
        Ok(ordered(minor, drill))
    }

    /// The basic minor diameter of the internal thread (at the end of a taper thread's useful thread), rounded
    /// to a micrometre: the drill of a thread no table gives one.
    pub(super) fn minor_drill(self) -> Result<Length> {
        let minor = self.drill_minor()?;
        let drill = (minor * 1000.0).round() / 1000.0;
        if drill.is_finite() && drill > 0.0 {
            Ok(Length::from_mm(drill))
        } else {
            Err(broken(Broken::TapDrillNotPositive))
        }
    }

    /// ISO 2306's drill by rule, for the ISO metric sizes of ISO 261's rule (`M7x0.9`), not for MJ.
    fn iso_metric_rule(self) -> Option<Length> {
        match self.family {
            FamilyThread::Metric(m) if m.profile() == metric::Profile::M => {
                tap_drills::iso_metric_drill(m.diameter(), m.pitch()).ok()
            }
            FamilyThread::CameraFilter(t) => {
                tap_drills::iso_metric_drill(t.diameter(), t.pitch()).ok()
            }
            FamilyThread::Special(s) if s.item() == Item::IsoMetricFine => {
                tap_drills::iso_metric_drill(s.major_length(), s.pitch_length()).ok()
            }
            _ => None,
        }
    }

    fn drill_minor(self) -> Result<f64> {
        if matches!(self.family, FamilyThread::Knuckle(_)) {
            return self
                .dimensions_mm()?
                .minor_internal
                .map(Length::mm)
                .ok_or(MISSING);
        }
        let s = self.section()?;
        Ok(match (s.taper, s.thread_length) {
            (Some(taper), Some(length)) => s.internal.crest - length * taper,
            _ => s.internal.crest,
        })
    }

    /// Whether the thread's two sides each have their own root (MJ, UNJ, trapezoidal, buttress).
    fn own_roots(self) -> bool {
        match self.family {
            FamilyThread::Metric(t) => t.profile() == metric::Profile::Mj,
            FamilyThread::Unj(_) | FamilyThread::Trapezoidal(_) | FamilyThread::Buttress(_) => true,
            FamilyThread::Special(s) => matches!(
                s.item(),
                Item::Mj | Item::Trapezoidal | Item::ButtressMetric | Item::ButtressInch
            ),
            _ => false,
        }
    }

    /// The Acme crest clearance, inches, of an Acme or Stub Acme thread.
    fn acme_clearance(self) -> Option<f64> {
        match self.family {
            FamilyThread::Acme(t) => Some(acme::crest_clearance(f64::from(t.tpi()))),
            FamilyThread::Special(s) if matches!(s.item(), Item::Acme | Item::StubAcme) => {
                s.tpi_value().map(acme::crest_clearance)
            }
            _ => None,
        }
    }

    pub(super) fn section(self) -> Result<Section> {
        let form = self.form();
        let flanks = form.flanks.unwrap_or((0.0, 0.0));
        if matches!(self.family, FamilyThread::Knuckle(_)) {
            return Err(broken(Broken::RoundFormNotAPolygon));
        }
        match self.family {
            FamilyThread::Pipe(t) if !t.series().is_iso() => {
                return american_section(t, flanks, form.taper);
            }
            FamilyThread::Hose(t) => return hose_section(t, flanks),
            FamilyThread::Square(t) => return Ok(square_section(t)),
            FamilyThread::Custom(t) => return custom_section(t, flanks),
            _ => {}
        }
        let d = self.dimensions_mm()?;
        let given = |v: Option<Length>| v.map(Length::mm).ok_or(MISSING);
        let major = d.major.mm();
        let (pitch_diameter, minor) = (given(d.pitch_diameter)?, given(d.minor_internal)?);
        let (root_external, major_internal) = if let Some(clear) = self.acme_clearance() {
            let clear = clear * MM_PER_INCH;
            (minor - clear, major + clear)
        } else if self.own_roots() {
            (
                given(d.root_external)?,
                d.major_internal.map_or(major, Length::mm),
            )
        } else {
            (minor, major)
        };
        let (gauge_length, thread_length) = match self.family {
            FamilyThread::Pipe(t) if t.series().is_taper() => {
                let tolerance = pipe::iso::taper(pipe::Series::R, t.size())?;
                (
                    tolerance.gauge_length.map(|g| g.nominal.mm()),
                    tolerance.useful_thread_min.map(|u| u.at_nominal.mm()),
                )
            }
            _ => (None, None),
        };
        Ok(Section {
            pitch: d.pitch.mm(),
            flanks,
            external: SideDiameters {
                crest: major,
                pitch_diameter,
                root: root_external,
            },
            internal: SideDiameters {
                crest: minor,
                pitch_diameter,
                root: major_internal,
            },
            taper: form.taper,
            gauge_length,
            thread_length,
        })
    }

    /// The section of the sharp-V forms the standards draw from the pitch: a 60 degree V of height
    /// H = sqrt(3)/2 P with the basic depths of ISO 68-1; the other forms' own sections as they are.
    pub(super) fn profile_section(self) -> Result<Section> {
        let s = self.section()?;
        let own_section = matches!(
            self.family,
            FamilyThread::Hose(_) | FamilyThread::Square(_) | FamilyThread::Custom(_)
        ) || matches!(self.family, FamilyThread::Pipe(t) if !t.series().is_iso());
        if own_section || self.form().profile != Profile::V || s.taper.is_some() {
            return Ok(s);
        }
        let h = s.pitch * 3f64.sqrt() / 2.0;
        let major = s.external.crest;
        let pitch_diameter = major - 3.0 * h / 4.0;
        let (minor, root) = if self.own_roots() {
            (major - 9.0 * h / 8.0, major - 4.0 * h / 3.0)
        } else {
            (major - 5.0 * h / 4.0, major - 5.0 * h / 4.0)
        };
        Ok(Section {
            external: SideDiameters {
                crest: major,
                pitch_diameter,
                root,
            },
            internal: SideDiameters {
                crest: minor,
                pitch_diameter,
                root: s.internal.root,
            },
            ..s
        })
    }
}

fn american_section(t: pipe::Thread, flanks: (f64, f64), taper: Option<f64>) -> Result<Section> {
    let pipe::Basic::American(b) = t.basic()? else {
        return Err(MISSING);
    };
    let mm = |x: Inches| x.inches() * MM_PER_INCH;
    let (e1, height) = (b.e1.inches(), b.height.inches());
    let inch = |x: f64| x * MM_PER_INCH;
    let (major, pitch_diameter, minor) = (inch(e1 + height), inch(e1), inch(e1 - height));
    let lengths = taper.map(|_| (mm(b.l1), mm(b.l2)));
    Ok(Section {
        pitch: inch(1.0 / b.tpi),
        flanks,
        external: SideDiameters {
            crest: major,
            pitch_diameter,
            root: minor,
        },
        internal: SideDiameters {
            crest: minor,
            pitch_diameter,
            root: major,
        },
        taper,
        gauge_length: lengths.map(|l| l.0),
        thread_length: lengths.map(|l| l.1),
    })
}

fn hose_section(t: hose::Thread, flanks: (f64, f64)) -> Result<Section> {
    let b = t.basic()?;
    let mm = |x: Inches| x.inches() * MM_PER_INCH;
    let external = SideDiameters {
        crest: mm(b.major),
        pitch_diameter: mm(b.pitch_diameter),
        root: mm(b.minor),
    };
    let internal = match b.coupling_basic {
        Some(c) => SideDiameters {
            crest: mm(c.minor),
            pitch_diameter: mm(c.pitch_diameter),
            root: mm(c.major),
        },
        None => SideDiameters {
            crest: external.root,
            pitch_diameter: external.pitch_diameter,
            root: external.crest,
        },
    };
    Ok(Section {
        pitch: mm(b.pitch),
        flanks,
        external,
        internal,
        taper: None,
        gauge_length: None,
        thread_length: None,
    })
}

fn square_section(t: square::Thread) -> Section {
    let (d, depth) = (t.diameter().mm(), t.usual_depth().mm());
    Section {
        pitch: t.pitch().mm(),
        flanks: (0.0, 0.0),
        external: SideDiameters {
            crest: d,
            pitch_diameter: d - depth,
            root: d - 2.0 * depth,
        },
        internal: SideDiameters {
            crest: d - 2.0 * depth,
            pitch_diameter: d - depth,
            root: d,
        },
        taper: None,
        gauge_length: None,
        thread_length: None,
    }
}

fn custom_section(t: custom::Thread, flanks: (f64, f64)) -> Result<Section> {
    let b = t.basic()?;
    Ok(Section {
        pitch: b.pitch.mm(),
        flanks,
        external: SideDiameters {
            crest: b.major.mm(),
            pitch_diameter: b.pitch_diameter.mm(),
            root: b.minor_external.mm(),
        },
        internal: SideDiameters {
            crest: b.minor_internal.mm(),
            pitch_diameter: b.pitch_diameter.mm(),
            root: b.major_internal.mm(),
        },
        taper: None,
        gauge_length: None,
        thread_length: None,
    })
}

/// The form of a custom thread of this profile.
pub(super) fn custom_form(profile: custom::Profile) -> Form {
    let kind = match profile {
        custom::Profile::V(_) => Profile::V,
        custom::Profile::Trapezoidal | custom::Profile::Acme => Profile::Trapezoidal,
        custom::Profile::MetricButtress | custom::Profile::InchButtress => Profile::Buttress,
        custom::Profile::Square => Profile::Square,
    };
    Form {
        profile: kind,
        flanks: profile.flanks(),
        taper: None,
    }
}

/// The basic groove of one side of a thread: the polygon a screw sweep cuts, in a plane through the axis
/// (radius `r`, axial position `z`), a tooth between two grooves. The teeth narrow towards the crest by the
/// tangents of both flanks per unit of radius. Radii, widths and depths are [`Length`]s, angles radians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Groove {
    /// The flank towards -z, radians from the normal to the axis.
    pub flank_lo: f64,
    /// The flank towards +z, radians.
    pub flank_hi: f64,
    /// The radius of the crest of the member this groove is cut in.
    pub crest_r: Length,
    /// The width of the tooth at its crest.
    pub crest_flat: Length,
    /// The radius of the groove's root.
    pub root_r: Length,
    /// The depth of engagement of the basic profile.
    pub basic_depth: Length,
    /// Whether it is cut in an internal thread (a hole).
    pub internal: bool,
    /// The taper on the diameter (1/16 for R, NPT and NPTF), `None` for a parallel thread.
    pub taper: Option<f64>,
    /// The basic gauge length of a taper thread, from its small end to its gauge plane.
    pub gauge_length: Option<Length>,
    /// The length of the thread's useful thread, for a taper thread.
    pub thread_length: Option<Length>,
    /// The pitch.
    pub pitch: Length,
}

impl Groove {
    /// The groove's axial width at radius `r`: the pitch less the tooth there, which widens from its crest flat
    /// by the tangents of both flanks per unit of radius towards its root.
    #[must_use]
    pub fn width(&self, r: Length) -> Length {
        let (crest_r, r) = (self.crest_r.mm(), r.mm());
        // How far `r` lies from the crest towards the root (negative past the crest).
        let into = if self.internal {
            r - crest_r
        } else {
            crest_r - r
        };
        Length::from_mm(
            self.pitch.mm()
                - self.crest_flat.mm()
                - into * (tan(self.flank_lo) + tan(self.flank_hi)),
        )
    }

    /// How far the groove reaches towards -z and +z of its centre line at radius `r`: half its width at the
    /// root and the flanks' spread from there.
    #[must_use]
    pub fn extents(&self, r: Length) -> (Length, Length) {
        let root = self.width(self.root_r).mm() / 2.0;
        let d = (r.mm() - self.root_r.mm()).abs();
        (
            Length::from_mm(root + d * tan(self.flank_lo)),
            Length::from_mm(root + d * tan(self.flank_hi)),
        )
    }

    /// The radius of the thread's major diameter: the crest of an external groove, the root of an internal.
    #[must_use]
    pub fn major_r(&self) -> Length {
        if self.internal {
            self.root_r
        } else {
            self.crest_r
        }
    }

    /// The same groove at another major diameter, moved along its taper with its flats kept.
    #[must_use]
    pub fn at_major(&self, major_diameter: Length) -> Groove {
        let by = major_diameter.mm() / 2.0 - self.major_r().mm();
        Groove {
            crest_r: Length::from_mm(self.crest_r.mm() + by),
            root_r: Length::from_mm(self.root_r.mm() + by),
            ..*self
        }
    }

    /// The major diameter a taper thread starts at, at its small end; a parallel thread's is its major diameter.
    #[must_use]
    pub fn start_major(&self) -> Length {
        let shorter = if self.internal {
            0.0
        } else {
            self.taper.unwrap_or(0.0) * self.gauge_length.map_or(0.0, Length::mm)
        };
        Length::from_mm(2.0 * self.major_r().mm() - shorter)
    }

    /// How far a cutting section reaches past the face into air: a twentieth of a pitch outside, a tenth in a
    /// hole, and no more than half the way to where the flanks would meet.
    #[must_use]
    pub fn reach(&self) -> Length {
        let usual = if self.internal { 0.1 } else { 0.05 } * self.pitch.mm();
        let widen = tan(self.flank_lo) + tan(self.flank_hi);
        Length::from_mm(if widen > 0.0 {
            usual.min(self.crest_flat.mm() / (2.0 * widen))
        } else {
            usual
        })
    }

    /// The section a screw sweep carries to cut the groove from a face at radius `face_r`, as the points of
    /// its polygon (radius, z) in millimetres, and the groove's width at its end by the face.
    #[must_use]
    pub fn section(&self, face_r: Length) -> (Vec<[f64; 2]>, Length) {
        let face_r = face_r.mm();
        let (tl, th) = (tan(self.flank_lo), tan(self.flank_hi));
        let reach = self.reach().mm();
        let (crest_r, root_r) = (self.crest_r.mm(), self.root_r.mm());
        if let Some(taper) = self.taper {
            // The depth from the root out towards the crest along the edge, dc + q z, meets the flanks
            // z = -(h + d tl) and z = h + d th.
            let o = if self.internal { -1.0 } else { 1.0 };
            let q = o * taper / 2.0;
            let h = self.width(self.root_r).mm() / 2.0;
            let dc = o * (crest_r - root_r) + reach;
            let z_lo = -(h + dc * tl) / (1.0 + q * tl);
            let z_hi = (h + dc * th) / (1.0 - q * th);
            let r = |z: f64| root_r + o * (dc + q * z);
            let (root_lo, root_hi) = ([root_r, -h], [root_r, h]);
            let (edge_lo, edge_hi) = ([r(z_lo), z_lo], [r(z_hi), z_hi]);
            let points = if self.internal {
                vec![edge_lo, root_lo, root_hi, edge_hi]
            } else {
                vec![root_lo, edge_lo, edge_hi, root_hi]
            };
            return (points, Length::from_mm(z_hi - z_lo));
        }
        let (r0, r1) = if self.internal {
            // In by the reach, but never more than half the way to the axis.
            let inner = face_r.min(crest_r);
            ((inner - reach).max(inner / 2.0), root_r)
        } else {
            (root_r, face_r.max(crest_r) + reach)
        };
        let ((lo0, hi0), (lo1, hi1)) = (
            self.extents(Length::from_mm(r0)),
            self.extents(Length::from_mm(r1)),
        );
        let wide = self.width(Length::from_mm(if self.internal { r0 } else { r1 }));
        (
            vec![
                [r0, -lo0.mm()],
                [r1, -lo1.mm()],
                [r1, hi1.mm()],
                [r0, hi0.mm()],
            ],
            wide,
        )
    }

    /// The groove if it is one: every number finite, radii, depth, crest flat and pitch above zero, the root flat
    /// not negative and the root beyond the crest away from the teeth. Else `why`.
    fn checked(self, root_flat: f64, why: Broken) -> Result<Groove> {
        let numbers = [
            self.flank_lo,
            self.flank_hi,
            self.crest_r.mm(),
            self.crest_flat.mm(),
            self.root_r.mm(),
            self.basic_depth.mm(),
            self.pitch.mm(),
            root_flat,
        ];
        let deeper = if self.internal {
            self.root_r.mm() > self.crest_r.mm()
        } else {
            self.root_r.mm() < self.crest_r.mm()
        };
        let ok = numbers.iter().all(|x| x.is_finite())
            && self.crest_r.mm() > 0.0
            && self.root_r.mm() > 0.0
            && self.basic_depth.mm() > 0.0
            && self.crest_flat.mm() > 0.0
            && self.pitch.mm() > 0.0
            && root_flat >= 0.0
            && deeper;
        if ok { Ok(self) } else { Err(broken(why)) }
    }
}

/// Where a diameter lies given the class's limits (smallest, largest) of it and where it would lie moved with
/// the flanks: the middle of both limits; else the moved place kept within the one limit given.
fn placed(limits: (Option<f64>, Option<f64>), moved: f64) -> f64 {
    match limits {
        (Some(least), Some(most)) => (least + most) / 2.0,
        (Some(least), None) => moved.max(least),
        (None, Some(most)) => moved.min(most),
        (None, None) => moved,
    }
}
