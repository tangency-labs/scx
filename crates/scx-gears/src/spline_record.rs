// Written for solidcorex. Apache-2.0.
//! [`Spline`]: a shaft spline's numbers as a canonical record (R24), and the one place a
//! record the pin wrote is read as the pin meant it.
//!
//! Every number is written as it stands: a number left out (the standard's) is written as
//! absent, never as the standard's current value, so a change of the standard's defaults
//! changes what an absent number means but never what a written one means. A record that
//! decodes encodes back to the same bytes.

use scx_record::{ReadCause, ReadError, Record, Sink, Source, Tag as _, WriteError, tags};
use scx_teeth::shaft_spline::{
    Chamfer, ChamferShape, InvoluteNumbers, SerrationNumbers, SplineForm, SplineMake, SplineMaster,
    SplineNumbers, StraightNumbers,
};
use scx_teeth::straight::{StraightFit, TipCorner};

use crate::params::{Feature, Params};

/// The dedendum, in modules, the pin planned an involute spline with when none was given. The
/// standard's own is [`scx_teeth::InvoluteRack::standard`]'s 0.9 (ISO 4156-1's 30 degree
/// fillet root); the pin's 0.85 matches no standard.
pub const PIN_DEDENDUM: f64 = 0.85;

tags! {
    /// A spline form's kind, for the parameter record.
    enum FormKind: "spline_form" {
        Involute = 0, "involute";
        Straight = 1, "straight";
        Serration = 2, "serration";
    }
}

tags! {
    /// Which new part a spline makes, for the parameter record.
    enum MakeKind: "spline_make" {
        Shaft = 0, "shaft";
        Hub = 1, "hub";
        Both = 2, "both";
    }
}

tags! {
    /// The master spline's kind, for the parameter record.
    enum MasterKind: "spline_master" {
        None = 0, "none";
        ToothOut = 1, "tooth_out";
        WideTooth = 2, "wide_tooth";
    }
}

tags! {
    /// How a chamfer's second distance is given, for the parameter record.
    enum ShapeKind: "chamfer_shape" {
        Equal = 0, "equal";
        Across = 1, "across";
        Angle = 2, "angle";
    }
}

tags! {
    /// A tip corner's kind, for the parameter record.
    enum CornerKind: "tip_corner" {
        Plain = 0, "plain";
        Chamfer = 1, "chamfer";
        Round = 2, "round";
    }
}

/// A shaft spline's numbers: lengths in mm, angles in degrees, as [`SplineNumbers`] has them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spline {
    /// The numbers, tagged by the kind of teeth.
    pub numbers: SplineNumbers,
}

/// `numbers` as the pin read a record that left the dedendum out: an involute spline with no
/// dedendum gets [`PIN_DEDENDUM`] written in, so a saved design keeps the root it had. Any
/// other numbers are returned as they are. Call it where a record the pin wrote is read; a
/// [`Spline`] record of this crate never needs it (its absent dedendum means the standard's).
#[must_use]
pub fn pin_record(mut numbers: SplineNumbers) -> SplineNumbers {
    if let SplineForm::Involute(i) = &mut numbers.form {
        i.dedendum.get_or_insert(PIN_DEDENDUM);
    }
    numbers
}

/// What a number left out that is not is named in: a spline's record.
const RECORD: &str = "shaft_spline";

fn put_opt<S: Sink>(w: &mut S, v: Option<f64>) -> Result<(), WriteError> {
    w.bool(v.is_some());
    w.f64(v.unwrap_or(0.0))
}

fn take_opt<R: Source>(r: &mut R) -> Result<Option<f64>, ReadError> {
    if r.bool()? {
        return r.f64().map(Some);
    }
    r.unused_f64(RECORD)?;
    Ok(None)
}

fn put_chamfer<S: Sink>(w: &mut S, c: Option<Chamfer>) -> Result<(), WriteError> {
    w.bool(c.is_some());
    let c = c.unwrap_or(Chamfer {
        size: 0.0,
        shape: ChamferShape::Equal,
    });
    w.f64(c.size)?;
    match c.shape {
        ChamferShape::Equal => {
            w.tag(ShapeKind::Equal);
            w.f64(0.0)
        }
        ChamferShape::Across(v) => {
            w.tag(ShapeKind::Across);
            w.f64(v)
        }
        ChamferShape::Angle(v) => {
            w.tag(ShapeKind::Angle);
            w.f64(v)
        }
    }
}

fn take_chamfer<R: Source>(r: &mut R) -> Result<Option<Chamfer>, ReadError> {
    if !r.bool()? {
        // the writer's stand-in: no size, the first shape
        r.unused_f64(RECORD)?;
        let at = r.at();
        if r.tag::<ShapeKind>()? != ShapeKind::Equal {
            let record = ShapeKind::RECORD;
            return Err(ReadError::new(at, ReadCause::NonCanonical { record }));
        }
        r.unused_f64(RECORD)?;
        return Ok(None);
    }
    let size = r.f64()?;
    let shape = match r.tag::<ShapeKind>()? {
        ShapeKind::Equal => {
            r.unused_f64(ShapeKind::RECORD)?;
            ChamferShape::Equal
        }
        ShapeKind::Across => ChamferShape::Across(r.f64()?),
        ShapeKind::Angle => ChamferShape::Angle(r.f64()?),
    };
    Ok(Some(Chamfer { size, shape }))
}

fn put_corner<S: Sink>(w: &mut S, c: TipCorner) -> Result<(), WriteError> {
    let (kind, v) = match c {
        TipCorner::Plain => (CornerKind::Plain, 0.0),
        TipCorner::Chamfer { size } => (CornerKind::Chamfer, size),
        TipCorner::Round { radius } => (CornerKind::Round, radius),
    };
    w.tag(kind);
    w.f64(v)
}

fn take_corner<R: Source>(r: &mut R) -> Result<TipCorner, ReadError> {
    Ok(match r.tag::<CornerKind>()? {
        CornerKind::Plain => {
            r.unused_f64(CornerKind::RECORD)?;
            TipCorner::Plain
        }
        CornerKind::Chamfer => TipCorner::Chamfer { size: r.f64()? },
        CornerKind::Round => TipCorner::Round { radius: r.f64()? },
    })
}

fn put_fit<S: Sink>(w: &mut S, f: &StraightFit) -> Result<(), WriteError> {
    for v in [
        f.side_clearance,
        f.major_clearance,
        f.minor_clearance,
        f.hub_root_round,
        f.hub_tip_round,
    ] {
        w.f64(v)?;
    }
    Ok(())
}

fn take_fit<R: Source>(r: &mut R) -> Result<StraightFit, ReadError> {
    Ok(StraightFit {
        side_clearance: r.f64()?,
        major_clearance: r.f64()?,
        minor_clearance: r.f64()?,
        hub_root_round: r.f64()?,
        hub_tip_round: r.f64()?,
    })
}

impl Record for Spline {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let n = &self.numbers;
        match &n.form {
            SplineForm::Involute(i) => {
                w.tag(FormKind::Involute);
                for v in [
                    i.module,
                    i.pressure_angle,
                    i.addendum,
                    i.dedendum,
                    i.root_fillet,
                    i.profile_shift,
                    i.thinning,
                    i.hub_addendum,
                    i.hub_root_round,
                    i.form_clearance,
                ] {
                    put_opt(w, v)?;
                }
                w.f64(i.side_clearance)?;
                w.f64(i.tip_clearance)?;
            }
            SplineForm::Straight(s) => {
                w.tag(FormKind::Straight);
                put_opt(w, s.major_diameter)?;
                w.f64(s.minor_diameter)?;
                w.f64(s.tooth_width)?;
                w.f64(s.root_round)?;
                put_corner(w, s.tip)?;
                put_fit(w, &s.fit)?;
            }
            SplineForm::Serration(s) => {
                w.tag(FormKind::Serration);
                put_opt(w, s.major_diameter)?;
                w.f64(s.minor_diameter)?;
                put_opt(w, s.flank_angle)?;
                w.f64(s.root_round)?;
                put_corner(w, s.tip)?;
                put_fit(w, &s.fit)?;
            }
        }
        w.u32(n.teeth);
        w.f64(n.length)?;
        let (make, hub) = match n.make {
            SplineMake::Shaft => (MakeKind::Shaft, 0.0),
            SplineMake::Hub { diameter } => (MakeKind::Hub, diameter),
            SplineMake::Both { hub_diameter } => (MakeKind::Both, hub_diameter),
        };
        w.tag(make);
        w.f64(hub)?;
        let (master, angle) = match n.master {
            SplineMaster::None => (MasterKind::None, 0.0),
            SplineMaster::ToothOut { angle } => (MasterKind::ToothOut, angle),
            SplineMaster::WideTooth { angle } => (MasterKind::WideTooth, angle),
        };
        w.tag(master);
        w.f64(angle)?;
        put_opt(w, n.cutter_diameter)?;
        put_chamfer(w, n.end_chamfer)?;
        put_chamfer(w, n.entry_chamfer)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let form = match r.tag::<FormKind>()? {
            FormKind::Involute => {
                let mut o = [None; 10];
                for slot in &mut o {
                    *slot = take_opt(r)?;
                }
                let [
                    module,
                    pressure_angle,
                    addendum,
                    dedendum,
                    root_fillet,
                    profile_shift,
                    thinning,
                    hub_addendum,
                    hub_root_round,
                    form_clearance,
                ] = o;
                SplineForm::Involute(InvoluteNumbers {
                    module,
                    pressure_angle,
                    addendum,
                    dedendum,
                    root_fillet,
                    profile_shift,
                    thinning,
                    hub_addendum,
                    hub_root_round,
                    form_clearance,
                    side_clearance: r.f64()?,
                    tip_clearance: r.f64()?,
                })
            }
            FormKind::Straight => SplineForm::Straight(StraightNumbers {
                major_diameter: take_opt(r)?,
                minor_diameter: r.f64()?,
                tooth_width: r.f64()?,
                root_round: r.f64()?,
                tip: take_corner(r)?,
                fit: take_fit(r)?,
            }),
            FormKind::Serration => SplineForm::Serration(SerrationNumbers {
                major_diameter: take_opt(r)?,
                minor_diameter: r.f64()?,
                flank_angle: take_opt(r)?,
                root_round: r.f64()?,
                tip: take_corner(r)?,
                fit: take_fit(r)?,
            }),
        };
        let teeth = r.u32()?;
        let length = r.f64()?;
        let make = match r.tag::<MakeKind>()? {
            MakeKind::Shaft => {
                r.unused_f64(MakeKind::RECORD)?;
                SplineMake::Shaft
            }
            MakeKind::Hub => SplineMake::Hub { diameter: r.f64()? },
            MakeKind::Both => SplineMake::Both {
                hub_diameter: r.f64()?,
            },
        };
        let master = match r.tag::<MasterKind>()? {
            MasterKind::None => {
                r.unused_f64(MasterKind::RECORD)?;
                SplineMaster::None
            }
            MasterKind::ToothOut => SplineMaster::ToothOut { angle: r.f64()? },
            MasterKind::WideTooth => SplineMaster::WideTooth { angle: r.f64()? },
        };
        Ok(Self {
            numbers: SplineNumbers {
                form,
                teeth,
                length,
                make,
                master,
                cutter_diameter: take_opt(r)?,
                end_chamfer: take_chamfer(r)?,
                entry_chamfer: take_chamfer(r)?,
            },
        })
    }
}

impl Params for Spline {
    const FEATURE: Feature = Feature::ShaftSpline;
}
