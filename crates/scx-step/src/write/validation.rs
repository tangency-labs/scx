// Written for solidcorex. Apache-2.0.
//! Geometric validation properties (CAx-IF recommended practice): the volume, surface area and
//! centroid of a part, written beside its shape so a reader can check what it built, and read
//! back by [`crate::validation::read`].
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property` on the part's
//! `PRODUCT_DEFINITION_SHAPE`, with a `PROPERTY_DEFINITION_REPRESENTATION` to a
//! `REPRESENTATION` of one `MEASURE_REPRESENTATION_ITEM` (`volume measure`, `surface area
//! measure`) or one `CARTESIAN_POINT` (`centre point`). The measures are in cubic and square
//! millimetres, each a `DERIVED_UNIT` of the context's millimetre (a `VOLUME_UNIT` or
//! `AREA_UNIT`), as the recommended practice spells them; the centroid is in the context's
//! millimetres, like every coordinate. [`crate::validation::read`] reads them back.
//!
//! The values come from [`scx_mass::mass`] at the accuracy the caller asks for, and are written
//! only where the integrator's own estimate is within it and is a bound: a reader of the file gets
//! the figure alone, and no word that its error is a guess. Otherwise the part is listed in
//! [`Written::omitted`](super::Written::omitted) with the cause.

use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_mass::{MassError, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::vector3d::Point3;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::{P21Error, Writer};

/// The validation properties a part's bodies have, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Validation {
    /// The part (its index in the list written).
    pub part: usize,
    /// The volume of its solids, mm^3; `None` when it has none.
    pub volume: Option<f64>,
    /// The area of its boundary (sheets included), mm^2.
    pub area: f64,
    /// The centroid of its solids' volume; `None` when it has none.
    pub centroid: Option<[f64; 3]>,
    /// The integrator's error estimate of the volume.
    pub volume_error: f64,
    /// The integrator's error estimate of the area.
    pub area_error: f64,
    /// As [`scx_mass::Mass::owed`]: [`Owed::ScxRetry`] where a face was integrated by scx's own
    /// retry (PF1222). The writer has no result body to note it on, so it is reported here.
    pub owed: Option<Owed>,
    /// As [`scx_mass::Mass::area_owed`]: [`Owed::StripArea`] where `area_error` is no bound.
    pub area_owed: Option<Owed>,
    /// As [`scx_mass::Mass::gaps_proved`]: whether the errors rest on proved gaps alone.
    pub gaps_proved: bool,
}

/// The sums of a part's bodies.
pub(crate) fn totals(
    part: usize,
    bodies: &[&Brep],
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Validation, MassError> {
    let spec = MassSpec::new(accuracy).with_about(Point3::new(0.0, 0.0, 0.0));
    let (mut volume, mut area, mut first) = (0.0, 0.0, [0.0; 3]);
    let (mut volume_error, mut area_error, mut owed) = (0.0, 0.0, None);
    let (mut area_owed, mut gaps_proved) = (None, true);
    for b in bodies.iter().filter(|b| b.faces().len() > 0) {
        let m = mass(b, &spec, scratch, budget, stop)?;
        volume += m.volume;
        area += m.area;
        first = [
            first[0] + m.first.x,
            first[1] + m.first.y,
            first[2] + m.first.z,
        ];
        volume_error += m.error.volume;
        area_error += m.error.area;
        owed = owed.or(m.owed);
        area_owed = area_owed.or(m.area_owed);
        gaps_proved &= m.gaps_proved;
    }
    let solid = volume > 0.0;
    Ok(Validation {
        part,
        volume: solid.then_some(volume),
        area,
        centroid: solid.then(|| first.map(|x| x / volume)),
        volume_error,
        area_error,
        owed,
        area_owed,
        gaps_proved,
    })
}

/// Whether the estimate is within `accuracy` of the value, and stands for one: what "proved" means for a
/// number the integrator estimates. Not where the area's error is no bound, or where a gap it rests
/// on is not proved (row PF7143).
pub(crate) fn within(v: &Validation, accuracy: RelAccuracy) -> bool {
    let a = accuracy.get();
    v.area_owed.is_none()
        && v.gaps_proved
        && v.volume.is_none_or(|x| v.volume_error <= a * x.abs())
        && v.area_error <= a * v.area.abs()
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

/// The millimetre to the power `exponent`, as the `kind` (`VOLUME_UNIT`, `AREA_UNIT`) it is,
/// shared.
pub(crate) fn derived(w: &mut Writer, kind: &str, exponent: f64) -> Result<u64, P21Error> {
    let mm = super::millimetre(w)?;
    let element = w.add(Instance::simple(
        "DERIVED_UNIT_ELEMENT",
        vec![r(mm), Param::Real(exponent)],
    ))?;
    let mut records = vec![
        Record::new("DERIVED_UNIT", vec![Param::List(vec![r(element)])]),
        Record::new(kind, vec![]),
    ];
    records.sort_by(|a, b| a.name.cmp(&b.name));
    w.add(Instance::complex(records))
}

/// Writes `v` on the part's `PRODUCT_DEFINITION_SHAPE` `pds`, in the context `ctx`.
pub(crate) fn write(
    w: &mut Writer,
    v: &Validation,
    name: &str,
    pds: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let property = |w: &mut Writer, what: &str, rep_name: &str, item: u64| {
        let rep = w.add_distinct(Instance::simple(
            "REPRESENTATION",
            vec![s(rep_name), Param::List(vec![r(item)]), r(ctx)],
        ))?;
        let pd = w.add_distinct(Instance::simple(
            "PROPERTY_DEFINITION",
            vec![
                s("geometric validation property"),
                s(&format!("{what} of {name}")),
                r(pds),
            ],
        ))?;
        w.add_distinct(Instance::simple(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(pd), r(rep)],
        ))
        .map(|_| ())
    };
    if let Some(volume) = v.volume {
        let unit = derived(w, "VOLUME_UNIT", 3.0)?;
        let item = w.add_distinct(Instance::simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s("volume measure"),
                Param::typed("VOLUME_MEASURE", Param::Real(volume)),
                r(unit),
            ],
        ))?;
        property(w, "volume", "volume", item)?;
    }
    let unit = derived(w, "AREA_UNIT", 2.0)?;
    let item = w.add_distinct(Instance::simple(
        "MEASURE_REPRESENTATION_ITEM",
        vec![
            s("surface area measure"),
            Param::typed("AREA_MEASURE", Param::Real(v.area)),
            r(unit),
        ],
    ))?;
    property(w, "area", "surface area", item)?;
    if let Some(c) = v.centroid {
        let item = w.add_distinct(Instance::simple(
            "CARTESIAN_POINT",
            vec![
                s("centre point"),
                Param::List(c.iter().map(|x| Param::Real(*x)).collect()),
            ],
        ))?;
        property(w, "centroid", "centroid", item)?;
    }
    Ok(())
}
