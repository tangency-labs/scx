// Written for solidcorex. Apache-2.0.
//! The units of a document's lengths and angles.
//!
//! A value is in the unit it names (`linearUnit`, `angularUnit`), which `FileUnits` states, or in
//! the primary one. What is required and measured is in the primary PMI unit where there is one
//! (`PrimaryUnitsType`).

use core::f64::consts::PI;
use std::collections::BTreeMap;

use super::error::Malformed;
use super::tree::{At, Wrong, number};

/// What a value measures.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// A length, given in mm.
    Length,
    /// An angle, given in radians.
    Angle,
}

/// The factors that take a document's values to mm and radians.
#[derive(Debug, Default)]
pub(crate) struct Units {
    lengths: Table,
    angles: Table,
    assumed: Option<scx_p21::units::Units>,
}

#[derive(Debug, Default)]
struct Table {
    named: BTreeMap<String, f64>,
    primary: Option<f64>,
    pmi: Option<f64>,
}

impl Units {
    /// Those `document` states, and `assumed` where it states no primary one.
    pub fn read(
        document: At<'_, '_>,
        assumed: Option<scx_p21::units::Units>,
    ) -> Result<Self, Wrong> {
        let mut out = Self {
            assumed,
            ..Self::default()
        };
        let Some(units) = document.child("FileUnits") else {
            return Ok(out);
        };
        for list in units.children() {
            let primary = list.name() == "PrimaryUnits";
            for u in list.children() {
                let (table, si) = match u.name() {
                    "LinearUnit" | "PMILinearUnit" => (&mut out.lengths, "meter"),
                    "AngularUnit" | "PMIAngularUnit" => (&mut out.angles, "radian"),
                    _ => continue,
                };
                let factor = factor(u, si)?;
                if primary {
                    let slot = if u.name().starts_with("PMI") {
                        &mut table.pmi
                    } else {
                        &mut table.primary
                    };
                    *slot = Some(factor);
                }
                if let Some(name) = u.child("UnitName") {
                    table.named.entry(name.text().to_owned()).or_insert(factor);
                }
            }
        }
        Ok(out)
    }

    /// The factor for a length of the geometry that names the unit `name`, or none; `None`
    /// where the document does not state it.
    pub fn length(&self, name: Option<&str>) -> Option<f64> {
        match name {
            Some(name) => self.lengths.named.get(name).copied(),
            None => self.lengths.primary.or_else(|| self.assumed.map(|a| a.len)),
        }
    }

    /// The factor for a PMI value of `quantity` that names the unit `name`, or none; `None`
    /// where the document does not state it.
    pub fn pmi(&self, quantity: Quantity, name: Option<&str>) -> Option<f64> {
        let (table, assumed) = match quantity {
            Quantity::Length => (&self.lengths, self.assumed.map(|a| a.len)),
            Quantity::Angle => (&self.angles, self.assumed.map(|a| a.ang)),
        };
        match name {
            Some(name) => table.named.get(name).copied(),
            None => table.pmi.or(table.primary).or(assumed),
        }
    }
}

/// The factor from the unit `u` to mm or radians: `Factor` times the SI unit, which a unit
/// without a conversion is.
fn factor(u: At<'_, '_>, si: &str) -> Result<f64, Wrong> {
    let wrong = || u.wrong(Malformed::Unit);
    if u.child("UnitName").is_none_or(|n| n.text().is_empty())
        || u.child("SIUnitName").is_some_and(|n| n.text() != si)
    {
        return Err(wrong());
    }
    let mut f = 1.0;
    if let Some(c) = u.child("UnitConversion") {
        f = c
            .child("Factor")
            .and_then(|f| number(f.text()))
            .filter(|f| *f > 0.0)
            .ok_or_else(wrong)?;
        // A length or angle of nothing is nothing in every unit.
        if c.child("Offset")
            .is_some_and(|o| number(o.text()) != Some(0.0))
        {
            return Err(wrong());
        }
    }
    let degree = PI / 180.0;
    Ok(match si {
        "meter" => f * 1000.0,
        // Files round the degree's factor; this says which number they mean.
        _ if (f - degree).abs() < 1e-9 * degree => degree,
        _ => f,
    })
}
