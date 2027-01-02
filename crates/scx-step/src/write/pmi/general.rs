// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! A part's general tolerances (CAx-IF recommended practice 4.1 §4.1, Figure 3; ISO/TS
//! 10303-1052; read back by [`crate::pmi::read`]).

use super::{Out, Param, R, Record, r, real, refs, s};
use crate::pmi::generals as names;
use crate::pmi::{Allowed, Applies, Cell, General};

impl Out<'_, '_, '_> {
    /// General tolerance `k`: a property of the part's shape with its class in a `default
    /// tolerances` representation, its cells in a `DEFAULT_TOLERANCE_TABLE` related to that, and
    /// its standard a document applied to the property.
    pub(super) fn general(&mut self, k: usize, g: &General) -> R<()> {
        let context = self.shared("REPRESENTATION_CONTEXT", vec![s(""), s("default setting")])?;
        // Unnamed, as the figure has it: a named property of one text is a user attribute to
        // some readers.
        let property = self.add("PROPERTY_DEFINITION", vec![s(""), s(""), r(self.at.pds)])?;
        self.did(Record::General(k), property, property);
        let class = self.add(
            "DESCRIPTIVE_REPRESENTATION_ITEM",
            vec![s(names::CLASS), s(&g.class)],
        )?;
        let rep = self.add(
            "REPRESENTATION",
            vec![s(names::DEFAULTS), refs(&[class]), r(context)],
        )?;
        self.add(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(property), r(rep)],
        )?;
        if !g.cells.is_empty() {
            let mut cells = Vec::with_capacity(g.cells.len());
            for cell in &g.cells {
                cells.push(self.cell(cell)?);
            }
            let table = self.add(
                "DEFAULT_TOLERANCE_TABLE",
                vec![s(""), refs(&cells), r(context)],
            )?;
            // The table is the first of the two (WR2 of `default_tolerance_table`).
            self.add(
                "REPRESENTATION_RELATIONSHIP",
                vec![s(names::DEFINITION), s(""), r(table), r(rep)],
            )?;
        }
        if !g.standard.is_empty() {
            self.document(&g.standard, None, property)?;
        }
        Ok(())
    }

    fn cell(&mut self, c: &Cell) -> R<u64> {
        let mut items = Vec::new();
        match c.of {
            Applies::Sizes { from, to } => {
                items.push(self.measure_item(from, false, names::FROM)?);
                items.push(self.measure_item(to, false, names::TO)?);
            }
            Applies::Decimals(n) => items.push(self.count_item(n, names::DECIMALS)?),
            Applies::Digits(n) => items.push(self.count_item(n, names::DIGITS)?),
        }
        let limits = match c.limits {
            None => None,
            Some(Allowed::Length { lower, upper }) => Some((lower, upper, false)),
            Some(Allowed::Angle { lower, upper }) => Some((lower, upper, true)),
        };
        if let Some((lower, upper, angle)) = limits {
            if lower == -upper {
                items.push(self.measure_item(upper, angle, names::PLUS_MINUS)?);
            } else {
                items.push(self.measure_item(lower, angle, names::LOWER)?);
                items.push(self.measure_item(upper, angle, names::UPPER)?);
            }
        }
        if !c.text.is_empty() {
            items.push(self.add(
                "DESCRIPTIVE_REPRESENTATION_ITEM",
                vec![s(names::TEXT), s(&c.text)],
            )?);
        }
        self.add(
            "DEFAULT_TOLERANCE_TABLE_CELL",
            // A defined type in a select is typed (ISO 10303-21 §12.1.8).
            vec![
                s(&c.class),
                Param::typed("SET_REPRESENTATION_ITEM", refs(&items)),
            ],
        )
    }

    /// The number `n` as an item named `name`. A count has no unit, and a measure must have one:
    /// a derived unit of dimension none.
    fn count_item(&mut self, n: u8, name: &str) -> R<u64> {
        let element = self.shared("DERIVED_UNIT_ELEMENT", vec![r(self.at.length), real(0.0)])?;
        let unit = self.shared("DERIVED_UNIT", vec![refs(&[element])])?;
        self.add(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s(name),
                Param::typed("COUNT_MEASURE", real(f64::from(n))),
                r(unit),
            ],
        )
    }
}
