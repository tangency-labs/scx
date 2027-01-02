// Written for solidcorex. Apache-2.0.
//! A laminate in a file in centimetres, metres, inches and feet (#4470).

use scx_step::ReadOptions;
use scx_step::composite::read;
use scx_step::write::composite::{Composite, Instruction};
use scx_step::write::{LengthUnit, WriteOptions};

use super::write::{all_match, four, near, parts, sheets, strict, written};
use super::write_instructions::three;
use crate::unit_lengths::{lines, powers};

/// Four plies with their thickness, sheets, basis and instructions: in each unit they read back as
/// in millimetres, and what the file states of their areas is what is measured.
#[test]
fn a_laminate_says_the_same_in_each_unit() {
    let sheets = sheets();
    let instructions: Vec<Instruction<'static>> = three();
    let mut c: Composite<'_> = four(&sheets);
    c.plies[1].shapes[0].key = instructions[0].target;
    c.instructions = instructions;
    let parts = parts(&sheets[0]);
    let file = |unit| {
        let opts: WriteOptions = strict().in_unit(unit);
        written(&parts, &c, &opts).unwrap()
    };
    let first = file(LengthUnit::Millimetre);
    let want = read(&first, &ReadOptions::default());
    let stated = all_match(&first, &want);
    for unit in LengthUnit::ALL {
        let ex = file(unit);
        let got = read(&ex, &ReadOptions::default());
        assert_eq!((&got.unread[..], &got.faults[..]), (&[][..], &[][..]));
        assert_eq!(all_match(&ex, &got), stated);
        assert_eq!(got.plies.len(), 4);
        for (got, want) in got.plies.iter().zip(&want.plies) {
            assert!(near(got.thickness.unwrap(), 0.125), "{unit:?}");
            assert_eq!(got.name, want.name);
        }
        let points = |c: &scx_step::composite::Composites| -> Vec<f64> {
            let all = c.instructions.iter().filter_map(|i| i.point);
            all.flat_map(|(_, at)| at).collect()
        };
        let (a, b) = (points(&got), points(&want));
        assert!(!a.is_empty() && a.len() == b.len());
        assert!(a.iter().zip(&b).all(|(a, b)| near(*a, *b)), "{a:?} {b:?}");
        let found = powers(&first, &ex, unit.mm());
        if unit == LengthUnit::Inch {
            assert_eq!(
                lines(&found),
                [
                    "CARTESIAN_POINT 1: 1",
                    "DIRECTION 1: 0",
                    "INTEGER_REPRESENTATION_ITEM 1: 0",
                    "MEASURE_REPRESENTATION_ITEM 1 AREA_MEASURE: 2",
                    "MEASURE_REPRESENTATION_ITEM 1 LENGTH_MEASURE: 1",
                    "MEASURE_REPRESENTATION_ITEM 1 PLANE_ANGLE_MEASURE: 0",
                    "MEASURE_REPRESENTATION_ITEM 1 POSITIVE_RATIO_MEASURE: 0",
                    "RATIO_MEASURE_WITH_UNIT 0 RATIO_MEASURE: 0",
                    "UNCERTAINTY_MEASURE_WITH_UNIT 0 LENGTH_MEASURE: 1",
                    "VECTOR 2: 1",
                ]
            );
        }
    }
}
