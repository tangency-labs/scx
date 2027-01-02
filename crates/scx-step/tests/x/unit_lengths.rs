// Written for solidcorex. Apache-2.0.
//! Which numbers of a file followed its length unit: the file held against the same one in
//! millimetres, record by record. Shared by `write/length_unit.rs` and `composite/write_units.rs`.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};

/// The records that say what a unit is, and not how long something is: the units with what they
/// are made of.
fn of_units(ex: &Exchange) -> BTreeSet<u64> {
    let unit = |e: &Instance| {
        ["NAMED_UNIT", "DERIVED_UNIT", "DERIVED_UNIT_ELEMENT"]
            .iter()
            .chain(&["DIMENSIONAL_EXPONENTS"])
            .any(|kind| e.has(kind))
    };
    let mut found = BTreeSet::new();
    for (id, e) in ex.instances() {
        if unit(e) {
            found.insert(id);
        }
        // An inch is 25.4 of millimetres.
        let factor = e.record("CONVERSION_BASED_UNIT");
        found.extend(factor.and_then(|of| of[1].as_ref_id()));
    }
    found
}

fn reals(p: &Param, at: &str, into: &mut Vec<(String, f64)>) {
    match p {
        Param::Real(x) => into.push((at.to_owned(), *x)),
        Param::List(of) => of.iter().for_each(|p| reals(p, at, into)),
        Param::Typed { name, value } => reals(value, &format!("{at} {name}"), into),
        _ => {}
    }
}

/// The records but for the units: their types, and their real numbers by record and slot.
fn records(ex: &Exchange) -> Vec<(String, Vec<(String, f64)>)> {
    let units = of_units(ex);
    let of = ex.instances().filter(|(id, _)| !units.contains(id));
    of.map(|(_, e)| {
        let (mut name, mut numbers) = (String::new(), Vec::new());
        for r in e.records() {
            name += &r.name;
            for (k, p) in r.params.iter().enumerate() {
                reals(p, &format!("{} {k}", r.name), &mut numbers);
            }
        }
        (name, numbers)
    })
    .collect()
}

/// For each place of `file` with a number other than zero, as `CARTESIAN_POINT 1`: by which
/// powers of `size`, the millimetres in its length unit, its numbers are smaller than those of
/// the same file in millimetres, `mm`. The two have the same records in the same order.
pub fn powers(mm: &Exchange, file: &Exchange, size: f64) -> BTreeMap<String, BTreeSet<i32>> {
    let (a, b) = (records(mm), records(file));
    assert_eq!(a.len(), b.len());
    let mut found: BTreeMap<String, BTreeSet<i32>> = BTreeMap::new();
    for ((name, a), (other, b)) in a.iter().zip(&b) {
        assert_eq!((name, a.len()), (other, b.len()));
        for ((at, x), (_, y)) in a.iter().zip(b) {
            if *x == 0.0 {
                assert_eq!(*y, 0.0, "{at}");
                continue;
            }
            let scales = [1.0, size, size * size, size * size * size];
            let near = |s: f64| (y * s - x).abs() <= 1e-14 * x.abs();
            let power = (0..).zip(scales).find(|(_, s)| near(*s)).map(|(k, _)| k);
            let power = power.unwrap_or_else(|| panic!("{at}: {x} became {y}"));
            found.entry(at.clone()).or_default().insert(power);
        }
    }
    found
}

/// What [`powers`] found, a line a place.
pub fn lines(found: &BTreeMap<String, BTreeSet<i32>>) -> Vec<String> {
    let of = found.iter().map(|(at, powers)| {
        let all: Vec<String> = powers.iter().map(ToString::to_string).collect();
        format!("{at}: {}", all.join(" "))
    });
    of.collect()
}
