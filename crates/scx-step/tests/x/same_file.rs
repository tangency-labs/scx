// Written for solidcorex. Apache-2.0.
//! Whether two files the writer gave say the same (PF8600): the same records on the same
//! records, whatever their numbers. Shared by `write/everything.rs` and scx-lab's
//! `step_round_trip.rs`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use scx_p21::Exchange;
use scx_p21::exchange::Param;

/// The records that are in one file and not in the other, as text: `-` in `first` only, `+` in
/// `second` only. A record is told by all it leads to, so a record on another item is another
/// record.
///
/// One thing may differ and is not listed: a line's `VECTOR` has the speed the edge had, and the
/// reader gives every line unit speed, the same points at another parameter. Every `VECTOR` is
/// taken as of length 1.
///
/// Real numbers are the same where they agree to six decimals, or to seven figures from 10 on:
/// a direction made a unit again and a figure integrated again move in their last places.
pub fn differences(first: &Exchange, second: &Exchange) -> Vec<String> {
    let mut classes = BTreeMap::new();
    let (a, b) = (kinds(first, &mut classes), kinds(second, &mut classes));
    let texts: BTreeMap<usize, &String> = classes.iter().map(|(t, k)| (*k, t)).collect();
    let only = |sign: char, x: &BTreeSet<usize>, y: &BTreeSet<usize>| -> Vec<String> {
        x.difference(y)
            .map(|k| format!("{sign}{}", texts[k]))
            .collect()
    };
    [only('-', &a, &b), only('+', &b, &a)].concat()
}

/// The classes of a file's records; equal records on equal records have one class.
fn kinds(ex: &Exchange, classes: &mut BTreeMap<String, usize>) -> BTreeSet<usize> {
    let mut of = BTreeMap::new();
    ex.instances()
        .map(|(id, _)| class(ex, id, classes, &mut of))
        .collect()
}

/// The class of `#id`: of its text with each reference's class for its number.
fn class(
    ex: &Exchange,
    id: u64,
    classes: &mut BTreeMap<String, usize>,
    of: &mut BTreeMap<u64, Option<usize>>,
) -> usize {
    match of.get(&id) {
        Some(Some(k)) => return *k,
        Some(None) => panic!("#{id} leads back to itself"),
        None => of.insert(id, None),
    };
    let mut text = String::new();
    for r in ex.get(id).unwrap().records() {
        write!(text, "{}(", r.name).unwrap();
        for (k, p) in r.params.iter().enumerate() {
            if r.name == "VECTOR" && k == 2 {
                text += "1,";
            } else {
                say(p, &mut text, &mut |to| {
                    // A size that is a datum's feature applies to itself.
                    (to != id).then(|| class(ex, to, classes, of))
                });
            }
        }
        text += ")";
    }
    let next = classes.len();
    let k = *classes.entry(text).or_insert(next);
    of.insert(id, Some(k));
    k
}

fn say(p: &Param, text: &mut String, class: &mut dyn FnMut(u64) -> Option<usize>) {
    match p {
        Param::Ref(id) => match class(*id) {
            Some(k) => write!(text, "#{k},").unwrap(),
            None => *text += "itself,",
        },
        Param::List(l) => {
            *text += "(";
            for p in l {
                say(p, text, class);
            }
            *text += "),";
        }
        Param::Typed { name, value } => {
            write!(text, "{name}(").unwrap();
            say(value, text, class);
            *text += "),";
        }
        Param::Real(x) => {
            // No logarithm: the step grows with the number of figures before the point.
            let mut step = 1e-6;
            while step * 1e7 <= x.abs() {
                step *= 10.0;
            }
            write!(text, "{:.0}*{step:e},", (x / step).round() + 0.0).unwrap();
        }
        p => write!(text, "{p:?},").unwrap(),
    }
}
