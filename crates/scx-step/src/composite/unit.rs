// Written for solidcorex. Apache-2.0.
//! The measures of representation items, in units whose size the file states. The geometry of a
//! part reads a unit of no stated size as its base; a thickness or an angle read so would be a
//! made-up number, so here such a measure has no value.

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::units::{UnitKind, listed, unit_factor};

use super::orientation::item_name;

/// The most elements of a derived unit read.
const MAX_ELEMENTS: usize = 6;

/// A measure that is one of its kind and has no value: no number, or a unit of no stated size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct NoValue;

/// What a measure item states: `None` where it is no measure of the kind asked for.
pub(super) type Stated<T> = Option<Result<T, NoValue>>;

/// The kind and size of unit `#id` (millimetres, radians), where the file states them, by the one
/// reader of the file's units ([`unit_factor`]).
fn size(ex: &Exchange, id: u64) -> Option<(UnitKind, f64)> {
    unit_factor(ex, id).filter(|(kind, _)| *kind != UnitKind::Other)
}

/// The size of the one length unit (millimetres) and the one plane angle unit (radians) context
/// `#id` names, `None` for a kind it names none of. `Err` where one has no stated size, or two
/// of a kind differ.
pub(super) fn sizes(ex: &Exchange, id: u64) -> Result<[Option<f64>; 2], NoValue> {
    let mut sizes = [None; 2];
    for (_, u) in listed(ex, id) {
        let (kind, size) = size(ex, u).ok_or(NoValue)?;
        let [length, angle] = &mut sizes;
        let slot = if kind == UnitKind::Length {
            length
        } else {
            angle
        };
        if *slot.get_or_insert(size) != size {
            return Err(NoValue);
        }
    }
    Ok(sizes)
}

/// The value and unit of a `MEASURE_REPRESENTATION_ITEM` whose measure type ends with `kind`.
fn measure(e: &Instance, kind: &str) -> Stated<(f64, Option<u64>)> {
    // A complex item keeps its value and unit in MEASURE_WITH_UNIT; a CURVE_11 with an offset
    // is one.
    let own = e.record("MEASURE_REPRESENTATION_ITEM")?;
    let (value, unit) = if e.is_complex() {
        let m = e.record("MEASURE_WITH_UNIT")?;
        (m.first(), m.get(1))
    } else {
        (own.get(1), own.get(2))
    };
    let Param::Typed { name, value } = value? else {
        return None;
    };
    name.ends_with(kind).then(|| {
        let value = value.as_f64().ok_or(NoValue)?;
        Ok((value, unit.and_then(Param::as_ref_id)))
    })
}

fn scaled(ex: &Exchange, e: &Instance, name: &str, kind: UnitKind) -> Stated<f64> {
    let (value, unit) = match measure(e, name)? {
        Ok(m) => m,
        Err(e) => return Some(Err(e)),
    };
    let size = unit.and_then(|u| size(ex, u)).filter(|s| s.0 == kind);
    let value = size.and_then(|s| crate::units::scaled(value, s.1));
    Some(value.ok_or(NoValue))
}

/// The length (mm) a measure item states.
pub(super) fn length(ex: &Exchange, e: &Instance) -> Stated<f64> {
    scaled(ex, e, "LENGTH_MEASURE", UnitKind::Length)
}

/// The plane angle (radians) a measure item states.
pub(super) fn angle(ex: &Exchange, e: &Instance) -> Stated<f64> {
    scaled(ex, e, "PLANE_ANGLE_MEASURE", UnitKind::Angle)
}

/// The square millimetres an area measure states, in a derived unit of length units whose size is
/// stated and whose exponents add up to two.
pub(super) fn area(ex: &Exchange, e: &Instance) -> Stated<f64> {
    let (value, unit) = match measure(e, "AREA_MEASURE")? {
        Ok(m) => m,
        Err(e) => return Some(Err(e)),
    };
    let square = || {
        let unit = ex.get(unit?)?;
        let elements = ["DERIVED_UNIT", "AREA_UNIT"]
            .iter()
            .find_map(|n| unit.record(n)?.first()?.as_list())?;
        let (mut sum, mut scale) = (0, 1.0);
        for element in elements.get(..MAX_ELEMENTS.min(elements.len()))? {
            let p = ex
                .get(element.as_ref_id()?)?
                .record("DERIVED_UNIT_ELEMENT")?;
            let (UnitKind::Length, mm) = size(ex, p.first()?.as_ref_id()?)? else {
                return None;
            };
            let power = p.get(1)?.as_i64().filter(|p| (-3..=3).contains(p))?;
            sum += power;
            scale *= scx_num::fmath::powi(mm, i32::try_from(power).ok()?);
        }
        (sum == 2 && elements.len() <= MAX_ELEMENTS).then_some(value * scale)
    };
    Some(square().filter(|a| a.is_finite()).ok_or(NoValue))
}

/// The number a ratio measure states, in a unit that is one of a ratio.
pub(super) fn ratio(ex: &Exchange, e: &Instance) -> Stated<f64> {
    let (value, unit) = match measure(e, "RATIO_MEASURE")? {
        Ok(m) => m,
        Err(e) => return Some(Err(e)),
    };
    let of_ratio = unit
        .and_then(|u| ex.get(u))
        .is_some_and(|u| u.has("RATIO_UNIT"));
    Some(if of_ratio { Ok(value) } else { Err(NoValue) })
}

/// The one value of `found`: of those whose name has `word`, else of all. `Err` where they
/// differ or one of them has none; `None` where there are none.
pub(super) fn one_of<T: Copy + PartialEq>(
    found: &[(String, Result<T, NoValue>)],
    word: &str,
) -> Stated<T> {
    let any = found.iter().any(|(n, _)| n.contains(word));
    let mut values = found
        .iter()
        .filter(|(n, _)| !any || n.contains(word))
        .map(|f| f.1);
    let first = values.next()?;
    Some(if values.all(|v| v == first) {
        first
    } else {
        Err(NoValue)
    })
}

/// The value of a `BOOLEAN_REPRESENTATION_ITEM`.
pub(super) fn boolean(e: &Instance) -> Stated<bool> {
    let own = e.record("BOOLEAN_REPRESENTATION_ITEM")?;
    let value = if e.is_complex() {
        e.record("BOOLEAN_LITERAL").and_then(<[_]>::first)
    } else {
        own.get(1)
    };
    Some(value.and_then(Param::as_bool).ok_or(NoValue))
}

/// `name` of an item, for [`one_of`].
pub(super) fn named(e: &Instance) -> String {
    super::graph::plain(item_name(e))
}
