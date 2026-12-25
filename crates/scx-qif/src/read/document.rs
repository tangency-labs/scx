// Written for solidcorex. Apache-2.0.
//! What the model and the requirements are read with: elements by their numbers, lengths in mm,
//! and a bound on the work a document can ask for.

use std::collections::BTreeMap;

use scx_step::{BuildError, StepError};

use super::tree::{At, Work, id, number};
use super::units::Units;

/// Why something in a document is not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unread {
    /// An element the schema requires in it is missing.
    Missing(&'static str),
    /// It refers to this number, which no element has that could stand there.
    Reference(u32),
    /// Text that is no finite number, or not as many as there have to be.
    Number,
    /// Its unit is not stated.
    Unit,
    /// Its numbers are binary.
    Binary,
    /// It is, or holds, an element of a kind that is not read here.
    Kind(String),
    /// Geometry placed by a transformation, which is not read.
    Transform,
    /// A direction without length, a size that is not above 0, or a length of nothing.
    Degenerate,
    /// A spline whose order, knots, points and weights do not fit together.
    Spline,
    /// It uses this shell, face or loop, which is another's.
    Shared(u32),
    /// It names no item of a body that is read.
    NoItems,
    /// A body that no part lists, in a document of several parts.
    Unowned,
    /// The document's references ask for more than [`MAX_WORK`](super::MAX_WORK) steps.
    Limit,
    /// The STEP reader, which builds the bodies, refuses it.
    Refused(Box<StepError>),
    /// It is read but cannot be built.
    Unbuilt(Box<BuildError>),
}

impl Unread {
    pub(super) fn kind_of(e: At<'_, '_>) -> Self {
        Self::Kind(e.name().to_owned())
    }

    /// The beginning of `word`, which many elements may refer to and none knows.
    pub(super) fn word(word: &str) -> Self {
        Self::Kind(word.chars().take(64).collect())
    }
}

pub(super) type R<T> = Result<T, Unread>;
pub(super) type V3 = [f64; 3];

/// A document's elements and units.
pub(super) struct Document<'t, 'a> {
    pub by_id: BTreeMap<u32, At<'t, 'a>>,
    pub units: Units,
    work: Work,
}

impl<'t, 'a> Document<'t, 'a> {
    pub fn new(by_id: BTreeMap<u32, At<'t, 'a>>, units: Units) -> Self {
        Self {
            by_id,
            units,
            work: Work::default(),
        }
    }

    /// Counts `n` more of the work.
    pub fn spend(&mut self, n: usize) -> R<()> {
        self.work.spend(n).ok_or(Unread::Limit)
    }

    /// A copy of `text`, which counts: many elements may refer to the one that holds it.
    pub fn copy(&mut self, text: &str) -> R<String> {
        self.spend(text.len())?;
        Ok(text.to_owned())
    }

    /// The element with the number `id`. Looking through it counts, however often.
    pub fn at(&mut self, id: u32) -> R<At<'t, 'a>> {
        let e = *self.by_id.get(&id).ok_or(Unread::Reference(id))?;
        self.work.visit(e).ok_or(Unread::Limit)?;
        Ok(e)
    }

    /// The element the number `r` holds names, an own one of this document.
    pub fn follow(&mut self, r: At<'t, 'a>) -> R<At<'t, 'a>> {
        self.at(reference(r)?)
    }

    /// The element `of/name/Id` names.
    pub fn named(&mut self, of: At<'t, 'a>, name: &'static str) -> R<At<'t, 'a>> {
        self.follow(need(need(of, name)?, "Id")?)
    }

    /// The length `e` states, mm.
    pub fn length(&self, e: At<'t, 'a>) -> R<f64> {
        let factor = self
            .units
            .length(e.given("linearUnit"))
            .ok_or(Unread::Unit)?;
        finite(number(e.text()).ok_or(Unread::Number)? * factor)
    }

    /// The length of the child `name` of `e`, above 0.
    pub fn size(&self, e: At<'t, 'a>, name: &'static str) -> R<f64> {
        let x = self.length(need(e, name)?)?;
        if x > 0.0 {
            Ok(x)
        } else {
            Err(Unread::Degenerate)
        }
    }

    /// The point `e` states, mm.
    pub fn point(&self, e: At<'t, 'a>) -> R<V3> {
        let factor = self
            .units
            .length(e.given("linearUnit"))
            .ok_or(Unread::Unit)?;
        let [x, y, z] = triple(e)?;
        Ok([
            finite(x * factor)?,
            finite(y * factor)?,
            finite(z * factor)?,
        ])
    }

    /// The points `e` lists, mm.
    pub fn points(&mut self, e: At<'t, 'a>) -> R<Vec<V3>> {
        let factor = self
            .units
            .length(e.given("linearUnit"))
            .ok_or(Unread::Unit)?;
        let all = self.numbers(e)?;
        let (points, rest) = all.as_chunks::<3>();
        if !rest.is_empty() || points.is_empty() {
            return Err(Unread::Number);
        }
        points
            .iter()
            .map(|p| {
                Ok([
                    finite(p[0] * factor)?,
                    finite(p[1] * factor)?,
                    finite(p[2] * factor)?,
                ])
            })
            .collect()
    }

    /// The numbers `e` lists. What it holds counts, not what it says it holds.
    pub fn numbers(&mut self, e: At<'t, 'a>) -> R<Vec<f64>> {
        let mut out = Vec::new();
        for t in e.text().split_ascii_whitespace() {
            out.push(number(t).ok_or(Unread::Number)?);
        }
        self.spend(out.len())?;
        Ok(out)
    }

    /// The numbers of the references `of/name` lists, empty where there is no such list.
    pub fn list(&mut self, of: At<'t, 'a>, name: &str) -> R<Vec<u32>> {
        let mut out = Vec::new();
        for r in of.child(name).into_iter().flat_map(At::children) {
            out.push(reference(r)?);
        }
        self.spend(out.len())?;
        Ok(out)
    }
}

/// The number `r` holds of an element of this document.
pub(super) fn reference(r: At<'_, '_>) -> R<u32> {
    if r.given("xId").is_some() {
        return Err(Unread::Kind("xId".to_owned()));
    }
    id(r.text()).ok_or(Unread::Number)
}

pub(super) fn need<'t, 'a>(e: At<'t, 'a>, name: &'static str) -> R<At<'t, 'a>> {
    e.child(name).ok_or(Unread::Missing(name))
}

pub(super) fn finite(x: f64) -> R<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(Unread::Number)
    }
}

/// Whether the attribute `name` (`xs:boolean`) of `e` is true; `default` where it is not given.
pub(super) fn flag(e: At<'_, '_>, name: &str, default: bool) -> bool {
    match e.given(name) {
        None => default,
        Some(v) => matches!(v, "true" | "1"),
    }
}

fn triple(e: At<'_, '_>) -> R<V3> {
    let mut out = [0.0; 3];
    let mut from = e.text().split_ascii_whitespace();
    for x in &mut out {
        *x = from.next().and_then(number).ok_or(Unread::Number)?;
    }
    if from.next().is_some() {
        return Err(Unread::Number);
    }
    Ok(out)
}

/// The direction `e` states, made a unit vector.
pub(super) fn direction(e: At<'_, '_>) -> R<V3> {
    unit(triple(e)?).ok_or(Unread::Degenerate)
}

pub(super) fn unit(v: V3) -> Option<V3> {
    // Scaled first, so that no square overflows or vanishes.
    let size = v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    if size == 0.0 || !v.iter().all(|x| x.is_finite()) {
        return None;
    }
    let [x, y, z] = v.map(|x| x / size);
    let l = (x * x + y * y + z * z).sqrt();
    Some([x / l, y / l, z / l])
}

pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `p + h d`.
pub(super) fn moved(p: V3, d: V3, h: f64) -> V3 {
    [p[0] + h * d[0], p[1] + h * d[1], p[2] + h * d[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_direction_is_a_unit_vector_however_long_it_was() {
        assert_eq!(unit([0.0, 1e300, 0.0]), Some([0.0, 1.0, 0.0]));
        assert_eq!(unit([1e-300, 0.0, 0.0]), Some([1.0, 0.0, 0.0]));
        assert_eq!(unit([0.0; 3]), None);
        assert_eq!(unit([f64::NAN, 1.0, 0.0]), None);
    }
}
