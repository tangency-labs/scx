// Written for solidcorex. Apache-2.0.
//! What the model and the requirements are read with: elements by their numbers, lengths in mm,
//! and a bound on the work a document can ask for.

use std::collections::BTreeMap;

use scx_num::interval::Ivl;
use scx_step::{BuildError, SkipReason, StepError};

use super::agree::known;
use super::tree::{At, Work, id};
use super::units::{Units, difference, exact, half_unit, of_direction, scaled};
use crate::uuid::Uuid;

/// Why something in a document is not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unread {
    /// An element the schema requires in it is missing.
    Missing(&'static str),
    /// It has two of this element, where one is meant.
    Repeated(&'static str),
    /// The document does not say which of several it means, or says two things that do not agree:
    /// the element or attribute.
    Undecided(&'static str),
    /// It has no number, or refers to something by a text that is none.
    Id,
    /// It refers to this number, which no element has that could stand there.
    Reference(u32),
    /// An identifier that is no UUID: its text, at most 64 characters of it. What it is of is
    /// read without it.
    Uuid(String),
    /// Text that is no finite number, one that is not 0 and too small for a double, one outside
    /// what its element allows, or not as many as there have to be.
    Number,
    /// Its unit is not stated, or the document does not say how large it is.
    Unit,
    /// Its numbers are binary.
    Binary,
    /// It is, holds or says what is not read here: the element's or attribute's name, or the word.
    Kind(String),
    /// Geometry placed by a transformation, which is not read.
    Transform,
    /// A direction without length, a size that is not above 0, or a length of nothing.
    Degenerate,
    /// A spline whose order, knots, points and weights do not fit together.
    Spline,
    /// It uses this shell, face or loop, which is another's.
    Shared(u32),
    /// It names no item of a body that is read, or is a body without faces.
    NoItems,
    /// A body or requirement that no part lists, in a document of several parts. The body is not
    /// read. The requirement is, where its features are on a body that is.
    Unowned,
    /// The document's references ask for more than [`Limits::work`](super::Limits::work) steps.
    Limit,
    /// The STEP reader, which builds the bodies, refuses it.
    Refused(Box<StepError>),
    /// The STEP reader drops a part of it.
    Dropped(Box<SkipReason>),
    /// The part of a body's stated tolerance beyond the largest the build uses, which keeps it
    /// from joining what does not belong together. The body is read all the same, unless
    /// another record of its number says why not.
    Accuracy {
        /// The greatest `tolerance` of its edges and vertices, mm.
        stated: f64,
        /// The accuracy it is built with, mm.
        applied: f64,
    },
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

/// An element that is not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct NotRead {
    /// Its number, or that of what holds it.
    pub id: Option<u32>,
    /// Its name.
    pub element: String,
    /// Why.
    pub why: Unread,
}

pub(super) type R<T> = Result<T, Unread>;
pub(super) type V3 = [f64; 3];

/// A document's elements and units.
pub(super) struct Document<'t, 'a> {
    pub by_id: BTreeMap<u32, At<'t, 'a>>,
    pub units: Units,
    /// What is not read so far, in the order it is met.
    pub skipped: Vec<NotRead>,
    work: Work,
}

impl<'t, 'a> Document<'t, 'a> {
    pub fn new(by_id: BTreeMap<u32, At<'t, 'a>>, units: Units, most: usize) -> Self {
        Self {
            by_id,
            units,
            skipped: Vec::new(),
            work: Work::new(most),
        }
    }

    /// Names `element`, of what `of` is, as not read.
    pub fn note(&mut self, of: At<'t, 'a>, element: &str, why: Unread) {
        self.skipped.push(NotRead {
            id: of.number(),
            element: element.to_owned(),
            why,
        });
    }

    /// The identifier `read` of `of`; one that cannot be read is named, and `of` goes without.
    pub fn uuid(&mut self, of: At<'t, 'a>, element: &str, read: R<Option<Uuid>>) -> Option<Uuid> {
        read.unwrap_or_else(|why| {
            self.note(of, element, why);
            None
        })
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
        scaled(e.text(), factor).ok_or(Unread::Number)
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
        triple(e, |t| scaled(t, factor))
    }

    /// The points `e` lists, mm.
    pub fn points(&mut self, e: At<'t, 'a>) -> R<Vec<V3>> {
        let factor = self
            .units
            .length(e.given("linearUnit"))
            .ok_or(Unread::Unit)?;
        let all = self.each(e, |t| scaled(t, factor))?;
        let (points, rest) = all.as_chunks::<3>();
        if !rest.is_empty() || points.is_empty() {
            return Err(Unread::Number);
        }
        Ok(points.to_vec())
    }

    /// The numbers `e` lists. What it holds counts, not what it says it holds.
    pub fn numbers(&mut self, e: At<'t, 'a>) -> R<Vec<f64>> {
        self.each(e, exact)
    }

    /// The two angles `e` lists, in radians, and the second less the first, which is taken as
    /// they are written: two that have most of their digits in common are not rounded first. The
    /// last is half a unit of the finest digit of either.
    pub fn sweep(&mut self, e: At<'t, 'a>) -> R<([f64; 2], Ivl, f64)> {
        let factor = self
            .units
            .angle(e.given("angularUnit"))
            .ok_or(Unread::Unit)?;
        self.spend(2)?;
        let mut all = e.text().split_ascii_whitespace();
        let (Some(a), Some(b), None) = (all.next(), all.next(), all.next()) else {
            return Err(Unread::Number);
        };
        let read = |t: &str| Some((scaled(t, factor)?, half_unit(t, factor)?));
        let ((from, i), (to, k)) = read(a).zip(read(b)).ok_or(Unread::Number)?;
        let span = difference(b, a, factor).map_or_else(|| known(to) - known(from), known);
        Ok(([from, to], span, i.min(k)))
    }

    /// Half a unit of the last digit of the finest of the lengths `e` lists, mm.
    pub fn half_unit(&self, e: At<'t, 'a>) -> R<f64> {
        let factor = self
            .units
            .length(e.given("linearUnit"))
            .ok_or(Unread::Unit)?;
        let mut finest = f64::INFINITY;
        for t in e.text().split_ascii_whitespace() {
            finest = finest.min(half_unit(t, factor).ok_or(Unread::Number)?);
        }
        Ok(finest)
    }

    fn each(&mut self, e: At<'t, 'a>, read: impl Fn(&str) -> Option<f64>) -> R<Vec<f64>> {
        let mut out = Vec::new();
        for t in e.text().split_ascii_whitespace() {
            out.push(read(t).ok_or(Unread::Number)?);
        }
        self.spend(out.len())?;
        Ok(out)
    }

    /// The numbers of the references `of/name` lists, empty where there is no such list.
    pub fn list(&mut self, of: At<'t, 'a>, name: &'static str) -> R<Vec<u32>> {
        let mut out = Vec::new();
        for r in may(of, name)?.into_iter().flat_map(At::children) {
            if r.name() != "Id" {
                return Err(Unread::kind_of(r));
            }
            out.push(reference(r)?);
        }
        self.spend(out.len())?;
        Ok(out)
    }
}

/// The number `r` holds of an element of this document.
pub(super) fn reference(r: At<'_, '_>) -> R<u32> {
    // Into another document, or into one place of an assembly.
    for other in ["xId", "asmPathId", "asmPathXId"] {
        if r.given(other).is_some() {
            return Err(Unread::Kind(other.to_owned()));
        }
    }
    id(r.text()).ok_or(Unread::Id)
}

pub(super) fn need<'t, 'a>(e: At<'t, 'a>, name: &'static str) -> R<At<'t, 'a>> {
    may(e, name)?.ok_or(Unread::Missing(name))
}

/// The child `name` of `e`, of which it may have one.
pub(super) fn may<'t, 'a>(e: At<'t, 'a>, name: &'static str) -> R<Option<At<'t, 'a>>> {
    e.only(name).map_err(|_| Unread::Repeated(name))
}

/// The identifier `e` holds.
pub(super) fn identifier(e: At<'_, '_>) -> R<Uuid> {
    Uuid::new(e.text()).map_err(|_| Unread::Uuid(e.text().chars().take(64).collect()))
}

/// The `xs:boolean` that `text` writes.
pub(super) fn boolean(text: &str) -> R<bool> {
    match text {
        "true" | "1" => Ok(true),
        "false" | "0" => Ok(false),
        other => Err(Unread::word(other)),
    }
}

/// Whether the attribute `name` (`xs:boolean`) of `e` is true; `default` where it is not given.
pub(super) fn flag(e: At<'_, '_>, name: &str, default: bool) -> R<bool> {
    e.given(name).map_or(Ok(default), boolean)
}

pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// How far each number of the unit vector along the direction `e` states may be from the one it was
/// rounded from, by the finest digit written.
pub(super) fn direction_digits(e: At<'_, '_>) -> R<f64> {
    // By `of_direction` no square here is lost.
    let (v, finest) = written_direction(e)?;
    let digits = finest / dot(v, v).sqrt();
    if digits.is_finite() {
        Ok(digits)
    } else {
        Err(Unread::Degenerate)
    }
}

fn written_direction(e: At<'_, '_>) -> R<(V3, f64)> {
    let mut from = e.text().split_ascii_whitespace();
    let (Some(x), Some(y), Some(z), None) = (from.next(), from.next(), from.next(), from.next())
    else {
        return Err(Unread::Number);
    };
    of_direction([x, y, z]).ok_or(Unread::Number)
}

fn triple(e: At<'_, '_>, read: impl Fn(&str) -> Option<f64>) -> R<V3> {
    let mut out = [0.0; 3];
    let mut from = e.text().split_ascii_whitespace();
    for x in &mut out {
        *x = from.next().and_then(&read).ok_or(Unread::Number)?;
    }
    if from.next().is_some() {
        return Err(Unread::Number);
    }
    Ok(out)
}

/// The direction `e` states, made a unit vector.
pub(super) fn direction(e: At<'_, '_>) -> R<V3> {
    unit(written_direction(e)?.0).ok_or(Unread::Degenerate)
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
