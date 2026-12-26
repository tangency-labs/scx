// Written for solidcorex. Apache-2.0.
//! What a file states of each annotation's lines and triangles (RP 4.1 §10.2.3.1-2): how many,
//! how long, how large and where their centre is, for a callout as a whole or for one of its
//! occurrences. [`stated`] reads the figures and [`check`] lists each that is not what
//! [`read`](super::read) found. Nothing here fails: a mismatch is a finding for the caller, and
//! may be the file's own (`ctc_05` leaves the filling of its leader ends out).

use std::collections::BTreeMap;

use scx_num::fmath::{powi, sin_cos};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;
use scx_p21::units::{UnitKind, unit_factor};

use super::reader::refs;
use super::{Drawing, Read, Readers, Stroke, measure};
use crate::ReadOptions;

/// The name every PMI validation property carries.
const PROPERTY: &str = "pmi validation property";
/// Most items the properties of one file have together, one shared by several once for each.
const MAX_FIGURES: usize = 1_000_000;
/// A figure may be this part of itself off: files write theirs, and the coordinates they are of,
/// with five digits or so.
const NEAR: f64 = 2e-5;
/// A centre may be this far off, mm, and [`NEAR`] of its distance from the origin.
const NEAR_CENTRE: f64 = 1e-3;

/// A figure of an annotation, lengths in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Figure {
    /// `polyline curve length`.
    PolylineLength(f64),
    /// `polyline centre point`: of the strokes, each weighed by its length.
    PolylineCentre(Point3),
    /// `number of segments` of a tessellated drawing's lines.
    Segments(u64),
    /// `tessellated curve length`.
    CurveLength(f64),
    /// `tessellated curve centre point`.
    CurveCentre(Point3),
    /// `number of facets`: of its triangles. Those with a corner twice, which a strip goes on
    /// through, are not read, and may be counted here.
    Facets(u64),
    /// `tessellated surface area`, mm².
    Area(f64),
    /// `tessellated surface centre point`: of the triangles, each weighed by its area.
    AreaCentre(Point3),
}

/// A figure and what it is stated of.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stated {
    /// The callout ([`Callout::entity`](super::Callout::entity)), or one of its occurrences
    /// ([`Drawing::entity`]).
    pub on: u64,
    /// The figure.
    pub figure: Figure,
}

/// A figure that is not what was read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mismatch {
    /// What it is stated of.
    pub on: u64,
    /// What the file states.
    pub stated: Figure,
    /// The same of what was read; none for the centre of nothing.
    pub read: Option<Figure>,
}

/// Every figure the file's PMI validation properties state of an annotation of `drawn`
/// ([`read`](super::read) of the same file), in file order. One that is no number, or in a unit
/// that does not read, is not here.
#[must_use]
pub fn stated(ex: &Exchange, opts: &ReadOptions, drawn: &Read) -> Vec<Stated> {
    let annotations = by_entity(drawn);
    let mut readers = Readers::new(ex, opts);
    let mut left = MAX_FIGURES;
    let mut out = Vec::new();
    for (_, link) in ex.instances() {
        if link.name() != "PROPERTY_DEFINITION_REPRESENTATION" {
            continue;
        }
        let at = |k: usize| link.params().get(k).and_then(Param::as_ref_id);
        let (Some(property), Some(rep)) = (at(0), at(1)) else {
            continue;
        };
        let on = stated_of(ex, property).filter(|on| annotations.contains_key(on));
        let (Some(on), Some(p)) = (on, ex.get(rep).and_then(representation_params)) else {
            continue;
        };
        // Many properties may name one representation.
        let listed = p.get(1).and_then(Param::as_list).map_or(0, <[_]>::len);
        let Some(less) = left.checked_sub(listed) else {
            continue;
        };
        left = less;
        let context = p.get(2).and_then(Param::as_ref_id);
        let figures = refs(p.get(1)).filter_map(|i| {
            let figure = figure(ex, i, readers.lengths(context).ok())?;
            Some(Stated { on, figure })
        });
        out.extend(figures);
    }
    out
}

/// The annotation the property definition `id` is of, if it is a PMI validation property: named
/// by a `CHARACTERIZED_ITEM_WITHIN_REPRESENTATION`, or by itself.
fn stated_of(ex: &Exchange, id: u64) -> Option<u64> {
    let p = ex.get(id)?.record("PROPERTY_DEFINITION")?;
    let is = |k: usize| {
        let word = p.get(k).and_then(Param::as_str).unwrap_or("");
        word.trim().eq_ignore_ascii_case(PROPERTY)
    };
    let of = p.get(2)?.as_ref_id().filter(|_| is(0) || is(1))?;
    let e = ex.get(of)?;
    match e.record("CHARACTERIZED_ITEM_WITHIN_REPRESENTATION") {
        Some(p) if e.is_complex() => p.first()?.as_ref_id(),
        Some(p) => p.get(2)?.as_ref_id(),
        None => Some(of),
    }
}

/// The figure the representation item `id` is, `p42` reading its representation.
fn figure(
    ex: &Exchange,
    id: u64,
    p42: Option<&scx_p21::part42::read::Reader<'_>>,
) -> Option<Figure> {
    let e = ex.get(id)?;
    let p = e.params();
    let name = p.first()?.as_str()?.trim();
    let centre = |of: fn(Point3) -> Figure| {
        let at = Point3::from_array(p42?.point(id).ok()?);
        at.is_finite().then(|| of(at))
    };
    let count = |of: fn(u64) -> Figure| {
        let n = p.get(1).and_then(measure)?;
        let whole = n >= 0.0 && n.fract() == 0.0 && n <= f64::from(u32::MAX);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        whole.then(|| of(n as u64))
    };
    let size = |of: fn(f64) -> Figure, power: i32| {
        let mm = match p.get(2).and_then(Param::as_ref_id) {
            Some(unit) => size_of(ex, unit, power)?,
            None => powi(p42?.units().len, power),
        };
        let v = p.get(1).and_then(measure)? * mm;
        v.is_finite().then(|| of(v))
    };
    match name {
        "polyline curve length" => size(Figure::PolylineLength, 1),
        "polyline centre point" => centre(Figure::PolylineCentre),
        "number of segments" => count(Figure::Segments),
        "tessellated curve length" => size(Figure::CurveLength, 1),
        "tessellated curve centre point" => centre(Figure::CurveCentre),
        "number of facets" => count(Figure::Facets),
        "tessellated surface area" => size(Figure::Area, 2),
        "tessellated surface centre point" => centre(Figure::AreaCentre),
        _ => None,
    }
}

/// The millimetres to `power` of the unit `id`: a length unit, or a `DERIVED_UNIT` of one.
fn size_of(ex: &Exchange, id: u64, power: i32) -> Option<f64> {
    let length = |id: u64| match unit_factor(ex, id)? {
        (UnitKind::Length, mm) => Some(mm),
        _ => None,
    };
    let e = ex.get(id)?;
    let Some(elements) = e.record("DERIVED_UNIT").and_then(|p| p.first()?.as_list()) else {
        return length(id).filter(|_| power == 1);
    };
    let [one] = elements else { return None };
    let p = ex.get(one.as_ref_id()?).map(Instance::params)?;
    let same = p.get(1)?.as_f64()? == f64::from(power);
    same.then_some(powi(length(p.first()?.as_ref_id()?)?, power))
}

/// The drawings of each callout and of each occurrence.
fn by_entity(drawn: &Read) -> BTreeMap<u64, &[Drawing]> {
    let mut out = BTreeMap::new();
    for c in &drawn.callouts {
        for d in &c.drawings {
            out.insert(d.entity, core::slice::from_ref(d));
        }
        // A group of occurrences goes by the first of them: it states that one's figures.
        out.entry(c.entity).or_insert(&c.drawings);
    }
    out
}

/// Each of the figures `stated` that is not what `drawn` has, both of one file: a length or an
/// area more than two parts in 100 000 off, a centre more than that part of its distance from
/// the origin and a micrometre, a count that is another.
#[must_use]
pub fn check(stated: &[Stated], drawn: &Read) -> Vec<Mismatch> {
    let annotations = by_entity(drawn);
    let mut known: BTreeMap<u64, Sums> = BTreeMap::new();
    let mut out = Vec::new();
    for s in stated {
        let Some(drawings) = annotations.get(&s.on) else {
            continue;
        };
        let sums = known.entry(s.on).or_insert_with(|| Sums::of(drawings));
        let read = sums.like(&s.figure);
        if !read.is_some_and(|r| near(&s.figure, &r)) {
            out.push(Mismatch {
                on: s.on,
                stated: s.figure,
                read,
            });
        }
    }
    out
}

fn near(a: &Figure, b: &Figure) -> bool {
    let size = |a: f64, b: f64| {
        let most = a.abs().max(b.abs());
        most.is_finite() && (a - b).abs() <= NEAR * most
    };
    let at =
        |a: Point3, b: Point3| a.distance(b) <= NEAR_CENTRE + NEAR * a.distance(Point3::ORIGIN);
    match (a, b) {
        (Figure::Segments(a), Figure::Segments(b)) | (Figure::Facets(a), Figure::Facets(b)) => {
            a == b
        }
        (Figure::PolylineLength(a), Figure::PolylineLength(b))
        | (Figure::CurveLength(a), Figure::CurveLength(b))
        | (Figure::Area(a), Figure::Area(b)) => size(*a, *b),
        (Figure::PolylineCentre(a), Figure::PolylineCentre(b))
        | (Figure::CurveCentre(a), Figure::CurveCentre(b))
        | (Figure::AreaCentre(a), Figure::AreaCentre(b)) => at(*a, *b),
        _ => false,
    }
}

/// The sums the figures of some drawings are made of.
#[derive(Default)]
struct Sums {
    segments: u64,
    length: f64,
    /// The middles of the strokes, each times its length.
    middles: Vec3,
    facets: u64,
    area: f64,
    /// The middles of the triangles, each times its area.
    balance: Vec3,
}

impl Sums {
    fn of(drawings: &[Drawing]) -> Self {
        let mut out = Self::default();
        for d in drawings {
            for s in d.paths.iter().flatten() {
                match s {
                    Stroke::Line(l) => {
                        for (a, b) in l.iter().zip(l.iter().skip(1)) {
                            let long = a.distance(*b);
                            out.segments += 1;
                            out.length += long;
                            out.middles += a.midpoint(*b).to_vec() * long;
                        }
                    }
                    Stroke::Arc(a) => {
                        // On the line from the centre to the arc's middle, at `r sin(h) / h` for
                        // the half angle `h`: the practice's formula.
                        let h = 0.5 * a.sweep;
                        let from = if h > 0.0 { sin_cos(h).0 / h } else { 1.0 };
                        let centre = a.at.origin();
                        let at = centre + (a.point(0.5) - centre) * from;
                        let long = a.radius * a.sweep;
                        out.segments += 1;
                        out.length += long;
                        out.middles += at.to_vec() * long;
                    }
                }
            }
            for [a, b, c] in d.triangles.corners() {
                let area = 0.5 * (b - a).cross(c - a).length();
                out.facets += 1;
                out.area += area;
                let sum = a.to_vec() + b.to_vec() + c.to_vec();
                out.balance += sum * (area / 3.0);
            }
        }
        out
    }

    /// The figure of these that `of` is one of.
    fn like(&self, of: &Figure) -> Option<Figure> {
        let mean = |sum: Vec3, by: f64| (by > 0.0).then(|| (sum * (1.0 / by)).to_point());
        Some(match of {
            Figure::PolylineLength(_) => Figure::PolylineLength(self.length),
            Figure::PolylineCentre(_) => Figure::PolylineCentre(mean(self.middles, self.length)?),
            Figure::Segments(_) => Figure::Segments(self.segments),
            Figure::CurveLength(_) => Figure::CurveLength(self.length),
            Figure::CurveCentre(_) => Figure::CurveCentre(mean(self.middles, self.length)?),
            Figure::Facets(_) => Figure::Facets(self.facets),
            Figure::Area(_) => Figure::Area(self.area),
            Figure::AreaCentre(_) => Figure::AreaCentre(mean(self.balance, self.area)?),
        })
    }
}
