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
use scx_p21::units::{UnitKind, unit_factor};

use super::{Drawing, Read, Readers, Stroke, measure};
use crate::ReadOptions;
use crate::pmi::property::{Checks, checks};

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
/// ([`read`](super::read) of the same file), in the order of the ids of the links that give the
/// properties their values, whatever `DATA` section each is in. One that is no number, or in a unit
/// that does not read, is not here. The properties of a file may list a million items together, or
/// as many as it has entities: one that would pass that is in [`Checks::left_out`].
#[must_use]
pub fn stated(ex: &Exchange, opts: &ReadOptions, drawn: &Read) -> Checks<Stated> {
    stated_by(ex, opts, drawn, name)
}

/// [`stated`], with `name` telling which of [`NAMES`] an item has. Many properties may name one
/// item, and its name can be as long as the file, so each item is asked for it once.
fn stated_by(
    ex: &Exchange,
    opts: &ReadOptions,
    drawn: &Read,
    mut name: impl FnMut(&Instance) -> Option<&'static str>,
) -> Checks<Stated> {
    let mut names: BTreeMap<u64, Option<&'static str>> = BTreeMap::new();
    let annotations = by_entity(drawn);
    let mut readers = Readers::new(ex, opts);
    let on = |id| stated_of(ex, id).filter(|on| annotations.contains_key(on));
    checks(ex, on, |given, out| {
        let on = given.on;
        let context = given.representation.get(2).and_then(Param::as_ref_id);
        let items = given.items.iter().filter_map(Param::as_ref_id);
        out.extend(items.filter_map(|i| {
            let e = ex.get(i)?;
            let name = (*names.entry(i).or_insert_with(|| name(e)))?;
            let figure = figure(ex, (i, e), name, readers.lengths(context).ok())?;
            Some(Stated { on, figure })
        }));
        true
    })
}

/// The annotation a PMI validation property of `#of` is of: named by a
/// `CHARACTERIZED_ITEM_WITHIN_REPRESENTATION`, or by itself.
fn stated_of(ex: &Exchange, of: u64) -> Option<u64> {
    let e = ex.get(of)?;
    match e.record("CHARACTERIZED_ITEM_WITHIN_REPRESENTATION") {
        Some(p) if e.is_complex() => p.first()?.as_ref_id(),
        Some(p) => p.get(2)?.as_ref_id(),
        None => Some(of),
    }
}

/// The names of the items that state a figure.
const NAMES: [&str; 8] = [
    "polyline curve length",
    "polyline centre point",
    "number of segments",
    "tessellated curve length",
    "tessellated curve centre point",
    "number of facets",
    "tessellated surface area",
    "tessellated surface centre point",
];

/// The one of [`NAMES`] the representation item `e` has, but for the spaces about it.
fn name(e: &Instance) -> Option<&'static str> {
    let name = e.params().first()?.as_str()?.trim();
    NAMES.into_iter().find(|n| *n == name)
}

/// The figure the representation item `id`, which is `e`, states by its name, `p42` reading its
/// representation.
fn figure(
    ex: &Exchange,
    (id, e): (u64, &Instance),
    name: &str,
    p42: Option<&scx_p21::part42::read::Reader<'_>>,
) -> Option<Figure> {
    let p = e.params();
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// Two links to one annotation, and one to each of two, where all have one representation: each
    /// of its items, a figure or not, is asked for its name once.
    #[test]
    fn an_item_many_links_name_is_asked_for_its_name_once() {
        for (of, on) in [([51, 51, 51], 1), ([51, 61, 51], 2)] {
            let mut text = String::from(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
                 FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('AP242'));\nENDSEC;\nDATA;\n\
                 #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
                 #2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
                 #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('','3D') );\n\
                 #21=CARTESIAN_POINT('',(0.,0.,0.));\n#25=CARTESIAN_POINT('',(0.,0.,7.));\n\
                 #50=DRAUGHTING_MODEL('m',(#51,#61),#5);\n#53=POLYLINE('',(#21,#25));\n\
                 #51=DRAUGHTING_CALLOUT('c',(#52));\n#52=ANNOTATION_CURVE_OCCURRENCE('',(),#53);\n\
                 #61=DRAUGHTING_CALLOUT('d',(#62));\n#62=ANNOTATION_CURVE_OCCURRENCE('',(),#53);\n\
                 #90=REPRESENTATION('',(#91,#92),#5);\n\
                 #91=INTEGER_REPRESENTATION_ITEM('  number of segments ',1);\n\
                 #92=INTEGER_REPRESENTATION_ITEM('  number of anything ',1);\n",
            );
            for (id, of) in (100..).step_by(2).zip(of) {
                write!(
                    text,
                    "#{id}=PROPERTY_DEFINITION('p','pmi validation property',#{of});\n\
                     #{}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#90);\n",
                    id + 1
                )
                .unwrap();
            }
            text += "ENDSEC;\nEND-ISO-10303-21;\n";
            let ex = scx_p21::parse(&text).unwrap().exchange;
            let opts = ReadOptions::default();
            let mut asked = 0;
            let drawn = crate::callouts::read(&ex, &opts);
            let read = stated_by(&ex, &opts, &drawn, |e| {
                asked += 1;
                name(e)
            });
            let figure = Figure::Segments(1);
            assert_eq!(read.stated, of.map(|on| Stated { on, figure }));
            let mut different: Vec<_> = read.stated.iter().map(|s| s.on).collect();
            different.sort_unstable();
            different.dedup();
            assert_eq!((different.len(), asked), (on, 2));
        }
    }
}
