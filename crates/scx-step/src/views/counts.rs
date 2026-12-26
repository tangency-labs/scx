// Written for solidcorex. Apache-2.0.
//! What a file states of its views and annotations (RP 4.1 §10.2.1-2), and how that compares with
//! what was read. A part states how many annotations and views it has; the model of a view, how
//! many annotations it shows and of which kind; a view, its scale and where its camera maps
//! points to. [`stated`] reads the figures and [`check`] lists each that is not what
//! [`crate::callouts::read`] and [`views::read`](super::read) found. Nothing
//! here fails: a mismatch is a finding for the caller, and may be the file's own.

use std::collections::BTreeMap;

use scx_num::vector3d::Point3;
use scx_p21::exchange::{Exchange, Param};
use scx_p21::product::representation_params;

use super::{Camera, View, Views};
use crate::ReadOptions;
use crate::callouts::{self, Callout, Readers, Shows, refs};

/// The name every PMI validation property carries.
const PROPERTY: &str = "pmi validation property";
/// Most items the properties of one file have together, and most points its camera checks have.
const MAX_POINTS: usize = 1_000_000;

/// A count of annotations or views.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Count {
    /// `number of views` of a part.
    Views,
    /// `number of annotations`: of a part, wherever they are shown; of a model, those it shows.
    Annotations,
    /// `number of tolerance annotations` of a model.
    Tolerances,
    /// `number of dimension annotations` of a model.
    Dimensions,
    /// `number of datum annotations` of a model.
    Datums,
    /// `number of other annotations` of a model.
    Others,
}

const COUNTS: [(Count, &str); 6] = [
    (Count::Views, "number of views"),
    (Count::Annotations, "number of annotations"),
    (Count::Tolerances, "number of tolerance annotations"),
    (Count::Dimensions, "number of dimension annotations"),
    (Count::Datums, "number of datum annotations"),
    (Count::Others, "number of other annotations"),
];

impl Count {
    /// Its name in a file.
    #[must_use]
    pub fn name(self) -> &'static str {
        COUNTS.iter().find(|c| c.0 == self).map_or("", |c| c.1)
    }

    fn of(name: &str) -> Option<Self> {
        COUNTS.iter().find(|c| c.1 == name).map(|c| c.0)
    }
}

/// What a figure is stated of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum On {
    /// A part: its `PRODUCT_DEFINITION_SHAPE`.
    Part(u64),
    /// What a view shows: its `DRAUGHTING_MODEL`.
    Model(u64),
    /// A view: its `MODEL_GEOMETRIC_VIEW`.
    View(u64),
}

/// A figure a file states.
#[derive(Clone, Debug, PartialEq)]
pub enum Figure {
    /// How many.
    Count(Count, u64),
    /// `saved view scale` ([`Camera::scale`](super::Camera::scale)).
    Scale(f64),
    /// Points and where the view's camera maps them (§10.2.2.3), mm.
    Position {
        /// `saved view world coordinates`.
        world: Vec<Point3>,
        /// `saved view camera coordinates`, as many.
        camera: Vec<Point3>,
    },
}

/// A figure and what it is of.
#[derive(Clone, Debug, PartialEq)]
pub struct Stated {
    /// What it is stated of.
    pub on: On,
    /// The figure.
    pub figure: Figure,
}

/// Every figure the file's PMI validation properties state of parts, models and views, in file
/// order. A figure that is no number, or a pair of lists that does not match, is not read.
#[must_use]
pub fn stated(ex: &Exchange, opts: &ReadOptions) -> Vec<Stated> {
    let mut out = Vec::new();
    let mut readers = Readers::new(ex, opts);
    let (mut left, mut items) = (MAX_POINTS, MAX_POINTS);
    for (_, link) in ex.instances() {
        if link.name() != "PROPERTY_DEFINITION_REPRESENTATION" {
            continue;
        }
        let at = |k: usize| link.params().get(k).and_then(Param::as_ref_id);
        let (Some(property), Some(rep)) = (at(0), at(1)) else {
            continue;
        };
        let Some(on) = stated_of(ex, property) else {
            continue;
        };
        let p = ex
            .get(rep)
            .and_then(representation_params)
            .unwrap_or_default();
        // Many properties may name one representation.
        let listed = p.get(1).and_then(Param::as_list).map_or(0, <[_]>::len);
        let Some(less) = items.checked_sub(listed) else {
            continue;
        };
        items = less;
        let context = p.get(2).and_then(Param::as_ref_id);
        let (mut world, mut camera) = (None, None);
        for e in refs(p.get(1)).filter_map(|i| ex.get(i)) {
            let p = e.params();
            let name = p.first().and_then(Param::as_str).unwrap_or("");
            if e.name() == "COORDINATES_LIST" {
                let slot = match name {
                    "saved view world coordinates" => &mut world,
                    "saved view camera coordinates" => &mut camera,
                    _ => continue,
                };
                let mm = readers.lengths(context).map(|r| r.units().len);
                *slot = mm.ok().and_then(|mm| points(p.get(2), mm, &mut left));
                continue;
            }
            let Some(value) = p.get(1).and_then(callouts::measure) else {
                continue;
            };
            if name == "saved view scale" {
                out.push(Stated {
                    on,
                    figure: Figure::Scale(value),
                });
            } else if let Some(count) = Count::of(name)
                && value >= 0.0
                && value.fract() == 0.0
                && value <= f64::from(u32::MAX)
            {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                out.push(Stated {
                    on,
                    figure: Figure::Count(count, value as u64),
                });
            }
        }
        if let (Some(world), Some(camera)) = (world, camera)
            && world.len() == camera.len()
        {
            out.push(Stated {
                on,
                figure: Figure::Position { world, camera },
            });
        }
    }
    out
}

/// What the property definition `id` is of, if it is a PMI validation property of a part, a
/// model or a view.
fn stated_of(ex: &Exchange, id: u64) -> Option<On> {
    let p = ex.get(id)?.record("PROPERTY_DEFINITION")?;
    // Its name, or its description where the name is the figure's (NIST `stc_09`).
    let is = |k: usize| {
        let word = p.get(k).and_then(Param::as_str).unwrap_or("");
        word.trim().eq_ignore_ascii_case(PROPERTY)
    };
    if !is(0) && !is(1) {
        return None;
    }
    let of = p.get(2)?.as_ref_id()?;
    let e = ex.get(of)?;
    if e.has("PRODUCT_DEFINITION_SHAPE") {
        Some(On::Part(of))
    } else if e.has("DRAUGHTING_MODEL") {
        Some(On::Model(of))
    } else if e.has("MODEL_GEOMETRIC_VIEW") || e.has("DEFAULT_MODEL_GEOMETRIC_VIEW") {
        Some(On::View(of))
    } else {
        None
    }
}

fn points(list: Option<&Param>, mm: f64, left: &mut usize) -> Option<Vec<Point3>> {
    let list = list?.as_list()?;
    *left = left.checked_sub(list.len())?;
    list.iter()
        .map(|p| {
            let [x, y, z] = p.as_list()? else { return None };
            let p = Point3::new(x.as_f64()? * mm, y.as_f64()? * mm, z.as_f64()? * mm);
            p.is_finite().then_some(p)
        })
        .collect()
}

/// A figure that is not what was read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mismatch {
    /// A count.
    Count {
        /// What it is stated of.
        on: On,
        /// Which count.
        count: Count,
        /// What the file states.
        stated: u64,
        /// What was read; 0 of a model or part that has none.
        read: u64,
    },
    /// The scale of a view, more than a millionth of it off.
    Scale {
        /// What it is stated of.
        on: On,
        /// What the file states.
        stated: f64,
        /// The camera's, if it has one.
        read: Option<f64>,
    },
    /// The camera's mapping: more than a micrometre and a millionth of the points' distance from
    /// the origin off, by whichever of the ways files take it that is nearest: into the view
    /// reference system, or out of it with its origin at the eye or at the target.
    Position {
        /// What it is stated of.
        on: On,
        /// How far the worst point is from where the file states it, mm.
        off: f64,
    },
}

/// Each of the figures `stated` that is not what `drawn` and `views` have, all of one file. A
/// scale or position stated of a model is compared with its one view; one of a model with
/// several, or of a view that was not read, is not compared.
#[must_use]
pub fn check(stated: &[Stated], drawn: &callouts::Read, views: &Views) -> Vec<Mismatch> {
    let parts = by_part(drawn, views);
    let mut by_entity: BTreeMap<u64, &View> = BTreeMap::new();
    let mut by_model: BTreeMap<u64, Vec<&View>> = BTreeMap::new();
    for v in &views.views {
        if let Some(e) = v.entity {
            by_entity.insert(e, v);
        }
        by_model.entry(v.model).or_default().push(v);
    }
    let view = |on: On| match on {
        On::Part(_) => None,
        On::View(v) => by_entity.get(&v).copied(),
        On::Model(m) => match by_model.get(&m).map(Vec::as_slice) {
            Some([one]) => Some(*one),
            _ => None,
        },
    };
    let mut models: BTreeMap<u64, BTreeMap<Count, u64>> = BTreeMap::new();
    let mut out = Vec::new();
    for s in stated {
        let on = s.on;
        match &s.figure {
            Figure::Count(count, stated) => {
                let read = match on {
                    On::Part(p) => parts.get(&(p, *count)).copied().unwrap_or(0),
                    On::Model(_) | On::View(_) => {
                        let model = match on {
                            On::Model(m) => Some(m),
                            _ => view(on).map(|v| v.model),
                        };
                        let Some(model) = model.and_then(|m| views.model(m)) else {
                            continue;
                        };
                        *models
                            .entry(model.entity)
                            .or_insert_with(|| {
                                tally(model.callouts.iter().filter_map(|c| drawn.callout(*c)))
                            })
                            .get(count)
                            .unwrap_or(&0)
                    }
                };
                if read != *stated {
                    out.push(Mismatch::Count {
                        on,
                        count: *count,
                        stated: *stated,
                        read,
                    });
                }
            }
            Figure::Scale(stated) => {
                let Some(v) = view(on) else { continue };
                let read = v.at.scale();
                if read.is_none_or(|r| !r.is_finite() || (r - stated).abs() > 1e-6 * r.abs()) {
                    out.push(Mismatch::Scale {
                        on,
                        stated: *stated,
                        read,
                    });
                }
            }
            Figure::Position { world, camera } => {
                let Some(v) = view(on) else { continue };
                let far = |of: &[Point3]| {
                    let from = |p: &Point3| p.distance(Point3::ORIGIN);
                    of.iter().map(from).fold(0.0_f64, f64::max)
                };
                let far = far(world).max(far(camera));
                let off = mappings(&v.at)
                    .iter()
                    .map(|to| {
                        let pairs = world.iter().zip(camera);
                        pairs
                            .map(|(w, c)| to(*w).distance(*c))
                            .fold(0.0_f64, f64::max)
                    })
                    .fold(f64::INFINITY, f64::min);
                if off > 1e-3 + 1e-6 * far {
                    out.push(Mismatch::Position { on, off });
                }
            }
        }
    }
    out
}

/// A camera's mapping of a point.
type Mapping<'a> = Box<dyn Fn(Point3) -> Point3 + 'a>;

/// What files take the camera's mapping to be. The practice's text maps the model into the view
/// reference system (§10.2.2.3). The NIST files that state it map the other way, out of that
/// system: with its origin at the eye (`stc_06`), or moved along z to the target (`ctc_04`,
/// `ftc_07`, `stc_08`). Each fixes the camera's place and turn as well as the others.
fn mappings(c: &Camera) -> [Mapping<'_>; 3] {
    let forth = c.at.z().as_vec() * c.distance;
    [
        Box::new(|p| c.at.to_local(p)),
        Box::new(|p| c.at.to_world(p)),
        Box::new(move |p| c.at.to_world(p) + forth),
    ]
}

/// How many callouts of each kind, and in all.
fn tally<'a>(callouts: impl Iterator<Item = &'a Callout>) -> BTreeMap<Count, u64> {
    let mut out = BTreeMap::new();
    for c in callouts {
        let kind = match c.shows() {
            Shows::Tolerance => Count::Tolerances,
            Shows::Dimension => Count::Dimensions,
            Shows::Datum => Count::Datums,
            Shows::Other => Count::Others,
        };
        for count in [Count::Annotations, kind] {
            *out.entry(count).or_default() += 1;
        }
    }
    out
}

/// How many annotations the callouts of a part are, each given as its name and whether it has a
/// placeholder. AP242 edition 3 files give one annotation as a callout that is drawn and, of the
/// same name, one or more with its placeholder (NIST `stc_06` and `stc_07`): those are not
/// counted beside the first.
pub(crate) fn annotations<'a>(callouts: impl Iterator<Item = (&'a str, bool)>) -> u64 {
    // Of each name: the callouts that are drawn alone, and those with a placeholder.
    let mut of: BTreeMap<&str, [u64; 2]> = BTreeMap::new();
    // Those without a name are not known to be one another's.
    let mut unnamed = 0;
    for (name, placeholder) in callouts {
        if name.is_empty() {
            unnamed += 1;
            continue;
        }
        let [plain, placed] = of.entry(name).or_default();
        *(if placeholder { placed } else { plain }) += 1;
    }
    let named = of.into_values();
    let named = named.map(|[plain, placed]| if plain > 0 { plain } else { placed });
    unnamed + named.sum::<u64>()
}

/// The views and annotations of each part.
fn by_part(drawn: &callouts::Read, views: &Views) -> BTreeMap<(u64, Count), u64> {
    let mut out: BTreeMap<(u64, Count), u64> = BTreeMap::new();
    for v in &views.views {
        if let Some(part) = views.model(v.model).and_then(|m| m.shape) {
            *out.entry((part, Count::Views)).or_default() += 1;
        }
    }
    let mut of: BTreeMap<u64, Vec<(&str, bool)>> = BTreeMap::new();
    for c in &drawn.callouts {
        if let Some(part) = c.shape {
            let one = (c.name.as_str(), !c.placeholders.is_empty());
            of.entry(part).or_default().push(one);
        }
    }
    for (part, callouts) in of {
        let n = annotations(callouts.into_iter());
        out.insert((part, Count::Annotations), n);
    }
    out
}
