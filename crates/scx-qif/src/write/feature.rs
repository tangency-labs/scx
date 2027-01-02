// Written for solidcorex. Apache-2.0.
//! What a requirement is about, as QIF's features: the shape and place of the faces, edges and
//! vertices it names, each with the numbers of those (`EntityInternalIds`).
//!
//! - A face is the feature of its surface: a plane with its normal out of the material, a
//!   cylinder, cone, sphere or torus, internal where the material is outside it (`INTERNAL`, a
//!   hole). One that does not go all the way round has its `Sweep`; below half a turn it is the
//!   schema's segment type (`CylindricalSegment...`). Any other surface is `OtherSurface`.
//! - An edge is a line or circle, or `OtherCurve`; a vertex is a point.
//! - Faces that go on in each other, such as the halves of a hole's cylinder, are one feature.
//!   Different items that a requirement takes together are a `Group` of their features.
//! - A feature is stated once and referred to by every requirement on the same items.

use core::cmp::Ordering;
use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_brep::{Entity, FaceId};
use scx_step::pmi::{Item, On};

use super::Omission;
use super::document::{decimal, list, vector};
use super::element::El;
use super::geometry::{Curve, Shape, Sweep, V3, along, cross, distance, dot, minus};
use super::model::{Ids, Model};
use crate::error::{QifError, RequirementCause, Unsaid};

/// What went wrong with one record.
#[derive(Debug)]
pub(super) enum Fault {
    /// It is left out, and the document goes on.
    Omitted(Omission),
    Document(QifError),
}

pub(super) type Made<T> = Result<T, Fault>;

impl From<Omission> for Fault {
    fn from(o: Omission) -> Self {
        Self::Omitted(o)
    }
}

impl From<RequirementCause> for Fault {
    fn from(c: RequirementCause) -> Self {
        Self::Omitted(Omission::Wrong(c))
    }
}

impl From<QifError> for Fault {
    fn from(e: QifError) -> Self {
        Self::Document(e)
    }
}

/// Two lengths nearer than this (mm) are the same place or size, two unit vectors nearer than
/// this the same direction.
const SAME: f64 = 1e-6;

/// What the few roundings of a difference, a product of two vectors and a sum can come to, for
/// each mm of what goes into them (under five halves of `EPSILON`). Places are compared by their
/// differences, never by sums in the part's coordinates: those round by where the part stands.
const ROUNDING: f64 = 8.0 * f64::EPSILON;

/// The shape and place of one item.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Form {
    Plane {
        at: V3,
        normal: V3,
    },
    Cylinder {
        round: Round,
        length: f64,
    },
    Cone {
        round: Round,
        /// From the axis to the side, radians; the axis points to the wide end.
        half_angle: f64,
        length: f64,
    },
    Sphere {
        round: Round,
        latitude: Option<[f64; 2]>,
    },
    Torus {
        round: Round,
        minor: f64,
        latitude: Option<[f64; 2]>,
    },
    Line {
        ends: [V3; 2],
    },
    Circle {
        centre: V3,
        normal: V3,
        diameter: f64,
    },
    Point(V3),
    OtherSurface,
    /// The plane of an arc of a circle or ellipse.
    OtherCurve {
        plane: Option<Flat>,
    },
}

/// The plane of a round curve: its centre, its normal, and how far from the centre it goes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Flat {
    at: V3,
    normal: V3,
    reach: f64,
}

impl Flat {
    /// How far `p` is from the plane at most.
    fn off(&self, p: V3) -> f64 {
        let d = minus(p, self.at);
        dot(d, self.normal).abs() + ROUNDING * distance(d, [0.0; 3])
    }

    /// Whether each curve is in the plane of the other as far as it goes, not at its centre alone.
    fn same(&self, o: &Self) -> bool {
        let lean = lean(self.normal, o.normal);
        self.off(o.at) + o.reach * lean < SAME && o.off(self.at) + self.reach * lean < SAME
    }

    /// The greatest first, and nothing of which was given first.
    fn order(&self, o: &Self) -> Ordering {
        let key = |f: &Self| [[-f.reach, 0.0, 0.0], f.at, f.normal];
        compare(key(self).as_flattened(), key(o).as_flattened())
    }
}

/// What the round surfaces share: where, how big, on which side the material is, and how far
/// round they go (`None`: all the way).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Round {
    at: V3,
    axis: V3,
    /// Where the turn starts.
    from: V3,
    diameter: f64,
    side: &'static str,
    turn: Option<[f64; 2]>,
}

impl Round {
    /// Whether `o` is as big, on the same side, and its axis runs the same way.
    fn alike(&self, o: &Self) -> bool {
        self.side == o.side
            && (self.diameter - o.diameter).abs() < SAME
            && along_same(self.axis, o.axis)
    }

    /// Whether `o` is alike and has the same centre, and a point `reach` from it stays where it
    /// is when one axis is taken for the other.
    fn same(&self, o: &Self, reach: f64) -> bool {
        self.alike(o) && distance(self.at, o.at) < SAME && reach * lean(self.axis, o.axis) < SAME
    }

    /// How far the axis of `o` is from this one at most, over the whole `length` of `o`: at its
    /// two ends, each from the difference of the two places and the step along `o`.
    fn off(&self, o: &Self, length: f64) -> f64 {
        let d = minus(o.at, self.at);
        let (start, step) = (cross(d, self.axis), cross(o.axis, self.axis));
        let rounding = ROUNDING * (distance(d, [0.0; 3]) + length.abs());
        let end = distance(along(start, step, length), [0.0; 3]);
        distance(start, [0.0; 3]).max(end) + rounding
    }

    /// Whether the axis of each runs along that of the other over the whole of both. That the
    /// directions agree is not enough: far away they lead to different places. Not where rounding
    /// leaves it open.
    fn coaxial(&self, length: f64, o: &Self, other: f64) -> bool {
        along_same(self.axis, o.axis) && self.off(o, other) < SAME && o.off(self, length) < SAME
    }

    /// A number that surfaces which are the same nearly share, and others seldom do: how far
    /// its axis passes from the origin along a direction no part is likely to have, and its size.
    fn mark(&self) -> f64 {
        let foot = along(self.at, self.axis, -dot(self.at, self.axis));
        dot(foot, [0.532_071, 0.311_437, 0.787_343]) + 0.618_034 * self.diameter
    }
}

/// Whether `pieces` of one round surface go all the way round between them: their turns are laid
/// over each other as angles about the first one's axis. Two bands over the same half do not.
fn all_round(pieces: &[&Round]) -> bool {
    let Some(first) = pieces.first() else {
        return false;
    };
    let (x, y) = (first.from, cross(first.axis, first.from));
    let mut turns = Vec::with_capacity(pieces.len());
    for p in pieces {
        let Some([a, b]) = p.turn else { return true };
        // The same way round as the first, whichever way its own axis runs.
        let forward = dot(p.axis, first.axis) > 0.0;
        let (s, c) = scx_num::fmath::sin_cos(if forward { a } else { b });
        let side = cross(p.axis, p.from);
        let start: V3 = [0, 1, 2].map(|i| {
            let of = |v: V3| v.get(i).copied().unwrap_or_default();
            c * of(p.from) + s * of(side)
        });
        let from = scx_num::fmath::atan2(dot(start, y), dot(start, x)).rem_euclid(TAU);
        let to = from + (b - a);
        turns.push([from, to.min(TAU)]);
        // What goes past the full circle is at its beginning.
        if to > TAU {
            turns.push([0.0, to - TAU]);
        }
    }
    turns.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut covered = 0.0;
    for [from, to] in turns {
        if from > covered + SAME {
            return false;
        }
        covered = covered.max(to);
    }
    covered >= TAU - SAME
}

impl Form {
    /// Whether two faces are pieces of one round feature: the same surface over the reach of
    /// both, whichever comes first.
    fn joins(&self, o: &Self) -> bool {
        match (self, o) {
            (
                Self::Cylinder {
                    round: a,
                    length: l,
                },
                Self::Cylinder {
                    round: b,
                    length: m,
                },
            ) => a.alike(b) && a.coaxial(*l, b, *m),
            (
                Self::Cone {
                    round: a,
                    half_angle: p,
                    length: l,
                },
                Self::Cone {
                    round: b,
                    half_angle: q,
                    length: m,
                },
            ) => {
                let reach = l.max(*m);
                let wider = |angle: f64| scx_num::fmath::tan(angle).abs() * reach;
                a.same(
                    b,
                    reach + 0.5 * a.diameter.max(b.diameter) + wider(p.max(*q)),
                ) && (p - q).abs() < SAME
                    && (wider(*p) - wider(*q)).abs() < SAME
                    && dot(a.axis, b.axis) > 0.0
            }
            (Self::Sphere { round: a, .. }, Self::Sphere { round: b, .. }) => {
                a.same(b, 0.5 * a.diameter.max(b.diameter))
            }
            (
                Self::Torus {
                    round: a, minor: p, ..
                },
                Self::Torus {
                    round: b, minor: q, ..
                },
            ) => a.same(b, 0.5 * (a.diameter.max(b.diameter) + p.max(*q))) && (p - q).abs() < SAME,
            _ => false,
        }
    }

    /// Whether it is a piece of a sphere or torus that no latitude ends.
    const fn is_uncut(&self) -> bool {
        matches!(
            self,
            Self::Sphere { latitude: None, .. } | Self::Torus { latitude: None, .. }
        )
    }

    /// Whether it is of circular cross section, with a centre or axis for its place.
    pub const fn is_round(&self) -> bool {
        matches!(
            self,
            Self::Cylinder { .. }
                | Self::Cone { .. }
                | Self::Sphere { .. }
                | Self::Torus { .. }
                | Self::Circle { .. }
        )
    }

    fn round(&self) -> Option<&Round> {
        match self {
            Self::Cylinder { round, .. }
            | Self::Cone { round, .. }
            | Self::Sphere { round, .. }
            | Self::Torus { round, .. } => Some(round),
            _ => None,
        }
    }

    /// Which of two round forms a feature is stated by: the longest, and then by the numbers of
    /// its place and size, so that it does not hang on how the faces are numbered.
    fn order(&self, o: &Self) -> Ordering {
        let key = |f: &Self| {
            let (length, other) = match f {
                Self::Cylinder { length, .. } => (*length, 0.0),
                Self::Cone {
                    length, half_angle, ..
                } => (*length, *half_angle),
                Self::Torus { minor, .. } => (0.0, *minor),
                _ => (0.0, 0.0),
            };
            f.round().map(|r| {
                let [from, to] = r.turn.unwrap_or([0.0, TAU]);
                [
                    [-length, r.diameter, other],
                    r.at,
                    r.axis,
                    r.from,
                    [from, to, 0.0],
                ]
            })
        };
        match (key(self), key(o)) {
            (Some(a), Some(b)) => compare(a.as_flattened(), b.as_flattened()),
            (a, b) => a.is_some().cmp(&b.is_some()),
        }
    }

    /// The form of `pieces` that join: the first one's, all the way round where together they
    /// cover that; `None` for pieces that leave a gap no one sweep states.
    fn joined(pieces: &[Self]) -> Option<Self> {
        let first = *pieces.first()?;
        if pieces.len() == 1 {
            return Some(first);
        }
        let rounds: Vec<&Round> = pieces.iter().filter_map(Self::round).collect();
        let whole = all_round(&rounds);
        let mut out = first;
        match &mut out {
            Self::Cylinder { round, length } if whole => {
                // The pieces may lie one above the other: the length is theirs together.
                let (at, axis) = (round.at, round.axis);
                let mut span = [0.0, *length];
                for p in pieces {
                    if let Self::Cylinder { round: r, length } = p {
                        let from = dot(minus(r.at, at), axis);
                        let to = from + length * dot(r.axis, axis);
                        span = [span[0].min(from).min(to), span[1].max(from).max(to)];
                    }
                }
                round.at = along(at, axis, span[0]);
                *length = span[1] - span[0];
                round.turn = None;
                Some(out)
            }
            // From pole to pole, or round the whole tube, in every piece.
            Self::Sphere { round, .. } | Self::Torus { round, .. }
                if whole && pieces.iter().all(Self::is_uncut) =>
            {
                round.turn = None;
                Some(out)
            }
            Self::Cone { round, length, .. } if whole => {
                for p in pieces {
                    if let Self::Cone { length: l, .. } = p {
                        *length = length.max(*l);
                    }
                }
                round.turn = None;
                Some(out)
            }
            _ => None,
        }
    }
}

/// The features of a document, each stated once.
pub(super) struct Features<'m> {
    model: &'m Model,
    /// The numbers of what each item was written as: two for a face between two solids.
    numbers: BTreeMap<(usize, Entity), Vec<u32>>,
    faces: BTreeMap<u32, usize>,
    edges: BTreeMap<u32, usize>,
    vertices: BTreeMap<u32, usize>,
    surfaces: BTreeMap<u32, usize>,
    curves: BTreeMap<u32, usize>,
    points: BTreeMap<u32, usize>,
    /// The feature of each set of items, by the items in order.
    known: BTreeMap<Vec<On>, u32>,
    pub definitions: Vec<El>,
    pub nominals: Vec<El>,
    /// The number of each nominal.
    pub ids: Vec<u32>,
}

fn index<T>(of: &[T], id: impl Fn(&T) -> u32) -> BTreeMap<u32, usize> {
    of.iter().enumerate().map(|(k, t)| (id(t), k)).collect()
}

impl<'m> Features<'m> {
    pub fn new(model: &'m Model) -> Self {
        let mut numbers: BTreeMap<_, Vec<u32>> = BTreeMap::new();
        for e in &model.entities {
            numbers.entry((e.body, e.entity)).or_default().push(e.id);
        }
        Self {
            model,
            numbers,
            faces: index(&model.faces, |f| f.id),
            edges: index(&model.edges, |e| e.id),
            vertices: index(&model.vertices, |v| v.id),
            surfaces: index(&model.surfaces, |s| s.0),
            curves: index(&model.curves, |c| c.0),
            points: index(&model.points, |p| p.0),
            known: BTreeMap::new(),
            definitions: Vec::new(),
            nominals: Vec::new(),
            ids: Vec::new(),
        }
    }

    /// The numbers `on` was written under, at least one.
    pub fn written(&self, on: &On) -> Made<&[u32]> {
        let entity = match &on.item {
            Item::Face(f) | Item::Centre(f) => Entity::Face(*f),
            Item::Edge(e) => Entity::Edge(*e),
            Item::Vertex(v) => Entity::Vertex(*v),
            Item::CentreOf(_) => return Err(Omission::Unsaid(Unsaid::CentreOfFaces).into()),
            Item::Construction(_) | Item::Curves(_) | Item::Curve { .. } => {
                return Err(Omission::Unsaid(Unsaid::PartGeometry).into());
            }
        };
        self.numbers
            .get(&(on.body, entity))
            .map(Vec::as_slice)
            .ok_or_else(|| RequirementCause::NotWritten { on: on.clone() }.into())
    }

    /// The shape and place of `on`.
    pub fn form(&self, on: &On) -> Made<Form> {
        let missing = || Fault::from(RequirementCause::NotWritten { on: on.clone() });
        let written = self.written(on)?;
        let id = *written.first().ok_or_else(missing)?;
        let m = self.model;
        match on.item {
            // Of several faces there is none written.
            Item::Face(_) | Item::Centre(_) | Item::CentreOf(_) => {
                let f = self
                    .faces
                    .get(&id)
                    .and_then(|k| m.faces.get(*k))
                    .ok_or_else(missing)?;
                let s = self
                    .surfaces
                    .get(&f.what.surface)
                    .and_then(|k| m.surfaces.get(*k))
                    .ok_or_else(missing)?;
                // Material on both sides, in two solids, is on neither.
                let one_sided = f.what.solid && written.len() == 1;
                let form = face_form(&s.1, f.what.turned, one_sided, f.what.sweep);
                if matches!(on.item, Item::Centre(_)) && !matches!(form, Form::Cylinder { .. }) {
                    return Err(RequirementCause::NotACylinder { on: on.clone() }.into());
                }
                Ok(form)
            }
            Item::Edge(_) => {
                let c = self
                    .edges
                    .get(&id)
                    .and_then(|k| m.edges.get(*k))
                    .and_then(|e| self.curves.get(&e.what.curve))
                    .and_then(|k| m.curves.get(*k))
                    .ok_or_else(missing)?;
                Ok(match &c.1 {
                    Curve::Segment { ends } => Form::Line { ends: *ends },
                    Curve::Arc {
                        radius,
                        frame,
                        domain: [a, b],
                    } if b - a > TAU - SAME => Form::Circle {
                        centre: frame.origin,
                        normal: frame.z,
                        diameter: 2.0 * radius,
                    },
                    Curve::Arc {
                        radius: reach,
                        frame,
                        ..
                    }
                    | Curve::Ellipse {
                        semi: [reach, _],
                        frame,
                        ..
                    } => Form::OtherCurve {
                        plane: Some(Flat {
                            at: frame.origin,
                            normal: frame.z,
                            reach: *reach,
                        }),
                    },
                    Curve::Nurbs { .. } => Form::OtherCurve { plane: None },
                })
            }
            Item::Vertex(_) => {
                let p = self
                    .vertices
                    .get(&id)
                    .and_then(|k| m.vertices.get(*k))
                    .and_then(|v| self.points.get(&v.what.point))
                    .and_then(|k| m.points.get(*k))
                    .ok_or_else(missing)?;
                Ok(Form::Point(p.1))
            }
            // None is written under a number.
            Item::Construction(_) | Item::Curves(_) | Item::Curve { .. } => Err(missing()),
        }
    }

    /// The ends `items` of a distance with the one centre of several faces as the centre of each,
    /// where these are one whole cylinder: they are one feature then, whose place is that axis.
    pub fn centres(&self, items: &[On]) -> Made<Vec<On>> {
        let mut out = Vec::with_capacity(items.len());
        for on in items {
            let Item::CentreOf(faces) = &on.item else {
                out.push(on.clone());
                continue;
            };
            let each = |item: fn(FaceId) -> Item| {
                let of = |f: &FaceId| On {
                    body: on.body,
                    item: item(*f),
                };
                faces.iter().map(of).collect::<Vec<_>>()
            };
            let walls = each(Item::Face);
            let forms = walls.iter().map(|f| self.form(f));
            let forms = forms.collect::<Made<Vec<_>>>()?;
            let round = forms.iter().all(|f| matches!(f, Form::Cylinder { .. }));
            if !round || pieces(&forms).len() != 1 || Form::joined(&forms).is_none() {
                return Err(Omission::Unsaid(Unsaid::CentreOfFaces).into());
            }
            out.extend(each(Item::Centre));
        }
        Ok(out)
    }

    /// The feature of `items` taken together.
    pub fn one(&mut self, ids: &mut Ids, items: &[On]) -> Made<u32> {
        let each = self.each(ids, items)?;
        if let [one] = each.as_slice() {
            return Ok(*one);
        }
        let key = key(items);
        if let Some(id) = self.known.get(&key) {
            return Ok(*id);
        }
        let definition = El::new("GroupFeatureDefinition");
        let group = El::ids("FeatureNominalIds", &each);
        self.state(ids, key, definition, "GroupFeatureNominal", |n| {
            n.maybe(group)
        })
    }

    /// The features of `items`, in the order of their first items: one for each item, or for
    /// items that join.
    pub fn each(&mut self, ids: &mut Ids, items: &[On]) -> Made<Vec<u32>> {
        // As given: the key of a cylinder's axis is the cylinder.
        for on in items {
            self.form(on)?;
        }
        let all = key(items);
        let forms: Vec<Form> = all.iter().map(|on| self.form(on)).collect::<Made<_>>()?;
        if all.is_empty() {
            return Err(RequirementCause::NoItems.into());
        }
        let mut out = Vec::new();
        for mut part in pieces(&forms) {
            let of: Vec<Form> = part.iter().filter_map(|k| forms.get(*k).copied()).collect();
            let joined = Form::joined(&of);
            part.sort_unstable();
            let on = part.iter().filter_map(|k| all.get(*k).cloned());
            if let Some(form) = joined {
                out.push(self.feature(ids, on.collect(), &form)?);
                continue;
            }
            for (on, form) in on.zip(part.iter().filter_map(|k| forms.get(*k))) {
                out.push(self.feature(ids, vec![on], form)?);
            }
        }
        Ok(out)
    }

    fn feature(&mut self, ids: &mut Ids, on: Vec<On>, form: &Form) -> Made<u32> {
        if let Some(id) = self.known.get(&on) {
            return Ok(*id);
        }
        let mut entities = Vec::new();
        for o in &on {
            entities.extend_from_slice(self.written(o)?);
        }
        let (name, size, place) = states(form);
        let entities = El::ids("EntityInternalIds", &entities);
        self.state(
            ids,
            on,
            El::new(format!("{name}FeatureDefinition")).all(size),
            &format!("{name}FeatureNominal"),
            |n| n.maybe(entities).all(place),
        )
    }

    fn state(
        &mut self,
        ids: &mut Ids,
        key: Vec<On>,
        definition: El,
        nominal: &str,
        rest: impl FnOnce(El) -> El,
    ) -> Made<u32> {
        let (d, n) = (ids.next()?, ids.next()?);
        self.definitions.push(definition.id(d));
        let e = El::new(nominal)
            .id(n)
            .child(El::number("FeatureDefinitionId", d));
        self.nominals.push(rest(e));
        self.ids.push(n);
        self.known.insert(key, n);
        Ok(n)
    }
}

/// The places in `forms` of those that are pieces of one feature, that which states it first
/// ([`Form::order`]); the features by the first place in each. Every piece joins the one that
/// states the feature, so in a row of pieces that each lean a little from the last, those that
/// are off it are features of their own.
fn pieces(forms: &[Form]) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    // The first piece of each, by one number that is nearly the same for all that join: only
    // those near in it are compared, so many holes do not cost their square.
    let mut near: BTreeMap<(i64, usize), &Form> = BTreeMap::new();
    let cell = forms.iter().filter_map(Form::round).fold(SAME, |most, r| {
        // Two axes that count as one may lean by 1.5 `SAME`, and so be apart as much for each mm
        // they are away.
        most.max(8.0 * SAME * (1.0 + distance(r.at, [0.0; 3]) + r.diameter))
    });
    let mut order: Vec<(usize, &Form)> = forms.iter().enumerate().collect();
    order.sort_by(|a, b| a.1.order(b.1));
    for (k, form) in order {
        let Some(round) = form.round() else {
            out.push(vec![k]);
            continue;
        };
        // Past the range of `i64` all are in one cell, and compared.
        #[allow(clippy::cast_possible_truncation)]
        let at = (round.mark() / cell).floor() as i64;
        let first = near
            .range((at.saturating_sub(1), 0)..=(at.saturating_add(1), usize::MAX))
            .filter(|(_, f)| f.joins(form))
            .map(|((_, part), _)| *part)
            .min();
        if let Some(part) = first.and_then(|p| out.get_mut(p)) {
            part.push(k);
        } else {
            near.insert((at, out.len()), form);
            out.push(vec![k]);
        }
    }
    out.sort_by_key(|p| p.iter().min().copied());
    out
}

/// `items` in order, each once, a cylinder's axis as the cylinder: a feature's place is its axis.
fn key(items: &[On]) -> Vec<On> {
    let mut all: Vec<On> = items
        .iter()
        .map(|on| On {
            body: on.body,
            item: match &on.item {
                Item::Centre(f) => Item::Face(*f),
                item => item.clone(),
            },
        })
        .collect();
    all.sort_unstable();
    all.dedup();
    all
}

/// `turned` as the model has it: the material is on the side the surface's own normal points
/// to. A sheet has no material.
fn face_form(s: &Shape, turned: bool, solid: bool, sweep: Option<Sweep>) -> Form {
    // How far round it goes is not known, and to say nothing says all the way.
    let sweep = match (sweep, s) {
        (Some(sweep), _) => sweep,
        (None, Shape::Plane { .. } | Shape::Nurbs { .. }) => Sweep::default(),
        (None, _) => return Form::OtherSurface,
    };
    let side = match (solid, turned) {
        (false, _) => "NOT_APPLICABLE",
        (true, true) => "INTERNAL",
        (true, false) => "EXTERNAL",
    };
    let round = |f: &super::geometry::Axes, diameter: f64| Round {
        at: f.origin,
        axis: f.z,
        from: f.x,
        diameter,
        side,
        turn: sweep.longitude,
    };
    match s {
        Shape::Plane { frame, .. } => Form::Plane {
            at: frame.origin,
            normal: if turned {
                frame.z.map(|x| 0.0 - x)
            } else {
                frame.z
            },
        },
        Shape::Cylinder {
            frame,
            diameter,
            length,
        } => Form::Cylinder {
            round: round(frame, *diameter),
            length: *length,
        },
        Shape::Cone {
            frame,
            diameters: [bottom, top],
            length,
        } => Form::Cone {
            round: round(frame, *bottom),
            half_angle: scx_num::fmath::atan2((top - bottom) / 2.0, *length),
            length: *length,
        },
        Shape::Sphere { frame, diameter } => Form::Sphere {
            round: round(frame, *diameter),
            latitude: sweep.latitude,
        },
        Shape::Torus {
            frame,
            major,
            minor,
        } => Form::Torus {
            round: round(frame, *major),
            minor: *minor,
            latitude: sweep.latitude,
        },
        Shape::Nurbs { .. } => Form::OtherSurface,
    }
}

/// The schema's name of a form (before `FeatureDefinition` and `FeatureNominal`), what its
/// definition says and what its nominal says after the entities.
fn states(form: &Form) -> (&'static str, Vec<El>, Vec<El>) {
    let way = |name: &str, v: V3| El::leaf(name, vector(v));
    let axis = |r: &Round| {
        El::new("Axis")
            .child(El::point("AxisPoint", r.at))
            .child(way("Direction", r.axis))
    };
    let sweep = |r: &Round| {
        r.turn.map(|t| {
            El::new("Sweep")
                .child(way("DirBeg", r.from))
                .child(El::leaf("DomainAngle", list(&t)))
        })
    };
    let globe = |r: &Round, latitude: Option<[f64; 2]>, all: [f64; 2]| {
        (r.turn.is_some() || latitude.is_some()).then(|| {
            El::new("LatitudeLongitudeSweep")
                .child(way("DirMeridianPrime", r.from))
                .child(El::leaf("DomainLatitude", list(&latitude.unwrap_or(all))))
                .child(El::leaf(
                    "DomainLongitude",
                    list(&r.turn.unwrap_or([0.0, TAU])),
                ))
        })
    };
    let side = |r: &Round| El::leaf("InternalExternal", r.side);
    let part = |r: &Round| r.turn.is_some_and(|[a, b]| b - a < PI);
    match form {
        Form::Plane { at, normal } => (
            "Plane",
            Vec::new(),
            vec![El::point("Location", *at), way("Normal", *normal)],
        ),
        Form::Cylinder { round, length: l } => (
            if part(round) {
                "CylindricalSegment"
            } else {
                "Cylinder"
            },
            vec![
                side(round),
                El::length("Diameter", round.diameter),
                El::length("Length", *l),
            ],
            [Some(axis(round)), sweep(round)]
                .into_iter()
                .flatten()
                .collect(),
        ),
        Form::Cone {
            round,
            half_angle,
            length: l,
        } => (
            if part(round) {
                "ConicalSegment"
            } else {
                "Cone"
            },
            vec![
                side(round),
                El::length("Diameter", round.diameter),
                El::leaf("HalfAngle", decimal(*half_angle)),
                El::length("LargeEndDistance", *l),
                El::length("SmallEndDistance", 0.0),
            ],
            [Some(axis(round)), sweep(round)]
                .into_iter()
                .flatten()
                .collect(),
        ),
        Form::Sphere { round, latitude } => {
            let whole = [-PI / 2.0, PI / 2.0];
            let globe =
                globe(round, *latitude, whole).map(|g| g.child(way("DirNorthPole", round.axis)));
            (
                if part(round) || globe.is_some() && latitude.is_some() {
                    "SphericalSegment"
                } else {
                    "Sphere"
                },
                vec![side(round), El::length("Diameter", round.diameter)],
                [Some(El::point("Location", round.at)), globe]
                    .into_iter()
                    .flatten()
                    .collect(),
            )
        }
        Form::Torus {
            round,
            minor,
            latitude,
        } => {
            let globe = globe(round, *latitude, [-PI, PI]);
            (
                if globe.is_some() {
                    "ToroidalSegment"
                } else {
                    "Torus"
                },
                vec![
                    side(round),
                    El::length("MinorDiameter", *minor),
                    El::length("MajorDiameter", round.diameter),
                ],
                [
                    Some(El::point("Location", round.at)),
                    Some(way("AxisVector", round.axis)),
                    globe,
                ]
                .into_iter()
                .flatten()
                .collect(),
            )
        }
        Form::Line { ends: [a, b] } => {
            let d = minus(*b, *a);
            let l = distance(*a, *b);
            (
                "Line",
                Vec::new(),
                vec![
                    El::point("Location", *a),
                    way("Direction", d.map(|x| x / l)),
                    El::length("Length", l),
                ],
            )
        }
        Form::Circle {
            centre,
            normal,
            diameter,
        } => (
            "Circle",
            vec![
                El::leaf("InternalExternal", "NOT_APPLICABLE"),
                El::length("Diameter", *diameter),
            ],
            vec![El::point("Location", *centre), way("Normal", *normal)],
        ),
        Form::Point(p) => ("Point", Vec::new(), vec![El::point("Location", *p)]),
        Form::OtherSurface => ("OtherSurface", Vec::new(), Vec::new()),
        Form::OtherCurve { .. } => ("OtherCurve", Vec::new(), Vec::new()),
    }
}

/// The normal of the one plane the curves `forms` lie in: that of a circle or arc among them, with
/// every other one in it. `None` where none says it, or they lie in several.
pub(super) fn plane_of(forms: &[Form]) -> Option<V3> {
    let plane = |f: &Form| match f {
        Form::Circle {
            centre,
            normal,
            diameter,
        } => Some(Flat {
            at: *centre,
            normal: *normal,
            reach: 0.5 * diameter,
        }),
        Form::OtherCurve { plane } => *plane,
        _ => None,
    };
    let first = forms.iter().filter_map(plane).min_by(Flat::order)?;
    let fits = |f: &Form| match f {
        Form::Line { ends } => ends.iter().all(|p| first.off(*p) < SAME),
        f => plane(f).is_some_and(|p| first.same(&p)),
    };
    forms.iter().all(fits).then_some(first.normal)
}

/// The sine of the angle between the lines two unit vectors run along: how far apart they get for
/// each mm at most.
fn lean(a: V3, b: V3) -> f64 {
    distance(cross(a, b), [0.0; 3]) + ROUNDING
}

/// The order of two lists of numbers, by the first that differs.
fn compare(a: &[f64], b: &[f64]) -> Ordering {
    let each = a.iter().zip(b).map(|(x, y)| x.total_cmp(y));
    each.fold(Ordering::Equal, Ordering::then)
}

/// Whether two unit vectors run along one line.
fn along_same(a: V3, b: V3) -> bool {
    dot(a, b).abs() > 1.0 - SAME * SAME
}

/// The one direction a distance between the features `from` and `to` runs along, whichever of
/// their items come first: the normal of planes at one or both ends that are all parallel, with
/// every axis and line square to it; or square to parallel axes, one at each end. `None` where
/// they do not say one.
pub(super) fn direction(from: &[Form], to: &[Form]) -> Option<V3> {
    let both = || from.iter().chain(to);
    let normal = both().find_map(|f| match f {
        Form::Plane { normal, .. } => Some(*normal),
        _ => None,
    });
    if let Some(n) = normal {
        let square = |v: V3| dot(v, n).abs() < SAME;
        let fits = both().all(|f| match f {
            Form::Plane { normal, .. } => along_same(*normal, n),
            Form::Cylinder { round, .. } | Form::Cone { round, .. } => square(round.axis),
            Form::Line { ends: [a, b] } => square(minus(*b, *a).map(|x| x / distance(*a, *b))),
            _ => true,
        });
        return fits.then_some(n);
    }
    let round = |f: &Form| match f {
        Form::Cylinder { round, length } => Some((*round, *length)),
        _ => None,
    };
    // The axis all of one end lie on.
    let axis = |of: &[Form]| -> Option<Round> {
        let (first, length) = round(of.iter().min_by(|a, b| a.order(b))?)?;
        of.iter()
            .all(|f| round(f).is_some_and(|(r, l)| first.coaxial(length, &r, l)))
            .then_some(first)
    };
    let (a, b) = (axis(from)?, axis(to)?);
    // As far apart at one end of all of them as at the other.
    let ends = both().filter_map(round).flat_map(|(r, l)| {
        let from = dot(minus(r.at, a.at), a.axis);
        [from, from + l * dot(r.axis, a.axis)]
    });
    let [low, high] = ends.fold([0.0_f64; 2], |[low, high], h| [low.min(h), high.max(h)]);
    if !along_same(a.axis, b.axis) || (high - low) * lean(a.axis, b.axis) >= SAME {
        return None;
    }
    let d = minus(b.at, a.at);
    let square = along(d, a.axis, -dot(d, a.axis));
    let l = distance(square, [0.0; 3]);
    (l > SAME).then(|| square.map(|x| x / l))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;

    fn wall(at: V3, up: f64, length: f64, turn: Option<[f64; 2]>) -> Form {
        Form::Cylinder {
            round: Round {
                at,
                axis: [0.0, 0.0, up],
                from: [1.0, 0.0, 0.0],
                diameter: 6.0,
                side: "INTERNAL",
                turn,
            },
            length,
        }
    }

    /// Two half walls are the whole one, whichever way their axes run; one half and a quarter
    /// leave a gap and stay apart.
    #[test]
    fn halves_are_one_wall_and_pieces_with_a_gap_are_not() {
        let a = wall([1.0, 2.0, 0.0], 1.0, 10.0, Some([0.0, PI]));
        let b = wall([1.0, 2.0, 12.0], -1.0, 10.0, Some([0.0, PI]));
        assert!(a.joins(&b) && b.joins(&a));
        let Some(Form::Cylinder { round, length }) = Form::joined(&[a, b]) else {
            panic!("not joined")
        };
        assert_eq!(round.turn, None);
        assert_eq!((round.at, length), ([1.0, 2.0, 0.0], 12.0));
        // The first piece need not be the one the wall starts with.
        let below = wall([1.0, 2.0, -5.0], 1.0, 4.0, Some([PI, 2.0 * PI]));
        let Some(Form::Cylinder { round, length }) = Form::joined(&[a, below]) else {
            panic!("not joined")
        };
        assert_eq!((round.at, length), ([1.0, 2.0, -5.0], 15.0));
        let quarter = wall([1.0, 2.0, 0.0], 1.0, 10.0, Some([PI, 1.5 * PI]));
        assert_eq!(Form::joined(&[a, quarter]), None);
        // Two bands over the same half, and one that says it from another start.
        let band = wall([1.0, 2.0, 11.0], 1.0, 4.0, Some([0.0, PI]));
        assert_eq!(Form::joined(&[a, band]), None);
        let same = wall([1.0, 2.0, 11.0], -1.0, 4.0, Some([-PI, 0.0]));
        assert_eq!(Form::joined(&[a, same]), None);
        // Two thirds twice are all of it, with a third in both.
        let [p, q] = [0.0, 1.5].map(|t| wall([1.0, 2.0, 0.0], 1.0, 4.0, Some([t, t + 4.8])));
        assert!(Form::joined(&[p, q]).is_some());
    }

    /// A turn that goes on past the full circle covers its beginning.
    #[test]
    fn a_turn_past_the_full_circle_covers_its_beginning() {
        let bands = |turns: &[[f64; 2]]| {
            let all: Vec<Form> = turns
                .iter()
                .map(|t| wall([1.0, 2.0, 0.0], 1.0, 4.0, Some(*t)))
                .collect();
            Form::joined(&all).is_some()
        };
        assert!(bands(&[[0.1, 0.2], [0.5, 3.5], [3.5, 6.8]]));
        assert!(bands(&[[3.5, 6.8], [0.1, 0.2], [0.5, 3.5]]));
        // The same without what closes it: 6.5 is 0.217 past the circle.
        assert!(!bands(&[[0.1, 0.2], [0.5, 3.5], [3.5, 6.5]]));
        assert!(!bands(&[[0.1, 0.2], [0.5, 3.4], [3.5, 6.8]]));
        assert!(bands(&[[1.0, 1.0 + TAU], [0.1, 0.2]]));
    }

    type Make = fn(Round, Option<[f64; 2]>) -> Form;

    /// Two halves of a whole sphere or ring are the whole one. Pieces that end at a latitude are
    /// not, whatever their turns.
    #[test]
    fn halves_of_a_sphere_or_ring_are_the_whole_one() {
        let round = |turn| Round {
            at: [1.0, 2.0, 3.0],
            axis: [0.0, 0.0, 1.0],
            from: [1.0, 0.0, 0.0],
            diameter: 6.0,
            side: "EXTERNAL",
            turn: Some(turn),
        };
        let halves = [[0.0, PI], [PI, TAU]];
        let sphere: Make = |round, latitude| Form::Sphere { round, latitude };
        let ring: Make = |round, latitude| Form::Torus {
            round,
            minor: 2.0,
            latitude,
        };
        for make in [sphere, ring] {
            let pieces = halves.map(|t| make(round(t), None));
            assert!(pieces[0].joins(&pieces[1]));
            let mut whole = round([0.0; 2]);
            whole.turn = None;
            assert_eq!(Form::joined(&pieces), Some(make(whole, None)));
            let gap = [[0.0, PI], [PI, 6.0]].map(|t| make(round(t), None));
            assert_eq!(Form::joined(&gap), None);
            let one_cut = [None, Some([0.0, 1.0])];
            let cut = [0, 1].map(|k| make(round(halves[k]), one_cut[k]));
            assert_eq!(Form::joined(&cut), None);
        }
    }

    #[test]
    fn walls_beside_each_other_or_of_other_sides_do_not_join() {
        let a = wall([1.0, 2.0, 0.0], 1.0, 10.0, None);
        assert!(!a.joins(&wall([1.0, 2.5, 0.0], 1.0, 10.0, None)));
        let Form::Cylinder { mut round, length } = a else {
            panic!("not a cylinder")
        };
        round.side = "EXTERNAL";
        assert!(!a.joins(&Form::Cylinder { round, length }));
        round.side = "INTERNAL";
        round.diameter = 6.1;
        assert!(!a.joins(&Form::Cylinder { round, length }));
    }
    /// Curves in one plane have its normal; two rims of one hole, one above the other, have none,
    /// nor has a line beside the plane.
    #[test]
    fn curves_in_two_parallel_planes_have_no_plane() {
        let rim = |z: f64| Form::Circle {
            centre: [1.0, 2.0, z],
            normal: [0.0, 0.0, 1.0],
            diameter: 4.0,
        };
        let arc = |z: f64| Form::OtherCurve {
            plane: Some(Flat {
                at: [5.0, 2.0, z],
                normal: [0.0, 0.0, -1.0],
                reach: 1.0,
            }),
        };
        let line = |a: f64, b: f64| Form::Line {
            ends: [[0.0, 0.0, a], [9.0, 0.0, b]],
        };
        let up = Some([0.0, 0.0, 1.0]);
        assert_eq!(plane_of(&[rim(3.0), arc(3.0), line(3.0, 3.0)]), up);
        assert_eq!(plane_of(&[rim(3.0), rim(4.0)]), None);
        assert_eq!(plane_of(&[rim(3.0), arc(4.0)]), None);
        assert_eq!(plane_of(&[rim(3.0), line(4.0, 4.0)]), None);
        assert_eq!(plane_of(&[rim(3.0), line(3.0, 4.0)]), None);
        assert_eq!(plane_of(&[line(3.0, 3.0)]), None);
    }

    /// Two rims about one centre, one leaning by less than a direction tells: in one plane while
    /// they are small, and not where the great one leaves it by 0.0005. The order is no matter.
    #[test]
    fn a_large_rim_that_leans_is_not_in_the_plane() {
        let lean = 5e-7;
        let rim = |radius: f64, x: f64| Form::Circle {
            centre: [0.0; 3],
            normal: [x, 0.0, (1.0 - x * x).sqrt()],
            diameter: 2.0 * radius,
        };
        for (radius, flat) in [(1.0, true), (1000.0, false)] {
            for (a, b) in [
                (rim(1.0, 0.0), rim(radius, lean)),
                (rim(radius, 0.0), rim(1.0, lean)),
            ] {
                assert_eq!(plane_of(&[a, b]).is_some(), flat);
                assert_eq!(plane_of(&[a, b]), plane_of(&[b, a]));
            }
        }
        // A small one far off with its centre in the plane, but not the first in its own.
        let far = |x: f64| Form::Circle {
            centre: [1000.0, 0.0, 0.0],
            normal: [x, 0.0, (1.0 - x * x).sqrt()],
            diameter: 2.0,
        };
        for (all, flat) in [
            ([rim(1.0, 0.0), far(lean)], false),
            ([rim(1.0, 0.0), far(0.0)], true),
        ] {
            let [a, b] = all;
            assert_eq!(plane_of(&[a, b]).is_some(), flat);
            assert_eq!(plane_of(&[b, a]).is_some(), flat);
        }
    }

    /// Complete holes of diameter 2 and length 100, the second 1000 up and leaning by `x`.
    fn two_holes(x: f64) -> [Form; 2] {
        [([0.0; 3], 0.0), ([0.0, 0.0, 1000.0], x)].map(|(at, x)| Form::Cylinder {
            round: Round {
                at,
                axis: [x, 0.0, (1.0 - x * x).sqrt()],
                from: [0.0, 1.0, 0.0],
                diameter: 2.0,
                side: "INTERNAL",
                turn: None,
            },
            length: 100.0,
        })
    }

    /// Holes far apart are one feature where the axis of each runs along that of the other to its
    /// far end, and two in either order where one leaves it: at 5e-9 the second is on the axis
    /// of the first, but not the first on that of the second.
    #[test]
    fn holes_that_lean_from_each_other_are_two_in_either_order() {
        for (x, one) in [(0.0, true), (1e-10, true), (5e-9, false), (5e-7, false)] {
            let [a, b] = two_holes(x);
            assert_eq!((a.joins(&b), b.joins(&a)), (one, one), "{x}");
            let made = [[a, b], [b, a]].map(|forms| {
                let parts = pieces(&forms);
                assert_eq!(parts.len(), if one { 1 } else { 2 }, "{x}");
                let part = parts.first().unwrap();
                let of: Vec<Form> = part.iter().map(|k| forms[*k]).collect();
                Form::joined(&of).unwrap()
            });
            if one {
                assert_eq!(made[0], made[1]);
                let Form::Cylinder { round, length } = made[0] else {
                    panic!("not a cylinder")
                };
                assert!((length - 1100.0).abs() < 1e-6 && round.turn.is_none());
            }
            // As the ends of a distance they have an axis, or none.
            let pin = wall([8.0, 0.0, 0.0], 1.0, 4.0, None);
            let ways = [[a, b], [b, a]].map(|of| direction(&of, &[pin]));
            assert_eq!(ways[0], ways[1]);
            assert_eq!(ways[0].is_some(), one, "{x}");
        }
    }

    /// Whether two holes are one does not hang on where the part stands: the second leaves the
    /// first's axis by 1.001e-6 at its far end, which a sum with 50,331,648 rounds to less than
    /// 1e-6. The same without the lean is one hole at both places.
    #[test]
    fn a_part_far_from_the_origin_has_the_same_holes() {
        let hole = |at: V3, x: f64, length: f64| Form::Cylinder {
            round: Round {
                at,
                axis: [x, 0.0, (1.0 - x * x).sqrt()],
                from: [0.0, 1.0, 0.0],
                diameter: 2.0,
                side: "INTERNAL",
                turn: None,
            },
            length,
        };
        for h in [0.0, 1.5 * f64::from(1 << 25)] {
            for (x, one) in [(5.005e-7, false), (0.0, true)] {
                let (a, b) = (hole([h, 0.0, 0.0], 0.0, 0.2), hole([h, 0.0, 0.5], x, 2.0));
                assert_eq!((a.joins(&b), b.joins(&a)), (one, one), "{h} {x}");
                let pin = hole([h + 8.0, 0.0, 0.0], 0.0, 0.2);
                for both in [[a, b], [b, a]] {
                    assert_eq!(pieces(&both).len(), if one { 1 } else { 2 }, "{h} {x}");
                    let way = one.then_some([1.0, 0.0, 0.0]);
                    assert_eq!(direction(&both, &[pin]), way, "{h} {x}");
                }
                // Beside each other, 1.25e-6 nearer at one end than at the other.
                let beside = hole([h + 8.0, 0.0, 0.5], x, 2.0);
                assert_eq!(direction(&[a], &[beside]).is_some(), one, "{h} {x}");
                assert_eq!(direction(&[beside], &[a]).is_some(), one, "{h} {x}");
            }
        }
    }

    /// Of three holes in a row that each lean a little from the last, which are one does not hang
    /// on their order.
    #[test]
    fn a_row_of_leaning_holes_is_divided_the_same_in_any_order() {
        let at = |x: f64, length: f64| Form::Cylinder {
            round: Round {
                at: [x, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                from: [1.0, 0.0, 0.0],
                diameter: 2.0,
                side: "INTERNAL",
                turn: None,
            },
            length,
        };
        let all = [at(0.0, 5.0), at(0.8e-6, 5.0), at(1.6e-6, 5.0)];
        assert!(all[0].joins(&all[1]) && all[1].joins(&all[2]) && !all[0].joins(&all[2]));
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let forms = order.map(|k: usize| all[k]);
            let mut parts: Vec<Vec<usize>> = pieces(&forms)
                .into_iter()
                .map(|p| p.into_iter().map(|k| order[k]).collect())
                .collect();
            parts.sort();
            assert_eq!(parts, [vec![0, 1], vec![2]], "{order:?}");
        }
    }

    /// Cones and rings about one centre whose axes lean by less than a direction tells join while
    /// they are small and not where their rims are 0.0005 apart.
    #[test]
    fn large_cones_and_rings_that_lean_do_not_join() {
        let round = |x: f64, diameter: f64| Round {
            at: [0.0; 3],
            axis: [x, 0.0, (1.0 - x * x).sqrt()],
            from: [0.0, 1.0, 0.0],
            diameter,
            side: "EXTERNAL",
            turn: None,
        };
        for (size, one) in [(1.0, true), (1000.0, false)] {
            let cone = |x: f64, length: f64| Form::Cone {
                round: round(x, 1.0),
                half_angle: 0.3,
                length,
            };
            let ring = |x: f64| Form::Torus {
                round: round(x, 2.0 * size),
                minor: 0.5,
                latitude: None,
            };
            let ball = |x: f64| Form::Sphere {
                round: round(x, 2.0 * size),
                latitude: None,
            };
            for (a, b) in [
                (cone(0.0, 1.0), cone(5e-7, size)),
                (ring(0.0), ring(5e-7)),
                (ball(0.0), ball(5e-7)),
            ] {
                assert_eq!((a.joins(&b), b.joins(&a)), (one, one), "{a:?}");
            }
        }
    }

    /// A distance's direction is that of its ends as a whole, not of whichever items come first.
    #[test]
    fn the_direction_of_a_distance_does_not_hang_on_the_order_of_its_items() {
        let plane = |normal: V3| Form::Plane {
            at: [0.0; 3],
            normal,
        };
        let (down, up) = (plane([0.0, 0.0, -1.0]), plane([0.0, 0.0, 1.0]));
        let left = plane([-1.0, 0.0, 0.0]);
        assert_eq!(direction(&[down], &[up]), Some([0.0, 0.0, -1.0]));
        for from in [[down, left], [left, down]] {
            assert_eq!(direction(&from, &[up]), None);
            assert_eq!(direction(&[up], &from), None);
        }
        let pin = |x: f64, z: f64| wall([x, 0.0, z], 1.0, 4.0, None);
        assert_eq!(direction(&[left], &[pin(3.0, 0.0)]), Some([-1.0, 0.0, 0.0]));
        // Along a hole's axis there is no distance to it.
        assert_eq!(direction(&[down], &[pin(3.0, 0.0)]), None);
        let two = [pin(3.0, 0.0), pin(3.0, 9.0)];
        assert_eq!(direction(&two, &[pin(8.0, 1.0)]), Some([1.0, 0.0, 0.0]));
        let apart = [pin(3.0, 0.0), pin(4.0, 0.0)];
        assert_eq!(direction(&apart, &[pin(8.0, 1.0)]), None);
    }

    /// 100,000 holes in rows, each in two halves far apart in the list: every half finds its
    /// other one, without comparing each with each.
    #[test]
    fn many_holes_find_their_halves() {
        let n = 50_000_u32;
        let half = |k: u32, turn: [f64; 2]| {
            let at = [f64::from(k % 250) * 10.0, f64::from(k / 250) * 10.0, 0.0];
            wall(at, 1.0, 4.0, Some(turn))
        };
        let forms: Vec<Form> = (0..n)
            .map(|k| half(k, [0.0, PI]))
            .chain((0..n).map(|k| half(k, [PI, TAU])))
            .collect();
        let parts = pieces(&forms);
        assert_eq!(parts.len(), n as usize);
        for (k, p) in parts.iter().enumerate() {
            assert_eq!(p.as_slice(), [k, k + n as usize]);
        }
    }
}
