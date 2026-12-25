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

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_brep::Entity;
use scx_step::pmi::{Item, On};

use super::document::{decimal, list, vector};
use super::element::El;
use super::geometry::{Curve, Shape, Sweep, V3, along, cross, distance, dot, minus};
use super::model::{Ids, Model};
use crate::error::{QifError, RequirementCause};

/// What went wrong with one record.
#[derive(Debug)]
pub(super) enum Fault {
    Record(RequirementCause),
    Document(QifError),
}

impl From<RequirementCause> for Fault {
    fn from(c: RequirementCause) -> Self {
        Self::Record(c)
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
    /// With the normal of its plane, where it is an arc of a circle or ellipse.
    OtherCurve {
        normal: Option<V3>,
    },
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
    /// Whether `o` is the same surface on the same side; `on_axis` where the places may differ
    /// along the axis.
    fn same(&self, o: &Self, on_axis: bool) -> bool {
        let d = minus(o.at, self.at);
        let off = if on_axis {
            distance(d, along([0.0; 3], self.axis, dot(d, self.axis)))
        } else {
            distance(d, [0.0; 3])
        };
        self.side == o.side
            && (self.diameter - o.diameter).abs() < SAME
            && dot(self.axis, o.axis).abs() > 1.0 - SAME * SAME
            && off < SAME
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
    /// Whether two faces are pieces of one round feature.
    fn joins(&self, o: &Self) -> bool {
        match (self, o) {
            (Self::Cylinder { round: a, .. }, Self::Cylinder { round: b, .. }) => a.same(b, true),
            (
                Self::Cone {
                    round: a,
                    half_angle: p,
                    ..
                },
                Self::Cone {
                    round: b,
                    half_angle: q,
                    ..
                },
            ) => a.same(b, false) && (p - q).abs() < SAME && dot(a.axis, b.axis) > 0.0,
            (Self::Sphere { round: a, .. }, Self::Sphere { round: b, .. }) => a.same(b, false),
            (
                Self::Torus {
                    round: a, minor: p, ..
                },
                Self::Torus {
                    round: b, minor: q, ..
                },
            ) => a.same(b, false) && (p - q).abs() < SAME,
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

    fn round(&self) -> Option<&Round> {
        match self {
            Self::Cylinder { round, .. }
            | Self::Cone { round, .. }
            | Self::Sphere { round, .. }
            | Self::Torus { round, .. } => Some(round),
            _ => None,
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
    pub fn written(&self, on: On) -> Result<&[u32], Fault> {
        let entity = match on.item {
            Item::Face(f) | Item::Centre(f) => Entity::Face(f),
            Item::Edge(e) => Entity::Edge(e),
            Item::Vertex(v) => Entity::Vertex(v),
        };
        self.numbers
            .get(&(on.body, entity))
            .map(Vec::as_slice)
            .ok_or_else(|| RequirementCause::NotWritten { on }.into())
    }

    /// The shape and place of `on`.
    pub fn form(&self, on: On) -> Result<Form, Fault> {
        let missing = || Fault::from(RequirementCause::NotWritten { on });
        let id = *self.written(on)?.first().ok_or_else(missing)?;
        let m = self.model;
        match on.item {
            Item::Face(_) | Item::Centre(_) => {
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
                Ok(face_form(&s.1, f.what.turned, f.what.solid, &f.what.sweep))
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
                    Curve::Arc { frame, .. } | Curve::Ellipse { frame, .. } => Form::OtherCurve {
                        normal: Some(frame.z),
                    },
                    Curve::Nurbs { .. } => Form::OtherCurve { normal: None },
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
        }
    }

    /// The feature of `items` taken together.
    pub fn one(&mut self, ids: &mut Ids, items: &[On]) -> Result<u32, Fault> {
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
    pub fn each(&mut self, ids: &mut Ids, items: &[On]) -> Result<Vec<u32>, Fault> {
        let mut parts: Vec<(Vec<On>, Vec<Form>)> = Vec::new();
        for on in key(items) {
            let form = self.form(on)?;
            match parts
                .iter_mut()
                .find(|(_, f)| f.first().is_some_and(|f| f.joins(&form)))
            {
                Some((on_all, forms)) => {
                    on_all.push(on);
                    forms.push(form);
                }
                None => parts.push((vec![on], vec![form])),
            }
        }
        if parts.is_empty() {
            return Err(RequirementCause::NoItems.into());
        }
        let mut out = Vec::new();
        for (on, forms) in parts {
            match Form::joined(&forms) {
                Some(form) => out.push(self.feature(ids, on, &form)?),
                None => {
                    for (on, form) in on.into_iter().zip(&forms) {
                        out.push(self.feature(ids, vec![on], form)?);
                    }
                }
            }
        }
        Ok(out)
    }

    fn feature(&mut self, ids: &mut Ids, on: Vec<On>, form: &Form) -> Result<u32, Fault> {
        if let Some(id) = self.known.get(&on) {
            return Ok(*id);
        }
        let mut entities = Vec::new();
        for o in &on {
            entities.extend_from_slice(self.written(*o)?);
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
    ) -> Result<u32, Fault> {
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

/// `items` in order, each once, a cylinder's axis as the cylinder: a feature's place is its axis.
fn key(items: &[On]) -> Vec<On> {
    let mut all: Vec<On> = items
        .iter()
        .map(|on| On {
            body: on.body,
            item: match on.item {
                Item::Centre(f) => Item::Face(f),
                item => item,
            },
        })
        .collect();
    all.sort_unstable();
    all.dedup();
    all
}

/// `turned` as the model has it: the material is on the side the surface's own normal points
/// to. A sheet has no material.
fn face_form(s: &Shape, turned: bool, solid: bool, sweep: &Sweep) -> Form {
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

/// The normal of the one plane the curves `forms` say they lie in or along: that of a circle or
/// arc among them, which every other one is square to or shares. `None` where they say none.
pub(super) fn plane_of(forms: &[Form]) -> Option<V3> {
    let normal = |f: &Form| match f {
        Form::Circle { normal, .. } => Some(*normal),
        Form::OtherCurve { normal } => *normal,
        _ => None,
    };
    let n = forms.iter().find_map(normal)?;
    let fits = |f: &Form| match f {
        Form::Line { ends: [a, b] } => dot(minus(*b, *a), n).abs() < SAME,
        f => normal(f).is_some_and(|m| dot(m, n).abs() > 1.0 - SAME * SAME),
    };
    forms.iter().all(fits).then_some(n)
}

/// Whether a distance between `a` and `b` runs along one direction, and which: a plane's
/// normal, or square to two parallel axes.
pub(super) fn direction(a: &Form, b: &Form) -> Option<V3> {
    match (a, b) {
        (Form::Plane { normal: n, .. }, Form::Plane { normal: m, .. }) => {
            (dot(*n, *m).abs() > 1.0 - SAME * SAME).then_some(*n)
        }
        (Form::Plane { normal: n, .. }, _) | (_, Form::Plane { normal: n, .. }) => Some(*n),
        (Form::Cylinder { round: a, .. }, Form::Cylinder { round: b, .. }) => {
            if distance(cross(a.axis, b.axis), [0.0; 3]) > SAME {
                return None;
            }
            let d = minus(b.at, a.at);
            let square = along(d, a.axis, -dot(d, a.axis));
            let l = distance(square, [0.0; 3]);
            (l > SAME).then(|| square.map(|x| x / l))
        }
        _ => None,
    }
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
}
