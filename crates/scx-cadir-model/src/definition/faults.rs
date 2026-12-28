// Written for solidcorex. Apache-2.0.
//! What of a model's definitions and curve forms cannot be used as stated ([`faults`]), told
//! without any geometry: ids that name nothing or two things, circles, nesting past a limit,
//! placements and maps that keep no shape, sizes that disagree.
//!
//! Every surface and curve is looked at once, however many definitions share it, so a hostile
//! model costs its length and no more.

use std::collections::HashMap;
use std::sync::Arc;

use core::f64::consts::{FRAC_PI_8, PI, TAU};

use super::{
    Asked, AskedSize, Blend, Defined, Fullness, STATION, ScrewWall, Section, Size,
    SurfaceDefinition, similarity,
};
use crate::geometry::{Curve, CurveCarrier, Surface, SurfaceCarrier};
use crate::key::Kind;
use crate::model::{Model, Sense};

/// How many surfaces and curves may lie one under another in what a definition is made from.
pub const MAX_NESTED: usize = 16;

/// How many surfaces, curves and names of them [`faults`] follows in one model: one for each
/// entity when it is first met and one for each surface or curve it names, each time it names it
/// and whether or not that was met before. They are counted before any of those is looked at. The model's surfaces come first,
/// then its curves, each with what it names in the order it names it, so a writer and a reader
/// that ask find the same.
pub const MAX_STEPS: usize = 1 << 20;

/// 64 ε: how far two statements of one length may differ, for one of 1.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// A blend's stated sizes that disagree. Neither is taken.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Contradiction {
    /// The size, and what the exact class was read with.
    Inputs {
        /// The offsets the size states, along the supports' natural normals; for a ball its
        /// radius, signed by the sides stated.
        size: [f64; 2],
        /// The class inputs' offsets.
        inputs: [f64; 2],
    },
    /// The setbacks held, and the setbacks asked for.
    Asked {
        /// The setbacks held at every station.
        size: [f64; 2],
        /// Those asked for.
        asked: [f64; 2],
    },
}

/// Whether two pairs of lengths are one within [`ROUNDING`] of the largest; never where a number
/// is not finite.
fn agree(a: [f64; 2], b: [f64; 2]) -> bool {
    let most = a.iter().chain(&b).fold(0.0_f64, |m, x| m.max(x.abs()));
    a.iter()
        .zip(&b)
        .all(|(x, y)| (x - y).abs() <= ROUNDING * most)
}

/// Whether lengths are finite and above 0.
fn positive(lengths: &[f64]) -> bool {
    lengths.iter().all(|x| x.is_finite() && *x > 0.0)
}

impl Asked {
    /// Whether some chamfer between two supports has it: a wedge between 0 and a half turn,
    /// lengths above 0, and an angle that leaves room beside the wedge.
    fn is_a_size(self) -> bool {
        let wedge = self.wedge;
        wedge > 0.0
            && wedge < PI
            && match self.size {
                AskedSize::Setbacks(d) => positive(&d),
                AskedSize::Chord(c) => positive(&[c]),
                AskedSize::DistanceAngle { distance, angle } => {
                    positive(&[distance, angle]) && wedge + angle < PI
                }
            }
    }
}

impl Blend {
    /// Whether its section, size, class and the size asked for go together: a chord with
    /// offsets, setbacks or a law, a circle with a radius or a law, a smooth section with a
    /// radius; a size asked for beside a chord alone; a class `"chord"` for a chord of offsets
    /// and any other for a circle of one radius. A law's own numbers are not looked at.
    #[must_use]
    pub fn is_a_kind(&self) -> bool {
        let pair = match (self.section, &self.size) {
            (Section::Chord, Size::Offsets(d)) => d.iter().all(|x| x.is_finite()),
            (Section::Chord, Size::Setbacks(d)) => positive(d),
            (Section::Circle | Section::Smooth { .. }, Size::Constant(r)) => positive(&[*r]),
            (Section::Chord | Section::Circle, Size::Law(_)) => true,
            _ => false,
        };
        let class = match (&self.exact, &self.size) {
            (None, _) => true,
            (Some(e), Size::Offsets(_)) => e.class == "chord",
            (Some(e), Size::Constant(_)) => {
                e.class != "chord" && matches!(self.section, Section::Circle)
            }
            (Some(_), _) => false,
        };
        let asked = self
            .asked
            .is_none_or(|a| matches!(self.section, Section::Chord) && a.is_a_size());
        pair && class && asked
    }

    /// Where its size disagrees with its exact class's inputs, or with the setbacks asked for.
    /// A chamfer asked for by offsets at one angle takes a sine to compare, which is the
    /// reader's. That nothing is found proves nothing.
    #[must_use]
    pub fn contradiction(&self) -> Option<Contradiction> {
        if let Some(inputs) = self.exact.as_ref().and_then(|e| e.inputs) {
            let inputs = inputs.offsets;
            let (size, against) = match self.size {
                // Signed by each support's side: the inputs are along its natural normal.
                Size::Offsets([a, b]) => {
                    let [s, t] = self
                        .supports
                        .each_ref()
                        .map(|s| s.side == Some(Sense::Reversed));
                    ([if s { -a } else { a }, if t { -b } else { b }], inputs)
                }
                // Magnitudes alone are compared where a side is absent.
                Size::Constant(r) => {
                    let [s, t] = self.supports.each_ref().map(|s| s.side);
                    let [a, b] = inputs;
                    let towards = |side, input: f64| match side {
                        Some(Sense::Forward) => r,
                        Some(Sense::Reversed) => -r,
                        None => r.copysign(input),
                    };
                    ([towards(s, a), towards(t, b)], inputs)
                }
                Size::Setbacks(_) | Size::Law(_) => return None,
            };
            if !agree(size, against) {
                return Some(Contradiction::Inputs { size, inputs });
            }
        }
        match (&self.size, self.asked) {
            (
                &Size::Setbacks(size),
                Some(Asked {
                    size: AskedSize::Setbacks(asked),
                    ..
                }),
            ) if !agree(size, asked) => Some(Contradiction::Asked { size, asked }),
            _ => None,
        }
    }
}

fn rising(x: &[f64]) -> bool {
    x.iter().all(|x| x.is_finite()) && x.iter().zip(x.iter().skip(1)).all(|(a, b)| a < b)
}

impl ScrewWall {
    /// Whether its numbers are those of a wall: finite, an axis, a pitch, a range that rises, at
    /// least two stations, each span of a half angle that may be an eighth of pi or less but for
    /// the stations' rounding, half its width above that rounding and the width less than a whole turn, and a taper with a distance for each of its rising turns.
    #[must_use]
    pub fn is_a_wall(&self) -> bool {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        let direction = |v: &[f64; 3]| finite(v) && v.iter().any(|x| x.abs() > 0.0);
        let most = self.stations.iter().fold(0.0_f64, |m, t| m.max(t.abs()));
        let rounding = STATION * most;
        let spans = self.stations.iter().zip(self.stations.iter().skip(1));
        finite(&self.origin)
            && direction(&self.axis)
            && self.pitch.is_finite()
            && self.pitch.abs() > 0.0
            && rising(&self.range)
            && self.stations.len() > 1
            && rising(&self.stations)
            && spans.into_iter().all(|(a, b)| {
                let width = b - a;
                let half = 0.5 * width;
                half > rounding && half <= FRAC_PI_8 + rounding && width < TAU
            })
            && self.radial.as_ref().is_none_or(|l| {
                direction(&l.direction)
                    && !l.angles.is_empty()
                    && l.angles.len() == l.offsets.len()
                    && rising(&l.angles)
                    && finite(&l.offsets)
            })
    }
}

/// Why a definition or a curve's form cannot be used: its net still stands.
///
/// What is made from one that cannot be used has the same fault, and shares the id in it: the
/// faults of a model hold no more text than the model.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Fault {
    /// It names a surface or a curve that is not there.
    Missing {
        /// Surface or curve.
        kind: Kind,
        /// The id as written.
        id: Arc<str>,
    },
    /// It names an id that two entities have.
    Ambiguous {
        /// Surface or curve.
        kind: Kind,
        /// The id as written.
        id: Arc<str>,
    },
    /// It names a source that is not there.
    NoSource(Arc<str>),
    /// It names an id that two sources have.
    AmbiguousSource(Arc<str>),
    /// It is made from itself.
    Cycle {
        /// Surface or curve.
        kind: Kind,
        /// The id where the circle closes.
        id: Arc<str>,
    },
    /// More than [`MAX_NESTED`] entities lie one under another.
    TooDeep,
    /// The model's definitions take more than [`MAX_STEPS`] to follow.
    TooMuch,
    /// Its placement is no similarity ([`similarity`]).
    Placement,
    /// Its map has a scale that is zero or a number that is not finite.
    Map,
    /// Its section, size and class make no blend ([`Blend::is_a_kind`]).
    NoKind,
    /// Its numbers make no wall ([`ScrewWall::is_a_wall`]).
    NoWall,
    /// Its section's weight is not a number below 1.
    Weight(f64),
    /// Its sizes disagree.
    Contradicted(Contradiction),
    /// A curve's form names, by id, what is neither a line, a circle nor an ellipse.
    NotExact(Arc<str>),
}

/// A surface or a curve of the model whose definition or form cannot be used.
#[derive(Clone, Debug, PartialEq)]
pub struct Faulty {
    /// Surface or curve.
    pub kind: Kind,
    /// Its place in the model's list.
    pub index: usize,
    /// Why: the first thing found.
    pub fault: Fault,
}

/// Where an entity stands: the model's own lists or a source's, and its place there.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct Node {
    /// 0 for the model, else the source's place and one.
    scope: usize,
    curve: bool,
    index: usize,
}

/// An id's place in its list, or `None` where the list gives it twice.
type Ids<'m> = HashMap<&'m str, Option<usize>>;

struct Scope<'m> {
    surfaces: &'m [Surface],
    curves: &'m [Curve],
    surface_ids: Ids<'m>,
    curve_ids: Ids<'m>,
}

fn index<'m>(ids: impl Iterator<Item = &'m str>) -> Ids<'m> {
    let mut out = Ids::new();
    for (i, id) in ids.enumerate() {
        out.entry(id).and_modify(|at| *at = None).or_insert(Some(i));
    }
    out
}

impl<'m> Scope<'m> {
    fn new(surfaces: &'m [Surface], curves: &'m [Curve]) -> Self {
        Self {
            surfaces,
            curves,
            surface_ids: index(surfaces.iter().map(|s| s.id.as_str())),
            curve_ids: index(curves.iter().map(|c| c.id.as_str())),
        }
    }
}

/// What lies under an entity that can be used.
#[derive(Clone, Copy, Default)]
struct Under {
    /// How many entities lie one under another.
    height: usize,
    /// Whether it is a line, a circle or an ellipse, placed or not.
    exact: bool,
}

/// What is known of an entity: what lies under it, or its fault. Neither depends on how it was
/// reached, so what is found on a long way holds on a short one.
#[derive(Clone)]
enum Seen {
    Open,
    Done(Result<Under, Fault>),
}

struct Walk<'m> {
    scopes: Vec<Scope<'m>>,
    sources: Ids<'m>,
    seen: HashMap<Node, Seen>,
    steps: usize,
    most: usize,
}

/// An entity being looked at: those it names, and what they came to so far.
struct Visit {
    node: Node,
    next: Vec<Node>,
    /// The most height, and whether the last of them is exact.
    under: Under,
}

impl<'m> Walk<'m> {
    fn named(&self, scope: usize, kind: Kind, id: &str) -> Result<Node, Fault> {
        let curve = matches!(kind, Kind::Curve);
        let at = self.scopes.get(scope).and_then(|s| {
            if curve {
                s.curve_ids.get(id)
            } else {
                s.surface_ids.get(id)
            }
        });
        match at {
            Some(&Some(index)) => Ok(Node {
                scope,
                curve,
                index,
            }),
            Some(None) => Err(Fault::Ambiguous {
                kind,
                id: id.into(),
            }),
            None => Err(Fault::Missing {
                kind,
                id: id.into(),
            }),
        }
    }

    fn curve(&self, n: Node) -> Option<&'m Curve> {
        self.scopes.get(n.scope)?.curves.get(n.index)
    }

    fn surface(&self, n: Node) -> Option<&'m Surface> {
        self.scopes.get(n.scope)?.surfaces.get(n.index)
    }

    fn id(&self, n: Node) -> (Kind, Arc<str>) {
        if n.curve {
            let id = self.curve(n).map(|c| Arc::from(c.id.as_str()));
            (Kind::Curve, id.unwrap_or_default())
        } else {
            let id = self.surface(n).map(|s| Arc::from(s.id.as_str()));
            (Kind::Surface, id.unwrap_or_default())
        }
    }

    /// What is wrong in `d` aside from what it names; else the scope its names are looked up in.
    fn defined(&self, scope: usize, d: &Defined) -> Result<usize, Fault> {
        if d.placement.is_some_and(|p| similarity(&p).is_none()) {
            return Err(Fault::Placement);
        }
        if let Some(m) = d.map {
            let finite = m.offset.iter().chain(&m.scale).all(|x| x.is_finite());
            if !finite || m.scale.contains(&0.0) {
                return Err(Fault::Map);
            }
        }
        match &d.definition {
            SurfaceDefinition::Blend(b) => {
                if let Section::Smooth {
                    fullness: Fullness::Weight(w),
                    ..
                } = b.section
                    && !(w.is_finite() && w < 1.0)
                {
                    return Err(Fault::Weight(w));
                }
                if !b.is_a_kind() {
                    return Err(Fault::NoKind);
                }
                if let Some(c) = b.contradiction() {
                    return Err(Fault::Contradicted(c));
                }
            }
            SurfaceDefinition::ScrewWall(w) if !w.is_a_wall() => return Err(Fault::NoWall),
            _ => {}
        }
        match &d.source {
            None => Ok(scope),
            Some(id) => match self.sources.get(id.as_str()) {
                Some(&Some(i)) => Ok(i + 1),
                Some(None) => Err(Fault::AmbiguousSource(id.as_str().into())),
                None => Err(Fault::NoSource(id.as_str().into())),
            },
        }
    }

    /// The surfaces and curves `n` names, each time it names one.
    fn names(&self, n: Node) -> Vec<(Kind, String)> {
        if n.curve {
            return match self.curve(n).map(|c| &c.carrier) {
                Some(CurveCarrier::Placed { basis: id, .. }) => vec![(Kind::Curve, id.clone())],
                Some(CurveCarrier::Form(f)) => vec![(Kind::Curve, f.exact.clone())],
                _ => Vec::new(),
            };
        }
        match self.surface(n).map(|s| &s.carrier) {
            Some(SurfaceCarrier::Placed { basis, .. }) => vec![(Kind::Surface, basis.clone())],
            Some(
                SurfaceCarrier::Extrusion { profile, .. }
                | SurfaceCarrier::Revolution { profile, .. },
            ) => vec![(Kind::Curve, profile.clone())],
            Some(SurfaceCarrier::Defined(d)) => {
                let uses = d.definition.uses();
                let surfaces = uses.surfaces.into_iter().map(|id| (Kind::Surface, id));
                let curves = uses.curves.into_iter().map(|id| (Kind::Curve, id));
                surfaces.chain(curves).collect()
            }
            _ => Vec::new(),
        }
    }

    /// The entities `names`, `n`'s own, stand for, what is wrong in `n` itself told first.
    fn below(&self, n: Node, names: &[(Kind, String)]) -> Result<Vec<Node>, Fault> {
        let scope = match self.surface(n).map(|s| &s.carrier) {
            Some(SurfaceCarrier::Defined(d)) if !n.curve => self.defined(n.scope, d)?,
            _ => n.scope,
        };
        names
            .iter()
            .map(|(kind, id)| self.named(scope, *kind, id))
            .collect()
    }

    /// What `n` comes to when all it names have been looked at. A placed curve and a form name one
    /// curve each, so `under` says what that one is.
    fn close(&self, n: Node, under: Under) -> Result<Under, Fault> {
        let exact = match self.curve(n).filter(|_| n.curve).map(|c| &c.carrier) {
            Some(
                CurveCarrier::Line { .. }
                | CurveCarrier::Circle { .. }
                | CurveCarrier::Ellipse { .. },
            ) => true,
            Some(CurveCarrier::Placed { .. }) => under.exact,
            Some(CurveCarrier::Form(f)) if !under.exact => {
                return Err(Fault::NotExact(f.exact.as_str().into()));
            }
            _ => false,
        };
        if under.height > MAX_NESTED {
            return Err(Fault::TooDeep);
        }
        Ok(Under { exact, ..under })
    }

    /// Counts `node` and what it names, then takes it up; `false` where that is past the last
    /// step, which every later one then is too.
    fn open(&mut self, stack: &mut Vec<Visit>, node: Node) -> bool {
        let names = self.names(node);
        self.steps = self.steps.saturating_add(names.len() + 1);
        if self.steps > self.most {
            return false;
        }
        let seen = match self.below(node, &names) {
            Ok(mut next) => {
                // Taken from the end, so the first named is looked at first.
                next.reverse();
                stack.push(Visit {
                    node,
                    next,
                    under: Under::default(),
                });
                Seen::Open
            }
            Err(e) => Seen::Done(Err(e)),
        };
        self.seen.insert(node, seen);
        true
    }

    /// Looks at `root` and all under it, without recursion.
    fn look(&mut self, root: Node) -> Result<Under, Fault> {
        let mut stack = Vec::new();
        if !self.seen.contains_key(&root) && !self.open(&mut stack, root) {
            return Err(Fault::TooMuch);
        }
        while let Some(top) = stack.last_mut() {
            let node = top.node;
            let done = match top.next.last().copied() {
                None => {
                    let under = top.under;
                    self.close(node, under)
                }
                Some(n) => match self.seen.get(&n) {
                    None => {
                        if !self.open(&mut stack, n) {
                            return Err(Fault::TooMuch);
                        }
                        continue;
                    }
                    Some(Seen::Open) => {
                        let (kind, id) = self.id(n);
                        Err(Fault::Cycle { kind, id })
                    }
                    Some(Seen::Done(Ok(one))) => {
                        top.under = Under {
                            height: top.under.height.max(one.height + 1),
                            exact: one.exact,
                        };
                        top.next.pop();
                        continue;
                    }
                    Some(Seen::Done(Err(e))) => Err(e.clone()),
                },
            };
            self.seen.insert(node, Seen::Done(done));
            stack.pop();
        }
        match self.seen.get(&root) {
            Some(Seen::Done(r)) => r.clone(),
            // Left open where an earlier look ran out of steps.
            _ => Err(Fault::TooMuch),
        }
    }
}

/// The model's own surfaces with a definition, and its curves with a form, that cannot be used
/// as stated, surfaces first, each in the model's order. Those not listed name entities that are
/// there, one of each, to the bottom; whether they fit their nets is the reader's to prove.
#[must_use]
pub fn faults(model: &Model) -> Vec<Faulty> {
    faults_within(model, MAX_STEPS)
}

/// [`faults`] in at most `most` steps.
fn faults_within(model: &Model, most: usize) -> Vec<Faulty> {
    let mut scopes = vec![Scope::new(&model.surfaces, &model.curves)];
    scopes.extend(
        model
            .sources
            .iter()
            .map(|s| Scope::new(&s.surfaces, &s.curves)),
    );
    let mut walk = Walk {
        scopes,
        sources: index(model.sources.iter().map(|s| s.id.as_str())),
        seen: HashMap::new(),
        steps: 0,
        most,
    };
    let surfaces = model
        .surfaces
        .iter()
        .enumerate()
        .filter(|(_, s)| matches!(s.carrier, SurfaceCarrier::Defined(_)))
        .map(|(i, _)| (Kind::Surface, i));
    let curves = model
        .curves
        .iter()
        .enumerate()
        .filter(|(_, c)| matches!(c.carrier, CurveCarrier::Form(_)))
        .map(|(i, _)| (Kind::Curve, i));
    let mut out = Vec::new();
    for (kind, index) in surfaces.chain(curves) {
        let node = Node {
            scope: 0,
            curve: matches!(kind, Kind::Curve),
            index,
        };
        if let Err(fault) = walk.look(node) {
            out.push(Faulty { kind, index, fault });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::json;

    /// What was found within the steps stands, and what lies past them is not decided.
    #[test]
    fn a_walk_ends_after_its_steps() {
        let offset = |name: &str, base: &str| {
            format!(
                r#"{{"id":"{name}","carrier":{{"defined":{{"net":{{"u_degree":1,"v_degree":1,
                "u_knots":[],"v_knots":[],"points":[],"weights":null,"u_periodic":false,
                "v_periodic":false}},"weighted":false,"definition":{{"offset":{{"base":"{base}",
                "distance":1}}}},"claim":{{"basis":"proved","against":"definition"}}}}}}}}"#
            )
        };
        // one offset on its own, then a tower of three named from the top
        let all = [
            offset("a", "x"),
            offset("d", "c"),
            offset("c", "b"),
            offset("b", "x"),
        ];
        let m = json::read(&format!(
            r#"{{"format":"scx-cadir-model/2","units":"millimetre","description":[],"bodies":[],
            "regions":[],"shells":[],"faces":[],"loops":[],"coedges":[],"edges":[],
            "vertices":[],"curves":[],"surfaces":[{},{{"id":"x","carrier":
            {{"other":{{"kind":"x"}}}}}}]}}"#,
            all.join(",")
        ))
        .unwrap();
        // two steps for each offset, one for the surface under them
        assert_eq!(faults_within(&m, 9), []);
        let short: Vec<_> = faults_within(&m, 8)
            .into_iter()
            .map(|f| (f.index, f.fault))
            .collect();
        let gone = |i| (i, Fault::TooMuch);
        assert_eq!(short, [gone(1), gone(2), gone(3)]);
        // a surface met again costs its name each time, though it is looked at once
        assert_eq!(faults_within(&m, 2).len(), 4);
        assert_eq!(faults_within(&m, 3).len(), 3);
    }
}
