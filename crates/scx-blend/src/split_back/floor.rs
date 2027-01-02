// Written for solidcorex. Apache-2.0.
//! The lines of a flat floor a blend beside it reaches, taken out before the blend (rows `PF9587`,
//! `PF10768`; [`super`]'s "A floor in pieces" and "Any other foot in pieces").
//!
//! **The picks** ([`Picks`]) are indexed once: each picked edge with its ask, and at each vertex the
//! ends that lie there, both of a closed edge. An outline asked whole is walked end to end over the
//! picks beside one plane ([`ring`]), and goes on only where exactly one other end lies at the
//! vertex: a branch, or a free end, is no outline. An edge walked is not walked again, whatever came
//! of it.
//!
//! **What goes** ([`reached`]). Each outline starts on the faces beside it and crosses every split its
//! blend reaches, and every split another outline crosses, onto the face beyond. So what goes does not
//! hang on the order of the picks, and the body it leaves holds no more to take out.
//!
//! **One copy** ([`taken_out`]) loses the splits of every floor at once, so any number of floors is one
//! blend, and none is blended inside another. A pair of pieces that cannot merge, or that a pick lies
//! between, keeps its lines.
//!
//! **A floor on nets.** Pieces on nets that are proved one flat surface ([`super::nets`]) are a floor as
//! a plane's are. Where each is on a net of its own, the outlines and the lines are read on the body with
//! the floor on one net, and the pieces beside a line that goes are put on it.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_local::Halted;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::PutBack;
use super::nets::{Floors, between, whole};
use super::zone::Zone;
use crate::InsertError;
use crate::corner::BlendOptions;
use crate::plan::BlendAsk;
use crate::split_support::finished;
use crate::swath::{Rim, Swath};

/// The splits a constant blend reaches on the flat floor of an outline asked whole, taken out (module
/// docs). Beside a circle asked whole what it reaches is the ring from the edge to its contact
/// ([`Swath`]), read in closed form in one section through the axis, the same all round
/// ([`crate::crease::turned_contact`]); beside any other outline, all within the blend's reach of it
/// ([`Zone::beside`]). `None` where none is reached or none can go.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF9587, PF10768: a unit for each pick; only for an edge others go on from at both ends, the edges
// of the flat faces beside it once; only where one of those is a split, the ends at each vertex of its
// outline, and one section or the outline's wedges; where a split is reached, the merges and an imprint
pub(crate) fn floor_splits(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    splits_read(body, asks, opts, &mut Meter::new(budget, cx.stop), cx)
}

/// What the reading is paid from and stopped by: each step pays before it is taken.
pub(crate) struct Meter<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
    /// The work at which a test stops it from outside.
    #[cfg(test)]
    pub(crate) halt: u64,
}

impl<'a> Meter<'a> {
    pub(crate) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            #[cfg(test)]
            halt: u64::MAX,
        }
    }

    /// Charges the next step of `units`.
    ///
    /// # Errors
    ///
    /// A stop and a spent budget.
    pub(crate) fn pay(&mut self, units: u64) -> Result<(), InsertError> {
        Ok(self.step(units)?)
    }

    /// [`Meter::pay`], for a reader with another error of its own.
    ///
    /// # Errors
    ///
    /// A stop and a spent budget.
    pub(crate) fn step(&mut self, units: u64) -> Result<(), Halted> {
        self.stop.check()?;
        self.budget.charge(units)?;
        #[cfg(test)]
        if self.budget.used() >= self.halt {
            self.stop.set();
        }
        Ok(())
    }
}

/// [`floor_splits`] on `m`.
fn splits_read(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    m: &mut Meter<'_>,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    let given = body;
    let picks = Picks::of(given, asks, m)?;
    let law = |i: &usize| {
        asks.get(*i)
            .is_none_or(|ask| matches!(ask.size, crate::Size::Law(_)))
    };
    let ends = picks.ask.iter().filter(|(_, i)| !law(i)).map(|(&a, _)| a);
    let (shared, nets) = Floors::beside(given, ends.filter(|&a| picks.goes_on(given, a)), m, cx)?;
    let body = shared.as_ref().unwrap_or(given);
    let mut walked: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    let mut parted: BTreeMap<FaceId, bool> = BTreeMap::new();
    let mut outlines: Vec<Outline> = Vec::new();
    for (&a, &i) in &picks.ask {
        m.stop.check()?;
        let Some(ask) = asks.get(i) else { continue };
        if law(&i) || !picks.goes_on(body, a) {
            continue;
        }
        for floor in flat_floors(body, &nets, a) {
            if walked.contains(&(a, floor)) {
                continue;
            }
            // a floor in one piece has nothing to take out
            let split = if let Some(&split) = parted.get(&floor) {
                split
            } else {
                let split = in_pieces(body, &nets, floor, m)?;
                parted.insert(floor, split);
                split
            };
            if !split {
                continue;
            }
            let (steps, closed) = ring((body, &nets), &picks, (a, floor), &walked, m)?;
            walked.extend(steps.iter().map(|s| (s.edge, s.face)));
            if !closed {
                continue;
            }
            let pieces: BTreeSet<FaceId> = steps.iter().map(|s| s.face).collect();
            let band = if whole_circle(body, i, &steps) {
                crate::crease::turned_contact(body, (i, ask), a, floor, m.budget, cx)?
                    .and_then(|foot| band_to(body, a, foot))
            } else {
                None
            };
            // a circle whose section is not turned, as beside a wall that is a net, is read as any
            // other outline
            let reach = match band {
                Some(band) => Some(Reach::Ring(band)),
                None => Zone::beside(body, asks, &steps, m)?.map(Reach::Zone),
            };
            if let Some(reach) = reach {
                outlines.push(Outline {
                    reach,
                    pieces,
                    clear: BTreeSet::new(),
                });
            }
        }
    }
    let crossed = reached(body, &nets, &mut outlines, m)?;
    if crossed.is_empty() {
        m.stop.check()?;
        return Ok(None);
    }
    let mut held = picks.edges();
    held.extend(opts.setbacks.iter().map(|s| s.edge));
    taken_out((given, &nets), asks, &crossed, &held, m, cx)
}

/// The picked edges, each once, and where their ends lie (module docs).
struct Picks {
    /// The first ask of each.
    ask: BTreeMap<EdgeId, usize>,
    /// The ends at each vertex: the edge, and whether its start.
    at: BTreeMap<VertexId, Vec<(EdgeId, bool)>>,
}

impl Picks {
    /// Those of `asks` that `body` has.
    ///
    /// # Errors
    ///
    /// A spent budget, a unit for each time an edge is picked, and a stop.
    fn of(body: &Brep, asks: &[BlendAsk], m: &mut Meter<'_>) -> Result<Self, InsertError> {
        let mut picks = Self {
            ask: BTreeMap::new(),
            at: BTreeMap::new(),
        };
        for (i, ask) in asks.iter().enumerate() {
            for &a in &ask.edges {
                m.pay(1)?;
                let Some(edge) = body.edge(a) else { continue };
                if picks.ask.contains_key(&a) {
                    continue;
                }
                picks.ask.insert(a, i);
                let [s, t] = edge.ends();
                picks.at.entry(s).or_default().push((a, true));
                picks.at.entry(t).or_default().push((a, false));
            }
        }
        Ok(picks)
    }

    /// Whether another end lies at both ends of `a`: no outline goes through it otherwise.
    fn goes_on(&self, body: &Brep, a: EdgeId) -> bool {
        let more = |v: &VertexId| self.at.get(v).is_some_and(|x| x.len() > 1);
        body.edge(a).is_some_and(|e| e.ends().iter().all(more))
    }

    fn edges(&self) -> BTreeSet<EdgeId> {
        self.ask.keys().copied().collect()
    }
}

/// An edge of an outline, in the order it is walked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Step {
    pub(super) edge: EdgeId,
    /// Its ask.
    pub(super) ask: usize,
    /// The piece of the floor beside it.
    pub(super) face: FaceId,
    /// Whether it is walked from its start.
    pub(super) forward: bool,
}

/// The picks beside the plane of `floor` that join end to end from `a`, and whether they come back to
/// it, just two ends at each vertex (module docs). An edge `walked` before is on an outline told
/// already, and ends the walk.
///
/// # Errors
///
/// A spent budget, a unit for each end at a vertex, and a stop.
fn ring(
    (body, nets): (&Brep, &Floors),
    picks: &Picks,
    (a, floor): (EdgeId, FaceId),
    walked: &BTreeSet<(EdgeId, FaceId)>,
    m: &mut Meter<'_>,
) -> Result<(Vec<Step>, bool), InsertError> {
    let beside = |e: EdgeId| {
        body.edge(e)?
            .fins()
            .map(|x| x.face)
            .find(|&f| nets.one_surface(body, f, floor))
    };
    let step = |edge: EdgeId, forward: bool| {
        Some(Step {
            edge,
            ask: *picks.ask.get(&edge)?,
            face: beside(edge)?,
            forward,
        })
    };
    let mut steps: Vec<Step> = step(a, true)
        .map(|s| Step { face: floor, ..s })
        .into_iter()
        .collect();
    while let Some(&last) = steps.last() {
        let out = body.edge(last.edge).map(Edge::ends);
        let Some(v) = out.map(|[s, t]| if last.forward { t } else { s }) else {
            break;
        };
        let here = picks.at.get(&v).map_or(&[][..], Vec::as_slice);
        m.pay(here.len() as u64)?;
        // the end it came by is `(last.edge, !last.forward)`
        let mut others = here
            .iter()
            .filter(|&&(e, start)| (e, start) != (last.edge, !last.forward))
            .filter_map(|&(e, start)| step(e, start));
        let (Some(next), None) = (others.next(), others.next()) else {
            break;
        };
        if next.edge == a {
            return Ok((steps, next.forward));
        }
        if walked.contains(&(next.edge, next.face)) {
            break;
        }
        steps.push(next);
    }
    Ok((steps, false))
}

/// What a blend reaches on its floor.
enum Reach {
    /// The ring beside a whole circle.
    Ring(Swath),
    /// All within a distance of another outline.
    Zone(Zone),
}

impl Reach {
    /// Whether some of the split `s` lies in it; so taken where that is not told.
    fn holds(&self, s: Edge<'_>, m: &mut Meter<'_>) -> Result<bool, InsertError> {
        match self {
            Self::Ring(band) => Ok(met(band, s)),
            Self::Zone(z) => z.holds(s, m),
        }
    }
}

/// An outline asked whole on a floor in pieces.
struct Outline {
    reach: Reach,
    /// The pieces beside it.
    pieces: BTreeSet<FaceId>,
    /// The splits shown to be out of its reach.
    clear: BTreeSet<EdgeId>,
}

/// The splits the outlines' blends reach, in the order they are found (module docs).
///
/// # Errors
///
/// A spent budget, for each piece an outline is on the edges round it, and for each split crossed the
/// outlines on either side; and a stop.
fn reached(
    body: &Brep,
    nets: &Floors,
    outlines: &mut [Outline],
    m: &mut Meter<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut todo: VecDeque<(usize, FaceId)> = VecDeque::new();
    // the outlines on each piece
    let mut on: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    for (k, o) in outlines.iter().enumerate() {
        for &f in &o.pieces {
            m.pay(1)?;
            todo.push_back((k, f));
            on.entry(f).or_default().insert(k);
        }
    }
    let mut found = Vec::new();
    let mut crossed: BTreeSet<EdgeId> = BTreeSet::new();
    while let Some((k, f)) = todo.pop_front() {
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            m.pay(1)?;
            let Some((s, sides)) = split_at(body, nets, u.record().edge) else {
                continue;
            };
            if !crossed.contains(&s.id()) {
                let Some(o) = outlines.get_mut(k) else {
                    continue;
                };
                if o.clear.contains(&s.id()) {
                    continue;
                }
                if !o.reach.holds(s, m)? {
                    o.clear.insert(s.id());
                    continue;
                }
                crossed.insert(s.id());
                found.push(s.id());
            }
            // it is open to every outline on either side
            let [p, q] = sides;
            for (from, to) in [(p, q), (q, p)] {
                let mut new = Vec::new();
                for &k in on.get(&from).into_iter().flatten() {
                    m.pay(1)?;
                    if !on.get(&to).is_some_and(|x| x.contains(&k)) {
                        new.push(k);
                    }
                }
                for k in new {
                    on.entry(to).or_default().insert(k);
                    todo.push_back((k, to));
                }
            }
        }
    }
    Ok(found)
}

/// The copy of `body` with the pieces across each of `crossed` merged, and on each face they became the
/// curves of the edges that went. A merge takes every split the two pieces share, reached or not; one
/// that is not made, or would take an edge of `held`, leaves its splits. `None` where nothing went.
///
/// # Errors
///
/// A spent budget, for each merge the edges of the body and of `held`, which it reads, and a stop.
fn taken_out(
    (body, nets): (&Brep, &Floors),
    asks: &[BlendAsk],
    crossed: &[EdgeId],
    held: &BTreeSet<EdgeId>,
    m: &mut Meter<'_>,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    // the copy, and what each merge reads
    let whole = whole(body, m)?;
    let mut draft = body.edit();
    // the pieces of nets beside a line that goes, on the one they share
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for sides in crossed.iter().filter_map(|&s| between(body.edge(s)?)) {
        if sides.iter().any(|&f| nets.holds(f)) {
            m.pay(1)?;
            beside.extend(sides);
        }
    }
    if !beside.is_empty() && nets.put(&mut draft, |f| beside.contains(&f), m)?.is_none() {
        return Ok(None);
    }
    let mut took: Vec<(FaceId, FaceId)> = Vec::new();
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut lines: Vec<(FaceId, Cut)> = Vec::new();
    for &s in crossed {
        // two pieces that meet along several splits merge across them all at once
        if gone.contains(&s) {
            continue;
        }
        m.pay(whole + held.len() as u64)?;
        let Ok(made) = draft.merge_faces_across(s, held, cx.doc) else {
            continue;
        };
        for &e in &made.removed {
            gone.insert(e);
            if let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(Edge::shape) {
                lines.push((made.survivor, Cut::over(curve.clone(), *interval)));
            }
        }
        took.push((made.absorbed, made.survivor));
        into.insert(made.absorbed, made.survivor);
    }
    // each ask's faces are followed through every merge
    m.pay(whole + (asks.len() * took.len()) as u64)?;
    let mut floors: BTreeMap<FaceId, Vec<Cut>> = BTreeMap::new();
    for (mut face, cut) in lines {
        while let Some(&next) = into.get(&face) {
            m.pay(1)?;
            face = next;
        }
        floors.entry(face).or_default().push(cut);
    }
    m.stop.check()?;
    Ok(finished(draft, &took, asks, cx).map(|on| PutBack {
        on,
        floors: floors.into_iter().collect(),
        may_go: super::MayGo::Yes,
    }))
}

/// The flat faces beside the edge `a`: planes, and the pieces of `nets`.
fn flat_floors(body: &Brep, nets: &Floors, a: EdgeId) -> Vec<FaceId> {
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    body.edge(a)
        .into_iter()
        .flat_map(Edge::fins)
        .map(|x| x.face)
        .filter(|&f| plane(f) || nets.holds(f))
        .collect()
}

/// Whether the outline `steps` is one circle, all of it in the `i`-th ask.
fn whole_circle(body: &Brep, i: usize, steps: &[Step]) -> bool {
    let circle = |s: &Step| match body.edge(s.edge)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } if s.ask == i => Some((*c, *interval)),
        _ => None,
    };
    let Some((of, _)) = steps.first().and_then(circle) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let axis = Vec3::from(of.frame().z());
    let mut turned = 0.0;
    for s in steps {
        let Some((c, over)) = circle(s) else {
            return false;
        };
        let same = (c.frame().origin() - of.frame().origin()).length() <= zone
            && (c.radius().mm() - of.radius().mm()).abs() <= zone
            && Vec3::from(c.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE;
        if !same {
            return false;
        }
        turned += over.max() - over.min();
    }
    (turned - core::f64::consts::TAU).abs() * of.radius().mm() <= zone
}

/// Whether an edge of `f` is a split of its surface ([`split_at`]).
///
/// # Errors
///
/// A spent budget, a unit for each edge read, and a stop.
fn in_pieces(
    body: &Brep,
    nets: &Floors,
    f: FaceId,
    m: &mut Meter<'_>,
) -> Result<bool, InsertError> {
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        m.pay(1)?;
        if split_at(body, nets, u.record().edge).is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The edge `e` with the two faces it lies between, where they are pieces of one surface
/// ([`crate::split_support::splits_at`]), nets those of one floor of `nets`.
fn split_at<'a>(body: &'a Brep, nets: &Floors, e: EdgeId) -> Option<(Edge<'a>, [FaceId; 2])> {
    let e = body.edge(e)?;
    let sides = between(e)?;
    let [a, b] = sides;
    nets.one_surface(body, a, b).then_some((e, sides))
}

/// The ring between the circular edge `a` and the circle about its axis through `foot`, in the
/// edge's plane.
fn band_to(body: &Brep, a: EdgeId, foot: Point3) -> Option<Swath> {
    let edge = body.edge(a)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let tol = body.resolution().zone().mm();
    let (centre, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let foot = foot - axis * (foot - centre).dot(axis);
    Swath::new(centre, axis, (edge.start().point(), foot), None, tol)
}

/// Whether the split `s`, a line or a circle in the band's plane, enters `band`; so taken where
/// it is another curve.
fn met(band: &Swath, s: Edge<'_>) -> bool {
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return false;
    };
    let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
    let trace = match curve {
        Curve::Line(_) => match band.line(a, b) {
            Some(t) => t,
            None => return false,
        },
        Curve::Circle(c) => {
            let closed = s.start().id() == s.end().id();
            band.circle((c.frame().origin(), c.radius().mm()), [a, m, b], closed)
        }
        _ => return true,
    };
    !matches!(band.met(&trace), Rim::Clear)
}

#[cfg(test)]
mod tests;
