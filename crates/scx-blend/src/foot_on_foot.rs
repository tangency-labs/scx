// Written for solidcorex. Apache-2.0.
//! A foot's blend that runs onto another foot's (row `PF10873`, Brett D97): two bosses on one floor,
//! whose feet are blended so wide that they overlap. Each keeps its own surface, the two meet
//! in the line where those cross, sharp, as they do at every size up to the touch, and the material
//! added is both rings together. The ball is not rolled over the other blend.
//!
//! The crease trim builds that: each foot's whole ring joined to the body ([`crate::crease`],
//! `fill_walls`). What is decided here, in closed form and before a rail is traced, is which blends
//! meet which ([`feet`]): there the rail would run off the floor onto the other blend, or over the
//! other's rail, and the trace would roll the ball on. The plan keeps what each foot meets ([`Beside`]),
//! and the trim takes only those pairs as meeting: a foot elsewhere, or one off its floor for another
//! reason, is read as any other chain.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chain::{Chain, read};
use crate::crease::{SMOOTH, rim_clear, unit};
use crate::fill_past_rim::SQUARE;
use crate::floor_section::{Section as FloorSection, off_floor};
use crate::swath::Swath;
use crate::{BlendAsk, Chamfer, Size, TraceError};

/// Steps of one kind paid for as they are taken, the stop asked every [`Paced::BLOCK`] of them.
#[derive(Default)]
pub(crate) struct Paced {
    since: usize,
}

impl Paced {
    /// How many steps are taken between two looks at the stop.
    pub(crate) const BLOCK: usize = 64;

    /// Pays for `steps` before they are taken.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(crate) fn pay<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        steps: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        budget.charge(steps as u64)?;
        self.since += steps;
        if self.since >= Self::BLOCK {
            self.since = 0;
            stop.check()?;
        }
        Ok(())
    }
}

/// The foot of a boss on a flat floor, blended all the way round.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Foot {
    /// The first edge of its circle.
    edge: EdgeId,
    floor: FaceId,
    /// The circle's centre and radius, and its start.
    centre: Point3,
    radius: f64,
    start: Point3,
    /// The floor's normal, out of the material.
    up: Vec3,
    /// How far from the centre the blend's contact on the floor lies.
    reach: f64,
}

impl Foot {
    /// The foot `chain` blends with `ask`: every edge of it on one circle between a flat floor
    /// outside the circle and a coaxial cylinder or cone, blended by one round or by a chamfer
    /// of two setbacks. `None` for any other.
    fn of(
        body: &Brep,
        chain: &Chain,
        ask: &BlendAsk,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, TraceError> {
        if !chain.is_closed() {
            return Ok(None);
        }
        let mut found: Option<Self> = None;
        for edge in chain.links().iter().flat_map(|l| l.pieces().iter()) {
            let Some(e) = body.edge(edge) else {
                return Ok(None);
            };
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = e.shape()
            else {
                return Ok(None);
            };
            let (centre, radius) = (c.frame().origin(), c.radius().mm());
            let axis = Vec3::from(c.frame().z());
            budget.charge(1)?;
            let read = read(body, edge, interval.mid(), budget, stop)?;
            let flat = |k: usize| {
                read.faces
                    .get(k)
                    .and_then(|f| body.face(*f))
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
            };
            let (floor, [on, wall], up) = match (flat(0), flat(1)) {
                (true, false) => (read.faces[0], read.into, read.n[0]),
                (false, true) => (read.faces[1], [read.into[1], read.into[0]], read.n[1]),
                _ => return Ok(None),
            };
            let stands = read.faces.iter().filter(|f| **f != floor).all(|f| {
                let coaxial = |o: Point3, z: Vec3| {
                    let w = centre - o;
                    z.cross(axis).length() <= SQUARE && (w - z * w.dot(z)).length() <= tol
                };
                match body.face(*f).map(scx_brep::Face::surface) {
                    Some(Surface::Cylinder(s)) => coaxial(s.frame().origin(), s.frame().z().into()),
                    Some(Surface::Cone(s)) => coaxial(s.frame().origin(), s.frame().z().into()),
                    _ => false,
                }
            });
            let (Some(on), Some(wall), Some(up)) = (unit(on), unit(wall), unit(up)) else {
                return Ok(None);
            };
            if !stands || up.cross(axis).length() > SQUARE || on.dot(read.p - centre) <= 0.0 {
                return Ok(None);
            }
            let setback = match (&ask.size, ask.section) {
                (Size::Radius(r), Section::Circle) => {
                    // the ball touches the floor at r / tan of half the angle between the two
                    let half = 0.5 * fmath::atan2(on.cross(wall).length(), on.dot(wall));
                    r.mm() * fmath::cos(half) / fmath::sin(half)
                }
                (Size::Chamfer(Chamfer::Equal(d)), _) => d.mm(),
                (
                    Size::Chamfer(Chamfer::Distances {
                        first,
                        second,
                        along,
                    }),
                    _,
                ) => if *along == floor { first } else { second }.mm(),
                _ => return Ok(None),
            };
            let one = Self {
                edge,
                floor,
                centre,
                radius,
                start: e.start().point(),
                up,
                reach: radius + setback,
            };
            match &found {
                None => found = Some(one),
                Some(f) => {
                    let same = f.floor == floor
                        && (f.centre - centre).length() <= tol
                        && (f.radius - radius).abs() <= tol;
                    if !same {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(found)
    }

    /// The ring its blend's contact runs over by more than the resolution `tol`: a rim outside it is
    /// not run over, nor is one the contact only touches. `None` for a blend of no size.
    fn swath(&self, tol: f64) -> Option<Swath> {
        // the swath takes in what is `tol` past the contact
        let out = unit(self.start - self.centre)?;
        let rail = self.centre + out * (self.reach - 2.0 * tol);
        (self.reach > self.radius + 4.0 * tol)
            .then(|| Swath::new(self.centre, self.up, (self.start, rail), None, tol))
            .flatten()
    }

    /// Whether its ring and `other`'s overlap on their floor by more than the resolution `tol`.
    fn overlaps(&self, other: &Self, tol: f64) -> bool {
        self.floor == other.floor
            && (self.centre - other.centre).length() < self.reach + other.reach - 2.0 * tol
    }

    /// Whether its ring and `other`'s lie apart on their floor by more than the resolution `tol`. Each
    /// blend lies over its ring, between the boss and the contact, so the two blends are apart too.
    fn apart(&self, other: &Self, tol: f64) -> bool {
        self.floor == other.floor
            && (self.centre - other.centre).length() > self.reach + other.reach + 2.0 * tol
    }
}

/// A foot the plan blends, and the other feet's blends it meets.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Beside {
    foot: Foot,
    /// The other chains of the plan whose rings overlap this one's.
    chains: BTreeSet<usize>,
    /// The rims of the floor that end nothing for this blend: the contact lines of the blends it runs
    /// over that are on the body already, and the circles it reaches of the feet of `chains`; each with
    /// all the contact lines that run on from it on the floor, the pieces the blend stays clear of and the
    /// lines of further blends among them. None of those is a side of the floor, which goes on under
    /// each: they are left out of its outline together, since only the sides beside the whole run say
    /// where the floor may end under it, and `section` says whether it does.
    rims: BTreeSet<EdgeId>,
    /// The faces across those of `rims` that it runs over, and the faces beside them: the wall above
    /// such a blend, and the floor's sides under it.
    onto: BTreeSet<FaceId>,
    /// The body's walls just under the floor, where there are `rims`: whether the floor's sides are what they
    /// show under the blends past those is read from it ([`FloorSection::is_told`]).
    section: Option<Arc<FloorSection>>,
}

impl Beside {
    /// Whether it meets another foot's blend, of the plan or on the body.
    pub(crate) fn meets(&self) -> bool {
        !self.chains.is_empty() || !self.rims.is_empty()
    }

    /// Whether what it has to do with the foot `other` of the plan is known from their rings: the two
    /// meet (`chain`, `other`'s, is one of those it overlaps), or lie apart on one floor.
    pub(crate) fn settled(&self, chain: usize, other: &Self, tol: f64) -> bool {
        self.chains.contains(&chain) || self.foot.apart(&other.foot, tol)
    }

    /// The rims of the floor that end nothing for it.
    pub(crate) const fn rims(&self) -> &BTreeSet<EdgeId> {
        &self.rims
    }

    /// The faces it runs onto past them, and those beside.
    pub(crate) const fn onto(&self) -> &BTreeSet<FaceId> {
        &self.onto
    }

    /// The body's walls just under the floor.
    pub(crate) fn section(&self) -> Option<&FloorSection> {
        self.section.as_deref()
    }

    /// The first edge of its circle, and its floor.
    pub(crate) const fn at(&self) -> (EdgeId, FaceId) {
        (self.foot.edge, self.foot.floor)
    }
}

/// For each of `chains` (with its ask, and whether it is concave) that blends a boss's foot: what it
/// meets. One that meets another foot's blend, already on the body or one of `chains`
/// ([`Beside::meets`]), is off its floor for the trace, and the crease trim's.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn feet(
    body: &Brep,
    chains: &[(&Chain, Option<&BlendAsk>, bool)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Option<Beside>>, TraceError> {
    let mut paced = Paced::default();
    let mut out: Vec<Option<Beside>> = Vec::with_capacity(chains.len());
    // each foot's edges, by the foot: its own boss's wall is no other blend, however it leans
    let mut owner: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (k, (chain, ask, concave)) in chains.iter().enumerate() {
        let foot = match ask {
            Some(ask) if *concave => match Foot::of(body, chain, ask, tol, budget, stop) {
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                // an edge whose faces are not read is no foot: the trace says why
                Err(_) => None,
                Ok(foot) => foot,
            },
            _ => None,
        };
        if let Some(foot) = &foot {
            for e in chain.links().iter().flat_map(|l| l.pieces().iter()) {
                paced.pay::<TraceError>(1, budget, stop)?;
                owner.insert(e, k);
            }
            on.entry(foot.floor).or_default().push(k);
        }
        out.push(foot.map(|foot| Beside {
            foot,
            chains: BTreeSet::new(),
            rims: BTreeSet::new(),
            onto: BTreeSet::new(),
            section: None,
        }));
    }
    for (floor, feet) in &on {
        for (n, &i) in feet.iter().enumerate() {
            for &j in feet.iter().take(n) {
                paced.pay::<TraceError>(1, budget, stop)?;
                let meet = match (out.get(i), out.get(j)) {
                    (Some(Some(a)), Some(Some(b))) => a.foot.overlaps(&b.foot, tol),
                    _ => false,
                };
                for (a, b) in [(i, j), (j, i)] {
                    if meet && let Some(Some(a)) = out.get_mut(a) {
                        a.chains.insert(b);
                    }
                }
            }
        }
        let mut read = Floor::new(body, *floor, tol, &mut paced, budget, stop)?;
        for &k in feet {
            if let Some(Some(beside)) = out.get_mut(k) {
                read.run_over(k, beside, &owner, &mut paced, budget, stop)?;
            }
        }
    }
    Ok(out)
}

/// A flat floor with feet to blend: its rims, read once for all of them.
struct Floor<'a> {
    body: &'a Brep,
    face: FaceId,
    tol: f64,
    rims: Vec<EdgeId>,
    /// The rims at each vertex.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
    /// The blend across each rim asked of ([`Self::runs_up`]).
    up: BTreeMap<EdgeId, Option<FaceId>>,
    /// Whether each leaning face asked of meets a steeper one over the floor ([`foots_a_wall`]).
    walled: BTreeMap<FaceId, bool>,
    /// The body's walls just under it, read for the first foot that meets another blend.
    section: Option<Arc<FloorSection>>,
}

impl<'a> Floor<'a> {
    fn new(
        body: &'a Brep,
        face: FaceId,
        tol: f64,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, TraceError> {
        let mut rims = Vec::new();
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
            paced.pay::<TraceError>(1, budget, stop)?;
            let e = u.edge();
            rims.push(e.id());
            let [a, b] = e.ends();
            at.entry(a).or_default().push(e.id());
            if b != a {
                at.entry(b).or_default().push(e.id());
            }
        }
        Ok(Self {
            body,
            face,
            tol,
            rims,
            at,
            up: BTreeMap::new(),
            walled: BTreeMap::new(),
            section: None,
        })
    }

    /// Reads what the foot `beside` of the chain `k` runs over: the rims its contact runs past that end
    /// nothing for it, with the other pieces of their lines (a seam parts one), and the faces there.
    fn run_over(
        &mut self,
        k: usize,
        beside: &mut Beside,
        owner: &BTreeMap<EdgeId, usize>,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TraceError> {
        let body = self.body;
        let Some(swath) = beside.foot.swath(self.tol) else {
            return Ok(());
        };
        let mut left: Vec<EdgeId> = Vec::new();
        let mut across: BTreeSet<FaceId> = BTreeSet::new();
        for n in 0..self.rims.len() {
            paced.pay::<TraceError>(1, budget, stop)?;
            let Some(e) = self.rims.get(n).copied() else {
                break;
            };
            if owner.get(&e) == Some(&k)
                || (body.edge(e)).is_none_or(|x| rim_clear(x, &swath, beside.foot.up))
            {
                continue;
            }
            if let Some(g) = self.blend_at(e, beside, owner, paced, budget, stop)?
                && beside.rims.insert(e)
            {
                left.push(e);
                across.insert(g);
            }
        }
        // what runs on from a line reached is no side of the floor either: its other pieces, and the lines
        // of blends that meet that one, which the ring may reach over it with no rim of theirs crossed
        let mut seen: BTreeSet<VertexId> = BTreeSet::new();
        while let Some(e) = left.pop() {
            for v in body.edge(e).map(scx_brep::Edge::ends).into_iter().flatten() {
                if !seen.insert(v) {
                    continue;
                }
                for n in 0..self.at.get(&v).map_or(0, Vec::len) {
                    paced.pay::<TraceError>(1, budget, stop)?;
                    let Some(x) = self.at.get(&v).and_then(|es| es.get(n)).copied() else {
                        break;
                    };
                    if owner.get(&x) != Some(&k)
                        && !beside.rims.contains(&x)
                        && (self.blend_at(x, beside, owner, paced, budget, stop)?).is_some()
                    {
                        beside.rims.insert(x);
                        left.push(x);
                    }
                }
            }
        }
        for g in across {
            beside.onto.insert(g);
            for u in body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                paced.pay::<TraceError>(1, budget, stop)?;
                for x in u.edge().fins() {
                    paced.pay::<TraceError>(1, budget, stop)?;
                    beside.onto.insert(x.face);
                }
            }
        }
        if beside.rims.is_empty() {
            return Ok(());
        }
        if self.section.is_none() {
            let on = (beside.foot.centre, beside.foot.up);
            // how far the circle's centre lies off the floor it stands on
            let off = match body.face(self.face).map(scx_brep::Face::surface) {
                Some(Surface::Plane(p)) => off_floor(p, on.0),
                _ => f64::INFINITY,
            };
            let by = (off, self.tol);
            let read = FloorSection::under::<TraceError>(body, on, by, paced, budget, stop)?;
            self.section = Some(Arc::new(read));
        }
        beside.section.clone_from(&self.section);
        Ok(())
    }

    /// The face across the rim `e` that ends nothing for the foot `beside`: the wall of a foot of the
    /// plan it meets (a ring that reaches the other's circle meets the other ring there, as it does
    /// where that one was blended before), or a blend on the body ([`Self::runs_up`]).
    fn blend_at(
        &mut self,
        e: EdgeId,
        beside: &Beside,
        owner: &BTreeMap<EdgeId, usize>,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, TraceError> {
        if owner.get(&e).is_some_and(|c| beside.chains.contains(c)) {
            for x in self.body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                paced.pay::<TraceError>(1, budget, stop)?;
                if x.face != self.face {
                    return Ok(Some(x.face));
                }
            }
            return Ok(None);
        }
        if let Some(known) = self.up.get(&e) {
            return Ok(*known);
        }
        let found = self.runs_up(e, paced, budget, stop)?;
        self.up.insert(e, found);
        Ok(found)
    }

    /// The face the floor runs on up into across its edge `e`, where all of that face beside `e`
    /// lies over the floor's plane on the air's side, and the material under it: another foot's blend, or a wall's.
    /// A round's is a torus or a cylinder that touches the plane along `e`; a chamfer's a cone about a line
    /// square to the plane, or a plane, leaning away from the floor, and running on into a steeper wall at its top
    /// ([`foots_a_wall`]). `None` for any other: a wall is no blend of its foot, square to the floor or leaning
    /// (a drafted boss whose foot is sharp).
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn runs_up(
        &mut self,
        e: EdgeId,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, TraceError> {
        let (body, f, tol) = (self.body, self.face, self.tol);
        let Some(EdgeShape::Curve { interval, .. }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        paced.pay::<TraceError>(1, budget, stop)?;
        let read = match read(body, e, interval.mid(), budget, stop) {
            Ok(read) => read,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => return Ok(None),
        };
        let ([n0, n1], [b0, b1]) = (read.n, read.into);
        let (up, g, there, into, away) = match read.faces {
            [a, g] if a == f => (n0, g, n1, b1, b0),
            [g, b] if b == f => (n1, g, n0, b0, b1),
            _ => return Ok(None),
        };
        let square = |a: Vec3| a.dot(up).abs() <= SQUARE;
        let along = |a: Vec3| a.cross(up).length() <= SQUARE;
        let over = |c: Point3| (c - read.p).dot(up);
        let Some(surface) = body.face(g).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        // it touches the plane from above, the material under it, and goes on away from `f`
        let smooth = there.dot(up) > 0.0
            && there.cross(up).length() <= SMOOTH * there.length() * up.length()
            && into.dot(away) < 0.0;
        let leans = into.dot(up) > SMOOTH && there.dot(up) > SMOOTH;
        let rises = match surface {
            Surface::Torus(t) => {
                smooth
                    && along(t.frame().z().into())
                    && (over(t.frame().origin()) - t.minor().mm()).abs() <= tol
            }
            Surface::Cylinder(c) => {
                smooth
                    && square(c.frame().z().into())
                    && (over(c.frame().origin()) - c.radius().mm()).abs() <= tol
            }
            Surface::Cone(c) => {
                leans
                    && along(c.frame().z().into())
                    && self.foots(g, (read.p, up), paced, budget, stop)?
            }
            Surface::Plane(_) => leans && self.foots(g, (read.p, up), paced, budget, stop)?,
            _ => false,
        };
        Ok(rises.then_some(g))
    }

    /// [`foots_a_wall`] for this floor, each face read once.
    fn foots(
        &mut self,
        g: FaceId,
        floor: (Point3, Vec3),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        if let Some(known) = self.walled.get(&g) {
            return Ok(*known);
        }
        let found = foots_a_wall(self.body, g, floor, self.tol, paced, budget, stop)?;
        self.walled.insert(g, found);
        Ok(found)
    }
}

/// Whether the leaning face `g` meets a steeper one across a level rim above the plane through
/// `floor`'s point square to its direction: a chamfer does, the boss's wall. The wall of a boss whose
/// foot is sharp ends at the boss's top.
fn foots_a_wall(
    body: &Brep,
    g: FaceId,
    floor: (Point3, Vec3),
    tol: f64,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (on, up) = floor;
    let height = |p: Point3| (p - on).dot(up);
    // how flat a face lies: 0 for a wall square to the floor, 1 for one along it
    let flat = |f: FaceId| match body.face(f)?.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.frame().z()).dot(up).abs()),
        Surface::Cylinder(c) => {
            (Vec3::from(c.frame().z()).cross(up).length() <= SQUARE).then_some(0.0)
        }
        Surface::Cone(c) => (Vec3::from(c.frame().z()).cross(up).length() <= SQUARE)
            .then(|| fmath::sin(c.half_angle().abs())),
        _ => None,
    };
    let (Some(face), Some(own)) = (body.face(g), flat(g)) else {
        return Ok(false);
    };
    for u in face.uses() {
        paced.pay::<TraceError>(1, budget, stop)?;
        let rim = u.edge();
        let level = match rim.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => Vec3::from(c.frame().z()).cross(up).length() <= SQUARE,
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } => (height(rim.start().point()) - height(rim.end().point())).abs() <= tol,
            _ => false,
        };
        if level
            && height(rim.start().point()) > tol
            && rim
                .fins()
                .any(|x| x.face != g && flat(x.face).is_some_and(|f| f < own - SMOOTH))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made;

    use super::*;

    const TOL: f64 = 1e-5;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// A plate with `posts` square posts along its far side, 4 rims each, and the bosses R 10 and
    /// 7.5, 30 apart, with their feet.
    fn floor(posts: u32) -> (Brep, [EdgeId; 2]) {
        let doc = Document::default();
        let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X);
        let plate = [200.0, 120.0, 10.0].map(mm);
        let mut body = made::block(&at(-40.0, -30.0, 0.0).unwrap(), plate, &doc)
            .unwrap()
            .body;
        let mut join = |more: Brep| {
            body = with_cx(|cx| boolean(&body, &more, BooleanOp::Union, cx))
                .unwrap()
                .body;
        };
        for k in 0..posts {
            let on = at(-38.0 + 4.0 * f64::from(k), 80.0, 10.0).unwrap();
            join(
                made::block(&on, [2.0, 2.0, 5.0].map(mm), &doc)
                    .unwrap()
                    .body,
            );
        }
        for (x, r) in [(-15.0, 10.0), (15.0, 7.5)] {
            let on = at(x, 0.0, 10.0).unwrap();
            join(made::cylinder(&on, mm(r), mm(20.0), &doc).unwrap().body);
        }
        let feet = [circle(&body, 10.0), circle(&body, 7.5)];
        (body, feet)
    }

    /// The circle of radius `r` on the plate's top.
    fn circle(body: &Brep, r: f64) -> EdgeId {
        let found = body.edges().find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.radius().mm() - r).abs() < 1e-9
                    && (c.frame().origin().z - 10.0).abs() < 1e-9)
        });
        found.unwrap().id()
    }

    /// `body` with its edge `e` in `arcs` arcs, a power of 2.
    fn split(mut body: Brep, e: EdgeId, arcs: usize) -> Brep {
        let mut all = vec![e];
        while all.len() < arcs {
            for e in all.clone() {
                let Some(EdgeShape::Curve { interval, .. }) =
                    body.edge(e).map(scx_brep::Edge::shape)
                else {
                    panic!("{e:?}");
                };
                let t = interval.mid();
                let split = with_cx(|cx| scx_local::split_edge(&body, e, t, cx)).unwrap();
                let scx_local::SplitAt::Made { edge, .. } = split.at else {
                    panic!("{e:?} is not split");
                };
                all.push(edge);
                body = split.done.body;
            }
        }
        body
    }

    fn ask(edges: &[EdgeId], r: f64) -> BlendAsk {
        BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }
    }

    /// [`feet`] of `asks`, and what it cost.
    fn read_feet(
        body: &Brep,
        asks: &[BlendAsk],
        limit: u64,
        stop: &Stop,
    ) -> (Result<Vec<Option<Beside>>, TraceError>, u64) {
        let chains: Vec<Chain> = asks
            .iter()
            .map(|a| Chain::new(body, &a.edges).unwrap())
            .collect();
        let of: Vec<_> = (chains.iter().zip(asks))
            .map(|(c, a)| (c, Some(a), true))
            .collect();
        let mut budget = Budget::new(limit);
        let got = feet(body, &of, TOL, &mut budget, stop);
        (got, budget.used())
    }

    /// The body with the first foot rounded 5 already, its contact line in `arcs` arcs.
    fn first_rounded(posts: u32, arcs: usize) -> (Brep, BlendAsk) {
        let (body, [a, b]) = floor(posts);
        let opts = crate::BlendOptions::default();
        let done = with_cx(|cx| crate::blend_with(&body, &[ask(&[a], 5.0)], &opts, cx)).unwrap();
        let line = circle(&done.done.body, 15.0);
        (split(done.done.body, line, arcs), ask(&[b], 9.0))
    }

    /// Rims that have nothing to do with a foot are read once for the floor and once for each foot, and
    /// each is paid for.
    #[test]
    fn a_rim_that_is_missed_is_paid_for_once() {
        let cost = |posts: u32| {
            let (body, [a, b]) = floor(posts);
            let asks = [ask(&[a], 2.0), ask(&[b], 2.0)];
            let (got, used) = read_feet(&body, &asks, u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert!(got.iter().flatten().count() == 2 && !got.iter().flatten().any(Beside::meets));
            used
        };
        assert_eq!(cost(24) - cost(8), 16 * 4 * 3);
    }

    /// A stop set while no rim is met is seen within a block of them.
    #[test]
    fn a_stop_is_seen_among_misses() {
        let (body, [a, _]) = floor(24);
        let chain = Chain::new(&body, &[a]).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let foot = Foot::of(&body, &chain, &ask(&[a], 2.0), TOL, &mut budget, &stop);
        let foot = foot.unwrap().unwrap();
        let mut beside = Beside {
            foot,
            chains: BTreeSet::new(),
            rims: BTreeSet::new(),
            onto: BTreeSet::new(),
            section: None,
        };
        let mut paced = Paced::default();
        let mut on = Floor::new(&body, foot.floor, TOL, &mut paced, &mut budget, &stop).unwrap();
        stop.set();
        let owner = BTreeMap::from([(a, 0)]);
        let (mut paced, before) = (Paced::default(), budget.used());
        let got = on.run_over(0, &mut beside, &owner, &mut paced, &mut budget, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        assert_eq!(budget.used() - before, Paced::BLOCK as u64);
    }

    /// The contact line of another foot's blend is found behind many rims that are none, every piece of it,
    /// the ones the blend stays clear of too; a grant one short of the cost is spent, whichever step
    /// that falls on.
    #[test]
    fn a_blend_behind_many_rims_is_found_whole() {
        for arcs in [1, 16] {
            let (body, b) = first_rounded(24, arcs);
            let asks = [b];
            let (got, used) = read_feet(&body, &asks, u64::MAX, &Stop::new());
            let got = got.unwrap();
            let beside = got.first().unwrap().as_ref().unwrap();
            assert!(beside.meets() && beside.chains.is_empty());
            assert_eq!(beside.rims.len(), arcs);
            let floor = body.face(beside.foot.floor).unwrap();
            let misses = floor.uses().map(|u| u.edge().id());
            let first = misses.take_while(|e| !beside.rims.contains(e)).count();
            assert!(first >= 96, "found after {first}");
            for limit in 0..used {
                let (short, _) = read_feet(&body, &asks, limit, &Stop::new());
                assert!(matches!(short, Err(TraceError::Exhausted(_))), "{limit}");
            }
            assert_eq!(read_feet(&body, &asks, used, &Stop::new()).0.unwrap(), got);
        }
    }

    /// Twice the arcs in the other foot's line cost about twice as much, not four times.
    #[test]
    fn a_long_split_line_is_read_once() {
        let cost = |arcs: usize| {
            let (body, b) = first_rounded(0, arcs);
            let (got, used) = read_feet(&body, &[b], u64::MAX, &Stop::new());
            assert!(got.unwrap().iter().flatten().all(|f| f.rims.len() == arcs));
            used
        };
        let (short, long) = (cost(16), cost(32));
        assert!(long <= 2 * short, "{short} then {long}");
    }

    /// Three feet on one floor: only the two whose rings overlap are a pair; the third is known to lie
    /// apart from both.
    #[test]
    fn only_the_feet_that_overlap_are_a_pair() {
        let (mut body, [a, b]) = floor(0);
        let doc = Document::default();
        let on = Frame::new(Point3::new(70.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let more = made::cylinder(&on, mm(5.0), mm(20.0), &doc).unwrap().body;
        body = with_cx(|cx| boolean(&body, &more, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let c = body.edges().find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if c.frame().origin().distance(Point3::new(70.0, 0.0, 10.0)) < 1e-9)
        });
        let asks = [ask(&[c.unwrap().id()], 9.0), ask(&[a], 5.0), ask(&[b], 9.0)];
        let (got, _) = read_feet(&body, &asks, u64::MAX, &Stop::new());
        let got: Vec<Beside> = got.unwrap().into_iter().flatten().collect();
        let [c, a, b] = got.as_slice() else {
            panic!("{got:?}");
        };
        assert!(!c.meets() && a.meets() && b.meets());
        assert_eq!(a.chains, BTreeSet::from([2]));
        assert_eq!(b.chains, BTreeSet::from([1]));
        assert!(c.settled(1, a, TOL) && c.settled(2, b, TOL) && a.settled(2, b, TOL));
    }

    /// Two feet that meet, each in `arcs` arcs, and a square post between them and the plate's end, its foot
    /// asked last where `post`.
    fn long_feet(arcs: usize, post: bool) -> (Brep, Vec<BlendAsk>) {
        let (mut body, [a, b]) = floor(1);
        let mut asks = Vec::new();
        for (e, r) in [(a, 5.0), (b, 9.0)] {
            let known: BTreeSet<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
            body = split(body, e, arcs);
            let new = body.edges().map(scx_brep::Edge::id);
            let own: Vec<EdgeId> = new.filter(|x| *x == e || !known.contains(x)).collect();
            assert_eq!(own.len(), arcs);
            asks.push(ask(&own, r));
        }
        if post {
            let on =
                |p: Point3| (p.z - 10.0).abs() < 1e-9 && p.y > 79.0 && p.y < 83.0 && p.x < -35.0;
            let feet = body.edges();
            let feet = feet.filter(|e| on(e.start().point()) && on(e.end().point()));
            let feet: Vec<EdgeId> = feet.map(scx_brep::Edge::id).collect();
            assert_eq!(feet.len(), 4);
            asks.push(ask(&feet, 0.25));
        }
        (body, asks)
    }

    /// What the trim reads of `asks`: the first chain near each foot off its floor, and the cost.
    fn read_near(
        body: &Brep,
        plan: &crate::Plan,
        limit: u64,
        stop: &Stop,
    ) -> (Result<Vec<Option<usize>>, crate::InsertError>, u64) {
        use crate::crease::{Links, Named};
        let (mut budget, mut paced) = (Budget::new(limit), Paced::default());
        let mut read = || {
            let named = Named::of(plan, &mut paced, &mut budget, stop)?;
            let mut links = Links::of(body, plan, &named, &mut paced, &mut budget, stop)?;
            let mut found = Vec::new();
            for o in plan.overflows() {
                if let crate::Overflow::Off { chain, edge, face } = o {
                    let at = (*chain, *edge, *face);
                    let near =
                        links.near(plan, at, (true, TOL, None), &mut paced, &mut budget, stop)?;
                    found.push(near);
                }
            }
            Ok(found)
        };
        let got = read();
        (got, budget.used())
    }

    /// The trim's search for another chain on a foot's floor, over feet in many arcs: none is near two
    /// feet that meet, a third chain is found behind them, twice the arcs cost at most about twice as
    /// much, a stop is seen within a block, and every short grant is spent.
    #[test]
    fn the_trim_reads_long_feet_once() {
        let planned = |arcs: usize, post: bool| {
            let (body, asks) = long_feet(arcs, post);
            let plan = crate::plan::plan(
                &body,
                &asks,
                mm(TOL),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            (body, plan.unwrap())
        };
        let read = |arcs: usize, post: bool| {
            let (body, plan) = planned(arcs, post);
            let (got, used) = read_near(&body, &plan, u64::MAX, &Stop::new());
            (got.unwrap(), used)
        };
        assert_eq!(read(1, false).0, [None, None]);
        assert_eq!(read(1, true).0, [Some(2), Some(2)]);
        let ((few, short), (many, long)) = (read(16, true), read(32, true));
        assert_eq!((few, many), (vec![Some(2); 2], vec![Some(2); 2]));
        assert!(long <= 2 * short, "{short} then {long}");

        let (body, plan) = planned(32, false);
        let (got, used) = read_near(&body, &plan, u64::MAX, &Stop::new());
        assert_eq!(got.unwrap(), [None, None]);
        for limit in 0..used {
            let (short, _) = read_near(&body, &plan, limit, &Stop::new());
            assert!(
                matches!(short, Err(crate::InsertError::Exhausted(_))),
                "{limit}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, used) = read_near(&body, &plan, u64::MAX, &stop);
        assert!(
            matches!(stopped, Err(crate::InsertError::Stopped)),
            "{stopped:?}"
        );
        assert!(used <= Paced::BLOCK as u64, "{used}");
    }
}
