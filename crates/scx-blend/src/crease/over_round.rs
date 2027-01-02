// Written for solidcorex. Apache-2.0.

//! A round that passes onto an earlier, smaller round beside it (row `PF12262`).
//!
//! The upright edge of a block is rounded, then the edge across the same wall. The wall runs on
//! smoothly into the first round. A ball smaller than that round rolls on over it. One of its
//! radius or larger does not fit in it: it can touch the wall's plane carried on, never the first
//! round. The body is then the one both rounds leave, whichever was made first: the part less the
//! second round's region, that round and the first one trimmed at the crease where they cross.
//!
//! [`read`] tells this from the geometry before anything is built: the wall is a plane, the edge
//! over which it runs on is straight, the face beyond a cylinder tangent to the wall at both ends of
//! that edge, its axis on the ball's side, its radius no more than the ball's by more than the
//! approximation resolution. The region is cut on the end face's plane ([`super::line_cap`]): the wall's own edge with the end face stops at the
//! first round, short of where the rail comes to that plane.
//!
//! **Left refused.** A wall the round takes whole: no contact line is left on it, and the size is
//! too large for it ([`wall_gone`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{AxialRange, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Surface};

use super::{Round, passed, section, unit};
use crate::crease::Nets;
use crate::flat::Flats;
use crate::foot_on_foot::Paced;
use crate::{Bend, BlendAsk, InsertError, Overflow, Plan};

/// A smooth edge of a round's support the crease trim has an answer for.
#[derive(Debug, Clone, Copy)]
pub(super) struct Beside {
    /// The edge.
    pub(super) edge: EdgeId,
    /// The support, by its place in [`Round::faces`].
    k: usize,
    /// Where the face beyond is a round the ball does not fit in: a point of the edge, and the
    /// direction on the support out over it. `None` where the round's band stays clear of the edge.
    over: Option<(Point3, Vec3)>,
    /// Whether the band passes the edge beside the rounded edge itself, not only past its ends.
    within: bool,
}

impl Beside {
    /// Whether `q`, on the support `k`, lies over this edge on an earlier round the ball does not
    /// fit in.
    pub(super) fn holds(&self, k: usize, q: Point3, tol: f64) -> bool {
        self.k == k && self.over.is_some_and(|(at, out)| (q - at).dot(out) >= -tol)
    }
}

/// The smooth edges of the faces asked for, each face read once however many rounds stand on it.
#[derive(Default)]
pub(super) struct Smooth {
    /// Every edge of a face over which it runs on smoothly ([`passed::runs_on`]).
    any: BTreeMap<FaceId, Vec<EdgeId>>,
    /// The first two of those onto a cylinder or a net: enough to tell one other than a given edge.
    onto: BTreeMap<FaceId, Vec<EdgeId>>,
}

impl Smooth {
    /// The edges over which `face` runs on smoothly.
    fn any(
        &mut self,
        body: &Brep,
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<&[EdgeId], InsertError> {
        if let Entry::Vacant(at) = self.any.entry(face) {
            let mut found = Vec::new();
            for x in edges_of(body, face, budget, stop)? {
                if passed::runs_on(body, x, budget, stop)? {
                    found.push(x);
                }
            }
            at.insert(found);
        }
        Ok(self.any.get(&face).map_or(&[], Vec::as_slice))
    }

    /// Whether `face` runs on smoothly into a cylinder or a net over an edge other than `edge`.
    fn onto_round(
        &mut self,
        body: &Brep,
        (face, edge): (FaceId, EdgeId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if let Entry::Vacant(at) = self.onto.entry(face) {
            let round = |g: &FaceId| {
                *g != face
                    && matches!(
                        body.face(*g).map(scx_brep::Face::surface),
                        Some(Surface::Cylinder(_) | Surface::Nurbs(_))
                    )
            };
            let mut found = Vec::new();
            for x in edges_of(body, face, budget, stop)? {
                if body.edge_face_pair(x).is_some_and(|p| p.iter().any(round))
                    && passed::runs_on(body, x, budget, stop)?
                {
                    found.push(x);
                    if found.len() == 2 {
                        break;
                    }
                }
            }
            at.insert(found);
        }
        let found = self.onto.get(&face);
        Ok(found.is_some_and(|xs| xs.iter().any(|x| *x != edge)))
    }
}

/// The smooth edges of the supports of `r` the trim has an answer for ([`Beside`]): of a constant
/// round along a straight edge between two planes, the straight ones its band stays clear of, and those onto a
/// round its ball does not fit in. None of a support the round takes whole; then the second is the
/// part of its size at which the contact line reaches that support's far side, and the radius of the
/// largest such round.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn read(
    body: &Brep,
    r: &Round,
    (flats, smooth): (&mut Flats, &mut Smooth),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<Beside>, Option<[f64; 2]>), InsertError> {
    let none = || Ok((Vec::new(), None));
    let Some((centre, _)) = r.circle else {
        return none();
    };
    if r.turned.is_some() || r.taper.is_some() || r.walled() {
        return none();
    }
    let Some(e) = body.edge(r.edge) else {
        return none();
    };
    let tol = cx.doc.resolution().approx().mm();
    let length = (e.end().point() - e.start().point()).length();
    let (mut out, mut gone, mut paced) = (Vec::new(), None, Paced::default());
    for (k, (&face, foot)) in r.faces.iter().zip(r.feet).enumerate() {
        let (Some(across), Some(plane)) =
            (unit(foot), flats.plane(body, face, r.chain, budget, cx)?)
        else {
            continue;
        };
        let reach = foot.length();
        let up = Vec3::from(plane.frame().z());
        // the plane's normal on the ball's side
        let rise = centre.dot(up);
        let up = if rise < 0.0 { -up } else { up };
        let ball = rise.abs();
        let (mut here, mut widest, mut slants) = (Vec::new(), 0.0_f64, false);
        for &x in smooth.any(body, face, budget, cx.stop)? {
            paced.pay::<InsertError>(1, budget, cx.stop)?;
            if x == r.edge {
                continue;
            }
            let Some(edge) = body.edge(x) else { continue };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if !straight(curve, *interval, tol, &mut paced, budget, cx.stop)? {
                continue;
            }
            let ends = [edge.start().point(), edge.end().point()];
            let at = ends.map(|p| [(p - r.start).dot(r.dir), (p - r.start).dot(across)]);
            if at.iter().all(|p| p[1] > reach + tol) {
                here.push(Beside {
                    edge: x,
                    k,
                    over: None,
                    within: false,
                });
                continue;
            }
            let beyond = body
                .edge_face_pair(x)
                .and_then(|p| p.into_iter().find(|g| *g != face));
            let Some(radius) = beyond_radius(body, beyond, ends, up, tol, budget, cx)? else {
                continue;
            };
            if radius > ball + tol {
                continue;
            }
            widest = widest.max(radius);
            slants |= (at[0][1] - at[1][1]).abs() > tol;
            let Some(out) = outward(body, face, ends, up, tol, budget, cx.stop)? else {
                continue;
            };
            here.push(Beside {
                edge: x,
                k,
                over: Some((ends[0], out)),
                within: enters(at, length, reach, tol),
            });
        }
        // nothing of the support is left beside the round
        if here.iter().any(|b| b.over.is_some()) {
            let far = farthest(body, face, r.start, across, tol, budget, cx.stop)?;
            if far.is_none_or(|far| far <= reach + tol) {
                // a strip of one width beside the round is used up along its whole length at once:
                // its own fit names that
                let part = far.filter(|_| slants && gone.is_none());
                gone = part.map(|far| [far / reach, widest]).or(gone);
                continue;
            }
        }
        out.append(&mut here);
    }
    Ok((out, gone))
}

/// Whether `curve` is a straight line over `interval`, within `tol`, each stored pole paid for as it
/// is read.
fn straight(
    curve: &Curve,
    interval: Extent1d,
    tol: f64,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let line =
        curve.line_within_paid(interval, tol, || paced.pay::<InsertError>(1, budget, stop))?;
    Ok(line.is_some())
}

/// The rounds of a plan as [`Trims::part_left`] asks for them.
struct Index {
    /// The round of each chain, by its place; `None` for a chain of several.
    of: BTreeMap<usize, Option<usize>>,
    /// The rounded edge at each vertex; `None` where several end.
    at: BTreeMap<VertexId, Option<EdgeId>>,
}

impl Index {
    /// Reads `rounds` once, each paid for.
    fn read(
        rounds: &[Round],
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let (mut of, mut at) = (BTreeMap::new(), BTreeMap::new());
        for (i, r) in rounds.iter().enumerate() {
            paced.pay::<InsertError>(1, budget, stop)?;
            of.entry(r.chain)
                .and_modify(|one| *one = None)
                .or_insert(Some(i));
            for v in r.ends {
                at.entry(v)
                    .and_modify(|one| {
                        if *one != Some(r.edge) {
                            *one = None;
                        }
                    })
                    .or_insert(Some(r.edge));
            }
        }
        Ok(Self { of, at })
    }
}

/// Which pairs of a plan's rounds are trimmed where they cross. The rounds are read once, when the
/// first pair is asked for.
pub(super) struct Trims<'a> {
    body: &'a Brep,
    rounds: &'a [Round],
    tol: f64,
    index: Option<Index>,
}

impl<'a> Trims<'a> {
    pub(super) const fn new(body: &'a Brep, rounds: &'a [Round], tol: f64) -> Self {
        Self {
            body,
            rounds,
            tol,
            index: None,
        }
    }

    /// Whether the constant rounds of the two `chains`, each along one straight edge of the plane
    /// `face` and at no corner, leave part of the face past both contact lines. The body is then the
    /// part less both regions, the two rounds trimmed where they cross. Where nothing is left the two
    /// meet over the face, which their regions do not build.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn part_left(
        &mut self,
        chains: [usize; 2],
        face: FaceId,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        Ok(self.left(chains, face, paced, budget, stop)? == Some(true))
    }

    /// The other face of the one round of `chain`, off `face`; `None` where the chain has several.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn beside(
        &mut self,
        chain: usize,
        face: FaceId,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        paced.pay::<InsertError>(1, budget, stop)?;
        let index = match self.index.take() {
            Some(index) => index,
            None => Index::read(self.rounds, paced, budget, stop)?,
        };
        let own = index.of.get(&chain).copied().flatten();
        self.index = Some(index);
        let round = own.and_then(|i| self.rounds.get(i));
        Ok(round.and_then(|r| match r.faces {
            [a, b] if a == face => Some(b),
            [a, b] if b == face => Some(a),
            _ => None,
        }))
    }

    /// [`Self::part_left`]: `None` where that is not told, of rounds that are not such, and where nothing was
    /// found but the face is no plane or has an edge that is not straight.
    ///
    /// What two half planes leave of a face reaches its boundary, so its straight edges are asked; a
    /// part that reaches only a curved edge is not found.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn left(
        &mut self,
        chains: [usize; 2],
        face: FaceId,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, InsertError> {
        let (body, rounds, tol) = (self.body, self.rounds, self.tol);
        let index = match self.index.take() {
            Some(index) => index,
            None => Index::read(rounds, paced, budget, stop)?,
        };
        let index = self.index.insert(index);
        let mut sides = Vec::new();
        for chain in chains {
            paced.pay::<InsertError>(1, budget, stop)?;
            let own = index.of.get(&chain).copied().flatten();
            let Some(r) = own.and_then(|i| rounds.get(i)) else {
                return Ok(None);
            };
            let alone = (r.ends.iter()).all(|v| index.at.get(v) == Some(&Some(r.edge)));
            let plain =
                r.circle.is_some() && r.turned.is_none() && r.taper.is_none() && !r.walled();
            let foot = r.faces.iter().position(|f| *f == face);
            let foot = foot.and_then(|k| r.feet.get(k)).copied();
            let (true, true, Some(foot)) = (alone, plain, foot) else {
                return Ok(None);
            };
            let Some(across) = unit(foot) else {
                return Ok(None);
            };
            sides.push((r.start, across, foot.length() + tol));
        }
        // whether every edge of the plane was read
        let mut all = (body.face(face)).is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
        for x in edges_of(body, face, budget, stop)? {
            let shape = body.edge(x).map(|e| (e, e.shape()));
            let Some((e, EdgeShape::Curve { curve, interval })) = shape else {
                all = false;
                continue;
            };
            if !straight(curve, *interval, tol, paced, budget, stop)? {
                all = false;
                continue;
            }
            let (a, b) = (e.start().point(), e.end().point());
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            for &(at, across, reach) in &sides {
                // past the contact line where `past + s * step >= 0`
                let past = (a - at).dot(across) - reach;
                let step = (b - a).dot(across);
                if step > 0.0 {
                    lo = lo.max(-past / step);
                } else if step < 0.0 {
                    hi = hi.min(-past / step);
                } else if past < 0.0 {
                    hi = -1.0;
                }
            }
            if (hi - lo) * (b - a).length() > tol {
                return Ok(Some(true));
            }
        }
        Ok(all.then_some(false))
    }
}

/// The edges of `face`, each once and paid for.
fn edges_of(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut out = BTreeSet::new();
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        stop.check()?;
        budget.charge(1)?;
        out.insert(u.record().edge);
    }
    Ok(out)
}

/// The radius of the cylinder `beyond` lies on (a net proved one over its face too), tangent along the
/// straight edge between `ends` to the plane whose normal is `up`, its axis on that side
/// ([`tangent_along`]); `None` for any other face.
fn beyond_radius(
    body: &Brep,
    beyond: Option<FaceId>,
    ends: [Point3; 2],
    up: Vec3,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let Some(f) = beyond.and_then(|g| body.face(g)) else {
        return Ok(None);
    };
    // a net may stand off the cylinder it is proved to be by as much again
    let (wall, allowed) = match f.surface() {
        s @ Surface::Cylinder(_) => (Some(s.clone()), tol),
        Surface::Nurbs(_) if cx.promotes() => match Accuracy::new(Length::from_mm(tol)) {
            Some(acc) => {
                crate::flat::pay_wall(f, budget, cx.stop)?;
                (crate::flat::whole_wall(f, acc, budget, cx.stop)?, 2.0 * tol)
            }
            None => return Ok(None),
        },
        _ => return Ok(None),
    };
    let Some(Surface::Cylinder(cy)) = wall else {
        return Ok(None);
    };
    Ok(tangent_along(&cy, ends, up, allowed).then(|| cy.radius().mm()))
}

/// Whether `cy` is tangent to the plane whose unit normal is `up` along the whole segment between
/// `ends` in that plane, its axis on that side: at both ends the way square from the axis to the
/// segment is the radius along `up`, within `allowed`. It changes linearly between them, so it is
/// so all along, and the axis runs along the segment. How the faces meet at the edge's middle
/// ([`passed::runs_on`]) does not say it: an axis turned about `up` there meets the same.
fn tangent_along(cy: &Cylinder, ends: [Point3; 2], up: Vec3, allowed: f64) -> bool {
    let axis = Vec3::from(cy.frame().z());
    ends.into_iter().all(|at| {
        let from = cy.frame().origin() - at;
        let off = from - axis * from.dot(axis);
        (off - up * cy.radius().mm()).length() <= allowed
    })
}

/// The direction on the support out over its straight edge between `ends`, away from the face:
/// all of the face lies on the other side of the edge's line, else `None`.
fn outward(
    body: &Brep,
    face: FaceId,
    ends: [Point3; 2],
    up: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let Some(side) = unit((ends[1] - ends[0]).cross(up)) else {
        return Ok(None);
    };
    for out in [side, -side] {
        if farthest(body, face, ends[0], out, tol, budget, stop)?.is_some_and(|far| far <= tol) {
            return Ok(Some(out));
        }
    }
    Ok(None)
}

/// How far the edges of `face` reach from `at` along the unit direction `along`, at most; `None`
/// where that is not read.
fn farthest(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let mut range = along
        .normalized()
        .and_then(|u| AxialRange::new(at, u, 0.25 * tol));
    for x in edges_of(body, face, budget, stop)? {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        range = range.and_then(|mut r| r.add(curve, *interval).map(|()| r));
    }
    let Some(range) = range else {
        return Ok(None);
    };
    match range.outward(budget, stop) {
        Ok(found) => Ok(found.map(|[_, far]| far)),
        Err(scx_curve::CurveError::Exhausted(x)) => Err(x.into()),
        Err(scx_curve::CurveError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the segment between `at` (each along the rounded edge and across from it) comes nearer
/// than `reach` beside the edge's own `length`, by `tol`. One that only stands at an end of the edge,
/// where the round stops, does not.
fn enters(at: [[f64; 2]; 2], length: f64, reach: f64, tol: f64) -> bool {
    let [a, b] = at;
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let step = [b[0] - a[0], b[1] - a[1]];
    // each bound as `s * step <= room`
    for (step, room) in [
        (step[0], length - tol - a[0]),
        (-step[0], a[0] - tol),
        (step[1], reach + tol - a[1]),
    ] {
        if step == 0.0 {
            if room < 0.0 {
                return false;
            }
        } else if step > 0.0 {
            hi = hi.min(room / step);
        } else {
            lo = lo.max(room / step);
        }
    }
    lo <= hi
}

/// What [`passes`] finds of a plan.
#[derive(Default)]
struct Found {
    /// The first round that passes onto an earlier one its ball does not fit in.
    over: Option<Overflow>,
    /// The first such round that takes the wall between them whole, and the size up to which it
    /// does not ([`wall_gone`]).
    gone: Option<(EdgeId, f64)>,
}

/// The first round of `plan` that passes onto an earlier round its ball does not fit in, beside
/// its own edge ([`read`]), as the overflow the crease trim is entered with; `None` where there is
/// none, a chain is not one convex constant round along one edge, or two meet at a corner.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF12262: on a plan of single convex rounds between planes, the joins of the edges of their
// supports whose face beyond is a cylinder or a net, each support read once for all the rounds on it
// ([`Smooth`]); where one is smooth, the round's section
pub(crate) fn over_round(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Overflow>, InsertError> {
    Ok(passes(body, plan, asks, budget, cx)?.over)
}

/// The size a refused round of `plan` is too large past, where it takes the whole of a wall beside an
/// earlier round its ball does not fit in: up to it the two trim each other ([`over_round`]). Less
/// the fit margin ([`crate::plan::FIT_MARGIN`]), at which nothing of the wall would be left. `None`
/// where that is less than the earlier round's own radius: a ball of it would roll on over that round.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn wall_gone(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(EdgeId, f64)>, InsertError> {
    Ok(passes(body, plan, asks, budget, cx)?.gone)
}

/// [`over_round`] and [`wall_gone`] in one reading.
fn passes(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Found, InsertError> {
    let mut found = Found::default();
    let tol = cx.doc.resolution().approx().mm();
    let (mut flats, mut paced) = (Flats::default(), Paced::default());
    let mut smooth = Smooth::default();
    for (chain, planned) in plan.chains().iter().enumerate() {
        paced.pay::<InsertError>(1, budget, cx.stop)?;
        let (Some(ask), [link]) = (asks.get(planned.ask()), planned.chain().links()) else {
            return Ok(Found::default());
        };
        let (Ok(edge), &crate::Size::Radius(radius)) = (link.one(), &ask.size) else {
            return Ok(Found::default());
        };
        if planned.bend() != Bend::Convex || ask.section != Section::Circle {
            return Ok(Found::default());
        }
        if found.over.is_some() {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(edge).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        if !straight(curve, *interval, tol, &mut paced, budget, cx.stop)?
            || !beside_round(body, edge, &mut smooth, budget, cx.stop)?
        {
            continue;
        }
        let nets = Nets::default();
        let own = planned.ask();
        let Ok(r) = section(
            body, chain, own, ask, edge, false, &nets, &mut flats, budget, cx,
        )?
        else {
            return Ok(Found::default());
        };
        let (beside, gone) = read(body, &r, (&mut flats, &mut smooth), budget, cx)?;
        found.over = beside
            .iter()
            .find(|b| b.over.is_some() && b.within)
            .and_then(|b| r.faces.get(b.k))
            .map(|&face| Overflow::Off { chain, edge, face });
        if let (None, Some([part, first])) = (found.gone, gone) {
            let accuracy = body
                .edge(edge)
                .map_or(0.0, |e| crate::chain::accuracy(body, e));
            let fits = part * radius.mm() - crate::plan::FIT_MARGIN * accuracy;
            if fits >= first {
                found.gone = Some((edge, fits));
            }
        }
    }
    // the trim cuts a region that ends alone at a vertex of three edges; read only where a round
    // passes onto another
    if found.over.is_some() || found.gone.is_some() {
        for c in plan.corners() {
            pay_walk(body, &mut paced, budget, cx.stop)?;
            if c.blended().len() != 1
                || super::corner_edges(body, c.vertex()).is_none_or(|es| es.len() != 3)
            {
                return Ok(Found::default());
            }
        }
    }
    Ok(found)
}

/// A walk of the edges of `body` paid for, the stop asked on the way.
fn pay_walk(
    body: &Brep,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    for _ in body.edges() {
        paced.pay::<InsertError>(1, budget, stop)?;
    }
    Ok(())
}

/// Whether a face beside the straight edge `edge` runs on smoothly into a cylinder or a net over a
/// straight edge.
fn beside_round(
    body: &Brep,
    edge: EdgeId,
    smooth: &mut Smooth,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(false);
    };
    for face in e.fins().map(|f| f.face) {
        if smooth.onto_round(body, (face, edge), budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests;
