// Written for solidcorex. Apache-2.0.

//! Whether a round passes a smooth edge of its faces, which the crease trim does not build.
//!
//! The trim cuts a round's region off the body with the planes and cylinders its two faces lie
//! on. Where a face runs on smoothly into one that leaves that surface, the ball rolls over
//! there, and the region would cut the face beyond as if it were not in its way. The face the
//! plan names is asked for any smooth edge ([`Asked::named`]); the round's other face for one its
//! foot passes ([`Asked::other`], row `PF11284`).
//!
//! An edge that could not be read is taken for a smooth one, and a spent budget or a stop is
//! returned as it is: neither says that a join is sharp.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{cross3, difference3, dot3, vec3};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{Round, SMOOTH, Taper};
use crate::chain::{Reading, read};
use crate::error::TraceError;
use crate::{Corner, CornerKind, EndKind, InsertError};

/// How the two faces of an edge meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Join {
    /// No other face is over it: one face's own seam, or the edge of an open body.
    Alone,
    /// They meet at an angle, or one turns back on the other.
    Sharp,
    /// The one runs on into the other.
    Smooth,
    /// Not known: the edge has more faces than two, or it could not be read.
    Unread,
}

impl Join {
    /// Whether a face may run on over the edge.
    const fn may_run_on(self) -> bool {
        matches!(self, Self::Smooth | Self::Unread)
    }
}

/// What an edge's reading says of its join.
///
/// # Errors
///
/// A spent budget or a stop.
fn join_of(read: Result<Reading, TraceError>) -> Result<Join, InsertError> {
    let rd = match read {
        Ok(rd) => rd,
        Err(TraceError::Exhausted(x)) => return Err(x.into()),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(Join::Unread),
    };
    let ([n0, n1], [b0, b1]) = (rd.n, rd.into);
    let (turn, on) = (n0.cross(n1).length(), b0.dot(b1));
    let sizes = n0.length() * n1.length();
    if !(turn.is_finite() && on.is_finite() && sizes > 0.0) {
        return Ok(Join::Unread);
    }
    Ok(if turn <= SMOOTH * sizes && on <= 0.0 {
        Join::Smooth
    } else {
        Join::Sharp
    })
}

/// How the faces of `x` meet at its middle.
///
/// # Errors
///
/// A spent budget or a stop.
fn join_at(body: &Brep, x: EdgeId, budget: &mut Budget, stop: &Stop) -> Result<Join, InsertError> {
    let Some(e) = body.edge(x) else {
        return Ok(Join::Alone);
    };
    let mut fins = e.fins();
    match (fins.next(), fins.next(), fins.next()) {
        (_, None, _) => return Ok(Join::Alone),
        (Some(a), Some(b), None) if a.face == b.face => return Ok(Join::Alone),
        (_, _, Some(_)) => return Ok(Join::Unread),
        _ => {}
    }
    // an edge drawn in to a point bounds nothing a foot can pass
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Ok(Join::Alone);
    };
    join_of(read(body, x, interval.mid(), budget, stop))
}

/// Whether the one face of `x` runs on smoothly into the other, as read at its middle.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn runs_on(
    body: &Brep,
    x: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    pay(budget, stop)?;
    Ok(join_at(body, x, budget, stop)? == Join::Smooth)
}

/// One unit of work, and the stop asked.
fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check()?;
    Ok(budget.charge(1)?)
}

/// The ends of `rounded` whose edges are not asked. An edge at an end of `rounded` where it runs
/// on tangentially into an edge not asked ([`EndKind::AtSmooth`]) is none the round passes: the
/// round is cut there by its section through that vertex ([`super::section_cut`]), the pin's
/// section end in a cliff overflow, where the pin rolls nothing over (#2406), so nothing of the
/// face past that edge is reached. Nor is an edge at a plain join of `rounded`'s chain (every edge
/// not asked there smooth): the face past it is the next link's support, cut by that link's own
/// region (row `PF1299`, #10843: a plate's whole top outline rounded past its thickness, its side
/// walls running on into the corners' cylinder walls). Nor is an edge at an end of `rounded` on its
/// end faces ([`EndKind::OnEndFace`]): the face past it is the end face, which the end's cut reaches
/// (row `PF1854`, #10843: the plate's side top edge rounded alone past the thickness, its side wall
/// running on into the corners' cylinders, its end faces).
///
/// # Errors
///
/// A spent budget or a stop.
fn left_ends(
    body: &Brep,
    corners: &[Corner],
    rounded: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<VertexId>, InsertError> {
    let Some(e) = body.edge(rounded) else {
        return Ok(Vec::new());
    };
    let ends = [e.start().id(), e.end().id()];
    let mut out = Vec::new();
    for c in corners {
        pay(budget, stop)?;
        if ends.contains(&c.vertex())
            && matches!(
                c.kind(),
                CornerKind::End(EndKind::AtSmooth { .. } | EndKind::OnEndFace)
                    | CornerKind::Join(crate::JoinKind::Plain)
            )
        {
            out.push(c.vertex());
        }
    }
    Ok(out)
}

/// The edges of `face`, each once, in the body's order. Every use is paid for.
///
/// # Errors
///
/// A spent budget or a stop.
fn edges_of(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut out = BTreeSet::new();
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        pay(budget, stop)?;
        out.insert(u.record().edge);
    }
    Ok(out)
}

/// The rounded edge, and the ends of it whose edges are not asked ([`left_ends`]).
#[derive(Clone, Copy)]
struct Rounded<'a> {
    edge: EdgeId,
    left: &'a [VertexId],
    /// What the trim has an answer for ([`super::over_round`], row `PF12262`).
    beside: &'a [super::over_round::Beside],
}

impl Rounded<'_> {
    /// Whether the edge `x` is asked at all.
    fn asks(&self, body: &Brep, x: EdgeId) -> bool {
        x != self.edge
            && !self.beside.iter().any(|b| b.edge == x)
            && body.edge(x).is_some_and(|e| {
                !self.left.contains(&e.start().id()) && !self.left.contains(&e.end().id())
            })
    }
}

/// The first edge of `face` over which it may run on into the next face.
///
/// # Errors
///
/// A spent budget or a stop.
fn first(
    body: &Brep,
    face: FaceId,
    from: Rounded<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    for x in edges_of(body, face, budget, stop)? {
        pay(budget, stop)?;
        if from.asks(body, x) && join_at(body, x, budget, stop)?.may_run_on() {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

/// How far a round's region reaches over one support.
#[derive(Debug, Clone, Copy)]
struct Reached {
    /// The edge's start and unit direction there.
    start: Point3,
    dir: Vec3,
    /// From the edge to the foot, where that is farthest.
    foot: Vec3,
    /// Its length, for a straight edge.
    length: f64,
    /// For a turned round, the centre and unit axis, and whether the ball is off the face, by the
    /// pin's own judge ([`Round::off`]).
    turned: Option<(Point3, Vec3, bool)>,
}

impl Reached {
    /// The round `r`'s reach over its support `k`.
    fn of(body: &Brep, r: &Round, k: usize) -> Option<Self> {
        let e = body.edge(r.edge)?;
        let length = (e.end().point() - e.start().point()).length();
        // a law's foot is farthest where the law is largest
        let scale = match &r.taper {
            Some(Taper::Cone { grow, .. }) => (1.0 + grow * length).max(1.0),
            Some(Taper::Net { law, r0, .. }) => {
                let high = law.range(0.0, length).map_or(f64::INFINITY, |l| l.hi);
                (high / r0).max(1.0)
            }
            None => 1.0,
        };
        let turned = match r.turned {
            Some(t) => Some((t.centre, t.axis, *r.off.get(k)?)),
            None => None,
        };
        Some(Self {
            start: r.start,
            dir: r.dir,
            foot: *r.feet.get(k)? * scale,
            length,
            turned,
        })
    }

    /// Whether the plane `q` is the support's own, the plane `own`, over all that is reached of it:
    /// the same plane, or one proved within `tol` of every point the round reaches on the support. A
    /// plane is farthest from another at a corner, so the corners of the reached rectangle are asked,
    /// or of a square round the reached disc of a turned round.
    ///
    /// A corner's height over `q` is that of the edge's start, or the turn's centre, and that of the
    /// way from there. The first is an exact sum, rounded once, so an origin of `q` far off along it
    /// adds nothing; the second is enclosed. Both are along the exact product of the axes `q` is
    /// evaluated with: its stored normal is square to them only to rounding, which a far origin makes
    /// a distance. In doubt it is not the support's own. (Asked from the rounded edge on, not only
    /// past the edge between the two planes: stricter than the region needs, for a fold far from the
    /// rounded edge.)
    fn stays_on(&self, own: &Plane, q: &Plane, tol: f64) -> bool {
        if own == q {
            return true;
        }
        let of = |v: Vec3| v.map(Ivl::from);
        let (from, corners) = match self.turned {
            None => {
                let (along, foot) = (of(self.dir) * Ivl::from(self.length), of(self.foot));
                (self.start, [of(Vec3::ZERO), along, foot, along + foot])
            }
            Some((centre, axis, _)) => {
                let foot = of(self.foot);
                let out = of(self.start.to_vec()) - of(centre.to_vec());
                // out to the start's circle and on by the foot's length
                let u = out * (Ivl::from(1.0) + (foot.dot(foot) / out.dot(out)).sqrt());
                let v = of(axis).cross(u);
                (centre, [u + v, u - v, v - u, -u - v])
            }
        };
        let f = q.frame();
        let normal = cross3(&vec3(f.x().as_vec()), &vec3(f.y().as_vec()));
        let base = dot3(&difference3(from, f.origin()), &normal).enclosure();
        let [x, y, z] = normal.map(|c| c.enclosure());
        let normal = Vec3::new(x, y, z);
        let size = normal.dot(normal).sqrt();
        corners.into_iter().all(|d| {
            let height = (base + d.dot(normal)) / size;
            // (one that is no number is not within)
            height.is_finite() && height.mag() <= tol
        })
    }

    /// Whether the foot passes the edge `x`: some of `x` lies between the rounded edge and the
    /// foot, beside the edge's own length. A turned round has the pin's own answer. Both reaches
    /// are read outward by [`scx_curve::AxialRange`]; one that cannot be read counts as passed.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn passes(
        &self,
        body: &Brep,
        x: EdgeId,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if let Some((_, _, off)) = self.turned {
            return Ok(off);
        }
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        let mut reach = |along: Vec3| -> Result<Option<[f64; 2]>, InsertError> {
            let range = along.normalized().and_then(|u| {
                let mut range = scx_curve::AxialRange::new(self.start, u, 0.25 * tol)?;
                range.add(curve, *interval)?;
                Some(range)
            });
            match range {
                Some(range) => range.outward(budget, stop).or_else(|e| match e {
                    scx_curve::CurveError::Exhausted(x) => Err(x.into()),
                    scx_curve::CurveError::Stopped => Err(InsertError::Stopped),
                    _ => Ok(None),
                }),
                None => Ok(None),
            }
        };
        let (Some([near, _]), Some([from, to])) = (reach(self.foot)?, reach(self.dir)?) else {
            return Ok(true);
        };
        Ok(near < self.foot.length() - tol && from < self.length - tol && to > tol)
    }
}

/// The edge a round's foot on the support `face` passes onto a face that leaves the support's
/// surface, or may leave it; `None` where it passes none. A flat face split into several is one
/// plane, so the region is right over all of it: a face past a passed edge is read as the
/// support's own where its plane is the support's over all that is reached
/// ([`Reached::stays_on`]). It is held to the support and not to the face before it, or small
/// turns would add up.
///
/// # Errors
///
/// A spent budget or a stop.
fn passed(
    body: &Brep,
    face: FaceId,
    from: Rounded<'_>,
    reached: &Reached,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let flat = |f: FaceId| match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(p),
        _ => None,
    };
    let own = flat(face);
    let mut seen = BTreeSet::from([face]);
    let mut asked = BTreeSet::new();
    let mut on = vec![face];
    let mut next = 0;
    while let Some(&f) = on.get(next) {
        next += 1;
        for x in edges_of(body, f, budget, stop)? {
            pay(budget, stop)?;
            // (an edge between two pieces of the support is met from both)
            if !from.asks(body, x) || !asked.insert(x) {
                continue;
            }
            let join = join_at(body, x, budget, stop)?;
            if !join.may_run_on() || !reached.passes(body, x, tol, budget, stop)? {
                continue;
            }
            let beyond = body
                .edge_face_pair(x)
                .and_then(|p| p.into_iter().find(|g| *g != f));
            match beyond {
                Some(g)
                    if join == Join::Smooth
                        && own
                            .zip(flat(g))
                            .is_some_and(|(own, q)| reached.stays_on(own, q, tol)) =>
                {
                    if seen.insert(g) {
                        on.push(g);
                    }
                }
                _ => return Ok(Some(x)),
            }
        }
    }
    Ok(None)
}

/// The smooth edges asked of one plan's rounds, what is read more than once kept.
pub(super) struct Asked<'a> {
    body: &'a Brep,
    corners: &'a [Corner],
    rounds: &'a [Round],
    /// Where each edge's rounds are in `rounds`, in order.
    of: BTreeMap<EdgeId, Vec<usize>>,
    /// Each rounded edge's [`left_ends`].
    left: BTreeMap<EdgeId, Vec<VertexId>>,
    tol: f64,
}

impl<'a> Asked<'a> {
    /// Of `rounds`, lengths held to `tol`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn new(
        body: &'a Brep,
        corners: &'a [Corner],
        rounds: &'a [Round],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut of: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        for (i, r) in rounds.iter().enumerate() {
            pay(budget, stop)?;
            of.entry(r.edge).or_default().push(i);
        }
        Ok(Self {
            body,
            corners,
            rounds,
            of,
            left: BTreeMap::new(),
            tol,
        })
    }

    /// The rounded edge `rounded` with its ends, read once.
    fn from(
        &mut self,
        rounded: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Rounded<'_>, InsertError> {
        if !self.left.contains_key(&rounded) {
            let left = left_ends(self.body, self.corners, rounded, budget, stop)?;
            self.left.insert(rounded, left);
        }
        let round = self.of.get(&rounded).and_then(|of| of.first());
        Ok(Rounded {
            edge: rounded,
            left: self.left.get(&rounded).map_or(&[], Vec::as_slice),
            beside: round
                .and_then(|i| self.rounds.get(*i))
                .map_or(&[], |r| r.beside.as_slice()),
        })
    }

    /// An edge of `face`, the face the plan names the round of `rounded` off, over which it may
    /// run on smoothly into the next.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn named(
        &mut self,
        face: FaceId,
        rounded: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<EdgeId>, InsertError> {
        let body = self.body;
        first(body, face, self.from(rounded, budget, stop)?, budget, stop)
    }

    /// Row `PF11284`: the plan names one face, `named`. The round of `rounded` may be off its
    /// other one too, over a smooth edge there: the edge its foot passes, if any. A support that
    /// is a cylinder along the edge is continued past its face, and is not asked.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn other(
        &mut self,
        named: FaceId,
        rounded: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<EdgeId>, InsertError> {
        let (body, rounds, tol) = (self.body, self.rounds, self.tol);
        let of = self.of.get(&rounded).cloned().unwrap_or_default();
        for r in of.into_iter().filter_map(|i| rounds.get(i)) {
            for (k, &face) in r.faces.iter().enumerate() {
                if face == named || r.walls.get(k).is_none_or(Option::is_some) {
                    continue;
                }
                let Some(reached) = Reached::of(body, r, k) else {
                    return Ok(Some(rounded));
                };
                let from = self.from(rounded, budget, stop)?;
                let x = passed(body, face, from, &reached, tol, budget, stop)?;
                if x.is_some() {
                    return Ok(x);
                }
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests;
