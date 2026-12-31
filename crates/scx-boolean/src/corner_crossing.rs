// Written for solidcorex. Apache-2.0.
//! Crossings of two edges that can only be a corner both operands have (PF7886; the pin's
//! #36782, `ProtoTopologyManager::crossing_at_shared_corner`).
//!
//! **The case.** A vertex `v` of one operand is within coincidence of a vertex `w` of the
//! other. Straight edges `e` from `v` and `g` from `w` leave it at a shallow angle `θ`, and `w`
//! stands a gap off `e`: the two cross at that gap over `sin θ` from the corner, past the
//! coincidence for a small `θ` (2.2e-5 for a gap of 3.5e-6 at 9 degrees).
//!
//! **The proof.** Another edge `h` leaves `w`, and it and `e` run along each other: straight,
//! together at the corner, and the far end of the shorter one on the other, so within
//! coincidence all the way. They are one edge of the result. `g` and `h` are two lines through
//! `w`, which meet once, so `g` meets that one edge at the corner and nowhere else. A second
//! place would split `e` and `g` beside the corner and not `h`. The piece of `g` up to the
//! crossing runs from within coincidence of `e` onto it, so all of it lies on that edge: with the
//! crossing left out nothing is cut and nothing is gone.
//!
//! Without such an `h` the crossing stays: two edges that leave a corner at a shallow angle and
//! cross beyond it are one up to the crossing and two past it.
//!
//! # A curve that hasn't left the edge yet (issue 1088)
//!
//! **The case.** The corner `w` stands anywhere on `e`, and `g` is a curve that leaves it nearly along
//! `e`: the line of a round on a box's top, which touches the box's edge at its two ends and goes
//! 1.2e-5 away from it between them. Fitted, it starts 2e-7 on the wrong side and crosses `e` 0.02 from
//! `w`. Another edge `h` of the same body runs along `e` from `w`, past that place. The crossing cut `e`
//! and `g` and not `h`, so the piece of `e` that `h` lies on was missing. An arc against a line states
//! the same place as one touch.
//!
//! **The proof.** One stretch of `e` is asked for ([`Stretch`]): from the parameter of `w` on it to the
//! place's, and on a closed `e` one way round or the other, through the seam where that is on the way. `g`
//! from `w` to the place and `h` from `w` to its own point there are each proved to run along that very
//! stretch: a path of parameter pairs that starts at `w` on both, ends at the place on both, never turns
//! back and stays within the coincidence of the two edges ([`Curve::proved_along_paid`]). So the whole
//! piece of `e` from `w` to the place has both beside it, and an edge that comes to the place over another
//! arm of `e`, or round the other way, does not count. A proof that finds nothing leaves the place in.
//!
//! What is left out is the contact of `e` and `g` there, a cut of `e` that `h` doesn't have. Two more
//! questions only keep places in: `h` must also run along `e` to its other end, or as far as `e` goes, and
//! where `g` is found to do so too the place stays ([`runs_along`]). Not finding it says nothing of `g`: if
//! it runs on along `e` after all, both lie on `e` and the cut parts nothing either. The bounds are each to
//! `e`; nothing is said of how far `g` and `h` are from each other.
//!
//! **A seam of `e` before the place** is a vertex that both `g` and `h` pass within coincidence. Read on
//! both, it made one edge of the two up to there, with four faces. By the same proof it is on `h` alone.
//!
//! Where `h` runs the other way, comes back to the place later, or ends before it, the crossing cuts no
//! piece that `h` lies on: it stays. So it does wherever `g` is farther from `e` than the coincidence
//! somewhere before it.
//!
//! Where `e` ends at the place, or before it and another edge of its body goes on, the place stays: a
//! corner of that body is a place of its own.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Edge, EdgeId, EdgeShape, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::Point3;

use crate::contact::{Contact, Member, On};
use crate::error::BooleanError;
use crate::faceface::{EdgeArcs, RunProof, curve_failed, foot_within, runs_along};
use crate::geom::{Operands, Side, recorded};
use crate::points::as_vertex;

/// The member of `side`.
const fn of(c: &Contact, side: Side) -> Member {
    let [a, b] = c.members;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// `contacts` without the crossings that are a corner both operands have (see the module).
pub(crate) fn without_corner_crossings(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
) -> Vec<Contact> {
    // perf: a vertex pair is looked for only where two edges cross.
    let gone: Vec<bool> = contacts
        .iter()
        .map(|c| {
            Side::BOTH
                .into_iter()
                .any(|s| is_corner(ops, &contacts, c, s))
        })
        .collect();
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    contacts
}

/// Whether the crossing `c` of `side`'s edge `e` and the other side's `g` is a corner of both,
/// by an edge `h` of the other side that runs along `e` from it.
fn is_corner(ops: Operands<'_>, contacts: &[Contact], c: &Contact, side: Side) -> bool {
    let other = side.other();
    let (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) = (of(c, side).on, of(c, other).on)
    else {
        return false;
    };
    let (mine, theirs) = (ops.of(side), ops.of(other));
    let (Some(ee), Some(ge)) = (mine.edge(e), theirs.edge(g)) else {
        return false;
    };
    let tol = rounding_of_copies(ops.size()).mm();
    if c.tangent || !straight(ee, tol) || !straight(ge, tol) {
        return false;
    }
    let vertices = |k: &Contact| match (of(k, side).on, of(k, other).on) {
        (On::Vertex(v), On::Vertex(w)) => Some((v, w)),
        _ => None,
    };
    contacts.iter().filter_map(vertices).any(|(v, w)| {
        let Some(far_e) = far_end(ee, v).filter(|_| far_end(ge, w).is_some()) else {
            return false;
        };
        let Some(corner) = theirs.vertex(w) else {
            return false;
        };
        corner
            .edges()
            .filter(|h| h.id() != g && straight(*h, tol))
            .any(|h| {
                let Some(far_h) = far_end(h, w) else {
                    return false;
                };
                // how far along the two run together: to the end of one, on the other
                let together = contacts.iter().find_map(|k| {
                    let ends_on = match (of(k, side).on, of(k, other).on) {
                        (On::Vertex(p), On::Vertex(q)) => p == far_e && q == far_h,
                        (On::Edge { edge, .. }, On::Vertex(q)) => edge == e && q == far_h,
                        (On::Vertex(p), On::Edge { edge, .. }) => p == far_e && edge == h.id(),
                        _ => false,
                    };
                    ends_on.then(|| of(k, other).point.distance(corner.point()))
                });
                together.is_some_and(|l| of(c, other).point.distance(corner.point()) <= l)
            })
    })
}

/// The entries of short walks, counted on across them: each 64 past the first 64 are a unit of the
/// budget and a look at the stop, before they are read, as for a curve read segment by segment. A foot
/// on a line or an arc is an entry; one on a spline is charged by its search.
#[derive(Default)]
struct Walk(u32);

impl Walk {
    fn step(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
        if self.0 == 64 {
            stop.check()?;
            budget.charge(1)?;
            self.0 = 0;
        }
        self.0 += 1;
        Ok(())
    }
}

/// The edges at a vertex, and those of them that are closed and have their seam there.
#[derive(Clone)]
struct Star {
    edges: Arc<[EdgeId]>,
    closed: Arc<[EdgeId]>,
}

/// What a corner stands on: an edge of the other side, or one of its vertices.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Under {
    Edge(EdgeId),
    Vertex(VertexId),
}

/// The question of [`without_meetings_before_leaving`], with what its places share: each star, the
/// corners' list and each rim's circle are read once, and paid.
struct Meetings<'a> {
    ops: Operands<'a>,
    contacts: &'a [Contact],
    walk: Walk,
    stars: BTreeMap<(Side, VertexId), Star>,
    // perf: listed at the first question, which few Booleans ask.
    corners: Option<BTreeMap<(Side, VertexId, Under), Vec<f64>>>,
    arcs: EdgeArcs,
}

/// A stretch of an edge between two of its parameters, straight on or through the seam of a closed edge:
/// then it leaves the edge's interval at one end and comes in at the other.
#[derive(Clone, Copy)]
struct Stretch {
    from: f64,
    to: f64,
    seam: Option<[f64; 2]>,
}

impl Stretch {
    /// The stretches of an edge over `interval` from the parameter `from` to `to`: the one between them,
    /// and on a closed edge the one the other way round.
    fn between(
        interval: &Extent1d,
        closed: bool,
        [from, to]: [f64; 2],
    ) -> impl Iterator<Item = Self> {
        let (lo, hi) = (interval.min(), interval.max());
        // the seam is one place, named by the interval's start
        let named = |s: f64| if closed && s == hi { lo } else { s };
        let (from, to) = (named(from), named(to));
        [[hi, lo], [lo, hi]].into_iter().filter_map(move |seam| {
            let up = seam == [hi, lo];
            let straight = if up { from < to } else { to < from };
            (straight || closed).then_some(Self {
                from,
                to,
                seam: (!straight).then_some(seam),
            })
        })
    }
}

/// `contacts` without the places where an edge meets one it hasn't left yet since a corner on it
/// (issue 1088, see the module).
///
/// # Errors
///
/// The budget's, the stop's, and those of a foot on an edge that is not found.
pub(crate) fn without_meetings_before_leaving(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut gone = Vec::with_capacity(contacts.len());
    let mut meetings = Meetings {
        ops,
        contacts: &contacts,
        walk: Walk::default(),
        stars: BTreeMap::new(),
        corners: None,
        arcs: EdgeArcs::default(),
    };
    for c in &contacts {
        gone.push(
            meetings.before_leaving(c, Side::A, budget, stop)?
                || meetings.before_leaving(c, Side::B, budget, stop)?,
        );
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

impl Meetings<'_> {
    /// Whether `c` is where an edge `g` of the other side meets `side`'s edge `e` before it leaves it:
    /// `g` has run along `e` since its end on `e` and goes away from it later, and another edge of the
    /// other side runs from that end along `e`, past this place, as long as there is an edge to run
    /// along.
    fn before_leaving(
        &mut self,
        c: &Contact,
        side: Side,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (ops, other) = (self.ops, side.other());
        let On::Edge { edge: g, t: at_g } = of(c, other).on else {
            return Ok(false);
        };
        let Some(g) = ops.of(other).edge(g) else {
            return Ok(false);
        };
        // Beside an end of `g` the place is that end.
        if as_vertex(ops, other, c).is_some() {
            return Ok(false);
        }
        let met = self.through(side, c, budget, stop)?;
        if met.is_empty() {
            return Ok(false);
        }
        for (w, from) in ends(g) {
            let star = self.star((other, w), budget, stop)?;
            for &h in star.edges.iter().filter(|h| **h != g.id()) {
                let Some(h) = ops.of(other).edge(h) else {
                    continue;
                };
                for &e in met.iter() {
                    // perf: asked first, since of two edges that leave a corner hardly ever both
                    // pass one place: a foot for each edge at the corner, and no run is proved for
                    // any other.
                    self.walk.step(budget, stop)?;
                    if !self.passes((side, e), c, h, budget, stop)? {
                        continue;
                    }
                    let corner = self.on_edge((other, w), (side, e), budget, stop)?;
                    if self.leaves_beside(
                        (side, e),
                        (c, &corner),
                        (g, [from, at_g]),
                        (h, w),
                        budget,
                        stop,
                    )? {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// The edges at the vertex `v` of `side`, read on the first ask.
    fn star(
        &mut self,
        (side, v): (Side, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Star, BooleanError> {
        if let Some(known) = self.stars.get(&(side, v)) {
            return Ok(known.clone());
        }
        let (mut edges, mut closed) = (Vec::new(), Vec::new());
        for e in self
            .ops
            .of(side)
            .vertex(v)
            .into_iter()
            .flat_map(Vertex::edges)
        {
            self.walk.step(budget, stop)?;
            edges.push(e.id());
            let [a, b] = e.ends();
            if a == b {
                closed.push(e.id());
            }
        }
        let star = Star {
            edges: edges.into(),
            closed: closed.into(),
        };
        self.stars.insert((side, v), star.clone());
        Ok(star)
    }

    /// The edges of `side` that go on through `c`: the member's own, or at a vertex the closed ones,
    /// which have their seam there.
    fn through(
        &mut self,
        side: Side,
        c: &Contact,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Arc<[EdgeId]>, BooleanError> {
        if let Some(v) = as_vertex(self.ops, side, c) {
            return Ok(self.star((side, v), budget, stop)?.closed);
        }
        Ok(match of(c, side).on {
            On::Edge { edge, .. } => Arc::from([edge]),
            On::Vertex(_) | On::Face { .. } => Arc::from([]),
        })
    }

    /// Whether `h`, an edge of the other side, comes to the place `c` on `side`'s edge `e` anywhere,
    /// within the coincidence of the two edges or the contact's own.
    fn passes(
        &self,
        (side, e): (Side, EdgeId),
        c: &Contact,
        h: Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let EdgeShape::Curve { interval, .. } = h.shape() else {
            return Ok(false);
        };
        let (at, reach) = (of(c, side).point, self.reach((side, e), h).max(c.reach));
        Ok(beside(side.other(), h, interval, at, reach, budget, stop)?.is_some())
    }

    /// The coincidence of `side`'s edge `e` and the other side's `x`.
    fn reach(&self, (side, e): (Side, EdgeId), x: Edge<'_>) -> f64 {
        let e = self.ops.of(side).edge(e);
        self.ops.coincidence(
            e.and_then(|e| recorded(e.accuracy())),
            recorded(x.accuracy()),
        )
    }

    /// Where the contacts have the corner `w` of one side on the other side's edge `e`: its parameters
    /// there, and the end of `e` that `w` is at.
    fn on_edge(
        &mut self,
        (at, w): (Side, VertexId),
        (side, e): (Side, EdgeId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, BooleanError> {
        if self.corners.is_none() {
            let mut corners = BTreeMap::<_, Vec<f64>>::new();
            for c in self.contacts {
                self.walk.step(budget, stop)?;
                for at in Side::BOTH {
                    let On::Vertex(w) = of(c, at).on else {
                        continue;
                    };
                    let (under, t) =
                        match (as_vertex(self.ops, at.other(), c), of(c, at.other()).on) {
                            (Some(v), _) => (Under::Vertex(v), None),
                            (None, On::Edge { edge, t }) => (Under::Edge(edge), Some(t)),
                            (None, On::Vertex(_) | On::Face { .. }) => continue,
                        };
                    corners.entry((at, w, under)).or_default().extend(t);
                }
            }
            self.corners = Some(corners);
        }
        let (Some(corners), Some(edge)) = (&self.corners, self.ops.of(side).edge(e)) else {
            return Ok(Vec::new());
        };
        let on = corners.get(&(at, w, Under::Edge(e)));
        let mut found: Vec<f64> = on.into_iter().flatten().copied().collect();
        let [a, b] = edge.ends();
        // a closed edge's seam is one place
        let at_end = ends(edge)
            .take(if a == b { 1 } else { 2 })
            .filter(|(v, _)| corners.contains_key(&(at, w, Under::Vertex(*v))));
        found.extend(at_end.map(|(_, t)| t));
        found.sort_by(f64::total_cmp);
        found.dedup();
        Ok(found)
    }

    /// Whether the other side's `g` and `h`, from the same corner `w`, are both proved to run along one
    /// stretch of `side`'s edge `e`, from one of `w`'s parameters `corner` on it to the place `c`, `g`
    /// between its two parameters, and only `h` is found to stay on `e`.
    fn leaves_beside(
        &self,
        (side, e): (Side, EdgeId),
        (c, corner): (&Contact, &[f64]),
        (g, [from, to]): (Edge<'_>, [f64; 2]),
        (h, w): (Edge<'_>, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let Some(rim) = self.ops.of(side).edge(e) else {
            return Ok(false);
        };
        let EdgeShape::Curve { interval, .. } = rim.shape() else {
            return Ok(false);
        };
        let [a, b] = rim.ends();
        let place = match of(c, side).on {
            On::Edge { edge, t } if edge == e => t,
            // a closed edge at its seam
            _ => interval.min(),
        };
        for &start in corner {
            for along in Stretch::between(interval, a == b, [start, place]) {
                if self.follows((side, e), along, g, [from, to], budget, stop)?
                    && self.goes_on_beside((side, e), (c, along), (h, w), budget, stop)?
                {
                    return Ok(self.stays((side, e), g, from, budget, stop)?.is_none());
                }
            }
        }
        Ok(false)
    }

    /// Whether `h` is proved to run from its corner `w` along the stretch `along` of `side`'s edge `e` to
    /// the place `c`, and to stay on `e` to its other end or as far as `e` goes.
    fn goes_on_beside(
        &self,
        (side, e): (Side, EdgeId),
        (c, along): (&Contact, Stretch),
        (h, w): (Edge<'_>, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (place, near) = (of(c, side).point, self.reach((side, e), h).max(c.reach));
        for (_, start) in ends(h).filter(|(v, _)| *v == w) {
            let Some(end) = self.stays((side, e), h, start, budget, stop)? else {
                continue;
            };
            let Some(proved) = Extent1d::new(start.min(end), start.max(end)) else {
                continue;
            };
            let there = beside(side.other(), h, &proved, place, near, budget, stop)?;
            if let Some(there) = there
                && self.follows((side, e), along, h, [start, there], budget, stop)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `x`, an edge of the other side, is proved to run between its two parameters along the
    /// stretch `along` of `side`'s edge `e`, the first at its start and the second at its end, within the
    /// coincidence of the two edges: one path of parameter pairs, which never turns back, cut at the seam
    /// where the stretch goes through it. The work is paid before it is done.
    fn follows(
        &self,
        (side, e): (Side, EdgeId),
        along: Stretch,
        x: Edge<'_>,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (
            Some(EdgeShape::Curve {
                curve: rim,
                interval,
            }),
            EdgeShape::Curve { curve, .. },
        ) = (self.ops.of(side).edge(e).map(Edge::shape), x.shape())
        else {
            return Ok(false);
        };
        let reach = self.reach((side, e), x);
        let path = |[t0, t1]: [f64; 2], [s0, s1]: [f64; 2], budget: &mut Budget| {
            // the feet that steer the path fall on the curve in closed form, where one is
            if matches!(rim, Curve::Nurbs(_)) && !matches!(curve, Curve::Nurbs(_)) {
                rim.proved_along_paid(curve, [s0, t0], [s1, t1], reach, budget, stop)
            } else {
                curve.proved_along_paid(rim, [t0, s0], [t1, s1], reach, budget, stop)
            }
            .map_err(|err| curve_failed(err, e, side))
        };
        let Some([out, back]) = along.seam else {
            return path([from, to], [along.from, along.to], budget);
        };
        // A stretch from the seam or to it is one piece.
        if along.from == out {
            return path([from, to], [back, along.to], budget);
        }
        if along.from == back && along.to == back {
            return path([from, to], [back, out], budget);
        }
        if along.to == back {
            return path([from, to], [along.from, out], budget);
        }
        let Some(over) = Extent1d::new(from.min(to), from.max(to)) else {
            return Ok(false);
        };
        let seam = rim.point(interval.min());
        let Some(cut) = beside(side.other(), x, &over, seam, reach, budget, stop)? else {
            return Ok(false);
        };
        Ok(path([from, cut], [along.from, out], budget)?
            && path([cut, to], [back, along.to], budget)?)
    }

    /// Where `x`, an edge of the other side, is proved to run along `side`'s edge `e` to from its end at
    /// `from`: its own other end, or where it is beside an end of `e` before that.
    fn stays(
        &self,
        (side, e): (Side, EdgeId),
        x: Edge<'_>,
        from: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        let (Some(along), EdgeShape::Curve { curve, interval }) =
            (self.ops.of(side).edge(e), x.shape())
        else {
            return Ok(None);
        };
        let reach = self.reach((side, e), x);
        let mut to = if from == interval.min() {
            interval.max()
        } else {
            interval.min()
        };
        let [a, b] = along.ends();
        // A closed edge has no end, only a seam to run through.
        for v in [a, b].into_iter().filter(|_| a != b) {
            let Some(end) = self.ops.of(side).vertex(v) else {
                continue;
            };
            let Some(at) = beside(side.other(), x, interval, end.point(), reach, budget, stop)?
            else {
                continue;
            };
            if curve.point(at).distance(curve.point(from)) > reach
                && (at - from).abs() < (to - from).abs()
            {
                to = at;
            }
        }
        Ok(self
            .runs((side, e), x, [from, to], budget, stop)?
            .then_some(to))
    }

    /// Whether `x`, an edge of the other side, is proved to run along `side`'s edge `e` between two of
    /// its parameters, within the coincidence of the two edges ([`runs_along`]; through a seam of `e`
    /// too).
    fn runs(
        &self,
        (side, e): (Side, EdgeId),
        x: Edge<'_>,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (EdgeShape::Curve { curve, .. }, Some(t)) =
            (x.shape(), Extent1d::new(from.min(to), from.max(to)))
        else {
            return Ok(false);
        };
        // An arc along a spline asks for the circle the spline is: proved once, and paid here.
        if let (Curve::Circle(_), Some(EdgeShape::Curve { curve, interval })) =
            (curve, self.ops.of(side).edge(e).map(Edge::shape))
        {
            let reach = self.reach((side, e), x);
            self.arcs
                .prove((side, e), curve, *interval, reach, budget, stop)?;
        }
        // Proved under `Proofs::Sample` too: a place is left out for good, and owes nothing.
        let proof = runs_along(
            self.ops,
            &self.arcs,
            side,
            e,
            curve,
            t,
            [None, None],
            None,
            recorded(x.accuracy()),
            Proofs::Prove,
            budget,
            stop,
        )?;
        Ok(proof == RunProof::Proved)
    }
}

/// The two ends of `x`, each with its parameter: none for an edge that is a point.
fn ends(x: Edge<'_>) -> impl Iterator<Item = (VertexId, f64)> {
    let at = match x.shape() {
        EdgeShape::Curve { interval, .. } => Some([interval.min(), interval.max()]),
        EdgeShape::Collapsed => None,
    };
    at.into_iter()
        .flat_map(move |at| x.ends().into_iter().zip(at))
}

/// The parameter in `over` at which `x`, an edge of `side`, is nearest to `at`, where it is within
/// `reach` of it there.
fn beside(
    side: Side,
    x: Edge<'_>,
    over: &Extent1d,
    at: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let EdgeShape::Curve { curve, .. } = x.shape() else {
        return Ok(None);
    };
    let foot = foot_within(curve, over, at, budget, stop)
        .map_err(|err| curve_failed(err, x.id(), side))?;
    Ok((curve.point(foot).distance(at) <= reach).then_some(foot))
}

/// Whether `e` is straight to `tol` over its whole length.
fn straight(e: Edge<'_>, tol: f64) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The end of `e` that is not `v`, where the other one is.
fn far_end(e: Edge<'_>, v: VertexId) -> Option<VertexId> {
    let [a, b] = e.ends();
    match (a == v, b == v) {
        (true, false) => Some(b),
        (false, true) => Some(a),
        _ => None,
    }
}
