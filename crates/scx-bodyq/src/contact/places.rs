// Written for solidcorex. Apache-2.0.
//! Every place where two bodies are nearest, and how their gap changes when one of them moves a
//! little ([`nearest_places`], [`NearestPlaces::rate`]).
//!
//! [`contact`](super::contact) brackets the least distance and names one pair of points that
//! reaches it. That pair does not say whether it is the only one, and the change of the gap depends
//! on that: a pin centred in its bore comes nearer to the wall whichever way it is shifted, and no
//! single pair of points shows it. This query lists them all.
//!
//! **A place** is a set of pairs of points, one of each boundary, all as far apart as each other,
//! from which no small move of the two points along their boundaries brings them nearer: a pair of
//! points, a [`Run`] along two curves (a pin beside a wall), or an area, where two faces keep one
//! distance (parallel planes, a pin centred in its bore). Pairs that touch in one place are one
//! place whatever faces they lie on, so a bore cut into two halves gives one area with two pairs of
//! faces.
//!
//! **The list is complete** within the reach asked for. Any pair of points no farther apart than
//! the gap and `within` can be brought nearer along the two boundaries until it ends in a listed
//! place. The least distance itself is therefore at listed places only. The boundaries count and
//! not the solids: beyond a wall thinner than `within` the wall's far side is a place too.
//!
//! **The method.** A least distance between two boundaries is one between two of their parts: the
//! inside of a face, the inside of an edge, or a vertex. The pairs of parts whose boxes come near
//! enough are read one by one (`places/parts.rs`):
//!
//! 1. Two parts that share an axis or a direction (parallel planes, a pin in its bore, a rim over a
//!    flat, a rod along a wall) are read in the section across it, where they are lines and circles
//!    (`places/section.rs`). What is nearest there holds along the axis or round it: a run or an
//!    area, cut to the two faces (`places/cover.rs`).
//! 2. Two planes, cylinders, spheres, straight edges or vertices in any other position have closed
//!    forms.
//! 3. For any other pair one part is read by its parameters and, where the other is a plane, a
//!    cylinder, a cone, a sphere, a torus, a line, a circle or a point, by the distance from that,
//!    which leaves at most two unknowns (`places/least.rs`). Boxes of the parameters are dropped
//!    where the distance is proved too great, to rise in one direction, or to curve down. In a box
//!    where it is proved to curve up in every direction there is one least place, and Newton's
//!    steps find it. Every bound is an interval, rounded outward.
//!
//! A least place of an edge or a vertex is dropped where moving into a face beside it brings the
//! two nearer (`places/slide.rs`). Where the edge or the vertex is stored off the faces a slope at
//! the start is not enough: the way down is followed until it has made up that step
//! (`places/descent.rs`). One stored nearer than the faces beside it lead to is a place of its own.
//! So may a seam be, or the vertex where a circle closes. What is left is united where it touches.
//!
//! **Two limits of floating point.** Where the distance grows with the fourth power about its least
//! value, as over a line that touches the circle below it, it is level to rounding over a length
//! below a micron, and any point of that is the place (`least::LEVEL_MOST`). And two
//! boundaries that cross by no more than coincidence count as touching.
//!
//! **What it does not answer** it says. A budget that runs out, and two surfaces that keep nearly
//! one distance along a line none of the forms above knows (two spline faces that follow each
//! other), end in [`ContactError::Short`] with the places found so far as [`SomePlaces`], a type of
//! its own that has no rate. So do a spline face that bends sharply inside, and a cone that touches
//! a cylinder all along a line: at any gap above that the line is a [`Run`]. Boundaries that cross
//! have a gap of 0 all along the crossing, which is no place, and are refused by name
//! ([`BodyqRefusal::Crossing`]).
//!
//! **The work** is counted in units of the budget. Pairs of parts whose boxes lie apart cost
//! nothing, but the boxes of one large face reach all over it, so two plates facing each other cost
//! about the square of the number of holes in them.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::ControlFlow;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{Brep, EdgeShape, Entity, FaceId, Use};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{Aim, Bracket, Short};

use super::{ContactError, Reached, Witness, cut};
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::coincidence;

mod area;
mod cover;
mod descent;
mod gather;
mod knots;
mod least;
mod parts;
mod rate;
mod section;
mod shape;
mod slide;
mod tie;

use least::Halt;
use parts::{Side, Sizes};
use rate::Track;
pub use rate::{GapRate, RateBracket, SmallMotion};

/// The places where two boundaries are nearest, proved complete ([`nearest_places`]).
#[derive(Debug, Clone)]
pub struct NearestPlaces {
    gap: Bracket,
    within: f64,
    places: Vec<Place>,
}

impl NearestPlaces {
    /// The least distance between the two boundaries.
    #[must_use]
    pub const fn gap(&self) -> Bracket {
        self.gap
    }

    /// The reach the list is complete for: every place no farther than the gap and this is listed.
    #[must_use]
    pub const fn within(&self) -> f64 {
        self.within
    }

    /// The places, the nearest first.
    #[must_use]
    pub fn places(&self) -> &[Place] {
        &self.places
    }

    /// The places as near as the gap: those not proved to be farther than it.
    pub fn nearest(&self) -> impl Iterator<Item = &Place> {
        self.places
            .iter()
            .filter(|p| p.gap.lower() <= self.gap.upper())
    }

    /// How fast the gap changes when the second body makes the small motion `motion`, and when it
    /// makes the opposite one: millimetres of gap for each unit of the motion.
    ///
    /// Each is the least of `n . (t + w x (b - o))` over the nearest pairs of points, `n` the
    /// direction from the first body's point to the second's point `b`, `t` the shift and `w` the
    /// turn about `o`. That is the derivative of a least value to one side [Danskin 1966]. The two
    /// are equal and opposite where the gap has a derivative along the motion, and are not where
    /// the nearest places disagree. Only the places as near as the gap count ([`Self::nearest`]),
    /// and of those the pairs that may be, so the number is the rate of the gap itself.
    ///
    /// Which of several pairs is the nearest may be closer than the rounding of the coordinates:
    /// a pin 1e-13 off the middle of its bore is nearest along one line, and one in the middle all
    /// over. Pairs count as equally near only where the stored numbers prove it. Where they do
    /// not, any one may be the nearest alone, and the bracket reaches from the least rate of them
    /// all to the greatest: then its width is what is not known.
    ///
    /// Where the boundaries touch, there is no direction from one point to the other. The common
    /// normal of the two boundaries, out of the first body, takes its place, and a rate below 0
    /// presses the bodies into each other.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::NotFinite`] for a motion with a number that is not finite, or whose rate is
    /// not; [`BodyqRefusal::NoCommonNormal`] where the boundaries touch at two edges, at a vertex
    /// and an edge or at two vertices, or on faces with no outward side. So it is where such a
    /// touch may be the only one: faces that touch beside it count only where the stored numbers
    /// prove that they do.
    pub fn rate(&self, motion: &SmallMotion) -> Result<GapRate, BodyqError> {
        rate::gap_rate(self.nearest(), self.gap.upper(), motion)
    }
}

/// The places found before a search ended ([`nearest_places`]): there may be others, and the
/// nearest may be among them.
#[derive(Debug, Clone)]
pub struct SomePlaces {
    /// The least distance between the two boundaries, as far as it is proved.
    pub gap: Bracket,
    /// The places found, the nearest first.
    pub places: Vec<Place>,
}

impl Reached for SomePlaces {
    fn gap(&self) -> Bracket {
        self.gap
    }
}

/// A place where two boundaries are nearest ([`nearest_places`]).
#[derive(Debug, Clone)]
pub struct Place {
    /// How far apart its pairs of points are. Where an edge or a vertex is stored a little nearer
    /// than the run or the area it belongs to, the two are one place, and this is the distance of
    /// the nearer.
    pub gap: Bracket,
    /// What its pairs of points make up.
    pub spread: Spread,
    /// One of its pairs: the pair itself, one in the middle of the longest piece of a run, or one
    /// inside an area.
    pub witness: Witness,
    /// The faces, edges and vertices it lies on, the first body's and the second's: those of the
    /// witness first, faces before edges before vertices.
    pub on: Vec<[Entity; 2]>,
    /// Its pairs as the rate reads them.
    tracks: Vec<Track>,
}

/// What the pairs of points of a [`Place`] make up.
#[derive(Debug, Clone, PartialEq)]
pub enum Spread {
    /// One pair.
    Pair,
    /// Pairs along two curves, in one or more pieces.
    Run(Vec<Run>),
    /// Pairs all over two faces, or over several pairs of faces that join. An edge or a vertex may
    /// stand for one of the two where it runs along the middle of a round face.
    Area(Vec<[Entity; 2]>),
}

/// One side of a [`Run`].
#[derive(Debug, Clone, PartialEq)]
pub enum RunSide {
    /// A curve.
    Curve(Curve),
    /// One point, as near to all of the other side: a corner in the middle of a round face.
    Point(Point3),
}

impl RunSide {
    /// The point at the parameter `t`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Curve(c) => c.point(t),
            Self::Point(p) => *p,
        }
    }

    /// The parameter in `from..to` of the point nearest to `p` on a line or a circle. `None` for a
    /// point and for another curve.
    fn parameter(&self, p: Point3, [from, to]: [f64; 2]) -> Option<f64> {
        match self {
            Self::Point(_) => None,
            Self::Curve(Curve::Circle(c)) => {
                let q = c.frame().to_local(p);
                let t = fmath::atan2(q.y, q.x) * c.sense().sign();
                if !from.is_finite() {
                    return Some(t);
                }
                // the turn that lies in the stretch, or nearest to it
                let turn = core::f64::consts::TAU;
                let t = t + ((0.5 * (from + to) - t) / turn).round() * turn;
                Some(t.clamp(from, to))
            }
            Self::Curve(c) => {
                let l = c.as_line()?;
                let d = l.direction();
                Some(((p - l.origin()).dot(d) / d.length_squared()).clamp(from, to))
            }
        }
    }

    /// About how long the stretch is: exact for a line and a circle.
    fn length(&self, [from, to]: [f64; 2]) -> f64 {
        match self {
            Self::Point(_) => 0.0,
            Self::Curve(c) => {
                let [d] = c.jet::<1>(0.5 * (from + to), Approach::Above).d;
                d.length() * (to - from)
            }
        }
    }
}

/// The work of a search and the caller's stop.
struct Work<'b> {
    budget: &'b mut Budget,
    stop: &'b Stop,
}

impl Work<'_> {
    fn charge(&mut self, units: u64) -> Result<(), BodyqError> {
        self.stop.check()?;
        self.budget.charge(units)?;
        Ok(())
    }
}

/// A piece of a place along two curves: at each parameter from `from` to `to` the point of `a` and
/// the point of `b` are a nearest pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    /// The points of the first body.
    pub a: RunSide,
    /// The points of the second body.
    pub b: RunSide,
    /// Where the piece starts.
    pub from: f64,
    /// Where it ends.
    pub to: f64,
}

impl scx_brep::Located for Place {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.witness.loci()
    }
}

impl scx_brep::Located for SomePlaces {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.places
            .iter()
            .flat_map(scx_brep::Located::loci)
            .collect()
    }
}

/// Every place where the faces `faces_a` of `a` and the faces `faces_b` of `b`, their edges and
/// vertices among them, are nearest, to within `within` millimetres of their gap (the module's note
/// says what a place is and what the list proves).
///
/// # Errors
///
/// [`ContactError::Short`] with the places found so far when the budget runs out, `stop` is set, or
/// two parts of the boundaries keep nearly one distance in a way that cannot be told apart in
/// floating point; [`ContactError::Query`] with [`BodyqRefusal::Tolerance`] for a `within` that is
/// not finite or is below 0, [`BodyqRefusal::EmptyBody`] for an empty list,
/// [`BodyqRefusal::NoEntity`] for a face the body does not have, and [`BodyqRefusal::Crossing`]
/// where the boundaries cross.
pub fn nearest_places(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NearestPlaces, ContactError<SomePlaces>> {
    if !(within.is_finite() && within >= 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance).into());
    }
    let (faces_a, faces_b) = (parts::listed(a, faces_a)?, parts::listed(b, faces_b)?);
    let near = near_gap(a, &faces_a, b, &faces_b, within, budget, stop)?;
    let mut search = Search {
        within,
        least: near.upper(),
        lower: near.lower(),
        first: near,
        finds: Vec::new(),
        closures: [BTreeMap::new(), BTreeMap::new()],
        touch: touch_of(a, b),
        off: 0.0,
        at: [
            Entity::Face(first_of(&faces_a)?),
            Entity::Face(first_of(&faces_b)?),
        ],
    };
    let mut work = Work { budget, stop };
    match search.run(a, &faces_a, b, &faces_b, &mut work) {
        Ok(()) => search.done(&mut work),
        Err(Halt::Cross) => {
            let [a, b] = search.at;
            Err(BodyqError::Refused(BodyqRefusal::Crossing { a, b }).into())
        }
        Err(Halt::Fine) => Err(search.short(Short::Precision)),
        Err(Halt::Cut(e)) => Err(cut(e, search.some())),
    }
}

/// Whether the edge of `u` is no longer than a point: the apex of a cone or the pole of a sphere.
fn is_collapsed(u: Use<'_>) -> bool {
    matches!(u.edge().shape(), EdgeShape::Collapsed)
}

/// The share of a caller's budget, and the most work, the first look at the gap may take
/// ([`near_gap`]): a bound on the work, not a tolerance.
const FIRST_LOOK: u64 = 8;
const FIRST_LOOK_MOST: u64 = 2048;
const SECOND_LOOK_MOST: u64 = 512;

/// The steps for each find that a search cut short may take to join them: a bound on the work.
const JOINS: u64 = 64;

/// The distance two boundaries count as touching at.
fn touch_of(a: &Brep, b: &Brep) -> f64 {
    coincidence(a, None).max(coincidence(b, None))
}

/// A first bracket of the gap by [`super::faces_contact`]'s search, cut short once the boundaries
/// are proved apart. Its upper end bounds what the search below has to look at, and a lower end
/// above 0 spares it the crossings.
fn near_gap(
    a: &Brep,
    faces_a: &[FaceId],
    b: &Brep,
    faces_b: &[FaceId],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, ContactError<SomePlaces>> {
    // that search has the ends of the edges and not the vertices, which may be stored nearer
    let off = parts::vertices_off(a, faces_a) + parts::vertices_off(b, faces_b);
    let near = |g: Bracket| {
        let lower = (g.lower() - off).max(0.0).min(g.lower());
        Bracket::new(lower, g.upper()).unwrap_or(g)
    };
    let mut look = |aim: Aim, most: u64| {
        let mut own = Budget::new((budget.remaining() / FIRST_LOOK).min(most));
        let got = super::faces_contact(a, faces_a, b, faces_b, aim, &mut own, stop);
        budget.record(own.used());
        match got {
            Ok(g) => Ok(near(g.gap)),
            Err(ContactError::Short { reached, why }) if why == Short::Stopped => {
                let reached = SomePlaces {
                    gap: near(reached.gap),
                    places: Vec::new(),
                };
                Err(ContactError::Short { reached, why })
            }
            Err(ContactError::Short { reached, .. }) => Ok(near(reached.gap)),
            Err(ContactError::Query(e)) => Err(e.into()),
        }
    };
    let touch = touch_of(a, b);
    let aim = Aim::Decide {
        allowance: 0.0,
        width: touch,
    };
    let first = look(aim, FIRST_LOOK_MOST)?;
    if first.upper().is_finite() {
        return Ok(first);
    }
    // proved apart by the boxes alone: a pair of points no farther than need be bounds the search
    let aim = Aim::Width(within.max(first.lower()).max(touch));
    let second = look(aim, SECOND_LOOK_MOST)?;
    let lower = first.lower().max(second.lower()).min(second.upper());
    Ok(Bracket::new(lower, second.upper()).unwrap_or(second))
}

fn first_of(faces: &[FaceId]) -> Result<FaceId, BodyqError> {
    faces
        .first()
        .copied()
        .ok_or(BodyqError::Refused(BodyqRefusal::EmptyBody))
}

/// A search for the places.
struct Search {
    within: f64,
    /// The gap is no more than this.
    least: f64,
    /// It is no less than this.
    lower: f64,
    /// The first bracket of it.
    first: Bracket,
    finds: Vec<parts::Find>,
    closures: [BTreeMap<Entity, BTreeSet<Entity>>; 2],
    touch: f64,
    /// How far the edges and vertices may stand off their faces.
    off: f64,
    /// The pair read last.
    at: [Entity; 2],
}

impl Search {
    fn run(
        &mut self,
        a: &Brep,
        faces_a: &[FaceId],
        b: &Brep,
        faces_b: &[FaceId],
        work: &mut Work<'_>,
    ) -> Result<(), Halt> {
        let mut side_a = Side::of(a, faces_a, self.touch, work)?;
        let mut side_b = Side::of(b, faces_b, self.touch, work)?;
        self.closures = [side_a.closures(), side_b.closures()];
        let (Some(box_a), Some(box_b)) = (side_a.bx(), side_b.bx()) else {
            return Err(Halt::Fine);
        };
        let all = box_a.union(box_b);
        let far = super::scale(&all);
        let size = far.max(all.max_dimension());
        // a body whose edges stand off its faces is read that much farther
        let off = side_a.stray() + side_b.stray();
        self.off = off;
        // boundaries proved apart do not cross; others may by a touch, which is read as a gap of
        // its depth
        let cross = self.lower <= 0.0;
        // the first bracket is that of the faces: what stands off them may be nearer
        self.lower = (self.lower - off).max(0.0).min(self.lower);
        let slack = parts::SLACK * size;
        let spare = off + slack + if cross { self.touch } else { 0.0 };
        // the pairs whose boxes come within reach, each of them counted
        let boxes: Vec<_> = side_b.patches.iter().map(|q| q.bx).collect();
        let tree = BoxTree::new(&boxes);
        let mut space = Overlaps::new();
        // those with a closed form first, and the nearest boxes first, as what they hold bounds the
        // rest
        let mut order: Vec<(bool, f64, usize, usize)> = Vec::new();
        for (i, p) in side_a.patches.iter().enumerate() {
            work.charge(1)?;
            let reach = self.least + self.within + spare;
            let cut = tree.visit(&p.bx, reach, &mut space, |j, bx| {
                if let Err(e) = work.charge(1) {
                    return ControlFlow::Break(e);
                }
                let apart = p.bx.min_distance(bx);
                if let Some(q) = side_b.patches.get(j).filter(|_| apart <= reach) {
                    // no two points of the pair are farther apart than the two boxes reach
                    let both = p.bx.union(q.bx);
                    self.least = self.least.min((both.max() - both.min()).length());
                    order.push((!p.is_closed(q, slack), apart, i, j));
                }
                ControlFlow::Continue(())
            });
            if let ControlFlow::Break(e) = cut {
                return Err(e.into());
            }
        }
        order.sort_by(|x, y| {
            (x.0.cmp(&y.0))
                .then_with(|| x.1.total_cmp(&y.1))
                .then_with(|| (x.2, x.3).cmp(&(y.2, y.3)))
        });
        let mut open = Vec::new();
        for (_, d, i, j) in order {
            let most = self.least + self.within + spare;
            if d > most {
                continue;
            }
            if let (Some(p), Some(q)) = (side_a.patches.get(i), side_b.patches.get(j)) {
                self.at = [p.entity, q.entity];
            }
            let sizes = Sizes {
                slack,
                far,
                touch: self.touch,
                most,
                cross,
            };
            let found = parts::solve(&mut side_a, i, &mut side_b, j, sizes, work)?;
            // one stored off its faces may be nearer than any point the way down leads to, and a
            // spline may turn away at once: it is a place until the way is followed
            let told = side_a.has_true_slopes(i) && side_b.has_true_slopes(j);
            for mut f in found {
                self.least = self.least.min(f.gap.hi);
                if f.fallen && !told {
                    f.fallen = false;
                    open.push(self.finds.len());
                }
                self.finds.push(f);
            }
        }
        let most = self.least + self.within;
        let sizes = Sizes {
            slack,
            far,
            touch: self.touch,
            most,
            cross,
        };
        for i in open {
            // the nearest of all stays, and what is out of reach is left out
            if let Some(f) = self.finds.get_mut(i)
                && f.gap.lo > self.least
                && f.gap.lo <= most
            {
                self.at = f.on;
                f.fallen = descent::leads_nearer(&mut side_a, &mut side_b, f, &sizes, work)?;
            }
        }
        Ok(())
    }

    /// The finds within reach.
    fn near(&self) -> Vec<parts::Find> {
        let most = self.least + self.within;
        // one that is proved to lead nearer is no place, and is kept only where its own numbers may
        // make it the nearest of all
        let near = self
            .finds
            .iter()
            .filter(|f| f.gap.lo <= if f.fallen { self.least } else { most });
        near.cloned().collect()
    }

    /// The places of the finds within reach, each step of joining them counted by `go_on`.
    fn places(
        &self,
        go_on: impl FnMut() -> Result<(), BodyqError>,
    ) -> Result<Vec<Place>, BodyqError> {
        gather::gather(self.near(), &self.closures, self.touch, self.off, go_on)
    }

    /// The complete answer. A gap below every place found has none of them for its own: something
    /// was missed, and the list is no answer.
    fn done(self, work: &mut Work<'_>) -> Result<NearestPlaces, ContactError<SomePlaces>> {
        let places = match self.places(|| work.charge(1)) {
            Ok(places) => places,
            Err(e) => return Err(cut(e, self.some())),
        };
        let lowest = places
            .iter()
            .map(|p| p.gap.lower())
            .fold(f64::INFINITY, f64::min);
        let gap = Bracket::new(self.lower.max(lowest).min(self.least), self.least);
        match gap {
            Some(gap) if lowest <= self.least => Ok(NearestPlaces {
                gap,
                within: self.within,
                places,
            }),
            _ => Err(ContactError::Short {
                reached: SomePlaces {
                    gap: self.bracket(),
                    places,
                },
                why: Short::Precision,
            }),
        }
    }

    fn bracket(&self) -> Bracket {
        Bracket::new(self.lower.min(self.least), self.least).unwrap_or(self.first)
    }

    /// What is found so far. The search has ended, so joining the finds has a small budget of its
    /// own; where that runs out each find is given for itself.
    fn some(&self) -> SomePlaces {
        let mut own = Budget::new(JOINS * (1 + self.finds.len() as u64));
        let joined = self.places(|| Ok(own.charge(1)?));
        SomePlaces {
            places: joined.unwrap_or_else(|_| gather::single(self.near(), self.touch)),
            gap: self.bracket(),
        }
    }

    fn short(&self, why: Short) -> ContactError<SomePlaces> {
        ContactError::Short {
            reached: self.some(),
            why,
        }
    }
}
