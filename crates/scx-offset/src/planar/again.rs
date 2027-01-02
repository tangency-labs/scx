// Written for solidcorex. Apache-2.0.
//! The edges of the raw offset that close on the way, and those that come in their place.
//!
//! An edge of the faces `x` and `y` closes where the faces `c` and `d` that end it run into one another.
//! From there on `c` and `d` share an edge, between `x` and `y`. A raw offset that keeps the edge it had,
//! turned round, counts the piece between the four planes once too often or once too little. Stock over
//! stock is stock and a gap in a gap is open, so often that does not show, but where the one more stands in
//! the air the body keeps a lump there. And the edges beside it, which now end at the new edge, may close
//! in their turn, of which the old edge knows nothing.
//!
//! That is not always wrong. A step's riser that the tread has gone past is meant to come back turned over, and
//! its edges have closed as those of a roof do. The body does not tell the two apart. So wherever an edge turned the raw
//! offset is taken along on a copy ([`Net::follow`]) before anything is built: edge after edge, in the order they
//! close, it is given the edge that comes, and a face of three corners is taken out as it closes, or one of four
//! between two level edges. Its planes stay as they are. The copy is read in place of the raw offset where that is told
//! ([`Went::told`]), or where the body made of the other is refused for a piece counted wrong at an edge that turned
//! (row `PF11636`).
//!
//! **What is told.** A piece counted wrong need not be refused: a roof run that goes up past the end of the falling run
//! beside it left a tongue of stock under that one, turned over, without a word (row `PF12653`). Nor need it have the
//! back of a face: where a run comes up level with another as a wall goes in, the lump looks the way they do (row
//! `PF13231`). Nor has a face a back that is used up by the end ([`Left::Spent`]). So what is told there is read from
//! the start where there is one, where two faces end on one plane from two places, and where two that moved meet at
//! the edge. Else the back of a face has to show first: a lip that is meant to stand, where one face alone moved past
//! one that stays, may be told like a roof's end.
//!
//! Which faces run on past their ends when an edge gives way tells a roof from a step ([`Ran`]): on a roof
//! those that moved, or that a moved one ended; beside a step that sank a floor would that stays, and there the riser
//! comes back turned over. That is told of the edges that gave way at common corners, whatever else closes in the same
//! move. In the body made from the copy no face round such an edge, or round one the first reading was refused for,
//! may have its back; the riser of a step elsewhere may.
//!
//! **A lip.** A wall that goes out past the end of a roof run takes that run along over the slope beside it. That lip is
//! meant to stand ([`Ran::Over`]). Where the slope is used up at the end of the move there is nothing for it to stand
//! over, and what is left of it is a piece counted wrong. Nor is there a lip where a second face that moves is at the
//! edges that gave way there: the faces end on one another, and the move is read from the copy ([`Went::reads_whole`]).
//!
//! **Level.** Two faces that come onto one plane from two places keep a way each ([`Builder::moved`]): their corners
//! close as they do a hair short of level. The plane they end on is one.
//!
//! **Where some faces go in and some out** (a pocket's wall into the stock, its ceiling down; row `PF12881`) there is
//! no body as given to hold the raw offset to (`Given`). There more is told: one where an edge gave way to a face
//! that stays, if faces that go opposite ways come together there. Where one that stays closed whole, as at a step
//! elsewhere or where a moved face goes past its neighbour, nothing is changed.
//!
//! **The order.** The planes keep their directions, so every corner goes evenly along a line, and an
//! edge closes where a linear function of the part of the move is zero. That part is known to a bound
//! ([`Meet::off`]). An edit changes the two corners of its edge, and those of the face that goes with it or of the edge
//! beside it that is taken whole. Edges with none of those come out the same whichever goes first: a corner beside
//! them that is changed about then stands where it stood. One with such a corner does not, and where the
//! bounds of the two overlap the order is not told. The three edges of a face of three corners close as one, where
//! its plane and the three round it have a point in common. So do two edges of a face of four whose other two run
//! level: that is asked at both, over the length there is.
//!
//! **It ends.** An edge closes where four planes have a point in common, which planes that keep their directions have
//! once at most. So no four are gone through twice, and where rounding asks for it nothing is told.
//!
//! **What is left as it is.** A corner of more than three edges, and an edge where the one that would come bounds no
//! stock with the faces there. An edge that closes at such a corner stands on, turned round
//! ([`Followed::unread`]).
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use super::{APART, Builder, In, Key, Pl, Poly, Src, ZERO, get, meet3};
use crate::between::read;
use crate::error::OffsetError;

/// What an edge of the body as given has to be longer than to be told to close, in zones: one of just that length is
/// not. The corners of one hardly longer than the resolution are joined on some planes and not on others.
const LEAST: f64 = 1.25;

/// An edge of the raw offset by its corners, the lesser first.
pub(super) type Pair = (usize, usize);

/// How the raw offset is read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Reading {
    /// As it stands, the edges that closed on the way turned round: with those for which the body was refused.
    Stands(BTreeSet<Pair>),
    /// Taken along past them. Each of these has to give way.
    Along(BTreeSet<Pair>),
}

impl Reading {
    /// Notes that the body is refused for the edge `at`.
    pub(super) fn wrong(&mut self, at: Pair) {
        if let Self::Stands(all) = self {
            all.insert(at);
        }
    }

    /// The other reading, where the first one was refused for an edge that turned.
    pub(super) fn again(self) -> Option<Self> {
        match self {
            Self::Stands(all) if !all.is_empty() => Some(Self::Along(all)),
            _ => None,
        }
    }
}

/// What came of taking the raw offset along.
#[derive(Debug)]
pub(super) struct Followed {
    /// Its edges at the end.
    pub edges: BTreeSet<Pair>,
    /// By polygon, the part of the move at which its first edge closed, at the earliest.
    pub since: BTreeMap<usize, f64>,
    /// The edges that closed at a corner of more than three edges, but for those with a piece thinner than the
    /// resolution. They stand yet, turned round.
    pub unread: BTreeSet<Pair>,
}

/// How far the raw offset could be taken along.
#[derive(Debug)]
pub(super) struct Went {
    /// The edges that gave way, in that order.
    pub gave: Vec<Gave>,
    /// `None` where the refusal has to stay.
    pub at: Option<Followed>,
}

impl Went {
    /// For each edge that gave way whether it is told what ran on there: every edge that gave way at a corner it has
    /// in common with it, or with one that has, did so to a face that moved or that a moved one ended
    /// ([`Ran::Moved`]), or closed a face with none running on past it ([`Ran::NobodyAtEnd`], and where the faces go
    /// both ways [`Ran::Nobody`]): that one is used up, and what comes out turned over is a lump. A step elsewhere in
    /// the same move has no part in it, and says nothing of it.
    ///
    /// Where the faces go both ways, `ways` says how far each one goes. There is no body as given then to hold the
    /// raw offset to, and it is told as well, whoever ran on, where faces that go opposite ways come together; but
    /// not where one that stays closed whole, as the riser of a step does or a neighbour the moved face goes past.
    /// Whether that one is to stop there is not for this to say.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn told(
        &self,
        ways: Option<&BTreeMap<Src, f64>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        if self.at.is_none() {
            return Ok(vec![false; self.gave.len()]);
        }
        let roots = self.groups(budget, stop)?;
        let goes = |f: &Src| ways.and_then(|w| w.get(f)).copied().unwrap_or(0.0);
        let [mut stays, mut past, mut goes_in, mut goes_out] = [const { BTreeSet::new() }; 4];
        for (i, gave) in self.gave.iter().enumerate() {
            read(budget, gave.faces.len(), stop)?;
            let root = get(&roots, i, i);
            let blocks = match gave.ran {
                Ran::Stays | Ran::Over => true,
                // A lip may stand where it went on after that.
                Ran::Nobody => ways.is_none(),
                Ran::Moved | Ran::NobodyAtEnd => false,
            };
            if blocks {
                stays.insert(root);
            }
            if gave.whole && gave.faces.first().is_some_and(|f| goes(f) == 0.0) {
                past.insert(root);
            }
            if gave.faces.iter().any(|f| goes(f) < 0.0) {
                goes_in.insert(root);
            }
            if gave.faces.iter().any(|f| goes(f) > 0.0) {
                goes_out.insert(root);
            }
        }
        let told = roots.iter().map(|&root| {
            let meet = goes_in.contains(&root) && goes_out.contains(&root);
            !stays.contains(&root) || meet && !past.contains(&root)
        });
        Ok(told.collect())
    }

    /// Whether the move is read from the raw offset taken along, whoever ran on: every edge that closed was taken through,
    /// and at the edges that gave way at common corners there are two faces that moved, each time, or one that moved is
    /// used up itself. There the lip one face alone leaves over one that stays ([`Ran::Over`]) is not what was asked, or
    /// there is no face left to make it: the faces end on one another as they do on the way, by whatever
    /// distances they go. A face that moved by itself elsewhere in the same move keeps its lip, and so does all else
    /// there.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn reads_whole(
        &self,
        ins: &[In],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        if self.gave.is_empty() || !self.at.as_ref().is_some_and(|at| at.unread.is_empty()) {
            return Ok(false);
        }
        read(budget, ins.len(), stop)?;
        let moved = ins.iter().filter(|i| i.d != 0.0);
        let moved: BTreeSet<Src> = moved.map(|i| Src::Face(i.id)).collect();
        let roots = self.groups(budget, stop)?;
        let mut at: BTreeMap<usize, Place> = BTreeMap::new();
        for (gave, &root) in self.gave.iter().zip(&roots) {
            read(budget, gave.faces.len(), stop)?;
            let place = at.entry(root).or_default();
            for &f in gave.faces.iter().filter(|f| moved.contains(f)) {
                place.two |= *place.one.get_or_insert(f) != f;
            }
            place.two |= gave.whole && gave.faces.first().is_some_and(|f| moved.contains(f));
        }
        Ok(at.values().all(|x| x.two))
    }

    /// For each edge that gave way the first one of those it has a corner in common with, or that have one with such a
    /// one.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn groups(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<usize>, OffsetError> {
        let mut to: Vec<usize> = (0..self.gave.len()).collect();
        let mut at: BTreeMap<usize, usize> = BTreeMap::new();
        for (i, gave) in self.gave.iter().enumerate() {
            read(budget, gave.corners.len(), stop)?;
            for &corner in &gave.corners {
                union_find::join(&mut to, *at.entry(corner).or_insert(i), i);
            }
        }
        Ok((0..to.len())
            .map(|i| union_find::root(&mut to, i))
            .collect())
    }
}

/// What moved at the edges that gave way at common corners.
#[derive(Debug, Default)]
struct Place {
    /// One that moved.
    one: Option<Src>,
    /// Whether there is another, or nothing left of that one.
    two: bool,
}

/// An edge that gave way, with the face it closed or to the edge that came in its place.
#[derive(Debug)]
pub(super) struct Gave {
    pub pair: Pair,
    /// Whether a face closed whole with it.
    pub whole: bool,
    /// Whether that face lay between two that run into one another, as a run of a roof does. The riser of a step lies
    /// between two that run level.
    pub runs_together: bool,
    /// Whether one of the two faces that end the edge stays: those that meet once it has given way.
    pub end_stays: bool,
    /// The faces round it: the one that closed whole, or its own two; then those beside.
    pub faces: Vec<Src>,
    /// Its corners, those at the far ends of the edges beside it, and those that came.
    pub corners: BTreeSet<usize>,
    /// Who runs on there.
    pub ran: Ran,
    /// What is left there at the end of the move.
    pub left: Left,
}

/// What is left at the end of the move where an edge gave way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Left {
    /// Every face round it has some width.
    Wide,
    /// One of its faces is used up, on the way or just at the end: it has no width left, so no back of it shows.
    Spent,
    /// The piece counted wrong there is thinner than the resolution ([`Net::too_thin`]).
    Thin,
}

/// Who runs on past its end where an edge gave way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Ran {
    /// A face that moved, or a face beside one that did, and no other.
    Moved,
    /// None: the face that closed was used up between those round it.
    Nobody,
    /// As [`Self::Nobody`], just at the end of the move: nothing goes on after that.
    NobodyAtEnd,
    /// A face that stays, beside others that do; or it is not told.
    Stays,
    /// As [`Self::Stays`], where the edge that comes is one. The lip there stands over one of the faces round it: where
    /// nothing is left of that at the end of the move there is none, and it is told as [`Self::Moved`].
    Over,
}

impl Gave {
    /// The faces whose back does not stand where the raw offset is read as it was: the one that closed whole, else all
    /// four.
    pub(super) fn own(&self) -> &[Src] {
        let own = if self.whole { 1 } else { self.faces.len() };
        self.faces.get(..own).unwrap_or(&self.faces)
    }
}

/// Where three planes meet, and how far off that may be by rounding.
#[derive(Debug, Clone, Copy)]
struct Meet {
    at: Vec3,
    off: f64,
}

impl Meet {
    /// The sums of [`meet3`] are of nine products each, of unit normals and the constants: each is off by less than 16
    /// roundings of the greatest constant, the determinant by less than 16, and so the quotient by that and as much
    /// of the point, over the determinant.
    fn of(planes: [(Vec3, f64); 3]) -> Option<Self> {
        let [a, b, c] = planes;
        let at = meet3(a, b, c)?;
        let det = a.0.dot(b.0.cross(c.0)).abs();
        let far = a.1.abs().max(b.1.abs()).max(c.1.abs());
        let off = super::rounding(far, at, det);
        off.is_finite().then_some(Self { at, off })
    }
}

/// A corner on its way, from the body as given to the end of the move.
#[derive(Debug, Clone, Copy)]
struct Way {
    from: Vec3,
    to: Vec3,
    /// How far off either may be by rounding.
    off: f64,
}

impl Way {
    fn at(self, t: f64) -> Vec3 {
        self.from + (self.to - self.from) * t
    }
}

/// The raw offset on its way.
pub(super) struct Net<'a> {
    pub polys: &'a mut [Poly],
    pub on: &'a [Key],
    /// The way each polygon's face looks out, `None` for a step's.
    pub out: &'a [Option<Vec3>],
    pub planes: &'a mut Builder,
    /// The edges that have to give way.
    pub wrong: &'a BTreeSet<Pair>,
    /// The three planes of each corner.
    pub corners: BTreeMap<usize, [Key; 3]>,
    pub tol: f64,
}

/// The use of an edge by a polygon: which one, and whether it runs from the lesser corner to the greater.
#[derive(Debug, Clone, Copy)]
struct Use {
    poly: usize,
    up: bool,
}

/// The edges by their corners, with their uses, and the corners beside each corner.
struct Edges {
    uses: BTreeMap<Pair, Vec<Use>>,
    beside: BTreeMap<usize, Star>,
}

/// The corners beside one that has three; `None` where it has more.
type Star = Option<[Option<usize>; 3]>;

/// When an edge closes: the part of the move, and how far off that may be.
#[derive(Debug, Clone, Copy)]
struct When {
    at: f64,
    off: f64,
}

impl When {
    /// Whether it may be no later than `other`.
    fn may_precede(self, other: Self) -> bool {
        self.at - self.off <= other.at + other.off
    }
}

/// An edge that closes.
struct Closing {
    /// Its corners.
    pair: Pair,
    /// The planes of its two faces.
    sides: [Key; 2],
    /// The planes that end it, at either corner.
    ends: [Key; 2],
    /// The four edges beside it: at the first corner on the two sides, then at the second.
    beside: [Beside; 4],
}

/// An edge beside one that closes: the corner `at` they share, the one at the far end, and how long it is
/// when the other one closes.
#[derive(Clone, Copy)]
struct Beside {
    at: usize,
    to: usize,
    along: Vec3,
}

/// A face that closes whole.
struct Gone {
    poly: usize,
    /// Its corners: the edge's two, and the one or two across.
    round: [usize; 4],
    /// The planes over the edge and across.
    over: Key,
    across: Key,
}

/// The faces round an edge that closes.
struct Round {
    /// The way each one looks out.
    out: BTreeMap<Key, Vec3>,
    /// Of the four edges beside it ([`Closing::beside`]) whether each is an outside one, and which way it runs.
    outside: [bool; 4],
    far: [Vec3; 4],
}

impl Round {
    /// Whether an edge of the kind `new` may come among these four.
    fn may_be(&self, new: bool) -> bool {
        self.outside.iter().filter(|&&o| o == new).count() >= 2
    }

    /// Whether three faces bound stock at a corner: the edges `at` of the first one with the other two, and
    /// the `new` one between those, given by whether it is an outside one and which way it runs.
    ///
    /// Of three planes, the edge of two runs under the third where all three edges are outside ones or this one is
    /// an inside one, but not where all three are; else over it.
    fn fits(&self, [x, c, d]: [Key; 3], [i, j]: [usize; 2], new: (bool, Vec3)) -> Option<bool> {
        let edge = |i: usize| Some((*self.outside.get(i)?, *self.far.get(i)?));
        let all = [(d, edge(i)?), (c, edge(j)?), (x, new)];
        let alike = all.iter().all(|e| e.1.0 == new.0);
        let mut fits = true;
        for (third, (outside, run)) in all {
            let h = self.out.get(&third)?.dot(run);
            if h.abs() <= super::SQUARE * run.length() {
                return None;
            }
            fits &= (h < 0.0) == (outside == alike);
        }
        Some(fits)
    }
}

pub(super) const fn key(a: usize, b: usize) -> Pair {
    if a < b { (a, b) } else { (b, a) }
}

/// Takes out the corners that stand twice on end.
fn tidy(pts: &mut Vec<usize>) {
    pts.dedup();
    while pts.len() > 1 && pts.first() == pts.last() {
        pts.pop();
    }
}

impl Net<'_> {
    /// The constant of a plane in the body as given.
    fn from(&self, k: Key) -> f64 {
        self.planes.came.get(k).map_or(f64::NAN, |c| c.0)
    }

    fn meet(&self, keys: [Key; 3]) -> Option<Way> {
        let none = Pl { n: ZERO, c: 0.0 };
        let [a, b, c] = keys.map(|k| get(&self.planes.planes, k, none));
        let [p, q, r] = keys.map(|k| self.from(k));
        let to = Meet::of([(a.n, a.c), (b.n, b.c), (c.n, c.c)])?;
        let from = Meet::of([(a.n, p), (b.n, q), (c.n, r)])?;
        Some(Way {
            from: from.at,
            to: to.at,
            off: from.off.max(to.off),
        })
    }

    fn way(&self, corner: usize) -> Option<Way> {
        self.meet(*self.corners.get(&corner)?)
    }

    /// Takes the raw offset along ([the module](self)).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], each polygon charged its corners at every edge that closes;
    /// [`OffsetError::Stopped`].
    pub(super) fn follow(self, budget: &mut Budget, stop: &Stop) -> Result<Went, OffsetError> {
        let mut gave = Vec::new();
        let at = self.go(&mut gave, budget, stop)?;
        Ok(Went { gave, at })
    }

    /// [`Self::follow`], noting the edges that give way in `gave`.
    fn go(
        mut self,
        gave: &mut Vec<Gave>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Followed>, OffsetError> {
        let mut corners = 0;
        for poly in self.polys.iter_mut() {
            read(budget, poly.pts.len(), stop)?;
            tidy(&mut poly.pts);
            corners += poly.pts.len();
        }
        // The edges as given, those left as they are, and since when each stands between its two corners.
        let given: BTreeSet<Pair> = self.edges(budget, stop)?.uses.into_keys().collect();
        let mut left: BTreeSet<Pair> = BTreeSet::new();
        let mut unread: BTreeSet<Pair> = BTreeSet::new();
        let mut since: BTreeMap<Pair, f64> = BTreeMap::new();
        let mut gone_through: BTreeSet<[Key; 4]> = BTreeSet::new();
        let mut first: BTreeMap<usize, f64> = BTreeMap::new();
        let mut now = 0.0;
        loop {
            let edges = self.edges(budget, stop)?;
            since.retain(|pair, _| edges.uses.contains_key(pair));
            // When each closes, whether or not it can give way.
            let mut closes: BTreeMap<Pair, When> = BTreeMap::new();
            let mut next: Option<(Pair, When)> = None;
            for (&pair, uses) in &edges.uses {
                read(budget, 1, stop)?;
                let came = *since.entry(pair).or_insert(now);
                let Some(when) = self.when(pair, uses, came, given.contains(&pair)) else {
                    continue;
                };
                closes.insert(pair, when);
                if !left.contains(&pair) && next.is_none_or(|n| when.at < n.1.at) {
                    next = Some((pair, when));
                }
            }
            let Some((pair, when)) = next else {
                self.used_up(gave, budget, stop)?;
                let end = self.ended(&given, &since, edges, first, budget, stop)?;
                return Ok(end.map(|mut end| {
                    unread.retain(|pair| end.edges.contains(pair));
                    end.unread = unread;
                    end
                }));
            };
            let closing = self.closing(pair, when, &edges);
            let Some(it) = closing else {
                left.insert(pair);
                if !self.too_thin(pair, &edges) {
                    unread.insert(pair);
                }
                continue;
            };
            let gone = self.shuts(&it, when.at, &edges, budget, stop)?;
            let fits = self.fits(&it, &edges);
            // What closes about then at a corner that changes: with the face, before, or in no order that is told.
            read(budget, closes.len(), stop)?;
            let (u, v) = pair;
            let [a, b, c, d] = it.beside.map(|b| b.to);
            let round = match (&gone, fits) {
                (Some(gone), _) => gone.round.to_vec(),
                (None, Some(_)) => vec![u, v],
                (None, None) => vec![u, v, a, b, c, d],
            };
            let near = closes.iter().filter(|(p, w)| {
                let with = gone.as_ref().is_some_and(|g| {
                    let own = |at| g.round.contains(&at);
                    own(p.0) && own(p.1)
                });
                let beside = round.contains(&p.0) || round.contains(&p.1);
                **p != pair && !with && beside && w.may_precede(when)
            });
            let mut before = false;
            for (p, w) in near {
                if !left.contains(p) || when.may_precede(*w) {
                    return Ok(None);
                }
                before = true;
            }
            let zone = APART * self.tol;
            if before || gone.is_none() && it.beside.iter().any(|b| b.along.length() <= zone) {
                left.insert(pair);
                continue;
            }
            let mut four = [it.sides[0], it.sides[1], it.ends[0], it.ends[1]];
            four.sort_unstable();
            if gone_through.contains(&four) {
                return Ok(None);
            }
            now = when.at.max(now);
            // Before the polygons are gone through and rebuilt, and their corners read before and after.
            read(budget, 3 * corners, stop)?;
            let touched: Vec<usize> = (self.polys.iter().enumerate())
                .filter(|(_, p)| p.pts.iter().any(|at| round.contains(at)))
                .map(|(i, _)| i)
                .collect();
            let last = gone.is_some() && when.at + when.off >= 1.0;
            let mut one = Gave {
                pair,
                whole: gone.is_some(),
                runs_together: gone.is_some() && !self.planes.parallel(it.ends[0], it.ends[1]),
                end_stays: it.ends.iter().any(|&k| !self.moves(k)),
                left: match (self.too_thin(pair, &edges), last) {
                    (true, _) => Left::Thin,
                    (_, true) => Left::Spent,
                    _ => Left::Wide,
                },
                faces: self.beside(&it, gone.as_ref(), &edges),
                corners: BTreeSet::from([u, v, a, b, c, d]),
                ran: match &gone {
                    Some(gone) => match self.runs_on(&it, gone) {
                        Ran::Nobody if last => Ran::NobodyAtEnd,
                        ran => ran,
                    },
                    None if self.goes_on(&it) => Ran::Moved,
                    None if fits == Some(true) => Ran::Over,
                    None => Ran::Stays,
                },
            };
            let pts = |net: &Self| -> BTreeSet<usize> {
                let of = touched.iter().filter_map(|&i| net.polys.get(i));
                of.flat_map(|p| p.pts.iter().copied()).collect()
            };
            let stood = pts(&self);
            let went = match gone {
                Some(gone) => self.shut(&it, &gone),
                None => match fits {
                    Some(fits) => fits && self.turn(&it),
                    None => self.sweeps(&it, when.at, &edges),
                },
            };
            if went {
                one.corners.extend(pts(&self).difference(&stood));
                gave.push(one);
                gone_through.insert(four);
                let early = (when.at - when.off).max(0.0);
                for i in touched {
                    first.entry(i).or_insert(early);
                }
                corners = self.polys.iter().map(|p| p.pts.len()).sum();
            } else {
                left.insert(pair);
            }
        }
    }

    /// Whether the piece between the four planes at the edge `pair`, which is counted wrong where that stands on turned
    /// round, is thinner than the resolution at the end of the move: one of its corners lies less than that off the
    /// plane across. Nothing of it is left in the body then.
    fn too_thin(&self, pair: Pair, edges: &Edges) -> bool {
        let thin = || {
            let &[p, q] = edges.uses.get(&pair)?.as_slice() else {
                return None;
            };
            let (x, y) = (*self.on.get(p.poly)?, *self.on.get(q.poly)?);
            let end = |at: usize| {
                let mut other = self.corners.get(&at)?.iter().filter(|&&k| k != x && k != y);
                other.next().copied().filter(|_| other.next().is_none())
            };
            let all = [x, y, end(pair.0)?, end(pair.1)?];
            let mut thin = false;
            for i in 0..4 {
                let plane = self.planes.planes.get(*all.get(i)?)?;
                let [a, b, c] = [1, 2, 3].map(|k| all.get((i + k) % 4).copied());
                // Three that run along one line have no corner: the piece goes on there.
                let at = self.meet([a?, b?, c?]);
                thin |= at.is_some_and(|at| (plane.n.dot(at.to) - plane.c).abs() < self.tol);
            }
            Some(thin)
        };
        thin().unwrap_or(false)
    }

    /// Notes the edges of `gave` with a face that has no width left at the end, and tells those with a lip
    /// ([`Ran::Over`]) over one that stays.
    fn used_up(
        &self,
        gave: &mut [Gave],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        read(budget, gave.len(), stop)?;
        if gave.is_empty() {
            return Ok(());
        }
        // Each with whether it stays.
        let mut spent = BTreeMap::new();
        for (poly, &on) in self.polys.iter().zip(self.on) {
            read(budget, poly.pts.len(), stop)?;
            if self.has_no_width(&poly.pts) {
                spent.insert(poly.src, !self.moves(on));
            }
        }
        for gave in gave {
            read(budget, gave.faces.len(), stop)?;
            let stays = || gave.faces.iter().filter_map(|f| spent.get(f));
            if gave.left == Left::Wide && stays().next().is_some() {
                gave.left = Left::Spent;
            }
            if gave.ran == Ran::Over && stays().any(|&s| s) {
                gave.ran = Ran::Moved;
            }
        }
        Ok(())
    }

    /// Whether the corners `pts` lie in one line at the end of the move, within the zone.
    fn has_no_width(&self, pts: &[usize]) -> bool {
        let to: Option<Vec<Vec3>> = pts.iter().map(|&p| Some(self.way(p)?.to)).collect();
        let Some(to) = to else {
            return false;
        };
        let Some(&from) = to.first() else {
            return true;
        };
        let far = to.iter().map(|&p| p - from);
        let far = far.fold(ZERO, |a, b| if b.length() > a.length() { b } else { a });
        to.iter()
            .all(|&p| far.cross(p - from).length() <= self.tol * far.length())
    }

    /// At the end: `None` where one that had to give way stands yet, or one that came turned round itself.
    fn ended(
        &self,
        given: &BTreeSet<Pair>,
        since: &BTreeMap<Pair, f64>,
        edges: Edges,
        first: BTreeMap<usize, f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Followed>, OffsetError> {
        read(budget, self.wrong.len(), stop)?;
        if self.wrong.iter().any(|pair| edges.uses.contains_key(pair)) {
            return Ok(None);
        }
        let near = APART * self.tol;
        for (&pair, &since) in since.iter().filter(|(pair, _)| !given.contains(pair)) {
            read(budget, 1, stop)?;
            let Some((a, b)) = self.way(pair.0).zip(self.way(pair.1)) else {
                return Ok(None);
            };
            let was = b.at(since) - a.at(since);
            if was.length() > near && (b.to - a.to).dot(was) < -near * was.length() {
                return Ok(None);
            }
        }
        Ok(Some(Followed {
            edges: edges.uses.into_keys().collect(),
            since: first,
            unread: BTreeSet::new(),
        }))
    }

    fn edges(&self, budget: &mut Budget, stop: &Stop) -> Result<Edges, OffsetError> {
        let mut uses: BTreeMap<Pair, Vec<Use>> = BTreeMap::new();
        let mut beside: BTreeMap<usize, Star> = BTreeMap::new();
        for (poly, p) in self.polys.iter().enumerate() {
            read(budget, p.pts.len(), stop)?;
            let next = p.pts.iter().cycle().skip(1);
            for (&a, &b) in p.pts.iter().zip(next).filter(|(a, b)| a != b) {
                uses.entry(key(a, b))
                    .or_default()
                    .push(Use { poly, up: a < b });
                for (at, to) in [(a, b), (b, a)] {
                    let star = beside.entry(at).or_insert(Some([None; 3]));
                    let Some(round) = star else { continue };
                    if round.contains(&Some(to)) {
                        continue;
                    }
                    match round.iter_mut().find(|r| r.is_none()) {
                        Some(free) => *free = Some(to),
                        None => *star = None,
                    }
                }
            }
        }
        Ok(Edges { uses, beside })
    }

    /// When the edge `pair` closes, having come at the part `now` of the move, or one of the body as `given`.
    /// `None` where it does not.
    fn when(&self, pair: Pair, uses: &[Use], now: f64, given: bool) -> Option<When> {
        let &[p, q] = uses else {
            return None;
        };
        if self.on.get(p.poly)? == self.on.get(q.poly)? {
            return None;
        }
        let (a, b) = (self.way(pair.0)?, self.way(pair.1)?);
        let near = APART * self.tol;
        let (was, is) = (b.at(now) - a.at(now), b.to - a.to);
        let long = was.length();
        // One that came with no length grows, or closed as it came. One of the body as given has the length it has
        // there, but where a corner of four parts, or its corners are hardly farther apart than the resolution.
        // Either has to come out the other way round by more than `near`: one that does by just that is not told.
        let least = if given { LEAST * self.tol } else { near };
        if long <= least || is.dot(was) >= -near * long {
            return None;
        }
        // How much shorter it gets by the whole of the way left.
        let less = long - is.dot(was) / long;
        // Both ends off at both places, and some roundings of the part itself.
        let off = (1.0 - now) * 4.0 * (a.off + b.off) / less + 8.0 * f64::EPSILON;
        let at = now + (1.0 - now) * long / less;
        Some(When { at, off })
    }

    /// The edge `pair`, which closes `when` it does. `None` where a corner of it has more than three edges.
    fn closing(&self, pair: Pair, when: When, edges: &Edges) -> Option<Closing> {
        let (u, v) = pair;
        let &[p, q] = edges.uses.get(&pair)?.as_slice() else {
            return None;
        };
        let (x, y) = (*self.on.get(p.poly)?, *self.on.get(q.poly)?);
        let end = |p: usize| {
            let mut other = self
                .corners
                .get(&p)?
                .iter()
                .copied()
                .filter(|&k| k != x && k != y);
            other.next().filter(|_| other.next().is_none())
        };
        let (c, d) = (end(u)?, end(v)?);
        if c == d {
            return None;
        }
        let at = when.at;
        let far = |at_: usize, side: Key, over: Key| {
            let [Some(e), Some(f), Some(g)] = (*edges.beside.get(&at_)?)? else {
                return None;
            };
            let mut far = [e, f, g].into_iter().filter(|&p| {
                p != u
                    && p != v
                    && edges.uses.get(&key(at_, p)).is_some_and(|e| {
                        let on = |k: Key| e.iter().any(|w| self.on.get(w.poly) == Some(&k));
                        e.len() == 2 && on(side) && on(over)
                    })
            });
            let to = far.next().filter(|_| far.next().is_none())?;
            Some(Beside {
                at: at_,
                to,
                along: self.way(to)?.at(at) - self.way(at_)?.at(at),
            })
        };
        Some(Closing {
            pair,
            sides: [x, y],
            ends: [c, d],
            beside: [far(u, x, c)?, far(u, y, c)?, far(v, x, d)?, far(v, y, d)?],
        })
    }

    /// The use of the edge `b` by the polygon of the plane `on`, and the use by the other one.
    fn uses(&self, edges: &Edges, b: &Beside, on: Key) -> Option<(Use, Use)> {
        let &[p, q] = edges.uses.get(&key(b.at, b.to))?.as_slice() else {
            return None;
        };
        if self.on.get(p.poly) == Some(&on) {
            Some((p, q))
        } else {
            Some((q, p))
        }
    }

    /// The planes at `it` as its corners see them; `None` where a face there is a step's or two lie flat.
    fn round(&self, it: &Closing, edges: &Edges) -> Option<Round> {
        let ([x, y], [c, d]) = (it.sides, it.ends);
        let mut round = Round {
            out: BTreeMap::new(),
            outside: [false; 4],
            far: [ZERO; 4],
        };
        let kinds = round.outside.iter_mut().zip(&mut round.far);
        for ((b, (over, side)), (outside, far)) in it
            .beside
            .iter()
            .zip([(c, x), (c, y), (d, x), (d, y)])
            .zip(kinds)
        {
            let (p, q) = self.uses(edges, b, over)?;
            let up = if b.at < b.to { b.along } else { -b.along };
            *outside = self.convex(p, q, if p.up { up } else { -up })?;
            *far = b.along;
            round.out.insert(over, get(self.out, p.poly, None)?);
            round.out.insert(side, get(self.out, q.poly, None)?);
        }
        Some(round)
    }

    /// Whether the edge that comes in place of `it` is one: at both its corners the three faces bound stock as
    /// three planes can. Where three of the four edges beside it are of one kind it has to be of that kind too: an
    /// inside one among outside ones comes where the moved face gets to a face that its plane already runs under
    /// elsewhere, and on whether it cuts that one too nothing in the body tells. `None` where the sides have no corner
    /// with it, and as [`Self::round`].
    fn fits(&self, it: &Closing, edges: &Edges) -> Option<bool> {
        let ([x, y], [c, d]) = (it.sides, it.ends);
        let along = self.meet([y, c, d])?.to - self.meet([x, c, d])?.to;
        let round = self.round(it, edges)?;
        let mut fits = false;
        for new in [true, false] {
            fits |= round.may_be(new)
                && round.fits([x, c, d], [0, 2], (new, along))?
                && round.fits([y, c, d], [1, 3], (new, -along))?;
        }
        Some(fits)
    }

    /// Whether two polygons have stock between them at less than half a turn along the way `along` the
    /// first one runs.
    fn convex(&self, p: Use, q: Use, along: Vec3) -> Option<bool> {
        let look = |u: Use| get(self.out, u.poly, None);
        let (n, m) = (look(p)?, look(q)?);
        let s = m.dot(n.cross(along));
        (s.abs() > super::SQUARE * along.length()).then_some(s < 0.0)
    }

    fn corner(&mut self, mut keys: [Key; 3]) -> Option<usize> {
        let [a, b, c] = keys;
        let at = self.planes.corner(a, b, c)?;
        keys.sort_unstable();
        self.corners.insert(at, keys);
        Some(at)
    }

    /// Gives the raw offset the edge that comes in place of `it`; whether it did.
    fn turn(&mut self, it: &Closing) -> bool {
        let ([x, y], [c, d], (u, v)) = (it.sides, it.ends, it.pair);
        let (Some(a), Some(b)) = (self.corner([x, c, d]), self.corner([y, c, d])) else {
            return false;
        };
        let [on_x, _, at_d, _] = it.beside;
        for (poly, &on) in self.polys.iter_mut().zip(self.on) {
            if !poly.pts.iter().any(|&p| p == u || p == v) {
                continue;
            }
            if on == x || on == y {
                let new = if on == x { a } else { b };
                for p in poly.pts.iter_mut().filter(|p| **p == u || **p == v) {
                    *p = new;
                }
            } else {
                let (old, far) = if on == c { (u, on_x.to) } else { (v, at_d.to) };
                let k = poly.pts.len();
                let pts = std::mem::take(&mut poly.pts);
                for (i, &p) in pts.iter().enumerate() {
                    if p != old {
                        poly.pts.push(p);
                        continue;
                    }
                    // The corner at `x` stands on the side of the edge that runs along it.
                    let before = pts.get((i + k - 1) % k);
                    poly.pts
                        .extend(if before == Some(&far) { [a, b] } else { [b, a] });
                }
            }
            tidy(&mut poly.pts);
        }
        true
    }

    /// Gives the raw offset the edge that comes in place of `it` where that runs level with one of its sides, as with
    /// a wall: then it does not end there. One of the two faces has gone past the whole edge of the other with that
    /// side, up to the face that ends it, and stands in its place. Whether it did.
    fn sweeps(&mut self, it: &Closing, part: f64, edges: &Edges) -> bool {
        let Some(round) = self.round(it, edges) else {
            return false;
        };
        let ([x, y], [c, d], (u, v)) = (it.sides, it.ends, it.pair);
        let [ux, uy, vx, vy] = it.beside;
        for (x, y, at, with_y, [ux, uy, vx, vy]) in [
            (x, y, [0, 2], [1, 3], [ux, uy, vx, vy]),
            (y, x, [1, 3], [0, 2], [uy, ux, vy, vx]),
        ] {
            if self.meet([y, c, d]).is_some() {
                continue;
            }
            for (
                c,
                d,
                [u, v],
                [with_c, with_d],
                far_x,
                Beside {
                    to: w, along: run, ..
                },
            ) in [
                (c, d, [u, v], with_y, ux.to, vy),
                (d, c, [v, u], [with_y[1], with_y[0]], vx.to, uy),
            ] {
                // `c` goes past the edge of `d` and `y` where it cuts that off, as it does `y` at an outside edge, or
                // covers it, as it does at an inside one: the corner `w` at its end is out over `c` then, or under it.
                // Else it is `d` that goes past the edge of `c` and `y`. The two may run opposite ways from `x`, as the
                // edges of a wall do with one that stands on a cap and with one under that cap.
                let over = get(&self.planes.planes, c, Pl { n: ZERO, c: 0.0 });
                let (Some(way), Some(&out)) = (self.way(w), round.out.get(&c)) else {
                    return false;
                };
                let h = (over.n.dot(way.to) - over.c) * over.n.dot(out).signum();
                let kind = |i: usize| get(&round.outside, i, false);
                let (cuts, other) = (kind(with_c), kind(with_d));
                // The one that comes is of the kind of either.
                let fits = |new: bool| {
                    let three = [x, it.ends[0], it.ends[1]];
                    round.may_be(new) && round.fits(three, at, (new, run)) == Some(true)
                };
                if h.abs() <= self.tol || cuts != (h > 0.0) || !(fits(cuts) || fits(other)) {
                    continue;
                }
                let three = matches!(edges.beside.get(&w), Some(Some([_, _, Some(_)])));
                let ending = self.corners.get(&w).filter(|_| three);
                let ending = ending.and_then(|k| k.iter().copied().find(|&k| k != y && k != d));
                let Some(e) = ending else {
                    return false;
                };
                // The new edge runs from the one to the other.
                let run = self.meet([x, c, d]).zip(self.meet([c, d, e]));
                if !run.is_some_and(|(a, b)| self.level(y, a, b, part)) {
                    return false;
                }
                let (Some(a), Some(b), Some(f)) = (
                    self.corner([x, c, d]),
                    self.corner([c, d, e]),
                    self.corner([y, c, e]),
                ) else {
                    return false;
                };
                let faces = self.polys.iter_mut().zip(self.on);
                for (poly, &on) in faces {
                    let k = poly.pts.len();
                    let pts = std::mem::take(&mut poly.pts);
                    for (i, &p) in pts.iter().enumerate() {
                        let before = get(&pts, (i + k - 1) % k, p);
                        let new: &[usize] =
                            if ![u, v, w].contains(&p) {
                                &[p]
                            } else if on == x {
                                &[a]
                            } else if on == y {
                                &[f]
                            } else if on == d {
                                if p == w { &[b] } else { &[a] }
                            } else if on == c {
                                if before == far_x {
                                    &[a, b, f]
                                } else {
                                    &[f, b, a]
                                }
                            } else if edges.uses.get(&key(before, p)).is_some_and(|us| {
                                us.iter().any(|z| self.on.get(z.poly) == Some(&y))
                            }) {
                                &[f, b]
                            } else {
                                &[b, f]
                            };
                        poly.pts.extend_from_slice(new);
                    }
                    tidy(&mut poly.pts);
                }
                return true;
            }
        }
        false
    }

    /// The face that closes with `it`: one of three corners, all in one place then, or one of four whose edge across
    /// closes with this one ([`Self::closes_with`]) as the two between them run level.
    fn shuts(
        &self,
        it: &Closing,
        part: f64,
        edges: &Edges,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Gone>, OffsetError> {
        let ([x, y], [c, d], (u, v)) = (it.sides, it.ends, it.pair);
        for (gone, over, [p, q]) in [(x, y, [0, 2]), (y, x, [1, 3])] {
            let (Some(p), Some(q)) = (it.beside.get(p), it.beside.get(q)) else {
                return Ok(None);
            };
            let across = if p.to == q.to {
                Some(over)
            } else if self.meet([gone, c, d]).is_none() && self.closes_with(it, (p.to, q.to), part)
            {
                self.across(gone, (p.to, q.to), edges)
            } else {
                None
            };
            let Some(across) = across else {
                continue;
            };
            let round = [u, v, p.to, q.to];
            let mut whole = None;
            for (i, (poly, &on)) in self.polys.iter().zip(self.on).enumerate() {
                read(budget, poly.pts.len(), stop)?;
                if on == gone && poly.pts.iter().any(|at| round.contains(at)) {
                    if whole.is_some() {
                        return Ok(None);
                    }
                    whole = Some((i, poly));
                }
            }
            if let Some((poly, p)) = whole
                && p.pts.iter().all(|at| round.contains(at))
            {
                return Ok(Some(Gone {
                    poly,
                    round,
                    over,
                    across,
                }));
            }
        }
        Ok(None)
    }

    /// Whether two corners stay equally far from the plane `on`, but for the resolution, from the part `part` of the
    /// move to its end. That three planes meet in no corner that can be worked out does not say so: they may meet
    /// far off, and the edge of two still run away from the third along a long face.
    fn level(&self, on: Key, a: Way, b: Way, part: f64) -> bool {
        let n = get(&self.planes.planes, on, Pl { n: ZERO, c: 0.0 }).n;
        let off = a.off + b.off;
        [part, 1.0]
            .iter()
            .all(|&t| (b.at(t) - a.at(t)).dot(n).abs() + off <= self.tol)
    }

    /// Whether the edge from the corner `p` to `q` closes with `it` at the part `part` of the move: it is no longer than
    /// the resolution then, and has not grown the way `it` ran by the end.
    fn closes_with(&self, it: &Closing, (p, q): Pair, part: f64) -> bool {
        let ends = self.way(it.pair.0).zip(self.way(it.pair.1));
        let (Some((u, v)), Some((p, q))) = (ends, self.way(p).zip(self.way(q))) else {
            return false;
        };
        let off = p.off + q.off;
        // At the end `it` runs against the way it ran.
        let Some(back) = (v.to - u.to).normalized() else {
            return false;
        };
        (q.at(part) - p.at(part)).length() + off <= self.tol
            && (q.to - p.to).dot(back.as_vec()) + self.tol >= off
    }

    /// Takes out the face that closes with `it`; whether it did.
    fn shut(&mut self, it: &Closing, gone: &Gone) -> bool {
        let ([c, d], (u, v)) = (it.ends, it.pair);
        let here = self.corner([gone.over, c, d]);
        let Some((here, there)) = here.zip(self.corner([gone.across, c, d])) else {
            return false;
        };
        for (i, poly) in self.polys.iter_mut().enumerate() {
            if i == gone.poly {
                poly.pts.clear();
            }
            for at in poly.pts.iter_mut().filter(|at| gone.round.contains(at)) {
                *at = if *at == u || *at == v { here } else { there };
            }
            tidy(&mut poly.pts);
        }
        true
    }

    /// The faces round `it`: `gone` first, or its own two; then the others.
    fn beside(&self, it: &Closing, gone: Option<&Gone>, edges: &Edges) -> Vec<Src> {
        let own = edges
            .uses
            .get(&it.pair)
            .into_iter()
            .flatten()
            .map(|u| u.poly);
        let [c, d] = it.ends;
        let ends = [(0, c), (2, d)].into_iter().filter_map(|(i, end)| {
            let (over, _) = self.uses(edges, it.beside.get(i)?, end)?;
            Some(over.poly)
        });
        // What lies across from a face that closed whole.
        let across = gone.and_then(|g| {
            let [_, _, p, q] = g.round;
            Some((edges.uses.get(&key(p, q))?, g.across))
        });
        let across = across.into_iter().flat_map(|(uses, on)| {
            let there = uses.iter().map(|u| u.poly);
            there.filter(move |&i| self.on.get(i) == Some(&on))
        });
        let mut all: Vec<usize> = gone.iter().map(|g| g.poly).collect();
        for i in own.chain(ends).chain(across) {
            if !all.contains(&i) {
                all.push(i);
            }
        }
        let of = all.iter().filter_map(|&i| self.polys.get(i));
        of.map(|p| p.src).collect()
    }

    fn moves(&self, k: Key) -> bool {
        let to = get(&self.planes.planes, k, Pl { n: ZERO, c: 0.0 }).c;
        self.from(k) != to
    }

    /// The same where the edge of the faces that ended `it` comes in its place: whether no edge beside `it` runs on
    /// past a corner of three faces that all stay.
    fn goes_on(&self, it: &Closing) -> bool {
        let ([x, y], [c, d]) = (it.sides, it.ends);
        let [a, b] = [x, y].map(|side| self.meet([side, c, d]));
        it.beside.iter().zip([a, b, a, b]).all(|(beside, new)| {
            let Some((new, old)) = new.zip(self.way(beside.at)) else {
                return true;
            };
            let end = if beside.at == it.pair.0 { c } else { d };
            (new.to - old.to).dot(beside.along) >= 0.0 || [x, y, end].iter().any(|&k| self.moves(k))
        })
    }

    /// Who runs on where `gone` closed with `it`. The corner that comes lies on one side of the plane of `gone`; an edge
    /// beside it that went off to the other side runs on past that plane to get there. Where neither its face nor
    /// `gone` moved, a face that stays would go on past its own end, as the floor beside a step does when the step
    /// sinks below it: there `gone` may as well come back turned over.
    fn runs_on(&self, it: &Closing, gone: &Gone) -> Ran {
        let ([x, y], [c, d]) = (it.sides, it.ends);
        let (on, edges) = if gone.over == y {
            (x, [1, 3])
        } else {
            (y, [0, 2])
        };
        let plane = get(&self.planes.planes, on, Pl { n: ZERO, c: 0.0 });
        let Some(new) = self.meet([gone.over, c, d]) else {
            return Ran::Stays;
        };
        let side = plane.n.dot(new.to) - plane.c;
        let mut any = false;
        for (k, i) in [c, d].into_iter().zip(edges) {
            let Some(beside) = it.beside.get(i) else {
                return Ran::Stays;
            };
            if side * plane.n.dot(beside.along) < 0.0 {
                if !self.moves(k) && !self.moves(on) {
                    return Ran::Stays;
                }
                any = true;
            }
        }
        if any { Ran::Moved } else { Ran::Nobody }
    }

    /// The plane of the other face at the edge of `gone` between two corners.
    fn across(&self, gone: Key, (p, q): (usize, usize), edges: &Edges) -> Option<Key> {
        let &[a, b] = edges.uses.get(&key(p, q))?.as_slice() else {
            return None;
        };
        let (a, b) = (*self.on.get(a.poly)?, *self.on.get(b.poly)?);
        match (a == gone, b == gone) {
            (true, false) => Some(b),
            (false, true) => Some(a),
            _ => None,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// The raw offset taken along is read where two faces that moved are at the edges that gave way at common corners. Not
    /// where one alone is, there or elsewhere in the same move, nor where an edge that closed stands yet.
    #[test]
    fn a_move_is_read_whole_where_two_that_moved_give_way_at_every_place() {
        use scx_brep::FaceId;
        let face = |i: u32| FaceId::from_raw(i);
        let plane = |i: u32, d: f64| In {
            id: face(i),
            of: scx_brep::RegionId::from_raw(1),
            n: Vec3::Z,
            h: 0.0,
            d,
        };
        let ins = [plane(1, 1.0), plane(2, -1.0), plane(3, 0.0), plane(4, 1.0)];
        let gave = |pair: Pair, on: &[u32]| Gave {
            pair,
            whole: false,
            runs_together: false,
            end_stays: true,
            faces: on.iter().map(|&i| Src::Face(face(i))).collect(),
            corners: BTreeSet::from([pair.0, pair.1]),
            ran: Ran::Over,
            left: Left::Wide,
        };
        let went = |gave: Vec<Gave>, unread: &[Pair]| Went {
            gave,
            at: Some(Followed {
                edges: BTreeSet::new(),
                since: BTreeMap::new(),
                unread: unread.iter().copied().collect(),
            }),
        };
        let read = |went: &Went, budget: &mut Budget| went.reads_whole(&ins, budget, &Stop::new());
        let all = &mut Budget::unlimited();
        // one after the other at a common corner, each with one that moved, in either order
        let chain = || vec![gave((0, 1), &[1, 3]), gave((1, 2), &[2, 3])];
        assert!(read(&went(chain(), &[]), all).unwrap());
        assert!(read(&went(chain().into_iter().rev().collect(), &[]), all).unwrap());
        assert!(!read(&went(chain(), &[(5, 6)]), all).unwrap());
        // apart from one another, or one alone elsewhere
        let apart = vec![gave((0, 1), &[1, 3]), gave((2, 3), &[2, 3])];
        assert!(!read(&went(apart, &[]), all).unwrap());
        let mut beside = chain();
        beside.push(gave((7, 8), &[4, 3]));
        assert!(!read(&went(beside, &[]), all).unwrap());
        assert!(!read(&went(Vec::new(), &[]), all).unwrap());
        // by one distance or by two, and whether or not both that meet past the edge go
        for (with, end_stays) in [(4, true), (4, false), (2, true), (2, false)] {
            let first = Gave {
                end_stays,
                ..gave((0, 1), &[1, 3])
            };
            let second = Gave {
                end_stays,
                ..gave((1, 2), &[with, 3])
            };
            assert!(read(&went(vec![first, second], &[]), all).unwrap());
        }
        // one alone that is used up, and one alone beside one used up that stays
        let used_up = |on: &[u32]| {
            vec![Gave {
                whole: true,
                ..gave((0, 1), on)
            }]
        };
        assert!(read(&went(used_up(&[1, 3]), &[]), all).unwrap());
        assert!(!read(&went(used_up(&[3, 1]), &[]), all).unwrap());
        // paid for before it is read
        let it = went(chain(), &[]);
        let mut whole = Budget::unlimited();
        read(&it, &mut whole).unwrap();
        assert!(read(&it, &mut Budget::new(whole.used())).unwrap());
        for grant in 0..whole.used() {
            let short = read(&it, &mut Budget::new(grant));
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = it.reads_whole(&ins, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// The corner of three faces that look along the axes, or into it, and the edges from it: whether the
    /// stock there is what these three planes bound.
    #[test]
    fn three_faces_fit_where_they_bound_stock() {
        let fits = |out: [Vec3; 3], run: [Vec3; 3], outside: [bool; 3]| {
            let round = Round {
                out: out.into_iter().enumerate().collect(),
                outside: [outside[0], outside[1], false, false],
                far: [run[0], run[1], ZERO, ZERO],
            };
            round.fits([0, 1, 2], [0, 1], (outside[2], run[2]))
        };
        let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
        // The edges of the first face with the two others, and of those two.
        let corner = [-z, -y, -x];
        assert_eq!(fits([x, y, z], corner, [true; 3]), Some(true));
        assert_eq!(fits([-x, -y, -z], corner, [false; 3]), Some(true));
        // A block's corner with an edge that leaves it.
        assert_eq!(fits([x, y, z], [-z, -y, x], [true; 3]), Some(false));
        // A step's end: its floor and riser meet in an inside edge, which ends at the side.
        assert_eq!(fits([x, y, z], [z, y, -x], [true, true, false]), Some(true));
        assert_eq!(fits([x, y, z], [z, y, x], [true, true, false]), Some(false));
        assert_eq!(fits([x, x, z], corner, [true; 3]), None);
    }

    #[test]
    fn a_new_edge_is_of_a_kind_there_already() {
        let round = |outside| Round {
            out: BTreeMap::new(),
            outside,
            far: [ZERO; 4],
        };
        let may = |outside| [true, false].map(|new| round(outside).may_be(new));
        assert_eq!(may([true; 4]), [true, false]);
        assert_eq!(may([true, true, false, true]), [true, false]);
        assert_eq!(may([true, false, false, true]), [true, true]);
        assert_eq!(may([false, false, true, false]), [false, true]);
    }

    /// Four planes that meet about halfway: from the corner rounded the edge closes before .5, in truth after it. The
    /// bound holds both, so against another edge that closes at .5 the order is not told.
    #[test]
    fn an_order_within_the_rounding_is_not_told() {
        let end = (Vec3::new(-0.8, 0.6, 0.0), -20_000.0);
        let next = Vec3::new(0.599_999_919_999_997_1, 0.800_000_059_999_996_1, 0.0);
        let sides = [(Vec3::Z, 0.0), (Vec3::new(0.6, 0.8, 0.0), 140_000.0)];
        let u = Meet::of([sides[0], sides[1], end]).unwrap();
        let [v, w] = [139_999.997_899_999_32, 139_999.998_099_999_33]
            .map(|c| Meet::of([sides[0], sides[1], (next, c)]).unwrap());
        // As in `Net::when`, whose ways these are.
        let (was, is) = (v.at - u.at, w.at - u.at);
        let long = was.length();
        let less = long - is.dot(was) / long;
        let off = 4.0 * (u.off + v.off.max(w.off)) / less;
        let at = long / less;
        assert!((at - 0.500_000_004_440_895_2).abs() < off, "{at} {off}");
        let [it, half] = [When { at, off }, When { at: 0.5, off: 0.0 }];
        assert!(it.may_precede(half) && half.may_precede(it));
        let late = When { at: 0.9, off: 1e-9 };
        assert!(it.may_precede(late) && !late.may_precede(it));
    }

    /// A block 0 to 10 by 0 to 1,000,000 along z, under y = 1 + x + `slope` z, its wall x = 0 moved to -1.0002: the roof
    /// comes down to the floor there at z = 0, just before the end. What is left of the wall, by its corners, and
    /// whether the floor and the roof run level with it.
    fn long_wall(slope: f64) -> (Option<usize>, bool) {
        let roof = Vec3::new(-1.0, 1.0, -slope);
        let long = roof.length();
        // The wall, the end, the floor, the roof, the two sides: the way each looks, where it was and is.
        let faces = [
            (-Vec3::X, 0.0, 1.0002),
            (Vec3::X, 10.0, 10.0),
            (-Vec3::Y, 0.0, 0.0),
            (roof / long, 1.0 / long, 1.0 / long),
            (-Vec3::Z, 0.0, 0.0),
            (Vec3::Z, 1e6, 1e6),
        ];
        let mut planes = Builder::new(1e-5);
        let on = faces.map(|(n, from, c)| planes.plane(Pl { n, c }, from));
        let [w, e, s, r, b, t] = [0, 1, 2, 3, 4, 5];
        let loops = [
            [[w, s, b], [w, s, t], [w, r, t], [w, r, b]],
            [[e, s, b], [e, r, b], [e, r, t], [e, s, t]],
            [[w, s, b], [e, s, b], [e, s, t], [w, s, t]],
            [[w, r, b], [w, r, t], [e, r, t], [e, r, b]],
            [[w, s, b], [w, r, b], [e, r, b], [e, s, b]],
            [[w, s, t], [e, s, t], [e, r, t], [w, r, t]],
        ];
        let mut polys = loops.map(|l| Poly {
            pts: l
                .map(|k| planes.corner(on[k[0]], on[k[1]], on[k[2]]).unwrap())
                .to_vec(),
            src: Src::Face(scx_brep::FaceId::from_raw(0)),
            of: scx_brep::RegionId::OUTSIDE,
        });
        let out = faces.map(|f| Some(f.0));
        let corners = planes.corners.iter();
        let corners = corners.filter_map(|(k, p)| p.map(|p| (p, *k))).collect();
        let wrong = BTreeSet::from([key(polys[0].pts[0], polys[0].pts[3])]);
        let net = Net {
            polys: &mut polys,
            on: &on,
            out: &out,
            planes: &mut planes,
            wrong: &wrong,
            corners,
            tol: 1e-5,
        };
        let end = |z: usize| net.meet([on[s], on[r], on[z]]).unwrap();
        let level = net.level(on[w], end(b), end(t), 1.0 / 1.0002);
        let done = net.follow(&mut Budget::unlimited(), &Stop::new());
        (done.unwrap().at.map(|_| polys[0].pts.len()), level)
    }

    /// With a slope of 5e-10 the wall is still .0003 wide at the far end as the move ends, though its plane, the floor and
    /// the roof meet in no corner that can be worked out. The refusal stays.
    #[test]
    fn a_wall_that_is_wide_at_its_far_end_is_not_taken_out() {
        assert_eq!(long_wall(0.0), (Some(0), true));
        assert_eq!(long_wall(5e-10), (None, false));
        assert!(!long_wall(-5e-10).1);
        // The floor and the roof meet on the wall at z = 100,000: three corners are left.
        assert_eq!(long_wall(2e-9), (Some(3), false));
    }
}
