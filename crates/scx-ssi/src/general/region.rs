// Written for solidcorex. Apache-2.0.
//! Two NURBS patches that are one surface over a region (row PF694): the pin's
//! `Surface::base_coincidence_check` for a partial overlap.
//!
//! The pin asks at the points where a side of one patch meets a side of the other, and where
//! there is none at a patch's middle. [`rims`](super::rims) has found every side that lies on
//! the other patch, which is what both look for, so a [`Stretch`] whose kind is coincident is
//! asked, at its middle. The patches share the region beside it when both hold there:
//!
//! - **They have one shape**, by the pin's `check_shape_match` with its limits: the points are
//!   within the tolerance, the normals are parallel within the tolerance over the two boxes'
//!   diagonal, in radians, and the normal curvatures along the first surface's partials and
//!   between them differ by no more than that. ([`Kind::Coincident`]'s own limit is 1e-4.)
//!   Two patches that were NURBS as given are asked instead by a certified bound of their
//!   distance over a piece beside the stretch ([`same_place`], row PF4990): two fits of one
//!   wall may part in their normals by more than that angle.
//! - **They lie on one side of it.** A stretch inside the other patch has the other on both
//!   sides. One along the other's own side is the pin's test of the two binormals: patches that
//!   only continue each other share nothing.
//!
//! The region's outline is not worked out. It is the faces' own edges, as in the pin, whose
//! classifier is given those and no curve of this pair ([`SharedRegion::InBothFaces`]).
//!
//! # Away from the region
//!
//! The pin looks for no curve of a pair that shares a region. Here the pieces of the patches
//! that are not one place are searched as for any pair ([`Region::is_shared`]), so a crossing
//! elsewhere is found or refused, never left out, and patches that leave each other inside both
//! of them are refused.
//!
//! Two patches that cross at a small angle are one place too, within the zone of the crossing. A
//! piece beside a side is a seed of the region, and a start is dropped as the region's, only where
//! the normals are proved parallel within the limit too ([`Within::turn`]). Where a piece is one
//! place and that is not proved, the crossing it may hold is still owed ([`Open`]), whatever
//! other sides say of the region: its pairs are searched ([`Region::is_shared`]), and an answer
//! is refused at the first crossing the piece may hold that no curve found runs along
//! ([`Region::unmet`]).

use std::collections::BTreeSet;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::math::{EFF_ZERO_SQRT, UnitVec3};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::field::periods;
use super::loops::Side;
use super::pieces::PiecePair;
use super::rims::{
    Cut, Kind, Rims, Stretch, are_parallel, is_coincident_at, is_within, normal, ordered,
    parallel_limit,
};
use super::same_place::{self, Along, Proof, Within};
use crate::SsiError;

/// The most Newton steps to a foot near a known one.
const FOOT_STEPS: usize = 12;

/// The even steps along a side at whose inner ends [`sides_say`] reads it.
const GATE_STEPS: u8 = 8;

/// Where on a piece, in its own parameters, its points are read against the other patch.
const READ_AT: [[f64; 2]; 5] = [[0.5, 0.5], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]];

/// The fewest steps of a patch's lattice each way, and the steps to a knot span.
const STEPS: usize = 8;
const STEPS_PER_SPAN: usize = 2;

/// The most halvings of the piece asked beside a stretch ([`beside_stretch`]).
const HALVINGS: usize = 20;

/// The stretches that bound a region two patches share.
pub(super) struct Region<'s> {
    s: [&'s Surface; 2],
    e: [&'s Extent2d; 2],
    tol: f64,
    /// Which of the stretches given bound it.
    stretches: Vec<bool>,
    /// The films proved to bound it too ([`Rims::films`]).
    films: Vec<Stretch>,
    /// The middle of each of those, on both patches.
    pub(super) at: Vec<[Point2; 2]>,
    /// The pieces beside a side that may hold a crossing.
    open: Vec<Open>,
}

/// A piece of a patch beside one of its sides where the patches are one place and their normals
/// are not proved parallel: the two may cross there, inside the zone.
struct Open {
    /// The patch, and the piece in its parameters.
    on: usize,
    piece: Extent2d,
    /// The middle of the side.
    at: Point3,
    /// The foot on the other patch of a point of the piece.
    near: Point2,
}

/// What stands beside a side that lies along the other patch.
enum Beside {
    /// The region, at the side's middle on both patches.
    Shared([Point2; 2]),
    /// One place that may hold a crossing.
    Open(Open),
    /// No region known by this side.
    Apart,
}

impl<'s> Region<'s> {
    /// The region `s` share beside `stretches`, `None` where they share none.
    ///
    /// # Errors
    ///
    /// [`Cut::Undecided`] where they are one surface there and leave each other inside both
    /// ([`Self::is_bounded`]). [`SsiError::Unresolved`] where they share no region known and are
    /// one place beside a stretch that may hold a crossing ([`Open`]): the stretch would be
    /// answered alone.
    pub(super) fn of(
        s: [&'s Surface; 2],
        e: [&'s Extent2d; 2],
        rims: &Rims,
        res: Resolution,
        own: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let stretches = &rims.stretches;
        let tol = res.approx().mm();
        let ([sa, sb], [ea, eb]) = (s, e);
        let (Some(a), Some(b)) = (sa.box_over(*ea), sb.box_over(*eb)) else {
            return Ok(None);
        };
        let size = a.union(b).size().length();
        let mut found = Vec::with_capacity(stretches.len());
        let mut open = Vec::new();
        for x in stretches {
            let beside = shared_at(s, e, x, res, tol / size, own, budget, stop)?;
            found.push(match beside {
                Beside::Shared(uv) => Some(uv),
                Beside::Open(o) => {
                    open.push(o);
                    None
                }
                Beside::Apart => None,
            });
        }
        let first = open.first().map(|o| o.at);
        let at: Vec<_> = found.iter().copied().flatten().collect();
        let mut region = Self {
            s,
            e,
            tol: res.zone().mm(),
            stretches: found.iter().map(Option::is_some).collect(),
            films: Vec::new(),
            at,
            open,
        };
        let mut seen = [BTreeSet::new(), BTreeSet::new()];
        if !region.at.is_empty() && !region.is_bounded(&region.at, &mut seen, budget, stop)? {
            return Err(Cut::Undecided);
        }
        // A film is one of the region's sides where it is proved and the patches stay one place
        // from it, and nothing where they do not: what the sides alone say stands.
        // The walk from it goes on from the points the first one passed.
        let (mut films, mut beside) = (Vec::new(), Vec::new());
        for x in rims.films.iter().filter(|_| own) {
            match film_at(s, e, x, res, budget, stop)? {
                Beside::Shared(uv) => {
                    beside.push(uv);
                    films.push(x.clone());
                }
                Beside::Open(o) => region.open.push(o),
                Beside::Apart => {}
            }
        }
        if !films.is_empty() && region.is_bounded(&beside, &mut seen, budget, stop)? {
            region.films = films;
            region.at.extend(beside);
        }
        if !region.at.is_empty() {
            return Ok(Some(region));
        }
        // A film alone is no stretch: without a region the ordinary search has the whole pair.
        first.map_or(Ok(None), |at| {
            Err(Cut::End(SsiError::Unresolved {
                at,
                size: res.zone(),
            }))
        })
    }

    /// Whether the patches stay one place until one of them ends: each patch's lattice is walked
    /// from the points `from` known of the region, and a step from a point of both reaches
    /// another, or leaves over a side of the other patch. A step to a point that stands off the
    /// other patch's inside is where they part: the faces' edges do not bound the region, though
    /// the patches are alike to the second order where they were asked. `seen` holds the points
    /// of each lattice passed, those of an earlier walk that was bounded too: they are not
    /// walked again.
    fn is_bounded(
        &self,
        from: &[[Point2; 2]],
        seen: &mut [BTreeSet<[usize; 2]>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Cut> {
        let ([a, b], [ea, eb]) = (self.s, self.e);
        for ((k, s, e, t, te), seen) in [(0, a, ea, b, eb), (1, b, eb, a, ea)].into_iter().zip(seen)
        {
            let Some(grid) = Lattice::of(s, e) else {
                return Ok(false);
            };
            let mut next: Vec<_> = from
                .iter()
                .flat_map(|&pair| {
                    let [here, there] = ordered(k, pair);
                    grid.around(here).map(move |at| (at, there))
                })
                .collect();
            while let Some((at, near)) = next.pop() {
                if !seen.insert(at) {
                    continue;
                }
                budget.charge(1).map_err(|x| Cut::End(x.into()))?;
                stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
                let p = s.point(grid.uv(at));
                let Some(f) = foot(t, te, near, p) else {
                    return Ok(false);
                };
                if (t.point(f.uv) - p).length() <= self.tol {
                    next.extend(grid.beside(at).map(|q| (q, f.uv)));
                } else if !f.held {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the point `uv`, on both patches, is proved one of the region's: the patches are
    /// one place with parallel normals ([`same_place::paired`]) over one piece that holds it and a
    /// known point of the region ([`piece_between`]), so that no crossing lies between, and both pairs of parameters are of that correspondence, each
    /// on the sheet it runs on ([`Paired::holds`](same_place::Paired::holds)): another sheet of
    /// the other patch may pass the same place. What crosses there is the film between the two
    /// readings of one wall changing its sign, no curve (row PF4990: a sheet's own side closing
    /// the region, which the other patch passes through). One certified decision in every mode;
    /// not proved, the point stays a start.
    // perf: a proof per known point and patch until one holds, for a start of a pair that shares
    // a region only.
    pub(super) fn reaches(
        &self,
        uv: [Point2; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Cut> {
        for k in [0, 1] {
            let ([this, other], [this_e, other_e]) = (ordered(k, self.s), ordered(k, self.e));
            let feet = |p: Point2, from: Point2| {
                foot(other, other_e, from, this.point(p))
                    .filter(|f| !f.held)
                    .map(|f| f.uv)
            };
            let start = ordered(k, uv);
            for &pair in &self.at {
                let known = ordered(k, pair);
                let between =
                    piece_between(this, this_e, known, start[0], self.tol, &feet, budget, stop)?;
                let Some((piece, near)) = between else {
                    continue;
                };
                let pair = [this, other];
                let within = Within {
                    gap: self.tol,
                    turn: Some(parallel_limit()),
                };
                let proved =
                    same_place::paired(pair, &piece, other_e, near, within, &feet, budget, stop)?;
                if let Proof::Held(m) = proved
                    && m.holds(other, known, budget, stop)?
                    && m.holds(other, start, budget, stop)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Where a pair known to share a region is refused when its answer cannot be built: at a piece
    /// that may hold a crossing ([`Open`]), which no answer has met then, or, where there is
    /// none, at a point the patches share on a side that bounds the region.
    pub(super) fn witness(&self) -> Option<Point3> {
        if let Some(o) = self.open.first() {
            return Some(o.at);
        }
        let &[first, _] = self.at.first()?;
        let [a, _] = self.s;
        Some(a.point(first))
    }

    /// Whether a touch at `point`, `uv` on the patches, is one place with a film that bounds the
    /// region ([`Self::films`]): proved within `tol` of the film
    /// ([`is_within`]), and on the film's own sheet ([`Self::reaches`]). The point alone does not tell: a sheet that comes back beside the
    /// film may touch there. Not proved, the touch stays.
    pub(super) fn is_on_film(
        &self,
        point: Point3,
        uv: [Point2; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Cut> {
        Ok(is_within(point, &self.films, tol, budget, stop)? && self.reaches(uv, budget, stop)?)
    }

    /// A place of a crossing that a piece beside a side ([`Open`]) may hold and none of `curves`,
    /// each given by its lines on the two patches and its range, runs along. Each place the two
    /// may cross on the piece is asked for by itself ([`same_place::uncovered`]): one curve
    /// through the piece says nothing of another.
    ///
    /// A crossing proved and followed by no curve is a place in both modes. One not told either
    /// way is a place where `proofs` asks for a proof; sampled, the answer stands with the debt
    /// the region's has, `Owed::CoincidentPatches`: that the two do not meet away from it and the
    /// curves found.
    ///
    /// # Errors
    ///
    /// [`Cut::End`] when `budget` runs out or `stop` is set.
    pub(super) fn unmet(
        &self,
        curves: &[Along<'_>],
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3>, Cut> {
        for o in &self.open {
            let ([this, other], [_, other_e]) = (ordered(o.on, self.s), ordered(o.on, self.e));
            let feet =
                |p: Point2, from: Point2| foot(other, other_e, from, this.point(p)).map(|f| f.uv);
            let own: Vec<_> = curves
                .iter()
                .map(|&(lines, over)| (ordered(o.on, lines), over))
                .collect();
            let within = Within {
                gap: self.tol,
                turn: Some(parallel_limit()),
            };
            let pair = [this, other];
            let debt = same_place::uncovered(
                pair, &o.piece, other_e, o.near, within, &feet, &own, budget, stop,
            )?;
            if let Some(d) = debt.filter(|d| d.is_lost || proofs == Proofs::Prove) {
                return Ok(Some(this.point(d.at)));
            }
        }
        Ok(None)
    }

    /// The films that bound the region.
    pub(super) fn films(&self) -> &[Stretch] {
        &self.films
    }

    /// Those of `stretches`, the ones given, that do not bound the region: curves of their own.
    pub(super) fn others(&self, stretches: Vec<Stretch>) -> Vec<Stretch> {
        let keep = stretches.into_iter().zip(&self.stretches);
        keep.filter_map(|(x, shared)| (!shared).then_some(x))
            .collect()
    }

    /// Whether `pair`'s flat pieces are one place, or only neighbours, by the points of each read
    /// against the other: one of them is on the other piece with its normal, or none has a foot
    /// inside that piece. Flat pieces that are one place in part, and stay so to the patches'
    /// sides ([`Self::is_bounded`]), do not cross as well. A point whose foot is inside the other
    /// piece and farther than the zone says they part there, whatever the other points read, and
    /// the pair is searched for a crossing (sampled: the points owe `Owed::CoincidentPatches`).
    ///
    /// A pair on a piece that may hold a crossing ([`Open`]) is never one: it is searched.
    pub(super) fn is_shared(&self, pair: &PiecePair) -> bool {
        let over = |o: &Open| {
            let [on, _] = ordered(o.on, [pair.a.uv, pair.b.uv]);
            on.intersect(o.piece)
                .is_some_and(|x| x.x_length() > 0.0 && x.y_length() > 0.0)
        };
        if self.open.iter().any(over) {
            return false;
        }
        let [a, b] = self.s;
        let [ea, eb] = self.e;
        let (mut apart, mut together) = (false, false);
        for (s, p, t, te, q) in [(a, &pair.a, b, eb, &pair.b), (b, &pair.b, a, ea, &pair.a)] {
            for [x, y] in READ_AT {
                let uv = Point2::new(p.uv.x_interval().evaluate(x), p.uv.y_interval().evaluate(y));
                let at = s.point(uv);
                let Some(f) = foot(t, te, q.uv.mid(), at) else {
                    apart = true;
                    continue;
                };
                if f.held || !q.uv.contains_point(f.uv, 0.0) {
                    continue;
                }
                apart = true;
                if (t.point(f.uv) - at).length() > self.tol {
                    return false;
                }
                together |= normal(s, uv)
                    .zip(normal(t, f.uv))
                    .is_some_and(|(n, m)| are_parallel(n, m));
            }
        }
        together || !apart
    }
}

/// What the sides of a pair say of it before any search ([`sides_say`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SidesSay {
    /// Nothing that decides where to begin.
    Nothing,
    /// A side of one patch runs along a side of the other with the normals parallel: the
    /// patches may touch all along it.
    Tangent,
    /// Some point of a side of one patch lies inside the other and reads there as one place
    /// with it ([`is_coincident_at`]): the pair may share a region.
    MayShare,
}

/// What the sides say where they are read at a few points: whether they are worth reading in
/// full before the general search ([`super::rim_curves::rim_stretch`], rows PF6628, PF8168).
///
/// A region both patches cover is bounded by their sides, and unless the patches cover the same
/// place whole, a side of one runs inside the other round it. Each side is read at
/// [`GATE_STEPS`] even steps, inside its ends; a region no such point falls on goes to the
/// search as before. Where two of a side's points in a row are on a side of the other patch
/// instead, with parallel normals, the two sides may be one tangent line.
// perf: per pair, two boxes and a point per step of each side; a foot (Newton's method) only for
// the points inside the other's box, the bends only for those on the other patch, and two
// normals for those on its sides.
pub(super) fn sides_say(s: [&Surface; 2], e: [&Extent2d; 2], tol: f64) -> SidesSay {
    let ([a, b], [ea, eb]) = (s, e);
    let (Some(ba), Some(bb)) = (a.box_over(*ea), b.box_over(*eb)) else {
        return SidesSay::Nothing;
    };
    if ba.are_disjoint(&bb, tol) {
        return SidesSay::Nothing;
    }
    let mut say = SidesSay::Nothing;
    for (k, this, this_e, other, other_e, there) in [(0, a, ea, b, eb, bb), (1, b, eb, a, ea, ba)] {
        // For each side, whether its last point was on a side of the other patch, tangent.
        let mut before = [false; 4];
        for i in 1..GATE_STEPS {
            let f = f64::from(i) / f64::from(GATE_STEPS);
            let at = [[0.0, f], [1.0, f], [f, 0.0], [f, 1.0]];
            for ([x, y], before) in at.into_iter().zip(&mut before) {
                let was = std::mem::replace(before, false);
                let uv = this_e.evaluate(x, y);
                let p = this.point(uv);
                if !there.contains_point(p, tol) {
                    continue;
                }
                let Some(at) = foot(other, other_e, other_e.mid(), p) else {
                    continue;
                };
                if (other.point(at.uv) - p).length() > tol {
                    continue;
                }
                let rim = EFF_ZERO_SQRT * other_e.max_dimension();
                let on = ordered(k, [uv, at.uv]);
                if at.held || other_e.is_point_on_boundary(at.uv, rim).0 {
                    let tangent = normal(a, on[0])
                        .zip(normal(b, on[1]))
                        .is_some_and(|(p, q)| are_parallel(p, q));
                    *before = tangent;
                    if tangent && was {
                        say = SidesSay::Tangent;
                    }
                } else if is_coincident_at(s, on) {
                    return SidesSay::MayShare;
                }
            }
        }
    }
    say
}

/// The points of a patch the region is walked over: even steps between its sides.
struct Lattice {
    e: Extent2d,
    /// The steps along u and along v.
    n: [usize; 2],
}

impl Lattice {
    fn of(s: &Surface, e: &Extent2d) -> Option<Self> {
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let steps = |axis| STEPS.max(STEPS_PER_SPAN * n.knot_vector(axis).span_count());
        Some(Self {
            e: *e,
            n: [steps(ParamAxis::U), steps(ParamAxis::V)],
        })
    }

    #[allow(clippy::cast_precision_loss)] // a few hundred steps
    fn uv(&self, [i, j]: [usize; 2]) -> Point2 {
        let [m, n] = self.n;
        self.e.evaluate(i as f64 / m as f64, j as f64 / n as f64)
    }

    /// The corners of the cell `uv` is in.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    fn around(&self, uv: Point2) -> impl Iterator<Item = [usize; 2]> + use<> {
        let [m, n] = self.n;
        let low = |x: f64, lo: f64, len: f64, n: usize| {
            (((x - lo) / len * n as f64).max(0.0) as usize).min(n - 1)
        };
        let i = low(uv.x, self.e.x_min(), self.e.x_length(), m);
        let j = low(uv.y, self.e.y_min(), self.e.y_length(), n);
        [[i, j], [i + 1, j], [i, j + 1], [i + 1, j + 1]].into_iter()
    }

    /// The points a step from `at`, across the cells too.
    fn beside(&self, [i, j]: [usize; 2]) -> impl Iterator<Item = [usize; 2]> + use<> {
        let [m, n] = self.n;
        (i.saturating_sub(1)..=(i + 1).min(m))
            .flat_map(move |p| (j.saturating_sub(1)..=(j + 1).min(n)).map(move |q| [p, q]))
    }
}

/// What stands beside the stretch `x` (module docs): the region both patches share, a piece that
/// may hold a crossing, or neither.
/// `own`: both patches were NURBS as given (not closed forms' images), and are asked by the
/// certified proof over a piece beside the stretch ([`same_place`], row PF4990) instead of the
/// pin's shape test at its middle.
#[allow(clippy::too_many_arguments)] // the pair, the stretch and the limits
fn shared_at(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    x: &Stretch,
    res: Resolution,
    angle: f64,
    own: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside, Cut> {
    let tol = res.approx().mm();
    if x.kind != Kind::Coincident {
        return Ok(Beside::Apart);
    }
    let (k, side) = x.on;
    let t = x.over.mid();
    let [pa, pb] = &x.pcurves;
    let ([this, other], [this_e, other_e]) = (ordered(k, s), ordered(k, e));
    let [here, near] = ordered(k, [pa.point(t), pb.point(t)]);
    // The pcurve on the other patch may be a fit, so its point there is moved to the foot; on
    // a patch that closes on itself the pcurve may run a whole turn off its extent, so the
    // foot starts from the same place inside it.
    let near = into_extent(near, periods(other, other_e, tol), other_e);
    let Some(there) = foot(other, other_e, near, this.point(here)).map(|f| f.uv) else {
        return Ok(Beside::Apart);
    };
    let uv = ordered(k, [here, there]);
    let feet = |p: Point2, from: Point2| {
        foot(other, other_e, from, this.point(p))
            .filter(|f| !f.held)
            .map(|f| f.uv)
    };
    let one_side = || same_side(this, other, other_e, side, here, there, tol);
    let same = if own {
        // Row PF4990, scx's own design: one certified decision, chosen from the kinds as
        // given, over the piece beside the stretch that lies on both patches.
        let Some(piece) = beside_stretch(
            this,
            this_e,
            side,
            here,
            there,
            res.zone().mm(),
            &feet,
            budget,
            stop,
        )?
        else {
            return Ok(Beside::Apart);
        };
        let within = Within {
            // Within the zone, the distance at which two places are one, as the sides' stretches
            // and the rest of the region are read: at the pin's half of it a film between the
            // two was one place to neither this nor the search, and the pair was refused.
            gap: res.zone().mm(),
            turn: Some(parallel_limit()),
        };
        let pair = [this, other];
        match same_place::paired(pair, &piece, other_e, there, within, &feet, budget, stop)? {
            Proof::Held(_) => true,
            Proof::Turned if one_side() => {
                return Ok(Beside::Open(Open {
                    on: k,
                    piece,
                    at: this.point(here),
                    near: there,
                }));
            }
            Proof::Turned | Proof::Not => false,
        }
    } else {
        one_shape(s, uv, tol, angle)
    };
    Ok(if same && one_side() {
        Beside::Shared(uv)
    } else {
        Beside::Apart
    })
}

/// What stands beside the film `x` ([`Rims::films`]). The patches share a region there where they are proved one place over a strip along the whole of it, of one width, and lie on one
/// side of it ([`same_side`]). The strip is a step of the lattice ([`Lattice`]) wide, by halves
/// narrower where the other patch ends or parts first.
///
/// Two patches that cross within the zone of each other are one place there too, so the region
/// may stand for the search only where their normals are parallel: the angle between them is
/// proved within the limit at every pair of points of the strip ([`Within::turn`]). A strip is not
/// tried narrower than twice the zone over that limit, the least width across which the mean
/// slope between the two is within it. That is a screen: it bounds the slope nowhere.
///
/// A strip that is one place without that angle may hold a crossing ([`Open`]), and so may one the
/// screen turns down at its first width. What is not proved one place is no side of a region.
// perf: one proof along each side a film past the pcurve's bar stands off, for patches that were
// NURBS as given.
fn film_at(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    x: &Stretch,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside, Cut> {
    let (k, side) = x.on;
    let ([this, other], [this_e, other_e]) = (ordered(k, s), ordered(k, e));
    let [on_this, on_other] = ordered(k, x.pcurves.each_ref());
    let turns = periods(other, other_e, res.approx().mm());
    // A foot stopped on the other patch's side is one too: the proof asks nothing of the feet,
    // and an end of the film is on that side to the tolerance only.
    let foot_from = |p: Point2, from: Point2| foot(other, other_e, from, this.point(p));
    let feet = |p: Point2, from: Point2| foot_from(p, from).map(|f| f.uv);
    let start = |t: f64| into_extent(on_other.point(t), turns, other_e);
    let (lo, mid, hi) = (x.over.min(), x.over.mid(), x.over.max());
    let here = on_this.point(mid);
    let (Some(there), Some(grid)) = (feet(here, start(mid)), Lattice::of(this, this_e)) else {
        return Ok(Beside::Apart);
    };
    let Some(into) = inward(this, side, here).map(Vec3::length) else {
        return Ok(Beside::Apart);
    };
    let [m, n] = grid.n;
    #[allow(clippy::cast_precision_loss)] // a few hundred steps
    let mut wide = match side {
        Side::ULow | Side::UHigh => this_e.x_length() / m as f64,
        Side::VLow | Side::VHigh => this_e.y_length() / n as f64,
    };
    let zone = res.zone().mm();
    // The screen: each stands within the zone of the other at both sides of the strip.
    let least = 2.0 * zone / parallel_limit();
    let strip = |w: f64| match side {
        Side::ULow => [this_e.x_min(), lo, this_e.x_min() + w, hi],
        Side::UHigh => [this_e.x_max() - w, lo, this_e.x_max(), hi],
        Side::VLow => [lo, this_e.y_min(), hi, this_e.y_min() + w],
        Side::VHigh => [lo, this_e.y_max() - w, hi, this_e.y_max()],
    };
    let inner = |w: f64, t: f64| match side {
        Side::ULow => Point2::new(this_e.x_min() + w, t),
        Side::UHigh => Point2::new(this_e.x_max() - w, t),
        Side::VLow => Point2::new(t, this_e.y_min() + w),
        Side::VHigh => Point2::new(t, this_e.y_max() - w),
    };
    let tol = res.approx().mm();
    let one_side = || same_side(this, other, other_e, side, here, there, tol);
    let open = |piece: Extent2d, near: Point2| {
        Beside::Open(Open {
            on: k,
            piece,
            at: this.point(here),
            near,
        })
    };
    let mut parts = false;
    loop {
        let narrow = wide * into < least;
        if narrow && parts {
            return Ok(Beside::Apart);
        }
        let mut inside = true;
        for t in [lo, mid, hi] {
            same_place::pay(budget, stop)?;
            let p = inner(wide, t);
            inside = foot_from(p, start(t))
                .is_some_and(|f| (other.point(f.uv) - this.point(p)).length() <= zone);
            if !inside {
                break;
            }
        }
        if !inside {
            parts = true;
            wide *= 0.5;
            continue;
        }
        let [u0, v0, u1, v1] = strip(wide);
        let piece = Extent2d::from_bounds(u0, v0, u1, v1).and_then(|p| p.intersect(*this_e));
        let Some(piece) = piece else {
            return Ok(Beside::Apart);
        };
        // The strip runs the whole film: only its inner side may be drawn in.
        let whole = match side {
            Side::ULow | Side::UHigh => [Point2::new(here.x, lo), Point2::new(here.x, hi)],
            Side::VLow | Side::VHigh => [Point2::new(lo, here.y), Point2::new(hi, here.y)],
        };
        let piece = off_slivers(this, piece, whole, here, zone);
        let near = feet(piece.min(), start(lo));
        if narrow {
            return Ok(if one_side() {
                open(piece, near.unwrap_or(there))
            } else {
                Beside::Apart
            });
        }
        let Some(near) = near else {
            return Ok(Beside::Apart);
        };
        let pair = [this, other];
        let within = Within {
            gap: zone,
            turn: Some(parallel_limit()),
        };
        let m = match same_place::paired(pair, &piece, other_e, near, within, &feet, budget, stop)?
        {
            Proof::Held(m) => m,
            Proof::Turned if one_side() => return Ok(open(piece, near)),
            Proof::Turned | Proof::Not => return Ok(Beside::Apart),
        };
        // The middle's foot was found by itself: it is the film's only on the sheet proved.
        let of_it = m.holds(other, [here, there], budget, stop)?;
        return Ok(if of_it && one_side() {
            Beside::Shared(ordered(k, [here, there]))
        } else {
            Beside::Apart
        });
    }
}

/// Whether the region beside the stretch at `here` (on `this`'s side `side`; `there` on
/// `other`) lies on the stretch's side of every side of `other` the point is on: patches that
/// only continue each other share nothing (the pin's test of the two binormals).
fn same_side(
    this: &Surface,
    other: &Surface,
    other_e: &Extent2d,
    side: Side,
    here: Point2,
    there: Point2,
    tol: f64,
) -> bool {
    let Some(into) = inward(this, side, here) else {
        return false;
    };
    let jet = other.jet::<1>(there, [Approach::Above; 2]);
    let (Some(du), Some(dv)) = (jet.get(1, 0), jet.get(0, 1)) else {
        return false;
    };
    let (du, dv) = (du.length(), dv.length());
    let sides = [
        (Side::ULow, (there.x - other_e.x_min()) * du),
        (Side::UHigh, (other_e.x_max() - there.x) * du),
        (Side::VLow, (there.y - other_e.y_min()) * dv),
        (Side::VHigh, (other_e.y_max() - there.y) * dv),
    ];
    let mut on = sides.into_iter().filter(|&(_, off)| off <= tol);
    on.all(|(b, _)| inward(other, b, there).is_some_and(|d| into.dot(d) > 0.0))
}

/// The piece of `this` beside its side `side` at `here` that is asked: a step of its lattice
/// ([`Lattice`]) inward and a step each way along the side, inside `e`, drawn in towards
/// `here` by halves while a corner has no foot inside `other` (where `other` ends first, its
/// side supplies the end). `None` where none is left. The proof over it is of a seed of the
/// region, not of the region ([`Region::is_bounded`] samples the rest).
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
#[allow(clippy::too_many_arguments)] // the pair, the stretch's middle and the limits
fn beside_stretch(
    this: &Surface,
    e: &Extent2d,
    side: Side,
    here: Point2,
    there: Point2,
    zone: f64,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, Cut> {
    let Some(grid) = Lattice::of(this, e) else {
        return Ok(None);
    };
    let [m, n] = grid.n;
    #[allow(clippy::cast_precision_loss)] // a few hundred steps
    let (du, dv) = (e.x_length() / m as f64, e.y_length() / n as f64);
    let (u, v) = match side {
        Side::ULow => ([e.x_min(), e.x_min() + du], [here.y - dv, here.y + dv]),
        Side::UHigh => ([e.x_max() - du, e.x_max()], [here.y - dv, here.y + dv]),
        Side::VLow => ([here.x - du, here.x + du], [e.y_min(), e.y_min() + dv]),
        Side::VHigh => ([here.x - du, here.x + du], [e.y_max() - dv, e.y_max()]),
    };
    let whole = Extent2d::from_bounds(u[0], v[0], u[1], v[1]).and_then(|p| p.intersect(*e));
    let Some(mut piece) = whole else {
        return Ok(None);
    };
    // Halving: each corner moves half way to `here` (a fixed number of halvings, to a piece
    // a millionth of the lattice step).
    for _ in 0..HALVINGS {
        let corners = [
            Point2::new(piece.x_min(), piece.y_min()),
            Point2::new(piece.x_min(), piece.y_max()),
            Point2::new(piece.x_max(), piece.y_min()),
            Point2::new(piece.x_max(), piece.y_max()),
        ];
        let mut inside = true;
        for c in corners {
            same_place::pay(budget, stop)?;
            inside = feet(c, there).is_some();
            if !inside {
                break;
            }
        }
        if inside {
            return Ok(Some(off_slivers(this, piece, [here, here], here, zone)));
        }
        let half = |x: f64, to: f64| to + 0.5 * (x - to);
        let Some(next) = Extent2d::from_bounds(
            half(piece.x_min(), here.x),
            half(piece.y_min(), here.y),
            half(piece.x_max(), here.x),
            half(piece.y_max(), here.y),
        ) else {
            return Ok(None);
        };
        piece = next;
    }
    Ok(None)
}

/// `piece` of `s` drawn in to `s`'s own knots where a bound runs past one by about `zone` or less,
/// never past the points `keep`. It only proposes a piece: the lengths are read by the partials
/// at `at` alone, which do not bound the width of what is drawn off, so nothing is claimed of
/// that. The proof cuts its cells
/// at the knots: over a sliver nanometres wide the rounding of the difference's partials is as
/// large as the patch's own, and normals that are parallel are not proved so (row PF4990: a ball's
/// socket whose lattice stood `1.6e-10` of its parameter off its knots). What is drawn off is left
/// to the walk, as all past the piece is.
fn off_slivers(s: &Surface, piece: Extent2d, keep: [Point2; 2], at: Point2, zone: f64) -> Extent2d {
    let jet = s.jet::<1>(at, [Approach::Above; 2]);
    let (Surface::Nurbs(n), Some(du), Some(dv)) = (s, jet.get(1, 0), jet.get(0, 1)) else {
        return piece;
    };
    let drawn = |[lo, hi]: [f64; 2], [a, b]: [f64; 2], axis, speed: f64| {
        let knots = n.knots(axis);
        let near = |x: f64, k: f64| (x - k).abs() * speed <= zone;
        let inner = |from: f64, k: f64| if near(from, k) { k } else { from };
        let up = knots.iter().filter(|&&k| k > lo && k <= a.min(b));
        let down = knots.iter().filter(|&&k| k < hi && k >= a.max(b));
        [
            up.fold(lo, |x, &k| x.max(inner(lo, k))),
            down.fold(hi, |x, &k| x.min(inner(hi, k))),
        ]
    };
    let [p, q] = keep;
    let x = [piece.x_min(), piece.x_max()];
    let y = [piece.y_min(), piece.y_max()];
    let [x0, x1] = drawn(x, [p.x, q.x], ParamAxis::U, du.length());
    let [y0, y1] = drawn(y, [p.y, q.y], ParamAxis::V, dv.length());
    match Extent2d::from_bounds(x0, y0, x1, y1) {
        Some(e) if e.x_length() > 0.0 && e.y_length() > 0.0 => e,
        _ => piece,
    }
}

/// The piece of `this` that holds the known point `here` (`there` its foot on the other patch)
/// and `to`, with the foot of its least corner: the box of the two, a direction it is thinner
/// in than a step of the lattice ([`Lattice`]) widened by up to that inside `e`, by halves
/// while a corner has no foot inside the other patch. `None` where none is left. It only
/// proposes the piece: the proof reads all of it.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
#[allow(clippy::too_many_arguments)] // the patch, the two points and the limits
fn piece_between(
    this: &Surface,
    e: &Extent2d,
    [here, there]: [Point2; 2],
    to: Point2,
    zone: f64,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent2d, Point2)>, Cut> {
    let Some(grid) = Lattice::of(this, e) else {
        return Ok(None);
    };
    let [m, n] = grid.n;
    #[allow(clippy::cast_precision_loss)] // a few hundred steps
    let step = [e.x_length() / m as f64, e.y_length() / n as f64];
    let ends = [here, to];
    let (lo, hi) = (
        Point2::new(here.x.min(to.x), here.y.min(to.y)),
        Point2::new(here.x.max(to.x), here.y.max(to.y)),
    );
    let mut wide = [(hi.x - lo.x, step[0]), (hi.y - lo.y, step[1])]
        .map(|(length, step)| if length < step { step } else { 0.0 });
    for _ in 0..HALVINGS {
        let piece = Extent2d::from_bounds(
            lo.x - wide[0],
            lo.y - wide[1],
            hi.x + wide[0],
            hi.y + wide[1],
        )
        .and_then(|p| p.intersect(*e));
        let Some(piece) = piece else {
            return Ok(None);
        };
        let piece = off_slivers(this, piece, ends, here, zone);
        // Each corner's foot is walked to from the known point, in even steps.
        let mut walk = |c: Point2| -> Result<Option<Point2>, Cut> {
            let mut near = there;
            for i in 1..=GATE_STEPS {
                same_place::pay(budget, stop)?;
                let at = here + (c - here) * (f64::from(i) / f64::from(GATE_STEPS));
                let Some(f) = feet(at, near) else {
                    return Ok(None);
                };
                near = f;
            }
            Ok(Some(near))
        };
        let (a, b) = (piece.min(), piece.max());
        let least = walk(a)?;
        let mut inside = least.is_some();
        for c in [Point2::new(a.x, b.y), Point2::new(b.x, a.y), b] {
            inside = inside && walk(c)?.is_some();
        }
        if let Some(near) = least.filter(|_| inside) {
            return Ok(Some((piece, near)));
        }
        if wide == [0.0; 2] {
            return Ok(None);
        }
        wide = wide.map(|w| 0.5 * w);
    }
    Ok(None)
}

/// `uv` moved by whole `periods` (each parameter's, where the patch closes across it) to the
/// same place inside `e`, where there is one.
fn into_extent(uv: Point2, periods: [Option<f64>; 2], e: &Extent2d) -> Point2 {
    let onto = |x: f64, period: Option<f64>, lo: f64| match period {
        Some(p) if p > 0.0 => lo + (x - lo).rem_euclid(p),
        _ => x,
    };
    Point2::new(
        onto(uv.x, periods[0], e.x_min()),
        onto(uv.y, periods[1], e.y_min()),
    )
}

/// The partial of `s` at `uv` on its side `side` that points into the patch.
fn inward(s: &Surface, side: Side, uv: Point2) -> Option<Vec3> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]);
    Some(match side {
        Side::ULow => jet.get(1, 0)?,
        Side::UHigh => -jet.get(1, 0)?,
        Side::VLow => jet.get(0, 1)?,
        Side::VHigh => -jet.get(0, 1)?,
    })
}

/// The pin's `check_shape_match`: whether the two surfaces at `uv` are one place, with one
/// tangent plane and one second fundamental form, read along the first one's partials and
/// between them.
fn one_shape(s: [&Surface; 2], uv: [Point2; 2], tol: f64, angle: f64) -> bool {
    let ([a, b], [ua, ub]) = (s, uv);
    if (a.point(ua) - b.point(ub)).length() >= tol {
        return false;
    }
    let (Some(na), Some(nb)) = (normal(a, ua), normal(b, ub)) else {
        return false;
    };
    if na.cross(nb).length() > angle {
        return false;
    }
    let flip = if na.dot(nb) > 0.0 { 1.0 } else { -1.0 };
    let jet = a.jet::<1>(ua, [Approach::Above; 2]);
    let unit = |d: Option<&Vec3>| d.and_then(|d| d.normalized()).map(UnitVec3::as_vec);
    let (Some(du), Some(dv)) = (unit(jet.get(1, 0).as_ref()), unit(jet.get(0, 1).as_ref())) else {
        return false;
    };
    let bend = |s: &Surface, uv, d| {
        s.normal_curvature(uv, [Approach::Above; 2], d)
            .map(|b| b.along)
    };
    [dv, du, du + dv].into_iter().all(|d| {
        bend(a, ua, d)
            .zip(bend(b, ub, d))
            .is_some_and(|(p, q)| (flip * p - q).abs() <= angle)
    })
}

/// A point of a patch nearest another point, near where it was looked for.
pub(super) struct Foot {
    pub(super) uv: Point2,
    /// Whether it is on a side with the other point beyond that: no perpendicular foot.
    pub(super) held: bool,
}

/// The foot of `p` on `s` over `e`, by Newton's method from `near` (Gauss-Newton's step where
/// Newton's matrix is not positive definite); `None` where it does not settle.
pub(super) fn foot(s: &Surface, e: &Extent2d, near: Point2, p: Point3) -> Option<Foot> {
    let size = e.max_dimension();
    let mut uv = near;
    for _ in 0..FOOT_STEPS {
        let jet = s.jet::<2>(uv, [Approach::Above; 2]);
        let r = p - s.point(uv);
        let (du, dv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let first = (du.dot(du), du.dot(dv), dv.dot(dv));
        let newton = (
            first.0 - r.dot(jet.get(2, 0)?),
            first.1 - r.dot(jet.get(1, 1)?),
            first.2 - r.dot(jet.get(0, 2)?),
        );
        // Newton's step where its matrix is positive definite; else, from a start far enough
        // round a bend that the distance is not convex there, the Gauss-Newton step (the
        // first fundamental form alone), which always goes downhill and becomes Newton's
        // as the residual vanishes. The step rule is read from the point, not a retry.
        let definite = |(a, b, c): (f64, f64, f64)| a > 0.0 && a * c - b * b > 0.0;
        let (a, b, c) = if definite(newton) { newton } else { first };
        if !definite((a, b, c)) {
            return None;
        }
        let det = a * c - b * b;
        let (x, y) = (r.dot(du), r.dot(dv));
        let full = Vec2::new((c * x - b * y) / det, (a * y - b * x) / det);
        // A step over a side stops there, and the other parameter's is the best along the side.
        let aim = uv + full;
        let stop = e.clamp_point(aim);
        let mut to = full;
        if stop.x != aim.x {
            to.x = stop.x - uv.x;
            to.y = (y - b * to.x) / c;
        } else if stop.y != aim.y {
            to.y = stop.y - uv.y;
            to.x = (x - b * to.y) / a;
        }
        let next = e.clamp_point(uv + to);
        let moved = (next - uv).length();
        uv = next;
        if moved <= 1e-12 * size {
            let held = full.length() > 1e-9 * size;
            return Some(Foot { uv, held });
        }
    }
    None
}
