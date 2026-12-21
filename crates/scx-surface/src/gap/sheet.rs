// Written for solidcorex. Apache-2.0.
//! The one-sided gap of a piece of one surface from another (row `PF6250`): an upper bound,
//! proved, on the distance from every point of `from` over a uv cell, restricted to a region
//! of it (a face's trims), to the surface `to`, or a point of the region proved farther than
//! an allowance. What a saved-model check asks to prove that a face of one body lies on a
//! face of another whose support differs (a plane strip within a rounding of a cylinder, a
//! surface of revolution and the torus it is).
//!
//! The search is the curve gaps' branch and bound ([`super::search`]) in two parameters: a
//! max-heap of cells keyed by an upper bound on the distance over the cell, the lower end the
//! largest certified distance at a corner inside the region. A cell proved outside the region
//! is dropped; one inside or across its boundary is bounded whole (a superset of the region's
//! part of it, so the bound holds). A cell whose bound is within the allowance is settled;
//! the rest are quartered. The cells start cut at the knots of a NURBS `from` and the arcs of
//! an analytic one, so each lies on one polynomial piece or arc.
//!
//! **A cell's bound.** For `f` with bounded second partials on a cell of sides `h_u`, `h_v`,
//! the bilinear interpolant `I f` of its corners is within `h_u^2 / 8 sup |f_uu| + h_v^2 / 8
//! sup |f_vv|` of `f` (the error of interpolating along `u`, plus the interpolant along `u` of
//! the error along `v`, a convex combination), and `|I f|` is at most its largest corner, so
//! `sup |f| <= max |f(corner)| + h_u^2 / 8 sup |f_uu| + h_v^2 / 8 sup |f_vv|`; for a vector
//! `f` the same, the norms of the partials' enclosures. The second partials are enclosed by
//! forward differentiation in intervals ([`Jet2`]) along `u` with `v` held as the cell's
//! interval, and along `v` likewise. The bound is the smaller of that and the direct
//! enclosure of `|f|` over the cell.
//!
//! **Which `f`**, chosen up front from `to`:
//! - **An analytic kind** (plane, cylinder, cone, sphere, torus): the kind's closed-form
//!   distance in its own frame, as the curve gaps take it ([`Kind::dist`]), of `from`'s point:
//!   `f` is the signed distance, exact, so the bound is the gap itself to second order and a
//!   corner's bracket is the distance enclosed both ways.
//! - **Any other surface** (NURBS, procedural): a correspondence. Any map `phi` from the cell
//!   into `to`'s uv bounds the distance above, `d(S(u, v), T) <= |S(u, v) - T(phi(u, v))|`; here
//!   `phi` is the bilinear map through the corners' feet on `to` ([`Surface::invert`]; any
//!   foot serves, a foot only tightens the bound), a periodic direction taken within half a
//!   period of the first corner's. `f = S - T o phi`, its second partials by the chain rule
//!   (`phi` is affine along each direction), with the chord bound on `|f|^2` as the curve
//!   gaps' [`super::vector_bound`] takes it as well. A corner's lower bound is the certified
//!   nearest of a NURBS `to` ([`Surface::invert_gapped`], padded as [`super::nurbs`]'s point
//!   brackets are) or of the net a procedural `to` is certified within (widened by its bound);
//!   where neither holds (a procedural surface with no certified net) no point is proved off,
//!   and a gap past the allowance is undecided.
//!
//! A surface read by its own formula (the analytic kinds, a procedural revolution, closed-form
//! extrusion or one-piece sweep, `super::own_formula`) takes its jets on each arc a box meets,
//! cut at a NURBS generator's knots too, hulled; a NURBS surface its partials over the box
//! (`super::nurbs::partials`), and no chord bound where the box crosses a line the surface is
//! only C0 across. A procedural surface not read by its formula gets the direct enclosure
//! alone ([`Surface::box_over`]), which converges at the first order.
//!
//! One budget unit per cell and per corner evaluated, and a NURBS foot's search its own; the
//! stop flag is polled per cell.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | none: the pin's saved-model and coincidence checks sample points of one face against the other surface | [`sheet_surface_gap`]: a proved bound, or a proved witness, or undecided with the bracket reached |

use core::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

use scx_curve::arcs::Arcs;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::{Jet2, norm};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::nurbs::{chain, partials, point_over, short};
use super::{
    Bracket, Dist, GapError, Kind, Loc, Short, arcs_of, bracket_of, eval_ivl, eval_jet,
    extrusion_arcs, kind_of, sub3, through_net,
};
use crate::common::Axes;
use crate::nurbs_invert::{self, GAP_REL};
use crate::procedural::{Definition, Generator, Procedural};
use crate::surface::Surface;

/// The most parts a box is cut into along one direction at arcs and knots for the formula's
/// jets; past it the box gets the direct enclosure alone.
const MAX_PARTS: usize = 8;

/// The most cells a direction of the first cell is cut into at `from`'s knots and arcs; past
/// it the cuts are spread evenly over them (the search quarters the rest).
const MAX_FIRST: usize = 64;

/// Where a uv cell or point lies against the region a gap is asked over ([`Region`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CellPlace {
    /// Wholly inside the region.
    Inside,
    /// Wholly outside it: no point of the region is in the cell.
    Outside,
    /// Neither shown: it may meet the region's boundary.
    Across,
}

/// The region of `from`'s uv a [`sheet_surface_gap`] is asked over: a face's trimmed region,
/// read by its caller (the surface crate sits below the trims).
pub trait Region {
    /// Where the whole of `cell` lies: [`CellPlace::Outside`] only when proved to hold no point
    /// of the region, [`CellPlace::Inside`] only when proved to lie in it.
    fn cell(&mut self, cell: Extent2d) -> CellPlace;
    /// Where `p` lies: [`CellPlace::Inside`] only when proved in the region.
    fn point(&mut self, p: Point2) -> CellPlace;
}

/// The whole cell as the region.
#[derive(Debug, Clone, Copy, Default)]
pub struct WholeCell;

impl Region for WholeCell {
    fn cell(&mut self, _: Extent2d) -> CellPlace {
        CellPlace::Inside
    }
    fn point(&mut self, _: Point2) -> CellPlace {
        CellPlace::Inside
    }
}

/// A [`sheet_surface_gap`] decided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SheetGap {
    /// Every point of the region lies within `bound` of `to`; `bound` is at most the
    /// allowance.
    Within {
        /// The proved upper bound on the distance.
        bound: f64,
    },
    /// A point of the region proved farther from `to` than the allowance.
    Exceeds {
        /// Its parameters on `from`.
        uv: Point2,
        /// `from`'s point there (rounded).
        point: Point3,
        /// A lower bound on its distance from `to`, above the allowance.
        lower: f64,
    },
}

/// The one-sided gap of `from` over `cell`, restricted to `region`, from the whole of `to`,
/// decided against `allowance`: within it, with the bound proved, or past it, with a witness
/// (see the module).
///
/// # Errors
///
/// [`GapError::BadAim`] for an allowance not finite or negative; [`GapError::NotFinite`] for
/// a cell not finite; [`GapError::Undecided`] with the bracket reached when the budget runs
/// out ([`Short::Exhausted`]), `stop` is set ([`Short::Stopped`]), the cells that keep the
/// bound past the allowance cannot be cut finer, or no point past it can be proved
/// ([`Short::Precision`]), or a NURBS foot's search fails ([`Short::Defect`]).
pub fn sheet_surface_gap(
    from: &Surface,
    cell: Extent2d,
    region: &mut dyn Region,
    to: &Surface,
    allowance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SheetGap, GapError> {
    if !(allowance.is_finite() && allowance >= 0.0) {
        return Err(GapError::BadAim { value: allowance });
    }
    let (lo, hi) = (cell.min(), cell.max());
    if ![lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite()) {
        return Err(GapError::NotFinite);
    }
    let mut s = Sheet {
        from,
        to: To::of(to),
        allowance,
        coaxial: coaxial_pad(from, cell, to, allowance),
        corners: HashMap::new(),
        lower: 0.0,
        settled: 0.0,
        stuck: None,
        last_foot: None,
    };
    s.run(cell, region, budget, stop)
}

/// How the distance to `to` is read.
enum To<'a> {
    /// An analytic kind's closed form.
    Kind { kind: Kind, axes: Axes },
    /// A correspondence through feet on the surface.
    Feet(&'a Surface),
}

impl<'a> To<'a> {
    fn of(s: &'a Surface) -> Self {
        kind_of(s).map_or(Self::Feet(s), |(kind, axes)| Self::Kind { kind, axes })
    }
}

/// What a corner holds: the enclosures the cells' bounds read, and its distance's bounds.
#[derive(Clone, Copy, Debug)]
struct Corner {
    /// The signed distance (an analytic kind), or the cone's apex distance; for a
    /// correspondence `|S - T(foot)|`.
    g: Ivl,
    /// The cone's distance across its generator; whole for other kinds.
    perp: Ivl,
    /// The foot on `to` (a correspondence).
    foot: Point2,
    /// `from`'s point enclosed.
    p: [Ivl; 3],
    /// An upper bound on the distance at the corner.
    upper: f64,
    /// Whether its lower bound was looked at yet.
    tried: bool,
}

/// A cell waiting to be quartered, keyed by its bound.
struct Cell {
    upper: f64,
    ext: Extent2d,
    /// Which directions to cut it in, `(u, v)`.
    split: (bool, bool),
}

impl PartialEq for Cell {
    fn eq(&self, o: &Self) -> bool {
        self.upper.total_cmp(&o.upper) == Ordering::Equal
    }
}
impl Eq for Cell {}
impl PartialOrd for Cell {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Cell {
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper.total_cmp(&o.upper)
    }
}

struct Sheet<'a> {
    from: &'a Surface,
    to: To<'a>,
    allowance: f64,
    /// Where `from` and `to` turn about one axis: the distance is then the same at every `u`
    /// of a `v` to within this pad ([`coaxial_pad`]), and cells are read and cut in `v` alone.
    coaxial: Option<f64>,
    corners: HashMap<(u64, u64), Corner>,
    /// The largest lower bound proved at a point inside the region.
    lower: f64,
    /// The largest bound of a settled cell.
    settled: f64,
    /// The largest bound of a cell that cannot be cut finer.
    stuck: Option<f64>,
    /// The last foot found, a warm start for the next.
    last_foot: Option<Point2>,
}

/// What a cell's evaluation came to.
enum Outcome {
    Drop,
    Settled(f64),
    /// Its bound, and which directions to cut it in (`u`, `v`).
    Open(f64, (bool, bool)),
    Exceeds(SheetGap),
}

/// A cell's bound and how much of it each direction's curvature term gives.
struct Bound {
    upper: f64,
    term_u: f64,
    term_v: f64,
}

impl Bound {
    const NONE: Self = Self {
        upper: f64::INFINITY,
        term_u: f64::INFINITY,
        term_v: f64::INFINITY,
    };
}

impl Sheet<'_> {
    fn run(
        &mut self,
        cell: Extent2d,
        region: &mut dyn Region,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SheetGap, GapError> {
        let mut heap: BinaryHeap<Cell> = BinaryHeap::new();
        let (us, vs) = first_cuts(self.from, cell);
        let us = if self.coaxial.is_some() {
            vec![cell.min().x, cell.max().x]
        } else {
            us
        };
        for (&u0, &u1) in us.iter().zip(us.iter().skip(1)) {
            for (&v0, &v1) in vs.iter().zip(vs.iter().skip(1)) {
                let Some(ext) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                match self.push(ext, region, &mut heap, budget, stop) {
                    Ok(Some(done)) => return Ok(done),
                    Ok(None) => {}
                    // The cell being evaluated has no bound yet.
                    Err(why) => return Err(self.undecided(f64::INFINITY, why)),
                }
            }
        }
        while let Some(top) = heap.pop() {
            let (lo, hi) = (top.ext.min(), top.ext.max());
            let mu = lo.x + (hi.x - lo.x) / 2.0;
            let mv = lo.y + (hi.y - lo.y) / 2.0;
            let su = top.split.0 && lo.x < mu && mu < hi.x;
            let sv = top.split.1 && lo.y < mv && mv < hi.y;
            // A direction asked but not cuttable leaves the other; neither, the cell is stuck.
            let (su, sv) = match (su, sv) {
                (false, false) if self.coaxial.is_none() => {
                    (lo.x < mu && mu < hi.x, lo.y < mv && mv < hi.y)
                }
                x => x,
            };
            if !su && !sv {
                self.stuck = Some(self.stuck.map_or(top.upper, |s| s.max(top.upper)));
                continue;
            }
            let ucuts: &[f64] = if su { &[lo.x, mu, hi.x] } else { &[lo.x, hi.x] };
            let vcuts: &[f64] = if sv { &[lo.y, mv, hi.y] } else { &[lo.y, hi.y] };
            for (&u0, &u1) in ucuts.iter().zip(ucuts.iter().skip(1)) {
                for (&v0, &v1) in vcuts.iter().zip(vcuts.iter().skip(1)) {
                    let Some(ext) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                        continue;
                    };
                    match self.push(ext, region, &mut heap, budget, stop) {
                        Ok(Some(done)) => return Ok(done),
                        Ok(None) => {}
                        // The cut cell's bound holds over the child, and is the largest
                        // still open.
                        Err(why) => return Err(self.undecided(top.upper, why)),
                    }
                }
            }
        }
        match self.stuck {
            Some(s) => Err(self.undecided(s, Short::Precision)),
            None => Ok(SheetGap::Within {
                bound: self.settled,
            }),
        }
    }

    fn undecided(&self, open: f64, why: Short) -> GapError {
        let upper = open.max(self.settled).max(self.stuck.unwrap_or(0.0));
        GapError::Undecided {
            reached: Bracket {
                lower: self.lower.min(upper),
                upper,
            },
            why,
        }
    }

    /// Evaluates `ext` and files it: dropped, settled, or on the heap. `Some` when a point
    /// is proved past the allowance.
    fn push(
        &mut self,
        ext: Extent2d,
        region: &mut dyn Region,
        heap: &mut BinaryHeap<Cell>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SheetGap>, Short> {
        match self.cell(ext, region, budget, stop)? {
            Outcome::Drop => {}
            Outcome::Settled(b) => self.settled = self.settled.max(b),
            Outcome::Open(upper, split) => heap.push(Cell { upper, ext, split }),
            Outcome::Exceeds(g) => return Ok(Some(g)),
        }
        Ok(None)
    }

    fn cell(
        &mut self,
        ext: Extent2d,
        region: &mut dyn Region,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, Short> {
        stop.check().map_err(|_| Short::Stopped)?;
        budget.charge(1).map_err(Short::Exhausted)?;
        if region.cell(ext) == CellPlace::Outside {
            return Ok(Outcome::Drop);
        }
        let (lo, hi) = (ext.min(), ext.max());
        // Coaxial: the corners at the cell's least `u` stand for every `u`; a witness is
        // placed at its middle `u`, its distance within the pad of theirs.
        let at = if self.coaxial.is_some() {
            [
                Point2::new(lo.x, lo.y),
                Point2::new(lo.x, lo.y),
                Point2::new(lo.x, hi.y),
                Point2::new(lo.x, hi.y),
            ]
        } else {
            [
                Point2::new(lo.x, lo.y),
                Point2::new(hi.x, lo.y),
                Point2::new(lo.x, hi.y),
                Point2::new(hi.x, hi.y),
            ]
        };
        let mid_u = lo.x + (hi.x - lo.x) / 2.0;
        let mut cs = Vec::with_capacity(4);
        for &uv in &at {
            let c = self.corner(uv, budget, stop)?;
            if c.upper > self.allowance
                && !c.tried
                && let Some(g) = self.witness(uv, mid_u, region, budget, stop)?
            {
                return Ok(Outcome::Exceeds(g));
            }
            cs.push(self.corners.get(&key(uv)).copied());
        }
        let [Some(c00), Some(c10), Some(c01), Some(c11)] = cs[..] else {
            return Err(Short::Defect("a corner of a cell was not kept"));
        };
        let b = self.bound(ext, &[c00, c10, c01, c11]);
        if b.upper <= self.allowance {
            return Ok(Outcome::Settled(b.upper));
        }
        let split = if self.coaxial.is_some() {
            (false, true)
        } else if b.term_u > 2.0 * b.term_v {
            (true, false)
        } else if b.term_v > 2.0 * b.term_u {
            (false, true)
        } else {
            (true, true)
        };
        Ok(Outcome::Open(b.upper, split))
    }

    /// The corner at `uv`, evaluated once.
    fn corner(&mut self, uv: Point2, budget: &mut Budget, stop: &Stop) -> Result<Corner, Short> {
        if let Some(c) = self.corners.get(&key(uv)) {
            return Ok(*c);
        }
        budget.charge(1).map_err(Short::Exhausted)?;
        let p = point_at(self.from, uv);
        let whole = Ivl::whole();
        let c = match &self.to {
            To::Kind { kind, axes } => {
                let l = loc(&p.map(Jet2::lift_ivl), axes);
                let d = kind.dist(&l);
                let b = bracket_of(&d);
                let (g, perp) = match d {
                    Dist::Exact(g) => (g.f, whole),
                    Dist::Cone { perp, apex, .. } => (apex.f, perp.f),
                };
                Corner {
                    g,
                    perp,
                    foot: uv,
                    p,
                    upper: b.upper,
                    tried: false,
                }
            }
            To::Feet(t) => {
                let q = mid3(p);
                let inv = t
                    .invert(q, self.last_foot, None, budget, stop)
                    .map_err(short)?;
                let foot = inv.foot().at;
                self.last_foot = Some(foot);
                let s = point_at(t, foot);
                let g = norm(sub3(p, s));
                let upper = if g.hi.is_nan() { f64::INFINITY } else { g.hi };
                Corner {
                    g,
                    perp: whole,
                    foot,
                    p,
                    upper,
                    tried: false,
                }
            }
        };
        self.corners.insert(key(uv), c);
        Ok(c)
    }

    /// A witness at the corner `uv` (already evaluated): its lower bound, where it lies
    /// inside the region; `Some` when that is past the allowance. Coaxial, the witness is
    /// the point at `mid_u` of the same `v`, its lower bound the corner's less the pad.
    fn witness(
        &mut self,
        uv: Point2,
        mid_u: f64,
        region: &mut dyn Region,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SheetGap>, Short> {
        let Some(c) = self.corners.get_mut(&key(uv)) else {
            return Ok(None);
        };
        c.tried = true;
        let c = *c;
        let (at, pad) = match self.coaxial {
            Some(pad) => (Point2::new(mid_u, uv.y), pad),
            None => (uv, 0.0),
        };
        if region.point(at) != CellPlace::Inside {
            return Ok(None);
        }
        let lower = match &self.to {
            To::Kind { kind, axes } => {
                let l = loc(&c.p.map(Jet2::lift_ivl), axes);
                bracket_of(&kind.dist(&l)).lower
            }
            To::Feet(t) => match t {
                Surface::Nurbs(n) => net_lower(n, c.p, c.foot, budget, stop)?,
                Surface::Procedural(q) => match through_net(q) {
                    Ok((n, net)) => round_down(net_lower(n, c.p, c.foot, budget, stop)? - net),
                    Err(_) => 0.0,
                },
                _ => 0.0,
            },
        };
        let lower = round_down(lower - pad);
        let lower = if lower.is_nan() { 0.0 } else { lower.max(0.0) };
        self.lower = self.lower.max(lower);
        if lower <= self.allowance {
            return Ok(None);
        }
        let point = if self.coaxial.is_some() {
            mid3(point_at(self.from, at))
        } else {
            mid3(c.p)
        };
        Ok(Some(SheetGap::Exceeds {
            uv: at,
            point,
            lower,
        }))
    }

    /// An upper bound on the distance over the cell `ext` with these corners (`[u0 v0, u1
    /// v0, u0 v1, u1 v1]`), and each direction's curvature term. Coaxial, the bound along
    /// `v` at the cell's least `u`, plus the pad.
    fn bound(&self, ext: Extent2d, c: &[Corner; 4]) -> Bound {
        let (lo, hi) = (ext.min(), ext.max());
        let (u, v) = match self.coaxial {
            Some(_) => (Ivl::from(lo.x), Ivl::new(lo.y, hi.y)),
            None => (Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)),
        };
        let h = (round_up(u.hi - u.lo), round_up(hi.y - lo.y));
        let mut b = match &self.to {
            To::Kind { kind, axes } => self.kind_bound(*kind, axes, (u, v), h, c),
            To::Feet(t) => self.feet_bound(t, (u, v), h, c),
        };
        if let Some(pad) = self.coaxial {
            b.upper = round_up(b.upper + pad);
        }
        if b.upper.is_nan() {
            b.upper = f64::INFINITY;
        }
        b
    }

    /// The jets of `from` along `u` (`v` held) and along `v` (`u` held) over the box, `None`
    /// where either is not had; along `u` `None` where `u` is a point (coaxial: no term).
    fn sheet_jets(&self, (u, v): (Ivl, Ivl)) -> Option<(Option<[Jet2; 3]>, [Jet2; 3])> {
        let along_v = jets_over(self.from, Jet2::lift_ivl(u), Jet2::variable(v))?;
        if u.lo < u.hi {
            let along_u = jets_over(self.from, Jet2::variable(u), Jet2::lift_ivl(v))?;
            Some((Some(along_u), along_v))
        } else {
            Some((None, along_v))
        }
    }

    fn kind_bound(
        &self,
        kind: Kind,
        axes: &Axes,
        (u, v): (Ivl, Ivl),
        h: (f64, f64),
        c: &[Corner; 4],
    ) -> Bound {
        let Some((ju, jv)) = self.sheet_jets((u, v)) else {
            return Bound {
                upper: self.kind_direct(kind, axes, (u, v)),
                ..Bound::NONE
            };
        };
        let dv = kind.dist(&loc(&jv, axes));
        let du = ju.map(|j| kind.dist(&loc(&j, axes)));
        let zero = || Jet2::lift_ivl(Ivl::from(0.0));
        let has_u = du.is_some();
        // Each function the kind's distance is bounded by, along both directions: `(along
        // u, along v, its corners)`.
        let mut options: Vec<(Jet2, Jet2, f64)> = Vec::new();
        match (du, dv) {
            (Some(Dist::Exact(gu)), Dist::Exact(gv)) => options.push((gu, gv, ends(c, |k| k.g))),
            (None, Dist::Exact(gv)) => options.push((zero(), gv, ends(c, |k| k.g))),
            (du, Dist::Cone { perp, apex, w }) => {
                let (pu, au, wu) = match du {
                    Some(Dist::Cone { perp, apex, w }) => (perp, apex, w),
                    _ => (zero(), zero(), Ivl::from(1.0)),
                };
                options.push((au, apex, ends(c, |k| k.g)));
                // Across the generator only where every foot of the cell is on the nappe.
                if wu.lo > 0.0 && w.lo > 0.0 {
                    options.push((pu, perp, ends(c, |k| k.perp)));
                }
            }
            _ => {}
        }
        let mut best = Bound::NONE;
        for (gu, gv, e) in options {
            let (tu, tv) = terms(h, gu.d2.mag(), gv.d2.mag());
            let direct = if has_u {
                gu.f.mag().min(gv.f.mag())
            } else {
                gv.f.mag()
            };
            let upper = round_up(e + round_up(tu + tv)).min(direct);
            if upper < best.upper || best.upper.is_nan() {
                best = Bound {
                    upper,
                    term_u: tu,
                    term_v: tv,
                };
            }
        }
        best
    }

    /// The kind's distance over `from`'s box of the cell, where its jets are not had.
    fn kind_direct(&self, kind: Kind, axes: &Axes, (u, v): (Ivl, Ivl)) -> f64 {
        let Some(b) = box_of(self.from, u, v) else {
            return f64::INFINITY;
        };
        bracket_of(&kind.dist(&loc(&b.map(Jet2::lift_ivl), axes))).upper
    }

    fn feet_bound(&self, t: &Surface, (u, v): (Ivl, Ivl), h: (f64, f64), c: &[Corner; 4]) -> Bound {
        // The feet, each periodic direction within half a period of the first's.
        let dom = t.domain();
        let first = c[0].foot;
        let home = |x: f64, base: f64, period: Option<f64>| match period {
            Some(p) if p.is_finite() && p > 0.0 => x - ((x - base) / p).round() * p,
            _ => x,
        };
        let f = c.map(|k| {
            Point2::new(
                home(k.foot.x, first.x, dom.u.period()),
                home(k.foot.y, first.y, dom.v.period()),
            )
        });
        let f = closed_ends(t, f);
        // The corners' residuals at the feet as moved, the map the chord forms read: a foot
        // moved across a seam may not be the same point of `t`.
        let e = c
            .iter()
            .zip(&f)
            .map(|(k, &at)| norm(sub3(k.p, point_at(t, at))).mag())
            .fold(
                0.0,
                |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b) },
            );
        let hull4 = |a: f64, b: f64, c: f64, d: f64| {
            Ivl::new(a.min(b).min(c.min(d)), a.max(b).max(c.max(d)))
        };
        let fu = hull4(f[0].x, f[1].x, f[2].x, f[3].x);
        let fv = hull4(f[0].y, f[1].y, f[2].y, f[3].y);
        let slope = |a: f64, b: f64, w: Ivl| (Ivl::from(b) - Ivl::from(a)) / w;
        let zero = Ivl::from(0.0);
        let direct = || match (box_of(self.from, u, v), box_of(t, fu, fv)) {
            (Some(a), Some(b)) => norm(sub3(a, b)).mag(),
            _ => f64::INFINITY,
        };
        // Along `v` (`u` held): the slopes of the two columns, hulled.
        let hv_i = Ivl::from(v.hi) - Ivl::from(v.lo);
        let dv_x = slope(f[0].x, f[2].x, hv_i).hull(slope(f[1].x, f[3].x, hv_i));
        let dv_y = slope(f[0].y, f[2].y, hv_i).hull(slope(f[1].y, f[3].y, hv_i));
        let tv = jets_over(t, Jet2::new(fu, dv_x, zero), Jet2::new(fv, dv_y, zero));
        let (Some((along_u, sv)), Some(tv)) = (self.sheet_jets((u, v)), tv) else {
            return Bound {
                upper: direct(),
                ..Bound::NONE
            };
        };
        let dv = minus(sv, tv);
        // Along `u` (`v` held), unless coaxial.
        let du = match along_u {
            None => None,
            Some(su) => {
                let hu_i = Ivl::from(u.hi) - Ivl::from(u.lo);
                let du_x = slope(f[0].x, f[1].x, hu_i).hull(slope(f[2].x, f[3].x, hu_i));
                let du_y = slope(f[0].y, f[1].y, hu_i).hull(slope(f[2].y, f[3].y, hu_i));
                let tu = jets_over(t, Jet2::new(fu, du_x, zero), Jet2::new(fv, du_y, zero));
                let Some(tu) = tu else {
                    return Bound {
                        upper: direct(),
                        ..Bound::NONE
                    };
                };
                Some(minus(su, tu))
            }
        };
        let d2 = |d: Option<[Jet2; 3]>| d.map_or(0.0, |d| norm(d.map(|j| j.d2)).mag());
        let (tu_d, tv_d) = terms(h, d2(du), norm(dv.map(|j| j.d2)).mag());
        let by_d = round_up(e + round_up(tu_d + tv_d));
        // `|D|^2`, whose second partials stay small where `|D|` is near constant as `D` turns.
        let q = |d: [Jet2; 3]| d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        let (tu_q, tv_q) = terms(h, du.map_or(0.0, |d| q(d).d2.mag()), q(dv).d2.mag());
        let by_q = round_up(round_up(round_up(e * e) + round_up(tu_q + tv_q)).sqrt());
        let mut natural = norm(dv.map(|j| j.f)).mag();
        if let Some(du) = du {
            natural = natural.min(norm(du.map(|j| j.f)).mag());
        }
        let mut upper = by_d.min(natural);
        if !by_q.is_nan() {
            upper = upper.min(by_q);
        }
        Bound {
            upper,
            term_u: tu_d,
            term_v: tv_d,
        }
    }
}

/// The feet moved across the seam of a bounded direction in which `t` closes (its two ends
/// one curve, as a revolved full circle's), where a foot found at one end lies with the
/// others at the other. Any correspondence bounds the distance from above; this one keeps
/// the cell's feet together, so its bound tightens as the cell does.
fn closed_ends(t: &Surface, mut f: [Point2; 4]) -> [Point2; 4] {
    let dom = t.domain();
    for axis in 0..2 {
        let d = if axis == 0 { dom.u } else { dom.v };
        let ParamDomain::Bounded(e) = d else {
            continue;
        };
        let (lo, hi) = (e.min(), e.max());
        let span = hi - lo;
        let near = |x: f64| (x - lo).abs() <= 1e-9 * span || (hi - x).abs() <= 1e-9 * span;
        let get = |p: Point2| if axis == 0 { p.x } else { p.y };
        // The feet off the ends say which end the cell is at.
        let off: Vec<f64> = f.iter().map(|&p| get(p)).filter(|&x| !near(x)).collect();
        let Some(&base) = off.first() else {
            continue;
        };
        let other = |x: f64| {
            if (x - lo).abs() < (hi - x).abs() {
                hi
            } else {
                lo
            }
        };
        for p in &mut f {
            let x = get(*p);
            if !near(x) || (other(x) - base).abs() >= (x - base).abs() {
                continue;
            }
            let moved = if axis == 0 {
                Point2::new(other(x), p.y)
            } else {
                Point2::new(p.x, other(x))
            };
            let (a, b) = (mid3(point_at(t, *p)), mid3(point_at(t, moved)));
            let scale = 1.0 + (a - Point3::ORIGIN).length();
            if (a - b).length() <= 1e-9 * scale {
                *p = moved;
            }
        }
    }
    f
}

fn minus(a: [Jet2; 3], b: [Jet2; 3]) -> [Jet2; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The largest magnitude at the corners of what `of` reads.
fn ends(c: &[Corner; 4], of: impl Fn(&Corner) -> Ivl) -> f64 {
    c.iter().map(|k| of(k).mag()).fold(
        0.0,
        |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b) },
    )
}

/// `(h_u^2 / 8 a, h_v^2 / 8 b)`, rounded up; a term with its side zero is zero.
fn terms((hu, hv): (f64, f64), a: f64, b: f64) -> (f64, f64) {
    let one = |h: f64, x: f64| {
        if h == 0.0 {
            0.0
        } else {
            let t = round_up(round_up(h * h) * x / 8.0);
            if t.is_nan() { f64::INFINITY } else { t }
        }
    };
    (one(hu, a), one(hv, b))
}

/// The pad within which the distance to `to` at any `u` of a `v` is the distance at any
/// other, where `from` and `to` both turn about (nearly) one axis, and that pad is under a
/// sixteenth of `allowance`; `None` otherwise (the route is chosen here, up front, from the
/// geometry).
///
/// `from`'s points at one `v` are one point turned about its axis `(o1, a1)`, and `to` is the
/// same after any turn about its axis `(o2, a2)` (a whole surface of revolution: an analytic
/// kind of one, or a procedural revolution over a whole turn). Turning `x` about the one axis
/// and about the other differ by at most `2 delta + 5 |a1 - a2| |x - o1|`, `delta` the
/// distance of `o1` from the second axis (the turn's matrices differ by at most `|sin| |a1 -
/// a2| + |1 - cos| |a1 a1^T - a2 a2^T|`), and the distance is 1-Lipschitz; `16 eps |x - o1|`
/// more for the frames' rounding.
fn coaxial_pad(from: &Surface, cell: Extent2d, to: &Surface, allowance: f64) -> Option<f64> {
    let (o1, a1) = turn_axis(from)?;
    let (o2, a2) = turn_axis(to)?;
    let a1 = if a1.dot(a2) < 0.0 { -a1 } else { a1 };
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let da = norm(sub3(iv(a1), iv(a2))).mag();
    let w = sub3(iv(o1 - Point3::ORIGIN), iv(o2 - Point3::ORIGIN));
    let a2i = iv(a2);
    let along = w[0] * a2i[0] + w[1] * a2i[1] + w[2] * a2i[2];
    let delta = norm([
        w[0] - along * a2i[0],
        w[1] - along * a2i[1],
        w[2] - along * a2i[2],
    ])
    .mag();
    // `|x - o1|` is the same at every `u` of a `v`: read at the cell's least `u`, an eighth
    // of a piece of `v` at a time (a rational piece's enclosure over all of it can be whole).
    let (_, vs) = first_cuts(from, cell);
    let mut reach = 0.0_f64;
    for (&v0, &v1) in vs.iter().zip(vs.iter().skip(1)) {
        let at = |k: u32| v0 + (v1 - v0) * f64::from(k) / 8.0;
        for k in 0..8 {
            let b = box_of(from, Ivl::from(cell.min().x), Ivl::new(at(k), at(k + 1)))?;
            reach = reach.max(norm(sub3(b, iv(o1 - Point3::ORIGIN))).mag());
        }
    }
    let pad = round_up(
        round_up(2.0 * delta) + round_up(round_up(5.0 * da + 16.0 * f64::EPSILON) * reach),
    );
    (pad.is_finite() && pad <= allowance / 16.0).then_some(pad)
}

/// The axis a surface of revolution turns about, `u` its turn: an analytic kind's (not a
/// plane) and a procedural revolution's over a whole turn.
fn turn_axis(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(_) | Surface::Nurbs(_) => None,
        Surface::Procedural(p) => {
            let Definition::Revolution(r) = p.definition() else {
                return None;
            };
            p.domain().u.period()?;
            Some((r.origin(), r.axis().as_vec()))
        }
        _ => kind_of(s).map(|(_, a)| (a.o, a.z)),
    }
}

fn key(uv: Point2) -> (u64, u64) {
    (uv.x.to_bits(), uv.y.to_bits())
}

fn mid3(p: [Ivl; 3]) -> Point3 {
    Point3::new(p[0].mid(), p[1].mid(), p[2].mid())
}

/// A point's coordinates in `axes`' frame, with their squares, as the kinds' distances read
/// them.
fn loc(p: &[Jet2; 3], axes: &Axes) -> Loc {
    let o = [
        Ivl::from(axes.o.x),
        Ivl::from(axes.o.y),
        Ivl::from(axes.o.z),
    ];
    let d = [
        p[0] - Jet2::lift_ivl(o[0]),
        p[1] - Jet2::lift_ivl(o[1]),
        p[2] - Jet2::lift_ivl(o[2]),
    ];
    let along = |w: Vec3| {
        let w = [Ivl::from(w.x), Ivl::from(w.y), Ivl::from(w.z)];
        d[0] * Jet2::lift_ivl(w[0]) + d[1] * Jet2::lift_ivl(w[1]) + d[2] * Jet2::lift_ivl(w[2])
    };
    let (x, y, z) = (along(axes.x), along(axes.y), along(axes.z));
    let qxy = x * x + y * y;
    Loc {
        z,
        qxy,
        q: qxy + z * z,
        plane: None,
    }
}

/// The certified nearest distance of `p` from the NURBS surface `n` enclosed below, padded
/// as [`super::nurbs`]'s point brackets are: the search's gap, the query's distance from the
/// enclosed point, and the rounding of the search's own point.
fn net_lower(
    n: &NurbsSurface<3>,
    p: [Ivl; 3],
    near: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Short> {
    let q = mid3(p);
    let (inv, gap) =
        nurbs_invert::invert_gapped(n, q, Some(near), None, 0.0, budget, stop).map_err(short)?;
    let foot = inv.foot();
    let Some(s) = point_over(n, [Ivl::from(foot.at.x), Ivl::from(foot.at.y)]) else {
        return Ok(0.0);
    };
    let g = norm(sub3(p, s));
    let qi = [Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z)];
    let cq = norm(sub3(p, qi)).mag();
    let (lo, hi) = net_box(n);
    let [l0, l1, l2] = lo;
    let [h0, h1, h2] = hi;
    let side = |l: f64, h: f64| Ivl::from(h) - Ivl::from(l);
    let diagonal = norm([side(l0, h0), side(l1, h1), side(l2, h2)]).mag();
    let mid = |l: f64, h: f64| Ivl::from(l + (h - l) / 2.0);
    let centre = [mid(l0, h0), mid(l1, h1), mid(l2, h2)];
    let off = norm(sub3(qi, centre)).mag();
    let eps = round_up(GAP_REL * round_up(round_up(1.5 * diagonal) + off)).max(gap);
    let fp = foot.point;
    let rounded = norm(sub3(s, [Ivl::from(fp.x), Ivl::from(fp.y), Ivl::from(fp.z)])).mag();
    let rounded = round_up(rounded + round_up(8.0 * f64::EPSILON * foot.distance));
    let pad = round_up(round_up(2.0 * round_up(cq + eps)) + rounded);
    Ok(round_down(g.lo - pad))
}

fn net_box(n: &NurbsSurface<3>) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in n.points().points() {
        for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    (lo, hi)
}

/// The arcs and knots a surface read by its own formula is cut at in each direction, so
/// each part lies on one arc and one polynomial piece; `None` for a NURBS surface and a
/// procedural one not read by its formula.
fn formula_breaks(s: &Surface) -> Option<[(Option<Arcs>, Vec<f64>); 2]> {
    match s {
        Surface::Nurbs(_) => None,
        Surface::Procedural(p) => procedural_breaks(p),
        _ => {
            let (a, b) = arcs_of(s);
            Some([(a, Vec::new()), (b, Vec::new())])
        }
    }
}

fn procedural_breaks(p: &Procedural) -> Option<[(Option<Arcs>, Vec<f64>); 2]> {
    let inner = |n: Option<scx_nurbs::NurbsCurve<3>>| -> Vec<f64> {
        n.map_or_else(Vec::new, |g| {
            let d = g.domain();
            g.knots()
                .iter()
                .copied()
                .filter(|&x| x > d.min() && x < d.max())
                .collect()
        })
    };
    if let Definition::Revolution(r) = p.definition() {
        let ((u, _), (v, _)) = p.cuts(1);
        let knots = if v.is_none() && !matches!(r.generator(), Generator::Line { .. }) {
            inner(r.generator_nurbs())
        } else {
            Vec::new()
        };
        return Some([(u, Vec::new()), (v, knots)]);
    }
    if let Some((a, b)) = extrusion_arcs(p) {
        return Some([(a, Vec::new()), (b, Vec::new())]);
    }
    let (a, b) = p.one_piece_sweep_arcs()?;
    Some([(a, Vec::new()), (b, Vec::new())])
}

/// `i` cut at the breaks of `a` and the `knots` strictly inside it; `None` past
/// [`MAX_PARTS`] parts.
fn parts_of(i: Ivl, (a, knots): &(Option<Arcs>, Vec<f64>)) -> Option<Vec<Ivl>> {
    let mut cuts: Vec<f64> = match a {
        Some(a) => a.breaks(i.lo, i.hi)?,
        None => Vec::new(),
    };
    cuts.extend(knots.iter().copied().filter(|&k| k > i.lo && k < i.hi));
    cuts.retain(|&k| k > i.lo && k < i.hi);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    if cuts.len() + 1 > MAX_PARTS {
        return None;
    }
    let mut ends = Vec::with_capacity(cuts.len() + 2);
    ends.push(i.lo);
    ends.extend(cuts);
    ends.push(i.hi);
    Some(
        ends.iter()
            .zip(ends.iter().skip(1))
            .map(|(&a, &b)| Ivl::new(a, b))
            .collect(),
    )
}

/// `S(u, v)` and its first two derivatives along the jets' variable, over the box they
/// enclose: a formula on each part it is cut into, hulled; a NURBS surface's partials by the
/// chain rule where it is C1 across every knot line the box crosses. `None` otherwise.
fn jets_over(s: &Surface, u: Jet2, v: Jet2) -> Option<[Jet2; 3]> {
    if let Surface::Nurbs(n) = s {
        let (p, c1) = partials::<2>(n, [u.f, v.f])?;
        return if c1 { chain(&p, u, v) } else { None };
    }
    let [bu, bv] = formula_breaks(s)?;
    let (us, vs) = (parts_of(u.f, &bu)?, parts_of(v.f, &bv)?);
    // The parts' second partials hulled bound the chord only where the surface is C1 across
    // their breaks. An analytic kind is smooth across its arcs; a procedural surface's
    // generator may turn a corner at a break, so a direction moving across one has no jets.
    let moves = |j: &Jet2| j.d1.lo != 0.0 || j.d1.hi != 0.0;
    if matches!(s, Surface::Procedural(_))
        && ((us.len() > 1 && moves(&u)) || (vs.len() > 1 && moves(&v)))
    {
        return None;
    }
    let mut out: Option<[Jet2; 3]> = None;
    for &ui in &us {
        for &vi in &vs {
            let near = Point2::new(ui.mid(), vi.mid());
            let part = eval_jet(
                s,
                Jet2::new(ui, u.d1, u.d2),
                Jet2::new(vi, v.d1, v.d2),
                near,
            )?;
            out = Some(match out {
                None => part,
                Some(h) => [h[0].hull(part[0]), h[1].hull(part[1]), h[2].hull(part[2])],
            });
        }
    }
    out
}

/// `S` over the box `u × v`, enclosed: the formula's or the net's parts, else
/// [`Surface::box_over`].
fn box_of(s: &Surface, u: Ivl, v: Ivl) -> Option<[Ivl; 3]> {
    if let Surface::Nurbs(n) = s {
        return point_over(n, [u, v]);
    }
    if let Some(out) = formula_box(s, u, v) {
        return Some(out);
    }
    let b = s.box_over(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?)?;
    let (lo, hi) = (b.min(), b.max());
    Some([
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ])
}

/// `S` over `u × v` by its formula on each part, hulled; `None` where it has none.
fn formula_box(s: &Surface, u: Ivl, v: Ivl) -> Option<[Ivl; 3]> {
    let [bu, bv] = formula_breaks(s)?;
    let (us, vs) = (parts_of(u, &bu)?, parts_of(v, &bv)?);
    let mut out: Option<[Ivl; 3]> = None;
    for &ui in &us {
        for &vi in &vs {
            let part = eval_ivl(s, ui, vi, Point2::new(ui.mid(), vi.mid()))?;
            out = Some(match out {
                None => part,
                Some(h) => [h[0].hull(part[0]), h[1].hull(part[1]), h[2].hull(part[2])],
            });
        }
    }
    out
}

/// `S(uv)` enclosed; whole where it cannot be.
fn point_at(s: &Surface, uv: Point2) -> [Ivl; 3] {
    box_of(s, Ivl::from(uv.x), Ivl::from(uv.y)).unwrap_or([Ivl::whole(); 3])
}

/// The first cuts of `cell` in each direction: its ends and `from`'s knots (a NURBS surface)
/// or arc breaks and knots (a formula) strictly inside, thinned evenly past [`MAX_FIRST`].
fn first_cuts(from: &Surface, cell: Extent2d) -> (Vec<f64>, Vec<f64>) {
    let (lo, hi) = (cell.min(), cell.max());
    let inner = |a: f64, b: f64, axis: usize| -> Vec<f64> {
        let mut k: Vec<f64> = match from {
            Surface::Nurbs(n) => {
                let pa = if axis == 0 {
                    ParamAxis::U
                } else {
                    ParamAxis::V
                };
                n.knot_vector(pa).knots().to_vec()
            }
            _ => match formula_breaks(from) {
                Some([bu, bv]) => {
                    let (arcs, knots) = if axis == 0 { bu } else { bv };
                    let mut k = arcs.and_then(|x| x.breaks(a, b)).unwrap_or_default();
                    k.extend(knots);
                    k
                }
                None => Vec::new(),
            },
        };
        k.retain(|&x| x > a && x < b);
        k.sort_by(f64::total_cmp);
        k.dedup();
        if k.len() + 1 > MAX_FIRST {
            let step = k.len().div_ceil(MAX_FIRST - 1);
            k = k.into_iter().step_by(step).collect();
        }
        let mut out = Vec::with_capacity(k.len() + 2);
        out.push(a);
        out.extend(k);
        out.push(b);
        out
    };
    (inner(lo.x, hi.x, 0), inner(lo.y, hi.y, 1))
}
