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
//! **The slide.** `phi` keeps the corners' feet but not the pace between them, so where `to` has
//! another parametrisation than `from`, `D = S - T(phi)` has a part along `to` of the second
//! order in the cell's size though the surfaces touch, and a bound on `|D|` pays for it as if it
//! were a gap. Any other point of `to` serves as well: the one straight across from `S`. With
//! `t_u`, `t_v` two vectors near `to`'s partials over the cell, `m` their unit normal and `a`, `b`
//! dual to them, a foot `q` with `a . (S - T(q)) = b . (S - T(q)) = 0` leaves `|m . (S - T(q))|`
//! alone. There is one near `q_0 = phi`: `q -> q + (a, b) . (S - T(q))` moves `q_0 + d` to `q_0 +
//! (a, b) . D + (I - (a, b) . M) d`, `M` in the hull of `to`'s first partials over the box (the
//! mean value along the segment, across any line `to` is only C0 across), so where `|(a, b) . D| +
//! |I - (a, b) . M| r <= r` it takes the box of half-sides `r` about `q_0` into itself, and has a
//! fixed point there (Brouwer), a foot straight across. Its distance is at most `|m . D| + |m .
//! M_u| r_u + |m . M_v| r_v`: third order, and what `to`'s partials do along `to` itself (a pace
//! that jumps at a knot) costs nothing. Where the box leaves `to`'s domain the map stops at the
//! side, the fixed point is there, and what it falls short of its aim by is added at `to`'s pace
//! (second order, in the cells along that side alone). A net's domain is its knots' even where it
//! has a period: Brouwer asks for a continuous `T`, and the two end rows of a net whose period is
//! only stated may stand apart ([`sides`]).
//!
//! **Two nets** are composed instead ([`difference`]), a cell of many knot spans at once, and
//! cut one direction at a time.
//!
//! **The end of a period.** A net is read at the high end of its period as at the low end, and where the
//! period is only stated the two rows may stand apart. A cell of `from` that comes to that end from
//! inside is bounded with the row its points there are read from: between nets composed, by a block
//! of its own; else by the step between the two rows ([`Sheet::step`]).
//!
//! **A witness** is a point proved inside the region. The largest gap is often on the region's
//! boundary (a face that runs on past the end of `to`), where no point is proved inside, so from
//! such a corner a point a little way into the cell is asked instead ([`Sheet::witness`]):
//! otherwise the cells are cut down to the strip past the allowance, a millionth of the face.
//!
//! A surface read by its own formula (the analytic kinds, a procedural revolution, closed-form
//! extrusion or one-piece sweep, `super::own_formula`) takes its jets on each arc a box meets,
//! cut at a NURBS generator's knots too, hulled; a NURBS surface its partials over the box
//! (`super::nurbs::partials`). A procedural surface that is exactly a net (a blend's face) is
//! read as that net. Where a cell crosses a line `from` is only C0 across it has no chord bound,
//! and is cut at the line first; where its feet cross one of `to`, it has one from each of the
//! pieces they meet (`pieces`). Any other procedural surface not read by its formula gets
//! the direct enclosure alone ([`Surface::box_over`]), which converges at the first order.
//!
//! One budget unit per cell and per corner evaluated, a block of two nets by its degrees, and a
//! NURBS foot's search its own; the stop flag is polled per cell.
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
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::{Jet2, norm};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

mod difference;
mod form;
mod patch;

use difference::{Block, Difference, Walk, composes, differences};
use patch::Patches;

use super::nurbs::{chain, homed, partials, point_over, read_at, shifted, short, wraps};
use super::{
    About, Bracket, Dist, GapError, Kind, Loc, Short, arcs_of, bracket_of, eval_ivl, eval_jet,
    extrusion_arcs, kind_of, sub3, through_net,
};
use crate::nurbs_invert::{self, GAP_REL};
use crate::procedural::{Definition, Generator, Procedural};
use crate::surface::Surface;

/// The most parts a box is cut into along one direction at arcs and knots for the formula's
/// jets; past it the box gets the direct enclosure alone.
const MAX_PARTS: usize = 8;

/// The most cells a direction of the first cell is cut into at `from`'s knots and arcs; past
/// it the cuts are spread evenly over them (the search quarters the rest).
const MAX_FIRST: usize = 64;

/// The steps a foot is walked in between two corners of the first cell.
const STRIDES: u32 = 8;

/// A foot past the allowance is still taken from its neighbours' within this many allowances;
/// farther off the neighbours may be on another sheet of `to`.
const FAR: f64 = 16.0;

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
        /// The proved upper bound on the distance from each of the region's points, those on its
        /// boundary with them, to the nearest point of the whole of `to`. Never less than the
        /// largest such distance; it may be more, a cell being cut no further once its own bound
        /// is within the allowance.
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
    // A surface that is exactly its net is read as that net, `from` and `to` alike.
    let (from_net, to_net) = (exact_net(from), exact_net(to));
    let from = from_net.as_ref().unwrap_or(from);
    let to = to_net.as_ref().unwrap_or(to);
    Sheet::of(from, to, cell, allowance).run(cell, region, budget, stop)
}

/// The NURBS surface `s` is exactly, where it is a procedural surface that evaluates as one (a
/// blend's face, [`Procedural::exact_net`]): the same points at the same parameters, so a gap
/// from or to it is the gap from or to `s`, with the partials only a net gives here.
fn exact_net(s: &Surface) -> Option<Surface> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    p.exact_shared_net().cloned().map(Surface::Nurbs)
}

/// How the distance to `to` is read.
enum To<'a> {
    /// An analytic kind's closed form.
    Kind { kind: Kind, about: About },
    /// A correspondence through feet on the surface.
    Feet(&'a Surface),
}

impl<'a> To<'a> {
    fn of(s: &'a Surface) -> Self {
        kind_of(s).map_or(Self::Feet(s), |(kind, axes)| {
            let about = About::new(kind, &axes);
            Self::Kind { kind, about }
        })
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

impl Corner {
    /// The corner of a point within `step` of this one's: every distance read here changes by no more
    /// than the point moves.
    fn within(mut self, step: f64) -> Self {
        let by = Ivl::new(-step, step);
        self.g = self.g + by;
        self.perp = self.perp + by;
        self.p = self.p.map(|x| x + by);
        self
    }
}

/// A cell waiting to be quartered, keyed by its bound.
struct Cell {
    upper: f64,
    ext: Extent2d,
    /// Which directions to cut it in, `(u, v)`.
    split: (bool, bool),
    /// How many cuts made it.
    depth: u32,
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

/// Two nets whose difference is composed ([`difference`]).
struct Nets<'a> {
    from: &'a NurbsSurface<3>,
    to: &'a NurbsSurface<3>,
    walk: Walk,
    /// The knot cells of each read so far.
    patches: [Patches; 2],
}

impl Nets<'_> {
    /// The corners' feet walked on from the first's.
    fn walked(&self, f: [Point2; 4]) -> [Point2; 4] {
        let first = f[0];
        f.map(|p| {
            Point2::new(
                self.walk.beside(0, p.x, first.x),
                self.walk.beside(1, p.y, first.y),
            )
        })
    }

    /// A foot walked past `to`'s domain taken back into it.
    fn home(&self, p: Point2) -> Point2 {
        let d = self.to.domain();
        let mid = d.min() + (d.max() - d.min()) / 2.0;
        Point2::new(
            self.walk.beside(0, p.x, mid.x),
            self.walk.beside(1, p.y, mid.y),
        )
    }

    /// `phi` at `uv` of the cell `ext`, its corners' `feet` walked on.
    fn phi(uv: Point2, ext: Extent2d, [a, b, c, d]: &[Point2; 4]) -> Point2 {
        let (lo, hi) = (ext.min(), ext.max());
        let (s, t) = ((uv.x - lo.x) / (hi.x - lo.x), (uv.y - lo.y) / (hi.y - lo.y));
        let (low, high) = (*a + (*b - *a) * s, *c + (*d - *c) * s);
        low + (high - low) * t
    }

    /// How far `S - T(phi)` strays, on the cell's sides that run along `u` and on those along `v`,
    /// abreast of `at`, from the line between that side's ends: what the bilinear `phi` misses of
    /// each direction, which a cut in it takes away. The ends' own part is no direction's (where a
    /// face runs on past the end of `to` it is the same all along that side). Read at eight points in
    /// floating point: it chooses a cut, and proves nothing.
    fn bulge(&self, ext: Extent2d, feet: [Point2; 4], at: Point2) -> (f64, f64) {
        let (lo, hi) = (ext.min(), ext.max());
        let feet = self.walked(feet);
        let off = |x: f64, y: f64| {
            let uv = Point2::new(x, y);
            let foot = self.home(Self::phi(uv, ext, &feet));
            let side = [scx_nurbs::Approach::Above; 2];
            match (
                self.from.point(uv.to_array(), side),
                self.to.point(foot.to_array(), side),
            ) {
                (Ok([a, b, c]), Ok([x, y, z])) => Vec3::new(a - x, b - y, c - z),
                _ => Vec3::splat(f64::INFINITY),
            }
        };
        let [o00, o10, o01, o11] = [
            off(lo.x, lo.y),
            off(hi.x, lo.y),
            off(lo.x, hi.y),
            off(hi.x, hi.y),
        ];
        let (s, t) = ((at.x - lo.x) / (hi.x - lo.x), (at.y - lo.y) / (hi.y - lo.y));
        let stray = |d: Vec3, a: Vec3, b: Vec3, s: f64| (d - (a + (b - a) * s)).length();
        (
            stray(off(at.x, lo.y), o00, o10, s).max(stray(off(at.x, hi.y), o01, o11, s)),
            stray(off(lo.x, at.y), o00, o01, t).max(stray(off(hi.x, at.y), o10, o11, t)),
        )
    }
}

struct Sheet<'a> {
    from: &'a Surface,
    to: To<'a>,
    /// Both surfaces as nets, where their difference is composed.
    nets: Option<Nets<'a>>,
    allowance: f64,
    /// `from`'s knots and arc breaks strictly inside the first cell, along `u` and `v`.
    breaks: [Vec<f64>; 2],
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
    /// The box of the control points of `to`'s net, once a witness has asked for it.
    to_box: Option<([f64; 3], [f64; 3])>,
    /// The corner of the first cells last walked to ([`Sheet::walk_to`]).
    last_at: Option<Point2>,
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
#[derive(Clone, Copy)]
struct Bound {
    upper: f64,
    term_u: f64,
    term_v: f64,
    /// Which directions to cut the cell in, where that is known before any bound.
    cut: Option<(bool, bool)>,
    /// The middle of the block it is of, between nets.
    at: Option<Point2>,
    /// The budget units of the blocks tried for it.
    units: u64,
}

impl Bound {
    const NONE: Self = Self {
        upper: f64::INFINITY,
        term_u: f64::INFINITY,
        term_v: f64::INFINITY,
        cut: None,
        at: None,
        units: 0,
    };
    const ZERO: Self = Self {
        upper: 0.0,
        term_u: 0.0,
        term_v: 0.0,
        cut: None,
        at: None,
        units: 0,
    };

    const fn of((upper, term_u, term_v): (f64, f64, f64)) -> Self {
        Self {
            upper,
            term_u,
            term_v,
            cut: None,
            at: None,
            units: 0,
        }
    }

    /// The bound of what is within either; not a number counts as infinite.
    fn max(self, o: Self) -> Self {
        let of = |a: f64, b: f64| most([a, b].into_iter());
        Self {
            upper: of(self.upper, o.upper),
            term_u: of(self.term_u, o.term_u),
            term_v: of(self.term_v, o.term_v),
            cut: self.cut.or(o.cut),
            at: self.at.or(o.at),
            units: self.units + o.units,
        }
    }
}

impl<'a> Sheet<'a> {
    fn of(from: &'a Surface, to: &'a Surface, cell: Extent2d, allowance: f64) -> Self {
        // Two nets are composed block by block, their knots no concern of the cells'.
        let nets = match (from, to) {
            (Surface::Nurbs(a), Surface::Nurbs(b)) if composes(a, b) => Some(Nets {
                from: a,
                to: b,
                walk: Walk::of(b, allowance),
                patches: Default::default(),
            }),
            _ => None,
        };
        let breaks = if nets.is_some() {
            [Vec::new(), Vec::new()]
        } else {
            first_breaks(from, cell)
        };
        Self {
            from,
            to: To::of(to),
            nets,
            breaks,
            allowance,
            coaxial: coaxial_pad(from, cell, to, allowance),
            corners: HashMap::new(),
            lower: 0.0,
            settled: 0.0,
            stuck: None,
            last_foot: None,
            to_box: None,
            last_at: None,
        }
    }

    fn run(
        &mut self,
        cell: Extent2d,
        region: &mut dyn Region,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SheetGap, GapError> {
        let mut heap: BinaryHeap<Cell> = BinaryHeap::new();
        let (us, vs) = first_cuts(&self.breaks, cell);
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
                match self.push(ext, None, region, &mut heap, budget, stop) {
                    Ok(Some(done)) => return Ok(done),
                    Ok(None) => {}
                    // The cell being evaluated has no bound yet.
                    Err(why) => return Err(self.undecided(f64::INFINITY, why)),
                }
            }
        }
        while let Some(top) = heap.pop() {
            let (lo, hi) = (top.ext.min(), top.ext.max());
            let mu = cut_at(&self.breaks[0], lo.x, hi.x);
            let mv = cut_at(&self.breaks[1], lo.y, hi.y);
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
                    match self.push(
                        ext,
                        Some((top.ext, top.depth)),
                        region,
                        &mut heap,
                        budget,
                        stop,
                    ) {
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
    /// is proved past the allowance. `parent` is the cell it was cut from and the cuts that made that.
    fn push(
        &mut self,
        ext: Extent2d,
        parent: Option<(Extent2d, u32)>,
        region: &mut dyn Region,
        heap: &mut BinaryHeap<Cell>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SheetGap>, Short> {
        match self.cell(ext, parent, region, budget, stop)? {
            Outcome::Drop => {}
            Outcome::Settled(b) => self.settled = self.settled.max(b),
            Outcome::Open(upper, split) => heap.push(Cell {
                upper,
                ext,
                split,
                depth: parent.map_or(0, |(_, d)| d + 1),
            }),
            Outcome::Exceeds(g) => return Ok(Some(g)),
        }
        Ok(None)
    }

    fn cell(
        &mut self,
        ext: Extent2d,
        parent: Option<(Extent2d, u32)>,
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
        let depth = parent.map_or(0, |(_, d)| d + 1);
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
        let mid = lo + (hi - lo) / 2.0;
        let mid_u = mid.x;
        let mut cs = Vec::with_capacity(4);
        for &uv in &at {
            let mut enough = self.allowance;
            match parent {
                Some((p, _)) => {
                    if let Some((near, far)) = self.expected(uv, p) {
                        self.last_foot = Some(near);
                        enough = far;
                    }
                }
                None => self.walk_to(uv, budget, stop)?,
            }
            let c = self.corner(uv, enough, budget, stop)?;
            if c.upper > self.allowance
                && !c.tried
                && let Some(g) = self.witness(uv, mid_u, Some(mid), region, budget, stop)?
            {
                return Ok(Outcome::Exceeds(g));
            }
            cs.push(self.corners.get(&key(uv)).copied());
        }
        let [Some(c00), Some(c10), Some(c01), Some(c11)] = cs[..] else {
            return Err(Short::Defect("a corner of a cell was not kept"));
        };
        let b = self.bound(ext, &[c00, c10, c01, c11]);
        budget.charge(b.units).map_err(Short::Exhausted)?;
        if b.upper <= self.allowance {
            return Ok(Outcome::Settled(b.upper));
        }
        // Between nets a cell is cut one way at a time, so its corners may stay on the region's
        // boundary, where nothing is proved off: every third cut looks at its middle as well.
        if depth % 3 == 2
            && let Some((near, far)) = self.expected(mid, ext)
        {
            self.last_foot = Some(near);
            if self.corner(mid, far, budget, stop)?.upper > self.allowance
                && let Some(g) = self.witness(mid, mid_u, None, region, budget, stop)?
            {
                return Ok(Outcome::Exceeds(g));
            }
        }
        let split = if self.coaxial.is_some() {
            (false, true)
        } else if let Some(n) = &self.nets {
            // One direction at a time, the one `phi` misses more of, while that is what the bound
            // is of; else the one the worst block's difference varies more along; else both.
            let at = b.at.unwrap_or(mid);
            let (u, v) = n.bulge(ext, [c00, c10, c01, c11].map(|c| c.foot), at);
            let part = |x: f64, y: f64| 8.0 * x.max(y) >= b.upper;
            match b.cut {
                Some(cut) => cut,
                _ if part(u, v) => (u >= v, u < v),
                _ if part(b.term_u, b.term_v) => (b.term_u >= b.term_v, b.term_u < b.term_v),
                // The same all over the cell: no cut lowers it, and the cell is cut for the
                // region's sake, to leave it or to prove a point of it inside.
                _ => (true, true),
            }
        } else if b.term_u > 2.0 * b.term_v {
            (true, false)
        } else if b.term_v > 2.0 * b.term_u {
            (false, true)
        } else {
            (true, true)
        };
        Ok(Outcome::Open(b.upper, split))
    }

    /// Between nets, takes the last foot along to `uv` from where it was found, in [`STRIDES`]
    /// short Newtons: the first cell's corners are far apart, and one Newton from the last
    /// corner's foot would stop anywhere.
    fn walk_to(&mut self, uv: Point2, budget: &mut Budget, stop: &Stop) -> Result<(), Short> {
        let from = self.last_at.replace(uv);
        let (Some(n), Some(at), Some(mut foot)) = (&self.nets, from, self.last_foot) else {
            return Ok(());
        };
        for k in 1..STRIDES {
            let p = at + (uv - at) * (f64::from(k) / f64::from(STRIDES));
            let q = mid3(read(self.from, p));
            let near = self.allowance / 64.0;
            let found = nurbs_invert::foot_within(n.to, q, foot, near, budget, stop);
            if let Some((f, _)) = found.map_err(short)? {
                foot = f;
            }
        }
        self.last_foot = Some(foot);
        Ok(())
    }

    /// Between nets, where the foot of `uv` is expected, at `phi` of the cell it was cut from, and
    /// how far off a foot found from there may be to serve: the allowance, or as far as that cell's
    /// corners are where they are off by [`FAR`] allowances at most.
    fn expected(&self, uv: Point2, parent: Extent2d) -> Option<(Point2, f64)> {
        let n = self.nets.as_ref()?;
        let (lo, hi) = (parent.min(), parent.max());
        let at = |x: f64, y: f64| self.corners.get(&key(Point2::new(x, y)));
        let c = [
            at(lo.x, lo.y)?,
            at(hi.x, lo.y)?,
            at(lo.x, hi.y)?,
            at(hi.x, hi.y)?,
        ];
        let far = most(c.iter().map(|c| c.upper));
        let far = if far <= FAR * self.allowance {
            far.max(self.allowance)
        } else {
            self.allowance
        };
        let feet = n.walked(c.map(|c| c.foot));
        Some((n.home(Nets::phi(uv, parent, &feet)), far))
    }

    /// The corner at `uv`, evaluated once; a foot that Newton reaches from the last serves within
    /// `enough`.
    fn corner(
        &mut self,
        uv: Point2,
        enough: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Corner, Short> {
        if let Some(c) = self.corners.get(&key(uv)) {
            return Ok(*c);
        }
        budget.charge(1).map_err(Short::Exhausted)?;
        let p = read(self.from, uv);
        let whole = Ivl::whole();
        let c = match &self.to {
            To::Kind { kind, about } => {
                let l = loc(&p.map(Jet2::lift_ivl), about);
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
                // perf: any point of `t` serves as a foot, so the one Newton reaches from the
                // expected one is taken where it is within the allowance, or no farther than the
                // corners it is expected from, and Newton stops once it is a small part of the
                // allowance; the nearest is searched for past that alone (a witness searches for
                // its own). A search for each corner was 95% of the work between two nets, and
                // then again along an end where `from` runs past `to` by more than the allowance.
                let near = match (t, self.last_foot) {
                    (Surface::Nurbs(n), Some(start)) => {
                        nurbs_invert::foot_within(n, q, start, self.allowance / 64.0, budget, stop)
                            .map_err(short)?
                            .filter(|&(_, d)| d <= enough)
                    }
                    _ => None,
                };
                let foot = if let Some((uv, _)) = near {
                    uv
                } else {
                    let inv = t.invert(q, self.last_foot, None, budget, stop);
                    inv.map_err(short)?.foot().at
                };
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
    ///
    /// A corner on the region's boundary is not inside it, however far off. Moved by `x` along
    /// `from` its distance falls by `x` at most, so it is then looked at a little toward `into`,
    /// a point of the cell: by half of what it is past the allowance.
    fn witness(
        &mut self,
        uv: Point2,
        mid_u: f64,
        into: Option<Point2>,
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
            let near = match into {
                Some(into) if self.coaxial.is_none() => self.toward(uv, &c, into),
                _ => None,
            };
            let Some(near) = near.filter(|&p| region.point(p) == CellPlace::Inside) else {
                return Ok(None);
            };
            self.last_foot = Some(c.foot);
            if self.corner(near, c.upper, budget, stop)?.upper <= self.allowance {
                return Ok(None);
            }
            return self.witness(near, mid_u, None, region, budget, stop);
        }
        let lower = match &self.to {
            To::Kind { kind, about } => {
                let l = loc(&c.p.map(Jet2::lift_ivl), about);
                bracket_of(&kind.dist(&l)).lower
            }
            To::Feet(t) => match t {
                Surface::Nurbs(n) => {
                    let held = *self.to_box.get_or_insert_with(|| net_box(n));
                    net_lower((n, held), c.p, c.foot, budget, stop)?
                }
                Surface::Procedural(q) => match through_net(q) {
                    Ok((n, net)) => {
                        let held = *self.to_box.get_or_insert_with(|| net_box(n));
                        round_down(net_lower((n, held), c.p, c.foot, budget, stop)? - net)
                    }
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
            mid3(read(self.from, at))
        } else {
            mid3(c.p)
        };
        Ok(Some(SheetGap::Exceeds {
            uv: at,
            point,
            lower,
        }))
    }

    /// The point from the corner `c` at `uv` toward `into`, half as far along `from` as `c` is past
    /// the allowance.
    fn toward(&self, uv: Point2, c: &Corner, into: Point2) -> Option<Point2> {
        let all = (mid3(read(self.from, into)) - mid3(c.p)).length();
        let part = 0.5 * (c.upper - self.allowance) / all;
        let near = uv + (into - uv) * part.min(1.0);
        (part > 0.0 && near != uv).then_some(near)
    }

    /// An upper bound on the distance over the cell `ext` with these corners (`[u0 v0, u1
    /// v0, u0 v1, u1 v1]`), and each direction's curvature term. Coaxial, the bound along
    /// `v` at the cell's least `u`, plus the pad.
    fn bound(&mut self, ext: Extent2d, c: &[Corner; 4]) -> Bound {
        let (lo, hi) = (ext.min(), ext.max());
        let (u, v) = match self.coaxial {
            Some(_) => (Ivl::from(lo.x), Ivl::new(lo.y, hi.y)),
            None => (Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)),
        };
        let h = (round_up(u.hi - u.lo), round_up(hi.y - lo.y));
        // The jets are of the cell's inside and its limits; a corner read across a cut is within the
        // step there of the limit, and so is every point read across it.
        let step = self.step((u, v));
        let stepped = c.map(|c| c.within(step));
        let c = if step > 0.0 { &stepped } else { c };
        let mut b = match &self.to {
            To::Kind { kind, about } => self.kind_bound(*kind, about, (u, v), h, c),
            &To::Feet(t) => self.feet_bound(t, (u, v), h, c),
        };
        if let Some(pad) = self.coaxial {
            b.upper = round_up(b.upper + pad);
        }
        if step > 0.0 {
            b.upper = round_up(b.upper + step);
        }
        if b.upper.is_nan() {
            b.upper = f64::INFINITY;
        }
        b
    }

    /// How far the points of `from` read at the cell's high sides may be from the limits there of the
    /// points inside: the gap between a net's two end rows where the cell comes to the end of a
    /// period ([`wraps`]), both directions' at a corner; infinite where it has no bound. Zero
    /// between nets composed, where the row has a block of its own ([`difference`]).
    fn step(&self, (u, v): (Ivl, Ivl)) -> f64 {
        let Surface::Nurbs(n) = self.from else {
            return 0.0;
        };
        if self.nets.is_some() {
            return 0.0;
        }
        let one = |axis: ParamAxis, t: Ivl| {
            if wraps(n, axis, t) {
                n.cut_gap(axis).unwrap_or(f64::INFINITY)
            } else {
                0.0
            }
        };
        let (a, b) = (one(ParamAxis::U, u), one(ParamAxis::V, v));
        if a == 0.0 || b == 0.0 {
            a.max(b)
        } else {
            round_up(a + b)
        }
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
        about: &About,
        (u, v): (Ivl, Ivl),
        h: (f64, f64),
        c: &[Corner; 4],
    ) -> Bound {
        let Some((ju, jv)) = self.sheet_jets((u, v)) else {
            return Bound {
                upper: self.kind_direct(kind, about, (u, v)),
                ..Bound::NONE
            };
        };
        let dv = kind.dist(&loc(&jv, about));
        let du = ju.map(|j| kind.dist(&loc(&j, about)));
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
                best = Bound::of((upper, tu, tv));
            }
        }
        best
    }

    /// The kind's distance over `from`'s box of the cell, where its jets are not had.
    fn kind_direct(&self, kind: Kind, about: &About, (u, v): (Ivl, Ivl)) -> f64 {
        let Some(b) = box_of(self.from, u, v) else {
            return f64::INFINITY;
        };
        bracket_of(&kind.dist(&loc(&b.map(Jet2::lift_ivl), about))).upper
    }

    /// The bound over a cell between two nets: the largest of its blocks'.
    fn nets_bound(&mut self, t: &Surface, uv: (Ivl, Ivl), c: &[Corner; 4]) -> Bound {
        let Some(n) = &mut self.nets else {
            return Bound::NONE;
        };
        let feet = n.walked(c.map(|k| k.foot));
        let blocks = match differences(n.from, n.to, uv, &feet, &n.walk, &mut n.patches) {
            Ok(b) => b,
            Err(cut) => {
                return Bound {
                    cut: Some(cut.by),
                    units: cut.units,
                    ..Bound::NONE
                };
            }
        };
        let units = blocks.iter().map(|b| b.units).sum();
        let mut worst = Bound::ZERO;
        for Block { on, feet, mid, .. } in blocks {
            // no chord terms: the sides are not read
            let b = self.parts_bound(t, (0.0, 0.0), &[Part::Net(on)], feet, None);
            if b.upper > worst.upper || b.upper.is_nan() {
                worst = Bound { at: Some(mid), ..b };
            }
        }
        Bound { units, ..worst }
    }

    fn feet_bound(
        &mut self,
        t: &Surface,
        (u, v): (Ivl, Ivl),
        h: (f64, f64),
        c: &[Corner; 4],
    ) -> Bound {
        if self.nets.is_some() {
            return self.nets_bound(t, (u, v), c);
        }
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
        let [fu, fv] = feet_box(&f);
        let slope = |a: f64, b: f64, w: Ivl| (Ivl::from(b) - Ivl::from(a)) / w;
        let zero = Ivl::from(0.0);
        let direct = || match (box_of(self.from, u, v), box_of(t, fu, fv)) {
            (Some(a), Some(b)) => norm(sub3(a, b)).mag(),
            _ => f64::INFINITY,
        };
        let Some((along_u, sv)) = self.sheet_jets((u, v)) else {
            return Bound {
                upper: direct(),
                ..Bound::NONE
            };
        };
        // The map along `v` (`u` held), the slopes of the two columns hulled, and along `u`
        // (`v` held), unless coaxial.
        let hv_i = Ivl::from(v.hi) - Ivl::from(v.lo);
        let dv_x = slope(f[0].x, f[2].x, hv_i).hull(slope(f[1].x, f[3].x, hv_i));
        let dv_y = slope(f[0].y, f[2].y, hv_i).hull(slope(f[1].y, f[3].y, hv_i));
        let map_v = [Jet2::new(fu, dv_x, zero), Jet2::new(fv, dv_y, zero)];
        let map_u = along_u.map(|su| {
            let hu_i = Ivl::from(u.hi) - Ivl::from(u.lo);
            let du_x = slope(f[0].x, f[1].x, hu_i).hull(slope(f[2].x, f[3].x, hu_i));
            let du_y = slope(f[0].y, f[1].y, hu_i).hull(slope(f[2].y, f[3].y, hu_i));
            (su, [Jet2::new(fu, du_x, zero), Jet2::new(fv, du_y, zero)])
        });
        let tv = jets_over(t, map_v[0], map_v[1]);
        let du = map_u.map(|(su, [x, y])| jets_over(t, x, y).map(|tu| minus(su, tu)));
        let whole = match (tv, du) {
            (Some(tv), None) => Some((None, minus(sv, tv))),
            (Some(tv), Some(Some(du))) => Some((Some(du), minus(sv, tv))),
            _ => None,
        };
        // The corners' residuals are read at the feet as moved: a foot moved across a seam may
        // not be the same point of `t`.
        let parts = match (whole, t) {
            (Some((du, dv)), _) => Some(vec![Part::Jets(Box::new(Jets {
                du,
                dv,
                ends: {
                    let ([a, b, c, d], [p, q, r, s]) = (c, f);
                    [(a, p), (b, q), (c, r), (d, s)].map(|(c, f)| sub3(c.p, point_at(t, f)))
                },
            }))]),
            (None, Surface::Nurbs(n)) => pieces(n, (map_u, (sv, map_v)), (c, &f)),
            (None, _) => None,
        };
        let Some(parts) = parts else {
            return Bound {
                upper: direct(),
                ..Bound::NONE
            };
        };
        let across = if whole.is_none() {
            Some(direct())
        } else {
            None
        };
        self.parts_bound(t, h, &parts, feet_box(&f), across)
    }

    /// The bound over a cell from the difference on each of its `parts`: the largest, or `direct`
    /// where that is less, or the feet's slide's.
    fn parts_bound(
        &self,
        t: &Surface,
        h: (f64, f64),
        parts: &[Part],
        feet: [Ivl; 2],
        direct: Option<f64>,
    ) -> Bound {
        let mut b = parts.iter().fold(Bound::ZERO, |b, p| b.max(p.whole(h)));
        if let Some(d) = direct {
            b.upper = b.upper.min(d);
        }
        // perf: a cell the plain bound settles needs no closer one.
        if b.upper > self.allowance
            && let Some(slid) = slid_bound(t, h, parts, feet, b.upper)
            && slid.upper < b.upper
        {
            return slid;
        }
        b
    }
}

/// `from`'s jets along one direction of a cell and the map of the feet along it.
type Along = ([Jet2; 3], [Jet2; 2]);

/// The difference `D = S - P(phi)` over a cell, `P` one smooth piece of `to` (all of it where
/// the cell's feet cross no line it is only C0 across).
enum Part {
    /// Read from the two surfaces' own jets.
    Jets(Box<Jets>),
    /// One polynomial, of two nets ([`difference`]).
    Net(Difference),
}

/// The difference's jets over a cell.
struct Jets {
    /// Along `u`; `None` coaxial.
    du: Option<[Jet2; 3]>,
    /// Along `v`.
    dv: [Jet2; 3],
    /// Its values at the cell's corners.
    ends: [[Ivl; 3]; 4],
}

impl Part {
    /// The bound on `|w . D|` over the cell of sides `h`, and its curvature terms.
    fn along(&self, h: (f64, f64), w: [f64; 3]) -> Bound {
        let dot = |d: [Ivl; 3]| {
            let [x, y, z] = w.map(Ivl::from);
            (d[0] * x + d[1] * y + d[2] * z).mag()
        };
        match self {
            Self::Net(d) => Bound::of(d.most(|d, off| {
                let ([x, y, z], [a, b, c]) = (d, w);
                let each = [x * a, y * b, z * c];
                let size = each[0].abs() + each[1].abs() + each[2].abs();
                let wide = (a.abs() + b.abs() + c.abs()) * off;
                let sum = (each[0] + each[1] + each[2]).abs();
                // at most eight roundings, of numbers no larger than `size` and `wide`
                round_up(round_up(sum + wide) + 8.0 * f64::EPSILON * (size + wide))
            })),
            Self::Jets(j) => {
                let Jets { du, dv, ends } = &**j;
                let e = most(ends.iter().map(|&d| dot(d)));
                let d2 = |j: [Jet2; 3]| dot(j.map(|j| j.d2));
                let (term_u, term_v) = terms(h, du.map_or(0.0, d2), d2(*dv));
                let upper = round_up(e + round_up(term_u + term_v)).min(dot(dv.map(|j| j.f)));
                Bound::of((upper, term_u, term_v))
            }
        }
    }

    /// The bound on `|D|` over the cell of sides `h`, and its terms.
    fn whole(&self, h: (f64, f64)) -> Bound {
        match self {
            Self::Net(d) => Bound::of(d.most(longest)),
            Self::Jets(j) => chord(h, j.du, j.dv, &j.ends),
        }
    }
}

/// The length of the longest vector whose coordinates are each within `off` of `d`'s.
fn longest(d: [f64; 3], off: f64) -> f64 {
    let [x, y, z] = d.map(|x| round_up(x.abs() + off));
    let sum = round_up(round_up(x * x) + round_up(y * y));
    round_up(round_up(sum + round_up(z * z)).sqrt())
}

/// The box of the feet.
fn feet_box(f: &[Point2; 4]) -> [Ivl; 2] {
    let of = |x: [f64; 4]| {
        let [a, b, c, d] = x;
        Ivl::new(a.min(b).min(c.min(d)), a.max(b).max(c.max(d)))
    };
    [of(f.map(|p| p.x)), of(f.map(|p| p.y))]
}

/// The largest of `xs`, infinite where one is not a number.
fn most(xs: impl Iterator<Item = f64>) -> f64 {
    xs.fold(
        0.0,
        |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b) },
    )
}

/// The bound on `|D|` over a cell of sides `h`: the chord bounds of `D` and of `|D|^2`, and the
/// direct enclosure (module docs).
fn chord(h: (f64, f64), du: Option<[Jet2; 3]>, dv: [Jet2; 3], ends: &[[Ivl; 3]; 4]) -> Bound {
    let e = most(ends.iter().map(|&d| norm(d).mag()));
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
    Bound::of((upper, tu_d, tv_d))
}

/// The difference over a cell whose feet's box crosses a knot line of `n` across which `n` is
/// not proved C1, piece by piece, as the curve gaps take it ([`super::nurbs`], "Piece by
/// piece"): at each point of the cell `T(phi)` is one of the polynomial pieces `P` the box
/// meets, so whatever bounds every `S - P(phi)` bounds `S - T(phi)`, and each of those is smooth
/// over the cell, `P` continued past its span. `None` where a piece is not enclosed.
fn pieces(
    n: &NurbsSurface<3>,
    (along_u, (sv, [vx, vy])): (Option<Along>, Along),
    (corners, feet): (&[Corner; 4], &[Point2; 4]),
) -> Option<Vec<Part>> {
    let (us, _) = homed(n, ParamAxis::U, vx.f)?;
    let (vs, _) = homed(n, ParamAxis::V, vy.f)?;
    let mut out = Vec::with_capacity(us.len() * vs.len());
    for &(ou, _, span_u) in &us {
        for &(ov, _, span_v) in &vs {
            let spans = [span_u, span_v];
            let mut ends = [[Ivl::whole(); 3]; 4];
            for ((d, k), at) in ends.iter_mut().zip(corners).zip(feet) {
                let at = [Ivl::from(at.x).sub_ulp(ou), Ivl::from(at.y).sub_ulp(ov)];
                let s = n
                    .partials_over_piece::<0>(spans, at, scx_nurbs_surface::About::Middle)
                    .ok()?
                    .point();
                *d = sub3(k.p, s);
            }
            let (x, y) = (shifted(vx, ou), shifted(vy, ov));
            let s = n
                .partials_over_piece::<2>(spans, [x.f, y.f], scx_nurbs_surface::About::Middle)
                .ok()?;
            let dv = minus(sv, chain(&s, x, y)?);
            let du = match along_u {
                None => None,
                Some((f, [x, y])) => Some(minus(f, chain(&s, shifted(x, ou), shifted(y, ov))?)),
            };
            out.push(Part::Jets(Box::new(Jets { du, dv, ends })));
        }
    }
    Some(out)
}

/// The bound over a cell from the feet straight across from its points (module docs, "The
/// slide"), `feet` the box of `phi` and `far` a bound on `|D|`. `None` where `t`'s first partials
/// are not enclosed or do not span a plane, or no such feet are proved.
fn slid_bound(
    t: &Surface,
    h: (f64, f64),
    parts: &[Part],
    feet: [Ivl; 2],
    far: f64,
) -> Option<Bound> {
    let mid = |d: [Ivl; 3]| Vec3::new(d[0].mid(), d[1].mid(), d[2].mid());
    let near = firsts(t, feet)?;
    let [tu, tv] = near.map(mid);
    let n = tu.cross(tv);
    let nn = n.length_squared();
    if !(nn.is_finite() && nn > 0.0) {
        return None;
    }
    // `D = tu (a . D) + tv (b . D) + m (m . D)`, up to the rounding of these.
    let (a, b, m) = (tv.cross(n) / nn, n.cross(tu) / nn, n / nn.sqrt());
    let sup = |w: Vec3| {
        let w = [w.x, w.y, w.z];
        parts.iter().fold(Bound::ZERO, |s, p| s.max(p.along(h, w)))
    };
    let (off, du, dv) = (sup(m), sup(a), sup(b));
    let lengths = [tu.length(), tv.length()];
    let aims = [du.upper, dv.upper];
    if !aims.iter().all(|x| x.is_finite()) {
        return None;
    }
    let iv = |w: Vec3| [Ivl::from(w.x), Ivl::from(w.y), Ivl::from(w.z)];
    let dot = |x: [Ivl; 3], y: [Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let (tu, tv, a, b, m) = (iv(tu), iv(tv), iv(a), iv(b), iv(m));
    // `|I - (a, b) . M|`, `M` in the hull of the partials `slopes`.
    let turned = |[mu, mv]: [[Ivl; 3]; 2]| {
        let one = Ivl::from(1.0);
        [
            [(one - dot(a, mu)).mag(), dot(a, mv).mag()],
            [dot(b, mu).mag(), (one - dot(b, mv)).mag()],
        ]
    };
    // The box the feet are looked for in, a quarter larger than the least `r = |(a, b) . D| + |I -
    // (a, b) . M| r` with `M` over the box of `phi` alone, kept in the domain; where that has no
    // `r`, a larger box has none. A slide one way alone has room the other way too, a thousandth of
    // its length: a box with none is lost to the rounding of `M` (row `PF9336`).
    let sides = sides(t, feet)?;
    let [[k00, k01], [k10, k11]] = turned(near);
    let det = (1.0 - k00) * (1.0 - k11) - k01 * k10;
    if !(k00 < 1.0 && k11 < 1.0 && det > 0.0) {
        return None;
    }
    let room = [
        aims[0].max(aims[1] * lengths[1] / lengths[0] / 1024.0),
        aims[1].max(aims[0] * lengths[0] / lengths[1] / 1024.0),
    ];
    let reach = [
        1.25 * ((1.0 - k11) * room[0] + k01 * room[1]) / det,
        1.25 * (k10 * room[0] + (1.0 - k00) * room[1]) / det,
    ];
    let to = both(both(feet, reach), sides).map(|((f, r), side)| {
        let x = f + Ivl::new(-r, r);
        match side {
            Some((lo, hi)) => Ivl::new(x.lo.max(lo).min(f.lo), x.hi.min(hi).max(f.hi)),
            None => x,
        }
    });
    let slopes = firsts(t, to)?;
    let k = turned(slopes);
    // Where the map takes the box of half-sides `r`.
    let taken = |r: [f64; 2]| {
        both(aims, k)
            .map(|(aim, [x, y])| round_up(aim + round_up(round_up(x * r[0]) + round_up(y * r[1]))))
    };
    let slides = taken(reach);
    if !both(slides, reach).iter().all(|(s, r)| s <= r) {
        return None;
    }
    // The box it is taken into is taken into itself as well, and so on.
    let slides = taken(taken(slides));
    // How far short of its aim a foot stops at a side.
    let short = both(both(feet, slides), sides).map(|((f, s), side)| {
        side.map_or(0.0, |(lo, hi)| {
            let x = f + Ivl::new(-s, s);
            round_up(x.hi - hi).max(round_up(lo - x.lo)).max(0.0)
        })
    });
    // What the three parts of `D` leave of it: the rounding of the three pairs of vectors.
    let mut left = 0.0_f64;
    for (i, ((tu, tv), mi)) in tu.into_iter().zip(tv).zip(m).enumerate() {
        for (j, ((a, b), mj)) in a.into_iter().zip(b).zip(m).enumerate() {
            let one = Ivl::from(if i == j { 1.0 } else { 0.0 });
            left = round_up(left + (one - tu * a - tv * b - mi * mj).mag());
        }
    }
    let sum = |x: [f64; 2]| round_up(round_up(x[0] * slides[0]) + round_up(x[1] * slides[1]));
    let lift = [dot(m, slopes[0]).mag(), dot(m, slopes[1]).mag()];
    let pace = [norm(tu).mag(), norm(tv).mag()];
    let stop = round_up(round_up(pace[0] * short[0]) + round_up(pace[1] * short[1]));
    let far = round_up(far + sum([norm(slopes[0]).mag(), norm(slopes[1]).mag()]));
    let upper = round_up(round_up(off.upper + sum(lift)) + round_up(stop + round_up(left * far)));
    if upper.is_nan() {
        return None;
    }
    // Each direction's share: of the part across, and of each slide by what a unit of it costs.
    let cost = both(both(lift, pace), short)
        .map(|((lift, pace), short)| lift + if short > 0.0 { pace } else { 0.0 });
    Some(Bound::of((
        upper,
        off.term_u + cost[0] * du.term_u + cost[1] * dv.term_u,
        off.term_v + cost[0] * du.term_v + cost[1] * dv.term_v,
    )))
}

/// The ends in each direction of the rectangle about `feet` a foot may slide in: `t` is continuous
/// over it. A net's is its knots' in a periodic direction too, taken along by the whole periods
/// the feet are off by: a period may be stated of a net whose two end rows stand apart
/// ([`NurbsSurface::with_stated_period`]), so nothing slides across them. A formula's periodic
/// direction is an angle, continuous all round, and has none. `None` where the feet are on both
/// sides of a net's end.
fn sides(t: &Surface, feet: [Ivl; 2]) -> Option<[Option<(f64, f64)>; 2]> {
    let Surface::Nurbs(n) = t else {
        let dom = t.domain();
        return Some([dom.u, dom.v].map(|d| match d {
            ParamDomain::Bounded(e) => Some((e.min(), e.max())),
            _ => None,
        }));
    };
    let one = |axis: ParamAxis, f: Ivl| {
        let (a, b) = n.knot_vector(axis).ends();
        let inside = a <= f.lo && f.hi <= b;
        let Some(p) = n.period(axis).filter(|_| !inside) else {
            return Some((a, b));
        };
        let o = Ivl::from(((f.mid() - a) / p).floor()) * Ivl::from(p);
        let (lo, hi) = ((Ivl::from(a) + o).hi, (Ivl::from(b) + o).lo);
        (lo <= f.lo && f.hi <= hi).then_some((lo, hi))
    };
    let [u, v] = feet;
    Some([Some(one(ParamAxis::U, u)?), Some(one(ParamAxis::V, v)?)])
}

/// The two directions' of each, together.
fn both<A, B>([a0, a1]: [A; 2], [b0, b1]: [B; 2]) -> [(A, B); 2] {
    [(a0, b0), (a1, b1)]
}

/// `t`'s first partials over the box `uv`, enclosed on either side of every line it crosses, so
/// `T(q) - T(p)` is `(q - p)` times a mean of them for any `p`, `q` in the box.
fn firsts(t: &Surface, uv: [Ivl; 2]) -> Option<[[Ivl; 3]; 2]> {
    if let Surface::Nurbs(n) = t {
        let (p, _) = partials::<1>(n, uv)?;
        return Some([p.get(1, 0)?, p.get(0, 1)?]);
    }
    let along_u = jets_over(t, Jet2::variable(uv[0]), Jet2::lift_ivl(uv[1]))?;
    let along_v = jets_over(t, Jet2::lift_ivl(uv[0]), Jet2::variable(uv[1]))?;
    Some([along_u.map(|j| j.d1), along_v.map(|j| j.d1)])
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
    let (_, vs) = first_cuts(&first_breaks(from, cell), cell);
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

/// A point's coordinates about a kind's origin and `z`, with their squares, as the kinds'
/// distances read them.
fn loc(p: &[Jet2; 3], about: &About) -> Loc {
    let o = [about.o.x, about.o.y, about.o.z].map(|c| Jet2::lift_ivl(Ivl::from(c)));
    about.loc([p[0] - o[0], p[1] - o[1], p[2] - o[2]])
}

/// The certified nearest distance of `p` from the NURBS surface `n` enclosed below, padded
/// as [`super::nurbs`]'s point brackets are: the search's gap, the query's distance from the
/// enclosed point, and the rounding of the search's own point.
fn net_lower(
    (n, (lo, hi)): (&NurbsSurface<3>, ([f64; 3], [f64; 3])),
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

/// The low and high corners of the box of the net's points; inside out for none.
pub(super) fn net_box(n: &NurbsSurface<3>) -> ([f64; 3], [f64; 3]) {
    Extent3d::hull(n.points().points().iter().map(|&p| Point3::from(p)))
        .map_or(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |b| {
            (b.min().to_array(), b.max().to_array())
        })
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

/// The point of `from` that `uv` is, enclosed as [`Surface::point`] reads it: at the end of a net's
/// period the first row's, not the limit [`point_at`] gives there.
fn read(from: &Surface, uv: Point2) -> [Ivl; 3] {
    let uv = match from {
        Surface::Nurbs(n) => Point2::new(
            read_at(n, ParamAxis::U, uv.x),
            read_at(n, ParamAxis::V, uv.y),
        ),
        _ => uv,
    };
    point_at(from, uv)
}

/// `from`'s knots (a NURBS surface) or arc breaks and knots (a formula) strictly inside `cell`,
/// in each direction, in order.
fn first_breaks(from: &Surface, cell: Extent2d) -> [Vec<f64>; 2] {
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
        k
    };
    [inner(lo.x, hi.x, 0), inner(lo.y, hi.y, 1)]
}

/// The first cuts of `cell` in each direction: its ends and `breaks`, thinned evenly past
/// [`MAX_FIRST`] (a cell left with a break inside is cut there first, [`cut_at`]).
fn first_cuts([us, vs]: &[Vec<f64>; 2], cell: Extent2d) -> (Vec<f64>, Vec<f64>) {
    let (lo, hi) = (cell.min(), cell.max());
    let cuts = |a: f64, b: f64, breaks: &[f64]| -> Vec<f64> {
        let step = (breaks.len() + 1).div_ceil(MAX_FIRST);
        let mut out = vec![a];
        out.extend(breaks.iter().skip(step - 1).step_by(step));
        out.push(b);
        out
    };
    (cuts(lo.x, hi.x, us), cuts(lo.y, hi.y, vs))
}

/// Where a cell's side `[a, b]` is cut in two: at the break inside it nearest its middle, so
/// that its parts come to lie on one piece of `from` each (halving alone never meets a knot, and
/// a cell across one has no second partials), else at its middle.
fn cut_at(breaks: &[f64], a: f64, b: f64) -> f64 {
    let mid = a + (b - a) / 2.0;
    let first = breaks.partition_point(|&k| k <= a);
    let last = breaks.partition_point(|&k| k < b);
    breaks
        .get(first..last)
        .unwrap_or(&[])
        .iter()
        .copied()
        .min_by(|x, y| (x - mid).abs().total_cmp(&(y - mid).abs()))
        .unwrap_or(mid)
}
