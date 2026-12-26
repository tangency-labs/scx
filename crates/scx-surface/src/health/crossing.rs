// Written for solidcorex. Apache-2.0.
//! Whether a wrapped surface's net crosses itself (row `PT35`): the pin's
//! `SmOffsetSurface::AssertValid` test 2, "self-intersecting surface interior", which runs
//! the general intersector on the offset against itself and fails where it leaves a curve.
//!
//! Here the net is cut into a quadtree of boxes of its domain, and pairs of boxes are
//! cleared three ways:
//!
//! - **Apart.** Their enclosed images are farther apart than the net's `reach` (the net's
//!   bound from its definition, twice, so the definition's own pieces are apart too).
//! - **One to one.** The net is one to one over a convex block holding both (the two boxes'
//!   hull; across a closed side's seam, the hull the short way round). With `J` the
//!   partials `[Su Sv]` enclosed over the block and `A` the left inverse of `J` at its
//!   middle, `S(p) = S(q)` gives `A (S(p) - S(q)) = M (p - q)` for a matrix `M` in the
//!   enclosure of `A J` (the mean value along the segment, entry by entry). Where
//!   `|I - M| < 1` for every such `M`, `M` is invertible and `p = q`.
//!
//! - **Meeting at a pole.** The block reaches a side that is one point, or lies in the last span
//!   before it, and is proved to meet itself nowhere but there ([`Beside`], row `PF9135`): all of
//!   that side is one point, so no block that reaches it is one to one.
//!
//! A pair cleared in none of these ways is split, the larger box first, down to [`MAX_DEPTH`]; there
//! a Gauss-Newton search from the two boxes' middles looks for `S(p) = S(q)` with `p` and
//! `q` at least a box apart, and a point found is the flaw, but for one proved to be a pole
//! ([`Beside::is_at`]). The first pass is the root
//! against itself: a net one to one over its whole domain costs one enclosure.
//!
//! The verdict is the pin's kind of answer: a crossing found by a converged search. No crossing
//! found is no proof that there is none: a pair left at the floor (or past [`MAX_PAIRS`]) may
//! cross, a net one to one says nothing of its definition's own pieces, and a side closed
//! within the tolerance may step back by as much.
//!
//! [`beside_sides`] answers for a finding, so it takes none of that. It walks the same pairs
//! and clears them by the definition: apart by the net's bound, or one to one by the
//! definition's own partials over one box of the domain, in which it is continuous, never
//! across two ends. Pairs across the ends go to the gap between the sides ([`Seam`]). What is
//! left at the floor, a box against itself too, leaves the finding.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::Flaw;
use super::pole::Beside;
use super::seam::Seam;
use crate::procedural::{Offset, OffsetProof};
use scx_nurbs_surface::closure::{Tol, closes};

/// The deepest split of the domain each way (`2^MAX_DEPTH` boxes a side).
const MAX_DEPTH: u8 = 6;

/// The most box pairs examined; past it the search stops with no flaw found.
const MAX_PAIRS: usize = 4096;

/// The Gauss-Newton steps of the crossing search.
const STEPS: usize = 24;

/// A box of the domain: `2^depth` boxes a side, this one at `(i, j)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Cell {
    depth: u8,
    i: u32,
    j: u32,
}

impl Cell {
    const ROOT: Self = Self {
        depth: 0,
        i: 0,
        j: 0,
    };

    fn children(self) -> [Self; 4] {
        let (depth, i, j) = (self.depth + 1, 2 * self.i, 2 * self.j);
        [(0, 0), (1, 0), (0, 1), (1, 1)].map(|(di, dj)| Self {
            depth,
            i: i + di,
            j: j + dj,
        })
    }

    /// Its index ranges along U and V at depth `depth` (not above its own).
    fn ranges(self, depth: u8) -> [(u64, u64); 2] {
        let s = depth - self.depth;
        [self.i, self.j].map(|k| (u64::from(k) << s, (u64::from(k) + 1) << s))
    }
}

/// One direction of the net's domain.
#[derive(Clone, Copy, Debug)]
struct Dir {
    lo: f64,
    hi: f64,
    closed: bool,
}

impl Dir {
    /// The parameter at fraction `k / 2^depth`.
    #[allow(clippy::cast_precision_loss)]
    fn at(self, k: u64, depth: u8) -> f64 {
        let n = 1_u64 << depth;
        if k == 0 {
            self.lo
        } else if k >= n {
            self.hi
        } else {
            self.lo + (self.hi - self.lo) * (k as f64 / n as f64)
        }
    }

    fn ivl(self, (k0, k1): (u64, u64), depth: u8) -> Ivl {
        Ivl::new(self.at(k0, depth), self.at(k1, depth))
    }

    /// The parameter intervals of the hull of the index ranges `a` and `b` at `depth`: one
    /// interval, or two either side of the seam where the direction is closed and the way
    /// round it is shorter.
    fn spans(self, a: (u64, u64), b: (u64, u64), depth: u8) -> Vec<Ivl> {
        let n = 1_u64 << depth;
        let (first, second) = if a.0 <= b.0 { (a, b) } else { (b, a) };
        let (lo, hi) = (first.0, first.1.max(second.1));
        if self.closed && first.0 == 0 && second.1 == n && first.1 < second.0 {
            // the gap through the middle against the gap across the seam
            let direct = hi - lo;
            let round = first.1 + (n - second.0);
            if round < direct {
                return vec![
                    self.ivl((second.0, n), depth),
                    self.ivl((0, first.1), depth),
                ];
            }
        }
        vec![self.ivl((lo, hi), depth)]
    }

    /// A floor box's width: two points nearer each other are no crossing found.
    #[allow(clippy::cast_precision_loss)]
    fn floor(self) -> f64 {
        1.0 / (1_u64 << MAX_DEPTH) as f64 * (self.hi - self.lo)
    }

    /// From `p` to `q`, the short way round a closed direction: one interval, or two either side of the
    /// seam.
    fn between(self, p: f64, q: f64) -> Vec<Ivl> {
        let (a, b) = (p.min(q), p.max(q));
        if self.closed && 2.0 * (b - a) > self.hi - self.lo {
            vec![Ivl::new(b, self.hi), Ivl::new(self.lo, a)]
        } else {
            vec![Ivl::new(a, b)]
        }
    }

    /// The distance between `p` and `q`, the short way round a closed direction.
    fn separation(self, p: f64, q: f64) -> f64 {
        let d = (p - q).abs();
        if self.closed {
            d.min(self.hi - self.lo - d)
        } else {
            d
        }
    }
}

/// The net under test and its domain.
struct Net<'s> {
    s: &'s NurbsSurface<3>,
    u: Dir,
    v: Dir,
}

/// The enclosures of a point and its partials `Su` and `Sv`.
type Enclosed = [[Ivl; 3]; 3];

impl Net<'_> {
    /// The image and partials over `parts`, enclosed (their hull).
    fn jet(&self, parts: &[[Ivl; 2]]) -> Option<Enclosed> {
        let mut out: Option<Enclosed> = None;
        for &uv in parts {
            let j = self.s.partials_over::<1>(uv, 0, About::Middle).ok()?;
            let e = [j.point(), j.get(1, 0)?, j.get(0, 1)?];
            if !e.iter().flatten().all(|x| x.is_finite()) {
                return None;
            }
            match &mut out {
                None => out = Some(e),
                Some(h) => {
                    for (hr, er) in h.iter_mut().zip(e) {
                        for (x, y) in hr.iter_mut().zip(er) {
                            *x = x.hull(y);
                        }
                    }
                }
            }
        }
        out
    }

    fn cell_box(&self, c: Cell) -> [Ivl; 2] {
        let [ru, rv] = c.ranges(c.depth);
        [self.u.ivl(ru, c.depth), self.v.ivl(rv, c.depth)]
    }

    /// Whether the net is one to one over the block of `parts` (module docs).
    fn one_to_one(&self, parts: &[[Ivl; 2]]) -> bool {
        self.jet(parts)
            .is_some_and(|[_, su, sv]| invertible(su, sv))
    }

    /// The hull of `a` and `b`: one box, or one either side of a seam the shorter way crosses.
    fn block(&self, a: Cell, b: Cell) -> Vec<[Ivl; 2]> {
        let depth = a.depth.max(b.depth);
        let ([au, av], [bu, bv]) = (a.ranges(depth), b.ranges(depth));
        let (us, vs) = (self.u.spans(au, bu, depth), self.v.spans(av, bv, depth));
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| [u, v]))
            .collect()
    }

    /// Whether the images of `a` and `b` are farther apart than `reach` in some coordinate.
    fn apart(&self, a: Cell, b: Cell, reach: f64) -> bool {
        let (Some([pa, ..]), Some([pb, ..])) =
            (self.jet(&[self.cell_box(a)]), self.jet(&[self.cell_box(b)]))
        else {
            return false;
        };
        pa.iter()
            .zip(&pb)
            .any(|(&x, &y)| (x - y).lo > reach || (y - x).lo > reach)
    }

    /// The image and partials at `uv`.
    fn eval(&self, [u, v]: [f64; 2]) -> Option<[Vec3; 3]> {
        let side = |t: f64, d: Dir| {
            if t >= d.hi {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let j = self
            .s
            .jet::<1>([u, v], [side(u, self.u), side(v, self.v)])
            .ok()?;
        Some([
            Vec3::from_array(j.point()),
            Vec3::from_array(j.get(1, 0)?),
            Vec3::from_array(j.get(0, 1)?),
        ])
    }

    /// A crossing `S(p) = S(q)` near the middles of `a` and `b` with `p` and `q` at least a
    /// floor box apart, by Gauss-Newton (minimum-norm steps on three equations in four
    /// unknowns).
    fn crossing(&self, a: Cell, b: Cell, tol: f64) -> Option<[[f64; 2]; 2]> {
        let middle = |c: Cell| self.cell_box(c).map(Ivl::mid);
        let clamp =
            |[u, v]: [f64; 2]| [u.clamp(self.u.lo, self.u.hi), v.clamp(self.v.lo, self.v.hi)];
        let (mut p, mut q) = (middle(a), middle(b));
        let mut met = false;
        for _ in 0..STEPS {
            let [sp, pu, pv] = self.eval(p)?;
            let [sq, qu, qv] = self.eval(q)?;
            let f = sp - sq;
            if f.length() <= tol {
                met = true;
                break;
            }
            // J = [pu pv -qu -qv]; the step -J^T (J J^T)^-1 f
            let cols = [pu, pv, -qu, -qv];
            let y = solve_gram(&cols, -f)?;
            let [du, dv, eu, ev] = cols.map(|c| c.dot(y));
            p = clamp([p[0] + du, p[1] + dv]);
            q = clamp([q[0] + eu, q[1] + ev]);
        }
        if !met {
            return None;
        }
        let far = |d: Dir, x: f64, y: f64| d.separation(x, y) >= d.floor();
        (far(self.u, p[0], q[0]) || far(self.v, p[1], q[1])).then_some([p, q])
    }
}

/// Whether every matrix with its columns in `su` and `sv` is taken by one left inverse to within
/// less than 1 of the identity (module docs), outward rounded: a surface with its partials in
/// them over a box, continuous there, is one to one over it.
fn invertible(su: [Ivl; 3], sv: [Ivl; 3]) -> bool {
    let mid = |[x, y, z]: [Ivl; 3]| Vec3::new(x.mid(), y.mid(), z.mid());
    let (mu, mv) = (mid(su), mid(sv));
    // A = (J^T J)^-1 J^T at the middle, by rows
    let (g11, g12, g22) = (mu.dot(mu), mu.dot(mv), mv.dot(mv));
    let det = g11 * g22 - g12 * g12;
    if !(det.is_finite() && det > 0.0) {
        return false;
    }
    let r0 = (mu * g22 - mv * g12) * det.recip();
    let r1 = (mv * g11 - mu * g12) * det.recip();
    let row =
        |r: Vec3, [x, y, z]: [Ivl; 3]| x.times_point(r.x) + y.times_point(r.y) + z.times_point(r.z);
    // M = A J; the row sums of |I - M|
    let one = Ivl::new(1.0, 1.0);
    let sum = |x: Ivl, y: Ivl| (Ivl::from(x.mag()) + Ivl::from(y.mag())).hi;
    let top = sum(one - row(r0, su), row(r0, sv));
    let bottom = sum(row(r1, su), one - row(r1, sv));
    top.max(bottom) < 1.0
}

/// `y` with `(sum c c^T) y = r` over the columns `cols`, by Cramer's rule; `None` where the
/// sum is singular.
fn solve_gram(cols: &[Vec3], r: Vec3) -> Option<Vec3> {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (c0, c1, c2) = cols.iter().fold((zero, zero, zero), |(x, y, z), &c| {
        (x + c * c.x, y + c * c.y, z + c * c.z)
    });
    let det = c0.dot(c1.cross(c2));
    if !(det.is_finite() && det != 0.0) {
        return None;
    }
    let y = Vec3::new(
        r.dot(c1.cross(c2)),
        c0.dot(r.cross(c2)),
        c0.dot(c1.cross(r)),
    ) * det.recip();
    y.is_finite().then_some(y)
}

/// How the walk over the pairs of boxes ended.
enum Walk<T> {
    /// At a floor pair the caller stopped at.
    At(T),
    /// Every other pair cleared, or passed at the floor.
    Through,
    /// Past [`MAX_PAIRS`].
    Short,
}

impl<'s> Net<'s> {
    /// `s` under test, a direction closed where its ends are within `tol`.
    fn new(s: &'s NurbsSurface<3>, tol: f64) -> Self {
        let dir = |axis| {
            let (lo, hi) = s.knot_vector(axis).ends();
            Dir {
                lo,
                hi,
                closed: closes(s, axis, Tol::Within(tol)),
            }
        };
        Net {
            s,
            u: dir(ParamAxis::U),
            v: dir(ParamAxis::V),
        }
    }
}

/// The pairs of boxes, split down to the floor where `clear` does not clear them; `floor`
/// reads each left there, and ends the walk with `Some`.
fn walk<T>(
    mut clear: impl FnMut(Cell, Cell) -> bool,
    mut floor: impl FnMut(Cell, Cell) -> Option<T>,
) -> Walk<T> {
    let mut work = vec![(Cell::ROOT, Cell::ROOT)];
    let mut pairs = 0_usize;
    while let Some((a, b)) = work.pop() {
        pairs += 1;
        if pairs > MAX_PAIRS {
            return Walk::Short;
        }
        if clear(a, b) {
            continue;
        }
        if a.depth >= MAX_DEPTH && b.depth >= MAX_DEPTH {
            if let Some(at) = floor(a, b) {
                return Walk::At(at);
            }
            continue;
        }
        if a == b {
            let c = a.children();
            for (x, &cx) in c.iter().enumerate() {
                work.extend(c.iter().skip(x).map(|&cy| (cx, cy)));
            }
            continue;
        }
        let (split, keep) = if a.depth <= b.depth { (a, b) } else { (b, a) };
        work.extend(split.children().map(|c| (c, keep)));
    }
    Walk::Through
}

/// Where the net `s` crosses itself (module docs): [`Flaw::SelfIntersecting`] at the first
/// crossing found, else `None`. `reach` is how far apart two pieces' images must be to be
/// apart (the net's bound from what it stands for, twice); `tol` is how close a crossing's
/// two points must come, and how close the domain's ends must come to be a closed side.
pub(super) fn self_crossing(s: &NurbsSurface<3>, reach: f64, tol: f64) -> Option<Flaw> {
    let net = Net::new(s, tol);
    let poles = Beside::new(s);
    let floor = [net.u.floor(), net.v.floor()];
    let holds = |a, b| {
        let block = net.block(a, b);
        net.one_to_one(&block) || poles.clear(&block, floor, tol)
    };
    let end = walk(
        |a, b| {
            if a == b {
                // a floor box's own fold is the definition's fold check's
                a.depth >= MAX_DEPTH || holds(a, a)
            } else {
                net.apart(a, b, reach) || holds(a, b)
            }
        },
        |a, b| {
            let at @ [p, q] = net.crossing(a, b, tol)?;
            let along = [net.u.between(p[0], q[0]), net.v.between(p[1], q[1])];
            (!poles.is_at(at, &along, floor, tol)).then_some(at)
        },
    );
    match end {
        Walk::At(at) => Some(Flaw::SelfIntersecting { at }),
        Walk::Through | Walk::Short => None,
    }
}

/// The partials of an offset's definition over the floor's boxes, by row along V, then U: the
/// hull of small boxes' enclosures is far closer to the range over a wide box than one
/// enclosure of it.
struct Slopes(Vec<[[Ivl; 3]; 2]>);

impl Slopes {
    /// The floor's boxes a side.
    const SIDE: u64 = 1 << MAX_DEPTH;

    /// `None` where a box is not enclosed: that box could not be cleared against itself.
    // perf: 4096 enclosures, only on an offset face already found to cross itself; the first
    // pair, the whole domain against itself, reads them all
    fn new(offset: &Offset, net: &Net<'_>) -> Option<Self> {
        let mut floor = Vec::new();
        for j in 0..Self::SIDE {
            let v = net.v.ivl((j, j + 1), MAX_DEPTH);
            for i in 0..Self::SIDE {
                let u = net.u.ivl((i, i + 1), MAX_DEPTH);
                let uv = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
                let (su, sv) = offset.slopes_over(uv)?;
                floor.push([su.to_array(), sv.to_array()]);
            }
        }
        Some(Self(floor))
    }

    /// Whether the definition is one to one over the one box of the domain that holds `a` and
    /// `b`, never across its ends: it is continuous there (module docs).
    fn one_to_one(&self, a: Cell, b: Cell) -> bool {
        let ([au, av], [bu, bv]) = (a.ranges(MAX_DEPTH), b.ranges(MAX_DEPTH));
        let hull = |x: (u64, u64), y: (u64, u64)| x.0.min(y.0)..x.1.max(y.1);
        let mut all: Option<[[Ivl; 3]; 2]> = None;
        for j in hull(av, bv) {
            for i in hull(au, bu) {
                let at = usize::try_from(j * Self::SIDE + i);
                let Some(&one) = at.ok().and_then(|at| self.0.get(at)) else {
                    return false;
                };
                all = Some(all.map_or(one, |[au, av]| {
                    let [bu, bv] = one;
                    let join = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| {
                        [a.hull(x), b.hull(y), c.hull(z)]
                    };
                    [join(au, bu), join(av, bv)]
                }));
            }
        }
        all.is_some_and(|[su, sv]| invertible(su, sv))
    }
}

/// How far the crossings of the offset `o` with itself lie from the images of its domain's two
/// sides across `axis`, the first and the last, where every one is proved to lie beside them
/// (module docs): each pair of boxes cleared by the definition, or bounded by the seam's gap
/// ([`Seam`]). A pair across the ends of the other direction is only ever apart. `None` where
/// anything is left at the floor, whether or not a crossing is found in it, or the search is
/// cut short; and for a deferred net ([`OffsetProof::Deferred`]), whose bound is an estimate:
/// two pieces of the net farther apart than it says nothing of the definition's.
pub(super) fn beside_sides(o: &Offset, axis: ParamAxis, tol: f64) -> Option<[f64; 2]> {
    if matches!(o.proof(), OffsetProof::Deferred { .. }) {
        return None;
    }
    let mut seam = Seam::new(o, axis)?;
    let net = Net::new(o.net(), tol);
    let reach = 2.0 * o.bound();
    let slopes = Slopes::new(o, &net)?;
    let end = walk(
        |a, b| {
            if a == b {
                slopes.one_to_one(a, a)
            } else {
                net.apart(a, b, reach)
                    || slopes.one_to_one(a, b)
                    || seam.holds(net.cell_box(a), net.cell_box(b))
            }
        },
        |_, _| Some(()),
    );
    match end {
        Walk::Through => Some(seam.depth),
        Walk::At(()) | Walk::Short => None,
    }
}
