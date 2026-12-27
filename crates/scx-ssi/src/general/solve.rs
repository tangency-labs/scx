// Written for solidcorex. Apache-2.0.
//! Every root of a square system in a box, each proved by Krawczyk, or a typed refusal
//! (research 73 §4.4, row SM5): the solver behind the critical-point solve and the seeds.
//!
//! A box is dropped when a component of the system excludes 0 over it, or when Krawczyk's
//! operator `K(X)` misses it (no root). Where `K(X')` lies inside the box `X'` (the box grown
//! by an eighth of each side, so a root on a face of `X` is inside `X'`), `X'` holds exactly
//! one root; it is refined by Newton and a tight Krawczyk box ([`krawczyk_region`]) and kept
//! when it touches the start box. Otherwise the box is halved across the side whose image is
//! widest (the side's width times its column of the Jacobian). A box at the resolution that is
//! neither dropped nor proved is [`SsiError::Unresolved`] where it lies: no fixed depth.
//!
//! **Apart along a combination** (row PF1813). Where the Jacobian at a box's middle is
//! singular or nearly so (a piece's edge parallel to a ruling of the other surface: an edge
//! running beside an intersection curve a few tolerances away, along its whole length),
//! Krawczyk's operator decides nothing, and the components of the system, each enclosed alone,
//! exclude 0 only once the box is as narrow as the gap over the slope across it, so the solve
//! halves the box along the edge too, to that width. A system may then offer a combination
//! `r` of its equations along which some unknowns move it only at second order (for an edge
//! against a surface, the surface's normal at the middle: the edge's distance from the
//! surface). By the mean value theorem, equation by equation, `r . f(x)` lies in
//! `r . f(m) + sum_j (r . J_j(X)) (x_j - m_j)` for `x` in `X`, the column enclosures over
//! the box. Where that excludes 0 no point of the box is a root, and the box is dropped. It
//! is read only where Krawczyk is undecided, so a box Krawczyk decides is decided as before.
//!
//! Boxes are taken depth first, lower half first, so the work and the roots are the same
//! every run; the roots are returned sorted by their first unknown (an edge's parameter).
//! Each box costs one unit of the caller's budget, and the stop is polled after it.

use scx_algo::krawczyk::{Invert, ProvedRoot, contraction, k_operator, krawczyk_region, newton};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::{Ivl, round_up};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::error::SsiError;

/// A system over a box: its values and Jacobian (by columns) enclosed, with the size and a
/// point of the region it maps to in space (for the resolution and for a refusal).
pub(crate) struct Enclosed<const N: usize> {
    pub f: [Ivl; N],
    pub columns: [[Ivl; N]; N],
    /// The longest side of the boxes holding the surface points the unknowns reach, in mm.
    pub size: f64,
    /// A point of that region.
    pub at: Point3,
}

/// A square system of `N` equations in `N` unknowns.
pub(crate) trait System<const N: usize> {
    /// The system expanded at a box's middle ([`System::near`]).
    type Near<'a>: Near<N>
    where
        Self: 'a;

    /// The system over `x`, `None` where it cannot be enclosed.
    fn over(&self, x: &[Ivl; N]) -> Option<Enclosed<N>>;

    /// The system expanded at the middle of `x`: enclosed over `x`, over `x` grown and at
    /// its middle (a box's three enclosures in [`roots`]) with the work at that point done
    /// once. `None` where it cannot be expanded.
    fn near(&self, x: &[Ivl; N]) -> Option<Self::Near<'_>>;

    /// The two halves of `x`, over which the system is `e`, that [`roots`] goes on with: by
    /// default across the side whose image is widest ([`halve`]). A system whose
    /// resolution reads only some of its unknowns halves across those instead. `None` when
    /// the side cannot be split in `f64`.
    fn halve(&self, x: &[Ivl; N], e: &Enclosed<N>) -> Option<[[Ivl; N]; 2]> {
        halve(x, &e.columns)
    }

    /// A combination of the equations, from the system at a box's middle (`at`), along
    /// which two or more unknowns move it only at second order there (module docs, "Apart
    /// along a combination"): `None` (the default) where the system has none to offer.
    fn combination(&self, _at: &Enclosed<N>) -> Option<[f64; N]> {
        None
    }
}

/// A system expanded at a point, enclosed over boxes about it: each enclosure as
/// [`System::over`]'s (over the box it was expanded from, the same bits), or by the Taylor
/// form about that point, rounding apart.
pub(crate) trait Near<const N: usize> {
    /// The system over `x`, `None` where it cannot be enclosed.
    fn over(&self, x: &[Ivl; N]) -> Option<Enclosed<N>>;
}

/// The roots of `sys` in `start` (module docs).
///
/// # Errors
///
/// [`SsiError::Unresolved`] where a box at `floor` (mm) is undecided, or where the system
/// cannot be enclosed; [`SsiError::Budget`] and [`SsiError::Stopped`].
pub(crate) fn roots<S: System<N>, const N: usize>(
    sys: &S,
    start: [Ivl; N],
    floor: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ProvedRoot<N>>, SsiError>
where
    [[f64; N]; N]: Invert,
{
    roots_deciding(sys, start, floor, budget, stop, |_, _| Ok(None))
}

/// [`roots`], with a box at `floor` that neither test decides offered to `floor_box` before
/// it is refused: `Some(root)` is a root proved by another system (a double root's, which
/// no Krawczyk box of `sys` isolates) whose `region` holds the box, kept as [`roots`] keeps
/// one; `None` keeps the refusal. It is a third test of the box, run only where the first
/// two cannot decide, never a second try of a refused solve.
///
/// # Errors
///
/// As [`roots`], and those of `floor_box`.
pub(crate) fn roots_deciding<S: System<N>, const N: usize>(
    sys: &S,
    start: [Ivl; N],
    floor: f64,
    budget: &mut Budget,
    stop: &Stop,
    floor_box: impl FnMut(&[Ivl; N], &mut Budget) -> Result<Option<ProvedRoot<N>>, SsiError>,
) -> Result<Vec<ProvedRoot<N>>, SsiError>
where
    [[f64; N]; N]: Invert,
{
    roots_going_on(
        &mut Solving::new(start),
        sys,
        floor,
        budget,
        stop,
        floor_box,
    )
}

/// A solve of [`roots_deciding`] in progress: the boxes left, the next on top, and the roots
/// found so far.
pub(crate) struct Solving<const N: usize> {
    /// The box the solve started from.
    start: [Ivl; N],
    /// The boxes not yet taken.
    stack: Vec<[Ivl; N]>,
    /// The roots found so far.
    found: Found<N>,
}

/// The roots a solve has found, in the order they were found, each looked up by its first
/// unknown: a box asks only those whose side there can hold it, or meet it.
// perf: every root was read for every box, a square of the roots no unit was charged for (row
// PF9485: 6.3e9 readings for 21,910 roots). The answers are the same for any roots.
struct Found<const N: usize> {
    roots: Vec<ProvedRoot<N>>,
    /// By the roots' regions, and by the roots' own boxes.
    regions: Sides,
    boxes: Sides,
}

/// Intervals in the order of their low ends, each with its place in the list it is a side of.
struct Sides {
    lows: Vec<(f64, usize)>,
    /// No interval is wider.
    widest: f64,
}

impl Sides {
    const fn new() -> Self {
        Self {
            lows: Vec::new(),
            widest: 0.0,
        }
    }

    fn add(&mut self, side: Ivl, place: usize) {
        let at = self.lows.partition_point(|(lo, _)| *lo <= side.lo);
        self.lows.insert(at, (side.lo, place));
        self.widest = self.widest.max(round_up(side.hi - side.lo));
    }

    /// The places of every interval whose low end is at most `lo` and whose high end is at least
    /// `hi`, and of some others: an interval that starts more than the widest's width before `hi`
    /// ends before it.
    fn over(&self, lo: f64, hi: f64) -> impl Iterator<Item = usize> {
        let end = self.lows.partition_point(|(l, _)| *l <= lo);
        self.lows
            .iter()
            .take(end)
            .rev()
            .take_while(move |(l, _)| l + self.widest >= hi)
            .map(|(_, place)| *place)
    }
}

impl<const N: usize> Found<N> {
    const fn new() -> Self {
        Self {
            roots: Vec::new(),
            regions: Sides::new(),
            boxes: Sides::new(),
        }
    }

    /// Whether `x` lies in a root's region.
    fn hold(&self, x: &[Ivl; N]) -> bool {
        self.regions
            .over(x[0].lo, x[0].hi)
            .filter_map(|i| self.roots.get(i))
            .any(|r| within(x, &r.region))
    }

    /// Keeps `root` unless its box meets that of one kept before.
    fn keep(&mut self, root: ProvedRoot<N>) {
        let side = root.root[0];
        let met = self
            .boxes
            .over(side.hi, side.lo)
            .filter_map(|i| self.roots.get(i))
            .any(|r| meets(&r.root, &root.root));
        if met {
            return;
        }
        self.regions.add(root.region[0], self.roots.len());
        self.boxes.add(side, self.roots.len());
        self.roots.push(root);
    }

    /// The roots, sorted by their first unknown; none are left.
    fn take(&mut self) -> Vec<ProvedRoot<N>> {
        let mut roots = core::mem::replace(self, Self::new()).roots;
        roots.sort_by(|a, b| a.root[0].lo.total_cmp(&b.root[0].lo));
        roots
    }
}

impl<const N: usize> Solving<N> {
    /// The solve over `start`, no box taken.
    pub(crate) fn new(start: [Ivl; N]) -> Self {
        Self {
            start,
            stack: vec![start],
            found: Found::new(),
        }
    }
}

/// [`roots_deciding`] carried on from where `solving` stopped. When `budget` runs out, the box
/// whose unit it refused is put back, so a later call goes on exactly as one call with the
/// budgets' sum would: the boxes are taken in one fixed order the budget only cuts short.
///
/// # Errors
///
/// As [`roots_deciding`]. After [`SsiError::Budget`], `solving` may be carried on; after any
/// other error it is spent.
pub(crate) fn roots_going_on<S: System<N>, const N: usize>(
    solving: &mut Solving<N>,
    sys: &S,
    floor: f64,
    budget: &mut Budget,
    stop: &Stop,
    mut floor_box: impl FnMut(&[Ivl; N], &mut Budget) -> Result<Option<ProvedRoot<N>>, SsiError>,
) -> Result<Vec<ProvedRoot<N>>, SsiError>
where
    [[f64; N]; N]: Invert,
{
    let Solving {
        start,
        stack,
        found,
    } = solving;
    let start = *start;
    while let Some(x) = stack.pop() {
        if let Err(e) = budget.charge(1) {
            stack.push(x);
            return Err(e.into());
        }
        stop.check()?;
        if found.hold(&x) {
            continue;
        }
        let Some((near, e)) = sys.near(&x).and_then(|n| n.over(&x).map(|e| (n, e))) else {
            return Err(refusal(sys, &x));
        };
        if e.f.iter().any(|f| f.lo > 0.0 || f.hi < 0.0) {
            continue;
        }
        let grown = grow(&x);
        match test(sys, &near, x.map(Ivl::mid), &grown)? {
            Test::None => continue,
            Test::Unique(root) => {
                let held = within(&x, &root.region);
                if meets(&root.root, &start) {
                    found.keep(root);
                }
                if held {
                    continue;
                }
            }
            Test::Open => {}
        }
        if e.size <= floor {
            if let Some(root) = floor_box(&x, budget)?
                && within(&x, &root.region)
            {
                if meets(&root.root, &start) {
                    found.keep(root);
                }
                continue;
            }
            return Err(SsiError::Unresolved {
                at: e.at,
                size: Length::from_mm(e.size),
            });
        }
        let Some([lo, hi]) = sys.halve(&x, &e) else {
            return Err(SsiError::Unresolved {
                at: e.at,
                size: Length::from_mm(e.size),
            });
        };
        stack.push(hi);
        stack.push(lo);
    }
    Ok(found.take())
}

/// What Krawczyk's operator says of a box.
enum Test<const N: usize> {
    /// No root in it.
    None,
    /// Exactly one root in `region` (the box), held by `root`.
    Unique(ProvedRoot<N>),
    /// Neither.
    Open,
}

/// Krawczyk's test over `x` about `m` (a point of `x`), with the inverse of the Jacobian
/// there; `near` the system expanded at `m`, for the enclosures at `m` and over `x`.
fn test<S: System<N>, const N: usize>(
    sys: &S,
    near: &S::Near<'_>,
    m: [f64; N],
    x: &[Ivl; N],
) -> Result<Test<N>, SsiError>
where
    [[f64; N]; N]: Invert,
{
    let (Some(at), Some(over)) = (near.over(&m.map(Ivl::from)), near.over(x)) else {
        return Ok(Test::Open);
    };
    // Where Krawczyk cannot decide, a combination the system offers may still exclude 0
    // (module docs, "Apart along a combination").
    let open = || {
        if apart_along(sys, &at, &over, &m, x) {
            Test::None
        } else {
            Test::Open
        }
    };
    let Some(c) = mid_columns(&at).inverse_of_columns() else {
        return Ok(open());
    };
    let (cm, _) = contraction(&c, &rows(&over.columns));
    let k = k_operator(&m, &c, &at.f, &cm, x);
    if k.iter().zip(x).any(|(a, b)| a.hi < b.lo || a.lo > b.hi) {
        return Ok(Test::None);
    }
    if !k.iter().zip(x).all(|(a, b)| a.lo > b.lo && a.hi < b.hi) {
        return Ok(open());
    }
    // Unique in `x`: refine, keeping the tight box only where it lies in `x`.
    let mut root = k;
    for (r, xi) in root.iter_mut().zip(x) {
        *r = meet(*r, *xi);
    }
    let coarse = ProvedRoot { root, region: *x };
    let point = |p: [f64; N]| -> Result<_, SsiError> {
        Ok(sys
            .over(&p.map(Ivl::from))
            .map(|e| (e.f.map(Ivl::mid), mid_columns(&e))))
    };
    let Some(r) = newton(m, point)? else {
        return Ok(Test::Unique(coarse));
    };
    let Some(cr) = sys
        .over(&r.map(Ivl::from))
        .and_then(|e| mid_columns(&e).inverse_of_columns())
    else {
        return Ok(Test::Unique(coarse));
    };
    let value = |y: [Ivl; N]| -> Result<_, SsiError> { Ok(sys.over(&y).map(|e| e.f)) };
    let jacobian = |y: [Ivl; N]| -> Result<_, SsiError> { Ok(sys.over(&y).map(|e| e.columns)) };
    Ok(Test::Unique(
        match krawczyk_region(r, cr, value, jacobian)? {
            Some(t) if within(&t.root, x) => ProvedRoot {
                root: t.root,
                region: *x,
            },
            _ => coarse,
        },
    ))
}

/// Whether the system's combination `r` ([`System::combination`]) excludes 0 over `x`, by
/// the mean value form about `m`: `r . f(m) + sum_j (r . J_j(x)) (x_j - m_j)`, with `at` the
/// system at `m` and `over` over `x` (module docs, "Apart along a combination").
// perf: one more interval form per box Krawczyk leaves Open (row PF1813): +0.06% across the
// scx-ssi tests; it decides pairs main refused (the tilted cylinder's caps, +33% there).
fn apart_along<S: System<N>, const N: usize>(
    sys: &S,
    at: &Enclosed<N>,
    over: &Enclosed<N>,
    m: &[f64; N],
    x: &[Ivl; N],
) -> bool {
    sys.combination(at)
        .is_some_and(|r| apart_by(&r, at, over, m, x))
}

/// Whether the combination `r` of the equations excludes 0 over `x`, by the mean value form
/// about `m` ([`apart_along`]).
pub(crate) fn apart_by<const N: usize>(
    r: &[f64; N],
    at: &Enclosed<N>,
    over: &Enclosed<N>,
    m: &[f64; N],
    x: &[Ivl; N],
) -> bool {
    let dot = |v: &[Ivl; N]| {
        r.iter()
            .zip(v)
            .fold(Ivl::from(0.0), |acc, (&rk, &vk)| acc + Ivl::from(rk) * vk)
    };
    let g = over
        .columns
        .iter()
        .zip(x.iter().zip(m))
        .fold(dot(&at.f), |acc, (column, (&xj, &mj))| {
            acc + dot(column) * (xj - Ivl::from(mj))
        });
    g.lo > 0.0 || g.hi < 0.0
}

/// The point refusal for a box the system cannot be enclosed over.
fn refusal<S: System<N>, const N: usize>(sys: &S, x: &[Ivl; N]) -> SsiError {
    let m = x.map(Ivl::mid).map(Ivl::from);
    let at = sys.over(&m).map_or(Point3::new(0.0, 0.0, 0.0), |e| e.at);
    SsiError::Unresolved {
        at,
        size: Length::from_mm(f64::INFINITY),
    }
}

/// The Jacobian's columns at their middles.
fn mid_columns<const N: usize>(e: &Enclosed<N>) -> [[f64; N]; N] {
    e.columns.map(|c| c.map(Ivl::mid))
}

/// The Jacobian by rows from its columns.
fn rows<const N: usize>(columns: &[[Ivl; N]; N]) -> [[Ivl; N]; N] {
    let mut out = *columns;
    for (c, column) in columns.iter().enumerate() {
        for (row, v) in out.iter_mut().zip(column) {
            if let Some(slot) = row.get_mut(c) {
                *slot = *v;
            }
        }
    }
    out
}

/// `x` grown by an eighth of each side and a little more, so a root on a face is inside.
fn grow<const N: usize>(x: &[Ivl; N]) -> [Ivl; N] {
    x.map(|i| {
        let pad = 0.125 * (i.hi - i.lo) + 1e-15 * (1.0 + i.lo.abs().max(i.hi.abs()));
        (Ivl::from(i.lo) - Ivl::from(pad)).hull(Ivl::from(i.hi) + Ivl::from(pad))
    })
}

/// The two halves of `x` across the side whose image is widest: the side's width times the
/// largest magnitude in its column. `None` when that side cannot be split in `f64`.
fn halve<const N: usize>(x: &[Ivl; N], columns: &[[Ivl; N]; N]) -> Option<[[Ivl; N]; 2]> {
    halve_by(x, |i, side| Some(reach(side, columns.get(i)?)))
}

/// A side's width times the largest magnitude in `rows` of its column: the width of its
/// image there. A column that is not bounded still gives the side's width as its measure.
pub(crate) fn reach(side: &Ivl, rows: &[Ivl]) -> f64 {
    let w = side.hi - side.lo;
    let s = rows.iter().fold(0.0_f64, |m, c| m.max(c.mag()));
    if s.is_finite() && s > 0.0 { w * s } else { w }
}

/// The two halves of `x` across the first side of the largest `reach` (`None` for a side
/// never halved). `None` when no side is offered or it cannot be split in `f64`.
pub(crate) fn halve_by<const N: usize>(
    x: &[Ivl; N],
    reach: impl Fn(usize, &Ivl) -> Option<f64>,
) -> Option<[[Ivl; N]; 2]> {
    // The first side of the largest reach.
    let mut best: Option<(usize, f64)> = None;
    for (i, side) in x.iter().enumerate() {
        let Some(reach) = reach(i, side) else {
            continue;
        };
        if best.is_none_or(|(_, r)| reach > r) {
            best = Some((i, reach));
        }
    }
    let (best, _) = best?;
    let side = x.get(best)?;
    let (a, b) = (side.lo, side.hi);
    let m = 0.5 * (a + b);
    if !(m > a && m < b) {
        return None;
    }
    let mut lo = *x;
    let mut hi = *x;
    *lo.get_mut(best)? = Ivl::new(a, m);
    *hi.get_mut(best)? = Ivl::new(m, b);
    Some([lo, hi])
}

/// Whether `x` lies in `y`.
fn within<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo >= b.lo && a.hi <= b.hi)
}

/// Whether `x` and `y` meet.
pub(crate) fn meets<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi)
}

/// The overlap of two intervals that meet (`a` where they do not).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;

    /// A system with nothing to share: expanded, it is itself.
    impl<S: System<2>> Near<2> for &S {
        fn over(&self, x: &[Ivl; 2]) -> Option<Enclosed<2>> {
            System::over(*self, x)
        }
    }

    /// `x^2 + y^2 = 1, x = y`: two roots, at `±(1/√2)(1, 1)`.
    struct Circle;

    impl System<2> for Circle {
        type Near<'a> = &'a Self;

        fn near(&self, _: &[Ivl; 2]) -> Option<&Self> {
            Some(self)
        }

        fn over(&self, x: &[Ivl; 2]) -> Option<Enclosed<2>> {
            let [a, b] = *x;
            let two = Ivl::from(2.0);
            Some(Enclosed {
                f: [a * a + b * b - Ivl::from(1.0), a - b],
                columns: [[two * a, Ivl::from(1.0)], [two * b, Ivl::from(-1.0)]],
                size: (a.hi - a.lo).max(b.hi - b.lo),
                at: Point3::new(a.mid(), b.mid(), 0.0),
            })
        }
    }

    /// `x^2 = 0`: a double root, which no box proves.
    struct Double;

    /// `x^2 = 0, y = 0`: a double root at the origin.
    impl System<2> for Double {
        type Near<'a> = &'a Self;

        fn near(&self, _: &[Ivl; 2]) -> Option<&Self> {
            Some(self)
        }

        fn over(&self, x: &[Ivl; 2]) -> Option<Enclosed<2>> {
            let [a, b] = *x;
            let (zero, one) = (Ivl::from(0.0), Ivl::from(1.0));
            Some(Enclosed {
                f: [a * a, b],
                columns: [[Ivl::from(2.0) * a, zero], [zero, one]],
                size: (a.hi - a.lo).max(b.hi - b.lo),
                at: Point3::new(a.mid(), 0.0, 0.0),
            })
        }
    }

    #[test]
    fn finds_every_simple_root_in_order() {
        let start = [Ivl::new(-2.0, 2.0), Ivl::new(-2.0, 2.0)];
        let mut budget = Budget::new(10_000);
        let rs = roots(&Circle, start, 1e-9, &mut budget, &Stop::new()).unwrap();
        assert_eq!(rs.len(), 2);
        let h = core::f64::consts::FRAC_1_SQRT_2;
        for (r, s) in rs.iter().zip([-h, h]) {
            for c in r.root {
                assert!(c.lo <= s && s <= c.hi && c.hi - c.lo < 1e-12, "{c:?}");
            }
        }
        // A root on the start box's face is found.
        let edge = [Ivl::new(-1.0, h), Ivl::new(0.0, 1.0)];
        let rs = roots(&Circle, edge, 1e-9, &mut Budget::new(10_000), &Stop::new()).unwrap();
        assert_eq!(rs.len(), 1);
    }

    #[test]
    fn found_roots_are_looked_up_as_by_reading_every_one() {
        // Boxes of many widths on a coarse grid, so that ends coincide, against the reading of
        // every root in turn; a linear congruential sequence, the same every run.
        let mut seed = 1_u32;
        let mut next = |n: u32| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            f64::from((seed >> 8) % n)
        };
        let (mut held, mut met) = (0, 0);
        for spread in [8, 64, 1024] {
            for wide in [1, 5, 40] {
                let mut found = Found::<2>::new();
                let mut kept: Vec<ProvedRoot<2>> = Vec::new();
                for _ in 0..400 {
                    let mut side = |w: u32| {
                        let lo = next(spread) / 8.0 - 3.0;
                        Ivl::new(lo, lo + next(w + 1) / 8.0)
                    };
                    let x = [side(wide), side(wide)];
                    let holds = kept.iter().any(|r| within(&x, &r.region));
                    assert_eq!(found.hold(&x), holds);
                    held += usize::from(holds);
                    let root = ProvedRoot {
                        root: [side(wide), side(wide)],
                        region: [side(2 * wide), side(2 * wide)],
                    };
                    let meets = kept.iter().any(|r| meets(&r.root, &root.root));
                    met += usize::from(meets);
                    if !meets {
                        kept.push(root);
                    }
                    found.keep(root);
                    assert_eq!(found.roots.len(), kept.len());
                }
                kept.sort_by(|a, b| a.root[0].lo.total_cmp(&b.root[0].lo));
                let bits = |v: &[ProvedRoot<2>]| {
                    let sides = v.iter().flat_map(|r| r.root.iter().chain(&r.region));
                    sides
                        .flat_map(|i| [i.lo.to_bits(), i.hi.to_bits()])
                        .collect::<Vec<_>>()
                };
                assert_eq!(bits(&found.take()), bits(&kept));
            }
        }
        // both answers of both questions were asked for
        assert!(held > 100 && met > 100, "{held} {met}");
    }

    #[test]
    fn a_double_root_is_unresolved_and_work_is_charged() {
        let r = roots(
            &Double,
            [Ivl::new(-1.0, 1.0); 2],
            1e-6,
            &mut Budget::new(10_000),
            &Stop::new(),
        );
        assert!(matches!(r, Err(SsiError::Unresolved { .. })), "{r:?}");
        // A floor box another proof decides is kept as its root, once; one it leaves
        // undecided keeps the refusal.
        let zero = [Ivl::from(0.0); 2];
        let mut asked = 0;
        let r = roots_deciding(
            &Double,
            [Ivl::new(-1.0, 1.0); 2],
            1e-6,
            &mut Budget::new(10_000),
            &Stop::new(),
            |x, _| {
                asked += 1;
                let region = x.map(|i| Ivl::new(i.lo - 1e-6, i.hi + 1e-6));
                Ok(meets(x, &zero).then_some(ProvedRoot { root: zero, region }))
            },
        )
        .unwrap();
        assert_eq!(r.len(), 1);
        assert!(asked >= 1);
        let r = roots_deciding(
            &Double,
            [Ivl::new(-1.0, 1.0); 2],
            1e-6,
            &mut Budget::new(10_000),
            &Stop::new(),
            |_, _| Ok(None),
        );
        assert!(matches!(r, Err(SsiError::Unresolved { .. })), "{r:?}");
        let start = [Ivl::new(-2.0, 2.0), Ivl::new(-2.0, 2.0)];
        let r = roots(&Circle, start, 1e-9, &mut Budget::new(3), &Stop::new());
        assert!(matches!(r, Err(SsiError::Budget(_))), "{r:?}");
        let stop = Stop::new();
        stop.set();
        let r = roots(&Circle, start, 1e-9, &mut Budget::new(100), &stop);
        assert_eq!(r, Err(SsiError::Stopped));
    }
}
