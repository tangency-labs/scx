// Moved from solidcore `solidcore/crates/solidcore/src/geom/krawczyk.rs`, with `inverse4` from
// `solidcore/crates/solidcore/src/blend/fillet_section/certificate.rs` and `smax`, `Mat` (its
// `zeros`, `index`, `at`, `set`) and `solve4` from
// `solidcore/crates/solidcore/src/blend/fillet_section/station.rs`, at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from those files): krawczyk.rs (no Upstream paragraph; its first):
// One Krawczyk step for a system of `N` equations in `N` unknowns, in rounded intervals, and
// the Newton root it is centred on (not upstream; moved from
// `offset::offset_executive::reach::net`, #15009, so that the blend code's copies can share
// it, tangency-labs/solidcraft#15140).
// certificate.rs: Fork: `source/SMLib/src/SmFilletSection.cpp` (tangency-labs/smlib@11ea2d9), the
// certificate (lines 825-1430); not in the pinned upstream.
// station.rs: Fork: `sm_Partials`, `sm_Nurbs`, `sm_NurbsOf`, `sm_Span`, `sm_DersBasis`,
// `sm_NurbsPartials`, `sm_SurfacePartials`, `sm_GnSystem`, `sm_GnEvaluate`,
// `sm_GnJacobian`, `sm_Solve4`, `sm_GnStation`, `sm_LeaderSeries`, `sm_GnSolveStation` in
// `source/SMLib/src/SmFilletSection.cpp` (tangency-labs/smlib@11ea2d9); see [`super`] for
// the table.
// Changes: only these items of certificate.rs and station.rs moved (the rest needs the
// kernel and surfaces). The callbacks' error is generic: `krawczyk`, `krawczyk_region` and
// `newton` take closures returning `Result<_, E>` and return `E`, where the pin fixed
// `SolidError`; the closures are generic `FnMut` parameters, where the pin took `&dyn Fn`
// (an evaluator may memoise, and the calls are direct), and `newton` inverts by the
// `Invert` trait, where the pin took an `&Inverse<N>` (`dyn Fn`) argument: its three
// implementations are the pin's `inverse_of_columns2`, `3` and `4`, rounding unchanged,
// and the `Inverse` alias is gone; `krawczyk_region` returns a `ProvedRoot { root, region }`
// where the pin returned the pair `(root, region)` (research 57 M7); their bodies are
// unchanged but for `krawczyk_region`'s second widening: where the pin's eight steps prove
// nothing, it widens again from the same first step, only the components where `K` pokes
// out (research 80, "`BL3c` as built"). `solve4` (so `inverse4`) reports a singular system
// as `NumError::failed(OP, NumFailure::Singular { measure })` with `measure` the pivot, where
// the pin reported `BlendFailure::SectionDegenerate(SectionDegeneracy::NormalsAgree)`: the same
// class (`Degenerate`), operation and inputs; the text names the pivot in place of the
// blend's reading (a blend caller adds that). `OP` is station.rs's. The items are public
// (`pub(crate)` at the pin; `smax` is private here). `solve4` and `inverse4` work on stack
// arrays, not the pin's heap `Mat`, and `inverse4` eliminates once for its four columns (row
// PF3955), bit for bit the pin's four solves. The tests take their `Result` from a
// test alias over `NumError`. `Ivl`, `round_up`, `cmax` from `scx_num::interval`, `Ring`
// from `scx_num::ring`, `TmN` from `scx_num::taylor_model`, `Vec3` from
// `scx_num::vector3d`. Results unchanged bit for bit wherever
// the pin proves a box; where it proves none, `krawczyk_region` may prove one.
//! One Krawczyk step for a system of `N` equations in `N` unknowns, in rounded intervals, and
//! the Newton root it is centred on (not upstream; moved from
//! `offset::offset_executive::reach::net`, #15009, so that the blend code's copies can share
//! it, tangency-labs/solidcraft#15140).
//!
//! Krawczyk's operator (definitions-and-certificates.md §4.3): a box `Y` about a point `ỹ`
//! with `K(Y) = ỹ − C F(ỹ) + (I − C F′(Y)) (Y − ỹ)` strictly inside it holds a root of `F`,
//! for any matrix `C` [Krawczyk 1969; Moore 1977], where `F′(Y)` encloses `F`'s partials over
//! `Y` (or, for an `F` continuous and smooth piecewise across lines inside `Y`, their hull:
//! the mean-value form holds along every segment [Neumaier 1990, §2.1]). [`krawczyk`] takes
//! `C` (an approximate inverse of `F′` at `ỹ`, [`newton`]'s or a caller's), `F` at a point
//! box and `F′` over a box as closures, starts from a box of twice Newton's step about `ỹ`
//! and widens it (epsilon-inflation) for at most [`KRAWCZYK_STEPS`] steps, every radius at
//! once. Where those steps prove nothing, it widens again from the first step's `K` for at
//! most [`KRAWCZYK_STEPS`] − 1 more, only the radii of the components where `K` is not
//! strictly inside `Y`: a uniform widening grows `F′`'s enclosure, so `K`, in the
//! components that were inside as fast as the box, and where an entry of `F′` coupling two
//! unknowns passes through 0 the first rule never closes (research 80, "`BL3c` as built"). Any box
//! with `K` strictly inside proves its root and its uniqueness, so the order of the widening
//! is the only change; trying the first rule first keeps every box it proves to the bit.
//! The small
//! inverses take their matrices by columns, as the callers' `F′` closures give them.
//!
//! | Rust | Upstream |
//! |------|----------|
//! | [`krawczyk`], [`krawczyk_region`], [`ProvedRoot`], [`newton`], [`KRAWCZYK_STEPS`], [`NEWTON_STEPS`] | (not upstream: #15009's, moved) |
//! | [`newton_until`], [`Settle`] | (not upstream: scx's, PF2709; [`Settle::Step`] is [`newton`]'s rule) |
//! | [`inverse3`], [`Invert`] | (not upstream: #15009's `inverse_of_columns2`/`3`/`4`, moved) |
//! | [`contraction`], [`k_operator`] | `sm_GnEncloseOver`'s `C`, `q` and `K` (the fork's order), extracted (#15140) |
//! | [`inverse4`], [`solve4`] | `sm_Inverse4`, `sm_Solve4` (the fork's `SmFilletSection.cpp`; from solidcore's certificate and station) |
//! | [`KNumber`], [`start_minus_y`], [`plus_c_times`] | `K`'s two sums, in the same order, for the feet's Taylor-model tube (not upstream: #14405's, #15140) |
//!
//! Deviations: [`krawczyk`]'s centre, first box, widening and step count are #15009's as they
//! were in `reach/net.rs`, followed by the second widening above where they prove nothing; its operator is the crate's one ([`contraction`], [`k_operator`],
//! the fork's `sm_GnEncloseOver` order, #15140), so its boxes differ from #15009's by
//! roundings only (each operation rounds outward; the order of the terms changed, not the
//! maths). [`contraction`], [`start_minus_y`] and [`plus_c_times`] take any [`KNumber`]:
//! [`Ivl`] for the certificate, `net.rs`, the ball and [`krawczyk`], a Taylor model
//! ([`TmN`]) for the feet's tube (`feet_tm.rs`, Rump's form about its polynomial), each in
//! the operations and order it had in its own copy, so every caller's bits are unchanged.

use scx_num::interval::{Ivl, cmax, round_up};
use scx_num::ring::Ring;
use scx_num::taylor_model::TmN;
use scx_num::vector3d::Vec3;
use scx_num::{NumError, NumFailure};

/// The operation `solve4` reports (solidcore's `blend::fillet_section::station`).
const OP: &str = "blend::fillet_section::station";

/// The point interval 0 (a missing entry's value, as `IZ` in the certificate).
const ZERO: Ivl = Ivl::new(0.0, 0.0);

/// A number Krawczyk's operator is formed in: an interval, or a Taylor model in one
/// variable over intervals (`feet_tm.rs`'s tube), every operation rounding outward.
pub trait KNumber: Ring {
    /// `self` times the number `y`, as each caller's copy formed it: [`Ivl`]'s product
    /// `y · self`, [`TmN::scale`].
    #[must_use]
    fn scaled(self, y: f64) -> Self;
    /// The range of values `self` encloses: an [`Ivl`] itself, a [`TmN`]'s
    /// [`TmN::range`] over `[-1, 1]`.
    fn hull(self) -> Ivl;
}

impl KNumber for Ivl {
    fn scaled(self, y: f64) -> Self {
        Ivl::from(y) * self
    }
    fn hull(self) -> Ivl {
        self
    }
}

impl<const M: usize> KNumber for TmN<M> {
    fn scaled(self, y: f64) -> Self {
        self.scale(Ivl::from(y))
    }
    fn hull(self) -> Ivl {
        self.range()
    }
}

/// The most Krawczyk steps one root gets ([`krawczyk`]).
pub const KRAWCZYK_STEPS: usize = 8;

/// The most Newton steps for the root a Krawczyk box is centred on.
pub const NEWTON_STEPS: usize = 40;

/// The inverse of the 3 × 3 matrix of columns `c`, as rows; `None` where it is singular in
/// floating point.
pub fn inverse3(c: [Vec3; 3]) -> Option<[[f64; 3]; 3]> {
    let [a, b, d] = c;
    let det = a.dot(b.cross(d));
    if !(det.is_finite() && det != 0.0) {
        return None;
    }
    let rows = [b.cross(d), d.cross(a), a.cross(b)].map(|r| [r.x / det, r.y / det, r.z / det]);
    rows.iter().flatten().all(|x| x.is_finite()).then_some(rows)
}

/// Krawczyk's test about `mid` with the approximate inverse `c` (rows), `F` enclosed at a
/// point box by `value` and `F′` over a box by `jacobian` (columns): the box proved to hold
/// a root (module docs), or `None` where neither widening proves one (module docs).
///
/// # Errors
///
/// Those of `value` and `jacobian` (in solidcore, a cancel).
pub fn krawczyk<E, V, J, const N: usize>(
    mid: [f64; N],
    c: [[f64; N]; N],
    value: V,
    jacobian: J,
) -> Result<Option<[Ivl; N]>, E>
where
    V: FnMut([Ivl; N]) -> Result<Option<[Ivl; N]>, E>,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    Ok(krawczyk_region(mid, c, value, jacobian)?.map(|r| r.root))
}

/// A box proved to hold a root, and the box the proof ran on ([`krawczyk_region`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProvedRoot<const N: usize> {
    /// [`krawczyk`]'s box: `K(Y) ∩ Y`, holding the root.
    pub root: [Ivl; N],
    /// `Y`, in which the root is the only one (Krawczyk's strict inclusion `K(Y) ⊂ int Y`
    /// proves it unique there).
    pub region: [Ivl; N],
}

/// [`krawczyk`]'s box and the box its test ran on, `Y`, in which the root it holds is the
/// only one: see [`ProvedRoot`].
///
/// # Errors
///
/// As [`krawczyk`].
pub fn krawczyk_region<E, V, J, const N: usize>(
    mid: [f64; N],
    c: [[f64; N]; N],
    value: V,
    jacobian: J,
) -> Result<Option<ProvedRoot<N>>, E>
where
    V: FnMut([Ivl; N]) -> Result<Option<[Ivl; N]>, E>,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    krawczyk_region_refined(mid, c, value, jacobian, |_, _| false)
}

/// As [`krawczyk_region`], with a tighter enclosure available for
/// a Jacobian whose natural image protrudes from its box. Only on
/// such a box, `refine` may narrow the columns in place, returning
/// true if they changed. They must still enclose the derivative
/// over the entire same box. The inclusion test is unchanged.
///
/// # Errors
///
/// As [`krawczyk_region`].
pub fn krawczyk_region_refined<E, V, J, R, const N: usize>(
    mid: [f64; N],
    c: [[f64; N]; N],
    mut value: V,
    jacobian: J,
    refine: R,
) -> Result<Option<ProvedRoot<N>>, E>
where
    R: FnMut([Ivl; N], &mut [[Ivl; N]; N]) -> bool,
    V: FnMut([Ivl; N]) -> Result<Option<[Ivl; N]>, E>,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    let mut jacobian = Enclosure {
        natural: jacobian,
        refine,
    };
    let Some(f) = value(mid.map(Ivl::from))? else {
        return Ok(None);
    };
    let first = first_radius(&mid, &c, &f);
    // One certificate, two widening rules (rf2 ruling, 12-05: refinement, not a retry):
    // 1. every box, under either rule, gets the same Krawczyk test (`K(Y)` strictly inside
    //    `Y`), with no looser terms;
    // 2. the growth is stated and bounded: #15009's rule (`Growth::Every`) first, so every box
    //    it proves is proved as before, to the bit; where its steps end out, widening only
    //    the components that poke out (`Growth::Out`) from the same first step; each at most
    //    `KRAWCZYK_STEPS - 1` steps;
    // 3. the answer is `K(Y) ∩ Y` with `Y` the box the test ran on, so it never leaves that
    //    box; a caller's own range is the caller's to meet (unit test
    //    `an_out_widened_root_stays_in_the_box_it_was_proved_in`).
    let (k, y) = match attempt(&mid, &c, &f, first, &mut jacobian)? {
        Attempt::Proved(p) => return Ok(Some(p)),
        Attempt::Ended => return Ok(None),
        Attempt::Out { k, y } => (k, y),
    };
    let rest = KRAWCZYK_STEPS - 1;
    for growth in [Growth::Every, Growth::Out] {
        let radius = grown(&mid, first, &k, &y, growth);
        match inflate(&mid, &c, &f, radius, growth, rest, &mut jacobian)? {
            Some(Attempt::Proved(p)) => return Ok(Some(p)),
            Some(Attempt::Ended) => return Ok(None),
            Some(Attempt::Out { .. }) | None => {}
        }
    }
    Ok(None)
}

/// The first box's radii about `mid` for the preconditioner `c` and `F(mid)` = `f`: twice
/// Newton's step from the middle, and a little more ([`krawczyk_region`],
/// [`krawczyk_by_component`]).
fn first_radius<const N: usize>(mid: &[f64; N], c: &[[f64; N]; N], f: &[Ivl; N]) -> [f64; N] {
    let times = |row: &[f64; N], x: &[Ivl; N]| {
        row.iter()
            .zip(x)
            .fold(Ivl::from(0.0), |s, (&r, &v)| s + Ivl::from(r) * v)
    };
    let cf: [Ivl; N] = c.map(|row| times(&row, f));
    let mut first = cf.map(|x| 2.0 * x.mag());
    for (r, m) in first.iter_mut().zip(mid) {
        *r = round_up(*r + 1e-12 * (1.0 + m.abs()));
    }
    first
}

/// Krawczyk's test about `mid` widening by component only: from [`krawczyk_region`]'s
/// first box, after each step whose `K` is not strictly inside `Y`, only the radii of the
/// components that poke out grow (to 1.5 times the larger of their own and `K`'s reach
/// from `mid`, and a little more), for at most `steps` steps. The pin's `krawczyk_about`,
/// which the weld foot's chain of boxes up the leg runs (one unknown often settles first,
/// and widening it too spoils the other's contraction). The box proved and the box it ran
/// on, or `None`.
///
/// # Errors
///
/// Those of `value` and `jacobian`.
pub fn krawczyk_by_component<E, V, J, const N: usize>(
    mid: [f64; N],
    c: [[f64; N]; N],
    mut value: V,
    jacobian: J,
    steps: usize,
) -> Result<Option<ProvedRoot<N>>, E>
where
    V: FnMut([Ivl; N]) -> Result<Option<[Ivl; N]>, E>,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    let Some(f) = value(mid.map(Ivl::from))? else {
        return Ok(None);
    };
    let first = first_radius(&mid, &c, &f);
    let mut jacobian = Enclosure {
        natural: jacobian,
        refine: |_: [Ivl; N], _: &mut [[Ivl; N]; N]| false,
    };
    Ok(
        match inflate(&mid, &c, &f, first, Growth::Out, steps, &mut jacobian)? {
            Some(Attempt::Proved(p)) => Some(p),
            Some(Attempt::Ended | Attempt::Out { .. }) | None => None,
        },
    )
}

struct Enclosure<J, R> {
    natural: J,
    refine: R,
}

/// One step of Krawczyk's test ([`krawczyk_region`]).
enum Attempt<const N: usize> {
    /// `K(Y)` strictly inside `Y`.
    Proved(ProvedRoot<N>),
    /// `F′` was not enclosed over `Y`, or a radius was not finite: no widening can help.
    Ended,
    /// `K(Y)` not strictly inside `Y`.
    Out {
        /// `K(Y)`.
        k: [Ivl; N],
        /// `Y`.
        y: [Ivl; N],
    },
}

/// How [`grown`] widens `Y` after a step whose `K` is not strictly inside it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Growth {
    /// Every radius to 1.5 times the larger of its own and `K`'s reach from `mid`, and a
    /// little more (#15009's rule).
    Every,
    /// Only the radii of the components where `K` is not strictly inside `Y`, by the same
    /// rule; the others keep theirs (epsilon-inflation by component).
    Out,
}

/// Krawczyk's test on the box about `mid` of radii `radius` ([`krawczyk_region`]).
///
/// # Errors
///
/// Those of `jacobian`.
fn attempt<E, J, R, const N: usize>(
    mid: &[f64; N],
    c: &[[f64; N]; N],
    f: &[Ivl; N],
    radius: [f64; N],
    jacobian: &mut Enclosure<J, R>,
) -> Result<Attempt<N>, E>
where
    R: FnMut([Ivl; N], &mut [[Ivl; N]; N]) -> bool,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    let mut y = mid.map(Ivl::from);
    for ((yi, &m), &r) in y.iter_mut().zip(mid).zip(&radius) {
        if !r.is_finite() {
            return Ok(Attempt::Ended);
        }
        *yi = Ivl::new(m - r, m + r);
    }
    let Some(mut j) = (jacobian.natural)(y)? else {
        return Ok(Attempt::Ended);
    };
    // the crate's one operator (#15140), in its order: `F′` by rows from the columns given
    let image = |j: &[[Ivl; N]; N]| {
        let rows: [[Ivl; N]; N] = core::array::from_fn(|r| {
            core::array::from_fn(|col| j.get(col).and_then(|cl| cl.get(r)).copied().unwrap_or(ZERO))
        });
        let (cm, _) = contraction(c, &rows);
        k_operator(mid, c, f, &cm, &y)
    };
    let inside = |k: &[Ivl; N]| k.iter().zip(&y).all(|(a, b)| a.lo > b.lo && a.hi < b.hi);
    let mut k = image(&j);
    if !inside(&k) {
        if !(jacobian.refine)(y, &mut j) {
            return Ok(Attempt::Out { k, y });
        }
        k = image(&j);
        if !inside(&k) {
            return Ok(Attempt::Out { k, y });
        }
    }
    let mut out = k;
    for (o, b) in out.iter_mut().zip(&y) {
        *o = Ivl::new(o.lo.max(b.lo), o.hi.min(b.hi));
    }
    Ok(Attempt::Proved(ProvedRoot {
        root: out,
        region: y,
    }))
}

/// The radii after a step from `radius` whose `K` was `k` over `y`, widened by `growth`.
fn grown<const N: usize>(
    mid: &[f64; N],
    mut radius: [f64; N],
    k: &[Ivl; N],
    y: &[Ivl; N],
    growth: Growth,
) -> [f64; N] {
    for (((r, ki), yi), &m) in radius.iter_mut().zip(k).zip(y).zip(mid) {
        if growth == Growth::Out && ki.lo > yi.lo && ki.hi < yi.hi {
            continue;
        }
        let reach = (ki.lo - m).abs().max((ki.hi - m).abs());
        *r = round_up(1.5 * reach.max(*r) + 1e-12 * (1.0 + m.abs()));
    }
    radius
}

/// [`attempt`] from `radius`, widened by `growth` after each step that is out, for at most
/// `steps` steps: the step that proved or ended, the last step where all were out, or
/// `None` for no steps.
///
/// # Errors
///
/// Those of `jacobian`.
fn inflate<E, J, R, const N: usize>(
    mid: &[f64; N],
    c: &[[f64; N]; N],
    f: &[Ivl; N],
    mut radius: [f64; N],
    growth: Growth,
    steps: usize,
    jacobian: &mut Enclosure<J, R>,
) -> Result<Option<Attempt<N>>, E>
where
    R: FnMut([Ivl; N], &mut [[Ivl; N]; N]) -> bool,
    J: FnMut([Ivl; N]) -> Result<Option<[[Ivl; N]; N]>, E>,
{
    let mut last = None;
    for _ in 0..steps {
        match attempt(mid, c, f, radius, jacobian)? {
            Attempt::Out { k, y } => {
                radius = grown(mid, radius, &k, &y, growth);
                last = Some(Attempt::Out { k, y });
            }
            done => return Ok(Some(done)),
        }
    }
    Ok(last)
}

/// The contraction of Krawczyk's operator for the preconditioner `y` (rows) and `F′` over a
/// box `jac` (rows: `jac[k][j]` the `k`th equation's partial in the `j`th unknown):
/// `C = I − Y F′`, each `C_ij` formed from `δ_ij` by subtracting `y_ik F′_kj` in `k`'s
/// order, and `q = max_i Σ_j |C_ij|`, each row's sum rounded up as it grows. The fork's
/// order (`sm_GnEncloseOver`), shared with [`k_operator`] (tangency-labs/solidcraft#15140).
/// Over Taylor models, `q` is taken over their ranges ([`KNumber::hull`]).
pub fn contraction<T: KNumber, const N: usize>(
    y: &[[f64; N]; N],
    jac: &[[T; N]; N],
) -> ([[T; N]; N], f64) {
    let mut cm = [[T::lift(0.0); N]; N];
    let mut q = 0.0_f64;
    for (i, (yi, ci)) in y.iter().zip(cm.iter_mut()).enumerate() {
        let mut row = 0.0_f64;
        for (j, cij) in ci.iter_mut().enumerate() {
            let mut c = T::lift(if i == j { 1.0 } else { 0.0 });
            for (&yik, jk) in yi.iter().zip(jac) {
                // never read: `j < N` and every row of `jac` holds N entries
                let jkj = jk.get(j).copied().unwrap_or_else(|| T::lift(0.0));
                c = c - jkj.scaled(yik);
            }
            *cij = c;
            row = round_up(row + mag_or_nan(c.hull()));
        }
        q = worst(q, row);
    }
    (cm, q)
}

/// `|x|`, or NaN where either end of `x` is NaN: [`Ivl::mag`] keeps a NaN only at its low
/// end, so an entry with no bound must not read as a bounded one (row PF2066).
fn mag_or_nan(x: Ivl) -> f64 {
    if x.lo.is_nan() || x.hi.is_nan() {
        f64::NAN
    } else {
        x.mag()
    }
}

/// The larger of the norm so far `q` and a row's sum, NaN once either is: `cmax` keeps a NaN
/// only on its left, so a NaN row after a finite one would be dropped and a contraction with
/// an unbounded row could read as proved (row PF2066). A NaN `q` fails every `q < 1` test.
fn worst(q: f64, row: f64) -> f64 {
    if q.is_nan() || row.is_nan() {
        f64::NAN
    } else {
        cmax(q, row)
    }
}

/// The column scales of a Jacobian `jm` (rows: equations, columns: unknowns): `d_j = 1 /
/// max_k |jm_kj|`, the step in unknown `j` that moves the system by about one unit
/// (tangency-labs/solidcraft#13692). `None` where an entry is not finite, or a scale is not
/// a positive normal number (a zero column).
pub fn column_scales<const N: usize>(jm: &[[f64; N]; N]) -> Option<[f64; N]> {
    let mut d = [0.0_f64; N];
    for (j, dj) in d.iter_mut().enumerate() {
        let mut big = 0.0_f64;
        for row in jm {
            let v = row.get(j).copied().unwrap_or(f64::NAN).abs();
            if !v.is_finite() {
                return None;
            }
            big = cmax(big, v);
        }
        let scale = 1.0 / big;
        if !(scale.is_normal() && scale > 0.0) {
            return None;
        }
        *dj = scale;
    }
    Some(d)
}

/// An upper bound on the norm of `C` induced by the scaled maximum norm `|x|_d = max_i
/// |x_i| / d_i` (every `d_i` positive): `max_i sum_j |C_ij| d_j / d_i`, each ratio, product
/// and sum rounded up (tangency-labs/solidcraft#13692). Krawczyk's theorem holds in any
/// norm [Moore 1977; Neumaier 1990]: with this bound below 1, `I - C` is invertible,
/// the root in a box that `K` maps inside itself is unique, and `x = b + C x` has `|x|_d
/// <= |b|_d / (1 - q)`.
pub fn scaled_contraction<T: KNumber, const N: usize>(c: &[[T; N]; N], d: &[f64; N]) -> f64 {
    let mut q = 0.0_f64;
    for (ci, &di) in c.iter().zip(d) {
        let mut row = 0.0_f64;
        for (cij, &dj) in ci.iter().zip(d) {
            row = round_up(row + round_up(mag_or_nan(cij.hull()) * round_up(dj / di)));
        }
        q = worst(q, row);
    }
    q
}

/// [`contraction`], with the norm its `q` is taken in (tangency-labs/solidcraft#13692):
/// the maximum norm (`None`, bit for bit [`contraction`]'s) where that is below 1; else
/// the maximum norm scaled by the columns of `jm` (the Jacobian the preconditioner `y`
/// inverts; [`column_scales`], `Some(d)`) where that is smaller. The unknowns of one system
/// can be on very different scales (a torus's parameter normalised to a whole turn of a
/// 1100 mm circle beside a plane's in millimetres): the plain row sums of `C` then add an
/// entry in millimetres per turn to one in turns per turn, and come out over 1 however
/// narrow the box, while `C` contracts by far less than 1 in the norm that weighs each
/// unknown by its own scale. Both are norms, so either proves the theorem; a caller bounds
/// `x = b + C x` in the norm `q` was taken in ([`radii_in`]).
pub fn contraction_in<T: KNumber, const N: usize>(
    y: &[[f64; N]; N],
    jac: &[[T; N]; N],
    jm: &[[f64; N]; N],
) -> ([[T; N]; N], f64, Option<[f64; N]>) {
    let (cm, q) = contraction(y, jac);
    if q < 1.0 {
        return (cm, q, None);
    }
    let Some(d) = column_scales(jm) else {
        return (cm, q, None);
    };
    let qd = scaled_contraction(&cm, &d);
    if qd < q {
        (cm, qd, Some(d))
    } else {
        (cm, q, None)
    }
}

/// Radii `r_j >= |x_j|` for the solution of `x = b + C x`, from `b_mag[i] >= |b_i|` and
/// `gap <= 1 - q`, `q` the norm of `C` in the norm [`contraction_in`] gave (`scales`): in
/// the maximum norm (`None`) every radius is `max_i |b_i| / gap`, the certificate's and the
/// tube's bound as before; in the scaled one `r_j = d_j max_i (|b_i| / d_i) / gap`. Every
/// operation is rounded up.
pub fn radii_in<const N: usize>(b_mag: &[f64; N], gap: f64, scales: Option<&[f64; N]>) -> [f64; N] {
    match scales {
        None => {
            let mut rho = 0.0_f64;
            for &b in b_mag {
                rho = cmax(rho, b);
            }
            [round_up(rho / gap); N]
        }
        Some(d) => {
            let mut rho = 0.0_f64;
            for (&b, &di) in b_mag.iter().zip(d) {
                rho = cmax(rho, round_up(b / di));
            }
            let rho = round_up(rho / gap);
            d.map(|dj| round_up(rho * dj))
        }
    }
}

/// `start_i − Σ_j y_ij g_j`, each term subtracted from `start_i` in `j`'s order: the first
/// sum of Krawczyk's operator ([`k_operator`] from `mid`; the feet's tube from 0, `−Y G`).
pub fn start_minus_y<T: KNumber, const N: usize>(
    start: [T; N],
    y: &[[f64; N]; N],
    g: &[T; N],
) -> [T; N] {
    let mut out = start;
    for (o, yi) in out.iter_mut().zip(y) {
        for (&yij, &gj) in yi.iter().zip(g) {
            *o = *o - gj.scaled(yij);
        }
    }
    out
}

/// `start_i + Σ_j c_ij delta_j`, each term added to `start_i` in `j`'s order: the second
/// sum of Krawczyk's operator ([`k_operator`] with `delta = x − mid`; the feet's tube with
/// its radii `[−r_j, r_j]`, and its coefficients' iteration and defect).
pub fn plus_c_times<T: Ring, const N: usize>(
    start: [T; N],
    c: &[[T; N]; N],
    delta: &[T; N],
) -> [T; N] {
    let mut out = start;
    for (o, ci) in out.iter_mut().zip(c) {
        for (&cij, &dj) in ci.iter().zip(delta) {
            *o = *o + cij * dj;
        }
    }
    out
}

/// Krawczyk's operator over the box `x` about `mid`: `K_i = mid_i − Σ_j y_ij g_j + Σ_j
/// c_ij (x_j − mid_j)`, from `mid_i`, each term subtracted then added in `j`'s order (the
/// fork's `sm_GnEncloseOver`), `g` the system at the point `mid`, `c` the [`contraction`] for
/// `y`. A box `x` with `K` strictly inside it holds a root of the system (module docs); each
/// caller keeps its own centre, first box, preconditioner and widening, and a caller whose
/// proof needs `q < 1` tests it itself (tangency-labs/solidcraft#15140). It is
/// [`plus_c_times`] after [`start_minus_y`] from `mid`, with `delta = x − mid`.
pub fn k_operator<const N: usize>(
    mid: &[f64; N],
    y: &[[f64; N]; N],
    g: &[Ivl; N],
    c: &[[Ivl; N]; N],
    x: &[Ivl; N],
) -> [Ivl; N] {
    let mut delta = *x;
    for (dj, &mj) in delta.iter_mut().zip(mid) {
        *dj = *dj - Ivl::from(mj);
    }
    plus_c_times(start_minus_y(mid.map(Ivl::from), y, g), c, &delta)
}

/// `F` at a point and its columns there, as numbers ([`newton`]).
pub type Linearised<const N: usize> = Option<([f64; N], [[f64; N]; N])>;

/// A square matrix, given by columns, that [`newton`] and its callers invert: the 1 × 1, 2 × 2,
/// 3 × 3 and 4 × 4 in closed form, the 6 × 6 by elimination.
pub trait Invert: Sized {
    /// The inverse (rows) of the matrix of columns `self`, `None` where it is singular
    /// in floating point.
    fn inverse_of_columns(&self) -> Option<Self>;
}

impl Invert for [[f64; 0]; 0] {
    /// Nothing to invert: a search of no unknowns is at its answer.
    fn inverse_of_columns(&self) -> Option<Self> {
        Some([])
    }
}

impl Invert for [[f64; 1]; 1] {
    /// The reciprocal.
    fn inverse_of_columns(&self) -> Option<Self> {
        let [[a]] = *self;
        let inv = 1.0 / a;
        (a != 0.0 && inv.is_finite()).then_some([[inv]])
    }
}

impl Invert for [[f64; 2]; 2] {
    /// Cramer's rule.
    fn inverse_of_columns(&self) -> Option<Self> {
        let [[a, c], [b, d]] = *self;
        let det = a * d - b * c;
        if !(det.is_finite() && det != 0.0) {
            return None;
        }
        let inv = [[d / det, -b / det], [-c / det, a / det]];
        inv.iter().flatten().all(|x| x.is_finite()).then_some(inv)
    }
}

impl Invert for [[f64; 3]; 3] {
    /// [`inverse3`] of the columns.
    fn inverse_of_columns(&self) -> Option<Self> {
        inverse3(self.map(|[x, y, z]| Vec3::new(x, y, z)))
    }
}

impl Invert for [[f64; 4]; 4] {
    /// [`inverse4`] of the transpose.
    fn inverse_of_columns(&self) -> Option<Self> {
        let mut rows = [[0.0_f64; 4]; 4];
        for (jj, col) in self.iter().enumerate() {
            for (row, &x) in rows.iter_mut().zip(col) {
                if let Some(r) = row.get_mut(jj) {
                    *r = x;
                }
            }
        }
        let inv = inverse4(&rows).ok()?;
        inv.iter().flatten().all(|x| x.is_finite()).then_some(inv)
    }
}

impl Invert for [[f64; 6]; 6] {
    /// [`gauss_jordan`] of the transpose.
    fn inverse_of_columns(&self) -> Option<Self> {
        let mut rows = [[0.0_f64; 6]; 6];
        for (jj, col) in self.iter().enumerate() {
            for (row, &x) in rows.iter_mut().zip(col) {
                if let Some(r) = row.get_mut(jj) {
                    *r = x;
                }
            }
        }
        gauss_jordan(rows)
    }
}

/// The inverse of the matrix of rows `a` by Gauss-Jordan elimination with partial pivoting,
/// `None` where a pivot is zero or not finite, or the inverse is not finite.
fn gauss_jordan<const N: usize>(mut a: [[f64; N]; N]) -> Option<[[f64; N]; N]> {
    let mut inv = [[0.0_f64; N]; N];
    for (k, row) in inv.iter_mut().enumerate() {
        *row.get_mut(k)? = 1.0;
    }
    let at = |a: &[[f64; N]; N], i: usize, k: usize| a.get(i).and_then(|r| r.get(k)).copied();
    for k in 0..N {
        let p = (k..N).max_by(|&i, &j| {
            let (x, y) = (at(&a, i, k).unwrap_or(0.0), at(&a, j, k).unwrap_or(0.0));
            x.abs().total_cmp(&y.abs())
        })?;
        a.swap(k, p);
        inv.swap(k, p);
        let pivot = at(&a, k, k)?;
        if !(pivot.is_finite() && pivot != 0.0) {
            return None;
        }
        let ak = a.get(k)?.map(|x| x / pivot);
        let ik = inv.get(k)?.map(|x| x / pivot);
        *a.get_mut(k)? = ak;
        *inv.get_mut(k)? = ik;
        for i in (0..N).filter(|&i| i != k) {
            let f = at(&a, i, k)?;
            if f == 0.0 {
                continue;
            }
            for (x, y) in a.get_mut(i)?.iter_mut().zip(ak) {
                *x -= f * y;
            }
            for (x, y) in inv.get_mut(i)?.iter_mut().zip(ik) {
                *x -= f * y;
            }
        }
    }
    inv.iter().flatten().all(|x| x.is_finite()).then_some(inv)
}

/// Newton's root of `F` from `start` (`at` gives `F` and its columns there, inverted by
/// [`Invert`]): the root, or `None` where a step is not defined or the steps do not settle.
/// Settled as #15009 settles it, [`Settle::Step`].
///
/// # Errors
///
/// Those of `at`.
pub fn newton<E, F, const N: usize>(start: [f64; N], at: F) -> Result<Option<[f64; N]>, E>
where
    F: FnMut([f64; N]) -> Result<Linearised<N>, E>,
    [[f64; N]; N]: Invert,
{
    newton_until(start, Settle::Step, at)
}

/// When [`newton_until`] has settled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Settle {
    /// The step no longer shrinks (#15009's rule, [`newton`]'s). From a start where Newton's
    /// second step is longer than its first, as it is on its way in from a box's middle to a
    /// root the box straddles, it stops after one step, far from the root.
    Step,
    /// The step no longer shrinks and neither does `F` (its largest component): only at the
    /// rounding of `F`, where neither falls any more. A step that grows while `F` falls is
    /// Newton on its way in, and goes on (still at most [`NEWTON_STEPS`] steps).
    Residual,
    /// As [`Settle::Residual`], and also after a step so much shorter than the one before it that
    /// the next, shorter by as much again, would be under the rounding of the unknowns: near a root
    /// Newton's steps fall ever faster, so what is left there is less than that. No step is counted
    /// on to fall by more than [`FASTEST_FALL`]. The step is taken and the point it ends at is not
    /// read.
    Falling,
}

/// The most [`Settle::Falling`] counts on one step to be shorter than the last: an `F'` that is only
/// near `F`'s own (a length's by quadrature is off by 3e-5 on a section turned by 2 rad) has steps
/// that fall by what it is off by, however fast they fell before.
const FASTEST_FALL: f64 = 1e-4;

/// Newton's root of `F` from `start`, as [`newton`], settled by `settle`.
///
/// # Errors
///
/// Those of `at`.
pub fn newton_until<E, F, const N: usize>(
    start: [f64; N],
    settle: Settle,
    mut at: F,
) -> Result<Option<[f64; N]>, E>
where
    F: FnMut([f64; N]) -> Result<Linearised<N>, E>,
    [[f64; N]; N]: Invert,
{
    newton_back(start, settle, 0, |y| Ok(at(y)?.map(|(f, j)| (f, j, 0))))
}

/// The halvings of one step of [`newton_in_systems`] whose end has no value: to a millionth of it.
const NEWTON_HALVINGS: u32 = 20;

/// [`newton_until`] where `at` also names the system of equations it linearises at each
/// iterate (row PF5703, t2 1218zzHD: a held chamfer's station picks the distances' or the
/// taper's equations per iterate). The settling test compares a step and a residual only with
/// the previous ones of the same system: at a change the new system's first correction and
/// residual may well exceed the old system's last, and the test would return the iterate
/// before taking that correction. Every change restarts the test (t2 1218zzHO: residuals of
/// unlike systems say nothing about settling); the allowance of [`NEWTON_STEPS`] steps and the
/// zero step's stop bound it, as they bound one system's. With one system throughout, and a value
/// at every iterate, it is [`newton_until`], step for step.
///
/// An iterate `at` has no value at ends a step too long, from a start the Jacobian is nearly
/// singular at (row `PF1992`: a held chamfer's foot carried 400 mm round a cylinder of radius 10,
/// where the plane's section has no length to it): the step is halved until its end has one, at
/// most [`NEWTON_HALVINGS`] times. `None` where `start` itself has none.
///
/// # Errors
///
/// Those of `at`.
pub fn newton_in_systems<E, F, const N: usize>(
    start: [f64; N],
    settle: Settle,
    at: F,
) -> Result<Option<[f64; N]>, E>
where
    F: FnMut([f64; N]) -> Result<Option<([f64; N], [[f64; N]; N], u8)>, E>,
    [[f64; N]; N]: Invert,
{
    newton_back(start, settle, NEWTON_HALVINGS, at)
}

/// [`newton_in_systems`], a step halved at most `halvings` times.
///
/// At the rounding of `F` the step and the residual may fall by turns, and the iterates go round a few
/// neighbouring points for all the steps there are ([`Settle::Residual`]). What follows an iterate
/// depends on it and on the one before it alone, `at` being a function of where it is asked: where those
/// two come again so does all that came after them, and the iterate the last step ends on is given at
/// once, the same to the bit. A held chamfer's station reads two sections along its surfaces at each
/// iterate, and spent its whole allowance of work so, at a root it had after three (row PF10048).
fn newton_back<E, F, const N: usize>(
    start: [f64; N],
    settle: Settle,
    halvings: u32,
    mut at: F,
) -> Result<Option<[f64; N]>, E>
where
    F: FnMut([f64; N]) -> Result<Option<([f64; N], [[f64; N]; N], u8)>, E>,
    [[f64; N]; N]: Invert,
{
    let mut y = start;
    let mut last = f64::INFINITY;
    let mut last_f = f64::INFINITY;
    let mut system = None;
    // the iterate before `y`
    let mut from = None;
    // the iterates so far, and the first of them no step was halved at or after
    let (mut seen, mut whole) = ([start; NEWTON_STEPS], 0);
    let same =
        |a: &[f64; N], b: &[f64; N]| a.iter().zip(b).all(|(a, b)| a.to_bits() == b.to_bits());
    for k in 0..NEWTON_STEPS {
        if let Some(slot) = seen.get_mut(k) {
            *slot = y;
        }
        // perf: at most 780 pairs of iterates compared, most of them by one number; it saves the readings
        // of `F` of every step after the first round
        let so_far = seen.get(whole..=k).unwrap_or_default();
        if let [before @ .., a, b] = so_far
            && let Some(i) = (so_far.windows(2).take(before.len()))
                .position(|w| matches!(w, [x, z] if same(x, a) && same(z, b)))
        {
            // the pair at `i` is the pair at `before.len()`: `round` steps lead from one to the other
            let round = before.len() - i;
            let left = NEWTON_STEPS - (whole + i + 1);
            return Ok(so_far.get(i + 1 + left % round).copied());
        }
        let mut read = at(y)?;
        if let Some(from) = from {
            let from: [f64; N] = from;
            for _ in 0..halvings {
                if read.is_some() {
                    break;
                }
                for (to, back) in y.iter_mut().zip(from) {
                    *to = 0.5 * (*to + back);
                }
                read = at(y)?;
                whole = k + 1;
            }
        }
        let Some((f, j, now)) = read else {
            return Ok(None);
        };
        if system.is_some_and(|was| was != now) {
            last = f64::INFINITY;
            last_f = f64::INFINITY;
        }
        system = Some(now);
        let Some(c) = j.inverse_of_columns() else {
            return Ok(None);
        };
        let mut size = 0.0_f64;
        let mut next = y;
        for (yi, row) in next.iter_mut().zip(&c) {
            let step: f64 = row.iter().zip(&f).map(|(r, x)| r * x).sum();
            if !step.is_finite() {
                return Ok(None);
            }
            size = size.max(step.abs());
            *yi -= step;
        }
        let size_f = f.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        // settled: the step no longer shrinks, at the rounding of `F` wherever the part
        // lies (no stop relative to `y`, which a part far from the origin never meets)
        let stalls = match settle {
            Settle::Step => true,
            Settle::Residual | Settle::Falling => size_f >= last_f,
        };
        if size == 0.0 || (size >= last && stalls) {
            return Ok(Some(y));
        }
        if settle == Settle::Falling && last.is_finite() {
            let far = y.iter().fold(1.0_f64, |m, x| m.max(x.abs()));
            if size * (size / last).max(FASTEST_FALL) <= 0.25 * f64::EPSILON * far {
                return Ok(Some(next));
            }
        }
        from = Some(y);
        y = next;
        last = size;
        last_f = size_f;
    }
    // a start only: Krawczyk's box decides whether a root is near
    Ok(y.iter().all(|x| x.is_finite()).then_some(y))
}

/// `smos_Max(a, b)`: `(a > b) ? a : b`.
#[inline]
fn smax(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

/// `A` with `W - 4` right-hand sides beside it, reduced in place to the upper triangle by
/// Gaussian elimination with partial pivoting (`sm_Solve4`'s forward pass, on every
/// right-hand side at once: each column is reduced by the same multipliers in the same
/// order as one solve reduces its own, so each is bit for bit that solve's).
///
/// # Errors
///
/// [`NumFailure::Singular`] where a pivot is at most `1e-13` of A's largest entry.
fn eliminate4<const W: usize>(a: &mut [[f64; W]; 4]) -> Result<(), NumError> {
    let mut scale = 0.0_f64;
    for row in a.iter() {
        for &x in row.iter().take(4) {
            scale = smax(scale, x.abs());
        }
    }
    let at = |a: &[[f64; W]; 4], i: usize, j: usize| {
        a.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0)
    };
    for c in 0..4 {
        let mut p = c;
        for r in (c + 1)..4 {
            if at(a, r, c).abs() > at(a, p, c).abs() {
                p = r;
            }
        }
        let pivot = at(a, p, c).abs();
        let regular = pivot > 1.0e-13 * scale;
        if !regular {
            // "the blend's system is singular at a station (its faces' normals agree there)"
            return Err(NumError::failed(
                OP,
                NumFailure::Singular { measure: pivot },
            ));
        }
        a.swap(c, p);
        let Some(&top) = a.get(c) else {
            continue;
        };
        let lead = top.get(c).copied().unwrap_or(0.0);
        for row in a.iter_mut().skip(c + 1) {
            let m = row.get(c).copied().unwrap_or(0.0) / lead;
            for (x, &y) in row.iter_mut().zip(&top).skip(c) {
                *x -= m * y;
            }
        }
    }
    Ok(())
}

/// The solution of the upper triangle `a` (from [`eliminate4`]) for its right-hand side in
/// column `4 + k`, by back substitution.
fn back4<const W: usize>(a: &[[f64; W]; 4], k: usize) -> [f64; 4] {
    let mut y = [0.0_f64; 4];
    for c in (0..4).rev() {
        let Some(row) = a.get(c) else {
            continue;
        };
        let mut v = row.get(4 + k).copied().unwrap_or(0.0);
        for (x, yj) in row.iter().zip(&y).take(4).skip(c + 1) {
            v -= x * yj;
        }
        if let Some(yc) = y.get_mut(c) {
            *yc = v / row.get(c).copied().unwrap_or(0.0);
        }
    }
    y
}

/// `sm_Solve4`: solves `A y = b`, 4 x 4, by Gaussian elimination with partial pivoting.
///
/// # Errors
///
/// [`NumFailure::Singular`] (upstream `SM_ERR`) where a pivot is at most `1e-13` of A's
/// largest entry ("the blend's system is singular at a station (its faces' normals agree
/// there)").
pub fn solve4(ca: &[[f64; 4]; 4], cb: &[f64; 4]) -> Result<[f64; 4], NumError> {
    // a[i][j], a[i][4] = b[i]
    let mut a = [[0.0_f64; 5]; 4];
    for ((row, ar), &b) in a.iter_mut().zip(ca).zip(cb) {
        for (x, &y) in row.iter_mut().zip(ar) {
            *x = y;
        }
        if let Some(x) = row.get_mut(4) {
            *x = b;
        }
    }
    eliminate4(&mut a)?;
    Ok(back4(&a, 0))
}

/// `sm_Inverse4`: the inverse of a 4 x 4 matrix (the preconditioner; any approximation
/// will do), column by column as [`solve4`] solves each: one elimination carries the four
/// unit columns together (row `PF3955`: four solves, each with two heap matrices, were 9%
/// of a fillet under Sample), bit for bit the four solves.
///
/// # Errors
///
/// Those of [`solve4`] (a singular matrix).
pub fn inverse4(a: &[[f64; 4]; 4]) -> Result<[[f64; 4]; 4], NumError> {
    let mut m = [[0.0_f64; 8]; 4];
    for (i, (row, ar)) in m.iter_mut().zip(a).enumerate() {
        for (x, &y) in row.iter_mut().zip(ar) {
            *x = y;
        }
        if let Some(x) = row.get_mut(4 + i) {
            *x = 1.0;
        }
    }
    eliminate4(&mut m)?;
    let mut y = [[0.0_f64; 4]; 4];
    for j in 0..4 {
        let col = back4(&m, j);
        for (row, &c) in y.iter_mut().zip(&col) {
            if let Some(x) = row.get_mut(j) {
                *x = c;
            }
        }
    }
    Ok(y)
}

#[cfg(test)]
mod tests {
    //! Closed forms of the one operator (#15140): `x² − 2` has its root √2 bracketed;
    //! over `[2, 3]` its operator lies wholly below the box, so the box holds no root; a
    //! singular Jacobian has no inverse, and Newton refuses it.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

    use super::*;
    use scx_num::interval::round_down;

    #[test]
    fn refine_only_a_protruding_image() {
        for wide in [false, true] {
            let mut calls = 0;
            let root = krawczyk_region_refined(
                [0.],
                [[1.]],
                |_| Ok::<_, ()>(Some([Ivl::from(0.)])),
                |_| {
                    Ok(Some([[if wide {
                        Ivl::new(-1., 3.)
                    } else {
                        Ivl::from(1.)
                    }]]))
                },
                |_, cols| {
                    calls += 1;
                    cols[0][0] = Ivl::from(1.);
                    true
                },
            )
            .unwrap()
            .unwrap();
            assert_eq!(calls, usize::from(wide));
            assert!(root.root[0].lo <= 0. && root.root[0].hi >= 0.);
        }
    }

    /// The pin's `Result`, over the layer-0 error.
    type Result<T> = core::result::Result<T, NumError>;

    /// `x² − 2` at a point box.
    fn value(x: [Ivl; 1]) -> [Ivl; 1] {
        [x[0] * x[0] - Ivl::from(2.0)]
    }

    /// Its derivative `2x` over a box, as columns.
    fn jacobian(x: [Ivl; 1]) -> [[Ivl; 1]; 1] {
        [[Ivl::from(2.0) * x[0]]]
    }

    #[test]
    fn the_root_of_x_squared_minus_two_is_proved_in_a_box_about_root_two() {
        let mid = core::f64::consts::SQRT_2;
        let c = [[1.0 / (2.0 * mid)]];
        let f = |x| -> Result<Option<[Ivl; 1]>> { Ok(Some(value(x))) };
        let j = |x| -> Result<Option<[[Ivl; 1]; 1]>> { Ok(Some(jacobian(x))) };
        let b = krawczyk([mid], c, &f, &j).unwrap().unwrap()[0];
        // the box holds √2 (its square brackets 2) and is no wider than the first box
        assert!(b.lo * b.lo < 2.0 && 2.0 < b.hi * b.hi, "{b:?}");
        assert!(b.hi - b.lo < 1e-10, "{b:?}");
    }

    #[test]
    fn a_box_whose_operator_lies_outside_it_holds_no_root() {
        // over X = [2, 3] about 2.5, with y = 1 / (2 · 2.5): C = 1 − y [4, 6] = [−0.2, 0.2],
        // q = 0.2, and K = 2.5 − y · 4.25 + C · [−0.5, 0.5] = [1.55, 1.75], below X
        let (mid, y) = ([2.5], [[0.2]]);
        let x = [Ivl::new(2.0, 3.0)];
        let (c, q) = contraction(&y, &jacobian(x));
        // the closed forms, to the operations' outward rounding
        let near = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(near(c[0][0].lo, -0.2) && near(c[0][0].hi, 0.2), "{c:?}");
        assert!(near(q, 0.2), "{q}");
        let g = value([Ivl::from(2.5)]);
        let k = k_operator(&mid, &y, &g, &c, &x)[0];
        assert!(near(k.lo, 1.55) && near(k.hi, 1.75), "{k:?}");
        // K misses X: by Krawczyk's theorem every root in X lies in K ∩ X, which is empty
        assert!(k.hi < x[0].lo);
    }

    #[test]
    fn a_singular_jacobian_has_no_inverse_and_newton_refuses_it() {
        assert_eq!([[1.0, 2.0], [2.0, 4.0]].inverse_of_columns(), None);
        assert_eq!(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]].inverse_of_columns(),
            None
        );
        // F(x, y) = (x + y − 1, 2x + 2y − 2): its Jacobian's columns are dependent everywhere
        let at = |p: [f64; 2]| -> Result<Linearised<2>> {
            Ok(Some((
                [p[0] + p[1] - 1.0, 2.0 * p[0] + 2.0 * p[1] - 2.0],
                [[1.0, 2.0], [1.0, 2.0]],
            )))
        };
        assert_eq!(newton([0.0, 0.0], at).unwrap(), None);
    }

    /// `F = (x³ − 2x − 7/4, y − 1)` from `(0, 0)`: Newton's steps in `x` are 0.875, then
    /// 2.26 (past the flat of the cubic) while `|F|` falls from 1.75 to 0.67, then they
    /// shrink to the root `x ≈ 1.7346`. [`newton`] (`Settle::Step`) stops where the step
    /// first grows, at `(−0.875, 1)`; [`Settle::Residual`] goes on while `F` falls and reaches
    /// the root to the rounding of `F` (PF2709).
    #[test]
    fn newton_goes_on_past_a_longer_step_while_f_still_falls() {
        let at = |p: [f64; 2]| -> Result<Linearised<2>> {
            let x = p[0];
            Ok(Some((
                [x * x * x - 2.0 * x - 1.75, p[1] - 1.0],
                [[3.0 * x * x - 2.0, 0.0], [0.0, 1.0]],
            )))
        };
        let f = |p: [f64; 2]| (p[0] * p[0] * p[0] - 2.0 * p[0] - 1.75).abs();
        let short = newton([0.0, 0.0], at).unwrap().unwrap();
        assert_eq!(short, [-0.875, 1.0]);
        assert!(f(short) > 0.5, "{short:?}");
        let root = newton_until([0.0, 0.0], Settle::Residual, at)
            .unwrap()
            .unwrap();
        assert!(f(root) < 1e-14, "{root:?}");
        assert!(
            (root[0] - 1.734_610_113_373_037_8).abs() < 1e-14,
            "{root:?}"
        );
        assert_eq!(root[1], 1.0);
        // where the steps shrink from the start, both reach the root
        for settle in [Settle::Step, Settle::Residual] {
            let near = newton_until([1.7, 1.0], settle, at).unwrap().unwrap();
            assert!(f(near) < 1e-14, "{settle:?} {near:?}");
        }
    }

    /// `F = x² − 2` from 1.5: [`Settle::Falling`] ends where [`Settle::Residual`] does, to the last
    /// place, without the readings at the root itself; on a triple root, where each step is two
    /// thirds of the last, it goes as far as [`Settle::Residual`].
    #[test]
    fn newton_stops_where_the_next_step_is_under_rounding() {
        let run = |settle: Settle, start: f64, cubed: bool| {
            let mut reads = 0;
            let root = newton_until([start], settle, |[x]: [f64; 1]| {
                reads += 1;
                let y = x - 1.0;
                let (f, d) = if cubed {
                    (y * y * y, 3.0 * y * y)
                } else {
                    (x * x - 2.0, 2.0 * x)
                };
                Ok::<_, ()>(Some(([f], [[d]])))
            });
            (root.unwrap().unwrap()[0], reads)
        };
        let (far, all) = run(Settle::Residual, 1.5, false);
        let (near, fewer) = run(Settle::Falling, 1.5, false);
        assert!((near - core::f64::consts::SQRT_2).abs() <= f64::EPSILON);
        assert!((near - far).abs() <= f64::EPSILON, "{near} {far}");
        assert!(fewer < all, "{fewer} {all}");
        let (far, _) = run(Settle::Residual, 1.5, true);
        let (near, _) = run(Settle::Falling, 1.5, true);
        assert!((near - 1.0).abs() < 1e-7 && (far - 1.0).abs() < 1e-7);
    }

    /// `F = (x − y², y)` about `(1e-4, 1e-2)`, preconditioned by `F′`'s inverse there: its
    /// root `(0, 0)`, and the partial `∂F₀/∂y = −2y` passes through 0 in every box round it.
    #[allow(clippy::type_complexity)] // the closures' types
    fn coupled() -> (
        [f64; 2],
        [[f64; 2]; 2],
        impl Fn([Ivl; 2]) -> core::result::Result<Option<[Ivl; 2]>, ()> + Copy,
        impl Fn([Ivl; 2]) -> core::result::Result<Option<[[Ivl; 2]; 2]>, ()> + Copy,
    ) {
        let mid = [1e-4, 1e-2];
        let c = [[1.0, 2.0 * mid[1]], [0.0, 1.0]];
        let value = |x: [Ivl; 2]| Ok(Some([x[0] - x[1] * x[1], x[1]]));
        let jacobian = |x: [Ivl; 2]| {
            Ok(Some([
                [Ivl::from(1.0), Ivl::from(0.0)],
                [Ivl::from(-2.0) * x[1], Ivl::from(1.0)],
            ]))
        };
        (mid, c, value, jacobian)
    }

    /// Widening every radius never closes on [`coupled`]: `K`'s first component grows with
    /// `y`'s radius squared, faster than its own radius. Widening only the component that
    /// pokes out proves the root, unique in the region.
    #[test]
    fn widening_only_what_pokes_out_proves_a_coupled_root() {
        let (mid, c, value, jacobian) = coupled();
        let f = value(mid.map(Ivl::from)).unwrap().unwrap();
        let mut first = [0.0; 2];
        let cf = [f[0] + Ivl::from(c[0][1]) * f[1], f[1]];
        for ((r, x), m) in first.iter_mut().zip(cf).zip(mid) {
            *r = round_up(2.0 * x.mag() + 1e-12 * (1.0 + m.abs()));
        }
        let every = inflate(
            &mid,
            &c,
            &f,
            first,
            Growth::Every,
            KRAWCZYK_STEPS,
            &mut Enclosure {
                natural: jacobian,
                refine: |_: [Ivl; 2], _: &mut [[Ivl; 2]; 2]| false,
            },
        );
        assert!(matches!(every, Ok(Some(Attempt::Out { .. }))));
        let p = krawczyk_region(mid, c, value, jacobian).unwrap().unwrap();
        for (b, r) in p.root.iter().zip(&p.region) {
            assert!(
                b.lo <= 0.0 && 0.0 <= b.hi && r.lo < b.lo && b.hi < r.hi,
                "{p:?}"
            );
        }
    }

    /// The root [`Growth::Out`] proves lies in the box the test ran on (`root` within
    /// `region`, the region about `mid`), for [`krawczyk`] as for [`krawczyk_region`]: the
    /// second widening rule never answers outside the box it proved.
    #[test]
    fn an_out_widened_root_stays_in_the_box_it_was_proved_in() {
        let (mid, c, value, jacobian) = coupled();
        let p = krawczyk_region(mid, c, value, jacobian).unwrap().unwrap();
        let (mid, c, value, jacobian) = coupled();
        let root = krawczyk(mid, c, value, jacobian).unwrap().unwrap();
        assert_eq!(root, p.root);
        for ((b, r), m) in p.root.iter().zip(&p.region).zip(mid) {
            assert!(r.lo <= b.lo && b.hi <= r.hi, "{p:?}");
            assert!(r.lo <= m && m <= r.hi, "{p:?}");
        }
    }

    /// Widening by component alone ([`krawczyk_by_component`]) proves [`coupled`]'s root
    /// too, inside its region; with one step, the first box, it is not proved.
    #[test]
    fn widening_by_component_alone_proves_a_coupled_root() {
        let (mid, c, value, jacobian) = coupled();
        let p = krawczyk_by_component(mid, c, value, jacobian, 16)
            .unwrap()
            .unwrap();
        for (b, r) in p.root.iter().zip(&p.region) {
            assert!(
                b.lo <= 0.0 && 0.0 <= b.hi && r.lo < b.lo && b.hi < r.hi,
                "{p:?}"
            );
        }
        let once = krawczyk_by_component(mid, c, value, jacobian, 1).unwrap();
        assert!(once.is_none(), "{once:?}");
    }

    /// Where the first widening proves a box, the second is never tried: `x² − 2` about 1.4
    /// proves on the first step, with one Jacobian call.
    #[test]
    fn a_box_the_first_widening_proves_is_unchanged() {
        let mut calls = 0;
        let p = krawczyk_region(
            [1.4],
            [[1.0 / 2.8]],
            |x| Ok::<_, ()>(Some(value(x))),
            |x| {
                calls += 1;
                Ok(Some(jacobian(x)))
            },
        )
        .unwrap()
        .unwrap();
        assert_eq!(calls, 1);
        assert!(p.root[0].lo <= 2.0_f64.sqrt() && 2.0_f64.sqrt() <= p.root[0].hi);
    }

    /// Row PF2066: an entry of `C` with no bound (a NaN end) gives its row no bound, so the
    /// norm is NaN (no proof) wherever that row lies. Before, `cmax` dropped a NaN row met
    /// after a finite one (and `Ivl::mag` a NaN at the high end), and a `C` with an unbounded
    /// second row read as contracting by 0.5. Over intervals a NaN Jacobian entry already
    /// widens its entry of `C` to the whole line, which proves nothing either.
    #[test]
    fn an_unbounded_entry_proves_no_contraction() {
        let nan = Ivl {
            lo: f64::NAN,
            hi: f64::NAN,
        };
        let high = Ivl {
            lo: 0.25,
            hi: f64::NAN,
        };
        let half = Ivl::from(0.5);
        let zero = Ivl::from(0.0);
        for bad in [nan, high] {
            for row in 0..2 {
                let mut c = [[half, zero], [zero, half]];
                c[row][row] = bad;
                let q = scaled_contraction(&c, &[1.0, 1.0]);
                assert!(q.is_nan(), "row {row}: {q}");
                assert!(scaled_contraction(&c, &[1.0, 1.0e-3]).is_nan());
            }
        }
        let fine = scaled_contraction(&[[half, zero], [zero, half]], &[1.0, 1.0]);
        assert!((0.5..0.5 + 1e-15).contains(&fine), "{fine}");
        // a NaN Jacobian entry, in either row
        let y = [[1.0, 0.0], [0.0, 1.0]];
        for row in 0..2 {
            let mut jac = [[half, zero], [zero, half]];
            jac[row][row] = Ivl::from(f64::NAN);
            let (_, q) = contraction(&y, &jac);
            assert!(q.is_nan() || q >= 1.0, "row {row}: {q}");
        }
    }

    /// Two unknowns on scales 1000 apart (#13692): a turn's parameter `u`, moving the
    /// system 1000 per unit, beside a length `p`, moving it 1 per unit. Over a box whose
    /// Jacobian is `[[1000 ± 1.5, -1], [±1.5, -1]]` (`Y` its middle's inverse), `C = I - Y
    /// J` is `[[±0.003, 0], [±1.5, 0]]`: its plain row sums are 1.5, which proves nothing,
    /// while in the norm scaled by the columns (`d = (1/1000, 1)`) they are 0.003 and
    /// 0.0015. The radii of `x = b + C x` in that norm hold the exact solution for every
    /// `C` and `b` in their intervals (a grid of corners and middles).
    #[test]
    fn a_contraction_over_unknowns_of_different_scales_is_taken_in_their_own() {
        let jac = [
            [Ivl::new(998.5, 1001.5), Ivl::from(-1.0)],
            [Ivl::new(-1.5, 1.5), Ivl::from(-1.0)],
        ];
        let jm = jac.map(|row| row.map(Ivl::mid));
        let y = [[1.0e-3, -1.0e-3], [0.0, -1.0]];
        let (_, plain) = contraction(&y, &jac);
        assert!(plain >= 1.5, "{plain}");
        let (c, q, scales) = contraction_in(&y, &jac, &jm);
        let d = scales.unwrap();
        assert_eq!(d, [1.0e-3, 1.0]);
        assert!(q < 0.0031, "{q}");
        // where the plain row sums contract, they are kept, bit for bit
        let narrow = [
            [Ivl::new(999.9, 1000.1), Ivl::from(-1.0)],
            [Ivl::new(-0.1, 0.1), Ivl::from(-1.0)],
        ];
        let (c0, q0) = contraction(&y, &narrow);
        assert_eq!(contraction_in(&y, &narrow, &jm), (c0, q0, None));
        // x = b + C x: x0 = b0 / (1 - c00), x1 = b1 + c10 x0, within the radii
        let b_mag = [1.0e-4, 0.5];
        let gap = round_down(1.0 - q);
        let r = radii_in(&b_mag, gap, Some(&d));
        let plain_r = radii_in(&b_mag, round_down(1.0 - q0), None);
        assert_eq!(plain_r[0], plain_r[1]);
        let at = |iv: Ivl, t: f64| iv.lo + (iv.hi - iv.lo) * t;
        let ts = [0.0, 0.25, 0.5, 0.75, 1.0];
        for &t00 in &ts {
            for &t10 in &ts {
                for &tb0 in &ts {
                    for &tb1 in &ts {
                        let (c00, c10) = (at(c[0][0], t00), at(c[1][0], t10));
                        let b0 = b_mag[0] * (2.0 * tb0 - 1.0);
                        let b1 = b_mag[1] * (2.0 * tb1 - 1.0);
                        let x0 = b0 / (1.0 - c00);
                        let x1 = b1 + c10 * x0;
                        assert!(x0.abs() <= r[0] && x1.abs() <= r[1], "{x0} {x1} {r:?}");
                    }
                }
            }
        }
        // the scale-blind radius of the turn's unknown is a thousand times the scaled one
        assert!(r[0] < 1.0e-3 * plain_r[0] * 1.01, "{r:?} {plain_r:?}");
    }

    /// The 6 x 6 inverse by elimination: a matrix with a zero first pivot (so it pivots) times
    /// its inverse is the identity to rounding, and a singular one (two equal columns) has none.
    #[test]
    fn a_six_by_six_is_inverted_by_elimination() {
        let mut m = [[0.0_f64; 6]; 6];
        for (j, col) in m.iter_mut().enumerate() {
            for (i, x) in col.iter_mut().enumerate() {
                *x = if i == j {
                    4.0
                } else {
                    1.0 / (1.0 + i as f64 + 2.0 * j as f64)
                };
            }
        }
        m[0][0] = 0.0;
        let inv = m.inverse_of_columns().unwrap();
        // `inv` is rows, `m` columns: (inv m)[i][j] is row i of inv dotted with column j of m
        for (i, row) in inv.iter().enumerate() {
            for (j, col) in m.iter().enumerate() {
                let x: f64 = row.iter().zip(col).map(|(a, b)| a * b).sum();
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((x - want).abs() < 1e-14, "({i}, {j}): {x}");
            }
        }
        m[5] = m[4];
        assert!(m.inverse_of_columns().is_none());
    }

    /// `inverse4`'s one elimination over its four unit columns is, bit for bit, `solve4` of
    /// each (row PF3955): over matrices that pivot (small and zero leading entries) and a
    /// spread of scales, each column of the inverse is the solve's, and the product is the
    /// identity to rounding; a singular matrix is refused by both with the same pivot.
    #[test]
    #[allow(clippy::needless_range_loop)] // a matrix read by its indices
    fn the_inverse_of_a_four_by_four_is_its_four_solves_bit_for_bit() {
        const SCALES: [f64; 9] = [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3, 1e4];
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for k in 0..200_usize {
            let scale = SCALES[k % 9];
            let mut a = [[0.0_f64; 4]; 4];
            for row in &mut a {
                for x in row.iter_mut() {
                    *x = next() * scale;
                }
            }
            if k % 3 == 0 {
                a[0][0] = 0.0;
            }
            if k % 5 == 0 {
                a[1][1] = 1e-9 * scale;
            }
            let inv = inverse4(&a).unwrap();
            for j in 0..4 {
                let mut e = [0.0; 4];
                e[j] = 1.0;
                let col = solve4(&a, &e).unwrap();
                for i in 0..4 {
                    assert_eq!(
                        inv[i][j].to_bits(),
                        col[i].to_bits(),
                        "matrix {k} ({i}, {j})"
                    );
                }
            }
            for i in 0..4 {
                for j in 0..4 {
                    let x: f64 = (0..4).map(|m| a[i][m] * inv[m][j]).sum();
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!((x - want).abs() < 1e-6, "matrix {k} ({i}, {j}): {x}");
                }
            }
        }
        let mut a = [
            [1.0, 2.0, 3.0, 4.0],
            [0.5, 1.0, 0.0, 2.0],
            [0.0; 4],
            [3.0, 1.0, 4.0, 1.0],
        ];
        a[2] = a[0];
        let (Err(by_inverse), Err(by_solve)) = (inverse4(&a), solve4(&a, &[1.0, 0.0, 0.0, 0.0]))
        else {
            panic!("a singular matrix is refused");
        };
        assert_eq!(by_inverse, by_solve);
    }

    /// Row PF1992: a step past where `F` has a value is halved until its end has one. `F = x - 3`
    /// with a slope read a hundred times too small at 0 only, no value past 10: the first step
    /// ends at 300, the fifth half of it at 9.375, and Newton goes on from there. A start with no
    /// value has no root, and [`newton_until`] halves nothing.
    #[test]
    fn newton_in_systems_halves_a_step_whose_end_has_no_value() {
        type Tagged = Option<([f64; 1], [[f64; 1]; 1], u8)>;
        let at = |[x]: [f64; 1]| -> Result<Linearised<1>> {
            let slope = if x == 0.0 { 0.01 } else { 1.0 };
            Ok((x <= 10.0).then_some(([x - 3.0], [[slope]])))
        };
        let tagged = |y| -> Result<Tagged> { Ok(at(y)?.map(|(f, j)| (f, j, 1))) };
        for settle in [Settle::Step, Settle::Residual] {
            let root = newton_in_systems([0.0], settle, tagged).unwrap();
            assert_eq!(root, Some([3.0]), "{settle:?}");
            assert_eq!(newton_in_systems([11.0], settle, tagged).unwrap(), None);
            assert_eq!(newton_until([0.0], settle, at).unwrap(), None);
        }
    }

    /// Row PF10048: iterates that go round. `F` is a table whose steps lead 0, 10, 11, 12, .. and back from
    /// `10 + round - 1` to 10, its size and the step's never both up at once, so neither rule of settling
    /// stops it: the residual falls where the step grows. The answer is the one forty steps end on, for
    /// every length of the round, and `F` is asked for only until the first pair comes again.
    #[test]
    fn newton_that_goes_round_ends_where_all_its_steps_would_and_asks_once_round() {
        for round in 3..=12_usize {
            let next = |x: usize| if x == 0 || x == 9 + round { 10 } else { x + 1 };
            let mut asked = 0;
            let root = newton_until([0.0], Settle::Residual, |[x]: [f64; 1]| {
                asked += 1;
                let at = x.round() as usize;
                let step = x - next(at) as f64;
                // the way back is the one long step: it has the least residual, and the short ones after
                // it the greater
                let f = if at == 9 + round {
                    0.5
                } else {
                    1.0 / (1.0 + x) + 1.0
                };
                Ok::<_, NumError>(Some(([f], [[f / step]])))
            });
            let mut want = 0;
            for _ in 0..NEWTON_STEPS {
                want = next(want);
            }
            let root = root.unwrap().unwrap()[0].round() as usize;
            assert_eq!(root, want, "round {round}");
            assert!(asked <= round + 3, "round {round}: asked {asked}");
        }
    }

    /// t2 1218zzHO's counterexample (row PF5703): identity columns, residual `(-1, 0)` at `x`
    /// = 0 to 4 under systems 1, 2, 1, 2, 1, then system 2 with residual `(x - 7, 0)` from `x`
    /// = 5. Every change of system restarts the settling test, so the fifth change's step of 2
    /// (against the other system's 1) is taken and Newton reaches the root 7, not the iterate
    /// 5 before it.
    #[test]
    fn newton_in_systems_restarts_its_settling_test_at_every_change_of_system() {
        type Tagged = Option<([f64; 2], [[f64; 2]; 2], u8)>;
        let at = |y: [f64; 2]| -> Result<Tagged> {
            let x = y[0];
            let id = [[1.0, 0.0], [0.0, 1.0]];
            Ok(Some(if x < 4.5 {
                let tag = [1, 2, 1, 2, 1][x.round() as usize];
                ([-1.0, 0.0], id, tag)
            } else {
                ([x - 7.0, 0.0], id, 2)
            }))
        };
        for settle in [Settle::Step, Settle::Residual] {
            let root = newton_in_systems([0.0, 0.0], settle, at).unwrap();
            assert_eq!(root, Some([7.0, 0.0]), "{settle:?}");
        }
    }
}
