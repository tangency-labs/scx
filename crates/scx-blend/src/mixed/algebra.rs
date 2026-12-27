// Derived from solidcore `solidcore/crates/solidcore/src/blend/blend_corner/mixed/algebra.rs` at
// commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (pinned SMLib has no Mixed corner).
// The fork's `source/SMLib/src/SmBlendCornerMixed.cpp` (tangency-labs/smlib d443f10, branch
// `wip/82-mixed-corner`; smlib#82), its anonymous namespace. Every operation here is exact to
// rounding: knot insertion, de Casteljau subdivision, degree elevation, Bernstein products,
// sums, and the composition of a rational surface with a curve in its parameters. A curve is a
// list of Bezier segments of one degree over its breaks.
// Changes: only part: the round path's algebra (`breaks_coincide`, `unit`, `from_bspline`,
// `srf_from_bspline`, their knot insertion, `coons_bilinear`, `coons_chamfer`,
// `tensor_linear`, `tensor_scalar`, `piece` and `to_uv` are not taken: the rounds are written
// as exact Bezier patches, the trimline is traced from `X`, and chamfers are never
// built as this corner, row `PF917`). Errors are the typed [`MixedStep`] (a table past its size is `MixedStep::Table`,
// the pin's `Defect`), so `out_of_table`, `unbuildable` and `c1` (its companion check)
// return it; `c1` raises `k` to integer powers by products (no `powf`); `solve` takes
// `atan2`, `cos` and `sin` from `scx_num::fmath`; `srf_to_bspline` makes an
// `scx_nurbs_surface` surface (homogeneous points `w P` and weights) instead of the pin's
// canonical B-spline data; `point`, `dir` and `project` take `scx_num` points and vectors.
// Row `BL65b` (research 80 "`BL65b` as built").

//! The Mixed corner's exact piecewise-Bezier algebra in homogeneous coordinates
//! (`x w, y w, z w, w`), and its rounded faces' bicubically blended Coons patches in R^4.
//!
//! Upstream: none (pinned SMLib has no Mixed corner). The fork's
//! `source/SMLib/src/SmBlendCornerMixed.cpp` (tangency-labs/smlib d443f10, branch
//! `wip/82-mixed-corner`; smlib#82), its anonymous namespace. Every operation here is
//! exact to rounding: knot insertion, de Casteljau subdivision, degree elevation,
//! Bernstein products, sums, and the composition of a rational surface with a curve in
//! its parameters. A curve is a list of Bezier segments of one degree over its breaks.
//!
//! | Rust                         | Fork                                  |
//! |------------------------------|---------------------------------------|
//! | [`V4`], [`Bez`], [`Crv`], [`Srf`] | `SmMxV4`, `SmMxBez`, `SmMxCrv`, `SmMxSrf` |
//! | [`add`], [`sub`], [`mul`], [`lerp`], [`point`], [`dir`], [`project`] | `sm_MxAdd`, `sm_MxSub`, `sm_MxMul`, `sm_MxLerp`, `sm_MxPoint`, `sm_MxDir`, `sm_MxProject` |
//! | [`binomial`] (`scx-algo`'s)  | `sm_MxChoose`                         |
//! | `bez_eval`, `bez_split`, `bez_elevate`, `bez_deriv`, `bez_times` (private) | `sm_MxBezEval`, `sm_MxBezSplit`, `sm_MxBezElevate`, `sm_MxBezDeriv`, `sm_MxBezTimes` |
//! | [`eval`], [`elevate`], [`refine`], `union` (private), [`common`], [`sum`], [`times`], [`deriv`], [`map`] | `sm_MxEval`, `sm_MxElevate`, `sm_MxRefine`, `sm_MxUnion`, `sm_MxCommon`, `sm_MxSum`, `sm_MxTimes`, `sm_MxDeriv`, `sm_MxMap` |
//! | `hermite` (private), [`constant`], [`unit_weights`], [`c1`] | `sm_MxHermite`, `sm_MxConst`, `sm_MxUnitWeights`, `sm_MxC1` |
//! | `roots` (private), [`compose`], [`srf_deriv_v`] | `sm_MxRoots`, `sm_MxCompose`, `sm_MxSrfDerivV` |
//! | `solve` (private)            | `sm_MxSolve`                          |
//! | [`Side`], [`side_ends`], [`crv_deriv_at`], [`first_order`], [`TwistTerm`], [`twists`], `ribbon` (private) | `SmMxSide`, `sm_MxSideEnds`, `sm_MxCrvDerivAt`, `sm_MxFirstOrder`, `SmMxTwistTerm`, `sm_MxTwists`, `sm_MxRibbon` |
//! | `srf_map_u`, [`srf_transpose`], `srf_map_v`, `srf_common`, `tensor_u`, `srf_sum` (private) | `sm_MxSrfMapU`, `sm_MxSrfTranspose`, `sm_MxSrfMapV`, `sm_MxSrfCommon`, `sm_MxTensorU`, `sm_MxSrfSum` |
//! | [`coons`], [`srf_to_bspline`] | `sm_MxCoons`, `sm_MxSrfToBSpline` |
//!
//! Deviations: out-params are return values; an index the fork reads out of range (only
//! on malformed data) is [`MixedStep::Table`]; a twist term names its side by an index into
//! the caller's sides instead of a pointer. `sm_MxRoots` recurses at most 61 deep (its own
//! `depth > 60` stop, as the fork).

use scx_algo::bernstein::{MAX_WIDE_DEGREE, binomial};
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// The fork's `BIG_DOUBLE`.
const BIG: f64 = 1.0e20;

/// Where the Mixed corner's construction stops (the pin's `MixedStep`, status `SM_ERR`),
/// or [`MixedStep::Table`] where an index or size is past a table of the algebra (the
/// pin's `Defect`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MixedStep {
    /// An index or size past a table of the algebra.
    Table,
    /// A joint's left derivative has no least-squares split ([`c1`]).
    JoinSingular,
    /// A joint's new span is not positive ([`c1`]).
    JoinSpanNotPositive,
    /// A side's tangent leaves its neighbour's tangent plane at a corner ([`first_order`]):
    /// finite data that do not fit ([`conditions`]).
    SideLeavesTangentPlane,
    /// The corner's twists cannot meet the tolerance in the common tangent plane ([`twists`]):
    /// finite data that do not fit ([`conditions`]).
    TwistsIncompatible,
    /// A side, a field or a direction a condition reads is missing or not a number: nothing is
    /// known of whether the sides fit.
    FieldUndefined,
    /// The conditions' solve left them unmet, and they are not shown not to fit
    /// ([`conditions`]).
    ConditionsUndecided,
    /// A face's weights are not all positive ([`srf_to_bspline`]).
    FaceWeightNotPositive,
    /// The concave edge has no circle through three of its points.
    ConcaveEdgeStraight,
    /// A trimline does not move at `X`.
    TrimlineStalls,
    /// A trimline leaves `X` along the convex edge.
    TrimlineAlongConvexEdge,
    /// The corner's shape at `X` has no asymptotic direction between the trimlines.
    NoAsymptoticDirection,
    /// The inflection's end tangents are parallel.
    InflectionTangentsParallel,
    /// The faces' tangent plane would turn the wrong way along the inflection.
    TangentPlaneTurns,
    /// A trimline is not traced from `X` to its rail end on the round.
    Trimline,
    /// A side given no support is not a point (the pin's `FreeBoundaryNotDegenerate`).
    FreeSideNotPoint,
}

impl MixedStep {
    /// The step's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Table => "mixed_table",
            Self::JoinSingular => "mixed_join_singular",
            Self::JoinSpanNotPositive => "mixed_join_span_not_positive",
            Self::SideLeavesTangentPlane => "mixed_side_leaves_tangent_plane",
            Self::TwistsIncompatible => "mixed_twists_incompatible",
            Self::FieldUndefined => "mixed_field_undefined",
            Self::ConditionsUndecided => "mixed_conditions_undecided",
            Self::FaceWeightNotPositive => "mixed_face_weight_not_positive",
            Self::ConcaveEdgeStraight => "mixed_concave_edge_straight",
            Self::TrimlineStalls => "mixed_trimline_stalls",
            Self::TrimlineAlongConvexEdge => "mixed_trimline_along_convex_edge",
            Self::NoAsymptoticDirection => "mixed_no_asymptotic_direction",
            Self::InflectionTangentsParallel => "mixed_inflection_tangents_parallel",
            Self::TangentPlaneTurns => "mixed_tangent_plane_turns",
            Self::Trimline => "mixed_trimline",
            Self::FreeSideNotPoint => "mixed_free_side_not_point",
        }
    }
}

/// The algebra's result.
pub type Result<T> = core::result::Result<T, MixedStep>;

/// `k^n` by products.
fn pow_n(k: f64, n: usize) -> f64 {
    let mut r = 1.0;
    for _ in 0..n {
        r *= k;
    }
    r
}

/// `SmMxV4`: a homogeneous point or direction (`x w, y w, z w, w`).
pub type V4 = [f64; 4];
/// `SmMxBez`: a Bezier segment on `[0, 1]` (degree = length - 1).
pub type Bez = Vec<V4>;

/// `SmMxCrv`: a piecewise Bezier curve, segment `s` on `[brk[s], brk[s + 1]]`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Crv {
    /// `brk`: the breaks.
    pub brk: Vec<f64>,
    /// `seg`: the segments, all of one degree.
    pub seg: Vec<Bez>,
}

impl Crv {
    /// `Deg()`: the segments' degree (`None` for no segment, the fork's -1).
    pub fn deg(&self) -> Option<usize> {
        self.seg.first().map(|s| s.len().saturating_sub(1))
    }
}

/// `SmMxSrf`: a surface's Bezier patches, patch `(i, j)` over `[ub[i], ub[i+1]] x
/// [vb[j], vb[j+1]]` at `p[i * (vb.len() - 1) + j]`, control point `(a, b)` at
/// `a * (dv + 1) + b`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Srf {
    /// `du`.
    pub du: usize,
    /// `dv`.
    pub dv: usize,
    /// `ub`.
    pub ub: Vec<f64>,
    /// `vb`.
    pub vb: Vec<f64>,
    /// `P`.
    pub p: Vec<Vec<V4>>,
}

impl Srf {
    /// `At(i, j)`.
    fn at(&self, i: usize, j: usize) -> Result<&Vec<V4>> {
        let nvs = self.vb.len().checked_sub(1).ok_or_else(out_of_table)?;
        g(&self.p, i * nvs + j)
    }
}

/// An index or size past a table of the algebra: one condition at every index helper and
/// size step (the tables are made at the sizes their degrees and breaks give).
fn out_of_table() -> MixedStep {
    MixedStep::Table
}

/// The Mixed corner's geometry has no construction at `step` (status `SM_ERR`).
const fn unbuildable(step: MixedStep) -> MixedStep {
    step
}

fn g<T>(v: &[T], i: usize) -> Result<&T> {
    v.get(i).ok_or_else(out_of_table)
}

fn gm<T>(v: &mut [T], i: usize) -> Result<&mut T> {
    v.get_mut(i).ok_or_else(out_of_table)
}

fn first<T: Copy>(v: &[T]) -> Result<T> {
    v.first().copied().ok_or_else(out_of_table)
}

fn last<T: Copy>(v: &[T]) -> Result<T> {
    v.last().copied().ok_or_else(out_of_table)
}

/// `std::min` (`(b < a) ? b : a`).
fn min(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// `std::max` (`(a < b) ? b : a`).
fn max(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// `sm_MxAdd`.
#[must_use]
pub fn add(a: V4, b: V4) -> V4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

/// `sm_MxSub`.
#[must_use]
pub fn sub(a: V4, b: V4) -> V4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

/// `sm_MxMul`.
#[must_use]
pub fn mul(a: V4, s: f64) -> V4 {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}

/// `sm_MxLerp`.
#[must_use]
pub fn lerp(a: V4, b: V4, t: f64) -> V4 {
    add(mul(a, 1.0 - t), mul(b, t))
}

/// `sm_MxPoint`: a point at weight `w`.
#[must_use]
pub fn point(p: Point3, w: f64) -> V4 {
    [p.x * w, p.y * w, p.z * w, w]
}

/// `sm_MxDir`.
#[must_use]
pub fn dir(d: Vec3) -> V4 {
    [d.x, d.y, d.z, 0.0]
}

/// `sm_MxProject`.
#[must_use]
pub fn project(a: V4) -> Point3 {
    Point3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3])
}

/// `sm_MxBezEval`.
fn bez_eval(b: &[V4], t: f64) -> Result<V4> {
    let mut c = b.to_vec();
    for r in 1..c.len() {
        for i in 0..c.len() - r {
            let next = *g(&c, i + 1)?;
            let cur = gm(&mut c, i)?;
            *cur = lerp(*cur, next, t);
        }
    }
    first(&c)
}

/// `sm_MxBezSplit`: the segment's halves at `t`.
fn bez_split(b: &[V4], t: f64) -> Result<(Bez, Bez)> {
    let n = b.len();
    let mut c = b.to_vec();
    let mut l = vec![V4::default(); n];
    let mut r = vec![V4::default(); n];
    let last_i = n.checked_sub(1).ok_or_else(out_of_table)?;
    *gm(&mut l, 0)? = *g(&c, 0)?;
    *gm(&mut r, last_i)? = *g(&c, last_i)?;
    for k in 1..n {
        for i in 0..n - k {
            let next = *g(&c, i + 1)?;
            let cur = gm(&mut c, i)?;
            *cur = lerp(*cur, next, t);
        }
        *gm(&mut l, k)? = *g(&c, 0)?;
        *gm(&mut r, n - 1 - k)? = *g(&c, n - 1 - k)?;
    }
    Ok((l, r))
}

/// `sm_MxBezElevate`.
fn bez_elevate(b: &[V4], to: usize) -> Result<Bez> {
    let mut c = b.to_vec();
    if c.is_empty() {
        return Err(out_of_table());
    }
    while c.len() - 1 < to {
        let n = c.len() - 1;
        let mut e = vec![V4::default(); n + 2];
        *gm(&mut e, 0)? = *g(&c, 0)?;
        *gm(&mut e, n + 1)? = *g(&c, n)?;
        for i in 1..=n {
            *gm(&mut e, i)? = add(
                mul(*g(&c, i - 1)?, i as f64 / (n + 1) as f64),
                mul(*g(&c, i)?, 1.0 - i as f64 / (n + 1) as f64),
            );
        }
        c = e;
    }
    Ok(c)
}

/// `sm_MxBezDeriv`: d/dt of a segment over a span `len` (a Bezier of one degree less).
fn bez_deriv(b: &[V4], len: f64) -> Result<Bez> {
    let n = b.len().checked_sub(1).ok_or_else(out_of_table)?;
    if n == 0 {
        return Ok(vec![V4::default()]);
    }
    let mut d = Vec::new();
    for i in 0..n {
        d.push(mul(sub(*g(b, i + 1)?, *g(b, i)?), n as f64 / len));
    }
    Ok(d)
}

/// `sm_MxBezTimes`: the product of a scalar Bezier (its first coordinates) and a Bezier;
/// [`MixedStep::Table`] past degree `2 * MAX_WIDE_DEGREE`, where [`binomial`] is zero and the
/// product would divide by it (no caller is near it).
fn bez_times(s: &[V4], p: &[V4]) -> Result<Bez> {
    let m = s.len().checked_sub(1).ok_or_else(out_of_table)?;
    let n = p.len().checked_sub(1).ok_or_else(out_of_table)?;
    if m + n > 2 * MAX_WIDE_DEGREE {
        return Err(out_of_table());
    }
    let mut r = vec![V4::default(); m + n + 1];
    for i in 0..=m {
        for j in 0..=n {
            let term = mul(*g(p, j)?, g(s, i)?[0] * binomial(m, i) * binomial(n, j));
            let slot = gm(&mut r, i + j)?;
            *slot = add(*slot, term);
        }
    }
    for k in 0..=m + n {
        let slot = gm(&mut r, k)?;
        *slot = mul(*slot, 1.0 / binomial(m + n, k));
    }
    Ok(r)
}

/// `sm_MxEval`.
pub fn eval(c: &Crv, t: f64) -> Result<V4> {
    let mut s = 0;
    while s + 1 < c.seg.len() && t > *g(&c.brk, s + 1)? {
        s += 1;
    }
    let a = *g(&c.brk, s)?;
    let b = *g(&c.brk, s + 1)?;
    bez_eval(g(&c.seg, s)?, (t - a) / (b - a))
}

/// `sm_MxElevate`.
pub fn elevate(c: &Crv, to: usize) -> Result<Crv> {
    let mut r = c.clone();
    for s in &mut r.seg {
        *s = bez_elevate(s, to)?;
    }
    Ok(r)
}

/// `sm_MxRefine`: `c`'s segments split at every break of `brks` inside them.
pub fn refine(c: &Crv, brks: &[f64]) -> Result<Crv> {
    let mut r = Crv {
        brk: vec![first(&c.brk)?],
        seg: Vec::new(),
    };
    for (s, seg) in c.seg.iter().enumerate() {
        let a = *g(&c.brk, s)?;
        let b = *g(&c.brk, s + 1)?;
        let mut rest = seg.clone();
        let mut from = a;
        for &t in brks {
            if t <= from + 1e-14 * (1.0 + t.abs()) || t >= b - 1e-14 * (1.0 + t.abs()) {
                continue;
            }
            let (l, rr) = bez_split(&rest, (t - from) / (b - from))?;
            r.seg.push(l);
            r.brk.push(t);
            rest = rr;
            from = t;
        }
        r.seg.push(rest);
        r.brk.push(b);
    }
    Ok(r)
}

/// Whether break `t` lies within rounding of the break `back` before it: within
/// `1e-13·(1 + |t|)`, the gap [`union`] drops. A curve whose breaks are this close would
/// keep a segment the union of its breaks with another curve's does not, so the record
/// check refuses it (`BezierCurveRecord::validate_read`).
#[must_use]
pub fn breaks_merge(back: f64, t: f64) -> bool {
    t <= back + 1e-13 * (1.0 + t.abs())
}

/// `sm_MxUnion`: the sorted breaks of both, those within rounding of the previous one
/// dropped.
fn union(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut u = a.to_vec();
    u.extend_from_slice(b);
    u.sort_by(f64::total_cmp);
    let mut r: Vec<f64> = Vec::new();
    for t in u {
        match r.last() {
            Some(&back) if breaks_merge(back, t) => {}
            _ => r.push(t),
        }
    }
    r
}

/// `sm_MxCommon`: `a` and `b` on common breaks and degree.
pub fn common(a: &mut Crv, b: &mut Crv) -> Result<()> {
    let u = union(&a.brk, &b.brk);
    *a = refine(a, &u)?;
    *b = refine(b, &u)?;
    let d = a.deg().max(b.deg()).ok_or_else(out_of_table)?;
    *a = elevate(a, d)?;
    *b = elevate(b, d)?;
    // the breaks as one list (rounding apart only)
    b.brk.clone_from(&a.brk);
    Ok(())
}

/// `sm_MxSum`: `sa a + sb b`.
pub fn sum(a: &Crv, b: &Crv, sa: f64, sb: f64) -> Result<Crv> {
    let mut a = a.clone();
    let mut b = b.clone();
    common(&mut a, &mut b)?;
    for (s, seg) in a.seg.iter_mut().enumerate() {
        let other = g(&b.seg, s)?;
        for (i, q) in seg.iter_mut().enumerate() {
            *q = add(mul(*q, sa), mul(*g(other, i)?, sb));
        }
    }
    Ok(a)
}

/// `sm_MxTimes`: `s` (a scalar curve) times `p`.
pub fn times(s: &Crv, p: &Crv) -> Result<Crv> {
    let u = union(&s.brk, &p.brk);
    let s = refine(s, &u)?;
    let p = refine(p, &u)?;
    let mut r = Crv {
        brk: s.brk.clone(),
        seg: Vec::new(),
    };
    for (k, seg) in s.seg.iter().enumerate() {
        r.seg.push(bez_times(seg, g(&p.seg, k)?)?);
    }
    Ok(r)
}

/// `sm_MxDeriv`.
pub fn deriv(c: &Crv) -> Result<Crv> {
    let mut r = Crv {
        brk: c.brk.clone(),
        seg: Vec::new(),
    };
    for (s, seg) in c.seg.iter().enumerate() {
        r.seg
            .push(bez_deriv(seg, *g(&c.brk, s + 1)? - *g(&c.brk, s)?)?);
    }
    Ok(r)
}

/// `sm_MxMap`: `c` with every control point mapped by `f` (a linear map of R^4).
pub fn map(c: &Crv, f: impl Fn(V4) -> V4) -> Crv {
    let mut r = c.clone();
    for b in &mut r.seg {
        for p in b.iter_mut() {
            *p = f(*p);
        }
    }
    r
}

/// `sm_MxHermite`: the scalar cubic Hermite on `[0, 1]`: values `v0`, `v1`,
/// derivatives `d0`, `d1`.
fn hermite(v0: f64, v1: f64, d0: f64, d1: f64) -> Crv {
    Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            [v0, 0.0, 0.0, 0.0],
            [v0 + d0 / 3.0, 0.0, 0.0, 0.0],
            [v1 - d1 / 3.0, 0.0, 0.0, 0.0],
            [v1, 0.0, 0.0, 0.0],
        ]],
    }
}

/// `sm_MxConst`.
#[must_use]
pub fn constant(v: V4) -> Crv {
    Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![v]],
    }
}

/// `sm_MxUnitWeights`: `c` scaled by the cubic factor rho that makes its weight 1 with
/// zero derivative at both ends (the same curve, the same parameterization). A
/// polynomial curve is left as it is; a rho not positive on the whole interval (seen
/// on its Bernstein coefficients), or a curve of degree above 10, takes the linear
/// factor, its end weights 1.
pub fn unit_weights(c: &Crv) -> Result<Crv> {
    let a = first(&c.brk)?;
    let b = last(&c.brk)?;
    let l = b - a;
    let d = deriv(c)?;
    let w0 = eval(c, a)?[3];
    let w1 = eval(c, b)?[3];
    let dw0 = eval(&d, a)?[3];
    let dw1 = eval(&d, b)?[3];
    if (w0 - 1.0).abs() < 1e-15
        && (w1 - 1.0).abs() < 1e-15
        && dw0.abs() < 1e-15
        && dw1.abs() < 1e-15
    {
        return Ok(c.clone());
    }
    // rho on [a, b] as a cubic: values 1/w, derivatives -w'/w^2 (per unit of t)
    let r0 = 1.0 / w0;
    let r1 = 1.0 / w1;
    let s0 = -dw0 / (w0 * w0) * l;
    let s1 = -dw1 / (w1 * w1) * l;
    let q = [r0, r0 + s0 / 3.0, r1 - s1 / 3.0, r1];
    let mut f = Crv {
        brk: vec![a, b],
        seg: Vec::new(),
    };
    // (a curve of degree above 10 takes the linear factor: its ribbon, three degrees
    // above it with the cubic, keeps within the B-spline degree limit, 17)
    if q[1] > 0.0 && q[2] > 0.0 && c.deg().is_some_and(|d| d <= 10) {
        f.seg.push(q.iter().map(|&x| [x, 0.0, 0.0, 0.0]).collect());
    } else {
        f.seg.push(vec![[r0, 0.0, 0.0, 0.0], [r1, 0.0, 0.0, 0.0]]);
    }
    times(&f, c)
}

/// `sm_MxC1`: `c` (and its companions on the same breaks: the curve in the parameters
/// `c` is the image of, and a field along `c` of `c`'s degree, which then keeps its own
/// continuity) made C1 in R^4 at every joint, the same curves: at a joint Q (weight 1)
/// with left derivative `D_L = l D0 + m Q`, `D0 = n (R_1 - R_0)` the right segment's
/// own, the right segment's control points are scaled by `k^i` (a Moebius
/// reparametrization) on a span `h = n / (n l - m)`, `k = l h`, the segments after it
/// by `k^n`; the breaks are then rescaled to `c`'s interval.
pub fn c1(c: &mut Crv, companions: &mut [&mut Crv]) -> Result<()> {
    for comp in companions.iter() {
        if comp.seg.len() != c.seg.len() {
            // a companion curve is not on the curve's breaks, though c1's callers make the
            // companions on them (the parameter curve refined at its composition's breaks,
            // the field composed over it)
            return Err(MixedStep::Table);
        }
    }
    let n = c.deg().ok_or_else(out_of_table)?;
    let a0 = first(&c.brk)?;
    let a1 = last(&c.brk)?;
    let mut h = Vec::new();
    for s in 0..c.seg.len() {
        h.push(*g(&c.brk, s + 1)? - *g(&c.brk, s)?);
    }
    for s in 1..c.seg.len() {
        let left = g(&c.seg, s - 1)?.clone();
        let nm1 = n.checked_sub(1).ok_or_else(out_of_table)?;
        let dl = mul(
            sub(*g(&left, n)?, *g(&left, nm1)?),
            n as f64 / *g(&h, s - 1)?,
        );
        let right = gm(&mut c.seg, s)?;
        let q = *g(right, 0)?;
        let d0 = mul(sub(*g(right, 1)?, *g(right, 0)?), n as f64);
        // D_L = l D0 + m Q, least squares in R^4
        let (mut aa, mut ab, mut bb, mut ar, mut br) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for ((&dk, &qk), &lk) in d0.iter().zip(q.iter()).zip(dl.iter()) {
            aa += dk * dk;
            ab += dk * qk;
            bb += qk * qk;
            ar += dk * lk;
            br += qk * lk;
        }
        let det = aa * bb - ab * ab;
        if det.is_nan() || det <= 0.0 {
            return Err(unbuildable(MixedStep::JoinSingular));
        }
        let l = (ar * bb - ab * br) / det;
        let m = (aa * br - ab * ar) / det;
        let den = n as f64 * l - m;
        if den.is_nan() || den <= 0.0 {
            return Err(unbuildable(MixedStep::JoinSpanNotPositive));
        }
        let hs = n as f64 / (n as f64 * l - m);
        let k = l * hs;
        let mut f = 1.0;
        for p in right.iter_mut().take(n + 1) {
            *p = mul(*p, f);
            f *= k;
        }
        for comp in companions.iter_mut() {
            f = 1.0;
            for q in gm(&mut comp.seg, s)?.iter_mut() {
                *q = mul(*q, f);
                f *= k;
            }
        }
        let kn = pow_n(k, n);
        for t in s + 1..c.seg.len() {
            for q in gm(&mut c.seg, t)?.iter_mut() {
                *q = mul(*q, kn);
            }
            for comp in companions.iter_mut() {
                let kd = pow_n(k, comp.deg().ok_or_else(out_of_table)?);
                for q in gm(&mut comp.seg, t)?.iter_mut() {
                    *q = mul(*q, kd);
                }
            }
        }
        *gm(&mut h, s)? = hs;
    }
    let mut d_sum = 0.0;
    for &x in &h {
        d_sum += x;
    }
    let mut t = a0;
    for (s, &hs) in h.iter().enumerate() {
        *gm(&mut c.brk, s)? = t;
        t += hs * (a1 - a0) / d_sum;
    }
    *c.brk.last_mut().ok_or_else(out_of_table)? = a1;
    for comp in companions.iter_mut() {
        comp.brk.clone_from(&c.brk);
    }
    Ok(())
}

/// `sm_MxRoots`: the parameters in `(0, 1)` where a scalar Bezier crosses `level`
/// (subdivision, then bisection to rounding), mapped to `[a, b]`. At most 61 deep.
fn roots(bz: &[f64], level: f64, a: f64, b: f64, depth: u32, out: &mut Vec<f64>) -> Result<()> {
    let mut lo = BIG;
    let mut hi = -BIG;
    for &c in bz {
        lo = min(lo, c - level);
        hi = max(hi, c - level);
    }
    if lo > 0.0 || hi < 0.0 {
        return Ok(());
    }
    if depth > 60 || b - a < 1e-15 {
        out.push(0.5 * (a + b));
        return Ok(());
    }
    let fa = first(bz)? - level;
    let fb = last(bz)? - level;
    // monotone control polygon with a sign change: bisect on the Bezier
    let mut mono = true;
    for i in 1..bz.len() {
        if !mono {
            break;
        }
        if (*g(bz, i)? - *g(bz, i - 1)?) * (fb - fa) < 0.0 {
            mono = false;
        }
    }
    if mono && fa * fb < 0.0 {
        let z: Bez = bz.iter().map(|&c| [c - level, 0.0, 0.0, 0.0]).collect();
        let mut l = 0.0;
        let mut h = 1.0;
        for _ in 0..200 {
            let m = 0.5 * (l + h);
            if (bez_eval(&z, m)?[0] < 0.0) == (fa < 0.0) {
                l = m;
            } else {
                h = m;
            }
            if h - l < 1e-17 {
                break;
            }
        }
        out.push(a + (b - a) * 0.5 * (l + h));
        return Ok(());
    }
    if fa == 0.0 || fb == 0.0 {
        return Ok(()); // ends at a break: no split inside
    }
    let z: Bez = bz.iter().map(|&c| [c, 0.0, 0.0, 0.0]).collect();
    let (l, r) = bez_split(&z, 0.5)?;
    let l: Vec<f64> = l.iter().map(|q| q[0]).collect();
    let r: Vec<f64> = r.iter().map(|q| q[0]).collect();
    roots(&l, level, a, 0.5 * (a + b), depth + 1, out)?;
    roots(&r, level, 0.5 * (a + b), b, depth + 1, out)
}

/// The patch of `srf` that holds `(x, y)`, the earlier one on a break.
fn patch_at(srf: &Srf, x: f64, y: f64) -> Result<(usize, usize)> {
    let mut i = 0;
    let mut j = 0;
    while i + 2 < srf.ub.len() && x > *g(&srf.ub, i + 1)? {
        i += 1;
    }
    while j + 2 < srf.vb.len() && y > *g(&srf.vb, j + 1)? {
        j += 1;
    }
    Ok((i, j))
}

/// `sm_MxCompose`: `S(pc(t))`, the surface's homogeneous form along a polynomial curve
/// in its parameters, exact: `pc` is split where it crosses the patches' breaks, and on
/// each piece the patch's Bernstein basis in `(s(t), t(t))` is expanded by products.
pub fn compose(srf: &Srf, pc: &Crv) -> Result<Crv> {
    // the breaks of pc where it crosses a patch boundary
    let mut cuts = Vec::new();
    for (s, seg) in pc.seg.iter().enumerate() {
        let a = *g(&pc.brk, s)?;
        let b = *g(&pc.brk, s + 1)?;
        for k in 0..2 {
            let c: Vec<f64> = seg
                .iter()
                .map(|q| if k == 0 { q[0] } else { q[1] } / q[3])
                .collect();
            let lv = if k == 0 { &srf.ub } else { &srf.vb };
            for i in 1..lv.len().saturating_sub(1) {
                let mut rts = Vec::new();
                roots(&c, *g(lv, i)?, 0.0, 1.0, 0, &mut rts)?;
                for r in rts {
                    cuts.push(a + (b - a) * r);
                }
            }
        }
    }
    // `refine` walks its breaks in order and skips one at or before the last it cut: a piece
    // crossing several breaks (a side on `T` running down `u` across three of the image's
    // knots, row `PF2527`) must hand them sorted, or all but the first are lost and a piece
    // runs on across a break, read in one patch past its edge (the pin hands them in the
    // order its levels are scanned: docs/12 `mx-compose-unsorted-cuts`)
    cuts.sort_by(f64::total_cmp);
    let pc = refine(pc, &cuts)?;
    let mut out = Crv {
        brk: pc.brk.clone(),
        seg: Vec::new(),
    };
    let power = |b: &[V4], k: usize| -> Result<Bez> {
        let mut r: Bez = vec![[1.0, 0.0, 0.0, 0.0]];
        for _ in 0..k {
            r = bez_times(b, &r)?;
        }
        Ok(r)
    };
    for q in &pc.seg {
        let m = bez_eval(q, 0.5)?;
        let x = m[0] / m[3];
        let y = m[1] / m[3];
        let (i, j) = patch_at(srf, x, y)?;
        let u0 = *g(&srf.ub, i)?;
        let du = *g(&srf.ub, i + 1)? - *g(&srf.ub, i)?;
        let v0 = *g(&srf.vb, j)?;
        let dv = *g(&srf.vb, j + 1)? - *g(&srf.vb, j)?;
        // homogeneous local coordinates: s = X / W, t = Y / W, and W
        let mut xs = Bez::new();
        let mut ys = Bez::new();
        let mut xw = Bez::new();
        let mut yw = Bez::new();
        for c in q {
            xs.push([(c[0] - u0 * c[3]) / du, 0.0, 0.0, 0.0]);
            ys.push([(c[1] - v0 * c[3]) / dv, 0.0, 0.0, 0.0]);
            xw.push([c[3] - (c[0] - u0 * c[3]) / du, 0.0, 0.0, 0.0]);
            yw.push([c[3] - (c[1] - v0 * c[3]) / dv, 0.0, 0.0, 0.0]);
        }
        let mut bu = Vec::new();
        for a in 0..=srf.du {
            let mut t = bez_times(&power(&xs, a)?, &power(&xw, srf.du - a)?)?;
            for c in &mut t {
                *c = mul(*c, binomial(srf.du, a));
            }
            bu.push(t);
        }
        let mut bv = Vec::new();
        for b in 0..=srf.dv {
            let mut t = bez_times(&power(&ys, b)?, &power(&yw, srf.dv - b)?)?;
            for c in &mut t {
                *c = mul(*c, binomial(srf.dv, b));
            }
            bv.push(t);
        }
        let pts = srf.at(i, j)?;
        let mut r: Bez = Vec::new();
        for (a, bua) in bu.iter().enumerate() {
            for (b, bvb) in bv.iter().enumerate() {
                let basis = bez_times(bua, bvb)?;
                let cp = *g(pts, a * (srf.dv + 1) + b)?;
                let term: Bez = basis.iter().map(|c| mul(cp, c[0])).collect();
                if r.is_empty() {
                    r = term;
                } else {
                    for (k, slot) in r.iter_mut().enumerate() {
                        *slot = add(*slot, *g(&term, k)?);
                    }
                }
            }
        }
        out.seg.push(r);
    }
    Ok(out)
}

/// `sm_MxSrfDerivV`: `S`'s homogeneous derivative in v (each patch's control rows
/// differenced, degree `dv - 1`).
pub fn srf_deriv_v(srf: &Srf) -> Result<Srf> {
    let rdv = srf.dv.checked_sub(1).ok_or_else(out_of_table)?;
    let mut r = Srf {
        du: srf.du,
        dv: rdv,
        ub: srf.ub.clone(),
        vb: srf.vb.clone(),
        p: Vec::new(),
    };
    let nus = srf.ub.len().checked_sub(1).ok_or_else(out_of_table)?;
    let nvs = srf.vb.len().checked_sub(1).ok_or_else(out_of_table)?;
    r.p = vec![vec![V4::default(); (r.du + 1) * (r.dv + 1)]; nus * nvs];
    for i in 0..nus {
        for j in 0..nvs {
            let len = *g(&srf.vb, j + 1)? - *g(&srf.vb, j)?;
            let pts = srf.at(i, j)?;
            for a in 0..=srf.du {
                for b in 0..srf.dv {
                    *gm(gm(&mut r.p, i * nvs + j)?, a * (rdv + 1) + b)? = mul(
                        sub(
                            *g(pts, a * (srf.dv + 1) + b + 1)?,
                            *g(pts, a * (srf.dv + 1) + b)?,
                        ),
                        srf.dv as f64 / len,
                    );
                }
            }
        }
    }
    Ok(r)
}

/// `sm_MxSolve`: the least-norm solution of `A x = b` (rows of `A` given) by the eigen
/// decomposition of `A^T A` (Jacobi), and the residual `|A x - b|`.
fn solve(a: &[Vec<f64>], b: &[f64]) -> Result<(Vec<f64>, f64)> {
    let m = a.len();
    let n = a.first().map_or(0, Vec::len);
    let mut nn = vec![vec![0.0; n]; n];
    let mut v = vec![vec![0.0; n]; n];
    let mut r = vec![0.0; n];
    for i in 0..n {
        *gm(gm(&mut v, i)?, i)? = 1.0;
        for j in 0..n {
            for k in 0..m {
                let row = g(a, k)?;
                *gm(gm(&mut nn, i)?, j)? += *g(row, i)? * *g(row, j)?;
            }
        }
        for k in 0..m {
            *gm(&mut r, i)? += *g(g(a, k)?, i)? * *g(b, k)?;
        }
    }
    let at = |x: &Vec<Vec<f64>>, i: usize, j: usize| -> Result<f64> { Ok(*g(g(x, i)?, j)?) };
    for _sweep in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += at(&nn, p, q)? * at(&nn, p, q)?;
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if at(&nn, p, q)?.abs() < 1e-300 {
                    continue;
                }
                let th = 0.5 * fmath::atan2(2.0 * at(&nn, p, q)?, at(&nn, q, q)? - at(&nn, p, p)?);
                let c = fmath::cos(th);
                let s = fmath::sin(th);
                for k in 0..n {
                    let x = at(&nn, k, p)?;
                    let d = at(&nn, k, q)?;
                    let row = gm(&mut nn, k)?;
                    *gm(row, p)? = c * x - s * d;
                    *gm(row, q)? = s * x + c * d;
                }
                for k in 0..n {
                    let x = at(&nn, p, k)?;
                    let d = at(&nn, q, k)?;
                    *gm(gm(&mut nn, p)?, k)? = c * x - s * d;
                    *gm(gm(&mut nn, q)?, k)? = s * x + c * d;
                }
                for k in 0..n {
                    let x = at(&v, k, p)?;
                    let d = at(&v, k, q)?;
                    let row = gm(&mut v, k)?;
                    *gm(row, p)? = c * x - s * d;
                    *gm(row, q)? = s * x + c * d;
                }
            }
        }
    }
    let mut emax: f64 = 0.0;
    for i in 0..n {
        emax = max(emax, at(&nn, i, i)?.abs());
    }
    let mut x = vec![0.0; n];
    for i in 0..n {
        let nii = at(&nn, i, i)?;
        if nii <= 1e-14 * emax {
            continue;
        }
        let mut c = 0.0;
        for k in 0..n {
            c += at(&v, k, i)? * *g(&r, k)?;
        }
        c /= nii;
        for k in 0..n {
            *gm(&mut x, k)? += at(&v, k, i)? * c;
        }
    }
    let mut res = 0.0;
    for k in 0..m {
        let mut e = -*g(b, k)?;
        for i in 0..n {
            e += *g(g(a, k)?, i)? * *g(&x, i)?;
        }
        res += e * e;
    }
    Ok((x, res.sqrt()))
}

/// What one side brings to a condition at a corner: its three columns, `c`, `c'` (or `T`)
/// and `D` there, homogeneous, and how far each may stand from its exact direction.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Spread {
    cols: [V4; 3],
    /// [`Side::err`]: 0 where none is stated.
    err: [f64; 3],
}

/// One corner's condition: a combination of its sides' columns, plus `per_k` times the shared
/// `k`, is `known`.
#[derive(Debug, Clone, PartialEq)]
struct Corner {
    /// One side (the first order) or the two that meet there (the twists).
    sides: Vec<Spread>,
    known: V4,
    per_k: V4,
}

/// A grade of the exterior algebra of R^4, exact: entry `m` is the minor on the rows in the
/// bits of `m`.
type Wedge = [Expansion; 16];

/// The empty product: no column taken yet.
fn no_columns() -> Wedge {
    let mut w = Wedge::default();
    w[0] = Expansion::of(1.0);
    w
}

/// The power of two that brings `v`'s largest entry to `[1, 2)` (1 where there is none), so
/// that the minors' enclosures stay in range. A column's length is not part of its span.
fn to_unit(v: &V4) -> f64 {
    let top = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let power = f64::from_bits(top.to_bits() & 0x7ff0_0000_0000_0000);
    if power > 0.0 && power.is_finite() {
        1.0 / power
    } else {
        1.0
    }
}

/// `w` and the column `v scale`, exactly.
fn wedge(w: &Wedge, v: &V4, scale: f64) -> Wedge {
    let mut out = Wedge::default();
    let scale = Expansion::of(scale);
    for (i, x) in v.iter().map(|&x| Expansion::of(x).mul(&scale)).enumerate() {
        let bit = 1usize << i;
        for (m, part) in w.iter().enumerate() {
            if m & bit != 0 || part.sign() == 0 || x.sign() == 0 {
                continue;
            }
            // the row moves past the taken rows after it
            let odd = (m >> i).count_ones() % 2 == 1;
            if let Some(slot) = out.get_mut(m | bit) {
                let term = part.mul(&x);
                *slot = if odd {
                    slot.sub(&term)
                } else {
                    slot.add(&term)
                };
            }
        }
    }
    out
}

/// The only minor of four columns: their determinant.
fn determinant(w: &Wedge) -> Expansion {
    w.last().cloned().unwrap_or_default()
}

/// The length of a list of enclosures.
fn length(v: impl Iterator<Item = Ivl>) -> Ivl {
    v.fold(Ivl::from(0.0), |s, x| s.add_ulp(x.mul_ulp(x)))
        .sqrt_ulp()
}

/// The content the columns span.
fn content(w: &Wedge) -> Ivl {
    length(w.iter().map(Expansion::enclosure))
}

/// Whether `b` stands farther than `bound` from every combination of `cols`: exact, for the
/// stored columns whatever their coefficients. The distance is the content of an independent
/// set of the columns with `b`, over the content without it.
fn out_of_reach<'a>(cols: impl Iterator<Item = &'a V4>, b: &V4, bound: f64) -> bool {
    let mut span = no_columns();
    for v in cols {
        let with = wedge(&span, v, to_unit(v));
        if with.iter().any(|x| x.sign() != 0) {
            span = with;
        }
    }
    let scale = to_unit(b);
    let limit = Ivl::from(bound)
        .mul_ulp(Ivl::from(scale))
        .mul_ulp(content(&span));
    limit.is_finite() && content(&wedge(&span, b, scale)).mig() > limit.hi
}

/// The tangent plane of a corner in R^4, as the exact cofactors `N` of one side's columns.
struct Plane {
    n: Wedge,
    /// `|N|`.
    size: Ivl,
    /// `|N|` over the product of the columns' lengths: how well they span it.
    spread: f64,
}

impl Plane {
    /// The plane of `from`'s columns where `on`'s lie in it too, each within its own error.
    ///
    /// `from`'s columns must span it whatever their errors `e_i` are: turning them moves `N` by
    /// at most `E`, the sum over every choice of one to three of them of `e_i` for those and
    /// `|v_i|` for the others (`N` is linear in each), and `|N| > E` is asked. The plane then
    /// needs no correction of `from`'s columns, and one of `|N.v| / |N|` for each `v` of `on`'s,
    /// which has to be within `v`'s error.
    fn of(from: &Spread, on: &Spread) -> Option<Self> {
        let mut n = no_columns();
        let (mut lengths, mut moved) = (Ivl::from(1.0), Ivl::from(0.0));
        for (v, &e) in from.cols.iter().zip(&from.err) {
            let scale = to_unit(v);
            n = wedge(&n, v, scale);
            let unit = Ivl::from(scale);
            let len = length(v.iter().map(|&x| Ivl::from(x).mul_ulp(unit)));
            let e = Ivl::from(e).mul_ulp(unit);
            moved = moved.mul_ulp(len.add_ulp(e)).add_ulp(lengths.mul_ulp(e));
            lengths = lengths.mul_ulp(len);
        }
        let size = content(&n);
        if !(size.is_finite() && moved.is_finite() && size.lo > moved.hi) {
            return None;
        }
        on.cols
            .iter()
            .zip(&on.err)
            .all(|(v, &e)| {
                let scale = to_unit(v);
                let off = determinant(&wedge(&n, v, scale)).enclosure().mag();
                off <= Ivl::from(e).mul_ulp(Ivl::from(scale)).mul_ulp(size).lo
            })
            .then(|| Self {
                n,
                size,
                spread: size.div_ulp(lengths).lo,
            })
    }

    /// The values of the shared `k` with which `known` stands within `bound` of the plane:
    /// `|N.(known - k per_k)| <= bound |N|`, outward. `None`: there is none.
    fn allows(&self, c: &Corner, bound: f64) -> Option<Ivl> {
        let limit = Ivl::from(bound).mul_ulp(self.size).hi;
        let off = determinant(&wedge(&self.n, &c.known, 1.0)).enclosure();
        let per_k = determinant(&wedge(&self.n, &c.per_k, 1.0));
        if per_k.sign() == 0 {
            return (off.mig() <= limit || !limit.is_finite()).then(Ivl::whole);
        }
        Some(
            off.add_ulp(Ivl::new(-limit, limit))
                .div_ulp(per_k.enclosure()),
        )
    }

    /// The plane's normal `N`: `N.v` is the determinant of its columns and `v`.
    fn normal(&self) -> [Ivl; 4] {
        std::array::from_fn(|i| {
            let rest = 15 & !(1usize << i);
            let minor = self
                .n
                .get(rest)
                .map_or_else(|| Ivl::from(0.0), Expansion::enclosure);
            // row `i` moves past the taken rows after it
            if (rest >> i).count_ones() % 2 == 1 {
                Ivl::from(0.0).sub_ulp(minor)
            } else {
                minor
            }
        })
    }

    /// What `c`'s columns with the coefficients `x`, moved into this plane, miss of
    /// `known - k per_k`, outward: `r - N (N.r) / (N.N) - known + k per_k` with `r` the stored
    /// columns' sum. Each `N.v` is a determinant, taken exactly.
    fn misses(&self, c: &Corner, x: &[f64], k: f64) -> [Ivl; 4] {
        let cols = c.sides.iter().flat_map(|s| &s.cols);
        let off = cols.zip(x).fold(Ivl::from(0.0), |s, (v, &x)| {
            let off = determinant(&wedge(&self.n, v, 1.0)).enclosure();
            s.add_ulp(off.mul_ulp(Ivl::from(x)))
        });
        let share = off.div_ulp(self.size).div_ulp(self.size);
        let mut out = c.misses(x, k);
        for (slot, n) in out.iter_mut().zip(self.normal()) {
            *slot = slot.sub_ulp(n.mul_ulp(share));
        }
        out
    }

    /// The reflection that takes the plane's unit normal to the last axis, up to sign: a
    /// column's last entry is then its part off the plane.
    fn turn(&self) -> impl Fn(&V4) -> V4 + use<> {
        let mut w = self.normal().map(|n| n.mid() / self.size.mid());
        w[3] += if w[3] < 0.0 { -1.0 } else { 1.0 };
        let dot = |a: &V4, b: &V4| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
        let ww = dot(&w, &w);
        move |v| sub(*v, mul(w, 2.0 * dot(&w, v) / ww))
    }
}

impl Corner {
    /// The one tangent plane both sides' columns lie in, from either side: each side's own, with
    /// the other's within its errors of it. `None` where there is one side, or where either
    /// reading fails: planes that differ, or that are not resolved.
    fn planes(&self) -> Option<[Plane; 2]> {
        let [p, q] = self.sides.as_slice() else {
            return None;
        };
        Some([Plane::of(p, q)?, Plane::of(q, p)?])
    }

    /// What the stored columns with the coefficients `x` miss of `known - k per_k`, outward.
    fn misses(&self, x: &[f64], k: f64) -> [Ivl; 4] {
        let mut out = self.known.map(|b| Ivl::from(-b));
        let cols = self.sides.iter().flat_map(|s| &s.cols);
        for (v, x) in cols.zip(x.iter().copied()).chain([(&self.per_k, k)]) {
            for (slot, &e) in out.iter_mut().zip(v) {
                *slot = slot.add_ulp(Ivl::from(e).mul_ulp(Ivl::from(x)));
            }
        }
        out
    }

    /// This corner's rows: its sides' columns, `per_k` and `known`, in the frame of its plane
    /// where it has one. There the sides' columns have no part off the plane: their last
    /// entries are 0, not rounded to it, while `per_k` and `known` keep theirs.
    fn posed(&self, plane: Option<&Plane>) -> (Vec<V4>, V4, V4) {
        let cols = self.sides.iter().flat_map(|s| s.cols);
        match plane {
            None => (cols.collect(), self.per_k, self.known),
            Some(p) => {
                let turn = p.turn();
                let flat = |v: V4| {
                    let [x, y, z, _] = turn(&v);
                    [x, y, z, 0.0]
                };
                (
                    cols.map(flat).collect(),
                    turn(&self.per_k),
                    turn(&self.known),
                )
            }
        }
    }
}

/// The table of the corners' rows: each side's three unknowns, corner after corner, then `k`
/// where it is asked for.
fn table(rows: &[(Vec<V4>, V4, V4)], want_k: bool) -> (Vec<Vec<f64>>, Vec<f64>) {
    let sides: usize = rows.iter().map(|r| r.0.len()).sum();
    let (mut a, mut b) = (Vec::new(), Vec::new());
    let mut before = 0;
    for (cols, per_k, known) in rows {
        for (i, &rhs) in known.iter().enumerate() {
            let at = |v: &V4| v.get(i).copied().unwrap_or(0.0);
            let mut row = vec![0.0; before];
            row.extend(cols.iter().map(at));
            row.resize(sides, 0.0);
            if want_k {
                row.push(at(per_k));
            }
            a.push(row);
            b.push(rhs);
        }
        before += cols.len();
    }
    (a, b)
}

/// Whether the coefficients `x` meet every corner's condition within `bound` over them all,
/// every figure rounded outward: each corner in its plane of `planes` ([`Plane::misses`]), or
/// on its stored columns where it has none. `x` is laid out as [`table`]'s unknowns.
///
/// It reads the exact plane, not the rows [`Corner::posed`] rounds into its frame: those only
/// give [`solve`] its candidate.
fn meets(
    corners: &[Corner],
    planes: &[Option<&Plane>],
    x: &[f64],
    want_k: bool,
    bound: f64,
) -> bool {
    let (mut left, k) = match x.split_last() {
        Some((&k, rest)) if want_k => (rest, k),
        _ => (x, 0.0),
    };
    let mut off = Vec::with_capacity(4 * corners.len());
    for (c, plane) in corners.iter().zip(planes) {
        let Some((own, rest)) = left.split_at_checked(3 * c.sides.len()) else {
            return false;
        };
        left = rest;
        off.extend(match plane {
            Some(p) => p.misses(c, own, k),
            None => c.misses(own, k),
        });
    }
    length(off.into_iter()).hi <= bound
}

/// Whether the corners' conditions are proved not to fit within `bound`. One corner that
/// cannot be met is enough, whatever the others are:
///
/// - its `known` is out of reach of its stored columns, whatever their coefficients
///   ([`out_of_reach`]);
/// - or its sides share a tangent plane, and the condition cannot be met in it. Both sides'
///   readings of the plane have to say so. The shared `k` is one number: where every corner
///   allows some `k` but no `k` is allowed by all of them, they do not fit either.
fn do_not_fit(corners: &[Corner], planes: &[Option<[Plane; 2]>], bound: f64) -> bool {
    let alone = corners.iter().any(|c| {
        let k = c.per_k.iter().any(|&x| x != 0.0).then_some(&c.per_k);
        let cols = c.sides.iter().flat_map(|s| &s.cols).chain(k);
        out_of_reach(cols, &c.known, bound)
    });
    let mut left = Some(Ivl::whole());
    for (c, planes) in corners.iter().zip(planes) {
        let Some([p, q]) = planes else {
            continue;
        };
        let here = match (p.allows(c, bound), q.allows(c, bound)) {
            (Some(a), Some(b)) => Some(a.hull(b)),
            (a, b) => a.or(b),
        };
        left = left.zip(here).and_then(|(a, b)| {
            let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
            (lo <= hi).then(|| Ivl::new(lo, hi))
        });
    }
    alone || left.is_none()
}

/// The solution of the corners' conditions within `bound` over them all, or which of three
/// answers they have instead (row `PF6158`):
///
/// - [`MixedStep::FieldUndefined`]: an entry, or the bound, is not a finite number;
/// - `unmet`: they are proved not to fit ([`do_not_fit`]);
/// - [`MixedStep::ConditionsUndecided`]: [`solve`]'s solution leaves more than `bound`, and
///   that is not proved of every solution. One may stand along a direction the solver dropped
///   (`1e-14` of the largest eigenvalue), or the sides' tangent planes may differ.
///
/// **The model.** The sides that meet at a corner are tangent to one plane there, and their
/// ribbons lie in it. The stored directions leave it by their rounding, which gives a corner's
/// six columns a fourth direction that only terms some `1e8` long could use. So where the two
/// sides' directions are one plane within the errors they were made with
/// ([`Corner::planes`]), the condition is posed in that plane, for the solve and for the proof
/// that it does not fit alike ([`Corner::posed`]). A solution is accepted where it meets the
/// bound in that exact plane and on the stored rows, both read outward ([`meets`]). Where the planes differ, or no errors are stated, the stored rows are all there is.
///
/// The answer is the same in every mode: nothing here is an estimate. Of the twists `unmet`
/// says that they cannot meet the tolerance in the common tangent plane. It does not say that
/// the stored table has no solution, nor that no smooth patch joins the sides.
// perf: a plane is two exact 4 x 4 determinants a column, on every corner; the proof runs only
// where the conditions are not met
fn conditions(corners: &[Corner], want_k: bool, bound: f64, unmet: MixedStep) -> Result<Vec<f64>> {
    let known = |x: &f64| x.is_finite();
    let stored: Vec<_> = corners.iter().map(|c| c.posed(None)).collect();
    let (a, b) = table(&stored, want_k);
    if !(bound.is_finite() && b.iter().all(known) && a.iter().flatten().all(known)) {
        return Err(unbuildable(MixedStep::FieldUndefined));
    }
    let planes: Vec<_> = corners.iter().map(Corner::planes).collect();
    // the better spanned of the two readings, whichever side is named first
    let best: Vec<_> = planes
        .iter()
        .map(|two| {
            two.as_ref()
                .map(|[p, q]| if q.spread > p.spread { q } else { p })
        })
        .collect();
    let posed: Vec<_> = corners
        .iter()
        .zip(&best)
        .map(|(c, plane)| c.posed(*plane))
        .collect();
    let (pa, pb) = table(&posed, want_k);
    let (x, _) = solve(&pa, &pb)?;
    let stored = vec![None; corners.len()];
    if meets(corners, &best, &x, want_k, bound) && meets(corners, &stored, &x, want_k, bound) {
        return Ok(x);
    }
    Err(unbuildable(if do_not_fit(corners, &planes, bound) {
        unmet
    } else {
        MixedStep::ConditionsUndecided
    }))
}

/// The first-order conditions' bound over the corner's size ([`first_order`]).
const FIRST_ORDER: f64 = 1e-9;

/// `SmMxSide`: a side of a corner face, its ribbon `g = alpha c + beta c' + gamma D`
/// (with `T` in `c'`'s place where the side has one).
#[derive(Debug, Clone, Default)]
pub struct Side {
    /// `c`: the side, on `[0, 1]`, end weights 1.
    pub c: Crv,
    /// `D`: its transversal direction field.
    pub dir: Crv,
    /// `bShared`: `D` is the field `M = A + k B` shared along X-V.
    pub shared: bool,
    /// `v`: alpha, beta, gamma at `u = 0, 1`.
    pub val: [[f64; 3]; 2],
    /// `d`: their derivatives.
    pub der: [[f64; 3]; 2],
    /// `Dv`: `D` at the ends.
    pub dir_val: [V4; 2],
    /// `Dd`: `D'` at the ends.
    pub dir_der: [V4; 2],
    /// `Dk`: `D'`'s part per unit of k at the ends.
    pub dir_k: [V4; 2],
    /// How far `c`, `c'` (or `T`) and `D` at the ends may stand from the exact directions they
    /// are read from ([`image_errors`]). 0 where none is stated: such a side shares a tangent
    /// plane with another only exactly.
    pub err: [[f64; 3]; 2],
    /// `T`: the cross field in `c'`'s place, where `c` is only C1.
    pub t: Crv,
    /// `bT`.
    pub has_t: bool,
}

/// `sm_MxSideEnds`: the side's `D` at its ends (an unshared side's own).
pub fn side_ends(s: &mut Side) -> Result<()> {
    let d = deriv(&s.dir)?;
    for (e, ((val, der), dk)) in s
        .dir_val
        .iter_mut()
        .zip(s.dir_der.iter_mut())
        .zip(s.dir_k.iter_mut())
        .enumerate()
    {
        *val = eval(&s.dir, e as f64)?;
        *der = eval(&d, e as f64)?;
        *dk = V4::default();
    }
    Ok(())
}

/// How far the stored `c`, `c'` and `D` of a side stand from exact ones, at both its ends: the
/// side is `c`, the image in `srf` of the curve `pc` in its parameters (polynomial, over
/// `[0, 1]`) times a scalar, and `dir` is the patch's `S_u` along `pc`.
///
/// `S`, `S_u` and `S_v` at the end are enclosed from the patch's control points, each known to
/// one unit in the last place of the largest coordinate of its patch: they are rounded sums of
/// coordinates of that size. `c = r S(pc)` and `c' = r (S_u u' + S_v v') + r' S`, with `r` and
/// `r'` the ones that give the stored weights (`r` moves `c'` along `c` only, inside its
/// span). An error is the distance from the stored column to the farthest value enclosed, so it
/// holds the composition's, the differences' and the scalar's roundings. Nothing of another
/// side is read, and an infinite figure is given as 0, none stated.
pub fn image_errors(srf: &Srf, pc: &Crv, c: &Crv, dir: &Crv) -> Result<[[f64; 3]; 2]> {
    let d = deriv(c)?;
    let slopes = deriv(pc)?;
    let mut out = [[0.0; 3]; 2];
    let last_piece = c.seg.len().checked_sub(1).ok_or_else(out_of_table)?;
    for (e, (slot, s)) in out.iter_mut().zip([0, last_piece]).enumerate() {
        let t = e as f64;
        // the patch the side's end piece runs in, as [`compose`] reads it
        let q = eval(pc, 0.5 * (*g(&c.brk, s)? + *g(&c.brk, s + 1)?))?;
        let (i, j) = patch_at(srf, q[0] / q[3], q[1] / q[3])?;
        let uv = eval(pc, t)?;
        let [p, pu, pv] = enclosed(srf, (i, j), [uv[0], uv[1]])?;
        // `pc`'s own derivative at its end: one difference of stored doubles and a product
        let v = eval(&slopes, t)?;
        let [du, dv] = [v[0], v[1]].map(|x| Ivl::outward_ulp(x.next_down(), x.next_up()));
        let (c0, c1, d0) = (eval(c, t)?, eval(&d, t)?, eval(dir, t)?);
        let along: [Ivl; 4] = core::array::from_fn(|k| match (pu.get(k), pv.get(k)) {
            (Some(&a), Some(&b)) => a.mul_ulp(du).add_ulp(b.mul_ulp(dv)),
            _ => Ivl::whole(),
        });
        let r = Ivl::from(c0[3]).div_ulp(p[3]);
        let r1 = Ivl::from(c1[3]).sub_ulp(r.mul_ulp(along[3])).div_ulp(p[3]);
        let off = |stored: &V4, exact: &mut dyn Iterator<Item = Ivl>| {
            let far = length(
                stored
                    .iter()
                    .zip(exact)
                    .map(|(&x, y)| Ivl::from(Ivl::from(x).sub_ulp(y).mag())),
            )
            .hi;
            if far.is_finite() { far } else { 0.0 }
        };
        *slot = [
            off(&c0, &mut p.iter().map(|&x| r.mul_ulp(x))),
            off(
                &c1,
                &mut along
                    .iter()
                    .zip(&p)
                    .map(|(&a, &x)| r.mul_ulp(a).add_ulp(r1.mul_ulp(x))),
            ),
            off(&d0, &mut pu.iter().copied()),
        ];
    }
    Ok(out)
}

/// `S`, `S_u` and `S_v` of `srf`'s patch `(i, j)` at `(u, v)`, homogeneous, enclosed for every
/// patch whose control points are within one unit in the last place of the largest coordinate
/// of the stored ones ([`image_errors`]).
fn enclosed(srf: &Srf, (i, j): (usize, usize), [u, v]: [f64; 2]) -> Result<[[Ivl; 4]; 3]> {
    let pts = srf.at(i, j)?;
    let size = pts.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    let known = size * f64::EPSILON;
    let mut net: Vec<Vec<[Ivl; 4]>> = pts
        .chunks(srf.dv + 1)
        .map(|row| {
            row.iter()
                .map(|p| p.map(|x| Ivl::outward_ulp(x - known, x + known)))
                .collect()
        })
        .collect();
    let (ends_u, ends_v) = (
        [*g(&srf.ub, i)?, *g(&srf.ub, i + 1)?],
        [*g(&srf.vb, j)?, *g(&srf.vb, j + 1)?],
    );
    // de Casteljau in `v`, then in `u`: the value and the derivative
    let mut rows = Vec::with_capacity(net.len());
    for row in &mut net {
        rows.push(casteljau(row, ends_v, v)?);
    }
    let mut value: Vec<_> = rows.iter().map(|r| r[0]).collect();
    let mut across: Vec<_> = rows.iter().map(|r| r[1]).collect();
    let [p, pu] = casteljau(&mut value, ends_u, u)?;
    let [pv, _] = casteljau(&mut across, ends_u, u)?;
    Ok([p, pu, pv])
}

/// A Bezier segment over `[a, b]` with enclosed points, and its derivative, at `t`.
fn casteljau(b: &mut Vec<[Ivl; 4]>, [t0, t1]: [f64; 2], t: f64) -> Result<[[Ivl; 4]; 2]> {
    let len = Ivl::from(t1).sub_ulp(Ivl::from(t0));
    let at = Ivl::from(t).sub_ulp(Ivl::from(t0)).div_ulp(len);
    let back = Ivl::from(t1).sub_ulp(Ivl::from(t)).div_ulp(len);
    let combine = |p: &[Ivl; 4], q: &[Ivl; 4], a: Ivl, b: Ivl| -> [Ivl; 4] {
        let mut r = *p;
        for (x, &y) in r.iter_mut().zip(q) {
            *x = x.mul_ulp(a).add_ulp(y.mul_ulp(b));
        }
        r
    };
    let n = b.len().checked_sub(1).ok_or_else(out_of_table)?;
    let mut slope = [Ivl::from(0.0); 4];
    while b.len() > 1 {
        if let [p, q] = b.as_slice() {
            let rate = Ivl::from(n as f64).div_ulp(len);
            slope = combine(p, q, Ivl::from(0.0).sub_ulp(rate), rate);
        }
        *b = b
            .iter()
            .zip(b.iter().skip(1))
            .map(|(p, q)| combine(p, q, back, at))
            .collect();
    }
    Ok([first(b)?, slope])
}

/// `sm_MxCrvDerivAt`: the `k`-th derivative of `c` at `t`.
pub fn crv_deriv_at(c: &Crv, t: f64, k: usize) -> Result<V4> {
    let mut r = c.clone();
    for _ in 0..k {
        r = deriv(&r)?;
    }
    eval(&r, t)
}

/// `sm_MxFirstOrder`: `alpha c + beta c' + gamma D` at the side's end `e` = `target`,
/// the first-order corner condition (residual within [`FIRST_ORDER`] of `scale`).
///
/// # Errors
///
/// [`conditions`]'s, [`MixedStep::SideLeavesTangentPlane`] where they do not fit.
pub fn first_order(s: &mut Side, e: usize, target: V4, scale: f64) -> Result<()> {
    let t = e as f64;
    let c = eval(&s.c, t)?;
    let c1 = if s.has_t {
        eval(&s.t, t)?
    } else {
        crv_deriv_at(&s.c, t, 1)?
    };
    let d = *g(&s.dir_val, e)?;
    let corner = Corner {
        sides: vec![Spread {
            cols: [c, c1, d],
            err: [0.0; 3],
        }],
        known: target,
        per_k: V4::default(),
    };
    let x = conditions(
        &[corner],
        false,
        FIRST_ORDER * scale,
        MixedStep::SideLeavesTangentPlane,
    )?;
    let slot = gm(&mut s.val, e)?;
    for (k, sl) in slot.iter_mut().take(3).enumerate() {
        *sl = *g(&x, k)?;
    }
    Ok(())
}

/// `SmMxTwistTerm`: one ribbon end in a twist equation: its side (an index into the
/// caller's sides), which end, and the sign it enters with.
#[derive(Debug, Clone, Copy)]
pub struct TwistTerm {
    /// `pS`.
    pub side: usize,
    /// `e`.
    pub e: usize,
    /// `sign`.
    pub sign: f64,
}

/// `sm_MxTwists`: the twists at corners, each equation's two terms' `sign * g'(e)`
/// summing to 0; the unknowns each term's `(alpha', beta', gamma')` and, with
/// `want_k`, the shared scalar k of the field `M = A + k B` (returned). Residual within
/// `1e-8 scale`.
///
/// # Errors
///
/// [`conditions`]'s, [`MixedStep::TwistsIncompatible`] where they do not fit.
pub fn twists(sides: &mut [Side], eqs: &[[TwistTerm; 2]], scale: f64, want_k: bool) -> Result<f64> {
    let terms: Vec<TwistTerm> = eqs.iter().flat_map(|q| q.iter().copied()).collect();
    let mut corners = Vec::new();
    for eq in eqs {
        let mut corner = Corner {
            sides: Vec::new(),
            known: V4::default(),
            per_k: V4::default(),
        };
        for term in eq {
            let s = g(sides, term.side)?;
            let t = term.e as f64;
            let c = eval(&s.c, t)?;
            let c1 = crv_deriv_at(&s.c, t, 1)?;
            // beta's field and its derivative: T where the side has one, else c' and c''
            let f = if s.has_t { eval(&s.t, t)? } else { c1 };
            let f1 = if s.has_t {
                crv_deriv_at(&s.t, t, 1)?
            } else {
                crv_deriv_at(&s.c, t, 2)?
            };
            let d = *g(&s.dir_val, term.e)?;
            let [al, be, ga] = *g(&s.val, term.e)?;
            let known = add(
                add(mul(c1, al), mul(f1, be)),
                mul(*g(&s.dir_der, term.e)?, ga),
            );
            corner.sides.push(Spread {
                cols: [c, f, d].map(|v| mul(v, term.sign)),
                err: *g(&s.err, term.e)?,
            });
            if want_k {
                let part = mul(*g(&s.dir_k, term.e)?, term.sign * ga);
                corner.per_k = add(corner.per_k, part);
            }
            corner.known = sub(corner.known, mul(known, term.sign));
        }
        corners.push(corner);
    }
    let x = conditions(
        &corners,
        want_k,
        1e-8 * scale,
        MixedStep::TwistsIncompatible,
    )?;
    for (i, term) in terms.iter().enumerate() {
        let s = gm(sides, term.side)?;
        let slot = gm(&mut s.der, term.e)?;
        for (k, sl) in slot.iter_mut().take(3).enumerate() {
            *sl = *g(&x, 3 * i + k)?;
        }
    }
    if want_k { last(&x) } else { Ok(0.0) }
}

/// `sm_MxRibbon`: the side's cross-derivative ribbon.
pub fn ribbon(s: &Side) -> Result<Crv> {
    let a = hermite(s.val[0][0], s.val[1][0], s.der[0][0], s.der[1][0]);
    let b = hermite(s.val[0][1], s.val[1][1], s.der[0][1], s.der[1][1]);
    let gm_ = hermite(s.val[0][2], s.val[1][2], s.der[0][2], s.der[1][2]);
    let mut r = times(&a, &s.c)?;
    let field = if s.has_t { s.t.clone() } else { deriv(&s.c)? };
    r = sum(&r, &times(&b, &field)?, 1.0, 1.0)?;
    r = sum(&r, &times(&gm_, &s.dir)?, 1.0, 1.0)?;
    Ok(r)
}

/// `sm_MxSrfMapU`: `f` applied to each column of control points in u (each a curve).
fn srf_map_u(srf: &Srf, f: &dyn Fn(&Crv) -> Result<Crv>) -> Result<Srf> {
    let nus = srf.ub.len().checked_sub(1).ok_or_else(out_of_table)?;
    let nvs = srf.vb.len().checked_sub(1).ok_or_else(out_of_table)?;
    let mut r = Srf {
        dv: srf.dv,
        vb: srf.vb.clone(),
        ..Srf::default()
    };
    for j in 0..nvs {
        for b in 0..=srf.dv {
            let mut c = Crv {
                brk: srf.ub.clone(),
                seg: Vec::new(),
            };
            for i in 0..nus {
                let pts = srf.at(i, j)?;
                let mut z = Bez::new();
                for a in 0..=srf.du {
                    z.push(*g(pts, a * (srf.dv + 1) + b)?);
                }
                c.seg.push(z);
            }
            let m = f(&c)?;
            if r.p.is_empty() {
                r.du = m.deg().ok_or_else(out_of_table)?;
                r.ub.clone_from(&m.brk);
                let nm = m.brk.len().checked_sub(1).ok_or_else(out_of_table)?;
                r.p = vec![vec![V4::default(); (r.du + 1) * (r.dv + 1)]; nm * nvs];
            }
            for (i, seg) in m.seg.iter().enumerate() {
                for a in 0..=r.du {
                    *gm(gm(&mut r.p, i * nvs + j)?, a * (r.dv + 1) + b)? = *g(seg, a)?;
                }
            }
        }
    }
    Ok(r)
}

/// `sm_MxSrfTranspose`.
pub fn srf_transpose(srf: &Srf) -> Result<Srf> {
    let nus = srf.ub.len().checked_sub(1).ok_or_else(out_of_table)?;
    let nvs = srf.vb.len().checked_sub(1).ok_or_else(out_of_table)?;
    let mut r = Srf {
        du: srf.dv,
        dv: srf.du,
        ub: srf.vb.clone(),
        vb: srf.ub.clone(),
        p: vec![vec![V4::default(); (srf.dv + 1) * (srf.du + 1)]; nus * nvs],
    };
    for i in 0..nus {
        for j in 0..nvs {
            let pts = srf.at(i, j)?;
            for a in 0..=srf.du {
                for b in 0..=srf.dv {
                    *gm(gm(&mut r.p, j * nus + i)?, b * (r.dv + 1) + a)? =
                        *g(pts, a * (srf.dv + 1) + b)?;
                }
            }
        }
    }
    Ok(r)
}

/// `sm_MxSrfMapV`.
fn srf_map_v(srf: &Srf, f: &dyn Fn(&Crv) -> Result<Crv>) -> Result<Srf> {
    srf_transpose(&srf_map_u(&srf_transpose(srf)?, f)?)
}

/// `sm_MxSrfCommon`: refined to the breaks and elevated to the degrees, direction by
/// direction.
fn srf_common(srf: &Srf, ub: &[f64], du: usize, vb: &[f64], dv: usize) -> Result<Srf> {
    let r = srf_map_u(srf, &|c| elevate(&refine(c, ub)?, du))?;
    srf_map_v(&r, &|c| elevate(&refine(c, vb)?, dv))
}

/// `sm_MxTensorU`: the sum over k of `curves[k](u)` times the cubic Bernstein row
/// `h[k](v)`.
fn tensor_u(mut curves: Vec<Crv>, h: &[[f64; 4]; 4]) -> Result<Srf> {
    for _pass in 0..2 {
        for k in 1..curves.len() {
            let (head, tail) = curves.split_at_mut(k);
            common(gm(head, 0)?, gm(tail, 0)?)?;
        }
    }
    let c0 = g(&curves, 0)?;
    let mut s = Srf {
        du: c0.deg().ok_or_else(out_of_table)?,
        dv: 3,
        ub: c0.brk.clone(),
        vb: vec![0.0, 1.0],
        p: Vec::new(),
    };
    for i in 0..c0.seg.len() {
        let mut pts = vec![V4::default(); (s.du + 1) * 4];
        for a in 0..=s.du {
            for b in 0..4 {
                for (k, ck) in curves.iter().enumerate() {
                    let slot = gm(&mut pts, a * 4 + b)?;
                    *slot = add(*slot, mul(*g(g(&ck.seg, i)?, a)?, *g(g(h, k)?, b)?));
                }
            }
        }
        s.p.push(pts);
    }
    Ok(s)
}

/// `sm_MxSrfSum`: `A + sb B`.
fn srf_sum(a: &Srf, b: &Srf, sb: f64) -> Result<Srf> {
    let ub = union(&a.ub, &b.ub);
    let vb = union(&a.vb, &b.vb);
    let du = a.du.max(b.du);
    let dv = a.dv.max(b.dv);
    let mut a = srf_common(a, &ub, du, &vb, dv)?;
    let b = srf_common(b, &ub, du, &vb, dv)?;
    for (p, pts) in a.p.iter_mut().enumerate() {
        let other = g(&b.p, p)?;
        for (k, q) in pts.iter_mut().enumerate() {
            *q = add(*q, mul(*g(other, k)?, sb));
        }
    }
    Ok(a)
}

/// `sm_MxCoons`: the bicubically blended Coons patch of four sides (`v = 0`, `v = 1`,
/// `u = 0`, `u = 1`) and their ribbons.
pub fn coons(c0: &Side, c1: &Side, d0: &Side, d1: &Side) -> Result<Srf> {
    let r = [ribbon(c0)?, ribbon(c1)?, ribbon(d0)?, ribbon(d1)?];
    blend(
        [&c0.c, &c1.c, &d0.c, &d1.c],
        [&r[0], &r[1], &r[2], &r[3]],
        false,
    )
}

/// The bicubically blended Coons patch of four sides (`v = 0`, `v = 1`, `u = 0`, `u = 1`,
/// as [`coons`]) and the ribbons given across them, each corner's twist the `v` side's
/// ribbon's derivative there: the patch meets every ribbon exactly where the corners' data
/// agree (each ribbon's end the neighbour's derivative, the two ribbons' derivatives one).
///
/// # Errors
///
/// [`MixedStep::Table`] for a side or ribbon with no segment.
pub fn coons_ribbons(c: [&Crv; 4], r: [&Crv; 4]) -> Result<Srf> {
    blend(c, r, false)
}

/// The bicubically blended Coons patch of four sides (`v = 0`, `v = 1`, `u = 0`, `u = 1`,
/// as [`coons`]) and the ribbons given across them, each corner's twist the mean of its two
/// ribbons' derivatives there: the pin's `sm_CreateCoonsSrf` (NLib's mean twist), on the
/// homogeneous sides and ribbons. Where the ribbons' twists disagree the patch meets
/// neither ribbon exactly next to that corner.
///
/// # Errors
///
/// [`MixedStep::Table`] for a side or ribbon with no segment.
pub fn coons_mean(c: [&Crv; 4], r: [&Crv; 4]) -> Result<Srf> {
    blend(c, r, true)
}

/// The bicubically blended Coons patch of four rational sides `c` (`v = 0`, `v = 1`, `u = 0`,
/// `u = 1`) and their Euclidean cross-derivative fields `f` (weightless, in the same order),
/// blended in Euclidean space with the fields' mean twists, as `sm_CreateCoonsSrf` blends the
/// non-rational sides `SmBSplineSurface::CornerBlend4` makes of them: held exactly as the
/// rational patch over the product `Wu(u) Wv(v)` of the sides' weights (row `PF2327`). Each
/// direction's terms are a Coons sum over its own sides' weights, `Wu = w_c0 w_c1` and
/// `Wv = w_d0 w_d1`, so `S = A / Wu + B / Wv - C = (A Wv + B Wu - C Wu Wv) / (Wu Wv)`.
pub fn coons_euclid(c: [&Crv; 4], f: [&Crv; 4]) -> Result<Srf> {
    let [c0, c1, d0, d1] = c;
    let [f0, f1, g0, g1] = f;
    let h: [[f64; 4]; 4] = [
        [1.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 1.0],
        [0.0, 1.0 / 3.0, 0.0, 0.0],
        [0.0, 0.0, -1.0 / 3.0, 0.0],
    ];
    // perf: a side whose weights are all one value has that constant as its weight, of
    // degree 0, so a polynomial side's terms keep its degree (the corner patch of four
    // non-rational sides is bicubic, not of degree 7 or more: row PF5207); the same patch
    let w = |x: &Crv| {
        let w0 = x.seg.first().and_then(|s| s.first()).map(|q| q[3]);
        match w0 {
            Some(w0) if x.seg.iter().flatten().all(|q| q[3] == w0) => constant([w0, 0.0, 0.0, 0.0]),
            _ => map(x, |q| [q[3], 0.0, 0.0, 0.0]),
        }
    };
    let wu = times(&w(c0), &w(c1))?;
    let wv = times(&w(d0), &w(d1))?;
    // A and B in homogeneous form, their weights Wu and Wv (H0 + H1 = 1)
    let p1 = tensor_u(
        vec![
            times(&w(c1), c0)?,
            times(&w(c0), c1)?,
            times(&wu, f0)?,
            times(&wu, f1)?,
        ],
        &h,
    )?;
    let p2 = srf_transpose(&tensor_u(
        vec![
            times(&w(d1), d0)?,
            times(&w(d0), d1)?,
            times(&wv, g0)?,
            times(&wv, g1)?,
        ],
        &h,
    )?)?;
    // the corners' Euclidean data: positions, S_u, S_v and the fields' mean S_uv
    let euclid = |x: &Crv, t: f64| -> Result<(V4, V4)> {
        let q = eval(x, t)?;
        let d = crv_deriv_at(x, t, 1)?;
        let p = project(q);
        let w = q[3];
        Ok((
            point(p, 1.0),
            [
                (d[0] - p.x * d[3]) / w,
                (d[1] - p.y * d[3]) / w,
                (d[2] - p.z * d[3]) / w,
                0.0,
            ],
        ))
    };
    let ac = [(c0, f0), (c1, f1)];
    let ad = [(d0, g0), (d1, g1)];
    let mut pts = vec![V4::default(); 16];
    for (i, &(di, gi)) in ad.iter().enumerate() {
        for (j, &(cj, fj)) in ac.iter().enumerate() {
            let (sp, su) = euclid(cj, i as f64)?;
            let (_, sv) = euclid(di, j as f64)?;
            let suv = mul(
                add(
                    crv_deriv_at(fj, i as f64, 1)?,
                    crv_deriv_at(gi, j as f64, 1)?,
                ),
                0.5,
            );
            let hv = |k: usize, a: usize| -> Result<f64> { Ok(*g(g(&h, k)?, a)?) };
            for a in 0..4 {
                for b in 0..4 {
                    let slot = gm(&mut pts, a * 4 + b)?;
                    *slot = add(*slot, mul(sp, hv(i, a)? * hv(j, b)?));
                    *slot = add(*slot, mul(su, hv(2 + i, a)? * hv(j, b)?));
                    *slot = add(*slot, mul(sv, hv(i, a)? * hv(2 + j, b)?));
                    *slot = add(*slot, mul(suv, hv(2 + i, a)? * hv(2 + j, b)?));
                }
            }
        }
    }
    let p12 = Srf {
        du: 3,
        dv: 3,
        ub: vec![0.0, 1.0],
        vb: vec![0.0, 1.0],
        p: vec![pts],
    };
    let by_wu = |x: &Crv| times(&wu, x);
    let by_wv = |x: &Crv| times(&wv, x);
    let p1 = srf_map_v(&p1, &by_wv)?;
    let p2 = srf_map_u(&p2, &by_wu)?;
    let p12 = srf_map_v(&srf_map_u(&p12, &by_wu)?, &by_wv)?;
    srf_sum(&srf_sum(&p1, &p2, 1.0)?, &p12, -1.0)
}

/// [`coons`] and [`coons_mean`]: the sides `c` and ribbons `r` in `v = 0`, `v = 1`, `u = 0`,
/// `u = 1` order, the twists the `v` sides' ribbons' (or, `mean`, both ribbons' mean).
fn blend(c: [&Crv; 4], r: [&Crv; 4], mean: bool) -> Result<Srf> {
    let [c0, c1, d0, d1] = c;
    let [r0, r1, s0, s1] = r;
    // cubic Hermite blends in Bernstein form: H0, H1 (values), H~0, H~1 (derivatives)
    let h: [[f64; 4]; 4] = [
        [1.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 1.0],
        [0.0, 1.0 / 3.0, 0.0, 0.0],
        [0.0, 0.0, -1.0 / 3.0, 0.0],
    ];
    let p1 = tensor_u(vec![c0.clone(), c1.clone(), r0.clone(), r1.clone()], &h)?;
    let p2 = srf_transpose(&tensor_u(
        vec![d0.clone(), d1.clone(), s0.clone(), s1.clone()],
        &h,
    )?)?;
    // the corners' data: positions, S_u, S_v, S_uv
    let mut sp = [[V4::default(); 2]; 2];
    let mut su = [[V4::default(); 2]; 2];
    let mut sv = [[V4::default(); 2]; 2];
    let mut suv = [[V4::default(); 2]; 2];
    let ac = [(c0, r0), (c1, r1)];
    let ad = [(d0, s0), (d1, s1)];
    for (i, (((spr, sur), svr), suvr)) in sp
        .iter_mut()
        .zip(su.iter_mut())
        .zip(sv.iter_mut())
        .zip(suv.iter_mut())
        .enumerate()
    {
        let di = *g(&ad, i)?;
        for (j, (((spv, suvl), svv), suvv)) in spr
            .iter_mut()
            .zip(sur.iter_mut())
            .zip(svr.iter_mut())
            .zip(suvr.iter_mut())
            .enumerate()
        {
            let cj = *g(&ac, j)?;
            *spv = eval(cj.0, i as f64)?;
            *suvl = crv_deriv_at(cj.0, i as f64, 1)?;
            *svv = crv_deriv_at(di.0, j as f64, 1)?;
            *suvv = crv_deriv_at(cj.1, i as f64, 1)?;
            if mean {
                *suvv = mul(add(*suvv, crv_deriv_at(di.1, j as f64, 1)?), 0.5);
            }
        }
    }
    let hv = |i: usize, a: usize| -> Result<f64> { Ok(*g(g(&h, i)?, a)?) };
    let at = |m: &[[V4; 2]; 2], i: usize, j: usize| -> Result<V4> { Ok(*g(g(m, i)?, j)?) };
    let mut pts = vec![V4::default(); 16];
    for a in 0..4 {
        for b in 0..4 {
            for i in 0..2 {
                for j in 0..2 {
                    let slot = gm(&mut pts, a * 4 + b)?;
                    *slot = add(*slot, mul(at(&sp, i, j)?, hv(i, a)? * hv(j, b)?));
                    *slot = add(*slot, mul(at(&su, i, j)?, hv(2 + i, a)? * hv(j, b)?));
                    *slot = add(*slot, mul(at(&sv, i, j)?, hv(i, a)? * hv(2 + j, b)?));
                    *slot = add(*slot, mul(at(&suv, i, j)?, hv(2 + i, a)? * hv(2 + j, b)?));
                }
            }
        }
    }
    let p12 = Srf {
        du: 3,
        dv: 3,
        ub: vec![0.0, 1.0],
        vb: vec![0.0, 1.0],
        p: vec![pts],
    };
    srf_sum(&srf_sum(&p1, &p2, 1.0)?, &p12, -1.0)
}

/// A piecewise Bezier's full knot vector: its breaks, the ends `d + 1` times and each
/// inner break `d` times.
fn bezier_knots(brk: &[f64], d: usize) -> Result<KnotVector> {
    let mut k = Vec::new();
    for (i, &b) in brk.iter().enumerate() {
        let m = if i == 0 || i + 1 == brk.len() {
            d + 1
        } else {
            d
        };
        for _ in 0..m {
            k.push(b);
        }
    }
    KnotVector::new(d, k).map_err(|_| out_of_table())
}

/// `sm_MxSrfToBSpline`: the patches as one rational B-spline surface (`SM_ERR` where a
/// weight is not positive).
pub fn srf_to_bspline(srf: &Srf) -> Result<NurbsSurface<3>> {
    let nus = srf.ub.len().checked_sub(1).ok_or_else(out_of_table)?;
    let nvs = srf.vb.len().checked_sub(1).ok_or_else(out_of_table)?;
    if nus == 0 || nvs == 0 || srf.du == 0 || srf.dv == 0 {
        return Err(out_of_table());
    }
    let n_u = nus * srf.du + 1;
    let n_v = nvs * srf.dv + 1;
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for ii in 0..n_u {
        for jj in 0..n_v {
            let i = (ii / srf.du).min(nus - 1);
            let j = (jj / srf.dv).min(nvs - 1);
            let q = *g(
                srf.at(i, j)?,
                (ii - i * srf.du) * (srf.dv + 1) + (jj - j * srf.dv),
            )?;
            if q[3].is_nan() || q[3] <= 0.0 {
                // Mixed corner: a face's weights are not all positive
                return Err(unbuildable(MixedStep::FaceWeightNotPositive));
            }
            pts.push([q[0], q[1], q[2]]);
            w.push(q[3]);
        }
    }
    let ku = bezier_knots(&srf.ub, srf.du)?;
    let kv = bezier_knots(&srf.vb, srf.dv)?;
    let pts = Net::new(n_u, n_v, pts).map_err(|_| out_of_table())?;
    let w = Net::new(n_u, n_v, w).map_err(|_| out_of_table())?;
    NurbsSurface::from_homogeneous(ku, kv, pts, w).map_err(|_| out_of_table())
}

/// A clamped NURBS surface's Bezier patches, the inverse of [`srf_to_bspline`] (row `SD17`,
/// scx's; the fork's `sm_MxSrfFromBSpline` is not taken): every inner break raised to the
/// degree in each direction by knot insertion, exact to rounding, a polynomial surface's
/// weights `1`. [`MixedStep::Table`] for a surface not clamped or of degree 0 in a
/// direction, or a knot insertion refused.
pub fn srf_from_nurbs(n: &NurbsSurface<3>) -> Result<Srf> {
    let mut cut = n.clone();
    let mut breaks = [Vec::new(), Vec::new()];
    for (axis, out) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut breaks) {
        let kv = n.knot_vector(axis);
        let d = kv.degree();
        if d == 0 || !kv.is_clamped() {
            return Err(out_of_table());
        }
        let (lo, hi) = (kv.domain().min(), kv.domain().max());
        for (k, mult) in kv.breakpoints() {
            out.push(k);
            if k > lo && k < hi && mult < d {
                cut = cut
                    .insert_knot(axis, k, d - mult)
                    .map_err(|_| out_of_table())?;
            }
        }
    }
    let [ub, vb] = breaks;
    let (du, dv) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let nus = ub.len().checked_sub(1).ok_or_else(out_of_table)?;
    let nvs = vb.len().checked_sub(1).ok_or_else(out_of_table)?;
    let homo = |r: usize, c: usize| -> Result<V4> {
        if let (Some(wp), Some(w)) = (cut.weighted_points(), cut.weights()) {
            let (Some(q), Some(&w)) = (wp.get(r, c), w.get(r, c)) else {
                return Err(out_of_table());
            };
            Ok([q[0], q[1], q[2], w])
        } else {
            let q = cut.points().get(r, c).ok_or_else(out_of_table)?;
            Ok([q[0], q[1], q[2], 1.0])
        }
    };
    let mut p = Vec::with_capacity(nus * nvs);
    for i in 0..nus {
        for j in 0..nvs {
            let mut patch = Vec::with_capacity((du + 1) * (dv + 1));
            for a in 0..=du {
                for b in 0..=dv {
                    patch.push(homo(i * du + a, j * dv + b)?);
                }
            }
            p.push(patch);
        }
    }
    Ok(Srf { du, dv, ub, vb, p })
}

/// A piecewise Bezier curve in homogeneous 3D as one rational B-spline curve: its breaks'
/// knots ([`bezier_knots`]), each joint's control point the earlier segment's last (row
/// `SD17`, scx's). [`MixedStep::Table`] where the segments' degrees differ or are 0, or a
/// weight is not positive.
pub fn crv_to_nurbs(c: &Crv) -> Result<scx_nurbs::NurbsCurve<3>> {
    let d = c.deg().ok_or_else(out_of_table)?;
    if d == 0 || c.brk.len() != c.seg.len() + 1 {
        return Err(out_of_table());
    }
    let mut weighted = Vec::with_capacity(c.seg.len() * d + 1);
    let mut weights = Vec::with_capacity(c.seg.len() * d + 1);
    for (s, seg) in c.seg.iter().enumerate() {
        if seg.len() != d + 1 {
            return Err(out_of_table());
        }
        for q in seg.iter().skip(usize::from(s > 0)) {
            if q[3].is_nan() || q[3] <= 0.0 {
                return Err(out_of_table());
            }
            weighted.push([q[0], q[1], q[2]]);
            weights.push(q[3]);
        }
    }
    let knots = bezier_knots(&c.brk, d)?;
    scx_nurbs::NurbsCurve::from_homogeneous(knots, weighted, weights).map_err(|_| out_of_table())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(a: [f64; 3], b: [f64; 3]) -> Crv {
        Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                point(Point3::new(a[0], a[1], a[2]), 1.0),
                point(Point3::new(b[0], b[1], b[2]), 1.0),
            ]],
        }
    }

    /// The pin's `union_does_not_panic_on_nan_breaks` (#35841): a sort that calls NaN equal
    /// to every number has no total order and may panic.
    #[test]
    fn a_union_of_breaks_with_nan_does_not_panic() {
        let mut a: Vec<f64> = (0..24).rev().map(|i| f64::from(i) * 0.1).collect();
        a.insert(12, f64::NAN);
        a.insert(5, f64::NAN);
        let got = union(&a, &[0.5]);
        let finite: Vec<f64> = got.into_iter().filter(|x| x.is_finite()).collect();
        assert_eq!(finite.len(), 24);
        assert!(finite.windows(2).all(|w| w[0] <= w[1]));
    }

    #[test]
    fn refine_and_elevate_keep_the_curve() {
        let c = elevate(&line([0.0, 0.0, 0.0], [2.0, 4.0, 6.0]), 3).unwrap();
        let r = refine(&c, &[0.25, 0.5]).unwrap();
        assert_eq!(r.brk, vec![0.0, 0.25, 0.5, 1.0]);
        for t in [0.1, 0.3, 0.6, 0.9] {
            let a = project(eval(&c, t).unwrap());
            let b = project(eval(&r, t).unwrap());
            assert!(a.distance(b) < 1e-14);
            assert!(a.distance(Point3::new(2.0 * t, 4.0 * t, 6.0 * t)) < 1e-14);
        }
    }

    #[test]
    fn unit_weights_makes_end_weights_one() {
        // a quarter circle's rational quadratic, weights 1, sqrt(1/2), 1 scaled by 2
        let w = 0.5f64.sqrt();
        let c = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                point(Point3::new(1.0, 0.0, 0.0), 2.0),
                point(Point3::new(1.0, 1.0, 0.0), 2.0 * w),
                point(Point3::new(0.0, 1.0, 0.0), 2.0),
            ]],
        };
        let u = unit_weights(&c).unwrap();
        assert!((eval(&u, 0.0).unwrap()[3] - 1.0).abs() < 1e-15);
        assert!((eval(&u, 1.0).unwrap()[3] - 1.0).abs() < 1e-15);
        for t in [0.2, 0.5, 0.7] {
            let p = project(eval(&u, t).unwrap());
            assert!((p.x * p.x + p.y * p.y - 1.0).abs() < 1e-14);
        }
    }

    #[test]
    fn solve_is_least_norm() {
        // x + y = 2 (one row): least-norm (1, 1)
        let (x, res) = solve(&[vec![1.0, 1.0]], &[2.0]).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-14 && (x[1] - 1.0).abs() < 1e-14);
        assert!(res < 1e-14);
    }

    const UNMET: MixedStep = MixedStep::TwistsIncompatible;
    const UNDECIDED: Result<Vec<f64>> = Err(MixedStep::ConditionsUndecided);

    /// A corner of one side with these columns, or of two with an error for each column.
    fn corner(sides: &[([V4; 3], f64)], known: V4) -> Corner {
        Corner {
            sides: sides
                .iter()
                .map(|&(cols, e)| Spread { cols, err: [e; 3] })
                .collect(),
            known,
            per_k: [0.0; 4],
        }
    }

    /// Two columns in the first two rows.
    fn pair(p: [f64; 2], q: [f64; 2]) -> [V4; 3] {
        [[p[0], p[1], 0.0, 0.0], [q[0], q[1], 0.0, 0.0], [0.0; 4]]
    }

    fn one(cols: [V4; 3], known: V4, bound: f64) -> Result<Vec<f64>> {
        conditions(&[corner(&[(cols, 0.0)], known)], false, bound, UNMET)
    }

    /// Row `PF6158`: a table the solver leaves unmet says nothing by itself. `x = 0`,
    /// `1e-10 y = 1` has the exact solution `(0, 1e10)`, along a direction [`solve`] drops:
    /// undecided at any bound under 1, never "do not fit". `x = 0`, `0 y = 1` does not fit: the
    /// direction is truly missing. A table with an entry that is no number says nothing.
    #[test]
    fn conditions_left_unmet_are_told_apart() {
        let up = [0.0, 1.0, 0.0, 0.0];
        for small in [1e-8, 1e-10, 1e-100, 5e-324, -1e-10] {
            for bound in [2e-9, 1e-8, 1e-2] {
                let got = one(pair([1.0, 0.0], [0.0, small]), up, bound);
                assert_eq!(got, UNDECIDED, "{small:e} {bound:e}");
            }
        }
        let flat = pair([1.0, 0.0], [0.0, 0.0]);
        assert_eq!(one(flat, up, 1e-8), Err(UNMET));
        let met = one(flat, [3.0, 0.0, 0.0, 0.0], 1e-8);
        assert_eq!(met, Ok(vec![3.0, 0.0, 0.0]));
        let undefined = Err(MixedStep::FieldUndefined);
        assert_eq!(one(flat, [0.0, f64::NAN, 0.0, 0.0], 1e-8), undefined);
        let endless = pair([1.0, 0.0], [0.0, f64::INFINITY]);
        assert_eq!(one(endless, up, 1e-8), undefined);
    }

    /// Row `PF6158`: the unit an unknown is read in does not choose the answer. Columns
    /// `(1, 0)` and `s (1, 1/16)` reach `(0, 1)` exactly, with `(-16, 16 / s)`: solved at
    /// `s = 1`, dropped by the solver at `s = 2^-30`, and never "do not fit". Nor are `(1, 0)`
    /// and `(1, e)` for any `e` but 0, however long the two terms that cancel.
    #[test]
    fn a_columns_length_never_makes_a_table_unfit() {
        let up = [0.0, 1.0, 0.0, 0.0];
        let of = |s: f64| one(pair([1.0, 0.0], [s, s / 16.0]), up, 1e-8);
        let x = of(1.0).unwrap();
        assert!((x[0] + 16.0).abs() < 1e-9 && (x[1] - 16.0).abs() < 1e-9);
        assert_eq!(of(1.0 / f64::from(1u32 << 30)), UNDECIDED);
        for long in [1e-3, 1.0, 1e3] {
            for e in [1e-8, 1e-15] {
                let got = one(pair([1.0, 0.0], [long, e * long]), up, 1e-8);
                assert_eq!(got, UNDECIDED, "{long:e} {e:e}");
            }
            let got = one(pair([1.0, 0.0], [long, 0.0]), up, 1e-8);
            assert_eq!(got, Err(UNMET), "{long:e}");
        }
    }

    /// Row `PF6158`: the first order's own criterion, a table of three columns: `b` off their
    /// span by the bound's own size, on both sides of it. The span is `x + y = z` in a frame no
    /// axis lies in, so the distance is `h / sqrt(3)`.
    #[test]
    fn three_columns_exclude_what_stands_off_their_span() {
        let cols = [
            [1.0, 0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0, 0.0],
            [3.0, -2.0, 1.0, 1.0],
        ];
        let off = |h: f64| [1.0, 1.0, 2.0 - h, 5.0];
        let root = 3f64.sqrt();
        assert!(one(cols, off(0.999e-6 * root), 1e-6).is_ok());
        assert_eq!(one(cols, off(1.001e-6 * root), 1e-6), Err(UNMET));
    }

    /// Row `PF6158`: each corner is read by its own columns. The first corner's equation misses
    /// its third direction; the second's has it, at `1e-9`, which the solver drops. Whatever the
    /// second's coefficient, the first does not fit. With the first corner met instead, the
    /// second's small direction keeps the answer undecided.
    #[test]
    fn each_corner_is_read_by_its_own_columns() {
        let axes =
            |x: f64, y: f64, z: f64| [[x, 0.0, 0.0, 0.0], [0.0, y, 0.0, 0.0], [0.0, 0.0, z, 0.0]];
        let up = [0.0, 0.0, 1.0, 0.0];
        let of = |third: f64| {
            let corners = [
                corner(&[(axes(1e6, 1e6, third), 0.0)], up),
                corner(&[(axes(1.0, 1.0, 1e-9), 0.0)], up),
            ];
            conditions(&corners, false, 1e-8, UNMET)
        };
        assert_eq!(of(0.0), Err(UNMET));
        assert_eq!(of(1e6), UNDECIDED);
    }

    /// The columns of the two sides of a corner in the plane `z = 0`, the second side's tilted
    /// out of it by `tilt` in its last column.
    fn sides(tilt: f64) -> [[V4; 3]; 2] {
        let p = [2.0, 3.0, 0.0, 1.0];
        [
            [p, [1.0, 0.5, 0.0, 0.0], [-0.25, 2.0, 0.0, 0.5]],
            [p, [0.5, 1.5, 0.0, 0.25], [1.0, -1.0, tilt, 0.0]],
        ]
    }

    /// Row `PF6158`: the twists in the common tangent plane. The second side's last column
    /// leaves the first's plane by a rounding, so the stored six reach every direction, with
    /// terms `1e15` long. Within the columns' errors the two planes are one: a miss of the
    /// bound square to it does not fit, one inside the bound is solved, either side first. A
    /// tilt past the errors, or none stated, is undecided, and so is a reading one side fails.
    #[test]
    fn twists_are_met_in_the_common_tangent_plane_or_not_at_all() {
        let of = |tilt: f64, err: f64, miss: f64| {
            let [p, q] = sides(tilt);
            let known = [0.5, -0.75, miss, 0.25];
            let run =
                |p, q| conditions(&[corner(&[(p, err), (q, err)], known)], false, 1e-8, UNMET);
            let (there, back) = (run(p, q), run(q, p));
            match (&there, &back) {
                (Ok(x), Ok(y)) => {
                    let swapped = y.iter().skip(3).chain(y.iter().take(3));
                    assert!(x.iter().zip(swapped).all(|(a, b)| (a - b).abs() < 1e-12));
                }
                _ => assert_eq!(there, back, "{tilt:e} {err:e} {miss:e}"),
            }
            there
        };
        let tilt = 4e-16;
        assert_eq!(of(tilt, 1e-15, 1.001e-8), Err(UNMET));
        assert_eq!(of(tilt, 1e-15, -1.001e-8), Err(UNMET));
        assert!(of(tilt, 1e-15, 0.999e-8).is_ok());
        // exactly one plane needs no errors
        assert_eq!(of(0.0, 0.0, 1.001e-8), Err(UNMET));
        // tilted just past the errors, and with none stated
        assert_eq!(of(1.01e-15, 1e-15, 1.001e-8), UNDECIDED);
        assert_eq!(of(tilt, 0.0, 1.001e-8), UNDECIDED);
        // tilted far enough that the stored table holds the miss: solved, as stored
        assert!(of(0.1, 1e-15, 1e-4).is_ok());
    }

    /// Row `PF6158`: what is accepted meets the bound in the exact plane, not in the rounded
    /// frame it was solved in. `known = (1, 0, 1 + d, 0)` with `d = 2^-26 + 2^-51` stands
    /// `d / sqrt 2 = 1.0536712441742e-8` off the plane `x = z`; the reflection's arithmetic
    /// reads 1.05367123914846e-8, and the stored six, leaning by `2^-46`, reach a little
    /// closer. A bound between is not met. It is not excluded either: in the other side's plane
    /// the miss is `2^-46 / sqrt 2` less.
    #[test]
    fn a_solution_is_accepted_in_the_exact_plane() {
        let two = |n: i32| f64::from_bits(u64::from((1023 + n).unsigned_abs()) << 52);
        let (e2, e4) = ([0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0]);
        let lean = 1.0 + two(-46);
        let p = [[1.0, 0.0, 1.0, 0.0], e2, e4];
        let q = [[1.0, 0.0, lean, 0.0], [0.125, 1.0, 0.125 * lean, 0.0], e4];
        let known = [1.0, 0.0, 1.0 + (two(-26) + two(-51)), 0.0];
        let err = two(-45);
        for [a, b] in [[p, q], [q, p]] {
            let of = |bound: f64| {
                let c = corner(&[(a, err), (b, err)], known);
                conditions(&[c], false, bound, UNMET)
            };
            assert_eq!(of(1.053_671_242_174_2e-8), UNDECIDED);
            assert!(of(1.0537e-8).is_ok());
            assert_eq!(of(1.0536e-8), Err(UNMET));
        }
    }

    /// Row `PF6158`: a side whose three directions are one line to their errors spans no plane,
    /// and what it would exclude is undecided, however exactly the other side lies in it.
    #[test]
    fn a_side_that_does_not_span_the_plane_excludes_nothing() {
        let p = [2.0, 3.0, 0.0, 1.0];
        let of = |lean: f64| {
            let near = [p, [1.0, 0.5, 0.0, 0.0], [1.0, 0.5 + lean, 0.0, 0.0]];
            let [_, q] = sides(4e-16);
            let c = corner(&[(near, 1e-15), (q, 1e-15)], [0.0, 0.0, 1e-7, 0.0]);
            conditions(&[c], false, 1e-8, UNMET)
        };
        assert_eq!(of(1.0), Err(UNMET));
        assert_eq!(of(1e-15), UNDECIDED);
    }

    /// Row `PF6158`: with a shared `k` a miss at `k = 0` proves nothing. One corner is met by
    /// `k = 2`; a second that asks for the same `k` is met with it; one that asks for another
    /// is not, though each alone is; and one that `k` does not move is excluded by itself.
    #[test]
    fn a_shared_k_is_one_number_for_every_corner() {
        let of = |asks: &[(f64, f64)]| {
            let corners: Vec<Corner> = asks
                .iter()
                .map(|&(per_k, miss)| {
                    let [p, q] = sides(4e-16);
                    Corner {
                        per_k: [0.1, 0.2, per_k, 0.0],
                        ..corner(&[(p, 1e-15), (q, 1e-15)], [0.5, -0.75, miss, 0.25])
                    }
                })
                .collect();
            conditions(&corners, true, 1e-8, UNMET).map(|x| *x.last().unwrap())
        };
        let near = |k: Result<f64>, want: f64| (k.unwrap() - want).abs() < 1e-6;
        assert!(near(of(&[(1.0, 2.0)]), 2.0));
        assert!(near(of(&[(1.0, 2.0), (0.5, 1.0)]), 2.0));
        assert!(near(of(&[(0.5, 1.5)]), 3.0));
        assert_eq!(of(&[(1.0, 2.0), (0.5, 1.5)]), Err(UNMET));
        assert_eq!(of(&[(1.0, 2.0), (0.0, 1e-7)]), Err(UNMET));
    }

    /// Row `PF6158`: the errors stated for a side hold its directions' distance from the exact
    /// ones, and are their rounding's size. The patch is a quarter cylinder about `x` standing
    /// off the origin, tangent to `z = 0` along its edge `v = 0`; the side leaves that edge
    /// askew. Its directions there lie in `z = 0` within the errors.
    #[test]
    fn a_sides_errors_are_the_rounding_of_its_own_patch() {
        let w = 0.5f64.sqrt();
        let row = |x: f64| {
            [
                point(Point3::new(x, 7.3, 0.0), 1.0),
                point(Point3::new(x, 8.8, 0.0), w),
                point(Point3::new(x, 8.8, 1.5), 1.0),
            ]
        };
        let srf = Srf {
            du: 1,
            dv: 2,
            ub: vec![-1.0, 4.0],
            vb: vec![0.0, 1.0],
            p: vec![row(-1.0).into_iter().chain(row(4.0)).collect()],
        };
        let pc = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                [0.3, 0.0, 0.0, 1.0],
                [0.9, 1.0 / 3.0, 0.0, 1.0],
                [1.1, 2.0 / 3.0, 0.0, 1.0],
                [2.0, 1.0, 0.0, 1.0],
            ]],
        };
        let c = unit_weights(&compose(&srf, &pc).unwrap()).unwrap();
        let su = srf_transpose(&srf_deriv_v(&srf_transpose(&srf).unwrap()).unwrap()).unwrap();
        let dir = compose(&su, &pc).unwrap();
        let errs = image_errors(&srf, &pc, &c, &dir).unwrap();
        for (e, errs) in errs.iter().enumerate() {
            for (k, x) in errs.iter().enumerate() {
                assert!((1e-16..1e-12).contains(x), "end {e}, column {k}: {x:e}");
            }
        }
        let at = [
            eval(&c, 0.0).unwrap(),
            crv_deriv_at(&c, 0.0, 1).unwrap(),
            eval(&dir, 0.0).unwrap(),
        ];
        for (v, e) in at.iter().zip(errs[0]) {
            assert!(v[2].abs() <= e, "{v:?} {e:e}");
        }
        // a side moved off its patch by 1e-9 is stated to be
        let moved = map(&c, |q| [q[0], q[1], q[2] + 1e-9 * q[3], q[3]]);
        let far = image_errors(&srf, &pc, &moved, &dir).unwrap()[0][0];
        assert!((far - 1e-9).abs() < 1e-13, "{far:e}");
    }

    /// Row `PF2527` (docs/12 `mx-compose-unsorted-cuts`): a side running down `u` across two
    /// patch breaks is cut at both, so every piece is read in its own patch. On a zigzag
    /// (degree 1 in `u`, a kink at each break) a piece read past its patch's edge leaves the
    /// surface by the zigzag's turn.
    #[test]
    fn compose_cuts_a_side_at_every_break_it_crosses() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for (i, z) in [0.0, 1.0, 0.0, 1.0].into_iter().enumerate() {
            for y in [0.0, 1.0] {
                points.push([i as f64, y, z]);
            }
        }
        let n = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
        let srf = srf_from_nurbs(&n).unwrap();
        // from (2.9, 0.5) down to (0.1, 0.5): the breaks u = 2 and u = 1 in that order
        let pc = line([2.9, 0.5, 0.0], [0.1, 0.5, 0.0]);
        let c = compose(&srf, &pc).unwrap();
        for i in 0..=20 {
            let t = f64::from(i) / 20.0;
            let uv = [2.9 - 2.8 * t, 0.5];
            let want = n.point(uv, [scx_nurbs::Approach::Above; 2]).unwrap();
            let got = project(eval(&c, t).unwrap());
            let gap = got.distance(Point3::new(want[0], want[1], want[2]));
            assert!(gap < 1e-14, "t {t}: {gap:e}");
        }
    }

    /// The pin's #33900 test (`compose_splits_at_every_crossing_in_order`): a line in
    /// `(u, v)` crossing a `v` break before a `u` break is cut at both, in order. The surface
    /// is a tent in z over `v` (0 at `v` = 0 and 1, 1 at the break `v` = 0.3), flat in `u`, so
    /// each patch's z is linear in `v` and differs from its neighbour's: a piece read in the
    /// wrong patch is off the surface. The crossings come from Bernstein roots, so `v` = 0.3
    /// is found within rounding (5.6e-17 in the pin); 1e-12 holds that, and a skipped or
    /// misplaced crossing is off by at least 0.2.
    #[test]
    fn compose_cuts_a_side_at_a_v_break_before_a_u_break() {
        let ub = vec![0.0, 0.5, 1.0];
        let vb = vec![0.0, 0.3, 1.0];
        let z = |v: f64| if v <= 0.3 { v / 0.3 } else { (1.0 - v) / 0.7 };
        let mut p = Vec::new();
        for i in 0..2 {
            for j in 0..2 {
                let mut pts = Vec::new();
                for a in 0..2 {
                    for b in 0..2 {
                        let (u, v) = (ub[i + a], vb[j + b]);
                        pts.push(point(Point3::new(u, v, z(v)), 1.0));
                    }
                }
                p.push(pts);
            }
        }
        let srf = Srf {
            du: 1,
            dv: 1,
            ub,
            vb,
            p,
        };
        let c = compose(&srf, &line([0.0, 0.0, 0.0], [1.0, 1.0, 0.0])).unwrap();
        let want = [0.0, 0.3, 0.5, 1.0];
        assert_eq!(c.brk.len(), want.len(), "breaks {:?}", c.brk);
        for (got, want) in c.brk.iter().zip(want) {
            assert!((got - want).abs() < 1e-12, "breaks {:?}", c.brk);
        }
        for t in [0.1, 0.25, 0.35, 0.45, 0.6, 0.9] {
            let q = project(eval(&c, t).unwrap());
            assert!(
                q.distance(Point3::new(t, t, z(t))) < 1e-12,
                "t {t}: {q:?} vs z {}",
                z(t)
            );
        }
    }

    #[test]
    fn roots_finds_the_crossing() {
        let mut r = Vec::new();
        roots(&[0.0, 1.0], 0.25, 0.0, 1.0, 0, &mut r).unwrap();
        assert_eq!(r.len(), 1);
        assert!((r[0] - 0.25).abs() < 1e-15);
    }

    #[test]
    fn c1_keeps_a_c1_joint() {
        let c0 = elevate(&line([0.0, 0.0, 0.0], [2.0, 0.0, 0.0]), 2).unwrap();
        let mut c = refine(&c0, &[0.5]).unwrap();
        let before = c.clone();
        c1(&mut c, &mut []).unwrap();
        for (a, b) in c.seg.iter().flatten().zip(before.seg.iter().flatten()) {
            for k in 0..4 {
                assert!((a[k] - b[k]).abs() < 1e-14);
            }
        }
    }
}
