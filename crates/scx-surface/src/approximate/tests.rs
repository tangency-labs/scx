// Written for solidcorex. Apache-2.0.
//! FT7's truths (77 row FT7): a plane, a sphere and a torus written as [`SurfaceFn`]s, every
//! cell's bound judged against the closed form (the same-parameter distance from the source,
//! and the distance from the analytic surface), and an `f64`-only source never certified.

use super::*;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;

/// A closed-form surface: one evaluator over every scalar with sine and cosine.
trait Form {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3];
    /// The distance of a point from the analytic surface.
    fn distance(&self, x: [f64; 3]) -> f64;
}

struct Analytic<F> {
    uv: [f64; 4],
    breaks: [Vec<f64>; 2],
    joints: [Vec<f64>; 2],
    f: F,
}

impl<F: Form> Analytic<F> {
    fn new(uv: [f64; 4], f: F) -> Self {
        Self {
            uv,
            breaks: [Vec::new(), Vec::new()],
            joints: [Vec::new(), Vec::new()],
            f,
        }
    }
}

impl<F: Form> SurfaceFn<3> for Analytic<F> {
    fn domain(&self) -> Extent2d {
        let [a, b, c, d] = self.uv;
        Extent2d::from_bounds(a, c, b, d).expect("a finite domain")
    }
    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        match axis {
            ParamAxis::U => &self.breaks[0],
            ParamAxis::V => &self.breaks[1],
        }
    }
    fn joints(&self, axis: ParamAxis) -> &[f64] {
        match axis {
            ParamAxis::U => &self.joints[0],
            ParamAxis::V => &self.joints[1],
        }
    }
    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        self.f.at(u, v)
    }
}

/// The same source known only in `f64`.
struct Floats<F>(Analytic<F>);

impl<F: Form> SurfaceFnF64<3> for Floats<F> {
    fn domain(&self) -> Extent2d {
        SurfaceFn::domain(&self.0)
    }
    fn eval(&self, u: f64, v: f64) -> [f64; 3] {
        self.0.f.at(u, v)
    }
}

fn k<T: Trig>(x: f64) -> T {
    T::lift(x)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `(u, v, 0)` tilted into the plane through `O` with normal `N`: affine, so a bilinear net
/// holds it to rounding.
struct Flat;

/// The plane through `O` spanned by `E1`, `E2`, with a curved parameterisation.
struct Curved;

const O: [f64; 3] = [1.0, -2.0, 0.5];
const E1: [f64; 3] = [0.6, 0.8, 0.0];
const E2: [f64; 3] = [0.0, 0.0, 1.0];
const N: [f64; 3] = [0.8, -0.6, 0.0];

fn in_plane<T: Trig>(s: T, t: T) -> [T; 3] {
    core::array::from_fn(|i| k::<T>(O[i]) + k::<T>(E1[i]) * s + k::<T>(E2[i]) * t)
}

impl Form for Flat {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        in_plane(k::<T>(2.0) * u - v, u + k::<T>(3.0) * v)
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        dot(N, core::array::from_fn(|i| x[i] - O[i])).abs()
    }
}

impl Form for Curved {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (s, c) = (k::<T>(2.0) * u).sin_cos();
        in_plane(u + k::<T>(0.4) * s, v * v + u * v * c)
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        Flat.distance(x)
    }
}

/// The sphere of radius 3 about the origin, by longitude and latitude.
struct Ball;

const R_BALL: f64 = 3.0;

impl Form for Ball {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let r = k::<T>(R_BALL);
        [r * cu * cv, r * su * cv, r * sv]
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        (dot(x, x).sqrt() - R_BALL).abs()
    }
}

/// The torus of radii 5 and 1.5 about `z`.
struct Donut;

const R_MAJOR: f64 = 5.0;
const R_MINOR: f64 = 1.5;

impl Form for Donut {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let w = k::<T>(R_MAJOR) + k::<T>(R_MINOR) * cv;
        [w * cu, w * su, k::<T>(R_MINOR) * sv]
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        let rho = (x[0] * x[0] + x[1] * x[1]).sqrt() - R_MAJOR;
        ((rho * rho + x[2] * x[2]).sqrt() - R_MINOR).abs()
    }
}

/// `(u, v, u |u|)`: once differentiable across `u = 0`, its break.
struct Kink;

impl Form for Kink {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (lo, hi) = u.ends();
        let z = if lo >= 0.0 {
            u * u
        } else if hi <= 0.0 {
            -(u * u)
        } else {
            (u * u).join(-(u * u))
        };
        [u, v, z]
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        (x[2] - x[0] * x[0].abs()).abs()
    }
}

fn aim(within: f64) -> SurfaceAim {
    SurfaceAim {
        within,
        degrees: (3, 3),
    }
}

fn run<F: Form>(f: &Analytic<F>, within: f64) -> Approximation<3> {
    approximate(f, &aim(within), &mut Budget::unlimited(), &Stop::new()).expect("approximates")
}

/// The fit at `(u, v)` from the cell's own side.
fn at(a: &Approximation<3>, cell: &CellBound, u: f64, v: f64) -> [f64; 3] {
    let side = |x: f64, hi: f64| {
        if x >= hi {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    a.surface
        .point([u, v], [side(u, cell.uv.x_max()), side(v, cell.uv.y_max())])
        .expect("evaluates")
}

/// Every cell's bound against the truth on a 9 x 9 grid of it: the same-parameter distance
/// from the source, and the distance from the analytic surface (at most the first). A sample
/// is `f64`, so a few units of rounding are allowed above the bound.
fn check_against_truth<F: Form>(f: &Analytic<F>, a: &Approximation<3>) {
    let n = 8_u8;
    for cell in &a.cells {
        let b = cell.bound.value();
        let slack = b + 1e-12;
        for i in 0..=n {
            for j in 0..=n {
                let u = cell.uv.x_min()
                    + (cell.uv.x_max() - cell.uv.x_min()) * (f64::from(i) / f64::from(n));
                let v = cell.uv.y_min()
                    + (cell.uv.y_max() - cell.uv.y_min()) * (f64::from(j) / f64::from(n));
                let s = at(a, cell, u, v);
                let x = f.f.at(u, v);
                let same: f64 = (0..3)
                    .map(|c| (x[c] - s[c]) * (x[c] - s[c]))
                    .sum::<f64>()
                    .sqrt();
                assert!(
                    same <= slack,
                    "same-parameter {same} over the bound {b} at ({u}, {v})"
                );
                let off = f.f.distance(s);
                assert!(
                    off <= slack,
                    "off the surface by {off}, over the bound {b} at ({u}, {v})"
                );
            }
        }
    }
}

/// The interior knots of a fit, each direction.
fn interior(a: &Approximation<3>) -> [Vec<f64>; 2] {
    [ParamAxis::U, ParamAxis::V].map(|axis| {
        let k = a.surface.knots(axis);
        let p = a.surface.degree(axis);
        k[p + 1..k.len() - p - 1].to_vec()
    })
}

/// A ladder of aims: every result within its aim and certified, every bound holding against
/// the truth, and each looser aim's knots among the tighter's.
fn ladder<F: Form>(f: &Analytic<F>, aims: &[f64]) {
    let mut last: Option<[Vec<f64>; 2]> = None;
    for &w in aims {
        let a = run(f, w);
        assert_eq!(a.ended, Ended::Within, "aim {w}");
        assert!(a.bound.is_certified());
        assert!(a.bound.value() <= w, "aim {w}: bound {}", a.bound.value());
        assert!(
            a.cells
                .iter()
                .all(|c| c.bound.is_certified() && c.bound.value() <= w)
        );
        let spans = interior(&a).map(|k| k.len() + 1);
        assert_eq!(a.cells.len(), spans[0] * spans[1]);
        check_against_truth(f, &a);
        let knots = interior(&a);
        if let Some(prev) = &last {
            for (loose, tight) in prev.iter().zip(&knots) {
                assert!(
                    loose.iter().all(|x| tight.contains(x)),
                    "{loose:?} not in {tight:?}"
                );
            }
        }
        last = Some(knots);
    }
}

#[test]
fn an_affine_plane_is_one_cell_at_rounding() {
    let f = Analytic::new([-1.0, 2.0, 0.0, 1.5], Flat);
    let a = run(&f, 1e-9);
    assert_eq!(a.ended, Ended::Within);
    assert_eq!(a.fits, 1);
    assert_eq!(a.cells.len(), 1);
    assert!(a.bound.value() < 1e-10, "{:?}", a.bound);
    check_against_truth(&f, &a);
}

#[test]
fn a_curved_plane_is_within_every_aim() {
    let f = Analytic::new([0.0, 2.0, -1.0, 1.0], Curved);
    ladder(&f, &[1e-1, 1e-2, 1e-3, 1e-4]);
}

#[test]
fn a_sphere_is_within_every_aim() {
    let f = Analytic::new([0.0, 1.5, -0.7, 0.7], Ball);
    ladder(&f, &[1e-1, 1e-2, 1e-3, 1e-4]);
}

#[test]
fn a_torus_is_within_every_aim() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    ladder(&f, &[1e-1, 1e-2, 1e-3]);
}

#[test]
fn a_torus_at_degree_two_and_five() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    for degrees in [(2, 2), (5, 2)] {
        let a = approximate(
            &f,
            &SurfaceAim {
                within: 1e-3,
                degrees,
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .expect("approximates");
        assert_eq!(a.ended, Ended::Within);
        assert_eq!(a.surface.degree(ParamAxis::U), degrees.0);
        assert_eq!(a.surface.degree(ParamAxis::V), degrees.1);
        check_against_truth(&f, &a);
    }
}

#[test]
fn an_f64_source_is_never_certified() {
    let f = Floats(Analytic::new([0.0, 1.5, -0.7, 0.7], Ball));
    let a = approximate_sampled(&f, &aim(1e-4), &mut Budget::unlimited(), &Stop::new())
        .expect("approximates");
    assert_eq!(a.ended, Ended::Within);
    assert!(!a.bound.is_certified());
    assert!(
        a.cells
            .iter()
            .all(|c| matches!(c.bound, Bound::Unproven { .. }))
    );
    assert!(a.bound.value() <= 1e-4);
    // The certified search of the same surface reaches the same aim with at least as many
    // cells: a sample can only miss distance.
    let c = run(&f.0, 1e-4);
    assert!(c.cells.len() >= a.cells.len());
}

#[test]
fn a_break_cuts_the_certificate() {
    let mut f = Analytic::new([-1.0, 1.3, 0.0, 1.0], Kink);
    f.breaks[0] = vec![0.0, 0.0, 5.0];
    let a = run(&f, 1e-3);
    assert_eq!(a.ended, Ended::Within);
    check_against_truth(&f, &a);
    // Without the break the jets of a box across it join both sides: still sound.
    let g = Analytic::new([-1.0, 1.3, 0.0, 1.0], Kink);
    let b = run(&g, 1e-3);
    check_against_truth(&g, &b);
}

/// A source with a pole at `u = 0`.
struct Hole;
impl Form for Hole {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        [u, v, k::<T>(1.0) / u]
    }
    fn distance(&self, _: [f64; 3]) -> f64 {
        0.0
    }
}

#[test]
fn hostile_input_is_refused() {
    let f = Analytic::new([0.0, 1.5, -0.7, 0.7], Ball);
    let go = |aim: SurfaceAim| approximate(&f, &aim, &mut Budget::unlimited(), &Stop::new());
    for within in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = go(aim(within)).expect_err("refused");
        assert!(matches!(e, ApproximateError::Aim { .. }), "{e}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    for degrees in [(0, 3), (3, MAX_DEGREE + 1)] {
        let e = go(SurfaceAim {
            within: 1e-3,
            degrees,
        })
        .expect_err("refused");
        assert!(matches!(e, ApproximateError::Degree { .. }), "{e}");
    }
    let flat = Analytic::new([0.0, 0.0, -0.7, 0.7], Ball);
    let e = approximate(&flat, &aim(1e-3), &mut Budget::unlimited(), &Stop::new())
        .expect_err("refused");
    assert_eq!(e, ApproximateError::Domain);

    let e = approximate(
        &Analytic::new([0.0, 1.0, 0.0, 1.0], Hole),
        &aim(1e-3),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect_err("refused");
    assert!(matches!(e, ApproximateError::SourceNotFinite { .. }), "{e}");

    let e = approximate(&f, &aim(1e-6), &mut Budget::new(50), &Stop::new()).expect_err("runs out");
    assert!(matches!(e, ApproximateError::Exhausted(_)), "{e}");
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    let e = approximate(&f, &aim(1e-6), &mut Budget::unlimited(), &stop).expect_err("stopped");
    assert!(matches!(e, ApproximateError::Stopped(_)), "{e}");
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

#[test]
fn an_aim_under_the_rounding_is_the_floor() {
    let f = Analytic::new([0.0, 1.5, -0.7, 0.7], Ball);
    let a = run(&f, 1e-300);
    assert_eq!(a.ended, Ended::Floor);
    assert_eq!(a.fits, 1);
    check_against_truth(&f, &a);
}

#[test]
fn the_cap_ends_the_search_with_the_last_fit() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    let limits = Limits {
        most: 100,
        split: SPLIT,
    };
    let a = search(
        &mut Certified::new(&f),
        &aim(1e-8),
        limits,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("searches");
    assert_eq!(a.ended, Ended::Cap);
    let points =
        (a.surface.knots(ParamAxis::U).len() - 4) * (a.surface.knots(ParamAxis::V).len() - 4);
    assert!(points <= 100, "{points}");
    check_against_truth(&f, &a);
}

#[test]
fn a_cell_surely_past_the_aim_is_measured_to_the_end_when_the_search_stops() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    let limits = Limits {
        most: 100,
        split: SPLIT,
    };
    let mut source = Certified::new(&f);
    let within = 1e-8;
    let a = search(
        &mut source,
        &aim(within),
        limits,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("searches");
    assert_eq!(a.ended, Ended::Cap);
    // The first cell of the last fit, past the aim at a corner by far.
    let first = a.cells.first().expect("a cell");
    let cell = Cell {
        u: (first.uv.x_min(), first.uv.x_max()),
        v: (first.uv.y_min(), first.uv.y_max()),
        spans: [3, 3],
    };
    let mut measure = |efforts: &[Effort]| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = source
            .cell(&a.surface, cell, within, &mut budget, &stop)
            .expect("measures");
        for &e in efforts {
            source
                .tighten(&a.surface, cell, &mut m, within, e, &mut budget, &stop)
                .expect("measures");
        }
        m
    };
    let (decided, tight) = (measure(&[Effort::Decide]), measure(&[Effort::Tighten]));
    // Taken up again, the branch and bound ends where one run to the end does.
    let resumed = measure(&[Effort::Decide, Effort::Tighten]);
    assert_eq!(
        resumed.bound.value().to_bits(),
        tight.bound.value().to_bits()
    );
    assert!(decided.past && decided.open.is_some() && tight.open.is_none());
    assert!(tight.bound.value() <= decided.bound.value());
    assert!(tight.bound.value() > within);
    // The same rank, so the same knots; the reported bound the tightened one.
    assert_eq!(decided.rank.to_bits(), tight.rank.to_bits());
    assert_eq!(first.bound.value().to_bits(), tight.bound.value().to_bits());
}

/// A measure whose cells end at the given bounds, and which notes the order they are finished.
struct Scripted {
    ends: Vec<f64>,
    finished: Vec<usize>,
}

impl Measure<3> for Scripted {
    fn domain(&self) -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).expect("a box")
    }

    fn joints(&self, _: ParamAxis) -> &[f64] {
        &[]
    }

    fn kinks(&self, _: ParamAxis) -> &[f64] {
        &[]
    }

    fn sample(&self, _: f64, _: f64) -> [f64; 3] {
        [0.0; 3]
    }

    fn floor(&self, _: &Extent2d) -> Option<f64> {
        None
    }

    fn cell(
        &mut self,
        _: &NurbsSurface<3>,
        _: Cell,
        _: f64,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<Measured, ApproximateError> {
        unreachable!("the cells are given")
    }

    fn tighten(
        &mut self,
        _: &NurbsSurface<3>,
        cell: Cell,
        measured: &mut Measured,
        _: f64,
        _: Effort,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<(), ApproximateError> {
        self.finished.push(cell.spans[0]);
        measured.bound = certified(self.ends[cell.spans[0]]);
        Ok(())
    }
}

#[test]
fn a_round_is_over_at_the_first_cell_past_the_aim() {
    let plane = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).expect("knots"),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).expect("knots"),
        Net::new(2, 2, vec![[0.0; 3]; 4]).expect("a net"),
        None,
    )
    .expect("a net");
    let finished = |ends: [f64; 4], leads: [f64; 4], past: Option<usize>, width: f64| {
        let mut cells: Vec<(Cell, Measured)> = [2.0, 5.0, 5.0, 3.0]
            .iter()
            .zip(leads)
            .enumerate()
            .map(|(k, (&rank, lead))| {
                let cell = Cell {
                    u: (0.0, 1.0),
                    v: (0.0, 1.0),
                    spans: [k, k],
                };
                let m = Measured {
                    bound: certified(rank),
                    rank,
                    lead,
                    eu: 1.0,
                    ev: 1.0,
                    width,
                    past: past == Some(k),
                    open: None,
                };
                (cell, m)
            })
            .collect();
        let mut source = Scripted {
            ends: ends.to_vec(),
            finished: Vec::new(),
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        decide(&mut source, &plane, &mut cells, 1.0, &mut budget, &stop).expect("decides");
        source.finished
    };
    let ranks = [2.0, 5.0, 5.0, 3.0];
    // All within the aim: every cell, the largest lead first, then the largest rank, then the
    // first in order (here each lead is its rank).
    assert_eq!(finished([0.5; 4], ranks, None, 0.0), [1, 2, 3, 0]);
    // The second of them past it: the others stay open.
    assert_eq!(finished([0.5, 0.5, 1.5, 0.5], ranks, None, 0.0), [1, 2]);
    // One surely past it from its first boxes: none is finished.
    assert_eq!(finished([0.5; 4], ranks, Some(3), 0.0), [0_usize; 0]);
    // Near the rounding every cell is, whatever the others give.
    assert_eq!(finished([1.5; 4], ranks, Some(3), 0.1), [0, 1, 2, 3]);
    // The lead, not the rank, orders them: the cell past the aim, with the smallest rank but
    // the largest lead, is finished first and the round is over there (by ranks, three cells
    // within the aim would have been finished first).
    assert_eq!(
        finished([1.2, 0.5, 0.5, 0.5], [1.5, 0.4, 0.4, 0.6], None, 0.0),
        [0]
    );
    // A lead that is not positive gives its rank; equal leads go by rank.
    assert_eq!(
        finished([0.5; 4], [1.5, 0.4, 0.4, 0.0], None, 0.0),
        [3, 0, 1, 2]
    );
    assert_eq!(
        finished([0.5; 4], [0.4, 0.4, 0.4, 0.4], None, 0.0),
        [1, 2, 3, 0]
    );
}

#[test]
fn the_default_enclosure_holds_the_partials() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    let (u, v) = (Ivl::new(0.3, 0.5), Ivl::new(-0.2, 0.1));
    let j = f.partials_over(u, v);
    // Central differences at the box's middle against the enclosures.
    let (um, vm, h) = (0.4, -0.05, 1e-4);
    let p = |a: f64, b: f64| f.f.at(a, b);
    for c in 0..3 {
        let fu = (p(um + h, vm)[c] - p(um - h, vm)[c]) / (2.0 * h);
        let fv = (p(um, vm + h)[c] - p(um, vm - h)[c]) / (2.0 * h);
        let fuu = (p(um + h, vm)[c] - 2.0 * p(um, vm)[c] + p(um - h, vm)[c]) / (h * h);
        let fvv = (p(um, vm + h)[c] - 2.0 * p(um, vm)[c] + p(um, vm - h)[c]) / (h * h);
        let holds = |x: Ivl, y: f64| x.lo - 1e-6 <= y && y <= x.hi + 1e-6;
        assert!(holds(j.get(0, 0).unwrap()[c], p(um, vm)[c]));
        assert!(holds(j.get(1, 0).unwrap()[c], fu));
        assert!(holds(j.get(0, 1).unwrap()[c], fv));
        assert!(holds(j.get(2, 0).unwrap()[c], fuu));
        assert!(holds(j.get(0, 2).unwrap()[c], fvv));
    }
}

/// The torus with the cubic [`cubic`] added to its first coordinate: a "fit" whose
/// difference from [`Donut`] is known in closed form.
struct Bent;

/// `0.3 u^3 - 0.2 u v^2 + 0.1 v + 0.05` and its partials to total order 3.
fn cubic<T: Trig>(u: T, v: T) -> T {
    k::<T>(0.3) * u * u * u - k::<T>(0.2) * u * v * v + k::<T>(0.1) * v + k::<T>(0.05)
}

fn cubic_partial(a: usize, b: usize, u: f64, v: f64) -> f64 {
    match (a, b) {
        (0, 0) => cubic(u, v),
        (1, 0) => 0.9 * u * u - 0.2 * v * v,
        (0, 1) => -0.4 * u * v + 0.1,
        (2, 0) => 1.8 * u,
        (1, 1) => -0.4 * v,
        (0, 2) => -0.4 * u,
        (3, 0) => 1.8,
        (1, 2) => -0.4,
        _ => 0.0,
    }
}

impl Form for Bent {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let [x, y, z] = Donut.at(u, v);
        [x + cubic(u, v), y, z]
    }
    fn distance(&self, _: [f64; 3]) -> f64 {
        0.0
    }
}

/// The jets [`g_taylor`] reads for `form` over the box `u x v`: its partials at the centre to
/// order 3 and over the box to order 4.
fn jets<F: Form>(
    form: F,
    (u, v): (Ivl, Ivl),
    (cu, cv): (f64, f64),
) -> (SurfaceJet<[Ivl; 3], 3>, SurfaceJet<[Ivl; 3], 4>) {
    let f = Analytic::new([-1.0, 2.0, -1.0, 2.0], form);
    let at = f.partials_over(Ivl::from(cu), Ivl::from(cv));
    let over = BoxJet::partials(&f.eval(BoxJet::<5>::variable(u, 0), BoxJet::<5>::variable(v, 1)));
    (at, over)
}

#[test]
fn the_taylor_form_of_the_difference_holds_it_and_cancels_the_source() {
    let (u, v) = (Ivl::new(0.3, 0.4), Ivl::new(-0.2, -0.1));
    let (cu, cv) = (0.35, -0.15);
    let (f_at, f_over) = jets(Donut, (u, v), (cu, cv));
    let (s_at, s_over) = jets(Bent, (u, v), (cu, cv));
    let (du, dv) = (u - Ivl::from(cu), v - Ivl::from(cv));
    let deep = Deep {
        at: f_at,
        over: f_over,
    };
    let form = g_taylor(&deep, &s_at, &s_over, du, dv);
    // `g = F - S` is `-cubic` in the first coordinate and zero in the others: the form holds
    // its partials at every point of the box.
    for a in 0..=3 {
        for b in 0..=3 - a {
            let g = form.get(a, b).expect("order 3");
            for (x, y) in [(0.3, -0.2), (0.35, -0.15), (0.4, -0.1), (0.31, -0.13)] {
                let want = [-cubic_partial(a, b, x, y), 0.0, 0.0];
                for (c, w) in g.iter().zip(want) {
                    assert!(
                        c.lo <= w && w <= c.hi,
                        "({a}, {b}) at ({x}, {y}): {c:?} vs {w}"
                    );
                }
            }
        }
    }
    // The torus's own terms cancel below order 4, so where `g` is zero its value's form is far
    // narrower than the difference of the enclosures over the box, which keep the torus's
    // slope across it.
    let width = |x: Ivl| x.hi - x.lo;
    for c in 1..3 {
        let plain = f_over.get(0, 0).unwrap()[c] - s_over.get(0, 0).unwrap()[c];
        let taylor = form.get(0, 0).unwrap()[c];
        assert!(
            width(taylor) < 0.01 * width(plain),
            "{c}: {taylor:?} vs {plain:?}"
        );
    }
    // Where `g` is the cubic, the form is about its own variation across the box.
    let plain = f_over.get(0, 0).unwrap()[0] - s_over.get(0, 0).unwrap()[0];
    let taylor = form.get(0, 0).unwrap()[0];
    assert!(
        width(taylor) < 0.1 * width(plain),
        "{taylor:?} vs {plain:?}"
    );
}

#[test]
fn errors_name_themselves() {
    let e = ApproximateError::Aim { within: 0.0 };
    assert_eq!(e.name(), "approximate_aim");
    assert!(!e.to_string().is_empty());
    let d = ApproximateError::Defect { why: "x" };
    assert_eq!(d.kind(), ErrorKind::Defect);
    assert!(std::error::Error::source(&d).is_none());
}

/// `(x - at)^3` where `x >= at`, else 0: twice differentiable across `at`, its third
/// derivative stepping there.
fn plus_cube<T: Trig>(x: T, at: f64) -> T {
    let d = x - k::<T>(at);
    let (lo, hi) = d.ends();
    if lo >= 0.0 {
        d * d * d
    } else if hi <= 0.0 {
        k(0.0)
    } else {
        (d * d * d).join(k(0.0))
    }
}

/// The joints of [`Steps`] each way.
const STEP_AT: [f64; 5] = [0.15, 0.3, 0.5, 0.65, 0.85];

/// `(u, v, sin 3u cos 2v + sum (u - j)+^3 + sum (v - j)+^3)` over the unit square: a smooth
/// height plus cubic steps whose third derivative steps at each of [`STEP_AT`], each way, as
/// an offset steps at its base's knots.
struct Steps;

impl Form for Steps {
    fn at<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (s3u, _) = (u * k::<T>(3.0)).sin_cos();
        let (_, c2v) = (v * k::<T>(2.0)).sin_cos();
        let mut z = s3u * c2v;
        for j in STEP_AT {
            z = z + plus_cube(u, j) + plus_cube(v, j);
        }
        [u, v, z]
    }
    fn distance(&self, x: [f64; 3]) -> f64 {
        // The height in f64 is the form itself: the same height at the same (u, v).
        (x[2] - self.at(x[0], x[1])[2]).abs()
    }
}

fn steps() -> Analytic<Steps> {
    let mut f = Analytic::new([0.0, 1.0, 0.0, 1.0], Steps);
    f.breaks = [STEP_AT.to_vec(), STEP_AT.to_vec()];
    f.joints = [STEP_AT.to_vec(), STEP_AT.to_vec()];
    f
}

#[test]
fn a_jointed_source_starts_at_its_joints() {
    // Row PF2212 (the pin's certified offset starts at the base's breakpoints): the first fit
    // already has every joint, `p - 1` times, so an aim it meets ends there.
    let f = steps();
    let a = run(&f, 10.0);
    assert_eq!(a.ended, Ended::Within);
    assert_eq!(a.fits, 1);
    let twice: Vec<f64> = STEP_AT.iter().flat_map(|&j| [j, j]).collect();
    assert_eq!(interior(&a), [twice.clone(), twice]);
    check_against_truth(&f, &a);
}

#[test]
fn a_jointed_source_takes_the_span_cap_past_the_point_cap() {
    // Row PF2212: past `most` control points a source with joints may still take up to
    // `MAX_SPANS` spans each way, as the pin's certified offset may; one without joints stops
    // at the point cap (`the_cap_ends_the_search_with_the_last_fit`).
    let f = steps();
    let limits = Limits {
        most: 100,
        split: SPLIT,
    };
    let a = search(
        &mut Certified::new(&f),
        &aim(1e-8),
        limits,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("searches");
    assert_eq!(a.ended, Ended::Within);
    assert!(a.bound.is_certified());
    let points =
        (a.surface.knots(ParamAxis::U).len() - 4) * (a.surface.knots(ParamAxis::V).len() - 4);
    assert!(points > 100, "{points}");
    check_against_truth(&f, &a);
}

/// The fit's partials over a box and at its centre from one expansion ([`fit_jets`]) are
/// [`NurbsSurface::partials_over_piece`]'s to orders 3, 2 (the box, the centre) and 4, 3
/// (the deep form's), bit for bit: on a polynomial and a rational net, over boxes within a
/// span and past the domain; a box whose weights are not proved positive is refused with
/// the enclosures' own error, and a centre that is not the box's own middle, or a box one
/// point wide on a side, is left to the caller.
#[test]
#[allow(clippy::cast_precision_loss)]
fn a_fit_s_partials_over_a_box_and_at_its_centre_from_one_expansion_are_bit_for_bit() {
    use scx_base::hash::Rng;
    fn all<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>) -> Vec<[Ivl; 3]> {
        (0..=N)
            .flat_map(|a| (0..=N - a).map(move |b| (a, b)))
            .map(|(a, b)| j.get(a, b).unwrap_or([Ivl::whole(); 3]))
            .collect()
    }
    let mut rng = Rng::new(0x5e7_000c);
    let ku = KnotVector::new(
        3,
        vec![
            0.0, 0.0, 0.0, 0.0, 0.7, 1.1, 1.1, 2.3, 2.9, 3.6, 4.0, 4.0, 4.0, 4.0,
        ],
    )
    .unwrap_or_else(|e| panic!("{e}"));
    let kv = KnotVector::new(
        2,
        vec![-1.0, -1.0, -1.0, -0.4, 0.25, 0.25, 0.9, 1.5, 2.0, 2.0, 2.0],
    )
    .unwrap_or_else(|e| panic!("{e}"));
    let (nu, nv) = (ku.point_count(), kv.point_count());
    let bits = |j: &[[Ivl; 3]]| -> Vec<[u64; 2]> {
        j.iter()
            .flatten()
            .map(|i| [i.lo.to_bits(), i.hi.to_bits()])
            .collect()
    };
    let (mut same, mut left, mut refused) = (0, 0, 0);
    for rational in [false, true] {
        let points = (0..nu * nv)
            .map(|k| {
                let (i, j) = ((k / nv) as f64, (k % nv) as f64);
                [
                    i + 0.3 * rng.next_signed_unit(),
                    j + 0.3 * rng.next_signed_unit(),
                    rng.next_signed_unit(),
                ]
            })
            .collect();
        let weights = rational.then(|| {
            Net::new(nu, nv, (0..nu * nv).map(|_| 0.5 + rng.next_f64()).collect())
                .unwrap_or_else(|e| panic!("{e}"))
        });
        let net = Net::new(nu, nv, points).unwrap_or_else(|e| panic!("{e}"));
        let fit = NurbsSurface::new(ku.clone(), kv.clone(), net, weights)
            .unwrap_or_else(|e| panic!("{e}"));
        for k in 0..200 {
            let a = -0.2 + 4.4 * rng.next_f64();
            let b = a + 0.6 * rng.next_f64();
            let c = -1.2 + 3.4 * rng.next_f64();
            let d = if k % 10 == 0 {
                c
            } else {
                c + 0.5 * rng.next_f64()
            };
            let (u, v) = (Ivl::new(a, b), Ivl::new(c, d));
            let spans = [
                ku.span(a.clamp(0.0, 4.0), Approach::Above).unwrap_or(3),
                kv.span(c.clamp(-1.0, 2.0), Approach::Above).unwrap_or(2),
            ];
            // over_box's centre, and once in a while one off the middle.
            let mut m = [
                (0.5 * a + 0.5 * b).clamp(a, b),
                (0.5 * c + 0.5 * d).clamp(c, d),
            ];
            if k % 7 == 0 {
                m[0] = m[0].next_up().min(b);
            }
            let centre = [Ivl::from(m[0]), Ivl::from(m[1])];
            let (over, at) = match fit_jets(&fit, spans, [u, v], m) {
                Ok(Some(j)) => j,
                Ok(None) => {
                    left += 1;
                    continue;
                }
                // The error the two enclosures asked in turn give.
                Err(e) => {
                    let asked = fit
                        .partials_over_piece::<3>(spans, [u, v], About::Origin)
                        .and_then(|_| fit.partials_over_piece::<2>(spans, centre, About::Origin));
                    assert_eq!(
                        asked.err().map(|x| format!("{x:?}")),
                        Some(format!("{e:?}"))
                    );
                    refused += 1;
                    continue;
                }
            };
            let ask3 = fit
                .partials_over_piece::<3>(spans, [u, v], About::Origin)
                .unwrap_or_else(|e| panic!("{e}"));
            let ask2 = fit
                .partials_over_piece::<2>(spans, centre, About::Origin)
                .unwrap_or_else(|e| panic!("{e}"));
            let at3 = fit
                .partials_over_piece::<3>(spans, centre, About::Origin)
                .unwrap_or_else(|e| panic!("{e}"));
            let over4 = fit
                .partials_over_piece::<4>(spans, [u, v], About::Origin)
                .unwrap_or_else(|e| panic!("{e}"));
            let ctx = format!("{u:?} {v:?} {spans:?} {rational}");
            assert_eq!(
                bits(&all(&lower::<3, 4, 3>(&over))),
                bits(&all(&ask3)),
                "{ctx}"
            );
            assert_eq!(
                bits(&all(&lower::<3, 4, 2>(&at))),
                bits(&all(&ask2)),
                "{ctx}"
            );
            assert_eq!(
                bits(&all(&lower::<3, 4, 3>(&at))),
                bits(&all(&at3)),
                "{ctx}"
            );
            assert_eq!(bits(&all(&over)), bits(&all(&over4)), "{ctx}");
            same += 1;
        }
    }
    assert!(
        same > 250 && left > 40 && refused > 0,
        "{same} {left} {refused}"
    );
}

/// A source whose deep enclosures are costly ([`SurfaceFn::deep_is_costly`]), as an offset's
/// are: the closed form's to order 4 over the box.
struct Costly<F>(Analytic<F>);

impl<F: Form> SurfaceFn<3> for Costly<F> {
    fn domain(&self) -> Extent2d {
        self.0.domain()
    }
    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        self.0.breaks(axis)
    }
    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        self.0.eval(u, v)
    }
    fn partials_over_deep(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        Some(BoxJet::partials(&self.0.eval(
            BoxJet::<5>::variable(u, 0),
            BoxJet::<5>::variable(v, 1),
        )))
    }
    fn deep_is_costly(&self) -> bool {
        true
    }
}

#[test]
fn a_likely_cell_s_first_box_takes_the_deep_enclosures_before_it_is_halved() {
    let f = Costly(Analytic::new([0.0, 1.2, -1.0, 2.0], Donut));
    let a = approximate(&f, &aim(1e-6), &mut Budget::unlimited(), &Stop::new()).expect("fits");
    let first = a.cells.first().expect("a cell");
    let (u, v) = (
        (first.uv.x_min(), first.uv.x_max()),
        (first.uv.y_min(), first.uv.y_max()),
    );
    let span = |axis, t| {
        a.surface
            .knot_vector(axis)
            .span(t, Approach::Above)
            .expect("a span")
    };
    let cell = Cell {
        u,
        v,
        spans: [span(ParamAxis::U, u.0), span(ParamAxis::V, v.0)],
    };
    // The cell's first box and the work of finishing it, on a fresh source each time.
    let finish = |within: f64| {
        let mut source = Certified::new(&f);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = source
            .cell(&a.surface, cell, within, &mut budget, &stop)
            .expect("measures");
        let before = budget.used();
        source
            .tighten(
                &a.surface,
                cell,
                &mut m,
                within,
                Effort::Decide,
                &mut budget,
                &stop,
            )
            .expect("measures");
        (m, budget.used() - before)
    };
    // Its lead (3.0e-7) within the aim and its rank (1.46e-6, the cheaper enclosures') past
    // it: the one box, re-bounded with the deep enclosures (one box, 2, and the source's deep
    // enclosures, 2), closes within the aim, no point is read and no box halved.
    let (m, work) = finish(1e-6);
    assert!(m.lead <= 1e-6 && m.rank > 1e-6, "{} {}", m.lead, m.rank);
    assert!(m.bound.value() <= 1e-6, "{}", m.bound.value());
    assert_eq!(work, 4);
    // Its lead past the aim: the first box is halved (two points read, two halves bounded).
    let below = 0.5 * m.lead;
    let (n, work) = finish(below);
    assert_eq!(n.rank.to_bits(), m.rank.to_bits());
    assert!(work >= 6, "{work}");
}

/// SD296: the fit's point at a corner two cells share is read once per fit, on the piece the
/// knot vectors give it, so a cell's measure is the same bits whichever cell asked first; and
/// that read overlaps the one on the other cell's piece (each holds the fit's point there, the
/// fit being continuous across the knot line).
#[test]
fn a_shared_corner_reads_the_same_fit_point_whichever_cell_asks() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    let within = 1e-6;
    let a = approximate(&f, &aim(within), &mut Budget::unlimited(), &Stop::new()).expect("fits");
    let span = |axis, t| {
        a.surface
            .knot_vector(axis)
            .span(t, Approach::Above)
            .expect("a span")
    };
    let cell_of = |c: &CellBound| Cell {
        u: (c.uv.x_min(), c.uv.x_max()),
        v: (c.uv.y_min(), c.uv.y_max()),
        spans: [
            span(ParamAxis::U, c.uv.x_min()),
            span(ParamAxis::V, c.uv.y_min()),
        ],
    };
    // The first two cells: one column, the second above the first.
    let (low, high) = match a.cells.as_slice() {
        [x, y, ..] => (cell_of(x), cell_of(y)),
        _ => panic!("two cells"),
    };
    assert_eq!(low.v.1.to_bits(), high.v.0.to_bits());
    assert_ne!(low.spans, high.spans);
    let measure = |order: [Cell; 2]| {
        let mut source = Certified::new(&f);
        source.refitted();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        order.map(|c| {
            let mut m = source
                .cell(&a.surface, c, within, &mut budget, &stop)
                .expect("measures");
            source
                .tighten(
                    &a.surface,
                    c,
                    &mut m,
                    within,
                    Effort::Tighten,
                    &mut budget,
                    &stop,
                )
                .expect("measures");
            [m.rank, m.lead, m.bound.value()].map(f64::to_bits)
        })
    };
    let [l1, h1] = measure([low, high]);
    let [h2, l2] = measure([high, low]);
    assert_eq!(l1, l2);
    assert_eq!(h1, h2);
    // The shared corner, read on the knot vectors' piece (the upper cell's) and on the lower
    // cell's: both hold |F - S| there, so they meet.
    let (u, v) = (low.u.0, low.v.1);
    let mut source = Certified::new(&f);
    let read = source
        .at_point(&a.surface, (u, v), &mut Budget::unlimited())
        .expect("reads");
    let (iu, iv) = (Ivl::from(u), Ivl::from(v));
    let s = a
        .surface
        .partials_over_piece::<0>(low.spans, [iu, iv], About::Origin)
        .expect("encloses")
        .point();
    let mut g = f.eval(iu, iv);
    for (x, y) in g.iter_mut().zip(s) {
        *x = *x - y;
    }
    let other = norm(g);
    assert!(
        read.lo <= other.hi && other.lo <= read.hi,
        "{read:?} {other:?}"
    );
}

/// PF4513: the sampled search ([`approximate_deferred`]) splits as the pin's sampled fit
/// (`offset_net`, `Judge::Sampled`): each cell past the aim halves its span across the
/// direction it bends more. The torus bends 1/1.5 across its tube (`v`) and at most 1/3.5
/// around its axis (`u`) over this box, so the tube is cut finer; every cell states twice
/// its sampled gap, unproved, within the aim, and the truth (same-parameter and off the
/// torus) holds within it on a 9 x 9 grid of every cell.
#[test]
fn the_sampled_search_splits_each_cell_past_the_aim_across_its_bend() {
    let f = Analytic::new([0.0, 1.2, -1.0, 2.0], Donut);
    for within in [1e-3, 1e-5, 1e-7] {
        let a = approximate_deferred(&f, &aim(within), &mut Budget::unlimited(), &Stop::new())
            .expect("approximates");
        assert_eq!(a.ended, Ended::Within, "aim {within}");
        assert!(a.cells.iter().all(|c| !c.bound.is_certified()));
        assert!(
            a.bound.value() <= within,
            "aim {within}: {}",
            a.bound.value()
        );
        let [u, v] = interior(&a).map(|k| k.len() + 1);
        assert_eq!(a.cells.len(), u * v);
        assert!(v > u, "aim {within}: {u} spans along u, {v} along v");
        check_against_truth(&f, &a);
    }
}

/// PF10044: a source with many joints takes more than [`MAX_CAPPED_POINTS`] points within its knot
/// budget, so a search told to go on to the cap has the fit that one held to the budget has.
#[test]
fn a_fit_within_its_knot_budget_is_not_given_up_at_the_cap() {
    let mut f = Analytic::new([0.0, 6.0, -1.4, 1.4], Ball);
    let even = |a: f64, b: f64, n: u32| -> Vec<f64> {
        (1..n)
            .map(|i| a + (b - a) * f64::from(i) / f64::from(n))
            .collect()
    };
    f.joints = [even(0.0, 6.0, 300), even(-1.4, 1.4, 240)];
    f.breaks = f.joints.clone();
    let fit = |give_up| {
        approximate_budgeted(
            &f,
            &aim(5e-10),
            (true, give_up),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .expect("fits")
        .expect("is not given up")
        .surface
    };
    let held = fit(GiveUp::AtKnots);
    assert!(held.points().points().len() > MAX_CAPPED_POINTS);
    let same = fit(GiveUp::AtCap) == held;
    assert!(same);
}
