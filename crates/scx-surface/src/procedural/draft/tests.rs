// Written for solidcorex. Apache-2.0.
//! The drafted wall against closed forms: an ellipse's wall against the ellipse's normal
//! offset, a circle's against the cone (as a circle and as a rational NURBS arc), a line's
//! against the plane; drafted prism volumes against Steiner's formula; the fold refused at
//! the least radius of curvature; the net within its bound; the edits.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::{DraftWall, ruled};
use crate::procedural::{Definition, Fold, NetProof, Procedural, ProceduralError};

const ABOVE: [Approach; 2] = [Approach::Above; 2];
const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn res() -> Resolution {
    Resolution::new(Length::from_mm(2e-2)).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn ellipse(a: f64, b: f64, sense: Sense) -> Curve {
    Curve::Ellipse(
        Ellipse::new(Frame::WORLD, Length::from_mm(a), Length::from_mm(b), sense).unwrap(),
    )
}

fn circle(r: f64, sense: Sense) -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), sense).unwrap())
}

/// The quarter circle of radius `r` from `(r, 0)` to `(0, r)` as a rational quadratic.
fn nurbs_quarter(r: f64) -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]];
    let w = vec![1.0, FRAC_1_SQRT_2, 1.0];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, Some(w)).unwrap()))
}

fn wall(g: &Curve, range: Extent1d, slope: f64, h: f64) -> Result<Procedural, ProceduralError> {
    let w = DraftWall::new(g, range, UP, slope, ext(0.0, h), res().approx())?;
    Procedural::new(w)
}

fn draft(s: &Procedural) -> &DraftWall {
    match s.definition() {
        Definition::DraftWall(w) => w,
        _ => panic!("not a drafted wall"),
    }
}

/// `n x m` samples of the domain's box, its corners and edges included.
fn grid(s: &Procedural, n: u32, m: u32) -> Vec<Point2> {
    let e = s.net().domain();
    let (lo, hi) = (e.min(), e.max());
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=m {
            let u = lo.x + (hi.x - lo.x) * f64::from(i) / f64::from(n);
            let v = lo.y + (hi.y - lo.y) * f64::from(j) / f64::from(m);
            out.push(Point2::new(u, v));
        }
    }
    out
}

/// Every net point at the samples within the bound of the definition.
fn net_within(s: &Procedural) {
    let round = 64.0 * f64::EPSILON * 10.0;
    for uv in grid(s, 60, 6) {
        let q = Point3::from_array(s.net().point(uv.to_array(), ABOVE).unwrap());
        let gap = (q - s.point(uv)).length();
        assert!(gap <= s.bound() + round, "{uv:?} {gap} {}", s.bound());
    }
}

/// An ellipse's wall: the base point on the ellipse, and the section at height `v` the
/// ellipse's normal offset by `t v` inward, the normal at `(x, y)` along `(x / a^2, y / b^2)`.
#[test]
fn an_ellipse_wall_is_the_ellipse_offset() {
    let (a, b, t, h) = (4.0, 2.0, 0.3, 3.0);
    let s = wall(&ellipse(a, b, Sense::Forward), ext(0.0, TAU), t, h).unwrap();
    assert_eq!(draft(&s).fold(), Fold::Clear);
    for uv in grid(&s, 97, 7) {
        let g = s.point(Point2::new(uv.x, 0.0));
        assert!((g.x * g.x / (a * a) + g.y * g.y / (b * b) - 1.0).abs() <= 1e-14);
        assert_eq!(g.z, 0.0);
        let n = Vec3::new(g.x / (a * a), g.y / (b * b), 0.0)
            .normalized()
            .unwrap()
            .as_vec();
        let want = g + UP * uv.y - n * (t * uv.y);
        assert!((s.point(uv) - want).length() <= 1e-14 * 8.0, "{uv:?}");
    }
    // the same wall clockwise leans outward: its left is the outside
    let c = wall(&ellipse(a, b, Sense::Reversed), ext(0.0, TAU), t, h).unwrap();
    for uv in grid(&c, 31, 3) {
        let g = c.point(Point2::new(uv.x, 0.0));
        let n = Vec3::new(g.x / (a * a), g.y / (b * b), 0.0)
            .normalized()
            .unwrap()
            .as_vec();
        let want = g + UP * uv.y + n * (t * uv.y);
        assert!((c.point(uv) - want).length() <= 1e-14 * 8.0, "{uv:?}");
    }
    assert!(matches!(s.proof(), NetProof::Certified { .. }));
    assert!(s.bound() <= res().approx().mm());
    net_within(&s);
    net_within(&c);
}

/// A circle's wall is the cone `|p_xy| = r - t z`, as a circle and as a rational arc.
#[test]
fn a_circle_wall_is_the_cone() {
    let (r, t, h) = (3.0, 0.4, 5.0);
    let walls = [
        (
            wall(&circle(r, Sense::Forward), ext(0.0, TAU), t, h).unwrap(),
            -t,
        ),
        (
            wall(&circle(r, Sense::Reversed), ext(0.0, TAU), t, h).unwrap(),
            t,
        ),
        (wall(&nurbs_quarter(r), ext(0.0, 1.0), t, h).unwrap(), -t),
        (
            wall(&circle(r, Sense::Forward), ext(0.0, TAU), -t, h).unwrap(),
            t,
        ),
    ];
    for (s, lean) in &walls {
        for uv in grid(s, 41, 5) {
            let p = s.point(uv);
            assert!((p.z - uv.y).abs() <= 1e-15 * 8.0);
            let rad = fmath::hypot(p.x, p.y);
            assert!(
                (rad - (r + lean * p.z)).abs() <= 1e-14 * 8.0,
                "{uv:?} {rad}"
            );
        }
        assert_eq!(draft(s).fold(), Fold::Clear);
        net_within(s);
    }
}

/// A line's wall is the plane through it leaning to its left: `y = t z`.
#[test]
fn a_line_wall_is_the_plane() {
    let g = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)).unwrap());
    let s = wall(&g, ext(-1.0, 3.0), 0.7, 2.0).unwrap();
    for uv in grid(&s, 9, 9) {
        let p = s.point(uv);
        assert!((p.y - 0.7 * p.z).abs() <= 1e-15);
        assert!((p.x - 2.0 * uv.x).abs() <= 1e-15 * 8.0);
    }
    net_within(&s);
}

/// The wall is exactly linear in `v`: the jet's `S_v` is `k + t n`, unit `n` square to `k`,
/// and `S_vv` is zero.
#[test]
fn the_jet_is_linear_in_height() {
    let (t, h) = (0.25, 2.0);
    let s = wall(&ellipse(3.0, 1.5, Sense::Forward), ext(0.0, TAU), t, h).unwrap();
    for uv in grid(&s, 23, 2) {
        let j = s.jet::<2>(uv, ABOVE);
        let sv = j.get(0, 1).unwrap();
        let n = (sv - UP) / t;
        assert!((n.length() - 1.0).abs() <= 1e-14);
        assert!(n.dot(UP).abs() <= 1e-14);
        assert!(j.get(0, 2).unwrap().length() <= 1e-14);
        let su = j.get(1, 0).unwrap();
        let d = 1e-6;
        let fd = (s.point(Point2::new(uv.x + d, uv.y)) - s.point(Point2::new(uv.x - d, uv.y)))
            / (2.0 * d);
        if uv.x > d && uv.x < 1.0 - d {
            assert!((su - fd).length() <= 1e-6 * su.length().max(1.0), "{uv:?}");
        }
    }
}

/// The fold: an ellipse's least radius of curvature is `b^2 / a`, at its major vertices.
/// Leaning inward the wall is refused past that height and kept below it; leaning outward a
/// convex wall never folds.
#[test]
fn the_fold_is_refused_at_the_least_radius() {
    let (a, b, t) = (4.0, 2.0, 0.5);
    let least = b * b / a;
    let g = ellipse(a, b, Sense::Forward);
    let kept = wall(&g, ext(0.0, TAU), t, 0.95 * least / t).unwrap();
    assert_eq!(draft(&kept).fold(), Fold::Clear);
    match wall(&g, ext(0.0, TAU), t, 1.05 * least / t) {
        Err(ProceduralError::SelfIntersecting { at, radius, .. }) => {
            assert!((radius - least).abs() < 1e-12, "{radius}");
            // at a major vertex: u = 0 or a half turn
            let off = at.x.min((at.x - 0.5).abs()).min((1.0 - at.x).abs());
            assert!(off < 1e-6, "{at:?}");
        }
        other => panic!("{other:?}"),
    }
    let out = wall(&g, ext(0.0, TAU), -t, 50.0).unwrap();
    assert_eq!(draft(&out).fold(), Fold::Clear);
    // the same through the heights below zero: `t v` is the lean
    assert!(matches!(
        DraftWall::new(
            &g,
            ext(0.0, TAU),
            UP,
            -t,
            ext(-1.05 * least / t, 0.0),
            res().approx()
        ),
        Err(ProceduralError::SelfIntersecting { .. })
    ));
}

/// The refusals of the definition's data.
#[test]
fn bad_data_is_refused() {
    let g = circle(1.0, Sense::Forward);
    let r = ext(0.0, TAU);
    assert!(matches!(
        DraftWall::new(
            &g,
            r,
            Vec3::new(0.0, 0.0, 0.0),
            0.1,
            ext(0.0, 1.0),
            res().approx()
        ),
        Err(ProceduralError::ZeroDirection)
    ));
    assert!(matches!(
        DraftWall::new(&g, r, UP, f64::NAN, ext(0.0, 1.0), res().approx()),
        Err(ProceduralError::NotFinite)
    ));
    // a line along the direction has no left
    let l = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), UP).unwrap());
    assert!(matches!(
        DraftWall::new(&l, ext(0.0, 1.0), UP, 0.1, ext(0.0, 1.0), res().approx()),
        Err(ProceduralError::NoNormal { .. })
    ));
}

/// Reversal and an affine map move every point exactly as the definition's; the net is the
/// original's mapped.
#[test]
fn reversal_and_transform_map_every_point() {
    let s = wall(&ellipse(4.0, 2.5, Sense::Forward), ext(0.0, TAU), 0.3, 2.0).unwrap();
    let (r, _) = s.reversed(ParamAxis::U);
    let (rv, _) = s.reversed(ParamAxis::V);
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        Point3::new(1.0, -3.0, 7.0),
    );
    let (tr, _) = s.transformed(&a).unwrap();
    let tol = 1e-13;
    for uv in grid(&s, 31, 5) {
        let q = s.point(uv);
        assert!(
            (r.point(Point2::new(-uv.x, uv.y)) - q).length() <= tol,
            "{uv:?}"
        );
        assert!(
            (rv.point(Point2::new(uv.x, -uv.y)) - q).length() <= tol,
            "{uv:?}"
        );
        assert!((tr.point(uv) - a.apply(q)).length() <= 4.0 * tol, "{uv:?}");
    }
    for e in [&r, &rv, &tr] {
        net_within(e);
    }
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton on the Legendre polynomial.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The section's area at height `z`, `1/2 oint (x y_u - y x_u) du`, each quarter arc by
/// Gauss-Legendre.
fn section_area(s: &Procedural, z: f64, nodes: &[(f64, f64)]) -> f64 {
    let mut area = 0.0;
    for q in 0..4_u8 {
        let (lo, hi) = (f64::from(q) / 4.0, f64::from(q + 1) / 4.0);
        for &(x, w) in nodes {
            let u = lo + (hi - lo) * (x + 1.0) / 2.0;
            let j = s.jet::<1>(Point2::new(u, z), ABOVE);
            let (p, su) = (j.get(0, 0).unwrap(), j.get(1, 0).unwrap());
            area += w * (hi - lo) / 2.0 * 0.5 * (p.x * su.y - p.y * su.x);
        }
    }
    area
}

/// The ellipse's perimeter `4 a E(e)` by the arithmetic-geometric mean.
fn ellipse_perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (1.0, b / a);
    let mut c = (1.0 - y * y).sqrt();
    let (mut sum, mut p) = (0.5 * c * c, 1.0);
    // quadratic convergence: past a dozen steps `c` is below rounding
    for _ in 0..16 {
        (x, y, c) = ((x + y) / 2.0, (x * y).sqrt(), (x - y) / 2.0);
        p *= 2.0;
        sum += 0.5 * p * c * c;
    }
    4.0 * a * PI / (2.0 * x) * (1.0 - sum)
}

/// A drafted prism's volume: a convex section offset inward by `d` has area
/// `A - L d + pi d^2` (Steiner), so over the heights `[0, h]` the volume is
/// `A h - L t h^2 / 2 + pi t^2 h^3 / 3`; the section areas integrated from the wall
/// (exactly quadratic in `z`, so two Gauss points in `z` are exact).
#[test]
fn drafted_prism_volumes_are_steiners() {
    let nodes = gauss(24);
    let two = gauss(2);
    for (a, b, t, h) in [
        (4.0, 2.0, 0.5, 1.8),
        (3.0, 3.0, 0.2, 4.0),
        (5.0, 1.0, -0.3, 2.0),
    ] {
        let s = wall(&ellipse(a, b, Sense::Forward), ext(0.0, TAU), t, h).unwrap();
        let vol: f64 = two
            .iter()
            .map(|&(x, w)| w * h / 2.0 * section_area(&s, h * (x + 1.0) / 2.0, &nodes))
            .sum();
        let (area, len) = (PI * a * b, ellipse_perimeter(a, b));
        let want = area * h - len * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
        assert!(
            (vol - want).abs() <= 1e-11 * want,
            "{a} {b} {t} {h}: {vol} {want}"
        );
    }
}

/// Extending continues the generator and widens the heights, the fold check run again.
#[test]
fn extension_widens_the_heights() {
    let s = wall(&nurbs_quarter(3.0), ext(0.0, 1.0), 0.4, 2.0).unwrap();
    let to = Extent2d::from_bounds(0.0, -1.0, 1.0, 3.0).unwrap();
    let (e, _) = s.extended(to).unwrap().unwrap();
    assert_eq!(draft(&e).heights(), ext(-1.0, 3.0));
    for uv in grid(&e, 11, 4) {
        let p = e.point(uv);
        assert!((fmath::hypot(p.x, p.y) - (3.0 - 0.4 * p.z)).abs() <= 1e-13);
    }
    // a lean past the radius is refused when the heights grow into it
    let far = Extent2d::from_bounds(0.0, 0.0, 1.0, 8.0).unwrap();
    assert!(s.extended(far).is_err());
}

/// A cubic generator with an interior knot: two spans, so either side of the knot reads
/// its own piece.
fn two_span_cubic() -> Curve {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [10.0, 0.0, 0.0],
        [10.0, 4.0, 0.0],
        [7.0, 9.0, 0.0],
        [2.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// A first-order wall line is seeded from the generator's own jet, not read through a dual
/// of series (PF1689): its point and first partials are the series-read second-order jet's
/// to rounding, on each side of a generator knot and of the heights' ends, placed too; and
/// an iso-`u` line read to the first order is still the surface's own jet to the bit.
#[test]
fn a_first_order_line_is_the_series_read_jet_to_rounding() {
    let s = wall(&two_span_cubic(), ext(0.0, 1.0), 0.2, 3.0).unwrap();
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        Point3::new(1.0, -3.0, 7.0),
    );
    let (placed, _) = s.transformed(&a).unwrap();
    let sides = [Approach::Below, Approach::Above];
    for p in [s, placed] {
        let surface = crate::Surface::Procedural(Arc::new(p.clone()));
        let mut jets = surface.jets::<1>();
        for u in [0.0, 0.17, 0.5, 0.83, 1.0] {
            for su in sides {
                let mut line = jets.iso_u(u, su);
                for v in [0.0, 0.4, 1.5, 3.0] {
                    for sv in sides {
                        let first = p.jet::<1>(Point2::new(u, v), [su, sv]);
                        let series = p.jet::<2>(Point2::new(u, v), [su, sv]);
                        let on_line = line.jet(v, sv);
                        for (i, j) in [(0, 0), (1, 0), (0, 1)] {
                            let (f, w) = (first.get(i, j).unwrap(), series.get(i, j).unwrap());
                            let scale = 1.0 + w.length();
                            assert!(
                                (f - w).length() <= 1e-14 * scale,
                                "({u}, {v}) {su:?} {sv:?} ({i}, {j}): {f:?} against {w:?}"
                            );
                            let g = on_line.get(i, j).unwrap();
                            assert_eq!(
                                [g.x, g.y, g.z].map(f64::to_bits),
                                [f.x, f.y, f.z].map(f64::to_bits),
                                "({u}, {v}) {su:?} {sv:?} ({i}, {j})"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Along an iso-`u` line the wall's generator is read once (PF1689), and every jet read
/// from that line is the surface's own jet at the point, to the bit: on each side of a
/// generator knot and of the heights' ends, for a placed wall too, to the second order.
#[test]
fn an_iso_u_line_reads_the_jet_bit_for_bit() {
    let s = wall(&two_span_cubic(), ext(0.0, 1.0), 0.2, 3.0).unwrap();
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        Point3::new(1.0, -3.0, 7.0),
    );
    let (placed, _) = s.transformed(&a).unwrap();
    let sides = [Approach::Below, Approach::Above];
    for p in [s, placed] {
        let surface = crate::Surface::Procedural(Arc::new(p.clone()));
        let mut jets = surface.jets::<2>();
        for u in [0.0, 0.17, 0.5, 0.83, 1.0] {
            for su in sides {
                let mut line = jets.iso_u(u, su);
                for v in [0.0, 0.4, 1.5, 3.0] {
                    for sv in sides {
                        let got = line.jet(v, sv);
                        let want = p.jet::<2>(Point2::new(u, v), [su, sv]);
                        for (i, j) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                            let (g, w) = (got.get(i, j).unwrap(), want.get(i, j).unwrap());
                            assert_eq!(
                                [g.x, g.y, g.z].map(f64::to_bits),
                                [w.x, w.y, w.z].map(f64::to_bits),
                                "({u}, {v}) {su:?} {sv:?} ({i}, {j})"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The cubic Bézier side of the L-step profile of row `PF2052` (bulge 2), from `(5, -8)` to
/// `(5, 8)`.
fn step_cubic() -> Curve {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let s = 241f64.sqrt();
    let pts = vec![
        [5.0, -8.0, 0.0],
        [7.0, -8.0, 0.0],
        [5.0 + 30.0 / s, 8.0 - 8.0 / s, 0.0],
        [5.0, 8.0, 0.0],
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// The definition is affine in `v`, so the net is one span in `v`, its two rows the bottom
/// and top lines, and only `u` is split (module docs). Row `PF2052`: the enclosures over a
/// wide first box held `n(u)` as the whole line, its `v` partials too, and the search halved
/// `v` as well (29 spans on the L-step's cubic, every later round 29 times the cells).
#[test]
fn the_net_is_one_span_in_height() {
    let walls = [
        wall(&step_cubic(), ext(0.0, 1.0), -fmath::tan(0.05), 12.0).unwrap(),
        wall(&step_cubic(), ext(0.0, 1.0), 0.0, 12.0).unwrap(),
        wall(&two_span_cubic(), ext(0.0, 1.0), 0.2, 3.0).unwrap(),
        wall(&ellipse(4.0, 2.0, Sense::Forward), ext(0.0, TAU), 0.3, 3.0).unwrap(),
        wall(&nurbs_quarter(3.0), ext(0.0, 1.0), 0.4, 5.0).unwrap(),
    ];
    for s in &walls {
        let v = s.net().knots(ParamAxis::V);
        assert_eq!(v.len(), 4, "{v:?}");
        assert!(matches!(s.proof(), NetProof::Certified { .. }));
        assert!(s.bound() <= res().approx().mm());
        net_within(s);
    }
}

/// The fit's enclosures read the generator once in a jet one order higher
/// (`DraftWall::column_jet`, row `PF2052`): over a box they hold the surface's partials at
/// points inside it, and at a point they hold the point's own, on the L-step's cubic, a
/// two-span cubic (a box across its knot) and an ellipse.
#[test]
fn the_fits_enclosures_hold_the_partials() {
    use crate::approximate::SurfaceFn;
    let walls = [
        wall(&step_cubic(), ext(0.0, 1.0), -fmath::tan(0.05), 12.0).unwrap(),
        wall(&two_span_cubic(), ext(0.0, 1.0), 0.2, 3.0).unwrap(),
        wall(&ellipse(4.0, 2.0, Sense::Forward), ext(0.0, TAU), 0.3, 3.0).unwrap(),
    ];
    let holds = |x: Ivl, y: f64, at: &str| {
        let slack = 1e-12 * y.abs().max(1.0);
        assert!(
            x.lo - slack <= y && y <= x.hi + slack,
            "{at}: {y} not in {x:?}"
        );
    };
    for s in &walls {
        let e = s.net().domain();
        let src = super::Source {
            wall: draft(s),
            over: e,
            breaks: [Vec::new(), Vec::new()],
            seams: [false; 2],
        };
        let (u0, u1, v0, v1) = (e.min().x, e.max().x, e.min().y, e.max().y);
        let (du, dv) = ((u1 - u0) / 7.0, (v1 - v0) / 3.0);
        for i in 0..7 {
            let (a, b) = (u0 + du * f64::from(i), u0 + du * f64::from(i + 1));
            let over = src.partials_over(Ivl::new(a, b), Ivl::new(v0, v0 + dv));
            for k in 0..=4 {
                let uv = Point2::new(a + (b - a) * f64::from(k) / 4.0, v0 + dv * 0.5);
                let j = s.jet::<2>(uv, ABOVE);
                let at = src.partials_at(uv.x, uv.y);
                for (p, q) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    let want = j.get(p, q).unwrap().to_array();
                    let (o, t) = (over.get(p, q).unwrap(), at.get(p, q).unwrap());
                    for c in 0..3 {
                        holds(o[c], want[c], &format!("over {uv:?} ({p}, {q})"));
                        holds(t[c], want[c], &format!("at {uv:?} ({p}, {q})"));
                    }
                }
            }
        }
    }
}

/// The parabola `y = x^2` over `[-1, 1]` as a quadratic Bezier: its least radius of
/// curvature is `1/2`, at the vertex, on its left (the side `y` grows into).
fn parabola() -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// Every point of `net` at the samples of `over` within `bound` of the definition.
fn window_within(s: &Procedural, net: &scx_nurbs_surface::NurbsSurface<3>, bound: f64) {
    let round = 64.0 * f64::EPSILON * 10.0;
    let e = net.domain();
    let (lo, hi) = (e.min(), e.max());
    for i in 0..=60 {
        for j in 0..=6 {
            let uv = Point2::new(
                lo.x + (hi.x - lo.x) * f64::from(i) / 60.0,
                lo.y + (hi.y - lo.y) * f64::from(j) / 6.0,
            );
            let q = Point3::from_array(net.point(uv.to_array(), ABOVE).unwrap());
            let gap = (q - s.point(uv)).length();
            assert!(gap <= bound + round, "{uv:?} {gap} {bound}");
        }
    }
}

/// Row PF2469 (the pin's taper wall, `ruled_wall_from_offset`): a polynomial generator's
/// wall is ruled between its offset rows, exact in `v`: the net is quintic along `u` (the
/// Hermite rows' degree) and one linear span in `v`, certified within the aim the maker
/// states (here the pin's `0.001` of a zone of `1e-5`), and every sample of it lies within
/// its bound of the definition. Rows at a height of zero are the generator itself; heights
/// below zero give two offset rows on one knot vector (each proved again there); slope 0 is
/// the generator twice. A placed wall's net is the unplaced one mapped, and a window of a
/// wall is ruled between the offsets at its own heights over its own range.
#[test]
fn a_polynomial_walls_net_is_ruled_between_its_offset_rows() {
    let aim = 1e-8;
    let cases = [
        (step_cubic(), -fmath::tan(0.05), ext(0.0, 12.0)),
        (step_cubic(), 0.0, ext(0.0, 12.0)),
        (two_span_cubic(), 0.2, ext(0.0, 3.0)),
        (two_span_cubic(), 0.2, ext(-1.0, 3.0)),
        (parabola(), 0.3, ext(0.0, 1.0)),
    ];
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        Point3::new(1.0, -3.0, 7.0),
    );
    for (g, t, hs) in cases {
        let w = DraftWall::new(&g, ext(0.0, 1.0), UP, t, hs, Length::from_mm(aim)).unwrap();
        assert!(DraftWall::ruled_generator(&g));
        let s = Procedural::new(w.clone()).unwrap();
        // quintic where a row is a Hermite offset; at slope 0 both rows are the generator
        let degree = if t == 0.0 { 3 } else { 5 };
        assert_eq!(s.net().degree(ParamAxis::U), degree, "{t} {hs:?}");
        assert_eq!(
            s.net().knots(ParamAxis::V),
            &[hs.min(), hs.min(), hs.max(), hs.max()][..]
        );
        let NetProof::Certified { bound } = s.proof() else {
            panic!("{t} {hs:?}: {:?}", s.proof());
        };
        assert!(bound <= aim, "{t} {hs:?}: {bound}");
        net_within(&s);
        // placed: the unplaced net mapped, its bound grown by the map
        let placed = Procedural::new(w.placed(a)).unwrap();
        assert!(placed.bound() <= 4.0 * aim, "{}", placed.bound());
        net_within(&placed);
        // a window: its own rows at its own heights
        let over = Extent2d::from_bounds(0.3, hs.min() + 0.25, 0.8, hs.max() - 0.5).unwrap();
        let (net, b) = s.fit_over(&over, aim).unwrap();
        assert_eq!(net.degree(ParamAxis::U), degree);
        assert_eq!(net.domain(), over);
        assert!(b <= aim, "{b}");
        window_within(&s, &net, b);
    }
    // conics and rational curves keep the two-direction fit
    assert!(!DraftWall::ruled_generator(&nurbs_quarter(3.0)));
    assert!(!DraftWall::ruled_generator(&ellipse(
        4.0,
        2.0,
        Sense::Forward
    )));
}

/// Row PF7924: a wall whose fold check is clear is fitted right up to its fold. The parabola's
/// offset to its left by `0.475` and `0.499` stays short of its least radius `1/2`, though its
/// speed there is `1 - 2 d` of the generator's, 0.05 and 2e-3, under what the fit asks where it
/// has to prove the offset regular itself (`offset_hermite::MIN_SPEED_RATIO`, the pin's): the
/// net is within its bound of the wall. At `0.4999` the row's own radius is 1e-4, a fourteen
/// thousandth of its size, tighter than an edge along it may turn: refused by that name. Past the
/// radius the wall is refused as a fold.
#[test]
fn a_ruled_wall_is_fitted_up_to_its_fold() {
    let at = |slope| {
        DraftWall::new(
            &parabola(),
            ext(0.0, 1.0),
            UP,
            slope,
            ext(0.0, 1.0),
            Length::from_mm(1e-8),
        )
    };
    for slope in [0.475, 0.499] {
        let w = at(slope).unwrap();
        assert_eq!(w.fold(), Fold::Clear);
        let s = Procedural::new(w).unwrap();
        assert!(s.bound() <= 1e-8, "{}", s.bound());
        net_within(&s);
    }
    match Procedural::new(at(0.4999).unwrap()) {
        Err(e @ ProceduralError::TightRow { height, least }) => {
            assert_eq!(e.name(), "procedural_tight_row");
            assert!(height == 1.0 && (1e-4..4e-4).contains(&least), "{least}");
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        at(0.501),
        Err(ProceduralError::SelfIntersecting { .. })
    ));
}

/// Row PF7924: the size a row's turn is asked against is a bound of its diameter in one pass over its
/// points, never under it and at most 1/200 over, whichever way it lies and wherever.
#[test]
fn a_rows_size_is_at_least_its_diameter_and_little_more() {
    for turn in 0..40 {
        let (sin, cos) = fmath::sin_cos(0.08 * f64::from(turn));
        for (wide, far) in [(3.0, 0.0), (0.2, 1e4), (0.0, -70.0)] {
            // a rhombus of diagonals 10 and 2 `wide`
            let points = [[5.0, 0.0], [0.0, wide], [-5.0, 0.0], [0.0, -wide]]
                .map(|[x, y]| [far + x * cos - y * sin, far + x * sin + y * cos]);
            let size = ruled::across(&points);
            assert!((10.0..10.05).contains(&size), "{turn} {wide}: {size}");
        }
    }
}

/// Row PF7924: a wall of many spans close to its fold is proved like any other, within the work its
/// rows share, and a row that work does not reach is refused by name. The parabola on 512 spans,
/// leaning to 0.99 of its least radius.
#[test]
fn a_dense_row_near_its_fold_is_proved_within_its_work() {
    let spans = 512;
    let n = f64::from(spans);
    let mut knots = vec![0.0; 3];
    knots.extend((1..spans).map(|i| f64::from(i) / n));
    knots.extend([1.0; 3]);
    // the blossom of (2u - 1, (2u - 1)^2)
    let points: Vec<[f64; 3]> = knots
        .windows(4)
        .map(|w| [2.0 * w[1] - 1.0, 2.0 * w[2] - 1.0])
        .map(|[a, b]| [0.5 * (a + b), a * b, 0.0])
        .take(spans as usize + 2)
        .collect();
    let g = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
    let w = DraftWall::new(
        &Curve::Nurbs(Arc::new(g)),
        ext(0.0, 1.0),
        UP,
        0.495,
        ext(0.0, 1.0),
        Length::from_mm(1e-8),
    )
    .unwrap();
    assert_eq!(w.fold(), Fold::Clear);
    let s = Procedural::new(w.clone()).unwrap();
    assert!(s.bound() <= 1e-8, "{}", s.bound());

    // the turn proofs are the last it pays for: a budget that ends in them says nothing of the row
    let within = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let s = Procedural::new_within(w.clone(), &mut budget, stop);
        (s, budget.used())
    };
    let go = Stop::new();
    let (made, used) = within(u64::MAX, &go);
    assert_eq!(made.unwrap(), s);
    assert!(used > 2 * 512 * 3, "{used}");
    assert_eq!(within(used, &go).0.unwrap(), s);
    for short in [1, 2, 3, 100, 700, 1500, 2500, used / 2, used] {
        let e = within(used - short, &go).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{short} of {used}: {e:?}");
    }

    // a stop set in the work after any asking ends it at the next: in the fits of the two rows, in
    // the turn proofs of the last one, and when the net is made
    let halted = |at: usize| {
        let stop = Arc::new(Stop::new());
        // (the hook counts from one)
        let after = at.checked_add(1).map(|n| (n, stop.clone()));
        crate::blend::seen::within(after, || within(u64::MAX, &stop).0)
    };
    let (_, all) = halted(usize::MAX);
    assert!(all > 2 * 512 * 3, "{all}");
    let early = (0..all - 1).step_by(97);
    for at in early.chain(all - 40..all - 1) {
        let (made, n) = halted(at);
        let e = made.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{at} of {all}: {e:?}");
        assert_eq!(n, at + 1, "{at} of {all}");
    }

    let row = |k: f64| {
        let k2 = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(k2, vec![[-1.0, k], [0.0, -k], [1.0, k]], None).unwrap()
    };
    let holds = |mut left: usize| {
        let mut more = || scx_curve::offset_hermite::take_one(&mut left);
        ruled::holds_shape(&row(1.0), 1.0, &mut more)
    };
    assert!(holds(100).is_ok());
    assert!(matches!(
        holds(1),
        Err(ProceduralError::TightRow { height: 1.0, .. })
    ));
}

/// An upright wall has both rows its generator's: nothing of them is fitted, and a stop ends it
/// all the same.
#[test]
fn an_upright_walls_net_is_ended_by_the_stop() {
    let side = [[0.0, 0.0], [1.0, 0.5], [2.0, 0.5], [3.0, 0.0]];
    let w = DraftWall::new(
        &joined(&[side]),
        ext(0.0, 1.0),
        UP,
        0.0,
        ext(0.0, 1.0),
        Length::from_mm(1e-5),
    )
    .unwrap();
    let set = Stop::new();
    set.set();
    assert!(Procedural::new_within(w.clone(), &mut Budget::unlimited(), &Stop::new()).is_ok());
    let e = Procedural::new_within(w, &mut Budget::unlimited(), &set).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// The clamped cubic B-spline of the Béziers `spans`, one a unit of its parameter.
fn joined(spans: &[[[f64; 2]; 4]]) -> Curve {
    let mut points = vec![[spans[0][0][0], spans[0][0][1], 0.0]];
    let mut knots = vec![0.0; 4];
    for (i, s) in (1..).zip(spans) {
        points.extend(s[1..].iter().map(|p| [p[0], p[1], 0.0]));
        knots.extend([f64::from(i); 3]);
    }
    knots.push(*knots.last().unwrap());
    let k = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
}

fn fold_named(g: &Curve, spans: f64, slope: f64, top: f64) -> (Point2, f64) {
    let aim = Length::from_mm(1e-8);
    match DraftWall::new(g, ext(0.0, spans), UP, slope, ext(0.0, top), aim) {
        Err(ProceduralError::SelfIntersecting { at, radius, owed }) => {
            assert_eq!(owed, Some(scx_num::cert::Owed::FoldWall));
            (at, radius)
        }
        other => panic!("{other:?}"),
    }
}

/// Row PF7924: the radius a fold's refusal names is an estimate, and owed. The cubic's derivative is
/// `98304 ((u - 1/4)(u - 193/256), (u - 5/8) / 512)`, so it turns tightly twice: within 0.104651 at
/// 1/4, where the fold is found, and within 0.012366 at 193/256. Leaning by 0.2 to the inside the
/// wall folds at both. What is named does fold there, turns that way, and is no tighter than the
/// cubic is anywhere; it need not be the tightest. Mirrored, the other way, the same.
#[test]
fn a_folds_radius_is_an_estimate_on_the_side_it_folds() {
    for side in [1.0, -1.0] {
        let g = joined(&[[
            [0.0, 0.0],
            [6176.0, -40.0 * side],
            [-4096.0, -48.0 * side],
            [1952.0, -24.0 * side],
        ]]);
        let (at, radius) = fold_named(&g, 1.0, -side, 0.2);
        assert_eq!(at.y, 0.2);
        let near = |u: f64, r: f64| (at.x - u).abs() < 1e-3 && (radius - r).abs() < 1e-5;
        assert!(
            near(0.25, 0.104_651) || near(193.0 / 256.0, 0.012_366),
            "{at:?} {radius}"
        );
    }
}

/// Row PF7924: a turn tightest at a knot is read from its own side. The first span's radius of
/// curvature falls to 5/2 at the knot, by hand from its last three controls,
/// `3 |c - d|^2 / (2 dist(b, cd))`; the next one starts there at 30. Reading it takes the same
/// few points of the span the fold is found on, however many follow: the answer is one to the
/// bit.
#[test]
fn a_fold_at_a_knot_is_read_from_its_own_side() {
    let tight = [[-3.2, 1.6], [-2.0, 0.6], [-1.0, 0.0], [0.0, 0.0]];
    let mut spans = vec![tight, [[0.0, 0.0], [1.0, 0.0], [2.0, 0.05], [3.0, 0.2]]];
    let (at, radius) = fold_named(&joined(&spans), 2.0, 1.0, 2.6);
    assert!(
        (at.x - 1.0).abs() < 1e-6 && (radius - 2.5).abs() < 1e-5,
        "{at:?} {radius}"
    );
    for i in 0..200 {
        let x = 3.0 + 3.0 * f64::from(i);
        let y = 0.2 + 0.45 * f64::from(i);
        spans.push([
            [x, y],
            [x + 1.0, y + 0.15],
            [x + 2.0, y + 0.3],
            [x + 3.0, y + 0.45],
        ]);
    }
    assert_eq!(fold_named(&joined(&spans), 202.0, 1.0, 2.6), (at, radius));
}

/// The uniform periodic cubic B-spline on (30, 0), (20, 15), (0, 20), (-20, 15), (-30, 0),
/// (-20, -15), (0, -20), (20, -15), as one clamped cubic of its eight Bezier pieces (rig
/// booleans/22809), its first leg turned to `first` to crease it at its seam.
fn outline_22809(first: [f64; 3]) -> Curve {
    let t = 1.0 / 3.0;
    let mut pts: Vec<[f64; 3]> = [
        [80.0, 0.0],
        [80.0, 15.0],
        [70.0, 30.0],
        [55.0, 40.0],
        [40.0, 50.0],
        [20.0, 55.0],
        [0.0, 55.0],
        [-20.0, 55.0],
        [-40.0, 50.0],
        [-55.0, 40.0],
        [-70.0, 30.0],
        [-80.0, 15.0],
        [-80.0, 0.0],
        [-80.0, -15.0],
        [-70.0, -30.0],
        [-55.0, -40.0],
        [-40.0, -50.0],
        [-20.0, -55.0],
        [0.0, -55.0],
        [20.0, -55.0],
        [40.0, -50.0],
        [55.0, -40.0],
        [70.0, -30.0],
        [80.0, -15.0],
        [80.0, 0.0],
    ]
    .iter()
    .map(|p| [p[0] * t, p[1] * t, 0.0])
    .collect();
    pts[1] = first;
    let mut knots = vec![0.0; 4];
    for i in 1..8 {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([8.0; 4]);
    let k = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// A closed smooth outline's wall closes: periodic in `u`, its net's two end rows one curve
/// (a period proved on the net) and the net within its bound of the wall, also where the seam
/// is only tangent-continuous. The same outline creased at its seam, and an open cubic, do not
/// close.
#[test]
fn a_smoothly_closed_generators_wall_closes_across_its_seam() {
    let smooth = outline_22809([80.0 / 3.0, 5.0, 0.0]);
    let s = wall(&smooth, ext(0.0, 8.0), -fmath::tan(3f64.to_radians()), 20.0).unwrap();
    assert!(draft(&s).closes());
    assert_eq!(s.domain().u.period(), Some(8.0));
    assert_eq!(s.net().period(ParamAxis::U), Some(8.0));
    net_within(&s);
    // Tangent-continuous at the seam but not of one speed (the first leg 0.98 and 1.02 times
    // the last): it closes too, its rows' end points closed to their mean.
    for k in [0.98, 1.02] {
        let g1 = outline_22809([80.0 / 3.0, 5.0 * k, 0.0]);
        let s = wall(&g1, ext(0.0, 8.0), -fmath::tan(3f64.to_radians()), 20.0).unwrap();
        assert!(draft(&s).closes());
        assert_eq!(s.net().period(ParamAxis::U), Some(8.0));
        net_within(&s);
    }
    let creased = outline_22809([80.0 / 3.0 - 0.5, 5.0, 0.0]);
    let c = wall(
        &creased,
        ext(0.0, 8.0),
        -fmath::tan(3f64.to_radians()),
        20.0,
    )
    .unwrap();
    assert!(!draft(&c).closes());
    assert_eq!(c.net().period(ParamAxis::U), None);
    let open = wall(&two_span_cubic(), ext(0.0, 1.0), 0.05, 5.0).unwrap();
    assert!(!draft(&open).closes());
    assert_eq!(open.net().period(ParamAxis::U), None);
}

/// A closed wall of a period with no exact double, 1.1, read up to `2^36 + 1` turns away either
/// way (t2 1294B): the point, the jet and the wall's line reduce the parameter as the certified
/// projections do ([`ParamDomain::wrapped`]), so each lies in the projection about its parameter.
/// `u - turns * 1.1` in `f64` was off by the product's rounding, 2e-5 at the farthest.
#[test]
fn a_closed_walls_far_turns_are_read_as_they_are_enclosed() {
    let k = vec![0.0, 0.0, 0.0, 0.275, 0.55, 0.825, 1.1, 1.1, 1.1];
    let k = KnotVector::new(2, k).unwrap();
    let pts = [
        [0.5, 0.5],
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.5, 0.5],
    ];
    let pts = pts.map(|[x, y]| [x, y, 0.0]).to_vec();
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let sides = [Approach::Above; 2];
    for slope in [0.0, 0.05] {
        let s = wall(&g, ext(0.0, 1.1), slope, 1.0).unwrap();
        let (turn, surf) = (s.domain().u, crate::Surface::from(s.clone()));
        assert_eq!(turn.period(), Some(1.1));
        for turns in [1.0, 2.0, 7.0, 4097.0, 68_719_476_737.0] {
            for turns in [turns, -turns] {
                for at in [0.125, 0.3, 0.7, 1.0] {
                    let u = turns * 1.1 + at;
                    let uv = Point2::new(u, 0.5);
                    let far = s.jet::<2>(uv, sides);
                    // the same place on the wall's own turn, to the bit, derivatives and all
                    let own = turn.turned_to(u, turn.turns(u).unwrap());
                    let near = s.jet::<2>(Point2::new(own, 0.5), sides);
                    let line = s.wall_line::<2>(u, Approach::Above).unwrap();
                    let line = s.jet_on_line::<2>(&line, 0.5).unwrap();
                    for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0)] {
                        assert_eq!(far.get(i, j), near.get(i, j), "{u} ({i}, {j})");
                        assert_eq!(far.get(i, j), line.get(i, j), "{u} ({i}, {j})");
                    }
                    let p = s.point(uv).to_vec();
                    // the box of the one parameter and its neighbour
                    let e = Extent2d::from_bounds(u, 0.4, u.next_up(), 0.6).unwrap();
                    assert!(surf.box_over(e).unwrap().contains_point(s.point(uv), 1e-15));
                    for d in [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.6, 0.8]] {
                        let d = Vec3::new(d[0], d[1], 0.0);
                        let r = surf.along(d, e).unwrap();
                        let [su, sv] = [(1, 0), (0, 1)].map(|(i, j)| far.get(i, j).unwrap());
                        for (r, x) in [(r.range, p), (r.du, su), (r.dv, sv)] {
                            let x = x.dot(d);
                            assert!(r.lo - 1e-14 <= x && x <= r.hi + 1e-14, "{u}: {r:?} {x}");
                        }
                    }
                }
            }
        }
    }
}

/// Row PF10788: the partials of a closed wall one turn on, by hand. The first span runs with
/// `S_u = (-4, 4 - 32 u)`, so at `u = 1 + 1/32` it is `(-4, 3)`. The last span carried on past its
/// knot has `(-4 - 32 (u - 1), 4)`, `(-5, 4)` there, and the enclosure held that alone.
#[test]
fn a_closed_walls_partials_one_turn_on_are_its_first_spans() {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]).unwrap();
    let pts = [
        [0.5, 0.5, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
    ];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts.to_vec(), None).unwrap()));
    let surf = crate::Surface::from(wall(&g, ext(0.0, 1.0), 0.0, 1.0).unwrap());
    let u = 1.0 + 1.0 / 32.0;
    let e = Extent2d::from_bounds(u - 1.0 / 256.0, 0.4, u + 1.0 / 256.0, 0.6).unwrap();
    let (du, dv) = surf.partials_over(e).unwrap();
    // `S_u` over the box: x -4 throughout, y from 2.875 to 3.125
    for (b, [lo, hi]) in [(du.x, [-4.0, -4.0]), (du.y, [2.875, 3.125])] {
        assert!(b.lo <= lo && hi <= b.hi, "{b:?} {lo} {hi}");
        assert!(lo - 0.3 < b.lo && b.hi < hi + 0.3, "{b:?} {lo} {hi}");
    }
    assert!(dv.z.lo <= 1.0 && 1.0 <= dv.z.hi, "{dv:?}");
}

/// Row PF10765 (#1011): from `2^51` turns out on the turns of a parameter cannot be counted, and the
/// enclosures were read about another place of the wall. `%` is exact, so it says where `u` lies.
#[test]
fn a_closed_wall_is_held_however_many_turns_out() {
    let k = vec![0.0, 0.0, 0.0, 0.275, 0.55, 0.825, 1.1, 1.1, 1.1];
    let k = KnotVector::new(2, k).unwrap();
    let pts = [
        [0.5, 0.5],
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.5, 0.5],
    ];
    let pts = pts.map(|[x, y]| [x, y, 0.0]).to_vec();
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let holds = |b: Vec3<Ivl>, x: Vec3| {
        let one = |b: Ivl, x: f64| b.lo - 1e-12 <= x && x <= b.hi + 1e-12;
        one(b.x, x.x) && one(b.y, x.y) && one(b.z, x.z)
    };
    for slope in [0.0, 0.05] {
        let s = wall(&g, ext(0.0, 1.1), slope, 1.0).unwrap();
        let surf = crate::Surface::from(s.clone());
        for far in [1e14_f64, 1e16, 3e17, 1e19, 1e30] {
            for u in [far, -far] {
                let place = Point2::new(u.rem_euclid(1.1), 0.5);
                // the one parameter: far enough out its neighbour is a turn away
                let e = Extent2d::from_bounds(u, 0.4, u, 0.6).unwrap();
                let at = s.point(place);
                assert!(surf.box_over(e).unwrap().contains_point(at, 1e-12), "{u}");
                let jet = s.jet::<1>(place, [Approach::Above; 2]);
                let [su, sv] = [(1, 0), (0, 1)].map(|(i, j)| jet.get(i, j).unwrap());
                if let Some((du, dv)) = surf.partials_over(e) {
                    assert!(holds(du, su) && holds(dv, sv), "{u}: {du:?} {dv:?}");
                }
                if let Some(n) = surf.normal_over(e) {
                    assert!(holds(n, su.cross(sv)), "{u}: {n:?}");
                }
                for d in [Vec3::X, Vec3::new(0.6, 0.8, 0.0)] {
                    let r = surf.along(d, e).unwrap();
                    for (r, x) in [(r.range, at.to_vec()), (r.du, su), (r.dv, sv)] {
                        let x = x.dot(d);
                        assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{u}: {r:?} {x}");
                    }
                }
            }
        }
    }
}

/// Row PF8949: past its generator's knots a wall that closes is its own turn again, as its
/// domain's period says and as the pin's `EvalSurface::wrap` reads a closed spline: the point,
/// the jet and every enclosure. The closed quadratic's last span runs on through
/// `(0.359375, 0.625)` at `u = 1.125`, off the whole curve; its first span is at
/// `(0.375, 0.609375)` there.
#[test]
fn a_closed_walls_every_turn_is_its_own() {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]).unwrap();
    let pts = [
        [0.5, 0.5],
        [0.0, 1.0],
        [-1.0, 0.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.5, 0.5],
    ];
    let pts = pts.map(|[x, y]| [x, y, 0.0]).to_vec();
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let s = wall(&g, ext(0.0, 1.0), 0.0, 1.0).unwrap();
    assert!(draft(&s).closes());
    let sides = [Approach::Above; 2];
    let near = |a: Vec3, b: Vec3| (a - b).length() < 1e-12;
    let p = s.point(Point2::new(1.0 + 1.0 / 32.0, 0.5));
    assert!(
        near(p.to_vec(), s.point(Point2::new(1.0 / 32.0, 0.5)).to_vec()),
        "{p:?}"
    );
    for slope in [0.0, 0.05] {
        let s = wall(&g, ext(0.0, 1.0), slope, 1.0).unwrap();
        let surf = crate::Surface::from(s.clone());
        for i in 0..32 {
            // never a knot, where the sides differ
            let u = (f64::from(i) + 0.5) / 32.0;
            for m in [-2.0, -1.0, 1.0, 3.0] {
                let (own, far) = (Point2::new(u, 0.5), Point2::new(u + m, 0.5));
                let (a, b) = (s.jet::<2>(own, sides), s.jet::<2>(far, sides));
                for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0)] {
                    let (a, b) = (a.get(i, j).unwrap(), b.get(i, j).unwrap());
                    assert!(near(a, b), "{u} {m} ({i}, {j}): {a:?} {b:?}");
                }
                // a box about the place, and one across the seam beside it
                for (lo, hi) in [(u + m - 0.01, u + m + 0.01), (u + m - 0.6, u + m + 0.6)] {
                    let e = Extent2d::from_bounds(lo, 0.4, hi, 0.6).unwrap();
                    let own = s.point(own);
                    let b = surf.box_over(e).unwrap();
                    assert!(b.contains_point(own, 1e-12), "{lo} {hi}: {b:?} {own:?}");
                    // the partials too, which ran on along the end spans (row PF10788)
                    if let Some((du, dv)) = surf.partials_over(e) {
                        for (b, x) in [(du, (1, 0)), (dv, (0, 1))] {
                            let x = a.get(x.0, x.1).unwrap();
                            for (b, x) in [(b.x, x.x), (b.y, x.y), (b.z, x.z)] {
                                assert!(b.lo - 1e-12 <= x && x <= b.hi + 1e-12, "{lo}: {b:?} {x}");
                            }
                        }
                    } else {
                        assert!(hi - lo > 1.0, "{lo} {hi}");
                    }
                    let d = Vec3::new(0.6, 0.8, 0.0);
                    let r = surf.along(d, e).unwrap().range;
                    let at = own.to_vec().dot(d);
                    assert!(
                        r.lo - 1e-12 <= at && at <= r.hi + 1e-12,
                        "{lo} {hi}: {r:?} {at}"
                    );
                }
            }
        }
        // its pieces a turn past either end
        let w = draft(&s);
        let lines = w.pieces();
        assert_eq!(lines.len(), 13);
        for piece in lines.windows(2) {
            let u = 0.75 * piece[0] + 0.25 * piece[1];
            let j = w
                .partials_over_piece::<2>((piece[0], piece[1]), Ivl::from(u), Ivl::from(0.5))
                .unwrap();
            let want = s.jet::<2>(Point2::new(u.rem_euclid(1.0), 0.5), sides);
            for (a, b) in [(0, 0), (1, 0), (2, 0)] {
                let (got, want) = (j.get(a, b).unwrap(), want.get(a, b).unwrap().to_array());
                for (x, y) in got.iter().zip(want) {
                    assert!(x.lo - 1e-10 <= y && y <= x.hi + 1e-10 && x.hi - x.lo < 1e-6);
                }
            }
        }
        // one turn is the whole wall: nothing to extend, and nothing past it
        let past = Extent2d::from_bounds(0.5, 0.0, 1.25, 1.0).unwrap();
        assert!(s.extended(past).unwrap().is_none());
        let twice = Extent2d::from_bounds(0.0, 0.0, 1.25, 1.0).unwrap();
        assert!(s.extended(twice).is_err());
    }
}

/// Row SD37: the fold check reads the generator once (a NURBS generator by its own interval
/// jet). On the parabola `G(u) = (2u - 1, (2u - 1)^2)` (`G' = (2, 4 (2u - 1))`,
/// `G'' = (0, 8)`, `G''' = 0`), the quantities are `|c|^2 = 4 + 16 (2u - 1)^2` with
/// derivative `64 (2u - 1)`, and `k . (G' x G'') = 16` with derivative 0: at a point they are
/// those values (in `f64`, and enclosed tightly in intervals), and over a box each encloses
/// its value at every sample of the box (within the closed forms' rounding).
#[test]
fn the_fold_checks_quantities_are_the_closed_forms() {
    let w = DraftWall::new(
        &parabola(),
        ext(0.0, 1.0),
        UP,
        0.1,
        ext(0.0, 1.0),
        res().approx(),
    )
    .unwrap();
    let up = w.up();
    let c2 = |u: f64| 4.0 + 16.0 * (2.0 * u - 1.0) * (2.0 * u - 1.0);
    for u in [0.0, 0.25, 0.5, 0.8, 1.0] {
        let (a, b) = super::shape(&w.profile, up, u, (0.0, 1.0));
        assert!(
            (a - c2(u)).abs() <= 1e-13 && (b - 16.0).abs() <= 1e-13,
            "{u}: {a} {b}"
        );
        let (a, b) = super::shape_at(&w.profile, up, u);
        assert!(a.lo - 1e-12 <= c2(u) && c2(u) <= a.hi + 1e-12, "{u}: {a:?}");
        assert!(b.lo - 1e-12 <= 16.0 && 16.0 <= b.hi + 1e-12, "{u}: {b:?}");
        assert!(
            a.hi - a.lo <= 1e-12 && b.hi - b.lo <= 1e-12,
            "{u}: {a:?} {b:?}"
        );
    }
    for (u0, u1) in [(0.0, 1.0), (0.2, 0.3), (0.45, 0.55), (0.9, 1.0)] {
        let (a, b) = super::shape_over(&w.profile, up, Ivl::new(u0, u1), (u0 + u1) / 2.0);
        for i in 0..=8 {
            let u = u0 + (u1 - u0) * f64::from(i) / 8.0;
            // the closed forms' own rounding in `f64` is far below 1e-12
            let has = |x: Ivl, v: f64| x.lo - 1e-12 <= v && v <= x.hi + 1e-12;
            assert!(
                has(a.v, c2(u)) && has(a.du, 64.0 * (2.0 * u - 1.0)),
                "{u}: {a:?}"
            );
            assert!(has(b.v, 16.0) && has(b.du, 0.0), "{u}: {b:?}");
        }
    }
}

/// PF7701: the partials enclosed over a box of one piece hold the wall's own at points of the
/// box, on an ellipse's quarters, a rational arc and a cubic with an inner knot, placed or not;
/// they are tight at a point, exactly zero past the first order in `v`, and at a break each
/// side's piece holds its own side's.
#[test]
fn a_piece_encloses_the_walls_partials() {
    use scx_num::jet::SurfaceJet;

    let bent = {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [2.0, -1.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 2.0, 0.0],
            [5.0, 5.0, 0.0],
        ];
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    };
    let turned =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.0), 0.7).unwrap();
    let holds = |s: &Procedural, piece: (f64, f64), u: (f64, f64), v: (f64, f64)| {
        let j: SurfaceJet<[Ivl; 3], 6> = draft(s)
            .partials_over_piece(piece, Ivl::new(u.0, u.1), Ivl::new(v.0, v.1))
            .unwrap();
        for i in 0..=4 {
            let x = u.0 + (u.1 - u.0) * f64::from(i) / 4.0;
            let y = v.0 + (v.1 - v.0) * f64::from(i) / 4.0;
            let side = if x < piece.1 {
                Approach::Above
            } else {
                Approach::Below
            };
            let at = s.jet::<4>(Point2::new(x, y), [side, Approach::Above]);
            for (a, b) in (0..=4).flat_map(|a| (0..=4 - a).map(move |b| (a, b))) {
                let (got, want) = (j.get(a, b).unwrap(), at.get(a, b).unwrap().to_array());
                for (g, w) in got.into_iter().zip(want) {
                    let slack = 1e-10 * w.abs().max(1.0);
                    assert!(
                        g.lo - slack <= w && w <= g.hi + slack,
                        "({a}, {b}) at {x}: {g:?}, {w}"
                    );
                    assert!(
                        u.0 < u.1 || g.hi - g.lo <= 1e-9 * w.abs().max(1.0),
                        "({a}, {b}): {g:?}"
                    );
                    assert!(b < 2 || (g.lo == 0.0 && g.hi == 0.0), "({a}, {b}): {g:?}");
                }
            }
        }
    };
    for (g, range) in [
        (ellipse(4.0, 2.0, Sense::Forward), ext(0.0, TAU)),
        (nurbs_quarter(3.0), ext(0.0, 1.0)),
        (bent, ext(0.0, 1.0)),
    ] {
        let plain = wall(&g, range, 0.2, 2.0).unwrap();
        let (placed, _) = plain.transformed(&turned).unwrap();
        for s in [plain, placed] {
            let w = draft(&s);
            let range = w.range();
            let mut ends = vec![range.min()];
            ends.extend((w.pieces().into_iter()).filter(|&k| range.min() < k && k < range.max()));
            ends.push(range.max());
            for p in ends.windows(2) {
                let (lo, hi) = (p[0], p[1]);
                let at = |t: f64| lo + (hi - lo) * t;
                holds(&s, (lo, hi), (at(0.3), at(0.35)), (0.5, 0.7));
                holds(&s, (lo, hi), (at(0.6), at(0.6)), (1.0, 1.0));
                holds(&s, (lo, hi), (lo, lo), (2.0, 2.0));
                holds(&s, (lo, hi), (hi, hi), (0.0, 0.0));
            }
        }
    }
}

/// PF7701: a piece one unit in the last place wide, whose middle rounds onto its upper knot, is
/// read on its own formula and not the next piece's; so is each neighbour, up to the knot they
/// share. The generator is three straight runs of slopes 0, 1/8 and -1/4.
#[test]
fn a_piece_one_unit_wide_is_read_on_its_own_formula() {
    let e = f64::EPSILON;
    let (k1, k2) = (1.0 + e, 1.0 + 2.0 * e);
    assert_eq!(k1 + (k2 - k1) / 2.0, k2);
    let k = KnotVector::new(1, vec![0.0, 0.0, k1, k2, 2.0, 2.0]).unwrap();
    let rest = 2.0 - k2;
    let pts = vec![
        [-k1, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [e, e / 8.0, 0.0],
        [e + rest, e / 8.0 - rest / 4.0, 0.0],
    ];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let w = DraftWall::new(&g, ext(0.0, 2.0), UP, 0.1, ext(0.0, 1.0), res().approx()).unwrap();
    let lines = w.pieces();
    assert_eq!(lines, [f64::NEG_INFINITY, k1, k2, f64::INFINITY]);
    for (p, (u, slope)) in
        lines
            .windows(2)
            .zip([((0.5, k1), 0.0), ((k1, k2), 0.125), ((k2, 1.5), -0.25)])
    {
        let j = w
            .partials_over_piece::<2>((p[0], p[1]), Ivl::new(u.0, u.1), Ivl::from(0.0))
            .unwrap();
        let [x, y, _] = j.get(1, 0).unwrap();
        for (got, want) in [(x, 1.0), (y, slope)] {
            assert!(
                got.lo <= want && want <= got.hi && got.hi - got.lo < 1e-6,
                "{u:?}: {got:?}, {want}"
            );
        }
    }
    // a stretch across a knot has no one formula
    let across = w.partials_over_piece::<2>((k1, 1.5), Ivl::from(k1), Ivl::from(0.0));
    assert!(across.is_none());
}

/// A wall whose foot is its generator, one span, and whose top is fitted in many: the foot is
/// written on the top's knots in one pass, each knot paid before it is inserted.
#[test]
fn a_short_row_beside_a_long_one_is_paid_knot_by_knot() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let work = [1e-5, 1e-11].map(|aim| {
        let aim = Length::from_mm(aim);
        let w = DraftWall::new(&g, ext(0.0, 1.0), UP, 0.3, ext(0.0, 1.0), aim).unwrap();
        let s = Procedural::new(w.clone()).unwrap();
        net_within(&s);
        let within = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let s = Procedural::new_within(w.clone(), &mut budget, stop);
            (s, budget.used())
        };
        let halted = |at: Option<usize>| {
            let stop = Arc::new(Stop::new());
            let at = at.map(|n| (n, stop.clone()));
            crate::blend::seen::within(at, || within(u64::MAX, &stop))
        };
        let ((made, used), asked) = halted(None);
        assert_eq!(made.unwrap(), s);
        let go = Stop::new();
        assert_eq!(within(used, &go).0.unwrap(), s);
        for limit in [0, used / 4, used / 2, 3 * used / 4, used - 1] {
            let e = within(limit, &go).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {used}: {e:?}");
        }
        // (the hook counts an asking once it is answered: a stop set at the last is set when all is done)
        for at in (1..asked).step_by(asked / 200 + 1) {
            let e = halted(Some(at)).0.0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Cancelled, "{at} of {asked}: {e:?}");
        }
        let breaks = s.net().knot_vector(ParamAxis::U).breakpoints().count();
        assert!(asked > breaks, "{asked} for {breaks}");
        (breaks, used)
    });
    let [(few, little), (many, much)] = work;
    assert!(many >= 4 * few, "{work:?}");
    assert!(much * few as u64 <= 2 * little * many as u64, "{work:?}");
}
