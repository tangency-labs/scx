// Written for solidcorex. Apache-2.0.
//! The one-shape corner of three alike lead-in rounds, against its formula.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::Bernstein2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use super::super::{FacePlane, FillSide, HomNet, Jets, PlanarFill, Work, basis, raised};
use super::{CornerFits, Square, Wall, flow_fill};

fn worked<T>(f: impl FnOnce(&mut Work<'_>) -> T) -> T {
    f(&mut Work {
        budget: &mut Budget::new(1_000_000),
        stop: &Stop::new(),
    })
}

/// The section of a lead-in touching a circle of radius 1 on a square edge, as homogeneous
/// distances `(from the first plane, from the second, weight)`, by its definition.
fn section(length: f64) -> Vec<[f64; 3]> {
    let reach = 1.0 + 0.91 * length;
    let w = 1.0 - 1.0 / (reach * (1.0 + 0.5_f64.sqrt()) - 1.0);
    let flat = 2.1 * (reach - 1.0) - 0.25;
    let line = |a: f64, b: f64| Bernstein2::new(0, 1, vec![a, b]).unwrap();
    let mul = |f: &[Bernstein2]| {
        let one = Bernstein2::constant(1.0);
        f.iter().fold(one, |p, f| p.mul(f).unwrap())
    };
    let cube = |f: &Bernstein2| mul(&[f.clone(), f.clone(), f.clone()]);
    let (mut a, mut b) = (cube(&line(1.0, 0.0)), cube(&line(0.0, 1.0)));
    if flat < 1.0 {
        a = a.mul(&line(1.0, 1.0 / flat)).unwrap();
        b = b.mul(&line(1.0 / flat, 1.0)).unwrap();
    }
    let (up, down) = (line(1.0 - w, 1.0), line(1.0, 1.0 - w));
    let both = [up.clone(), up.clone(), down.clone(), down.clone()];
    let weight = mul(&[&[a.add(&b).unwrap()], &both[..]].concat());
    // 1 - p = (1 - w)(1 - t) / (1 - w + w t) from the first foot, and its mirror image
    let far = mul(&[
        a,
        line(reach * (1.0 - w), 0.0),
        up.clone(),
        down.clone(),
        down.clone(),
    ]);
    let near = mul(&[b, line(0.0, reach * (1.0 - w)), down, up.clone(), up]);
    let rows = near.coefficients().iter().zip(far.coefficients());
    let rows = rows.zip(weight.coefficients());
    rows.map(|((n, f), w)| [*n, *f, *w]).collect()
}

/// The corner at the origin of the material `x, y, z > 0` (or `< 0`, inside out), rounded `r` with
/// the lead-in and ended at `setback` times where the rounds start.
fn corner(length: f64, setback: f64, r: f64, out: f64) -> Vec<FillSide> {
    let reach = 1.0 + 0.91 * length;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    (0..3)
        .map(|m| {
            let [own, next, third] = [m, m + 1, m + 2].map(|k| axes[k % 3]);
            let points = section(length).into_iter().map(|[a, b, w]| {
                let p = (own * a + next * b + third * (setback * reach * w)) * r;
                [p.x, p.y, p.z, w]
            });
            FillSide {
                section: points.collect(),
                toward: -third,
                face: FacePlane {
                    point: Point3::ORIGIN,
                    normal: own * -out,
                },
            }
        })
        .collect()
}

fn filled(sides: &[FillSide]) -> PlanarFill {
    worked(|w| flow_fill(sides, 1e-6, &mut CornerFits::default(), w))
        .unwrap()
        .unwrap()
}

/// How a fill of the corner of radius 1 compares with the formula.
#[derive(Debug)]
struct Compared {
    /// The farthest a patch is from the surface.
    far: f64,
    /// The largest angle between their normals.
    degrees: f64,
    /// The least curvature, negative where a patch is hollow.
    hollow: f64,
    /// The least distance from a plane.
    nearest: f64,
}

/// `nets` against the surface of `square`, whose rounds start `unit` from the edges, on `n` by `n`
/// points of each.
fn measured(square: &Square, unit: f64, nets: &[HomNet], n: u32) -> Compared {
    let mut out = Compared {
        far: 0.0,
        degrees: 0.0,
        hollow: f64::INFINITY,
        nearest: f64::INFINITY,
    };
    let at = |i: u32| (f64::from(i) + 0.3) / f64::from(n);
    for net in nets {
        let part = |c: usize| net.pts.iter().map(|h| h[c]).collect::<Vec<_>>();
        let parts = [part(0), part(1), part(2)];
        for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
            let jets = Jets::new(&basis(net.p, at(i)), &basis(net.q, at(j)), &part(3));
            let [x, y, z] = parts.each_ref().map(|p| jets.of(p));
            let d = |k: usize| Vec3::new(x[k], y[k], z[k]);
            let (p, du, dv) = (d(0) / unit, d(1), d(2));
            let (seen, outward) = square.seen(p);
            let n = du.cross(dv).normalized().unwrap().as_vec();
            let n = if n.dot(outward) < 0.0 { -n } else { n };
            out.far = out.far.max(((p - seen).dot(outward) * unit).abs());
            let angle = fmath::acos(n.dot(outward).min(1.0)).to_degrees();
            out.degrees = out.degrees.max(angle);
            // the two fundamental forms
            let (e, f, g) = (du.dot(du), du.dot(dv), dv.dot(dv));
            let (l, m, k) = (d(3).dot(n), d(4).dot(n), d(5).dot(n));
            let det = e * g - f * f;
            let mean = -(e * k - 2.0 * f * m + g * l) / (2.0 * det);
            let gauss = (l * k - m * m) / det;
            out.hollow = out.hollow.min(mean - (mean * mean - gauss).max(0.0).sqrt());
            out.nearest = p.to_array().into_iter().fold(out.nearest, f64::min);
        }
    }
    out
}

/// The wall function of the quarter circle is the ball's: at the distance `x` from a plane the
/// normal of a circle of radius 1 has the part `1 - x` along the plane's, and the lesser of the
/// distances `1 - cos t` and `1 - sin t` over their difference `g` is
/// `1 - (sqrt(2 - g^2) + g) / 2`.
#[test]
fn the_wall_function_of_a_circle_is_the_balls() {
    let half = 0.5_f64.sqrt();
    let wall = Wall::of(&[[1.0, 0.0, 1.0], [0.0, 0.0, half], [0.0, 1.0, 1.0]]).unwrap();
    for i in 1..100 {
        let x = f64::from(i) / 100.0;
        let [f, slope] = wall.share(x);
        assert!((f - (1.0 - x) * (1.0 - x)).abs() < 1e-9, "{x} {f}");
        assert!((slope + 2.0 * (1.0 - x)).abs() < 1e-6, "{x} {slope}");
        let low = 1.0 - ((2.0 - x * x).sqrt() + x) / 2.0;
        assert!((wall.low.at(x)[0] - low).abs() < 1e-9, "{x}");
    }
}

/// On a contour of the rounded least of the distances to two planes the two walls' parts of the
/// distances left, at the contour's size, sum to 1 as they do on the section; and the least's
/// derivatives are the differences of close values.
#[test]
fn a_contour_of_the_rounded_least_is_the_section_at_its_size() {
    for length in [0.2, 1.0, 3.0] {
        let square = Square::of(&corner(length, 2.5, 1.0, 1.0)).unwrap().unwrap();
        let grid = (0..120).map(|i| [i % 12, i / 12].map(|k| 0.35 + 0.1 * f64::from(k)));
        for [a, b] in grid {
            let [q, by_a, by_b] = square.wall.rounded_least(a, b, 1.5);
            let z = q.min(1.0);
            let s = 1.0 + 0.5 * z * z * (3.0 - 2.0 * z);
            if (a - b).abs() < s {
                let [x, y] = [(a - q) / s, (b - q) / s].map(|x| square.wall.share(x)[0]);
                assert!((x + y - 1.0).abs() < 1e-7, "{length}: {a} {b} {q}");
            }
            let step = 1e-6;
            let moved = |a: f64, b: f64| square.wall.rounded_least(a, b, 1.5)[0];
            let slope_a = (moved(a + step, b) - moved(a - step, b)) / (2.0 * step);
            let slope_b = (moved(a, b + step) - moved(a, b - step)) / (2.0 * step);
            assert!((slope_a - by_a).abs() < 1e-5 && (slope_b - by_b).abs() < 1e-5);
        }
    }
}

/// From the shortest lead-in to the longest, at the least, the usual and the greatest setback,
/// the patches keep to the formula's surface: within half a hundredth of the radius and less than
/// a degree of its normal, on the rounds' side of every plane, and nowhere more hollow than a
/// tenth of the rounds' own bend.
#[test]
fn the_patches_follow_the_formula() {
    for length in [0.2, 0.5, 1.0, 2.0, 3.0] {
        for setback in [1.5, 2.0, 2.5] {
            let sides = corner(length, setback, 1.0, 1.0);
            let square = Square::of(&sides).unwrap().unwrap();
            let fill = filled(&sides);
            let of = measured(&square, 1.0 + 0.91 * length, &fill.nets, 15);
            let name = format!("{length} set back {setback}: {of:?}");
            assert!(of.far < 5e-3 && of.degrees < 1.0, "{name}");
            assert!(of.nearest > -1e-12, "{name}");
            assert!(of.hollow > -0.1, "{name}");
        }
    }
}

/// Each plane's kept part ends in the section drawn flat: on the plane a setback patch's side is
/// within two thousandths of the radius of the lead-in fillet of the size `setback - 1` between the
/// two rounds' starts.
#[test]
fn a_planes_outline_is_the_flat_lead_in_fillet() {
    for length in [0.2, 1.0, 3.0] {
        let reach = 1.0 + 0.91 * length;
        for setback in [1.5, 2.0] {
            let size = setback - 1.0;
            let fill = filled(&corner(length, setback, 1.0, 1.0));
            let flat: Vec<[f64; 2]> = (0..=4000)
                .map(|i| {
                    let basis = &basis(section(length).len() - 1, f64::from(i) / 4000.0)[0];
                    let sum = |c: usize| {
                        let terms = basis.iter().zip(section(length));
                        terms.map(|(b, p)| b * p[c]).sum::<f64>()
                    };
                    [0, 1].map(|c| reach + size * sum(c) / sum(2))
                })
                .collect();
            for i in 0..=40 {
                let (p, ..) = fill.nets[0].first(f64::from(i) / 40.0, 0.0).unwrap();
                assert!(p.x.abs() < 1e-12, "{length} {setback}: {}", p.x);
                let off = flat.iter().map(|[a, b]| fmath::hypot(p.y - a, p.z - b));
                let off = off.fold(f64::INFINITY, f64::min);
                assert!(off < 2e-3, "{length} {setback}: {off}");
            }
        }
    }
}

/// Outside and inside corners are one shape, whatever the size, and the shape is its own image
/// when the planes change places.
#[test]
fn the_shape_has_the_corners_symmetry() {
    let one = filled(&corner(1.0, 2.0, 1.0, 1.0));
    let other = filled(&corner(1.0, 2.0, 4.0, -1.0));
    let near = |a: &[f64; 4], b: &[f64; 4]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9);
    for (a, b) in one.nets.iter().zip(&other.nets) {
        for (a, &[x, y, z, w]) in a.pts.iter().zip(&b.pts) {
            assert!(near(a, &[x / 4.0, y / 4.0, z / 4.0, w]), "{a:?}");
        }
    }
    for k in [0, 3] {
        for m in 0..3 {
            let next = &one.nets[k + (m + 1) % 3];
            for (&[x, y, z, w], b) in one.nets[k + m].pts.iter().zip(&next.pts) {
                assert!(near(&[z, x, y, w], b), "{m}");
            }
        }
    }
    let part = &one.nets[3];
    for i in 0..=part.p {
        for j in 0..=part.q {
            let [x, y, z, w] = part.pts[i * (part.q + 1) + j];
            assert!(
                near(&[x, z, y, w], &part.pts[j * (part.q + 1) + i]),
                "{i} {j}"
            );
        }
    }
}

/// A corner the formula is not of is left to the other fill: one off square, one of two
/// lengths, one of two setbacks, one of sections of a higher degree than order 2 has, and one set
/// back further or less than the outlines allow.
#[test]
fn other_corners_are_left() {
    let left = |sides: &[FillSide]| {
        worked(|w| flow_fill(sides, 1e-6, &mut CornerFits::default(), w))
            .unwrap()
            .is_none()
    };
    let square = corner(1.0, 2.0, 1.0, 1.0);
    assert!(!left(&square));
    let mut slanted = square.clone();
    slanted[0].face.normal = Vec3::new(-1.0, 1e-3, 0.0).normalized().unwrap().as_vec();
    assert!(left(&slanted));
    let mut lengths = square.clone();
    lengths[1] = corner(1.5, 2.0, 1.91 / 2.365, 1.0)[1].clone();
    assert!(left(&lengths));
    let mut setbacks = square.clone();
    setbacks[2] = corner(1.0, 1.75, 1.0, 1.0)[2].clone();
    assert!(left(&setbacks));
    let mut higher = square.clone();
    for side in &mut higher {
        side.section = raised(&side.section, 9).unwrap();
    }
    assert!(left(&higher));
    assert!(left(&corner(1.0, 1.4, 1.0, 1.0)) && left(&corner(1.0, 2.6, 1.0, 1.0)));
    assert!(left(&square[..2]));
}

/// Corners of one section and setback share one fit, wherever they are and whatever their size:
/// each is the first one's image, to rounding. One of another setback or lead-in has the fit it
/// has on its own.
#[test]
fn alike_corners_share_one_fit() {
    let mut fits = CornerFits::default();
    let mut shared = |sides: &[FillSide]| {
        let fill = worked(|w| flow_fill(sides, 1e-6, &mut fits, w));
        (fill.unwrap().unwrap(), fits.0.len())
    };
    let near = |a: &PlanarFill, b: &PlanarFill, r: f64| {
        a.nets.iter().zip(&b.nets).all(|(a, b)| {
            let points = a.pts.iter().zip(&b.pts);
            points.clone().count() == a.pts.len()
                && points.into_iter().all(|(a, &[x, y, z, w])| {
                    let image = [x * r, y * r, z * r, w];
                    a.iter().zip(image).all(|(a, b)| (a - b).abs() < 1e-12 * r)
                })
        })
    };
    let (first, count) = shared(&corner(1.0, 2.0, 1.0, 1.0));
    assert_eq!(count, 1);
    for (r, out) in [(3.7, -1.0), (0.3, 1.0)] {
        let (fill, count) = shared(&corner(1.0, 2.0, r, out));
        assert!(count == 1 && near(&fill, &first, r), "{r}");
    }
    for (i, sides) in [corner(1.0, 1.9, 1.0, 1.0), corner(0.5, 2.0, 1.0, 1.0)]
        .iter()
        .enumerate()
    {
        let (fill, count) = shared(sides);
        assert!(count == i + 2 && near(&fill, &filled(sides), 1.0), "{i}");
        assert!(!near(&fill, &first, 1.0), "{i}");
    }
    assert_eq!(shared(&corner(1.0, 2.0, 1.0, 1.0)).1, 3);
}

/// A corner that takes a kept fit is charged what the fit took when it was made, so the work runs out
/// at the same corner whether fits are shared or not, and a set stop is seen there too.
#[test]
fn a_shared_fit_is_charged_as_when_it_was_made() {
    let sides = corner(1.0, 2.0, 1.0, 1.0);
    let took = |fits: &mut CornerFits, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut work = Work {
            budget: &mut budget,
            stop,
        };
        let built = flow_fill(&sides, 1e-6, fits, &mut work).map(|fill| fill.is_some());
        (built, budget.used())
    };
    let mut fits = CornerFits::default();
    let (built, first) = took(&mut fits, 1_000, &Stop::new());
    assert!(matches!(built, Ok(true)) && first > 1, "{built:?}, {first}");
    let (built, again) = took(&mut fits, first, &Stop::new());
    assert!(
        matches!(built, Ok(true)) && again == first,
        "{again}, not {first}"
    );
    assert!(took(&mut fits, first - 1, &Stop::new()).0.is_err());
    let stop = Stop::new();
    stop.set();
    assert!(took(&mut fits, first, &stop).0.is_err());
    assert_eq!(fits.0.len(), 1);
}
